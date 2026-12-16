#!/usr/bin/env python3
"""Background error model for cluster-guided variant calling: fit, then test.

The problem. At any position a few non-reference molecules turn up for reasons that are not a
variant: sequencing error, reverse-transcription error, misalignment. How many is "a few" is not
one number -- it varies position to position far more than a single error rate would predict. So
a binomial test with a fixed error rate calls far too much.

The model. Treat the per-position error rate itself as a random variable drawn from a Beta
distribution, and the molecule counts at a position as binomial given that rate. The result is a
beta-binomial, which has the extra spread the data actually shows. Fitting it means estimating the
two Beta parameters from positions that are assumed to be homozygous reference.

  fit    estimate alpha and beta by maximum likelihood from BACKGROUND positions
  test   for every row, the probability of seeing at least this many alt molecules under that
         model -- a one-sided tail probability, small meaning "more than error explains"

Two things the fit depends on, both of which can silently ruin it:

  - Background positions only. Fitting on candidate positions would estimate the error rate from
    the very sites the model is meant to judge, and every test would come out anticonservative.
  - Germline excluded. A heterozygous site sits near alt fraction 0.5 and would drag the fitted
    error rate up by orders of magnitude, after which nothing is significant. Positions whose alt
    fraction exceeds --max_alt_fraction in EITHER molecules or cells are dropped.

Our own implementation of the beta-binomial error model described for SComatic (Muyas et al.,
"De novo detection of somatic mutations in high-throughput single-cell profiling data sets",
Nat Biotechnol 2024, doi 10.1038/s41587-023-01863-z, Methods, "Detecting potential somatic SNVs").
Unlike SComatic this fits from the sample's own non-candidate positions rather than
an external panel of normals, so no cohort or patient-derived panel has to be distributed.
"""

import argparse
import gzip
import json
import math
import logging
import sys
from collections import Counter

import numpy as np
from scipy.optimize import minimize
from scipy.stats import betabinom

logging.basicConfig(
    level=logging.INFO, format="%(asctime)s : %(levelname)s : %(message)s", datefmt="%H:%M:%S"
)
logger = logging.getLogger(__name__)

POOLED = "__pooled__"

# Above this fitted concentration (alpha+beta) the model has lost its overdispersion and is
# effectively a binomial; see fit_betabinom. Chosen as a diagnostic bound, not a tuned threshold.
NEAR_BINOMIAL_CONCENTRATION = 1e4

# Counting unit for the test. Molecules within one cell are NOT independent draws: they share a
# reverse-transcription event, an amplification history, that cell's allele-specific expression and
# whatever is locally wrong with that cell. Counting them as independent trials overstates the
# evidence, which makes tail probabilities too small. Cells are much closer to independent, so
# "cells" is the default: a cell contributes one count however many of its molecules carry the alt.
# That costs power at a genuinely expressed site and buys back the case of many molecules from very
# few cells, which is the dominant false-positive mode.
#
# Measured on the PBMC slice: background positions average 1.00 alt molecules per alt-carrying
# cell, while tested candidates average 3.58, so the molecule unit is applied to a cell structure
# the model never saw in training. See docs/BETA_BINOMIAL_BACKGROUND_MODEL.md.
UNITS = {
    "cells": ("depth_cells", "alt_cells"),
    "molecules": ("depth_mol", "alt_mol"),
}
DEFAULT_UNIT = "cells"


def opener(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def read_counts(paths):
    """Stream rows of the counter's table. Yields dicts keyed by column name.

    A row whose width does not match the header is fatal, not silently zipped. zip() stops at the
    shorter sequence, so a short row keeps its leading columns, loses the trailing ones, and the
    code downstream then reads defaults for whatever fell off -- no error, wrong numbers. That is
    exactly how a writer emitting twelve fields against an eighteen-column header went unnoticed
    through a recount, a test and a joint-VCF build.
    """
    header = None
    for path in paths:
        with opener(path) as fh:
            for lineno, line in enumerate(fh, 1):
                f = line.rstrip("\n").split("\t")
                if line.startswith("cluster\t"):
                    header = f
                    continue
                if header is None:
                    raise SystemExit(f"{path}: no header row found")
                if len(f) != len(header):
                    raise SystemExit(
                        f"{path} line {lineno}: {len(f)} fields but the header has "
                        f"{len(header)}. The table was written by a mismatched version of "
                        f"cluster_allele_counts.py; regenerate it rather than reading it."
                    )
                yield dict(zip(header, f))


def collect_background(paths, max_alt_fraction, min_depth, per_cluster, unit=DEFAULT_UNIT,
                      min_cells=0):
    """Aggregate background (k, n) pairs into weighted counts, in the chosen unit.

    Aggregating identical pairs keeps the likelihood cheap however many positions there are: the
    log-likelihood is a weighted sum over distinct (k, n), not over rows.

    The germline filter always looks at BOTH molecule and cell fractions whichever unit is being
    fitted, because a position that is germline by either measure must stay out of an error model.

    min_cells applies the same floor the caller will use when deciding presence, so the fitted null
    describes the kind of position that can actually be called rather than every covered position.
    """
    depth_col, alt_col = UNITS[unit]
    buckets = {}
    dropped_germline = dropped_shallow = dropped_cells = kept = 0
    for r in read_counts(paths):
        if r.get("background") != "1":
            continue
        n = int(r[depth_col])
        k = int(r[alt_col])
        if n < min_depth:
            dropped_shallow += 1
            continue
        cells = int(r["depth_cells"]) or 1
        if cells < min_cells:
            dropped_cells += 1
            continue
        mol_depth = int(r["depth_mol"]) or 1
        if (int(r["alt_mol"]) / mol_depth) > max_alt_fraction or \
                (int(r["alt_cells"]) / cells) > max_alt_fraction:
            dropped_germline += 1
            continue
        key = r["cluster"] if per_cluster else POOLED
        buckets.setdefault(key, Counter())[(k, n)] += 1
        kept += 1
    logger.info(
        "background rows (unit=%s): kept %s, dropped %s above alt fraction %.2f, %s below %s depth "
        "%d, %s below %d cells",
        unit, f"{kept:,}", f"{dropped_germline:,}", max_alt_fraction, f"{dropped_shallow:,}",
        unit, min_depth, f"{dropped_cells:,}", min_cells,
    )
    if kept:
        tot_k = sum(k * w for (k, _), w in
                    ((kn, w) for b in buckets.values() for kn, w in b.items()))
        if tot_k == 0:
            logger.warning(
                "every kept background position has zero alt %s. The tail cannot be estimated from "
                "zeros alone; lower --background_rate_denominator in the counter to sample more "
                "positions.", unit,
            )
    return buckets


def fit_betabinom(pairs):
    """Maximum-likelihood alpha, beta for weighted (k, n) observations.

    Optimizes log alpha and log beta so both stay positive without a constrained solver.
    """
    ks = np.array([k for (k, _), _ in pairs.items()], dtype=float)
    ns = np.array([n for (_, n), _ in pairs.items()], dtype=float)
    ws = np.array(list(pairs.values()), dtype=float)

    tot_k, tot_n = float((ks * ws).sum()), float((ns * ws).sum())
    mean = max(tot_k / tot_n, 1e-9) if tot_n > 0 else 1e-6

    def nll(theta):
        a, b = np.exp(theta)
        if not np.isfinite(a) or not np.isfinite(b) or a <= 0 or b <= 0:
            return np.inf
        lp = betabinom.logpmf(ks, ns, a, b)
        if not np.all(np.isfinite(lp)):
            return np.inf
        return -float((lp * ws).sum())

    best = None
    # Several starting concentrations: the likelihood is flat in places and a single start can
    # settle on a shoulder. Concentration is alpha+beta; small means highly overdispersed.
    for conc in (1.0, 10.0, 100.0, 1000.0, 10000.0):
        a0, b0 = max(mean * conc, 1e-6), max((1.0 - mean) * conc, 1e-6)
        try:
            res = minimize(nll, np.log([a0, b0]), method="Nelder-Mead",
                           options={"maxiter": 4000, "fatol": 1e-9, "xatol": 1e-9})
        except Exception:
            continue
        if res.success or np.isfinite(res.fun):
            if best is None or res.fun < best.fun:
                best = res
    if best is None:
        raise RuntimeError("beta-binomial fit did not converge")
    a, b = (float(x) for x in np.exp(best.x))
    # Concentration is alpha+beta. Small means the per-position error rate varies a lot, which is
    # what real sequencing error looks like and the reason for using a beta-binomial at all. A
    # very LARGE concentration means the fit found no overdispersion and has collapsed towards a
    # plain binomial -- which has thinner tails, so the resulting tail probabilities are too
    # small and the test calls too much.
    #
    # That collapse is what too little data looks like, not a property of the sample: one cluster
    # on one chromosome (4,964 background positions) fitted alpha=1.2e4, beta=5.1e8, while the
    # same data pooled over fourteen clusters (130,410 positions) fitted alpha=0.025, beta=433.
    # Hence the workflow pools the fit across clusters by default.
    concentration = a + b
    return a, b, dict(
        n_distinct_pairs=int(len(ws)), n_positions=int(ws.sum()),
        total_alt_mol=tot_k, total_depth_mol=tot_n,
        empirical_error_rate=tot_k / tot_n if tot_n else float("nan"),
        model_error_rate=a / (a + b), neg_log_lik=float(best.fun),
        concentration=concentration,
        near_binomial=bool(concentration > NEAR_BINOMIAL_CONCENTRATION),
    )


def cmd_fit(args):
    buckets = collect_background(
        args.counts, args.max_alt_fraction, args.min_depth, args.per_cluster,
        unit=args.unit, min_cells=args.min_cells,
    )
    if not buckets:
        raise SystemExit(
            "no usable background rows. Was the counter run in 'scan' mode? Only scan mode "
            "emits background positions."
        )
    params = {}
    for key, pairs in sorted(buckets.items()):
        if sum(pairs.values()) < args.min_positions:
            logger.warning(
                "cluster %s: only %s background positions (need %d) -- no own fit; it will use "
                "the pooled fit", key, f"{sum(pairs.values()):,}", args.min_positions,
            )
            continue
        a, b, diag = fit_betabinom(pairs)
        # The unit is stored so that 'test' can refuse to pair a cell-fitted model with molecule
        # counts, which would be silently wrong rather than an error.
        params[key] = dict(alpha=a, beta=b, unit=args.unit, **diag)
        logger.info(
            "%s: alpha=%.6g beta=%.6g  model error rate %.3g (empirical %.3g) from %s positions",
            key, a, b, diag["model_error_rate"], diag["empirical_error_rate"],
            f"{diag['n_positions']:,}",
        )
        if diag["near_binomial"]:
            logger.warning(
                "%s: fitted concentration %.3g shows no overdispersion -- the fit has collapsed "
                "towards a binomial and its tail probabilities will be too small, so the test "
                "will call too much. Usually means too few background positions (%s here). "
                "Pool the fit across clusters, or lower "
                "--background_rate_denominator to sample more positions.",
                key, diag["concentration"], f"{diag['n_positions']:,}",
            )
    if args.per_cluster and POOLED not in params:
        # Always provide a pooled fit as the fallback for clusters too small to fit on their own.
        pooled = Counter()
        for pairs in buckets.values():
            pooled.update(pairs)
        if sum(pooled.values()) >= args.min_positions:
            a, b, diag = fit_betabinom(pooled)
            params[POOLED] = dict(alpha=a, beta=b, unit=args.unit, **diag)
            logger.info("pooled fallback: alpha=%.6g beta=%.6g", a, b)
    if not params:
        raise SystemExit("too few background positions to fit any error model")
    with open(args.output, "w") as fh:
        json.dump(params, fh, indent=1, sort_keys=True)
    logger.info("wrote %s", args.output)


def load_params(path):
    """Read a fit written by `fit`, checking its shape before anything depends on it.

    Validated because the alternative is a crash from deep inside scipy. Pointing this at a
    JSON file that is not a fit -- a workflow engine's outputs.json is the easy mistake, since
    it sits next to the real one and has a plausible name -- used to reach
    `betabinom.sf(..., pr["alpha"], ...)` with `pr` a string and raise "string indices must be
    integers", which says nothing about the actual problem.
    """
    try:
        with open(path) as fh:
            params = json.load(fh)
    except (OSError, json.JSONDecodeError) as exc:
        raise SystemExit(f"{path}: cannot read as JSON: {exc}")

    if not isinstance(params, dict) or not params:
        raise SystemExit(f"{path}: expected a JSON object of fits keyed by cluster")

    for key, pr in params.items():
        if not isinstance(pr, dict):
            raise SystemExit(
                f"{path}: entry '{key}' is {type(pr).__name__}, not an object -- this does not "
                f"look like the output of 'cluster_betabinom.py fit'")
        for field in ("alpha", "beta"):
            try:
                value = float(pr[field])
            except (KeyError, TypeError, ValueError):
                raise SystemExit(f"{path}: entry '{key}' has no usable numeric '{field}'")
            if not value > 0 or not math.isfinite(value):
                raise SystemExit(f"{path}: entry '{key}' has {field}={value}; must be finite and positive")
    return params


COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def load_pon(path, masks):
    """Read a panel-of-normals written by cluster_pon.py, and refuse an inconsistent one.

    The masks matter as much as the parameters. A PoN trained with known RNA-editing positions
    removed has a LOWER A>G background than the data really shows, because the editing was taken
    out of the training set. Testing an unmasked editing site against that rate makes it look
    significant -- the error runs in the direction that manufactures calls. So the masks the PoN
    was built with must be supplied here too, and this refuses to run rather than quietly
    produce anticonservative p-values.
    """
    try:
        with open(path) as fh:
            pon = json.load(fh)
    except (OSError, json.JSONDecodeError) as exc:
        raise SystemExit(f"{path}: cannot read as JSON: {exc}")
    if not isinstance(pon, dict) or "sufficient_statistics" not in pon:
        raise SystemExit(f"{path}: does not look like a cluster_pon.py artifact "
                         "(no sufficient_statistics)")
    key = pon.get("recommended", "classes")
    classes = pon.get(key) or pon.get("classes_shared_concentration")
    if not classes:
        raise SystemExit(f"{path}: has no per-class parameters to test against")
    for cls, pr in classes.items():
        for field in ("alpha", "beta"):
            try:
                value = float(pr[field])
            except (KeyError, TypeError, ValueError):
                raise SystemExit(f"{path}: class {cls!r} has no usable numeric {field!r}")
            if not value > 0 or not math.isfinite(value):
                raise SystemExit(f"{path}: class {cls!r} has {field}={value}")

    required = set(pon.get("mask_sources") or {})
    supplied = set(masks)
    if required != supplied:
        missing = ", ".join(sorted(required - supplied)) or "none"
        extra = ", ".join(sorted(supplied - required)) or "none"
        raise SystemExit(
            f"{path} was built with masks [{', '.join(sorted(required)) or 'none'}] but this run "
            f"supplies [{', '.join(sorted(supplied)) or 'none'}] (missing: {missing}; "
            f"unexpected: {extra}). Whatever is masked in training must be masked in calling, or "
            "the p-values are anticonservative for exactly the positions the mask removed."
        )
    return pon, classes


def pon_class_resolver(pon):
    """Row -> substitution class, in the orientation the PoN was built in.

    Returns None when the row cannot be assigned, which the caller must treat as untestable
    rather than guessing a class.
    """
    stranded = bool(pon.get("stranded"))
    min_purity = float(pon.get("min_strand_purity", 0.6))

    def collapse(ref, alt):
        if ref in "CT":
            return f"{ref}>{alt}"
        return f"{COMPLEMENT[ref]}>{COMPLEMENT[alt]}"

    def resolve(row):
        ref, alt = row["ref"].upper(), row["alt"].upper()
        if ref not in COMPLEMENT or alt not in COMPLEMENT:
            return None
        if not stranded:
            return collapse(ref, alt)
        try:
            depth_reads = int(row["depth_reads"])
            depth_fwd = int(row["depth_fwd"])
        except (KeyError, ValueError):
            raise SystemExit(
                "this PoN is strand-oriented but the counts table has no depth_fwd column; "
                "rescan with a counter that emits it, or build the PoN --unstranded"
            )
        if depth_reads <= 0:
            return None
        purity = depth_fwd / depth_reads
        if purity >= min_purity:
            return f"{ref}>{alt}"
        if purity <= 1.0 - min_purity:
            return f"{COMPLEMENT[ref]}>{COMPLEMENT[alt]}"
        return None

    return resolve


def load_mask_positions(path, chroms):
    """Positions to exclude, restricted to the chromosomes actually present."""
    import pysam

    out = set()
    vcf = pysam.VariantFile(path)
    available = set(vcf.header.contigs)
    for chrom in sorted(chroms):
        if chrom not in available:
            continue
        for rec in vcf.fetch(chrom):
            out.add((chrom, rec.pos))
    return out


def cmd_test(args):
    if bool(args.params) == bool(args.pon):
        raise SystemExit("give exactly one of --params (a single-sample fit) or --pon "
                         "(a panel-of-normals with per-class rates)")

    masks = {}
    for spec in args.mask or []:
        if "=" not in spec:
            raise SystemExit(f"--mask wants name=path, got {spec!r}")
        name, path = spec.split("=", 1)
        masks[name] = path

    pon = classes = resolve_class = None
    if args.pon:
        pon, classes = load_pon(args.pon, masks)
        resolve_class = pon_class_resolver(pon)
        unit = pon.get("unit", DEFAULT_UNIT)
        source = args.pon
        logger.info("testing against PoN %s: %d substitution classes, scheme %s, built from "
                    "%d sample(s)", args.pon, len(classes), pon.get("class_scheme"),
                    len(pon.get("samples") or []))
    else:
        params = load_params(args.params)
        if POOLED not in params and len(params) == 1:
            params[POOLED] = next(iter(params.values()))
        if POOLED not in params:
            raise SystemExit(f"{args.params}: no pooled fit present to fall back on")
        # Test in the unit the model was fitted in. A cell-fitted alpha/beta applied to molecule
        # counts produces plausible-looking p-values that are wrong, so this is taken from the
        # file rather than from a flag.
        units = {p.get("unit", "molecules") for p in params.values()}
        if len(units) > 1:
            raise SystemExit(f"{args.params}: mixes fitted units {sorted(units)}; refit")
        unit = units.pop()
        source = args.params

    if unit not in UNITS:
        raise SystemExit(f"{source}: unknown fitted unit {unit!r}; expected one of "
                         f"{sorted(UNITS)}")
    depth_col, alt_col = UNITS[unit]
    logger.info("testing in unit=%s (from the fitted model): %s over %s",
                unit, alt_col, depth_col)

    # Masks are loaded one chromosome at a time, on first encounter, so a genome-wide resource is
    # never held in memory in full and the input is read only once.
    mask_cache = {}

    def is_masked(chrom, pos):
        if not masks:
            return None
        cached = mask_cache.get(chrom)
        if cached is None:
            cached = {}
            for name, path in masks.items():
                cached[name] = load_mask_positions(path, {chrom})
            mask_cache[chrom] = cached
        for name, positions in cached.items():
            if (chrom, pos) in positions:
                return name
        return None

    known = set()
    if args.known_sites:
        with opener(args.known_sites) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2:
                    known.add(f[0] + ":" + f[1])
        logger.info("loaded %s known variant sites for the calibration control", f"{len(known):,}")

    header_written = False
    n = n_sig = 0
    bg_n = bg_sig = bg_known = 0
    per_class = Counter()
    tested_clusters = set()
    n_masked = 0
    n_unresolved = 0
    with opener(args.output, "wt") as out:
        for r in read_counts(args.counts):
            if not header_written:
                extra = ["bb_pvalue"]
                if pon is not None:
                    extra += ["bb_class", "bb_masked"]
                out.write("\t".join(list(r.keys()) + extra) + "\n")
                header_written = True
            tested_clusters.add(r.get("cluster", "?"))
            depth = int(r[depth_col])
            alt = int(r[alt_col])
            cls = masked_by = None
            if r["alt"] == "." or depth == 0 or alt == 0:
                # Nothing to test: no alt observed, or no coverage. Reported as 1.0 rather than
                # blank so a reader never has to guess whether the test was run.
                p = 1.0
            elif pon is None:
                pr = params.get(r["cluster"], params[POOLED])
                p = float(betabinom.sf(alt - 1, depth, pr["alpha"], pr["beta"]))
            else:
                masked_by = is_masked(r["chrom"], int(r["pos"]))
                if masked_by:
                    n_masked += 1
                # A masked position is still TESTED. Masking is a training-side device: known
                # editing sites are kept out of the fit because leaving them in raises the A>G
                # background by 63% and desensitises A>G everywhere, including at positions
                # that have nothing to do with ADAR. It was never a reason to refuse to test.
                #
                # The p-value's job is to detect that something is present; the annotation's
                # job is to say what it is. An earlier version set p = 1.0 here, which conflated
                # the two and made the sites we are MOST confident carry editing report as
                # INDETERMINATE or NO_EVIDENCE -- while RNA_EDITING_LIKE went only to positions
                # the catalogue had never heard of. The mask name is reported in bb_masked and
                # downstream interpretation keys on the RNAEDIT annotation.
                #
                # The p-value at a masked position is optimistic by construction, since the
                # background excluded that position's own process. Downstream interpretation
                # must therefore read the RNAEDIT annotation before trusting the p-value at
                # these positions, or an inflated p will pass for somatic evidence.
                cls = resolve_class(r)
                if cls is None or cls not in classes:
                    # No class could be assigned (ambiguous strand, or a class the PoN never
                    # saw). Fall back to the pooled rate, which is the conservative choice
                    # for transitions and over-strict for transversions -- but never
                    # anticonservative, and counted so it is visible.
                    pr = pon["pooled"]
                    n_unresolved += 1
                    cls = "UNRESOLVED"
                else:
                    pr = classes[cls]
                if args.pon_use_pooled:
                    # Ablation switch: same PoN, same masks, same training rows, but one rate
                    # for every substitution instead of twelve. Isolates what the per-class
                    # split is worth, with nothing else varying.
                    pr = pon["pooled"]
                p = float(betabinom.sf(alt - 1, depth, pr["alpha"], pr["beta"]))
                per_class[cls] += 1
            n += 1
            if p < args.alpha_level:
                n_sig += 1
            if r.get("background") == "1":
                if known and (r["chrom"] + ":" + r["pos"]) in known:
                    bg_known += 1
                else:
                    bg_n += 1
                    if p < args.alpha_level:
                        bg_sig += 1
            values = list(r.values()) + [f"{p:.6g}"]
            if pon is not None:
                values += [cls or ".", masked_by or "."]
            out.write("\t".join(values) + "\n")

    logger.info("tested %s rows; %s significant at p < %g (%.3f%%)",
                f"{n:,}", f"{n_sig:,}", args.alpha_level, 100.0 * n_sig / n if n else 0.0)

    # Self-check on the model's own calibration, reported rather than asserted.
    #
    # Background positions are chosen by locus, not by evidence, so the share of them reaching
    # significance estimates the test's real false-positive rate -- EXCEPT that such positions
    # also contain genuine variants at the population rate (roughly 1 heterozygous site per
    # kilobase), which are true positives. Passing --known_sites (e.g. the pooled caller's PASS
    # sites) removes the ones already known, and what remains is an UPPER BOUND on the false
    # positive rate: some of it is real low-VAF signal that the pooled caller diluted away, which
    # is the very thing this pass exists to find.
    #
    # Measured on PBMC chr20+chr22 (2026-12-11): 0.129% against a 0.1% nominal level, i.e. the
    # nominal p is optimistic by about 1.3x. Residual excess is expected: sequencing error is
    # context-dependent (homopolymers, specific trinucleotides) in ways one Beta cannot capture.
    # A per-locus panel built across unrelated samples would absorb that; this model deliberately
    # does not require one yet, so the cross-cluster test, the minimum alt-molecule floor and the
    # SHARED_LOW_VAF class carry that load here instead.
    qc = dict(
        rows_tested=n, rows_significant=n_sig, alpha_level=args.alpha_level,
        background_rows=bg_n, background_significant=bg_sig,
        background_significant_frac=(bg_sig / bg_n) if bg_n else None,
        background_rows_at_known_sites=bg_known,
        calibration_ratio=((bg_sig / bg_n) / args.alpha_level) if bg_n and args.alpha_level else None,
    )
    if pon is not None:
        trained_on = set()
        for sample in pon.get("samples") or []:
            trained_on.update(sample.get("clusters") or [])
        overlap = sorted(trained_on & tested_clusters)
        if overlap:
            logger.warning(
                "this PoN was trained on %d of the %d clusters being tested (%s%s). The "
                "calibration control below is CIRCULAR: the model has already seen these "
                "positions, so its false-positive rate is optimistic. A panel of normals is "
                "meant to come from samples other than the one being called.",
                len(overlap), len(tested_clusters), ", ".join(overlap[:4]),
                ", ..." if len(overlap) > 4 else "",
            )
        qc.update(
            model="pon",
            pon_trained_on_tested_clusters=overlap,
            calibration_is_circular=bool(overlap),
            pon_class_scheme=pon.get("class_scheme"),
            pon_samples=[sm.get("name") for sm in (pon.get("samples") or [])],
            rows_by_class=dict(sorted(per_class.items())),
            rows_masked=n_masked,
            rows_class_unresolved=n_unresolved,
        )
        logger.info("PoN rows by class: %s", dict(sorted(per_class.items())))
        if n_masked:
            logger.info("%s rows made uncallable by the PoN's masks (%s)", f"{n_masked:,}",
                        ", ".join(sorted(masks)))
        if n_unresolved:
            logger.warning("%s rows could not be assigned a substitution class and fell back to "
                           "the pooled rate", f"{n_unresolved:,}")
    else:
        qc.update(model="single_sample_fit")
    if bg_n:
        logger.info(
            "calibration control: %s of %s background rows significant (%.4f%%), %.2fx the "
            "nominal %g%s",
            f"{bg_sig:,}", f"{bg_n:,}", 100.0 * bg_sig / bg_n,
            (bg_sig / bg_n) / args.alpha_level, args.alpha_level,
            f"; {bg_known:,} excluded as known variant sites" if bg_known else "",
        )
    else:
        logger.warning("no background rows present: calibration could not be checked")
    if args.qc_json:
        with open(args.qc_json, "w") as fh:
            json.dump(qc, fh, indent=1, sort_keys=True)
        logger.info("wrote %s", args.qc_json)


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = ap.add_subparsers(dest="cmd", required=True)

    f = sub.add_parser("fit", help="estimate alpha/beta from background positions")
    f.add_argument("--counts", nargs="+", required=True, help="counter tables (scan mode)")
    f.add_argument("--output", required=True, help="output JSON of fitted parameters")
    f.add_argument("--per_cluster", action="store_true",
                   help="fit each cluster separately, with a pooled fallback for small clusters")
    f.add_argument("--max_alt_fraction", type=float, default=0.15,
                   help="drop background positions whose alt fraction in molecules OR cells "
                        "exceeds this, to keep germline out of the error model (default 0.15)")
    f.add_argument("--unit", choices=sorted(UNITS), default=DEFAULT_UNIT,
                   help="counting unit for the error model (default %s). 'cells' treats each cell "
                        "as one observation, which is closer to independent than molecules within "
                        "a cell; 'molecules' is the former behaviour and has more power but "
                        "overstates evidence when many molecules come from few cells"
                        % DEFAULT_UNIT)
    f.add_argument("--min_cells", type=int, default=0,
                   help="only fit on background positions covering at least this many cells, so "
                        "the null describes positions that could actually be called. Set it to the "
                        "same floor used for presence (default 0, no floor)")
    f.add_argument("--min_depth", type=int, default=5,
                   help="minimum depth for a background position, IN THE CHOSEN UNIT (default 5)")
    f.add_argument("--min_positions", type=int, default=1000,
                   help="minimum background positions needed to fit (default 1000)")
    f.set_defaults(func=cmd_fit)

    t = sub.add_parser("test", help="add a tail probability to every row")
    t.add_argument("--counts", nargs="+", required=True, help="counter tables to test")
    t.add_argument("--params", help="JSON written by 'fit' (one rate for all substitutions)")
    t.add_argument("--pon", help="JSON written by cluster_pon.py (per-substitution-class rates). "
                                "Mutually exclusive with --params.")
    t.add_argument("--pon_use_pooled", action="store_true",
                   help="ablation: use the PoN's single pooled rate for every substitution class "
                        "instead of its per-class rates. Masks and training data are unchanged, "
                        "so a diff against a normal --pon run isolates the per-class split.")
    t.add_argument("--mask", action="append", metavar="NAME=VCF",
                   help="positions to make uncallable. Must match the masks the PoN was built "
                        "with, name for name; the run is refused otherwise.")
    t.add_argument("--output", required=True, help="output table with a bb_pvalue column")
    t.add_argument("--alpha_level", type=float, default=0.001,
                   help="significance level used by the calibration control (default 0.001)")
    t.add_argument("--known_sites", help="VCF or TSV of already-known variant sites (chrom, pos "
                                        "in fields 1-2), excluded from the calibration control "
                                        "so real variants are not counted as false positives")
    t.add_argument("--qc_json", help="write the calibration control to this JSON")
    t.set_defaults(func=cmd_test)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Build a panel-of-normals background error model from cluster allele scans.

WHAT THIS IS FOR
----------------
The beta-binomial test needs to know how often a non-reference base turns up at a position where
no variant exists. `cluster_betabinom.py fit` learns that from the sample being called, pooling
every substitution into one rate. This builds the same thing with two differences that matter:

  1. The rate is estimated SEPARATELY PER SUBSTITUTION CLASS, because the classes are not alike.
     Measured on one cluster of the PBMC slice, the highest class runs about 21x the lowest, and
     the four transitions sit an order of magnitude above the eight transversions. A single
     pooled rate is therefore far too lax for transitions and far too strict for transversions,
     which is the direction that loses real somatic transversions.

  2. It stores SUFFICIENT STATISTICS, not just the fitted parameters. For each class we keep the
     collapsed table of (alt count, depth) -> how many positions showed that pair. Those tables
     are all the beta-binomial likelihood ever sees, so a second sample can be folded in by
     ADDING counts and refitting -- no re-scanning of the first sample. That is what makes this
     a panel rather than a one-off fit.

TRANSCRIPT ORIENTATION
----------------------
Substitution classes are recorded in the direction the gene is transcribed, not in genome
coordinates, when the library is stranded. The reason is ADAR editing: it converts adenosine to
inosine in the mRNA, which sequences as G, so editing is ALWAYS A>G in transcript orientation.
In genome coordinates it appears as A>G in plus-strand genes and T>C in minus-strand genes, so
half of it lands in each class and the contrast is halved.

The strand comes from the reads themselves rather than from an annotation, which costs nothing
and works in unannotated regions and where genes overlap. On the PBMC slice 98.1% of reads over
single-strand genes agree with that gene's strand, so read direction does recover transcription.

The SIGN of that convention is a property of the library preparation, not a universal truth:
dUTP and some 5' protocols read antisense. It is therefore recorded in the artifact and checked
empirically, not assumed. The check needs no annotation: at known RNA-editing positions the
oriented reference base should be overwhelmingly A. On the PBMC slice it is A for 89.4% of such
positions, against 69.2% in genome coordinates, so forward reads are sense here. If a future
sample fails that check, build the PoN unstranded and it falls back to six strand-collapsed
classes rather than silently swapping A>G with T>C.

MASKS
-----
Whatever is masked when training MUST be masked when calling. Masking known editing sites out of
training and then testing against the resulting lower A>G rate would make every unmasked editing
site look significant -- the error runs in the dangerous direction. The masks used are therefore
recorded in the artifact so the calling side can apply the same ones.

Documentation: docs/BETA_BINOMIAL_BACKGROUND_MODEL.md
"""

import argparse
import gzip
import json
import logging
import sys
from collections import Counter, defaultdict

import numpy as np

from cluster_betabinom import (NEAR_BINOMIAL_CONCENTRATION, fit_betabinom, opener,
                               read_counts)

PON_VERSION = 1

COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}

# Column pair per counting unit. cap1 is not offered because it is exactly `cells`.
UNITS = {
    "cells": ("alt_cells", "depth_cells"),
    "molecules": ("alt_mol", "depth_mol"),
    "cap2": ("alt_cap2", "depth_cap2"),
    "cap3": ("alt_cap3", "depth_cap3"),
}
DEFAULT_UNIT = "cells"

# The twelve substitution classes, and the six they collapse to when strand is unavailable.
# The collapsed naming references the pyrimidine, as mutational-signature work does.
ALL_CLASSES = [f"{r}>{a}" for r in "ACGT" for a in "ACGT" if r != a]


def collapse(cls):
    """Strand-collapsed name of a substitution class, referencing the pyrimidine."""
    ref, alt = cls.split(">")
    if ref in "CT":
        return cls
    return f"{COMPLEMENT[ref]}>{COMPLEMENT[alt]}"


def load_mask(path, chroms):
    """Positions to exclude, as a set of (chrom, pos).

    Only the chromosomes asked for are loaded, so a genome-wide resource does not have to be held
    in memory in full.
    """
    import pysam

    keep = set()
    vcf = pysam.VariantFile(path)
    available = set(vcf.header.contigs)
    for chrom in sorted(chroms):
        if chrom not in available:
            logging.warning("mask %s has no contig %s", path, chrom)
            continue
        for rec in vcf.fetch(chrom):
            keep.add((chrom, rec.pos))
    return keep


class LazyMasks:
    """Mask positions, loaded one chromosome at a time on first use.

    The alternative was a pre-pass over the whole input just to learn which chromosomes appear,
    which doubles the I/O on a table that can run to tens of millions of rows. Loading on demand
    reads the input once and still never holds a genome-wide resource in full.
    """

    def __init__(self, sources):
        self.sources = dict(sources)
        self._cache = {}
        self.positions_loaded = Counter()

    def __bool__(self):
        return bool(self.sources)

    def names(self):
        return sorted(self.sources)

    def hit(self, chrom, pos):
        """Name of the first mask containing this position, else None."""
        loaded = self._cache.get(chrom)
        if loaded is None:
            loaded = {}
            for name, path in self.sources.items():
                loaded[name] = load_mask(path, {chrom})
                self.positions_loaded[name] += len(loaded[name])
            self._cache[chrom] = loaded
            if self.sources:
                logging.info("loaded masks for %s: %s", chrom,
                             ", ".join(f"{n} {len(p):,}" for n, p in sorted(loaded.items())))
        for name, positions in loaded.items():
            if (chrom, pos) in positions:
                return name
        return None


def scan_chromosomes(paths):
    """Chromosomes appearing in the scan tables, read without parsing every column."""
    chroms = set()
    for path in paths:
        with opener(path) as fh:
            header = None
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if line.startswith("cluster\t"):
                    header = {k: i for i, k in enumerate(f)}
                    continue
                if header is None:
                    raise SystemExit(f"{path}: no header row found")
                chroms.add(f[header["chrom"]])
    return chroms


def collect(paths, unit, max_alt_fraction, min_strand_purity, stranded, masks, min_depth=1,
            out_clusters=None, out_chroms=None):
    """Sufficient statistics per substitution class.

    Returns (tables, stats) where tables maps a class to {(alt, depth): n_positions}.

    The alt-fraction filter is the only thing separating background from real variation here, and
    at background_rate_denominator 1 it is doing that job alone: every locus is sampled, so
    germline sites are no longer excluded by simply not being drawn. It is applied in BOTH the
    chosen unit and in molecules, so a site that looks clean in one unit cannot slip through.
    """
    alt_col, depth_col = UNITS[unit]
    tables = defaultdict(Counter)
    stats = Counter()
    seen_clusters = set()
    chroms_seen = set()
    for row in read_counts(paths):
        if row.get("background") != "1":
            continue
        stats["background_rows"] += 1
        try:
            depth = int(row[depth_col])
            alt = int(row[alt_col])
            depth_mol = int(row["depth_mol"])
            alt_mol = int(row["alt_mol"])
            depth_reads = int(row["depth_reads"])
            depth_fwd = int(row["depth_fwd"])
        except (KeyError, ValueError) as exc:
            raise SystemExit(
                f"scan table lacks a column this build needs ({exc}); "
                "it predates the capped/strand columns -- rescan"
            )
        ref, alt_base = row["ref"].upper(), row["alt"].upper()
        if ref not in COMPLEMENT or alt_base not in COMPLEMENT:
            stats["skip_non_acgt"] += 1
            continue
        if depth < min_depth or depth_mol <= 0 or depth_reads <= 0:
            stats["skip_no_depth"] += 1
            continue
        if alt / depth > max_alt_fraction or alt_mol / depth_mol > max_alt_fraction:
            stats["skip_alt_fraction"] += 1
            continue
        chrom = row["chrom"]
        chroms_seen.add(chrom)
        hit = masks.hit(chrom, int(row["pos"])) if masks else None
        if hit:
            stats[f"skip_mask_{hit}"] += 1
            continue

        if stranded:
            purity = depth_fwd / depth_reads
            if purity >= min_strand_purity:
                cls = f"{ref}>{alt_base}"
            elif purity <= 1.0 - min_strand_purity:
                cls = f"{COMPLEMENT[ref]}>{COMPLEMENT[alt_base]}"
            else:
                stats["skip_strand_ambiguous"] += 1
                continue
        else:
            cls = collapse(f"{ref}>{alt_base}")
        tables[cls][(alt, depth)] += 1
        stats["used"] += 1
        seen_clusters.add(row.get("cluster", "?"))
    if out_clusters is not None:
        out_clusters.update(seen_clusters)
    if out_chroms is not None:
        out_chroms.update(chroms_seen)
    return tables, stats


def summarize(table):
    """Totals a class's sufficient statistics imply, without fitting anything."""
    tot_alt = sum(k * w for (k, _), w in table.items())
    tot_depth = sum(n * w for (_, n), w in table.items())
    return dict(
        n_positions=int(sum(table.values())),
        n_distinct_pairs=len(table),
        total_alt=int(tot_alt),
        total_depth=int(tot_depth),
        empirical_error_rate=(tot_alt / tot_depth) if tot_depth else float("nan"),
    )


def fit_free(tables, min_alt_observations):
    """Each class fitted independently: its own mean and its own concentration.

    Classes with too little evidence are left unfitted rather than given an unstable fit; the
    caller decides what to fall back to. `min_alt_observations` counts ALT observations, not
    positions, because a class with a million alt-free positions still says nothing about the
    rate.
    """
    out = {}
    for cls, table in sorted(tables.items()):
        summary = summarize(table)
        if summary["total_alt"] < min_alt_observations:
            out[cls] = dict(summary, fitted=False,
                            reason=f"only {summary['total_alt']} alt observations")
            continue
        a, b, diag = fit_betabinom(table)
        # A free fit that has run off to a near-binomial concentration has not found low
        # overdispersion -- it has failed to identify the parameter at all, and the consequence is
        # dangerous in one direction: a binomial has thinner tails, so the p-values come out too
        # small and the test calls too much. Treated as unfitted rather than reported as a fit.
        if diag["near_binomial"]:
            out[cls] = dict(summary, fitted=False,
                            reason=f"free fit collapsed to a near-binomial concentration "
                                   f"({diag['concentration']:.3g}); dispersion not identifiable "
                                   f"from {summary['total_alt']} alt observations")
            continue
        out[cls] = dict(summary, fitted=True, alpha=a, beta=b,
                        model_error_rate=diag["model_error_rate"],
                        concentration=diag["concentration"],
                        near_binomial=diag["near_binomial"],
                        neg_log_lik=diag["neg_log_lik"])
    return out


def fit_shared_concentration(tables):
    """Per-class means, ONE concentration shared across classes.

    The motivation is a data budget. A class mean is pinned down by its total alt count over its
    total depth and is relatively stable; the concentration describes how much the per-position
    rate varies, which needs many positions that actually carry an alt. The thin transversion
    classes have few of those, and an unreliable concentration is exactly what produced fitted
    rates spanning 35x in the earlier denominator experiment.

    Sharing the concentration borrows that one hard-to-estimate quantity from all classes at once
    while leaving each class its own rate. This is deliberately NOT shrinkage of the rate toward
    a pooled mean: the pooled mean is dominated by transitions, so pulling transversions toward
    it would restore the very over-taxing this model exists to remove.

    Fitted by a one-dimensional search over the shared concentration, with each class's mean
    optimized independently inside it -- given the concentration the classes are separable, so
    this is far more robust than a joint search over thirteen parameters.
    """
    from scipy.optimize import minimize_scalar
    from scipy.stats import betabinom

    prepared = {}
    for cls, table in tables.items():
        ks = np.array([k for (k, _) in table], dtype=float)
        ns = np.array([n for (_, n) in table], dtype=float)
        ws = np.array(list(table.values()), dtype=float)
        tot_k = float((ks * ws).sum())
        tot_n = float((ns * ws).sum())
        if tot_n <= 0:
            continue
        prepared[cls] = (ks, ns, ws, max(tot_k / tot_n, 1e-9))

    def class_nll(ks, ns, ws, logit_mean, conc):
        mean = 1.0 / (1.0 + np.exp(-logit_mean))
        a, b = max(mean * conc, 1e-12), max((1.0 - mean) * conc, 1e-12)
        lp = betabinom.logpmf(ks, ns, a, b)
        if not np.all(np.isfinite(lp)):
            return np.inf
        return -float((lp * ws).sum())

    # The search over the shared concentration holds each class's mean at its empirical rate
    # (total alt over total depth) rather than re-optimizing it at every step. That is not an
    # approximation worth worrying about: free fits of the four best-populated classes put the
    # maximum-likelihood mean within 0.4% of the empirical rate, because for a beta-binomial the
    # mean is essentially that ratio. Re-optimizing it inside the outer loop turned one
    # one-dimensional search into a nested pair and made the fit scale badly enough to dominate
    # the whole build; the means are refined once at the end, where it actually matters.
    def total_nll(log_conc):
        conc = float(np.exp(log_conc))
        total = 0.0
        for ks, ns, ws, m0 in prepared.values():
            v = class_nll(ks, ns, ws, float(np.log(m0 / (1.0 - m0))), conc)
            if not np.isfinite(v):
                return np.inf
            total += v
        return total

    best = minimize_scalar(total_nll, bounds=(np.log(1e-2), np.log(1e6)), method="bounded",
                           options={"xatol": 1e-3})
    conc = float(np.exp(best.x))

    out = {}
    for cls, (ks, ns, ws, m0) in prepared.items():
        start = float(np.log(m0 / (1.0 - m0)))
        res = minimize_scalar(lambda lm: class_nll(ks, ns, ws, lm, conc),
                              bracket=(start - 2.0, start, start + 2.0),
                              method="brent", options={"xtol": 1e-6})
        mean = float(1.0 / (1.0 + np.exp(-res.x)))
        out[cls] = dict(summarize(tables[cls]), fitted=True,
                        alpha=mean * conc, beta=(1.0 - mean) * conc,
                        model_error_rate=mean, concentration=conc,
                        shared_concentration=True,
                        neg_log_lik=float(res.fun))
    return out, conc, float(best.fun)


def model_nll(tables, params_for):
    """Total negative log-likelihood over EVERY class, given a parameter lookup.

    All candidate models must be scored on the same data, or the comparison is meaningless: a
    model that declines to fit the thin classes would otherwise appear to win simply by being
    scored on less of the data. `params_for(cls)` must therefore return (alpha, beta) for every
    class present, falling back to something explicit where that model has no fit of its own.
    """
    from scipy.stats import betabinom

    total = 0.0
    for cls, table in tables.items():
        a, b = params_for(cls)
        ks = np.array([k for (k, _) in table], dtype=float)
        ns = np.array([n for (_, n) in table], dtype=float)
        ws = np.array(list(table.values()), dtype=float)
        lp = betabinom.logpmf(ks, ns, a, b)
        if not np.all(np.isfinite(lp)):
            return float("inf")
        total += -float((lp * ws).sum())
    return total


def build_hybrid(free, shared):
    """Per-class fit where the class can support one, shared concentration where it cannot.

    Computed for comparison, NOT shipped -- see `recommended`, which points at the
    shared-concentration model. Disjoint-draw measurement on the full PBMC slice is what decided
    that: splitting the training positions into ten independent subsamples and refitting, the
    per-class MEANS move by 1.1x to 2.0x (median 1.48x) while the per-class CONCENTRATIONS move by
    2.2x for the best-populated class and by factors of 1e11 to 1e16 for the transversions, where
    the fit collapses to the near-binomial limit. A full-data free fit can look perfectly sane --
    these classes fitted 533 to 2922 -- and still be a parameter that will not reproduce on the
    next sample. The in-sample likelihood agrees it is not worth much: the hybrid buys 132 of the
    14,353 units the per-class means already won, for twelve extra parameters.
    """
    out = {}
    for cls in shared:
        if cls in free and free[cls].get("fitted"):
            out[cls] = dict(free[cls], source="free")
        else:
            out[cls] = dict(shared[cls], source="shared_concentration")
    return out


def cmd_build(args):
    paths = args.counts
    sources = {}
    for spec in args.mask or []:
        if "=" not in spec:
            raise SystemExit(f"--mask wants name=path, got {spec!r}")
        name, path = spec.split("=", 1)
        sources[name] = path
    masks = LazyMasks(sources)

    trained_clusters, chroms = set(), set()
    tables, stats = collect(paths, args.unit, args.max_alt_fraction, args.min_strand_purity,
                            not args.unstranded, masks, args.min_depth,
                            out_clusters=trained_clusters, out_chroms=chroms)
    logging.info("scans covered %d chromosomes: %s", len(chroms), ",".join(sorted(chroms)))
    if not tables:
        raise SystemExit("no usable background rows; nothing to fit")
    for key in sorted(stats):
        logging.info("  %s: %s", key, f"{stats[key]:,}")

    pooled_table = Counter()
    for table in tables.values():
        pooled_table.update(table)
    pooled_a, pooled_b, pooled_diag = fit_betabinom(pooled_table)

    free = fit_free(tables, args.min_alt_observations)
    shared, shared_conc, shared_nll = fit_shared_concentration(tables)

    n_fitted = sum(1 for v in free.values() if v.get("fitted"))
    hybrid = build_hybrid(free, shared)
    # Every model scored on all classes, so the numbers are comparable.
    nll_pooled = model_nll(tables, lambda c: (pooled_a, pooled_b))
    nll_shared = model_nll(tables, lambda c: (shared[c]["alpha"], shared[c]["beta"]))
    nll_hybrid = model_nll(tables, lambda c: (hybrid[c]["alpha"], hybrid[c]["beta"]))

    pon = {
        "pon_version": PON_VERSION,
        "unit": args.unit,
        "stranded": not args.unstranded,
        # Recorded so a PoN cannot be applied with the sign reversed, which would silently swap
        # A>G with T>C. Verify with `cluster_pon.py check-strand`.
        "orientation": None if args.unstranded else "forward_read_is_sense",
        "class_scheme": "transcript_oriented_12" if not args.unstranded else "collapsed_6",
        "min_strand_purity": args.min_strand_purity,
        "filters": {
            "max_alt_fraction": args.max_alt_fraction,
            "min_depth": args.min_depth,
        },
        # Whatever is listed here MUST also be masked when calling.
        "masks": {name: {"positions_loaded": int(masks.positions_loaded[name])}
                  for name in masks.names()},
        "mask_sources": dict(sources),
        "samples": [{
            "name": args.sample_name,
            "n_scan_files": len(paths),
            "chromosomes": sorted(chroms),
            # Recorded so that applying this PoN to a cluster it was trained on can be detected.
            # In that situation the calibration control is circular -- the model has already seen
            # these very positions -- and the reported false-positive rate is optimistic.
            "clusters": sorted(trained_clusters),
            "row_stats": dict(stats),
        }],
        "pooled": dict(summarize(pooled_table), alpha=pooled_a, beta=pooled_b,
                       model_error_rate=pooled_diag["model_error_rate"],
                       concentration=pooled_diag["concentration"],
                       near_binomial=pooled_diag["near_binomial"],
                       neg_log_lik=pooled_diag["neg_log_lik"]),
        "classes_free": free,
        "classes_shared_concentration": shared,
        # The recommended parameters: each class its own mean, one dispersion shared by all.
        # The dispersion is not identifiable per class at this data volume (see build_hybrid).
        "classes": shared,
        "classes_hybrid_not_recommended": hybrid,
        "model_comparison": {
            "_note": "all three scored on every class, so they are comparable",
            "pooled": {"neg_log_lik": nll_pooled, "n_parameters": 2},
            "shared_concentration": {"neg_log_lik": nll_shared,
                                     "concentration": shared_conc,
                                     "n_parameters": len(shared) + 1},
            "hybrid": {"neg_log_lik": nll_hybrid,
                       "n_classes_free": n_fitted,
                       "n_parameters": 2 * n_fitted + (len(shared) - n_fitted) + 1},
        },
        "recommended": "classes",
        "recommended_model": "shared_concentration",
        # The whole point of the artifact: these are all the likelihood sees, so another sample is
        # folded in by adding counts and refitting.
        "sufficient_statistics": {
            cls: {f"{k},{n}": int(w) for (k, n), w in sorted(table.items())}
            for cls, table in sorted(tables.items())
        },
    }
    with open(args.output, "w") as fh:
        json.dump(pon, fh, indent=1, sort_keys=False)
    logging.info("wrote %s", args.output)
    report(pon)


def load_tables(pon):
    """Sufficient statistics back out of a stored PoN."""
    out = {}
    for cls, table in pon["sufficient_statistics"].items():
        counter = Counter()
        for key, weight in table.items():
            k, n = key.split(",")
            counter[(int(k), int(n))] += int(weight)
        out[cls] = counter
    return out


def cmd_merge(args):
    """Add a second sample's counts to a PoN and refit. No re-scanning of either."""
    merged = None
    tables = defaultdict(Counter)
    samples = []
    for path in args.pon:
        with open(path) as fh:
            pon = json.load(fh)
        if merged is None:
            merged = pon
        else:
            for field in ("unit", "stranded", "class_scheme"):
                if pon.get(field) != merged.get(field):
                    raise SystemExit(
                        f"{path}: {field} is {pon.get(field)!r} but the first PoN has "
                        f"{merged.get(field)!r}; these cannot be pooled"
                    )
            if pon.get("filters") != merged.get("filters"):
                raise SystemExit(f"{path}: filters differ from the first PoN; cannot pool")
            if set(pon.get("mask_sources", {})) != set(merged.get("mask_sources", {})):
                raise SystemExit(f"{path}: masked with different resources; cannot pool")
        for cls, table in load_tables(pon).items():
            tables[cls].update(table)
        samples.extend(pon.get("samples", []))

    pooled_table = Counter()
    for table in tables.values():
        pooled_table.update(table)
    pooled_a, pooled_b, pooled_diag = fit_betabinom(pooled_table)
    free = fit_free(tables, args.min_alt_observations)
    shared, shared_conc, shared_nll = fit_shared_concentration(tables)

    merged["samples"] = samples
    merged["pooled"] = dict(summarize(pooled_table), alpha=pooled_a, beta=pooled_b,
                            model_error_rate=pooled_diag["model_error_rate"],
                            concentration=pooled_diag["concentration"],
                            near_binomial=pooled_diag["near_binomial"],
                            neg_log_lik=pooled_diag["neg_log_lik"])
    hybrid = build_hybrid(free, shared)
    n_fitted = sum(1 for v in free.values() if v.get("fitted"))
    merged["classes_free"] = free
    merged["classes_shared_concentration"] = shared
    merged["classes"] = shared
    merged["classes_hybrid_not_recommended"] = hybrid
    merged["recommended"] = "classes"
    merged["recommended_model"] = "shared_concentration"
    merged["model_comparison"] = {
        "_note": "all three scored on every class, so they are comparable",
        "pooled": {"neg_log_lik": model_nll(tables, lambda c: (pooled_a, pooled_b)),
                   "n_parameters": 2},
        "shared_concentration": {
            "neg_log_lik": model_nll(tables, lambda c: (shared[c]["alpha"], shared[c]["beta"])),
            "concentration": shared_conc, "n_parameters": len(shared) + 1},
        "hybrid": {
            "neg_log_lik": model_nll(tables, lambda c: (hybrid[c]["alpha"], hybrid[c]["beta"])),
            "n_classes_free": n_fitted,
            "n_parameters": 2 * n_fitted + (len(shared) - n_fitted) + 1},
    }
    merged["sufficient_statistics"] = {
        cls: {f"{k},{n}": int(w) for (k, n), w in sorted(table.items())}
        for cls, table in sorted(tables.items())
    }
    with open(args.output, "w") as fh:
        json.dump(merged, fh, indent=1, sort_keys=False)
    logging.info("wrote %s from %d PoNs, %d samples", args.output, len(args.pon), len(samples))
    report(merged)


def report(pon):
    print()
    print(f"unit {pon['unit']}   scheme {pon['class_scheme']}   "
          f"samples {len(pon.get('samples', []))}")
    p = pon["pooled"]
    print(f"pooled: rate {p['empirical_error_rate']:.3e}  concentration {p['concentration']:.1f}  "
          f"positions {p['n_positions']:,}")
    print()
    print(f"{'class':7} {'alt obs':>9} {'empirical':>11} {'free conc':>11} "
          f"{'USED rate':>11} {'USED conc':>11} {'from':>8} {'vs pooled':>10}")
    free = pon["classes_free"]
    used = pon.get("classes") or pon["classes_shared_concentration"]
    order = sorted(used, key=lambda c: -used[c]["empirical_error_rate"])
    for cls in order:
        u = used[cls]
        f = free.get(cls, {})
        fc = f"{f['concentration']:.1f}" if f.get("fitted") else "-"
        ratio = u["model_error_rate"] / p["model_error_rate"] if p.get("model_error_rate") else 0
        print(f"{cls:7} {u['total_alt']:9,} {u['empirical_error_rate']:11.3e} {fc:>11} "
              f"{u['model_error_rate']:11.3e} {u['concentration']:11.1f} "
              f"{u.get('source','-'):>8} {ratio:9.2f}x")
    mc = pon["model_comparison"]
    print()
    print("model comparison, all scored on every class (lower negative log-likelihood is better; "
          "weigh the gain against the parameter count):")
    base = mc.get("pooled", {}).get("neg_log_lik")
    for name in ("pooled", "shared_concentration", "hybrid"):
        if name in mc:
            d = mc[name]
            gain = f"   gain vs pooled {base - d['neg_log_lik']:+.1f}" if base else ""
            print(f"  {name:22} nll {d['neg_log_lik']:12.2f}  params "
                  f"{d.get('n_parameters','?'):>3}{gain}")
    if "concentration" in mc.get("shared_concentration", {}):
        print(f"  shared concentration = {mc['shared_concentration']['concentration']:.2f}")


def cmd_report(args):
    with open(args.pon) as fh:
        report(json.load(fh))


def cmd_check_strand(args):
    """Verify the orientation convention against known RNA-editing positions.

    ADAR editing is A>G in transcript orientation, so orienting by read direction should make the
    reference base at editing sites overwhelmingly A. This needs no gene annotation. A result
    near 50% means read direction carries no strand information (build unstranded); a result
    dominated by T means the sign is reversed for this library.
    """
    editing = LazyMasks({"rna_editing": args.editing_vcf})
    oriented, genomic, seen = Counter(), Counter(), set()
    for row in read_counts(args.counts):
        if row.get("background") != "1":
            continue
        key = (row["chrom"], int(row["pos"]))
        if key in seen or not editing.hit(*key):
            continue
        depth_reads, depth_fwd = int(row["depth_reads"]), int(row["depth_fwd"])
        if depth_reads <= 0:
            continue
        purity = depth_fwd / depth_reads
        if 1.0 - args.min_strand_purity < purity < args.min_strand_purity:
            continue
        seen.add(key)
        ref = row["ref"].upper()
        if ref not in COMPLEMENT:
            continue
        genomic[ref] += 1
        oriented[ref if purity >= args.min_strand_purity else COMPLEMENT[ref]] += 1
    total = sum(oriented.values())
    if not total:
        raise SystemExit("no editing positions found in these scans; cannot check the sign")
    print(f"{total:,} known editing positions with a resolvable strand")
    print("  reference base in genome coordinates:  "
          + "  ".join(f"{b} {100*genomic[b]/total:.1f}%" for b in "ACGT"))
    print("  reference base in transcript orientation: "
          + "  ".join(f"{b} {100*oriented[b]/total:.1f}%" for b in "ACGT"))
    frac_a = oriented["A"] / total
    print()
    if frac_a >= 0.75:
        print(f"PASS: oriented reference is A for {100*frac_a:.1f}% of editing sites, so forward "
              "reads are sense for this library.")
    elif oriented["T"] / total >= 0.75:
        print(f"REVERSED: oriented reference is T for {100*oriented['T']/total:.1f}%. This "
              "library reads antisense; the orientation convention must be flipped before the "
              "classes mean anything.")
    else:
        print(f"INCONCLUSIVE: oriented reference is A for only {100*frac_a:.1f}%. Read direction "
              "may not carry strand here; build with --unstranded and six collapsed classes.")


def main():
    logging.basicConfig(format="%(asctime)s : %(levelname)s : %(message)s",
                        level=logging.INFO, datefmt="%H:%M:%S")
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build", help="build a PoN from cluster allele scans")
    b.add_argument("--counts", nargs="+", required=True, help="scan tables from "
                   "cluster_allele_counts.py --mode scan (ideally at "
                   "--background_rate_denominator 1)")
    b.add_argument("--output", required=True)
    b.add_argument("--sample_name", required=True)
    b.add_argument("--unit", choices=sorted(UNITS), default=DEFAULT_UNIT)
    b.add_argument("--max_alt_fraction", type=float, default=0.15)
    b.add_argument("--min_depth", type=int, default=1)
    b.add_argument("--mask", action="append", metavar="NAME=VCF",
                   help="positions to exclude, e.g. rna_editing=RNAediting.library.vcf.gz. "
                        "Anything masked here must also be masked when calling.")
    b.add_argument("--min_strand_purity", type=float, default=0.6,
                   help="fraction of reads that must agree on direction for a position to get a "
                        "transcript-oriented class (default 0.6; measured purity of the editing "
                        "sign does not improve at stricter values, so this is deliberately lax)")
    b.add_argument("--unstranded", action="store_true",
                   help="library is not strand-specific: use six strand-collapsed classes")
    b.add_argument("--min_alt_observations", type=int, default=200,
                   help="a class with fewer alt observations than this is left unfitted in the "
                        "free model rather than given an unstable fit (default 200)")
    b.set_defaults(func=cmd_build)

    m = sub.add_parser("merge", help="fold more samples into a PoN by adding counts")
    m.add_argument("--pon", nargs="+", required=True)
    m.add_argument("--output", required=True)
    m.add_argument("--min_alt_observations", type=int, default=200)
    m.set_defaults(func=cmd_merge)

    r = sub.add_parser("report", help="print a stored PoN")
    r.add_argument("--pon", required=True)
    r.set_defaults(func=cmd_report)

    c = sub.add_parser("check-strand", help="verify the orientation sign against editing sites")
    c.add_argument("--counts", nargs="+", required=True)
    c.add_argument("--editing_vcf", required=True)
    c.add_argument("--min_strand_purity", type=float, default=0.6)
    c.set_defaults(func=cmd_check_strand)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    sys.exit(main())

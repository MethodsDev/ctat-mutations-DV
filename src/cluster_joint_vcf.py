#!/usr/bin/env python3
"""Build the catalogue of sites to measure, then the joint cluster VCF.

Two subcommands, run either side of the re-measurement pass:

  sites   union every caller's sites -- the full-sample DeepVariant run, each cluster's
          DeepVariant run, and the per-cluster scan -- into one biallelic, sites-only VCF.
          That VCF is what every cluster is then re-measured against, and what gets annotated.

  build   merge the per-cluster evidence tables, each cluster's DeepVariant FILTER and the site
          annotations into one multi-sample VCF, clusters as samples plus the pooled sample.

Why the union has to be re-measured rather than just concatenated: a variant discovered in one
cluster has no record in the others, and a hole in the matrix cannot be told apart from solid
reference. Re-measurement fills every cell, so "absent here" becomes a statement with evidence
behind it.

This stops at detection and annotation. A cluster is marked as carrying a variant when its alt
molecules exceed the fitted background error (beta-binomial test) and meet floors on alt
molecules and alt cells; nothing more is inferred. Interpreting the pattern -- germline, somatic,
truncal, subclonal -- belongs to a separate downstream step that reads this VCF.
"""

import argparse
import gzip
import json
import logging
import math
import os
import re
import sys
from collections import defaultdict


class TaggedIntervals:
    """Named regions from a BED whose 4th column is a tag, looked up by position.

    Used to flag the immune loci -- HLA, the extended MHC, and the IG/TR (BCR/TCR) clusters --
    in INFO/IMMUNE_LOCUS. Variants there need care downstream: V(D)J recombination and somatic
    hypermutation generate dense real sequence change that is not a somatic mutation in the usual
    sense, and reads from a divergent germline allele mismap onto the reference segment, which
    produces the same dense clusters from a different cause.

    Measured on PB_PBMC_5p chr20+chr22: 44 of 100 variants that an earlier classifier called
    somatic and shared fell in these loci, at chr22:22410055-22410240 (15 in 185 bp, all VAF 1.0)
    and chr22:22712910-22713167 (26 in 257 bp). The blocks total 8.39 Mb, 0.27% of the genome.
    """

    def __init__(self, path):
        import bisect
        self._bisect = bisect
        self.starts, self.ends, self.tags = defaultdict(list), defaultdict(list), defaultdict(list)
        self.n = 0
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt") as fh:
            for line in fh:
                if line.startswith(("#", "track", "browser")):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 3:
                    continue
                self.starts[f[0]].append(int(f[1]))
                self.ends[f[0]].append(int(f[2]))
                self.tags[f[0]].append(f[3] if len(f) > 3 else "region")
                self.n += 1
        for c in self.starts:
            order = sorted(range(len(self.starts[c])), key=lambda i: self.starts[c][i])
            self.starts[c] = [self.starts[c][i] for i in order]
            self.ends[c] = [self.ends[c][i] for i in order]
            self.tags[c] = [self.tags[c][i] for i in order]
        logger.info("loaded %s tagged intervals from %s", f"{self.n:,}", path)

    def hit(self, chrom, pos1):
        st = self.starts.get(chrom)
        if not st:
            return None
        i = self._bisect.bisect_right(st, pos1 - 1) - 1
        if i >= 0 and pos1 - 1 < self.ends[chrom][i]:
            return self.tags[chrom][i]
        return None


class AluIntervals:
    """Alu membership by position, written to INFO/IN_ALU as evidence about RNA editing.

    ADAR needs double-stranded RNA, and in the human transcriptome that is overwhelmingly
    supplied by inverted Alu pairs. Measured on this sample's own background: after removing
    every catalogued editing position, transcript-oriented A>G runs 1.248e-03 inside Alu
    against 8.01e-05 in unique sequence, a 15.6-fold enrichment, while every other substitution
    class is enriched only 1.67-2.11x. The A>G excess also carries ADAR's 5' G depletion
    (6.85e-04 at 5'G against 1.33-2.10e-03 at the other neighbours) and carries it ONLY inside
    Alu. So Alu membership is evidence about the process, not a proxy for poor mappability.

    Non-Alu repeats are deliberately excluded: there A>G is enriched 1.67x, the same as the
    classes with no ADAR component, i.e. mapping alone.
    """

    def __init__(self, path):
        import bisect
        self._bisect = bisect
        self.starts, self.ends = defaultdict(list), defaultdict(list)
        self.n = 0
        opener = gzip.open if path.endswith(".gz") else open
        iv = defaultdict(list)
        with opener(path, "rt") as fh:
            for line in fh:
                if line.startswith(("#", "track", "browser")):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 4 or not f[3].startswith("Alu"):
                    continue
                iv[f[0]].append((int(f[1]), int(f[2])))
        for chrom, items in iv.items():
            items.sort()
            merged = []
            for a, b in items:
                if merged and a <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], b))
                else:
                    merged.append([a, b])
            self.starts[chrom] = [a for a, _ in merged]
            self.ends[chrom] = [b for _, b in merged]
            self.n += len(merged)
        logger.info("loaded %s merged Alu intervals from %s", f"{self.n:,}", path)

    def hit(self, chrom, pos1):
        st = self.starts.get(chrom)
        if not st:
            return False
        i = self._bisect.bisect_right(st, pos1 - 1) - 1
        return i >= 0 and pos1 - 1 < self.ends[chrom][i]

logging.basicConfig(
    level=logging.INFO, format="%(asctime)s : %(levelname)s : %(message)s", datefmt="%H:%M:%S"
)
logger = logging.getLogger(__name__)

POOLED_SAMPLE = "POOLED"


def opener(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def contig_sort_key(chrom):
    m = re.fullmatch(r"chr(\d+)", chrom)
    if m:
        return (0, int(m.group(1)), chrom)
    return (1, 0, chrom)


# --------------------------------------------------------------------------- sites

def vcf_sites(path):
    """Biallelic SNV/indel sites from a VCF. Multi-allelic rows are split."""
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                continue
            chrom, pos, ref = f[0], f[1], f[3].upper()
            for alt in f[4].upper().split(","):
                if alt in (".", "*", "") or not re.fullmatch(r"[ACGTN]+", alt):
                    continue
                yield chrom, int(pos), ref, alt


def scan_sites(path, min_alt_mol, min_alt_cells):
    """Candidate SNV sites from a scan table: real alt support, background rows excluded."""
    header = None
    with opener(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if line.startswith("cluster\t"):
                header = f
                continue
            if header is None:
                continue
            r = dict(zip(header, f))
            if r.get("background") == "1" or r["alt"] == ".":
                continue
            if int(r["alt_mol"]) < min_alt_mol or int(r["alt_cells"]) < min_alt_cells:
                continue
            yield r["chrom"], int(r["pos"]), r["ref"], r["alt"]


def vcf_contig_lines(paths):
    """##contig header lines from the first input VCF that declares any."""
    for path in paths:
        lines = []
        with opener(path) as fh:
            for line in fh:
                if line.startswith("##contig="):
                    lines.append(line.rstrip("\n"))
                elif not line.startswith("##"):
                    break
        if lines:
            return lines
    return []


def vcf_header_lines(path, prefixes):
    """Header lines of the given kinds, in file order, from a VCF."""
    if not path:
        return []
    out = []
    with opener(path) as fh:
        for line in fh:
            if not line.startswith("##"):
                break
            if line.startswith(prefixes):
                out.append(line.rstrip("\n"))
    return out


def cmd_sites(args):
    # Which arm found each site is worth keeping: it is the difference between a variant the
    # full-sample caller already had and one that only the per-cluster pass or the scan saw.
    found_in = defaultdict(set)
    sources = {}
    for path in args.vcf or []:
        tag = "pooled" if args.pooled_vcf and os.path.basename(path) in args.pooled_vcf else "cluster_dv"
        n = 0
        for site in vcf_sites(path):
            found_in[site].add(tag)
            n += 1
        sources[os.path.basename(path)] = n
        logger.info("%s: %s sites", os.path.basename(path), f"{n:,}")
    for path in args.scan or []:
        n = 0
        for site in scan_sites(path, args.min_alt_mol, args.min_alt_cells):
            found_in[site].add("scan")
            n += 1
        sources[os.path.basename(path)] = n
        logger.info("%s: %s scan candidates", os.path.basename(path), f"{n:,}")

    ordered = sorted(found_in, key=lambda s: (contig_sort_key(s[0]), s[1], s[2], s[3]))
    contigs = vcf_contig_lines(list(args.vcf or []))
    with opener(args.output, "wt") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write("##source=ctat-mutations-DV cluster_joint_vcf.py sites\n")
        for line in contigs:
            out.write(line + "\n")
        # A real, declared INFO field rather than a bare ".". The annotation chain APPENDS to
        # whatever INFO it finds, so a "." here becomes ".;Entropy=1.449" one step later, and the
        # next tool to parse that reads "." as a tag name and stops:
        #     [W::vcf_parse_info] INFO '.' is not defined in the header, assuming Type=String
        #     [W::bcf_hrec_check] Invalid tag name: "."
        # which is what aborted a downstream annotation step on this catalogue. 2,309 of 16,170 rows
        # carried the malformed INFO. Writing a declared field keeps every record valid for
        # everything downstream, and records where the site came from.
        out.write('##INFO=<ID=FOUND_IN,Number=.,Type=String,Description="Which arm nominated this '
                  'site: pooled (full-sample caller), cluster_dv (per-cluster caller), '
                  'scan (per-cluster beta-binomial scan)">\n')
        for path in args.vcf or []:
            out.write(f"##clusterGuidedSource=vcf:{os.path.basename(path)}\n")
        for path in args.scan or []:
            out.write(f"##clusterGuidedSource=scan:{os.path.basename(path)}\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for site in ordered:
            chrom, pos, ref, alt = site
            tags = ",".join(sorted(found_in[site]))
            out.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\tFOUND_IN={tags}\n")
    logger.info("wrote %s union sites to %s", f"{len(ordered):,}", args.output)


# --------------------------------------------------------------------------- build

def read_tested(paths):
    """Per-cluster evidence keyed by (chrom, pos, ref, alt) -> {cluster: row}."""
    ev = defaultdict(dict)
    clusters = []
    for path in paths:
        header = None
        seen_cluster = None
        with opener(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if line.startswith("cluster\t"):
                    header = f
                    continue
                if header is None:
                    continue
                r = dict(zip(header, f))
                if r["alt"] == ".":
                    continue
                seen_cluster = r["cluster"]
                ev[(r["chrom"], int(r["pos"]), r["ref"], r["alt"])][r["cluster"]] = r
        if seen_cluster:
            clusters.append(seen_cluster)
            logger.info("%s: cluster %s", os.path.basename(path), seen_cluster)
    return ev, clusters


def read_annotations(path):
    """INFO strings and IDs from the annotated sites VCF, keyed by variant."""
    ann = {}
    if not path:
        return ann
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            for alt in f[4].upper().split(","):
                ann[(f[0], int(f[1]), f[3].upper(), alt)] = (f[2], f[7])
    logger.info("loaded annotations for %s variants", f"{len(ann):,}")
    return ann


def info_get(info, key):
    m = re.search(rf"(?:^|;){re.escape(key)}=([^;]*)", info or "")
    return m.group(1) if m else None


def info_flag(info, key):
    return bool(re.search(rf"(?:^|;){re.escape(key)}(?:;|=|$)", info or ""))


def vcf_filters(path):
    """(chrom, pos, ref, alt) -> FILTER for every record of a DeepVariant VCF, PASS or not.

    The unfiltered VCF is wanted here, not the PASS subset: RefCall at a site means the caller
    looked and judged it reference, which is different from no record at all.
    """
    filt = {}
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 7:
                continue
            for alt in f[4].upper().split(","):
                if alt in (".", "*", "") or not re.fullmatch(r"[ACGTN]+", alt):
                    continue
                filt[(f[0], int(f[1]), f[3].upper(), alt)] = f[6]
    return filt


def is_present(r, args):
    """The per-cluster detection rule: alt molecules above the fitted background error, with a
    floor on molecules and on cells so one cell or one molecule cannot carry a call."""
    return (float(r.get("bb_pvalue", 1.0)) < args.alpha_level
            and int(r["alt_mol"]) >= args.min_alt_mol
            and int(r["alt_cells"]) >= args.min_alt_cells)


def cmd_build(args):
    alu = AluIntervals(args.alu_bed) if args.alu_bed else None
    immune = TaggedIntervals(args.immune_bed) if args.immune_bed else None

    ev, clusters = read_tested(args.tested)
    clusters = sorted(set(clusters))
    pooled_ev = {}
    if args.pooled_tested:
        pe, _ = read_tested([args.pooled_tested])
        pooled_ev = {k: next(iter(v.values())) for k, v in pe.items()}
        logger.info("pooled evidence for %s variants", f"{len(pooled_ev):,}")

    pooled_pass = set()
    if args.pooled_pass_vcf:
        pooled_pass = set(vcf_sites(args.pooled_pass_vcf))
        logger.info("pooled PASS variants: %s", f"{len(pooled_pass):,}")

    # NAME=path pairs; NAME is a cluster or the pooled sample.
    dv_filters = {}
    for spec in args.dv_vcf or []:
        name, sep, path = spec.partition("=")
        if not sep or not path:
            raise SystemExit(f"--dv_vcf expects NAME=path, got {spec!r}")
        dv_filters[name] = vcf_filters(path)
        logger.info("DeepVariant records for %s: %s", name, f"{len(dv_filters[name]):,}")

    ann = read_annotations(args.annotated_sites_vcf)

    samples = clusters + ([POOLED_SAMPLE] if pooled_ev else [])
    unknown = set(dv_filters) - set(samples)
    if unknown:
        raise SystemExit(f"--dv_vcf names match no sample: {', '.join(sorted(unknown))}")

    n_records = 0
    by_n_present = defaultdict(int)
    by_found_in = defaultdict(int)
    n_pooled_pass = n_immune = n_alu = 0

    with opener(args.output, "wt") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write("##source=ctat-mutations-DV cluster_joint_vcf.py build\n")
        # Contigs and the annotation fields carried over from the annotated catalogue have to be
        # declared, or every record that uses one draws a warning and is read as an untyped
        # string, so a numeric filter such as gnomad_AF>0.01 would compare strings.
        for line in vcf_header_lines(args.annotated_sites_vcf, ("##contig=",)):
            out.write(line + "\n")
        for line in vcf_header_lines(args.annotated_sites_vcf, ("##INFO=", "##FILTER=")):
            out.write(line + "\n")
        # names the panel of normals that PON_N and PON_N_LOWVAF came from
        for line in vcf_header_lines(args.annotated_sites_vcf, ("##ctat_mutations_DV_PoN=",)):
            out.write(line + "\n")
        out.write(f'##clusterGuidedDetection=<alpha_level={args.alpha_level},'
                  f'min_alt_mol={args.min_alt_mol},min_alt_cells={args.min_alt_cells}>\n')
        out.write('##INFO=<ID=N_PRESENT,Number=1,Type=Integer,Description="Clusters where the '
                  'variant is detected: beta-binomial background test significant and the '
                  'alt-molecule and alt-cell floors met (see ##clusterGuidedDetection). '
                  'The pooled sample is not counted">\n')
        out.write('##INFO=<ID=CLUSTERS_PRESENT,Number=.,Type=String,Description="Names of '
                  'clusters where detected">\n')
        out.write('##INFO=<ID=MEDIAN_VAF_PRESENT,Number=1,Type=Float,Description="Median '
                  'molecule allele fraction among clusters where detected">\n')
        out.write('##INFO=<ID=CLUSTERS_DV_PASS,Number=.,Type=String,Description="Clusters whose '
                  'own DeepVariant run called the variant PASS">\n')
        out.write('##INFO=<ID=POOLED_PASS,Number=0,Type=Flag,Description="Variant is PASS in the '
                  'full-sample DeepVariant run">\n')
        out.write('##INFO=<ID=IMMUNE_LOCUS,Number=1,Type=String,Description="Inside an HLA, MHC, '
                  'IG or TR locus; value is the region tag from the immune BED">\n')
        out.write('##INFO=<ID=IN_ALU,Number=0,Type=Flag,Description="Inside an Alu element">\n')
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="0/1 where detected, 0/0 '
                  'where covered and not detected, ./. where no molecule covers the site. A '
                  'detection call, not a genotype">\n')
        out.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Molecule depth">\n')
        out.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Reference and alternate '
                  'molecule counts">\n')
        out.write('##FORMAT=<ID=VAF,Number=1,Type=Float,Description="Alt molecule fraction">\n')
        out.write('##FORMAT=<ID=CELLS,Number=1,Type=Integer,Description="Cells covering">\n')
        out.write('##FORMAT=<ID=ACELLS,Number=1,Type=Integer,Description="Cells carrying alt">\n')
        out.write('##FORMAT=<ID=RDP,Number=1,Type=Integer,Description="Read depth (molecules are '
                  'the unit used for testing; reads shown for reference)">\n')
        out.write('##FORMAT=<ID=BBP,Number=1,Type=Float,Description="Beta-binomial tail '
                  'probability of this alt molecule count under the fitted background error. '
                  'Optimistic at catalogued RNA-editing positions (INFO/RNAEDIT), which the '
                  'background fit excludes">\n')
        out.write('##FORMAT=<ID=DVF,Number=1,Type=String,Description="FILTER of this sample\'s '
                  'own DeepVariant record at the site (PASS, RefCall, NoCall, ...); . where '
                  'DeepVariant wrote no record or was not supplied">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                  + "\t".join(samples) + "\n")

        cluster_set = set(clusters)
        for variant in sorted(ev, key=lambda s: (contig_sort_key(s[0]), s[1], s[2], s[3])):
            chrom, pos, ref, alt = variant
            per_cluster = {cl: r for cl, r in ev[variant].items() if cl in cluster_set}
            vid, info = ann.get(variant, (".", ""))

            present = sorted(cl for cl, r in per_cluster.items() if is_present(r, args))
            vafs = sorted(int(per_cluster[cl]["alt_mol"]) / int(per_cluster[cl]["depth_mol"])
                          for cl in present if int(per_cluster[cl]["depth_mol"]) > 0)
            med_vaf = vafs[len(vafs) // 2] if vafs else 0.0
            dv_pass = sorted(cl for cl in clusters
                             if dv_filters.get(cl, {}).get(variant) == "PASS")

            new_info = [f"N_PRESENT={len(present)}",
                        f"CLUSTERS_PRESENT={','.join(present) or '.'}",
                        f"MEDIAN_VAF_PRESENT={med_vaf:.4f}",
                        f"CLUSTERS_DV_PASS={','.join(dv_pass) or '.'}"]
            if variant in pooled_pass:
                new_info.append("POOLED_PASS")
                n_pooled_pass += 1
            tag = immune.hit(chrom, pos) if immune else None
            if tag:
                new_info.append(f"IMMUNE_LOCUS={tag}")
                n_immune += 1
            if alu and alu.hit(chrom, pos):
                new_info.append("IN_ALU")
                n_alu += 1
            merged_info = ";".join(new_info + ([info] if info and info != "." else []))

            n_records += 1
            by_n_present[len(present)] += 1
            found = info_get(info, "FOUND_IN")
            by_found_in[found or "."] += 1

            cells = []
            for sample in samples:
                r = pooled_ev.get(variant) if sample == POOLED_SAMPLE else per_cluster.get(sample)
                dvf = dv_filters.get(sample, {}).get(variant, ".")
                if r is None:
                    cells.append(f"./.:.:.,.:.:.:.:.:.:{dvf}")
                    continue
                depth = int(r["depth_mol"])
                a = int(r["alt_mol"])
                p = float(r.get("bb_pvalue", 1.0))
                gt = "0/1" if is_present(r, args) else ("0/0" if depth > 0 else "./.")
                vaf = (a / depth) if depth else 0.0
                cells.append(
                    f"{gt}:{depth}:{max(depth - a, 0)},{a}:{vaf:.4f}:"
                    f"{r['depth_cells']}:{r['alt_cells']}:{r['depth_reads']}:{p:.3g}:{dvf}"
                )
            out.write(
                f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t.\t.\t{merged_info}\t"
                "GT:DP:AD:VAF:CELLS:ACELLS:RDP:BBP:DVF\t" + "\t".join(cells) + "\n"
            )

    logger.info("samples: %s", ", ".join(samples))
    logger.info("records: %s; pooled PASS %s; immune %s; Alu %s", f"{n_records:,}",
                f"{n_pooled_pass:,}", f"{n_immune:,}", f"{n_alu:,}")
    if args.summary_json:
        with open(args.summary_json, "w") as fh:
            json.dump(dict(samples=samples, records=n_records, pooled_pass=n_pooled_pass,
                           immune_locus=n_immune, in_alu=n_alu,
                           clusters_present={str(k): v for k, v in sorted(by_n_present.items())},
                           found_in=dict(by_found_in)), fh, indent=1, sort_keys=True)
        logger.info("wrote %s", args.summary_json)


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = ap.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("sites", help="union every caller's sites into one sites-only VCF")
    s.add_argument("--vcf", nargs="*", help="VCFs to union (full-sample and per-cluster DV)")
    s.add_argument("--scan", nargs="*", help="per-cluster scan tables")
    s.add_argument("--output", required=True, help="output sites-only VCF (.gz ok)")
    s.add_argument("--min_alt_mol", type=int, default=2,
                   help="scan candidates need this many alt molecules (default 2)")
    s.add_argument("--min_alt_cells", type=int, default=2,
                   help="scan candidates need this many alt-carrying cells (default 2)")
    s.add_argument("--pooled_vcf", nargs="*", default=None,
                   help="Basenames among --vcf that came from the full-sample arm, so FOUND_IN "
                        "can tell pooled calls from per-cluster ones.")
    s.set_defaults(func=cmd_sites)

    b = sub.add_parser("build", help="merge per-cluster evidence and annotations into one "
                                     "multi-sample VCF")
    b.add_argument("--tested", nargs="+", required=True,
                   help="per-cluster recount tables carrying bb_pvalue")
    b.add_argument("--pooled_tested", help="the full-sample recount table, added as a sample")
    b.add_argument("--pooled_pass_vcf", help="the full-sample DeepVariant PASS VCF")
    b.add_argument("--dv_vcf", nargs="*",
                   help="NAME=path DeepVariant VCFs, unfiltered, one per cluster and optionally "
                        f"{POOLED_SAMPLE}=path; each sample's FILTER goes in FORMAT/DVF")
    b.add_argument("--annotated_sites_vcf", help="annotated sites-only VCF; its INFO is carried over")
    b.add_argument("--immune_bed", help="BED of HLA / MHC / IG / TR (BCR, TCR) loci, 4th column "
                                        "a tag, written to INFO/IMMUNE_LOCUS")
    b.add_argument("--alu_bed", help="repeat BED whose 4th column names the family; Alu* rows "
                                     "set INFO/IN_ALU")
    b.add_argument("--output", required=True, help="output joint VCF (.gz ok)")
    b.add_argument("--summary_json", help="write record counts here")
    b.add_argument("--alpha_level", type=float, default=0.001,
                   help="beta-binomial significance for 'detected' (default 0.001)")
    b.add_argument("--min_alt_mol", type=int, default=2,
                   help="alt molecules needed to call a cluster detected (default 2)")
    b.add_argument("--min_alt_cells", type=int, default=2,
                   help="alt-carrying cells needed to call a cluster detected (default 2)")
    b.set_defaults(func=cmd_build)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()

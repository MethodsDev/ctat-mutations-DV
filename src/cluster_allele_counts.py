#!/usr/bin/env python3
"""Per-cluster allele counts for cluster-guided variant calling.

Two modes, both producing the same table so one reader handles either:

  scan     find positions carrying alt support, plus a fixed background subsample, and tally
           them exactly. This is the DISCOVERY pass: it finds low-VAF alleles that the
           full-sample caller dilutes away.

           Done in two tiers, because a Python loop over every aligned base does not scale: on
           1.3M reads over five contigs it took nine minutes for ONE cluster. Tier 1 uses
           htslib's own base counting (count_coverage) with numpy to select positions, which
           touches no Python per read. Tier 2 does the exact per-read molecule and cell tally at
           only the selected positions, a small fraction of the total. Tier 1 is deliberately
           permissive -- it counts reads, ignores mapping quality and does not mask read ends --
           so it over-selects slightly and tier 2 applies the real thresholds.

  recount  count a GIVEN list of sites, emitting a row for each requested REF/ALT even when
           the alt count is zero. This is the RE-MEASUREMENT pass, and it is what makes the
           joint matrix interpretable: without it a site discovered in one cluster has no
           record in the others, and "covered, all reference" cannot be told apart from
           "never sequenced here".

Counting unit. Three are reported: reads, MOLECULES (distinct cell barcode + UMI) and CELLS
(distinct cell barcode). Reads are not used for the test, because PCR duplicates inflate read counts
and would make the background look tighter than it is. The error model's default unit is CELLS
(cluster_betabinom.py / cluster_pon.py --unit); see docs/BETA_BINOMIAL_BACKGROUND_MODEL.md for why. When a
read carries no barcode/UMI tag it counts as its own molecule and the shortfall is reported.

SNVs only. Indels carry DeepVariant evidence alone.

Background subsample. The error model must be fitted on positions chosen WITHOUT reference to
their alt count, or the fit is biased upward by the very sites it is meant to calibrate. Positions
are selected by a hash of the locus, so the same loci are drawn in every cluster and across runs
without passing a site list around.
"""

import argparse
import gzip
import hashlib
import logging
import os
import sys
from collections import Counter, defaultdict

import numpy as np
import pysam

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s : %(levelname)s : %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger(__name__)

BASES = ("A", "C", "G", "T")

COLUMNS = [
    "cluster", "chrom", "pos", "ref", "alt",
    "depth_reads", "depth_mol", "depth_cells",
    "alt_reads", "alt_mol", "alt_cells",
    # Per-cell capped molecule counts: at most N molecules are counted from any one cell, in the
    # numerator AND the denominator, so the fraction stays interpretable. Each molecule is its own
    # RT event, but molecules within a cell are not independent observations of a mutation: they
    # come from one genotype and share that cell's allele-specific expression and any cell-level
    # artefact -- so uncapped counting treats one cell's state, expressed many times, as many
    # confirmations. Capping bounds what a single cell can assert.
    # cap 1 would be exactly (alt_cells, depth_cells); 2 and 3 sit between cells and molecules.
    #
    # Training and calling must use the SAME cap: fitting on uncapped depths and testing on capped
    # ones compares incompatible scales. Which cap to use, if any, is an open question to be
    # settled by fitting in each unit and comparing the parameters and the calls -- not by counting
    # how many rows the cap touches, which uses a denominator of mostly alt-free rows and so always
    # looks small.
    "depth_cap2", "alt_cap2", "depth_cap3", "alt_cap3",
    # Forward-strand read counts, for the position and for this alt. Two uses, both needing the
    # raw counts rather than a derived label, so the choice is made at fit time:
    #   - the library is stranded (98.1% of reads over single-strand genes agree with the gene's
    #     strand), so the position's majority strand gives the transcribed direction, which turns
    #     the 12 genome-referenced substitution classes into 12 TRANSCRIPT-oriented ones. ADAR
    #     editing is always A>G in transcript orientation; in genome coordinates it splits across
    #     A>G and T>C depending on gene strand, which halves the contrast.
    #   - an alt whose strand distribution differs from the position's is artefact-like.
    "depth_fwd", "alt_fwd",
    "background",
]


# Deterministic, cluster-independent choice of background loci. A function of the locus rather
# than a random draw, so every cluster and every rerun counts the SAME positions: the fit pools
# background loci across clusters, and comparing clusters at different loci would fold real
# coverage differences into the error estimate. Cheap enough to evaluate on whole arrays.
_MIX = np.uint64(2654435761)


def _chrom_salt(chrom):
    return np.uint64(int(hashlib.blake2b(chrom.encode(), digest_size=8).hexdigest(), 16)
                     & 0xFFFFFFFFFFFFFFFF)


def background_mask(chrom, positions, rate_denominator):
    """Boolean mask over a numpy array of 1-based positions."""
    if rate_denominator <= 1:
        return np.ones(len(positions), dtype=bool)
    mixed = (positions.astype(np.uint64) * _MIX) ^ _chrom_salt(chrom)
    return (mixed % np.uint64(rate_denominator)) == np.uint64(0)


BASE_INDEX = {b: i for i, b in enumerate(BASES)}


def detect_positions(bam, fa, chrom, contig_len, min_alt_reads, min_bq,
                     window, bg_denominator, min_bg_depth, stats):
    """Tier 1: select candidate and background positions without touching Python per read.

    count_coverage is htslib counting A/C/G/T per position; everything after it is numpy over
    whole windows. Windows with no reads are skipped by an index lookup, so an unexpressed
    stretch of a chromosome costs nothing.
    """
    candidates = set()
    backgrounds = set()
    for wstart in range(0, contig_len, window):
        wend = min(wstart + window, contig_len)
        try:
            if bam.count(chrom, wstart, wend, read_callback="all") == 0:
                continue
        except ValueError:
            continue
        cov = bam.count_coverage(chrom, wstart, wend, quality_threshold=min_bq,
                                 read_callback="all")
        # count_coverage returns array.array('L'): unsigned LONG, 8 bytes on 64-bit Linux, not
        # 4. np.asarray reads the typecode correctly; np.frombuffer with a guessed dtype silently
        # doubles the apparent length.
        arr = np.vstack([np.asarray(c, dtype=np.int64) for c in cov])
        depth = arr.sum(axis=0)
        covered = depth > 0
        if not covered.any():
            continue
        stats["covered_bases"] += int(covered.sum())

        refseq = fa.fetch(chrom, wstart, wend).upper()
        refb = np.frombuffer(refseq.encode(), dtype=np.uint8)
        # Reference base index per position; -1 where the reference is not a plain base.
        ridx = np.full(len(refb), -1, dtype=np.int64)
        for b, i in BASE_INDEX.items():
            ridx[refb == ord(b)] = i
        usable = covered & (ridx >= 0)
        if not usable.any():
            continue

        # Highest non-reference count at each position: mask out the reference row, take the max.
        masked = arr.copy()
        cols = np.arange(arr.shape[1])
        valid_ref = ridx >= 0
        masked[ridx[valid_ref], cols[valid_ref]] = 0
        alt_max = masked.max(axis=0)

        positions = cols + wstart + 1  # 1-based

        cand = usable & (alt_max >= min_alt_reads)
        if cand.any():
            candidates.update(positions[cand].tolist())

        bg = usable & (depth >= min_bg_depth) & background_mask(chrom, positions, bg_denominator)
        if bg.any():
            backgrounds.update(positions[bg].tolist())

    return candidates, backgrounds


class AlleleTally:
    """Reads, molecules and cells per observed base at one position."""

    __slots__ = ("reads", "mols", "cells", "fwd")

    def __init__(self):
        self.reads = defaultdict(int)
        self.mols = defaultdict(set)
        self.cells = defaultdict(set)
        self.fwd = defaultdict(int)

    def add(self, base, cell, mol, is_forward):
        self.reads[base] += 1
        self.mols[base].add(mol)
        self.cells[base].add(cell)
        if is_forward:
            self.fwd[base] += 1

    def totals(self):
        reads = sum(self.reads.values())
        mols = len(set().union(*self.mols.values())) if self.mols else 0
        cells = len(set().union(*self.cells.values())) if self.cells else 0
        return reads, mols, cells

    def per_cell_mol_counts(self, base=None):
        """Molecules per cell, for one base or for the whole column.

        Deduplicates molecules across bases the same way totals() does, so that capping at 1
        reproduces the cell counts exactly rather than double counting a molecule whose reads
        disagree about the base.
        """
        if base is None:
            seen = set()
            for mols in self.mols.values():
                seen |= mols
        else:
            seen = self.mols.get(base, ())
        return Counter(cell for cell, _umi in seen)


def format_row(values):
    """One output row, built from COLUMNS so its width cannot drift.

    Every writer goes through this. The alternative -- a hand-written f-string per writer -- is
    how the uncovered-site writer came to emit twelve fields after six columns were added to
    COLUMNS, for 9,030 of 14,853 rows in a recount table. Readers zip the header against the
    fields, so short rows do not fail loudly: they silently shift every column past the gap and
    drop the ones off the end. Anything not supplied here defaults to 0, which is the right value
    for a count.
    """
    missing = set(values) - set(COLUMNS)
    if missing:
        raise ValueError(f"not output columns: {sorted(missing)}")
    row = "\t".join(str(values.get(c, 0)) for c in COLUMNS)
    assert row.count("\t") == len(COLUMNS) - 1
    return row + "\n"


def tally_column(column, cell_tag, umi_tag, n_trim, min_bq, min_mapq, stats):
    """Collect per-base evidence from one pileup column.

    Excludes reference skips (the N operator, i.e. a read spanning an intron contributes no base
    here) and deletions, and masks the first and last n_trim bases of each read, where sequencing
    and adapter artefacts concentrate.
    """
    tally = AlleleTally()
    for pr in column.pileups:
        if pr.is_del or pr.is_refskip or pr.query_position is None:
            continue
        aln = pr.alignment
        if min_mapq and aln.mapping_quality < min_mapq:
            stats["lowmapq"] += 1
            continue
        qpos = pr.query_position
        qlen = aln.query_length or len(aln.query_sequence or "")
        if n_trim and (qpos < n_trim or qpos >= qlen - n_trim):
            stats["trimmed"] += 1
            continue
        quals = aln.query_qualities
        if quals is not None and quals[qpos] < min_bq:
            stats["lowbq"] += 1
            continue
        base = (aln.query_sequence or "")[qpos : qpos + 1].upper()
        if base not in BASES:
            continue
        cell = aln.get_tag(cell_tag) if aln.has_tag(cell_tag) else None
        if cell is None:
            stats["no_cell_tag"] += 1
            cell = "__nocell__"
        if aln.has_tag(umi_tag):
            mol = (cell, aln.get_tag(umi_tag))
        else:
            stats["no_umi_tag"] += 1
            mol = (cell, aln.query_name)
        tally.add(base, cell, mol, not aln.is_reverse)
    return tally


def emit_rows(out, cluster, chrom, pos, ref, tally, wanted_alts, is_background, min_alt_mol):
    """Write one row per alt allele.

    wanted_alts set  -> recount mode: emit exactly those, zero counts included.
    wanted_alts None -> scan mode. At a CANDIDATE locus emit the non-reference alleles clearing
                        min_alt_mol. At a BACKGROUND locus emit all three non-reference bases
                        whatever their count, including zero.

    Background loci must carry the whole non-reference distribution, zeros and single molecules
    included: the error model is fitted from exactly those counts, and dropping the low ones
    would fit the model to the tail it is supposed to measure and make every test anticonservative.
    """
    d_reads, d_mols, d_cells = tally.totals()
    # Capped depth, computed once for the column: each cell contributes at most `cap` molecules.
    pc_all = tally.per_cell_mol_counts()
    d_cap2 = sum(min(v, 2) for v in pc_all.values())
    d_cap3 = sum(min(v, 3) for v in pc_all.values())
    d_fwd = sum(tally.fwd.values())
    if wanted_alts is not None:
        alts = sorted(wanted_alts)
    elif is_background:
        alts = [b for b in BASES if b != ref]
    else:
        alts = [b for b in BASES if b != ref and len(tally.mols.get(b, ())) >= min_alt_mol]
    n = 0
    for alt in alts:
        a_reads = tally.reads.get(alt, 0)
        a_mols = len(tally.mols.get(alt, ()))
        a_cells = len(tally.cells.get(alt, ()))
        pc_alt = tally.per_cell_mol_counts(alt)
        a_cap2 = sum(min(v, 2) for v in pc_alt.values())
        a_cap3 = sum(min(v, 3) for v in pc_alt.values())
        a_fwd = tally.fwd.get(alt, 0)
        out.write(format_row({
            "cluster": cluster, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
            "depth_reads": d_reads, "depth_mol": d_mols, "depth_cells": d_cells,
            "alt_reads": a_reads, "alt_mol": a_mols, "alt_cells": a_cells,
            "depth_cap2": d_cap2, "alt_cap2": a_cap2,
            "depth_cap3": d_cap3, "alt_cap3": a_cap3,
            "depth_fwd": d_fwd, "alt_fwd": a_fwd,
            "background": 1 if is_background else 0,
        }))
        n += 1
    return n


def load_sites(path):
    """Sites to recount: chrom, pos, ref, alt. Accepts a VCF(.gz) or a 4-column TSV(.gz)."""
    sites = defaultdict(lambda: defaultdict(set))
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            chrom, pos, ref, alt = f[0], f[1], f[3].upper(), f[4].upper() if len(f) > 4 else f[3].upper()
            # A 4-column TSV puts alt in field 3; a VCF puts ref in 3 and alt in 4.
            if len(f) == 4:
                ref, alt = f[2].upper(), f[3].upper()
            if len(ref) != 1 or len(alt) != 1 or ref not in BASES or alt not in BASES:
                continue  # SNVs only
            try:
                sites[chrom][int(pos)].add(alt)
            except ValueError:
                continue
    return sites


def make_blocks(positions, max_gap, max_len):
    """Group sorted positions into pileup blocks.

    Tallying must not visit every covered column either, or tier 1 has bought nothing. Blocks
    hug the wanted positions: a new block starts whenever the next position is more than max_gap
    away, so the only wasted columns are the small gaps bridged inside a block.
    """
    blocks = []
    cur_lo = cur_hi = None
    for pos in positions:
        if cur_lo is None:
            cur_lo = cur_hi = pos
        elif pos - cur_hi <= max_gap and (pos - cur_lo) < max_len:
            cur_hi = pos
        else:
            blocks.append((cur_lo, cur_hi))
            cur_lo = cur_hi = pos
    if cur_lo is not None:
        blocks.append((cur_lo, cur_hi))
    return blocks


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--bam", required=True, help="cluster (or pooled) BAM, indexed")
    ap.add_argument("--ref_fasta", required=True, help="reference fasta, indexed")
    ap.add_argument("--cluster", required=True, help="cluster name, written into every row")
    ap.add_argument("--output", required=True, help="output TSV, gzipped if it ends in .gz")
    ap.add_argument("--mode", choices=("scan", "recount"), required=True)
    ap.add_argument("--sites", help="recount mode: VCF or 4-column TSV of sites to count")
    ap.add_argument("--chromosomes", default="",
                    help="space- or comma-separated contigs to restrict to; empty means all")
    ap.add_argument("--cell_barcode_tag", default="CB")
    ap.add_argument("--umi_tag", default="UB",
                    help="UMI tag (default UB; the workflow's own default is XM, and CUDLL "
                         "output uses UB -- pass whatever the BAM actually carries)")
    ap.add_argument("--min_bq", type=int, default=30, help="minimum base quality (default 30)")
    ap.add_argument("--min_mapq", type=int, default=30, help="minimum mapping quality (default 30)")
    ap.add_argument("--n_trim", type=int, default=5,
                    help="mask this many bases at each read end (default 5)")
    ap.add_argument("--min_alt_mol", type=int, default=2,
                    help="scan mode: minimum alt MOLECULES to keep a candidate (default 2)")
    ap.add_argument("--min_alt_reads_detect", type=int, default=2,
                    help="scan mode tier 1: minimum alt READS to select a position for exact "
                         "tallying. Permissive on purpose; --min_alt_mol decides afterwards "
                         "(default 2)")
    ap.add_argument("--background_rate_denominator", type=int, default=200,
                    help="scan mode: tally roughly 1 in N covered positions as background "
                         "(default 200); set 1 for every position")
    ap.add_argument("--min_background_depth", type=int, default=5,
                    help="scan mode: minimum read depth for a background position (default 5)")
    ap.add_argument("--detect_window", type=int, default=5000000,
                    help="tier 1 window size in bp (default 5000000)")
    ap.add_argument("--block_max_gap", type=int, default=500,
                    help="merge wanted positions into one pileup block when within this many bp "
                         "(default 500)")
    ap.add_argument("--block_max_len", type=int, default=100000,
                    help="maximum pileup block length in bp (default 100000)")
    ap.add_argument("--max_depth", type=int, default=1000000,
                    help="pileup depth cap; set high so the model is not fitted on truncated "
                         "columns (default 1000000)")
    args = ap.parse_args()

    if args.mode == "recount" and not args.sites:
        ap.error("--sites is required in recount mode")

    bam = pysam.AlignmentFile(args.bam, "rb")
    fa = pysam.FastaFile(args.ref_fasta)
    lengths = dict(zip(bam.references, bam.lengths))

    restrict = [c for c in args.chromosomes.replace(",", " ").split() if c]
    contigs = [c for c in (restrict if restrict else list(bam.references)) if c in lengths]

    stats = defaultdict(int)
    n_rows = 0
    sites = load_sites(args.sites) if args.mode == "recount" else None
    if sites is not None:
        logger.info("recount mode: %s sites over %d contigs",
                    f"{sum(len(v) for v in sites.values()):,}", len(sites))

    opener = gzip.open if args.output.endswith(".gz") else open
    with opener(args.output, "wt") as out:
        out.write("\t".join(COLUMNS) + "\n")

        for chrom in contigs:
            if sites is not None:
                if chrom not in sites:
                    continue
                wanted = {p: set(a) for p, a in sites[chrom].items()}
                background = set()
            else:
                cands, background = detect_positions(
                    bam, fa, chrom, lengths[chrom], args.min_alt_reads_detect, args.min_bq,
                    args.detect_window, args.background_rate_denominator,
                    args.min_background_depth, stats,
                )
                wanted = {p: None for p in (cands | background)}
                stats["candidates"] += len(cands)
                stats["background_positions"] += len(background)

            if not wanted:
                continue

            order = sorted(wanted)
            seen = set()
            for lo, hi in make_blocks(order, args.block_max_gap, args.block_max_len):
                for column in bam.pileup(
                    chrom, lo - 1, hi, truncate=True, stepper="nofilter",
                    max_depth=args.max_depth, min_base_quality=0,
                    ignore_overlaps=False, ignore_orphans=False,
                ):
                    pos1 = column.reference_pos + 1
                    if pos1 not in wanted:
                        continue
                    stats["columns"] += 1
                    tally = tally_column(
                        column, args.cell_barcode_tag, args.umi_tag,
                        args.n_trim, args.min_bq, args.min_mapq, stats,
                    )
                    try:
                        ref = fa.fetch(chrom, pos1 - 1, pos1).upper()
                    except (KeyError, ValueError):
                        continue
                    if ref not in BASES:
                        continue
                    n_rows += emit_rows(
                        out, args.cluster, chrom, pos1, ref, tally,
                        wanted[pos1], pos1 in background, args.min_alt_mol,
                    )
                    seen.add(pos1)

            # A requested site with no pileup column at all is genuinely uncovered. Emit it with
            # zero depth so the joint matrix can say "not sequenced here" instead of leaving a
            # hole a reader would have to guess about. Only recount mode can hit this: scan-mode
            # positions were selected because they had coverage.
            if sites is not None:
                for pos1 in sorted(set(order) - seen):
                    try:
                        ref = fa.fetch(chrom, pos1 - 1, pos1).upper()
                    except (KeyError, ValueError):
                        continue
                    if ref not in BASES:
                        continue
                    for alt in sorted(wanted[pos1]):
                        # Every count defaults to 0, including any column added later.
                        out.write(format_row({
                            "cluster": args.cluster, "chrom": chrom, "pos": pos1,
                            "ref": ref, "alt": alt,
                        }))
                        n_rows += 1
                        stats["uncovered_sites"] += 1

    logger.info("cluster %s: %s positions tallied, %s rows written",
                args.cluster, f"{stats['columns']:,}", f"{n_rows:,}")
    for k in ("covered_bases", "candidates", "background_positions", "uncovered_sites",
              "no_cell_tag", "no_umi_tag", "lowbq", "lowmapq", "trimmed"):
        if stats[k]:
            logger.info("  %s: %s", k, f"{stats[k]:,}")
    if stats["columns"] and stats["no_umi_tag"] >= stats["columns"]:
        logger.warning("few or no reads carried the %s UMI tag -- molecules fell back to read "
                       "names, so duplicate reads count separately. Check the tag name.",
                       args.umi_tag)


if __name__ == "__main__":
    main()

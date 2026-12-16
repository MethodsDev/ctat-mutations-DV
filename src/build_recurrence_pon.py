#!/usr/bin/env python3
"""Build a recurrence panel of normals from single-sample DeepVariant VCFs.

For every SNV, count the samples whose DeepVariant record shows the alt allele with at least
--min_alt_reads supporting reads. Records of every FILTER count -- PASS, RefCall and NoCall alike
-- because the question is whether the alt allele keeps turning up, not whether a caller believed
it. A non-common variant that turns up in many unrelated samples is more likely a systematic
artefact (mapping, a paralog, an RNA-specific event) than a somatic mutation in any one of them.

The panel is written as a sites-only VCF carrying only counts:

  PON_N          samples showing the alt allele
  PON_N_LOWVAF   of those, samples where the alt allele fraction is below --low_vaf

The low-fraction count separates recurrent low-level noise from sites that are recurrent because
they are inherited and simply absent from the population database in use: an inherited variant
sits near an allele fraction of 0.5 or 1.0 in the samples that carry it.

No sample names or per-sample values are written. Common population variants are NOT removed
here: they recur for an ordinary reason, and excluding them is left to whoever reads the panel
alongside a population-frequency annotation.

Limits:
  - DeepVariant writes no record where the alt allele is too faint to become a candidate, so
    noise below roughly a tenth of the reads is invisible to this panel.
  - A sample that is itself in the panel contributes to the count at its own variants. When the
    panel is applied to one of its own samples, every one of that sample's variants is counted
    at least once, so cutoffs should be set at two or more.
  - Inputs that are the same data under different names are counted once each unless skipped;
    by default, inputs whose records are byte-identical to an earlier input are skipped.
"""

import argparse
import gzip
import hashlib
import heapq
import logging
import re
import sys

logging.basicConfig(level=logging.INFO, format="%(asctime)s : %(levelname)s : %(message)s",
                    datefmt="%H:%M:%S")
logger = logging.getLogger(__name__)


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def contig_order(path):
    order = []
    with opener(path) as fh:
        for line in fh:
            if line.startswith("##contig="):
                m = re.search(r"ID=([^,>]+)", line)
                if m:
                    order.append(m.group(1))
            elif not line.startswith("##"):
                break
    return order


def body_digest(path):
    h = hashlib.md5()
    with opener(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                h.update("\t".join(line.split("\t", 8)[:8]).encode())
    return h.hexdigest()


def alt_observations(path, rank, min_alt_reads, low_vaf):
    """Yield ((contig_rank, pos, ref, alt), is_low) for SNV alleles with enough alt reads, in
    key order and at most once per key, as heapq.merge requires. A VCF orders records by
    position only, so alleles at one position are gathered and sorted before being yielded."""
    pending, at = {}, None
    for key, low in _raw_observations(path, rank, min_alt_reads, low_vaf):
        if key[:2] != at:
            if at is not None and key[:2] < at:
                sys.exit(f"{path}: records out of order at {key[1]}; sort it by the header's "
                         "contig order")
            yield from sorted(pending.items())
            pending, at = {}, key[:2]
        pending[key] = pending.get(key, True) and low
    yield from sorted(pending.items())


def _raw_observations(path, rank, min_alt_reads, low_vaf):
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10 or len(f[3]) != 1:
                continue
            fmt = f[8].split(":")
            if "AD" not in fmt:
                continue
            vals = f[9].split(":")
            iad = fmt.index("AD")
            if iad >= len(vals):
                continue
            try:
                ad = [int(x) for x in vals[iad].split(",")]
            except ValueError:
                continue
            depth = sum(ad)
            for i, alt in enumerate(f[4].split(",")):
                if len(alt) != 1 or alt not in "ACGT" or i + 1 >= len(ad):
                    continue
                a = ad[i + 1]
                if a < min_alt_reads:
                    continue
                c = rank.get(f[0])
                if c is None:
                    continue
                yield (c, int(f[1]), f[3].upper(), alt), (a / depth if depth else 0.0) < low_vaf


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", nargs="+", required=True,
                    help="single-sample DeepVariant VCFs, unfiltered, coordinate-sorted")
    ap.add_argument("--output", required=True, help="output sites-only VCF (uncompressed)")
    ap.add_argument("--min_alt_reads", type=int, default=2,
                    help="alt reads for a sample to count as showing the allele (default 2)")
    ap.add_argument("--low_vaf", type=float, default=0.3,
                    help="allele fraction below which a sample counts toward PON_N_LOWVAF "
                         "(default 0.3)")
    ap.add_argument("--min_samples", type=int, default=2,
                    help="write only sites shown by at least this many samples (default 2)")
    ap.add_argument("--keep_duplicate_inputs", action="store_true",
                    help="count inputs with byte-identical records separately")
    args = ap.parse_args()

    contigs = contig_order(args.vcf[0])
    if not contigs:
        sys.exit(f"{args.vcf[0]}: no ##contig lines; contig order is needed to merge inputs")
    rank = {c: i for i, c in enumerate(contigs)}

    inputs, seen = [], {}
    for path in args.vcf:
        if contig_order(path) != contigs:
            sys.exit(f"{path}: contig order differs from {args.vcf[0]}")
        if not args.keep_duplicate_inputs:
            d = body_digest(path)
            if d in seen:
                logger.warning("skipping %s: records identical to %s", path, seen[d])
                continue
            seen[d] = path
        inputs.append(path)
    logger.info("%d inputs, %d after skipping duplicates", len(args.vcf), len(inputs))

    streams = [alt_observations(p, rank, args.min_alt_reads, args.low_vaf) for p in inputs]
    written = 0
    with open(args.output, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write("##source=ctat-mutations-DV build_recurrence_pon.py\n")
        out.write(f"##PON_samples={len(inputs)}\n")
        out.write(f"##PON_params=<min_alt_reads={args.min_alt_reads},low_vaf={args.low_vaf},"
                  f"min_samples={args.min_samples}>\n")
        with opener(args.vcf[0]) as fh:
            for line in fh:
                if line.startswith("##contig="):
                    out.write(line)
                elif not line.startswith("##"):
                    break
        out.write(f'##INFO=<ID=PON_N,Number=1,Type=Integer,Description="Panel samples (of '
                  f'{len(inputs)}) with at least {args.min_alt_reads} reads of this alt allele">\n')
        out.write(f'##INFO=<ID=PON_N_LOWVAF,Number=1,Type=Integer,Description="Of PON_N, samples '
                  f'where the alt allele fraction is below {args.low_vaf}">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

        cur, n, nlo = None, 0, 0

        def flush():
            nonlocal written
            if cur is not None and n >= args.min_samples:
                c, pos, ref, alt = cur
                out.write(f"{contigs[c]}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t"
                          f"PON_N={n};PON_N_LOWVAF={nlo}\n")
                written += 1

        for key, low in heapq.merge(*streams, key=lambda x: x[0]):
            if key != cur:
                flush()
                cur, n, nlo = key, 0, 0
            n += 1
            nlo += low
        flush()
    logger.info("wrote %s sites to %s", f"{written:,}", args.output)


if __name__ == "__main__":
    main()

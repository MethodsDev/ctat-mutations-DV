#!/usr/bin/env python3

"""
Convert the AlphaMissense hg38 prediction table into a sites-only VCF for
annotation with `bcftools annotate`.

Input:  AlphaMissense_hg38.tsv.gz from https://zenodo.org/records/10813168
        (canonical transcripts, ~71M missense SNVs, sorted by coordinate).
Output: plain VCF text on stdout; pipe it to `bgzip` and index it with tabix.

    alphamissense_to_vcf.py AlphaMissense_hg38.tsv.gz --ref_fai ref_genome.fa.fai \
        | bgzip -@4 > alphamissense.hg38.vcf.gz
    tabix -p vcf alphamissense.hg38.vcf.gz

INFO fields written:
    AM_SCORE       calibrated AlphaMissense pathogenicity (0-1)
    AM_CLASS       likely_benign (<0.34), ambiguous, likely_pathogenic (>0.564)
    AM_PROTEIN     amino-acid change on the scored transcript, e.g. V600E
    AM_TRANSCRIPT  Ensembl transcript (GENCODE V32) the score refers to

When the same genomic allele is scored on more than one canonical transcript
(overlapping genes), the record with the highest score is kept.

AlphaMissense predictions: Copyright 2023 DeepMind Technologies Limited.
The Zenodo record (updated 2024-03-13) licenses all materials under CC BY 4.0;
the header line inside the data files still reads CC BY-NC-SA 4.0 from the
original release. Cite: Cheng et al., Science 381:eadg7492 (2023).
"""

import argparse
import gzip
import sys

CLASSES = {"likely_benign", "ambiguous", "likely_pathogenic"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("am_tsv_gz", help="AlphaMissense_hg38.tsv.gz")
    ap.add_argument("--ref_fai", required=True, help="reference .fai, for contig header lines and order check")
    args = ap.parse_args()

    contigs = []
    with open(args.ref_fai) as fh:
        for line in fh:
            name, length = line.split("\t")[:2]
            contigs.append((name, int(length)))
    contig_names = {c for c, _ in contigs}

    out = sys.stdout
    out.write("##fileformat=VCFv4.2\n")
    out.write("##source=AlphaMissense predictions (Cheng et al., Science 2023), https://zenodo.org/records/10813168\n")
    out.write("##AlphaMissense_license=Copyright 2023 DeepMind Technologies Limited; CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/)\n")
    out.write('##INFO=<ID=AM_SCORE,Number=1,Type=Float,Description="AlphaMissense calibrated pathogenicity score (0-1)">\n')
    out.write('##INFO=<ID=AM_CLASS,Number=1,Type=String,Description="AlphaMissense class: likely_benign (<0.34), ambiguous, likely_pathogenic (>0.564)">\n')
    out.write('##INFO=<ID=AM_PROTEIN,Number=1,Type=String,Description="AlphaMissense amino-acid change on AM_TRANSCRIPT">\n')
    out.write('##INFO=<ID=AM_TRANSCRIPT,Number=1,Type=String,Description="Ensembl transcript (GENCODE V32 canonical) scored by AlphaMissense">\n')
    for name, length in contigs:
        out.write(f"##contig=<ID={name},length={length}>\n")
    out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

    n_in = n_out = n_dup = n_skip = 0
    seen_contigs = []
    block_key = None  # (chrom, pos)
    block = {}        # (ref, alt) -> fields

    def flush():
        nonlocal n_out
        if block_key is None:
            return
        chrom, pos = block_key
        for (ref, alt) in sorted(block):
            score, cls, prot, tx = block[(ref, alt)]
            out.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t"
                      f"AM_SCORE={score};AM_CLASS={cls};AM_PROTEIN={prot};AM_TRANSCRIPT={tx}\n")
            n_out += 1
        block.clear()

    last_pos = 0
    with gzip.open(args.am_tsv_gz, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt, _genome, _uniprot, tx, prot, score, cls = t[:10]
            n_in += 1
            if chrom not in contig_names:
                n_skip += 1
                continue
            if cls not in CLASSES:
                raise SystemExit(f"unexpected am_class {cls!r} at {chrom}:{pos}")
            pos_i = int(pos)
            key = (chrom, pos_i)
            if key != block_key:
                if block_key is not None and chrom == block_key[0] and pos_i < last_pos:
                    raise SystemExit(f"input not sorted at {chrom}:{pos}")
                flush()
                if not seen_contigs or seen_contigs[-1] != chrom:
                    if chrom in seen_contigs:
                        raise SystemExit(f"contig {chrom} is not contiguous in the input")
                    seen_contigs.append(chrom)
                block_key = key
                last_pos = pos_i
            prev = block.get((ref, alt))
            if prev is not None:
                n_dup += 1
                if float(score) <= float(prev[0]):
                    continue
            block[(ref, alt)] = (score, cls, prot, tx)
    flush()

    print(f"[alphamissense_to_vcf] rows read {n_in}, records written {n_out}, "
          f"duplicate alleles collapsed {n_dup}, rows on contigs absent from reference {n_skip}",
          file=sys.stderr)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Convert the REDIportal v3 hg38 atlas (TABLE1_hg38_v3.txt.gz) into the sites-only
RNA-editing VCF used by ctat-mutations-DV (ctat_mutation_lib/RNAediting.library.vcf.gz).

    https://rediportal.cloud.ba.infn.it/download/TABLE1_hg38_v3.txt.gz

REF and ALT are taken as given: REDIportal reports them in genome orientation (an A-to-I
site on the minus strand appears as T>C). Each record carries

    RNAEDIT        REDIportal_v3 (the INFO key earlier libraries used, so it stays a flag-like tag)
    REDI_NSAMPLES  GTEx RNA-seq samples with editing at the site
    REDI_NTCGA     TCGA RNA-seq samples with editing at the site
    REDI_TYPE      ALU, REP (other repeat) or NONREP

The atlas is coordinate sorted; the script checks the order and that each contig is
contiguous, and writes contig lines from --ref_fai so bcftools can index the output.

usage: rediportal_to_vcf.py --atlas TABLE1_hg38_v3.txt.gz --ref_fai ref_genome.fa.fai \\
           --out RNAediting.library.vcf   (then bgzip and tabix -p vcf)
"""

import argparse
import gzip
import sys

COL_CHROM, COL_POS, COL_REF, COL_ALT, COL_TYPE = 1, 2, 3, 4, 7
COL_NSAMPLES, COL_NTCGA = 23, 34


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--atlas", required=True)
    ap.add_argument("--ref_fai", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    contigs = [l.split("\t")[:2] for l in open(args.ref_fai)]
    contig_names = {c for c, _ in contigs}

    with gzip.open(args.atlas, "rt") as fh, open(args.out, "w") as out:
        header = fh.readline().rstrip("\n").split("\t")
        expect = {COL_CHROM: "Region", COL_POS: "Position", COL_REF: "Ref", COL_ALT: "Ed",
                  COL_TYPE: "type", COL_NSAMPLES: "nSamples", COL_NTCGA: "nTCGASamples"}
        for i, name in expect.items():
            if header[i] != name:
                sys.exit(f"unexpected atlas header: column {i + 1} is {header[i]!r}, expected {name!r}")

        out.write("##fileformat=VCFv4.2\n")
        out.write("##reference=GRCh38\n")
        out.write("##source=REDIportal v3 (TABLE1_hg38_v3), https://rediportal.cloud.ba.infn.it; "
                  "D'Addabbo et al., Nucleic Acids Res 2025, doi:10.1093/nar/gkae1083\n")
        for c, ln in contigs:
            out.write(f"##contig=<ID={c},length={ln}>\n")
        out.write('##INFO=<ID=RNAEDIT,Number=.,Type=String,Description="A known RNA-editing site (REDIportal_v3)">\n')
        out.write('##INFO=<ID=REDI_NSAMPLES,Number=1,Type=Integer,Description="REDIportal v3: GTEx RNA-seq samples with editing at the site">\n')
        out.write('##INFO=<ID=REDI_NTCGA,Number=1,Type=Integer,Description="REDIportal v3: TCGA RNA-seq samples with editing at the site">\n')
        out.write('##INFO=<ID=REDI_TYPE,Number=1,Type=String,Description="REDIportal v3 site context: ALU, REP (other repeat) or NONREP">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

        seen_contigs, prev, n, skipped = set(), None, 0, 0
        for line in fh:
            t = line.rstrip("\n").split("\t")
            chrom, pos = t[COL_CHROM], int(t[COL_POS])
            if chrom not in contig_names:
                skipped += 1
                continue
            if prev is None or chrom != prev[0]:
                if chrom in seen_contigs:
                    sys.exit(f"contig {chrom} is not contiguous in the atlas")
                seen_contigs.add(chrom)
            elif pos < prev[1]:
                sys.exit(f"atlas not sorted at {chrom}:{pos}")
            prev = (chrom, pos)
            ntcga = t[COL_NTCGA] if t[COL_NTCGA] not in ("-", "") else "0"
            out.write(f"{chrom}\t{pos}\t.\t{t[COL_REF]}\t{t[COL_ALT]}\t.\t.\t"
                      f"RNAEDIT=REDIportal_v3;REDI_NSAMPLES={t[COL_NSAMPLES]};REDI_NTCGA={ntcga};"
                      f"REDI_TYPE={t[COL_TYPE]}\n")
            n += 1
    print(f"[rediportal_to_vcf] wrote {n} sites; skipped {skipped} on contigs absent from {args.ref_fai}",
          file=sys.stderr)


if __name__ == "__main__":
    main()

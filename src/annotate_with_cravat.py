#!/usr/bin/env python3

"""
Annotate a VCF with OpenCRAVAT (open-cravat 3.x), offline.

OpenCRAVAT runs against a prebuilt module library (--cravat_lib_dir); nothing is
installed or downloaded at run time. By default it runs the pipeline's annotators
(DEFAULT_ANNOTATORS) that the library holds; --annotators overrides the list. Every
requested annotator must report back in the job, and a Traceback in the job log
fails the run, with one exception: the gene mapper crashes on a few coding
variants (IndexError: index out of range), logs them and goes on without them. Those
variants are reported and get no OpenCRAVAT fields; the run fails only if they
exceed MAX_MAPPER_FAILURES of the input records.

OpenCRAVAT's own VCF is used only as a source of annotations. Its fields are
renamed from OC_<module>__<field> to <module>_<field> (for example
OC_clinvar__sig -> clinvar_sig, OC_chasmplus__pval -> chasmplus_pval), written to a
sites file, and added to the INPUT VCF with bcftools annotate. So every input
record reaches the output with its own INFO untouched, even if OpenCRAVAT rejects
or reformats a record.

`oc run` exits 0 even when the job fails, so success is read from the job
database's info table (runsuccess = "Finished Normally"), and the run stops with
the log tail otherwise. The input record count must also survive unchanged.

OpenCRAVAT never contacts its servers here: the image's open-cravat is patched by
Docker/patch_opencravat_offline.py, and the module library is local.
"""

import argparse
import gzip
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile

# Annotators the pipeline uses; the cancer filter and report read their fields.
DEFAULT_ANNOTATORS = ["clinvar", "civic", "cancer_hotspots", "chasmplus", "vest", "mupit"]

# largest fraction of input records the gene mapper may fail on
MAX_MAPPER_FAILURES = 0.01

# OpenCRAVAT bookkeeping fields that are not annotations
DROP_FIELD = re.compile(r"^OC_(original_input__|base__gposend$|base__note_variant$)")


def log(msg):
    sys.stderr.write(f"[annotate_with_cravat] {msg}\n")


def installed_annotators(lib_dir):
    d = os.path.join(lib_dir, "annotators")
    if not os.path.isdir(d):
        raise SystemExit(f"no annotators/ directory in cravat lib {lib_dir}")
    names = sorted(n for n in os.listdir(d)
                   if os.path.isfile(os.path.join(d, n, n + ".yml")))
    if not names:
        raise SystemExit(f"no annotator modules installed in {d}")
    return names


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def new_name(oc_id):
    m = re.match(r"^OC_(.+?)__(.+)$", oc_id)
    return f"{m.group(1)}_{m.group(2)}" if m else None


def clean_value(v):
    # OpenCRAVAT percent-encodes ';', '=', ',' and ':' already; spaces remain.
    return v.replace(" ", "_")


def input_contigs(vcf):
    p = subprocess.run(["bcftools", "view", "-h", vcf], check=True, capture_output=True, text=True)
    lines = [l for l in p.stdout.splitlines() if l.startswith("##contig=")]
    names = [re.match(r"##contig=<ID=([^,>]+)", l).group(1) for l in lines]
    return lines, set(names)


def build_annotation_vcf(oc_vcf, out_vcf, contig_lines, contig_names):
    """Write a sites VCF keyed on the input's own CHROM/POS/REF/ALT, holding only
    the renamed OpenCRAVAT fields. Returns (fields written, records written).

    The vcfreporter writes each input line with its original CHROM/POS/REF/ALT
    columns, so those are the keys. Its OC_original_input__* fields are NOT the
    input representation for indels (CTTAT>C at 965337 appears there as TTAT>- at
    965338), so they are not used. OpenCRAVAT also prefixes 'chr' to every contig
    (GL000008.2 -> chrGL000008.2); names are mapped back to the input's contigs."""
    header_info = {}   # new_id -> header line
    records = []
    seen = set()
    n_unmapped = 0
    with open_text(oc_vcf) as fh:
        for line in fh:
            if line.startswith("##INFO=<ID=OC_"):
                oc_id = re.match(r"##INFO=<ID=([^,]+),", line).group(1)
                if DROP_FIELD.match(oc_id):
                    continue
                nid = new_name(oc_id)
                if nid:
                    header_info[nid] = line.rstrip("\n").replace(f"ID={oc_id},", f"ID={nid},", 1)
                continue
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            alts = t[4].split(",")
            info = {}
            for kv in t[7].split(";"):
                k, _, v = kv.partition("=")
                info[k] = v
            for i, alt in enumerate(alts):
                def per_allele(k):
                    vals = info.get(k, "").split(",")
                    return vals[i] if i < len(vals) else ""
                chrom, pos, ref, oalt = t[0], t[1], t[3], alt
                if oalt in ("*", ".", ""):
                    continue
                if chrom not in contig_names:
                    if chrom.startswith("chr") and chrom[3:] in contig_names:
                        chrom = chrom[3:]
                    elif "chr" + chrom in contig_names:
                        chrom = "chr" + chrom
                    else:
                        n_unmapped += 1
                        continue
                fields = []
                for k in info:
                    if not k.startswith("OC_") or DROP_FIELD.match(k):
                        continue
                    nid = new_name(k)
                    if nid is None or nid not in header_info:
                        continue
                    v = per_allele(k)
                    if v in ("", "."):
                        continue
                    fields.append(f"{nid}={clean_value(v)}")
                key = (chrom, pos, ref, oalt)
                if fields and key not in seen:
                    seen.add(key)
                    records.append((chrom, int(pos), ref, oalt, ";".join(fields)))

    with open(out_vcf, "w") as o:
        o.write("##fileformat=VCFv4.2\n")
        for c in contig_lines:
            o.write(c + "\n")
        for nid in sorted(header_info):
            # one ALT per record here, so per-allele fields are single-valued
            o.write(header_info[nid].replace("Number=A,", "Number=1,", 1) + "\n")
        o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for chrom, pos, ref, alt, inf in records:
            o.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t{inf}\n")
    if n_unmapped:
        log(f"{n_unmapped} annotated alleles on contigs absent from the input header were dropped")
    return sorted(header_info), len(records)


def job_info(sqlite_path):
    """The job's info table: open-cravat 3 records the outcome there
    ('runsuccess' = 'Finished Normally'); it keeps no status.json."""
    if not os.path.exists(sqlite_path):
        return {}
    con = sqlite3.connect(f"file:{sqlite_path}?mode=ro", uri=True)
    try:
        return dict(con.execute("select colkey, colval from info").fetchall())
    except sqlite3.Error:
        return {}
    finally:
        con.close()


def unexpected_tracebacks(log_text):
    """Log lines that start a Traceback from anything but the gene mapper."""
    return [l for l in log_text.splitlines()
            if "Traceback" in l and not re.match(r"^\S+ \S+ cravat\.mapper\s+Traceback", l)]


def mapper_failures(err_text):
    """Variants the gene mapper failed on: 'uid chrom pos ref alt' from the .err file."""
    return re.findall(r"^SOURCE:error\.mapper\s*\nLINE:\d+\nINPUT:(.*)$", err_text, re.M)


def count_records(vcf):
    p = subprocess.run(["bcftools", "view", "-H", vcf], check=True, capture_output=True, text=True)
    return p.stdout.count("\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input_vcf", required=True, help="input VCF")
    ap.add_argument("--output_vcf", required=True, help="output VCF (plain text)")
    ap.add_argument("--genome", default="hg38", help="genome of the input (hg19 or hg38)")
    ap.add_argument("--cravat_lib_dir", required=True, help="prebuilt OpenCRAVAT module library")
    ap.add_argument("--annotators", nargs="+", default=None,
                    help="annotators to run (default: every annotator in the library)")
    ap.add_argument("--mp", type=int, default=1, help="OpenCRAVAT annotator processes")
    ap.add_argument("--keep_work", action="store_true", help="keep the OpenCRAVAT job directory")
    args = ap.parse_args()

    lib = os.path.abspath(args.cravat_lib_dir)
    input_vcf = os.path.abspath(args.input_vcf)
    installed = installed_annotators(lib)
    if args.annotators:
        missing = [a for a in args.annotators if a not in installed]
        if missing:
            raise SystemExit(f"annotators not in the cravat lib: {' '.join(missing)}")
        annotators = args.annotators
    else:
        annotators = [a for a in DEFAULT_ANNOTATORS if a in installed]
        absent = [a for a in DEFAULT_ANNOTATORS if a not in installed]
        if absent:
            log(f"not in this cravat lib, skipped: {' '.join(absent)}")
        if not annotators:
            raise SystemExit(f"none of {' '.join(DEFAULT_ANNOTATORS)} is installed in {lib}")
    log(f"cravat lib: {lib}")
    log(f"annotators: {' '.join(annotators)}")

    out_dir = os.path.dirname(os.path.abspath(args.output_vcf))
    work = tempfile.mkdtemp(prefix="oc_job.", dir=out_dir)
    run_name = "oc"
    cmd = ["oc", "run", input_vcf,
           "-a", *annotators,
           "-t", "vcf",
           "-l", args.genome,
           "-d", work, "-n", run_name,
           "--mp", str(args.mp),
           "--system-option", f"modules_dir={lib}",
           "--user-email-opt-out", "--silent"]
    # OPENCRAVAT_MD is what OpenCRAVAT consults when it resolves the mapper; the
    # --system-option alone is not enough (the run fails with "Invalid module: hg38").
    env = dict(os.environ, OPENCRAVAT_MD=lib)
    log("CMD: OPENCRAVAT_MD=" + lib + " " + " ".join(cmd))
    subprocess.run(cmd, check=False, env=env)

    log_path = os.path.join(work, run_name + ".log")
    err_path = os.path.join(work, run_name + ".err")
    oc_vcf = os.path.join(work, run_name + ".vcf")
    info = job_info(os.path.join(work, run_name + ".sqlite"))
    if info.get("runsuccess") != "Finished Normally" or not os.path.exists(oc_vcf):
        log(f"OpenCRAVAT did not finish (runsuccess: {info.get('runsuccess')!r}); log tail:")
        if os.path.exists(log_path):
            sys.stderr.write("".join(open(log_path).readlines()[-40:]))
        raise SystemExit(1)
    ran = {a.split(":")[0] for a in info.get("_annotators", "").split(",") if a}
    not_run = [a for a in annotators if a not in ran]
    log_text = open(log_path).read() if os.path.exists(log_path) else ""
    err_text = open(err_path).read() if os.path.exists(err_path) else ""
    bad_tb = unexpected_tracebacks(log_text)
    unmapped = mapper_failures(err_text)
    n_input = count_records(input_vcf)
    if "cravat.mapper" in log_text and "Traceback" in log_text and not bad_tb and not unmapped:
        bad_tb = ["gene mapper Traceback with no variant named in the .err file"]
    if not_run or bad_tb or len(unmapped) > MAX_MAPPER_FAILURES * n_input:
        log(f"OpenCRAVAT annotators missing from the job: {' '.join(not_run) or 'none'}; "
            f"unexpected Tracebacks: {len(bad_tb)}; variants the gene mapper failed on: "
            f"{len(unmapped)} of {n_input}; log tail:")
        for l in bad_tb[:10]:
            sys.stderr.write(l + "\n")
        sys.stderr.write("".join(log_text.splitlines(True)[-40:]))
        raise SystemExit(1)
    if unmapped:
        log(f"the gene mapper failed on {len(unmapped)} of {n_input} variants; they get no "
            f"OpenCRAVAT fields (first 20: uid, chrom, pos, ref, alt):")
        sys.stderr.write("".join(v + "\n" for v in unmapped[:20]))
    err_lines = err_text.count("SOURCE:error.converter")
    log(f"OpenCRAVAT finished: {info.get('Number of unique input variants')} unique input variants, "
        f"{err_lines} input lines rejected, open-cravat {info.get('open-cravat')}, "
        f"mapper {info.get('_mapper')}, annotators {info.get('_annotators')}")
    if err_lines:
        log("rejected input lines (start of the .err file):")
        sys.stderr.write("".join(open(err_path).readlines()[:20]))

    ann_vcf = os.path.join(work, "oc_annotations.vcf")
    contig_lines, contig_names = input_contigs(input_vcf)
    fields, n_rec = build_annotation_vcf(oc_vcf, ann_vcf, contig_lines, contig_names)
    log(f"{n_rec} records carry OpenCRAVAT annotations in {len(fields)} fields")
    if not fields:
        raise SystemExit("OpenCRAVAT output declared no annotation fields")
    subprocess.run(["bcftools", "sort", "-T", work, "-Oz", "-o", ann_vcf + ".gz", ann_vcf], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", ann_vcf + ".gz"], check=True)

    # bcftools annotate wants an indexed target, and the WDL does not guarantee an
    # index next to the input, so annotate a bgzipped, indexed copy in the job directory.
    target = os.path.join(work, "input.vcf.gz")
    subprocess.run(["bcftools", "view", "-Oz", "-o", target, input_vcf], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", target], check=True)
    subprocess.run(["bcftools", "annotate",
                    "-a", ann_vcf + ".gz",
                    "-c", ",".join("INFO/" + f for f in fields),
                    "-o", args.output_vcf, "-O", "v",
                    target], check=True)

    n_in, n_out = n_input, count_records(args.output_vcf)
    if n_in != n_out:
        raise SystemExit(f"record count changed: {n_in} in, {n_out} out")
    log(f"wrote {args.output_vcf}: {n_out} records")

    if not args.keep_work:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()

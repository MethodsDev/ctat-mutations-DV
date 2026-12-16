#!/usr/bin/env bash
#
# Build the offline OpenCRAVAT module library for ctat-mutations-DV
# (ctat_mutation_lib/cravat_v3 and its tarball cravat_v3.tar.gz).
#
# This is the only step that talks to the OpenCRAVAT store. The pipeline itself runs
# OpenCRAVAT against the finished directory with no network access and installs nothing.
#
# usage: build_cravat_lib.sh OUT_DIR
#
#   OUT_DIR/cravat_v3/         module library (mount or point cravat_lib_dir at it)
#   OUT_DIR/cravat_v3.tar.gz   the same, for Terra (cravat_lib_tar_gz); skipped with MAKE_TARBALL=0
#   OUT_DIR/cravat_v3/MANIFEST.tsv   module, type, version, data version
#
# Needs python3 (3.9+) with venv, and network access to the OpenCRAVAT store.
# Run it in a container if the host python is unsuitable, e.g.
#   docker run --rm -u $(id -u):$(id -g) -e HOME=/out -v $PWD/out:/out \
#       -v $PWD/build_cravat_lib.sh:/b.sh:ro python:3.11-slim bash /b.sh /out
#
# Licensing: some modules, notably CHASMplus and VEST, are free for academic and non-commercial
# use only. Academic users need not do anything; commercial users should contact OpenCRAVAT
# (https://opencravat.org) to arrange licensing. MANIFEST.tsv records each module's
# commercial_warning field.

set -euo pipefail

OUT=${1:?usage: build_cravat_lib.sh OUT_DIR}
OPEN_CRAVAT_VERSION=3.2.4

# annotator -> pinned version (the versions tested with ctat-mutations-DV)
ANNOTATORS=(
    "clinvar 2026.12.01"
    "civic 2026.12.01"
    "cancer_hotspots 1.2.1"
    "chasmplus 1.3.0"
    "vest 4.5.2"
    "mupit 4.3.3"
)
REPORTERS=("vcfreporter 3.3.0")

LIB="$OUT/cravat_v3"
VENV="$OUT/.oc_build_venv"
mkdir -p "$OUT"
if [ -e "$LIB" ]; then
    echo "error: $LIB already exists; remove it or choose another OUT_DIR" >&2
    exit 1
fi

python3 -m venv "$VENV"
"$VENV/bin/pip" install -q "open-cravat==$OPEN_CRAVAT_VERSION"
OC="$VENV/bin/oc"
export OPENCRAVAT_MD="$LIB"
mkdir -p "$LIB"
"$OC" config md "$LIB" > /dev/null

"$OC" module install-base
for spec in "${ANNOTATORS[@]}" "${REPORTERS[@]}"; do
    set -- $spec
    "$OC" module install --yes -v "$2" "$1"
done

# record exactly what is installed
"$VENV/bin/python" - "$LIB" <<'EOF'
import os, sys, yaml
lib = sys.argv[1]
rows = []
for typ in sorted(os.listdir(lib)):
    d = os.path.join(lib, typ)
    if not os.path.isdir(d) or typ.startswith("."):
        continue
    for name in sorted(os.listdir(d)):
        y = os.path.join(d, name, name + ".yml")
        if os.path.isfile(y):
            m = yaml.safe_load(open(y)) or {}
            rows.append((name, typ, str(m.get("version", "")), str(m.get("datasource", "")),
                         str(m.get("commercial_warning") or "")))
with open(os.path.join(lib, "MANIFEST.tsv"), "w") as o:
    o.write("module\ttype\tversion\tdata_version\tcommercial_warning\n")
    for r in rows:
        o.write("\t".join(r) + "\n")
print(f"{len(rows)} modules recorded in {lib}/MANIFEST.tsv")
EOF

# the pipeline never needs these, and they hold the build host's settings
rm -rf "$LIB/conf" "$LIB/jobs" "$LIB/logs" "$LIB/metrics" "$LIB/workspace" 2>/dev/null || true

rm -rf "$VENV"
if [ "${MAKE_TARBALL:-1}" != "0" ]; then
    tar -C "$OUT" -cf - cravat_v3 | gzip -1 > "$OUT/cravat_v3.tar.gz"
    du -sh "$OUT/cravat_v3.tar.gz"
fi
du -sh "$LIB"

# ctat-mutations-DV

RNA-seq variant detection and annotation with DeepVariant, for Illumina short reads, PacBio long
reads and single-cell data.

**Documentation is in the [wiki](https://github.com/MethodsDev/ctat-mutations-DV/wiki).** It is
also included in this repository as a submodule, under `wiki/`.

- [Installation](https://github.com/MethodsDev/ctat-mutations-DV/wiki/Installation)
- [Running ctat-mutations-DV](https://github.com/MethodsDev/ctat-mutations-DV/wiki/Running-ctat-mutations-DV)
- [Output files](https://github.com/MethodsDev/ctat-mutations-DV/wiki/Output-files)
- [Variant annotation](https://github.com/MethodsDev/ctat-mutations-DV/wiki/Variant-annotation), including OpenCRAVAT licensing
- [Cluster-guided single-cell workflow](https://github.com/MethodsDev/ctat-mutations-DV/wiki/Cluster-guided-single-cell-workflow)
- [Running on Terra](https://github.com/MethodsDev/ctat-mutations-DV/wiki/Running-on-Terra)
- [Citations](https://github.com/MethodsDev/ctat-mutations-DV/wiki/Citations)

## Quick start

```bash
git clone --recursive https://github.com/MethodsDev/ctat-mutations-DV.git
cd ctat-mutations-DV
./download_cromwell.sh

./ctat-mutations-DV \
    --left reads_R1.fastq.gz --right reads_R2.fastq.gz \
    --genome_lib_dir /path/to/ctat_genome_lib_build_dir \
    --sample_id my_sample -O my_sample_out --cpu 16
```

This needs Docker and the CTAT genome lib; see
[Installation](https://github.com/MethodsDev/ctat-mutations-DV/wiki/Installation). On Terra, use
the preconfigured
[hg38_ctat-mutations-DV](https://dockstore.org/workflows/github.com/MethodsDev/ctat-mutations-DV/hg38_ctat-mutations-DV:master?tab=info)
workflow.

## OpenCRAVAT licensing

Some OpenCRAVAT modules used for annotation, notably CHASMplus and VEST, are free for academic and
non-commercial use only. Academic and non-commercial users need not do anything. Commercial users
should contact OpenCRAVAT (https://opencravat.org) to arrange licensing before using these
annotations, or run with OpenCRAVAT turned off (`--no_cravat`, or `incl_cravat=false` in the WDL).

Release notes: [CHANGELOG.txt](CHANGELOG.txt)

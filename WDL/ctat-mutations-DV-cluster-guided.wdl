version 1.0

# Cluster-guided variant detection and annotation.
#
# A variant confined to one cell cluster is diluted in the full-sample pileup and falls below the
# caller's threshold. In internal benchmarks against matched WGS, DeepVariant's PASS rate at clear
# somatic sites fell steeply as the carrying population's share of the reads dropped, while germline
# sites were unaffected. Calling each cluster separately recovers most of that loss.
#
# So this runs the caller twice over: once on everything, and once per cluster, plus a per-cluster
# count scan for low-fraction alleles. Then it re-measures every cluster at every site any arm
# found, annotates the sites, and writes one VCF with the clusters as samples: per-cluster depth,
# allele fraction, cells, background-test p-value and DeepVariant FILTER, plus the annotations.
#
# This workflow stops at detection and annotation. Interpreting the result -- germline, somatic,
# truncal, subclonal -- is a separate downstream step that reads this VCF, optionally alongside
# matched WGS germline and somatic VCFs.
#
# See docs/CLUSTER_GUIDED_DESIGN.md.

import "ctat-mutations-DV.wdl" as CM
import "subworkflows/annotate_variants.wdl" as VariantAnnotation

workflow ctat_mutations_DV_cluster_guided {

    input {
        String sample_id

        # Single-cell input is always an aligned BAM: cluster assignment needs cell-barcode tags.
        File bam
        File? bai

        # Two tab-separated columns, cell barcode then cluster name. A "cell_barcode<TAB>cluster"
        # header row is recognised and stripped.
        File cell_clusters_info

        File ref_fasta
        File ref_fasta_index

        Boolean is_long_reads = true
        String cell_barcode_bam_tag = "CB"
        # The workflow-wide default is XM. CUDLL output carries UB. Pass what the BAM actually has:
        # with the wrong tag every read becomes its own molecule and duplicates count separately.
        String umi_bam_tag = "UB"

        String main_chromosomes = ""

        # Clusters smaller than this are not called or scanned. Neither DeepVariant nor an error
        # model says anything useful about a dozen cells.
        Int min_cells_per_cluster = 25

        # ---- discovery scan
        Int scan_min_bq = 30
        Int scan_min_mapq = 30
        Int scan_n_trim = 5
        Int scan_min_alt_mol = 2
        Int scan_min_alt_cells = 2
        Int scan_background_rate_denominator = 200

        # ---- error model
        Boolean fit_per_cluster = false
        Float fit_max_alt_fraction = 0.15
        # "cells" or "molecules"; see docs/BETA_BINOMIAL_BACKGROUND_MODEL.md. On the PBMC test
        # slice the unit moves 45 of 14,852 sites and somatic calls from 299 (molecules) to 317
        # (cells), so it is a small effect -- but the test itself is not: disabling it with
        # alpha_level 1.0 gives 464 somatic calls, so it suppresses about a third of them.
        String fit_unit = "cells"
        Float alpha_level = 0.001

        # ---- region flags in the joint VCF
        # BED of HLA / MHC / IG / TR loci, 4th column a tag, written to INFO/IMMUNE_LOCUS.
        File? immune_loci_bed

        # Recurrence panel of normals from build_recurrence_pon.py, bgzipped and indexed. Its
        # PON_N and PON_N_LOWVAF counts are added to INFO; nothing is filtered.
        File? pon_vcf
        File? pon_vcf_index

        # ---- annotation resources, passed straight through to both arms
        File? db_snp_vcf
        File? db_snp_vcf_index
        File? gnomad_vcf
        File? gnomad_vcf_index
        File? alphamissense_vcf
        File? alphamissense_vcf_index
        File? cravat_lib_tar_gz   # cravat_v3.tar.gz (OpenCRAVAT module library), or
        String? cravat_lib_dir    # an installed cravat_v3 directory
        File? rna_editing_vcf
        File? rna_editing_vcf_index
        File? repeat_mask_bed
        File? ref_splice_adj_regions_bed
        File? ref_bed
        String? genome_version

        Boolean incl_snpEff = true
        Boolean incl_dbsnp = true
        Boolean incl_gnomad = true
        Boolean incl_rna_editing = true
        Boolean incl_repeats = true
        Boolean incl_homopolymers = true
        Boolean incl_splice_dist = true
        Boolean incl_alphamissense = true
        Boolean incl_cravat = true  # runs only when cravat_lib_tar_gz or cravat_lib_dir is provided

        Boolean deepvariant_use_gpu = false
        String deepvariant_docker = "google/deepvariant:1.10.0"
        String deepvariant_docker_gpu = "google/deepvariant:1.10.0-gpu"
        Int deepvariant_shards = 18
        Int normalize_max_cov_level = 1000
        Boolean normalize_by_strand = false

        Int variant_annotation_cpu = 5

        Int preemptible = 2
        String docker = "trinityctat/ctat_mutations_dv:latest"
        String scripts_path = "/usr/local/src/ctat-mutations/src"
        String plugins_path = "/usr/local/src/ctat-mutations/plugins"
        Int partition_cpu = 8
    }

    parameter_meta {
        cell_clusters_info: {help: "Two columns, cell barcode and cluster name, tab separated."}
        min_cells_per_cluster: {help: "Clusters with fewer cells are skipped entirely."}
        umi_bam_tag: {help: "UMI tag in the BAM. CUDLL output uses UB, not the XM default."}
        fit_per_cluster: {help: "Fit the error model separately per cluster, falling back to the pooled fit for clusters with too few background positions."}
    }

    # ----------------------------------------------------------------- full-sample arm
    # The existing workflow, unaltered, annotation and reports included. This is the germline
    # backbone and the reference the per-cluster calls are compared against.
    call CM.ctat_mutations_DV as FullSample {
        input:
            sample_id = sample_id,
            bam = bam,
            bai = bai,
            ref_fasta = ref_fasta,
            ref_fasta_index = ref_fasta_index,
            is_long_reads = is_long_reads,
            cell_barcode_bam_tag = cell_barcode_bam_tag,
            umi_bam_tag = umi_bam_tag,
            normalize_max_cov_level = normalize_max_cov_level,
            normalize_by_strand = normalize_by_strand,
            annotate_variants = true,
            filter_cancer_variants = true,
            db_snp_vcf = db_snp_vcf,
            db_snp_vcf_index = db_snp_vcf_index,
            gnomad_vcf = gnomad_vcf,
            gnomad_vcf_index = gnomad_vcf_index,
            alphamissense_vcf = alphamissense_vcf,
            alphamissense_vcf_index = alphamissense_vcf_index,
            cravat_lib_tar_gz = cravat_lib_tar_gz,
            cravat_lib_dir = cravat_lib_dir,
            rna_editing_vcf = rna_editing_vcf,
            rna_editing_vcf_index = rna_editing_vcf_index,
            repeat_mask_bed = repeat_mask_bed,
            ref_splice_adj_regions_bed = ref_splice_adj_regions_bed,
            ref_bed = ref_bed,
            genome_version = genome_version,
            incl_snpEff = incl_snpEff,
            incl_dbsnp = incl_dbsnp,
            incl_gnomad = incl_gnomad,
            incl_rna_editing = incl_rna_editing,
            incl_repeats = incl_repeats,
            incl_homopolymers = incl_homopolymers,
            incl_splice_dist = incl_splice_dist,
            incl_alphamissense = incl_alphamissense,
            incl_cravat = incl_cravat,
            deepvariant_use_gpu = deepvariant_use_gpu,
            deepvariant_docker = deepvariant_docker,
            deepvariant_docker_gpu = deepvariant_docker_gpu,
            deepvariant_shards = deepvariant_shards,
            preemptible = preemptible,
            docker = docker,
            scripts_path = scripts_path,
            plugins_path = plugins_path
    }

    # ----------------------------------------------------------------- partition
    call PartitionBamByCellCluster {
        input:
            sample_id = sample_id,
            cell_clusters_info = cell_clusters_info,
            inputBAM = bam,
            cell_barcode_tag = cell_barcode_bam_tag,
            main_chromosomes = main_chromosomes,
            min_cells_per_cluster = min_cells_per_cluster,
            scripts_path = scripts_path,
            docker = docker,
            cpu = partition_cpu,
            preemptible = preemptible
    }

    # ----------------------------------------------------------------- per-cluster discovery
    scatter (i in range(length(PartitionBamByCellCluster.partitioned_bams))) {

        # Derived from the BAM's own filename, NOT from a parallel list. The partition task builds
        # its name list with a shell loop and the engine builds this array with glob(), and those
        # are two different sorters: shell globbing follows the container's locale collation while
        # the engine sorts by codepoint. On this sample's clusters -- thirteen capitalised names
        # plus "pDC" -- the two orders differ, and the only symptom would be every cluster's
        # variants filed under another cluster's name.
        String cluster_name = sub(
            basename(PartitionBamByCellCluster.partitioned_bams[i], ".bam"),
            "^" + sample_id + "\\.", "")

        # The same workflow as the full-sample arm, so "how a BAM becomes variant-ready" has one
        # definition. Annotation and the cancer report are off: annotating fourteen times over
        # would cost fourteen times as much and produce nothing the single pass on the union does
        # not already give.
        call CM.ctat_mutations_DV as ClusterArm {
            input:
                sample_id = sample_id + "." + cluster_name,
                bam = PartitionBamByCellCluster.partitioned_bams[i],
                bai = PartitionBamByCellCluster.partitioned_bais[i],
                ref_fasta = ref_fasta,
                ref_fasta_index = ref_fasta_index,
                is_long_reads = is_long_reads,
                cell_barcode_bam_tag = cell_barcode_bam_tag,
                umi_bam_tag = umi_bam_tag,
                normalize_max_cov_level = normalize_max_cov_level,
                normalize_by_strand = normalize_by_strand,
                annotate_variants = false,
                filter_cancer_variants = false,
                deepvariant_use_gpu = deepvariant_use_gpu,
                deepvariant_docker = deepvariant_docker,
                deepvariant_docker_gpu = deepvariant_docker_gpu,
                deepvariant_shards = deepvariant_shards,
                preemptible = preemptible,
                docker = docker,
                scripts_path = scripts_path,
                plugins_path = plugins_path
        }

        # Runs alongside DeepVariant on the same reads DeepVariant saw, and finds the low-fraction
        # alleles DeepVariant's own threshold rejects.
        call ClusterAlleleScan {
            input:
                bam = ClusterArm.variant_calling_bam,
                bai = ClusterArm.variant_calling_bai,
                ref_fasta = ref_fasta,
                ref_fasta_index = ref_fasta_index,
                cluster = cluster_name,
                cell_barcode_tag = cell_barcode_bam_tag,
                umi_tag = umi_bam_tag,
                chromosomes = main_chromosomes,
                min_bq = scan_min_bq,
                min_mapq = scan_min_mapq,
                n_trim = scan_n_trim,
                min_alt_mol = scan_min_alt_mol,
                background_rate_denominator = scan_background_rate_denominator,
                scripts_path = scripts_path,
                docker = docker,
                preemptible = preemptible
        }
    }

    # ----------------------------------------------------------------- the catalogue
    call BuildUnionSites {
        input:
            sample_id = sample_id,
            # PASS calls only, from both arms. The unfiltered DeepVariant output also carries
            # RefCall rows -- positions the caller examined and judged to be reference -- and
            # putting those in the catalogue would add thousands of sites to re-measure in every
            # cluster for no gain, since the catalogue's own scan already covers low-fraction
            # alleles at far better sensitivity than a RefCall row implies.
            vcfs = flatten([select_all([FullSample.deepvariant_pass_vcf]),
                            select_all(ClusterArm.deepvariant_pass_vcf)]),
            pooled_vcf = FullSample.deepvariant_pass_vcf,
            scans = ClusterAlleleScan.counts,
            min_alt_mol = scan_min_alt_mol,
            min_alt_cells = scan_min_alt_cells,
            scripts_path = scripts_path,
            docker = docker,
            preemptible = preemptible
    }

    # Annotated ONCE, on a sites-only VCF, and carried into the joint VCF. The annotations are the
    # only evidence about a variant that does not depend on how deeply this sample happened to
    # cover the position, which downstream interpretation needs wherever read depth runs out.
    call VariantAnnotation.annotate_variants_wf as AnnotateUnion {
        input:
            input_vcf = BuildUnionSites.sites_vcf,
            input_vcf_index = BuildUnionSites.sites_vcf_index,
            base_name = sample_id + ".cluster_union",
            ref_fasta = ref_fasta,
            ref_fasta_index = ref_fasta_index,
            incl_snpEff = incl_snpEff,
            incl_dbsnp = incl_dbsnp,
            incl_gnomad = incl_gnomad,
            incl_rna_editing = incl_rna_editing,
            incl_repeats = incl_repeats,
            incl_homopolymers = incl_homopolymers,
            incl_splice_dist = incl_splice_dist,
            incl_alphamissense = incl_alphamissense,
            incl_cravat = incl_cravat,
            dbsnp_vcf = db_snp_vcf,
            dbsnp_vcf_index = db_snp_vcf_index,
            gnomad_vcf = gnomad_vcf,
            gnomad_vcf_index = gnomad_vcf_index,
            alphamissense_vcf = alphamissense_vcf,
            alphamissense_vcf_index = alphamissense_vcf_index,
            cravat_lib_tar_gz = cravat_lib_tar_gz,
            cravat_lib_dir = cravat_lib_dir,
            rna_editing_vcf = rna_editing_vcf,
            rna_editing_vcf_index = rna_editing_vcf_index,
            ref_splice_adj_regions_bed = ref_splice_adj_regions_bed,
            repeat_mask_bed = repeat_mask_bed,
            genome_version = genome_version,
            docker = docker,
            scripts_path = scripts_path,
            plugins_path = plugins_path,
            cpu = variant_annotation_cpu,
            preemptible = preemptible
    }

    if (defined(pon_vcf)) {
        call AnnotatePoN {
            input:
                sites_vcf = AnnotateUnion.vcf,
                pon_vcf = select_first([pon_vcf]),
                pon_vcf_index = select_first([pon_vcf_index]),
                sample_id = sample_id,
                docker = docker,
                preemptible = preemptible
        }
    }

    # ----------------------------------------------------------------- re-measurement
    # Every cluster is counted at every union site, so a cell of the matrix is never empty for
    # want of asking. Without this a site found in one cluster has no record in the others, and
    # "covered, all reference" cannot be distinguished from "never sequenced here".
    scatter (i in range(length(PartitionBamByCellCluster.partitioned_bams))) {
        call ClusterAlleleRecount {
            input:
                bam = ClusterArm.variant_calling_bam[i],
                bai = ClusterArm.variant_calling_bai[i],
                ref_fasta = ref_fasta,
                ref_fasta_index = ref_fasta_index,
                cluster = PartitionBamByCellCluster.cluster_names[i],
                sites_vcf = BuildUnionSites.sites_vcf,
                cell_barcode_tag = cell_barcode_bam_tag,
                umi_tag = umi_bam_tag,
                min_bq = scan_min_bq,
                min_mapq = scan_min_mapq,
                n_trim = scan_n_trim,
                scripts_path = scripts_path,
                docker = docker,
                preemptible = preemptible
        }
    }

    call ClusterAlleleRecount as PooledRecount {
        input:
            bam = FullSample.variant_calling_bam,
            bai = FullSample.variant_calling_bai,
            ref_fasta = ref_fasta,
            ref_fasta_index = ref_fasta_index,
            cluster = "POOLED",
            sites_vcf = BuildUnionSites.sites_vcf,
            cell_barcode_tag = cell_barcode_bam_tag,
            umi_tag = umi_bam_tag,
            min_bq = scan_min_bq,
            min_mapq = scan_min_mapq,
            n_trim = scan_n_trim,
            scripts_path = scripts_path,
            docker = docker,
            preemptible = preemptible
    }

    # ----------------------------------------------------------------- error model
    call FitBackgroundModel {
        input:
            sample_id = sample_id,
            scans = ClusterAlleleScan.counts,
            per_cluster = fit_per_cluster,
            max_alt_fraction = fit_max_alt_fraction,
            unit = fit_unit,
            scripts_path = scripts_path,
            docker = docker,
            preemptible = preemptible
    }

    scatter (counts in flatten([ClusterAlleleRecount.counts, [PooledRecount.counts]])) {
        call TestAgainstBackground {
            input:
                counts = counts,
                params = FitBackgroundModel.params,
                alpha_level = alpha_level,
                scripts_path = scripts_path,
                docker = docker,
                preemptible = preemptible
        }
    }

    # Calibration is checked on the SCAN tables, because only those carry the sampled background
    # positions the check needs. Running it on the re-measurement tables instead would report
    # nothing at all: those hold only the catalogue's sites, so the tool finds no background rows
    # and says so, and a QC output that is structurally always empty is worse than none.
    #
    # Full-sample PASS sites are excluded before the count. Hash-selected background positions
    # include real variants at the population rate, and in this sample the top "background" hits
    # were heterozygous and homozygous germline sites, which would make a correctly calibrated
    # model look broken.
    scatter (scan in ClusterAlleleScan.counts) {
        call TestAgainstBackground as CalibrationCheck {
            input:
                counts = scan,
                params = FitBackgroundModel.params,
                alpha_level = alpha_level,
                known_sites_vcf = FullSample.deepvariant_pass_vcf,
                scripts_path = scripts_path,
                docker = docker,
                preemptible = preemptible
        }
    }

    # ----------------------------------------------------------------- joint VCF
    call BuildJointClusterVCF {
        input:
            sample_id = sample_id,
            tested = TestAgainstBackground.tested,
            pooled_sample_name = "POOLED",
            pooled_pass_vcf = FullSample.deepvariant_pass_vcf,
            pooled_dv_vcf = FullSample.deepvariant_vcf,
            cluster_names = cluster_name,
            cluster_dv_vcfs = ClusterArm.deepvariant_vcf,
            annotated_sites_vcf = select_first([AnnotatePoN.vcf, AnnotateUnion.vcf]),
            immune_loci_bed = immune_loci_bed,
            alu_bed = repeat_mask_bed,
            alpha_level = alpha_level,
            min_alt_mol = scan_min_alt_mol,
            min_alt_cells = scan_min_alt_cells,
            scripts_path = scripts_path,
            docker = docker,
            preemptible = preemptible
    }

    output {
        # full-sample arm, exactly what the existing workflow produces
        File full_sample_vcf = FullSample.deepvariant_vcf
        File? full_sample_annotated_vcf = FullSample.annotated_vcf
        File? full_sample_cancer_igv_report = FullSample.cancer_igv_report
        File? full_sample_cancer_variants_tsv = FullSample.cancer_variants_tsv

        # the headline product: one VCF, clusters as samples, per-cluster evidence and annotations
        File joint_cluster_vcf = BuildJointClusterVCF.joint_vcf
        File joint_cluster_vcf_index = BuildJointClusterVCF.joint_vcf_index
        File joint_cluster_summary = BuildJointClusterVCF.summary_json

        # the pieces, kept so detection can be redone at other thresholds without recalling
        File union_sites_vcf = BuildUnionSites.sites_vcf
        File annotated_union_vcf = select_first([AnnotatePoN.vcf, AnnotateUnion.vcf])
        File background_model_params = FitBackgroundModel.params
        Array[File] calibration_qc = CalibrationCheck.qc_json
        Array[File] per_cluster_vcfs = ClusterArm.deepvariant_vcf
        Array[File?] per_cluster_pass_vcfs = ClusterArm.deepvariant_pass_vcf
        Array[File] per_cluster_scans = ClusterAlleleScan.counts
        Array[File] per_cluster_evidence = TestAgainstBackground.tested
        Array[String] cluster_names_used = cluster_name
        File cluster_partition_report = PartitionBamByCellCluster.report
    }
}


task PartitionBamByCellCluster {
    input {
        String sample_id
        File cell_clusters_info
        File inputBAM
        String cell_barcode_tag = "CB"
        String main_chromosomes = ""
        Int min_cells_per_cluster = 25
        String scripts_path
        String docker
        Int cpu = 8
        Int preemptible
        Int? memoryGB
    }

    # Borrowed from LRAA (MethodsDev/LongReadAlignmentAssembler), BSD-3-Clause, Broad Institute,
    # with two additions: clusters below a cell count are dropped, and the emitted BAMs are
    # indexed, which the callers downstream require and this workflow never creates otherwise.
    Int disksize = ceil(5 * size(inputBAM, "GB")) + 20
    Float bam_size_gib = size(inputBAM, "GiB")
    Float mem_raw = 0.3 * bam_size_gib
    Int computed_memoryGB = if mem_raw > 16.0 then ceil(mem_raw) else 16
    Int effective_memoryGB = select_first([memoryGB, computed_memoryGB])

    command <<<
        set -ex

        BAM="~{inputBAM}"

        # An index is what lets the partitioner fetch the wanted references instead of
        # decompressing the whole library. Through a symlink, because the localized input is
        # read-only and samtools writes beside its argument.
        if [ -n "~{main_chromosomes}" ]; then
            ln -s "~{inputBAM}" restrict_input.bam
            if [ -f "~{inputBAM}.bai" ]; then
                ln -s "~{inputBAM}.bai" restrict_input.bam.bai
            else
                samtools index -@ ~{cpu} restrict_input.bam
            fi
            BAM="$(pwd)/restrict_input.bam"
        fi

        # The cluster file is documented as headerless, so the header row is matched exactly
        # rather than dropped positionally: an unconditional "tail -n +2" would silently discard
        # a real cell's assignment in a file that genuinely has no header.
        CLUSTERS="~{cell_clusters_info}"
        if [ "$(head -n 1 "$CLUSTERS")" = "$(printf 'cell_barcode\tcluster')" ]; then
            tail -n +2 "$CLUSTERS" > clusters.noheader.tsv
            CLUSTERS="$(pwd)/clusters.noheader.tsv"
            echo "stripped cell_barcode/cluster header" >&2
        fi

        mkdir -p partitioned_bams
        cd partitioned_bams/

        python3 ~{scripts_path}/partition_bam_by_cell_cluster.py \
            --bam "$BAM" \
            --cell_clusters "$CLUSTERS" \
            --output_prefix ~{sample_id} \
            --cell_barcode_tag ~{cell_barcode_tag} \
            ~{if main_chromosomes != "" then "--restrict_to_chromosomes '" + main_chromosomes + "'" else ""} \
            --threads ~{cpu}

        # Drop clusters too small to say anything about, and record what was dropped so the
        # decision is visible rather than inferred from a missing output.
        : > ../partition_report.tsv
        printf 'cluster\tn_cells\tkept\n' >> ../partition_report.tsv
        : > ../cluster_names.txt
        for cells in ./*.cells.txt; do
            base="${cells%.cells.txt}"
            cluster="$(basename "$base")"
            cluster="${cluster#~{sample_id}.}"
            n=$(wc -l < "$cells")
            if [ "$n" -lt ~{min_cells_per_cluster} ]; then
                printf '%s\t%s\tno\n' "$cluster" "$n" >> ../partition_report.tsv
                echo "dropping cluster $cluster: $n cells, below ~{min_cells_per_cluster}" >&2
                rm -f "$base.bam" "$cells"
                continue
            fi
            printf '%s\t%s\tyes\n' "$cluster" "$n" >> ../partition_report.tsv
            echo "$cluster" >> ../cluster_names.txt
        done

        if [ ! -s ../cluster_names.txt ]; then
            echo "no cluster reached ~{min_cells_per_cluster} cells; nothing to call" >&2
            exit 1
        fi

        # Every downstream caller needs an index and nothing else in this workflow makes one.
        for b in ./*.bam; do samtools index -@ ~{cpu} "$b"; done

        ls -1 ./*.bam
    >>>

    output {
        # One BAM per kept cluster. The arrays are index-aligned: the partitioner materializes a
        # BAM for every cluster before dispatching any read, and the glob sort order is the same
        # for all three.
        Array[File] partitioned_bams = glob("partitioned_bams/*.bam")
        Array[File] partitioned_bais = glob("partitioned_bams/*.bam.bai")
        Array[File] partitioned_cell_lists = glob("partitioned_bams/*.cells.txt")
        Array[String] cluster_names = read_lines("cluster_names.txt")
        File report = "partition_report.tsv"
    }

    runtime {
        docker: docker
        cpu: cpu
        memory: "~{effective_memoryGB} GiB"
        disks: "local-disk ~{disksize} SSD"
        preemptible: preemptible
    }
}


task ClusterAlleleScan {
    input {
        File bam
        File bai
        File ref_fasta
        File ref_fasta_index
        String cluster
        String cell_barcode_tag
        String umi_tag
        String chromosomes = ""
        Int min_bq
        Int min_mapq
        Int n_trim
        Int min_alt_mol
        Int background_rate_denominator
        String scripts_path
        String docker
        Int preemptible
        Int cpu = 2
        Float memory = 8
    }

    command <<<
        set -ex

        ln -s ~{bam} input.bam
        ln -s ~{bai} input.bam.bai

        python3 ~{scripts_path}/cluster_allele_counts.py \
            --bam input.bam \
            --ref_fasta ~{ref_fasta} \
            --cluster ~{cluster} \
            --mode scan \
            --cell_barcode_tag ~{cell_barcode_tag} \
            --umi_tag ~{umi_tag} \
            ~{if chromosomes != "" then "--chromosomes '" + chromosomes + "'" else ""} \
            --min_bq ~{min_bq} \
            --min_mapq ~{min_mapq} \
            --n_trim ~{n_trim} \
            --min_alt_mol ~{min_alt_mol} \
            --background_rate_denominator ~{background_rate_denominator} \
            --output ~{cluster}.scan.tsv.gz
    >>>

    output {
        File counts = "~{cluster}.scan.tsv.gz"
    }

    runtime {
        docker: docker
        cpu: cpu
        memory: memory + " GB"
        disks: "local-disk " + ceil(size(bam, "GB") * 2 + size(ref_fasta, "GB") + 30) + " HDD"
        preemptible: preemptible
    }
}


task ClusterAlleleRecount {
    input {
        File bam
        File bai
        File ref_fasta
        File ref_fasta_index
        String cluster
        File sites_vcf
        String cell_barcode_tag
        String umi_tag
        Int min_bq
        Int min_mapq
        Int n_trim
        String scripts_path
        String docker
        Int preemptible
        Int cpu = 2
        Float memory = 8
    }

    command <<<
        set -ex

        ln -s ~{bam} input.bam
        ln -s ~{bai} input.bam.bai

        python3 ~{scripts_path}/cluster_allele_counts.py \
            --bam input.bam \
            --ref_fasta ~{ref_fasta} \
            --cluster ~{cluster} \
            --mode recount \
            --sites ~{sites_vcf} \
            --cell_barcode_tag ~{cell_barcode_tag} \
            --umi_tag ~{umi_tag} \
            --min_bq ~{min_bq} \
            --min_mapq ~{min_mapq} \
            --n_trim ~{n_trim} \
            --output ~{cluster}.recount.tsv.gz
    >>>

    output {
        File counts = "~{cluster}.recount.tsv.gz"
    }

    runtime {
        docker: docker
        cpu: cpu
        memory: memory + " GB"
        disks: "local-disk " + ceil(size(bam, "GB") * 2 + size(ref_fasta, "GB") + 30) + " HDD"
        preemptible: preemptible
    }
}


task BuildUnionSites {
    input {
        String sample_id
        Array[File] vcfs
        File? pooled_vcf
        Array[File] scans
        Int min_alt_mol
        Int min_alt_cells
        String scripts_path
        String docker
        Int preemptible
        Float memory = 8
    }

    command <<<
        set -ex

        # FOUND_IN tells the full-sample arm's calls from the per-cluster ones by file basename.
        POOLED_ARG=""
        if [ -n "~{pooled_vcf}" ]; then
            POOLED_ARG="--pooled_vcf $(basename ~{pooled_vcf})"
        fi

        python3 ~{scripts_path}/cluster_joint_vcf.py sites \
            --vcf ~{sep=' ' vcfs} \
            $POOLED_ARG \
            --scan ~{sep=' ' scans} \
            --min_alt_mol ~{min_alt_mol} \
            --min_alt_cells ~{min_alt_cells} \
            --output ~{sample_id}.cluster_union_sites.vcf

        bgzip ~{sample_id}.cluster_union_sites.vcf
        tabix -p vcf ~{sample_id}.cluster_union_sites.vcf.gz
    >>>

    output {
        File sites_vcf = "~{sample_id}.cluster_union_sites.vcf.gz"
        File sites_vcf_index = "~{sample_id}.cluster_union_sites.vcf.gz.tbi"
    }

    runtime {
        docker: docker
        memory: memory + " GB"
        disks: "local-disk 50 HDD"
        preemptible: preemptible
    }
}


task AnnotatePoN {
    input {
        File sites_vcf
        File pon_vcf
        File pon_vcf_index
        String sample_id
        String docker
        Int preemptible
    }

    command <<<
        set -ex
        cp ~{sites_vcf} sites.vcf.gz
        bcftools index -t -f sites.vcf.gz
        bcftools annotate -a ~{pon_vcf} -c INFO/PON_N,INFO/PON_N_LOWVAF \
            -Oz -o ~{sample_id}.cluster_union.pon.vcf.gz sites.vcf.gz
        bcftools index -t ~{sample_id}.cluster_union.pon.vcf.gz
    >>>

    output {
        File vcf = "~{sample_id}.cluster_union.pon.vcf.gz"
        File vcf_index = "~{sample_id}.cluster_union.pon.vcf.gz.tbi"
    }

    runtime {
        docker: docker
        memory: "4 GB"
        disks: "local-disk 50 HDD"
        preemptible: preemptible
    }
}


task FitBackgroundModel {
    input {
        String sample_id
        Array[File] scans
        Boolean per_cluster
        Float max_alt_fraction
        # Counting unit for the background fit. "cells" counts a cell once however many of its
        # molecules carry the alt; molecules within one cell share an RT event, an amplification
        # history and that cell's allele-specific expression, so they are not independent draws.
        # cmd_test reads the unit back out of the params file rather than taking a flag, so this
        # cannot drift out of step with the test.
        String unit = "cells"
        String scripts_path
        String docker
        Int preemptible
        Float memory = 16
    }

    command <<<
        set -ex

        python3 ~{scripts_path}/cluster_betabinom.py fit \
            --counts ~{sep=' ' scans} \
            ~{if per_cluster then "--per_cluster" else ""} \
            --max_alt_fraction ~{max_alt_fraction} \
            --unit ~{unit} \
            --output ~{sample_id}.background_model.json

        cat ~{sample_id}.background_model.json
    >>>

    output {
        File params = "~{sample_id}.background_model.json"
    }

    runtime {
        docker: docker
        memory: memory + " GB"
        disks: "local-disk 50 HDD"
        preemptible: preemptible
    }
}


task TestAgainstBackground {
    input {
        File counts
        File params
        Float alpha_level
        File? known_sites_vcf
        String scripts_path
        String docker
        Int preemptible
        Float memory = 8
    }

    String base = basename(basename(counts, ".gz"), ".tsv")

    command <<<
        set -ex

        python3 ~{scripts_path}/cluster_betabinom.py test \
            --counts ~{counts} \
            --params ~{params} \
            --alpha_level ~{alpha_level} \
            ~{"--known_sites " + known_sites_vcf} \
            --qc_json ~{base}.calibration.json \
            --output ~{base}.tested.tsv.gz
    >>>

    output {
        File tested = "~{base}.tested.tsv.gz"
        File qc_json = "~{base}.calibration.json"
    }

    runtime {
        docker: docker
        memory: memory + " GB"
        disks: "local-disk " + ceil(size(counts, "GB") * 5 + 20) + " HDD"
        preemptible: preemptible
    }
}


task BuildJointClusterVCF {
    input {
        String sample_id
        Array[File] tested
        String pooled_sample_name
        File? pooled_pass_vcf
        File pooled_dv_vcf
        Array[String] cluster_names
        Array[File] cluster_dv_vcfs
        File? annotated_sites_vcf
        File? immune_loci_bed
        File? alu_bed
        Float alpha_level
        Int min_alt_mol
        Int min_alt_cells
        String scripts_path
        String docker
        Int preemptible
        Float memory = 32
    }

    command <<<
        set -ex

        # The pooled table is passed as the pooled sample, every other table as a cluster. They
        # are told apart by the cluster column the counter wrote into each row, not by filename.
        mkdir -p cluster_tables
        POOLED=""
        for f in ~{sep=' ' tested}; do
            name=$(zcat "$f" | awk -F'\t' 'NR==2{print $1; exit}')
            if [ "$name" = "~{pooled_sample_name}" ]; then
                POOLED="$f"
            else
                cp "$f" cluster_tables/
            fi
        done

        # Each cluster's own DeepVariant VCF, paired with its name, for FORMAT/DVF.
        names=(~{sep=' ' cluster_names})
        dvs=(~{sep=' ' cluster_dv_vcfs})
        DV_ARGS=""
        for i in "${!names[@]}"; do
            DV_ARGS="$DV_ARGS ${names[$i]}=${dvs[$i]}"
        done

        python3 ~{scripts_path}/cluster_joint_vcf.py build \
            --tested ./cluster_tables/* \
            ~{"--pooled_pass_vcf " + pooled_pass_vcf} \
            ~{"--annotated_sites_vcf " + annotated_sites_vcf} \
            ${POOLED:+--pooled_tested $POOLED} \
            --dv_vcf ~{pooled_sample_name}=~{pooled_dv_vcf} $DV_ARGS \
            ~{"--immune_bed " + immune_loci_bed} \
            ~{"--alu_bed " + alu_bed} \
            --alpha_level ~{alpha_level} \
            --min_alt_mol ~{min_alt_mol} \
            --min_alt_cells ~{min_alt_cells} \
            --summary_json ~{sample_id}.joint_cluster_summary.json \
            --output ~{sample_id}.joint_cluster.vcf

        bgzip ~{sample_id}.joint_cluster.vcf
        tabix -p vcf ~{sample_id}.joint_cluster.vcf.gz

        cat ~{sample_id}.joint_cluster_summary.json
    >>>

    output {
        File joint_vcf = "~{sample_id}.joint_cluster.vcf.gz"
        File joint_vcf_index = "~{sample_id}.joint_cluster.vcf.gz.tbi"
        File summary_json = "~{sample_id}.joint_cluster_summary.json"
    }

    runtime {
        docker: docker
        memory: memory + " GB"
        disks: "local-disk 100 HDD"
        preemptible: preemptible
    }
}

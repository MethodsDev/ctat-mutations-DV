version 1.0


import "ctat-mutations-DV.Terra.wdl" as CTAT_Mutations_Terra


workflow ctat_mutations_DV_Terra_hg38 {


  input {

    String docker = "trinityctat/ctat_mutations_dv:latest"
    String deepvariant_docker = "google/deepvariant:1.10.0"
    String deepvariant_docker_gpu = "google/deepvariant:1.10.0-gpu"
    Boolean deepvariant_use_gpu = false
    String sample_id
    File? fastq_left
    File? fastq_right
    File? bam
    File? bai
    File? intervals
    Boolean annotate_variants = true
    Boolean singlecell_mode = false
    String cell_barcode_bam_tag = "CB"
    String umi_bam_tag = "XM"
    Int normalize_max_cov_level = 1000
    Boolean normalize_by_strand = false
    Int normalize_memory_gb = 32
    Boolean is_long_reads = false
    Int preemptible = 2  # preemptible attempts per task before falling back to a regular VM; 0 disables

    # annotation toggles
    Boolean incl_snpEff = true
    Boolean incl_dbsnp = true
    Boolean incl_gnomad = true
    Boolean incl_rna_editing = true
    Boolean incl_repeats = true
    Boolean incl_homopolymers = true
    Boolean incl_splice_dist = true
    Boolean incl_alphamissense = true
    Boolean incl_cravat = true

    # Panel of normals: adds PON_N and PON_N_LOWVAF to the annotated VCF; filters nothing.
    # auto picks the panel from is_long_reads and singlecell_mode. Or name one: illumina_bulk,
    # bulk_kinnex, sc_kinnex_10x; or none. Use none for long reads that are not PacBio Kinnex.
    # pon_vcf (with pon_vcf_index) overrides this with a panel of your own.
    String pon = "auto"
    File? pon_vcf
    File? pon_vcf_index
  

	String gs_base_url = "gs://mdl-ctat-genome-libs/__genome_libs_StarFv1.10/GRCh38_gencode_v22_CTAT_lib_Mar012021.plug-n-play"


    Ctat_mutations_config pipe_inputs_config = {
      "genome_version" : "hg38",
      "ref_bed" : gs_base_url + "/ctat_mutation_lib/refGene.sort.bed.gz",
      "ref_fasta" : gs_base_url + "/ref_genome.fa",
      "ref_fasta_index" : gs_base_url + "/ref_genome.fa.fai",
      "cravat_lib_tar_gz" : gs_base_url + "/ctat_mutation_lib/cravat_v3.tar.gz",
      "alphamissense_vcf" : gs_base_url + "/ctat_mutation_lib/alphamissense.hg38.vcf.gz",
      "alphamissense_vcf_index" : gs_base_url + "/ctat_mutation_lib/alphamissense.hg38.vcf.gz.tbi",
      "db_snp_vcf" : gs_base_url + "/ctat_mutation_lib/dbsnp.vcf.gz",
      "db_snp_vcf_index" : gs_base_url + "/ctat_mutation_lib/dbsnp.vcf.gz.tbi",
      "gnomad_vcf" : gs_base_url + "/ctat_mutation_lib/gnomad-lite.vcf.gz",
      "gnomad_vcf_index" : gs_base_url + "/ctat_mutation_lib/gnomad-lite.vcf.gz.csi",
      "ref_splice_adj_regions_bed" : gs_base_url + "/ctat_mutation_lib/ref_annot.splice_adj.bed.gz",
      "repeat_mask_bed" : gs_base_url + "/ctat_mutation_lib/repeats_ucsc_gb.bed.gz",
      "rna_editing_vcf" : gs_base_url + "/ctat_mutation_lib/RNAediting.library.vcf.gz",
      "rna_editing_vcf_index" : gs_base_url + "/ctat_mutation_lib/RNAediting.library.vcf.gz.csi",
      "star_reference" : gs_base_url + "/ref_genome.fa.star.idx.tar.bz2",
      "mm2_genome_idx" : gs_base_url + "/ref_genome.fa.mm2",
      "mm2_splice_bed" : gs_base_url + "/ref_annot.gtf.mm2.splice.bed"

    }

  }
  

  # Current panel for each technology. An unrecognized name fails here, on the map lookup.
  Map[String, String] pon_bundles = {
    "illumina_bulk" : "ctat_dv_pon.illumina_bulk.hg38.v2",
    "bulk_kinnex" : "ctat_dv_pon.bulk_kinnex.hg38.v2",
    "sc_kinnex_10x" : "ctat_dv_pon.sc_kinnex_10x.hg38.v3"
  }
  # There is no panel for single-cell short reads.
  String pon_auto = if is_long_reads then (if singlecell_mode then "sc_kinnex_10x" else "bulk_kinnex")
                    else (if singlecell_mode then "none" else "illumina_bulk")
  String pon_choice = if pon == "auto" then pon_auto else pon

  if (!defined(pon_vcf) && pon_choice != "none") {
    File pon_lib_vcf = gs_base_url + "/ctat_mutation_lib/pon/" + pon_bundles[pon_choice] + "/recurrence_sites.vcf.gz"
    File pon_lib_vcf_index = pon_lib_vcf + ".tbi"
  }
  File? pon_vcf_use = if defined(pon_vcf) then pon_vcf else pon_lib_vcf
  File? pon_vcf_index_use = if defined(pon_vcf) then pon_vcf_index else pon_lib_vcf_index

  call CTAT_Mutations_Terra.ctat_mutations_Terra as CM_Terra_wf {

    input:
      docker = docker,
      deepvariant_docker = deepvariant_docker,
      deepvariant_docker_gpu = deepvariant_docker_gpu,
      deepvariant_use_gpu = deepvariant_use_gpu,
      sample_id = sample_id,
      fastq_left = fastq_left,
      fastq_right = fastq_right,
      bam = bam,
      bai = bai,
      intervals = intervals,
      annotate_variants = annotate_variants,
      singlecell_mode = singlecell_mode,
      cell_barcode_bam_tag = cell_barcode_bam_tag,
      umi_bam_tag = umi_bam_tag,
      normalize_max_cov_level = normalize_max_cov_level,
      normalize_by_strand = normalize_by_strand,
      normalize_memory_gb = normalize_memory_gb,
      is_long_reads = is_long_reads,
      pipe_inputs_config = pipe_inputs_config,
      pon_vcf = pon_vcf_use,
      pon_vcf_index = pon_vcf_index_use,
      preemptible = preemptible,

      incl_snpEff = incl_snpEff,
      incl_dbsnp = incl_dbsnp,
      incl_gnomad = incl_gnomad,
      incl_rna_editing = incl_rna_editing,
      incl_repeats = incl_repeats,
      incl_homopolymers = incl_homopolymers,
      incl_splice_dist = incl_splice_dist,
      incl_alphamissense = incl_alphamissense,
      incl_cravat = incl_cravat

  }

 output {
        # DeepVariant outputs (v5.0.0+)
        File deepvariant_vcf = CM_Terra_wf.deepvariant_vcf
        File deepvariant_vcf_index = CM_Terra_wf.deepvariant_vcf_index
        File? deepvariant_pass_vcf = CM_Terra_wf.deepvariant_pass_vcf
        File? deepvariant_pass_vcf_index = CM_Terra_wf.deepvariant_pass_vcf_index
        Array[File]? deepvariant_gvcf = CM_Terra_wf.deepvariant_gvcf

        # Variant-ready BAM used for calling
        File variant_ready_bam_file = CM_Terra_wf.variant_ready_bam_file
        File variant_ready_bai_file = CM_Terra_wf.variant_ready_bai_file

        # Variant calling BAM (replaces haplotype_caller_realigned_bam)
        File variant_calling_bam = CM_Terra_wf.variant_calling_bam
        File variant_calling_bai = CM_Terra_wf.variant_calling_bai

        # Annotated VCF
        File? annotated_vcf = CM_Terra_wf.annotated_vcf

        # Alignment outputs
        File? aligned_bam = CM_Terra_wf.aligned_bam
        File? aligned_bai = CM_Terra_wf.aligned_bai
        File? output_log_final = CM_Terra_wf.output_log_final
        File? output_SJ = CM_Terra_wf.output_SJ

        # Cancer variant reports
        File? cancer_igv_report = CM_Terra_wf.cancer_igv_report
        File? cancer_variants_tsv = CM_Terra_wf.cancer_variants_tsv
        File? cancer_vcf = CM_Terra_wf.cancer_vcf

        # Single-cell variant report (if applicable)
        File? single_cell_report_tsv_gz = CM_Terra_wf.single_cell_report_tsv_gz

 }


}

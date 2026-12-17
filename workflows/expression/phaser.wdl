version 1.0

struct RnaSample {
  String vcf_sample
  File bam
  File bai
  String? bam_sample
}

workflow Phaser {
  input {
    File cohort_vcf
    File cohort_index
    Array[RnaSample]+ samples
    String docker_image

    Boolean paired_end = true
    Int min_mapq = 255
    Int min_baseq = 10
    Boolean pass_only = true
    File? exclude_bed
    File? count_exclude_bed

    Int split_memory_gb = 8
    Int split_scratch_gb = 20
    Int phaser_threads = 4
    Int phaser_memory_gb = 32
    Int phaser_scratch_gb = 50
  }

  # Only the IDs go to the cohort task. Keep each alignment with its index.
  scatter (item in samples) {
    String sample_id = item.vcf_sample
  }

  call SelectGenotypes {
    input:
      cohort_vcf = cohort_vcf,
      cohort_index = cohort_index,
      sample_ids = sample_id,
      pass_only = pass_only,
      docker_image = docker_image,
      memory_gb = split_memory_gb,
      scratch_gb = split_scratch_gb
  }

  scatter (i in range(length(samples))) {
    call RunPhaser {
      input:
        vcf_sample = samples[i].vcf_sample,
        bam_sample = samples[i].bam_sample,
        bam = samples[i].bam,
        bai = samples[i].bai,
        vcf = SelectGenotypes.vcfs[i],
        tbi = SelectGenotypes.indexes[i],
        paired_end = paired_end,
        min_mapq = min_mapq,
        min_baseq = min_baseq,
        pass_only = pass_only,
        exclude_bed = exclude_bed,
        count_exclude_bed = count_exclude_bed,
        docker_image = docker_image,
        threads = phaser_threads,
        memory_gb = phaser_memory_gb,
        scratch_gb = phaser_scratch_gb
    }
  }

  output {
    Array[String] vcf_samples = sample_id
    Array[File] qc = RunPhaser.qc
    Array[File] allelic_counts = RunPhaser.allelic_counts
    Array[File] haplotypic_counts = RunPhaser.haplotypic_counts
    Array[File] haplotypes = RunPhaser.haplotypes
    Array[File] allele_config = RunPhaser.allele_config
    Array[File] variant_connections = RunPhaser.variant_connections
    Array[File] annotated_vcfs = RunPhaser.annotated_vcf
    Array[File] annotated_indexes = RunPhaser.annotated_index
    Array[File] logs = RunPhaser.log_file
  }
}

task SelectGenotypes {
  input {
    File cohort_vcf
    File cohort_index
    Array[String] sample_ids
    Boolean pass_only
    String docker_image
    Int memory_gb
    Int scratch_gb
  }

  Int disk_gb = ceil(size(cohort_vcf, "GB") + size(cohort_index, "GB")) + length(sample_ids) + scratch_gb

  command <<<
    set -euo pipefail
    echo "stage=SelectGenotypes start_time=$(date -u +%FT%TZ) dimensions=samples:~{length(sample_ids)}"
    # Read localized paths literally. Do not expand shell syntax in file names.
    {
      IFS= read -r vcf
      IFS= read -r index
      IFS= read -r ids
    } <<'WDL_PATHS'
    ~{cohort_vcf}
    ~{cohort_index}
    ~{write_lines(sample_ids)}
    WDL_PATHS
    python3 /opt/phaser/select_genotypes.py \
      --vcf "$vcf" --index "$index" --samples-file "$ids" \
      --sample-count ~{length(sample_ids)} --pass-only ~{true="1" false="0" pass_only}
    echo "stage=SelectGenotypes completion_time=$(date -u +%FT%TZ) outputs=selected/*.vcf.gz,selected/*.vcf.gz.tbi"
  >>>

  output {
    # Numeric, zero-padded names keep both glob results in input order.
    Array[File] vcfs = glob("selected/*.vcf.gz")
    Array[File] indexes = glob("selected/*.vcf.gz.tbi")
  }

  runtime {
    docker: docker_image
    cpu: 2
    memory: "~{memory_gb} GB"
    disks: "local-disk ~{disk_gb} SSD"
  }
}

task RunPhaser {
  input {
    String vcf_sample
    String? bam_sample
    File bam
    File bai
    File vcf
    File tbi
    Boolean paired_end
    Int min_mapq
    Int min_baseq
    Boolean pass_only
    File? exclude_bed
    File? count_exclude_bed
    String docker_image
    Int threads
    Int memory_gb
    Int scratch_gb
  }

  Int disk_gb = ceil(size(bam, "GB") + size(bai, "GB") + size(vcf, "GB") + size(tbi, "GB") +
                     size(exclude_bed, "GB") + size(count_exclude_bed, "GB")) + scratch_gb

  command <<<
    set -euo pipefail
    echo "stage=RunPhaser start_time=$(date -u +%FT%TZ) dimensions=samples:1,threads:~{threads}"
    {
      IFS= read -r bam
      IFS= read -r bai
      IFS= read -r vcf
      IFS= read -r tbi
      IFS= read -r exclude
      IFS= read -r counts
    } <<'WDL_PATHS'
    ~{bam}
    ~{bai}
    ~{vcf}
    ~{tbi}
    ~{default="" exclude_bed}
    ~{default="" count_exclude_bed}
    WDL_PATHS
    set --
    bam_sample='~{sub(select_first([bam_sample, ""]), "'", "'\"'\"'")}'
    if [[ -n "$bam_sample" ]]; then set -- "$@" --bam-sample "$bam_sample"; fi
    if [[ -n "$exclude" ]]; then set -- "$@" --exclude-bed "$exclude"; fi
    if [[ -n "$counts" ]]; then set -- "$@" --count-exclude-bed "$counts"; fi
    python3 /opt/phaser/run_phaser.py \
      --sample '~{sub(vcf_sample, "'", "'\"'\"'")}' \
      --bam "$bam" --bai "$bai" --vcf "$vcf" --tbi "$tbi" \
      --paired-end ~{true="1" false="0" paired_end} --pass-only ~{true="1" false="0" pass_only} \
      --min-mapq ~{min_mapq} --min-baseq ~{min_baseq} --threads ~{threads} "$@"
    echo "stage=RunPhaser completion_time=$(date -u +%FT%TZ) outputs=rna.qc.tsv,rna.*.txt,rna.vcf.gz,rna.vcf.gz.tbi,phaser.log"
  >>>

  output {
    File qc = "rna.qc.tsv"
    File allelic_counts = "rna.allelic_counts.txt"
    File haplotypic_counts = "rna.haplotypic_counts.txt"
    File haplotypes = "rna.haplotypes.txt"
    File allele_config = "rna.allele_config.txt"
    File variant_connections = "rna.variant_connections.txt"
    File annotated_vcf = "rna.vcf.gz"
    File annotated_index = "rna.vcf.gz.tbi"
    File log_file = "phaser.log"
  }

  runtime {
    docker: docker_image
    cpu: threads
    memory: "~{memory_gb} GB"
    disks: "local-disk ~{disk_gb} SSD"
  }
}

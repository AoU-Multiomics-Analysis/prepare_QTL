version 1.0

import "PbCpgDownsample.wdl" as single
import "PbCpgCoverageAnalysis.wdl" as analysis

workflow PbCpgDownsampleCohort {
    input {
        File sample_manifest
        String docker_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:32ea198d1e76289906a0d7a592863393db77e2646e4c8e75d651d930d96cc350"
        File? numt_mask
        String contig = "chrM"
        Float fraction_max_methylation = 1.0
        Array[Int]+ target_depths = [4, 6, 8, 10, 12, 15, 20, 30]
        Array[Int]+ seeds = [1]
        Int min_mapq = 1
        Int threads = 2
        Int memory_gib = 8
        Int disk_gib = 20
        String? billing_project
        String? coverage_analysis_image
        Int coverage_analysis_target_depth = 10
        Int coverage_analysis_boundary_exclude_bp = 500
        Int coverage_analysis_memory_gib = 8
    }

    parameter_meta {
        coverage_analysis_boundary_exclude_bp: "Number of bases to exclude from each side of the linear mitochondrial reference for the optional coverage analysis. Set to 0 to disable."
    }

    call ValidateCohortSampleManifest {
        input:
            sample_manifest = sample_manifest,
            docker_image = docker_image
    }

    scatter (row in ValidateCohortSampleManifest.samples) {
        String sample_id = row[0]
        File bam = row[1]
        File bai = row[2]
        String bam_identity = row[3]
        String bai_sha256 = row[4]
        String alignment_scope = row[5]
        Boolean sa_tags_preserved = row[6] == "true"

        call single.PbCpgDownsample as downsample {
            input:
                bam = bam,
                bai = bai,
                docker_image = docker_image,
                bam_identity = bam_identity,
                bai_sha256 = bai_sha256,
                alignment_scope = alignment_scope,
                sa_tags_preserved = sa_tags_preserved,
                sample_id = sample_id,
                numt_mask = numt_mask,
                contig = contig,
                fraction_max_methylation = fraction_max_methylation,
                target_depths = target_depths,
                seeds = seeds,
                min_mapq = min_mapq,
                threads = threads,
                memory_gib = memory_gib,
                disk_gib = disk_gib,
                billing_project = billing_project
        }
    }

    call MergeCpGCalls {
        input:
            call_tables = downsample.cpg_calls,
            docker_image = docker_image,
            disk_gib = disk_gib
    }

    if (defined(coverage_analysis_image)) {
        call analysis.AnalyzeCpGCoverage {
            input:
                cpg_calls = MergeCpGCalls.cpg_calls,
                sample_ids = sample_id,
                run_manifests = downsample.run_manifest,
                docker_image = select_first([coverage_analysis_image]),
                target_depth = coverage_analysis_target_depth,
                boundary_exclude_bp = coverage_analysis_boundary_exclude_bp,
                memory_gib = coverage_analysis_memory_gib
        }
    }

    output {
        Array[String] sample_ids = sample_id
        Array[File] run_manifests = downsample.run_manifest
        Array[File] filter_summaries = downsample.filter_summary
        Array[Array[File]] combined_beds = downsample.combined_beds
        Array[Array[File]] combined_indexes = downsample.combined_indexes
        File cpg_calls = MergeCpGCalls.cpg_calls
        File? analysis_coverage_calibration_pdf = AnalyzeCpGCoverage.coverage_calibration_pdf
        File? analysis_coverage_calibration_png = AnalyzeCpGCoverage.coverage_calibration_png
        File? analysis_methylation_circos_pdf = AnalyzeCpGCoverage.methylation_circos_pdf
        File? analysis_donor_score_histogram_pdf = AnalyzeCpGCoverage.donor_score_histogram_pdf
        File? analysis_retention_tradeoff_pdf = AnalyzeCpGCoverage.retention_tradeoff_pdf
        File? analysis_specificity_pdf = AnalyzeCpGCoverage.specificity_pdf
        File? analysis_achieved_depth_pdf = AnalyzeCpGCoverage.achieved_depth_pdf
        File? analysis_panel_a = AnalyzeCpGCoverage.panel_a
        File? analysis_panel_b = AnalyzeCpGCoverage.panel_b
        File? analysis_full_depth_sites = AnalyzeCpGCoverage.full_depth_sites
        File? analysis_full_depth_donor_means = AnalyzeCpGCoverage.full_depth_donor_means
        File? analysis_donor_score_histogram = AnalyzeCpGCoverage.donor_score_histogram
        File? analysis_pooled_specificity = AnalyzeCpGCoverage.pooled_specificity
        File? analysis_arm_coverage = AnalyzeCpGCoverage.arm_coverage
        File? analysis_arm_specificity = AnalyzeCpGCoverage.arm_specificity
        File? analysis_run_status = AnalyzeCpGCoverage.run_status
        File? analysis_settings = AnalyzeCpGCoverage.settings
    }
}

task ValidateCohortSampleManifest {
    input {
        File sample_manifest
        String docker_image
    }

    command <<<
        set -euo pipefail
        printf 'stage=validate_pb_cpg_cohort_manifest start_time=%s dimensions=manifest_rows:input outputs=validated_samples.tsv\n' \
            "$(date -u +%FT%TZ)"
        manifest_path='~{sub("~{sample_manifest}", "'", "'\"'\"'")}'
        python3 /opt/pb-cpg-downsample/pb_cpg_downsample.py --validate-manifest "$manifest_path"
        printf 'stage=validate_pb_cpg_cohort_manifest completion_time=%s dimensions=validated_samples.tsv outputs=sample_rows\n' \
            "$(date -u +%FT%TZ)"
    >>>

    output {
        Array[Array[String]] samples = read_tsv("validated_samples.tsv")
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk 10 SSD"
    }
}

task MergeCpGCalls {
    input {
        Array[File] call_tables
        String docker_image
        Int disk_gib
    }

    command <<<
        set -euo pipefail
        printf 'stage=merge_pb_cpg_calls start_time=%s dimensions=sample_tables:%s\n' \
            "$(date -u +%FT%TZ)" '~{length(call_tables)}'
        python3 /opt/pb-cpg-downsample/pb_cpg_downsample.py \
            --merge-call-tables '~{write_lines(call_tables)}'
        printf 'stage=merge_pb_cpg_calls completion_time=%s outputs=cpg_calls.tsv.gz\n' \
            "$(date -u +%FT%TZ)"
    >>>

    output {
        File cpg_calls = "cpg_calls.tsv.gz"
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk ~{disk_gib} SSD"
    }
}

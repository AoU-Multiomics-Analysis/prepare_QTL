version 1.0

workflow PbCpgCoverageAnalysis {
    input {
        File cpg_calls
        String docker_image
        Array[String] sample_ids = []
        Array[File] run_manifests = []
        Int target_depth = 10
        Float score_cutoff = 41.7
        Int max_coverage = 30
        Int min_donors = 20
        Int bootstrap = 4000
        Int bootstrap_seed = 2026
        Int contig_length = 16569
        Int boundary_exclude_bp = 500
        Int memory_gib = 8
        Int disk_gib = 20
    }

    parameter_meta {
        boundary_exclude_bp: "Number of bases to exclude from each side of the linear mitochondrial reference. Set to 0 to disable."
    }

    call AnalyzeCpGCoverage {
        input:
            cpg_calls = cpg_calls,
            docker_image = docker_image,
            sample_ids = sample_ids,
            run_manifests = run_manifests,
            target_depth = target_depth,
            score_cutoff = score_cutoff,
            max_coverage = max_coverage,
            min_donors = min_donors,
            bootstrap = bootstrap,
            bootstrap_seed = bootstrap_seed,
            contig_length = contig_length,
            boundary_exclude_bp = boundary_exclude_bp,
            memory_gib = memory_gib,
            disk_gib = disk_gib
    }

    output {
        File coverage_calibration_pdf = AnalyzeCpGCoverage.coverage_calibration_pdf
        File coverage_calibration_png = AnalyzeCpGCoverage.coverage_calibration_png
        File methylation_circos_pdf = AnalyzeCpGCoverage.methylation_circos_pdf
        File donor_score_histogram_pdf = AnalyzeCpGCoverage.donor_score_histogram_pdf
        File retention_tradeoff_pdf = AnalyzeCpGCoverage.retention_tradeoff_pdf
        File specificity_pdf = AnalyzeCpGCoverage.specificity_pdf
        File achieved_depth_pdf = AnalyzeCpGCoverage.achieved_depth_pdf
        File panel_a = AnalyzeCpGCoverage.panel_a
        File panel_b = AnalyzeCpGCoverage.panel_b
        File full_depth_sites = AnalyzeCpGCoverage.full_depth_sites
        File full_depth_donor_means = AnalyzeCpGCoverage.full_depth_donor_means
        File donor_score_histogram = AnalyzeCpGCoverage.donor_score_histogram
        File pooled_specificity = AnalyzeCpGCoverage.pooled_specificity
        File arm_coverage = AnalyzeCpGCoverage.arm_coverage
        File arm_specificity = AnalyzeCpGCoverage.arm_specificity
        File run_status = AnalyzeCpGCoverage.run_status
        File settings = AnalyzeCpGCoverage.settings
    }
}

task AnalyzeCpGCoverage {
    input {
        File cpg_calls
        String docker_image
        Array[String] sample_ids = []
        Array[File] run_manifests = []
        Int target_depth = 10
        Float score_cutoff = 41.7
        Int max_coverage = 30
        Int min_donors = 20
        Int bootstrap = 4000
        Int bootstrap_seed = 2026
        Int contig_length = 16569
        Int boundary_exclude_bp = 500
        Int memory_gib = 8
        Int disk_gib = 20
    }

    parameter_meta {
        cpg_calls: "Merged mitochondrial CpG TSV or gzip-compressed TSV on the full-depth donor panels."
        sample_ids: "Sample IDs in the same order as run_manifests. Leave both arrays empty for a merged-table-only analysis."
        run_manifests: "Optional per-sample run manifests from PbCpgDownsampleCohort, in sample_ids order."
        docker_image: "Immutable digest for the published mitochondrial CpG coverage analysis image."
    }

    command <<<
        set -euo pipefail
        printf 'stage=analyze_pb_cpg_coverage start_time=%s dimensions=run_manifests:%s,target_depth:%s outputs=analysis\n' \
            "$(date -u +%FT%TZ)" '~{length(run_manifests)}' '~{target_depth}'

        require_local() {
            if [[ "$1" == gs://* || ! -f "$1" || ! -r "$1" ]]; then
                printf 'ERROR localization: expected a readable local %s\n' "$2" >&2
                exit 1
            fi
        }

        if (( ~{length(sample_ids)} != ~{length(run_manifests)} )); then
            printf 'ERROR sample_ids and run_manifests must have the same length\n' >&2
            exit 1
        fi
        calls='~{sub("~{cpg_calls}", "'", "'\"'\"'")}'
        require_local "$calls" "merged CpG call table"
        metadata_args=()
        if (( ~{length(run_manifests)} > 0 )); then
            ids_list='~{write_lines(sample_ids)}'
            manifest_list='~{write_lines(run_manifests)}'
            require_local "$ids_list" "sample ID list"
            require_local "$manifest_list" "run manifest list"
            while IFS= read -r manifest || [[ -n "$manifest" ]]; do
                require_local "$manifest" "sample run manifest"
            done < "$manifest_list"
            metadata_args=(--sample-ids-file "$ids_list" --run-manifests-file "$manifest_list")
        fi

        python3 /opt/mitochondrial-cpg-coverage/analyze_cohort.py \
            --calls "$calls" --output-dir analysis --target-depth '~{target_depth}' \
            --score-cutoff '~{score_cutoff}' --max-coverage '~{max_coverage}' \
            --min-donors '~{min_donors}' --bootstrap '~{bootstrap}' \
            --bootstrap-seed '~{bootstrap_seed}' --contig-length '~{contig_length}' \
            --boundary-exclude-bp '~{boundary_exclude_bp}' \
            "${metadata_args[@]}"
        Rscript --vanilla /opt/mitochondrial-cpg-coverage/scripts/plot_cohort.R analysis

        printf 'stage=analyze_pb_cpg_coverage completion_time=%s outputs=analysis/coverage_calibration.pdf,analysis/coverage_calibration.png,individual_pdfs,summary_tables\n' \
            "$(date -u +%FT%TZ)"
    >>>

    output {
        File coverage_calibration_pdf = "analysis/coverage_calibration.pdf"
        File coverage_calibration_png = "analysis/coverage_calibration.png"
        File methylation_circos_pdf = "analysis/methylation_circos.pdf"
        File donor_score_histogram_pdf = "analysis/donor_score_histogram.pdf"
        File retention_tradeoff_pdf = "analysis/retention_tradeoff.pdf"
        File specificity_pdf = "analysis/specificity.pdf"
        File achieved_depth_pdf = "analysis/achieved_depth.pdf"
        File panel_a = "analysis/panel_a.tsv"
        File panel_b = "analysis/panel_b.tsv"
        File full_depth_sites = "analysis/full_depth_sites.tsv"
        File full_depth_donor_means = "analysis/full_depth_donor_means.tsv"
        File donor_score_histogram = "analysis/donor_score_histogram.tsv"
        File pooled_specificity = "analysis/pooled_specificity.tsv"
        File arm_coverage = "analysis/arm_coverage.tsv"
        File arm_specificity = "analysis/arm_specificity.tsv"
        File run_status = "analysis/run_status.tsv"
        File settings = "analysis/settings.tsv"
    }

    runtime {
        docker: docker_image
        cpu: 2
        memory: "~{memory_gib} GiB"
        disks: "local-disk ~{disk_gib} SSD"
    }
}

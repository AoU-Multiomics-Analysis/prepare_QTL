version 1.0

workflow CpgStatistics {
    input {
        File manifest
        String docker_image
        Array[String]+ chromosomes = [
            "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8",
            "chr9", "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16",
            "chr17", "chr18", "chr19", "chr20", "chr21", "chr22", "chrX", "chrY", "chrM"
        ]
        Array[Int]+ read_cutoffs = [4, 6, 8, 10, 12, 15, 20, 30]
        Int methylation_min_reads = 4
        Int workers = 8
        Int mem_gib = 8
        Int? disk_gib
        String? billing_project
    }

    parameter_meta {
        manifest: "MethBat segmentation manifest with donor identifier and indexed combined BED prefix"
        docker_image: "Published CpG statistics image digest"
        chromosomes: "Unique contig names in the indexed BEDs"
        read_cutoffs: "Increasing positive read thresholds for the donor support counts"
        methylation_min_reads: "Minimum observed reads for a donor's methylation score to enter the statistics"
        workers: "Maximum concurrent Tabix queries per chromosome"
        disk_gib: "Overrides the per-chromosome estimate for staged slices and the bounded merge"
        billing_project: "Billing project for Requester Pays on the indexed GCS reads"
    }

    # GRCh38 reference CpG counts from MethBat_jointseg_bychromosome.wdl.
    # Size scratch for staged combined calls and temporary compressed merge runs.
    Array[String] sized_contigs = [
        "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8",
        "chr9", "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16",
        "chr17", "chr18", "chr19", "chr20", "chr21", "chr22", "chrX", "chrY", "chrM"
    ]
    Array[Int] reference_cpg_counts = [
        2375159, 2192670, 1673293, 1503429, 1523709, 1511189, 1622825, 1338200,
        1255728, 1388978, 1333114, 1315968, 842469, 862428, 906026, 1150891,
        1248328, 756014, 1056665, 773477, 428846, 600892, 1322709, 169449, 435
    ]

    call ValidateCpgStatisticsManifest {
        input:
            manifest = manifest,
            chromosomes = chromosomes,
            read_cutoffs = read_cutoffs,
            methylation_min_reads = methylation_min_reads,
            docker_image = docker_image
    }

    scatter (chromosome in chromosomes) {
        scatter (i in range(length(sized_contigs))) {
            if (sized_contigs[i] == chromosome) {
                Int matching_count = reference_cpg_counts[i]
            }
        }
        Int reference_cpgs = flatten([select_all(matching_count), [2375159]])[0]
        Int estimated_disk_gib = 30 + ceil(30.0 * ValidateCpgStatisticsManifest.donor_count * reference_cpgs / 1073741824.0)
        call SummarizeCpgChromosome {
            input:
                manifest = manifest,
                chromosome = chromosome,
                read_cutoffs = read_cutoffs,
                methylation_min_reads = methylation_min_reads,
                workers = workers,
                mem_gib = mem_gib,
                disk_gib = select_first([disk_gib, estimated_disk_gib]),
                billing_project = billing_project,
                docker_image = docker_image
        }
    }

    output {
        Array[File] chromosome_statistics = SummarizeCpgChromosome.statistics
        Array[File] chromosome_metadata = SummarizeCpgChromosome.statistics_metadata
        Array[File] chromosome_logs = SummarizeCpgChromosome.task_log
        Int donor_count = ValidateCpgStatisticsManifest.donor_count
        File manifest_log = ValidateCpgStatisticsManifest.task_log
    }
}

task ValidateCpgStatisticsManifest {
    input {
        File manifest
        Array[String]+ chromosomes
        Array[Int]+ read_cutoffs
        Int methylation_min_reads
        String docker_image
    }

    command <<<
        set -euo pipefail
        printf 'stage=validate_cpg_statistics start_time=%s dimensions=chromosomes:%s outputs=donor_count.txt\n' \
            "$(date -u +%FT%TZ)" '~{length(chromosomes)}'
        manifest_argument='~{write_lines([manifest])}'
        chromosomes_path='~{write_lines(chromosomes)}'
        if [[ "$manifest_argument" == gs://* || ! -r "$manifest_argument" ]]; then
            printf 'File localization error: cannot read the manifest argument\n' >&2
            exit 1
        fi
        if [[ $(wc -l < "$manifest_argument") -ne 1 ]]; then
            printf 'The manifest path must occupy one line\n' >&2
            exit 1
        fi
        IFS= read -r manifest_path < "$manifest_argument"
        if [[ "$chromosomes_path" == gs://* || ! -r "$chromosomes_path" ]]; then
            printf 'File localization error: cannot read the chromosome list\n' >&2
            exit 1
        fi
        if [[ $(wc -l < "$chromosomes_path") -ne ~{length(chromosomes)} ]]; then
            printf 'Each chromosome name must occupy one line\n' >&2
            exit 1
        fi

        python3 /opt/cpg-statistics/stage.py validate \
            --manifest "$manifest_path" \
            --chromosomes-file "$chromosomes_path" \
            --read-cutoffs '~{sep="," read_cutoffs}' \
            --methylation-min-reads ~{methylation_min_reads}

        printf 'stage=validate_cpg_statistics completion_time=%s dimensions=donors:%s outputs=donor_count.txt\n' \
            "$(date -u +%FT%TZ)" "$(cat donor_count.txt)"
    >>>

    output {
        Int donor_count = read_int("donor_count.txt")
        File task_log = stdout()
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk 10 SSD"
    }
}

task SummarizeCpgChromosome {
    input {
        File manifest
        String chromosome
        Array[Int]+ read_cutoffs
        Int methylation_min_reads
        Int workers
        Int mem_gib
        Int disk_gib
        String? billing_project
        String docker_image
    }

    command <<<
        set -euo pipefail
        read_task_value() {
            local path="$1" value
            if [[ "$path" == gs://* || ! -r "$path" ]]; then
                printf 'File localization error: cannot read a task argument\n' >&2
                return 1
            fi
            if ! { IFS= read -r value && ! IFS= read -r; } < "$path"; then
                printf 'Expected one line in the task argument file\n' >&2
                return 1
            fi
            printf '%s' "$value"
        }

        manifest_path="$(read_task_value '~{write_lines([manifest])}')"
        chromosome_value="$(read_task_value '~{write_lines([chromosome])}')"
        billing="$(read_task_value '~{write_lines([select_first([billing_project, ""])])}')"
        printf 'stage=cpg_statistics start_time=%s dimensions=chromosome:%s,workers:%s outputs=statistics,metadata\n' \
            "$(date -u +%FT%TZ)" "$chromosome_value" '~{workers}'
        set --
        if [[ -n "$billing" ]]; then
            set -- --billing-project "$billing"
        fi

        python3 /opt/cpg-statistics/stage.py summarize \
            --manifest "$manifest_path" \
            --chromosome "$chromosome_value" \
            --read-cutoffs '~{sep="," read_cutoffs}' \
            --methylation-min-reads ~{methylation_min_reads} \
            --workers ~{workers} \
            --output-dir output \
            "$@"

        printf 'stage=cpg_statistics completion_time=%s dimensions=chromosome:%s outputs=statistics,metadata\n' \
            "$(date -u +%FT%TZ)" "$chromosome_value"
    >>>

    output {
        File statistics = "output/~{chromosome}.cpg_stats.jsonl.gz"
        File statistics_metadata = "output/~{chromosome}.cpg_stats_metadata.json"
        File task_log = stdout()
    }

    runtime {
        docker: docker_image
        cpu: workers
        memory: "~{mem_gib} GiB"
        disks: "local-disk ~{disk_gib} SSD"
    }
}

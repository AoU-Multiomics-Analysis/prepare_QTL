version 1.0

workflow PbCpgDownsample {
    input {
        File bam
        File bai
        String docker_image
        String contig = "chrM"
        Float fraction_max_methylation = 1.0
        Array[Int]+ target_depths = [4, 6, 8, 10, 12, 15, 20, 30]
        Array[Int]+ seeds = [1]
        Int min_mapq = 1
        Int threads = 2
        Int memory_gib = 8
        Int disk_gib = 20
        String? billing_project
    }

    call DownsampleAndPileup {
        input:
            bam = bam,
            bai = bai,
            docker_image = docker_image,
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

    output {
        File run_manifest = DownsampleAndPileup.run_manifest
        File filter_summary = DownsampleAndPileup.filter_summary
        Array[File] combined_beds = DownsampleAndPileup.combined_beds
        Array[File] combined_indexes = DownsampleAndPileup.combined_indexes
        Array[File] combined_bigwigs = DownsampleAndPileup.combined_bigwigs
    }
}

task DownsampleAndPileup {
    input {
        File bam
        File bai
        String docker_image
        String contig
        Float fraction_max_methylation
        Array[Int]+ target_depths
        Array[Int]+ seeds
        Int min_mapq
        Int threads
        Int memory_gib
        Int disk_gib
        String? billing_project
    }

    parameter_meta {
        bam: {description: "Coordinate-sorted HiFi BAM with C+m MM and ML tags", localization_optional: true}
        bai: "Index for the input BAM"
        contig: "Exact sequence name in the BAM header"
        fraction_max_methylation: "Maximum methylated fraction for Himito Filter, from 0 to 1. At 1, the methylation rule removes no reads."
        target_depths: "Target mean aligned depths across the selected contig"
        seeds: "Reproducible whole-read subsampling seeds"
        docker_image: "Immutable digest from the pb-CpG downsampling image build"
        billing_project: "Google Cloud project to charge for Requester Pays access, if required"
    }

    command <<<
        set -euo pipefail
        printf 'stage=pb_cpg_downsample start_time=%s dimensions=targets:%s,seeds:%s\n' \
            "$(date -u +%FT%TZ)" '~{length(target_depths)}' '~{length(seeds)}'

        bam_path='~{sub("~{bam}", "'", "'\"'\"'")}'
        bai_path='~{sub("~{bai}", "'", "'\"'\"'")}'
        contig='~{sub(contig, "'", "'\"'\"'")}'
        billing='~{sub(select_first([billing_project, ""]), "'", "'\"'\"'")}'
        extra_args=()
        if [[ -n "$billing" ]]; then
            extra_args+=(--billing-project "$billing")
        fi

        python3 /opt/pb-cpg-downsample/pb_cpg_downsample.py \
            --bam "$bam_path" --bai "$bai_path" --contig "$contig" \
            --fraction-max-methylation '~{fraction_max_methylation}' \
            --target-depth ~{sep=" --target-depth " target_depths} \
            --seed ~{sep=" --seed " seeds} --threads '~{threads}' --min-mapq '~{min_mapq}' \
            "${extra_args[@]}"

        printf 'stage=pb_cpg_downsample completion_time=%s outputs=output/filter_summary.tsv,output/run_manifest.tsv,combined_tracks\n' \
            "$(date -u +%FT%TZ)"
    >>>

    output {
        File run_manifest = "output/run_manifest.tsv"
        File filter_summary = "output/filter_summary.tsv"
        Array[File] combined_beds = glob("output/*.combined.bed.gz")
        Array[File] combined_indexes = glob("output/*.combined.bed.gz.tbi")
        Array[File] combined_bigwigs = glob("output/*.combined.bw")
    }

    runtime {
        docker: docker_image
        cpu: threads
        memory: "~{memory_gib} GiB"
        disks: "local-disk ~{disk_gib} SSD"
    }
}

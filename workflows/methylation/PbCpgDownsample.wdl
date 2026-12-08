version 1.0

workflow PbCpgDownsample {
    input {
        File bam
        File bai
        String docker_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:32ea198d1e76289906a0d7a592863393db77e2646e4c8e75d651d930d96cc350"
        String bam_identity
        String bai_sha256
        String alignment_scope
        Boolean sa_tags_preserved
        String sample_id = "sample"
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
    }

    call DownsampleAndPileup {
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

    output {
        File run_manifest = DownsampleAndPileup.run_manifest
        File filter_summary = DownsampleAndPileup.filter_summary
        File cpg_calls = DownsampleAndPileup.cpg_calls
        Array[File] combined_beds = DownsampleAndPileup.combined_beds
        Array[File] combined_indexes = DownsampleAndPileup.combined_indexes
    }
}

task DownsampleAndPileup {
    input {
        File bam
        File bai
        String docker_image
        String bam_identity
        String bai_sha256
        String alignment_scope
        Boolean sa_tags_preserved
        String sample_id
        File? numt_mask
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
        bam_identity: "Trusted source identity: generation:<digits> for GCS BAMs or sha256:<64 lowercase hex> for local BAMs"
        bai_sha256: "SHA-256 of the supplied BAI bytes"
        alignment_scope: "Must be whole-genome so Himito can use nuclear supplementary alignments"
        sa_tags_preserved: "Must be true when the source BAM's original SA tags were preserved, including when no nuclear SA tag entries are present"
        sample_id: "Sample identifier in the merged CpG call table"
        numt_mask: "Optional BED of NUMT intervals in the mitochondrial reference coordinates, applied to the merged CpG call table"
        contig: "Exact sequence name in the BAM header"
        fraction_max_methylation: "Maximum methylated fraction for Himito Filter, from 0 to 1. At 1, the methylation rule removes no reads."
        target_depths: "Approximate target median CpG coverage values; the read fraction is target divided by median cov in the full eligible BED"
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
        bam_identity='~{sub(bam_identity, "'", "'\"'\"'")}'
        bai_sha256='~{sub(bai_sha256, "'", "'\"'\"'")}'
        alignment_scope='~{sub(alignment_scope, "'", "'\"'\"'")}'
        sample_id='~{sub(sample_id, "'", "'\"'\"'")}'
        mask_path='~{if defined(numt_mask) then sub("~{select_first([numt_mask])}", "'", "'\"'\"'") else ""}'
        contig='~{sub(contig, "'", "'\"'\"'")}'
        billing='~{sub(select_first([billing_project, ""]), "'", "'\"'\"'")}'
        extra_args=()
        if [[ -n "$billing" ]]; then
            extra_args+=(--billing-project "$billing")
        fi
        if [[ -n "$mask_path" ]]; then
            extra_args+=(--numt-mask "$mask_path")
        fi

        python3 /opt/pb-cpg-downsample/pb_cpg_downsample.py \
            --bam "$bam_path" --bai "$bai_path" --contig "$contig" \
            --bam-identity "$bam_identity" --bai-sha256 "$bai_sha256" \
            --alignment-scope "$alignment_scope" --sample-id "$sample_id" \
            --sa-tags-preserved '~{if sa_tags_preserved then "true" else "false"}' \
            --fraction-max-methylation '~{fraction_max_methylation}' \
            --target-depth ~{sep=" --target-depth " target_depths} \
            --seed ~{sep=" --seed " seeds} --threads '~{threads}' --min-mapq '~{min_mapq}' \
            "${extra_args[@]}"

        printf 'stage=pb_cpg_downsample completion_time=%s outputs=output/filter_summary.tsv,output/run_manifest.tsv,output/cpg_calls.tsv.gz,combined_beds,combined_indexes\n' \
            "$(date -u +%FT%TZ)"
    >>>

    output {
        File run_manifest = "output/run_manifest.tsv"
        File filter_summary = "output/filter_summary.tsv"
        File cpg_calls = "output/cpg_calls.tsv.gz"
        Array[File] combined_beds = glob("output/*.combined.bed.gz")
        Array[File] combined_indexes = glob("output/*.combined.bed.gz.tbi")
    }

    runtime {
        docker: docker_image
        cpu: threads
        memory: "~{memory_gib} GiB"
        disks: "local-disk ~{disk_gib} SSD"
    }
}

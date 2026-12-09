version 1.0

import "MethBat_profile_segments.wdl" as profile

workflow MethBat_profile_chromosome {
    meta {
        description: "Profile fitted MethBat segments on one chromosome with equal CpG weights and calculate donor moments for cohort filtering."
    }

    input {
        File manifest_file
        File combined_methyl_bedgraph
        File segmentation_cpg_mask
        String chromosome
        String prefix
        String? unversioned_bedgraph_score_units
        Int samples_per_batch = 250
        Int min_shared_cpg_coverage_percent = 80
        Int min_combined_depth = 4
        Int min_haplotype_depth = 4
        Int min_profile_cpgs = 1

        String? gcs_billing_project
        Boolean allow_full_file_fallback = false
        Int profile_threads = 4
        Int profile_mem_gb = 16
        Int profile_disk_gb = 50
        Int gather_disk_gb = 150
        Int preemptible_tries = 3
        String docker_image = "us.gcr.io/broad-dsp-lrma/hangsuunc/methylationanalysis:v2"
        String weighted_profile_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b5fc28fb07b1c007505a30194f160f2bedfee4f63966b554de1e296a1844e51f"
    }

    parameter_meta {
        manifest_file: "Sample manifest used for joint segmentation. Use identical file contents for all chromosomes in the cohort."
        combined_methyl_bedgraph: "Fitted combined methylation bedGraph from joint segmentation. Supply the chromosome file or a merged file. Gzip files are accepted. Scores must be fractions from 0 to 1."
        segmentation_cpg_mask: "Final segmentation CpG mask for the selected chromosome."
        chromosome: "Chromosome name as it appears in the bedGraph and CpG mask."
        prefix: "Output prefix for this chromosome. Include the chromosome name to distinguish outputs in Terra."
        unversioned_bedgraph_score_units: "Set to fraction for an older bedGraph with scores from zero to one and no score-unit or MethBat version metadata."
        gcs_billing_project: "Billing project for indexed reads from Requester Pays buckets."
        weighted_profile_image: "Runtime with methbat_weighted_profile version 3 or later."
    }

    call profile.PrepareProfileInputs {
        input:
            manifest_file = manifest_file,
            combined_methyl_bedgraph = combined_methyl_bedgraph,
            unversioned_bedgraph_score_units = unversioned_bedgraph_score_units,
            chromosomes = [chromosome],
            samples_per_batch = samples_per_batch,
            segmentation_cpg_masks = [segmentation_cpg_mask],
            min_shared_cpg_coverage_percent = min_shared_cpg_coverage_percent,
            min_combined_depth = min_combined_depth,
            use_weighted_profile = true,
            filter_variable_regions = false,
            docker_image = docker_image
    }

    File regions = PrepareProfileInputs.region_files[0]
    File shared_mask = PrepareProfileInputs.shared_mask_files[0]
    File shared_counts = PrepareProfileInputs.shared_count_files[0]
    String selected_chromosome = PrepareProfileInputs.selected_chromosomes[0]

    scatter (sample_batch in PrepareProfileInputs.sample_batches) {
        call profile.ProfileSegmentBatch {
            input:
                regions = regions,
                sample_batch = sample_batch,
                shared_cpg_mask = shared_mask,
                shared_cpg_counts = shared_counts,
                min_shared_cpg_coverage_percent = min_shared_cpg_coverage_percent,
                gcs_billing_project = gcs_billing_project,
                allow_full_file_fallback = allow_full_file_fallback,
                threads = profile_threads,
                mem_gb = profile_mem_gb,
                disk_gb = profile_disk_gb,
                preemptible_tries = preemptible_tries,
                docker_image = weighted_profile_image,
                use_weighted_profile = true,
                min_combined_depth = min_combined_depth,
                min_haplotype_depth = min_haplotype_depth,
                min_profile_cpgs = min_profile_cpgs
        }
    }

    call profile.GatherSegmentProfiles {
        input:
            regions = regions,
            sample_batches = PrepareProfileInputs.sample_batches,
            profiles = ProfileSegmentBatch.profile_table,
            shared_cpg_counts = shared_counts,
            prefix = prefix,
            disk_gb = gather_disk_gb,
            preemptible_tries = preemptible_tries,
            docker_image = docker_image,
            use_weighted_profile = true,
            filter_variable_regions = true
    }

    call WriteProfileMetadata {
        input:
            manifest_file = manifest_file,
            chromosome = selected_chromosome,
            donor_count = PrepareProfileInputs.donor_count,
            min_combined_depth = min_combined_depth,
            min_haplotype_depth = min_haplotype_depth,
            min_profile_cpgs = min_profile_cpgs,
            min_shared_cpg_coverage_percent = min_shared_cpg_coverage_percent,
            weighted_profile_image = weighted_profile_image,
            docker_image = docker_image
    }

    output {
        String profiled_chromosome = selected_chromosome
        Int donor_count = PrepareProfileInputs.donor_count
        File fitted_regions = regions
        Array[File] profile_tables = ProfileSegmentBatch.profile_table
        File profile_bed = GatherSegmentProfiles.profile_bed
        File asm_profile_bed = GatherSegmentProfiles.asm_profile_bed
        File region_summary = GatherSegmentProfiles.region_summary
        File variability_moments = select_first([GatherSegmentProfiles.variability_moments])
        File profile_metadata = WriteProfileMetadata.profile_metadata
    }
}

task WriteProfileMetadata {
    input {
        File manifest_file
        String chromosome
        Int donor_count
        Int min_combined_depth
        Int min_haplotype_depth
        Int min_profile_cpgs
        Int min_shared_cpg_coverage_percent
        String weighted_profile_image
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=write_profile_metadata
        printf 'stage=%s start_time=%s dimensions=donors:%s outputs=profile_metadata.tsv\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{donor_count}"
        python3 - \
            --manifest-list '~{write_lines([manifest_file])}' \
            --chromosome-list '~{write_lines([chromosome])}' \
            --image-list '~{write_lines([weighted_profile_image])}' \
            --donor-count "~{donor_count}" \
            --min-combined-depth "~{min_combined_depth}" \
            --min-haplotype-depth "~{min_haplotype_depth}" \
            --min-profile-cpgs "~{min_profile_cpgs}" \
            --min-shared-cpg-coverage-percent "~{min_shared_cpg_coverage_percent}" <<'PYTHON_METADATA'
import argparse
import csv
import hashlib
from pathlib import Path


def read_value(path):
    if path.startswith("gs://"):
        raise ValueError(f"localization error: cannot read {path}")
    values = Path(path).read_text(encoding="utf-8").splitlines()
    if len(values) != 1 or not values[0] or "\t" in values[0]:
        raise ValueError(f"{path}: expected one nonempty value without tabs")
    return values[0]


parser = argparse.ArgumentParser()
parser.add_argument("--manifest-list", required=True)
parser.add_argument("--chromosome-list", required=True)
parser.add_argument("--image-list", required=True)
parser.add_argument("--donor-count", required=True, type=int)
parser.add_argument("--min-combined-depth", required=True, type=int)
parser.add_argument("--min-haplotype-depth", required=True, type=int)
parser.add_argument("--min-profile-cpgs", required=True, type=int)
parser.add_argument("--min-shared-cpg-coverage-percent", required=True, type=int)
args = parser.parse_args()

try:
    manifest = read_value(args.manifest_list)
    if manifest.startswith("gs://") or not Path(manifest).is_file():
        raise ValueError(f"localization error: cannot read donor manifest {manifest}")
    digest = hashlib.sha256()
    with Path(manifest).open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    header = (
        "chromosome", "manifest_sha256", "donor_count", "min_combined_depth",
        "min_haplotype_depth", "min_profile_cpgs", "min_shared_cpg_coverage_percent",
        "weighted_profile_image",
    )
    row = (
        read_value(args.chromosome_list), digest.hexdigest(), args.donor_count,
        args.min_combined_depth, args.min_haplotype_depth, args.min_profile_cpgs,
        args.min_shared_cpg_coverage_percent, read_value(args.image_list),
    )
    with Path("profile_metadata.tsv").open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerow(row)
except (OSError, ValueError) as error:
    parser.exit(1, f"ERROR {error}\n")
PYTHON_METADATA
        printf 'stage=%s completion_time=%s dimensions=donors:%s outputs=profile_metadata.tsv\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{donor_count}"
    >>>

    output {
        File profile_metadata = "profile_metadata.tsv"
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk 10 SSD"
    }
}

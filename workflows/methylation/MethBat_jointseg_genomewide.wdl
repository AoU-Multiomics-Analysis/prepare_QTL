version 1.0

import "MethBat_jointseg_bychromosome.wdl" as segmentation alias RuntimeAttr as SegmentationRuntimeAttr
import "MethBat_jointseg_merge_files.wdl" as aggregation alias RuntimeAttr as MergeRuntimeAttr

workflow MethBat_jointseg_genomewide {
    meta {
        description: "Run MethBat joint segmentation and profiling for each selected chromosome, then merge the region results."
    }

    input {
        File manifest_file
        String prefix
        # List each chromosome once. Use the names in the input BED files.
        Array[String]+ chromosomes = [
            "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8",
            "chr9", "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16",
            "chr17", "chr18", "chr19", "chr20", "chr21", "chr22", "chrX", "chrY", "chrM"
        ]

        # Resource settings apply to each segmentation task.
        Int threads = 16
        Int? mem_gb
        Int? disk_gb
        # Optional Google Compute Engine VM type for each selected chromosome.
        String? predefined_machine_type
        # Set to 0 to detect available CPUs. If unset, named VMs use detection
        # and custom VMs use 32 workers.
        Int? download_parallelism
        Int preemptible_tries = 3
        SegmentationRuntimeAttr? segmentation_runtime_attr_override
        MergeRuntimeAttr? merge_runtime_attr_override

        Boolean allow_full_file_fallback = false
        String? gcs_billing_project
        Int min_cpgs = 20
        Int? min_cohort_median_depth
        Boolean emit_shared_cpg_mask = false
        Boolean emit_segmentation_presence_mask = emit_shared_cpg_mask
        Int shared_cpg_min_depth = 4
        Int shared_cpg_min_donor_percent = 95
        Float target_confidence = 0.99
        Boolean condense_bed_labels = false
        Boolean enable_nodata_segments = false
        # Add tabix indexes to the compressed genome-wide BED and bedGraph files.
        Boolean bgzip_and_index = false
        Boolean profile_samples = true
        Int profile_parallelism = 4
        # Restrict ASM bedGraph and sample ASM BED outputs to autosomes.
        Boolean autosomal_asm_only = false
    }

    parameter_meta {
        emit_shared_cpg_mask: "Write one shared CpG BED per chromosome for the separate profile workflow. Requires a Prepare QTL MethBat image with shared mask support. When a median-depth cutoff is set, the shared masks also meet that cutoff."
        emit_segmentation_presence_mask: "Write a BED per chromosome of combined CpGs that pass the MethBat v0.17 sample presence filter. Defaults to the value of emit_shared_cpg_mask. Requires an updated Prepare QTL MethBat image."
        shared_cpg_min_depth: "Minimum reads at a CpG for a donor to count toward the shared masks. Use the same depth for the profile workflow."
        shared_cpg_min_donor_percent: "Minimum percentage of all donors that must meet the read cutoff at a CpG to include it in the shared masks."
    }

    scatter (chromosome in chromosomes) {
        call segmentation.MethBat_jointseg as segment_chromosome {
            input:
                manifest_file = manifest_file,
                prefix = prefix + "." + chromosome,
                chromo = chromosome,
                threads = threads,
                mem_gb = mem_gb,
                disk_gb = disk_gb,
                predefined_machine_type = predefined_machine_type,
                download_parallelism = download_parallelism,
                preemptible_tries = preemptible_tries,
                allow_full_file_fallback = allow_full_file_fallback,
                gcs_billing_project = gcs_billing_project,
                min_cpgs = min_cpgs,
                min_cohort_median_depth = min_cohort_median_depth,
                emit_shared_cpg_mask = emit_shared_cpg_mask,
                emit_segmentation_presence_mask = emit_segmentation_presence_mask,
                shared_cpg_min_depth = shared_cpg_min_depth,
                shared_cpg_min_donor_percent = shared_cpg_min_donor_percent,
                target_confidence = target_confidence,
                condense_bed_labels = condense_bed_labels,
                enable_nodata_segments = enable_nodata_segments,
                profile_samples = profile_samples,
                profile_parallelism = profile_parallelism,
                runtime_attr_override = segmentation_runtime_attr_override
        }

        if (defined(segment_chromosome.profile_bed)) {
            String profile_chromosome = chromosome
        }
        Boolean is_autosome = sub(chromosome, "^(chr)?([1-9]|1[0-9]|2[0-2])$", "") != chromosome
        if (!autosomal_asm_only || is_autosome) {
            File selected_asm_bedgraph = segment_chromosome.asm_bedgraph
            String asm_chromosome = chromosome
            File? selected_asm_profile_bed = segment_chromosome.asm_profile_bed
            if (defined(selected_asm_profile_bed)) {
                String asm_profile_chromosome = chromosome
            }
        }
    }

    call aggregation.MethBat_jointseg_merge_files as merge_chromosomes {
        input:
            meth_regions_beds = segment_chromosome.meth_regions_bed,
            combined_methyl_bedgraphs = segment_chromosome.combined_methyl_bedgraph,
            asm_bedgraphs = select_all(selected_asm_bedgraph),
            profile_beds = select_all(segment_chromosome.profile_bed),
            asm_profile_beds = select_all(selected_asm_profile_bed),
            chromosome_labels = object {
                meth_regions: chromosomes,
                combined_methyl: chromosomes,
                asm: select_all(asm_chromosome),
                profile_beds: select_all(profile_chromosome),
                asm_profile_beds: select_all(asm_profile_chromosome)
            },
            prefix = prefix,
            bgzip_and_index = bgzip_and_index,
            unversioned_bedgraph_score_units = "fraction",
            runtime_attr_override = merge_runtime_attr_override
    }

    if (profile_samples) {
        call WriteProfileMetadata {
            input:
                summaries = select_all(segment_chromosome.region_summary),
                manifest_file = manifest_file,
                chromosomes = chromosomes,
                profile_uris = select_all(segment_chromosome.profile_table),
                prefix = prefix,
                runtime_attr_override = merge_runtime_attr_override
        }
    }

    output {
        File meth_regions_profile_tsv = merge_chromosomes.meth_regions_profile_tsv

        File meth_regions_bed_gz = merge_chromosomes.meth_regions_bed_gz
        File? meth_regions_bed_tbi = merge_chromosomes.meth_regions_bed_tbi
        File combined_methyl_bedgraph_gz = select_first([merge_chromosomes.combined_methyl_bedgraph_gz])
        File? combined_methyl_bedgraph_tbi = merge_chromosomes.combined_methyl_bedgraph_tbi
        File? asm_bedgraph_gz = merge_chromosomes.asm_bedgraph_gz
        File? asm_bedgraph_tbi = merge_chromosomes.asm_bedgraph_tbi
        File? profile_bed_gz = merge_chromosomes.profile_bed_gz
        File? profile_bed_tbi = merge_chromosomes.profile_bed_tbi
        File? asm_profile_bed_gz = merge_chromosomes.asm_profile_bed_gz
        File? asm_profile_bed_tbi = merge_chromosomes.asm_profile_bed_tbi

        Array[File] jointseg_logs = segment_chromosome.jointseg_log
        Array[File] cohort_cpg_masks = select_all(segment_chromosome.cohort_cpg_mask)
        Array[File] shared_cpg_masks = select_all(segment_chromosome.shared_cpg_mask)
        Array[File] segmentation_presence_cpg_masks = select_all(segment_chromosome.segmentation_presence_cpg_mask)
        Array[File] chromosome_profile_beds = select_all(segment_chromosome.profile_bed)
        Array[File] chromosome_asm_profile_beds = select_all(selected_asm_profile_bed)
        Array[File] chromosome_profile_tables = select_all(segment_chromosome.profile_table)
        File? region_summary = WriteProfileMetadata.region_summary
        File? profile_catalog = WriteProfileMetadata.profile_catalog
    }
}

task WriteProfileMetadata {
    input {
        Array[File] summaries
        File manifest_file
        Array[String]+ chromosomes
        # Store these URIs as catalog metadata. The task opens only summaries and the manifest.
        Array[String] profile_uris
        String prefix
        MergeRuntimeAttr? runtime_attr_override
    }

    Int disk_gb = ceil(size(summaries, "GB") * 3) + 10
    MergeRuntimeAttr default_attr = object {
        docker: "us.gcr.io/broad-dsp-lrma/hangsuunc/methylationanalysis:v2"
    }
    MergeRuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])

    command <<<
        set -euo pipefail
        echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] merging region summaries and writing profile catalog"
        python3 - '~{write_lines([prefix])}' '~{write_lines([manifest_file])}' '~{write_lines(summaries)}' \
            '~{write_lines(chromosomes)}' '~{write_lines(profile_uris)}' <<'PYTHON'
import csv
import gzip
from pathlib import Path
import sys


def localized(path):
    if path.startswith("gs://") or not Path(path).is_file():
        raise ValueError(f"Localization error: cannot read {path}")
    return path


def chromosome_rank(chromosome):
    rank = {str(i): i for i in range(1, 23)}
    rank.update({"X": 23, "Y": 24, "M": 25, "MT": 25})
    bare = chromosome[3:] if chromosome.lower().startswith("chr") else chromosome
    return rank.get(bare.upper(), 26), chromosome


def read_value(path):
    values = Path(localized(path)).read_text().splitlines()
    if len(values) != 1:
        raise ValueError(f"Expected one value in {path}")
    return values[0]


prefix_list, manifest_list, summaries_list, chromosome_list, uri_list = sys.argv[1:]
prefix = read_value(prefix_list)
manifest = read_value(manifest_list)
summaries = Path(localized(summaries_list)).read_text().splitlines()
chromosomes = Path(localized(chromosome_list)).read_text().splitlines()
uris = Path(localized(uri_list)).read_text().splitlines()
if not summaries or len(summaries) != len(chromosomes) or len(summaries) != len(uris):
    raise ValueError("Expected one region summary and profile URI per chromosome")
if len(set(chromosomes)) != len(chromosomes):
    raise ValueError("Each chromosome must be listed once")
records = sorted(zip(chromosomes, summaries, uris), key=lambda item: chromosome_rank(item[0]))

with open(localized(manifest), newline="") as handle:
    samples = []
    for row in csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
        if not row or not any(value.strip() for value in row):
            continue
        if not samples and row[:2] == ["identifier", "filename"]:
            continue
        samples.append(row[0])

with gzip.open(prefix + ".region_summary.tsv.gz", "wt", newline="", compresslevel=1) as merged, \
     gzip.open(prefix + ".profile_catalog.tsv.gz", "wt", newline="", compresslevel=1) as catalog:
    writer = csv.writer(catalog, delimiter="\t", lineterminator="\n")
    writer.writerow(("sample_id", "chromosome", "profile_uri"))
    expected_header = None
    for chromosome, summary, uri in records:
        with gzip.open(localized(summary), "rt", newline="") as handle:
            header = handle.readline()
            if not header.startswith("region_id\tchrom\t"):
                raise ValueError(f"Invalid region summary header for {chromosome}")
            if expected_header is None:
                expected_header = header
                merged.write(header)
            elif header != expected_header:
                raise ValueError(f"Region summary columns differ for {chromosome}")
            for line in handle:
                merged.write(line)
        writer.writerows((sample, chromosome, uri) for sample in samples)
print(f"Wrote the region summary and catalog for {len(samples)} samples on {len(records)} chromosomes")
PYTHON
        echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] finished writing profile metadata"
    >>>

    output {
        File region_summary = prefix + ".region_summary.tsv.gz"
        File profile_catalog = prefix + ".profile_catalog.tsv.gz"
    }

    runtime {
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk " + disk_gb + " HDD"
        preemptible: 3
        docker: select_first([runtime_attr.docker, default_attr.docker])
    }
}

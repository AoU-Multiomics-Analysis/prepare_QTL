version 1.0

import "MethBat_jointseg_merge_files.wdl" as aggregation alias RuntimeAttr as MergeRuntimeAttr

workflow MethBat_jointseg_merge {
    meta {
        description: "Merge MethBat chromosome outputs listed in a TSV manifest."
    }

    input {
        File manifest_file
        String prefix
        Boolean bgzip_and_index = false
        Boolean merge_adjacent_segments = true
        String adjacent_merge_mode = "two_pass"
        Int adjacent_merge_max_gap_bp = 1000
        String? unversioned_bedgraph_score_units
        MergeRuntimeAttr? runtime_attr_override
    }

    parameter_meta {
        merge_adjacent_segments: "Write extra bedGraphs after merging nearby fitted intervals."
        adjacent_merge_mode: "Use two_pass for the native labeled groups followed by a five-point merge. Use one_pass for the earlier workflow rule."
        adjacent_merge_max_gap_bp: "Maximum gap in base pairs for score-based joins on the same chromosome."
        unversioned_bedgraph_score_units: "Score scale of nonempty bedGraphs without metadata. Use fraction for 0 to 1 or percent for 0 to 100."
    }

    call ReadAggregationManifest {
        input:
            manifest_file = manifest_file
    }

    # Convert manifest paths to File inputs before Cromwell localizes the merge tasks.
    Array[File] meth_regions_beds = ReadAggregationManifest.meth_regions_beds
    Array[File] combined_methyl_bedgraphs = ReadAggregationManifest.combined_methyl_bedgraphs
    Array[File] asm_bedgraphs = ReadAggregationManifest.asm_bedgraphs
    Array[File] segmentation_cpg_masks = ReadAggregationManifest.segmentation_cpg_masks
    Array[File] profile_beds = ReadAggregationManifest.profile_beds
    Array[File] asm_profile_beds = ReadAggregationManifest.asm_profile_beds
    Array[File] region_summaries = ReadAggregationManifest.region_summaries
    Array[File] profile_tables = ReadAggregationManifest.profile_tables

    call aggregation.MethBat_jointseg_merge_files as merge_chromosomes {
        input:
            meth_regions_beds = meth_regions_beds,
            combined_methyl_bedgraphs = combined_methyl_bedgraphs,
            asm_bedgraphs = asm_bedgraphs,
            segmentation_cpg_masks = segmentation_cpg_masks,
            profile_beds = profile_beds,
            asm_profile_beds = asm_profile_beds,
            region_summaries = region_summaries,
            profile_tables = profile_tables,
            chromosome_labels = ReadAggregationManifest.chromosome_labels,
            prefix = prefix,
            bgzip_and_index = bgzip_and_index,
            merge_adjacent_segments = merge_adjacent_segments,
            adjacent_merge_mode = adjacent_merge_mode,
            adjacent_merge_max_gap_bp = adjacent_merge_max_gap_bp,
            unversioned_bedgraph_score_units = unversioned_bedgraph_score_units,
            runtime_attr_override = runtime_attr_override
    }

    output {
        File meth_regions_profile_tsv = merge_chromosomes.meth_regions_profile_tsv
        File meth_regions_bed_gz = merge_chromosomes.meth_regions_bed_gz
        File? meth_regions_bed_tbi = merge_chromosomes.meth_regions_bed_tbi
        File? combined_methyl_bedgraph_gz = merge_chromosomes.combined_methyl_bedgraph_gz
        File? combined_methyl_bedgraph_tbi = merge_chromosomes.combined_methyl_bedgraph_tbi
        File? combined_methyl_adjacent_bedgraph_gz = merge_chromosomes.combined_methyl_adjacent_bedgraph_gz
        File? combined_methyl_adjacent_bedgraph_tbi = merge_chromosomes.combined_methyl_adjacent_bedgraph_tbi
        File? combined_methyl_adjacent_merge_summary_tsv = merge_chromosomes.combined_methyl_adjacent_merge_summary_tsv
        File? combined_methyl_adjacent_cpg_counts_tsv_gz = merge_chromosomes.combined_methyl_adjacent_cpg_counts_tsv_gz
        Array[File] combined_methyl_adjacent_segmentation_cpg_masks = merge_chromosomes.combined_methyl_adjacent_segmentation_cpg_masks
        File? asm_bedgraph_gz = merge_chromosomes.asm_bedgraph_gz
        File? asm_bedgraph_tbi = merge_chromosomes.asm_bedgraph_tbi
        File? asm_adjacent_bedgraph_gz = merge_chromosomes.asm_adjacent_bedgraph_gz
        File? asm_adjacent_bedgraph_tbi = merge_chromosomes.asm_adjacent_bedgraph_tbi
        File? asm_adjacent_merge_summary_tsv = merge_chromosomes.asm_adjacent_merge_summary_tsv
        File? asm_adjacent_cpg_counts_tsv_gz = merge_chromosomes.asm_adjacent_cpg_counts_tsv_gz
        Array[File] asm_adjacent_segmentation_cpg_masks = merge_chromosomes.asm_adjacent_segmentation_cpg_masks
        File? profile_bed_gz = merge_chromosomes.profile_bed_gz
        File? profile_bed_tbi = merge_chromosomes.profile_bed_tbi
        File? asm_profile_bed_gz = merge_chromosomes.asm_profile_bed_gz
        File? asm_profile_bed_tbi = merge_chromosomes.asm_profile_bed_tbi
        File? region_summary = merge_chromosomes.region_summary
        File? profile_table = merge_chromosomes.profile_table
    }
}

task ReadAggregationManifest {
    input {
        File manifest_file
    }

    command <<<
        set -euo pipefail
        echo "[$(date -u +%FT%TZ)] reading the chromosome aggregation manifest"
        python3 - '~{write_lines([manifest_file])}' <<'PYTHON'
import csv
import sys
from pathlib import Path
from urllib.parse import urlsplit

FILE_COLUMNS = (
    "meth_regions_bed", "combined_methyl_bedgraph", "asm_bedgraph", "profile_bed",
    "asm_profile_bed", "region_summary", "profile_table", "segmentation_cpg_mask",
)


def fail(message):
    sys.exit(f"ERROR {message}")


manifest = Path(sys.argv[1]).read_text().rstrip("\n")
if manifest.startswith("gs://") or not Path(manifest).is_file():
    fail(f"localization error: chromosome aggregation manifest is not readable: {manifest}")

files = {column: [] for column in FILE_COLUMNS}
chromosomes = set()
with open(manifest, encoding="utf-8-sig", newline="") as source:
    rows = csv.reader(source, delimiter="\t", strict=True)
    header = next(rows, [])
    if len(set(header)) != len(header):
        fail("duplicate column names in the chromosome aggregation manifest")
    required = {"chromosome", "meth_regions_bed"}
    if required.difference(header):
        fail("manifest must contain chromosome and meth_regions_bed columns")

    for row in rows:
        if not any(field.strip() for field in row):
            continue
        line_number = rows.line_num
        if len(row) > len(header):
            fail(f"manifest line {line_number}: more fields than the header")
        values = dict(zip(header, row))
        chromosome = values.get("chromosome", "").strip()
        if not chromosome:
            fail(f"manifest line {line_number}: missing chromosome")
        if any(character in chromosome for character in "\t\r\n"):
            fail(f"manifest line {line_number}: invalid chromosome {chromosome!r}")
        name = chromosome.lower()
        if name in chromosomes:
            fail(f"manifest line {line_number}: duplicate chromosome {chromosome}")
        chromosomes.add(name)
        if not values.get("meth_regions_bed", "").strip():
            fail(f"manifest line {line_number} ({chromosome}): missing meth_regions_bed")

        mask = values.get("segmentation_cpg_mask", "").strip()
        terra_mask = values.get("cpg_mask", "").strip()
        if mask and terra_mask and mask != terra_mask:
            fail(f"manifest line {line_number} ({chromosome}): conflicting CpG mask columns")
        values["segmentation_cpg_mask"] = mask or terra_mask

        for column in FILE_COLUMNS:
            path = values.get(column, "").strip()
            if not path:
                continue
            uri = urlsplit(path) if path.startswith("gs://") else None
            valid_gcs = uri and uri.netloc and uri.path.strip("/") and not uri.query and not uri.fragment
            if "\r" in path or "\n" in path or not (valid_gcs or Path(path).is_absolute()):
                fail(f"manifest line {line_number} ({chromosome}): {column} must contain a gs:// URI or absolute path")
            files[column].append((path, chromosome))

if not chromosomes:
    fail("manifest has no chromosome rows")

for column, shards in files.items():
    paths = {path for path, _ in shards}
    if len(paths) != len(shards):
        fail(f"{column} contains the same file more than once")
    with Path(column + ".list").open("w", encoding="utf-8") as output:
        output.writelines(path + "\n" for path, _ in shards)
    with Path(column + ".chromosomes").open("w", encoding="utf-8") as output:
        output.writelines(chromosome + "\n" for _, chromosome in shards)
    print(f"{column}: {len(paths)}/{len(chromosomes)} chromosome files", flush=True)
PYTHON
    >>>

    output {
        Array[String] meth_regions_beds = read_lines("meth_regions_bed.list")
        Array[String] combined_methyl_bedgraphs = read_lines("combined_methyl_bedgraph.list")
        Array[String] asm_bedgraphs = read_lines("asm_bedgraph.list")
        Array[String] segmentation_cpg_masks = read_lines("segmentation_cpg_mask.list")
        Array[String] profile_beds = read_lines("profile_bed.list")
        Array[String] asm_profile_beds = read_lines("asm_profile_bed.list")
        Array[String] region_summaries = read_lines("region_summary.list")
        Array[String] profile_tables = read_lines("profile_table.list")
        MergeChromosomeLabels chromosome_labels = object {
            meth_regions: read_lines("meth_regions_bed.chromosomes"),
            combined_methyl: read_lines("combined_methyl_bedgraph.chromosomes"),
            asm: read_lines("asm_bedgraph.chromosomes"),
            profile_beds: read_lines("profile_bed.chromosomes"),
            asm_profile_beds: read_lines("asm_profile_bed.chromosomes"),
            region_summaries: read_lines("region_summary.chromosomes"),
            profile_tables: read_lines("profile_table.chromosomes")
        }
    }

    runtime {
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk 10 HDD"
        docker: "us.gcr.io/broad-dsp-lrma/hangsuunc/methylationanalysis:v2"
    }
}

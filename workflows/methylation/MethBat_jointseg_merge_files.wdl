version 1.0

struct MergeChromosomeLabels {
    Array[String]? meth_regions
    Array[String]? combined_methyl
    Array[String]? asm
    Array[String]? profile_beds
    Array[String]? asm_profile_beds
    Array[String]? region_summaries
    Array[String]? profile_tables
}

workflow MethBat_jointseg_merge_files {
    meta {
        description: "Merge MethBat chromosome tracks, region summaries, and sample profiles into compressed files with one column header."
    }

    input {
        # One file per chromosome, in any order.
        Array[File] meth_regions_beds
        Array[File] combined_methyl_bedgraphs = []
        Array[File] asm_bedgraphs = []
        Array[File] segmentation_cpg_masks = []
        Array[File] profile_beds = []
        Array[File] asm_profile_beds = []
        Array[File] region_summaries = []
        Array[File] profile_tables = []
        # Each supplied list matches the corresponding file array in length and order.
        MergeChromosomeLabels chromosome_labels = object {}
        String prefix

        # Write a tabix index next to each compressed track or profile BED.
        Boolean bgzip_and_index = false
        Boolean merge_adjacent_segments = true
        String adjacent_merge_mode = "two_pass"
        Int adjacent_merge_max_gap_bp = 1000
        String? unversioned_bedgraph_score_units

        RuntimeAttr? runtime_attr_override
    }

    call MergeChromosomeFiles as merge_meth_regions {
        input:
            files = meth_regions_beds,
            expected_chromosomes = select_first([chromosome_labels.meth_regions, []]),
            output_name = prefix + ".meth_regions.bed",
            regions_tsv_name = prefix + ".meth_regions.profile_regions.tsv",
            bgzip_and_index = bgzip_and_index,
            runtime_attr_override = runtime_attr_override
    }

    if (merge_adjacent_segments && adjacent_merge_mode == "two_pass") {
        File two_pass_native_regions_bed = merge_meth_regions.merged_gz
    }

    if (length(combined_methyl_bedgraphs) > 0) {
        call MergeChromosomeFiles as merge_combined_methyl {
            input:
                files = combined_methyl_bedgraphs,
                expected_chromosomes = select_first([chromosome_labels.combined_methyl, []]),
                segmentation_cpg_masks = if merge_adjacent_segments then segmentation_cpg_masks else [],
                output_name = prefix + ".combined_methyl.bedgraph",
                merge_methylation_classes = true,
                merge_adjacent_segments = merge_adjacent_segments,
                adjacent_merge_mode = adjacent_merge_mode,
                native_regions_bed = two_pass_native_regions_bed,
                adjacent_merge_max_gap_bp = adjacent_merge_max_gap_bp,
                bgzip_and_index = bgzip_and_index,
                unversioned_bedgraph_score_units = unversioned_bedgraph_score_units,
                runtime_attr_override = runtime_attr_override
        }
    }

    if (length(asm_bedgraphs) > 0) {
        call MergeChromosomeFiles as merge_asm {
            input:
                files = asm_bedgraphs,
                expected_chromosomes = select_first([chromosome_labels.asm, []]),
                segmentation_cpg_masks = if merge_adjacent_segments then segmentation_cpg_masks else [],
                output_name = prefix + ".asm.bedgraph",
                merge_adjacent_segments = merge_adjacent_segments,
                adjacent_merge_mode = adjacent_merge_mode,
                native_regions_bed = two_pass_native_regions_bed,
                adjacent_merge_max_gap_bp = adjacent_merge_max_gap_bp,
                bgzip_and_index = bgzip_and_index,
                unversioned_bedgraph_score_units = unversioned_bedgraph_score_units,
                runtime_attr_override = runtime_attr_override
        }
    }

    if (length(profile_beds) > 0) {
        call MergeChromosomeFiles as merge_profiles {
            input:
                files = profile_beds,
                expected_chromosomes = select_first([chromosome_labels.profile_beds, []]),
                output_name = prefix + ".profile.bed",
                is_profile_bed = true,
                bgzip_and_index = bgzip_and_index,
                runtime_attr_override = runtime_attr_override
        }
    }

    if (length(asm_profile_beds) > 0) {
        call MergeChromosomeFiles as merge_asm_profiles {
            input:
                files = asm_profile_beds,
                expected_chromosomes = select_first([chromosome_labels.asm_profile_beds, []]),
                output_name = prefix + ".asm_profile.bed",
                is_profile_bed = true,
                bgzip_and_index = bgzip_and_index,
                runtime_attr_override = runtime_attr_override
        }
    }

    if (length(region_summaries) > 0) {
        call MergeChromosomeTables as merge_region_summaries {
            input:
                files = region_summaries,
                expected_chromosomes = select_first([chromosome_labels.region_summaries, []]),
                output_name = prefix + ".region_summary.tsv",
                table_type = "summary",
                runtime_attr_override = runtime_attr_override
        }
    }

    if (length(profile_tables) > 0) {
        call MergeChromosomeTables as merge_profile_tables {
            input:
                files = profile_tables,
                expected_chromosomes = select_first([chromosome_labels.profile_tables, []]),
                output_name = prefix + ".sample_profiles.tsv",
                table_type = "profile",
                runtime_attr_override = runtime_attr_override
        }
    }

    output {
        # Same regions for `methbat profile --input-regions`: one plain header row
        # (chrom, start, end, cpg_label) and no '#' lines, which methbat cannot parse.
        File meth_regions_profile_tsv = select_first([merge_meth_regions.regions_tsv])
        File meth_regions_bed_gz = merge_meth_regions.merged_gz
        File? meth_regions_bed_tbi = merge_meth_regions.merged_tbi

        File? combined_methyl_bedgraph_gz = merge_combined_methyl.merged_gz
        File? combined_methyl_bedgraph_tbi = merge_combined_methyl.merged_tbi
        File? combined_methyl_adjacent_bedgraph_gz = merge_combined_methyl.adjacent_bedgraph_gz
        File? combined_methyl_adjacent_bedgraph_tbi = merge_combined_methyl.adjacent_bedgraph_tbi
        File? combined_methyl_adjacent_merge_summary_tsv = merge_combined_methyl.adjacent_merge_summary_tsv
        File? combined_methyl_adjacent_cpg_counts_tsv_gz = merge_combined_methyl.adjacent_cpg_counts_tsv_gz
        Array[File] combined_methyl_adjacent_segmentation_cpg_masks = select_first([merge_combined_methyl.adjacent_segmentation_cpg_masks, []])

        File? asm_bedgraph_gz = merge_asm.merged_gz
        File? asm_bedgraph_tbi = merge_asm.merged_tbi
        File? asm_adjacent_bedgraph_gz = merge_asm.adjacent_bedgraph_gz
        File? asm_adjacent_bedgraph_tbi = merge_asm.adjacent_bedgraph_tbi
        File? asm_adjacent_merge_summary_tsv = merge_asm.adjacent_merge_summary_tsv
        File? asm_adjacent_cpg_counts_tsv_gz = merge_asm.adjacent_cpg_counts_tsv_gz
        Array[File] asm_adjacent_segmentation_cpg_masks = select_first([merge_asm.adjacent_segmentation_cpg_masks, []])

        File? profile_bed_gz = merge_profiles.merged_gz
        File? profile_bed_tbi = merge_profiles.merged_tbi
        File? asm_profile_bed_gz = merge_asm_profiles.merged_gz
        File? asm_profile_bed_tbi = merge_asm_profiles.merged_tbi
        File? region_summary = merge_region_summaries.merged_gz
        File? profile_table = merge_profile_tables.merged_gz
    }
}


task MergeChromosomeFiles {
    meta {
        description: "Merge chromosome BED or bedGraph files in chromosome order, using a single column header."
    }

    input {
        Array[File] files
        Array[String] expected_chromosomes = []
        Array[File] segmentation_cpg_masks = []
        String output_name
        # If set, also write a methbat profile regions TSV with this name.
        String? regions_tsv_name
        Boolean is_profile_bed = false
        Boolean bgzip_and_index
        Boolean merge_adjacent_segments = false
        Boolean merge_methylation_classes = false
        String adjacent_merge_mode = "one_pass"
        File? native_regions_bed
        Int adjacent_merge_max_gap_bp = 1000
        String? unversioned_bedgraph_score_units
        RuntimeAttr? runtime_attr_override
    }

    Int auto_disk_gb = ceil(size(files, "GB") * (if merge_adjacent_segments then 8 else 3) + size(segmentation_cpg_masks, "GB") * 2) + 10
    String adjacent_rule = if adjacent_merge_mode == "two_pass" then "native_then_5pp" else if merge_methylation_classes then "class_5pp" else "5pp"
    String adjacent_prefix = sub(output_name, "[.]bedgraph$", "") + "." + adjacent_rule + "_" + adjacent_merge_max_gap_bp + "bp"

    command <<<
        set -euo pipefail

        output_name_list='~{write_lines([output_name])}'
        IFS= read -r output_name < "${output_name_list}"
        echo "[$(date -u +%FT%TZ)] merging chromosome files into ${output_name}.gz" >&2
        merge_args=()
        if ~{true="true" false="false" defined(unversioned_bedgraph_score_units)}; then
            IFS= read -r score_units < '~{write_lines(select_all([unversioned_bedgraph_score_units]))}'
            merge_args+=(--unversioned-bedgraph-score-units "$score_units")
        fi
        if [[ ~{length(expected_chromosomes)} -gt 0 ]]; then
            if [[ ~{length(expected_chromosomes)} -ne ~{length(files)} ]]; then
                echo 'ERROR expected one chromosome label per input file' >&2
                exit 1
            fi
            merge_args+=(--expected-chromosomes-list '~{write_lines(expected_chromosomes)}')
        fi
        staging_dir=$(mktemp -d -- .methbat_merge.XXXXXX)
        trap 'rm -rf -- "$staging_dir"' EXIT
        temporary_gz="$staging_dir/native.gz"
        if ~{true="true" false="false" merge_adjacent_segments}; then
            IFS= read -r adjacent_mode < '~{write_lines([adjacent_merge_mode])}'
            merge_args+=(--adjacent-dir "$staging_dir" --adjacent-mode "$adjacent_mode" --adjacent-max-gap-bp ~{adjacent_merge_max_gap_bp})
            if ~{true="true" false="false" defined(native_regions_bed)}; then
                merge_args+=(--native-regions-list '~{write_lines(select_all([native_regions_bed]))}')
            fi
            if [[ ~{length(segmentation_cpg_masks)} -gt 0 ]]; then
                merge_args+=(--segmentation-cpg-masks-list '~{write_lines(segmentation_cpg_masks)}')
            fi
            if ~{true="true" false="false" merge_methylation_classes}; then
                merge_args+=(--merge-methylation-classes)
            fi
            echo "stage=adjacent_merge start_time=$(date -u +%FT%TZ) dimensions=rule:~{adjacent_rule},max_gap_bp:~{adjacent_merge_max_gap_bp} outputs=bedGraph,summary,optional_masks,optional_CpG_counts" >&2
        fi
        python3 - "${output_name_list}" '~{write_lines([select_first([regions_tsv_name, ""])])}' \
            '~{write_lines(files)}' '~{is_profile_bed}' "${merge_args[@]}" <<'METHBAT_CHROMOSOME_MERGE_PY' | bgzip -c > "$temporary_gz"
import argparse
import csv
import gzip
import math
import re
import sys
from collections import Counter
from decimal import Decimal
from itertools import chain, groupby
from pathlib import Path

CHROM_RANK = {str(i): i for i in range(1, 23)}
CHROM_RANK.update({"X": 23, "Y": 24, "M": 25, "MT": 25})

def rank(chrom):
    # chr1..chr22, chrX, chrY, chrM, then any other contig by name.
    bare = chrom[3:] if chrom.lower().startswith("chr") else chrom
    r = CHROM_RANK.get(bare.upper())
    return (0, r, "") if r is not None else (1, 0, chrom)

def fail(msg):
    sys.exit(f"ERROR {msg}")


def open_local(path):
    if path.startswith("gs://"):
        fail(f"localization error: unresolved cloud URI {path}")
    try:
        with open(path, "rb") as handle:
            compressed = handle.read(2) == b"\x1f\x8b"
        return gzip.open(path, "rt") if compressed else open(path)
    except OSError as error:
        fail(f"localization error: cannot read {path}: {error.strerror}")


def read_value(list_path):
    with open_local(list_path) as handle:
        values = handle.read().splitlines()
    if len(values) != 1:
        fail(f"expected one value in {list_path}")
    return values[0]

def header_value(lines, key):
    if key == "columns":
        return next((line.rstrip("\n") for line in lines if line.split("\t", 1)[0] in {"#chr", "#chrom"}), None)
    return next((line.rstrip("\n") for line in lines if line.startswith(key)), None)


def score_metadata(line):
    fields = re.split(r"\s*[:=]\s*|\s+", line.lstrip("#").strip(), maxsplit=1)
    return fields[0], fields[1] if len(fields) == 2 else ""


def bedgraph_score_units(header, path, unversioned_units):
    units = set()
    for line in header:
        key, value = score_metadata(line)
        if key == "score_units":
            if value not in {"fraction", "percent"}:
                fail(f"{path}: expected score_units=fraction or score_units=percent")
            units.add(value)
        elif key == "methbat_version":
            version = re.fullmatch(r"(?:methbat\s+)?v?(\d+)\.(\d+)\.\d+(?:[-+][\w.+-]+)?", value)
            if version and version[1] == "1":
                units.add("percent")
            elif version and version.groups() == ("0", "17"):
                units.add("fraction")
            else:
                fail(f"{path}: unsupported MethBat version for bedGraph score units: {value!r}")
    if len(units) > 1:
        fail(f"{path}: conflicting bedGraph score units in metadata")
    if units:
        return units.pop()
    if unversioned_units is None:
        fail(f"{path}: missing bedGraph score units, set unversioned_bedgraph_score_units")
    return unversioned_units


def read_shard(handle, path, *, chromosome=None, bedgraph=False, unversioned_units=None):
    header = []
    lines = enumerate(handle, 1)
    for n, line in lines:
        if line.startswith("#"):
            header.append(line)
        elif line.strip():
            units = bedgraph_score_units(header, path, unversioned_units) if bedgraph else None
            columns = header_value(header, "columns")
            column_count = columns.count("\t") + 1 if columns is not None else None
            rows = parse_rows(chain([(n, line)], lines), path, chromosome, column_count, units)
            return header, rows, units
    return header, iter(()), None


def parse_rows(lines, path, chromosome, column_count, score_units):
    upper_score = {"fraction": 1, "percent": 100}.get(score_units)
    for n, line in lines:
        if line.startswith("#"):
            fail(f"{path}:{n}: header line after data rows")
        if not line.strip():
            continue
        line = line.rstrip("\r\n")
        fields = line.split("\t", 3)
        if len(fields) < 3:
            fail(f"{path}:{n}: expected at least 3 tab-separated columns")
        if column_count is not None and line.count("\t") + 1 != column_count:
            fail(f"{path}:{n}: expected {column_count} columns from the BED header")
        chrom = fields[0]
        if not chrom.strip():
            fail(f"{path}:{n}: missing chromosome")
        if chromosome is None:
            chromosome = chrom
        elif chrom != chromosome:
            fail(f"{path}:{n}: expected chromosome {chromosome!r}, found {chrom!r}")
        if owner.setdefault(chrom, path) != path:
            fail(f"{chrom} appears in both {owner[chrom]} and {path}; pass each chromosome once")
        try:
            start, end = int(fields[1]), int(fields[2])
        except ValueError:
            fail(f"{path}:{n}: non-integer start/end")
        if upper_score is not None:
            if len(fields) != 4 or "\t" in fields[3]:
                fail(f"{path}:{n}: expected exactly four bedGraph columns")
            try:
                score = float(fields[3])
            except ValueError:
                fail(f"{path}:{n}: invalid bedGraph score")
            if not 0 <= score <= upper_score:
                fail(f"{path}:{n}: bedGraph score must be between 0 and {upper_score} ({score_units})")
        yield (rank(chrom), start, end, chrom, line + "\n")


def sorted_profile_rows(path, chrom):
    with open_local(path) as handle:
        _, rows, _ = read_shard(handle, path, chromosome=chrom)
        previous = None
        for _, start, end, _, line in rows:
            coordinate = (start, end)
            if previous is not None and coordinate < previous:
                fail(f"{path}: profile BED is not in coordinate order")
            previous = coordinate
            yield line


def methylation_class(score, cutoffs):
    if cutoffs is None:
        return None
    unmethylated_max, methylated_min = cutoffs
    if score <= unmethylated_max:
        return "unmethylated"
    if score >= methylated_min:
        return "methylated"
    return "intermediate"


def adjacent_groups(rows, max_gap_bp, score_difference, class_cutoffs):
    previous_end = None
    previous_score = None
    previous_class = None
    group = []
    for _, start, end, chrom, line in rows:
        if not 0 <= start < end:
            fail(f"{chrom}:{start}-{end}: invalid bedGraph interval for adjacent merge")
        score = Decimal(line.rsplit("\t", 1)[1].strip())
        category = methylation_class(score, class_cutoffs)
        if previous_end is not None:
            gap = start - previous_end
            if gap < 0:
                fail(f"{chrom}:{start}-{end}: overlapping segments in adjacent merge")
            # Compare the original neighbors even when several joins form one group.
            same_class_allows_any_difference = category in ("unmethylated", "methylated")
            score_matches = category == previous_class and (
                same_class_allows_any_difference or abs(score - previous_score) <= score_difference
            )
            if gap > max_gap_bp or not score_matches:
                yield group
                group = []
        group.append((start, end, score))
        previous_end, previous_score, previous_class = end, score, category
    if group:
        yield group


def read_native_merge_regions(path, combined):
    labels = (
        {"Unmethylated", "Methylated", "U", "M"}
        if combined else {"AlleleSpecificMethylation", "ASM"}
    )
    regions = {}
    with open_local(path) as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 4:
                fail(f"{path}:{number}: expected chromosome, start, end, and native region label")
            chrom, left, right, label = fields
            if label not in labels:
                continue
            try:
                start, end = int(left), int(right)
            except ValueError:
                fail(f"{path}:{number}: expected integer native region coordinates")
            if not chrom or any(char.isspace() for char in chrom) or not 0 <= start < end:
                fail(f"{path}:{number}: invalid native region interval")
            regions.setdefault(chrom, []).append((start, end))
    for spans in regions.values():
        spans.sort()
    return regions


def native_merge_stage_one(chrom, chrom_rows, native_regions):
    from decimal import InvalidOperation

    def fitted_segments():
        previous_end = 0
        for _, start, end, row_chrom, line in chrom_rows:
            if row_chrom != chrom or not previous_end <= start < end:
                fail(f"{row_chrom}:{start}-{end}: invalid or overlapping fitted interval in two-pass merge")
            try:
                score = Decimal(line.rsplit("\t", 1)[1].strip())
            except (IndexError, InvalidOperation):
                fail(f"{chrom}:{start}-{end}: invalid fitted score in two-pass merge")
            if not score.is_finite():
                fail(f"{chrom}:{start}-{end}: invalid fitted score in two-pass merge")
            width = end - start
            yield start, end, width, width * score, 1
            previous_end = end

    fitted = iter(fitted_segments())
    current = next(fitted, None)
    previous_label_end = 0
    for start, end in native_regions:
        if not previous_label_end <= start < end:
            fail(f"{chrom}:{start}-{end}: invalid or overlapping native region in two-pass merge")
        previous_label_end = end
        # Keep every fitted interval that is outside the next native label.
        while current is not None and current[1] <= start:
            yield current
            current = next(fitted, None)
        if current is None or current[0] != start:
            fail(f"{chrom}:{start}-{end}: native region start does not match a fitted boundary")

        covered_bp = count = 0
        mass = Decimal(0)
        last_end = start
        while current is not None and current[0] < end:
            if current[1] > end:
                fail(f"{chrom}:{start}-{end}: native region end does not match a fitted boundary")
            _, last_end, width, score_mass, _ = current
            covered_bp += width
            mass += score_mass
            count += 1
            current = next(fitted, None)
        if last_end != end:
            fail(f"{chrom}:{start}-{end}: native region end does not match a fitted boundary")
        yield start, end, covered_bp, mass, count

    if current is not None:
        yield current
    yield from fitted


def two_pass_groups(chrom_rows, native_regions, max_gap_bp, score_difference):
    from decimal import localcontext

    rows = iter(chrom_rows)
    first = next(rows, None)
    if first is None:
        return
    chrom = first[3]
    with localcontext() as context:
        # Preserve native score digits through two products with genome-scale spans.
        context.prec = max(context.prec, 50)
        group = []
        for current in native_merge_stage_one(chrom, chain((first,), rows), native_regions):
            if group:
                _, previous_end, previous_bp, previous_mass, _ = group[-1]
                start, _, covered_bp, mass, _ = current
                difference = abs(previous_mass * covered_bp - mass * previous_bp)
                cutoff = score_difference * previous_bp * covered_bp
                if start - previous_end > max_gap_bp or difference > cutoff:
                    yield group
                    group = []
            group.append(current)
        if group:
            yield group

def write_adjacent_outputs(directory, rows, header, columns, units, max_gap_bp, merge_classes, native_regions):
    unit_per_percentage_point = Decimal("1") if units == "percent" else Decimal("0.01")
    score_difference = 5 * unit_per_percentage_point
    class_cutoffs = (20 * unit_per_percentage_point, 80 * unit_per_percentage_point) if merge_classes else None
    two_pass = native_regions is not None
    rule = (
        "class_aware;unmethylated_max_percent=20;methylated_min_percent=80;intermediate_max_difference_pp=5"
        if merge_classes else "score_difference;max_difference_pp=5"
    )
    compare = "native_neighbors"
    if two_pass:
        rule = "native_regions_then_score_difference;max_difference_pp=5"
        compare = "first_pass_neighbors"
    merged_intervals = {}
    with (directory / "adjacent.bedgraph").open("w") as track, (directory / "adjacent.summary.tsv").open("w", newline="") as summary:
        if units is not None:
            track.write(f"#score_units={units}\n")
        track.writelines(line for line in header if header_value([line], "columns") is None)
        track.write(f"#postprocess=adjacent_merge;max_gap_bp={max_gap_bp};rule={rule};"
                    f"score_difference_inclusive=true;compare={compare};mean=native_span_weighted\n")
        track.write((columns or "#chrom\tstart\tend\tscore") + "\n")
        counts = csv.writer(summary, delimiter="\t", lineterminator="\n")
        stage_column = ("native_class_segments",) if two_pass else ()
        counts.writerow(("chrom", "native_segments", *stage_column, "merged_segments", "joined_groups",
                         "native_span_bp", "merged_span_bp", "bridged_bp"))
        for chrom, chrom_rows in groupby(rows, key=lambda row: row[3]):
            if chrom in merged_intervals:
                fail(f"{chrom}: nonconsecutive chromosome blocks in adjacent merge")
            chrom_intervals = merged_intervals.setdefault(chrom, [])
            native_count = stage_one_count = joined_count = native_span = merged_span = 0
            groups = (
                two_pass_groups(chrom_rows, native_regions.get(chrom, ()), max_gap_bp, score_difference)
                if two_pass else adjacent_groups(chrom_rows, max_gap_bp, score_difference, class_cutoffs)
            )
            for group in groups:
                start = group[0][0]
                end = group[-1][1]
                source_count = len(group)
                if two_pass:
                    source_span = sum(part[2] for part in group)
                    score_text = str(sum(part[3] for part in group) / source_span)
                    source_count = sum(part[4] for part in group)
                    stage_one_count += len(group)
                else:
                    score = group[0][2]
                    source_span = sum(right - left for left, right, _ in group)
                    if source_count > 1 and merge_classes:
                        # Keep exact class endpoints on the same side of the cutoff.
                        score = sum((right - left) * value for left, right, value in group) / source_span
                    elif source_count > 1:
                        score = math.fsum((right - left) * float(value) for left, right, value in group) / source_span
                    score_text = str(score) if merge_classes else f"{float(score):.17g}"
                track.write(f"{chrom}\t{start}\t{end}\t{score_text}\n")
                chrom_intervals.append((start, end))
                native_count += source_count
                joined_count += source_count > 1
                native_span += source_span
                merged_span += end - start
            stage_count = (stage_one_count,) if two_pass else ()
            counts.writerow((chrom, native_count, *stage_count, len(chrom_intervals), joined_count,
                             native_span, merged_span, merged_span - native_span))
    return merged_intervals


def write_adjacent_masks(directory, rows, expected_chromosomes, paths, track_name, merged_intervals):
    """Keep canonical CpGs in the union of native fitted intervals."""
    interval_bounds = {}
    for index, (_, start, end, chrom, _) in enumerate(rows):
        begin, stop = interval_bounds.get(chrom, (index, index))
        if not 0 <= start < end or stop != index or (index > begin and start < rows[index - 1][2]):
            fail(f"{chrom}:{start}-{end}: invalid native interval order for the adjacent mask")
        interval_bounds[chrom] = (begin, index + 1)
    targets = set(interval_bounds) | {chrom for chrom in expected_chromosomes if chrom is not None}

    masks = {}
    for path in paths:
        header = []
        marker = None
        with open_local(path) as source:
            for line_number, line in enumerate(source, 1):
                if not line.strip():
                    continue
                if not line.startswith("#"):
                    break
                if line.startswith("#chromosome="):
                    chrom = line[len("#chromosome="):].rstrip("\r\n")
                    if marker is not None or not chrom or any(char.isspace() for char in chrom):
                        fail(f"{path}:{line_number}: expected one valid #chromosome= marker")
                    marker = chrom
                if line.startswith("#postprocess=adjacent_profile_mask;"):
                    fail(f"{path}:{line_number}: expected a canonical segmentation CpG mask")
                header.append(line.rstrip("\r\n") + "\n")
        if marker is None:
            fail(f"{path}: missing #chromosome= marker in the segmentation CpG mask")
        if marker in masks:
            fail(f"{marker}: duplicate segmentation CpG masks in {masks[marker][0]} and {path}")
        masks[marker] = (path, header)

    missing = targets - masks.keys()
    if missing:
        fail(f"segmentation CpG masks missing for {', '.join(sorted(missing, key=rank))}")

    mask_dir = directory / "adjacent-cpg-masks"
    mask_dir.mkdir()
    region_counts = {}
    for index, chrom in enumerate(sorted(targets, key=lambda name: (rank(name), name))):
        path, header = masks[chrom]
        member, stop = interval_bounds.get(chrom, (0, 0))
        intervals = merged_intervals.get(chrom, ())
        counts = [0] * len(intervals)
        region_index = 0
        output_path = mask_dir / f"{track_name}.{index:05d}.segmentation_cpg_mask.bed.gz"
        previous = -1
        input_count = kept_count = 0
        with open_local(path) as source, gzip.open(output_path, "wt", encoding="utf-8", compresslevel=1) as target:
            columns_index = next(
                (i for i, line in enumerate(header) if line.split("\t", 1)[0] in {"#chr", "#chrom"}),
                len(header),
            )
            target.writelines(header[:columns_index])
            target.write("#postprocess=adjacent_profile_mask;site_filter=canonical_sites_in_native_fitted_intervals\n")
            target.writelines(header[columns_index:])
            for line_number, line in enumerate(source, 1):
                if not line.strip():
                    continue
                if line.startswith("#"):
                    if input_count:
                        fail(f"{path}:{line_number}: mask header after site rows")
                    continue
                fields = line.rstrip("\r\n").split("\t", 3)
                if len(fields) < 3 or fields[0] != chrom:
                    fail(f"{path}:{line_number}: expected a {chrom} CpG BED row")
                try:
                    start, end = int(fields[1]), int(fields[2])
                except ValueError:
                    fail(f"{path}:{line_number}: noninteger CpG coordinates")
                if start <= previous or end != start + 1:
                    fail(f"{path}:{line_number}: CpG sites must be nonnegative, sorted, unique, and one base long")
                previous = start
                input_count += 1
                while member < stop and rows[member][2] <= start:
                    member += 1
                if member < stop and rows[member][1] <= start:
                    while region_index < len(intervals) and intervals[region_index][1] <= start:
                        region_index += 1
                    if region_index == len(intervals) or start < intervals[region_index][0]:
                        fail(f"{chrom}:{start}: retained CpG is outside the adjacent merge intervals")
                    counts[region_index] += 1
                    target.write(line.rstrip("\r\n") + "\n")
                    kept_count += 1
        region_counts[chrom] = counts
        print(f"stage=adjacent_profile_mask chromosome={chrom} "
              f"canonical_sites={input_count} retained_sites={kept_count}", file=sys.stderr)
    with gzip.open(directory / "adjacent.cpg_counts.tsv.gz", "wt", encoding="utf-8", compresslevel=1) as target:
        target.write("region_id\tn_shared_cpgs\n")
        for chrom, intervals in merged_intervals.items():
            for (start, end), count in zip(intervals, region_counts[chrom]):
                target.write(f"{chrom}:{start}-{end}\t{count}\n")

parser = argparse.ArgumentParser()
parser.add_argument("output_name_list")
parser.add_argument("regions_tsv_name_list")
parser.add_argument("shards_list")
parser.add_argument("is_profile_bed", choices=("true", "false"))
parser.add_argument("--unversioned-bedgraph-score-units", choices=("fraction", "percent"))
parser.add_argument("--expected-chromosomes-list")
parser.add_argument("--adjacent-dir", type=Path)
parser.add_argument("--adjacent-mode", choices=("one_pass", "two_pass"), default="one_pass")
parser.add_argument("--native-regions-list")
parser.add_argument("--adjacent-max-gap-bp", type=int)
parser.add_argument("--merge-methylation-classes", action="store_true")
parser.add_argument("--segmentation-cpg-masks-list")
args = parser.parse_args()
output_name = read_value(args.output_name_list)
out_path = output_name + ".gz"
tsv_path = read_value(args.regions_tsv_name_list)
is_profile_bed = args.is_profile_bed == "true"
is_bedgraph = output_name.endswith(".bedgraph")
if args.adjacent_dir is not None:
    if not is_bedgraph or is_profile_bed:
        fail("adjacent merging requires a fitted bedGraph")
    if args.adjacent_max_gap_bp < 0:
        fail("adjacent_merge_max_gap_bp must be zero or greater")
    if args.adjacent_mode == "two_pass" and not args.native_regions_list:
        fail("two-pass adjacent merging requires the native region BED")
with open_local(args.shards_list) as handle:
    paths = handle.read().splitlines()
if not paths:
    fail("no input files to merge")
if args.expected_chromosomes_list:
    with open_local(args.expected_chromosomes_list) as handle:
        expected_chromosomes = handle.read().splitlines()
    if len(expected_chromosomes) != len(paths):
        fail("expected one chromosome label per input file")
    if any(not chromosome.strip() for chromosome in expected_chromosomes):
        fail("expected chromosome names must be nonempty")
else:
    expected_chromosomes = [None] * len(paths)
repeated = sorted(path for path, count in Counter(paths).items() if count > 1)
if repeated:
    fail(f"same file passed more than once: {repeated}")

inputs, rows, owner = [], [], {}
merged_score_units = None
for path, chromosome in zip(paths, expected_chromosomes):
    with open_local(path) as handle:
        header, shard_rows, units = read_shard(
            handle, path, chromosome=chromosome, bedgraph=is_bedgraph,
            unversioned_units=args.unversioned_bedgraph_score_units
        )
        if units is not None:
            if merged_score_units is not None and units != merged_score_units:
                fail(f"{path}: mixed bedGraph score units ({units} and {merged_score_units})")
            merged_score_units = units
        first = next(shard_rows, None)
        if is_profile_bed:
            columns = header_value(header, "columns")
            if columns is None or columns.split("\t", 4)[:4] != ["#chr", "start", "end", "phenotype_id"]:
                fail(f"{path}: missing or invalid profile BED column header")
        elif first is not None:
            rows.extend(chain([first], shard_rows))
        inputs.append((first, path, header))

inputs.sort(key=lambda entry: entry[0][0] if entry[0] is not None else (2, 0, ""))
# Empty shards can have no column header. Compare headers for files with data or a schema.
with_schema = [entry for entry in inputs if entry[0] is not None or header_value(entry[2], "columns") is not None]
reference = with_schema[0] if with_schema else next((entry for entry in inputs if entry[2]), inputs[0])
_, reference_path, header = reference
columns = header_value(header, "columns")
for _, path, other in with_schema[1:]:
    if header_value(other, "columns") != columns:
        fail(f"column header in {path} differs from {reference_path}; check the file type and sample order")
versions = {header_value(h, "#methbat_version") for _, _, h in inputs}
versions.discard(None)
if len(versions) > 1:
    print(f"WARN inputs come from different methbat versions: {sorted(versions)}", file=sys.stderr)
without_schema = len(inputs) - len(with_schema)
if without_schema:
    print(f"Skipped header comparison for {without_schema} input files with no data or column header", file=sys.stderr)

if is_profile_bed:
    # Each profile shard is already sorted. Stream the sample columns to bound memory use.
    data_lines = chain.from_iterable(sorted_profile_rows(path, first[3]) for first, path, _ in inputs if first is not None)
else:
    rows.sort(key=lambda row: row[:3])
    data_lines = (row[4] for row in rows)

if merged_score_units is not None:
    sys.stdout.write(f"#score_units={merged_score_units}\n")
    header = [line for line in header if score_metadata(line)[0] != "score_units"]
sys.stdout.writelines(header)
per_chrom = Counter()
for line in data_lines:
    sys.stdout.write(line)
    per_chrom[line.split("\t", 1)[0]] += 1

if args.adjacent_dir is not None:
    native_regions = None
    if args.adjacent_mode == "two_pass":
        path = read_value(args.native_regions_list)
        native_regions = read_native_merge_regions(path, combined=args.merge_methylation_classes)
        empty_targets_with_labels = (set(expected_chromosomes) - per_chrom.keys()) & native_regions.keys()
        if empty_targets_with_labels:
            fail(f"native regions have no fitted intervals for {', '.join(sorted(empty_targets_with_labels, key=rank))}")
    merged_intervals = write_adjacent_outputs(args.adjacent_dir, rows, header, columns,
                                              merged_score_units, args.adjacent_max_gap_bp,
                                              args.merge_methylation_classes, native_regions)
    if args.segmentation_cpg_masks_list:
        with open_local(args.segmentation_cpg_masks_list) as handle:
            mask_paths = handle.read().splitlines()
        write_adjacent_masks(args.adjacent_dir, rows, expected_chromosomes, mask_paths,
                             Path(output_name).stem, merged_intervals)

if tsv_path:
    # methbat profile treats '#' lines as comments and reads the next line as the
    # column header, so the header must be a plain row. It reads the label from
    # cpg_label; a column named summary_label is dropped.
    if columns is None:
        fail("no '#chrom' column header in the inputs; cannot write the profile regions TSV")
    names = columns.lstrip("#").split("\t")
    names = ["cpg_label" if n == "summary_label" else n for n in names]
    with open(tsv_path, "w") as out:
        out.write("\t".join(names) + "\n")
        out.writelines(r[4] for r in rows)

print(f"merged {len(paths)} files, {sum(per_chrom.values())} rows, {len(per_chrom)} chromosomes into {out_path}", file=sys.stderr)
for chrom, count in per_chrom.items():
    print(f"  {chrom}\t{count}", file=sys.stderr)
METHBAT_CHROMOSOME_MERGE_PY

        if [[ "~{bgzip_and_index}" == "true" ]]; then
            echo "[$(date -u +%FT%TZ)] indexing ${output_name}.gz" >&2
            tabix -p bed -- "$temporary_gz"
        fi
        if ~{true="true" false="false" merge_adjacent_segments}; then
            adjacent_prefix="${output_name%.bedgraph}.~{adjacent_rule}_~{adjacent_merge_max_gap_bp}bp"
            adjacent_gz="$staging_dir/adjacent.bedgraph.gz"
            bgzip -c < "$staging_dir/adjacent.bedgraph" > "$adjacent_gz"
            if [[ "~{bgzip_and_index}" == "true" ]]; then
                tabix -p bed -- "$adjacent_gz"
                mv -- "${adjacent_gz}.tbi" "${adjacent_prefix}.bedgraph.gz.tbi"
            fi
            mv -- "$adjacent_gz" "${adjacent_prefix}.bedgraph.gz"
            mv -- "$staging_dir/adjacent.summary.tsv" "${adjacent_prefix}.summary.tsv"
            if [[ -d "$staging_dir/adjacent-cpg-masks" ]]; then
                mv -- "$staging_dir/adjacent-cpg-masks" .
                mv -- "$staging_dir/adjacent.cpg_counts.tsv.gz" "${adjacent_prefix}.cpg_counts.tsv.gz"
            fi
            echo "stage=adjacent_merge completion_time=$(date -u +%FT%TZ) outputs=${adjacent_prefix}.bedgraph.gz,${adjacent_prefix}.summary.tsv" >&2
        fi
        mv -- "$temporary_gz" "${output_name}.gz"
        if [[ "~{bgzip_and_index}" == "true" ]]; then
            mv -- "${temporary_gz}.tbi" "${output_name}.gz.tbi"
        fi
    >>>

    output {
        File merged_gz = output_name + ".gz"
        File? merged_tbi = output_name + ".gz.tbi"
        File? adjacent_bedgraph_gz = adjacent_prefix + ".bedgraph.gz"
        File? adjacent_bedgraph_tbi = adjacent_prefix + ".bedgraph.gz.tbi"
        File? adjacent_merge_summary_tsv = adjacent_prefix + ".summary.tsv"
        File? adjacent_cpg_counts_tsv_gz = adjacent_prefix + ".cpg_counts.tsv.gz"
        Array[File] adjacent_segmentation_cpg_masks = glob("adjacent-cpg-masks/*.bed.gz")
        # Missing optional outputs resolve to null, so the placeholder is never returned.
        File? regions_tsv = select_first([regions_tsv_name, "regions_tsv_not_requested"])
    }

    #########################
    RuntimeAttr default_attr = object {
        cpu_cores:          1,
        mem_gb:             4,
        disk_gb:            auto_disk_gb,
        disk_type:          "HDD",
        boot_disk_gb:       10,
        preemptible_tries:  3,
        max_retries:        0,
        docker:             "us.gcr.io/broad-dsp-lrma/hangsuunc/methylationanalysis:v2"
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:                    select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:                 select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " +  select_first([runtime_attr.disk_gb,           default_attr.disk_gb]) + " " + select_first([runtime_attr.disk_type, default_attr.disk_type])
        bootDiskSizeGb:         select_first([runtime_attr.boot_disk_gb,      default_attr.boot_disk_gb])
        preemptible:            select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:             select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:                 select_first([runtime_attr.docker,            default_attr.docker])
    }
}


task MergeChromosomeTables {
    input {
        Array[File] files
        Array[String] expected_chromosomes = []
        String output_name
        String table_type
        RuntimeAttr? runtime_attr_override
    }

    # Profile shards can compress much more than their on-disk key index.
    Int auto_disk_gb = ceil(size(files, "GB") * (if table_type == "profile" then 8 else 3)) + 10

    command <<<
        set -euo pipefail

        echo "[$(date -u +%FT%TZ)] merging chromosome TSV files"
        expected_args=()
        if (( ~{length(expected_chromosomes)} > 0 )); then
            if (( ~{length(expected_chromosomes)} != ~{length(files)} )); then
                echo "ERROR expected_chromosomes must have one entry per input file" >&2
                exit 1
            fi
            expected_args+=(--expected-chromosomes '~{write_lines(expected_chromosomes)}')
        fi
        python3 - --files '~{write_lines(files)}' --output-name '~{write_lines([output_name])}' \
            --table-type '~{write_lines([table_type])}' "${expected_args[@]}" <<'PYTHON'
import argparse
import csv
import gzip
import io
import re
import sqlite3
import sys
from contextlib import closing
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

CHROM_RANK = {str(i): i for i in range(1, 23)}
CHROM_RANK.update({"X": 23, "Y": 24, "M": 25, "MT": 25})
REGION_ID = re.compile(rb"([^:\s\x00]+):([0-9]+)-([0-9]+)")
REQUIRED_COLUMNS = {
    "profile": [b"sample_id", b"region_id"],
    "summary": [b"region_id", b"chrom", b"start", b"end"],
}


def fail(message):
    sys.exit(f"ERROR {message}")


def open_local(path):
    if re.match(r"^[A-Za-z][A-Za-z0-9+.-]*://", path):
        fail(f"localization error: unresolved cloud URI {path}")
    try:
        with open(path, "rb") as handle:
            compressed = handle.read(2) == b"\x1f\x8b"
        return gzip.open(path, "rb") if compressed else open(path, "rb")
    except OSError as error:
        fail(f"localization error: cannot read {path}: {error.strerror}")


def order(chromosome):
    bare = chromosome[3:] if chromosome.lower().startswith("chr") else chromosome
    rank = CHROM_RANK.get(bare.upper())
    return (0, rank, "") if rank is not None else (1, 0, chromosome)


def read_lines(path):
    with open_local(path) as handle:
        return handle.read().decode("utf-8").splitlines()


def read_value(path):
    values = read_lines(path)
    if len(values) != 1 or not values[0]:
        fail(f"expected one value in {path}")
    return values[0]


def parse_row(row, field_count, table_type, chromosome, path, number):
    location = f"{path}:{number}"
    if b'"' in row:
        try:
            # The producers use CSV quoting with a tab delimiter.
            decoded = row.decode("utf-8", errors="surrogateescape")
            fields = [field.encode("utf-8", errors="surrogateescape") for field in
                      next(csv.reader([decoded], delimiter="\t", strict=True))]
        except csv.Error as error:
            fail(f"{location}: invalid {table_type} row: {error}")
    else:
        fields = row.rstrip(b"\r\n").split(b"\t")
    if len(fields) != field_count:
        fail(f"{location}: expected {field_count} columns, found {len(fields)}")
    sample = None
    if table_type == "profile":
        sample, region_id = fields[:2]
        if not sample.strip():
            fail(f"{location}: sample_id is empty")
    else:
        region_id = fields[0]
    match = REGION_ID.fullmatch(region_id)
    if match is None:
        fail(f"{location}: invalid region ID {region_id!r}")
    raw_chrom, raw_start, raw_end = match.groups()
    try:
        actual_chromosome = raw_chrom.decode("utf-8")
        start, end = int(raw_start), int(raw_end)
    except ValueError:
        fail(f"{location}: invalid region ID {region_id!r}")
    if not start < end <= (1 << 63) - 1:
        fail(f"{location}: invalid region ID {region_id!r}")
    if chromosome is not None and actual_chromosome != chromosome:
        fail(f"{location}: expected chromosome {chromosome}, found {actual_chromosome} in region_id")
    if table_type == "summary":
        summary_chrom, summary_start, summary_end = fields[1:4]
        if summary_chrom != raw_chrom:
            fail(f"{location}: chrom column does not match region_id {region_id!r}")
        if (not summary_start.isdigit() or not summary_end.isdigit()
                or summary_start.lstrip(b"0") != raw_start.lstrip(b"0")
                or summary_end.lstrip(b"0") != raw_end.lstrip(b"0")):
            fail(f"{location}: coordinates do not match region_id {region_id!r}")
    return actual_chromosome, start, end, sample, region_id


def inspect_shards(paths, expected, table_type):
    required = REQUIRED_COLUMNS[table_type]
    header = None
    owners, shards = {}, []
    for path, chromosome in zip(paths, expected):
        try:
            with open_local(path) as source:
                columns = source.readline()
                first = source.readline()
        except (OSError, EOFError) as error:
            fail(f"{path}:1: cannot read {table_type} header or first row: {error}")
        fields = columns.rstrip(b"\r\n").split(b"\t")
        if fields[:len(required)] != required:
            fail(f"{path}:1: invalid {table_type} column header")
        if header is None:
            header = columns
        elif columns.rstrip(b"\r\n") != header.rstrip(b"\r\n"):
            fail(f"{path}:1: {table_type} column header differs from {paths[0]}")
        if first:
            chromosome, *_ = parse_row(first, len(fields), table_type, chromosome, path, 2)
        if chromosome is not None:
            key = order(chromosome)
            if key in owners:
                fail(f"{path}: {chromosome} passed more than once, also in {owners[key]}")
            owners[key] = path
            if first:
                shards.append((key, chromosome, path))
    return header, len(header.rstrip(b"\r\n").split(b"\t")), sorted(shards)


def copy_shard(output, path, chromosome, table_type, field_count, key_store):
    # Each database covers one shard. Compact integer keys and a fixed cache
    # keep memory bounded regardless of donor or region order.
    with closing(sqlite3.connect(key_store)) as db:
        db.execute("PRAGMA journal_mode=OFF")
        db.execute("PRAGMA synchronous=OFF")
        db.execute("PRAGMA cache_size=-65536")
        db.execute("CREATE TABLE keys (sample INTEGER, start INTEGER, end INTEGER, "
                   "PRIMARY KEY (sample, start, end)) WITHOUT ROWID")
        db.execute("CREATE TABLE samples (id INTEGER PRIMARY KEY, name BLOB NOT NULL UNIQUE)")
        insert_key = db.cursor()

        @lru_cache(maxsize=16384)
        def sample_number(sample):
            row = db.execute("SELECT id FROM samples WHERE name = ?", (sample,)).fetchone()
            if row is None:
                return db.execute("INSERT INTO samples (name) VALUES (?)", (sample,)).lastrowid
            return row[0]

        last = b"\n"
        number = 1
        try:
            with open_local(path) as source:
                source.readline()
                for number, row in enumerate(source, 2):
                    _, start, end, sample, region_id = parse_row(
                        row, field_count, table_type, chromosome, path, number
                    )
                    sample_id = 0 if sample is None else sample_number(sample)
                    try:
                        insert_key.execute("INSERT INTO keys VALUES (?, ?, ?)", (sample_id, start, end))
                    except sqlite3.IntegrityError:
                        key = (f"region_id {region_id!r}" if sample is None
                               else f"sample_id and region_id ({sample!r}, {region_id!r})")
                        fail(f"{path}:{number}: duplicate {key}")
                    output.write(row)
                    last = row[-1:]
            db.commit()
        except (OSError, EOFError, sqlite3.Error) as error:
            fail(f"{path}:{number}: cannot merge {table_type} shard: {error}")
    key_store.unlink()
    return last


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--files", required=True)
    parser.add_argument("--output-name", required=True)
    parser.add_argument("--table-type", required=True)
    parser.add_argument("--expected-chromosomes")
    args = parser.parse_args()
    table_type = read_value(args.table_type)
    if table_type not in REQUIRED_COLUMNS:
        fail(f"invalid table type {table_type!r}")
    output_path = Path(read_value(args.output_name) + ".gz")
    paths = read_lines(args.files)
    if not paths:
        fail("no input files to merge")
    if len(set(paths)) != len(paths):
        fail("same input file passed more than once")
    expected = [None] * len(paths)
    if args.expected_chromosomes:
        expected = read_lines(args.expected_chromosomes)
        if len(expected) != len(paths):
            fail("expected_chromosomes must have one entry per input file")
        if any(not chrom or any(char.isspace() for char in chrom) for chrom in expected):
            fail("expected_chromosomes must contain nonempty chromosome names without whitespace")

    header, field_count, shards = inspect_shards(paths, expected, table_type)
    with TemporaryDirectory(prefix=".methbat-tables-", dir=output_path.parent) as temporary:
        # Keep the output on the destination filesystem for atomic publication.
        scratch = Path(temporary)
        partial = scratch / output_path.name
        key_store = scratch / "keys.sqlite"
        with io.BufferedWriter(gzip.open(partial, "wb", compresslevel=1), buffer_size=1 << 20) as out:
            out.write(header.rstrip(b"\r\n") + b"\n")
            for _, chromosome, path in shards:
                print(f"merging {table_type} rows for {chromosome}", flush=True)
                if copy_shard(out, path, chromosome, table_type, field_count, key_store) != b"\n":
                    out.write(b"\n")
        partial.replace(output_path)
    print(f"merged {len(paths)} {table_type} files into {output_path}", flush=True)


main()
PYTHON
    >>>

    output {
        File merged_gz = output_name + ".gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores:          1,
        mem_gb:             4,
        disk_gb:            auto_disk_gb,
        disk_type:          "HDD",
        boot_disk_gb:       10,
        preemptible_tries:  3,
        max_retries:        0,
        docker:             "us.gcr.io/broad-dsp-lrma/hangsuunc/methylationanalysis:v2"
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:                    select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:                 select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " +  select_first([runtime_attr.disk_gb,           default_attr.disk_gb]) + " " + select_first([runtime_attr.disk_type, default_attr.disk_type])
        bootDiskSizeGb:         select_first([runtime_attr.boot_disk_gb,      default_attr.boot_disk_gb])
        preemptible:            select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:             select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:                 select_first([runtime_attr.docker,            default_attr.docker])
    }
}


struct RuntimeAttr {
    Float? mem_gb
    Int? cpu_cores
    Int? disk_gb
    String? disk_type
    Int? boot_disk_gb
    Int? preemptible_tries
    Int? max_retries
    String? docker
}

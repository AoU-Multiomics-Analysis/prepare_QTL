version 1.0

workflow MethBat_jointseg_merge {
    meta {
        description: "Merge MethBat chromosome tracks, region summaries, and sample profiles into compressed files with one column header."
    }

    input {
        # One file per chromosome, in any order. On Terra, e.g. this.chromosomes.meth_regions_bed.
        Array[File] meth_regions_beds
        Array[File] combined_methyl_bedgraphs = []
        Array[File] asm_bedgraphs = []
        Array[File] profile_beds = []
        Array[File] asm_profile_beds = []
        Array[File] region_summaries = []
        Array[File] profile_tables = []
        String prefix

        # Write a tabix index next to each compressed track or profile BED.
        Boolean bgzip_and_index = false

        RuntimeAttr? runtime_attr_override
    }

    call MergeChromosomeFiles as merge_meth_regions {
        input:
            files = meth_regions_beds,
            output_name = prefix + ".meth_regions.bed",
            regions_tsv_name = prefix + ".meth_regions.profile_regions.tsv",
            bgzip_and_index = bgzip_and_index,
            runtime_attr_override = runtime_attr_override
    }

    if (length(combined_methyl_bedgraphs) > 0) {
        call MergeChromosomeFiles as merge_combined_methyl {
            input:
                files = combined_methyl_bedgraphs,
                output_name = prefix + ".combined_methyl.bedgraph",
                bgzip_and_index = bgzip_and_index,
                runtime_attr_override = runtime_attr_override
        }
    }

    if (length(asm_bedgraphs) > 0) {
        call MergeChromosomeFiles as merge_asm {
            input:
                files = asm_bedgraphs,
                output_name = prefix + ".asm.bedgraph",
                bgzip_and_index = bgzip_and_index,
                runtime_attr_override = runtime_attr_override
        }
    }

    if (length(profile_beds) > 0) {
        call MergeChromosomeFiles as merge_profiles {
            input:
                files = profile_beds,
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
                output_name = prefix + ".region_summary.tsv",
                table_type = "summary",
                runtime_attr_override = runtime_attr_override
        }
    }

    if (length(profile_tables) > 0) {
        call MergeChromosomeTables as merge_profile_tables {
            input:
                files = profile_tables,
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

        File? asm_bedgraph_gz = merge_asm.merged_gz
        File? asm_bedgraph_tbi = merge_asm.merged_tbi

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
        String output_name
        # If set, also write a methbat profile regions TSV with this name.
        String? regions_tsv_name
        Boolean is_profile_bed = false
        Boolean bgzip_and_index
        RuntimeAttr? runtime_attr_override
    }

    Int auto_disk_gb = ceil(size(files, "GB") * 3) + 10

    command <<<
        set -euo pipefail

        output_name_list='~{write_lines([output_name])}'
        IFS= read -r output_name < "${output_name_list}"
        echo "[$(date -u +%FT%TZ)] merging chromosome files into ${output_name}.gz" >&2
        python3 - "${output_name_list}" '~{write_lines([select_first([regions_tsv_name, ""])])}' \
            '~{write_lines(files)}' '~{is_profile_bed}' <<'PYTHON' | bgzip -c > "${output_name}.gz"
import gzip
import sys
from collections import Counter
from itertools import chain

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


def read_shard(handle, path):
    header = []
    lines = enumerate(handle, 1)
    for n, line in lines:
        if line.startswith("#"):
            header.append(line)
        elif line.strip():
            return header, parse_rows(chain([(n, line)], lines), path)
    return header, iter(())


def parse_rows(lines, path):
    for n, line in lines:
        if line.startswith("#"):
            fail(f"{path}:{n}: header line after data rows")
        if not line.strip():
            continue
        fields = line.rstrip("\r\n").split("\t", 3)
        if len(fields) < 3:
            fail(f"{path}:{n}: expected at least 3 tab-separated columns")
        chrom = fields[0]
        if owner.setdefault(chrom, path) != path:
            fail(f"{chrom} appears in both {owner[chrom]} and {path}; pass each chromosome once")
        try:
            start, end = int(fields[1]), int(fields[2])
        except ValueError:
            fail(f"{path}:{n}: non-integer start/end")
        yield (rank(chrom), start, end, chrom, line.rstrip("\r\n") + "\n")


def sorted_profile_rows(path, chrom):
    with open_local(path) as handle:
        _, rows = read_shard(handle, path)
        previous = None
        for _, start, end, row_chrom, line in rows:
            if row_chrom != chrom:
                fail(f"{path}: profile BED contains more than one chromosome")
            coordinate = (start, end)
            if previous is not None and coordinate < previous:
                fail(f"{path}: profile BED is not in coordinate order")
            previous = coordinate
            yield line


out_path = read_value(sys.argv[1]) + ".gz"
tsv_path = read_value(sys.argv[2])
is_profile_bed = sys.argv[4] == "true"
with open_local(sys.argv[3]) as handle:
    paths = handle.read().splitlines()
if not paths:
    fail("no input files to merge")
repeated = sorted(path for path, count in Counter(paths).items() if count > 1)
if repeated:
    fail(f"same file passed more than once: {repeated}")

inputs, rows, owner = [], [], {}
for path in paths:
    with open_local(path) as handle:
        header, shard_rows = read_shard(handle, path)
        first = next(shard_rows, None)
        if is_profile_bed:
            columns = header_value(header, "columns")
            if columns is None or columns.split("\t")[:4] != ["#chr", "start", "end", "phenotype_id"]:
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

sys.stdout.writelines(header)
per_chrom = Counter()
for line in data_lines:
    sys.stdout.write(line)
    per_chrom[line.split("\t", 1)[0]] += 1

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
PYTHON

        if [[ "~{bgzip_and_index}" == "true" ]]; then
            echo "[$(date -u +%FT%TZ)] indexing ${output_name}.gz" >&2
            tabix -p bed -- "${output_name}.gz"
        fi
    >>>

    output {
        File merged_gz = output_name + ".gz"
        File? merged_tbi = output_name + ".gz.tbi"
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
        String output_name
        String table_type
        RuntimeAttr? runtime_attr_override
    }

    Int auto_disk_gb = ceil(size(files, "GB") * 3) + 10

    command <<<
        set -euo pipefail

        echo "[$(date -u +%FT%TZ)] merging chromosome TSV files"
        python3 - '~{write_lines(files)}' '~{write_lines([output_name])}' '~{table_type}' <<'PYTHON'
import gzip
import sys
from pathlib import Path

CHROM_RANK = {str(i): i for i in range(1, 23)}
CHROM_RANK.update({"X": 23, "Y": 24, "M": 25, "MT": 25})


def fail(message):
    sys.exit(f"ERROR {message}")


def open_local(path):
    if path.startswith("gs://"):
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


paths = Path(sys.argv[1]).read_text().splitlines()
output_names = Path(sys.argv[2]).read_text().splitlines()
table_type = sys.argv[3]
if not paths or len(output_names) != 1 or not output_names[0]:
    fail("expected input files and one output name")
if len(set(paths)) != len(paths):
    fail("same input file passed more than once")

required = {
    "profile": [b"sample_id", b"region_id"],
    "summary": [b"region_id", b"chrom", b"start", b"end"],
}[table_type]
header = None
owners = {}
shards = []
for path in paths:
    with open_local(path) as source:
        columns = source.readline().rstrip(b"\r\n")
        first = source.readline()
    if columns.split(b"\t")[:len(required)] != required:
        fail(f"invalid {table_type} column header in {path}")
    if header is None:
        header = columns
    elif columns != header:
        fail(f"{table_type} column header in {path} differs from {paths[0]}")
    if not first:
        continue  # A chromosome can have a header and no regions.

    fields = first.rstrip(b"\r\n").split(b"\t")
    if len(fields) != len(columns.split(b"\t")):
        fail(f"invalid first {table_type} row in {path}")
    region_id = fields[1] if table_type == "profile" else fields[0]
    chrom, separator, coordinates = region_id.partition(b":")
    if not chrom or not separator or not coordinates or (table_type == "summary" and chrom != fields[1]):
        fail(f"invalid region ID in {path}: {region_id!r}")
    chromosome = chrom.decode("utf-8")
    key = order(chromosome)
    if key in owners:
        fail(f"{chromosome} passed more than once: {owners[key]} and {path}")
    owners[key] = path
    shards.append((key, chromosome, path))

output_path = output_names[0] + ".gz"
with gzip.open(output_path, "wb", compresslevel=1) as output:
    output.write(header + b"\n")
    for _, chromosome, path in sorted(shards):
        print(f"merging {table_type} rows for {chromosome}", flush=True)
        with open_local(path) as source:
            source.readline()  # The merged file already has a header.
            last = b"\n"
            for chunk in iter(lambda: source.read(1024 * 1024), b""):
                output.write(chunk)
                last = chunk[-1:]
            if last != b"\n":
                output.write(b"\n")
print(f"merged {len(paths)} {table_type} files into {output_path}", flush=True)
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

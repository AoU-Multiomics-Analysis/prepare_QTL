version 1.0

workflow MethBat_jointseg_merge {
    meta {
        description: "Merge per-chromosome MethBat joint-segment outputs (from MethBat_jointseg_bychromosome.wdl) into genome-wide files with a single header."
    }

    input {
        # One file per chromosome, in any order. On Terra, e.g. this.chromosomes.meth_regions_bed.
        Array[File] meth_regions_beds
        Array[File] combined_methyl_bedgraphs = []
        Array[File] asm_bedgraphs = []
        String prefix

        # Also write a bgzipped copy with a tabix index next to each merged file.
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

    output {
        File meth_regions_bed = merge_meth_regions.merged
        # Same regions for `methbat profile --input-regions`: one plain header row
        # (chrom, start, end, cpg_label) and no '#' lines, which methbat cannot parse.
        File meth_regions_profile_tsv = select_first([merge_meth_regions.regions_tsv])
        File? meth_regions_bed_gz = merge_meth_regions.merged_gz
        File? meth_regions_bed_tbi = merge_meth_regions.merged_tbi

        File? combined_methyl_bedgraph = merge_combined_methyl.merged
        File? combined_methyl_bedgraph_gz = merge_combined_methyl.merged_gz
        File? combined_methyl_bedgraph_tbi = merge_combined_methyl.merged_tbi

        File? asm_bedgraph = merge_asm.merged
        File? asm_bedgraph_gz = merge_asm.merged_gz
        File? asm_bedgraph_tbi = merge_asm.merged_tbi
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
        Boolean bgzip_and_index
        RuntimeAttr? runtime_attr_override
    }

    Int auto_disk_gb = ceil(size(files, "GB") * 3) + 10

    command <<<
        set -euo pipefail

        output_name_list='~{write_lines([output_name])}'
        python3 - "${output_name_list}" '~{write_lines([select_first([regions_tsv_name, ""])])}' \
            '~{write_lines(files)}' <<'PYTHON'
import sys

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
        return open(path)
    except OSError as error:
        fail(f"localization error: cannot read {path}: {error.strerror}")


def read_value(list_path):
    with open_local(list_path) as handle:
        values = handle.read().splitlines()
    if len(values) != 1:
        fail(f"expected one value in {list_path}")
    return values[0]


out_path = read_value(sys.argv[1])
tsv_path = read_value(sys.argv[2])
with open_local(sys.argv[3]) as handle:
    paths = handle.read().splitlines()
if not paths:
    fail("no input files to merge")

repeated = sorted({p for p in paths if paths.count(p) > 1})
if repeated:
    fail(f"same file passed more than once: {repeated}")

inputs = []      # (first chromosome rank, path, header lines)
rows = []        # (rank, start, end, input order, line)
owner = {}       # chromosome -> file that holds it
for path in paths:
    header, first = [], None
    with open_local(path) as fh:
        for n, line in enumerate(fh, 1):
            if line.startswith("#"):
                if first is not None:
                    fail(f"{path}:{n}: header line after data rows")
                header.append(line)
                continue
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                fail(f"{path}:{n}: expected at least 3 tab-separated columns")
            chrom = fields[0]
            if owner.setdefault(chrom, path) != path:
                fail(f"{chrom} appears in both {owner[chrom]} and {path}; pass each chromosome once")
            try:
                start, end = int(fields[1]), int(fields[2])
            except ValueError:
                fail(f"{path}:{n}: non-integer start/end")
            if first is None:
                first = rank(chrom)
            rows.append((rank(chrom), start, end, len(rows), "\t".join(fields) + "\n"))
    inputs.append((first, path, header))

def header_value(lines, key):
    return next((l.rstrip("\n") for l in lines if l.startswith(key)), None)

inputs.sort(key=lambda entry: entry[0] or (2, 0, ""))
# Empty shards can have no column header. Compare headers for files with data or a schema.
with_schema = [entry for entry in inputs if entry[0] is not None or header_value(entry[2], "#chrom") is not None]
reference = with_schema[0] if with_schema else next((entry for entry in inputs if entry[2]), inputs[0])
_, reference_path, header = reference
columns = header_value(header, "#chrom")
for _, path, other in with_schema[1:]:
    if header_value(other, "#chrom") != columns:
        fail(f"column header in {path} differs from {reference_path}; are BED and bedGraph files mixed?")
versions = {header_value(h, "#methbat_version") for _, _, h in inputs}
versions.discard(None)
if len(versions) > 1:
    print(f"WARN inputs come from different methbat versions: {sorted(versions)}", file=sys.stderr)
without_schema = len(inputs) - len(with_schema)
if without_schema:
    print(f"Skipped header comparison for {without_schema} input files with no data or column header", file=sys.stderr)

rows.sort(key=lambda r: r[:4])
with open(out_path, "w") as out:
    out.writelines(header)
    out.writelines(r[4] for r in rows)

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

per_chrom = {}
for r in rows:
    chrom = r[4].split("\t", 1)[0]
    per_chrom[chrom] = per_chrom.get(chrom, 0) + 1
print(f"merged {len(paths)} files, {len(rows)} rows, {len(per_chrom)} chromosomes into {out_path}", file=sys.stderr)
for chrom, count in per_chrom.items():
    print(f"  {chrom}\t{count}", file=sys.stderr)
PYTHON

        if [[ "~{bgzip_and_index}" == "true" ]]; then
            IFS= read -r output_name < "${output_name_list}"
            bgzip -c "${output_name}" > "${output_name}.gz"
            tabix -p bed "${output_name}.gz"
        fi
    >>>

    output {
        File merged = output_name
        File? merged_gz = output_name + ".gz"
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

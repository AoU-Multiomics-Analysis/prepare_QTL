version 1.0

workflow MethBat_deconvolve_blood {
    meta {
        description: "Estimate blood cell proportions from one sample manifest and a MethBat atlas."
    }

    input {
        File sample_manifest
        File atlas_regions
        Array[String] cell_types = []
        Int memory_gb = 16
        Int preemptible_tries = 3
        String docker_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b5fc28fb07b1c007505a30194f160f2bedfee4f63966b554de1e296a1844e51f"
    }

    parameter_meta {
        sample_manifest: "TSV with columns sample_id and file_path and one sample row. Use the full gs:// URI of the combined pb-CpG-tools BED or BED.GZ."
        atlas_regions: "MethBat atlas TSV with 0-based intervals on the same reference build as the pileup."
        cell_types: "Exact atlas column names to fit. The empty default uses every atlas cell type."
        memory_gb: "Memory in GB for fitting one sample."
        preemptible_tries: "Number of preemptible attempts for the sample fit."
        docker_image: "Runtime with Python 3 and methbat-v0.17.0."
    }

    call PrepareBloodInputs {
        input:
            sample_manifest = sample_manifest,
            atlas_regions = atlas_regions,
            cell_types = cell_types,
            docker_image = docker_image
    }

    File combined_bed = PrepareBloodInputs.combined_bed_uri

    call DeconvolveBloodSample {
        input:
            sample_id = PrepareBloodInputs.sample_id,
            combined_bed = combined_bed,
            atlas_regions = PrepareBloodInputs.atlas,
            memory_gb = memory_gb,
            preemptible_tries = preemptible_tries,
            docker_image = docker_image
    }

    output {
        File cell_fractions = DeconvolveBloodSample.fractions
        File donor_estimate = DeconvolveBloodSample.estimate
        File fitted_atlas = PrepareBloodInputs.atlas
    }
}

task PrepareBloodInputs {
    input {
        File sample_manifest
        File atlas_regions
        Array[String] cell_types = []
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=prepare_blood_inputs
        printf 'stage=%s start_time=%s dimensions=samples:1 outputs=atlas.tsv,sample_id.txt,combined_bed_uri.txt\n' \
            "$stage" "$(date -u +%FT%TZ)"
        python3 - \
            --sample-manifest='~{sub("~{sample_manifest}", "'", "'\"'\"'")}' \
            --atlas-regions='~{sub("~{atlas_regions}", "'", "'\"'\"'")}' \
            --cell-types-list '~{write_lines(cell_types)}' --cell-type-count "~{length(cell_types)}" <<'PYTHON'
import argparse
import csv
import os
from pathlib import Path
import re


def local_file(value):
    path = Path(value)
    if value.startswith("gs://") or not path.is_file() or not os.access(path, os.R_OK):
        raise ValueError(f"localization error: cannot read {value}")
    return path


parser = argparse.ArgumentParser()
parser.add_argument("--sample-manifest", required=True)
parser.add_argument("--atlas-regions", required=True)
parser.add_argument("--cell-types-list", required=True)
parser.add_argument("--cell-type-count", required=True, type=int)
args = parser.parse_args()

try:
    manifest = local_file(args.sample_manifest)
    atlas = local_file(args.atlas_regions)
    with manifest.open(encoding="utf-8-sig", newline="") as source:
        rows = csv.reader(source, delimiter="\t", strict=True)
        if next(rows, []) != ["sample_id", "file_path"]:
            raise ValueError("sample manifest header must be sample_id<TAB>file_path")
        row = next(rows, [])
        if len(row) != 2 or next(rows, None) is not None:
            raise ValueError("sample manifest must contain exactly one sample row with two fields")
        sample_id, combined_bed_uri = row
        if not sample_id or sample_id != sample_id.strip() or any(
            character in sample_id for character in "\x00\r\n\t"
        ):
            raise ValueError("sample_id must be nonempty and contain no tabs, line breaks, or surrounding spaces")
        if not re.fullmatch(r"gs://[^/\s]+/[^\x00\r\n\t]+\.bed(?:\.gz)?", combined_bed_uri):
            raise ValueError("file_path must be a full gs:// URI for a combined BED or BED.GZ")

    selected = local_file(args.cell_types_list).read_text().splitlines() if args.cell_type_count else []
    if len(selected) != args.cell_type_count or len(set(selected)) != len(selected):
        raise ValueError("cell_types must list unique atlas column names with no line breaks")

    with atlas.open(encoding="utf-8-sig", newline="") as source, Path("atlas.tsv").open("w", newline="") as output:
        rows = csv.reader(source, delimiter="\t", strict=True)
        header = next(rows, [])
        if len(header) < 4 or header[0] not in {"chr", "chrom", "chromosome"} or header[1:3] != ["start", "end"]:
            raise ValueError("atlas requires chromosome, start, end, and at least one cell type")
        cell_names = header[3:]
        if len(set(header)) != len(header) or any(not name.strip() for name in cell_names) or "donor_id" in cell_names:
            raise ValueError("atlas column names must be unique and nonempty, and cannot use donor_id for a cell type")
        selected = selected or cell_names
        missing = set(selected) - set(cell_names)
        if missing:
            raise ValueError(f"cell_types missing from atlas: {', '.join(sorted(missing))}")
        indices = [0, 1, 2] + [header.index(name) for name in selected]
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(header[index] for index in indices)
        count = 0
        for row in rows:
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"atlas line {rows.line_num}: expected {len(header)} columns")
            start, end = int(row[1]), int(row[2])
            if not row[0].strip() or start < 0 or end <= start:
                raise ValueError(f"atlas line {rows.line_num}: invalid interval")
            if any(not 0 <= float(row[index]) <= 1 for index in indices[3:]):
                raise ValueError(f"atlas line {rows.line_num}: methylation fractions must be between 0 and 1")
            writer.writerow(row[index] for index in indices)
            count += 1
        if not count:
            raise ValueError("atlas has no marker regions")

    Path("sample_id.txt").write_text(sample_id + "\n", encoding="utf-8")
    Path("combined_bed_uri.txt").write_text(combined_bed_uri + "\n", encoding="utf-8")
    print(f"Prepared {count} markers for {len(selected)} cell types", flush=True)
except (OSError, ValueError, csv.Error) as error:
    parser.exit(1, f"ERROR {error}\n")
PYTHON
        printf 'stage=%s completion_time=%s dimensions=samples:1 outputs=atlas.tsv,sample_id.txt,combined_bed_uri.txt\n' \
            "$stage" "$(date -u +%FT%TZ)"
    >>>

    output {
        String sample_id = read_string("sample_id.txt")
        String combined_bed_uri = read_string("combined_bed_uri.txt")
        File atlas = "atlas.tsv"
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "2 GB"
        disks: "local-disk 10 SSD"
    }
}

task DeconvolveBloodSample {
    input {
        String sample_id
        File combined_bed
        File atlas_regions
        Int memory_gb = 16
        Int preemptible_tries = 3
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=deconvolve_blood_sample
        printf 'stage=%s start_time=%s dimensions=samples:1 outputs=cell_fractions.tsv,cell_composition.json\n' \
            "$stage" "$(date -u +%FT%TZ)"
        python3 - \
            --sample-id='~{sub(sample_id, "'", "'\"'\"'")}' \
            --combined-bed='~{sub("~{combined_bed}", "'", "'\"'\"'")}' \
            --atlas-regions='~{sub("~{atlas_regions}", "'", "'\"'\"'")}' <<'PYTHON'
import argparse
import csv
import json
from math import isclose
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def local_file(value):
    path = Path(value)
    if value.startswith("gs://") or not path.is_file() or not os.access(path, os.R_OK):
        raise ValueError(f"localization error: cannot read {value}")
    return path.resolve()


parser = argparse.ArgumentParser()
parser.add_argument("--sample-id", required=True)
parser.add_argument("--combined-bed", required=True)
parser.add_argument("--atlas-regions", required=True)
args = parser.parse_args()

try:
    atlas = local_file(args.atlas_regions)
    bed = local_file(args.combined_bed)
    with atlas.open(newline="") as handle:
        cell_types = next(csv.reader(handle, delimiter="\t"))[3:]

    estimate = Path("cell_composition.json")
    print(f"Estimating cell fractions for sample {args.sample_id}", flush=True)
    with TemporaryDirectory(prefix="input-", dir=".") as scratch:
        stem = Path(scratch) / "sample"
        with bed.open("rb") as pileup:
            suffix = ".combined.bed.gz" if pileup.read(2) == b"\x1f\x8b" else ".combined.bed"
        stem.with_suffix(suffix).symlink_to(bed)
        subprocess.run([
            "methbat-v0.17.0", "deconvolve",
            "--input-prefix", str(stem),
            "--atlas-regions", str(atlas),
            "--output-estimate", str(estimate),
        ], check=True)

    try:
        fractions = json.loads(estimate.read_text())["metrics"]["normalized_fraction"]
        if set(fractions) != set(cell_types):
            raise ValueError("cell types differ from the atlas")
        values = [fractions[cell_type] for cell_type in cell_types]
        if any(type(value) not in (int, float) or not 0 <= value <= 1 for value in values):
            raise ValueError("fractions must be numbers between zero and one")
        if not isclose(sum(values), 1, abs_tol=1e-7):
            raise ValueError("fractions do not sum to one")
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(f"invalid MethBat estimate for sample {args.sample_id}: {error}") from error

    with Path("cell_fractions.tsv").open("w", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(["donor_id", *cell_types])
        writer.writerow([args.sample_id, *values])
except (OSError, ValueError, csv.Error, subprocess.CalledProcessError) as error:
    parser.exit(1, f"ERROR {error}\n")
PYTHON
        printf 'stage=%s completion_time=%s dimensions=samples:1 outputs=cell_fractions.tsv,cell_composition.json\n' \
            "$stage" "$(date -u +%FT%TZ)"
    >>>

    output {
        File fractions = "cell_fractions.tsv"
        File estimate = "cell_composition.json"
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{ceil(size(combined_bed, 'GB')) + 15} SSD"
        preemptible: preemptible_tries
    }
}

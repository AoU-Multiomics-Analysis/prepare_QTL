version 1.0

workflow MethBat_deconvolve_blood {
    meta {
        description: "Estimate blood cell proportions from per-donor combined CpG pileups and a MethBat atlas."
    }

    input {
        Array[String]+ donor_ids
        Array[File]+ combined_beds
        File atlas_regions
        Array[String] cell_types = []
        Int samples_per_batch = 8
        Int memory_gb = 16
        Int preemptible_tries = 3
        String docker_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b5fc28fb07b1c007505a30194f160f2bedfee4f63966b554de1e296a1844e51f"
    }

    parameter_meta {
        donor_ids: "Unique donor identifiers, in the same order as combined_beds."
        combined_beds: "One per-donor combined pb-CpG-tools BED or BED.GZ, in the same order as donor_ids."
        atlas_regions: "MethBat atlas TSV with 0-based intervals on the same reference build as the pileups."
        cell_types: "Exact atlas column names to fit. The empty default uses every atlas cell type."
        samples_per_batch: "Number of donors to localize per batch. The task estimates one donor at a time."
        memory_gb: "Memory per donor batch in GB."
        docker_image: "Runtime with Python 3 and methbat-v0.17.0."
    }

    Array[Pair[String, File]] donors = zip(donor_ids, combined_beds)
    # Use a valid divisor so the setup task can report invalid batch sizes.
    Int batch_width = if samples_per_batch > 0 then samples_per_batch else 1
    Int batch_count = (length(donors) + batch_width - 1) / batch_width

    call PrepareBloodAtlas {
        input:
            atlas_regions = atlas_regions,
            cell_types = cell_types,
            donor_ids = donor_ids,
            samples_per_batch = samples_per_batch,
            docker_image = docker_image
    }

    scatter (batch in range(batch_count)) {
        Int start = batch * batch_width
        Int remaining = length(donors) - start
        Int count = if remaining < batch_width then remaining else batch_width

        scatter (offset in range(count)) {
            Int donor_index = start + offset
            Pair[String, File] donor = donors[donor_index]
            String donor_id = donor.left
            File combined_bed = donor.right
        }

        call DeconvolveBloodBatch {
            input:
                donor_ids = donor_id,
                combined_beds = combined_bed,
                atlas_regions = PrepareBloodAtlas.atlas,
                memory_gb = memory_gb,
                preemptible_tries = preemptible_tries,
                docker_image = docker_image
        }
    }

    call MergeBloodFractions {
        input:
            fraction_shards = DeconvolveBloodBatch.fractions,
            donor_ids = donor_ids,
            docker_image = docker_image
    }

    output {
        File cell_fractions = MergeBloodFractions.fractions
        Array[Array[File]] donor_estimates = DeconvolveBloodBatch.estimates
        File fitted_atlas = PrepareBloodAtlas.atlas
    }
}

task PrepareBloodAtlas {
    input {
        File atlas_regions
        Array[String] cell_types = []
        Array[String]+ donor_ids
        Int samples_per_batch = 8
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=prepare_blood_atlas
        printf 'stage=%s start_time=%s dimensions=donors:%s outputs=atlas.tsv\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{length(donor_ids)}"
        python3 - --atlas-list '~{write_lines([atlas_regions])}' \
            --cell-types-list '~{write_lines(cell_types)}' --cell-type-count "~{length(cell_types)}" \
            --donors-list '~{write_lines(donor_ids)}' --donor-count "~{length(donor_ids)}" \
            --samples-per-batch "~{samples_per_batch}" <<'PYTHON'
import argparse
import csv
from pathlib import Path


def local_file(value):
    path = Path(value)
    if value.startswith("gs://") or not path.is_file():
        raise ValueError(f"localization error: cannot read {value}")
    return path


parser = argparse.ArgumentParser()
parser.add_argument("--atlas-list", required=True)
parser.add_argument("--cell-types-list", required=True)
parser.add_argument("--cell-type-count", required=True, type=int)
parser.add_argument("--donors-list", required=True)
parser.add_argument("--donor-count", required=True, type=int)
parser.add_argument("--samples-per-batch", required=True, type=int)
args = parser.parse_args()

try:
    if args.samples_per_batch < 1:
        raise ValueError("samples_per_batch must be positive")
    donors = local_file(args.donors_list).read_text().splitlines()
    if len(donors) != args.donor_count or len(set(donors)) != len(donors):
        raise ValueError("donor IDs must be unique and contain no line breaks")
    if any(not donor.strip() or "\t" in donor for donor in donors):
        raise ValueError("donor IDs must be nonempty and contain no tabs")
    selected = local_file(args.cell_types_list).read_text().splitlines() if args.cell_type_count else []
    if len(selected) != args.cell_type_count or len(set(selected)) != len(selected):
        raise ValueError("cell_types must list unique atlas column names with no line breaks")

    atlas = local_file(local_file(args.atlas_list).read_text().rstrip("\n"))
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
    print(f"Prepared {count} markers for {len(selected)} cell types", flush=True)
except (OSError, ValueError, csv.Error) as error:
    parser.exit(1, f"ERROR {error}\n")
PYTHON
        printf 'stage=%s completion_time=%s dimensions=donors:%s outputs=atlas.tsv\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{length(donor_ids)}"
    >>>

    output {
        File atlas = "atlas.tsv"
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "2 GB"
        disks: "local-disk 10 SSD"
    }
}

task DeconvolveBloodBatch {
    input {
        Array[String] donor_ids
        Array[File] combined_beds
        File atlas_regions
        Int memory_gb = 16
        Int preemptible_tries = 3
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=deconvolve_blood_batch
        printf 'stage=%s start_time=%s dimensions=donors:%s outputs=fractions.tsv,estimates/*.json\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{length(donor_ids)}"
        python3 - --atlas-list '~{write_lines([atlas_regions])}' \
            --donors-list '~{write_lines(donor_ids)}' --beds-list '~{write_lines(combined_beds)}' <<'PYTHON'
import argparse
import csv
import json
from math import isclose
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.parse import quote


def local_file(value):
    path = Path(value)
    if value.startswith("gs://") or not path.is_file():
        raise ValueError(f"localization error: cannot read {value}")
    return path.resolve()


parser = argparse.ArgumentParser()
parser.add_argument("--atlas-list", required=True)
parser.add_argument("--donors-list", required=True)
parser.add_argument("--beds-list", required=True)
args = parser.parse_args()

try:
    atlas = local_file(local_file(args.atlas_list).read_text().rstrip("\n"))
    donors = local_file(args.donors_list).read_text().splitlines()
    bed_values = local_file(args.beds_list).read_text().splitlines()
    if not donors or len(donors) != len(bed_values):
        raise ValueError("each donor must have one combined pileup")
    beds = [local_file(value) for value in bed_values]
    with atlas.open(newline="") as handle:
        cell_types = next(csv.reader(handle, delimiter="\t"))[3:]
    estimates = Path("estimates")
    estimates.mkdir()
    with Path("fractions.tsv").open("w", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(["donor_id", *cell_types])
        for index, (donor, bed) in enumerate(zip(donors, beds), start=1):
            print(f"Estimating donor {index}/{len(donors)}", flush=True)
            estimate = estimates / f"donor-{quote(donor, safe='')}.cell_composition.json"
            with TemporaryDirectory(prefix="input-", dir=".") as scratch:
                stem = Path(scratch) / "donor"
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
                raise ValueError(f"invalid MethBat estimate for donor {donor}: {error}") from error
            writer.writerow([donor, *values])
except (OSError, ValueError, csv.Error, subprocess.CalledProcessError) as error:
    parser.exit(1, f"ERROR {error}\n")
PYTHON
        printf 'stage=%s completion_time=%s dimensions=donors:%s outputs=fractions.tsv,estimates/*.json\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{length(donor_ids)}"
    >>>

    output {
        File fractions = "fractions.tsv"
        Array[File] estimates = glob("estimates/*.json")
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{ceil(size(combined_beds, 'GB')) + 15} SSD"
        preemptible: preemptible_tries
    }
}

task MergeBloodFractions {
    input {
        Array[File] fraction_shards
        Array[String]+ donor_ids
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=merge_blood_fractions
        printf 'stage=%s start_time=%s dimensions=batches:%s,donors:%s outputs=cell_fractions.tsv\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{length(fraction_shards)}" "~{length(donor_ids)}"
        python3 - --shards-list '~{write_lines(fraction_shards)}' \
            --donors-list '~{write_lines(donor_ids)}' <<'PYTHON'
import argparse
import csv
from pathlib import Path


def local_file(value):
    path = Path(value)
    if value.startswith("gs://") or not path.is_file():
        raise ValueError(f"localization error: cannot read {value}")
    return path


parser = argparse.ArgumentParser()
parser.add_argument("--shards-list", required=True)
parser.add_argument("--donors-list", required=True)
args = parser.parse_args()

try:
    donors = local_file(args.donors_list).read_text().splitlines()
    shards = [local_file(value) for value in local_file(args.shards_list).read_text().splitlines()]
    if not shards:
        raise ValueError("no fraction batches to merge")
    header = None
    observed = 0
    with Path("cell_fractions.tsv").open("w", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        for shard in shards:
            with shard.open(newline="") as source:
                rows = csv.reader(source, delimiter="\t", strict=True)
                columns = next(rows, [])
                if header is None:
                    if len(columns) < 2 or columns[0] != "donor_id":
                        raise ValueError(f"invalid fraction table header in {shard}")
                    header = columns
                    writer.writerow(header)
                if columns != header:
                    raise ValueError(f"cell type columns differ in {shard}")
                for row in rows:
                    if len(row) != len(header) or observed == len(donors) or row[0] != donors[observed]:
                        raise ValueError(f"incomplete or out-of-order donor rows in {shard}")
                    writer.writerow(row)
                    observed += 1
        if observed != len(donors):
            raise ValueError(f"expected {len(donors)} donor rows, found {observed}")
except (OSError, ValueError, csv.Error) as error:
    parser.exit(1, f"ERROR {error}\n")
PYTHON
        printf 'stage=%s completion_time=%s dimensions=batches:%s,donors:%s outputs=cell_fractions.tsv\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{length(fraction_shards)}" "~{length(donor_ids)}"
    >>>

    output {
        File fractions = "cell_fractions.tsv"
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "2 GB"
        disks: "local-disk 10 SSD"
    }
}

"""Fit all or selected genes from one Step 3 chromosome archive."""
import argparse
import csv
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile


IDENTIFIER = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*")
INDEX = ("gene_id gene_name chromosome strand gene_start0 gene_end0 window_start0 "
         "window_end0 n_positions n_samples matrix").split()
STATS = ("gene_id status exon_basis masked_bases reference_bases overlap_bases "
         "n_eligible total_counts filtered_counts").split()


def local_path(value):
    if "://" in value:
        raise argparse.ArgumentTypeError("File localization error. Supply a local path.")
    return Path(value).absolute()


def readable(value):
    path = local_path(value)
    if not path.is_file() or not os.access(path, os.R_OK):
        raise argparse.ArgumentTypeError(f"Expected a readable local file: {path}")
    return path


def read_table(path, columns):
    rows = {}
    with path.open(encoding="utf-8", newline="") as handle:
        # Step 3 writes tab-delimited fields with literal gene symbols.
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        if reader.fieldnames != columns:
            raise ValueError(f"Unexpected Step 3 header in {path.name}")
        for row in reader:
            gene = row["gene_id"]
            if (None in row or None in row.values() or not IDENTIFIER.fullmatch(gene)
                    or gene in rows):
                raise ValueError(f"Invalid or duplicate row in {path.name} at line {reader.line_num}")
            rows[gene] = row
    return rows


def validate_inputs(args):
    samples = args.sample_order.read_text(encoding="utf-8").splitlines()
    if (not samples or len(set(samples)) != len(samples)
            or any(not IDENTIFIER.fullmatch(s) for s in samples)):
        raise ValueError("Invalid or duplicate IDs in the Step 3 sample order")
    index = read_table(args.gene_index, INDEX)
    stats = read_table(args.filter_stats, STATS)
    if {g for g, row in stats.items() if row["status"] == "kept"} != index.keys():
        raise ValueError("The kept genes in filter statistics differ from the gene index")
    if args.all_genes:
        args.gene_id = list(index)
        if not index:
            return index, stats
    missing = set(args.gene_id).difference(index)
    if missing:
        raise ValueError(f"Genes absent from the filtered index: {', '.join(sorted(missing))}")
    if len({row["chromosome"] for row in index.values()}) != 1:
        raise ValueError("Supply the index for one chromosome")
    for gene, row in index.items():
        if (row["matrix"] != gene + ".csv.gz" or not IDENTIFIER.fullmatch(row["chromosome"])
                or row["strand"] not in {"+", "-"} or int(row["n_samples"]) != len(samples)):
            raise ValueError(f"Inconsistent index entry for {gene}")
        left, right = int(row["window_start0"]), int(row["window_end0"])
        if (not 0 <= left <= int(row["gene_start0"]) < int(row["gene_end0"]) <= right
                or not 0 < int(row["n_positions"]) <= right - left):
            raise ValueError(f"Invalid matrix dimensions for {gene}")
        report = stats[gene]
        if int(row["n_positions"]) + int(report["masked_bases"]) != right - left:
            raise ValueError(f"Masked and retained positions disagree with the window for {gene}")
        eligible = int(report["n_eligible"])
        if (not 1 <= eligible <= len(samples)
                or not eligible * args.min_counts <= int(report["filtered_counts"]) <= int(report["total_counts"])):
            raise ValueError(f"Inconsistent Step 3 counts for {gene}. Check --min-counts.")
    return index, stats


def fit(args, gene, row, report, matrix, out):
    print(f"Fitting {gene} on {row['chromosome']}", flush=True)
    subprocess.run([
        "Rscript", "--vanilla", str(Path(__file__).resolve().with_name("fit_gene.R")),
        "--matrix", str(matrix), "--sample-order", str(args.sample_order),
        "--gene-id", gene, "--chromosome", row["chromosome"],
        "--window-start", row["window_start0"], "--window-end", row["window_end0"],
        "--n-positions", row["n_positions"], "--n-samples", row["n_samples"],
        "--n-eligible", report["n_eligible"], "--filtered-counts", report["filtered_counts"],
        "--min-counts", str(args.min_counts), "--k", str(args.k), "--seed", str(args.seed),
        "--out-dir", str(out),
    ], check=True)
    for suffix in (".rds", ".usage.tsv"):
        output = out / (gene + suffix)
        if not output.is_file() or not output.stat().st_size:
            raise ValueError(f"Missing or empty fit result: {output.name}")


def run(args):
    out = args.out_dir
    if os.path.lexists(out):
        raise ValueError(f"Output already exists: {out}")
    index, stats = validate_inputs(args)
    selected = set(args.gene_id)
    if len({g.casefold() for g in selected}) != len(selected):
        raise ValueError("Selected gene names would collide on disk")
    print(f"dimensions={len(selected)}_genes k={args.k} min_counts={args.min_counts}", flush=True)
    remaining = {row["matrix"]: gene for gene, row in index.items()}
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".torino-") as tmp:
        results = Path(tmp) / "results"
        results.mkdir(mode=0o700)
        matrix = Path(tmp) / "matrix.csv.gz"
        with tarfile.open(args.matrix_archive, "r|") as archive:
            for member in archive:
                gene = remaining.pop(member.name, None)
                if gene is None or not member.isfile() or not member.size:
                    raise ValueError(f"Unexpected, duplicate or invalid archive member: {member.name!r}")
                if gene in selected:
                    # Copy every gzip member unchanged. Never use a TAR path on disk.
                    with archive.extractfile(member) as src, matrix.open("xb") as dst:
                        shutil.copyfileobj(src, dst, length=1024 * 1024)
                    fit(args, gene, index[gene], stats[gene], matrix, results)
                    matrix.unlink()
        if remaining:
            raise ValueError(f"Archive missing {len(remaining)} indexed matrices")
        if os.path.lexists(out):
            raise ValueError(f"Output already exists: {out}")
        results.rename(out)
    print(f"Finished {len(selected)} genes. Results in {out}", flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("matrix-archive", "gene-index", "filter-stats", "sample-order"):
        parser.add_argument("--" + field, type=readable, required=True)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--gene-id", action="append", help="Repeat for each retained gene")
    selection.add_argument("--gene-list", type=readable)
    selection.add_argument("--all-genes", action="store_true")
    parser.add_argument("--gene-count", type=int)
    for field in ("min-counts", "k", "seed"):
        parser.add_argument("--" + field, type=int, required=True)
    parser.add_argument("--out-dir", type=local_path, required=True)
    args = parser.parse_args(argv)
    if args.min_counts < 1 or args.k < 1 or args.seed < 0:
        parser.error("Set --min-counts and --k above zero and --seed to zero or above")
    if args.gene_list:
        args.gene_id = args.gene_list.read_text(encoding="utf-8").splitlines()
        if not args.gene_count or args.gene_count != len(args.gene_id):
            parser.error("Empty or malformed gene selection")
    elif args.gene_count is not None:
        parser.error("--gene-count requires --gene-list")
    if args.gene_id and (any(not IDENTIFIER.fullmatch(g) for g in args.gene_id)
                         or len(set(args.gene_id)) != len(args.gene_id)):
        parser.error("Select distinct, valid Step 3 gene IDs")
    try:
        run(args)
    except (OSError, ValueError, csv.Error, tarfile.TarError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

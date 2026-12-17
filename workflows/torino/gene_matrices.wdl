version 1.0

import "prepare_genes.wdl" as reference

workflow TorinoGeneMatrices {
    input {
        Array[String]+ sample_ids
        Array[File] bigwigs = []
        Array[File] coverage_summaries = []
        Array[File] gene_rows = []
        Array[String]+ chromosomes
        File? gtf
        File? gene_table
        Array[String]+ gene_biotypes = ["protein_coding", "lncRNA"]
        Int flank_bp = 50
        Int genes_per_batch = 64
        Int memory_gb = 8
        Int extra_disk_gb = 50
        Int preemptible_attempts = 1
    }

    # Only basenames are metadata. The planner never opens the coverage files.
    Array[File] tracks = flatten([bigwigs, gene_rows])
    scatter (track in tracks) {
        String track_name = basename(track)
    }
    call PlanMatrices {
        input:
            sample_ids = sample_ids,
            track_names = track_name,
            coverage_summaries = coverage_summaries,
            chromosomes = chromosomes,
            bigwig_count = length(bigwigs),
            reference_count = length(select_all([gtf, gene_table]))
    }

    if (defined(gtf)) {
        call reference.PrepareGenes {
            input:
                gtf = select_first([gtf]),
                chromosomes = chromosomes,
                gene_biotypes = gene_biotypes
        }
    }
    File annotation = select_first([gene_table, PrepareGenes.gene_table])

    scatter (i in range(length(chromosomes))) {
        # Keep the original File values. Only this chromosome's tracks localize.
        scatter (j in PlanMatrices.track_indices[i]) {
            File selected_track = tracks[j]
        }
        call BuildGeneMatrices {
            input:
                chromosome = chromosomes[i],
                tracks = selected_track,
                sample_list = PlanMatrices.sample_list,
                gene_table = annotation,
                flank_bp = flank_bp,
                genes_per_batch = genes_per_batch,
                memory_gb = memory_gb,
                extra_disk_gb = extra_disk_gb,
                preemptible_attempts = preemptible_attempts
        }
    }

    output {
        Array[File] matrix_archives = BuildGeneMatrices.archive
        Array[File] gene_indexes = BuildGeneMatrices.gene_index
        File sample_order = PlanMatrices.sample_list
    }

    parameter_meta {
        bigwigs: "Flat list of SAMPLE.bw or SAMPLE.CHROMOSOME.bw files. Omit when using gene_rows."
        coverage_summaries: "One SAMPLE.coverage.tsv from the sample workflow per sample when using bigwigs. Omit when using gene_rows."
        gene_rows: "Flat list of SAMPLE.CHROMOSOME.rows.zip files. Omit when using bigwigs."
        gene_table: "Shared genes.tsv from TorinoPrepareGenes. Supply exactly one of gene_table and gtf."
        sample_ids: "Unique sample IDs in the desired matrix row order."
        chromosomes: "Unique reference names matching the annotation and coverage files."
        gtf: "GTF or gzip-compressed GTF with gene features for the same genome assembly."
        gene_biotypes: "Exact GTF biotypes to include. Use * alone for all genes. An existing gene_table already sets the selection."
        genes_per_batch: "Number of gene CSVs to write concurrently per chromosome."
    }
}

task PlanMatrices {
    input {
        Array[String] sample_ids
        Array[String] track_names
        Array[File] coverage_summaries
        Array[String] chromosomes
        Int bigwig_count
        Int reference_count
    }

    command <<<
        set -euo pipefail
        echo "stage=PlanMatrices start_time=$(date -u +%FT%TZ)"
        python3 - \
            --bigwig-count ~{bigwig_count} --reference-count ~{reference_count} \
            --samples '~{write_lines(sample_ids)}' --sample-count ~{length(sample_ids)} \
            --tracks '~{write_lines(track_names)}' --track-count ~{length(track_names)} \
            --summaries '~{write_lines(coverage_summaries)}' --summary-count ~{length(coverage_summaries)} \
            --chromosomes '~{write_lines(chromosomes)}' --chromosome-count ~{length(chromosomes)} <<'PY'
        import argparse
        import csv
        import json
        import os
        from pathlib import Path
        import re

        def readable(value):
            path = Path(value)
            if "://" in value or not path.is_file() or not os.access(path, os.R_OK):
                raise SystemExit(f"localization error: expected a readable local file: {value}")
            return path

        def names(path, count, label):
            rows = path.read_text().splitlines()
            if not rows or len(rows) != count or len(set(rows)) != count:
                raise SystemExit(f"Expected {count} unique, nonempty {label} values")
            for row in rows:
                if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", row):
                    raise SystemExit(f"Invalid {label}: {row!r}")
            return rows

        def coverage_owners(paths, samples):
            expected = set(samples)
            owners = {}
            for path in paths:
                with path.open(newline="") as handle:
                    reader = csv.reader(handle, delimiter="\t")
                    if next(reader, None) != ["sample_id", "chromosome", "filename", "bases", "read_ends"]:
                        raise SystemExit(f"Invalid coverage summary header in {path.name}")
                    owner = None
                    for row in reader:
                        if len(row) != 5:
                            raise SystemExit(f"Invalid coverage summary row in {path.name}")
                        sample, scope, name, _, _ = row
                        if owner is None:
                            owner = sample
                        if sample != owner or sample not in expected:
                            raise SystemExit(f"Coverage summary {path.name} has unexpected sample {sample}")
                        filename = sample + ".bw" if scope == "*" else f"{sample}.{scope}.bw"
                        if not scope or name != filename:
                            raise SystemExit(f"Coverage summary {path.name} has inconsistent filename {name}")
                        if name in owners:
                            raise SystemExit(f"Duplicate coverage summary entry for {name}")
                        owners[name] = (sample, scope)
                    if owner is None:
                        raise SystemExit(f"Empty coverage summary {path.name}")
                    expected.remove(owner)
            return owners

        parser = argparse.ArgumentParser()
        parser.add_argument("--bigwig-count", type=int, required=True)
        parser.add_argument("--reference-count", type=int, required=True)
        parser.add_argument("--summaries", type=readable, required=True)
        parser.add_argument("--summary-count", type=int, required=True)
        for key in ("sample", "track", "chromosome"):
            parser.add_argument("--" + key + "s", type=readable, required=True)
            parser.add_argument("--" + key + "-count", type=int, required=True)
        args = parser.parse_args()
        if args.reference_count != 1:
            raise SystemExit("Supply exactly one of gene_table and gtf")
        if not args.track_count or args.bigwig_count not in (0, args.track_count):
            raise SystemExit("Supply exactly one nonempty list of bigwigs or gene_rows")
        samples = names(args.samples, args.sample_count, "sample ID")
        chroms = names(args.chromosomes, args.chromosome_count, "chromosome")
        tracks = names(args.tracks, args.track_count, "coverage filename")
        if args.bigwig_count:
            paths = args.summaries.read_text().splitlines()
            if len(paths) != args.summary_count or args.summary_count != len(samples):
                raise SystemExit("Supply one File per sample in coverage_summaries when using bigwigs")
            if len(set(paths)) != len(paths):
                raise SystemExit("Duplicate coverage summary file")
            owners = coverage_owners([readable(p) for p in paths], samples)
            lookup = {}
            for i, name in enumerate(tracks):
                if name not in owners:
                    raise SystemExit(f"Coverage summary missing for {name}")
                lookup[owners[name]] = i
        else:
            if args.summary_count:
                raise SystemExit("Omit coverage_summaries when using gene_rows")
            lookup = {name: i for i, name in enumerate(tracks)}

        indices = []
        for chrom in chroms:
            row = []
            for sample in samples:
                candidates = ([(sample, "*"), (sample, chrom)] if args.bigwig_count
                              else [f"{sample}.{chrom}.rows.zip"])
                matches = [lookup[key] for key in candidates if key in lookup]
                if len(matches) != 1:
                    raise SystemExit(f"Expected one track for {sample} on {chrom}, found {len(matches)}")
                row.append(matches[0])
            indices.append(row)

        Path("samples.txt").write_text("\n".join(samples) + "\n")
        # Structured matrix of input ordinals, never file paths.
        with open("indices.json", "w") as out:
            json.dump(indices, out, separators=(",", ":"))
        print(f"dimensions={len(samples)}_samples,{len(chroms)}_chromosomes,{len(tracks)}_files")
        PY
        echo "stage=PlanMatrices completion_time=$(date -u +%FT%TZ) outputs=samples.txt,indices.json"
    >>>

    output {
        File sample_list = "samples.txt"
        Array[Array[Int]] track_indices = read_json("indices.json")
    }

    runtime {
        docker: "quay.io/biocontainers/wizardeye@sha256:004c0ed789eb9623c1b38980898f85c0012bbf1b04072055502b2cb2f624a502"
        cpu: 1
        memory: "4 GB"
        disks: "local-disk 10 SSD"
    }
}

task BuildGeneMatrices {
    input {
        String chromosome
        Array[File] tracks
        File sample_list
        File gene_table
        Int flank_bp
        Int genes_per_batch
        Int memory_gb
        Int extra_disk_gb
        Int preemptible_attempts
    }

    command <<<
        set -euo pipefail
        echo "stage=BuildGeneMatrices start_time=$(date -u +%FT%TZ)"
        python3 - \
            --chromosome '~{sub(chromosome, "'", "'\"'\"'")}' \
            --tracks '~{write_lines(tracks)}' \
            --sample-list '~{sub(sample_list, "'", "'\"'\"'")}' \
            --gene-table '~{sub(gene_table, "'", "'\"'\"'")}' \
            --flank-bp ~{flank_bp} --genes-per-batch ~{genes_per_batch} <<'PY'
        import argparse
        from contextlib import ExitStack
        import gzip
        import hashlib
        import os
        from pathlib import Path
        import re
        import tarfile
        import tempfile
        import zipfile
        import pyBigWig

        def readable(value):
            path = Path(value)
            if "://" in value or not path.is_file() or not os.access(path, os.R_OK):
                raise SystemExit(f"localization error: expected a readable local file: {value}")
            return path

        def write_row(out, bw, sample, chrom, start, end):
            # Expand only the intersecting runs. Missing coverage is not an observed zero.
            row = bytearray(sample.encode())
            cursor = start
            for lo, hi, value in bw.intervals(chrom, start, end) or ():
                lo, hi = max(start, lo), min(end, hi)
                if lo != cursor or value < 0 or not value.is_integer():
                    raise SystemExit(f"Missing or invalid raw count for {sample} at {chrom}:{cursor}")
                row.extend((b"," + str(int(value)).encode()) * (hi - lo))
                cursor = hi
            if cursor != end:
                raise SystemExit(f"Incomplete coverage for {sample} at {chrom}:{cursor}")
            row.append(10)
            out.write(row)

        def check_archive(path, sample, chrom, flank, digest, expected):
            with zipfile.ZipFile(path) as z:
                if len(z.filelist) != len(expected) or set(z.namelist()) != expected:
                    raise SystemExit(f"Missing, unexpected or duplicate gene rows in {path.name}")
                version, owner, ref, size, padding, signature = z.read("metadata.tsv").decode().rstrip("\n").split("\t")
                if (version, owner, ref, padding, signature) != ("v1", sample, chrom, str(flank), digest):
                    raise SystemExit(f"Sample, chromosome, gene table or flank mismatch in {path.name}")
                return int(size)

        def copy_row(out, z, sample, gid, width):
            row = z.read(gid + ".csv")
            prefix = sample.encode() + b","
            if (not row.startswith(prefix) or not row.endswith(b"\n") or row.endswith(b",\n")
                    or row.count(b",") != width or b",," in row
                    or row[len(prefix):-1].translate(None, b"0123456789,")):
                raise SystemExit(f"Invalid sample ID, count or row width for {sample} in {gid}")
            out.write(row)

        parser = argparse.ArgumentParser()
        parser.add_argument("--chromosome", required=True)
        parser.add_argument("--tracks", type=readable, required=True)
        parser.add_argument("--sample-list", type=readable, required=True)
        parser.add_argument("--gene-table", type=readable, required=True)
        parser.add_argument("--flank-bp", type=int, required=True)
        parser.add_argument("--genes-per-batch", type=int, required=True)
        args = parser.parse_args()
        chrom = args.chromosome
        if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", chrom):
            raise SystemExit("Invalid chromosome")
        if args.flank_bp < 0 or args.genes_per_batch < 1:
            raise SystemExit("flank_bp must be nonnegative and genes_per_batch must be positive")
        samples = args.sample_list.read_text().splitlines()
        paths = [readable(line) for line in args.tracks.read_text().splitlines()]
        if not samples or len(paths) != len(samples) or len(set(samples)) != len(samples):
            raise SystemExit("Expected one coverage file per unique sample ID")
        selected = []
        digest = hashlib.sha256()
        expected = {"metadata.tsv"}
        for line in args.gene_table.read_text().splitlines():
            ref, start, end, gid, symbol, strand = line.split("\t")
            if ref != chrom:
                continue
            if (not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", gid) or gid + ".csv" in expected
                    or strand not in ("+", "-") or not 0 <= int(start) < int(end)):
                raise SystemExit(f"Invalid or duplicate gene {gid} on {chrom}")
            digest.update((line + "\n").encode())
            expected.add(gid + ".csv")
            selected.append((gid, symbol, strand, int(start), int(end)))
        if not selected:
            raise SystemExit(f"No genes on {chrom}")

        use_rows = paths[0].name.endswith(".rows.zip")
        print("Checking gene row archives" if use_rows else "Checking bigWigs", flush=True)
        length = None
        for sample, path in zip(samples, paths):
            if use_rows and path.name == f"{sample}.{chrom}.rows.zip":
                size = check_archive(path, sample, chrom, args.flank_bp, digest.hexdigest(), expected)
            elif not use_rows and path.name in (sample + ".bw", f"{sample}.{chrom}.bw"):
                with pyBigWig.open(str(path)) as bw:
                    if path.name == f"{sample}.{chrom}.bw" and set(bw.chroms()) != {chrom}:
                        raise SystemExit(f"Expected only {chrom} in split track {path.name}")
                    size = bw.chroms(chrom)
            else:
                raise SystemExit(f"Unexpected track for {sample} on {chrom}: {path.name}")
            if not size or size < 1 or (length is not None and size != length):
                raise SystemExit(f"Missing or inconsistent {chrom} length in {path.name}")
            length = size

        genes = []
        for gid, symbol, strand, start, end in selected:
            if end > length:
                raise SystemExit(f"Gene {gid} exceeds the length of {chrom}")
            left = max(0, start - args.flank_bp)
            right = min(length, end + args.flank_bp)
            genes.append((gid, symbol, strand, start, end, left, right))
        print(f"dimensions={chrom},{len(samples)}_samples,{len(genes)}_genes", flush=True)

        # Bound open files by gene batch size. Open only one sample at a time.
        with tarfile.open(chrom + ".matrices.tar", "w") as archive, open(chrom + ".genes.tsv", "w") as index:
            print("gene_id", "gene_name", "chromosome", "strand", "gene_start0", "gene_end0",
                  "window_start0", "window_end0", "n_positions", "n_samples", "matrix", sep="\t", file=index)
            label = chrom if chrom.startswith("chr") else "chr" + chrom
            for offset in range(0, len(genes), args.genes_per_batch):
                batch = genes[offset:offset + args.genes_per_batch]
                print(f"{chrom}: writing genes {offset + 1}-{offset + len(batch)}", flush=True)
                with tempfile.TemporaryDirectory(dir=".") as tmp:
                    with ExitStack() as stack:
                        writers = []
                        for gid, _, _, _, _, left, right in batch:
                            path = Path(tmp) / (gid + ".csv.gz")
                            out = stack.enter_context(gzip.GzipFile(path, "wb", compresslevel=1, mtime=0))
                            out.write(b"Sample_ID")
                            for first in range(left, right, 16384):
                                out.write("".join(f",{label}:{p}" for p in range(first, min(first+16384, right))).encode())
                            out.write(b"\n")
                            writers.append((out, gid, left, right))
                        for sample, path in zip(samples, paths):
                            if use_rows:
                                with zipfile.ZipFile(path) as z:
                                    for out, gid, left, right in writers:
                                        copy_row(out, z, sample, gid, right - left)
                            else:
                                with pyBigWig.open(str(path)) as bw:
                                    for out, gid, left, right in writers:
                                        write_row(out, bw, sample, chrom, left, right)
                    for gid, symbol, strand, start, end, left, right in batch:
                        name = gid + ".csv.gz"
                        path = Path(tmp) / name
                        info = tarfile.TarInfo(name)
                        info.size = path.stat().st_size
                        with path.open("rb") as stream:
                            archive.addfile(info, stream)
                        print(gid, symbol, chrom, strand, start, end, left, right, right-left,
                              len(samples), name, sep="\t", file=index)
        print(f"outputs={chrom}.matrices.tar,{chrom}.genes.tsv")
        PY
        echo "stage=BuildGeneMatrices completion_time=$(date -u +%FT%TZ)"
    >>>

    output {
        File archive = "~{chromosome}.matrices.tar"
        File gene_index = "~{chromosome}.genes.tsv"
    }

    runtime {
        docker: "quay.io/biocontainers/wizardeye@sha256:004c0ed789eb9623c1b38980898f85c0012bbf1b04072055502b2cb2f624a502"
        cpu: 1
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{ceil(size(tracks, 'GB') + size(gene_table, 'GB')) + extra_disk_gb} SSD"
        preemptible: preemptible_attempts
    }
}

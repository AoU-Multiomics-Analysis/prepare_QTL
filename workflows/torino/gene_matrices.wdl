version 1.0

import "factorization.wdl" as Factor

workflow TorinoGeneMatrices {
    input {
        File manifest
        File gene_table
        File filter_plan
        Int min_counts
        Float min_samples_pct
        Array[String]? chromosomes
        Int flank_bp = 50
        Int samples_per_batch = 100
        Int genes_per_batch = 64
        Int genes_per_archive = 50
        Int? factorization_k
        String? factorization_image
        Int factorization_memory_gb = 16
        Int factorization_extra_disk_gb = 20
        Int memory_gb = 8
        Int extra_disk_gb = 50
        Int preemptible_attempts = 1
    }

    call ReadManifest { input: manifest = manifest }

    # Manifest paths are metadata until we declare them as Files here.
    # Each task receives only the Files it must open. Chunk order does not determine sample order.
    scatter (track_chunk in ReadManifest.track_chunks) {
        Array[Array[String]] fields = transpose(read_tsv(track_chunk))
        Array[File] chunk_tracks = fields[0]  # !FileCoercion
        Array[String] chunk_names = fields[1]
    }
    scatter (summary_chunk in ReadManifest.summary_chunks) {
        Array[File] chunk_summaries = read_lines(summary_chunk)  # !FileCoercion
    }
    Array[File] tracks = flatten(chunk_tracks)
    Array[File] coverage_summaries = flatten(chunk_summaries)
    # Resolve optional inputs before the nested scatter for Cromwell.
    Int fit_k = select_first([factorization_k, 0])
    String fit_image = select_first([factorization_image, ""])

    call PlanMatrices {
        input:
            sample_ids = ReadManifest.sample_ids,
            gene_table = gene_table,
            min_counts = min_counts,
            min_samples_pct = min_samples_pct,
            samples_per_batch = samples_per_batch,
            genes_per_archive = genes_per_archive,
            factorization_k = factorization_k,
            factorization_image = fit_image,
            track_names = flatten(chunk_names),
            coverage_summaries = coverage_summaries,
            chromosomes = chromosomes,
            bigwig_count = if length(coverage_summaries) > 0 then length(tracks) else 0
    }

    scatter (i in range(length(PlanMatrices.selected_chromosomes))) {
        String chromosome = PlanMatrices.selected_chromosomes[i]
        Array[Array[Int]] batches = PlanMatrices.track_indices[i]
        scatter (b in range(length(batches))) {
            # Each worker receives only the tracks for its chromosome and sample slice.
            scatter (j in batches[b]) {
                File selected_track = tracks[j]
            }
            call BuildGeneMatrices {
                input:
                    chromosome = chromosome,
                    tracks = selected_track,
                    bigwig_profile = PlanMatrices.bigwig_profile,
                    sample_list = PlanMatrices.sample_list,
                    batch_index = b,
                    samples_per_batch = samples_per_batch,
                    gene_table = gene_table,
                    filter_plan = filter_plan,
                    min_counts = min_counts,
                    flank_bp = flank_bp,
                    genes_per_batch = genes_per_batch,
                    memory_gb = memory_gb,
                    extra_disk_gb = extra_disk_gb,
                    preemptible_attempts = preemptible_attempts
            }
        }
        # Apply the cohort threshold after all batches, even for a single batch.
        call MergeGeneMatrices {
            input:
                chromosome = chromosome,
                blocks = BuildGeneMatrices.archive,
                gene_index = BuildGeneMatrices.gene_index[0],
                min_counts = min_counts,
                required_samples = PlanMatrices.required_samples,
                genes_per_archive = genes_per_archive,
                sample_list = PlanMatrices.sample_list,
                samples_per_batch = samples_per_batch,
                genes_per_batch = genes_per_batch,
                memory_gb = memory_gb,
                extra_disk_gb = extra_disk_gb,
                preemptible_attempts = preemptible_attempts
        }

        # Each glob uses the same fixed-width batch prefix. The task checks the
        # index and counts against the TAR before it accepts a batch.
        scatter (a in range(if fit_k > 0 then length(MergeGeneMatrices.archives) else 0)) {
            call Factor.FactorizeGenes {
                input:
                    matrix_archive = MergeGeneMatrices.archives[a],
                    gene_index = MergeGeneMatrices.indexes[a],
                    filter_stats = MergeGeneMatrices.batch_stats[a],
                    sample_order = PlanMatrices.sample_list,
                    min_counts = min_counts,
                    k = fit_k,
                    output_prefix = basename(MergeGeneMatrices.archives[a], ".filtered_matrices.tar") + ".",
                    memory_gb = factorization_memory_gb,
                    extra_disk_gb = factorization_extra_disk_gb,
                    docker_image = fit_image
            }
        }
    }

    output {
        Array[File] matrix_archives = flatten(MergeGeneMatrices.archives)
        Array[File] gene_indexes = flatten(MergeGeneMatrices.indexes)
        Array[File] batch_filter_stats = flatten(MergeGeneMatrices.batch_stats)
        Array[File] fit_archives = flatten(FactorizeGenes.fits)
        File sample_order = PlanMatrices.sample_list
        Array[File] coverage_settings = MergeGeneMatrices.coverage_settings
        Array[File] filter_stats = MergeGeneMatrices.stats
        Array[File] excluded_genes = MergeGeneMatrices.excluded
        Array[File] masked_regions = MergeGeneMatrices.masked
    }

    parameter_meta {
        manifest: "Terra TSV with an entity ID or sample_id and Step 2 gene_rows. Alternatively supply summary with bigwig (pooled) or strand_bigwigs (paired tracks)."
        gene_table: "Use the existing genes.tsv from TorinoPrepareGenes. Use the same table as the row archives and filter plan."
        chromosomes: "Omit to process all chromosomes in gene table order. Supply unique names from the table in the desired output order to select a subset."
        filter_plan: "Use TorinoPrepareFilters.filter_plan with the same gene table and flank. Step 3 may use a subset of the expression cohort."
        min_counts: "Positive minimum per gene and sample after masking. Use the number of 5′ ends for five_prime or the sum of per-base depths for depth."
        min_samples_pct: "Percentage of manifest samples that must reach min_counts. Enter 3 for 3%. The required count rounds up across all batches."
        samples_per_batch: "Maximum number of samples per chromosome batch."
        genes_per_batch: "Maximum number of CSVs to stage at once inside a build or merge task."
        genes_per_archive: "Maximum retained genes in one matrix archive and in one optional fit job."
        factorization_k: "Omit to stop after aggregation. Set a positive factor count to fit each output batch."
        factorization_image: "Required with factorization_k. Use the full Torino factorization image reference with its SHA-256 digest."
        factorization_memory_gb: "Memory in GB for each fit job."
        factorization_extra_disk_gb: "Additional disk space in GB for each fit job."
    }
}

task ReadManifest {
    input {
        File manifest
    }

    command <<<
        set -euo pipefail
        echo "stage=ReadManifest start_time=$(date -u +%FT%TZ)"
        python3 - --manifest '~{sub(manifest, "'", "'\"'\"'")}' <<'PY'
        import argparse
        import csv
        import gzip
        import json
        import os
        from pathlib import Path
        import re

        parser = argparse.ArgumentParser()
        parser.add_argument("--manifest", required=True)
        source = parser.parse_args().manifest
        path = Path(source)
        if "://" in source or not path.is_file() or not os.access(path, os.R_OK):
            raise SystemExit(f"localization error: expected a readable local manifest: {source}")

        def fail(message):
            raise SystemExit(f"Invalid manifest: {message}")

        def files(value, field, line):
            # A File is a scalar. A Terra Array[File] is a JSON array inside a TSV cell.
            if value.startswith("["):
                try:
                    values = json.loads(value)
                except json.JSONDecodeError:
                    fail(f"row {line}: expected a JSON array in {field}")
            else:
                values = [value]
            if not values or (field == "summary" and len(values) != 1):
                fail(f"row {line}: missing or ambiguous {field}")
            for uri in values:
                if (not isinstance(uri, str) or not uri.isprintable() or uri != uri.strip()
                        or not (re.fullmatch(r"gs://[^/\s]+/.+", uri) or Path(uri).is_absolute())):
                    fail(f"row {line}: expected a gs:// path or absolute local path in {field}")
                yield uri

        # Bound each workflow read independently of cohort size. Keep the name with its URI.
        def write_chunks(prefix, suffix, records):
            chunk = []
            size = 0
            number = 0
            for record in records:
                width = len(record.encode())
                if chunk and size + width > 512 * 1024:
                    Path(f"{prefix}-{number:06d}.{suffix}").write_text("".join(chunk))
                    number += 1
                    chunk = []
                    size = 0
                chunk.append(record)
                size += width
            if chunk:
                Path(f"{prefix}-{number:06d}.{suffix}").write_text("".join(chunk))

        samples = set()
        tracks = []
        summaries = []
        valid = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*")
        with path.open("rb") as handle:
            compressed = handle.read(2) == b"\x1f\x8b"
        csv.field_size_limit(16 * 1024 * 1024)
        with (gzip.open if compressed else open)(path, "rt", encoding="utf-8-sig", newline="") as handle, \
                open("manifest.samples.txt", "w") as order:
            reader = csv.DictReader(handle, delimiter="\t", strict=True)
            header = reader.fieldnames
            if not header or "" in header or len(set(header)) != len(header):
                fail("expected a TSV header with unique, nonempty column names")
            ids = [key for key in header if key.startswith("entity:") and key.endswith("_id")]
            if not ids:
                ids = [key for key in ("v9_samples_id", "sample_id") if key in header]
            if len(ids) != 1:
                fail("supply one Terra entity ID column, v9_samples_id or sample_id")
            use_rows = "gene_rows" in header
            if not use_rows and ("summary" not in header or not {"bigwig", "strand_bigwigs"}.intersection(header)):
                fail("supply gene_rows or a bigwig/strand_bigwigs column with summary")
            print(f"Reading {'gene rows' if use_rows else 'bigWigs'} in {ids[0]} order", flush=True)
            for row in reader:
                line = reader.line_num
                if None in row or None in row.values():
                    fail(f"row {line}: column count differs from the header")
                sample = row[ids[0]]
                if not valid.fullmatch(sample) or sample in samples:
                    fail(f"row {line}: invalid or duplicate sample ID")
                samples.add(sample)
                print(sample, file=order)
                field = "gene_rows"
                if not use_rows:
                    fields = [k for k in ("bigwig", "strand_bigwigs") if row.get(k) not in (None, "", "[]")]
                    if len(fields) != 1:
                        fail(f"row {line}: supply exactly one of bigwig or strand_bigwigs")
                    field = fields[0]
                for uri in files(row[field], field, line):
                    name = uri.rsplit("/", 1)[-1]
                    suffix = name[len(sample):]
                    pattern = r"\.[A-Za-z0-9_][A-Za-z0-9_.-]*\.rows\.zip" if field == "gene_rows" else r"(?:\.[A-Za-z0-9_][A-Za-z0-9_.-]*)?\.bw"
                    if not name.startswith(sample) or not re.fullmatch(pattern, suffix):
                        fail(f"row {line}: {field} filename does not match {sample}")
                    tracks.append(f"{uri}\t{name}\n")
                if field != "gene_rows":
                    summary, = files(row["summary"], "summary", line)
                    if summary.rsplit("/", 1)[-1] != sample + ".coverage.tsv":
                        fail(f"row {line}: summary filename does not match {sample}")
                    summaries.append(summary + "\n")
        if not samples:
            fail("no sample rows")
        write_chunks("tracks", "tsv", tracks)
        write_chunks("summaries", "txt", summaries)
        print(f"dimensions={len(samples)}_samples,{len(tracks)}_tracks,{len(summaries)}_summaries")
        PY
        echo "stage=ReadManifest completion_time=$(date -u +%FT%TZ) outputs=manifest.samples.txt,tracks-*.tsv,summaries-*.txt"
    >>>

    output {
        Array[String] sample_ids = read_lines("manifest.samples.txt")
        Array[File] track_chunks = glob("tracks-*.tsv")
        Array[File] summary_chunks = glob("summaries-*.txt")
    }

    runtime {
        docker: "quay.io/biocontainers/wizardeye@sha256:004c0ed789eb9623c1b38980898f85c0012bbf1b04072055502b2cb2f624a502"
        cpu: 1
        memory: "4 GB"
        disks: "local-disk 10 SSD"
    }
}

task PlanMatrices {
    input {
        Array[String] sample_ids
        File gene_table
        Int min_counts
        Float min_samples_pct
        Int samples_per_batch = 100
        Int genes_per_archive = 50
        Int? factorization_k
        String factorization_image = ""
        Array[String] track_names
        Array[File] coverage_summaries
        Array[String]? chromosomes
        Int bigwig_count
    }

    command <<<
        set -euo pipefail
        echo "stage=PlanMatrices start_time=$(date -u +%FT%TZ)"
        args=(--genes-per-archive ~{genes_per_archive})
        image='~{sub(factorization_image, "'", "'\"'\"'")}'
        if [[ -n "$image" ]]; then
            args+=(--factorization-image "$image")
        fi
        python3 - "${args[@]}" \
            ~{if defined(factorization_k) then "--factorization-k " + select_first([factorization_k]) else ""} \
            --bigwig-count ~{bigwig_count} \
            --gene-table '~{sub(gene_table, "'", "'\"'\"'")}' \
            --min-counts ~{min_counts} --min-samples-pct ~{min_samples_pct} \
            --samples-per-batch ~{samples_per_batch} \
            --samples '~{write_lines(sample_ids)}' --sample-count ~{length(sample_ids)} \
            --tracks '~{write_lines(track_names)}' --track-count ~{length(track_names)} \
            --summaries '~{write_lines(coverage_summaries)}' --summary-count ~{length(coverage_summaries)} \
            --chromosomes '~{write_lines(select_first([chromosomes, []]))}' \
            ~{if defined(chromosomes) then "--chromosome-count " + length(select_first([chromosomes])) else ""} <<'PY'
        import argparse
        import csv
        from decimal import Decimal
        import json
        import math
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

        def select_chromosomes(table, selection, count):
            available = {}
            with table.open() as handle:
                for number, line in enumerate(handle, 1):
                    fields = line.rstrip("\r\n").split("\t")
                    if len(fields) != 6 or not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", fields[0]):
                        raise SystemExit(f"Invalid gene table record at line {number}")
                    available[fields[0]] = None
            if not available:
                raise SystemExit("Empty gene table")
            if count is None:
                return list(available)
            requested = names(selection, count, "chromosome")
            for chrom in requested:
                if chrom not in available:
                    raise SystemExit(f"Chromosome {chrom} is absent from the gene table")
            return requested

        def coverage_owners(paths, samples):
            expected = set(samples)
            owners = {}
            profiles = set()
            old_header = ["sample_id", "chromosome", "filename", "bases", "read_ends"]
            new_header = old_header[:4] + ["counts", "coverage_mode", "strandedness",
                                           "remove_secondary", "remove_supplementary", "strand"]
            for path in paths:
                with path.open(newline="") as handle:
                    reader = csv.reader(handle, delimiter="\t")
                    header = next(reader, None)
                    if header not in (old_header, new_header):
                        raise SystemExit(f"Invalid coverage summary header in {path.name}")
                    owner = None
                    for row in reader:
                        if len(row) != len(header):
                            raise SystemExit(f"Invalid coverage summary row in {path.name}")
                        sample, scope, name = row[:3]
                        if owner is None:
                            owner = sample
                        if sample != owner or sample not in expected:
                            raise SystemExit(f"Coverage summary {path.name} has unexpected sample {sample}")
                        if header == old_header:
                            profiles.add("five_prime:unstranded:false:false")
                            filename = sample + ".bw" if scope == "*" else f"{sample}.{scope}.bw"
                            strand = "."
                        else:
                            mode, library, secondary, supplementary, strand = row[5:]
                            if (scope != "*" or mode not in ("five_prime", "depth")
                                    or library not in ("unstranded", "rf", "fr")
                                    or any(x not in ("true", "false") for x in (secondary, supplementary))
                                    or strand not in ((".",) if library == "unstranded" else ("+", "-"))):
                                raise SystemExit(f"Invalid coverage settings in {path.name}")
                            profiles.add(":".join(row[5:9]))
                            filename = sample + {".": "", "+": ".plus", "-": ".minus"}[strand] + ".bw"
                        if not scope or name != filename:
                            raise SystemExit(f"Coverage summary {path.name} has inconsistent filename {name}")
                        if name in owners:
                            raise SystemExit(f"Duplicate coverage summary entry for {name}")
                        owners[name] = (sample, scope, strand)
                    if owner is None:
                        raise SystemExit(f"Empty coverage summary {path.name}")
                    expected.remove(owner)
            if len(profiles) != 1:
                raise SystemExit("Mixed coverage settings in bigWig summaries")
            return owners, profiles.pop()

        parser = argparse.ArgumentParser()
        parser.add_argument("--genes-per-archive", type=int, required=True)
        parser.add_argument("--factorization-k", type=int)
        parser.add_argument("--factorization-image")
        parser.add_argument("--bigwig-count", type=int, required=True)
        parser.add_argument("--gene-table", type=readable, required=True)
        parser.add_argument("--chromosomes", type=readable, required=True)
        parser.add_argument("--chromosome-count", type=int)
        parser.add_argument("--min-counts", type=int, required=True)
        parser.add_argument("--min-samples-pct", type=Decimal, required=True)
        parser.add_argument("--samples-per-batch", type=int, required=True)
        parser.add_argument("--summaries", type=readable, required=True)
        parser.add_argument("--summary-count", type=int, required=True)
        for key in ("sample", "track"):
            parser.add_argument("--" + key + "s", type=readable, required=True)
            parser.add_argument("--" + key + "-count", type=int, required=True)
        args = parser.parse_args()
        if args.genes_per_archive < 1:
            raise SystemExit("genes_per_archive must be positive")
        if args.factorization_k is not None and args.factorization_k < 1:
            raise SystemExit("factorization_k must be positive")
        if args.factorization_k is not None and not re.fullmatch(
                r"[a-z0-9][a-z0-9._:/-]*@sha256:[0-9a-f]{64}", args.factorization_image or ""):
            raise SystemExit("Set factorization_image to the full Torino image reference with its SHA-256 digest")
        if args.samples_per_batch < 1:
            raise SystemExit("samples_per_batch must be positive")
        if not args.track_count or args.bigwig_count not in (0, args.track_count):
            raise SystemExit("Supply exactly one nonempty list of bigwigs or gene_rows")
        samples = names(args.samples, args.sample_count, "sample ID")
        # Resolve the percentage once for the full matrix run, before splitting into batches.
        pct = args.min_samples_pct
        if args.min_counts < 1 or not pct.is_finite() or not 0 < pct <= 100:
            raise SystemExit("Set min_counts > 0 and 0 < min_samples_pct <= 100")
        required_samples = math.ceil(pct * len(samples) / 100)
        print(f"Require >= {args.min_counts} counts after masking in >= {required_samples} "
              f"of {len(samples)} matrix samples ({pct}%)", flush=True)
        chroms = select_chromosomes(args.gene_table, args.chromosomes, args.chromosome_count)
        print("Selected chromosomes: " + ", ".join(chroms), flush=True)
        tracks = names(args.tracks, args.track_count, "coverage filename")
        if args.bigwig_count:
            paths = args.summaries.read_text().splitlines()
            if len(paths) != args.summary_count or args.summary_count != len(samples):
                raise SystemExit("Supply one File per sample in coverage_summaries when using bigwigs")
            if len(set(paths)) != len(paths):
                raise SystemExit("Duplicate coverage summary file")
            owners, profile = coverage_owners([readable(p) for p in paths], samples)
            lookup = {}
            for i, name in enumerate(tracks):
                if name not in owners:
                    raise SystemExit(f"Coverage summary missing for {name}")
                lookup[owners[name]] = i
        else:
            if args.summary_count:
                raise SystemExit("Omit coverage_summaries when using gene_rows")
            lookup = {name: i for i, name in enumerate(tracks)}
            profile = "rows"

        Path("bigwig_profile.txt").write_text(profile + "\n")
        strands = ["+", "-"] if args.bigwig_count and profile.split(":")[1] != "unstranded" else ["."]
        indices = []
        for chrom in chroms:
            row = []
            for sample in samples:
                for strand in strands:
                    candidates = ([(sample, "*", strand), (sample, chrom, strand)] if args.bigwig_count
                                  else [f"{sample}.{chrom}.rows.zip"])
                    matches = [lookup[key] for key in candidates if key in lookup]
                    if len(matches) != 1:
                        raise SystemExit(f"Expected one track for {sample} on {chrom} strand {strand}, found {len(matches)}")
                    row.append(matches[0])
            step = args.samples_per_batch * len(strands)
            indices.append([row[n:n + step] for n in range(0, len(row), step)])

        Path("samples.txt").write_text("\n".join(samples) + "\n")
        Path("chromosomes.txt").write_text("\n".join(chroms) + "\n")
        Path("required_samples.txt").write_text(f"{required_samples}\n")
        # Input ordinals grouped by chromosome, batch and sample. No paths.
        with open("indices.json", "w") as out:
            json.dump(indices, out, separators=(",", ":"))
        print(f"dimensions={len(samples)}_samples,{len(chroms)}_chromosomes,{len(tracks)}_files")
        print(f"Planned {len(indices[0])} sample batches per chromosome")
        PY
        echo "stage=PlanMatrices completion_time=$(date -u +%FT%TZ) outputs=samples.txt,chromosomes.txt,required_samples.txt,indices.json,bigwig_profile.txt"
    >>>

    output {
        File sample_list = "samples.txt"
        String bigwig_profile = read_string("bigwig_profile.txt")
        Array[String] selected_chromosomes = read_lines("chromosomes.txt")
        Int required_samples = read_int("required_samples.txt")
        Array[Array[Array[Int]]] track_indices = read_json("indices.json")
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
        String bigwig_profile = "five_prime:unstranded:false:false"
        File sample_list
        Int batch_index = 0
        Int samples_per_batch = 100
        File gene_table
        File filter_plan
        Int min_counts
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
            --bigwig-profile '~{sub(bigwig_profile, "'", "'\"'\"'")}' \
            --filter-plan '~{sub(filter_plan, "'", "'\"'\"'")}' \
            --min-counts ~{min_counts} \
            --sample-list '~{sub(sample_list, "'", "'\"'\"'")}' \
            --batch-index ~{batch_index} --samples-per-batch ~{samples_per_batch} \
            --gene-table '~{sub(gene_table, "'", "'\"'\"'")}' \
            --flank-bp ~{flank_bp} --genes-per-batch ~{genes_per_batch} <<'PY'
        import argparse
        from contextlib import ExitStack
        import gzip
        import hashlib
        import json
        import os
        from pathlib import Path
        import re
        import tempfile
        import zipfile
        import pyBigWig

        def readable(value):
            path = Path(value)
            if "://" in value or not path.is_file() or not os.access(path, os.R_OK):
                raise SystemExit(f"localization error: expected a readable local file: {value}")
            return path

        def bigwig_row(bw, sample, chrom, start, end):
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
            return row

        def check_archive(path, sample, chrom, flank, digest, expected):
            with zipfile.ZipFile(path) as z:
                if len(z.filelist) != len(expected) or set(z.namelist()) != expected:
                    raise SystemExit(f"Missing, unexpected or duplicate gene rows in {path.name}")
                version, owner, ref, size, padding, signature, *settings = z.read("metadata.tsv").decode().rstrip("\n").split("\t")
                if (owner, ref, padding, signature) != (sample, chrom, str(flank), digest):
                    raise SystemExit(f"Sample, chromosome, gene table or flank mismatch in {path.name}")
                if version == "v1" and not settings:
                    return int(size), "five_prime:unstranded:false:false"
                if version != "v2" or len(settings) != 4:
                    raise SystemExit(f"Invalid coverage metadata in {path.name}")
                return int(size), ":".join(settings)

        def saved_row(z, sample, gid, width):
            row = z.read(gid + ".csv")
            prefix = sample.encode() + b","
            if (not row.startswith(prefix) or not row.endswith(b"\n") or row.endswith(b",\n")
                    or row.count(b",") != width or b",," in row
                    or row[len(prefix):-1].translate(None, b"0123456789,")):
                raise SystemExit(f"Invalid sample ID, count or row width for {sample} in {gid}")
            return row

        def load_plan(path, chrom, cohort, flank, digest, selected):
            with zipfile.ZipFile(path) as z:
                manifest = json.loads(z.read("manifest.json"))
                stranded = manifest.get("stranded", False)
                if (type(stranded) is not bool or manifest["version"] != (2 if stranded else 1)
                        or manifest["flank_bp"] != flank
                        or manifest["gene_table_sha256"].get(chrom) != digest):
                    raise SystemExit(f"Incompatible filter plan for {chrom}. Check flank and gene table.")
                ids = manifest.get("sample_ids")
                if (manifest.get("sample_scope", "cohort") != "cohort" or not isinstance(ids, list) or not ids
                        or any(not isinstance(s, str) or not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", s)
                               for s in ids) or len(set(ids)) != len(ids)):
                    raise SystemExit("Invalid sample IDs in filter plan. Regenerate the plan with gene_tpm.")
                missing = set(cohort).difference(ids)
                if missing:
                    raise SystemExit(f"{len(missing)} Step 3 samples are absent from the filter plan")
                print(f"Using {len(cohort)} matrix samples from {len(ids)} filter plan samples")
                rules = json.loads(z.read(chrom + ".json"))
            if set(rules) != {row[0] for row in selected}:
                raise SystemExit(f"Missing or extra genes in filter plan for {chrom}")
            return rules, stranded

        def retained_spans(rule, left, right, end_with_flank):
            # The plan uses genomic coordinates. Only the track knows the chromosome end.
            cursor = left
            spans, clipped = [], []
            for lo, hi in rule["mask"]:
                if not cursor <= lo < hi <= end_with_flank:
                    raise SystemExit("Invalid or overlapping mask intervals in filter plan")
                if cursor < min(lo, right):
                    spans.append((cursor, min(lo, right)))
                if lo < right:
                    clipped.append([lo, min(hi, right)])
                cursor = hi
            if cursor < right:
                spans.append((cursor, right))
            rule["mask"] = clipped
            return spans

        nonzero = re.compile(rb"[1-9][0-9]*")

        def apply_mask(row, sample, left, spans, masked, totals, minimum):
            counts = row[len(sample) + 1:-1]
            before = after = sum(map(int, nonzero.findall(counts)))
            if masked:
                fields = counts.split(b",")
                kept = b",".join(b",".join(fields[a-left:b-left]) for a, b in spans)
                after = sum(map(int, nonzero.findall(kept)))
                row = sample.encode() + b"," + kept + b"\n"
            totals[0] += before
            totals[1] += after
            totals[2] += int(after >= minimum)
            return row

        parser = argparse.ArgumentParser()
        parser.add_argument("--chromosome", required=True)
        parser.add_argument("--tracks", type=readable, required=True)
        parser.add_argument("--bigwig-profile", required=True)
        parser.add_argument("--filter-plan", type=readable, required=True)
        parser.add_argument("--min-counts", type=int, required=True)
        parser.add_argument("--sample-list", type=readable, required=True)
        parser.add_argument("--batch-index", type=int, required=True)
        parser.add_argument("--samples-per-batch", type=int, required=True)
        parser.add_argument("--gene-table", type=readable, required=True)
        parser.add_argument("--flank-bp", type=int, required=True)
        parser.add_argument("--genes-per-batch", type=int, required=True)
        args = parser.parse_args()
        chrom = args.chromosome
        if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", chrom):
            raise SystemExit("Invalid chromosome")
        if args.flank_bp < 0 or args.genes_per_batch < 1:
            raise SystemExit("flank_bp must be nonnegative and genes_per_batch must be positive")
        cohort = args.sample_list.read_text().splitlines()
        if args.batch_index < 0 or args.samples_per_batch < 1:
            raise SystemExit("Invalid sample batch")
        first_sample = args.batch_index * args.samples_per_batch
        samples = cohort[first_sample:first_sample + args.samples_per_batch]
        if args.min_counts < 1:
            raise SystemExit("min_counts must be positive")
        paths = [readable(line) for line in args.tracks.read_text().splitlines()]
        use_rows = bool(paths) and paths[0].name.endswith(".rows.zip")
        per_sample = 1 if use_rows or ":unstranded:" in args.bigwig_profile else 2
        if not samples or len(paths) != per_sample * len(samples) or len(set(cohort)) != len(cohort):
            raise SystemExit("Expected one coverage file per unique sample ID")
        print(f"{chrom}: samples {first_sample + 1}-{first_sample + len(samples)} of {len(cohort)}", flush=True)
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

        # Keep the full gene table for ZIP validation, even for excluded targets.
        rules, stranded = load_plan(args.filter_plan, chrom, cohort, args.flank_bp, digest.hexdigest(), selected)
        print(f"Applying masks before counting samples with >= {args.min_counts} counts", flush=True)
        print("Checking gene row archives" if use_rows else "Checking bigWigs", flush=True)
        length = None
        profile = None
        sources = {}
        for i, path in enumerate(paths):
            sample = samples[i // per_sample]
            side = ("+", "-")[i % 2] if per_sample == 2 else "."
            if use_rows:
                if path.name != f"{sample}.{chrom}.rows.zip":
                    raise SystemExit(f"Unexpected track for {sample} on {chrom}: {path.name}")
                size, settings = check_archive(path, sample, chrom, args.flank_bp, digest.hexdigest(), expected)
            else:
                settings = args.bigwig_profile
                names = (sample + ".bw", f"{sample}.{chrom}.bw")
                if per_sample == 2:
                    names = (sample + (".plus.bw" if side == "+" else ".minus.bw"),)
                if path.name not in names:
                    raise SystemExit(f"Unexpected track for {sample} on {chrom}: {path.name}")
                with pyBigWig.open(str(path)) as bw:
                    if per_sample == 1 and path.name == f"{sample}.{chrom}.bw" and set(bw.chroms()) != {chrom}:
                        raise SystemExit(f"Expected only {chrom} in split track {path.name}")
                    size = bw.chroms(chrom)
            if not re.fullmatch(r"(five_prime|depth):(unstranded|rf|fr):(true|false):(true|false)", settings):
                raise SystemExit(f"Invalid coverage settings in {path.name}")
            if profile is not None and profile != settings:
                raise SystemExit(f"Mixed coverage settings in sample batch at {path.name}")
            profile = settings
            if stranded != (settings.split(":")[1] != "unstranded"):
                raise SystemExit(f"Strand setting mismatch for {path.name}. Check stranded in TorinoPrepareFilters.")
            sources.setdefault(sample, {})[side] = path
            if not size or size < 1 or (length is not None and size != length):
                raise SystemExit(f"Missing or inconsistent {chrom} length in {path.name}")
            length = size
        print(f"coverage_profile={profile}", flush=True)

        genes = []
        spans = {}
        totals = {}
        for gid, symbol, strand, start, end in selected:
            if end > length:
                raise SystemExit(f"Gene {gid} exceeds the length of {chrom}")
            left = max(0, start - args.flank_bp)
            right = min(length, end + args.flank_bp)
            rule = rules[gid]
            spans[gid] = retained_spans(rule, left, right, end + args.flank_bp)
            if rule["status"] in ("not_protein_coding", "no_principal_exons", "excessive_overlap"):
                continue
            if rule["status"] != "candidate" or not spans[gid]:
                raise SystemExit(f"Invalid candidate in filter plan for {gid}")
            totals[gid] = [0, 0, 0]
            genes.append((gid, symbol, strand, start, end, left, right))
        print(f"dimensions={chrom},{len(samples)}_samples,{len(genes)}_genes", flush=True)

        # Bound open files by gene batch size. Open only one sample at a time.
        # ZIP stores gzip members without recompressing them and checks their CRC on read.
        target = f"{chrom}.batch-{args.batch_index}.matrices.zip"
        index_path = Path(chrom + ".genes.tsv")
        with zipfile.ZipFile(target, "w") as archive, index_path.open("w") as index:
            print("gene_id", "gene_name", "chromosome", "strand", "gene_start0", "gene_end0",
                  "window_start0", "window_end0", "n_positions", "n_samples", "matrix", sep="\t", file=index)
            label = chrom if chrom.startswith("chr") else "chr" + chrom
            for offset in range(0, len(genes), args.genes_per_batch):
                batch = genes[offset:offset + args.genes_per_batch]
                print(f"{chrom}: writing genes {offset + 1}-{offset + len(batch)}", flush=True)
                with tempfile.TemporaryDirectory(dir=".") as tmp:
                    with ExitStack() as stack:
                        writers = []
                        for gid, _, strand, _, _, left, right in batch:
                            path = Path(tmp) / (gid + ".csv.gz")
                            out = stack.enter_context(gzip.GzipFile(path, "wb", compresslevel=1, mtime=0))
                            if args.batch_index == 0:
                                out.write(b"Sample_ID")
                                for lo, hi in spans[gid]:
                                    for first in range(lo, hi, 16384):
                                        out.write("".join(f",{label}:{p}" for p in range(first, min(first+16384, hi))).encode())
                                out.write(b"\n")
                            writers.append((out, gid, strand if per_sample == 2 else ".", left, right))
                        for sample, files in sources.items():
                            with ExitStack() as opened:
                                handles = {k: opened.enter_context(zipfile.ZipFile(p) if use_rows else pyBigWig.open(str(p)))
                                           for k, p in files.items()}
                                for out, gid, side, left, right in writers:
                                    source = handles[side]
                                    row = (saved_row(source, sample, gid, right - left) if use_rows else
                                           bigwig_row(source, sample, chrom, left, right))
                                    row = apply_mask(row, sample, left, spans[gid], rules[gid]["mask"],
                                                     totals[gid], args.min_counts)
                                    out.write(row)
                    for gid, symbol, strand, start, end, left, right in batch:
                        name = gid + ".csv.gz"
                        path = Path(tmp) / name
                        archive.write(path, name)
                        width = sum(b-a for a, b in spans[gid])
                        print(gid, symbol, chrom, strand, start, end, left, right, width,
                              len(cohort), name, sep="\t", file=index)
            # Report counts for the final merge. Never drop a gene on a batch-local sample count.
            report = dict(min_counts=args.min_counts, rules=rules, counts=totals, coverage_profile=profile)
            archive.writestr("filter.json", json.dumps(report, separators=(",", ":")),
                             compress_type=zipfile.ZIP_DEFLATED)
            index.flush()
            signature = hashlib.sha256(index_path.read_bytes()).hexdigest()
            meta = f"v1\t{chrom}\t{length}\t{args.flank_bp}\t{signature}\t{args.batch_index}\n"
            archive.writestr("metadata.tsv", meta + "\n".join(samples) + "\n")
        print(f"outputs={target},{index_path}")
        PY
        echo "stage=BuildGeneMatrices completion_time=$(date -u +%FT%TZ)"
    >>>

    output {
        File archive = "~{chromosome}.batch-~{batch_index}.matrices.zip"
        File gene_index = "~{chromosome}.genes.tsv"
    }

    runtime {
        docker: "quay.io/biocontainers/wizardeye@sha256:004c0ed789eb9623c1b38980898f85c0012bbf1b04072055502b2cb2f624a502"
        cpu: 1
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{ceil(size(tracks, 'GB') + size(gene_table, 'GB') + size(filter_plan, 'GB')) + extra_disk_gb} SSD"
        preemptible: preemptible_attempts
    }
}

task MergeGeneMatrices {
    input {
        String chromosome
        Int min_counts
        Int required_samples
        Array[File] blocks
        File sample_list
        File gene_index
        Int genes_per_archive = 50
        Int samples_per_batch
        Int genes_per_batch
        Int memory_gb
        Int extra_disk_gb
        Int preemptible_attempts
    }

    command <<<
        set -euo pipefail
        echo "stage=MergeGeneMatrices start_time=$(date -u +%FT%TZ)"
        python3 - \
            --chromosome '~{sub(chromosome, "'", "'\"'\"'")}' \
            --genes-per-archive ~{genes_per_archive} \
            --blocks '~{write_lines(blocks)}' \
            --min-counts ~{min_counts} --required-samples ~{required_samples} \
            --sample-list '~{sub(sample_list, "'", "'\"'\"'")}' \
            --gene-index '~{sub(gene_index, "'", "'\"'\"'")}' \
            --samples-per-batch ~{samples_per_batch} --genes-per-batch ~{genes_per_batch} <<'PY'
        import argparse
        import csv
        import gzip
        import hashlib
        import json
        import os
        from pathlib import Path
        import re
        import shutil
        import tarfile
        import tempfile
        import zipfile

        def readable(value):
            path = Path(value)
            if "://" in value or not path.is_file() or not os.access(path, os.R_OK):
                raise SystemExit(f"localization error: expected a readable local file: {value}")
            return path

        parser = argparse.ArgumentParser()
        parser.add_argument("--chromosome", required=True)
        parser.add_argument("--genes-per-archive", type=int, required=True)
        parser.add_argument("--blocks", type=readable, required=True)
        parser.add_argument("--min-counts", type=int, required=True)
        parser.add_argument("--required-samples", type=int, required=True)
        parser.add_argument("--gene-index", type=readable, required=True)
        parser.add_argument("--sample-list", type=readable, required=True)
        parser.add_argument("--samples-per-batch", type=int, required=True)
        parser.add_argument("--genes-per-batch", type=int, required=True)
        args = parser.parse_args()
        chrom = args.chromosome
        step = args.samples_per_batch
        if args.genes_per_archive < 1:
            raise SystemExit("genes_per_archive must be positive")
        if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", chrom) or min(step, args.genes_per_batch) < 1:
            raise SystemExit("Invalid chromosome or batch size")
        samples = args.sample_list.read_text().splitlines()
        blocks = [readable(line) for line in args.blocks.read_text().splitlines()]
        if (not samples or len(set(samples)) != len(samples)
                or len(blocks) != len(range(0, len(samples), step))):
            raise SystemExit(f"Wrong number of sample blocks or duplicate sample IDs on {chrom}")
        if args.min_counts < 1 or not 1 <= args.required_samples <= len(samples):
            raise SystemExit("Invalid count threshold or required sample count from PlanMatrices")

        # Every block describes the same full cohort index, including the last short block.
        signature = hashlib.sha256(args.gene_index.read_bytes()).hexdigest()
        rows = {}
        with args.gene_index.open() as index:
            reader = csv.DictReader(index, delimiter="\t", quoting=csv.QUOTE_NONE)
            header = reader.fieldnames
            for row in reader:
                name = row["matrix"]
                if (row["chromosome"] != chrom or int(row["n_samples"]) != len(samples)
                        or not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", row["gene_id"])
                        or row["gene_id"] in rows or name != row["gene_id"] + ".csv.gz"):
                    raise SystemExit(f"Invalid gene index on {chrom}")
                rows[row["gene_id"]] = row
        if not header:
            raise SystemExit(f"Missing gene index header on {chrom}")
        names = [row["matrix"] for row in rows.values()]
        expected = names + ["filter.json", "metadata.tsv"]

        reference = None
        rules = None
        profile = None
        totals = {gid: [0, 0, 0] for gid in rows}
        for b, path in enumerate(blocks):
            with zipfile.ZipFile(path) as block:
                if block.namelist() != expected:
                    raise SystemExit(f"Missing, unexpected or out-of-order genes in {path.name}")
                meta, *ids = block.read("metadata.tsv").decode().splitlines()
                version, ref, length, flank, digest, batch = meta.split("\t")
                if reference is None:
                    reference = (length, flank)
                if (version != "v1" or ref != chrom or (length, flank) != reference
                        or digest != signature or batch != str(b) or ids != samples[b*step:(b+1)*step]):
                    raise SystemExit(f"Incompatible or out-of-order sample block {b} on {chrom}")
                report = json.loads(block.read("filter.json"))
                if profile is not None and report["coverage_profile"] != profile:
                    raise SystemExit(f"Mixed coverage settings in sample block {b} on {chrom}")
                profile = report["coverage_profile"]
                if rules is None:
                    rules = report["rules"]
                    if {gid for gid, r in rules.items() if r["status"] == "candidate"} != set(rows):
                        raise SystemExit("Filter candidates disagree with the gene index")
                if (report["rules"] != rules or report["min_counts"] != args.min_counts
                        or report["counts"].keys() != rows.keys()):
                    raise SystemExit(f"Inconsistent filter metadata in block {b}")
                for gid, counts in report["counts"].items():
                    before, after, eligible = counts
                    if (any(type(n) is not int for n in counts) or not 0 <= eligible <= len(ids)
                            or not eligible * args.min_counts <= after <= before):
                        raise SystemExit(f"Invalid counts for {gid} in block {b}")
                    for i, value in enumerate(counts):
                        totals[gid][i] += value
        print(f"dimensions={chrom},{len(blocks)}_blocks,{len(samples)}_samples,{len(names)}_genes", flush=True)

        print(f"coverage_profile={profile}")
        with open(chrom + ".coverage_settings.tsv", "w") as settings:
            print("chromosome", "coverage_mode", "strandedness", "remove_secondary",
                  "remove_supplementary", "min_counts", sep="\t", file=settings)
            print(chrom, *profile.split(":"), args.min_counts, sep="\t", file=settings)
        print(f"Keeping genes with >= {args.min_counts} counts in >= {args.required_samples} "
              f"of {len(samples)} samples after masking")
        kept = {}
        stats_header = ("gene_id", "status", "exon_basis", "masked_bases", "reference_bases",
                        "overlap_bases", "n_eligible", "total_counts", "filtered_counts")
        with open(chrom + ".filter_stats.tsv", "w") as stats, \
                open(chrom + ".excluded_genes.tsv", "w") as excluded, \
                gzip.open(chrom + ".masked_regions.bed.gz", "wt") as bed:
            print("gene_id", "reason", sep="\t", file=excluded)
            print(*stats_header, sep="\t", file=stats)
            for gid, rule in rules.items():
                status = rule["status"]
                if status in ("not_protein_coding", "no_principal_exons"):
                    report = (gid, status, *(["NA"] * 7))
                else:
                    masked = sum(hi-lo for lo, hi in rule["mask"])
                    for lo, hi in rule["mask"]:
                        print(chrom, lo, hi, gid, sep="\t", file=bed)
                    before = after = eligible = "NA"
                    if status == "candidate":
                        before, after, eligible = totals[gid]
                        status = "kept" if eligible >= args.required_samples else "too_few_samples"
                    report = (gid, status, "appris_principal", masked, rule["reference_bases"],
                              rule["overlap_bases"], eligible, before, after)
                print(*report, sep="\t", file=stats)
                if status == "kept":
                    kept[gid] = report
                else:
                    print(gid, status, sep="\t", file=excluded)
        print(f"Retained {len(kept)} of {len(rules)} genes on {chrom}", flush=True)

        # A gzip stream can contain successive members. Only block 0 has a CSV header.
        # Stage a bounded group at a time, independently of the final archive size.
        def append_group(archive, group):
            names = [rows[gid]["matrix"] for gid in group]
            with tempfile.TemporaryDirectory(dir=".") as tmp:
                for path in blocks:
                    with zipfile.ZipFile(path) as block:
                        for name in names:
                            with block.open(name) as src, (Path(tmp) / name).open("ab") as dst:
                                shutil.copyfileobj(src, dst, length=1024 * 1024)
                for name in names:
                    path = Path(tmp) / name
                    info = tarfile.TarInfo(name)
                    info.size = path.stat().st_size
                    with path.open("rb") as stream:
                        archive.addfile(info, stream)

        # Write each matrix once, directly to the batch that will consume it.
        genes = list(kept)
        limit = args.genes_per_archive
        for number, start in enumerate(range(0, len(genes), limit), 1):
            batch = genes[start:start + limit]
            prefix = chrom if len(genes) <= limit else f"{chrom}.batch-{number:06d}"
            print(f"outputs={prefix}.filtered_matrices.tar genes={len(batch)}", flush=True)
            with open(prefix + ".filtered.genes.tsv", "w") as index, \
                    open(prefix + ".batch_stats.tsv", "w") as batch_stats, \
                    tarfile.open(prefix + ".filtered_matrices.tar", "w") as archive:
                print(*header, sep="\t", file=index)
                print(*stats_header, sep="\t", file=batch_stats)
                for gid in batch:
                    print(*(rows[gid][key] for key in header), sep="\t", file=index)
                    print(*kept[gid], sep="\t", file=batch_stats)
                for offset in range(0, len(batch), args.genes_per_batch):
                    append_group(archive, batch[offset:offset + args.genes_per_batch])
        print(f"outputs={chrom}.filter_stats.tsv,{chrom}.excluded_genes.tsv,{chrom}.masked_regions.bed.gz")
        PY
        echo "stage=MergeGeneMatrices completion_time=$(date -u +%FT%TZ)"
    >>>

    output {
        Array[File] archives = glob("*.filtered_matrices.tar")
        Array[File] indexes = glob("*.filtered.genes.tsv")
        Array[File] batch_stats = glob("*.batch_stats.tsv")
        File coverage_settings = "~{chromosome}.coverage_settings.tsv"
        File stats = "~{chromosome}.filter_stats.tsv"
        File excluded = "~{chromosome}.excluded_genes.tsv"
        File masked = "~{chromosome}.masked_regions.bed.gz"
    }

    runtime {
        docker: "quay.io/biocontainers/wizardeye@sha256:004c0ed789eb9623c1b38980898f85c0012bbf1b04072055502b2cb2f624a502"
        cpu: 1
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{ceil(2 * size(blocks, 'GB') + size(gene_index, 'GB') + size(sample_list, 'GB')) + extra_disk_gb} SSD"
        preemptible: preemptible_attempts
    }
}

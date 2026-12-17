version 1.0

# Prepare one cohort-wide mask for each gene before any sample batches run.
workflow TorinoPrepareFilters {
    input {
        File gtf
        File gene_table
        Array[String]? sample_ids
        Int flank_bp = 50
        File? expressed_genes
        File? gene_tpm
        Float? min_tpm
        Float? min_tpm_samples_pct
    }

    call PrepareFilters {
        input:
            gtf = gtf,
            gene_table = gene_table,
            sample_ids = sample_ids,
            flank_bp = flank_bp,
            expression_files = select_all([expressed_genes, gene_tpm]),
            use_tpm = defined(gene_tpm),
            min_tpm = min_tpm,
            min_tpm_samples_pct = min_tpm_samples_pct
    }

    output {
        File filter_plan = PrepareFilters.filter_plan
        File expressed_gene_ids = PrepareFilters.expressed_gene_ids
        File candidate_genes = PrepareFilters.candidate_genes
    }

    parameter_meta {
        gtf: "Full GTF with genes, exons and APPRIS tags from the release used for gene_table."
        gene_table: "Original genes.tsv used for all samples, including targets that may be excluded."
        sample_ids: "Optional expression cohort. Omit to use every TPM sample or to use a gene list without a sample restriction. Step 3 may use a subset."
        flank_bp: "Use the same window padding as in TorinoBamToBigWig and TorinoGeneMatrices."
        expressed_genes: "List of expressed neighbor gene IDs, one per line. Supply this or gene_tpm."
        gene_tpm: "RNA-SeQC 2 cohort gene TPM matrix in GCT 1.2 format. Set min_tpm and min_tpm_samples_pct."
        min_tpm: "Positive, inclusive TPM threshold for neighboring genes only."
        min_tpm_samples_pct: "Percentage of selected TPM samples that must reach min_tpm. Enter a value above 0 and up to 100. The required count rounds up."
    }
}

task PrepareFilters {
    input {
        File gtf
        File gene_table
        Array[String]? sample_ids
        Int flank_bp
        Array[File] expression_files
        Boolean use_tpm
        Float? min_tpm
        Float? min_tpm_samples_pct
    }

    command <<<
        set -euo pipefail
        echo "stage=PrepareFilters start_time=$(date -u +%FT%TZ)"
        python3 - \
            --gtf '~{sub(gtf, "'", "'\"'\"'")}' \
            --gene-table '~{sub(gene_table, "'", "'\"'\"'")}' --flank-bp ~{flank_bp} \
            --samples '~{write_lines(select_first([sample_ids, []]))}' \
            ~{if defined(sample_ids) then "--sample-count " + length(select_first([sample_ids])) else ""} \
            --expression-files '~{write_lines(expression_files)}' --file-count ~{length(expression_files)} \
            ~{true="--use-tpm" false="" use_tpm} \
            ~{if defined(min_tpm) then "--min-tpm " else ""}~{default="" min_tpm} \
            ~{if defined(min_tpm_samples_pct) then "--min-tpm-samples-pct " else ""}~{default="" min_tpm_samples_pct} <<'PY'
        import argparse
        from bisect import bisect_right
        from collections import defaultdict
        from decimal import Decimal
        import gzip
        import hashlib
        import json
        import math
        import os
        from pathlib import Path
        import re
        import zipfile
        import pysam

        valid = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*")

        def readable(value):
            path = Path(value)
            if "://" in value or not path.is_file() or not os.access(path, os.R_OK):
                raise SystemExit(f"localization error: expected a readable local file: {value}")
            return path

        def open_text(path):
            with path.open("rb") as f:
                compressed = f.read(2) == b"\x1f\x8b"
            return (gzip.open if compressed else open)(path, "rt")

        # Only remove numeric Ensembl gene versions. PAR_Y remains distinct.
        def stable(gid):
            return re.sub(r"^(ENSG[0-9]+)\.[0-9]+(?=_PAR_Y$|$)", r"\1", gid)

        def tpm_header(handle, samples):
            if handle.readline().strip() != "#1.2":
                raise SystemExit("Expected an RNA-SeQC 2 gene TPM GCT 1.2 file")
            nrows, ncols = map(int, handle.readline().split())
            header = handle.readline().rstrip("\r\n").split("\t")
            ids = header[2:]
            if (header[:2] != ["Name", "Description"] or not ids or len(ids) != ncols or
                    len(set(ids)) != ncols or "" in ids):
                raise SystemExit("Invalid TPM header or duplicate sample")
            if samples is None:
                if any(not valid.fullmatch(s) for s in ids):
                    raise SystemExit("Invalid sample ID in TPM header")
                samples = ids
            cohort = set(samples)
            if not cohort.issubset(ids):
                raise SystemExit("Invalid TPM header, duplicate sample or missing cohort sample")
            columns = [i for i, name in enumerate(ids, 2) if name in cohort]
            return samples, columns, nrows, ncols

        def tpm_rows(handle, columns, nrows, ncols, threshold, minimum):
            count = 0
            for line in handle:
                count += 1
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) != ncols + 2:
                    raise SystemExit(f"Wrong TPM row width at row {count}")
                passed = 0
                for i in columns:
                    value = float(fields[i])
                    if not math.isfinite(value) or value < 0:
                        raise SystemExit(f"Invalid TPM at row {count}")
                    passed += value >= threshold
                yield fields[0], passed >= minimum
            if count != nrows:
                raise SystemExit("TPM row count disagrees with GCT dimensions")

        def expressed_ids(source, samples, args):
            expressed = set()
            seen = set()
            with open_text(source) as handle:
                if args.use_tpm:
                    samples, columns, nrows, ncols = tpm_header(handle, samples)
                    pct = args.min_tpm_samples_pct
                    if (args.min_tpm is None or not math.isfinite(args.min_tpm) or args.min_tpm <= 0
                            or pct is None or not pct.is_finite() or not 0 < pct <= 100):
                        raise SystemExit("Set min_tpm > 0 and 0 < min_tpm_samples_pct <= 100")
                    # Use the selected expression cohort, even when Step 3 will run on a subset.
                    required = math.ceil(pct * len(samples) / 100)
                    print(f"Selecting neighbors at TPM >= {args.min_tpm} in >= {required} "
                          f"of {len(samples)} expression samples ({pct}%)", flush=True)
                    rows = tpm_rows(handle, columns, nrows, ncols, args.min_tpm, required)
                else:
                    if args.min_tpm is not None or args.min_tpm_samples_pct is not None:
                        raise SystemExit("Omit TPM thresholds when supplying expressed_genes")
                    rows = ((line.rstrip("\r\n"), True) for line in handle)
                for gid, include in rows:
                    key = stable(gid)
                    if not valid.fullmatch(gid) or key in seen:
                        raise SystemExit(f"Invalid or duplicate expression gene ID: {gid!r}")
                    seen.add(key)
                    if include:
                        expressed.add(key)
            if not expressed:
                raise SystemExit("No expressed genes. Check the expression source and thresholds.")
            return expressed, samples

        def read_targets(path):
            targets = {}
            by_chrom = defaultdict(list)
            digests = defaultdict(hashlib.sha256)
            for line in path.read_text().splitlines():
                chrom, start, end, gid, _, strand = line.split("\t")
                if (not valid.fullmatch(chrom) or chrom == "manifest" or not valid.fullmatch(gid)
                        or gid in targets or strand not in ("+", "-") or not 0 <= int(start) < int(end)):
                    raise SystemExit(f"Invalid or duplicate gene table record for {gid} on {chrom}")
                targets[gid] = (chrom, int(start), int(end), strand)
                by_chrom[chrom].append(gid)
                # Match the original chromosome checksums in the saved row ZIPs.
                digests[chrom].update((line + "\n").encode())
            if not targets:
                raise SystemExit("Empty gene table")
            return targets, by_chrom, {chrom: d.hexdigest() for chrom, d in digests.items()}

        def annotation(path, targets, chroms, expressed):
            genes = {}
            matched = set()
            exons = defaultdict(dict)
            principal = re.compile(r'(?:^|;)\s*tag\s+"appris_principal(?:_[1-5])?"')
            with open_text(path) as handle:
                for rec in pysam.tabix_iterator(handle, pysam.asGTF()):
                    if rec.feature not in ("gene", "exon"):
                        continue
                    gid = rec.gene_id
                    key = stable(gid)
                    if rec.feature == "gene" and key in expressed:
                        if key in matched:
                            raise SystemExit(f"Ambiguous expressed ID in GTF: {key}")
                        matched.add(key)
                    if rec.contig not in chroms or (gid not in targets and key not in expressed):
                        continue
                    interval = (rec.contig, rec.start, rec.end, rec.strand)
                    if rec.feature == "gene":
                        if gid in genes or rec.start < 0 or rec.end <= rec.start or rec.strand not in ("+", "-"):
                            raise SystemExit(f"Invalid or duplicate GTF gene: {gid}")
                        if gid in targets and interval != targets[gid]:
                            raise SystemExit(f"Gene table and GTF disagree for {gid}")
                        attrs = rec.asDict()
                        kind = attrs.get("gene_type") or attrs.get("gene_biotype") or "untyped"
                        genes[gid] = (interval, kind, key in expressed)
                    else:
                        # A shared exon may occur on both principal and alternative transcripts.
                        tags = exons[gid]
                        tags[interval] = tags.get(interval, False) or bool(principal.search(rec.attributes))
            if expressed - matched:
                raise SystemExit(f"{len(expressed - matched)} expressed IDs absent from GTF. Check the annotation release.")
            if targets.keys() - genes.keys() or exons.keys() - genes.keys():
                raise SystemExit("Missing GTF gene records. Check the gene table and annotation release.")
            principals = defaultdict(list)
            neighbors = defaultdict(list)
            for gid, ((chrom, start, end, strand), kind, active) in genes.items():
                if active and not exons.get(gid):
                    raise SystemExit(f"No exons for expressed gene {gid}")
                for (ref, lo, hi, side), tagged in exons[gid].items():
                    if chrom != ref or strand != side or not start <= lo < hi <= end:
                        raise SystemExit(f"Inconsistent GTF exon for {gid}")
                    if tagged:
                        principals[gid].append((lo, hi))
                    if active:
                        neighbors[chrom].append((lo, hi, gid))
            return {gid: genes[gid][1] for gid in targets}, principals, neighbors

        def merge(intervals):
            merged = []
            for start, end in sorted(intervals):
                if merged and start <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], end))
                else:
                    merged.append((start, end))
            return merged

        def intersection_size(reference, masked):
            overlap = i = 0
            for start, end in reference:
                while i < len(masked) and masked[i][1] <= start:
                    i += 1
                j = i
                while j < len(masked) and masked[j][0] < end:
                    a, b = masked[j]
                    overlap += min(end, b) - max(start, a)
                    j += 1
            return overlap

        def plan_chromosome(ids, neighbors, flank):
            neighbors.sort()
            # A prefix maximum preserves nested exons in the overlap query.
            ends = []
            for _, hi, _ in neighbors:
                ends.append(max(ends[-1], hi) if ends else hi)
            plan = {}
            for gid in ids:
                if kinds[gid] != "protein_coding" or not principals[gid]:
                    reason = "not_protein_coding" if kinds[gid] != "protein_coding" else "no_principal_exons"
                    plan[gid] = dict(status=reason, reference_bases=None, overlap_bases=None, mask=[])
                    continue
                _, start, end, _ = targets[gid]
                left, right = max(0, start - flank), end + flank
                spans = []
                for i in range(bisect_right(ends, left), len(neighbors)):
                    lo, hi, other = neighbors[i]
                    if lo >= right:
                        break
                    # Check overlap before padding the neighbor exon. Include both strands.
                    if hi > left and other != gid:
                        spans.append((max(left, lo - 25), min(right, hi + 25)))
                masked = merge(spans)
                ref = merge(principals[gid])
                size = sum(b - a for a, b in ref)
                overlap = intersection_size(ref, masked)
                status = "excessive_overlap" if 100 * overlap >= 33 * size else "candidate"
                plan[gid] = dict(status=status, reference_bases=size, overlap_bases=overlap, mask=masked)
            return plan

        parser = argparse.ArgumentParser()
        for key in ("gtf", "gene-table", "samples", "expression-files"):
            parser.add_argument("--" + key, required=True, type=readable)
        for key in ("flank-bp", "file-count"):
            parser.add_argument("--" + key, required=True, type=int)
        parser.add_argument("--sample-count", type=int)
        parser.add_argument("--use-tpm", action="store_true")
        parser.add_argument("--min-tpm", type=float)
        parser.add_argument("--min-tpm-samples-pct", type=Decimal)
        args = parser.parse_args()
        files = args.expression_files.read_text().splitlines()
        if args.file_count != 1 or len(files) != 1:
            raise SystemExit("Supply exactly one of expressed_genes and gene_tpm")
        source = readable(files[0])
        samples = None
        if args.sample_count is not None:
            samples = args.samples.read_text().splitlines()
            if (not samples or len(samples) != args.sample_count or len(set(samples)) != len(samples)
                    or any(not valid.fullmatch(s) for s in samples)):
                raise SystemExit("Invalid or duplicate sample ID in sample_ids")
        if args.flank_bp < 0:
            raise SystemExit("flank_bp must be nonnegative")
        targets, by_chrom, digests = read_targets(args.gene_table)
        expressed, samples = expressed_ids(source, samples, args)
        print("Reading GTF genes and exons on both strands", flush=True)
        kinds, principals, neighbors = annotation(args.gtf, targets, by_chrom, expressed)
        Path("expressed_genes.txt").write_text("".join(g + "\n" for g in sorted(expressed)))
        manifest = dict(version=1, flank_bp=args.flank_bp, sample_ids=samples or [], gene_table_sha256=digests)
        if samples is None:
            # Only a supplied gene list can have no expression cohort.
            manifest["sample_scope"] = "unrestricted"
            print("Using the supplied expressed-gene list without a sample restriction")
        candidates = set()
        with zipfile.ZipFile("torino.filters.zip", "w") as archive:
            def write_plan(name, data):
                archive.writestr(zipfile.ZipInfo(name), json.dumps(data, separators=(",", ":")),
                                 compress_type=zipfile.ZIP_DEFLATED)

            write_plan("manifest.json", manifest)
            for chrom, ids in by_chrom.items():
                plan = plan_chromosome(ids, neighbors[chrom], args.flank_bp)
                candidates.update(gid for gid, row in plan.items() if row["status"] == "candidate")
                write_plan(chrom + ".json", plan)
        Path("candidate_genes.txt").write_text("".join(g + "\n" for g in targets if g in candidates))
        print(f"dimensions={len(samples or [])}_samples,{len(by_chrom)}_chromosomes,{len(targets)}_targets,"
              f"{len(expressed)}_expressed_genes,{len(candidates)}_candidates")
        PY
        echo "stage=PrepareFilters completion_time=$(date -u +%FT%TZ) outputs=torino.filters.zip,expressed_genes.txt,candidate_genes.txt"
    >>>

    output {
        File filter_plan = "torino.filters.zip"
        File expressed_gene_ids = "expressed_genes.txt"
        File candidate_genes = "candidate_genes.txt"
    }

    runtime {
        docker: "quay.io/biocontainers/wizardeye@sha256:004c0ed789eb9623c1b38980898f85c0012bbf1b04072055502b2cb2f624a502"
        cpu: 1
        memory: "8 GB"
        disks: "local-disk ~{ceil(size(gtf, 'GB') + size(gene_table, 'GB') + size(expression_files, 'GB')) + 15} SSD"
    }
}

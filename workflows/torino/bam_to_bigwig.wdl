version 1.0

# Run once per RNA-seq sample (one Terra sample-table row).
workflow TorinoBamToBigWig {
    input {
        String sample_id
        File bam
        File gene_table
        String coverage_mode = "five_prime"
        String strandedness = "unstranded"
        Boolean remove_secondary = false
        Boolean remove_supplementary = false
        Int flank_bp = 50
        Int memory_gb = 8
        Int extra_disk_gb = 30
        Int preemptible_attempts = 1
    }

    call CountReadEnds {
        input:
            sample_id = sample_id,
            bam = bam,
            gene_table = gene_table,
            coverage_mode = coverage_mode,
            strandedness = strandedness,
            remove_secondary = remove_secondary,
            remove_supplementary = remove_supplementary,
            flank_bp = flank_bp,
            memory_gb = memory_gb,
            extra_disk_gb = extra_disk_gb,
            preemptible_attempts = preemptible_attempts
    }

    output {
        File? bigwig = CountReadEnds.bigwig
        Array[File] strand_bigwigs = CountReadEnds.strand_bigwigs
        Array[File] gene_rows = CountReadEnds.gene_rows
        File summary = CountReadEnds.summary
    }

    parameter_meta {
        sample_id: "Unique sample identifier for the output filenames."
        bam: "Coordinate-sorted RNA-seq BAM for one sample. No index is required."
        gene_table: "Use the same genes.tsv for all samples. Each chromosome in the table gets a gene-row ZIP. Each bigWig covers all BAM references."
        coverage_mode: "five_prime counts one aligned 5′ end per read. depth counts each covered reference base, skipping introns and deletions."
        strandedness: "unstranded pools both strands. For paired reads, use rf if read 1 is antisense, or fr if read 1 is sense. Set stranded=true in TorinoPrepareFilters for rf or fr."
        remove_secondary: "Exclude secondary alignments (SAM flag 0x100)."
        remove_supplementary: "Exclude supplementary alignments (SAM flag 0x800). Independent of remove_secondary."
        flank_bp: "Bases on each side of each gene. Use the same value in TorinoGeneMatrices."
        extra_disk_gb: "Workspace for the temporary bedGraph and output files, in addition to the BAM size."
    }
}

task CountReadEnds {
    input {
        String sample_id
        File bam
        File gene_table
        String coverage_mode = "five_prime"
        String strandedness = "unstranded"
        Boolean remove_secondary = false
        Boolean remove_supplementary = false
        Int flank_bp
        Int memory_gb
        Int extra_disk_gb
        Int preemptible_attempts
    }

    command <<<
        set -euo pipefail
        export LC_ALL=C
        echo "stage=CountReadEnds start_time=$(date -u +%FT%TZ)"
        bam='~{sub(bam, "'", "'\"'\"'")}'
        sample='~{sub(sample_id, "'", "'\"'\"'")}'
        table='~{sub(gene_table, "'", "'\"'\"'")}'
        for path in "$bam" "$table"; do
            if [[ "$path" == *://* || ! -f "$path" || ! -r "$path" ]]; then
                echo "localization error: expected a readable local file: $path" >&2
                exit 1
            fi
        done
        if [[ ! "$sample" =~ ^[A-Za-z0-9_][A-Za-z0-9_.-]*$ ]]; then
            echo "Invalid sample_id" >&2
            exit 1
        fi

        mode='~{sub(coverage_mode, "'", "'\"'\"'")}'
        library='~{sub(strandedness, "'", "'\"'\"'")}'
        secondary=~{true="true" false="false" remove_secondary}
        supplementary=~{true="true" false="false" remove_supplementary}
        case "$mode" in
            five_prime) option=-5 ;;
            depth) option=-split ;;
            *) echo "Invalid coverage_mode. Use five_prime or depth." >&2; exit 1 ;;
        esac
        case "$library" in
            unstranded|rf|fr) ;;
            *) echo "Invalid strandedness. Use unstranded, rf or fr." >&2; exit 1 ;;
        esac
        exclude=4  # unmapped
        if "$secondary"; then exclude=$((exclude | 256)); fi
        if "$supplementary"; then exclude=$((exclude | 2048)); fi
        echo "coverage_mode=$mode strandedness=$library remove_secondary=$secondary remove_supplementary=$supplementary"
        echo "Checking BAM header and gene table"
        samtools quickcheck -v "$bam"
        mkdir tracks strands rows windows
        python3 - --bam "$bam" --gene-table "$table" --flank-bp ~{flank_bp} <<'PY'
        import argparse
        import hashlib
        from pathlib import Path
        import re
        import pysam

        parser = argparse.ArgumentParser()
        parser.add_argument("--bam", required=True)
        parser.add_argument("--gene-table", type=Path, required=True)
        parser.add_argument("--flank-bp", type=int, required=True)
        args = parser.parse_args()
        with pysam.AlignmentFile(args.bam, "rb") as bam:
            if not bam.is_bam or bam.header.to_dict().get("HD", {}).get("SO") != "coordinate":
                raise SystemExit("Expected a BAM with SO:coordinate in the header")
            sizes = dict(zip(bam.references, bam.lengths))
        with open("chrom.sizes", "w") as out:
            for name, length in sizes.items():
                print(name, length, sep="\t", file=out)
        print(f"dimensions=1_sample,{len(sizes)}_references")
        if args.flank_bp < 0:
            raise SystemExit("flank_bp must be nonnegative")
        valid = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*")
        by_chrom = {}
        seen = set()
        for line in args.gene_table.read_text().splitlines():
            chrom, start, end, gid, symbol, strand = line.split("\t")
            if not valid.fullmatch(chrom) or chrom not in sizes:
                raise SystemExit(f"Invalid gene table chromosome: {chrom!r}")
            if not valid.fullmatch(gid) or gid in seen or strand not in ("+", "-"):
                raise SystemExit(f"Invalid or duplicate gene: {gid!r}")
            if not 0 <= int(start) < int(end) <= sizes[chrom]:
                raise SystemExit(f"Invalid coordinates for {gid} on {chrom}")
            seen.add(gid)
            by_chrom.setdefault(chrom, []).append(line + "\n")
        if not by_chrom:
            raise SystemExit("Empty gene table")
        for chrom, lines in by_chrom.items():
            # Hash only this chromosome so the merge can use a subset of chromosomes.
            with open(f"windows/{chrom}.tsv", "w") as out:
                print(hashlib.sha256("".join(lines).encode()).hexdigest(), args.flank_bp, sep="\t", file=out)
                for line in lines:
                    _, start, end, gid, _, strand = line.rstrip("\n").split("\t")
                    left = max(0, int(start) - args.flank_bp)
                    right = min(sizes[chrom], int(end) + args.flank_bp)
                    print(gid, left, right, strand, sep="\t", file=out)
        print(f"Selected {len(seen)} genes for {len(by_chrom)} chromosomes")
        PY

        # BEDTools emits one coordinate-sorted block per reference in BAM
        # order, then empty references. The bigWig index needs byte order
        # (chr10 before chr2) for reliable lookups across index leaves.
        cat > order_bedgraph.py <<'PY'
        from itertools import groupby
        from pathlib import Path
        import shutil
        import sys
        import tempfile

        with tempfile.TemporaryDirectory(dir=".") as tmp:
            parts = {}
            for chrom, rows in groupby(sys.stdin.buffer, lambda row: row.split(b"\t", 1)[0]):
                if chrom in parts:
                    raise SystemExit(f"Chromosome {chrom!r} not in single block. Check BAM sort order.")
                # Never use a BAM reference name as a temporary path.
                path = Path(tmp) / str(len(parts))
                with path.open("wb") as out:
                    out.writelines(rows)
                parts[chrom] = path
            for chrom in sorted(parts):
                with parts[chrom].open("rb") as src:
                    shutil.copyfileobj(src, sys.stdout.buffer, length=1024 * 1024)
                parts[chrom].unlink()
        PY

        make_track() {
            local name="$1"
            shift
            # samtools and pipefail make BAM decode errors fatal.
            samtools view -u -F "$exclude" "$@" "$bam" |
                bedtools genomecov "$option" -bga -ibam stdin |
                python3 order_bedgraph.py > all.bedGraph
            echo "Converting bedGraph to bigWig $name"
            bedGraphToBigWig all.bedGraph chrom.sizes "$name"
        }
        if [[ "$mode" == five_prime ]]; then
            echo "Counting 5-prime alignment ends"
        else
            echo "Counting aligned bases with split coverage"
        fi
        if [[ "$library" == unstranded ]]; then
            make_track "tracks/$sample.bw"
        else
            # Require exactly one mate ID on each retained alignment. An
            # unmapped mate is OK if the mapped read has a valid mate ID.
            invalid=$(samtools view -c -F "$exclude" -e '!(flag & 1) || (flag & 192) == 0 || (flag & 192) == 192' "$bam")
            if [[ "$invalid" != 0 ]]; then
                echo "Stranded counts require paired reads with one mate ID. Invalid alignments: $invalid" >&2
                exit 1
            fi
            # Select by the mapped read's mate ID and alignment direction.
            # BEDTools -du fails to flip read 2 if its mate is unmapped.
            # Filtering leaves each original 5′ coordinate intact.
            reverse_first='((flag & 64) && (flag & 16)) || ((flag & 128) && !(flag & 16))'
            if [[ "$library" == rf ]]; then
                plus="$reverse_first"
                minus="!($reverse_first)"
            else
                plus="!($reverse_first)"
                minus="$reverse_first"
            fi
            make_track "strands/$sample.plus.bw" -e "$plus"
            make_track "strands/$sample.minus.bw" -e "$minus"
        fi
        python3 - --sample-id "$sample" --mode "$mode" --library "$library" \
            --remove-secondary "$secondary" --remove-supplementary "$supplementary" <<'PY'
        import argparse
        from contextlib import ExitStack
        from pathlib import Path
        import zipfile
        import pyBigWig

        def save_rows(tracks, sample, chrom, length, windows):
            print(f"Extracting gene rows for {sample} on {chrom}", flush=True)
            path = f"rows/{sample}.{chrom}.rows.zip"
            with windows.open() as genes, zipfile.ZipFile(path, "w") as archive:
                digest, flank = next(genes).strip().split("\t")
                meta = ["v1" if legacy else "v2", sample, chrom, str(length), flank, digest]
                if not legacy:
                    meta.extend(profile)
                archive.writestr(zipfile.ZipInfo("metadata.tsv"), "\t".join(meta) + "\n")
                for line in genes:
                    gid, left, right, strand = line.rstrip("\n").split("\t")
                    bw = tracks["." if "." in tracks else strand]
                    start, end = int(left), int(right)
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
                    archive.writestr(zipfile.ZipInfo(gid + ".csv"), row,
                                     compress_type=zipfile.ZIP_DEFLATED, compresslevel=1)

        parser = argparse.ArgumentParser()
        parser.add_argument("--sample-id", required=True)
        parser.add_argument("--mode", required=True)
        parser.add_argument("--library", required=True)
        parser.add_argument("--remove-secondary", required=True)
        parser.add_argument("--remove-supplementary", required=True)
        args = parser.parse_args()
        profile = [args.mode, args.library, args.remove_secondary, args.remove_supplementary]
        legacy = profile == ["five_prime", "unstranded", "false", "false"]
        with open("chrom.sizes") as handle:
            sizes = {name: int(size) for name, size in map(str.split, handle)}
        files = {".": Path("tracks", args.sample_id + ".bw")}
        if args.library != "unstranded":
            files = {"+": Path("strands", args.sample_id + ".plus.bw"),
                     "-": Path("strands", args.sample_id + ".minus.bw")}
        with ExitStack() as stack, open(args.sample_id + ".coverage.tsv", "w") as out:
            columns = ["sample_id", "chromosome", "filename", "bases", "read_ends" if legacy else "counts"]
            if not legacy:
                columns.extend(["coverage_mode", "strandedness", "remove_secondary", "remove_supplementary", "strand"])
            print(*columns, sep="\t", file=out)
            tracks = {}
            for strand, path in files.items():
                bw = stack.enter_context(pyBigWig.open(str(path)))
                header = bw.header()
                if bw.chroms() != sizes or header["nBasesCovered"] != sum(sizes.values()):
                    raise SystemExit(f"Incomplete bigWig coverage in {path.name}")
                tracks[strand] = bw
                row = [args.sample_id, "*", path.name, header["nBasesCovered"], header["sumData"]]
                if not legacy:
                    row.extend(profile + [strand])
                print(*row, sep="\t", file=out)
            for windows in sorted(Path("windows").glob("*.tsv")):
                save_rows(tracks, args.sample_id, windows.stem, sizes[windows.stem], windows)
        PY
        echo "stage=CountReadEnds completion_time=$(date -u +%FT%TZ) outputs=tracks/*.bw,strands/*.bw,rows/*.rows.zip,$sample.coverage.tsv"
    >>>

    output {
        File? bigwig = "tracks/~{sample_id}.bw"
        Array[File] strand_bigwigs = glob("strands/*.bw")
        Array[File] gene_rows = glob("rows/*.rows.zip")
        File summary = "~{sample_id}.coverage.tsv"
    }

    runtime {
        # BioContainers wizardeye 0.1.5, BEDTools 2.31.1 and UCSC bedGraphToBigWig 482.
        docker: "quay.io/biocontainers/wizardeye@sha256:004c0ed789eb9623c1b38980898f85c0012bbf1b04072055502b2cb2f624a502"
        cpu: 1
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{ceil(size(bam, 'GB') + size(gene_table, 'GB')) + extra_disk_gb} SSD"
        preemptible: preemptible_attempts
    }
}

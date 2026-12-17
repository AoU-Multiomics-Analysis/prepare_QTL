version 1.0

# Run once per RNA-seq sample (one Terra sample-table row).
workflow TorinoBamToBigWig {
    input {
        String sample_id
        File bam
        File gene_table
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
            flank_bp = flank_bp,
            memory_gb = memory_gb,
            extra_disk_gb = extra_disk_gb,
            preemptible_attempts = preemptible_attempts
    }

    output {
        File bigwig = CountReadEnds.bigwig
        Array[File] gene_rows = CountReadEnds.gene_rows
        File summary = CountReadEnds.summary
    }

    parameter_meta {
        sample_id: "Unique sample identifier for the output filenames."
        bam: "Coordinate-sorted RNA-seq BAM for one sample. No index is required."
        gene_table: "Use the same genes.tsv for all samples. Each chromosome in the table gets a gene-row ZIP. The bigWig covers all BAM references."
        flank_bp: "Bases on each side of each gene. Use the same value in TorinoGeneMatrices."
        extra_disk_gb: "Workspace for the temporary bedGraph and output files, in addition to the BAM size."
    }
}

task CountReadEnds {
    input {
        String sample_id
        File bam
        File gene_table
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

        echo "Checking BAM header and gene table"
        samtools quickcheck -v "$bam"
        mkdir tracks rows windows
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
                    _, start, end, gid, *_ = line.split("\t")
                    left = max(0, int(start) - args.flank_bp)
                    right = min(sizes[chrom], int(end) + args.flank_bp)
                    print(gid, left, right, sep="\t", file=out)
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

        echo "Counting 5-prime alignment ends with BEDTools and ordering bedGraph blocks by reference name"
        # BEDTools can return success after a BAM read error. With pipefail,
        # samtools makes a decode error fatal without filtering any alignments.
        samtools view -u "$bam" | bedtools genomecov -5 -bga -ibam stdin |
            python3 order_bedgraph.py > all.bedGraph

        echo "Converting bedGraph to bigWig and checking coverage"
        bedGraphToBigWig all.bedGraph chrom.sizes "tracks/$sample.bw"
        python3 - --sample-id "$sample" <<'PY'
        import argparse
        from pathlib import Path
        import zipfile
        import pyBigWig

        def save_rows(bw, sample, chrom, length, windows):
            print(f"Extracting gene rows for {sample} on {chrom}", flush=True)
            path = f"rows/{sample}.{chrom}.rows.zip"
            with windows.open() as genes, zipfile.ZipFile(path, "w") as archive:
                digest, flank = next(genes).strip().split("\t")
                meta = f"v1\t{sample}\t{chrom}\t{length}\t{flank}\t{digest}\n"
                archive.writestr(zipfile.ZipInfo("metadata.tsv"), meta)
                for line in genes:
                    gid, left, right = line.split("\t")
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
        args = parser.parse_args()
        with open("chrom.sizes") as handle:
            sizes = {name: int(size) for name, size in map(str.split, handle)}
        name = args.sample_id + ".bw"
        with pyBigWig.open("tracks/" + name) as bw:
            header = bw.header()
            if bw.chroms() != sizes or header["nBasesCovered"] != sum(sizes.values()):
                raise SystemExit(f"Incomplete bigWig coverage in {name}")
            for windows in sorted(Path("windows").glob("*.tsv")):
                save_rows(bw, args.sample_id, windows.stem, sizes[windows.stem], windows)
        with open(args.sample_id + ".coverage.tsv", "w") as out:
            print("sample_id", "chromosome", "filename", "bases", "read_ends", sep="\t", file=out)
            print(args.sample_id, "*", name, header["nBasesCovered"], header["sumData"], sep="\t", file=out)
        PY
        echo "stage=CountReadEnds completion_time=$(date -u +%FT%TZ) outputs=tracks/$sample.bw,rows/*.rows.zip,$sample.coverage.tsv"
    >>>

    output {
        File bigwig = "tracks/~{sample_id}.bw"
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

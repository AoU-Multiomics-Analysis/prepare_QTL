version 1.0

workflow TorinoPrepareGenes {
    input {
        File gtf
        Array[String]+ chromosomes
        Boolean protein_coding_only = true
    }

    call PrepareGenes {
        input:
            gtf = gtf,
            chromosomes = chromosomes,
            protein_coding_only = protein_coding_only
    }

    output {
        File gene_table = PrepareGenes.gene_table
    }

    parameter_meta {
        gtf: "Plain or gzip-compressed GTF with gene features for the same assembly as the RNA-seq BAMs."
        chromosomes: "Unique reference names in output order. Match the GTF and BAM headers exactly."
        protein_coding_only: "Keep only gene records with gene_type or gene_biotype set to protein_coding."
    }
}

task PrepareGenes {
    input {
        File gtf
        Array[String] chromosomes
        Boolean protein_coding_only
    }

    command <<<
        set -euo pipefail
        echo "stage=PrepareGenes start_time=$(date -u +%FT%TZ)"
        python3 - \
            --gtf '~{sub(gtf, "'", "'\"'\"'")}' \
            --chromosomes '~{write_lines(chromosomes)}' --chromosome-count ~{length(chromosomes)} \
            ~{true="--protein-coding-only" false="" protein_coding_only} <<'PY'
        import argparse
        import gzip
        import os
        from pathlib import Path
        import re
        import pysam

        def readable(value):
            path = Path(value)
            if "://" in value or not path.is_file() or not os.access(path, os.R_OK):
                raise argparse.ArgumentTypeError(f"localization error: expected a readable local file: {value}")
            return path

        parser = argparse.ArgumentParser()
        parser.add_argument("--gtf", type=readable, required=True)
        parser.add_argument("--chromosomes", type=readable, required=True)
        parser.add_argument("--chromosome-count", type=int, required=True)
        parser.add_argument("--protein-coding-only", action="store_true")
        args = parser.parse_args()
        chroms = args.chromosomes.read_text().splitlines()
        if not chroms or len(chroms) != args.chromosome_count or len(set(chroms)) != len(chroms):
            raise SystemExit("Expected one unique, nonempty chromosome name per line")
        valid_name = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*")
        for chrom in chroms:
            if not valid_name.fullmatch(chrom):
                raise SystemExit(f"Invalid chromosome: {chrom!r}")

        print("Reading gene features from the GTF", flush=True)
        by_chrom = {c: [] for c in chroms}
        seen = set()
        with args.gtf.open("rb") as f:
            opener = gzip.open if f.read(2) == b"\x1f\x8b" else open
        with opener(args.gtf, "rt") as gtf:
            for gene in pysam.tabix_iterator(gtf, pysam.asGTF()):
                if gene.feature != "gene" or gene.contig not in by_chrom:
                    continue
                attrs = gene.asDict()
                kind = attrs.get("gene_type") or attrs.get("gene_biotype")
                if args.protein_coding_only and kind != "protein_coding":
                    continue
                gid = attrs.get("gene_id", "")
                if not valid_name.fullmatch(gid) or gid in seen:
                    raise SystemExit(f"Invalid or duplicate gene_id: {gid!r}")
                if gene.start < 0 or gene.end <= gene.start or gene.strand not in ("+", "-"):
                    raise SystemExit(f"Invalid GTF interval or strand for {gid}")
                seen.add(gid)
                # pysam converts the inclusive GTF record to [start0, end0).
                by_chrom[gene.contig].append((gene.start, gene.end, gid, attrs.get("gene_name") or gid, gene.strand))
        for chrom, genes in by_chrom.items():
            if not genes:
                raise SystemExit(f"No matching gene features on {chrom}. Check GTF naming and gene types.")
        with open("genes.tsv", "w") as out:
            for chrom, genes in by_chrom.items():
                for gene in sorted(genes):
                    print(chrom, *gene, sep="\t", file=out)
        print(f"dimensions={len(chroms)}_chromosomes,{len(seen)}_genes")
        PY
        echo "stage=PrepareGenes completion_time=$(date -u +%FT%TZ) outputs=genes.tsv"
    >>>

    output {
        File gene_table = "genes.tsv"
    }

    runtime {
        docker: "quay.io/biocontainers/wizardeye@sha256:004c0ed789eb9623c1b38980898f85c0012bbf1b04072055502b2cb2f624a502"
        cpu: 1
        memory: "4 GB"
        disks: "local-disk ~{ceil(size(gtf, 'GB')) + 10} SSD"
    }
}

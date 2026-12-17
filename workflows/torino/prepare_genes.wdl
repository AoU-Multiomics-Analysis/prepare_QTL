version 1.0

workflow TorinoPrepareGenes {
    input {
        File gtf
        Array[String]+ chromosomes
        Array[String]+ gene_biotypes = ["protein_coding", "lncRNA"]
    }

    call PrepareGenes {
        input:
            gtf = gtf,
            chromosomes = chromosomes,
            gene_biotypes = gene_biotypes
    }

    output {
        File gene_table = PrepareGenes.gene_table
    }

    parameter_meta {
        gtf: "Plain or gzip-compressed GTF with gene features for the same assembly as the RNA-seq BAMs."
        chromosomes: "Unique reference names in output order. Match the GTF and BAM headers exactly."
        gene_biotypes: "Exact GTF gene_type values. If gene_type is absent or empty, use gene_biotype. Use * alone for all genes."
    }
}

task PrepareGenes {
    input {
        File gtf
        Array[String] chromosomes
        Array[String] gene_biotypes
    }

    command <<<
        set -euo pipefail
        echo "stage=PrepareGenes start_time=$(date -u +%FT%TZ)"
        python3 - \
            --gtf '~{sub(gtf, "'", "'\"'\"'")}' \
            --chromosomes '~{write_lines(chromosomes)}' --chromosome-count ~{length(chromosomes)} \
            --gene-biotypes '~{write_lines(gene_biotypes)}' --biotype-count ~{length(gene_biotypes)} <<'PY'
        import argparse
        from collections import Counter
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
        parser.add_argument("--gene-biotypes", type=readable, required=True)
        parser.add_argument("--biotype-count", type=int, required=True)
        args = parser.parse_args()
        chroms = args.chromosomes.read_text().splitlines()
        if not chroms or len(chroms) != args.chromosome_count or len(set(chroms)) != len(chroms):
            raise SystemExit("Expected one unique, nonempty chromosome name per line")
        valid_name = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*")
        for chrom in chroms:
            if not valid_name.fullmatch(chrom):
                raise SystemExit(f"Invalid chromosome: {chrom!r}")
        biotypes = args.gene_biotypes.read_text().splitlines()
        selected = set(biotypes)
        if not biotypes or len(biotypes) != args.biotype_count or len(selected) != len(biotypes):
            raise SystemExit("Expected one unique, nonempty gene biotype per line")
        all_genes = biotypes == ["*"]
        if not all_genes and any(not valid_name.fullmatch(label) for label in biotypes):
            raise SystemExit("Invalid gene biotype. Use exact labels or * alone for all genes.")

        print("Reading gene features from the GTF", flush=True)
        by_chrom = {c: [] for c in chroms}
        counts = Counter()
        seen = set()
        with args.gtf.open("rb") as f:
            opener = gzip.open if f.read(2) == b"\x1f\x8b" else open
        with opener(args.gtf, "rt") as gtf:
            for gene in pysam.tabix_iterator(gtf, pysam.asGTF()):
                if gene.feature != "gene" or gene.contig not in by_chrom:
                    continue
                attrs = gene.asDict()
                kind = attrs.get("gene_type") or attrs.get("gene_biotype")
                if not all_genes and kind not in selected:
                    continue
                gid = attrs.get("gene_id", "")
                if not valid_name.fullmatch(gid) or gid in seen:
                    raise SystemExit(f"Invalid or duplicate gene_id: {gid!r}")
                if gene.start < 0 or gene.end <= gene.start or gene.strand not in ("+", "-"):
                    raise SystemExit(f"Invalid GTF interval or strand for {gid}")
                seen.add(gid)
                counts[kind or "untyped"] += 1
                # pysam converts the inclusive GTF record to [start0, end0).
                by_chrom[gene.contig].append((gene.start, gene.end, gid, attrs.get("gene_name") or gid, gene.strand))
        for label in sorted(counts) if all_genes else biotypes:
            print(f"gene_biotype={label} genes={counts[label]}")
        for chrom, genes in by_chrom.items():
            if not genes:
                raise SystemExit(f"No matching gene features on {chrom}. Check GTF naming and gene_biotypes.")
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

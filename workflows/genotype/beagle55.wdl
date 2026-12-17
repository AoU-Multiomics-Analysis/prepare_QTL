version 1.0

# One autosome per Terra row. Both images are pinned by digest.
workflow Beagle55 {
    input {
        File vcf
        File genetic_map
        Int chromosome
        Int threads = 8
        Int memory_gb = 64
        Int disk_gb = 200
        Int seed = 41722
    }

    call PhaseWithBeagle {
        input:
            vcf = vcf,
            genetic_map = genetic_map,
            chromosome = chromosome,
            threads = threads,
            memory_gb = memory_gb,
            disk_gb = disk_gb,
            seed = seed
    }

    call AuditBeagle {
        input:
            vcf = vcf,
            phased_vcf = PhaseWithBeagle.phased_vcf,
            chromosome = chromosome,
            disk_gb = disk_gb
    }

    output {
        File phased_vcf = PhaseWithBeagle.phased_vcf
        File phased_index = AuditBeagle.phased_index
        File beagle_log = PhaseWithBeagle.beagle_log
        File qc = AuditBeagle.qc
        File overlaps = AuditBeagle.overlaps
    }

    parameter_meta {
        vcf: "One sorted diploid autosomal VCF with GT first. Use .vcf, .vcf.gz or .vcf.bgz."
        genetic_map: "Plain text PLINK genetic map in cM. Match the VCF build and contig name."
        chromosome: "Autosome number from 1 to 22, without the chr prefix."
        memory_gb: "Phase task memory in GiB. The JVM heap uses 75 percent."
        disk_gb: "Local SSD space per task. Allow room for both VCFs."
    }
}

task PhaseWithBeagle {
    input {
        File vcf
        File genetic_map
        Int chromosome
        Int threads
        Int memory_gb
        Int disk_gb
        Int seed
    }

    command <<<
        set -euo pipefail
        echo "stage=PhaseWithBeagle start_time=$(date -u +%FT%TZ) dimensions=chr~{chromosome},threads=~{threads},memory_gb=~{memory_gb}"
        vcf='~{sub(vcf, "'", "'\"'\"'")}'
        map='~{sub(genetic_map, "'", "'\"'\"'")}'
        for path in "$vcf" "$map"; do
            if [[ "$path" == *://* || ! -f "$path" || ! -r "$path" || ! -s "$path" ]]; then
                echo "localization error: expected a readable nonempty VCF and map" >&2
                exit 1
            fi
        done
        if (( ~{chromosome} < 1 || ~{chromosome} > 22 || ~{threads} < 1 || ~{memory_gb} < 2 || ~{disk_gb} < 1 )); then
            echo "Expected autosome 1-22, positive threads and disk, and at least 2 GiB RAM" >&2
            exit 1
        fi
        read -r contig marker cm bp rest < "$map"
        if [[ ( "$contig" != "~{chromosome}" && "$contig" != "chr~{chromosome}" ) ||
              -z "$marker" || -z "$cm" || -z "$bp" || -n "$rest" ]]; then
            echo "Expected a four-column PLINK map for chromosome ~{chromosome}" >&2
            exit 1
        fi

        # Supply a .gz suffix for Hail .bgz files. Keep localized paths out of the Beagle log.
        case "$vcf" in
            *.vcf) study=study.vcf ;;
            *.gz|*.bgz) study=study.vcf.gz ;;
            *) echo "Expected .vcf, .vcf.gz or .vcf.bgz" >&2; exit 1 ;;
        esac
        ln -s "$(realpath "$vcf")" "$study"
        ln -s "$(realpath "$map")" genetic.map
        prefix=chr~{chromosome}.beagle
        heap_mb=$((~{memory_gb} * 768))
        # Missing GTs are filled during phasing. Do not add reference-only sites.
        beagle "-Xmx${heap_mb}m" "-XX:ActiveProcessorCount=~{threads}" \
            "gt=$study" map=genetic.map "out=$prefix" \
            nthreads=~{threads} seed=~{seed} impute=false
        test -s "$prefix.vcf.gz"
        grep -Fq 'beagle.27Feb25.75f.jar finished' "$prefix.log"
        echo "stage=PhaseWithBeagle outputs=$prefix.vcf.gz,$prefix.log completion_time=$(date -u +%FT%TZ)"
    >>>

    output {
        File phased_vcf = "chr~{chromosome}.beagle.vcf.gz"
        File beagle_log = "chr~{chromosome}.beagle.log"
    }

    runtime {
        # BioContainers beagle 5.5_27Feb25.75f--hdfd78af_1
        docker: "quay.io/biocontainers/beagle@sha256:a7e7e7b7904c0db6e0b3bf8e3ccf474975be858f3ea29f33f7f2ff2e52931cde"
        cpu: threads
        memory: "~{memory_gb} GiB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}

task AuditBeagle {
    input {
        File vcf
        File phased_vcf
        Int chromosome
        Int disk_gb
    }

    command <<<
        set -euo pipefail
        echo "stage=AuditBeagle start_time=$(date -u +%FT%TZ) dimensions=chr~{chromosome}"
        original='~{sub(vcf, "'", "'\"'\"'")}'
        phased='~{sub(phased_vcf, "'", "'\"'\"'")}'
        for path in "$original" "$phased"; do
            if [[ "$path" == *://* || ! -f "$path" || ! -r "$path" || ! -s "$path" ]]; then
                echo "localization error: expected readable nonempty original and phased VCFs" >&2
                exit 1
            fi
        done
        prefix=chr~{chromosome}.beagle
        python3 - --original "$original" --phased "$phased" --chromosome ~{chromosome} <<'PY'
        import argparse
        import gzip
        import re
        from itertools import zip_longest

        import numpy as np
        import pysam

        parser = argparse.ArgumentParser()
        parser.add_argument("--original", required=True)
        parser.add_argument("--phased", required=True)
        parser.add_argument("--chromosome", required=True)
        args = parser.parse_args()
        prefix = f"chr{args.chromosome}.beagle"


        def samples(stream):
            header = next(line for line in stream if not line.startswith(b"##"))
            fields = header.rstrip(b"\r\n").split(b"\t")
            names = fields[9:]
            if fields[0] != b"#CHROM" or not names or len(set(names)) != len(names):
                raise ValueError("Expected a VCF header with unique samples")
            return names


        def genotypes(record, n, phased):
            fmt, calls = record[8:]
            if fmt.split(b":", 1)[0] != b"GT":
                raise ValueError("Expected GT as the first FORMAT field")
            if fmt != b"GT":
                calls = re.sub(rb":[^\t]*", b"", calls)
            # Vectorize the usual three-byte GTs. Handle longer allele indices separately.
            if len(calls) == 4*n and calls[3::4] == b"\t" * (n-1) + b"\n":
                data = np.frombuffer(calls, np.uint8).reshape(n, 4)
                sep = data[:, 1]
                if not np.all((sep == ord("|")) | ((not phased) & (sep == ord("/")))):
                    raise ValueError("Expected diploid input and phased output")
                gt = data[:, ::2].astype(np.int32) - ord("0")
                if not np.all(((gt >= 0) & (gt <= 9)) | (gt == -2)):
                    raise ValueError("Invalid GT")
            else:
                pattern = rb"(\d+)\|(\d+)" if phased else rb"(\d+|\.)[/|](\d+|\.)"
                pairs = []
                for token in calls.rstrip(b"\r\n").split(b"\t"):
                    match = re.fullmatch(pattern, token)
                    if not match:
                        raise ValueError("Expected diploid input and phased output")
                    pairs.append([int(a) if a != b"." else -2 for a in match.groups()])
                gt = np.array(pairs)
            if len(gt) != n or gt.max() > 1 + record[4].count(b","):
                raise ValueError("Wrong sample count or allele index")
            if np.any((gt[:, 0] < 0) != (gt[:, 1] < 0)) or (phased and gt.min() < 0):
                raise ValueError("Partial input or missing output genotype")
            return gt


        # Retain only deletions that can still overlap a later site. Exclude the anchor.
        active = []
        flagged = rare_flagged_calls = rare_flagged_sites = 0


        def report(site):
            global flagged, rare_flagged_calls, rare_flagged_sites
            count = int(site["flags"].sum())
            if count:
                print(*site["key"], site["missing"], count, site["ac"], site["an"], sep="\t", file=overlaps)
                flagged += count
                if 100 * site["ac"] < site["an"]:
                    rare_flagged_calls += count
                    rare_flagged_sites += 1


        def screen(key, missing, gt, ac, an):
            chrom, pos, ref, alt = key
            for i in range(len(active)-1, -1, -1):
                if active[i]["end"] < pos:
                    report(active.pop(i))
            if len(alt) != 1 or alt not in "ACGT" or not re.fullmatch("[ACGT]+", ref):
                return
            deletion = len(ref) > 1
            if (deletion and ref[0] != alt) or (not deletion and not active):
                return
            site = dict(key=key, ac=ac, an=an, start=pos+int(deletion), end=pos+len(ref)-1,
                        missing=int(missing.sum()), flags=np.zeros(len(gt), dtype=bool),
                        added=(gt == 1) & missing[:, None], known=(gt == 1) & ~missing[:, None])
            for old in active:
                if old["end"] >= site["start"] and site["end"] >= old["start"]:
                    site["flags"] |= (site["added"] & old["known"]).any(axis=1)
                    old["flags"] |= (old["added"] & site["known"]).any(axis=1)
            if deletion:
                active.append(site)
            else:
                report(site)


        opener = open if args.original.endswith(".vcf") else gzip.open
        with opener(args.original, "rb") as src, gzip.open(args.phased, "rb") as dst, \
                open(prefix + ".overlaps.tsv", "w") as overlaps:
            print("chrom\tpos\tref\talt\tmissing_gt\tflagged_carriers\tobserved_alt_ac\tobserved_an", file=overlaps)
            names = samples(src)
            n = len(names)
            if names != samples(dst):
                raise ValueError("Sample identity or order changed")
            sites = filled = carriers = hets = previous = 0
            rare_sites = rare_calls = 0
            contig = None
            for before, after in zip_longest(src, dst):
                if before is None or after is None:
                    raise ValueError("Variant count changed")
                a, b = (line.split(b"\t", 9) for line in (before, after))
                if a[:2] + a[3:5] != b[:2] + b[3:5]:
                    raise ValueError("Marker order or alleles changed")
                chrom, pos, ref, alt = a[0].decode(), int(a[1]), a[3].decode(), a[4].decode()
                contig = contig or chrom
                if chrom != contig or chrom not in (args.chromosome, "chr"+args.chromosome) or pos < previous:
                    raise ValueError("Expected a single sorted autosome matching the requested chromosome")
                previous = pos
                raw, gt = genotypes(a, n, False), genotypes(b, n, True)
                missing = raw[:, 0] < 0
                same = (raw[:, 0] == gt[:, 0]) & (raw[:, 1] == gt[:, 1])
                swapped = (raw[:, 0] == gt[:, 1]) & (raw[:, 1] == gt[:, 0])
                if not np.all(missing | same | swapped):
                    raise ValueError(f"Observed genotype changed at {chrom}:{pos}")
                gaps = int(missing.sum())
                filled += gaps
                added = int((missing & ((gt[:, 0] > 0) | (gt[:, 1] > 0))).sum())
                carriers += added
                hets += int((raw[:, 0] != raw[:, 1]).sum())
                sites += 1
                if "," not in alt:
                    # Define the minor allele before filling gaps. A site counts only once.
                    an = 2 * (n - gaps)
                    ac = int(raw[~missing].sum())
                    if gaps and 100 * min(ac, an-ac) < an:
                        extra = added if ac*2 <= an else int((gt[missing] == 0).any(axis=1).sum())
                        rare_sites += int(extra > 0)
                        rare_calls += extra
                    screen((chrom, pos, ref, alt), missing, gt, ac, an)
            for site in active:
                report(site)
            if sites == 0:
                raise ValueError("No variants in VCF")

        # Write the index in the task directory. The localized input can be read-only.
        index = prefix + ".vcf.gz.tbi"
        pysam.tabix_index(args.phased, preset="vcf", index=index)
        with pysam.TabixFile(args.phased, index=index) as table:
            if table.contigs != [contig]:
                raise ValueError("Unexpected contig in tabix index")
        with open(prefix + ".qc.tsv", "w") as qc:
            print("chrom\tsamples\tvariants\tobserved_hets\tfilled_gt\timputed_alt_carriers\tflagged_carriers"
                  "\trare_carrier_sites\tflagged_rare_sites\tflagged_rare_site_pct"
                  "\trare_carrier_calls\tflagged_rare_calls", file=qc)
            pct = f"{100 * rare_flagged_sites / rare_sites:.6f}" if rare_sites else "NA"
            print(contig, n, sites, hets, filled, carriers, flagged, rare_sites,
                  rare_flagged_sites, pct, rare_calls, rare_flagged_calls, sep="\t", file=qc)
        print(f"stage=AuditBeagle dimensions=samples={n},variants={sites},filled_gt={filled},flagged={flagged}")
        PY
        echo "stage=AuditBeagle outputs=$prefix.vcf.gz.tbi,$prefix.qc.tsv,$prefix.overlaps.tsv completion_time=$(date -u +%FT%TZ)"
    >>>

    output {
        File phased_index = "chr~{chromosome}.beagle.vcf.gz.tbi"
        File qc = "chr~{chromosome}.beagle.qc.tsv"
        File overlaps = "chr~{chromosome}.beagle.overlaps.tsv"
    }

    runtime {
        # WhatsHap 2.8--py311h3cb736e_1 provides NumPy and pysam. Only Beagle phases the data.
        docker: "quay.io/biocontainers/whatshap@sha256:3dbf3142d8edbacf377592f2200be7b6afea0168ef424af76b7b94331fafb7a6"
        cpu: 2
        memory: "8 GiB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}

version 1.0

# Submit one Terra row per autosome. Supply one complete PLINK file set.
workflow Beagle55Plink {
  input {
    Int chromosome
    File? pgen
    File? pvar
    File? psam
    File? bed
    File? bim
    File? fam
    File? genetic_map
    File? reference_panel
    Int seed = 41722
    Int threads = 8
    Int memory_gb = 64
    Int disk_gb = 200
    Int window_markers = 4000000
  }

  call ExportPlink {
    input:
      chromosome = chromosome,
      pgen = pgen, pvar = pvar, psam = psam,
      bed = bed, bim = bim, fam = fam,
      genetic_map = genetic_map,
      disk_gb = disk_gb
  }

  call PhaseAndImpute {
    input:
      chromosome = chromosome,
      vcf = ExportPlink.vcf,
      genetic_map = genetic_map,
      reference_panel = reference_panel,
      seed = seed, threads = threads,
      memory_gb = memory_gb, disk_gb = disk_gb,
      window_markers = window_markers
  }

  call AuditGenotypes {
    input:
      chromosome = chromosome,
      vcf = ExportPlink.vcf,
      phased_vcf = PhaseAndImpute.phased_vcf,
      has_panel = defined(reference_panel),
      disk_gb = disk_gb
  }

  # Only rewrite the VCF when the study has provisional reference alleles.
  File checked_vcf = if length(AuditGenotypes.restored_vcf) > 0 then AuditGenotypes.restored_vcf[0] else PhaseAndImpute.phased_vcf

  call ImportPlink {
    input:
      chromosome = chromosome,
      phased_vcf = checked_vcf,
      samples = ExportPlink.samples,
      disk_gb = disk_gb
  }

  output {
    File phased_pgen = ImportPlink.phased_pgen
    File phased_pvar = ImportPlink.phased_pvar
    File phased_psam = ImportPlink.phased_psam
    File phased_vcf = checked_vcf
    File phased_index = AuditGenotypes.phased_index
    File qc = AuditGenotypes.qc
    File beagle_log = PhaseAndImpute.beagle_log
    File export_log = ExportPlink.export_log
    File import_log = ImportPlink.import_log
  }

  parameter_meta {
    chromosome: "Autosome number from 1 to 22. Supply pgen, pvar and psam or bed, bim and fam."
    genetic_map: "Use a four-column PLINK map in cM for this chromosome and genome build. Without a map, BEAGLE uses 1 cM/Mb."
    reference_panel: "Optional phased .bref3, .vcf or .vcf.gz panel. Include every study marker in the same order. Omit to fill only missing study genotypes."
    memory_gb: "BEAGLE memory in GiB. The Java heap uses 75 percent."
    disk_gb: "Local SSD space in GB for each task."
    window_markers: "Maximum markers per BEAGLE window. Use at least 100000."
  }
}

task ExportPlink {
  input {
    Int chromosome
    File? pgen
    File? pvar
    File? psam
    File? bed
    File? bim
    File? fam
    File? genetic_map
    Int disk_gb
  }

  command <<<
    set -euo pipefail
    echo "stage=ExportPlink start_time=$(date -u +%FT%TZ) dimensions=chr~{chromosome}"
    if (( ~{chromosome} < 1 || ~{chromosome} > 22 || ~{disk_gb} < 1 )); then
      echo "Use an autosome from 1 to 22 and a positive disk size." >&2
      exit 1
    fi
    pgen='~{sub(select_first([pgen, ""]), "'", "'\"'\"'")}'
    pvar='~{sub(select_first([pvar, ""]), "'", "'\"'\"'")}'
    psam='~{sub(select_first([psam, ""]), "'", "'\"'\"'")}'
    bed='~{sub(select_first([bed, ""]), "'", "'\"'\"'")}'
    bim='~{sub(select_first([bim, ""]), "'", "'\"'\"'")}'
    fam='~{sub(select_first([fam, ""]), "'", "'\"'\"'")}'
    map='~{sub(select_first([genetic_map, ""]), "'", "'\"'\"'")}'
    for path in "$pgen" "$pvar" "$psam" "$bed" "$bim" "$fam" "$map"; do
      if [[ -n "$path" && ( "$path" == *://* || ! -f "$path" || ! -r "$path" || ! -s "$path" ) ]]; then
        echo "ExportPlink localization error. Check the PLINK files and genetic map." >&2
        exit 1
      fi
    done
    if [[ -n "$pgen" && -n "$pvar" && -n "$psam" && -z "$bed$bim$fam" ]]; then
      inputs=(--pgen "$pgen" --pvar "$pvar" --psam "$psam")
    elif [[ -n "$bed" && -n "$bim" && -n "$fam" && -z "$pgen$pvar$psam" ]]; then
      inputs=(--bed "$bed" --bim "$bim" --fam "$fam")
    else
      echo "Supply exactly one complete PGEN/PVAR/PSAM or BED/BIM/FAM set." >&2
      exit 1
    fi

    coding=MT
    if [[ -n "$map" ]]; then
      # Keep the chromosome label identical in the VCF and the map.
      if ! awk -v chr="~{chromosome}" '
        NR == 1 { label = $1; first = $3 }
        NF != 4 || ($1 != chr && $1 != "chr" chr) || $1 != label ||
          $3 !~ /^-?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$/ || $4 !~ /^[0-9]+$/ ||
          (NR > 1 && ($3+0 < cm || $4+0 <= bp)) { bad = 1; exit }
        { cm = $3+0; bp = $4+0 }
        END { exit (bad || NR < 2 || cm <= first+0) }
      ' "$map"; then
        echo "Use a sorted four-column PLINK map with increasing genetic distance for chromosome ~{chromosome}." >&2
        exit 1
      fi
      read -r label _ < "$map"
      if [[ "$label" == "chr~{chromosome}" ]]; then coding=chrMT; fi
    fi

    prefix=chr~{chromosome}.study
    plink2 "${inputs[@]}" --chr ~{chromosome} --output-chr "$coding" \
      --export vcf bgz id-paste=iid --make-just-psam \
      --threads 2 --memory 6000 --out "$prefix"
    test -s "$prefix.vcf.gz"
    awk 'NR == 1 { col = ($1 == "#FID" ? 2 : 1); next }
         seen[$col]++ { print "PLINK sample IIDs must be unique."; exit 1 }
         END { if (NR < 2) exit 1 }' "$prefix.psam" >&2
    echo "stage=ExportPlink completion_time=$(date -u +%FT%TZ) outputs=$prefix.vcf.gz,$prefix.psam,$prefix.log"
  >>>

  output {
    File vcf = "chr~{chromosome}.study.vcf.gz"
    File samples = "chr~{chromosome}.study.psam"
    File export_log = "chr~{chromosome}.study.log"
  }

  runtime {
    # PLINK 2.0.0a.6.9--h9948957_0
    docker: "quay.io/biocontainers/plink2@sha256:dcecc52e8c9ab7ca2ba61b02b4bbadf13b62251b3ea1e1380c3d044cc27d0427"
    cpu: 2
    memory: "8 GiB"
    disks: "local-disk ~{disk_gb} SSD"
  }
}

task PhaseAndImpute {
  input {
    Int chromosome
    File vcf
    File? genetic_map
    File? reference_panel
    Int seed
    Int threads
    Int memory_gb
    Int disk_gb
    Int window_markers
  }

  command <<<
    set -euo pipefail
    echo "stage=PhaseAndImpute start_time=$(date -u +%FT%TZ) dimensions=chr~{chromosome}"
    vcf='~{sub(vcf, "'", "'\"'\"'")}'
    map='~{sub(select_first([genetic_map, ""]), "'", "'\"'\"'")}'
    panel='~{sub(select_first([reference_panel, ""]), "'", "'\"'\"'")}'
    files=("$vcf")
    if [[ -n "$map" ]]; then files+=("$map"); fi
    if [[ -n "$panel" ]]; then files+=("$panel"); fi
    for path in "${files[@]}"; do
      if [[ "$path" == *://* || ! -f "$path" || ! -r "$path" || ! -s "$path" ]]; then
        echo "PhaseAndImpute localization error. Check the VCF, genetic map and reference panel." >&2
        exit 1
      fi
    done
    if (( ~{threads} < 1 || ~{memory_gb} < 2 || ~{window_markers} < 100000 )); then
      echo "Use at least one thread, 2 GiB of memory and a window limit of at least 100000 markers." >&2
      exit 1
    fi

    # Give BEAGLE fixed names with the correct file extensions.
    ln -s "$(realpath "$vcf")" study.vcf.gz
    label=~{chromosome}
    prefix=chr~{chromosome}.beagle
    args=(gt=study.vcf.gz "out=$prefix" nthreads=~{threads} seed=~{seed} window-markers=~{window_markers})
    if [[ -n "$map" ]]; then
      read -r label _ < "$map"
      ln -s "$(realpath "$map")" genetic.map
      args+=(map=genetic.map)
    else
      echo "No genetic map supplied. BEAGLE will use 1 cM per Mb."
    fi
    if [[ -n "$panel" ]]; then
      case "$panel" in
        *.bref3) ref=panel.bref3 ;;
        *.vcf) ref=panel.vcf ;;
        *.vcf.gz|*.vcf.bgz) ref=panel.vcf.gz ;;
        *) echo "Use a .bref3, .vcf, .vcf.gz or .vcf.bgz reference panel." >&2; exit 1 ;;
      esac
      ln -s "$(realpath "$panel")" "$ref"
      args+=("ref=$ref" impute=true)
      echo "Phase study genotypes and impute additional reference markers."
    else
      args+=(impute=false)
      echo "Phase study genotypes and fill missing calls at study markers."
    fi
    beagle "-Xmx$((~{memory_gb} * 768))m" "-XX:ActiveProcessorCount=~{threads}" \
      "chrom=$label" "${args[@]}"
    test -s "$prefix.vcf.gz"
    grep -Fq 'beagle.27Feb25.75f.jar finished' "$prefix.log"
    echo "stage=PhaseAndImpute completion_time=$(date -u +%FT%TZ) outputs=$prefix.vcf.gz,$prefix.log"
  >>>

  output {
    File phased_vcf = "chr~{chromosome}.beagle.vcf.gz"
    File beagle_log = "chr~{chromosome}.beagle.log"
  }

  runtime {
    # BEAGLE 5.5_27Feb25.75f--hdfd78af_1
    docker: "quay.io/biocontainers/beagle@sha256:a7e7e7b7904c0db6e0b3bf8e3ccf474975be858f3ea29f33f7f2ff2e52931cde"
    cpu: threads
    memory: "~{memory_gb} GiB"
    disks: "local-disk ~{disk_gb} SSD"
  }
}

task ImportPlink {
  input {
    Int chromosome
    File phased_vcf
    File samples
    Int disk_gb
  }

  command <<<
    set -euo pipefail
    echo "stage=ImportPlink start_time=$(date -u +%FT%TZ) dimensions=chr~{chromosome}"
    vcf='~{sub(phased_vcf, "'", "'\"'\"'")}'
    study='~{sub(samples, "'", "'\"'\"'")}'
    for path in "$vcf" "$study"; do
      if [[ "$path" == *://* || ! -f "$path" || ! -r "$path" || ! -s "$path" ]]; then
        echo "ImportPlink localization error. Check the phased VCF and study PSAM." >&2
        exit 1
      fi
    done
    prefix=chr~{chromosome}.beagle.plink
    # Import phased GT. Importing DS would cause PLINK to recompute hard calls.
    plink2 --vcf "$vcf" --make-pgen --threads 2 --memory 6000 --out "$prefix"
    test -s "$prefix.pgen"
    test -s "$prefix.pvar"

    # Restore family, sex and phenotype fields only after an exact IID order check.
    extract_iids() {
      awk 'NR == 1 { col = ($1 == "#FID" ? 2 : 1); next } { print $col }' "$1"
    }
    extract_iids "$study" > ids.study
    extract_iids "$prefix.psam" > ids.current
    if ! cmp -s ids.study ids.current; then
      echo "The sample IDs or their order changed during PLINK conversion." >&2
      exit 1
    fi
    cp "$study" "$prefix.psam"
    echo "stage=ImportPlink completion_time=$(date -u +%FT%TZ) outputs=$prefix.pgen,$prefix.pvar,$prefix.psam,$prefix.log"
  >>>

  output {
    File phased_pgen = "chr~{chromosome}.beagle.plink.pgen"
    File phased_pvar = "chr~{chromosome}.beagle.plink.pvar"
    File phased_psam = "chr~{chromosome}.beagle.plink.psam"
    File import_log = "chr~{chromosome}.beagle.plink.log"
  }

  runtime {
    # PLINK 2.0.0a.6.9--h9948957_0
    docker: "quay.io/biocontainers/plink2@sha256:dcecc52e8c9ab7ca2ba61b02b4bbadf13b62251b3ea1e1380c3d044cc27d0427"
    cpu: 2
    memory: "8 GiB"
    disks: "local-disk ~{disk_gb} SSD"
  }
}

task AuditGenotypes {
  input {
    Int chromosome
    File vcf
    File phased_vcf
    Boolean has_panel
    Int disk_gb
  }

  command <<<
    set -euo pipefail
    echo "stage=AuditGenotypes start_time=$(date -u +%FT%TZ) dimensions=chr~{chromosome}"
    study='~{sub(vcf, "'", "'\"'\"'")}'
    phased='~{sub(phased_vcf, "'", "'\"'\"'")}'
    for path in "$study" "$phased"; do
      if [[ "$path" == *://* || ! -f "$path" || ! -r "$path" || ! -s "$path" ]]; then
        echo "AuditGenotypes localization error. Check the study and phased VCF files." >&2
        exit 1
      fi
    done
    python3 - --study "$study" --phased "$phased" --chromosome ~{chromosome} ~{true="--has-panel" false="" has_panel} <<'PY'
    import argparse
    import gzip
    import re
    from contextlib import ExitStack
    from pathlib import Path

    import numpy as np
    import pysam

    parser = argparse.ArgumentParser()
    parser.add_argument("--study", required=True)
    parser.add_argument("--phased", required=True)
    parser.add_argument("--chromosome", required=True)
    parser.add_argument("--has-panel", action="store_true")
    args = parser.parse_args()
    prefix = f"chr{args.chromosome}.beagle"

    def read_header(stream):
        lines = []
        for line in stream:
            lines.append(line)
            if not line.startswith(b"##"):
                break
        names = lines[-1].rstrip().split(b"\t")[9:] if lines else []
        if not names or not lines[-1].startswith(b"#CHROM\t") or len(set(names)) != len(names):
            raise ValueError("Expected a VCF header with unique sample IDs")
        return lines, names

    def genotypes(fields, count, phased):
        fmt, calls = fields[8:]
        if fmt.split(b":", 1)[0] != b"GT":
            raise ValueError("Expected GT as the first FORMAT field")
        if fmt != b"GT":
            calls = re.sub(rb":[^\t\n]*", b"", calls)
        calls = calls.rstrip(b"\r\n")
        # Read single-digit alleles in one array. Parse longer allele indexes separately.
        if len(calls) == 4 * count - 1 and calls[3::4] == b"\t" * (count - 1):
            tokens = np.frombuffer(calls + b"\t", np.uint8).reshape(count, 4)
            sep = tokens[:, 1]
            if not np.all((sep == ord("|")) | ((not phased) & (sep == ord("/")))):
                raise ValueError("Expected diploid study calls and phased output")
            gt = tokens[:, ::2].astype(np.int16) - ord("0")
            if not np.all(((gt >= 0) & (gt <= 9)) | (gt == -2)):
                raise ValueError("Invalid genotype")
        else:
            pattern = rb"(\d+)\|(\d+)" if phased else rb"(\d+|\.)[/|](\d+|\.)"
            pairs = []
            for call in calls.split(b"\t"):
                match = re.fullmatch(pattern, call)
                if not match:
                    raise ValueError("Expected diploid study calls and phased output")
                pairs.append([int(a) if a != b"." else -2 for a in match.groups()])
            gt = np.array(pairs)
        if len(gt) != count or gt.max() > 1 + fields[4].count(b","):
            raise ValueError("Incorrect sample count or allele index")
        if (phased and gt.min() < 0) or np.any((gt[:, 0] < 0) != (gt[:, 1] < 0)):
            raise ValueError("Missing output or partial input genotype")
        return gt

    checked = args.phased
    with gzip.open(args.study, "rb") as src, gzip.open(args.phased, "rb") as dst, ExitStack() as stack:
        study_header, names = read_header(src)
        phased_header, phased_names = read_header(dst)
        if names != phased_names:
            raise ValueError("Sample IDs or sample order changed")
        # BEAGLE discards INFO/PR. Without it, PLINK treats provisional REF as known.
        pr = next((line for line in study_header if line.startswith(b"##INFO=<ID=PR,")), None)
        restored = None
        if pr:
            Path("restored").mkdir()
            checked = "restored/" + prefix + ".vcf.gz"
            restored = stack.enter_context(pysam.BGZFile(checked, "wb"))
            restored.write(b"".join(phased_header[:-1]) + pr + phased_header[-1])
        n = len(names)
        sites = added = filled = previous = 0
        contig = None
        for line in dst:
            out = line.split(b"\t", 9)
            chrom, pos = out[0].decode(), int(out[1])
            contig = contig or chrom
            if chrom != contig or chrom not in (args.chromosome, "chr" + args.chromosome) or pos < previous:
                raise ValueError("Expected sorted markers on the requested chromosome")
            previous = pos
            after = genotypes(out, n, True)
            if b"IMP" in out[7].split(b";"):
                if not args.has_panel:
                    raise ValueError("Unexpected reference marker without a panel")
                if restored is not None:
                    restored.write(line)
                added += 1
                continue
            before = next(src, b"").split(b"\t", 9)
            if before[:2] + before[3:5] != out[:2] + out[3:5]:
                raise ValueError(f"Study marker lost or changed near {chrom}:{pos}. Check build, alleles and panel coverage.")
            if not args.has_panel and before[2] != out[2]:
                raise ValueError(f"Study marker ID changed at {chrom}:{pos}")
            raw = genotypes(before, n, False)
            missing = raw[:, 0] < 0
            same = (raw[:, 0] == after[:, 0]) & (raw[:, 1] == after[:, 1])
            reversed_pair = (raw[:, 0] == after[:, 1]) & (raw[:, 1] == after[:, 0])
            if not np.all(missing | same | reversed_pair):
                raise ValueError(f"Observed genotype changed at {chrom}:{pos}")
            if restored is not None:
                if b"PR" in before[7].split(b";"):
                    out[7] = b"PR" if out[7] == b"." else out[7] + b";PR"
                restored.write(b"\t".join(out))
            filled += int(missing.sum())
            sites += 1
        if not sites or next(src, None) is not None:
            raise ValueError("Missing study markers. Check the chromosome and panel coverage.")

    # The localized VCF can be read-only. Write its index in the task directory.
    index = prefix + ".vcf.gz.tbi"
    pysam.tabix_index(checked, preset="vcf", index=index)
    with pysam.TabixFile(checked, index=index) as table:
        if table.contigs != [contig]:
            raise ValueError("Unexpected chromosome in the tabix index")
    with open(prefix + ".qc.tsv", "w") as report:
        print("chromosome\tsamples\tstudy_markers\tobserved_gt\tfilled_gt\tadded_markers\toutput_markers", file=report)
        print(contig, n, sites, sites*n-filled, filled, added, sites+added, sep="\t", file=report)
    print(f"Checked {n} samples and {sites} study markers. Filled {filled} calls. Added {added} markers.")
    PY
    echo "stage=AuditGenotypes completion_time=$(date -u +%FT%TZ) outputs=chr~{chromosome}.beagle.vcf.gz.tbi,chr~{chromosome}.beagle.qc.tsv"
  >>>

  output {
    Array[File] restored_vcf = glob("restored/*.vcf.gz")
    File phased_index = "chr~{chromosome}.beagle.vcf.gz.tbi"
    File qc = "chr~{chromosome}.beagle.qc.tsv"
  }

  runtime {
    # WhatsHap 2.8 supplies Python 3, NumPy and pysam for the audit.
    docker: "quay.io/biocontainers/whatshap@sha256:3dbf3142d8edbacf377592f2200be7b6afea0168ef424af76b7b94331fafb7a6"
    cpu: 2
    memory: "8 GiB"
    disks: "local-disk ~{disk_gb} SSD"
  }
}

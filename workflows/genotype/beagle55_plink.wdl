version 1.0

workflow Beagle55Plink {
  input {
    File manifest
    File? genetic_map_archive
    Boolean output_vcf = false
    Boolean merge_plink = false
    Int merge_disk_gb = 500
    Int seed = 41722
    Int threads = 8
    Int memory_gb = 64
    Int disk_gb = 200
    Int window_markers = 4000000
  }

  call ValidateManifest {
    input:
      manifest = manifest,
      genetic_map_archive = genetic_map_archive
  }

  # A TSV contains strings. Promote the paths to Files before each task call.
  scatter (row in ValidateManifest.rows) {
    Int chromosome = row[0]
    if (row[1] == "pgen") {
      File pgen = row[2]  # !FileCoercion
      File pvar = row[3]  # !FileCoercion
      File psam = row[4]  # !FileCoercion
    }
    if (row[1] == "bed") {
      File bed = row[2]  # !FileCoercion
      File bim = row[3]  # !FileCoercion
      File fam = row[4]  # !FileCoercion
    }
    if (row[5] != ".") {
      File row_map = row[5]  # !FileCoercion
    }
    if (row[6] != ".") {
      File reference_panel = row[6]  # !FileCoercion
    }

    # Match the file name. Glob order can differ from manifest order.
    scatter (candidate in ValidateManifest.maps) {
      if (basename(candidate) == "chr" + row[0] + ".map") {
        File archive_map = candidate
      }
    }
    File? genetic_map = if defined(genetic_map_archive) then select_first(archive_map) else row_map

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
        output_vcf = output_vcf,
        disk_gb = disk_gb
    }

    # Restore provisional REF flags when present.
    File checked_vcf = if length(AuditGenotypes.restored_vcf) > 0 then AuditGenotypes.restored_vcf[0] else PhaseAndImpute.phased_vcf

    call ImportPlink {
      input:
        chromosome = chromosome,
        phased_vcf = checked_vcf,
        samples = ExportPlink.samples,
        disk_gb = disk_gb
    }
  }

  if (merge_plink) {
    call MergePlink {
      input:
        chromosomes = chromosome,
        pgens = ImportPlink.phased_pgen,
        pvars = ImportPlink.phased_pvar,
        psams = ImportPlink.phased_psam,
        disk_gb = merge_disk_gb
    }
  }

  output {
    Array[Int] chromosomes = chromosome
    Array[File] phased_pgen = ImportPlink.phased_pgen
    Array[File] phased_pvar = ImportPlink.phased_pvar
    Array[File] phased_psam = ImportPlink.phased_psam
    Array[File] phased_vcf = if output_vcf then checked_vcf else []
    Array[File] phased_index = flatten(AuditGenotypes.phased_index)
    File? merged_pgen = MergePlink.pgen
    File? merged_pvar = MergePlink.pvar
    File? merged_psam = MergePlink.psam
    File? merge_log = MergePlink.log
    Array[File] qc = AuditGenotypes.qc
    Array[File] overlaps = AuditGenotypes.overlaps
    Array[File] beagle_log = PhaseAndImpute.beagle_log
    Array[File] export_log = ExportPlink.export_log
    Array[File] import_log = ImportPlink.import_log
  }

  parameter_meta {
    manifest: "TSV with chromosome, pgen, pvar, psam or chromosome, bed, bim, fam. Optional columns are genetic_map and reference_panel. One row per autosome."
    genetic_map_archive: "Optional Beagle plink.GRCh38.map.zip for all rows. Omit when supplying individual maps."
    output_vcf: "Also return an indexed phased VCF per chromosome. Both arrays are empty by default."
    merge_plink: "Also return one phased PLINK 2 file set across all chromosomes. Requires identical PSAM files."
    merge_disk_gb: "Local SSD space in GB for the optional merge, including all inputs, temporary files and output."
    memory_gb: "BEAGLE memory in GiB per chromosome. The Java heap uses 75 percent."
    disk_gb: "Local SSD space in GB per chromosome task."
    window_markers: "Maximum markers per BEAGLE window. Use at least 100000."
  }
}

task ValidateManifest {
  input {
    File manifest
    File? genetic_map_archive
  }

  command <<<
    set -euo pipefail
    echo "stage=ValidateManifest start_time=$(date -u +%FT%TZ) dimensions=one_manifest"
    manifest='~{sub(manifest, "'", "'\"'\"'")}'
    archive='~{sub(select_first([genetic_map_archive, ""]), "'", "'\"'\"'")}'
    args=(--manifest "$manifest")
    if [[ -n "$archive" ]]; then args+=(--archive "$archive"); fi
    python3 - "${args[@]}" <<'PY'
    import argparse
    import re
    import shutil
    import zipfile
    from pathlib import Path

    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--archive")
    args = parser.parse_args()

    def localized(path):
        file = Path(path)
        if "://" in path or not file.is_file() or not file.stat().st_size:
            raise ValueError("Manifest localization error. Expected a readable nonempty file.")
        with file.open("rb") as stream:
            stream.read(1)
        return file

    manifest = localized(args.manifest)
    archive = localized(args.archive) if args.archive else None
    formats = {("pgen", "pvar", "psam"), ("bed", "bim", "fam")}
    seen = set()
    with manifest.open(encoding="utf-8-sig") as source, open("rows.tsv", "w") as output:
        header = source.readline().rstrip("\r\n").split("\t")
        trio = tuple(header[1:4])
        optional = header[4:]
        if (header[0] != "chromosome" or trio not in formats or
                len(set(optional)) != len(optional) or set(optional) - {"genetic_map", "reference_panel"}):
            raise ValueError("Expected chromosome and one complete PLINK triplet in the TSV header")
        for number, line in enumerate(source, 2):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != len(header):
                raise ValueError(f"Line {number}: incorrect column count")
            row = dict(zip(header, fields))
            chrom = row["chromosome"].removeprefix("chr")
            if chrom not in {str(i) for i in range(1, 23)} or chrom in seen:
                raise ValueError(f"Line {number}: expected a unique autosome from 1 to 22")
            seen.add(chrom)
            for key in header[1:]:
                path = row[key]
                if key in optional and path in ("", "."):
                    row[key] = "."
                    continue
                if (not re.fullmatch(r"(gs://[^/\s]+|)/[^\x00-\x1f]+", path) or path != path.strip()
                        or path.endswith("/") or (key in trio and not path.endswith("." + key))):
                    raise ValueError(f"Line {number}: invalid {key} path")
            genetic_map = row.get("genetic_map", ".")
            panel = row.get("reference_panel", ".")
            if archive and genetic_map != ".":
                raise ValueError(f"Line {number}: use either individual maps or the map archive")
            if panel != "." and not panel.endswith((".bref3", ".vcf", ".vcf.gz", ".vcf.bgz")):
                raise ValueError(f"Line {number}: invalid reference_panel extension")
            print(chrom, trio[0], *fields[1:4], genetic_map, panel, sep="\t", file=output)
    if not seen:
        raise ValueError("The manifest has no chromosome rows")

    # Extract only the requested numeric GRCh38 maps to controlled filenames.
    Path("maps").mkdir()
    if archive:
        with zipfile.ZipFile(archive) as bundle:
            for chrom in seen:
                member = f"no_chr_in_chrom_field/plink.chr{chrom}.GRCh38.map"
                if bundle.namelist().count(member) != 1:
                    raise ValueError(f"Expected one {member} in the genetic map archive")
                with bundle.open(member) as src, open(f"maps/chr{chrom}.map", "wb") as dst:
                    shutil.copyfileobj(src, dst)
    print(f"stage=ValidateManifest dimensions=chromosomes:{len(seen)}")
    PY
    echo "stage=ValidateManifest outputs=rows.tsv,maps completion_time=$(date -u +%FT%TZ)"
  >>>

  output {
    Array[Array[String]] rows = read_tsv("rows.tsv")
    Array[File] maps = glob("maps/*.map")
  }

  runtime {
    docker: "quay.io/biocontainers/whatshap@sha256:3dbf3142d8edbacf377592f2200be7b6afea0168ef424af76b7b94331fafb7a6"
    cpu: 1
    memory: "2 GiB"
    disks: "local-disk 10 SSD"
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
    # Discard supplied phase and dosages without splitting multi-allelic records.
    plink2 "${inputs[@]}" --chr ~{chromosome} --make-pgen erase-phase erase-dosage \
      --threads 2 --memory 6000 --out hardcalls
    plink2 --pfile hardcalls --output-chr "$coding" --export vcf bgz id-paste=iid \
      --make-just-psam --threads 2 --memory 6000 --out "$prefix"
    test -s "$prefix.vcf.gz"
    awk 'NR == 1 { col = ($1 == "#FID" ? 2 : 1); next }
         seen[$col]++ { print "PLINK sample IIDs must be unique."; exit 1 }
         END { if (NR < 2) exit 1 }' "$prefix.psam" >&2
    echo "stage=ExportPlink outputs=$prefix.vcf.gz,$prefix.psam,$prefix.log completion_time=$(date -u +%FT%TZ)"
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
    echo "stage=PhaseAndImpute outputs=$prefix.vcf.gz,$prefix.log completion_time=$(date -u +%FT%TZ)"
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
    echo "stage=ImportPlink outputs=$prefix.pgen,$prefix.pvar,$prefix.psam,$prefix.log completion_time=$(date -u +%FT%TZ)"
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
    Boolean output_vcf
    Int disk_gb
  }

  command <<<
    set -euo pipefail
    echo "stage=AuditGenotypes start_time=$(date -u +%FT%TZ) dimensions=chr~{chromosome}"
    prefix=chr~{chromosome}.beagle
    study='~{sub(vcf, "'", "'\"'\"'")}'
    phased='~{sub(phased_vcf, "'", "'\"'\"'")}'
    for path in "$study" "$phased"; do
      if [[ "$path" == *://* || ! -f "$path" || ! -r "$path" || ! -s "$path" ]]; then
        echo "AuditGenotypes localization error. Check the study and phased VCF files." >&2
        exit 1
      fi
    done
    python3 - --study "$study" --phased "$phased" --chromosome ~{chromosome} ~{true="--has-panel" false="" has_panel} ~{true="--output-vcf" false="" output_vcf} <<'PY'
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
    parser.add_argument("--output-vcf", action="store_true")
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

    # Keep only deletions that can overlap a later record. Exclude the retained anchor.
    active = []
    flagged = rare_flagged_calls = rare_flagged_sites = 0

    def report_overlap(site):
        global flagged, rare_flagged_calls, rare_flagged_sites
        count = int(site["flags"].sum())
        if not count:
            return
        print(*site["key"], site["gaps"], count, site["ac"], site["an"], sep="\t", file=overlaps)
        flagged += count
        # Any flag counts at an eligible site. Only flagged new minor carriers count as calls.
        if site["rare_carriers"] is not None:
            rare_flagged_sites += 1
            rare_flagged_calls += int((site["flags"] & site["rare_carriers"]).sum())

    def screen(key, missing, gt, gaps, ac, an, rare_carriers):
        chrom, pos, ref, alt = key
        for i in range(len(active) - 1, -1, -1):
            if active[i]["end"] < pos:
                report_overlap(active.pop(i))
        # Preserve the original case in the VCF and overlap report.
        ref, alt = ref.upper(), alt.upper()
        if len(alt) != 1 or alt not in "ACGT" or not re.fullmatch("[ACGT]+", ref):
            return
        deletion = len(ref) > 1
        if (deletion and ref[0] != alt) or (not deletion and not active):
            return
        alt_copies = gt == 1
        site = dict(key=key, ac=ac, an=an, start=pos + int(deletion), end=pos + len(ref) - 1,
                    gaps=gaps, flags=np.zeros(len(gt), dtype=bool), rare_carriers=rare_carriers,
                    added=alt_copies & missing[:, None], known=alt_copies & ~missing[:, None])
        for old in active:
            if old["end"] >= site["start"] and site["end"] >= old["start"]:
                site["flags"] |= (site["added"] & old["known"]).any(axis=1)
                old["flags"] |= (old["added"] & site["known"]).any(axis=1)
        if deletion:
            active.append(site)
        else:
            report_overlap(site)

    checked = args.phased
    with gzip.open(args.study, "rb") as src, gzip.open(args.phased, "rb") as dst, ExitStack() as stack:
        overlaps = stack.enter_context(open(prefix + ".overlaps.tsv", "w"))
        print("chrom\tpos\tref\talt\tmissing_gt\tflagged_carriers\tobserved_alt_ac\tobserved_an", file=overlaps)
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
        carriers = hets = rare_sites = rare_calls = 0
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
            gaps = int(missing.sum())
            if gaps == n:
                raise ValueError(f"Study marker {chrom}:{pos} has no observed genotypes")
            same = (raw[:, 0] == after[:, 0]) & (raw[:, 1] == after[:, 1])
            reversed_pair = (raw[:, 0] == after[:, 1]) & (raw[:, 1] == after[:, 0])
            if not np.all(missing | same | reversed_pair):
                raise ValueError(f"Observed genotype changed at {chrom}:{pos}")
            if restored is not None:
                if b"PR" in before[7].split(b";"):
                    out[7] = b"PR" if out[7] == b"." else out[7] + b";PR"
                restored.write(b"\t".join(out))
            sites += 1
            filled += gaps
            hets += int((raw[:, 0] != raw[:, 1]).sum())
            if gaps:
                new_alt = missing & ((after[:, 0] > 0) | (after[:, 1] > 0))
                carriers += int(new_alt.sum())
            if b"," not in before[4]:
                # Use only observed study calls to define the minor allele and its frequency.
                an = 2 * (n - gaps)
                ac = int(raw[~missing].sum()) if gaps else int(raw.sum())
                rare_carriers = None
                if gaps and 100 * min(ac, an - ac) < an:
                    minor = new_alt if 2 * ac <= an else missing & ((after[:, 0] == 0) | (after[:, 1] == 0))
                    count = int(minor.sum())
                    if count:
                        rare_carriers = minor
                        rare_sites += 1
                        rare_calls += count
                screen((chrom, pos, before[3].decode(), before[4].decode()), missing, after,
                       gaps, ac, an, rare_carriers)
        for site in active:
            report_overlap(site)
        if not sites or next(src, None) is not None:
            raise ValueError("Missing study markers. Check the chromosome and panel coverage.")

    if args.output_vcf:
        # The localized VCF can be read-only. Write its index in the task directory.
        index = prefix + ".vcf.gz.tbi"
        pysam.tabix_index(checked, preset="vcf", index=index)
        with pysam.TabixFile(checked, index=index) as table:
            if table.contigs != [contig]:
                raise ValueError("Unexpected chromosome in the tabix index")
    pct = f"{100 * rare_flagged_sites / rare_sites:.6f}" if rare_sites else "NA"
    qc = dict(chromosome=contig, samples=n, study_markers=sites, observed_gt=sites * n - filled,
              filled_gt=filled, added_markers=added, output_markers=sites + added,
              chrom=contig, variants=sites, observed_hets=hets, imputed_alt_carriers=carriers,
              flagged_carriers=flagged, rare_carrier_sites=rare_sites, flagged_rare_sites=rare_flagged_sites,
              flagged_rare_site_pct=pct, rare_carrier_calls=rare_calls, flagged_rare_calls=rare_flagged_calls)
    with open(prefix + ".qc.tsv", "w") as report:
        print(*qc, sep="\t", file=report)
        print(*qc.values(), sep="\t", file=report)
    print(f"stage=AuditGenotypes dimensions=samples={n},variants={sites},filled_gt={filled},"
          f"added_markers={added},flagged={flagged}")
    PY
    outputs="$prefix.qc.tsv,$prefix.overlaps.tsv"
    if ~{output_vcf}; then
      test -s "$prefix.vcf.gz.tbi"
      outputs="$outputs,$prefix.vcf.gz.tbi"
    fi
    echo "stage=AuditGenotypes outputs=$outputs completion_time=$(date -u +%FT%TZ)"
  >>>

  output {
    Array[File] restored_vcf = glob("restored/*.vcf.gz")
    Array[File] phased_index = glob("chr~{chromosome}.beagle.vcf.gz.tbi")
    File qc = "chr~{chromosome}.beagle.qc.tsv"
    File overlaps = "chr~{chromosome}.beagle.overlaps.tsv"
  }

  runtime {
    # WhatsHap 2.8 supplies Python 3, NumPy and pysam for the audit.
    docker: "quay.io/biocontainers/whatshap@sha256:3dbf3142d8edbacf377592f2200be7b6afea0168ef424af76b7b94331fafb7a6"
    cpu: 2
    memory: "8 GiB"
    disks: "local-disk ~{disk_gb} SSD"
  }
}

task MergePlink {
  input {
    Array[Int] chromosomes
    Array[File] pgens
    Array[File] pvars
    Array[File] psams
    Int disk_gb
  }

  command <<<
    set -euo pipefail
    chroms=(~{sep=" " chromosomes})
    count=${#chroms[@]}
    echo "stage=MergePlink start_time=$(date -u +%FT%TZ) dimensions=chromosomes:$count"
    if (( count == 0 || ~{disk_gb} < 1 )); then
      echo "MergePlink requires at least one chromosome and a positive disk size." >&2
      exit 1
    fi

    require_input() {
      if [[ "$1" == *://* || ! -f "$1" || ! -s "$1" || ! -r "$1" ]]; then
        echo "MergePlink localization error. Expected a readable local file." >&2
        exit 1
      fi
    }
    # Keep the generated files typed until command rendering.
    glist='~{write_lines(pgens)}'
    vlist='~{write_lines(pvars)}'
    slist='~{write_lines(psams)}'
    for list in "$glist" "$vlist" "$slist"; do
      require_input "$list"
      if [[ $(awk 'END {print NR}' "$list") != "$count" ]]; then
        echo "PLINK file counts must match the chromosome count." >&2
        exit 1
      fi
    done

    # PLINK splits its input list on whitespace. Give each triplet a safe local prefix.
    exec 3< "$glist" 4< "$vlist" 5< "$slist"
    for chr in "${chroms[@]}"; do
      IFS= read -r g <&3
      IFS= read -r v <&4
      IFS= read -r s <&5
      for file in "$g" "$v" "$s"; do require_input "$file"; done
      if (( chr < 1 || chr > 22 )) || [[ -e "part$chr.pgen" ]]; then
        echo "Expected one PLINK triplet per autosome." >&2
        exit 1
      fi
      ln -s "$(realpath "$g")" "part$chr.pgen"
      ln -s "$(realpath "$v")" "part$chr.pvar"
      ln -s "$(realpath "$s")" "part$chr.psam"
      # PLINK would otherwise take the union of different sample sets.
      if ! cmp -s "part${chroms[0]}.psam" "part$chr.psam"; then
        echo "PSAM sample order or metadata differs for chromosome $chr." >&2
        exit 1
      fi
    done
    exec 3<&- 4<&- 5<&-

    # Compare all marker keys after the merge. IDs can repeat on different chromosomes.
    marker_keys() {
      awk -v expected="$1" 'BEGIN {OFS="\t"}
          !/^#/ {
            sub(/^chr/, "", $1)
            if (NF < 5 || (expected && $1 != expected)) exit 1
            print $1, $2, $3, $4, $5
            n++
          }
          END {if (!n) exit 1}' "$2"
    }
    : > expected.keys
    : > merge.list
    for (( chr=1; chr<=22; chr++ )); do
      if [[ -e "part$chr.pvar" ]]; then
        marker_keys "$chr" "part$chr.pvar" >> expected.keys || {
          echo "Missing or incorrect PVAR markers for chromosome $chr." >&2
          exit 1
        }
        echo "part$chr" >> merge.list
      fi
    done
    first="part${chroms[0]}"
    if (( count == 1 )); then
      # PLINK 2 alpha 6.9 needs two or more inputs for --pmerge-list.
      for ext in pgen pvar psam; do cp "$first.$ext" "merged.$ext"; done
      echo "One chromosome supplied. Copied the phased PLINK files." > merged.log
    else
      plink2 --pmerge-list merge.list pfile --indiv-sort none --threads 4 --memory 12000 --out merged
      # Verify the unique IIDs before restoring all original sample fields.
      for prefix in "$first" merged; do
        awk 'NR == 1 { col = ($1 == "#FID" ? 2 : 1); next } { print $col }' "$prefix.psam" > "$prefix.ids"
      done
      if ! cmp -s "$first.ids" merged.ids; then
        echo "Merge changed the sample IDs or their order." >&2
        exit 1
      fi
      cp "$first.psam" merged.psam
    fi
    test -s merged.pgen
    marker_keys 0 merged.pvar > merged.keys
    if ! cmp -s expected.keys merged.keys; then
      echo "Merge changed the marker count, order, IDs or alleles." >&2
      exit 1
    fi
    echo "stage=MergePlink outputs=merged.pgen,merged.pvar,merged.psam,merged.log completion_time=$(date -u +%FT%TZ)"
  >>>

  output {
    File pgen = "merged.pgen"
    File pvar = "merged.pvar"
    File psam = "merged.psam"
    File log = "merged.log"
  }

  runtime {
    # PLINK 2.0.0a.6.9--h9948957_0
    docker: "quay.io/biocontainers/plink2@sha256:dcecc52e8c9ab7ca2ba61b02b4bbadf13b62251b3ea1e1380c3d044cc27d0427"
    cpu: 4
    memory: "16 GiB"
    disks: "local-disk ~{disk_gb} SSD"
  }
}

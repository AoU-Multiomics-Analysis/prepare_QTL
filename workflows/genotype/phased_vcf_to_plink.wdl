version 1.0

workflow PhasedVcfToPlink {
  input {
    File manifest
    File sample_list
    String output_prefix
    Int min_mac = 1
    Float min_maf = 0.0
    Boolean include_thresholds_in_prefix = true
    Boolean stream_gcs = true
    String billing_project = ""
    Int threads = 4
    Int extra_disk_gb = 100
  }

  call ValidateInputs {
    input:
      manifest = manifest,
      sample_list = sample_list,
      output_prefix = output_prefix,
      include_thresholds_in_prefix = include_thresholds_in_prefix,
      min_mac = min_mac, min_maf = min_maf,
      threads = threads, extra_disk_gb = extra_disk_gb
  }

  scatter (row in ValidateInputs.rows) {
    Int chromosome = row[0]
    # Keep File inputs separate because Cromwell sets localization policy per input.
    File vcf = row[1]  # !FileCoercion
    if (stream_gcs) {
      File for_streaming = vcf
    }
    if (!stream_gcs) {
      File for_localization = vcf
    }

    call SubsetPhasedVcf {
      input:
        chromosome = chromosome, stream_vcf = for_streaming, vcf = for_localization,
        sample_list = ValidateInputs.samples, billing_project = billing_project,
        min_mac = min_mac, min_maf = min_maf,
        threads = threads, extra_disk_gb = extra_disk_gb
    }

    call MakePlink {
      input:
        chromosome = chromosome, vcf = SubsetPhasedVcf.subset_vcf,
        sample_list = SubsetPhasedVcf.selected_samples, qc = SubsetPhasedVcf.qc,
        output_prefix = ValidateInputs.file_prefix,
        threads = threads, extra_disk_gb = extra_disk_gb
    }
  }

  call CollectQc {
    input:
      reports = MakePlink.report,
      selected_lists = SubsetPhasedVcf.selected_samples,
      output_prefix = ValidateInputs.file_prefix,
      sample_list = ValidateInputs.samples
  }

  output {
    Array[Int] chromosomes = chromosome
    Array[File] pgen = MakePlink.pgen
    Array[File] pvar = MakePlink.pvar
    Array[File] psam = MakePlink.psam
    Array[File] plink_log = MakePlink.log
    File qc_report = CollectQc.qc_report
    File dropped_samples = CollectQc.dropped_samples
  }

  parameter_meta {
    manifest: "TSV with chromosome and vcf columns. One phased multi-sample VCF per autosome."
    sample_list: "One requested ID per line, without a header. Retain matching IDs in this order. Report absent IDs per chromosome."
    output_prefix: "Required base name for PLINK files, logs and reports. With the default filters, RNA.v9 gives RNA.v9.mac1.maf0.chr22.pgen."
    include_thresholds_in_prefix: "Append .macX.mafY using min_mac and min_maf. Set to false to use only the base name."
    stream_gcs: "Stream GCS chromosome VCFs by default. Set false to have Cromwell download the entire source VCF before extraction."
    billing_project: "Optional Google Cloud project ID for streaming from Requester Pays buckets."
    min_mac: "Minimum minor allele count in called subset genotypes. At least 1."
    min_maf: "Minimum minor allele frequency in called subset genotypes, from 0 to 0.5."
    extra_disk_gb: "Additional scratch space per chromosome task, beyond its localized input files."
  }
}

task ValidateInputs {
  input {
    File manifest
    File sample_list
    String output_prefix
    Boolean include_thresholds_in_prefix
    Int min_mac
    Float min_maf
    Int threads
    Int extra_disk_gb
  }

  command <<<
    set -euo pipefail
    echo "stage=ValidateInputs start_time=$(date -u +%FT%TZ) dimensions=one_manifest,one_sample_list"
    manifest='~{sub(manifest, "'", "'\"'\"'")}'
    samples='~{sub(sample_list, "'", "'\"'\"'")}'
    output_prefix='~{sub(output_prefix, "'", "'\"'\"'")}'
    for path in "$manifest" "$samples"; do
      if [[ "$path" == *://* || ! -f "$path" || ! -s "$path" || ! -r "$path" ]]; then
        echo "ValidateInputs localization error. Check the manifest and sample list." >&2
        exit 1
      fi
    done
    python3 - --manifest "$manifest" --samples "$samples" --output-prefix="$output_prefix" \
      ~{true="--include-thresholds-in-prefix" false="" include_thresholds_in_prefix} \
      --min-mac ~{min_mac} --min-maf ~{min_maf} \
      --threads ~{threads} --extra-disk-gb ~{extra_disk_gb} <<'PY'
    import argparse
    from decimal import Decimal
    import re

    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--output-prefix", required=True)
    parser.add_argument("--include-thresholds-in-prefix", action="store_true")
    parser.add_argument("--min-mac", type=int, required=True)
    parser.add_argument("--min-maf", type=float, required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--extra-disk-gb", type=int, required=True)
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,127}", args.output_prefix):
        raise ValueError("Use 1 to 128 characters for output_prefix. Start with a letter or digit. "
                         "Use only ASCII letters, digits, periods, underscores and hyphens.")
    if args.min_mac < 1 or not 0 <= args.min_maf <= 0.5:
        raise ValueError("Use min_mac >= 1 and min_maf between 0 and 0.5.")
    if args.threads < 1 or args.extra_disk_gb < 1:
        raise ValueError("threads and extra_disk_gb must be positive.")

    # Use one name for every chromosome and both reports. Keep small MAF values in decimal form.
    prefix = args.output_prefix
    if args.include_thresholds_in_prefix:
        maf = format(Decimal(str(args.min_maf or 0)).normalize(), "f")
        prefix += f".mac{args.min_mac}.maf{maf}"
    with open("prefix.txt", "w") as out:
        print(prefix, file=out)

    seen = set()
    with open(args.manifest, encoding="utf-8-sig") as src, open("rows.tsv", "w") as rows:
        if src.readline().rstrip("\r\n") != "chromosome\tvcf":
            raise ValueError("Expected a TSV header with chromosome and vcf columns.")
        for line_no, line in enumerate(src, 2):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 2:
                raise ValueError(f"Manifest line {line_no} must contain two columns.")
            chrom = fields[0].removeprefix("chr")
            if not re.fullmatch(r"[1-9]|1[0-9]|2[0-2]", chrom) or chrom in seen:
                raise ValueError(f"Manifest line {line_no} requires a unique autosome from 1 to 22.")
            seen.add(chrom)
            path = fields[1]
            if (not re.fullmatch(r"(gs://[^/\s]+|)/[^\x00-\x1f]+", path) or path != path.strip()
                    or not path.endswith((".vcf.gz", ".vcf.bgz", ".vcf"))):
                raise ValueError(f"Invalid VCF path on manifest line {line_no}.")
            print(chrom, path, sep="\t", file=rows)
    if not seen:
        raise ValueError("Manifest has no chromosomes.")

    ids = set()
    with open(args.samples, encoding="utf-8-sig") as src, open("samples.txt", "w") as out:
        for line_no, line in enumerate(src, 1):
            iid = line.rstrip("\r\n")
            if not iid or iid.startswith("#") or not iid.isprintable() or any(c.isspace() for c in iid):
                raise ValueError(f"Expected one sample ID per line without a header. Check line {line_no}.")
            if iid in ids:
                raise ValueError(f"Duplicate sample ID on line {line_no}.")
            ids.add(iid)
            print(iid, file=out)
    if not ids:
        raise ValueError("The sample list is empty.")
    print(f"stage=ValidateInputs dimensions=chromosomes:{len(seen)},samples:{len(ids)}")
    PY
    echo "stage=ValidateInputs outputs=rows.tsv,samples.txt,prefix.txt completion_time=$(date -u +%FT%TZ)"
  >>>

  output {
    Array[Array[String]] rows = read_tsv("rows.tsv")
    File samples = "samples.txt"
    String file_prefix = read_string("prefix.txt")
  }

  runtime {
    docker: "quay.io/biocontainers/whatshap@sha256:3dbf3142d8edbacf377592f2200be7b6afea0168ef424af76b7b94331fafb7a6"
    cpu: 1
    memory: "2 GiB"
    disks: "local-disk 10 SSD"
  }
}

task SubsetPhasedVcf {
  input {
    Int chromosome
    File? stream_vcf
    File? vcf
    File sample_list
    String billing_project
    Int min_mac
    Float min_maf
    Int threads
    Int extra_disk_gb
  }

  parameter_meta {
    stream_vcf: {description: "Stream a GCS object or read the local file if the backend supplied one.", localization_optional: true}
  }

  command <<<
    set -euo pipefail
    echo "stage=SubsetPhasedVcf start_time=$(date -u +%FT%TZ) dimensions=chr~{chromosome}"
    remote='~{sub(select_first([stream_vcf, ""]), "'", "'\"'\"'")}'
    local_vcf='~{sub(select_first([vcf, ""]), "'", "'\"'\"'")}'
    samples='~{sub(sample_list, "'", "'\"'\"'")}'
    billing='~{sub(billing_project, "'", "'\"'\"'")}'
    if [[ -z "$remote$local_vcf" || ( -n "$remote" && -n "$local_vcf" ) ]]; then
      echo "Supply exactly one chromosome VCF." >&2
      exit 1
    fi
    if [[ "$samples" == *://* || ! -f "$samples" || ! -s "$samples" || ! -r "$samples" ]]; then
      echo "SubsetPhasedVcf localization error. Check the sample list." >&2
      exit 1
    fi
    vcf="$remote$local_vcf"
    if [[ "$remote" != gs://* && ( "$vcf" == *://* || ! -f "$vcf" || ! -s "$vcf" || ! -r "$vcf" ) ]]; then
      echo "SubsetPhasedVcf localization error. Check the VCF." >&2
      exit 1
    fi
    # Leave standard input free for compressed VCF bytes.
    cat > subset.py <<'PY'
    import argparse
    import csv
    from pathlib import Path
    import re
    import sys
    import numpy as np
    import pysam

    parser = argparse.ArgumentParser()
    parser.add_argument("--chromosome", type=int, required=True)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--min-mac", type=int, required=True)
    parser.add_argument("--min-maf", type=float, required=True)
    parser.add_argument("--threads", type=int, required=True)
    args = parser.parse_args()
    chrom = str(args.chromosome)
    prefix = "chr" + chrom
    requested = Path(args.samples).read_text().splitlines()
    if not requested or len(set(requested)) != len(requested):
        raise ValueError("Expected a nonempty list of unique sample IDs.")

    def read_gt(record):
        # HTSlib has already selected the samples. Decode common GT-only records
        # in one array instead of creating a Python object per sample.
        if "GT" not in record.format:
            raise ValueError(f"Missing GT field at {prefix}:{record.pos}")
        if next(iter(record.format)) == "GT":
            raw = str(record).split("\t", 9)[9].encode("ascii")
            if len(record.format) > 1:
                raw = re.sub(rb":[^\t\n]*", b"", raw)
            if len(raw) == 4 * n:
                tokens = np.frombuffer(raw, dtype=np.uint8).reshape(n, 4)
                if (tokens[:-1, 3] == 9).all():
                    pair = tokens[:, ::2].astype(np.int16) - ord("0")
                    # A complete missing call or a homozygote has no phase ambiguity.
                    same = pair[:, 0] == pair[:, 1]
                    missing = same & (pair[:, 0] == ord(".") - ord("0"))
                    valid_sep = (tokens[:, 1] == ord("|")) | (same & (tokens[:, 1] == ord("/")))
                    if valid_sep.all() and (((pair >= 0) & (pair <= 9)) | missing[:, None]).all():
                        pair[missing] = -1
                        return pair
        # Use typed calls for multi-digit allele indices and other variable-width GTs.
        pairs = []
        for sample in record.samples.values():
            gt = sample["GT"]
            if gt in ((None, None), (None,)):
                pairs.append((-1, -1))
            elif len(gt) != 2 or None in gt:
                raise ValueError(f"Expected diploid GT or a full missing call at {prefix}:{record.pos}")
            elif gt[0] != gt[1] and not sample.phased:
                raise ValueError(f"Unphased heterozygote at {prefix}:{record.pos}")
            else:
                pairs.append(gt)
        return np.asarray(pairs, dtype=np.int32)

    # Codes 0 to 3 preserve the allele order on the two chromosome copies.
    encoded = np.array([b"0|0\t", b"0|1\t", b"1|0\t", b"1|1\t", b".|.\t"], dtype="S4")
    sequence = re.compile("[ACGTN]+", re.I)
    counts = dict(input_sites=0, original_no_alt=0, original_biallelic=0, original_multiallelic=0,
                  all_missing=0, monomorphic=0, two_alts_no_ref=0, remaining_multiallelic=0,
                  recovered_biallelic=0, non_sequence=0, below_mac=0, below_maf=0,
                  retained_sites=0, retained_recovered=0, missing_gt_retained=0)
    stream = sys.stdin.buffer if args.vcf == "-" else open(args.vcf, "rb")
    # Threaded HTSlib can hang on a pipe that ends inside a BGZF block.
    decode_threads = 1 if args.vcf == "-" else args.threads
    with stream, pysam.VariantFile(stream, threads=decode_threads) as src, \
            pysam.BGZFile(prefix + ".subset.vcf.gz", "wb") as out:
        input_samples = len(src.header.samples)
        # Intersect at the VCF header, before reading variants or computing MAC and MAF.
        ids = [iid for iid in requested if iid in src.header.samples]
        n = len(ids)
        dropped = len(requested) - n
        print(f"stage=SubsetPhasedVcf dimensions=input_samples:{input_samples},requested_samples:{len(requested)},"
              f"selected_samples:{n},dropped_samples:{dropped}", flush=True)
        if not ids:
            raise ValueError(f"No requested sample IDs are present in the VCF for {prefix}.")
        Path(prefix + ".selected.txt").write_text("\n".join(ids) + "\n")
        # Read the VCF once. HTSlib skips the unselected samples during VCF parsing.
        src.subset_samples(ids)
        index = {iid: i for i, iid in enumerate(src.header.samples)}
        if len(index) != n:
            raise ValueError("Incorrect number of selected VCF samples.")
        order = np.array([index[iid] for iid in ids])
        # Emit GT only. Full-cohort INFO fields and allele-indexed dosages are stale.
        out.write(b"##fileformat=VCFv4.2\n")
        out.write(f"##contig=<ID={prefix}>\n".encode())
        out.write(b'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write(("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ids) + "\n").encode())
        previous, contig = 0, None
        used = set()
        for rec in src:
            pos = rec.pos
            contig = contig or rec.chrom
            if rec.chrom != contig or contig not in (chrom, prefix) or pos < previous or pos < 1:
                raise ValueError(f"Expected sorted markers on chromosome {chrom} only.")
            if pos != previous:
                used.clear()
                previous = pos
            counts["input_sites"] += 1
            if counts["input_sites"] % 1000000 == 0:
                print("stage=SubsetPhasedVcf processed_sites=", counts["input_sites"], flush=True)
            alts = rec.alts or ()
            multi = len(alts) > 1
            original = "original_multiallelic" if multi else "original_biallelic"
            counts[original if alts else "original_no_alt"] += 1
            gt = read_gt(rec)
            if gt.max() > len(alts):
                raise ValueError(f"Invalid allele index at {prefix}:{pos}")
            # Bin zero holds missing alleles. The remaining bins start at REF.
            hist = np.bincount(gt.ravel() + 1)
            observed = np.flatnonzero(hist[1:])
            if len(observed) == 0:
                counts["all_missing"] += 1
                continue
            if len(observed) == 1:
                counts["monomorphic"] += 1
                continue
            if len(observed) > 2:
                counts["remaining_multiallelic"] += 1
                continue
            if observed[0] != 0:
                counts["two_alts_no_ref"] += 1
                continue

            alt_index = observed[1]
            ref, alt = rec.ref, alts[alt_index - 1]
            counts["recovered_biallelic"] += int(multi)
            if not sequence.fullmatch(ref) or not sequence.fullmatch(alt) or ref.upper() == alt.upper():
                counts["non_sequence"] += 1
                continue
            mac = min(hist[1], hist[alt_index + 1])
            an = 2 * n - hist[0]
            if mac < args.min_mac:
                counts["below_mac"] += 1
                continue
            if mac / an < args.min_maf:
                counts["below_maf"] += 1
                continue

            name = f"{prefix}:{pos}_{ref}_{alt}"
            if name in used:
                raise ValueError(f"Duplicate retained variant at {prefix}:{pos} after ALT trimming.")
            used.add(name)
            code = (gt[:, 0] == alt_index).astype(np.uint8) * 2 + (gt[:, 1] == alt_index)
            code[gt[:, 0] < 0] = 4
            out.write(f"{prefix}\t{pos}\t{name}\t{ref}\t{alt}\t.\t.\t.\tGT\t".encode())
            out.write(encoded[code[order]].tobytes()[:-1] + b"\n")
            counts["retained_sites"] += 1
            counts["retained_recovered"] += int(multi)
            counts["missing_gt_retained"] += int(hist[0] // 2)

    row = dict(chromosome=chrom, input_samples=input_samples, requested_samples=len(requested),
               selected_samples=n, dropped_samples=dropped, min_mac=args.min_mac, min_maf=args.min_maf, **counts)
    with open(prefix + ".qc.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=row, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
    print("stage=SubsetPhasedVcf", counts)
    if not counts["retained_sites"]:
        raise ValueError(f"No eligible biallelic sites for {prefix}. Check the samples and thresholds.")
    PY
    args=(--chromosome ~{chromosome} --samples "$samples" --min-mac ~{min_mac} --min-maf ~{min_maf} --threads ~{threads})
    if [[ "$remote" == gs://* ]]; then
      echo "stage=SubsetPhasedVcf source=gcs_stream"
      gcs_args=(--uri "$remote")
      if [[ -n "$billing" ]]; then
        gcs_args+=(--billing-project "$billing")
      fi
      # pipefail ensures a failed download fails the task even after complete variant rows.
      python3 - "${gcs_args[@]}" <<'PY' | python3 subset.py --vcf - "${args[@]}"
    import argparse
    import base64
    from contextlib import closing
    import hashlib
    import http.client
    import json
    import re
    import sys
    import time
    from urllib.parse import quote, urlencode

    parser = argparse.ArgumentParser()
    parser.add_argument("--uri", required=True)
    parser.add_argument("--billing-project")
    args = parser.parse_args()
    match = re.fullmatch(r"gs://([a-z0-9][a-z0-9._-]+)/([^\x00-\x1f]+\.vcf(?:\.gz|\.bgz)?)", args.uri)
    if not match:
        sys.exit("SubsetPhasedVcf localization error. Expected a GCS VCF object.")
    bucket, name = match.groups()
    path = "/storage/v1/b/" + bucket + "/o/" + quote(name, safe="")

    def check_status(response, expected, service):
        if response.status == expected:
            return
        if response.status in (401, 408, 429) or 500 <= response.status < 600:
            raise ConnectionError(f"{service} HTTP {response.status}")
        sys.exit(f"{service} HTTP {response.status}. Check task identity, object access and billing_project.")

    def access_token():
        # Only contact the VM metadata server. Never pass credentials through argv or logs.
        with closing(http.client.HTTPConnection("metadata.google.internal", timeout=10)) as vm:
            vm.request("GET", "/computeMetadata/v1/instance/service-accounts/default/token",
                       headers={"Metadata-Flavor": "Google"})
            with closing(vm.getresponse()) as response:
                check_status(response, 200, "VM metadata")
                return json.load(response)["access_token"]

    def get(client, token, query, offset=0):
        if args.billing_project:
            query["userProject"] = args.billing_project
        headers = {"Authorization": "Bearer " + token}
        if "alt" in query:
            # Keep compressed bytes intact even if GCS has Content-Encoding: gzip.
            headers["Accept-Encoding"] = "gzip"
        if offset:
            headers["Range"] = f"bytes={offset}-"
        client.request("GET", path + "?" + urlencode(query), headers=headers)
        return client.getresponse()

    # Pin the object version before sending bytes to HTSlib. Resume at the first unsent byte.
    offset = 0
    generation = None
    digest = hashlib.md5(usedforsecurity=False)
    # HTSlib cannot seek to verify the final BGZF block on a pipe.
    bgzf_eof = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
    tail = b""
    for attempt in range(4):
        try:
            token = access_token()
            with closing(http.client.HTTPSConnection("storage.googleapis.com", timeout=120)) as gcs:
                if generation is None:
                    with closing(get(gcs, token, {"fields": "generation,size,md5Hash"})) as response:
                        check_status(response, 200, "GCS metadata")
                        meta = json.load(response)
                    size = int(meta["size"])
                    generation = int(meta["generation"])
                    if size <= 0 or generation <= 0:
                        sys.exit("Expected a nonempty GCS object with a valid generation.")
                query = {"alt": "media", "generation": generation}
                with closing(get(gcs, token, query, offset)) as response:
                    check_status(response, 206 if offset else 200, "GCS download")
                    if offset and response.getheader("Content-Range") != f"bytes {offset}-{size-1}/{size}":
                        sys.exit("GCS returned an incorrect byte range.")
                    while offset < size:
                        block = response.read(min(1024 * 1024, size - offset))
                        if not block:
                            raise ConnectionError("Short GCS read")
                        sys.stdout.buffer.write(block)
                        tail = (tail + block[-28:])[-28:]
                        if meta.get("md5Hash"):
                            digest.update(block)
                        offset += len(block)
            break
        except BrokenPipeError:
            raise
        except (OSError, http.client.HTTPException) as error:
            if attempt == 3:
                sys.exit(f"GCS stream failed after four attempts at byte {offset} ({type(error).__name__}).")
            print(f"stage=SubsetPhasedVcf retry={attempt+1} offset={offset}", file=sys.stderr)
            time.sleep(2 ** attempt)
    if meta.get("md5Hash") and base64.b64encode(digest.digest()).decode() != meta["md5Hash"]:
        sys.exit("GCS object checksum mismatch.")
    if name.endswith((".gz", ".bgz")) and tail != bgzf_eof:
        sys.exit("Missing BGZF EOF marker. The source VCF may be truncated.")
    sys.stdout.buffer.flush()
    print(f"stage=SubsetPhasedVcf streamed_bytes={offset} generation={generation}", file=sys.stderr)
    PY
    else
      echo "stage=SubsetPhasedVcf source=local_file"
      python3 subset.py --vcf "$vcf" "${args[@]}"
    fi
    echo "stage=SubsetPhasedVcf outputs=chr~{chromosome}.subset.vcf.gz,chr~{chromosome}.qc.tsv,chr~{chromosome}.selected.txt completion_time=$(date -u +%FT%TZ)"
  >>>

  output {
    File subset_vcf = "chr~{chromosome}.subset.vcf.gz"
    File selected_samples = "chr~{chromosome}.selected.txt"
    File qc = "chr~{chromosome}.qc.tsv"
  }

  runtime {
    # WhatsHap 2.8 supplies pysam and NumPy.
    docker: "quay.io/biocontainers/whatshap@sha256:3dbf3142d8edbacf377592f2200be7b6afea0168ef424af76b7b94331fafb7a6"
    cpu: threads
    memory: "16 GiB"
    # Only the full-localization input contributes the source size to the disk request.
    disks: "local-disk ~{ceil(size(vcf, 'GB') + size(sample_list, 'GB')) + extra_disk_gb} SSD"
  }
}

task MakePlink {
  input {
    Int chromosome
    String output_prefix
    File vcf
    File sample_list
    File qc
    Int threads
    Int extra_disk_gb
  }

  command <<<
    set -euo pipefail
    prefix='~{sub(output_prefix, "'", "'\"'\"'")}.chr~{chromosome}'
    echo "stage=MakePlink start_time=$(date -u +%FT%TZ) dimensions=$prefix"
    vcf='~{sub(vcf, "'", "'\"'\"'")}'
    samples='~{sub(sample_list, "'", "'\"'\"'")}'
    qc='~{sub(qc, "'", "'\"'\"'")}'
    for path in "$vcf" "$samples" "$qc"; do
      if [[ "$path" == *://* || ! -f "$path" || ! -s "$path" || ! -r "$path" ]]; then
        echo "MakePlink localization error. Check the subset VCF, sample list and QC table." >&2
        exit 1
      fi
    done
    plink2 --vcf "$vcf" --make-pgen --output-chr chrM --threads ~{threads} --memory 6000 --out "$prefix"
    test -s "$prefix.pgen"
    awk 'NR == 1 { col = ($1 == "#FID" ? 2 : 1); next } {print $col}' "$prefix.psam" > output.ids
    if ! cmp -s "$samples" output.ids; then
      echo "PLINK changed the sample IDs or order." >&2
      exit 1
    fi
    # Check the count and the IDs rebuilt from the retained REF and ALT.
    awk -v chr="chr~{chromosome}" '
      NR == FNR {
        if (FNR == 1) {for (i=1; i<=NF; i++) if ($i == "retained_sites") col=i}
        else if (FNR == 2 && col && "chr" $1 == chr) expected=$col
        next
      }
      !/^#/ {
        if ($1 != chr || $5 ~ /,/ || $3 != chr ":" $2 "_" $4 "_" $5) bad=1
        n++
      }
      END {exit (bad || !n || n != expected)}
    ' "$qc" "$prefix.pvar" || { echo "PLINK changed the variant count, chromosome or alleles." >&2; exit 1; }
    cp "$qc" "$prefix.verified.tsv"
    echo "stage=MakePlink outputs=$prefix.pgen,$prefix.pvar,$prefix.psam,$prefix.log,$prefix.verified.tsv completion_time=$(date -u +%FT%TZ)"
  >>>

  output {
    File pgen = "~{output_prefix}.chr~{chromosome}.pgen"
    File pvar = "~{output_prefix}.chr~{chromosome}.pvar"
    File psam = "~{output_prefix}.chr~{chromosome}.psam"
    File log = "~{output_prefix}.chr~{chromosome}.log"
    File report = "~{output_prefix}.chr~{chromosome}.verified.tsv"
  }

  runtime {
    # PLINK 2.0.0a.6.9
    docker: "quay.io/biocontainers/plink2@sha256:dcecc52e8c9ab7ca2ba61b02b4bbadf13b62251b3ea1e1380c3d044cc27d0427"
    cpu: threads
    memory: "8 GiB"
    disks: "local-disk ~{ceil(2 * size(vcf, 'GB') + size(sample_list, 'GB') + size(qc, 'GB')) + extra_disk_gb} SSD"
  }
}

task CollectQc {
  input {
    Array[File] reports
    Array[File] selected_lists
    File sample_list
    String output_prefix
  }

  command <<<
    set -euo pipefail
    echo "stage=CollectQc start_time=$(date -u +%FT%TZ) dimensions=chromosomes:~{length(reports)}"
    samples='~{sub(sample_list, "'", "'\"'\"'")}'
    prefix='~{sub(output_prefix, "'", "'\"'\"'")}.phased_vcf'
    python3 - --reports '~{write_lines(reports)}' --selected-lists '~{write_lines(selected_lists)}' \
      --samples "$samples" --prefix "$prefix" --count ~{length(reports)} <<'PY'
    import argparse
    import csv
    from pathlib import Path

    parser = argparse.ArgumentParser()
    parser.add_argument("--reports", required=True)
    parser.add_argument("--selected-lists", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--count", type=int, required=True)
    args = parser.parse_args()

    def localized(name):
        p = Path(name)
        if "://" in name or not p.is_file() or not p.stat().st_size:
            raise ValueError("CollectQc localization error. Expected a nonempty local file.")
        with p.open("rb") as f:
            f.read(1)
        return p

    paths = localized(args.reports).read_text().splitlines()
    selected_paths = localized(args.selected_lists).read_text().splitlines()
    requested = localized(args.samples).read_text().splitlines()
    if not paths or len(paths) != args.count or len(selected_paths) != args.count:
        raise ValueError("Expected one report and one selected sample list per chromosome.")
    absent_ids = set()
    rows = []
    seen = set()
    outcomes = ("all_missing", "monomorphic", "two_alts_no_ref", "remaining_multiallelic",
                "non_sequence", "below_mac", "below_maf", "retained_sites")
    with open(args.prefix + ".dropped_samples.tsv", "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["chromosome", "sample_id"])
        for path, selected_path in zip(paths, selected_paths):
            with localized(path).open() as f:
                row, = csv.DictReader(f, delimiter="\t")
            if row["chromosome"] in seen:
                raise ValueError("Duplicate chromosome in the QC reports.")
            seen.add(row["chromosome"])
            if rows and (row.keys() != rows[0].keys() or
                         any(row[k] != rows[0][k] for k in ("min_mac", "min_maf"))):
                raise ValueError("QC columns or thresholds differ across chromosomes.")
            selected = localized(selected_path).read_text().splitlines()
            kept = set(selected)
            if not selected or selected != [iid for iid in requested if iid in kept]:
                raise ValueError("Invalid selected sample IDs or order.")
            if (int(row["requested_samples"]) != len(requested) or int(row["selected_samples"]) != len(kept)
                    or int(row["dropped_samples"]) != len(requested) - len(kept)):
                raise ValueError("Sample counts do not match the QC report.")
            for iid in requested:
                if iid not in kept:
                    writer.writerow([row["chromosome"], iid])
                    absent_ids.add(iid)
            sites = int(row["input_sites"])
            if (sites != sum(int(row[k]) for k in outcomes) or
                    sites != sum(int(row[k]) for k in ("original_no_alt", "original_biallelic", "original_multiallelic"))):
                raise ValueError("QC categories do not account for all input records.")
            rows.append(row)

    # Count a missing participant once across the whole manifest.
    total = dict(rows[0], chromosome="TOTAL", selected_samples=len(requested) - len(absent_ids),
                 dropped_samples=len(absent_ids))
    if len({row["input_samples"] for row in rows}) != 1:
        total["input_samples"] = "NA"
    for name in total:
        if name not in ("chromosome", "input_samples", "requested_samples", "selected_samples", "dropped_samples", "min_mac", "min_maf"):
            total[name] = sum(int(row[name]) for row in rows)
    with open(args.prefix + ".qc.tsv", "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=total, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        writer.writerow(total)
    PY
    echo "stage=CollectQc outputs=$prefix.qc.tsv,$prefix.dropped_samples.tsv completion_time=$(date -u +%FT%TZ)"
  >>>

  output {
    File qc_report = "~{output_prefix}.phased_vcf.qc.tsv"
    File dropped_samples = "~{output_prefix}.phased_vcf.dropped_samples.tsv"
  }

  runtime {
    docker: "quay.io/biocontainers/whatshap@sha256:3dbf3142d8edbacf377592f2200be7b6afea0168ef424af76b7b94331fafb7a6"
    cpu: 1
    memory: "2 GiB"
    disks: "local-disk 10 SSD"
  }
}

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
    Int chunk_size_mb = 10
    String billing_project = ""
    Int extraction_cpu = 2
    Int extraction_memory_gb = 4
    Int extraction_extra_disk_gb = 20
    Int extraction_preemptible = 0
    Int threads = 4
    Int extra_disk_gb = 100
  }

  call ValidateInputs {
    input:
      manifest = manifest,
      sample_list = sample_list,
      stream_gcs = stream_gcs, billing_project = billing_project,
      output_prefix = output_prefix,
      include_thresholds_in_prefix = include_thresholds_in_prefix,
      min_mac = min_mac, min_maf = min_maf,
      extraction_cpu = extraction_cpu, extraction_memory_gb = extraction_memory_gb,
      extraction_extra_disk_gb = extraction_extra_disk_gb, extraction_preemptible = extraction_preemptible,
      threads = threads, extra_disk_gb = extra_disk_gb, chunk_size_mb = chunk_size_mb
  }

  # GRCh38 primary autosomes in chromosome order. Use the same lengths for planning and progress.
  Array[Int] grch38_lengths = [
    248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
    159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
    114364328, 107043718, 101991189, 90338345, 83257441, 80373285,
    58617616, 64444167, 46709983, 50818468
  ]
  scatter (row in ValidateInputs.rows) {
    Int chromosome = row[0]
    Int chromosome_index = chromosome - 1
    Int chromosome_length = grch38_lengths[chromosome_index]
    # Keep File inputs separate because Cromwell sets localization policy per input.
    File vcf = row[1]  # !FileCoercion
    # ValidateInputs resolves every streaming index before scheduling any chromosomes.
    Boolean indexed = stream_gcs && chunk_size_mb > 0
    if (indexed) {
      File index_file = row[2]  # !FileCoercion
      call PrepareRegions {
        input:
          chromosome = chromosome, chromosome_length = chromosome_length, chunk_size_mb = chunk_size_mb,
          remote = sub(row[1], "^gs://", "") != row[1],
          stream_vcf = vcf, index_file = index_file
      }
    }

    Int chunk_count = select_first([PrepareRegions.count, 1])
    # Cromwell implements a nested scatter as a subworkflow. Pass concrete arrays across
    # that boundary and create the optional File values inside the region scatter.
    Array[File] indexes = select_all([PrepareRegions.region_index])
    scatter (part in range(chunk_count)) {
      if (stream_gcs) {
        File for_streaming = vcf
      }
      if (!stream_gcs) {
        File for_localization = vcf
      }
      if (indexed) {
        File part_index = indexes[0]
      }
      call SubsetPhasedVcf {
        input:
          chromosome_length = chromosome_length,
          chromosome = chromosome, stream_vcf = for_streaming, vcf = for_localization,
          index_file = part_index, chunk_index = part,
          chunk_count = chunk_count, chunk_size_mb = chunk_size_mb,
          sample_list = ValidateInputs.samples, billing_project = billing_project,
          min_mac = min_mac, min_maf = min_maf,
          threads = extraction_cpu, memory_gb = extraction_memory_gb,
          extra_disk_gb = extraction_extra_disk_gb, preemptible_attempts = extraction_preemptible
      }
    }
    if (indexed) {
      call GatherRegions {
        input:
          chromosome = chromosome, chunk_size_mb = chunk_size_mb,
          vcfs = SubsetPhasedVcf.subset_vcf, reports = SubsetPhasedVcf.qc,
          selected_lists = SubsetPhasedVcf.selected_samples, extra_disk_gb = extra_disk_gb
      }
    }

    File selected = select_first([GatherRegions.selected_samples, SubsetPhasedVcf.selected_samples[0]])
    call MakePlink {
      input:
        chromosome = chromosome, sample_list = selected,
        vcf = select_first([GatherRegions.subset_vcf, SubsetPhasedVcf.subset_vcf[0]]),
        qc = select_first([GatherRegions.qc, SubsetPhasedVcf.qc[0]]),
        output_prefix = ValidateInputs.file_prefix,
        threads = threads, extra_disk_gb = extra_disk_gb
    }
  }

  call CollectQc {
    input:
      reports = MakePlink.report,
      selected_lists = selected,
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
    manifest: "TSV with chromosome and vcf columns. Optional index paths override automatic .tbi and .csi lookup."
    sample_list: "One requested ID per line, without a header. Retain matching IDs in this order. Report absent IDs per chromosome."
    output_prefix: "Required base name for PLINK files, logs and reports. With the default filters, RNA.v9 gives RNA.v9.mac1.maf0.chr22.pgen."
    include_thresholds_in_prefix: "Append .macX.mafY using min_mac and min_maf. Set to false to use only the base name."
    stream_gcs: "Require an index for every streamed BGZF VCF. Set false for one full download per chromosome without index lookup."
    chunk_size_mb: "Region width in decimal megabases. Zero requests one sequential read. Streaming still requires an index."
    billing_project: "Optional Google Cloud project ID for Requester Pays index checks and VCF reads."
    min_mac: "Minimum minor allele count in called subset genotypes. At least 1."
    min_maf: "Minimum minor allele frequency in called subset genotypes, from 0 to 0.5."
    extraction_cpu: "vCPUs per VCF extraction task. Use a positive integer."
    extraction_memory_gb: "RAM in GiB per VCF extraction task. Use a positive integer."
    extraction_extra_disk_gb: "Extra SSD space in GB per VCF extraction task, in addition to localized inputs."
    extraction_preemptible: "Number of preemptible attempts per extraction task before switching to a standard VM. Zero uses standard VMs only."
    threads: "vCPUs and threads for PLINK 2 only. Use extraction_cpu for VCF extraction."
    extra_disk_gb: "Additional SSD space in GB for gather and PLINK 2. Use extraction_extra_disk_gb for VCF extraction."
  }
}

task ValidateInputs {
  input {
    File manifest
    File sample_list
    Boolean stream_gcs
    String billing_project
    String output_prefix
    Int chunk_size_mb
    Boolean include_thresholds_in_prefix
    Int min_mac
    Float min_maf
    Int extraction_cpu
    Int extraction_memory_gb
    Int extraction_extra_disk_gb
    Int extraction_preemptible
    Int threads
    Int extra_disk_gb
  }

  # A GCS index can change independently of the manifest. Repeat the lookup on each run.
  meta {
    volatile: true
  }

  command <<<
    set -euo pipefail
    echo "stage=ValidateInputs start_time=$(date -u +%FT%TZ) dimensions=one_manifest,one_sample_list"
    manifest='~{sub(manifest, "'", "'\"'\"'")}'
    samples='~{sub(sample_list, "'", "'\"'\"'")}'
    output_prefix='~{sub(output_prefix, "'", "'\"'\"'")}'
    billing='~{sub(billing_project, "'", "'\"'\"'")}'
    for path in "$manifest" "$samples"; do
      if [[ "$path" == *://* || ! -f "$path" || ! -s "$path" || ! -r "$path" ]]; then
        echo "ValidateInputs localization error. Check the manifest and sample list." >&2
        exit 1
      fi
    done
    options=(--manifest "$manifest" --samples "$samples" --output-prefix="$output_prefix")
    if ~{true="true" false="false" stream_gcs}; then
      options+=(--stream-gcs)
      if [[ -n "$billing" ]]; then
        options+=(--billing-project="$billing")
      fi
    fi
    python3 - "${options[@]}" \
      ~{true="--include-thresholds-in-prefix" false="" include_thresholds_in_prefix} \
      --min-mac ~{min_mac} --min-maf ~{min_maf} \
      --extraction-cpu ~{extraction_cpu} --extraction-memory-gb ~{extraction_memory_gb} \
      --extraction-extra-disk-gb ~{extraction_extra_disk_gb} --extraction-preemptible ~{extraction_preemptible} \
      --chunk-size-mb ~{chunk_size_mb} --threads ~{threads} --extra-disk-gb ~{extra_disk_gb} <<'PY'
    import argparse
    from contextlib import closing
    from decimal import Decimal
    from functools import lru_cache
    import http.client
    import json
    import re
    import time
    from urllib.parse import quote, urlencode

    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--output-prefix", required=True)
    parser.add_argument("--stream-gcs", action="store_true")
    parser.add_argument("--billing-project")
    parser.add_argument("--include-thresholds-in-prefix", action="store_true")
    parser.add_argument("--min-mac", type=int, required=True)
    parser.add_argument("--min-maf", type=float, required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--chunk-size-mb", type=int, required=True)
    parser.add_argument("--extra-disk-gb", type=int, required=True)
    parser.add_argument("--extraction-cpu", type=int, required=True)
    parser.add_argument("--extraction-memory-gb", type=int, required=True)
    parser.add_argument("--extraction-extra-disk-gb", type=int, required=True)
    parser.add_argument("--extraction-preemptible", type=int, required=True)
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,127}", args.output_prefix):
        raise ValueError("Use 1 to 128 characters for output_prefix. Start with a letter or digit. "
                         "Use only ASCII letters, digits, periods, underscores and hyphens.")
    if args.min_mac < 1 or not 0 <= args.min_maf <= 0.5:
        raise ValueError("Use min_mac >= 1 and min_maf between 0 and 0.5.")
    if args.chunk_size_mb < 0:
        raise ValueError("chunk_size_mb must be zero or positive.")
    if args.threads < 1 or args.extra_disk_gb < 1:
        raise ValueError("threads and extra_disk_gb must be positive.")
    for name in ("extraction_cpu", "extraction_memory_gb", "extraction_extra_disk_gb"):
        if getattr(args, name) < 1:
            raise ValueError(f"{name} must be positive.")
    if args.extraction_preemptible < 0:
        raise ValueError("extraction_preemptible must be zero or positive.")

    # Use one name for every chromosome and both reports. Keep small MAF values in decimal form.
    prefix = args.output_prefix
    if args.include_thresholds_in_prefix:
        maf = format(Decimal(str(args.min_maf or 0)).normalize(), "f")
        prefix += f".mac{args.min_mac}.maf{maf}"
    with open("prefix.txt", "w") as out:
        print(prefix, file=out)

    entries = {}
    with open(args.manifest, encoding="utf-8-sig") as src:
        header = src.readline().rstrip("\r\n").split("\t")
        if header not in (["chromosome", "vcf"], ["chromosome", "vcf", "index"]):
            raise ValueError("Expected a TSV header with chromosome, vcf and optional index columns.")
        for line_no, line in enumerate(src, 2):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != len(header):
                raise ValueError(f"Manifest line {line_no} does not match its header.")
            chrom = fields[0].removeprefix("chr")
            if not re.fullmatch(r"[1-9]|1[0-9]|2[0-2]", chrom) or chrom in entries:
                raise ValueError(f"Manifest line {line_no} requires a unique autosome from 1 to 22.")
            path = fields[1]
            if (not re.fullmatch(r"(gs://[^/\s]+|)/[^\x00-\x1f]+", path) or path != path.strip()
                    or not path.endswith((".vcf.gz", ".vcf.bgz", ".vcf"))):
                raise ValueError(f"Invalid VCF path on manifest line {line_no}.")
            index = fields[2] if len(fields) == 3 else ""
            if (args.stream_gcs or index) and not path.endswith((".vcf.gz", ".vcf.bgz")):
                raise ValueError(f"Expected a BGZF VCF for indexed or streaming input on manifest line {line_no}.")
            if index and (index != index.strip() or not re.fullmatch(r"(gs://[^/\s]+|)/[^\x00-\x1f]+\.(tbi|csi)", index)):
                raise ValueError(f"Expected a .tbi or .csi index on manifest line {line_no}.")
            entries[chrom] = (path, index)
    if not entries:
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
    print(f"stage=ValidateInputs dimensions=chromosomes:{len(entries)},samples:{len(ids)}", flush=True)

    def check_status(response, service):
        if response.status == 200:
            return
        if response.status in (401, 408, 429) or 500 <= response.status < 600:
            raise ConnectionError(f"{service} HTTP {response.status}")
        raise RuntimeError(f"{service} HTTP {response.status}. Check task identity, object access and billing_project.")

    @lru_cache(maxsize=1)
    def access_token():
        with closing(http.client.HTTPConnection("metadata.google.internal", timeout=10)) as vm:
            vm.request("GET", "/computeMetadata/v1/instance/service-accounts/default/token",
                       headers={"Metadata-Flavor": "Google"})
            with closing(vm.getresponse()) as response:
                check_status(response, "VM metadata")
                return json.load(response)["access_token"]

    def index_exists(uri):
        # Query only object metadata. Cromwell localizes the selected File in PrepareRegions.
        bucket, name = uri.removeprefix("gs://").split("/", 1)
        query = {"fields": "size"}
        if args.billing_project:
            query["userProject"] = args.billing_project
        path = f"/storage/v1/b/{quote(bucket, safe='')}/o/{quote(name, safe='')}?{urlencode(query)}"
        for attempt in range(4):
            try:
                with closing(http.client.HTTPSConnection("storage.googleapis.com", timeout=30)) as gcs:
                    gcs.request("GET", path, headers={"Authorization": "Bearer " + access_token()})
                    with closing(gcs.getresponse()) as response:
                        if response.status == 404:
                            return False
                        check_status(response, f"GCS index {uri}")
                        if int(json.load(response)["size"]) <= 0:
                            raise ValueError(f"Empty GCS index {uri}.")
                        return True
            except (OSError, http.client.HTTPException) as error:
                access_token.cache_clear()
                if attempt == 3:
                    raise RuntimeError(f"Index lookup failed for {uri} after four attempts.") from error
                print(f"stage=ValidateInputs index_lookup_retry={attempt+1}", flush=True)
                time.sleep(2 ** attempt)

    def resolve_index(chrom, path, index):
        if not path.startswith("gs://"):
            # A manifest path is not a localized input in this task.
            if not index:
                raise ValueError(f"Supply an explicit index for local chr{chrom} or set stream_gcs=false.")
            return index
        if index and not index.startswith("gs://"):
            raise ValueError(f"Expected a gs:// index for the GCS VCF on chr{chrom}.")
        candidates = [index] if index else [path + ".tbi", path + ".csi"]
        for uri in candidates:
            if index_exists(uri):
                return uri
        raise ValueError(f"No index found for chr{chrom}. Checked {' and '.join(candidates)}. "
                         "Supply a matching index or set stream_gcs=false to download the full VCF.")

    resolved = []
    for chrom, (path, index) in entries.items():
        if args.stream_gcs:
            source = "manifest" if index else "discovered"
            index = resolve_index(chrom, path, index)
            mode = "indexed" if args.chunk_size_mb else "sequential"
            print(f"stage=ValidateInputs chromosome={chrom} index_source={source} "
                  f"index_type={index.rsplit('.', 1)[1]} mode={mode}", flush=True)
            resolved.append([chrom, path, index])
        else:
            print(f"stage=ValidateInputs chromosome={chrom} mode=localized", flush=True)
            resolved.append([chrom, path])
    with open("rows.tsv", "w") as rows:
        for fields in resolved:
            print(*fields, sep="\t", file=rows)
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

task PrepareRegions {
  input {
    Int chromosome
    Int chromosome_length
    Int chunk_size_mb
    Boolean remote
    File stream_vcf
    File index_file
  }

  parameter_meta {
    stream_vcf: {description: "Check for GCS streaming support before scattering.", localization_optional: true}
  }

  command <<<
    set -euo pipefail
    echo "stage=PrepareRegions start_time=$(date -u +%FT%TZ) dimensions=chr~{chromosome},chunk_size_mb:~{chunk_size_mb}"
    vcf='~{sub(stream_vcf, "'", "'\"'\"'")}'
    index='~{sub(index_file, "'", "'\"'\"'")}'
    if [[ "$index" == *://* || ! -f "$index" || ! -r "$index" || ! -s "$index" ]]; then
      echo "PrepareRegions localization error. Check the VCF index." >&2
      exit 1
    fi
    if ~{true="true" false="false" remote}; then
      if [[ "$vcf" != gs://* ]]; then
        echo "PrepareRegions localization error. This backend localized the VCF. Set stream_gcs=false to read it once." >&2
        exit 1
      fi
    elif [[ "$vcf" == *://* || ! -f "$vcf" || ! -r "$vcf" || ! -s "$vcf" ]]; then
      echo "PrepareRegions localization error. Check the VCF." >&2
      exit 1
    fi
    python3 - --chromosome-length ~{chromosome_length} --chunk-size-mb ~{chunk_size_mb} --index "$index" <<'PY'
    import argparse
    import gzip
    from pathlib import Path
    import shutil

    parser = argparse.ArgumentParser()
    parser.add_argument("--chromosome-length", type=int, required=True)
    parser.add_argument("--chunk-size-mb", type=int, required=True)
    parser.add_argument("--index", required=True)
    args = parser.parse_args()
    width = args.chunk_size_mb * 1000000
    count = (args.chromosome_length + width - 1) // width
    with gzip.open(args.index, "rb") as f:
        if f.read(4) not in (b"TBI\x01", b"CSI\x01"):
            raise ValueError("Expected a tabix TBI or CSI index.")
        while f.read(1024 * 1024):
            pass  # verify the gzip checksum before scheduling the scatter
    # Share one fixed copy of the index across all region calls.
    shutil.copyfile(args.index, "source.index")
    Path("count.txt").write_text(f"{count}\n")
    print(f"stage=PrepareRegions regions={count}")
    PY
    echo "stage=PrepareRegions outputs=source.index,count.txt completion_time=$(date -u +%FT%TZ)"
  >>>

  output {
    Int count = read_int("count.txt")
    File region_index = "source.index"
  }

  runtime {
    docker: "quay.io/biocontainers/whatshap@sha256:3dbf3142d8edbacf377592f2200be7b6afea0168ef424af76b7b94331fafb7a6"
    cpu: 1
    memory: "2 GiB"
    disks: "local-disk ~{10 + ceil(2 * size(index_file, 'GB'))} SSD"
  }
}

task SubsetPhasedVcf {
  input {
    Int chromosome
    Int chromosome_length
    File? stream_vcf
    File? vcf
    File? index_file
    Int chunk_index
    Int chunk_count
    Int chunk_size_mb
    File sample_list
    String billing_project
    Int min_mac
    Float min_maf
    Int threads
    Int memory_gb
    Int extra_disk_gb
    Int preemptible_attempts
  }

  parameter_meta {
    stream_vcf: {description: "Stream a GCS object or read the local file if the backend supplied one.", localization_optional: true}
  }

  command <<<
    set -euo pipefail
    echo "stage=SubsetPhasedVcf start_time=$(date -u +%FT%TZ) dimensions=chr~{chromosome}"
    echo "stage=SubsetPhasedVcf requested_cpu=~{threads} memory_gib=~{memory_gb} extra_disk_gb=~{extra_disk_gb} preemptible_attempts=~{preemptible_attempts}"
    remote='~{sub(select_first([stream_vcf, ""]), "'", "'\"'\"'")}'
    local_vcf='~{sub(select_first([vcf, ""]), "'", "'\"'\"'")}'
    index='~{sub(select_first([index_file, ""]), "'", "'\"'\"'")}'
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
    if [[ -n "$index" && ( "$index" == *://* || ! -f "$index" || ! -s "$index" || ! -r "$index" ) ]]; then
      echo "SubsetPhasedVcf localization error. Check the VCF index." >&2
      exit 1
    fi
    cat > gcs_reader.py <<'PY'
    """Use the task identity for sequential and seekable reads of a single GCS object."""
    import argparse
    import base64
    from contextlib import closing, contextmanager, nullcontext
    import hashlib
    import http.client
    import http.server
    import json
    import os
    import re
    import subprocess
    import sys
    import threading
    import time
    from urllib.parse import quote, urlencode

    BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


    def check_status(response, expected, service):
        if response.status == expected:
            return
        if response.status in (401, 408, 429) or 500 <= response.status < 600:
            raise ConnectionError(f"{service} HTTP {response.status}")
        raise RuntimeError(f"{service} HTTP {response.status}. Check task identity, object access and billing_project.")


    def access_token():
        with closing(http.client.HTTPConnection("metadata.google.internal", timeout=10)) as vm:
            vm.request("GET", "/computeMetadata/v1/instance/service-accounts/default/token",
                       headers={"Metadata-Flavor": "Google"})
            with closing(vm.getresponse()) as response:
                check_status(response, 200, "VM metadata")
                return json.load(response)["access_token"]


    class GcsObject:
        def __init__(self, uri, billing):
            match = re.fullmatch(r"gs://([a-z0-9][a-z0-9._-]+)/([^\x00-\x1f]+\.vcf(?:\.gz|\.bgz)?)", uri)
            if not match:
                raise RuntimeError("SubsetPhasedVcf localization error. Expected a GCS VCF object.")
            bucket, self.name = match.groups()
            self.path = "/storage/v1/b/" + bucket + "/o/" + quote(self.name, safe="")
            self.billing = billing
            self.token = None
            self.bytes = 0
            self.meta = json.loads(b"".join(self.download()))
            self.size = int(self.meta["size"])
            self.generation = int(self.meta["generation"])
            if min(self.size, self.generation) <= 0:
                raise RuntimeError("Expected a nonempty GCS object with a valid generation.")

        def download(self, offset=None, end=None, connection=None):
            # No offset requests metadata. Media reads pin the generation and resume at the first unsent byte.
            for attempt in range(4):
                try:
                    token = self.token or access_token()
                    self.token = token
                    headers = {"Authorization": "Bearer " + token}
                    query = {"userProject": self.billing} if self.billing else {}
                    if offset is None:
                        query["fields"] = "generation,size,md5Hash"
                    else:
                        query.update(alt="media", generation=self.generation)
                        headers["Accept-Encoding"] = "gzip"
                        if offset or end is not None:
                            headers["Range"] = f"bytes={offset}-" + (str(end - 1) if end is not None else "")
                    client = nullcontext(connection) if connection else closing(
                        http.client.HTTPSConnection("storage.googleapis.com", timeout=120))
                    with client as gcs:
                        gcs.request("GET", self.path + "?" + urlencode(query), headers=headers)
                        with closing(gcs.getresponse()) as response:
                            if offset is None:
                                check_status(response, 200, "GCS metadata")
                                yield response.read()
                                return
                            stop = self.size if end is None else end
                            partial = "Range" in headers
                            check_status(response, 206 if partial else 200, "GCS download")
                            if partial and response.getheader("Content-Range") != f"bytes {offset}-{stop-1}/{self.size}":
                                raise RuntimeError("GCS returned an incorrect byte range.")
                            while offset < stop:
                                data = response.read(min(1024 * 1024, stop - offset))
                                if not data:
                                    raise ConnectionError("Short GCS read")
                                offset += len(data)
                                self.bytes += len(data)
                                yield data
                    return
                except (OSError, http.client.HTTPException) as error:
                    if connection:
                        connection.close()
                    self.token = None
                    if attempt == 3:
                        raise RuntimeError(f"GCS stream failed after four attempts at byte {offset} ({type(error).__name__}).")
                    print(f"stage=SubsetPhasedVcf retry={attempt+1} offset={offset}", file=sys.stderr)
                    time.sleep(2 ** attempt)

        def stream(self):
            digest = hashlib.md5(usedforsecurity=False)
            tail = b""
            for data in self.download(0):
                sys.stdout.buffer.write(data)
                tail = (tail + data[-28:])[-28:]
                if self.meta.get("md5Hash"):
                    digest.update(data)
            if self.meta.get("md5Hash") and base64.b64encode(digest.digest()).decode() != self.meta["md5Hash"]:
                raise RuntimeError("GCS object checksum mismatch.")
            if self.name.endswith((".gz", ".bgz")) and tail != BGZF_EOF:
                raise RuntimeError("Missing BGZF EOF marker. The source VCF may be truncated.")
            sys.stdout.buffer.flush()
            print(f"stage=SubsetPhasedVcf streamed_bytes={self.bytes} generation={self.generation}", file=sys.stderr)


    def serve(obj):
        # HTSlib issues open-ended requests, then closes the connection on seek. Bound every upstream GET.
        eof = obj.size - len(BGZF_EOF)
        if eof <= 0 or b"".join(obj.download(eof, obj.size)) != BGZF_EOF:
            raise RuntimeError("Missing BGZF EOF marker. The source VCF may be truncated.")
        path = "/" + os.urandom(16).hex() + ".vcf.gz"
        errors = []

        class Handler(http.server.BaseHTTPRequestHandler):
            def log_message(self, *args):
                pass

            def do_GET(self):
                if self.path != path:
                    # HTSlib can probe for optional sidecars before opening the explicit local index.
                    self.send_error(404)
                    return
                offset, end = 0, obj.size
                rng = self.headers.get("Range")
                if rng:
                    m = re.fullmatch(r"bytes=(\d+)-(\d*)", rng)
                    if not m:
                        self.send_error(416)
                        return
                    offset = int(m[1])
                    if m[2]:
                        end = min(end, int(m[2]) + 1)
                    if offset >= end:
                        self.send_error(416)
                        return
                self.send_response(206 if rng else 200)
                self.send_header("Accept-Ranges", "bytes")
                self.send_header("Content-Length", str(end - offset))
                if rng:
                    self.send_header("Content-Range", f"bytes {offset}-{end-1}/{obj.size}")
                self.end_headers()
                if self.command == "HEAD":
                    return
                try:
                    # Reuse the TLS connection while HTSlib reads a contiguous stretch of data.
                    with closing(http.client.HTTPSConnection("storage.googleapis.com", timeout=120)) as gcs:
                        while offset < min(end, eof):
                            stop = min(end, eof, offset + 8 * 1024 * 1024)
                            for data in obj.download(offset, stop, gcs):
                                self.wfile.write(data)
                            offset = stop
                    if end > eof:
                        self.wfile.write(BGZF_EOF[offset-eof:end-eof])
                except (BrokenPipeError, ConnectionResetError):
                    return
                except Exception as error:
                    # A client may treat a premature disconnect as EOF. Fail the task independently.
                    errors.append(error)

            do_HEAD = do_GET

        with http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler) as server:
            server.daemon_threads = False
            threading.Thread(target=server.serve_forever, args=(0.05,), daemon=True).start()
            print(f"http://127.0.0.1:{server.server_port}{path} {obj.generation}", flush=True)
            sys.stdin.read()
            server.shutdown()
        if errors:
            raise errors[0]
        print(f"stage=SubsetPhasedVcf range_bytes={obj.bytes} generation={obj.generation}", file=sys.stderr)


    @contextmanager
    def indexed_url(uri, billing_project):
        # Use a separate process because some HTSlib calls hold the Python interpreter lock.
        command = [sys.executable, __file__, "--serve", "--uri", uri]
        if billing_project:
            command.extend(["--billing-project", billing_project])
        os.environ["no_proxy"] = os.environ["NO_PROXY"] = "127.0.0.1"
        with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as server:
            line = server.stdout.readline()
            if not line:
                raise RuntimeError("GCS range reader failed to start.")
            url, generation = line.split()
            try:
                yield url, int(generation)
            finally:
                server.stdin.close()
                if server.wait() != 0:
                    raise RuntimeError("GCS range reader failed.")


    if __name__ == "__main__":
        parser = argparse.ArgumentParser()
        parser.add_argument("--uri", required=True)
        parser.add_argument("--billing-project")
        parser.add_argument("--serve", action="store_true")
        args = parser.parse_args()
        source = GcsObject(args.uri, args.billing_project)
        if args.serve:
            serve(source)
        else:
            source.stream()
    PY
    # Leave standard input free for compressed VCF bytes.
    cat > subset.py <<'PY'
    import argparse
    import csv
    from pathlib import Path
    import re
    import sys
    from contextlib import nullcontext
    from time import gmtime, strftime
    import numpy as np
    import pysam
    from gcs_reader import indexed_url

    parser = argparse.ArgumentParser()
    parser.add_argument("--chromosome", type=int, required=True)
    parser.add_argument("--chromosome-length", type=int, required=True)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--index")
    parser.add_argument("--billing-project")
    parser.add_argument("--chunk-index", type=int, required=True)
    parser.add_argument("--chunk-count", type=int, required=True)
    parser.add_argument("--chunk-size-mb", type=int, required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--min-mac", type=int, required=True)
    parser.add_argument("--min-maf", type=float, required=True)
    parser.add_argument("--threads", type=int, required=True)
    args = parser.parse_args()
    chrom = str(args.chromosome)
    prefix = "chr" + chrom
    stem = prefix
    if args.index:
        if args.chunk_size_mb <= 0 or not 0 <= args.chunk_index < args.chunk_count:
            raise ValueError("Invalid chunk coordinates.")
        stem += f".part{args.chunk_index}"
    elif args.chunk_count != 1 or args.chunk_index != 0:
        raise ValueError("Refusing to scatter a sequential VCF without an index.")
    width = args.chunk_size_mb * 1000000
    start = args.chunk_index * width
    # Keep the last query open-ended. Use the GRCh38 end only to measure progress.
    stop = start + width if args.chunk_index + 1 < args.chunk_count else None
    end = stop if stop is not None else args.chromosome_length
    span = end - start
    if span <= 0:
        raise ValueError("Expected a positive window length.")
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

    def progress(percent):
        return (f"stage=SubsetPhasedVcf window={prefix}:{start+1}-{end} "
                f"part={args.chunk_index+1}/{args.chunk_count} progress={percent}% "
                f"processed_sites={counts['input_sites']} retained_sites={counts['retained_sites']} "
                f"time={strftime('%Y-%m-%dT%H:%M:%SZ', gmtime())}")

    def track_progress(records):
        last = 0
        for record in records:
            yield record
            # Log after processing, including records removed by any filter.
            # Skip missed milestones in sparse regions and reserve 100% for successful completion.
            percent = min(95, 5 * ((record.pos - start) * 20 // span))
            if percent > last:
                print(progress(percent), flush=True)
                last = percent

    def region(src):
        # Beagle files can lack ##contig declarations. Use the actual tabix contig name.
        if src.index is None or list(src.index) not in ([chrom], [prefix]):
            raise ValueError(f"Expected an index for chromosome {chrom} only.")
        name = next(iter(src.index))
        if name not in src.header.contigs:
            src.header.contigs.add(name)
        print(f"stage=SubsetPhasedVcf region={name} start0={start} stop0={stop}", flush=True)
        for record in src.fetch(name, start, stop):
            # Tabix returns overlapping records. Assign a spanning indel by its start only.
            if record.start >= start and (stop is None or record.start < stop):
                yield record

    print(progress(0), flush=True)
    source = nullcontext((args.vcf, 0))
    if args.index and args.vcf.startswith("gs://"):
        source = indexed_url(args.vcf, args.billing_project)
    # Threaded HTSlib can hang on a pipe that ends inside a BGZF block.
    decode_threads = 1 if args.vcf == "-" else args.threads
    with source as (path, generation), \
            (nullcontext(path) if args.index or path == "-" else open(path, "rb")) as stream, \
            pysam.VariantFile(stream, index_filename=args.index, threads=decode_threads) as src, \
            pysam.BGZFile(stem + ".subset.vcf.gz", "wb") as out:
        input_samples = len(src.header.samples)
        # Intersect at the VCF header, before reading variants or computing MAC and MAF.
        ids = [iid for iid in requested if iid in src.header.samples]
        n = len(ids)
        dropped = len(requested) - n
        print(f"stage=SubsetPhasedVcf dimensions=input_samples:{input_samples},requested_samples:{len(requested)},"
              f"selected_samples:{n},dropped_samples:{dropped}", flush=True)
        if not ids:
            raise ValueError(f"No requested sample IDs are present in the VCF for {prefix}.")
        Path(stem + ".selected.txt").write_text("\n".join(ids) + "\n")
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
        if args.index:
            out.flush()  # place regional data on a new BGZF block for GatherRegions
        previous, contig = 0, None
        used = set()
        for rec in track_progress(region(src) if args.index else src):
            pos = rec.pos
            contig = contig or rec.chrom
            if rec.chrom != contig or contig not in (chrom, prefix) or pos < previous or pos < 1:
                raise ValueError(f"Expected sorted markers on chromosome {chrom} only.")
            if pos != previous:
                used.clear()
                previous = pos
            counts["input_sites"] += 1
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
    if args.index:
        row.update(chunk_index=args.chunk_index, chunk_count=args.chunk_count, generation=generation)
    with open(stem + ".qc.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=row, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
    print("stage=SubsetPhasedVcf", counts)
    if not args.index and not counts["retained_sites"]:
        raise ValueError(f"No eligible biallelic sites for {prefix}. Check the samples and thresholds.")
    # The sequential GCS reader can still fail its checksum after the last record.
    Path("progress_complete.txt").write_text(progress(100) + "\n")
    PY
    args=(--chromosome ~{chromosome} --samples "$samples" --min-mac ~{min_mac} --min-maf ~{min_maf} --threads ~{threads}
          --chromosome-length ~{chromosome_length}
          --chunk-index ~{chunk_index} --chunk-count ~{chunk_count} --chunk-size-mb ~{chunk_size_mb})
    stem=chr~{chromosome}
    if [[ "$remote" == gs://* && -z "$index" ]]; then
      echo "stage=SubsetPhasedVcf source=gcs_stream"
      gcs_args=(--uri "$remote")
      if [[ -n "$billing" ]]; then
        gcs_args+=(--billing-project "$billing")
      fi
      python3 gcs_reader.py "${gcs_args[@]}" | python3 subset.py --vcf - "${args[@]}"
    else
      if [[ -n "$index" ]]; then
        stem+=.part~{chunk_index}
        args+=(--index "$index")
        if [[ "$remote" == gs://* ]]; then
          echo "stage=SubsetPhasedVcf source=gcs_range"
          if [[ -n "$billing" ]]; then
            args+=(--billing-project "$billing")
          fi
        else
          echo "stage=SubsetPhasedVcf source=local_indexed"
        fi
      else
        echo "stage=SubsetPhasedVcf source=local_file"
      fi
      python3 subset.py --vcf "$vcf" "${args[@]}"
    fi
    cat progress_complete.txt
    echo "stage=SubsetPhasedVcf outputs=$stem.subset.vcf.gz,$stem.qc.tsv,$stem.selected.txt completion_time=$(date -u +%FT%TZ)"
  >>>

  output {
    # Terra plans each upload from task inputs before other outputs are available.
    File subset_vcf = if defined(index_file) then "chr~{chromosome}.part~{chunk_index}.subset.vcf.gz" else "chr~{chromosome}.subset.vcf.gz"
    File selected_samples = if defined(index_file) then "chr~{chromosome}.part~{chunk_index}.selected.txt" else "chr~{chromosome}.selected.txt"
    File qc = if defined(index_file) then "chr~{chromosome}.part~{chunk_index}.qc.tsv" else "chr~{chromosome}.qc.tsv"
  }

  runtime {
    # WhatsHap 2.8 supplies pysam and NumPy.
    docker: "quay.io/biocontainers/whatshap@sha256:3dbf3142d8edbacf377592f2200be7b6afea0168ef424af76b7b94331fafb7a6"
    cpu: threads
    memory: "~{memory_gb} GiB"
    preemptible: preemptible_attempts
    # Only the full-localization input contributes the source size to the disk request.
    disks: "local-disk ~{ceil(size(vcf, 'GB') + size(sample_list, 'GB') + size(index_file, 'GB')) + extra_disk_gb} SSD"
  }
}

task GatherRegions {
  input {
    Int chromosome
    Int chunk_size_mb
    Array[File] vcfs
    Array[File] reports
    Array[File] selected_lists
    Int extra_disk_gb
  }

  command <<<
    set -euo pipefail
    echo "stage=GatherRegions start_time=$(date -u +%FT%TZ) dimensions=chr~{chromosome},regions:~{length(vcfs)}"
    python3 - --chromosome ~{chromosome} --chunk-size-mb ~{chunk_size_mb} --count ~{length(vcfs)} \
      --vcfs '~{write_lines(vcfs)}' --reports '~{write_lines(reports)}' \
      --selected-lists '~{write_lines(selected_lists)}' <<'PY'
    import argparse
    import csv
    import os
    from pathlib import Path
    import pysam

    parser = argparse.ArgumentParser()
    parser.add_argument("--chromosome", required=True)
    parser.add_argument("--chunk-size-mb", type=int, required=True)
    parser.add_argument("--count", type=int, required=True)
    parser.add_argument("--vcfs", required=True)
    parser.add_argument("--reports", required=True)
    parser.add_argument("--selected-lists", required=True)
    args = parser.parse_args()
    prefix = "chr" + args.chromosome
    width = args.chunk_size_mb * 1000000

    def localized(name):
        p = Path(name)
        if "://" in name or not p.is_file() or not p.stat().st_size or not os.access(p, os.R_OK):
            raise ValueError("GatherRegions localization error. Expected a readable nonempty local file.")
        return p

    def files(name):
        paths = localized(name).read_text().splitlines()
        if not paths or len(paths) != args.count:
            raise ValueError("Expected one VCF, QC report and selected sample list per region.")
        return [localized(path) for path in paths]

    vcfs, reports, selected = map(files, (args.vcfs, args.reports, args.selected_lists))
    samples = selected[0].read_bytes()
    ids = samples.splitlines()
    columns = b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + b"\t".join(ids)
    constant = ("chromosome", "input_samples", "requested_samples", "selected_samples",
                "dropped_samples", "min_mac", "min_maf")
    eof = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
    previous = 0
    with open(prefix + ".subset.vcf.gz", "wb") as out:
        for i, (vcf, report, sample_list) in enumerate(zip(vcfs, reports, selected)):
            with report.open() as f:
                row, = csv.DictReader(f, delimiter="\t")
            if (row.pop("chunk_index") != str(i) or row.pop("chunk_count") != str(args.count)
                    or row["chromosome"] != args.chromosome):
                raise ValueError("Missing, unordered or incorrect chromosome regions.")
            if sample_list.read_bytes() != samples or int(row["selected_samples"]) != len(ids):
                raise ValueError("Selected samples or sample order differ across regions.")
            source = row.pop("generation")
            if i == 0:
                generation = source
                total = {k: row[k] if k in constant else 0 for k in row}
            if (generation != source or row.keys() != total.keys()
                    or any(row[k] != total[k] for k in constant)):
                raise ValueError("VCF generation, sample counts or thresholds differ across regions.")
            for key in row:
                if key not in constant:
                    total[key] += int(row[key])

            # Validate each shard in one decompression pass. Only the final region is open-ended.
            with pysam.BGZFile(str(vcf), "rb") as src:
                header = [src.readline() for _ in range(4)]
                if i == 0:
                    expected = header
                if header != expected or header[-1] != columns:
                    raise ValueError("Inconsistent region VCF header or sample order.")
                # SubsetPhasedVcf flushes the header to a BGZF block boundary.
                data_offset, within_block = divmod(src.tell(), 65536)
                if within_block:
                    raise ValueError("Expected region data to start at a BGZF block boundary.")
                count = 0
                for line in src:
                    chrom, pos, _ = line.split(b"\t", 2)
                    pos = int(pos)
                    if (chrom != prefix.encode() or pos < previous or pos <= i * width
                            or (i + 1 < args.count and pos > (i + 1) * width)):
                        raise ValueError(f"Unsorted or out-of-region marker in {prefix} region {i}.")
                    previous = pos
                    count += 1
                if count != int(row["retained_sites"]):
                    raise ValueError(f"Retained site count mismatch for {prefix} region {i}.")

            # Copy compressed blocks directly. Keep only the first header and one terminal EOF.
            with vcf.open("rb") as raw:
                end = raw.seek(-len(eof), 2)
                if raw.read() != eof or end < data_offset:
                    raise ValueError("Missing BGZF EOF marker in a region VCF.")
                raw.seek(data_offset if i else 0)
                while raw.tell() < end:
                    block = raw.read(min(1024 * 1024, end - raw.tell()))
                    if not block:
                        raise ValueError("Truncated region VCF.")
                    out.write(block)
        out.write(eof)
    if not total["retained_sites"]:
        raise ValueError(f"No eligible biallelic sites for {prefix}. Check the samples and thresholds.")
    Path(prefix + ".selected.txt").write_bytes(samples)
    with open(prefix + ".qc.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=total, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(total)
    print("stage=GatherRegions retained_sites=", total["retained_sites"])
    PY
    echo "stage=GatherRegions outputs=chr~{chromosome}.subset.vcf.gz,chr~{chromosome}.qc.tsv,chr~{chromosome}.selected.txt completion_time=$(date -u +%FT%TZ)"
  >>>

  output {
    File subset_vcf = "chr~{chromosome}.subset.vcf.gz"
    File selected_samples = "chr~{chromosome}.selected.txt"
    File qc = "chr~{chromosome}.qc.tsv"
  }

  runtime {
    docker: "quay.io/biocontainers/whatshap@sha256:3dbf3142d8edbacf377592f2200be7b6afea0168ef424af76b7b94331fafb7a6"
    cpu: 1
    memory: "2 GiB"
    disks: "local-disk ~{ceil(2 * size(vcfs, 'GB') + size(reports, 'GB') + size(selected_lists, 'GB')) + extra_disk_gb} SSD"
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

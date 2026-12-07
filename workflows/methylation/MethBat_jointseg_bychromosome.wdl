version 1.0

workflow MethBat_jointseg {
    meta {
        description: "Cohort joint segmentation with MethBat v0.17 joint-segment. Averages pb-CpG-tools methylation across samples and writes Methylated, Unmethylated, and AlleleSpecificMethylation regions."
    }

    input {
        # TSV, optional header. Columns match the v0.17 collection file:
        #   identifier, filename, labels
        # filename is a pb-CpG-tools output prefix (the stem of prefix.combined.bed.gz,
        # prefix.hap1.bed.gz, and prefix.hap2.bed.gz), not a single BED path.
        # Each donor identifier and source BED prefix must be unique.
        # Each BED should have its tabix index next to it (prefix.combined.bed.gz.tbi etc.,
        # as written by pb-CpG-tools): with the index only the rows for chromo are read.
        # Set allow_full_file_fallback to stream and filter files without readable indexes.
        # labels may be blank or ';'-delimited and are copied through unchanged.
        File manifest_file
        String prefix
        # Contig name to retain from each pb-CpG-tools BED (column 1), e.g. "chr1".
        String chromo

        Int threads = 16
        # Leave mem_gb and disk_gb unset to size them from the contig's CpG count
        # (GRCh38 table below, or n_cpg_sites) and the number of manifest rows.
        Int? mem_gb
        Int? disk_gb
        # Reference CpG count for chromo. Needed only for contigs missing from the table;
        # unknown contigs otherwise get chr1-sized resources.
        Int? n_cpg_sites
        # A named Google Compute Engine VM determines the task's CPU and RAM.
        String? predefined_machine_type
        # Set to 0 to detect available CPUs. If unset, named VMs use detection
        # and custom VMs use 32 workers.
        Int? download_parallelism
        # Spot attempts before Cromwell falls back to an on-demand VM.
        Int preemptible_tries = 3
        Boolean allow_full_file_fallback = false
        String? gcs_billing_project

        Int min_cpgs = 20
        # Optional median over all sample depths at a CpG. Missing BED rows count as zero.
        Int? min_cohort_median_depth
        Boolean emit_shared_cpg_mask = false
        Boolean emit_segmentation_presence_mask = emit_shared_cpg_mask
        Int shared_cpg_min_depth = 4
        Int shared_cpg_min_donor_percent = 95
        Float target_confidence = 0.99
        Boolean condense_bed_labels = false
        Boolean enable_nodata_segments = false
        Boolean profile_samples = false
        Int profile_parallelism = 4

        RuntimeAttr? runtime_attr_override
    }

    parameter_meta {
        emit_shared_cpg_mask: "Write the shared CpG BED for the separate profile workflow. Requires a Prepare QTL MethBat image with shared mask support. When a median-depth cutoff is set, the shared mask also meets that cutoff."
        emit_segmentation_presence_mask: "Write a BED of combined CpGs that pass the MethBat v0.17 sample presence filter. Defaults to the value of emit_shared_cpg_mask. Requires an updated Prepare QTL MethBat image."
        shared_cpg_min_depth: "Minimum reads at a CpG for a donor to count toward the shared mask. Use the same depth for the profile workflow."
        shared_cpg_min_donor_percent: "Minimum percentage of all donors that must meet the read cutoff at a CpG to include it in the shared mask."
    }

    # CpG dinucleotides per primary contig in GCA_000001405.15_GRCh38_no_alt_analysis_set.
    Array[String] grch38_contigs = [
        "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8",
        "chr9", "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16",
        "chr17", "chr18", "chr19", "chr20", "chr21", "chr22", "chrX", "chrY", "chrM"
    ]
    Array[Int] grch38_cpg_sites = [
        2375159, 2192670, 1673293, 1503429, 1523709, 1511189, 1622825, 1338200,
        1255728, 1388978, 1333114, 1315968, 842469, 862428, 906026, 1150891,
        1248328, 756014, 1056665, 773477, 428846, 600892, 1322709, 169449, 435
    ]
    scatter (i in range(length(grch38_contigs))) {
        if (grch38_contigs[i] == chromo) {
            Int table_cpg_sites = grch38_cpg_sites[i]
        }
    }
    Int cpg_sites = flatten([select_all([n_cpg_sites]), select_all(table_cpg_sites), [2375159]])[0]
    Float cpg_millions = cpg_sites / 1000000.0
    Int manifest_rows = length(read_lines(manifest_file))

    # Retain the v0.17 estimate from the 25- to 100-sample tests as a minimum.
    Int small_cohort_mem_gb = ceil(cpg_millions * (0.6 + 0.08 * threads) * 4.0) + 8
    # A chr12 job with 12,262 samples and 32 threads reached 251.08 GiB of VM
    # memory before it stopped during loading. Scale that measurement by the
    # CpG count and manifest row count. Add 25% headroom and 8 GiB.
    Float cohort_mem_gb = 8.0 + 251.08 * 1.25 * (cpg_sites / 1315968.0) * (manifest_rows / 12262.0)
    Int rounded_cohort_mem_gb = if cohort_mem_gb <= 64.0 then ceil(cohort_mem_gb) else ceil(cohort_mem_gb / 64.0) * 64
    Int auto_mem_gb = if rounded_cohort_mem_gb > small_cohort_mem_gb then rounded_cohort_mem_gb else small_cohort_mem_gb
    Int floor_mem_gb = if threads > 16 then threads else 16
    # Staged chromosome slices (combined + hap1 + hap2) were 27 B per CpG per sample at
    # gzip -6 on chr21; budget 50 B for gzip -1. Keep at least 250 GB because
    # persistent-SSD throughput (0.48 MB/s per GB) limits staging and methbat loading.
    Int auto_disk_gb = ceil(manifest_rows * cpg_millions * 0.05) + 20

    call MethBat_joint_segmentation {
        input:
            manifest_file = manifest_file,
            prefix = prefix,
            chromo = chromo,
            threads = threads,
            mem_gb = select_first([mem_gb, if auto_mem_gb > floor_mem_gb then auto_mem_gb else floor_mem_gb]),
            disk_gb = select_first([disk_gb, if auto_disk_gb > 250 then auto_disk_gb else 250]),
            predefined_machine_type = predefined_machine_type,
            download_parallelism = select_first([download_parallelism, if defined(predefined_machine_type) then 0 else 32]),
            preemptible_tries = preemptible_tries,
            allow_full_file_fallback = allow_full_file_fallback,
            gcs_billing_project = gcs_billing_project,
            min_cpgs = min_cpgs,
            min_cohort_median_depth = min_cohort_median_depth,
            emit_shared_cpg_mask = emit_shared_cpg_mask,
            emit_segmentation_presence_mask = emit_segmentation_presence_mask,
            shared_cpg_min_depth = shared_cpg_min_depth,
            shared_cpg_min_donor_percent = shared_cpg_min_donor_percent,
            target_confidence = target_confidence,
            condense_bed_labels = condense_bed_labels,
            enable_nodata_segments = enable_nodata_segments,
            profile_samples = profile_samples,
            profile_parallelism = profile_parallelism,
            runtime_attr_override = runtime_attr_override
    }

    output {
        File meth_regions_bed = MethBat_joint_segmentation.meth_regions_bed
        File combined_methyl_bedgraph = MethBat_joint_segmentation.combined_methyl_bedgraph
        File asm_bedgraph = MethBat_joint_segmentation.asm_bedgraph
        File jointseg_log = MethBat_joint_segmentation.jointseg_log
        File? cohort_cpg_mask = MethBat_joint_segmentation.cohort_cpg_mask
        File? shared_cpg_mask = MethBat_joint_segmentation.shared_cpg_mask
        File? segmentation_presence_cpg_mask = MethBat_joint_segmentation.segmentation_presence_cpg_mask
        File? profile_bed = MethBat_joint_segmentation.profile_bed
        File? asm_profile_bed = MethBat_joint_segmentation.asm_profile_bed
        File? profile_table = MethBat_joint_segmentation.profile_table
        File? region_summary = MethBat_joint_segmentation.region_summary
    }
}


task MethBat_joint_segmentation {
    meta {
        description: "Fetch one chromosome from each sample's pb-CpG-tools BEDs (tabix region queries, in parallel), build a v0.17 methbat input-collection, and run methbat joint-segment."
    }

    input {
        File manifest_file
        String prefix
        String chromo
        Int threads
        Int mem_gb
        Int disk_gb
        String? predefined_machine_type
        Int download_parallelism
        Int preemptible_tries
        Boolean allow_full_file_fallback = false
        String? gcs_billing_project
        Int min_cpgs = 20
        Int? min_cohort_median_depth
        Boolean emit_shared_cpg_mask = false
        Boolean emit_segmentation_presence_mask = emit_shared_cpg_mask
        Int shared_cpg_min_depth = 4
        Int shared_cpg_min_donor_percent = 95
        Float target_confidence = 0.99
        Boolean condense_bed_labels
        Boolean enable_nodata_segments
        Boolean profile_samples = false
        Int profile_parallelism = 4
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        read_job_value() {
            local value
            {
                IFS= read -r value || return 1
                if IFS= read -r _; then
                    echo "ERROR expected one line in $1" >&2
                    return 1
                fi
            } < "$1"
            printf '%s' "${value}"
        }

        run_prefix="$(read_job_value '~{write_lines([prefix])}')"
        chromo="$(read_job_value '~{write_lines([chromo])}')"
        billing="$(read_job_value '~{write_lines([select_first([gcs_billing_project, ""])])}')"
        manifest_path="$(read_job_value '~{write_lines([manifest_file])}')"
        requested_machine_type="$(read_job_value '~{write_lines([select_first([predefined_machine_type, ""])])}')"
        mkdir -p output input_cpg tmp_fetch
        cohort_tsv="output/${run_prefix}.cohort.tsv"
        log_file="output/${run_prefix}.jointseg.log"

        # Wait for tee to flush the log before Cromwell collects the output.
        (

        log() { echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] $*"; }

        log "start joint-seg chromo=${chromo} prefix=${run_prefix}"
        # Ignore OpenMP limits when measuring the CPUs available to this task.
        if ! detected_cpus="$(env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc 2>/dev/null)"; then
            detected_cpus="$(python3 -c '
import os
try:
    print(len(os.sched_getaffinity(0)))
except (AttributeError, OSError):
    print(os.cpu_count() or 1)
' 2>/dev/null)" || detected_cpus=unknown
        fi
        if [[ ! "${detected_cpus}" =~ ^[1-9][0-9]*$ ]]; then
            detected_cpus=unknown
        fi

        metadata_type="$(curl --noproxy '*' --fail --silent --max-time 2 \
            --header 'Metadata-Flavor: Google' \
            http://metadata.google.internal/computeMetadata/v1/instance/machine-type)" || metadata_type=
        machine_type="${metadata_type##*/}"
        if [[ ! "${machine_type}" =~ ^[a-z0-9][a-z0-9-]*$ ]]; then
            machine_type=unknown
        fi
        log "runtime machine_type=${machine_type} detected_cpus=${detected_cpus}"
        if [[ -n "${requested_machine_type}" ]]; then
            log "requested machine_type=${requested_machine_type} threads=~{threads} disk_gb=~{disk_gb}"
        else
            log "requested threads=~{threads} mem_gb=~{mem_gb} disk_gb=~{disk_gb}"
        fi

        if (( ~{download_parallelism} < 0 || ~{threads} < 1 )); then
            log "ERROR threads must be positive and download_parallelism must be zero or positive"
            exit 1
        fi
        median_depth="~{default="0" min_cohort_median_depth}"
        emit_shared_mask="~{emit_shared_cpg_mask}"
        emit_presence_mask="~{emit_segmentation_presence_mask}"
        shared_depth="~{shared_cpg_min_depth}"
        shared_donor_percent="~{shared_cpg_min_donor_percent}"
        if (( median_depth < 0 )); then
            log "ERROR min_cohort_median_depth must be positive when enabled"
            exit 1
        fi
        if ! methbat_bin="$(command -v methbat-v0.17.0)" && ! methbat_bin="$(command -v methbat)"; then
            log "ERROR joint segmentation requires MethBat v0.17.0. Neither methbat-v0.17.0 nor methbat is installed."
            exit 1
        fi
        if ! methbat_version="$("${methbat_bin}" --version 2>&1)" || [[ ! "${methbat_version}" =~ ^methbat\ 0\.17\.0(-[[:xdigit:]]+)?$ ]]; then
            log "ERROR joint segmentation requires MethBat v0.17.0. Version check for ${methbat_bin} returned '${methbat_version}'."
            exit 1
        fi
        log "using ${methbat_bin}: ${methbat_version}"

        if (( median_depth > 0 )) || [[ "${emit_shared_mask}" == true || "${emit_presence_mask}" == true ]]; then
            if ! command -v methbat_cpg_mask >/dev/null; then
                log "ERROR set runtime_attr_override.docker to a Prepare QTL MethBat image with the CpG mask selector"
                exit 1
            fi
        fi
        minimum_selector_version=0
        if [[ "${emit_shared_mask}" == true ]]; then
            if (( shared_depth < 1 || shared_depth > 4294967295 || shared_donor_percent < 1 || shared_donor_percent > 100 )); then
                log "ERROR shared_cpg_min_depth must be a positive read count and shared_cpg_min_donor_percent must be from 1 to 100"
                exit 1
            fi
            minimum_selector_version=2
        fi
        if [[ "${emit_presence_mask}" == true ]]; then
            minimum_selector_version=3
        fi
        if (( minimum_selector_version > 0 )); then
            selector_version="$(methbat_cpg_mask --version 2>/dev/null)" || selector_version=
            if [[ ! "${selector_version}" =~ ^methbat_cpg_mask\ ([0-9]+)$ ]] || (( BASH_REMATCH[1] < minimum_selector_version )); then
                log "ERROR set runtime_attr_override.docker to a Prepare QTL MethBat image with CpG mask selector version ${minimum_selector_version} or later"
                exit 1
            fi
        fi
        export PROFILE_SAMPLES="~{profile_samples}"
        if [[ "${PROFILE_SAMPLES}" == true ]]; then
            if (( ~{profile_parallelism} < 1 )); then
                log "ERROR profile_parallelism must be positive"
                exit 1
            fi
            if ! command -v bgzip >/dev/null || ! command -v tabix >/dev/null; then
                log "ERROR profiling requires bgzip and tabix in the task image"
                exit 1
            fi
        fi

        # Validate the TSV before staging. AWK preserves empty tab-separated fields.
        if [[ "${manifest_path}" == gs://* || ! -r "${manifest_path}" ]]; then
            log "ERROR localization failed for manifest: ${manifest_path}"
            exit 1
        fi
        printf 'identifier\tfilename\tlabels\n' > "${cohort_tsv}"
        : > fetch_jobs.tsv
        LC_ALL=C awk -F '\t' -v cohort="${cohort_tsv}" '
            BEGIN { OFS = "\t" }
            { sub(/\r$/, "") }
            /^[[:space:]]*$/ { next }
            !seen_row++ && $1 == "identifier" && $2 == "filename" { next }
            NF < 2 || NF > 3 || $1 !~ /[^[:space:]]/ || $2 !~ /[^[:space:]]/ {
                print "invalid manifest row " NR ": expected identifier, filename, and optional labels" > "/dev/stderr"
                invalid = 1
                exit 1
            }
            seen[$1]++ {
                print "duplicate identifier on manifest row " NR ": " $1 > "/dev/stderr"
                invalid = 1
                exit 1
            }
            $2 in prefix_owner {
                print "duplicate BED prefix on manifest row " NR ": " $2 " (identifiers " prefix_owner[$2] " and " $1 ")" > "/dev/stderr"
                invalid = 1
                exit 1
            }
            {
                prefix_owner[$2] = $1
                dest = sprintf("input_cpg/%05d/pileup", ++samples)
                print $1, dest, $3 >> cohort
                print $1, $2 ".combined.bed.gz", dest ".combined.bed.gz"
                print $1, $2 ".hap1.bed.gz", dest ".hap1.bed.gz"
                print $1, $2 ".hap2.bed.gz", dest ".hap2.bed.gz"
            }
            END {
                if (!invalid && !samples) {
                    print "manifest has no sample rows" > "/dev/stderr"
                    exit 1
                }
            }
        ' "${manifest_path}" > fetch_jobs.tsv

        export CHROMO="${chromo}" BILLING="${billing}" ALLOW_FALLBACK="~{allow_full_file_fallback}"
        export FETCH_TMP="${PWD}/tmp_fetch" TOKEN_FILE="${PWD}/tmp_fetch/gcs_token" TOKEN_HELPER="${PWD}/gcs_token.py"
        if [[ -n "${billing}" ]]; then
            # htslib's GCS plugin sends this as X-Goog-User-Project (requester pays).
            export GCS_REQUESTER_PAYS_PROJECT="${billing}"
        fi

        # Share VM credentials across indexed fetches. Keep credentials out of logs.
        cat > gcs_token.py <<'TOKEN'
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import NamedTemporaryFile
import time


CACHE_PATH = Path(os.environ["TOKEN_FILE"])
METADATA_URL = "http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token"
REFRESH_MARGIN_SECONDS = 240
# Let workers with concurrent read failures share a refresh, even if the
# metadata server returns the same token while it is still valid.
RETRY_REFRESH_COOLDOWN_SECONDS = 2


def read_token(command):
    try:
        return subprocess.check_output(command, stderr=subprocess.DEVNULL, text=True, timeout=10).strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def fetch_token():
    requested_at = time.time()
    metadata = read_token([
        "curl", "--noproxy", "*", "--fail", "--silent", "--max-time", "5",
        "-H", "Metadata-Flavor: Google", METADATA_URL,
    ])
    try:
        response = json.loads(metadata)
        token = response["access_token"]
        refresh_at = requested_at + int(response["expires_in"]) - REFRESH_MARGIN_SECONDS
        if isinstance(token, str) and token and refresh_at > time.time():
            return token, refresh_at
    except (ValueError, TypeError, KeyError):
        pass

    # Outside GCE, gcloud can supply a token but does not report its expiry.
    token = read_token(["gcloud", "auth", "application-default", "print-access-token"])
    if not token:
        token = read_token(["gcloud", "auth", "print-access-token"])
    return token, time.time() + 60


def cached_token(retried_token):
    try:
        with CACHE_PATH.open() as handle:
            record = json.load(handle)
        now = time.time()
        if now >= record["refresh_at"]:
            return ""
        if record["token"] == retried_token and now >= record["checked_at"] + RETRY_REFRESH_COOLDOWN_SECONDS:
            return ""
        return record["token"]
    except (OSError, ValueError, KeyError, TypeError):
        return ""


def token_for_read(retried_token):
    token = cached_token(retried_token)
    if token:
        return token
    with Path(str(CACHE_PATH) + ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        token = cached_token(retried_token)
        if token:
            return token

        token, refresh_at = fetch_token()
        if not token:
            return ""
        with NamedTemporaryFile(mode="w", dir=CACHE_PATH.parent, delete=False) as handle:
            temporary_path = Path(handle.name)
            try:
                json.dump({"token": token, "refresh_at": refresh_at, "checked_at": time.time()}, handle)
                handle.close()
                temporary_path.replace(CACHE_PATH)
            finally:
                temporary_path.unlink(missing_ok=True)
        return token


os.umask(0o077)
retried_token = os.environ.get("GCS_OAUTH_TOKEN") if int(sys.argv[1]) > 1 else None
print(token_for_read(retried_token))
TOKEN

        # fetch_one.sh IDENTIFIER SRC_BED_GZ OUT_BED_GZ
        # Writes the CHROMO rows (plus '#' header lines) of SRC to OUT.
        cat > fetch_one.sh <<'FETCH'
#!/usr/bin/env bash
set -euo pipefail
identifier="$1"; src="$2"; out="$3"
ts() { date -u +%Y-%m-%dT%H:%M:%SZ; }

compress_slice() {
    if [[ "${PROFILE_SAMPLES}" == true ]]; then
        bgzip -l 1 -c
    else
        gzip -1 -c
    fi
}

if [[ "${src}" != gs://* && "${src}" != /* ]]; then
    src="${PWD}/${src}"
fi
if [[ "${src}" != gs://* && ! -f "${src}" ]]; then
    echo "[$(ts)] ERROR ${identifier}: missing ${src}" >&2
    exit 1
fi

# Private scratch dir: htslib may cache a downloaded .tbi in the working
# directory, and different samples can share a file basename.
work="$(mktemp -d "${FETCH_TMP}/job.XXXXXX")"
trap 'rm -rf "${work}"' EXIT
tmp="${work}/part.bed.gz"

contig_key_awk='
    function contig_key(contig) {
        sub(/^chr/, "", contig)
        return "c:" (contig == "M" ? "MT" : contig)
    }
'

fail_contig_mismatch() {
    echo "[$(ts)] ERROR ${identifier}: expected contig ${CHROMO} in ${src}; found alternative contig $1. Use one contig naming convention." >&2
    : > "${FETCH_TMP}/contig_mismatch"
    exit 1
}

check_index_slice() {
    # Stop decompressing after the first data row. A closed pipe can give gzip SIGPIPE.
    if (set +o pipefail; gzip -dc "${tmp}" | LC_ALL=C awk '!/^#/ && NF { found = 1; exit } END { exit !found }'); then
        return 0
    fi
    local alternate
    if ! (cd "${work}" && tabix -l "${src}") > "${work}/contigs"; then
        return 1
    fi
    alternate=$(LC_ALL=C awk -v c="${CHROMO}" "${contig_key_awk}"'
        BEGIN { key = contig_key(c) }
        ("c:" $0) == ("c:" c) { found = 1; exit }
        NF && alternate == "" && contig_key($0) == key { alternate = $0 }
        END { if (!found && alternate != "") print alternate }
    ' "${work}/contigs") || return 1
    if [[ -n "${alternate}" ]]; then
        fail_contig_mismatch "${alternate}"
    fi
}

method=none
if [[ "${USE_TABIX}" == "1" ]]; then
    # Retrying remote range reads is cheaper than rerunning the task.
    attempts=1
    if [[ "${src}" == gs://* ]]; then attempts=3; fi
    for (( attempt=1; attempt<=attempts; attempt++ )); do
        if [[ "${src}" == gs://* ]]; then
            tok="$(python3 "${TOKEN_HELPER}" "${attempt}")"
            # An empty GCS_OAUTH_TOKEN would send a blank Authorization header.
            if [[ -n "${tok}" ]]; then export GCS_OAUTH_TOKEN="${tok}"; else unset GCS_OAUTH_TOKEN; fi
        fi
        if ( cd "${work}" && tabix -h "${src}" "${CHROMO}" ) | compress_slice > "${tmp}" && check_index_slice; then
            method=tabix
            break
        fi
        if (( attempt < attempts )); then sleep "$((attempt * 2))"; fi
    done
fi

if [[ "${method}" == none ]]; then
    if [[ "${FETCH_PASS:-2}" == 1 && "${USE_TABIX}" == 1 && "${src}" == gs://* ]]; then
        echo "[$(ts)] WARN ${identifier}: indexed fetch failed for ${src}; queued for the second staging pass" >&2
        exit 1
    fi
    if [[ "${ALLOW_FALLBACK}" != true ]]; then
        echo "[$(ts)] ERROR ${identifier}: indexed fetch failed for ${src}. Check the BED, index, and access permissions." >&2
        exit 1
    fi
    echo "[$(ts)] WARN ${identifier}: streaming the whole file ${src}" >&2
    if [[ "${src}" == gs://* ]]; then
        if [[ -n "${BILLING}" ]]; then
            gsutil -u "${BILLING}" cat "${src}"
        else
            gsutil cat "${src}"
        fi
    else
        cat "${src}"
    fi | gzip -dc \
       | LC_ALL=C awk -v c="${CHROMO}" -v report="${work}/alternate" "${contig_key_awk}"'
           BEGIN { FS = "\t"; key = contig_key(c) }
           /^#/ { print; next }
           ("c:" $1) == ("c:" c) { found = 1; print; next }
           NF && alternate == "" && contig_key($1) == key { alternate = $1 }
           END { if (!found && alternate != "") print alternate > report }
       ' \
       | compress_slice > "${tmp}"
    if [[ -s "${work}/alternate" ]]; then
        IFS= read -r alternate < "${work}/alternate"
        fail_contig_mismatch "${alternate}"
    fi
    method=stream
fi

mkdir -p "${out%/*}"
if [[ "${PROFILE_SAMPLES}" == true ]]; then
    tabix -p bed "${tmp}"
    mv -f "${tmp}.tbi" "${out}.tbi"
fi
mv -f "${tmp}" "${out}"
if [[ "${method}" == stream ]]; then
    printf 'stream\n' >> "${FETCH_TMP}/methods.txt"
fi
printf 'STAGED_BED\t%s\n' "${out%/*}"
FETCH

        USE_TABIX=0
        if command -v tabix >/dev/null 2>&1; then
            USE_TABIX=1
        elif [[ "${ALLOW_FALLBACK}" != true ]]; then
            log "ERROR tabix is required in the task image for indexed fetches"
            exit 1
        fi
        export USE_TABIX

        n_files=$(wc -l < fetch_jobs.tsv | tr -d ' ')
        download_workers=~{download_parallelism}
        if (( download_workers == 0 )); then
            if [[ "${detected_cpus}" == unknown ]]; then
                log "ERROR could not detect CPUs for automatic download concurrency"
                exit 1
            fi
            download_workers="${detected_cpus}"
        fi
        log "fetching ${chromo} from ${n_files} BEDs ($((n_files / 3)) samples), ${download_workers} at a time"
        fetch_start=${SECONDS}
        : > tmp_fetch/methods.txt

        fetch_pass() {
            local job_list="$1" pass="$2"
            # Use exit 1 for worker failures so xargs finishes the rest of the queue.
            tr '\t\n' '\000\000' < "${job_list}" \
                | FETCH_PASS="${pass}" xargs -0 -n 3 -P "${download_workers}" \
                    bash -c 'bash fetch_one.sh "$@" || exit 1' _
        }

        stage_with_retry() {
            if fetch_pass fetch_jobs.tsv 1; then return 0; fi
            if [[ -e "${FETCH_TMP}/contig_mismatch" ]]; then return 1; fi

            local identifier src out retry_jobs="${FETCH_TMP}/retry_jobs.tsv"
            while IFS=$'\t' read -r identifier src out; do
                if [[ ! -s "${out}" || ( "${PROFILE_SAMPLES}" == true && ! -s "${out}.tbi" ) ]]; then
                    printf '%s\t%s\t%s\n' "${identifier}" "${src}" "${out}" || return 1
                fi
            done < fetch_jobs.tsv > "${retry_jobs}" || return 1
            if [[ ! -s "${retry_jobs}" ]]; then return 1; fi

            log "retrying $(wc -l < "${retry_jobs}" | tr -d ' ') unfinished BED files after the first staging pass"
            fetch_pass "${retry_jobs}" 2
        }

        # Each worker reports success after installing its BED and any required index.
        if ! stage_with_retry \
                | TZ=UTC LC_ALL=C awk -F '\t' -v total_beds="${n_files}" '
                    BEGIN { total_samples = total_beds / 3 }
                    function report() {
                        printf "[%s] staged samples=%d/%d beds=%d/%d\n",
                               strftime("%Y-%m-%dT%H:%M:%SZ"), samples, total_samples, beds, total_beds
                        fflush()
                    }
                    $1 == "STAGED_BED" && NF == 2 {
                        ++beds
                        if (++beds_by_sample[$2] == 3) {
                            ++samples
                            if (samples % 250 == 0 || samples == total_samples) report()
                        }
                        next
                    }
                    { print; fflush() }
                    END { if (beds != total_beds || samples != total_samples) exit 1 }
                '; then
            log "ERROR one or more fetches failed"
            exit 1
        fi

        n_stream=$(wc -l < tmp_fetch/methods.txt | tr -d ' ')
        staged_kib=$(du -sk input_cpg | cut -f 1)
        log "fetch_seconds=$((SECONDS - fetch_start)) staged_disk_kib=${staged_kib} streamed_beds=${n_stream}/${n_files}"
        rm -rf tmp_fetch

        # Check the local slices before applying masks. An indexed query can succeed with only a header.
        python3 - "${chromo}" <<'CHECK_STAGED_CPGS'
import gzip
from pathlib import Path
import sys

def has_data(path):
    with gzip.open(path, "rb") as bed:
        return any(row.strip() and not row.startswith(b"#") for row in bed)

if not any(has_data(path) for path in Path("input_cpg").glob("*/pileup.combined.bed.gz")):
    sys.exit(f"ERROR no staged combined CpG rows for {sys.argv[1]}. The contig may be absent. Check its spelling in the input BEDs.")
CHECK_STAGED_CPGS

        skip_segmentation=false
        if (( median_depth > 0 )) || [[ "${emit_shared_mask}" == true || "${emit_presence_mask}" == true ]]; then
            mask_start=${SECONDS}
            tally_workers=$((download_workers < 8 ? download_workers : 8))
            LC_ALL=C awk -F '\t' '$3 ~ /\.combined\.bed\.gz$/ { print $3 }' fetch_jobs.tsv > combined_slices.list
            mask_args=()
            if (( median_depth > 0 )); then
                log "screening CpGs in ${chromo}: cohort median depth >= ${median_depth}, missing depths counted as zero"
                mask_args+=(--min-median-depth "${median_depth}" --output cohort_cpg_mask.bed --bitmap-output cohort_cpg_mask.bin)
            fi
            if [[ "${emit_shared_mask}" == true ]]; then
                log "selecting shared CpGs in ${chromo}: depth >= ${shared_depth} reads in at least ${shared_donor_percent}% of donors"
                mask_args+=(--shared-output shared_cpg_mask.bed --shared-min-depth "${shared_depth}" --shared-min-donor-percent "${shared_donor_percent}")
            fi
            if [[ "${emit_presence_mask}" == true ]]; then
                log "recording CpGs in ${chromo} that pass the MethBat joint-segment sample fraction cutoff of 0.9"
                mask_args+=(--segmentation-presence-output segmentation_presence_cpg_mask.bed)
            fi
            methbat_cpg_mask select --chromosome "${chromo}" --combined-list combined_slices.list \
                --threads "${tally_workers}" "${mask_args[@]}"
            log "cohort_cpg_mask_selection_seconds=$((SECONDS - mask_start))"
        fi
        if [[ "${emit_shared_mask}" == true ]]; then
            gzip -c shared_cpg_mask.bed > "output/${run_prefix}.shared_cpg_mask.bed.gz"
        fi
        if [[ "${emit_presence_mask}" == true ]]; then
            gzip -c segmentation_presence_cpg_mask.bed > "output/${run_prefix}.segmentation_presence_cpg_mask.bed.gz"
        fi
        if (( median_depth > 0 )); then
            retained_cpgs=$(awk '!/^#/ && NF { ++n } END { print n + 0 }' cohort_cpg_mask.bed)
            gzip -c cohort_cpg_mask.bed > "output/${run_prefix}.cohort_cpg_mask.bed.gz"
            if (( retained_cpgs == 0 )); then
                log "no CpGs passed the cohort median depth cutoff on ${chromo}; writing empty segmentation outputs"
                skip_segmentation=true
                printf '#chrom\tstart\tend\tsummary_label\n' > "output/${run_prefix}.meth_regions.bed"
                for track in combined_methyl asm; do
                    printf '#chrom\tstart\tend\tscore\n' > "output/${run_prefix}.${track}.bedgraph"
                done
            else
                cat > filter_staged_bed.sh <<'FILTER'
#!/usr/bin/env bash
set -euo pipefail
bed="$1"
temp=$(mktemp "${bed}.filtered.XXXXXX")
trap 'rm -f "$temp" "$temp.tbi"' EXIT
if [[ "${PROFILE_SAMPLES}" == true ]]; then
    methbat_cpg_mask filter --chromosome "${CHROMO}" --bitmap-mask cohort_cpg_mask.bin --bed "${bed}" \
        | bgzip -l 1 -c > "${temp}"
    tabix -p bed "${temp}"
    mv -f "${temp}.tbi" "${bed}.tbi"
else
    methbat_cpg_mask filter --chromosome "${CHROMO}" --bitmap-mask cohort_cpg_mask.bin --bed "${bed}" \
        | gzip -1 -c > "${temp}"
fi
mv -f "${temp}" "${bed}"
FILTER
                if ! cut -f3 fetch_jobs.tsv | tr '\n' '\000' \
                    | xargs -0 -n 1 -P "${download_workers}" bash filter_staged_bed.sh; then
                    log "ERROR one or more staged BEDs could not be filtered"
                    exit 1
                fi
            fi
            log "retained_cpgs=${retained_cpgs} cohort_median_depth_filter_seconds=$((SECONDS - mask_start))"
        fi

        # ------------------------------------------------------------------
        # Joint segmentation
        # ------------------------------------------------------------------
        if [[ "${skip_segmentation}" == false ]]; then
            log "starting methbat joint-segment min_cpgs=~{min_cpgs} target_confidence=~{target_confidence}"

            extra_args=()
            if [[ "~{condense_bed_labels}" == "true" ]]; then
                extra_args+=(--condense-bed-labels)
            fi
            if [[ "~{enable_nodata_segments}" == "true" ]]; then
                extra_args+=(--enable-nodata-segments)
            fi

            python3 - "$((n_files / 3))" "${methbat_bin}" joint-segment \
                -t ~{threads} \
                --min-cpgs "~{min_cpgs}" \
                --target-confidence "~{target_confidence}" \
                --input-collection "${cohort_tsv}" \
                --output-prefix "output/${run_prefix}" \
                ${extra_args[@]+"${extra_args[@]}"} <<'PYTHON'
import re
import resource
import subprocess
import sys
import time

load_message = re.compile(
    r'^\[?(\S+)\s+INFO\s+methbat::cpg_parser\] Loading '
    r'"(?:\./)?input_cpg/([0-9]+)/pileup\.(?:combined|hap1|hap2)\.bed\.gz"\.\.\.\s*$'
)
sample_count = int(sys.argv[1])
started_samples = set()
start = time.monotonic()
with subprocess.Popen(sys.argv[2:], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                      text=True, errors="replace") as result:
    for line in result.stdout:
        load = load_message.match(line)
        if load is None:
            print(line, end="", flush=True)
            continue
        timestamp, sample = load.groups()
        if sample in started_samples:
            continue
        started_samples.add(sample)
        started = len(started_samples)
        if started % 250 == 0 or started == sample_count:
            print(f"[{timestamp}] methbat loading samples_started={started}/{sample_count}", flush=True)
peak_rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
print(f"segment_seconds={time.monotonic() - start:.1f} methbat_peak_rss_kib={peak_rss}", flush=True)
sys.exit(result.returncode if result.returncode >= 0 else 128 - result.returncode)
PYTHON

            log "methbat joint-segment finished"
        fi
        if [[ "${PROFILE_SAMPLES}" == true ]]; then
            log "starting methbat profile"
            python3 - "${cohort_tsv}" "output/${run_prefix}" "${chromo}" \
                "~{profile_parallelism}" "~{threads}" "${methbat_bin}" <<'PYTHON_PROFILE'
import csv
from datetime import datetime, timezone
import gzip
from itertools import groupby
from math import isfinite, nan
from operator import itemgetter
from pathlib import Path
from statistics import fmean, stdev
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory


NO_DATA = ("NoData", None, None, None, None, None, 0, 0, 0, None)
PROFILE_ROUTINE_LOG = re.compile(r'^\[\S+\s+(?:INFO|DEBUG|TRACE)\s+methbat(?:::.*?)?\]')


def write_regions(bed, output, chromosome):
    regions = {}
    with open(bed) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            chrom, start, end, label = line.rstrip("\r\n").split("\t")[:4]
            start, end = int(start), int(end)
            if chrom != chromosome or start < 0 or end <= start:
                raise ValueError(f"Unexpected region in {bed}: {chrom}:{start}-{end}")
            regions.setdefault((start, end), set()).add(label)
    records = []
    with open(output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("chrom", "start", "end", "cpg_label"))
        for (start, end), labels in sorted(regions.items()):
            region_id = f"{chromosome}:{start}-{end}"
            writer.writerow((chromosome, start, end, region_id))
            records.append((region_id, chromosome, start, end, ";".join(sorted(labels))))
    return records


def number(row, key):
    value = row[key].strip()
    if value.upper() in ("", "NA", "NAN"):
        return None
    parsed = float(value)
    if not isfinite(parsed):
        raise ValueError(f"Nonfinite value in profile field {key}: {value}")
    return parsed


def has_coverage(prefix):
    with gzip.open(prefix + ".combined.bed.gz", "rb") as handle:
        return any(line.strip() and not line.startswith(b"#") for line in handle)


def profile_sample(sample, regions_path, region_ids, scratch, methbat_bin):
    identifier, prefix = sample["identifier"], sample["filename"]
    if not region_ids or not has_coverage(prefix):
        return {}
    with TemporaryDirectory(dir=scratch) as work:
        output = Path(work) / "profile.tsv"
        try:
            profile = subprocess.run(
                [methbat_bin, "profile", "--input-prefix", prefix, "--input-regions",
                 str(regions_path), "--output-region-profile", str(output)],
                check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                text=True, errors="replace",
            )
        except subprocess.CalledProcessError as error:
            if error.stderr:
                print(error.stderr, end="", file=sys.stderr, flush=True)
            raise RuntimeError(f"MethBat profile failed for sample {identifier}: exit {error.returncode}") from error
        for line in profile.stderr.splitlines(keepends=True):
            if not PROFILE_ROUTINE_LOG.match(line):
                print(line, end="", file=sys.stderr, flush=True)
        result = {}
        with output.open(newline="") as handle:
            rows = csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t")
            required = {
                "chrom", "start", "end", "summary_label", "mean_combined_methyl", "mean_hap1_methyl",
                "mean_hap2_methyl", "mean_meth_delta", "median_total_coverage",
                "num_phased_cpgs", "num_partial_cpgs", "num_unphased_cpgs",
                "asm_fishers_pvalue",
            }
            if not required.issubset(rows.fieldnames or ()):
                raise ValueError(f"Missing columns in the MethBat profile for sample {identifier}")
            for row in rows:
                region_id = f"{row['chrom']}:{int(row['start'])}-{int(row['end'])}"
                if region_id not in region_ids or region_id in result:
                    raise ValueError(f"Unexpected or repeated region {region_id} for sample {identifier}")
                label = row["summary_label"]
                if label == "NoData":
                    result[region_id] = NO_DATA
                    continue
                combined, hap1, hap2, delta, coverage = (
                    number(row, key) for key in (
                        "mean_combined_methyl", "mean_hap1_methyl", "mean_hap2_methyl",
                        "mean_meth_delta", "median_total_coverage",
                    )
                )
                counts = tuple(int(row[key]) for key in ("num_phased_cpgs", "num_partial_cpgs", "num_unphased_cpgs"))
                if any(value is not None and not 0 <= value <= 1 for value in (combined, hap1, hap2)):
                    raise ValueError(f"Expected MethBat v0.17 methylation fractions for {identifier}, {region_id}")
                if delta is not None and not -1 <= delta <= 1:
                    raise ValueError(f"Invalid haplotype delta for {identifier}, {region_id}")
                if any(count < 0 for count in counts) or (coverage is not None and coverage < 0):
                    raise ValueError(f"Invalid CpG count or coverage for {identifier}, {region_id}")
                if not any(counts):
                    result[region_id] = NO_DATA
                    continue
                paired = counts[0] > 0 and hap1 is not None and hap2 is not None
                pvalue = number(row, "asm_fishers_pvalue") if paired else None
                if pvalue is not None and not 0 <= pvalue <= 1:
                    raise ValueError(f"Invalid ASM p-value for {identifier}, {region_id}")
                if not paired:
                    delta = None
                result[region_id] = (label, combined, hap1, hap2, delta, coverage, *counts, pvalue)
        return result


def quantile(values, fraction):
    if not values:
        return None
    position = fraction * (len(values) - 1)
    lower = int(position)
    upper = min(lower + 1, len(values) - 1)
    return values[lower] + (position - lower) * (values[upper] - values[lower])


def field(value):
    return "NA" if value is None else value


def summarize(group):
    methyl, coverage, cpgs, delta, no_data = zip(*group)
    valid_methyl = sorted(value for value in methyl if value is not None)
    valid_coverage = sorted(value for value in coverage if value is not None)
    valid_cpgs = sorted(count for count in cpgs if count > 0)
    valid_deltas = [abs(value) for value in delta if value is not None]
    mean = fmean(valid_methyl) if valid_methyl else None
    sd = stdev(valid_methyl) if len(valid_methyl) > 1 else None
    cv = sd / mean if sd is not None and mean else None
    n_na = len(group) - len(valid_methyl)
    iqr = quantile(valid_methyl, .75) - quantile(valid_methyl, .25) if valid_methyl else None
    return (
        len(group), len(valid_methyl), sum(no_data), n_na, n_na / len(group),
        len(valid_coverage), fmean(valid_coverage) if valid_coverage else None,
        quantile(valid_coverage, .50), quantile(valid_coverage, .10), quantile(valid_cpgs, .50),
        mean, quantile(valid_methyl, .50), sd, iqr, cv,
        len(valid_deltas), fmean(valid_deltas) if valid_deltas else None,
    )


def gzip_writer(path):
    handle = gzip.open(path, "wt", encoding="utf-8", newline="", compresslevel=1)
    return handle, csv.writer(handle, delimiter="\t", lineterminator="\n")


def main():
    cohort, prefix, chromosome, parallelism, threads, methbat_bin = sys.argv[1:]
    with open(cohort, newline="") as handle:
        samples = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    workers = min(int(parallelism), int(threads), len(samples))
    with TemporaryDirectory(prefix="profile-work-", dir=".") as directory:
        scratch = Path(directory)
        regions_path = scratch / "regions.tsv"
        regions = write_regions(prefix + ".meth_regions.bed", regions_path, chromosome)
        region_ids = {region[0] for region in regions}
        stats_input = scratch / "values.unsorted.tsv"
        stats_sorted = scratch / "values.sorted.tsv"
        long_handle, long_writer = gzip_writer(prefix + ".sample_profiles.tsv.gz")
        with long_handle, stats_input.open("w", newline="") as stats, ThreadPoolExecutor(workers) as pool:
            stats_writer = csv.writer(stats, delimiter="\t", lineterminator="\n")
            long_writer.writerow((
                "sample_id", "region_id", "summary_label", "mean_combined_methyl", "mean_hap1_methyl",
                "mean_hap2_methyl", "mean_meth_delta", "median_total_coverage",
                "num_phased_cpgs", "num_partial_cpgs", "num_unphased_cpgs",
                "asm_fishers_pvalue",
            ))
            for start in range(0, len(samples), workers):
                batch = samples[start:start + workers]
                jobs = pool.map(lambda sample: profile_sample(sample, regions_path, region_ids, scratch, methbat_bin),
                                batch)
                for sample_index, (sample, measurements) in enumerate(zip(batch, jobs), start):
                    for region_index, (region_id, _, _, _, _) in enumerate(regions):
                        metrics = measurements.get(region_id, NO_DATA)
                        label, combined, _, _, delta, coverage, phased, partial, unphased, _ = metrics
                        long_writer.writerow((sample["identifier"], region_id, *map(field, metrics)))
                        stats_writer.writerow((region_index, sample_index, combined, coverage,
                                               phased + partial + unphased, delta, int(label == "NoData")))
                    processed = sample_index + 1
                    if processed % 250 == 0 or processed == len(samples):
                        timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
                        print(f"[{timestamp}] methbat profile samples_processed={processed}/{len(samples)}", flush=True)
        subprocess.run(
            ["sort", "-t", "\t", "-k1,1n", "-k2,2n", "-S", "64M", "-T", str(scratch),
             "-o", str(stats_sorted), str(stats_input)], check=True, env=dict(os.environ, LC_ALL="C"),
        )
        stats_input.unlink()
        bed_handle, bed_writer = gzip_writer(prefix + ".profile.bed.gz")
        asm_handle, asm_writer = gzip_writer(prefix + ".asm_profile.bed.gz")
        summary_handle, summary_writer = gzip_writer(prefix + ".region_summary.tsv.gz")
        with bed_handle, asm_handle, summary_handle, stats_sorted.open(newline="") as stats:
            bed_header = ("#chr", "start", "end", "phenotype_id", *(sample["identifier"] for sample in samples))
            bed_writer.writerow(bed_header)
            asm_writer.writerow(bed_header)
            summary_writer.writerow((
                "region_id", "chrom", "start", "end", "length_bp", "cohort_labels", "n_samples_expected",
                "n_combined_observed", "n_no_data", "n_combined_na", "fraction_combined_na", "n_with_coverage",
                "mean_sample_median_coverage", "median_sample_median_coverage", "p10_sample_median_coverage",
                "median_observed_cpgs", "mean_combined_methyl", "median_combined_methyl", "sd_combined_methyl",
                "iqr_combined_methyl", "cv_combined_methyl", "n_haplotype_delta", "mean_abs_haplotype_delta",
            ))
            groups = groupby(csv.reader(stats, delimiter="\t"), key=itemgetter(0))
            for region_index, (region_id, chrom, start, end, labels) in enumerate(regions):
                observed_index, rows = next(groups)
                if int(observed_index) != region_index:
                    raise ValueError(f"Missing profile data for region {region_id}")
                group = []
                for sample_index, row in enumerate(rows):
                    _, index, methyl, coverage, cpgs, delta, no_data = row
                    if int(index) != sample_index:
                        raise ValueError(f"Missing or repeated sample for region {region_id}")
                    group.append((float(methyl) if methyl else None, float(coverage) if coverage else None,
                                  int(cpgs), float(delta) if delta else None, int(no_data)))
                if len(group) != len(samples):
                    raise ValueError(f"Incomplete sample group for region {region_id}")
                region = (chrom, start, end, region_id)
                bed_writer.writerow((*region, *(field(row[0]) for row in group)))
                asm_writer.writerow((*region, *(abs(row[3]) if row[3] is not None else "NA" for row in group)))
                summary_writer.writerow((region_id, chrom, start, end, end - start, labels, *map(field, summarize(group))))
            if next(groups, None) is not None:
                raise ValueError("Unexpected remaining profile groups")
    print(f"profiled {len(samples)} samples across {len(regions)} regions", flush=True)


if __name__ == "__main__":
    main()
PYTHON_PROFILE
            log "methbat profiling finished"
        fi
        log "output_disk_kib=$(du -sk output | cut -f 1)"
        ) 2>&1 | tee "${log_file}"
    >>>

    output {
        File meth_regions_bed = "output/~{prefix}.meth_regions.bed"
        File combined_methyl_bedgraph = "output/~{prefix}.combined_methyl.bedgraph"
        File asm_bedgraph = "output/~{prefix}.asm.bedgraph"
        File jointseg_log = "output/~{prefix}.jointseg.log"
        File? cohort_cpg_mask = "output/~{prefix}.cohort_cpg_mask.bed.gz"
        File? shared_cpg_mask = "output/~{prefix}.shared_cpg_mask.bed.gz"
        File? segmentation_presence_cpg_mask = "output/~{prefix}.segmentation_presence_cpg_mask.bed.gz"
        File? profile_bed = "output/~{prefix}.profile.bed.gz"
        File? asm_profile_bed = "output/~{prefix}.asm_profile.bed.gz"
        File? profile_table = "output/~{prefix}.sample_profiles.tsv.gz"
        File? region_summary = "output/~{prefix}.region_summary.tsv.gz"
    }

    #########################
    RuntimeAttr default_attr = object {
        cpu_cores:          threads,
        mem_gb:             mem_gb,
        disk_gb:            disk_gb,
        disk_type:          "SSD",
        boot_disk_gb:       10,
        preemptible_tries:  preemptible_tries,
        max_retries:        0,
        docker:             "us.gcr.io/broad-dsp-lrma/hangsuunc/methylationanalysis:v2"
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        # Omit the Google Batch attribute entirely for custom VMs.
        gcp: if defined(predefined_machine_type) then object {
            predefinedMachineType: select_first([predefined_machine_type])
        } else object {}
        cpu:                    select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:                 select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " +  select_first([runtime_attr.disk_gb,           default_attr.disk_gb]) + " " + select_first([runtime_attr.disk_type, default_attr.disk_type])
        bootDiskSizeGb:         select_first([runtime_attr.boot_disk_gb,      default_attr.boot_disk_gb])
        preemptible:            select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:             select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:                 select_first([runtime_attr.docker,            default_attr.docker])
    }
}


struct RuntimeAttr {
    Float? mem_gb
    Int? cpu_cores
    Int? disk_gb
    String? disk_type
    Int? boot_disk_gb
    Int? preemptible_tries
    Int? max_retries
    String? docker
}

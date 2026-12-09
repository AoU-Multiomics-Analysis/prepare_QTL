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
        Float target_confidence = 0.99
        Boolean condense_bed_labels = false
        Boolean enable_nodata_segments = false
        Boolean merge_adjacent_segments = false
        Int adjacent_merge_max_gap_bp = 1000
        Boolean bgzip_and_index = false

        RuntimeAttr? runtime_attr_override
    }

    parameter_meta {
        merge_adjacent_segments: "Run both two-pass merges inside the chromosome segmentation task."
        adjacent_merge_max_gap_bp: "Maximum gap in base pairs for a join in the second pass."
        bgzip_and_index: "Add Tabix indexes to the merged fitted bedGraphs when adjacent merging is enabled."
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
            target_confidence = target_confidence,
            condense_bed_labels = condense_bed_labels,
            enable_nodata_segments = enable_nodata_segments,
            merge_adjacent_segments = merge_adjacent_segments,
            adjacent_merge_max_gap_bp = adjacent_merge_max_gap_bp,
            bgzip_and_index = bgzip_and_index,
            runtime_attr_override = runtime_attr_override
    }

    output {
        File meth_regions_bed = MethBat_joint_segmentation.meth_regions_bed
        File combined_methyl_bedgraph = MethBat_joint_segmentation.combined_methyl_bedgraph
        File asm_bedgraph = MethBat_joint_segmentation.asm_bedgraph
        File jointseg_log = MethBat_joint_segmentation.jointseg_log
        File segmentation_cpg_mask = MethBat_joint_segmentation.segmentation_cpg_mask
        File? combined_methyl_adjacent_bedgraph_gz = MethBat_joint_segmentation.combined_methyl_adjacent_bedgraph_gz
        File? combined_methyl_adjacent_bedgraph_tbi = MethBat_joint_segmentation.combined_methyl_adjacent_bedgraph_tbi
        File? combined_methyl_adjacent_merge_summary_tsv = MethBat_joint_segmentation.combined_methyl_adjacent_merge_summary_tsv
        File? combined_methyl_adjacent_cpg_counts_tsv_gz = MethBat_joint_segmentation.combined_methyl_adjacent_cpg_counts_tsv_gz
        File? combined_methyl_adjacent_segmentation_cpg_mask = MethBat_joint_segmentation.combined_methyl_adjacent_segmentation_cpg_mask
        File? asm_adjacent_bedgraph_gz = MethBat_joint_segmentation.asm_adjacent_bedgraph_gz
        File? asm_adjacent_bedgraph_tbi = MethBat_joint_segmentation.asm_adjacent_bedgraph_tbi
        File? asm_adjacent_merge_summary_tsv = MethBat_joint_segmentation.asm_adjacent_merge_summary_tsv
        File? asm_adjacent_cpg_counts_tsv_gz = MethBat_joint_segmentation.asm_adjacent_cpg_counts_tsv_gz
        File? asm_adjacent_segmentation_cpg_mask = MethBat_joint_segmentation.asm_adjacent_segmentation_cpg_mask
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
        Float target_confidence = 0.99
        Boolean condense_bed_labels
        Boolean enable_nodata_segments
        Boolean merge_adjacent_segments = false
        Int adjacent_merge_max_gap_bp = 1000
        Boolean bgzip_and_index = false
        RuntimeAttr? runtime_attr_override
    }

    String adjacent_suffix = ".native_then_5pp_~{adjacent_merge_max_gap_bp}bp"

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
        if ~{true="true" false="false" merge_adjacent_segments}; then
            if (( ~{adjacent_merge_max_gap_bp} < 0 )); then
                log "ERROR adjacent_merge_max_gap_bp must be zero or greater"
                exit 1
            fi
            if ! command -v bgzip >/dev/null; then
                log "ERROR adjacent merging requires bgzip in the MethBat runtime"
                exit 1
            fi
        fi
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

        selector_version="$(methbat_cpg_mask --version 2>/dev/null)" || selector_version=
        if [[ ! "${selector_version}" =~ ^methbat_cpg_mask\ ([0-9]+)$ ]] || (( BASH_REMATCH[1] < 3 )); then
            log "ERROR set runtime_attr_override.docker to a Prepare QTL MethBat image with CpG mask selector version 3 or later"
            exit 1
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
        if ( cd "${work}" && tabix -h "${src}" "${CHROMO}" ) | gzip -1 -c > "${tmp}" && check_index_slice; then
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
       | gzip -1 -c > "${tmp}"
    if [[ -s "${work}/alternate" ]]; then
        IFS= read -r alternate < "${work}/alternate"
        fail_contig_mismatch "${alternate}"
    fi
    method=stream
fi

mkdir -p "${out%/*}"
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
                if [[ ! -s "${out}" ]]; then
                    printf '%s\t%s\t%s\n' "${identifier}" "${src}" "${out}" || return 1
                fi
            done < fetch_jobs.tsv > "${retry_jobs}" || return 1
            if [[ ! -s "${retry_jobs}" ]]; then return 1; fi

            log "retrying $(wc -l < "${retry_jobs}" | tr -d ' ') unfinished BED files after the first staging pass"
            fetch_pass "${retry_jobs}" 2
        }

        # Each worker reports success after installing its BED.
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

        mask_start=${SECONDS}
        tally_workers=$((download_workers < 8 ? download_workers : 8))
        LC_ALL=C awk -F '\t' '$3 ~ /\.combined\.bed\.gz$/ { print $3 }' fetch_jobs.tsv > combined_slices.list
        mask_args=(--segmentation-presence-output segmentation_cpg_mask.bed)
        log "recording combined CpGs in ${chromo} with positive read depth in at least 90% of donors"
        if (( median_depth > 0 )); then
            log "screening CpGs in ${chromo}: cohort median depth >= ${median_depth}, missing depths counted as zero"
            mask_args+=(--min-median-depth "${median_depth}" --output cohort_cpg_mask.bed --bitmap-output cohort_cpg_mask.bin)
        fi
        methbat_cpg_mask select --chromosome "${chromo}" --combined-list combined_slices.list \
            --threads "${tally_workers}" "${mask_args[@]}"
        gzip -c segmentation_cpg_mask.bed > "output/${run_prefix}.segmentation_cpg_mask.bed.gz"
        log "segmentation_cpg_mask_selection_seconds=$((SECONDS - mask_start))"

        skip_segmentation=false
        if (( median_depth > 0 )); then
            retained_cpgs=$(awk '!/^#/ && NF { ++n } END { print n + 0 }' cohort_cpg_mask.bed)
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
trap 'rm -f "$temp"' EXIT
methbat_cpg_mask filter --chromosome "${CHROMO}" --bitmap-mask cohort_cpg_mask.bin --bed "${bed}" \
    | gzip -1 -c > "${temp}"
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
                --min-sample-frac 0.9 \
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

        if ~{true="true" false="false" merge_adjacent_segments}; then
            (
            merge_dir=$(mktemp -d .methbat_adjacent.XXXXXX)
            trap 'rm -rf -- "$merge_dir"' EXIT
            merge_worker="${merge_dir}/merge.py"
            # Generated by tools/methbat/sync_merge_worker.py from the shared merge task.
            cat > "${merge_worker}" <<'METHBAT_CHROMOSOME_MERGE_PY'
import argparse
import csv
import gzip
import math
import re
import sys
from collections import Counter
from decimal import Decimal
from itertools import chain, groupby
from pathlib import Path

CHROM_RANK = {str(i): i for i in range(1, 23)}
CHROM_RANK.update({"X": 23, "Y": 24, "M": 25, "MT": 25})

def rank(chrom):
    # chr1..chr22, chrX, chrY, chrM, then any other contig by name.
    bare = chrom[3:] if chrom.lower().startswith("chr") else chrom
    r = CHROM_RANK.get(bare.upper())
    return (0, r, "") if r is not None else (1, 0, chrom)

def fail(msg):
    sys.exit(f"ERROR {msg}")


def open_local(path):
    if path.startswith("gs://"):
        fail(f"localization error: unresolved cloud URI {path}")
    try:
        with open(path, "rb") as handle:
            compressed = handle.read(2) == b"\x1f\x8b"
        return gzip.open(path, "rt") if compressed else open(path)
    except OSError as error:
        fail(f"localization error: cannot read {path}: {error.strerror}")


def read_value(list_path):
    with open_local(list_path) as handle:
        values = handle.read().splitlines()
    if len(values) != 1:
        fail(f"expected one value in {list_path}")
    return values[0]

def header_value(lines, key):
    if key == "columns":
        return next((line.rstrip("\n") for line in lines if line.split("\t", 1)[0] in {"#chr", "#chrom"}), None)
    return next((line.rstrip("\n") for line in lines if line.startswith(key)), None)


def score_metadata(line):
    fields = re.split(r"\s*[:=]\s*|\s+", line.lstrip("#").strip(), maxsplit=1)
    return fields[0], fields[1] if len(fields) == 2 else ""


def bedgraph_score_units(header, path, unversioned_units):
    units = set()
    for line in header:
        key, value = score_metadata(line)
        if key == "score_units":
            if value not in {"fraction", "percent"}:
                fail(f"{path}: expected score_units=fraction or score_units=percent")
            units.add(value)
        elif key == "methbat_version":
            version = re.fullmatch(r"(?:methbat\s+)?v?(\d+)\.(\d+)\.\d+(?:[-+][\w.+-]+)?", value)
            if version and version[1] == "1":
                units.add("percent")
            elif version and version.groups() == ("0", "17"):
                units.add("fraction")
            else:
                fail(f"{path}: unsupported MethBat version for bedGraph score units: {value!r}")
    if len(units) > 1:
        fail(f"{path}: conflicting bedGraph score units in metadata")
    if units:
        return units.pop()
    if unversioned_units is None:
        fail(f"{path}: missing bedGraph score units, set unversioned_bedgraph_score_units")
    return unversioned_units


def read_shard(handle, path, *, chromosome=None, bedgraph=False, unversioned_units=None):
    header = []
    lines = enumerate(handle, 1)
    for n, line in lines:
        if line.startswith("#"):
            header.append(line)
        elif line.strip():
            units = bedgraph_score_units(header, path, unversioned_units) if bedgraph else None
            columns = header_value(header, "columns")
            column_count = columns.count("\t") + 1 if columns is not None else None
            rows = parse_rows(chain([(n, line)], lines), path, chromosome, column_count, units)
            return header, rows, units
    return header, iter(()), None


def parse_rows(lines, path, chromosome, column_count, score_units):
    upper_score = {"fraction": 1, "percent": 100}.get(score_units)
    for n, line in lines:
        if line.startswith("#"):
            fail(f"{path}:{n}: header line after data rows")
        if not line.strip():
            continue
        line = line.rstrip("\r\n")
        fields = line.split("\t", 3)
        if len(fields) < 3:
            fail(f"{path}:{n}: expected at least 3 tab-separated columns")
        if column_count is not None and line.count("\t") + 1 != column_count:
            fail(f"{path}:{n}: expected {column_count} columns from the BED header")
        chrom = fields[0]
        if not chrom.strip():
            fail(f"{path}:{n}: missing chromosome")
        if chromosome is None:
            chromosome = chrom
        elif chrom != chromosome:
            fail(f"{path}:{n}: expected chromosome {chromosome!r}, found {chrom!r}")
        if owner.setdefault(chrom, path) != path:
            fail(f"{chrom} appears in both {owner[chrom]} and {path}; pass each chromosome once")
        try:
            start, end = int(fields[1]), int(fields[2])
        except ValueError:
            fail(f"{path}:{n}: non-integer start/end")
        if upper_score is not None:
            if len(fields) != 4 or "\t" in fields[3]:
                fail(f"{path}:{n}: expected exactly four bedGraph columns")
            try:
                score = float(fields[3])
            except ValueError:
                fail(f"{path}:{n}: invalid bedGraph score")
            if not 0 <= score <= upper_score:
                fail(f"{path}:{n}: bedGraph score must be between 0 and {upper_score} ({score_units})")
        yield (rank(chrom), start, end, chrom, line + "\n")


def sorted_profile_rows(path, chrom):
    with open_local(path) as handle:
        _, rows, _ = read_shard(handle, path, chromosome=chrom)
        previous = None
        for _, start, end, _, line in rows:
            coordinate = (start, end)
            if previous is not None and coordinate < previous:
                fail(f"{path}: profile BED is not in coordinate order")
            previous = coordinate
            yield line


def methylation_class(score, cutoffs):
    if cutoffs is None:
        return None
    unmethylated_max, methylated_min = cutoffs
    if score <= unmethylated_max:
        return "unmethylated"
    if score >= methylated_min:
        return "methylated"
    return "intermediate"


def adjacent_groups(rows, max_gap_bp, score_difference, class_cutoffs):
    previous_end = None
    previous_score = None
    previous_class = None
    group = []
    for _, start, end, chrom, line in rows:
        if not 0 <= start < end:
            fail(f"{chrom}:{start}-{end}: invalid bedGraph interval for adjacent merge")
        score = Decimal(line.rsplit("\t", 1)[1].strip())
        category = methylation_class(score, class_cutoffs)
        if previous_end is not None:
            gap = start - previous_end
            if gap < 0:
                fail(f"{chrom}:{start}-{end}: overlapping segments in adjacent merge")
            # Compare the original neighbors even when several joins form one group.
            same_class_allows_any_difference = category in ("unmethylated", "methylated")
            score_matches = category == previous_class and (
                same_class_allows_any_difference or abs(score - previous_score) <= score_difference
            )
            if gap > max_gap_bp or not score_matches:
                yield group
                group = []
        group.append((start, end, score))
        previous_end, previous_score, previous_class = end, score, category
    if group:
        yield group


def read_native_merge_regions(path, combined):
    labels = (
        {"Unmethylated", "Methylated", "U", "M"}
        if combined else {"AlleleSpecificMethylation", "ASM"}
    )
    regions = {}
    with open_local(path) as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 4:
                fail(f"{path}:{number}: expected chromosome, start, end, and native region label")
            chrom, left, right, label = fields
            if label not in labels:
                continue
            try:
                start, end = int(left), int(right)
            except ValueError:
                fail(f"{path}:{number}: expected integer native region coordinates")
            if not chrom or any(char.isspace() for char in chrom) or not 0 <= start < end:
                fail(f"{path}:{number}: invalid native region interval")
            regions.setdefault(chrom, []).append((start, end))
    for spans in regions.values():
        spans.sort()
    return regions


def native_merge_stage_one(chrom, chrom_rows, native_regions):
    from decimal import InvalidOperation

    def fitted_segments():
        previous_end = 0
        for _, start, end, row_chrom, line in chrom_rows:
            if row_chrom != chrom or not previous_end <= start < end:
                fail(f"{row_chrom}:{start}-{end}: invalid or overlapping fitted interval in two-pass merge")
            try:
                score = Decimal(line.rsplit("\t", 1)[1].strip())
            except (IndexError, InvalidOperation):
                fail(f"{chrom}:{start}-{end}: invalid fitted score in two-pass merge")
            if not score.is_finite():
                fail(f"{chrom}:{start}-{end}: invalid fitted score in two-pass merge")
            width = end - start
            yield start, end, width, width * score, 1
            previous_end = end

    fitted = iter(fitted_segments())
    current = next(fitted, None)
    previous_label_end = 0
    for start, end in native_regions:
        if not previous_label_end <= start < end:
            fail(f"{chrom}:{start}-{end}: invalid or overlapping native region in two-pass merge")
        previous_label_end = end
        # Keep every fitted interval that is outside the next native label.
        while current is not None and current[1] <= start:
            yield current
            current = next(fitted, None)
        if current is None or current[0] != start:
            fail(f"{chrom}:{start}-{end}: native region start does not match a fitted boundary")

        covered_bp = count = 0
        mass = Decimal(0)
        last_end = start
        while current is not None and current[0] < end:
            if current[1] > end:
                fail(f"{chrom}:{start}-{end}: native region end does not match a fitted boundary")
            _, last_end, width, score_mass, _ = current
            covered_bp += width
            mass += score_mass
            count += 1
            current = next(fitted, None)
        if last_end != end:
            fail(f"{chrom}:{start}-{end}: native region end does not match a fitted boundary")
        yield start, end, covered_bp, mass, count

    if current is not None:
        yield current
    yield from fitted


def two_pass_groups(chrom_rows, native_regions, max_gap_bp, score_difference):
    from decimal import localcontext

    rows = iter(chrom_rows)
    first = next(rows, None)
    if first is None:
        return
    chrom = first[3]
    with localcontext() as context:
        # Preserve native score digits through two products with genome-scale spans.
        context.prec = max(context.prec, 50)
        group = []
        for current in native_merge_stage_one(chrom, chain((first,), rows), native_regions):
            if group:
                _, previous_end, previous_bp, previous_mass, _ = group[-1]
                start, _, covered_bp, mass, _ = current
                difference = abs(previous_mass * covered_bp - mass * previous_bp)
                cutoff = score_difference * previous_bp * covered_bp
                if start - previous_end > max_gap_bp or difference > cutoff:
                    yield group
                    group = []
            group.append(current)
        if group:
            yield group

def write_adjacent_outputs(directory, rows, header, columns, units, max_gap_bp, merge_classes, native_regions):
    unit_per_percentage_point = Decimal("1") if units == "percent" else Decimal("0.01")
    score_difference = 5 * unit_per_percentage_point
    class_cutoffs = (20 * unit_per_percentage_point, 80 * unit_per_percentage_point) if merge_classes else None
    two_pass = native_regions is not None
    rule = (
        "class_aware;unmethylated_max_percent=20;methylated_min_percent=80;intermediate_max_difference_pp=5"
        if merge_classes else "score_difference;max_difference_pp=5"
    )
    compare = "native_neighbors"
    if two_pass:
        rule = "native_regions_then_score_difference;max_difference_pp=5"
        compare = "first_pass_neighbors"
    merged_intervals = {}
    with (directory / "adjacent.bedgraph").open("w") as track, (directory / "adjacent.summary.tsv").open("w", newline="") as summary:
        if units is not None:
            track.write(f"#score_units={units}\n")
        track.writelines(line for line in header if header_value([line], "columns") is None)
        track.write(f"#postprocess=adjacent_merge;max_gap_bp={max_gap_bp};rule={rule};"
                    f"score_difference_inclusive=true;compare={compare};mean=native_span_weighted\n")
        track.write((columns or "#chrom\tstart\tend\tscore") + "\n")
        counts = csv.writer(summary, delimiter="\t", lineterminator="\n")
        stage_column = ("native_class_segments",) if two_pass else ()
        counts.writerow(("chrom", "native_segments", *stage_column, "merged_segments", "joined_groups",
                         "native_span_bp", "merged_span_bp", "bridged_bp"))
        for chrom, chrom_rows in groupby(rows, key=lambda row: row[3]):
            if chrom in merged_intervals:
                fail(f"{chrom}: nonconsecutive chromosome blocks in adjacent merge")
            chrom_intervals = merged_intervals.setdefault(chrom, [])
            native_count = stage_one_count = joined_count = native_span = merged_span = 0
            groups = (
                two_pass_groups(chrom_rows, native_regions.get(chrom, ()), max_gap_bp, score_difference)
                if two_pass else adjacent_groups(chrom_rows, max_gap_bp, score_difference, class_cutoffs)
            )
            for group in groups:
                start = group[0][0]
                end = group[-1][1]
                source_count = len(group)
                if two_pass:
                    source_span = sum(part[2] for part in group)
                    score_text = str(sum(part[3] for part in group) / source_span)
                    source_count = sum(part[4] for part in group)
                    stage_one_count += len(group)
                else:
                    score = group[0][2]
                    source_span = sum(right - left for left, right, _ in group)
                    if source_count > 1 and merge_classes:
                        # Keep exact class endpoints on the same side of the cutoff.
                        score = sum((right - left) * value for left, right, value in group) / source_span
                    elif source_count > 1:
                        score = math.fsum((right - left) * float(value) for left, right, value in group) / source_span
                    score_text = str(score) if merge_classes else f"{float(score):.17g}"
                track.write(f"{chrom}\t{start}\t{end}\t{score_text}\n")
                chrom_intervals.append((start, end))
                native_count += source_count
                joined_count += source_count > 1
                native_span += source_span
                merged_span += end - start
            stage_count = (stage_one_count,) if two_pass else ()
            counts.writerow((chrom, native_count, *stage_count, len(chrom_intervals), joined_count,
                             native_span, merged_span, merged_span - native_span))
    return merged_intervals


def write_adjacent_masks(directory, rows, expected_chromosomes, paths, track_name, merged_intervals):
    """Keep canonical CpGs in the union of native fitted intervals."""
    interval_bounds = {}
    for index, (_, start, end, chrom, _) in enumerate(rows):
        begin, stop = interval_bounds.get(chrom, (index, index))
        if not 0 <= start < end or stop != index or (index > begin and start < rows[index - 1][2]):
            fail(f"{chrom}:{start}-{end}: invalid native interval order for the adjacent mask")
        interval_bounds[chrom] = (begin, index + 1)
    targets = set(interval_bounds) | {chrom for chrom in expected_chromosomes if chrom is not None}

    masks = {}
    for path in paths:
        header = []
        marker = None
        with open_local(path) as source:
            for line_number, line in enumerate(source, 1):
                if not line.strip():
                    continue
                if not line.startswith("#"):
                    break
                if line.startswith("#chromosome="):
                    chrom = line[len("#chromosome="):].rstrip("\r\n")
                    if marker is not None or not chrom or any(char.isspace() for char in chrom):
                        fail(f"{path}:{line_number}: expected one valid #chromosome= marker")
                    marker = chrom
                if line.startswith("#postprocess=adjacent_profile_mask;"):
                    fail(f"{path}:{line_number}: expected a canonical segmentation CpG mask")
                header.append(line.rstrip("\r\n") + "\n")
        if marker is None:
            fail(f"{path}: missing #chromosome= marker in the segmentation CpG mask")
        if marker in masks:
            fail(f"{marker}: duplicate segmentation CpG masks in {masks[marker][0]} and {path}")
        masks[marker] = (path, header)

    missing = targets - masks.keys()
    if missing:
        fail(f"segmentation CpG masks missing for {', '.join(sorted(missing, key=rank))}")

    mask_dir = directory / "adjacent-cpg-masks"
    mask_dir.mkdir()
    region_counts = {}
    for index, chrom in enumerate(sorted(targets, key=lambda name: (rank(name), name))):
        path, header = masks[chrom]
        member, stop = interval_bounds.get(chrom, (0, 0))
        intervals = merged_intervals.get(chrom, ())
        counts = [0] * len(intervals)
        region_index = 0
        output_path = mask_dir / f"{track_name}.{index:05d}.segmentation_cpg_mask.bed.gz"
        previous = -1
        input_count = kept_count = 0
        with open_local(path) as source, gzip.open(output_path, "wt", encoding="utf-8", compresslevel=1) as target:
            columns_index = next(
                (i for i, line in enumerate(header) if line.split("\t", 1)[0] in {"#chr", "#chrom"}),
                len(header),
            )
            target.writelines(header[:columns_index])
            target.write("#postprocess=adjacent_profile_mask;site_filter=canonical_sites_in_native_fitted_intervals\n")
            target.writelines(header[columns_index:])
            for line_number, line in enumerate(source, 1):
                if not line.strip():
                    continue
                if line.startswith("#"):
                    if input_count:
                        fail(f"{path}:{line_number}: mask header after site rows")
                    continue
                fields = line.rstrip("\r\n").split("\t", 3)
                if len(fields) < 3 or fields[0] != chrom:
                    fail(f"{path}:{line_number}: expected a {chrom} CpG BED row")
                try:
                    start, end = int(fields[1]), int(fields[2])
                except ValueError:
                    fail(f"{path}:{line_number}: noninteger CpG coordinates")
                if start <= previous or end != start + 1:
                    fail(f"{path}:{line_number}: CpG sites must be nonnegative, sorted, unique, and one base long")
                previous = start
                input_count += 1
                while member < stop and rows[member][2] <= start:
                    member += 1
                if member < stop and rows[member][1] <= start:
                    while region_index < len(intervals) and intervals[region_index][1] <= start:
                        region_index += 1
                    if region_index == len(intervals) or start < intervals[region_index][0]:
                        fail(f"{chrom}:{start}: retained CpG is outside the adjacent merge intervals")
                    counts[region_index] += 1
                    target.write(line.rstrip("\r\n") + "\n")
                    kept_count += 1
        region_counts[chrom] = counts
        print(f"stage=adjacent_profile_mask chromosome={chrom} "
              f"canonical_sites={input_count} retained_sites={kept_count}", file=sys.stderr)
    with gzip.open(directory / "adjacent.cpg_counts.tsv.gz", "wt", encoding="utf-8", compresslevel=1) as target:
        target.write("region_id\tn_shared_cpgs\n")
        for chrom, intervals in merged_intervals.items():
            for (start, end), count in zip(intervals, region_counts[chrom]):
                target.write(f"{chrom}:{start}-{end}\t{count}\n")

parser = argparse.ArgumentParser()
parser.add_argument("output_name_list")
parser.add_argument("regions_tsv_name_list")
parser.add_argument("shards_list")
parser.add_argument("is_profile_bed", choices=("true", "false"))
parser.add_argument("--unversioned-bedgraph-score-units", choices=("fraction", "percent"))
parser.add_argument("--expected-chromosomes-list")
parser.add_argument("--adjacent-dir", type=Path)
parser.add_argument("--adjacent-mode", choices=("one_pass", "two_pass"), default="one_pass")
parser.add_argument("--native-regions-list")
parser.add_argument("--adjacent-max-gap-bp", type=int)
parser.add_argument("--merge-methylation-classes", action="store_true")
parser.add_argument("--segmentation-cpg-masks-list")
args = parser.parse_args()
output_name = read_value(args.output_name_list)
out_path = output_name + ".gz"
tsv_path = read_value(args.regions_tsv_name_list)
is_profile_bed = args.is_profile_bed == "true"
is_bedgraph = output_name.endswith(".bedgraph")
if args.adjacent_dir is not None:
    if not is_bedgraph or is_profile_bed:
        fail("adjacent merging requires a fitted bedGraph")
    if args.adjacent_max_gap_bp < 0:
        fail("adjacent_merge_max_gap_bp must be zero or greater")
    if args.adjacent_mode == "two_pass" and not args.native_regions_list:
        fail("two-pass adjacent merging requires the native region BED")
with open_local(args.shards_list) as handle:
    paths = handle.read().splitlines()
if not paths:
    fail("no input files to merge")
if args.expected_chromosomes_list:
    with open_local(args.expected_chromosomes_list) as handle:
        expected_chromosomes = handle.read().splitlines()
    if len(expected_chromosomes) != len(paths):
        fail("expected one chromosome label per input file")
    if any(not chromosome.strip() for chromosome in expected_chromosomes):
        fail("expected chromosome names must be nonempty")
else:
    expected_chromosomes = [None] * len(paths)
repeated = sorted(path for path, count in Counter(paths).items() if count > 1)
if repeated:
    fail(f"same file passed more than once: {repeated}")

inputs, rows, owner = [], [], {}
merged_score_units = None
for path, chromosome in zip(paths, expected_chromosomes):
    with open_local(path) as handle:
        header, shard_rows, units = read_shard(
            handle, path, chromosome=chromosome, bedgraph=is_bedgraph,
            unversioned_units=args.unversioned_bedgraph_score_units
        )
        if units is not None:
            if merged_score_units is not None and units != merged_score_units:
                fail(f"{path}: mixed bedGraph score units ({units} and {merged_score_units})")
            merged_score_units = units
        first = next(shard_rows, None)
        if is_profile_bed:
            columns = header_value(header, "columns")
            if columns is None or columns.split("\t", 4)[:4] != ["#chr", "start", "end", "phenotype_id"]:
                fail(f"{path}: missing or invalid profile BED column header")
        elif first is not None:
            rows.extend(chain([first], shard_rows))
        inputs.append((first, path, header))

inputs.sort(key=lambda entry: entry[0][0] if entry[0] is not None else (2, 0, ""))
# Empty shards can have no column header. Compare headers for files with data or a schema.
with_schema = [entry for entry in inputs if entry[0] is not None or header_value(entry[2], "columns") is not None]
reference = with_schema[0] if with_schema else next((entry for entry in inputs if entry[2]), inputs[0])
_, reference_path, header = reference
columns = header_value(header, "columns")
for _, path, other in with_schema[1:]:
    if header_value(other, "columns") != columns:
        fail(f"column header in {path} differs from {reference_path}; check the file type and sample order")
versions = {header_value(h, "#methbat_version") for _, _, h in inputs}
versions.discard(None)
if len(versions) > 1:
    print(f"WARN inputs come from different methbat versions: {sorted(versions)}", file=sys.stderr)
without_schema = len(inputs) - len(with_schema)
if without_schema:
    print(f"Skipped header comparison for {without_schema} input files with no data or column header", file=sys.stderr)

if is_profile_bed:
    # Each profile shard is already sorted. Stream the sample columns to bound memory use.
    data_lines = chain.from_iterable(sorted_profile_rows(path, first[3]) for first, path, _ in inputs if first is not None)
else:
    rows.sort(key=lambda row: row[:3])
    data_lines = (row[4] for row in rows)

if merged_score_units is not None:
    sys.stdout.write(f"#score_units={merged_score_units}\n")
    header = [line for line in header if score_metadata(line)[0] != "score_units"]
sys.stdout.writelines(header)
per_chrom = Counter()
for line in data_lines:
    sys.stdout.write(line)
    per_chrom[line.split("\t", 1)[0]] += 1

if args.adjacent_dir is not None:
    native_regions = None
    if args.adjacent_mode == "two_pass":
        path = read_value(args.native_regions_list)
        native_regions = read_native_merge_regions(path, combined=args.merge_methylation_classes)
        empty_targets_with_labels = (set(expected_chromosomes) - per_chrom.keys()) & native_regions.keys()
        if empty_targets_with_labels:
            fail(f"native regions have no fitted intervals for {', '.join(sorted(empty_targets_with_labels, key=rank))}")
    merged_intervals = write_adjacent_outputs(args.adjacent_dir, rows, header, columns,
                                              merged_score_units, args.adjacent_max_gap_bp,
                                              args.merge_methylation_classes, native_regions)
    if args.segmentation_cpg_masks_list:
        with open_local(args.segmentation_cpg_masks_list) as handle:
            mask_paths = handle.read().splitlines()
        write_adjacent_masks(args.adjacent_dir, rows, expected_chromosomes, mask_paths,
                             Path(output_name).stem, merged_intervals)

if tsv_path:
    # methbat profile treats '#' lines as comments and reads the next line as the
    # column header, so the header must be a plain row. It reads the label from
    # cpg_label; a column named summary_label is dropped.
    if columns is None:
        fail("no '#chrom' column header in the inputs; cannot write the profile regions TSV")
    names = columns.lstrip("#").split("\t")
    names = ["cpg_label" if n == "summary_label" else n for n in names]
    with open(tsv_path, "w") as out:
        out.write("\t".join(names) + "\n")
        out.writelines(r[4] for r in rows)

print(f"merged {len(paths)} files, {sum(per_chrom.values())} rows, {len(per_chrom)} chromosomes into {out_path}", file=sys.stderr)
for chrom, count in per_chrom.items():
    print(f"  {chrom}\t{count}", file=sys.stderr)
METHBAT_CHROMOSOME_MERGE_PY
            printf '\n' > "${merge_dir}/regions_tsv.list"
            printf '%s\n' "${chromo}" > "${merge_dir}/chromosome.list"
            printf '%s\n' "output/${run_prefix}.meth_regions.bed" > "${merge_dir}/native_regions.list"
            printf '%s\n' "output/${run_prefix}.segmentation_cpg_mask.bed.gz" > "${merge_dir}/mask.list"
            for track in combined_methyl asm; do
                track_dir="${merge_dir}/${track}"
                mkdir "${track_dir}"
                track_name="${run_prefix}.${track}"
                adjacent_prefix="output/${track_name}.native_then_5pp_~{adjacent_merge_max_gap_bp}bp"
                printf '%s\n' "${track_name}.bedgraph" > "${track_dir}/output.list"
                printf '%s\n' "output/${track_name}.bedgraph" > "${track_dir}/files.list"
                merge_args=(--unversioned-bedgraph-score-units fraction)
                if [[ "${track}" == combined_methyl ]]; then
                    merge_args+=(--merge-methylation-classes)
                fi
                log "stage=adjacent_merge track=${track} start_time=$(date -u +%FT%TZ) dimensions=rule:native_then_5pp,max_gap_bp:~{adjacent_merge_max_gap_bp}"
                python3 "${merge_worker}" "${track_dir}/output.list" "${merge_dir}/regions_tsv.list" \
                    "${track_dir}/files.list" false --expected-chromosomes-list "${merge_dir}/chromosome.list" \
                    --native-regions-list "${merge_dir}/native_regions.list" --segmentation-cpg-masks-list "${merge_dir}/mask.list" \
                    --adjacent-dir "${track_dir}" --adjacent-mode two_pass --adjacent-max-gap-bp ~{adjacent_merge_max_gap_bp} \
                    "${merge_args[@]}" > /dev/null
                bgzip -c < "${track_dir}/adjacent.bedgraph" > "${adjacent_prefix}.bedgraph.gz"
                if ~{true="true" false="false" bgzip_and_index}; then
                    tabix -p bed -- "${adjacent_prefix}.bedgraph.gz"
                fi
                mv -- "${track_dir}/adjacent.summary.tsv" "${adjacent_prefix}.summary.tsv"
                mv -- "${track_dir}/adjacent.cpg_counts.tsv.gz" "${adjacent_prefix}.cpg_counts.tsv.gz"
                mv -- "${track_dir}/adjacent-cpg-masks/${track_name}.00000.segmentation_cpg_mask.bed.gz" output/
                log "stage=adjacent_merge track=${track} completion_time=$(date -u +%FT%TZ) outputs=${adjacent_prefix}.bedgraph.gz,${adjacent_prefix}.summary.tsv,${adjacent_prefix}.cpg_counts.tsv.gz"
            done
            )
        fi
        log "output_disk_kib=$(du -sk output | cut -f 1)"
        ) 2>&1 | tee "${log_file}"
    >>>

    output {
        File meth_regions_bed = "output/~{prefix}.meth_regions.bed"
        File combined_methyl_bedgraph = "output/~{prefix}.combined_methyl.bedgraph"
        File asm_bedgraph = "output/~{prefix}.asm.bedgraph"
        File jointseg_log = "output/~{prefix}.jointseg.log"
        File segmentation_cpg_mask = "output/~{prefix}.segmentation_cpg_mask.bed.gz"
        File? combined_methyl_adjacent_bedgraph_gz = "output/~{prefix}.combined_methyl~{adjacent_suffix}.bedgraph.gz"
        File? combined_methyl_adjacent_bedgraph_tbi = "output/~{prefix}.combined_methyl~{adjacent_suffix}.bedgraph.gz.tbi"
        File? combined_methyl_adjacent_merge_summary_tsv = "output/~{prefix}.combined_methyl~{adjacent_suffix}.summary.tsv"
        File? combined_methyl_adjacent_cpg_counts_tsv_gz = "output/~{prefix}.combined_methyl~{adjacent_suffix}.cpg_counts.tsv.gz"
        File? combined_methyl_adjacent_segmentation_cpg_mask = "output/~{prefix}.combined_methyl.00000.segmentation_cpg_mask.bed.gz"
        File? asm_adjacent_bedgraph_gz = "output/~{prefix}.asm~{adjacent_suffix}.bedgraph.gz"
        File? asm_adjacent_bedgraph_tbi = "output/~{prefix}.asm~{adjacent_suffix}.bedgraph.gz.tbi"
        File? asm_adjacent_merge_summary_tsv = "output/~{prefix}.asm~{adjacent_suffix}.summary.tsv"
        File? asm_adjacent_cpg_counts_tsv_gz = "output/~{prefix}.asm~{adjacent_suffix}.cpg_counts.tsv.gz"
        File? asm_adjacent_segmentation_cpg_mask = "output/~{prefix}.asm.00000.segmentation_cpg_mask.bed.gz"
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
        docker:             "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b5fc28fb07b1c007505a30194f160f2bedfee4f63966b554de1e296a1844e51f"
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

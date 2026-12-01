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
        # Fetches are network-bound, so this can exceed threads.
        Int download_parallelism = 32
        # Spot attempts before Cromwell falls back to an on-demand VM.
        Int preemptible_tries = 3
        Boolean allow_full_file_fallback = false
        String? gcs_billing_project

        Boolean condense_bed_labels = false
        Boolean enable_nodata_segments = false

        RuntimeAttr? runtime_attr_override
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

    # methbat joint-segment keeps per-CpG cohort aggregates rather than per-sample values.
    # Measured on v0.17: peak RSS ~0.6 KB/CpG + ~0.08 KB/CpG per thread, unchanged
    # from 25 to 100 samples. chr1 at 16 threads is ~5 GB; allow 4x plus 8 GB headroom.
    Int auto_mem_gb = ceil(cpg_millions * (0.6 + 0.08 * threads) * 4.0) + 8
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
            download_parallelism = download_parallelism,
            preemptible_tries = preemptible_tries,
            allow_full_file_fallback = allow_full_file_fallback,
            gcs_billing_project = gcs_billing_project,
            condense_bed_labels = condense_bed_labels,
            enable_nodata_segments = enable_nodata_segments,
            runtime_attr_override = runtime_attr_override
    }

    output {
        File meth_regions_bed = MethBat_joint_segmentation.meth_regions_bed
        File combined_methyl_bedgraph = MethBat_joint_segmentation.combined_methyl_bedgraph
        File asm_bedgraph = MethBat_joint_segmentation.asm_bedgraph
        File jointseg_log = MethBat_joint_segmentation.jointseg_log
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
        Int download_parallelism
        Int preemptible_tries
        Boolean allow_full_file_fallback = false
        String? gcs_billing_project
        Boolean condense_bed_labels
        Boolean enable_nodata_segments
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        mkdir -p output input_cpg tmp_fetch
        cohort_tsv="output/~{prefix}.cohort.tsv"
        log_file="output/~{prefix}.jointseg.log"
        billing="~{if defined(gcs_billing_project) then gcs_billing_project else ""}"
        chromo="~{chromo}"

        # Wait for tee to flush the log before Cromwell collects the output.
        (

        log() { echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] $*"; }

        log "start joint-seg chromo=${chromo} prefix=~{prefix}"
        log "requested threads=~{threads} mem_gb=~{mem_gb} disk_gb=~{disk_gb} download_parallelism=~{download_parallelism}"

        if (( ~{download_parallelism} < 1 || ~{threads} < 1 )); then
            log "ERROR threads and download_parallelism must be positive"
            exit 1
        fi

        # Validate the TSV before staging. AWK preserves empty tab-separated fields.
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
            {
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
        ' "~{manifest_file}" > fetch_jobs.tsv

        export CHROMO="${chromo}" BILLING="${billing}" ALLOW_FALLBACK="~{allow_full_file_fallback}"
        export FETCH_TMP="${PWD}/tmp_fetch" TOKEN_FILE="${PWD}/tmp_fetch/gcs_token" TOKEN_SH="${PWD}/token.sh"
        if [[ -n "${billing}" ]]; then
            # htslib's GCS plugin sends this as X-Goog-User-Project (requester pays).
            export GCS_REQUESTER_PAYS_PROJECT="${billing}"
        fi

        # Prints an OAuth token for htslib (empty if none can be had). Tokens last 1 h,
        # so the cached copy is refreshed after 30 min; writes go through a temp file
        # so parallel callers never see a partial token. Serialize refreshes and fall back to the GCE
        # metadata server, which works on Cromwell/Terra VMs even without gcloud.
        cat > token.sh <<'TOKEN'
#!/usr/bin/env bash
set -uo pipefail
fresh_token() {
    [[ -s "${TOKEN_FILE}" ]] && (( $(date +%s) - $(stat -c %Y "${TOKEN_FILE}") < 1800 ))
}
if fresh_token; then
    cat "${TOKEN_FILE}"
    exit 0
fi
if command -v flock >/dev/null 2>&1; then
    exec 9>"${TOKEN_FILE}.lock"
    flock -x 9
    if fresh_token; then
        cat "${TOKEN_FILE}"
        exit 0
    fi
fi
t="${TOKEN_FILE}.$$"
{
    gcloud auth application-default print-access-token 2>/dev/null \
    || gcloud auth print-access-token 2>/dev/null \
    || curl -sf --max-time 10 -H 'Metadata-Flavor: Google' \
        'http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token' 2>/dev/null \
       | sed -n 's/.*"access_token" *: *"\([^"]*\)".*/\1/p'
} | head -n 1 | tr -d '[:space:]' > "${t}"
if [[ -s "${t}" ]]; then
    mv -f "${t}" "${TOKEN_FILE}"
else
    rm -f "${t}"
fi
cat "${TOKEN_FILE}" 2>/dev/null || true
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

method=none
if [[ "${USE_TABIX}" == "1" ]]; then
    if [[ "${src}" == gs://* ]]; then
        # An empty GCS_OAUTH_TOKEN would make htslib send a blank Authorization header.
        tok="$(bash "${TOKEN_SH}")"
        if [[ -n "${tok}" ]]; then export GCS_OAUTH_TOKEN="${tok}"; else unset GCS_OAUTH_TOKEN; fi
    fi
    # Retrying remote range reads is cheaper than rerunning the task.
    attempts=1
    if [[ "${src}" == gs://* ]]; then attempts=3; fi
    for (( attempt=1; attempt<=attempts; attempt++ )); do
        if ( cd "${work}" && tabix -h "${src}" "${CHROMO}" ) | gzip -1 -c > "${tmp}"; then
            method=tabix
            break
        fi
        if (( attempt < attempts )); then sleep "$((attempt * 2))"; fi
    done
fi

if [[ "${method}" == none ]]; then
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
       | LC_ALL=C awk -v c="${CHROMO}" 'BEGIN{OFS="\t"} $1 ~ /^#/ || $1==c {print}' \
       | gzip -1 -c > "${tmp}"
    method=stream
fi

mkdir -p "${out%/*}"
mv -f "${tmp}" "${out}"
if [[ "${method}" == stream ]]; then
    printf 'stream\n' >> "${FETCH_TMP}/methods.txt"
fi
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
        log "fetching ${chromo} from ${n_files} BEDs ($((n_files / 3)) samples), ~{download_parallelism} at a time"
        fetch_start=${SECONDS}
        : > tmp_fetch/methods.txt
        # GNU xargs stops dispatching new jobs when a worker exits 255.
        if ! tr '\t\n' '\000\000' < fetch_jobs.tsv \
                | xargs -0 -n 3 -P ~{download_parallelism} bash -c 'bash fetch_one.sh "$@" || exit 255' _; then
            log "ERROR one or more fetches failed"
            exit 1
        fi

        n_stream=$(wc -l < tmp_fetch/methods.txt | tr -d ' ')
        staged_kib=$(du -sk input_cpg | cut -f 1)
        log "fetch_seconds=$((SECONDS - fetch_start)) staged_disk_kib=${staged_kib} streamed_beds=${n_stream}/${n_files}"
        rm -rf tmp_fetch

        # ------------------------------------------------------------------
        # Joint segmentation
        # ------------------------------------------------------------------
        log "starting methbat joint-segment"

        extra_args=()
        if [[ "~{condense_bed_labels}" == "true" ]]; then
            extra_args+=(--condense-bed-labels)
        fi
        if [[ "~{enable_nodata_segments}" == "true" ]]; then
            extra_args+=(--enable-nodata-segments)
        fi

        python3 - "${chromo}" methbat joint-segment \
            -t ~{threads} \
            --input-collection "${cohort_tsv}" \
            --output-prefix "output/~{prefix}" \
            "${extra_args[@]}" <<'PYTHON'
import gzip
from pathlib import Path
import resource
import subprocess
import sys
import time

def has_data(path):
    with gzip.open(path, "rb") as bed:
        return any(row.strip() and not row.startswith(b"#") for row in bed)

if not any(has_data(path) for path in Path("input_cpg").glob("*/pileup.combined.bed.gz")):
    sys.exit(f"ERROR no combined CpG rows for {sys.argv[1]} in the cohort. Check contig naming.")

start = time.monotonic()
result = subprocess.run(sys.argv[2:])
peak_rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
print(f"segment_seconds={time.monotonic() - start:.1f} methbat_peak_rss_kib={peak_rss}", flush=True)
sys.exit(result.returncode if result.returncode >= 0 else 128 - result.returncode)
PYTHON

        log "output_disk_kib=$(du -sk output | cut -f 1)"
        log "methbat joint-segment finished"
        ) 2>&1 | tee "${log_file}"
    >>>

    output {
        File meth_regions_bed = "output/~{prefix}.meth_regions.bed"
        File combined_methyl_bedgraph = "output/~{prefix}.combined_methyl.bedgraph"
        File asm_bedgraph = "output/~{prefix}.asm.bedgraph"
        File jointseg_log = "output/~{prefix}.jointseg.log"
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

#!/usr/bin/env python3
"""Check the cadence and diagnostics of MethBat chromosome progress logs."""

import gzip
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from textwrap import dedent
import time


DESCRIPTOR = Path(__file__).resolve().parents[2] / "workflows/methylation/MethBat_jointseg_bychromosome.wdl"
source = DESCRIPTOR.read_text()
script = source[source.index("        n_files=$(wc -l < fetch_jobs.tsv"):source.index("        n_stream=$(wc -l < tmp_fetch/methods.txt")]
script = script.replace("~{download_parallelism}", "16")


def run(sample_count, *, fail_sample=False):
    with TemporaryDirectory() as directory:
        root = Path(directory)
        (root / "tmp_fetch").mkdir()
        worker = root / "fetch_one.sh"
        worker.write_text("""
if [[ "$1" == broken && "$2" == hp2 ]]; then
    echo "synthetic fetch failure" >&2
    exit 1
fi
mkdir -p "${3%/*}"
printf "synthetic BED\\n" > "$3"
printf 'STAGED_BED\\t%s\\n' "${3%/*}"
""")
        # Interleave the samples so 750 completed BEDs do not imply 250 completed samples.
        identifiers = ["broken" if fail_sample and i == sample_count - 1 else f"{i:05d}" for i in range(sample_count)]
        (root / "fetch_jobs.tsv").write_text("".join(
            f"{sample}\t{track}\tinput_cpg/{sample}/pileup.{track}.bed.gz\n"
            for track in ("combined", "hp1", "hp2") for sample in identifiers
        ))
        return subprocess.run(
            ["bash", "-c", 'set -euo pipefail\nchromo=chr2\nexport FETCH_TMP="$PWD/tmp_fetch" PROFILE_SAMPLES=false\nlog() { printf "%s\\n" "$*"; }\n' + script],
            cwd=root, capture_output=True, text=True, env=os.environ,
        )


def progress(result):
    return [tuple(map(int, values)) for values in re.findall(
        r"staged samples=(\d+)/(\d+) beds=(\d+)/(\d+)", result.stdout,
    )]


def test_staging():
    result = run(251)
    assert result.returncode == 0, result.stderr
    reports = progress(result)
    assert len(reports) == 2 and reports[-1] == (251, 251, 753, 753), reports
    assert reports[0][0:2] == (250, 251) and reports[0][2] >= 750 and reports[0][3] == 753, reports
    assert "STAGED_BED" not in result.stdout, "worker messages leaked into the job log"
    result = run(250)
    assert result.returncode == 0 and progress(result) == [(250, 250, 750, 750)], result.stdout
    result = run(2)
    assert result.returncode == 0 and progress(result) == [(2, 2, 6, 6)], result.stdout
    result = run(3, fail_sample=True)
    assert result.returncode != 0, result.stdout
    assert "ERROR one or more fetches failed" in result.stdout, result.stdout
    assert "retrying 1 unfinished BED" in result.stdout, result.stdout
    assert result.stderr.count("synthetic fetch failure") == 2, result.stderr
    assert all(completed < total for completed, total, _, _ in progress(result)), result.stdout
    # Check that awk flushes a checkpoint while the last sample is still pending.
    with TemporaryDirectory() as directory:
        root = Path(directory)
        (root / "tmp_fetch").mkdir()
        (root / "fetch_jobs.tsv").write_text("job\n" * 753)
        stage = root / "xargs"
        stage.write_text("#!/usr/bin/env python3\n" + dedent("""
    import sys
    import time
    from pathlib import Path

    sys.stdin.read()
    for sample in range(251):
        for _ in range(2):
            print(f"STAGED_BED\\t{sample}")
        if sample < 250:
            print(f"STAGED_BED\\t{sample}")
    sys.stdout.flush()
    while not Path("release").is_file():
        time.sleep(0.02)
    print("STAGED_BED\\t250")
    """))
        stage.chmod(0o700)
        job_log = root / "job.log"
        with job_log.open("w") as logfile:
            process = subprocess.Popen(
                ["bash", "-c", 'set -euo pipefail\nchromo=chr2\nexport FETCH_TMP="$PWD/tmp_fetch" PROFILE_SAMPLES=false\nlog() { printf "%s\\n" "$*"; }\n' + script],
                cwd=root, stdout=logfile, stderr=logfile, env=os.environ | {"PATH": f"{root}:{os.environ['PATH']}"},
            )
            try:
                deadline = time.monotonic() + 5
                while "staged samples=250/251" not in job_log.read_text() and time.monotonic() < deadline:
                    time.sleep(0.02)
                assert "staged samples=250/251" in job_log.read_text(), job_log.read_text()
                assert "staged samples=251/251" not in job_log.read_text(), job_log.read_text()
            finally:
                (root / "release").touch()
                process.wait(timeout=5)
        assert process.returncode == 0, job_log.read_text()
        assert "staged samples=251/251 beds=753/753" in job_log.read_text(), job_log.read_text()


def embedded(label):
    return re.search(rf"<<'{label}'\n(.*?)\n{label}\n", source, re.S)[1]


def test_staging_contig_aliases():
    profile_source = DESCRIPTOR.with_name("MethBat_profile_segments.wdl").read_text()
    profile_batch = re.search(r"<<'PYTHON_BATCH'\n(.*?)\nPYTHON_BATCH\n", profile_source, re.S)[1]
    cases = (
        ("chr21", "chr21", "ok", "chr21\t10\t11\t50\n", None),
        ("chr21", "chr7", "ok", "", None),
        ("chr21", "21", "ok", "", "21"),
        ("21", "chr21", "ok", "", "chr21"),
        ("chrM", "MT", "ok", "", "MT"),
        ("chr21", "21", "no-range", "", "21"),
        ("chr21", "chr7", "no-list", "", None),
    )
    with TemporaryDirectory() as directory:
        root = Path(directory)
        (root / "tmp_fetch").mkdir()
        (root / "fetch_one.sh").write_text(embedded("FETCH"))
        (root / "token_fixture.py").write_text("print('test-token')\n")
        (root / "profile_stage.py").write_text(profile_batch)
        stubs = {
            "tabix": r"""
import os, sys
args = sys.argv[1:]
assert os.environ["GCS_REQUESTER_PAYS_PROJECT"] == "test-billing"
assert os.environ["GCS_OAUTH_TOKEN"] == "test-token"
assert args[1] == "gs://fixtures/donor_a.combined.bed.gz"
contig = os.environ["FIXTURE_CONTIG"]
status = os.environ["FIXTURE_INDEX_STATUS"]
if args[0] == "-l":
    if status == "no-list":
        sys.exit(1)
    print(contig)
elif args[0] == "-h":
    if status == "no-range":
        sys.exit(1)
    print("#synthetic header")
    if args[2] == contig:
        print(f"{contig}\t10\t11\t50")
else:
    raise AssertionError(args)
""",
            "gsutil": r"""
import gzip, os, sys
from pathlib import Path
assert sys.argv[1:] == ["-u", "test-billing", "cat", "gs://fixtures/donor_a.combined.bed.gz"]
Path(os.environ["FIXTURE_FALLBACK"]).touch()
contig = os.environ["FIXTURE_CONTIG"]
sys.stdout.buffer.write(gzip.compress(f"#synthetic header\n{contig}\t10\t11\t50\n".encode()))
""",
            "bgzip": "import gzip, sys\nsys.stdout.buffer.write(gzip.compress(sys.stdin.buffer.read()))\n",
            "sleep": "",
        }
        for name, body in stubs.items():
            tool = root / name
            tool.write_text(f"#!{sys.executable}\n" + body)
            tool.chmod(0o700)

        uri = "gs://fixtures/donor_a.combined.bed.gz"
        python_worker = """
import sys
from pathlib import Path
import profile_stage
class Token:
    def get(self, previous):
        return "test-token"
profile_stage.time.sleep = lambda seconds: None
profile_stage.stage_track(sys.argv[1], sys.argv[2], Path(sys.argv[3]), "test-billing",
                          Token(), True, None, build_index=False)
"""
        for staging in ("joint", "standalone"):
            for requested, available, index_status, data, alternate in cases:
                fallback = root / "used_fallback"
                fallback.unlink(missing_ok=True)
                target = root / "output.bed.gz"
                target.unlink(missing_ok=True)
                env = os.environ | {
                    "PATH": f"{root}:{os.environ['PATH']}", "CHROMO": requested,
                    "GCS_REQUESTER_PAYS_PROJECT": "test-billing", "BILLING": "test-billing",
                    "ALLOW_FALLBACK": "true", "USE_TABIX": "1", "PROFILE_SAMPLES": "false",
                    "FETCH_TMP": str(root / "tmp_fetch"), "TOKEN_HELPER": str(root / "token_fixture.py"),
                    "FIXTURE_CONTIG": available, "FIXTURE_INDEX_STATUS": index_status,
                    "FIXTURE_FALLBACK": str(fallback),
                }
                command = (
                    ["bash", str(root / "fetch_one.sh"), "donor_a", uri, str(target)]
                    if staging == "joint" else
                    [sys.executable, "-B", "-c", python_worker, uri, requested, str(target)]
                )
                outcome = subprocess.run(command, env=env, cwd=root, capture_output=True, text=True)
                log = outcome.stdout + outcome.stderr
                if alternate is not None:
                    assert outcome.returncode != 0 and not target.exists(), (staging, requested, available, log)
                    assert "contig" in log and requested in log and alternate in log, log
                else:
                    assert outcome.returncode == 0, (staging, requested, available, log)
                    with gzip.open(target, "rt") as rows:
                        assert rows.read() == "#synthetic header\n" + data
                assert fallback.exists() == (index_status != "ok"), (staging, requested, available, log)


def load(root, total, fail=False):
    loader = r"""
import os
import signal
import sys
for sample in range(1, int(sys.argv[1]) + 1):
    for track in ("combined", "hap1", "hap2", "combined"):
        print(f'[2026-12-02T01:45:13Z INFO  methbat::cpg_parser] Loading "input_cpg/{sample:05d}/pileup.{track}.bed.gz"...', file=sys.stderr)
print("[2026-12-02T01:45:14Z WARN methbat::joint_segmentation] synthetic warning", file=sys.stderr)
print("[2026-12-02T01:45:14Z INFO methbat::joint_segmentation] entering segmentation", flush=True)
if sys.argv[2] == "yes":
    os.kill(os.getpid(), signal.SIGKILL)
"""
    return subprocess.run(
        [sys.executable, "-", str(total), sys.executable, "-c", loader, str(total), "yes" if fail else "no"],
        input=embedded("PYTHON"), cwd=root, capture_output=True, text=True,
    )


def prepare(root, total):
    with (root / "cohort.tsv").open("w") as manifest:
        manifest.write("identifier\tfilename\tlabels\n")
        for sample in range(1, total + 1):
            root_sample = root / "input_cpg" / f"{sample:05d}"
            root_sample.mkdir(parents=True)
            with gzip.open(root_sample / "pileup.combined.bed.gz", "wt") as bed:
                bed.write("chr2\t1\t2\t50\n")
            manifest.write(f"{sample}\tinput_cpg/{sample:05d}/pileup\t\n")
    (root / "result.meth_regions.bed").write_text("chr2\t1\t2\tMethylated\n")


def profile(root, *, fail=False):
    fake = root / "methbat"
    fake.write_text('''#!/usr/bin/env python3
from pathlib import Path
import os
import sys
print('[2026-12-02T01:45:13Z INFO  methbat::cpg_parser] Loading sample pileup', file=sys.stderr)
if sys.argv[sys.argv.index("--input-prefix") + 1] == "input_cpg/00001/pileup":
    print("[2026-12-02T01:45:14Z WARN methbat::profile] synthetic warning", file=sys.stderr)
    if os.environ.get("FAIL_PROFILE") == "yes":
        print("synthetic profile error", file=sys.stderr)
        sys.exit(71)
out = Path(sys.argv[sys.argv.index("--output-region-profile") + 1])
out.write_text("chrom\\tstart\\tend\\tsummary_label\\tmean_combined_methyl\\tmean_hap1_methyl\\tmean_hap2_methyl\\tmean_meth_delta\\tmedian_total_coverage\\tnum_phased_cpgs\\tnum_partial_cpgs\\tnum_unphased_cpgs\\tasm_fishers_pvalue\\nchr2\\t1\\t2\\tMethylated\\t0.5\\t0.2\\t0.8\\t0.6\\t12\\t1\\t0\\t0\\t0.01\\n")
''')
    fake.chmod(0o700)
    return subprocess.run(
        [sys.executable, "-", "cohort.tsv", "result", "chr2", "8", "8", "methbat"], cwd=root,
        env=os.environ | {"PATH": f"{root}:{os.environ['PATH']}", "FAIL_PROFILE": "yes" if fail else "no"},
        input=embedded("PYTHON_PROFILE"), capture_output=True, text=True,
    )


def test_loading_and_profiling():
    with TemporaryDirectory() as directory:
        root = Path(directory)
        prepare(root, 251)
        result = load(root, 251)
        assert result.returncode == 0, result.stderr
        assert re.findall(r"samples_started=(\d+)/(\d+)", result.stdout) == [("250", "251"), ("251", "251")], result.stdout
        assert "Loading " not in result.stdout + result.stderr
        assert "synthetic warning" in result.stdout + result.stderr
        assert "entering segmentation" in result.stdout
        result = load(root, 251, fail=True)
        assert result.returncode == 137 and "methbat_peak_rss_kib=" in result.stdout, result
        result = load(root, 250)
        assert re.findall(r"samples_started=(\d+)/(\d+)", result.stdout) == [("250", "250")], result.stdout
        result = profile(root)
        assert result.returncode == 0, result.stderr
        assert re.findall(r"samples_processed=(\d+)/(\d+)", result.stdout) == [("250", "251"), ("251", "251")], result.stdout
        assert "synthetic warning" in result.stderr and "Loading sample pileup" not in result.stderr
        with gzip.open(root / "result.sample_profiles.tsv.gz", "rt") as profiles:
            assert sum(1 for _ in profiles) == 252
        result = profile(root, fail=True)
        assert result.returncode != 0 and "synthetic profile error" in result.stderr
        assert "MethBat profile failed for sample 1: exit 71" in result.stderr
        assert "samples_processed=251/251" not in result.stdout


if __name__ == "__main__":
    test_staging()
    test_staging_contig_aliases()
    test_loading_and_profiling()
    print("MethBat progress and diagnostic logging checks passed.")

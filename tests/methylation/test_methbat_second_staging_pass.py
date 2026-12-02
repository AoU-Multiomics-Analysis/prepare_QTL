#!/usr/bin/env python3
"""Exercise retries of missing MethBat BEDs with synthetic GCS tools."""

from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import os
import re
import subprocess


descriptor = Path(__file__).resolve().parents[2] / "workflows/methylation/MethBat_jointseg_bychromosome.wdl"
source = descriptor.read_text()
worker = re.search(r"<<'FETCH'\n(.*?)\nFETCH\n", source, re.S)[1]
begin = source.index("        n_files=$(wc -l < fetch_jobs.tsv")
end = source.index("        n_stream=$(wc -l < tmp_fetch/methods.txt", begin)
stage = source[begin:end].replace("~{download_parallelism}", "4")
missing = "gs://synthetic-bucket/A.hap1.bed.gz"


def run(mode, *, fallback=False):
    with TemporaryDirectory() as directory:
        root = Path(directory)
        (root / "tmp_fetch").mkdir()
        tools = root / "bin"
        tools.mkdir()

        def stub(name, script):
            executable = tools / name
            executable.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + script + "\n")
            executable.chmod(0o700)

        stub("python3", "printf 'synthetic-token\\n'")
        stub("sleep", "true")
        stub("tabix", """
if [[ "$1" == -p ]]; then
    printf 'index\\n' > "$3.tbi"
    exit 0
fi
test "$1" = -h && test "$3" = chr9
printf '%s\\t%s\\n' "${FETCH_PASS:-1}" "$2" >> "$ATTEMPTS"
if [[ "$2" == "$MISSING" && "$MODE" != no-error ]]; then
    if [[ "${FETCH_PASS:-1}" == 1 || "$MODE" == persistent ]]; then
        echo "synthetic range failure" >&2
        exit 1
    fi
fi
printf 'chr9\\t1\\t2\\t50\\n'
""")
        stub("bgzip", 'test "$1" = -l && test "$3" = -c\ngzip -c')
        stub("gsutil", """
test "$1" = -u && test "$2" = synthetic-billing
test "$3" = cat && test "$4" = "$MISSING"
printf '%s\\n' "${FETCH_PASS:-1}" >> "$ATTEMPTS.fallback"
printf 'chr9\\t1\\t2\\t40\\nchr10\\t1\\t2\\t60\\n' | gzip -c
""")

        (root / "fetch_one.sh").write_text(worker)
        jobs = [
            (sample, f"gs://synthetic-bucket/{sample}.{track}.bed.gz", f"input_cpg/{sample}/pileup.{track}.bed.gz")
            for sample in ("A", "B", "C") for track in ("combined", "hap1", "hap2")
        ]
        (root / "fetch_jobs.tsv").write_text("".join("\t".join(job) + "\n" for job in jobs))
        attempts = root / "attempts.log"
        env = os.environ | {
            "PATH": f"{tools}:{os.environ['PATH']}",
            "USE_TABIX": "1",
            "PROFILE_SAMPLES": "true",
            "ALLOW_FALLBACK": str(fallback).lower(),
            "BILLING": "synthetic-billing",
            "CHROMO": "chr9",
            "TOKEN_HELPER": str(root / "token-fixture.py"),
            "FETCH_TMP": str(root / "tmp_fetch"),
            "ATTEMPTS": str(attempts),
            "MODE": mode,
            "MISSING": missing,
        }
        command = 'set -euo pipefail\nchromo=chr9\nlog() { printf "%s\\n" "$*"; }\n' + stage
        result = subprocess.run(["bash", "-c", command], cwd=root, env=env, capture_output=True, text=True)
        records = [tuple(line.split("\t")) for line in attempts.read_text().splitlines()]
        fallback_log = Path(str(attempts) + ".fallback")
        streams = fallback_log.read_text().splitlines() if fallback_log.exists() else []
        missing_output = root / "input_cpg/A/pileup.hap1.bed.gz"
        data = gzip.decompress(missing_output.read_bytes()).decode() if missing_output.exists() else None
        ready = all((root/job[2]).is_file() and Path(str(root/job[2])+".tbi").is_file() for job in jobs)
        return result, records, streams, data, ready


def main():
    result, records, streams, data, ready = run("recover")
    assert result.returncode == 0, result.stdout + result.stderr
    assert ready and data == "chr9\t1\t2\t50\n" and not streams
    assert ("2", missing) == records[-1] and sum(n == "1" for n, _ in records) == 11, records
    assert Counter(uri for staging_pass, uri in records if staging_pass == "1")[missing] == 3
    assert "staged samples=3/3 beds=9/9" in result.stdout
    assert "retrying 1 unfinished BED" in result.stdout

    result, records, streams, data, ready = run("no-error")
    assert result.returncode == 0 and ready and len(records)==9 and all(staging_pass == "1" for staging_pass, _ in records)
    assert "retrying" not in result.stdout

    result, records, streams, data, ready = run("persistent")
    assert result.returncode != 0 and not ready and data is None and not streams
    assert sum(n == "2" for n, _ in records) == 3
    assert "ERROR one or more fetches failed" in result.stdout

    result, records, streams, data, ready = run("persistent", fallback=True)
    assert result.returncode == 0 and ready and data == "chr9\t1\t2\t40\n" and streams == ["2"]
    assert sum(n == "2" for n, _ in records) == 3
    print("Second pass retries only missing BEDs, keeps progress totals, and uses streaming after indexed retries.")


if __name__ == "__main__":
    main()

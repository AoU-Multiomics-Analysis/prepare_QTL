#!/usr/bin/env python3
"""Exercise MethBat token expiry and indexed retries with synthetic GCS tools."""

from concurrent.futures import ThreadPoolExecutor
import gzip
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import time
import unittest


DESCRIPTOR = Path(__file__).resolve().parents[2] / "workflows/methylation/MethBat_jointseg_bychromosome.wdl"


class TokenTest(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.token_cache = self.root / "token-cache"
        self.response = self.root / "metadata.json"
        self.calls = self.root / "metadata_calls"
        self.bin = self.root / "bin"
        self.bin.mkdir()
        self.env = os.environ | {
            "PATH": f"{self.bin}:{os.environ['PATH']}",
            "TOKEN_FILE": str(self.token_cache),
            "TOKEN_HELPER": str(self.root / "gcs_token.py"),
            "FETCH_TMP": str(self.root),
            "METADATA_RESPONSE": str(self.response),
            "METADATA_CALLS": str(self.calls),
            "CHROMO": "chr2",
            "USE_TABIX": "1",
            "PROFILE_SAMPLES": "false",
            "ALLOW_FALLBACK": "false",
            "GCS_REQUESTER_PAYS_PROJECT": "synthetic-billing-project",
        }
        self.env.pop("GCS_OAUTH_TOKEN", None)
        self.tool("curl", 'printf "request\\n" >> "$METADATA_CALLS"\ncat "$METADATA_RESPONSE"')
        self.tool("gcloud", 'printf "synthetic-gcloud-token\\n"')
        self.set_metadata("synthetic-metadata-token")
        source = DESCRIPTOR.read_text()
        for name, delimiter in (("gcs_token.py", "TOKEN"), ("fetch_one.sh", "FETCH")):
            match = re.search(rf"cat > {re.escape(name)} <<'{delimiter}'\n(.*?)\n{delimiter}\n", source, re.S)
            self.assertIsNotNone(match, name)
            (self.root / name).write_text(match[1] + "\n")

    def tool(self, name, content):
        destination = self.bin / name
        destination.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + content + "\n")
        destination.chmod(0o700)

    def set_metadata(self, token, lifespan=3600):
        self.response.write_text(json.dumps({"access_token": token, "expires_in": lifespan}))

    def token(self, attempt="1"):
        result = subprocess.run(
            [sys.executable, self.env["TOKEN_HELPER"], attempt],
            env=self.env, text=True, capture_output=True, check=True,
        )
        self.assertEqual(result.stderr, "")
        return result.stdout.strip()

    def test_workers_share_a_refresh_before_token_expires(self):
        self.set_metadata("synthetic-short-token", lifespan=300)
        self.assertEqual(self.token(), "synthetic-short-token")
        # Simulate elapsed token lifetime while preserving a newly written cache file.
        cached = json.loads(self.token_cache.read_text())
        self.assertGreater(cached["refresh_at"], cached["checked_at"])
        self.assertLessEqual(cached["refresh_at"] - cached["checked_at"], 60)
        self.assertEqual(self.token_cache.stat().st_mode & 0o777, 0o600)
        cached["refresh_at"] = time.time() - 1
        self.token_cache.write_text(json.dumps(cached))
        self.set_metadata("synthetic-new-token")
        with ThreadPoolExecutor(max_workers=8) as workers:
            tokens = list(workers.map(lambda _: self.token(), range(8)))
        self.assertEqual(tokens, ["synthetic-new-token"] * 8)
        self.assertEqual(self.calls.read_text().splitlines(), ["request", "request"])

    def test_tabix_retry_reopens_with_refreshed_token(self):
        self.set_metadata("synthetic-old-token")
        self.tool("tabix", """
test "$1" = -h
test "$2" = gs://synthetic-bucket/sample.bed.gz
test "$3" = chr2
test "$GCS_REQUESTER_PAYS_PROJECT" = synthetic-billing-project
case "$GCS_OAUTH_TOKEN" in
    synthetic-old-token)
        echo "synthetic Tabix warning" >&2
        printf '%s' '{"access_token":"synthetic-retry-token","expires_in":3600}' > "$METADATA_RESPONSE"
        exit 1 ;;
    synthetic-retry-token)
        printf 'chr2\\t1\\t2\\t50\\n' ;;
    *) exit 2 ;;
esac
""")
        output = self.root / "output" / "slice.bed.gz"
        result = subprocess.run(
            ["bash", str(self.root / "fetch_one.sh"), "sample",
             "gs://synthetic-bucket/sample.bed.gz", str(output)],
            env=self.env, cwd=self.root, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stderr, "synthetic Tabix warning\n")
        self.assertEqual(self.calls.read_text().splitlines(), ["request", "request"])
        with gzip.open(output, "rt") as handle:
            self.assertEqual(handle.read(), "chr2\t1\t2\t50\n")

    def test_gcloud_token_is_available_without_vm_metadata(self):
        self.tool("curl", "exit 7")
        self.assertEqual(self.token(), "synthetic-gcloud-token")
        self.assertEqual(self.token(), "synthetic-gcloud-token")


if __name__ == "__main__":
    unittest.main()

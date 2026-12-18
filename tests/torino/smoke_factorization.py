"""Run Step 3 tasks and the real Torino R solver on synthetic data only."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import subprocess
import tarfile
from unittest.mock import patch

import numpy as np

from torino_test_support import run_task
from test_filtered_aggregation import FilteredAggregationTests, TABLE, SAMPLES, track

ROOT = Path(__file__).resolve().parents[2]


def smoke(image):
    case = FilteredAggregationTests()
    case.setUp()
    try:
        # Two output batches. Fit the first and check that it needs no other matrix.
        case.paths[TABLE].write_text("chr1\t0\t128\tG.2\tG\t+\nchr1\t128\t256\tH.1\tH\t+\n")
        case.digest = hashlib.sha256(case.paths[TABLE].read_bytes()).hexdigest()
        case.rules = {
            gid: dict(status="candidate", reference_bases=126,
                      overlap_bases=0, mask=[[start + 63, start + 65]])
            for gid, start in [("G.2", 0), ("H.1", 128)]
        }
        case.plan()
        rng = np.random.default_rng(110)
        a = np.repeat([17, 2, 6], 42)
        for i, uri in enumerate(case.bigwigs):
            w = i / 30
            x = rng.poisson(w * a + (1 - w) * a[::-1]).tolist()
            if i == 4:
                x = [0] * 126
            track(case.paths[uri], {"chr1": (x[:63] + [500, 500] + x[63:]) * 2})
        step3 = case.merge(12, case.bigwigs, genes_per_archive=1)
        work = case.base / "fit"
        work.mkdir()
        call = case.doc.workflow.get_node("call-FactorizeGenes")
        batch = "chr1.batch-000001."
        files = {"matrix_archive": step3 / (batch + "filtered_matrices.tar"),
                 "gene_index": step3 / (batch + "filtered.genes.tsv"),
                 "filter_stats": step3 / (batch + "batch_stats.tsv"),
                 "sample_order": case.paths[SAMPLES]}
        inputs = {name: "gs://fixture/step3/" + path.name for name, path in files.items()}
        paths = {inputs[name]: path for name, path in files.items()}
        inputs.update(min_counts=100, k=2, seed=1, gene_ids=None,
                      output_prefix=batch, docker_image=image or "local:test")
        with patch.dict(os.environ, TORINO_DOCKER_TEST="1" if image else "0",
                        TORINO_HOME=str(ROOT / "tools/torino")):
            run = run_task(call.callee, inputs, paths, work, mount=case.base)
        print(run.stdout, run.stderr, flush=True)
        assert run.returncode == 0
        timing, = [line for line in run.stderr.splitlines() if "solver_seconds=" in line]
        fields = dict(item.split("=", 1) for item in timing.split())
        assert fields["gene_id"] == "G.2" and fields["n_eligible"] == "30"
        assert fields["bin_width"] == "1" and fields["n_bins"] == "126"
        assert 0 <= float(fields["solver_seconds"]) <= float(fields["gene_seconds"])
        out = work / "checked"
        out.mkdir()
        with tarfile.open(work / (batch + "fits.tar")) as archive:
            members = [m for m in archive if m.isfile()]
            assert sorted(Path(m.name).name for m in members) == ["G.2.rds", "G.2.usage.tsv"]
            for member in members:
                (out / Path(member.name).name).write_bytes(archive.extractfile(member).read())
        with (out / "G.2.usage.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        assert [row["Sample_ID"] for row in rows] == case.samples
        assert rows[4]["factor_1"] == rows[4]["factor_2"] == "NA"
        fitted = np.array([[float(row[k]) for k in ("factor_1", "factor_2")]
                           for i, row in enumerate(rows) if i != 4])
        assert fitted.shape == (30, 2) and np.isfinite(fitted).all() and (fitted >= 0).all()
        np.testing.assert_allclose(fitted.sum(axis=1), 1)
        prefix = [] if not image else [
            "docker", "run", "--rm", "--network=none", "--user", f"{os.getuid()}:{os.getgid()}",
            "-v", f"{out}:/check:ro", "-w", "/check", image,
        ]
        subprocess.run(prefix + ["Rscript", "--vanilla", "-e", """
          obj <- readRDS('G.2.rds')
          expected <- paste0('chr1:', c(0:62, 65:127))
          fit <- obj$torino_K2
          stopifnot(identical(obj$gene, 'G.2'), identical(obj$coords_all, expected),
                    identical(dim(fit$EF_smooth), c(128L, 2L)),
                    identical(fit$coords, c('boundary_left', expected, 'boundary_right')),
                    identical(fit$samples, obj$sample_order[-5]), obj$min_counts == 100L,
                    obj$seed == 1L, obj$k == 2L)
        """], check=True, cwd=out)
        print("Passed. Three sample batches, two matrix archives, one fit job, 31 samples, 30 eligible, 126 retained positions, K=2.")
    finally:
        case.doCleanups()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--image", help="Run the Step 4 task in this image on the Actions runner.")
    smoke(parser.parse_args().image)

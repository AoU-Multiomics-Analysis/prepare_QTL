"""Check WDL File localization and run both rendered tasks on synthetic data."""
import csv
import gzip
import os
from pathlib import Path
import random
import subprocess
import tempfile
import unittest

import WDL


SOURCE = Path(__file__).resolve().parents[2] / "workflows/genotype/beagle55.wdl"
VCF = "gs://input/study.vcf.bgz"
MAP = "gs://input/genetic.map"
PHASED = "gs://submission/call-PhaseWithBeagle/chr22.beagle.vcf.gz"
PHASE = dict(vcf=VCF, genetic_map=MAP, chromosome=22, threads=1, memory_gb=4,
             disk_gb=20, seed=41722)
AUDIT = dict(vcf=VCF, phased_vcf=PHASED, chromosome=22, disk_gb=20)
CONTAINER = os.getenv("BEAGLE_CONTAINER_TEST") == "1"
LOCAL = os.getenv("BEAGLE_LOCAL_TEST") == "1"


def fixture(vcf, genetic_map):
    rng = random.Random(41722)
    genetic_map.write_text("22 . 0 1000000\n22 . 1 2000000\n")
    with gzip.open(vcf, "wt") as stream:
        print("##fileformat=VCFv4.2", file=stream)
        print("##contig=<ID=22,length=50818468>", file=stream)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=stream)
        print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
              *(f"s{i}" for i in range(36)), sep="\t", file=stream)
        for i in range(500):
            calls = ["0/0", "0/1", "1/1"] + rng.choices(["0/0", "0/1", "1/1"], k=33)
            if i % 5 == 0:
                calls[rng.randrange(3, 36)] = "./."
            print(22, 1001000 + 1000*i, f"rs{i}", "A", "G", ".", "PASS", ".", "GT",
                  *calls, sep="\t", file=stream)


def render(task, values, paths):
    env = WDL.values_from_json(values, task.available_inputs)
    lib = WDL.StdLib.Base("1.0")
    for decl in task.postinputs:
        env = env.bind(decl.name, decl.expr.eval(env, lib))
    env = WDL.Value.rewrite_env_paths(env, lambda f: str(paths.get(f.value, f.value)))
    return task.command.eval(env, lib).value


def execute(task, values, paths, root, work):
    command = render(task, values, paths)
    args = ["bash", "-c", command]
    if CONTAINER:
        if os.getenv("GITHUB_ACTIONS") != "true":
            raise RuntimeError("Only GitHub Actions may run the container tests")
        image = task.runtime["docker"].literal.value
        args = ["docker", "run", "--rm", "--entrypoint", "/bin/bash",
                "-v", f"{root}:{root}", "-w", str(work), image, "-c", command]
    return subprocess.run(args, cwd=work, capture_output=True, text=True, timeout=240)


class TestBeagle55(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = WDL.load(str(SOURCE))
        cls.tasks = {t.name: t for t in cls.doc.tasks}

    def test_workflow_scope_and_types(self):
        self.assertEqual(self.doc.wdl_version, "1.0")
        self.assertEqual(self.doc.workflow.name, "Beagle55")

        def visit(node):
            if isinstance(node, WDL.Expr.Apply):
                self.assertFalse(node.function_name.startswith("write_"), node.pos)
            for child in node.children:
                visit(child)

        visit(self.doc.workflow)
        for task, values in [("PhaseWithBeagle", PHASE), ("AuditBeagle", AUDIT)]:
            inputs = {decl.name: decl.type for decl in self.tasks[task].inputs}
            paths = {}
            for name, value in values.items():
                if isinstance(value, str):
                    self.assertIsInstance(inputs[name], WDL.Type.File)
                    paths[value] = "/localized/" + Path(value).name
            command = render(self.tasks[task], values, paths)
            self.assertNotIn("gs://", command)
            for path in paths.values():
                self.assertIn(path, command)

    @unittest.skipUnless(CONTAINER or LOCAL, "Set BEAGLE_LOCAL_TEST=1 or run in CI")
    def test_localization_and_phasing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            inputs = root / "data ' $(touch INJECTED) `touch INJECTED2`"
            inputs.mkdir()
            paths = {VCF: inputs / "study.vcf.bgz", MAP: inputs / "genetic.map"}
            fixture(paths[VCF], paths[MAP])
            for name, values in [("PhaseWithBeagle", PHASE), ("AuditBeagle", AUDIT)]:
                task = self.tasks[name]
                for uri in [v for v in values.values() if isinstance(v, str)]:
                    for invalid in [uri, root / "absent"]:
                        with self.subTest(task=name, file=uri, invalid=invalid):
                            with tempfile.TemporaryDirectory(dir=root) as work:
                                r = execute(task, values, {**paths, uri: invalid}, root, work)
                                self.assertNotEqual(r.returncode, 0)
                                self.assertIn("localization error", r.stdout + r.stderr)
                work = inputs / name
                work.mkdir()
                r = execute(task, values, paths, root, work)
                self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
                if name == "PhaseWithBeagle":
                    paths[PHASED] = work / "chr22.beagle.vcf.gz"
                    files = ["vcf.gz", "log"]
                else:
                    files = ["vcf.gz.tbi", "qc.tsv", "overlaps.tsv"]
                for suffix in files:
                    self.assertGreater((work / ("chr22.beagle." + suffix)).stat().st_size, 0)
            self.assertFalse(list(root.rglob("INJECTED*")))
            with (work / "chr22.beagle.qc.tsv").open() as stream:
                qc = next(csv.DictReader(stream, delimiter="\t"))
                self.assertEqual((qc["samples"], qc["variants"], qc["filled_gt"]), ("36", "500", "100"))
                self.assertEqual(qc["flagged_rare_site_pct"], "NA")
            with gzip.open(paths[VCF], "rt") as before, gzip.open(paths[PHASED], "rt") as after:
                def records(stream):
                    return [s.split() for s in stream if not s.startswith("#")]

                rows = records(after)
                self.assertEqual(len(rows), 500)
                missing = 0
                for source, result in zip(records(before), rows, strict=True):
                    self.assertEqual(source[:5], result[:5])
                    for original, phased in zip(source[9:], result[9:], strict=True):
                        self.assertRegex(phased, r"^[01]\|[01]$")
                        if original == "./.":
                            missing += 1
                        else:
                            self.assertEqual(sorted(original.split("/")), sorted(phased.split("|")))
                self.assertEqual(missing, 100)

    @unittest.skipUnless(CONTAINER or LOCAL, "Set BEAGLE_LOCAL_TEST=1 or run in CI")
    def test_audit_overlaps_and_corrupt_calls(self):
        # Sample A has an observed deletion and an imputed SNP on the same copy.
        # B has them on opposite copies. C has an imputed deletion and two observed
        # SNPs on the same copy, which should count as just one flagged genotype.
        # Add homozygotes to put the example calls below 1% cohort MAF.
        header = ("##fileformat=VCFv4.2\n"
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC"
                  + "".join(f"\textra{i}" for i in range(150)) + "\n")
        rows = [
            (10, "ACG", "A",   "0/1 1/0 ./.","1|0 0|1 1|0"),
            (10, "A",   "C",   "./. ./. 0/1","1|0 0|1 1|0"),  # retained anchor
            (11, "C",   "T",   "./. ./. 0/1","1|0 1|0 1|0"),
            (12, "G",   "T",   "0/0 0/0 0/1","0|0 0|0 1|0"),
            (13, "C",   "A,G", "1/2 0/2 1/1","2|1 2|0 1|1"),
            (14, "G",   "C",   "0/1 1/1 ./.","1|0 1|1 0|1"),  # REF is minor
        ]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            paths = {VCF: root / "before.vcf", PHASED: root / "after.vcf.gz"}
            with paths[VCF].open("w") as before, (root/"after.vcf").open("w") as after:
                before.write(header)
                after.write(header)
                for pos, ref, alt, raw, phased in rows:
                    site = [22, pos, ".", ref, alt, ".", "PASS", "."]
                    hom = "1/1" if pos == 14 else "0/0"
                    source = raw.split() + [hom] * 150
                    result = phased.split() + [hom.replace("/", "|")] * 150
                    print(*site, "GT:DP", *(x+":20" for x in source), sep="\t", file=before)
                    print(*site, "GT", *result, sep="\t", file=after)
            subprocess.run(["python3", "-c", "import pysam; pysam.tabix_compress('after.vcf', 'after.vcf.gz')"],
                           cwd=root, check=True)
            work = root / "audit"
            work.mkdir()
            r = execute(self.tasks["AuditBeagle"], AUDIT, paths, root, work)
            self.assertEqual(r.returncode, 0, r.stdout+r.stderr)
            with (work/"chr22.beagle.qc.tsv").open() as stream:
                qc = next(csv.DictReader(stream, delimiter="\t"))
                self.assertEqual((qc["rare_carrier_sites"], qc["flagged_rare_sites"]), ("4", "2"))
                self.assertEqual((qc["rare_carrier_calls"], qc["flagged_rare_calls"]), ("6", "2"))
                self.assertEqual(float(qc["flagged_rare_site_pct"]), 50.0)
            with (work/"chr22.beagle.overlaps.tsv").open() as stream:
                self.assertCountEqual([(r["pos"], r["ref"], r["flagged_carriers"])
                                       for r in csv.DictReader(stream, delimiter="\t")],
                                      [("10", "ACG", "1"), ("11", "C", "1")])
            original = (root/"after.vcf").read_text()
            for bad, reason in [("0|0", "Observed genotype changed"), ("0/1", "phased output"),
                                (".|.", "missing output genotype")]:
                with self.subTest(bad=bad):
                    with gzip.open(paths[PHASED], "wt") as stream:
                        stream.write(original.replace("1|0", bad, 1))
                    r = execute(self.tasks["AuditBeagle"], AUDIT, paths, root, work)
                    self.assertNotEqual(r.returncode, 0)
                    self.assertIn(reason, r.stderr)


if __name__ == "__main__":
    unittest.main()

"""Exercise the WDL commands on synthetic autosomal PLINK data."""

import csv
import gzip
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile
import unittest

import WDL


ROOT = Path(__file__).resolve().parents[2]
WDL_FILE = ROOT / "workflows/genotype/beagle55_plink.wdl"
EXAMPLE = ROOT / "examples/genotype/Beagle55Plink.inputs.json"
SMOKE = os.getenv("BEAGLE_SMOKE_TEST", "")
TRIPLETS = (("pgen", "pvar", "psam"), ("bed", "bim", "fam"))
FILES = {ext: f"gs://fixture/{ext}/study.{ext}" for group in TRIPLETS for ext in group}
FILES.update(genetic_map="gs://fixture/22.map", reference_panel="gs://fixture/panel.vcf.gz",
             vcf="gs://outputs/export/chr22.study.vcf.gz", samples="gs://outputs/export/chr22.study.psam",
             phased_vcf="gs://outputs/beagle/chr22.beagle.vcf.gz")
TASKS = {
    "ExportPlink": dict(chromosome=22, disk_gb=10),
    "PhaseAndImpute": dict(chromosome=22, disk_gb=10, seed=41722, threads=1,
                           memory_gb=2, window_markers=4000000),
    "AuditGenotypes": dict(chromosome=22, disk_gb=10),
    "ImportPlink": dict(chromosome=22, disk_gb=10),
}


def inputs(task, bed=False, panel=False, use_map=True):
    values = TASKS[task.name].copy()
    for decl in task.inputs:
        if decl.name in TRIPLETS[int(not bed)]:
            continue
        if decl.name == "reference_panel" and not panel:
            continue
        if decl.name == "genetic_map" and not use_map:
            continue
        if decl.name in FILES:
            values[decl.name] = FILES[decl.name]
    if task.name == "AuditGenotypes":
        values["has_panel"] = panel
    return values


def localize(task, values, paths):
    optional = {d.name: None for d in task.inputs if d.type.optional}
    env = WDL.values_from_json({**optional, **values}, task.available_inputs)
    return WDL.Value.rewrite_env_paths(env, lambda f: str(paths.get(f.value, f.value)))


def render(task, values, paths):
    return task.command.eval(localize(task, values, paths), WDL.StdLib.Base("1.0")).value


def run(task, root, cwd, command):
    if SMOKE == "docker":
        image = task.runtime["docker"].literal.value
        args = ["docker", "run", "--rm", "--user", f"{os.getuid()}:{os.getgid()}", "--entrypoint", "/bin/bash",
                "-v", f"{root}:{root}", "-w", str(cwd), image, "-c", command]
    else:
        args = ["bash", "-c", command]
    return subprocess.run(args, cwd=cwd, capture_output=True, text=True, timeout=300)


def make_data(root, contig, mixed_pr):
    rng = random.Random(41722)
    (root / "22.map").write_text(f"{contig} . 0 1000000\n{contig} . 1 2000000\n")
    for panel in (False, True):
        stream = gzip.open(root / "panel.vcf.gz", "wt") if panel else (root / "raw.vcf").open("w")
        with stream:
            prefix = "ref" if panel else "sample"
            print("##fileformat=VCFv4.2", file=stream)
            print("##contig=<ID=21>", file=stream)
            print(f"##contig=<ID={contig}>", file=stream)
            if mixed_pr and not panel:
                print('##INFO=<ID=PR,Number=0,Type=Flag,Description="Provisional reference allele">', file=stream)
            print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=stream)
            print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                  *(f"{prefix}_{i}" for i in range(36)), sep="\t", file=stream)
            if not panel:
                print(21, 12345, "off_chrom", "A", "G", ".", "PASS", ".", "GT",
                      *(["0/1"] * 36), sep="\t", file=stream)
            for i in range(1000):
                if not panel and i % 2:
                    continue
                if panel:
                    calls = rng.choices(["0|0", "0|1", "1|0", "1|1"], k=36)
                else:
                    calls = ["0/0", "0/1", "1/1"] + rng.choices(["0/0", "0/1", "1/1"], k=33)
                    if i % 10 == 0:
                        calls[rng.randrange(3, 36)] = "./."
                info = "PR" if mixed_pr and not panel and i % 4 == 0 else "."
                print(contig, 1000000 + i * 1000, f"rs{i}", "A", "G", ".", "PASS", info, "GT",
                      *calls, sep="\t", file=stream)


class Beagle55Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = WDL.load(str(WDL_FILE))
        cls.tasks = {t.name: t for t in cls.doc.tasks}

    def test_terra_scope_and_contract(self):
        def visit(node):
            if isinstance(node, WDL.Expr.Apply):
                self.assertFalse(node.function_name.startswith("write_"), node.pos)
            self.assertNotIsInstance(node, WDL.Tree.Scatter)
            for child in node.children:
                visit(child)

        self.assertEqual(self.doc.effective_wdl_version, "1.0")
        workflow = self.doc.workflow
        visit(workflow)
        self.assertEqual(set(self.tasks), set(TASKS))
        self.assertEqual(workflow.name, "Beagle55Plink")
        example = json.loads(EXAMPLE.read_text())
        WDL.values_from_json(example, workflow.available_inputs, workflow.required_inputs, namespace=workflow.name)
        with (EXAMPLE.parent / "Beagle55Plink.terra.tsv").open() as table:
            rows = list(csv.DictReader(table, delimiter="\t"))
        self.assertEqual([int(row["chromosome"]) for row in rows], list(range(1, 23)))
        for row in rows:
            label = "chr" + row["chromosome"]
            self.assertEqual(row["entity:beagle_chromosome_id"], label)
            for column in ("pgen", "pvar", "psam", "genetic_map"):
                self.assertEqual(row[column], example[workflow.name + "." + column].replace("chr22", label))
        self.assertEqual({d.name for d in workflow.outputs if isinstance(d.type, WDL.Type.File)},
                         {"phased_pgen", "phased_pvar", "phased_psam", "phased_vcf", "phased_index",
                          "export_log", "beagle_log", "import_log", "qc"})
        for node in [workflow, *self.tasks.values()]:
            for decl in node.inputs:
                if decl.name in FILES:
                    self.assertIsInstance(decl.type, WDL.Type.File)
        for task in self.tasks.values():
            self.assertFalse(task.postinputs)
            self.assertRegex(task.runtime["docker"].literal.value, r"@sha256:[0-9a-f]{64}$")

    def test_cloud_paths_and_missing_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            paths = {uri: root / ("with ' quotes $(touch BAD) `touch BAD` " + name) for name, uri in FILES.items()}
            for path in paths.values():
                path.write_text("22 . 0 1\n22 . 1 2\n")
            (root / "empty").touch()
            for task in self.tasks.values():
                for use_bed in (True, False):
                    values = inputs(task, bed=use_bed, panel=True)
                    command = render(task, values, paths)
                    self.assertNotIn("gs://", command)
                    for name in values.keys() & FILES.keys():
                        uri = FILES[name]
                        for bad in (uri, root / "absent", root / "empty"):
                            with self.subTest(task=task.name, name=name, bad=bad):
                                cmd = render(task, values, {**paths, uri: bad})
                                result = subprocess.run(["bash", "-c", cmd], cwd=root, capture_output=True, text=True)
                                self.assertNotEqual(result.returncode, 0)
                                self.assertIn("localization error", result.stderr)
            self.assertFalse((root / "BAD").exists())

    def test_reject_invalid_inputs(self):
        task = self.tasks["ExportPlink"]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            data = root / "file"
            data.write_text("22 . 0 1\n21 . 1 2\n")
            paths = {uri: data for uri in FILES.values()}
            for extras, error in [({"chromosome": 23}, "autosome"), ({"pgen": None}, "complete"),
                                  ({"bed": FILES["bed"]}, "complete"), ({}, "PLINK map")]:
                cmd = render(task, {**inputs(task), **extras}, paths)
                result = subprocess.run(["bash", "-c", cmd], cwd=root, capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(error, result.stderr)

    def check_vcf_selection(self, decl, env, work, paths, expect_restored):
        """Test the workflow expression with cloud URIs before the PLINK import."""
        self.assertEqual(decl.expr.function_name, "glob")
        pattern = decl.expr.arguments[0].eval(env, WDL.StdLib.Base("1.0")).value
        files = list(work.glob(pattern))
        self.assertEqual(len(files), int(expect_restored))
        uris = ["gs://outputs/audit/" + f.name for f in files]
        wenv = WDL.Env.Bindings().bind("PhaseAndImpute.phased_vcf", WDL.Value.File(FILES["phased_vcf"]))
        wenv = wenv.bind("AuditGenotypes.restored_vcf", WDL.Value.from_json(decl.type, uris))
        selection = next(d for d in self.doc.workflow.body if d.name == "checked_vcf")
        chosen = selection.expr.eval(wenv, WDL.StdLib.Base("1.0"))
        self.assertIsInstance(chosen, WDL.Value.File)
        self.assertEqual(chosen.value, uris[0] if expect_restored else FILES["phased_vcf"])
        if files:
            paths[FILES["phased_vcf"]] = files[0]

    @unittest.skipUnless(SMOKE in ("native", "docker"), "Set BEAGLE_SMOKE_TEST=native or run in CI")
    def test_plink_round_trip(self):
        for bed, panel, use_map, contig in [(False, False, True, "22"), (True, True, True, "chr22"),
                                            (True, False, False, "22"), (False, True, True, "22")]:
            with self.subTest(bed=bed, panel=panel, use_map=use_map), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp).resolve()
                source = root / "local ' $(touch BAD) `touch BAD`"
                source.mkdir()
                mixed_pr = panel and not bed
                make_data(source, contig, mixed_pr)
                export = self.tasks["ExportPlink"]
                mode = "--make-bed" if bed else "--make-pgen"
                result = run(export, root, source, f"plink2 --vcf raw.vcf --double-id {mode} --out study")
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                metadata = [(f"family_{i//2}", f"sample_{i}", str(i%2 + 1), str(i%3 + 10)) for i in range(36)]
                sample_file = source / ("study.fam" if bed else "study.psam")
                with sample_file.open("w") as stream:
                    if not bed:
                        print("#FID\tIID\tPAT\tMAT\tSEX\tPHENO1", file=stream)
                    for fid, iid, sex, trait in metadata:
                        print(fid, iid, 0, 0, sex, trait, sep="\t", file=stream)
                paths = {uri: source / Path(uri).name for uri in FILES.values()}
                for name in TASKS:
                    task = self.tasks[name]
                    work = source / name
                    work.mkdir()
                    values = inputs(task, bed, panel, use_map)
                    cmd = render(task, values, paths)
                    result = run(task, root, work, cmd)
                    self.assertEqual(result.returncode, 0, name + result.stdout + result.stderr)
                    env = localize(task, values, paths)
                    for decl in task.outputs:
                        if decl.name == "restored_vcf":
                            self.check_vcf_selection(decl, env, work, paths, bed or mixed_pr)
                            continue
                        file = work / decl.expr.eval(env, WDL.StdLib.Base("1.0")).value
                        self.assertGreater(file.stat().st_size, 0)
                        if decl.name in FILES:
                            paths[FILES[decl.name]] = file
                self.assertFalse(list(root.rglob("BAD")))
                with (source / "AuditGenotypes" / "chr22.beagle.qc.tsv").open() as report:
                    counts = next(csv.DictReader(report, delimiter="\t"))
                self.assertEqual(counts, dict(chromosome=contig, samples="36", study_markers="500",
                                              filled_gt="100", observed_gt="17900",
                                              added_markers="500" if panel else "0",
                                              output_markers="1000" if panel else "500"))
                plink = source / "ImportPlink"
                self.assertEqual((plink / "chr22.beagle.plink.psam").read_bytes(), paths[FILES["samples"]].read_bytes())
                with (plink / "chr22.beagle.plink.psam").open() as stream:
                    samples = csv.DictReader(stream, delimiter="\t")
                    self.assertEqual([(s["#FID"], s["IID"], s["SEX"], s["PHENO1"]) for s in samples], metadata)
                result = run(export, root, plink,
                             "plink2 --pfile chr22.beagle.plink --export vcf id-paste=iid --out check")
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                with gzip.open(paths[FILES["phased_vcf"]], "rt") as original, (plink / "check.vcf").open() as check:
                    def records(stream):
                        return [line.split() for line in stream if not line.startswith("##")]

                    expected, actual = records(original), records(check)
                    self.assertEqual(expected[0][9:], actual[0][9:])
                    for before, after in zip(expected[1:], actual[1:], strict=True):
                        self.assertEqual(before[1:5], after[1:5])
                        for record in (before, after):
                            marker = int(record[2][2:])
                            provisional = (bed and marker % 2 == 0) or (mixed_pr and marker % 4 == 0)
                            self.assertEqual("PR" in record[7].split(";"), provisional)
                        self.assertEqual([g.split(":")[0] for g in before[9:]],
                                         [g.replace("0/0", "0|0").replace("1/1", "1|1") for g in after[9:]])
                        if panel:
                            self.assertIn("DS", before[8])
                            self.assertIn("DR2=", before[7])

    @unittest.skipUnless(SMOKE in ("native", "docker"), "Set BEAGLE_SMOKE_TEST=native or run in CI")
    def test_audit_rejects_changes(self):
        task = self.tasks["AuditGenotypes"]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            study, phased = root / "study.vcf.gz", root / "phased.vcf.gz"
            header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
            site = "22\t123\trs1\tG\tA\t.\tPASS\t.\tGT\t"
            with gzip.open(study, "wt") as stream:
                stream.write(header + site + "0/1\t./.\n")
            expected = header + site + "1|0\t1|1\n"
            for corrupt, reason in [
                (expected.replace("A\tB", "B\tA"), "Sample IDs"),
                (expected.replace("1|0", "1|1"), "Observed genotype changed"),
                (expected.replace("1|1", ".|."), "Missing output"),
                (expected.replace("1|1", "0/1"), "phased output"),
                (expected.replace("123", "124"), "Study marker lost"),
                (header, "Missing study markers"),
            ]:
                with self.subTest(reason=reason):
                    with gzip.open(phased, "wt") as stream:
                        stream.write(corrupt)
                    cmd = render(task, inputs(task, panel=True), {FILES["vcf"]: study, FILES["phased_vcf"]: phased})
                    result = run(task, root, root, cmd)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn(reason, result.stderr)


if __name__ == "__main__":
    unittest.main()

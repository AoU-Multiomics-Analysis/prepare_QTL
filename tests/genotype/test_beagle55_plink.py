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
import zipfile

import WDL


ROOT = Path(__file__).resolve().parents[2]
WDL_FILE = ROOT / "workflows/genotype/beagle55_plink.wdl"
EXAMPLE = ROOT / "examples/genotype/Beagle55Plink.inputs.json"
SMOKE = os.getenv("BEAGLE_SMOKE_TEST", "")
TRIPLETS = (("pgen", "pvar", "psam"), ("bed", "bim", "fam"))
FILES = {ext: f"gs://fixture/{ext}/study.{ext}" for group in TRIPLETS for ext in group}
FILES.update(manifest="gs://fixture/input.tsv", genetic_map_archive="gs://fixture/maps.zip",
             genetic_map="gs://fixture/22.map", reference_panel="gs://fixture/panel.vcf.gz",
             vcf="gs://outputs/export/chr22.study.vcf.gz", samples="gs://outputs/export/chr22.study.psam",
             phased_vcf="gs://outputs/beagle/chr22.beagle.vcf.gz")
TASKS = {
    "ValidateManifest": {},
    "ExportPlink": dict(chromosome=22, disk_gb=10),
    "PhaseAndImpute": dict(chromosome=22, disk_gb=10, seed=41722, threads=1,
                           memory_gb=2, window_markers=4000000),
    "AuditGenotypes": dict(chromosome=22, disk_gb=10, output_vcf=False),
    "MergePlink": dict(disk_gb=20),
    "ImportPlink": dict(chromosome=22, disk_gb=10),
}


def inputs(task, bed=False, panel=False):
    values = TASKS[task.name].copy()
    for decl in task.inputs:
        if decl.name in TRIPLETS[int(not bed)]:
            continue
        if decl.name == "reference_panel" and not panel:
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
        if os.getenv("GITHUB_ACTIONS") != "true":
            raise RuntimeError("Container smoke tests run in GitHub Actions only")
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
            for child in node.children:
                visit(child)

        self.assertEqual(self.doc.effective_wdl_version, "1.0")
        workflow = self.doc.workflow
        visit(workflow)
        self.assertEqual(set(self.tasks), set(TASKS))
        self.assertEqual(workflow.name, "Beagle55Plink")
        example = json.loads(EXAMPLE.read_text())
        WDL.values_from_json(example, workflow.available_inputs, workflow.required_inputs, namespace=workflow.name)
        self.assertEqual({d.name for d in workflow.inputs if not d.type.optional and not d.expr},
                         {"manifest", "genetic_map_archive"})
        self.assertEqual(str(self.tasks["ValidateManifest"].available_inputs["genetic_map_archive"].type), "File")
        with self.assertRaisesRegex(WDL.Error.InputError, "genetic_map_archive"):
            WDL.values_from_json({"Beagle55Plink.manifest": FILES["manifest"]}, workflow.available_inputs,
                                 workflow.required_inputs, namespace=workflow.name)
        self.assertEqual({d.name: str(d.type) for d in workflow.outputs},
                         {"chromosomes": "Array[Int]",
                          **{key: "File?" for key in ("merged_pgen", "merged_pvar", "merged_psam", "merge_log")},
                          **{key: "Array[File]" for key in
                          ("phased_pgen", "phased_pvar", "phased_psam", "phased_vcf", "phased_index",
                           "export_log", "beagle_log", "import_log", "qc", "overlaps")}})
        for node in [workflow, *self.tasks.values()]:
            for decl in node.inputs:
                if decl.name in FILES:
                    self.assertIsInstance(decl.type, WDL.Type.File)
        for task in self.tasks.values():
            self.assertFalse(task.postinputs)
            self.assertRegex(task.runtime["docker"].literal.value, r"@sha256:[0-9a-f]{64}$")

    def parse_manifest(self, root, content, archive=(), error=None, *, empty_map=None):
        task = self.tasks["ValidateManifest"]
        source = root / "input ' $(touch BAD) `touch BAD`.tsv"
        source.write_text(content)
        values = inputs(task)
        path = root / "maps ' $(touch BAD) `touch BAD`.zip"
        paths = {FILES["manifest"]: source, FILES["genetic_map_archive"]: path}
        with zipfile.ZipFile(path, "w") as bundle:
            for c in archive:
                bundle.writestr(f"no_chr_in_chrom_field/plink.chr{c}.GRCh38.map",
                                f"{c} . 0 1000000\n{c} . 1 2000000\n" if c != empty_map else "")
        result = run(task, root, root, render(task, values, paths))
        self.assertFalse((root / "BAD").exists())
        if error is not None:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(error, result.stderr)
            return
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with (root / "rows.tsv").open() as stream:
            return [line.rstrip("\n").split("\t") for line in stream]

    def test_manifest_rows_localize_before_export(self):
        manifest = EXAMPLE.with_name("Beagle55Plink.manifest.tsv").read_text()
        with tempfile.TemporaryDirectory() as tmp:
            rows = self.parse_manifest(Path(tmp).resolve(), manifest, range(1, 23))
            self.assertEqual([r[0] for r in rows], [str(i) for i in range(1, 23)])
        scatter = next(n for n in self.doc.workflow.body if isinstance(n, WDL.Tree.Scatter))
        self.assertEqual(scatter.variable, "row")
        self.assertEqual({n.name for n in scatter.body if isinstance(n, WDL.Tree.Call)},
                         set(TASKS) - {"ValidateManifest", "MergePlink"})
        lib = WDL.StdLib.Base("1.0")
        for trio in TRIPLETS:
            with self.subTest(trio=trio), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp).resolve()
                header = ["chromosome", *trio, "reference_panel"]
                data = [["chr22", *[FILES[k] for k in trio], FILES["reference_panel"]],
                        ["2", *[FILES[k] for k in trio], ""]]
                text = "".join("\t".join(r) + "\r\n" for r in [header, *data])
                rows = self.parse_manifest(root, text, [22, 2])
                self.assertEqual(rows, [["22", trio[0], *data[0][1:]], ["2", trio[0], *data[1][1:4], "."]])
                for row in rows:
                    env = WDL.Env.Bindings().bind("row", WDL.Value.from_json(WDL.Type.Array(WDL.Type.String()), row))
                    files = {}
                    for node in scatter.body:
                        if isinstance(node, WDL.Tree.Conditional) and node.expr.eval(env, lib).value:
                            for decl in node.body:
                                value = decl.expr.eval(env, lib).coerce(decl.type)
                                self.assertIsInstance(value, WDL.Value.File)
                                files[decl.name] = value.value
                    expected = dict(zip(trio, row[2:5]))
                    if row[0] == "22":
                        expected.update(reference_panel=row[5])
                    self.assertEqual(files, expected)
                    export = self.tasks["ExportPlink"]
                    uri = f"gs://outputs/maps/chr{row[0]}.map"
                    values = dict(chromosome=int(row[0]), disk_gb=20, genetic_map=uri, **dict(zip(trio, row[2:5])))
                    paths = {f: "/localized/" + Path(f).name for f in [*row[2:5], uri]}
                    command = render(export, values, paths)
                    self.assertNotIn("gs://", command)
                    for local in paths.values():
                        self.assertIn(local, command)

    def test_archive_selection_and_invalid_rows(self):
        header = "chromosome\tpgen\tpvar\tpsam"
        row = "\t".join(FILES[k] for k in TRIPLETS[0])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            rows = self.parse_manifest(root, f"{header}\n22\t{row}\nchr2\t{row}\n", archive=[2, 3, 22])
            self.assertEqual([r[0] for r in rows], ["22", "2"])
            self.assertEqual({f.name for f in (root / "maps").iterdir()}, {"chr2.map", "chr22.map"})
            for chrom in ("2", "22"):
                self.assertTrue((root / "maps" / f"chr{chrom}.map").read_text().startswith(chrom + " "))
        for text, archive, error in [
            (header, [22], "no chromosome rows"),
            (header.replace("pvar", "bim"), [22], "header"),
            (f"{header}\n23\t{row}", [22], "unique autosome"),
            (f"{header}\n22\t{row}\nchr22\t{row}", [22], "unique autosome"),
            (f"{header}\n22\t{row}\textra", [22], "column count"),
            (f"{header}\n22\t{row.replace('gs://', '')}", [22], "invalid pgen"),
            (f"{header}\n22\t{row.replace('.pvar', '.bim')}", [22], "invalid pvar"),
            (f"{header}\n22\t{row}", [1], "plink.chr22.GRCh38.map"),
            (f"{header}\tgenetic_map\n22\t{row}\tgs://test/map", [22], "genetic_map_archive"),
            (f"{header}\treference_panel\n22\t{row}\tgs://test/panel.zip", [22], "reference_panel"),
        ]:
            with self.subTest(error=error), tempfile.TemporaryDirectory() as tmp:
                self.parse_manifest(Path(tmp).resolve(), text, archive, error)

        with tempfile.TemporaryDirectory() as tmp:
            self.parse_manifest(Path(tmp).resolve(), f"{header}\n22\t{row}", [22], "empty", empty_map=22)

    def test_map_selection_by_chromosome(self):
        # Evaluate the WDL expressions with cloud Files and deliberately reversed glob order.
        loop = next(n for n in self.doc.workflow.body if isinstance(n, WDL.Tree.Scatter))
        nested = next(n for n in loop.body if isinstance(n, WDL.Tree.Scatter))
        match, = nested.body
        select = next(n for n in loop.body if isinstance(n, WDL.Tree.Decl) and n.name == "genetic_map")
        lib = WDL.StdLib.Base("1.0")
        maps = ["gs://outputs/maps/chr3.map", "gs://outputs/maps/chr22.map"]
        self.assertEqual(str(select.type), "File")
        row = WDL.Value.from_json(WDL.Type.Array(WDL.Type.String()), ["22", "pgen"])
        env = WDL.Env.Bindings().bind("row", row)
        env = env.bind("ValidateManifest.maps", WDL.Value.from_json(WDL.Type.Array(WDL.Type.File()), maps))
        matches = []
        for candidate in nested.expr.eval(env, lib).value:
            local = env.bind(nested.variable, candidate)
            if match.expr.eval(local, lib).value:
                matches.append(match.body[0].expr.eval(local, lib).value)
            else:
                matches.append(None)
        env = env.bind("archive_map", WDL.Value.from_json(WDL.Type.Array(WDL.Type.File(optional=True)), matches))
        selected = select.expr.eval(env, lib)
        self.assertIsInstance(selected, WDL.Value.File)
        self.assertEqual(selected.value, maps[1])

    def test_cloud_paths_and_missing_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            paths = {uri: root / ("with ' quotes $(touch BAD) `touch BAD` " + name) for name, uri in FILES.items()}
            for path in paths.values():
                path.write_text("22 . 0 1\n22 . 1 2\n")
            (root / "empty").touch()
            for task in self.tasks.values():
                if task.name == "MergePlink":
                    continue  # Separate tests exercise the three File arrays.
                for use_bed in (True, False):
                    values = inputs(task, bed=use_bed, panel=True)
                    command = render(task, values, paths)
                    for name in values.keys() & FILES.keys():
                        uri = FILES[name]
                        self.assertNotIn(uri, command)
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
        scatter = next(n for n in self.doc.workflow.body if isinstance(n, WDL.Tree.Scatter))
        selection = next(d for d in scatter.body if isinstance(d, WDL.Tree.Decl) and d.name == "checked_vcf")
        chosen = selection.expr.eval(wenv, WDL.StdLib.Base("1.0"))
        self.assertIsInstance(chosen, WDL.Value.File)
        self.assertEqual(chosen.value, uris[0] if expect_restored else FILES["phased_vcf"])
        if files:
            paths[FILES["phased_vcf"]] = files[0]

    @unittest.skipUnless(SMOKE in ("native", "docker"), "Set BEAGLE_SMOKE_TEST=native or run in CI")
    def test_plink_round_trip(self):
        for bed, panel, contig in [(False, False, "22"), (True, True, "chr22"),
                                    (True, False, "22"), (False, True, "22")]:
            with self.subTest(bed=bed, panel=panel, contig=contig), tempfile.TemporaryDirectory() as tmp:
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
                for name in ("ExportPlink", "PhaseAndImpute", "AuditGenotypes", "ImportPlink"):
                    task = self.tasks[name]
                    work = source / name
                    work.mkdir()
                    values = inputs(task, bed, panel)
                    if name == "AuditGenotypes":
                        values["output_vcf"] = panel
                    cmd = render(task, values, paths)
                    result = run(task, root, work, cmd)
                    self.assertEqual(result.returncode, 0, name + result.stdout + result.stderr)
                    env = localize(task, values, paths)
                    for decl in task.outputs:
                        if decl.name == "phased_index":
                            self.assertEqual(len(list(work.glob("*.vcf.gz.tbi"))), int(values["output_vcf"]))
                            continue
                        if decl.name == "restored_vcf":
                            self.check_vcf_selection(decl, env, work, paths, bed or mixed_pr)
                            continue
                        file = work / decl.expr.eval(env, WDL.StdLib.Base("1.0")).value
                        self.assertGreater(file.stat().st_size, 0)
                        if decl.name == "beagle_log":
                            self.assertIn("map=genetic.map", file.read_text().split())
                        if decl.name in FILES:
                            paths[FILES[decl.name]] = file
                self.assertFalse(list(root.rglob("BAD")))
                with (source / "AuditGenotypes" / "chr22.beagle.qc.tsv").open() as report:
                    counts = next(csv.DictReader(report, delimiter="\t"))
                expected_counts = dict(chromosome=contig, samples="36", study_markers="500",
                                       filled_gt="100", observed_gt="17900", flagged_rare_site_pct="NA",
                                       added_markers="500" if panel else "0",
                                       output_markers="1000" if panel else "500")
                self.assertEqual({k: counts[k] for k in expected_counts}, expected_counts)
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

    @unittest.skipUnless(SMOKE in ("native", "docker"), "Set BEAGLE_SMOKE_TEST=native or run in CI")
    def test_audit_overlaps_and_missing_marker(self):
        import pysam

        # A and B carry the SNP on the same and opposite copies of the deletion,
        # respectively. C's new deletion conflicts with two SNPs but counts once.
        # Repeat the fourth genotype for 150 samples to keep the minor allele rare.
        rows = [
            (10, "acg",  "a",   "0/1 1/0 ./. 0/0", "1|0 0|1 1|0 0|0"),
            (10, "A",    "C",   "./. ./. 0/1 0/0", "1|0 0|1 1|0 0|0"),  # retained anchor
            (11, "C",    "T",   "./. ./. 0/1 0/0", "1|0 1|0 1|0 0|0"),
            (12, "G",    "T",   "0/0 0/0 0/1 0/0", "0|0 0|0 1|0 0|0"),
            (13, "C",    "A,G", "1/2 0/2 ./. 0/0", "2|1 2|0 2|2 0|0"),  # exclude from rare counts
            (14, "G",    "C",   "0/1 1/1 ./. 1/1", "1|0 1|1 0|1 1|1"),
            (20, "ACGT", "A",   "0/1 0/1 0/0 0/0", "0|1 0|1 0|0 0|0"),
            # REF is rare. At 21, both A and B have flags, but only A carries REF.
            # At 22, only B has a flag. At 23, there is no new REF carrier.
            (21, "C",    "T",   "./. ./. 0/1 1/1", "0|1 1|1 0|1 1|1"),
            (22, "G",    "A",   "./. ./. 0/1 1/1", "1|0 1|1 0|1 1|1"),
            (23, "T",    "C",   "./. 1/1 0/1 1/1", "1|1 1|1 0|1 1|1"),
        ]

        def expand(calls):
            a, b, c, other = calls.split()
            return [a, b, c] + [other] * 150

        def audit(work, records):
            work.mkdir()
            study, phased = work / "study.vcf.gz", work / "phased.vcf.gz"
            header = ("##fileformat=VCFv4.2\n"
                      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC"
                      + "".join(f"\textra{i}" for i in range(150)) + "\n")
            with gzip.open(study, "wt") as before, (work / "phased.vcf").open("w") as after:
                before.write(header)
                after.write(header)
                for pos, ref, alt, raw, result in records:
                    site = [22, pos, ".", ref, alt, ".", "PASS", "."]
                    print(*site, "GT:DP", *(g + ":20" for g in expand(raw)), sep="\t", file=before)
                    print(*site, "GT", *expand(result), sep="\t", file=after)
            pysam.tabix_compress(str(work / "phased.vcf"), str(phased))
            task = self.tasks["AuditGenotypes"]
            paths = {FILES["vcf"]: study, FILES["phased_vcf"]: phased}
            return run(task, work, work, render(task, inputs(task), paths))

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            work = root / "audit"
            result = audit(work, rows)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            with (work / "chr22.beagle.qc.tsv").open() as stream:
                qc = next(csv.DictReader(stream, delimiter="\t"))
            expected = dict(study_markers=10, observed_gt=1518, observed_hets=13, filled_gt=12,
                            imputed_alt_carriers=12, flagged_carriers=6, rare_carrier_sites=6,
                            flagged_rare_sites=4, rare_carrier_calls=8, flagged_rare_calls=3)
            self.assertEqual({key: int(qc[key]) for key in expected}, expected)
            self.assertAlmostEqual(float(qc["flagged_rare_site_pct"]), 100 * 4 / 6, places=5)
            with (work / "chr22.beagle.overlaps.tsv").open() as stream:
                self.assertCountEqual(
                    [(r["pos"], r["ref"], r["alt"], r["flagged_carriers"])
                     for r in csv.DictReader(stream, delimiter="\t")],
                    [("10", "acg", "a", "1"), ("11", "C", "T", "1"), ("21", "C", "T", "2"),
                     ("22", "G", "A", "1"), ("23", "T", "C", "1")])
            result = audit(root / "missing", [(30, "A", "T", "./. ./. ./. ./.", "0|0 0|0 0|0 0|0")])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("no observed", result.stderr.lower())

    def test_required_map_without_panel(self):
        paths = {uri: "/localized/map test/" + Path(uri).name for uri in FILES.values()}
        for name in ("ExportPlink", "PhaseAndImpute"):
            with self.subTest(task=name):
                task = self.tasks[name]
                self.assertEqual(str(task.available_inputs["genetic_map"].type), "File")
                values = inputs(task, panel=False)
                command = render(task, values, paths)
                self.assertNotIn("gs://", command)
                self.assertIn(paths[FILES["genetic_map"]], command)
                del values["genetic_map"]
                with self.assertRaisesRegex(WDL.Error.InputError, "genetic_map"):
                    WDL.values_from_json(values, task.available_inputs, task.required_inputs)

    @unittest.skipUnless(SMOKE in ("native", "docker"), "Set BEAGLE_SMOKE_TEST=native or run in CI")
    def test_multiallelic_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            task = self.tasks["ExportPlink"]
            (root / "raw.vcf").write_text(
                "##fileformat=VCFv4.2\n##contig=<ID=22>\n"
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n"
                "22\t500\trs1\tA\tC,G\t.\tPASS\t.\tGT\t2|1\t0|2\t./.\n")
            result = run(task, root, root, "plink2 --vcf raw.vcf --make-pgen --out study")
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            paths = {FILES[k]: root / f"study.{k}" for k in TRIPLETS[0]}
            paths[FILES["genetic_map"]] = root / "22.map"
            paths[FILES["genetic_map"]].write_text("22 . 0 1\n22 . 1 1000\n")
            result = run(task, root, root, render(task, inputs(task), paths))
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            with gzip.open(root / "chr22.study.vcf.gz", "rt") as stream:
                row, = [line.split() for line in stream if not line.startswith("#")]
            self.assertEqual(row[:5], ["22", "500", "rs1", "A", "C,G"])
            self.assertEqual(row[8:], ["GT", "1/2", "0/2", "./."])

    def test_output_options(self):
        workflow = self.doc.workflow
        lib = WDL.StdLib.Base("1.0")
        options = {d.name: d.expr.eval(WDL.Env.Bindings(), lib).value for d in workflow.inputs
                   if d.name in ("output_vcf", "merge_plink")}
        self.assertEqual(options, {"output_vcf": False, "merge_plink": False})
        outputs = {d.name: d for d in workflow.outputs}
        condition = next(n for n in workflow.body if isinstance(n, WDL.Tree.Conditional))
        merge, = condition.body
        self.assertEqual(merge.name, "MergePlink")
        chromosomes = [22, 3]
        vcfs = [f"gs://outputs/chr{c}.vcf.gz" for c in chromosomes]
        for keep in (False, True):
            for combine in (False, True):
                env = WDL.Env.Bindings().bind("output_vcf", WDL.Value.Boolean(keep))
                env = env.bind("merge_plink", WDL.Value.Boolean(combine))
                files = WDL.Type.Array(WDL.Type.File())
                env = env.bind("checked_vcf", WDL.Value.from_json(files, vcfs))
                indices = [[v + ".tbi"] if keep else [] for v in vcfs]
                env = env.bind("AuditGenotypes.phased_index", WDL.Value.from_json(WDL.Type.Array(files), indices))
                self.assertEqual(condition.expr.eval(env, lib).value, combine)
                self.assertEqual(outputs["phased_vcf"].expr.eval(env, lib).json, vcfs if keep else [])
                self.assertEqual(outputs["phased_index"].expr.eval(env, lib).json,
                                 [v + ".tbi" for v in vcfs] if keep else [])
                for ext in TRIPLETS[0]:
                    uris = [f"gs://outputs/chr{c}.{ext}" for c in chromosomes]
                    env = env.bind("ImportPlink.phased_" + ext, WDL.Value.from_json(files, uris))
                    self.assertEqual(outputs["phased_" + ext].expr.eval(env, lib).json, uris)
                    self.assertEqual(merge.inputs[ext + "s"].eval(env, lib).json, uris)

    def merge(self, root, chromosomes, overrides=None, invalid_list=False):
        task = self.tasks["MergePlink"]
        values = {"chromosomes": chromosomes, "disk_gb": 20}
        paths = {}
        for ext in TRIPLETS[0]:
            uris = [f"gs://outputs/chr{c}.{ext}" for c in chromosomes]
            values[ext + "s"] = uris
            for c, uri in zip(chromosomes, uris):
                paths[uri] = root / "files ' $(touch BAD) `touch BAD`" / f"chr{c}.{ext}"
        paths.update(overrides or {})
        work = Path(tempfile.mkdtemp(dir=root))

        class LocalLists(WDL.StdLib.Base):
            def _virtualize_filename(self, filename):
                if invalid_list:
                    return "gs://generated/" + Path(filename).name
                return filename

        command = task.command.eval(localize(task, values, paths), LocalLists("1.0", write_dir=str(work))).value
        result = run(task, root, work, command)
        self.assertFalse(list(root.rglob("BAD")))
        return work, result

    def test_merge_rejects_unlocalized_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            src = root / "files ' $(touch BAD) `touch BAD`"
            src.mkdir()
            for ext in TRIPLETS[0]:
                (src / f"chr22.{ext}").write_text("placeholder\n")
            for ext in TRIPLETS[0]:
                uri = f"gs://outputs/chr22.{ext}"
                for bad in (uri, root / "missing"):
                    _, result = self.merge(root, [22], {uri: bad})
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("localization error", result.stderr)
            _, result = self.merge(root, [22], invalid_list=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("localization error", result.stderr)

    @unittest.skipUnless(SMOKE in ("native", "docker"), "Set BEAGLE_SMOKE_TEST=native or run in CI")
    def test_merge_phased_chromosomes(self):
        task = self.tasks["MergePlink"]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            src = root / "files ' $(touch BAD) `touch BAD`"
            src.mkdir()
            metadata = "#FID\tIID\tPAT\tMAT\tSEX\tPHENO1\nF2\tZ\t0\t0\t2\t2\nF1\tA\t0\t0\t1\t1\n"
            for c, gt in [(22, "1|0\t0|1"), (3, "0|1\t1|0")]:
                (src / "raw.vcf").write_text(
                    f"##fileformat=VCFv4.2\n##contig=<ID={c}>\n"
                    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tZ\tA\n"
                    f"{c}\t500\trs{c}\tA\tG\t.\tPASS\t.\tGT\t{gt}\n")
                result = run(task, root, src, f"plink2 --vcf raw.vcf --make-pgen --out chr{c}")
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                (src / f"chr{c}.psam").write_text(metadata)
            single, r = self.merge(root, [22])
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            for ext in TRIPLETS[0]:
                self.assertEqual((src / f"chr22.{ext}").read_bytes(), (single / f"merged.{ext}").read_bytes())
            work, r = self.merge(root, [22, 3])
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertEqual((work / "merged.psam").read_text(), metadata)
            self.assertTrue((work / "merged.log").stat().st_size)
            result = run(task, root, work, "plink2 --pfile merged --export vcf id-paste=iid --out verify")
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            rows = [x.split() for x in (work / "verify.vcf").read_text().splitlines() if not x.startswith("##")]
            self.assertEqual(rows[0][9:], ["Z", "A"])
            self.assertEqual([(x[0], x[2], *x[9:]) for x in rows[1:]],
                             [("3", "rs3", "0|1", "1|0"), ("22", "rs22", "1|0", "0|1")])
            (src / "chr3.psam").write_text(metadata.replace("F1\tA", "F1\tB"))
            _, result = self.merge(root, [22, 3])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("PSAM", result.stderr)


if __name__ == "__main__":
    unittest.main()

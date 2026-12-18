"""Regression and synthetic task tests for PhasedVcfToPlink."""

import csv
import gzip
import inspect
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import WDL

ROOT = Path(__file__).resolve().parents[2]
WDL_FILE = ROOT / "workflows/genotype/phased_vcf_to_plink.wdl"
EXAMPLES = ROOT / "examples/genotype"
SMOKE = os.getenv("PHASED_VCF_SMOKE_TEST", "")
PREFIX = "RNA.v9_A-1"
RESOURCES = dict(threads=2, extra_disk_gb=50)
DEFAULTS = dict(min_mac=1, min_maf=0.0, **RESOURCES)
VALIDATION = dict(output_prefix=PREFIX, include_thresholds_in_prefix=True, **DEFAULTS)


def mock_gcs():
    """Installed via sitecustomize in the test subprocess only. Never contact GCS."""
    from base64 import b64encode
    import hashlib
    import http.client
    from io import BytesIO
    import json
    from pathlib import Path
    from urllib.parse import parse_qs, urlsplit

    case = Path.cwd().name

    def request(self, method, url, body=None, headers=None, **kwargs):
        assert method == "GET"
        self.url = urlsplit(url)
        self.sent = {k.lower(): v for k, v in headers.items()}

    def response(data, status=200, **headers):
        r = BytesIO(data)
        r.status = status
        r.getheader = {"Content-Length": str(len(data)), **headers}.get
        return r

    def getresponse(self):
        if self.host == "metadata.google.internal":
            assert self.url.path == "/computeMetadata/v1/instance/service-accounts/default/token"
            assert self.sent["metadata-flavor"] == "Google"
            return response(b'{"access_token":"fake-test-token","expires_in":3600}')
        assert isinstance(self, http.client.HTTPSConnection) and self.host == "storage.googleapis.com"
        assert self.sent["authorization"] == "Bearer fake-test-token"
        assert self.url.path.endswith("/b/source-bucket/o/dir%27%20%24%28touch%20BAD%29%2Fchr22.vcf.bgz")
        query = parse_qs(self.url.query)
        assert query.get("userProject") == (["test-project"] if case == "resume" else None)
        if case == "denied":
            return response(b"forbidden", 403)
        data = Path("../original.vcf.bgz").read_bytes()
        if case == "missing_eof":
            # The stored object is incomplete even though its size and checksum match.
            data = data[:-28]
        if "alt" not in query:
            metadata = {"size": str(len(data)), "generation": "123"}
            if case != "composite":
                digest = hashlib.md5(b"broken" if case == "checksum" else data).digest()
                metadata["md5Hash"] = b64encode(digest).decode()
            return response(json.dumps(metadata).encode())
        assert query["alt"] == ["media"] and query["generation"] == ["123"]
        assert self.sent["accept-encoding"] == "gzip"
        if case in ("resume", "wrong_range"):
            cut = len(data) // 2
            if "range" not in self.sent:
                return response(data[:cut], **{"Content-Length": str(len(data))})
            assert self.sent["range"] == f"bytes={cut}-"
            Path("resumed").touch()
            if case == "wrong_range":
                return response(data[cut:], 206, **{"Content-Range": f"bytes 0-{len(data)-1}/{len(data)}"})
            return response(data[cut:], 206, **{"Content-Range": f"bytes {cut}-{len(data)-1}/{len(data)}"})
        return response(data)

    # Exercise the real HTTP client constructors, pipe and VCF parser with no network.
    http.client.HTTPConnection.request = request
    http.client.HTTPConnection.getresponse = getresponse


class PhasedVcfTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        doc = WDL.load(str(WDL_FILE))
        cls.workflow = doc.workflow
        cls.tasks = {task.name: task for task in doc.tasks}

    def run_command(self, name, root, work, cmd):
        args = ["bash", "-c", cmd]
        if SMOKE == "docker":
            if os.getenv("GITHUB_ACTIONS") != "true":
                raise RuntimeError("Run container smoke tests on GitHub Actions only.")
            image = self.tasks[name].runtime["docker"].literal.value
            args = ["docker", "run", "--rm", "--network", "none", "--user", f"{os.getuid()}:{os.getgid()}",
                    "--entrypoint", "/bin/bash", "-v", f"{root}:{root}", "-w", str(work), image, "-c", cmd]
        return subprocess.run(args, cwd=work, capture_output=True, text=True, timeout=240)

    def run_task(self, name, root, work, *, bad_list=False, **kwargs):
        task = self.tasks[name]
        paths = {}
        if name == "SubsetPhasedVcf":
            kwargs = {"stream_vcf": None, "vcf": None, "billing_project": "", **kwargs}

        def file_uri(p):
            uri = "gs://fixture/" + str(len(paths))
            paths[uri] = str(p)
            return uri

        values = {}
        for key, value in kwargs.items():
            if isinstance(value, Path):
                values[key] = file_uri(value)
            elif isinstance(value, list):
                values[key] = [file_uri(p) for p in value]
            else:
                values[key] = value
        env = WDL.values_from_json(values, task.available_inputs, task.required_inputs)
        env = WDL.Value.rewrite_env_paths(env, lambda f: paths.get(f.value, f.value))

        class Lists(WDL.StdLib.Base):
            def _virtualize_filename(self, filename):
                return "gs://unlocalized/generated" if bad_list else filename

        stdlib = Lists("1.0", write_dir=str(work))
        cmd = task.command.eval(env, stdlib).value
        self.assertNotIn("gs://fixture/", cmd)
        if (root / "mock" / "sitecustomize.py").exists():
            cmd = ('export PYTHONPATH="$PWD/../mock"\n'
                   'python3 -c "from sitecustomize import mock_gcs" || exit 1\n' + cmd)
        result = self.run_command(name, root, work, cmd)
        self.assertFalse(list(root.rglob("BAD")))
        if result.returncode == 0:
            for output in task.outputs:
                if isinstance(output.type, WDL.Type.File):
                    path = work / output.expr.eval(env, stdlib).value
                    self.assertTrue(path.is_file(), f"Missing {name}.{output.name} at {path}")
        return result

    def generated_prefix(self, root, samples, **settings):
        # Evaluate the task's WDL output so later calls use the actual generated name.
        with tempfile.TemporaryDirectory(dir=root) as tmp:
            work = Path(tmp)
            manifest = work / "manifest.tsv"
            manifest.write_bytes((EXAMPLES / "PhasedVcfToPlink.manifest.tsv").read_bytes())
            result = self.run_task("ValidateInputs", root, work, manifest=manifest, sample_list=samples,
                                   **{**VALIDATION, **settings})
            self.assertEqual(result.returncode, 0, result.stderr)

            class Outputs(WDL.StdLib.Base):
                def _devirtualize_filename(self, filename):
                    return str(work / filename)

            output, = [d for d in self.tasks["ValidateInputs"].outputs if d.name == "file_prefix"]
            prefix = output.expr.eval(WDL.Env.Bindings(), Outputs("1.0")).value
            self.assertEqual((work / "prefix.txt").read_text().splitlines(), [prefix])
            return prefix

    def test_threshold_prefix(self):
        for key in ("min_mac", "min_maf", "include_thresholds_in_prefix"):
            self.assertEqual(self.workflow.available_inputs[key].expr.literal.value, VALIDATION[key])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            samples = root / "ids.txt"
            samples.write_text("A\n")
            for settings, suffix in [
                ({}, ".mac1.maf0"),
                (dict(min_mac=5, min_maf=0.01), ".mac5.maf0.01"),
                (dict(min_mac=5, min_maf=1e-6), ".mac5.maf0.000001"),
                (dict(min_mac=5, min_maf=0.01, include_thresholds_in_prefix=False), ""),
            ]:
                with self.subTest(settings=settings):
                    self.assertEqual(self.generated_prefix(root, samples, **settings), PREFIX + suffix)

    def test_contract(self):
        wf = self.workflow

        def check_scope(node):
            if isinstance(node, WDL.Expr.Apply):
                self.assertFalse(node.function_name.startswith("write_"), node.pos)
            for child in node.children:
                check_scope(child)

        check_scope(wf)
        self.assertEqual(wf.name, "PhasedVcfToPlink")
        self.assertEqual({d.name for d in wf.inputs if not d.expr}, {"manifest", "sample_list", "output_prefix"})
        self.assertEqual({d.name: str(d.type) for d in wf.outputs},
                         dict(chromosomes="Array[Int]", qc_report="File", dropped_samples="File", **{
                             name: "Array[File]" for name in ("pgen", "pvar", "psam", "plink_log")}))
        inputs = json.loads((EXAMPLES / "PhasedVcfToPlink.inputs.json").read_text())
        WDL.values_from_json(inputs, wf.available_inputs, wf.required_inputs, namespace=wf.name)
        del inputs["PhasedVcfToPlink.output_prefix"]
        with self.assertRaisesRegex(WDL.Error.InputError, "output_prefix"):
            WDL.values_from_json(inputs, wf.available_inputs, wf.required_inputs, namespace=wf.name)
        for task in self.tasks.values():
            self.assertFalse(task.postinputs)
            self.assertRegex(task.runtime["docker"].literal.value, r"@sha256:[0-9a-f]{64}$")

    def test_manifest_and_cloud_file_selection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            manifest = root / "example ' $(touch BAD) .tsv"
            samples = root / "ids ' & spaces.txt"
            manifest.write_bytes((EXAMPLES / "PhasedVcfToPlink.manifest.tsv").read_bytes())
            samples.write_bytes((EXAMPLES / "PhasedVcfToPlink.samples.txt").read_bytes())
            result = self.run_task("ValidateInputs", root, root, manifest=manifest, sample_list=samples, **VALIDATION)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual((root / "samples.txt").read_text(), samples.read_text())
            with (root / "rows.tsv").open() as f:
                rows = list(csv.reader(f, delimiter="\t"))
            self.assertEqual([r[0] for r in rows], ["22", "2"])
            scatter, = [node for node in self.workflow.body if isinstance(node, WDL.Tree.Scatter)]
            calls = {c.name: c for c in scatter.body if isinstance(c, WDL.Tree.Call)}
            calls.update({c.name: c for c in self.workflow.body if isinstance(c, WDL.Tree.Call)})
            for key in ("output_prefix", "include_thresholds_in_prefix", "min_mac", "min_maf"):
                self.assertEqual(str(calls["ValidateInputs"].inputs[key]), key)
            for name in ("MakePlink", "CollectQc"):
                self.assertEqual(str(calls[name].inputs["output_prefix"]), "ValidateInputs.file_prefix")
            qc = calls["CollectQc"]
            selected = str(calls["MakePlink"].inputs["sample_list"])
            self.assertTrue(selected.startswith("SubsetPhasedVcf."))
            self.assertEqual(str(qc.inputs["selected_lists"]), selected)
            self.assertEqual(str(qc.inputs["sample_list"]), "ValidateInputs.samples")
            vcf, = [d for d in scatter.body if isinstance(d, WDL.Tree.Decl) and d.name == "vcf"]
            self.assertIsInstance(vcf.type, WDL.Type.File)
            for row in rows:
                env = WDL.Env.Bindings().bind("row", WDL.Value.from_json(WDL.Type.Array(WDL.Type.String()), row))
                value = vcf.expr.eval(env, WDL.StdLib.Base("1.0")).coerce(vcf.type)
                self.assertEqual(value.value, row[1])
                self.assertTrue(value.value.startswith("gs://"))

    def test_streaming_contract(self):
        wf = self.workflow
        self.assertIs(wf.available_inputs["stream_gcs"].expr.literal.value, True)
        self.assertEqual(wf.available_inputs["billing_project"].expr.literal.value, "")
        task = self.tasks["SubsetPhasedVcf"]
        self.assertEqual({k for k, meta in task.parameter_meta.items()
                          if isinstance(meta, dict) and meta.get("localization_optional")}, {"stream_vcf"})
        scatter, = [node for node in wf.body if isinstance(node, WDL.Tree.Scatter)]
        call, = [node for node in scatter.body if isinstance(node, WDL.Tree.Call) and node.name == task.name]
        self.assertEqual(str(call.inputs["billing_project"]), "billing_project")
        self.assertEqual(str(call.inputs["sample_list"]), "ValidateInputs.samples")

        class Disk(WDL.StdLib.Base):
            def _devirtualize_filename(self, filename):
                return filename

        # Evaluate the scatter branches. Only the localized path needs space for the full input.
        lib = Disk("1.0")
        for stream, active, expected in [(True, "stream_vcf", 51), (False, "vcf", 251)]:
            env = WDL.Env.Bindings().bind("stream_gcs", WDL.Value.Boolean(stream))
            env = env.bind("vcf", WDL.Value.File("gs://source-bucket/chr22.vcf.bgz"))
            for node in scatter.body:
                if isinstance(node, WDL.Tree.Conditional):
                    for decl in node.body:
                        val = decl.expr.eval(env, lib) if node.expr.eval(env, lib).value else WDL.Value.Null()
                        env = env.bind(decl.name, val)
            runtime = WDL.Env.Bindings().bind("extra_disk_gb", WDL.Value.Int(50))
            runtime = runtime.bind("sample_list", WDL.Value.File("samples"))
            for name in ("stream_vcf", "vcf"):
                self.assertEqual(str(task.available_inputs[name].type), "File?")
                value = call.inputs[name].eval(env, lib)
                self.assertIsInstance(value, WDL.Value.File if name == active else WDL.Value.Null)
                runtime = runtime.bind(name, value)
            sizes = {"samples": 50, "gs://source-bucket/chr22.vcf.bgz": 200_000_000_000}
            with patch("os.path.getsize", side_effect=sizes.__getitem__):
                self.assertEqual(task.runtime["disks"].eval(runtime, lib).value, f"local-disk {expected} SSD")

    def test_invalid_inputs(self):
        valid = "chromosome\tvcf\n22\tgs://fixture/chr22.vcf.bgz\n"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            manifest = root / "input.tsv"
            samples = root / "ids.txt"
            for tsv, ids, settings, reason in [
                ("chromosome\tvcf\n", "A", {}, "no chromosomes"),
                (valid.replace("chromosome", "chrom"), "A", {}, "header"),
                (valid + "chr22\tgs://fixture/22.vcf\n", "A", {}, "unique autosome"),
                (valid.replace("22", "X"), "A", {}, "unique autosome"),
                (valid.replace("gs://fixture/", ""), "A", {}, "VCF path"),
                (valid, "A\nA\n", {}, "Duplicate sample"),
                (valid, "A B\n", {}, "one sample ID"),
                (valid, "A", {"min_maf": 0.51}, "min_maf"),
                (valid, "A", {"min_mac": 0}, "min_mac"),
                (valid, "A", {"threads": 0}, "positive"),
                (valid, "A", {"output_prefix": ""}, "output_prefix"),
                (valid, "A", {"output_prefix": "-RNA"}, "output_prefix"),
                (valid, "A", {"output_prefix": "../outside"}, "output_prefix"),
                (valid, "A", {"output_prefix": "RNA/v9"}, "output_prefix"),
                (valid, "A", {"output_prefix": "RNA v9"}, "output_prefix"),
                (valid, "A", {"output_prefix": "RNA'$(touch BAD)'"}, "output_prefix"),
                (valid, "A", {"output_prefix": "A" * 129}, "output_prefix"),
            ]:
                with self.subTest(reason=reason, settings=settings):
                    manifest.write_text(tsv)
                    samples.write_text(ids)
                    r = self.run_task("ValidateInputs", root, root, manifest=manifest, sample_list=samples,
                                      **{**VALIDATION, **settings})
                    self.assertNotEqual(r.returncode, 0)
                    self.assertIn(reason, r.stderr)

    def test_localization_failures(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            good = root / "input"
            good.write_text("test\n")
            for name, args in [
                ("ValidateInputs", dict(manifest=good, sample_list=good, **VALIDATION)),
                ("SubsetPhasedVcf", dict(chromosome=22, vcf=good, sample_list=good, **DEFAULTS)),
                ("MakePlink", dict(chromosome=22, vcf=good, qc=good, sample_list=good,
                                   output_prefix=PREFIX, **RESOURCES)),
            ]:
                for key, value in args.items():
                    if isinstance(value, Path):
                        with self.subTest(name=name, key=key):
                            r = self.run_task(name, root, root, **{**args, key: "gs://unlocalized/file"})
                            self.assertNotEqual(r.returncode, 0)
                            self.assertIn("localization error", r.stderr)
            for bad in [{}, dict(stream_vcf=good, vcf=good), dict(stream_vcf="https://bad/chr22.vcf.gz")]:
                with self.subTest(bad=bad):
                    r = self.run_task("SubsetPhasedVcf", root, root, chromosome=22,
                                      **{**DEFAULTS, "sample_list": good, **bad})
                    self.assertNotEqual(r.returncode, 0)
                    self.assertRegex(r.stderr, "localization error|exactly one")
            report = root / "qc.tsv"
            report.write_text("chromosome\trequested_samples\tselected_samples\tdropped_samples\n22\t1\t1\t0\n")
            qc = dict(reports=[report], selected_lists=[good], sample_list=good, output_prefix=PREFIX)
            uri = "gs://unlocalized/file"
            for bad in [dict(bad_list=True), dict(sample_list=uri), dict(selected_lists=[uri]),
                        dict(reports=[uri]), dict(reports=[root / "absent"])]:
                with self.subTest(bad=bad):
                    r = self.run_task("CollectQc", root, root, **{**qc, **bad})
                    self.assertNotEqual(r.returncode, 0)
                    self.assertIn("localization error", r.stderr)

    @unittest.skipUnless(SMOKE in ("native", "docker"), "Run in CI or with PHASED_VCF_SMOKE_TEST=native")
    def test_phased_plink_round_trip(self):
        import pysam

        # VCF order is A, extra, B, 0008, Z. AC and AN describe all five samples.
        records = [
            (101, "A", "C,G", "1,2", 8, "0|2 0|1 .|. 2|0 0|0"),  # Recover the second ALT.
            (102, "A", "T", "7", 10, "1|1 0|0 1|1 1|1 1|0"),    # Rare REF.
            (103, "G", "GA,T", "5,1", 10, "0|0 2|1 0|1 1|0 1|1"),
            (104, "C", "G", "2", 10, "0|0 1|1 0|0 0|0 0|0"),    # Fixed REF.
            (105, "A", "C,G", "1,8", 10, "2|2 0|1 2|2 2|2 2|2"),  # Fixed second ALT.
            (106, "C", "G", "2", 2, ".|. 1|1 .|. .|. .|."),
            (107, "G", "A,T", "2,4", 10, "0|1 0|0 1|2 2|0 2|2"),  # Three alleles.
            (108, "C", "A,T", "4,4", 10, "1|2 0|0 1|1 2|1 2|2"),  # Two ALTs, no REF.
            (109, "A", "G,T", "2,2", 10, "1|0 2|2 0|0 0|0 0|1"),  # MAC 2, MAF 0.25.
            (110, "T", "A", "2", 4, ".|. 0|1 .|. 1|0 .|."),     # MAC 1, MAF 0.5.
        ]
        # Expected phased calls in sample list order. Homozygotes have no phase ambiguity.
        expected = {
            101: ("A", "G", "0|0 1|0 0|1 .|."),
            102: ("A", "T", "1|0 1|1 1|1 1|1"),
            103: ("G", "GA", "1|1 1|0 0|0 0|1"),
            109: ("A", "G", "0|1 0|0 1|0 0|0"),
            110: ("T", "A", ".|. 1|0 .|. .|."),
        }
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            sample_list = root / "sample IDs.txt"
            sample_list.write_text("absent1\nZ\n0008\nabsent2\nA\nB\nabsent3\n")
            retained = ["Z", "0008", "A", "B"]
            vcf = root / "chr22.vcf.bgz"
            with pysam.BGZFile(str(vcf), "wb") as stream:
                stream.write(
                    b"##fileformat=VCFv4.2\n##contig=<ID=chr22>\n"
                    b'##INFO=<ID=AC,Number=A,Type=Integer,Description="Count">\n'
                    b'##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">\n'
                    b'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                    b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\textra\tB\t0008\tZ\n")
                for pos, ref, alt, ac, an, calls in records:
                    row = ["chr22", str(pos), f"rs{pos}", ref, alt, ".", "PASS", f"AC={ac};AN={an}", "GT"]
                    stream.write(("\t".join(row + calls.split()) + "\n").encode())

            common = dict(chromosome=22, **RESOURCES)
            for mac, maf, positions in [(1, 0.0, list(expected)), (2, 0.30, [101, 103])]:
                with self.subTest(min_mac=mac, min_maf=maf):
                    prefix = self.generated_prefix(root, sample_list, min_mac=mac, min_maf=maf)
                    self.assertEqual(prefix, PREFIX + (".mac1.maf0" if mac == 1 else ".mac2.maf0.3"))
                    subset, plink = root / f"subset{mac}", root / f"plink{mac}"
                    subset.mkdir()
                    plink.mkdir()
                    result = self.run_task("SubsetPhasedVcf", root, subset, **common, vcf=vcf, sample_list=sample_list,
                                           min_mac=mac, min_maf=maf)
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    selected = subset / "chr22.selected.txt"
                    self.assertEqual(selected.read_text().splitlines(), retained)
                    self.assertNotIn("absent1", result.stdout + result.stderr)
                    qc = subset / "chr22.qc.tsv"
                    with qc.open() as stream:
                        counts, = csv.DictReader(stream, delimiter="\t")
                    wanted = dict(input_samples=5, requested_samples=7, selected_samples=4, dropped_samples=3,
                                  input_sites=10,
                                  original_biallelic=4, original_multiallelic=6, all_missing=1,
                                  monomorphic=2, two_alts_no_ref=1, remaining_multiallelic=1,
                                  recovered_biallelic=3, retained_sites=len(positions), non_sequence=0,
                                  retained_recovered=3 if mac == 1 else 2,
                                  below_mac=0 if mac == 1 else 2, below_maf=0 if mac == 1 else 1,
                                  missing_gt_retained=4 if mac == 1 else 1)
                    self.assertEqual({k: int(counts[k]) for k in wanted}, wanted)
                    result = self.run_task("MakePlink", root, plink, **common, sample_list=selected,
                                           vcf=subset / "chr22.subset.vcf.gz", qc=qc, output_prefix=prefix)
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    stem = f"{prefix}.chr22"
                    for suffix in ("pgen", "pvar", "psam", "log", "verified.tsv"):
                        self.assertTrue((plink / f"{stem}.{suffix}").is_file(), suffix)
                    result = self.run_command("MakePlink", root, plink,
                                              f"plink2 --pfile {stem} --export vcf id-paste=iid --out verify")
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    rows = [line.split() for line in (plink / "verify.vcf").read_text().splitlines()
                            if not line.startswith("##")]
                    self.assertEqual(rows[0][9:], retained)
                    self.assertEqual([int(row[1]) for row in rows[1:]], positions)
                    for row, pos in zip(rows[1:], positions, strict=True):
                        ref, alt, gt = expected[pos]
                        self.assertEqual(row[2:5], [f"chr22:{pos}_{ref}_{alt}", ref, alt])
                        calls = [s.split(":")[0] for s in row[9:]]
                        canonical = {"0/0": "0|0", "1/1": "1|1", "./.": ".|."}
                        self.assertEqual([canonical.get(g, g) for g in calls], gt.split())

    def write_vcf(self, path, rows, sample_ids=("S1", "S2", "drop")):
        header = (
            "##fileformat=VCFv4.2\n##contig=<ID=22>\n##contig=<ID=2>\n##contig=<ID=3>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
            '##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosage">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(sample_ids) + "\n"
        )
        path.write_text(header + "".join("\t".join(row.split()) + "\n" for row in rows))

    @unittest.skipUnless(SMOKE in ("native", "docker"), "Run the native or CI smoke test")
    def test_gcs_stream(self):
        import pysam

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            (root / "mock").mkdir()
            (root / "mock/sitecustomize.py").write_text(inspect.getsource(mock_gcs) + "\nmock_gcs()\n")
            src = root / "original.vcf"
            self.write_vcf(src, ["22 100 . A C,G . PASS . GT 0|2 2|0 0|1",
                                 "22 200 . C G . PASS . GT 1|0 .|. 1|1"])
            compressed = root / "original.vcf.bgz"
            with pysam.BGZFile(str(compressed), "wb") as f:
                f.write(src.read_bytes())
            samples = root / "sample ' $(touch BAD).txt"
            samples.write_text("S2\nabsent\nS1\n")
            uri = "gs://source-bucket/dir' $(touch BAD)/chr22.vcf.bgz"
            failures = {"denied": "HTTP 403", "checksum": "checksum mismatch", "wrong_range": "incorrect byte range",
                        "missing_eof": "Missing BGZF EOF marker", "invalid": "localization error",
                        "remote_ids": "localization error"}
            for case in ["local", "fallback", "resume", "composite", *failures]:
                with self.subTest(case=case):
                    work = root / case
                    work.mkdir()
                    inputs = dict(stream_vcf=uri, billing_project="test-project" if case == "resume" else "")
                    if case == "local":
                        inputs = dict(vcf=compressed)
                    if case == "fallback":
                        inputs = dict(stream_vcf=compressed)
                    if case == "invalid":
                        inputs = dict(stream_vcf="gs:///chr22.vcf.bgz")
                    result = self.run_task("SubsetPhasedVcf", root, work, chromosome=22,
                                           sample_list="gs://unlocalized/samples" if case == "remote_ids" else samples,
                                           **DEFAULTS, **inputs)
                    logs = result.stdout + result.stderr
                    self.assertNotIn("fake-test-token", logs)
                    if case in failures:
                        # The checksum case delivers a valid VCF before the producer reports failure.
                        self.assertIn(failures[case], logs)
                        self.assertNotEqual(result.returncode, 0, logs)
                        self.assertNotIn("completion_time=", result.stdout)
                        continue
                    self.assertEqual(result.returncode, 0, logs)
                    if case == "resume":
                        self.assertTrue((work / "resumed").exists(), logs)
                    if case == "local":
                        self.assertEqual((work / "chr22.selected.txt").read_text(), "S2\nS1\n")
                        continue
                    for filename in ("chr22.subset.vcf.gz", "chr22.selected.txt", "chr22.qc.tsv"):
                        self.assertEqual((work / filename).read_bytes(), (root / "local" / filename).read_bytes())

    @unittest.skipUnless(SMOKE in ("native", "docker"), "Run the native or CI smoke test")
    def test_format_and_multi_digit_indices(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            src = root / "vcf ' $(touch BAD).vcf"
            samples = root / "s ' $(touch BAD).txt"
            samples.write_text("S2\nS1\n")
            self.write_vcf(src, [
                "22 100 . A C,G,T,AA,AC,AG,AT,CA,CG,CT . PASS . GT 0|10 10|0 1/2",
                "22 101 . A C,G . PASS . GT:DS 0|2:2,0 2|2:0,0 1/2:0,0",
                "22 102 . A *,C . PASS . GT 0|2 2|0 0|1",
                "22 103 . A *,C . PASS . GT 0|1 1|0 0|2",
                "22 104 . A . . PASS . GT 0|0 0|0 0|0",
                "22 105 . A C,T . PASS . GT:DS 2|0:0,1 ./.:.,. 1|2:1,1",
            ])
            result = self.run_task("SubsetPhasedVcf", root, root, chromosome=22, vcf=src,
                                   sample_list=samples, **DEFAULTS)
            self.assertEqual(result.returncode, 0, result.stderr)
            with gzip.open(root / "chr22.subset.vcf.gz", "rt") as stream:
                rows = [r.split() for r in stream if not r.startswith("#")]
            self.assertEqual([(r[4], *r[8:]) for r in rows],
                             [("CT", "GT", "1|0", "0|1"), ("G", "GT", "1|1", "0|1"),
                              ("C", "GT", "1|0", "0|1"), ("T", "GT", ".|.", "1|0")])
            with (root / "chr22.qc.tsv").open() as f:
                row, = csv.DictReader(f, delimiter="\t")
            self.assertEqual([row[k] for k in ["original_no_alt", "non_sequence", "retained_recovered"]],
                             ["1", "1", "4"])
            self.assertEqual(row["dropped_samples"], "0")
            selected = root / "chr22.selected.txt"
            self.assertEqual(selected.read_text(), samples.read_text())
            prefix = self.generated_prefix(root, samples, output_prefix="RNA", include_thresholds_in_prefix=False)
            result = self.run_task("CollectQc", root, root, reports=[root / "chr22.qc.tsv"],
                                   selected_lists=[selected], sample_list=samples, output_prefix=prefix)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual((root / "RNA.phased_vcf.dropped_samples.tsv").read_text(), "chromosome\tsample_id\n")

    @unittest.skipUnless(SMOKE in ("native", "docker"), "Run the native or CI smoke test")
    def test_invalid_chromosome_genotypes_and_missing_samples(self):
        good = "22 101 . G A . PASS . GT 1|0 0|0 0|0"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            src = root / "study.vcf"
            samples = root / "ids.txt"
            for ids, records, reason in [
                ("S3\nS4", [good], "No requested sample IDs"),
                ("S1", [good.replace("22 ", "2 ")], "sorted"),
                ("S1", [good, good.replace("101", "99")], "sorted"),
                ("S1", [good.replace("1|0", "0/1")], "Unphased"),
                ("S1", [good.replace("1|0", ".|1")], "diploid"),
                ("S1", [good, good.replace("G A ", "G A,C ")], "Duplicate retained"),
                ("S2", [good], "No eligible"),
            ]:
                with self.subTest(reason=reason):
                    samples.write_text(ids + "\n")
                    self.write_vcf(src, records)
                    result = self.run_task("SubsetPhasedVcf", root, root, chromosome=22, vcf=src,
                                           sample_list=samples, **DEFAULTS)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn(reason, result.stderr)

    @unittest.skipUnless(SMOKE in ("native", "docker"), "Run the native or CI smoke test")
    def test_collect_qc(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            sample_list = root / "samples.txt"
            sample_list.write_text("S3\nX\nS2\nS1\n")
            reports, selected = [], []
            # The first two chromosomes have equal counts but different retained IDs.
            for c, ids in [(22, ("S1", "S2", "drop")), (2, ("S1", "S3", "drop")), (3, ("S1", "S2", "S3"))]:
                work = root / f"input ' $(touch BAD) {c}"
                work.mkdir()
                vcf = work / "variants.vcf"
                self.write_vcf(vcf, [f"{c} 1 . A C . PASS . GT 0|1 0|0 0|0",
                                     f"{c} 2 . A C,T . PASS . GT 0|2 0|0 0|0"], ids)
                result = self.run_task("SubsetPhasedVcf", root, work, chromosome=c, sample_list=sample_list,
                                       vcf=vcf, **DEFAULTS)
                self.assertEqual(result.returncode, 0, result.stderr)
                reports.append(work / f"chr{c}.qc.tsv")
                selected.append(work / f"chr{c}.selected.txt")
            prefix = self.generated_prefix(root, sample_list)
            inputs = dict(reports=reports, selected_lists=selected, sample_list=sample_list, output_prefix=prefix)
            result = self.run_task("CollectQc", root, root, **inputs)
            self.assertEqual(result.returncode, 0, result.stderr)
            with (root / f"{prefix}.phased_vcf.qc.tsv").open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual([r["chromosome"] for r in rows], ["22", "2", "3", "TOTAL"])
            self.assertEqual([r["selected_samples"] for r in rows], ["2", "2", "3", "1"])
            self.assertEqual([r["dropped_samples"] for r in rows], ["2", "2", "1", "3"])
            self.assertEqual([rows[-1][k] for k in ("requested_samples", "input_sites", "retained_sites",
                                                    "retained_recovered")], ["4", "6", "6", "3"])
            self.assertEqual((root / f"{prefix}.phased_vcf.dropped_samples.tsv").read_text().splitlines(), [
                "chromosome\tsample_id", "22\tS3", "22\tX", "2\tX", "2\tS2", "3\tX"])
            header, record = reports[0].read_text().splitlines()
            fields = record.split("\t")
            fields[header.split("\t").index("input_sites")] = "3"
            reports[0].write_text(header + "\n" + "\t".join(fields) + "\n")
            result = self.run_task("CollectQc", root, root, **inputs)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("QC categories", result.stderr)


if __name__ == "__main__":
    unittest.main()

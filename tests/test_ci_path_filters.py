"""Check which expensive CI jobs a changed file selects (positive globs only)."""
from fnmatch import fnmatchcase
from pathlib import Path
import unittest
import os
import subprocess
import tempfile

import yaml

ROOT = Path(__file__).resolve().parents[1]


class CiPathTests(unittest.TestCase):
    def setUp(self):
        self.workflows = [yaml.load(p.read_text(), Loader=yaml.BaseLoader)
                          for p in (ROOT / '.github/workflows').glob('*.yml')]

    def heavy_jobs(self, path, event):
        jobs = set()
        for workflow in self.workflows:
            if event not in workflow['on']:
                continue
            trigger = workflow['on'][event] or {}
            patterns = trigger.get('paths')
            if patterns is not None and not any(fnmatchcase(path, p) for p in patterns):
                continue
            for name, job in workflow['jobs'].items():
                if any('docker/build-push-action@' in step.get('uses', '') or
                       'docker build ' in step.get('run', '')
                       for step in job.get('steps', [])):
                    jobs.add(name)
        return jobs

    def test_changed_files_select_only_relevant_builds(self):
        cases = {
            'workflows/cell_type_specific_expression/deconvolution.wdl': set(),
            'workflows/cell_type_specific_expression/cibersortx_fractions.wdl': set(),
            'workflows/expression/rnaseqc2_aggregate_batched.wdl': set(),
            'docs/terra-file-paths.md': set(),
            'scripts/cell_type_specific_expression/estimation/run_hspe.R': set(),
            'scripts/common/MergeCovariates.R': set(),
            'scripts/expression/rnaseqc/merge_rnaseqc.py': set(),
            'rust/methylation_merge/src/main.rs': set(),
            'envs/CellTypeSpecificExpression/environment.yml': set(),
            'envs/PhenotypePCs/Dockerfile': set(),
            'envs/MethylationRust/Dockerfile': set(),
            'envs/RNASeQCAggregation/environment.yml': set(),
            'tests/cell_type_specific_expression/fixtures/hspe-e2e.inputs.json': set(),
            'tests/test_prepare_expression_sample_list.R': set(),
            'tests/test_prepare_methylation.R': set(),
            'tests/rnaseqc2_aggregation/smoke_container.py': set(),
            'tests/cell_type_specific_expression/test_reference_filter_wdl.py': set(),
            '.dockerignore': set(),
        }
        for event in ('push', 'pull_request'):
            for path, expected in cases.items():
                with self.subTest(event=event, path=path):
                    self.assertEqual(self.heavy_jobs(path, event), expected if event == 'pull_request' else set())

    def test_trans_ld_legacy_build_is_manual_task_release_owns_updates(self):
        for event in ('push', 'pull_request'):
            self.assertEqual(self.heavy_jobs('tools/trans_ld_regions/scripts/trans_ld_regions/ld.py', event), set())
            for path in ('workflows/genotype/trans_ld_regions.wdl', 'tests/trans_ld_regions/test_ld.py', 'tools/trans_ld_regions/Dockerfile', 'tools/trans_ld_regions/environment.yml'):
                self.assertEqual(self.heavy_jobs(path, event), set())

    def test_methbat_image_builds_only_for_its_runtime_files(self):
        for event in ('push', 'pull_request'):
            for name in ('Dockerfile', 'methbat_prepare_pileups.py', 'methbat_compare_methods.py',
                         'methbat_weighted_profile.cpp', 'methbat_cpg_mask.cpp',
                         'methbat_filter_variability.R'):
                with self.subTest(event=event, name=name):
                    self.assertEqual(self.heavy_jobs('tools/methbat/' + name, event),
                                     {'smoke_methbat_image'})
            for path in ('workflows/methylation/MethBat_jointseg_chromosome_subsets.wdl',
                         'tests/methylation/test_methbat_chromosome_subsets.py',
                         'workflows/methylation/MethBat_profile_chromosome.wdl',
                         'workflows/methylation/MethBat_aggregate_profiles.wdl',
                         'workflows/methylation/prepare_mQTL.wdl',
                         'tests/methylation/test_methbat_profile_segments.py',
                         'tests/methylation/test_methbat_shared_cpg_profile.py',
                         'tests/methylation/test_methbat_cpg_mask.py',
                         'tests/methylation/test_methbat_filter_variability.R'):
                self.assertEqual(self.heavy_jobs(path, event), set())

    def test_manual_dispatch_runs_all_builds(self):
        self.assertEqual(self.heavy_jobs('', 'workflow_dispatch'),
                         {'build_and_push', 'build_cell_type_specific_expression',
                          'build_methylation_rust', 'container', 'trans_ld_image'})

    def test_torino_factorization_image_builds_only_for_bundled_scripts(self):
        for event in ('push', 'pull_request'):
            for script in ('factorize.py', 'fit_gene.R'):
                self.assertEqual(self.heavy_jobs('tools/torino/' + script, event),
                                 {'smoke_torino_factorization_image'})
            for path in ('tools/torino/Dockerfile', 'tools/torino/README.md',
                         'tools/torino/pilot-packages.tsv', 'workflows/torino/factorization.wdl',
                         'tests/torino/smoke_factorization.py',
                         '.github/workflows/torino-factorization-image.yml'):
                self.assertEqual(self.heavy_jobs(path, event), set())

    def test_phaser_image_builds_only_for_bundled_scripts(self):
        for event in ('push', 'pull_request'):
            for script in ('local_inputs.py', 'run_phaser.py', 'select_genotypes.py'):
                self.assertEqual(self.heavy_jobs('tools/phaser/' + script, event),
                                 {'smoke_phaser_image'})
            for path in ('tools/phaser/Dockerfile', 'docs/phaser.md',
                         'workflows/expression/phaser.wdl', 'tests/phaser/smoke.py',
                         '.github/workflows/phaser-image.yml'):
                self.assertEqual(self.heavy_jobs(path, event), set())

    def test_pb_cpg_downsample_image_builds_only_for_its_runtime_files(self):
        for event in ('push', 'pull_request'):
            for name in ('Dockerfile', 'pb_cpg_downsample.py'):
                with self.subTest(event=event, name=name):
                    self.assertEqual(self.heavy_jobs('tools/pb_cpg_downsample/' + name, event),
                                     {'smoke_pb_cpg_downsample_image'})
            for path in ('workflows/methylation/PbCpgDownsample.wdl',
                         'workflows/methylation/README.md',
                         'tests/methylation/test_pb_cpg_downsample.py',
                         'tools/mitochondrial_cpg_coverage/run.py',
                         '.github/workflows/pb-cpg-downsample-image.yml'):
                with self.subTest(event=event, path=path):
                    self.assertEqual(self.heavy_jobs(path, event), set())

    def test_mitochondrial_coverage_image_builds_only_for_its_runtime_files(self):
        for event in ('push', 'pull_request'):
            for name in ('Dockerfile', 'analyze_cohort.py', 'scripts/plot_cohort.R'):
                with self.subTest(event=event, name=name):
                    self.assertEqual(self.heavy_jobs('tools/mitochondrial_cpg_coverage/' + name, event),
                                     {'smoke_mitochondrial_cpg_coverage_image'})
            self.assertEqual(self.heavy_jobs('tools/pb_cpg_downsample/cpg_calls.py', event),
                             {'smoke_pb_cpg_downsample_image', 'smoke_mitochondrial_cpg_coverage_image'})
            for path in ('workflows/methylation/PbCpgCoverageAnalysis.wdl',
                         'docs/mitochondrial-cpg-coverage.md',
                         'tests/methylation/test_mitochondrial_cohort_figures.py',
                         '.github/workflows/mitochondrial-cpg-coverage-image.yml'):
                with self.subTest(event=event, path=path):
                    self.assertEqual(self.heavy_jobs(path, event), set())


class ImagePublishTests(unittest.TestCase):
    def test_cpg_publisher_records_only_a_valid_digest_for_the_pushed_tag(self):
        path = ROOT / '.github/workflows/pb-cpg-downsample-image.yml'
        workflow = yaml.load(path.read_text(), Loader=yaml.BaseLoader)
        command = workflow['jobs']['publish_pb_cpg_downsample_image']['steps'][-1]['run']
        repository = 'ghcr.io/aou-multiomics-analysis/prepare_qtl'
        commit = 'c' * 40
        digest = 'sha256:' + 'a' * 64
        docker_stub = '''
docker() {
  case "$1" in
    load|tag) return 0 ;;
    push) [[ "$2" == "$EXPECTED_TAG" ]] ;;
    inspect) printf 'pb-cpg-downsample@%s\\n' "$MOCK_DIGEST" ;;
    buildx)
      [[ "$*" == "buildx imagetools inspect --format {{.Manifest.Digest}} $EXPECTED_TAG" ]] || return 2
      printf '%s\\n' "$MOCK_DIGEST"
      return "$MOCK_STATUS"
      ;;
    *) return 2 ;;
  esac
}
'''
        cases = [(digest, 0, True), ('', 0, False), ('sha256:abc', 0, False), (digest, 1, False)]
        with tempfile.TemporaryDirectory() as directory:
            summary = Path(directory) / 'summary.md'
            for response, status, valid in cases:
                with self.subTest(response=response, status=status):
                    summary.write_text('')
                    result = subprocess.run(
                        ['bash', '-c', docker_stub + command], capture_output=True, text=True,
                        env={**os.environ, 'RUNNER_TEMP': directory, 'GITHUB_STEP_SUMMARY': str(summary),
                             'GITHUB_REPOSITORY': 'AoU-Multiomics-Analysis/prepare_QTL', 'GITHUB_SHA': commit,
                             'EXPECTED_TAG': f'{repository}:pb-cpg-downsample-{commit}',
                             'MOCK_DIGEST': response, 'MOCK_STATUS': str(status)},
                    )
                    if valid:
                        self.assertEqual(result.returncode, 0, result.stderr)
                        self.assertEqual(summary.read_text(),
                                         f'CpG downsampling WDL image input: {repository}@{digest}\n')
                    else:
                        self.assertNotEqual(result.returncode, 0)
                        self.assertEqual(summary.read_text(), '')


class IntegrationSelectionTests(unittest.TestCase):
    def setUp(self):
        workflow = yaml.load(
            (ROOT / '.github/workflows/cell-type-specific-expression-ci.yml').read_text(),
            Loader=yaml.BaseLoader)
        self.steps = workflow['jobs']['smoke']['steps']

    def test_full_workflows_are_gated_and_r_tests_use_pinned_images(self):
        gated = {step['name'] for step in self.steps if 'if' in step
                 and step['if'] == "steps.integration.outputs.run == 'true'"}
        self.assertEqual(gated, {
            'Run full workflows and saved-model restart with pinned images',
        })
        commands = '\n'.join(step.get('run', '') for step in self.steps)
        self.assertNotIn('docker build', commands)
        self.assertNotIn(':test', commands)
        self.assertIn('docker pull "$CELL_IMAGE"', commands)
        self.assertIn('docker pull "$STANDARD_IMAGE"', commands)
        self.assertIn('PREPARE_EXPRESSION_SCRIPT=/workspace/scripts/expression/prepare/PrepareExpression.R', commands)
        self.assertIn('PREPARE_METHYLATION_SCRIPT=/workspace/scripts/methylation/PrepareMethylation.R', commands)
        for step in self.steps:
            if step.get('name', '').startswith(('Pull pinned', 'Run the cell-type-specific R suite',
                                               'Test pre-normalized', 'Test methylation')):
                self.assertNotIn('if', step)

    def test_real_selector(self):
        command = next(step['run'] for step in self.steps if step.get('id') == 'integration')
        with tempfile.TemporaryDirectory() as directory:
            repo = Path(directory)

            def git(*args):
                return subprocess.check_output(['git', '-C', directory, *args], text=True).strip()

            git('init', '-q')
            git('config', 'user.name', 'Test')
            git('config', 'user.email', 'test@example.invalid')

            def commit(path):
                target = repo / path
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_text('fixture')
                git('add', path)
                git('commit', '-qm', 'fixture')
                return git('rev-parse', 'HEAD')

            base = commit('README')
            cases = [
                ('tests/test_prepare_expression_sample_list.R', 'false'),
                ('tests/cell_type_specific_expression/testthat/test-fit.R', 'false'),
                ('.github/workflows/cell-type-specific-expression-ci.yml', 'false'),
                ('tests/cell_type_specific_expression/smoke/assert_qtl_outputs.R', 'true'),
                ('tests/cell_type_specific_expression/fixtures/input.json', 'true'),
                ('tests/cell_type_specific_expression/generate_reference_fixture.R', 'true'),
            ]

            def select(before, head, event='pull_request'):
                output = repo / 'job-output'
                output.write_text('')
                subprocess.run(['bash', '-c', command], cwd=repo, check=True,
                               env={**os.environ, 'BASE': before, 'HEAD': head,
                                    'EVENT': event, 'GITHUB_OUTPUT': str(output)},
                               capture_output=True, text=True)
                return output.read_text().strip()

            for path, expected in cases:
                with self.subTest(path=path):
                    git('checkout', '-q', '--detach', base)
                    head = commit(path)
                    self.assertEqual(select(base, head), f'run={expected}')
            # A later unrelated commit must not hide fixture changes in the PR.
            later = commit('docs/example.md')
            self.assertEqual(select(base, later), 'run=true')
            self.assertEqual(select('', '', 'workflow_dispatch'), 'run=true')
            self.assertEqual(select('f' * 40, later), 'run=true')


if __name__ == '__main__':
    unittest.main()

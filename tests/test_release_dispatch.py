"""Execute the actual metadata-only dispatcher with a fake GitHub transport."""
import json
from pathlib import Path
import subprocess
import unittest

import yaml

ROOT = Path(__file__).resolve().parents[1]
BOT = 'aou-prepare-qtl-release[bot]'


class DispatchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        flow_path = ROOT / '.github/workflows/image-release-dispatch.yml'
        cls.workflow = yaml.load(flow_path.read_text(), Loader=yaml.BaseLoader)

    def test_automatic_trigger_is_limited_to_bundled_source_pull_requests(self):
        events = self.workflow['on']
        self.assertEqual(set(events), {'pull_request'})
        trigger = events['pull_request']
        self.assertEqual(trigger['branches'], ['main'])
        self.assertIn('ready_for_review', trigger['types'])
        self.assertCountEqual(trigger['paths'], [
            'scripts/**',
            'rust/methylation_filter/src/**',
            'rust/methylation_merge/src/**',
            'tools/trans_ld_regions/scripts/**',
        ])

    def test_label_is_only_required_for_a_label_event(self):
        condition = self.workflow['jobs']['dispatch']['if']
        self.assertIn('!github.event.pull_request.draft', condition)
        self.assertIn('github.event.pull_request.head.repo.full_name == github.repository', condition)
        self.assertIn("(github.event.action != 'labeled' || github.event.label.name == 'release-ready')",
                      condition)
        self.assertNotIn('pull_request.labels', condition)

    def test_only_base_changes_dispatch_for_pr_edits(self):
        self.assertIn('edited', self.workflow['on']['pull_request']['types'])
        condition = self.workflow['jobs']['dispatch']['if']
        self.assertIn("(github.event.action != 'edited' || github.event.changes.base.ref.from != '')",
                      condition)

    def dispatch(self, *, action='synchronize', filename='workflows/example.wdl',
                 patch=None, author=BOT, parent='before', file_status='modified', additions=1):
        # Run the dispatcher step after GitHub accepts the event and job conditions.
        script = self.workflow['jobs']['dispatch']['steps'][0]['with']['script']
        if patch is None:
            patch = ('@@ -1 +1 @@\n- String downstream_docker_image = "ghcr.io/org/image@sha256:' +
                     'a' * 64 + '"\n+ String downstream_docker_image = "ghcr.io/org/image@sha256:' + 'b' * 64 + '"')
        case = {'script': script, 'context': {'repo': {'owner': 'org', 'repo': 'repo'},
                'payload': {'action': action, 'before': 'before', 'after': 'head',
                            'sender': {'login': author},
                            'pull_request': {'number': 42, 'head': {'sha': 'head'}}}},
                'commit': {'sha': 'head', 'author': {'login': author},
                           'commit': {'message': 'Pin published stage images'},
                           'parents': [{'sha': parent}],
                           'files': [{'filename': filename, 'status': file_status, 'patch': patch,
                                      'additions': additions, 'deletions': 1}]}}
        harness = r'''
const fs = require('fs');
const x = JSON.parse(fs.readFileSync(0, 'utf8'));
const sent = [];
const github = {rest: {repos: {getCommit: async () => ({data: x.commit})},
  actions: {createWorkflowDispatch: async input => sent.push(input)}}};
const core = {info: () => {}};
const AsyncFunction = Object.getPrototypeOf(async function(){}).constructor;
new AsyncFunction('github', 'context', 'core', 'process', x.script)(
  github, x.context, core, {env: {COMMIT_PINS: 'true'}}
).then(() => process.stdout.write(JSON.stringify(sent))).catch(e => {throw e});
'''
        result = subprocess.run(['node', '-e', harness], input=json.dumps(case),
                                text=True, capture_output=True, check=True)
        return json.loads(result.stdout)

    def test_app_pin_only_synchronization_does_not_dispatch(self):
        self.assertEqual(self.dispatch(), [])

    def test_source_edit_still_dispatches(self):
        self.assertEqual(self.dispatch(filename='scripts/tool.R', patch='@@\n-a\n+b'), [{
            'owner': 'org',
            'repo': 'repo',
            'workflow_id': 'image-release.yml',
            'ref': 'main',
            'inputs': {'pr': '42', 'expected_head': 'head', 'commit_pins': 'true'},
        }])

    def test_human_pin_commit_on_an_eligible_pr_still_dispatches(self):
        self.assertEqual(len(self.dispatch(author='contributor')), 1)

    def test_release_ready_label_can_retry_an_eligible_pr(self):
        self.assertEqual(len(self.dispatch(action='labeled')), 1)

    def test_multiple_pushed_commits_cannot_hide_source_changes(self):
        self.assertEqual(len(self.dispatch(parent='intermediate')), 1)

    def test_app_wdl_command_edit_does_not_use_pin_loop_guard(self):
        self.assertEqual(len(self.dispatch(patch='@@\n- Int cores = 1\n+ Int cores = 2')), 1)

    def test_incomplete_patch_and_renames_still_dispatch(self):
        self.assertEqual(len(self.dispatch(patch='')), 1)
        self.assertEqual(len(self.dispatch(file_status='renamed')), 1)

    def test_truncated_pin_patch_cannot_hide_other_changes(self):
        self.assertEqual(len(self.dispatch(additions=2)), 1)


if __name__ == '__main__':
    unittest.main()

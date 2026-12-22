from pathlib import Path
import sys
import unittest

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import review_gate  # noqa: E402


class ReviewGateContractTests(unittest.TestCase):
    def test_all_worker_steps_are_registered(self):
        expected = ['01', '02', '03', '04', '05', '10', '06', '07', '11', '08',
                    '09', '12', '16go', '16kegg', '16volcano', '16gsea', '13', '14', '15']
        self.assertEqual(list(review_gate.STEPS), expected)

    def test_no_worker_starts_without_sentinel(self):
        for step, (filename, _args, _label) in review_gate.STEPS.items():
            text = (SCRIPTS / filename).read_text(encoding='utf-8')
            self.assertTrue(
                'require_step' in text or 'RNA_REVIEW_STEP' in text,
                f'{step}: {filename} lacks an execution guard')

    def test_require_step_rejects_direct_call(self):
        with self.assertRaises(SystemExit):
            review_gate.require_step('01')

    def test_required_rejects_empty_file(self):
        with self.assertRaises(SystemExit):
            review_gate.required(REPO / 'synthetic-preview' / 'missing.txt')

    def test_remote_workflow_has_no_synthetic_approval_path(self):
        text = (REPO / 'workflow.py').read_text(encoding='utf-8')
        self.assertIn('A human must review interactively outside CI.', text)
        self.assertNotIn('CI synthetic fixture', text)


if __name__ == '__main__':
    unittest.main()

"""Synthetic evidence exercises scope and numerical-budget rejection."""
import copy
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from bounded_tail_validation import predictive_hash, require_bounded_validation
from collection_registry import BOUNDED


class BoundedEvidenceTest(unittest.TestCase):
    def fixture(self, root):
        model = dict(schema='gw241011-bounded-tail-suppression-v1', parent_fit={},
                     gate_model={}, tail_coefficients=[1., 2., 3.], offset_ILE_minus_parent=4.,
                     bounded_comparison_use_approved=True, population_use_approved=False,
                     pointwise_use_approved=False, rho_embedded_in_scalar_likelihood=False)
        canonical = hashlib.sha256(json.dumps(model, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
        row = dict(event='synthetic', analysis_id='synthetic', fit=dict(sha256='a' * 64), acceptance=dict(status=BOUNDED))
        artifact = dict(fit=model, upstream_model_sha256='b' * 64, model_canonical_sha256=canonical)
        report = dict(schema='public-bounded-tail-validation-v1', passed=True,
                      candidate_sha256='b' * 64, function_sha256=predictive_hash(model),
                      native_recovery=dict(passed=True, native_gate_max=0.), absolute_error_budget=.001,
                      expected_comparisons=['tail'], tail_comparisons=[dict(name='tail', check=dict(
                          passed=True, reference_log_ratio_upper=-12., fitted_log_ratio=-20.))],
                      population_sanity_transfer=dict(passed=True, scope='synthetic bounded scope'),
                      full_population_precision_approved=False)
        proof = dict(schema='bounded-tail-collection-validation-v1', status='pass', event='synthetic',
                     analysis_id='synthetic', fit_sha256='a' * 64, coordinates=['x'], model_canonical_sha256=canonical)
        return row, artifact, report, proof

    def check(self, root, row, artifact, report, proof):
        path = root / 'report.json'
        path.write_text(json.dumps(report))
        proof['bounded_validation'] = dict(path='report.json', sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        require_bounded_validation(root, row, artifact, proof, ('x',))

    def test_scoped_pass_and_rebound_misstatements(self):
        mutations = [
            ('valid', lambda row, artifact, report, proof: None, None),
            ('scope', lambda row, artifact, report, proof: row['acceptance'].update(status='accepted_for_declared_target'), 'explicit bounded'),
            ('budget', lambda row, artifact, report, proof: report['tail_comparisons'][0]['check'].update(fitted_log_ratio=-1.), 'exceeds budget'),
            ('coverage', lambda row, artifact, report, proof: report.update(tail_comparisons=[]), 'Incomplete declared'),
            ('native', lambda row, artifact, report, proof: report['native_recovery'].update(native_gate_max=.01), 'native recovery'),
            ('population', lambda row, artifact, report, proof: report['population_sanity_transfer'].update(passed=False), 'population sanity'),
            ('precision', lambda row, artifact, report, proof: report.update(full_population_precision_approved=True), 'full-population precision'),
        ]
        for name, mutate, error in mutations:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                row, artifact, report, proof = self.fixture(Path(tmp))
                mutate(row, artifact, report, proof)
                if error is None:
                    self.check(Path(tmp), row, artifact, report, proof)
                else:
                    with self.assertRaisesRegex(ValueError, error):
                        self.check(Path(tmp), row, artifact, report, proof)


if __name__ == '__main__':
    unittest.main()

"""Adversarial synthetic controls for suppression and unknown-domain handling."""
import copy
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
import bounded_tail_runtime as tail
import native_spin_base_redshift as base
from test_native_spin_base_redshift import synthetic_model


class BoundedRuntimeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = dict(
            schema=tail.SCHEMA, rho_embedded_in_scalar_likelihood=False,
            parent_fit=synthetic_model(), offset_ILE_minus_parent=7.,
            tail_coefficients=[40., 120., 60.],
            gate_model=dict(lower=[10., 0., -.99, np.log(.01)],
                            upper=[50., .8, .99, np.log(2.)],
                            source_mc=25., source_width=1., source_delta=.45,
                            delta_width=.08, equal_delta_cut=.2,
                            spin_rise=[0., .04], spin_fall=[.2, .3]))

    def test_suppression_and_population_integral_for_arbitrary_positive_weights(self):
        rng = np.random.default_rng(303)
        n = 4096
        z = np.exp(rng.uniform(np.log(.02), np.log(1.9), n))
        delta = rng.uniform(0., .79, n)
        x = np.column_stack([rng.uniform(11., 49., n) / (1 + z),
                             (1 - delta ** 2) / 4, rng.uniform(-.98, .98, n), z])
        parent = base.log_likelihood_x(x, self.model['parent_fit'])
        fitted = tail.log_likelihood_x(x, self.model)
        self.assertTrue(np.isfinite(fitted).all())
        self.assertTrue(np.all(fitted <= parent + 1e-12))
        # Arbitrary positive population weights inherit the pointwise upper bound.
        weights = rng.lognormal(0., 10., n)
        shift = parent.max()
        self.assertLessEqual(weights @ np.exp(fitted - shift), weights @ np.exp(parent - shift))
        np.testing.assert_allclose(tail.log_likelihood_x(x, self.model, raw=True), fitted + 7.)
        np.testing.assert_allclose(tail.log_likelihood_x(x.reshape(16, 256, 4), self.model),
                                   fitted.reshape(16, 256))
        self.assertEqual(tail.log_likelihood_x(x[0], self.model), fitted[0])

    def test_equal_mass_gate_and_native_zero_gate(self):
        x = np.array([[25., .25, -.1, .1], [25., .2, -.1, .1]])
        parent = base.log_likelihood_x(x, self.model['parent_fit'])
        # Equal-mass suppression remains active even outside the spin-local gate.
        self.assertAlmostEqual(tail.log_likelihood_x(x[0], self.model), parent[0] - 40.)
        self.assertEqual(tail.log_likelihood_x(x[1], self.model), parent[1])
        v = tail.chart(x)
        for spin in [0., .04, .2, .3]:
            v[:, 2] = spin
            g = tail.gates(v, self.model['gate_model'])
            self.assertTrue(np.isfinite(g).all())
            self.assertTrue(np.all((g >= 0) & (g <= 1)))

    def test_unknown_rows_never_silently_become_zero(self):
        good = np.array([25., .2, .05, .1])
        bad = [good * np.array([0., 1., 1., 1.]),
               [25., .250001, .05, .1], [25., 0., .05, .1],
               [25., .2, 1., .1], [25., .2, .05, 0.],
               [25., .2, .05, 3.], [100., .2, .05, .1]]
        for axis in range(4):
            for value in [np.nan, np.inf, -np.inf]:
                row = good.copy(); row[axis] = value; bad.append(row)
        for row in bad:
            with self.subTest(row=row):
                with self.assertRaisesRegex(ValueError, 'Unknown likelihood'):
                    tail.log_likelihood_x([good, row], self.model)
                result = tail.log_likelihood_x([good, row], self.model, strict=False)
                self.assertTrue(np.isfinite(result[0]))
                self.assertTrue(np.isnan(result[1]))

    def test_rejects_corrections_that_could_increase_likelihood(self):
        for coefficients in [[-1., 2., 3.], [1., np.nan, 3.], [1., np.inf, 3.], [1., 2.]]:
            model = copy.deepcopy(self.model)
            model['tail_coefficients'] = coefficients
            with self.assertRaisesRegex(ValueError, 'only suppress'):
                tail.log_likelihood_x([25., .2, .05, .1], model)


if __name__ == '__main__':
    unittest.main()

"""Protects: spin extrapolation and declared likelihood normalization.

Oracles: analytic prior volumes and distance-marginal identities.
"""

from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from spin_likelihood_calibration import (
    anchor_distance_shape, conditional_spin_rule, distance_grid_integral, evaluate_polynomial,
    fit_polynomial, log_native_prior_mass_9d, mass_prior_integral, normalized_log_integral,
    offset_diagnostic, uniform_aligned_spin_rule,
)


class CalibrationTest(unittest.TestCase):
    def test_native_prior_volume(self):
        bounds = dict(q_min=.25, q_max=1., m1_det_min=1., m1_det_max=2., spin_caps=[.7, .8])
        # Integral of m1*(1-q_min) over m1 in [1, 2].
        self.assertAlmostEqual(mass_prior_integral(bounds), 1.125)
        distance = dict(dl_min=2., dl_max=4., dl=[2., 3., 4.], log_pdf_dl=np.log([.5, 1/3, .25]))
        self.assertAlmostEqual(distance_grid_integral(distance), np.log(2.))
        expected = np.log(1.125*(4*np.pi)**2*.7*.8*np.log(2.))
        self.assertAlmostEqual(log_native_prior_mass_9d(bounds, distance), expected)

    def test_anchoring_enforces_direct_marginal_and_cancels_seed_offset(self):
        seed = np.array([[.1, -2.], [-1., 3.]])
        log_weights = np.log([.4, .6])
        direct = np.array([10., 20.])
        anchored = anchor_distance_shape(seed.T, seed, log_weights, direct).T
        np.testing.assert_allclose(normalized_log_integral(anchored, log_weights), direct)
        shifted = anchor_distance_shape(seed.T+125., seed+125., log_weights, direct).T
        np.testing.assert_allclose(anchored, shifted)
        np.testing.assert_allclose(anchored[:, 1]-anchored[:, 0], seed[:, 1]-seed[:, 0])

    def test_native_conditional_at_effective_spin_zero_has_both_spin_vectors(self):
        q, caps = .44, [.9, .8]
        points, weights = conditional_spin_rule(q/(1+q)**2, 0., caps,
                                                order=64, azimuth_samples=32, seed=7)
        np.testing.assert_allclose(points[:, 2]+q*points[:, 5], 0., atol=1e-15)
        self.assertTrue((np.linalg.norm(points[:, :3], axis=1) <= caps[0]).all())
        self.assertTrue((np.linalg.norm(points[:, 3:], axis=1) <= caps[1]).all())
        self.assertGreater(np.std(points[:, 0]), .01)
        np.testing.assert_allclose(normalized_log_integral(np.full(len(points), 3.), weights), 3.)

    def test_fixed_transverse_and_projected_use_distinct_measures(self):
        eta, caps = .25, [.9, .9]
        native, native_weights = conditional_spin_rule(eta, 0., caps,
                                                      order=96, azimuth_samples=32, seed=7)
        fixed, fixed_weights = uniform_aligned_spin_rule(eta, 0., caps, order=48)
        np.testing.assert_array_equal(fixed[:, [0, 1, 3, 4]], 0.)
        np.testing.assert_allclose(fixed[:, 2], -fixed[:, 5])
        native_moment = np.exp(normalized_log_integral(np.log(native[:, 2]**2), native_weights))
        fixed_moment = np.exp(normalized_log_integral(np.log(fixed[:, 2]**2), fixed_weights))
        self.assertAlmostEqual(native_moment, caps[0]**2/27, places=4)
        self.assertAlmostEqual(fixed_moment, caps[0]**2/3, places=10)

    def test_moderate_spin_quadratic_recovers_interior_limit(self):
        spin = np.r_[np.linspace(-.6, -.15, 15), np.linspace(.15, .5, 12)][:, None]
        y = 7. + 2*spin[:, 0] - 6*spin[:, 0]**2
        model = fit_polynomial(spin, y, np.ones(len(y)), degree=2, ridge=1e-9)
        points = np.array([[-.03], [0.], [.03]])
        expected = 7.+2*points[:, 0]-6*points[:, 0]**2
        np.testing.assert_allclose(evaluate_polynomial(points, model), expected, atol=1e-7)

    def test_train_offset_does_not_absorb_heldout_shape(self):
        train = np.array([True, True, False, False])
        holdout = ~train
        out = offset_diagnostic(np.array([3., 5., 9., 11.]), np.array([1., 3., 8., 8.]), train, holdout)
        self.assertEqual(out['add_to_candidate'], 2.)
        self.assertEqual(out['heldout_median_abs'], 1.)
        with self.assertRaises(ValueError):
            offset_diagnostic(np.zeros(4), np.zeros(4), train, train)

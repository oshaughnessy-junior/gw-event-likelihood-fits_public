from copy import deepcopy
import hashlib
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.special import logsumexp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from native_9d_extension import Native9DExtension
from native_9d_runtime import geometric_density_v4 as density
from native_9d_runtime import rf_density
from native_9d_runtime.distance_grids import distance_grid
from o4b_recovery import canonical_sha


class Native9DRuntimeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.archive = Native9DExtension(ROOT)

    def test_detector_mass_feature_controls_tilt_and_normalization(self):
        model = self.archive.artifact('GW190926_050336')['fit']
        self.assertEqual(model['mass_chart'], 'log_detector_chirp_mass')
        model['bounds']['distance'].update(distance_grid(model))
        drawn = density.draw_unconditioned(model, 512, 801)
        supported = density.support(drawn, model)
        self.assertGreater(supported.sum(), 0)
        self.assertGreater((~supported).sum(), 0)
        points = drawn[supported]
        source_mass = np.log(points[:, 0])
        detector_mass = source_mass + np.log1p(points[:, 8])
        subtree = dict(feature=[0, -2, -2], threshold=[0, 0, 0],
                       left=[1, -1, -1], right=[2, -1, -1], value=[0, 0.2, -0.3])
        threshold = float((source_mass[0] + detector_mass[0]) / 2)
        subtree['threshold'][0] = threshold
        base = dict(model, rf_correction=None)
        correction = dict(trees=[subtree], baseline_logodds=0., max_depth=1, learning_rate=1.)
        corrected = dict(model, rf_correction=correction)
        expected = np.where(detector_mass.astype(np.float32) <= threshold, 0.2, -0.3)
        self.assertEqual(expected[0], -0.3)
        np.testing.assert_array_equal(rf_density.logratio(points, corrected), expected)

        weights = np.exp(expected - logsumexp(expected))
        sampled, got_weights, audit = density.sample_importance(corrected, len(drawn), 801)
        np.testing.assert_array_equal(sampled, points)
        np.testing.assert_allclose(got_weights, weights)
        self.assertEqual(audit['physical_proposals'], len(points))
        self.assertAlmostEqual(audit['true_importance_ESS'], 1 / (weights @ weights))

        uncorrected = density.WrappedDensity(base).loglikelihood(drawn)
        evaluated = density.WrappedDensity(corrected).loglikelihood(drawn)
        np.testing.assert_allclose(evaluated[supported] - uncorrected[supported], expected)
        self.assertTrue(np.isneginf(evaluated[~supported]).all())

    def test_adaptive_retry_is_available_only_as_exploratory(self):
        event = 'GW230911_195324'
        self.assertEqual(self.archive.events[event]['availability'], 'exploratory_only')
        self.assertEqual(self.archive.artifact(event)['event'], event)
        with self.assertRaisesRegex(ValueError, 'Exploratory .* requires explicit access'):
            self.archive.restore_model(event, '.')

    def test_redshift_edges_preserve_likelihood_support(self):
        model = self.archive.artifact('GW190426_190642')['fit']
        model['bounds']['distance'].update(distance_grid(model))
        drawn = density.draw_unconditioned(model, 32, 338)
        sample = drawn[density.support(drawn, model)][0]
        lo, hi = model['z_min'], model['z_max']
        points = np.repeat(sample[None, :], 4, axis=0)
        points[:, 8] = [np.nextafter(lo, hi), np.nextafter(hi, lo), lo, hi]
        points[:, 0] *= (1 + sample[8]) / (1 + points[:, 8])
        np.testing.assert_array_equal(density.support(points, model), [True, True, False, False])
        log_likelihood = density.WrappedDensity(model).loglikelihood(points)
        self.assertTrue(np.isfinite(log_likelihood[:2]).all())
        self.assertTrue(np.isneginf(log_likelihood[2:]).all())

    @unittest.skipUnless(os.environ.get('NATIVE9D_EXTENSION_GRID_DIRECTORY'),
                         'requires the exact archived distance-prior companion')
    def test_restore_exact_archive_companion(self):
        directory = os.environ['NATIVE9D_EXTENSION_GRID_DIRECTORY']
        for event in self.archive.events:
            with self.subTest(event=event):
                self.archive.restore_model(event, directory, allow_exploratory=True)

    def test_restoration_checks_producer_hash_after_wrapper_rebinding(self):
        event = 'GW190926_050336'
        artifact = self.archive.artifact(event)
        grid = {'dl': [100., 200.], 'log_pdf_dl': [-5., -5.]}
        raw = (json.dumps(grid, indent=2, allow_nan=False) + '\n').encode('utf-8')
        artifact['distance_grid']['sha256'] = hashlib.sha256(raw).hexdigest()

        model = deepcopy(artifact['fit'])
        distance = model['bounds']['distance']
        cosmology = distance.pop('coordinate_cosmology')
        distance.update(grid, coordinate_cosmology=cosmology)
        artifact['upstream_model_canonical_sha256'] = canonical_sha(model)
        original = (json.dumps(model, indent=2, allow_nan=False) + '\n').encode('utf-8')
        artifact['upstream_fit_sha256'] = hashlib.sha256(original).hexdigest()

        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / artifact['distance_grid']['path']).write_bytes(raw)
            with patch.object(self.archive, 'artifact', side_effect=lambda _: deepcopy(artifact)):
                self.assertEqual(self.archive.restore_model(event, tmp), model)
                artifact['fit']['density']['means'][0][0] += 0.1
                model['density']['means'][0][0] += 0.1
                artifact['upstream_model_canonical_sha256'] = canonical_sha(model)
                with self.assertRaisesRegex(ValueError, 'differ from the validated model'):
                    self.archive.restore_model(event, tmp)

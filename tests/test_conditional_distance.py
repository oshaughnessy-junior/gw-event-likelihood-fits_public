"""Independent quadrature and analytic checks with generated mixture coefficients."""
import json
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.stats import multivariate_normal, norm

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
from check_public_data import coefficient_product
from conditional_distance import DistanceFactor, DistancePrior, predictors
from native_redshift_prior import common_cosmology


def arm(kind):
    base = dict(kind=kind, weights=[.65, .35])
    if kind == 'index':
        base.update(means=[[0., -.8], [1., .6]], covariance=[[[1., .3], [.3, .6]], [[2., -.4], [-.4, 1.2]]],
                    direction=[.2, -.6, .8, -.1], yloc=7., yscale=.6)
    else:
        base.update(means=[6.4, 7.5], sigma=[.22, .38], mass_scale=.7,
                    shift={'shared': [0., 0., 0.], 'inspiral': [5/6, 0., 0.],
                           'shift_q': [.3, -.4, .6, .7]}.get(kind, [.3, -.4, .6]),
                    slope=.4 if kind in ('width', 'gate') else 0.)
    return base


class DistanceFactorTests(unittest.TestCase):
    def test_public_data_scan_detects_nested_factor_records(self):
        for kind in ('shared','inspiral','shift','shift_q','width','gate','index'):
            self.assertTrue(coefficient_product({'fit': {'distance_arm': arm(kind)}}))
        self.assertFalse(coefficient_product({'kind': 'shared', 'scope': 'candidate'}))

    def test_physical_predictors(self):
        points = [[30, 15, .4, 0, .6, 0, .2, -.3], [30, 15, 0, .4, .6, -.2, 0, -.3]]
        expected = [np.log((30*15)**.6/45**.2), .3, np.hypot(.4, .25*.2)/1.5**2, .5]
        np.testing.assert_allclose(predictors(points), [expected]*2)
        with self.assertRaises(ValueError):
            predictors([15, 30, 0, 0, 0, 0, 0, 0])

    def test_source_time_prior_in_its_physical_measure(self):
        cosmology = common_cosmology()
        zl, zh = .08, .81
        dl, dh = cosmology.luminosity_distance([zl, zh]).value
        z = np.linspace(zl, zh, 21)[1:-1]
        d = cosmology.luminosity_distance(z).value
        for kind in ('common_source_time', 'common_comoving_volume'):
            prior = DistancePrior(kind, dl, dh)
            mass = quad(lambda value: np.exp(prior.logpdf(value)), dl, dh)[0]
            self.assertAlmostEqual(mass, 1., places=8)
            expected = cosmology.differential_comoving_volume(z).value
            if kind == 'common_source_time':
                expected /= (1+z)
            slope = (cosmology.luminosity_distance(z+1e-6).value
                     - cosmology.luminosity_distance(z-1e-6).value)/2e-6
            density = np.exp(prior.logpdf(d))*slope
            np.testing.assert_allclose(density/density[0], expected/expected[0], rtol=1e-8)

    def test_all_record_kinds_against_independent_formula(self):
        prior = DistancePrior('distance_squared', 450., 2000.)
        center = [3., 0., .1, .5]
        x = np.array([[4., .3, .2, .6], [2., -.1, .1, .9]])
        d = np.array([[700.], [1000.], [1800.]])
        for kind in ('shared', 'inspiral', 'shift', 'shift_q', 'gate', 'width', 'index'):
            with self.subTest(kind=kind):
                rec = json.loads(json.dumps(arm(kind)))
                factor = DistanceFactor(rec, center, prior, prior)
                result = np.exp(factor.log_factor(x, d) + prior.logpdf(d))*d
                for i, row in enumerate(x-center):
                    w = np.array(rec['weights'])
                    if kind == 'index':
                        index = row @ rec['direction']

                        def raw(y):
                            query = [index, (y-rec['yloc'])/rec['yscale']]
                            return sum(p*multivariate_normal.pdf(query, mu, cov) for p, mu, cov
                                       in zip(w, rec['means'], rec['covariance']))/rec['yscale']
                    else:
                        mu = np.array(rec['means']) + row[:len(rec['shift'])] @ rec['shift']
                        sigma = np.array(rec['sigma'])
                        score = np.clip(row[0]/rec['mass_scale'], -4, 4)
                        if kind == 'gate':
                            w *= np.exp(rec['slope']*score*(mu-mu.min())/np.ptp(mu))
                        if kind == 'width':
                            sigma *= np.exp(rec['slope']*score)

                        def raw(y):
                            return np.sum(w*norm.pdf(y, mu, sigma))
                    total = quad(raw, np.log(prior.lower), np.log(prior.upper))[0]
                    expected = [raw(np.log(v))/total for v in d.ravel()]
                    np.testing.assert_allclose(result[:, i], expected, rtol=1e-10)

    def test_prior_transport_and_marginal_constant(self):
        source = DistancePrior('distance_squared', 300., 3300.)
        target = DistancePrior('common_source_time', 550., 2100.)
        center = [3., 0., .1, .5]
        x = np.array([3.2, -.4, .2, .8])
        source_factor = DistanceFactor(arm('width'), center, source, source)
        factor = DistanceFactor(arm('width'), center, source, target)
        integral = quad(lambda d: np.exp(source_factor.log_factor(x, d) + target.logpdf(d)),
                        target.lower, target.upper)[0]
        d = np.geomspace(target.lower, target.upper, 101)
        expected = source_factor.log_factor(x, d) - np.log(integral)
        np.testing.assert_allclose(factor.log_factor(x, d, order=96), expected, atol=5e-7, rtol=0.)
        log_B = 7.21
        measured = quad(lambda y: np.exp(log_B + factor.log_factor(x, np.exp(y), order=96)
                                         + target.logpdf(np.exp(y))+y),
                        np.log(target.lower), np.log(target.upper))[0]
        self.assertAlmostEqual(np.log(measured), log_B, places=6)
        self.assertTrue(np.isneginf(factor.log_factor(x, [0., target.lower-1, target.upper+1])).all())
        with self.assertRaises(ValueError):
            DistanceFactor(arm('shift'), center, target, source)

    def test_remote_truncated_gaussian_and_invalid_coefficients(self):
        prior = DistancePrior('distance_squared', np.exp(6.), np.exp(6.5))
        model = arm('shared')
        model.update(weights=[1.], means=[0.], sigma=[.25])
        factor = DistanceFactor(model, [0.]*4, prior, prior)
        self.assertTrue(np.isfinite(factor.log_factor(np.zeros(4), np.exp(6.25))))
        for field, invalid in [('sigma', [0.]), ('weights', [.9]), ('means', [float('nan')])]:
            with self.assertRaises(ValueError):
                DistanceFactor(dict(model, **{field: invalid}), [0.]*4, prior, prior)

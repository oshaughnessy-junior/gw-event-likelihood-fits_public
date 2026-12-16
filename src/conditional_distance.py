"""Distance likelihood factors conditioned on detector-frame intrinsic parameters.

The fit is a Gaussian mixture in ln(d_L/Mpc). The returned likelihood factor
has unit expectation under the specified, normalized target distance prior.
Its product with an intrinsic marginal inherits the marginal's event constant.
"""

from dataclasses import dataclass
from functools import cached_property, lru_cache

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator
from scipy.special import log_ndtr, logsumexp, roots_legendre
from scipy.stats import truncnorm

from native_redshift_prior import common_cosmology, dlprime


@dataclass(frozen=True)
class DistancePrior:
    """Density in Mpc^-1 on a fixed distance interval, conditional on the run."""

    kind: str
    lower: float
    upper: float

    def __post_init__(self):
        if self.kind not in ('distance_squared', 'common_source_time', 'common_comoving_volume'):
            raise ValueError('Unknown distance prior')
        if not np.all(np.isfinite([self.lower, self.upper])) or not 0 < self.lower < self.upper:
            raise ValueError('Expected finite positive, ordered distance bounds in Mpc')

    @cached_property
    def _cosmology_table(self):
        cosmology = common_cosmology()
        ztop = 1.
        while cosmology.luminosity_distance(ztop).value < self.upper:
            ztop *= 2
        z = np.expm1(np.linspace(0., np.log1p(ztop), 4097))
        distance = cosmology.luminosity_distance(z).value
        inverse = PchipInterpolator(distance, z)
        zlo, zhi = inverse([self.lower, self.upper])
        source_time = self.kind == 'common_source_time'

        def measure(redshift):
            volume = cosmology.differential_comoving_volume(redshift).value
            return volume / (1 + redshift) if source_time else volume

        norm = quad(measure, zlo, zhi, epsabs=0., epsrel=1e-10)[0]
        log_d = np.linspace(np.log(self.lower), np.log(self.upper), 4097)
        z = inverse(np.clip(np.exp(log_d), self.lower, self.upper))
        log_density = np.log(cosmology.differential_comoving_volume(z).value) - np.log(dlprime(z, cosmology))
        if source_time:
            log_density -= np.log1p(z)
        return PchipInterpolator(log_d, log_density - np.log(norm), extrapolate=False)

    def logpdf(self, distance):
        distance = np.asarray(distance, dtype=float)
        inside = (distance >= self.lower) & (distance <= self.upper)
        result = np.full(distance.shape, -np.inf)
        if np.any(inside):
            d = distance[inside]
            if self.kind == 'distance_squared':
                result[inside] = np.log(3.) + 2*np.log(d) - np.log(self.upper**3 - self.lower**3)
            else:
                result[inside] = self._cosmology_table(np.log(d))
        return result


def predictors(intrinsic):
    """Uncentered [ln Mc_det, chi_eff, geometric4 radius, q] for m1,m2,s1xyz,s2xyz."""
    points = np.asarray(intrinsic, dtype=float)
    if points.ndim < 1 or points.shape[-1] != 8 or not np.isfinite(points).all():
        raise ValueError('Expected finite detector-frame masses and two Cartesian spin vectors')
    m1, m2 = points[..., 0], points[..., 1]
    spin1, spin2 = points[..., 2:5], points[..., 5:8]
    if (np.any(m2 <= 0) or np.any(m1 < m2) or np.any(np.linalg.norm(spin1, axis=-1) > 1)
            or np.any(np.linalg.norm(spin2, axis=-1) > 1)):
        raise ValueError('Expected positive ordered detector masses and physical spins')
    q = m2/m1
    log_mc = np.log(m1) + .6*np.log(q) - .2*np.log1p(q)
    chi = (spin1[..., 2] + q*spin2[..., 2])/(1+q)
    transverse = (spin1[..., :2] + q[..., None]**2*spin2[..., :2])/(1+q[..., None])**2
    return np.stack((log_mc, chi, np.linalg.norm(transverse, axis=-1), q), axis=-1)


def _array(value, name, shape):
    array = np.array(value, dtype=float, copy=True)
    if array.shape != shape or not np.isfinite(array).all():
        raise ValueError('Invalid ' + name)
    return array


def _interval_mass(lo, hi):
    # Reflect on the positive half line to avoid subtracting two CDFs near one.
    left = np.where(lo > 0, -hi, lo)
    right = np.where(lo > 0, -lo, hi)
    log_big = log_ndtr(right)
    return log_big + np.log(-np.expm1(log_ndtr(left) - log_big))


@lru_cache(maxsize=8)
def _quadrature(order):
    if not isinstance(order, int) or order < 2:
        raise ValueError('Quadrature order must be an integer of at least two')
    nodes, weights = roots_legendre(order)
    return (1+nodes)/2, np.log(weights/2)


class DistanceFactor:
    """Portable reader of the cohort's selected distance arm and training center."""

    def __init__(self, arm, predictor_center, source_prior, target_prior):
        if target_prior.lower < source_prior.lower or target_prior.upper > source_prior.upper:
            raise ValueError('Target distance support extends outside the training support')
        self.source_prior = source_prior
        self.target_prior = target_prior
        self.center = _array(predictor_center, 'predictor center', (4,))
        self.kind = arm['kind']
        weights = np.array(arm['weights'], dtype=float)
        if (weights.ndim != 1 or not len(weights) or not np.isfinite(weights).all()
                or np.any(weights <= 0) or not np.isclose(weights.sum(), 1., rtol=0., atol=1e-10)):
            raise ValueError('Expected positive normalized component weights')
        self.log_weights = np.log(weights)
        k = len(weights)
        if self.kind == 'index':
            self.means = _array(arm['means'], 'index means', (k, 2))
            self.cov = _array(arm['covariance'], 'index covariance', (k, 2, 2))
            if not np.allclose(self.cov, self.cov.swapaxes(1, 2), rtol=1e-12, atol=1e-15):
                raise ValueError('Index covariance must be symmetric')
            self.cholesky = np.linalg.cholesky(self.cov)
            self.direction = _array(arm['direction'], 'index direction', (4,))
            self.yloc = float(_array(arm['yloc'], 'distance center', ()))
            self.yscale = float(_array(arm['yscale'], 'distance scale', ()))
            if self.yscale <= 0:
                raise ValueError('Distance scale must be positive')
        else:
            if self.kind not in ('shared', 'inspiral', 'shift', 'shift_q', 'width', 'gate'):
                raise ValueError('Unsupported conditional mixture kind')
            self.means = _array(arm['means'], 'distance means', (k,))
            self.sigma = _array(arm['sigma'], 'distance widths', (k,))
            self.shift = _array(arm['shift'], 'location shift', (4 if self.kind == 'shift_q' else 3,))
            self.mass_scale = float(_array(arm['mass_scale'], 'mass scale', ()))
            self.slope = float(_array(arm['slope'], 'shape slope', ()))
            if self.kind in ('shared', 'inspiral'):
                expected = [5/6 if self.kind == 'inspiral' else 0., 0., 0.]
                if not np.array_equal(self.shift, expected):
                    raise ValueError('Location shift differs from the named fixed arm')
            if self.kind not in ('width', 'gate') and self.slope != 0:
                raise ValueError('Unexpected shape slope for a location-only arm')
            if np.any(self.sigma <= 0) or self.mass_scale <= 0:
                raise ValueError('Mixture widths and mass scale must be positive')

    def _components(self, x):
        if self.kind == 'index':
            delta = (x @ self.direction)[:, None] - self.means[:, 0]
            var = self.cov[:, 0, 0]
            mean = self.yloc + self.yscale*(self.means[:, 1] + delta*self.cov[:, 1, 0]/var)
            sigma = self.yscale*self.cholesky[:, 1, 1]
            log_weight = self.log_weights - .5*(delta**2/var + np.log(var))
        else:
            mean = self.means + (x[:, :len(self.shift)] @ self.shift)[:, None]
            sigma = self.sigma
            log_weight = self.log_weights
            score = np.clip(x[:, 0]/self.mass_scale, -4., 4.)[:, None]
            if self.kind == 'width':
                sigma = sigma*np.exp(self.slope*score)
            if self.kind == 'gate':
                rank = (self.means - np.average(self.means, weights=np.exp(self.log_weights)))
                rank /= max(np.ptp(self.means), np.finfo(float).eps)
                log_weight = self.log_weights + self.slope*score*rank
        # The same unnormalized log weights appear in both numerator and denominator.
        return mean, sigma, log_weight

    def _log_norm(self, mean, sigma, log_weight, order):
        source, target = self.source_prior, self.target_prior
        lo = (np.log(target.lower)-mean)/sigma
        hi = (np.log(target.upper)-mean)/sigma
        mass = log_weight + _interval_mass(lo, hi)
        if source != target:
            nodes, log_weights = _quadrature(order)
            # Inverse CDF within each truncated component resolves narrow peaks.
            z = truncnorm.ppf(nodes, lo[..., None], hi[..., None])
            distances = np.clip(np.exp(mean[..., None] + sigma[..., None]*z), target.lower, target.upper)
            ratio = target.logpdf(distances) - source.logpdf(distances)
            mass = mass + logsumexp(ratio + log_weights, axis=-1)
        return logsumexp(mass, axis=-1)

    def log_factor(self, features, distance, *, order=48):
        """Evaluate f_source(d|x)/p_source(d|x), normalized under p_target(d|x).

        Pass uncentered predictors and d_L in Mpc with broadcastable leading
        dimensions. Repeated intrinsic points share the transport integral.
        """
        features = np.asarray(features, dtype=float)
        if features.ndim < 1 or features.shape[-1] != 4 or not np.isfinite(features).all():
            raise ValueError('Expected finite distance predictors with four columns')
        distance = np.asarray(distance, dtype=float)
        shape = np.broadcast_shapes(features.shape[:-1], distance.shape)
        features = np.broadcast_to(features, shape+(4,)).reshape(-1, 4)
        d = np.broadcast_to(distance, shape).ravel()
        inside = (d >= self.target_prior.lower) & (d <= self.target_prior.upper)
        result = np.full(d.shape, -np.inf)
        if np.any(inside):
            y = np.log(d[inside])
            centered = features[inside]-self.center
            if self.source_prior == self.target_prior:
                mean, sigma, log_weight = self._components(centered)
                log_norm = self._log_norm(mean, sigma, log_weight, order)
            else:
                unique, inverse = np.unique(centered, axis=0, return_inverse=True)
                log_norm_unique = np.empty(len(unique))
                for start in range(0, len(unique), 512):
                    batch = slice(start, start+512)
                    log_norm_unique[batch] = self._log_norm(*self._components(unique[batch]), order)
                log_norm = log_norm_unique[inverse.reshape(-1)]
                mean, sigma, log_weight = self._components(centered)
            dev = (y[:, None]-mean)/sigma
            log_mixture = logsumexp(log_weight - np.log(sigma) - .5*dev**2, axis=-1) - .5*np.log(2*np.pi)
            result[inside] = log_mixture - y - self.source_prior.logpdf(d[inside]) - log_norm
        return result.reshape(shape)

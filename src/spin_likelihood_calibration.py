"""Smooth direct likelihood fits and normalization under declared measures."""

import numpy as np
from scipy.integrate import quad
from scipy.special import logsumexp


def normalized_log_integral(log_likelihood, log_measure_weights, *, axis=-1):
    """Integrate against a normalized discrete conditional or integration rule."""
    log_likelihood, log_measure_weights = np.broadcast_arrays(log_likelihood, log_measure_weights)
    if (np.isposinf(log_likelihood).any() or np.isnan(log_likelihood).any()
            or np.isnan(log_measure_weights).any() or np.isposinf(log_measure_weights).any()):
        raise ValueError('Invalid log likelihood or measure weights')
    normalization = logsumexp(log_measure_weights, axis=axis)
    if not np.isfinite(normalization).all():
        raise ValueError('Conditional measure must have positive finite mass')
    return logsumexp(log_likelihood + log_measure_weights, axis=axis) - normalization


def mass_prior_integral(bounds):
    """Integral of the unit detector-component-mass density over its ordered bounds."""
    limits = (('mc_det', lambda g, q: 1), ('m1_det', lambda g, q: g),
              ('m2_det', lambda g, q: g*q), ('mtotal_det', lambda g, q: g*(1+q)))

    def area(q):
        factor = (1+q)**.2 / q**.6
        lower, upper = 0., np.inf
        for name, conversion in limits:
            scale = conversion(factor, q)
            lo, hi = bounds.get(name+'_min'), bounds.get(name+'_max')
            if lo is not None:
                lower = max(lower, lo/scale)
            if hi is not None:
                upper = min(upper, hi/scale)
        return .5 * factor**2 * max(0., upper**2-lower**2)

    low, high = bounds['q_min'], min(1., bounds['q_max'])
    if not 0 < low < high:
        raise ValueError('Invalid mass-ratio bounds')
    integral, _ = quad(area, low, high, epsrel=1e-8, limit=4096)
    if not 0 < integral < np.inf:
        raise ValueError('Native mass support must have finite positive area')
    return integral


def distance_grid_integral(distance):
    """Integrate the archived log-density interpolated in log distance."""
    edges = np.asarray(distance['dl'], dtype=float)
    log_values = np.asarray(distance['log_pdf_dl'], dtype=float)
    lo, hi = distance['dl_min'], distance['dl_max']
    if not 0 < lo < hi or not np.all(np.diff(edges) > 0) or not np.isfinite(log_values).all():
        raise ValueError('Invalid distance grid')
    log_x = np.log(np.r_[lo, edges[(edges > lo) & (edges < hi)], hi])
    log_y = np.interp(log_x, np.log(edges), log_values)
    widths = np.diff(log_x)
    delta = np.diff(log_x+log_y)
    with np.errstate(invalid='ignore', divide='ignore'):
        exprel = np.where(delta == 0, 1, np.expm1(delta)/delta)
    return float(np.sum(np.exp(log_x[:-1]+log_y[:-1]) * widths * exprel))


def log_native_prior_mass_9d(bounds, distance):
    """Log integral of the unnormalized native density used by Geometric4."""
    spin_caps = np.asarray(bounds['spin_caps'], dtype=float)
    if spin_caps.shape != (2,) or not np.isfinite(spin_caps).all() or (spin_caps <= 0).any():
        raise ValueError('Both spin caps must be finite and positive')
    return (np.log(mass_prior_integral(bounds)) + np.log(4*np.pi*spin_caps).sum()
            + np.log(distance_grid_integral(distance)))


def _features(points, center, scale, degree):
    x = (points-center)/scale
    columns = [np.ones(len(x)), *x.T]
    if degree == 2:
        i, j = np.triu_indices(x.shape[1])
        columns.extend((x[:, i]*x[:, j]).T)
    return np.column_stack(columns)


def evaluate_polynomial(points, model):
    """Evaluate the signed Cartesian chart, including its interior spin origin."""
    return _features(np.asarray(points), model['center'], model['scale'], model['degree']) @ model['coefficients']


def fit_polynomial(points, y, sigma, *, degree, ridge):
    """Weighted ridge fit with an unpenalized event offset."""
    points, y, sigma = map(np.asarray, (points, y, sigma))
    if degree not in {1, 2} or not ridge > 0:
        raise ValueError('Use a linear or quadratic chart and positive regularization')
    if (points.ndim != 2 or y.shape != (len(points),) or sigma.shape != y.shape
            or not np.isfinite(points).all() or not np.isfinite(y).all()
            or not np.isfinite(sigma).all() or (sigma <= 0).any()):
        raise ValueError('Invalid direct likelihood points or errors')
    median = np.median(points, axis=0)
    spread = (np.quantile(points, .84, axis=0) - np.quantile(points, .16, axis=0))/2
    spread = np.where(spread > 0, spread, 1.)
    design = _features(points, median, spread, degree)
    weights = 1/sigma**2
    weights /= weights.sum()
    penalty = np.eye(design.shape[1])*ridge
    penalty[0, 0] = 0
    coefficients = np.linalg.solve((design.T*weights)@design + penalty, design.T@(weights*y))
    return dict(center=median.tolist(), scale=spread.tolist(), coefficients=coefficients.tolist(), degree=degree)


def offset_diagnostic(reference, candidate, train, holdout):
    """Align additive constants using shared training evaluations."""
    reference, candidate, train, holdout = map(np.asarray, (reference, candidate, train, holdout))
    if (reference.ndim != 1 or candidate.shape != reference.shape or train.shape != reference.shape
            or holdout.shape != train.shape or train.dtype != bool or holdout.dtype != bool
            or (train & holdout).any() or not train.any() or not holdout.any()
            or not np.isfinite(reference[train | holdout]).all()
            or not np.isfinite(candidate[train | holdout]).all()):
        raise ValueError('Use finite shared points in disjoint nonempty splits')
    offset = float(np.median(reference[train] - candidate[train]))
    residual = candidate[holdout] + offset - reference[holdout]
    return dict(add_to_candidate=offset, heldout_count=len(residual),
                heldout_bias=float(np.median(residual)),
                heldout_median_abs=float(np.median(abs(residual))),
                heldout_p90_abs=float(np.quantile(abs(residual), .9)))


def _conditional_interval(eta, chi_eff, caps):
    if (not 0 < eta <= .25 or not np.isfinite(chi_eff)
            or np.shape(caps) != (2,) or not np.all(np.isfinite(caps)) or not min(caps) > 0):
        raise ValueError('Invalid mass ratio, effective spin or caps')
    delta = np.sqrt(1-4*eta)
    q = (1-delta)/(1+delta)
    total = (1+q)*chi_eff
    cap1, cap2 = caps
    lower, upper = max(-cap1, total-q*cap2), min(cap1, total+q*cap2)
    if not lower < upper:
        raise ValueError('Empty conditional spin prior')
    return q, total, lower, upper


def uniform_aligned_spin_rule(eta, chi_eff, caps, *, order):
    """Restrict transverse spins to zero with uniform signed secondary split."""
    from scipy.special import roots_legendre

    q, total, lower, upper = _conditional_interval(eta, chi_eff, caps)
    first, weights = roots_legendre(order)
    first = (lower+upper)/2 + (upper-lower)*first/2
    spin = np.zeros((len(first), 6))
    spin[:, 2] = first
    spin[:, 5] = (total-first)/q
    # The affine s1z-to-s2z transformation preserves normalized uniformity.
    return spin, np.log(weights)


def conditional_spin_rule(eta, chi_eff, caps, *, order, azimuth_samples, seed):
    """Quadrature and scrambled draws from p(s1,s2 | eta,chi_eff).

    The input prior uses independent isotropic uniform spin magnitudes.
    Return Cartesian vectors and log weights, normalized by the caller.
    """
    from scipy.special import roots_legendre
    from scipy.stats import qmc

    q, total, lower, upper = _conditional_interval(eta, chi_eff, caps)
    if order < 2 or azimuth_samples < 2 or azimuth_samples & (azimuth_samples-1):
        raise ValueError('Invalid quadrature size')
    nodes, weights = roots_legendre(order)
    cuts = sorted({lower, upper, np.clip(0., lower, upper), np.clip(total, lower, upper)})
    first = np.concatenate([(a+b)/2+(b-a)*nodes/2 for a, b in zip(cuts[:-1], cuts[1:])])
    widths = np.concatenate([(b-a)*weights/2 for a, b in zip(cuts[:-1], cuts[1:])])
    aligned = np.column_stack([first, (total-first)/q])
    logs = np.log(np.asarray(caps)/abs(aligned))
    measure = widths * logs[:, 0]*logs[:, 1]
    # Each node has its own translated low-discrepancy design.
    unit = qmc.Sobol(4, scramble=True, seed=seed).random_base2(int(np.log2(azimuth_samples)))
    shift = np.random.default_rng(seed+1).random((len(aligned), 1, 4))
    unit = (unit[None]+shift) % 1.
    spin = []
    for body in (0, 1):
        z = aligned[:, body, None]
        rho = abs(z)*np.sqrt(np.expm1(2*unit[:, :, 2*body]*logs[:, body, None]))
        az = 2*np.pi*unit[:, :, 2*body+1]
        spin.extend((rho*np.cos(az), rho*np.sin(az), np.broadcast_to(z, rho.shape)))
    return np.stack(spin, axis=-1).reshape(-1, 6), np.log(np.repeat(measure, azimuth_samples))


def anchor_distance_shape(log_seed, log_seed_rule, log_distance_weights, log_ile_marginal):
    """Set the distance-marginalized likelihood while retaining the seed's shape."""
    log_integral = normalized_log_integral(log_seed_rule, log_distance_weights)
    if not np.isfinite(log_integral).all():
        raise ValueError('The seed has no resolved likelihood on the declared distance rule')
    return log_seed + log_ile_marginal - log_integral

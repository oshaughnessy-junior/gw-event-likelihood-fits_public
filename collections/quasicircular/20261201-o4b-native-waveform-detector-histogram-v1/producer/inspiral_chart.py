"""Detector-frame alternate fit charts over the Geometric4 physical measure."""

import numpy as np
from scipy.special import expit


def coordinates(chart, base, physical, model, pn):
    y = base.copy()
    if chart == 'detector':
        y[:, 0] += np.log1p(physical[:, 8])
    if chart == 'mu':
        eta = physical[:, 1]
        q = 2 * eta / (1 - 2 * eta + np.sqrt(1 - 4 * eta))
        mass = physical[:, 0] * (1 + physical[:, 8])
        y[:, 0], y[:, 2], _ = pn.Mcqchi1chi2Tomu1mu2mu3(
            mass, q, physical[:, 4], physical[:, 7])
    return y


def invert(chart, values, model, pn):
    y = values.copy()
    redshift = model['z_min'] + (model['z_max'] - model['z_min']) * expit(y[:, 8])
    valid = np.isfinite(y).all(axis=1)
    if chart == 'detector':
        y[:, 0] -= np.log1p(redshift)
    if chart == 'mu':
        b = model['bounds']
        q = b['q_min'] + (b['q_max'] - b['q_min']) * expit(y[:, 1])
        eta = pn.qToeta(q)
        secondary = b['spin_caps'][1] * np.tanh(y[:, 3])
        target = y[:, 0] - pn.U[0, 2] / pn.U[1, 2] * y[:, 2]
        lower, upper = np.full(len(y), .01), np.full(len(y), 10000.)
        valid &= (target <= pn._cancel_psi3(lower, eta)) & (target >= pn._cancel_psi3(upper, eta))
        for _ in range(48):
            midpoint = np.sqrt(lower * upper)
            step = pn._cancel_psi3(midpoint, eta) > target
            lower = np.where(step, midpoint, lower)
            upper = np.where(step, upper, midpoint)
        mass = np.sqrt(lower * upper)
        primary = pn.mu2Mcetachi2Tochi1(y[:, 2], mass, eta, secondary) / b['spin_caps'][0]
        valid &= np.abs(primary) < 1
        y[:, 0] = np.log(mass / (1 + redshift))
        y[:, 2] = np.arctanh(np.where(valid, primary, 0))
    return y, valid


def mu_log_jacobian(physical, model, pn):
    eta = physical[:, 1]
    q = 2 * eta / (1 - 2 * eta + np.sqrt(1 - 4 * eta))
    mass = physical[:, 0] * (1 + physical[:, 8])
    cap = model['bounds']['spin_caps'][0]
    primary_derivative = cap * (1 - (physical[:, 4] / cap) ** 2)
    u = pn.U
    a = u[0, 0] - u[0, 2] / u[1, 2] * u[1, 0]
    b = u[0, 1] - u[0, 2] / u[1, 2] * u[1, 1]
    cancellation_derivative = -(5/3) * a * pn.psi0(mass) - b * pn.psi2(mass, eta)
    spin_derivative = pn.psi3(mass, q, 1., 0.) - pn.psi3(mass, q, 0., 0.)
    return np.log(np.abs(u[1, 2] * cancellation_derivative * spin_derivative * primary_derivative))


def configure(density, pn, default='source'):
    """Install explicit chart dispatch while leaving the native-prior evaluator intact."""
    base_forward = density.forward
    base_inverse = density.inverse
    base_jacobian = density.log_jacobian

    def forward(x, model):
        return coordinates(model.get('inspiral_chart', default), base_forward(x, model), x, model, pn)

    def inverse(y, model):
        values, valid = invert(model.get('inspiral_chart', default), y, model, pn)
        physical = np.full(y.shape, np.nan)
        physical[valid] = base_inverse(values[valid], model)
        return physical

    def log_jacobian(x, model):
        # The base evaluator uses only the unchanged transverse log-radius.
        value = base_jacobian(x, model)
        if model.get('inspiral_chart', default) == 'mu':
            value = value + mu_log_jacobian(x, model, pn)
        return value

    density.forward = forward
    density.inverse = inverse
    density.log_jacobian = log_jacobian

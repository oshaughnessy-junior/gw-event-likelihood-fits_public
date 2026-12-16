"""Bounded density-ratio correction using continuous physical-coordinate pairs."""

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import csr_matrix
from scipy.special import logsumexp

from conditional import PAIRS, group_ess, observables


def knots(values, weights):
    order = np.argsort(values)
    cdf = np.cumsum(weights[order]) / weights.sum()
    return np.unique(np.interp([.005, .085, .25, .5, .75, .915, .995], cdf, values[order]))


def axis_terms(values, edges):
    if len(edges) == 1:
        zeros = np.zeros(len(values), dtype=int)
        return ((zeros, np.ones(len(values))), (zeros, np.zeros(len(values))))
    lower = np.clip(np.searchsorted(edges, values, side='right') - 1, 0, len(edges) - 2)
    fraction = np.clip((values - edges[lower]) / (edges[lower + 1] - edges[lower]), 0., 1.)
    return ((lower, 1. - fraction), (lower + 1, fraction))


def blocks(values, pairs):
    for pair in pairs:
        left, right = pair['features']
        knots_left, knots_right = (np.asarray(knots) for knots in pair['knots'])
        left_terms = axis_terms(values[left], knots_left)
        right_terms = axis_terms(values[right], knots_right)
        width = len(knots_right)
        yield len(knots_left) * width, tuple((i * width + j, a * b)
                                             for i, a in left_terms for j, b in right_terms)


def design(values, pairs):
    indices, data = [], []
    offset = 0
    n = len(values['redshift'])
    for size, terms in blocks(values, pairs):
        for column, mass in terms:
            indices.append(column + offset)
            data.append(mass)
        offset += size
    stride = len(indices)
    return csr_matrix((np.column_stack(data).ravel(), np.column_stack(indices).ravel(),
                       np.arange(n + 1) * stride), shape=(n, offset))


def prediction(values, pairs, coefficients):
    output = np.zeros(len(values['redshift']))
    offset = 0
    coeff = np.asarray(coefficients)
    for size, terms in blocks(values, pairs):
        for index, mass in terms:
            output += coeff[offset + index] * mass
        offset += size
    return output


def weighted_bank(fit, model, seed):
    bank = fit.gd.draw_unconditioned(model, 65536, seed)
    bank = bank[fit.gd.support(bank, model)]
    log_weight = fit.logratio(bank, model)
    return observables(bank), log_weight - logsumexp(log_weight)


def train(fit, model, x, weights, groups, training, tuning):
    """Estimate an exponential tilt by matching smooth moments on training groups."""
    reference, tune_reference = observables(x[training]), observables(x[tuning])
    train_weights = weights[training] / weights[training].sum()
    tune_weights = weights[tuning] / weights[tuning].sum()
    # The two directed mass-redshift tests use the same tensor basis.
    distinct = list(dict.fromkeys(tuple(sorted(pair)) for pair in PAIRS.values()))
    pairs = [{'features': names, 'knots': [knots(reference[name], train_weights).tolist() for name in names]}
             for names in distinct]
    estimation, log_mass = weighted_bank(fit, model, 2912)
    calibration, log_calibration_mass = weighted_bank(fit, model, 2913)
    basis = design(estimation, pairs)
    target = np.asarray(design(reference, pairs).T @ train_weights)
    tune_target = np.asarray(design(tune_reference, pairs).T @ tune_weights)
    tune_basis = design(calibration, pairs)
    effective = min(group_ess(weights[training], groups[training]),
                    1 / np.exp(logsumexp(2 * log_mass)))

    def train_loss(coeff, penalty):
        tilted = log_mass + basis @ coeff
        normalizer = logsumexp(tilted)
        model_moments = basis.T @ np.exp(tilted - normalizer)
        return (float(normalizer - target @ coeff + .5 * penalty * (coeff @ coeff)),
                np.asarray(model_moments - target + penalty * coeff))

    zero = np.zeros(basis.shape[1])
    best = zero
    selected = {'penalty': None, 'strength': 0., 'relative_tuning_log_score': 0.}
    candidates = [selected]
    for penalty in np.array([.12, .48]) / np.sqrt(effective):
        solve = minimize(train_loss, zero, args=(penalty,), method='L-BFGS-B', jac=True,
                         bounds=[(-1., 1.)] * len(zero), options={'maxiter': 250, 'gtol': 1e-6})
        if not solve.success:
            raise ValueError('Smooth correction optimizer failed: ' + str(solve.message))
        model_tilt = tune_basis @ solve.x
        for strength in (.25, .5, .75, 1.):
            score = strength * (tune_target @ solve.x) - logsumexp(log_calibration_mass + strength * model_tilt)
            record = {'penalty': float(penalty), 'strength': strength, 'relative_tuning_log_score': float(score),
                      'optimizer_iterations': int(solve.nit)}
            candidates.append(record)
            if score > selected['relative_tuning_log_score']:
                best, selected = strength * solve.x, record
    return {'schema': 'bounded-linear-spline-tilt-v1', 'pairs': pairs, 'coefficients': best.tolist(),
            'selection': candidates, 'selected': selected, 'effective_training_groups_or_bank': float(effective),
            'bank_seeds': [2912, 2913], 'draws_per_bank': 65536}


def configure(module, fit):
    original = module.logratio

    def logratio(x, model):
        base = original(x, model)
        spec = model.get('conditional_spline_correction')
        if spec and spec['selected']['strength']:
            base += prediction(observables(x), spec['pairs'], spec['coefficients'])
        return base

    module.logratio = fit.logratio = logratio

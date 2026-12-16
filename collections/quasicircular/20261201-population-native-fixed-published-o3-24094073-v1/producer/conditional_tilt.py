"""Optional positive histogram correction for measured conditional structure."""

import numpy as np
from scipy.special import logsumexp

from conditional import PAIRS, group_ess, observables


def quantile_edges(values, weights):
    order = np.argsort(values)
    cdf = np.cumsum(weights[order]) / weights.sum()
    return np.unique(np.interp(np.arange(1, 8) / 8, cdf, values[order]))


def cells(values, names, edges):
    first, second = (np.searchsorted(edge, values[name], side='right')
                     for name, edge in zip(names, edges))
    width = len(edges[1]) + 1
    return first * width + second, (len(edges[0]) + 1) * width


def prediction(values, factors):
    total = np.zeros(len(values['redshift']))
    for factor in factors:
        index, _ = cells(values, factor['features'], factor['edges'])
        total += np.asarray(factor['log_ratio'])[index]
    return total


def train(fit, model, x, w, groups, training, tuning):
    """Fit bounded factors on training groups and select strength on tuning groups."""
    proposer = fit.gd
    samples = proposer.draw_unconditioned(model, 131072, 1912)
    samples = samples[proposer.support(samples, model)]
    base = fit.logratio(samples, model)
    base -= logsumexp(base)
    truth = observables(x[training])
    sampled = observables(samples)
    train_weights = w[training] / w[training].sum()
    pseudo = 0.5 / min(group_ess(w[training], groups[training]), 1 / np.dot(np.exp(base), np.exp(base)))
    proposed = np.exp(base)
    factors = []
    for names in PAIRS.values():
        edges = [quantile_edges(truth[key], train_weights) for key in names]
        reference_cells, count = cells(truth, names, edges)
        model_cells, _ = cells(sampled, names, edges)
        observed = np.bincount(reference_cells, weights=train_weights, minlength=count)
        predicted = np.bincount(model_cells, weights=proposed, minlength=count)
        log_ratio = np.clip(np.log(observed + pseudo) - np.log(predicted + pseudo), -1, 1)
        proposed = proposed * np.exp(log_ratio[model_cells])
        proposed /= proposed.sum()
        factors.append({'features': names, 'edges': [e.tolist() for e in edges],
                        'log_ratio': log_ratio.tolist()})

    reference_values = observables(x[tuning])
    tune_weights = w[tuning] / w[tuning].sum()
    reference_tilt = prediction(reference_values, factors)
    bank_tilt = prediction(sampled, factors)
    candidates = [{'strength': strength, 'relative_tuning_log_score': float(
        strength * (tune_weights @ reference_tilt) - logsumexp(base + strength * bank_tilt))}
        for strength in (0., .25, .5, 1.)]
    selected = max(candidates, key=lambda row: row['relative_tuning_log_score'])
    return {'training_features': 'Nine declared physical-coordinate conditional pairs',
            'pseudocount': pseudo, 'absolute_bound_per_factor': 1,
            'selected_strength': selected['strength'], 'factors': factors,
            'selection': candidates, 'proposal_bank_seed': 1912}


def configure(module, fit):
    original = module.logratio

    def logratio(x, model):
        result = original(x, model)
        spec = model.get('conditional_histogram_correction')
        if spec and spec['selected_strength']:
            result += spec['selected_strength'] * prediction(observables(x), spec['factors'])
        return result

    module.logratio = logratio
    fit.logratio = logratio

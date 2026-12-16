"""Physical-coordinate diagnostics for the original-group native holdout."""

import numpy as np

ALIGNED = ('mc_source', 'eta', 'chi_eff', 'redshift')
PAIRS = {
    'mc_source_given_redshift': ('redshift', 'mc_source'),
    'mc_detector_given_redshift': ('redshift', 'mc_detector'),
    'redshift_given_mc_detector': ('mc_detector', 'redshift'),
    'chi_eff_given_mass_ratio': ('q', 'chi_eff'),
    'mc_detector_given_chi_eff': ('chi_eff', 'mc_detector'),
    'redshift_given_chi_eff': ('chi_eff', 'redshift'),
    'chi_p_given_redshift': ('redshift', 'chi_p'),
    'chi_p_given_mass_ratio': ('q', 'chi_p'),
    'secondary_spin_given_primary_spin': ('a1', 'a2'),
}


def cdf(x, weights, grid):
    order = np.argsort(x)
    cumulative = np.r_[0., np.cumsum(weights[order] / weights.sum())]
    return cumulative[np.searchsorted(x[order], grid, side='right')]


def ks(x, wx, y, wy):
    grid = np.union1d(x, y)
    return float(np.abs(cdf(x, wx, grid) - cdf(y, wy, grid)).max())


def group_ess(weights, groups):
    _, inverse = np.unique(groups, return_inverse=True)
    mass = np.bincount(inverse, weights)
    return float(mass.sum() ** 2 / np.dot(mass, mass))


def relabel_groups(groups, seed):
    """Change the split deterministically while preserving original group membership."""
    identifiers, inverse = np.unique(groups, return_inverse=True)
    return np.random.default_rng(seed).permutation(len(identifiers))[inverse]


def observables(x):
    eta = x[:, 1]
    q = 2 * eta / (1 - 2 * eta + np.sqrt(np.maximum(1 - 4 * eta, 0)))
    chi_p = np.maximum(np.hypot(x[:, 2], x[:, 3]),
                       q * (4 * q + 3) / (4 + 3 * q) * np.hypot(x[:, 5], x[:, 6]))
    return {
        'mc_source': x[:, 0], 'eta': eta, 'redshift': x[:, 8], 'q': q,
        'chi_eff': (x[:, 4] + q * x[:, 7]) / (1 + q),
        'mc_detector': x[:, 0] * (1 + x[:, 8]), 'chi_p': chi_p,
        'a1': np.linalg.norm(x[:, 2:5], axis=1), 'a2': np.linalg.norm(x[:, 5:8], axis=1),
    }


def aligned(x):
    values = observables(x)
    return np.column_stack([values[name] for name in ALIGNED])


def conditional(reference, weights, groups, banks):
    truth = observables(reference)
    estimates = [observables(draws) for draws, _ in banks]
    unique = np.unique(groups)
    rng = np.random.default_rng(4101)
    splits = [np.isin(groups, rng.permutation(unique)[:len(unique) // 2]) for _ in range(8)]
    result = {}
    for label, (given, target) in PAIRS.items():
        order = np.argsort(truth[given])
        edges = np.interp([1/3, 2/3], np.cumsum(weights[order]) / weights.sum(), truth[given][order])
        bins = np.searchsorted(edges, truth[given], side='right')
        estimated_bins = [np.searchsorted(edges, bank[given], side='right') for bank in estimates]
        rows = []
        for cell in range(3):
            region = bins == cell
            entry = {'source_mass': float(weights[region].sum() / weights.sum())}
            if entry['source_mass'] == 0:
                rows.append(entry)
                continue
            entry['source_group_ess'] = group_ess(weights[region], groups[region])
            entry['split_reference_ks'] = [
                ks(truth[target][region & split], weights[region & split],
                   truth[target][region & ~split], weights[region & ~split])
                for split in splits if weights[region & split].sum() and weights[region & ~split].sum()
            ]
            entry['banks'] = []
            for bank, (_, w), assigned in zip(estimates, banks, estimated_bins):
                keep = assigned == cell
                bank_mass = float(w[keep].sum() / w.sum())
                entry['banks'].append({
                    'probability': bank_mass,
                    'conditional_ks': ks(truth[target][region], weights[region],
                                         bank[target][keep], w[keep]) if bank_mass else None,
                })
            rows.append(entry)
        result[label] = {'boundaries': edges.tolist(), 'bins': rows}
    return result

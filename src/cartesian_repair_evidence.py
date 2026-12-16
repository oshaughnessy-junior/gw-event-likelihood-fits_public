"""Validation gate for a versioned Cartesian alternate waveform."""

from itertools import combinations
from math import expm1, isclose, isfinite, sqrt

from collection_registry import _verified


def finite_number(value):
    """Reject booleans, nonfinite values and integers outside float range."""
    if type(value) not in (float, int):
        return False
    try:
        return isfinite(value)
    except OverflowError:
        return False


def valid_seed(value):
    return type(value) is int and value >= 0


def verify_banks(receipt, log_key, draws):
    banks = receipt['integration_banks']
    relative = receipt['normalizer_relative_difference']
    if (receipt['integration_resolved'] is not True or len(banks) != 2
            or not finite_number(relative) or not 0 <= relative <= .02):
        raise ValueError('Cartesian repair integration checks failed')
    for bank in banks:
        ess, mcse = bank['ess'], bank['mcse']
        if (not valid_seed(bank['seed']) or not finite_number(bank[log_key])
                or not finite_number(ess) or not 1000 <= ess <= draws
                or not finite_number(mcse) or not 0 <= mcse <= .01
                or not isclose(mcse, sqrt(1 / ess - 1 / draws), rel_tol=1e-12, abs_tol=1e-14)):
            raise ValueError('Cartesian repair integration checks failed')
    delta = banks[1][log_key] - banks[0][log_key]
    if abs(delta) > .021 or not isclose(relative, abs(expm1(delta)), rel_tol=1e-12, abs_tol=1e-14):
        raise ValueError('Cartesian repair integration checks failed')
    return [bank['seed'] for bank in banks]


def verify_repair_evidence(directory, coordinates, artifact, proof):
    """Verify scoped recovery on both bank pairs and both held-out resolutions."""
    native = _verified(directory, proof['native_recovery'])
    transverse = _verified(directory, proof['transverse_recovery'])
    origin = _verified(directory, proof['zero_spin_recovery'])
    for receipt in (native, transverse, origin):
        if (receipt['event'] != artifact['event']
                or receipt['fit_sha256'] != artifact['upstream_fit_sha256']
                or receipt['reference_sha256'] != artifact['fit']['reference_sha256']):
            raise ValueError('Repair validation receipt identifies a different fit or reference')
    spin_origin = origin['zero_spin']
    anchor = spin_origin['anchor']
    steps, direction = spin_origin['steps'], spin_origin['direction']
    first, second = spin_origin['first_derivatives'], spin_origin['second_derivatives']
    if (len(anchor) != len(coordinates) or any(anchor[2:8])
            or len(direction) != 6 or not any(direction)
            or len(steps) < 2 or len(steps) != len(first) or len(steps) != len(second)
            or not all(finite_number(x) for x in anchor + direction + steps + first + second)
            or any(step <= 0 for step in steps)
            or any(left <= right for left, right in zip(steps, steps[1:]))):
        raise ValueError('Cartesian repair lacks finite zero-spin diagnostics')
    heldout_ess = native['heldout_group_ess']
    group_count = native['heldout_original_groups']
    reference_seeds = native['reference_split_seeds']
    if (set(native['screens']) != {'12', '24'} or set(transverse['screens']) != {'12', '24'}
            or transverse['previous_validation_sha256'] != proof['native_recovery']['sha256']
            or transverse['posterior_group'] != artifact['source']['source_group']
            or not valid_seed(group_count) or not finite_number(heldout_ess) or heldout_ess < 400
            or (heldout_ess > group_count and not isclose(heldout_ess, group_count, rel_tol=1e-12))
            or not valid_seed(native['split_seed'])
            or origin['cases'][0]['split']['seed'] != native['split_seed']
            or spin_origin['finite_at_origin'] is not True
            or len(reference_seeds) != 8 or not all(map(valid_seed, reference_seeds))
            or len(set(reference_seeds)) != 8 or transverse['reference_split_seeds'] != reference_seeds):
        raise ValueError('Incomplete scoped Cartesian repair evidence')
    draws = native['draws_per_bank']
    transverse_draws = transverse.get('draws_per_bank', draws)
    if not all(valid_seed(size) and size >= 1000 for size in (draws, transverse_draws)):
        raise ValueError('Cartesian repair integration checks failed')
    native_seeds = verify_banks(native, 'log_norm', draws)
    transverse_seeds = verify_banks(transverse, 'log_normalization', transverse_draws)
    if len(set(native_seeds + transverse_seeds)) != 4 or transverse_seeds != transverse['bank_seeds']:
        raise ValueError('Cartesian repair requires disjoint integration banks')
    conditional = {
        'redshift given mc_source', 'redshift given mc_detector',
        'chi_eff given mc_detector', 'chi_eff given q', 'chi_p given q',
        'chi_p given redshift', 'chi_eff given redshift', 'a2 given a1',
    }
    diagnostics = {
        'marginal_js_bits': set(coordinates) | {'mc_detector', 'chi_eff', 'chi_p', 'a1', 'a2'},
        'joint_js_bits': {'|'.join(pair) for pair in combinations(coordinates, 2)} | conditional,
        'binned_conditional_ks': conditional,
    }
    for screen in native['screens'].values():
        holdout, splits = screen['holdout'], screen['reference_splits']
        if (screen['misses'] or len(holdout) != 2 or len(splits) != 8
                or any(set(row.get(kind, {})) != names
                       for row in (*holdout, *splits) for kind, names in diagnostics.items())):
            raise ValueError('Cartesian repair native checks failed')
        for kind, names in diagnostics.items():
            for name in names:
                candidates = [row[kind][name] for row in holdout]
                reference = [row[kind][name] for row in splits]
                if kind == 'binned_conditional_ks':
                    if (any(not isinstance(values, list) or len(values) != 3
                            for values in (*candidates, *reference))
                            or any(not within_envelope(left, right)
                                   for left, right in zip(zip(*candidates), zip(*reference)))):
                        raise ValueError('Cartesian repair native checks failed')
                elif not within_envelope(candidates, reference):
                    raise ValueError('Cartesian repair native checks failed')
    keys = {'chi1_perp_width90_difference', 'chi1_perp_above_0.5_difference', 'chi1_perp_js_bits'}
    for name in ('m1_source', 'q', 'redshift'):
        keys.add('chi1_perp_joint_js_with_' + name)
        keys.update(f'chi1_perp_conditional_cdf_{name}_{index}' for index in range(1, 5))
    for screen in transverse['screens'].values():
        if keys != screen.keys() or any(
            metric['status'] != 'within_reference_split_envelope'
            or not within_envelope(metric['banks'], metric['reference_splits'])
            for metric in screen.values()
        ):
            raise ValueError('Cartesian repair transverse checks failed')


def within_envelope(banks, reference_splits):
    """Use the same split envelope as the archived recovery producers."""
    return (len(banks) == 2 and len(reference_splits) == 8
            and all(finite_number(value) and 0 <= value <= 1
                    for value in (*banks, *reference_splits))
            and min(banks) <= max(reference_splits))

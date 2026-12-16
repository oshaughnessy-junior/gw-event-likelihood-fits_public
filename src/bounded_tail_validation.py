"""Validate the evidence contract of a bounded scalar-likelihood edition."""
import hashlib
import json
import math


def predictive_hash(model):
    keys = ['schema', 'parent_fit', 'offset_ILE_minus_parent', 'gate_model', 'tail_coefficients']
    return hashlib.sha256(json.dumps({key: model[key] for key in keys}, sort_keys=True,
                                     separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def require_bounded_validation(directory, row, artifact, proof, coordinates):
    from collection_registry import _verified, BOUNDED
    from bounded_tail_runtime import SCHEMA
    if proof.get('schema') != 'bounded-tail-collection-validation-v1' or proof.get('status') != 'pass':
        raise ValueError('Passing bounded-tail collection evidence required')
    if row['acceptance']['status'] != BOUNDED:
        raise ValueError('Bounded-tail fits require explicit bounded-comparison acceptance')
    for key in ['event', 'analysis_id']:
        if proof.get(key) != row[key]:
            raise ValueError('Bounded validation identity mismatch: ' + key)
    if proof.get('fit_sha256') != row['fit']['sha256'] or tuple(proof.get('coordinates', [])) != coordinates:
        raise ValueError('Bounded validation does not bind this fit/chart')
    model = artifact['fit']
    canonical = hashlib.sha256(json.dumps(model, sort_keys=True, separators=(',', ':'),
                                         allow_nan=False).encode()).hexdigest()
    if canonical != artifact.get('model_canonical_sha256') or canonical != proof.get('model_canonical_sha256'):
        raise ValueError('Bounded validation does not bind the embedded model')
    if model.get('schema') != SCHEMA or model.get('bounded_comparison_use_approved') is not True:
        raise ValueError('Bounded comparison approval required')
    coefficients = model.get('tail_coefficients', [])
    if len(coefficients) != 3 or any(not math.isfinite(value) or value < 0 for value in coefficients):
        raise ValueError('Bounded fit must only suppress its parent')
    for key in ['population_use_approved', 'pointwise_use_approved', 'rho_embedded_in_scalar_likelihood']:
        if model.get(key) is not False:
            raise ValueError('Bounded evidence cannot grant ' + key)
    report = _verified(directory, proof['bounded_validation'])
    if report.get('schema') != 'public-bounded-tail-validation-v1' or report.get('passed') is not True:
        raise ValueError('Public-normalization bounded validation did not pass')
    if report.get('candidate_sha256') != artifact.get('upstream_model_sha256'):
        raise ValueError('Bounded evidence names another source candidate')
    if report.get('function_sha256') != predictive_hash(model):
        raise ValueError('Bounded evidence names another predictive function')
    native = report.get('native_recovery', {})
    if native.get('passed') is not True or native.get('native_gate_max') != 0:
        raise ValueError('Bounded fit lacks native recovery and zero-gate evidence')
    budget = report.get('absolute_error_budget')
    if not isinstance(budget, (float, int)) or not 0 < budget < 1:
        raise ValueError('Bounded comparison budget required')
    comparisons = report.get('tail_comparisons', [])
    expected = report.get('expected_comparisons', [])
    names = [item.get('name') for item in comparisons]
    if not expected or len(set(names)) != len(names) or set(names) != set(expected):
        raise ValueError('Incomplete declared bounded comparisons')
    for item in comparisons:
        check = item.get('check', {})
        if check.get('passed') is not True or any(
                not isinstance(check.get(key), (float, int)) or not math.isfinite(check[key])
                or check[key] > math.log(budget)
                for key in ['reference_log_ratio_upper', 'fitted_log_ratio']):
            raise ValueError('Bounded normalized contribution exceeds budget')
    transfer = report.get('population_sanity_transfer', {})
    if transfer.get('passed') is not True or not transfer.get('scope'):
        raise ValueError('Scoped population sanity evidence required')
    if report.get('full_population_precision_approved') is not False:
        raise ValueError('Bounded evidence cannot approve full-population precision')

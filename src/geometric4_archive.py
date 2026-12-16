"""Native-scope validation and evaluation for archived Geometric4 collections."""

from itertools import combinations
import hashlib
from importlib import import_module
from importlib.util import find_spec
from math import inf, isclose, nextafter
from pathlib import Path
from threading import Lock

from o4b_recovery import COORDINATES, _bounded, _case_passes
from public_provenance import _digest

RUNTIME_MODULES = {
    'geometric_density', 'geometric_density_v4', 'native', 'precessing_recovery', 'rf_density', 'rf_transverse_spin',
}
LEGACY_RUNTIME_MODULES = RUNTIME_MODULES - {'geometric_density_v4'}
CHART_MODULES = {'source': set(), 'detector': {'inspiral_chart'}, 'mu': {'inspiral_chart', 'pn_tools'}}
CORRECTION_ADAPTERS = {'conditional_histogram': 'conditional_tilt', 'conditional_spline': 'spline_tilt'}
CORRECTION_MODULES = {None: set(), **{name: {'conditional', adapter}
                                    for name, adapter in CORRECTION_ADAPTERS.items()}}
TREE_FEATURES = ('log_mc_source', 'log_mc_detector')
TREE_MODULE = 'physical_tree_features'
NATIVE_SCOPE = 'Native unmodified PE prior, original-group holdout, sampled physical domain'
NATIVE_ACCEPTANCE = {'status': 'accepted_for_declared_forward_priors_only', 'scope': NATIVE_SCOPE}
SPLIT_FRACTIONS = ('train_fraction', 'tune_fraction', 'heldout_fraction')
CONDITIONAL_OBSERVABLES = {
    'chi_eff_given_mass_ratio', 'chi_p_given_mass_ratio', 'chi_p_given_redshift',
    'mc_detector_given_chi_eff', 'mc_detector_given_redshift', 'mc_source_given_redshift',
    'redshift_given_chi_eff', 'redshift_given_mc_detector', 'secondary_spin_given_primary_spin',
}
_chart_lock = Lock()
_configured_modules = set()


def model_correction(model):
    declared = [name for name in CORRECTION_ADAPTERS if model.get(name + '_correction')]
    if len(declared) > 1:
        raise ValueError('Geometric4 fit declares competing conditional corrections')
    return declared[0] if declared else None


def require_native_scope(row):
    acceptance = row['acceptance']
    if any(acceptance.get(key) != value for key, value in NATIVE_ACCEPTANCE.items()):
        raise ValueError('Geometric4 only supports the declared native-prior acceptance scope')


def verify_validation(row, artifact, proof):
    require_native_scope(row)
    model = artifact['fit']
    fit_sha256 = artifact['upstream_fit_sha256']
    if proof['upstream_fit_sha256'] != fit_sha256:
        raise ValueError('Geometric4 evidence describes a different upstream model')
    if proof['reference_sha256'] != model['reference_sha256']:
        raise ValueError('Geometric4 evidence describes a different holdout reference')
    _verify_native_case(row['event'], proof)
    if proof['cases'][0]['split'] != model['selection']:
        raise ValueError('Native validation split differs from the coefficient split')


def _verify_native_case(event, proof):
    if proof['status'] != 'pass' or proof['scope'] != NATIVE_SCOPE:
        raise ValueError('Missing exact native Geometric4 validation scope')
    if not all(_digest(proof[key]) for key in ('upstream_fit_sha256', 'reference_sha256')):
        raise ValueError('Native validation requires exact coefficient and reference SHA256 digests')
    case, = proof['cases']
    native = case['original_native_validation']
    if (native['prior'], native['modifier'], case['prior'], case['modifier']) != ('native', 'none', 'native', 'none'):
        raise ValueError('Unexpected native Geometric4 validation case')
    if (case['event'], case['fit_sha256'], case['reference_sha256']) != (
            event, proof['upstream_fit_sha256'], proof['reference_sha256']):
        raise ValueError('Native validation case does not bind the event, coefficient and reference')
    split = case['split']
    fractions = [split[key] for key in SPLIT_FRACTIONS]
    if (any(not _bounded(value, 1) for value in fractions)
            or fractions[0] <= 0 or fractions[2] <= 0 or not isclose(sum(fractions), 1, abs_tol=1e-12, rel_tol=0)
            or split['exact_original_weights'] is not True or split['no_reference_resampling_for_information'] is not True
            or type(split['split_seed']) is not int or split['split_seed'] < 0
            or type(split['fitting_group_count']) is not int or split['fitting_group_count'] <= 0):
        raise ValueError('Native validation requires a nonempty original-group holdout and exact weights')
    if not _case_passes(native):
        raise ValueError('Original native marginal, joint or integration gate failed')
    expected = {'marginals_1d': set(COORDINATES),
                'marginals_2d': {'|'.join(pair) for pair in combinations(COORDINATES, 2)}}
    for field, names in expected.items():
        if set(case[field]) != names:
            raise ValueError('Incomplete native marginal evidence')
        for dimensions in case[field].values():
            if set(dimensions) != {'12', '24'}:
                raise ValueError('Both marginal JS grids are required')
            for resolution in dimensions.values():
                observed = resolution['bank_js_bits']
                baseline = resolution['split_reference_js_bits']
                if len(observed) != 2 or len(baseline) != 8:
                    raise ValueError('Missing marginal JS split or bank evidence')
                if any(not _bounded(value, 1) for value in observed + baseline):
                    raise ValueError('Invalid marginal JS divergence')
                if field == 'marginals_2d' and min(observed) > max(baseline):
                    raise ValueError('Pairwise divergence exceeds the split range in both banks')
    conditionals = proof['conditional_native']
    seeds = conditionals['bank_seeds']
    if (conditionals['fit_sha256'] != proof['upstream_fit_sha256']
            or len(seeds) != 2 or any(type(seed) is not int or seed < 0 for seed in seeds)
            or seeds[0] == seeds[1] or conditionals['event'] != event):
        raise ValueError('Conditional evidence does not bind the fit and two integration banks')
    if set(conditionals['diagnostics']) != CONDITIONAL_OBSERVABLES:
        raise ValueError('Missing native conditional comparisons')
    for observable in conditionals['diagnostics'].values():
        if len(observable['bins']) != 3:
            raise ValueError('Missing conditional bin')
        for cell in observable['bins']:
            observed = [bank['conditional_ks'] for bank in cell['banks']]
            baseline = cell['split_reference_ks']
            if len(observed) != 2 or len(baseline) != 8:
                raise ValueError('Missing conditional split or bank evidence')
            if any(not _bounded(value, 1) for value in observed + baseline):
                raise ValueError('Invalid native conditional KS statistic')
            if min(observed) > max(baseline):
                raise ValueError('Native conditional discrepancy repeated in both banks')


def verify_repeat_validation(row, artifact, proof, source):
    generation = source['settings'].get('generation', {})
    alternate = 'waveform_comparison.json' in generation
    dcc = 'dcc-reference-equivalence.json' in generation or any(
        'archive_member' in file for file in source['files'])
    repeat_required = (alternate or dcc or model_correction(artifact['fit']) == 'conditional_spline'
                       or bool({'repeat-fit-plan.json', 'repeat-completed.json'} & generation.keys()))
    alternate_key = 'alternate_waveform_comparison'
    dcc_key = 'independent_group_reference_equivalence'
    if ((alternate and dcc) or (alternate_key in proof and not alternate) or (dcc_key in proof and not dcc)):
        raise ValueError('Repeat evidence conflicts with the source-declared comparison route')
    if 'repeat_original_group_validation' not in proof:
        if repeat_required:
            raise ValueError('Missing required independent original-group repeat')
        return

    repeat = proof['repeat_original_group_validation']
    _verify_native_case(row['event'], repeat)
    fit_hash = repeat['upstream_fit_sha256']
    receipts = repeat['receipts']
    required_receipts = {'fit.json', 'original_group_reference.npz', 'source.json',
                         'validation.json', 'conditional.json', 'pairwise.json'}
    if (not required_receipts <= receipts.keys() or not all(_digest(value) for value in receipts.values())
            or fit_hash == artifact['upstream_fit_sha256'] or receipts['fit.json'] != fit_hash
            or receipts['original_group_reference.npz'] != repeat['reference_sha256']):
        raise ValueError('Repeated validation does not bind an independent fit and reference')
    first_split = proof['cases'][0]['split']
    repeat_split = repeat['cases'][0]['split']
    seed = repeat_split.get('group_label_seed')
    if (type(seed) is not int or seed <= 0 or seed == first_split.get('group_label_seed')
            or any(repeat_split[key] != first_split[key] for key in ('split_seed', *SPLIT_FRACTIONS))):
        raise ValueError('Repeat must change the original-group assignment on the same split')
    references = [proof['reference_sha256'], repeat['reference_sha256']]
    if alternate:
        comparison = proof.get(alternate_key)
        if (not comparison or comparison['first_status'] != 'pass' or comparison['repeat_status'] != 'pass'
                or comparison['alternate_group'] != source['analysis_label']
                or comparison['alternate_source_sha256'] != artifact['source']['source_sha256']):
            raise ValueError('Missing or unbound alternate waveform comparison')
        equivalence = comparison['repeat_reference_equivalence']
        identical = references[0] == references[1]
        if equivalence['byte_identical'] is not identical:
            raise ValueError('Alternate repeat byte identity disagrees with the reference digests')
        if not identical and (equivalence['exact_weight_and_group_rows'] is not True
                              or equivalence['other_eight_coordinates_byte_equal'] is not True):
            raise ValueError('Alternate repeat changed weights, groups or other physical coordinates')
        _verify_reference_equivalence(equivalence, references, require_roundoff=not identical)
        if not identical and equivalence['detector_mc_max_relative'] == 0:
            raise ValueError('Alternate repeat reports no roundoff for different reference bytes')
    elif dcc:
        equivalence = proof.get(dcc_key)
        if (not equivalence or equivalence['identical_weights'] is not True
                or equivalence['identical_other_coordinates'] is not True
                or equivalence['group_partition_identical'] is not True
                or len(equivalence['group_counts']) != 2
                or len(set(equivalence['group_counts'])) != 1
                or any(type(count) is not int or count <= 0 for count in equivalence['group_counts'])):
            raise ValueError('Missing or inconsistent DCC reference equivalence')
        _verify_reference_equivalence(equivalence, references, require_roundoff=True)
    elif references[0] != references[1]:
        raise ValueError('Repeat reference digest changed')


def _verify_reference_equivalence(equivalence, references, *, require_roundoff):
    if equivalence['reference_sha256'] != references:
        raise ValueError('Reference equivalence does not bind both exact references')
    if require_roundoff:
        limit = 4 * (2 ** -52)
        if (equivalence['detector_mc_allowed_relative'] != limit
                or not _bounded(equivalence['detector_mc_max_relative'], limit)):
            raise ValueError('Repeat reference exceeds detector chirp-mass roundoff')


def reconcile_distance_endpoints(model, redshift_to_distance):
    """Align the distance lookup gate with the archived open redshift chart."""
    distance = model['bounds']['distance']
    lo, hi = distance['dl_min'], distance['dl_max']
    mapped_lo, mapped_hi = redshift_to_distance([model['z_min'], model['z_max']])
    # The archived endpoints came from interpolating the inverse distance map.
    # An order-one conversion discrepancy would change the fit's prior support.
    if not all(isclose(bound, mapped, rel_tol=5e-12, abs_tol=5e-12)
               for bound, mapped in ((lo, mapped_lo), (hi, mapped_hi))):
        raise ValueError('Archived redshift and distance bounds disagree')
    # The lookup interpolates on the unchanged grid and holds its endpoint value
    # over this sliver. The evaluator still gates on its original open z bounds.
    lookup = dict(distance, dl_min=min(lo, nextafter(mapped_lo, -inf)),
                  dl_max=max(hi, nextafter(mapped_hi, inf)))
    return dict(model, bounds=dict(model['bounds'], distance=lookup))


def log_likelihood(collection, event, points, **policy):
    model = collection.fit(event, **policy)
    contract = collection.manifest['runtime']
    modules = contract['modules']
    chart = contract.get('chart', 'source')
    correction = contract.get('correction')
    family = contract.get('producer_family', 'geometric-v4')
    legacy = family == 'geometric-v3'
    runtime_modules = LEGACY_RUNTIME_MODULES if legacy else RUNTIME_MODULES
    tree_features = tuple(model.get('tree_mass_features') or ())
    tree_module = {TREE_MODULE} if tree_features else set()
    if (family not in {'geometric-v3', 'geometric-v4'}
            or chart not in CHART_MODULES or correction not in CORRECTION_MODULES
            or (legacy and (chart != 'source' or correction is not None or tree_features))
            or set(modules) != runtime_modules | CHART_MODULES[chart] | CORRECTION_MODULES[correction] | tree_module
            or model.get('inspiral_chart', 'source') != chart
            or (tree_features and tree_features != TREE_FEATURES)
            or tuple(contract.get('tree_mass_features', ())) != tree_features
            or (chart == 'mu' and modules.get('pn_tools') != model.get('pn_source_sha256'))
            or model_correction(model) != correction):
        raise ValueError('Unexpected runtime module set or fit chart')
    producer = Path(collection.directory, 'producer').resolve()
    for name, expected in modules.items():
        path = producer / (name + '.py')
        spec = find_spec(name)
        if spec is None or spec.origin is None or Path(spec.origin).resolve() != path:
            raise ValueError('Load the collection producer directory on PYTHONPATH: ' + name)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError('Geometric4 runtime checksum mismatch: ' + name)
    runtime = import_module('geometric_density' if legacy else 'geometric_density_v4')
    if chart != 'source':
        base = import_module('geometric_density')
        adapter = import_module('inspiral_chart')
        pn = import_module('pn_tools') if chart == 'mu' else None
        with _chart_lock:
            for module in (runtime, base):
                if module not in _configured_modules:
                    adapter.configure(module, pn=pn, default=chart)
                    _configured_modules.add(module)
    if tree_features:
        ratio = import_module('rf_density')
        adapter = import_module(TREE_MODULE)
        with _chart_lock:
            key = (ratio, TREE_MODULE)
            if key not in _configured_modules:
                adapter.configure(ratio)
                _configured_modules.add(key)
    if correction is not None:
        ratio = import_module('rf_density')
        adapter = import_module(CORRECTION_ADAPTERS[correction])
        with _chart_lock:
            if ratio not in _configured_modules:
                adapter.configure(ratio, ratio)
                _configured_modules.add(ratio)
    model = reconcile_distance_endpoints(model, runtime.native.z_to_dl)
    return runtime.WrappedDensity(model).loglikelihood(points.reshape(-1, 9)).reshape(points.shape[:-1])

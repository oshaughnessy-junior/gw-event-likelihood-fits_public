"""Exact public input bindings for direct-strain likelihood updates."""
import hashlib
import json
import math
from urllib.parse import urlparse


def canonical(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':'),
                                     allow_nan=False).encode()).hexdigest()


def require_strain_witness(root, proof, artifact=None):
    from public_provenance import _contained_file, _digest, require_public_fit

    def load(ref):
        path = _contained_file(root, ref.get('path', ''), 'Strain proof artifact')
        if hashlib.sha256(path.read_bytes()).hexdigest() != ref.get('sha256'):
            raise ValueError('Strain proof artifact checksum mismatch')
        return json.loads(path.read_text())

    declared = load(proof['fit_artifact'])
    if proof['fit_artifact']['sha256'] != proof['fit_sha256'] or (artifact is not None and declared != artifact):
        raise ValueError('Strain proof names another fit artifact')
    model = declared['fit']
    ref = proof['likelihood_input_witness']
    witness = load(ref)
    if witness.get('schema') != 'public-strain-pe-input-witness-v1' or model.get('public_input_witness_sha256') != ref['sha256']:
        raise ValueError('Direct-strain model lacks its exact input witness')
    parent_ref = witness['parent_fit']
    parent = load(parent_ref)
    if parent_ref['sha256'] == proof['fit_sha256']:
        raise ValueError('Strain proof cannot name itself as parent')
    parent_proof = require_public_fit(root, parent_ref['sha256'], proof['event'], artifact=parent)
    if model.get('parent_fit') != parent.get('fit'):
        raise ValueError('Direct-strain parent differs from its certified artifact')
    if proof['public_file_sha256'] != parent_proof['public_file_sha256'] or proof['posterior_group'] != parent_proof['posterior_group']:
        raise ValueError('Strain proof names another public posterior release')
    contract = witness['used_prior_contract']
    if contract.get('parent_native_prior_contract') != model['parent_fit']['prior_contract'] or canonical(contract) != proof['public_prior_sha256']:
        raise ValueError('Strain proof prior differs from its declared public contract')
    if contract.get('rho_embedded_in_scalar_likelihood') is not False or contract.get('calibration_excluded') is not True:
        raise ValueError('Direct-strain nuisance scope is not explicit')
    pe = load(witness['public_pe_extract'])
    if pe.get('public_file_sha256') != proof['public_file_sha256'] or pe.get('source_container_sha256') != proof['source_file_sha256']:
        raise ValueError('Public PE extract names another input container')
    if pe.get('posterior_group') != proof['posterior_group'] or sorted(pe.get('used_columns', [])) != sorted(proof['used_columns']):
        raise ValueError('Public PE extract omits the used posterior projection')
    for key, proof_key in [('public_projection_sha256', 'public_used_columns_sha256'),
                           ('source_projection_sha256', 'original_used_columns_sha256')]:
        if pe.get(key) != proof[proof_key]:
            raise ValueError('Public posterior projection checksum mismatch')
    normalization = load(witness['public_normalization'])
    if normalization.get('public_data_only') is not True:
        raise ValueError('Direct-strain normalization must use public constants')
    for key, public_key in [('lnZ_Bilby', 'ln_bayes_factor'), ('sigma_PE_evidence', 'ln_evidence_error')]:
        if normalization.get(key) != pe['public_evidence'][public_key]:
            raise ValueError('Normalization uses a non-public evidence constant')
    evidence_source = normalization.get('public_evidence_source', {})
    if evidence_source.get('file_sha256') != proof['public_file_sha256'] or evidence_source.get('url') != proof['public_file_url']:
        raise ValueError('Normalization evidence release mismatch')
    positive = [normalization['mass_prior_volume'], normalization['distance_prior_volume_per_steradian'],
                normalization['source_H1_time_prior_width'], normalization['support_checks'][-1]['posterior_support_mass']]
    if any(not math.isfinite(value) or value <= 0 for value in positive):
        raise ValueError('Invalid public prior normalization')
    offset = normalization['lnZ_Bilby'] + sum(math.log(value) for value in positive[:3]) - math.log(positive[3])
    if not math.isclose(offset, model['offset_ILE_minus_parent'], rel_tol=0, abs_tol=5e-12):
        raise ValueError('Model gauge differs from its public normalization')
    if witness['public_normalization']['sha256'] not in model.get('source_files', {}).values():
        raise ValueError('Model does not bind the public normalization file')
    event_meta = load(witness['public_event_metadata'])
    event_url = urlparse(witness.get('public_event_metadata_url', ''))
    if event_url.scheme != 'https' or event_url.hostname != 'gwosc.org':
        raise ValueError('Official public strain metadata required')
    events = [value for value in event_meta.get('events', {}).values() if value.get('commonName') == proof['event']]
    if len(events) != 1:
        raise ValueError('Public strain metadata event mismatch')
    rows = witness.get('detectors', {})
    if not rows or sorted(rows) != sorted(model.get('likelihood_detectors', [])):
        raise ValueError('Incomplete direct-strain detector inputs')
    settings = load(witness['likelihood_settings'])
    if settings.get('calibration_excluded') != contract['calibration_excluded']:
        raise ValueError('Likelihood settings change the declared nuisance scope')
    if sorted(settings.get('input_files', {})) != sorted(rows):
        raise ValueError('Likelihood settings omit a detector input')
    for ifo, row in rows.items():
        used = settings['input_files'][ifo]
        if any(used.get(key) != row.get(key) for key in ['channel', 'frame_sha256', 'psd_file_sha256']):
            raise ValueError('Audited inputs differ from the likelihood inputs')
        source = row['public_strain']
        if source not in events[0].get('strain', []) or source.get('detector') != ifo:
            raise ValueError('Strain file is not in the public event metadata')
        url = urlparse(source.get('url', ''))
        if url.scheme != 'https' or url.hostname != 'gwosc.org' or source.get('format') != 'hdf5':
            raise ValueError('Official public strain file required')
        if row.get('public_dataset') != 'strain/Strain' or row.get('sample_count', 0) <= 0:
            raise ValueError('Public strain slice is incomplete')
        if row.get('dt') != 1 / source['sampling_rate'] or row.get('epoch') != source['GPSstart'] + row['slice_start'] * row['dt']:
            raise ValueError('Strain sample alignment mismatch')
        if row['slice_start'] < 0 or row['slice_start'] + row['sample_count'] > source['duration'] * source['sampling_rate']:
            raise ValueError('Strain slice escapes the public file')
        for local_key, public_key in [('source_strain_samples_sha256', 'public_strain_samples_sha256'),
                                      ('source_psd_values_sha256', 'public_psd_values_sha256')]:
            if not _digest(row.get(local_key)) or row.get(local_key) != row.get(public_key):
                raise ValueError('Public strain/PSD array equivalence fails')
        if row.get('public_psd_dataset') != proof['posterior_group'] + '/psds/' + ifo:
            raise ValueError('PSD belongs to another public posterior group')
        if row.get('psd_f0') != 0 or row.get('psd_delta_f') != 1 / pe['duration']:
            raise ValueError('PSD frequency grid differs from the public duration')
        if row.get('psd_length') != round(pe['sampling_frequency'] * pe['duration'] / 2) or row.get('public_frequency_labels_match') is not True:
            raise ValueError('PSD frequency reconstruction is incomplete')

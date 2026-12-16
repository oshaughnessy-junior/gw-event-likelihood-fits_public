"""Load the experimental zero-spin candidates and their certified native prior."""

import hashlib
import json
from pathlib import Path

import numpy as np

from cartesian_spin_likelihood import log_likelihood
from native_redshift_prior import common_cosmology, dlprime
from o4b_recovery import restore_external_distance_grid
from public_provenance import _contained_file, _digest

BACKEND = 'native_cartesian_spin_candidate'
SCHEMA = 'cartesian-spin-candidate-coefficients-v1'
STATUS = 'candidate_unvalidated'
DIRECT_ROUTE = 'exact_public_waveform_reference'
COORDINATES = ('mc_source', 'q', 's1x', 's1y', 's1z', 's2x', 's2y', 's2z', 'redshift')


def verify_lineage(root, artifact, proof):
    """Bind the archived generation to the exact certified parent source."""
    from public_provenance import require_public_fit

    lineage = proof['cartesian_refit_lineage']
    if lineage.get('route') == DIRECT_ROUTE:
        reference = lineage['source_record']
        path = _contained_file(root, reference['path'], 'Cartesian public waveform source record')
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != reference['sha256']:
            raise ValueError('Cartesian source record checksum mismatch')
        record = json.loads(raw)
        source = artifact['source']
        if (lineage != source['refit_lineage']
                or proof['method'] != 'public_release_file_checksum_match'
                or record['event'] != artifact['event']
                or record['source_sha256'] != proof['source_file_sha256']
                or record['source_group'] != proof['posterior_group']
                or record['source_group'] != source['source_group']
                or str(record['record']) != proof['release_id']
                or ('public_metadata_sha256' in record
                    and record['public_metadata_sha256'] != proof['public_metadata_sha256'])
                or record['public_filename'] != proof['public_file_name']
                or record['public_url'] != proof['public_file_url']
                or record['public_checksum'] != (proof['public_file_checksum']['algorithm'] + ':'
                                                  + proof['public_file_checksum']['value'])
                or lineage['reference_sha256'] != proof['reference_sha256']
                or not all(_digest(lineage[k]) for k in ('reference_sha256', 'archive_result_sha256',
                                                        'config_sha256', 'runtime_sha256', 'staging_code_sha256'))
                or lineage['archive_result_sha256'] != artifact['upstream_fit_sha256']
                or not _digest(proof['producer_revision'])):
            raise ValueError('Cartesian direct waveform fit lacks its exact public reference lineage')
        filename = proof['public_file_name']
        if filename.endswith('_mixed_cosmo.h5'):
            distance = artifact['fit']['bounds']['distance']
            witness = distance.get('proof', {}).get('released_distance_prior', {})
            if (distance['kind'] != 'source_time' or witness.get('file_variant') != filename
                    or witness.get('release') != 'https://zenodo.org/records/' + proof['release_id']
                    or witness.get('released_posterior_measure') != 'Uniform source-frame merger rate per comoving volume'):
                raise ValueError('Cartesian reweighted release requires its effective source-time prior')
        return
    parent = lineage['parent']
    path = _contained_file(root, parent['path'], 'Cartesian refit parent')
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != parent['sha256']:
        raise ValueError('Cartesian refit parent coefficient checksum mismatch')
    parent_artifact = json.loads(raw)
    if parent_artifact.get('schema') != 'public-geometric4-coefficient-archive-v1':
        raise ValueError('Cartesian refit requires a certified Geometric4 parent')
    parent_proof = require_public_fit(root, parent['sha256'], artifact['event'], artifact=parent_artifact)
    if (lineage != artifact['source']['refit_lineage']
            or lineage['reference_sha256'] != proof['reference_sha256']
            or not all(_digest(lineage[key]) for key in ('archive_result_sha256', 'config_sha256', 'runtime_sha256'))
            or parent_artifact['upstream_fit_sha256'] != artifact['source']['parent_upstream_fit_sha256']):
        raise ValueError('Cartesian refit lineage does not bind the exact archived inputs')
    parent_grid = parent_artifact['external_distance_grid']
    grid = artifact['external_distance_grid']
    if (grid['filename'] != parent_grid['sha256']+'.json'
            or any(grid[key] != parent_grid[key] for key in ('sha256', 'canonical_sha256'))
            or artifact['fit']['bounds']['distance'] != parent_artifact['fit']['bounds']['distance']
            or artifact['fit']['bounds']['spin_caps'] != parent_artifact['fit']['bounds']['spin_caps']
            or not _digest(proof['producer_revision'])):
        raise ValueError('Cartesian refit must evaluate under the certified parent prior')
    for key in ('method', 'release_id', 'release_version', 'posterior_group', 'source_file_sha256',
                'public_file_sha256', 'public_metadata_sha256'):
        if proof[key] != parent_proof[key]:
            raise ValueError('Cartesian refit public source differs from its certified parent')
    reference = parent_proof['reference_sha256']
    if lineage['route'] == 'exact_parent_reference' and lineage['reference_sha256'] == reference:
        return
    receipt = lineage.get('restaging', {})
    if (lineage['route'] != 'same_public_file_and_group_restaging'
            or proof['method'] != 'public_release_file_checksum_match'
            or lineage['reference_sha256'] == reference
            or receipt.get('original_reference_sha256') != reference
            or receipt.get('public_source_sha256') != proof['source_file_sha256']
            or receipt.get('public_source_group') != proof['posterior_group']
            or not _digest(receipt.get('source_record_sha256'))):
        raise ValueError('Cartesian refit lacks a bound original reference or same-source restaging')


def verify_evaluation_prior(root, artifact):
    """Reject known distance-division errors while keeping the evidence readable."""
    source = artifact['source']
    identity = (artifact['event'], source['source_sha256'], source['source_group'])
    audits = ('collections/precessing/20261102-o4b-cosmo-prior-corrected-v2/native-prior-audit.json',
              'provenance/cartesian_released_distance_prior_audit.json')
    actual = artifact['fit']['bounds']['distance']['kind']
    for path in audits:
        audit = Path(root) / path
        if not audit.is_file():
            continue
        for case in json.loads(audit.read_bytes())['events']:
            audited = (case['event'], case['source_file_sha256'], case['source_group'])
            if audited != identity or case['status'] != 'consistent_with_public_metadata':
                continue
            expected = case['expected_distance_kind_from_public_metadata']
            if actual != expected:
                raise ValueError(f"{artifact['event']} has a verified native distance-prior mismatch "
                                 f"({actual}, expected {expected})")
            return


def enforce_verified_mass_support(root, artifact, model):
    """Apply the exact source total-mass interval in the experimental evaluator."""
    audit = Path(root) / 'provenance/cartesian_native_total_mass_audit.json'
    if not audit.is_file():
        return
    data = json.loads(audit.read_bytes())
    source = artifact['source']
    identity = (artifact['event'], source['source_sha256'], source['source_group'])
    for case in data['events']:
        audited = (case['event'], case['source_file_sha256'], case['source_group'])
        if audited == identity:
            bounds = model['bounds']
            for key, combine in (('mtotal_det_min', max), ('mtotal_det_max', min)):
                expected = data['expected_bounds'][key]
                existing = bounds.get(key)
                bounds[key] = expected if existing is None else combine(expected, existing)
            return


def restore(artifact, grid_directory):
    if grid_directory is None:
        raise ValueError('Cartesian candidates need the checksum-named grids from the population companion')
    return restore_external_distance_grid(artifact, Path(grid_directory))


def evaluate(points, model):
    distance = model['bounds']['distance']
    cosmology = common_cosmology()
    log_dl = np.log(distance['dl'])
    log_pdf = np.asarray(distance['log_pdf_dl'])

    def log_prior_z(z):
        dl = cosmology.luminosity_distance(z).value
        return np.interp(np.log(dl), log_dl, log_pdf) + np.log(dlprime(z, cosmology))

    return log_likelihood(points.reshape(-1, len(COORDINATES)), model, log_prior_z).reshape(points.shape[:-1])

"""Verify and restore candidates in the public full-spin native extension."""
import hashlib
import json
from pathlib import Path

from o4b_recovery import COORDINATES, _inside, _model_passes, _read_bound, _validated_scope, canonical_sha
from public_provenance import require_public_fit

COLLECTION = 'collections/precessing/20261130-public-native-9d-extension-v1'
SCHEMA = 'public-native-9d-extension-v1'
EXPLORATORY = 'exploratory_only'


class Native9DExtension:
    def __init__(self, root, *, collection=COLLECTION):
        self.root = Path(root).resolve()
        self.directory = _inside(self.root, collection)
        self.manifest = json.loads((self.directory / 'manifest.json').read_text())
        if self.manifest['schema'] != SCHEMA:
            raise ValueError('Unknown native 9D extension schema')
        rows = self.manifest['events']
        self.events = {r['event']: r for r in rows}
        if len(rows) != len(self.events):
            raise ValueError('Duplicate native 9D extension event')
        if any(row['availability'] not in {'candidate', EXPLORATORY} for row in rows):
            raise ValueError('Invalid native 9D availability')

    def artifact(self, event):
        row = self.events[event]
        artifact = _read_bound(self.directory, row['fit'])
        proof = require_public_fit(self.root, row['fit']['sha256'], event, artifact=artifact)
        source = _read_bound(self.directory, row['source'])
        model = artifact['fit']
        if (artifact['schema'] != 'public-native-9d-fit-v1' or artifact['event'] != event
                or model['coordinates'] != COORDINATES or source['event'] != event
                or model['mass_chart'] not in {'log_source_chirp_mass', 'log_detector_chirp_mass'}
                or model['source']['event'] != event
                or source['analytic_prior_sha256'] != model['source']['analytic_prior_sha256']
                or source['posterior_group'] != proof['posterior_group']
                or model['source']['posterior_group'] != proof['posterior_group']
                or model['source']['public_sha256'] != proof['source_file_sha256']
                or source['source_file_sha256'] != proof['source_file_sha256']
                or source['reference_sha256'] != proof['reference_sha256']
                or not _model_passes(dict(model, **artifact['coverage']))):
            raise ValueError(f'Native 9D model or public projection binding fails: {event}')
        for index, check in enumerate(row['validations']):
            validation = _read_bound(self.directory, check['record'])
            scope = _validated_scope(validation['cases'])
            if (validation['event'] != event or validation['source'] != model['source']
                    or validation['fit_sha256'] != check['upstream_fit_sha256']
                    or scope != check['scope']):
                raise ValueError(f'Native 9D validation binding fails: {event}')
            if index == 0 and (scope != row['scope']
                               or validation['fit_sha256'] != artifact['upstream_fit_sha256']
                               or validation['producer_sha256'] != proof['producer_revision']):
                raise ValueError(f'Primary 9D validation binds different coefficients: {event}')
        if not row['validations']:
            raise ValueError(f'Native 9D validation is required: {event}')
        return artifact

    def restore_model(self, event, grid_directory, *, allow_exploratory=False):
        if self.events[event]['availability'] == EXPLORATORY and not allow_exploratory:
            raise ValueError(f'Exploratory 9D fit requires explicit access: {event}')
        artifact = self.artifact(event)
        grid = _read_bound(Path(grid_directory), artifact['distance_grid'])
        if set(grid) != {'dl', 'log_pdf_dl'}:
            raise ValueError(f'Invalid native distance grid: {event}')
        model = artifact['fit']
        distance = model['bounds']['distance']
        distance.update(grid)
        # Match the producing serializer, which writes this metadata after the two arrays.
        distance['coordinate_cosmology'] = distance.pop('coordinate_cosmology')
        serialized = (json.dumps(model, indent=2, allow_nan=False) + '\n').encode('utf-8')
        if (canonical_sha(model) != artifact['upstream_model_canonical_sha256']
                or hashlib.sha256(serialized).hexdigest() != artifact['upstream_fit_sha256']):
            raise ValueError(f'Restored coefficients differ from the validated model: {event}')
        return model

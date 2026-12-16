"""Read the scoped GWTC-6 Bilby XPHM coefficient archive."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parent))

from o4b_recovery import COORDINATES, _inside, _read_bound, restore_external_distance_grid
from public_provenance import require_public_fit

COLLECTION = 'collections/precessing/20261216-gwtc6-bilby-xphm-9d-v1'
SCHEMA = 'gwtc6-bilby-xphm-9d-coefficient-archive-v1'
EVALUATOR_MODULES = (
    'geometric_density_v4.py', 'geometric_density.py', 'native.py',
    'precessing_recovery.py', 'rf_density.py', 'rf_transverse_spin.py',
)
SOURCE_PE_DOI = '10.5281/zenodo.24406113'
PRIOR_CASES = {
    f'{prior}/{modifier}'
    for prior in ('native', 'generic_source8_common_source_time_z', 'generic_flat_source9d')
    for modifier in ('none', 'spin_gaussian')
}


class GWTC6XPHMArchive:
    def __init__(self, root, *, collection=COLLECTION):
        self.root = Path(root).resolve()
        self.directory = _inside(self.root, collection)
        self.manifest = json.loads((self.directory / 'manifest.json').read_text())
        rows = self.manifest['events']
        self.events = {row['event']: row for row in rows}
        if (self.manifest['schema'] != SCHEMA or self.manifest['source_pe_doi'] != SOURCE_PE_DOI
                or len(self.events) != len(rows) or len(rows) != self.manifest['expected_events']):
            raise ValueError('Invalid GWTC-6 collection manifest')

    def artifact(self, event):
        row = self.events[event]
        artifact = _read_bound(self.directory, row['fit'])
        proof = require_public_fit(self.root, row['fit']['sha256'], event, artifact=artifact)
        validation = _read_bound(self.directory, artifact['validation'])
        model = artifact['fit']
        cases = {f"{case['prior']}/{case['modifier']}": case['status'] for case in validation['cases']}
        if (artifact['schema'] != SCHEMA or artifact['event'] != event or validation['event'] != event
                or model['coordinates'] != COORDINATES or model['event'] != artifact['source']['superevent']
                or proof['doi'] != SOURCE_PE_DOI or proof['posterior_group'] != artifact['source']['source_group']
                or validation['fit_sha256'] != artifact['upstream_fit_sha256']
                or len(validation['cases']) != len(PRIOR_CASES) or set(cases) != PRIOR_CASES
                or cases != row['cases'] or row['availability'] != 'scoped_candidate'):
            raise ValueError(f'Invalid GWTC-6 model or validation binding: {event}')
        return artifact

    def restore_model(self, event, grid_directory, *, prior_case='native/none'):
        artifact = self.artifact(event)
        status = self.events[event]['cases'][prior_case]
        if status != 'pass_scoped_validation':
            raise ValueError(f'GWTC-6 prior case {prior_case} has status {status}: {event}')
        return restore_external_distance_grid(artifact, grid_directory)

    def log_likelihood(self, event, points, grid_directory, *, prior_case='native/none'):
        """Evaluate one batch in a fresh interpreter with the pinned producer."""
        import numpy as np

        values = np.asarray(points, dtype=float)
        if values.ndim != 2 or values.shape[1] != len(COORDINATES) or not np.isfinite(values).all():
            raise ValueError('Expected finite rows in the nine GWTC-6 coordinates')
        collection = str(self.directory.relative_to(self.root))
        result = subprocess.run(
            [sys.executable, '-I', '-B', str(Path(__file__).resolve()), str(self.root),
             collection, event, str(Path(grid_directory).resolve()), prior_case],
            input=json.dumps(values.tolist(), allow_nan=False),
            text=True, check=True, capture_output=True,
        )
        return np.asarray([float('-inf') if value is None else value
                           for value in json.loads(result.stdout)], dtype=float)


def _evaluate(root, collection, event, grid_directory, prior_case):
    import numpy as np

    archive = GWTC6XPHMArchive(root, collection=collection)
    model = archive.restore_model(event, grid_directory, prior_case=prior_case)
    producer = _inside(archive.directory, 'producer')
    for name in EVALUATOR_MODULES:
        raw = _inside(producer, name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != archive.manifest['producer_sha256'][name]:
            raise ValueError(f'GWTC-6 evaluator checksum mismatch: {name}')
    sys.path.insert(0, str(producer))
    from geometric_density_v4 import WrappedDensity

    points = np.asarray(json.load(sys.stdin), dtype=float).reshape(-1, len(COORDINATES))
    values = WrappedDensity(model).loglikelihood(points)
    return [None if np.isneginf(value) else float(value) for value in values]


if __name__ == '__main__':
    print(json.dumps(_evaluate(*sys.argv[1:]), allow_nan=False))

"""Verify the pinned public file receipts used by two native tidal fits."""
import hashlib
import json
from urllib.parse import urljoin

from public_dcc_provenance import Links
from public_provenance import _contained_file, _digest

METHOD = 'public_versioned_native_file_observation'
DCC_PAGE = 'https://dcc.ligo.org/LIGO-P2000026-v2/public'
DCC_FILE = 'https://dcc.ligo.org/public/0165/P2000026/002/posterior_samples.h5'
WOUTERS_REPOSITORY = 'ThibeauWouters/neural_priors'
WOUTERS_REVISION = '4e5d8eea6151612619280d85bf52abb7e8350ea4'
WOUTERS_PATH = 'final_results/GW170817/bns/default/samples.npz'
WOUTERS_URL = f'https://raw.githubusercontent.com/{WOUTERS_REPOSITORY}/{WOUTERS_REVISION}/{WOUTERS_PATH}'
WOUTERS_API = f'https://api.github.com/repos/{WOUTERS_REPOSITORY}/contents/{WOUTERS_PATH}?ref={WOUTERS_REVISION}'
RELEASES = {
    'GW190425': ('P2000026', 'v2', 'posterior_samples.h5', DCC_FILE, 'PhenomPNRT-HS', DCC_PAGE),
    'GW170817': (WOUTERS_REPOSITORY, WOUTERS_REVISION, 'samples.npz', WOUTERS_URL, WOUTERS_PATH, WOUTERS_API),
}


def require_native_observation(root, proof, metadata):
    event = proof['event']
    if event not in RELEASES:
        raise ValueError('Native public observation route is not pinned for this event')
    release_id, version, filename, url, group, snapshot_url = RELEASES[event]
    expected = {'release_id': release_id, 'release_version': version, 'public_file_name': filename,
                'public_file_url': url, 'posterior_group': group}
    if any(proof.get(key) != value or metadata.get(key) != value for key, value in expected.items()):
        raise ValueError('Native public observation differs from the pinned release or waveform group')
    if (metadata.get('schema') != 'versioned-native-file-observation-v1' or metadata.get('event') != event
            or metadata.get('checksum_authority') != 'observed_https_retrieval'
            or metadata.get('access') != 'public_https_without_authentication'
            or metadata.get('snapshot_url') != snapshot_url
            or not metadata.get('retrieved_at') or not _digest(metadata.get('retriever_sha256'))):
        raise ValueError('Native public observation lacks release or retrieval provenance')
    checksum = {'algorithm': 'sha256', 'value': metadata.get('observed_sha256')}
    if (not _digest(checksum['value']) or proof['public_file_checksum'] != checksum
            or proof.get('observed_file_checksum') != checksum
            or proof['public_file_sha256'] != checksum['value']
            or proof['source_file_sha256'] != checksum['value']):
        raise ValueError('Native source byte digest differs from its public observation')
    snapshot = metadata['snapshot']
    raw = _contained_file(root, snapshot['path'], 'Native public release snapshot').read_bytes()
    if hashlib.sha256(raw).hexdigest() != snapshot['sha256']:
        raise ValueError('Native public release snapshot has changed')
    if event == 'GW190425':
        page = raw.decode('utf-8')
        links = Links()
        links.feed(page)
        if 'P2000026-v2' not in page or url not in {urljoin(snapshot_url, link) for link in links.hrefs}:
            raise ValueError('Public DCC page does not list the pinned GW190425 file')
    else:
        obj = json.loads(raw)
        blob = metadata.get('observed_git_blob_sha1')
        if (not _digest(blob, 40) or obj.get('sha') != blob or obj.get('path') != WOUTERS_PATH
                or obj.get('type') != 'file' or obj.get('download_url') != url
                or obj.get('size') != metadata.get('observed_size')):
            raise ValueError('Public Git object does not match the pinned GW170817 source file')

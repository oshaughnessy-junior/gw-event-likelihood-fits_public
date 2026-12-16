"""Synthetic certificates: a hash-consistent record can still have wrong physics inputs."""
import copy
import hashlib
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from public_provenance import require_public_fit
from public_strain_provenance import canonical
from public_fixture_certificate import install


class Fixture:
    def __init__(self, root):
        self.root = root
        self.event = 'GWsynthetic'
        self.parent = dict(event=self.event, fit=dict(prior_contract=dict(prior='synthetic')))
        parent_ref = self.write('parent.json', self.parent)
        base, _, self.registry = install(root, parent_ref['sha256'], self.event)
        contract = dict(parent_native_prior_contract=copy.deepcopy(self.parent['fit']['prior_contract']),
                        calibration_excluded=True, rho_embedded_in_scalar_likelihood=False)
        self.proof = dict(base, method='public_strain_and_pe_equivalence', used_columns=['x'],
                          public_used_columns_sha256='e' * 64, original_used_columns_sha256='e' * 64,
                          public_prior_sha256=canonical(contract), original_prior_sha256=canonical(contract))
        pe = dict(public_file_sha256='b' * 64, source_container_sha256='b' * 64,
                  posterior_group=base['posterior_group'], used_columns=['x'],
                  public_projection_sha256='e' * 64, source_projection_sha256='e' * 64,
                  public_evidence=dict(ln_bayes_factor=2., ln_evidence_error=.2),
                  duration=32., sampling_frequency=4096.)
        source = dict(detector='H1', GPSstart=1000, duration=32, sampling_rate=16,
                      format='hdf5', url='https://gwosc.org/archive/synthetic.hdf5')
        meta = dict(events={'synthetic': dict(commonName=self.event, strain=[source])})
        row = dict(public_strain=source, public_dataset='strain/Strain', sample_count=32,
                   epoch=1001., dt=1 / 16, slice_start=16,
                   source_strain_samples_sha256='a' * 64, public_strain_samples_sha256='a' * 64,
                   source_psd_values_sha256='d' * 64, public_psd_values_sha256='d' * 64,
                   public_psd_dataset=base['posterior_group'] + '/psds/H1',
                   psd_f0=0, psd_delta_f=1 / 32, psd_length=65536,
                   public_frequency_labels_match=True)
        row.update(channel='H1:SYNTHETIC', frame_sha256='6' * 64, psd_file_sha256='7' * 64)
        settings = dict(calibration_excluded=True, input_files={'H1': {key: row[key] for key in ['channel', 'frame_sha256', 'psd_file_sha256']}})
        self.norm = dict(public_data_only=True, lnZ_Bilby=2., sigma_PE_evidence=.2,
                         mass_prior_volume=3., distance_prior_volume_per_steradian=5.,
                         source_H1_time_prior_width=.2,
                         support_checks=[dict(posterior_support_mass=.9)],
                         public_evidence_source=dict(file_sha256='b' * 64, url=base['public_file_url']))
        self.witness = dict(schema='public-strain-pe-input-witness-v1', parent_fit=parent_ref,
                            used_prior_contract=contract,
                            public_pe_extract=self.write('pe.json', pe),
                            public_event_metadata=self.write('event.json', meta),
                            likelihood_settings=self.write('settings.json', settings),
                            public_event_metadata_url='https://gwosc.org/eventapi/json/synthetic/',
                            detectors={'H1': row})
        self.model = dict(schema='gw241011-bounded-tail-suppression-v1',
                          parent_fit=copy.deepcopy(self.parent['fit']), likelihood_detectors=['H1'],
                          offset_ILE_minus_parent=2 + math.log(3) + math.log(5) + math.log(.2) - math.log(.9))
        self.refresh()

    def write(self, name, value):
        path = self.root / name
        path.write_text(json.dumps(value))
        return dict(path=name, sha256=hashlib.sha256(path.read_bytes()).hexdigest())

    def refresh(self):
        nr = self.write('norm.json', self.norm)
        self.witness['public_normalization'] = nr
        wr = self.write('witness.json', self.witness)
        self.model.update(public_input_witness_sha256=wr['sha256'], source_files={'norm': nr['sha256']})
        self.artifact = dict(event=self.event, fit=self.model)
        ref = self.write('fit.json', self.artifact)
        self.proof.update(fit_sha256=ref['sha256'], fit_artifact=ref, likelihood_input_witness=wr)
        pr = self.write('strain-proof.json', self.proof)
        registry = copy.deepcopy(self.registry)
        registry['certificates'].append(dict(event=self.event, fit_sha256=ref['sha256'], evidence=pr))
        (self.root / 'provenance/public_data_certificates.json').write_text(json.dumps(registry))

    def check(self):
        return require_public_fit(self.root, self.proof['fit_sha256'], self.event, artifact=self.artifact)


class StrainProvenanceTest(unittest.TestCase):
    def test_complete_synthetic_public_input_chain_passes(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = Fixture(Path(tmp))
            self.assertEqual(f.check()['method'], 'public_strain_and_pe_equivalence')

    def test_semantic_errors_fail_even_when_every_checksum_is_rebound(self):
        cases = [
            ('evidence', lambda f: f.norm.update(lnZ_Bilby=2.001), 'non-public evidence'),
            ('gauge', lambda f: f.model.update(offset_ILE_minus_parent=f.model['offset_ILE_minus_parent'] + .001), 'gauge differs'),
            ('strain', lambda f: f.witness['detectors']['H1'].update(public_strain_samples_sha256='f' * 64), 'equivalence fails'),
            ('coverage', lambda f: f.witness.update(detectors={}), 'detector inputs'),
            ('alignment', lambda f: f.witness['detectors']['H1'].update(slice_start=17), 'alignment mismatch'),
            ('input-binding', lambda f: f.witness['detectors']['H1'].update(channel='H1:OTHER'), 'likelihood inputs'),
            ('prior', lambda f: f.model['parent_fit'].update(prior_contract={'prior': 'different'}), 'parent differs'),
            ('parent-only', lambda f: f.proof.update(method='public_release_file_checksum_match'), 'strain-and-PE'),
        ]
        for name, mutate, error in cases:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                fixture = Fixture(Path(tmp))
                mutate(fixture)
                fixture.refresh()
                with self.assertRaisesRegex(ValueError, error):
                    fixture.check()


if __name__ == '__main__':
    unittest.main()

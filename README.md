# Gravitational-wave event likelihood fits

Fitted likelihood models for gravitational-wave events, built from public posterior
releases. Each fit is bound to its public source file by a certificate in
`provenance/public_data_certificates.json`.

The coefficient tree excludes posterior samples, distance grids and integration banks.
A fit's validation record states whether it passed its declared checks. Failures are kept.

The records are exported from a private working repository. Host paths in them are replaced by
`<host-path>/` and the file name, and sha256 bindings name the cleaned files.
`EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

Promoted proofs name the draft proofs they came from (`promoted_from`); the drafts are included
and the verifier compares each promoted proof with its draft. This repository has no git history
from the working repository, so a draft cannot be traced to the commit named in `promoted_from`.

## Collections

| Collection | Fits |
|---|---:|
| [precessing/20261102-o4b-cosmo-prior-corrected-v2](collections/precessing/20261102-o4b-cosmo-prior-corrected-v2/README.md) | 104 |
| [precessing/20261130-public-native-9d-extension-v1](collections/precessing/20261130-public-native-9d-extension-v1/README.md) | 11 |
| [precessing/20261216-gwtc6-bilby-xphm-9d-v1](collections/precessing/20261216-gwtc6-bilby-xphm-9d-v1/README.md) | 68 |
| [quasicircular/20261031-public-nativecdf-4d-v1](collections/quasicircular/20261031-public-nativecdf-4d-v1/README.md) | 5 |
| [quasicircular/20261109-public-base8-4d-gwtc41-v1](collections/quasicircular/20261109-public-base8-4d-gwtc41-v1/README.md) | 7 |
| [quasicircular/20261109-public-base8-4d-jointv2-v1](collections/quasicircular/20261109-public-base8-4d-jointv2-v1/README.md) | 38 |
| [quasicircular/20261109-public-base8-4d-v1](collections/quasicircular/20261109-public-base8-4d-v1/README.md) | 2 |
| [quasicircular/20261110-public-base8-4d-paper2-v1](collections/quasicircular/20261110-public-base8-4d-paper2-v1/README.md) | 48 |
| [quasicircular/20261110-public-longem-4d-v1](collections/quasicircular/20261110-public-longem-4d-v1/README.md) | 203 |
| [quasicircular/20261130-gwtc41-native-geometric4-v1](collections/quasicircular/20261130-gwtc41-native-geometric4-v1/README.md) | 2 |
| [quasicircular/20261130-population-native-followups-v1](collections/quasicircular/20261130-population-native-followups-v1/README.md) | 3 |
| [quasicircular/20261130-public-longem-component-refits-v1](collections/quasicircular/20261130-public-longem-component-refits-v1/README.md) | 2 |
| [quasicircular/20261130-public-longem-component-sweep-v1](collections/quasicircular/20261130-public-longem-component-sweep-v1/README.md) | 12 |
| [quasicircular/20261130-public-longem-ranked-xpnr-v1](collections/quasicircular/20261130-public-longem-ranked-xpnr-v1/README.md) | 2 |
| [quasicircular/20261130-public-longem-waveform-replacements-v1](collections/quasicircular/20261130-public-longem-waveform-replacements-v1/README.md) | 3 |
| [quasicircular/20261201-gw190720-gwtc21-native-xphm-v1](collections/quasicircular/20261201-gw190720-gwtc21-native-xphm-v1/README.md) | 1 |
| [quasicircular/20261201-gwtc41-native-detector-correction-v1](collections/quasicircular/20261201-gwtc41-native-detector-correction-v1/README.md) | 2 |
| [quasicircular/20261201-gwtc41-native-detector-geometric4-v1](collections/quasicircular/20261201-gwtc41-native-detector-geometric4-v1/README.md) | 2 |
| [quasicircular/20261201-gwtc50-fixed-pair-correction-v1](collections/quasicircular/20261201-gwtc50-fixed-pair-correction-v1/README.md) | 4 |
| [quasicircular/20261201-gwtc50-native-correction-v1](collections/quasicircular/20261201-gwtc50-native-correction-v1/README.md) | 2 |
| [quasicircular/20261201-manning-native-fixed-pair-v1](collections/quasicircular/20261201-manning-native-fixed-pair-v1/README.md) | 4 |
| [quasicircular/20261201-manning-tphm-native-histogram-v1](collections/quasicircular/20261201-manning-tphm-native-histogram-v1/README.md) | 2 |
| [quasicircular/20261201-manning-tphm-native-spline-v1](collections/quasicircular/20261201-manning-tphm-native-spline-v1/README.md) | 1 |
| [quasicircular/20261201-nrsurcat-detector-spline-v1](collections/quasicircular/20261201-nrsurcat-detector-spline-v1/README.md) | 1 |
| [quasicircular/20261201-nrsurcat1-native-fixed-pair-v1](collections/quasicircular/20261201-nrsurcat1-native-fixed-pair-v1/README.md) | 6 |
| [quasicircular/20261201-o4a-detector-spline-v1](collections/quasicircular/20261201-o4a-detector-spline-v1/README.md) | 3 |
| [quasicircular/20261201-o4a-native-spintaylor-v1](collections/quasicircular/20261201-o4a-native-spintaylor-v1/README.md) | 6 |
| [quasicircular/20261201-o4a-native-waveform-detector-histogram-v1](collections/quasicircular/20261201-o4a-native-waveform-detector-histogram-v1/README.md) | 2 |
| [quasicircular/20261201-o4a-native-waveform-detector-spline-v1](collections/quasicircular/20261201-o4a-native-waveform-detector-spline-v1/README.md) | 2 |
| [quasicircular/20261201-o4a-native-waveform-source-histogram-v1](collections/quasicircular/20261201-o4a-native-waveform-source-histogram-v1/README.md) | 2 |
| [quasicircular/20261201-o4b-corrected-source-histogram-part2-v1](collections/quasicircular/20261201-o4b-corrected-source-histogram-part2-v1/README.md) | 4 |
| [quasicircular/20261201-o4b-detector-spline-v1](collections/quasicircular/20261201-o4b-detector-spline-v1/README.md) | 3 |
| [quasicircular/20261201-o4b-native-spintaylor-v1](collections/quasicircular/20261201-o4b-native-spintaylor-v1/README.md) | 5 |
| [quasicircular/20261201-o4b-native-waveform-detector-histogram-v1](collections/quasicircular/20261201-o4b-native-waveform-detector-histogram-v1/README.md) | 3 |
| [quasicircular/20261201-o4b-native-waveform-detector-spline-v1](collections/quasicircular/20261201-o4b-native-waveform-detector-spline-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-fixed-detector-o3-24094073-v1](collections/quasicircular/20261201-population-native-fixed-detector-o3-24094073-v1/README.md) | 3 |
| [quasicircular/20261201-population-native-fixed-detector-o3-6513631-v1](collections/quasicircular/20261201-population-native-fixed-detector-o3-6513631-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-fixed-detector-o3-8115310-v1](collections/quasicircular/20261201-population-native-fixed-detector-o3-8115310-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-fixed-detector-o4a-16053484-v1](collections/quasicircular/20261201-population-native-fixed-detector-o4a-16053484-v1/README.md) | 4 |
| [quasicircular/20261201-population-native-fixed-detector-o4b-20348005-v1](collections/quasicircular/20261201-population-native-fixed-detector-o4b-20348005-v1/README.md) | 6 |
| [quasicircular/20261201-population-native-fixed-detector-o4b-20348006-v1](collections/quasicircular/20261201-population-native-fixed-detector-o4b-20348006-v1/README.md) | 2 |
| [quasicircular/20261201-population-native-fixed-historical-o3-1-24094073-v1](collections/quasicircular/20261201-population-native-fixed-historical-o3-1-24094073-v1/README.md) | 3 |
| [quasicircular/20261201-population-native-fixed-historical-o3-1-8115310-v1](collections/quasicircular/20261201-population-native-fixed-historical-o3-1-8115310-v1/README.md) | 3 |
| [quasicircular/20261201-population-native-fixed-historical-o3-2-22685054-v1](collections/quasicircular/20261201-population-native-fixed-historical-o3-2-22685054-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-fixed-historical-o3-2-24094073-v1](collections/quasicircular/20261201-population-native-fixed-historical-o3-2-24094073-v1/README.md) | 2 |
| [quasicircular/20261201-population-native-fixed-historical-o3-2-6513631-v1](collections/quasicircular/20261201-population-native-fixed-historical-o3-2-6513631-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-fixed-historical-o3-2-8115310-v1](collections/quasicircular/20261201-population-native-fixed-historical-o3-2-8115310-v1/README.md) | 2 |
| [quasicircular/20261201-population-native-fixed-historical-o4a-1-16053484-v1](collections/quasicircular/20261201-population-native-fixed-historical-o4a-1-16053484-v1/README.md) | 8 |
| [quasicircular/20261201-population-native-fixed-historical-o4a-2-16053484-v1](collections/quasicircular/20261201-population-native-fixed-historical-o4a-2-16053484-v1/README.md) | 8 |
| [quasicircular/20261201-population-native-fixed-historical-o4a-3-16053484-v1](collections/quasicircular/20261201-population-native-fixed-historical-o4a-3-16053484-v1/README.md) | 8 |
| [quasicircular/20261201-population-native-fixed-historical-o4a-4-16053484-v1](collections/quasicircular/20261201-population-native-fixed-historical-o4a-4-16053484-v1/README.md) | 8 |
| [quasicircular/20261201-population-native-fixed-historical-o4a-5-16053484-v1](collections/quasicircular/20261201-population-native-fixed-historical-o4a-5-16053484-v1/README.md) | 8 |
| [quasicircular/20261201-population-native-fixed-historical-o4a-6-16053484-v1](collections/quasicircular/20261201-population-native-fixed-historical-o4a-6-16053484-v1/README.md) | 4 |
| [quasicircular/20261201-population-native-fixed-nrsur-1-8115310-v1](collections/quasicircular/20261201-population-native-fixed-nrsur-1-8115310-v1/README.md) | 7 |
| [quasicircular/20261201-population-native-fixed-nrsur-2-8115310-v1](collections/quasicircular/20261201-population-native-fixed-nrsur-2-8115310-v1/README.md) | 7 |
| [quasicircular/20261201-population-native-fixed-nrsur-3-8115310-v1](collections/quasicircular/20261201-population-native-fixed-nrsur-3-8115310-v1/README.md) | 7 |
| [quasicircular/20261201-population-native-fixed-nrsur-4-8115310-v1](collections/quasicircular/20261201-population-native-fixed-nrsur-4-8115310-v1/README.md) | 7 |
| [quasicircular/20261201-population-native-fixed-o4a-1-16053484-v1](collections/quasicircular/20261201-population-native-fixed-o4a-1-16053484-v1/README.md) | 6 |
| [quasicircular/20261201-population-native-fixed-o4a-2-16053484-v1](collections/quasicircular/20261201-population-native-fixed-o4a-2-16053484-v1/README.md) | 6 |
| [quasicircular/20261201-population-native-fixed-o4b-20348005-v1](collections/quasicircular/20261201-population-native-fixed-o4b-20348005-v1/README.md) | 9 |
| [quasicircular/20261201-population-native-fixed-published-o3-22685054-v1](collections/quasicircular/20261201-population-native-fixed-published-o3-22685054-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-fixed-published-o3-24094073-v1](collections/quasicircular/20261201-population-native-fixed-published-o3-24094073-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-fixed-published-o3-6513631-v1](collections/quasicircular/20261201-population-native-fixed-published-o3-6513631-v1/README.md) | 6 |
| [quasicircular/20261201-population-native-gw190426-dcc-pn-v1](collections/quasicircular/20261201-population-native-gw190426-dcc-pn-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-legacy-GW200105_162426-v1](collections/quasicircular/20261201-population-native-legacy-GW200105_162426-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-legacy-GW231223_202619-v1](collections/quasicircular/20261201-population-native-legacy-GW231223_202619-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-legacy-GW240916_184352-v1](collections/quasicircular/20261201-population-native-legacy-GW240916_184352-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-observed-GW170817-v1](collections/quasicircular/20261201-population-native-observed-GW170817-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-observed-GW190425-v1](collections/quasicircular/20261201-population-native-observed-GW190425-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-residual-GW190924_021846-v1](collections/quasicircular/20261201-population-native-residual-GW190924_021846-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-residual-GW190930_133541-v1](collections/quasicircular/20261201-population-native-residual-GW190930_133541-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-residual-GW191127_050227-v1](collections/quasicircular/20261201-population-native-residual-GW191127_050227-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-residual-GW230529_181500-v1](collections/quasicircular/20261201-population-native-residual-GW230529_181500-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-residual-GW230814_230901-v1](collections/quasicircular/20261201-population-native-residual-GW230814_230901-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-residual-GW230904_051013-v1](collections/quasicircular/20261201-population-native-residual-GW230904_051013-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-residual-GW231014_040532-v1](collections/quasicircular/20261201-population-native-residual-GW231014_040532-v1/README.md) | 1 |
| [quasicircular/20261201-population-native-residual-GW231026_130704-v1](collections/quasicircular/20261201-population-native-residual-GW231026_130704-v1/README.md) | 1 |

## Loading a fit

Run from the repository root. Each collection README states its
coordinates, priors, scope and the acknowledgments its reader requires.

```python
import sys
sys.path.insert(0, 'src')
from collection_registry import Collection
c = Collection('.', 'quasicircular/20261109-public-base8-4d-jointv2-v1')
# Source chirp mass, symmetric mass ratio, effective spin, and redshift.
logL = c.log_likelihood('GW150914_095045', [[29, 0.24, 0.02, 0.09]],
                        allow_candidate=True, allow_scoped=True, acknowledge_source_issues=True)
print(logL)
```

```python
import sys
sys.path.insert(0, 'src')
from o4b_recovery import O4bRecoveryArchive
a = O4bRecoveryArchive('.', collection='collections/precessing/20261102-o4b-cosmo-prior-corrected-v2')
event = next(e for e, row in a.events.items() if 'fit' in row)
artifact = a.artifact(event, allow_candidate=True, acknowledge_source_issues=True)
```

Restoring a full 9D model needs distance grids that are not distributed here.

For the original 267-event Paper 2 population roster, unpack [roboto2-population9-distance-validation-v2.zip](https://github.com/oshaughnessy-junior/gw-event-likelihood-fits_public/releases/download/v1.2.0/roboto2-population9-distance-validation-v2.zip).
SHA256: `17470ecf4addff35cea32eca30e6f19fc66c664f9b2549ded6e1902e04acc6f3`.
The reader isolates each fit's producer in
its own process and verifies fit, grid and producer digests.

```sh
PYTHONPATH=src python -m population9_evaluate check --bundle /path/to/companion --acknowledge-native-scope
```

The final Paper 2 curve substitutes 20 experimental waveform fits. Those fits,
the complete paired Figure 9 fit set and the targeted GW241011 replay are
tracked in the private paper snapshot.

The synthetic queries check evaluator reproducibility. The archived held-out PE
comparisons provide the scientific recovery tests. The reader also needs Astropy.

The native full-spin extension provides a chart-aware evaluator and an exact
distance-grid rebuilder. See its collection README for use and validation scope.
This extension additionally requires astropy.

The [companion Zenodo dataset](https://doi.org/10.5281/zenodo.25303268) archives the release companions.

## Verifying

```sh
python tools/check_public_data.py
python tools/check_collections.py --collection quasicircular/20261031-public-nativecdf-4d-v1
python tools/check_collections.py --collection quasicircular/20261109-public-base8-4d-gwtc41-v1
python tools/check_collections.py --collection quasicircular/20261109-public-base8-4d-jointv2-v1
python tools/check_collections.py --collection quasicircular/20261109-public-base8-4d-v1
python tools/check_collections.py --collection quasicircular/20261110-public-base8-4d-paper2-v1
python tools/check_collections.py --collection quasicircular/20261110-public-longem-4d-v1
python tools/check_collections.py --collection quasicircular/20261130-gwtc41-native-geometric4-v1
python tools/check_collections.py --collection quasicircular/20261130-population-native-followups-v1
python tools/check_collections.py --collection quasicircular/20261130-public-longem-component-refits-v1
python tools/check_collections.py --collection quasicircular/20261130-public-longem-component-sweep-v1
python tools/check_collections.py --collection quasicircular/20261130-public-longem-ranked-xpnr-v1
python tools/check_collections.py --collection quasicircular/20261130-public-longem-waveform-replacements-v1
python tools/check_collections.py --collection quasicircular/20261201-gw190720-gwtc21-native-xphm-v1
python tools/check_collections.py --collection quasicircular/20261201-gwtc41-native-detector-correction-v1
python tools/check_collections.py --collection quasicircular/20261201-gwtc41-native-detector-geometric4-v1
python tools/check_collections.py --collection quasicircular/20261201-gwtc50-fixed-pair-correction-v1
python tools/check_collections.py --collection quasicircular/20261201-gwtc50-native-correction-v1
python tools/check_collections.py --collection quasicircular/20261201-manning-native-fixed-pair-v1
python tools/check_collections.py --collection quasicircular/20261201-manning-tphm-native-histogram-v1
python tools/check_collections.py --collection quasicircular/20261201-manning-tphm-native-spline-v1
python tools/check_collections.py --collection quasicircular/20261201-nrsurcat-detector-spline-v1
python tools/check_collections.py --collection quasicircular/20261201-nrsurcat1-native-fixed-pair-v1
python tools/check_collections.py --collection quasicircular/20261201-o4a-detector-spline-v1
python tools/check_collections.py --collection quasicircular/20261201-o4a-native-spintaylor-v1
python tools/check_collections.py --collection quasicircular/20261201-o4a-native-waveform-detector-histogram-v1
python tools/check_collections.py --collection quasicircular/20261201-o4a-native-waveform-detector-spline-v1
python tools/check_collections.py --collection quasicircular/20261201-o4a-native-waveform-source-histogram-v1
python tools/check_collections.py --collection quasicircular/20261201-o4b-corrected-source-histogram-part2-v1
python tools/check_collections.py --collection quasicircular/20261201-o4b-detector-spline-v1
python tools/check_collections.py --collection quasicircular/20261201-o4b-native-spintaylor-v1
python tools/check_collections.py --collection quasicircular/20261201-o4b-native-waveform-detector-histogram-v1
python tools/check_collections.py --collection quasicircular/20261201-o4b-native-waveform-detector-spline-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-detector-o3-24094073-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-detector-o3-6513631-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-detector-o3-8115310-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-detector-o4a-16053484-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-detector-o4b-20348005-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-detector-o4b-20348006-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-historical-o3-1-24094073-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-historical-o3-1-8115310-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-historical-o3-2-22685054-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-historical-o3-2-24094073-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-historical-o3-2-6513631-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-historical-o3-2-8115310-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-historical-o4a-1-16053484-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-historical-o4a-2-16053484-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-historical-o4a-3-16053484-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-historical-o4a-4-16053484-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-historical-o4a-5-16053484-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-historical-o4a-6-16053484-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-nrsur-1-8115310-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-nrsur-2-8115310-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-nrsur-3-8115310-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-nrsur-4-8115310-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-o4a-1-16053484-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-o4a-2-16053484-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-o4b-20348005-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-published-o3-22685054-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-published-o3-24094073-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-fixed-published-o3-6513631-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-gw190426-dcc-pn-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-legacy-GW200105_162426-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-legacy-GW231223_202619-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-legacy-GW240916_184352-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-observed-GW170817-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-observed-GW190425-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-residual-GW190924_021846-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-residual-GW190930_133541-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-residual-GW191127_050227-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-residual-GW230529_181500-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-residual-GW230814_230901-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-residual-GW230904_051013-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-residual-GW231014_040532-v1
python tools/check_collections.py --collection quasicircular/20261201-population-native-residual-GW231026_130704-v1
python -m unittest discover -s tests
```

`EXPORT_MANIFEST.json` lists the sha256 of every file and the source commit.
Requires Python 3 with numpy and scipy.

## Citation and license

Exported from commit `89e6949e74d353af6848faedfc3dfe9dbe98aff9` (tag `public-export-v1.2.0`) of the private working repository.

Cite the fits with `CITATION.cff`. Fit release DOI: pending.
Companion paper: [Likelihood reconstruction with RIFT (LIGO-P2600648)](https://dcc.ligo.org/LIGO-P2600648).
License: CC BY 4.0 (`LICENSE`).

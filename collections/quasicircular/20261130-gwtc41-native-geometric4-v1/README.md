# GWTC-4.1 native Geometric4 likelihoods

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

This edition contains GW230911_195324 with SEOBNRv5PHM and GW231226_101520
with NRSur7dq4. Each fit uses a single waveform group in the published
GWTC-4.1 posterior. The certificates pin the exact release record and file.
[GWTC-4.1 PE release](https://zenodo.org/records/20275769).

The physical measure is dMc_source dEta d3Chi_1 d3Chi_2 dz. Both spins use
orbital Cartesian axes at their recorded reference frequency. The ratio
retains the generating distance prior and native conditional PE nuisance
measure. It has an arbitrary event-level normalization. Its validated
domain is the native unmodified PE prior and its sampled physical support.

The validation files record disjoint original-group holdouts, two
integration banks, 36 pairwise diagnostics at two resolutions, and nine
conditional comparisons. The weighted Jensen–Shannon divergence is in bits.
Each pairwise result includes eight complementary reference splits. The
reported split range serves as a descriptive comparison.

The aligned projections retain source chirp mass, symmetric mass ratio,
effective aligned spin and redshift. They are derived posterior diagnostics
under the native conditional PE measure. The validation records give the
archive member and SHA256 for each projection.

## Evaluation

Use Python with NumPy, SciPy, Astropy and scikit-learn. Add this collection's
`producer` directory and the repository's `src` directory to `PYTHONPATH`.
The runtime verifies those producer modules before evaluation. Obtain the
named distance-grid JSON files from the CIT campaign archive directory
`canonical-gwtc41-intake/grids/`. The runtime checks their exact bytes and
restores the validated model before computing the likelihood.

```python
import numpy as np
from collection_registry import Collection

collection = Collection(repo_root, "quasicircular/20261130-gwtc41-native-geometric4-v1")
log_likelihood = collection.log_likelihood(
    event, np.asarray(physical_points),
    grid_directory=grid_directory,
    allow_scoped=True,
    acknowledge_source_issues=True,
)
```

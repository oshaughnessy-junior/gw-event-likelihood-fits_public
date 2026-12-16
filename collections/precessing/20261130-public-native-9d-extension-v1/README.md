# Public full-spin native fit extension

This collection covers events outside the O4b Figure 3 cohort. Each fit uses a checksum-matched production PE file. The manifest binds the coefficients to their public waveform group and validation records.

The collection contains ten scoped candidates and one exploratory fit. Nine candidates pass only the native checks. GW190926_050336 also passes the common-redshift checks. Where multiple split records pass, they repartition the same public PE. They provide a sensitivity check across splits of that data.

GW230911_195324 missed the native spin-modified check on the initial split. The rerun changed the component search and repartitioned the same PE. Both rounds examined full-PE diagnostics. The seed-819 results remain available as exploratory evidence and require explicit access when loading the model.

## What the prior checks test

Native recovery asks whether the fitted posterior reproduces the released PE under its own analysis prior. We check the native posterior and repeat the comparison with a spin-Gaussian modifier.

The common-redshift test divides out the native retained prior, including its mass, spin and distance factors. It applies a prior flat in retained source-frame mass and spin coordinates and proportional to comoving volume per unit source time in redshift, within the released support. Heavy reweighting can concentrate the result in a few original intrinsic groups. The effective-group count is a diagnostic of that concentration. The threshold of 1,000 is the operating point for this validation protocol. Evaluations also require agreement in shape and stable numerical normalization.

## Restore a fit

From the repository root, reconstruct the grids in a working directory outside the repository. This requires NumPy, SciPy and Astropy.

```sh
python tools/rebuild_native_9d_grids.py --out /path/to/distance-grids
```

The rebuilder checks the SHA256 of every grid and verifies exact restoration of the model used in validation. The producing environment used NumPy 2.4.6, SciPy 1.17.1 and Astropy 7.2.0. The grid bytes can also differ by architecture. Extract the exact grid companion `roboto2-native-9d-extension-distance-priors-v1.zip` to the grid directory. Its SHA256 is `94315f3ad9b4c8d9bbd6e8929055983284cfa5464f362b1ecf2bdd80b53d9620`.

Run Python with the repository's `src` directory on `PYTHONPATH`.

```python
from native_9d_extension import Native9DExtension
from native_9d_runtime.geometric_density_v4 import WrappedDensity

archive = Native9DExtension(".")
event = "GW190926_050336"
scope = archive.events[event]["scope"]
model = archive.restore_model(event, "/path/to/distance-grids")
evaluator = WrappedDensity(model)
# evaluator.loglikelihood(points) expects rows in the model's coordinate order.
```

The inputs are source-frame chirp mass, symmetric mass ratio, the two Cartesian spin vectors in the orbital-angular-momentum frame at the model's reference frequency, and redshift. The Gaussian proposal and tree correction apply the fitted mass chart internally.

The returned log likelihood retains the source analysis's conditional nuisance priors and an undetermined event-specific additive constant. Check the manifest scope before applying a population prior. The open fitting chart excludes the exact zero-transverse-spin slice and returns negative infinity there. An aligned-spin calculation needs its own validated slice or likelihood.

GW230911_195324 requires `allow_exploratory=True`. Its scope records the numerical outcomes of the adaptive rerun.

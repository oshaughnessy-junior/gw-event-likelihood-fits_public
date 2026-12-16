# GWTC-6 Bilby XPHM 9D fits

> [!WARNING]
> **Low component-spin and exact-zero population use are unvalidated for all
> 68 events in this edition.** The event rows in [the manifest](manifest.json)
> carry both validation statuses. The effective-spin Gaussian reweighting
> case can give high weight to systems with two large, cancelling spins.
> The likelihood evaluator returns negative infinity on the exact-zero
> boundary of its chart. This value must not be used as evidence against
> a zero-spin population component. Use independently validated direct
> likelihoods and a matching selection model for those analyses.

The 68 fits use the final released Bilby IMRPhenomXPHM-SpinTaylor analysis
for each event in this edition. The certificates bind each fit to the
corresponding versioned [LVK GWTC-6.0 PE file](https://doi.org/10.5281/zenodo.24406113).
The manifest preserves the multiband group's distinct label in its source
proof. The event names follow the public PE filenames. GW250207_115645
passed both native-prior cases. All four generic-prior cases for this
event had insufficient effective samples.

The fit coordinates are source-frame chirp mass, symmetric mass ratio,
the six Cartesian spin components, and redshift. The model records its
distance measure, bounds, nuisance scope and normalization. The coefficients
are scoped candidates. Read each event's case status before reweighting.

| Validation prior | Passed, unmodified | Passed, Gaussian spin modifier |
| --- | ---: | ---: |
| Native | 68 of 68 | 67 of 68 |
| Generic source 8D, common source-time redshift | 18 of 68 | 13 of 68 |
| Generic flat source 9D | 10 of 68 | 7 of 68 |

The remaining cases failed or had insufficient effective samples. The
event records retain both outcomes. The modifier is a Gaussian weight in
\(\chi_{\rm eff}\) with width 0.2. It allows large component spins that
cancel in effective spin. Population runs with selection effects,
a point mass at zero spin, and targeted fixed-distance RIFT likelihood
checks are outside the validation scope of this edition.

The companion `gwtc6-bilby-xphm-9d-v1-distance-priors-68.zip` supplies the
tabulated distance-prior arrays used by the fitted models. Extract it into a separate directory and pass that directory to the reader. The reader
checks the companion's event files against the fit manifest before
restoring coefficients. These arrays describe the PE prior. Direct
distance likelihoods need separate evidence.

Companion SHA256 is `bed582c0c44ede363d6acdc5f5e9aa76a97835d720778e0906e0ea0b12fa4e09`.

```python
import sys
sys.path.insert(0, "src")
from gwtc6_xphm_archive import GWTC6XPHMArchive

archive = GWTC6XPHMArchive(".")
event = next(iter(archive.events))
artifact = archive.artifact(event)
model = archive.restore_model(event, "/path/to/distance-priors", prior_case="native/none")
```

Install NumPy, SciPy, Astropy and scikit-learn to evaluate the fit.
The reader starts a fresh Python process, verifies the producer module
hashes and isolates its chart from other collections. Pass a batch of
points to amortize the interpreter startup.

```python
log_likelihood = archive.log_likelihood(event, points, "/path/to/distance-priors")
```

The evaluator accepts an array of shape `(n, 9)` in the coordinate order
above and returns relative log likelihoods with an event-dependent
constant. The fitting chart excludes exact zero spin and some other
boundaries. Its negative-infinity sentinel there is a chart convention.

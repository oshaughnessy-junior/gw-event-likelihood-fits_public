# Long-EM mixture-component refits

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

This collection supplies replacements for GW230627_015337 and GW240925_005809
in the [203-event long-EM catalog](../20261110-public-longem-4d-v1/README.md).
The manifest binds the baseline artifact for each replacement. For Figure 3,
use the replacements for these two events and the original catalog for all
other events. The separate Paper 2 population fit selection uses its existing
edition.

The original eight-component fits pass the recovery limits. We screen for
a native marginal that exceeds the same-source training-versus-holdout
comparison in JS and KS on each intrinsic-group split. We use 16 components
when the flagged marginal JS improves on each split and the candidate passes
all declared recovery checks. The public reference rows, prior, and fitting
procedure are the same. The source and fit digests are recorded for every
replacement. These checks measure recovery of the released PE.

`component_comparison.json` records the baseline screen for all events and
the comparison outcomes for the five Figure 3 outliers with trial fits.
The other screen results identify events for candidate evaluation. The
three sampling-limited outliers keep their eight-component fits.

The standalone public export supports loading and verification. To replay
the screen and fits, use the fit-source checkout and run
`python tools/build_longem_component_refits.py` there. Supply
`--paper-repo` and `--input-manifest` to run the missing trials through the
original fitter. Use `--events` to limit trials and comparisons to named events. Then the builder selects and packages verified candidates
under `--collection-id`. It also accepts precomputed trials at
`k16_s{73,101,202}/EVENT` beneath `--candidates`. Existing editions stay
immutable. Model and bank hashes identify the archived validation outputs.
PE rows and integration banks stay out of Git.

Verify with `python tools/check_collections.py --collection
quasicircular/20261130-public-longem-component-refits-v1`.

The trial runs and banks are archived on CIT under
`<host-path>/component_refits_20261130_v1`.

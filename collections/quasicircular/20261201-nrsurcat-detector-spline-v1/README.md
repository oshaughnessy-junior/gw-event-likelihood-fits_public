# GW190929 NRSurCat-1 detector-chart spline recovery

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

GW190929_012149 uses the exact public NRSurCat-1 `Bilby:NRSur7dq4`
posterior group. The fit uses a detector-frame chirp-mass chart and a
bounded smooth correction. The evaluation measure retains source-frame
chirp mass, symmetric mass ratio, both Cartesian spins and redshift with
the recorded native nuisance priors.

Both original-group splits pass native, conditional and all 36 physical-pair
comparisons. The independent repeat receipt binds its own coefficients.
The aligned projection describes the derived 9D native-prior posterior and
inherits its conditional PE measure.

Set `PYTHONPATH` to this collection's `producer/` and use the external grid
in `canonical-nrsurcat-spline-intake/grids/` on CIT.

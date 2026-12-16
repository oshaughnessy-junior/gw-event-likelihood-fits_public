# O4b detector-chart spline recovery

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

GW240514_121713, GW240615_113620 and GW240621_214041 retain the exact public NRSur7dq4
groups of the prior-corrected O4b edition. The detector-frame chirp-mass
chart and continuous bounded correction are internal fit choices. The
likelihood uses source-frame chirp mass, symmetric mass ratio, both
Cartesian spins and redshift, with the recorded native nuisance priors.

All three fits pass native, conditional, and all 36 physical-pair comparisons
on two original-group partitions. The main receipt binds the selected
coefficients, and the repeat receipt binds its own independently fitted
coefficients and holdout. The aligned-spin files are derived native
posterior projections with the inherited conditional PE measure.

For evaluation, set `PYTHONPATH` to this collection's `producer/` and use
the external grids in `canonical-o4b-spline-intake/grids/` on CIT.

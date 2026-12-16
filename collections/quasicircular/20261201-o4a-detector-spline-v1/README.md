# O4a detector-chart spline recovery

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

These three GWTC-5.0 population events use their exact GWTC-4.0 public PE
waveform groups. The release filenames and checksum witnesses are recorded
in each fit's certificate. The fit uses a detector-frame chirp-mass chart
with a bounded smooth correction. Its evaluation measure uses source-frame
chirp mass, symmetric mass ratio, both Cartesian spins and redshift with the
recorded native nuisance priors.

The native, conditional and 36 physical-pair comparisons pass on two
original-group partitions. Each repeat receipt binds its own fitted
coefficients. The aligned-spin projections inherit the 9D conditional PE
measure and describe recovery under the corresponding native prior.

For evaluation, set `PYTHONPATH` to this collection's `producer/` and use
the external grids in `canonical-o4a-spline-intake/grids/` on CIT.

# GWTC-5.0 fixed-fit pairwise correction batch

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

These four source-chart refits use the same exact waveform groups and
original-group references as the prior-corrected O4b edition. The positive
correction strength is selected without the held-out groups. The archived
posterior-recovery tests pass under the native unmodified PE prior.

The pairwise replay draws from the fixed archived coefficients and checks
all 36 physical-coordinate pairs at two resolutions. It binds each receipt
to its original PE groups and coefficient checksum. The two integration
banks and the reference-split range are recorded with the receipts.

The measure uses source chirp mass, symmetric mass ratio, six Cartesian
spin components and redshift. The aligned projections are derived from the
native-posterior draws and inherit their conditional PE measure.

For evaluation, set `PYTHONPATH` to this collection's `producer/` and use
the archived grids in `canonical-o4b-fixed-intake/grids/` on CIT.
[Geometric4 evaluation](../20261130-gwtc41-native-geometric4-v1/README.md).

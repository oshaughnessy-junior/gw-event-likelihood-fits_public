# GWTC-4.1 detector-chart full-spin recovery

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

This collection contains GW230630_234532 (SEOBNRv5PHM) and GW231113_150041
(IMRPhenomXPHM-SpinTaylor) from the published GWTC-4.1 parameter-estimation
release. The modeled coordinates are source-frame chirp mass, symmetric
mass ratio, both Cartesian spins in the orbital frame, and redshift. The
latent chart uses log detector-frame chirp mass. The shear leaves the
physical measure unchanged. Each source record specifies the native PE
prior, spin reference frequency and nuisance measure.
[GWTC-4.1 PE release](https://zenodo.org/records/20275769).

Both models pass native-prior recovery on disjoint original groups. The
validation includes 36 physical-coordinate pairs at two resolutions and
two integration banks for conditional recovery. The aligned projections
are derived posterior diagnostics under the inherited conditional PE
measure. Their checksums and archive members are in the validation records.

For evaluation, put this collection's `producer/` directory on `PYTHONPATH`
and use the external grids in `canonical-detector-intake/grids/` within the
CIT campaign archive. Follow the native Geometric4 calling conventions.
[Geometric4 evaluation](../20261130-gwtc41-native-geometric4-v1/README.md).

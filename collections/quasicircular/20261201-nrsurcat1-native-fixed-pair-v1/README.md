# NRSurCat-1 fixed-fit native recovery

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

These six 9D refits recover the native prior of the exact NRSurCat-1
NRSur7dq4 posterior groups. Each fit retains source-frame chirp mass,
symmetric mass ratio, both Cartesian spins and redshift. The source records
identify the spin reference frequency, prior and nuisance measure.
[NRSurCat-1 posterior release](https://zenodo.org/records/8115310).

The native and conditional checks use disjoint original holdout groups.
Fixed-coefficient replays cover all 36 physical-coordinate pairs at two
resolutions. The aligned-spin files are projections of the native-posterior
draws and inherit their conditional PE measure.

For evaluation, set `PYTHONPATH` to this collection's `producer/`.
The external grids are archived under `canonical-nrsurcat-fixed-intake/grids/`
in the CIT population campaign. Call `Collection.log_likelihood` with
`allow_scoped=True`, `acknowledge_source_issues=True`, and `grid_directory`
pointing to that grid directory.

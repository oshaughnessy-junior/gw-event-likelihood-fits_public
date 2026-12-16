# Manning SEOBNRv5PHM fixed-fit recovery

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

These four 9D refits use the exact Manning SEOBNRv5PHM public posterior
files. Each fit retains source chirp mass, symmetric mass ratio, all six
Cartesian spins and redshift. The source records identify the selected
waveform group, spin frequency and native PE priors. Corrections train on
original groups and select their strength on separate tuning groups.
[Manning SEOBNRv5PHM release](https://zenodo.org/records/24094073).

The selected fits pass the native-prior and conditional original-group
checks. A fixed-coefficient replay passes all 36 physical-coordinate
pairs at both resolutions under the recorded reference-split test. The
aligned-spin files are derived native-posterior projections with the
inherited conditional PE measure.

For evaluation, set `PYTHONPATH` to this collection's `producer/` and use
the archived grids in `canonical-manning-fixed-intake/grids/` on CIT.
[Geometric4 evaluation](../20261130-gwtc41-native-geometric4-v1/README.md).

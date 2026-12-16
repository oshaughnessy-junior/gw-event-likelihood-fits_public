# GWTC-5.0 O4b conditional correction

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

The GW240420_175625 and GW240507_041632 fits use the same exact released
waveform groups and original PE references as the prior-corrected O4b
archive. A positive histogram correction estimates residual dependence in
nine physical-coordinate pairs. Training groups determine the correction.
Independent tuning groups select its strength and the held-out original
groups measure native recovery. The validation records two integration
banks, the conditional checks and all 36 physical-coordinate pairs at two
resolutions under the reference-split comparison.

The physical measure is source-frame chirp mass, symmetric mass ratio,
both Cartesian spins and redshift. The validated scope is the native PE
prior. The aligned 4D draws inherit its conditional PE measure and are
archived as derived posterior diagnostics. Each validation receipt binds
its projection by checksum.

For evaluation, set `PYTHONPATH` to this collection's `producer/` and use
the archived grids in `canonical-o4b-correction-intake/grids/` on CIT.
[Geometric4 evaluation](../20261130-gwtc41-native-geometric4-v1/README.md).

# Population native-prior full-spin follow-ups

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

This edition contains three exact-source refits from the GWTC-5.0 population
roster. GW200115 uses the GWTC-3 v3 high-spin IMRPhenomXPHM group at 10 Hz.
GW241116 uses the GWTC-5.0 version 9 IMRPhenomXPHM-SpinTaylor group. GW241201
uses the version 9 NRSur7dq4 group. The GW241201 waveform settings and
independent Cartesian reconstruction agree at 18 Hz.
[GWTC-3 PE](https://zenodo.org/records/22685054).
[GWTC-5.0 PE part 1](https://zenodo.org/records/20348005).
[GWTC-5.0 PE part 2](https://zenodo.org/records/20348006).

Each fit retains source-frame chirp mass, symmetric mass ratio, six Cartesian
spins and redshift. Validated recovery covers the unmodified native PE prior
and sampled physical domain. Both unconditioned integration banks are recorded
with conditional and pairwise checks on disjoint original groups. The O4b
coefficients in the earlier corrected edition remain available in their
original scopes.

The 4D aligned projections are posterior diagnostics derived from the 9D
draws. They inherit the native conditional PE measure. The validation records
identify the archive member and checksum of each projection.

For evaluation, follow the Geometric4 runtime instructions in the GWTC-4.1
collection. Use this edition's producer directory and the grids in
`canonical-native-followup-intake/grids/` within the CIT campaign archive.
[Geometric4 evaluation](../20261130-gwtc41-native-geometric4-v1/README.md).

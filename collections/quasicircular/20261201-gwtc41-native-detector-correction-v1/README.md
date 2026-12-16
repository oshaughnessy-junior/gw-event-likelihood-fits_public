# GWTC-4.1 detector-chart conditional correction

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

The GW231223_075055 and GW240109_050431 fits use the published GWTC-4.1
SEOBNRv5PHM reissues. The fit chart uses detector-frame chirp mass, while
the returned likelihood uses source-frame chirp mass, symmetric mass
ratio, both Cartesian spins and redshift. A positive correction estimates
residual dependence in nine physical-coordinate pairs. Training groups
determine the correction and tuning groups select its strength.
[GWTC-4.1 PE release](https://zenodo.org/records/20275769).

Both events pass native recovery on two original-group splits. The selected
fit receipts include all 36 physical-coordinate pairs at two resolutions.
The maximum weighted KS against the earlier same-waveform GWTC-4 holdout
on shared mass, aligned-spin and redshift observables is 0.03443 and 0.03075,
respectively. The comparison includes variation between finite holdouts.
The aligned 4D draws are derived posterior diagnostics under the inherited
conditional PE measure.

For evaluation, set `PYTHONPATH` to this collection's `producer/` and use
the archived grids in `canonical-gwtc41-correction-intake/grids/` on CIT.
[Geometric4 evaluation](../20261130-gwtc41-native-geometric4-v1/README.md).

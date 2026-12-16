# GW190720 native GWTC-2.1 XPHM recovery

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

GW190720_000836 uses the `C01:IMRPhenomXPHM` posterior from the exact
GWTC-2.1 public file. Its certificate binds the selected 9D coefficients,
original-group reference and released waveform group. Both source-chart
holdouts pass native, conditional and 36 physical-pair checks.

The source-chart fit evaluates source chirp mass, symmetric mass ratio,
both Cartesian spins at 20 Hz, and redshift. The derived aligned-spin
posterior inherits the conditional nuisance measure of the selected PE.
The comparison records the shifts from the Manning SEOBNRv5PHM reference.

Set `PYTHONPATH` to this collection's `producer/` and use the external
distance grid in `canonical-gw190720-gwtc21-grids/` on CIT.

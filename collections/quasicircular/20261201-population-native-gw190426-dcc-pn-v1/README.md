# GW190426_152155 native DCC fit

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

This coefficient uses the precessing IMRPhenomPv2 group in the pinned
GWTC-2 DCC archive. The release-selected waveform is aligned and tidal.
This 9D substitute omits tides. The Paper 2 ledger retains the comparison
in the shared physical coordinates.

Native holdout, conditional and physical-pair checks pass at seed 2711.
A separate group partition at seed 4711 passes the same checks. Both
references retain the same weights and grouping. The recorded numerical
difference is detector chirp-mass roundoff.

Load this collection's producer directory on PYTHONPATH. The external
distance grid is in dcc-rebuild-grids on CIT. The aligned-spin projection
inherits the native conditional PE measure.

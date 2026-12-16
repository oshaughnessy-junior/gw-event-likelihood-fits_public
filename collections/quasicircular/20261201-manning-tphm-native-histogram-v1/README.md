# Native Manning TPHM recovery with Histograms

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

The selected events use the exact public Manning IMRPhenomTPHM posterior
files. The original generation receipt binds all nine physical coordinates
and the final CIP prior arguments to the public files. The detector-frame
fit chart evaluates a likelihood in source chirp mass, symmetric mass
ratio, both Cartesian spins and redshift.

Both original-group checks pass in the selected waveform's native PE scope.
The paired waveform comparison reports weighted KS on shared observables.
The derived aligned-spin posterior inherits the conditional nuisance measure
of the selected PE.

Set `PYTHONPATH` to this collection's `producer/` and use the external
runtime grids in `canonical-manning-tphm-intake/grids/` on CIT.

# Manning SEOBNRv5PHM native detector-chart fixed fits

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

Each certificate binds the exact public waveform group, coefficient and
native-prior reference. The fit uses the detector chart and returns
likelihood values in the declared physical coordinates and measure.

The original-group holdout, conditional checks and fixed-coefficient
replay in 36 physical pairs passed. The aligned-spin posterior
projection inherits the native PE conditional nuisance measure.

Set `PYTHONPATH` to this collection's `producer/` and point the evaluator
at the external grids in `detector-fixed-intake-grids/` on CIT.

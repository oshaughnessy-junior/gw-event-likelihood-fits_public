# O4b native SpinTaylor waveform recovery

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

These five population events use the `C00:IMRPhenomXPHM-SpinTaylor` groups
of their exact GWTC-5.0 public PE files. Each certificate binds the released
file and its selected group to the coefficient checksum. The detector-frame
fit chart uses a tree correction and a conditional histogram tilt. Evaluation
retains source chirp mass, symmetric mass ratio, both Cartesian spins and redshift.

Both original-group splits pass native, conditional and 36 physical-pair
checks. The receipt includes weighted KS comparisons to the original
waveform on mass, aligned spin and redshift. The aligned-spin projection
inherits the conditional nuisance measure of the selected waveform PE.

Set `PYTHONPATH` to this collection's `producer/` and point the evaluator
at the external grids in `canonical-o4b-spintaylor-intake/grids/` on CIT.

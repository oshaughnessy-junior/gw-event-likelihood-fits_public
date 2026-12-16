# Corrected O4b source-chart recovery from GWTC-5.0 Part 2

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

The four selected fits retain the exact public references and native PE
priors of the corrected O4b collection. Their source-chart conditional
histogram correction evaluates source chirp mass, symmetric mass ratio,
both Cartesian spins and redshift under the recorded physical measure.

The native original-group holdout and both conditional banks pass. An
independent evaluation of the fixed coefficients passes all 36 physical
pairs. The aligned-spin posterior inherits the conditional nuisance PE
measure.

Set `PYTHONPATH` to the collection's `producer/` and use the external grids
in `canonical-o4b-fixed-part2-grids/` on CIT.

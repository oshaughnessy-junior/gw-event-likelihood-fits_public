# O4A native waveform recovery with source coordinates

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

The selected events use the exact GWTC-4.1 and GWTC-4.0 public PE groups
C00:SEOBNRv5PHM, C00:IMRPhenomXPHM-SpinTaylor. The source certificate binds each released file
and its exact group to the fit coefficient checksum. The fit uses a
histogram correction and evaluates source chirp mass, symmetric mass ratio,
both Cartesian spins and redshift under the recorded coordinate measure.

Both original-group partitions pass native, conditional and all 36
physical-pair checks. The comparison receipt reports weighted KS to the
original waveform on selected shared physical observables. The derived
aligned posterior inherits the selected PE conditional nuisance measure.

Set `PYTHONPATH` to the collection's `producer/` and use the external grids
in `canonical-o4a-finalwave-intake/grids/` on CIT.

# Public long-EM waveform replacements

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

This edition replaces three Figure 3 fits from the public long-EM 4D collection. The original SEOBNRv5PHM analyses retain thousands of repeated intrinsic points. The replacement groups are from the same checksum-verified [GWTC-5.0 release files](https://zenodo.org/records/20348005).

| Event | Released replacement |
|---|---|
| GW240915_105151 | C00:IMRPhenomXPHM-SpinTaylor |
| GW241111_111552 | C00:IMRPhenomXPNR |
| GW240920_073424 | C00:IMRPhenomXPNR |

Among these released Bilby alternatives, SpinTaylor has the smaller largest marginal KS difference from SEOBNRv5PHM across the four fitted coordinates for GW240915. XPNR gives closer mass-ratio and effective-spin marginals for GW241111 and GW240920. GW240920 has substantial source-mass and redshift shifts across waveforms. Each fit uses the replacement's native prior and reports JS against that replacement's own held-out samples.

All three eight-component fits pass the declared checks across split seeds 73, 101, and 202. The original fitted waveforms and population selections are preserved in their original collections. Load this edition by name using the same candidate and source-issue acknowledgements as the baseline.

The standalone public export supports loading and verification. In the fit-source checkout, run `tools/export_longem_waveform_references.py` on the three verified public files. Use the paper checkout's long-EM fitter with eight components, a 2000-iteration limit, and tolerance 2e-5 on the three original-group split seeds. The fit-source packager `tools/build_longem_waveform_replacements.py` checks the resulting model, bank, and validation hashes.

# Long-EM component sweep

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

The sweep completes the larger-mixture trials for all 66 events flagged in
the [long-EM component screen](../20261130-public-longem-component-refits-v1/README.md).
It selects 12 replacements for the original long-EM collection. The two
initial replacements retain their exact fit bytes and public certificates.

The follow-up ran 64 events on three intrinsic-group splits using the original
reference, priors, and fitting procedure. Ten met the replacement rule, 30
had no replicated JS improvement on the flagged marginals, and 22 failed
at least one declared recovery check. Two events had a smaller-component
fallback on at least one split. Their baseline fits remain selected.

The candidate results and original baselines are recorded in
`component_comparison.json`. The manifest binds the exact baseline fit
for each replacement. Use this collection as the replacement layer for the
Figure 3 aligned-spin cohort. Paper 2's population fit selection still uses
its separate edition.

The same partitions screen, select, and score the replacements. Figure 3
describes recovery after selection. The rule targets JS on the flagged
marginals, so other marginals and KS can worsen. For GW241110_124123,
redshift JS improves while the worst marginal JS rises on all three splits.

Trial outputs are archived on CIT under
`<host-path>/component_sweep_20261130_v1`.
The archive lists the SHA256 for every saved bank, model, and validation
record. Source PE and integration banks stay outside Git.

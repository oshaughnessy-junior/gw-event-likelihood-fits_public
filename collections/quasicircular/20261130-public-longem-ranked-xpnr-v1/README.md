# Ranked public XPNR replacements for Figure 3

In this repository each absolute path on a cluster host, with its site prefix, is replaced by `<host-path>/` and the file name, and each sha256 binding names the cleaned file. Coefficients, outcomes and other values are unchanged. Lineage hashes (parent fit, parent certificate, source model, earlier proof) name the files that were used. `EXPORT_MANIFEST.json` gives the source sha256 of each cleaned file.

Both fits use the IMRPhenomXPNR groups in the same public GWTC-5.0 release files as the baseline. They pass the declared native and reweighted recovery checks on three splits of the original intrinsic groups. Each score compares a fit with held-out PE from its own waveform analysis.

| Event | Primary split worst JS, baseline → XPNR | Splits with lower worst JS | Largest marginal cross-waveform KS |
|---|---:|---:|---:|
| GW240413_022019 | 0.00694 → 0.00541 | 3/3 | 0.045 |
| GW240505_133552 | 0.00689 → 0.00595 | 2/3 | 0.046 |

The primary-split JS reductions are smaller than the train-to-held-out PE divergences on the corresponding worst axes. These waveform comparisons are exploratory. GW240413's mass-ratio JS rises on all three splits. The XPNR fit for GW240505 scores 0.00542 bits on split 101, compared with 0.00514 for the baseline.

The ranked screen used the catalog before these two changes. The first hundred events retain intrinsic-group effective sample size within 0.4% of their row effective sample size. GW240413 has about 16,201 effective groups in the baseline waveform and 14,439 in XPNR. GW240505 has 13,556 and 15,213, respectively.

## Rebuild the public PE references

Use the fit-source checkout and `RIFT_roboto_paper` at revision `3770e9be0232521808a9119f7e775be99f32c14c`. Save the two Zenodo files named by the records in `source_exports/` with their release filenames. The exporter checks their MD5 and SHA256 before reading the PE.

```sh
python tools/export_ranked_xpnr_references.py \
  --public-dir "$PUBLIC_PE" --paper-repo "$PAPER" --out "$REFERENCES"
```

The ranked wrapper supplies the event-to-waveform map to the original exporter. Compare the rebuilt reference and metadata SHA256 values to those under `fit.source` in each published fit. The producer in `analyses/fit_refit_20261108/fit_posterior_base.py` of the paper checkout uses the staged manifest and the aligned-redshift modules from `analyses/paper2_aligned_redshift_20261030`.

```sh
export PYTHONPATH="$PAPER/analyses/paper2_aligned_redshift_20261030"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for seed in 73 101 202; do
  python "$PAPER/analyses/fit_refit_20261108/fit_posterior_base.py" \
    --fit-root "$PWD" --manifest "$REFERENCES/manifest.json" \
    --events GW240413_022019 GW240505_133552 --out "$RUNS/s$seed" \
    --components 8 --maxiter 2000 --tol 2e-5 --n-bank 32768 \
    --grid-size 256 --uniform-fraction 0.1 --seed "$seed"
done
```

Use `tools/build_ranked_xpnr_4d.py` with the reference manifest and the three run roots, in seed order, in a fit-source checkout without the ranked edition. The historical validation records include elapsed time.

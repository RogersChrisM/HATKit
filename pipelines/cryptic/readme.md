# upstream/ — ChromBPNet model training + ISM (not run by this pipeline)

The cryptic pipeline is a **consumer** of the ISM delta JSONs. It never trains a
model or computes ISM. Those were produced by **Minzhang Zhang** (Cheng Lab) and
are the frozen input to step 09, exactly like the gained-165 set is the frozen
input from the miniAID differential.

His scripts are vendored here **verbatim, for provenance and credit only** — the
wrapper does not run them (they are GPU/SLURM; the pipeline is CPU/LSF analysis):

```
chrombpnet_bias.slurm.sh
chrombpnet_model.slurm.sh
chrombpnet_model_treated_slurm.sh
chrombpnet_prediction.slurm.sh
ism_chrombpnet_counts.py          # defines the delta-JSON schema every step reads
submit_chrombpnet_all.sh / _all_new.sh / _all_slurm.sh / _bias.sh
train_model.sh
```

## What must be pinned here so the JSONs are reproducible

Fill these in from Minzhang's run before submission (they are what the
missing-region fallback and step-13 registry depend on):

- **Model checkpoints:** treated and untreated `.h5` paths + the `fold_0.json`
  split file. (Fit was matched: counts Pearson r 0.660 / 0.662, profile JSD
  0.322 / 0.318; `counts_loss_weight` differs 17.6 / 15.5, so absolute ISM
  magnitudes are not cross-model comparable — sign comparisons hold.)
- **ISM command + exact flags** used to emit `*_500bp_delta.json`.
- **Sign convention:** raw JSON stores `WT - mutant`; downstream negates (×−1) so
  positive = mutation increases accessibility.
- **Window convention:** 500bp = peak center ± 250. (Step 13 asserts the example
  locus and every cryptic peak resolve to a window under this rule.)

## Rerunning ISM for missing peaks

Step 09 writes `data/ism/missing_ism.bed` for any cryptic peak with no ISM window.
To fill them: run **the same** ISM command above, pointed at the same two
checkpoints, on that bed. Because every region's ISM is independent, a region
scored alone is byte-identical to the same region scored in a batch — merge the
new delta JSON into the full JSON(s) and re-run from step 09.

## Credit

ChromBPNet models and ISM scoring: **Minzhang Zhang**. Acknowledge in Methods /
Acknowledgements.

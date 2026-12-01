# Synthetic Demonstration Cohort

This directory is reserved for data produced by `scripts/generate_synthetic_data.R`. The generator uses fixed pedagogical probabilities and an independently chosen cohort size. It does not use estimates, counts, distributions, identifiers, or paths from the All of Us cohort.

The generated RDS files demonstrate execution and the model-ready schema rather than reproduction of manuscript estimates. Hazard ratios, confidence intervals, and P values obtained from these data have no clinical interpretation and should not be compared with the reported study results.

The cohort file contains unrelated synthetic identifiers because the Aalen-Johansen implementation requires a row identifier in memory. Public model outputs must pass the disclosure gate, which excludes identifiers, event times, model objects, and unauthorized counts. The metadata sidecar contains only generator settings and the machine-readable lineage fields required by the input contract.

From the `public-analysis` directory, generate the demonstration files with:

```sh
Rscript --vanilla scripts/generate_synthetic_data.R synthetic-data/generated
```

The command writes `synthetic_cohort.rds` and `synthetic_metadata.rds` only after both temporary files have been serialized successfully. Reusing the same seed and cohort size produces identical files in the approved runtime.

# Release Manifest

This manifest maps the public runner to the article and Supplementary Tables S1-S10.
The controlled adapter creates the model-ready RDS files; no public file queries or reconstructs
the All of Us cohort.

| Public file or model | Manuscript locus | Supplement locus | Runtime/input | Aggregate output |
|---|---|---|---|---|
| `analysis/run_models.R` | Methods, Statistical Analysis | S5, S8-S10 | All public R files; model-ready RDS pair | Complete approved output set |
| `R/cox_models.R`, carrier Cox | Carrier time-to-event analyses | S5, S8, S10 | survival; outcome, age, carrier, sex | `primary_carrier_cox.csv` |
| `R/cox_models.R`, joint Cox | Integrated monogenic-polygenic risk | S9-S10 | survival; carrier, standardized PGS, sex | `primary_joint_cox.csv` |
| `R/percentile_models.R` | Additive percentile contrasts in Figure 4 | S6, S9-S10 | survival, rms, Hmisc; PGS percentile | `percentile_contrasts.csv` |
| `R/interaction_models.R` | Continuous, spline, subtype, and four gene-class interaction analyses | S8-S10 | survival, rms, Hmisc; exposure identity | `continuous_interactions.csv`, `spline_interactions.csv` |
| `R/penetrance_models.R` | Carrier penetrance and competing risk | S5, S7 | survival; delayed-entry carrier frames | `km_fixed_age.csv`, `aalen_johansen_fixed_age.csv` |
| Entry and censoring sensitivity | Sensitivity Analyses | S5 | Five entry and eligibility arms | `sensitivity_entry.csv` |
| Relatedness sensitivity | Sensitivity Analyses | S5 | Relatedness flag from controlled adapter | `sensitivity_relatedness.csv` |
| SCN5A sensitivity | Sensitivity Analyses | S5 | SCN5A-only adapter flag | `sensitivity_scn5a.csv` |
| DCM definition sensitivity (same arms and model as Workbench script 48, Table S5e rows 1-3; row 4 from Workbench script 73; field meanings in README) | Sensitivity Analyses | S5, S8-S10 | Primary and I42.0 fields; matched era | `sensitivity_dcm_definition.csv` |
| Cardiometabolic sensitivity | Sensitivity Analyses | S5 | Incident frame and baseline covariates | `sensitivity_cardiometabolic.csv` |
| Principal-component sensitivity | Sensitivity Analyses | S5-S6, S10 | PC1-PC16; 28 combinations | `sensitivity_pc.csv` |
| Diagnostic-code sensitivity | Sensitivity Analyses | S2, S5 | First-code age and code counts | `sensitivity_code_threshold.csv` |
| `R/disclosure.R` | Code availability and controlled-data boundary | S3-S10 (disclosure checks) | Fixed contract `cmp-model-release-v2`; explicit cross-frame equations | `release_manifest.csv` |
| `scripts/generate_synthetic_data.R` | Code availability | Not a study table | Fixed pedagogical generator | Synthetic model-ready RDS pair |
| `scripts/smoke_test.R` | Code availability | Not a study table | Seed 104729, n=6000 | Comparison with `expected-outputs/` |
| `Dockerfile`, `environment.txt` | Methods software statement | Not applicable | R 4.4.2 and fixed 71-package closure | Immutable reference runtime |

Release 1.3.0 also contains `workbench-scripts/` (All of Us Researcher Workbench only, outside the
tested runner): the cohort-build notebooks, the analytic cohort build, the analysis scripts, the
figure scripts, and the Table 1, Supplementary Table and Source Data builders. Its README maps
each script to the reported table or figure, gives the run order, and lists the one earlier input
whose producing script is not included.

Inside the Workbench, cohort extraction, phenotype construction, variant classification, PGS
calculation and disclosure review are performed by the code in `workbench-scripts/` (expert
variant curation excepted). The public runner validates but does not recreate those stages.

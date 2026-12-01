# Controlled model-ready input

The public scripts consume a model-ready R data frame with one row per participant and a named metadata list. Construction of these inputs remains inside the controlled environment. The public scripts do not query source clinical tables, calculate polygenic scores from genotypes, or derive phenotypes.

## Core fields

Every input requires `subject_id`, ordered two-level factor `sex_at_birth`, `carrier_any_cm`, `first_ehr_age`, `followup_age`, `death_age`, and `eligible_primary`. `followup_age` maps to historical `FU_age`. Primary model runners filter `eligible_primary == 1`, while all-EHR sensitivity arms filter `eligible_any_ehr == 1`. Both row types may coexist.

The first supplied `sex_at_birth` factor level is the model reference and must equal the first metadata level. The historical reference has not been recovered. Sex is an additive adjustment only, and its coefficient is not released.

Requested model rows in `config/model_spec.R` determine the required outcome, diagnosis/censor age, carrier, score, percentile, and code-count fields. A true outcome requires an age. A populated age with a false flag is retained because the source-compatible survival constructor can use it as a censoring time; `false_age_is_censor` identifies NIHF's intentional first-heart-failure censoring rule.

## Gene fields

The controlled source `<GENE>_carrier` fields map exactly to these public lowercase names:

| Controlled field | Public field |
|---|---|
| `ACTC1_carrier` | `carrier_actc1` |
| `BAG3_carrier` | `carrier_bag3` |
| `DES_carrier` | `carrier_des` |
| `DSC2_carrier` | `carrier_dsc2` |
| `DSG2_carrier` | `carrier_dsg2` |
| `DSP_carrier` | `carrier_dsp` |
| `FLNC_carrier` | `carrier_flnc` |
| `LMNA_carrier` | `carrier_lmna` |
| `MYBPC3_carrier` | `carrier_mybpc3` |
| `MYH7_carrier` | `carrier_myh7` |
| `MYL2_carrier` | `carrier_myl2` |
| `MYL3_carrier` | `carrier_myl3` |
| `PKP2_carrier` | `carrier_pkp2` |
| `PRKAG2_carrier` | `carrier_prkag2` |
| `RBM20_carrier` | `carrier_rbm20` |
| `SCN5A_carrier` | `carrier_scn5a` |
| `TMEM43_carrier` | `carrier_tmem43` |
| `TNNC1_carrier` | `carrier_tnnc1` |
| `TNNI3_carrier` | `carrier_tnni3` |
| `TNNT2_carrier` | `carrier_tnnt2` |
| `TPM1_carrier` | `carrier_tpm1` |
| `TTN_carrier` | `carrier_ttn` |

Aliases and regex-derived names are not accepted. Each subtype, class, or `scn5a_only` flag must imply `carrier_any_cm == 1`; `scn5a_only` cannot coexist with another supplied per-gene carrier flag.

## Metadata sidecar

The named list records `snapshot_label`, `qc_flags_excluded = TRUE`, the three PGS Catalog identifiers, score scale, outcome-dictionary version, `minimum_cell = 20L`, ordered sex levels, diagnosis and follow-up clinical streams, their equality attestation, entry and eligibility source/derivation labels, and a non-user adapter script/version identifier in `created_by`. The expected PGS identifiers are PGS005097 (heart failure), PGS004862 (DCM), and PGS004910 (HCM).

Follow-up lineage uses this exact versioned tuple: `followup_rule = "fu_age_v1"`, `followup_source_field = "FU_age"`, `followup_derivation = "max_last_ehr_death"`, and `followup_missing_value_rule = "source_defined_pending_equivalence"`. The missing-value value records an unresolved historical equivalence rather than asserting one. A controlled adapter may introduce a new versioned rule only after controlled evidence and equivalence checks establish its semantics.

Diagnosis ages and the clinical component of follow-up must arise from the same clinical stream. Death may use a separate source. The historical constructor compares diagnosis with death but does not compare either age with `followup_age`; changing that precedence would define a different analysis.

`subject_id` remains in memory only where an estimator requires it. Participant identifiers, ages, event times, predictions, residuals, fitted objects, paths, and participant-level rows are prohibited from released results.

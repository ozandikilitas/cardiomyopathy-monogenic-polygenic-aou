# All of Us Researcher Workbench analysis scripts

These scripts produced the analyses reported in the article: the cohort construction, the analysis
scripts, the figure scripts, and the Table 1, Supplementary Table and Source Data builders. They run
only inside the All of Us Researcher Workbench (Controlled Tier, CDR v8) against the controlled
cohort cache, and they are provided for transparency. They are not part of the tested public runner
in `analysis/` and `R/` at the top of this repository: they do not use the model-ready input
contract, and the unit suite and the synthetic smoke workflow do not exercise them.

## Disclosure

Every result is written through `tools/aou_report.R` (or its Python counterpart
`tools/aou_report.py`), which suppresses counts of 1-19 before any file is saved. The table and
Source Data builders then apply complementary suppression, showing lower bounds as "> x", so that no
count below 20 can be derived by subtraction across released tables. Inputs that would identify rare
variants with fewer than 20 carriers are read from a controlled input directory inside the
Workbench and are not distributed.

## Folder layout

| Folder | Contents |
|---|---|
| `analysis/` | Cohort construction (00-00d, 36, 50, 51), analysis scripts (01-91) and figure scripts (`fig_32`-`fig_48`) |
| `analysis/arrhythmia_code_groups.R` | Arrhythmia code partition sourced by 06, 16 and 16b |
| `cohort-build/` | Phenotyping, variant and polygenic-score notebooks (code only, no outputs) |
| `sql/` | BigQuery SQL used by scripts 36, 50 and 64 |
| `tools/` | Disclosure helpers, survival frame, phenotype-frame assembly, figure style, script-60 suppression, cohort-construction comparison, and the table and Source Data builders |
| `run_order.sh` | Order in which the scripts are run |

Numeric prefixes give the run order; gaps in the numbering are scripts that are not included. A
letter suffix (for example `00b`, `fig_43b`) marks a companion of the script with the same number,
and the `fig_` prefix marks figure scripts, numbered in their own sequence. Exploratory scripts whose
outputs are not reported are not included.

## Cohort construction

1. The `cohort-build/` notebooks build the phenotypes, variant genotypes and polygenic scores:
   `cardiomyopathy_phenotyping.ipynb` (phenotypes from the CDR, saved as the phenotyping workspace
   read by `00_build_cohort.R` and `00b_build_cohort_full.R`), `variant_annotation_subset_py.ipynb`
   and `extract_variants.ipynb` (P/LP variant genotypes from the exome PLINK files),
   `estimate_prevalence.ipynb` (genotype matrix `wgs_genotype_data.csv` with carrier flags), and
   `compute_pgs_for_HF.ipynb` (polygenic scores with pgsc_calc). Variant classification and expert
   curation produced the curated P/LP VCF that these notebooks read; that curation is described in
   the Methods and Supplementary Table S1 and is not code. Workspace bucket names are read from the
   `WORKSPACE_BUCKET` variable, and job identifiers are placeholders.
2. `analysis/00_build_cohort.R` builds the initial analytic frame (phenotypes, carrier flags,
   polygenic scores) from the phenotyping workspace and the genotype matrix.
3. `analysis/36_pull_demographics.py` pulls date of birth, sex at birth and the self-reported fields
   for every WGS participant (`cache/demographics_all_wgs.parquet`; a CSV copy,
   `cache/demographics_all_wgs.csv`, is read by the next steps). `sql/demographics_all_wgs.sql` is
   the same lookup as a stand-alone query.
4. `analysis/00b_build_cohort_full.R` builds the phenotype frame of the analytic cohort with
   `tools/cell30_final_phen.R` on that person frame, with no self-reported race or ethnicity
   restriction; it stops unless the frame restricted to the participants of the initial frame
   reproduces that frame exactly, and writes `cache/cohort_full.rds` and
   `cache/final_phen_df_full.rds`.
5. `analysis/00c_dcm_i420_primary.R` defines DCM by ICD-10-CM I42.0 alone (keeping the broader
   definition, ICD-9-CM 425.4 or ICD-10-CM I42.0, as `has_dcm_any`/`age_dcm_any`), adds
   `icd10_age` and writes `cache/cohort.rds`.
6. `analysis/00d_ttn_reclass.R` reclassifies the TTN complex allele as not P/LP in the genotype
   matrix (`cache/genotype_matrix.csv`), the curated VCF and `cache/cohort.rds`, and adds the
   `sens_mybpc3_myh7` and `sens_mybpc3_myh7_only` flags used by the script-60 MYBPC3/MYH7 variant
   sensitivity.
7. `analysis/50_pull_first_adult_ehr.py` (with `sql/first_adult_ehr_date.sql`) and
   `analysis/51_join_first_adult_ehr.R` build `cache/first_adult_ehr_age.rds` for the strict
   first-adult-record entry arm of script 49.
8. `tools/cascade_compare.R` compares, from the same inputs, the cohort construction restricted to
   self-reported White, Black or Hispanic participants with the full construction (Tables S5a and
   S17).

## Scripts

| Script | Analysis | Reported in |
|---|---|---|
| `analysis/01_attrition.R` | Attrition cascade from the genotyped cohort to the EHR-linked analytic cohort, with retained-versus-excluded comparisons | Table S5a; Table S17 context |
| `analysis/02_phenotype_sensitivity.R` | Carrier odds ratios by case definition (code-count thresholds) and gene-class membership per carrier | Table S4a |
| `analysis/04_qc_sensitivity.R` | Analysis sets (primary, QC-strict, relatedness-excluded) and carrier estimates by analysis set | Table S5a |
| `analysis/05_full_cohort_prevalence_qc.R` | Carrier prevalence in the full genotyped cohort, overall and by genetic ancestry, by analysis set | Tables S3a, S5a |
| `analysis/06_arrhythmia_split.R` | Arrhythmia subtypes from `arrhythmia_code_groups.R` | Input to script 39 (Supplementary Fig. S5); Table S2 arrhythmia partition |
| `analysis/07_penetrance_sensitivity.R` | Carrier cumulative probability at ages 50 and 70 under alternative entry, event and censoring rules | Table S5c |
| `analysis/08_time_to_event.R` | Cause-specific Cox hazard ratios, Kaplan-Meier versus Aalen-Johansen comparison, and ancestry-stratified hazard ratios | Tables S5g, S6a, S10a; Supplementary Fig. S4 |
| `analysis/09_gene_class.R` | Gene-class carrier analyses and TTN variant-level concentration | Table S8a |
| `analysis/10_curation_transparency.R` | Variant curation summaries (PVS1 rules, manual curation outcomes, TTN exon regions, SCN5A-only carriers) | Tables S1a-S1c, S8a; Supplementary Fig. S1 counts |
| `analysis/11_mono_poly_overlap.R` | Co-occurrence of carrier status and high polygenic score | Table S9a |
| `analysis/12_ancestry_prs_performance.R` | Ancestry-stratified polygenic score effects, discrimination and transferability tests | Table S6b; Supplementary Fig. S4 |
| `analysis/13_ancestry_equity.R` | Pairwise carrier-prevalence contrasts against European ancestry | Table S3b |
| `analysis/15_age_at_onset_ancestry.R` | Age at 10% cumulative probability and delayed-entry diagnosis-rate contrasts by ancestry | Tables S7a, S7b |
| `analysis/16_supp_table_s2.R` | Code-level phenotype dictionary with the broader DCM definition; source of the public OMOP code descriptions | Table S2 (descriptions) |
| `analysis/16b_supp_table_s2_dcm_i420.R` | Code-level phenotype dictionary with DCM defined by ICD-10-CM I42.0 | Table S2 |
| `analysis/19_ancestry_case_breakdown.R` | Case and genotype-positive counts by ancestry for the cardiomyopathy subtypes | Table S4b |
| `analysis/20_fig3_binned_incidence.R` | Binned cumulative-incidence coordinates by age, ancestry and outcome | Source Data, Fig. 3 |
| `analysis/21_sex_disaggregated_cohort.R` | Sex-disaggregated cohort characteristics | Source Data, Table 1 (SAGER companion) |
| `analysis/22_primary_cohort_tables.R` | Cohort tables on the primary analysis set, including subtype case counts | Table S4a |
| `analysis/26_fig1_gene_distribution.R` | Per-gene variant and carrier counts and carrier rates by ancestry | Fig. 1 inputs; Source Data, Fig. 1 |
| `analysis/35_subtype_case_counts.R` | Genotype-positive and high-PGS counts among subtype cases | Table S4a; Results text |
| `analysis/38_fig2_fig4_timetoevent_unified.R` | Carrier hazard ratios and cumulative probabilities by gene class, and joint carrier by PGS hazard ratios by ancestry | Figs 2 and 4; Source Data, Figs 2 and 4 |
| `analysis/39_supp_arrhythmia_timetoevent.R` | Arrhythmia hazard ratios and cumulative probabilities by gene class and subtype | Supplementary Fig. S5; Source Data |
| `analysis/40_fig4_interaction_direction.R` | Direction of the carrier by PGS interaction (departure ratio) for the Fig. 4 strata | Fig. 4 interaction direction (text) |
| `analysis/41_figS_incident_only_km.R` | Incident-only cumulative probability compared with the primary specification | Source Data, Supplementary Fig. S6 |
| `analysis/42_subtype_interaction_direction.R` | Subtype carrier by matched-PGS interaction and its direction on the hazard scale | Tables S9b, S10c |
| `analysis/43_pgs_effect_within_carrier_strata.R` | Per-SD polygenic score hazard ratios within carrier strata, with the 1-df interaction test | Table S10b |
| `analysis/44_lrt_additive_vs_interaction.R` | Likelihood-ratio tests of additive versus interaction Cox models | Tables S5, S10c |
| `analysis/45_hazard_scale_sensitivities.R` | Hazard-scale sensitivity analyses (cardiometabolic adjustment, TTN exon region, gene class by PGS, PGS-percentile curves, principal-component adjustment, code-count thresholds) | Tables S4a, S5f, S5h, S8b, S8c; Supplementary Figs S2, S3 |
| `analysis/46_class_departure_and_subtype_ci.R` | Sarcomeric gene class by PGS departure ratio and confidence intervals for subtype joint hazard ratios | Table S8c |
| `analysis/48_sensitivity_batch.R` | Hazard-scale sensitivity analyses: relatedness, SCN5A-only carriers, three DCM definition arms, cardiometabolic adjustment, CDR truncation, multiple testing | Tables S5c, S5d, S5e, S8c |
| `analysis/49_entry_time_and_arrhythmia_class.R` | Entry-time sensitivity arms (including the strict first-adult-record arm) and the arrhythmia gene-class analysis | Table S8d; text |
| `analysis/50_additive_subtype_joint_hr.R` | Additive-model subtype joint hazard ratios with 95% CIs | Table S9b |
| `analysis/60_interaction_ancestry_censoring.R` | Carrier by PGS interaction decomposition, Harrell's C by ancestry, return-of-results calendar censoring, MYBPC3/MYH7 variant sensitivity, age-band hazard ratios and Aalen-Johansen estimates | Tables S5i, S11 (sensitivity block), S14, S16 |
| `analysis/62_ancestry_variant_drivers.R` | Variants and genes underlying ancestry differences in carrier prevalence | Table S11 |
| `analysis/64_icd_coverage.py`, `sql/icd_any_wgs.sql` | EHR and ICD-code coverage of the sequenced cohort | Table S17 |
| `analysis/65_scn5a_truncating_count.R` | SCN5A carriers with truncating P/LP alleles | Table S5j |
| `analysis/66_ttn_pair_phase.py` | Physical phasing of the adjacent TTN indel pair in the exome VCF | Text |
| `analysis/67_cdr_ror_field_search.py` | Search of the CDR schema for return-of-results fields | Text |
| `analysis/68_adjacent_plp_pairs.R`, `analysis/69_adjacent_inframe_impact.R`, `analysis/71_adjacent_inframe_sensitivity.R` | Screen of adjacent P/LP variant pairs, carriers touched by in-frame candidate pairs, and the in-frame sensitivity analysis | Methods (TTN complex-allele reclassification) |
| `analysis/70_table1_by_carrier.R` | Table 1 by carrier status in the genotyped and EHR-linked cohorts, with complementary suppression | Table 1 |
| `analysis/72_text_numbers.R` | Non-carrier penetrance, PGS orthogonality, ancestry homogeneity of carrier prevalence and the TTN variant chain | Tables S1c, S3a, S8a, S9a; text |
| `analysis/73_s5_sensitivities.R` | SCN5A-only carriers excluded; DCM entry at the later of the first coded record and 1 October 2015 | Tables S5b, S5e |
| `analysis/74_relatedness_hr.R` | Carrier hazard ratios with relatedness-flagged samples excluded | Table S5b |
| `analysis/78_age_trend.R`, `analysis/80_age_spline.R` | Carrier and PGS hazard ratios varying with attained age: per-decade trend and natural cubic spline (3 df), with likelihood-ratio tests | Table S12; Supplementary Fig. S7; text |
| `analysis/79_pgs95_feasibility.R` | Release feasibility of cumulative incidence for carriers above the 95th PGS percentile | Methods |
| `analysis/81_s13_s15_cumulative_incidence.R` | Aalen-Johansen cumulative incidence by carrier by PGS group (each group followed from the first age with at least 20 at risk) and the absolute-risk interaction contrast | Tables S13, S15 |
| `analysis/90_age_range_sex_labels.R` | Age range of both cohorts as binned counts at the edges of the age distribution, and sex-at-birth response categories | Methods; Table 1 |
| `analysis/91_test_statistics_export.R` | Test statistics and degrees of freedom for reported P values, from the same models as the source scripts named in its header | Tables and text reporting P values |
| `analysis/fig_32_figS2_S3.R` | Supplementary Figs S2 and S3 from the script-45 percentile hazard-ratio curves | Supplementary Figs S2, S3 |
| `analysis/fig_35_fig4.R` | Fig. 4 from the script-38 joint hazard ratios by ancestry | Fig. 4 |
| `analysis/fig_40_fig1.R` | Fig. 1 (cells below 20 not drawn) | Fig. 1; Source Data, Fig. 1b |
| `analysis/fig_41_fig2.R` | Fig. 2 (cumulative probability table and carrier hazard ratio forest plot) | Fig. 2; Source Data, Fig. 2 |
| `analysis/fig_42_km_gate_helpers.R` | Shared disclosure gate for the Kaplan-Meier figures (curves drawn only where at least 20 remain at risk); sourced by fig_43, fig_43b, fig_44 and fig_44b | - |
| `analysis/fig_43_fig3_km_truncated.R`, `analysis/fig_43b_fig3_km_full.R` | Fig. 3 Kaplan-Meier cumulative probability by age, pooled and by genetic ancestry; fig_43b over the full age range | Fig. 3; Source Data, Fig. 3 |
| `analysis/fig_44_figS6_km_truncated.R`, `analysis/fig_44b_figS6_km_full.R` | Supplementary Fig. S6 incident-only Kaplan-Meier cumulative probability; fig_44b over the full age range | Supplementary Fig. S6; Source Data |
| `analysis/fig_45_figS4.R` | Supplementary Fig. S4: HF-PGS hazard ratio per SD by genetic ancestry | Supplementary Fig. S4 |
| `analysis/fig_46_figS5.R` | Supplementary Fig. S5: arrhythmia subtypes (Fig. 2 layout) | Supplementary Fig. S5; Source Data |
| `analysis/fig_47_figS7_spline.R`, `analysis/fig_47b_figS7_spline_full.R` | Supplementary Fig. S7 age-varying hazard ratios from script 80; fig_47b refits the spline curves over the full attained-age range and exports the plotted values | Supplementary Fig. S7; Source Data |
| `analysis/fig_48_small_cell_check.R` | Small-cell check of every exported plotted-value file | Source Data |
| `tools/coarsen_60.R` | Complementary suppression of the non-primary counts in the script-60 outputs (sourced at the end of script 60) | Tables S5i, S11, S14, S16 |
| `tools/cascade_compare.R` | Cohort construction restricted to self-reported White, Black or Hispanic participants versus the full construction, from the same inputs | Tables S5a, S17 |
| `tools/surv_helpers.R`, `tools/aou_report.R`, `tools/aou_report.py` | Survival frame construction and disclosure helpers (R and Python) | - |
| `tools/cell30_final_phen.R` | Phenotype-frame assembly from the phenotyping workspace (sourced by 00b) | - |
| `tools/fig_style.R`, `tools/fig_style_local.R` | Shared figure palettes, labels and theme (plotting only) | - |
| `tools/build_supp_s1_s10.py`, `tools/build_supp_s11_s17.py`, `tools/build_source_data.py` | Assembly of Supplementary Tables S1-S10 and S11-S17 and the Source Data workbook, with complementary suppression and a closing disclosure audit | Supplementary Tables S1-S17; Source Data |

## Configuration

Controlled-data locations are read from environment variables. No Workbench path is embedded: when
a variable is unset the script uses the relative default shown, so set the variable or create that
directory (or a symbolic link) under this folder.

| Variable | Default | Used by | Meaning |
|---|---|---|---|
| `CMP_BACKUP_DIR` | `cohort_inputs` | cohort construction, most analysis scripts | Workspace directory holding the cohort inputs (phenotyping workspace, genotype matrix, PGS results) |
| `CMP_SUPP_DIR` | `supp_tables` | 16, 16b | Directory holding the per-phenotype observed-code lists that 16 and 16b check the dictionary against |
| `CMP_VARIANT_DIR` | `variants` | 00d | Directory holding the curated P/LP variant VCF (`final_plp_variant_curation_gene.vcf.gz`) |
| `AOU_AUX_DIR` | `aou_aux` | `tools/surv_helpers.R`, `tools/cascade_compare.R` and most analysis scripts | All of Us CDR v8 short-read WGS `aux` directory (QC flags, relatedness, ancestry) |
| `AOU_EXOME_VCF` | `exome_ttn_shard.vcf.bgz` | 66 | CDR v8 exome VCF shard covering TTN chr2:178532660-178532680 |
| `CMP_S2_DESCRIPTIONS` | `supp_tables/supplementary_table_s2_code_descriptions.csv` | `tools/build_supp_s1_s10.py` | Public OMOP code descriptions for Table S2 (columns `vocabulary`, `code`, `description`, as in the long-format Table S2 output of script 16); public concept names only, no participant information |
| `WORKSPACE_CDR`, `GOOGLE_PROJECT`, `WORKSPACE_BUCKET` | set by the Workbench | 36, 50, 64, 67, `cohort-build/` | Researcher Workbench environment; the SQL files use the placeholder `${WORKSPACE_CDR}` |

All scripts are run from this folder (`workbench-scripts/`) as the working directory; they read
`cache/` (controlled cohort cache, not distributed) and write gated aggregates to `outputs/`.

## Run order

`run_order.sh` runs the scripts in this order:

1. Cohort: the `cohort-build/` notebooks and `analysis/00_build_cohort.R`, then 36, 00b, 00c, 00d
   and 50, and `tools/cascade_compare.R`.
2. Analyses: 51 and 06 first, then every other numbered R script in numeric order, then 62 and 60
   (which sources `tools/coarsen_60.R`). Within the numeric order, 68 -> 69 -> 71 and 78 -> 80.
   Scripts 10, 20, 22, 26, 08, 48 and 81 are run again after this pass (81 after 60). Scripts 01, 16
   and the Python scripts 64 (with `sql/icd_any_wgs.sql`), 66 and 67 are run on their own. Scripts 90
   and 91 run in the numeric pass.
3. Figures: fig_32 and fig_35, fig_40 and fig_41, fig_43/fig_43b and fig_44/fig_44b (all source
   fig_42; fig_44 after 07), fig_45 and fig_46, fig_47/fig_47b (after 80), then fig_48 (small-cell
   check of every plotted-value file).
4. Tables: `tools/build_supp_s1_s10.py`, `tools/build_supp_s11_s17.py`,
   `tools/build_source_data.py` (run from this folder with `tools/` on `PYTHONPATH`).

## Supplementary Tables S11-S17

`tools/build_supp_s11_s17.py` builds Table S12 from scripts 80 (spline hazard ratios, tests, AIC
and reported age range) and 78 (per-decade trend), Table S13 from script 81 (each group followed
from the first age with at least 20 at risk) and Table S15 from script 81 (absolute-risk differences
and interaction contrast). Tables S11, S14 and S16 come from scripts 62 and 60, and Table S17 from
script 64 and the cohort-construction comparison.

## Released workbooks

After the builders ran, the released workbooks received a final disclosure and labeling pass that
is not encoded in the builders: additional complementary suppression (lower bounds for the Fig. 4
non-carrier stratum events, the Fig. 2 HCM-class events, the Fig. 3 sensitivity-scheme and Table
S13 at-risk counts, and Table S12 reported ages), relabeled headers and footnotes, table numbering
(the S1-S10 builder writes the script-71 sensitivity as S5j and the script-65 count as S5k; in the
released workbook, Table S5j is the script-65 count), and the plotted-value Source Data sheets
exported by fig_40-fig_44. Rerunning the builders therefore reproduces the workbooks before that
pass, not the released ones. The "Supplementary Fig. S7" sheet of `tools/build_source_data.py`
reads the full-range spline curves written by `analysis/fig_47b_figS7_spline_full.R`
(`outputs/figures/SourceData_FigS7_full_curves.csv`), the plotted values released for that figure.

## Dependencies

R 4.4 with the packages in `R_PACKAGES.txt`; Python 3.10 or later with the packages in
`requirements.txt`; `bcftools` on `PATH` for script 66; `plink`, `plink2`, `dsub` and pgsc_calc for
the cohort-build notebooks. Package versions are those of the All of Us Researcher Workbench image
used for the run; the tested public runner pins its own environment (see the top-level README).

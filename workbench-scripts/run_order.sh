#!/bin/bash
# run_order.sh
# Purpose: Runs the analysis, figure and table scripts in order. Run from this folder (workbench-scripts/)
#          in the All of Us Researcher Workbench, with tools/ on PYTHONPATH, after the cohort-build/
#          notebooks and analysis/00_build_cohort.R.
# Each step writes gated aggregates to outputs/ and a log to cache/log_<script>.txt.
set -u
run_r()  { Rscript "analysis/$1.R" > "cache/log_$1.txt" 2>&1; echo "$1 rc=$?"; }
run_py() { python3 "analysis/$1.py" > "cache/log_$1.txt" 2>&1; echo "$1 rc=$?"; }
mkdir -p cache outputs

# 1. Analytic cohort
run_py 36_pull_demographics
for s in 00b_build_cohort_full 00c_dcm_i420_primary 00d_ttn_reclass; do run_r "$s"; done
run_py 50_pull_first_adult_ehr
Rscript tools/cascade_compare.R > cache/log_cascade_compare.txt 2>&1; echo "cascade_compare rc=$?"

# 2. Analyses on the analytic cohort: 51 and 06 first, then every other numbered R script in
#    numeric order, then 62 and 60 (60 sources tools/coarsen_60.R)
SKIP='^(00|00b|00c|00d|01|16|36)_|^51_join|^06_|^60_|^62_'
REST=$(ls analysis/[0-9]*.R | xargs -n1 basename | sed 's/\.R$//' | grep -v -E "$SKIP")
for s in 51_join_first_adult_ehr 06_arrhythmia_split $REST 62_ancestry_variant_drivers 60_interaction_ancestry_censoring; do
  run_r "$s"
done
# second pass after the main pass (81 after 60)
for s in 10_curation_transparency 20_fig3_binned_incidence 22_primary_cohort_tables \
         26_fig1_gene_distribution 08_time_to_event 48_sensitivity_batch \
         81_s13_s15_cumulative_incidence; do
  run_r "$s"
done
# scripts run on their own (01: attrition; 16: public code dictionary; Python: 64, 66, 67)
for s in 01_attrition 16_supp_table_s2; do run_r "$s"; done
for s in 64_icd_coverage 66_ttn_pair_phase 67_cdr_ror_field_search; do run_py "$s"; done

# 3. Figures (fig_42 is a helper sourced by fig_43/43b/44/44b)
for s in fig_32_figS2_S3 fig_35_fig4 fig_40_fig1 fig_41_fig2 \
         fig_43_fig3_km_truncated fig_43b_fig3_km_full \
         fig_44_figS6_km_truncated fig_44b_figS6_km_full \
         fig_45_figS4 fig_46_figS5 \
         fig_47_figS7_spline fig_47b_figS7_spline_full \
         fig_48_small_cell_check; do
  run_r "$s"
done

# 4. Tables and Source Data
PYTHONPATH=tools python3 tools/build_supp_s1_s10.py
PYTHONPATH=tools python3 tools/build_supp_s11_s17.py
PYTHONPATH=tools python3 tools/build_source_data.py

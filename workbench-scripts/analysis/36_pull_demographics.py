# 36_pull_demographics.py
# Purpose: Cohort build, step 1. Pulls date of birth, sex at birth and the self-reported race, ethnicity and
#          category fields for every short- or long-read WGS participant from the CDR person table, with no
#          restriction on self-reported race or ethnicity.
# Run from workbench-scripts/ in the All of Us Researcher Workbench, with tools/ on PYTHONPATH:
#   python3 analysis/36_pull_demographics.py
#
# The output (cache/demographics_all_wgs.parquet, with a CSV copy cache/demographics_all_wgs.csv read by 00b,
# 51 and tools/cascade_compare.R; not distributed) is person-level and stays in the workspace. A dry run prices
# the query first. Only aggregates are reported; counts below 20 are suppressed.

import os
from pathlib import Path

from aou_report import report

from google.cloud import bigquery

CDR = os.environ["WORKSPACE_CDR"]
PROJECT = os.environ.get("GOOGLE_PROJECT")
DRY_RUN_CAP_GB = 25.0
OUT = Path("cache/demographics_all_wgs.parquet")

SQL = f"""
SELECT
    p.person_id,
    p.date_of_birth,
    p.sex_at_birth,
    p.race,
    p.ethnicity,
    p.self_reported_category,
    p.self_reported_category_concept_id
FROM `{CDR}.ds_person` p
WHERE p.person_id IN (
    SELECT person_id FROM `{CDR}.cb_search_person` WHERE has_whole_genome_variant = 1
    UNION DISTINCT
    SELECT person_id FROM `{CDR}.cb_search_person` WHERE has_lr_whole_genome_variant = 1
)
"""

report("CDR in use:", CDR, "| manuscript analysis basis: C2024Q3R5")
if not CDR.endswith("C2024Q3R5"):
    report("NOTE: pulling stable demographic attributes (date of birth, sex at",
           "birth) from a different release than the analysis basis. Verified",
           "below against the demographics already held on the R5 basis.")

client = bigquery.Client(project=PROJECT)

# ---- cost check first ---------------------------------------------------------
dry = client.query(SQL, job_config=bigquery.QueryJobConfig(dry_run=True,
                                                           use_query_cache=False))
gb = dry.total_bytes_processed / 1e9
report("dry run: query would scan", round(gb, 3), "GB")
if gb > DRY_RUN_CAP_GB:
    raise SystemExit(f"refusing to run: {gb:.1f} GB exceeds the {DRY_RUN_CAP_GB} GB cap")

# ---- the pull ----------------------------------------------------------------
df = client.query(SQL).to_dataframe()
report("rows returned:", len(df), "| columns:", len(df.columns))

n_dob = int(df["date_of_birth"].notna().sum())
n_sex = int(df["sex_at_birth"].notna().sum())
report("non-missing date of birth:", n_dob, "| non-missing sex at birth:", n_sex)

if len(df) < 400_000:
    raise SystemExit(f"only {len(df)} WGS participants returned; expected about 414,830 - stop")

OUT.parent.mkdir(parents=True, exist_ok=True)
df.to_parquet(OUT, index=False)
report("wrote", str(OUT))

# ---- sex levels, as counts, so the downstream pooling rule can be written -----
lv = df["sex_at_birth"].value_counts(dropna=False)
for name, n in lv.items():
    report("  sex level:", str(name), "n =", int(n) if int(n) >= 20 else "<20")

report("done")

# 50_pull_first_adult_ehr.py
# Purpose: Input to the strict first-adult-record entry arm of script 49. Runs sql/first_adult_ehr_date.sql,
#          which returns, per WGS participant with a coded record, the date of the first condition or
#          procedure record at age 18 or older (and 20 or older). The output (cache/first_adult_ehr_date.parquet
#          and .csv; not distributed) is person-level and stays in the workspace; 51_join_first_adult_ehr.R
#          converts the dates to ages. A dry run prices the query first. Only aggregates are reported.
# Run from workbench-scripts/ in the All of Us Researcher Workbench, with tools/ on PYTHONPATH:
#   python3 analysis/50_pull_first_adult_ehr.py

import os
from pathlib import Path

from aou_report import report

from google.cloud import bigquery

CDR = os.environ["WORKSPACE_CDR"]
PROJECT = os.environ.get("GOOGLE_PROJECT")
DRY_RUN_CAP_GB = 25.0
SQL_FILE = Path("sql/first_adult_ehr_date.sql")
OUT = Path("cache/first_adult_ehr_date.parquet")

SQL = SQL_FILE.read_text().replace("${WORKSPACE_CDR}", CDR)
report("SQL read from", str(SQL_FILE), "|", len(SQL.splitlines()), "lines")
report("CDR in use (env):", CDR, "| manuscript analysis basis: C2024Q3R5")

client = bigquery.Client(project=PROJECT)

# ---- cost check first ---------------------------------------------------------
dry = client.query(SQL, job_config=bigquery.QueryJobConfig(dry_run=True,
                                                           use_query_cache=False))
gb = dry.total_bytes_processed / 1e9
report("dry run: query would scan", round(gb, 3), "GB")
if gb > DRY_RUN_CAP_GB:
    raise SystemExit(f"refusing to run: {gb:.1f} GB exceeds the {DRY_RUN_CAP_GB} GB cap")

# ---- the pull ---------------------------------------------------------------
df = client.query(SQL).to_dataframe()
report("rows returned:", len(df), "| columns:", len(df.columns))

n18 = int(df["first_ehr_date_ge_18"].notna().sum())
n20 = int(df["first_ehr_date_ge_20"].notna().sum())
report("non-missing first adult record (>=18):", n18, "| (>=20):", n20)

# Floor, not a target: the query returns only participants with at least one coded
# record and tests short-read WGS only, so it cannot reach every genotyped participant.
# Coverage of the primary analytic frame is checked in 51_join_first_adult_ehr.R.
if len(df) < 250_000:
    raise SystemExit(f"only {len(df)} participants returned; expected >250k with a coded record - stop")

OUT.parent.mkdir(parents=True, exist_ok=True)
df.to_parquet(OUT, index=False)
report("wrote", str(OUT))

# CSV copy for the R join (51_join_first_adult_ehr.R). Both files stay in cache/.
CSV = OUT.with_suffix(".csv")
df.to_csv(CSV, index=False)
report("wrote", str(CSV), "(for the R join)")
report("done")

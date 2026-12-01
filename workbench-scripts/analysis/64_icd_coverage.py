"""64_icd_coverage.py

Purpose: EHR and ICD-code coverage of the sequenced cohort. Counts, among (a) every WGS participant
in the CDR and (b) the 413,843 QC-clean genotyped participants:
  - any EHR record (cb_search_person.has_ehr_data)
  - >=1 ICD-9-CM / ICD-10-CM condition code (source vocabulary), and >=1 with a date
so the attrition from the sequenced cohort to the coded-record base can be reconciled.
Descriptive counts only; person-level flags stay in memory.
Reported in: Table S17
Run from workbench-scripts/ in the All of Us Researcher Workbench: python3 analysis/64_icd_coverage.py
"""
import os
from pathlib import Path

import pandas as pd
from google.cloud import bigquery

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "tools"))
from aou_report import report

CDR = os.environ["WORKSPACE_CDR"]
SQL = Path("sql/icd_any_wgs.sql").read_text().replace("${WORKSPACE_CDR}", CDR)
AUX = Path(os.environ.get("AOU_AUX_DIR", "aou_aux"))
CAP_GB = 50.0
MIN_CELL = 20

report("CDR (env):", CDR, "| SQL names C2024Q3R8:", "C2024Q3R8" in SQL)
client = bigquery.Client(project=os.environ.get("GOOGLE_PROJECT"))
gb = client.query(SQL, job_config=bigquery.QueryJobConfig(dry_run=True, use_query_cache=False)).total_bytes_processed / 1e9
report("dry run:", round(gb, 2), "GB")
if gb > CAP_GB:
    raise SystemExit(f"refusing: {gb:.1f} GB > {CAP_GB} GB cap")
flags = client.query(SQL).to_dataframe()

geno = pd.read_csv("cache/genotype_matrix.csv", sep="\t", usecols=["person_id"])
qc = set(pd.read_csv(AUX / "qc/flagged_samples.tsv", sep="\t", usecols=["s"])["s"].astype(int))
geno = geno[~geno["person_id"].isin(qc)].drop_duplicates()
if len(geno) != 413_843:
    raise SystemExit(f"QC-clean genotyped n = {len(geno)}, expected 413,843 - stop")


def counts(df, label):
    n = len(df)
    row = {"set": label, "n": n,
           "any_ehr": int(df["has_ehr_data"].fillna(0).astype(int).sum()),
           "icd_any": int(df["has_icd"].sum()),
           "icd_dated": int(df["has_icd_dated"].sum())}
    for k in ("any_ehr", "icd_any", "icd_dated"):
        row[k + "_pct"] = round(100 * row[k] / n, 1)
    return row


m = geno.merge(flags, on="person_id", how="left").fillna({"has_ehr_data": 0, "has_icd": 0, "has_icd_dated": 0})
out = pd.DataFrame([counts(flags, "all WGS participants in CDR v8 (cb_search_person)"),
                    counts(m, "QC-clean genotyped (study base)")])
not_in_cdr_flags = int(m["person_id"].isin(flags["person_id"]).eq(False).sum())
num = out[["n", "any_ehr", "icd_any", "icd_dated"]]
if (num < MIN_CELL).any().any():
    raise SystemExit("a count is below 20 - not reporting")
report("genotyped ids absent from cb_search_person WGS flag:", not_in_cdr_flags if not_in_cdr_flags >= MIN_CELL or not_in_cdr_flags == 0 else "<20")
for _, r in out.iterrows():
    report(f"{r['set']}: n={r['n']:,} | any EHR {r['any_ehr']:,} ({r['any_ehr_pct']}%) | "
           f">=1 ICD-9/10-CM code {r['icd_any']:,} ({r['icd_any_pct']}%) | dated {r['icd_dated']:,} ({r['icd_dated_pct']}%)")
Path("outputs").mkdir(exist_ok=True)
with open("outputs/64_icd_coverage.csv", "w") as fh:
    fh.write("# table: WGS participants with any EHR and >=1 ICD-9/10-CM code\n"
             "# script: analysis/64_icd_coverage.py\n# all cells >= 20\n")
    out.to_csv(fh, index=False)
report("wrote outputs/64_icd_coverage.csv")
report("done")

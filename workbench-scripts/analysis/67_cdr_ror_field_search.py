"""67_cdr_ror_field_search.py

Purpose: Search of the CDR schema for return-of-results fields. Does CDR v8 (Controlled Tier) carry any participant-level return-of-results (HDR/PGx)
date or flag? Metadata only: table and column names from INFORMATION_SCHEMA, plus
concept names in the concept table that mention genetic result return. No participant
rows are read.
Reported in: text
Run from workbench-scripts/ in the All of Us Researcher Workbench: python3 analysis/67_cdr_ror_field_search.py
"""
import os

from google.cloud import bigquery

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "tools"))
from aou_report import report

CDR = os.environ["WORKSPACE_CDR"]
client = bigquery.Client(project=os.environ.get("GOOGLE_PROJECT"))

tables = [r.table_name for r in client.query(
    f"SELECT table_name FROM `{CDR}`.INFORMATION_SCHEMA.TABLES ORDER BY table_name").result()]
report("tables in CDR:", len(tables))
hits = [t for t in tables if any(k in t.lower() for k in ("hdr", "return", "result", "genomic", "consent", "gror", "pgx"))]
report("table names matching hdr/return/result/genomic/consent/gror/pgx:", hits or "none")

cols = client.query(f"""
SELECT table_name, column_name FROM `{CDR}`.INFORMATION_SCHEMA.COLUMNS
WHERE REGEXP_CONTAINS(LOWER(column_name), r'hdr|return|gror|pgx|genomic|result_|disclos')
ORDER BY table_name, column_name""").result()
cols = [f"{r.table_name}.{r.column_name}" for r in cols]
report("column names matching hdr/return/gror/pgx/genomic/result_/disclos:", cols or "none")

con = client.query(f"""
SELECT vocabulary_id, domain_id, COUNT(*) AS n_concepts FROM `{CDR}.concept`
WHERE REGEXP_CONTAINS(LOWER(concept_name), r'return of (genetic|genomic|research) result|hereditary disease risk|genetic result.*(return|disclos)|genomic result.*(return|disclos)')
GROUP BY 1, 2 ORDER BY 3 DESC""").result()
con = [(r.vocabulary_id, r.domain_id, r.n_concepts) for r in con]
report("concepts naming genetic-result return (vocabulary, domain, n concepts):", con or "none")
report("done")

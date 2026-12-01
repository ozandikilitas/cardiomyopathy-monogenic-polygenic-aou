"""build_source_data.py
Purpose: assemble the Source Data workbook (Table 1 and the figure source data) from the gated
         aggregate outputs (outputs/*.csv), applying complementary suppression across sheets.
Reported in: Source Data file (Table 1; Figs 1-4; Supplementary Figs S2-S7)
Run from workbench-scripts/ in the All of Us Researcher Workbench: python3 tools/build_source_data.py
"""
import csv, datetime
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font
from aou_report import report

OUT = Path("outputs")
SHEETS = [  # sheet, source csv(s), description
    ("Fig 1a", ["fig1_per_gene.csv"], "Fig 1a - P/LP variants and carriers per gene (full genotyped cohort, N = 413,843)"),
    ("Fig 1b", ["fig1_gene_by_ancestry.csv"], "Fig 1b - Per-gene carrier rate (%) by genetic ancestry (full genotyped cohort)"),
    ("Fig 2", ["38_fig2_timetoevent__carrier_hr_and_penetrance_by_class.csv"], "Fig 2 - Carrier hazard ratios and cumulative probability of diagnosis at ages 50/70 by disease-gene class (delayed-entry Cox, adjusted for sex)"),
    ("Fig 3", ["20_fig3_binned_incidence__fig3_binned_cumulative_incidence_coordinates.csv"], "Fig 3 - Cumulative probability of diagnosis coordinates by age, ancestry and outcome (binned; cells >=20 or suppressed)"),
    ("Fig 4", ["38_fig4_timetoevent__joint_hr_by_ancestry.csv"], "Fig 4 - Joint monogenic x polygenic hazard ratios by ancestry - Overall, European, Admixed American, African ('additive' rows displayed; 'interaction' rows for completeness)"),
    ("Fig S2", ["45_hazard_scale_sensitivities_figS2_pgs_percentile_hr.csv"], "Fig S2 - PGS hazard ratio across percentile by carrier status and ancestry (delayed-entry Cox, RCS spline)"),
    ("Fig S3", ["45_hazard_scale_sensitivities_figS3_pgs_percentile_hr.csv"], "Fig S3 - Matched-PGS hazard ratio across percentile for DCM and HCM by carrier status"),
    ("Fig S4", ["08_time_to_event__ancestry_stratified_hazard_ratios.csv",
                "12_ancestry_prs_performance__pgs_transferability_tests_across_ancestry.csv"],
     "Fig S4 - PGS hazard ratio per SD by genetic ancestry, with transferability tests"),
    ("Fig S5", ["39_supp_arrhythmia_timetoevent__supp_arrhythmia_hr_by_variant_class_and_subtype_cause_specif.csv"], "Fig S5 - Arrhythmia hazard ratios by disease-gene class and subtype (delayed-entry Cox, adjusted for sex)"),
    ("Fig S6", ["41_figS_incident_only_km__figs_incident_only_vs_scheme_b_penetrance_and_event_counts.csv"], "Fig S6 - Incident-only cumulative probability of diagnosis at ages 50/70 vs primary, with event counts"),
    ("Supplementary Fig. S7", ["figures/SourceData_FigS7_full_curves.csv"], "Supplementary Fig. S7 - Carrier and per-SD PGS hazard ratios as smooth functions of attained age (natural cubic spline, 3 df; carrier-only and joint models), plotted values with 95% CIs (written by analysis/fig_47b_figS7_spline_full.R)"),
]
T1 = ["70_table1_by_carrier.csv",
      "21_sex_disaggregated_cohort__sager_sex_disaggregated_cohort_characteristics_categorical.csv",
      "21_sex_disaggregated_cohort__sager_sex_disaggregated_cohort_characteristics_continuous.csv"]

def rows(name):  # drop provenance '#' lines
    with open(OUT / name, newline="") as f:
        return [r for r in csv.reader(f) if r and not r[0].startswith("#")]

def block(ws, title, data):
    ws.append([title]); ws.cell(ws.max_row, 1).font = Font(bold=True)
    for r in data: ws.append(r)
    ws.append([])


# ---------------------------------------------------------------- complementary-suppression helpers
def _lb(n):
    if n < 40:
        return ">=20"
    step = 100 if n >= 1000 else 10
    return f">{(n - 20) // step * step:,}"

def _int(v):
    s = str(v).replace(",", "").strip()
    return int(s) if s.isdigit() else None


rows_any = rows

def gene_cells_to_bound():
    """Differencing check: per gene, Fig 1a total minus the exact six-ancestry cells of the
    gene table must not leave 1-19 (it would expose the suppressed ancestry cells). For each such gene
    the smallest exact ancestry cell is bounded (count and frequency) here and in Fig 1b; the gene
    totals stay exact because they are quoted in the text."""
    def _iv(v):
        s = str(v).replace(",", "").strip()
        return int(s) if s.isdigit() else None
    tot = {r[0]: _iv(r[3]) for r in rows_any("fig1_per_gene.csv")[1:]}
    ga = rows_any("62_ancestry_variant_drivers__gene_level_carriers_and_carriers_per_1_000_by_ancestry.csv")
    hdr = ga[0]; anc = [h.replace("carriers_", "") for h in hdr[1:7]]
    out = {}
    for r in ga[1:]:
        t = tot.get(r[0]); vals = [_iv(v) for v in r[1:7]]
        if t is None: continue
        rem = t - sum(v for v in vals if v is not None)
        if 0 < rem < 20:
            cand = [(v, a) for v, a in zip(vals, anc) if v is not None and v >= 20]
            if cand:
                out[r[0]] = min(cand)[1]
    return out

def fix(sheet, data):
    """Complementary suppression across the download set."""
    hdr = data[0]; ix = {h: k for k, h in enumerate(hdr)}
    body = [list(r) for r in data[1:]]
    if sheet == "Fig 1b":
        bound = gene_cells_to_bound()
        for r in body:
            if bound.get(r[ix["gene"]]) == r[ix["ancestry"]]:
                r[ix["n_carriers"]] = ">=20"; r[ix["carrier_rate_pct"]] = "*"
    if sheet in ("Fig 2", "Fig S5"):
        # 'Any CM' analysed carriers differ from the analytic carrier total by fewer than 20
        for r in body:
            if r[ix["variant_class"]] == "Any CM" and _int(r[ix["n_class_carriers"]]) is not None:
                r[ix["n_class_carriers"]] = _lb(_int(r[ix["n_class_carriers"]]))
    if sheet == "Fig 3":
        # cumulative events rise by 1-19 between bins: drop; overall at-risk minus the three plotted
        # ancestries leaves a 1-19 remainder at some bins: bound the overall row there
        j = ix["n_events_cum"]
        key = lambda r: (r[ix["outcome"]], r[ix["scheme"]], r[ix["age"]])
        grp = {}
        for r in body: grp.setdefault(key(r), {})[r[ix["stratum"]]] = r
        for g in grp.values():
            if "overall" in g:
                tot = _int(g["overall"][ix["n_at_risk"]])
                parts = [_int(g[a][ix["n_at_risk"]]) for a in ("eur", "afr", "amr") if a in g]
                if tot is not None and parts and 0 < tot - sum(p for p in parts if p is not None) < 20:
                    g["overall"][ix["n_at_risk"]] = _lb(tot)
        return [[v for k, v in enumerate(r) if k != j] for r in [hdr] + body]
    if sheet == "Fig 4":
        # carrier cells: overall minus European, African and Admixed American leaves <20 (the other
        # ancestries are not plotted), so the smallest plotted ancestry (Admixed American) is bounded
        for r in body:
            if r[ix["ancestry"]] == "Admixed American" and str(r[ix["carrier_val"]]) == "1" and _int(r[ix["n_cases"]]) is not None:
                r[ix["n_cases"]] = _lb(_int(r[ix["n_cases"]]))
    if sheet == "Supplementary Fig. S7" and {"effect", "band", "events_c1"} <= set(ix):
        # (applies to an age-band input only; the spline curves carry no counts)
        # DCM carrier band counts sum to the DCM carrier-event total (within 20 of the gene-matched count)
        dcm = [r for r in body if r[ix["outcome"]] == "DCM" and r[ix["effect"]] == "carrier" and _int(r[ix["events_c1"]]) is not None]
        if dcm:
            band = min(dcm, key=lambda r: _int(r[ix["events_c1"]]))[ix["band"]]
            for r in body:
                if r[ix["outcome"]] == "DCM" and r[ix["band"]] == band and _int(r[ix["events_c1"]]) is not None:
                    r[ix["events_c1"]] = ">=20"
    return [hdr] + body

wb = Workbook()
t1 = wb.active; t1.title = "Table 1"
block(t1, "Table 1 | Cohort characteristics by carrier status", [])
# pivot long Table 1 to the manuscript layout
long = rows(T1[0]); hdr, body = long[0], long[1:]
cols = ["Genotyped carriers", "Genotyped non-carriers", "EHR-linked carriers", "EHR-linked non-carriers"]
order, cell = [], {}
for b, ch, col, v in body:
    if (b, ch) not in order: order.append((b, ch))
    cell[b, ch, col] = v
out, last = [["Characteristic"] + cols], None
for b, ch in order:
    if b != last and b != "N": out.append([b])
    last = b
    out.append([ch] + [cell.get((b, ch, c), "N/A") for c in cols])
block(t1, "Block A: Table 1", out)
def sager_complementary(data):
    """A '<20' sex cell is recoverable from the Table 1 total minus the other two sexes, so the largest
    other cell of that variable/level is shown as a lower bound (>= 20 below the true value) and its
    percentage masked (All of Us complementary suppression, as in Table 1)."""
    hdr, body = data[0], data[1:]
    iv, il, isx, i_n, ip = (hdr.index(c) for c in ("variable", "level", "sex", "n", "pct_within_sex"))
    groups = {}
    for r in body: groups.setdefault((r[iv], r[il]), []).append(r)
    for g in groups.values():
        if any(r[i_n].strip() == "<20" for r in g):
            big = max((r for r in g if r[i_n].strip() not in ("<20", "")), key=lambda r: int(r[i_n]))
            n = int(big[i_n]); step = 100 if n >= 1000 else 10
            big[i_n] = f">{(n - 20) // step * step:,}"; big[ip] = "*"
    return [hdr] + body
block(t1, "Block B: SAGER companion - categorical (sex-disaggregated)", sager_complementary(rows(T1[1])))
block(t1, "Block B: SAGER companion - continuous (sex-disaggregated)", rows(T1[2]))

readme = wb.create_sheet("README", 1)
readme.append(["Sheet", "Source aggregate output (outputs/)", "Description"])
readme.append(["Table 1", "; ".join(T1), "Table 1 - cohort characteristics by carrier status, with SAGER sex-disaggregated companion"])
for sheet, srcs, desc in SHEETS:
    ws = wb.create_sheet(sheet)
    ws.append([desc]); ws.cell(1, 1).font = Font(bold=True); ws.append([])
    for s in srcs:
        if len(srcs) > 1: block(ws, s, rows(s))
        else:
            data = [r for r in rows(s) if not (sheet == "Fig 4" and r[1] in ("East Asian", "South Asian", "Middle Eastern"))]
            for r in fix(sheet, data):  # Fig 4: EAS/SAS/MID not plotted (carrier events < 20 even pooled)
                ws.append(r)
    readme.append([sheet, "; ".join(srcs), desc])
readme.append([])
readme.append([f"Built {datetime.date.today()} by tools/build_source_data.py. All counts are aggregates; cells below 20 participants are suppressed."])

dst = Path("source_data/Source Data.xlsx"); dst.parent.mkdir(exist_ok=True)
wb.save(dst)
report("wrote", dst, "sheets:", wb.sheetnames, "| Table 1 rows:", len(out),
       "| sheet rows:", {s: wb[s].max_row for s in wb.sheetnames})

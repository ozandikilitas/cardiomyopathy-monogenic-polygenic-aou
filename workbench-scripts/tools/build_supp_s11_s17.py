"""build_supp_s11_s17.py
Purpose: assemble Supplementary Tables S11-S17 from the gated aggregate outputs (outputs/*.csv),
         applying complementary suppression across tables.
Reported in: Supplementary Tables S11-S17
Run from workbench-scripts/ in the All of Us Researcher Workbench: python3 tools/build_supp_s11_s17.py
gnomAD rows come from the public gnomAD v4 API (inputs_public/), not from All of Us data."""
import csv, datetime
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font
from aou_report import report

OUT = Path("outputs")
TABLES = [  # sheet, [(source, block title)], caption
    ('S11', [('62_ancestry_variant_drivers__carrier_prevalence_by_ancestry_full_genotyped_cohort.csv', 'Carrier prevalence by ancestry'), ('62_ancestry_variant_drivers__variants_with_20_carriers_in_south_asian_or_african_ancestry.csv', 'Variants with >=20 South Asian or African-ancestry carriers'), ('62_ancestry_variant_drivers__carrier_prevalence_by_ancestry_with_the_sas_or_afr_leading_v.csv', 'Prevalence without the leading variants'), ('62_ancestry_variant_drivers__gene_level_carriers_and_carriers_per_1_000_by_ancestry.csv', 'Gene-level carriers per 1,000 by ancestry'), ('../inputs_public/gnomad_v4_afr_leading_variants.csv', 'gnomAD v4 frequencies (public gnomAD API, 17 Oct 2026)'), ('60_interaction_ancestry_censoring__sensitivity_mybpc3_11_47333189_c_g_myh7_14_23424842_c_t_carr.csv', 'Sensitivity: carrier HRs without MYBPC3 c.3330+5G>C and MYH7 p.Arg869His')],
     'Variants underlying ancestry differences in carrier prevalence'),
    ('S12', [('80_age_spline__spline_hr_at_ages_40_50_60_70_df_3_primary_df_2_and_4_sensit.csv', 'Hazard ratios at ages 40, 50, 60 and 70 (natural cubic spline in attained age; df 3 primary, df 2 and 4 sensitivity)'), ('80_age_spline__spline_likelihood_ratio_tests.csv', 'Likelihood-ratio tests for variation with age'), ('80_age_spline__spline_aic_by_df.csv', 'AIC by spline degrees of freedom'), ('80_age_spline__spline_released_age_range.csv', 'Age range over which spline estimates are reported'), ('78_age_trend__per_decade_carrier_x_age_trend_published_vs_attained_age_ref.csv', 'Per-decade carrier x age and PGS x age trend')],
     'Age-varying carrier and per-SD PGS hazard ratios: natural cubic spline in attained age and per-decade trend'),
    ('S13', [('81_s13_s15_cumulative_incidence__s13_aj_cumulative_incidence_with_95_ci_each_group_from_first.csv', 'Cumulative incidence (%, 95% CI) at ages 40-80')],
     'Aalen-Johansen cumulative incidence by carrier status x PGS group, death as a competing event; each group followed from the first age with at least 20 at risk'),
    ('S14', [('60_interaction_ancestry_censoring__carrier_x_pgs_interaction_decomposition_per_sd_pgs.csv', 'Interaction decomposition')],
     'Carrier x PGS interaction excluding sarcomeric carriers and with subtype-specific scores'),
    ('S15', [('81_s13_s15_cumulative_incidence__s15_interaction_contrast_with_the_s13_risk_set_rule_vs_scrip.csv', 'Absolute risk differences and interaction contrast (percentage points)')],
     'Interaction between carrier status and high PGS on the absolute-risk scale'),
    ('S16', [('60_interaction_ancestry_censoring__harrell_s_c_by_ancestry_genetic_predictors_only_age_time_sca.csv', "Harrell's C")],
     "Harrell's C-statistics with 95% CI, overall and by genetic ancestry, genetic predictors only"),
    ('S17', [('cascade_compare__attrition_restricted_vs_full_cohort_rdata_pipeline.csv', 'Cohort construction and attrition'), ('64_icd_coverage.csv', 'EHR coverage of the sequenced cohort (any EHR record; >=1 ICD-9/10-CM code)')],
     'Cohort attrition and EHR coverage'),
]

def rows_any(name):
    with open(OUT / name, newline="") as f:
        return [r for r in csv.reader(f) if r and not r[0].startswith("#")]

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

def rows(name):
    with open(OUT / name, newline="") as f:
        out = [r for r in csv.reader(f) if r and not r[0].startswith("#")]
    return complementary(name, out)

def complementary(name, out):
    """Complementary suppression for carrier counts by ancestry (All of Us policy, as in Table 1).
    Middle Eastern carriers are <20 and the overall carrier total is exact in the text, so the
    European carrier count is shown as a lower bound and prevalences are rounded to 2 decimals
    (3 decimals of European prevalence would pin the count to within ~3)."""
    if name.startswith("cascade_compare__"):
        # carrier columns predate the TTN complex-allele reclassification and would reveal the exact
        # genotyped carrier total; only participant counts are reported.
        keep = [j for j, h in enumerate(out[0]) if h not in ("carriers", "carrier_pct")]
        return [[r[j] for j in keep] for r in out]
    hdr = out[0]
    def col(h):
        return hdr.index(h) if h in hdr else None
    def is_exact(v):
        return v.replace(",", "").strip().isdigit()
    # Differencing check ----------------------------------------------------------------------
    # HCM / DCM carrier-event counts sit within 20 of the any-carrier (Table 1) and gene-matched (S4a)
    # counts, so they are shown as ">=20" wherever they appear (as already done in S5b/S5i).
    if name.startswith(("60_interaction_ancestry_censoring__carrier_x_pgs_interaction_decomposition", "60_interaction_ancestry_censoring__harrell_s_c_by_ancestry", "60_interaction_ancestry_censoring__sensitivity_mybpc3")):
        j, jo = col("carrier_events"), col("outcome")
        for r in out[1:]:
            if r[jo] in ("HCM", "DCM") and is_exact(r[j]):
                r[j] = ">=20"
        return out
    # Spline age range (script 80): HCM / DCM carrier-event totals sit within 20 of the
    # any-carrier and gene-matched counts, so they are shown as ">=20" (as for script 60 above).
    if name.startswith("80_age_spline__spline_released_age_range"):
        j, jo = col("n_carrier_events"), col("outcome")
        for r in out[1:]:
            if r[jo] in ("HCM", "DCM") and is_exact(r[j]):
                r[j] = ">=20"
        return out
    # Aalen-Johansen grid (script 81): cumulative event counts rise by 1-19 between grid ages; drop the column.
    if name.startswith("81_s13_s15_cumulative_incidence__s13_"):
        j = col("n_events")
        return [[v for k, v in enumerate(r) if k != j] for r in out]
    # Interaction contrast (script 81): report the script-81 estimates only; drop the script-60
    # comparison columns.
    if name.startswith("81_s13_s15_cumulative_incidence__s15_interaction_contrast"):
        drop = {col(h) for h in ("est_pub", "lo_pub", "hi_pub") if col(h) is not None}
        return [[v for k, v in enumerate(r) if k not in drop] for r in out]
    if name.startswith("62_ancestry_variant_drivers__gene_level_carriers"):
        bound = gene_cells_to_bound()
        for r in out[1:]:
            if r[0] in bound:
                a = bound[r[0]]
                r[hdr.index("carriers_" + a)] = ">=20"; r[hdr.index("freq_per_1000_" + a)] = "NA"
        return out
    if not name.startswith("62_ancestry_variant_drivers__carrier_prevalence_by_ancestry"):
        return out
    hdr = out[0]
    for r in out[1:]:
        for j, h in enumerate(hdr):
            if h.startswith("prev") and r[j] not in ("", "NA"):
                r[j] = f"{float(r[j]):.2f}"
            if h == "carriers" and r[0] == "eur":
                n = int(r[j].replace(",", "").strip())
                r[j] = f">{(n - 20) // 100 * 100:,}"
    return out

wb = Workbook(); idx = wb.active; idx.title = "Index"
idx.append(["Sheet", "Caption", "Source (outputs/)"])
for c in idx[1]: c.font = Font(bold=True)
for sheet, srcs, cap in TABLES:
    ws = wb.create_sheet(sheet)
    ws.append([f"Supplementary Table {sheet} | {cap}"]); ws.cell(1, 1).font = Font(bold=True); ws.append([])
    for src, title in srcs:
        ws.append([title]); ws.cell(ws.max_row, 1).font = Font(bold=True)
        for r in rows(src): ws.append(r)
        ws.append([])
    idx.append([sheet, cap, "; ".join(s for s, _ in srcs)])
idx.append([])
idx.append([f"Built {datetime.date.today()} by tools/build_supp_s11_s17.py. Aggregates only; cells below 20 participants are suppressed."])
dst = Path("source_data/Supplementary_Tables_S11-S17.xlsx"); wb.save(dst)
report("wrote", dst, "| sheet rows:", {s: wb[s].max_row for s in wb.sheetnames})

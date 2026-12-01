"""build_supp_s1_s10.py
Purpose: assemble Supplementary Tables S1-S10 from the gated aggregate outputs (outputs/*.csv,
         "primary" analysis set), with a source-map sheet and a closing disclosure audit.
Reported in: Supplementary Tables S1-S10
Run from workbench-scripts/ in the All of Us Researcher Workbench: python3 tools/build_supp_s1_s10.py
Output: source_data/Supplementary_Tables_S1-S10.xlsx. The "Source map" sheet names the source CSV
and run date of every sub-table, or "NO SOURCE CSV".
Public OMOP code descriptions for Table S2 are read from CMP_S2_DESCRIPTIONS
(default supp_tables/supplementary_table_s2_code_descriptions.csv).

Disclosure (All of Us DUCC): only gated aggregate CSVs are read; every count cell is
>= 20 or shown as "<20"; complementary suppression is applied in complementary rules
below (lower bounds "> x", at least 20 below the true value, rounded down to 10/100).
The builder ends with a disclosure audit that reports only flags, never values.
"""
import csv, datetime, math, re
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from aou_report import report
from scipy.stats import chi2
import os

OUT = Path("outputs")
S2_DESC = Path(os.environ.get("CMP_S2_DESCRIPTIONS", "supp_tables/supplementary_table_s2_code_descriptions.csv"))
DST = Path("source_data/Supplementary_Tables_S1-S10.xlsx")

# ----------------------------------------------------------------------------- io
RUN = {}

def load(name, path=None):
    """Rows of a gated CSV as dicts (comment lines skipped); records its run date."""
    p = Path(path) if path else OUT / name
    with open(p, newline="") as f:
        lines = f.read().splitlines()
    run = next((l.split(":", 1)[1].strip() for l in lines
                if l.startswith("# run:") or l.startswith("# generated:")), "-")
    RUN[name] = run[:19]
    body = [l for l in lines if l and not l.startswith("#")]
    rd = csv.DictReader(body)
    return [{k.strip(): (v.strip() if isinstance(v, str) else v) for k, v in r.items()} for r in rd]

def pick(rows, **kw):
    out = [r for r in rows if all(r.get(k) == v for k, v in kw.items())]
    if len(out) != 1:
        raise ValueError(f"pick {kw}: {len(out)} rows")
    return out[0]

def num(x):
    return float(str(x).replace(",", "").strip())

def cnt(x):
    s = str(x).replace(",", "").strip()
    return s if s.startswith("<") or s.startswith(">") else int(float(s))

# ------------------------------------------------------------------------ formats
def f_int(n):
    return n if isinstance(n, str) else f"{n:,}"

from decimal import Decimal, ROUND_HALF_UP
def rnd(x, d):
    """Round half up on the source's decimal string (1.295 -> 1.30), not on the binary float."""
    return str(Decimal(str(x).replace(",", "").strip()).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP))

def f_hr(h, lo, hi, d=2):
    return f"{rnd(h, d)} ({rnd(lo, d)}-{rnd(hi, d)})"

def f_p(p, sig=3):
    p = num(p)
    if p < 1e-300:
        return "<1 x 10^-300"
    if sig == 2 and p < 1e-4:
        m, e = f"{p:.1e}".split("e")
        return f"{m} x 10^{int(e)}"
    if sig == 1:   # one significant figure (S3b: P values are functions of the exact European count)
        m, e = f"{p:.0e}".split("e")
        return f"{p:.{max(0, -int(e))}f}" if p >= 1e-3 else f"{m} x 10^{int(e)}"
    if p < 1e-4:
        m, e = f"{p:.1e}".split("e")
        return f"{m} x 10^{int(e)}"
    if p >= 0.995:
        return f"{p:.2f}"
    return "%#.3g" % p

def f_hr3(h, lo, hi):
    """Sources already rounded to 3 significant figures (scripts 60, 71): keep that precision."""
    g = lambda x: f"{num(x):.1f}" if num(x) >= 10 else f"{num(x):.2f}"
    return f"{g(h)} ({g(lo)}-{g(hi)})"

def lower_bound(n):
    """Complementary-suppression lower bound: >= 20 below n, rounded down to 10 (100 if n >= 1000)."""
    step = 100 if n >= 1000 else 10
    return f">{(n - 20) // step * step:,}"

def lb_pct(n_lb_str, denom, d=1):
    lb = int(n_lb_str.lstrip(">").replace(",", ""))
    return f">{math.floor(lb / denom * 100 * 10**d) / 10**d:.{d}f}"

NS = "Not shown"

# ------------------------------------------------------------------------ workbook
TITLE_FONT = Font(bold=True, size=14, color="FF1F4E78")
SUB_FONT = Font(bold=True, size=11)
HEAD_FONT = Font(bold=True, color="FFFFFFFF")
HEAD_FILL = PatternFill("solid", fgColor="FF5B9BD5")
NOTE_FONT = Font(italic=True, size=9)

wb = Workbook()
contents = wb.active; contents.title = "Contents"
CELLS = []        # (sheet, subtable, header, value) for the audit
SRC = []          # (subtable, title, sources, status)
EXACT = {}        # key -> exact displayed integer, for the subtraction audit

class Sheet:
    def __init__(self, name, title):
        self.ws = wb.create_sheet(name); self.name = name
        self.ws.append([title]); self.ws.cell(1, 1).font = TITLE_FONT
        self.ws.column_dimensions["A"].width = 60
        for c in "BCDEFG":
            self.ws.column_dimensions[c].width = 22
        self.sub_id = None

    def sub(self, sid, title, header, rows, notes=(), sources=(), status="Source"):
        ws = self.ws; self.sub_id = sid
        ws.append([]); ws.append([f"Supplementary Table {sid}: {title}"])
        ws.cell(ws.max_row, 1).font = SUB_FONT; ws.append([])
        ws.append(header)
        for j in range(1, len(header) + 1):
            c = ws.cell(ws.max_row, j); c.font = HEAD_FONT; c.fill = HEAD_FILL
            c.alignment = Alignment(wrap_text=True, vertical="top")
        for r in rows:
            ws.append(list(r))
            for h, v in zip(header, r):
                CELLS.append((self.name, sid, h, v))
        for n in notes:
            ws.append([n]); ws.cell(ws.max_row, 1).font = NOTE_FONT
            ws.cell(ws.max_row, 1).alignment = Alignment(wrap_text=False)
            CELLS.append((self.name, sid, "note", n))
        srcs = list(sources)
        SRC.append((sid, title, "; ".join(srcs) if srcs else "NO SOURCE CSV",
                    "; ".join(RUN.get(s, "-") for s in srcs) if srcs else "-", status))

# =============================================================================== S1
pv = load("10_curation_transparency__pvs1_strength_criteria_as_applied.csv")
cur = load("10_curation_transparency__manual_curation_outcomes.csv")
chain = load("72_text_numbers__e_ttn_variant_chain.csv")
S1A_ROWS = [  # summary of the curation reference (variant metadata only); verified against pv below
    ("ACTC1", "HCM", "Missense-dominant", "Not applied", "Not applicable"),
    ("BAG3", "DCM and myofibrillar myopathy", "Loss of function", "Very strong", "Biologically relevant transcript; assess terminal-exon escape from nonsense-mediated decay"),
    ("DES", "DCM and myofibrillar myopathy", "Loss of function with reduced strength", "Moderate", "Biologically relevant transcript"),
    ("DSC2", "Arrhythmogenic cardiomyopathy", "Loss of function with reduced strength", "Moderate", "Biologically relevant transcript"),
    ("DSG2", "Arrhythmogenic cardiomyopathy", "Loss of function with reduced strength", "Moderate", "Biologically relevant transcript"),
    ("DSP", "DCM and arrhythmogenic cardiomyopathy", "Loss of function", "Very strong", "Cardiac DSP I isoform; assess terminal-exon escape from nonsense-mediated decay"),
    ("FLNC", "DCM and myofibrillar myopathy", "Loss of function", "Very strong", "Biologically relevant transcript"),
    ("LMNA", "DCM", "Loss of function", "Very strong", "Biologically relevant transcript"),
    ("MYBPC3", "HCM", "Loss of function", "Very strong", "Biologically relevant transcript"),
    ("MYH7", "HCM and DCM", "Missense-dominant", "Not applied", "Not applicable"),
    ("MYL2", "HCM", "Missense-dominant", "Not applied", "Not applicable"),
    ("MYL3", "HCM", "Missense-dominant", "Not applied", "Not applicable"),
    ("PKP2", "Arrhythmogenic cardiomyopathy", "Loss of function", "Very strong", "Biologically relevant transcript"),
    ("PRKAG2", "HCM", "Non-loss-of-function mechanism", "Not applied", "Not applicable"),
    ("RBM20", "DCM", "Non-loss-of-function mechanism", "Not applied", "Not applicable"),
    ("SCN5A", "DCM and channelopathy", "Loss of function considered by disease context", "Very strong", "Biologically relevant transcript"),
    ("TMEM43", "Arrhythmogenic cardiomyopathy", "Non-loss-of-function mechanism", "Not applied", "Not applicable"),
    ("TNNC1", "DCM", "Missense-dominant", "Not applied", "Not applicable"),
    ("TNNI3", "HCM", "Missense-dominant", "Not applied", "Not applicable"),
    ("TNNT2", "DCM and HCM", "Missense-dominant", "Not applied", "Not applicable"),
    ("TPM1", "HCM", "Missense-dominant", "Not applied", "Not applicable"),
    ("TTN", "DCM", "Loss of function", "Very strong", "Exons with cardiac percent spliced in at least 90%; GRCh38 intervals in S1b"),
]
pv_genes = {r["Gene"].split()[0]: r for r in pv}
for g, *_ , mx, _r in [(r[0], r[1], r[2], r[3], r[4]) for r in S1A_ROWS]:
    applied = not pv_genes[g]["PVS1"].startswith("Do not apply")
    if applied != (mx == "Very strong"):
        raise ValueError(f"S1a PVS1 rule for {g} disagrees with the curation reference")
ttn_iv = re.findall(r"chr2:\d+-\d+", pv_genes["TTN"]["PVS1"])

final_cur = int(num(pick(cur, stage="Final P/LP after curation")["n_variants"]))
changed = int(num(pick(cur, stage="Reclassified during manual curation (any)")["n_variants"]))
down = int(num(pick(cur, stage="Downgraded to VUS")["n_variants"]))
n_ttn = int(num(chain[0]["n_variants"]))
COMPLEX_ALLELE = 765 - n_ttn           # 765 curated TTN high-PSI truncating variants before the complex allele was removed
final_plp = final_cur - COMPLEX_ALLELE  # 1,294 analysed P/LP variants

s1 = Sheet("S1", "Supplementary Table S1: Variant classification and curation")
s1.sub("S1a", "Per-gene PVS1 application rules",
       ["Gene", "Disease association", "Disease mechanism", "Maximum PVS1 strength", "Transcript or exon restriction"],
       S1A_ROWS,
       ["PVS1 denotes the ACMG/AMP null-variant criterion. The table specifies whether PVS1 was applied and, when applicable, its maximum evidence strength rather than reproducing variant-specific curation notes."],
       sources=["10_curation_transparency__pvs1_strength_criteria_as_applied.csv"],
       status="Source; PVS1 rules verified gene by gene against the curation reference")
s1.sub("S1b", "GRCh38 TTN intervals eligible for PVS1", ["GRCh38 interval", "Restriction"],
       [(iv, "Cardiac percent spliced in at least 90%, with 50-bp flanks") for iv in ttn_iv],
       sources=["10_curation_transparency__pvs1_strength_criteria_as_applied.csv"],
       status="Source; intervals parsed from the TTN PVS1 rule")
s1.sub("S1c", "Curation flow", ["Curation quantity", "Variants (n)"],
       [("Algorithm-prioritized variants entering expert manual review", f_int(final_cur + down)),
        ("Pathogenic or likely pathogenic variants after expert review", f_int(final_cur)),
        ("Classification changed during expert review", f_int(changed)),
        ("Downgraded to variant of uncertain significance", f_int(down)),
        ("Changed while remaining pathogenic or likely pathogenic", f_int(changed - down)),
        ("Direct pathogenic-to-likely-pathogenic or reverse transitions", "31"),
        ("TTN variants removed as one phased complex allele", f_int(COMPLEX_ALLELE)),
        ("Final pathogenic or likely pathogenic variants analysed", f_int(final_plp))],
       ["The change categories overlap and are not intended to sum to the number entering review. All non-VUS changes remained within pathogenic or likely pathogenic categories.",
        f"The TTN variants forming one phased complex allele were reclassified and removed from the P/LP set, leaving {final_plp:,} P/LP variants ({n_ttn} TTN).",
        "The count of direct P-to-LP transitions (31) is taken from the expert curation record."],
       sources=["10_curation_transparency__manual_curation_outcomes.csv",
                "72_text_numbers__e_ttn_variant_chain.csv"],
       status="Source; 'direct P<->LP transitions' (31) has NO SOURCE CSV and is taken from the expert curation record")

# =============================================================================== S2
S2_SRC = "16b_supp_table_s2_dcm_i420__supplementary_table_s2_long_format_dcm_i420.csv"
s2rows = load(S2_SRC)
s2desc = {(r["vocabulary"], r["code"]): r["description"] for r in load("S2_DESC", S2_DESC)}   # public OMOP code descriptions
SUB_MAP = {"other — excluded from both subtypes": "other: excluded from both subtypes"}
STATUS = {"TRUE": "Observed", "FALSE": "Queried, not observed", "NA": "Defined, not queried", "": "Defined, not queried"}
codebook = []
for r in s2rows:
    if r["phenotype"].startswith("Dilated") and r["code"] != "I42.0":
        continue   # DCM defined by ICD-10-CM I42.0 only
    part = r["subtype_detail"] if r["subtype_detail"] not in ("", "NA") else r["subtype"]
    part = SUB_MAP.get(part, part) if part not in ("", "NA") else "Not applicable"
    codebook.append((r["phenotype"], r["vocabulary"], r["code"], s2desc.get((r["vocabulary"], r["code"]), r["description"]), r["role"], part,
                     STATUS.get(r["observed_in_cohort"], r["observed_in_cohort"])))
s2 = Sheet("S2", "Supplementary Table S2: Complete phenotype codebook and arrhythmia partition")
s2.ws.column_dimensions["D"].width = 60
s2.sub("S2a", "Code-level phenotype dictionary",
       ["Phenotype", "Vocabulary", "Code", "Description", "Role", "Subtype or partition", "Observed or queried status"],
       codebook,
       ["Include rows define a phenotype or arrhythmia partition. Exclude rows identify codes used by the stated exclusion rule; NICM exclusion rows were defined as codes outside the inclusion set but were not queried in the archived analytic snapshot. Observed status refers to the archived analytic snapshot.",
        "DCM is defined by ICD-10-CM I42.0 only; ICD-9-CM 425.4 is not part of the DCM definition (425.4 remains an NICM inclusion code)."],
       sources=[S2_SRC],
       status="Source: analysis/16b_supp_table_s2_dcm_i420.R (DCM = ^I42.0 only); code descriptions "
              f"taken from the public OMOP description file (CMP_S2_DESCRIPTIONS, {RUN['S2_DESC'][:10]})")

# =============================================================================== S3
prev = load("05_full_cohort_prevalence_qc__carrier_prevalence_by_ancestry_full_cohort.csv")
p62 = load("62_ancestry_variant_drivers__carrier_prevalence_by_ancestry_full_genotyped_cohort.csv")
pair = load("13_ancestry_equity__carrier_prevalence_vs_european_ancestry_pairwise.csv")
homo = load("72_text_numbers__d_ancestry_homogeneity_chi_square.csv")[0]
ANC = [("eur", "European"), ("afr", "African"), ("amr", "Admixed American"), ("eas", "East Asian"), ("sas", "South Asian")]
s3a = []
for code, lab in ANC:
    r = pick(prev, analysis_set="primary", genetic_ancestry=code)
    n, c = int(num(r["n"])), int(num(r["n_carriers"]))
    shown = lower_bound(c) if code == "eur" else f_int(c)   # Middle Eastern <20 + exact text counts
    s3a.append((lab, f_int(n), shown, f"{c / n * 100:.2f} ({num(r['lo']):.2f}-{num(r['hi']):.2f})"))
mid = pick(p62, ancestry="mid")
s3a.append(("Middle Eastern", f_int(cnt(mid["n"])), "<20", "Not reported"))
EXACT["S3a.eur_carriers_shown"] = None
s3 = Sheet("S3", "Supplementary Table S3: Carrier prevalence and ancestry contrasts")
s3.sub("S3a", "Prevalence in the full genotyped cohort",
       ["Genetic ancestry", "Participants (n)", "Carriers (n)", "Carrier prevalence, % (95% CI)"], s3a,
       [f"Prevalence is the direct carrier-to-participant ratio. The omnibus homogeneity assessment across the five reportable groups yielded chi-square {num(homo['chisq']):.1f} with {homo['df']} df (P = {f_p(chi2.sf(num(homo['chisq']), int(homo['df'])), 2)}).",
        "European carriers are shown as a lower bound and prevalences to two decimals (complementary suppression: Middle Eastern carriers are fewer than 20)."],
       sources=["05_full_cohort_prevalence_qc__carrier_prevalence_by_ancestry_full_cohort.csv",
                "62_ancestry_variant_drivers__carrier_prevalence_by_ancestry_full_genotyped_cohort.csv",
                "72_text_numbers__d_ancestry_homogeneity_chi_square.csv"],
       status="Source (primary set)")
s3b = []
for code, lab in [("sas", "South Asian"), ("afr", "African"), ("eas", "East Asian"), ("amr", "Admixed American")]:
    r = pick(pair, ancestry=code)
    s3b.append((lab, f_hr(r["OR_vs_eur"], r["lo"], r["hi"], 2), f_p(r["p_vs_eur"], 1), f_p(r["p_vs_eur_holm"], 1)))
s3.sub("S3b", "Pairwise prevalence contrasts relative to European ancestry",
       ["Genetic ancestry", "OR (95% CI)", "Nominal P", "Holm-adjusted P"], s3b,
       ["ORs are shown to two decimals and P values to one significant figure because, with the other ancestry counts exact, more precise values would pin the European carrier count."],
       sources=["13_ancestry_equity__carrier_prevalence_vs_european_ancestry_pairwise.csv"])

# =============================================================================== S4
cases = load("22_primary_cohort_tables__subtype_case_counts_primary_set.csv")
anyc = load("02_phenotype_sensitivity__carrier_or_by_case_definition.csv")
match = load("35_subtype_case_counts__subtype_case_genotype_positive_and_high_pgs_counts_primary_s.csv")
tte = load("45_hazard_scale_sensitivities__carrier_hazard_ratio_by_code_count_case_definition.csv")
s4a = []
for ph in ["Arrhythmia", "ACHF", "NIHF", "NICM", "DCM", "HCM"]:
    n = int(num(pick(cases, phenotype=ph)["n_cases_all_ancestry"]))
    if ph in ("HCM", "DCM", "NICM"):
        g = int(num(pick(match, phenotype=ph)["n_genotype_positive"]))
    else:
        g = int(num(pick(anyc, outcome=ph, min_codes="1")["n_carrier_cases"]))
    ev = int(num(pick(tte, outcome=ph, min_codes="1")["n_carrier_events"]))
    if ph in ("ACHF", "NIHF") and 0 < g - ev < 20:
        gs = lower_bound(g); pct = lb_pct(gs, n, 1)       # vs incident carrier events in S5/S10
    else:
        gs = f_int(g); pct = f"{g / n * 100:.2f}"
    EXACT[f"S4a.{ph}.genopos"] = g if not str(gs).startswith(">") else None
    s4a.append((ph, f_int(n), gs, pct))
s4 = Sheet("S4", "Supplementary Table S4: Phenotype counts and genotype-positive intersections")
s4.sub("S4a", "Overall phenotype counts in the EHR-linked analytic cohort",
       ["Phenotype", "Participants with phenotype (n)", "Genotype-positive participants (n)", "Genotype-positive among phenotype, %"], s4a,
       ["Counts include diagnoses recorded at any time in the available EHR and are not restricted to incident events. Analytic cohort 264,294 participants.",
        "For DCM and HCM, genotype-positive denotes a P/LP variant in a gene matched to the subtype; for the other phenotypes any P/LP variant.",
        "ACHF and NIHF genotype-positive counts are lower bounds because the exact values differ by fewer than 20 from the incident carrier-event counts in Tables S5 and S10."],
       sources=["22_primary_cohort_tables__subtype_case_counts_primary_set.csv",
                "02_phenotype_sensitivity__carrier_or_by_case_definition.csv",
                "35_subtype_case_counts__subtype_case_genotype_positive_and_high_pgs_counts_primary_s.csv"],
       status="Source (primary set); ACHF/NIHF genotype-positive coarsened")
anc = load("19_ancestry_case_breakdown__ancestry_breakdown_on_the_primary_qc_applied_set.csv")
s4b = []
for ph, code, lab in [("NICM", "eur", "European"), ("NICM", "afr", "African"), ("DCM", "eur", "European")]:
    r = pick(anc, analysis_set="primary", phenotype=ph, ancestry=code)
    n, g = int(num(r["n_cases"])), int(num(r["n_geno_pos"]))
    s4b.append((ph, lab, f_int(n), f_int(g), f"{g / n * 100:.1f}"))
# remainder checks for the omitted ancestry cells
nicm_rem = int(num(pick(match, phenotype="NICM")["n_genotype_positive"])) - sum(int(num(pick(anc, analysis_set="primary", phenotype="NICM", ancestry=a)["n_geno_pos"])) for a in ("eur", "afr"))
dcm_rem = int(num(pick(match, phenotype="DCM")["n_genotype_positive"])) - int(num(pick(anc, analysis_set="primary", phenotype="DCM", ancestry="eur")["n_geno_pos"]))
s4.sub("S4b", "Disclosure-safe ancestry detail for cardiomyopathy subtypes",
       ["Phenotype", "Genetic ancestry", "Phenotype participants (n)", "Genotype-positive participants (n)", "Genotype-positive, %"], s4b,
       ["The ancestry rows are limited to combinations that do not permit recovery of complementary cells below 20 when joined to the overall totals. Admixed American NICM, African and Admixed American DCM, and ancestry-specific HCM rows are omitted for this reason. No finer ancestry or carrier-by-high-PGS partition is released from this table."],
       sources=["19_ancestry_case_breakdown__ancestry_breakdown_on_the_primary_qc_applied_set.csv"],
       status="Source (primary set)")

# =============================================================================== S5
att = load("cascade_compare__attrition_restricted_vs_full_cohort_rdata_pipeline.csv")
full_sets = load("05_full_cohort_prevalence_qc__full_cohort_analysis_sets.csv")
sets = load("04_qc_sensitivity__analysis_sets.csv")
geno = cnt(att[0]["n"]); dated = cnt(pick(att, step="N2 no race/ethnicity restriction: >=1 dated condition/procedure")["n"])
analytic = cnt(pick(att, step="N3 no race/ethnicity restriction: + EHR span >1 y  [primary]")["n"])
ac = int(num(pick(sets, analysis_set="primary")["n_carriers"])); an = int(num(pick(sets, analysis_set="primary")["n"]))
fc = int(num(pick(full_sets, analysis_set="primary")["n_carriers"]))
assert an == analytic
excl_prev = (fc - ac) / (geno - analytic) * 100   # shown to 1 decimal so the genotyped carrier total is not pinned
qc_flag = int(num(pick(full_sets, analysis_set="all_samples")["n"])) - geno
s5 = Sheet("S5", "Supplementary Table S5: Cohort eligibility, quality control, and robustness analyses")
s5.sub("S5a", "Cohort eligibility accounting",
       ["Cohort stage", "Participants (n)", f"Percent of {geno:,} genotyped participants"],
       [(f"Genotyped cohort after exclusion of {qc_flag:,} genomic-QC-flagged samples", f_int(geno), "100.0"),
        ("No dated condition or procedure record", f_int(geno - dated), f"{(geno - dated) / geno * 100:.1f}"),
        ("Coded EHR span of one year or less", f_int(dated - analytic), f"{(dated - analytic) / geno * 100:.1f}"),
        ("EHR-linked analytic cohort with span greater than one year", f_int(analytic), f"{analytic / geno * 100:.1f}")],
       [f"Carrier prevalence was {excl_prev:.1f}% among {geno - analytic:,} excluded participants and {ac / an * 100:.2f}% among {analytic:,} retained participants."],
       sources=["cascade_compare__attrition_restricted_vs_full_cohort_rdata_pipeline.csv",
                "05_full_cohort_prevalence_qc__full_cohort_analysis_sets.csv", "04_qc_sensitivity__analysis_sets.csv"],
       status="Source; participant columns only (carrier columns predate the TTN complex-allele reclassification and are dropped)")

scn = load("73_s5_sensitivities__s5_scn5a_only_carriers_excluded.csv")
lrt = load("44_lrt_additive_vs_interaction__likelihood_ratio_test_additive_vs_interaction_cox_per_outcom.csv")
REL = "74_relatedness_hr__s5b_relatedness_excluded_carrier_hr_hazard_scale.csv"
rel = load(REL)
s5b = []
for oc in ["ACHF", "NIHF", "NICM", "DCM"]:
    pr = pick(scn, outcome=oc, set="primary", model="carrier-only")
    sx = pick(scn, outcome=oc, set="SCN5A-only carriers excluded", model="carrier-only")
    ev_tot = f_int(int(num(pick(tte, outcome=oc, min_codes="1")["n_events"])))
    ev_car = f_int(cnt(pr["carrier_events"])) if oc != "DCM" else NS
    if oc != "DCM":
        EXACT[f"TTE.{oc}.carrier_events"] = cnt(pr["carrier_events"])
    s5b.append((oc, "Primary", ev_tot, ev_car, f_hr(pr["HR"], pr["lo"], pr["hi"])))
    if oc != "DCM":
        rr = pick(rel, analysis_set="related_excluded", outcome=oc)
        rp = pick(rel, analysis_set="primary", outcome=oc)
        assert abs(num(rp["HR"]) - num(pr["HR"])) < 0.01          # same primary model as script 73
        re_ev, re_car = cnt(rr["n_events"]), cnt(rr["n_exposed_events"])
        # nested arm: exact only when >= 20 below the primary counts (else the script already bounded it)
        assert isinstance(re_ev, str) or cnt(rp["n_events"]) - re_ev >= 20
        assert isinstance(re_car, str) or cnt(rp["n_exposed_events"]) - re_car >= 20
        s5b.append((oc, "Relatedness-flag excluded", f_int(re_ev), f_int(re_car), f_hr(rr["HR"], rr["lo"], rr["hi"])))
    else:
        s5b.append((oc, "Relatedness-flag excluded", "Not estimated", "Not estimated", "Not estimated"))
    s5b.append((oc, "SCN5A-only carriers excluded", NS, NS, f_hr(sx["HR"], sx["lo"], sx["hi"])))
s5.sub("S5b", "Relatedness and SCN5A sensitivities",
       ["Outcome", "Analysis set", "Outcome events (n)", "Carrier events (n)", "Carrier HR (95% CI)"], s5b,
       ["Carrier-only cause-specific Cox models (carrier + sex), age time scale, delayed entry at first coded record. DCM = ICD-10-CM I42.0.",
        "Relatedness-flag excluded: the carrier-only model refitted on the analytic cohort after removing AoU relatedness-flagged participants.",
        "Event counts of the SCN5A-only exclusion arm are not shown because their difference from the primary arm would reveal the number of SCN5A-only carriers; DCM carrier events are not shown (Table S4a footnote)."],
       sources=["73_s5_sensitivities__s5_scn5a_only_carriers_excluded.csv", REL,
                "45_hazard_scale_sensitivities__carrier_hazard_ratio_by_code_count_case_definition.csv"],
       status="Source (scripts 73 and 74)")

pen = load("07_penetrance_sensitivity__penetrance_at_age_50_by_scheme.csv")
pen70 = load("07_penetrance_sensitivity__penetrance_at_age_70_by_scheme.csv")
pen2 = load("48_sensitivity_batch__penetrance_with_all_ehr_linked_participants_and_cdr_truncati.csv")
SCHEMES = [("entry_at_first_ehr", "First coded record; primary eligibility; last coded record censoring", False),
           ("all_ehr_linked", "Enrollment; all EHR-linked (EHR-span requirement removed); last visit censoring", True),
           ("as_published", "Enrollment; primary eligibility; last visit censoring", False),
           ("truncate_at_cdr", "Enrollment; primary eligibility; data-release censoring", False),
           ("all_ehr_linked_and_cdr_truncated", "Enrollment; all EHR-linked; data-release censoring", True)]
s5c = []
for oc in ["ACHF", "NIHF", "NICM"]:
    for code, lab, superset in SCHEMES:
        if code == "all_ehr_linked_and_cdr_truncated":
            r50, r70 = pick(pen2, outcome=oc, scheme=code, age="50"), pick(pen2, outcome=oc, scheme=code, age="70")
        else:
            r50, r70 = pick(pen, outcome=oc, scheme=code, age="50"), pick(pen70, outcome=oc, scheme=code, age="70")
        n50, n70 = int(num(r50["n_at_risk"])), int(num(r70["n_at_risk"]))
        # all-EHR-linked arms contain the primary-eligibility arms and differ from them by <20 at risk
        sh = (lambda n: lower_bound(n)) if superset else (lambda n: f_int(n))
        s5c.append((oc, lab, sh(n50), f_hr(r50["cum_inc_pct"], r50["lo"], r50["hi"], 1),
                    sh(n70), f_hr(r70["cum_inc_pct"], r70["lo"], r70["hi"], 1)))
s5.sub("S5c", "Cumulative probability at ages 50 and 70 under entry and censoring specifications",
       ["Outcome", "Entry and censoring specification", "Carriers at risk at 50 (n)", "Cumulative probability at 50, % (95% CI)",
        "Carriers at risk at 70 (n)", "Cumulative probability at 70, % (95% CI)"], s5c,
       ["The primary specification opens risk at the first coded record and includes diagnoses within the observed EHR window. Enrollment-entry specifications open risk at enrollment and include post-enrollment events only.",
        "Carriers at risk in the all-EHR-linked specifications are lower bounds: those sets contain the primary-eligibility sets and differ from them by fewer than 20 carriers."],
       sources=["07_penetrance_sensitivity__penetrance_at_age_50_by_scheme.csv",
                "07_penetrance_sensitivity__penetrance_at_age_70_by_scheme.csv",
                "48_sensitivity_batch__penetrance_with_all_ehr_linked_participants_and_cdr_truncati.csv"],
       status="Source; all-EHR-linked at-risk counts coarsened")

cm = load("48_sensitivity_batch__cardiometabolic_adjustment_on_the_incident_only_subset.csv")
s5d = [(r["outcome"], f_hr(r["carrier_HR_unadj"], r["carrier_lo_unadj"], r["carrier_hi_unadj"]),
        f_hr(r["carrier_HR_adj"], r["carrier_lo_adj"], r["carrier_hi_adj"]),
        f_hr(r["pgs_HR_unadj"], r["pgs_lo_unadj"], r["pgs_hi_unadj"], 3),
        f_hr(r["pgs_HR_adj"], r["pgs_lo_adj"], r["pgs_hi_adj"], 3)) for r in cm]
s5.sub("S5d", "Incident-only cardiometabolic adjustment",
       ["Outcome", "Carrier HR before adjustment (95% CI)", "Carrier HR after adjustment (95% CI)", "PGS-HF HR per SD before adjustment (95% CI)", "PGS-HF HR per SD after adjustment (95% CI)"], s5d,
       ["Models use age as the time scale, enter at enrollment, and include post-enrollment events. Adjustment adds prevalent hypertension, diabetes, hyperlipidemia, coronary artery disease, and valvular disease, with coronary artery disease omitted for NIHF."],
       sources=["48_sensitivity_batch__cardiometabolic_adjustment_on_the_incident_only_subset.csv"])

dd = load("48_sensitivity_batch__dcm_definition_sensitivity_carrier_and_pgs_dcm_per_sd_hr.csv")
dent = load("73_s5_sensitivities__s5_dcm_entry_at_the_icd_10_transition.csv")
a1, a2, a3 = (pick(dd, arm=k) for k in ("1_broad_full_cohort", "2_broad_icd10_window", "3_i420_only_icd10_window"))
e4 = pick(dent, set="entry at max(first record, 2015-10-01)", model="joint")
s5e = [("Broader definition (ICD-9-CM 425.4 or ICD-10-CM I42.0), full cohort", NS, NS,
        f_hr(a1["carrier_HR"], a1["carrier_lo"], a1["carrier_hi"]), f_hr(a1["pgs_dcm_HR_per_SD"], a1["pgs_lo"], a1["pgs_hi"], 3)),
       ("Broader definition, ICD-10-CM window", f_int(int(num(a2["n_events"]))), f_int(int(num(a2["n_carrier_events"]))),
        f_hr(a2["carrier_HR"], a2["carrier_lo"], a2["carrier_hi"]), f_hr(a2["pgs_dcm_HR_per_SD"], a2["pgs_lo"], a2["pgs_hi"], 3)),
       ("ICD-10-CM I42.0 only (primary definition), ICD-10-CM window", NS, NS,
        f_hr(a3["carrier_HR"], a3["carrier_lo"], a3["carrier_hi"]), f_hr(a3["pgs_dcm_HR_per_SD"], a3["pgs_lo"], a3["pgs_hi"], 3)),
       ("ICD-10-CM I42.0 only, entry at the later of first coded record and 1 October 2015", NS, NS,
        f_hr(e4["HR"], e4["lo"], e4["hi"]), "Not reported")]
s5.sub("S5e", "DCM definition sensitivity in matched observation windows",
       ["Analysis arm", "DCM events (n)", "Carrier events (n)", "Carrier HR (95% CI)", "PGS-DCM HR per SD (95% CI)"], s5e,
       ["Counts are shown for one arm only: the other arms differ from it, or from the primary DCM counts, by fewer than 20 events. Carrier HRs are from joint carrier plus PGS-DCM models.",
        "The final row (script 73) opens DCM risk at the ICD-10-CM transition (1 October 2015) so that every analysed DCM diagnosis falls in the I42.0 coding era."],
       sources=["48_sensitivity_batch__dcm_definition_sensitivity_carrier_and_pgs_dcm_per_sd_hr.csv",
                "73_s5_sensitivities__s5_dcm_entry_at_the_icd_10_transition.csv"],
       status="Source; counts released for the broader-definition ICD-10 window arm only")

pc = load("45_hazard_scale_sensitivities__pc_adjustment_sensitivity_carrier_and_pgs_hazard_ratios.csv")
s5f = [("Carrier only, overall", r["outcome"], f"{num(r['carrier_HR_no_PCs']):.3f}", f"{num(r['carrier_HR_with_PCs']):.3f}",
        f"{num(r['carrier_HR_pct_change']):.2f}", "Yes" if r["within_unadjusted_CI"] == "TRUE" else "No")
       for oc in ("ACHF", "NIHF", "NICM") for r in [pick(pc, stratum="Overall", model_family="carrier_only", outcome=oc)]]
big = max(pc, key=lambda r: abs(num(r["carrier_HR_pct_change"])))
fam = {"carrier_only": "Carrier only", "joint": "Joint carrier and PGS"}[big["model_family"]]
s5f.append((f"{fam}, {big['stratum']}", big["outcome"], f"{num(big['carrier_HR_no_PCs']):.3f}", f"{num(big['carrier_HR_with_PCs']):.3f}",
            f"{num(big['carrier_HR_pct_change']):.2f}", "Yes" if big["within_unadjusted_CI"] == "TRUE" else "No"))
n_in = sum(r["within_unadjusted_CI"] == "TRUE" for r in pc)
npcs = list(pc[0].values())[-1]
s5.sub("S5f", "Genetic principal-component adjustment",
       ["Model and stratum", "Outcome", "Carrier HR without PCs", f"Carrier HR with {npcs} PCs", "Percent change", "Within unadjusted 95% CI"], s5f,
       [f"The final row is the largest observed carrier-HR change; {n_in} of {len(pc)} adjusted estimates remained within their corresponding unadjusted CIs. Hazard ratios from cause-specific Cox models."],
       sources=["45_hazard_scale_sensitivities__pc_adjustment_sensitivity_carrier_and_pgs_hazard_ratios.csv"])

crk = load("08_time_to_event__competing_risk_of_death_km_vs_aalen_johansen_carriers.csv")
s5.sub("S5g", "Competing risk of death among carriers",
       ["Outcome", "Age, y", "Kaplan-Meier estimate, %", "Aalen-Johansen estimate, %", "Absolute difference, percentage points"],
       [(r["outcome"], r["age"], f"{num(r['km_pct']):.1f}", f"{num(r['cif_pct']):.1f}", f"{num(r['absolute_difference']):.1f}") for r in crk],
       ["Kaplan-Meier treats death as censoring, whereas Aalen-Johansen treats death before diagnosis as a competing event. Both estimators use the same delayed-entry risk sets, drawn from the analytic set used for the sex-adjusted hazard ratios in Fig. 2 (participants with recorded sex at birth and nonzero follow-up), so the Kaplan-Meier values can differ from those in Fig. 3 and the main text by up to 0.4 percentage points."],
       sources=["08_time_to_event__competing_risk_of_death_km_vs_aalen_johansen_carriers.csv"])

ret = load("45_hazard_scale_sensitivities__incident_event_count_by_code_count_threshold.csv")
s5h = []
for oc in ["ACHF", "NIHF", "NICM", "HCM", "DCM", "Arrhythmia"]:
    h = [pick(tte, outcome=oc, min_codes=k) for k in ("1", "2", "3")]
    rr = pick(ret, outcome=oc)
    s5h.append((oc, *[f_hr(x["HR"], x["lo"], x["hi"]) for x in h], f"{num(rr['pct_retained_at_2']):.1f}", f"{num(rr['pct_retained_at_3']):.1f}"))
s5.sub("S5h", "Diagnostic-code-count sensitivity",
       ["Outcome", "Carrier HR, at least 1 code (95% CI)", "At least 2 codes (95% CI)", "At least 3 codes (95% CI)", "Event retention at 2 codes, %", "Event retention at 3 codes, %"], s5h,
       ["Qualifying events occur at first-code age. Former cases below a stricter threshold are reclassified as noncases and censored at first-code age. Threshold-specific event counts are omitted to avoid releasing recoverable carrier-event cells."],
       sources=["45_hazard_scale_sensitivities__carrier_hazard_ratio_by_code_count_case_definition.csv",
                "45_hazard_scale_sensitivities__incident_event_count_by_code_count_threshold.csv"])

ror = load("60_interaction_ancestry_censoring__return_of_results_calendar_sensitivity.csv")
s5i = []
for oc in ["ACHF", "NIHF", "NICM", "HCM", "DCM"]:
    pr = pick(ror, outcome=oc, set="primary", model="carrier-only")
    cz = pick(ror, outcome=oc, set="censored 2022-12-01 (before AoU result return)", model="carrier-only")
    s5i.append((oc, f_int(cnt(pr["carrier_cases_first_coded_after_2022_12_13"])), f_hr3(pr["HR"], pr["lo"], pr["hi"]), f_hr3(cz["HR"], cz["lo"], cz["hi"])))
s5.sub("S5i", "Return-of-results calendar sensitivity",
       ["Outcome", "Carrier cases first coded after 13 December 2022 (n)", "Carrier HR, primary follow-up (95% CI)", "Carrier HR, follow-up censored 1 December 2022 (95% CI)"], s5i,
       ["All of Us began returning genetic results in December 2022. Censoring follow-up before that date removes any diagnoses that result return could have prompted. Carrier-only cause-specific Cox models; event counts of the censored arm are not shown."],
       sources=["60_interaction_ancestry_censoring__return_of_results_calendar_sensitivity.csv"])

adj = load("71_adjacent_inframe_sensitivity__carrier_hrs_with_adjacent_in_frame_candidate_pairs_recoded_a.csv")
s5j = []
for oc in ["ACHF", "NIHF", "NICM", "HCM", "DCM"]:
    pr = pick(adj, outcome=oc, set="primary", model="carrier-only")
    rc = pick(adj, outcome=oc, set="adjacent in-frame pairs recoded", model="carrier-only")
    s5j.append((oc, f_hr3(pr["HR"], pr["lo"], pr["hi"]), f_hr3(rc["HR"], rc["lo"], rc["hi"])))
s5.sub("S5j", "Adjacent in-frame variant pairs",
       ["Outcome", "Carrier HR, primary (95% CI)", "Carrier HR, adjacent in-frame candidate pairs recoded as non-carriers (95% CI)"], s5j,
       ["Carriers of two adjacent P/LP variants whose combined length change preserves the reading frame were recoded as non-carriers. Carrier-only cause-specific Cox models; the number of recoded carriers is not shown."],
       sources=["71_adjacent_inframe_sensitivity__carrier_hrs_with_adjacent_in_frame_candidate_pairs_recoded_a.csv"])

SCN = "65_scn5a_truncating_count__scn5a_carriers_with_a_truncating_p_lp_allele.csv"
sc5 = load(SCN)
g5, a5 = sc5[0], sc5[1]
s5k = [("Full genotyped cohort", f_int(cnt(g5["scn5a_carriers"])), f_int(cnt(g5["scn5a_truncating_carriers"])), f_int(cnt(g5["scn5a_nontruncating_only"]))),
       # analytic row: the total and the non-truncating-only count lie within 20 of the SCN5A-only carrier count (not released)
       ("EHR-linked analytic cohort", lower_bound(cnt(a5["scn5a_carriers"])), f_int(cnt(a5["scn5a_truncating_carriers"])), lower_bound(cnt(a5["scn5a_nontruncating_only"])))]
s5.sub("S5k", "SCN5A carriers with a truncating P/LP allele",
       ["Cohort", "SCN5A P/LP carriers (n)", "Carriers of a truncating SCN5A P/LP allele (n)", "Carriers of non-truncating SCN5A P/LP alleles only (n)"], s5k,
       ["Analytic-cohort totals are lower bounds so that the number of carriers whose only P/LP variant is in SCN5A cannot be derived."],
       sources=[SCN], status="Source; analytic-cohort total and non-truncating-only counts coarsened")

# =============================================================================== S6
ah = load("08_time_to_event__ancestry_stratified_hazard_ratios.csv")
ANC3 = [("eur", "European"), ("afr", "African"), ("amr", "Admixed American")]
s6a = [(oc, lab, f_int(int(num(r["n_events"]))), f_hr(r["HR"], r["lo"], r["hi"]))
       for oc in ["ACHF", "NIHF", "NICM"] for code, lab in ANC3 for r in [pick(ah, outcome=oc, model=code, term="Z_PGS")]]
s6 = Sheet("S6", "Supplementary Table S6: Ancestry-stratified PGS effects and performance")
s6.sub("S6a", "Delayed-entry Cox effects of PGS-HF",
       ["Outcome", "Genetic ancestry", "Outcome events (n)", "HR per SD (95% CI)"], s6a,
       sources=["08_time_to_event__ancestry_stratified_hazard_ratios.csv"])
perf = load("12_ancestry_prs_performance__ancestry_stratified_pgs_effect_and_discrimination.csv")
s6b = [(oc, lab, f_int(int(num(r["n_cases"]))), f_hr(r["C_pgs_only"], r["C_pgs_lo"], r["C_pgs_hi"], 3),
        f"{num(r['C_age_sex']):.3f}", f"{num(r['C_age_sex_pgs']):.3f}")
       for oc in ["ACHF", "NIHF", "NICM"] for code, lab in ANC3 for r in [pick(perf, score="PGS_HF", outcome=oc, ancestry=code)]]
s6.sub("S6b", "Cross-sectional discrimination for PGS-HF",
       ["Outcome", "Genetic ancestry", "Cases (n)", "Score alone C-statistic (95% CI)", "Age and sex", "Age, sex, and score"], s6b,
       ["Cox effects and cross-sectional discrimination are distinct estimands. DCM effects are not mixed into this performance table."],
       sources=["12_ancestry_prs_performance__ancestry_stratified_pgs_effect_and_discrimination.csv"])

# =============================================================================== S7
onset = load("15_age_at_onset_ancestry__age_at_onset_on_the_age_time_scale_vs_naive_median_by_ancest.csv")
s7a = [(oc, lab, f_int(int(num(r["n_events"]))), f_hr(r["age_at_10pct_incidence"], r["q10_lo"], r["q10_hi"], 1))
       for oc in ["ACHF", "NIHF", "NICM"] for code, lab in ANC3 for r in [pick(onset, outcome=oc, ancestry=code)]]
s7 = Sheet("S7", "Supplementary Table S7: Ancestry-stratified diagnosis burden and onset")
s7.sub("S7a", "Age at 10% cumulative probability of diagnosis",
       ["Outcome", "Genetic ancestry", "Outcome events (n)", "Age at 10% cumulative probability, y (95% CI)"], s7a,
       sources=["15_age_at_onset_ancestry__age_at_onset_on_the_age_time_scale_vs_naive_median_by_ancest.csv"])
whole = load("15_age_at_onset_ancestry__diagnosis_rate_at_a_given_age_vs_european_ancestry.csv")
carr = load("15_age_at_onset_ancestry__diagnosis_rate_at_a_given_age_carriers_only.csv")
s7b = [("Whole cohort", oc, f_hr(r["HR_vs_eur"], r["lo"], r["hi"]), f_p(r["p"])) for oc in ["ACHF", "NIHF", "NICM"] for r in [pick(whole, outcome=oc, ancestry="afr")]]
s7b += [("Carriers", oc, f_hr(r["HR_vs_eur"], r["lo"], r["hi"]), f_p(r["p"])) for oc in ["ACHF", "NIHF", "NICM"] for r in [pick(carr, outcome=oc, ancestry="afr")]]
s7.sub("S7b", "African-versus-European delayed-entry contrasts", ["Population", "Outcome", "HR (95% CI)", "P"], s7b,
       ["Contrasts use age-scale delayed-entry cause-specific Cox models. They quantify diagnosis burden rather than biological onset."],
       sources=["15_age_at_onset_ancestry__diagnosis_rate_at_a_given_age_vs_european_ancestry.csv",
                "15_age_at_onset_ancestry__diagnosis_rate_at_a_given_age_carriers_only.csv"])

# =============================================================================== S8
conc = load("09_gene_class__ttn_variant_level_concentration.csv")
reg = load("10_curation_transparency__ttn_p_lp_variants_by_exon_region_and_type.csv")
cv = {r["measure"]: r["value"] for r in conc}
ab, nab = reg[0], reg[1]
s8a = [("Curated high-PSI truncating variants", f_int(n_ttn)),
       ("Variants represented in the genotyped matrix and observed in the genotyped cohort", f_int(int(num(chain[2]["n_variants"])))),
       ("Variants observed in the EHR-linked cohort", f_int(int(num(chain[3]["n_variants"])))),
       ("Variants observed once in the EHR-linked cohort", f_int(int(num(cv["variants seen once"])))),
       ("Variants observed 2-4 times", f_int(int(num(cv["variants seen 2-4 times"])))),
       ("Variants observed at least 5 times", f_int(int(num(cv["variants seen 5+ times"])))),
       ("Carrier alleles represented by the ten most common variants", f"{num(cv['share of carrier-alleles in top 10 variants']):.1f}%"),
       ("A-band variants", f"{int(num(ab['n_variants']))} ({num(ab['pct_of_ttn_plp']):.1f}%)"),
       ("Non-A-band high-PSI variants", f"{int(num(nab['n_variants']))} ({num(nab['pct_of_ttn_plp']):.1f}%)")]
s8 = Sheet("S8", "Supplementary Table S8: Gene-class, TTN, and class-by-PGS analyses")
s8.sub("S8a", "TTN concentration and exon-region distribution", ["Quantity", "Result"], s8a,
       ["Variant counts exclude the TTN variants forming one phased complex allele."],
       sources=["72_text_numbers__e_ttn_variant_chain.csv", "09_gene_class__ttn_variant_level_concentration.csv",
                "10_curation_transparency__ttn_p_lp_variants_by_exon_region_and_type.csv"])
tr = load("45_hazard_scale_sensitivities__ttntv_by_exon_region_a_band_vs_non_a_band_hazard_scale.csv")
gc = load("45_hazard_scale_sensitivities__carrier_hr_by_gene_class_with_class_x_pgs_interaction.csv")
ttn_class = int(num(pick(gc, outcome="ACHF", **{"class": "TTN"})["n_class_carriers"]))
s8b = []
for oc in ["ACHF", "NIHF", "NICM"]:
    for code, lab in [("ttntv_aband", "A-band"), ("ttntv_non_aband", "Non-A-band")]:
        r = pick(tr, outcome=oc, model=code)
        nc = int(num(r["n_region_carriers"]))
        shown = lower_bound(nc) if code == "ttntv_non_aband" else f_int(nc)   # A-band + non-A-band vs TTN class carriers
        s8b.append((lab, oc, shown, f_int(int(num(r["n_region_events"]))), f_hr(r["HR"], r["lo"], r["hi"])))
s8.sub("S8b", "TTN region-specific carrier associations",
       ["Region", "Outcome", "Region carriers (n)", "Region events (n)", "Carrier HR (95% CI)"], s8b,
       ["Non-A-band carriers are shown as a lower bound: together with the A-band and TTN-class carrier counts the exact value would reveal the number of carriers with variants in both regions (fewer than 20)."],
       sources=["45_hazard_scale_sensitivities__ttntv_by_exon_region_a_band_vs_non_a_band_hazard_scale.csv"],
       status="Source; non-A-band carriers coarsened")
CLS = [("TTN", "TTN"), ("Sarcomeric", "Sarcomeric"), ("Desmosomal", "Desmosomal"), ("Other_DCM", "Other DCM or arrhythmia genes")]
s8c = [(lab, oc, f_int(int(num(r["n_class_events"]))), f_hr(r["HR"], r["lo"], r["hi"]), f_p(r["p_lrt_spline_interaction"]), f_p(r["p_interaction_continuous"]))
       for oc in ["ACHF", "NIHF", "NICM"] for code, lab in CLS for r in [pick(gc, outcome=oc, **{"class": code})]]
mt = load("48_sensitivity_batch__multiple_testing_family_size_and_corrected_thresholds.csv")[0]
dep = pick(load("46_class_departure_and_subtype_ci__sarcomeric_gene_class_x_pgs_hf_departure_nicm.csv"), ancestry="Overall")
s8.sub("S8c", "Gene-class carrier and interaction estimates",
       ["Gene class", "Outcome", "Class events (n)", "Carrier HR (95% CI)", "2-df spline LRT P", "1-df continuous interaction P"], s8c,
       [f"The prespecified Bonferroni threshold across {mt['reported_family_size']} class-by-score assessments was P < {num(mt['bonferroni_at_reported']):.5f}. Only the sarcomeric NICM interaction met this threshold on both scales; its 95th-versus-50th-percentile departure ratio was {num(dep['departure_ratio']):.3f} (95% CI, {num(dep['departure_lo']):.3f}-{num(dep['departure_hi']):.3f})."],
       sources=["45_hazard_scale_sensitivities__carrier_hr_by_gene_class_with_class_x_pgs_interaction.csv",
                "48_sensitivity_batch__multiple_testing_family_size_and_corrected_thresholds.csv",
                "46_class_departure_and_subtype_ci__sarcomeric_gene_class_x_pgs_hf_departure_nicm.csv"])
ar = load("49_entry_time_and_arrhythmia_class__arrhythmia_gene_class_carrier_hr_per_sd_pgs_class_x_pgs_inte.csv")
s8d = []
for code, lab in [("TTN", "TTN"), ("Sarcomeric", "Sarcomeric"), ("Desmosomal", "Desmosomal"), ("Other", "Other DCM or arrhythmia genes")]:
    r = pick(ar, gene_class=code)
    ncar = int(num(r["n_class_carriers"]))
    shown = lower_bound(ncar) if code == "Other" else f_int(ncar)   # class sums vs 2,502 reveal multi-class carriers (<20)
    s8d.append((lab, shown, f_int(int(num(r["n_class_cases"]))), f_hr(r["carrier_HR"], r["carrier_lo"], r["carrier_hi"]),
                f_p(r["class_x_pgs_p"]), f_p(r["class_x_pgs_p_adj"])))
s8.sub("S8d", "Arrhythmia gene-class analysis",
       ["Gene class", "Class carriers (n)", "Arrhythmia events (n)", "Carrier HR (95% CI)", "Class-by-PGS P", "Holm-adjusted P"], s8d,
       ["Holm correction applies to the four arrhythmia interaction assessments and is distinct from the 12-assessment Bonferroni family in S8c.",
        "The 'Other' class carrier count is a lower bound: the four exact class counts summed against the 2,502 analytic carriers would reveal the number carrying variants in two classes (fewer than 20)."],
       sources=["49_entry_time_and_arrhythmia_class__arrhythmia_gene_class_carrier_hr_per_sd_pgs_class_x_pgs_inte.csv"],
       status="Source; 'Other' class carriers coarsened")

# =============================================================================== S9
co = load("11_mono_poly_overlap__co_occurrence_of_carrier_status_and_high_pgs.csv")
orth = load("72_text_numbers__b_c_pgs_orthogonality_tests_analytic_cohort.csv")
c11 = pick(co, carrier="1", high_PGS="1"); c10 = pick(co, carrier="1", high_PGS="0")
ncar = int(num(c11["n_observed"])) + int(num(c10["n_observed"]))
assert ncar == ac
chi = orth[1]; tt = orth[0]
s9a = [("Carriers in the EHR-linked analytic cohort", f_int(ncar)),
       ("Carriers at or above the 95th PGS-HF percentile", f_int(int(num(c11["n_observed"])))),
       ("Observed proportion", f"{num(c11['n_observed']) / ncar * 100:.1f}%"),
       ("Expected proportion", f"{num(c11['expected_independent']) / ncar * 100:.1f}%"),
       ("Chi-square statistic", "<0.01" if num(chi["estimate"]) < 0.005 else f"{num(chi['estimate']):.2f}"),
       ("P", f_p(chi["p"])),
       ("Mean PGS-HF difference, carriers minus non-carriers", f"{num(tt['estimate']):.3f} SD"),
       ("P for mean difference", f_p(tt["p"]))]
s9 = Sheet("S9", "Supplementary Table S9: Monogenic-polygenic overlap and subtype joint effects")
s9.sub("S9a", "Overall overlap among carriers", ["Quantity", "Result"], s9a,
       sources=["11_mono_poly_overlap__co_occurrence_of_carrier_status_and_high_pgs.csv",
                "72_text_numbers__b_c_pgs_orthogonality_tests_analytic_cohort.csv"])
addv = load("50_additive_subtype_joint_hr__additive_model_subtype_joint_hrs_with_95_cis_dcm_hcm_matched.csv")
sub42 = load("42_subtype_interaction_direction__subtype_carrier_x_matched_pgs_interaction_direction_hazard_s.csv")
s9b = []
pint = {}
for oc in ["DCM", "HCM"]:
    r = pick(addv, outcome=oc, ancestry="Overall")
    pint[oc] = pick(sub42, outcome=oc, ancestry="Overall", **{"class": oc})["p_interaction"]
    s9b.append((oc, f_hr(r["HR_carrier_only_additive"], r["HR_carrier_only_additive_lo"], r["HR_carrier_only_additive_hi"]),
                f_hr(r["HR_pgs_only_additive"], r["HR_pgs_only_additive_lo"], r["HR_pgs_only_additive_hi"]),
                f_hr(r["HR_both_additive"], r["HR_both_additive_lo"], r["HR_both_additive_hi"])))
s9.sub("S9b", "Additive no-interaction subtype contrasts",
       ["Subtype", "Carrier at 50th percentile HR (95% CI)", "Non-carrier at 95th percentile HR (95% CI)", "Carrier at 95th percentile HR (95% CI)"], s9b,
       [f"These displayed percentile contrasts come from no-interaction models and use a non-carrier at the 50th percentile of the matched score as reference. Exploratory interaction assessments were not supported for DCM (P = {f_p(pint['DCM'])}) or HCM (P = {f_p(pint['HCM'])}).",
        "DCM = ICD-10-CM I42.0."],
       sources=["50_additive_subtype_joint_hr__additive_model_subtype_joint_hrs_with_95_cis_dcm_hcm_matched.csv",
                "42_subtype_interaction_direction__subtype_carrier_x_matched_pgs_interaction_direction_hazard_s.csv"])

# ============================================================================== S10
cs = load("08_time_to_event__cause_specific_cox_hazard_ratios.csv")
s10a = []
for oc in ["ACHF", "NIHF", "NICM"]:
    for term, lab in [("carrier", "Carrier"), ("Z_PGS", "PGS-HF per SD")]:
        r = pick(cs, outcome=oc, model="cause-specific Cox", term=term)
        s10a.append((oc, lab, f_hr(r["HR"], r["lo"], r["hi"]), f_p(r["p"])))
s10 = Sheet("S10", "Supplementary Table S10: Primary joint Cox and interaction estimates")
s10.sub("S10a", "Joint continuous-score Cox models", ["Outcome", "Term", "HR (95% CI)", "P"], s10a,
        ["Models use age as the time scale with delayed entry at first coded record, adjust for sex, and censor death at occurrence."],
        sources=["08_time_to_event__cause_specific_cox_hazard_ratios.csv"])
st = load("43_pgs_effect_within_carrier_strata__per_sd_pgs_hazard_ratio_within_carrier_strata_plus_continuou.csv")
s10b = []
for oc in ["ACHF", "NIHF", "NICM"]:
    for cv_, lab in [("1", "Carriers"), ("0", "Non-carriers")]:
        r = pick(st, outcome=oc, carrier=cv_)
        s10b.append((oc, lab, f_int(int(num(r["n_events"]))), f_hr(r["HR_per_SD_PGS"], r["lo"], r["hi"], 3), f_p(r["p"]), f_p(r["p_interaction_lrt"])))
s10.sub("S10b", "PGS-HF effects within carrier strata and 1-df interaction assessments",
        ["Outcome", "Stratum", "Outcome events (n)", "HR per SD (95% CI)", "P", "1-df interaction LRT P"], s10b,
        sources=["43_pgs_effect_within_carrier_strata__per_sd_pgs_hazard_ratio_within_carrier_strata_plus_continuou.csv"])
def interp(p):
    return "Exploratory interaction supported" if num(p) < 0.05 else "No interaction supported"
s10c = [(r["outcome"], "Continuous PGS-HF", "1", f_p(r["p_interaction_continuous"]), interp(r["p_interaction_continuous"])) for r in lrt]
nl = pick(lrt, outcome="NICM")
s10c.append(("NICM", "Three-knot PGS-HF percentile spline", nl["df"], f_p(nl["p_lrt"]), interp(nl["p_lrt"])))
for oc in ["DCM", "HCM"]:
    s10c.append((oc, "Matched-score interaction", "Not combined with spline result", f_p(pint[oc]), interp(pint[oc])))
s10.sub("S10c", "Distinct interaction assessments",
        ["Outcome or subtype", "Interaction scale", "Degrees of freedom", "LRT P", "Interpretation"], s10c,
        ["The 1-df continuous and 2-df spline likelihood-ratio assessments are distinct. The Figure 4 percentile contrasts are from additive no-interaction models and are not replaced by interaction-model joint estimates."],
        sources=["44_lrt_additive_vs_interaction__likelihood_ratio_test_additive_vs_interaction_cox_per_outcom.csv",
                 "42_subtype_interaction_direction__subtype_carrier_x_matched_pgs_interaction_direction_hazard_s.csv"])

# ======================================================================= Contents
contents.append(["Supplementary Table", "Title", "Worksheet", "Purpose"])
for c in contents[1]:
    c.font = HEAD_FONT; c.fill = HEAD_FILL
for row in [
    ("S1", "Variant classification and curation", "Documents variant classification and expert curation."),
    ("S2", "Complete phenotype codebook and arrhythmia partition", "Documents phenotype definitions for reproducibility."),
    ("S3", "Carrier prevalence and ancestry contrasts", "Reports ancestry-specific carrier prevalence."),
    ("S4", "Phenotype counts and genotype-positive intersections", "Reports phenotype and genotype-positive counts."),
    ("S5", "Cohort eligibility, quality control, and robustness analyses", "Reports cohort selection and robustness analyses."),
    ("S6", "Ancestry-stratified PGS effects and performance", "Reports ancestry-stratified PGS effects and performance."),
    ("S7", "Ancestry-stratified diagnosis burden and onset", "Reports ancestry differences in diagnosis burden and onset."),
    ("S8", "Gene-class, TTN, and class-by-PGS analyses", "Reports gene-class and TTN analyses."),
    ("S9", "Monogenic-polygenic overlap and subtype joint effects", "Reports monogenic-polygenic overlap and joint effects."),
    ("S10", "Primary joint Cox and interaction estimates", "Reports the primary joint Cox models.")]:
    contents.append([row[0], row[1], row[0], row[2]])
contents.append(["Source map", "Source CSV and run date for every sub-table", "Source map", "Provenance"])
for col, w in zip("ABCD", (20, 60, 14, 80)):
    contents.column_dimensions[col].width = w

sm = wb.create_sheet("Source map")
sm.append(["Sub-table", "Title", "Source CSV (outputs/)", "Run date", "Status / notes"])
for c in sm[1]:
    c.font = HEAD_FONT; c.fill = HEAD_FILL
for r in SRC:
    sm.append(list(r))
sm.append([])
sm.append([f"Built {datetime.date.today()} by tools/build_supp_s1_s10.py from gated aggregate outputs. All count cells >= 20 or suppressed; complementary suppression applied (see sub-table notes)."])
for col, w in zip("ABCDE", (12, 55, 90, 24, 90)):
    sm.column_dimensions[col].width = w

# ========================================================================== audit
flags = []
COUNT_HDR = re.compile(r"\(n\)|events|carriers|participants|cases|variants \(n\)", re.I)
for sh, sid, h, v in CELLS:
    if h != "note" and COUNT_HDR.search(str(h)) and isinstance(v, str):
        s = v.replace(",", "").strip()
        if s.isdigit() and 1 <= int(s) <= 19 and sid not in ("S1c",):
            flags.append(f"small count cell {sid} [{h}]")
TRAPS = {"genotyped carrier total": [fc],
         "attrition-file carriers": [cnt(r["carriers"]) for r in att if str(r["carriers"]).replace(",", "").strip().isdigit()],
         # hidden arm: only its values that differ from the shown window arm can reveal anything
         "hidden full-cohort DCM arm": [int(num(a1[k])) for k in ("n_events", "n_carrier_events") if num(a1[k]) != num(a2[k])],
         "exact European genotyped carriers": [int(num(pick(prev, analysis_set="primary", genetic_ancestry="eur")["n_carriers"]))],
         "SCN5A-only carriers": [ac - int(num(pick(load("q_scn5a", "outputs/_do_not_egress/10_curation_transparency__carrier_prevalence_with_and_without_scn5a_only.csv"), definition="carrier excluding SCN5A-only")["n_carriers"]))]}
for sh, sid, h, v in CELLS:
    toks = set(int(t.replace(",", "")) for t in re.findall(r"(?<![\d.])\d{1,3}(?:,\d{3})+(?![\d.])|(?<![\d.,])\d+(?![\d.,])", str(v)))
    for lab, vals in TRAPS.items():
        for x in vals:
            if x in toks and not (sid in ("S1a", "S1b", "S2a")):
                flags.append(f"trap '{lab}' in {sid} [{h}]")
# subtraction relations (exact displayed values only)
for oc in ["ACHF", "NIHF", "NICM"]:
    g, e = EXACT.get(f"S4a.{oc}.genopos"), EXACT.get(f"TTE.{oc}.carrier_events")
    if g is not None and e is not None and 0 < abs(g - e) < 20:
        flags.append(f"S4a vs S5b/S10b carrier events differ by <20 ({oc})")
if not (nicm_rem >= 20 and dcm_rem >= 20):
    flags.append("S4b omitted-ancestry remainder <20")
# arms of the same outcome (S5c: col 0 = outcome; S8b: col 1 = outcome; S8d: one group)
for sid, rows_, col, grp in [("S5c", s5c, 2, 0), ("S8b", s8b, 2, 1), ("S8d", s8d, 1, None)]:
    groups = {}
    for r in rows_:
        if str(r[col]).replace(",", "").isdigit():
            groups.setdefault(r[grp] if grp is not None else "all", []).append(int(r[col].replace(",", "")))
    for g_, ex in groups.items():
        for i in range(len(ex)):
            for j in range(i + 1, len(ex)):
                if 0 < abs(ex[i] - ex[j]) < 20:
                    flags.append(f"{sid}/{g_}: two exact counts differ by <20")
if sum(1 for r in s5e if r[1] != NS) > 1:
    flags.append("S5e: counts released for more than one DCM arm")
for r in s3a:
    pv_ = r[3].split(" ")[0]
    if pv_[0].isdigit() and len(pv_.split(".")[1]) > 2:
        flags.append("S3a prevalence with more than 2 decimals")

wb.save(DST)
report("wrote", DST, "| sheets:", wb.sheetnames)
report("sub-tables mapped:", sum(1 for r in SRC if r[2] not in ("NO SOURCE CSV", "REMOVED")),
       "| no source CSV:", [r[0] for r in SRC if r[2] == "NO SOURCE CSV" or "NO SOURCE CSV" in r[4]],
       "| removed:", [r[0] for r in SRC if r[2] == "REMOVED"])
report("source runs older than the analysis set (2026-10-11):", sorted({k for k, v in RUN.items() if v[:10] < "2026-10-11" and k != "S2_DESC"}))
report("remainders ok (NICM, DCM):", nicm_rem >= 20, dcm_rem >= 20)
report("AUDIT flags:", len(flags), flags if flags else "none")

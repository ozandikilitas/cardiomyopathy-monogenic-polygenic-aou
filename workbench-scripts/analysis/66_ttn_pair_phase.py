"""66_ttn_pair_phase.py

Purpose: Physical phasing of the adjacent TTN indel pair in the exome VCF. Are the adjacent TTN indels 2-178532669-C-CCCCAA and 2-178532670-GGT-G in cis in the
people who carry both? The v8 exome VCF (shard 0000002716) carries DRAGEN physical-phasing
fields (PGT, PID, PS). Among carriers of both alleles we count: same phase set (PS/PID),
cis (identical PGT haplotype strings), trans, or unphased. Aggregate counts only, each
>= 20 or shown as <20.
Reported in: text
Run from workbench-scripts/ in the All of Us Researcher Workbench: python3 analysis/66_ttn_pair_phase.py
"""
import os
import subprocess
from collections import Counter

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "tools"))
from aou_report import report

VCF = os.environ.get("AOU_EXOME_VCF", "exome_ttn_shard.vcf.bgz")
WANT = {("178532669", "C", "CCCCAA"): "A", ("178532670", "GGT", "G"): "B"}
MIN = 20


def sup(n):
    return n if (n == 0 or n >= MIN) else "<20"


fmt = "%POS\t%REF\t%ALT[\t%SAMPLE=%GT:%PGT:%PID:%PS]\n"
p = subprocess.run(["bcftools", "query", "-r", "chr2:178532660-178532680", "-f", fmt, VCF],
                   capture_output=True, text=True, check=True)
calls = {}
seen = []
for line in p.stdout.splitlines():
    f = line.split("\t")
    pos, ref, alts = f[0], f[1], f[2].split(",")
    for ai, alt in enumerate(alts, start=1):
        tag = WANT.get((pos, ref, alt))
        if not tag:
            continue
        seen.append(tag)
        d = {}
        for cell in f[3:]:
            s, v = cell.split("=", 1)
            gt, pgt, pid, ps = (v.split(":") + ["."] * 4)[:4]
            alleles = gt.replace("|", "/").split("/")
            if str(ai) in alleles:
                d[s] = (gt, pgt, pid, ps)
        calls[tag] = d
report("records found:", sorted(seen))
if set(calls) != {"A", "B"}:
    raise SystemExit("did not find both records in the shard - stop")

both = set(calls["A"]) & set(calls["B"])
c = Counter()
for s in both:
    ga, pa, ia, sa = calls["A"][s]
    gb, pb, ib, sb = calls["B"][s]
    if "|" in pa and "|" in pb and ia not in (".", "") and ia == ib:
        c["same PID, cis (identical PGT)" if pa == pb else "same PID, trans (opposite PGT)"] += 1
    elif "|" in ga and "|" in gb and sa not in (".", "") and sa == sb:
        c["same PS, cis (identical GT)" if ga == gb else "same PS, trans (opposite GT)"] += 1
    else:
        c["not physically phased"] += 1
report("carriers of A:", sup(len(calls["A"])), "| B:", sup(len(calls["B"])), "| both:", sup(len(both)))
for k in sorted(c):
    report(f"  {k}: {sup(c[k])}")
report("done")

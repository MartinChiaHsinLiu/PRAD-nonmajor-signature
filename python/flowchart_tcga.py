#!/usr/bin/env python3
"""Step 18b. Flow chart: how the TCGA-PRAD non-major training set was selected, with the data source of every criterion.
Counts from step 18a (results/tables/flow_counts_tcga.tsv); criteria as in step 4 (classification), step 6 (merge with expression and
PFI) and step 8 (GDC STAR TPM, primary-tumour aliquot 01A). Drawn as SVG and rendered to PNG with ImageMagick (librsvg).
Output: results/figures/flowchart_tcga.svg / .png. Run from the repository root: python python/flowchart_tcga.py"""
import csv, os, subprocess
from xml.sax.saxutils import escape

RES = os.environ.get("PRAD_RESULTS", "results")
FG = f"{RES}/figures"
os.makedirs(FG, exist_ok=True)
N = {r["item"]: int(r["n"]) for r in csv.DictReader(open(f"{RES}/tables/flow_counts_tcga.tsv"), delimiter="\t")}

# data sources (tag, colour, label, detail)
SRC = [
    ("M", "#2f6f8f", "Somatic mutations", "cBioPortal prad_tcga_pan_can_atlas_2018: data_mutations.txt (PanCanAtlas MC3 WES calls; "
                                         "cBioPortal Hotspot flag; ClinVar CLIN_SIG from the MAF annotation)"),
    ("C", "#8e5ea2", "Copy number", "same study: data_cna.txt (GISTIC2 gene-level calls; -2 = deep deletion, +2 = amplification)"),
    ("Q", "#c07a1f", "MSI / TMB scores", "same study: data_clinical_sample.txt (MSIsensor score, MANTIS score, TMB_NONSYNONYMOUS mut/Mb)"),
    ("F", "#5b8c3a", "Fusions", "same study: data_sv.txt (structural variants; NTRK1/2/3, RET partners)"),
    ("E", "#b03a48", "Expression", "same study: data_mrna_seq_v2_rsem.txt (PanCanAtlas RSEM; defines the merged clinical-expression set)"),
    ("P", "#4a5a6a", "Outcome (PFI)", "same study: data_clinical_patient.txt PFS_MONTHS / PFS_STATUS (= TCGA-CDR progression-free interval, Liu et al. Cell 2018)"),
    ("T", "#1f8a8a", "Training expression", "UCSC Xena GDC hub: TCGA-PRAD.star_tpm.tsv.gz (GDC STAR TPM, GENCODE v36), log2(TPM + 1)"),
    ("G", "#7a7a2a", "Guideline", "NCCN Prostate Cancer v5.2026; gene lists from the FDA labels it follows (olaparib PROfound, "
                                  "talazoparib TALAPRO-2, pembrolizumab MSI-H / dMMR / TMB-H)"),
]
COL = {s[0]: s[1] for s in SRC}
W, FONT = 1500, "Noto Sans, DejaVu Sans, Arial, sans-serif"
out = []


def text(x, y, lines, size=15, weight="normal", fill="#1d2430", anchor="start"):
    for i, ln in enumerate(lines):
        bold = ln.startswith("**")
        ln = ln.strip("*"); ind = (len(ln) - len(ln.lstrip(" "))) * size * 0.45; ln = ln.lstrip(" ")  # SVG drops leading spaces
        out.append(f'<text x="{x + ind:.1f}" y="{y + i * size * 1.38:.1f}" font-family="{FONT}" font-size="{size}" '
                   f'font-weight="{"bold" if bold else weight}" fill="{fill}" text-anchor="{anchor}">{escape(ln)}</text>')


def tags(x, y, ts):
    for i, t in enumerate(ts):
        cx = x + i * 30
        out.append(f'<rect x="{cx}" y="{y}" width="25" height="22" rx="5" fill="{COL[t]}"/>')
        text(cx + 12.5, y + 16, [t], size=13, weight="bold", fill="#fff", anchor="middle")


def box(x, y, w, lines, ts=(), fill="#ffffff", stroke="#5b6573", size=15, sw=1.6):
    h = 24 + len(lines) * size * 1.38 + (6 if ts else 0)
    out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h:.0f}" rx="8" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
    text(x + 16, y + 28, lines, size=size)
    if ts:
        tags(x + w - 12 - 30 * len(ts) + 5, y + 10, ts)
    return h


def arrow(x1, y1, x2, y2):
    out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="#5b6573" stroke-width="2" marker-end="url(#ah)"/>')


MX, MW, EX, EW = 40, 560, 680, 780  # main column, exclusion column
y = 30
text(MX, y + 18, ["**TCGA-PRAD: selection of the non-major-risk training set"], size=22)
text(MX, y + 46, ["Non-major risk = no biomarker that the NCCN guideline matches to a targeted drug, and no tumour-agnostic FDA target. "
                  "Coloured tags = data source (key below)."], size=14, fill="#4a5568")
y += 80
steps = []  # (y, h) of main boxes, to draw arrows


def main(lines, ts, **k):
    global y
    h = box(MX, y, MW, lines, ts, **k); steps.append((y, h)); return h


def excl(y0, lines, ts, **k):
    return box(EX, y0, EW, lines, ts, fill="#fbf3f3", stroke="#b03a48", **k)


def side_arrow(ym, ye):
    out.append(f'<path d="M{MX + MW // 2} {ym} H{EX - 6}" stroke="#b03a48" stroke-width="2" fill="none" marker-end="url(#ahr)"/>')


# 1
h = main([f"**{N['cbio_samples']} primary tumours ({N['cbio_patients']} patients)",
          "TCGA PanCanAtlas, cBioPortal prad_tcga_pan_can_atlas_2018"], ["M", "C"])
y += h + 34; side_arrow(y - 17, y)
eh = excl(y - 40, [f"**Excluded {N['no_mut_cna']}: no gene-level CNA call",
                   "(classification needs both mutation and CNA data)"], ["C"])
y += max(0, eh - 40) + 10
# 2
h = main([f"**{N['mut_cna']} tumours with WES mutations + GISTIC2 CNA",
          "Each tumour checked against the NCCN biomarker list"], ["M", "C", "G"])
y0 = y; y += h + 40
# NCCN exclusion (big box)
side_arrow(y0 + h + 20, y0 + h + 20)
eh = excl(y0 + h - 10, [
    f"**Excluded {N['nccn_any']}: NCCN biomarker-matched targeted drug (any of):",
    f"**• HRR gene, deleterious: {N['hrr']} tumours  [M, C]",
    f"   olaparib list (PROfound, 14 genes): {N['hrr_olaparib']};  talazoparib list (TALAPRO-2, 12 genes): {N['hrr_talazoparib']}",
    f"   of which BRCA1/2: {N['brca']}",
    "   deleterious = truncating (nonsense, frameshift, splice site, nonstop, start loss),",
    "   or missense / in-frame that is a hotspot or ClinVar pathogenic / likely pathogenic  [M],",
    "   or GISTIC2 deep deletion (-2)  [C]; mono-allelic counts (as in the FDA labels)",
    f"**• Pembrolizumab-eligible: {N['pembro']} tumours",
    f"   MSI-H, MSIsensor > 10 or MANTIS > 0.6: {N['msi_h']}  [Q]",
    f"   dMMR proxy, deleterious MLH1 / MSH2 / MSH6 / PMS2: {N['mmr']}  [M, C]",
    f"   TMB-H, ≥ 10 nonsynonymous mut/Mb: {N['tmb_h']}  [Q]",
    f"   ({N['hrr_and_pembro']} tumours meet both an HRR and a pembrolizumab criterion)",
    f"**How the {N['nccn_any']} were called: deep deletion only {N['by_del_only']}, mutation only {N['by_mut_only']},",
    f"**   both {N['by_mut_and_del']}, TMB-H only {N['by_tmb_only']}",
    "Somatic only (TCGA germline calls are controlled access)."], ["M", "C", "Q", "G"], size=14)
y = max(y, y0 + h - 10 + eh + 24)
# 3
h = main([f"**{N['no_nccn']} tumours with no NCCN biomarker-matched drug"], ["G"])
y0 = y; y += h + 34; side_arrow(y - 17, y)
eh = excl(y - 40, [f"**Excluded {N['agnostic']}: tumour-agnostic FDA target (not in the NCCN prostate guideline)",
                   f"ERBB2 amplification, GISTIC2 +2 (proxy for HER2 IHC 3+): {N['agn_erbb2']}  [C]",
                   f"NTRK1/2/3 or RET fusion: {N['agn_fusion']}  [F];  BRAF V600E: {N['agn_braf']}  [M]"], ["C", "F", "M"], size=14)
y += max(0, eh - 40) + 10
# 4
h = main([f"**{N['nonmajor']} non-major-risk tumours"], [], fill="#eef5fa", stroke="#2f6f8f", sw=2.2)
y += h + 34; side_arrow(y - 17, y)
eh = excl(y - 40, [f"**Excluded {N['no_rsem']}: not in the PanCanAtlas RSEM expression matrix",
                   "(TCGA-KC-A4BO; no merged expression-clinical record)"], ["E"], size=14)
y += max(0, eh - 40) + 10
# 5
h = main([f"**{N['with_rsem_pfi']} with expression and PFI ({N['pfi_events']} events)",
          "Endpoint PFI from TCGA-CDR"], ["E", "P"])
y += h + 34; side_arrow(y - 17, y)
eh = excl(y - 40, [f"**Excluded {N['no_01A_tpm']}: no primary-tumour aliquot 01A in GDC STAR TPM",
                   "(only aliquot 01B available; rule fixed in ml7)"], ["T"], size=14)
y += max(0, eh - 40) + 10
# 6
h = main([f"**Training set: {N['train']} patients, {N['train_events']} PFI events",
          "log2(TPM + 1); 5-gene signature trained and locked here"], ["T", "P"], fill="#e8f3ec", stroke="#2e7d4f", sw=2.4)
y += h
for (ya, ha), (yb, _) in zip(steps, steps[1:]):
    arrow(MX + MW // 2, ya + ha, MX + MW // 2, yb - 4)
# key
y += 40
text(MX, y, ["**Data sources"], size=17); y += 14
for t, c, lab, det in SRC:
    out.append(f'<rect x="{MX}" y="{y}" width="25" height="22" rx="5" fill="{c}"/>')
    text(MX + 12.5, y + 16, [t], size=13, weight="bold", fill="#fff", anchor="middle")
    text(MX + 38, y + 16, [f"**{lab}"], size=14)
    text(MX + 210, y + 16, [det], size=13, fill="#3a4350")
    y += 30
H = y + 20
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
       '<defs><marker id="ah" markerWidth="10" markerHeight="10" refX="8" refY="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#5b6573"/></marker>'
       '<marker id="ahr" markerWidth="10" markerHeight="10" refX="8" refY="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#b03a48"/></marker></defs>'
       f'<rect width="{W}" height="{H}" fill="#ffffff"/>' + "".join(out) + "</svg>")
open(f"{FG}/flowchart_tcga.svg", "w").write(svg)
subprocess.run(["magick", "-density", "144", f"{FG}/flowchart_tcga.svg", f"{FG}/flowchart_tcga.png"], check=True)
print(f"{FG}/flowchart_tcga.png", W, H)

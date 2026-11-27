#!/usr/bin/env python3
"""Step 18c. NCCN flow chart: biomarker testing and biomarker-directed therapy in metastatic prostate cancer, side by side with the
criterion used to call each biomarker in TCGA-PRAD (step 4), so the non-major definition can be checked line by line.
Sources (REFS below): NCCN Guidelines for Patients, Advanced-Stage Prostate Cancer 2026 (based on NCCN Prostate v5.2026, 2026-01-23);
FDA approval notices; HRR gene lists from the FDA notice (talazoparib) and the Lynparza label (DailyMed).
PTEN count: genomic proxy (GISTIC2 -2 or deleterious mutation, step 4 rules) in the 385 training patients.
Output: results/figures/flowchart_nccn.svg / .png. Run from the repository root: python python/flowchart_nccn.py"""
import os, subprocess
os.makedirs(f"{os.environ.get('PRAD_RESULTS', 'results')}/figures", exist_ok=True)
from xml.sax.saxutils import escape

FG = f"{os.environ.get('PRAD_RESULTS', 'results')}/figures"
W, FONT = 1500, "Noto Sans, DejaVu Sans, Arial, sans-serif"
REFS = [  # (short label for the figure, full text, url)
    ("NCCN Patients: Advanced-Stage Prostate Cancer 2026 (= NCCN Prostate v5.2026, 2026-01-23)",
     "NCCN Guidelines for Patients: Advanced-Stage Prostate Cancer, 2026 (based on NCCN Guidelines for Prostate Cancer v5.2026, "
     "2026-01-23). Biomarker testing p. 23; Guide 7 (mHSPC) p. 51; Guide 9 (mCRPC) p. 54",
     "https://www.nccn.org/patients/guidelines/content/pdf/prostate-advanced-patient.pdf"),
    ("NCCN Guidelines: Prostate Cancer (professional; login required, not read)",
     "NCCN Clinical Practice Guidelines in Oncology: Prostate Cancer (professional version; free login required; not read for this report)",
     "https://www.nccn.org/guidelines/guidelines-detail?category=1&id=1459"),
    ("ASCO Post 2026-05-25: 2026 NCCN key updates (secondary)",
     "Barbor M. 2026 NCCN Clinical Practice Guidelines in Oncology: key updates across tumor types. The ASCO Post, 2026-05-25 (secondary report)",
     "https://ascopost.com/issues/may-25-2026/2026-nccn-clinical-practice-guidelines-in-oncology-key-updates-across-tumor-types/"),
    ("NCCN Prostate V1.2027, 2026-10-12 (secondary report, not verified)",
     "Prostate Blog Monthly: NCCN Prostate Cancer V1.2027 (2026-10-12) changes (patient-advocacy blog; secondary, not verified against NCCN)",
     "https://prostateblogmonthly.substack.com/p/transdermal-estradiol-patches-enter"),
    ("FDA 2020-05-19 olaparib, HRR-mutated mCRPC (PROfound); gene list: Lynparza label",
     "FDA approves olaparib for HRR gene-mutated mCRPC, 2020-05-19 (PROfound). 14-gene list from the Lynparza prescribing information, "
     "section 2.1 (DailyMed, version 38, 2025-07-25)",
     "https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=741ff3e3-dc1a-45a6-84e5-2481b27131aa"),
    ("FDA 2023-05-31 olaparib + abiraterone, BRCA-mutated mCRPC (PROpel)",
     "FDA approves olaparib with abiraterone and prednisone (or prednisolone) for BRCA-mutated mCRPC, 2023-05-31 (PROpel)",
     "https://www.fda.gov/drugs/drug-approvals-and-databases/fda-approves-olaparib-abiraterone-and-prednisone-or-prednisolone-brca-mutated-metastatic-castration"),
    ("FDA 2023-08-11 niraparib/abiraterone, BRCA-mutated mCRPC (MAGNITUDE)",
     "FDA approves niraparib and abiraterone acetate plus prednisone for BRCA-mutated mCRPC, 2023-08-11 (MAGNITUDE)",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-approves-niraparib-and-abiraterone-acetate-plus-prednisone-brca-mutated-metastatic-castration"),
    ("FDA 2025-12-12 niraparib/abiraterone, BRCA2-mutated mCSPC (AMPLITUDE)",
     "FDA approves niraparib and abiraterone acetate plus prednisone for BRCA2-mutated metastatic castration-sensitive prostate cancer, "
     "2025-12-12 (AMPLITUDE)",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-approves-niraparib-and-abiraterone-acetate-plus-prednisone-brca2-mutated-metastatic-castration"),
    ("FDA 2020-05-15 rucaparib, BRCA-mutated mCRPC (TRITON2)",
     "FDA grants accelerated approval to rucaparib for BRCA-mutated mCRPC, 2020-05-15 (TRITON2)",
     "https://www.fda.gov/drugs/fda-grants-accelerated-approval-rucaparib-brca-mutated-metastatic-castration-resistant-prostate"),
    ("FDA 2023-06-20 talazoparib + enzalutamide, HRR-mutated mCRPC (TALAPRO-2); 12-gene list",
     "FDA approves talazoparib with enzalutamide for HRR gene-mutated mCRPC, 2023-06-20 (TALAPRO-2); 12-gene list in the notice",
     "https://www.fda.gov/drugs/drug-approvals-and-databases/fda-approves-talazoparib-enzalutamide-hrr-gene-mutated-metastatic-castration-resistant-prostate"),
    ("FDA 2017-05-23 pembrolizumab, MSI-H / dMMR solid tumours",
     "FDA grants accelerated approval to pembrolizumab for first tissue/site-agnostic indication (MSI-H / dMMR), 2017-05-23",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-grants-accelerated-approval-pembrolizumab-first-tissuesite-agnostic-indication"),
    ("FDA 2020-06-16 pembrolizumab, TMB-H (>= 10 mut/Mb) solid tumours",
     "FDA approves pembrolizumab for adults and children with TMB-H solid tumors (TMB >= 10 mut/Mb), 2020-06-16",
     "https://www.fda.gov/drugs/drug-approvals-and-databases/fda-approves-pembrolizumab-adults-and-children-tmb-h-solid-tumors"),
    ("FDA 2022-03 177Lu-PSMA-617, PSMA-positive mCRPC (VISION)",
     "FDA approves Pluvicto for metastatic castration-resistant prostate cancer, 2022-03 (VISION); expanded 2025-03 (PSMAfore)",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-approves-pluvicto-metastatic-castration-resistant-prostate-cancer"),
    ("FDA 2026-07-31 177Lu-PSMA-617 + ARPI, PSMA-positive mHSPC (PSMAddition)",
     "FDA approves lutetium Lu 177 vipivotide tetraxetan with androgen receptor pathway inhibitor therapy (metastatic androgen pathway "
     "modulation-naive or -sensitive prostate cancer), 2026-07-31 (PSMAddition)",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-approves-lutetium-lu-177-vipivotide-tetraxetan-androgen-receptor-pathway-inhibitor-therapy"),
    ("FDA 2026-06-12 capivasertib + abiraterone, PTEN-deficient mHSPC (CAPItello-281)",
     "FDA approves capivasertib with abiraterone and prednisone for PTEN-deficient metastatic androgen pathway modulation-naive or "
     "-sensitive prostate cancer, 2026-06-12 (CAPItello-281); companion test VENTANA PTEN (SP218) IHC",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-approves-capivasertib-abiraterone-and-prednisone-pten-deficient-androgen-pathway-modulation"),
    ("FDA 2018-11-26 larotrectinib, NTRK fusion solid tumours",
     "FDA approves larotrectinib for solid tumors with NTRK gene fusions, 2018-11-26",
     "https://www.fda.gov/drugs/fda-approves-larotrectinib-solid-tumors-ntrk-gene-fusions"),
    ("FDA 2022-09-21 selpercatinib, RET fusion solid tumours",
     "FDA approves selpercatinib for locally advanced or metastatic RET fusion-positive solid tumors, 2022-09-21",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-approves-selpercatinib-locally-advanced-or-metastatic-ret-fusion-positive-solid-tumors"),
    ("FDA 2022-06-22 dabrafenib + trametinib, BRAF V600E solid tumours",
     "FDA grants accelerated approval to dabrafenib in combination with trametinib for unresectable or metastatic solid tumors with BRAF "
     "V600E mutation, 2022-06-22",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-grants-accelerated-approval-dabrafenib-combination-trametinib-unresectable-or-metastatic-solid"),
    ("FDA 2024-04-05 trastuzumab deruxtecan, HER2 IHC 3+ solid tumours",
     "FDA grants accelerated approval to fam-trastuzumab deruxtecan-nxki for unresectable or metastatic HER2-positive (IHC 3+) solid tumors, 2024-04-05",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-grants-accelerated-approval-fam-trastuzumab-deruxtecan-nxki-unresectable-or-metastatic-her2"),
]
ST = {"yes": ("#2e7d4f", "#e8f3ec", "APPLIED"), "no": ("#b03a48", "#fbf3f3", "NOT APPLIED"), "na": ("#6b7380", "#f1f2f4", "NOT GENOMIC")}
out = []


def text(x, y, lines, size=14, weight="normal", fill="#1d2430", anchor="start"):
    for i, ln in enumerate(lines):
        bold = ln.startswith("**")
        ln = ln.strip("*"); ind = (len(ln) - len(ln.lstrip(" "))) * size * 0.45; ln = ln.lstrip(" ")  # SVG drops leading spaces
        out.append(f'<text x="{x + ind:.1f}" y="{y + i * size * 1.38:.1f}" font-family="{FONT}" font-size="{size}" '
                   f'font-weight="{"bold" if bold else weight}" fill="{fill}" text-anchor="{anchor}">{escape(ln)}</text>')


def rect(x, y, w, h, fill, stroke, sw=1.4):
    out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h:.0f}" rx="7" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')


C0, C1, C2 = (40, 300), (360, 640), (1020, 440)  # (x, width): biomarker, NCCN / FDA option, our TCGA criterion
SZ = 13.5
y = 30
text(40, y + 18, ["**NCCN Prostate Cancer: biomarker testing and biomarker-directed therapy, compared with the TCGA-PRAD criteria"], size=21)
text(40, y + 44, ["Criteria were set from NCCN v5.2026 [1] plus the FDA labels it follows; changes after v5.2026 are marked NEW. "
                  "[n] = reference (list at the bottom and in the report)."], size=13.5, fill="#4a5568")
y += 66


def head(t, sub=""):
    global y
    rect(40, y, W - 80, 34, "#2f3b4c", "#2f3b4c")
    text(54, y + 23, [f"**{t}"], size=15, fill="#ffffff")
    if sub:
        text(W - 54, y + 23, [sub], size=12.5, fill="#d6dbe3", anchor="end")
    y += 44


def row(bm, opt, st, crit, new=False):
    global y
    n = max(len(bm), len(opt), len(crit) + 1)
    h = 20 + n * SZ * 1.38
    rect(C0[0], y, C0[1], h, "#ffffff", "#5b6573")
    rect(C1[0], y, C1[1], h, "#fffbea" if new else "#ffffff", "#c9a227" if new else "#5b6573", 1.8 if new else 1.4)
    col, bg, lab = ST[st]
    rect(C2[0], y, C2[1], h, bg, col, 1.8)
    text(C0[0] + 12, y + 22, bm, size=SZ)
    text(C1[0] + 12, y + 22, opt, size=SZ)
    if new:
        out.append(f'<rect x="{C1[0] + C1[1] - 52}" y="{y + 7}" width="44" height="19" rx="4" fill="#c9a227"/>')
        text(C1[0] + C1[1] - 30, y + 21, ["NEW"], size=11.5, weight="bold", fill="#fff", anchor="middle")
    out.append(f'<rect x="{C2[0] + 10}" y="{y + 8}" width="{len(lab) * 8.2 + 14:.0f}" height="20" rx="4" fill="{col}"/>')
    text(C2[0] + 17, y + 22, [lab], size=11.5, weight="bold", fill="#fff")
    text(C2[0] + 12, y + 22 + SZ * 1.38 + 2, crit, size=SZ)
    for x0 in (C0[0] + C0[1], C1[0] + C1[1]):
        out.append(f'<line x1="{x0 + 3}" y1="{y + h / 2:.0f}" x2="{x0 + 17}" y2="{y + h / 2:.0f}" stroke="#5b6573" stroke-width="2" marker-end="url(#ah)"/>')
    y += h + 10


# column titles
for (x, w), t in zip((C0, C1, C2), ("Biomarker", "NCCN / FDA biomarker-directed option [ref]", "TCGA-PRAD criterion (this study)")):
    text(x + 4, y + 14, [f"**{t}"], size=14, fill="#2f3b4c")
y += 26
head("Testing", "all metastatic disease")
row(["**Germline genetic testing", "**Somatic tumour biomarker testing", "(tissue or blood)"],
    ["Germline testing suggested for higher-risk or advanced disease", "or family history [1]",
     "Tumour testing for somatic mutations to guide therapy [1]",
     "V1.2027: multigene tumour testing (DNA repair, MMR, TMB)", "for all metastatic disease [4]"], "yes",
    ["Somatic only: TCGA germline calls are controlled access", "Primary, untreated tumours (drugs are for metastatic disease)",
     "WES mutations (MC3) + GISTIC2 CNA, cBioPortal PanCanAtlas"], new=False)
head("Metastatic castration-sensitive (mCSPC / mHSPC)", "FDA 2026: \"androgen pathway modulation-naive or -sensitive\"")
row(["**BRCA2 mutation"], ["ADT + niraparib/abiraterone + prednisone [8]", "FDA 2025-12-12 (AMPLITUDE); NCCN after v5.2026:",
                            "high volume: useful in certain circumstances;", "low volume: category 2B [3]"], "yes",
    ["BRCA2 is in the BRCA1/2 and both HRR lists", "(deleterious mutation or deep deletion)"], new=True)
row(["**PTEN deficiency", "IHC: VENTANA PTEN (SP218)", "companion test"],
    ["Capivasertib + abiraterone + prednisone [15]", "FDA 2026-06-12 (CAPItello-281)",
     "V1.2027: \"very select patients\" (panel disagreement) [4]"], "no",
    ["PTEN not in the criteria (set from v5.2026)", "Genomic proxy (deep deletion or deleterious mutation):",
     "76 / 385 training patients (18 / 70 PFI events); no IHC in TCGA"], new=True)
row(["**PSMA-PET positive"], ["177Lu-PSMA-617 + ARPI [14]", "FDA 2026-07-31 (PSMAddition); NCCN position not checked"], "na",
    ["Imaging biomarker; no PSMA-PET in TCGA", "(FOLH1 mRNA reported only, not used)"], new=True)
head("Metastatic castration-resistant (mCRPC)", "NCCN v5.2026, patient guide Guide 9 [1]")
row(["**BRCA1/2 mutation", "no prior second hormone therapy"],
    ["Niraparib/abiraterone + prednisone [7]", "Olaparib + abiraterone + prednisone [6]",
     "V1.2027: niraparib/abi no longer listed after prior ARPI [4]"], "yes", ["BRCA1, BRCA2: deleterious mutation or GISTIC2 -2"])
row(["**BRCA1/2 mutation", "prior hormone therapy"], ["Rucaparib [9]", "V1.2027: remains, no longer \"preferred\" [4]"], "yes", ["BRCA1, BRCA2 (as above)"])
row(["**HRR mutation (BRCA or other)", "no prior second hormone therapy"],
    ["Talazoparib + enzalutamide [10]", "FDA list (12): ATM ATR BRCA1 BRCA2 CDK12 CHEK2", "FANCA MLH1 MRE11A NBN PALB2 RAD51C", "V1.2027: no longer listed after prior ARPI [4]"], "yes",
    ["Same 12 genes (MRE11A = MRE11)", "deleterious mutation or GISTIC2 -2"])
row(["**HRR mutation (BRCA or other)", "prior hormone therapy +/- chemo"],
    ["Olaparib [5]", "Label list (14): ATM BRCA1 BRCA2 BARD1 BRIP1 CDK12 CHEK1", "CHEK2 FANCL PALB2 RAD51B RAD51C RAD51D RAD54L"], "yes",
    ["Same 14 genes", "deleterious mutation or GISTIC2 -2"])
row(["**MSI-H / dMMR or TMB-H", "prior hormone therapy +/- chemo"],
    ["Pembrolizumab [11, 12]", "MSI-H / dMMR (2017); TMB >= 10 mut/Mb (2020)"], "yes",
    ["MSIsensor > 10 or MANTIS > 0.6; TMB >= 10 (WES)", "dMMR proxy: deleterious MLH1/MSH2/MSH6/PMS2", "(no MMR IHC in TCGA)"])
row(["**PSMA-PET positive", "prior ARPI"], ["177Lu-PSMA-617 [13]", "(prior ARPI +/- taxane)"], "na", ["Imaging biomarker; not used"])
head("FDA tumour-agnostic approvals", "not in the NCCN prostate guideline; excluded as well (wider definition)")
row(["**NTRK / RET fusion", "**BRAF V600E", "**HER2 IHC 3+"],
    ["Larotrectinib [16]; selpercatinib [17]", "Dabrafenib + trametinib [18]", "Trastuzumab deruxtecan [19]"], "yes",
    ["NTRK1/2/3, RET partners in data_sv.txt", "BRAF p.V600E in data_mutations.txt", "ERBB2 GISTIC2 +2 as proxy for IHC 3+"])
# legend + definition
y += 6
for i, k in enumerate(("yes", "no", "na")):
    col, bg, lab = ST[k]
    x = 40 + i * 330
    out.append(f'<rect x="{x}" y="{y}" width="{len(lab) * 8.2 + 14:.0f}" height="20" rx="4" fill="{col}"/>')
    text(x + 7, y + 14, [lab], size=11.5, weight="bold", fill="#fff")
    text(x + len(lab) * 8.2 + 22, y + 14, [{"yes": "used to exclude in TCGA", "no": "not in the TCGA criteria", "na": "cannot be called from TCGA"}[k]], size=12.5)
out.append(f'<rect x="1030" y="{y}" width="44" height="19" rx="4" fill="#c9a227"/>')
text(1052, y + 14, ["NEW"], size=11.5, weight="bold", fill="#fff", anchor="middle")
text(1082, y + 14, ["added after NCCN v5.2026"], size=12.5)
y += 34
text(40, y, ["Deleterious (TCGA, all genes): truncating (nonsense, frameshift, splice site, nonstop, start loss), or missense / in-frame that is a hotspot",
             "or ClinVar pathogenic / likely pathogenic, or GISTIC2 deep deletion (-2); mono-allelic counts, as in the FDA labels."], size=12.5, fill="#3a4350")
y += 48
text(40, y, ["**References"], size=15); y += 20
for i, (s, _, _) in enumerate(REFS, 1):
    text(40 + (i - 1) % 2 * 720, y + (i - 1) // 2 * 19, [f"[{i}] {s}"], size=11.5, fill="#3a4350")
y += (len(REFS) + 1) // 2 * 19 + 14
H = int(y)
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
       '<defs><marker id="ah" markerWidth="10" markerHeight="10" refX="8" refY="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#5b6573"/></marker></defs>'
       f'<rect width="{W}" height="{H}" fill="#ffffff"/>' + "".join(out) + "</svg>")
if __name__ == "__main__":
    open(f"{FG}/flowchart_nccn.svg", "w").write(svg)
    subprocess.run(["magick", "-density", "144", f"{FG}/flowchart_nccn.svg", f"{FG}/flowchart_nccn.png"], check=True)
    print(f"{FG}/flowchart_nccn.png", W, H)

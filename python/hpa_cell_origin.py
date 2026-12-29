#!/usr/bin/env python3
"""Supplementary S7.4: which cells express the 5 signature genes, continued from R/14_cell_origin.R (bulk purity correlation; TISCH2
scRNA) with the Human Protein Atlas (proteinatlas.org; see download/08_hpa.sh).
  (a) RNA single cell type (data/raw/hpa/rna_single_cell_type.tsv: HPA single-cell atlas, nCPM per cell type pooled over normal
      tissues): prostate epithelial types (glandular, basal, club, hillock), stromal (fibroblasts, smooth muscle, endothelial) and
      immune types.
  (b) Immunohistochemistry (per-gene XML, data/raw/hpa/xml/<gene>.xml): gene-level (consensus) staining of normal prostate glandular
      cells and of lymphoid tissues (lymph node, tonsil, spleen: where immune cells are stained), prostate-cancer tumour-cell staining
      (patients with high / medium / low / not detected) per antibody, and the antibody reliability. HPA IHC of cancer tissue scores
      tumour cells only; immune-cell staining is read from the lymphoid tissues.
Reference genes (as in R/14_cell_origin.R's ce1/ce2): KLK3, EPCAM, AR (epithelial); PTPRC, CD3E, CD68 (immune); COL1A1 (fibroblast).
Output: results/tables/cellorigin_hpa_singlecell.tsv, cellorigin_hpa_ihc_normal.tsv, cellorigin_hpa_ihc_cancer.tsv.
Run from the repository root: python python/hpa_cell_origin.py"""
import csv, os, xml.etree.ElementTree as ET

DATA = os.environ.get("PRAD_DATA", "data")
TAB = os.path.join(os.environ.get("PRAD_RESULTS", "results"), "tables")
os.makedirs(TAB, exist_ok=True)
H = f"{DATA}/raw/hpa"
GENES = ["FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9", "KLK3", "EPCAM", "AR", "PTPRC", "CD3E", "CD68", "COL1A1"]
CT = ["prostatic glandular cells", "basal prostatic cells", "prostatic club cells", "prostatic hillock cells", "fibroblasts",
      "smooth muscle cells", "vascular endothelial cells", "t-cells", "b-cells", "nk-cells", "plasma cells", "macrophages", "monocytes",
      "mast cells", "cdcs"]
TIS = ["Prostate", "Lymph node", "Tonsil", "Spleen"]

# (a) single cell type
sc = {}
with open(f"{H}/rna_single_cell_type.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["Gene name"] in GENES and r["Cell type"] in CT:
            sc[(r["Gene name"], r["Cell type"])] = float(r["nCPM"])
with open(f"{TAB}/cellorigin_hpa_singlecell.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["gene"] + CT)
    for g in GENES:
        w.writerow([g] + [sc.get((g, c), "") for c in CT])


def cells(d):
    out = {}
    for c in d.findall("tissueCell"):
        lv = {l.get("type"): l.text for l in c.findall("level")}
        out[c.find("cellType").text] = lv.get("expression") or lv.get("staining") or ""
    return out


normal, cancer = [], []
for g in GENES:
    root = ET.parse(f"{H}/xml/{g}.xml").getroot().find("entry")
    te = root.find("tissueExpression")  # gene-level consensus over antibodies
    if te is not None and te.get("assayType") == "tissue":
        v = te.find("verification")
        for d in te.findall("data"):
            t = d.find("tissue")
            if t is not None and t.text in TIS:
                for c, lv in cells(d).items():
                    normal.append([g, "consensus", v.text if v is not None else "", t.text, c, lv])
    for ab in root.findall("antibody"):
        for te in ab.findall("tissueExpression"):
            v = te.find("verification")
            for d in te.findall("data"):
                t = d.find("tissue")
                if t is None:
                    continue
                if te.get("assayType") == "cancer" and t.text == "Prostate cancer":
                    for c in d.findall("tissueCell"):
                        n = {l.text: int(l.get("count")) for l in c.findall("level") if l.get("type") == "staining" and l.get("count")}
                        cancer.append([g, ab.get("id"), c.find("cellType").text, n.get("high", 0), n.get("medium", 0), n.get("low", 0),
                                       n.get("not detected", 0), (te.find("summary").text or "") if te.find("summary") is not None else ""])
                elif te.get("assayType") == "tissue" and t.text == "Prostate":
                    for c, lv in cells(d).items():
                        normal.append([g, ab.get("id"), v.text if v is not None else "", t.text, c, lv])
with open(f"{TAB}/cellorigin_hpa_ihc_normal.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["gene", "antibody", "reliability", "tissue", "cell_type", "level"]); w.writerows(normal)
with open(f"{TAB}/cellorigin_hpa_ihc_cancer.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["gene", "antibody", "cell_type", "high", "medium", "low", "not_detected", "summary"]); w.writerows(cancer)
print("single cell:", len(sc), "values; IHC normal rows:", len(normal), "; IHC cancer rows:", len(cancer))

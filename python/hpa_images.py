#!/usr/bin/env python3
"""Supplementary S7.4, continued: Human Protein Atlas immunohistochemistry images for the 5 signature genes, from the per-gene XML
(data/raw/hpa/xml/, see hpa_cell_origin.py) and images.proteinatlas.org (Human Protein Atlas, CC BY-SA 4.0). Images are fetched lazily
here (cached under data/raw/hpa/images/) rather than pre-downloaded by download/08_hpa.sh, since which images are needed depends on
the selection rule below.
Selection rule, fixed before looking at the images:
  antibody: per gene, the antibody with prostate-cancer data and the best reliability in normal tissue (enhanced > supported > approved >
    uncertain; ties: XML order);
  prostate cancer: the first patient (XML order) whose tumour-cell staining equals the most frequent staining level of that antibody;
  normal prostate and lymph node (immune-cell reference): the first patient of that antibody;
  in each case the first image of a sample, skipping samples whose core covers < 30% of the image (tissue fraction = share of pixels
  darker than 92% grey on a 200 px copy; a full round core covers about 30-65%), so that a torn or almost empty core is not shown.
Two versions per image: the whole core resized to 600 px, and the central 1000 x 1000 px of the 3000 px original resized to 600 px
(cell-level view). Reference genes KLK3 (tumour / epithelial) and CD68 (macrophages): prostate cancer only. JPEG quality 85
(requires ImageMagick `magick` on PATH).
Output: results/figures/hpa/<gene>_<tissue>.jpg and <gene>_<tissue>_zoom.jpg, results/tables/cellorigin_hpa_images.tsv.
Run from the repository root: python python/hpa_images.py"""
import collections, csv, os, subprocess, urllib.request, xml.etree.ElementTree as ET

DATA = os.environ.get("PRAD_DATA", "data"); RES = os.environ.get("PRAD_RESULTS", "results")
H, TAB, FG = f"{DATA}/raw/hpa", f"{RES}/tables", f"{RES}/figures/hpa"
RAW = f"{H}/images"
os.makedirs(FG, exist_ok=True); os.makedirs(RAW, exist_ok=True); os.makedirs(TAB, exist_ok=True)
SIG, REF = ["FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9"], ["KLK3", "CD68"]
RANK = {"enhanced": 0, "supported": 1, "approved": 2, "uncertain": 3}
ORD = {"high": 0, "medium": 1, "low": 2, "not detected": 3}


def get(url):
    raw = f"{RAW}/{os.path.basename(url)}"
    if not os.path.exists(raw):
        urllib.request.urlretrieve(url, raw)
    return raw


def tissue_frac(raw):
    r = subprocess.run(["magick", raw, "-resize", "200x200", "-colorspace", "gray", "-threshold", "92%", "-format", "%[fx:1-mean]", "info:"],
                       capture_output=True, text=True, check=True)
    return float(r.stdout)


def first_ok(ps):
    for p in ps:
        if p["url"]:
            raw = get(p["url"]); f = tissue_frac(raw)
            if f >= 0.3:
                return dict(p, tissue_fraction=round(f, 2), raw=raw)
    return None


def patients(te, tissue):
    for d in te.findall("data"):
        t = d.find("tissue")
        if t is not None and t.text == tissue:
            for pt in d.findall("patient"):
                lv = {l.get("type"): (l.text or "").lower() for l in pt.findall("level")}
                urls = [i.text for i in pt.iter("imageUrl")]
                desc = [s.get("tissueDescription") for s in pt.iter("snomed")]
                yield dict(patient=pt.findtext("patientId"), staining=lv.get("staining", ""), intensity=lv.get("intensity", ""),
                           quantity=pt.findtext("quantity") or "", location=pt.findtext("location") or "",
                           diagnosis=next((x for x in desc if "carcinoma" in x.lower()), desc[0] if desc else ""), url=urls[0] if urls else "")


rows = []
for g in SIG + REF:
    entry = ET.parse(f"{H}/xml/{g}.xml").getroot().find("entry")
    cand = []
    for i, ab in enumerate(entry.findall("antibody")):
        tes = {te.get("assayType"): te for te in ab.findall("tissueExpression")}
        if "cancer" not in tes or not list(patients(tes["cancer"], "Prostate cancer")):
            continue
        v = tes.get("tissue").find("verification") if "tissue" in tes else None
        rel = v.text if v is not None else "uncertain"
        cand.append((RANK.get(rel, 4), i, ab.get("id"), rel, tes))
    if not cand:
        print(g, "no antibody with prostate cancer data"); continue
    _, _, abid, rel, tes = sorted(cand)[0]
    pc = list(patients(tes["cancer"], "Prostate cancer"))
    cnt = collections.Counter(p["staining"] for p in pc)
    mode = sorted(cnt.items(), key=lambda kv: (-kv[1], ORD.get(kv[0], 9)))[0][0]
    pick = {"Prostate cancer": first_ok(p for p in pc if p["staining"] == mode)}
    if g in SIG and "tissue" in tes:
        for t in ("Prostate", "Lymph node"):
            pick[t] = first_ok(patients(tes["tissue"], t))
    for t, p in pick.items():
        if p is None:
            print(g, t, "no usable image"); continue
        if t != "Prostate cancer":
            p["diagnosis"] = "Normal tissue"  # SNOMED list of a normal sample can also name the patient's other diagnosis
        raw = p.pop("raw"); out = f"{FG}/{g}_{t.replace(' ', '_')}.jpg"
        subprocess.run(["magick", raw, "-resize", "600x600", "-quality", "85", out], check=True)
        subprocess.run(["magick", raw, "-gravity", "center", "-crop", "1000x1000+0+0", "+repage", "-resize", "600x600", "-quality", "85",
                        out.replace(".jpg", "_zoom.jpg")], check=True)
        rows.append(dict(gene=g, antibody=abid, reliability=rel, tissue=t, mode_staining=mode if t == "Prostate cancer" else "",
                         n_patients=len(pc) if t == "Prostate cancer" else "", **p, file=os.path.relpath(out, RES)))
        print(g, abid, rel, t, p["patient"], p["staining"], p["intensity"], p["quantity"], p["location"], p["diagnosis"])
with open(f"{TAB}/cellorigin_hpa_images.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)

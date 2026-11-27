#!/usr/bin/env bash
# ICGC 25K data release 28 (open tier; now served from the ICGC ARGO object store https://object.genomeinformatics.org/icgc25k-open):
# PRAD-CA (CPC-GENE) exp_array, used only for the list of measured genes (gene universe). The per-donor part files are listed with the
# S3 API, downloaded (each checked against its ETag = md5) and merged with the release header into exp_array.PRAD-CA.tsv.gz.
set -euo pipefail
R=${PRAD_DATA:-data}/raw/icgc; P="$R/release_28"; mkdir -p "$P"
B="https://object.genomeinformatics.org/icgc25k-open"
python3 - "$B" "$P" <<'PY'
import gzip, hashlib, os, re, sys, urllib.parse, urllib.request
B, P = sys.argv[1], sys.argv[2]
def ls(prefix):
    tok = None
    while True:
        q = {"list-type": "2", "prefix": prefix, "max-keys": "1000"}
        if tok: q["continuation-token"] = tok
        x = urllib.request.urlopen(B + "?" + urllib.parse.urlencode(q), timeout=120).read().decode()
        for k, e in re.findall(r"<Key>(.*?)</Key>.*?<ETag>&quot;(.*?)&quot;</ETag>", x): yield k, e
        m = re.search(r"<NextContinuationToken>(.*?)</NextContinuationToken>", x)
        if not m: break
        tok = m.group(1)
keys = [(k, e) for k, e in ls("release_28/data/PRAD-CA/") if "/exp_array/part-" in k] + list(ls("release_28/headers/exp_array.tsv.gz"))
for k, e in keys:
    out = os.path.join(P, k.replace("release_28/", "")); os.makedirs(os.path.dirname(out), exist_ok=True)
    if not (os.path.exists(out) and hashlib.md5(open(out, "rb").read()).hexdigest() == e):
        urllib.request.urlretrieve(B + "/" + k, out)
    assert hashlib.md5(open(out, "rb").read()).hexdigest() == e, k
parts = sorted(os.path.join(P, k.replace("release_28/", "")) for k, _ in keys if "/part-" in k)
with gzip.open(os.path.join(P, "headers/exp_array.tsv.gz"), "rt") as fh: header = fh.read().rstrip("\n")
with gzip.open(os.path.join(os.path.dirname(P), "exp_array.PRAD-CA.tsv.gz"), "wt", compresslevel=3) as fo:
    fo.write(header + "\n")
    for p in parts:
        with gzip.open(p, "rt") as fi:
            for line in fi:
                if line.strip(): fo.write(line if line.endswith("\n") else line + "\n")
print(f"PRAD-CA exp_array: {len(parts)} part files merged")
PY

#!/usr/bin/env python3
"""Step 12. TIDE (tidepy 1.3.9, cancer type "Other") for the non-major tumours of TCGA, Stockholm, CamCaP and DKFZ.
Input: data/proc/tide_input/tide_in_<cohort>.tsv.gz (step 11) = log2 expression with each gene centred on its mean within the cohort, which is
the TIDE input normalisation; the built-in normalisation is therefore switched off (ignore_norm=True).
Output: results/tables/tme_tide.tsv. Run from the repository root: python python/tide.py"""
import os
import pandas as pd
from tidepy.pred import TIDE

data = os.environ.get("PRAD_DATA", "data")
res_dir = os.path.join(os.environ.get("PRAD_RESULTS", "results"), "tables")
res = []
for k in ["TCGA", "Stockholm", "CamCaP", "DKFZ"]:
    x = pd.read_csv(f"{data}/proc/tide_input/tide_in_{k}.tsv.gz", sep="\t", index_col=0)
    r = TIDE(x, cancer="Other", pretreat=False, vthres=0, ignore_norm=True)
    r.insert(0, "sample", r.index)
    r.insert(0, "cohort", k)
    res.append(r)
    print(k, x.shape, r.shape)
pd.concat(res).to_csv(f"{res_dir}/tme_tide.tsv", sep="\t", index=False)

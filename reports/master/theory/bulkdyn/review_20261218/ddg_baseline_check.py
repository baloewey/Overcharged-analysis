#!/usr/bin/env python3
"""Review fix check (2026-12-18) on ddg_vt.pkl, settled entries in shape-sweep circles (all 10 seeds):
(1) uniform baseline for 'goose within 1.5 site spacings' computed PER PAIR as min(1, 1.5/maxd_run), maxd_run = (2k-2)/2 (ddg_vt.py used 1.5/mean(maxd));
(2) null for the delay to another defect's exit MATCHED to the runs of the settled entries (resample each run's null in proportion to its entries)."""
import pickle, numpy as np, os
H = os.path.dirname(os.path.abspath(__file__)); D = pickle.load(open(os.path.join(H, "..", "ddg_vt.pkl"), "rb")); rng = np.random.default_rng(0)
def grp(sel):
    R = [x for k, x in D.items() if "err" not in x and x.get("other") and sel(k)]; obs = []; base = []; dl = []; nl = []
    for x in R:
        maxd = (2 * abs(x["k"]) - 2) / 2; O = [o for o in x["other"] if o[2]]
        obs += [o[1] <= 1.5 for o in O]; base += [min(1, 1.5 / maxd)] * len(O); dl += [o[0] for o in O]
        if O and len(x["null"]): nl += list(rng.choice(np.array(x["null"], float), size=20 * len(O)))
    return len(dl), np.mean(obs), np.mean(base), np.median(dl), np.median(nl)
for lab, sel in (("R_eq 1.0", lambda k: "circle/circle/Req1.0/" in k), ("R_eq 1.5", lambda k: "circle/circle/Req1.5/" in k), ("R_eq 2.0", lambda k: "circle/circle/Req2.0/" in k),
                 ("R_eq 1-2 pooled", lambda k: "circle/circle/Req" in k)):
    n, o, b, d, nm = grp(sel); print(f"{lab:16s} settled n {n:5d} | within 1.5 sites {o:.2f} vs uniform {b:.2f} | median delay {d:.0f} vs matched null {nm:.0f} ({nm/d:.1f}x)")

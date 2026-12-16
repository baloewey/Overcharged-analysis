#!/usr/bin/env python3
"""Fig. 4(e) candidate (user 2026-12-16: 'why are the curves so smooth?'). From runup_v2.npy, elongated cavities (aspect >= 1.4):
per lag and kind (esc, ctl): mean cos tau, s.e. from a bootstrap over runs (1200 runs; 300 resamples of per-run means, weighted by events),
25th/75th percentiles over events, n; plus sample escaper traces (complete lags -20..+2, random, seed 3).
-> runup_bands.npz: lag_tu, esc[mean, se_run, q25, q75, n], ctl[...], traces (n x 23)"""
import numpy as np, os
H = os.path.dirname(os.path.abspath(__file__))
E = np.load(os.path.join(H, "runup_v2.npy"), allow_pickle=True)
run = E[:, 0].astype(str); kind = E[:, 1].astype(str); lag = E[:, 2].astype(int); ct = E[:, 3].astype(float)
asp = E[:, 6].astype(float); fam = E[:, 9].astype(str); el = (asp >= 1.4) & (fam != "circle")
L = np.arange(-20, 3); out = {"lag_tu": 2 * L}; rng = np.random.default_rng(0)
for kd in ("esc", "ctl"):
    rows = []
    for l in L:
        s = el & (kind == kd) & (lag == l); x = ct[s]; ur, inv = np.unique(run[s], return_inverse=True)
        S = np.bincount(inv, x); N = np.bincount(inv)
        bs = []
        for _ in range(300):
            i = rng.integers(0, len(ur), len(ur)); bs.append(S[i].sum() / N[i].sum())
        rows.append((x.mean(), np.std(bs), *np.percentile(x, [25, 75]), len(x)))
    out[kd] = np.array(rows)
# sample traces: esc blocks start at lag -20 and run consecutively
st = np.flatnonzero(el & (kind == "esc") & (lag == -20)); st = st[st + 22 < len(E)]
ok = [i for i in st if np.array_equal(lag[i:i + 23], L) and np.all(kind[i:i + 23] == "esc") and len(set(run[i:i + 23])) == 1]
pick = np.random.default_rng(3).choice(ok, 6, replace=False)
out["traces"] = np.array([ct[i:i + 23] for i in pick]); out["n_complete_traces"] = len(ok)
np.savez(os.path.join(H, "runup_bands.npz"), **out)
for kd in ("esc", "ctl"):
    print(kd); [print(f"  {t:+4d}  {r[0]:.3f} ± {r[1]:.4f}  IQR {r[2]:+.2f}..{r[3]:+.2f}  n {int(r[4])}") for t, r in zip(out["lag_tu"][::4], out[kd][::4])]
print("complete escaper traces", len(ok))

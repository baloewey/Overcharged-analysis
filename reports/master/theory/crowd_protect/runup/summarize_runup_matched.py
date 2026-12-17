#!/usr/bin/env python3
"""Run-up with MATCHED selection (independent review 2026-12-17): escapers must be in the wall band (d < 4) at every frame from n0-20 to n0
(as the resident controls are), so early lags no longer mix in defects still arriving from the bulk. From runup_v2.npy (aspect >= 1.4, elongated).
Per lag: mean cos tau with run-bootstrap s.e., 25/75% over events, mean |tau|, depth; also by wall density rho. -> runup_matched.txt, runup_matched.npz"""
import numpy as np, os
H = os.path.dirname(os.path.abspath(__file__)); E = np.load(os.path.join(H, "runup_v2.npy"), allow_pickle=True)
run = E[:, 0].astype(str); kind = E[:, 1].astype(str); lag = E[:, 2].astype(int); ct = E[:, 3].astype(float); at = E[:, 4].astype(float); dep = E[:, 5].astype(float)
asp = E[:, 6].astype(float); rho = E[:, 8].astype(float); fam = E[:, 9].astype(str); el = (asp >= 1.4) & (fam != "circle"); L = np.arange(-20, 3)
def blocks(kd):
    st = np.flatnonzero(el & (kind == kd) & (lag == -20)); st = st[st + 22 < len(E)]
    ok = np.array([np.array_equal(lag[i:i + 23], L) and kind[i + 22] == kd and run[i] == run[i + 22] for i in st]); return st[ok]
se, sc = blocks("esc"), blocks("ctl"); ie, ic = se[:, None] + np.arange(23), sc[:, None] + np.arange(23)
res = np.all(dep[ie][:, :21] < 4, axis=1); ie = ie[res]
rng = np.random.default_rng(0)
def stats(I):
    out = []
    R = run[I[:, 0]]; ur, inv = np.unique(R, return_inverse=True)
    for j in range(23):
        x = ct[I[:, j]]; S = np.bincount(inv, x); N = np.bincount(inv); bs = [S[b].sum() / N[b].sum() for b in (rng.integers(0, len(ur), len(ur)) for _ in range(200))]
        out.append((x.mean(), np.std(bs), *np.percentile(x, [25, 75]), at[I[:, j]].mean(), dep[I[:, j]].mean(), len(x)))
    return np.array(out)
Z = {"lag_tu": 2 * L, "esc": stats(ie), "ctl": stats(ic)}
Lines = [f"MATCHED run-up (escapers resident n0-20..n0): escapes {len(ie)} of {len(se)} complete ({len(ie)/len(se):.1%}); controls {len(ic)}",
         "lag | esc <cos> (se) |tau| depth | ctl <cos> (se) |tau| depth"]
for j in range(23): e, c = Z["esc"][j], Z["ctl"][j]; Lines.append(f"{2*L[j]:+4d} | {e[0]:.3f} ({e[1]:.3f}) {e[4]:5.1f} {e[5]:.2f} | {c[0]:.3f} ({c[1]:.3f}) {c[4]:5.1f} {c[5]:.2f}")
for lo, hi in ((0, 0.05), (0.05, 0.075), (0.075, 0.105), (0.105, 0.13), (0.13, 0.2)):
    me = (rho[ie[:, 0]] >= lo) & (rho[ie[:, 0]] < hi); mc = (rho[ic[:, 0]] >= lo) & (rho[ic[:, 0]] < hi)
    Lines.append(f"rho {lo}-{hi}: escapes {me.sum()}, controls {mc.sum()}; |tau| esc at -40/-20/-10/0: " + " ".join(f"{at[ie[me][:, j]].mean():.1f}" for j in (0, 10, 15, 20)) +
                 " | ctl: " + " ".join(f"{at[ic[mc][:, j]].mean():.1f}" for j in (0, 10, 15, 20)))
open(os.path.join(H, "runup_matched.txt"), "w").write("\n".join(Lines) + "\n"); np.savez(os.path.join(H, "runup_matched.npz"), **Z); print("\n".join(Lines))

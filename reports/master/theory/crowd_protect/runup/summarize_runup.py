#!/usr/bin/env python3
"""Summary of runup_v2.npy (validated-tracker escape run-up) -> runup_v2.txt and runup_v2_compact.npz (per class: lag, mean cos tau, s.e., n) for PRL Fig. 4(e)."""
import numpy as np, os
H = os.path.dirname(os.path.abspath(__file__))
E = np.load(os.path.join(H, "runup_v2.npy"), allow_pickle=True)
kind = E[:, 1].astype(str); lag = E[:, 2].astype(int); ct = E[:, 3].astype(float); at = E[:, 4].astype(float); dep = E[:, 5].astype(float)
asp = E[:, 6].astype(float); rho = E[:, 8].astype(float); fam = E[:, 9].astype(str)
L = []; out = {}
def block(name, m):
    L.append(f"== {name}: escapes {np.sum(m & (kind == 'esc') & (lag == 0))}, controls {np.sum(m & (kind == 'ctl') & (lag == 0))}")
    L.append("lag(t.u.) | escaper <cos tau> (s.e.) <|tau|> depth | control <cos tau> (s.e.) <|tau|> depth")
    rows = []
    for l in sorted(set(lag)):
        r = [2 * l]
        for kd in ("esc", "ctl"):
            s = m & (kind == kd) & (lag == l); n = s.sum()
            r += [ct[s].mean(), ct[s].std() / np.sqrt(max(n, 1)), at[s].mean(), dep[s].mean(), n]
        rows.append(r)
        L.append(f"{2*l:+4d} | {r[1]:.3f} ({r[2]:.3f}) {r[3]:5.1f} {r[4]:.2f} | {r[6]:.3f} ({r[7]:.3f}) {r[8]:5.1f} {r[9]:.2f}")
    out[name] = np.array(rows)
el = (asp >= 1.4) & (fam != "circle")
block("elongated aspect >= 1.4", el)
for lo, hi in ((0, 0.05), (0.05, 0.075), (0.075, 0.105), (0.105, 0.13), (0.13, 0.2)):
    block(f"elongated, rho {lo}-{hi}", el & (rho >= lo) & (rho < hi))
block("circles", fam == "circle")
open(os.path.join(H, "runup_v2.txt"), "w").write("\n".join(L) + "\n")
np.savez(os.path.join(H, "runup_v2_compact.npz"), **{k.replace(" ", "_").replace(">=", "ge").replace(",", ""): v for k, v in out.items()})
print("\n".join(L[:30]))

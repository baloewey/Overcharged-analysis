#!/usr/bin/env python3
"""Fig. S3 v3: replot of master/theory/ejection/tilted_structures.txt, one-constant rows only, rescaled to K = 44 kBT (x 44/32.5; the one-constant
relaxed energy is linear in K). Anisotropic panel dropped (K1 != K3 withdrawn).
17 Dec 2026: legend uses the pair position x_p (NOTATION.md). Run: reports/figstyle/run.sh tilted_structures_v3.py (house scale 1.3)."""
import re, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
T = "/home/baloewe/Physics/Overcharged/reports/master/theory/ejection/tilted_structures.txt"
OUT = "/home/baloewe/Physics/Overcharged/reports/paper/prl/figs/v3/si/tilted_structures.png"
S = 44.0 / 32.5
fig, ax = plt.subplots(figsize=(5.4, 3.9))
for l in open(T):
    if not l.startswith("one-constant"): continue
    s = float(re.search(r"s = ([\d.]+) R", l).group(1))
    seg = l.split("Delta E = E_B - E_A =")[1].split("kBT")[0]
    t, e = np.array([[float(x) for x in p.split(":")] for p in seg.split()]).T
    ax.plot(t, e * S, "o-", label=f"bulk pair at $x_p={{\\pm}}{s:.2f}R$")
ax.axhline(0, color="k", lw=0.6)
ax.set_xlabel(r"imposed uniform tilt $\tau$ (deg)"); ax.set_ylabel(r"$E_B-E_A$ ($k_BT$)")
ax.set_title(r"One-constant elasticity, $K=44\,k_BT$, $k=6$", fontsize=10)
ax.set_xticks([0, 15, 30, 45, 60, 75, 90]); ax.set_ylim(-440, -260)
ax.legend(fontsize=7, loc="lower left", labelspacing=0.3)   # labelspacing: the x_p subscript made the legend touch the tau = 30 point
fig.tight_layout(); fig.savefig(OUT, dpi=150)

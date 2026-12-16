#!/usr/bin/env python3
"""Fig. S7 v3: replot of master/theory/energetics/tiltlaw.txt (output of tiltlaw.py; same three panels) with the coherent-frame tilt
(tiltlaw_coherent.npy, frames with C > 0.9) added to (a). Coherent points shown only where >= 5% of frames are coherent."""
import re, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
E = "/home/baloewe/Physics/Overcharged/reports/master/theory/energetics"
OUT = "/home/baloewe/Physics/Overcharged/reports/paper/prl/figs/v3/si/fig_tiltlaw.png"
G = {}
for l in open(f"{E}/tiltlaw.txt"):
    m = re.match(r"\s*(\d+)\s+([\d.]+)\s*\|\s*(\d+)\s*\|\s*([\d.]+)±([\d.]+)\s*\((\d+)\)\s*\|\s*([-+\d.]+)±[\d.]+\s*\|\s*([\d.]+)\s*/\s*([\d.]+)\s*±\s*([\d.]+)\s*\|\s*\S+\s*\|\s*([\d.]+)", l)
    if m:
        k, lam = int(m.group(1)), float(m.group(2))
        G[(k, lam)] = dict(nw=float(m.group(4)), n=int(m.group(6)), mean=float(m.group(9)), se=float(m.group(10)), C=float(m.group(11)))
CO = np.load(f"{E}/tiltlaw_coherent.npy", allow_pickle=True).item()
fig, ax = plt.subplots(1, 3, figsize=(14, 4)); lx = np.linspace(1.0, 6.5, 200)
ax[0].plot(lx, np.degrees(np.arccos(1 / lx)), "k-", label="arccos(1/λ)")
for kk, mk, col in ((4, "s", "#1f5fa8"), (6, "o", "#c2452d"), (8, "^", "#2a7a3b")):
    ks = sorted(l for (k_, l) in G if k_ == kk)
    ax[0].errorbar(ks, [G[(kk, l)]["mean"] for l in ks], [G[(kk, l)]["se"] for l in ks], fmt=mk + "--", color=col, mfc="white", ms=5, capsize=2, alpha=0.55, lw=0.9)
    kc = [l for l in ks if (kk, l) in CO and CO[(kk, l)]["fcoh"] >= 0.05]
    ax[0].errorbar(kc, [CO[(kk, l)]["coh"] for l in kc], [CO[(kk, l)]["coh_se"] for l in kc], fmt=mk + "-", color=col, ms=6, capsize=3, label=f"MPCD k = {kk}")
    ax[1].plot(ks, [G[(kk, l)]["nw"] - (2 * kk - 2) for l in ks], mk + "-", color=col, label=f"k = {kk}")
    ax[2].plot(ks, [G[(kk, l)]["C"] for l in ks], mk + "-", color=col, label=f"k = {kk}")
from matplotlib.lines import Line2D
h, lb = ax[0].get_legend_handles_labels()
h += [Line2D([], [], color="0.4", marker="o", ls="-", ms=6), Line2D([], [], color="0.4", marker="o", mfc="white", ls="--", ms=5, alpha=0.55)]
lb += ["coherent frames (C > 0.9)", "all frames"]
ax[0].legend(h, lb, frameon=False, fontsize=7.5, loc="lower right"); ax[0].set_ylim(-2, 88)
ax[0].set_xlabel("flow-alignment parameter λ"); ax[0].set_ylabel("mean wall-defect tilt |τ| (deg)"); ax[0].set_title("(a) tilt vs λ", fontsize=10)
ax[1].set_xlabel("flow-alignment parameter λ"); ax[1].set_ylabel("wall +½ count minus 2k−2"); ax[1].set_title("(b) wall layer: 0 = full overcharged ring", fontsize=10); ax[1].axhline(0, color="0.7", lw=0.8); ax[1].legend(frameon=False, fontsize=8)
ax[2].set_xlabel("flow-alignment parameter λ"); ax[2].set_ylabel("tilt coherence |⟨exp(iτ)⟩|"); ax[2].set_title("(c) common tilt of the wall layer", fontsize=10); ax[2].legend(frameon=False, fontsize=8)
for a_ in ax: [a_.spines[s_].set_visible(False) for s_ in ("top", "right")]
fig.suptitle("Active circles across λ (area 2500, ζ = 0.07, no imposed flow)", fontsize=10); fig.tight_layout(); fig.savefig(OUT, dpi=200)

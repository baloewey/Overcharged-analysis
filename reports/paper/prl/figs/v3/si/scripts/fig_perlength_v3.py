#!/usr/bin/env python3
"""Fig. S28 v3: plotting part of master/theory/energetics/perlength.py (REPLOT path) on the rebuilt 10-seed perlength.npy (2250 runs),
with the wall defect density rho = 2k/P instead of q = k/P (bins: rho ~ 0.04, 0.06, 0.09, 0.12, 0.14 = 2x the old q bins), and the channel from
channel/channel_bulk_series.{txt,npy} (W = 40, L = 192, m = 3-12) instead of the hard-coded q = 0.031 point: (a, b) m = 6 (rho = 0.0625, 4 runs) at 'channel';
(c) the whole series against rho."""
import re, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
T = "/home/baloewe/Physics/Overcharged/reports/master/theory"; OUT = "/home/baloewe/Physics/Overcharged/reports/paper/prl/figs/v3/si/fig_perlength.png"
A = [tuple(a) for a in np.load(T + "/energetics/perlength.npy", allow_pickle=True)]       # family, aspect, Req, P, k, wall +1/2, Q_b
print("runs", len(A))
CS = np.load(T + "/channel/channel_bulk_series.npy")                                        # m, rho, Q_b/P, s.e., runs
rows = [l.split("|") for l in open(T + "/channel/channel_bulk_series.txt") if l.startswith("channel")]
qb6 = np.array([float(r[5]) for r in rows if int(r[1]) == 6 and int(r[2]) == 192 and int(r[3]) == 40])   # bulk charge, m = 6
CH_RHO, CH_QB, CH_QBE = CS[CS[:, 0] == 6][0][1:4]; CH_F, CH_FE = qb6.mean() / 12, qb6.std(ddof=1) / np.sqrt(len(qb6)) / 12
print("channel m6", CH_RHO, CH_QB, CH_QBE, CH_F, CH_FE, len(qb6))
rbins = [(0.0, 0.05, "ρ ≈ 0.04"), (0.05, 0.074, "ρ ≈ 0.06"), (0.074, 0.104, "ρ ≈ 0.09"), (0.104, 0.13, "ρ ≈ 0.12"), (0.13, 1, "ρ ≈ 0.14")]
rcol = [matplotlib.colormaps["viridis"](v) for v in (0.0, 0.25, 0.5, 0.72, 0.9)]
def ri(r): return next(i for i, (lo, hi, _) in enumerate(rbins) if lo <= r < hi)
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2)); off = {"circle": 0.0, "ellipse": -0.012, "oval": 0.012}; XC = 2.85
for fam, mk in (("circle", "*"), ("ellipse", "o"), ("oval", "s")):
    S = [a for a in A if a[0] == fam]
    rho = np.array([2 * a[4] / a[3] for a in S]); c = [rcol[ri(v)] for v in rho]; asp = np.array([a[1] for a in S]) + off[fam]
    ax[0].scatter(asp, [a[6] / a[3] for a in S], s=10 if mk != "*" else 24, marker=mk, c=c, alpha=0.6, lw=0)
    ax[1].scatter(asp, [a[6] / a[4] for a in S], s=10 if mk != "*" else 24, marker=mk, c=c, alpha=0.6, lw=0)
    ax[2].scatter(rho, [a[6] / a[3] for a in S], s=10 if mk != "*" else 24, marker=mk, c=["0.6" if a[1] < 1.3 else "k" for a in S], alpha=0.5, lw=0)
cc = rcol[ri(CH_RHO)]
ax[0].errorbar([XC], [CH_QB], yerr=[CH_QBE], fmt="D", ms=8, color=cc, mec="k", capsize=3)
ax[1].errorbar([XC], [CH_F], yerr=[CH_FE], fmt="D", ms=8, color=cc, mec="k", capsize=3)
ax[2].errorbar(CS[:, 1], CS[:, 2], yerr=CS[:, 3], fmt="D", ms=6, color="w", mec="#c2452d", ecolor="#c2452d", capsize=2, zorder=5)
ax[2].plot(CS[:, 1], CS[:, 2], "-", color="#c2452d", lw=0.8, zorder=4)
for a_ in ax[:2]:
    a_.axvline(2.68, color="0.7", lw=0.8, ls=":"); a_.set_xticks([1.0, 1.4, 1.8, 2.2, 2.6 - 0.1, XC]); a_.set_xticklabels(["1.0", "1.4", "1.8", "2.2", "2.5", "channel"]); a_.set_xlim(0.92, 3.0); a_.set_xlabel("aspect ratio")
h = [Line2D([], [], marker="o", ls="", color=rcol[i], label=lab) for i, (_, _, lab) in enumerate(rbins)]
h += [Line2D([], [], marker=m, ls="", color="0.4", label=l) for m, l in (("*", "circle"), ("o", "ellipse"), ("s", "oval"))]
h += [Line2D([], [], marker="D", ls="", color=rcol[1], mec="k", label="channel, ρ = 0.0625")]
fig.legend(handles=h, fontsize=8, frameon=False, ncol=9, loc="lower center", bbox_to_anchor=(0.5, 0.0))
ax[0].set_ylabel("bulk charge per unit wall length"); ax[1].set_ylabel("released fraction $Q_b/k$")
ax[2].set_xlabel("wall defect density ρ = 2k/P"); ax[2].set_ylabel("bulk charge per unit wall length"); ax[2].set_xlim(0.024, 0.156)
ax[2].legend(handles=[Line2D([], [], marker="o", ls="", color="k", label="aspect ≥ 1.3"), Line2D([], [], marker="o", ls="", color="0.6", label="aspect < 1.3"),
                      Line2D([], [], marker="D", ls="-", lw=0.8, color="#c2452d", mfc="w", label="channel, m = 3–12")], fontsize=7, frameon=False, loc="upper right")
for i, t in enumerate(("(a) rises with elongation, then saturates", "(b) fraction of the imposed charge in the bulk", "(c) the plateau is set by ρ")):
    ax[i].set_title(t, fontsize=9)
for a_ in ax: [a_.spines[s_].set_visible(False) for s_ in ("top", "right")]
fig.tight_layout(rect=(0, 0.06, 1, 1)); fig.savefig(OUT, dpi=200)

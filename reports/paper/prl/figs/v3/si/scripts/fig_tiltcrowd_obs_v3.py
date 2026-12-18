#!/usr/bin/env python3
"""SI fig_tiltcrowd_obs v3: copy of reports/tilt_report/report_figs.py 'Fig. 1: the observation' (source of theory_report/figs/fig_tiltcrowd_obs, identical PNG),
unchanged except notation (NOTATION.md): wall-defect spacing a -> ell_s. Output -> reports/paper/prl/figs/v3/si/fig_tiltcrowd_obs.png (+pdf via figstyle).
Run: reports/figstyle/run.sh reports/paper/prl/figs/v3/si/scripts/fig_tiltcrowd_obs_v3.py"""
import os, re, csv, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); T = "/home/baloewe/Physics/Overcharged/reports/master/theory"; F = "/home/baloewe/Physics/Overcharged/reports/paper/prl/figs/v3/si"; LA = 22.21
RED, BLUE, GREEN, GREY = "#c2452d", "#1f5fa8", "#2e7d3c", "0.5"
def save(fig, name): fig.tight_layout(); fig.savefig(os.path.join(F, name + ".png"), dpi=200); plt.close(fig)
def clean(ax): [ax.spines[s].set_visible(False) for s in ("top", "right")]
def logx(ax, ticks=(5, 7, 10, 15, 20, 30, 50)):
    ax.set_xscale("log"); ax.set_xticks(ticks); ax.set_xticklabels([str(t) for t in ticks]); ax.minorticks_off()
def rows(fn, prefix):
    return [[c.strip() for c in l.split("|")] for l in open(fn) if l.startswith(prefix)]

# ---------- data ----------
A = np.load(f"{T}/tiltcrowd/tilt_crowding_runs.npz"); ak, aR, arho, atc, ata = A["k"], A["R"], A["rho"], A["tilt_coh"], A["tilt_all"]; aa = 2 * np.pi * aR / (2 * ak - 2)
P = np.load(f"{T}/tiltcrowd/passive_runs.npz")
S = np.load(f"{T}/tiltcrowd/shape_tilt_10s.npz", allow_pickle=True)
DFm = rows(f"{T}/tiltcrowd/defect_flow_main10.txt", "rho")
WSm = rows(f"{T}/tiltcrowd/wallshear_main10.txt", "rho")

# ---------- Fig. 1: the observation ----------
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
pts = {}
for k_, R_, t_ in zip(ak, aR, atc):
    if np.isfinite(t_): pts.setdefault((k_, round(R_, 2)), []).append(t_)
for (k_, R_), v in pts.items():
    ax[0].errorbar(2 * np.pi * R_ / (2 * k_ - 2), np.mean(v), np.std(v, ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0, fmt="o", ms=3.5, color=plt.cm.plasma(min((R_ / LA - 0.8) / 1.5, 1) * 0.8), capsize=1.5)
ax[0].axhline(60, color="k", ls="--", lw=0.8); ax[0].text(48, 61, r"arccos$(1/\lambda)$", ha="right", fontsize=8)
logx(ax[0]); ax[0].set_xlabel(r"wall-defect spacing $\ell_s=2\pi R/(2k-2)$ (cells)"); ax[0].set_ylabel("tilt of the coherent wall layer (deg)")
ax[0].set_title("(a) Active circles, 10 seeds (colour: R/$\\ell_a$ 0.8 → 2.2)", fontsize=10)
trip, idx, fam, asp = S["trip"], S["run_idx"], S["fam"], S["asp"]
for lab, m, col, mk in (("circles (shape sweep)", fam == "circle", "k", "o"), ("ellipses, aspect ≥ 1.5", (fam == "ellipse") & (asp >= 1.5), RED, "s"), ("Cassini ovals, aspect ≥ 1.5", (fam == "oval") & (asp >= 1.5), BLUE, "^")):
    xs, ys = [], []
    for i in np.flatnonzero(m):
        t_ = trip[idx == i]
        if len(t_) > 500: xs.append(np.median(t_[:, 0])); ys.append(np.degrees(np.median(t_[:, 2])))
    ax[1].plot(xs, ys, mk, color=col, ms=3.5, alpha=0.7, label=lab)
ax[1].axhline(60, color="k", ls="--", lw=0.8); logx(ax[1]); ax[1].set_xlabel(r"local site spacing $\ell_s$, run median (cells)"); ax[1].set_ylabel("local tilt (deg, run median)")
ax[1].set_title("(b) Elongated cavities (10 seeds)", fontsize=10); ax[1].legend(fontsize=8, frameon=False)
for Aamp, mk, lab in ((0.01, "s", "passive, imposed vortex 0.01"), (0.03, "D", "passive, imposed vortex 0.03")):
    m = (P["A"] == Aamp) & np.isfinite(P["tilt"]); ax[2].plot(P["a"][m], P["tilt"][m], mk, color=BLUE if Aamp == 0.01 else GREEN, ms=5, label=lab)
m31 = np.abs(aR - 31.83) < 0.05
for k_ in sorted(set(ak[m31])):
    pass
act = {}
for r in rows(f"{T}/tiltcrowd/bulk_spiral.txt", " ") + rows(f"{T}/tiltcrowd/bulk_spiral.txt", "1") + rows(f"{T}/tiltcrowd/bulk_spiral.txt", "2"):
    try: act[int(r[0])] = (float(r[2]), float(r[3]))
    except Exception: pass
ka = sorted(act); ax[2].plot([act[k][0] for k in ka], [act[k][1] for k in ka], "o-", color=RED, ms=4, label="active, same R (10 seeds; k = 16, 20: 3)")
ax[2].axhline(60, color="k", ls="--", lw=0.8); logx(ax[2]); ax[2].set_xlabel("wall-defect spacing (cells)"); ax[2].set_ylabel("tilt of the coherent wall layer (deg)")
ax[2].set_title("(c) Passive layers drop too (R = 1.43 $\\ell_a$)", fontsize=10); ax[2].legend(fontsize=8, frameon=False)
for a_ in ax: clean(a_)
save(fig, "fig_tiltcrowd_obs")

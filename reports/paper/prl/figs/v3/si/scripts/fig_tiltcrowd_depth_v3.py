#!/usr/bin/env python3
"""Fig. S9 v3: copy of reports/tilt_report/report_figs.py 'Fig. 5: depth' (source of fig_tiltcrowd_depth), panels (a)-(b) only.
Panel (c) (tilt - arccos(1/lambda) vs d sqrt(s), 'the correction term can only be >= 0') plotted the withdrawn boundary-layer ansatz: dropped.
Panel (b): same data and fits, relabelled as an empirical ordering at chi_HI = 0.5 (no 'proportional to d/l_E')."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
T = "/home/baloewe/Physics/Overcharged/reports/master/theory"; RED, BLUE = "#c2452d", "#1f5fa8"
OUT = "/home/baloewe/Physics/Overcharged/reports/paper/prl/figs/v3/si/fig_tiltcrowd_depth.png"
def clean(ax): [ax.spines[s].set_visible(False) for s in ("top", "right")]
def logx(ax, ticks=(5, 7, 10, 15, 20, 30, 50)):
    ax.set_xscale("log"); ax.set_xticks(ticks); ax.set_xticklabels([str(t) for t in ticks]); ax.minorticks_off()
def rows(fn, prefix): return [[c.strip() for c in l.split("|")] for l in open(fn) if l.startswith(prefix)]
P = np.load(f"{T}/tiltcrowd/passive_runs.npz")
DFm = rows(f"{T}/tiltcrowd/defect_flow_main10.txt", "rho"); WSm = rows(f"{T}/tiltcrowd/wallshear_main10.txt", "rho")
da = np.array([float(r[2]) for r in DFm]); dT = np.array([float(r[6]) for r in DFm])
fig, ax = plt.subplots(1, 2, figsize=(10.4, 4.3))
dd = np.array([float(r[3]) for r in DFm]); ws = {r[0]: float(r[5]) + float(r[6]) for r in WSm}; ds = np.array([ws.get(r[0], np.nan) for r in DFm])
ok = np.isfinite(dT) & np.isfinite(ds)
ax[0].plot(da, dd, "o", color=RED, ms=2.5, alpha=0.5, label="active"); ax[0].plot(P["a"], P["d"], "D", color=BLUE, ms=4.5, label="passive")
logx(ax[0]); ax[0].set_xlabel("wall-defect spacing (cells)"); ax[0].set_ylabel("core depth d below the wall (cells)"); ax[0].set_title("(a) Crowded cores sit closer to the wall", fontsize=10); ax[0].legend(fontsize=8, frameon=False)
for lab, x, y, c, mk in (("active", dd[ok] * np.sqrt(ds[ok]), dT[ok], RED, "o"), ("passive", P["d"] * np.sqrt(P["s"]), P["tilt"], BLUE, "D")):
    cf = np.polyfit(x, y, 1); ax[1].plot(x, y, mk, color=c, ms=3 if lab == "active" else 4.5, alpha=0.5 if lab == "active" else 1, label=f"{lab}: tilt = {cf[1]:.0f} + {cf[0]:.0f}" + r" $d\sqrt{\dot\gamma_w}$")
    xx = np.linspace(x.min(), x.max(), 10); ax[1].plot(xx, np.polyval(cf, xx), color=c, lw=1)
    print(lab, cf, len(x))
ax[1].axhline(60, color="k", ls="--", lw=0.8); ax[1].set_xlabel(r"$d\sqrt{\dot\gamma_w}$ (core depth × √wall shear rate)"); ax[1].set_ylabel("tilt (deg)")
ax[1].set_title(r"(b) Empirical ordering at $\chi=0.5$", fontsize=10); ax[1].legend(fontsize=8, frameon=False, loc="lower right")
for a_ in ax: clean(a_)
fig.tight_layout(); fig.savefig(OUT, dpi=200)

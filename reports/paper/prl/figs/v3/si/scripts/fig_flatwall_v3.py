# Fig. S6 v3: copy of reports/theory_report/fig_flatwall.py, panel (a) only (panel (b) plotted the withdrawn boundary-layer ansatz, Eq. s_tiltcorr).
import json, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
R = [r for r in json.load(open("/home/baloewe/Physics/Overcharged/reports/master/theory/shear_tilt/flatwall_scan.json")) if "tilt" in r]
fig, ax0 = plt.subplots(figsize=(4.6, 3.4)); cm = plt.get_cmap("viridis")
ss = sorted(set(r["s"] for r in R if r["a_s"] == 20 and r["H"] == 30))
for i, s in enumerate(ss):
    rr = sorted([r for r in R if r["s"] == s and r["a_s"] == 20 and r["H"] == 30], key=lambda r: r["lam"])
    ax0.plot([r["lam"] for r in rr], [r["tilt"] for r in rr], "o-", ms=3, color=cm(i / (len(ss) - 1)), label=f"$\\dot\\gamma={s:g}$")
l = np.linspace(1.02, 4.2, 200); ax0.plot(l, np.degrees(np.arccos(1 / l)), "k--", lw=1, label=r"$\arccos(1/\lambda)$")
ax0.set_xlabel(r"$\lambda$"); ax0.set_ylabel("tilt (deg)"); ax0.legend(fontsize=6.5, frameon=False); ax0.set_title("flat wall: tilt vs flow alignment", fontsize=9)
fig.tight_layout(); fig.savefig("/home/baloewe/Physics/Overcharged/reports/paper/prl/figs/v3/si/fig_flatwall.png", dpi=200)

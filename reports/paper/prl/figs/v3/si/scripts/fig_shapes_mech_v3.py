#!/usr/bin/env python3
"""Fig. S13 v3: from reports/theory_report/make_figs.py shapes(). (a) now uses the validated (predictive, Hungarian) tracker:
crowd_protect/exchange/shape_esc2.csv (probability that a wall +1/2 is deeper than 6 cells 20 t.u. later), joined to shapes/shape_runs.csv
(10 seeds, 2250 runs); mean over k and seeds at each aspect. (b) wall counts per frame, no tracking; since 17 Dec 2026 from interval_coupling_cond_10s.pkl (all 10 seeds; old 3-seed PNG in figs/cand/fig_shapes_mech_3seeds.png).
(c) (escape clustering, old nearest-neighbour chain avalanche_events.pkl) dropped: no validated-tracker equivalent exists."""
import csv, pickle, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
S = "/home/baloewe/Physics/Overcharged/reports/master/theory"; C1, C3 = "#1f5fa8", "#3a8a4f"
OUT = "/home/baloewe/Physics/Overcharged/reports/paper/prl/figs/v3/si/fig_shapes_mech.png"
man = {r["run"]: r for r in csv.DictReader(open(S + "/shapes/shape_runs.csv"))}
esc = {r["run"]: float(r["p_esc"]) for r in csv.DictReader(open(S + "/crowd_protect/exchange/shape_esc2.csv")) if r["p_esc"]}
fig, ax = plt.subplots(1, 2, figsize=(9, 4.2)); cols = {1.0: C1, 1.5: "#d08a1e", 2.0: C3}
for R in (1.0, 1.5, 2.0):
    for fam, ls in (("ellipse", "-"), ("oval", "--")):
        sel = [r for r in man.values() if r["family"] in (fam, "circle") and float(r["Req_la"]) == R and r["run"] in esc]
        asp = sorted(set(round(float(r["aspect"]), 2) for r in sel))
        g = [np.mean([esc[r["run"]] for r in sel if round(float(r["aspect"]), 2) == a]) for a in asp]
        ax[0].plot(asp, g, ls, marker="o", ms=3, color=cols[R], label=f"$R_\\mathrm{{eq}}={R}\\,\\ell_a$" if fam == "ellipse" else None)
        print(R, fam, len(sel), np.round(g, 4))
ax[0].set_xlabel("aspect ratio"); ax[0].set_ylabel("escape probability per wall $+\\frac{1}{2}$ per 20 t.u.", fontsize=9); ax[0].set_title("(a) Escape probability (validated tracker)", fontsize=9)
hh = ax[0].get_legend_handles_labels()[0] + [Line2D([], [], color="0.4", ls="-", label="ellipses"), Line2D([], [], color="0.4", ls="--", label="ovals")]
ax[0].legend(handles=hh, fontsize=7, frameon=False, loc="lower right")
D = pickle.load(open(S + "/shapes/interval_coupling_cond_10s.pkl", "rb"))   # 10 seeds (17 Dec 2026; was interval_coupling_cond.pkl, s01-s03)
bins = [(0, 0.5), (0.5, 0.7), (0.7, 0.85), (0.85, 1.01)]; xc = [0.25, 0.6, 0.775, 0.93]
for key, mk, lab in (("RE", "o-", "elongated"), ("RC", "s--", "circle-like")):
    for R in (1.0, 1.5, 2.0):
        RS = [r for r in D[key] if "error" not in r and len(r["NW"]) > 10 and float(man[r["rel"]]["Req_la"]) == R]
        co = np.concatenate([r["CO"] for r in RS]); vac = np.concatenate([(2 * r["k"] - 2) - r["NW"] for r in RS])
        print(key, R, len(RS), "runs");
        y = [np.nanmean(vac[(co >= a) & (co < b)]) if ((co >= a) & (co < b)).sum() > 30 else np.nan for a, b in bins]
        print("   vac by coherence bin", np.round(y, 2))
        ax[1].plot(xc, y, mk, ms=3.5, color=cols[R], label=f"{lab}" if R == 2.0 else None, mfc="white" if key == "RC" else cols[R])
ax[1].set_xlabel("tilt coherence in a 100 t.u. interval"); ax[1].set_ylabel("vacancies"); ax[1].legend(fontsize=7, frameon=False)
ax[1].set_title("(b) transient coherence does not refill", fontsize=9)
fig.tight_layout(); fig.savefig(OUT, dpi=200)

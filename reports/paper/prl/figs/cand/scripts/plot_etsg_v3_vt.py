#!/usr/bin/env python3
"""Candidate SI fig_etsg_shapes with escapes re-selected by the VALIDATED tracker (2026-12-17). Copy of figs/v3/si/scripts/plot_etsg_v3.py; changes:
data = reports/master/theory/energetics/etsg_shapes_vt_cos.npy (cos tau, up to 10 depleting escapes per run, lags -20..+2) for panel (a) and
etsg_shapes_vt_E_s01-03.npy + etsg_shapes_vt_E_s04-10.npy (Frank energies, K = 44, up to 3 escapes per run, escaper lags -20/-5/0, control -20/0) for (b), (c);
only lags with finite values are drawn; seed set from env SEEDS ("3" = s01-s03, default "10" = s01-s10); summary of the SI quantities appended.
-> figs/cand/fig_etsg_shapes_vt[_3s].png and scripts/etsg_shapes_K44_vt_<SEEDS>s.txt"""
import os, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); EN = "/home/baloewe/Physics/Overcharged/reports/master/theory/energetics/"; NS = os.environ.get("SEEDS", "10")
seeds = {f"s{i:02d}" for i in (range(1, 4) if NS == "3" else range(1, 11))}
def load(fn):
    if not os.path.exists(EN + fn): return None
    a = np.load(EN + fn, allow_pickle=True); return a[np.array([r[0].split("/")[-1] in seeds for r in a])]
a = load("etsg_shapes_vt_cos.npy"); EE = [x for x in (load("etsg_shapes_vt_E_s01-03.npy"), load("etsg_shapes_vt_E_s04-10.npy")) if x is not None and len(x)]
b = np.concatenate(EE) if EE else a[:0]
def cols(a):
    kind = a[:, 1].astype(str); lag = a[:, 2].astype(int); F0, E6, ct, asp, req = (a[:, i].astype(float) for i in (3, 5, 6, 7, 8)); return kind, lag, F0, E6, ct, np.round(asp, 2), np.round(req, 1)
kind, lag, _, _, ct, asp, req = cols(a); kindE, lagE, F0, E6, _, aspE, reqE = cols(b)
ASP = sorted(set(asp)); cmap = plt.get_cmap("viridis")
col = {s: cmap(0.08 + 0.8 * i / (len(ASP) - 1)) for i, s in enumerate(ASP)}
def ms(x): x = x[np.isfinite(x)]; return (x.mean(), x.std() / np.sqrt(len(x)), len(x)) if len(x) else (np.nan, np.nan, 0)
fig, ax = plt.subplots(1, 3, figsize=(13, 4.6)); L = [f"VALIDATED-tracker escapes, seeds {sorted(seeds)[0]}-{sorted(seeds)[-1]}; cos tau from {len(set(a[(kind == 'esc') & (lag == 0), 0]))} runs, "
                                                     f"{int(((kind == 'esc') & (lag == 0)).sum())} events (cap 10/run); energies {int(((kindE == 'esc') & (lagE == 0) & np.isfinite(F0)).sum())} events (cap 3/run)"]
n0 = {s: int(((kind == "esc") & (asp == s) & (lag == 0)).sum()) for s in ASP}
for s in ASP:
    for q, (Y, K_, LG, A_, nm) in enumerate(((ct, kind, lag, asp, "cos tau"), (F0, kindE, lagE, aspE, "F0"), (E6, kindE, lagE, aspE, "E6"))):
        for kd, ls, mk in (("esc", "-", "o"), ("ctl", "--", "s")):
            ls_ = sorted(set(LG[(K_ == kd) & (A_ == s) & np.isfinite(Y)])); st = [ms(Y[(K_ == kd) & (A_ == s) & (LG == l)]) for l in ls_]
            if not ls_: continue
            m = np.array([x[0] for x in st]); e = np.array([x[1] for x in st]); tt = 2 * np.array(ls_)
            ax[q].errorbar(tt, m, e, color=col[s], ls=ls, marker=mk, ms=3.5, lw=1.6 if kd == "esc" else 1, capsize=2, label=(f"aspect {s:g} ({n0[s]})" if s != 1 else f"circle ({n0[s]})") if (kd == "esc" and q == 0) else None)
            L.append(f"aspect {s:4.2f} {kd} {nm:7s}: " + "  ".join(f"{2*l:+d}:{x[0]:+.2f}±{x[1]:.2f}(n{x[2]})" for l, x in zip(ls_, st)))
for q, yl in enumerate(("cos τ", "F₀ (kBT/cell)", "E₆ (kBT)")):
    ax[q].set_xlabel("time relative to departure (t.u.)"); ax[q].set_ylabel(yl)
    ax[q].set_title(("(a) tilt projection (1 = head into the bulk)", "(b) elastic force along the inward normal", "(c) elastic cost of moving 6 cells in")[q], fontsize=10); ax[q].axvline(0, color="0.6", lw=0.8, ls=":")
    for sp_ in ("top", "right"): ax[q].spines[sp_].set_visible(False)
fig.legend(*ax[0].get_legend_handles_labels(), fontsize=8, frameon=False, ncol=6, loc="lower center", title="Solid: escaper, dashed: control (number of escapes)", title_fontsize=8)
fig.tight_layout(rect=(0, 0.13, 1, 1)); fig.savefig("/home/baloewe/Physics/Overcharged/reports/paper/prl/figs/cand/fig_etsg_shapes_vt" + ("_3s" if NS == "3" else "") + ".png", dpi=200)
# SI quantities
L.append("\nSI QUANTITIES (escaper; control); E6 drop = E6(-10 t.u.) - E6(0) and E6(-40) - E6(0); site = E6(esc) - E6(ctl) at -40 t.u. and 0, % of control E6")
for s in ASP:
    g = lambda kd, l, Y: ms(Y[(kindE == kd) & (aspE == s) & (lagE == l)])[0]
    f0 = [g("esc", l, F0) for l in (-20, -5, 0)]; e40, e10, e0 = g("esc", -20, E6), g("esc", -5, E6), g("esc", 0, E6); c40, c0 = g("ctl", -20, E6), g("ctl", 0, E6)
    L.append(f"aspect {s:4.2f}: F0 esc -40/-10/0 {f0[0]:+.1f}/{f0[1]:+.1f}/{f0[2]:+.1f}  ctl -40/0 {g('ctl', -20, F0):+.1f}/{g('ctl', 0, F0):+.1f} | E6 drop -10->0 {e10 - e0:.1f}, -40->0 {e40 - e0:.1f} | "
             f"esc-ctl E6 at -40 {e40 - c40:+.1f} ({100 * (e40 - c40) / c40:+.0f}%), at 0 {e0 - c0:+.1f} | cos tau esc -40 {ms(ct[(kind == 'esc') & (asp == s) & (lag == -20)])[0]:.2f} -> 0 {ms(ct[(kind == 'esc') & (asp == s) & (lag == 0)])[0]:.2f}, ctl {ms(ct[(kind == 'ctl') & (asp == s) & (lag == -20)])[0]:.2f}")
el = asp >= 1.35; elE = aspE >= 1.35
L.append(f"pooled aspect >= 1.4: cos tau esc -40 {ms(ct[(kind == 'esc') & el & (lag == -20)])[0]:.2f}, -20 {ms(ct[(kind == 'esc') & el & (lag == -10)])[0]:.2f}, 0 {ms(ct[(kind == 'esc') & el & (lag == 0)])[0]:.2f}; "
         f"ctl {ms(ct[(kind == 'ctl') & el & (lag == -20)])[0]:.2f}/{ms(ct[(kind == 'ctl') & el & (lag == 0)])[0]:.2f}; F0 esc " + "/".join(f"{ms(F0[(kindE == 'esc') & elE & (lagE == l)])[0]:+.1f}" for l in (-20, -5, 0))
         + f"; ctl {ms(F0[(kindE == 'ctl') & elE & (lagE == -20)])[0]:+.1f}/{ms(F0[(kindE == 'ctl') & elE & (lagE == 0)])[0]:+.1f}")
open(os.path.join(H, f"etsg_shapes_K44_vt_{NS}s.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))

#!/usr/bin/env python3
"""PRL Fig. 4 (beyond circles), full page width. Run: figs/run.sh fig4_shapes.py (defaults = panels as published in main_v3*.tex, docstring updated 2026-12-18).
(a) tilt coherence vs aspect: seed and k medians per (family, aspect, R_eq) from shapes/shape_runs.csv (10 seeds).
(b) [PRL_F4B=D, default] escape probability of a wall +1/2 per 20 t.u. vs aspect, per wall density rho = 2k/P (five levels 0.04-0.14), validated tracker
    (crowd_protect/exchange/shape_esc2.csv), medians over R_eq and seeds (30 runs per point). Older options: vacant fraction.
(c) [PRL_F4C=rho, default] wall law: bulk charge per unit wall length vs rho (energetics/perlength.npy, 10 seeds) with the channel series (channel/channel_bulk_series.npy;
    s.e. over 2-4 runs per m).
(d) transmitted fraction g(d) of the inward component of a +1/2's own jet vs depth (energetics/jetmap_ff12.txt circle + ellipses, jetmap_oval.txt ovals; parsed).
(e) [PRL_F4E_BANDS=1, PRL_F4E_FILE=runup_matched.npz, defaults] run-up: <cos tau> of escapers vs resident controls against time to departure, elongated cavities
    (aspect >= 1.4); escapers and controls both resident in the wall band over the whole window (crowd_protect/runup/summarize_runup_matched.py); error bars:
    bootstrap over runs; bands: 25-75% of single events.
(f) shielding: potential felt by one bulk +1/2 from the measured wall layer (one constant, K = 44 kBT; bulkdyn/shield_wl/maps_*_meas.csv, layer with the
    median leftover range), circle vs aspect-2 ellipse, shared square-root colour scale.
(g) mirror control: wall defects lost relative to the circle vs aspect, +k (wall +1/2; shapes/shape_runs.csv) and -k (wall -1/2; shapes/shape_runs_mirror.csv),
    medians over k, rho, seeds; ellipses only, per R_eq."""
import os, re, json, csv, numpy as np
from collections import defaultdict
from prlstyle import plt, PAGE, RED, BLUE, GREY, DARK, label, save, ROOT
from matplotlib.colors import PowerNorm
from matplotlib.lines import Line2D
import matplotlib

T = ROOT + "/reports/master/theory"

# ---------------- data
rows = list(csv.DictReader(open(T + "/shapes/shape_runs.csv")))
G = defaultdict(lambda: defaultdict(list))
for r in rows:
    G[(r["family"], round(float(r["aspect"]), 2), r["Req_la"][:3])]["coh"].append(float(r["coh"]))
    G[(r["family"], round(float(r["aspect"]), 2), r["Req_la"][:3])]["vac"].append(float(r["vac"]))
RHO = (0.04, 0.06, 0.09, 0.12, 0.14); GR = defaultdict(list)
for r in rows:
    GR[(r["family"], round(float(r["aspect"]), 2), int(np.argmin(np.abs(float(r["rho"]) - np.array(RHO)))))].append(float(r["vac"]) / (2 * int(r["k"]) - 2))

A = [tuple(a) for a in np.load(T + "/energetics/perlength.npy", allow_pickle=True)]   # family, aspect, Req, P, k, nwall, Qb
CH_Q, CH_QB, CH_QBE = 0.031, 0.0132, 0.0004


def gline(tag):
    s = open(T + f"/energetics/jetmap_{tag}.txt").read().split("g(d) = ")[1].splitlines()[0]
    s = s.split(":", 1)[1] if s.startswith("<") else s
    pr = re.findall(r"([\d.]+):([\d.]+)", s.split("^2>:")[-1]); return np.array([[float(a), float(b)] for a, b in pr])


if os.environ.get("PRL_F4E", "v2") == "v2":   # validated tracker re-pick (audit 2026-12-16): crowd_protect/runup/runup_v2.npy (run, kind, lag, cos tau, |tau|, depth, aspect, R_eq, rho, family)
    RU = np.load(T + "/crowd_protect/runup/runup_v2_compact.npz")["elongated_aspect_ge_1.4"]   # rows: t, esc mean, se, |tau|, depth, n, ctl mean, se, |tau|, depth, n
    kind = lag = ct = asp_e = None
else:                                          # old 2 t.u. chain (energetics/etsg_shapes.npy)
    E = np.load(T + "/energetics/etsg_shapes.npy", allow_pickle=True)
    kind = E[:, 1].astype(str); lag = E[:, 2].astype(int); ct = E[:, 6].astype(float); asp_e = np.round(E[:, 7].astype(float), 2)

J = json.load(open(T + "/bulkdyn/shield_wl/layers.json")); A2, B2, R1 = J["A2"], J["B2"], J["R1"]; PIK = np.pi * float(os.environ.get("PRL_K", "44"))   # one constant K = 44 kBT (audit 2026-12-16; was 32.5)


def maps(name):
    a = np.loadtxt(T + f"/bulkdyn/shield_wl/maps_{name}.csv", delimiter=","); out = []
    for l in np.unique(a[:, 0]):
        b = a[a[:, 0] == l]; out.append((b[:, 1], b[:, 2], b[:, 3] * PIK, (b[:, 3] - b[:, 4]) * PIK))
    return out


def median_layer(M, lev):
    r = [np.ptp(vl[lev(x, y) < 0.6]) for x, y, v, vl in M]; return int(np.argsort(r)[len(r) // 2]), np.median(r)


def grid(x, y, v):
    xs, ys = np.unique(x), np.unique(y); Gr = np.full((len(xs), len(ys)), np.nan)
    Gr[np.searchsorted(xs, x), np.searchsorted(ys, y)] = v; return xs, ys, Gr


# ---------------- figure
fig = plt.figure(figsize=(PAGE, 5.0))
gs0 = fig.add_gridspec(2, 1, height_ratios=[1, 1.05], hspace=0.5)
gt = gs0[0].subgridspec(1, 3, wspace=0.45); gb = gs0[1].subgridspec(1, 4, width_ratios=[1, 1, 1.55, 0.75], wspace=0.5)
cols = {"1.0": "#9ecae1", "1.5": "#4a90c2", "2.0": "#08306b"}
ax = fig.add_subplot(gt[0, 0])
for fam, ls, mk in (("ellipse", "-", "o"), ("oval", "--", "s")):
    for req in ("1.0", "1.5", "2.0"):
        ks = sorted(k for k in G if k[0] == fam and k[2] == req)
        xs = [1.0] + [k[1] for k in ks]; ys = [np.nanmedian(G[("circle", 1.0, req)]["coh"])] + [np.nanmedian(G[k]["coh"]) for k in ks]
        ax.plot(xs, ys, ls=ls, marker=mk, ms=2.8, color=cols[req], lw=1.0)
ax.set_xlabel("Aspect ratio"); ax.set_ylabel("Tilt coherence $C$"); ax.set_xticks([1.0, 1.5, 2.0, 2.5]); ax.set_ylim(0.3, 1.0)
h = [Line2D([], [], color=cols[r], lw=1.2, label=fr"$R_\mathrm{{eq}}={r}\,\ell_a$") for r in ("1.0", "1.5", "2.0")]
h += [Line2D([], [], color=DARK, ls="-", marker="o", ms=2.8, label="Ellipse"), Line2D([], [], color=DARK, ls="--", marker="s", ms=2.8, label="Cassini oval")]
ax.legend(handles=h, loc="upper right", fontsize=6, ncol=1, borderaxespad=0.1)
label(ax, "a")
ax = fig.add_subplot(gt[0, 1]); rcol = ("#fdae6b", "#f98c3a", "#e6550d", "#a63603", "#4d1a02")
if os.environ.get("PRL_F4B", "D") == "D":     # option D (user decision 2026-12-16): escape probability per wall defect per 20 t.u. vs aspect, per rho
    # validated predictive tracker (crowd_protect/exchange/shape_esc2.csv, 10 seeds); medians over R_eq and seeds
    E2 = {r["run"]: float(r["p_esc"]) for r in csv.DictReader(open(T + "/crowd_protect/exchange/shape_esc2.csv"))}
    GE = defaultdict(list)
    for r in rows:
        GE[(r["family"], round(float(r["aspect"]), 2), int(np.argmin(np.abs(float(r["rho"]) - np.array(RHO)))))].append(E2[r["run"]])
    for fam, ls, mk in (("ellipse", "-", "o"), ("oval", "--", "s")):
        for i in range(len(RHO)):
            ks = sorted(k for k in GE if k[0] == fam and k[2] == i)
            ys = [np.median(GE[("circle", 1.0, i)])] + [np.median(GE[k]) for k in ks]
            ax.plot([1.0] + [k[1] for k in ks], np.maximum(ys, 5e-4), ls=ls, marker=mk, ms=2.8, color=rcol[i], lw=1.0)
    ax.set_yscale("log"); ax.set_ylim(5e-4, 0.5); ax.set_ylabel(r"Escape probability $p_\mathrm{esc}$")
    ax.set_xlabel("Aspect ratio"); ax.set_xticks([1.0, 1.5, 2.0, 2.5])
    ax.legend(handles=[Line2D([], [], color=rcol[i], lw=1.4, label=f"{r:.2f}") for i, r in enumerate(RHO)], title=r"$\rho=2k/P$", title_fontsize=6,
              loc="lower right", fontsize=6, borderaxespad=0.1, handlelength=1.2, ncol=3, columnspacing=0.8)
else:
    for fam, ls, mk in (("ellipse", "-", "o"), ("oval", "--", "s")):
        for i in range(len(RHO)):
            ks = sorted(k for k in GR if k[0] == fam and k[2] == i)
            ax.plot([1.0] + [k[1] for k in ks], [np.median(GR[("circle", 1.0, i)])] + [np.median(GR[k]) for k in ks], ls=ls, marker=mk, ms=2.8, color=rcol[i], lw=1.0)
    ax.set_xlabel("Aspect ratio"); ax.set_ylabel(r"Vacant fraction $f_\mathrm{vac}$"); ax.set_xticks([1.0, 1.5, 2.0, 2.5]); ax.set_ylim(-0.02, 0.8)
    ax.legend(handles=[Line2D([], [], color=rcol[i], lw=1.4, label=f"{r:.2f}") for i, r in enumerate(RHO)], title=r"$\rho=2k/P$", title_fontsize=6,
              loc="upper left", fontsize=6, borderaxespad=0.1, handlelength=1.2, ncol=3, columnspacing=0.8)
label(ax, "b")

# (c) wall law
ax = fig.add_subplot(gt[0, 2])
q = np.array([a[4] / a[3] for a in A]); qb = np.array([a[6] / a[3] for a in A]); asp = np.array([a[1] for a in A]); fam = np.array([a[0] for a in A])
el = asp >= 1.5
ax.scatter(q[~el], qb[~el], s=5, color="0.75", lw=0, label="Aspect $<1.5$", rasterized=True)
ax.scatter(q[el], qb[el], s=5, color=BLUE, lw=0, alpha=0.8, label="Aspect $\\geq1.5$", rasterized=True)
CAND = os.environ.get("PRL_F4C", "rho") == "rho"     # candidate (user 2026-11-26): x = wall defect density rho = 2k/P, channel series m 3-12 (channel/channel_bulk_series.npy)
if CAND:
    ax.cla(); ax.scatter(2 * q[~el], qb[~el], s=5, color="0.75", lw=0, label="Aspect $<1.5$", rasterized=True)
    ax.scatter(2 * q[el], qb[el], s=5, color=BLUE, lw=0, alpha=0.8, label="Aspect $\\geq1.5$", rasterized=True)
    CS = np.load(T + "/channel/channel_bulk_series.npy")       # m, rho = 2m/L, Q_b/P, s.e., runs
    ax.errorbar(CS[:, 1], CS[:, 2], yerr=np.nan_to_num(CS[:, 3]), fmt="D-", ms=4, lw=0.8, color="k", mfc="w", mec="k", mew=0.8, ecolor="k", capsize=1.5, zorder=5, label="Channel (flat wall)")
    ax.set_xlabel("Wall defect density $\\rho=2k/P$"); ax.set_xlim(0.024, 0.156)
else:
    ax.errorbar([CH_Q], [CH_QB], yerr=[CH_QBE], fmt="D", ms=4.5, color="w", mec="k", mew=0.8, ecolor="k", capsize=2, zorder=5, label="Channel (flat limit)")
    ax.set_xlabel("Winding density $q=k/P$"); ax.set_xlim(0.012, 0.078)
ax.set_ylabel("Bulk charge per length $Q_b/P$")
ax.set_yticks([0.005, 0.01, 0.015])
ax.legend(loc="upper right", fontsize=6, handletextpad=0.2, borderaxespad=0.1); ax.set_ylim(0.0025, 0.0195)
label(ax, "c")

# (d) jet transmission
ax = fig.add_subplot(gb[0, 0]); axd = ax
for tag, col, lab in (("ff12", RED, "Circle + ellipses"), ("oval", BLUE, "Ovals")):
    g = gline(tag); ax.plot(g[:, 0], g[:, 1], "-o", ms=2.8, color=col, label=lab)
ax.axhline(1, color="0.8", lw=0.6); ax.axvspan(0, 4, ymax=0.9, color="0.93", lw=0, zorder=0); ax.axvspan(0, 2, ymax=0.9, color="0.83", lw=0, zorder=0)   # wall band (4 cells, as N_wall) and the 2 cells where wall defects sit (user 2026-12-18)
ax.text(0.4, 0.95, "Wall band", ha="left", va="center", fontsize=6, color="0.35", transform=ax.get_xaxis_transform())   # in the clear strip above the shading (shading stops at 0.9 of the height)
ax.set_xlabel("Depth $d$ (cells)"); ax.set_ylabel("Inward jet transmitted $g(d)$"); ax.set_ylim(0, 1.15); ax.set_xlim(0, 12.5)
ax.legend(loc="lower right", bbox_to_anchor=(1.05, 0.0), fontsize=5.3, handlelength=0.7, handletextpad=0.25, borderaxespad=0.1, frameon=False); label(ax, "d")   # legend shifted right, clear of the wall-band shading

# (e) run-up
ax = fig.add_subplot(gb[0, 1]); axe = ax
if os.environ.get("PRL_F4E_BANDS", "1") == "1":   # candidate (user 2026-12-16): run-bootstrap error bars, 25-75% bands over events, faint single escapes
    B = np.load(T + "/crowd_protect/runup/" + os.environ.get("PRL_F4E_FILE", "runup_matched.npz")); tl = B["lag_tu"]   # runup_matched.npz: escapers resident n0-20..n0 (review 2026-12-17)
    for kd, col, mk, lab, ls_ in (("ctl", GREY, "s", "Resident", "--"), ("esc", RED, "o", "Escaper", "-")):
        Z = B[kd]; ax.fill_between(tl, Z[:, 2], Z[:, 3], color=col, alpha=0.16 if kd == "esc" else 0.22, lw=0, zorder=1)
        ax.errorbar(tl, Z[:, 0], Z[:, 1], color=col, marker=mk, ms=2.0, capsize=0.8, lw=1.0, ls=ls_, label=lab, zorder=4)
    ax.fill_between([], [], [], color="0.6", alpha=0.3, lw=0, label="25--75%")
    ax.set_xlim(-42, 6); ax.set_ylim(-0.12, 1.12); ax.set_yticks([0, 0.4, 0.8])
elif "RU" in globals():
    for c0, col, mk, lab, ls_ in ((1, RED, "o", "Escaper", "-"), (6, GREY, "s", "Resident control", "--")):
        ax.errorbar(RU[:, 0], RU[:, c0], RU[:, c0 + 1], color=col, marker=mk, ms=2.2, capsize=1.0, lw=1.0, ls=ls_, label=lab)
    ax.set_xlim(-42, 6)
else:
    for kd, col, mk, lab in (("esc", RED, "o", "Escaper"), ("ctl", GREY, "s", "Control")):
        sel = (kind == kd) & (asp_e >= 1.4); ls_ = sorted(set(lag[sel]))
        m = [np.nanmean(ct[sel & (lag == l)]) for l in ls_]; e = [np.nanstd(ct[sel & (lag == l)]) / np.sqrt(np.isfinite(ct[sel & (lag == l)]).sum()) for l in ls_]
        ax.errorbar(2 * np.array(ls_), m, e, color=col, marker=mk, ms=2.8, capsize=1.5, lw=1.0, ls="-" if kd == "esc" else "--", label=lab)
ax.axvline(0, color="0.7", lw=0.6, ls=":")
ax.set_xlabel("Time to departure (t.u.)"); ax.set_ylabel(r"Tilt projection $\cos\tau$", labelpad=1)
if os.environ.get("PRL_F4E_BANDS", "1") == "1": ax.legend(loc="upper left", fontsize=5.5, ncol=1, handlelength=1.2, handletextpad=0.3, borderaxespad=0.15, labelspacing=0.25, framealpha=0.0)
else: ax.legend(loc="upper left", fontsize=6)
label(ax, "e")

# (f) shielding maps
Mc, Me = maps("circle_meas"), maps("ellipse_meas")
ic, rc = median_layer(Mc, lambda x, y: np.hypot(x, y) / R1); ie, re_ = median_layer(Me, lambda x, y: np.hypot(x / A2, y / B2))
th = np.linspace(0, 2 * np.pi, 400); VM = 400; norm = PowerNorm(0.5, vmin=0, vmax=VM)
sub = gb[0, 2].subgridspec(2, 1, height_ratios=[1.08 * R1, 1.12 * B2], hspace=0.45); axf = []   # stacked (user 2026-12-18), same scale for both maps
for i, (Mm, k, lay, A_, B_, ttl) in enumerate(((Mc, ic, J["circle_meas"], R1, R1, "Circle"), (Me, ie, J["ellipse_meas"], A2, B2, "Ellipse, aspect 2"))):
    ax = fig.add_subplot(sub[i, 0]); axf.append(ax); x, y, v, _ = Mm[k]; xs, ys, Gr = grid(x, y, v - np.nanmin(v))
    im = ax.pcolormesh(xs, ys, np.minimum(Gr, VM).T, cmap="magma_r", shading="nearest", norm=norm, rasterized=True)
    ax.contour(xs, ys, Gr.T, levels=np.arange(25, VM, 25), colors="w", linewidths=0.3, alpha=0.7)
    ax.plot(A_ * np.cos(th), B_ * np.sin(th), "k-", lw=0.8); z = np.array(lay[k]); ax.plot(z[:, 0], z[:, 1], "o", ms=2.6, color=BLUE, mec="w", mew=0.4)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-A2 * 1.05, A2 * 1.05); ax.set_ylim(-1.12 * B2, 1.12 * B2) if i else ax.set_ylim(-1.08 * R1, 1.08 * R1)
    ax.set_title(f"{ttl}\n{len(lay[k])} wall $+1/2$", fontsize=6, pad=1, linespacing=1.1)
cax = fig.add_axes([0, 0, 1, 1])
def place_f():   # called at the end, after all positions are final: vertical colour bar right of the stacked maps; (f) label level with (d), (e), (g)
    fig.canvas.draw(); DXF = 0.015
    for a_ in axf: q = a_.get_position(); a_.set_position([q.x0 - DXF, q.y0, q.width, q.height])   # (f) moved left (user 2026-12-18)
    fig.canvas.draw(); q0 = axf[0].get_position(); q1 = axf[1].get_position(); bb = [a_.get_window_extent().transformed(fig.transFigure.inverted()) for a_ in axf]
    xr = max(b.x1 for b in bb); yb = min(b.y0 for b in bb); yt = max(b.y1 for b in bb)
    cax.set_position([xr + 0.008, yb + 0.1 * (yt - yb), 0.009, 0.8 * (yt - yb)])
    cb = fig.colorbar(im, cax=cax, orientation="vertical", ticks=[0, 25, 100, 225, 400]); cb.ax.tick_params(labelsize=6, length=2)
    xc = 0.5 * (min(b.x0 for b in bb) + xr + 0.017); yl = axd.xaxis.label.get_window_extent().transformed(fig.transFigure.inverted()).y0   # bottom of the other panels' x-axis labels
    fig.text(xc, yl, "Color: layer potential on\na bulk $+1/2$ ($k_BT$)", ha="center", va="bottom", fontsize=7.5, linespacing=1.1)   # second line level with the x-axis labels   # label below the panel (user 2026-12-18)
    pdd = axd.get_position(); fig.text(min(q0.x0, q1.x0) - 0.005, pdd.y1 + 0.02 * pdd.height, "(f)", fontsize=9, fontweight="bold", va="bottom", ha="right")

# (g) mirror control
GM = defaultdict(lambda: defaultdict(list))
for r in csv.DictReader(open(T + "/shapes/shape_runs_mirror.csv")):
    GM[(r["family"], round(float(r["aspect"]), 2), r["Req_la"][:3])]["vac"].append(float(r["vac"]))
ax = fig.add_subplot(gb[0, 3])
for GG, ls, mf in ((G, "-", None), (GM, ":", "w")):
    for req in ("1.0", "1.5", "2.0"):
        c0 = np.nanmedian(GG[("circle", 1.0, req)]["vac"]); ks = sorted((k for k in GG if k[2] == req and k[0] in ("circle", "ellipse")), key=lambda k: k[1])
        ax.plot([k[1] for k in ks], [np.nanmedian(GG[k]["vac"]) - c0 for k in ks], ls=ls, marker="o", ms=2.4, lw=0.9, color=cols[req], mfc=mf or cols[req])
ax.axhline(0, color="0.8", lw=0.6, zorder=0)
ax.set_xlim(0.95, 2.55); ax.set_xticks([1.0, 1.5, 2.0, 2.5]); ax.set_ylim(-1.2, 6.6); ax.set_yticks([0, 2, 4, 6])
ax.set_xlabel("Aspect ratio"); ax.set_ylabel(r"Wall defects lost, $-\Delta N_\mathrm{wall}$")
ax.legend(handles=[Line2D([], [], color=DARK, ls="-", marker="o", ms=2.4, label=r"$+k$ (wall $+1/2$)"), Line2D([], [], color=DARK, ls=":", marker="o", ms=2.4, mfc="w", label=r"$-k$ (wall $-1/2$)")],
          loc="upper left", fontsize=5.5, borderaxespad=0.1, handlelength=1.6)
label(ax, "g")
# user 2026-12-18: widen (d) and move (e) right
pd, pe = axd.get_position(), axe.get_position(); DX = 0.025
axd.set_position([pd.x0, pd.y0, pd.width + DX, pd.height]); axe.set_position([pe.x0 + 1.2 * DX, pe.y0, pe.width - 0.2 * DX, pe.height]); axe.set_xticks([-40, -20, 0])   # (e) moves right; right edge moves only DX, clear of (f)
place_f()
save(fig, os.environ.get("PRL_F4_OUT", "fig4_shapes"))
print(f"shielding: circle layer {ic} range0.6 {rc:.1f} kBT (n wall {len(J['circle_meas'][ic])}); ellipse layer {ie} range0.6 {re_:.1f} kBT (n wall {len(J['ellipse_meas'][ie])})")

#!/usr/bin/env python3
"""PRL Fig. 1 CANDIDATE (user request 2026-12-16: show an ellipse and a Cassini oval up front). Full page width. Run: figs/run.sh fig1_candidate_shapes.py
Top row (a-d): snapshots at equal area (R_eq = 1.5 l_a) and similar wall defect density rho = 2k/P ~ 0.06, flow vorticity (flow smoothed over 2 cells),
  flow arrows, +1/2 comets (red, dot = head), -1/2 tripods (blue):
  (a) passive circle, k = 6, R = 1.43 l_a (runs/cavity/server_main/main_passive/rho0.06/k06/s01; no flow output: defects only)
  (b) active circle, k = 6 (main sweep runs/cavity/server_main/main_act0.07/rho0.06/k06/s07, R = 1.43 l_a)
  (c) active ellipse, aspect 2, k = 7 (runs/shapes_server/ellipse/eps2.00/Req1.5/k07)
  (d) active Cassini oval, b/a = 1.10 (aspect 2.46, with a neck), k = 7 (runs/shapes_server/oval/ba1.10/Req1.5/k07)
  Wall +1/2 = within 4 cells of the wall; counts printed under each panel.
Bottom: (e) lock schematic (fig1_observation.lock), (f) bulk charge and vacant fraction vs R/l_a (fig1_observation.sweepB)."""
import os, sys, json, numpy as np
from matplotlib.path import Path
from scipy.ndimage import gaussian_filter
from prlstyle import plt, PAGE, RED, BLUE, ROOT, label, save
import fig1_observation as F1
sys.path.insert(0, ROOT + "/reports/master/theory/energetics"); import energetics as En  # noqa
from selfflow import load_flow  # noqa
from edge_criteria import read_with_angle  # noqa
SH = ROOT + "/runs/shapes_server"; 

# frames (user 2026-12-17: bulk defects clearly in the bulk, and show the turbulent bulk, i.e. -1/2 present; scratchpad pick3.py): among flow frames in the
# second half of the runs with the typical wall count (circle: 2k-2 = 10; ellipse/oval: the median 8 of 12) and at least 2 bulk -1/2 (the circle median;
# per-frame means of bulk -1/2: circle 1.8, ellipse 1.0, oval 0.85), the frame whose shallowest bulk defect is deepest
# passive: all 12 +1/2 within 2.3 cells of the wall (frame with the smallest maximum depth, scratchpad pickp.py; s01 t 2238).
# (circle s07 t 5500: 15.0 cells; ellipse s03 t 7700: 5.9; oval s03 t 7900: 5.8). Wall = +1/2 within 4 cells of the wall (dashed line), as in (f).
GREEN = "#1b7837"; ALPHA = 0.5
import matplotlib.patheffects as pe
HALO = [pe.Stroke(linewidth=2.4, foreground="w"), pe.Normal()]
PANELS = [("Passive circle", ROOT + "/runs/cavity/server_main/main_passive/rho0.06/k06/s01", 2238),
          ("Active circle", ROOT + "/runs/cavity/server_main/main_act0.07/rho0.06/k06/s07", 5500),   # main sweep, R = 31.83 = 1.43 l_a
          ("Active ellipse", f"{SH}/ellipse/eps2.00/Req1.5/k07/s03", 7700),
          ("Active Cassini oval", f"{SH}/oval/ba1.10/Req1.5/k07/s03", 7900)]


def snap(ax, run, vm=None, TT=0):
    bc = json.load(open(run + "/input.json"))["BC"][0]; Q = np.array(bc["Q"][:2], float); k = int(round(bc.get("customAnch", 0))) or None
    W = En.wall_polyline(bc)[0]; P = np.sum(np.hypot(*np.diff(np.r_[W, W[:1]], axis=0).T)); pth = Path(W)
    t, fr = read_with_angle(run, Q, 0.0); t = np.array(t); pm = None
    if os.path.exists(run + "/flowfield.dat.gz") or os.path.exists(run + "/flowfield.dat"):
        rows, ft, idx = load_flow(run); tt = ft[-1] if TT == 0 else ft[np.argmin(np.abs(ft - TT))]
        nx, ny = rows[:, 1].astype(int).max() + 1, rows[:, 2].astype(int).max() + 1
        xs, ys = np.arange(nx) + 0.5 - Q[0], np.arange(ny) + 0.5 - Q[1]; XX, YY = np.meshgrid(xs, ys, indexing="ij")
        inside = pth.contains_points(np.c_[XX.ravel(), YY.ravel()]).reshape(XX.shape)
        ii = idx[tt]; U = np.zeros((nx, ny)); V = np.zeros((nx, ny))
        U[rows[ii, 1].astype(int), rows[ii, 2].astype(int)] = rows[ii, 4]; V[rows[ii, 1].astype(int), rows[ii, 2].astype(int)] = rows[ii, 5]
        w8 = gaussian_filter(inside.astype(float), 2.0) + 1e-9; Us = gaussian_filter(np.where(inside, U, 0), 2.0) / w8; Vs = gaussian_filter(np.where(inside, V, 0), 2.0) / w8
        om = np.gradient(Vs, axis=0) - np.gradient(Us, axis=1); om[~inside] = np.nan
        vm = vm or np.nanpercentile(np.abs(om), 97)
        pm = ax.pcolormesh(xs, ys, om.T, cmap="PuOr_r", vmin=-vm, vmax=vm, shading="nearest", rasterized=True, alpha=ALPHA)
        dW = np.min(np.hypot(XX[..., None] - W[None, None, ::8, 0], YY[..., None] - W[None, None, ::8, 1]), axis=-1)
        m = inside[2::4, 2::4] & (dW[2::4, 2::4] > 2)
        ax.quiver(XX[2::4, 2::4][m], YY[2::4, 2::4][m], Us[2::4, 2::4][m], Vs[2::4, 2::4][m], color="0.35", scale=14, width=0.0035, headwidth=3.5, alpha=0.8)
    else:
        tt = t[-1] if TT == 0 else t[int(np.argmin(np.abs(t - TT)))]
    gx = np.arange(W[:, 0].min() - 1, W[:, 0].max() + 1, 0.4); gy = np.arange(W[:, 1].min() - 1, W[:, 1].max() + 1, 0.4); GX, GY = np.meshgrid(gx, gy)
    from scipy.spatial import cKDTree
    Dg = cKDTree(W).query(np.c_[GX.ravel(), GY.ravel()])[0].reshape(GX.shape); Dg[~pth.contains_points(np.c_[GX.ravel(), GY.ravel()]).reshape(GX.shape)] = -1
    ax.contour(GX, GY, Dg, levels=[4.0], colors="k", linewidths=0.6, linestyles=[(0, (2.5, 1.5))], zorder=3)
    f = fr[int(np.argmin(np.abs(t - tt)))]; nwall = 0; nb = [0, 0]
    for x, y, q, a in f:
        dw = np.min(np.hypot(W[:, 0] - x, W[:, 1] - y))
        if q > 0:
            c = RED if dw < 4 else GREEN
            h = a + np.pi; ax.plot([x - 3 * np.cos(h), x], [y - 3 * np.sin(h), y], color=c, lw=1.5, zorder=5, path_effects=[pe.Stroke(linewidth=2.7, foreground="w"), pe.Normal()])
            ax.plot(x, y, "o", ms=3.0, color=c, mec="w", mew=0.6, zorder=6)
            if dw < 4: nwall += 1
            else: nb[0] += 1
        else:
            if dw >= 4: nb[1] += 1      # -1/2 counted as bulk only beyond the 4-cell wall band (review 2026-12-18)
            for j in range(3):
                b = a + 2 * np.pi * j / 3; ax.plot([x, x + 2.0 * np.cos(b)], [y, y + 2.0 * np.sin(b)], color=BLUE, lw=1.2, zorder=7, path_effects=HALO)
    ax.plot(np.r_[W[:, 0], W[0, 0]], np.r_[W[:, 1], W[0, 1]], "k-", lw=1.0)
    ax.set_aspect("equal"); ax.axis("off")
    return pm, vm, W, nwall, nb, P, tt


if __name__ == "__main__":
    fig = plt.figure(figsize=(PAGE, 4.0))
    top = fig.add_gridspec(1, 4, left=0.0, right=1.0, top=0.97, bottom=0.53, width_ratios=[1, 1, 1.5, 1.68], wspace=0.04)
    axs = [fig.add_subplot(top[0, i]) for i in range(4)]; vm = None; pms = []
    hy = 0
    for i, (ax, (ttl, run, T0)) in enumerate(zip(axs, PANELS)):
        pm, vm, W, nw, nb, P, tt = snap(ax, run, vm if i > 1 else None, T0); pms.append(pm)
        k = abs(json.load(open(run + "/input.json"))["BC"][0].get("customAnch", 6))
        hy = max(hy, np.ptp(W[:, 1]) / 2)
        qb = (nb[0] - nb[1]) / 2; ax._ttl = (f"{ttl}, $k={k}$", f"Wall: {nw} $+\\frac{{1}}{{2}}$ ($2k-2={2*k-2}$)\nBulk charge: " + (f"${qb:+g}$" if qb else "0"))
        print(f"{ttl}: k {k} P {P:.0f} rho {2*k/P:.3f} t {tt:.0f} wall+ {nw} bulk+ {nb[0]} bulk- {nb[1]}")
    for ax in axs:
        x0, x1 = ax.dataLim.x0, ax.dataLim.x1; ax.set_xlim(x0 - 1, x1 + 1); ax.set_ylim(-hy - 1.5, hy + 1.5)
    fig.canvas.draw()
    for i, ax in enumerate(axs):
        bb = ax.get_position(); xc = 0.5 * (bb.x0 + bb.x1)
        fig.text(xc + 0.012, 0.975, ax._ttl[0], ha="center", va="top", fontsize=6.8); fig.text(xc, 0.585, ax._ttl[1], ha="center", va="top", fontsize=6.2, linespacing=1.15)
        fig.text(bb.x0 + 0.005, 0.985, f"({'abcd'[i]})", ha="left", va="top", fontsize=8, fontweight="bold")
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], color=RED, marker="o", ms=3, mec="w", mew=0.4, lw=1.5, label="Wall $+\\frac{1}{2}$"), Line2D([], [], color=GREEN, marker="o", ms=3, mec="w", mew=0.4, lw=1.5, label="Bulk $+\\frac{1}{2}$"),
          Line2D([], [], color=BLUE, marker="1", ms=5, lw=0, label="$-\\frac{1}{2}$"), Line2D([], [], color="k", lw=0.6, ls=(0, (2.5, 1.5)), label="4 cells from wall")]
    fig.legend(handles=hs, loc="center left", bbox_to_anchor=(0.03, 0.462), ncol=2, fontsize=6, frameon=False, handlelength=1.6, columnspacing=1.0, labelspacing=0.3)
    cax = fig.add_axes([0.45, 0.47, 0.30, 0.012]); cb = fig.colorbar([p for p in pms if p is not None][-1], cax=cax, orientation="horizontal")
    cb.set_label("Flow vorticity (1/t.u.)", fontsize=6.5, labelpad=1); cb.ax.tick_params(labelsize=6)
    bot = fig.add_gridspec(2, 2, left=0.0, right=0.99, top=0.37, bottom=0.085, width_ratios=[0.75, 1.6], hspace=0.12, wspace=0.22)
    axl = fig.add_subplot(bot[:, 0]); F1.lock(axl); label(axl, "e", x=0.05, y=1.02)
    S = F1.sweepB(); cols = plt.cm.viridis(np.linspace(0, 0.92, 9))
    aq = fig.add_subplot(bot[0, 1]); aw = fig.add_subplot(bot[1, 1], sharex=aq)
    for k, c in zip(range(2, 11), cols):
        s = S[S[:, 0] == k]; s = s[np.argsort(s[:, 1])]
        aq.errorbar(s[:, 1], s[:, 2], s[:, 3], fmt="o-", ms=2.0, lw=0.8, capsize=1, color=c, label=f"{k}")
        aw.errorbar(s[:, 1], s[:, 4], s[:, 5], fmt="o-", ms=2.0, lw=0.8, capsize=1, color=c)
    for a_ in (aq, aw): a_.axvspan(0.8, 2.2, color="0.92", lw=0, zorder=0)
    aq.axhline(1, color="0.4", lw=0.6, ls="--"); aw.axhline(0, color="0.4", lw=0.6, ls="--")
    aq.set_ylim(0.0, 4.4); aq.set_yticks([0, 1, 2, 3, 4]); aq.set_ylabel("Bulk charge\n$Q_b$", labelpad=2, fontsize=7, linespacing=1.0); plt.setp(aq.get_xticklabels(), visible=False)
    aw.set_ylim(-1.08, 0.45); aw.set_ylabel("Vacant\nfraction", labelpad=2, fontsize=7, linespacing=1.0)
    aw.set_xlabel("Circle radius $R/\\ell_a$"); aw.set_xlim(0.2, 2.95)
    aq.legend(title="$k$", ncol=9, fontsize=6.3, title_fontsize=6.3, loc="upper center", bbox_to_anchor=(0.5, 1.04), handlelength=1.0, columnspacing=0.8, handletextpad=0.3)
    fig.align_ylabels([aq, aw]); aq.yaxis.set_label_coords(-0.045, 0.5); aw.yaxis.set_label_coords(-0.045, 0.5)
    label(aq, "f", x=-0.13, y=1.02)
    save(fig, os.environ.get("F1_OUT", "fig1_candidate_shapes"))

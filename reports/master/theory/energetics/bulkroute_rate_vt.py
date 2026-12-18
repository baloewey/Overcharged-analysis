#!/usr/bin/env python3
"""Depleting-escape rate per wall +1/2 per 1000 t.u. in the passive-wall runs (activity off within 4 cells; runs/bulkfine) and the active fine-flow runs,
with the validated tracker (energetics_general_vt.events_vt; the count n_dep is taken before the event cap). Window: frames the selection scans (second half of the run,
excluding the first 20 and last 30 frames needed for the residence and departure tests). Replaces the untraced old-chain '0.2-1.0' (2026-12-18).
-> bulkroute_rate_vt.txt"""
import os, sys, glob, json, numpy as np
from multiprocessing import Pool
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import energetics as En  # noqa
import energetics_general_vt as EV  # noqa
R = "/home/baloewe/Physics/Overcharged/runs"
def one(run):
    J, bc, k, t, fr, ev, cnt = EV.events_vt(run, lo=-20, hi=2, cap=None)
    W = En.wall_polyline(bc)[0]; tree = cKDTree(W)
    nw = np.mean([((np.sign(f[:, 2]) > 0) & (tree.query(f[:, :2])[0] < 4)).sum() if len(f) else 0 for f in fr[21:len(fr) - 25]])
    T = t[len(t) - 26] - t[21]   # departures accepted for 21 <= n0 <= nf-26 (events_vt)
    return os.path.relpath(run, R), cnt[1], nw, T, 1000 * cnt[1] / (nw * T)
if __name__ == "__main__":
    runs = sorted(glob.glob(R + "/bulkfine/eps*")) + sorted(glob.glob(R + "/fineflow/eps*")) + sorted(glob.glob(R + "/fineflow2/eps*"))
    with Pool(8) as p: res = p.map(one, runs)
    L = ["run | depleting escapes | mean wall +1/2 | window (t.u.) | rate per wall defect per 1000 t.u."] + [f"{r} | {n} | {w:.2f} | {T:.0f} | {x:.2f}" for r, n, w, T, x in res]
    open(os.path.join(H, "bulkroute_rate_vt.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))

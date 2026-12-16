#!/usr/bin/env python3
"""PRL Fig. 4(e) re-pick with the VALIDATED tracker (audit 2026-12-16; replaces energetics/etsg_shapes.npy for the run-up panel).
Tracks: exchange_count2.tracks (prediction + Hungarian, gate 9 cells, 2-frame gaps; frames every 2 t.u.).
Escape of a wall +1/2: resident (d < 4) for >= 10 consecutive frames (20 t.u.) up to the departure frame n0 (last frame with d < 4), deeper than 6 cells
within 10 frames after n0, and never back below 4 cells during the 10 frames after that.
Control: another wall +1/2 track resident (d < 4) at every frame n0-20 ... n0+10 of the same run (one random control per escape).
Tilt: tau = psi - (outward wall normal at the nearest wall point), the convention of tiltcrowd/tilt_crowding.py (psi = defects.dat angle); reported cos tau.
Lags (frames): -20 ... +2. Runs: shape sweep (runs/shapes_server), all seeds present locally.
-> runup_v2.npy (rows: run, kind, lag, cos tau, |tau| deg, depth, aspect, R_eq, rho, family) and runup_v2.txt"""
import glob, os, sys, numpy as np
from multiprocessing import Pool
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "exchange"))
import exchange_count as X, exchange_count2 as X2  # noqa
from scipy.spatial import cKDTree
import json
ROOT = X.ROOT
LAGS = list(range(-20, 3))

def normals(W):
    t = np.roll(W, -1, 0) - np.roll(W, 1, 0); area = 0.5 * np.sum(W[:, 0] * np.roll(W[:, 1], -1) - np.roll(W[:, 0], -1) * W[:, 1])
    n = np.stack([t[:, 1], -t[:, 0]], 1) if area > 0 else np.stack([-t[:, 1], t[:, 0]], 1)
    return n / np.linalg.norm(n, axis=1)[:, None]

def one(run):
    try:
        J = json.load(open(run + "/input.json")); bc = J["BC"][0]
        kind, Q, dist, Lw, info = X.geometry(run)
        if kind != "cavity": return []
        W, s, P = X.wall_polyline(bc); tree = cKDTree(W); N = normals(W); nang = np.arctan2(N[:, 1], N[:, 0])
        ainv = bc.get("aInv", [1, 1, 1]); fam = "oval" if "cassini" in run.lower() or "oval" in run.lower() else ("circle" if "circle" in run else "ellipse")
        span = W.max(0) - W.min(0); asp = float(max(span) / min(span)); req = float(np.sqrt(abs(0.5 * np.sum(W[:, 0] * np.roll(W[:, 1], -1) - np.roll(W[:, 0], -1) * W[:, 1])) / np.pi) / 22.21)
        rho = info["rho"]
        t, fr = X.read_with_angle(run, Q, 0.5); nf = len(fr)
        T = [tr for tr in X2.tracks(fr, 9.0) if tr["sg"] > 0]
        # per-track arrays keyed by frame
        TR = []
        for tr in T:
            nn = np.array(tr["n"]); xy = np.array(tr["xy"]); d, j = tree.query(xy)
            ang = np.array(tr["ang"]) if "ang" in tr else None
            TR.append(dict(nn=nn, xy=xy, d=d, j=j, ang=ang))
        def angle_at(f, xy):
            z = f[:, 0] + 1j * f[:, 1]; i = int(np.argmin(np.abs(z - (xy[0] + 1j * xy[1])))); return f[i, 3]
        def rec(trk, m, kindtag, lag, out):
            pos = np.flatnonzero(trk["nn"] == m)
            if not len(pos): return
            p = pos[0]; xy = trk["xy"][p]; psi = angle_at(fr[m], xy); jw = trk["j"][p]
            tau = np.angle(np.exp(1j * (psi - nang[jw])))
            out.append((os.path.relpath(run, ROOT), kindtag, lag, float(np.cos(tau)), float(np.degrees(abs(tau))), float(trk["d"][p]), asp, req, rho, fam))
        rng = np.random.default_rng(7); out = []
        res_by_frame = {}
        for ti, trk in enumerate(TR):
            for m, dv in zip(trk["nn"], trk["d"]):
                if dv < 4: res_by_frame.setdefault(int(m), set()).add(ti)
        for ti, trk in enumerate(TR):
            nn, d = trk["nn"], trk["d"]; dm = dict(zip(nn.tolist(), d.tolist()))
            for p in range(len(nn)):
                n0 = int(nn[p])
                if d[p] >= 4: continue
                nxt = dm.get(n0 + 1)
                if nxt is None or nxt < 4: continue          # departure = last resident frame
                if not all(dm.get(n0 - q, 99) < 4 for q in range(10)): continue
                deep = [m for m in range(n0 + 1, n0 + 11) if dm.get(m, 0) > 6]
                if not deep: continue
                m6 = deep[0]
                if any(dm.get(m, 99) < 4 for m in range(m6, m6 + 11)): continue
                if n0 - 20 < 0 or n0 + 10 >= nf: continue
                for lag in LAGS: rec(trk, n0 + lag, "esc", lag, out)
                cand = None
                for m in range(n0 - 20, n0 + 11):
                    sset = res_by_frame.get(m, set()) - {ti}; cand = sset if cand is None else cand & sset
                    if not cand: break
                if cand:
                    c = TR[int(rng.choice(sorted(cand)))]
                    for lag in LAGS: rec(c, n0 + lag, "ctl", lag, out)
        return out
    except Exception as ex:
        return [("ERR " + run + " " + repr(ex),)]

if __name__ == "__main__":
    runs = sorted(os.path.dirname(f) for f in glob.glob(ROOT + "/shapes_server/*/*/*/*/s*/DONE"))
    if len(sys.argv) > 1: runs = runs[: int(sys.argv[1])]
    with Pool(int(os.environ.get("NPROC", 12))) as pool: res = pool.map(one, runs, chunksize=2)
    rows = sum(res, []); errs = [r for r in rows if len(r) == 1]; rows = [r for r in rows if len(r) > 1]
    np.save(os.path.join(H, "runup_v2.npy"), np.array(rows, dtype=object), allow_pickle=True)
    print("runs", len(runs), "rows", len(rows), "errors", len(errs)); [print(e[0]) for e in errs[:5]]

#!/usr/bin/env python3
"""Recheck of selfprop.py (depth-change samples of wall +1/2 that feed restoring.py / fig_restoring; SI Sec. S10 item v) with the VALIDATED tracker (2026-12-17).
Tracks: crowd_protect/exchange/exchange_count2.tracks (prediction + Hungarian, gate 9 cells, up to 2 missed frames) on all frames (2 t.u.), second half, +1/2 only.
Samples as selfprop.py: every 5th frame (10 t.u.); every wall +1/2 (d < 4) on a track; drift = depth change of the SAME track over 10 t.u. (track observed at a + 5; NaN otherwise);
region (|x|/A: tip > 1/2, flank < 1/4); tilt cos tau as selfprop.py. Runs: shape sweep, all 10 seeds (seed stored, so the 3-seed original set can be selected).
-> selfprop_vt_events.npz (depth, cos_tau, region, drift, elong, Req, seed)"""
import csv, glob, json, os, sys
import numpy as np
from multiprocessing import Pool
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "crowd_protect", "exchange"))
import exchange_count as X, exchange_count2 as X2  # noqa
ROOT = X.ROOT; SW = ROOT + "/shapes_server"; STEP = 5
def one(rel):
    run = os.path.join(SW, rel)
    try:
        bc = json.load(open(run + "/input.json"))["BC"][0]; Q = bc["Q"]
        W, s, P = X.wall_polyline(bc); tree = cKDTree(W); A = np.abs(W[:, 0]).max(); Wc = W[:, 0] + 1j * W[:, 1]
        Tn = np.roll(Wc, -1) - np.roll(Wc, 1); Nn = -1j * Tn / np.abs(Tn)
        if np.mean((Nn * np.conj(Wc)).real) < 0: Nn = -Nn
        t, fr = X.read_with_angle(run, np.array(Q[:2], float), 0.5); nf = len(fr)
        rows = []
        for tr in X2.tracks(fr, 9.0):
            if tr["sg"] < 0: continue
            nn = np.array(tr["n"]); xy = np.array(tr["xy"]); d, j = tree.query(xy); idx = dict(zip(nn.tolist(), range(len(nn))))
            for i, n in enumerate(nn):
                if n % STEP or d[i] >= 4 or n + 2 * STEP >= nf: continue
                ib = idx.get(int(n) + STEP); drift = d[ib] - d[i] if ib is not None else np.nan
                f = fr[n]; z = f[:, 0] + 1j * f[:, 1]; q = int(np.argmin(np.abs(z - (xy[i, 0] + 1j * xy[i, 1])))); tau = np.angle(np.exp(1j * (f[q, 3] - np.angle(Nn[j[i]]))))
                reg = 0 if abs(xy[i, 0]) / A > 0.5 else (2 if abs(xy[i, 0]) / A < 0.25 else 1)
                rows.append((d[i], np.cos(tau), reg, drift))
        return rel, np.array(rows).reshape(-1, 4)
    except Exception as ex:
        return rel, repr(ex)
if __name__ == "__main__":
    man = {r["dir"].rsplit("/", 1)[0]: r for r in csv.DictReader(open(SW + "/manifest_shape_sweep.tsv"), delimiter="\t") if r["dir"].endswith("s01")}
    runs = sorted(os.path.relpath(os.path.dirname(f), SW) for f in glob.glob(SW + "/*/*/*/*/s*/DONE"))
    with Pool(int(os.environ.get("NPROC", 12))) as pool: res = pool.map(one, runs, chunksize=2)
    D, C, RG, DR, EL, RQ, SD = [], [], [], [], [], [], []; nerr = 0
    for rel, a in res:
        if isinstance(a, str): nerr += 1; print("ERR", rel, a); continue
        if not len(a): continue
        m = man[rel.rsplit("/", 1)[0]]; D.append(a[:, 0]); C.append(a[:, 1]); RG.append(a[:, 2]); DR.append(a[:, 3])
        EL.append(np.full(len(a), float(m["aspect"]) >= 1.25)); RQ.append(np.full(len(a), float(m["Req_la"]))); SD.append(np.full(len(a), int(rel[-2:])))
    D, C, RG, DR, EL, RQ, SD = map(np.concatenate, (D, C, RG, DR, EL, RQ, SD))
    np.savez_compressed(os.path.join(H, "selfprop_vt_events.npz"), depth=D, cos_tau=C, region=RG, drift=DR, elong=EL.astype(bool), Req=RQ, seed=SD)
    print("runs", len(res), "errors", nerr, "samples", len(D), "finite drift", np.isfinite(DR).sum())

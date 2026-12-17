#!/usr/bin/env python3
"""Exits vs bulk charge and layer crowding with the VALIDATED tracker (2026-12-17; SI Sec. S14 'Second' and 'Third': exit rate relative to the run average
vs dQ = Q_b - run mean, per-defect exit rate vs number of vacancies, total entry flux vs dQ). Recheck of perdef.py (perdef_ff36.txt).
Same definitions as perdef.py (second half loaded, its second half analysed; every frame = 2 t.u.; wall +1/2 < 4 cells; Q_b = charge deeper than 4 cells;
per wall-defect frame EXIT FLAG = its track reaches > 6 within 10 frames and does not return below 4 for 10 more; ENTRY FLAGS per frame = bulk +1/2
(> 6) whose track reaches < 4 within 10 frames and stays <= 4 for 10 more; 'exits per frame' = sum of exit flags / 10, 'entries per frame' = sum of
entry flags, both as perdef.py), but tracks from exchange_count2.tracks (gate 9, up to 2 missed frames bridged) instead of nearest-neighbour chains < 2.5 cells.
Added: deduplicated entry events per frame (each crossing once, turnover.py rule) and per-defect exit rate by vacancies.
Logistic push-model fits are not repeated (tilt/depth are tracker-independent).
Usage: perdef_vt.py TAG RUNDIR [...] -> perdef_vt_<TAG>.npy/.txt"""
import os, sys, numpy as np
from multiprocessing import Pool
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
from turnover_vt import load, depth, crosses  # noqa


def one(run):
    try:
        J, bc, k, t, fr, D, tree, TR, det = load(run); eps = float(bc.get("aInv", [1])[0] or 1); lam = J["species"][0].get("tumble", 2.0)
        N0 = 2 * abs(k) - 2; sg = 1 if k > 0 else -1; nf = len(fr); h = nf // 2
        tid = lambda n, i: det[(n, float(fr[n][i, 0]), float(fr[n][i, 1]))]
        rows, ent = [], []
        for n in range(h, nf - 22):
            f = fr[n]
            if not len(f): continue
            d = D[n]; w = (np.sign(f[:, 2]) == sg) & (d < 4); qb = 0.5 * np.sign(f[d >= 4, 2]).sum(); nw = w.sum()
            for i in np.flatnonzero(w):
                tr = TR[tid(n, i)]; ex = crosses(tr, n, True); dp = depth(tr, n - 1)
                first = ex and dp is not None and dp < 4 and not crosses(tr, n - 1, True)
                rows.append((n, qb, nw, d[i], float(ex), float(first)))
            ne = nd = 0
            for i in np.flatnonzero((np.sign(f[:, 2]) == sg) & (d > 6)):
                tr = TR[tid(n, i)]
                if crosses(tr, n, False):
                    ne += 1; dp = depth(tr, n - 1)
                    if dp is not None and dp > 4 and not crosses(tr, n - 1, False): nd += 1
            ent.append((n, qb, nw, ne, nd))
        return dict(run=run, eps=eps, lam=lam, N0=N0, rows=np.array(rows, float).reshape(-1, 6), ent=np.array(ent, float).reshape(-1, 5))
    except Exception as ex:
        return dict(run=run, err=repr(ex))


if __name__ == "__main__":
    tag = sys.argv[1]; runs = [os.path.abspath(r) for r in sys.argv[2:]]
    with Pool(int(os.environ.get("NPROC", 12))) as pool: res = pool.map(one, runs, chunksize=1)
    np.save(os.path.join(H, f"perdef_vt_{tag}.npy"), np.array(res, dtype=object), allow_pickle=True)
    ok = [r for r in res if "err" not in r and r["eps"] >= 1.3 and len(r["rows"])]
    R = np.concatenate([np.c_[r["rows"], np.full(len(r["rows"]), r["rows"][:, 1].mean()), np.full(len(r["rows"]), r["N0"])] for r in ok])
    qb, nw, d, ex, first, qm, N0 = R[:, 1], R[:, 2], R[:, 3], R[:, 4], R[:, 5], R[:, 6], R[:, 7]; dq = qb - qm
    L = [f"VALIDATED TRACKER: {len(ok)} elongated runs, {len(R)} wall-defect frames, exit flag rate {ex.mean():.4f} (P(exit within 20 t.u.)), exit events {int(first.sum())}",
         "dQ_bulk | n | depth | exit-flag rate | ratio to dQ=0 | exit events per wall-defect frame x 10 | ratio to dQ=0"]
    B = np.arange(-1.75, 1.8, 0.5); tab = []
    for i in range(len(B) - 1):
        m = (dq >= B[i]) & (dq < B[i + 1])
        if m.sum() < 300: continue
        tab.append((0.5 * (B[i] + B[i + 1]), m.sum(), d[m].mean(), ex[m].mean(), 10 * first[m].mean()))
    t0 = min(tab, key=lambda x: abs(x[0]))
    for x in tab: L.append(f"  {x[0]:+5.2f} | {x[1]:6d} | {x[2]:.2f} | {x[3]:.4f} | {x[3] / t0[3]:.2f} | {x[4]:.4f} | {x[4] / t0[4]:.2f}")
    L.append(f"\nrelative to the overall mean flag rate {ex.mean():.4f}: " + ", ".join(f"dQ {x[0]:+.1f}: {x[3] / ex.mean():.2f}x" for x in tab))
    L.append("\nexit-flag rate (per 20 t.u.) by vacancies v = 2k-2 - n_wall: v | frames | flag rate | exit events x 10")
    vac = N0 - nw
    for v in range(0, 8):
        m = vac == v
        if m.sum() >= 300: L.append(f"  {v} | {m.sum():6d} | {ex[m].mean():.4f} | {10 * first[m].mean():.4f}")
    E = np.concatenate([np.c_[r["ent"], np.full(len(r["ent"]), r["ent"][:, 1].mean())] for r in ok]); edq = E[:, 1] - E[:, 5]
    L.append("\nflux balance (per frame, totals): dQ | exits per frame (flags/10) | entries per frame (flags, as perdef.py) | entry events per frame (deduplicated) | exit events per frame | net (flags)")
    for i in range(len(B) - 1):
        m = (dq >= B[i]) & (dq < B[i + 1]); me = (edq >= B[i]) & (edq < B[i + 1])
        if me.sum() < 100: continue
        xf = ex[m].sum() / 10 / me.sum(); xe = first[m].sum() / me.sum(); ef = E[me, 3].sum() / me.sum(); ed = E[me, 4].sum() / me.sum()
        L.append(f"  {0.5 * (B[i] + B[i + 1]):+5.2f} | {xf:.4f} | {ef:.4f} | {ed:.4f} | {xe:.4f} | {xf - ef:+.4f}")
    L.append(f"errors: {[r['err'] for r in res if 'err' in r][:3]}")
    print("\n".join(L)); open(os.path.join(H, f"perdef_vt_{tag}.txt"), "w").write("\n".join(L) + "\n")

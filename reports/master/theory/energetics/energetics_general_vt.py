#!/usr/bin/env python3
"""energetics_general.py with escapes re-selected by the VALIDATED tracker (2026-12-17; SI Sec. S12 'Event sets', Fig. fig:s_etsg).
Old: energetics.events() = nearest-neighbour chain (2.5 cells per 2 t.u.), which misses fast escapes in crowded layers.
New: exchange_count2.tracks (prediction + Hungarian, gate 9 cells, up to 2 missed frames), +1/2 tracks on all frames (2 t.u.), second half.
Escape (as runup_v2.py): departure n0 = last frame with d < 4 (track observed at n0 + 1 with d >= 4); deeper than 6 within 10 frames; not back below 4 cells for the 10 frames
after first reaching 6. DEPLETING filters as energetics.events(): resident (d < 4, track observed) for the 20 frames (40 t.u.) before n0; smoothed wall count (11-frame
running mean) at n0-5 <= 2k-2 (+0.25); no swap (no OTHER track with d < 4 within 4 cells of the departure point during n0+1..n0+10); vacancy persists (smoothed count over
n0+5..n0+25 stays below its n0-5 value - 0.25); 21 <= n0 <= nf-26.
Per event: cos tau at all lags -20..+2 (cheap) for escaper and control; Frank energies (K from FRANK_K1/K3, one constant 44 as the SI) only at ELAGS (env, default -20,-5,0)
for the escaper and at CLAGS (default -20,0) for the control. Control as energetics_general.py (random wall +1/2 in the same frame, > 3 cells from the escaper, |x|/A within 0.15).
At most CAP depleting escapes per run (env CAP, default 10; evenly spaced in time, as the original).
Usage: energetics_general_vt.py TAG RUNDIR [...]  -> etsg_<TAG>.npy (rows as energetics_general.py: run, kind, lag, F0, E2, E6, cos tau, aspect, R_eq, region; NaN energies
at lags without energy; displacements 0, 0.5, 2, 6 cells only) and etsg_<TAG>_counts.npy (run, all validated escapes, depleting escapes, used)
       COUNT_ONLY=1 -> only the counts."""
import json, os, sys
import numpy as np
from multiprocessing import Pool
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "crowd_protect", "exchange"))
import energetics as En  # noqa
import energetics_general as EG  # noqa
_argv = sys.argv; sys.argv = sys.argv[:1]; import exchange_count2 as X2; sys.argv = _argv  # noqa  (exchange_count2 reads a gate from argv[1] at import; tracks() is called with 9.0)
from tipcount import reg  # noqa
bd = En.bd
En.DELTAS = (0, 0.5, 2, 6); I2 = 2                                     # only the displacements that are reported (F0, E2, E6): same energies, 4 instead of 7 minimisations
CAP = int(os.environ.get("CAP", 10)); ELAGS = tuple(int(x) for x in os.environ.get("ELAGS", "-20,-5,0").split(",")); CLAGS = tuple(int(x) for x in os.environ.get("CLAGS", "-20,0").split(","))
ALLLAGS = tuple(range(-20, 3)); COUNT_ONLY = os.environ.get("COUNT_ONLY") == "1"

def events_vt(run, lo=-20, hi=2, cap=None):
    J = json.load(open(run + "/input.json")); bc = J["BC"][0]; Q = bc["Q"]; k = bc["customAnch"]; N0 = 2 * abs(k) - 2; sg = 1
    W, s, P = En.wall_polyline(bc); tree = cKDTree(W)
    t, fr = En.read_with_angle(run, np.array(Q[:2], float), 0.5); nf = len(fr); D = [tree.query(f[:, :2])[0] if len(f) else np.zeros(0) for f in fr]
    nw = np.array([((np.sign(f[:, 2]) == sg) & (D[n] < 4)).sum() if len(f) else 0 for n, f in enumerate(fr)], float); nws = np.convolve(nw, np.ones(11) / 11, mode="same")
    TR = []
    for tr in X2.tracks(fr, 9.0):
        if tr["sg"] != sg: continue
        nn = np.array(tr["n"]); xy = np.array(tr["xy"]); d = tree.query(xy)[0]; TR.append((nn, xy, d))
    wallpos = {}                                                        # frame -> list of (track, xy) with d < 4
    for ti, (nn, xy, d) in enumerate(TR):
        for n, p, dv in zip(nn, xy, d):
            if dv < 4: wallpos.setdefault(int(n), []).append((ti, p))
    n_all = 0; ev = []
    for ti, (nn, xy, d) in enumerate(TR):
        dm = dict(zip(nn.tolist(), d.tolist())); pm = dict(zip(nn.tolist(), xy))
        for p_ in range(len(nn)):
            n0 = int(nn[p_])
            if d[p_] >= 4: continue
            nxt = dm.get(n0 + 1)
            if nxt is None or nxt < 4: continue
            if not all(dm.get(n0 - q, 99) < 4 for q in range(10)): continue
            deep = [m for m in range(n0 + 1, n0 + 11) if dm.get(m, 0) > 6]
            if not deep: continue
            m6 = deep[0]
            if m6 + 10 >= nf or any(dm.get(m, 99) < 4 for m in range(m6, m6 + 11)): continue
            n_all += 1                                                  # a validated escape
            if not (21 <= n0 <= nf - 26): continue
            if not all(dm.get(n0 - q, 99) < 4 for q in range(21)): continue          # resident 40 t.u.
            p0 = pm[n0]
            swap = any(oti != ti and np.hypot(*(pp - p0)) < 4 for m in range(n0 + 1, n0 + 11) for oti, pp in wallpos.get(m, []))
            if not (nws[n0 - 5] <= N0 + 0.25 and not swap and nws[n0 + 5:n0 + 26].max() < nws[n0 - 5] - 0.25): continue
            chain = {m: pm[m] for m in range(n0 + lo, n0 + hi + 1) if m in pm}
            ev.append(dict(n=n0, chain=chain))
    ev.sort(key=lambda e: e["n"]); n_dep = len(ev)
    cap = CAP if cap is None else cap
    if len(ev) > cap: ev = [ev[q] for q in np.linspace(0, len(ev) - 1, cap).astype(int)]
    return J, bc, k, t, fr, ev, (n_all, n_dep)

def one(run):
    try:
        J, bc, k, t, fr, ev, cnt = events_vt(run); rel = os.path.relpath(run, En.ROOT)
        if COUNT_ONLY: return [], (rel,) + cnt + (len(ev),)
        bd.k = k; ainv = bc.get("aInv", [1, 1, 1]); B = float(bc["R"]); A = B * float(ainv[0]) if ainv[0] else B
        E = EG.EllipseAB(A, B); sg = 1; out = []
        W, s, P = En.wall_polyline(bc); tree = cKDTree(W); Amax = np.abs(W[:, 0]).max(); rng = np.random.default_rng(13)
        req = np.sqrt(A * B) / 22.21; asp = A / B
        def pcos(frame, p):
            zs = frame[:, 0] + 1j * frame[:, 1]; i = int(np.argmin(np.abs(zs - (p[0] + 1j * p[1])))); nrm = E.Nn[np.argmin(np.abs(E.W - zs[i]))]
            return np.cos(np.angle(np.exp(1j * (frame[i, 3] - np.angle(nrm)))))
        for e in ev:
            n = e["n"]; chain = e["chain"]; rg = reg(chain[n], A, B)
            for lag in ALLLAGS:
                m = n + lag
                if m not in chain: continue
                f = fr[m]; F0 = E2 = E6 = np.nan
                if lag in ELAGS:
                    L = En.landscape(E, f, chain[m], k)
                    if L is not None: F0, E2, E6 = L["F0"], L["prof"][I2], L["E6"]
                out.append((rel, "esc", lag, F0, E2, E6, pcos(f, chain[m]), asp, req, rg))
                if lag in (-20, -10, -5, 0) or lag in CLAGS:
                    d, j = tree.query(f[:, :2]); res = [jj for jj in np.flatnonzero((np.sign(f[:, 2]) == sg) & (d < 4)) if np.hypot(*(f[jj, :2] - chain[m])) > 3 and abs(abs(f[jj, 0]) - abs(chain[m][0])) / Amax < 0.15]
                    if res:
                        pc = f[rng.choice(res), :2]; F0c = E2c = E6c = np.nan
                        if lag in CLAGS:
                            Lc = En.landscape(E, f, pc, k)
                            if Lc is not None: F0c, E2c, E6c = Lc["F0"], Lc["prof"][I2], Lc["E6"]
                        out.append((rel, "ctl", lag, F0c, E2c, E6c, pcos(f, pc), asp, req, reg(pc, A, B)))
        return out, (rel,) + cnt + (len(ev),)
    except Exception as ex:
        return [("ERR " + run + " " + repr(ex),)], (os.path.relpath(run, En.ROOT), -1, -1, -1)

if __name__ == "__main__":
    tag = sys.argv[1]; runs = [os.path.abspath(r) for r in sys.argv[2:]]
    with Pool(int(os.environ.get("NPROC", 12))) as pool: res = pool.map(one, runs, chunksize=1)
    rows = sum([r[0] for r in res], []); cnts = [r[1] for r in res]; errs = [r for r in rows if len(r) == 1]; rows = [r for r in rows if len(r) > 1]
    np.save(os.path.join(H, f"etsg_{tag}_counts.npy"), np.array(cnts, dtype=object), allow_pickle=True)
    if not COUNT_ONLY: np.save(os.path.join(H, f"etsg_{tag}.npy"), np.array(rows, dtype=object), allow_pickle=True)
    c = np.array([x[1:] for x in cnts], float)
    print("done", tag, "runs", len(runs), "rows", len(rows), "errors", len(errs), "escapes (all validated / depleting / used):", c[c[:, 0] >= 0].sum(0)); [print(e[0]) for e in errs[:5]]

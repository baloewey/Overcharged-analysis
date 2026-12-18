#!/usr/bin/env python3
"""Tumbling-parameter test with the VALIDATED tracker (2026-12-17; SI Sec. S14 'The tumbling-parameter test'; replaces the tracker-dependent columns of
lambda_B.txt (depleting-escape rate) and turnover_B.txt (exits, entries, annihilations)).
Identities from exchange_count2.tracks (prediction + Hungarian, gate 9 cells, up to 2 missed frames; missed frames bridged with the last position) instead of
frame-to-frame nearest-neighbour chains (< 2.5 cells). Definitions otherwise as the originals (frames every 2 t.u.; second half loaded, rates over its second half,
i.e. the last quarter of the run, as in lambda_an.py / turnover.py):
  EXIT (turnover.py): a wall +1/2 (< 4 cells) whose track reaches depth > 6 within 10 frames and does not come back below 4 for 10 more; counted once per crossing.
  ENTRY: a bulk +1/2 (> 6) whose track reaches < 4 within 10 frames and does not go above 4 for 10 more; counted once. Rate per vacancy (2k-2 - <n_wall>).
  ANNIHILATION: a wall +1/2 track ends while a -1/2 track within 3 cells ends in the same or next frame.
  DEPLETING ESCAPE (energetics.events): wall +1/2 at frame n (< 4), out of the band at n+1, deeper than 6 at n+10, resident (< 4) for the 20 frames before n;
  no swap (no other wall +1/2 within 4 cells of the departure site and > 4 from the escaper during n+1..n+10); layer depleted (smoothed wall count before
  <= 2k-2 + 0.25 and below it by > 0.25 over n+5..n+25). Rate per wall defect per 1000 t.u.
Usage: turnover_vt.py TAG RUNDIR [...] -> turnover_vt_<TAG>.txt"""
import os, sys, json, numpy as np
from multiprocessing import Pool
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "crowd_protect", "exchange"))
import energetics as En  # noqa
_argv = sys.argv; sys.argv = sys.argv[:1]
import exchange_count2 as X2  # noqa  (it parses sys.argv[1] as the gate at import)
sys.argv = _argv
from edge_criteria import read_with_angle  # noqa  (path set by energetics)


def load(run):
    """frames (second half, centred), wall tree, tracks with bridged per-frame position/depth, and a detection -> (track, frame) map"""
    J = json.load(open(run + "/input.json")); bc = J["BC"][0]; k = bc["customAnch"]
    W, s, P = En.wall_polyline(bc); tree = cKDTree(W)
    t, fr = read_with_angle(run, np.array(bc["Q"][:2], float), 0.5); t = np.array(t)
    D = [tree.query(f[:, :2])[0] if len(f) else np.zeros(0) for f in fr]
    TR = []; det = {}
    for ti, tr in enumerate(X2.tracks(fr, 9.0)):
        nn = np.array(tr["n"]); xy = np.array(tr["xy"]); n0 = nn[0]; L = nn[-1] - n0 + 1
        full = np.full((L, 2), np.nan); full[nn - n0] = xy
        for i in range(1, L):
            if np.isnan(full[i, 0]): full[i] = full[i - 1]
        d = tree.query(full)[0]; TR.append(dict(sg=tr["sg"], n0=n0, n1=nn[-1], xy=full, d=d))
        for n, p in zip(nn, xy): det[(int(n), float(p[0]), float(p[1]))] = ti
    return J, bc, k, t, fr, D, tree, TR, det


def depth(tr, m): return tr["d"][m - tr["n0"]] if tr["n0"] <= m <= tr["n1"] else None


def crosses(tr, n, out_):
    """turnover.py 'crosses' on a track: reaches > 6 (< 4) within 10 frames, then not < 4 (> 4) for 10 more; the track must persist"""
    for m in range(n + 1, n + 11):
        d = depth(tr, m)
        if d is None: return False
        if (d > 6 if out_ else d < 4):
            for mm in range(m + 1, m + 11):
                dd = depth(tr, mm)
                if dd is None or ((dd < 4) if out_ else (dd > 4)): return False
            return True
    return False


def one(run):
    try:
        J, bc, k, t, fr, D, tree, TR, det = load(run); lam = J["species"][0].get("tumble", 2.0); eps = float(bc.get("aInv", [1])[0] or 1)
        N0 = 2 * abs(k) - 2; sg = 1 if k > 0 else -1; nf = len(fr); h = nf // 2; T = t[-1] - t[h]
        nw = np.array([((np.sign(f[:, 2]) == sg) & (D[n] < 4)).sum() if len(f) else 0 for n, f in enumerate(fr)], float); nws = np.convolve(nw, np.ones(11) / 11, mode="same")
        tid = lambda n, i: det[(n, float(fr[n][i, 0]), float(fr[n][i, 1]))]
        ends = {}
        for ti, tr in enumerate(TR): ends.setdefault(tr["n1"], []).append(ti)
        nex = nen = nan_ = 0
        for n in range(h, nf - 22):
            f = fr[n]
            if not len(f): continue
            for i in np.flatnonzero((np.sign(f[:, 2]) == sg) & (D[n] < 4)):
                tr = TR[tid(n, i)]
                if crosses(tr, n, True):
                    dp = depth(tr, n - 1)
                    if dp is not None and dp < 4 and not crosses(tr, n - 1, True): nex += 1
                elif tr["n1"] == n:
                    z = tr["xy"][-1]
                    if any(TR[j]["sg"] == -sg and np.hypot(*(TR[j]["xy"][-1] - z)) < 3 for m in (n, n + 1) for j in ends.get(m, [])): nan_ += 1
            for i in np.flatnonzero((np.sign(f[:, 2]) == sg) & (D[n] > 6)):
                tr = TR[tid(n, i)]
                if crosses(tr, n, False):
                    dp = depth(tr, n - 1)
                    if dp is not None and dp > 4 and not crosses(tr, n - 1, False): nen += 1
        # depleting escapes (energetics.events with tracks), counted in the same window as lambda_an.py
        ndep = 0
        for n in range(max(21, h), nf - 26):
            f = fr[n]
            if not len(f): continue
            for i in np.flatnonzero((np.sign(f[:, 2]) == sg) & (D[n] < 4)):
                tr = TR[tid(n, i)]; d1 = depth(tr, n + 1); d10 = depth(tr, n + 10)
                if d1 is None or d1 < 4 or d10 is None or d10 <= 6: continue
                if tr["n0"] > n - 20 or any(depth(tr, m) > 4 for m in range(n - 20, n)): continue
                p = f[i, :2]; cur = tr["xy"][n + 10 - tr["n0"]]
                swap = any(len(fr[m]) and ((np.sign(fr[m][:, 2]) == sg) & (D[m] < 4) & (np.hypot(*(fr[m][:, :2] - p).T) < 4) & (np.hypot(*(fr[m][:, :2] - cur).T) > 4)).any() for m in range(n + 1, n + 11))
                if nws[n - 5] <= N0 + 0.25 and not swap and nws[n + 5:n + 26].max() < nws[n - 5] - 0.25: ndep += 1
        nm = nw[h:].mean(); vac = max(N0 - nm, 1e-9)
        T1 = t[nf - 23] - t[h]; T2 = t[nf - 27] - t[max(21, h)]   # review 2026-12-18: rates over the frames the loops actually scan (was t[-1] - t[h])
        return dict(run=run, lam=lam, eps=eps, nm=nm, nex=nex, nen=nen, nan=nan_, ndep=ndep, kex=1000 * nex / (nm * T1), kan=1000 * nan_ / (nm * T1), ken=1000 * nen / (vac * T1),
                    kdep=1000 * ndep / (nm * T2), N0=N0)
    except Exception as ex:
        return dict(run=run, err=repr(ex))


if __name__ == "__main__":
    tag = sys.argv[1]; runs = [os.path.abspath(r) for r in sys.argv[2:]]
    with Pool(min(int(os.environ.get("NPROC", 12)), len(runs))) as pool: res = pool.map(one, runs, chunksize=1)
    ok = [r for r in res if "err" not in r]
    L = ["VALIDATED TRACKER (exchange_count2.tracks, gate 9). Per run: run | lambda eps | <n_wall> | exits entries annih depleting | k_exit k_annih (per wall defect /1000 t.u.) | k_entry (per vacancy) | depleting rate (per wall defect /1000 t.u.)"]
    for r in ok: L.append(f"  {os.path.relpath(r['run'], '/home/baloewe/Physics/Overcharged/runs'):30s} | {r['lam']:3.1f} {r['eps']:3.1f} | {r['nm']:5.2f} | {r['nex']} {r['nen']} {r['nan']} {r['ndep']} | {r['kex']:.2f} {r['kan']:.2f} | {r['ken']:.2f} | {r['kdep']:.3f}")
    L.append("\nGROUPED: lambda eps | runs | <n_wall> | exits entries annih. depleting (totals) | k_exit k_annih (mean over runs) | k_entry (per vacancy) | depleting rate mean ± s.e. (events) | n* = N0 k_en/(k_ex + k_an + k_en)")
    for key in sorted(set((r["lam"], r["eps"]) for r in ok)):
        S = [r for r in ok if (r["lam"], r["eps"]) == key]; m = lambda c: np.mean([r[c] for r in S]); tot = lambda c: sum(r[c] for r in S)
        se = np.std([r["kdep"] for r in S]) / np.sqrt(max(len(S) - 1, 1)); N0 = S[0]["N0"]; den = m("kex") + m("kan") + m("ken")
        L.append(f"  λ {key[0]:3.1f} ε {key[1]:3.1f} | {len(S)} | {m('nm'):5.2f} | {tot('nex')} {tot('nen')} {tot('nan')} {tot('ndep')} | {m('kex'):.2f} {m('kan'):.2f} | {m('ken'):.2f} | "
                 f"{m('kdep'):.3f}±{se:.3f} ({tot('ndep')} ev) | {N0 * m('ken') / den if den > 0 else np.nan:.2f}")
    L.append(f"errors: {[r['err'] for r in res if 'err' in r][:3]}")
    print("\n".join(L)); open(os.path.join(H, f"turnover_vt_{tag}.txt"), "w").write("\n".join(L) + "\n")

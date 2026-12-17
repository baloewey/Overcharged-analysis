#!/usr/bin/env python3
"""Recheck of avalanche.py (cascade test, SI Sec. S10 item iv) with the VALIDATED tracker (2026-12-17; author-approved recheck of old-tracker results).
Tracks: crowd_protect/exchange/exchange_count2.tracks (prediction + Hungarian, gate 9 cells, up to 2 missed frames), all frames (2 t.u.), second half, +1/2 only.
Runs: shape sweep, all 10 seeds (results reported for s01-s03 = the original run set, and for s01-s10). Metadata from manifest_shape_sweep.tsv (s04-s10: s01 sibling).
Two escape definitions:
  O (original definition, new tracks): a wall +1/2 (d < 4) at a sample frame (every 5th frame = 10 t.u., as the original) whose TRACK is deeper than 6 cells 20 t.u. later
    (depth at the last observed frame <= a + 10, track must reach a + 10); repeated detections merged as in avalanche.py (same site within 4 cells, within 20 t.u.).
  V (validated escape, as runup_v2.py / exchange_count2): resident d < 4 for >= 10 frames up to departure n0 (last d < 4 frame), deeper than 6 within 10 frames,
    not back below 4 for the 10 frames after. Event time = n0.
Then the same three tests as avalanche.py: (1) temporal pair correlation g(lag), (2) arclength separation of close-in-time pairs vs far-in-time pairs, (3b) after a tip
escape. (3) hazard vs vacancies for definition V (wall defect at a sample frame whose track departs within the next 10 frames).
-> avalanche_vt.txt, avalanche_vt_events.pkl"""
import csv, glob, json, os, pickle, sys
import numpy as np
from multiprocessing import Pool
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "crowd_protect", "exchange"))
import exchange_count as X, exchange_count2 as X2  # noqa
ROOT = X.ROOT; SW = ROOT + "/shapes_server"; STEP = 5

def one(rel):
    run = os.path.join(SW, rel)
    try:
        bc = json.load(open(run + "/input.json"))["BC"][0]; k = bc["customAnch"]; Q = bc["Q"]
        W, s, P = X.wall_polyline(bc); tree = cKDTree(W); A = np.abs(W[:, 0]).max()
        t, fr = X.read_with_angle(run, np.array(Q[:2], float), 0.5); t = np.array(t); nf = len(fr)
        T = [tr for tr in X2.tracks(fr, 9.0) if tr["sg"] > 0]
        TR = []
        for tr in T:
            nn = np.array(tr["n"]); xy = np.array(tr["xy"]); d, j = tree.query(xy); TR.append((nn, xy, d, j, dict(zip(nn.tolist(), range(len(nn))))))
        # wall counts per frame (tracking-free)
        nwall = np.zeros(nf, int)
        for n, f in enumerate(fr):
            if len(f):
                p = f[f[:, 2] > 0]
                if len(p): nwall[n] = int((tree.query(p[:, :2])[0] < 4).sum())
        samples = list(range(0, nf - 2 * STEP, STEP))
        # --- definition O
        rawO = []
        for nn, xy, d, j, idx in TR:
            for a in samples:
                ia = idx.get(a)
                if ia is None or d[ia] >= 4 or nn[-1] < a + 2 * STEP: continue
                ib = np.searchsorted(nn, a + 2 * STEP, side="right") - 1
                if d[ib] > 6: rawO.append((t[a], s[j[ia]], abs(xy[ia, 0]) / A))
        evO = []
        for te, se, xe in sorted(rawO):
            hit = False
            for m in range(len(evO) - 1, max(len(evO) - 7, -1), -1):
                if te - evO[m][0] <= 20 and min(abs(se - evO[m][1]), P - abs(se - evO[m][1])) < 4: evO[m] = (te, se, xe); hit = True; break
            if not hit: evO.append((te, se, xe))
        # --- definition V
        evV = []; depart = {}                                     # depart[(track, n0)]
        for ti, (nn, xy, d, j, idx) in enumerate(TR):
            dm = dict(zip(nn.tolist(), d.tolist()))
            for p in range(len(nn)):
                n0 = int(nn[p])
                if d[p] >= 4: continue
                nxt = dm.get(n0 + 1)
                if nxt is None or nxt < 4: continue
                if not all(dm.get(n0 - q, 99) < 4 for q in range(10)): continue
                deep = [m for m in range(n0 + 1, n0 + 11) if dm.get(m, 0) > 6]
                if not deep: continue
                m6 = deep[0]
                if m6 + 10 >= nf or any(dm.get(m, 99) < 4 for m in range(m6, m6 + 11)): continue
                evV.append((t[n0], s[j[p]], abs(xy[p, 0]) / A)); depart.setdefault(ti, []).append(n0)
        hz = []
        for a in samples:
            ne = 0
            for ti, lst in depart.items():
                if any(a <= n0 < a + 10 for n0 in lst):
                    nn, xy, d, j, idx = TR[ti]; ia = idx.get(a)
                    if ia is not None and d[ia] < 4: ne += 1
            hz.append((2 * k - 2 - nwall[a], nwall[a], ne))
        return dict(rel=rel, k=k, P=P, T0=t[0], T1=t[samples[-1]], T1V=t[max(nf - 22, 0)], evO=np.array(evO).reshape(-1, 3), evV=np.array(evV).reshape(-1, 3), hz=np.array(hz))
    except Exception as ex:
        return dict(rel=rel, error=repr(ex))

LAGS = [(10, 30), (30, 60), (60, 100), (100, 200), (200, 500), (500, 1000), (1000, 2000)]
def clustering(RS, key, T1key):
    obs = np.zeros(len(LAGS)); exp = np.zeros(len(LAGS))
    for r in RS:
        tt = np.sort(r[key][:, 0]); n = len(tt); T1 = r[T1key]; T = T1 - r["T0"]
        if n < 2: continue
        rate = n / T
        for b, (l1, l2) in enumerate(LAGS):
            dt = tt[None, :] - tt[:, None]; obs[b] += ((dt >= l1) & (dt < l2)).sum()
            exp[b] += rate * np.sum(np.clip(np.minimum(tt + l2, T1) - np.minimum(tt + l1, T1), 0, None))
    return obs, exp
SB = [(0, 0.5), (0.5, 1.5), (1.5, 2.5), (2.5, 3.5), (3.5, 99)]
def spatial(RS, key):
    near = np.zeros(len(SB)); far = np.zeros(len(SB))
    for r in RS:
        e = r[key]
        if len(e) < 2: continue
        sp = r["P"] / (2 * r["k"] - 2); dt = e[None, :, 0] - e[:, None, 0]; ds = np.abs(e[None, :, 1] - e[:, None, 1]); ds = np.minimum(ds, r["P"] - ds) / sp
        for b, (a1, a2) in enumerate(SB):
            m = (ds >= a1) & (ds < a2); near[b] += (m & (dt > 0) & (dt < 100)).sum(); far[b] += (m & (dt >= 500) & (dt < 2000)).sum()
    return near / max(near.sum(), 1), far / max(far.sum(), 1), near.sum()
def hazard(RS):
    within = {}
    for r in RS:
        h = r["hz"]; h = h[h[:, 1] > 0]
        if len(h) < 50 or h[:, 2].sum() == 0: continue
        pm = h[:, 2].sum() / h[:, 1].sum(); nvm = np.mean(h[:, 0])
        for nv, nw, ne in h:
            dv = int(np.clip(np.round(nv - nvm), -3, 3)); within.setdefault(dv, [0, 0]); within[dv][0] += ne; within[dv][1] += nw * pm
    return within
def tipx(RS, key, T1key):
    o = e_ = 0.0
    for r in RS:
        ev = r[key]; tip = ev[:, 2] > 0.5; nt = ev[~tip, 0]; T1 = r[T1key]; rate = len(nt) / (T1 - r["T0"])
        for te in ev[tip, 0]: o += ((nt > te) & (nt <= te + 100)).sum(); e_ += rate * max(min(te + 100, T1) - te, 0)
    return o, e_

if __name__ == "__main__":
    man = {r["dir"].rsplit("/", 1)[0]: r for r in csv.DictReader(open(SW + "/manifest_shape_sweep.tsv"), delimiter="\t") if r["dir"].endswith("s01")}
    runs = sorted(os.path.relpath(os.path.dirname(f), SW) for f in glob.glob(SW + "/*/*/*/*/s*/DONE"))
    if len(sys.argv) > 1: runs = runs[: int(sys.argv[1])]
    with Pool(int(os.environ.get("NPROC", 12))) as pool: res = pool.map(one, runs, chunksize=2)
    pickle.dump(res, open(os.path.join(H, "avalanche_vt_events.pkl"), "wb"))
    errs = [r for r in res if "error" in r]; res = [r for r in res if "error" not in r]; L = []
    def say(x): print(x, flush=True); L.append(x)
    say(f"avalanche_vt: {len(res)} runs ({len(errs)} errors{'; e.g. ' + errs[0]['error'] if errs else ''}); validated tracker (gate 9), frames 2 t.u.")
    for r in res:
        m = man[r["rel"].rsplit("/", 1)[0]]; r["el"] = float(m["aspect"]) >= 1.25; r["R"] = float(m["Req_la"]); r["seed"] = int(r["rel"][-2:])
    for seedset, sname in (((1, 2, 3), "SEEDS s01-s03 (original run set)"), (tuple(range(1, 11)), "SEEDS s01-s10")):
        RR = [r for r in res if r["seed"] in seedset]
        groups = [("circle-like (aspect <= 1.22)", lambda r: not r["el"]), ("elongated (aspect >= 1.25)", lambda r: r["el"])] + \
                 [(f"{'elongated' if e else 'circle-like'} R_eq {R}", (lambda e, R: lambda r: r["el"] == e and r["R"] == R)(e, R)) for e in (False, True) for R in (1.0, 1.5, 2.0)]
        for key, T1key, dname in (("evO", "T1", "definition O (original: wall now, deeper than 6 cells 20 t.u. later; merged)"), ("evV", "T1V", "definition V (validated escape, runup_v2)")):
            say(f"\n===== {sname}, {dname} =====")
            say("(1) TEMPORAL CLUSTERING: g(lag) = observed / Poisson-expected later escapes (1 = independent)")
            for name, sel in groups:
                RS = [r for r in RR if sel(r)]; obs, exp = clustering(RS, key, T1key); nev = sum(len(r[key]) for r in RS)
                say(f"  {name:32s} ({len(RS)} runs, {nev} escapes): " + "  ".join(f"{l1}-{l2}: {o / e:.2f}" for (l1, l2), o, e in zip(LAGS, obs, np.maximum(exp, 1e-9))))
            say("(2) SPATIAL: separation (site spacings) of pairs with lag < 100 t.u. vs lag 500-2000: near/far = ratio")
            for name, sel in groups:
                RS = [r for r in RR if sel(r)]; near, far, n = spatial(RS, key)
                say(f"  {name:32s} (n {int(n)}): " + "  ".join(f"{a1}-{a2 if a2 < 99 else 'inf'}: {x / max(y, 1e-9):.2f}" for (a1, a2), x, y in zip(SB, near, far)))
            say("(3b) after a TIP escape (|x|/A > 0.5): non-tip escapes in the next 100 t.u. / Poisson (elongated)")
            for R in (1.0, 1.5, 2.0, None):
                RS = [r for r in RR if r["el"] and (R is None or r["R"] == R)]; o, e_ = tipx(RS, key, T1key)
                say(f"  R_eq {R if R else 'all'}: {o / max(e_, 1e-9):.2f} (obs {int(o)}, exp {e_:.0f})")
        say(f"\n(3) HAZARD within-run (definition V), {sname}: n_v - run mean -> p / run-mean p")
        for name, sel in groups[:2]:
            within = hazard([r for r in RR if sel(r)])
            say(f"  {name:32s}: " + "  ".join(f"{dv:+d}: {a / b:.2f}" for dv, (a, b) in sorted(within.items()) if b > 20))
    open(os.path.join(H, "avalanche_vt.txt"), "w").write("\n".join(L) + "\n")

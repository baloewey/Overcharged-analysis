#!/usr/bin/env python3
"""Wall -1/2 traffic in the mirror shape sweep, recheck with the VALIDATED tracker (2026-12-17; SI Sec. S13, Table tab:mirror_rho, last three columns).
Same definitions as pair_events.py (second half, every frame = 2 t.u.; wall band depth < 4; stays = consecutive in-band frames >= 5 frames (10 t.u.);
entry 'arrive' (track deeper than 6 before the stay) / 'excursion_in' (came from 4-6 only) / 'born' (track starts in the band); exit 'depart' (later deeper
than 6) / 'excursion_out' / 'die' (track ends in the band) / 'annih' (a +1/2 track also ends within 3 cells in the same or next frame); events at the
smoothed excess n in -3..4 only, events within 5 frames of either end skipped; stays include truncated ones), but tracks from exchange_count2.tracks
(prediction + Hungarian, gate 9 cells, both signs, up to 2 missed frames; missed frames bridged with the last depth) instead of mutual nearest neighbours < 3 cells.
Runs: all 10 seeds of runs/shapes_mirror (metadata: manifest_shape_mirror.tsv for s01-s03; s04-s10 from the s01 sibling).
Summary as pair_summary.txt (header 'Wall -1/2 traffic'), for s01-s03 and for s01-s10. -> pair_events_vt.pkl, pair_summary_vt.txt"""
import csv, glob, json, os, sys, pickle
import numpy as np
from multiprocessing import Pool
from scipy.spatial import cKDTree
from scipy.ndimage import median_filter
ROOT = "/home/baloewe/Physics/Overcharged/runs"; sys.path.insert(0, ROOT + "/cavity")
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "crowd_protect", "exchange"))
from edge_criteria import read_with_angle  # noqa
from wall_fourier import wall_polyline  # noqa
import exchange_count2 as X2  # noqa
SW = ROOT + "/shapes_mirror"; NMIN = 5; NS = range(-3, 5)


def one(run):
    try:
        bc = json.load(open(run + "/input.json"))["BC"][0]; k = bc["customAnch"]; Q = bc["Q"]
        W, s, P = wall_polyline(bc); tree = cKDTree(W)
        t, fr = read_with_angle(run, np.array(Q[:2], float), 0.5); dt = float(np.median(np.diff(t))); nf = len(fr)
        M = [f[f[:, 2] < 0, :2] for f in fr]
        N = np.array([np.sum(tree.query(m)[0] < 4) if len(m) else 0 for m in M])
        n = np.round(median_filter(N.astype(float), 11, mode="nearest")).astype(int) - 2 * abs(k)
        occ = {v: float(np.sum(n == v)) * dt for v in NS}
        TT = X2.tracks(fr, 9.0); TM = [tr for tr in TT if tr["sg"] < 0]; pend = {}
        for tr in TT:
            if tr["sg"] > 0: pend.setdefault(tr["n"][-1], []).append(tr["xy"][-1])
        ev = {(typ, v): 0 for typ in ("arrive", "born", "excursion_in", "depart", "die", "annih", "excursion_out") for v in NS}
        stays = []
        for tr in TM:
            nn = np.array(tr["n"]); xy = np.array(tr["xy"]); d0 = tree.query(xy)[0]
            dep = np.full(nn[-1] - nn[0] + 1, np.nan); dep[nn - nn[0]] = d0
            for i in range(1, len(dep)):
                if np.isnan(dep[i]): dep[i] = dep[i - 1]
            fs = np.arange(nn[0], nn[-1] + 1); inb = dep < 4; L_ = len(dep); j = 0
            while j < L_:
                if not inb[j]: j += 1; continue
                j0 = j
                while j < L_ and inb[j]: j += 1
                if j - j0 < NMIN: continue
                fa, fb = fs[j0], fs[j - 1]; stays.append((fb - fa + 1) * dt)
                if fa > 5:
                    typ = ("arrive" if (dep[:j0] > 6).any() else "excursion_in") if j0 > 0 else "born"; v = int(n[fa])
                    if v in NS: ev[(typ, v)] += 1
                if fb < nf - 6:
                    v = int(n[fb])
                    if j < L_: typ = "depart" if (dep[j:] > 6).any() else "excursion_out"
                    else:
                        z = xy[-1]; near = [p for ff in (fb, fb + 1) for p in pend.get(ff, [])]
                        typ = "annih" if near and np.min(np.hypot(*(np.array(near) - z).T)) < 3 else "die"
                    if v in NS: ev[(typ, v)] += 1
        return dict(run=os.path.relpath(run, SW), k=k, T=nf * dt, P=P, occ=occ, ev=ev, Nmean=N.mean(), stays=stays)
    except Exception as e:
        return dict(run=os.path.relpath(run, SW), error=repr(e))


def meta():
    man = {r["dir"]: r for r in csv.DictReader(open(SW + "/manifest_shape_mirror.tsv"), delimiter="\t")}
    for r in csv.DictReader(open(SW + "/manifest_seeds10.tsv"), delimiter="\t"):
        sib = man.get(r["dir"].rsplit("/", 1)[0] + "/s01")
        if sib: man[r["dir"]] = dict(sib, dir=r["dir"], seed=r["seed"])
    return man


def summary(R, title):
    bins = [(0.03, 0.05, "0.04"), (0.05, 0.07, "0.06"), (0.08, 0.10, "0.09"), (0.11, 0.15, "0.12-0.14")]
    out = [title, "class           R_eq rho       runs excess | entries arrive  born exc_in |  exits depart annih  die exc_out |  stay median"]
    for shape, sel in (("circle+asp<1.3", lambda o: float(o["aspect"]) < 1.3), ("asp>=1.4", lambda o: float(o["aspect"]) >= 1.4)):
        for req in ("1.0", "1.5", "2.0"):
            for lo, hi, nm in bins:
                g = [o for o in R if sel(o) and o["Req_la"].startswith(req) and lo <= float(o["rho"]) < hi]
                if not g: continue
                ev = {}
                for o in g:
                    for key, c in o["ev"].items(): ev[key] = ev.get(key, 0) + c
                tot = lambda typ: sum(ev.get((typ, v), 0) for v in NS); L = sum(o["P"] * o["T"] for o in g); sc = 1e6 / L
                ent = tot("arrive") + tot("born") + tot("excursion_in"); ex = tot("depart") + tot("die") + tot("annih") + tot("excursion_out")
                st = np.concatenate([o["stays"] for o in g]); exc = np.mean([o["Nmean"] - 2 * abs(o["k"]) for o in g])
                out.append(f"{shape:15s} {req}  {nm:9s} {len(g):4d} {exc:6.2f} | {ent * sc:7.1f} {tot('arrive') / max(ent, 1):5.0%} {tot('born') / max(ent, 1):5.0%} {tot('excursion_in') / max(ent, 1):5.0%} | "
                           f"{ex * sc:6.1f} {tot('depart') / max(ex, 1):5.0%} {tot('annih') / max(ex, 1):5.0%} {tot('die') / max(ex, 1):4.0%} {tot('excursion_out') / max(ex, 1):6.0%} | {st.mean():5.0f} {np.median(st):6.0f}")
    return out


if __name__ == "__main__":
    runs = sorted(os.path.dirname(f) for f in glob.glob(SW + "/*/*/*/*/s*/DONE"))
    man = meta()
    with Pool(int(os.environ.get("NPROC", 12))) as p: res = p.map(one, runs, chunksize=4)
    for o in res: o.update({c: man.get(o["run"], {}).get(c) for c in ("family", "aspect", "Req_la", "rho")})
    pickle.dump(res, open(H + "/pair_events_vt.pkl", "wb"))
    ok = [o for o in res if "error" not in o and o["aspect"] is not None]
    s3 = [o for o in ok if int(o["run"].rsplit("/s", 1)[1]) <= 3]
    L = summary(s3, "Wall -1/2 traffic, VALIDATED TRACKER (pair_events_vt.py; exchange_count2.tracks gate 9), seeds s01-s03. Rates per 1000 wall cells per 1000 t.u.; stay = mean (t.u.)")
    L += [""] + summary(ok, "Same, all seeds s01-s10")
    L.append(f"\nruns {len(res)}, errors {sum('error' in o for o in res)}, missing metadata {sum(o.get('aspect') is None for o in res if 'error' not in o)}")
    print("\n".join(L)); open(H + "/pair_summary_vt.txt", "w").write("\n".join(L) + "\n")

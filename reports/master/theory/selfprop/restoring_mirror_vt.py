"""Recheck of restoring_mirror.py (wall -1/2 restoring force, SI Sec. S13) with the VALIDATED tracker (2026-12-17).
Same runs (runs/cassini/P6_mirror_shapes, 2 seeds for active, 1 passive), same estimator (2 t.u. steps, second half, depth bins, F = 2<dd>/var(dd)), but the depth change
is that of the same exchange_count2 track (gate 9, 2-frame gaps) between consecutive frames (track observed at both) instead of a nearest neighbour < 3 cells.
Extension: the same estimator on wall -1/2 in the 10-seed mirror shape sweep (runs/shapes_mirror, k < 0; metadata from manifest_shape_mirror.tsv), pooled by class and R_eq,
every 5th frame as start (2 t.u. step). -> restoring_mirror_vt.txt"""
import csv, glob, json, os, sys, numpy as np
from multiprocessing import Pool
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "crowd_protect", "exchange"))
import exchange_count as X, exchange_count2 as X2  # noqa
edges = np.array([0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0])
def samples(run, every=1):
    J = json.load(open(run + "/input.json")); bc = J["BC"][0]; Q = bc["Q"]
    if "aInv" not in bc: bc["aInv"] = [1, 1, 1]
    k = bc.get("customAnch", 0); sign = -1 if k < 0 else 1
    W, s, P = X.wall_polyline(bc); tree = cKDTree(W); t, fr = X.read_with_angle(run, np.array(Q[:2], float), 0.5); out = []
    for tr in X2.tracks(fr, 9.0):
        if tr["sg"] != sign: continue
        nn = np.array(tr["n"]); d = tree.query(np.array(tr["xy"]))[0]
        ok = (np.diff(nn) == 1) & (d[:-1] < 4) & (nn[:-1] % every == 0)
        out += list(zip(d[:-1][ok], (d[1:] - d[:-1])[ok]))
    return np.array(out).reshape(-1, 2), J.get("species", [{}])[0].get("act", None), k
def Fprof(a, nmin=40):
    F = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        x = a[(a[:, 0] >= lo) & (a[:, 0] < hi), 1] if len(a) else np.array([]); F.append(2 * x.mean() / x.var() if len(x) > nmin else np.nan)
    return F
def mirror_one(rel):
    try:
        a, act, k = samples(os.path.join(X.ROOT, "shapes_mirror", rel), every=5); return rel, a
    except Exception as ex: return rel, repr(ex)
if __name__ == "__main__":
    B = "/home/baloewe/Physics/Overcharged/runs/cassini/P6_mirror_shapes"
    L = ["VALIDATED tracker (gate 9). force -U'/kT_eff per depth bin " + " ".join(f"[{a},{b})" for a, b in zip(edges[:-1], edges[1:]))]
    runs = [r for r in sorted(glob.glob(B + "/*") + glob.glob(B + "/*/s*")) if os.path.exists(r + "/input.json")]
    with Pool(12) as pool: res = pool.map(samples, runs)
    for run, (a, act, k) in zip(runs, res):
        L.append(f"{os.path.relpath(run, B):30s} k {k:+d} act {act}: F " + " ".join(f"{x:+6.2f}" for x in Fprof(a)) + f"  (n {len(a)})")
    # extension: 10-seed mirror sweep
    SM = X.ROOT + "/shapes_mirror"; man = {r["dir"].rsplit("/", 1)[0]: r for r in csv.DictReader(open(SM + "/manifest_shape_mirror.tsv"), delimiter="\t") if r["dir"].endswith("s01")}
    mr = sorted(os.path.relpath(os.path.dirname(f), SM) for f in glob.glob(SM + "/*/*/*/*/s*/DONE"))
    with Pool(12) as pool: mres = pool.map(mirror_one, mr, chunksize=2)
    errs = [r for r, a in mres if isinstance(a, str)]
    L.append(f"\nEXTENSION: wall -1/2 in the mirror shape sweep (runs/shapes_mirror, {len(mr)} runs, {len(errs)} errors), start every 10 t.u., 2 t.u. step")
    for seeds, sname in (((1, 2, 3), "s01-s03"), (tuple(range(1, 11)), "s01-s10")):
        for el in (False, True):
            for R in (1.0, 1.5, 2.0):
                A = [a for r, a in mres if not isinstance(a, str) and int(r[-2:]) in seeds and (float(man[r.rsplit("/", 1)[0]]["aspect"]) >= 1.25) == el and float(man[r.rsplit("/", 1)[0]]["Req_la"]) == R and len(a)]
                A = np.concatenate(A) if A else np.zeros((0, 2))
                L.append(f"  {sname} {'elongated' if el else 'circle-like':11s} R_eq {R}: F " + " ".join(f"{x:+6.2f}" for x in Fprof(A, 100)) + f"  (n {len(A)})")
    print("\n".join(L)); open(os.path.join(H, "restoring_mirror_vt.txt"), "w").write("\n".join(L) + "\n")

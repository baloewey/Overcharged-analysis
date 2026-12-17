#!/usr/bin/env python3
"""Duck-duck-goose recheck with the VALIDATED tracker (2026-12-17; SI Sec. S11 'Wall exchange in circles', Fig. s_vac (f, g)).
Same definitions as ddg.py (entry = a +1/2 track that was deeper than 6 cells reaches depth < 4; exit = a wall +1/2 track that leaves the band and gets deeper
than 6; per entry the first following exit (any defect): delay, same/other defect, angular distance in site spacings 2 pi/(2k-2); null = random times; orbit
before entry), but identities from exchange_count2.tracks (prediction + Hungarian, gate 9 cells, up to 2 missed frames) instead of kick_identity.track.
Second half of each run, frames every 2 t.u. The null uses a per-run RNG (seeded from the run path) so results are reproducible.
Run sets: shape-sweep circles R_eq 1, 1.5, 2 (s01-s03 as in ddg.txt, and s01-s10), aspect-2 ellipses R_eq 1.5-2, and the 10-seed circle sweep
(runs/cavity/server_main/main_act0.07, rho <= 0.15, k >= 2; as circles10_dynamics.py).
-> ddg_vt.pkl (per run), ddg_vt.txt"""
import os, sys, glob, json, pickle, zlib, numpy as np
from multiprocessing import Pool
R_ = "/home/baloewe/Physics/Overcharged/runs"; H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, "..", "crowd_protect", "exchange"))
import exchange_count as X, exchange_count2 as X2  # noqa
LA = 22.21; GATE = 9.0


def one(run):
    try:
        rng = np.random.default_rng(zlib.crc32(run.encode()))
        J = json.load(open(run + "/input.json")); bc = J["BC"][0]; k = bc["customAnch"]
        kind, Q, dist, Lw, info = X.geometry(run); t, fr = X.read_with_angle(run, Q, 0.5); t = np.array(t); dt = float(np.median(np.diff(t)))
        T = [tr for tr in X2.tracks(fr, GATE) if tr["sg"] > 0]
        traj = {}
        for kk, tr in enumerate(T):
            xy = np.array(tr["xy"]); traj[kk] = np.c_[np.array(tr["n"], float), dist(xy), np.arctan2(xy[:, 1], xy[:, 0])]
        entries, exits, orbit_in, orbit_ctl = [], [], [], []
        site = 2 * np.pi / max(2 * abs(k) - 2, 1)
        for kk, tr in traj.items():
            state = None
            for j in range(len(tr)):
                d = tr[j, 1]
                if d > 6:
                    if state == "wall": exits.append((tr[j, 0], tr[j, 2], kk))
                    state = "bulk"
                elif d < 4:
                    if state == "bulk":
                        entries.append((tr[j, 0], tr[j, 2], kk))
                        w = tr[(tr[:, 0] >= tr[j, 0] - 20) & (tr[:, 0] < tr[j, 0]) & (tr[:, 1] >= 4) & (tr[:, 1] <= 8)]
                        if len(w) >= 3: orbit_in.append(abs(np.unwrap(w[:, 2])[-1] - np.unwrap(w[:, 2])[0]) / site)
                    state = "wall"
            ring = tr[(tr[:, 1] >= 4) & (tr[:, 1] <= 8)]
            if len(ring) > 20 and rng.random() < 0.3:
                a = rng.integers(0, len(ring) - 20); w = ring[a:a + 20]
                if np.all(np.diff(w[:, 0]) <= 3): orbit_ctl.append(abs(np.unwrap(w[:, 2])[-1] - np.unwrap(w[:, 2])[0]) / site)
        exits.sort(); ex_t = np.array([e[0] for e in exits]); out = []; out2 = []
        for (n, ph, kk) in entries:
            j = np.searchsorted(ex_t, n, side="right")
            if j < len(exits):
                ne, phe, ke = exits[j]; out.append(((ne - n) * dt, ke == kk, abs(np.angle(np.exp(1j * (phe - ph)))) / site))
            # extension: first exit by ANOTHER defect, and whether the entering defect settles (not deeper than 6 for the next 10 frames, observed to n+10)
            tr = traj[kk]; aft = tr[(tr[:, 0] > n) & (tr[:, 0] <= n + 10)]; settled = bool(tr[-1, 0] >= n + 10 and not (aft[:, 1] > 6).any())
            jo = next((q for q in range(j, len(exits)) if exits[q][2] != kk), None)
            if jo is not None:
                ne, phe, ke = exits[jo]; out2.append(((ne - n) * dt, abs(np.angle(np.exp(1j * (phe - ph)))) / site, settled))
        null = []
        for _ in entries:
            n2 = rng.integers(0, len(fr)); j = np.searchsorted(ex_t, n2, side="right")
            if j < len(exits): null.append((exits[j][0] - n2) * dt)
        return dict(run=os.path.relpath(run, R_), k=k, R=bc.get("R", np.nan), T=len(fr) * dt, nent=len(entries), nex=len(exits), pairs=out, other=out2, null=null, oin=orbit_in, octl=orbit_ctl)
    except Exception as ex:
        return dict(run=os.path.relpath(run, R_), err=repr(ex))


def seed(r): return int(r.rstrip("/").split("/s")[-1])


def line(g, R):
    R = [x for x in R if "err" not in x and x["pairs"]]
    if not R: return f"{g:34s} | no data"
    P = [p for x in R for p in x["pairs"]]; Nl = np.array([v for x in R for v in x["null"]])
    dl = np.array([p[0] for p in P]); same = np.array([p[1] for p in P]); dph = np.array([p[2] for p in P]); oth = ~same
    nw = np.mean([2 * abs(x["k"]) - 2 for x in R]); Tt = sum(x["T"] for x in R)
    ent = 1000 * sum(x["nent"] for x in R) / (Tt * nw); exr = 1000 * sum(x["nex"] for x in R) / (Tt * nw); maxd = np.mean([(2 * abs(x["k"]) - 2) / 2 for x in R])
    oin = np.array([v for x in R for v in x["oin"]]); octl = np.array([v for x in R for v in x["octl"]])
    return (f"{g:34s} | {len(R):4d} | {ent:.2f}, {exr:.2f} | {np.median(dl):.0f} [{np.median(Nl):.0f}] ({np.median(Nl) / np.median(dl):.1f}x) | {np.mean(dl <= 20):.2f} [{np.mean(Nl <= 20):.2f}] | "
            f"{np.mean(oth):.2f} | {np.median(dph[oth]):.1f}, {np.mean(dph[oth] <= 1.5):.2f} [{1.5 / maxd:.2f}] | {np.median(oin) if len(oin) else np.nan:.2f} vs {np.median(octl) if len(octl) else np.nan:.2f} | {len(P)}")


if __name__ == "__main__":
    shp = sorted(glob.glob(f"{R_}/shapes_server/circle/circle/Req*/k*/s*/DONE")) + sorted(glob.glob(f"{R_}/shapes_server/ellipse/eps2.00/Req[12].[05]/k*/s*/DONE"))
    c10 = []
    for d in sorted(glob.glob(f"{R_}/cavity/server_main/main_act0.07/rho*/k*/s[01][0-9]/DONE")):
        d = os.path.dirname(d); rho = float(d.split("/rho")[1].split("/")[0]); kk = json.load(open(d + "/input.json"))["BC"][0]["customAnch"]
        if rho <= 0.151 and kk >= 2: c10.append(d)
    runs = [os.path.dirname(f) for f in shp] + c10
    with Pool(int(os.environ.get("NPROC", 12))) as pool: res = pool.map(one, runs, chunksize=4)
    D = dict(zip(runs, res)); pickle.dump(D, open(os.path.join(H, "ddg_vt.pkl"), "wb"))
    errs = [x for x in res if "err" in x]
    sel = lambda pat, s3: [D[r] for r in runs if pat in r and (not s3 or seed(r) <= 3)]
    L = ["DUCK-DUCK-GOOSE, VALIDATED TRACKER (exchange_count2.tracks, gate 9; entry = bulk (>6) -> band (<4), exit = band -> >6; second half)",
         "group | runs | entries, exits per wall defect per 1000 t.u. | next exit after an entry: median delay (t.u.) [null] (ratio) | P(exit within 20 t.u.) [null] | next exit by ANOTHER defect | "
         "its distance from the entry site (site spacings): median, P(<= 1.5) [uniform] | orbit before entry (site spacings, 40 t.u.) vs ring control | pairs"]
    for s3, tag in ((True, "3 seeds s01-s03"), (False, "10 seeds")):
        L.append(f"-- shape sweep, {tag}")
        for req in ("1.0", "1.5", "2.0"): L.append(line(f"circles R_eq {req}", sel(f"circle/circle/Req{req}/", s3)))
        L.append(line("circles R_eq 1-2 pooled", sel("circle/circle/Req", s3)))
        L.append(line("circles R_eq 1-1.5 pooled (Fig. s_vac f,g)", sel("circle/circle/Req1.0/", s3) + sel("circle/circle/Req1.5/", s3)))
        L.append(line("ellipses 2.0, R_eq 1.5-2", sel("ellipse/eps2.00/", s3)))
    L.append("-- 10-seed circle sweep (cavity/server_main/main_act0.07, +k, rho <= 0.15), by R/l_a")
    C = [D[r] for r in c10 if "err" not in D[r]]
    for lo, hi in ((0.3, 0.6), (0.6, 0.8), (0.8, 1.2), (1.2, 1.6), (1.6, 2.0), (2.0, 2.4), (2.4, 3.0), (0.8, 2.0)):
        L.append(line(f"R/l_a {lo:.1f}-{hi:.1f}", [x for x in C if lo <= x["R"] / LA < hi]))
    L.append("-- EXTENSION (not in ddg.py): first exit by ANOTHER defect after an entry (all entries | settled entries: entering defect stays out of > 6 cells for 20 t.u.)")
    L.append("group | runs | all entries: n, median delay to another's exit (t.u.) [null], P(<= 20 t.u.) [null], goose distance median (site spacings), P(<=1.5) [uniform] | settled entries: same")
    def line2(g, R):
        R = [x for x in R if "err" not in x and x.get("other")]
        Nl = np.array([v for x in R for v in x["null"]]); maxd = np.mean([(2 * abs(x["k"]) - 2) / 2 for x in R]); s_ = f"{g:34s} | {len(R):4d}"
        for only in (False, True):
            O = np.array([o for x in R for o in x["other"] if (o[2] or not only)], float)
            s_ += f" | {len(O)}, {np.median(O[:, 0]):.0f} [{np.median(Nl):.0f}] ({np.median(Nl) / np.median(O[:, 0]):.1f}x), {np.mean(O[:, 0] <= 20):.2f} [{np.mean(Nl <= 20):.2f}], {np.median(O[:, 1]):.1f}, {np.mean(O[:, 1] <= 1.5):.2f} [{1.5 / maxd:.2f}]"
        return s_
    for s3, tag in ((True, "3 seeds"), (False, "10 seeds")):
        for req in ("1.0", "1.5", "2.0"): L.append(line2(f"circles R_eq {req} ({tag})", sel(f"circle/circle/Req{req}/", s3)))
        L.append(line2(f"circles R_eq 1-2 pooled ({tag})", sel("circle/circle/Req", s3)))
        L.append(line2(f"circles R_eq 1-1.5 pooled ({tag})", sel("circle/circle/Req1.0/", s3) + sel("circle/circle/Req1.5/", s3)))
        L.append(line2(f"ellipses 2.0 ({tag})", sel("ellipse/eps2.00/", s3)))
    L.append(line2("10-seed circle sweep R/l_a 0.8-2.0", [x for x in C if 0.8 <= x["R"] / LA < 2.0]))
    L.append(f"errors: {len(errs)} {[e['run'] + ' ' + e['err'] for e in errs[:3]]}")
    print("\n".join(L)); open(os.path.join(H, "ddg_vt.txt"), "w").write("\n".join(L) + "\n")

#!/usr/bin/env python3
"""VALIDATED-TRACKER copy of ovaldef.py parts (a, b) (2026-12-18, OLDTRACKER_FINAL; SI S12 'Ovals' paragraph: untilting precursor in the shape-sweep ovals).
Events: energetics_general_vt.events_vt(run, lo=-20, hi=0, cap=10**6) (exchange_count2 tracks, gate 9; run-up escape definition + depleting filters) instead of
energetics.events(run, 10**6); escaper positions from the track. Everything else as ovaldef.py: second half only; region by |x|/x_max of the escape site (tip > 0.866,
flank < 0.5, mid otherwise); escaper cos tau at -40/-20/-10/0 t.u. and a resident control (random wall +1/2 in the same frame, > 3 cells away, |x|/x_max within 0.15, rng 3);
resident occupancy by region (every 5th frame) -> escapes per wall defect per 1000 t.u. Part (c) of ovaldef.py (crowding exits, NN-chain exit definition) is left out.
Runs: all 10 seeds of ellipses and ovals (dirs on disk with DONE); aspect from manifest_shape_sweep.tsv (seed s01 entry of the same geometry). Summary for all 10 seeds and
for seeds 1-3 (the original ovaldef.py run set). Usage: ovaldef_vt.py [NPROC] -> ovaldef_vt.npy, ovaldef_vt.txt"""
import os, sys, csv, glob, numpy as np
from multiprocessing import Pool
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import energetics as En  # noqa
import energetics_general_vt as EV  # noqa
SW = "/home/baloewe/Physics/Overcharged/runs/shapes_server"; LAGS = (-20, -10, -5, 0)
def reg(x, xm): u = abs(x) / xm; return 0 if u > 0.866 else (2 if u < 0.5 else 1)
def one(rel):
    try:
        run = os.path.join(SW, rel); J, bc, k, t, fr, ev, cnt = EV.events_vt(run, lo=-20, hi=0, cap=10 ** 6); sg = 1 if k > 0 else -1
        W, s, P = En.wall_polyline(bc); tree = cKDTree(W); xm = np.abs(W[:, 0]).max(); t = np.array(t); h = len(fr) // 2
        Wc = W[:, 0] + 1j * W[:, 1]; Tn = np.roll(Wc, -1) - np.roll(Wc, 1); Nn = -1j * Tn / np.abs(Tn)
        if np.mean((Nn * np.conj(Wc)).real) < 0: Nn = -Nn
        def ct_of(f, i, j): return np.cos(np.angle(np.exp(1j * (f[i, 3] - np.angle(Nn[j])))))
        rng = np.random.default_rng(3); esc = []
        for e in ev:
            n = e["n"]
            if t[n] < t[h]: continue
            ch = e["chain"]; g = reg(ch[n][0], xm); row = [g]
            for lg in LAGS:
                m = n + lg
                if m not in ch: row += [np.nan, np.nan]; continue
                f = fr[m]; d, j = tree.query(f[:, :2]); i = int(np.argmin(np.hypot(*(f[:, :2] - ch[m]).T))); row.append(ct_of(f, i, j[i]))
                res = [q for q in np.flatnonzero((np.sign(f[:, 2]) == sg) & (d < 4)) if np.hypot(*(f[q, :2] - ch[m])) > 3 and abs(abs(f[q, 0]) - abs(ch[m][0])) / xm < 0.15]
                row.append(ct_of(f, (q := rng.choice(res)), j[q]) if res else np.nan)
            esc.append(row)
        occ = np.zeros(3); cs = [[], [], []]; nfr = 0
        for n in range(h, len(fr) - 22, 5):
            f = fr[n]
            if not len(f): continue
            d, j = tree.query(f[:, :2]); w = np.flatnonzero((np.sign(f[:, 2]) == sg) & (d < 4)); nfr += 1
            for i in w: g = reg(f[i, 0], xm); occ[g] += 1; cs[g].append(ct_of(f, i, j[i]))
        T = t[-1] - t[h]
        return dict(rel=rel, k=k, cnt=cnt, esc=np.array(esc).reshape(-1, 1 + 2 * len(LAGS)), occ=occ / max(nfr, 1), cos=[np.mean(x) if x else np.nan for x in cs], T=T)
    except Exception as ex:
        return dict(rel=rel, err=repr(ex))
if __name__ == "__main__":
    man = {r["dir"]: r for r in csv.DictReader(open(SW + "/manifest_shape_sweep.tsv"), delimiter="\t")}
    geo = {os.path.dirname(d): r for d, r in man.items()}
    rels = sorted(os.path.relpath(p, SW) for fam in ("ellipse", "oval") for p in glob.glob(f"{SW}/{fam}/*/*/*/s*") if os.path.exists(p + "/DONE"))
    rels = [r for r in rels if os.path.dirname(r) in geo]
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 12) as pool: res = pool.map(one, rels, chunksize=2)
    np.save(os.path.join(H, "ovaldef_vt.npy"), np.array(res, dtype=object), allow_pickle=True)
    ok = [r for r in res if "err" not in r]; L = [f"{len(ok)} runs ({len(res) - len(ok)} errors); VALIDATED tracker (events_vt), second half"]; RN = ("tip", "mid", "flank")
    for e in [r for r in res if "err" in r][:5]: L.append("ERR " + e["rel"] + " " + e["err"])
    for seeds, lab in ((None, "ALL 10 SEEDS"), (("s01", "s02", "s03"), "SEEDS 1-3 (original ovaldef.py run set)")):
        L.append(f"\n===== {lab} =====")
        for fam in ("ellipse", "oval"):
            for asp in sorted(set(round(float(geo[os.path.dirname(r["rel"])]["aspect"]), 1) for r in ok if geo[os.path.dirname(r["rel"])]["family"] == fam)):
                S = [r for r in ok if geo[os.path.dirname(r["rel"])]["family"] == fam and round(float(geo[os.path.dirname(r["rel"])]["aspect"]), 1) == asp and (seeds is None or os.path.basename(r["rel"]) in seeds)]
                if not S: continue
                E = np.concatenate([r["esc"] for r in S]) if any(len(r["esc"]) for r in S) else np.zeros((0, 9))
                occT = sum(r["occ"] * r["T"] for r in S); nE = np.array([(E[:, 0] == g).sum() for g in range(3)]); rate = 1000 * nE / np.maximum(occT, 1e-9)
                cosr = np.nanmean([r["cos"] for r in S], 0); C = np.array([r["cnt"] for r in S]).sum(0)
                pre = " ".join(f"{np.nanmean(E[:, 1 + 2 * q]):+.2f}/{np.nanmean(E[:, 2 + 2 * q]):+.2f}" for q in range(len(LAGS))) if len(E) else "-"
                se = " ".join(f"±{np.nanstd(E[:, 1 + 2 * q]) / np.sqrt(max(np.isfinite(E[:, 1 + 2 * q]).sum(), 1)):.2f}" for q in range(len(LAGS))) if len(E) else "-"
                L.append(f"{fam:7s} aspect {asp:.1f} ({len(S)} runs): validated escapes (whole run) all/depleting {C[0]}/{C[1]}; depleting, second half, tip/mid/flank {nE.tolist()}; rate per wall defect per 1000 t.u. {np.round(rate, 3).tolist()}; resident cos tau {np.round(cosr, 2).tolist()}")
                L.append(f"        escaper/control cos tau at -40/-20/-10/0 t.u.: {pre}   (escaper s.e. {se})")
    print("\n".join(L)); open(os.path.join(H, "ovaldef_vt.txt"), "w").write("\n".join(L) + "\n")

#!/usr/bin/env python3
"""Mirror (-k) charge budget on ALL 10 seeds (2026-12-17; SI Table tab:mirror_rho, columns 'extra -1/2' and 'interior charge'; was a 3-seed subset).
Per run: mirror_tilt.one unchanged (second half, every 5th frame; wall band < 4 cells; interior charge = q_mid + q_bulk, i.e. charge deeper than 4 cells).
Metadata: manifest_shape_mirror.tsv (s01-s03), manifest_seeds10.tsv with the s01 sibling's metadata (s04-s10).
Table as mirror_budget_by_rho.txt (medians over seeds per (shape, k)), for s01-s03 and s01-s10. -> mirror_tilt_10s.csv, mirror_budget_by_rho_10s.txt"""
import csv, glob, os, sys, numpy as np
from multiprocessing import Pool
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import mirror_tilt as MT  # noqa
from pair_events_vt import meta  # noqa
SW = MT.SW
if __name__ == "__main__":
    runs = sorted(os.path.dirname(f) for f in glob.glob(SW + "/*/*/*/*/s*/DONE"))
    with Pool(int(os.environ.get("NPROC", 12))) as p: res = p.map(MT.one, runs, chunksize=4)
    man = meta(); rows = []
    for o in res:
        m = man.get(o["run"], {}); o.update(family=m.get("family"), aspect=m.get("aspect"), Req_la=m.get("Req_la"), rho=m.get("rho")); rows.append(o)
    cols = ["run", "family", "aspect", "Req_la", "k", "rho", "n_wall_minus", "n_wall_plus", "q_mid", "q_bulk", "q_total", "error"]
    with open(H + "/mirror_tilt_10s.csv", "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=cols, extrasaction="ignore"); w.writeheader(); w.writerows(rows)
    ok = [o for o in rows if "error" not in o and o["aspect"] is not None]
    L = ["Mirror (-k) charge budget by wall density, medians over seeds (mirror_budget_10s.py; mirror_tilt.one unchanged). Each cell: extra wall -1/2 (N - 2|k|) / interior charge (> 4 cells) [runs]."]
    levels = [0.04, 0.06, 0.09, 0.12, 0.14]
    for tag, smax in (("s01-s03", 3), ("s01-s10", 10)):
        S = [o for o in ok if int(o["run"].rsplit("/s", 1)[1]) <= smax]
        for nm, sel in (("CIRCLES", lambda o: o["family"] == "circle"), ("ELONGATED aspect>=1.4", lambda o: float(o["aspect"]) >= 1.4)):
            L.append(f"\n{nm}, {tag}\nR_eq  " + "".join(f"rho~{r:<17}" for r in levels))
            for req in ("1.0", "1.5", "2.0"):
                row = f"{req}   "
                for r0 in levels:
                    g = [o for o in S if sel(o) and o["Req_la"].startswith(req) and abs(float(o["rho"]) - r0) < 0.012]
                    if not g: row += f"{'-':21s}"; continue
                    ks = sorted(set(abs(int(o["k"])) for o in g))
                    if nm == "CIRCLES":   # medians per k (one k per cell)
                        ex = np.median([o["n_wall_minus"] - 2 * abs(o["k"]) for o in g]); q = np.median([o["q_mid"] + o["q_bulk"] for o in g])
                    else:                 # median over (shape, k) groups of the per-group medians, as mirror_budget_by_rho
                        grp = {}
                        for o in g: grp.setdefault(o["run"].rsplit("/", 1)[0], []).append(o)
                        ex = np.median([np.median([o["n_wall_minus"] - 2 * abs(o["k"]) for o in v]) for v in grp.values()]); q = np.median([np.median([o["q_mid"] + o["q_bulk"] for o in v]) for v in grp.values()])
                    row += f"{ex:5.2f}/{q:5.2f} k{ks[0]}{'-' + str(ks[-1]) if len(ks) > 1 else ''} [{len(g)}]".ljust(21)
                L.append(row)
        # the table row 0.12-0.14 at R_eq 2 pools k17 and k20
        g = [o for o in S if o["family"] == "circle" and o["Req_la"].startswith("2.0") and abs(int(o["k"])) in (17, 20)]
        L.append(f"circles R_eq 2, k17+k20 pooled ({tag}, {len(g)} runs): extra {np.median([o['n_wall_minus'] - 2 * abs(o['k']) for o in g]):.2f}, interior {np.median([o['q_mid'] + o['q_bulk'] for o in g]):.2f}")
        g = [o for o in S if o["family"] == "circle" and o["Req_la"].startswith("2.0")]
        for kk in sorted(set(abs(int(o["k"])) for o in g)):
            v = [o for o in g if abs(int(o["k"])) == kk]; e = np.array([o["n_wall_minus"] - 2 * kk for o in v]); q = np.array([o["q_mid"] + o["q_bulk"] for o in v])
            L.append(f"  circle R_eq 2 k={kk:2d} ({tag}, {len(v)} runs): extra median {np.median(e):.2f} mean {e.mean():.2f} sd {e.std():.2f} | interior median {np.median(q):.2f} mean {q.mean():.2f} sd {q.std():.2f}")
    L.append(f"\nruns {len(res)}, errors {sum('error' in o for o in res)}")
    print("\n".join(L)); open(H + "/mirror_budget_by_rho_10s.txt", "w").write("\n".join(L) + "\n")

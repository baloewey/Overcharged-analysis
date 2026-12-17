"""restoring.py on the VALIDATED-tracker samples (selfprop_vt_events.npz, from selfprop_vt.py; 2026-12-17). Same estimator: per depth bin, drift <dd> and variance of the depth
change over 10 t.u.; force -V_eff'/kT_eff = 2 <dd>/var(dd) (printed with + = away from the wall), V_eff by trapezoid integration, relative to its minimum.
Reported for seeds s01-s03 (the original run set) and s01-s10. Writes restoring_vt.txt."""
import os, numpy as np
H = os.path.dirname(os.path.abspath(__file__))
Z = np.load(os.path.join(H, "selfprop_vt_events.npz")); D, DR, EL, RQ, RG, SD = Z["depth"], Z["drift"], Z["elong"], Z["Req"], Z["region"], Z["seed"]; ok = np.isfinite(DR)
edges = np.arange(0.0, 4.01, 0.5); c = 0.5 * (edges[1:] + edges[:-1])
def prof(m):
    mu, var, n = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = m & ok & (D >= lo) & (D < hi); x = DR[k]; n.append(k.sum()); mu.append(x.mean() if len(x) > 100 else np.nan); var.append(x.var() if len(x) > 100 else np.nan)
    mu, var = np.array(mu), np.array(var); F = -2 * mu / var; U = np.concatenate([[0], np.cumsum(0.5 * (F[:-1] + F[1:]) * 0.5)])
    return mu, var, F, U - np.nanmin(U), np.array(n)
if __name__ == "__main__":
    L = [f"VALIDATED tracker (gate 9); {len(D)} wall-defect samples, {ok.sum()} with a 10-t.u. depth change (track observed 10 t.u. later); "
         f"fraction without: {1 - ok.mean():.3f}", "depth bins (centre): " + " ".join(f"{x:5.2f}" for x in c)]
    for seeds, sname in (((1, 2, 3), "SEEDS s01-s03"), (tuple(range(1, 11)), "SEEDS s01-s10")):
        S = np.isin(SD, seeds); L.append(f"\n######## {sname}: {S.sum()} samples (circle-like+elongated by R_eq: {sum(((EL == e) & (RQ == R) & S).sum() for e in (0, 1) for R in (1.0, 1.5, 2.0))})")
        groups = [(f"{'elongated' if e else 'circle-like'} R_eq {R}", S & (EL == e) & (RQ == R)) for e in (False, True) for R in (1.0, 1.5, 2.0)] + \
                 [(f"elongated {['tip', 'middle', 'flank'][g]}", S & EL & (RG == g)) for g in (0, 1, 2)]
        for name, m in groups:
            mu, var, F, U, n = prof(m)
            L.append(f"\n{name}  (n {m.sum()}, with drift {(m & ok).sum()})")
            L.append("   drift <dd> (cells/10 t.u.): " + " ".join(f"{x:+6.3f}" for x in mu))
            L.append("   variance  (cells^2)       : " + " ".join(f"{x:6.3f}" for x in var))
            L.append("   force -U'/kT (1/cell)     : " + " ".join(f"{-x:+6.2f}" for x in F))
            L.append("   U(d)/kT_eff               : " + " ".join(f"{x:6.2f}" for x in U))
    print("\n".join(L)); open(os.path.join(H, "restoring_vt.txt"), "w").write("\n".join(L) + "\n")

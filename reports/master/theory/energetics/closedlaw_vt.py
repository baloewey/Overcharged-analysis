#!/usr/bin/env python3
"""Closed-jet-law force fit (SI S12 'Force balance', last sentence; RESEARCH 2026-10-11 night, no script before): v_in = alpha*J + beta*u_ring + mu_n*F0 + c with the
measured own jet replaced by the closed law J = 0.40 cos tau g(d) (g(d) linearly interpolated from jetmap_ff12.txt: 0.5:0.30 1.5:0.33 2.5:0.58 3.5:0.86 4.5:0.97 5.5:0.98
7:0.94 9:0.92 12:0.98), escapers + residents, bootstrap over events (forcefit.fit). Reproduces the old numbers from forcefit_ff12.npy (R2 0.22, alpha 0.79, mu_n 0.0027)
and redoes them on forcefit_ff12_vt.npy (validated tracker; unmasked and masked flow columns). F0 at the default Frank constants (K ~ 32.5); mu_n at K = 44 = x 32.5/44.
(2026-12-18, OLDTRACKER_FINAL) Usage: closedlaw_vt.py -> closedlaw_ff12_vt.txt"""
import os, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); os.chdir(H)
from forcefit import fit  # noqa
GD = np.array([[0.5, 0.30], [1.5, 0.33], [2.5, 0.58], [3.5, 0.86], [4.5, 0.97], [5.5, 0.98], [7, 0.94], [9, 0.92], [12, 0.98]])
L = []
for fn, cols in (("forcefit_ff12.npy", ((6, 7, "OLD chain, unmasked (as quoted)"),)), ("forcefit_ff12_vt.npy", ((6, 7, "VALIDATED, unmasked"), (10, 11, "VALIDATED, masked")))):
    if not os.path.exists(fn): L.append(f"{fn}: missing"); continue
    a = np.load(fn, allow_pickle=True)
    for CU, CR, nm in cols:
        R = dict(kind=a[:, 1].astype(str), ev=np.array([f"{x}|{y}" for x, y in zip(a[:, 0], a[:, 2])]), d=a[:, 4].astype(float), ct=a[:, 5].astype(float),
                 uc=a[:, CU].astype(float), ur=a[:, CR].astype(float), F0=a[:, 8].astype(float), v=a[:, 9].astype(float))
        R["jet"] = R["uc"] - R["ur"]; R["cl"] = 0.40 * R["ct"] * np.interp(R["d"], GD[:, 0], GD[:, 1])
        m = R["kind"] != "bulk"; S = {k: v[m] for k, v in R.items()}; ne = len(set(S["ev"][S["kind"] == "esc"]))
        r_ = R["kind"] == "ctl"; L.append(f"{nm:34s} residents (controls) n {r_.sum()}: measured inward jet {np.nanmean(R['jet'][r_]):.3f} vs closed law {np.nanmean(R['cl'][r_]):.3f} "
                                          f"(mean depth {np.nanmean(R['d'][r_]):.2f}, cos tau {np.nanmean(R['ct'][r_]):.2f})")
        for c0 in ("jet", "cl"):
            b, e, r2, n = fit(S, [c0, "ur", "F0"])
            L.append(f"{nm:34s} {ne:4d} escapes, n {n:5d}, jet = {'measured' if c0 == 'jet' else 'closed law'}: R2 {r2:.2f}  alpha {b[0]:+.2f}±{e[0]:.2f}  beta {b[1]:+.2f}±{e[1]:.2f}  "
                     f"mu_n {b[2]:+.4f}±{e[2]:.4f} (K=44: {b[2]*32.5/44:+.4f}±{e[2]*32.5/44:.4f})  c {b[3]:+.3f}±{e[3]:.3f}")
print("\n".join(L)); open("closedlaw_ff12_vt.txt", "w").write("\n".join(L) + "\n")

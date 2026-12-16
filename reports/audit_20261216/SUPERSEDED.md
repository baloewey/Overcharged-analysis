# Superseded, withdrawn and new results since the last paper audit (20 Oct 2026)

Compiled 16 Dec 2026 from RESEARCH.md (entries 20 Oct – 10 Dec), DRAFT_CHANGES_20261027.md and the session notes.
Use it to check `reports/paper/prl/main_v2.tex` and `si.tex`. Each item gives where the evidence lives.
T/ = reports/master/theory/.

## Withdrawn or corrected (must not appear as stated)

1. **Frank constants K1 ≈ 42, K3 ≈ 23 kBT as material constants.**
   - The fluctuation anisotropy comes from the director–flow coupling (χ_HI). K1/K3 = 1.00 / 1.24 / 1.98 / 4.3 at χ = 0 / 0.25 / 0.5 / 1.
   - The static response is isotropic, K ≈ 44 kBT.
   - Sources: RESEARCH 21–22 Oct; DRAFT_CHANGES A1.
2. **Splay ≠ bend pinning, barrier 80–110 kBT.** Withdrawn. Replaced by site selection: the flow fixes the tilt and the lock fixes the positions (DRAFT_CHANGES A2).
   Also withdrawn: "elasticity alone tilts ≈35°" (A4), "+2–3° from splay ≠ bend", "elastic pull towards the untilted registry", and "what pins crowded layers" (A6).
3. **Boundary-layer (wall-band) torque ansatz for the overtilt (≈14–16°).** Fails three tests (DRAFT_CHANGES A8). The phrase "finite-depth effect" is retired.
   - The overtilt (63–66° vs 60°) is carried by the rotated neighbourhood of each core. Status: HYPOTHESIS for the mechanism.
   - Test 2 (`T/swirl_thin/test2.txt`): the overtilt grows with the depth of the shear layer, not with the shear rate.
4. **Lock evidence "mean resultant length 0.99".** The L(s) scan aliases (s = 0 vs 2k−2 on a regular ring), so it only shows a common tilt.
   Discriminating evidence: fluctuation regression of δτ on δφ about the frame's regular ring, with sub-cell cores (`T/chi1/lock_slope_subcell.txt`).
   - Driven passive layers: 0.90–1.03 of 2k−2.
   - Active crowded: 0.80–0.86 of 2k−2.
   - Active sparse: 0.37–0.68 of 2k−2.
   - Static single-defect slope: 0.97 → 0.57 of 2k−2, falling with d/a.
   - General form of the lock: dτ/ds = 2(dθ_w/ds − κ).
5. **Crowding drop "ordered by the core depth in units of the alignment length d/ℓ_E".** NOT SUPPORTED across χ.
   - The χ scan (27 Oct, `T/Uscan/chiscan_tilt.txt`) gives a χ 0.5 slope of 47°/unit vs a χ 1 slope of 5°/unit.
   - χ = 1 matched circles (24 Nov, `T/chi1/chi1_compare.txt`): the drop is 3–4× smaller at χ 1.
   - Shape of the drop (`T/tiltcrowd/crowd_onset.txt`): continuous and saturating, T = 65.0 − 93 exp(−a/a0) with a0 ≈ 5 cells.
   - Current picture (supported by Test 2): crowded layers lock to twice the field just behind the layer; sparse layers follow the near-wall shear plus the overtilt.
   - The d√s fits are an empirical ordering within χ = 0.5 only.
6. **Old 10 t.u. nearest-neighbour tracker numbers.** Superseded by the validated tracker (DRAFT_CHANGES A9, A11).
   - SI claims "escapes 3–7× more frequent in elongated cavities", "refill equal in every shape (0.86–1.07)" and "tips leak 2–2.5× faster than flanks" are invalid.
   - The old ×100 crowding number is invalid.
   - Corrected escape probabilities at aspect ≥ 1.4 (10 seeds, `T/compare_3v10.txt`): 0.158, 0.099, 0.037, 0.013, 0.0090 for ρ 0.04–0.14, i.e. ≈18-fold.
7. **Mirror escape ratio ≈30×.** Recheck at 10 seeds: 26× (strict criterion), 22× (6-cell criterion) at aspect ≥ 1.4 (`T/crowd_protect/mirror10/mirror10_summary.txt`). "≈30×" or "≈25×" both defensible.
8. **Channel mid-line "topological current".** Withdrawn as a tracking artefact (`T/channel/CURRENT_WITHDRAWN.md`). It belongs to no paper; the SI movie note for X_topological_current_W24.mp4 should go.
9. **λ < 2 described as "the overcharged state breaks down".** Partially corrected (`T/energetics/tiltlaw_coherent.txt`).
   - Below λ 2 there is still a partial common tilt; coherent frames move towards arccos(1/λ).
   - Fig. 3(b) plots ⟨|τ|⟩ over all frames, which mixes signs.
   - Defects are NOT pinned at homeotropic sites.
   - The small-cavity statement (R_eq 0.5 ℓa needs λ 3) still stands.
10. **Active length assumed 22.2 cells at every λ.** Measured (`runs/lamscan_aL/la_lambda.txt`): ℓa = 26.9 / 24.8 / 23.6 / 22.6 / 21.7 / 19.8 / 16.7 at λ 0.8 / 1.2 / 1.5 / 2 / 3 / 4 / 6.
    The λ-circle runs are therefore at R/ℓa 1.05–1.69, still inside the window. Any SI statement of R/ℓa for λ ≠ 2 sets should use the measured ℓa(λ).
11. **χ_HI = 0.5 (shearSusc) not stated.**
    - The model section must state it and give Tyler's rationale (with χ = 1, thermal noise in the shear lowers the nematic order).
    - Consequence: the size- and depth-dependent director deficit in circles is a χ = 0.5 effect on curved streamlines (`T/curvature/`, annulus_b2). χ cancels from the flat-wall tilt law.
    - ℓ_E must include χ = 0.5 and K = 44: 2.3–4.4 cells.
12. **Figure errors.**
    - Figs. 2(b) and 3(a) draw the wall +½ the wrong way (tail into the bulk). Fixed candidates are in `prl/figs/candidates_20261127/`.
    - Fig. 2(a) caption "lines: K1/K3 = 1.82": anisotropic constants are withdrawn (A3).
    - Fig. 4(c) uses winding density q = k/P. The user decided (26 Nov) to use the wall defect density ρ = 2k/P throughout, with the channel series m 3–12 as a candidate (`prl/figs/fig4_shapes_candidate_rho.*`, `T/channel/channel_bulk_series.txt`).
13. **Channel W = 12–14 described as a breakdown.** Narrow channels (W ≲ 0.6–0.8 ℓa) can go laminar and hold the full layer: W14 s1 laminar held 11.95/11.98 of 12 per wall, bulk +0.02; s2 vortical and leaky. This is coherent/laminar re-screening, not a breakdown.
14. **Shape sweep size.** The +k shape sweep now has 10 seeds (2250 runs). Every result agrees with 3 seeds within scatter (`T/compare_3v10.txt`). The text says "675 runs" / 3 seeds.
15. **Continuum crowding.** The continuum is not a quantitative model of the crowding suppression: it goes from frozen (ζ ≤ 3) to unsuppressed (ζ 8) (`T/Uscan/ktest_escape.txt`).

## New supported results (candidates for the paper; not yet in the text)

- **Topological form of the selection** (`T/curvature/loop_winding.txt`, 4169 runs). Flow-aligned closed loops enclose exactly +1 in 93–97 % of frames in every cavity class. The excess bulk charge appears with the loss of such a loop.
- **Flow at cores** (`T/coreflow/coreflow.txt`). At matched depth, crowded cores receive the same or more inward flow but respond 6–7× less (OLS slope 0.61 vs 0.09). Crowding protects by a stronger hold, not a weaker drive.
  The radial stiffness is set by depth (κ ∝ 1/d², 3.2×) and explains about half (log).
- **k = 1 cavity.** Active: wall 0, bulk +1 (2k−2 = 0). Passive k = 1: the two +½ sit INSIDE, not at the wall, so "a passive nematic places all 2k at the wall" needs k ≥ 2.
- **Rest pinning.** Seeded passive rings do not relax to τ = 0 at any spacing; cell-scale pinning is ruled out (`runs/rest_pinning2/summary.txt`).
- **Effective planar boundary.** θ = φ + 90° + τ/2 with corrections e^{−2πδ/a}. Neither Klein et al. nor Norton et al. have this argument.
- **Bulk charge per wall length vs ρ.** The channel series matches the cavity wall law: Q_b/P = 0.0115–0.0130 at m 3–7, falling to 0.0085 at m 12 (`T/channel/channel_bulk_series.txt`).

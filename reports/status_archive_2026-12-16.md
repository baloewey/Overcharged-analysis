# Status block archived 2026-12-16 (was the RESEARCH.md 'Current status' of 22 Oct)

## ▶ Current status (rewritten 2026-10-22; previous block in reports/status_archive_2026-10-22.md) — read this first after any interruption

Reference documents: reports/frank_findings (the 20–22 Oct revision, with methods), reports/frank_survey (claim-by-claim impact), reports/tilt_report (crowding drop, 14 pp), reports/theory_report (whole story, 33 pp). Details of every item are in the dated log entries below.

### 1. Paper core story (unchanged by the 20–22 Oct work)
- Active circles (ζ 0.07, k 2–10, R/ℓa ≈ 0.8–2.2): exactly 2k−2 wall +½ and a bulk +1; passive keeps 2k at the wall.
- Geometry: (2k−2)-fold anchoring symmetry; lock τ_j = (2k−2)φ_j + c; commensurate ring 2|k−1| for either sign.
- Mechanism: coherent vortex imposes a common tilt; the 2k ring cannot follow and ejects two (energetics: forced tilt ≈ 2× ejection cost, ratios/signs robust; passive imposed vortex ejects; continuum active reproduces).
- Tilt law: sparse layers at arccos(1/λ) within 3° for λ 2–6.
- Shapes: single vortex breaks above aspect ≈ 1.3 (width sets it); layer leaks by escapes; wall law (bulk charge per wall length) in ellipses, ovals, channels. Wall-reaching swirl repairs aspect 1.5 when the wall flow reaches ≈ 0.5 v_rms (21 Oct).
- Mirror (−k): wall gains −½, no leak.

### 2. Revised 20–22 Oct
- **Frank constants:** fluctuation anisotropy (42/23) is produced by the director–flow coupling (coupling off: K1 = K3 = 44; ratio follows λ, 0.49–1.97); static response isotropic (≈0.8–1); defects feel K ≈ 44; γ1 ≈ 60 unchanged.
- **Site selection (replaces 'pinning by splay ≠ bend'):** flow fixes the tilt, lock fixes the positions. Evidence: IC independence; one-constant continuum same registry; switch-on (8 passive registries → same active registry, layer rebuilt); positions follow the tilt (slope 1.00, 1454 runs; +4–5° ≈ 0.1-cell offset real); lock valley flat along the lock, stiff across; fixed-tilt barriers 7–16 kBT at half a spacing. WITHDRAWN: 80–110 kBT barrier, 'elasticity alone 35°', '+2–3° from splay ≠ bend', elastic pull towards the untilted registry.
- **ℓ_E** must include χ_HI = 0.5 and K = 44: 2.3–4.4 cells; MPCD d/ℓ_E 0.3–0.7; continuum no longer 'brackets' MPCD.
- **Near-wall torque:** the boundary-layer ansatz fails three tests (band lags instead of leading in MPCD and continuum; overtilt ≈ 14° predicted vs 2–4°; spring ≈ 6× too stiff, passive control included). Overtilt = rotated neighbourhood of each defect relaxing over ℓ_E; MPCD core leads its 2–3-cell surroundings by 2–3°; melted core not the cause (core size ≤ 2°).
- **Crowding drop (measured: solid; mechanism open):** core depth follows the one-constant elastic ring equilibrium (corr 0.94, exact when crowded) and orders the drop (d√s); the measured director lags the static texture of the same defects, more in sparse walls (robust: measured − static on the same cells). A 1D boundary-layer model with the measured shear (bl1d) gives 60° at every spacing; holding the measured tilts needs a torque on the layer growing with depth (−1.4 → +0.8 kBT/cell; band ansatz same size, corr 0.80, no sign change). CAUTION: splitting the tilt into 'near-wall field one cell inside' + 'excess' is NOT robust — the ring estimator jumps 10–20° between rings half a cell apart in sparse walls (locallock/fig_estimator); the 'field falls' (local_lock) vs 'field flat' (static_split) disagreement came from ring placement, NOT from incoherent frames (all vs coherent agree within 1–3° for most runs).

### 3. Open (priority order)
1. The source of the depth-dependent torque on the layer that the 1D shear model needs (band between wall and layer, defects' own flow, core structure); it would give the drop, the overtilt and the stiffness of the selected positions.
2. (Old Q2 on the near-wall field falling is not decidable with ring estimators.) Fine-grid continuum (h 0.25) running as a resolution check of the continuum's crowded cores.
3. Activity-scale shift since 2024 (old-code comparison, runs/oldcode_test).
4. Small tilt-law residual changing sign near λ ≈ 4.

### 4. Documents not yet updated to the revision
PRL v1/v2 (~3 sentences: pinning, constants, 35° and +2–3°), SI S1, S5, S7, S8, briefing pinning item, master document, escape energetics (anisotropic model; one-constant K = 44 reruns queued: energetics/queue_K44.sh).

### 5. Running (22 Oct)
Server: runs/switchon2 (switch-on at k 4/10/16 and ellipses ε 1.5/2), runs/oldcode_test (Jan-2024 code vs current), runs/Kcalib_lambda L64_susc0.25/1. Office: energetics/queue_K44.sh (nice 19). Shape 10-seed extension on the server continues.

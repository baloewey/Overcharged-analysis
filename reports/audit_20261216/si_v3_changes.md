# si_v3.tex: change list (16 Dec 2026)

`reports/paper/prl/si_v3.tex` is a copy of `si.tex` with the fixes from the 16 Dec audit and the Oct–Dec results applied. `si.tex`, `main_v2.tex`, `main_v3.tex`, and all data and scripts are unchanged.

Inputs:
- audit_si.md
- SUPERSEDED.md
- DRAFT_CHANGES_20261027.md: A1, A2, A4, A8, A9, A10 and A11
- si_figs_v3.md: the caption changes

T/ stands for `reports/master/theory/`.

**Build.** The SI was built in `/tmp/claude-1000/s/374687730336/scratchpad/si_build/reports/paper/prl` with pdflatex, bibtex, pdflatex and pdflatex.
- Result: 33 pages.
- No errors, no undefined references or citations, and no overfull boxes.
- 13 figures come from `figs/v3/si/` and the other 17 from `../../theory_report/figs/`.

## Global changes

| What | Old | New | Source |
|---|---|---|---|
| Header comment | si.tex skeleton note | v3 provenance and conventions | — |
| graphicspath | `../../theory_report/figs/` | `{figs/v3/si/}{figs/v3/}{figs/}{../../theory_report/figs/}` | task |
| Frank constant | K1 = 42, K3 = 23 (anisotropic), or K = 32.5 | one constant, K = 44; every energy ×1.354 | DRAFT A1; T/ejection/ejection_K44.txt |
| Density convention | winding density q = k/P | wall defect density ρ = 2k/P (channels: ρ = 2m/L) | user decision, 26 Nov |
| Shape sweeps | 675 runs, 3 seeds (ovals 405) | 2250 runs, 10 seeds; figures not regenerated are labelled "3-seed subset" | T/compare_3v10.txt |
| Old-tracker rates | unlabelled | validated tracker, or labelled "(nearest-neighbour tracker; not rechecked)" | DRAFT A9 and A11 |
| Section labels | — | every `si:*` label kept; new labels `eq:s_lockgeneral`, `eq:s_tilt`, `tab:s_budget`; `eq:s_tiltcorr` removed | — |

## S1 Methods (`si:methods`)

1. **Model paragraph.** Removed "shear susceptibility 0.5". Added a new paragraph, "Hydrodynamic susceptibility":
   - χ_HI = 0.5;
   - Tyler's 2015 rationale: with χ = 1, thermal noise in the shear lowers the order;
   - three consequences: it drops out of the flat-wall tilt law; it causes the curved-streamline director deficit; it causes the fluctuation anisotropy.
   - Source: RESEARCH 23 Nov 14:36.
2. **Walls.** "2|k| defects in passive cavities" now reads "for |k| ≥ 2 … (at k = 1 the two passive +½ sit inside)". Source: k1_census.txt.
3. **Active length.** Added the measured ℓa(λ): 26.9 / 24.8 / 23.6 / 22.6 / 21.7 / 19.8 / 16.7 cells at λ = 0.8 / 1.2 / 1.5 / 2 / 3 / 4 / 6. λ sets are labelled with ℓa(2), and the λ-circles sit at R/ℓa = 1.05–1.69. Source: runs/lamscan_aL/la_lambda.txt.
4. **Material constants.** Rewritten per A1:
   - K ≈ 44 with the coupling off (43.7–44.0 / 43.5–43.9);
   - with the coupling, ≈ 43 / 22;
   - K1/K3 = 1.00 / 1.24 / 1.98 / 4.3 against χ;
   - the static response is isotropic.
   - Free-defect mobility 0.0054 → 0.0040 (μ = s/2πK with K = 44; T/mobility/pair_mobility.txt).
5. **Compressibility.** Dropped the unsourced k = 8 values (25 particles per cell at the wall, 14 at the centre). The statement is now qualitative.
6. **Seeded starts.** "anisotropic, K1/K3 as measured" now reads "(computed with the fluctuation ratio K1/K3 ≈ 1.8; it only sets t = 0)".
7. **Robustness.** "at the same q" now reads "at the same wall density ρ".
8. **Table S1.**
   - Shapes ±k: 675 → 2250, 10 seeds.
   - The λ-and-size row notes "in units of ℓa(λ = 2)".
   - The channel row uses ρ = 2m/L = 0.0625.
   - New rows: active length vs λ (14 runs); χ scan plus χ = 1 matched circles (27 + 40); passive rest pinning (63); shear confined to the wall, Test 2 (26); flow at wall cores (10); k = 1 cavity (2); channel density series m = 3–12 (18); narrow channels (16).
   - Durations come from each set's input.json.

## S2 Observables (`si:observables`)

1. **4-cell cut sensitivity.** "a few tenths" now reads "≈0.8–1.2 wall +½ per wall". Source: T/channel/layer_profile.txt.
2. **Knee statement.** It is now scoped to R ≲ 2.2 ℓa: "in larger circles the layer becomes diffuse and the two measures part".
3. **Comparison quantity.** Q_b/P is compared with ρ = 2k/P, not q.
4. **Lock test.** The concentration test is replaced by the per-defect fluctuation regression with sub-cell cores. Source: SUPERSEDED #4.
5. **New "Tracking" paragraph** (DRAFT A9). The values are the validated ones from T/crowd_protect/tracker_validation/README.md, synth.txt and real_tests.txt:
   - escape probability recovered to 0.96 and 0.99 of the truth (nearest-neighbour linking 0.61–0.63; chain 0.04–0.11);
   - identity switches ≈1% of bulk links and 0.1–0.2% of wall links;
   - closure within 1.5 charges rms;
   - frame decimation changes the result by a factor 0.94–1.06;
   - 6- and 9-cell gates agree.
   - Wording change: A9's "switches < 1%" became "≈1% of bulk links", because sparse bulk is 1.07%.
6. **Escape definition.** "nearest-neighbour links < 3 cells" is replaced by the validated definition: start frames every 10 t.u., deeper than 6 cells 20 t.u. later. Source: crowd_protect/exchange/shape_esc2.py.
7. **Tracker limitation.** Added grid rounding and the sub-cell core refinement (rounding variance ≈0.07 cell²). Source: T/chi1/lock_slope_subcell.txt.
8. **Red TODO box.** Kept unchanged (user item).

## S3 Circles (`si:circles`)

1. **Above-the-window escape rates dropped.** The rates 0.13 / 0.6 / 0.7 / 4.6 per 10³ t.u. came from the old chain (circles10_summary). Replaced by "layer becomes diffuse, vacancies 4–12 cells from the wall".
2. **New paragraph "k = 1".**
   - Active: 0.00 wall +½, bulk +1.00 (2.21 +½, 0.21 −½).
   - Passive: two +½ inside (bulk 2.00).
   - Source: reports/talk_workshop_20261127/assets/k1_census.txt.

## S4 Lock (`si:lock`; title changed to "Anchoring geometry, the lock and site selection")

1. **Lock evidence removed.** "Mean resultant 0.99, ≈150 000 frames, slope 1.04–1.15" and the shape and mirror concentrations 0.91–0.97 / 0.96 are deleted (they alias; SUPERSEDED #4).
2. **General lock added.** New equation dτ/ds = 2(dθ_w/ds − κ), labelled `eq:s_lockgeneral`.
3. **New paragraph "Testing the lock".**
   - The concentration scan aliases at s = 0 and s = 2k−2 (T/chi1/lock_slope_check.txt).
   - Sub-cell fluctuation slopes (T/chi1/lock_slope_subcell.txt), in units of 2k−2:

     | Layers | Slope | Correlation |
     |---|---|---|
     | Driven, shear in the outer 3 cells | 0.90–1.03 | 0.81–0.94 |
     | Disk-driven, k = 6–13 | 0.80–0.96 | — |
     | Crowded active, k ≥ 10 | 0.80–0.86 | 0.78–0.88 |
     | Sparse active, k = 3–6 | 0.37–0.68 | 0.48–0.83 |

   - Static single-defect value: 0.97 → 0.75 for k = 3 → 20 (see open issues).
   - Grid-rounding bias: 0.06–0.14 in crowded layers, ≤ 0.05 in sparse layers.
   - Registry shift follows the tilt with slope 1.00 over 1454 runs (T/lockshift/lock_shift.txt).
4. **"Site pinning needs splay ≠ bend" replaced by "Site selection"** (DRAFT A2):
   - the 80–110 kBT barrier and the registry stiffness 19 / 4 / 1.7 / 0.2–0.4 are deleted;
   - kept: the initial-condition test (8 runs) and the modulated winding;
   - added: positions follow the tilt (1454 runs);
   - added: the rest-pinning bullet (runs/rest_pinning2/summary.txt, 63 runs). Seeded passive rings do not relax towards τ = 0. One exception: k = 4 at 30° falls to 18° after 250 t.u.; untilted rings stay within ±7° (not ±5°, as RESEARCH says).
5. **Fluctuations.** "Measured bend constant K3 = 23" now reads "effective bend constant of the fluctuations K3^fl ≈ 22 (includes the director–flow coupling)". Along-wall mobility 0.02–0.03 → 0.025–0.05 (0.025–0.03 for k ≤ 8). Source: T/fluct/mobility.txt.

## S5 Energetics (`si:energy`)

| Quantity | Old | New |
|---|---|---|
| Elasticity | one-constant 32.5 or anisotropic 42/23.1 | one constant, K = 44 |
| Validation | 183.7 vs 184.0 kBT | expressed in units of K/32.5 |
| Ejection without flow | +180 to +200 (+155 to +200) | +245 to +255 (+210 to +257) |
| Forced common tilt | +375 to +475 (+200 to +510) | +565 to +645 (+320 to +690) |
| Tilting B | −38 to +3 | −8 to +4 |
| B cheaper by | 175–290 (20–330) | 300–410 (105–450) |
| "About twice" | — | qualified as 2.2–2.6× at k = 6 |
| −k: gaining two −½ | +64 to +181 | +87 to +179 |
| −k: 12-ring under tilt | +350 to +480 | +540 to +655 |
| −k: 14-ring cheaper by | 196–392 | 363–531 |

- Source: T/ejection/ejection_K44.txt. Tilting B comes from audit_si.md (tilted_structures one-constant ×1.354).
- Fig. S3: now one panel, K = 44; "+180" → "+245"; the anisotropic panel is withdrawn.

## S7 Continuum (`si:continuum`)

1. **Leading-order tilt.** Labelled `eq:s_tilt`. Added that it is independent of χ_HI (χ multiplies both rotation terms).
2. **Step 3.** The boundary-layer correction and Eq. s_tiltcorr are deleted. They are replaced by:
   - the alignment length ℓ_E = √(K/(χ_HI γ1 s √(λ²−1))), 2.3–4.4 cells; MPCD d/ℓ_E = 0.3–0.7 (was 0.5–1.2);
   - the A8 statement that the ansatz (≈14° with χ_HI and K = 44) fails three tests: the band is rotated backwards by 1–2°; the overtilt is 2–4°; the spring is ≈6× too stiff.
3. **Flat-wall check.** Now "confirm steps 1–2" only; the ratio 0.97 / correlation 0.98 fit is deleted.
4. **Fig. S6 caption.** Panel (b) is dropped.

## S8 Tilt (`si:tilt`)

1. **Mechanism paragraph.** "The shear susceptibility scales the rate, not the angle" is replaced by the χ_HI statement for simple shear.
2. **New paragraph "Curved streamlines and χ_HI"** (item 3 of the task):
   - Equation: D(α″ + α′/r) = v/r − χω/2 + χλe cos 2α, giving cos 2α_J = (2 − Λ)/λ at χ = 0.5.
   - The annulus solution reproduces 979 circles within 1–3°.
   - At χ = 1 the director is flat at 27–29.5°.
   - Sources: T/curvature/annulus_b2.txt, chi_test.txt, curvature_theory.md.
3. **"Below λ ≈ 2 the state breaks down"** now reads "occupancy and coherence fall gradually, but a partial common tilt remains". Added:
   - the coherent-frame tilts 53.1° (vs 48.2°) and 47.1° (vs 33.6°) at k = 6, and 59.6° at k = 4;
   - the coherent fractions;
   - the fraction with |τ| < 15° is 0.02–0.10 (uniform 0.17);
   - the all-frame mean of 58–67° mixes both signs;
   - R/ℓa = 1.05–1.25.
   - Source: T/energetics/tiltlaw_coherent.txt.
   - Dropped: the fine-output depleting-escape rates 0.03 / 0.21 / 0.39 (old chain).
4. **Tilt law, k = 8, λ = 3.** 70.0 → 69.8.
5. **Residuals.** Candidates (i) (boundary layer, +16°) and (iii) (splay ≠ bend, +2–3°) are deleted. Only the order-dependent alignment and "trend unexplained" remain.
6. **Crowding, "Observation".** Added the continuous fit τ = 65.0 − 93 e^(−a/a0), a0 ≈ 5 cells, 2.1° rms, BIC 750 vs 836 (hinge) and 917 (1/a), over 496 circles (T/tiltcrowd/crowd_onset.txt). The λ pairs moved here.
7. **Crowding, "What it is not".**
   - Deleted "not the finite-shear correction" (it rested on the withdrawn ansatz).
   - Added the ρ = 0.16 note for the density-40 partner.
   - Added "not cell-scale pinning" (rest_pinning2) and "not a static elastic preference" (RESEARCH 23 Nov, 15:15).
8. **"What orders it" became "The hydrodynamic susceptibility matters".**
   - χ = 1 matched circles: the drop is 3–4× smaller (2.0° vs 7.3° at R/ℓa = 1.43; T/chi1/chi1_compare.txt).
   - The d√s fits are kept as an empirical ordering within χ = 0.5 only.
   - Counter-evidence: slopes 47 vs 5 °/unit d/ℓ_E, and the tilts at equal d/ℓ_E (T/Uscan/chiscan_tilt.txt).
9. **Deleted.** "A torque balance on the registry" (elastic pull, K1/K3 0.55 / 1.82) and "MPCD and continuum regimes" (bracketing, "needs no turbulence").
10. **New paragraph "Current picture: two references for the tilt".**
    - Surroundings identity (T/chi1/test1_surroundings.txt).
    - Test 2 (T/swirl_thin/test2.txt). Sparse layers follow the near-wall shear (61.3° thin), and the overtilt grows with shear depth (61.3 / 70.2 / 77.3°). Crowded layers lock to twice the field behind the layer (thin 30–39° vs 2× band 25–31°). Both are labelled "supported".
    - Band profile independent of k; gap ≈1° at k = 20 (band_windows.txt).
    - The rotated-neighbourhood overtilt mechanism is labelled hypothesis.
    - The continuum is not quantitative for crowding (T/Uscan/ktest_escape.txt).
11. **Figure captions.**
    - Fig. S7: coherent (filled) vs all frames (open), per si_figs_v3.md.
    - Fig. S8(b): "3-seed subset".
    - Fig. S9: (c) dropped; (b) is an "empirical ordering within χ_HI = 0.5".

## S9 Flow (`si:hydro`)

1. Deleted the duplicate "Sign convention" paragraph.
2. Dropped "point forces explain only 6–21%" (unsourced).
3. Effective boundary: "0.34 of the site spacing" now reads "to within 0.1 rad from a quarter of the site spacing". Source: T/effbc/effective_bc.txt.
4. Moved the "interior has no coherent spiral (order ≤ 0.2)" statement here, because the old S8 paragraph was deleted.
5. **New paragraph "Topological form of the selection"** (item 4 of the task). Source: T/curvature/loop_winding.txt.
   - 4169 runs; winding equals the enclosed charge in 92–99% of frames (83% at y = 3 in large circles).
   - Aligned loops enclose +1 in 96.6% of frames (circles in the window) and in 89–100% (each elongated class, y = 3); non-aligned loops 5–40%.
   - Fraction of aligned frames: circles 75%; aspect ≥ 1.4 ≤ 11%; Cassini ovals 0–21% up to b/a = 2; large circles 18%; small circles 28%.
   - Mean enclosed charge +2.7, +3.1, +0.42.

## S10 Shapes (`si:shapes`)

1. **Run count.** 675 / 3 seeds → 2250 / 10 seeds, with a 3-vs-10 note (T/compare_3v10.txt). "Imposed densities" → "wall densities ρ = 2k/P".
2. **Transition paragraph.**
   - Bulk "≈ +1" → "0.7–0.9 (4-cell band undercounts)".
   - Coherence 0.92–0.94 → 0.91–0.94; "≈0.45" → 0.46–0.49.
   - Vacancies "≈1 / 3 / 4.5" → 0.9 / 2.7 / 4.4; bulk 1.05 / 1.8 / 2.5.
   - "Local lock 0.91–0.97" → "common tilt survives locally".
3. **"How the layer is lost", rewritten per A11.**
   - **Escapes** (validated):
     - aspect ≥ 1.4: 0.158 / 0.099 / 0.037 / 0.013 / 0.0090 at ρ = 0.04–0.14;
     - circles 0.0023–0.0050; aspect 1.1–1.3: 0.0040–0.029;
     - 4–30× more frequent in elongated cavities (was 3–7×);
     - coherence gating: coherent layers leak 4–10× less;
     - onset tips 0.012 vs flanks 0.004; tip / middle / flank 0.145 / 0.163 / 0.175.
     - Sources: T/compare_3v10.txt, recheck4_summary.txt, recheck4.csv.
   - **Refill:**
     - per bulk +½: 0.055–0.124 in elongated cavities vs 0.006–0.019 in circles;
     - refill falls ≈2× from sparse to crowded walls, while escapes fall ≈18×;
     - hazards: escape 11.6 → 0.44, entry 2.9–4.8 per 10³ t.u.
     - Replaces: ratio 0.86–1.07 and incorporation 0.5–0.6.
   - **Free +½:** 1–5% → 1–6%; |x|/A 0.39–0.42 → 0.37–0.47 (uniform 0.42).
   - **No cascade:** labelled old tracker; clustering in circles dropped.
   - **Restoring force:** labelled old tracker; the depth bin is now 2.5–3 cells; "tips weakest 0.42" dropped.
   - **Deleted:** the "21% explained" bullet and "tip wells 8% vs 25–35%". "Uneven site spacing ruled out" is kept.
4. **New paragraph "Crowding suppresses escapes"** (item 5 of the task).
   - Coreflow (T/coreflow/coreflow.txt, coreflow_response.txt):
     - mean inward flow at the core 0.033 vs 0.029;
     - P(u_n > 0.1): 0.09 vs 0.22;
     - at matched depth 1–2 cells: drive 0.036 vs 0.021, response slope 0.09 vs 0.61 (per seed 0.093 ± 0.002 vs 0.61 ± 0.02);
     - escape-frame fraction 0.0045 vs 0.050 (11×).
   - Radial stiffness (T/crowd_protect/radial_stiffness.txt): κ ∝ 1/d², 78 vs 24.5 kBT/cell² (3.2×), bounding the response ratio at 3.2 vs 6.8 measured. That is about half in log; the rest is open (hypothesis: wall mobility).
   - E6 53 → 140 and F0 −6 → −22 at K = 44 (T/crowd_protect/etsg_K44_summary.txt).
5. **Imposed swirl.** "6–10 times the passive threshold" → "the passive ejection forcing A = 0.01".
6. **Figure captions.**
   - Fig. S13: (a) validated tracker, (c) dropped.
   - Fig. S14: old-tracker caveat.
   - Fig. S15: "3-seed subset"; CV 0.17–0.18 → 0.17–0.19.

## S11 Shielding (`si:shield`), all values ×1.354 (K = 44)

| Quantity | Old (K = 32.5) | New (K = 44) |
|---|---|---|
| Ideal ring | 1.4 | 2.2 (from 1.6, as in the main text) |
| Measured full layers | 17 (14–21) | 23 (19–28) |
| Re-spaced evenly | 2.4 | 3.2 |
| Measured angles, mean depth | 16.8 | 22.7 |
| ±0.5 / ±1 cell scatter | 7 / 13 | 9.5 / 18 |
| Vacancy / extra wall defect | 143 / 140 | 194 / 189 |
| Ideal ellipse (imposed winding) | 14 (27) | 19 (36) |
| Even 7 | 27 | 37 |
| Measured ellipse | 176 (227) | 238 (307) |
| Layer force, measured / ideal | 7.2 / 6.0 and 2.2 / 2.0 | 9.7 / 8.1 and 3.0 / 2.7 |
| Moving a wall +½ 6 cells in | 65 (21) | 88 (28) |
| Mirror, ideal 14-ring | 0.3 / 4.9 / 27.5 | 0.4 / 6.6 / 37 |
| Mirror, measured | 116, 167 (172) | 157, 226 (233) |

Other changes:
- Mirror wall-defect count 12–15 → 11–16.
- Duck-duck-goose (DDG): labelled old tracker; 4–5× → 4–6×; added pooled 22 vs 99 t.u. and 26 vs 102 t.u. (3.9×); "slow down to ≈0.5".
- Dropped: "75 kBT next to gaps" (unsourced) and "consistent with tip escapes".
- Captions S16–S18: K = 44. Fig. S17(f, g): tracker caveat.

## S12 Escape (`si:escape`)

1. **New paragraph "Run-up with the validated tracker"** (main Fig. 4(e); item 9 of the task). Source: T/crowd_protect/runup/runup_v2.txt. The numbers came from the coordinator and were checked against the file, so no `\todo` was needed.
   - Aspect ≥ 1.4: |τ| 81° → 44° (cos τ 0.14 → 0.65), mostly in the last ≈25 t.u.
   - Controls stay at 65–72°.
   - Crowded walls (ρ ≥ 0.105): 80–84° vs 59° until ≈10 t.u. before leaving; 46° at departure.
2. **Event-set paragraph.**
   - Old-chain selection caveat added.
   - 1640 → ≈1440 (up to 10 per run, 207 runs).
   - "11–12% of all escapes" dropped (old-chain fraction).
3. **Elasticity bullets: anisotropic model → K = 44.** Values from the audit sub-pass on etsg_shapes_reg_K44.npy.
   - F0: −11 to −14 → −14 to −17 (−11 to −21 over all aspects).
   - E6 drop: 8–12 → 7–9 (13 in circles).
   - Cheaper escape sites: 4–5 kBT (10 at aspect 2.5) → 5–8 kBT (15 at 2.5).
   - Fraction of the barrier: 10–15% → 5–8% (14%).
4. **Fig. S19 caption.** K = 44 plus the old-tracker caveat.
5. **Jet paragraph.** Added ovals 0.43–0.47 (covers the main text's 30–47%).
6. **𝒬 criterion and vortex lobes.**
   - Wall-line preference 48–72 / 30–40% → 47–70 / 31–41%.
   - Lobe "0.78–0.86 deeper" → 0.71–0.86; "0.7 just after departure" → 0.71.
7. **Force balance.**
   - μ_n 0.0016 → 0.0012 ± 0.0003 (K = 44; μ_nF0 invariant).
   - Free mobility 0.0054 → 0.0040; along-wall mobility → 0.025–0.05.
   - Added a caption to the budget table (`tab:s_budget`).
   - Closed jet law: R² 0.21 → 0.22, μ_n 0.0027 ± 0.0010 at K = 32.5 (0.0020 at K = 44); the unsourced "0.044 vs 0.044" is dropped.
8. **Tips and flanks.** Reduced to one paragraph:
   - removed "2–2.5× faster", "61 vs 5", "≈40%", flank 7–9 kBT, tip μ_n;
   - kept tip controls cos τ 0.46–0.47 vs 0.25–0.30, the flow mechanism (190 / 140 / 81 escapes; jet coefficient 0.82–0.90; 87–91% landing), and Fig. S24 (caption: K = 44 plus caveat).
9. **Ovals.** Shortened.
   - "405 runs" and "tip weakness" removed.
   - Refill 81–89 → 111–122 kBT (T/energetics/steadyE_oval_K44.txt).

## S13 Mirror (`si:mirror`)

1. **Escape ratio.** 675 / 3 seeds → 2250 / 10 seeds. The escapes 0.017 vs 0.0006 (≈30×) become strict 0.0097 vs 0.0004 (26×) and 6-cell 0.0375 vs 0.0017 (22×), i.e. ≈25×. Circles 5.4×; aspect 1.1–1.3 15×. Source: T/crowd_protect/mirror10/mirror10_summary.txt.
2. **Bulk charge.** +0.5…+0.7 → +0.65…+0.8 (circle), +0.4…+0.5 (aspect 2). Source: neglayer_summary.
3. **−½ restoring force.** Labelled old tracker.
4. **−½ lock.** "675 runs, concentration 0.96" → "best of 24 relations, zero offset", with an aliasing caveat.
5. **+k holds 2k−2.** Scoped to 0.8 ≲ R/ℓa ≲ 2.2.
6. **Traffic.** Labelled "mutual nearest-neighbour linking, 3 seeds"; the lost-track caveat is now in the text.
7. **Table S5.** "3-seed subset" plus a traffic tracker label.
8. **Fig. S27 caption.** 10 seeds ((d) −k: 3 seeds); (c) uses the validated tracker.

## S14 Steady state and wall law (`si:steady`)

1. **λ test.** Reduced to one indicative paragraph, labelled old tracker:
   - event counts 14 and 3, with errors;
   - 4 runs at λ = 2 and 8 at λ = 4;
   - cross-reference to the λ ellipses (2.0–2.8 vacancies).
2. **Steady-state energies** (T/energetics/steadyE_A_K44.txt):
   - refill 80–100 → 110–125 kBT;
   - ejection 50–85 → 80–115 kBT;
   - circle −28 → −42 kBT.
3. **Exit rates.** 0.068 / 0.050 / 0.037 / 0.028 and the entry flux 0.11 → 0.39 are labelled old tracker. The 49-run set is now specified. Vacancy binding 8–10 → ≈13 kBT.
4. **Wall law.**
   - 675 runs → 2250; q from 0.019 to 0.072 → ρ from 0.037 to 0.145.
   - Plateau 0.0098–0.0103 → 0.0098–0.0104.
   - Added the 10-seed Q_b/P by ρ: 0.0119 / 0.0122 / 0.0101 / 0.0077 / 0.0071.
   - "At q ≈ 0.03: 0.0122, 41%, 60% kept" → "at ρ ≈ 0.06 … 40%".
   - Released fraction "0.61 → 0.11" → "0.60 → 0.10" (0.22, 0.13 in between).
   - Channel 0.0132 → the channel density series: 0.0115 … 0.0086 at ρ = 0.031–0.125 (T/channel/channel_bulk_series.txt).
   - Dropped: "channel gives its largest value". The circle is now linked to the loop theorem.
5. **Fig. S28 caption.** Rewritten per si_figs_v3.md: ρ bins, 2250 runs, channel series.
6. **Channel limit.**
   - q → ρ = 2m/L = 0.0625.
   - "Breaks down at W = 12–14" → laminar re-screening: W = 14 seed 1 holds 11.95 / 11.98 per wall, bulk +0.02; seed 2 releases 32%; W = 12 releases 18–20% (T/channel/channel_narrow.txt).
   - Added W ≲ 0.6–0.8 ℓa.
   - The shares 41–43% are sourced to the channel_fig_v3 data.
7. **Pressure-driven channels.** Dropped the unsourced "near-wall flow about half the rms speed".
8. **Fig. S29 caption.** ρ = 0.0625; 40%.

## S15 Layer vs bulk (`si:layer`)

- ρ = 0.0625 instead of q = 0.031.
- "≈6 per cell" now says "both walls together".
- Mobility 3.2–3.6 → 3.0–3.6.
- Cut sensitivity → ≈0.8–1.2 per wall.
- `\todo` (user, 22 Oct) kept.

## S16 Movies (`si:movies`)

- Movie S5: m = 6, ρ = 0.0625.
- Deleted the X_topological_current_W24.mp4 note (A10; SUPERSEDED #8).
- Added a comment: check that the continuum run in Movie S6 has no crowding drop.

## Open issues

1. **Static single-defect lock slope.** SUPERSEDED.md and the task quote "0.97 → 0.57, falling with d/a". No output file contains 0.57. RESEARCH (27 Nov, 09:59) gives 0.97 → 0.75 for k = 3 → 20, and that value is what si_v3 uses. There is no .txt for it either.
2. **K = 44 escape energetics.** The values in S12 (F0, E6, site differences) come from the audit sub-pass on etsg_shapes_reg_K44.npy, not from a summary .txt. Per-aspect tables are in figs/v3/si/scripts/etsg_*_K44.txt; check that they agree.
3. **Shielding vs main text.** The measured full circle layer at K = 44 is 23 kBT here (17.0 × 1.354), and si_figs_v3.md gives 21.6 for the 0.6-level range. main_v3 says ≈22. These are different statistics (frame median 17.0 vs map range 15.9); settle one.
4. **Loop winding vs main text.** main_v3 says "93–97% in every cavity shape". Per class at y = 3 the file gives 0.89–1.00 for elongated classes (few aligned frames) and 0.966 for circles. The SI quotes the file.
5. **Duck-duck-goose vs main text.** main_v3 says exits come "3–5 times sooner". The SI says 4–6× per size and 3.9× over the 10-seed sweep. Both are from the old tracker.
6. **Released fraction.** 0.60 (10 seeds) in the SI vs 0.61 in main_v3.
7. **Sourced only in RESEARCH or the old report, kept:**
   - γ1 (61.9 / 56.0)
   - passive k = 6 tilts +41 / −20 / −91
   - area^0.47
   - activity-layout numbers
   - |Q_n| fractions
   - hysteresis seeded runs (runs/hysteresis, no summary)
   - "≈2 sites per 40 t.u."
   - run counts 1655 / 468
   - 10⁴ t.u. per shape run
8. **Remaining `\todo`s.** Only the user's 22 Oct measurement-figure TODO (red box in S2 and its echo in S15) remains.

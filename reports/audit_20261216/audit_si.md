# SI audit, 16 Dec 2026 (si.tex, 1056 lines)

This is a read-only pass: no .tex, figure, script or data file was changed. Procedure: reports/AUDIT.md. Withdrawn results: reports/audit_20261216/SUPERSEDED.md. Pending proposals: reports/paper/prl/DRAFT_CHANGES_20261027.md (A1–A11, none applied yet). T/ = reports/master/theory/.

Coverage: lines 1–563 were traced directly. Lines 565–872 and 873–1053 were traced by two read-only sub-passes against primary files; their tables are merged below. Where a sub-pass recomputed medians from the 10-seed CSVs, it printed them to stdout and wrote nothing.

Verdicts:
- **OK**: matches the primary file.
- **MISMATCH**: the source value differs; it is quoted in the row.
- **STALE**: contradicted by SUPERSEDED.md, a later RESEARCH entry, or an old tracker or old constant.
- **UNSOURCED**: no primary output found; the row says what was searched.
- **AMBIGUOUS**: scope, wording or a minor rounding issue.

## Summary of systematic problems (they cut across sections)

1. **Withdrawn mechanisms still in the text.**
   - Splay ≠ bend pinning (l.236–250).
   - The boundary-layer ansatz, Eq. s_tiltcorr (l.398–409, 459–460, Figs. S6b and S9c).
   - The "elastic pull" torque balance (l.485–491).
   - The ordering by d/ℓ_E as a mechanism (l.478–483).
   - +2–3° from splay ≠ bend (l.462).
   - The lock "mean resultant 0.99" (l.152, 228–229, 573, 890).
   - "λ < 2 breaks down" (l.441).
2. **Frank constants.** Every elastic energy in kBT used K = 32.5 one-constant or the withdrawn anisotropic 42/23.1. This affects S1, S5, S11, S12 (escape energetics), S14 (steady-state energies) and the mobility. K = 44 versions exist for:
   - ejection (T/ejection/ejection_K44.txt)
   - escape energetics (T/energetics/etsg_shapes_reg_K44.npy, T/crowd_protect/etsg_K44_summary.txt)
   - steady state (steadyE_*_K44.txt)

   There is no K = 44 version for shielding. One-constant energies are linear in K, so scaling by ×1.354 is exact. Alternative: quote energies in units of K.
3. **Old tracker.** Many escape, exit, refill and traffic numbers come from the old 2 t.u. or 10 t.u. nearest-neighbour chains. A validated recount exists only for:
   - escape probability by class and density (T/compare_3v10.txt, T/crowd_protect/recheck/recheck4_summary.txt)
   - the mirror ratio (T/crowd_protect/mirror10/mirror10_summary.txt)

   There is no recount for:
   - circle escape rates
   - cascade statistics
   - restoring-force curves and the "21%"
   - DDG
   - the λ test
   - exit rates against vacancies
   - mirror traffic
   - the depleting-escape event sets (≈1440, 411)

   SI l.161 still defines escapes by the old linking. Add the DRAFT A9 "Tracking" paragraph and either recount or label every rate.
4. **Seed counts.** The shape sweeps now have 10 seeds (2250 runs each for +k and −k). The SI says 675 / 3 seeds (l.104–105, 566, 877, 973, 988; ovals 405 → 1350). T/compare_3v10.txt shows agreement within scatter, so numbers quoted from 3 seeds stand. Change the counts, or say "3-seed subset" where a figure was not regenerated.
5. **Convention.** The user decided on 26 Nov to use ρ = 2k/P throughout, not q = k/P. The SI still uses q at l.95, 145, 973–990, 994, 1008–1010 and in Table S1.
6. **χ_HI = 0.5.** It is stated at l.47, but only as "shear susceptibility 0.5". The name, Tyler's rationale, its role in ℓ_E, and the curved-streamline consequence are all missing.

## Part A: S1 to S7 and S9 (lines 1 to 563)

| line | claim (short) | source | value found | verdict | proposed fix |
|---|---|---|---|---|---|
| 39 | δt 0.1; 20 particles per cell | inputs | consistent | OK | — |
| 47 | "shear susceptibility 0.5" | inputs; SUPERSEDED #11 | χ = 0.5 is stated, but without its name χ_HI, the reason for the choice, or its consequences (SUPERSEDED says "not stated"; it is stated only in passing) | AMBIGUOUS (must-fix) | Write "$\chi_\mathrm{HI}=0.5$ (fraction of the Jeffery rotation applied per step). With $\chi_\mathrm{HI}=1$, thermal noise in the local shear lowers the nematic order (T. Shendruk). $\chi_\mathrm{HI}$ drops out of the flat-wall tilt law (Sec. S7). On curved streamlines it under-rotates the director (Sec. S8). It also produces the fluctuation anisotropy of the Frank constants (below)." |
| 54 | "2\|k\| defects … in passive cavities" | k = 1 result (SUPERSEDED, new) | passive k = 1: both +½ sit inside the cavity | AMBIGUOUS | Add "for \|k\| ≥ 2 (at k = 1 the two +½ sit inside)". |
| 56–58 | alignment 0.96–0.99; limit 6–7 cells; ρ ≤ 0.15; 0.90 at 0.15; 0.93–0.97 at 0.10 | runs/cavity/resolution_scan/resolution_results.txt; RESEARCH 09-29 | 0.10: 0.97 passive, 0.93–0.95 active; 0.15: 0.89–0.92 | OK | — |
| 65–67 | ℓa 22.2 ± 0.3; 21.4 ± 0.5 in a 100² box | runs/activeLength/L200/finite_size_results.txt | 22.21 ± 0.26; 21.36 ± 0.47 | OK | — |
| 65 | one ℓa for every λ | runs/lamscan_aL/la_lambda.txt | 26.9/24.8/23.6/22.6/21.7/19.8/16.7 at λ 0.8/1.2/1.5/2/3/4/6 | STALE (SUPERSEDED #10) | Add "ℓa depends weakly on λ (26.9, 23.6, 22.6, 21.7, 16.7 cells at λ = 0.8, 1.5, 2, 3, 6). The λ sets are labelled with ℓa(λ = 2). With the measured ℓa(λ) the area-2500 circles sit at R/ℓa = 1.05–1.69." |
| 70–72 | K1 = 42.0, K3 = 23.0 (64²); 41.5/23.0 (96²) | reports/master/data/frank_constants.txt (refit of 21 Oct), frank_vs_susc.txt, frank_coupling_summary.txt | file now gives 42.79/21.72 and 43.13/21.96 (64²), 43.52/21.91 (96²). Coupling off: 43.7/43.5 and 44.0/43.9. K1/K3 1.00/1.24/1.98/4.3 at χ 0/0.25/0.5/1 | STALE + MISMATCH (must-fix; DRAFT A1) | Write "Frank constant $K\approx44\,\kT$ (director fluctuations of passive periodic boxes with the director–flow coupling off: $K_1=43.7$–44.0, $K_3=43.5$–43.9). With the production coupling the fluctuations look anisotropic ($K_1\approx43$, $K_3\approx22$), and the ratio follows $\chi_\mathrm{HI}$ (1.00, 1.24, 1.98, 4.3 at 0, 0.25, 0.5, 1). The static response is isotropic, so we use one constant, $K=44\,\kT$." |
| 72–73 | γ1 splay 61.9 ± 2.3, bend 56.0 ± 2.0 (4 seeds) | RESEARCH l.236 (no .txt; data/rot_visc_coupling.txt, a different estimator, gives bend 39–46 at χ 0.5) | match | OK (RESEARCH only) | Add a provenance file. |
| 73 | free ±½ mobility 0.0054 | RESEARCH l.246 | 0.0054 | OK | — |
| 75–76 | density SD 8.1 (Poisson 4.5), Mach 0.84 | runs/activeLength/compressibility/compressibility_results.txt | 8.048, 4.472, 0.84 (one seed) | OK | — |
| 76–77 | k = 8, R 1.43 ℓa: 25 particles per cell at the wall, 14 at the centre | searched RESEARCH and theory *.txt | not found | UNSOURCED | Add a density-profile file or drop the numbers. |
| 85 | seeded starts use the "anisotropic, K1/K3 as measured" director | — | describes what was done | STALE wording | "(computed with the fluctuation ratio $K_1/K_3\approx1.8$; it only sets $t=0$)". |
| 92–94 | ζ 0.06/0.07/0.08: wall 9.88/9.97/9.97; bulk +1.06/+1.01/+1.01; coherent tilt 64.1/63.9/63.5; C 0.97 | T/robust/robust_sets.txt, zeta_ref.txt | exact | OK | — |
| 94–95 | ellipse: vacancies 4.4/3.8/3.4; C 0.38–0.41; Q_b/P 0.0130/0.0128/0.0126; wall law 0.0123 | robust_sets, zeta_ref; Q_b/P in RESEARCH l.1984 only | 4.38/3.78/3.35; 0.40/0.41/0.38; Q_b/P consistent with bulk/perimeter | OK | "at the same q" becomes "at the same ρ" (ρ convention). |
| 101–103 | runs: 1919 (+k), 1655 (−k), 468 (passive) | RESEARCH l.2096 (1919); no file for 1655 or 468 | — | OK / UNSOURCED | Write a manifest count file. |
| 104 | Shapes +k: 675 runs, 3 seeds | T/compare_3v10.txt; SUPERSEDED #14 | 10 seeds, 2250 runs; agrees with 3 seeds | STALE (must-fix) | "10 seeds & 2250". |
| 105 | Shapes −k: 675, 3 seeds | shapes/shape_runs_mirror.csv has 2250 rows (agent B) | 10 seeds exist | STALE | "10 seeds & 2250", if the 10-seed mirror set is used. |
| 106–107 | λ sets "R_eq = 0.5–2 ℓa" | la_lambda.txt | in units of ℓa(2) | STALE | Add "(in units of ℓa(λ = 2))". |
| 113 | channel "winding density q = 0.031" | user decision 26 Nov | ρ = 2m/L = 0.0625 | STALE (convention) | Use ρ; add the m 3–12 series (T/channel/channel_bulk_series.txt). |
| 98–115 | Table S1 lacks the newer sets | runs/chiscan, chi1 (40 runs), rest_pinning2 (63), swirl_thin Test 2 (26), coreflow (10), lamscan_aL (14), Kcalib χ scan | — | AMBIGUOUS | Add a row for each set the revised SI cites. |
| 121–129 | red TODO box | figs/si_alternatives/*.pdf exist; DRAFT B3 recommends panels | — | TODO | see the TODO list |
| 134 | bulk +½ move towards their head 66–72% | RESEARCH l.230 | 66–72% | OK | — |
| 138 | audit ≥ 98% of frames; fails < 30% at ρ ≳ 0.25 | RESEARCH l.987; resolution_results | match | OK | — |
| 141 | cut at 3 or 5 cells changes counts by "a few tenths" | T/channel/layer_profile.txt (agent B) | +½ count changes ≈0.8–1.2 per wall | MISMATCH | Same fix as l.1024. |
| 143–145 | Q_b agrees with the knee "in circles" | TODO box l.127–128 | false at large R | STALE | "in circles with R ≲ 2.2 ℓa". |
| 145 | compared with q = k/P | user decision 26 Nov | ρ = 2k/P | STALE (convention) | Use ρ throughout (l.95, 974–990, 994, 1009). |
| 152–153 | lock tested by the concentration \|⟨e^{i(τ−2ψ_rel)}⟩\| | SUPERSEDED #4; T/chi1/lock_slope_subcell.txt | aliases | STALE (must-fix) | Write "The lock is tested by regressing each defect's tilt fluctuation δτ_j on its angular displacement δφ_j from the frame's regular ring, with sub-cell core positions." |
| 160–162 | escapes use nearest-neighbour links < 3 cells per frame | SUPERSEDED #6; DRAFT A9; RESEARCH l.2258 (synthetic test: NN recovers p_esc 0.61–0.63, the old chain 0.04–0.11, the new tracker 0.96–0.99) | old tracker | STALE (must-fix) | Insert the DRAFT A9 "Tracking" paragraph. Label every rate in the SI with the tracker that produced it. |
| 167–169 | bottom-wall first row missed; 18.03 of 18 | RESEARCH 10-19; commit 27432dd8 | 18.03 | OK, incomplete | Add: core positions are rounded to the grid, and sub-cell positions (zero of the bilinear Q) are used where precision matters. |
| 175–177 | window 0.8–2.2: 510 runs, occupancy 0.997, knee 1.01, knee in 97% | T/si_circles/circles_size.txt | 500 (strict edges) / 510 (two-decimal edges), 0.997, 1.01, 0.97 | OK | — |
| 182–191 | Table S2 | circles_size.txt | all 9 rows match | OK | — |
| 195–196 | k-dependent edges | circles_size.txt | 0.72 (k 2, 5, 6); 0.61/0.64; 0.82–0.96; upper 2.01–2.29 | OK | — |
| 198–199 | escape rates 0.13/0.6/0.7/4.6 per 10³ t.u. | T/circles10/circles10_summary.txt | 0.126/0.599/0.678/4.580 | OK value; tracker AMBIGUOUS | Mid-October file, so the old chain. Recount with the validated tracker or label it. |
| 200–202 | half-integer k: 3, 5, 9 wall +½; k = 1.5 no layer, weak flow | T/halfk/analyse_halfk.txt | 2.93–2.95, 4.87–4.99, 8.97–8.99; k 1.5 wall 0.04, \|circ\| 0.08–0.12 | OK | — |
| 228–229 | lock "mean resultant 0.99, ≈150 000 frames, slope 1.04–1.15"; shapes 0.91–0.97; −½ 0.96 | T/fluct/pinning/tilt_registry_active.txt (0.99, ≈147 k frames, 1.04–1.15); SUPERSEDED #4 | values reproduce, but the test aliases (s = 0 vs 2k−2) | STALE (must-fix) | Write "This concentration (0.99) cannot separate the lock from a common tilt on a regular ring. The discriminating test regresses δτ on δφ about the frame's regular ring, with sub-cell cores (T/chi1/lock_slope_subcell.txt). The slope relative to 2k−2 is 0.90–1.03 in driven passive layers, 0.80–0.86 in crowded active circles and 0.37–0.68 in sparse ones; the static single-defect value falls from 0.97 to 0.57 with d/a. In general dτ/ds = 2(dθ_w/ds − κ)." The 0.91–0.97 (shapes) and 0.96 (−½) concentrations alias in the same way: drop them or re-test. |
| 233 | passive k = 6 tilts +41, −20, −91 | theory report | not re-traced | AMBIGUOUS | Give the primary file. |
| 236–246 | "Site pinning needs splay ≠ bend"; Δ = 9.5; barrier 80–110 kBT; passive < 1 kBT | T/fluct/anisotropy_pinning.txt (79.1–112.4); SUPERSEDED #2; DRAFT A2 | withdrawn | STALE (must-fix) | Retitle "Site selection". Write "With one Frank constant the registry is a free sliding mode with no static preference; the flow fixes the tilt and the lock fixes the positions." Keep the bullets as evidence of selection: the initial-condition test (ic_test_active.txt: D +0.03, resultant 1.00, 8 runs) is OK; the modulated winding (anchmod_results.txt: 0.21–0.27 vs 2.22–4.54 cells) is OK. Add rest_pinning2 (seeded passive rings do not relax to τ = 0 at any spacing, 6.7–33 cells), switch-on, and "positions follow the tilt, slope 1.00, 1454 runs". |
| 247–250 | "elastic minimum at zero tilt"; registry stiffness 19 / 4 / 1.7 / 0.2–0.4 kBT/rad² | T/tiltcrowd/crowd_elastic.txt (ΔK stiffness) | values match, but come from the withdrawn mechanism | STALE | Delete. |
| 252–254 | passive fluctuations match "K3 = 23" within 2–4%; depth within 0.05 | T/fluct/mc_exact.txt (K 23, grid-rounded: tangential 0.77 vs 0.78) | match | AMBIGUOUS | Reword as "the effective bend constant of the fluctuations ($K_3^\mathrm{fl}\approx22$, which includes the director–flow coupling)". |
| 254 | along-wall mobility 0.02–0.03 | T/fluct/mobility.txt | medians 0.025, 0.029, 0.030, 0.032, 0.031, 0.042, 0.048 (k 4–10) | MISMATCH | "0.025–0.05 (0.025–0.03 for k ≤ 8)". Same change in l.812. |
| 255 | normal mobility 0.002 | RESEARCH l.1108 | 0.002 ± 0.001 | OK | — |
| 270–271, 295 | energetics with K = 32.5 one-constant or anisotropic 42/23.1 | T/ejection/ejection_K44.txt (×1.3538) | — | STALE (must-fix) | One constant, K = 44 (or state energies in units of K). |
| 273–274 | validation 183.7 vs 184.0 | tilted_structures.txt | match | OK | ×1.354 if restated. |
| 278 | ejection without flow +180 to +200 (k 4–8: +155 to +200) | ejection_energetics.txt; ejection_K44.txt | K 44: k 6 +244/+256; k 4–8 +210…+257 | STALE | "+245 to +255 kBT (k = 4–8: +210 to +257)". |
| 279 | forced common tilt +375 to +475 (+200 to +510) | ejection_energetics (the low ends are anisotropic rows); ejection_K44 | K 44: k 6 +567…+644; k 4–8 +318…+689 | STALE | "+565 to +645 kBT (k = 4–8: +320 to +690)". |
| 280 | tilting B: −38 to +3 | tilted_structures (one-constant −6…+3; anisotropic to −38) | K 44 one-constant: −8…+4 | STALE | "−8 to +4 kBT". |
| 281 | B cheaper by 175–290 (20–330) | tilted_structures / ejection_energetics | K 44: k 6 −297…−412; k 4–8 −106…−448 | STALE | "300–410 kBT (k = 4–8: 105–450)". |
| 283 | "about twice" | K 44 ratio 2.3–2.5 | holds | OK | — |
| 287–289 | −k: +64 to +181; +350 to +480; cheaper by 196–392 | ejection_neg.txt; K 44 rows | +87…+179; +542…+653; −363…−531 | STALE | Use the K 44 values. |
| 294–296 | Fig. S3(b) "measured anisotropy K1 = 42, K3 = 23.1" | tilted_structures.pdf | — | STALE (figure) | Replot with K = 44, one constant. |
| 304–311, 316–324 | swirl text and Table S3 | T/provenance/swirl_summary.txt; reversals/swirl_tumble.txt, swirl_response.txt | every entry matches (0.211–0.517; 10.02/10.32; 0.897/0.955; λ 1.2 11.51/+0.24/0.495; λ 4 9.99/+1.00/0.964; tilts 28–36, 57–65, 57–68, 75–83; slide 40.2/44.2) | OK | — |
| 327–330 | stick–slip | swirl_response.txt | 0.789→0.404; 375/295; 678/384; −7.20/−7.28 vs −6.82/−6.95 | OK | — |
| 355–362 | passive continuum: C 0.07→0.56; 65–67°; 78–79; 46; Leslie 29.1/36.7; wall band 67.7 vs 66.7; slip 96–101 | T/shear_tilt/scan.txt, profile_dir.txt | 0.07/0.21/0.35/0.56; 64.8–67.2; 78.2/78.9; 46.3; 67.7; 95.9/100.8 | OK (16.5 not located) | Main text l.139 (29°, 22°) is consistent. |
| 370–373 | active continuum disk: 0.92, 0.47, 61.7–62.1, 76.5, 37.1 | scan_active*.txt | not re-traced | AMBIGUOUS | — |
| 374–378 | continuum ellipses, band-only 10.7 | RESEARCH 10-11 | 10.7 | OK | — |
| 379–381 | continuum regimes; spiral order 1.1–1.3, 0.19 | T/shear_tilt/zeta_scan_summary.txt | 1.07–1.29; 0.19; ζ 10 crowded circulation 0.09 | OK | Define "order" (it exceeds 1). |
| 394–397 | τ0 = arccos(1/λ), independent of s, K, γ1 | theory | — | OK | Add "and of χ_HI". |
| 398 | ℓ_E = √(K/(γ1 s √(λ²−1))) | SUPERSEDED #11 | MPCD needs χ_HI γ1 and K 44: 2.3–4.4 cells | STALE | $\ell_E=\sqrt{K/(\chi_\mathrm{HI}\gamma_1 s\sqrt{\lambda^2-1})}$, 2.3–4.4 cells in MPCD. |
| 398–404, 407 | boundary-layer ansatz, Eq. s_tiltcorr | SUPERSEDED #3; DRAFT A8; T/swirl_thin/test2.txt | fails three tests | STALE / WITHDRAWN (must-fix) | Apply DRAFT A8 (keep ℓ_E; drop Eq. s_tiltcorr or present it as an ansatz that fails). |
| 405–407 | flat-wall continuum: 35 runs, ratio 0.97, corr 0.98 | T/shear_tilt/flatwall_scan.txt | far field within ≈1° | AMBIGUOUS | Keep only as a continuum scaling; drop "confirm each step". |
| 407–409 | MPCD d/ℓ_E = 0.5–1.2 | RESEARCH status §2 | 0.3–0.7 | STALE / MISMATCH | "0.3–0.7". |
| 426–429 | Fig. S6(b) against the Eq. s_tiltcorr term | — | — | STALE (figure) | Drop (b) or relabel it. |
| 434 | "shear susceptibility scales the rate, not the angle" | SUPERSEDED #11; RESEARCH 11-23 13:04 (annulus_b2: cos 2α_J = (2−Λ)/λ) | true only for flat shear | STALE (must-fix) | Add the curved-streamline caveat: χ = 0.5 under-rotates the director, which explains the size- and depth-dependent director deficit in circles (T/curvature/). |
| 435–436 | 26–33°; 65.5 vs 63.7, 61.6 vs 61.0 | RESEARCH l.355 | match (θ_L there is 28) | OK | — |
| 438–440 | tilt law 63.0/71.7/74.8/77.9; k 4 71.6/78.1; k 8 70.0/77.5 | tiltlaw.txt, robust_sets, tiltlaw_coherent.txt | k 6 match; k 4 71.7/78.1; k 8 69.8/77.5 | OK (k 8 λ 3: 70.0 vs 69.8, AMBIGUOUS) | Check tiltlaw.txt for k 8. |
| 441–443 | "Below λ ≈ 2 the state breaks down"; 8.9/+1.6/0.75, 8.2/+1.9/0.61, 7.5/+2.3/0.42 | robust_sets (8.88/+1.57/0.75; 8.18/+1.92/0.61; 7.47/+2.27/0.42); tiltlaw_coherent.txt; SUPERSEDED #9 | values OK | STALE wording (must-fix) | "Below λ ≈ 2 occupancy and coherence fall gradually, but a partial common tilt remains. In coherent frames the tilt approaches arccos(1/λ) (k = 6: 53.1° at λ 1.5 vs 48.2°; 47.1° at 1.2 vs 33.6°), and defects do not sit at homeotropic sites (fraction with \|τ\| < 15°: 0.05–0.10). Fig. S7(a) averages over all frames." |
| 442–443 | fine-output escape rates 0.03/0.21/0.39 | lowlam_fine (old chain) | not re-traced | AMBIGUOUS (tracker) | Recount or label. |
| 445–453 | λ–size table | T/energetics/tiltlaw_lamsize_byR.txt | all 15 cells match | OK | Header λ 1.75 is "1.8" in the source; R_eq labels use ℓa(2). |
| 458 | residuals +3.0/+1.2/−0.7/−2.5 | tiltlaw.txt | match | OK | — |
| 459–460 | (i) +16° from the boundary-layer term | DRAFT A8 | ≈14° with χ; withdrawn | STALE | "≈14° with χ_HI γ1 and K 44; fails direct tests". |
| 460–462 | (ii) 32.8/29.9/31.1; 61.5–64.8 | RESEARCH l.176, l.251 | match | OK | — |
| 462–463 | (iii) splay ≠ bend +2–3° | SUPERSEDED #2 | withdrawn | STALE | Delete. |
| 466–469 | 64.6→44.2; spacing collapse; 64/60/42; passive 69→54 | NUMBERS.md; T/tiltcrowd/crowd_onset.txt | match (fit: 65.0 − 93 e^{−a/5.0} gives 42.1 at a = 7) | OK | Add "continuous and saturating, τ ≈ 65.0° − 93° e^{−a/a0}, a0 ≈ 5 cells". |
| 471–476 | "What it is not": density 40 50.4/50.4, 27% vs 74% | T/robust/density40.txt | match; the k 16 partner is "rho 0.16" (> 0.15) | OK / AMBIGUOUS | Note ρ 0.16. Delete "Not the finite-shear correction, which is positive" (it rests on the withdrawn ansatz). |
| 478–483 | "What orders it": d√s ∝ d/ℓ_E; fits 20+107 / 24+59 | T/provenance/dsqrts_exit.txt (match); SUPERSEDED #5 (T/Uscan/chiscan_tilt.txt: 47°/unit at χ 0.5 vs 5° at χ 1; T/chi1/chi1_compare.txt: drop 3–4× smaller at χ 1) | fits OK | STALE interpretation (must-fix) | Call it "an empirical ordering at χ_HI = 0.5" and add the χ = 1 counter-evidence. The λ numbers (62.5/47.6 … 78.0/77.4) are OK. |
| 485–491 | "A torque balance on the registry": elastic pull, K1/K3 0.55/1.82, MPCD K1 > K3 | SUPERSEDED #1, #2 | withdrawn | STALE (must-fix) | Delete. Replace with the current picture, marked as HYPOTHESIS where it is one: crowded layers lock to twice the field just behind the layer; sparse layers follow the near-wall shear plus an overtilt that grows with shear depth (Test 2, T/swirl_thin/test2.txt). Add the coreflow result (crowded cores respond 6–7× less to the same inward flow; T/coreflow/coreflow.txt). |
| 493–501 | continuum regimes: d/ℓ_E 1.2–1.7 / 0.42–0.53 "bracketing MPCD 0.5–1.2"; drop 7.9 … 10.7 | zeta_scan_summary.txt (match); RESEARCH status §2; RESEARCH 11-24 CORRECTION (turbulence) | MPCD now 0.3–0.7 | STALE (bracketing) | Drop the bracketing sentence and "needs no turbulence". Add that continuum crowded layers are far more stable than MPCD (T/Uscan/ktest_escape.txt; SUPERSEDED #15). |
| 506–508 | Fig. S7(a): "below λ = 2 … the mean is not a flow-aligned tilt" | SUPERSEDED #9 | — | STALE (figure) | Add the coherent-frame tilt (tiltlaw_coherent.npy). |
| 513 | Fig. S8(b) "3 seeds" | — | 10 seeds available | STALE (minor) | Regenerate or keep the label. |
| 518–519 | Fig. S9(c): "correction term of Eq. s_tiltcorr" | — | — | STALE (figure) | Drop (c). |
| 524–525 | sign convention 66–72% | duplicates l.133 | — | REDUNDANT | Delete. |
| 530–532 | Stokes model: 48–72%; bulk 47–73%; two-vortex 0.87–0.91 | T/dirstokes/fit_dir.txt | R² 0.48–0.72; 0.47–0.73; 0.87/0.89/0.90/0.91 | OK | — |
| 532 | point forces explain 6–21% | searched dirstokes, RESEARCH | not found | UNSOURCED | Give the file. |
| 537 | effective boundary from "0.34 of the site spacing" | T/effbc/effective_bc.txt | modulation < 0.1 rad beyond 0.25 ℓ; c = 90 + τ/2 exact | AMBIGUOUS | "0.25" or cite the 0.34 criterion. This is the effective-boundary result SUPERSEDED lists as new; it is already here. |
| 540–543 | onset 0.4–0.6; spiral 74–87 vs 122; annulus 0.6–0.9 | stability/, not re-traced | — | AMBIGUOUS | — |
| 545 | layer at 0.002–0.004 of fluid speed (0.13–0.16) | RESEARCH l.440 | match | OK | — |

## Part B: S10 to S12 (lines 565 to 872): Elongated cavities, Elastic shielding, How a wall defect leaves

| line | claim (short) | source | value found | verdict | proposed fix |
|---|---|---|---|---|---|
| 566 | 675 runs, 3 seeds | T/shapes/shape_runs.csv (2250 rows) | 2250 runs, 10 seeds | STALE | "2250 active runs (10 seeds)" |
| 567 | 10⁴ t.u. each | input.json not checked | — | UNSOURCED | confirm |
| 570 | transition at aspect 1.25–1.37 | T/shapes/phase_shapes.txt | 1.25–1.37 | OK | — |
| 571 | ≤ 0.17 vacancies; coherence 0.92–0.94 | shape_runs.csv (10 s) | ≤ 0.16–0.17; 0.91–0.94 | OK | — |
| 571 | bulk ≈ +1 below the transition | shape_runs.csv (10 s) | Q_b 0.71–0.89 | MISMATCH | "bulk 0.7–0.9" (the 4-cell band undercounts; see TODO 1) |
| 572–573 | coherence ≈ 0.45; counter-rotation 32–84%; ≈1/3/4.5 vacancies; bulk 1.1/1.8/2.5 | shape_runs.csv (10 s, aspect ≥ 1.6) | 0.46–0.49; 0.32–0.84; 0.91/2.69/4.36; 1.05/1.77/2.47 | OK | Say these are separate medians. |
| 573 | local lock 0.91–0.97 | shape_runs `lock` column | 0.914–0.974 | STALE (aliasing, SUPERSEDED #4) | "the common tilt survives locally"; or a sub-cell slope test |
| 574–575 | passive ε 1.5 12 → 10, C 0.62–0.77; ε 2 10–11 | RESEARCH l.380 | same | OK | — |
| 579 | escapes 3–7× more frequent in elongated cavities | T/compare_3v10.txt (validated) | ×4–32 (0.158/0.005 … 0.009/0.0025) | STALE (must-fix, A11) | "4–30 times more frequent at aspect ≥ 1.4 (0.009–0.16 vs 0.002–0.005 per 20 t.u., falling with density)" |
| 579–580 | aspect 1.2: tips 0.014 vs flanks 0.003 | recheck4.csv (validated) | tip 0.012, mid 0.003, flank 0.004 | STALE (qualitatively holds) | "0.012 vs 0.004"; "from aspect ≥ 1.4 every region leaks alike" |
| 580 | vacancies follow escape rate (corr 0.88/0.62) | kinetics_carriers_summary (old chain) | 0.88/0.62 | STALE (tracker) | recompute or drop |
| 581 | refill equal in every shape (0.86–1.07) | recheck4_summary.txt | circles 0.006–0.019, elongated 0.055–0.124 per bulk +½ per 20 t.u. | STALE / INVALID (must-fix, A11) | "Refill is not starved: per bulk +½, entries are 5–10× more frequent than in circles and fall only ≈2× with crowding, while exits fall ≈18×." |
| 582 | per-vacancy incorporation 0.5–0.6 | old chain | — | STALE | drop or recompute |
| 583 | 1–5% of bulk +½ paired | kinetics_carriers_summary paired_fr | 0.010–0.059 | MISMATCH (minor) | "1–6%" |
| 584 | mean \|x\|/A 0.39–0.42 | same, unp_x | 0.37–0.47 | MISMATCH (minor) | "0.37–0.47 (uniform ≈ 0.42)" |
| 584 | bulk −½ 0.1/0.9/2.4 vs 0.4/1.9/3.9 | same | 0.11/0.86/2.39 vs 0.44/1.93/3.91 | OK | — |
| 585–587 | no cascade: 0.85–0.95; 1.04–1.09; circles 1.1–1.7; escape rate does not rise with vacancies | T/avalanche/avalanche.txt (NN chain) | match | STALE (tracker) | recheck or label old chain (dsqrts_exit.txt: the rate falls with vacancies; consistent) |
| 588 | 5.4 M samples | selfprop/selfprop.txt | 5 435 504 | OK | — |
| 589–591 | pull −0.9…−1.2 vs −0.07…−0.22; wells 1.6–2.5 vs 0.36–0.73; tips 0.42 | selfprop/restoring.txt (d 2.75 bin) | −0.94/−1.22/−0.95 vs −0.22/−0.11/−0.07; 2.31/2.54/1.60 vs 0.73/0.58/0.36; 0.42 | OK values; STALE tracker (NN chain drops fast movers) | recompute or caveat; give the bin "2.5–3 cells" |
| 592–593 | depth 1.44 vs 1.37; explains 21% | selfprop.txt | 1.43–1.45 vs 1.35–1.38; 21% | OK; STALE tracker | recompute the 21% |
| 594 | tip wells ≈ 8% shallower vs 25–35% measured | RESEARCH l.407 | measured ε 1.5 25–34%, ε 2 14–21% | MISMATCH + premise stale | "14–34%"; tip weakness is no longer a validated result |
| 598–600 | activity layout: band-only ε 2 10.6, C 0.85; all 7.1/0.44; bulk-only circle 7.9/0.51; continuum 10.7 | RESEARCH 10-11 13:45 only | same | OK (RESEARCH only) | write a summary .txt |
| 602–603 | central swirl 6–10× passive threshold; wall 7.2–7.5, 7.3; C 0.63–0.65, 0.35–0.37 | overnight/swirl_ellipse_strong_summary.txt | match; A 0.06–0.1 vs threshold 0.003–0.01 = 6–33× | AMBIGUOUS | "6–10 times the passive ejection forcing A = 0.01" |
| 604–610 | near-wall 0.09–0.17 vs ≈0.5; whole-cavity swirl (0.14–0.50; 7.4–8.1 → 9.5; C 0.92–0.94; +1.25; ε 2 0.07–0.22, 0.38–0.45, 7.0–7.4 → 7.5–7.8; v_rms +⅓) | robust/swirl_ellipse_wall.txt; robust_sets | all match | OK | — |
| 629–634, 638 | vortex crossings 1.27–1.42, 1.26–1.38, CV 0.03–0.04; extra length 0.58–1.10 CV 0.17–0.18; L_x 2.3–4.6 CV 0.26; drift; "3 seeds" | shapes/vortex_collapse.txt (3 s) | match; CV 0.173/0.185 | OK; MISMATCH minor; STALE seeds | "CV 0.17–0.19"; rerun on 10 seeds |
| 643–647 | λ ellipse: 2.61 ± 0.08, 2.04 ± 0.01; 2.8/2.1; +2.0…+2.4; C 0.28–0.44; v_t 0.05–0.12 vs 0.35; 2.01–2.08 | robust/lambda_ellipse_6seeds.txt; robust_sets | exact | OK | — |
| 656 | one-constant K = 32.5 | bulkdyn/shielding_layer.txt | K 32.5 | STALE (K) | K = 44 and ×1.354 on every kBT below (exact: linear in K), or quote in units of K |
| 661 | ideal ring 1.4 kBT | review_shielding.txt 1.4 (mean depth) vs shielding_layer.txt 1.6 (figure, main text) | 1.4 / 1.6 | MISMATCH with main l.173 | Use 1.6 in both (K 44: 2.2). |
| 662–664 | 703 frames; 17 (14–21); s.d. 1.7°; 2.4; 16.8; ±0.5/±1 cell → 7/13 | review_shielding.txt; RESEARCH l.1795 | 17.0 [13.7, 20.8]; 2.4; 16.8; 7/13 | OK (K) | K 44: 23 (19–28); 3.2; 22.7; 9.5/18 |
| 665–666 | vacancy 143, extra 140; 28/28 | bulkdyn/vacancy_field.txt | 143.0/139.9; 1.00 | OK (K) | K 44: 194/189 |
| 669–670 | DDG 4–5× sooner; 20/32/77 vs 84/188/338 | bulkdyn/ddg.txt (old track) | ratios 4.2/5.9/4.4 | MISMATCH minor; tracker AMBIGUOUS | "4–6 times"; add pooled 22 vs 99 t.u. (main l.180) |
| 670 | 3.9× in the 10-seed sweep | RESEARCH l.1895 (26 vs 102 t.u.) | 3.9 | OK (RESEARCH only) | cite 26 vs 102 |
| 670–672 | another defect 56–79%; 2.5 spacings; ≈2 sites per 40 t.u.; elongated no coupling | ddg.txt; vacancy_field.txt | 0.56/0.68/0.79; 2.5; entering +½ 0.45–0.59 vs ring 1.78–2.21; 14 vs 16 | AMBIGUOUS (l.671) | "the layer circulates ≈2 sites per 40 t.u.; entering +½ slow to ≈0.5 before entry" |
| 675–676 | ideal ellipse 14 (27); even-7 27; measured 176 (227) | shielding_layer.txt; review_ellipse.txt | 14.0 (26.8); 27.5; 175.6 (226.7) | OK (K) | K 44: 19 (36); 37; 238 (307) |
| 677 | layer force 7.2 vs 6.0; 2.2 vs 2.0 | RESEARCH l.1815 only | same | OK (RESEARCH only, K) | K 44: 9.7/8.1; 3.0/2.7 |
| 678 | 3.4 vs 4.95 tip defects | review_ellipse.txt | 3.38 vs 4.95 | OK | — |
| 679 | 65 (21); 75 next to gaps | RESEARCH l.1771 (65, 21); 75 not found | — | OK / UNSOURCED (75; searched bulkdyn/*.txt, RESEARCH) | source the 75; K 44: 88 (28), 102 |
| 681–682 | mirror 0.3; 4.9; 27.5; 12–15 wall defects; 116; 167 (172) | shielding_mirror.txt; review_ellipse.txt | 0.3; 4.9; 27.5; circle 12–15, ellipse 11–16; 115.9; 167.3 (171.8) | MISMATCH minor (11–16) | "11–16"; K 44: 0.4; 6.6; 37; 157; 226 (233) |
| 707–708 | depleting = 11–12% of escapes | T/kickout/depleting.txt (2 t.u. NN chain) | 11%/12% | OK value; tracker caveat | add "(selected with the nearest-neighbour chain)" or re-pick |
| 709 | ≈1640 depleting escapes (shape sweep) | etsg_shapes_reg.npy | 1434–1444 (≤ 10 per run, 207 runs) | MISMATCH | "≈1440 (up to 10 per run, 207 runs)" |
| 710 | 12 runs (jet); 36 runs, 411 escapes | regsplit_ff36.txt | 190 + 140 + 81 = 411 | OK | — |
| 713 | "point-defect model, anisotropic" | SUPERSEDED #1; etsg_K44 | — | STALE (must-fix) | "one constant, K = 44", with the numbers below |
| 716 | F0 ≈ −11 to −14 kBT/cell at every aspect | etsg_shapes.txt (aniso) | ≥ 1.4: −11.1…−14.4; circles to −17.3; ε 1.2 −8.5 | STALE + AMBIGUOUS | K 44: "≈ −14 to −17 at aspect ≥ 1.4 (−11 to −21 over all aspects)" |
| 718 | E6 drops 8–12 kBT | etsg_shapes.txt | 7.4–9.0; 11.8 circles | STALE (K) | K 44: "7–9 kBT (13 in circles)" (as computed by the sub-pass from the K44 npy) |
| 719 | escape sites 4–5 kBT cheaper; ≈10 at 2.5; 10–15% of barrier | etsg_shapes.txt | 4.0/5.0/5.1; 10.5; 4–5/75 = 5–7% | STALE + MISMATCH (%) | K 44: "5–8 kBT (15 at aspect 2.5), 5–8% of the barrier (14% at 2.5)" |
| 732 | cos τ 0.14 → 0.72 | selfflow_ff12.txt | 0.141 → 0.716 | OK | — |
| 733 | core inward flow "only from ≈ −20 t.u." to 0.24 | selfflow_ff12.txt | 0.04 by −30, 0.049 at −20, 0.228 at 0 (excess 0.239) | AMBIGUOUS | "rises slowly from −40 and steeply from −20 t.u., to 0.23" |
| 733–737 | ring −0.01…−0.02; u_jet 0.32; 0.23 vs 0.24; ≈0.05 lower; velocity 0.08/0.34 | selfflow_ff12.txt | −0.002…−0.025; 0.317; 0.227/0.239; 0.05–0.07; 0.075/0.337 | OK | — |
| 747–751 | 38 565 samples; jet 0.36–0.40 vs 0.32; g 0.30–0.33/0.58/0.86/≈1 | energetics/jetmap_ff12.txt | exact | OK | add "(0.43–0.47 in ovals)" so main l.165 "30–45%" is covered |
| 752 | 0.40 cos τ g(d); 0.056 vs 0.055 | RESEARCH l.1133 only | same | OK (RESEARCH only) | write to .txt; use the same control number as l.828 |
| 762–767 | lobe values; −0.051 vs +0.02; escaper lobes 0.03…0.46, 0.7; controls 0.07–0.14; 2.2 cells; core −0.033 → −0.003 | vortdef_ff36.txt | all match; deepest 0.71 | OK (minor) | "0.71–0.86 deeper" |
| 775–780 | Q = 0 lines: 0.85 vs 1.38; −½ +0.26, 2.2; wall 48–72% vs 30–40%; 60/61–66/89/91–94%; 0.25; 63% | qcrit_ff36s25.txt | …; 47–70% vs 31–41%; … | MISMATCH minor (l.776) | "47–70% … 31–41%" |
| 781–785 | \|Q_n\| 0.3–0.4; 64%; 61–65% vs 42–51%; 45% | RESEARCH l.1692 only | same | OK (RESEARCH only) | dump to .txt |
| 811 | α, β, μ_n 0.0016 ± 0.0004 | forcefit_ff36.txt | exact | OK; STALE K (F0 anisotropic) | K 44: μ_n ≈ 0.0012 |
| 812 | free mobility 0.0054; along-wall 0.02–0.03 | mobility/pair_mobility.txt (μ = s/2πK, K 32.5); fluct/mobility.txt | 0.0054; along-wall 0.025–0.048 | STALE K + MISMATCH (range, see l.254) | K 44: 0.0040; along-wall "0.025–0.05"; ratio statements unchanged |
| 814 | μ_n F0 ≈ −0.02 | forcefit_ff36 | −0.018…−0.020 | OK (K-invariant) | — |
| 818–825 | budget table | forcefit_ff36.txt | match after rounding | OK | Table has no caption: add one. |
| 828 | closed law: R² 0.21 vs 0.30, same μ_n; controls 0.044 vs 0.044 | RESEARCH l.1134 (ff12): R² 0.22, μ_n 0.0027 ± 0.0010; 0.044 prediction not in a file | — | MISMATCH / UNSOURCED | "R² 0.22 vs 0.30, μ_n 0.0027 ± 0.0010"; source the 0.044 |
| 835 | tips leak 2–2.5× faster than flanks | recheck4_summary.txt | tip/mid/flank 0.145/0.163/0.175 (similar) | STALE / INVALID (must-fix, A11) | "Per wall defect, tips and flanks leak at similar rates at aspect ≥ 1.4 (0.145, 0.163, 0.175 per 20 t.u. at ρ 0.04); only the most curved quartile shows a ×1.4 excess." |
| 835 | aspect 1.2: 61 tip vs 5 flank escapes | not found; etsg_reg: 90/44/8 | — | UNSOURCED | "90 tip vs 8 flank depleting escapes" |
| 836 | ≈40% of escapes at tips | etsg_reg 543/1271 = 43%; recheck4 49–61% (≈ share of sites) | — | AMBIGUOUS | "about their share of the sites" |
| 838–840 | ctl cos τ 0.46 vs 0.25–0.29; 73.5 vs 75.9; flanks 7–9 kBT cheaper | etsg_reg.txt | 0.46–0.47 vs 0.25–0.30; 73.51/75.90; 9.4/7.3 | OK; STALE K | K 44: 95.9 vs 99.8; 10–12 kBT |
| 841–842 | 190/140/81; 0.82–0.90; 87–91%; μ_n tip 0.0005 vs 0.0024–0.0027 | regsplit_ff36.txt | exact | OK | μ_n K-scaled |
| 850 | ovals 405 runs | 3-seed count | 1350 now | STALE | "1350 (10 seeds)" or "3-seed subset" |
| 852–853 | lobes 0.08/0.20/0.55; 92%; jet match; refill 81–89 kBT; g ≈ 0.45 | vortdef_oval, qcrit_ovals25, selfflow_oval, steadyE_oval (aniso), jetmap_oval | match; 0.43–0.47 | OK; 81–89 STALE K | K 44 (steadyE_oval_K44): "111–122 kBT" |
| 855–861 | bulk-only route: 10 runs; 0.2–1.0; circulation 0.016–0.03 vs 0.13; Q_n −0.5…−0.65; 20–28%; cos τ ≈ 0.2; c = +0.05 ± 0.014 | RESEARCH l.1198–1203; jetmap_bulk (0.19–0.28); selfflow_bulk; forcefit_bulk (+0.0524 ± 0.0138) | match | OK (minor "19–28%"; n = 5–13 events per set, say so) | — |
| Figs. S13–S15 (618–626) | fig_shapes_mech (a) escape rate, (c) cascade; fig_restoring | old-chain data | — | STALE (figure) | regenerate with the validated tracker, or caption as old chain |
| Figs. S19–S21, S24 (fig_etsg_shapes, fig_etsg_reg) | anisotropic energetics | — | — | STALE (figure) | repoint plot_etsg*.py to the K44 npy |

## Part C: S13 to S16 (lines 873 to 1053): Mirror control, Steady state and wall law, Layer vs bulk, Movies

| line | claim (short) | source | value found | verdict | proposed fix |
|---|---|---|---|---|---|
| 877 | same 675 cavities, 3 seeds | shapes/shape_runs_mirror.csv (2250 rows) | 10 seeds | STALE | "the same 2250 cavities (10 seeds)" |
| 878–881 | +½ loses 2.0 (up to 4.7); −½ 0.05; −½ gains up to 0.9; Q_b 0.8 → 1.1; circulation 0.86 → 0.09, 0.66 → 0.11 | shapes/mirror_summary.txt (3 s); 10-s recompute | 1.99 (10 s 2.01); 4.65 (4.67); 0.05; 0.84/0.90 (10 s 0.93/1.02); 0.77 → 1.13; match | OK | optionally "up to 0.9–1.0" |
| 879–880 | escape 0.017 vs 0.0006 per 20 t.u., ≈30× | mirror_summary (old chain) | validated mirror10: strict 0.0097 vs 0.0004 (26.8×); 6-cell 0.0375 vs 0.0017 (22×) | STALE (must-fix) | "0.0004 vs 0.0097 per 20 t.u. (≈25× lower: 26× strict, 22× with the 6-cell criterion; validated tracker, 10 seeds)". Same change in main l.190. |
| 883–884 | 13.5 of 14 at R ≈ 1.25 ℓa; 13.0 at aspect 2; unique from 12 and 14 | provenance/neglayer_summary.txt | 13.39–13.65; 12.86–13.12 | OK | — |
| 884 | bulk charge +0.5 to +0.7 | neglayer_summary | circles +0.65…+0.79; ε 2 +0.41…+0.53 | MISMATCH | "+0.65 to +0.8 (circle), +0.4 to +0.5 (aspect 2)" |
| 885–886 | full 2 for ρ ≳ 0.09 at R_eq ≥ 1.5 (1.8–2.1; 2.0 at R_eq 2); sparsest 0.1–0.3 | mirror_tilt/mirror_budget_by_rho.txt | 1.81–2.04; 2.03; 0.12/0.27 (10 s 0.15/0.29) | OK | — |
| 886 | −½ restoring −1.8 to −2.1 (active ellipses, 2 seeds); passive −2.6 | selfprop/restoring_mirror.txt | −1.79…−2.13; −2.57 | OK (old-chain depth drift; same caveat as l.589) | — |
| 890 | best of 24 relations, concentration 0.96, zero offset | RESEARCH 10-19 12:55 | same | OK (RESEARCH only); concentration measure aliasing (SUPERSEDED #4) | Keep the "best relation" result; drop or qualify the concentration. |
| 894–895 | sign follows circulation 94% (+½ 100%); ≈10° (+½ 59°); per half 79%, 9.5°; rest coherence 0.1 | mirror_tilt/tilt_sign_summary.txt; RESEARCH | 0.94/9.8°; 1.00/59.0°; 0.79/9.5; 0.10–0.12 | OK | — |
| 898–899 | small cavities saturate ≈ 1.3; +k holds exactly 2k−2 for k = 2–10 | mirror_budget_by_rho (1.24–1.33); NUMBERS | — | OK, needs scope | add "for 0.8 ≲ R/ℓa ≲ 2.2" |
| 900–903 | traffic: 4–6×; 60–65 vs 70–95; ≈90 t.u.; 56–58%; 1100–1350 t.u.; 38–58% annihilation; 41–57% lost | mirror_tilt/pair_summary.txt (mutual NN < 3 cells, 3 seeds) | 4.1–5.7×; 61–64 vs 71–93; 89/96; 56/58; 1109/1356; 38–58; 41–57 | OK values; STALE tracker, no validated recount | recount, or state "mutual nearest-neighbour linking, 3 seeds" and keep the "lost tracks may be tracker losses" caveat (l.920) in the text |
| 904 | pull-back −1.7 (k −6) vs −8.2 (k −12) | restoring_mirror | −1.74/−1.67 vs −8.23/−8.02 | OK | — |
| 906–913 | Table S5 (mirror vs ρ) | mirror_budget_by_rho + pair_summary | every entry matches (3 s); 10 s extra 0.29/1.33/2.06/2.01–2.02 | OK; seeds STALE | "3 seeds" → 10, or keep it explicit |
| 915–918 | seeded −k starts: all values | runs/negseed2/summary.txt | all match; "sweep" = 3 s | OK | — |
| 927 | Fig. S27(c) escape "deeper than 6 cells", 3 seeds | old chain | — | STALE (figure) | regenerate from mirror10/mirror_esc.csv |
| 934–941 | λ test: cos τ 0.19 → 0.14; depleting 0.65 → 0.066; v_rms 0.57 → 0.70; exits 2.81 → 0.46; entries 3.61 → 0.98; wall 7.1/7.65 vs 10 | energetics/lambda_B.txt, turnover_B.txt | 0.191 → 0.143; 0.647 ± 0.225 (14 events) → 0.066 ± 0.046 (**3 events**); 0.566 → 0.701; 2.81/0.46; 3.61/0.98; 7.14/7.65/9.98 | OK values; STALE tracker; small n | recount with the validated tracker; give event counts (λ 2: 4 runs, λ 4: 8 runs; 3 events at λ 4) |
| 942 | exchange halves | RESEARCH 10-12 | — | OK (RESEARCH only, old tracker) | — |
| 952 | refill lowers energy 80–100 kBT; in 75–100% of frames; ejection 50–85 kBT | energetics/steadyE_A.txt, steadyE_oval.txt (anisotropic) | −81.9…−98.7; P 0.75–1.00; 51–85. K 44 (steadyE_A_K44): −110…−123 (λ 2), min ejection 67–89, mean 86–114 | STALE (must-fix) | "lowers the Frank energy by 110–125 kBT (λ = 2, K = 44) … ejecting costs 70–110 kBT". Same change in main l.169. |
| 953 | circle extra wall defect −28 kBT | steadyE_A circle | −27.8; K 44 −41.6 | STALE | "−42 kBT" |
| 954 | bulk +2.2 to +2.5 | lambda_B | +2.18…+2.45 | OK | — |
| 955–956 | 49 runs, ≈195 000 frames; 1.9×/0.9× | perdef_ff36.txt | 49, 194 513; 1.92/0.90 | OK; STALE tracker | add "aspect 1.4–2, λ 1.2/2/4, k = 6" |
| 958 | 0.12 cell per unit charge | perdef_ff36 | −0.124 | OK | — |
| 961 | exits 0.068/0.050/0.037/0.028 (0/1/2/5 vacancies) | provenance/dsqrts_exit.txt | 0.0676/0.0504/0.0368/0.0281 (λ 2 only: 0.065 → 0.026) | OK values; STALE tracker (perdef chain), no validated recount | recount, or label "nearest-neighbour chain" (also main l.170) |
| 963 | vacancy binds neighbours 8–10 kBT | avalanche/vacancy_binding.txt (K 32.5 / aniso) | +9.6 | STALE (K) | "≈13 kBT (K = 44)" |
| 965 | entry flux 0.11 → 0.39 | perdef_ff36 | 0.109 → 0.394 | OK (old tracker) | — |
| 967–968 | seeded 10/7/4 → 7.2 ± 0.1, bulk +2.4, 300–700 t.u.; circles 12/6 → 10, +1.0 | RESEARCH 10-12 16:00 (runs/hysteresis, no summary file) | 7.16/7.17/7.24; +2.39–2.43; 10.00/9.92 | OK; UNSOURCED as a file | write runs/hysteresis/summary.txt |
| 973–974 | 675 runs; q = k/P 0.019–0.072 | energetics/perlength.txt (3 s) | 0.018–0.073 | STALE (seeds, convention) | "2250 runs (10 seeds); ρ = 2k/P from 0.04 to 0.14"; rerun perlength.py on 10 s |
| 977 | 0.0052/0.0060/0.0092/0.0098–0.0103 | perlength.txt | exact | OK | — |
| 978 | Q_b ∝ area^0.47 | RESEARCH 10-13 only | 0.47 | UNSOURCED (searched energetics/, provenance/) | add to perlength output |
| 979 | at q ≈ 0.03: 0.0122, 41%, 60% kept | provenance/perlength_qbins.txt | 0.0122, 0.406; 60% only in RESEARCH | OK | "at ρ ≈ 0.06" |
| 980 | channel 0.0132 ± 0.0004, ≈8% higher | hard-coded in perlength.py; channel/channel_bulk_series.txt m 6: 0.0130 ± 0.0005 | — | STALE | "0.0130 ± 0.0005 (≈7% higher)" |
| 980 | released fraction 0.61 → 0.11 | perlength_qbins | 0.607 → **0.103** | MISMATCH (main l.185 already says 0.10) | "from 0.61 at ρ = 0.04 to 0.10 at ρ = 0.14" |
| 981 | circle +0.99, +1.02, +1.03 | RESEARCH 10-13; perlength by R_eq | ≈0.99/1.03/1.03 | OK | — |
| 983–984 | c ≈ 0.012 at low q; "channel gives its largest value" | perlength_qbins; channel_bulk_series (m 3, ρ 0.031: 0.0115 < cavity 0.0121 at ρ 0.04) | — | STALE / AMBIGUOUS | "c(ρ) ≈ 0.012 at low ρ"; drop "largest value" |
| 988–990 | Fig. S28 caption: 675 runs; colour q; channel q = 0.031, mean of W 20/40/60 | fig_perlength (old) | — | STALE (figure) | regenerate with ρ bins and the m 3–12 channel series (cf. prl/figs/fig4_shapes_candidate_rho.*) |
| 994 | channel q = 0.031 | channel_bulk_series | ρ = 2m/L = 0.0625 | STALE (convention) | "ρ = 0.0625" |
| 995 | release 41–43% at W 20/40/60 | channel_bulk_series W 40 only (39%/46% for 2 seeds); perlength.py docstring 0.39–0.46 | W 20/60 in no .txt | UNSOURCED (partly) | "39–46%" or write a channel summary |
| 995 | L = 768: 42%; vortex wavelength 1–1.5 W | RESEARCH 10-14; channel/vortex_row.txt (1.48 W, 1.28 W) | match | OK | — |
| 996 | "holds down to W ≈ 18 and breaks down at W = 12–14" | channel/channel_narrow.txt | W 18 42%; W 14 s1 11.95/11.98 per wall, bulk +0.02 (laminar), s2 32%; W 12 18–20% | STALE (must-fix, SUPERSEDED #13) | "holds down to W ≈ 18. Narrower channels can go laminar and re-screen the walls: at W = 14 one seed holds 11.95 of 12 per wall (bulk +0.02), the other releases 32%; at W = 12, 18–20%." |
| 999–1003 | pressure-driven channel: 0.19–0.24; 11.9 of 12, C 0.96, 63°, +0.07; ≈7 per wall, 42%; 8.2–11.4; 95–99%, 0.05–0.06, 0.6; C 0.51–0.68; 6.6–7.5; passive 0.064 | channel/flow_compare.txt, pressure.txt | all match | OK | — |
| 1000 | near-wall flow ≈ half the rms speed | not in flow_compare/pressure/net_flow | — | UNSOURCED | add or drop |
| 1015 | red \todo | — | — | TODO | see the TODO list |
| 1021–1023 | ≈6 +½ per cell of depth; tail 1.1 → 0.6; mobility 1.1–1.4 / 2.0–2.7 / 3.2–3.6 | channel/layer_profile.txt | 5.64–6.00 (both walls pooled); 1.15/1.05 → 0.45–0.57; 1.12–1.41/2.00–2.69/3.00–3.61 | OK (minor) | "both walls"; "3.0–3.6" |
| 1024–1025 (and 141) | moving the cut to 3 or 5 cells changes counts by "a few tenths" | layer_profile (3–4 bin 2.22/2.47, 4–5 bin 1.53/1.55 per frame, both walls) | ≈0.8–1.2 +½ per wall | MISMATCH | "changes the wall +½ count by ≈0.8–1.2 per wall" (or compute the net-charge sensitivity) |
| 1026 | first row 0.21 vs random 0.25 | layer_profile | 0.204/0.208 | OK | — |
| 1042–1050 | movies S1–S7 | si_movies/README.md; lambda_B; channel_bulk_series | S1 10.01/+1.00; S3 +2.51; S5 39% | OK | S6 lower-panel titles overlap (l.1052): fix the movie. S6 claims the continuum "keeps the same tilt for both"; the continuum drop is 7.9–10.7° at ζ 3–8, so check that the movie's run has no drop. |
| 1053 | "X_topological_current_W24.mp4 belongs to the channel paper" | T/channel/CURRENT_WITHDRAWN.md | withdrawn | STALE (must-fix) | Delete the sentence and remove the file from reports/paper/si_movies/. |

## Consistency with the main text (main_v2.tex)

| main l. | main says | SI says | verdict | fix |
|---|---|---|---|---|
| 72 | K1 ≈ 42, K3 ≈ 23 | l.71 same | both STALE | DRAFT A1 in both |
| 74, 188 | 675 runs | l.104, 566, 877 same | both STALE | 2250 / 10 seeds |
| 89 | 510 runs, 0.997, 1.01 | l.176 same | OK | — |
| 96 | lock mean resultant 0.99 | l.228 same | both STALE | fluctuation-slope wording |
| 98–99 | barrier 80–110 kBT | l.236–246 same | both STALE | DRAFT A2 |
| 107 | Fig. 2(a) lines K1/K3 = 1.82 | Fig. S3(b) same | both STALE | DRAFT A3 |
| 113 | 375–475 and 180–200 kBT | l.278–279 same | both STALE (K) | K 44: 565–645 and 245–255 (ratio ≈ 2.3–2.5 still "about twice") |
| 115 | coherence 0.90–0.98 | Table S3 0.897–0.978 | OK | — |
| 130 | elasticity alone ≈35° | not in SI | main STALE | DRAFT A4 |
| 139 | 29° / 22° | l.361 96–101 vs 67/79 | OK | — |
| 140–141 | 63.0 … 80.4 | l.440 same | OK | — |
| 141 | "below λ ≈ 2 the state breaks down" | l.441 same | both STALE | tiltlaw_coherent wording |
| 144 | crowding drop "ordered by d/ℓ_E" | l.478–479 same | both STALE | empirical ordering at χ 0.5 only |
| 145 | 15° at λ 2, < 1° at λ 6 | l.482–483 62.5/47.6, 78.0/77.4 | OK | — |
| 165 | 30–45% transmitted | l.750 30–33% only | AMBIGUOUS | add ovals 0.43–0.47 to the SI |
| 169 | 80–100 kBT | l.952 same | both STALE (K) | 110–125 kBT |
| 170 | exits 0.068 → 0.028 | l.961 same | consistent; old tracker | label or recount |
| 173 | ideal ring 1.6 kBT | l.661 **1.4** | MISMATCH | 1.6 in both (K 44: 2.2) |
| 173–179 | 17, 14–27, 27, 180–230, 140 | l.662–676 same (K 32.5) | consistent; STALE K | ×1.354 or state K |
| 180 | DDG 4–5×, 22 vs 99 t.u. | l.669–670 per size 4.2–5.9× | AMBIGUOUS | "4–6×"; add the pooled numbers to the SI |
| 185 | released fraction 0.61 → 0.10 | l.980 **0.11** | MISMATCH | 0.10 (and ρ) |
| 185–186 | channel same share for W ≳ 18 | l.996 adds "breaks down at 12–14" | SI STALE | SI wording above |
| 190 | ≈30× | l.880 ≈30× | both STALE | ≈25× (26× / 22×) |
| 192 | 13.5 of 14 | l.883 same | OK | — |
| 202 | "what pins crowded layers" | l.485–491 | both STALE | DRAFT A6 |

## Figures

The graphicspath is `../../theory_report/figs/`. All 30 `\includegraphics` targets exist as PDFs, dated 14–20 Oct, so none was regenerated after the October revisions. si.pdf (22 Oct) compiled without undefined references. The candidate files named in the TODO box exist (figs/si_alternatives/fig_si_measure_alternatives.pdf, fig_si_layer_alternatives.pdf, figs/fig1c_alternatives.pdf).

Captions or panels that show superseded content:

| Fig. | file | problem | fix |
|---|---|---|---|
| S3 | tilted_structures | (b) anisotropic K1 = 42, K3 = 23.1; (a) K = 32.5 | One constant, K = 44 (×1.354), or axes in units of K |
| S6 | fig_flatwall | (b) plots against the Eq. s_tiltcorr term (withdrawn ansatz) | Drop (b) |
| S7 | fig_tiltlaw | (a) ⟨\|τ\|⟩ over all frames; the caption says "below λ = 2 … not a flow-aligned tilt" | Add the coherent-frame tilt (tiltlaw_coherent.npy) |
| S8 | fig_tiltcrowd_obs | (b) "3 seeds" | 10 seeds, or label it |
| S9 | fig_tiltcrowd_depth | (b) d√s fits presented as "∝ d/ℓ_E"; (c) "correction term of Eq. s_tiltcorr" | Drop (c); recaption (b) as an empirical ordering at χ 0.5 |
| S12 | phase_shapes | 3 seeds | Rerun on the 10-seed CSV (optional; values agree) |
| S13 | fig_shapes_mech | (a) escape rate and (c) cascade from the old chain | Regenerate with the validated tracker |
| S14 | fig_restoring | old-chain depth drift | Regenerate or caveat |
| S15 | fig_vortex_collapse | "3 seeds" | Rerun on 10 seeds |
| S16–S18 | shielding figures | K = 32.5 colour scales | State K or rescale |
| S19, S24 | fig_etsg_shapes, fig_etsg_reg | anisotropic energetics | Repoint to etsg_shapes_reg_K44.npy |
| S27 | fig_mirror_shapes | (c) old-chain escape probability; 3 seeds | Use mirror10/mirror_esc.csv |
| S28 | fig_perlength | q = k/P bins; channel q = 0.031; 675 runs | ρ bins and the m 3–12 channel series |
| S29 | fig_channel | (d) "q = 0.031" | Use ρ |
| (escape table l.817) | — | no caption or number | Add a caption |

Main-text figures referenced from the SI: Figs. 2(b) and 3(a) draw the wall +½ the wrong way round. Fixed candidates are in prl/figs/candidates_20261127/ (SUPERSEDED #12); they are not yet swapped into figs/.

## TODOs in the SI

1. **l.121–129, red box (user, 22 Oct): measurement figure and diffuse layer.**
   - Needed: one SI figure "How we measure", built from fig_si_measure_alternatives panels (a), (c), (d), (e) per DRAFT B3.
   - Needed: one figure "The layer outside the small-circle limit", built from fig_si_layer_alternatives panels (a)–(f), plus a paragraph on the diffuse layer. The paragraph should say: wall "vacancies" 4–12 cells deep; static fraction 0.04–0.3 elongated vs 0.95–0.99 circles; crowding restores the layer.
   - Needed: rewrite of the l.144 knee statement ("false at large R") and a check of every band-based count (Q_b, vacancies, main Fig. 1c).
   - Decision pending: main Fig. 1(c) variant (DRAFT B2, recommendation B).
2. **l.1015, \todo (user, 22 Oct).** Same item, placed in S16 "Layer versus bulk". Resolve together with item 1 and delete it.
3. **l.27, comment.** The neutral title waits for the framing decision with Tyler (v1 vs v2).
4. **l.1052, comment.** The Movie S6 lower-panel titles overlap; fix before submission.
5. **Not marked TODO but open:**
   - Table S1 needs rows for the post-October sets.
   - NUMBERS.md has no SI ledger. Many SI numbers are sourced only in RESEARCH.md: γ1, mobility, density 25/14, activity layout, 0.056/0.055, \|Q_n\| fractions, the seeded-start table, Q_b ∝ area^0.47, layer force 7.2/6.0, and the 75 kBT. Each needs a provenance .txt.
   - Remove all `%%` comments before submission.

## Length and structure: candidates to cut for a submission-ready SI

The SI has 16 sections and about 31 figures. Sections that rest on withdrawn mechanisms or are now redundant:

1. **S4 "Site pinning needs splay ≠ bend" (l.236–250).** The mechanism is withdrawn. Replace it with a short "Site selection" paragraph (≈8 lines).
2. **S5 Energetics.** Keep, but halve it: one constant only, so drop the anisotropic panel and ranges. The −k paragraph can shrink to two sentences.
3. **S7 "Flat-wall theory", step 3 and Fig. S6(b).** Delete the ansatz. Steps 1–2 are the derivation the main text relies on.
4. **S8 "Crowded layers tilt less" (l.465–501, ≈35 lines, 2 figures).**
   - "A torque balance" (withdrawn) and "MPCD and continuum regimes" (built on the bracketing argument, now void) can go entirely.
   - Keep "Observation", "What it is not" (trimmed), the empirical d√s ordering with the χ = 1 counter-evidence, and a 5-line current picture (Test 2, coreflow) labelled as open.
   - This is the main length saving.
5. **S8 "Residuals" (l.458–463).** Two of the three candidates are withdrawn. Reduce to one sentence: residual +3 → −2.5°, trend unexplained.
6. **S9 "Sign convention" (l.524–525).** It duplicates S2; delete.
7. **S10 "How the layer is lost" (l.577–595).** Half the bullets are old-chain and two are invalid (A11). Either recount and rewrite as 3 bullets (validated escape ratios by density; refill not starved; no cascade), or cut to the validated numbers only.
8. **S12 "How a wall defect leaves" (l.705–871, ≈165 lines, 7 figures).** The longest section, and its event sets come from the old chain. Options:
   - (a) Keep the mechanism (untilting, jet blocking g(d), lobe erasure, Q = 0 landing), switch the energetics to K = 44, and drop "Tips and flanks" (premise invalid) and "Ovals" (one paragraph, "same picture").
   - (b) Move the Q-criterion subsection (l.771–806, 1 figure) and the force-balance table to a "further analyses" appendix.

   Either option cuts about a third.
9. **S11 "Elastic shielding".** The "Elongated cavities" and "Mirror layers" paragraphs could merge into one paragraph and one figure (S16 + S18).
10. **S14 "The λ test" (l.932–946).** Rests on 3 events at λ 4, old chain. Recount or reduce to one sentence with "indicative".
11. **S16 "Layer versus bulk"** overlaps with the TODO figure. Merge both into the new "layer outside the small-circle limit" section.
12. **Movies.** Drop the X_topological_current note. Check that S6 is consistent with the continuum crowding drop.

New supported results not yet in the SI (SUPERSEDED, "new"): the topological form of the selection (loop_winding, 93–97%), coreflow, the k = 1 cavity, rest pinning, and the channel bulk series (vs ρ). Each fits naturally where an old section is cut: loop_winding in S9, coreflow and rest pinning in S8 and S4, k = 1 in S3 and S4, the channel series in S14. The effective planar boundary is already in S9 (l.536–540).

## Prioritized must-fix list

**P1: withdrawn content that must not go out**
1. l.70–73 Frank constants → K ≈ 44 isotropic + coupling note (DRAFT A1); l.85, 252–254 wording.
2. l.236–250 splay ≠ bend pinning, 80–110 kBT barrier, stiffness → "Site selection" (DRAFT A2); the main text has the same at l.98–99.
3. l.398–409 boundary-layer ansatz, Eq. s_tiltcorr, MPCD d/ℓ_E 0.5–1.2 → DRAFT A8, ℓ_E with χ, 0.3–0.7; l.459–463 (i) 16° → 14°, delete (iii); Figs. S6(b), S9(c).
4. l.485–491 torque balance / elastic pull → delete; replace with Test 2 + coreflow (hypothesis-labelled). l.493–501: drop "bracketing" and "needs no turbulence".
5. l.478–483 "∝ d/ℓ_E" → empirical ordering at χ 0.5 only, plus the χ = 1 evidence (chiscan_tilt, chi1_compare); main l.144 likewise.
6. l.152, 228–229, 573, 890 "mean resultant 0.99 / concentration" → fluctuation slope with sub-cell cores (lock_slope_subcell.txt); main l.96 likewise.
7. l.441–443 "below λ ≈ 2 the state breaks down" → partial coherent tilt (tiltlaw_coherent.txt); Fig. S7 caption; main l.141.
8. l.579, 581, 835 old-tracker claims (A11) → validated recount values (rows above); l.709 1640 → ≈1440.
9. l.880 / main l.190: ≈30× → ≈25× (26× strict, 22× 6-cell); 0.017/0.0006 → 0.0097/0.0004.
10. l.996 channel "breaks down at W = 12–14" → laminar re-screening wording.
11. l.1053 topological-current movie note → delete (and the file).

**P2: wrong or out-of-date numbers**

12. Every elastic energy to K = 44:
    - S5 l.270–296: 180–200 → 245–255; 375–475 → 565–645; 175–290 → 300–410; −k values.
    - S12 l.713–719, 838–840, 852.
    - S14 l.952–953, 963: 80–100 → 110–125; 50–85 → 70–110; −28 → −42; 8–10 → ≈13.
    - S11 ×1.354.
    - The main text changes at l.113, 169, 173–179.
13. l.161 escape definition → insert the A9 Tracking paragraph. Label every remaining old-chain rate: l.198–199, 442–443, 585–594, 669–671, 707–710, 900–903, 937–940, 956–965. Recount where feasible.
14. Seed and run counts: l.104–105, 566, 850, 877, 906, 973, 988 (675 → 2250, 405 → 1350, 3 → 10 seeds).
15. ρ convention: l.95, 113, 145, 973–990, 994, 1008–1010. Released fraction 0.11 → 0.10 (l.980). Channel 0.0132 → 0.0130 ± 0.0005 (l.980). "Channel gives its largest value" (l.984) → drop.
16. l.47 χ_HI: name, rationale, and the curved-streamline consequence (also l.434).
17. l.661 1.4 vs main 1.6 kBT → 1.6.
18. ℓa(λ): Table S1 l.106–107 and l.445 → note the R/ℓa labels use ℓa(2); add measured ℓa(λ) (la_lambda.txt).
19. Minor mismatches:
    - l.254/812 along-wall mobility 0.02–0.03 → 0.025–0.05
    - l.571 bulk ≈ +1 → 0.7–0.9
    - l.583 1–5% → 1–6%
    - l.584 0.39–0.42 → 0.37–0.47
    - l.594 25–35% → 14–34%
    - l.631 CV → 0.17–0.19
    - l.669 4–5× → 4–6×
    - l.682 12–15 → 11–16
    - l.719 10–15% → 5–8%
    - l.776 48–72/30–40 → 47–70/31–41
    - l.828 R² 0.21 → 0.22, μ_n 0.0027
    - l.884 +0.5…+0.7 → +0.65…+0.8 (circle), +0.4…+0.5 (aspect 2)
    - l.1023 3.2 → 3.0
    - l.141/1024 cut sensitivity "a few tenths" → ≈0.8–1.2 per wall
    - l.54 passive 2|k| needs |k| ≥ 2

**P3: provenance and presentation**

20. UNSOURCED:
    - l.76 density 25/14
    - l.102–103 run counts 1655/468
    - l.532 point forces 6–21%
    - l.537 "0.34"
    - l.567 10⁴ t.u.
    - l.679 75 kBT
    - l.828 0.044 prediction
    - l.835 61 vs 5
    - l.978 area^0.47
    - l.995 W 20/60 shares
    - l.1000 near-wall half v_rms
    - runs/hysteresis summary

    Create provenance files, or drop the numbers.
21. Figures listed above: regenerate before submission. Swap in the fixed main Figs. 2(b) and 3(a).
22. Table S1 rows for the new sets. Caption for the escape-budget table (l.817). Remove the `%%` comments.

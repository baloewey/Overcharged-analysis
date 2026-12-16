# PRL audit, 16 Dec 2026 (`reports/paper/prl/main_v2.tex`, 212 lines)

Read-only agent pass, following `reports/AUDIT.md`. Every number and factual claim was traced to its primary output file, using `NUMBERS.md` as the map, and checked against `audit_20261216/SUPERSEDED.md` and RESEARCH.md entries up to 10 Dec.
- Paths: T/ = `reports/master/theory/`, C/ = `runs/cavity/`.
- Verdicts: OK, MISMATCH, STALE (superseded or withdrawn since 20 Oct), UNSOURCED, AMBIGUOUS (scope, wording or definition).

**Overall.**
- The raw numbers mostly reproduce from their files. No transcription errors beyond small ones.
- The problems are almost all STALE: the withdrawn K1/K3 constants and pinning, the energies at K = 32.5 or with anisotropy instead of K = 44, the d/ℓ_E ordering, the lock "0.99", the 3-seed "675 runs", and λ < 2 "breaks down".
- A further set is scope: passive k = 1, the tilt law vs crowded layers, and λ-robustness resting on k = 5.

## Table

| line | claim (short) | source file | value / conditions found | verdict | proposed fix |
|---|---|---|---|---|---|
| 34 | "A passive nematic places all 2k half-integer defects at the wall" | `reports/talk_workshop_20261127/**/k1_census.txt` (RESEARCH 26 Nov 13:10) | passive k = 1 (R 1.5 ℓa, 1 run): wall 0.00, bulk +½ 2.00, so the pair sits inside | STALE (scope) | "For $k\ge2$ a passive nematic places all $2k$ half-integer defects at the wall." Same fix at l.48, l.87 ("In passive cavities ($k\ge2$)"), l.198 ("passive cavities keep $2k$ for $k\ge2$"). |
| 35 | Active keeps exactly 2k−2 at the wall, net +1 in the bulk | T/si_circles/circles_size.txt | window 0.8–2.2 ℓa: occupancy 0.997, knee bulk 1.01 (circles, ζ 0.07, λ 2, χ 0.5); k = 1 active gives wall 0, bulk +1 (consistent) | AMBIGUOUS (scope) | Abstract states it without the condition. Write "An active nematic in a circular cavity of a few active lengths keeps exactly…". |
| 37–38 | Common tilt "at the flow-aligned angle in the no-slip shear at the wall" | T/tiltcrowd/tilt_crowding.txt; T/tiltcrowd/crowd_onset.txt | sparse layers 63–65° vs 60° (overtilt); crowded layers down to 44–45° at spacing 5–9 cells | AMBIGUOUS (scope) | "…a common tilt, close to the flow-aligned angle for sparse layers and below it in crowded ones…" |
| 40 | −k "adds up to two −½ … these layers do not leak" | T/crowd_protect/mirror10/mirror10_summary.txt; T/shapes/mirror_summary.txt | −k wall 0.65–0.69 below 2\|k\|+2 at every aspect (10 seeds); loses 0.05 vs circle at aspect ≥ 1.4 | OK | "up to two" is fine. |
| 47 | Citations for confinement, boundary layers | refs.bib | all keys present (Doostmohammadi2018, Theillard2017, Opathalage2019, Shendruk2017, Hardouin2019, Hardouin2022) | OK | — |
| 48 | "A passive nematic satisfies this constraint at the wall" | as l.34 | k = 1 exception | STALE (scope) | add "for $k\ge2$" |
| 49 | k = 2–10, radii 0.8 to ≈2.2 ℓa (≈2.0 for larger k) | T/si_circles/circles_size.txt (per-k edges) | k 2: the sweep only reaches 0.96 ℓa (full 0.72–0.96); k 3 to 1.43; k 5 upper edge 1.79; k 7 2.01; k 8 2.29; k 10 2.05 | AMBIGUOUS | "for $k=2$–10 and radii from about 0.8 to 2.2 active lengths, with $k$-dependent edges (SM)". The k = 2 and 3 upper limits are sweep limits, not edges. |
| 50–54 | Norton, Klein, Hardouin statements | refs.bib (Norton2018, Klein2026, Hardouin2022) | keys present; content not checkable from project files | OK / UNSOURCED (literature) | — |
| 53 | "as in earlier simulations of disks and annuli, tend to screen … near the boundary" | — | no citation for the "earlier simulations" | UNSOURCED (missing citation) | Cite them, or attribute to Klein et al. only ("…which, they note, screen…"). |
| 55 | "exactly +1 always enters the bulk" | circles_size.txt | holds only inside the size window; below 0.8 ℓa the wall keeps extra, above 2.2 ℓa the bulk is 1.2–1.45 | AMBIGUOUS | "in circular cavities of a few active lengths exactly $+1$ enters the bulk" |
| 63–68 | Intro mechanism summary; "The angle of the tilt is … arccos(1/λ)" | tilt_crowding.txt, tiltlaw.txt | sparse only; crowded layers below | AMBIGUOUS (scope) | "…for sparse layers, the flow-aligned angle…" |
| 72 | ζ = 0.07, ℓa = 22.2 cells | runs/activeLength/L200/finite_size_results.txt | 22.21 ± 0.26 (L 200, 1 seed); λ 2 rerun 22.6 (runs/lamscan_aL/la_lambda.txt) | OK | — |
| 72 | "measured Frank constants K1≈42 (splay), K3≈23 (bend)" | reports/master/data/frank_constants.txt now reads K1 42.8–43.5, K3 21.7–22.0 (K1/K3 1.96–1.99) | the fluctuation anisotropy comes from the director–flow coupling χ_HI (1.00/1.24/1.98/4.3 at χ 0/0.25/0.5/1); the static response is isotropic, K ≈ 44 | STALE (withdrawn, SUPERSEDED 1; DRAFT_CHANGES A1). Also MISMATCH: the file now gives K3 ≈ 22, not 23. | DRAFT_CHANGES A1 text: "Frank constant $K\approx44\,\kT$, isotropic in the static response (the splay–bend split of the director fluctuations is produced by the director–flow coupling and is absent with it off; SM)". |
| 72–73 | Model parameters | input files; SUPERSEDED 11 | χ_HI (shearSusc) = 0.5 is not stated | UNSOURCED / missing | Add "director–flow coupling $\chi_\mathrm{HI}=0.5$ (with $\chi=1$ thermal noise in the shear lowers the nematic order; SM)". The size- and depth-dependent circle deficit is a χ = 0.5 effect. |
| 74 | R = 0.2–2.9 ℓa, k = 2–10 | C/server_main/main_act0.07/*/input.json (0.23–2.87; sweep has k 1–20) | as stated | OK | — |
| 74 | ellipses and ovals, aspect 1.1–2.5, three sizes, "675 runs" | runs/shapes_server/manifest_shape_sweep.tsv; T/compare_3v10.txt | +k sweep now 10 seeds = 2250 runs; all 3-seed results agree within scatter | STALE (SUPERSEDED 14) | "(2250 runs, 10 seeds)", if the quoted shape numbers are re-derived from or confirmed on 10 seeds (compare_3v10 shows agreement). Otherwise "(675 runs; 10-seed repeat agrees, SM)". |
| 81–82 | Fig. 1(a): passive k = 6 all 12 at the wall; active 10 wall sites | fig1_observation.png (12.0 +½ passive); circles_size.txt | consistent | OK | — |
| 83–84 | Fig. 1(c): bulk charge from the knee, 10 seeds, shaded 0.8–2.2 | circles_size.txt; DRAFT_CHANGES B2 | B2 recommends dropping the knee (Q_b = k − N_wall/2); decision pending | AMBIGUOUS (decision pending) | Decide B2. If the knee stays, add "beyond $R\approx2.2\,\la$ the layer becomes diffuse". |
| 84 | Fig. 1(d) k = 6, R = 1.43 ℓa | figure | consistent | OK | — |
| 87–88 | Passive: all 2k at the wall; active window 0.8 ≲ R/ℓa ≲ 2.2 | as l.34, l.49 | k = 1 exception; k-dependent edges | STALE (scope) | "In passive cavities ($k\ge2$)…" |
| 89 | tilt "61–66°" at low wall density | T/tiltcrowd/tilt_crowding.txt | coherent frames 64.6 (ρ 0.025–0.055), 63.0 (0.055–0.075); all frames 64.7/63.2; next bin 59.2 (ρ ≈ 0.085); χ1_compare χ 0.5 sparse 63.0–65.8 | AMBIGUOUS (lower bound 61 not found at low density) | "by $63$–$65^\circ$ from the wall normal at low wall density" (SUPERSEDED 3 also quotes 63–66). |
| 89 | 510 runs, 10 seeds, occupancy 0.997, bulk 1.01 | T/si_circles/circles_size.txt | window: 500 runs (strict edges; 510 with two-decimal edges), occupancy 0.997, knee bulk 1.01 (knee in 97 %) | OK | — |
| 91–95 | Homeotropic at 2k−2 points; Eq. (1) τ_j = (2k−2)φ_j + const | theory | correct for a circle. General form dτ/ds = 2(dθ_w/ds − κ) (SUPERSEDED 4) | OK | Optionally give the general form in the SM. |
| 96 | "which the simulations obey with a mean resultant length 0.99" | T/fluct/pinning/tilt_registry_active.txt (D = arg Z − τ, 0.99 for k 3–10) | This is a whole-ring (registry vs common tilt) statistic. SUPERSEDED 4: the lock evidence "0.99" only shows a common tilt. Per-defect test (T/chi1/lock_slope_subcell.txt, sub-cell cores): active 0.37 (k 3) → 0.68 (k 6) → 0.81–0.86 (k 10–15) of 2k−2; driven passive 0.88–1.03; static single-defect prediction 0.97 → 0.75 | STALE | "A common tilt of the ring follows its registry (resultant 0.99, $k=3$–10), and individual defects follow Eq.~(1) in their fluctuations (slope 0.9–1.0 of $2k-2$ in driven passive layers, 0.8–0.9 in crowded and 0.4–0.7 in sparse active layers; SM)." |
| 97–98 | 2k ring: consecutive tilts differ by −2π/k, wind twice | theory | (2k−2)·π/k ≡ −2π/k; 2k steps give −4π | OK | — |
| 98–99 | "With unequal splay and bend constants the commensurate ring is pinned … (barrier 80–110 kBT at k=6)" | T/fluct/anisotropy_pinning.txt (79.1–112.4, first order in ΔK) | withdrawn (SUPERSEDED 2; DRAFT_CHANGES A2). Rest pinning also ruled out: seeded passive rings do not relax to τ = 0 at any spacing (runs/rest_pinning2/summary.txt) | STALE | "With one Frank constant the commensurate ring has no static preference for any registry: the flow fixes the tilt, and the lock, Eq.~(1), fixes the positions." Drop the A2 add-on "slope 1.00 over 1454 runs" unless re-sourced: it is the common-mode statistic. |
| 106–107 | Fig. 2(a): "lines: $K_1/K_3=1.82$; bands: elasticities and core sizes" | T/ejection/ejection_energetics.txt; figure | the grey line plots the anisotropic core-1.5 values (375/422/394/438) | STALE (SUPERSEDED 12, A3) | Replot with one constant, K = 44 (T/ejection/ejection_K44.txt). Caption: "lines: one constant $K=44\,\kT$; bands: core sizes 1.5–2.5". |
| 108 | Fig. 2(b): active continuum, one vortex, 2k−2 wall, bulk +1 | figure ("10 wall + 2 bulk +½") | content OK, but comets drawn tail into the bulk | STALE (figure, SUPERSEDED 12) | Promote `figs/candidates_20261127/fig2_mechanism.*`. `figs/fig2_mechanism.pdf` is still dated 15 Oct. |
| 108–109 | Fig. 2(c): passive MPCD imposed vortex; no ejection for tumbling | T/provenance/swirl_summary.txt | λ 0.5, A 0.01: wall 11.97, C 0.21 | OK | — |
| 113 | Ring frustration 375–475 kBT at k = 6 (200–510 for k 4–8); about twice the 180–200 for ejection | T/ejection/ejection_energetics.txt (K = 32.5 one-constant plus K1/K3 rows) | values reproduce (k 6: 375–476; k 4–8: 199–509; cost k 6: 178–201). At K = 44, one-constant only (ejection_K44.txt): k 6 frustration 567–644, k 4–8 318–689; cost k 6 244–256, k 4–8 210–257. Ratio about 2.3–2.5 either way | STALE | "it costs 570–640\,$\kT$ of elastic energy at $k=6$ (320–690\,$\kT$ for $k=4$–8), more than twice the 245–255\,$\kT$ needed to move two $+\half$ into the bulk" (K = 44, one constant). |
| 115 | Passive + imposed vortex ejects exactly two; tilt coherence 0.90–0.98; tumbling does not | T/provenance/swirl_summary.txt | A 0.01, λ 2: C 0.897/0.955 (wall 10.32/10.02); λ 4: 0.964/0.978 (wall 9.99); λ 0.5: 11.97, C 0.21 | OK (λ 2 s2 ejects 1.7 on average) | — |
| 116 | Passive Q-tensor driven by the measured flow reproduces the thresholded ejection "without fitting" | T/shear_tilt/scan.txt (threshold U 0.2–0.3 at λ 2; 0.1–0.3 at λ 4; partial at λ 1.2) | no map between U and the MPCD amplitude A; NUMBERS calls it qualitative | AMBIGUOUS | "reproduces the thresholded ejection qualitatively, without fitted parameters" |
| 116–117 | Active continuum with backflow, from the passive ring: one vortex, 2k−2, +1 | RESEARCH (shear_tilt/active_bf; active_spacing.txt: wall 2k−2 at every k 4–20, \|circ\| 0.89–0.93) | consistent | OK | — |
| 124–125 | Fig. 3(a): flat-wall zero mode; τ = 2θ_L | theory; T/shear_tilt/flatwall_scan.txt | content OK; comet drawn the wrong way (tail into the bulk) | STALE (figure, SUPERSEDED 12) | Promote `figs/candidates_20261127/fig3_tiltlaw.*`. |
| 126 | Fig. 3(b): wall-defect tilt in active MPCD circles, mean ± s.e. over seeds | T/energetics/tiltlaw.txt; T/energetics/tiltlaw_coherent.txt | plots ⟨\|τ\|⟩ over all frames (e.g. k 6 λ 0.8: 69.7°). Below λ 2 this mixes signs; coherent frames give 53/47/36° at λ 1.5/1.2/0.8, moving towards arccos(1/λ) | STALE (SUPERSEDED 9) | Plot coherent frames (C > 0.9) or the per-frame \|⟨τ⟩\| below λ 2 (variants f3b_coh, f3b_signed exist). Caption: "tilt of coherent frames (C > 0.9)". |
| 127 | Fig. 3(c): passive Q-tensor under an imposed vortex, three flow profiles | T/shear_tilt/scan.txt (U 1: 66.7/67.7/95.9 at λ 2; 78.9/79.0/100.8 at λ 4) | figure labels 67/68/96 and 79/79/101 | OK | — |
| 130 | "Elasticity alone would tilt the layer by only ≈35° (defect-particle model with the computed K1≠K3 pinning)" | T/defectmodel/scan_a2.txt | withdrawn (SUPERSEDED 2; A4) | STALE | "Elasticity alone does not select a tilt: with one Frank constant a common tilt is a zero mode of the layer." |
| 131–136 | Flat-wall argument, Eq. (2) τ = 2θ_L = arccos(1/λ) | theory; T/shear_tilt/flatwall_scan.txt (35 flat-wall runs) | OK as the flat-wall result | OK | — |
| 137 | "independent of the shear rate and the elastic constants" | T/swirl_thin/test2.txt | in MPCD the sparse overtilt grows with the depth of the shear layer (k 4: 61 thin, 70 medium, 77 disk), not with the shear rate | AMBIGUOUS | add "(in MPCD sparse layers overtilt by 3–5°, growing with the depth of the shear layer; SM)" |
| 138 | Fang2026 | refs.bib | key present | OK | — |
| 138–139 | "Flat-wall continuum simulations confirm each step" | T/shear_tilt/flatwall_scan.txt, flatwall_depth.txt etc. | files exist; no NUMBERS.md row | UNSOURCED in NUMBERS (source exists) | Add a NUMBERS row. |
| 139–140 | Removing wall shear changes the tilt by 29° (λ 2) and 22° (λ 4); confining shear to the band leaves it unchanged | T/shear_tilt/scan.txt | U 1 slip−noslip: 95.9−66.7 = 29.2, 100.8−78.9 = 21.9; wall-only 67.7 vs 66.7, 79.0 vs 78.9. At U 0.3, λ 2 the wall-only run does not eject (wall 12, C 0.49, tilt 80.7) | OK; AMBIGUOUS (scope) | add "(at the stronger drive, $U=1$)" |
| 140–141 | MPCD tilt within 3° for λ 2–6: 63.0, 71.7, 74.8, 77.9 vs 60.0, 70.5, 75.5, 80.4 at k 6; same for k 4, 8 at λ 3, 6 | T/energetics/tiltlaw.txt | k 6 means as quoted (3 seeds, area 2500); k 4: 71.6/78.1; k 8: 70.0/77.5; max deviation 3.0 (λ 2) | OK | ℓa(λ) differs (26.9–16.7, runs/lamscan_aL/la_lambda.txt): λ-circles at R/ℓa 1.05–1.69, still in the window. Say so in the SM (SUPERSEDED 10). |
| 141–142 | "Below λ≈2 the overcharged state itself breaks down": small cavities keep nearly 2k (R_eq 0.5 ℓa needs λ 3); large ones stay coherent but leak | T/energetics/tiltlaw_lamsize_byR.txt; tiltlaw_coherent.txt | R_eq 0.5: λ 2 11.31 wall/+0.31, λ 3 10.05/+0.97, C 0.90 (stands). R_eq 2, λ 1.5: C 0.94, wall 9.04, bulk 1.48. Below λ 2 there is still a partial common tilt; defects NOT pinned at homeotropic sites (\|τ\| < 15° in 5–10 %) | STALE (partly; SUPERSEDED 9) | "Below $\lambda\approx2$ the overcharged state degrades: small cavities cannot impose a common tilt and keep nearly all $2k$ defects (at $R_\mathrm{eq}=0.5\,\la$ the full state needs $\lambda=3$), while large ones keep a partial common tilt but leak, as the jet route below implies." |
| 143–144 | Crowded tilt ≈42° at spacing 7 cells (λ 2), active and passive alike | T/tiltcrowd/crowd_onset.txt (fit 65.0 − 93 e^{−a/5.03}: 42.1 at a = 7; binned 44.6–44.9 at 5–9 cells); passive d√s (T/provenance/dsqrts_exit.txt); swirl_thin test2 | consistent; this is χ = 0.5 only | OK; AMBIGUOUS (χ scope) | add "(at $\chi_\mathrm{HI}=0.5$; the drop is 3–4× smaller at $\chi=1$, SM)" |
| 144 | "the fall is ordered by the core depth in units of the alignment length" | T/Uscan/chiscan_tilt.txt; T/chi1/chi1_compare.txt | NOT SUPPORTED across χ: slope 46.9°/unit (χ 0.5) vs 5.1 (χ 1); at d/ℓ_E ≈ 0.8 the tilt is 65.0 vs 57.5 | STALE (SUPERSEDED 5) | "…in active and passive layers alike: crowded layers lock to twice the director field just behind the layer, sparse ones follow the near-wall shear (SM). The drop disappears at large $\lambda$…" (the mechanism is a hypothesis, so keep it to the SM if preferred). |
| 145 | 15° at λ 2, < 1° at λ 6, spacings 17 vs 7 cells | T/robust/robust_sets.txt (coherent-layer tilt k 6/k 14: 62.5/47.6 at λ 2; 78.0/77.4 at λ 6; area 2500, 3 seeds) | 14.9° and 0.6°; spacings 17.7/6.8 | OK | — |
| 155–156 | Fig. 4(a): tilt coherence vs aspect, three sizes | figure; T/shapes/phase_shapes.txt | consistent | OK | — |
| 156–157 | Fig. 4(b): vacant fraction at five ρ = 2k/P | figure; T/compare_3v10.txt | consistent (3 seeds; 10 seeds agree) | OK | Consider DRAFT_CHANGES B1 (escape probability vs aspect). |
| 157–158, 184–185 | Fig. 4(c) and text: wall law in winding density q = k/P | T/provenance/perlength_qbins.txt; T/channel/channel_bulk_series.txt | user decision 26 Nov: use ρ = 2k/P throughout (candidate `fig4_shapes_candidate_rho.*`, channel series m 3–12). Fig. 4(b) already uses ρ, so panels (b) and (c) are inconsistent | STALE (SUPERSEDED 12) | Adopt the candidate. Text: "set by the wall defect density $\rho=2k/P$ alone, $Q_b\approx c(\rho)P$, with $c\approx0.012$ at $\rho\approx0.06$; denser walls release a smaller fraction (0.61 at $\rho=0.04$, 0.10 at $\rho=0.14$)". A periodic channel (flat limit) follows the same law, $Q_b/P=0.0115$–0.0130 at $\rho=0.03$–0.07, falling to 0.0085 at 0.125. |
| 158, 165–166 | Fig. 4(d) and text: wall transmits "30–45 %" of the inward jet within two cells | T/energetics/jetmap_ff12.txt (g 0.30, 0.33); jetmap_oval.txt (0.47, 0.43) | 0.30–0.47 | MISMATCH (minor: source 0.47 at depth 0.5 in ovals) | "30–47\,\%" or "about a third to a half". Also the legend says "Circle", but NUMBERS describes ff12 as "circle + ε 1.4–2.0": check the label. |
| 158–159, 166 | Fig. 4(e) and text: escapers untilt over ≈40 t.u. before leaving | T/energetics/etsg_reg.txt (aspect ≥ 1.4: cos τ 0.20–0.47 at −40 → 0.69–0.79 at 0; controls flat 0.25–0.46) | consistent. Escape events from the pre-22 Oct tracker; not rechecked with the validated tracker. RESEARCH 2142: normal convention "not yet verified" | AMBIGUOUS | Recheck the run-up with the validated tracker (tracker2) before submission, or state the tracker. |
| 159 | Fig. 4(f): ≈16 kBT circle, ≈180 kBT depleted ellipse | T/bulkdyn/shielding_layer.txt (15.9, 175.6; one constant K = 32.5) | values OK at K = 32.5; at K = 44 (×1.354): ≈22 and ≈240 | STALE (K = 44) and inconsistent with text l.173 (≈17) | Rescale to K = 44 (and the colour bar); use one value in text and caption. |
| 164 | Vortex breaks at aspect 1.25–1.37, every size | T/shapes/phase_shapes.txt (C < 0.75: ellipses 1.29–1.37, ovals 1.25–1.37) | as stated | OK | — |
| 164 | Continuum shows a similar transition at aspect 1.4–1.6 | RESEARCH 10 Oct (ellipse_runs/summarize.py) | no summary .txt cited in NUMBERS | UNSOURCED (primary .txt) | Point NUMBERS to the summarize output, or write `provenance/continuum_ellipse.txt`. |
| 167–168 | Aspect-2 ellipses keep 2.0–2.8 vacancies at every λ from 2 to 6 | T/robust/robust_sets.txt (lambda_ellipse eps2 k5: wall 5.51/5.19/5.93/5.98 of 8, so 2.49/2.81/2.07/2.02 vacancies; C 0.28–0.42) | values OK; only k = 5, 2 seeds, R/ℓa varies with ℓa(λ) | AMBIGUOUS (scope) | "aspect-2 ellipses ($k=5$) keep 2.0–2.8 vacancies…". Discussion l.199 likewise. |
| 168–169 | Starts with 4/7/10 wall defects converge to 7.2 ± 0.1 (aspect 2, k 6) | RESEARCH 12 Oct table (runs/hysteresis) | 7.16/7.17/7.24 late means; per seed 6.97–7.39 | OK (but the primary is a notebook table) | Write `provenance/hysteresis.txt`. |
| 169 | Moving a bulk +½ into a gap lowers the elastic energy by 80–100 kBT | RESEARCH l.1279 (K1/K3 42/23.1); T/energetics/steadyE_A_K44.txt | K = 44: dE_refill min −122.7 (ε 1.4), −116.0 (1.6), −110.4 (2.0) at λ 2; −153 at λ 1.2; −62 at λ 4 | STALE (K) | "would lower the elastic energy by $\approx110$–120\,$\kT$" (K = 44, λ 2, aspect 1.4–2). |
| 170 | Exits 0.068 per wall defect per 20 t.u. (full layer) → 0.028 (five vacancies), aspect 1.4–2 | T/provenance/dsqrts_exit.txt (0.0676 → 0.0281; 49 runs, all k = 6, λ 1.2/2/4) | OK (rechecked 22 Oct, within-run 0.065 → 0.021). Vacancies are within-run fluctuations at fixed k; the main control of escape is the imposed density (×18) | AMBIGUOUS (scope) | add "($k=6$)". Do not imply that vacancy feedback is the main control. If crowding enters (A7): "the escape probability falls 18-fold from $\rho=0.04$ to 0.14 (0.158 → 0.0090 per 20 t.u., aspect ≥ 1.4, 10 seeds)". |
| 173 | Ideal ring 1.6 kBT inside r < 0.6R; measured full layers ≈17 kBT | T/bulkdyn/shielding_layer.txt (1.6; circle_meas 15.9); vacancy_field.txt (16.6) | values OK at K = 32.5 | STALE (K = 44: 2.2 and ≈22) | Rescale. Pick one of 15.9/16.6 for text and caption. |
| 174 | Ideal ellipse 14–27 kBT (without/with winding flux); 7 even defects ≈27 | shielding_layer.txt (14.0, 27.5); review_ellipse.txt (26.8) | OK at K = 32.5 | STALE (K: 19–36, ≈37) | Rescale. |
| 175 | Measured aspect-2 layers: potential tilts by 180–230 kBT | shielding_layer.txt (175.6); review_ellipse.txt (226.7) | OK at K = 32.5 | STALE (K: ≈240–310) | Rescale. |
| 179 | Vacancy or extra defect: field ≈140 kBT; points at the hole in every frame | T/bulkdyn/vacancy_field.txt (143.0 / 139.9; ⟨cos⟩ +1.00, 28/28 frames) | OK at K = 32.5 | STALE (K: ≈190) | Rescale. "Every measured frame" is 28 frames, so "(28 frames)" would be honest. |
| 180–181 | Entry triggers an exit 4–5× sooner (median 22 vs 99 t.u.); usually another defect | vacancy_field.txt (22 vs 99, 0.60; shape-sweep circles R_eq 1–1.5, 30 runs, 3 seeds) | 10-seed circles (T/circles10/circles10_summary.txt, 3020 runs): 24/30/64 vs 76/138/284 t.u. = 3.2×/4.6×/4.4× at R/ℓa 0.8–1.2/1.2–1.6/1.6–2.0; another defect 57–70 % | AMBIGUOUS (superseded by the larger set) | "3–5 times sooner than chance (10 seeds, $0.8\le R/\la\le2$), usually (57–70\,\%) by another defect anywhere on the ring" |
| 180 | SM Sec. S11 (shielding), l.190 S13 (mirror) | si.tex section order | S11 = shielding, S13 = mirror | OK | Hard-coded; use xr labels. |
| 183–184 | Plateau above aspect ≈1.5, independent of shape and size | T/energetics/perlength.txt | plateau from about 1.4 (ellipse 1.4: 0.0092; 1.6–2.5: 0.0098–0.0103) | OK | — |
| 184–185 | c ≈ 0.012 at q ≈ 0.03; 0.61 at q 0.02; 0.10 at q 0.07 | T/provenance/perlength_qbins.txt | 0.0122 (q 0.030), 0.607 (0.020), 0.103 (0.070); 3 seeds, 63 runs per bin | OK (values); STALE (variable q → ρ) | See l.157 fix. |
| 185 | Channel releases the same share for W ≳ 18 cells | T/channel/channel_narrow.txt (W 18 m 6: bulk 5.01/4.99 of 12 = 0.42; W 26: 0.39–0.42); perlength.py docstring (W 20–60: 0.39–0.46) | OK. W 12–14 is not a breakdown: W 14 s1 laminar holds the full layer (11.95/11.98) | OK; note | Keep. If narrow channels are mentioned, say "laminar re-screening", not breakdown (SUPERSEDED 13). Replace the docstring source with channel_bulk_series.txt in NUMBERS. |
| 186 | Circles hold exactly +1 "up to R ≈ 2 ℓa" | circles_size.txt (2.0–2.2: knee 1.01, q_dens 1.02); perlength.txt | OK, but inconsistent with 2.2 elsewhere (l.49, 87, 89). Also the circle Q_b in mirror_summary/compare_3v10 is 0.68–0.85 (a different Q_b definition) | AMBIGUOUS | "up to $R\approx2.2\,\la$". Check that every quoted Q_b uses one definition (knee vs q_dens vs band count). |
| 188 | "In the same 675 cavities" (mirror) | T/shapes/mirror_summary.txt (3 seeds); mirror10 (10 seeds both signs) | 3-seed count | STALE (SUPERSEDED 14) | "In the same cavities (10 seeds)". |
| 189 | Circulation 0.66 → 0.1 at R_eq = 2 ℓa (−k) | mirror_summary.txt (circle 0.66; ellipse 2.5 0.11; oval 2.46 0.05) | OK | OK | — |
| 189–190 | −½ layer loses 0.05 (aspect ≥ 1.4) vs +½ 2 (up to 4.7) | mirror_summary.txt pooled (0.05 / 1.99; max dvac 4.65, vac 4.72, ellipse 2.5, R_eq 2) | OK | OK | — |
| 190 | Escape rate ≈30× lower | mirror_summary.txt (0.0166/0.0006 = 28, 3 seeds, old tracker); mirror10_summary.txt (validated tracker, 10 seeds: strict 26.8×, 6-cell 22×; circles 5.4×, 1.1–1.3 15×) | ≈30 is generous | AMBIGUOUS (SUPERSEDED 7) | "$\approx25\times$ lower (10 seeds)". |
| 191–192 | Circle −½ layer gains about 1.5 of 2 at k = −6, 13.5 of 14 at R ≈ 1.25 ℓa; full 2 in crowded walls of larger circles | T/provenance/neglayer_summary.txt (13.39–13.65); mirror_summary.txt (circle R_eq 2 gain 1.99, 3 seeds); mirror10 (−k wall −0.67 vs 2\|k\|+2 in circles, median over groups) | 13.5 OK. "Full 2" rests on the 3-seed median at R_eq 2; the 10-seed group median is −0.67 | AMBIGUOUS | Check the 10-seed per-size value before keeping "the full 2". Otherwise "nearly the full 2 in crowded walls of larger circles". |
| 196 | Wall count = largest ring that can tilt as a whole, 2\|k−1\| for either sign | neglayer, mirror10 | −k layer sits 0.65–0.69 below 2\|k\|+2 | AMBIGUOUS | "…$2|k-1|$, reached by $+\half$ layers and approached by $-\half$ layers…" |
| 198 | "passive cavities keep 2k" | k1_census | k = 1 exception | STALE (scope) | add "$k\ge2$" |
| 199 | Stronger alignment (up to λ 6) does not restore the layer | robust_sets.txt lambda_ellipse (k 5 only, 2 seeds) | as l.167 | AMBIGUOUS (scope) | "(up to $\lambda=6$, $k=5$)" or extend. |
| 201–202 | Applies to microtubule–kinesin and cell monolayers | — | speculative; no citation | UNSOURCED (needs refs) | Covered by the red TODO l.204. |
| 202–203 | Open question: "what pins crowded layers below the flow-aligned tilt" | SUPERSEDED 2, 5; DRAFT_CHANGES A6 | "pins" refers to withdrawn pinning. A6's replacement ("follows d/ℓ_E") is itself NOT SUPPORTED across χ | STALE (both current text and proposed A6) | "what sets the director field behind crowded layers, to which their tilt locks, below the flow-aligned value". |
| 202–203 | "why sparse −½ layers retain their extra defects so poorly" | mirror_summary (small circles gain 1.13–1.24 of 2) | consistent | OK | — |
| 204 | red \todo: experimental references, naming systems | — | open | TODO | — |
| 207 | red \todo: acknowledgments, funding, computing | — | open | TODO | — |
| 5 (comment) | Word count (texcount) TODO | — | not run | TODO | Run `texcount` (PRL limit 3750 words incl. captions). |
| 45, 78, 103, 120 (comments) | "TODO(Benjamin): framing and literature; placeholder argument"; Fig. 1(c)/(d), 2(c), 3(a) panel TODOs | figures | Figs. 1–3 now have all panels; the intro is still flagged as a placeholder | TODO (stale comments) | Close or delete the comments. Confirm the intro framing. |
| log | `main_v2.log`: "A float is stuck" | — | layout | note | Check figure placement after the replots. |

### Citations
- All 11 \cite keys used in main_v2.tex exist in `reports/paper/refs.bib`: Doostmohammadi2018, Theillard2017, Opathalage2019, Shendruk2017, Hardouin2019, Hardouin2022, Norton2018, Klein2026, Kozhukhov2022, Kozhukhov2024, Fang2026.
- In refs.bib but not cited: Shendruk2015 (the MPCD nematic method paper; it should probably be cited in the Model next to Kozhukhov2022) and Head2024 (SI only).
- Missing citations:
  - l.53 "earlier simulations of disks and annuli";
  - Leslie angle / flow alignment (l.66, 133);
  - experiments with patterned anchoring (l.201, red TODO).
- Possible additions noted in the l.60–61 comment: Vafa 2023, Houston 2025, Ienaga 2025.

### Figures (files in `prl/figs/`)
- fig2_mechanism and fig3_tiltlaw (15 Oct) still carry the wrong comet direction. The corrected versions are only in `candidates_20261127/`.
- Fig. 2(a) is anisotropic (K1/K3); it needs a one-constant K = 44 replot.
- Fig. 3(b) plots all-frame ⟨|τ|⟩.
- fig4_shapes (27 Oct): panel (c) uses q; the ρ candidate (26 Nov) is not adopted. Panel (f) colour bar is at K = 32.5. Panel (d) legend "Circle" needs checking.
- fig1_observation (16 Oct): consistent with its caption. B2 (knee) is pending.

## Must-fix (prioritized)

1. **Withdrawn mechanism still in the text.**
   - l.72: K1 ≈ 42 / K3 ≈ 23. Use K ≈ 44, isotropic; state χ_HI = 0.5.
   - l.98–99: splay ≠ bend pinning, 80–110 kBT.
   - l.130: "elasticity alone ≈35°".
   - l.107: Fig. 2(a) "K1/K3 = 1.82".
   - l.202: "what pins crowded layers".
   Use DRAFT_CHANGES A1–A4. Do NOT use A6's d/ℓ_E wording (not supported).
2. **l.144 "ordered by the core depth in units of the alignment length".** Not supported across χ. Delete, or replace with the lock-to-the-field-behind picture (hypothesis, SM). Add the χ = 0.5 scope to the crowding numbers.
3. **l.96 lock "mean resultant length 0.99".** This is the common-mode statistic only. Replace with the per-defect fluctuation slopes (lock_slope_subcell.txt).
4. **Passive k = 1 (l.34, 48, 87, 198).** "A passive nematic places all 2k at the wall" needs k ≥ 2. The k = 1 pair sits inside (1 run).
5. **K = 44 rescaling of every kBT number.**
   - l.113: 375–475 / 200–510 / 180–200 become 570–640 / 320–690 / 245–255. One constant only.
   - l.169: 80–100 becomes ≈110–120.
   - l.173–179 and Fig. 4(f): shielding 1.6/17/14–27/27/180–230/140 become ≈2/22/19–36/37/240–310/190.
   Decide K first (DRAFT_CHANGES A1/A3).
6. **Figures.**
   - Promote the corrected Fig. 2(b) and Fig. 3(a) comets.
   - Replot Fig. 2(a) one-constant.
   - Fig. 3(b): coherent frames below λ 2.
   - Fig. 4(c): switch to ρ = 2k/P (candidate exists), with the matching text l.157, l.184–185 (0.012 at ρ ≈ 0.06; 0.61 at ρ 0.04; 0.10 at ρ 0.14) and the channel series.
7. **l.141 "Below λ≈2 the overcharged state itself breaks down".** Say "degrades": there is still a partial common tilt, and defects are not pinned at the sites.
8. **Seed counts.**
   - l.74 "675 runs" → 2250 runs, 10 seeds; l.188 "the same 675 cavities".
   - l.190 "≈30×" → "≈25× (10 seeds)".
   - l.180 DDG "4–5×, 22 vs 99" → 10-seed "3–5×".
9. **Scope qualifiers.**
   - Abstract l.35/38 and intro l.66: the tilt is flow-aligned for sparse layers only; 2k−2 holds in circles of a few ℓa.
   - l.49/l.186: one upper edge, 2.2 ℓa.
   - l.167/199: λ-robustness of the leak rests on k = 5 (2 seeds).
   - l.170: the exit rates are k = 6.
   - l.196: −k layers sit 0.67 below 2|k|+2.
10. **Small mismatches.**
    - l.165 "30–45 %" → 30–47 %.
    - l.89 tilt "61–66°" → 63–65°.
    - l.173 ≈17 vs caption ≈16 (pick one).
11. **Recheck before submission.** The Fig. 4(e) untilting run-up uses escape events from the pre-validation tracker. Recheck it with tracker2.
12. **Open items.**
    - Red TODOs l.204 (experimental refs) and l.207 (acknowledgments).
    - Missing citation l.53. Cite Shendruk2015 in the Model.
    - Run texcount.
    - Close the stale TODO comments (l.45 intro "placeholder").
    - Missing primary .txt files for the continuum ellipse transition and the hysteresis table.

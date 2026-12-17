# SI v4 cut list (17 Dec 2026)

`si_v4_tyler.tex` is trimmed from `si_v3_tyler.tex`, and `si_v4.tex` from `si_v3.tex`, with the same cuts, so both v4 SIs carry the same content. The v3 files are unchanged and remain the full alternative.
Pages: 34 → 24 (both). Figures: 30 → 19 (numbered S1–S19 in v4). Tables: 6 → 3 (S1, S2, S3 kept). Sections S1–S14 keep their order and numbers. S15 is deleted, so the movie captions are now S15 (text unchanged).
Retained `\label` keys are unchanged. Every number in v4 also occurs in v3: the multiset check passed for both files, with no number new or more frequent.
Layout only: floats changed from `[h]` to `[!htbp]`.

## Cuts per section

| Section | Cut | v3 labels removed |
|---|---|---|
| S1 Methods | Robustness to activity condensed to one sentence (circle 9.88–9.97 of 10, Q_b +1.01 to +1.06, C 0.97; ellipse within ≈5% of the wall law). All parameters and Table S1 kept. | — |
| S2 Observables | Tracker validation condensed (synthetic, closure, frame rate and gate in one sentence; identity-switch rates and the "20× undercount" aside dropped). Reference to the deleted S15 removed. | — |
| S3 Circles | Half-integer-winding paragraph dropped. | — |
| S4 Lock | "Fluctuations and mobility" paragraph dropped (Metropolis check, along-wall mobility). Clause on the reversed-vortex registry jump dropped. | — |
| S5 Energetics | Negative-winding (k = −6) energetics paragraph dropped. | — |
| S6 Imposed vortex | Paragraph on stick–slip of active layers under a reversed vortex dropped. | — |
| S7 Continuum | Active model: ellipse paragraph condensed, activity-regimes paragraph dropped. Flat wall: torque-ansatz paragraph condensed to one sentence (≈14° predicted vs 2–4° measured). Passive model, all equations and parameters kept. | fig:s_contell |
| S8 Tilt | Curved-streamline theory condensed (ODE dropped, aligned-angle formula and the 979-circle test kept). Size-threshold table replaced by its key entries. Residuals cut to one sentence (λ_eff and the U-scan dropped). Crowding: BIC model comparison, d√γ̇_w fits and d/ℓ_E slopes dropped; "what it is not" condensed. Current picture condensed. Overtilt mechanism flagged *Hypothesis*. Two sentences dropped from "Across λ" (fine-output seeds, fraction near homeotropic sites). | fig:s_crowddepth |
| S9 Flow | Point-defect (Stokeslet) model sentence and "resident layer is not advected" paragraph dropped. | — |
| S10 Shapes | Item (v), the effective restoring force (nearest-neighbor tracker, not re-validated), dropped. "Imposed vortices in active ellipses" and "width sets the number of vortices" condensed (same numbers). | fig:s_restoring |
| S11 Shielding | Condensed to construction, circles (2.2 / 23 / 194 / 189 kT, exchange in one sentence) and elongated (19 [36], 238 [307] kT). Jitter decomposition, maps at 0.99R, tip/flank shielding, wall-side cost and mirror layers dropped. | fig:s_vac, fig:s_shieldmirror |
| S12 Escape | Kept: validated run-up, event sets, elastic barrier, untilting and own jet, g(d), lobe erasure (condensed), force balance (condensed), summary. Dropped: viscometric lines (𝒬 criterion), budget table, closed-jet-law fit, tips and flanks, ovals, bulk-only-activity route. 3 figures kept. | fig:s_vort, fig:s_qcrit, tab:s_budget, fig:s_etsgreg, fig:s_bulkonly |
| S13 Mirror | Condensed to three paragraphs: the −½ layer holds (0.05 vs 2.0 / 4.7, ≈25× fewer escapes, circulation collapse), the −½ tilt lock (2\|k\|+2) and the crowded-wall gain (13.5 of 14; full at ρ ≳ 0.09; retention ≈90 vs 1100–1350 t.u.; seeded starts agree, no creation barrier). Traffic table and per-seed numbers dropped. | tab:mirror_rho |
| S14 Steady state | λ test dropped. The four-part dynamical balance merged into one paragraph: refill lowers the energy by 110–125 kT, ejection costs 80–115 kT, circle −42 kT, unique steady state 7.2 ± 0.1 from starts of 4, 7 or 10, exit flux 0.068 → 0.028. Self-limitation hypothesis details and refill flux dropped. Wall law kept in full. Channel limit and coherent-shear re-screening condensed into one paragraph (supports Movie S7). | fig:s_channel |
| S15 Layer vs bulk | Whole section deleted. The letters do not use it; the 4-cell band and its 3/5-cell sensitivity remain in S2. | si:layer, fig:s_layer |
| S16 → S15 Movies | Unchanged. | — |

## Step-1 map: what the letters take from the SI, and where it is in v4

| Letter claim, number or panel | v4 location |
|---|---|
| MPCD method, K ≈ 44 kT, λ, χ = 0.5, ζ = 0.07, ℓ_a = 22.2, anchoring θ_w = kφ, cavities, runs (Sec. S1, [SM]) | S1 (all paragraphs, Table S1) |
| N_wall, Q_b, 4-cell band, tilt, coherence C, circulation, escape definition | S2 |
| Fig 1(a–d,f): window 0.8–2.2 ℓ_a, occupancy 0.997, Q_b 1.01, 510 runs, diffuse layer beyond 2.2 | S3 (Table S2, Fig S1) |
| Tilt lock dτ/ds = 2(dθ_w/ds − κ); slopes 0.90–1.03 (driven passive), 0.8–0.9 crowded active (Sec. S4) | S4 (Testing the tilt lock), Fig S2 |
| Fig 2(a): 570–640 kT (k = 6), 320–690 (k = 4–8), 245–255 kT | S5, Fig S3 |
| Fig 2(c): passive imposed vortex ejects two, C 0.90–0.96/0.98, tumbling λ < 1 does not, A definition | S6 (Table S3, Fig S4); A in S1 |
| Passive Q-tensor under measured flow ejects without fitting; Fig 3(c) 29° at λ = 2, 22° at λ = 4 (removing wall shear) | S7.A, Fig S5 |
| Fig 2(b): active continuum model with backflow; continuum ellipse transition at aspect 1.4–1.6 | S7.B (Disk, Ellipses) |
| Fig 3(a): flat-wall zero mode, q_w, τ = 2θ_L = arccos(1/λ) | S7.C, Eq. (S tilt), Fig S6 |
| Fig 3(b): tilt within 3° for λ = 2–6 (63.0, 71.7, 74.8, 77.9 vs 60.0, 70.5, 75.5, 80.4); λ < 2 degrades; R_eq = 0.5 ℓ_a needs λ = 3 | S8.A (Across λ, threshold), Fig S7 |
| Sparse overtilt; crowding drop to ≈42° at ℓ_s = 7; drop vanishes at large λ (62.5/47.6 … 78.0/77.4); 3–4× smaller at χ = 1; active and passive alike (Movie S4) | S8.B (Observation, χ paragraph), Fig S8; residual sentence in S8.A |
| "Crowded layers lock to twice the director behind them" (Sec. S8) | S8.B Current picture (thin-shear test, 2.5-cell director) |
| Flow-aligned loops enclose +1 in 89–100% (97% circles) (Sec. S9) | S9 Topological form |
| Fig 4(a): single vortex lost at aspect 1.25–1.37 at every size | S10 One transition, Fig S11 (phase), width paragraph, Fig S13 |
| Fig 4(b): escape probability 18-fold drop ρ 0.04 → 0.14 (0.16 → 0.009); crowded cores barely follow inward flow (Sec. S10) | S10 How the layer is lost (i); Crowding suppresses escapes |
| Aspect-2 ellipses keep 2.0–2.8 vacancies for λ = 2–6 | S10 Stronger flow alignment |
| Fig 4(d): g(d), 30–47% transmitted near the wall | S12 Wall blocks the jet, Fig S17 |
| Fig 4(e): run-up, 162 371 escapes, ≈25 t.u. lead, 80° → 45° vs residents ≈65° | S12 Run-up (validated tracker) |
| "Leaves against an intact elastic barrier" (Movie S5: own jet, lobes) | S12 Elasticity, Untilting, Lobe paragraph, Figs S15–S16 |
| Fig 4(f): shell theorem, 2 kT ideal, ≈22 kT measured, 240–310 kT across ellipse; ≈190 kT vacancy field; entry triggers exit | S11, Fig S14 |
| Fig 4(g): −½ layer loses 0.05 vs 2 (up to 4.7), ≈25× fewer escapes, circulation 0.66 → 0.1; 13.5 of 14 | S13, Fig S18 |
| Wall law Q_b ≈ ν(ρ)P, ν ≈ 0.012 at ρ ≈ 0.06; released fractions 0.60 → 0.10; channels follow (Movie S6) | S14 wall law, Fig S19; channel limit |
| Unique steady state (4, 7, 10 → 7.2 ± 0.1); refilling a gap lowers the energy by 110–120 kT | S14 Dynamical balance |
| Movies S1–S7 | Movie captions (unchanged); Movie S7 supported by the re-screening sentence in S14 |
| Robustness at ζ = 0.06, 0.08 | S1 (one sentence) |

Nothing the letters cite was removed. Items kept beyond the brief because the letters need them: the residual sentence in S8 (supports the sparse overtilt), the condensed continuum-ellipse sentence in S7 (main_v3 quotes aspect 1.4–1.6), the S10 λ-ellipse paragraph (main_v3 quotes 2.0–2.8 vacancies), and the S11 vacancy-field and exchange sentence (main_v3 quotes ≈190 kT).

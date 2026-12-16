# PRL draft: origin of every number (audit 2026-10-15)

Every number in `main.tex` (text and captions) with its primary source: the analysis output that produced it, the conditions, and the date it was last checked.
Paths: `T/` = `reports/master/theory/`, `C/` = `runs/cavity/`. **Bold** = changed by the 2026-10-15 audit.
Circle-sweep numbers (marked ⟳) were re-checked against the 10-seed tables on 2026-10-16 (second pass): all unchanged within s.e.; fixes applied (k = 2–10 wording, spacing range, mirror band).

| Where (main.tex) | Number as quoted | Source | Conditions |
|---|---|---|---|
| Intro, Observation, Fig. 1 caption | **0.8 ≲ R/ℓa ≲ 2.2** (full layer + bulk +1) ⟳ | `C/analysis_weekend/criteria_all.csv` (q_slow, q_dens, q_knee); RESEARCH.md 2026-10-02 20:30 and status block | ζ 0.07, λ 2, +k, ρ ≤ 0.15; layer melts at 2.87 ℓa (bulk 1.8–1.9) |
| Model | ℓa = 22.2 cells (**measured here**; method of Kozhukhov 2024) | `runs/activeLength/L200/finite_size_results.txt` (22.21 ± 0.26) | ζ 0.07, periodic box |
| Model | K1 ≈ 42, K3 ≈ 23 kBT | `reports/master/data/frank_constants.txt` (42.1/22.6, 41.9/23.5) | passive MPCD |
| Model | **R = 0.2–2.9 ℓa**, k = 2–10 ⟳ | `C/server_main/main_act0.07/*/input.json` (0.23–2.87) | sweep has k = 1–20; text uses 2–10 |
| Model | aspect 1.1–2.5, 3 sizes, 675 runs | `T/energetics/perlength.txt`; `runs/shapes_server/manifest_shape_sweep.tsv` | ovals 1.12–2.46, ellipses 1.2–2.5; R_eq 1/1.5/2 ℓa; 3 seeds |
| Observation | **61–66°** wall-defect tilt at low wall density ⟳ | `T/tiltcrowd/tilt_crowding.txt` (coherent frames, C > 0.9, 10 seeds) | λ 2, k 2–10, R 0.8–2.2 ℓa: 64.6° (ρ ≈ 0.04), 63.0 (0.065), 59.2 (0.085), 54.7 (0.10), 49.4 (0.12), 44.2 (0.14); collapses on the spacing 2πR/(2k−2). Do NOT use flow_tilt.csv tilt_flow/tilt_coh at high ρ (sign flips and scatter pull them to 38°) |
| Anchoring | mean resultant 0.99 | `T/fluct/pinning/tilt_registry_active.txt` | k 3–10, ~147k frames |
| Anchoring | barrier 80–110 kBT (k 6) | `T/fluct/anisotropy_pinning.txt` (79.1–112.4) | core 0.5–2, first order in ΔK |
| Ejection | **375–475 kBT at k 6 (200–510, k 4–8)**; **180–200** (155–200) without flow | `T/ejection/ejection_energetics.txt` ("ring frustration"; "ejection cost without flow") | one-constant + anisotropic, cores 1.5/2.5; frustration = 2k ring forced from its natural winding tilts to a common τ |
| Fig. 2(a) | energies above the natural 2k ring | same file; `prl/figs/fig2_mechanism.py` | k 6 |
| Ejection | **tilt coherence 0.90–0.98**; tumbling never ejects | `T/provenance/swirl_summary.txt`; `T/reversals/swirl_tumble.txt` | passive k 6, imposed vortex; A 0.01 (λ 2: 0.90/0.96), λ 4: 0.96–0.98; λ 0.5: 12 wall, C 0.21 |
| Ejection | "reproduces the **thresholded ejection**" | `T/shear_tilt/scan.txt`; RESEARCH.md 2026-10-09 | continuum threshold U 0.2–0.3 (no map U ↔ A): qualitative |
| Tilt angle | ≈35° from elasticity alone (**defect-particle model**) | `T/defectmodel/scan_a2.txt` | A2 5, R/ℓa 1.0, half drive (median 35°; other conditions 9–31°) |
| Tilt angle | **29° at λ 2, 22° at λ 4 (above threshold)** | `T/shear_tilt/scan.txt` (95.9−66.7, 100.8−78.9) | U = 1; at U 0.3 λ 4 changes 11° |
| Tilt angle | **63.0, 71.7, 74.8, 77.9° at k 6**; k 4, 8 at λ 3, 6 within 3° | `T/energetics/tiltlaw.txt` | runs/lambda_circle, area 2500, 3 seeds |
| Tilt angle | breakdown below λ ≈ 2 | `T/energetics/tiltlaw.txt` | λ 1.5: wall 8.9/10, bulk +1.57, C 0.75 |
| Leaking | aspect 1.25–1.37, every size | `T/shapes/phase_shapes.txt` | both families, 3 sizes |
| Leaking | **continuum: similar transition at aspect 1.4–1.6** | RESEARCH.md 2026-10-09 (continuum ellipses) | k 6, λ 2, two activities |
| Leaking | **30–45 %** inward jet within 2 cells | `T/energetics/jetmap_ff12.txt` (0.30–0.33), `jetmap_oval.txt` (0.43–0.47) | circle + ε 1.4–2.0 / ovals |
| Leaking | untilting ≈40 t.u. | `T/energetics/etsg_reg.txt`, `selfflow_ff12.txt` | aspect ≥ 1.4 |
| Shielding | **ideal ring 1.6 kBT, measured full layers ≈17 (16) kBT** inside r < 0.6R | `T/bulkdyn/shielding_layer.txt` (circle_ideal 1.6; circle_meas 15.9 median); `vacancy_field.txt` (full 17) | one-constant K 32.5 kBT; layer part of V |
| Shielding | **14–27 kBT** ideal ellipse (without/with winding flux) | `shielding_layer.txt` (14.0); `T/bulkdyn/review_ellipse.txt` (26.8) | aspect 2, 10 ideal wall defects |
| Shielding | ≈27 kBT, 7 evenly spaced | `shielding_layer.txt` row ellipse_even7 (27.5; **row added**) | aspect 2 |
| Shielding, Fig. 4(f) | **180–230 kBT** (median, inside 0.6 level) measured ellipse | `shielding_layer.txt` (175.6); `review_ellipse.txt` (226.7 with flux) | 16 measured layers, 5–9 wall defects; 270 inside the 0.8 level |
| Wall exchange | ≈140 kBT vacancy/extra field; force points at hole in every frame (28/28) | `T/bulkdyn/vacancy_field.txt` (143/140; ⟨cos⟩ +1.00) | k 6, area 2500 |
| Wall exchange | **4–5× sooner, median 22 vs 99 t.u.**; goose another defect (60 %), anywhere | `vacancy_field.txt`; per size `T/bulkdyn/ddg.txt` (20/84, 32/188, 77/338) | shape-sweep circles R_eq 1–1.5, all k |
| Wall law | c ≈ 0.012 at q ≈ 0.03; **0.61 at q 0.02, 0.10 at q 0.07**; plateau above aspect 1.5 | `T/provenance/perlength_qbins.txt` | aspect ≥ 1.5, 63 runs per bin |
| Wall law | channel releases the same share **for W ≳ 18** | `T/energetics/perlength.py` docstring (0.39–0.46 at W 20–60 vs 0.41 at q 0.031); `T/channel/channel_narrow.txt` (W 12–14: 0.0–0.32) | L 192, m 6 |
| Wall law | circles hold +1 **up to R ≈ 2 ℓa** ⟳ | `perlength.txt` (+0.99/+1.02/+1.03 at R_eq 1/1.5/2); criteria_all.csv (≈ +1.8 at 2.9 ℓa) | |
| Mirror | **13.5 of 14 in the circle (R ≈ 1.25 ℓa), 13.0 at aspect 2** | `T/provenance/neglayer_summary.txt` (13.39–13.65; 12.86–13.12); main sweep k −6 R 1.23 ℓa, same 4-cell band: 13.47 ± 0.01 (10 seeds) | wall = within 4 cells (mirror.csv uses 3 cells: 13.1 at 1.23 ℓa; falls with R: 12.5 at 1.43, 11.2 at 1.72) |
| Mirror (SI only) | restoring force of wall −½ | `T/selfprop/restoring_mirror.txt` (−1.8 to −2.2 vs +k −0.0 to −0.8) | R_eq 1.27, 2 seeds |
| Mirror | **aspect ≥ 1.4: −½ layer loses 0.05 vs +½ 2.0 (up to 4.7); escape ≈30× lower (0.0006 vs 0.017 per 20 t.u.); circulation 0.66→0.1 (−k, R_eq 2)** | `T/shapes/mirror_summary.txt` (pooled rows; per-row table) from `shape_runs_mirror.csv` + `shape_runs.csv` | medians over k, ρ, 3 seeds, ellipses+ovals, all R_eq; loss = vacancies minus the circle at same R_eq; +k max 4.72 = ellipse 2.5, R_eq 2 |
| Mirror (SI) | −½ layer gains up to 0.9 above circle; Q_b 0.8→1.1; +k circulation 0.86→0.09 | `T/shapes/mirror_summary.txt` | R_eq 2, aspect 2.5 (ellipse 0.84, oval 0.90) |
| Intro | Klein et al.: up to ten excess +½ | literature (Klein2026) | not checkable from project files |
| Tilt (added 2026-10-19) | small cavities keep ~2k; R_eq 0.5 l_a needs λ 3 for the full state | `T/energetics/tiltlaw_lamsize_byR.txt` (R_eq 0.5: λ 2 → 11.31 wall, +0.31; λ 3 → 10.05, +0.97, C 0.90) | k 6, 5 seeds |
| Tilt (added 2026-10-19) | crowded layers ≈42° at spacing 7 cells (λ 2) | `T/tiltcrowd/` 10-seed circle window (tilt report fig1a; quadratic fit in log a) | coherent frames C > 0.9 |
| Tilt (added 2026-10-19) | crowding drop 15° at λ 2, < 1° at λ 6, spacings 17 vs 7 cells | `T/robust/robust_sets.txt` (coherent-layer tilt k06 vs k14: 62.5/47.6, 78.0/77.4) | area 2500, 3 seeds each |
| Steady state (added 2026-10-19; audit-fixed) | starts 4/7/10 → 7.2 ± 0.1 (aspect 2, k 6); 80–100 kBT; exits 0.068 → 0.028 per 20 t.u. | hysteresis: RESEARCH.md 2026-10-12 table (runs/hysteresis); exits: `T/provenance/dsqrts_exit.txt` (0.0676 → 0.0281; λ 2 only 0.065 → 0.026) | exits pooled over 49 elongated runs, aspect 1.4–2, λ 1.2/2/4 (perdef_ff36.npy); text says 'elongated cavities, aspect 1.4–2' |
| Tilt (SI/reports, audit 2026-10-19) | d√s fits: passive 20.3 + 106.7 d√s (2.3° rms), active 24.0 + 59.5 d√s (3.0° rms); depths 1.7→1.2 / 1.9→1.3 | `T/provenance/dsqrts_exit.txt` | as tilt report Fig. 5 |
| SI S10 wall-reaching swirl | eps1.5 A0.006: wall 9.5 both seeds, near-wall 0.43-0.50 v_rms, C 0.92-0.94, bulk +1.25; eps2 0.07-0.22, wall 7.5-7.8 | master/theory/robust/swirl_ellipse_wall.txt |

## v3 (main_v3.tex and main_v3_tyler.tex, 16 Dec 2026): numbers changed or added after the 16 Dec audit
T/ = reports/master/theory/. Full audit table: reports/audit_20261216/audit_prl.md. SI changes: reports/audit_20261216/si_v3_changes.md.

| Number as quoted | Source | Conditions |
|---|---|---|
| K ≈ 44 kBT, isotropic static response; χ = 0.5 | reports/master/data/frank_coupling_summary.txt, runs/Kresponse (RESEARCH 21–22 Oct) | fluctuation K1/K3 ≈ 2 is produced by χ |
| 2250 runs, 10 seeds (shapes) | runs/shapes_server/manifest_shape_sweep.tsv + manifest_seeds10.tsv; T/compare_3v10.txt | +k sweep |
| tilt 63–65° at low wall density | T/tiltcrowd/tilt_crowding.txt (64.6, 63.0) | coherent frames, λ 2, χ 0.5 |
| Fig. 1(c) window: Q_b = k − N_wall/2 mean 1.008 (0.87–1.13), vacant fraction +0.002 | T/crowd_protect/fig1c/bands_all.npz via fig1_observation.py sweepB() (printout) | 0.8 ≤ R/ℓa ≤ 2.2, ρ ≤ 0.15, 10 seeds, 51 points |
| lock fluctuation slope 0.90–1.03 (driven passive), 0.8–0.9 (crowded active) of 2k−2 | T/chi1/lock_slope_subcell.txt | sub-cell cores; driven = shear in outer 3 cells, k 4–16; active k ≥ 10 |
| ejection: ring 570–640 kBT (k 6), 320–690 (k 4–8); cost 245–255 (k 6) | T/ejection/ejection_K44.txt | one constant K 44, cores 1.5/2.5 |
| crowded tilt ≈42° at 7 cells; drop continuous | T/tiltcrowd/crowd_onset.txt (65.0 − 93 e^{−a/5.03}) | λ 2, χ 0.5, 496 circles |
| drop 3–4× smaller at χ = 1 | T/chi1/chi1_compare.txt (2.0 vs 7.3 deg, R/ℓa 1.43) | matched R/ℓa |
| crowded layers lock to twice the field behind them | T/swirl_thin/test2.txt | passive imposed vortex, shear in outer 3 cells |
| sparse overtilt 3–5° | T/tiltcrowd/tilt_crowding.txt (63–65 vs 60); chi1_compare | |
| jet transmission 30–47 % within two cells | T/energetics/jetmap_ff12.txt (0.30, 0.33; circle + ε 1.4–2.0), jetmap_oval.txt (0.47, 0.43) | |
| run-up: |τ| ≈ 80° → ≈ 45° over the last ≈ 25 t.u.; residents ≈ 65° | T/crowd_protect/runup/runup_v2.txt (81.3 at −40, 44.0 at 0; controls 64.5–71.5) | validated tracker, aspect ≥ 1.4, 162k escapes, 10 seeds |
| escape probability 0.16 → 0.009 per 20 t.u., 18-fold, ρ 0.04 → 0.14 | T/compare_3v10.txt; T/crowd_protect/exchange/shape_esc2.csv | aspect ≥ 1.4, 10 seeds |
| crowded cores barely follow inward flow | T/coreflow/coreflow.txt (OLS slope 0.61 vs 0.09 at depth 1–2) | aspect-2 ellipse, k 5 vs 14 |
| refill would lower energy by 110–120 kBT | T/energetics/steadyE_A_K44.txt (−110.4 to −122.7) | λ 2, aspect 1.4–2 |
| shielding (K 44): ideal ring ≈2, measured full ≈22, depleted ellipse 240–310, vacancy field ≈190 kBT | T/bulkdyn/shielding_layer.txt, review_ellipse.txt, vacancy_field.txt × 1.354; Fig. 4(f) printout 21.6 / 237.8 | r < 0.6 R level |
| wall law c ≈ 0.012 at ρ ≈ 0.06; released 0.60 (ρ 0.04), 0.10 (ρ 0.14) | T/energetics/perlength.txt (10 seeds); T/channel/channel_bulk_series.txt (channels) | aspect ≥ 1.5 |
| mirror escape ≈25× lower | T/crowd_protect/mirror10/mirror10_summary.txt (26.8 strict, 22 six-cell) | aspect ≥ 1.4, 10 seeds |
| loops enclose +1 in 89–100 % of aligned frames (97 % circles) | T/curvature/loop_winding.txt (y = 3 cells) | 4169 runs |
| aspect-2 ellipses (k 5) keep 2.0–2.8 vacancies, λ 2–6 | T/robust/robust_sets.txt | 2 seeds |

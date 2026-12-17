# Fixes proposed after the independent reviews of 17 Dec 2026

Sources: numbers review, main-figure script review, SI-figure script review, reference recheck. Items marked [verified] were re-run by Claude.
Applied already: refs.bib metadata (years, article numbers, entry types); lock-slope script fix (analysis only); matched run-up (analysis + candidate figure only).

## A. Letter text and figures
| # | Where | Now | Proposed | Status |
|---|---|---|---|---|
| A1 | Lock slopes (letter, SI S4) | driven passive 0.90–1.03; crowded active 0.80–0.86; sparse 0.37–0.68/0.72 | 0.85–0.98; 0.77–0.83; 0.34–0.68 (lock_slope_subcell_v2) | [verified] |
| A2 | Fig 4(e) + run-up text (letter, SI S12) | escapers 80°→45° over ≈25 t.u.; "starts more tilted" | matched selection: escapers tilted like residents (≈65–73°) until ≈20 t.u. before leaving, then untilt to ≈38°; crowded walls: escapers more tilted than residents (72–81° vs 58°) until ≈10 t.u. before | [verified], candidate figs/cand/fig4_shapes_matched |
| A3 | Loops enclose +1 | "89–100% in every cavity class" | "95–97% where such loops are common (86% in circles above 2.2 ℓa)" | [verified] |
| A4 | Mirror | "≃25 times less often" (old tracker) | "≃20 times less often (median, validated tracker)"; validated: 21× medians, 13× means | reviewer re-ran 2400 runs |
| A5 | Shielding | "up to ≃22 kBT" | "≈22 kBT (median over measured layers)" | |
| A6 | Ellipse tilt | "240–310 kBT" | "≈240 kBT (median)" as in main_v3 | |
| A7 | Fig 4 caption (Tyler) | "(a,b,g) Medians over sizes…" | per size for (a,g); (g) ellipses only (main_v3 wording) | |
| A8 | Fig 1 caption | "equal area (R_eq ≃ 1.5 ℓa)" | "similar area (R ≈ 1.4–1.5 ℓa)" (circles are main-sweep R = 1.43 ℓa) | |
| A9 | Refill | 110–120 kBT | 110–125 kBT | |
| A10 | Fig 3(b) | "standard error over realizations" | add "(2–3 realizations)" | |
| A11 | Citations | Guillamat2017 in "anchoring of prescribed winding"; Meacock2021 for layer formation; Peng2016 as active-defect steering; Klein "braid near the boundary"; MPCD refs right after K ≃ 44; "2k +½ at the wall" cites deGennes/Alexander only | drop/reword as listed in the reference report; add Klein2026 to the 2k statement | |
| A12 | Minor | "≈42° at 7 cells" (fit value); "exactly +1 up to 2.2 ℓa"; "exactly two" ejected | "≈43°"; "+1 (0.9–1.1)"; "two" | |

## B. SI
| # | Where | Issue | Proposed |
|---|---|---|---|
| B1 | S12 force balance (v3 and v4) | forcefit.py and selfflow.py average ring/core flows without an inside-cavity mask: b_ring 0.98 likely ≈0.7 | add mask, rerun forcefit_ff36, selfflow_ff12, compare_bulk; update numbers |
| B2 | 3-seed figures not labelled | fig:s_phase (phase_shapes), fig:s_mech(b), fig:s_contell, fig:s_restoring, fig:s_etsg/etsgreg | rerun phase_diagram.py and interval_coupling_cond.py on 10 seeds; contell medians from current shape_runs.csv; restoring and etsg come from the old-tracker recheck (running) |
| B3 | S12 escape paragraph | cos τ 0.14 → 0.72 quoted from selfflow_ff12, cites fig:s_etsg | quote ≈0.3 → 0.74 or cite fig:s_selfflow |
| B4 | S10 | fig:s_mech(a) plots means, text quotes medians | say "medians" in text or plot medians |
| B5 | Kozhukhov2024 in SI methods | stationarity/autocorrelation method attributed to the reference | reword as this work's method |
| B6 | Minor | ρ=0.16 runs inside "ρ ≤ 0.15" sets; passive 7.7 → 8.3 cells; "23 kBT (19–28)" → "(18–28)"; "0.24" → "0.23"; maps caption; tiltlaw double time cut (62.6 vs 63.0°); stale docstrings and headers | small edits / reruns |

## C. Code hygiene (no paper change)
- exchange_count2.py reads sys.argv[1] at import (move under __main__).
- tiltlaw.py skips the first half twice.
- fig4_shapes.py floor 3e-4 below axis 5e-4; stale docstrings in fig2/fig4 scripts.

## D. Old-tracker rechecks, batch B (validated tracker, 10 seeds)
| # | Result | Verdict | Change |
|---|---|---|---|
| D1 | Duck-duck-goose (S11, fig:s_vac f,g; main_v3 l.167 "exit of another defect anywhere on the ring") | CHANGES | the quick next exit is the same defect bouncing back in 63–66% of cases; after a settled entry another defect leaves 1.4–3.2× sooner than chance (pooled 1.9×), preferentially near the entry site (40% within 1.5 sites vs 18% uniform); no coupling in ellipses. Candidate figs/cand/fig_vacancy_field_vt. Letter: "…tends to trigger an exit of a nearby wall defect" |
| D2 | Mirror table (S13 v3) budget columns | HOLDS (10 seeds) | caption "10 seeds" |
| D3 | Mirror traffic, crowded walls | CHANGES | entries halve; stays 1700–2200 t.u.; exits by annihilation 66–77%, lost tracks 10%; retention conclusion stronger |
| D4 | Tumbling test (S14) | HOLDS, new numbers | depleting escapes 1.07±0.22 → 0.07±0.05 per wall defect per 10³ t.u. (λ 2 → 4); exits 4.8 → 0.55; entries 6.0 → 1.2 |
| D5 | Exit vs bulk charge (S14) | HOLDS | 1.95× / 0.89× |
| D6 | Exit vs vacancies (S14) | CHANGES in part | 0.125 / 0.094 / 0.064 / ≈0.06 per 20 t.u. (0/1/2/3–5 vacancies): falls then levels |
| D7 | Entry flux (S14) | CHANGES | old per-frame counts repeated each entry ~10×; deduplicated 12 → 32 entries per 10³ t.u. |

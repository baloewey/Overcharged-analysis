# Old-tracker analyses of SI Sec. S12, redone with the validated tracker (2026-12-18)

Scope: every S12 ("Wall defects escape by untilting into their own jet") analysis that still selected escapes with the
old 2-t.u. nearest-neighbour chain (`energetics.events`). Event source now: `energetics_general_vt.events_vt` (tracks from
`exchange_count2.tracks(frames, 9.0)`: prediction + Hungarian, 9-cell gate, at most 2 missed frames; escape = run-up
definition of `runup_v2.py`; depleting filters: resident 40 t.u., layer at most 2k-2, no swap, vacancy persists). This is the
event definition already used for the shape sweep (Fig. S-etsg). Everything else (run sets, lags, controls, flow sampling) is
unchanged. Flow averages are masked to fluid cells inside the cavity throughout (selfflow, forcefit: core and ring; vortdef and
qcrit were already masked).
No .tex file was edited and nothing was overwritten; new files carry `_vt`. Paths: T = reports/master/theory, E = T/energetics,
C = reports/paper/prl/figs/cand.

## Event counts (validated vs old chain)

| Run set | Runs | Old chain, depleting escapes used | Validated: all escapes | Validated: depleting (= used, cap 50/run never reached) |
|---|---|---|---|---|
| ff12 (fineflow + fineflow2) | 12 | 65 | 437 | 102 |
| ff36 (fineflow + fineflow2 + fineflow3) | 36 | **411** | 2818 | **611** |
| ovalfine (aspect 1.5, 1.9) | 12 | 105 | 765 | 175 |
| bulkfine (activity beyond 4 cells only) | 10 | 61 | 273 | 108 |

The validated tracker finds 1.5x more depleting escapes in the same runs (the old chain lost fast escapes in crowded layers and
required the chain to survive 2.5-cell steps).

## Summary of verdicts

| Item | Verdict | Key change |
|---|---|---|
| 0 Event sets | numbers change | ff36 611 depleting escapes (old 411), ff12 102 (old 65) |
| 1 Own jet (selfflow, ff12) | HOLDS WITH NEW NUMBERS | cos tau 0.18 -> 0.75; v_jet cos tau = measured excess (0.24 vs 0.24); v_def 0.06 / 0.37 |
| 2 Vortex lobes (vortdef, ff36) | HOLDS WITH NEW NUMBERS | wall lobe 0.01/0.05/0.18/0.34/0.44, 0.70 after; controls 0.07-0.11 |
| 3 Q criterion (qcrit, ff36) | HOLDS WITH NEW NUMBERS | 83% on a Q=0 line at departure (old 89%), 90% at +4..+6; Qn>0 57-62% vs 45-50% |
| 4 Force balance (forcefit, ff36; closed law ff12) | **CHANGES** (quantitative) | b_jet 0.96, b_ring 1.06, mu_n 0.0025 (x2), elastic drift -0.04 (x2); budget table rows; closed law R^2 0.25 vs 0.34 |
| 5 Wall regions (shape sweep 10 seeds + ff36) | HOLDS WITH NEW NUMBERS | tip controls 0.42-0.45 vs 0.26-0.34; 244/208/159 escapes; jet coeff 0.92-0.98; 79-88% on Q=0 |
| 6 Ovals | HOLDS WITH NEW NUMBERS | untilting precursor holds (10 seeds); 90% on Q=0 lines (old 92%) |
| 7 Passive-wall route (extra) | HOLDS (partial recheck) | b_0 +0.06 +- 0.01; fig_compare_bulk panel (d) / shear_trigger not redone |
| Main letters | unaffected | no number depends on these analyses |

## 0. Event-set paragraph (applies to all items)

si_v3_tyler.tex, "Event sets for the detailed analyses", current (verbatim):

```
with flow and defects every 2\,t.u.\ (area 2500, $k=6$, aspect 1--2), whose events come from the earlier 2-t.u.\ chain (nearest-neighbor tracker; not rechecked): the first 12 for
the own jet and its wall blocking, and all 36 (411 depleting escapes) for vorticity, $\mathcal Q$ criterion (defined below) and force balance. All curves are aligned on the
```

Proposed:

```
with flow and defects every 2\,t.u.\ (area 2500, $k=6$, aspect 1--2), with escapes from the same validated tracker and definitions (2818 escapes, 611 depleting, all used): the
first 12 (102 depleting escapes) for the own jet and its wall blocking, and all 36 (611) for vorticity, $\mathcal Q$ criterion (defined below) and force balance. All curves are aligned on the
```

Source comment, current: `%% figs/cand/scripts/etsg_shapes_K44_vt_10s.txt (762 runs, 1138 energy events); regsplit_ff36.txt (411; nearest-neighbor chain, not rechecked).`
Proposed: `%% figs/cand/scripts/etsg_shapes_K44_vt_10s.txt (762 runs, 1138 energy events); fine-flow sets: T/energetics/*_vt.py (events_vt; ff12 102, ff36 611 of 2818; old chain 65 / 411), regsplit_ff36_vt.txt.`

Same passage: si_v4_tyler.tex (identical sentence, but it ends "for the vortex lobes and the\nforce balance" -- there replace "whose events come from the earlier 2-t.u.\ chain (nearest-neighbor tracker; not rechecked): the first 12 for the own jet and its wall blocking, and all 36 (411 depleting escapes) for the vortex lobes and the" by "with escapes from the same validated tracker and definitions (2818 escapes, 611 depleting, all used): the first 12 (102 depleting escapes) for the own jet and its wall blocking, and all 36 (611) for the vortex lobes and the"); si_v3.tex and si_v4.tex have the same content in their own wording ("all 36 (411 depleting escapes)", "nearest-neighbour tracker; not rechecked") -- same substitutions (411 -> 611, add 102 for the 12, drop "not rechecked").

## 1. Own jet of escapers (selfflow; ff12; fig:s_selfflow)

- Original: E/selfflow_mask.py (masked; selfflow.py unmasked before), `TAG=_ff12 selfflow_mask.py fineflow/eps* fineflow2/eps*` (queue_mask.sh) -> E/selfflow_ff12_mask.txt; plot figs/v3/si/scripts/fig_selfflow_ff12_v3.py (cand/fig_selfflow_ff12_mask_v3.py for the masked version).
- New: E/selfflow_mask_vt.py (events_vt(run, lo=-20, hi=3, cap=50); escaper positions from the track, n-20..n+3) -> E/selfflow_ff12_mask_vt.txt/.npy/.log; plot C/scripts/fig_selfflow_ff12_v3_vt.py (`REPLOT=1 TAG=_ff12 reports/figstyle/run.sh ...`) -> **C/fig_selfflow_ff12_vt.png/.pdf** (replaces figs/v3/si/fig_selfflow_ff12.pdf).
- Events: 102 validated depleting escapes (old 65).

| Quantity (SI) | Old (old chain, masked) | New (validated, masked) |
|---|---|---|
| cos tau at -40 / 0 t.u. | 0.14 / 0.72 | 0.18 / 0.75 |
| inward flow at the defect, flat until ~-16 t.u., at 0 | 0.23 | 0.23 (0.226) |
| ring 4-8 cells, range -40..+4 | -0.01 to -0.03 | -0.01 to -0.04 (-0.006 to -0.037) |
| v_jet (bulk +1/2 own jet, median) | 0.32 | 0.32 (unchanged, 0.317) |
| v_jet cos tau vs measured excess at departure | 0.23 vs 0.24 | 0.24 vs 0.24 (0.237 vs 0.237) |
| excess below v_jet cos tau near the wall (-20..-10 t.u.) | ~0.05 | 0.05-0.07 |
| defect's own inward velocity at -10 / 0 | 0.08 / 0.34 | 0.06 / 0.37 |

Verdict: **HOLDS WITH NEW NUMBERS** (the own-jet law at departure is now exact; the run-up shape is unchanged).

Proposed text, si_v3_tyler.tex ("Untilting first, then a local inward jet"):

1. Current:
```
\runin{Untilting first, then a local inward jet.} In these events, the escaper untilts over $\approx40$\,t.u.: in the 12 fine-flow runs, $\cos\tau$ rises from 0.14 at $-40$\,t.u.\ to
0.72 at departure [Fig.~\ref{fig:s_selfflow}(b)];
```
Proposed:
```
\runin{Untilting first, then a local inward jet.} In these events, the escaper untilts over $\approx40$\,t.u.: in the 12 fine-flow runs, $\cos\tau$ rises from 0.18 at $-40$\,t.u.\ to
0.75 at departure [Fig.~\ref{fig:s_selfflow}(b)];
```
2. Current: `run-up (above) reaches the same value at departure (0.72) but separates from the residents only $\approx20$\,t.u.\ before.`
   Proposed: `run-up (above) reaches a similar value at departure (0.72) but separates from the residents only $\approx20$\,t.u.\ before.`
3. Current: `($-0.01$ to $-0.03$; fluid cells inside the cavity only); the burst is local to the defect.`
   Proposed: `($-0.01$ to $-0.04$; fluid cells inside the cavity only); the burst is local to the defect.`
4. Current: `For the escaper, $v_\mathrm{jet}\cos\tau$ predicts the measured excess at departure (0.23 vs 0.24); near the wall the
measured excess is $\approx0.05$ lower (see below). The defect's own inward velocity follows the flow at its core (0.08 at $-10$\,t.u., 0.34 at departure).`
   Proposed: `For the escaper, $v_\mathrm{jet}\cos\tau$ predicts the measured excess at departure (0.24 vs 0.24); near the wall the
measured excess is $\approx0.05$--0.07 lower (see below). The defect's own inward velocity follows the flow at its core (0.06 at $-10$\,t.u., 0.37 at departure).`
5. Caption, current: `\caption{\textbf{The escaper is carried out by its own jet.} Depleting escapes in the 12 fine-flow runs. (a)`
   Proposed: `\caption{\textbf{The escaper is carried out by its own jet.} Depleting escapes in the 12 fine-flow runs (validated tracker, 102 escapes). (a)`
   and swap the figure file (fig_selfflow_ff12 <- C/fig_selfflow_ff12_vt.pdf).

Other versions: si_v4_tyler.tex has the same sentences (1: "$\cos\tau$ rises from 0.14 at $-40$\,t.u. to 0.72 at departure in the 12 fine-flow runs" -> "0.18 ... 0.75"; 2: "reaches the same value at departure (0.72), but" -> "reaches a similar value at departure (0.72), but"; 3, 4, 5 verbatim as above). si_v3.tex / si_v4.tex (itemized wording): same numbers in the items "In these events the escaper untilts...", "(-0.01 to -0.03 ...)", "(0.23 vs 0.24)", "(0.08 at -10 t.u., 0.34 at departure)" and the caption "Depleting escapes in the 12 fine-flow runs." -- same substitutions.

Main letters: main_v3_tyler.tex / main_v3.tex quote no selfflow number; the sentence "Only then does its jet turn inward" (qualitative) still holds.

## 2. Vortex lobes (vortdef; ff36; fig:s_vort)

- Original: E/vortdef.py `vortdef.py ff36 <36 runs>` (queue_ff36.sh) -> vortdef_ff36.txt/.npy; plot figs/v3/si/scripts/fig_vortdef_ff36_v3.py.
- New: E/vortdef_vt.py (events_vt(run, lo=-20, hi=4, cap=50); already masked) -> E/vortdef_ff36_vt.txt/.npy/_runs.npy/_counts.npy; plot C/scripts/fig_vortdef_ff36_v3_vt.py (`reports/figstyle/run.sh fig_vortdef_ff36_v3_vt.py ff36`) -> **C/fig_vortdef_ff36_vt.png/.pdf** (replaces figs/v3/si/fig_vortdef_ff36.pdf).
- Events: 611 (old 411). The all-defect depth profile, omega_0 = 0.1206/t.u. and the wall-side lobe by depth (-0.13, 0.10, 0.35, 0.48, 0.60, 0.71-0.86) do not use events and are reproduced identically (sanity check).

| Escaper wall-side lobe / omega_0 | Old | New |
|---|---|---|
| -40 / -20 / -10 / -4 / 0 t.u. | 0.03 / 0.08 / 0.19 / 0.34 / 0.46 | 0.01 / 0.05 / 0.18 / 0.34 / 0.44 |
| just after departure (+4 t.u.) | 0.71 (quoted; file: 0.69) | 0.70 |
| controls | 0.07-0.14 | 0.07-0.11 |
| depth at -10 t.u. | 2.2 | 2.1 |
| escaper core vorticity -40 -> 0 | -0.033 -> -0.003 | -0.034 -> -0.006 |
| controls core | -0.03 | -0.03 (-0.024 to -0.030) |

Verdict: **HOLDS WITH NEW NUMBERS** (the recovery before motion is the same; early-lag lobe slightly lower).

Proposed text, si_v3_tyler.tex ("The wall erases one vortex lobe"):

Current:
```
vorticity ($-0.051$/t.u.\ at depth 1--2, against $+0.02$ for bulk $+\half$ defects). Crucially, in escapers the wall-side lobe recovers \emph{before} the defect moves: 0.03, 0.08,
0.19, 0.34 and 0.46 at $-40$, $-20$, $-10$, $-4$ and 0\,t.u., and 0.71 just after departure (controls 0.07--0.14). At $-10$\,t.u., the escaper is still 2.2 cells deep, where the
typical wall-side lobe is 0.10. The core vorticity of the escaper falls from $-0.033$ to $-0.003$/t.u.\ by departure (controls stay at $-0.03$): the escaper ends up riding its own
```
Proposed:
```
vorticity ($-0.051$/t.u.\ at depth 1--2, against $+0.02$ for bulk $+\half$ defects). Crucially, in escapers the wall-side lobe recovers \emph{before} the defect moves: 0.01, 0.05,
0.18, 0.34 and 0.44 at $-40$, $-20$, $-10$, $-4$ and 0\,t.u., and 0.70 just after departure (controls 0.07--0.11). At $-10$\,t.u., the escaper is still 2.1 cells deep, where the
typical wall-side lobe is 0.10. The core vorticity of the escaper falls from $-0.034$ to $-0.006$/t.u.\ by departure (controls stay at $-0.03$): the escaper ends up riding its own
```
Caption fig:s_vort, current: `Vorticity around wall $+\half$ defects (36 fine-flow runs).` -> proposed: `Vorticity around wall $+\half$ defects (36 fine-flow runs; 611 depleting escapes, validated tracker).` (omega_0 = 0.12 unchanged.)

Other versions: si_v4_tyler.tex / si_v4.tex: "(0.19 at $-10$\,t.u., while still 2.2 cells deep, and 0.46 at departure; controls 0.07--0.14)" -> "(0.18 at $-10$\,t.u., while still 2.1 cells deep, and 0.44 at departure; controls 0.07--0.11)". si_v3.tex: itemized "0.03, 0.08, 0.19, 0.34 and ..." and "still 2.2 cells deep" and core "-0.033 ... -0.003" -- same substitutions; caption "(36 fine-flow runs)" as above (si_v4*.tex have no vortdef figure).

## 3. Q criterion (qcrit; ff36, sigma 2.5; fig:s_qcrit)

- Original: E/qcrit.py `SIGMA=2.5 qcrit.py ff36s25 <36 runs>` (queue_ff36.sh) -> qcrit_ff36s25.txt/.npy; the SI figure is the qcrit.py figure itself (theory_report/figs/fig_qcrit_ff36s25.pdf; no v3 script).
- New: E/qcrit_vt.py -> E/qcrit_ff36s25_vt.txt/.npy/_runs.npy/_counts.npy; plot C/scripts/fig_qcrit_ff36s25_v3_vt.py (`SIGMA=2.5 reports/figstyle/run.sh fig_qcrit_ff36s25_v3_vt.py ff36s25`, redraw-only copy of qcrit_vt.py) -> **C/fig_qcrit_ff36s25_vt.png/.pdf** (replaces theory_report/figs/fig_qcrit_ff36s25.pdf, found through the SI graphicspath; copy it as figs/v3/si/fig_qcrit_ff36s25.pdf or update the includegraphics).
- Events: 611 (old 411). Defect-by-depth rows (+1/2, -1/2) are identical; the random reference points are re-drawn (different rng stream) and change by <= 0.01.

| Quantity | Old | New |
|---|---|---|
| escapers within 1 cell of a Q=0 line, -40..-10 t.u. | ~60% (58-64%) | ~60% (58-64%) |
| controls, same | 61-66% | 63-66% |
| at departure | 89% | 83% |
| at +4 / +6 t.u. | 91 / 94% | 90 / 90% |
| median distance after departure | 0.25 | 0.25 |
| Qn < 0 at departure | 64% | 67% |
| Qn > 0, -20..-10 t.u. | 61-65% | 57-62% |
| controls Qn > 0 | 42-51% | 45-50% |
| escapers Qn > 0 at -40 t.u. | 45% | 43% |
| free bulk +1/2 within 1 cell | 63% | 63% (no events) |
| wall +1/2 vs random within 1 cell | 47-70% vs 31-41% | 47-70% vs 31-41% |

Verdict: **HOLDS WITH NEW NUMBERS** (landing on a Q=0 line is a little less complete at departure, 83%, but reaches 90% within 4 t.u. and is still well above free bulk +1/2, 63%; the rotation-side lean before departure is weaker but clear: 57-62% vs 45-50%).

Proposed text, si_v3_tyler.tex ("Escapers land on viscometric lines"):

1. Current:
```
$\mathcal Q=0$ line as they leave [Fig.~\ref{fig:s_qcrit}(a), top]. About 60\% are within one cell of a line until $-10$\,t.u., as are the controls (61--66\%); the fraction then rises
to 89\% at departure and 91--94\% at $+4$ to $+6$\,t.u.\ (median distance 0.25 cells).
```
Proposed:
```
$\mathcal Q=0$ line as they leave [Fig.~\ref{fig:s_qcrit}(a), top]. About 60\% are within one cell of a line until $-10$\,t.u., as are the controls (63--66\%); the fraction then rises
to 83\% at departure and 90\% at $+4$ to $+6$\,t.u.\ (median distance 0.25 cells).
```
2. Current: `At departure, it sits on the strain side of the line (64\% have $\mathcal Q_n<0$)` -> proposed: `At departure, it sits on the strain side of the line (67\% have $\mathcal Q_n<0$)`.
3. Current:
```
before departure the escaper leans to the rotation side [Fig.~\ref{fig:s_qcrit}(a), bottom]: 61--65\% of escapers have $\mathcal Q_n>0$ from $-20$ to $-10$\,t.u., against 42--51\% of
the controls and 45\% of escapers at $-40$\,t.u.
```
Proposed:
```
before departure the escaper leans to the rotation side [Fig.~\ref{fig:s_qcrit}(a), bottom]: 57--62\% of escapers have $\mathcal Q_n>0$ from $-20$ to $-10$\,t.u., against 45--50\% of
the controls and 43\% of escapers at $-40$\,t.u.
```
4. Caption fig:s_qcrit, current: `(a) Escapers (black, 411 events; band: standard error)` -> proposed: `(a) Escapers (black, 611 events, validated tracker; band: standard error)`.

Other versions: si_v3.tex has the same numbers in its items ("About 60\% are ...", "64\% have", "61--65\%", "411 events" in the caption) -- same substitutions. si_v4_tyler.tex / si_v4.tex: no Q-criterion paragraph or figure (cut), nothing to change.


## 4. Force balance (forcefit; ff36; tab:s_budget; closed-jet-law variant on ff12)

- Original: E/forcefit_mask.py `NPROC=6 forcefit_mask.py ff36 <36 runs>` (queue_mask.sh) -> forcefit_ff36_mask.txt/.npy (masked; unmasked forcefit_ff36.txt before). Closed-law variant: no script existed (RESEARCH 2026-10-11, numbers from forcefit_ff12.npy).
- New: E/forcefit_vt.py (existed, never run; fixed two NameErrors, Q and sg; lo -21 -> -20 so escaper rows cover lags -19..+3 exactly as the old chain; NPROC env; `_counts.npy`) `forcefit_vt.py ff36_vt <36 runs>` -> E/forcefit_ff36_vt.txt/.npy (both UNMASKED and MASKED blocks; SI uses MASKED). `forcefit_vt.py ff12_vt <12 runs>` -> forcefit_ff12_vt.*; new E/closedlaw_vt.py -> E/closedlaw_ff12_vt.txt (reproduces the old R2 0.22 / alpha 0.79 / mu_n 0.0027 / residents 0.056 vs 0.055 exactly from forcefit_ff12.npy, then redoes them on the validated events). Default Frank constants as the original runs (effective K ~ 32.5); mu_n at K = 44 = value x 32.5/44, as in the SI.
- Events: 611 (old 411); 13 980 escaper frames (old 9413).

| Quantity (masked flows) | Old | New |
|---|---|---|
| free bulk +1/2: b_jet / b_ring | 0.64 +- 0.01 / 0.58 +- 0.01 | identical (no events) |
| escapers b_jet | 0.86 +- 0.02 | **0.96 +- 0.02** |
| escapers b_ring | 0.94 +- 0.04 | **1.06 +- 0.04** |
| mu_n (K = 44) [K ~ 32.5] | 0.0012 +- 0.0003 [0.0016] | **0.0025 +- 0.0003** [0.0034 +- 0.0005] |
| mu_n / free-defect mobility 0.0040 | ~1/3 | ~1/1.6 |
| elastic drift mu_n F0 | ~ -0.02 | **~ -0.04** |
| b_0 | +0.014 | +0.034 |
| R^2 | 0.30 | 0.35 |
| closed jet law (ff12, escapers + residents): R^2 closed vs measured | 0.22 vs 0.30 (unmasked) | 0.25 vs 0.34 (masked; unmasked 0.26 vs 0.35) |
| closed law mu_n at K = 32.5 (K = 44) | 0.0027 +- 0.0010 (0.0020) | 0.0028 +- 0.0011 (0.0021) |
| closed law vs measured inward jet of controls | 0.056 vs 0.055 (depth 2.1, cos tau 0.34) | 0.058 vs 0.055 (depth 2.1, cos tau 0.35) |

Budget table (masked; escapers; cells/t.u.):

| lag | measured old/new | model old/new | jet old/new | background old/new | elastic old/new |
|---|---|---|---|---|---|
| -20 | 0.01 / 0.01 | 0.03 / 0.03 | 0.07 / 0.08 | -0.04 / -0.05 | -0.02 / -0.04 |
| -10 | 0.06 / 0.06 | 0.06 / 0.06 | 0.10 / 0.11 | -0.03 / -0.04 | -0.02 / -0.04 |
| -4 | 0.14 / 0.15 | 0.12 / 0.12 | 0.14 / 0.15 | -0.01 / -0.02 | -0.02 / -0.04 |
| 0 | 0.36 / 0.38 | 0.18 / 0.20 | 0.20 / 0.22 | -0.01 / 0.00 | -0.02 / -0.04 |
| +6 | 0.31 / 0.39 | 0.31 / 0.36 | 0.33 / 0.37 | -0.02 / -0.01 | -0.02 / -0.04 |

Verdict: **CHANGES** (quantitatively). The qualitative conclusion holds -- the own jet dominates the run-up, the model tracks it and misses the burst at departure, the elastic drift is small -- but the escaper normal mobility doubles (0.0012 -> 0.0025 at K = 44; now only ~1.6x below the free-defect mobility instead of 3x), the elastic drift doubles to ~ -0.04 cells/t.u., and b_jet, b_ring move from 0.86/0.94 to 0.96/1.06 (escapers follow their own jet and the background flow almost one to one, more fully than free bulk defects, 0.64/0.58). The "Summary of the escape route" balance (+0.05 push vs -0.02 elastic) becomes +0.05 vs -0.04, i.e. closer to balance, which strengthens "balanced by elastic drift and pinning".

Proposed text, si_v3_tyler.tex ("Force balance"):

1. Current:
```
$b_\mathrm{jet}=0.86\pm0.02$, $b_\mathrm{ring}=0.94\pm0.04$, and the normal mobility is $\mu_n=0.0012\pm0.0003$\,cells$^2$/($\kT$\,t.u.) ($K=44$; the product $\mu_nF_0$ does not depend on $K$). That is
about 3$\times$ below the free-defect mobility (0.0040) and more than 10$\times$ below the along-wall mobility from layer fluctuations (0.025--0.05). We treat $\mu_n$ as a lower
estimate, since $F_0$ varies little and is noisy, which biases it down. The elastic pull is therefore a drift of only $\mu_nF_0\approx-0.02$\,cells/t.u. Table~\ref{tab:s_budget} gives
```
Proposed:
```
$b_\mathrm{jet}=0.96\pm0.02$, $b_\mathrm{ring}=1.06\pm0.04$, and the normal mobility is $\mu_n=0.0025\pm0.0003$\,cells$^2$/($\kT$\,t.u.) ($K=44$; the product $\mu_nF_0$ does not depend on $K$). That is
about 1.6$\times$ below the free-defect mobility (0.0040) and more than 10$\times$ below the along-wall mobility from layer fluctuations (0.025--0.05). We treat $\mu_n$ as a lower
estimate, since $F_0$ varies little and is noisy, which biases it down. The elastic pull is therefore a drift of only $\mu_nF_0\approx-0.04$\,cells/t.u. Table~\ref{tab:s_budget} gives
```
2. Table caption, current: `Inward velocity budget of depleting escapes (36 fine-flow runs, aligned on departure; cells/t.u.):` -> proposed: `Inward velocity budget of depleting escapes (36 fine-flow runs, 611 escapes, validated tracker, aligned on departure; cells/t.u.):`
3. Table rows, current:
```
$-20$ & 0.01 & 0.03 & 0.07 & $-0.04$ & $-0.02$ \\
$-10$ & 0.06 & 0.06 & 0.10 & $-0.03$ & $-0.02$ \\
$-4$  & 0.14 & 0.12 & 0.14 & $-0.01$ & $-0.02$ \\
0     & 0.36 & 0.18 & 0.20 & $-0.01$ & $-0.02$ \\
$+6$  & 0.31 & 0.31 & 0.33 & $-0.02$ & $-0.02$ \\ \hline
```
Proposed:
```
$-20$ & 0.01 & 0.03 & 0.08 & $-0.05$ & $-0.04$ \\
$-10$ & 0.06 & 0.06 & 0.11 & $-0.04$ & $-0.04$ \\
$-4$  & 0.15 & 0.12 & 0.15 & $-0.02$ & $-0.04$ \\
0     & 0.38 & 0.20 & 0.22 & 0.00 & $-0.04$ \\
$+6$  & 0.39 & 0.36 & 0.37 & $-0.01$ & $-0.04$ \\ \hline
```
(The model column also contains b_0 = +0.03, as before with +0.01; the terms do not add up to the model without it. Suggest adding "; the model includes the constant $b_0=0.03$" to the caption.)
4. Current:
```
measured jet (tilt and depth only; 12 runs), the fit is somewhat worse ($R^2$ 0.22 vs 0.30), with $\mu_n=0.0027\pm0.0010$ at $K=32.5$ (0.0020 at $K=44$).
%% RESEARCH l.1134 (ff12: R^2 0.22, mu_n 0.0027 +- 0.0010 at K 32.5). The '0.044 vs 0.044' control prediction of si.tex had no output file: dropped.
```
Proposed:
```
measured jet (tilt and depth only; 12 runs), the fit is somewhat worse ($R^2$ 0.25 vs 0.34), with $\mu_n=0.0028\pm0.0011$ at $K=32.5$ (0.0021 at $K=44$).
%% T/energetics/closedlaw_vt.py -> closedlaw_ff12_vt.txt (validated tracker, masked; reproduces the old R^2 0.22 / mu_n 0.0027 from forcefit_ff12.npy). Budget: forcefit_ff36_vt.txt (MASKED block).
```
5. "Summary of the escape route", current: `That push is balanced by an elastic
drift of $\approx-0.02$ and by pinning.` -> proposed: `That push is balanced by an elastic
drift of $\approx-0.04$ and by pinning.`
6. "The wall blocks the inward part of the jet", current: `predicts the inward jet of the controls exactly (0.056 vs 0.055 at depth 2.1, $\cos\tau=0.34$).` -> proposed: `predicts the inward jet of the controls (0.058 vs 0.055 at depth 2.1, $\cos\tau=0.35$).` (drop "exactly": 5% off).

Other versions: si_v4_tyler.tex / si_v4.tex ("For escapers (36 runs), $b_\mathrm{jet}=0.86\pm0.02$, $b_\mathrm{ring}=0.94\pm0.04$ and\n$\mu_n=0.0012\pm0.0003$ ... about 3$\times$ below the free-defect mobility (0.0040); ... drift of only $\mu_nF_0\approx-0.02$", Summary "elastic drift of $\approx-0.02$", and "(0.056 vs 0.055 at depth 2.1, $\cos\tau=0.34$)"): same substitutions (0.96, 1.06, 0.0025 +- 0.0003, 1.6x, -0.04, 0.058 vs 0.055, cos 0.35). They have no budget table or closed-law sentence. si_v3.tex: itemized "Free bulk +1/2: ... Escapers (36 runs ...", the budget table, the closed-law sentence "($R^2$ 0.22 vs 0.30), with $\mu_n=0.0027\pm0.0010$", the control prediction (0.056 vs 0.055) and the summary: all same substitutions.

Main letters: no force-balance number appears in main_v3_tyler.tex / main_v3.tex.

## 5. Escapes by wall region (regsplit; fig:s_etsgreg)

(a) Shape sweep (figure). Original: figs/v3/si/scripts/plot_etsg_reg_v3.py on etsg_shapes_reg_K44.npy (old chain, 3 seeds) -> figs/v3/si/fig_etsg_reg.pdf, etsg_reg_K44.txt. New: C/scripts/plot_etsg_reg_v3_vt.py on the validated shape-sweep events of energetics_general_vt (etsg_shapes_vt_cos.npy for cos tau, up to 10 per run; etsg_shapes_vt_E_s01-03/_s04-10.npy for F0, E6; region column 9 of those files, so no recomputation was needed; all 10 seeds) -> **C/fig_etsg_reg_vt.png/.pdf** (replaces figs/v3/si/fig_etsg_reg.pdf), C/scripts/etsg_reg_K44_vt_10s.txt.
(b) Fine flow (ff36). Original: E/regsplit.py -> regsplit_ff36.txt (unmasked forcefit_ff36.npy, vortdef_ff36, qcrit_ff36s25). New: E/regsplit_vt.py -> E/regsplit_ff36_vt.txt (masked forcefit_ff36_vt, vortdef_ff36_vt, qcrit_ff36s25_vt; regions of the validated events).

| Quantity | Old | New |
|---|---|---|
| shape sweep, aspect >= 1.4, escapes tip / mid / flank (cos tau) | 543 / 381 / 347 (3 seeds) | 1707 / 1876 / 1747 (10 seeds); energies 301-313 per region |
| controls cos tau: tip vs elsewhere | 0.46-0.47 vs 0.25-0.30 | 0.42-0.45 vs 0.26-0.34 (mid 0.33-0.34, flank 0.26-0.29) |
| escaper cos tau at 0 t.u. (tip/mid/flank) | 0.79 / 0.70 / 0.69 | 0.78 / 0.74 / 0.73 |
| ff36 escapes tip / mid / flank | 190 / 140 / 81 | 244 / 208 / 159 |
| ff36 jet coefficient by region | 0.82-0.90 (unmasked) | 0.92-0.98 (masked) |
| ff36 within 1 cell of Q=0 at departure | 87-91% | 79-88% (82-96% at +4 t.u.) |
| ff36 wall lobe at 0 / +4 t.u. | 0.40-0.58 / 0.67-0.77 | 0.40-0.54 / 0.63-0.87 |

Verdict: **HOLDS WITH NEW NUMBERS** (same run-up in every region; the tip layer is still the least tilted; one new detail: elastically, mid and flank escape sites are 13-19 kT cheaper than their controls at -40 t.u., tips only ~3 kT -- consistent with the dropped "flank sites cheaper" remark, not proposed for the text).

Proposed text, si_v3_tyler.tex ("Tips and flanks"):

Current:
```
escapes start at the tips. By wall region (Fig.~\ref{fig:s_etsgreg}; earlier nearest-neighbor tracker, 3 seeds), the depleting escapes share the same run-up: the tip layer is less tilted as a whole (controls $\cos\tau=0.46$--0.47
against 0.25--0.30 elsewhere), and in the flow (36 runs: 190 tip, 140 mid, 81 flank escapes) the jet coefficient is 0.82--0.90 and 87--91\% land on a $\mathcal Q=0$ line in every
region.
```
Proposed:
```
escapes start at the tips. By wall region (Fig.~\ref{fig:s_etsgreg}; validated tracker, 10 seeds), the depleting escapes share the same run-up: the tip layer is less tilted as a whole (controls $\cos\tau=0.42$--0.45
against 0.26--0.34 elsewhere), and in the flow (36 runs: 244 tip, 208 mid, 159 flank escapes) the jet coefficient is 0.92--0.98 and 79--88\% land on a $\mathcal Q=0$ line in every
region at departure (82--96\% 4\,t.u.\ later).
```
Caption, current: `mid, flank by the ellipse angle parameter), pooled over aspect $\ge1.4$ (earlier nearest-neighbor tracker; 3 seeds).}\label{fig:s_etsgreg}` -> proposed: `mid, flank by the ellipse angle parameter), pooled over aspect $\ge1.4$ (validated tracker; 10 seeds; legend: number of escapes).}\label{fig:s_etsgreg}`
Source comment, current: `%% sources: T/energetics/etsg_reg.txt, regsplit_ff36.txt. DROPPED (A11, audit): ...` -> replace the first sentence by `%% sources: figs/cand/scripts/etsg_reg_K44_vt_10s.txt (plot_etsg_reg_v3_vt.py), T/energetics/regsplit_ff36_vt.txt (validated tracker).`

Other versions: si_v3.tex has the same paragraph in its wording ("controls $\cos\tau=0.46$--0.47 against 0.25--0.30 elsewhere), and in the flow (36 runs: 190 t...") -- same substitutions; it does not say "earlier nearest-neighbor tracker". Not in si_v4_tyler.tex / si_v4.tex.


## 6. Ovals paragraph (si_v3_tyler.tex "Ovals.")

What it rests on (source comment and RESEARCH): (i) "untilting precursor" = escaper vs control cos tau in the shape-sweep Cassini ovals, E/ovaldef.py -> ovaldef.txt (old chain, seeds 1-3); (ii) own jet = E/selfflow.py `TAG=_oval` on runs/ovalfine (12 runs; unmasked); (iii) lobes = vortdef.py oval; (iv) "92% of departures" = qcrit.py ovals25; (v) g approx 0.45 = jetmap_oval (no events) and the refill energies = steadyE_oval_K44 (no events). (i)-(iv) used the old chain.

- New: E/ovaldef_vt.py -> E/ovaldef_vt.txt/.npy (all 10 seeds, ellipses and ovals, summary also for seeds 1-3); E/selfflow_mask_vt.py TAG=_oval -> selfflow_oval_mask_vt.txt; E/vortdef_vt.py oval -> vortdef_oval_vt.txt; E/qcrit_vt.py ovals25 -> qcrit_ovals25_vt.txt. ovalfine: 175 validated depleting escapes (old 105).

| Quantity | Old | New |
|---|---|---|
| shape-sweep ovals, aspect >= 1.4: escaper cos tau at -40 / -20 / -10 / 0 t.u. | 0.19-0.29 / 0.41-0.51 / 0.57-0.66 / 0.72-0.77 (3 seeds) | 0.24-0.30 / 0.38-0.48 / 0.50-0.62 / 0.69-0.77 (10 seeds, 1812-2212 depleting escapes per aspect in the second half) |
| controls, same lags | 0.20-0.40 (flat) | 0.23-0.37 (flat) |
| ovalfine own jet: excess vs v_jet cos tau at departure | 0.246 vs 0.240 (unmasked) | 0.232 vs 0.236 (masked) |
| ovalfine wall-side lobe / omega_0 at -40 / -10 / 0 / +4 | 0.01 / 0.20 / 0.55 / 0.83 (controls 0.06-0.14) | -0.07 / 0.17 / 0.52 / 0.77 (controls 0.03-0.09) |
| ovalfine within 1 cell of a Q=0 line at departure | 92% | 90% (86-91% at +4..+6) |

Verdict: **HOLDS WITH NEW NUMBERS** (only "92%" changes).

Proposed text, si_v3_tyler.tex. Current:
```
an own jet matching $v_\mathrm{jet}\cos\tau$ at departure, lobe erasure and recovery, and landing on $\mathcal Q=0$ lines in 92\% of departures. A depleted oval layer is equally far above
```
Proposed:
```
an own jet matching $v_\mathrm{jet}\cos\tau$ at departure, lobe erasure and recovery, and landing on $\mathcal Q=0$ lines in 90\% of departures (validated tracker). A depleted oval layer is equally far above
```
Source comment, current: `%% sources: vortdef_oval, qcrit_ovals25, selfflow_oval, jetmap_oval; T/energetics/steadyE_oval_K44.txt (-110.7 to -122.3 at eps 1.4-1.9).`
Proposed: `%% sources (validated tracker): ovaldef_vt.txt (shape-sweep ovals, 10 seeds), vortdef_oval_vt, qcrit_ovals25_vt, selfflow_oval_mask_vt (175 events; old chain 105); jetmap_oval; T/energetics/steadyE_oval_K44.txt (-110.7 to -122.3 at eps 1.4-1.9).`
Other versions: si_v3.tex has the same paragraph ("\paragraph{Ovals.} ... (untilting ..." with "92\%") -- same substitution. Not in si_v4_tyler.tex / si_v4.tex.

## 7. Also resting on the old chain: "A second route: active bulk, passive wall" (bulkfine; fig:s_bulkonly) -- not in the list, partly redone

- selfflow: E/selfflow_mask_vt.py TAG=_bulk -> E/selfflow_bulk_mask_vt.txt (108 validated depleting escapes of 273; old chain 61). Escaper cos tau 0.11 / 0.15 / 0.19 at -40 / -30 / -20 t.u. (old 0.20 / 0.20 / 0.23), 0.33 at -10, 0.59 at 0; own-jet excess ~0 in the band (-0.016..+0.002 until -10 t.u.); ring +0.005..+0.03 (inward). "No untilting precursor ($\cos\tau\approx0.2$ until $-20$\,t.u.)" -> holds; suggest "$\cos\tau\approx0.1$--0.2 until $-20$\,t.u.".
- force fit: E/forcefit_vt.py bulk_vt -> E/forcefit_bulk_vt.txt (masked): b_0 = +0.059 +- 0.008 (old masked +0.055 +- 0.014; SI quotes "+0.05\pm0.014"). Proposed: `($b_0=+0.05\pm0.014$)` -> `($b_0=+0.06\pm0.01$)`.
- NOT redone: fig_compare_bulk panel (d) and its wall-flow numbers come from shear_trigger.py (old events; tags _ff12/_bulk), and compare_bulk_mask.py reads selfflow_<tag>_mask.txt (old). A _vt copy of compare_bulk_mask.py pointing at selfflow_*_mask_vt.txt plus a shear_trigger_vt.py would be needed (both cheap: ~20 min). The rate "0.2--1.0 depleting escapes per wall defect per 1000\,t.u." was not traced.
- Verdict: **HOLDS** for the quoted numbers that were rechecked.

## Main letters

main_v3_tyler.tex / main_v3.tex: no number depends on items 1-7. The jet transmission 30-47% and Fig. 4d come from jetmap (all defects, no events); Fig. 4e is already the validated matched run-up. Only the qualitative "Only then does its jet turn inward, and it leaves against an intact elastic barrier" rests on selfflow (holds) and on the validated shape-sweep energetics.

## Code review

An independent read-only reviewer checked every _vt script against its original. It found one real bug, fixed before the script was run: regsplit_vt.py read the old vortdef/qcrit samples (would have mis-joined regions silently). Also removed a dead recompute branch in fig_vortdef_ff36_v3_vt.py that could have overwritten vortdef_ff36_runs.npy. Low-severity notes (not affecting results): events_vt hard-codes k > 0 (all runs here have k > 0); forcefit_vt gates rows on the unmasked core flow (0 rows differ in ff12); selfflow_mask_vt docstring swaps the names of columns 6/7. The smoke test also caught two NameErrors in the never-run forcefit_vt.py (Q, sg), fixed before the full run.

## Candidate figures (all viewed)

| Candidate | Replaces |
|---|---|
| figs/cand/fig_selfflow_ff12_vt.pdf/.png | figs/v3/si/fig_selfflow_ff12.pdf |
| figs/cand/fig_vortdef_ff36_vt.pdf/.png | figs/v3/si/fig_vortdef_ff36.pdf |
| figs/cand/fig_qcrit_ff36s25_vt.pdf/.png | fig_qcrit_ff36s25.pdf (currently taken from reports/theory_report/figs via graphicspath) |
| figs/cand/fig_etsg_reg_vt.pdf/.png | figs/v3/si/fig_etsg_reg.pdf |


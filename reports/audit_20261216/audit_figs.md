# Figure audit, PRL main figures 1–4 (16 Dec 2026)

Scope: `reports/paper/prl/main_v2.tex` captions and text vs `reports/paper/prl/figs/` scripts, PNGs, data and candidates. Checked against `SUPERSEDED.md` and `DRAFT_CHANGES_20261027.md` (A3, B).
Read-only. Every script was re-rendered into `/tmp/claude-1000/s/374687730336/scratchpad/figaudit/` and ran cleanly with the current data.

Status: **OK** = fine as is, **FIX** = must change before sending, **DECIDE** = needs your choice.

## Summary of file state

| Figure | Current PNG/PDF | Script vs output | Data vs output | Re-render |
|---|---|---|---|---|
| Fig. 1 | 16 Oct | up to date | data older than figure | byte-identical |
| Fig. 2 | 15 Oct | **stale**: script fixed 27 Nov (comet direction); only the candidate has the fix | data older | identical to `candidates_20261127/` |
| Fig. 3 | 15 Oct | **stale**: same | data older | identical to `candidates_20261127/` |
| Fig. 4 | 27 Oct 15:05 | up to date (the candidate needs env `PRL_F4C_CANDIDATE=1`) | `shape_runs.csv` (10 seeds, 27 Oct 15:00) is older; **`perlength.npy` (c) is still the 3-seed, 675-run file** | identical (both variants) |

- `main_v2.pdf` (22 Oct) predates the 27 Oct Fig. 4. Recompile after any figure change.
- Figs. 2 and 3 must be promoted from `candidates_20261127/`, or regenerated with `run.sh` in `figs/`. The `figs/` copies the tex includes still show the wrong comet direction.

---

## Fig. 1 (observation), `fig1_observation.py`

Data:
- `reports/master/data/dist_cavity__server_main__*.npz` (5 Oct);
- `runs/cavity/analysis_weekend/criteria_all.csv` (15 Oct);
- `runs/cavity/analysis_weekend/main_sweep.csv` (16 Oct);
- the run `server_main/main_act0.07/rho0.06/k06/s05`.

All present, and all older than the figure. The re-render reproduces it exactly.
Re-render output: window Q_b mean 1.013, wall excess −0.024, 50 points, snapshot wall count 10. These agree with the text values 1.01 and 0.997.

| Panel | Status | Issue | Action |
|---|---|---|---|
| (a) | OK | Four density maps with a shared log scale; the colourbar label defines the units and the −½ colour. Counts are given under each map. | None. |
| (b) | OK (minor) | The comets run tail to the wall (dot = head, tail along normal + τ), which matches the corrected convention. The grey bars are the anchoring director, but the caption does not say so. The panel writes `+c` where Eq. (1) writes "const". | Add "(grey: anchoring director)" to the caption. |
| (c) | **DECIDE** + FIX | B2 is pending: current knee-based pair vs alternative A (normalised vacant fraction alone) vs B (Q_b = k − N_wall/2 and f_vac on one partition). The alternatives plot **medians with no error bars**, while the caption says "mean ± s.e. over 10 seeds". `LA = 22.21` is hard-coded; SUPERSEDED #10 gives a measured ℓa(λ=2) = 22.6, a 2 % difference. The legend font is 5.8 pt. | Choose A or B (recommendation: B). Port the chosen variant into `fig1_observation.py` with mean ± s.e. so the caption stays true, or change the caption to "medians". Add the diffuse-layer note (beyond R ≈ 2.2 ℓa the layer is diffuse, deficit 4–12 cells from the wall). State which ℓa is used (22.2 is the calibration value; keep it, but be consistent with the SI). |
| (d) | OK | The comet convention is consistent (tail along ψ = ∇·Q direction, towards the wall). Vorticity colourbar labelled with units. | None. |

## Fig. 2 (mechanism), `fig2_mechanism.py`

Data:
- `T/ejection/ejection_energetics.txt` (8 Oct; K = 32.5 one-constant and anisotropic rows);
- `T/shear_tilt/state2_active_lam2.0_z0.3_A0.0.npz` (9 Oct);
- `runs/swirl_threshold/*` and `runs/swirl_tumble/*` (8–9 Oct).

All present.

| Panel | Status | Issue | Action |
|---|---|---|---|
| (a) | **FIX + DECIDE (A3)** | The line is `D[("anisotropic", 1.5)]`, i.e. the withdrawn K1/K3 = 1.82. The band spans both elasticities at the old K = 32.5. The caption says "lines: K1/K3 = 1.82; bands: elasticities and core sizes". `T/ejection/ejection_K44.txt` has the one-constant K = 44 rows in the same format. At k = 6 they give a ring frustration of **567–644 kBT** and an ejected structure of **236–260 kBT** (now 375–438 and 177–202). **The y-limit of 540 would clip the K = 44 ring line.** | Replot (recommended): point `parse_ej` at `ejection_K44.txt`, use `("one-constant", 1.5)` as the line and cores 1.5/2.5 as the band, and set ylim to about 0–720. Caption: "lines: one constant K = 44 kBT; bands: core sizes 1.5–2.5". Text l.113: "375–475 kBT … (200–510 for k = 4–8) … 180–200 kBT" becomes about "570–645 kBT (320–690 for k = 4–8) … 240–260 kBT"; the ratio of about 2.4 is unchanged. Note that k = 4 is strongly core-sensitive at K = 44 (318–353 vs 531–594). |
| (b) | **FIX** (use candidate) | The current `figs/fig2_mechanism.png` draws the +½ tails into the bulk; the 27 Nov candidate has them towards the wall. In the candidate several tails (4 cells long) cross the wall circle. The caption does not define the grey map (order S), the grey sticks (director) or the orange arrows (flow). | Promote the candidate. Optionally shorten the tails to 2.5 cells or clip them at R. Add the legend items to the caption. |
| (c) | OK (minor) | Tilt coherence C is not defined in this caption (it is first used here). | Add "C = \|⟨e^{iτ}⟩\| over wall +½". |

## Fig. 3 (tilt law), `fig3_tiltlaw.py`

Data:
- `T/energetics/tiltlaw.txt` (14 Oct; 2–3 seeds per point);
- `T/energetics/tiltlaw_coherent.npy` (25 Nov; used only in the non-default modes);
- `T/shear_tilt/scan.json` (9 Oct).

All present.

| Panel | Status | Issue | Action |
|---|---|---|---|
| (a) | **FIX** (use candidate) | The current PNG draws the comet tails into the bulk; the candidate is fixed (ψ = −π/2 + τ, tail towards the wall, arc from the normal). | Promote the candidate. |
| (b) | **FIX + DECIDE** | `tiltlaw(a1)` uses the default `mode="all"`, i.e. ⟨\|τ\|⟩ over all frames. That is the SUPERSEDED #9 problem: for λ < 2 the mean mixes signs and puts points 13–20° above arccos(1/λ) (k = 6: 69.7/64.8/61.4 at λ 0.8/1.2/1.5). The candidate has the same panel. The script already supports `mode="coh"` (frames with C > 0.9) and `lammin`. Coherent values at λ < 2 rest on few frames (k = 6 λ 0.8: 1 %; k = 8 λ 1.5: 3 %, s.e. 0.0), so they are fragile. Each point has 2–3 seeds, but the caption only says "over seeds". The inset font is 5.5 pt. | Option 1 (recommended): `lammin=2` in the main panel. The inset keeps λ < 2 and shows the count loss, and the text describes the partial coherent tilt at λ < 2. Option 2: `mode="coh"` with open symbols where the coherent fraction is < 0.3. The caption should then say what the average is over and give the number of seeds. Text l.141 "the overcharged state itself breaks down" must be reworded (SUPERSEDED #9). Inset font ≥ 6 pt. |
| (c) | OK (minor) | The values 67/68/96° and 79/79/101° match the text (29° and 22° changes). The y-label "Tilt of the wall layer" does not use the symbol τ that (b) uses. | Optional: "Wall-layer tilt τ (deg)". |

## Fig. 4 (beyond circles), `fig4_shapes.py`

Data:
- `T/shapes/shape_runs.csv` and `T/shapes/shape_runs_mirror.csv` (27 Oct, 2250 rows each = 10 seeds);
- `T/energetics/perlength.npy` (13 Oct, **675 rows = 3 seeds**);
- `T/energetics/jetmap_ff12.txt` and `T/energetics/jetmap_oval.txt` (12–14 Oct);
- `T/energetics/etsg_shapes.npy` (11 Oct);
- `T/bulkdyn/shield_wl/*` (14 Oct);
- `T/channel/channel_bulk_series.npy` (26 Nov, candidate only).

All present.

| Panel | Status | Issue | Action |
|---|---|---|---|
| (a) | OK | 10-seed data; the caption matches. | Text "675 cavities" (l.188) becomes 2250 runs / 10 seeds (SUPERSEDED #14). |
| (b) | **DECIDE (B1)** | Current: f_vac vs aspect per ρ. The alternatives (`fig4b_alternatives.png`, 10-seed data plus the validated-tracker `shape_esc2.csv`) are D (p_esc vs aspect per ρ, log) and E (vacancy map with the C = 0.85 contour). The docstring of `fig4b_alternatives.py` still says "675 runs, 3 seeds" (cosmetic). | Recommendation: D, if the crowding result (A7) enters the PRL, otherwise keep the current (b). If D: tighten the y-range (about 1e-3–0.5, now 1e-4–10), and update the caption and text ("escape probability per wall defect … 18-fold from ρ 0.04 to 0.14"). E only if (a) and (b) merge. |
| (c) | **FIX + DECIDE** (ρ candidate) | The current version uses q = k/P, which the user withdrew on 26 Nov in favour of ρ = 2k/P throughout. It has one channel point from **hard-coded** `CH_Q, CH_QB, CH_QBE = 0.031, 0.0132, 0.0004`. The candidate (ρ on the x-axis, channel series m 3–12 from `channel_bulk_series.npy`) is correct and matches `channel_bulk_series.txt`. In the candidate the legend's diamond handle touches its text, and most channel points have only 2 runs (s.e. ≈ 0 at m 11–12). Both versions use `perlength.npy` (3 seeds), although the 10-seed sweep exists. | Adopt the candidate. Rebuild `perlength.npy` from the 2250-run sweep (or state 3 seeds; SUPERSEDED #14 says they agree within scatter). Drop the hard-coded constants. Increase `handletextpad`. Caption: "against wall defect density ρ = 2k/P … periodic channels W = 40, m = 3–12 (diamonds, 2–4 runs)". Text l.184–185: convert q values to ρ (q 0.02/0.03/0.07 → ρ 0.04/0.06/0.14). |
| (d) | OK (minor) | The grey band (0–2 cells) is not explained in the caption. | Add "shaded: within two cells of the wall". |
| (e) | **FIX (verify)** | `etsg_shapes.npy` (11 Oct) picks escapers with the old 2 t.u. chain (RESEARCH 2292: "slow-escaper bias in crowded layers; re-picking with the validated tracker needs a ~6 h field rerun"). RESEARCH 2142: "Normal convention there (EllipseAB.Nn) not yet verified to match". The panel and the "≈40 t.u." text rest on these. | Before sending, re-pick events with the validated tracker (about 6 h on the server) or at least verify the normal convention. If there is no time, add an SM caveat. |
| (f) | **FIX** | `PIK = np.pi * 32.5`: the potential is in units of the withdrawn K = 32.5. At K = 44 every value scales ×1.354 (circle 15.9 → about 21.5 kBT, ellipse 175.6 → about 238 kBT). The caption (≈16 / ≈180 kBT), text l.173–179 (1.6, ≈17, 14–27, ≈27, 180–230, ≈140) and NUMBERS.md rows 29–32 all use K = 32.5. "Ellipse 2" is not self-explanatory. | Set K = 44 (one constant) in the script, rescale the colourbar (VM about 400), and update the caption, text and NUMBERS.md. Title: "Ellipse, aspect 2". |
| (g) | OK (minor) | 10-seed data. The −k curves at R_eq 2 go to −0.9 (a gain), while the text says the −½ layer "loses 0.05". That is a median over sizes, consistent but worth stating. The legend font is 5.5 pt. The text ratio "≈30×" should become ≈25× (10 seeds; SUPERSEDED #7). | Legend font ≥ 6 pt. Fix the text ratio. |

---

## Regeneration list

1. **Fig. 2**: promote `candidates_20261127/fig2_mechanism.*`, then apply the A3 one-constant replot of (a) and the caption legend items for (b).
2. **Fig. 3**: promote the candidate, then apply the (b) λ < 2 fix (`lammin=2` or `mode="coh"`) and the inset font.
3. **Fig. 4**:
   - (c) the ρ candidate, with a 10-seed `perlength`;
   - (f) at K = 44;
   - (e) re-pick or caveat;
   - (b) per the B1 decision;
   - the (g) legend font.
4. **Fig. 1**: (c) per the B2 decision; (b) a caption note only.
5. Recompile `main_v2.pdf` (22 Oct, stale).

## Decisions needed

- **Fig. 1(c)**: A or B. Recommendation: B, with error bars or a "medians" caption, plus the diffuse-layer note.
- **Fig. 2(a)**: replot with one constant K = 44 now (recommended; data ready in `ejection_K44.txt`) or keep an anisotropic sensitivity band. Either way the text numbers at l.113 change.
- **Fig. 3(b)**: drop λ < 2 from the main panel (recommended) or plot coherent-frame tilts.
- **Fig. 4(b)**: D or E, or keep the current panel. This is tied to A7 (does crowding enter the PRL?).
- **Fig. 4(c)**: adopt the ρ = 2k/P candidate (already decided in principle on 26 Nov; only formal promotion and caption/text changes remain).
- **Fig. 4(e)**: rerun the validated-tracker run-up (6 h) or caveat.

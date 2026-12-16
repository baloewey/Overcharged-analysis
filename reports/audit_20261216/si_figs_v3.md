# SI figures v3 (16 Dec 2026)

Regenerated SI figures are in `reports/paper/prl/figs/v3/si/`, as PDF and PNG, under the same base names the SI includes. To use them, point the SI graphicspath at `{figs/v3/si/}` ahead of `../../theory_report/figs/`. Figures not listed under "regenerated" keep their old file.

Scripts are copies of the originals with the output paths redirected. They are stored in `figs/v3/si/scripts/*_v3.py`, with the K = 44 text outputs beside them. All were run through `reports/figstyle/run.sh`. No figure, script or data file outside `figs/v3/si/` was changed. Every PNG was inspected, and legend overlaps were fixed.

T/ = reports/master/theory/. Figure numbers follow audit_si.md.

## Summary

| Fig. | file | status |
|---|---|---|
| S3 | tilted_structures | regenerated (K = 44, one panel) |
| S6 | fig_flatwall | regenerated ((b) dropped) |
| S7 | fig_tiltlaw | regenerated (coherent-frame tilt added to (a)) |
| S9 | fig_tiltcrowd_depth | regenerated ((c) dropped, (b) relabelled) |
| S13 | fig_shapes_mech | regenerated ((a) validated tracker, (c) dropped) |
| S14 | fig_restoring | needs caveat (not regenerated) |
| S16–S18 | fig_shielding_layer, fig_vacancy_field, fig_shielding_mirror | regenerated at K = 44 (beyond the list, by the K rule); vacancy (f, g): tracker to check |
| S19 | fig_etsg_shapes | regenerated (K = 44 data); escape events: caveat |
| S24 | fig_etsg_reg | regenerated (K = 44 data); escape events: caveat |
| S27 | fig_mirror_shapes | regenerated ((c) validated tracker, 10 seeds) |
| S28 | fig_perlength | regenerated (ρ = 2k/P, 10 seeds, channel series) |
| S29 | fig_channel | regenerated (ρ labels) |
| others | — | unchanged; S8 (3 seeds), S12 and S15 (3 seeds) are not handled here |

## Per figure

### S3 tilted_structures: regenerated
- **What changed.** The anisotropic panel (b) is dropped. The one-constant curves are rescaled to K = 44 (×44/32.5; the relaxed one-constant energy is linear in K). Same three pair positions, k = 6.
- **Data and script.** Data: T/ejection/tilted_structures.txt. Script: scripts/tilted_structures_v3.py.
- **New values.** ΔE ranges from −297 to −412 kBT (it was −219 to −304).
- **Caption.**
  - Replace "(a) One-constant elasticity ($K_1=K_3=32.5\,\kT$); (b) measured anisotropy ($K_1=42$, $K_3=23.1\,\kT$)." with "One constant, $K=44\,\kT$."
  - Replace "$\approx+180\,\kT$" with "$\approx+245\,\kT$" (ejection_K44.txt, k = 6: +244 to +256).
- **Text.** The section text must lose the anisotropic numbers.

### S6 fig_flatwall: regenerated
- **What changed.** Panel (a) only. Panel (b) plotted the withdrawn boundary-layer ansatz (Eq. s_tiltcorr) and is dropped.
- **Script.** scripts/fig_flatwall_v3.py.
- **Caption.** "Flat no-slip wall in simple shear (Q-tensor): tilt against $\lambda$ for several shear rates $s$ ($a_s=20$); dashed: $\arccos(1/\lambda)$." Delete everything from "(b) Measured tilt minus …" to "Dotted: equality."

### S7 fig_tiltlaw: regenerated
- **What changed.**
  - Panels (b) and (c) are unchanged.
  - In (a), open symbols with dashed lines show ⟨|τ|⟩ over all frames (as before). Filled symbols with solid lines show the tilt over coherent frames (C > 0.9) from T/energetics/tiltlaw_coherent.npy.
  - Coherent points are shown only where at least 5 % of frames are coherent. This drops k = 6 λ 0.8 (1 %) and k = 8 λ 1.5 (3 %).
- **Script.** scripts/fig_tiltlaw_v3.py.
- **Caveat.** tiltlaw_coherent.py iterates over all frames of each run (despite its docstring), while tiltlaw.py uses the second half. The two all-frame values differ by ≤ 2° (k = 6 λ 2: 63.0 vs 62.6).
- **Caption.**
  - Replace "(a) Mean wall-defect tilt $|\tau|$ against $\arccos(1/\lambda)$ (below $\lambda=2$ the layer is incoherent and the mean is not a flow-aligned tilt)" with "(a) Mean wall-defect tilt $|\tau|$ against $\lambda$: over all frames (open, dashed) and over coherent frames, $C>0.9$ (filled; shown where $\ge5\%$ of frames are coherent); line: $\arccos(1/\lambda)$. Below $\lambda=2$ a partial common tilt remains and the coherent-frame tilt approaches $\arccos(1/\lambda)$ (k = 6: 53.1° at λ 1.5 vs 48.2°; 47.1° at 1.2 vs 33.6°)."

### S9 fig_tiltcrowd_depth: regenerated
- **What changed.**
  - Panel (c) (the "correction term can only be ≥ 0" panel, withdrawn ansatz) is dropped.
  - Panel (b) keeps the same data and fits (active 24 + 59 d√s, 496 points; passive 20 + 107 d√s, 14 points).
  - (b) is retitled "Empirical ordering at χ_HI = 0.5"; the x-label "∝ depth / alignment length" is removed.
- **Source and script.** The original came from reports/tilt_report/report_figs.py ("Fig. 5: depth"; no SI-specific script existed). Script: scripts/fig_tiltcrowd_depth_v3.py.
- **Caption.** "(a) Core depth below the wall against the wall-defect spacing, active and passive. (b) Tilt against $d\sqrt{s}$ ($d$ core depth, $s$ wall shear rate) with linear fits: an empirical ordering within $\chi_\mathrm{HI}=0.5$ (it does not hold across $\chi$)." Delete "(c) …".

### S13 fig_shapes_mech: regenerated
- **Panel (a).** Recomputed with the validated tracker (T/crowd_protect/exchange/shape_esc2.csv) joined to T/shapes/shape_runs.csv (10 seeds, 2250 runs). It shows the escape probability per wall +½ per 20 t.u. (deeper than 6 cells 20 t.u. later), mean over k and seeds.
- **Values in (a).**
  - Circles: 0.011 / 0.004 / 0.001 at R_eq 1 / 1.5 / 2 ℓa.
  - Aspect ≥ 1.4: 0.054–0.077.
  - The old "3–7× more frequent" is wrong. The ratio is ≈5–60×, depending on size.
- **Panel (b).** Unchanged (wall counts per frame; no tracking).
- **Panel (c).** The escape-clustering "cascade" came from the old-chain avalanche_events.pkl, and no validated-tracker equivalent exists, so it is dropped.
- **Script.** scripts/fig_shapes_mech_v3.py.
- **Caption.**
  - "(a) Escape probability of a wall $+\half$ per 20\,t.u.\ (deeper than 6 cells 20\,t.u.\ later; validated tracker; mean over $k$ and 10 seeds) against aspect ratio (colours $R_\mathrm{eq}$; ellipses solid, ovals dashed)."
  - Keep (b).
  - Delete "(c) Rate of later escapes …".
  - Any "no cascade" claim in the text must go or be caveated (old chain).

### S14 fig_restoring: needs caveat (not regenerated)
- **Why.** The data are depth drifts from T/selfprop/selfprop_events.npz, built with the old nearest-neighbour chain (< 6 cells per 10 t.u.). There is no validated-tracker depth-drift file.
- **Options.** Keep the old figure with the caption caveat "Depth changes from the earlier nearest-neighbour tracker (not re-validated)", or drop it.

### S16–S18 fig_shielding_layer, fig_vacancy_field, fig_shielding_mirror: regenerated at K = 44
- **Why these were done.** They were not in the stale list, but audit_si listed them as "K = 32.5 colour scales", and the K rule applies.
- **What changed.**
  - PIK = π·44 (was π·32.5), so every value is ×1.354.
  - fig_shielding_layer: the colour limits are scaled (300 → 400 kBT, 3D zlim 100 → 135). Contours stay every 20.
  - fig_shielding_mirror: the bbox is tightened (titles were clipped) and the (d, h) y-range is raised so the legend clears the data.
  - fig_vacancy_field: the (g) y-range is raised to clear the legend.
- **Scripts.** scripts/plot_shielding_v3.py, plot_shielding_mirror_v3.py, vacancy_field_v3.py.
- **New K = 44 values** (in scripts/*_K44.txt):

  | Case | 0.6-level range (kBT) | 0.8-level range (kBT) |
  |---|---|---|
  | Circle, ideal | 2.2 (was 1.6) | 34 (was 25) |
  | Circle, measured | 21.6 (15.9) | 67 (49) |
  | Ellipse, ideal | 19.0 (14.0) | 80 (59) |
  | Ellipse, measured | 238 (176) | 366 (270) |
  | Ellipse, even 7 | 37 (27.5) | — |
  | Mirror circle, ideal 14 | 0.4 (0.3) | — |
  | Mirror ellipse, ideal 14 | 6.6 (4.9) | — |
  | Mirror circle, measured | 157 (116) | — |
  | Mirror ellipse, measured | 227 (167) | — |

  Vacancy field (0.6 level, IQR in brackets):
  - 9 wall +½: 194 [183–201] kBT.
  - 10 wall +½: 22.5 [18–28] kBT.
  - 11 wall +½: 189 kBT.
- **Caption (S16).** Add "one constant, $K=44\,\kT$".
- **Text.** The l.661–699 numbers scale by ×1.354.
- **Caveat.** fig_vacancy_field (f, g) (entry → exit timing, goose position) use kickout/kick_identity.track. Check whether that is the old chain; if it is, add a tracker caveat to the caption.

### S19 fig_etsg_shapes and S24 fig_etsg_reg: regenerated
- **What changed.**
  - Both scripts were repointed from the anisotropic etsg_shapes.npy / etsg_shapes_reg.npy to T/energetics/etsg_shapes_reg_K44.npy. It has the same 12408 rows and the same events, at one constant K = 44.
  - cos τ is unchanged (geometric). F0 and E6 change: for example, aspect 1.4 escaper E6 at −40 t.u. is 94 kBT and control 99 kBT. Full tables: scripts/etsg_*_K44.txt.
- **Scripts.** scripts/plot_etsg_v3.py, plot_etsg_reg_v3.py.
- **Caveat.** The escapers are still the events picked with the old 2 t.u. chain (etsg_K44_summary.txt: "biased towards slow escapes in crowded layers").
- **Caption.**
  - S19: add "Frank energies with one constant, $K=44\,\kT$; events identified with the earlier 2\,t.u.\ tracker."
  - S24: "As Fig. S19 (one constant, $K=44\,\kT$) …".
- **Text.** Section numbers (F0, E6, 50–85 / 80–100 kBT, etc.) must be read from the K44 tables if they came from the anisotropic set.

### S27 fig_mirror_shapes: regenerated
- **Panel (c).** Uses the validated tracker on both sides (6-cell criterion, same definition as before):
  - +k from crowd_protect/exchange/shape_esc2.csv;
  - −k from crowd_protect/mirror10/mirror_esc.csv.
  - The esc column of shape_runs_mirror.csv was still old-chain.
- **Panels (a), (b).** 10 seeds (they already were).
- **Panel (d).** The −k circulation exists only for seeds s01–s03 (1575 blank rows). (d) −k is a 3-seed median; +k has 10 seeds.
- **Script.** scripts/fig_mirror_shapes_v3.py.
- **Caption.**
  - Replace "medians over $k$, density and 3 seeds" with "medians over $k$, density and 10 seeds ((d), $-k$: 3 seeds)".
  - (c): "Escape probability of a wall defect per 20\,t.u.\ (ending deeper than 6 cells; validated tracker)".
  - Ratio for the text: ≈22× (6-cell) / 26× (strict) at aspect ≥ 1.4 (mirror10_summary.txt).

### S28 fig_perlength: regenerated
- **What changed.**
  - It uses the rebuilt 10-seed T/energetics/perlength.npy (2250 runs).
  - Colour bins are wall defect density ρ = 2k/P ≈ 0.04, 0.06, 0.09, 0.12, 0.14 (2× the old q bins).
  - (c) has an x-axis in ρ.
  - The channel is taken from T/channel/channel_bulk_series.{npy,txt} instead of the hard-coded q = 0.031 point:
    - in (a, b), the m = 6 channel (ρ = 0.0625, W = 40, L = 192, 4 runs): Q_b/P = 0.0130 ± 0.0005 and released fraction 0.42 ± 0.02;
    - in (c), the whole series m = 3–12 (ρ 0.031–0.125, 2–4 runs each).
- **Script.** scripts/fig_perlength_v3.py.
- **Caption.** "Bulk charge per unit wall length in the shape sweep (2250 runs, 10 seeds) and in periodic channels ($W=40$, $L=192$). (a) Against the aspect ratio; colour: wall defect density $\rho=2k/P$ (bins); marker: circle, ellipse or oval. The diamond at the right is the channel at $\rho=0.0625$ ($m=6$, 4 runs), the flat limit; compare it with the cavities of the same colour ($\rho\approx0.06$). (b) The same as the released fraction $Q_b/k$. (c) Against $\rho$: elongated cavities (aspect $\ge1.3$, black) collapse onto one curve that falls with $\rho$; circle-like ones (grey) lie below; diamonds: channels, $m=3$--12 (2--4 runs each)."
- **Text, l.973–985** (10-seed values, aspect ≥ 1.4, non-circles):
  - Q_b/P = 0.0119 / 0.0122 / 0.0101 / 0.0077 / 0.0071 at ρ ≈ 0.04 / 0.06 / 0.09 / 0.12 / 0.14.
  - Released fraction: 0.60 / 0.40 / 0.22 / 0.13 / 0.10.
  - "At q ≈ 0.03: 0.0122, 41 %" becomes "At ρ ≈ 0.06: 0.0122 per unit length, 40 % of the charge in the bulk".
  - "0.61 at q = 0.02 to 0.11 at q = 0.07" becomes "0.60 at ρ ≈ 0.04 to 0.10 at ρ ≈ 0.14".
  - "winding densities q = k/P from 0.019 to 0.072" becomes "wall defect densities ρ = 2k/P from 0.037 to 0.145".
  - "675 runs" becomes 2250.
  - Circle 0.0052 is unchanged; the aspect plateau 0.0098–0.0104 is unchanged.

### S29 fig_channel: regenerated
- **What changed.**
  - Only the labels: (b) title "$\rho=2m/L=0.0625$"; (d) legend "channel (ρ = 0.0625)" and "elongated cavities at ρ ≈ 0.06 (40 %)" (10-seed value, was 41 %).
  - The data and the shares (40.9 / 42.7 / 42.2 % at W 20 / 40 / 60) are unchanged.
- **Script.** scripts/channel_fig_v3.py.
- **Caption.**
  - "(b) Active at the wall defect density of the aspect-2 ellipse ($\rho=2m/L=0.0625$, i.e.\ $q=0.031$)".
  - "(d) … and the elongated cavities at $\rho\approx0.06$".
- **Text, l.991–993.** "$q=0.031$" becomes "$\rho=0.0625$".

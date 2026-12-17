# Symbol audit, 17 Dec 2026 (main_v3, main_v3_tyler, si_v3, si_v3_tyler)

Three read-only agent passes, spot-checked by Claude (movie order, κD on a flat wall, q=5, P undefined, τ_0 double use: all confirmed).
Nothing applied yet.

## Letters (both versions unless noted)

| Symbol | Problem | Proposed fix |
|---|---|---|
| P | never defined (Fig. 1 caption 2k/P) | "with P the wall perimeter" |
| R_eq | never defined | "equivalent radius R_eq (circle of equal area)" |
| ℓ_a, R | used in Fig. 1 caption before the text defines them | "active length ℓ_a", "circle radius R" in caption |
| cells, time units (t.u.) | never explained | "lengths in MPCD cells, times in MPCD time units" once in methods |
| aspect ratio | never defined | "aspect ratio (major/minor axis)" |
| θ = kφ | θ, φ not named | "director angle θ = kφ at azimuth φ" |
| q = 5 (Klein) | same thing as k | "windings up to k = 5" |
| s, θ_w | not named in dτ/ds = 2(dθ_w/ds − κ) | "s arclength, θ_w anchoring angle" |
| κ | curvature in the lock, but κD on a FLAT wall in Fig. 3 / text = anchoring winding rate | new symbol for the winding rate (e.g. q_w = dθ_w/ds) |
| c vs c(ρ) | lock constant and wall-law slope | rename wall-law slope (e.g. Q_b ≃ σ(ρ)P) |
| A | imposed vortex amplitude, no meaning/units | "peak speed A (cells per t.u.)" |
| K | value only, never named | "Frank constant K" |
| "tumbling" | not tied to λ | "(λ < 1)" |
| "wall occupancy" | undefined | N_wall/(2k−2), or use vacant fraction |
| Movies | Tyler letter cites S1, S3, S2, S6, S4, S5 | renumber in order of first citation |
| v3 only | SM, NIAMH-MPCD, s.e., t.u., r, "circulation", χ_HI, N=2k, δτ_j/δφ_j | spell out / define |

## SI (both versions; same issues)

Main pattern: overloaded symbols, not missing ones.

| Symbol | Meanings now | Proposed |
|---|---|---|
| a | cell size; core radius; Landau coeff.; defect spacing; Cassini b/a | keep a = cell; r_c core; A_L Landau; spacing see below; aspect for ovals |
| spacing | a, a_s, ℓ, L/2m | one symbol ℓ_s |
| s | arclength; fit slope; scan variable; pair position; shear rate; defect charge | keep arclength; shear γ̇_w; charge s_d; others renamed |
| τ_0 | time unit; seeded tilt (Table S1); flat-wall tilt 2θ_L | keep time unit; τ_seed; τ_∞ |
| A | box area; body acceleration; semi-major axis | 𝒜 area; keep A accel.; a_maj |
| U | Maier–Saupe; Q-model peak speed; potential U(d) | keep MS; v_0; V_eff(d) |
| ψ | defect orientation; stream function | Ψ stream function |
| ψ_w vs θ_w | both anchoring angle | θ_w (as in letter) |
| φ_n | normal direction; homeotropic sites | φ_n^h for sites |
| κ | curvature; π/a_s | q_w |
| Γ | Q-model mobility; torque | 𝒯 torque |
| D | slide distance; K/γ_1 | D_θ |
| α, c, f, g, q, Q(r), ρ_+ | multiple | rename per agent lists (α/c fit coeffs, h(r) profile, T(d) transmission, q_c cell charge, Q_enc(r), n_+) |
| ρ | 2k/P vs k/(πR_eq) in mirror section | 2|k|/P everywhere |
| circulation | normalised vs raw | define once in S2 |
| u vs v | velocity | v |

Undefined (SI): N_c, n̄, φ, "alignment", θ_q, q_∥, q_⊥, K_1, K_3 names, r/s/t_a fit, Z_{2k−2}, θ/α/θ_0 near a core, Γ, H, L, a, c, v, γ̇, η, f, σ (Q-model), "order" measure, v(r), S_2, S_4, BIC, ζ_eff, η, u_n, t_c, "0.6 level", s.d., ρ_+, "hazards", |x|/A, units of wall shear and body force.
Used before defined (SI): δt, ζ, Q-tensor, Q_b/vacancies/coherence (robustness paragraph in S1 before S2), wall law, L/W/m (channel), homeotropic, 𝒬 criterion, normalised circulation, "jet route".

## Content items found on the way (not symbols)
- si_v3_tyler l.119 uses K_1/K_3 ≈ 1.8 for the prescribed-director computation; l.100 gives 1.98 at χ = 0.5. Check which was used.
- si_v3.tex l.1195: a visible red \todo (your 22 Oct note) still renders in the PDF.
- si_v3.tex l.1123: "(B. Loewe's hypothesis)" in the text (already commented out in the Tyler SI).
- Energies quoted "in units of K/32.5" or at K = 32.5 in places (S5, S12): convert to K = 44.
- si_v3 l.1068: Unicode "+½" instead of \half.

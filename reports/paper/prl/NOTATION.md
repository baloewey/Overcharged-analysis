# Notation (fixed 17 Dec 2026; applies to main_v3, main_v3_tyler, si_v3, si_v3_tyler)

Kept as is (one meaning only from now on):
- a = MPCD cell size (unit of length, "cells"); τ_0 = time unit ("t.u."); k_BT unit of energy.
- s = arclength along the wall. φ = azimuth (polar angle about the cavity centre). θ = director angle.
- θ_w = anchoring angle at the wall (θ_w = kφ on circles; replaces ψ_w everywhere).
- ψ = orientation of a defect (from defects.dat); ψ_rel as before.
- κ = wall curvature only.
- c = the common constant in the tilt lock τ_j = (2k−2)φ_j + c only.
- U = Maier–Saupe mean-field potential only.
- Q = Q-tensor; Q_b = bulk charge; 𝒬 = the Okubo–Weiss-type criterion as defined.
- g(d) = transmitted fraction of the inward jet (as in Fig. 4(d)).
- A = amplitude of the imposed vortex: an azimuthal body acceleration (cells per t.u.²), as in Fig. 2(c) and SI Sec. S6.
- Γ = rotational mobility in the Q-tensor model. D = slide distance of the layer.
- ρ = 2|k|/P wall defect density, P = wall perimeter, R = circle radius, R_eq = radius of the circle of equal area.
- Aspect ratio = major/minor axis length (all shapes; for Cassini ovals measured on the outline).
- α = angle about a defect core.

Renamed:
| Old (meaning) | New |
|---|---|
| a (core radius) | r_c |
| a, a_s, ℓ, L/2m (spacing between neighbouring wall defects) | ℓ_s |
| a, c (Landau coefficients, Q-tensor model) | A_L, C_L |
| L (elastic constant, Q-tensor model) | L_Q |
| b/a (Cassini shape parameter) | β_C = b/a (shape parameter; say aspect ratio alongside) |
| κ = π/a_s, "κD" on a flat wall (anchoring winding rate) | q_w = dθ_w/ds |
| φ_n (homeotropic sites 2πn/(2k−2)) | φ^h_n |
| φ_n, φ_{n,j} (direction of the outward wall normal) | φ_⊥, φ_{⊥,j} |
| s (shear rate), γ̇ unnamed | γ̇ (wall shear rate γ̇_w where it is the wall value) |
| s (defect charge), s_d | s_d |
| s (pair position ±s) | ±x_p |
| s (scan variable in the slope scan) | p |
| s, r, t_a in r² = s(t_a − t) | r² = b_a(t_a − t), with r pair separation, t_a annihilation time, b_a fit constant |
| τ_0 (seeded tilt, Table S1) | τ_seed |
| τ_0 = 2θ_L (flat-wall tilt) | τ_∞ |
| A (box area) | 𝒜 |
| A in |x|/A (semi-major axis) | a_maj |
| A, g (channel body acceleration / force) | f_b (body force per unit mass), say units cells/t.u.² |
| U (peak speed of imposed flow, Q-model) | v_max |
| U(d) (effective potential) | V_eff(d) |
| ψ (stream function) | Ψ |
| Γ (torque) | 𝒯 |
| D = K/γ_1 | D_θ |
| c (spiral offset θ = φ + c) | c_0 |
| c(ρ) (wall-law slope Q_b ≃ c(ρ)P) | ν(ρ) |
| α, β, c (fit coefficients, escape regression) | b_jet, b_ring, b_0 |
| α (angle from a streamline) | ϑ |
| f(r) (imposed flow profile) | h(r) |
| q (cell charge) | z_c |
| Q(r) (enclosed charge) | Q_enc(r) |
| ρ_+ (local number density of +½) | n_+ |
| ρ = |k|/(πR_eq) | ρ = 2|k|/P |
| u (velocity) | v |
| Ω_0 (scalar) | ω_0 |
| "circulation" | define once in S2: normalized circulation ⟨v_φ⟩/v_rms; where a raw value is meant write "mean azimuthal speed ⟨v_φ⟩" |
| q (Klein's winding, letters) | k |
| "U(d)" etc. in SI figure axis labels | listed for regeneration, not changed in figures |

Not renamed: Movie numbers (handled separately).

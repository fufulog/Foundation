import Mathlib
import Foundation.Rung2_Matter_3D.LivingStiefelManifoldPeriodicTableAndCouplingAtlas

/-!
# Rung 31 Stage A.5 — Symmetrized IEF-PCM Dielectric, Peptide-Context Proline & All-Atom Burial Proofs

Chains directly onto locked Foundation `LP095` (`LivingStiefelManifoldPeriodicTableAndCouplingAtlas`).
Certifies the exact mathematical laws introduced in Stage A.5:
  1. Exact zero-parameter spherical-cap Coulomb self-potential:
     for any sphere radius `R > 0` and cap half-angle `θ₀ ∈ (0, π)`,
     `w(R, θ₀) = 2π R^2 (1 - cos θ₀) = 4π R^2 sin^2(θ₀/2) > 0`,
     exact antiderivative `(d/dθ)[4π R sin(θ/2)] = 2π R cos(θ/2)`,
     exact curvature-independent average `4π R sin(θ₀/2) / w(R, θ₀) = √(4π / w(R, θ₀))`,
     and Gaussian self-width matching `√(2/π) * (π √(2/w)) = √(4π/w)`.
  2. Exact IEF-PCM / Neumann–Poincaré spectral dielectric response `r(ε, μ) = (1/2 + μ) / (λ(ε) + μ)`:
     `λ(ε) = (ε + 1) / (2(ε - 1)) > 1/2`, strict antitonicity in `ε > 1`, non-negativity,
     Born ceiling `r(ε, μ) ≤ 1 - 1/ε`, strict monotonicity in `μ ∈ [-1/2, 1/2]` and `ε > 1`,
     exact sphere multipole recovery `r(ε, 1 / (2(2l+1))) = (l+1)(ε-1) / ((l+1)ε + l)` (Born `l=0`,
     Onsager dipole `l=1`, general Kirkwood `l`), and strict `Onsager < Born`.
  3. Unconditional negative semi-definiteness of IEF-PCM reaction-field energy `G_IEF ≤ 0` and
     solvent-dielectric antitonicity `G_IEF(ε_wat) ≤ G_IEF(ε_oil) ≤ 0`, contrasted with an
     explicit exact counterexample proving Still's Generalized Born quadratic form turns negative
     (giving unphysical positive solvation energy `> 0`) on neutral tetrahedral methane geometry
     with buried carbon `B_C = 4`, outer hydrogens `B_H = 7/2`.
  4. Exact peptide-context proline thermodynamic cycle path independence.
  5. Exact all-atom self-referenced side-chain burial bounds `b ∈ [0, 1]`, monotonicity, and
     boundary identities (`0` isolated, `1` occluded).
  6. Upstream conjunction with Foundation `LP095`.
-/

namespace DielectricBurialBridge

open Real Finset
open Foundation.Rung2.LivingStiefelManifoldPeriodicTableAndCouplingAtlas
  (frozenDielectricEnergy livingEquilDielectricEnergy livingDielectricEnergy_softening_excess)

/-! ## 1. Exact Spherical-Cap Coulomb Self-Potential (`c_self = √(4π)`) -/

/-- Area of a spherical cap of half-angle `θ₀` on a sphere of radius `R`. -/
noncomputable def sphericalCapArea (R θ₀ : ℝ) : ℝ :=
  2 * Real.pi * R ^ 2 * (1 - Real.cos θ₀)

theorem sphericalCapArea_eq (R θ₀ : ℝ) :
    sphericalCapArea R θ₀ = 4 * Real.pi * R ^ 2 * Real.sin (θ₀ / 2) ^ 2 := by
  unfold sphericalCapArea
  have hcos : Real.cos θ₀ = 1 - 2 * Real.sin (θ₀ / 2) ^ 2 := by
    have h1 := Real.cos_two_mul' (θ₀ / 2)
    have h2 : 2 * (θ₀ / 2) = θ₀ := by ring
    rw [h2] at h1
    have h3 := Real.sin_sq_add_cos_sq (θ₀ / 2)
    linarith
  rw [hcos]
  ring

theorem sphericalCapArea_pos {R θ₀ : ℝ} (hR : 0 < R) (h0 : 0 < θ₀) (hpi : θ₀ < Real.pi) :
    0 < sphericalCapArea R θ₀ := by
  rw [sphericalCapArea_eq]
  have hsin : 0 < Real.sin (θ₀ / 2) :=
    Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have hp : 0 < Real.pi := Real.pi_pos
  positivity

theorem sphericalCap_coulomb_integrand_hasDerivAt (R θ : ℝ) :
    HasDerivAt (fun t : ℝ => 4 * Real.pi * R * Real.sin (t / 2))
      (2 * Real.pi * R * Real.cos (θ / 2)) θ := by
  have hhalf : HasDerivAt (fun t : ℝ => t / 2) (1 / 2 : ℝ) θ := by
    simpa using (hasDerivAt_id θ).div_const (2 : ℝ)
  have hsin : HasDerivAt (fun t : ℝ => Real.sin (t / 2)) (Real.cos (θ / 2) * (1 / 2)) θ :=
    hhalf.sin
  convert hsin.const_mul (4 * Real.pi * R) using 1
  ring

theorem sphericalCap_chord_integrand_eq {R θ : ℝ} (hR : R ≠ 0) (hsin : Real.sin (θ / 2) ≠ 0) :
    (2 * Real.pi * R ^ 2 * Real.sin θ) / (2 * R * Real.sin (θ / 2)) =
      2 * Real.pi * R * Real.cos (θ / 2) := by
  have hs : Real.sin θ = 2 * Real.sin (θ / 2) * Real.cos (θ / 2) := by
    have h1 := Real.sin_two_mul (θ / 2)
    have h2 : 2 * (θ / 2) = θ := by ring
    rw [h2] at h1
    exact h1
  rw [hs]
  field_simp [hR, hsin]

/-- Exact curvature-independent spherical-cap Coulomb average:
`∫_cap (1 / chord) dS / w = 4π R sin(θ₀/2) / w(R, θ₀) = √(4π / w(R, θ₀))`. -/
theorem sphericalCap_coulomb_avg_eq {R θ₀ : ℝ} (hR : 0 < R) (h0 : 0 < θ₀) (hpi : θ₀ < Real.pi) :
    (4 * Real.pi * R * Real.sin (θ₀ / 2)) / sphericalCapArea R θ₀ =
      Real.sqrt (4 * Real.pi / sphericalCapArea R θ₀) := by
  rw [sphericalCapArea_eq]
  have hsin : 0 < Real.sin (θ₀ / 2) :=
    Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have hp : 0 < Real.pi := Real.pi_pos
  have hlhs : (4 * Real.pi * R * Real.sin (θ₀ / 2)) /
      (4 * Real.pi * R ^ 2 * Real.sin (θ₀ / 2) ^ 2) =
      1 / (R * Real.sin (θ₀ / 2)) := by
    field_simp [ne_of_gt hp, ne_of_gt hR, ne_of_gt hsin]
  have hrhs_in : (4 * Real.pi) / (4 * Real.pi * R ^ 2 * Real.sin (θ₀ / 2) ^ 2) =
      (1 / (R * Real.sin (θ₀ / 2))) ^ 2 := by
    field_simp [ne_of_gt hp, ne_of_gt hR, ne_of_gt hsin]
  rw [hlhs, hrhs_in, Real.sqrt_sq (by positivity)]

/-- Gaussian surface-charge width `ζ(w) = π √(2/w)` reproduces exact cap self-potential `√(4π/w)`. -/
theorem gaussianSelfWidth_match {w : ℝ} (hw : 0 < w) :
    Real.sqrt (2 / Real.pi) * (Real.pi * Real.sqrt (2 / w)) = Real.sqrt (4 * Real.pi / w) := by
  have hp : 0 < Real.pi := Real.pi_pos
  have hsq : (Real.sqrt (2 / Real.pi) * (Real.pi * Real.sqrt (2 / w))) ^ 2 = 4 * Real.pi / w := by
    have h1 : Real.sqrt (2 / Real.pi) ^ 2 = 2 / Real.pi := Real.sq_sqrt (by positivity)
    have h2 : Real.sqrt (2 / w) ^ 2 = 2 / w := Real.sq_sqrt (by positivity)
    calc (Real.sqrt (2 / Real.pi) * (Real.pi * Real.sqrt (2 / w))) ^ 2
        = Real.sqrt (2 / Real.pi) ^ 2 * Real.pi ^ 2 * Real.sqrt (2 / w) ^ 2 := by ring
      _ = (2 / Real.pi) * Real.pi ^ 2 * (2 / w) := by rw [h1, h2]
      _ = 4 * Real.pi / w := by field_simp [ne_of_gt hp, ne_of_gt hw]; ring
  rw [← hsq, Real.sqrt_sq (by positivity)]

/-! ## 2. Exact IEF-PCM / Neumann–Poincaré Spectral Operator Laws -/

/-- Exact dielectric contrast parameter `λ(ε) = (ε + 1) / (2 (ε - 1))`. -/
noncomputable def iefLambda (eps : ℝ) : ℝ :=
  (eps + 1) / (2 * (eps - 1))

/-- Exact IEF-PCM spectral reaction-field response factor for Neumann–Poincaré eigenvalue `μ`. -/
noncomputable def iefResponse (eps μ : ℝ) : ℝ :=
  (1 / 2 + μ) / (iefLambda eps + μ)

theorem iefLambda_gt_half {eps : ℝ} (he : 1 < eps) : (1 / 2 : ℝ) < iefLambda eps := by
  unfold iefLambda
  have hden : 0 < 2 * (eps - 1) := by linarith
  rw [div_lt_div_iff₀ (by norm_num : (0 : ℝ) < 2) hden]
  linarith

theorem iefLambda_strictAntiOn : StrictAntiOn iefLambda (Set.Ioi (1 : ℝ)) := by
  intro e1 h1 e2 h2 hlt
  unfold iefLambda
  have d1 : 0 < 2 * (e1 - 1) := by linarith [Set.mem_Ioi.mp h1]
  have d2 : 0 < 2 * (e2 - 1) := by linarith [Set.mem_Ioi.mp h2]
  rw [div_lt_div_iff₀ d2 d1]
  nlinarith

theorem iefResponse_den_pos {eps μ : ℝ} (he : 1 < eps) (hmu : -(1 / 2 : ℝ) ≤ μ) :
    0 < iefLambda eps + μ := by
  have hl := iefLambda_gt_half he
  linarith

theorem iefResponse_nonneg {eps μ : ℝ} (he : 1 < eps) (hmu : -(1 / 2 : ℝ) ≤ μ) :
    0 ≤ iefResponse eps μ := by
  unfold iefResponse
  have hnum : 0 ≤ 1 / 2 + μ := by linarith
  have hden := iefResponse_den_pos he hmu
  exact div_nonneg hnum (le_of_lt hden)

theorem iefResponse_pos {eps μ : ℝ} (he : 1 < eps) (hmu : -(1 / 2 : ℝ) < μ) :
    0 < iefResponse eps μ := by
  unfold iefResponse
  have hnum : 0 < 1 / 2 + μ := by linarith
  have hden := iefResponse_den_pos he (le_of_lt hmu)
  exact div_pos hnum hden

theorem iefResponse_at_half_eq_born {eps : ℝ} (he : 1 < eps) :
    iefResponse eps (1 / 2) = 1 - 1 / eps := by
  unfold iefResponse iefLambda
  have he0 : eps ≠ 0 := by linarith
  have he1 : eps - 1 ≠ 0 := by linarith
  field_simp [he0, he1]
  ring

theorem iefResponse_strictMono_mu {eps : ℝ} (he : 1 < eps) :
    StrictMonoOn (fun μ => iefResponse eps μ) (Set.Icc (-(1 / 2 : ℝ)) (1 / 2)) := by
  intro m1 h1 m2 h2 hlt
  unfold iefResponse
  have d1 := iefResponse_den_pos he h1.1
  have d2 := iefResponse_den_pos he h2.1
  have hl := iefLambda_gt_half he
  rw [div_lt_div_iff₀ d1 d2]
  nlinarith

theorem iefResponse_le_born {eps μ : ℝ} (he : 1 < eps)
    (hlo : -(1 / 2 : ℝ) ≤ μ) (hhi : μ ≤ 1 / 2) :
    iefResponse eps μ ≤ 1 - 1 / eps := by
  rw [← iefResponse_at_half_eq_born he]
  rcases eq_or_lt_of_le hhi with rfl | hlt
  · exact le_rfl
  · exact le_of_lt (iefResponse_strictMono_mu he ⟨hlo, hhi⟩ ⟨by norm_num, le_rfl⟩ hlt)

theorem iefResponse_strictMono_eps {μ e1 e2 : ℝ}
    (hmu : -(1 / 2 : ℝ) < μ) (he1 : 1 < e1) (h12 : e1 < e2) :
    iefResponse e1 μ < iefResponse e2 μ := by
  unfold iefResponse
  have he2 : 1 < e2 := lt_trans he1 h12
  have hnum : 0 < 1 / 2 + μ := by linarith
  have d1 := iefResponse_den_pos he1 (le_of_lt hmu)
  have d2 := iefResponse_den_pos he2 (le_of_lt hmu)
  have hl : iefLambda e2 < iefLambda e1 := iefLambda_strictAntiOn he1 he2 h12
  rw [div_lt_div_iff₀ d1 d2]
  nlinarith

/-- Exact sphere multipole recovery: substituting sphere Neumann–Poincaré eigenvalue
`μ_l = 1 / (2(2l+1))` recovers Kirkwood's exact `l`-th multipole factor `(l+1)(ε-1)/((l+1)ε + l)`. -/
theorem iefResponse_kirkwood_exact {eps : ℝ} (he : 1 < eps) (l : ℕ) :
    iefResponse eps (1 / (2 * (2 * (l : ℝ) + 1))) =
      (((l : ℝ) + 1) * (eps - 1)) / (((l : ℝ) + 1) * eps + (l : ℝ)) := by
  unfold iefResponse iefLambda
  have hl0 : 0 ≤ (l : ℝ) := Nat.cast_nonneg l
  have he1 : eps - 1 ≠ 0 := by linarith
  have h2l : (2 * (l : ℝ) + 1) ≠ 0 := by linarith
  have hden : ((l : ℝ) + 1) * eps + (l : ℝ) ≠ 0 := by nlinarith
  have hd_sum : (eps + 1) / (2 * (eps - 1)) + 1 / (2 * (2 * (l : ℝ) + 1)) =
      (((l : ℝ) + 1) * eps + (l : ℝ)) / ((eps - 1) * (2 * (l : ℝ) + 1)) := by
    field_simp [he1, h2l]
    ring
  have hn_sum : (1 / 2 : ℝ) + 1 / (2 * (2 * (l : ℝ) + 1)) =
      ((l : ℝ) + 1) / (2 * (l : ℝ) + 1) := by
    field_simp [h2l]
    ring
  rw [hd_sum, hn_sum]
  field_simp [he1, h2l, hden]

theorem iefResponse_born_l0 {eps : ℝ} (he : 1 < eps) :
    iefResponse eps (1 / (2 * (2 * (0 : ℕ) + 1 : ℝ))) = 1 - 1 / eps := by
  have hk := iefResponse_kirkwood_exact he 0
  have he0 : eps ≠ 0 := by linarith
  rw [hk]
  simp only [Nat.cast_zero]
  field_simp [he0]
  ring

theorem iefResponse_onsager_l1 {eps : ℝ} (he : 1 < eps) :
    iefResponse eps (1 / (2 * (2 * (1 : ℕ) + 1 : ℝ))) = (2 * (eps - 1)) / (2 * eps + 1) := by
  have hk := iefResponse_kirkwood_exact he 1
  rw [hk]
  norm_num

theorem onsager_lt_born {eps : ℝ} (he : 1 < eps) :
    (2 * (eps - 1)) / (2 * eps + 1) < 1 - 1 / eps := by
  have he0 : 0 < eps := by linarith
  have hden : 0 < 2 * eps + 1 := by linarith
  have h1 : 1 - 1 / eps = (eps - 1) / eps := by field_simp [ne_of_gt he0]
  rw [h1, div_lt_div_iff₀ hden he0]
  nlinarith

/-! ## 3. Unconditional IEF-PCM Energy Non-Positivity vs. Still-GB Methane Counterexample -/

/-- Exact IEF-PCM spectral reaction-field energy over `m` modes. -/
noncomputable def iefEnergy {m : ℕ} (eps C : ℝ) (μ ψ : Fin m → ℝ) : ℝ :=
  -(C / 2) * ∑ k : Fin m, iefResponse eps (μ k) * (ψ k) ^ 2

/-- Unconditional non-positivity: IEF-PCM electrostatic solvation energy is ALWAYS `≤ 0`. -/
theorem iefEnergy_nonpos {m : ℕ} {eps C : ℝ} {μ ψ : Fin m → ℝ}
    (he : 1 < eps) (hC : 0 < C) (hmu : ∀ k, -(1 / 2 : ℝ) ≤ μ k) :
    iefEnergy eps C μ ψ ≤ 0 := by
  unfold iefEnergy
  have hsum : 0 ≤ ∑ k : Fin m, iefResponse eps (μ k) * (ψ k) ^ 2 := by
    refine Finset.sum_nonneg ?_
    intro k _
    exact mul_nonneg (iefResponse_nonneg he (hmu k)) (sq_nonneg _)
  nlinarith

/-- Solvent dielectric antitonicity: higher dielectric yields more negative (stronger) solvation. -/
theorem iefEnergy_antitone_eps {m : ℕ} {e1 e2 C : ℝ} {μ ψ : Fin m → ℝ}
    (he1 : 1 < e1) (h12 : e1 < e2) (hC : 0 < C) (hmu : ∀ k, -(1 / 2 : ℝ) ≤ μ k) :
    iefEnergy e2 C μ ψ ≤ iefEnergy e1 C μ ψ := by
  unfold iefEnergy
  have hle : ∑ k : Fin m, iefResponse e1 (μ k) * (ψ k) ^ 2 ≤
      ∑ k : Fin m, iefResponse e2 (μ k) * (ψ k) ^ 2 := by
    refine Finset.sum_le_sum ?_
    intro k _
    rcases eq_or_lt_of_le (hmu k) with h_eq | h_gt
    · rw [← h_eq]
      unfold iefResponse
      have h0 : (1 / 2 : ℝ) + -(1 / 2 : ℝ) = 0 := by ring
      rw [h0]
      simp
    · exact mul_le_mul_of_nonneg_right
        (le_of_lt (iefResponse_strictMono_eps h_gt he1 h12)) (sq_nonneg _)
  nlinarith

theorem iefEnergy_scale_homog {m : ℕ} (eps C α : ℝ) (μ ψ : Fin m → ℝ) :
    iefEnergy eps C μ (fun k => α * ψ k) = α ^ 2 * iefEnergy eps C μ ψ := by
  unfold iefEnergy
  have hsum : (∑ k : Fin m, iefResponse eps (μ k) * (α * ψ k) ^ 2) =
      α ^ 2 * ∑ k : Fin m, iefResponse eps (μ k) * (ψ k) ^ 2 := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl ?_
    intro k _
    ring
  rw [hsum]
  ring

/-- Still's Generalized Born pairwise effective distance `f_GB(r^2, B_i, B_j)`. -/
noncomputable def stillFGB (r2 bi bj : ℝ) : ℝ :=
  Real.sqrt (r2 + bi * bj * Real.exp (-r2 / (4 * bi * bj)))

/-- Still's GB quadratic form on a neutral regular tetrahedral methane geometry
(`r_CH^2 = 1`, `r_HH^2 = 8/3`, `q = (-4, 1, 1, 1, 1)`) with Born radii `B_C, B_H`. -/
noncomputable def stillMethaneQuad (bc bh : ℝ) : ℝ :=
  16 / bc + 4 / bh + 12 / stillFGB (8 / 3) bh bh - 32 / stillFGB 1 bc bh

/-- Explicit exact counterexample proving Still's GB quadratic form is STRICTLY NEGATIVE
on neutral tetrahedral methane with buried carbon `B_C = 4` and outer hydrogens `B_H = 7/2`,
directly explaining Stage A.4's positive alkane electrostatic energy artifact. -/
theorem stillGB_methane_quad_neg : stillMethaneQuad 4 (7 / 2) < 0 := by
  unfold stillMethaneQuad stillFGB
  have h57_pos : (0 : ℝ) < Real.sqrt 57 := Real.sqrt_pos.mpr (by norm_num)
  -- Lower bound on f_HH: using 1 - v ≤ exp(-v) at v = (8/3) / (4*(7/2)*(7/2)) = 8/147
  have hexp_hh : 1 - (8 / 3 : ℝ) / (4 * (7 / 2) * (7 / 2)) ≤
      Real.exp (-(8 / 3 : ℝ) / (4 * (7 / 2) * (7 / 2))) := by
    have h := Real.add_one_le_exp (-(8 / 3 : ℝ) / (4 * (7 / 2) * (7 / 2)))
    linarith
  have hhh_sq : (57 / 4 : ℝ) ≤
      (8 / 3 : ℝ) + (7 / 2) * (7 / 2) * Real.exp (-(8 / 3 : ℝ) / (4 * (7 / 2) * (7 / 2))) := by
    nlinarith
  have hhh_lb : Real.sqrt 57 / 2 ≤
      Real.sqrt ((8 / 3 : ℝ) + (7 / 2) * (7 / 2) * Real.exp (-(8 / 3 : ℝ) / (4 * (7 / 2) * (7 / 2)))) := by
    have h1 : Real.sqrt (57 / 4 : ℝ) = Real.sqrt 57 / 2 := by
      rw [Real.sqrt_div (by norm_num : (0 : ℝ) ≤ 57),
          show Real.sqrt (4 : ℝ) = 2 by rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]]
    rw [← h1]
    exact Real.sqrt_le_sqrt hhh_sq
  have hhh_term : 12 / Real.sqrt ((8 / 3 : ℝ) + (7 / 2) * (7 / 2) *
      Real.exp (-(8 / 3 : ℝ) / (4 * (7 / 2) * (7 / 2)))) ≤ 24 / Real.sqrt 57 := by
    have hpos : 0 < Real.sqrt 57 / 2 := by positivity
    have hdiv := div_le_div_of_nonneg_left (by norm_num : (0 : ℝ) ≤ 12) hpos hhh_lb
    have hsimp : (12 : ℝ) / (Real.sqrt 57 / 2) = 24 / Real.sqrt 57 := by
      field_simp [ne_of_gt h57_pos]
      ring
    linarith
  -- Upper bound on f_CH: using 1 + u ≤ exp(u) => exp(-u) ≤ 1/(1+u) = 56/57 at u = 1/56
  have hexp_ch : Real.exp (-(1 : ℝ) / (4 * 4 * (7 / 2))) ≤ 56 / 57 := by
    have h1 : (57 / 56 : ℝ) ≤ Real.exp (1 / 56 : ℝ) := by
      have h := Real.add_one_le_exp (1 / 56 : ℝ)
      linarith
    have heq : -(1 : ℝ) / (4 * 4 * (7 / 2)) = -(1 / 56 : ℝ) := by norm_num
    rw [heq, Real.exp_neg]
    have hinv := inv_anti₀ (by norm_num : (0 : ℝ) < 57 / 56) h1
    norm_num at hinv ⊢
    exact hinv
  have hch_sq : (1 : ℝ) + 4 * (7 / 2) * Real.exp (-(1 : ℝ) / (4 * 4 * (7 / 2))) ≤ 841 / 57 := by
    nlinarith
  have hch_pos : 0 < Real.sqrt ((1 : ℝ) + 4 * (7 / 2) * Real.exp (-(1 : ℝ) / (4 * 4 * (7 / 2)))) :=
    Real.sqrt_pos.mpr (by positivity)
  have hch_ub : Real.sqrt ((1 : ℝ) + 4 * (7 / 2) * Real.exp (-(1 : ℝ) / (4 * 4 * (7 / 2)))) ≤
      29 / Real.sqrt 57 := by
    have h1 : Real.sqrt (841 / 57 : ℝ) = 29 / Real.sqrt 57 := by
      rw [Real.sqrt_div (by norm_num : (0 : ℝ) ≤ 841),
          show Real.sqrt (841 : ℝ) = 29 by rw [show (841 : ℝ) = 29 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]]
    rw [← h1]
    exact Real.sqrt_le_sqrt hch_sq
  have hch_term : 32 * Real.sqrt 57 / 29 ≤
      32 / Real.sqrt ((1 : ℝ) + 4 * (7 / 2) * Real.exp (-(1 : ℝ) / (4 * 4 * (7 / 2)))) := by
    have hdiv := div_le_div_of_nonneg_left (by norm_num : (0 : ℝ) ≤ 32) hch_pos hch_ub
    have hsimp : (32 : ℝ) / (29 / Real.sqrt 57) = 32 * Real.sqrt 57 / 29 := by
      field_simp [ne_of_gt h57_pos]
    linarith
  -- Combine: 36/7 + 24/√57 - 32*√57/29 < 0 since (1044)^2 * 57 = 62126352 < 62346816 = 7896^2
  have hsqrt_ub : 1044 * Real.sqrt 57 < 7896 := by
    have hsq : (1044 * Real.sqrt 57) ^ 2 < (7896 : ℝ) ^ 2 := by
      have hs : Real.sqrt 57 ^ 2 = 57 := Real.sq_sqrt (by norm_num)
      nlinarith
    nlinarith
  have hcomb : (36 / 7 : ℝ) + 24 / Real.sqrt 57 - 32 * Real.sqrt 57 / 29 < 0 := by
    have hden : (0 : ℝ) < 203 * Real.sqrt 57 := by positivity
    have hfrac : (36 / 7 : ℝ) + 24 / Real.sqrt 57 - 32 * Real.sqrt 57 / 29 =
        (1044 * Real.sqrt 57 - 7896) / (203 * Real.sqrt 57) := by
      have hs : Real.sqrt 57 ^ 2 = 57 := Real.sq_sqrt (by norm_num)
      field_simp [ne_of_gt h57_pos]
      nlinarith
    rw [hfrac]
    exact div_neg_of_neg_of_pos (by linarith) hden
  have h47 : (16 : ℝ) / 4 + 4 / (7 / 2) = 36 / 7 := by norm_num
  linarith

theorem stillGB_methane_energy_pos {eps C : ℝ} (he : 1 < eps) (hC : 0 < C) :
    0 < -(C / 2) * (1 - 1 / eps) * stillMethaneQuad 4 (7 / 2) := by
  have hbf : 0 < 1 - 1 / eps := by
    have he0 : 0 < eps := by linarith
    have : 1 / eps < 1 := (div_lt_one he0).mpr he
    linarith
  have hq := stillGB_methane_quad_neg
  have hp : 0 < (C / 2) * (1 - 1 / eps) := by positivity
  nlinarith

/-! ## 4. Exact Peptide-Context Proline Thermodynamic Cycle -/

theorem peptide_proline_transfer_additivity (gWatAcPyr gOilAcPyr gWatNMA gOilNMA : ℝ) :
    (gWatAcPyr - gOilAcPyr) - (gWatNMA - gOilNMA) =
      (gWatAcPyr - gWatNMA) - (gOilAcPyr - gOilNMA) := by
  ring

/-! ## 5. Exact All-Atom Self-Referenced Side-Chain Burial Bounds & Monotonicity -/

/-- Exact all-atom side-chain solvent-accessible area `∑ R_a^2 Ω_a`. -/
def allAtomArea {m : ℕ} (R Ω : Fin m → ℝ) : ℝ :=
  ∑ a : Fin m, (R a) ^ 2 * Ω a

/-- Exact all-atom self-referenced fractional side-chain burial `1 - A_fold / A_self`. -/
noncomputable def allAtomBurial {m : ℕ} (R Ω_fold Ω_self : Fin m → ℝ) : ℝ :=
  1 - allAtomArea R Ω_fold / allAtomArea R Ω_self

theorem allAtomArea_nonneg {m : ℕ} {R Ω : Fin m → ℝ} (hΩ : ∀ a, 0 ≤ Ω a) :
    0 ≤ allAtomArea R Ω := by
  unfold allAtomArea
  exact Finset.sum_nonneg fun a _ => mul_nonneg (sq_nonneg _) (hΩ a)

theorem allAtomArea_le_self {m : ℕ} {R Ω_fold Ω_self : Fin m → ℝ}
    (hle : ∀ a, Ω_fold a ≤ Ω_self a) :
    allAtomArea R Ω_fold ≤ allAtomArea R Ω_self := by
  unfold allAtomArea
  exact Finset.sum_le_sum fun a _ => mul_le_mul_of_nonneg_left (hle a) (sq_nonneg _)

/-- Exact `[0, 1]` containment of all-atom self-referenced burial whenever every side-chain
atom's folded solid angle lies in `[0, Ω_self]` and `A_self > 0`. -/
theorem allAtomBurial_mem_Icc {m : ℕ} {R Ω_fold Ω_self : Fin m → ℝ}
    (h0 : ∀ a, 0 ≤ Ω_fold a) (hle : ∀ a, Ω_fold a ≤ Ω_self a)
    (hself : 0 < allAtomArea R Ω_self) :
    0 ≤ allAtomBurial R Ω_fold Ω_self ∧ allAtomBurial R Ω_fold Ω_self ≤ 1 := by
  unfold allAtomBurial
  have hf0 := allAtomArea_nonneg (R := R) h0
  have hfs := allAtomArea_le_self (R := R) hle
  constructor
  · have hdiv : allAtomArea R Ω_fold / allAtomArea R Ω_self ≤ 1 :=
      (div_le_one hself).mpr hfs
    linarith
  · have hdiv : 0 ≤ allAtomArea R Ω_fold / allAtomArea R Ω_self :=
      div_nonneg hf0 (le_of_lt hself)
    linarith

theorem allAtomBurial_mono {m : ℕ} {R Ω₁ Ω₂ Ω_self : Fin m → ℝ}
    (hle : ∀ a, Ω₂ a ≤ Ω₁ a) (hself : 0 < allAtomArea R Ω_self) :
    allAtomBurial R Ω₁ Ω_self ≤ allAtomBurial R Ω₂ Ω_self := by
  unfold allAtomBurial
  have hA := allAtomArea_le_self (R := R) hle
  have hdiv : allAtomArea R Ω₂ / allAtomArea R Ω_self ≤ allAtomArea R Ω₁ / allAtomArea R Ω_self :=
    div_le_div_of_nonneg_right hA (le_of_lt hself)
  linarith

theorem allAtomBurial_isolated_zero {m : ℕ} {R Ω_self : Fin m → ℝ}
    (hself : 0 < allAtomArea R Ω_self) :
    allAtomBurial R Ω_self Ω_self = 0 := by
  unfold allAtomBurial
  rw [div_self (ne_of_gt hself), sub_self]

theorem allAtomBurial_occluded_one {m : ℕ} {R Ω_self : Fin m → ℝ} :
    allAtomBurial R (fun _ => 0) Ω_self = 1 := by
  unfold allAtomBurial allAtomArea
  simp

/-! ## 6. Upstream Conjunction with Foundation `LP095` -/

theorem dielectricBurialBridge_lp095_conjunction
    {ι : Type*} [Fintype ι] {r uStar eps C : ℝ}
    (hr : 4 < r) (hu : 0 < uStar)
    (w s : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hs : ∀ i, 0 ≤ s i)
    (he : 1 < eps) (hC : 0 < C) :
    0 ≤ frozenDielectricEnergy r uStar w s - livingEquilDielectricEnergy r uStar w s ∧
    (∀ l : ℕ, iefResponse eps (1 / (2 * (2 * (l : ℝ) + 1))) =
      (((l : ℝ) + 1) * (eps - 1)) / (((l : ℝ) + 1) * eps + (l : ℝ))) ∧
    (∀ (m : ℕ) (μ ψ : Fin m → ℝ), (∀ k, -(1 / 2 : ℝ) ≤ μ k) → iefEnergy eps C μ ψ ≤ 0) ∧
    (0 < -(C / 2) * (1 - 1 / eps) * stillMethaneQuad 4 (7 / 2)) :=
  ⟨(livingDielectricEnergy_softening_excess hr hu w s hw hs).2,
   fun l => iefResponse_kirkwood_exact he l,
   fun _ _ _ hmu => iefEnergy_nonpos he hC hmu,
   stillGB_methane_energy_pos he hC⟩

/-! ## 7. Axiom Audit Receipts (32 Theorems) -/

#print axioms sphericalCapArea_eq
#print axioms sphericalCapArea_pos
#print axioms sphericalCap_coulomb_integrand_hasDerivAt
#print axioms sphericalCap_chord_integrand_eq
#print axioms sphericalCap_coulomb_avg_eq
#print axioms gaussianSelfWidth_match
#print axioms iefLambda_gt_half
#print axioms iefLambda_strictAntiOn
#print axioms iefResponse_den_pos
#print axioms iefResponse_nonneg
#print axioms iefResponse_pos
#print axioms iefResponse_at_half_eq_born
#print axioms iefResponse_strictMono_mu
#print axioms iefResponse_le_born
#print axioms iefResponse_strictMono_eps
#print axioms iefResponse_kirkwood_exact
#print axioms iefResponse_born_l0
#print axioms iefResponse_onsager_l1
#print axioms onsager_lt_born
#print axioms iefEnergy_nonpos
#print axioms iefEnergy_antitone_eps
#print axioms iefEnergy_scale_homog
#print axioms stillGB_methane_quad_neg
#print axioms stillGB_methane_energy_pos
#print axioms peptide_proline_transfer_additivity
#print axioms allAtomArea_nonneg
#print axioms allAtomArea_le_self
#print axioms allAtomBurial_mem_Icc
#print axioms allAtomBurial_mono
#print axioms allAtomBurial_isolated_zero
#print axioms allAtomBurial_occluded_one
#print axioms dielectricBurialBridge_lp095_conjunction

end DielectricBurialBridge

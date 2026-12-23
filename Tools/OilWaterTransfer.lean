import Mathlib
import Foundation.Rung2_Matter_3D.LivingStiefelManifoldPeriodicTableAndCouplingAtlas

/-!
# Rung 31 Stage A.4 — Zero-Parameter Oil→Water Transfer Cycle Proofs

Chains directly onto locked Foundation `LP095` (`LivingStiefelManifoldPeriodicTableAndCouplingAtlas`).
Certifies the exact analytical laws introduced in Stage A.4's zero-parameter oil→water cycle:
  1. Carnahan–Starling zero-pressure liquid EOS `gCS(y) = (1 + y + y^2 - y^3) / (y (1 - y)^3)`:
     strict positivity on `(0, 1)`, exact derivative `(-1 + 4y + 4y^2 - y^4) / (y^2 (1 - y)^4)`,
     strict monotonicity on `[1/4, 1)`, and uniqueness of the liquid packing root `y_cyc ∈ [1/4, 1)`.
  2. Exact Reiss–Frisch–Lebowitz / Pierotti Scaled Particle Theory oil morphometric coefficients
     (`c0Oil > 0`, `c1Oil > 0`, `c2OilPY > 0`), strict monotonicity of `c2OilPY` in `y ∈ (0, 1)`,
     strict positivity of `sptOilWork`, and exact `C^1` match at `R = 0`.
  3. Zero-dipole Clausius–Mossotti oil dielectric `epsOil(φ) = (1 + 2φ) / (1 - φ)`:
     `epsOil φ > 1`, exact Born factor `1 - 1 / epsOil φ = 3φ / (1 + 2φ)`, and monotonicity of
     `1 - 1 / ε` in `ε > 1`.
  4. Exact dielectric boundary inflation monotonicity (`a6_oil ≤ a6_wat → B_wat ≤ B_oil`) and
     strict negativity of single-ion oil→water Born transfer energy when `1 < ε_oil < ε_w` and
     `0 < B_w ≤ B_oil`.
  5. Exact Stokes sphere-normal antiderivatives (`stokesX, stokesY, stokesZ`) on a circle of
     latitude `(sin α cos φ, sin α sin φ, cos α)` and full-circle cap identity `π sin^2 α`,
     underpinning Stage A.4's exact `1e-15` analytical Minkowski volume `V_vdW`.
  6. Exact thermodynamic cycle additivity, antisymmetry, and upstream conjunction with `LP095`.
-/

namespace OilWaterTransfer

open Real
open Foundation.Rung2.LivingStiefelManifoldPeriodicTableAndCouplingAtlas
  (frozenDielectricEnergy livingEquilDielectricEnergy livingDielectricEnergy_softening_excess)

/-! ## 1. Carnahan–Starling Zero-Pressure Liquid Equation of State -/

/-- Zero-pressure Carnahan–Starling packing function `g_CS(y) = (1 + y + y^2 - y^3) / (y (1 - y)^3)`. -/
noncomputable def gCS (y : ℝ) : ℝ :=
  (1 + y + y ^ 2 - y ^ 3) / (y * (1 - y) ^ 3)

theorem gCS_pos {y : ℝ} (hy0 : 0 < y) (hy1 : y < 1) : 0 < gCS y := by
  unfold gCS
  have h1y : 0 < 1 - y := by linarith
  have hnum : 0 < 1 + y + y ^ 2 - y ^ 3 := by
    have : 1 + y + y ^ 2 - y ^ 3 = 1 + y + y ^ 2 * (1 - y) := by ring
    rw [this]
    positivity
  positivity

theorem gCS_hasDerivAt {y : ℝ} (hy0 : y ≠ 0) (hy1 : y ≠ 1) :
    HasDerivAt gCS ((-1 + 4 * y + 4 * y ^ 2 - y ^ 4) / (y ^ 2 * (1 - y) ^ 4)) y := by
  unfold gCS
  have h1y : 1 - y ≠ 0 := sub_ne_zero.mpr hy1.symm
  have hden_ne : y * (1 - y) ^ 3 ≠ 0 := mul_ne_zero hy0 (pow_ne_zero 3 h1y)
  have hnum : HasDerivAt (fun t : ℝ => 1 + t + t ^ 2 - t ^ 3) (1 + 2 * y - 3 * y ^ 2) y := by
    have d0 : HasDerivAt (fun _ : ℝ => (1 : ℝ)) 0 y := hasDerivAt_const y 1
    have d1 : HasDerivAt (fun t : ℝ => t) 1 y := hasDerivAt_id y
    have d2 : HasDerivAt (fun t : ℝ => t ^ 2) (2 * y ^ 1) y := hasDerivAt_pow 2 y
    have d3 : HasDerivAt (fun t : ℝ => t ^ 3) (3 * y ^ 2) y := hasDerivAt_pow 3 y
    convert ((d0.add d1).add d2).sub d3 using 1
    ring
  have h1sub : HasDerivAt (fun t : ℝ => 1 - t) (-1) y := by
    convert (hasDerivAt_const y (1 : ℝ)).sub (hasDerivAt_id y) using 1
    ring
  have hcube : HasDerivAt (fun t : ℝ => (1 - t) ^ 3) (3 * (1 - y) ^ 2 * (-1)) y :=
    h1sub.pow 3
  have hden : HasDerivAt (fun t : ℝ => t * (1 - t) ^ 3)
      (1 * (1 - y) ^ 3 + y * (3 * (1 - y) ^ 2 * (-1))) y :=
    (hasDerivAt_id y).mul hcube
  have hq := hnum.div hden hden_ne
  convert hq using 1
  field_simp [hy0, h1y]
  ring

theorem gCS_deriv_pos_on_liquid {y : ℝ} (hy_lo : (1 / 4 : ℝ) ≤ y) (hy1 : y < 1) :
    0 < (-1 + 4 * y + 4 * y ^ 2 - y ^ 4) / (y ^ 2 * (1 - y) ^ 4) := by
  have hy0 : 0 < y := by linarith
  have h1y : 0 < 1 - y := by linarith
  have hnum : 0 < -1 + 4 * y + 4 * y ^ 2 - y ^ 4 := by
    have h4 : 0 ≤ 4 * y - 1 := by linarith
    have hsq : y ^ 2 < 1 := by nlinarith
    have hrem : 0 < y ^ 2 * (4 - y ^ 2) := by
      have : 0 < 4 - y ^ 2 := by linarith
      positivity
    linarith [show -1 + 4 * y + 4 * y ^ 2 - y ^ 4 = (4 * y - 1) + y ^ 2 * (4 - y ^ 2) by ring]
  positivity

theorem gCS_strictMonoOn_liquid : StrictMonoOn gCS (Set.Ico (1 / 4 : ℝ) 1) := by
  refine strictMonoOn_of_deriv_pos (convex_Ico (1 / 4 : ℝ) 1) ?_ ?_
  · intro x hx
    have hx0 : x ≠ 0 := by linarith [hx.1]
    have hx1 : x ≠ 1 := ne_of_lt hx.2
    exact (gCS_hasDerivAt hx0 hx1).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ico] at hx
    have hx0 : x ≠ 0 := by linarith [hx.1]
    have hx1 : x ≠ 1 := ne_of_lt hx.2
    rw [(gCS_hasDerivAt hx0 hx1).deriv]
    exact gCS_deriv_pos_on_liquid (le_of_lt hx.1) hx.2

theorem gCS_liquid_root_unique {y1 y2 : ℝ}
    (h1a : (1 / 4 : ℝ) ≤ y1) (h1b : y1 < 1)
    (h2a : (1 / 4 : ℝ) ≤ y2) (h2b : y2 < 1)
    (heq : gCS y1 = gCS y2) : y1 = y2 := by
  rcases lt_trichotomy y1 y2 with hlt | rfl | hgt
  · exact absurd heq (ne_of_lt (gCS_strictMonoOn_liquid ⟨h1a, h1b⟩ ⟨h2a, h2b⟩ hlt))
  · rfl
  · exact absurd heq (ne_of_gt (gCS_strictMonoOn_liquid ⟨h2a, h2b⟩ ⟨h1a, h1b⟩ hgt))

/-! ## 2. Exact Reiss–Frisch–Lebowitz / Pierotti SPT Oil Morphometric Coefficients -/

noncomputable def c0Oil (kbt y : ℝ) : ℝ := -(kbt * Real.log (1 - y))

noncomputable def c1Oil (kbt y rs : ℝ) : ℝ :=
  (3 * y * kbt) / (4 * Real.pi * (1 - y) * rs)

noncomputable def c2OilPY (kbt y rs : ℝ) : ℝ :=
  (kbt / (4 * Real.pi * rs ^ 2)) *
    (3 * y / (1 - y) + (9 / 2 : ℝ) * (y / (1 - y)) ^ 2)

noncomputable def sptOilWork (kbt y rs chi H A : ℝ) : ℝ :=
  c0Oil kbt y * chi + c1Oil kbt y rs * H + c2OilPY kbt y rs * A

theorem c0Oil_pos {kbt y : ℝ} (hk : 0 < kbt) (hy0 : 0 < y) (hy1 : y < 1) :
    0 < c0Oil kbt y := by
  unfold c0Oil
  have h1y_pos : 0 < 1 - y := by linarith
  have h1y_lt : 1 - y < 1 := by linarith
  have hlog : Real.log (1 - y) < 0 := Real.log_neg h1y_pos h1y_lt
  nlinarith

theorem c1Oil_pos {kbt y rs : ℝ} (hk : 0 < kbt) (hy0 : 0 < y) (hy1 : y < 1) (hr : 0 < rs) :
    0 < c1Oil kbt y rs := by
  unfold c1Oil
  have h1y : 0 < 1 - y := by linarith
  have hpi : 0 < Real.pi := Real.pi_pos
  positivity

theorem c2OilPY_pos {kbt y rs : ℝ} (hk : 0 < kbt) (hy0 : 0 < y) (hy1 : y < 1) (hr : 0 < rs) :
    0 < c2OilPY kbt y rs := by
  unfold c2OilPY
  have h1y : 0 < 1 - y := by linarith
  have hpi : 0 < Real.pi := Real.pi_pos
  positivity

theorem c2OilPY_hasDerivAt {kbt rs y : ℝ} (hy1 : y ≠ 1) :
    HasDerivAt (fun t => c2OilPY kbt t rs)
      ((kbt / (4 * Real.pi * rs ^ 2)) * (3 * (1 + 2 * y) / (1 - y) ^ 3)) y := by
  unfold c2OilPY
  have h1y : 1 - y ≠ 0 := sub_ne_zero.mpr hy1.symm
  have h1sub : HasDerivAt (fun t : ℝ => 1 - t) (-1) y := by
    convert (hasDerivAt_const y (1 : ℝ)).sub (hasDerivAt_id y) using 1
    ring
  have hfrac : HasDerivAt (fun t : ℝ => t / (1 - t)) (1 / (1 - y) ^ 2) y := by
    have hq := (hasDerivAt_id y).div h1sub h1y
    convert hq using 1
    simp only [id_eq]
    field_simp [h1y]
    ring
  have hterm1 : HasDerivAt (fun t : ℝ => 3 * t / (1 - t)) (3 / (1 - y) ^ 2) y := by
    convert hfrac.const_mul 3 using 1
    · funext t; ring
    · ring
  have hterm2 : HasDerivAt (fun t : ℝ => (9 / 2 : ℝ) * (t / (1 - t)) ^ 2)
      ((9 / 2 : ℝ) * (2 * (y / (1 - y)) ^ 1 * (1 / (1 - y) ^ 2))) y :=
    (hfrac.pow 2).const_mul (9 / 2 : ℝ)
  have hsum := (hterm1.add hterm2).const_mul (kbt / (4 * Real.pi * rs ^ 2))
  convert hsum using 1
  field_simp [h1y]
  ring

theorem c2OilPY_strictMonoOn {kbt rs : ℝ} (hk : 0 < kbt) (hr : 0 < rs) :
    StrictMonoOn (fun y => c2OilPY kbt y rs) (Set.Ioo (0 : ℝ) 1) := by
  refine strictMonoOn_of_deriv_pos (convex_Ioo 0 1) ?_ ?_
  · intro x hx
    exact (c2OilPY_hasDerivAt (ne_of_lt hx.2)).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioo] at hx
    rw [(c2OilPY_hasDerivAt (ne_of_lt hx.2)).deriv]
    have hx0 : 0 < x := hx.1
    have h1x : 0 < 1 - x := by linarith [hx.2]
    have hpi : 0 < Real.pi := Real.pi_pos
    positivity

theorem sptOilWork_pos {kbt y rs chi H A : ℝ}
    (hk : 0 < kbt) (hy0 : 0 < y) (hy1 : y < 1) (hr : 0 < rs)
    (hchi : 1 ≤ chi) (hH : 0 < H) (hA : 0 < A) :
    0 < sptOilWork kbt y rs chi H A := by
  unfold sptOilWork
  have hc0 : 0 < c0Oil kbt y := c0Oil_pos hk hy0 hy1
  have hc1 : 0 < c1Oil kbt y rs := c1Oil_pos hk hy0 hy1 hr
  have hc2 : 0 < c2OilPY kbt y rs := c2OilPY_pos hk hy0 hy1 hr
  have t0 : 0 < c0Oil kbt y * chi := by nlinarith
  have t1 : 0 < c1Oil kbt y rs * H := mul_pos hc1 hH
  have t2 : 0 < c2OilPY kbt y rs * A := mul_pos hc2 hA
  linarith

theorem sptOilWork_sphere_zero_C1 {kbt y rs : ℝ} (hy1 : y ≠ 1) (hr : rs ≠ 0) :
    sptOilWork kbt y rs 1 (4 * Real.pi * 0) (4 * Real.pi * 0 ^ 2) = -(kbt * Real.log (1 - y)) ∧
    HasDerivAt (fun R : ℝ => sptOilWork kbt y rs 1 (4 * Real.pi * R) (4 * Real.pi * R ^ 2))
      (3 * y * kbt / ((1 - y) * rs)) 0 := by
  have h1y : 1 - y ≠ 0 := sub_ne_zero.mpr hy1.symm
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  constructor
  · unfold sptOilWork c0Oil
    ring
  · unfold sptOilWork c1Oil
    have d0 : HasDerivAt (fun _ : ℝ => c0Oil kbt y * 1) 0 0 := hasDerivAt_const 0 _
    have d1 : HasDerivAt (fun R : ℝ => (3 * y * kbt) / (4 * Real.pi * (1 - y) * rs) * (4 * Real.pi * R))
        ((3 * y * kbt) / (4 * Real.pi * (1 - y) * rs) * (4 * Real.pi * 1)) 0 := by
      exact ((hasDerivAt_id (0 : ℝ)).const_mul (4 * Real.pi)).const_mul _
    have d2 : HasDerivAt (fun R : ℝ => c2OilPY kbt y rs * (4 * Real.pi * R ^ 2))
        (c2OilPY kbt y rs * (4 * Real.pi * (2 * (0 : ℝ) ^ 1))) 0 := by
      exact ((hasDerivAt_pow 2 (0 : ℝ)).const_mul (4 * Real.pi)).const_mul _
    convert (d0.add d1).add d2 using 1
    field_simp [hpi, h1y, hr]
    ring

/-! ## 3. Zero-Dipole Clausius–Mossotti Oil Dielectric & Born Factor -/

noncomputable def epsOil (phi : ℝ) : ℝ := (1 + 2 * phi) / (1 - phi)

theorem epsOil_gt_one {phi : ℝ} (h0 : 0 < phi) (h1 : phi < 1) : 1 < epsOil phi := by
  unfold epsOil
  have hden : 0 < 1 - phi := by linarith
  rw [one_lt_div hden]
  linarith

theorem epsOil_bornFactor_eq {phi : ℝ} (h0 : 0 < phi) (h1 : phi < 1) :
    1 - 1 / epsOil phi = 3 * phi / (1 + 2 * phi) := by
  unfold epsOil
  have hden1 : 1 - phi ≠ 0 := by linarith
  have hden2 : 1 + 2 * phi ≠ 0 := by linarith
  field_simp [hden1, hden2]
  ring

theorem bornFactor_strictMono {e1 e2 : ℝ} (h1 : 1 < e1) (h12 : e1 < e2) :
    1 - 1 / e1 < 1 - 1 / e2 := by
  have he1 : 0 < e1 := by linarith
  have hinv : 1 / e2 < 1 / e1 := one_div_lt_one_div_of_lt he1 h12
  linarith

/-! ## 4. Dielectric Boundary Inflation Monotonicity & Single-Ion Oil→Water Transfer -/

/-- When an inflated dielectric cavity `K_SAS,oil ⊃ K_vdW` yields a smaller exterior `r^{-6}`
ray integral `0 < a6_oil ≤ a6_wat`, the oil Born radius is strictly at least the water Born radius. -/
theorem bornR6_monotone_of_integral_le {a6_oil a6_wat : ℝ}
    (hoil : 0 < a6_oil) (hle : a6_oil ≤ a6_wat) :
    a6_wat ^ (-(1 / 3 : ℝ)) ≤ a6_oil ^ (-(1 / 3 : ℝ)) := by
  have hwat : 0 < a6_wat := lt_of_lt_of_le hoil hle
  rw [Real.rpow_neg (le_of_lt hwat), Real.rpow_neg (le_of_lt hoil)]
  have hp : a6_oil ^ (1 / 3 : ℝ) ≤ a6_wat ^ (1 / 3 : ℝ) :=
    Real.rpow_le_rpow (le_of_lt hoil) hle (by norm_num)
  have hp_pos : 0 < a6_oil ^ (1 / 3 : ℝ) := Real.rpow_pos_of_pos hoil _
  exact inv_anti₀ hp_pos hp

/-- Single-ion Born self-energy transfer from oil (`ε_oil`, `B_oil`) to water (`ε_w`, `B_w`)
is strictly negative whenever `1 < ε_oil < ε_w`, `0 < B_w ≤ B_oil`, and `q ≠ 0`. -/
theorem singleIon_oilToWater_neg {C q eps_oil eps_w B_w B_oil : ℝ}
    (hC : 0 < C) (hq : q ≠ 0)
    (heo : 1 < eps_oil) (heow : eps_oil < eps_w)
    (hBw : 0 < B_w) (hB : B_w ≤ B_oil) :
    -(C * q ^ 2 / 2) * ((1 - 1 / eps_w) / B_w - (1 - 1 / eps_oil) / B_oil) < 0 := by
  have hq2 : 0 < q ^ 2 := sq_pos_of_ne_zero hq
  have hpref : 0 < C * q ^ 2 / 2 := by positivity
  have hbf : 1 - 1 / eps_oil < 1 - 1 / eps_w := bornFactor_strictMono heo heow
  have hbf_pos : 0 < 1 - 1 / eps_oil := by
    have hinv : 1 / eps_oil < 1 := (div_lt_one (by linarith)).mpr heo
    linarith
  have hBoil : 0 < B_oil := lt_of_lt_of_le hBw hB
  have hstep1 : (1 - 1 / eps_oil) / B_oil ≤ (1 - 1 / eps_oil) / B_w :=
    div_le_div_of_nonneg_left (le_of_lt hbf_pos) hBw hB
  have hstep2 : (1 - 1 / eps_oil) / B_w < (1 - 1 / eps_w) / B_w :=
    div_lt_div_of_pos_right hbf hBw
  have hdiff : 0 < (1 - 1 / eps_w) / B_w - (1 - 1 / eps_oil) / B_oil := by linarith
  nlinarith

/-! ## 5. Exact Stokes Sphere-Normal Antiderivatives for Analytical Minkowski Volume -/

noncomputable def stokesX (alpha phi : ℝ) : ℝ := -(1 / 2 : ℝ) * Real.sin alpha * Real.cos alpha * Real.sin phi
noncomputable def stokesY (alpha phi : ℝ) : ℝ := (1 / 2 : ℝ) * Real.sin alpha * Real.cos alpha * Real.cos phi
noncomputable def stokesZ (alpha phi : ℝ) : ℝ := (1 / 2 : ℝ) * (Real.sin alpha) ^ 2 * phi

theorem stokesX_hasDerivAt (alpha phi : ℝ) :
    HasDerivAt (stokesX alpha) (-(1 / 2 : ℝ) * Real.sin alpha * Real.cos alpha * Real.cos phi) phi := by
  unfold stokesX
  convert (Real.hasDerivAt_sin phi).const_mul (-(1 / 2 : ℝ) * Real.sin alpha * Real.cos alpha) using 1

theorem stokesY_hasDerivAt (alpha phi : ℝ) :
    HasDerivAt (stokesY alpha) (-(1 / 2 : ℝ) * Real.sin alpha * Real.cos alpha * Real.sin phi) phi := by
  unfold stokesY
  convert (Real.hasDerivAt_cos phi).const_mul ((1 / 2 : ℝ) * Real.sin alpha * Real.cos alpha) using 1
  ring

theorem stokesZ_hasDerivAt (alpha phi : ℝ) :
    HasDerivAt (stokesZ alpha) ((1 / 2 : ℝ) * (Real.sin alpha) ^ 2) phi := by
  unfold stokesZ
  convert (hasDerivAt_id phi).const_mul ((1 / 2 : ℝ) * (Real.sin alpha) ^ 2) using 1
  ring

/-- Full-circle Stokes integral on a spherical cap of half-angle `α` equals `π sin^2 α`,
matching the direct surface-normal integral `∫_{cos α}^1 2π z dz = π (1 - cos^2 α)`. -/
theorem stokes_fullCircle_z (alpha : ℝ) :
    stokesZ alpha (2 * Real.pi) - stokesZ alpha 0 = Real.pi * (Real.sin alpha) ^ 2 := by
  unfold stokesZ
  ring

/-! ## 6. Thermodynamic Cycle Laws & Upstream `LP095` Conjunction -/

theorem transfer_cycle_add (G_A G_B G_C : ℝ) :
    (G_C - G_B) + (G_B - G_A) = G_C - G_A := by
  ring

theorem transfer_cycle_antisymm (G_A G_B : ℝ) :
    (G_A - G_B) = -(G_B - G_A) := by
  ring

/-- Upstream conjunction coupling Stage A.4's unique Carnahan–Starling liquid oil root and
strict single-ion oil→water transfer negativity directly to locked `LP095` living softening. -/
theorem oilWaterTransfer_lp095_conjunction
    {ι : Type*} [Fintype ι] {y1 y2 C q eps_oil eps_w B_w B_oil r uStar : ℝ}
    (h1a : (1 / 4 : ℝ) ≤ y1) (h1b : y1 < 1)
    (h2a : (1 / 4 : ℝ) ≤ y2) (h2b : y2 < 1)
    (hcs : gCS y1 = gCS y2)
    (hC : 0 < C) (hq : q ≠ 0)
    (heo : 1 < eps_oil) (heow : eps_oil < eps_w)
    (hBw : 0 < B_w) (hB : B_w ≤ B_oil)
    (hr : 4 < r) (hu : 0 < uStar)
    (w s : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hs : ∀ i, 0 ≤ s i) :
    y1 = y2 ∧
    -(C * q ^ 2 / 2) * ((1 - 1 / eps_w) / B_w - (1 - 1 / eps_oil) / B_oil) < 0 ∧
    0 ≤ frozenDielectricEnergy r uStar w s - livingEquilDielectricEnergy r uStar w s :=
  ⟨gCS_liquid_root_unique h1a h1b h2a h2b hcs,
   singleIon_oilToWater_neg hC hq heo heow hBw hB,
   (livingDielectricEnergy_softening_excess hr hu w s hw hs).2⟩

#print axioms gCS_pos
#print axioms gCS_hasDerivAt
#print axioms gCS_deriv_pos_on_liquid
#print axioms gCS_strictMonoOn_liquid
#print axioms gCS_liquid_root_unique
#print axioms c0Oil_pos
#print axioms c1Oil_pos
#print axioms c2OilPY_pos
#print axioms c2OilPY_hasDerivAt
#print axioms c2OilPY_strictMonoOn
#print axioms sptOilWork_pos
#print axioms sptOilWork_sphere_zero_C1
#print axioms epsOil_gt_one
#print axioms epsOil_bornFactor_eq
#print axioms bornFactor_strictMono
#print axioms bornR6_monotone_of_integral_le
#print axioms singleIon_oilToWater_neg
#print axioms stokesX_hasDerivAt
#print axioms stokesY_hasDerivAt
#print axioms stokesZ_hasDerivAt
#print axioms stokes_fullCircle_z
#print axioms transfer_cycle_add
#print axioms transfer_cycle_antisymm
#print axioms oilWaterTransfer_lp095_conjunction

end OilWaterTransfer

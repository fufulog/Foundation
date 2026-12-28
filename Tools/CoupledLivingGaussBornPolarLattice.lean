import Mathlib
import Foundation.Rung2_Matter_3D.LivingStiefelManifoldPeriodicTableAndCouplingAtlas

/-!
# Rung 31 Stage B.1 — Coupled Living Gauss-Flux Born Screening, Directional Pauli-Safe Orbital Cones & Finite-Valence `CliffordCLR` Proofs

Chains directly onto locked Foundation `LP095` (`LivingStiefelManifoldPeriodicTableAndCouplingAtlas`).
Certifies the exact zero-parameter mathematical laws of Stage B.1:
  1. **Gauss-Flux Born Dielectric Screening (`f_Born(b; κ) = b / (κ(1 - b) + b)`):**
     - `gaussBorn_denom_pos`, `gaussBorn_nonneg`, `gaussBorn_le_one`, `gaussBorn_zero`,
       `gaussBorn_one`, `gaussBorn_linear_limit` (`κ = 1 → b`).
     - `gaussBorn_strictMono` (strictly increasing in burial `b ∈ [0, 1]`).
     - `gaussBorn_strictly_sublinear` (`f_Born(b; κ) < b` for `κ > 1, b ∈ (0, 1)`).
     - `gaussBorn_antitone_kappa` (stronger water/oil dielectric contrast strengthens surface screening).
     - `gaussBorn_convex` (exact convexity on `[0, 1]` for `κ ≥ 1`, formalizing the physical
       steepening of desolvation only near complete burial `b → 1`).
     - `gaussBorn_antitone_comp` (monotonicity under effective-burial internal compensation `b(1 - I)`).
  2. **Short-Range Pauli-Safe Radial Window, `C^1` Covalent Orbital-Cone Directional Kernel & Aligned Pauli Cutoff:**
     - `pauliSafeRadialSwitch_zero_of_clash` (`d ≤ d_min → 0`, formally excluding sub-Pauli collisions),
       `pauliSafeRadialSwitch_one_on_plateau`, `pauliSafeRadialSwitch_zero_of_far`,
       `pauliSafeRadialSwitch_mem_Icc`, `pauliSafeRadialSwitch_mono_rise`,
       `pauliSafeRadialSwitch_antitone_fall`.
     - `orbitalConeAlign_zero_of_nonpos`, `orbitalConeAlign_one_of_ge`,
       `orbitalConeAlign_mem_Icc`, `orbitalConeAlign_mono`.
     - `directionalPairGate_mem_Icc`, `directionalPairGate_symm`.
     - `alignedPauliCutoff_bounds`, `alignedPauliCutoff_at_zero`, `alignedPauliCutoff_at_one`,
       `alignedPauliCutoff_antitone`.
  3. **Finite-Valence Coupled Living `CliffordCLR` Stoichiometry, Non-Over-Forgiveness & `LP095` Conjunction:**
     - `valenceFactor_pos`, `valenceFactor_le_one`, `valenceFactor_eq_one_of_le`,
       `valenceFactor_lt_one_of_gt`, `valenceFactor_antitone_load`.
     - `stoichDonorCap_sum_le` & `stoichAcceptorCap_sum_le`: exact proton and lone-pair stoichiometric
       conservation (`∑_{out of d} h_e^cap ≤ v_D(d)` and `∑_{into a} h_e^cap ≤ v_A(a)`).
     - `valenceSat_mem_Icc`, `valenceSat_zero_of_zero`, `valenceSat_mono`.
     - `cappedExchangeEnergy_nonneg`, `cappedExchangeEnergy_le_desolv`, `cappedExchangeEnergy_antitone_exch`.
     - `clrBondSat_nonneg`, `clrBondSat_le_one`, `clrBondSat_living_ge_frozen`,
       `coupledEdgeStrength_living_ge_frozen`, and `stageB1_foundation_conjunction`.
-/

namespace CoupledLivingGaussBornPolarLattice

open Real Finset

open Foundation.Rung2.LivingStiefelManifoldPeriodicTableAndCouplingAtlas
  (frozenDielectricEnergy livingEquilDielectricEnergy livingDielectricEnergy_softening_excess)

/-! ## 1. Gauss-Flux Born Dielectric Screening Law -/

/-- Zero-parameter Gauss-flux Born dielectric screening fraction
    `f_Born(b; κ) = b / (κ * (1 - b) + b)` where `κ = ε_w / ε_o > 1`. -/
noncomputable def gaussBorn (κ b : ℝ) : ℝ :=
  b / (κ * (1 - b) + b)

theorem gaussBorn_denom_pos {κ b : ℝ} (hκ : 0 < κ) (hb0 : 0 ≤ b) (hb1 : b ≤ 1) :
    0 < κ * (1 - b) + b := by
  by_cases h1 : b = 1
  · subst h1; norm_num
  · have hlt : 0 < 1 - b := by
      have : b < 1 := lt_of_le_of_ne hb1 h1
      linarith
    have hprod : 0 < κ * (1 - b) := mul_pos hκ hlt
    linarith

theorem gaussBorn_zero {κ : ℝ} : gaussBorn κ 0 = 0 := by
  unfold gaussBorn
  simp

theorem gaussBorn_one {κ : ℝ} : gaussBorn κ 1 = 1 := by
  unfold gaussBorn
  norm_num

theorem gaussBorn_linear_limit (b : ℝ) : gaussBorn 1 b = b := by
  unfold gaussBorn
  ring_nf

theorem gaussBorn_nonneg {κ b : ℝ} (hκ : 0 < κ) (hb0 : 0 ≤ b) (hb1 : b ≤ 1) :
    0 ≤ gaussBorn κ b := by
  unfold gaussBorn
  exact div_nonneg hb0 (le_of_lt (gaussBorn_denom_pos hκ hb0 hb1))

theorem gaussBorn_le_one {κ b : ℝ} (hκ : 0 < κ) (hb0 : 0 ≤ b) (hb1 : b ≤ 1) :
    gaussBorn κ b ≤ 1 := by
  unfold gaussBorn
  have hd : 0 < κ * (1 - b) + b := gaussBorn_denom_pos hκ hb0 hb1
  rw [div_le_one hd]
  have hnn : 0 ≤ κ * (1 - b) := mul_nonneg (le_of_lt hκ) (by linarith)
  linarith

/-- Strict monotonicity of Gauss-flux Born screening in fractional burial `b ∈ [0, 1]`. -/
theorem gaussBorn_strictMono {κ b1 b2 : ℝ} (hκ : 0 < κ)
    (hb10 : 0 ≤ b1) (hb21 : b2 ≤ 1) (h12 : b1 < b2) :
    gaussBorn κ b1 < gaussBorn κ b2 := by
  unfold gaussBorn
  have hb11 : b1 ≤ 1 := le_trans (le_of_lt h12) hb21
  have hb20 : 0 ≤ b2 := le_trans hb10 (le_of_lt h12)
  have hd1 : 0 < κ * (1 - b1) + b1 := gaussBorn_denom_pos hκ hb10 hb11
  have hd2 : 0 < κ * (1 - b2) + b2 := gaussBorn_denom_pos hκ hb20 hb21
  rw [div_lt_div_iff₀ hd1 hd2]
  have hdiff : b2 * (κ * (1 - b1) + b1) - b1 * (κ * (1 - b2) + b2) = κ * (b2 - b1) := by ring
  have hpos : 0 < κ * (b2 - b1) := mul_pos hκ (by linarith)
  linarith

theorem gaussBorn_mono {κ b1 b2 : ℝ} (hκ : 0 < κ)
    (hb10 : 0 ≤ b1) (hb21 : b2 ≤ 1) (h12 : b1 ≤ b2) :
    gaussBorn κ b1 ≤ gaussBorn κ b2 := by
  rcases eq_or_lt_of_le h12 with rfl | hlt
  · exact le_rfl
  · exact le_of_lt (gaussBorn_strictMono hκ hb10 hb21 hlt)

/-- Strict sub-linearity for `κ > 1` on `(0, 1)`: Gauss-flux Born screening strictly reduces
    desolvation below the linear-SASA approximation for every partially buried polar atom. -/
theorem gaussBorn_strictly_sublinear {κ b : ℝ} (hκ : 1 < κ) (hb0 : 0 < b) (hb1 : b < 1) :
    gaussBorn κ b < b := by
  unfold gaussBorn
  have hd : 0 < κ * (1 - b) + b := gaussBorn_denom_pos (by linarith) (le_of_lt hb0) (le_of_lt hb1)
  rw [div_lt_iff₀ hd]
  have h1 : 1 < κ * (1 - b) + b := by nlinarith
  nlinarith

/-- Stronger water-to-oil dielectric contrast (`κ1 ≤ κ2`) lowers the screening penalty at any
    partial burial `b ∈ [0, 1]`. -/
theorem gaussBorn_antitone_kappa {κ1 κ2 b : ℝ} (hκ1 : 0 < κ1) (h12 : κ1 ≤ κ2)
    (hb0 : 0 ≤ b) (hb1 : b ≤ 1) :
    gaussBorn κ2 b ≤ gaussBorn κ1 b := by
  unfold gaussBorn
  have hd1 : 0 < κ1 * (1 - b) + b := gaussBorn_denom_pos hκ1 hb0 hb1
  have hd2 : 0 < κ2 * (1 - b) + b := gaussBorn_denom_pos (lt_of_lt_of_le hκ1 h12) hb0 hb1
  rw [div_le_div_iff₀ hd2 hd1]
  have hdiff : b * (κ2 * (1 - b) + b) - b * (κ1 * (1 - b) + b) = b * (1 - b) * (κ2 - κ1) := by ring
  have hnn : 0 ≤ b * (1 - b) * (κ2 - κ1) :=
    mul_nonneg (mul_nonneg hb0 (by linarith)) (by linarith)
  linarith

/-- Exact convexity of `f_Born(b; κ)` on `[0, 1]` for `κ ≥ 1`:
    `f_Born(λ b1 + (1 - λ) b2; κ) ≤ λ f_Born(b1; κ) + (1 - λ) f_Born(b2; κ)`. -/
theorem gaussBorn_convex {κ b1 b2 lam : ℝ} (hκ : 1 ≤ κ)
    (hb10 : 0 ≤ b1) (hb11 : b1 ≤ 1) (hb20 : 0 ≤ b2) (hb21 : b2 ≤ 1)
    (hlam0 : 0 ≤ lam) (hlam1 : lam ≤ 1) :
    gaussBorn κ (lam * b1 + (1 - lam) * b2) ≤
      lam * gaussBorn κ b1 + (1 - lam) * gaussBorn κ b2 := by
  have hκpos : 0 < κ := by linarith
  set bm := lam * b1 + (1 - lam) * b2 with hbm_def
  have hbm0 : 0 ≤ bm := by nlinarith
  have hbm1 : bm ≤ 1 := by nlinarith
  have hd1 : 0 < κ * (1 - b1) + b1 := gaussBorn_denom_pos hκpos hb10 hb11
  have hd2 : 0 < κ * (1 - b2) + b2 := gaussBorn_denom_pos hκpos hb20 hb21
  have hdm : 0 < κ * (1 - bm) + bm := gaussBorn_denom_pos hκpos hbm0 hbm1
  unfold gaussBorn
  have hprod_pos : 0 < (κ * (1 - bm) + bm) * ((κ * (1 - b1) + b1) * (κ * (1 - b2) + b2)) :=
    mul_pos hdm (mul_pos hd1 hd2)
  have hkey :
      (lam * (b1 / (κ * (1 - b1) + b1)) + (1 - lam) * (b2 / (κ * (1 - b2) + b2))) -
      bm / (κ * (1 - bm) + bm) =
      (κ * (κ - 1) * lam * (1 - lam) * (b1 - b2) ^ 2) /
      ((κ * (1 - bm) + bm) * ((κ * (1 - b1) + b1) * (κ * (1 - b2) + b2))) := by
    have hd1_ne : κ * (1 - b1) + b1 ≠ 0 := ne_of_gt hd1
    have hd2_ne : κ * (1 - b2) + b2 ≠ 0 := ne_of_gt hd2
    have hdm_ne : κ * (1 - bm) + bm ≠ 0 := ne_of_gt hdm
    field_simp [hd1_ne, hd2_ne, hdm_ne]
    rw [hbm_def]
    ring
  have hnum_nn : 0 ≤ κ * (κ - 1) * lam * (1 - lam) * (b1 - b2) ^ 2 := by
    have h1 : 0 ≤ κ * (κ - 1) := mul_nonneg (le_of_lt hκpos) (by linarith)
    have h2 : 0 ≤ 1 - lam := by linarith
    have h3 : 0 ≤ (b1 - b2) ^ 2 := sq_nonneg _
    exact mul_nonneg (mul_nonneg (mul_nonneg h1 hlam0) h2) h3
  have hdiff_nn : 0 ≤ (lam * (b1 / (κ * (1 - b1) + b1)) + (1 - lam) * (b2 / (κ * (1 - b2) + b2))) -
      bm / (κ * (1 - bm) + bm) := by
    rw [hkey]
    exact div_nonneg hnum_nn (le_of_lt hprod_pos)
  linarith

/-- Monotonicity of occlusion-compensated Gauss-Born screening in internal satisfaction `I ∈ [0, 1]`. -/
theorem gaussBorn_antitone_comp {κ b I1 I2 : ℝ} (hκ : 0 < κ)
    (hb0 : 0 ≤ b) (hb1 : b ≤ 1) (hI10 : 0 ≤ I1) (hI21 : I2 ≤ 1) (h12 : I1 ≤ I2) :
    gaussBorn κ (b * (1 - I2)) ≤ gaussBorn κ (b * (1 - I1)) := by
  have hb_eff2_nn : 0 ≤ b * (1 - I2) := mul_nonneg hb0 (by linarith)
  have hb_eff1_le : b * (1 - I1) ≤ 1 := by nlinarith
  have hle : b * (1 - I2) ≤ b * (1 - I1) := by nlinarith
  exact gaussBorn_mono hκ hb_eff2_nn hb_eff1_le hle

/-! ## 2. Short-Range Pauli-Safe Radial Window & `C^1` Covalent Orbital-Cone Directional Kernel -/

/-- Zero-parameter short-range Pauli-safe radial H-bond switch on `[dMin, dEq, dLo, dHi]`:
    - `0` for sub-Pauli collisions `d ≤ dMin` and beyond the hydration shell `d ≥ dHi`
    - `1` on the equilibrium plateau `[dEq, dLo]`
    - smooth `C^1` raised cosine on `(dMin, dEq)` and `(dLo, dHi)`. -/
noncomputable def pauliSafeRadialSwitch (d dMin dEq dLo dHi : ℝ) : ℝ :=
  if d ≤ dMin then 0
  else if d < dEq then (1 - Real.cos (Real.pi * (d - dMin) / (dEq - dMin))) / 2
  else if d ≤ dLo then 1
  else if d < dHi then (1 + Real.cos (Real.pi * (d - dLo) / (dHi - dLo))) / 2
  else 0

theorem pauliSafeRadialSwitch_zero_of_clash {d dMin dEq dLo dHi : ℝ} (h : d ≤ dMin) :
    pauliSafeRadialSwitch d dMin dEq dLo dHi = 0 := by
  unfold pauliSafeRadialSwitch
  rw [if_pos h]

theorem pauliSafeRadialSwitch_one_on_plateau {d dMin dEq dLo dHi : ℝ}
    (h1 : dMin < dEq) (hge : dEq ≤ d) (hle : d ≤ dLo) :
    pauliSafeRadialSwitch d dMin dEq dLo dHi = 1 := by
  unfold pauliSafeRadialSwitch
  have hn1 : ¬ d ≤ dMin := by linarith
  have hn2 : ¬ d < dEq := by linarith
  rw [if_neg hn1, if_neg hn2, if_pos hle]

theorem pauliSafeRadialSwitch_zero_of_far {d dMin dEq dLo dHi : ℝ}
    (h1 : dMin < dEq) (h2 : dEq ≤ dLo) (h3 : dLo < dHi) (hge : dHi ≤ d) :
    pauliSafeRadialSwitch d dMin dEq dLo dHi = 0 := by
  unfold pauliSafeRadialSwitch
  have hn1 : ¬ d ≤ dMin := by linarith
  have hn2 : ¬ d < dEq := by linarith
  have hn3 : ¬ d ≤ dLo := by linarith
  have hn4 : ¬ d < dHi := by linarith
  rw [if_neg hn1, if_neg hn2, if_neg hn3, if_neg hn4]

theorem pauliSafeRadialSwitch_mem_Icc (d dMin dEq dLo dHi : ℝ) :
    0 ≤ pauliSafeRadialSwitch d dMin dEq dLo dHi ∧
    pauliSafeRadialSwitch d dMin dEq dLo dHi ≤ 1 := by
  unfold pauliSafeRadialSwitch
  split_ifs
  · exact ⟨by norm_num, by norm_num⟩
  · have hc1 := Real.neg_one_le_cos (Real.pi * (d - dMin) / (dEq - dMin))
    have hc2 := Real.cos_le_one (Real.pi * (d - dMin) / (dEq - dMin))
    exact ⟨by linarith, by linarith⟩
  · exact ⟨by norm_num, by norm_num⟩
  · have hc1 := Real.neg_one_le_cos (Real.pi * (d - dLo) / (dHi - dLo))
    have hc2 := Real.cos_le_one (Real.pi * (d - dLo) / (dHi - dLo))
    exact ⟨by linarith, by linarith⟩
  · exact ⟨by norm_num, by norm_num⟩

theorem pauliSafeRadialSwitch_mono_rise {d1 d2 dMin dEq dLo dHi : ℝ}
    (hMinEq : dMin < dEq) (hEqLo : dEq ≤ dLo)
    (h12 : d1 ≤ d2) (h2 : d2 ≤ dEq) :
    pauliSafeRadialSwitch d1 dMin dEq dLo dHi ≤
    pauliSafeRadialSwitch d2 dMin dEq dLo dHi := by
  by_cases h1m : d1 ≤ dMin
  · rw [pauliSafeRadialSwitch_zero_of_clash h1m]
    exact (pauliSafeRadialSwitch_mem_Icc d2 dMin dEq dLo dHi).1
  · by_cases h2e : dEq ≤ d2
    · have h2eq : d2 = dEq := le_antisymm h2 h2e
      rw [h2eq, pauliSafeRadialSwitch_one_on_plateau hMinEq le_rfl hEqLo]
      exact (pauliSafeRadialSwitch_mem_Icc d1 dMin dEq dLo dHi).2
    · push Not at h1m h2e
      have h2m : ¬ d2 ≤ dMin := by linarith
      have h1e : d1 < dEq := by linarith
      unfold pauliSafeRadialSwitch
      rw [if_neg (by linarith : ¬ d1 ≤ dMin), if_pos h1e, if_neg h2m, if_pos h2e]
      have hspan : 0 < dEq - dMin := by linarith
      have ha1 : 0 ≤ Real.pi * (d1 - dMin) / (dEq - dMin) :=
        div_nonneg (mul_nonneg (le_of_lt Real.pi_pos) (by linarith)) (le_of_lt hspan)
      have ha2 : Real.pi * (d2 - dMin) / (dEq - dMin) ≤ Real.pi := by
        rw [div_le_iff₀ hspan]; nlinarith [Real.pi_pos]
      have ha12 : Real.pi * (d1 - dMin) / (dEq - dMin) ≤ Real.pi * (d2 - dMin) / (dEq - dMin) :=
        div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left (by linarith) (le_of_lt Real.pi_pos)) (le_of_lt hspan)
      have hcos := Real.cos_le_cos_of_nonneg_of_le_pi ha1 ha2 ha12
      linarith

theorem pauliSafeRadialSwitch_antitone_fall {d1 d2 dMin dEq dLo dHi : ℝ}
    (hMinEq : dMin < dEq) (hEqLo : dEq ≤ dLo) (hLoHi : dLo < dHi)
    (h1 : dLo ≤ d1) (h12 : d1 ≤ d2) :
    pauliSafeRadialSwitch d2 dMin dEq dLo dHi ≤
    pauliSafeRadialSwitch d1 dMin dEq dLo dHi := by
  by_cases h1l : d1 ≤ dLo
  · have h1eq : d1 = dLo := le_antisymm h1l h1
    rw [h1eq, pauliSafeRadialSwitch_one_on_plateau hMinEq hEqLo le_rfl]
    exact (pauliSafeRadialSwitch_mem_Icc d2 dMin dEq dLo dHi).2
  · by_cases h2h : dHi ≤ d2
    · rw [pauliSafeRadialSwitch_zero_of_far hMinEq hEqLo hLoHi h2h]
      exact (pauliSafeRadialSwitch_mem_Icc d1 dMin dEq dLo dHi).1
    · push Not at h1l h2h
      have h2l : ¬ d2 ≤ dLo := by linarith
      have h1h : d1 < dHi := by linarith
      unfold pauliSafeRadialSwitch
      rw [if_neg (by linarith : ¬ d2 ≤ dMin), if_neg (by linarith : ¬ d2 < dEq),
          if_neg h2l, if_pos h2h,
          if_neg (by linarith : ¬ d1 ≤ dMin), if_neg (by linarith : ¬ d1 < dEq),
          if_neg (by linarith : ¬ d1 ≤ dLo), if_pos h1h]
      have hspan : 0 < dHi - dLo := by linarith
      have ha1 : 0 ≤ Real.pi * (d1 - dLo) / (dHi - dLo) :=
        div_nonneg (mul_nonneg (le_of_lt Real.pi_pos) (by linarith)) (le_of_lt hspan)
      have ha2 : Real.pi * (d2 - dLo) / (dHi - dLo) ≤ Real.pi := by
        rw [div_le_iff₀ hspan]; nlinarith [Real.pi_pos]
      have ha12 : Real.pi * (d1 - dLo) / (dHi - dLo) ≤ Real.pi * (d2 - dLo) / (dHi - dLo) :=
        div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left (by linarith) (le_of_lt Real.pi_pos)) (le_of_lt hspan)
      have hcos := Real.cos_le_cos_of_nonneg_of_le_pi ha1 ha2 ha12
      linarith

/-- Zero-parameter `C^1` covalent hybridization orbital-cone alignment kernel
    (`μ0 ∈ {1, 1/2, 1/3}` for linear `sp2` bisector, `sp2` trigonal cone, `sp3` tetrahedral cone). -/
noncomputable def orbitalConeAlign (μ μ0 : ℝ) : ℝ :=
  if μ ≤ 0 then 0
  else if μ0 ≤ μ then 1
  else (1 - Real.cos (Real.pi * μ / μ0)) / 2

theorem orbitalConeAlign_zero_of_nonpos {μ μ0 : ℝ} (h : μ ≤ 0) :
    orbitalConeAlign μ μ0 = 0 := by
  unfold orbitalConeAlign
  rw [if_pos h]

theorem orbitalConeAlign_one_of_ge {μ μ0 : ℝ} (h0 : 0 < μ0) (h : μ0 ≤ μ) :
    orbitalConeAlign μ μ0 = 1 := by
  unfold orbitalConeAlign
  rw [if_neg (by linarith), if_pos h]

theorem orbitalConeAlign_mem_Icc (μ μ0 : ℝ) :
    0 ≤ orbitalConeAlign μ μ0 ∧ orbitalConeAlign μ μ0 ≤ 1 := by
  unfold orbitalConeAlign
  split_ifs
  · exact ⟨by norm_num, by norm_num⟩
  · exact ⟨by norm_num, by norm_num⟩
  · have hc1 := Real.neg_one_le_cos (Real.pi * μ / μ0)
    have hc2 := Real.cos_le_one (Real.pi * μ / μ0)
    exact ⟨by linarith, by linarith⟩

theorem orbitalConeAlign_mono {μ1 μ2 μ0 : ℝ} (h0 : 0 < μ0) (h12 : μ1 ≤ μ2) :
    orbitalConeAlign μ1 μ0 ≤ orbitalConeAlign μ2 μ0 := by
  by_cases h1 : μ1 ≤ 0
  · rw [orbitalConeAlign_zero_of_nonpos h1]
    exact (orbitalConeAlign_mem_Icc μ2 μ0).1
  · by_cases h2 : μ0 ≤ μ2
    · rw [orbitalConeAlign_one_of_ge h0 h2]
      exact (orbitalConeAlign_mem_Icc μ1 μ0).2
    · push Not at h1 h2
      have h2pos : ¬ μ2 ≤ 0 := by linarith
      have h1lt : ¬ μ0 ≤ μ1 := by linarith
      unfold orbitalConeAlign
      rw [if_neg (by linarith : ¬ μ1 ≤ 0), if_neg h1lt, if_neg h2pos, if_neg (by linarith : ¬ μ0 ≤ μ2)]
      have ha1 : 0 ≤ Real.pi * μ1 / μ0 := div_nonneg (mul_nonneg (le_of_lt Real.pi_pos) (le_of_lt h1)) (le_of_lt h0)
      have ha2 : Real.pi * μ2 / μ0 ≤ Real.pi := by
        rw [div_le_iff₀ h0]; nlinarith [Real.pi_pos]
      have ha12 : Real.pi * μ1 / μ0 ≤ Real.pi * μ2 / μ0 :=
        div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left h12 (le_of_lt Real.pi_pos)) (le_of_lt h0)
      have hcos := Real.cos_le_cos_of_nonneg_of_le_pi ha1 ha2 ha12
      linarith

/-- Mutual donor-acceptor orbital alignment product `g_ab = g(μ_a; μ0_a) * g(μ_b; μ0_b)`. -/
noncomputable def directionalPairGate (μa μ0a μb μ0b : ℝ) : ℝ :=
  orbitalConeAlign μa μ0a * orbitalConeAlign μb μ0b

theorem directionalPairGate_mem_Icc (μa μ0a μb μ0b : ℝ) :
    0 ≤ directionalPairGate μa μ0a μb μ0b ∧ directionalPairGate μa μ0a μb μ0b ≤ 1 := by
  unfold directionalPairGate
  have ha := orbitalConeAlign_mem_Icc μa μ0a
  have hb := orbitalConeAlign_mem_Icc μb μ0b
  exact ⟨mul_nonneg ha.1 hb.1, mul_le_one₀ ha.2 hb.1 hb.2⟩

theorem directionalPairGate_symm (μa μ0a μb μ0b : ℝ) :
    directionalPairGate μa μ0a μb μ0b = directionalPairGate μb μ0b μa μ0a := by
  unfold directionalPairGate
  ring

/-- Continuous aligned complementary Pauli cutoff `d_cut(g) = d_lo - g * (d_lo - d_min)`. -/
noncomputable def alignedPauliCutoff (dMin dLo g : ℝ) : ℝ :=
  dLo - g * (dLo - dMin)

theorem alignedPauliCutoff_at_zero (dMin dLo : ℝ) :
    alignedPauliCutoff dMin dLo 0 = dLo := by
  unfold alignedPauliCutoff; ring

theorem alignedPauliCutoff_at_one (dMin dLo : ℝ) :
    alignedPauliCutoff dMin dLo 1 = dMin := by
  unfold alignedPauliCutoff; ring

theorem alignedPauliCutoff_bounds {dMin dLo g : ℝ} (hml : dMin ≤ dLo) (hg0 : 0 ≤ g) (hg1 : g ≤ 1) :
    dMin ≤ alignedPauliCutoff dMin dLo g ∧ alignedPauliCutoff dMin dLo g ≤ dLo := by
  unfold alignedPauliCutoff
  constructor <;> nlinarith

theorem alignedPauliCutoff_antitone {dMin dLo g1 g2 : ℝ} (hml : dMin ≤ dLo) (h12 : g1 ≤ g2) :
    alignedPauliCutoff dMin dLo g2 ≤ alignedPauliCutoff dMin dLo g1 := by
  unfold alignedPauliCutoff
  nlinarith

/-! ## 3. Finite-Valence Coupled Living `CliffordCLR` Stoichiometry, Non-Over-Forgiveness & `LP095` -/

/-- Valence-competition attenuation factor `φ(load, cap) = min(1, cap / load)` (and `1` if `load ≤ 0`). -/
noncomputable def valenceFactor (load cap : ℝ) : ℝ :=
  if load ≤ 0 then 1 else min 1 (cap / load)

theorem valenceFactor_pos {load cap : ℝ} (hcap : 0 < cap) :
    0 < valenceFactor load cap := by
  unfold valenceFactor
  split_ifs with h
  · norm_num
  · exact lt_min (by norm_num) (div_pos hcap (lt_of_not_ge h))

theorem valenceFactor_le_one (load cap : ℝ) :
    valenceFactor load cap ≤ 1 := by
  unfold valenceFactor
  split_ifs
  · exact le_rfl
  · exact min_le_left _ _

theorem valenceFactor_eq_one_of_le {load cap : ℝ} (hle : load ≤ cap) :
    valenceFactor load cap = 1 := by
  unfold valenceFactor
  split_ifs with h
  · rfl
  · have hpos : 0 < load := lt_of_not_ge h
    have hge : 1 ≤ cap / load := (one_le_div hpos).mpr hle
    exact min_eq_left hge

theorem valenceFactor_lt_one_of_gt {load cap : ℝ} (hcap : 0 < cap) (hgt : cap < load) :
    valenceFactor load cap < 1 := by
  unfold valenceFactor
  have hpos : 0 < load := lt_trans hcap hgt
  rw [if_neg (not_le.mpr hpos)]
  have hlt : cap / load < 1 := (div_lt_one hpos).mpr hgt
  exact lt_of_le_of_lt (min_le_right _ _) hlt

theorem valenceFactor_antitone_load {l1 l2 cap : ℝ} (hcap : 0 < cap) (h12 : l1 ≤ l2) :
    valenceFactor l2 cap ≤ valenceFactor l1 cap := by
  by_cases h1 : l1 ≤ 0
  · unfold valenceFactor
    rw [if_pos h1]
    split_ifs
    · exact le_rfl
    · exact min_le_left _ _
  · have h1p : 0 < l1 := lt_of_not_ge h1
    have h2p : 0 < l2 := lt_of_lt_of_le h1p h12
    unfold valenceFactor
    rw [if_neg (not_le.mpr h2p), if_neg (not_le.mpr h1p)]
    exact min_le_min_left 1 (div_le_div_of_nonneg_left (le_of_lt hcap) h1p h12)

/-- Exact stoichiometric normalization of a directed H-bond edge `e`:
    `h_e^cap = h_e * min(1, min(capD / loadD, capA / loadA))`. -/
noncomputable def stoichEdgeCap (h loadD capD loadA capA : ℝ) : ℝ :=
  h * min (valenceFactor loadD capD) (valenceFactor loadA capA)

/-- Exact proton conservation: summing stoichiometrically normalized outgoing H-bond strengths
    from any donor site never exceeds its IUPAC donor valence `capD`. -/
theorem stoichDonorCap_sum_le {ι : Type*} (Eout : Finset ι)
    (h loadA capA : ι → ℝ) (capD : ℝ)
    (hh : ∀ e ∈ Eout, 0 ≤ h e) (hcapD : 0 ≤ capD) :
    ∑ e ∈ Eout, stoichEdgeCap (h e) (∑ u ∈ Eout, h u) capD (loadA e) (capA e) ≤ capD := by
  set L := ∑ u ∈ Eout, h u
  have hLnn : 0 ≤ L := Finset.sum_nonneg hh
  have hstep : ∀ e ∈ Eout,
      stoichEdgeCap (h e) L capD (loadA e) (capA e) ≤ h e * valenceFactor L capD := by
    intro e he
    unfold stoichEdgeCap
    exact mul_le_mul_of_nonneg_left (min_le_left _ _) (hh e he)
  calc
    ∑ e ∈ Eout, stoichEdgeCap (h e) L capD (loadA e) (capA e)
        ≤ ∑ e ∈ Eout, (h e * valenceFactor L capD) := Finset.sum_le_sum hstep
    _ = L * valenceFactor L capD := by rw [← Finset.sum_mul]
    _ ≤ capD := by
        unfold valenceFactor
        by_cases hLz : L ≤ 0
        · have hL0 : L = 0 := le_antisymm hLz hLnn
          rw [if_pos hLz, hL0, zero_mul]
          exact hcapD
        · have hLp : 0 < L := lt_of_not_ge hLz
          rw [if_neg hLz]
          calc
            L * min 1 (capD / L) ≤ L * (capD / L) :=
              mul_le_mul_of_nonneg_left (min_le_right _ _) (le_of_lt hLp)
            _ = capD := mul_div_cancel₀ capD (ne_of_gt hLp)

/-- Exact lone-pair conservation: summing stoichiometrically normalized incoming H-bond strengths
    into any acceptor site never exceeds its IUPAC acceptor valence `capA`. -/
theorem stoichAcceptorCap_sum_le {ι : Type*} (Ein : Finset ι)
    (h loadD capD : ι → ℝ) (capA : ℝ)
    (hh : ∀ e ∈ Ein, 0 ≤ h e) (hcapA : 0 ≤ capA) :
    ∑ e ∈ Ein, stoichEdgeCap (h e) (loadD e) (capD e) (∑ u ∈ Ein, h u) capA ≤ capA := by
  set L := ∑ u ∈ Ein, h u
  have hLnn : 0 ≤ L := Finset.sum_nonneg hh
  have hstep : ∀ e ∈ Ein,
      stoichEdgeCap (h e) (loadD e) (capD e) L capA ≤ h e * valenceFactor L capA := by
    intro e he
    unfold stoichEdgeCap
    exact mul_le_mul_of_nonneg_left (min_le_right _ _) (hh e he)
  calc
    ∑ e ∈ Ein, stoichEdgeCap (h e) (loadD e) (capD e) L capA
        ≤ ∑ e ∈ Ein, (h e * valenceFactor L capA) := Finset.sum_le_sum hstep
    _ = L * valenceFactor L capA := by rw [← Finset.sum_mul]
    _ ≤ capA := by
        unfold valenceFactor
        by_cases hLz : L ≤ 0
        · have hL0 : L = 0 := le_antisymm hLz hLnn
          rw [if_pos hLz, hL0, zero_mul]
          exact hcapA
        · have hLp : 0 < L := lt_of_not_ge hLz
          rw [if_neg hLz]
          calc
            L * min 1 (capA / L) ≤ L * (capA / L) :=
              mul_le_mul_of_nonneg_left (min_le_right _ _) (le_of_lt hLp)
            _ = capA := mul_div_cancel₀ capA (ne_of_gt hLp)

/-- Per-site valence-normalized satisfaction fraction `I_val ∈ [0, 1]`. -/
noncomputable def valenceSat (loadD vd loadA va : ℝ) : ℝ :=
  min 1 ((min loadD vd + min loadA va) / (vd + va))

theorem valenceSat_mem_Icc {loadD vd loadA va : ℝ}
    (hld : 0 ≤ loadD) (hvd : 0 ≤ vd) (hla : 0 ≤ loadA) (hva : 0 ≤ va) (hcap : 0 < vd + va) :
    0 ≤ valenceSat loadD vd loadA va ∧ valenceSat loadD vd loadA va ≤ 1 := by
  unfold valenceSat
  constructor
  · exact le_min (by norm_num) (div_nonneg (add_nonneg (le_min hld hvd) (le_min hla hva)) (le_of_lt hcap))
  · exact min_le_left _ _

theorem valenceSat_zero_of_zero {vd va : ℝ} (hvd : 0 ≤ vd) (hva : 0 ≤ va) :
    valenceSat 0 vd 0 va = 0 := by
  unfold valenceSat
  rw [min_eq_left hvd, min_eq_left hva, add_zero, zero_div]
  norm_num

theorem valenceSat_mono {ld1 ld2 la1 la2 vd va : ℝ}
    (hcap : 0 < vd + va) (hd : ld1 ≤ ld2) (ha : la1 ≤ la2) :
    valenceSat ld1 vd la1 va ≤ valenceSat ld2 vd la2 va := by
  unfold valenceSat
  refine min_le_min_left 1 ?_
  refine div_le_div_of_nonneg_right ?_ (le_of_lt hcap)
  exact add_le_add (min_le_min_right vd hd) (min_le_min_right va ha)

/-- Exchange-capped electrostatic desolvation energy `max(0, E_desolv - E_exch)`. -/
noncomputable def cappedExchangeEnergy (eDesolv eExch : ℝ) : ℝ :=
  max 0 (eDesolv - eExch)

theorem cappedExchangeEnergy_nonneg (eDesolv eExch : ℝ) :
    0 ≤ cappedExchangeEnergy eDesolv eExch :=
  le_max_left 0 _

theorem cappedExchangeEnergy_le_desolv {eDesolv eExch : ℝ} (hd : 0 ≤ eDesolv) (he : 0 ≤ eExch) :
    cappedExchangeEnergy eDesolv eExch ≤ eDesolv := by
  unfold cappedExchangeEnergy
  exact max_le hd (by linarith)

theorem cappedExchangeEnergy_antitone_exch {eDesolv e1 e2 : ℝ} (h12 : e1 ≤ e2) :
    cappedExchangeEnergy eDesolv e2 ≤ cappedExchangeEnergy eDesolv e1 := by
  unfold cappedExchangeEnergy
  exact max_le_max_left 0 (by linarith)

/-- Normalized `CliffordCLR` internal H-bond satisfaction `h = max(0, V_loc / V_bulk)` for `V_bulk < 0`. -/
noncomputable def clrBondSat (vBulk vLoc : ℝ) : ℝ :=
  max 0 (vLoc / vBulk)

theorem clrBondSat_nonneg (vBulk vLoc : ℝ) :
    0 ≤ clrBondSat vBulk vLoc :=
  le_max_left 0 _

theorem clrBondSat_le_one {vBulk vLoc : ℝ} (hvb : vBulk < 0) (hmin : vBulk ≤ vLoc) :
    clrBondSat vBulk vLoc ≤ 1 := by
  unfold clrBondSat
  refine max_le (by norm_num) ?_
  have hneg : 0 < -vBulk := by linarith
  have h1 : vLoc / vBulk = (-vLoc) / (-vBulk) := by field_simp [ne_of_lt hvb]
  rw [h1, div_le_one hneg]
  linarith

theorem clrBondSat_living_ge_frozen {vBulk vLiv vFrz : ℝ}
    (hvb : vBulk < 0) (hle : vLiv ≤ vFrz) :
    clrBondSat vBulk vFrz ≤ clrBondSat vBulk vLiv := by
  unfold clrBondSat
  have hdiv : vFrz / vBulk ≤ vLiv / vBulk := by
    have h1 : vFrz / vBulk = (-vFrz) / (-vBulk) := by field_simp [ne_of_lt hvb]
    have h2 : vLiv / vBulk = (-vLiv) / (-vBulk) := by field_simp [ne_of_lt hvb]
    rw [h1, h2]
    exact div_le_div_of_nonneg_right (by linarith) (by linarith)
  exact max_le_max_left 0 hdiv

/-- Directional edge strength under living `CliffordCLR` (`vLiv ≤ vFrz`) always dominates
    or equals frozen static (`dK/dt = 0`) edge strength at any identical orbital alignment `g ≥ 0`. -/
theorem coupledEdgeStrength_living_ge_frozen {g vBulk vLiv vFrz : ℝ}
    (hg : 0 ≤ g) (hvb : vBulk < 0) (hle : vLiv ≤ vFrz) :
    g * clrBondSat vBulk vFrz ≤ g * clrBondSat vBulk vLiv :=
  mul_le_mul_of_nonneg_left (clrBondSat_living_ge_frozen hvb hle) hg

/-- Short-range Pauli onset factor `s_pauli(d) ∈ [0, 1]` on `[dMin, dEq]`:
    strictly `0` for sub-Pauli overlaps `d ≤ dMin` and `1` for `d ≥ dEq`. -/
noncomputable def pauliOnset (d dMin dEq : ℝ) : ℝ :=
  if d ≤ dMin then 0
  else if d < dEq then (1 - Real.cos (Real.pi * (d - dMin) / (dEq - dMin))) / 2
  else 1

/-- Stretched solvent-exclusion support `s_stretch(d) ∈ [0, 1]` on `[dLo, dHi]`:
    strictly `1` for `d ≤ dLo` and `0` for `d ≥ dHi`. -/
noncomputable def stretchSwitch (d dLo dHi : ℝ) : ℝ :=
  if d ≤ dLo then 1
  else if d < dHi then (1 + Real.cos (Real.pi * (d - dLo) / (dHi - dLo))) / 2
  else 0

theorem pauliOnset_mem_Icc (d dMin dEq : ℝ) :
    0 ≤ pauliOnset d dMin dEq ∧ pauliOnset d dMin dEq ≤ 1 := by
  unfold pauliOnset
  split_ifs
  · exact ⟨by norm_num, by norm_num⟩
  · have hc1 := Real.neg_one_le_cos (Real.pi * (d - dMin) / (dEq - dMin))
    have hc2 := Real.cos_le_one (Real.pi * (d - dMin) / (dEq - dMin))
    exact ⟨by linarith, by linarith⟩
  · exact ⟨by norm_num, by norm_num⟩

theorem pauliOnset_zero_of_clash {d dMin dEq : ℝ} (h : d ≤ dMin) :
    pauliOnset d dMin dEq = 0 := by
  unfold pauliOnset; rw [if_pos h]

theorem pauliOnset_pos_interior {d dMin dEq : ℝ} (h1 : dMin < d) (h2 : d < dEq) :
    0 < pauliOnset d dMin dEq := by
  unfold pauliOnset
  rw [if_neg (by linarith), if_pos h2]
  have hspan : 0 < dEq - dMin := by linarith
  have ha_pos : 0 < Real.pi * (d - dMin) / (dEq - dMin) :=
    div_pos (mul_pos Real.pi_pos (by linarith)) hspan
  have ha_lt : Real.pi * (d - dMin) / (dEq - dMin) < Real.pi := by
    rw [div_lt_iff₀ hspan]; nlinarith [Real.pi_pos]
  have hcos : Real.cos (Real.pi * (d - dMin) / (dEq - dMin)) < Real.cos 0 :=
    Real.cos_lt_cos_of_nonneg_of_le_pi le_rfl (le_of_lt ha_lt) ha_pos
  rw [Real.cos_zero] at hcos
  linarith

theorem pauliSafeRadialSwitch_eq_mul {d dMin dEq dLo dHi : ℝ}
    (h2 : dEq ≤ dLo) :
    pauliSafeRadialSwitch d dMin dEq dLo dHi = pauliOnset d dMin dEq * stretchSwitch d dLo dHi := by
  unfold pauliSafeRadialSwitch pauliOnset stretchSwitch
  by_cases hm : d ≤ dMin
  · rw [if_pos hm, if_pos hm, zero_mul]
  · by_cases he : d < dEq
    · have hle : d ≤ dLo := by linarith
      rw [if_neg hm, if_pos he, if_neg hm, if_pos he, if_pos hle, mul_one]
    · rw [if_neg hm, if_neg he, if_neg hm, if_neg he, one_mul]

/-- Directional and Pauli-gated edge strength under living `CliffordCLR` (`vLiv ≤ vFrz`)
    always dominates or equals frozen static (`dK/dt = 0`) edge strength at any identical
    `s_pauli ≥ 0` and `g ≥ 0`. -/
theorem coupledEdgeStrength_pauli_living_ge_frozen {sPauli g vBulk vLiv vFrz : ℝ}
    (hs : 0 ≤ sPauli) (hg : 0 ≤ g) (hvb : vBulk < 0) (hle : vLiv ≤ vFrz) :
    sPauli * g * clrBondSat vBulk vFrz ≤ sPauli * g * clrBondSat vBulk vLiv :=
  mul_le_mul_of_nonneg_left (clrBondSat_living_ge_frozen hvb hle) (mul_nonneg hs hg)

/-- End-to-end conjunction chaining Stage B.1's Gauss-flux Born screening, Pauli-safe directional
    living `CliffordCLR` edge resilience, and non-over-forgiveness alongside locked Foundation
    `LP095` (`livingDielectricEnergy_softening_excess`). -/
theorem stageB1_foundation_conjunction {ι : Type*} [Fintype ι]
    (r uStar : ℝ) (hr : 4 < r) (hu : 0 < uStar)
    (w s : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hs : ∀ i, 0 ≤ s i)
    (κ b g vBulk vLiv vFrz : ℝ)
    (hκ : 1 < κ) (hb0 : 0 < b) (hb1 : b < 1)
    (hg : 0 ≤ g) (hvb : vBulk < 0) (hle : vLiv ≤ vFrz) :
    0 ≤ frozenDielectricEnergy r uStar w s - livingEquilDielectricEnergy r uStar w s ∧
    gaussBorn κ b < b ∧
    g * clrBondSat vBulk vFrz ≤ g * clrBondSat vBulk vLiv :=
  ⟨(livingDielectricEnergy_softening_excess hr hu w s hw hs).2,
   gaussBorn_strictly_sublinear hκ hb0 hb1,
   coupledEdgeStrength_living_ge_frozen hg hvb hle⟩

end CoupledLivingGaussBornPolarLattice

#print axioms CoupledLivingGaussBornPolarLattice.gaussBorn_denom_pos
#print axioms CoupledLivingGaussBornPolarLattice.gaussBorn_zero
#print axioms CoupledLivingGaussBornPolarLattice.gaussBorn_one
#print axioms CoupledLivingGaussBornPolarLattice.gaussBorn_linear_limit
#print axioms CoupledLivingGaussBornPolarLattice.gaussBorn_nonneg
#print axioms CoupledLivingGaussBornPolarLattice.gaussBorn_le_one
#print axioms CoupledLivingGaussBornPolarLattice.gaussBorn_strictMono
#print axioms CoupledLivingGaussBornPolarLattice.gaussBorn_mono
#print axioms CoupledLivingGaussBornPolarLattice.gaussBorn_strictly_sublinear
#print axioms CoupledLivingGaussBornPolarLattice.gaussBorn_antitone_kappa
#print axioms CoupledLivingGaussBornPolarLattice.gaussBorn_convex
#print axioms CoupledLivingGaussBornPolarLattice.gaussBorn_antitone_comp
#print axioms CoupledLivingGaussBornPolarLattice.pauliSafeRadialSwitch_zero_of_clash
#print axioms CoupledLivingGaussBornPolarLattice.pauliSafeRadialSwitch_one_on_plateau
#print axioms CoupledLivingGaussBornPolarLattice.pauliSafeRadialSwitch_zero_of_far
#print axioms CoupledLivingGaussBornPolarLattice.pauliSafeRadialSwitch_mem_Icc
#print axioms CoupledLivingGaussBornPolarLattice.pauliSafeRadialSwitch_mono_rise
#print axioms CoupledLivingGaussBornPolarLattice.pauliSafeRadialSwitch_antitone_fall
#print axioms CoupledLivingGaussBornPolarLattice.orbitalConeAlign_zero_of_nonpos
#print axioms CoupledLivingGaussBornPolarLattice.orbitalConeAlign_one_of_ge
#print axioms CoupledLivingGaussBornPolarLattice.orbitalConeAlign_mem_Icc
#print axioms CoupledLivingGaussBornPolarLattice.orbitalConeAlign_mono
#print axioms CoupledLivingGaussBornPolarLattice.directionalPairGate_mem_Icc
#print axioms CoupledLivingGaussBornPolarLattice.directionalPairGate_symm
#print axioms CoupledLivingGaussBornPolarLattice.alignedPauliCutoff_at_zero
#print axioms CoupledLivingGaussBornPolarLattice.alignedPauliCutoff_at_one
#print axioms CoupledLivingGaussBornPolarLattice.alignedPauliCutoff_bounds
#print axioms CoupledLivingGaussBornPolarLattice.alignedPauliCutoff_antitone
#print axioms CoupledLivingGaussBornPolarLattice.valenceFactor_pos
#print axioms CoupledLivingGaussBornPolarLattice.valenceFactor_le_one
#print axioms CoupledLivingGaussBornPolarLattice.valenceFactor_eq_one_of_le
#print axioms CoupledLivingGaussBornPolarLattice.valenceFactor_lt_one_of_gt
#print axioms CoupledLivingGaussBornPolarLattice.valenceFactor_antitone_load
#print axioms CoupledLivingGaussBornPolarLattice.stoichDonorCap_sum_le
#print axioms CoupledLivingGaussBornPolarLattice.stoichAcceptorCap_sum_le
#print axioms CoupledLivingGaussBornPolarLattice.valenceSat_mem_Icc
#print axioms CoupledLivingGaussBornPolarLattice.valenceSat_zero_of_zero
#print axioms CoupledLivingGaussBornPolarLattice.valenceSat_mono
#print axioms CoupledLivingGaussBornPolarLattice.cappedExchangeEnergy_nonneg
#print axioms CoupledLivingGaussBornPolarLattice.cappedExchangeEnergy_le_desolv
#print axioms CoupledLivingGaussBornPolarLattice.cappedExchangeEnergy_antitone_exch
#print axioms CoupledLivingGaussBornPolarLattice.clrBondSat_nonneg
#print axioms CoupledLivingGaussBornPolarLattice.clrBondSat_le_one
#print axioms CoupledLivingGaussBornPolarLattice.clrBondSat_living_ge_frozen
#print axioms CoupledLivingGaussBornPolarLattice.coupledEdgeStrength_living_ge_frozen
#print axioms CoupledLivingGaussBornPolarLattice.pauliOnset_mem_Icc
#print axioms CoupledLivingGaussBornPolarLattice.pauliOnset_zero_of_clash
#print axioms CoupledLivingGaussBornPolarLattice.pauliOnset_pos_interior
#print axioms CoupledLivingGaussBornPolarLattice.pauliSafeRadialSwitch_eq_mul
#print axioms CoupledLivingGaussBornPolarLattice.coupledEdgeStrength_pauli_living_ge_frozen
#print axioms CoupledLivingGaussBornPolarLattice.stageB1_foundation_conjunction

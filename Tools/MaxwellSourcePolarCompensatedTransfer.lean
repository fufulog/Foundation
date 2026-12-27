import Mathlib
import Foundation.Rung2_Matter_3D.LivingStiefelManifoldPeriodicTableAndCouplingAtlas

/-!
# Rung 31 Stage A.8 — Maxwell Boundary-Stress Solute-Source Partitioning & Living `CliffordCLR` Polar Compensation Proofs

Chains directly onto locked Foundation `LP095` (`LivingStiefelManifoldPeriodicTableAndCouplingAtlas`).
Certifies the exact zero-parameter mathematical laws introduced in Stage A.8:
  1. **Maxwell-Inspired Squared Surface-Charge Density & Solute-Group Field Attribution (`MaxStress+E2`):**
     - `maxwellStressWeight_nonneg` & `maxwellStressWeight_scale_invariant`: `w_t = q_t^2 / W_t ≥ 0`
       and normalized tessera weights are strictly scale-invariant under nonzero scaling of `q`.
     - `tesseraEnergy_sum_eq` & `tesseraEnergy_nonpos`: exact conservation of `G_tot` and guaranteed
       non-positivity whenever `G_tot ≤ 0`.
     - `fieldShare_nonneg`, `fieldShare_le_one`, `fieldShare_sum_eq_one`, `fieldShare_scale_invariant`:
       normalized solute-group electric-field intensity fractions `|E_I(r_t)|^2 / ∑_J |E_J(r_t)|^2`
       form a scale-invariant probability partition at every tessera.
     - `soluteSourceElec_sum_eq`, `soluteSourceElec_nonpos`, `soluteSourceElec_zero_of_zero_field`:
       exact molecular conservation `∑_I G_elec(I) = G_tot`, guaranteed `G_elec(I) ≤ 0` when `G_tot ≤ 0`,
       and exact zero attribution onto identically zero-field groups.
     - `areaWeightedMean_sum_eq`, `boltzmannConjugate_identity`, `orbitSigmaArea_sum_eq`, `orbitMeanDeltaG_sum_eq`:
       area-weighted amphipathic core density conservation, analog-reference conjugate identity
       `σ_a * A_folded = dG_a * (A_folded / A_analog)`, area-weighted orbit conservation, and equal
       orbit-mean extensive energy conservation (`dG_a^orb = (1/|O|) ∑_{b∈O} dG_b`, matching Python `dG_atom`).
  2. **Living `CliffordCLR` Internal H-Bond & Salt-Bridge Satisfaction (`dK/dt ≠ 0` vs Frozen `dK/dt = 0`):**
     - `cosineSwitch_mem_Icc`, `cosineSwitch_eq_one_of_le`, `cosineSwitch_eq_zero_of_ge`,
       `cosineSwitch_antitone`: smooth solvent-exclusion geometric switch on `[d_lo, d_hi]`.
     - `sCrit_exact` (`(4/6)/(5/6) = 4/5`) and `uCrit_cos_eq` (`(1 + 3/5)/2 = 4/5`): arithmetic critical cutoff identities.
     - `clrBondSat_nonneg`, `clrBondSat_le_one`, `clrBondSat_eq_zero_of_nonneg`, `clrBondSat_eq_one_at_bulk`,
       and conditional variational resilience `clrBondSat_living_ge_frozen` (`vLiv ≤ vFrz → h_living ≥ h_frozen`)
       plus strict interior dominance `clrBondSat_living_gt_frozen`.
     - `partnerUnion_nonneg`, `partnerUnion_le_one`, `partnerUnion_eq_zero_of_all_zero`,
       `partnerUnion_eq_one_of_exists_one`, `partnerUnion_mono`, `partnerUnion_living_ge_frozen`.
  3. **Unified Compensated Signed Transfer Energy & Upstream `LP095` Conjunction:**
     - `compAtomEnergy_apolar`, `compAtomEnergy_polar_uncomp`, `compAtomEnergy_polar_fullComp`,
       `compAtomEnergy_polar_foldDelta`, `compAtomEnergy_polar_foldDelta_nonneg`,
       `compAtomEnergy_antitone_I`, `compAtomEnergy_living_le_frozen`,
       `compAtomEnergy_exposed_eq_ref`, and `stageA8_foundation_conjunction`.
-/

namespace MaxwellSourcePolarCompensatedTransfer

open Real Finset

open Foundation.Rung2.LivingStiefelManifoldPeriodicTableAndCouplingAtlas
  (frozenDielectricEnergy livingEquilDielectricEnergy livingDielectricEnergy_softening_excess)

/-! ## 1. Maxwell Boundary-Stress & Local Solute-Group Electric-Field Attribution -/

/-- Landau–Lifshitz local Maxwell boundary-stress weight `w_t = q_t^2 / W_t` on tessera `t`. -/
noncomputable def maxwellStressWeight (q W : ℝ) : ℝ :=
  q ^ 2 / W

/-- Normalized tessera electrostatic energy `g_t = G_tot * (w_t / ∑_u w_u)`. -/
noncomputable def tesseraEnergy {τ : Type*} (T : Finset τ) (Gtot : ℝ) (w : τ → ℝ) (t : τ) : ℝ :=
  Gtot * (w t / ∑ u ∈ T, w u)

/-- Local solute-group electric-field share `f(I, t) = E2(I, t) / ∑_J E2(J, t)`. -/
noncomputable def fieldShare {γ : Type*} (G : Finset γ) (E2 : γ → ℝ) (i : γ) : ℝ :=
  E2 i / ∑ j ∈ G, E2 j

/-- Total solute-source attributed electrostatic solvation energy for heavy-atom group `i`. -/
noncomputable def soluteSourceElec {γ τ : Type*} (G : Finset γ) (T : Finset τ)
    (Gtot : ℝ) (w : τ → ℝ) (E2 : γ → τ → ℝ) (i : γ) : ℝ :=
  ∑ t ∈ T, tesseraEnergy T Gtot w t * fieldShare G (fun j => E2 j t) i

theorem maxwellStressWeight_nonneg {q W : ℝ} (hW : 0 < W) :
    0 ≤ maxwellStressWeight q W := by
  unfold maxwellStressWeight
  exact div_nonneg (sq_nonneg q) (le_of_lt hW)

theorem maxwellStressWeight_scale_invariant {τ : Type*} (T : Finset τ)
    (q W : τ → ℝ) {α : ℝ} (hα : α ≠ 0) (t : τ) :
    maxwellStressWeight (α * q t) (W t) / (∑ u ∈ T, maxwellStressWeight (α * q u) (W u)) =
    maxwellStressWeight (q t) (W t) / (∑ u ∈ T, maxwellStressWeight (q u) (W u)) := by
  unfold maxwellStressWeight
  have hα2 : α ^ 2 ≠ 0 := pow_ne_zero 2 hα
  have hnum : (α * q t) ^ 2 / W t = α ^ 2 * (q t ^ 2 / W t) := by ring
  have hden : ∑ u ∈ T, (α * q u) ^ 2 / W u = α ^ 2 * ∑ u ∈ T, q u ^ 2 / W u := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl ?_
    intro u _
    ring
  rw [hnum, hden, mul_div_mul_left _ _ hα2]

theorem tesseraEnergy_sum_eq {τ : Type*} (T : Finset τ) (Gtot : ℝ) (w : τ → ℝ)
    (hW : 0 < ∑ u ∈ T, w u) :
    ∑ t ∈ T, tesseraEnergy T Gtot w t = Gtot := by
  unfold tesseraEnergy
  rw [← Finset.mul_sum, ← Finset.sum_div, div_self (ne_of_gt hW), mul_one]

theorem tesseraEnergy_nonpos {τ : Type*} (T : Finset τ) (Gtot : ℝ) (w : τ → ℝ) (t : τ)
    (hG : Gtot ≤ 0) (hwt : 0 ≤ w t) (hW : 0 < ∑ u ∈ T, w u) :
    tesseraEnergy T Gtot w t ≤ 0 := by
  unfold tesseraEnergy
  exact mul_nonpos_of_nonpos_of_nonneg hG (div_nonneg hwt (le_of_lt hW))

theorem fieldShare_nonneg {γ : Type*} (G : Finset γ) (E2 : γ → ℝ) (i : γ)
    (hi : 0 ≤ E2 i) (hsum : 0 < ∑ j ∈ G, E2 j) :
    0 ≤ fieldShare G E2 i := by
  unfold fieldShare
  exact div_nonneg hi (le_of_lt hsum)

theorem fieldShare_le_one {γ : Type*} (G : Finset γ) (E2 : γ → ℝ) {i : γ} (hi : i ∈ G)
    (hnn : ∀ j ∈ G, 0 ≤ E2 j) (hsum : 0 < ∑ j ∈ G, E2 j) :
    fieldShare G E2 i ≤ 1 := by
  unfold fieldShare
  rw [div_le_one hsum]
  exact Finset.single_le_sum hnn hi

theorem fieldShare_sum_eq_one {γ : Type*} (G : Finset γ) (E2 : γ → ℝ)
    (hsum : 0 < ∑ j ∈ G, E2 j) :
    ∑ i ∈ G, fieldShare G E2 i = 1 := by
  unfold fieldShare
  rw [← Finset.sum_div, div_self (ne_of_gt hsum)]

theorem fieldShare_scale_invariant {γ : Type*} (G : Finset γ) (E2 : γ → ℝ)
    {α : ℝ} (hα : α ≠ 0) (i : γ) :
    fieldShare G (fun j => α * E2 j) i = fieldShare G E2 i := by
  unfold fieldShare
  rw [← Finset.mul_sum, mul_div_mul_left _ _ hα]

/-- Exact molecular conservation: summing `soluteSourceElec` over all heavy-atom groups
    recovers total `G_tot` identically. -/
theorem soluteSourceElec_sum_eq {γ τ : Type*} (G : Finset γ) (T : Finset τ)
    (Gtot : ℝ) (w : τ → ℝ) (E2 : γ → τ → ℝ)
    (hW : 0 < ∑ u ∈ T, w u)
    (hE : ∀ t ∈ T, 0 < ∑ j ∈ G, E2 j t) :
    ∑ i ∈ G, soluteSourceElec G T Gtot w E2 i = Gtot := by
  unfold soluteSourceElec
  rw [Finset.sum_comm]
  have hinner : ∀ t ∈ T,
      ∑ i ∈ G, tesseraEnergy T Gtot w t * fieldShare G (fun j => E2 j t) i =
      tesseraEnergy T Gtot w t := by
    intro t ht
    rw [← Finset.mul_sum, fieldShare_sum_eq_one G (fun j => E2 j t) (hE t ht), mul_one]
  rw [Finset.sum_congr rfl hinner]
  exact tesseraEnergy_sum_eq T Gtot w hW

/-- Guaranteed physical sign: whenever `G_tot ≤ 0` and weights/fields are non-negative,
    every heavy-atom group receives non-positive electrostatic solvation energy (`≤ 0`). -/
theorem soluteSourceElec_nonpos {γ τ : Type*} (G : Finset γ) (T : Finset τ)
    (Gtot : ℝ) (w : τ → ℝ) (E2 : γ → τ → ℝ) (i : γ)
    (hG : Gtot ≤ 0) (hw : ∀ t ∈ T, 0 ≤ w t) (hW : 0 < ∑ u ∈ T, w u)
    (hEi : ∀ t ∈ T, 0 ≤ E2 i t) (hE : ∀ t ∈ T, 0 < ∑ j ∈ G, E2 j t) :
    soluteSourceElec G T Gtot w E2 i ≤ 0 := by
  unfold soluteSourceElec
  refine Finset.sum_nonpos ?_
  intro t ht
  exact mul_nonpos_of_nonpos_of_nonneg
    (tesseraEnergy_nonpos T Gtot w t hG (hw t ht) hW)
    (fieldShare_nonneg G (fun j => E2 j t) i (hEi t ht) (hE t ht))

/-- Exact zero-spillover theorem: a neutral group with vanishing electric field at every
    boundary tessera receives identically zero electrostatic attribution regardless of distant ions. -/
theorem soluteSourceElec_zero_of_zero_field {γ τ : Type*} (G : Finset γ) (T : Finset τ)
    (Gtot : ℝ) (w : τ → ℝ) (E2 : γ → τ → ℝ) (i : γ)
    (h0 : ∀ t ∈ T, E2 i t = 0) :
    soluteSourceElec G T Gtot w E2 i = 0 := by
  unfold soluteSourceElec fieldShare
  refine Finset.sum_eq_zero ?_
  intro t ht
  dsimp only
  rw [h0 t ht, zero_div, mul_zero]

/-- Area-weighted mean transfer density `σ_S = (∑_{a∈S} dG_a) / (∑_{a∈S} A_a)`. -/
noncomputable def areaWeightedMean {κ : Type*} (S : Finset κ) (dG A : κ → ℝ) : ℝ :=
  (∑ a ∈ S, dG a) / (∑ a ∈ S, A a)

theorem areaWeightedMean_sum_eq {κ : Type*} (S : Finset κ) (dG A : κ → ℝ)
    (hA : 0 < ∑ a ∈ S, A a) :
    areaWeightedMean S dG A * (∑ a ∈ S, A a) = ∑ a ∈ S, dG a := by
  unfold areaWeightedMean
  exact div_mul_cancel₀ _ (ne_of_gt hA)

theorem areaWeightedMean_pos_iff {κ : Type*} (S : Finset κ) (dG A : κ → ℝ)
    (hA : 0 < ∑ a ∈ S, A a) :
    0 < areaWeightedMean S dG A ↔ 0 < ∑ a ∈ S, dG a := by
  unfold areaWeightedMean
  exact div_pos_iff_of_pos_right hA

/-- Exact Boltzmann-conjugate identity connecting intensive density `σ = dG / A_analog`
    and extensive per-atom energy `dG`: `σ * A_folded = dG * (A_folded / A_analog)`. -/
theorem boltzmannConjugate_identity {dG Aanalog Afolded : ℝ} (hA : 0 < Aanalog) :
    (dG / Aanalog) * Afolded = dG * (Afolded / Aanalog) := by
  have hne : Aanalog ≠ 0 := ne_of_gt hA
  field_simp [hne]

/-- Area-weighted orbit transfer conservation: `∑_{a∈O} σ_orb * A_a = ∑_{a∈O} dG_a`. -/
theorem orbitSigmaArea_sum_eq {κ : Type*} (orbit : Finset κ) (dG A : κ → ℝ)
    (hA : 0 < ∑ a ∈ orbit, A a) :
    ∑ a ∈ orbit, (areaWeightedMean orbit dG A * A a) = ∑ a ∈ orbit, dG a := by
  rw [← Finset.mul_sum]
  exact areaWeightedMean_sum_eq orbit dG A hA

/-- Equal orbit-mean extensive per-atom transfer energy `dG_orb = (∑_{b∈O} dG_b) / |O|`
    matching Python `dG_atom[aa][an]`. -/
noncomputable def orbitMeanDeltaG {κ : Type*} (orbit : Finset κ) (dG : κ → ℝ) : ℝ :=
  (∑ a ∈ orbit, dG a) / (orbit.card : ℝ)

/-- Exact extensive per-atom energy conservation under equal orbit-mean assignment:
    assigning `orbitMeanDeltaG` to every member of a nonempty orbit conserves total orbit energy. -/
theorem orbitMeanDeltaG_sum_eq {κ : Type*} (orbit : Finset κ) (dG : κ → ℝ)
    (hne : orbit.Nonempty) :
    ∑ _a ∈ orbit, orbitMeanDeltaG orbit dG = ∑ a ∈ orbit, dG a := by
  unfold orbitMeanDeltaG
  rw [Finset.sum_const, nsmul_eq_mul]
  have hne0 : (orbit.card : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Finset.card_ne_zero.mpr hne)
  field_simp [hne0]

/-! ## 2. Living `CliffordCLR` Internal H-Bond & Salt-Bridge Satisfaction Physics -/

/-- Zero-parameter smooth `C^1` cosine solvent-exclusion switch on `[dLo, dHi]`. -/
noncomputable def cosineSwitch (d dLo dHi : ℝ) : ℝ :=
  if d ≤ dLo then 1
  else if dHi ≤ d then 0
  else (1 + Real.cos (Real.pi * (d - dLo) / (dHi - dLo))) / 2

theorem cosineSwitch_eq_one_of_le {d dLo dHi : ℝ} (h : d ≤ dLo) :
    cosineSwitch d dLo dHi = 1 := by
  unfold cosineSwitch
  rw [if_pos h]

theorem cosineSwitch_eq_zero_of_ge {d dLo dHi : ℝ} (hlt : dLo < dHi) (h : dHi ≤ d) :
    cosineSwitch d dLo dHi = 0 := by
  unfold cosineSwitch
  have hnot : ¬ d ≤ dLo := by linarith
  rw [if_neg hnot, if_pos h]

theorem cosineSwitch_mem_Icc (d dLo dHi : ℝ) :
    0 ≤ cosineSwitch d dLo dHi ∧ cosineSwitch d dLo dHi ≤ 1 := by
  unfold cosineSwitch
  split_ifs
  · exact ⟨by norm_num, by norm_num⟩
  · exact ⟨by norm_num, by norm_num⟩
  · have hc1 : -1 ≤ Real.cos (Real.pi * (d - dLo) / (dHi - dLo)) := Real.neg_one_le_cos _
    have hc2 : Real.cos (Real.pi * (d - dLo) / (dHi - dLo)) ≤ 1 := Real.cos_le_one _
    exact ⟨by linarith, by linarith⟩

theorem cosineSwitch_antitone {d1 d2 dLo dHi : ℝ}
    (hlt : dLo < dHi) (h12 : d1 ≤ d2) :
    cosineSwitch d2 dLo dHi ≤ cosineSwitch d1 dLo dHi := by
  by_cases h1lo : d1 ≤ dLo
  · rw [cosineSwitch_eq_one_of_le h1lo]
    exact (cosineSwitch_mem_Icc d2 dLo dHi).2
  · by_cases h2hi : dHi ≤ d2
    · rw [cosineSwitch_eq_zero_of_ge hlt h2hi]
      exact (cosineSwitch_mem_Icc d1 dLo dHi).1
    · push Not at h1lo h2hi
      have h2lo : ¬ d2 ≤ dLo := by linarith
      have h1hi : ¬ dHi ≤ d1 := by linarith
      unfold cosineSwitch
      rw [if_neg h2lo, if_neg (by linarith), if_neg (by linarith), if_neg h1hi]
      have hspan : 0 < dHi - dLo := by linarith
      have ha1 : 0 ≤ Real.pi * (d1 - dLo) / (dHi - dLo) :=
        div_nonneg (mul_nonneg (le_of_lt Real.pi_pos) (by linarith)) (le_of_lt hspan)
      have ha2 : Real.pi * (d2 - dLo) / (dHi - dLo) ≤ Real.pi := by
        rw [div_le_iff₀ hspan]
        nlinarith [Real.pi_pos]
      have ha12 : Real.pi * (d1 - dLo) / (dHi - dLo) ≤ Real.pi * (d2 - dLo) / (dHi - dLo) := by
        exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left (by linarith) (le_of_lt Real.pi_pos)) (le_of_lt hspan)
      have hcos : Real.cos (Real.pi * (d2 - dLo) / (dHi - dLo)) ≤ Real.cos (Real.pi * (d1 - dLo) / (dHi - dLo)) :=
        Real.cos_le_cos_of_nonneg_of_le_pi ha1 ha2 ha12
      linarith

/-- Exact `CliffordCLR` water H-bond critical support ratio `s_crit = c_crit / c_bulk = (4/6) / (5/6) = 4/5`. -/
theorem sCrit_exact : ((4 : ℝ) / 6) / ((5 : ℝ) / 6) = 4 / 5 := by
  norm_num

/-- Exact cosine-switch value at `cos(π u_crit) = 3/5 = 0.60` matching `s_crit = 4/5 = 0.80`. -/
theorem uCrit_cos_eq : (1 + (3 : ℝ) / 5) / 2 = 4 / 5 := by
  norm_num

/-- Normalized `CliffordCLR` internal H-bond satisfaction `h = max(0, V_loc / V_bulk)` for `V_bulk < 0`. -/
noncomputable def clrBondSat (vBulk vLoc : ℝ) : ℝ :=
  max 0 (vLoc / vBulk)

theorem clrBondSat_nonneg (vBulk vLoc : ℝ) :
    0 ≤ clrBondSat vBulk vLoc := by
  unfold clrBondSat
  exact le_max_left 0 _

theorem clrBondSat_le_one {vBulk vLoc : ℝ} (hvb : vBulk < 0) (hmin : vBulk ≤ vLoc) :
    clrBondSat vBulk vLoc ≤ 1 := by
  unfold clrBondSat
  refine max_le (by norm_num) ?_
  have hneg : 0 < -vBulk := by linarith
  have h1 : vLoc / vBulk = (-vLoc) / (-vBulk) := by field_simp [ne_of_lt hvb]
  rw [h1, div_le_one hneg]
  linarith

theorem clrBondSat_eq_zero_of_nonneg {vBulk vLoc : ℝ} (hvb : vBulk < 0) (hv : 0 ≤ vLoc) :
    clrBondSat vBulk vLoc = 0 := by
  unfold clrBondSat
  have hle : vLoc / vBulk ≤ 0 := div_nonpos_of_nonneg_of_nonpos hv (le_of_lt hvb)
  exact max_eq_left hle

theorem clrBondSat_eq_one_at_bulk {vBulk : ℝ} (hvb : vBulk < 0) :
    clrBondSat vBulk vBulk = 1 := by
  unfold clrBondSat
  rw [div_self (ne_of_lt hvb)]
  norm_num

/-- Exact variational resilience theorem: because the living `CliffordCLR` equilibrium `K_eq`
    minimizes `V(K, c_loc, r_bulk)` below the frozen static lattice `K_bulk` (`vLiv ≤ vFrz`),
    living internal H-bonds are always at least as resilient as frozen static H-bonds. -/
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

/-- Strict interior variational dominance: whenever `vLiv < 0` and `vLiv < vFrz`,
    living H-bond satisfaction is strictly greater than frozen static satisfaction. -/
theorem clrBondSat_living_gt_frozen {vBulk vLiv vFrz : ℝ}
    (hvb : vBulk < 0) (hneg : vLiv < 0) (hlt : vLiv < vFrz) :
    clrBondSat vBulk vFrz < clrBondSat vBulk vLiv := by
  unfold clrBondSat
  have hpos : 0 < vLiv / vBulk := div_pos_of_neg_of_neg hneg hvb
  have hdiv : vFrz / vBulk < vLiv / vBulk := by
    have h1 : vFrz / vBulk = (-vFrz) / (-vBulk) := by field_simp [ne_of_lt hvb]
    have h2 : vLiv / vBulk = (-vLiv) / (-vBulk) := by field_simp [ne_of_lt hvb]
    rw [h1, h2]
    exact div_lt_div_of_pos_right (by linarith) (by linarith)
  rw [max_eq_right (le_of_lt hpos)]
  exact max_lt hpos hdiv

/-- Independent-partner union satisfaction `I_a = 1 - ∏_{b ∈ S} (1 - h_b)`. -/
noncomputable def partnerUnion {ι : Type*} (S : Finset ι) (h : ι → ℝ) : ℝ :=
  1 - ∏ b ∈ S, (1 - h b)

theorem partnerUnion_nonneg {ι : Type*} (S : Finset ι) (h : ι → ℝ)
    (h0 : ∀ b ∈ S, 0 ≤ h b) (h1 : ∀ b ∈ S, h b ≤ 1) :
    0 ≤ partnerUnion S h := by
  unfold partnerUnion
  have hprod : ∏ b ∈ S, (1 - h b) ≤ 1 := by
    refine Finset.prod_le_one ?_ ?_
    · intro b hb; linarith [h1 b hb]
    · intro b hb; linarith [h0 b hb]
  linarith

theorem partnerUnion_le_one {ι : Type*} (S : Finset ι) (h : ι → ℝ)
    (h1 : ∀ b ∈ S, h b ≤ 1) :
    partnerUnion S h ≤ 1 := by
  unfold partnerUnion
  have hprod : 0 ≤ ∏ b ∈ S, (1 - h b) :=
    Finset.prod_nonneg fun b hb => by linarith [h1 b hb]
  linarith

theorem partnerUnion_eq_zero_of_all_zero {ι : Type*} (S : Finset ι) (h : ι → ℝ)
    (hz : ∀ b ∈ S, h b = 0) :
    partnerUnion S h = 0 := by
  unfold partnerUnion
  have hprod : ∏ b ∈ S, (1 - h b) = 1 := by
    refine Finset.prod_eq_one ?_
    intro b hb
    rw [hz b hb, sub_zero]
  linarith

theorem partnerUnion_eq_one_of_exists_one {ι : Type*} (S : Finset ι) (h : ι → ℝ)
    {b0 : ι} (hb0 : b0 ∈ S) (hval : h b0 = 1) :
    partnerUnion S h = 1 := by
  unfold partnerUnion
  have hprod : ∏ b ∈ S, (1 - h b) = 0 :=
    Finset.prod_eq_zero hb0 (by rw [hval, sub_self])
  linarith

theorem partnerUnion_mono {ι : Type*} (S : Finset ι) (h1 h2 : ι → ℝ)
    (h2_le : ∀ b ∈ S, h2 b ≤ 1) (hle : ∀ b ∈ S, h1 b ≤ h2 b) :
    partnerUnion S h1 ≤ partnerUnion S h2 := by
  unfold partnerUnion
  have hprod : ∏ b ∈ S, (1 - h2 b) ≤ ∏ b ∈ S, (1 - h1 b) := by
    refine Finset.prod_le_prod ?_ ?_
    · intro b hb; linarith [h2_le b hb]
    · intro b hb; linarith [hle b hb]
  linarith

theorem partnerUnion_living_ge_frozen {ι : Type*} (S : Finset ι)
    (vBulk : ℝ) (vLiv vFrz : ι → ℝ)
    (hvb : vBulk < 0)
    (hmin : ∀ b ∈ S, vBulk ≤ vLiv b)
    (hle : ∀ b ∈ S, vLiv b ≤ vFrz b) :
    partnerUnion S (fun b => clrBondSat vBulk (vFrz b)) ≤
    partnerUnion S (fun b => clrBondSat vBulk (vLiv b)) := by
  refine partnerUnion_mono S _ _ ?_ ?_
  · intro b hb; exact clrBondSat_le_one hvb (hmin b hb)
  · intro b hb; exact clrBondSat_living_ge_frozen hvb (hle b hb)

/-! ## 3. Unified Internally Compensated Signed Transfer Energy & `LP095` Conjunction -/

/-- Unified zero-parameter per-atom transfer energy with internal H-bond / salt-bridge compensation `I`:
    - Apolar (`σ ≥ 0`): `σ * A_folded`
    - Polar (`σ < 0`): `σ * (A_folded + I * max(0, A_self - A_folded))`. -/
noncomputable def compAtomEnergy (σ Af As I : ℝ) : ℝ :=
  if 0 ≤ σ then σ * Af else σ * (Af + I * max 0 (As - Af))

theorem compAtomEnergy_apolar {σ Af As I : ℝ} (hσ : 0 ≤ σ) :
    compAtomEnergy σ Af As I = σ * Af := by
  unfold compAtomEnergy
  rw [if_pos hσ]

theorem compAtomEnergy_polar_uncomp {σ Af As : ℝ} (hσ : σ < 0) :
    compAtomEnergy σ Af As 0 = σ * Af := by
  unfold compAtomEnergy
  rw [if_neg (not_le.mpr hσ), zero_mul, add_zero]

theorem compAtomEnergy_polar_fullComp {σ Af As : ℝ} (hσ : σ < 0) (hle : Af ≤ As) :
    compAtomEnergy σ Af As 1 = σ * As := by
  unfold compAtomEnergy
  rw [if_neg (not_le.mpr hσ), max_eq_right (by linarith)]
  ring

theorem compAtomEnergy_exposed_eq_ref (σ As I : ℝ) :
    compAtomEnergy σ As As I = σ * As := by
  unfold compAtomEnergy
  split_ifs
  · rfl
  · simp

/-- Exact thermodynamic folding desolvation penalty relative to the fully exposed state `σ * A_self`:
    `E_comp(σ, A_f, A_s, I) - σ * A_s = (-σ) * (1 - I) * (A_s - A_f)`. -/
theorem compAtomEnergy_polar_foldDelta {σ Af As I : ℝ} (hσ : σ < 0) (hle : Af ≤ As) :
    compAtomEnergy σ Af As I - σ * As = (-σ) * (1 - I) * (As - Af) := by
  unfold compAtomEnergy
  rw [if_neg (not_le.mpr hσ), max_eq_right (by linarith)]
  ring

theorem compAtomEnergy_polar_foldDelta_nonneg {σ Af As I : ℝ}
    (hσ : σ < 0) (hle : Af ≤ As) (hI : I ≤ 1) :
    0 ≤ compAtomEnergy σ Af As I - σ * As := by
  rw [compAtomEnergy_polar_foldDelta hσ hle]
  exact mul_nonneg (mul_nonneg (by linarith) (by linarith)) (by linarith)

/-- Monotonicity in internal satisfaction: forming or strengthening an internal H-bond or
    salt bridge (`I1 ≤ I2`) always lowers or preserves polar transfer energy. -/
theorem compAtomEnergy_antitone_I {σ Af As I1 I2 : ℝ}
    (hσ : σ < 0) (hle : Af ≤ As) (hI : I1 ≤ I2) :
    compAtomEnergy σ Af As I2 ≤ compAtomEnergy σ Af As I1 := by
  simp only [compAtomEnergy, if_neg (not_le.mpr hσ), max_eq_right (sub_nonneg.mpr hle)]
  have hprod : I1 * (As - Af) ≤ I2 * (As - Af) :=
    mul_le_mul_of_nonneg_right hI (sub_nonneg.mpr hle)
  nlinarith

/-- Living `CliffordCLR` internal H-bonds always yield lower or equal polar desolvation
    energy than frozen static H-bonds (`dK/dt = 0`). -/
theorem compAtomEnergy_living_le_frozen {ι : Type*} (S : Finset ι)
    {σ Af As vBulk : ℝ} (vLiv vFrz : ι → ℝ)
    (hσ : σ < 0) (hleA : Af ≤ As) (hvb : vBulk < 0)
    (hmin : ∀ b ∈ S, vBulk ≤ vLiv b) (hleV : ∀ b ∈ S, vLiv b ≤ vFrz b) :
    compAtomEnergy σ Af As (partnerUnion S (fun b => clrBondSat vBulk (vLiv b))) ≤
    compAtomEnergy σ Af As (partnerUnion S (fun b => clrBondSat vBulk (vFrz b))) := by
  exact compAtomEnergy_antitone_I hσ hleA (partnerUnion_living_ge_frozen S vBulk vLiv vFrz hvb hmin hleV)

/-- End-to-end conjunction chaining Stage A.8's living `CliffordCLR` H-bond resilience
    directly onto locked Foundation `LP095` (`livingDielectricEnergy_softening_excess`). -/
theorem stageA8_foundation_conjunction {ι : Type*} [Fintype ι]
    (r uStar : ℝ) (hr : 4 < r) (hu : 0 < uStar)
    (w s : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hs : ∀ i, 0 ≤ s i)
    (vBulk vLiv vFrz : ℝ) (hvb : vBulk < 0) (hle : vLiv ≤ vFrz) :
    0 ≤ frozenDielectricEnergy r uStar w s - livingEquilDielectricEnergy r uStar w s ∧
    clrBondSat vBulk vFrz ≤ clrBondSat vBulk vLiv :=
  ⟨(livingDielectricEnergy_softening_excess hr hu w s hw hs).2,
   clrBondSat_living_ge_frozen hvb hle⟩

end MaxwellSourcePolarCompensatedTransfer

#print axioms MaxwellSourcePolarCompensatedTransfer.maxwellStressWeight_nonneg
#print axioms MaxwellSourcePolarCompensatedTransfer.maxwellStressWeight_scale_invariant
#print axioms MaxwellSourcePolarCompensatedTransfer.tesseraEnergy_sum_eq
#print axioms MaxwellSourcePolarCompensatedTransfer.tesseraEnergy_nonpos
#print axioms MaxwellSourcePolarCompensatedTransfer.fieldShare_nonneg
#print axioms MaxwellSourcePolarCompensatedTransfer.fieldShare_le_one
#print axioms MaxwellSourcePolarCompensatedTransfer.fieldShare_sum_eq_one
#print axioms MaxwellSourcePolarCompensatedTransfer.fieldShare_scale_invariant
#print axioms MaxwellSourcePolarCompensatedTransfer.soluteSourceElec_sum_eq
#print axioms MaxwellSourcePolarCompensatedTransfer.soluteSourceElec_nonpos
#print axioms MaxwellSourcePolarCompensatedTransfer.soluteSourceElec_zero_of_zero_field
#print axioms MaxwellSourcePolarCompensatedTransfer.areaWeightedMean_sum_eq
#print axioms MaxwellSourcePolarCompensatedTransfer.areaWeightedMean_pos_iff
#print axioms MaxwellSourcePolarCompensatedTransfer.boltzmannConjugate_identity
#print axioms MaxwellSourcePolarCompensatedTransfer.orbitSigmaArea_sum_eq
#print axioms MaxwellSourcePolarCompensatedTransfer.orbitMeanDeltaG_sum_eq
#print axioms MaxwellSourcePolarCompensatedTransfer.cosineSwitch_eq_one_of_le
#print axioms MaxwellSourcePolarCompensatedTransfer.cosineSwitch_eq_zero_of_ge
#print axioms MaxwellSourcePolarCompensatedTransfer.cosineSwitch_mem_Icc
#print axioms MaxwellSourcePolarCompensatedTransfer.cosineSwitch_antitone
#print axioms MaxwellSourcePolarCompensatedTransfer.sCrit_exact
#print axioms MaxwellSourcePolarCompensatedTransfer.uCrit_cos_eq
#print axioms MaxwellSourcePolarCompensatedTransfer.clrBondSat_nonneg
#print axioms MaxwellSourcePolarCompensatedTransfer.clrBondSat_le_one
#print axioms MaxwellSourcePolarCompensatedTransfer.clrBondSat_eq_zero_of_nonneg
#print axioms MaxwellSourcePolarCompensatedTransfer.clrBondSat_eq_one_at_bulk
#print axioms MaxwellSourcePolarCompensatedTransfer.clrBondSat_living_ge_frozen
#print axioms MaxwellSourcePolarCompensatedTransfer.clrBondSat_living_gt_frozen
#print axioms MaxwellSourcePolarCompensatedTransfer.partnerUnion_nonneg
#print axioms MaxwellSourcePolarCompensatedTransfer.partnerUnion_le_one
#print axioms MaxwellSourcePolarCompensatedTransfer.partnerUnion_eq_zero_of_all_zero
#print axioms MaxwellSourcePolarCompensatedTransfer.partnerUnion_eq_one_of_exists_one
#print axioms MaxwellSourcePolarCompensatedTransfer.partnerUnion_mono
#print axioms MaxwellSourcePolarCompensatedTransfer.partnerUnion_living_ge_frozen
#print axioms MaxwellSourcePolarCompensatedTransfer.compAtomEnergy_apolar
#print axioms MaxwellSourcePolarCompensatedTransfer.compAtomEnergy_polar_uncomp
#print axioms MaxwellSourcePolarCompensatedTransfer.compAtomEnergy_polar_fullComp
#print axioms MaxwellSourcePolarCompensatedTransfer.compAtomEnergy_exposed_eq_ref
#print axioms MaxwellSourcePolarCompensatedTransfer.compAtomEnergy_polar_foldDelta
#print axioms MaxwellSourcePolarCompensatedTransfer.compAtomEnergy_polar_foldDelta_nonneg
#print axioms MaxwellSourcePolarCompensatedTransfer.compAtomEnergy_antitone_I
#print axioms MaxwellSourcePolarCompensatedTransfer.compAtomEnergy_living_le_frozen
#print axioms MaxwellSourcePolarCompensatedTransfer.stageA8_foundation_conjunction

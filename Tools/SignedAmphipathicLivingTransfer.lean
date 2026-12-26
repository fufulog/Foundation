import Mathlib
import Foundation.Rung2_Matter_3D.LivingStiefelManifoldPeriodicTableAndCouplingAtlas

/-!
# Rung 31 Stage A.7 — Living Curved-Interface CliffordCLR, Signed Per-Atom Amphipathic Transfer & Disulfide Chemistry Proofs

Chains directly onto locked Foundation `LP095` (`LivingStiefelManifoldPeriodicTableAndCouplingAtlas`).
Certifies the exact zero-parameter mathematical laws introduced in Stage A.7:
  1. **Living Curved-Interface `CliffordCLR` Water Cavity Physics:**
     - Exact clamped spherical-cap solid-angle blocking `fBlock rOO R = (1/2) * max 0 (1 - rOO / (2 R))`
       and local coordination `cLocal cBulk rOO R = cBulk * (1 - (1/2) * fBlock rOO R)`:
       exact sub-molecular zero clamping (`fBlock_eq_zero_of_le_half`), bounds, strict
       monotonicity/antitonicity for `rOO / 2 < R1 < R2`, and exact Lum–Chandler–Weeks bifurcation
       `cLocal_lcw_crossover_iff`: `cLocal (5/6) rOO R ≤ 2/3 ↔ (5/2) * rOO ≤ R` for all `R > 0`.
     - Exact single-sphere Minkowski mean curvature radius `A_sphere / H_sphere = R`.
     - Exact conditional variational `CliffordCLR` tension theorems (conditional on potential values
       `vLiv`, `vFrz`, `vLoc` verified numerically by Blocks 1–2):
       `gammaLiving_lt_gammaFrozen` (`γ_w^{living}(R) < γ_w^{frozen}(R)` whenever `vLiv < vFrz`),
       `gammaLiving_eq_planar_of_zero_eq` (`γ = γ_CP` when `vLoc = 0`),
       `gammaLiving_lt_planar_of_neg_v` (`γ < γ_CP` when `vLoc < 0`),
       and `waterCavWork_living_lt_frozen` (`W_cav^{living} < W_cav^{frozen}`).
  2. **Exact Per-Atom Amphipathic Decomposition, Hydrogen Folding & Symmetry-Orbit Averaging:**
     - `hydrogenFold_sum_eq`: folding every hydrogen's energy to its unique parent heavy atom
       conserves total molecular transfer free energy identically (`Finset.sum_fiberwise`).
     - `perAtomDensity_sum_eq`: exact conservation `∑_h σ_h * A_h = ∑_h dG_h` for `A_h > 0`.
     - `orbitAvgDensity_sum_eq` & `orbitAvgDensity_relabel_invariant`: averaging `σ` over chemically
       equivalent symmetry orbits (`CD1↔CD2`, `CE1↔CE2`, `OD1↔OD2`, `NH1↔NH2`, `CSS` halves)
       conserves total energy identically and is invariant under arbitrary orbit relabelings.
     - `signed_density_pos_neg_split`, `apolarEnergy_nonneg`, `apolarEnergy_le_unfolded`,
       `signedEnergy_decomp_burial`: exact positive/negative split preventing double-counting in
       Phase 5 and exact exposed-area vs burial-fraction decomposition.
  3. **Geometric Disulfide Symmetry & Half-Cystine Conservation:**
     - `disulfidePair_symm`, `disulfidePair_isometry_invariant`, `halfCystine_conservation`,
       `css_intensive_density_invariant`.
  4. **Within-Residue Amphipathic Contrast & Upstream `LP095` Conjunction:**
     - `withinResidue_amphipathic_gain` and `stageA7_foundation_conjunction`.
-/

namespace SignedAmphipathicLivingTransfer

open Real Finset

open Foundation.Rung2.LivingStiefelManifoldPeriodicTableAndCouplingAtlas
  (frozenDielectricEnergy livingEquilDielectricEnergy livingDielectricEnergy_softening_excess)

/-! ## 1. Living Curved-Interface `CliffordCLR` Cavity Physics -/

/-- Exact clamped solid-angle H-bond blocking fraction `f_block(R) = (1/2) * max(0, 1 - r_OO / (2 R))`. -/
noncomputable def fBlock (rOO R : ℝ) : ℝ :=
  (1 / 2 : ℝ) * max 0 (1 - rOO / (2 * R))

/-- Exact local coordination support `c_loc(R) = c_bulk * (1 - (1/2) * f_block(R))`. -/
noncomputable def cLocal (cBulk rOO R : ℝ) : ℝ :=
  cBulk * (1 - (1 / 2 : ℝ) * fBlock rOO R)

/-- Exact `CliffordCLR` effective potential `V(K, c, r) = K^2 / r - c * logI0(K)` for any abstract `logI0`. -/
noncomputable def clrPotential (logI0 : ℝ → ℝ) (K c r : ℝ) : ℝ :=
  K ^ 2 / r - c * logI0 K

/-- Exact curved-interface water tension ratio scaled to planar `γ_CP`. -/
noncomputable def gammaCLR (gammaCP vBulk vLoc : ℝ) : ℝ :=
  gammaCP * ((vLoc - vBulk) / (-vBulk))

/-- Exact 3-term morphometric water cavity work `c_0 χ + c_1 H + γ A`. -/
noncomputable def waterCavWork (c0 c1 gamma chi H A : ℝ) : ℝ :=
  c0 * chi + c1 * H + gamma * A

theorem fBlock_eq_zero_of_le_half {rOO R : ℝ} (hRpos : 0 < R) (hR : R ≤ rOO / 2) :
    fBlock rOO R = 0 := by
  unfold fBlock
  have h2R : 0 < 2 * R := by linarith
  have hge : 1 ≤ rOO / (2 * R) := (one_le_div h2R).2 (by linarith)
  have hle : 1 - rOO / (2 * R) ≤ 0 := by linarith
  rw [max_eq_left hle, mul_zero]

theorem fBlock_pos {rOO R : ℝ} (hr : 0 < rOO) (hR : rOO / 2 < R) :
    0 < fBlock rOO R := by
  unfold fBlock
  have h2R : 0 < 2 * R := by linarith
  have hlt : rOO / (2 * R) < 1 := (div_lt_one h2R).2 (by linarith)
  have hpos : 0 < 1 - rOO / (2 * R) := by linarith
  rw [max_eq_right (le_of_lt hpos)]
  linarith

theorem fBlock_lt_half {rOO R : ℝ} (hr : 0 < rOO) (hR : 0 < R) :
    fBlock rOO R < 1 / 2 := by
  unfold fBlock
  have hpos : 0 < rOO / (2 * R) := div_pos hr (by linarith)
  have hmax : max (0 : ℝ) (1 - rOO / (2 * R)) < 1 := max_lt (by norm_num) (by linarith)
  linarith

theorem fBlock_strictMono {rOO R1 R2 : ℝ} (hr : 0 < rOO) (h1 : rOO / 2 < R1) (h12 : R1 < R2) :
    fBlock rOO R1 < fBlock rOO R2 := by
  unfold fBlock
  have h21 : 0 < 2 * R1 := by linarith
  have h22 : 2 * R1 < 2 * R2 := by linarith
  have hlt1 : rOO / (2 * R1) < 1 := (div_lt_one h21).2 (by linarith)
  have hdiv : rOO / (2 * R2) < rOO / (2 * R1) := div_lt_div_of_pos_left hr h21 h22
  have hp1 : 0 ≤ 1 - rOO / (2 * R1) := by linarith
  have hp2 : 0 ≤ 1 - rOO / (2 * R2) := by linarith
  rw [max_eq_right hp1, max_eq_right hp2]
  linarith

theorem cLocal_gt_surf {cBulk rOO R : ℝ} (hc : 0 < cBulk) (hr : 0 < rOO) (hR : 0 < R) :
    (3 / 4 : ℝ) * cBulk < cLocal cBulk rOO R := by
  unfold cLocal
  have hfb := fBlock_lt_half hr hR
  nlinarith

theorem cLocal_lt_bulk {cBulk rOO R : ℝ} (hc : 0 < cBulk) (hr : 0 < rOO) (hR : rOO / 2 < R) :
    cLocal cBulk rOO R < cBulk := by
  unfold cLocal
  have hfb := fBlock_pos hr hR
  nlinarith

theorem cLocal_strictAnti {cBulk rOO R1 R2 : ℝ}
    (hc : 0 < cBulk) (hr : 0 < rOO) (h1 : rOO / 2 < R1) (h12 : R1 < R2) :
    cLocal cBulk rOO R2 < cLocal cBulk rOO R1 := by
  unfold cLocal
  have hfb := fBlock_strictMono hr h1 h12
  nlinarith

/-- Exact Lum–Chandler–Weeks critical bifurcation radius `R_crit = (5/2) * r_OO` for `c_bulk = 5/6, c_crit = 2/3`
    (valid for ALL `R > 0`, including the clamped regime `R ≤ r_OO / 2`). -/
theorem cLocal_lcw_crossover_iff {rOO R : ℝ} (_hr : 0 < rOO) (hR : 0 < R) :
    cLocal (5 / 6 : ℝ) rOO R ≤ (2 / 3 : ℝ) ↔ (5 / 2 : ℝ) * rOO ≤ R := by
  unfold cLocal fBlock
  have h2R : 0 < 2 * R := by linarith
  constructor
  · intro h
    have hm : (4 / 5 : ℝ) ≤ max (0 : ℝ) (1 - rOO / (2 * R)) := by linarith
    have h1 : (4 / 5 : ℝ) ≤ 1 - rOO / (2 * R) := by
      rcases le_total (0 : ℝ) (1 - rOO / (2 * R)) with hle | hge
      · rwa [max_eq_right hle] at hm
      · rw [max_eq_left hge] at hm; linarith
    have h2 : rOO / (2 * R) ≤ 1 / 5 := by linarith
    have h3 : rOO ≤ (1 / 5 : ℝ) * (2 * R) := (div_le_iff₀ h2R).1 h2
    linarith
  · intro h
    have h1 : rOO ≤ (1 / 5 : ℝ) * (2 * R) := by linarith
    have h2 : rOO / (2 * R) ≤ 1 / 5 := (div_le_iff₀ h2R).2 h1
    have hp : (0 : ℝ) ≤ 1 - rOO / (2 * R) := by linarith
    rw [max_eq_right hp]
    linarith

/-- Exact single-sphere Minkowski mean curvature radius `A / H = (4π R^2) / (4π R) = R`. -/
theorem sphere_minkowski_rEff {R : ℝ} (hR : 0 < R) :
    (4 * Real.pi * R ^ 2) / (4 * Real.pi * R) = R := by
  have hpi : Real.pi ≠ 0 := ne_of_gt Real.pi_pos
  have hRne : R ≠ 0 := ne_of_gt hR
  field_simp [hpi, hRne]

theorem clrPotential_zero {logI0 : ℝ → ℝ} (h0 : logI0 0 = 0) (c r : ℝ) :
    clrPotential logI0 0 c r = 0 := by
  unfold clrPotential
  simp [h0]

theorem clrPotential_strictAnti_c {logI0 : ℝ → ℝ} {K c1 c2 r : ℝ}
    (hlog : 0 < logI0 K) (hc : c1 < c2) :
    clrPotential logI0 K c2 r < clrPotential logI0 K c1 r := by
  unfold clrPotential
  nlinarith

theorem gammaCLR_nonneg_of_min {gammaCP vBulk vLoc : ℝ}
    (hg : 0 < gammaCP) (hvb : vBulk < 0) (hmin : vBulk ≤ vLoc) :
    0 ≤ gammaCLR gammaCP vBulk vLoc := by
  unfold gammaCLR
  have hden : 0 < -vBulk := by linarith
  have hnum : 0 ≤ vLoc - vBulk := by linarith
  exact mul_nonneg (le_of_lt hg) (div_nonneg hnum (le_of_lt hden))

/-- Conditional variational dominance: if `vLiv < vFrz` (`K_eq` strictly lowers `V_CLR` below `K_bulk`),
    then `γ_w^{living}(R) < γ_w^{frozen}(R)`. -/
theorem gammaLiving_lt_gammaFrozen {gammaCP vBulk vLiv vFrz : ℝ}
    (hg : 0 < gammaCP) (hvb : vBulk < 0) (hlt : vLiv < vFrz) :
    gammaCLR gammaCP vBulk vLiv < gammaCLR gammaCP vBulk vFrz := by
  unfold gammaCLR
  have hden : 0 < -vBulk := by linarith
  have hdiv : (vLiv - vBulk) / (-vBulk) < (vFrz - vBulk) / (-vBulk) :=
    div_lt_div_of_pos_right (by linarith) hden
  exact mul_lt_mul_of_pos_left hdiv hg

/-- Conditional planar-wall recovery: whenever the local potential vanishes (`vLoc = 0`,
    which occurs numerically when `K_eq(c_loc) = 0` for `R ≥ R_crit`), `γ_w^{living} = γ_CP`. -/
theorem gammaLiving_eq_planar_of_zero_eq {gammaCP vBulk : ℝ} (hvb : vBulk < 0) :
    gammaCLR gammaCP vBulk 0 = gammaCP := by
  unfold gammaCLR
  have hne : -vBulk ≠ 0 := ne_of_gt (by linarith)
  have h1 : (0 - vBulk) / (-vBulk) = 1 := by
    rw [zero_sub]
    exact div_self hne
  rw [h1, mul_one]

/-- Conditional curvature softening: whenever the local potential is strictly negative (`vLoc < 0`,
    which occurs numerically for `K_eq(c_loc) > 0` below `R_crit`), `γ_w^{living} < γ_CP`. -/
theorem gammaLiving_lt_planar_of_neg_v {gammaCP vBulk vLoc : ℝ}
    (hg : 0 < gammaCP) (hvb : vBulk < 0) (hv : vLoc < 0) :
    gammaCLR gammaCP vBulk vLoc < gammaCP := by
  have h := gammaLiving_lt_gammaFrozen hg hvb hv
  rwa [gammaLiving_eq_planar_of_zero_eq hvb] at h

/-- Strict cavity-work dominance: living curved-interface `CliffordCLR` strictly lowers `W_cav`
    below the frozen static lattice for every cavity with positive surface area `A > 0`. -/
theorem waterCavWork_living_lt_frozen {c0 c1 gammaCP vBulk vLiv vFrz chi H A : ℝ}
    (hg : 0 < gammaCP) (hvb : vBulk < 0) (hlt : vLiv < vFrz) (hA : 0 < A) :
    waterCavWork c0 c1 (gammaCLR gammaCP vBulk vLiv) chi H A <
    waterCavWork c0 c1 (gammaCLR gammaCP vBulk vFrz) chi H A := by
  unfold waterCavWork
  have hglt := gammaLiving_lt_gammaFrozen hg hvb hlt
  nlinarith

/-! ## 2. Exact Per-Atom Amphipathic Conservation, Hydrogen Folding & Symmetry Orbits -/

/-- Exact conservation of molecular transfer free energy when folding every atom `i` (including H)
    into its parent heavy atom `parent i ∈ heavy`. -/
theorem hydrogenFold_sum_eq {ι κ : Type*} [DecidableEq κ]
    (atoms : Finset ι) (heavy : Finset κ) (parent : ι → κ) (dG : ι → ℝ)
    (hmap : ∀ i ∈ atoms, parent i ∈ heavy) :
    ∑ h ∈ heavy, (∑ i ∈ atoms.filter (fun x => parent x = h), dG i) = ∑ i ∈ atoms, dG i := by
  exact Finset.sum_fiberwise_of_maps_to hmap dG

/-- Per-atom surface transfer density `σ_h = dG_h / A_h`. -/
noncomputable def atomDensity (dG A : ℝ) : ℝ :=
  dG / A

/-- Exact conservation: integrating `σ_h * A_h` over heavy atoms recovers total `∑ dG_h` identically. -/
theorem perAtomDensity_sum_eq {κ : Type*} (heavy : Finset κ) (dG A : κ → ℝ)
    (hA : ∀ h ∈ heavy, 0 < A h) :
    ∑ h ∈ heavy, atomDensity (dG h) (A h) * A h = ∑ h ∈ heavy, dG h := by
  refine Finset.sum_congr rfl ?_
  intro h hh
  unfold atomDensity
  exact div_mul_cancel₀ (dG h) (ne_of_gt (hA h hh))

/-- Area-weighted symmetry-orbit average density `σ_G = (∑_{a∈G} dG_a) / (∑_{a∈G} A_a)`. -/
noncomputable def orbitAvgDensity {κ : Type*} (orbit : Finset κ) (dG A : κ → ℝ) : ℝ :=
  (∑ a ∈ orbit, dG a) / (∑ a ∈ orbit, A a)

/-- Exact energy conservation under chemically equivalent symmetry-orbit averaging. -/
theorem orbitAvgDensity_sum_eq {κ : Type*} (orbit : Finset κ) (dG A : κ → ℝ)
    (hA : 0 < ∑ a ∈ orbit, A a) :
    ∑ a ∈ orbit, orbitAvgDensity orbit dG A * A a = ∑ a ∈ orbit, dG a := by
  rw [← Finset.mul_sum]
  unfold orbitAvgDensity
  exact div_mul_cancel₀ _ (ne_of_gt hA)

/-- Exact invariance of symmetry-orbit average density under any permutation `e` fixing the orbit. -/
theorem orbitAvgDensity_relabel_invariant {κ : Type*} [DecidableEq κ]
    (orbit : Finset κ) (e : Equiv.Perm κ) (dG A : κ → ℝ)
    (hinv : ∀ a, e a ∈ orbit ↔ a ∈ orbit) :
    orbitAvgDensity orbit (fun a => dG (e a)) (fun a => A (e a)) =
    orbitAvgDensity orbit dG A := by
  unfold orbitAvgDensity
  have h1 : ∑ a ∈ orbit, dG (e a) = ∑ a ∈ orbit, dG a := by
    refine Finset.sum_nbij e ?_ ?_ ?_ ?_
    · intro a ha; exact (hinv a).2 ha
    · intro a1 _ a2 _ h; exact e.injective h
    · intro b hb
      refine ⟨e.symm b, ?_, e.apply_symm_apply b⟩
      exact (hinv (e.symm b)).1 (by simpa using hb)
    · intro a _; rfl
  have h2 : ∑ a ∈ orbit, A (e a) = ∑ a ∈ orbit, A a := by
    refine Finset.sum_nbij e ?_ ?_ ?_ ?_
    · intro a ha; exact (hinv a).2 ha
    · intro a1 _ a2 _ h; exact e.injective h
    · intro b hb
      refine ⟨e.symm b, ?_, e.apply_symm_apply b⟩
      exact (hinv (e.symm b)).1 (by simpa using hb)
    · intro a _; rfl
  rw [h1, h2]

/-- Exact apolar / polar Jordan decomposition `σ = σ^+ - σ^-` with `σ^+ ≥ 0, σ^- ≥ 0, σ^+ σ^- = 0`. -/
theorem signed_density_pos_neg_split (σ : ℝ) :
    σ = max 0 σ - max 0 (-σ) ∧ 0 ≤ max 0 σ ∧ 0 ≤ max 0 (-σ) ∧ max 0 σ * max 0 (-σ) = 0 := by
  by_cases h : 0 ≤ σ
  · have h1 : max 0 σ = σ := max_eq_right h
    have h2 : max 0 (-σ) = 0 := max_eq_left (by linarith)
    refine ⟨by linarith, by linarith, by linarith, by rw [h1, h2, mul_zero]⟩
  · push Not at h
    have h1 : max 0 σ = 0 := max_eq_left (le_of_lt h)
    have h2 : max 0 (-σ) = -σ := max_eq_right (by linarith)
    refine ⟨by linarith, by linarith, by linarith, by rw [h1, h2, zero_mul]⟩

/-- Apolar-only exposed surface energy `∑_a max(0, σ_a) * A_exp(a)`. -/
noncomputable def apolarExposedEnergy {ι : Type*} (S : Finset ι) (σ Aexp : ι → ℝ) : ℝ :=
  ∑ a ∈ S, max 0 (σ a) * Aexp a

/-- Full signed exposed surface energy `∑_a σ_a * A_exp(a)`. -/
noncomputable def signedExposedEnergy {ι : Type*} (S : Finset ι) (σ Aexp : ι → ℝ) : ℝ :=
  ∑ a ∈ S, σ a * Aexp a

theorem apolarEnergy_nonneg {ι : Type*} (S : Finset ι) (σ Aexp : ι → ℝ)
    (hA : ∀ a ∈ S, 0 ≤ Aexp a) :
    0 ≤ apolarExposedEnergy S σ Aexp := by
  unfold apolarExposedEnergy
  exact Finset.sum_nonneg fun a ha => mul_nonneg (le_max_left 0 (σ a)) (hA a ha)

theorem apolarEnergy_le_unfolded {ι : Type*} (S : Finset ι) (σ Aexp Aself : ι → ℝ)
    (hle : ∀ a ∈ S, Aexp a ≤ Aself a) :
    apolarExposedEnergy S σ Aexp ≤ apolarExposedEnergy S σ Aself := by
  unfold apolarExposedEnergy
  exact Finset.sum_le_sum fun a ha =>
    mul_le_mul_of_nonneg_left (hle a ha) (le_max_left 0 (σ a))

/-- Exact decomposition of signed transfer energy into unfolded baseline minus burial-weighted transfer. -/
theorem signedEnergy_decomp_burial {ι : Type*} (S : Finset ι) (σ Aexp Aself : ι → ℝ)
    (hA : ∀ a ∈ S, Aself a ≠ 0) :
    signedExposedEnergy S σ Aexp =
      signedExposedEnergy S σ Aself -
      ∑ a ∈ S, (σ a * Aself a) * (1 - Aexp a / Aself a) := by
  unfold signedExposedEnergy
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl ?_
  intro a ha
  have hne := hA a ha
  field_simp [hne]
  ring

/-! ## 3. Geometric Disulfide Symmetry & Half-Cystine Conservation -/

/-- Purely geometric disulfide predicate `dist x y < dCut` (zero `SSBOND` header peeking). -/
def isDisulfidePair {α : Type*} [PseudoMetricSpace α] (dCut : ℝ) (x y : α) : Prop :=
  dist x y < dCut

theorem disulfidePair_symm {α : Type*} [PseudoMetricSpace α] {dCut : ℝ} {x y : α} :
    isDisulfidePair dCut x y ↔ isDisulfidePair dCut y x := by
  unfold isDisulfidePair
  rw [dist_comm]

theorem disulfidePair_isometry_invariant {α : Type*} [PseudoMetricSpace α]
    (T : α ≃ᵢ α) {dCut : ℝ} {x y : α} :
    isDisulfidePair dCut (T x) (T y) ↔ isDisulfidePair dCut x y := by
  unfold isDisulfidePair
  rw [T.dist_eq]

/-- Exact half-cystine conservation for `C_2`-symmetric dimethyl disulfide `CSS`. -/
theorem halfCystine_conservation {dGC1 dGC2 dGS1 dGS2 AC AS : ℝ}
    (hAC : 0 < AC) (hAS : 0 < AS) :
    ((dGC1 + dGC2) / (AC + AC)) * AC + ((dGS1 + dGS2) / (AS + AS)) * AS =
      (dGC1 + dGC2 + dGS1 + dGS2) / 2 := by
  have hACne : AC ≠ 0 := ne_of_gt hAC
  have hASne : AS ≠ 0 := ne_of_gt hAS
  field_simp [hACne, hASne]
  ring

/-- Intensive residue surface transfer density of `CSS` is invariant to halving to one half-cystine. -/
theorem css_intensive_density_invariant {dGCSS ACSS : ℝ} (hA : 0 < ACSS) :
    (dGCSS / 2) / (ACSS / 2) = dGCSS / ACSS := by
  have hAne : ACSS ≠ 0 := ne_of_gt hA
  field_simp [hAne]

/-! ## 4. Within-Residue Amphipathic Burial Advantage & Upstream `LP095` Conjunction -/

/-- If a residue splits into an apolar part (`W_ap > 0`, burial `b_ap`) and a polar part
    (`W_pol < 0`, burial `b_pol`) with `b_pol < b_ap`, the exact per-atom burial gain
    `W_ap * b_ap + W_pol * b_pol` strictly exceeds the area-averaged uniform-burial value
    `(W_ap + W_pol) * b_bar` for any weighted average `b_bar` strictly between `b_pol` and `b_ap`. -/
theorem withinResidue_amphipathic_gain {Wap Wpol bAp bPol bBar : ℝ}
    (hWap : 0 < Wap) (hWpol : Wpol < 0) (hb1 : bPol < bBar) (hb2 : bBar < bAp) :
    (Wap + Wpol) * bBar < Wap * bAp + Wpol * bPol := by
  have h1 : 0 < Wap * (bAp - bBar) := mul_pos hWap (by linarith)
  have h2 : 0 < (-Wpol) * (bBar - bPol) := mul_pos (by linarith) (by linarith)
  linarith

/-- Upstream conjunction tying Stage A.7 directly to locked Foundation `LP095`. -/
theorem stageA7_foundation_conjunction {ι : Type*} [Fintype ι]
    (r uStar : ℝ) (hr : 4 < r) (hu : 0 < uStar)
    (w s : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hs : ∀ i, 0 ≤ s i)
    (gammaCP vBulk vLiv vFrz : ℝ) (hg : 0 < gammaCP) (hvb : vBulk < 0) (hlt : vLiv < vFrz) :
    0 ≤ frozenDielectricEnergy r uStar w s - livingEquilDielectricEnergy r uStar w s ∧
    gammaCLR gammaCP vBulk vLiv < gammaCLR gammaCP vBulk vFrz :=
  ⟨(livingDielectricEnergy_softening_excess hr hu w s hw hs).2,
   gammaLiving_lt_gammaFrozen hg hvb hlt⟩

end SignedAmphipathicLivingTransfer

#print axioms SignedAmphipathicLivingTransfer.fBlock_eq_zero_of_le_half
#print axioms SignedAmphipathicLivingTransfer.fBlock_pos
#print axioms SignedAmphipathicLivingTransfer.fBlock_lt_half
#print axioms SignedAmphipathicLivingTransfer.fBlock_strictMono
#print axioms SignedAmphipathicLivingTransfer.cLocal_gt_surf
#print axioms SignedAmphipathicLivingTransfer.cLocal_lt_bulk
#print axioms SignedAmphipathicLivingTransfer.cLocal_strictAnti
#print axioms SignedAmphipathicLivingTransfer.cLocal_lcw_crossover_iff
#print axioms SignedAmphipathicLivingTransfer.sphere_minkowski_rEff
#print axioms SignedAmphipathicLivingTransfer.clrPotential_zero
#print axioms SignedAmphipathicLivingTransfer.clrPotential_strictAnti_c
#print axioms SignedAmphipathicLivingTransfer.gammaCLR_nonneg_of_min
#print axioms SignedAmphipathicLivingTransfer.gammaLiving_lt_gammaFrozen
#print axioms SignedAmphipathicLivingTransfer.gammaLiving_eq_planar_of_zero_eq
#print axioms SignedAmphipathicLivingTransfer.gammaLiving_lt_planar_of_neg_v
#print axioms SignedAmphipathicLivingTransfer.waterCavWork_living_lt_frozen
#print axioms SignedAmphipathicLivingTransfer.hydrogenFold_sum_eq
#print axioms SignedAmphipathicLivingTransfer.perAtomDensity_sum_eq
#print axioms SignedAmphipathicLivingTransfer.orbitAvgDensity_sum_eq
#print axioms SignedAmphipathicLivingTransfer.orbitAvgDensity_relabel_invariant
#print axioms SignedAmphipathicLivingTransfer.signed_density_pos_neg_split
#print axioms SignedAmphipathicLivingTransfer.apolarEnergy_nonneg
#print axioms SignedAmphipathicLivingTransfer.apolarEnergy_le_unfolded
#print axioms SignedAmphipathicLivingTransfer.signedEnergy_decomp_burial
#print axioms SignedAmphipathicLivingTransfer.disulfidePair_symm
#print axioms SignedAmphipathicLivingTransfer.disulfidePair_isometry_invariant
#print axioms SignedAmphipathicLivingTransfer.halfCystine_conservation
#print axioms SignedAmphipathicLivingTransfer.css_intensive_density_invariant
#print axioms SignedAmphipathicLivingTransfer.withinResidue_amphipathic_gain
#print axioms SignedAmphipathicLivingTransfer.stageA7_foundation_conjunction

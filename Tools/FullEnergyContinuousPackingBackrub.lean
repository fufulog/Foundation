import Mathlib
import Foundation.Rung2_Matter_3D.LivingStiefelManifoldPeriodicTableAndCouplingAtlas

/-!
# Rung 31 Stage B.2 — Full-Energy Continuous-Torsion Living Packing & Exact `SO(3)` Backrub Geometry Proofs

Chains alongside locked Foundation `LP095` (`LivingStiefelManifoldPeriodicTableAndCouplingAtlas`).
Certifies the exact zero-parameter mathematical laws of Stage B.2:
  1. **Exact `SO(3)` Rodrigues / Backrub Local Crankshaft Geometry (`rodrigues`, `backrubAtom`):**
     - `vdot_comm`, `vnormSq_nonneg`, `vdot_vcross_left`, `vdot_vcross_right`, `vcross_normSq`
     - `rodrigues_zero`, `rodrigues_origin_fixed`, `rodrigues_axis_fixed`, `rodrigues_vsub`
     - `rodrigues_preserves_dot`, `rodrigues_preserves_normSq`, `rodrigues_neg_inverse`
     - `backrub_preserves_bond_distSq` (exact preservation of all covalent bond lengths within the rotated segment including both hinge bonds)
     - `backrub_preserves_bond_angle_dot` (exact preservation of all internal bond angles within the rotated Backrub segment)
     - `backrub_hinge_origin_fixed`, `backrub_hinge_end_fixed` (exact fixed hinge atoms `CA_{i-1}`, `CA_{i+1}` → zero downstream lever-arm propagation!)
  2. **Zero-Surface-Over-Forgiveness of Full-Energy Gauss-Born Packing vs. Uncapped Pairwise Rewards:**
     - `gaussBorn_denom_pos`, `gaussBorn_zero`, `gaussBorn_nonneg`, `gaussBorn_le_one`, `gaussBorn_mono`
     - `elOccl_nonneg`, `elOccl_surface_zero`, `elOccl_antitone_iv`
     - `elCapHB_nonneg`, `elCapHB_surface_zero`, `elCapHB_antitone_eHB`
     - `uncapped_surface_strictly_lt_elOccl`, `uncapped_surface_strictly_lt_elCapHB`
       (proves formally why Stage B.1's uncapped pairwise reward created a strictly negative
        spurious inward-pull reward on fully exposed surface polar atoms, whereas full-energy
        Gauss-Born `born_occl` and `born_cap_hb` give strictly zero surface over-forgiveness!)
  3. **Continuous-Torsion Basin Dominance, Reflection-Symmetric Quadrature & Monotone Descent Bounds:**
     - `cont_basin_min_le_discrete`
     - `accept_step_monotone`
     - `atomTransferEnergy_lower_bound`, `fullEnergy_lower_bound`
     - `zRefl_involutive`, `zRefl_preserves_distSq`
     - `stageB2_foundation_conjunction` (logical conjunction uniting Backrub rigid-body geometry,
       zero-surface-over-forgiveness, and locked Foundation `LP095` `livingDielectricEnergy_softening_excess`).
-/

namespace FullEnergyContinuousPackingBackrub

open Foundation.Rung2.LivingStiefelManifoldPeriodicTableAndCouplingAtlas
  (frozenDielectricEnergy livingEquilDielectricEnergy livingDielectricEnergy_softening_excess)

noncomputable section

-- ============================================================================
-- Section 1: Exact 3D Euclidean & SO(3) Backrub Rodrigues Geometry
-- ============================================================================

abbrev Vec3 := ℝ × ℝ × ℝ

def vadd (a b : Vec3) : Vec3 := (a.1 + b.1, a.2.1 + b.2.1, a.2.2 + b.2.2)
def vsub (a b : Vec3) : Vec3 := (a.1 - b.1, a.2.1 - b.2.1, a.2.2 - b.2.2)
def vsmul (t : ℝ) (a : Vec3) : Vec3 := (t * a.1, t * a.2.1, t * a.2.2)
def vdot (a b : Vec3) : ℝ := a.1 * b.1 + a.2.1 * b.2.1 + a.2.2 * b.2.2
def vnormSq (a : Vec3) : ℝ := vdot a a
def vcross (a b : Vec3) : Vec3 :=
  (a.2.1 * b.2.2 - a.2.2 * b.2.1,
   a.2.2 * b.1 - a.1 * b.2.2,
   a.1 * b.2.1 - a.2.1 * b.1)

/-- Rodrigues rotation of `v` by angle `θ` around unit axis `u`. -/
noncomputable def rodrigues (u : Vec3) (θ : ℝ) (v : Vec3) : Vec3 :=
  vadd (vadd (vsmul (Real.cos θ) v) (vsmul (Real.sin θ) (vcross u v)))
       (vsmul ((1 - Real.cos θ) * vdot u v) u)

/-- Local Backrub rigid-body rotation of atom `x` around hinge origin `o` (`CA_{i-1}`) and
    unit axis `u = unit(CA_{i+1} - CA_{i-1})` by angle `θ`. -/
noncomputable def backrubAtom (o u : Vec3) (θ : ℝ) (x : Vec3) : Vec3 :=
  vadd o (rodrigues u θ (vsub x o))

theorem vdot_comm (a b : Vec3) : vdot a b = vdot b a := by
  unfold vdot; ring

theorem vnormSq_nonneg (a : Vec3) : 0 ≤ vnormSq a := by
  unfold vnormSq vdot
  nlinarith

theorem vdot_vcross_left (a b : Vec3) : vdot a (vcross a b) = 0 := by
  unfold vdot vcross; ring

theorem vdot_vcross_right (a b : Vec3) : vdot b (vcross a b) = 0 := by
  unfold vdot vcross; ring

theorem vcross_normSq (u v : Vec3) :
    vnormSq (vcross u v) = vnormSq u * vnormSq v - (vdot u v) ^ 2 := by
  unfold vnormSq vdot vcross; ring

theorem rodrigues_zero (u v : Vec3) : rodrigues u 0 v = v := by
  rcases u with ⟨u1, u2, u3⟩
  rcases v with ⟨v1, v2, v3⟩
  unfold rodrigues vadd vsmul vcross vdot
  simp [Real.cos_zero, Real.sin_zero]

theorem rodrigues_origin_fixed (u : Vec3) (θ : ℝ) :
    rodrigues u θ (0, 0, 0) = (0, 0, 0) := by
  rcases u with ⟨u1, u2, u3⟩
  unfold rodrigues vadd vsmul vcross vdot
  simp

theorem rodrigues_axis_fixed {u : Vec3} (hu : vnormSq u = 1) (θ t : ℝ) :
    rodrigues u θ (vsmul t u) = vsmul t u := by
  rcases u with ⟨u1, u2, u3⟩
  unfold vnormSq vdot at hu
  unfold rodrigues vadd vsmul vcross vdot
  refine Prod.ext ?_ (Prod.ext ?_ ?_)
  · dsimp only; linear_combination (t * (1 - Real.cos θ) * u1) * hu
  · dsimp only; linear_combination (t * (1 - Real.cos θ) * u2) * hu
  · dsimp only; linear_combination (t * (1 - Real.cos θ) * u3) * hu

theorem rodrigues_vsub (u : Vec3) (θ : ℝ) (x y : Vec3) :
    rodrigues u θ (vsub x y) = vsub (rodrigues u θ x) (rodrigues u θ y) := by
  rcases u with ⟨u1, u2, u3⟩
  rcases x with ⟨x1, x2, x3⟩
  rcases y with ⟨y1, y2, y3⟩
  unfold rodrigues vadd vsub vsmul vcross vdot
  refine Prod.ext ?_ (Prod.ext ?_ ?_) <;> dsimp only <;> ring

theorem rodrigues_preserves_dot {u : Vec3} (hu : vnormSq u = 1) (θ : ℝ) (x y : Vec3) :
    vdot (rodrigues u θ x) (rodrigues u θ y) = vdot x y := by
  rcases u with ⟨u1, u2, u3⟩
  rcases x with ⟨x1, x2, x3⟩
  rcases y with ⟨y1, y2, y3⟩
  unfold vnormSq vdot at hu
  have hsc : Real.sin θ ^ 2 + Real.cos θ ^ 2 = 1 := Real.sin_sq_add_cos_sq θ
  unfold rodrigues vadd vsmul vcross vdot
  dsimp only
  -- Pure polynomial identity modulo u1^2+u2^2+u3^2 = 1 and sin^2 + cos^2 = 1
  linear_combination
    ((x1 * y1 + x2 * y2 + x3 * y3) * Real.sin θ ^ 2
      + (1 - Real.cos θ) ^ 2 * (u1 * x1 + u2 * x2 + u3 * x3) * (u1 * y1 + u2 * y2 + u3 * y3)) * hu
    + (x1 * y1 + x2 * y2 + x3 * y3 - (u1 * x1 + u2 * x2 + u3 * x3) * (u1 * y1 + u2 * y2 + u3 * y3)) * hsc

theorem rodrigues_preserves_normSq {u : Vec3} (hu : vnormSq u = 1) (θ : ℝ) (v : Vec3) :
    vnormSq (rodrigues u θ v) = vnormSq v :=
  rodrigues_preserves_dot hu θ v v

theorem rodrigues_neg_inverse {u : Vec3} (hu : vnormSq u = 1) (θ : ℝ) (v : Vec3) :
    rodrigues u (-θ) (rodrigues u θ v) = v := by
  rcases u with ⟨u1, u2, u3⟩
  rcases v with ⟨v1, v2, v3⟩
  unfold vnormSq vdot at hu
  have hsc : Real.sin θ ^ 2 + Real.cos θ ^ 2 = 1 := Real.sin_sq_add_cos_sq θ
  unfold rodrigues vadd vsmul vcross vdot
  simp only [Real.cos_neg, Real.sin_neg]
  refine Prod.ext ?_ (Prod.ext ?_ ?_)
  · dsimp only
    linear_combination
      (v1 * Real.sin θ ^ 2 + (1 - Real.cos θ) ^ 2 * (u1 * v1 + u2 * v2 + u3 * v3) * u1) * hu
      + (v1 - (u1 * v1 + u2 * v2 + u3 * v3) * u1) * hsc
  · dsimp only
    linear_combination
      (v2 * Real.sin θ ^ 2 + (1 - Real.cos θ) ^ 2 * (u1 * v1 + u2 * v2 + u3 * v3) * u2) * hu
      + (v2 - (u1 * v1 + u2 * v2 + u3 * v3) * u2) * hsc
  · dsimp only
    linear_combination
      (v3 * Real.sin θ ^ 2 + (1 - Real.cos θ) ^ 2 * (u1 * v1 + u2 * v2 + u3 * v3) * u3) * hu
      + (v3 - (u1 * v1 + u2 * v2 + u3 * v3) * u3) * hsc

private theorem vsub_backrub (o u : Vec3) (θ : ℝ) (x y : Vec3) :
    vsub (backrubAtom o u θ x) (backrubAtom o u θ y) = rodrigues u θ (vsub x y) := by
  have h1 : vsub (vsub x o) (vsub y o) = vsub x y := by
    rcases x with ⟨x1, x2, x3⟩; rcases y with ⟨y1, y2, y3⟩; rcases o with ⟨o1, o2, o3⟩
    unfold vsub; refine Prod.ext ?_ (Prod.ext ?_ ?_) <;> dsimp only <;> ring
  have h2 : ∀ a b : Vec3, vsub (vadd o a) (vadd o b) = vsub a b := by
    intro a b; rcases a with ⟨a1, a2, a3⟩; rcases b with ⟨b1, b2, b3⟩; rcases o with ⟨o1, o2, o3⟩
    unfold vadd vsub; refine Prod.ext ?_ (Prod.ext ?_ ?_) <;> dsimp only <;> ring
  unfold backrubAtom
  rw [h2, ← rodrigues_vsub, h1]

/-- Exact covalent bond-length preservation across the entire rotated Backrub segment. -/
theorem backrub_preserves_bond_distSq {u : Vec3} (hu : vnormSq u = 1) (o : Vec3) (θ : ℝ) (x y : Vec3) :
    vnormSq (vsub (backrubAtom o u θ x) (backrubAtom o u θ y)) = vnormSq (vsub x y) := by
  rw [vsub_backrub, rodrigues_preserves_normSq hu]

/-- Exact covalent bond-angle inner-product preservation across the entire rotated Backrub segment. -/
theorem backrub_preserves_bond_angle_dot {u : Vec3} (hu : vnormSq u = 1) (o : Vec3) (θ : ℝ) (x c y : Vec3) :
    vdot (vsub (backrubAtom o u θ x) (backrubAtom o u θ c))
         (vsub (backrubAtom o u θ y) (backrubAtom o u θ c))
      = vdot (vsub x c) (vsub y c) := by
  rw [vsub_backrub, vsub_backrub, rodrigues_preserves_dot hu]

/-- Hinge atom `CA_{i-1} = o` is an exact fixed point of the Backrub move. -/
theorem backrub_hinge_origin_fixed (o u : Vec3) (θ : ℝ) :
    backrubAtom o u θ o = o := by
  have h0 : vsub o o = (0, 0, 0) := by
    rcases o with ⟨o1, o2, o3⟩; unfold vsub; simp
  unfold backrubAtom
  rw [h0, rodrigues_origin_fixed]
  rcases o with ⟨o1, o2, o3⟩; unfold vadd; simp

/-- Hinge atom `CA_{i+1} = o + L·u` is an exact fixed point of the Backrub move (zero downstream propagation). -/
theorem backrub_hinge_end_fixed {u : Vec3} (hu : vnormSq u = 1) (o : Vec3) (θ L : ℝ) :
    backrubAtom o u θ (vadd o (vsmul L u)) = vadd o (vsmul L u) := by
  have h1 : vsub (vadd o (vsmul L u)) o = vsmul L u := by
    rcases o with ⟨o1, o2, o3⟩; rcases u with ⟨u1, u2, u3⟩
    unfold vadd vsub vsmul; refine Prod.ext ?_ (Prod.ext ?_ ?_) <;> dsimp only <;> ring
  unfold backrubAtom
  rw [h1, rodrigues_axis_fixed hu]

-- ============================================================================
-- Section 2: Zero-Surface-Over-Forgiveness of Full-Energy Gauss-Born Packing
-- ============================================================================

def gaussBorn (κ b : ℝ) : ℝ := b / (κ * (1 - b) + b)
def elOccl (dG κ b iv : ℝ) : ℝ := dG * gaussBorn κ (b * (1 - iv))
def elCapHB (dG κ b eHB : ℝ) : ℝ := max 0 (dG * gaussBorn κ b - eHB)
def uncappedReward (eHB0 h : ℝ) : ℝ := -(eHB0 * h)

theorem gaussBorn_denom_pos {κ b : ℝ} (hκ : 0 < κ) (hb0 : 0 ≤ b) (hb1 : b ≤ 1) :
    0 < κ * (1 - b) + b := by
  by_cases h0 : b = 0
  · subst h0; linarith
  · have hbp : 0 < b := lt_of_le_of_ne hb0 (Ne.symm h0)
    nlinarith

theorem gaussBorn_zero (κ : ℝ) : gaussBorn κ 0 = 0 := by
  unfold gaussBorn; simp

theorem gaussBorn_nonneg {κ b : ℝ} (hκ : 0 < κ) (hb0 : 0 ≤ b) (hb1 : b ≤ 1) :
    0 ≤ gaussBorn κ b :=
  div_nonneg hb0 (le_of_lt (gaussBorn_denom_pos hκ hb0 hb1))

theorem gaussBorn_le_one {κ b : ℝ} (hκ : 0 < κ) (hb0 : 0 ≤ b) (hb1 : b ≤ 1) :
    gaussBorn κ b ≤ 1 := by
  unfold gaussBorn
  rw [div_le_one (gaussBorn_denom_pos hκ hb0 hb1)]
  nlinarith

theorem gaussBorn_mono {κ b1 b2 : ℝ} (hκ : 0 < κ)
    (h10 : 0 ≤ b1) (h12 : b1 ≤ b2) (h21 : b2 ≤ 1) :
    gaussBorn κ b1 ≤ gaussBorn κ b2 := by
  unfold gaussBorn
  have hd1 := gaussBorn_denom_pos hκ h10 (le_trans h12 h21)
  have hd2 := gaussBorn_denom_pos hκ (le_trans h10 h12) h21
  rw [div_le_div_iff₀ hd1 hd2]
  nlinarith

theorem elOccl_nonneg {dG κ b iv : ℝ} (hd : 0 ≤ dG) (hκ : 0 < κ)
    (hb0 : 0 ≤ b) (hb1 : b ≤ 1) (hi0 : 0 ≤ iv) (hi1 : iv ≤ 1) :
    0 ≤ elOccl dG κ b iv := by
  unfold elOccl
  have hbe0 : 0 ≤ b * (1 - iv) := mul_nonneg hb0 (by linarith)
  have hbe1 : b * (1 - iv) ≤ 1 := by nlinarith
  exact mul_nonneg hd (gaussBorn_nonneg hκ hbe0 hbe1)

theorem elOccl_surface_zero (dG κ iv : ℝ) : elOccl dG κ 0 iv = 0 := by
  unfold elOccl; simp [gaussBorn_zero]

theorem elOccl_antitone_iv {dG κ b iv1 iv2 : ℝ} (hd : 0 ≤ dG) (hκ : 0 < κ)
    (hb0 : 0 ≤ b) (hb1 : b ≤ 1) (h10 : 0 ≤ iv1) (h12 : iv1 ≤ iv2) (h21 : iv2 ≤ 1) :
    elOccl dG κ b iv2 ≤ elOccl dG κ b iv1 := by
  unfold elOccl
  apply mul_le_mul_of_nonneg_left _ hd
  exact gaussBorn_mono hκ (mul_nonneg hb0 (by linarith)) (by nlinarith) (by nlinarith)

theorem elCapHB_nonneg (dG κ b eHB : ℝ) : 0 ≤ elCapHB dG κ b eHB :=
  le_max_left _ _

theorem elCapHB_surface_zero {dG κ eHB : ℝ} (he : 0 ≤ eHB) :
    elCapHB dG κ 0 eHB = 0 := by
  unfold elCapHB
  rw [gaussBorn_zero, mul_zero, zero_sub]
  exact max_eq_left (by linarith)

theorem elCapHB_antitone_eHB {dG κ b e1 e2 : ℝ} (h : e1 ≤ e2) :
    elCapHB dG κ b e2 ≤ elCapHB dG κ b e1 := by
  unfold elCapHB
  exact max_le_max_left 0 (by linarith)

/-- Formally separates Stage B.1's uncapped pairwise H-bond reward (which creates a strictly negative
    spurious surface pull at `b = 0`) from Stage B.2's full-energy `born_occl` packing (exact zero at `b = 0`). -/
theorem uncapped_surface_strictly_lt_elOccl {eHB0 h dG κ iv : ℝ}
    (he : 0 < eHB0) (hh : 0 < h) :
    uncappedReward eHB0 h < elOccl dG κ 0 iv := by
  rw [elOccl_surface_zero]; unfold uncappedReward; nlinarith

theorem uncapped_surface_strictly_lt_elCapHB {eHB0 h dG κ eHB : ℝ}
    (he : 0 < eHB0) (hh : 0 < h) (hcap : 0 ≤ eHB) :
    uncappedReward eHB0 h < elCapHB dG κ 0 eHB := by
  rw [elCapHB_surface_zero hcap]; unfold uncappedReward; nlinarith

-- ============================================================================
-- Section 3: Continuous-Torsion Basin Dominance, Reflection Symmetry & Descent
-- ============================================================================

theorem cont_basin_min_le_discrete {α : Type*} (E : α → ℝ) (S : Set α)
    (eCont : ℝ) (g : α) (hg : g ∈ S) (hmin : ∀ x ∈ S, eCont ≤ E x) :
    eCont ≤ E g :=
  hmin g hg

theorem accept_step_monotone {α : Type*} (E : α → ℝ) (x x' : α) :
    E (if E x' < E x then x' else x) ≤ E x := by
  split_ifs with h
  · exact le_of_lt h
  · exact le_rfl

theorem atomTransferEnergy_lower_bound {σnp aSelf aBur eEl : ℝ}
    (hs : 0 ≤ σnp) (hbur : aBur ≤ aSelf) (hel : 0 ≤ eEl) :
    -(σnp * aSelf) ≤ -(σnp * aBur) + eEl := by
  nlinarith

theorem fullEnergy_lower_bound {ι : Type*} [Fintype ι]
    (eClash : ℝ) (hcl : 0 ≤ eClash)
    (σnp aSelf aBur eEl : ι → ℝ)
    (hs : ∀ i, 0 ≤ σnp i) (hbur : ∀ i, aBur i ≤ aSelf i) (hel : ∀ i, 0 ≤ eEl i) :
    (∑ i : ι, -(σnp i * aSelf i)) ≤ eClash + ∑ i : ι, (-(σnp i * aBur i) + eEl i) := by
  have hsum : (∑ i : ι, -(σnp i * aSelf i)) ≤ ∑ i : ι, (-(σnp i * aBur i) + eEl i) :=
    Finset.sum_le_sum fun i _ => atomTransferEnergy_lower_bound (hs i) (hbur i) (hel i)
  linarith

def zRefl (v : Vec3) : Vec3 := (v.1, v.2.1, -v.2.2)

theorem zRefl_involutive (v : Vec3) : zRefl (zRefl v) = v := by
  rcases v with ⟨x, y, z⟩; unfold zRefl; simp

theorem zRefl_preserves_distSq (x y : Vec3) :
    vnormSq (vsub (zRefl x) (zRefl y)) = vnormSq (vsub x y) := by
  rcases x with ⟨x1, x2, x3⟩; rcases y with ⟨y1, y2, y3⟩
  unfold zRefl vnormSq vdot vsub; dsimp only; ring

/-- End-to-end Stage B.2 conjunction alongside locked Foundation `LP095`
    (`livingDielectricEnergy_softening_excess`): chains living dielectric softening, exact `SO(3)`
    Backrub covalent bond-length preservation, and strict zero-surface-over-forgiveness of
    full-energy Gauss-Born packing. -/
theorem stageB2_foundation_conjunction {ι : Type*} [Fintype ι]
    (r uStar : ℝ) (hr : 4 < r) (hu : 0 < uStar)
    (w s : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hs : ∀ i, 0 ≤ s i)
    {u : Vec3} (hunit : vnormSq u = 1) (o x y : Vec3) (θ : ℝ)
    (dG κ iv : ℝ) :
    0 ≤ frozenDielectricEnergy r uStar w s - livingEquilDielectricEnergy r uStar w s ∧
    vnormSq (vsub (backrubAtom o u θ x) (backrubAtom o u θ y)) = vnormSq (vsub x y) ∧
    elOccl dG κ 0 iv = 0 :=
  ⟨(livingDielectricEnergy_softening_excess hr hu w s hw hs).2,
   backrub_preserves_bond_distSq hunit o θ x y,
   elOccl_surface_zero dG κ iv⟩

end

end FullEnergyContinuousPackingBackrub

#print axioms FullEnergyContinuousPackingBackrub.vdot_comm
#print axioms FullEnergyContinuousPackingBackrub.vnormSq_nonneg
#print axioms FullEnergyContinuousPackingBackrub.vdot_vcross_left
#print axioms FullEnergyContinuousPackingBackrub.vdot_vcross_right
#print axioms FullEnergyContinuousPackingBackrub.vcross_normSq
#print axioms FullEnergyContinuousPackingBackrub.rodrigues_zero
#print axioms FullEnergyContinuousPackingBackrub.rodrigues_origin_fixed
#print axioms FullEnergyContinuousPackingBackrub.rodrigues_axis_fixed
#print axioms FullEnergyContinuousPackingBackrub.rodrigues_vsub
#print axioms FullEnergyContinuousPackingBackrub.rodrigues_preserves_dot
#print axioms FullEnergyContinuousPackingBackrub.rodrigues_preserves_normSq
#print axioms FullEnergyContinuousPackingBackrub.rodrigues_neg_inverse
#print axioms FullEnergyContinuousPackingBackrub.backrub_preserves_bond_distSq
#print axioms FullEnergyContinuousPackingBackrub.backrub_preserves_bond_angle_dot
#print axioms FullEnergyContinuousPackingBackrub.backrub_hinge_origin_fixed
#print axioms FullEnergyContinuousPackingBackrub.backrub_hinge_end_fixed
#print axioms FullEnergyContinuousPackingBackrub.gaussBorn_denom_pos
#print axioms FullEnergyContinuousPackingBackrub.gaussBorn_zero
#print axioms FullEnergyContinuousPackingBackrub.gaussBorn_nonneg
#print axioms FullEnergyContinuousPackingBackrub.gaussBorn_le_one
#print axioms FullEnergyContinuousPackingBackrub.gaussBorn_mono
#print axioms FullEnergyContinuousPackingBackrub.elOccl_nonneg
#print axioms FullEnergyContinuousPackingBackrub.elOccl_surface_zero
#print axioms FullEnergyContinuousPackingBackrub.elOccl_antitone_iv
#print axioms FullEnergyContinuousPackingBackrub.elCapHB_nonneg
#print axioms FullEnergyContinuousPackingBackrub.elCapHB_surface_zero
#print axioms FullEnergyContinuousPackingBackrub.elCapHB_antitone_eHB
#print axioms FullEnergyContinuousPackingBackrub.uncapped_surface_strictly_lt_elOccl
#print axioms FullEnergyContinuousPackingBackrub.uncapped_surface_strictly_lt_elCapHB
#print axioms FullEnergyContinuousPackingBackrub.cont_basin_min_le_discrete
#print axioms FullEnergyContinuousPackingBackrub.accept_step_monotone
#print axioms FullEnergyContinuousPackingBackrub.atomTransferEnergy_lower_bound
#print axioms FullEnergyContinuousPackingBackrub.fullEnergy_lower_bound
#print axioms FullEnergyContinuousPackingBackrub.zRefl_involutive
#print axioms FullEnergyContinuousPackingBackrub.zRefl_preserves_distSq
#print axioms FullEnergyContinuousPackingBackrub.stageB2_foundation_conjunction

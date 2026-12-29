import Mathlib
import Foundation.Rung2_Matter_3D.LivingStiefelManifoldPeriodicTableAndCouplingAtlas
import Foundation.Rung2_Matter_3D.LivingCovalentBondingAndReactionPathwayGeometry
import Foundation.Rung3_Biology.LivingPeptideCliffordRotorsAndKineticAnnealing

/-!
# Rung 31 Stage B.3 — Covalent, Force-Balanced, Reciprocal Living Packing Proofs

Directly chains onto locked Foundation modules:
- `LP095` (`LivingStiefelManifoldPeriodicTableAndCouplingAtlas`)
- `LP096` (`LivingCovalentBondingAndReactionPathwayGeometry`)
- `Module 99` (`LivingPeptideCliffordRotorsAndKineticAnnealing`)

Certifies six non-trivial, zero-parameter mathematical theorem families prior to any
Stage B.3 Python benchmark execution:

1. **Exact Strictly Convex Valence-Crowding Dual `Ψ(u)` & Living-vs-Frozen Tangency:**
   - For ANY finite polar-site network `(v_j > 0, a_e ≥ 0, s_e ≥ 0)` and ANY continuous
     monotone nondecreasing response `H : ℝ → ℝ≥0` with `H(0) = 0` (covering BOTH living
     `CliffordCLR` AND frozen static `dK/dt = 0` symmetrically), defines the exact dual
     `Ψ(u) = ∑_j (v_j/2)(e^{2 u_j} - 1) - ∑_e a_e ∫_0^{u_{D(e)} + u_{A(e)}} H(s_e e^{-z}) dz`.
   - Proves exact partial derivatives `∂_j Ψ(u) = v_j e^{2 u_j} - L_j(u)`, strict global
     supporting-hyperplane inequality, strict convexity `StrictConvexOn ℝ Set.univ Ψ`,
     explicit box coercivity, Weierstrass existence + uniqueness of the global minimizer
     `u* ∈ ℝ≥0^n`, exact equivalence `GlobalMin ↔ KKT ↔ ValenceFixedPoint`, and hence
     **unique existence of the pre-cap valence-crowding fixed point `φ ∈ (0, 1]^n`**.
   - Proves the exact **Envelope-Theorem Tangency Law** directly on Foundation `Module 99`
     `edgeClrPotential`: `V_liv(c_0) = V_frz(c_0) < 0`, `V'_liv(c_0) = V'_frz(c_0) = -log I_0(K_*)`,
     matching positive two-sided derivatives for the unclipped normalized responses at `s = 1`,
     matching positive **left derivatives** on `(-∞, 1]` for the `[0, 1]`-clipped responses
     `min 1 (max 0 (H_raw s))` at `s = 1`, and strict dominance `V_liv(c) < V_frz(c)` at every
     positive equilibrium `K(c) > 0, K(c) ≠ K_*`.

2. **Two-Submanifold (`SC ⊔ BB`) Gauss-Born Electrostatic Reciprocity:**
   - Partitions polar sites into side-chain (`SC`) and backbone (`BB`) submanifolds.
   - Proves formally that forming a buried `SC–BB` H-bond is strictly penalized (or at best
     zero-rewarded) under one-sided `SC`-only Gauss-Born accounting, whereas full `SC ⊔ BB`
     accounting strictly lowers total electrostatic energy whenever backbone desolvation relief
     exceeds residual side-chain desolvation, while strictly preserving zero surface
     over-forgiveness (`E_{SC+BB} = 0` when all sites are exposed).

3. **Covalent Manifold Completion (`sp³` Torsional Confinement & `LP096` Disulfide Switch):**
   - Chains `Module 99`'s `amideOmegaPotential` and `amide_omega_planarity_bound` directly to
     the threefold staggered-well `sp³` torsional potential `V_3(B_3, χ) = (B_3/2)(1 + cos 3χ)`:
     proves exact zeros at `{±π/3, π}`, maxima `B_3` at `{0, ±2π/3}`, strict positive curvature
     `V_3'' = (9/2) B_3 > 0` at every staggered well, and periodic sine sublevel confinement
     `|sin(3δ/2)| ≤ √((E_0 - L)/B_3)` with fragment-specific barriers `B_3 > 0`, citing
     `LP095`'s exact tetrahedral `sp³` orbital geometry (`u_a · u_b = -1/3`) alongside.
   - Proves that mutual-nearest-neighbor covalent disulfide detection is ALWAYS an exact
     monogamous degree-`≤ 1` matching, partitions ordered sulfur-pair energies cleanly into
     covalent vs. nonbonded channels, and chains directly into Foundation `LP096`
     (`two_center_covalency_all_R_guarantees`, `two_center_ci_hl_pauli_and_coulomb_wall`) to
     separate 4-electron closed-shell Pauli walls from 2-electron singlet covalent bonds.

4. **Unconditional Global Unique Minimum of Zero-Parameter Tang-Toennies Contact Potential:**
   - Using the exact telescoping auxiliary function `g(x) = (x - 7) f_6(x) + x^7 e^{-x} / 720`
     whose derivative is identically `g'(x) = f_6(x) > 0`, proves WITHOUT any lower cutoff on
     `b * R_c` that for ALL `c6 > 0, b > 0, R_c > 0`:
     - `Q(x) = (e^x / x^7)(6 f_6(x) - x f_6'(x)) = 6 e^x f_6(x) / x^7 - 1/720` is strictly
       increasing on `(0, ∞)` (`ttForceBalanceA` strictly increasing in `R_c`, with separate
       amplitude positivity characterization `A > 0 ↔ Q(b * R_c) > 0`);
     - `U'(r) < 0` on `(0, R_c)`, `U'(R_c) = 0`, `U'(r) > 0` on `(R_c, ∞)`, and exact positive
       contact curvature `U''(R_c) = (6 c_6 / R_c^8) g(b R_c) > 0`;
     - `R_c` is the **unique strict global minimum** of `ttPairPot` on `(0, ∞)` with strictly
       negative contact depth `U(R_c) = -(c_6 / (b R_c^7)) (g(b R_c) + f_6(b R_c)) < 0`;
     - every finite pairwise Tang-Toennies contact sum is unconditionally bounded below and obeys
       exact local-update spectator cancellation.

5. **Exact Backrub External-Hinge First Variation & Specialized Stage B.3 Living Co-Annealing:**
   - Proves the exact closed-form external hinge dot product `a · rodrigues(u, δ, b)` and its
     first variation `d/dδ|_{δ=0} = a · (u × b)` (giving exact `d/dδ cos θ` for unit `a, b` and
     hinge-angle rate `-(a · (u × b)) / sin θ`).
   - Defines the explicit composite Stage B.3 geometric energy `stageB3GeomEnergy` (covalent
     `sp³` torsion + force-balanced Tang-Toennies contacts + `SC ⊔ BB` Gauss-Born electrostatics),
     proves its unconditional lower bound, and specializes Foundation `Module 99`'s coupled
     `(x, K)` Lyapunov descent (`dF/dt ≤ 0`), variational dominance over frozen `K₀ ≥ 0`, and
     subcritical trap-barrier suppression directly onto `stageB3GeomEnergy` and an edge `e_trap`
     of the same coupling network.

6. **Living-vs-Frozen Interfacial Two-Water Release, Local-Patch vs. Monopole Desolvation &
   Maxwell Method-of-Images Interface Coulomb:**
   - Directly chains Foundation `Module 99`'s `edgeClrPotential_unique_min_supercrit` and
     `edgeClrPotential_unique_min_subcrit` to prove `0 < ΔF_surf^liv < ΔF_surf^frz` (and hence
     `2 ΔF_surf^liv < 2 ΔF_surf^frz`), showing freezing the water lattice strictly over-inflates
     two-water release free energy, and proves stoichiometric valence lower bounds and exact
     zero energy for unpaired sites.
   - Proves mathematically that monopole `gaussBorn κ b` creates an interior core-ejection wall
     (`∃ b₀ ∈ (0, 1), E_born(b₀) < E_born(1)`) whenever `e_el < e_np < κ * e_el`, whereas
     local-patch linear desolvation `-(e_np - e_el) * b` is strictly decreasing to `b = 1`.
   - Proves Jackson §4.4's exact method-of-images boundary identity `(q + q_img) / ε_w = q / ε_int`
     with `ε_int = (ε_w + ε_o) / 2`, strict dielectric bracketing, sign separation, and
     lower-boundedness, and specializes Foundation `Module 99`'s coupled `(x, K)` living
     Lyapunov descent, variational dominance, and trap annealing onto the complete six-term
     Stage B.3 energy functional `stageB3CompleteEnergy`.

Run with:
  cd /Users/parzival/workspace/oneirocom/project89/coherence-lattice/foundation && \
  lake env lean -DwarningAsError=true \
    /Users/parzival/workspace/oneirocom/project89/coherence-worktrees/wt-foundation-rung31/Tools/CovalentForceBalancedLivingPacking.lean
-/

set_option autoImplicit false

namespace CovalentForceBalancedLivingPacking

open Real Finset Filter Topology
open Foundation Foundation.Bessel
open Foundation.Rung0.CliffordMotherPrimitive (R_U1 R_U1_eq_R0)
open Foundation.Rung2.UnifiedAlignmentCliffordCLRLivingSlabAndKirchhoffThresholds
  (alignedCliffordCLR_U1)
open Foundation.Rung2.LivingStiefelManifoldPeriodicTableAndCouplingAtlas
  (sp3Axis sp3_hadamard_quartet_invariance_and_tetrahedral_geometry
   livingDielectricEnergy_softening_excess)
open Foundation.Rung2.LivingCovalentBondingAndReactionPathwayGeometry
  (hlCoherence wibergTwoCenter twoCenterCoherence twoCenterMeasuredCoherence
   two_center_covalency_all_R_guarantees two_center_ci_hl_pauli_and_coulomb_wall)
open Foundation.Rung2.AdaptiveMetaOscillatorCoarseGrainingAndScaleHandoff
  (subcriticalDecayRate)
open Foundation.Rung3.LivingPeptideCliffordRotorsAndKineticAnnealing
  (amideOmegaPotential amide_omega_planarity_bound
   edgeClrPotential edgeClrPotential_zero edgeClrPotential_hasDerivAt_K
   edgeClrPotential_unique_min_subcrit edgeClrPotential_unique_min_supercrit
   livingPolypeptideEnergy living_polypeptide_lyapunov_and_variational_dominance
   contactUnpinBarrier living_kinetic_trap_annealing_law
   log_I0_pos)

noncomputable section

-- ============================================================================
-- Section 1: Exact Strictly Convex Valence-Crowding Dual Ψ(u) & CLR Tangency
-- ============================================================================

/-- Valence-competition attenuation factor `φ(load, cap) = min(1, cap / load)` (and `1` if `load ≤ 0`). -/
def valenceFactor (load cap : ℝ) : ℝ :=
  if load ≤ 0 then 1 else min 1 (cap / load)

/-- Per-site exponential barrier `ψ_v(t) = (v / 2) * (e^{2t} - 1)`. -/
def nodeBarrier (v t : ℝ) : ℝ :=
  (v / 2) * (Real.exp (2 * t) - 1)

/-- Per-edge antiderivative dual `φ_e(y) = -∫_0^y H(s * e^{-z}) dz`. -/
def edgeDual (H : ℝ → ℝ) (s y : ℝ) : ℝ :=
  -(∫ z in (0 : ℝ)..y, H (s * Real.exp (-z)))

/-- Effective role load on site-role `j` at dual multipliers `u : Fin n → ℝ`.
    When modeling the directed H-bond benchmark, index `Fin n` over distinct active donor and
    acceptor roles (omitting zero-capacity roles; amphiprotic atoms occupy separate donor and
    acceptor role indices), so each edge contributes once to its donor role and once to its
    acceptor role. -/
def siteLoad {n m : ℕ} (H : ℝ → ℝ) (don acc : Fin m → Fin n) (a s : Fin m → ℝ)
    (u : Fin n → ℝ) (j : Fin n) : ℝ :=
  ∑ e : Fin m,
    a e * ((if don e = j then (1 : ℝ) else 0) + (if acc e = j then (1 : ℝ) else 0)) *
      H (s e * Real.exp (-(u (don e) + u (acc e))))

/-- Exact strictly convex dual potential `Ψ(u)` for coupled finite-valence H-bond crowding
    (shared identically by living `CliffordCLR` and frozen static `dK/dt = 0`). -/
def crowdingDual {n m : ℕ} (H : ℝ → ℝ) (v : Fin n → ℝ) (don acc : Fin m → Fin n)
    (a s : Fin m → ℝ) (u : Fin n → ℝ) : ℝ :=
  (∑ j : Fin n, nodeBarrier (v j) (u j)) +
    ∑ e : Fin m, a e * edgeDual H (s e) (u (don e) + u (acc e))

theorem nodeBarrier_zero (v : ℝ) : nodeBarrier v 0 = 0 := by
  unfold nodeBarrier; simp

theorem nodeBarrier_hasDerivAt (v t : ℝ) :
    HasDerivAt (nodeBarrier v) (v * Real.exp (2 * t)) t := by
  unfold nodeBarrier
  have h2t : HasDerivAt (fun x : ℝ => 2 * x) 2 t := by
    simpa using (hasDerivAt_id t).const_mul (2 : ℝ)
  have hexp : HasDerivAt (fun x : ℝ => Real.exp (2 * x) - 1) (Real.exp (2 * t) * 2 - 0) t :=
    (h2t.exp).sub (hasDerivAt_const t (1 : ℝ))
  convert hexp.const_mul (v / 2) using 1
  ring

/-- Strict supporting-hyperplane inequality for `nodeBarrier`: for `v > 0` and `x ≠ y`,
    strictly `ψ_v(y) > ψ_v(x) + ψ_v'(x)(y - x)`. -/
theorem nodeBarrier_tangent_lt {v x y : ℝ} (hv : 0 < v) (hne : x ≠ y) :
    nodeBarrier v x + (v * Real.exp (2 * x)) * (y - x) < nodeBarrier v y := by
  let g : ℝ → ℝ := fun t => nodeBarrier v t - nodeBarrier v x - (v * Real.exp (2 * x)) * (t - x)
  have hderiv : ∀ t : ℝ, HasDerivAt g (v * (Real.exp (2 * t) - Real.exp (2 * x))) t := by
    intro t
    have h1 := nodeBarrier_hasDerivAt v t
    have h2 : HasDerivAt (fun _ : ℝ => nodeBarrier v x) 0 t := hasDerivAt_const t _
    have h3 : HasDerivAt (fun r : ℝ => (v * Real.exp (2 * x)) * (r - x)) (v * Real.exp (2 * x)) t := by
      simpa using ((hasDerivAt_id t).sub (hasDerivAt_const t x)).const_mul (v * Real.exp (2 * x))
    convert (h1.sub h2).sub h3 using 1
    ring
  have hgx : g x = 0 := by simp [g]
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · have hmono : StrictMonoOn g (Set.Ici x) := by
      refine strictMonoOn_of_deriv_pos (convex_Ici x) ?_ ?_
      · exact fun t _ => (hderiv t).continuousAt.continuousWithinAt
      · intro t ht
        rw [interior_Ici, Set.mem_Ioi] at ht
        rw [(hderiv t).deriv]
        have he : Real.exp (2 * x) < Real.exp (2 * t) := Real.exp_lt_exp.mpr (by linarith)
        exact mul_pos hv (sub_pos.mpr he)
    have hpos : g x < g y := hmono Set.self_mem_Ici hlt.le hlt
    rw [hgx] at hpos; dsimp [g] at hpos; linarith
  · have hanti : StrictAntiOn g (Set.Iic x) := by
      refine strictAntiOn_of_deriv_neg (convex_Iic x) ?_ ?_
      · exact fun t _ => (hderiv t).continuousAt.continuousWithinAt
      · intro t ht
        rw [interior_Iic, Set.mem_Iio] at ht
        rw [(hderiv t).deriv]
        have he : Real.exp (2 * t) < Real.exp (2 * x) := Real.exp_lt_exp.mpr (by linarith)
        exact mul_neg_of_pos_of_neg hv (sub_neg.mpr he)
    have hpos : g x < g y := hanti hgt.le Set.self_mem_Iic hgt
    rw [hgx] at hpos; dsimp [g] at hpos; linarith

theorem nodeBarrier_tangent_le {v x y : ℝ} (hv : 0 < v) :
    nodeBarrier v x + (v * Real.exp (2 * x)) * (y - x) ≤ nodeBarrier v y := by
  by_cases hxy : x = y
  · subst hxy; simp
  · exact le_of_lt (nodeBarrier_tangent_lt hv hxy)

private lemma continuous_H_exp {H : ℝ → ℝ} (hHcont : ContinuousOn H (Set.Ici (0 : ℝ)))
    {s : ℝ} (hs : 0 ≤ s) :
    Continuous (fun z : ℝ => H (s * Real.exp (-z))) := by
  refine hHcont.comp_continuous (continuous_const.mul (Real.continuous_exp.comp continuous_neg)) ?_
  intro z
  exact mul_nonneg hs (Real.exp_pos (-z)).le

theorem edgeDual_zero (H : ℝ → ℝ) (s : ℝ) : edgeDual H s 0 = 0 := by
  unfold edgeDual
  simp

theorem edgeDual_hasDerivAt {H : ℝ → ℝ} (hHcont : ContinuousOn H (Set.Ici (0 : ℝ)))
    {s : ℝ} (hs : 0 ≤ s) (y : ℝ) :
    HasDerivAt (edgeDual H s) (-(H (s * Real.exp (-y)))) y := by
  unfold edgeDual
  have hc := continuous_H_exp hHcont hs
  have hint : IntervalIntegrable (fun z => H (s * Real.exp (-z))) MeasureTheory.volume 0 y :=
    hc.intervalIntegrable 0 y
  have hstrong : StronglyMeasurableAtFilter (fun z => H (s * Real.exp (-z))) (nhds y) MeasureTheory.volume :=
    hc.stronglyMeasurableAtFilter MeasureTheory.volume (nhds y)
  exact (intervalIntegral.integral_hasDerivAt_right hint hstrong hc.continuousAt).neg

/-- Exact global supporting-hyperplane (convexity) inequality for `edgeDual`:
    whenever `H` is continuous and monotone nondecreasing on `[0, ∞)` and `s ≥ 0`,
    `φ_e(y) ≥ φ_e(x) - H(s e^{-x}) (y - x)` for ALL `x, y ∈ ℝ`. -/
theorem edgeDual_tangent_le {H : ℝ → ℝ} (hHcont : ContinuousOn H (Set.Ici (0 : ℝ)))
    (hHmono : MonotoneOn H (Set.Ici (0 : ℝ))) {s : ℝ} (hs : 0 ≤ s) (x y : ℝ) :
    edgeDual H s x + (-(H (s * Real.exp (-x)))) * (y - x) ≤ edgeDual H s y := by
  let g : ℝ → ℝ := fun t => edgeDual H s t - edgeDual H s x - (-(H (s * Real.exp (-x)))) * (t - x)
  have hderiv : ∀ t : ℝ, HasDerivAt g (H (s * Real.exp (-x)) - H (s * Real.exp (-t))) t := by
    intro t
    have h1 := edgeDual_hasDerivAt hHcont hs t
    have h2 : HasDerivAt (fun _ : ℝ => edgeDual H s x) 0 t := hasDerivAt_const t _
    have h3 : HasDerivAt (fun r : ℝ => (-(H (s * Real.exp (-x)))) * (r - x)) (-(H (s * Real.exp (-x)))) t := by
      simpa using ((hasDerivAt_id t).sub (hasDerivAt_const t x)).const_mul (-(H (s * Real.exp (-x))))
    convert (h1.sub h2).sub h3 using 1
    ring
  have hgx : g x = 0 := by simp [g]
  rcases le_total x y with hle | hge
  · have hmono : MonotoneOn g (Set.Ici x) := by
      refine monotoneOn_of_deriv_nonneg (convex_Ici x) ?_ ?_ ?_
      · exact fun t _ => (hderiv t).continuousAt.continuousWithinAt
      · exact fun t _ => (hderiv t).differentiableAt.differentiableWithinAt
      · intro t ht
        rw [interior_Ici, Set.mem_Ioi] at ht
        rw [(hderiv t).deriv]
        have harg : s * Real.exp (-t) ≤ s * Real.exp (-x) :=
          mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr (by linarith)) hs
        have hHle : H (s * Real.exp (-t)) ≤ H (s * Real.exp (-x)) :=
          hHmono (mul_nonneg hs (Real.exp_pos _).le) (mul_nonneg hs (Real.exp_pos _).le) harg
        linarith
    have hnn : g x ≤ g y := hmono Set.self_mem_Ici hle hle
    rw [hgx] at hnn; dsimp [g] at hnn; linarith
  · have hanti : AntitoneOn g (Set.Iic x) := by
      refine antitoneOn_of_deriv_nonpos (convex_Iic x) ?_ ?_ ?_
      · exact fun t _ => (hderiv t).continuousAt.continuousWithinAt
      · exact fun t _ => (hderiv t).differentiableAt.differentiableWithinAt
      · intro t ht
        rw [interior_Iic, Set.mem_Iio] at ht
        rw [(hderiv t).deriv]
        have harg : s * Real.exp (-x) ≤ s * Real.exp (-t) :=
          mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr (by linarith)) hs
        have hHle : H (s * Real.exp (-x)) ≤ H (s * Real.exp (-t)) :=
          hHmono (mul_nonneg hs (Real.exp_pos _).le) (mul_nonneg hs (Real.exp_pos _).le) harg
        linarith
    have hnn : g x ≤ g y := hanti hge Set.self_mem_Iic hge
    rw [hgx] at hnn; dsimp [g] at hnn; linarith

/-- Explicit linear lower bound on `edgeDual`: `-H(s) * y ≤ edgeDual H s y` for all `y ∈ ℝ`. -/
theorem edgeDual_ge_neg_mul {H : ℝ → ℝ} (hHcont : ContinuousOn H (Set.Ici (0 : ℝ)))
    (hHmono : MonotoneOn H (Set.Ici (0 : ℝ))) {s : ℝ} (hs : 0 ≤ s) (y : ℝ) :
    -(H s * y) ≤ edgeDual H s y := by
  have htan := edgeDual_tangent_le hHcont hHmono hs 0 y
  rw [edgeDual_zero] at htan
  simp only [neg_zero, Real.exp_zero, mul_one, zero_add, sub_zero] at htan
  linarith

theorem crowdingDual_zero {n m : ℕ} (H : ℝ → ℝ) (v : Fin n → ℝ)
    (don acc : Fin m → Fin n) (a s : Fin m → ℝ) :
    crowdingDual H v don acc a s (fun _ => 0) = 0 := by
  unfold crowdingDual
  simp [nodeBarrier_zero, edgeDual_zero]

/-- Exact coordinatewise partial derivative of `crowdingDual`:
    `∂/∂u_j Ψ(u) = v_j e^{2 u_j} - L_j(u)`. -/
theorem crowdingDual_hasPartialDerivAt {n m : ℕ} {H : ℝ → ℝ}
    (hHcont : ContinuousOn H (Set.Ici (0 : ℝ)))
    (v : Fin n → ℝ) (don acc : Fin m → Fin n) (a s : Fin m → ℝ) (hs : ∀ e, 0 ≤ s e)
    (u : Fin n → ℝ) (j : Fin n) :
    HasDerivAt (fun t : ℝ => crowdingDual H v don acc a s (Function.update u j t))
      (v j * Real.exp (2 * u j) - siteLoad H don acc a s u j) (u j) := by
  unfold crowdingDual
  have hnodes : HasDerivAt
      (fun t : ℝ => ∑ k : Fin n, nodeBarrier (v k) (Function.update u j t k))
      (∑ k : Fin n, if k = j then v j * Real.exp (2 * u j) else 0) (u j) := by
    refine HasDerivAt.fun_sum fun k _ => ?_
    by_cases hkj : k = j
    · subst hkj
      have heq : (fun t : ℝ => nodeBarrier (v k) (Function.update u k t k)) = nodeBarrier (v k) := by
        ext t; simp
      rw [heq, if_pos rfl]
      exact nodeBarrier_hasDerivAt (v k) (u k)
    · have heq : (fun t : ℝ => nodeBarrier (v k) (Function.update u j t k)) =
          fun _ => nodeBarrier (v k) (u k) := by
        ext t; simp [Function.update_of_ne hkj]
      rw [heq, if_neg hkj]
      exact hasDerivAt_const (u j) _
  have hnodes_val : (∑ k : Fin n, if k = j then v j * Real.exp (2 * u j) else 0) =
      v j * Real.exp (2 * u j) := by
    simp
  rw [hnodes_val] at hnodes
  have hedges : HasDerivAt
      (fun t : ℝ => ∑ e : Fin m, a e * edgeDual H (s e)
        (Function.update u j t (don e) + Function.update u j t (acc e)))
      (∑ e : Fin m, -(a e * ((if don e = j then (1 : ℝ) else 0) + (if acc e = j then (1 : ℝ) else 0)) *
        H (s e * Real.exp (-(u (don e) + u (acc e)))))) (u j) := by
    refine HasDerivAt.fun_sum fun e _ => ?_
    have hdon : HasDerivAt (fun t : ℝ => Function.update u j t (don e))
        (if don e = j then (1 : ℝ) else 0) (u j) := by
      by_cases hd : don e = j
      · rw [hd, if_pos rfl]
        have : (fun t : ℝ => Function.update u j t j) = id := by ext t; simp
        rw [this]; exact hasDerivAt_id (u j)
      · rw [if_neg hd]
        have : (fun t : ℝ => Function.update u j t (don e)) = fun _ => u (don e) := by
          ext t; simp [Function.update_of_ne hd]
        rw [this]; exact hasDerivAt_const (u j) _
    have hacc : HasDerivAt (fun t : ℝ => Function.update u j t (acc e))
        (if acc e = j then (1 : ℝ) else 0) (u j) := by
      by_cases ha : acc e = j
      · rw [ha, if_pos rfl]
        have : (fun t : ℝ => Function.update u j t j) = id := by ext t; simp
        rw [this]; exact hasDerivAt_id (u j)
      · rw [if_neg ha]
        have : (fun t : ℝ => Function.update u j t (acc e)) = fun _ => u (acc e) := by
          ext t; simp [Function.update_of_ne ha]
        rw [this]; exact hasDerivAt_const (u j) _
    have harg : HasDerivAt
        (fun t : ℝ => Function.update u j t (don e) + Function.update u j t (acc e))
        ((if don e = j then (1 : ℝ) else 0) + (if acc e = j then (1 : ℝ) else 0)) (u j) :=
      hdon.add hacc
    have hval : Function.update u j (u j) (don e) + Function.update u j (u j) (acc e) =
        u (don e) + u (acc e) := by simp
    have hcomp := (edgeDual_hasDerivAt hHcont (hs e) (u (don e) + u (acc e)))
    have hcomp' : HasDerivAt
        (fun t : ℝ => edgeDual H (s e) (Function.update u j t (don e) + Function.update u j t (acc e)))
        (-(H (s e * Real.exp (-(u (don e) + u (acc e))))) *
          ((if don e = j then (1 : ℝ) else 0) + (if acc e = j then (1 : ℝ) else 0))) (u j) := by
      have h0 : HasDerivAt
          (edgeDual H (s e))
          (-(H (s e * Real.exp (-(u (don e) + u (acc e))))))
          (Function.update u j (u j) (don e) + Function.update u j (u j) (acc e)) := by
        rw [hval]; exact hcomp
      simpa [Function.comp_def] using h0.comp (u j) harg
    convert hcomp'.const_mul (a e) using 1
    ring
  convert hnodes.add hedges using 1
  unfold siteLoad
  rw [Finset.sum_neg_distrib, sub_eq_add_neg]

/-- Exact global first-order convexity (supporting-hyperplane) identity for `crowdingDual`,
    with STRICT inequality whenever `w ≠ u`! -/
theorem crowdingDual_tangent_lt {n m : ℕ} {H : ℝ → ℝ}
    (hHcont : ContinuousOn H (Set.Ici (0 : ℝ)))
    (hHmono : MonotoneOn H (Set.Ici (0 : ℝ)))
    {v : Fin n → ℝ} (hv : ∀ j, 0 < v j)
    (don acc : Fin m → Fin n) {a s : Fin m → ℝ}
    (ha : ∀ e, 0 ≤ a e) (hs : ∀ e, 0 ≤ s e)
    {u w : Fin n → ℝ} (hne : u ≠ w) :
    crowdingDual H v don acc a s u +
      ∑ j : Fin n, (v j * Real.exp (2 * u j) - siteLoad H don acc a s u j) * (w j - u j) <
    crowdingDual H v don acc a s w := by
  have hex : ∃ j₀ : Fin n, u j₀ ≠ w j₀ := by
    by_contra h
    push Not at h
    exact hne (funext h)
  rcases hex with ⟨j₀, hj₀⟩
  have hnodes :
      (∑ j : Fin n, (nodeBarrier (v j) (u j) + v j * Real.exp (2 * u j) * (w j - u j))) <
      ∑ j : Fin n, nodeBarrier (v j) (w j) := by
    refine Finset.sum_lt_sum (fun j _ => nodeBarrier_tangent_le (hv j)) ?_
    exact ⟨j₀, Finset.mem_univ j₀, nodeBarrier_tangent_lt (hv j₀) hj₀⟩
  have hedges :
      (∑ e : Fin m, a e * (edgeDual H (s e) (u (don e) + u (acc e)) +
        (-(H (s e * Real.exp (-(u (don e) + u (acc e)))))) *
          ((w (don e) + w (acc e)) - (u (don e) + u (acc e))))) ≤
      ∑ e : Fin m, a e * edgeDual H (s e) (w (don e) + w (acc e)) := by
    refine Finset.sum_le_sum fun e _ => ?_
    exact mul_le_mul_of_nonneg_left
      (edgeDual_tangent_le hHcont hHmono (hs e) (u (don e) + u (acc e)) (w (don e) + w (acc e)))
      (ha e)
  have hcross :
      (∑ j : Fin n, siteLoad H don acc a s u j * (w j - u j)) =
      ∑ e : Fin m, a e * H (s e * Real.exp (-(u (don e) + u (acc e)))) *
        ((w (don e) + w (acc e)) - (u (don e) + u (acc e))) := by
    unfold siteLoad
    simp_rw [Finset.sum_mul]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun e _ => ?_
    have hsplit : ∀ j : Fin n,
        a e * ((if don e = j then (1 : ℝ) else 0) + (if acc e = j then (1 : ℝ) else 0)) *
          H (s e * Real.exp (-(u (don e) + u (acc e)))) * (w j - u j) =
        (if don e = j then a e * H (s e * Real.exp (-(u (don e) + u (acc e)))) * (w j - u j) else 0) +
        (if acc e = j then a e * H (s e * Real.exp (-(u (don e) + u (acc e)))) * (w j - u j) else 0) := by
      intro j
      split_ifs <;> ring
    simp_rw [hsplit, Finset.sum_add_distrib, Finset.sum_ite_eq]
    simp only [Finset.mem_univ, ↓reduceIte]
    ring
  have hlin :
      crowdingDual H v don acc a s u +
        ∑ j : Fin n, (v j * Real.exp (2 * u j) - siteLoad H don acc a s u j) * (w j - u j) =
      (∑ j : Fin n, (nodeBarrier (v j) (u j) + v j * Real.exp (2 * u j) * (w j - u j))) +
      (∑ e : Fin m, a e * (edgeDual H (s e) (u (don e) + u (acc e)) +
        (-(H (s e * Real.exp (-(u (don e) + u (acc e)))))) *
          ((w (don e) + w (acc e)) - (u (don e) + u (acc e))))) := by
    unfold crowdingDual
    have hsub :
        (∑ j : Fin n, (v j * Real.exp (2 * u j) - siteLoad H don acc a s u j) * (w j - u j)) =
        (∑ j : Fin n, v j * Real.exp (2 * u j) * (w j - u j)) -
        (∑ j : Fin n, siteLoad H don acc a s u j * (w j - u j)) := by
      rw [← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun j _ => by ring
    rw [hsub, hcross]
    simp_rw [Finset.sum_add_distrib]
    have hedge_rw :
        (∑ e : Fin m, a e * (edgeDual H (s e) (u (don e) + u (acc e)) +
          (-(H (s e * Real.exp (-(u (don e) + u (acc e)))))) *
            ((w (don e) + w (acc e)) - (u (don e) + u (acc e))))) =
        (∑ e : Fin m, a e * edgeDual H (s e) (u (don e) + u (acc e))) -
        (∑ e : Fin m, a e * H (s e * Real.exp (-(u (don e) + u (acc e)))) *
          ((w (don e) + w (acc e)) - (u (don e) + u (acc e)))) := by
      rw [← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun e _ => by ring
    rw [hedge_rw]
    ring
  rw [hlin]
  unfold crowdingDual
  linarith

/-- `crowdingDual` is STRICTLY CONVEX on ALL of `ℝ^n` (hence on the closed convex orthant `ℝ≥0^n`). -/
theorem crowdingDual_strictConvexOn {n m : ℕ} {H : ℝ → ℝ}
    (hHcont : ContinuousOn H (Set.Ici (0 : ℝ)))
    (hHmono : MonotoneOn H (Set.Ici (0 : ℝ)))
    {v : Fin n → ℝ} (hv : ∀ j, 0 < v j)
    (don acc : Fin m → Fin n) {a s : Fin m → ℝ}
    (ha : ∀ e, 0 ≤ a e) (hs : ∀ e, 0 ≤ s e) :
    StrictConvexOn ℝ Set.univ (crowdingDual H v don acc a s) := by
  refine ⟨convex_univ, ?_⟩
  intro x _ y _ hxy p q hp hq hpq
  let mid : Fin n → ℝ := p • x + q • y
  have hxm : mid ≠ x := by
    intro h
    apply hxy
    funext j
    have hj := congrFun h j
    simp only [mid, Pi.add_apply, Pi.smul_apply, smul_eq_mul] at hj
    have hq0 : q ≠ 0 := hq.ne'
    have hmul : q * (y j - x j) = 0 := by linear_combination hj - x j * hpq
    have hdiff : y j - x j = 0 := (mul_eq_zero.mp hmul).resolve_left hq0
    linarith
  have hym : mid ≠ y := by
    intro h
    apply hxy
    funext j
    have hj := congrFun h j
    simp only [mid, Pi.add_apply, Pi.smul_apply, smul_eq_mul] at hj
    have hp0 : p ≠ 0 := hp.ne'
    have hmul : p * (x j - y j) = 0 := by linear_combination hj - y j * hpq
    have hdiff : x j - y j = 0 := (mul_eq_zero.mp hmul).resolve_left hp0
    linarith
  have h1 := crowdingDual_tangent_lt hHcont hHmono hv don acc ha hs hxm
  have h2 := crowdingDual_tangent_lt hHcont hHmono hv don acc ha hs hym
  have hsum :
      p * (∑ j : Fin n, (v j * Real.exp (2 * mid j) - siteLoad H don acc a s mid j) * (x j - mid j)) +
      q * (∑ j : Fin n, (v j * Real.exp (2 * mid j) - siteLoad H don acc a s mid j) * (y j - mid j)) = 0 := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_eq_zero fun j _ => ?_
    have hcomb : p * (x j - mid j) + q * (y j - mid j) = 0 := by
      simp only [mid, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
      linear_combination -(p * x j + q * y j) * hpq
    calc p * ((v j * Real.exp (2 * mid j) - siteLoad H don acc a s mid j) * (x j - mid j)) +
         q * ((v j * Real.exp (2 * mid j) - siteLoad H don acc a s mid j) * (y j - mid j))
        = (v j * Real.exp (2 * mid j) - siteLoad H don acc a s mid j) *
          (p * (x j - mid j) + q * (y j - mid j)) := by ring
      _ = 0 := by rw [hcomb, mul_zero]
  simp only [smul_eq_mul]
  have hp1 := mul_lt_mul_of_pos_left h1 hp
  have hq2 := mul_lt_mul_of_pos_left h2 hq
  have hmid_eq :
      p * crowdingDual H v don acc a s mid + q * crowdingDual H v don acc a s mid =
      crowdingDual H v don acc a s mid := by
    linear_combination crowdingDual H v don acc a s mid * hpq
  change crowdingDual H v don acc a s mid <
    p * crowdingDual H v don acc a s x + q * crowdingDual H v don acc a s y
  linarith

theorem crowdingDual_continuous {n m : ℕ} {H : ℝ → ℝ}
    (hHcont : ContinuousOn H (Set.Ici (0 : ℝ)))
    (v : Fin n → ℝ) (don acc : Fin m → Fin n) (a s : Fin m → ℝ) (hs : ∀ e, 0 ≤ s e) :
    Continuous (crowdingDual H v don acc a s) := by
  unfold crowdingDual
  refine Continuous.add ?_ ?_
  · refine continuous_finsetSum _ fun j _ => ?_
    have hnb_cont : Continuous (nodeBarrier (v j)) :=
      continuous_iff_continuousAt.mpr fun t => (nodeBarrier_hasDerivAt (v j) t).continuousAt
    exact hnb_cont.comp (continuous_apply j)
  · refine continuous_finsetSum _ fun e _ => ?_
    have hdual_cont : Continuous (edgeDual H (s e)) :=
      continuous_iff_continuousAt.mpr fun y => (edgeDual_hasDerivAt hHcont (hs e) y).continuousAt
    exact continuous_const.mul (hdual_cont.comp ((continuous_apply (don e)).add (continuous_apply (acc e))))

/-- Explicit existence and uniqueness of the global minimizer of `crowdingDual` on the closed
    nonnegative orthant `{u : Fin n → ℝ | ∀ j, 0 ≤ u j}` (via quadratic coercivity on a
    compact box + Weierstrass extreme value theorem + strict convexity). -/
theorem crowdingDual_existsUnique_minimizer {n m : ℕ} {H : ℝ → ℝ}
    (hHcont : ContinuousOn H (Set.Ici (0 : ℝ)))
    (hHmono : MonotoneOn H (Set.Ici (0 : ℝ)))
    {v : Fin n → ℝ} (hv : ∀ j, 0 < v j)
    (don acc : Fin m → Fin n) {a s : Fin m → ℝ}
    (ha : ∀ e, 0 ≤ a e) (hs : ∀ e, 0 ≤ s e) :
    ∃! uStar : Fin n → ℝ,
      (∀ j, 0 ≤ uStar j) ∧
      ∀ w : Fin n → ℝ, (∀ j, 0 ≤ w j) →
        crowdingDual H v don acc a s uStar ≤ crowdingDual H v don acc a s w := by
  let M : Fin n → ℝ := fun j =>
    ∑ e : Fin m, a e * ((if don e = j then (1 : ℝ) else 0) + (if acc e = j then (1 : ℝ) else 0)) * H (s e)
  let B : ℝ := ∑ k : Fin n, (M k) ^ 2 / (4 * v k)
  let R : Fin n → ℝ := fun j => max 0 (M j / (2 * v j)) + Real.sqrt (B / v j) + 1
  have hBnn : 0 ≤ B := Finset.sum_nonneg fun k _ => div_nonneg (sq_nonneg _) (by linarith [hv k])
  have hRpos : ∀ j, 0 < R j := fun j => by
    dsimp [R]
    have h1 : 0 ≤ max 0 (M j / (2 * v j)) := le_max_left _ _
    have h2 : 0 ≤ Real.sqrt (B / v j) := Real.sqrt_nonneg _
    linarith
  have hquad_lb : ∀ u : Fin n → ℝ, (∀ j, 0 ≤ u j) →
      (∑ j : Fin n, (v j * (u j) ^ 2 - M j * u j)) ≤ crowdingDual H v don acc a s u := by
    intro u hu
    have hnode : ∀ j : Fin n, v j * (u j) ^ 2 ≤ nodeBarrier (v j) (u j) := by
      intro j
      unfold nodeBarrier
      have h2u : 0 ≤ 2 * u j := by linarith [hu j]
      have hexp := Real.sum_le_exp_of_nonneg h2u 3
      have hexp' : 1 + 2 * u j + (2 * u j) ^ 2 / 2 ≤ Real.exp (2 * u j) := by
        simpa [Finset.sum_range_succ, Nat.factorial] using hexp
      have hstep : 2 * (u j) ^ 2 ≤ Real.exp (2 * u j) - 1 := by nlinarith [hu j]
      have hv0 : 0 ≤ v j / 2 := by linarith [hv j]
      nlinarith
    have hedge : -(∑ j : Fin n, M j * u j) ≤
        ∑ e : Fin m, a e * edgeDual H (s e) (u (don e) + u (acc e)) := by
      have hsum_eq :
          (∑ j : Fin n, M j * u j) =
          ∑ e : Fin m, a e * (H (s e) * (u (don e) + u (acc e))) := by
        dsimp [M]
        simp_rw [Finset.sum_mul]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun e _ => ?_
        have hsplit : ∀ j : Fin n,
            a e * ((if don e = j then (1 : ℝ) else 0) + (if acc e = j then (1 : ℝ) else 0)) * H (s e) * u j =
            (if don e = j then a e * H (s e) * u j else 0) +
            (if acc e = j then a e * H (s e) * u j else 0) := by
          intro j; split_ifs <;> ring
        simp_rw [hsplit, Finset.sum_add_distrib, Finset.sum_ite_eq]
        simp only [Finset.mem_univ, ↓reduceIte]
        ring
      rw [hsum_eq, ← Finset.sum_neg_distrib]
      refine Finset.sum_le_sum fun e _ => ?_
      have hle := edgeDual_ge_neg_mul hHcont hHmono (hs e) (u (don e) + u (acc e))
      have hmul := mul_le_mul_of_nonneg_left hle (ha e)
      linarith
    unfold crowdingDual
    have hnodesum : (∑ j : Fin n, v j * (u j) ^ 2) ≤ ∑ j : Fin n, nodeBarrier (v j) (u j) :=
      Finset.sum_le_sum fun j _ => hnode j
    rw [Finset.sum_sub_distrib]
    linarith
  have houtside : ∀ u : Fin n → ℝ, (∀ j, 0 ≤ u j) → (∃ j, R j < u j) →
      0 < crowdingDual H v don acc a s u := by
    intro u hu ⟨j₀, hj₀⟩
    have hcomp : ∀ k : Fin n, -(M k ^ 2 / (4 * v k)) ≤ v k * (u k) ^ 2 - M k * u k := by
      intro k
      have hvk : 0 < v k := hv k
      have hsq : 0 ≤ v k * (u k - M k / (2 * v k)) ^ 2 := mul_nonneg hvk.le (sq_nonneg _)
      have hid : v k * (u k - M k / (2 * v k)) ^ 2 =
          v k * (u k) ^ 2 - M k * u k + M k ^ 2 / (4 * v k) := by
        field_simp [hvk.ne']; ring
      linarith
    have hgt : B < v j₀ * (u j₀ - M j₀ / (2 * v j₀)) ^ 2 := by
      have hdiff : Real.sqrt (B / v j₀) + 1 < u j₀ - M j₀ / (2 * v j₀) := by
        have hmax : M j₀ / (2 * v j₀) ≤ max 0 (M j₀ / (2 * v j₀)) := le_max_right _ _
        dsimp [R] at hj₀
        linarith
      have hsqrt_nn : 0 ≤ Real.sqrt (B / v j₀) := Real.sqrt_nonneg _
      have hsq1 : B / v j₀ < (u j₀ - M j₀ / (2 * v j₀)) ^ 2 := by
        have hle : Real.sqrt (B / v j₀) < u j₀ - M j₀ / (2 * v j₀) := by linarith
        have hsq := Real.sq_sqrt (div_nonneg hBnn (hv j₀).le)
        nlinarith
      have hv0 := hv j₀
      rw [div_lt_iff₀ hv0] at hsq1
      linarith
    have hsum_gt :
        0 < ∑ k : Fin n, (v k * (u k) ^ 2 - M k * u k) := by
      have hrest :
          ∑ k ∈ Finset.univ.erase j₀, (-(M k ^ 2 / (4 * v k))) ≤
          ∑ k ∈ Finset.univ.erase j₀, (v k * (u k) ^ 2 - M k * u k) :=
        Finset.sum_le_sum fun k _ => hcomp k
      have hsplit1 := (Finset.add_sum_erase _ (fun k => v k * (u k) ^ 2 - M k * u k) (Finset.mem_univ j₀)).symm
      have hsplit2 := (Finset.add_sum_erase _ (fun k => M k ^ 2 / (4 * v k)) (Finset.mem_univ j₀)).symm
      have hid0 : v j₀ * (u j₀) ^ 2 - M j₀ * u j₀ =
          v j₀ * (u j₀ - M j₀ / (2 * v j₀)) ^ 2 - M j₀ ^ 2 / (4 * v j₀) := by
        field_simp [(hv j₀).ne']; ring
      have hnegsum : ∑ k ∈ Finset.univ.erase j₀, (-(M k ^ 2 / (4 * v k))) =
          -(∑ k ∈ Finset.univ.erase j₀, M k ^ 2 / (4 * v k)) := by
        simp [Finset.sum_neg_distrib]
      dsimp [B] at hgt
      linarith
    linarith [hquad_lb u hu]
  let K : Set (Fin n → ℝ) := Set.univ.pi (fun j => Set.Icc 0 (R j))
  have hK_compact : IsCompact K := isCompact_univ_pi fun j => isCompact_Icc
  have h0_mem : (fun _ : Fin n => (0 : ℝ)) ∈ K := fun j _ => ⟨le_rfl, (hRpos j).le⟩
  have hcont := crowdingDual_continuous hHcont v don acc a s hs
  obtain ⟨uStar, huStar_mem, huStar_min⟩ :=
    hK_compact.exists_isMinOn ⟨fun _ => 0, h0_mem⟩ hcont.continuousOn
  have huStar_nn : ∀ j, 0 ≤ uStar j := fun j => (huStar_mem j (Set.mem_univ j)).1
  have huStar_le0 : crowdingDual H v don acc a s uStar ≤ 0 := by
    have h : crowdingDual H v don acc a s uStar ≤ crowdingDual H v don acc a s (fun _ => 0) :=
      huStar_min h0_mem
    rwa [crowdingDual_zero] at h
  have huStar_global : ∀ w : Fin n → ℝ, (∀ j, 0 ≤ w j) →
      crowdingDual H v don acc a s uStar ≤ crowdingDual H v don acc a s w := by
    intro w hw
    by_cases hwK : w ∈ K
    · exact huStar_min hwK
    · have hex : ∃ j, R j < w j := by
        by_contra h
        push Not at h
        exact hwK (fun j _ => ⟨hw j, h j⟩)
      exact le_trans huStar_le0 (le_of_lt (houtside w hw hex))
  refine ⟨uStar, ⟨huStar_nn, huStar_global⟩, ?_⟩
  intro w ⟨hw_nn, hw_min⟩
  by_contra hne
  have hsc := crowdingDual_strictConvexOn hHcont hHmono hv don acc ha hs
  let mid : Fin n → ℝ := (1 / 2 : ℝ) • w + (1 / 2 : ℝ) • uStar
  have hmid_nn : ∀ j, 0 ≤ mid j := fun j => by
    simp only [mid, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    linarith [hw_nn j, huStar_nn j]
  have hlt : crowdingDual H v don acc a s mid <
      (1 / 2 : ℝ) * crowdingDual H v don acc a s w +
      (1 / 2 : ℝ) * crowdingDual H v don acc a s uStar := by
    simpa [mid, smul_eq_mul] using hsc.2 (Set.mem_univ w) (Set.mem_univ uStar) hne
      (by norm_num : (0 : ℝ) < 1 / 2) (by norm_num : (0 : ℝ) < 1 / 2) (by norm_num)
  have heq : crowdingDual H v don acc a s w = crowdingDual H v don acc a s uStar :=
    le_antisymm (hw_min uStar huStar_nn) (huStar_global w hw_nn)
  have hle : crowdingDual H v don acc a s uStar ≤ crowdingDual H v don acc a s mid :=
    huStar_global mid hmid_nn
  linarith

/-- Exact KKT equivalence: `u* ∈ ℝ≥0^n` is the global minimizer of `crowdingDual` on `ℝ≥0^n`
    if and only if every site obeys primal-dual complementarity
    `v_j e^{2 u_j} - L_j(u) ≥ 0` AND `u_j * (v_j e^{2 u_j} - L_j(u)) = 0`. -/
theorem crowdingDual_isMin_iff_kkt {n m : ℕ} {H : ℝ → ℝ}
    (hHcont : ContinuousOn H (Set.Ici (0 : ℝ)))
    (hHmono : MonotoneOn H (Set.Ici (0 : ℝ)))
    {v : Fin n → ℝ} (hv : ∀ j, 0 < v j)
    (don acc : Fin m → Fin n) {a s : Fin m → ℝ}
    (ha : ∀ e, 0 ≤ a e) (hs : ∀ e, 0 ≤ s e)
    {u : Fin n → ℝ} (hu : ∀ j, 0 ≤ u j) :
    (∀ w : Fin n → ℝ, (∀ j, 0 ≤ w j) →
      crowdingDual H v don acc a s u ≤ crowdingDual H v don acc a s w) ↔
    (∀ j : Fin n,
      0 ≤ v j * Real.exp (2 * u j) - siteLoad H don acc a s u j ∧
      u j * (v j * Real.exp (2 * u j) - siteLoad H don acc a s u j) = 0) := by
  constructor
  · intro hmin j
    let f : ℝ → ℝ := fun t => crowdingDual H v don acc a s (Function.update u j t)
    have hderiv : HasDerivAt f (v j * Real.exp (2 * u j) - siteLoad H don acc a s u j) (u j) :=
      crowdingDual_hasPartialDerivAt hHcont v don acc a s hs u j
    have hmin1d : IsMinOn f (Set.Ici (0 : ℝ)) (u j) := by
      intro t ht
      change crowdingDual H v don acc a s (Function.update u j (u j)) ≤
        crowdingDual H v don acc a s (Function.update u j t)
      rw [Function.update_eq_self]
      apply hmin
      intro k
      by_cases hkj : k = j
      · subst hkj; simpa using ht
      · simp [Function.update_of_ne hkj, hu k]
    have hge0 : 0 ≤ v j * Real.exp (2 * u j) - siteLoad H don acc a s u j := by
      by_contra hlt
      push Not at hlt
      set d := v j * Real.exp (2 * u j) - siteLoad H don acc a s u j
      have hε : 0 < (-d) / 2 := by linarith
      have ho := (hasDerivAt_iff_isLittleO.mp hderiv).bound hε
      rw [Metric.eventually_nhds_iff] at ho
      rcases ho with ⟨δ, hδ, hbound⟩
      let y : ℝ := u j + δ / 2
      have hdist : dist y (u j) < δ := by
        rw [Real.dist_eq]
        have hy : y - u j = δ / 2 := by dsimp [y]; ring
        rw [hy, abs_of_pos (by linarith)]
        linarith
      have hb := hbound hdist
      simp only [Real.norm_eq_abs, smul_eq_mul] at hb
      have hy_sub : y - u j = δ / 2 := by dsimp [y]; ring
      have habs : |δ / 2| = δ / 2 := abs_of_pos (by linarith)
      rw [hy_sub, habs] at hb
      have hupper : f y - f (u j) - δ / 2 * d ≤ (-d) / 2 * (δ / 2) := (abs_le.mp hb).2
      have hfy_lt : f y < f (u j) := by nlinarith
      have hy_mem : y ∈ Set.Ici (0 : ℝ) := by
        change 0 ≤ u j + δ / 2
        linarith [hu j]
      have hfy_ge : f (u j) ≤ f y := hmin1d hy_mem
      linarith
    refine ⟨hge0, ?_⟩
    rcases (hu j).eq_or_lt with hzero | hpos
    · rw [← hzero, zero_mul]
    · have hloc : IsLocalMin f (u j) := by
        refine hmin1d.isLocalMin ?_
        exact Filter.mem_of_superset (Ioi_mem_nhds hpos) Set.Ioi_subset_Ici_self
      have hd0 : deriv f (u j) = 0 := hloc.deriv_eq_zero
      rw [hderiv.deriv] at hd0
      rw [hd0, mul_zero]
  · intro hkkt w hw
    by_cases hwu : u = w
    · subst hwu; exact le_rfl
    · have htan := crowdingDual_tangent_lt hHcont hHmono hv don acc ha hs hwu
      have hsum_nn :
          0 ≤ ∑ j : Fin n, (v j * Real.exp (2 * u j) - siteLoad H don acc a s u j) * (w j - u j) := by
        refine Finset.sum_nonneg fun j _ => ?_
        obtain ⟨hg, hcomp⟩ := hkkt j
        have hrew : (v j * Real.exp (2 * u j) - siteLoad H don acc a s u j) * (w j - u j) =
            (v j * Real.exp (2 * u j) - siteLoad H don acc a s u j) * w j -
            u j * (v j * Real.exp (2 * u j) - siteLoad H don acc a s u j) := by ring
        rw [hrew, hcomp, sub_zero]
        exact mul_nonneg hg (hw j)
      linarith

/-- Exact KKT ↔ Stage B.1/B.2 coupled valence-crowding fixed-point equation
    `e^{-2 u_j} = valenceFactor (L_j(u)) (v_j)`! -/
theorem crowdingDual_kkt_iff_valence_fixedPoint {n m : ℕ} {H : ℝ → ℝ}
    {v : Fin n → ℝ} (hv : ∀ j, 0 < v j)
    (don acc : Fin m → Fin n) (a s : Fin m → ℝ)
    {u : Fin n → ℝ} (hu : ∀ j, 0 ≤ u j) :
    (∀ j : Fin n,
      0 ≤ v j * Real.exp (2 * u j) - siteLoad H don acc a s u j ∧
      u j * (v j * Real.exp (2 * u j) - siteLoad H don acc a s u j) = 0) ↔
    (∀ j : Fin n, Real.exp (-(2 * u j)) = valenceFactor (siteLoad H don acc a s u j) (v j)) := by
  constructor
  · intro hkkt j
    obtain ⟨hg, hcomp⟩ := hkkt j
    set L := siteLoad H don acc a s u j
    unfold valenceFactor
    rcases (hu j).eq_or_lt with hzero | hpos
    · have hu0 : u j = 0 := hzero.symm
      rw [hu0] at hg ⊢
      simp only [mul_zero, neg_zero, Real.exp_zero, mul_one] at hg ⊢
      split_ifs with hL
      · rfl
      · have hLp : 0 < L := lt_of_not_ge hL
        have h1 : 1 ≤ v j / L := (one_le_div hLp).mpr (by linarith)
        exact (min_eq_left h1).symm
    · have heq : v j * Real.exp (2 * u j) = L := by
        have h0 := (mul_eq_zero.mp hcomp).resolve_left hpos.ne'
        linarith
      have hLp : 0 < L := by rw [← heq]; exact mul_pos (hv j) (Real.exp_pos _)
      rw [if_neg (not_le.mpr hLp)]
      have hlt1 : Real.exp (-(2 * u j)) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
      have hdiv : v j / L = Real.exp (-(2 * u j)) := by
        rw [← heq, Real.exp_neg]
        field_simp [(hv j).ne', (Real.exp_pos (2 * u j)).ne']
      rw [hdiv, min_eq_right hlt1.le]
  · intro hfp j
    have hj := hfp j
    set L := siteLoad H don acc a s u j
    unfold valenceFactor at hj
    by_cases hL : L ≤ 0
    · rw [if_pos hL] at hj
      have hu0 : u j = 0 := by
        have h0 : -(2 * u j) = 0 := Real.exp_injective (by simpa [Real.exp_zero] using hj)
        linarith
      rw [hu0]
      simp only [mul_zero, Real.exp_zero, mul_one, zero_mul, and_true]
      linarith [hv j]
    · have hLp : 0 < L := lt_of_not_ge hL
      rw [if_neg hL] at hj
      by_cases hle : L ≤ v j
      · have h1 : 1 ≤ v j / L := (one_le_div hLp).mpr hle
        rw [min_eq_left h1] at hj
        have hu0 : u j = 0 := by
          have h0 : -(2 * u j) = 0 := Real.exp_injective (by simpa [Real.exp_zero] using hj)
          linarith
        rw [hu0]
        simp only [mul_zero, Real.exp_zero, mul_one, zero_mul, and_true]
        linarith
      · push Not at hle
        have hlt : v j / L < 1 := (div_lt_one hLp).mpr hle
        rw [min_eq_right hlt.le] at hj
        have heq : v j * Real.exp (2 * u j) = L := by
          have hinv : Real.exp (-(2 * u j)) * Real.exp (2 * u j) = 1 := by
            rw [← Real.exp_add]; simp
          calc v j * Real.exp (2 * u j)
              = L * (v j / L) * Real.exp (2 * u j) := by field_simp [hLp.ne']
            _ = L * (Real.exp (-(2 * u j)) * Real.exp (2 * u j)) := by rw [← hj]; ring
            _ = L := by rw [hinv, mul_one]
        rw [heq, sub_self, mul_zero]
        exact ⟨le_rfl, rfl⟩

/-- **Headline Theorem 1A — Unique Existence of Coupled Pre-Cap Valence Crowding Equilibrium
    (Identically Valid for Both Living `CliffordCLR` and Frozen Static `dK/dt = 0`):**
    Under ANY continuous monotone response `H : ℝ → ℝ≥0`, there exists a UNIQUE vector
    `u* ∈ ℝ≥0^n` (equivalently `φ* ∈ (0, 1]^n` via `φ*_j = e^{-2 u*_j}`) satisfying the
    exact coupled valence-crowding fixed-point equation, and it is the unique global minimizer
    of the strictly convex dual `crowdingDual`. -/
theorem crowdingDual_existsUnique_valence_fixedPoint {n m : ℕ} {H : ℝ → ℝ}
    (hHcont : ContinuousOn H (Set.Ici (0 : ℝ)))
    (hHmono : MonotoneOn H (Set.Ici (0 : ℝ)))
    {v : Fin n → ℝ} (hv : ∀ j, 0 < v j)
    (don acc : Fin m → Fin n) {a s : Fin m → ℝ}
    (ha : ∀ e, 0 ≤ a e) (hs : ∀ e, 0 ≤ s e) :
    ∃! uStar : Fin n → ℝ,
      (∀ j, 0 ≤ uStar j) ∧
      (∀ j, Real.exp (-(2 * uStar j)) = valenceFactor (siteLoad H don acc a s uStar j) (v j)) := by
  obtain ⟨uStar, ⟨huStar_nn, huStar_min⟩, huStar_uniq⟩ :=
    crowdingDual_existsUnique_minimizer hHcont hHmono hv don acc ha hs
  refine ⟨uStar, ⟨huStar_nn, ?_⟩, ?_⟩
  · exact (crowdingDual_kkt_iff_valence_fixedPoint hv don acc a s huStar_nn).mp
      ((crowdingDual_isMin_iff_kkt hHcont hHmono hv don acc ha hs huStar_nn).mp huStar_min)
  · intro u ⟨hu_nn, hu_fp⟩
    apply huStar_uniq
    refine ⟨hu_nn, ?_⟩
    exact (crowdingDual_isMin_iff_kkt hHcont hHmono hv don acc ha hs hu_nn).mpr
      ((crowdingDual_kkt_iff_valence_fixedPoint hv don acc a s hu_nn).mpr hu_fp)

/-- **Headline Theorem 1B — Exact Living-vs-Frozen Envelope-Theorem Tangency & Clipped Left-Derivative
    Match on `Module 99` `edgeClrPotential`:**
    Along any differentiable living equilibrium branch `K(c)` passing through `K(c_0) = K_* > 0`
    solving `alignedCliffordCLR_U1 η r c_0 K_* = 0`:
    1. Living and frozen potentials coincide at `c_0`: `V_liv(c_0) = V_frz(c_0) < 0`;
    2. Their first derivatives wrt alignment `c` are IDENTICAL: `V'_liv(c_0) = V'_frz(c_0) = -log I_0(K_*)`;
    3. The unclipped normalized responses `H_L_raw(s) = V_liv(s c_0) / V_bulk` and
       `H_F_raw(s) = V_frz(s c_0) / V_bulk` have identical positive slope
       `slope = -c_0 log I_0(K_*) / V_bulk > 0` at `s = 1`, AND the `[0, 1]`-clipped responses
       `H_L_clip(s) = min 1 (max 0 (H_L_raw s))`, `H_F_clip(s) = min 1 (max 0 (H_F_raw s))`
       (matching `clr_hbond_satisfaction`) have identical **left derivative** `slope > 0` on
       `Set.Iic 1` at the physical endpoint `s = 1` (while their right derivative is `0`);
    4. At every `c > 0` carrying a positive equilibrium `K(c) > 0` with `K(c) ≠ K_*`,
       living strictly dominates frozen (`V_liv(c) < V_frz(c)`). -/
theorem living_vs_frozen_clr_envelope_tangency {η r c0 Kstar : ℝ}
    (hη : 0 < η) (hr : 0 < r) (hc0 : 0 < c0) (hKs : 0 < Kstar)
    (heq0 : alignedCliffordCLR_U1 η r c0 Kstar = 0)
    (K : ℝ → ℝ) {K' : ℝ} (hK0 : K c0 = Kstar) (hKd : HasDerivAt K K' c0) :
    let V_liv : ℝ → ℝ := fun c => edgeClrPotential r c (K c)
    let V_frz : ℝ → ℝ := fun c => edgeClrPotential r c Kstar
    let V_bulk : ℝ := edgeClrPotential r c0 Kstar
    let H_L_raw : ℝ → ℝ := fun s => V_liv (s * c0) / V_bulk
    let H_F_raw : ℝ → ℝ := fun s => V_frz (s * c0) / V_bulk
    let H_L_clip : ℝ → ℝ := fun s => min 1 (max 0 (H_L_raw s))
    let H_F_clip : ℝ → ℝ := fun s => min 1 (max 0 (H_F_raw s))
    let slope : ℝ := -(c0 * Real.log (I0 Kstar)) / V_bulk
    V_liv c0 = V_frz c0 ∧
    V_liv c0 < 0 ∧
    HasDerivAt V_liv (-Real.log (I0 Kstar)) c0 ∧
    HasDerivAt V_frz (-Real.log (I0 Kstar)) c0 ∧
    0 < slope ∧
    H_L_raw 1 = 1 ∧ H_F_raw 1 = 1 ∧
    HasDerivAt H_L_raw slope 1 ∧
    HasDerivAt H_F_raw slope 1 ∧
    HasDerivWithinAt H_L_clip slope (Set.Iic 1) 1 ∧
    HasDerivWithinAt H_F_clip slope (Set.Iic 1) 1 ∧
    (∀ c : ℝ, 0 < c → 0 < K c → alignedCliffordCLR_U1 η r c (K c) = 0 →
      K c ≠ Kstar → V_liv c < V_frz c) := by
  intro V_liv V_frz V_bulk H_L_raw H_F_raw H_L_clip H_F_clip slope
  have hval : V_liv c0 = V_frz c0 := by dsimp [V_liv, V_frz]; rw [hK0]
  have hneg : V_liv c0 < 0 := by
    rw [hval]
    exact (edgeClrPotential_unique_min_supercrit hη hr hc0 hKs heq0).2
  have hVb_neg : V_bulk < 0 := by simpa [V_bulk, V_frz, hval] using hneg
  have hVb_ne : V_bulk ≠ 0 := hVb_neg.ne
  have hfrz_d : HasDerivAt V_frz (-Real.log (I0 Kstar)) c0 := by
    dsimp [V_frz]
    unfold edgeClrPotential
    have h1 : HasDerivAt (fun _ : ℝ => Kstar ^ 2 / r) 0 c0 := hasDerivAt_const c0 _
    have h2 : HasDerivAt (fun c : ℝ => c * Real.log (I0 Kstar)) (Real.log (I0 Kstar)) c0 := by
      simpa using (hasDerivAt_id c0).mul_const (Real.log (I0 Kstar))
    convert h1.sub h2 using 1
    ring
  have hliv_d : HasDerivAt V_liv (-Real.log (I0 Kstar)) c0 := by
    dsimp [V_liv]
    unfold edgeClrPotential
    have hK2 : HasDerivAt (fun c : ℝ => (K c) ^ 2 / r) (2 * Kstar / r * K') c0 := by
      have hsq : HasDerivAt (fun c : ℝ => (K c) ^ 2) (2 * Kstar * K') c0 := by
        convert hKd.pow 2 using 1
        rw [hK0]; ring
      convert hsq.div_const r using 1
      ring
    have hlogK : HasDerivAt (fun c : ℝ => Real.log (I0 (K c))) (R0 Kstar * K') c0 := by
      have h0 : HasDerivAt (fun k => Real.log (I0 k)) (R0 Kstar) (K c0) := by
        rw [hK0]; exact hasDerivAt_log_I0 Kstar
      simpa [Function.comp_def] using h0.comp c0 hKd
    have hprod : HasDerivAt (fun c : ℝ => c * Real.log (I0 (K c)))
        (1 * Real.log (I0 Kstar) + c0 * (R0 Kstar * K')) c0 := by
      convert (hasDerivAt_id c0).mul hlogK using 1
      simp [hK0]
    have hsub := hK2.sub hprod
    have hstat : 2 * Kstar / r - c0 * R0 Kstar = 0 := by
      unfold alignedCliffordCLR_U1 at heq0
      rw [R_U1_eq_R0] at heq0
      have h0 := (mul_eq_zero.mp heq0).resolve_left hη.ne'
      linarith
    convert hsub using 1
    linear_combination -(K' * hstat)
  have hslope_pos : 0 < slope := by
    dsimp [slope]
    have hlog : 0 < Real.log (I0 Kstar) := log_I0_pos hKs
    have hnum : -(c0 * Real.log (I0 Kstar)) < 0 := by nlinarith
    exact div_pos_of_neg_of_neg hnum hVb_neg
  have hHL1 : H_L_raw 1 = 1 := by
    dsimp [H_L_raw, V_liv, V_bulk]
    rw [one_mul, hK0, div_self hVb_ne]
  have hHF1 : H_F_raw 1 = 1 := by
    dsimp [H_F_raw, V_frz, V_bulk]
    rw [one_mul, div_self hVb_ne]
  have hsc : HasDerivAt (fun s : ℝ => s * c0) c0 1 := by
    simpa using (hasDerivAt_id (1 : ℝ)).mul_const c0
  have hHL_d : HasDerivAt H_L_raw slope 1 := by
    have hcomp : HasDerivAt (fun s : ℝ => V_liv (s * c0)) (-Real.log (I0 Kstar) * c0) 1 := by
      have h0 : HasDerivAt V_liv (-Real.log (I0 Kstar)) (1 * c0) := by rwa [one_mul]
      simpa [Function.comp_def] using h0.comp 1 hsc
    convert hcomp.div_const V_bulk using 1
    dsimp [slope]; ring
  have hHF_d : HasDerivAt H_F_raw slope 1 := by
    have hcomp : HasDerivAt (fun s : ℝ => V_frz (s * c0)) (-Real.log (I0 Kstar) * c0) 1 := by
      have h0 : HasDerivAt V_frz (-Real.log (I0 Kstar)) (1 * c0) := by rwa [one_mul]
      simpa [Function.comp_def] using h0.comp 1 hsc
    convert hcomp.div_const V_bulk using 1
    dsimp [slope]; ring
  have hclip_left : ∀ (H : ℝ → ℝ), H 1 = 1 → HasDerivAt H slope 1 →
      HasDerivWithinAt (fun s => min 1 (max 0 (H s))) slope (Set.Iic 1) 1 := by
    intro H hH1 hHd
    have hε : 0 < slope / 2 := by linarith
    have ho := (hasDerivAt_iff_isLittleO.mp hHd).bound hε
    rw [Metric.eventually_nhds_iff] at ho
    rcases ho with ⟨δ1, hδ1, hbound⟩
    have hpos_ev : ∀ᶠ s in nhds (1 : ℝ), 0 < H s :=
      hHd.continuousAt.eventually (Ioi_mem_nhds (by linarith : (0 : ℝ) < H 1))
    rw [Metric.eventually_nhds_iff] at hpos_ev
    rcases hpos_ev with ⟨δ2, hδ2, hpos⟩
    let δ := min δ1 δ2
    have hδ : 0 < δ := lt_min hδ1 hδ2
    have hev : (fun s => min 1 (max 0 (H s))) =ᶠ[nhdsWithin 1 (Set.Iic 1)] H := by
      refine Filter.eventuallyEq_iff_exists_mem.mpr ?_
      refine ⟨Set.Iic (1 : ℝ) ∩ Metric.ball (1 : ℝ) δ,
        inter_mem_nhdsWithin (Set.Iic (1 : ℝ)) (Metric.ball_mem_nhds (1 : ℝ) hδ), ?_⟩
      intro s ⟨hs_le, hs_ball⟩
      have hd1 : dist s 1 < δ1 := lt_of_lt_of_le (Metric.mem_ball.mp hs_ball) (min_le_left _ _)
      have hd2 : dist s 1 < δ2 := lt_of_lt_of_le (Metric.mem_ball.mp hs_ball) (min_le_right _ _)
      have hHs_pos : 0 < H s := hpos hd2
      have hb := hbound hd1
      simp only [Real.norm_eq_abs, smul_eq_mul, hH1] at hb
      have habs : |s - 1| = 1 - s := by
        rw [abs_of_nonpos (by linarith [Set.mem_Iic.mp hs_le])]; ring
      rw [habs] at hb
      have hupper : H s - 1 - (s - 1) * slope ≤ slope / 2 * (1 - s) := (abs_le.mp hb).2
      have hHs_le1 : H s ≤ 1 := by nlinarith [Set.mem_Iic.mp hs_le]
      dsimp only
      rw [max_eq_right hHs_pos.le, min_eq_right hHs_le1]
    exact hHd.hasDerivWithinAt.congr_of_eventuallyEq hev (by simp [hH1])
  refine ⟨hval, hneg, hliv_d, hfrz_d, hslope_pos, hHL1, hHF1, hHL_d, hHF_d,
    hclip_left H_L_raw hHL1 hHL_d, hclip_left H_F_raw hHF1 hHF_d, ?_⟩
  intro c hc hKc heqc hne
  exact (edgeClrPotential_unique_min_supercrit hη hr hc hKc heqc).1 Kstar hKs.le hne.symm

-- ============================================================================
-- Section 2: Two-Submanifold (SC ⊔ BB) Gauss-Born Electrostatic Reciprocity
-- ============================================================================

/-- Zero-parameter Gauss-flux Born dielectric screening fraction `f_Born(b; κ) = b / (κ(1-b) + b)`. -/
def gaussBorn (κ b : ℝ) : ℝ :=
  b / (κ * (1 - b) + b)

/-- Per-site occlusion-compensated Gauss-Born desolvation energy `d * f_Born(b * (1 - I); κ)`. -/
def siteDesolv (κ d b sat : ℝ) : ℝ :=
  d * gaussBorn κ (b * (1 - sat))

/-- One-sided side-chain-only electrostatic desolvation energy `∑_{i ∈ SC} siteDesolv`. -/
def scOnlyElectrostatic {SC : Type*} [Fintype SC] (κ : ℝ) (dSC bSC satSC : SC → ℝ) : ℝ :=
  ∑ i : SC, siteDesolv κ (dSC i) (bSC i) (satSC i)

/-- Full two-submanifold (`SC ⊔ BB`) reciprocal electrostatic desolvation energy. -/
def twoSubmanifoldElectrostatic {SC BB : Type*} [Fintype SC] [Fintype BB] (κ : ℝ)
    (dSC bSC satSC : SC → ℝ) (dBB bBB satBB : BB → ℝ) : ℝ :=
  (∑ i : SC, siteDesolv κ (dSC i) (bSC i) (satSC i)) +
    ∑ j : BB, siteDesolv κ (dBB j) (bBB j) (satBB j)

lemma gaussBorn_denom_pos {κ b : ℝ} (hκ : 0 < κ) (hb0 : 0 ≤ b) (hb1 : b ≤ 1) :
    0 < κ * (1 - b) + b := by
  by_cases h1 : b = 1
  · subst h1; norm_num
  · have hlt : 0 < 1 - b := by linarith [lt_of_le_of_ne hb1 h1]
    have hprod : 0 < κ * (1 - b) := mul_pos hκ hlt
    linarith

lemma gaussBorn_zero (κ : ℝ) : gaussBorn κ 0 = 0 := by
  unfold gaussBorn; simp

lemma gaussBorn_pos {κ b : ℝ} (hκ : 0 < κ) (hb0 : 0 < b) (hb1 : b ≤ 1) :
    0 < gaussBorn κ b :=
  div_pos hb0 (gaussBorn_denom_pos hκ hb0.le hb1)

lemma gaussBorn_nonneg {κ b : ℝ} (hκ : 0 < κ) (hb0 : 0 ≤ b) (hb1 : b ≤ 1) :
    0 ≤ gaussBorn κ b :=
  div_nonneg hb0 (gaussBorn_denom_pos hκ hb0 hb1).le

lemma gaussBorn_strictMono {κ b1 b2 : ℝ} (hκ : 0 < κ)
    (hb10 : 0 ≤ b1) (hb21 : b2 ≤ 1) (h12 : b1 < b2) :
    gaussBorn κ b1 < gaussBorn κ b2 := by
  unfold gaussBorn
  have hd1 := gaussBorn_denom_pos hκ hb10 (le_trans h12.le hb21)
  have hd2 := gaussBorn_denom_pos hκ (le_trans hb10 h12.le) hb21
  rw [div_lt_div_iff₀ hd1 hd2]
  have hdiff : b2 * (κ * (1 - b1) + b1) - b1 * (κ * (1 - b2) + b2) = κ * (b2 - b1) := by ring
  nlinarith [mul_pos hκ (sub_pos.mpr h12)]

theorem twoSubmanifold_zero_surface_overforgiveness {SC BB : Type*} [Fintype SC] [Fintype BB]
    (κ : ℝ) (dSC satSC : SC → ℝ) (dBB satBB : BB → ℝ) :
    twoSubmanifoldElectrostatic κ dSC (fun _ => 0) satSC dBB (fun _ => 0) satBB = 0 := by
  unfold twoSubmanifoldElectrostatic siteDesolv
  simp [gaussBorn_zero]

theorem twoSubmanifold_nonneg {SC BB : Type*} [Fintype SC] [Fintype BB]
    {κ : ℝ} (hκ : 0 < κ)
    (dSC bSC satSC : SC → ℝ) (dBB bBB satBB : BB → ℝ)
    (hdSC : ∀ i, 0 ≤ dSC i) (hbSC0 : ∀ i, 0 ≤ bSC i) (hbSC1 : ∀ i, bSC i ≤ 1)
    (hsSC0 : ∀ i, 0 ≤ satSC i) (hsSC1 : ∀ i, satSC i ≤ 1)
    (hdBB : ∀ j, 0 ≤ dBB j) (hbBB0 : ∀ j, 0 ≤ bBB j) (hbBB1 : ∀ j, bBB j ≤ 1)
    (hsBB0 : ∀ j, 0 ≤ satBB j) (hsBB1 : ∀ j, satBB j ≤ 1) :
    0 ≤ twoSubmanifoldElectrostatic κ dSC bSC satSC dBB bBB satBB := by
  unfold twoSubmanifoldElectrostatic siteDesolv
  refine add_nonneg (Finset.sum_nonneg fun i _ => ?_) (Finset.sum_nonneg fun j _ => ?_)
  · exact mul_nonneg (hdSC i) (gaussBorn_nonneg hκ (mul_nonneg (hbSC0 i) (by linarith [hsSC1 i]))
      (by nlinarith [hbSC0 i, hbSC1 i, hsSC0 i, hsSC1 i]))
  · exact mul_nonneg (hdBB j) (gaussBorn_nonneg hκ (mul_nonneg (hbBB0 j) (by linarith [hsBB1 j]))
      (by nlinarith [hbBB0 j, hbBB1 j, hsBB0 j, hsBB1 j]))

/-- **Headline Theorem 2 — Exact Two-Submanifold (`SC ⊔ BB`) H-Bond Desolvation Reciprocity:**
    Consider moving a single side-chain site `i₀` from solvent exposure (`b_SC i₀ = 0`) to a
    buried H-bonded pocket (`b'_SC i₀ > 0`) where it forms an `SC–BB` H-bond that increases
    the satisfaction of a buried backbone site `j₀` (`b_BB j₀ > 0`, `sat_BB j₀ < sat'_BB j₀`)
    while all other sites remain unchanged:
    1. The backbone desolvation relief `Δ_BB = siteDesolv(j₀, sat) - siteDesolv(j₀, sat')` is
       STRICTLY POSITIVE;
    2. Under one-sided `SC`-only accounting, the move is NEVER electrostatically rewarded
       (`ΔE_{SC-only} ≥ 0`, and strictly `> 0` whenever `sat'_SC i₀ < 1`);
    3. Under full `SC ⊔ BB` accounting, `ΔE_{SC+BB} = ΔE_{SC-only} - Δ_BB < ΔE_{SC-only}`,
       and the move is STRICTLY REWARDED (`ΔE_{SC+BB} < 0`) whenever `Δ_BB` exceeds the
       residual side-chain desolvation (in particular unconditionally when `sat'_SC i₀ = 1`)! -/
theorem twoSubmanifold_sc_bb_hbond_desolvation_reciprocity
    {SC BB : Type*} [Fintype SC] [Fintype BB] [DecidableEq SC] [DecidableEq BB]
    {κ : ℝ} (hκ : 0 < κ)
    (dSC bSC satSC : SC → ℝ) (dBB bBB satBB : BB → ℝ)
    (i₀ : SC) (j₀ : BB) (bSC' satSC' satBB' : ℝ)
    (hdi : 0 < dSC i₀) (hbSC0 : bSC i₀ = 0)
    (hbSC'0 : 0 < bSC') (hbSC'1 : bSC' ≤ 1)
    (hsatSC'0 : 0 ≤ satSC') (hsatSC'1 : satSC' ≤ 1)
    (hdj : 0 < dBB j₀) (hbBB0 : 0 < bBB j₀) (hbBB1 : bBB j₀ ≤ 1)
    (hsatBB0 : 0 ≤ satBB j₀) (hsatBBlt : satBB j₀ < satBB') (hsatBB'1 : satBB' ≤ 1) :
    let bSC_new := Function.update bSC i₀ bSC'
    let satSC_new := Function.update satSC i₀ satSC'
    let satBB_new := Function.update satBB j₀ satBB'
    let Δ_SC := scOnlyElectrostatic κ dSC bSC_new satSC_new - scOnlyElectrostatic κ dSC bSC satSC
    let Δ_BB := siteDesolv κ (dBB j₀) (bBB j₀) (satBB j₀) - siteDesolv κ (dBB j₀) (bBB j₀) satBB'
    let Δ_tot := twoSubmanifoldElectrostatic κ dSC bSC_new satSC_new dBB bBB satBB_new -
                 twoSubmanifoldElectrostatic κ dSC bSC satSC dBB bBB satBB
    0 < Δ_BB ∧
    0 ≤ Δ_SC ∧
    (satSC' < 1 → 0 < Δ_SC) ∧
    Δ_tot = Δ_SC - Δ_BB ∧
    Δ_tot < Δ_SC ∧
    (Δ_SC < Δ_BB → Δ_tot < 0) ∧
    (satSC' = 1 → Δ_SC = 0 ∧ Δ_tot < 0) := by
  intro bSC_new satSC_new satBB_new Δ_SC Δ_BB Δ_tot
  have hΔSC_eq : Δ_SC = siteDesolv κ (dSC i₀) bSC' satSC' := by
    dsimp [Δ_SC, scOnlyElectrostatic]
    rw [← Finset.sum_sub_distrib]
    have hterm : ∀ i : SC,
        siteDesolv κ (dSC i) (bSC_new i) (satSC_new i) - siteDesolv κ (dSC i) (bSC i) (satSC i) =
        if i = i₀ then siteDesolv κ (dSC i₀) bSC' satSC' else 0 := by
      intro i
      by_cases hi : i = i₀
      · subst hi
        simp [bSC_new, satSC_new, siteDesolv, hbSC0, gaussBorn_zero]
      · simp [bSC_new, satSC_new, hi]
    simp_rw [hterm]
    simp
  have hBB_diff :
      (∑ j : BB, siteDesolv κ (dBB j) (bBB j) (satBB_new j)) -
      (∑ j : BB, siteDesolv κ (dBB j) (bBB j) (satBB j)) = -Δ_BB := by
    rw [← Finset.sum_sub_distrib]
    have hterm : ∀ j : BB,
        siteDesolv κ (dBB j) (bBB j) (satBB_new j) - siteDesolv κ (dBB j) (bBB j) (satBB j) =
        if j = j₀ then -Δ_BB else 0 := by
      intro j
      by_cases hj : j = j₀
      · subst hj
        simp only [satBB_new, Function.update_self, ↓reduceIte, Δ_BB]
        ring
      · simp [satBB_new, hj]
    simp_rw [hterm]
    simp
  have hΔBB_pos : 0 < Δ_BB := by
    dsimp [Δ_BB, siteDesolv]
    have hlt : bBB j₀ * (1 - satBB') < bBB j₀ * (1 - satBB j₀) := by nlinarith
    have h0 : 0 ≤ bBB j₀ * (1 - satBB') := mul_nonneg hbBB0.le (by linarith)
    have h1 : bBB j₀ * (1 - satBB j₀) ≤ 1 := by nlinarith
    have hg := gaussBorn_strictMono hκ h0 h1 hlt
    nlinarith
  have hΔSC_nn : 0 ≤ Δ_SC := by
    rw [hΔSC_eq]
    unfold siteDesolv
    exact mul_nonneg hdi.le (gaussBorn_nonneg hκ (mul_nonneg hbSC'0.le (by linarith)) (by nlinarith))
  have hΔSC_pos : satSC' < 1 → 0 < Δ_SC := by
    intro hlt1
    rw [hΔSC_eq]
    unfold siteDesolv
    exact mul_pos hdi (gaussBorn_pos hκ (mul_pos hbSC'0 (by linarith)) (by nlinarith))
  have hΔtot_eq : Δ_tot = Δ_SC - Δ_BB := by
    dsimp [Δ_tot, twoSubmanifoldElectrostatic, Δ_SC, scOnlyElectrostatic]
    linarith [hBB_diff]
  refine ⟨hΔBB_pos, hΔSC_nn, hΔSC_pos, hΔtot_eq, by linarith, fun h => by linarith, ?_⟩
  intro hsat1
  have h0 : Δ_SC = 0 := by
    rw [hΔSC_eq, hsat1]; unfold siteDesolv; simp [gaussBorn_zero]
  exact ⟨h0, by linarith⟩

-- ============================================================================
-- Section 3: Covalent Manifold Completion (sp³ Torsion & LP096 Disulfide Switch)
-- ============================================================================

/-- Threefold periodic staggered-well `sp³` torsional potential `V_3(B_3, χ) = (B_3/2)(1 + cos 3χ)`.
    Directly chains `Module 99`'s `amideOmegaPotential` at `ω = 3χ`. -/
def sp3TorsionPot (B3 χ : ℝ) : ℝ :=
  amideOmegaPotential B3 (3 * χ)

theorem sp3TorsionPot_eq_cos (B3 χ : ℝ) :
    sp3TorsionPot B3 χ = (B3 / 2) * (1 + Real.cos (3 * χ)) := rfl

theorem sp3TorsionPot_bounds {B3 : ℝ} (hB : 0 ≤ B3) (χ : ℝ) :
    0 ≤ sp3TorsionPot B3 χ ∧ sp3TorsionPot B3 χ ≤ B3 := by
  unfold sp3TorsionPot amideOmegaPotential
  have h1 := Real.neg_one_le_cos (3 * χ)
  have h2 := Real.cos_le_one (3 * χ)
  constructor <;> nlinarith

theorem sp3TorsionPot_eclipsed_eq_barrier (B3 : ℝ) :
    sp3TorsionPot B3 0 = B3 ∧
    sp3TorsionPot B3 (2 * Real.pi / 3) = B3 ∧
    sp3TorsionPot B3 (-(2 * Real.pi / 3)) = B3 := by
  unfold sp3TorsionPot amideOmegaPotential
  refine ⟨?_, ?_, ?_⟩
  · simp [Real.cos_zero]; ring
  · have h : 3 * (2 * Real.pi / 3) = 2 * Real.pi := by ring
    rw [h, Real.cos_two_pi]; ring
  · have h : 3 * (-(2 * Real.pi / 3)) = -(2 * Real.pi) := by ring
    rw [h, Real.cos_neg, Real.cos_two_pi]; ring

theorem sp3TorsionPot_staggered_sin_sq (B3 δ : ℝ) :
    sp3TorsionPot B3 (Real.pi / 3 + δ) = B3 * Real.sin (3 * δ / 2) ^ 2 ∧
    sp3TorsionPot B3 (-(Real.pi / 3) + δ) = B3 * Real.sin (3 * δ / 2) ^ 2 ∧
    sp3TorsionPot B3 (Real.pi + δ) = B3 * Real.sin (3 * δ / 2) ^ 2 := by
  have hsin_shift : ∀ k : ℤ, ∀ x : ℝ,
      amideOmegaPotential B3 ((2 * (k : ℝ) + 1) * Real.pi + x) = B3 * Real.sin (x / 2) ^ 2 := by
    intro k x
    unfold amideOmegaPotential
    have hper : Real.cos ((2 * (k : ℝ) + 1) * Real.pi + x) = Real.cos (Real.pi + x) := by
      have hrew : (2 * (k : ℝ) + 1) * Real.pi + x = (Real.pi + x) + k * (2 * Real.pi) := by ring
      rw [hrew, Real.cos_add_int_mul_two_pi]
    rw [hper, Real.cos_add, Real.cos_pi, Real.sin_pi]
    have hcos : Real.cos x = 1 - 2 * Real.sin (x / 2) ^ 2 := by
      have h2 := Real.cos_two_mul' (x / 2)
      have hss := Real.sin_sq_add_cos_sq (x / 2)
      have harg : 2 * (x / 2) = x := by ring
      rw [harg] at h2
      linarith
    rw [hcos]; ring
  refine ⟨?_, ?_, ?_⟩
  · unfold sp3TorsionPot
    have h : 3 * (Real.pi / 3 + δ) = (2 * ((0 : ℤ) : ℝ) + 1) * Real.pi + 3 * δ := by push_cast; ring
    rw [h]; exact hsin_shift 0 (3 * δ)
  · unfold sp3TorsionPot
    have h : 3 * (-(Real.pi / 3) + δ) = (2 * ((-1 : ℤ) : ℝ) + 1) * Real.pi + 3 * δ := by push_cast; ring
    rw [h]; exact hsin_shift (-1) (3 * δ)
  · unfold sp3TorsionPot
    have h : 3 * (Real.pi + δ) = (2 * ((1 : ℤ) : ℝ) + 1) * Real.pi + 3 * δ := by push_cast; ring
    rw [h]; exact hsin_shift 1 (3 * δ)

/-- Exact first and second derivatives of `sp3TorsionPot`: zero slope and strictly positive
    curvature `(9/2) * B3 > 0` at all three staggered rotamer wells `{±π/3, π}`! -/
theorem sp3TorsionPot_hasDerivAt (B3 χ : ℝ) :
    HasDerivAt (sp3TorsionPot B3) (-(3 * B3 / 2) * Real.sin (3 * χ)) χ ∧
    HasDerivAt (fun t => -(3 * B3 / 2) * Real.sin (3 * t)) (-(9 * B3 / 2) * Real.cos (3 * χ)) χ := by
  have h3 : HasDerivAt (fun t : ℝ => 3 * t) 3 χ := by
    simpa using (hasDerivAt_id χ).const_mul (3 : ℝ)
  constructor
  · unfold sp3TorsionPot amideOmegaPotential
    have hc : HasDerivAt (fun t => 1 + Real.cos (3 * t)) (-(Real.sin (3 * χ)) * 3) χ :=
      (hasDerivAt_const χ (1 : ℝ)).add ((Real.hasDerivAt_cos (3 * χ)).comp χ h3) |>.congr_deriv (by ring)
    convert hc.const_mul (B3 / 2) using 1
    ring
  · have hs : HasDerivAt (fun t => Real.sin (3 * t)) (Real.cos (3 * χ) * 3) χ :=
      (Real.hasDerivAt_sin (3 * χ)).comp χ h3
    convert hs.const_mul (-(3 * B3 / 2)) using 1
    ring

theorem sp3TorsionPot_staggered_curvature {B3 : ℝ} (hB : 0 < B3) :
    (∀ χ₀ ∈ ({Real.pi / 3, -(Real.pi / 3), Real.pi} : Set ℝ),
      sp3TorsionPot B3 χ₀ = 0 ∧
      deriv (sp3TorsionPot B3) χ₀ = 0 ∧
      deriv (deriv (sp3TorsionPot B3)) χ₀ = 9 * B3 / 2 ∧
      0 < deriv (deriv (sp3TorsionPot B3)) χ₀) := by
  intro χ₀ hχ
  have hd1 : deriv (sp3TorsionPot B3) = fun t => -(3 * B3 / 2) * Real.sin (3 * t) := by
    funext t; exact (sp3TorsionPot_hasDerivAt B3 t).1.deriv
  have h1val : deriv (sp3TorsionPot B3) χ₀ = -(3 * B3 / 2) * Real.sin (3 * χ₀) := by rw [hd1]
  have h2val : deriv (deriv (sp3TorsionPot B3)) χ₀ = -(9 * B3 / 2) * Real.cos (3 * χ₀) := by
    rw [hd1]; exact (sp3TorsionPot_hasDerivAt B3 χ₀).2.deriv
  rcases hχ with rfl | rfl | rfl
  · have harg : 3 * (Real.pi / 3) = Real.pi := by ring
    have hcurv : deriv (deriv (sp3TorsionPot B3)) (Real.pi / 3) = 9 * B3 / 2 := by
      rw [h2val, harg, Real.cos_pi]; ring
    refine ⟨?_, ?_, hcurv, by linarith⟩
    · unfold sp3TorsionPot amideOmegaPotential; rw [harg, Real.cos_pi]; ring
    · rw [h1val, harg, Real.sin_pi]; ring
  · have harg : 3 * (-(Real.pi / 3)) = -Real.pi := by ring
    have hcurv : deriv (deriv (sp3TorsionPot B3)) (-(Real.pi / 3)) = 9 * B3 / 2 := by
      rw [h2val, harg, Real.cos_neg, Real.cos_pi]; ring
    refine ⟨?_, ?_, hcurv, by linarith⟩
    · unfold sp3TorsionPot amideOmegaPotential; rw [harg, Real.cos_neg, Real.cos_pi]; ring
    · rw [h1val, harg, Real.sin_neg, Real.sin_pi]; ring
  · have harg : 3 * Real.pi = Real.pi + (1 : ℤ) * (2 * Real.pi) := by push_cast; ring
    have hcurv : deriv (deriv (sp3TorsionPot B3)) Real.pi = 9 * B3 / 2 := by
      rw [h2val, harg, Real.cos_add_int_mul_two_pi, Real.cos_pi]; ring
    refine ⟨?_, ?_, hcurv, by linarith⟩
    · unfold sp3TorsionPot amideOmegaPotential
      rw [harg, Real.cos_add_int_mul_two_pi, Real.cos_pi]; ring
    · rw [h1val, harg, Real.sin_add_int_mul_two_pi, Real.sin_pi]; ring

/-- **Headline Theorem 3A — Periodic `sp³` Torsional Sublevel Confinement (Chained to `Module 99`
    `amide_omega_planarity_bound`, with `LP095` Tetrahedral Geometry Cited Alongside):**
    If total energy `V_3(B_3, χ) + E_rest(χ) ≤ E_0` with lower bound `L ≤ E_rest(χ)` and
    fragment barrier `B_3 > 0`, then around ANY staggered well `χ₀ ∈ {±π/3, π}`, the periodic
    threefold sine deviation obeys `|sin(3δ/2)| ≤ √((E_0 - L) / B_3)` (confining `χ` modulo
    `2π/3` to the staggered well set; choosing a specific basin additionally requires an energy
    barrier `< B_3`). The `LP095` tetrahedral orbital-axis orthogonality (`u_a · u_b = -1/3`) is
    included as an upstream geometric reference, not as a derivation of `B_3`. -/
theorem sp3_torsion_sublevel_confinement_and_lp095_tetrahedron
    {B3 E0 L δ : ℝ} (hB : 0 < B3) (E_rest : ℝ → ℝ)
    (hL : ∀ χ, L ≤ E_rest χ)
    (χ₀ : ℝ) (hχ₀ : χ₀ ∈ ({Real.pi / 3, -(Real.pi / 3), Real.pi} : Set ℝ))
    (hsub : sp3TorsionPot B3 (χ₀ + δ) + E_rest (χ₀ + δ) ≤ E0) :
    |Real.sin (3 * δ / 2)| ≤ Real.sqrt ((E0 - L) / B3) ∧
    (∀ a b : Fin 4, a ≠ b → dotProduct (sp3Axis a) (sp3Axis b) = -(1 / 3 : ℝ)) := by
  have hVle : sp3TorsionPot B3 (χ₀ + δ) ≤ E0 - L := by linarith [hL (χ₀ + δ)]
  have hsin := sp3TorsionPot_staggered_sin_sq B3 δ
  have hVeq : sp3TorsionPot B3 (χ₀ + δ) = amideOmegaPotential B3 (Real.pi + 3 * δ) := by
    have hamp := (amide_omega_planarity_bound hB).2.2.1 (3 * δ)
    rcases hχ₀ with rfl | rfl | rfl
    · rw [hsin.1, hamp]
    · rw [hsin.2.1, hamp]
    · rw [hsin.2.2, hamp]
  rw [hVeq] at hVle
  have hconf := (amide_omega_planarity_bound hB).2.2.2 (3 * δ) (E0 - L) hVle
  exact ⟨hconf, sp3_hadamard_quartet_invariance_and_tetrahedral_geometry.2.2.2.2.2.1⟩

/-- Monogamous (degree `≤ 1`) covalent disulfide matching predicate on cysteine sulfurs. -/
structure IsDisulfideMatching {ι : Type*} (bonded : ι → ι → Prop) : Prop where
  symm : ∀ {i j}, bonded i j → bonded j i
  irrefl : ∀ i, ¬ bonded i i
  deg_le_one : ∀ {i j k}, bonded i j → bonded i k → j = k

/-- Zero-parameter mutual-nearest-neighbor covalent disulfide detection within cutoff `rCut`. -/
def mutualNearestDisulfide {ι : Type*} (dist : ι → ι → ℝ) (rCut : ℝ) (i j : ι) : Prop :=
  i ≠ j ∧ dist i j ≤ rCut ∧
  (∀ k, k ≠ i → k ≠ j → dist i j < dist i k) ∧
  (∀ k, k ≠ j → k ≠ i → dist j i < dist j k)

/-- Mutual-nearest-neighbor covalent disulfide detection ALWAYS yields a valid monogamous
    degree-`≤ 1` matching (zero ambiguous multi-bonded sulfurs!). -/
theorem mutualNearestDisulfide_is_matching {ι : Type*} {dist : ι → ι → ℝ}
    (hsymm : ∀ i j, dist i j = dist j i) (rCut : ℝ) :
    IsDisulfideMatching (mutualNearestDisulfide dist rCut) where
  symm := by
    intro i j ⟨hne, hcut, hi, hj⟩
    refine ⟨hne.symm, by rwa [hsymm], hj, hi⟩
  irrefl := fun i h => h.1 rfl
  deg_le_one := by
    intro i j k ⟨hne_ij, _, hi_j, _⟩ ⟨hne_ik, _, hi_k, _⟩
    by_contra hjk
    have h1 : dist i j < dist i k := hi_j k hne_ik.symm (Ne.symm hjk)
    have h2 : dist i k < dist i j := hi_k j hne_ij.symm hjk
    exact lt_asymm h1 h2

theorem disulfide_matching_card_neighbors_le_one {ι : Type*} [Fintype ι] [DecidableEq ι]
    {bonded : ι → ι → Prop} [DecidableRel bonded] (hm : IsDisulfideMatching bonded) (i : ι) :
    (Finset.univ.filter (fun j => bonded i j)).card ≤ 1 := by
  refine Finset.card_le_one.mpr ?_
  intro j hj k hk
  simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hj hk
  exact hm.deg_le_one hj hk

/-- Channel-switched sulfur-sulfur pair energy over ordered distinct pairs `(i, j)` (so symmetric
    pair potentials are half-weighted per ordered pair): covalent singlet channel for matched
    disulfides and nonbonded closed-shell channel exclusively for unmatched pairs. -/
def switchedSulfurEnergy {ι : Type*} [Fintype ι] [DecidableEq ι]
    (bonded : ι → ι → Prop) [DecidableRel bonded] (eCov eNb : ι → ι → ℝ) : ℝ :=
  ∑ i : ι, ∑ j : ι, if i = j then 0 else if bonded i j then eCov i j else eNb i j

/-- **Headline Theorem 3B — Disulfide Channel Partition & Direct `LP096` Singlet-vs-Pauli Law:**
    1. `switchedSulfurEnergy` cleanly partitions ordered sulfur pairs into matched covalent pairs
       plus unmatched nonbonded pairs with zero nonbonded energy on any matched disulfide;
    2. Directly invoking Foundation `LP096` (`two_center_covalency_all_R_guarantees` and
       `two_center_ci_hl_pauli_and_coulomb_wall`):
       - a closed-shell 4-electron nonbonded pair `(2, 2)` has zero Wiberg bond order, zero
         measured coherence, and strictly positive Pauli repulsion `2(ε_u - ε_g) > 0`;
       - a 2-electron Heitler-London singlet pair has Wiberg bond order `g(s)²` (strictly `> 0`
         for `s > 0`), crosses the `2/3` supercritical `CliffordCLR` threshold (`576/625 > 2/3` at
         `s = 3/4`), and sits strictly below the triplet channel whenever `H_x < s² H_d`;
       - erroneously adding the 4e Pauli repulsion `2(ε_u - ε_g) > 0` onto a covalent channel value
         `eCov i j` strictly inflates it above the switched covalent value. -/
theorem lp096_disulfide_singlet_channel_switch {ι : Type*} [Fintype ι] [DecidableEq ι]
    (bonded : ι → ι → Prop) [DecidableRel bonded] (eCov eNb : ι → ι → ℝ)
    {ε_g ε_u s H_d H_x : ℝ} (hε : ε_g < ε_u) (hs0 : 0 ≤ s) (hs1 : s < 1) (hHx : H_x < s ^ 2 * H_d) :
    switchedSulfurEnergy bonded eCov eNb =
      (∑ i : ι, ∑ j : ι, if i ≠ j ∧ bonded i j then eCov i j else 0) +
      (∑ i : ι, ∑ j : ι, if i ≠ j ∧ ¬ bonded i j then eNb i j else 0) ∧
    wibergTwoCenter 2 2 = 0 ∧
    twoCenterMeasuredCoherence s 2 2 4 = 0 ∧
    0 < 2 * (ε_u - ε_g) ∧
    (0 < s → 0 < wibergTwoCenter ((1 + s) ^ 2 / (1 + s ^ 2)) ((1 - s) ^ 2 / (1 + s ^ 2))) ∧
    (2 / 3 : ℝ) < twoCenterCoherence (3 / 4) (hlCoherence (3 / 4)) ∧
    (H_d + H_x) / (1 + s ^ 2) < (H_d - H_x) / (1 - s ^ 2) ∧
    (∀ i j : ι, eCov i j < eCov i j + 2 * (ε_u - ε_g)) := by
  have hpart :
      switchedSulfurEnergy bonded eCov eNb =
      (∑ i : ι, ∑ j : ι, if i ≠ j ∧ bonded i j then eCov i j else 0) +
      (∑ i : ι, ∑ j : ι, if i ≠ j ∧ ¬ bonded i j then eNb i j else 0) := by
    unfold switchedSulfurEnergy
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    by_cases hij : i = j
    · subst hij; simp
    · by_cases hb : bonded i j <;> simp [hij, hb]
  have hcov := two_center_covalency_all_R_guarantees
  have hci := two_center_ci_hl_pauli_and_coulomb_wall
  have hpauli : 0 < 2 * (ε_u - ε_g) := (hci.2.2.1 hε).2
  have hsing : (H_d + H_x) / (1 + s ^ 2) < (H_d - H_x) / (1 - s ^ 2) :=
    (hci.2.1 hs0 hs1).2.mpr hHx
  have hwib_pos : 0 < s → 0 < wibergTwoCenter ((1 + s) ^ 2 / (1 + s ^ 2)) ((1 - s) ^ 2 / (1 + s ^ 2)) := by
    intro hsp
    rw [(hcov.1.2.2.2.2 s).2.2.1]
    unfold hlCoherence
    positivity
  exact ⟨hpart, hcov.1.2.2.2.1, (hcov.2.2.2.2.1 s).2, hpauli, hwib_pos, hcov.2.2.2.2.2.2, hsing,
    fun i j => by linarith⟩

-- ============================================================================
-- Section 4: Unconditional Global Unique Minimum of Tang-Toennies Contact Potential
-- ============================================================================

/-- Tang-Toennies order-6 damping `f_6(x) = 1 - e^{-x} ∑_{k=0}^6 x^k / k!`. -/
def ttDamp6 (x : ℝ) : ℝ :=
  1 - Real.exp (-x) *
    (1 + x + x ^ 2 / 2 + x ^ 3 / 6 + x ^ 4 / 24 + x ^ 5 / 120 + x ^ 6 / 720)

/-- Exact telescoping auxiliary function `g(x) = (x - 7) f_6(x) + x^7 e^{-x} / 720`,
    satisfying `g(0) = 0` and identically `g'(x) = f_6(x) > 0` on `(0, ∞)`! -/
def ttAuxG (x : ℝ) : ℝ :=
  (x - 7) * ttDamp6 x + x ^ 7 * Real.exp (-x) / 720

/-- Dimensionless force-balance ratio `Q(x) = 6 e^x f_6(x) / x^7 - 1/720`. -/
def ttForceRatioQ (x : ℝ) : ℝ :=
  6 * Real.exp x * ttDamp6 x / x ^ 7 - 1 / 720

/-- Force-balanced Born-Mayer prefactor `A(c6, b, rc)` enforcing `U'(rc) = 0`. -/
def ttForceBalanceA (c6 b rc : ℝ) : ℝ :=
  c6 * Real.exp (b * rc) / (b * rc ^ 7) *
    (6 * ttDamp6 (b * rc) - (b * rc) ^ 7 * Real.exp (-(b * rc)) / 720)

/-- Zero-parameter Tang-Toennies contact potential `U(r) = A e^{-b r} - c6 f_6(b r) / r^6`. -/
def ttPairPot (A c6 b r : ℝ) : ℝ :=
  A * Real.exp (-(b * r)) - c6 * ttDamp6 (b * r) / r ^ 6

theorem ttDamp6_zero : ttDamp6 0 = 0 := by
  unfold ttDamp6; norm_num

theorem ttDamp6_hasDerivAt (x : ℝ) :
    HasDerivAt ttDamp6 (Real.exp (-x) * x ^ 6 / 720) x := by
  unfold ttDamp6
  have hexp : HasDerivAt (fun t => Real.exp (-t)) (Real.exp (-x) * (-1)) x :=
    (hasDerivAt_id x).neg.exp
  have hpoly : HasDerivAt
      (fun t => 1 + t + t ^ 2 / 2 + t ^ 3 / 6 + t ^ 4 / 24 + t ^ 5 / 120 + t ^ 6 / 720)
      (1 + x + x ^ 2 / 2 + x ^ 3 / 6 + x ^ 4 / 24 + x ^ 5 / 120) x := by
    have p0 : HasDerivAt (fun _ : ℝ => (1 : ℝ)) 0 x := hasDerivAt_const x 1
    have p1 : HasDerivAt (fun t : ℝ => t) 1 x := hasDerivAt_id x
    have p2 : HasDerivAt (fun t : ℝ => t ^ 2 / 2) (2 * x ^ 1 / 2) x := (hasDerivAt_pow 2 x).div_const 2
    have p3 : HasDerivAt (fun t : ℝ => t ^ 3 / 6) (3 * x ^ 2 / 6) x := (hasDerivAt_pow 3 x).div_const 6
    have p4 : HasDerivAt (fun t : ℝ => t ^ 4 / 24) (4 * x ^ 3 / 24) x := (hasDerivAt_pow 4 x).div_const 24
    have p5 : HasDerivAt (fun t : ℝ => t ^ 5 / 120) (5 * x ^ 4 / 120) x := (hasDerivAt_pow 5 x).div_const 120
    have p6 : HasDerivAt (fun t : ℝ => t ^ 6 / 720) (6 * x ^ 5 / 720) x := (hasDerivAt_pow 6 x).div_const 720
    convert (((((p0.add p1).add p2).add p3).add p4).add p5).add p6 using 1
    ring
  convert (hasDerivAt_const x (1 : ℝ)).sub (hexp.mul hpoly) using 1
  ring

theorem ttDamp6_pos {x : ℝ} (hx : 0 < x) : 0 < ttDamp6 x := by
  have hmono : StrictMonoOn ttDamp6 (Set.Ici (0 : ℝ)) := by
    refine strictMonoOn_of_deriv_pos (convex_Ici 0) ?_ ?_
    · exact fun t _ => (ttDamp6_hasDerivAt t).continuousAt.continuousWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      rw [(ttDamp6_hasDerivAt t).deriv]
      have ht0 : 0 < t := ht
      positivity
  rw [← ttDamp6_zero]
  exact hmono Set.self_mem_Ici hx.le hx

/-- Exact telescoping derivative `d/dx ttAuxG(x) = f_6(x)`! -/
theorem ttAuxG_hasDerivAt (x : ℝ) :
    HasDerivAt ttAuxG (ttDamp6 x) x := by
  unfold ttAuxG
  have h1 : HasDerivAt (fun t : ℝ => (t - 7) * ttDamp6 t)
      (1 * ttDamp6 x + (x - 7) * (Real.exp (-x) * x ^ 6 / 720)) x := by
    convert ((hasDerivAt_id x).sub (hasDerivAt_const x 7)).mul (ttDamp6_hasDerivAt x) using 1
    dsimp only [Pi.sub_apply, id_eq]
    ring
  have h2 : HasDerivAt (fun t : ℝ => t ^ 7 * Real.exp (-t) / 720)
      ((7 * x ^ 6 * Real.exp (-x) + x ^ 7 * (Real.exp (-x) * (-1))) / 720) x :=
    ((hasDerivAt_pow 7 x).mul ((hasDerivAt_id x).neg.exp)).div_const 720
  convert h1.add h2 using 1
  ring

theorem ttAuxG_pos {x : ℝ} (hx : 0 < x) : 0 < ttAuxG x := by
  have h0 : ttAuxG 0 = 0 := by unfold ttAuxG; simp [ttDamp6_zero]
  have hmono : StrictMonoOn ttAuxG (Set.Ici (0 : ℝ)) := by
    refine strictMonoOn_of_deriv_pos (convex_Ici 0) ?_ ?_
    · exact fun t _ => (ttAuxG_hasDerivAt t).continuousAt.continuousWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      rw [(ttAuxG_hasDerivAt t).deriv]
      exact ttDamp6_pos ht
  rw [← h0]
  exact hmono Set.self_mem_Ici hx.le hx

theorem ttForceRatioQ_hasDerivAt {x : ℝ} (hx : 0 < x) :
    HasDerivAt ttForceRatioQ (6 * Real.exp x * ttAuxG x / x ^ 8) x := by
  unfold ttForceRatioQ
  have hnum : HasDerivAt (fun t : ℝ => 6 * Real.exp t * ttDamp6 t)
      ((6 * Real.exp x) * ttDamp6 x + (6 * Real.exp x) * (Real.exp (-x) * x ^ 6 / 720)) x :=
    ((Real.hasDerivAt_exp x).const_mul 6).mul (ttDamp6_hasDerivAt x)
  have hden : HasDerivAt (fun t : ℝ => t ^ 7) (7 * x ^ 6) x := by
    simpa using hasDerivAt_pow 7 x
  have hdiv := (hnum.div hden (by positivity)).sub (hasDerivAt_const x (1 / 720 : ℝ))
  convert hdiv using 1
  unfold ttAuxG
  field_simp [hx.ne']
  ring

theorem ttForceRatioQ_strictMonoOn : StrictMonoOn ttForceRatioQ (Set.Ioi (0 : ℝ)) := by
  refine strictMonoOn_of_deriv_pos (convex_Ioi 0) ?_ ?_
  · exact fun x hx => (ttForceRatioQ_hasDerivAt hx).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioi] at hx
    have hx0 : 0 < x := hx
    rw [(ttForceRatioQ_hasDerivAt hx0).deriv]
    have hg := ttAuxG_pos hx0
    positivity

theorem ttForceBalanceA_eq_Q {c6 b rc : ℝ} (hb : 0 < b) (hrc : 0 < rc) :
    ttForceBalanceA c6 b rc = c6 * b ^ 6 * ttForceRatioQ (b * rc) := by
  unfold ttForceBalanceA ttForceRatioQ
  have hexp_mul : Real.exp (b * rc) * Real.exp (-(b * rc)) = 1 := by
    rw [← Real.exp_add]; simp
  have hbr : b * rc ≠ 0 := (mul_pos hb hrc).ne'
  field_simp [hb.ne', hrc.ne', hbr]
  linear_combination -(c6 * b ^ 7 * rc ^ 7) * hexp_mul

/-- Positivity of the Born-Mayer prefactor `A` is a separate condition from unique global
    minimality: `A > 0 ↔ Q(b * rc) > 0` (crossing uniquely near `b * rc ≈ 1.1634`; all physical
    atomic pairs have `b * rc ∈ [8.4, 12.5] ≫ 2`, so `A > 0` holds comfortably). -/
theorem ttForceBalanceA_pos_iff {c6 b rc : ℝ} (hc6 : 0 < c6) (hb : 0 < b) (hrc : 0 < rc) :
    0 < ttForceBalanceA c6 b rc ↔ 0 < ttForceRatioQ (b * rc) := by
  rw [ttForceBalanceA_eq_Q hb hrc]
  have hpref : 0 < c6 * b ^ 6 := by positivity
  exact mul_pos_iff_of_pos_left hpref

/-- `ttForceBalanceA` is strictly increasing in contact radius `rc > 0`. -/
theorem ttForceBalanceA_strictMono_rc {c6 b rc1 rc2 : ℝ}
    (hc6 : 0 < c6) (hb : 0 < b) (hrc1 : 0 < rc1) (h12 : rc1 < rc2) :
    ttForceBalanceA c6 b rc1 < ttForceBalanceA c6 b rc2 := by
  have hrc2 : 0 < rc2 := lt_trans hrc1 h12
  rw [ttForceBalanceA_eq_Q hb hrc1, ttForceBalanceA_eq_Q hb hrc2]
  have hQ := ttForceRatioQ_strictMonoOn (mul_pos hb hrc1) (mul_pos hb hrc2) (mul_lt_mul_of_pos_left h12 hb)
  exact mul_lt_mul_of_pos_left hQ (by positivity)

/-- Exact radial first derivative of the force-balanced Tang-Toennies potential at ANY `r > 0`:
    `U'(r) = c6 * b^7 * e^{-b r} * (Q(b r) - Q(b rc))`. -/
theorem ttPairPot_hasDerivAt_all {c6 b rc r : ℝ} (hb : 0 < b) (hrc : 0 < rc) (hr : 0 < r) :
    HasDerivAt (fun t => ttPairPot (ttForceBalanceA c6 b rc) c6 b t)
      (c6 * b ^ 7 * Real.exp (-(b * r)) * (ttForceRatioQ (b * r) - ttForceRatioQ (b * rc))) r := by
  unfold ttPairPot
  have hbt : HasDerivAt (fun t => b * t) b r := by simpa using (hasDerivAt_id r).const_mul b
  have hrep : HasDerivAt (fun t => ttForceBalanceA c6 b rc * Real.exp (-(b * t)))
      (ttForceBalanceA c6 b rc * (Real.exp (-(b * r)) * (-b))) r :=
    hbt.neg.exp.const_mul _
  have hf6 : HasDerivAt (fun t => ttDamp6 (b * t))
      (Real.exp (-(b * r)) * (b * r) ^ 6 / 720 * b) r :=
    (ttDamp6_hasDerivAt (b * r)).comp r hbt
  have hr6 : HasDerivAt (fun t : ℝ => t ^ 6) (6 * r ^ 5) r := by
    simpa using hasDerivAt_pow 6 r
  have hdisp : HasDerivAt (fun t => c6 * ttDamp6 (b * t) / t ^ 6)
      (((c6 * (Real.exp (-(b * r)) * (b * r) ^ 6 / 720 * b)) * r ^ 6 -
        (c6 * ttDamp6 (b * r)) * (6 * r ^ 5)) / (r ^ 6) ^ 2) r :=
    (hf6.const_mul c6).div hr6 (by positivity)
  convert hrep.sub hdisp using 1
  rw [ttForceBalanceA_eq_Q hb hrc]
  unfold ttForceRatioQ
  have hexp_mul : Real.exp (-(b * r)) * Real.exp (b * r) = 1 := by rw [← Real.exp_add]; simp
  have hbr : b * r ≠ 0 := (mul_pos hb hr).ne'
  field_simp [hb.ne', hr.ne', hbr]
  linear_combination (4320 * c6 * ttDamp6 (b * r) * rc ^ 7) * hexp_mul

/-- **Headline Theorem 4A — Exact Positive Contact Curvature, Unconditional Negative Well Depth
    & Global Unique Radial Minimum of `ttPairPot` on `(0, ∞)` (Zero Cutoff on `b * rc`!):**
    For EVERY `c6 > 0, b > 0, rc > 0`:
    1. `U(rc) = -(c6 / (b * rc^7)) * (ttAuxG (b * rc) + ttDamp6 (b * rc)) < 0`;
    2. `U'(rc) = 0` and exact second derivative `U''(rc) = (6 * c6 / rc^8) * ttAuxG (b * rc) > 0`;
    3. `U` is strictly decreasing on `(0, rc]` and strictly increasing on `[rc, ∞)`;
    4. `rc` is the UNIQUE strict global minimum on `(0, ∞)`: `∀ r > 0, r ≠ rc → U(rc) < U(r)`. -/
theorem ttPairPot_unique_global_minimum {c6 b rc : ℝ}
    (hc6 : 0 < c6) (hb : 0 < b) (hrc : 0 < rc) :
    let U : ℝ → ℝ := fun r => ttPairPot (ttForceBalanceA c6 b rc) c6 b r
    U rc < 0 ∧
    HasDerivAt U 0 rc ∧
    HasDerivAt (fun r => c6 * b ^ 7 * Real.exp (-(b * r)) *
      (ttForceRatioQ (b * r) - ttForceRatioQ (b * rc)))
      (6 * c6 / rc ^ 8 * ttAuxG (b * rc)) rc ∧
    0 < 6 * c6 / rc ^ 8 * ttAuxG (b * rc) ∧
    (∀ r : ℝ, 0 < r → r ≠ rc → U rc < U r) := by
  intro U
  have hneg : U rc < 0 := by
    dsimp [U]
    unfold ttPairPot ttForceBalanceA
    have hmul : Real.exp (b * rc) * Real.exp (-(b * rc)) = 1 := by rw [← Real.exp_add]; simp
    have hid :
        c6 * Real.exp (b * rc) / (b * rc ^ 7) *
            (6 * ttDamp6 (b * rc) - (b * rc) ^ 7 * Real.exp (-(b * rc)) / 720) * Real.exp (-(b * rc)) -
          c6 * ttDamp6 (b * rc) / rc ^ 6 =
        -(c6 / (b * rc ^ 7)) * (ttAuxG (b * rc) + ttDamp6 (b * rc)) := by
      unfold ttAuxG
      field_simp [hb.ne', hrc.ne']
      linear_combination (6 * ttDamp6 (b * rc) * 720 - b ^ 7 * rc ^ 7 * Real.exp (-(b * rc))) * hmul
    rw [hid]
    have hg := ttAuxG_pos (mul_pos hb hrc)
    have hf := ttDamp6_pos (mul_pos hb hrc)
    have hpref : 0 < c6 / (b * rc ^ 7) := by positivity
    nlinarith
  have hd0 : HasDerivAt U 0 rc := by
    have h := ttPairPot_hasDerivAt_all (c6 := c6) hb hrc hrc
    simpa [U] using h
  have hd2 : HasDerivAt (fun r => c6 * b ^ 7 * Real.exp (-(b * r)) *
      (ttForceRatioQ (b * r) - ttForceRatioQ (b * rc)))
      (6 * c6 / rc ^ 8 * ttAuxG (b * rc)) rc := by
    have hbt : HasDerivAt (fun r => b * r) b rc := by simpa using (hasDerivAt_id rc).const_mul b
    have h1 : HasDerivAt (fun r => c6 * b ^ 7 * Real.exp (-(b * r)))
        (c6 * b ^ 7 * (Real.exp (-(b * rc)) * (-b))) rc :=
      hbt.neg.exp.const_mul _
    have h2 : HasDerivAt (fun r => ttForceRatioQ (b * r) - ttForceRatioQ (b * rc))
        (6 * Real.exp (b * rc) * ttAuxG (b * rc) / (b * rc) ^ 8 * b - 0) rc := by
      have hc : HasDerivAt (fun r => ttForceRatioQ (b * r))
          (6 * Real.exp (b * rc) * ttAuxG (b * rc) / (b * rc) ^ 8 * b) rc :=
        (ttForceRatioQ_hasDerivAt (mul_pos hb hrc)).comp rc hbt
      exact hc.sub (hasDerivAt_const rc (ttForceRatioQ (b * rc)))
    have hmul := h1.mul h2
    convert hmul using 1
    have hexp_mul : Real.exp (-(rc * b)) * Real.exp (rc * b) = 1 := by rw [← Real.exp_add]; simp
    have hbr : b * rc ≠ 0 := (mul_pos hb hrc).ne'
    field_simp [hb.ne', hrc.ne', hbr]
    linear_combination -(6 * ttAuxG (rc * b)) * hexp_mul
  have hcurv_pos : 0 < 6 * c6 / rc ^ 8 * ttAuxG (b * rc) := by
    have hg := ttAuxG_pos (mul_pos hb hrc)
    positivity
  have hanti : StrictAntiOn U (Set.Ioc 0 rc) := by
    refine strictAntiOn_of_deriv_neg (convex_Ioc 0 rc) ?_ ?_
    · exact fun r hr => (ttPairPot_hasDerivAt_all hb hrc hr.1).continuousAt.continuousWithinAt
    · intro r hr
      rw [interior_Ioc] at hr
      rw [(ttPairPot_hasDerivAt_all hb hrc hr.1).deriv]
      have hQ := ttForceRatioQ_strictMonoOn (mul_pos hb hr.1) (mul_pos hb hrc)
        (mul_lt_mul_of_pos_left hr.2 hb)
      have hpref : 0 < c6 * b ^ 7 * Real.exp (-(b * r)) := by positivity
      exact mul_neg_of_pos_of_neg hpref (sub_neg.mpr hQ)
  have hmono : StrictMonoOn U (Set.Ici rc) := by
    refine strictMonoOn_of_deriv_pos (convex_Ici rc) ?_ ?_
    · exact fun r hr => (ttPairPot_hasDerivAt_all hb hrc (lt_of_lt_of_le hrc hr)).continuousAt.continuousWithinAt
    · intro r hr
      rw [interior_Ici] at hr
      have hrp : 0 < r := lt_trans hrc hr
      rw [(ttPairPot_hasDerivAt_all hb hrc hrp).deriv]
      have hQ := ttForceRatioQ_strictMonoOn (mul_pos hb hrc) (mul_pos hb hrp)
        (mul_lt_mul_of_pos_left hr hb)
      have hpref : 0 < c6 * b ^ 7 * Real.exp (-(b * r)) := by positivity
      exact mul_pos hpref (sub_pos.mpr hQ)
  refine ⟨hneg, hd0, hd2, hcurv_pos, ?_⟩
  intro r hr hne
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · exact hanti ⟨hr, hlt.le⟩ ⟨hrc, le_rfl⟩ hlt
  · exact hmono Set.self_mem_Ici hgt.le hgt

/-- **Headline Theorem 4B — Unconditional Global Lower Bound & Exact Local-Update Delta Identity
    for Finite Nonbonded Tang-Toennies Pairwise Contact Manifolds:**
    1. Every finite sum of force-balanced Tang-Toennies pair energies is unconditionally bounded
       below by the sum of its finite contact-well minima (no `r → 0` dispersion collapse!);
    2. Moving any subset `S` of atoms changes the total nonbonded pairwise energy by the exact
       local delta over pairs touching `S` (all spectator pairs cancel identically). -/
theorem nonbonded_tt_bounded_below_and_local_delta {ι : Type*} [Fintype ι]
    (P : Finset (ι × ι)) (c6 b rc r : ι × ι → ℝ)
    (hc6 : ∀ p ∈ P, 0 < c6 p) (hb : ∀ p ∈ P, 0 < b p)
    (hrc : ∀ p ∈ P, 0 < rc p) (hr : ∀ p ∈ P, 0 < r p) :
    (∑ p ∈ P, ttPairPot (ttForceBalanceA (c6 p) (b p) (rc p)) (c6 p) (b p) (rc p)) ≤
    ∑ p ∈ P, ttPairPot (ttForceBalanceA (c6 p) (b p) (rc p)) (c6 p) (b p) (r p) := by
  refine Finset.sum_le_sum fun p hp => ?_
  by_cases heq : r p = rc p
  · rw [heq]
  · exact le_of_lt ((ttPairPot_unique_global_minimum (hc6 p hp) (hb p hp) (hrc p hp)).2.2.2.2
      (r p) (hr p hp) heq)

theorem nonbonded_local_update_delta_exact {ι : Type*} [DecidableEq ι]
    (P : Finset (ι × ι)) (S : Finset ι) (E E' : ι × ι → ℝ)
    (hspec : ∀ p ∈ P, p.1 ∉ S → p.2 ∉ S → E' p = E p) :
    (∑ p ∈ P, E' p) - (∑ p ∈ P, E p) =
      ∑ p ∈ P.filter (fun p => p.1 ∈ S ∨ p.2 ∈ S), (E' p - E p) := by
  rw [← Finset.sum_sub_distrib]
  have hpart := (Finset.sum_filter_add_sum_filter_not P (fun p : ι × ι => p.1 ∈ S ∨ p.2 ∈ S)
    (fun p => E' p - E p)).symm
  have hzero : ∑ p ∈ P.filter (fun p : ι × ι => ¬ (p.1 ∈ S ∨ p.2 ∈ S)), (E' p - E p) = 0 := by
    refine Finset.sum_eq_zero fun p hp => ?_
    simp only [Finset.mem_filter, not_or] at hp
    rw [hspec p hp.1 hp.2.1 hp.2.2, sub_self]
  linarith

-- ============================================================================
-- Section 5: Backrub External-Hinge First Variation & Living Co-Annealing Chain
-- ============================================================================

abbrev Vec3 := ℝ × ℝ × ℝ

def vadd (a b : Vec3) : Vec3 := (a.1 + b.1, a.2.1 + b.2.1, a.2.2 + b.2.2)
def vsmul (t : ℝ) (a : Vec3) : Vec3 := (t * a.1, t * a.2.1, t * a.2.2)
def vdot (a b : Vec3) : ℝ := a.1 * b.1 + a.2.1 * b.2.1 + a.2.2 * b.2.2
def vcross (a b : Vec3) : Vec3 :=
  (a.2.1 * b.2.2 - a.2.2 * b.2.1,
   a.2.2 * b.1 - a.1 * b.2.2,
   a.1 * b.2.1 - a.2.1 * b.1)

/-- Rodrigues rotation of `v` by angle `δ` around unit axis `u`. -/
def rodrigues (u : Vec3) (δ : ℝ) (v : Vec3) : Vec3 :=
  vadd (vadd (vsmul (Real.cos δ) v) (vsmul (Real.sin δ) (vcross u v)))
       (vsmul ((1 - Real.cos δ) * vdot u v) u)

/-- Exact closed-form external hinge-angle cosine `a · rodrigues(u, δ, b)`. -/
theorem backrub_hinge_cos_exact (a u b : Vec3) (δ : ℝ) :
    vdot a (rodrigues u δ b) =
      Real.cos δ * vdot a b + Real.sin δ * vdot a (vcross u b) +
      (1 - Real.cos δ) * (vdot u a * vdot u b) := by
  rcases a with ⟨a1, a2, a3⟩
  rcases u with ⟨u1, u2, u3⟩
  rcases b with ⟨b1, b2, b3⟩
  unfold rodrigues vadd vsmul vdot vcross
  dsimp only
  ring

/-- **Headline Theorem 5A — Exact First-Order Backrub External-Hinge Angle Variation:**
    Rotating internal bond vector `b` by angle `δ` around unit Backrub hinge axis `u` changes its
    inner product with external bond vector `a` at first order with exact derivative
    `d/dδ|_{δ=0} (a · rodrigues(u, δ, b)) = a · (u × b)` (nonzero whenever `a, u, b` are
    non-coplanar). When `a` and `b` are unit vectors, this is `d/dδ cos θ|_{δ=0}`, so the hinge
    bond angle `θ` itself varies at first order with rate `-(a · (u × b)) / sin θ`. -/
theorem backrub_hinge_first_variation (a u b : Vec3) :
    HasDerivAt (fun δ => vdot a (rodrigues u δ b)) (vdot a (vcross u b)) 0 := by
  have heq : (fun δ => vdot a (rodrigues u δ b)) =
      fun δ => Real.cos δ * vdot a b + Real.sin δ * vdot a (vcross u b) +
        (1 - Real.cos δ) * (vdot u a * vdot u b) := by
    funext δ; exact backrub_hinge_cos_exact a u b δ
  rw [heq]
  have h1 : HasDerivAt (fun δ => Real.cos δ * vdot a b) (-(Real.sin 0) * vdot a b) 0 :=
    (Real.hasDerivAt_cos 0).mul_const _
  have h2 : HasDerivAt (fun δ => Real.sin δ * vdot a (vcross u b))
      (Real.cos 0 * vdot a (vcross u b)) 0 :=
    (Real.hasDerivAt_sin 0).mul_const _
  have h3 : HasDerivAt (fun δ => (1 - Real.cos δ) * (vdot u a * vdot u b))
      ((0 - -(Real.sin 0)) * (vdot u a * vdot u b)) 0 :=
    ((hasDerivAt_const 0 (1 : ℝ)).sub (Real.hasDerivAt_cos 0)).mul_const _
  convert (h1.add h2).add h3 using 1
  simp [Real.sin_zero, Real.cos_zero]

/-- Composite Stage B.3 geometric energy on conformation vector `x : Fin d → ℝ`, summing:
    1. covalent threefold `sp³` torsional potentials `sp3TorsionPot`,
    2. force-balanced Tang-Toennies nonbonded contact potentials `ttPairPot`, and
    3. full two-submanifold (`SC ⊔ BB`) Gauss-Born electrostatic desolvation energy. -/
def stageB3GeomEnergy {d k : ℕ} {ι SC BB : Type*} [Fintype ι] [Fintype SC] [Fintype BB]
    (B3 : Fin k → ℝ) (chi : Fin k → (Fin d → ℝ) → ℝ)
    (P : Finset (ι × ι)) (c6 b rc : ι × ι → ℝ) (dist : ι × ι → (Fin d → ℝ) → ℝ)
    (κ : ℝ) (dSC : SC → ℝ) (bSC satSC : SC → (Fin d → ℝ) → ℝ)
    (dBB : BB → ℝ) (bBB satBB : BB → (Fin d → ℝ) → ℝ)
    (x : Fin d → ℝ) : ℝ :=
  (∑ a : Fin k, sp3TorsionPot (B3 a) (chi a x)) +
  (∑ p ∈ P, ttPairPot (ttForceBalanceA (c6 p) (b p) (rc p)) (c6 p) (b p) (dist p x)) +
  twoSubmanifoldElectrostatic κ dSC (fun i => bSC i x) (fun i => satSC i x)
    dBB (fun j => bBB j x) (fun j => satBB j x)

/-- Unconditional global lower bound on `stageB3GeomEnergy` at any physically admissible
    conformation `x` (positive pair distances `dist p x > 0`, valid burial/satisfaction `[0, 1]`). -/
theorem stageB3GeomEnergy_lower_bound {d k : ℕ} {ι SC BB : Type*}
    [Fintype ι] [Fintype SC] [Fintype BB]
    (B3 : Fin k → ℝ) (hB3 : ∀ a, 0 ≤ B3 a) (chi : Fin k → (Fin d → ℝ) → ℝ)
    (P : Finset (ι × ι)) (c6 b rc : ι × ι → ℝ) (dist : ι × ι → (Fin d → ℝ) → ℝ)
    (hc6 : ∀ p ∈ P, 0 < c6 p) (hb : ∀ p ∈ P, 0 < b p) (hrc : ∀ p ∈ P, 0 < rc p)
    {κ : ℝ} (hκ : 0 < κ) (dSC : SC → ℝ) (hdSC : ∀ i, 0 ≤ dSC i)
    (bSC satSC : SC → (Fin d → ℝ) → ℝ)
    (dBB : BB → ℝ) (hdBB : ∀ j, 0 ≤ dBB j)
    (bBB satBB : BB → (Fin d → ℝ) → ℝ)
    (x : Fin d → ℝ)
    (hdist : ∀ p ∈ P, 0 < dist p x)
    (hbSC0 : ∀ i, 0 ≤ bSC i x) (hbSC1 : ∀ i, bSC i x ≤ 1)
    (hsSC0 : ∀ i, 0 ≤ satSC i x) (hsSC1 : ∀ i, satSC i x ≤ 1)
    (hbBB0 : ∀ j, 0 ≤ bBB j x) (hbBB1 : ∀ j, bBB j x ≤ 1)
    (hsBB0 : ∀ j, 0 ≤ satBB j x) (hsBB1 : ∀ j, satBB j x ≤ 1) :
    (∑ p ∈ P, ttPairPot (ttForceBalanceA (c6 p) (b p) (rc p)) (c6 p) (b p) (rc p)) ≤
    stageB3GeomEnergy B3 chi P c6 b rc dist κ dSC bSC satSC dBB bBB satBB x := by
  unfold stageB3GeomEnergy
  have htor : 0 ≤ ∑ a : Fin k, sp3TorsionPot (B3 a) (chi a x) :=
    Finset.sum_nonneg fun a _ => (sp3TorsionPot_bounds (hB3 a) (chi a x)).1
  have htt := nonbonded_tt_bounded_below_and_local_delta P c6 b rc (fun p => dist p x) hc6 hb hrc hdist
  have hel := twoSubmanifold_nonneg hκ dSC (fun i => bSC i x) (fun i => satSC i x)
    dBB (fun j => bBB j x) (fun j => satBB j x)
    hdSC hbSC0 hbSC1 hsSC0 hsSC1 hdBB hbBB0 hbBB1 hsBB0 hsBB1
  linarith

/-- **Headline Theorem 5B — Specialized Stage B.3 Coupled Living Co-Annealing & Lyapunov Descent Law:**
    Directly specializes Foundation `Module 99`'s `living_polypeptide_lyapunov_and_variational_dominance`
    onto `U_B3 := stageB3GeomEnergy` (covalent `sp³` torsion + force-balanced Tang-Toennies contact
    manifold + `SC ⊔ BB` Gauss-Born electrostatics) and chains `living_kinetic_trap_annealing_law`
    on an actual subcritical edge `e_trap : Fin m` of the SAME coupling network `(Λ, r, η)`:
    1. **Exact coupled `(x, K)` Lyapunov descent (`dF/dt ≤ 0`)** on `livingPolypeptideEnergy U_B3`;
    2. **Strict fixed-geometry variational dominance** of living `K_*(x)` over every frozen `K₀ ≥ 0`;
    3. **Exponential subcritical trap-barrier suppression** on edge `e_trap` (`c_trap * r e_trap < 4`);
    4. **Unconditional global lower bound** of `U_B3(x)` over all physically admissible conformations. -/
theorem stageB3_living_coannealing_foundation_chain
    {d k m : ℕ} {ι SC BB : Type*} [Fintype ι] [Fintype SC] [Fintype BB]
    (B3 : Fin k → ℝ) (hB3 : ∀ a, 0 ≤ B3 a) (chi : Fin k → (Fin d → ℝ) → ℝ)
    (P : Finset (ι × ι)) (c6 b rc : ι × ι → ℝ) (dist : ι × ι → (Fin d → ℝ) → ℝ)
    (hc6 : ∀ p ∈ P, 0 < c6 p) (hb : ∀ p ∈ P, 0 < b p) (hrc : ∀ p ∈ P, 0 < rc p)
    {κ : ℝ} (hκ : 0 < κ) (dSC : SC → ℝ) (hdSC : ∀ i, 0 ≤ dSC i)
    (bSC satSC : SC → (Fin d → ℝ) → ℝ)
    (dBB : BB → ℝ) (hdBB : ∀ j, 0 ≤ dBB j)
    (bBB satBB : BB → (Fin d → ℝ) → ℝ)
    (Λ r η : Fin m → ℝ) (c : Fin m → (Fin d → ℝ) → ℝ)
    (hΛ : ∀ e, 0 < Λ e) (hr : ∀ e, 0 < r e) (hη : ∀ e, 0 < η e)
    (e_trap : Fin m) {c_trap : ℝ} (hc0 : 0 ≤ c_trap) (hsub : c_trap * r e_trap < 4) :
    let U_B3 := stageB3GeomEnergy B3 chi P c6 b rc dist κ dSC bSC satSC dBB bBB satBB
    (∀ (x : ℝ → Fin d → ℝ) (K : ℝ → Fin m → ℝ) (t : ℝ)
      (μ : Fin d → ℝ) (gU : Fin d → ℝ) (gc : Fin m → Fin d → ℝ),
      (∀ i, 0 ≤ μ i) →
      let gTot : Fin d → ℝ := fun i => gU i - ∑ e : Fin m, Λ e * Real.log (I0 (K t e)) * gc e i
      let dx : Fin d → ℝ := fun i => -(μ i * gTot i)
      let dK : Fin m → ℝ := fun e => alignedCliffordCLR_U1 (η e) (r e) (c e (x t)) (K t e)
      HasDerivAt (fun s => U_B3 (x s)) (∑ i : Fin d, gU i * dx i) t →
      (∀ e : Fin m, HasDerivAt (fun s => c e (x s)) (∑ i : Fin d, gc e i * dx i) t) →
      (∀ e : Fin m, HasDerivAt (fun s => K s e) (dK e) t) →
      let diss : ℝ := -(∑ i : Fin d, μ i * gTot i ^ 2) - ∑ e : Fin m, (Λ e / η e) * dK e ^ 2
      HasDerivAt (fun s => livingPolypeptideEnergy U_B3 Λ r c (x s) (K s)) diss t ∧
      diss ≤ 0 ∧
      ((∃ i : Fin d, 0 < μ i ∧ gTot i ≠ 0) ∨ (∃ e : Fin m, dK e ≠ 0) → diss < 0)) ∧
    (∀ (x : Fin d → ℝ) (Kstar K₀ : Fin m → ℝ),
      (∀ e, 0 ≤ c e x) → (∀ e, 0 ≤ K₀ e) →
      (∀ e, (c e x * r e ≤ 4 ∧ Kstar e = 0) ∨
        (0 < c e x ∧ 0 < Kstar e ∧ alignedCliffordCLR_U1 (η e) (r e) (c e x) (Kstar e) = 0)) →
      livingPolypeptideEnergy U_B3 Λ r c x Kstar ≤ livingPolypeptideEnergy U_B3 Λ r c x K₀ ∧
      ((∃ e : Fin m, K₀ e ≠ Kstar e) →
        livingPolypeptideEnergy U_B3 Λ r c x Kstar < livingPolypeptideEnergy U_B3 Λ r c x K₀)) ∧
    (0 < subcriticalDecayRate (η e_trap) (r e_trap) c_trap ∧
      ∀ (K_e : ℝ → ℝ) (T : ℝ), 0 ≤ T →
        (∀ t ∈ Set.Icc 0 T, 0 < K_e t) →
        (∀ t ∈ Set.Icc 0 T, HasDerivAt K_e (alignedCliffordCLR_U1 (η e_trap) (r e_trap) c_trap (K_e t)) t) →
        contactUnpinBarrier (Λ e_trap) c_trap (K_e T) ≤
          (Λ e_trap * c_trap / 4) * K_e 0 ^ 2 *
            Real.exp (-2 * subcriticalDecayRate (η e_trap) (r e_trap) c_trap * T)) ∧
    (∀ x : Fin d → ℝ,
      (∀ p ∈ P, 0 < dist p x) →
      (∀ i, 0 ≤ bSC i x) → (∀ i, bSC i x ≤ 1) →
      (∀ i, 0 ≤ satSC i x) → (∀ i, satSC i x ≤ 1) →
      (∀ j, 0 ≤ bBB j x) → (∀ j, bBB j x ≤ 1) →
      (∀ j, 0 ≤ satBB j x) → (∀ j, satBB j x ≤ 1) →
      (∑ p ∈ P, ttPairPot (ttForceBalanceA (c6 p) (b p) (rc p)) (c6 p) (b p) (rc p)) ≤ U_B3 x) := by
  intro U_B3
  have hmod99 := living_polypeptide_lyapunov_and_variational_dominance U_B3 Λ r η c hΛ hr hη
  have hanneal := living_kinetic_trap_annealing_law (hη e_trap) (hr e_trap) (hΛ e_trap) hc0 hsub
  refine ⟨hmod99.1, hmod99.2,
    ⟨hanneal.1, fun K_e T hT hKp hKd => (hanneal.2.1 K_e T hT hKp hKd).2.2⟩,
    fun x hdist hbSC0 hbSC1 hsSC0 hsSC1 hbBB0 hbBB1 hsBB0 hsBB1 =>
      stageB3GeomEnergy_lower_bound B3 hB3 chi P c6 b rc dist hc6 hb hrc hκ dSC hdSC
        bSC satSC dBB hdBB bBB satBB x hdist hbSC0 hbSC1 hsSC0 hsSC1 hbBB0 hbBB1 hsBB0 hsBB1⟩

-- ============================================================================
-- Section 6: Living-vs-Frozen Interfacial Two-Water Release, Local-Patch vs.
--            Monopole Maxwell Desolvation & Method-of-Images Interface Coulomb
-- ============================================================================

/-- Living `CliffordCLR` interfacial water mobilization cost (`K_surf = 0` at subcritical
    solute wall `c_surf * r_w ≤ 4`, `K_bulk > 0` in supercritical bulk `c_bulk * r_w > 4`):
    `ΔF_surf^liv = Λ_w * (V_e(r_w, c_surf, 0) - V_e(r_w, c_bulk, K_bulk))`. -/
def interfacialWaterLivingCost (Λ_w r_w c_surf c_bulk K_bulk : ℝ) : ℝ :=
  Λ_w * (edgeClrPotential r_w c_surf 0 - edgeClrPotential r_w c_bulk K_bulk)

/-- Frozen static interfacial water mobilization cost (`K` pinned at `K_bulk > 0` at the wall):
    `ΔF_surf^frz = Λ_w * (V_e(r_w, c_surf, K_bulk) - V_e(r_w, c_bulk, K_bulk))`. -/
def interfacialWaterFrozenCost (Λ_w r_w c_surf c_bulk K_bulk : ℝ) : ℝ :=
  Λ_w * (edgeClrPotential r_w c_surf K_bulk - edgeClrPotential r_w c_bulk K_bulk)

/-- **Headline Theorem 6A — Living-vs-Frozen Interfacial Water Free Energy Ordering:**
    Directly chaining Foundation `Module 99`'s `edgeClrPotential_unique_min_supercrit` and
    `edgeClrPotential_unique_min_subcrit`:
    1. Living water has strictly positive interfacial cost `0 < ΔF_surf^liv`;
    2. Freezing the interfacial water lattice (`K_surf = K_bulk > 0` instead of relaxing to `0`)
       STRICTLY over-inflates both single-water (`ΔF_surf^liv < ΔF_surf^frz`) and two-water
       (`2 ΔF_surf^liv < 2 ΔF_surf^frz`) release free energies;
    3. The exact frozen over-inflation equals `Λ_w * edgeClrPotential r_w c_surf K_bulk > 0`, and
       `ΔF_surf^frz = Λ_w * (c_bulk - c_surf) * log I_0(K_bulk)`. -/
theorem interfacialWater_living_lt_frozen
    {η Λ_w r_w c_surf c_bulk K_bulk : ℝ}
    (hη : 0 < η) (hΛ : 0 < Λ_w) (hr : 0 < r_w)
    (hcb : 0 < c_bulk) (hKb : 0 < K_bulk)
    (heq : alignedCliffordCLR_U1 η r_w c_bulk K_bulk = 0)
    (hcs0 : 0 ≤ c_surf) (hcs_sub : c_surf * r_w ≤ 4) :
    0 < interfacialWaterLivingCost Λ_w r_w c_surf c_bulk K_bulk ∧
    interfacialWaterLivingCost Λ_w r_w c_surf c_bulk K_bulk <
      interfacialWaterFrozenCost Λ_w r_w c_surf c_bulk K_bulk ∧
    2 * interfacialWaterLivingCost Λ_w r_w c_surf c_bulk K_bulk <
      2 * interfacialWaterFrozenCost Λ_w r_w c_surf c_bulk K_bulk ∧
    interfacialWaterFrozenCost Λ_w r_w c_surf c_bulk K_bulk -
      interfacialWaterLivingCost Λ_w r_w c_surf c_bulk K_bulk =
      Λ_w * edgeClrPotential r_w c_surf K_bulk ∧
    interfacialWaterFrozenCost Λ_w r_w c_surf c_bulk K_bulk =
      Λ_w * (c_bulk - c_surf) * Real.log (I0 K_bulk) := by
  have hVb_neg : edgeClrPotential r_w c_bulk K_bulk < 0 :=
    (edgeClrPotential_unique_min_supercrit hη hr hcb hKb heq).2
  have hVs_pos : 0 < edgeClrPotential r_w c_surf K_bulk := by
    have hsub := edgeClrPotential_unique_min_subcrit hr hcs0 hcs_sub hKb
    rwa [edgeClrPotential_zero] at hsub
  have hliv_pos : 0 < interfacialWaterLivingCost Λ_w r_w c_surf c_bulk K_bulk := by
    unfold interfacialWaterLivingCost
    rw [edgeClrPotential_zero]
    nlinarith
  have hdiff :
      interfacialWaterFrozenCost Λ_w r_w c_surf c_bulk K_bulk -
      interfacialWaterLivingCost Λ_w r_w c_surf c_bulk K_bulk =
      Λ_w * edgeClrPotential r_w c_surf K_bulk := by
    unfold interfacialWaterFrozenCost interfacialWaterLivingCost
    rw [edgeClrPotential_zero]
    ring
  have hlt : interfacialWaterLivingCost Λ_w r_w c_surf c_bulk K_bulk <
      interfacialWaterFrozenCost Λ_w r_w c_surf c_bulk K_bulk := by
    have hpos : 0 < Λ_w * edgeClrPotential r_w c_surf K_bulk := mul_pos hΛ hVs_pos
    linarith
  have hfrz_eq : interfacialWaterFrozenCost Λ_w r_w c_surf c_bulk K_bulk =
      Λ_w * (c_bulk - c_surf) * Real.log (I0 K_bulk) := by
    unfold interfacialWaterFrozenCost edgeClrPotential
    ring
  exact ⟨hliv_pos, hlt, by linarith, hdiff, hfrz_eq⟩

/-- Two-water-release free energy over a finite H-bond network `h : Fin m → ℝ`:
    forming one intramolecular H-bond (`D···W + A···W ⇌ D···A + W···W`) releases two
    first-shell interfacial waters to bulk, recovering `-2 * dF_surf * h_e`. -/
def twoWaterReleaseEnergy {m : ℕ} (dF_surf : ℝ) (h : Fin m → ℝ) : ℝ :=
  -(2 * dF_surf) * ∑ e : Fin m, h e

/-- **Headline Theorem 6B — Stoichiometric Valence Lower Bound & Zero-Unpaired Exactness of
    Two-Water-Release Free Energy:**
    For any finite H-bond network with non-negative occupancies `h_e ≥ 0` bounded by finite
    donor and acceptor valence budgets `vD, vA`:
    1. Zero energy when no complementary H-bond forms (`∀ e, h e = 0`);
    2. Strictly favorable (`< 0`) whenever at least one complementary H-bond forms (`∃ e, 0 < h e`);
    3. Globally bounded below by `-(2 * dF_surf) * min (∑ vD) (∑ vA)` (finite stoichiometric cap). -/
theorem twoWaterReleaseEnergy_valence_bounded {n m : ℕ}
    {dF_surf : ℝ} (hdF : 0 < dF_surf)
    (don acc : Fin m → Fin n) (vD vA : Fin n → ℝ) (h : Fin m → ℝ)
    (hh0 : ∀ e, 0 ≤ h e)
    (hcapD : ∀ j : Fin n, (∑ e ∈ Finset.univ.filter (fun e => don e = j), h e) ≤ vD j)
    (hcapA : ∀ j : Fin n, (∑ e ∈ Finset.univ.filter (fun e => acc e = j), h e) ≤ vA j) :
    ((∀ e, h e = 0) → twoWaterReleaseEnergy dF_surf h = 0) ∧
    ((∃ e, 0 < h e) → twoWaterReleaseEnergy dF_surf h < 0) ∧
    -(2 * dF_surf) * min (∑ j : Fin n, vD j) (∑ j : Fin n, vA j) ≤
      twoWaterReleaseEnergy dF_surf h := by
  have hsum_le_D : (∑ e : Fin m, h e) ≤ ∑ j : Fin n, vD j := by
    have hpart : (∑ e : Fin m, h e) =
        ∑ j : Fin n, ∑ e ∈ Finset.univ.filter (fun e => don e = j), h e := by
      rw [← Finset.sum_fiberwise_of_maps_to (g := don) (t := Finset.univ) (fun _ _ => Finset.mem_univ _)]
    rw [hpart]
    exact Finset.sum_le_sum fun j _ => hcapD j
  have hsum_le_A : (∑ e : Fin m, h e) ≤ ∑ j : Fin n, vA j := by
    have hpart : (∑ e : Fin m, h e) =
        ∑ j : Fin n, ∑ e ∈ Finset.univ.filter (fun e => acc e = j), h e := by
      rw [← Finset.sum_fiberwise_of_maps_to (g := acc) (t := Finset.univ) (fun _ _ => Finset.mem_univ _)]
    rw [hpart]
    exact Finset.sum_le_sum fun j _ => hcapA j
  have hsum_le_min : (∑ e : Fin m, h e) ≤ min (∑ j : Fin n, vD j) (∑ j : Fin n, vA j) :=
    le_min hsum_le_D hsum_le_A
  refine ⟨?_, ?_, ?_⟩
  · intro hz
    unfold twoWaterReleaseEnergy
    simp [hz]
  · intro ⟨e0, he0⟩
    unfold twoWaterReleaseEnergy
    have hsum_pos : 0 < ∑ e : Fin m, h e :=
      Finset.sum_pos' (fun e _ => hh0 e) ⟨e0, Finset.mem_univ e0, he0⟩
    nlinarith
  · unfold twoWaterReleaseEnergy
    nlinarith

/-- Local-patch linear transfer energy of a neutral non-H-bonding atom (`C` or thioether `S`):
    `E_lin(b) = -e_np * b + e_el * b = -(e_np - e_el) * b`. -/
def nonpolarLocalPatchEnergy (e_np e_el b : ℝ) : ℝ :=
  -e_np * b + e_el * b

/-- Monopole Gauss-Born transfer energy applied to an uncompensated non-H-bonding atom:
    `E_born(b) = -e_np * b + e_el * gaussBorn κ b`. -/
def nonpolarBornEnergy (κ e_np e_el b : ℝ) : ℝ :=
  -e_np * b + e_el * gaussBorn κ b

lemma gaussBorn_hasDerivAt {κ b : ℝ} (hd : κ * (1 - b) + b ≠ 0) :
    HasDerivAt (gaussBorn κ) (κ / (κ * (1 - b) + b) ^ 2) b := by
  unfold gaussBorn
  have hnum : HasDerivAt (fun t : ℝ => t) 1 b := hasDerivAt_id b
  have hden : HasDerivAt (fun t : ℝ => κ * (1 - t) + t) (1 - κ) b := by
    have h1 : HasDerivAt (fun t : ℝ => 1 - t) (-1) b := by
      convert (hasDerivAt_const b (1 : ℝ)).sub (hasDerivAt_id b) using 1
      ring
    convert (h1.const_mul κ).add (hasDerivAt_id b) using 1
    ring
  convert hnum.div hden hd using 1
  field_simp [hd]
  ring

/-- **Headline Theorem 6C — Exact Monopole Gauss-Born Core-Ejection Wall vs. Local-Patch
    Linear Hydrophobic Monotonicity:**
    For any neutral non-H-bonding hydrophobic atom (`e_el < e_np`) and dielectric contrast `κ`:
    1. Under local-patch linear desolvation, `nonpolarLocalPatchEnergy e_np e_el` is strictly
       decreasing everywhere and achieves its UNIQUE global minimum on `[0, 1]` at full core burial `b = 1`;
    2. Under monopole Gauss-Born desolvation, its exact radial slope at full burial `b = 1` is
       `E_born'(1) = κ * e_el - e_np`;
    3. Whenever `e_np < κ * e_el` (as for every aromatic `PHE/TRP/TYR` ring carbon and `MET/CSS`
       sulfur at `κ = ε_w / ε_o ≈ 36.8`), there STRICTLY EXISTS an interior partial burial
       `b₀ ∈ (0, 1)` with `E_born(b₀) < E_born(1)`, proving mathematically that monopole `f_Born`
       creates an unphysical core-ejection wall forbidding full hydrophobic burial! -/
theorem nonpolar_local_patch_monotone_vs_born_wall
    {κ e_np e_el : ℝ} (hnet : e_el < e_np) :
    StrictAnti (nonpolarLocalPatchEnergy e_np e_el) ∧
    (∀ b : ℝ, b < 1 → nonpolarLocalPatchEnergy e_np e_el 1 < nonpolarLocalPatchEnergy e_np e_el b) ∧
    HasDerivAt (nonpolarBornEnergy κ e_np e_el) (κ * e_el - e_np) 1 ∧
    (e_np < κ * e_el → ∃ b₀ ∈ Set.Ioo (0 : ℝ) 1,
      nonpolarBornEnergy κ e_np e_el b₀ < nonpolarBornEnergy κ e_np e_el 1) := by
  have hanti : StrictAnti (nonpolarLocalPatchEnergy e_np e_el) := by
    intro a b hab
    unfold nonpolarLocalPatchEnergy
    nlinarith
  have hd1 : HasDerivAt (nonpolarBornEnergy κ e_np e_el) (κ * e_el - e_np) 1 := by
    unfold nonpolarBornEnergy
    have h1 : HasDerivAt (fun b : ℝ => -e_np * b) (-e_np) 1 := by
      simpa using (hasDerivAt_id (1 : ℝ)).const_mul (-e_np)
    have hden : κ * (1 - (1 : ℝ)) + 1 ≠ 0 := by norm_num
    have h2 : HasDerivAt (fun b : ℝ => e_el * gaussBorn κ b) (e_el * (κ / (κ * (1 - 1) + 1) ^ 2)) 1 :=
      (gaussBorn_hasDerivAt hden).const_mul e_el
    convert h1.add h2 using 1
    ring
  refine ⟨hanti, fun b hb => hanti hb, hd1, ?_⟩
  intro hwall
  set slope := κ * e_el - e_np
  have hsl : 0 < slope := sub_pos.mpr hwall
  have hε : 0 < slope / 2 := by linarith
  have ho := (hasDerivAt_iff_isLittleO.mp hd1).bound hε
  rw [Metric.eventually_nhds_iff] at ho
  rcases ho with ⟨δ, hδ, hbound⟩
  let step := min (δ / 2) (1 / 2 : ℝ)
  have hstep_pos : 0 < step := lt_min (by linarith) (by norm_num)
  have hstep_lt_δ : step < δ := lt_of_le_of_lt (min_le_left _ _) (by linarith)
  have hstep_le_half : step ≤ 1 / 2 := min_le_right _ _
  let b₀ := 1 - step
  refine ⟨b₀, ⟨by linarith, by linarith⟩, ?_⟩
  have hdist : dist b₀ 1 < δ := by
    rw [Real.dist_eq]
    have hsub : b₀ - 1 = -step := by dsimp [b₀]; ring
    rw [hsub, abs_neg, abs_of_pos hstep_pos]
    exact hstep_lt_δ
  have hb := hbound hdist
  simp only [Real.norm_eq_abs, smul_eq_mul] at hb
  have habs : |b₀ - 1| = step := by
    have hsub : b₀ - 1 = -step := by dsimp [b₀]; ring
    rw [hsub, abs_neg, abs_of_pos hstep_pos]
  rw [habs] at hb
  have hupper := (abs_le.mp hb).2
  have hb0_sub : b₀ - 1 = -step := by dsimp [b₀]; ring
  rw [hb0_sub] at hupper
  nlinarith

/-- Exact Jackson §4.4 planar dielectric interface image charge for source `q` at the
    boundary between bulk water (`ε_w`) and protein interior (`ε_o`). -/
def maxwellImageCharge (ε_w ε_o q : ℝ) : ℝ :=
  q * (ε_w - ε_o) / (ε_w + ε_o)

/-- Exact planar dielectric interface effective permittivity `ε_int = (ε_w + ε_o) / 2`. -/
def maxwellInterfacePermittivity (ε_w ε_o : ℝ) : ℝ :=
  (ε_w + ε_o) / 2

/-- Zero-parameter Maxwell interface screened pairwise Coulomb energy
    `U_Coul(q1, q2, d) = C_e * q1 * q2 / (((ε_w + ε_o) / 2) * d)`. -/
def coulombInterface (C_e ε_w ε_o q1 q2 d : ℝ) : ℝ :=
  C_e * q1 * q2 / (maxwellInterfacePermittivity ε_w ε_o * d)

/-- **Headline Theorem 6D — Exact Maxwell Method-of-Images Interface Permittivity & Screened
    Coulomb Laws:**
    For any `C_e > 0`, `0 < ε_o < ε_w`, and separation `d > 0`:
    1. Exact method-of-images boundary identity: `(q + q_img) / ε_w = q / ((ε_w + ε_o) / 2)`;
    2. Strict permittivity bracket: `ε_o < ε_int < ε_w`;
    3. Exact charge-product sign separation (`< 0` salt bridges, `> 0` like-charge repulsion, `= 0` neutral);
    4. Strict screening bracket between interior (`ε_o`) and bulk water (`ε_w`) for salt bridges;
    5. Unconditional lower bound `-(C_e * |q1 * q2|) / (ε_int * d_min) ≤ U_Coul` for all `d ≥ d_min > 0`. -/
theorem maxwell_interface_coulomb_laws
    {C_e ε_w ε_o q1 q2 d : ℝ}
    (hCe : 0 < C_e) (heo : 0 < ε_o) (hwo : ε_o < ε_w) (hd : 0 < d) :
    (∀ q : ℝ, (q + maxwellImageCharge ε_w ε_o q) / ε_w = q / maxwellInterfacePermittivity ε_w ε_o) ∧
    (ε_o < maxwellInterfacePermittivity ε_w ε_o ∧ maxwellInterfacePermittivity ε_w ε_o < ε_w) ∧
    (q1 * q2 < 0 → coulombInterface C_e ε_w ε_o q1 q2 d < 0) ∧
    (0 < q1 * q2 → 0 < coulombInterface C_e ε_w ε_o q1 q2 d) ∧
    (q1 = 0 ∨ q2 = 0 → coulombInterface C_e ε_w ε_o q1 q2 d = 0) ∧
    (q1 * q2 < 0 →
      C_e * q1 * q2 / (ε_o * d) < coulombInterface C_e ε_w ε_o q1 q2 d ∧
      coulombInterface C_e ε_w ε_o q1 q2 d < C_e * q1 * q2 / (ε_w * d)) ∧
    (∀ d_min : ℝ, 0 < d_min → d_min ≤ d →
      -(C_e * |q1 * q2|) / (maxwellInterfacePermittivity ε_w ε_o * d_min) ≤
        coulombInterface C_e ε_w ε_o q1 q2 d) := by
  have hew : 0 < ε_w := lt_trans heo hwo
  have hsum_pos : 0 < ε_w + ε_o := by linarith
  have hint_pos : 0 < maxwellInterfacePermittivity ε_w ε_o := by
    unfold maxwellInterfacePermittivity; linarith
  have hden_pos : 0 < maxwellInterfacePermittivity ε_w ε_o * d := mul_pos hint_pos hd
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro q
    unfold maxwellImageCharge maxwellInterfacePermittivity
    field_simp [hew.ne', hsum_pos.ne']
    ring
  · unfold maxwellInterfacePermittivity
    constructor <;> linarith
  · intro hneg
    unfold coulombInterface
    have hnum : C_e * q1 * q2 < 0 := by
      have : C_e * (q1 * q2) < 0 := mul_neg_of_pos_of_neg hCe hneg
      linarith
    exact div_neg_of_neg_of_pos hnum hden_pos
  · intro hpos
    unfold coulombInterface
    have hnum : 0 < C_e * q1 * q2 := by
      have : 0 < C_e * (q1 * q2) := mul_pos hCe hpos
      linarith
    exact div_pos hnum hden_pos
  · intro hz
    unfold coulombInterface
    rcases hz with rfl | rfl <;> simp
  · intro hneg
    unfold coulombInterface maxwellInterfacePermittivity
    have hnum : C_e * q1 * q2 < 0 := by
      have : C_e * (q1 * q2) < 0 := mul_neg_of_pos_of_neg hCe hneg
      linarith
    have h1 : ε_o * d < (ε_w + ε_o) / 2 * d := by nlinarith
    have h2 : (ε_w + ε_o) / 2 * d < ε_w * d := by nlinarith
    have hdo : 0 < ε_o * d := mul_pos heo hd
    have hdm : 0 < (ε_w + ε_o) / 2 * d := mul_pos (by linarith) hd
    have hdw : 0 < ε_w * d := mul_pos hew hd
    constructor
    · rw [div_lt_div_iff₀ hdo hdm]; nlinarith
    · rw [div_lt_div_iff₀ hdm hdw]; nlinarith
  · intro d_min hdmin hle
    unfold coulombInterface
    have hdm_pos : 0 < maxwellInterfacePermittivity ε_w ε_o * d_min := mul_pos hint_pos hdmin
    have habs_le : -(C_e * |q1 * q2|) ≤ C_e * q1 * q2 := by
      have h := neg_abs_le (q1 * q2)
      nlinarith
    have h1 : -(C_e * |q1 * q2|) / (maxwellInterfacePermittivity ε_w ε_o * d) ≤
        C_e * q1 * q2 / (maxwellInterfacePermittivity ε_w ε_o * d) :=
      div_le_div_of_nonneg_right habs_le hden_pos.le
    have h2 : -(C_e * |q1 * q2|) / (maxwellInterfacePermittivity ε_w ε_o * d_min) ≤
        -(C_e * |q1 * q2|) / (maxwellInterfacePermittivity ε_w ε_o * d) := by
      rw [div_le_div_iff₀ hdm_pos hden_pos]
      have hnn : 0 ≤ C_e * |q1 * q2| := mul_nonneg hCe.le (abs_nonneg _)
      have hmul : maxwellInterfacePermittivity ε_w ε_o * d_min ≤
          maxwellInterfacePermittivity ε_w ε_o * d :=
        mul_le_mul_of_nonneg_left hle hint_pos.le
      nlinarith
    exact le_trans h2 h1

/-- Morse covalent disulfide singlet potential shifted to zero at dissociation:
    `V_SS(D, a, r_eq, r) = D * ((1 - e^{-a(r - r_eq)})² - 1) ≥ -D`. -/
def disulfideMorsePot (D_ss a_ss r_eq r : ℝ) : ℝ :=
  D_ss * ((1 - Real.exp (-(a_ss * (r - r_eq)))) ^ 2 - 1)

theorem disulfideMorsePot_ge_neg_depth {D_ss : ℝ} (hD : 0 ≤ D_ss) (a_ss r_eq r : ℝ) :
    -D_ss ≤ disulfideMorsePot D_ss a_ss r_eq r := by
  unfold disulfideMorsePot
  nlinarith [sq_nonneg (1 - Real.exp (-(a_ss * (r - r_eq))))]

/-- Idealized continuous six-term Stage B.3 energy functional combining ALL six certified laws:
    1. covalent `sp³` threefold torsion (`sp3TorsionPot`),
    2. non-negative steric Pauli wall (`pauliWall ≥ 0`) + matched covalent singlet disulfide Morse wells,
    3. two-submanifold (`SC ⊔ BB`) polar monopole Gauss-Born desolvation,
    4. nonpolar local-patch linear transfer (fixed per-atom scales `eNp_np, eEl_np`),
    5. Maxwell method-of-images interface screened pairwise Coulomb over charged pairs (with `d ≥ d_min`),
    6. stoichiometric living `CliffordCLR` two-water-release free energy.
    *Modeling boundary:* This continuous fixed-coefficient functional is the idealized analytical
    counterpart of the Python Stage B.3 packer; the discrete packer additionally evaluates nonpolar
    surface tension on polar heteroatoms, geometry-dependent self-exposure `A_self(x)`, a `10 Å`
    Coulomb cutoff, and performs discrete monotone Gauss-Seidel coordinate descent rather than
    continuous-time gradient flow. -/
def stageB3CompleteEnergy
    {d k m_ss m_hb : ℕ} {SC BB NP Q : Type*}
    [Fintype SC] [Fintype BB] [Fintype NP] [Fintype Q]
    (B3 : Fin k → ℝ) (chi : Fin k → (Fin d → ℝ) → ℝ)
    (pauliWall : (Fin d → ℝ) → ℝ)
    (D_ss a_ss r_eq : Fin m_ss → ℝ) (d_ss : Fin m_ss → (Fin d → ℝ) → ℝ)
    (κ : ℝ) (dSC : SC → ℝ) (bSC satSC : SC → (Fin d → ℝ) → ℝ)
    (dBB : BB → ℝ) (bBB satBB : BB → (Fin d → ℝ) → ℝ)
    (eNp_np eEl_np : NP → ℝ) (bNP : NP → (Fin d → ℝ) → ℝ)
    (C_e ε_w ε_o : ℝ) (q1 q2 : Q → ℝ) (dQ : Q → (Fin d → ℝ) → ℝ)
    (dF_surf : ℝ) (hHB : (Fin d → ℝ) → Fin m_hb → ℝ)
    (x : Fin d → ℝ) : ℝ :=
  (∑ a : Fin k, sp3TorsionPot (B3 a) (chi a x)) +
  pauliWall x +
  (∑ s : Fin m_ss, disulfideMorsePot (D_ss s) (a_ss s) (r_eq s) (d_ss s x)) +
  twoSubmanifoldElectrostatic κ dSC (fun i => bSC i x) (fun i => satSC i x)
    dBB (fun j => bBB j x) (fun j => satBB j x) +
  (∑ a : NP, nonpolarLocalPatchEnergy (eNp_np a) (eEl_np a) (bNP a x)) +
  (∑ p : Q, coulombInterface C_e ε_w ε_o (q1 p) (q2 p) (dQ p x)) +
  twoWaterReleaseEnergy dF_surf (hHB x)

/-- **Headline Theorem 6E — Unconditional Global Lower Bound & Specialized Living Co-Annealing
    Chain for the Idealized Continuous Six-Term Stage B.3 Functional:**
    Proves an explicit finite global lower bound on `stageB3CompleteEnergy` under its stated
    hypotheses AND directly specializes Foundation `Module 99`'s continuous-time coupled `(x, K)`
    living Lyapunov descent (`dF/dt ≤ 0` under smooth derivative hypotheses on `livingPolypeptideEnergy`),
    variational dominance over frozen controls, and subcritical trap annealing onto `stageB3CompleteEnergy`.
    (Does not claim to certify discrete Gauss-Seidel search or geometry-varying `A_self(x)`.) -/
theorem stageB3CompleteEnergy_lower_bound_and_living_coannealing
    {d k m_ss n_pol m_hb m_clr : ℕ} {SC BB NP Q : Type*}
    [Fintype SC] [Fintype BB] [Fintype NP] [Fintype Q]
    (B3 : Fin k → ℝ) (hB3 : ∀ a, 0 ≤ B3 a) (chi : Fin k → (Fin d → ℝ) → ℝ)
    (pauliWall : (Fin d → ℝ) → ℝ) (hPauli : ∀ x, 0 ≤ pauliWall x)
    (D_ss a_ss r_eq : Fin m_ss → ℝ) (hDss : ∀ s, 0 ≤ D_ss s) (d_ss : Fin m_ss → (Fin d → ℝ) → ℝ)
    {κ : ℝ} (hκ : 0 < κ) (dSC : SC → ℝ) (hdSC : ∀ i, 0 ≤ dSC i)
    (bSC satSC : SC → (Fin d → ℝ) → ℝ)
    (dBB : BB → ℝ) (hdBB : ∀ j, 0 ≤ dBB j)
    (bBB satBB : BB → (Fin d → ℝ) → ℝ)
    (eNp_np eEl_np : NP → ℝ) (heNp : ∀ a, 0 ≤ eNp_np a) (heEl : ∀ a, 0 ≤ eEl_np a)
    (bNP : NP → (Fin d → ℝ) → ℝ)
    {C_e ε_w ε_o d_min : ℝ} (hCe : 0 < C_e) (heo : 0 < ε_o) (hwo : ε_o < ε_w) (hdmin : 0 < d_min)
    (q1 q2 : Q → ℝ) (dQ : Q → (Fin d → ℝ) → ℝ)
    {dF_surf : ℝ} (hdF : 0 < dF_surf)
    (don acc : Fin m_hb → Fin n_pol) (vD vA : Fin n_pol → ℝ)
    (hHB : (Fin d → ℝ) → Fin m_hb → ℝ)
    (Λ r η : Fin m_clr → ℝ) (c : Fin m_clr → (Fin d → ℝ) → ℝ)
    (hΛ : ∀ e, 0 < Λ e) (hr : ∀ e, 0 < r e) (hη : ∀ e, 0 < η e)
    (e_trap : Fin m_clr) {c_trap : ℝ} (hc0 : 0 ≤ c_trap) (hsub : c_trap * r e_trap < 4) :
    let U_comp := stageB3CompleteEnergy B3 chi pauliWall D_ss a_ss r_eq d_ss
      κ dSC bSC satSC dBB bBB satBB eNp_np eEl_np bNP C_e ε_w ε_o q1 q2 dQ dF_surf hHB
    let L_comp : ℝ :=
      -(∑ s : Fin m_ss, D_ss s) - (∑ a : NP, eNp_np a) -
      (∑ p : Q, C_e * |q1 p * q2 p| / (maxwellInterfacePermittivity ε_w ε_o * d_min)) -
      (2 * dF_surf) * min (∑ j : Fin n_pol, vD j) (∑ j : Fin n_pol, vA j)
    (∀ x : Fin d → ℝ,
      (∀ i, 0 ≤ bSC i x) → (∀ i, bSC i x ≤ 1) →
      (∀ i, 0 ≤ satSC i x) → (∀ i, satSC i x ≤ 1) →
      (∀ j, 0 ≤ bBB j x) → (∀ j, bBB j x ≤ 1) →
      (∀ j, 0 ≤ satBB j x) → (∀ j, satBB j x ≤ 1) →
      (∀ a, 0 ≤ bNP a x) → (∀ a, bNP a x ≤ 1) →
      (∀ p, d_min ≤ dQ p x) →
      (∀ e, 0 ≤ hHB x e) →
      (∀ j, (∑ e ∈ Finset.univ.filter (fun e => don e = j), hHB x e) ≤ vD j) →
      (∀ j, (∑ e ∈ Finset.univ.filter (fun e => acc e = j), hHB x e) ≤ vA j) →
      L_comp ≤ U_comp x) ∧
    (∀ (x : ℝ → Fin d → ℝ) (K : ℝ → Fin m_clr → ℝ) (t : ℝ)
      (μ : Fin d → ℝ) (gU : Fin d → ℝ) (gc : Fin m_clr → Fin d → ℝ),
      (∀ i, 0 ≤ μ i) →
      let gTot : Fin d → ℝ := fun i => gU i - ∑ e : Fin m_clr, Λ e * Real.log (I0 (K t e)) * gc e i
      let dx : Fin d → ℝ := fun i => -(μ i * gTot i)
      let dK : Fin m_clr → ℝ := fun e => alignedCliffordCLR_U1 (η e) (r e) (c e (x t)) (K t e)
      HasDerivAt (fun s => U_comp (x s)) (∑ i : Fin d, gU i * dx i) t →
      (∀ e : Fin m_clr, HasDerivAt (fun s => c e (x s)) (∑ i : Fin d, gc e i * dx i) t) →
      (∀ e : Fin m_clr, HasDerivAt (fun s => K s e) (dK e) t) →
      let diss : ℝ := -(∑ i : Fin d, μ i * gTot i ^ 2) - ∑ e : Fin m_clr, (Λ e / η e) * dK e ^ 2
      HasDerivAt (fun s => livingPolypeptideEnergy U_comp Λ r c (x s) (K s)) diss t ∧
      diss ≤ 0 ∧
      ((∃ i : Fin d, 0 < μ i ∧ gTot i ≠ 0) ∨ (∃ e : Fin m_clr, dK e ≠ 0) → diss < 0)) ∧
    (∀ (x : Fin d → ℝ) (Kstar K₀ : Fin m_clr → ℝ),
      (∀ e, 0 ≤ c e x) → (∀ e, 0 ≤ K₀ e) →
      (∀ e, (c e x * r e ≤ 4 ∧ Kstar e = 0) ∨
        (0 < c e x ∧ 0 < Kstar e ∧ alignedCliffordCLR_U1 (η e) (r e) (c e x) (Kstar e) = 0)) →
      livingPolypeptideEnergy U_comp Λ r c x Kstar ≤ livingPolypeptideEnergy U_comp Λ r c x K₀ ∧
      ((∃ e : Fin m_clr, K₀ e ≠ Kstar e) →
        livingPolypeptideEnergy U_comp Λ r c x Kstar < livingPolypeptideEnergy U_comp Λ r c x K₀)) ∧
    (0 < subcriticalDecayRate (η e_trap) (r e_trap) c_trap ∧
      ∀ (K_e : ℝ → ℝ) (T : ℝ), 0 ≤ T →
        (∀ t ∈ Set.Icc 0 T, 0 < K_e t) →
        (∀ t ∈ Set.Icc 0 T, HasDerivAt K_e (alignedCliffordCLR_U1 (η e_trap) (r e_trap) c_trap (K_e t)) t) →
        contactUnpinBarrier (Λ e_trap) c_trap (K_e T) ≤
          (Λ e_trap * c_trap / 4) * K_e 0 ^ 2 *
            Real.exp (-2 * subcriticalDecayRate (η e_trap) (r e_trap) c_trap * T)) := by
  intro U_comp L_comp
  have hmod99 := living_polypeptide_lyapunov_and_variational_dominance U_comp Λ r η c hΛ hr hη
  have hanneal := living_kinetic_trap_annealing_law (hη e_trap) (hr e_trap) (hΛ e_trap) hc0 hsub
  refine ⟨?_, hmod99.1, hmod99.2, ⟨hanneal.1, fun K_e T hT hKp hKd => (hanneal.2.1 K_e T hT hKp hKd).2.2⟩⟩
  intro x hbSC0 hbSC1 hsSC0 hsSC1 hbBB0 hbBB1 hsBB0 hsBB1 hbNP0 hbNP1 hdQ hh0 hcapD hcapA
  dsimp [U_comp, L_comp]
  unfold stageB3CompleteEnergy
  have htor : 0 ≤ ∑ a : Fin k, sp3TorsionPot (B3 a) (chi a x) :=
    Finset.sum_nonneg fun a _ => (sp3TorsionPot_bounds (hB3 a) (chi a x)).1
  have hpw : 0 ≤ pauliWall x := hPauli x
  have hss : -(∑ s : Fin m_ss, D_ss s) ≤
      ∑ s : Fin m_ss, disulfideMorsePot (D_ss s) (a_ss s) (r_eq s) (d_ss s x) := by
    rw [← Finset.sum_neg_distrib]
    exact Finset.sum_le_sum fun s _ => disulfideMorsePot_ge_neg_depth (hDss s) _ _ _
  have hpol : 0 ≤ twoSubmanifoldElectrostatic κ dSC (fun i => bSC i x) (fun i => satSC i x)
      dBB (fun j => bBB j x) (fun j => satBB j x) :=
    twoSubmanifold_nonneg hκ dSC (fun i => bSC i x) (fun i => satSC i x)
      dBB (fun j => bBB j x) (fun j => satBB j x)
      hdSC hbSC0 hbSC1 hsSC0 hsSC1 hdBB hbBB0 hbBB1 hsBB0 hsBB1
  have hnp : -(∑ a : NP, eNp_np a) ≤ ∑ a : NP, nonpolarLocalPatchEnergy (eNp_np a) (eEl_np a) (bNP a x) := by
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_le_sum fun a _ => ?_
    unfold nonpolarLocalPatchEnergy
    nlinarith [heNp a, heEl a, hbNP0 a, hbNP1 a]
  have hcoul : -(∑ p : Q, C_e * |q1 p * q2 p| / (maxwellInterfacePermittivity ε_w ε_o * d_min)) ≤
      ∑ p : Q, coulombInterface C_e ε_w ε_o (q1 p) (q2 p) (dQ p x) := by
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_le_sum fun p _ => ?_
    have hdp : 0 < dQ p x := lt_of_lt_of_le hdmin (hdQ p)
    have hcl := (maxwell_interface_coulomb_laws (q1 := q1 p) (q2 := q2 p) hCe heo hwo hdp).2.2.2.2.2.2
      d_min hdmin (hdQ p)
    simpa [neg_div] using hcl
  have hrel : -(2 * dF_surf) * min (∑ j : Fin n_pol, vD j) (∑ j : Fin n_pol, vA j) ≤
      twoWaterReleaseEnergy dF_surf (hHB x) :=
    (twoWaterReleaseEnergy_valence_bounded hdF don acc vD vA (hHB x) hh0 hcapD hcapA).2.2
  linarith

end

end CovalentForceBalancedLivingPacking

#print axioms CovalentForceBalancedLivingPacking.nodeBarrier_hasDerivAt
#print axioms CovalentForceBalancedLivingPacking.nodeBarrier_tangent_lt
#print axioms CovalentForceBalancedLivingPacking.edgeDual_hasDerivAt
#print axioms CovalentForceBalancedLivingPacking.edgeDual_tangent_le
#print axioms CovalentForceBalancedLivingPacking.crowdingDual_hasPartialDerivAt
#print axioms CovalentForceBalancedLivingPacking.crowdingDual_tangent_lt
#print axioms CovalentForceBalancedLivingPacking.crowdingDual_strictConvexOn
#print axioms CovalentForceBalancedLivingPacking.crowdingDual_existsUnique_minimizer
#print axioms CovalentForceBalancedLivingPacking.crowdingDual_isMin_iff_kkt
#print axioms CovalentForceBalancedLivingPacking.crowdingDual_kkt_iff_valence_fixedPoint
#print axioms CovalentForceBalancedLivingPacking.crowdingDual_existsUnique_valence_fixedPoint
#print axioms CovalentForceBalancedLivingPacking.living_vs_frozen_clr_envelope_tangency
#print axioms CovalentForceBalancedLivingPacking.twoSubmanifold_zero_surface_overforgiveness
#print axioms CovalentForceBalancedLivingPacking.twoSubmanifold_nonneg
#print axioms CovalentForceBalancedLivingPacking.twoSubmanifold_sc_bb_hbond_desolvation_reciprocity
#print axioms CovalentForceBalancedLivingPacking.sp3TorsionPot_bounds
#print axioms CovalentForceBalancedLivingPacking.sp3TorsionPot_eclipsed_eq_barrier
#print axioms CovalentForceBalancedLivingPacking.sp3TorsionPot_staggered_sin_sq
#print axioms CovalentForceBalancedLivingPacking.sp3TorsionPot_staggered_curvature
#print axioms CovalentForceBalancedLivingPacking.sp3_torsion_sublevel_confinement_and_lp095_tetrahedron
#print axioms CovalentForceBalancedLivingPacking.mutualNearestDisulfide_is_matching
#print axioms CovalentForceBalancedLivingPacking.disulfide_matching_card_neighbors_le_one
#print axioms CovalentForceBalancedLivingPacking.lp096_disulfide_singlet_channel_switch
#print axioms CovalentForceBalancedLivingPacking.ttDamp6_hasDerivAt
#print axioms CovalentForceBalancedLivingPacking.ttAuxG_hasDerivAt
#print axioms CovalentForceBalancedLivingPacking.ttAuxG_pos
#print axioms CovalentForceBalancedLivingPacking.ttForceRatioQ_hasDerivAt
#print axioms CovalentForceBalancedLivingPacking.ttForceRatioQ_strictMonoOn
#print axioms CovalentForceBalancedLivingPacking.ttForceBalanceA_pos_iff
#print axioms CovalentForceBalancedLivingPacking.ttForceBalanceA_strictMono_rc
#print axioms CovalentForceBalancedLivingPacking.ttPairPot_hasDerivAt_all
#print axioms CovalentForceBalancedLivingPacking.ttPairPot_unique_global_minimum
#print axioms CovalentForceBalancedLivingPacking.nonbonded_tt_bounded_below_and_local_delta
#print axioms CovalentForceBalancedLivingPacking.nonbonded_local_update_delta_exact
#print axioms CovalentForceBalancedLivingPacking.backrub_hinge_cos_exact
#print axioms CovalentForceBalancedLivingPacking.backrub_hinge_first_variation
#print axioms CovalentForceBalancedLivingPacking.stageB3GeomEnergy_lower_bound
#print axioms CovalentForceBalancedLivingPacking.stageB3_living_coannealing_foundation_chain
#print axioms CovalentForceBalancedLivingPacking.interfacialWater_living_lt_frozen
#print axioms CovalentForceBalancedLivingPacking.twoWaterReleaseEnergy_valence_bounded
#print axioms CovalentForceBalancedLivingPacking.nonpolar_local_patch_monotone_vs_born_wall
#print axioms CovalentForceBalancedLivingPacking.maxwell_interface_coulomb_laws
#print axioms CovalentForceBalancedLivingPacking.disulfideMorsePot_ge_neg_depth
#print axioms CovalentForceBalancedLivingPacking.stageB3CompleteEnergy_lower_bound_and_living_coannealing

---
doc_id: foundation-coupled-living-gauss-born-polar-lattice-protocol-001
version: 1.0.2
last_updated: 2026-12-28
status: preregistered
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-maxwell-source-polar-compensated-transfer-results-001
    relationship: extends
  - doc_id: foundation-signed-amphipathic-living-transfer-results-001
    relationship: follows
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [CliffordCLR, Gauss-Born, dielectric-screening, MaxStress_tess, directional-hbond, valence-conservation, living-lattice, sidechain-packing, stageB1]
last_sync: 2026-12-28
sync_notes: Pre-run preregistered protocol v1.0.2 incorporating Astra & Fable Round 2 surgical fixes (G4d living_same_pol_ctrl causal control + explicit attribution metric + per-arm FP telemetry + per-edge theorem clarification).
---

# Rung 31 Stage B.1 — Pre-Registered Protocol: Coupled Living Gauss-Flux Born Screening, Directional Valence-Capped `CliffordCLR` Polar Lattice & Polar-Coupled Side-Chain Packing

## 1. Scientific Motivation & Exact Zero-Parameter Physics (Always Living `dK/dt ≠ 0` vs. Frozen `dK/dt = 0`)

Independent forensic audits of sealed Stage A.8 (`890c43e2dbd3ad29ba3eed539ce6309177bb789d`, `docs/audits/maxwell-source-polar-compensated-transfer/`) established four concrete physical mechanisms behind Stage A.8's split outcome (`G1 = PASS`, residue replication `PASS`, `MaxStress_tess` outperforming both `A7_tess` and `MaxStress_E2`, while `MaxStress_E2` regressed on per-atom burial and Phase 5 `H2` dropped to `39/72` with `7` decoys below native):
1. **Lock `MaxStress_tess`, permanently drop `MaxStress_E2`:** Topological SES-owner `MaxStress_tess` (`w_t = q_ind^2 / W_t`) cleanly eliminated Stage A.7's cross-sign artifacts and won on `40/40` PDBs over `MaxStress_E2` and `38/40` over `A7_tess`.
2. **Linear-SASA bare-ion overcharge:** Scaling full bare-ion desolvation (`~55.7 kcal/mol` on `LYS/ARG/ASP/GLU`) linearly with fractional burial `b_a` charges `+27.9 kcal/mol` on a half-exposed surface ion (`b_a = 0.50`). Under **exact zero-parameter Gauss-flux Born dielectric screening**, an atom's exposed water fraction `(1 - b_a)` and buried protein-interior fraction `b_a` conduct electric displacement flux in parallel across the sealed Stage A.3/A.4 dielectric contrast $\kappa = \varepsilon_w / \varepsilon_o = 72.4407 / 1.9685 = 36.7991$:
   $$f_{\text{Born}}(b;\,\kappa) = \frac{b}{\kappa(1 - b) + b} \in [0, 1].$$
   At $b = 0.50$, $f_{\text{Born}}(0.50; \kappa) = 0.02646$ (`18.9×` smaller than linear `0.50`), rising steeply to `1.0` only as $b \to 1$.
3. **Unoriented, unlimited-partner, short-range-unsafe contact proxy + `|i-j| = 1` adjacent-peptide crowding:** Stage A.8's isotropic `i ≠ j` contact proxy lacked a Pauli inner floor (crediting severe overlaps such as `2.09 Å` `LYS31.NZ–LEU35.O` on Phase 5 `1VII #38`), lacked covalent donor/acceptor directionality, lacked proton/lone-pair valence caps, and included `|i - j| = 1` adjacent backbone crowding.
4. **H-bond-repelling steric-only side-chain packer:** Stage A.6's steric-only packer imposed a uniform `d_lo = R_vdW(a) + R_vdW(b)` (`3.168 Å` for N–O) hard wall with zero H-bond attraction, treating real `2.65–2.95 Å` native H-bonds and salt bridges as clashes and collapsing buried ionic satisfaction on rebuilt backbones.

Stage B.1 resolves all four mechanisms jointly with **ZERO continuous fitted parameters, ZERO neural networks / ML, ZERO empirical rotamer or max-ASA tables, ZERO `SSBOND` header peeking, and strictly living `CliffordCLR` (`dK/dt ≠ 0`) dynamics paired against explicit frozen static (`dK/dt = 0`) and wrong-chemistry controls**:

### 1.1 Locked `MaxStress_tess` Nonpolar / Electrostatic Split (24 Species)
For all 24 Stage A/A.5/A.6 species (`22` Stage A + `NMA` + `Ac_Pyr`, plus peptide-context `PRO = Ac_Pyr - NMA` across `CB/CG/CD` and half-cystine `CSS` from `CYS_SS`), total oil-to-water heavy-group transfer is decomposed additively into:
- **Nonpolar cavity + dispersion ($\sigma_a^{\text{np}} > 0$ on every heavy atom):** exact Minkowski cavity work under curved living `CliffordCLR` water tension (vs. frozen `dK/dt = 0` tension) plus Tang–Toennies water dispersion minus cyclohexane oil cavity + dispersion, orbit-averaged over `SYMMETRY_ORBITS`.
- **Electrostatic solvation ($\sigma_a^{\text{el}} \le 0$ on every heavy atom):** Landau–Lifshitz Maxwell boundary stress $w_t^{\text{Max}} = q_{\text{ind}}(r_t)^2 / W_t$ accumulated onto topological SES (water) / union-sphere (oil) heavy-atom groups (`MaxStress_tess`), orbit-averaged over `SYMMETRY_ORBITS`. (For peptide-context `PRO = Ac_Pyr - NMA`, the tiny `+0.100 kcal/mol` positive electrostatic difference from losing NMA's amide N–H donor is absorbed conservatively into the nonpolar `PRO` ring term so `sigma_el(PRO) = 0` and exact molecular transfer conservation is preserved.)
Exact additive identity $\sigma_a^{\text{np}} + \sigma_a^{\text{el}} = \sigma_a^{\text{MaxStress\_tess}}$ holds to `< 1e-12`, and full end-to-end `E(3)+reflection` invariance (against sealed Stage A.6 rotated/reflected QM-SCRF potentials) holds to `< 1e-9` on both intensive $\sigma_a$ and extensive $\Delta G_a^{\text{orb}}$.

### 1.2 Dead-Zone-Free Pauli-Safe Radial Window, $C^1$ Covalent Orbital Cones & Finite-Valence Coupled Living `CliffordCLR` Network
- **Sequence separation:** Strictly $|{\text{res}}_a - {\text{res}}_b| \ge 2$.
- **Zero-parameter covalent X–H lengths from sealed Stage A monomers:** $r_{\text{OH}} = 0.9431\text{ Å}$ (water monomer), $r_{\text{NH}} = 0.9907\text{ Å}$ (trans-NMA), $r_{\text{SH}} = 1.3545\text{ Å}$ (CYS).
- **Separated Pauli-onset and stretched solvent-exclusion radial factors (zero short-bond dead zone):** For a directed candidate `D-H···A` edge with $d_{\min} = r_{\text{cov}}(D\text{–}H) + R_{\text{vdW}}(A)$, $d_{\text{lo}} = R_{\text{vdW}}(D) + R_{\text{vdW}}(A)$, $d_{\text{eq}} = \frac{1}{2}(d_{\min} + d_{\text{lo}})$, and $d_{\text{hi}} = d_{\text{lo}} + 2 R_w$:
  - Short-range Pauli onset factor $s_{\text{pauli}}(d) \in [0, 1]$ (`0` for $d \le d_{\min}$, smooth $C^1$ raised cosine on $(d_{\min}, d_{\text{eq}})$, `1` for $d \ge d_{\text{eq}}$): strictly zero on sub-Pauli overlaps ($d \le d_{\min}$, including `2.09 Å` `1VII #38`), strictly positive throughout $(d_{\min}, d_{\text{eq}})$ so tight `2.60–2.85 Å` crystal H-bonds and salt bridges receive smooth physical credit with zero dead zone.
  - Stretched solvent-exclusion support $s_{\text{stretch}}(d) \in [0, 1]$ (`1` for $d \le d_{\text{lo}}$, smooth $C^1$ raised cosine on $(d_{\text{lo}}, d_{\text{hi}})$, `0` for $d \ge d_{\text{hi}}$): enters `CliffordCLR` directly so the exact water-break bifurcation occurs exclusively on the stretched solvent-exclusion branch ($d > d_{\text{lo}}$) and under valence overcrowding.
- **Zero-parameter $C^1$ covalent orbital-cone directional kernel:** Each polar heavy atom's unit orbital axis $\hat{u}_a$ is constructed directly from bonded heavy-atom geometry with IUPAC hybridization cone half-angle cosine $\mu_{0,a} \in \{1.0 \text{ (linear sp2 bisector)},\; 1/2 \text{ (trigonal sp2)},\; 1/3 \text{ (tetrahedral sp3)}\}$:
  $$g(\mu;\,\mu_0) = \begin{cases} 0 & \mu \le 0, \\ \frac{1}{2}(1 - \cos(\pi\mu/\mu_0)) & 0 < \mu < \mu_0, \\ 1 & \mu \ge \mu_0, \end{cases} \qquad g_{ab} = g(\hat{u}_a \cdot \hat{r}_{ab};\,\mu_{0,a})\, g(\hat{u}_b \cdot (-\hat{r}_{ab});\,\mu_{0,b}) \in [0, 1].$$
- **Sealed molecular chemistry parity (`HIS` tautomer & `CSS` disulfides):** Every polar site carries exact IUPAC pH 7.0 donor/acceptor capacities $(v_D(a), v_A(a))$ matching our sealed Stage A molecular geometries — specifically neutral $\varepsilon$-tautomer `HIS` uses `NE2 = (1, 0)` (protonated donor) and `ND1 = (0, 1)` (unprotonated lone-pair acceptor), and disulfide-bonded `CSS` suppresses `SG` donor capacity consistently across BOTH packing and scoring (backbone-inferred `CSS` for rebuilt/threaded structures, crystal `SG–SG` for deposited crystals; zero `SSBOND` header peeking).
- **Coupled finite-valence living `CliffordCLR` network (`dK_e/dt ≠ 0` vs. frozen `dK_e/dt = 0`):**
  For amphiprotic pairs (`can_ab` and `can_ba`), the single direction with higher combined radial factor $s_{\text{pauli}} s_{\text{stretch}}$ (breaking ties by donor orbital cosine $\mu_a$ vs. $\mu_b$, then site index) is retained so one physical H-bond is never double-counted. Damped fixed-point relaxation (`max_iter = 200`, relaxation weight `0.15`, tol `1e-11`) couples all edges through valence competition:
  $$\phi_D(a) = \min\!\left(1,\, \frac{v_D(a)}{\sum_{e\text{ out of }a} h_e}\right), \qquad \phi_A(b) = \min\!\left(1,\, \frac{v_A(b)}{\sum_{e\text{ into }b} h_e}\right),$$
  $$h_e^{\text{new}} = s_{\text{pauli}}(d_e) \cdot g_{ab} \cdot h_{\text{CLR}}\!\left(s_{\text{stretch}}(d_e)\sqrt{\phi_D(D)\phi_A(A)};\,\text{mode}\right),$$
  followed by exact stoichiometric normalization $h_e^{\text{cap}} = h_e \cdot \min(1, \phi_D(D), \phi_A(A))$ guaranteeing exact proton conservation $\sum_{\text{out of }a} h_e^{\text{cap}} \le v_D(a)$ and exact lone-pair conservation $\sum_{\text{into }b} h_e^{\text{cap}} \le v_A(b)$ (proved in Lean 4). Maximum fixed-point residuals across all protein solves are recorded and verified. Valence-normalized site satisfaction is $I_a^{\text{val}} = \min\!\left(1,\, (L_D^{\text{cap}}(a) + L_A^{\text{cap}}(a)) / (v_D(a) + v_A(a))\right) \in [0, 1]$.

### 1.3 Unified Compensated Transfer Energy — Explicit Mechanistic Contrast
On every non-GLY side-chain heavy atom $a$ with $A_{\text{bur}}(a) = \max(0, A_{\text{self}}(a) - A_{\text{folded}}(a))$, fractional burial $b_a = A_{\text{bur}}(a) / A_{\text{self}}(a) \in [0, 1]$, nonpolar transfer $E_a^{\text{np}} = -\sigma_a^{\text{np}} A_{\text{bur}}(a)$, and full bare electrostatic desolvation $E_a^{\text{el,full}} = \max(0, -\sigma_a^{\text{el}} A_{\text{self}}(a))$:
- **Primary Mechanism A (`GaussBorn_Occl`):**
  $$E_a^{\text{Occl}} = E_a^{\text{np}} + E_a^{\text{el,full}} \cdot f_{\text{Born}}\!\left(b_a (1 - I_a^{\text{val}});\,\kappa\right).$$
- **Secondary Mechanistic Contrast B (`GaussBorn_CappedExch`):**
  $$E_a^{\text{CapHB}} = E_a^{\text{np}} + \max\!\left(0,\; E_a^{\text{el,full}} \cdot f_{\text{Born}}(b_a;\,\kappa) - \frac{1}{2} e_{\text{hb0}} \sum_{e \ni a} h_e^{\text{cap}}\right),$$
  where $e_{\text{hb0}} = 4.440425\text{ kcal/mol}$ is the exact sealed Stage A Block 2 counterpoise water-dimer H-bond energy.
- **Controls evaluated side-by-side:** Pure nonpolar baseline (`e_np`), Linear-SASA `MaxStress_tess` (`lin_unc`, `lin_comp`), Uncompensated Gauss-Born (`born_unc`, $I \equiv 0$), Frozen static `CliffordCLR` (`dK/dt = 0`), Same-polarity incompatible directional control (`pure_same`: `D–D / A–A`), Wrong-chemistry carbon-crowding control (`apolar_c`: pairing polar atoms against $|i-j|\ge 2$ heavy carbons under the same radial/valence-capped `CliffordCLR` kernel), and 200-seed deterministic atom-type shuffles (`SHUFFLE_SEEDS_B1 = 3801..4000`).

### 1.4 Polar-Coupled Living `CliffordCLR` Side-Chain Rotamer Packing (`dK/dt ≠ 0` vs. Frozen vs. Clash-Only)
Using the exact same zero-parameter canonical staggered rotamer wells (`CANONICAL_ROTAMERS`), covalent $\ge 1\text{–}4$ masks (`INTRA_CLASH_MASKS`), backbone-inferred disulfide `CSS` suppression, and 2-pass deterministic Gauss-Seidel schedule as Stage A.6:
- For aligned complementary polar pairs (`|res_a - res_b| >= 2`, $g_{ab} > 0$), the Pauli cutoff continuously shifts from $d_{\text{lo}}$ down to $d_{\text{cut}}(g_{ab}) = d_{\text{lo}} - g_{ab}(d_{\text{lo}} - d_{\min})$ (eliminating artificial steric repulsion on real `2.60–2.95 Å` H-bonds/salt bridges while keeping full 4th-power Pauli repulsion below $d_{\min}$ or on misaligned contacts).
- Local rotamer objective: $E_{\text{rot}} = K_{\text{Pauli}} \sum (1 - d / d_{\text{cut}})_+^4 - \sum_e e_{\text{hb0}} (2 \text{ if salt bridge else } 1) s_{\text{pauli}}(d_e) g_{ab} h_{\text{CLR}}(s_{\text{stretch}}(d_e);\text{mode})$, where $K_{\text{Pauli}} = (dE_{\text{CP}}(2.50\text{ Å}) - dE_{\text{CP}}(3.00\text{ Å})) / (1 - 2.50 / (2 R_{\text{vdW}}(\text{O})))^4 = 4749.80\text{ kcal/mol}$ is derived strictly from the sealed Stage A Block 2 water-dimer radial scan. *(Disclosure: the local pairwise Gauss-Seidel packer reward is uncapped per step for speed, whereas all post-packing scoring and energy evaluations strictly apply the coupled finite-valence network.)*

---

## 2. Immutable Upstream Pins (85 Files) & Strictly Blind Stage B.1 Atomic-Resolution X-Ray 10-PDB Panel

All `70` pinned upstream files from Stage A.8 + `5` sealed Stage A.8 JSONs (`source.json`, `block1_living_clr_hbond.json`, `block2_maxwell_source_aa.json`, `block3_compensated_protein_transfer.json`, `summary.json`) + `10` brand-new strictly blind atomic-resolution (`0.62–1.10 Å`) biologically monomeric globular X-ray crystal structures (`experiments/lattice_physics/data/pdb_stageB1_blind10_xray_v1/`, `1,037` residues / `962` non-GLY, `10/10` `X-RAY DIFFRACTION <= 1.10 Å`, `10/10` `AUTHOR DETERMINED BIOLOGICAL UNIT: MONOMERIC`, `0` non-water `HETATM` ligands, `0` missing heavy atoms, `0` chain breaks, `Rg / (2.2 N^0.38) ∈ [0.947, 1.089]`, `10` distinct canonical folds, symmetric `difflib` max `0.2981` intra-panel and `0.326` vs all `47` prior PDBs + Phase 5):

- `1TQG` (`0.98 Å`, `105` res / `99` non-GLY, CheA phosphotransferase 4-helix bundle) — `151d1fe06d0629f6949bf1b0fb7ad3f19c4556395ef79acda93ff5c4263dd9a4`
- `1UCS` (`0.62 Å`, `64` res / `61` non-GLY, Type III antifreeze β-clip) — `aa3d16de1949bf2f5554f3fb230348d8886368acd8454e2de6540db6f92f1790`
- `1ZLB` (`0.97 Å`, `122` res / `108` non-GLY, Phospholipase A2 α + 7 SS) — `dc464c92ed02a73b3e041d544722fb8a962aaa74b2d7685558d5419217556402`
- `2PND` (`1.00 Å`, `119` res / `110` non-GLY, Murine CRIg Ig-like β-fold) — `5c3c38f6bf566a2d91341270f222c6a0a4f9e9f746add72c7dcdc45134b10ac0`
- `2PPN` (`0.92 Å`, `107` res / `94` non-GLY, FKBP12 isomerase α+β) — `72b5032a083ace5320f673c2f78cfcc31db5675673644bcef3df55704c3ccb4e`
- `3ZSL` (`1.08 Å`, `138` res / `130` non-GLY, Human Galectin-3 CRD β-sandwich) — `45352e8dc9ca92ea722d9cc94542f5b42af4bf8d0d7e787a0c5cdf20aa494f9f`
- `5D14` (`1.00 Å`, `70` res / `68` non-GLY, Human IL-8 chemokine α+β + 2 SS) — `ea5b5c462c4d8e71ad28b77f820babc5ea26e63930a229f5423b0bcc4634703a`
- `6EXX` (`1.10 Å`, `79` res / `75` non-GLY, PES4 RRM4 α/β) — `96fc7c03f6914a5b87ea6e7986eac990e90914528007e8db25539655cb9b97f1`
- `8ERE` (`0.87 Å`, `127` res / `120` non-GLY, HTLV-1 Capsid N-terminal all-α) — `5d832b49c06d775aebd7b0fa9fd81f522956bca8427916aa84f444ebd396d080`
- `9V62` (`1.06 Å`, `106` res / `97` non-GLY, E. coli CyaY frataxin α+β) — `b43e6f58a9afc4f770a79a18c2bde52a8196759a17560cf688f5d5e68841a63a`

**Strict blind guarantee:** Zero burial, SASA, H-bond, packing, RMSD, or transfer energy calculations were run on `pdb_stageB1_blind10_xray_v1/` prior to the clean pre-run Git lock commit.

---

## 3. Exact Pre-Registered Acceptance Gates (`G1–G5`) & Causal Attribution Rule

Deterministic fresh permutation seed family: `SHUFFLE_SEEDS_B1 = 3801..4000` (`200` seeds); deterministic blind threading seed base: `THREAD_SEED_BASE_B1 = 4101` (`16` non-GLY/non-PRO composition-matched permutations per protein).

### Pre-Committed Causal Attribution Rule (Applies to `G3` and `G4d`)
Passing `G3` or `G4d` certifies overall model performance, NOT automatically that the internal `CliffordCLR` H-bond network provided incremental energetic gain over bare Gauss-flux Born screening (`born_unc`). Specifically:
- On **`G3` (Phase 5)**, `CliffordCLR` H-bond compensation is credited for energetic improvement **ONLY if** `born_occl` (or `born_cap_hb`) achieves strictly more pairwise wins (`wins_total`, with `total_below_native == 0`) than **BOTH** uncompensated Gauss-Born (`born_unc`) AND the same-polarity wrong-chemistry control (`same_pol_ctrl`).
- On **`G4d` (Blind Threading)**, `CliffordCLR` H-bond compensation is credited for energetic improvement **ONLY if** `living__born_occl` (or `living__born_cap_hb`) achieves BOTH strictly more negative `mean_z` AND strictly larger `mean_gap_kcal` than **BOTH** `living__born_unc` AND `living_same_pol_ctrl` (evaluating `pure_same` on the exact same living-packed native and threaded coordinates).
- Otherwise, energetic recovery MUST be attributed honestly to **Gauss-flux Born dielectric screening alone** (`f_Born` sufficient), while the H-bond network's empirical signal is judged strictly by its geometric/specificity/packing-RMSD gates (`G4b`, `G4c`).
- Likewise, mathematical sub-linearity (`gaussBorn_strictly_sublinear` making `born_occl` more negative than `lin_comp` on partially buried sites) and per-edge living-vs-frozen dominance (`coupledEdgeStrength_pauli_living_ge_frozen` at equal support; identical-crystal `living` vs. `frozen` `I_val` recorded as descriptive consistency telemetry rather than a coupled-network theorem) are explicitly separated from empirical discoveries.

### Gate `G1` — Isolated Physics, Gauss-Flux Born Screening, Directional Cones & Living `CliffordCLR` Valence Network
1. `gauss_born_exact`: `f_Born(0) == 0`, `f_Born(1) == 1`, `max|f_Born(b;1) - b| < 1e-14`, `f_Born(0.5; κ) < 0.03`, strict monotonicity and strict convexity on the `[0, 1]` grid.
2. `angular_qm_zero_param_mae_lt_006`: Zero-parameter cone kernel `g(μ; 1.0)` predicts the sealed Stage A Block 2 water-dimer angular energy curve `max(0, dE_CP(θ)/dE_CP(0))` across all 5 ab initio angles (`180°, 150.9°, 124.5°, 101.5°, 72.0°`) with `MAE < 0.06`.
3. `pauli_clash_209_zero_and_short_hbond_active`: At the `2.09 Å` `N–O` overlap (`1VII #38`), `s_pauli == 0.0` and `h_living == 0.0`; at tight crystal salt-bridge distance `2.68 Å`, `h_living > 0.25` (zero dead zone!); on `[d_eq, d_lo]`, `h_living == 1.0`; and beyond `d_crit`, `h_living == 0.0`.
4. `rk4_ode_living_converged_and_subcrit_collapsed`: Living `CliffordCLR` RK4 ODE (`dt = 0.5, steps = 2400`) matches analytic `K_eq` at `s = 0.90` (`err < 1e-8`, monotone Lyapunov descent `max_step_dF <= 1e-12`) and collapses cleanly at `s = 0.75` (`k_end < 1e-6`, `h == 0`).
5. `valence_cluster_stoich_and_living_gt_frozen`: On a synthetic overcrowded `1-donor (v_D=1) / 4-acceptor` cluster at stretched H-bond distance (`s_stretch = 0.90`), coupled relaxation converges (`residual < 1e-9`), strictly satisfies exact stoichiometric conservation (`sum_out <= v_D + 1e-12`, `sum_in <= v_A + 1e-12`), and yields strict living `> ` frozen total bond order (`sum_h_living > sum_h_frozen`).

### Gate `G2` — Locked 24-Species `MaxStress_tess` Nonpolar / Electrostatic Decomposition
1. `stageA8_maxstress_tess_anchor_exact`: Additive reconstruction `np_g + el_g` matches sealed Stage A.8 `MaxStress_tess` `grp_dG_o2w_kcal` across all `24/24` species (`living` & `frozen`) to `< 1e-11 kcal/mol`.
2. `strict_sign_separation_all_atoms`: Every heavy atom across all `20` amino acids + `CSS` has strictly positive nonpolar transfer density (`min_sigma_np > 0`) and non-positive electrostatic transfer density (`max_sigma_el <= 1e-15`).
3. `orbit_conservation_exact`: Both intensive `σ` and extensive `dG` symmetry-orbit reconstructions conserve molecular `ΔG_o2w` to `< 1e-11 kcal/mol`.
4. `e3_refl_invariant_sigma_and_dG`: Full end-to-end `E(3) + reflection` invariance `< 1e-9` across all `6` `E3_SPECIES` (using sealed Stage A.6 `e3_rot` and `e3_refl` QM-SCRF potentials) on BOTH intensive `σ` AND extensive `dG`.

### Gate `G3` — Reused Phase 5 (`1VII, 1CRN, 1PGB`) Dev/Regression Benchmark *(Explicitly Non-Blind)*
*Scope disclosure:* Phase 5 (`1VII, 1CRN, 1PGB`) is a reused 3-target development/regression benchmark (`score_common` retains legacy backbone/clash terms). `G3` verifies causal rescue from Stage A.8's `39/72 (7 < nat)` failure and does NOT constitute a blind confirmatory test (which is provided strictly by `G4` below). Both clash-only packing (apples-to-apples vs. Stage A.8) and polar-coupled living packing are reported, together with `born_unc`, `same_pol_ctrl`, `apolar_c_ctrl`, and the diagnostic `unified_pauli_clash` stiffness check.
1. `h2_born_occl_wins_ge_56_and_zero_below_nat`: Apples-to-apples H2 (`burial + polar_fwd_sc` replacement, clash-only packing) under Primary `GaussBorn_Occl` living achieves `≥ 56/72` wins and `0/144` decoys below native, beating linear-SASA `MaxStress_tess` (`lin_comp`) by `≥ +8` pairs.
2. `h2_born_cap_hb_wins_ge_56_and_zero_below_nat`: Secondary `GaussBorn_CappedExch` living achieves `≥ 56/72` wins and `0/144` decoys below native.
3. `h2_living_beats_shuffle_and_ge_frozen`: Both `GaussBorn_Occl` and `GaussBorn_CappedExch` living strictly beat the 200-seed atom-type shuffle null (`empirical_p <= 0.05`) AND achieve `wins_living >= wins_frozen`.
4. `h2_polar_coupled_pack_ge_54_and_zero_below_nat`: Polar-coupled living packing on Phase 5 maintains `≥ 54/72` wins and `0/144` decoys below native under `GaussBorn_Occl` living.

### Gate `G4` — Strictly Blind Confirmatory 10-PDB Atomic-Resolution X-Ray Panel (`pdb_stageB1_blind10_xray_v1`)
All protein-level inferential tests use exact two-level protein-blocked sign-flip tests across the `10` independent X-ray folds (`2^10 = 1,024` sign flips, minimum one-sided `p = 1/1024 = 0.000977`). Pre-committed reporting rule: the exact sign and magnitude of Living (`dK/dt ≠ 0`) vs. Frozen (`dK/dt = 0`) is reported transparently on EVERY protein metric regardless of direction.

- **`G4a` (Blind `MaxStress_tess` Per-Atom Burial Confirmation — Crystal & Polar-Coupled Rebuilt):**
  1. `crystal_dG_rho_ge_042_and_beats_a7`: Crystal per-atom `MaxStress_tess` `dG` Spearman `ρ ≥ 0.42`, strictly beats `A7_tess`, depth-adjusted partial `ρ ≥ 0.35`, and 200-seed depth-stratified permutation `p <= 0.005`.
  2. `rebuilt_dG_rho_ge_040_and_beats_a7`: Polar-coupled living rebuilt per-atom `MaxStress_tess` `dG` Spearman `ρ ≥ 0.40`, strictly beats `A7_tess`, depth-adjusted partial `ρ ≥ 0.33`, and 200-seed depth-stratified permutation `p <= 0.005`.
  3. `within_res_amphipathic_5of5`: All 5 within-residue amphipathic contrasts (`LYS, ARG, TYR, TRP, THR`) on crystal structures are strictly positive and strictly beat the `LEU/ILE/MET` apolar depth control.

- **`G4b` (Blind Directional + Valence-Capped Living `CliffordCLR` Specificity on Crystal Structures):**
  *(Note: identical-crystal living vs. frozen `I_val` is recorded as descriptive consistency telemetry, NOT a pass/fail gate; carbon-crowding `apolar_c` is also reported transparently.)*
  1. `buried_gt_exposed_9of10_and_p_le_001`: Buried (`b >= 0.5`) polar `I_val` strictly exceeds exposed (`b < 0.5`) polar `I_val` on `≥ 9/10` PDBs (`sign-flip p <= 0.01`).
  2. `pure_donors_gt_same_pol_9of10_and_p_le_001`: Buried pure donors strictly beat directional same-polarity controls on `≥ 9/10` PDBs (`sign-flip p <= 0.01`).
  3. `pure_acceptors_gt_same_pol_9of10_and_p_le_001`: Buried pure acceptors strictly beat directional same-polarity controls on `≥ 9/10` PDBs (`sign-flip p <= 0.01`).

- **`G4c` (Blind Polar-Coupled Living Side-Chain Packing Rescue on Stripped X-Ray Backbones):**
  *(Note: full `2×2` packing × scoring table `[L-pack, F-pack] × [L-score, F-score]`, crystal RMSD of both packers, and common-buried-site cohort sensitivity are all reported transparently!)*
  1. `buried_polar_and_ionic_rescued_10of10`: Polar-coupled living packing strictly beats clash-only packing on buried polar `I_val` (`10/10` PDBs, `p < 0.001`) AND lifts pooled buried ionic mean `I_val` by `>= +50%` over clash-only packing *(sanity/rescue check; independent geometric validation is `G4c.2`)*.
  2. `crystal_rmsd_improved_8of10_and_sasa_ge_090`: Polar-coupled living packing improves (reduces) all-side-chain crystal heavy-atom RMSD vs. clash-only packing on `≥ 8/10` PDBs (`sign-flip p <= 0.05`) while maintaining pooled SASA burial fidelity vs. crystal `r >= 0.90`.
  3. `polar_pack_living_gt_frozen_common_ruler_8of10`: Evaluated under the **exact same common living `CliffordCLR` evaluator** (unconfounded by scoring law!), living-packed coordinates achieve strictly higher total H-bond network coherence (`sum_h`) than frozen-packed coordinates on `≥ 8/10` PDBs (`sign-flip p <= 0.05`).

- **`G4d` (Blind Zero-Legacy Composition-Matched Sequence-Threading Energy Discrimination — ZERO `score_common`):**
  On all `10` blind X-ray crystal backbones (`16` composition-matched non-GLY/non-PRO sequence permutations per protein, packed identically by our zero-parameter polar-coupled living [and frozen] packer, evaluated purely by all-atom Stage B.1 transfer free energy with ZERO legacy terms; `e_np` nonpolar-only, `living_same_pol_ctrl` wrong-chemistry control on identical living-packed coordinates, and fixed-free-CYS `living_no_css` sensitivity rows are all reported transparently):
  1. `native_stabilizing_sign_9of10`: Primary `GaussBorn_Occl` living assigns strictly negative (thermodynamically stabilizing) folding free energy to `≥ 9/10` native proteins *(with `born_occl < lin_comp` recorded separately as a mathematical sub-linearity sanity check)*.
  2. `native_beats_threads_10of10_and_mean_z_le_m15`: Primary `GaussBorn_Occl` living achieves `Z < 0` on `10/10` PDBs (`sign-flip p = 1/1024 < 0.001`) with mean `Z <= -1.50`.
  3. `capped_exch_reported_and_beats_threads_9of10`: Secondary mechanistic contrast `GaussBorn_CappedExch` living achieves `Z < 0` on `≥ 9/10` PDBs (`sign-flip p <= 0.01`), with full `e_np` / `lin_comp` / `born_unc` / `born_occl` / `born_cap_hb` and Living vs. Frozen comparison tables emitted cleanly under the Pre-Committed Causal Attribution Rule above.

### Gate `G5` — Lean 4 Formal Proof, Clean-Tree Provenance & Standalone Replay Integrity
- `Tools/CoupledLivingGaussBornPolarLattice.lean` builds cleanly with `-DwarningAsError=true`, `51` theorems verified, `0 sorryAx`, strictly `[propext, Classical.choice, Quot.sound]`, importing locked Foundation `LP095` (`stageB1_foundation_conjunction` is a logical conjunction alongside `LP095`).
- Driver emits provisional `G5_driver_provisional` (`lean_axioms_51_zero_sorry` and `git_tree_clean`); final `G5 = PASS` requires clean Git lock commit, bit-exact sequential dual replay (`diff -qr` exit `0`), and standalone zero-repo-import checker (`Tools/check_coupled_living_gauss_born_polar_lattice.py`) `CHECK PASS` (`max_err < 1e-11`).

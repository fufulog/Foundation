---
doc_id: foundation-full-energy-continuous-packing-backrub-protocol-001
version: 1.1.0
last_updated: 2026-12-28
status: preregistered
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-coupled-living-gauss-born-polar-lattice-results-001
    relationship: extends
  - doc_id: foundation-maxwell-source-polar-compensated-transfer-results-001
    relationship: follows
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [CliffordCLR, Gauss-Born, full-energy-packing, continuous-chi, backrub, living-lattice, stageB2]
last_sync: 2026-12-28
sync_notes: Pre-run preregistered protocol v1.1.0 (R1 audit repairs applied before pre-run lock: strictly monotone incumbent preservation, single-direction amphiprotic edges matching sealed Stage B.1, fixed-cohort Backrub transfer neighborhood, topology-aware adjacent sc-bb Backrub clashes, near-critical FastExactCLR exact fallback, matched analytical folded+self SASA fallback, single-factor softened-clash & frozen-CLR/living-table controls, and living <1e-11 vs frozen report-only residual rules).
---

# Rung 31 Stage B.2 — Pre-Registered Protocol: Full-Energy Continuous-Torsion Living Side-Chain Packing & Gentle Local `SO(3)` Backrub Backbone Adjustment

## 1. Scientific Hypotheses & Zero-Parameter Physics (Always Living `dK/dt ≠ 0` vs. Single-Factor & Full Frozen `dK/dt = 0`)

Stage B.1 ([README.md](../coupled-living-gauss-born-polar-lattice/README.md)) passed blind directional crystal H-bond specificity (`G4b`) and blind zero-legacy sequence threading (`G4d`), but missed crystal side-chain RMSD (`G4c.2`: `6/10`, `p = 0.392`) and common-living-ruler living-vs-frozen packing (`G4c.3`: `7/10`, `p = 0.127`). Stage B.1's post-run analysis and non-blind Dev-5 diagnostics exposed three concrete physical defects in Stage B.1's side-chain builder:
1. **Surface over-forgiveness & missing water-transfer energy during packing:** Stage B.1's packer minimized `E_Pauli_clash - e_hb0 * sum(uncapped_h)` with ZERO water-transfer energy (`-sigma_np * A_bur + E_el_Born`) and ZERO finite valence-budget capping (`v_D, v_A`), pulling surface polar/ionic atoms inward into spurious contacts (`+101` polar, `+67` ionic buried atoms) and degrading actual transfer free energy.
2. **Rigid $3^k$ staggered rotamer clash wall:** Even an oracle selecting the closest discrete canonical staggered rotamer (`±60°, 180°`) to the X-ray crystal incurs `1,265–6,152 kcal/mol` of Pauli steric clash (`20–150×` crystal clash) on Dev-5 because real covalent side-chain $\chi$ angles sit `5°–25°` off ideal staggered wells, physically locking rigid-grid packers out of native crystal basins.
3. **Rigid backbone constraint:** Real proteins exhibit local sub-ångström backbone adaptability around packed cores.

Stage B.2 tests BOTH post-run hypotheses with **strictly zero continuous fitted parameters, zero neural networks / ML, zero empirical rotamer/Ramachandran/max-ASA tables, and zero `SSBOND` header peeking**:

### 1.1 Exact Full-Energy Continuous-Torsion Living Side-Chain Builder (`12` Arms)
Every side chain is built from the exact same sealed `SE(3)`-equivariant covalent bond lengths/angles (`sda.build_sidechain_heavy_atoms`), symmetric staggered $sp^3$/planar basins (`sda.CANONICAL_ROTAMERS`), sealed Stage B.1 `MaxStress_tess` `sigma_np`/`sigma_el` tables, neutral `HIS` $\varepsilon$-tautomer (`ND1=(0,1), NE2=(1,0)`), backbone-inferred disulfide `CSS` suppression, dead-zone-free Pauli-safe radial onset, $C^1$ orbital cones, and coupled finite-valence `CliffordCLR` network (`dK/dt ≠ 0`, exact single-direction amphiprotic edge selection matching `sb1.solve_directed_clr_network`, `max_iter = 400`, exact near-critical bisection fallback in `FastExactCLR`, exact BFS connected-component restriction within the spatial neighborhood):
- **Full-energy objective during packing (side-chain atoms summed; backbone atoms enter via steric clash, SASA occlusion, and coupled `CliffordCLR` H-bond network; zero surface over-forgiveness proved in Lean 4):**
  $$E_{\text{pack}} = k_{\text{Pauli}} E_{\text{clash}}^{\text{H-bond-soft}} + \sum_{a \in \text{SC}(\{i\} \cup \mathcal{N}(i))} \Big[ -\sigma_{\text{np}}(a)\, A_{\text{bur}}(a) + E_{\text{el}}(a) \Big]$$
  where $E_{\text{el}}(a)$ is:
  - **Primary (`born_occl`):** $\Delta G_{\text{el}}^{\text{full}}(a)\, f_{\text{Born}}\!\big(b_a (1 - I_{\text{val}, a}); \kappa\big)$ (strictly $\ge 0$ and identically $0$ at exposed surface $b_a = 0$!).
  - **Secondary (`born_cap_hb`):** $\max\!\big(0,\; \Delta G_{\text{el}}^{\text{full}}(a)\, f_{\text{Born}}(b_a; \kappa) - E_{\text{HB}, a}\big)$.
- **Complete single-factor continuous-$\chi$ control ladder (`12` total arms):**
  1. `clash_3k` (rigid $3^k$, unsoftened Pauli clash),
  2. `b1_uncapped_3k` (Stage B.1 rigid $3^k$ uncapped H-bond packer),
  3. `clash_cont` (continuous $\chi$, unsoftened Pauli clash),
  4. `clash_soft_cont` (continuous $\chi$, directional H-bond cutoff softening ONLY, ZERO water-transfer energy — isolates softening vs. transfer energy),
  5. `np_only_cont_liv` (continuous $\chi$, softened Pauli + nonpolar burial tension $-\sigma_{\text{np}} A_{\text{bur}}$ ONLY),
  6. `born_unc_cont_liv` (continuous $\chi$, softened Pauli + nonpolar + bare Gauss-Born desolvation, $I_{\text{val}} \equiv 0$),
  7. `born_occl_cont_liv` (**primary full living model**: living `CliffordCLR` + living `MaxStress_tess` tables),
  8. `born_occl_cont_same_pol_ctrl` (same-polarity `pure_same` wrong-chemistry network inside packing, identical `clash_soft` + living tables),
  9. `born_cap_cont_liv` (secondary capped-H-bond mechanism, living `CliffordCLR` + living tables),
  10. `lin_comp_cont_liv` (linear SASA desolvation $b_a (1 - I_{\text{val}})$, living `CliffordCLR` + living tables),
  11. `born_occl_cont_frz_clr_liv_tab` (**single-factor frozen dynamics control**: frozen static `dK/dt = 0` `CliffordCLR` paired with **identical living** `sigma_np`/`sigma_el` tables — isolates `dK/dt ≠ 0` vs `dK/dt = 0` with ZERO table confound!),
  12. `born_occl_cont_frz` (**full self-consistent frozen model**: frozen `dK/dt = 0` `CliffordCLR` + frozen `sigma_np`/`sigma_el` tables, where frozen `sigma_np` is ~2.7× living).
- **Matched analytical SASA fallback during packing:** Each atom uses a reflection-symmetric 162-vertex geodesic icosahedron oriented in residue $i$'s intrinsic orthonormal frame `(CA→C, perp(CA→N), cross)` (exact $SE(3)+$reflection invariant). For polar heteroatom sites (`SC_POLAR_META`, identically across `np_only` and all electrostatic transfer arms so nonpolar exposure is strictly matched) where the steep nonlinear Gauss-Born slope ($\kappa = 36.8$) and `I_val` live, whenever folded geodesic exposure falls below $15\%$ of isolated-residue self-exposure ($b_a > 0.85$), **BOTH folded exposure $A_{\text{exp}}$ AND isolated-residue self-exposure $A_{\text{self}}$** switch to **100% exact analytical Gauss-Bonnet** (`ac.exact_exposed_solid_angle_nbrs`, accelerated with zero error by an exact triangle-inequality zero-exposure covering-ball certificate $\|p_m - c_k\| \le R_k - 0.22 R_i$). **All final reported SASA, burial, `I_val`, and transfer energies across all atom types are computed with 100% exact analytical Gauss-Bonnet SASA and exact `sb1.solve_directed_clr_network(..., max_iter=400)`.**
- **Strictly monotone continuous-$\chi$ basin relaxation (zero empirical libraries):** Starting from the canonical staggered $sp^3$/planar basins (`±60°, 180°`), the unmodified incumbent is ALWAYS preserved through pruning and initializes the best full-energy score (guaranteeing zero uphill moves). Surviving staggered basins (and a separate relaxed copy of the incumbent if clashing) undergo local clash relief within `±30°` (`±18°, ±9°`) before full-energy ranking, followed by matched deterministic coordinate polish (`±12°, ±6°`) on the winning basin under the exact arm objective.

### 1.2 Exact Local `SO(3)` Backrub Backbone Adjustment (`6` Arms)
For each internal residue $i \in \{1, \dots, n-2\}$, a local Backrub rotation (`rodrigues` around origin $C_\alpha(i-1)$ and unit axis $\hat{u} = \text{unit}(C_\alpha(i+1) - C_\alpha(i-1))$ by angle $\theta \in \{\pm 4^\circ, \pm 2^\circ\}$) rigidly rotates the local peptide segment $\{C_{i-1}, O_{i-1}, N_i, C_{\alpha,i}, C_i, O_i, N_{i+1}\}$ and rebuilds affected side chains at fixed $(\chi_1, \dots)$:
- **Proved in Lean 4:** Exact preservation of all covalent backbone bond lengths within the rotated Backrub segment (including both hinge bonds $C_{\alpha,i-1}\text{–}C_{i-1}$ and $N_{i+1}\text{–}C_{\alpha,i+1}$, hence every backbone covalent bond length in the chain) and all internal bond angles within the 9-atom rotated segment $\{C_{\alpha,i-1}, C_{i-1}, O_{i-1}, N_i, C_{\alpha,i}, C_i, O_i, N_{i+1}, C_{\alpha,i+1}\}$ (`backrub_preserves_bond_distSq`, `backrub_preserves_bond_angle_dot`), plus exact invariance of both hinge atoms $C_\alpha(i-1), C_\alpha(i+1)$ (`backrub_hinge_origin_fixed`, `backrub_hinge_end_fixed` — zero downstream lever-arm drift!).
- **Hinge-angle strain disclosure:** As in standard Davis et al. (2006) Backrub geometry, the two hinge tetrahedral angles $N_{i-1}\text{–}C_{\alpha,i-1}\text{–}C_{i-1}$ and $N_{i+1}\text{–}C_{\alpha,i+1}\text{–}C_{i+1}$ flex slightly without a separate bond-angle spring; mean and max `N–CA–C` angle deviation relative to the crystal backbone are reported transparently for every Backrub arm on both native and perturbed backbones.
- **Fixed-cohort topology-consistent local Backrub objective (`6` single-factor arms on BOTH native & perturbed backbones):** At every move centered at residue $i$, ONE shared outer environment (`d_ca <= 16.0 Å` from current incumbent `bb`) AND ONE shared transfer-energy residue cohort (`core_set | {r : d_ca <= 10.0 Å}` from current incumbent `bb`) are held fixed across the incumbent and both `±step_deg` proposals (zero boundary-entry jumps). Steric Pauli clash uses exact packer-consistent topology exclusions (`|r_a - r_b| >= 2`, `|r_a - r_b| == 1` for all `sc-sc` and `sc-bb` pairs except covalent `PRO CD–C_{r-1}`, and `r_a == r_b` via `sda.INTRA_CLASH_MASKS`). On perturbed backbones, ALL six arms start from the exact same deterministically Backrub-perturbed backbone and identical initial continuous-$\chi$ side-chain torsions (with `css_pert` detected strictly from `bb_pert`, zero crystal peeking):
  1. `clash_only`: unsoftened steric Pauli clash ONLY,
  2. `clash_soft`: directional H-bond-softened steric Pauli clash ONLY (isolates cutoff softening from H-bond cohesion!),
  3. `bb_hb_only`: exact same `clash_soft` + living `CliffordCLR` network with backbone–backbone H-bond cohesion ONLY (`e_tr = 0`, single-term ablation isolating backbone H-bonds vs. side-chain transfer),
  4. `living_born_occl`: full living (`clash_soft` + living BB H-bonds + living side-chain `born_occl` transfer),
  5. `frozen_clr_liv_tab`: **single-factor frozen dynamics control** (frozen `dK/dt = 0` `CliffordCLR` + identical living `sigma_np`/`sigma_el` tables),
  6. `frozen_born_occl`: full self-consistent frozen model (frozen `dK/dt = 0` `CliffordCLR` + frozen tables).

---

## 2. Brand-New Strictly Blind High-Resolution Monomeric Zero-Ligand X-Ray Panel (`pdb_stageB2_blind10_xray_v1`)

Selected deterministically in ascending RCSB resolution order (`<= 1.40 Å`, actual range `0.98–1.20 Å`) using hygiene-only criteria: author-declared monomeric X-ray single chain, `0` non-water ligands, `0` missing heavy atoms, `0` chain breaks, exact `100% SEQRES` match, `< 0.35` `difflib` sequence identity vs. ALL `57` prior PDBs (Stages A.5–A.8, Stage B.1, Phase 5; max `0.3231` / `0.3238` symmetric) and intra-panel (max `0.2642`). Total: `935` residues (`840` non-GLY):
- `1LWB` (`1.05 Å`, `122` res / `116` non-GLY, Prokaryotic PLA2) — `235d4aaf2fe11e2f2dd090b5920fcc825f4ab98ef5d21ec845a565d0f1452e97`
- `1Y0M` (`1.20 Å`, `61` res / `56` non-GLY, PLCγ1 SH3 domain) — `357fe9293d33e4222a93a7f00e7e9da36388b85aecebe7b0d8090e6cd7cbdca2`
- `1ZVG` (`1.20 Å`, `66` res / `60` non-GLY, Scorpion neurotoxin BmK M1) — `7c805cec407906ee67f36138616068b0a1a529c73a6cea65e6dd5bd71d2a3c96`
- `2CG7` (`1.20 Å`, `90` res / `77` non-GLY, Fibronectin Type I module pair) — `cefa8b28b061138931859f0085ac6ca2849d828a282a13d68c9d03106b140a85`
- `2FRG` (`1.19 Å`, `106` res / `95` non-GLY, Human TLT-1 Ig-like domain) — `9cde921593555d8f56248f982d110ba59cb54cdff309bc4e854e092cbb3b81e3`
- `2PNE` (`0.98 Å`, `81` res / `44` non-GLY, Snow flea antifreeze protein) — `6699d6c4cd2d85fd8c97eca9a3638332bc3cd92ab5c57140573ade3dbfa95947`
- `3S0A` (`1.15 Å`, `119` res / `116` non-GLY, Honeybee OBP14 apo-protein) — `b17adffefd9c7640c8b40e5c4fd4f11eb7d181b430ca17863278a54deb7b6cf8`
- `5ILU` (`1.10 Å`, `97` res / `92` non-GLY, Autoinhibited ETV4 ETS domain) — `e6a1038ca9c4a17738b84a65465d141fd311fd8d75a1812bd8c5af01c1c43ffc`
- `6DGA` (`1.19 Å`, `95` res / `91` non-GLY, RpfR quorum-sensing FI domain) — `1e4713d7af5b2dbd5b0679842925a1e89beb60cc4626fbe099212a85b66ec5ad`
- `6ELM` (`1.14 Å`, `98` res / `93` non-GLY, Human WNK2 CCT1 domain) — `53c3a2259760e41cca098a71739a0677573e1d73aa5e7ceabe209c441586ad77`

**Strict blind guarantee:** Zero burial, SASA, H-bond, packing, Backrub, RMSD, or energy calculations were run on `pdb_stageB2_blind10_xray_v1/` prior to the clean pre-run Git lock commit.

---

## 3. Exact Pre-Registered Acceptance Gates (`G1–G5`), Fixed-Point Residual Policy & Causal Attribution Rules

All protein-level inferential tests use exact two-level protein-blocked sign-flip tests across `10` independent X-ray folds (`2^10 = 1,024` sign flips, minimum one-sided `p = 1/1024 = 0.000977`). Perturbed-backbone deterministic seed family: `BACKRUB_PERTURB_SEED_BASE = 5101` (`sigma_deg = 12.0`, clipped to `[-20°, +20°]`).

### Fixed-Point Residual Policy (Living Hard-Gated vs. Frozen Report-Only)
Both search-time residuals (`search_max_fp_residual_*`, `backrub_max_fp_residual_*`) and final analytical evaluation residuals (`eval_max_fp_residual_*`) are recorded separately for living and frozen modes on every block (`max_iter = 400`, damping `0.85/0.15`, matching `sb1.solve_directed_clr_network`):
- **Living (`dK/dt ≠ 0`):** Smooth pitchfork onset MUST converge strictly below `< 1e-11` everywhere (hard-checked by the standalone checker on every block).
- **Frozen (`dK/dt = 0`):** Because static-threshold frozen water can exhibit non-convergent 2-cycle oscillations on overcrowded valence sites (documented in Stage B.1), frozen residuals are reported transparently and verified for exact recomputation in the checker without hard-failing the audit.

### Pre-Committed Single-Factor Causal Attribution Rules
1. **Side-Chain RMSD Attribution (`G3a`, `G3b`):**
   - Reducing crystal side-chain RMSD relative to `clash_3k` is credited to **water-transfer energy beyond continuous-$\chi$ steric + H-bond-softening geometry** ONLY if `born_occl_cont_liv` beats **BOTH `clash_cont` AND `clash_soft_cont`** on all-atom RMSD (`>= 8/10` PDBs, `sign-flip p <= 0.05` vs. each).
   - Polar/electrostatic transfer beyond nonpolar burial tension alone is credited ONLY if `born_occl_cont_liv` ALSO beats `np_only_cont_liv` (`>= 8/10` PDBs, `p <= 0.05`).
   - Incremental RMSD improvement from **living `CliffordCLR` H-bond relief** inside Gauss-Born packing is credited ONLY if `born_occl_cont_liv` beats **BOTH `born_unc_cont_liv` AND `born_occl_cont_same_pol_ctrl`** (`>= 8/10` PDBs, `p <= 0.05` vs. each).
   - Credit specifically to **living (`dK/dt ≠ 0`) vs. frozen (`dK/dt = 0`) CLR dynamics** is assigned ONLY via the single-factor comparison `born_occl_cont_liv` vs. `born_occl_cont_frz_clr_liv_tab` (`>= 8/10` PDBs, `p <= 0.05`, identical tables); `born_occl_cont_frz` is reported separately as the two-factor whole-frozen-model comparison.
2. **Backbone Recovery Attribution (`G4`):**
   - Beating `backrub_clash_only` alone credits the **combined** softening + H-bond + transfer intervention.
   - Crediting **coherence H-bonds + transfer beyond steric H-bond softening** requires `backrub_living_born_occl` to ALSO beat `backrub_clash_soft` (`>= 8/10` PDBs, `p <= 0.05`).
   - Crediting **side-chain transfer energy beyond backbone H-bonds alone** requires `backrub_living_born_occl` to ALSO beat `backrub_bb_hb_only` (`>= 8/10` PDBs, `p <= 0.05`).
   - Crediting **living (`dK/dt ≠ 0`) vs. frozen (`dK/dt = 0`) dynamics** in Backrub requires `backrub_living_born_occl` to beat `backrub_frozen_clr_liv_tab` (`>= 8/10` PDBs, `p <= 0.05`, identical tables).

### Gate `G1` — Isolated Physics, Exact `SO(3)` Backrub Geometry, `FastExactCLR` & Invariance
1. `fast_clr_exact_lt_1e13`: `FastExactCLR` matches exact bisection `sa8.clr_hbond_satisfaction` across `200` points spanning `[s_crit + 1e-6, 1.0]` (including the near-critical first grid cell `s = 0.80003`) for both `living` and `frozen` to `< 1e-13`.
2. `backrub_rigid_invariants_exact`: Synthetic peptide Backrub rotation (`±10°`) preserves hinge `CA_{i-1}` & `CA_{i+1}` (`< 1e-14`), rotated-segment covalent bond lengths including hinge bonds (`< 1e-14`), rotated-segment internal bond angles (`< 1e-14`), and exact round-trip inverse `(+θ, -θ)` (`< 1e-14`).
3. `packer_se3_and_geodesic_refl_exact`: Full-energy continuous-$\chi$ living packer is strictly $SE(3)$-invariant on a synthetic peptide (`max_coord_err < 1e-10`), and the 162-pt geodesic sphere is strictly $z$-reflection symmetric (`< 1e-14`).
4. `zero_surface_overforgiveness_verified`: At exposed surface (`b = 0`), both `born_occl` and `born_cap_hb` give exact `0.0` electrostatic reward even at `I_val = 1.0`, whereas Stage B.1 uncapped reward gives `-e_hb0 < -4.0 kcal/mol`.

### Gate `G2` — Non-Blind Stage B.1 10-PDB Regression Panel (`pdb_stageB1_blind10_xray_v1`) *(Explicitly Non-Blind)*
*Scope disclosure:* `pdb_stageB1_blind10_xray_v1` was unblinded in Stage B.1. `G2` tests whether Stage B.2 fixes Stage B.1's exact failure modes and does NOT constitute blind confirmation (which is strictly `G3–G4` below).
1. `oracle_3k_clash_wall_gt_5x_crystal`: Median `ORACLE_3k / CRYSTAL` Pauli clash ratio `>= 5.0` across the 10 Stage B.1 PDBs.
2. `stageB1_rmsd_rescued_vs_clash3k_and_b1`: `born_occl_cont_liv` improves all-atom crystal RMSD vs. `clash_3k` on `>= 9/10` (`p <= 0.01`) AND vs. `b1_uncapped_3k` on `>= 8/10` (`p <= 0.05`) while lowering exact `E_born_occl` on `10/10` PDBs (`p <= 0.001`).
3. `stageB1_born_occl_beats_lin_comp_9of10`: `born_occl_cont_liv` beats `lin_comp_cont_liv` on crystal RMSD on `>= 9/10` (`p <= 0.01`).

### Gate `G3` — Strictly Blind Confirmatory Side-Chain Packing & Replication on `pdb_stageB2_blind10_xray_v1`
- **`G3a` (Full-Energy Continuous-$\chi$ Living Packing vs. Rigid Baselines & Linear SASA):**
  1. `born_occl_cont_beats_clash_3k_9of10`: `born_occl_cont_liv` beats `clash_3k` on all-atom crystal RMSD on `>= 9/10` blind PDBs (`sign-flip p <= 0.01`) with SASA burial fidelity `r >= 0.90`.
  2. `born_occl_cont_beats_b1_uncapped_8of10`: `born_occl_cont_liv` beats `b1_uncapped_3k` on all-atom crystal RMSD on `>= 8/10` blind PDBs (`p <= 0.05`) AND achieves strictly lower exact analytical `E_born_occl` on `10/10` PDBs (`p <= 0.001`).
  3. `born_occl_cont_beats_lin_comp_cont_9of10`: `born_occl_cont_liv` beats `lin_comp_cont_liv` on all-atom crystal RMSD on `>= 9/10` blind PDBs (`p <= 0.01`).
- **`G3b` (Matched Continuous-$\chi$ Causal Ablations & Single-Factor Living vs. Frozen):**
  1. `born_occl_cont_beats_born_unc_cont_8of10`: `born_occl_cont_liv` beats bare Gauss-Born `born_unc_cont_liv` on all-atom crystal RMSD on `>= 8/10` blind PDBs (`p <= 0.05`) AND beats `born_unc_cont_liv` on buried polar `I_val` on `10/10` PDBs (`p <= 0.001`).
  2. `buried_polar_and_ionic_rescued_vs_clash_cont_9of10`: `born_occl_cont_liv` beats `clash_cont` on buried polar `I_val` on `>= 9/10` blind PDBs (`p <= 0.01`) AND lifts pooled buried ionic `I_val` by `>= +50%` over `clash_cont` (with `clash_soft_cont` and common-buried-site cohorts reported transparently).
  3. `living_gt_frozen_common_ruler_8of10`: Evaluated under the **exact same common living `CliffordCLR` ruler**, `born_occl_cont_liv` achieves strictly higher `sum_h` than the **single-factor frozen dynamics control** `born_occl_cont_frz_clr_liv_tab` (identical living tables, `dK/dt = 0` CLR) on `>= 8/10` blind PDBs (`p <= 0.05`) *(full two-factor `born_occl_cont_frz`, living-vs-frozen RMSD, `clash_soft_cont`, `np_only_cont_liv`, and `born_occl_cont_same_pol_ctrl` all reported transparently)*.
- **`G3c` (Blind Crystal Directional Chemistry Replication on New Panel):**
  1. `crystal_buried_gt_exposed_9of10`: Buried (`b >= 0.5`) polar `I_val` exceeds exposed (`b < 0.5`) on `>= 9/10` blind crystals (`p <= 0.01`).
  2. `crystal_pure_donors_gt_same_pol_9of10`: Buried pure donors beat `pure_same` on `>= 9/10` blind crystals (`p <= 0.01`).
  3. `crystal_pure_acceptors_gt_same_pol_9of10`: Buried pure acceptors beat `pure_same` on `>= 9/10` blind crystals (`p <= 0.01`).

### Gate `G4` — Strictly Blind Gentle Local `SO(3)` Backrub Backbone Adjustment on `pdb_stageB2_blind10_xray_v1`
1. `native_bb_stable_drift_lt_020A`: Starting from exact stripped blind crystal backbones, `backrub_living_born_occl` keeps mean `CA` drift `< 0.20 Å` (`10/10` PDBs `< 0.25 Å`) *(with native-backbone before/after side-chain RMSD and hinge `N–CA–C` strain reported transparently for all 6 Backrub arms)*.
2. `perturbed_bb_ca_recovered_9of10`: Starting from deterministically Backrub-perturbed blind backbones (`seed = 5101 + p_idx, sigma = 12°`), `backrub_living_born_occl` strictly reduces `CA` RMSD toward the true unseen crystal on `>= 9/10` PDBs (`p <= 0.01`) with mean relative `CA` RMSD reduction `>= 10%`.
3. `living_backrub_beats_clash_only_8of10`: `backrub_living_born_occl` achieves strictly lower final `CA` RMSD than `backrub_clash_only` on `>= 8/10` blind PDBs (`p <= 0.05`) *(with `backrub_clash_soft`, `backrub_bb_hb_only`, `backrub_frozen_clr_liv_tab`, and `backrub_frozen_born_occl` all reported side-by-side under the Single-Factor Causal Attribution Rules above)*.

### Gate `G5` — Lean 4 Formal Proof, Clean-Tree Provenance & Standalone Replay Integrity
- `Tools/FullEnergyContinuousPackingBackrub.lean` builds cleanly with `-DwarningAsError=true`, `36` theorems verified, `0 sorryAx`, strictly `[propext, Classical.choice, Quot.sound]`, conjoined alongside locked Foundation `LP095`.
- Driver emits `G5_driver_provisional` (`lean_axioms_36_zero_sorry`, `git_tree_clean`, and `living_fp_residuals_lt_1e11`); final `G5 = PASS` requires clean pre-run Git lock commit, bit-exact sequential dual replay (`diff -qr` exit `0`), and standalone zero-repo-import checker (`Tools/check_full_energy_continuous_packing_backrub.py`) `CHECK PASS` (`max_err < 1e-11`, all living fixed-point residuals `< 1e-11`).

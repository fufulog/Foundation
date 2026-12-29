---
doc_id: foundation-covalent-force-balanced-living-packing-protocol-001
version: 1.1.0
last_updated: 2026-12-29
status: preregistered
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-full-energy-continuous-packing-backrub-results-001
    relationship: extends
  - doc_id: foundation-coupled-living-gauss-born-polar-lattice-results-001
    relationship: extends
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [CliffordCLR, Gauss-Born, convex-dual, disulfide, sp3-torsion, local-patch, interface-coulomb, two-water-release, living-lattice, stageB3]
last_sync: 2026-12-29
sync_notes: Pre-run preregistered protocol v1.1.0 (R1 audit repairs from Astra & Fable applied prior to pre-run lock: clash_3k named-atom adapter, untruncated full-protein polar component & exact local-vs-global energy consistency, 30 A CA Coulomb neighborhood, identical named/sym RMSD atom populations, 100% leak-free backbone-repacked G3c.3 sequence threading with raw shuffle energies, non-vacuous G1 disulfide & monotonic Psi(u) dual checks, pure single-factor b3_no_ss channel switch, and exact scope boundaries for Theorems 6A/6C/6E and Lean Sections 4-5).
---

# Rung 31 Stage B.3 — Pre-Registered Protocol: Covalent, Reciprocal, Water-Release & Maxwell-Screened Living Side-Chain Packing

## 1. Scientific Motivation & Lean-First Zero-Parameter Architecture

Stage B.2 ([README.md](../full-energy-continuous-packing-backrub/README.md)) proved continuous-torsion clash relief and blind local `SO(3)` Backrub recovery (`10/10`, `p = 0.000977`), but missed crystal side-chain RMSD against Stage B.1's `b1_uncapped_3k` (`2.1397 Å` vs. `2.1005 Å`) and suffered a `0.1078` 2-cycle flip-bifurcation oscillation in the damped frozen `dK/dt = 0` fixed-point solver.

Following our **Lean-First** discipline, the mathematical laws motivating Stage B.3 were formalized and machine-checked in Lean 4 FIRST (`Tools/CovalentForceBalancedLivingPacking.lean`, `44` theorems, `-DwarningAsError=true`, `0 sorryAx`, strictly `[propext, Classical.choice, Quot.sound]`, directly chaining locked Foundation `LP095`, `LP096`, and `Module 99`):

1. **Exact Strictly Convex Valence-Crowding Dual `Ψ(u)` (Lean Section 1 — Theorems `1A`, `1B`):**
   Replaces damped fixed-point iteration with exact cyclic 1D coordinate minimization of the strictly convex dual
   $$\Psi(u) = \sum_{r} \frac{v_r}{2}(e^{2 u_r} - 1) - \sum_{e} a_e \int_{0}^{u_{D(e)} + u_{A(e)}} H(s_e e^{-z})\,dz$$
   over $u \ge 0$ (bipartite $2n$-role donor/acceptor graph for `comp`, undirected $n$-node `cap_tot` graph for `pure_same`). Proved globally uniquely solvable for BOTH living (`dK/dt ≠ 0`) and frozen (`dK/dt = 0`), eliminating Stage B.2's `0.1078` frozen 2-cycle oscillation completely (`max_fp_residual < 1e-11` enforced on ALL Stage B.3 arms and evaluations, living AND frozen). Lean Theorem `1B` simultaneously proves exact envelope-theorem tangency (`V'_liv(c_0) = V'_frz(c_0)`) and matching left derivatives of `[0, 1]`-clipped responses at saturation `s = 1`.
2. **Covalent Manifold Completion — `LP096` Disulfide Switch & Stage A `sp³` Torsional Confinement (Lean Section 3 — Theorems `3A`, `3B`):**
   - **Monogamous mutual-nearest disulfide matching:** Detected strictly from backbone `(N, CA, C)` geometry (zero `SSBOND` header peeking, strictly degree $\le 1$, strictly $SE(3)$-invariant). Matched disulfide `SG–SG` pairs are switched OUT of the closed-shell 4-electron Pauli wall and INTO the zero-parameter Stage A singlet Morse bridge (`r_SS_eq = 2.211388 Å`, `D_SS = 22.284621 kcal/mol` from `block4_amino_acids.json`, `a_SS = b_SS / 2 = 1.59543 Å⁻¹` from `block1_atoms.json`).
   - **Stage A `sp³–sp³` torsional confinement:** Applies $V_3(B_3, \chi) = \frac{B_3}{2}(1 + \cos 3\chi)$ exclusively to true `sp³–sp³` heavy-atom rotors using sealed Stage A fragment barriers (`C-C_sp3_VAL = 3.5032 kcal/mol`, `C-S_CYS = 1.4635 kcal/mol` for `MET` $\chi_3$).
3. **Two-Submanifold (`SC ⊔ BB`) Incumbent-Burial Reciprocity (Lean Section 2 — Theorem `2`):**
   Backbone polar sites (`N` for non-`PRO`, `O` for all residues) participate symmetrically in electrostatic desolvation relief using sealed Stage A `trans-NMA` Maxwell-stress $\sigma_{\text{el}}$ (`O = -0.09032`, `N = -0.05064 kcal/(mol·Å²)`) evaluated at fixed backbone-only incumbent burial $b_{0,b}$ (rewarding `SC–BB` H-bond satisfaction increases across the untruncated full-protein connected component without penalizing steric backbone burial).
4. **Local-Patch Linear Nonpolar Desolvation vs. Monopole Gauss–Born Wall (Lean Section 6 — Theorem `6C`):**
   Lean Theorem `6C` proves mathematically that for any neutral non-H-bonding atom satisfying the net-hydrophobic premise `0 < e_el < e_np < κ e_el` (such as aromatic `CH` ring carbons `PHE CD/CE/CZ`, `TRP CD1/CE3/CZ2/CZ3/CH2`, `TYR CD/CE` and aliphatic carbons at `κ = ε_w / ε_o = 36.7991`), applying monopole Gauss–Born `f_Born(b; κ)` creates a core-ejection wall (`E'_born(1) = κ e_el - e_np > 0`, guaranteeing an interior partial-burial trap `b₀ < 1` strictly below `b = 1`), whereas local-patch linear desolvation `f_local(b) = b` is strictly decreasing to `b = 1`. *(Scope note: `22` individual non-H-bonding atoms in `MaxStress_tess` have `e_el > e_np` — the `8` aromatic-bridge/sulfur atoms `PHE CG`, `TRP CG/CD2/CE2`, `TYR CG/CZ`, `MET SD`, `CSS SG` plus `14` polar/charged-sidechain carbons adjacent to heteroatoms: `ARG CD/CZ`, `ASN CG`, `ASP CB/CG`, `GLN CD`, `GLU CB/CG/CD`, `HIS CG/CD2/CE1`, `LYS CD/CE`. For these atoms, linear desolvation increases their individual energy upon burial rather than decreasing it; the Lean theorem carries `0 < e_el < e_np < κ e_el` as an explicit premise and the driver applies the linear local-patch rule to all non-`SC_POLAR_META` atoms.)* Monopole/dipole Gauss–Born `f_Born(b (1 - I_val); κ)` is retained on all polar H-bonding heteroatom sites (`SC_POLAR_META`).
5. **Exact Maxwell Method-of-Images Interface Screened Coulomb (Lean Section 6 — Theorem `6D`):**
   Jackson §4.4's exact boundary-value solution for charges at the water–protein dielectric interface ($\varepsilon_w \mid \varepsilon_o$) yields zero-parameter effective interface permittivity $\varepsilon_{\text{int}} = (\varepsilon_w + \varepsilon_o)/2 = 37.2046$ (`(q + q_img) / ε_w = q / ε_int`). Applied to formal side-chain ionic sites (`ASP OD1/OD2 = -0.5`, `GLU OE1/OE2 = -0.5`, `LYS NZ = +1.0`, `ARG NH1/NH2 = +0.5`) across non-adjacent residues (`|i - j| >= 2`, unshifted cutoff `d < 10.0 Å`, soft core floor `max(d, 2.2 Å)`, conservative `30 Å` Cα neighbor list covering all extended `ARG–ARG` pairs).
6. **Zero-Parameter Living `CliffordCLR` Two-Water-Release Free Energy (Lean Section 6 — Theorems `6A`, `6B`, `6E`):**
   Forming one intramolecular H-bond (`D···W + A···W ⇌ D···A + W···W`) releases two immobilized first-shell surface waters into bulk liquid water, recovering $-2\,\Delta F_{\text{surf}}\, h_e$. Using Stage A.3's sealed living `CliffordCLR` water model (`block1_water_rspt.json`), $2\,\Delta F_{\text{surf}}^{\text{liv}} = 1.720825\;\text{kcal/mol}$ (`K_surf = 0` at subcritical solute wall `c_surf = 0.625`). Lean Theorem `6A` proves directly from Foundation `Module 99` that freezing the water lattice (`K_surf = K_bulk = 1.47427`) strictly over-inflates this release free energy to $2\,\Delta F_{\text{surf}}^{\text{frz}} = 4.259451\;\text{kcal/mol}$ (`2.4752×`), while Theorem `6B` proves strict stoichiometric lower-boundedness and zero energy for unpaired sites.

**Lean-to-Driver Modeling Boundaries (Explicit Disclosure):**
- Lean Theorem `6E` certifies the unconditional global lower bound and continuous-time Module 99 coupled `(x, K)` Lyapunov descent on the idealized fixed-coefficient continuous functional `stageB3CompleteEnergy` under smooth derivative hypotheses. The Python Stage B.3 driver is its discrete packing counterpart: it additionally evaluates nonpolar `-sigma_np * A_bur` on polar heteroatoms, geometry-dependent self-exposure `A_self(x)`, an unshifted `10 Å` Coulomb cutoff, and performs strictly monotone discrete Gauss-Seidel coordinate search rather than continuous-time gradient flow.
- Lean Sections `4–5` (`ttPairPot` unconditional global unique minimum & `backrub_hinge_first_variation`) remain compiled and verified in `Tools/CovalentForceBalancedLivingPacking.lean` as part of the Stage B.3 mathematical suite, while the Stage B.3 packing driver retains the quartic Pauli repulsive wall (non-blind Stage B.2 diagnostics showed unscreened bare-atom Tang–Toennies attraction and softer WCA cores degraded polar packing) and evaluates fixed-backbone side-chain packing.

**Complete Six-Term Stage B.3 Energy Functional (Zero Continuous Fitted Parameters, Zero Neural Networks / ML, Zero Empirical Rotamer/Max-ASA Tables, Zero `SSBOND` Peeking):**
$$E_{\text{B3}} = E_{\text{Pauli}}^{\text{soft, SS-excl}} + E_{\text{SS}}^{\text{Morse}} + E_{\text{tor}}^{sp^3} + \sum_{a \in \text{SC}} \big[-\sigma_{\text{np}}(a)\, A_{\text{bur}}(a) + E_{\text{el}}^{\text{SC}}(a)\big] + \sum_{b \in \text{BB}_{\text{pol}}} \Delta G_{\text{el}}^{\text{BB}}(b)\, f_{\text{Born}}\!\big(b_{0,b}(1 - I_{\text{val}, b}); \kappa\big) + E_{\text{Coul}}^{\text{int}} - 2\,\Delta F_{\text{surf}}\!\sum_{e \in E} h_e$$

**Exact Local-vs-Global Energy Consistency:** At every Gauss-Seidel residue update, the packer maintains the untruncated full-protein polar graph and exact current per-site polar SASA/burial (`cur_sc_bur`, `cur_sc_sa`), traverses the complete affected connected H-bond component `comp_nodes`, updates desolvation deltas for BOTH affected backbone sites AND affected side-chain polar sites outside the direct SASA shell, and uses conservative `30 Å` Cα neighborhoods and `ci_rad + 3·max(R_probe) + 0.5 Å` SASA occluder shells so local candidate score differences match whole-protein `E_B3` differences identically (`< 1e-10 kcal/mol`).

### 1.1 Exact 11-Arm Experimental Matrix (Block 3 — Blind Panel)
1. `clash_3k`: Rigid $3^k$ unsoftened Pauli clash baseline via `sb1.pack_polar_coupled_sidechains(..., polar_coupled=False, n_passes=2)` (wrapping `sda.pack_allatom_sidechains` with exact `SC_ATOM_NAMES`, bit-identical to sealed Stage B.2 `clash_3k`).
2. `b1_uncapped_3k`: Sealed Stage B.1 rigid $3^k$ uncapped living H-bond baseline (`sb1.pack_polar_coupled_sidechains(..., polar_coupled=True, n_passes=2)`).
3. `b2_born_occl_liv`: Sealed Stage B.2 continuous-$\chi$ full-energy baseline (`sb2.pack_full_energy_continuous_sidechains`, `born_occl`, living).
4. `b3_full_liv`: **PRIMARY STAGE B.3 LIVING MODEL** (all six certified zero-parameter laws, living `dK/dt ≠ 0` CLR via convex dual, living tables, living $2\,\Delta F_{\text{surf}}^{\text{liv}} = 1.720825\;\text{kcal/mol}$).
5. `b3_frz_clr_liv_tab`: **Single-factor frozen network dynamics control** (frozen `dK/dt = 0` CLR via convex dual + IDENTICAL living tables & living $2\,\Delta F_{\text{surf}}^{\text{liv}}$).
6. `b3_frz_full`: **Three-factor full self-consistent frozen package** (frozen `dK/dt = 0` CLR + frozen `sigma_np`/`sigma_el` tables + frozen interfacial water $2\,\Delta F_{\text{surf}}^{\text{frz}} = 4.259451\;\text{kcal/mol}$; compares the full frozen package against the full living package without attributing differences solely to any single factor).
7. `b3_same_pol_ctrl`: **Single-factor wrong-chemistry H-bond control** (`pair_filter = "pure_same"` via undirected convex dual on `cap_tot`, identical living tables, `clash_soft`, `LP096` SS, `sp³` torsion, Coulomb, and $2\,\Delta F_{\text{surf}}^{\text{liv}}$; note per sealed Stage B.2 definition that amphiprotic Ser/Thr/Tyr hydroxyls are omitted from `pure_same` edges).
8. `b3_no_coul`: **Single-factor ablation** removing ONLY Maxwell interface Coulomb ($E_{\text{Coul}}^{\text{int}} \equiv 0$).
9. `b3_no_2dF`: **Single-factor ablation** removing ONLY living two-water release ($2\,\Delta F_{\text{surf}} \equiv 0$).
10. `b3_born_nonpol`: **Single-factor ablation** reverting ONLY non-H-bonding `C/S` atoms from local-patch linear `b` back to monopole `f_Born(b; κ)`.
11. `b3_no_ss`: **Single-factor covalent-switch ablation** holding identical mutual-nearest `CSS` sulfur chemistry (`css_set = css_bb_mn`) while disabling ONLY the `LP096` singlet Morse bridge & `SG–SG` Pauli exclusion (`use_ss_switch = False`).

---

## 2. Brand-New Strictly Blind Atomic-Resolution X-Ray Panel (`pdb_stageB3_blind10_xray_v1`)

Selected deterministically in strict ascending RCSB resolution order (`1.21–1.33 Å`, ceiling `<= 1.50 Å`) using hygiene-only criteria: author-declared monomeric single-chain X-ray crystal, `0` non-water ligands, `0` missing heavy atoms, `0` chain breaks (`d(C,N) <= 1.65 Å`), exact `100% SEQRES` match, symmetric `< 0.35` `difflib` sequence identity vs. ALL `67` prior PDBs (Dev-5, Stages A.5–A.8, Stage B.1, Stage B.2, Phase 5; max `0.3299`) and intra-panel (max `0.3096`). Total: `1,129` residues (`1,033` non-GLY). `MANIFEST.json` SHA-256: `82a2b66673cfeade7655281de09697533bce5109d935e5e2807746966a6ae03c`.

- `2QT4` (`1.30 Å`, `95` res / `80` non-GLY, `10` CYS, Natural Scytovirin) — `6bc8517761323b2c5ab4db86e3582f45fb51448c6151dffe214a4dce7b436135`
- `3A7L` (`1.30 Å`, `128` res / `120` non-GLY, `1` CYS, E. coli ApoH-protein) — `d5bb3a931d276c071086dbb94c8fe459d03b10c1530a3ac41933937f85ce14eb`
- `4B50` (`1.30 Å`, `122` res / `111` non-GLY, `2` CYS, Llama VHH 2H10) — `b7b8c9b8afca19af2a6866eb4a46a8e1fc7393d62fc3bbe609fbfacb592b0a7e`
- `4PQD` (`1.33 Å`, `105` res / `97` non-GLY, `6` CYS, APP22-126 Growth-Factor-Like Domain) — `e66c0bede34995ee0f11e518b78e567b077daaf6bdcdf56a8270e56507780fdc`
- `6TG6` (`1.30 Å`, `116` res / `105` non-GLY, `1` CYS, Toprim Domain of RNase M5) — `a1ca880863fc6d962094aaaaa114bbb6dbd1f855d9090f8544562a4a1d8dbcec`
- `6UFW` (`1.28 Å`, `149` res / `135` non-GLY, `2` CYS, B. subtilis CBM3) — `fa20eea747c552aa4e903088098c5ec370ffb41bd070f454b534d8ea9e151bda`
- `7CHR` (`1.21 Å`, `76` res / `72` non-GLY, `2` CYS, AcrIF9) — `c873b3cdddc3759a5ae2026d02512203ca18e9e815fcb62fd6959c47025c1a6e`
- `8GC6` (`1.30 Å`, `123` res / `111` non-GLY, `0` CYS, BqsR N-Terminal Domain) — `0703960f3d7b6ede5a5b23400bc691c1d82b91dfe3221ec2c581f482cffa2a8a`
- `8JN0` (`1.23 Å`, `89` res / `82` non-GLY, `0` CYS, Amylase AMY703 N/F Domain) — `ed4127127fcbf45c62b8559edefb826357586ec4f5b7bf41e37ea33dce9339f8`
- `9DW2` (`1.30 Å`, `126` res / `120` non-GLY, `0` CYS, Apo ABLE) — `2b68528dcbedce7783940d367b769a276368c2eddcc2c7d23bfa0ce010a6bf89`

**Strict blind guarantee:** Zero burial, SASA, H-bond, packing, RMSD, or energy calculations were run on `pdb_stageB3_blind10_xray_v1/` prior to the clean pre-run Git lock commit.

### Upstream Cryptographic Pins
- `Tools/CovalentForceBalancedLivingPacking.lean`: `d96af59b62dc521327e88cc62c7d460f74d6e11c29d8851994b94db08b0329ef`
- `docs/audits/covalent-force-balanced-living-packing/axioms.txt`: `e6061a634177042219bc44ef65847709ba02df27f57971cef27f7feb1efb4c5e`
- `docs/audits/amino-chemistry/block1_atoms.json`: `7e77e6165660ba1600f8510f43f29b8e934f3f8d2b06680e23d10e4941daa9e6`
- `docs/audits/amino-chemistry/block3_peptide.json`: `c24ff9d58d83c14390170ceacc4e50d9d49572afa56dd8f4c1918f3b057ca70e`
- `docs/audits/amino-chemistry/block4_amino_acids.json`: `c7624da22fd827a7a47f52dafa3145eea4027ea8995fc66332fe17e82a22c223`
- `docs/audits/hydration-zero-point/block1_water_rspt.json`: `283d7cbed7415f4517caec446c7dc148b8dfab12f93065c374810614a6681c92`
- `docs/audits/coupled-living-gauss-born-polar-lattice/block2_maxstress_tess_split.json`: `716f17edcb136b53e76d0a8d92787c20da4b5567921e26dc67056a48f222a83d`
- `docs/audits/full-energy-continuous-packing-backrub/block3_blind_packing.json`: `aaad35c4c462c06f23f1656f9a280271edfc83c95a8b38772ff1ba9e92f04739`
- `experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/MANIFEST.json`: `0d4bb00099654bf13a06bded66936ce416daad2ce17f8406584f82ea880327bf`

---

## 3. Exact Pre-Registered Acceptance Gates (`G1–G4`) & Multiple-Testing Rules

All protein-level inferential tests use exact two-level protein-blocked paired sign-flip tests across all `10` independent unseen X-ray folds (`2^10 = 1,024` sign flips, minimum one-sided `p = 1/1024 = 0.0009765625`). Named and symmetry-aware RMSDs ALWAYS evaluate the **exact same atom populations**:
- **All-atom (`rmsd_all_named`, `rmsd_all_sym`):** Every non-`GLY` side-chain heavy atom (including `ALA CB`), matching `sb1._sc_rmsd(..., polar_only=False)` verbatim.
- **Polar-site (`rmsd_polar_named`, `rmsd_polar_sym`):** Every side-chain polar heteroatom `(aa, an) ∈ SC_POLAR_META`, matching `sb1._sc_rmsd(..., polar_only=True)` verbatim.
- **Apolar-flexible (`rmsd_apolar_named`, `rmsd_apolar_sym`):** Every side-chain heavy atom of `{VAL, ILE, LEU, PHE, MET, CYS, PRO}`.
- Symmetry swaps (`ASP OD1/OD2`, `GLU OE1/OE2`, `PHE/TYR CD/CE`, `VAL CG1/CG2`, `LEU CD1/CD2`, `ARG NH1/NH2`) are chosen per residue to minimize squared error over the identical atom population (`sym <= named` identically).

### Gate `G1` — Isolated Lean-Matched Physics, Monotonic Convex Dual, Disulfide Switch & `SE(3)` Invariance (Off-Panel)
1. `convex_dual_kkt_and_monotone_psi`: On a stiff overcrowded synthetic polar cluster (including `v = 1` frustrated triangles), `solve_clr_edges_convex_dual` converges with fixed-point residual `< 1e-12` for BOTH `living` AND `frozen` (`comp` and `pure_same`) AND explicitly verifies monotonic descent of the convex dual objective `Ψ(u^{(t+1)}) <= Ψ(u^{(t)}) + 1e-12` at every sweep with `Ψ(u*) < Ψ(0)`.
2. `interfacial_water_living_lt_frozen_exact`: Sealed Stage A.3 water parameters satisfy `0 < dF_surf_liv < dF_surf_frz` (`2·dF_surf_liv = 1.720825`, `2·dF_surf_frz = 4.259451 kcal/mol`, `2.4752×`), matching Lean Theorem `6A` to `< 1e-13`.
3. `nonpolar_born_wall_vs_local_patch_exact`: Verified on `PHE CD1` (`0 < e_el < e_np < κ e_el`, `κ = 36.7991`): `E'_born(1) > 0` with `E_born(0.9) < E_born(1)`, while `E_lin(1) < E_lin(0.9)` (Lean Theorem `6C`).
4. `maxwell_interface_coulomb_identity_exact`: Exact Jackson §4.4 identity `(q + q_img) / ε_w == q / ε_int` (`< 1e-15`), `ε_o < ε_int < ε_w`, and exact salt-bridge `< 0` vs. like-charge `> 0` sign separation (Lean Theorem `6D`).
5. `disulfide_matching_nonvacuous_and_se3_exact`: On a synthetic disulfide-bearing polar peptide where `detect_disulfides_mutual_nearest` returns a **non-empty** monogamous matching (`n_ss_matched == 1`, degree `<= 1`), the matching is preserved identically under arbitrary `SE(3)` rigid motion and `b3_full_liv` is strictly `SE(3)`-invariant (`max_coord_err < 1e-10`).

### Gate `G2` — Explicitly Non-Blind Stage B.2 Regression Check (`pdb_stageB2_blind10_xray_v1`) *(Non-Blind)*
*Scope disclosure:* `pdb_stageB2_blind10_xray_v1` was unblinded in Stage B.2 and used during Stage B.3 diagnostics; `G2` checks deterministic regression only and does NOT count as blind confirmation (which is strictly `G3`).
1. `stageB2_all_rmsd_below_2A`: `b3_full_liv` reproduces mean `rmsd_all_named < 2.00 Å` (`rmsd_all_sym < 1.90 Å`) on `pdb_stageB2_blind10_xray_v1`, improving over sealed Stage B.2 `born_occl_cont_liv` (`2.1397 Å`) by `>= 0.12 Å` and over sealed `clash_3k` (`2.1888 Å`) by `>= 0.15 Å`, with `max_fp_residual < 1e-11`.

### Gate `G3` — Strictly Blind Confirmatory Packing, Causal Ablations & Replication (`pdb_stageB3_blind10_xray_v1`)
- **`G3a` — Primary Confirmatory Family (`4` paired one-sided sign-flip tests, Holm–Bonferroni family-wise `α = 0.05`):**
  1. `b3_beats_clash_3k`: `b3_full_liv` lowers `rmsd_all_named` vs. `clash_3k` (`mean_delta < 0`, `p_holm <= 0.05`).
  2. `b3_beats_b2_born_occl`: `b3_full_liv` lowers `rmsd_all_named` vs. `b2_born_occl_liv` (`mean_delta < 0`, `p_holm <= 0.05`).
  3. `b3_beats_same_pol_ctrl`: `b3_full_liv` lowers `rmsd_all_named` vs. wrong-chemistry `b3_same_pol_ctrl` (`mean_delta < 0`, `p_holm <= 0.05`) AND achieves strictly higher common-living-ruler `sum_h` on `10/10` blind PDBs (`p <= 0.001`).
  4. `b3_beats_b1_uncapped_3k`: `b3_full_liv` lowers `rmsd_all_named` vs. `b1_uncapped_3k` (`mean_delta < 0`, `p_holm <= 0.05`).
- **`G3b` — Mechanistic Ablations & Living-vs-Frozen Package (`4` paired RMSD sign-flip tests with raw & 4-test Holm-Bonferroni p-values reported, plus `1` pooled disulfide RMSD check = `5` total mechanistic gates):**
  1. `coulomb_causal_gain`: `b3_full_liv` lowers `rmsd_all_named` vs. `b3_no_coul` (`mean_delta < 0`, raw one-sided sign-flip `p <= 0.05`).
  2. `two_water_release_causal_gain`: `b3_full_liv` lowers `rmsd_all_named` vs. `b3_no_2dF` (`mean_delta < 0`, raw `p <= 0.05`) AND raises common-living-ruler `sum_h` on `>= 9/10` PDBs (`p <= 0.01`).
  3. `local_patch_nonpolar_causal_gain`: `b3_full_liv` lowers `rmsd_all_named` vs. `b3_born_nonpol` (`mean_delta < 0`, raw `p <= 0.05`).
  4. `disulfide_switch_causal_gain`: Across all blind backbone-matched disulfide `CYS` residues (holding identical `CSS` chemistry in `b3_no_ss`, toggling ONLY the `LP096` Morse/Pauli channel switch; crystal-verified SS subset reported transparently alongside), `b3_full_liv` cuts pooled disulfide `CYS` heavy-atom RMSD by `>= 30%` relative to `b3_no_ss`.
  5. `living_vs_frozen_full_polar_gain`: `b3_full_liv` lowers `rmsd_polar_named` vs. the three-factor full self-consistent frozen package `b3_frz_full` (`mean_delta < 0`, raw `p <= 0.05`; tests the full frozen package rather than isolating water release alone). Single-factor `b3_full_liv` vs. `b3_frz_clr_liv_tab` (identical tables & `2·ΔF_surf^liv`) is reported transparently on all-atom RMSD, polar RMSD, and common-living-ruler `sum_h` alongside Lean Theorem `1B`'s envelope-theorem tangency disclosure.
- **`G3c` — Blind Crystal Specificity, Leak-Free Sequence Threading & Universal Convex-Dual Convergence:**
  1. `crystal_buried_gt_exposed_9of10`: Buried (`b >= 0.5`) crystal polar `I_val` exceeds exposed (`b < 0.5`) on `>= 9/10` blind crystals (`p <= 0.01`).
  2. `crystal_pure_donors_gt_same_pol_9of10` & `crystal_pure_acceptors_gt_same_pol_9of10`: Both `>= 9/10` (`p <= 0.01`).
  3. `blind_repacked_f1_sequence_threading`: **100% leak-free backbone-repacked sequence threading:** starting strictly from each blind protein's stripped `(N, CA, C, O)` backbone (ZERO native coordinates, burial, or satisfaction leaked), BOTH the native sequence and `20` deterministic shuffled sequences (`seed = 20260310 + p_idx`) independently pack their own side chains (`sda.pack_allatom_sidechains`, 1 pass), detect their own mutual-nearest disulfides, compute their own matched-hybrid SASA and living convex-dual CLR network, and evaluate the Stage B.3 `F1` transfer + living two-water-release + Maxwell interface Coulomb energy. Pass criterion: native energy beats shuffle mean (`e_nat < shuf_mean`) on `>= 9/10` blind folds (`exact sign-flip p <= 0.01`) with `mean Z <= -1.5` (strict wins `e_nat < min(shufs)` and all 20 raw shuffle energies emitted for independent checker recomputation).
  4. `convex_dual_converged_all_arms`: EVERY Stage B.3 search-time convex-dual solve (`8` `b3_*` arms, living AND frozen, `comp` AND `pure_same`), EVERY final analytical convex-dual solve across ALL `11` arms (living AND frozen), AND all blind crystal/threading convex-dual solves satisfy `max_fp_residual < 1e-11` (legacy Stage B.2 damped-FP `b2_born_occl_liv` search residual is reported transparently alongside).

### Gate `G4` — Lean 4 Proof, Clean-Tree Provenance & Bit-Exact Dual-Replay Integrity
- `Tools/CovalentForceBalancedLivingPacking.lean` builds cleanly with `-DwarningAsError=true`, `44` theorems verified, `0 sorryAx`, strictly `[propext, Classical.choice, Quot.sound]`.
- Clean pre-run Git lock commit (`git_dirty == false`), `pre_run_bundle_sha256` pinned in `source.json`, sequential bit-exact dual replay (`diff -qr` exit `0`), and 100% standalone zero-repo-import checker (`Tools/check_covalent_force_balanced_living_packing.py`) `CHECK PASS` (`max_err < 1e-11`).

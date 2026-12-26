---
doc_id: foundation-smooth-dielectric-allatom-bridge-protocol-001
version: 1.0.1
last_updated: 2026-12-26
status: preregistered
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-dielectric-burial-bridge-results-001
    relationship: follows
  - doc_id: foundation-oil-water-transfer-results-001
    relationship: extends
  - doc_id: foundation-hydration-zero-point-results-001
    relationship: extends
  - doc_id: foundation-amino-chemistry-results-001
    relationship: extends
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [Connolly-Richards, SES, morphological-closing, QM-SCRF, IEF-PCM, all-atom-sidechain, rotamer-packing, CliffordCLR, globular-proteins, stageA6]
last_sync: 2026-12-26
sync_notes: Round 1 pre-run audit revision (v1.0.1): upgraded SES builder to tangency-admissible 4+-atom probe clustering, symmetric spherical-polygon fan triangulation, probe-index twin trimming, and exact analytical competing-torus-arc trimming; upgraded steric packer to exact covalent-graph (>= 1-4) intra-residue clash exclusions and 22 A CA-CA cutoff; added explicit 3D Lean bridge theorems (35 total) linking sesDomain to morphClosing; aligned breathing perturbation wording, F2 numerical floor, F5 tolerances, and fold-superfamily disclosures.
---

# Rung 31 Stage A.6 — Zero-Parameter Smooth Connolly–Richards SES Quantum-SCRF & All-Atom Protein Transfer Protocol (v1.0.1)

## 1. Objective & Physical Hypotheses

Sealed Stage A.5 (`docs/audits/dielectric-burial-bridge/`, commit `5f99f69cdfa2d404a4795806a0af8b9ebfb1d1a5`)
passed Gates E1, E3 (`ρ_s = 0.9813`, `MAE = 0.885 kcal/mol` on repeat RW1988), E4b (`3-PDB` all-atom
rescue, `1LE1` `-0.179 → +0.359`), E4c (`+0.5252`, `p = 0.0050`, `10/10` blind globular folds `> 0.32`),
and E5, while honestly failing two pre-registered checks:
1. **Gate E2 failed on one single sub-clause:** the raw unclipped water Neumann–Poincaré upper
   eigenvalue reached `+0.6048 > 0.55` on the legacy retired proline stand-in (`N-methylpyrrolidine`),
   even though all 24 species had strictly negative electrostatic energies and all other 23 lay in
   `[-0.4117, +0.5052]`. In addition, flat aromatic `TRP` remained the largest negative RW1988
   residual (`+0.39` vs `+2.33 kcal/mol`, `-1.94`), while polar H-bonders (`THR, SER, HIS, GLN, ASN`)
   remained `+0.48` to `+1.42 kcal/mol` positive.
2. **Gate E4a failed on the legacy Phase 5 repeat panel (`1VII, 1CRN, 1PGB`):** `replace_burial_living`
   scored `57/72` and `h_A5_at_gamma_eff_A3` scored `56/72` against `≥ 58/72` (every flipped pair on
   `1CRN`, dominated by `PRO` and `TYR`), while the Block 3A scorer still approximated every side chain
   as a single virtual `CB` sphere rather than using all-atom side-chain geometry.

**Stage A.6 directly tests BOTH physical hypotheses motivated by Stage A.5 with ZERO fitted parameters,
ZERO neural networks, ZERO empirical rotamer/max-ASA probability libraries, and Lean 4 formal proofs
(`Tools/SmoothDielectricAllAtomBridge.lean`):**
1. **Hypothesis 1 — Watertight Smooth Connolly–Richards Solvent-Excluded Surface (`SES`) + Exact
   Variational Continuous-Density Quantum SCRF (`QM-SCRF`):**
   Replace the sharp un-smoothed atomic van der Waals boundary $K_{\text{vdW}}$ in water with the exact
   **morphological closing** of $K_{\text{vdW}}$ by our sealed Stage A water probe sphere $B^\circ(R_w)$
   ($R_w = R_{\text{vdW}}(\text{O}) = 1.5476\;\text{Å}$), constructed analytically from contact patches,
   exact toroidal re-entrant bridges, and exact concave-spherical triple-atom patches (preserving single
   spheres identically, proved in Lean 4!). Couple our untouched, pinned Stage A `LP096` C99 quantum
   engine directly to the symmetrized IEF-PCM reaction-field Green's operator $\mathbf{Q}_{\text{RF}}(\varepsilon)$
   in BOTH water ($\Omega_{\text{SES}}, \varepsilon_w$) and oil ($K_{\text{SAS,oil}}, \varepsilon_{\text{oil}}$)
   to minimize the exact variational Hartree–Fock SCRF functional:
   $$G_{\text{elec}}^{\text{QM-SCRF}}(\varepsilon)
     = \min_{\mathbf{P}} \Big[\big(E_{\text{HF}}[\mathbf{P}] - E_{\text{HF}}[\mathbf{P}_{\text{vac}}]\big)
       + \frac{1}{2}\,\boldsymbol{\Phi}_{\text{QM}}[\mathbf{P}]^\top\,\mathbf{Q}_{\text{RF}}(\varepsilon)\,\boldsymbol{\Phi}_{\text{QM}}[\mathbf{P}]\Big] \le G_{\text{elec}}^{\text{QM-rigid}}(\varepsilon) \le 0.$$
   Three nested, zero-parameter ablations are recorded on every one of the 24 molecules to separate each
   physical effect causally:
   - `ESP_SES` (Stage A/A.5 rigid ChElPG charges on smooth SES — isolates smooth surface geometry alone),
   - `QM_rigid_SES` (exact continuous vacuum HF electron density on smooth SES — isolates continuous π-cloud potential vs point-charge fitting),
   - `QM_SCRF_SES` (**primary Stage A.6** — adds full variational in-solvent electronic polarization).
2. **Hypothesis 2 — Zero-Parameter All-Atom Side-Chain Upgrade of the Folded-Protein Scorer & Breathing Engine:**
   Construct all-atom heavy side chains directly onto any backbone `(N, CA, C, O)` using strictly universal
   covalent bond geometry (including an exact closed 5-membered `CA–CB–CG–CD–N` pyrrolidine ring for `PRO`)
   and deterministic 2-pass Gauss–Seidel steric clash minimization (`∑ (1 - d/(R_i+R_j))_+^4` with sealed
   Stage A living `R_vdW`, scoring all inter-residue pairs within `22 Å` CA–CA and all intra-residue
   covalent-graph `≥ 1-4` pairs, without peeking at crystal `SSBOND` headers) over symmetric canonical
   staggered `sp³`/planar torsion wells (ZERO PDB rotamer statistics!). Upgrade the Phase 5 decoy &
   breathing scorer (`1VII, 1CRN, 1PGB`) from single-sphere `CB` area to exact analytical all-atom
   side-chain exposed area $A_{\text{sc}}^{\text{AA}}(r)$ (holding base-state rotamers fixed across the
   inherited Phase 5 collective breathing perturbation — max Cartesian displacement `0.20 Å`, torsion cap
   `0.12 rad`, identical to Stages A–A.5), independently validate backbone-only reconstructed burial
   fidelity against crystal all-atom burial on the 10-PDB Stage A.5 panel, and evaluate **strictly blind**
   on a brand-new **10-protein biologically monomeric, ligand-free, zero-unmodeled-residue
   (`REMARK 465 = 0`) globular PDB panel** (`858` non-GLY residues).

> **Explicit Scope, Zero-Parameter Hygiene & Pre-Registered Disclosures:**
> 1. **Zero-parameter & zero-table scope:** Zero continuous fitted parameters, zero neural networks, and
>    zero empirical rotamer or max-ASA lookup tables apply to the Stage A.6 Connolly–Richards SES geometry,
>    variational QM-SCRF solver, and covalent steric-clash all-atom side-chain packer. Bulk water (Stage A.3),
>    bulk cyclohexane (Stage A.4), locked `LP096` C99 integrals, and the locked Phase 5 backbone/H-bond
>    background (`bend_model.py`, `hydration_model.cpp`) remain untouched.
> 2. **Formal proof scope (`Tools/SmoothDielectricAllAtomBridge.lean`):** The **35** Lean 4 theorems formally
>    prove: exact morphological-closing set laws (`K ⊆ Ω_SES ⊆ K_SAS`, monotonicity, idempotency, the exact
>    3D Euclidean bridge `morphDilate_vdw_eq_sasOpen`, `sesDomain_eq_morphClosing_vdw`, and
>    `sesDomain_idempotent` transferring morphological-closing laws directly to `sesDomain`, exact
>    single-sphere identity `Ω_SES(B(c₀,R₀), R_w) = B(c₀,R₀)` in 3D Euclidean space, contact-probe distance,
>    toroidal Jacobian positivity/cutoff); exact conditional variational QM-SCRF bounds (`G_SCRF ≤ G_rigid ≤ 0`,
>    `ΔG_pol ≤ 0`, `G_RF ≤ G_SCRF`, single-cavity dielectric antitonicity `G_SCRF*(ε_w) ≤ G_SCRF*(ε_o)`)
>    plus the exact 1D linear-response stability (`κ > c`) vs point-dipole catastrophe (`κ < c`) dichotomy
>    (excluding the degenerate boundary `κ = c`); exact proline ring closure height/distance (when
>    `0 < d_BD < 2 r_CC`; code includes a defensive clamp only if a corrupted decoy backbone violates this
>    precondition and logs any activation), quartic steric overlap non-negativity & coordinate-descent
>    monotonicity, all-atom protein transfer energy bounds/decomposition, and local virtual-work breathing
>    algebra. Finite-mesh single-layer SPD, raw Neumann–Poincaré bounds, two-cavity water `≤` oil ordering,
>    and finite-basis SCF stationarity/convergence remain empirical numerical gates verified in Gates F1–F2.
> 3. **Blindness & repeat-panel disclosures:**
>    - **Strictly blind (never evaluated prior to locked confirmatory run):** the fresh 10-protein
>      monomeric globular panel `pdb_stageA6_blind10_v1/` (`1ACF, 1BDD, 1FEX, 1HOE, 1K85, 1LZ1, 1POU,
>      1VCC, 1WIT, 2RN2`; `932` residues / `858` non-GLY, inspected strictly for structural completeness,
>      `REMARK 350 MONOMERIC`, `REMARK 465 = 0`, zero ligands, and `≤ 16%` sequence identity to all prior
>      structures; note three structures share broad fold-level superfamilies with earlier panel members at
>      low sequence identity: Ig-like `1WIT`/`1TIT`, HTH/homeodomain-like `1POU`/`1R69` and `1FEX`/`1ENH`),
>      ALL Stage A.6 SES/QM-rigid/QM-SCRF outputs across all 24 molecules, all Phase 5 all-atom
>      decoy/breathing scores, and all backbone-only reconstructed burial fidelity scores on crystal PDBs.
>    - **Repeat panels (previously unblinded in Stages A–A.5):** RW1988 Table II col a (`N = 14`, 310 K vs
>      298 K pH 7 ref, asymptotic SciPy Spearman $p$), Block 3A Phase 5 proteins (`1VII, 1CRN, 1PGB`),
>      3-PDB panel (`1LE1, 1L2Y, 1FSD`), and the Stage A.5 10-PDB globular panel (`698` non-GLY).
>    - **Off-panel design visibility:** Only synthetic mathematical spheres and off-panel synthetic molecules
>      (benzene, methylcyclopentane, acetone, formamide, formate, methylammonium, chair cyclohexane) and a
>      synthetic 50-residue helix-turn backbone were evaluated prior to lock.
> 4. **Living-vs-frozen disclosures:** Block 1 numerically verifies living curved-interface `CliffordCLR`
>    strictly below frozen-bulk across all 5 water and 5 oil radii. In Blocks 2–3, bulk-anchored Stage A
>    atomic-radius differences between `living` and `frozen` remain `~1e-9`, so `replace_allatom_frozen` is
>    a pre-registered expected null control and no living-vs-frozen protein-transfer advantage is claimed.

## 2. Immutable Pinned Upstream Inputs (40 Read-Only Files)

Every run verifies exact SHA-256 digests on disk before computing anything:
- **Stage A–A.5 sealed chemistry, quantum basis, water/oil EOS & locked `Ac-Pyr` geometry (13 files):**
  - `experiments/lattice_physics/exp_lp096_living_covalent_bonding_and_cgc.py` (`415a1b2edd8177bc55fdf979d42cb65455288d687e439284be8538b9b5fd9c17`, C99 SHA `efe7cba95bc70d6ef77d1b8989750fcb6140a18e65ac8b53536bee196198b8dc`)
  - `experiments/lattice_physics/data/bse_pople_bio_v1.json` (`2ca943393cefaba1fc21f3f7fc86932803439448539f6ae7876340a6c41408f4`)
  - `docs/audits/amino-chemistry/block1_atoms.json` (`7e77e6165660ba1600f8510f43f29b8e934f3f8d2b06680e23d10e4941daa9e6`)
  - `docs/audits/amino-chemistry/block2_water.json` (`ca36e5cab71157f61d5d9cf2a99e5a86fc4ccd47bb6d0de3c889c8476241c74f`)
  - `docs/audits/amino-chemistry/block3_peptide.json` (`c24ff9d58d83c14390170ceacc4e50d9d49572afa56dd8f4c1918f3b057ca70e`)
  - `docs/audits/amino-chemistry/block4_amino_acids.json` (`c7624da22fd827a7a47f52dafa3145eea4027ea8995fc66332fe17e82a22c223`)
  - `docs/audits/amino-chemistry/source.json` (`f195e7b3cbb6be573a77e5dca25acf17baebddcbc214a540726882dbfafdaef9`)
  - `docs/audits/whole-shell-hydration/block2_whole_shell_aa.json` (`b3748321f2c09e9ef43fde4f85f1630256cb8c511e41df2d887391014da91103`)
  - `docs/audits/hydration-zero-point/block1_water_rspt.json` (`283d7cbed7415f4517caec446c7dc148b8dfab12f93065c374810614a6681c92`)
  - `docs/audits/hydration-zero-point/block2_hydration_zero_point.json` (`fc4bc7ff733501cdabdf3e9811987f94c90ccdf9c1c84bd22efe91d53b24f89e`)
  - `docs/audits/oil-water-transfer/block1_oil_eos.json` (`1f225958a0beaca5532ebdd66d5e1eb11451547124b79bbaf3502a66ffd2f486`)
  - `docs/audits/oil-water-transfer/block2_oil_water_aa.json` (`706ea4aa4dec5b96094106eee320d1024298a63b3b3f1f0cb14876418fd09ab7`)
  - `docs/audits/dielectric-burial-bridge/block2_iefpcm_aa.json` (`ed636b77a8e61f3588b7a66b3b8ef8933cf1e87b31a6ec9e47d4f21c6c913f26`)
- **Locked Phase 5 repeat benchmark (`docs/audits/hydration-shell/`, 4 files):**
  - `inputs.json.gz` (`6414b94d124a0ced35d89e5d8462085616ce7e636346044e8aa35e522bb3bf08`)
  - `labels.json.gz` (`4ef3dac545f43028c4786f63e62a6db78e5d56e0fbc630488d013d77f8895c61`)
  - `graded.json.gz` (`1c1ce2a155d5689a5754596e4b3e71887baef4bdc5ad5fd9924d60b4f486e162`)
  - `native_trajectories.json.gz` (`57b3efb264129eabbc70a4450660b98a223a086b3c0d7d404555ebfeba4af1a1`)
- **Repeat 3-PDB & Stage A.5 10-PDB panels (13 files):**
  - `pdb_rung30_v1/`: `1le1` (`0ccbb4ba…`), `1l2y` (`7659989e…`), `1fsd` (`cb7f4031…`) (`54` non-GLY)
  - `pdb_stageA5_globular_v1/`: `1bta` (`7e74503c…`), `1enh` (`14dfb3a2…`), `1mjc` (`44e3b852…`), `1r69` (`99a6849c…`), `1ris` (`d3d32e65…`), `1shg` (`45e29622…`), `1tit` (`21123bae…`), `1ubq` (`72376473…`), `2abd` (`f7af3b1b…`), `2ci2` (`95a4ee31…`) (`698` non-GLY)
- **Strictly blind fresh 10-protein biologically monomeric globular panel (`experiments/lattice_physics/data/pdb_stageA6_blind10_v1/`, 10 files — 932 residues / 858 non-GLY, 10/10 `REMARK 350 MONOMERIC`, 10/10 `REMARK 465 = 0`, 0 ligands, 0 missing heavy atoms):**
  - `pdb_00001acf.pdb.gz` (`64ffb431b72fac7d91cd99e57e465582f99dc41b9d0bcf0663f7f0260047028a`) — Profilin IB, $\alpha+\beta$, 125 res / 108 non-GLY (X-ray)
  - `pdb_00001bdd.pdb.gz` (`8bdd2f4c0ca420a7da3e7603ddb718e02ad18164401b19889d7665945b127479`) — Protein A B-domain, all-$\alpha$, 60 res / 59 non-GLY (NMR single)
  - `pdb_00001fex.pdb.gz` (`26fd0b68f961ca86b53fd22fbeded690f1d165a584463741fd2539270295644a`) — Human RAP1 Myb, all-$\alpha$, 59 res / 56 non-GLY (NMR M1)
  - `pdb_00001hoe.pdb.gz` (`680bf1d2a98b23a405f2adee63d26baf0c56bfc975b32d1892ead74d99dac5c4`) — Tendamistat, all-$\beta$, 74 res / 67 non-GLY (X-ray)
  - `pdb_00001k85.pdb.gz` (`819ac185191feeda614aca4064fa2475017cb34f22944bac8f50de532774dbcb`) — Bacillus FN3, all-$\beta$, 88 res / 82 non-GLY (NMR M1)
  - `pdb_00001lz1.pdb.gz` (`7a2d2a5346ce67457861afe49b59b14228fb3db642b4f7525ca2e69422f9da92`) — Human lysozyme, $\alpha+\beta$, 130 res / 119 non-GLY (X-ray)
  - `pdb_00001pou.pdb.gz` (`af02cf97fc9304d98de2492a2d691aef45cfc6155e50228ce0b7e2e4e4657a62`) — Oct-1 POU-specific, all-$\alpha$, 71 res / 66 non-GLY (NMR M1)
  - `pdb_00001vcc.pdb.gz` (`c1f717d50c2c06859981ec244685c9705ece4f964d227e3f363d6740690eabb3`) — Vaccinia TopoI NTD, $\alpha+\beta$, 77 res / 73 non-GLY (X-ray)
  - `pdb_00001wit.pdb.gz` (`55812b2de60d59596b0f62626c93998caea62343e53ca5daa667a40bffdaf0c9`) — Twitchin Ig18', all-$\beta$, 93 res / 87 non-GLY (NMR single)
  - `pdb_00002rn2.pdb.gz` (`f0a759779fd06482b0f0bcebbe3ef45d4643d8c56c3f5a173a2ecc18e3ceb011`) — E. coli RNase H, $\alpha/\beta$, 155 res / 141 non-GLY (X-ray)

## 3. Four Computational Blocks

### Block 1 — Watertight Connolly–Richards SES Spheres, 2-Solvent QM-SCRF Immiscibility & Living Curved `CliffordCLR`
1. **Watertight Zero-Parameter Connolly–Richards SES Mesh (`build_ses_watertight`):**
   - Single-sphere ($n=1$): exact morphological closing equals the sphere itself, using the exact Stage A.5 `E(3)`-equivariant single-sphere frame (`194` Fibonacci for centered Born; `16 × 12 = 192` axisymmetric Gauss–Legendre aligned to the charge-scatter principal axis for Onsager/Kirkwood).
   - Multi-atom ($n \ge 2$): morphological-closing discretization composed of (i) **contact patches** (points on $B(\mathbf{c}_i, R_i)$ whose probe center $\mathbf{c}_i + (R_i + R_w)\mathbf{n}_a$ lies strictly outside all other $B(\mathbf{c}_j, R_j + R_w)$), (ii) **re-entrant concave-spherical polygon patches** (tangency-admissible open-ball probe centers clustered at `5e-4 Å` to handle exact and near-exact 4+-atom symmetry continuously via symmetric centroid fan-triangulation and exact Van Oosterom–Strackee solid angles, dropping sub-tolerance `< 1e-4 Å²` slivers), and (iii) **re-entrant toroidal patches** (exact analytical exposed SAS-seam arcs with `≥ 1e-3 Å` length, exact self-intersection cutoff $\cos\alpha < r_t / R_w$, and analytical area weight $R_w (r_t - R_w \cos\alpha)\,\Delta\phi\,\Delta\alpha$), with every re-entrant surface point trimmed against ALL other clustered probes (by unique probe index, including opposite-side mirror twins) and ALL non-incident exposed toroidal arcs via closed-form analytical point-to-arc distance.
2. **Pure 2-Solvent QM-SCRF Immiscibility:** Evaluates `H₂O` (`6-31+G(d,p)`) and chair `C₆H₁₂` (`6-31G(d,p)`) in water ($\Omega_{\text{SES}}, \varepsilon_w$) and oil ($K_{\text{SAS,oil}}, \varepsilon_{\text{oil}}$) with exact variational QM-SCRF (`living` & `frozen` arms), plus numeric verification of curved `CliffordCLR` across all 5 water and 5 oil radii.

### Block 2 — Smooth SES + Continuous-Density QM-SCRF Across All 24 Species
For all **24** molecules (`22` sealed Stage A + sealed `trans-NMA` + sealed `Ac-Pyr`, `living` and `frozen` arms), using each molecule's exact locked Stage A / A.5 basis (`6-31+G(d,p)` for `ASP, GLU`; `6-31G(d,p)` for the other 22):
- Nonpolar cavity (`W_cav_water`, `W_cav_oil`) and 2048-ray TT-vdW (`dG_vdW_water`, `dG_vdW_oil`) inherited identically from Stage A.3/A.4/A.5 (regression-anchored `< 1e-11` across all 22 Stage A species).
- Electrostatic solvation in BOTH water ($\Omega_{\text{SES}}(K_{\text{vdW}}, R_w), \varepsilon_w$) and oil ($K_{\text{SAS,oil}}, \varepsilon_{\text{oil}}$) evaluated at all three nested levels:
  1. `ESP_SES` (locked Stage A/A.5 ESP charges on SES / `K_SAS,oil`),
  2. `QM_rigid_SES` (exact continuous vacuum HF electron density potential $\boldsymbol{\Phi}_{\text{QM}}[\mathbf{P}_{\text{vac}}]$ on SES / `K_SAS,oil`),
  3. `QM_SCRF_SES` (**primary Stage A.6** — unified DIIS variational HF+IEF-PCM loop via untouched `LP096` `c_compute_1e` + `c_build_jk_direct` to commutator residual `< scf_tol`, storing $\boldsymbol{\Phi}_{\text{vac}}, \boldsymbol{\Phi}_{\text{sol}}, E_{\text{vac}}, E_{\text{vac}}[\mathbf{P}_{\text{sol}}], \Delta E_{\text{dist}}, G_{\text{RF}}$ for full standalone verification of every variational inequality!).
- Full `E(3)` + improper reflection check on all 24 living molecules for `ESP_SES` (`< 1e-11`) and on 6 representative living molecules across all chemical/charge/basis classes (`ALA, PHE, TRP, ASN, LYS, ASP`) for `QM_SCRF_SES` (`< 1e-8`), plus `194 vs 386` SES/oil mesh refinement (`max(|o2w|, |water|, |oil|)`) on all 24 living molecules.
- Composite scale `h_A6` (from primary `QM_SCRF_SES`, with peptide-context `PRO = Ac-Pyr − NMA`, plus `PRO_amine`, `PRO_amide`, `QM_rigid_SES`, and `ESP_SES` scales) and alkane transfer tension `γ_A6`.

### Block 3A — All-Atom Side-Chain Upgrade of Phase 5 Recognition & Breathing (`1VII, 1CRN, 1PGB`)
1. Zero-parameter covalent all-atom side-chain builder (`pack_allatom_sidechains`): builds all 20 canonical heavy-atom side chains (including exact closed `PRO` 5-membered pyrrolidine ring) directly onto backbone `(N, CA, C, O)` via 2-pass deterministic Gauss–Seidel steric clash minimization (`R_vdW` quartic overlap over all inter-residue pairs within `22 Å` CA–CA and all intra-residue covalent-graph `≥ 1-4` pairs, excluding only topological `1-2` and `1-3` bonded/angle pairs and `PRO CD–C_{i-1}`, using the exact same objective in candidate selection and total clash reporting) over symmetric canonical staggered `sp³`/planar wells (`SE(3)`-invariant, zero empirical rotamer probabilities, no crystal `SSBOND` peeking!).
2. Evaluates exact analytical all-atom side-chain exposed surface area $A_{\text{sc}}^{\text{AA}}[20]$ on all `144` decoys, `3` natives, and `75 × 3` breathing states (fixing each residue's base-state `bb0` rotamers across the inherited Phase 5 collective breathing perturbation — max Cartesian displacement `0.20 Å`, torsion cap `0.12 rad`, identical to Stages A–A.5 — so breathing measures pure smooth local virtual work with zero discontinuous rotamer jumps).
3. Compares **all-atom** vs **legacy single-sphere CB** burial across `baseline`, `replace_allatom_living` (`h_A6` at `γ_A6`), `replace_allatom_frozen` (expected null), `h_A6_allatom_at_gamma_eff_A3`, `h_A6_sphere_at_gamma_A6`, `h_A6_sphere_at_gamma_eff_A3`, `h_A6_qm_rigid_allatom_at_gamma_A6`, `h_A6_esp_ses_allatom_at_gamma_A6`, `h_A6_pro_amine_allatom_at_gamma_A6`, `h_A6_pro_amide_allatom_at_gamma_A6`, `h_A5_allatom_at_gamma_A5`, `h_A4_allatom_at_gamma_A5`, plus Stage A / A.2 / A.3 single-sphere anchors and 200-seed shuffled AA-weight nulls (`seeds 3201..3400`) for BOTH all-atom arms!

### Block 3B — Crystal & Backbone-Reconstructed All-Atom Burial Across 3 Panels (`3-PDB`, Repeat `10-PDB`, Strictly Blind Monomeric `10-PDB`)
Evaluates `h_A6` (`QM_SCRF`), `h_A6_qm_rigid`, `h_A6_esp_ses`, `h_A6_pro_amine`, `h_A6_pro_amide`, `h_A5`, `h_A4`, `h_A3`, `h_A2`, and `h_A` with pooled Spearman, size-residualized partial Spearman, per-PDB correlations, and 200-seed AA-weight permutation nulls (`seeds 3201..3400`) across all three modes (`crystal_all_atom`, `rebuilt_all_atom`, `single_sphere`) AND rebuilt-vs-crystal burial fidelity on:
1. `panel_3pdb` (`1LE1, 1L2Y, 1FSD`; `54` non-GLY, repeat),
2. `panel_10pdb_a5` (Stage A.5 `10-PDB` panel; `698` non-GLY, repeat),
3. `panel_10pdb_blind_a6` (**strictly blind** `pdb_stageA6_blind10_v1/`; `858` non-GLY, 10/10 monomeric, 10/10 `REMARK 465 = 0`).

## 4. Pre-Registered Acceptance Gates (Strict Code = Protocol Parity)

| Gate | Pass Condition |
|---|---|
| **F1** | Single-sphere SES (`N_pts = 194` Fibonacci Born; `16 × 12` axisymmetric GL Onsager/Kirkwood) reproduces exact Born, Onsager dipole, and 60-term Kirkwood eccentric ion within `< 2.0%` at BOTH `ε_oil` and `ε_w` (`min_eig_S > 0.01`, `μ ∈ [-0.55, +0.55]`); 2-solvent QM-SCRF immiscibility gives `ΔG_o2w(H₂O) < -2.0`, `ΔG_o2w(C₆H₁₂) > +3.0 kcal/mol`, `G_SCRF_w(H₂O) ≤ G_rigid_w(H₂O) ≤ 0`, `G_SCRF_w(H₂O) ≤ G_SCRF_o(H₂O) ≤ 0`, `G_SCRF_w(C₆H₁₂) ≤ 0`, `G_SCRF_o(C₆H₁₂) ≤ 0`; living curved `CliffordCLR <` frozen across all `5/5` water and `5/5` oil radii. |
| **F2** | Across ALL **24** molecules (`22` Stage A + `NMA` + `Ac-Pyr`, living arm): smooth water SES `min_eig_S > 0.01`, oil `min_eig_S > 1e-4`, **raw unclipped `μ ∈ [-0.55, +0.55]` on ALL 24/24 molecules in BOTH water SES and oil** (including legacy `PRO` amine!), water SES Stokes closure `< 0.05`; vacuum/water/oil SCF all converged, `dE_dist_water ≥ -1e-7`, `dE_dist_oil ≥ -1e-7`, `G_SCRF_water ≤ G_QM_rigid_water + 1e-7` and `G_QM_rigid_water ≤ 1e-7`, `G_SCRF_oil ≤ G_QM_rigid_oil + 1e-7` and `G_QM_rigid_oil ≤ 1e-7`, `G_SCRF_water ≤ G_SCRF_oil + 1e-7`, `G_ESP_SES_water ≤ G_ESP_SES_oil + 1e-7` and `G_ESP_SES_oil ≤ 1e-7`; `χ_vdW == 1`, `stokes_closure_norm < 1e-12`, `W_cav > 0`, `dG_vdW < 0`; full `E(3)` + reflection error `< 1e-11` on `ESP_SES` (all 24) and `< 1e-8` on `QM_SCRF` (`ALA, PHE, TRP, ASN, LYS, ASP`); `194 vs 386` `ESP_SES` max leg/net mesh error `< 0.25 kcal/mol` on all 14 RW1988 neutrals and `< 0.60 kcal/mol` across all 24 species; `0 < γ_A6 < γ_CP`. |
| **F3** | On repeat RW1988 (`N = 14`, asymptotic SciPy Spearman $p$): `ρ_s ≥ 0.88`, `p < 1e-3`, beats `|ρ(SASA_tot)|`, `MAE < 2.0 kcal/mol`, `|mean(Pred − Exp)| < 1.5 kcal/mol`, `8/8` hydrophobic positive (`h_A6 > 0`), `5/5` hydrophilic negative (`h_A6 == 0.0`); `4/4` physiological ions `< -20.0 kcal/mol` and `< min_neutral` (`h_A6 == 0.0`); peptide-context proline `h_A6(PRO) < h_A4(PRO)` and `< h_A6_pro_amine(PRO)`. |
| **F4** | **F4a (Upgraded All-Atom Phase 5 Panel `1VII, 1CRN, 1PGB`):** BOTH `replace_allatom_living` (`h_A6` at `γ_A6`) and `h_A6_allatom_at_gamma_eff_A3` achieve `≥ 58/72` static wins, `0/48` decoys below native per target, integer superiority vs 200-seed shuffle mean, plus `ΔP_R(ext) > +0.5` and `P_R(ext) > P_R(cmp)` at `γ_eff^A3`. **F4b (Rebuilt-All-Atom Validator & Repeat 10-PDB Panel, `698` non-GLY):** `ρ(b_rebuilt, b_crystal) ≥ 0.85` and `> ρ(b_sphere, b_crystal)`; `ρ(h_A6, b_crystal) ≥ 0.45`, 200-seed perm `p ≤ 0.01`, `ρ_partial ≥ 0.35`, `> ρ(h_A6, b_sphere)`, `min_pdb > 0.20`. **F4c (Strictly Blind 10-Protein Monomeric Globular Panel, `858` non-GLY):** `ρ(h_A6, b_crystal) ≥ 0.45`, 200-seed perm `p ≤ 0.01`, `ρ_partial ≥ 0.35`, `> ρ(h_A6, b_sphere)`, `> ρ(h_A3, b_crystal)`, `ρ(h_A6, b_rebuilt) > ρ(h_A6, b_sphere)`, `ρ(b_rebuilt, b_crystal) ≥ 0.85`, and `min_pdb ρ > 0.20` across all `10/10` blind proteins. Overall **F4 = `F4a ∧ F4b ∧ F4c`**. |
| **F5** | `Tools/SmoothDielectricAllAtomBridge.lean` compiles cleanly (`-DwarningAsError=true`, `35/35` pure axioms, `0 sorryAx`); `Tools/test_smooth_dielectric_allatom.py` 100% PASS; standalone zero-physics-import `Tools/check_smooth_dielectric_allatom.py` independently verifies all 40 upstream pins, all manifested files on disk, Stage A/A.2/A.3/A.4/A.5 deterministic nonpolar/burial/Phase-5 anchors (`< 1e-11`) and re-solved LP096 vacuum HF energy anchors (`< 1e-8 Ha`), independent SES morphological-closing & divergence-theorem volume bounds (`V_vdW ≤ V_SES ≤ V_SAS`), `Q_rf`, variational `QM-SCRF` energy identities from stored `Φ_vac`/`Φ_sol`, RW1988 nested ablations, all `144 + 3 + 75×3` all-atom side-chain packings & areas + shuffled static/breathing summaries, all 23 crystal/rebuilt/sphere PDB burials (`1,610` non-GLY) + rebuilt-vs-crystal fidelity MAE/Spearman + all 10 scales × 200 permutations, and Gates F1–F4 at `< 1e-11`; clean locked Git commit + bit-exact sequential Run 1 vs Run 2 (`diff -qr` exit `0`). |

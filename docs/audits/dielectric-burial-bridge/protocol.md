---
doc_id: foundation-dielectric-burial-bridge-protocol-001
version: 1.1.1
last_updated: 2026-12-25
status: preregistered
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-oil-water-transfer-results-001
    relationship: follows
  - doc_id: foundation-hydration-zero-point-results-001
    relationship: extends
  - doc_id: foundation-amino-chemistry-results-001
    relationship: extends
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [IEF-PCM, Neumann-Poincare, boundary-element, electrostatics, proline, N-acetylpyrrolidine, NMA, all-atom-burial, CliffordCLR, globular-proteins, stageA5]
last_sync: 2026-12-25
sync_notes: Pre-unblinding v1.1.1 operational alignment matching Ac-Pyr's optimization level to Stage A Block 4's exact amino-acid level (HF/6-31G BFGS opt -> HF/6-31G(d,p) SP + ChElPG-Fibonacci ESP; zero data unblinded prior to update) plus Fable R2 P2 wording cleanups.
---

# Rung 31 Stage A.5 — Zero-Parameter Symmetrized IEF-PCM Dielectric, Peptide-Context Proline & All-Atom Core Burial Protocol (v1.1.1)

## 1. Objective & Physical Hypothesis

Sealed Stage A.4 (`docs/audits/oil-water-transfer/`, commit `29f9af3f70744ffbacd772255d6c9b9c3b5dfc42`)
passed Gates D1, D3 (`ρ_s = 0.9813`, `p = 5.93 × 10⁻¹⁰`, `MAE = 1.195 kcal/mol` on blind Radzicka &
Wolfenden 1988), D4a (`58/72` repeat-panel score recovery), and D5, while honestly failing two gates:
1. **Gate D2 failed** solely because Still's heuristic Generalized Born pairwise kernel `1/f_GB`
   is not positive semidefinite when inflated nonpolar oil Born radii exceed bond lengths, causing
   small unphysical positive electrostatic energies (`+0.0016` to `+0.0110 kcal/mol`) on the four
   alkanes (`ALA, VAL, ILE, LEU`) and the neutral proline analogue (`PRO`, N-methylpyrrolidine).
2. **Gate D4b failed** on the hydration-disjoint 3-PDB panel (`1LE1, 1L2Y, 1FSD`; pooled `ρ = 0.3331 < 0.35`,
   `1LE1 ρ = -0.1793 < 0`), where two concrete modeling limitations were identified:
   - Proline's Stage A analogue (`N-methylpyrrolidine`, `C₅H₁₁N`, 6 heavy atoms) double-counted
     three backbone heavy atoms (`N`, `C_α`, and an extra `N–CH₃`) without proline's fused peptide
     amide carbonyl, making `PRO` nearly as oil-preferring (`h_A4 = 0.923`) as `LEU` (`1.000`).
   - Single-sphere virtual `CB` side-chain burial discarded real multi-atom side-chain geometry
     (flat aromatic indole rings on `1LE1`, branched aliphatic cores on `1L2Y`).

**Stage A.5 hypothesis:** Introducing three strictly zero-parameter physical upgrades — built solely
from pure potential theory, exact geometry, and our already-sealed Stage A/A.3/A.4 atomic, quantum,
and bulk-solvent libraries (zero continuous fitted parameters, zero neural networks, zero new
empirical lookup tables, zero protein tuning) — and formally certifying their governing inequalities
in Lean 4 (`Tools/DielectricBurialBridge.lean`) will:
1. **Eliminate the Still-GB non-PSD failure unconditionally:** Replace Still's heuristic GB in BOTH
   water ($\varepsilon_w = 72.44$, $K_{\text{vdW}}$) and cyclohexane ($\varepsilon_{\text{oil}} = 1.9685$,
   $K_{\text{SAS,oil}}$) with an exact **symmetrized Gaussian-boundary IEF-PCM Poisson solver** whose
   single-layer self-width is fixed analytically from the curvature-independent spherical-cap Coulomb
   integral $c_{\text{self}} = \sqrt{4\pi}$ (proved in Lean 4) and whose Neumann–Poincaré operator
   recovers exact Born ($l=0$), exact Onsager dipole ($l=1$), and exact Kirkwood multipole ($l$)
   response while guaranteeing $G_{\text{elec}}^{\text{IEF}} \le 0$ unconditionally for every molecule.
2. **Place proline in its real peptide amide context without double-counting backbone atoms:**
   Compute ab initio `HF/6-31G` geometry & `HF/6-31G(d,p)` `ChElPG-Fibonacci ESP` charges for **N-acetylpyrrolidine**
   (`Ac-Pyr`, `C₆H₁₁NO`, 19 atoms) using our locked Stage A Block 4 `LP096` C99 quantum engine (identical level to all 22 sealed Stage A amino-acid analogs), paired with
   sealed Stage A **trans-N-methylacetamide** (`NMA`, `C₃H₇NO`, 12 atoms, `block3_peptide.json`),
   defining proline's exact peptide-context transfer energy:
   $$\Delta G_{\text{oil}\to\text{water}}^{\text{A5}}(\text{PRO})
     = \Delta G_{\text{oil}\to\text{water}}(\text{Ac-Pyr}) - \Delta G_{\text{oil}\to\text{water}}(\text{NMA}).$$
3. **Measure exact analytical all-atom self-referenced side-chain burial ($b_r^{\text{all-atom}} \in [0, 1]$):**
   Directly test all-atom vs single-sphere burial on `1LE1, 1L2Y, 1FSD` AND evaluate strictly blind
   on a freshly pinned **10-protein single-coordinate-chain, ligand-free globular PDB domain panel**
   (`698` modeled non-GLY side chains spanning All-$\alpha$, All-$\beta$, and $\alpha+\beta/\alpha/\beta$
   architectures; `7` X-ray crystal structures + `2` single-model NMR structures `[1BTA, 1TIT]` + `1`
   29-model NMR Model 1 structure `[2ABD]`; `8` biologically monomeric per `REMARK 350` and `2`
   single-chain asymmetric-unit crystal domains annotated oligomeric in `REMARK 350` — `1RIS`
   tetrameric, `2CI2` hexameric).

> **Explicit Scope, Zero-Parameter Hygiene & Pre-Registered Disclosures:**
> 1. **Zero-table & zero-fitting scope:** Zero continuous fitted parameters and zero empirical lookup
>    tables apply strictly to the newly derived Stage A.5 IEF-PCM electrostatics, peptide-context
>    proline cycle, and all-atom self-referenced burial bridge. Neither bulk water (Stage A.3) nor
>    bulk cyclohexane (Stage A.4) is refitted or altered; the locked Phase 5 protein background
>    (`bend_model.py`, `hydration_model.cpp`) remains untouched.
> 2. **Formal proof scope (`Tools/DielectricBurialBridge.lean`):** The 32 Lean 4 theorems formally
>    prove: the exact spherical-cap Coulomb antiderivative derivative, algebraic cap-average identity,
>    and Gaussian self-width matching ($c_{\text{self}} = \sqrt{4\pi}$); the analytical Neumann–Poincaré
>    and Kirkwood ($l=0, 1, \dots$) spectral inequalities conditional on sphere eigenvalues; unconditional
>    non-positivity of the discretized clipped IEF-PCM energy; single-cavity dielectric antitonicity;
>    the exact tetrahedral Still-GB positive-energy methane counterexample; and the conditional
>    $[0, 1]$ monotonicity bounds for all-atom burial. Finite-mesh single-layer SPD, raw operator
>    eigenvalue bounds, and two-cavity water $\le$ oil electrostatic ordering ($K_{\text{vdW}}$ vs
>    $K_{\text{SAS,oil}}$) are empirical numerical gates verified directly by Gates E1–E2.
> 3. **Blindness, panel conventions & repeat-panel disclosures:**
>    - **Strictly blind (never evaluated prior to locked confirmatory run):** the 10-protein
>      single-coordinate-chain globular panel (`1BTA, 1ENH, 1MJC, 1R69, 1RIS, 1SHG, 1TIT, 1UBQ, 2ABD, 2CI2`;
>      `745` modeled residues / `698` non-GLY, inspected strictly for structural metadata/completeness
>      and zero ligands — modeled residues have 0 missing standard heavy atoms, while `REMARK 465`
>      documents unmodeled terminal residues on `1R69` (6), `1RIS` (4), `1SHG` (5), `1TIT` (9),
>      and `2CI2` (18); `1RIS` and `2CI2` are retained unchanged as single-chain asymmetric-unit
>      domains with their `REMARK 350` oligomeric crystal annotations explicitly disclosed), the
>      all-atom burial intervention on `1LE1, 1L2Y, 1FSD` (`54` non-GLY; `1LE1`'s C-terminal
>      `HETATM NH2` cap is excluded by the `ATOM`-only parser), the `Ac-Pyr` ab initio calculation
>      and peptide-context proline transfer energy, and all IEF-PCM amino-acid/protein outputs.
>    - **Repeat panels (previously unblinded in Stages A–A.4):** Radzicka & Wolfenden (1988)
>      Table II, column a (`N = 14`, unblinded in Stage A.4; 310 K model vs 298 K pH 7 ref; its
>      SciPy Spearman $p$-value is asymptotic for small $N=14$), Block 3A locked repeat proteins
>      (`1VII, 1CRN, 1PGB`), and the 3-PDB hydration-disjoint panel (`1LE1, 1L2Y, 1FSD`, previously
>      unblinded under single-sphere burial in Stage A.4).
>    - **Off-panel design visibility:** Only synthetic mathematical spheres (Born, Onsager, Kirkwood)
>      and synthetic 4–5 atom toy charge configurations were evaluated while verifying the IEF-PCM
>      algorithm prior to lock.
> 4. **Proline ablation controls & causality disclosure:** Alongside primary peptide-context `PRO`
>    (`Ac-Pyr − NMA`), we explicitly record and compare BOTH `PRO_amine` (Stage A `N-methylpyrrolidine`,
>    same-solver IEF-PCM control isolating peptide-context subtraction alone, noting that `Ac-Pyr − NMA`
>    cancels molecule-level cavity zero-point constants retained by absolute single-molecule analogs)
>    and `PRO_amide_intact` (intact `Ac-Pyr` unit) on Blocks 3A and 3B.
> 5. **Living-vs-frozen disclosures:** Block 1 numerically verifies living curved-interface
>    `CliffordCLR` (`dF_living < dF_frozen_bulk`) across all 5 water radii (`3.5..10.0 Å`) and all
>    5 oil radii (`3.5..16.0 Å`) directly from pinned energy rows. In Blocks 2–3, the bulk-anchored
>    cavity and atomic-radius differences between Stage A `living` and `frozen` remain `~1e-9`, so
>    `replace_burial_frozen` is a pre-registered expected null control and no living-vs-frozen
>    protein-transfer advantage claim will be drawn from Stage A.5.

## 2. Immutable Pinned Upstream Inputs (29 Read-Only Files)

Every run verifies exact SHA-256 digests on disk before computing anything:
- **Stage A sealed chemistry & quantum basis (`docs/audits/amino-chemistry/`, `experiments/lattice_physics/`):**
  - `experiments/lattice_physics/exp_lp096_living_covalent_bonding_and_cgc.py` (`415a1b2edd8177bc55fdf979d42cb65455288d687e439284be8538b9b5fd9c17`, C99 kernel SHA `efe7cba95bc70d6ef77d1b8989750fcb6140a18e65ac8b53536bee196198b8dc`)
  - `docs/audits/amino-chemistry/block1_atoms.json` (`7e77e6165660ba1600f8510f43f29b8e934f3f8d2b06680e23d10e4941daa9e6`)
  - `docs/audits/amino-chemistry/block2_water.json` (`ca36e5cab71157f61d5d9cf2a99e5a86fc4ccd47bb6d0de3c889c8476241c74f`)
  - `docs/audits/amino-chemistry/block3_peptide.json` (`c24ff9d58d83c14390170ceacc4e50d9d49572afa56dd8f4c1918f3b057ca70e`)
  - `docs/audits/amino-chemistry/block4_amino_acids.json` (`c7624da22fd827a7a47f52dafa3145eea4027ea8995fc66332fe17e82a22c223`)
  - `docs/audits/amino-chemistry/source.json` (`f195e7b3cbb6be573a77e5dca25acf17baebddcbc214a540726882dbfafdaef9`)
  - `experiments/lattice_physics/data/bse_pople_bio_v1.json` (`2ca943393cefaba1fc21f3f7fc86932803439448539f6ae7876340a6c41408f4`)
- **Stage A.2, A.3 & A.4 sealed hydration/oil libraries:**
  - `docs/audits/whole-shell-hydration/block2_whole_shell_aa.json` (`b3748321f2c09e9ef43fde4f85f1630256cb8c511e41df2d887391014da91103`)
  - `docs/audits/hydration-zero-point/block1_water_rspt.json` (`283d7cbed7415f4517caec446c7dc148b8dfab12f93065c374810614a6681c92`)
  - `docs/audits/hydration-zero-point/block2_hydration_zero_point.json` (`fc4bc7ff733501cdabdf3e9811987f94c90ccdf9c1c84bd22efe91d53b24f89e`)
  - `docs/audits/oil-water-transfer/block1_oil_eos.json` (`1f225958a0beaca5532ebdd66d5e1eb11451547124b79bbaf3502a66ffd2f486`)
  - `docs/audits/oil-water-transfer/block2_oil_water_aa.json` (`706ea4aa4dec5b96094106eee320d1024298a63b3b3f1f0cb14876418fd09ab7`)
- **Locked Phase 5 repeat benchmark (`docs/audits/hydration-shell/`, Block 3A):**
  - `inputs.json.gz` (`6414b94d124a0ced35d89e5d8462085616ce7e636346044e8aa35e522bb3bf08`)
  - `labels.json.gz` (`4ef3dac545f43028c4786f63e62a6db78e5d56e0fbc630488d013d77f8895c61`)
  - `graded.json.gz` (`1c1ce2a155d5689a5754596e4b3e71887baef4bdc5ad5fd9924d60b4f486e162`)
  - `native_trajectories.json.gz` (`57b3efb264129eabbc70a4450660b98a223a086b3c0d7d404555ebfeba4af1a1`)
- **Hydration-disjoint 3-PDB geometry-intervention panel (`experiments/lattice_physics/data/pdb_rung30_v1/`, Block 3B Part 1):**
  - `pdb_00001le1.pdb.gz` (`0ccbb4ba35fcb21cfcd072ef70ba660cb4c2161f7b2d33721cd6de06a8cb7686`)
  - `pdb_00001l2y.pdb.gz` (`7659989e3e743ef49db866b95b2178033997a065d5657d0e8f848e93ca583308`)
  - `pdb_00001fsd.pdb.gz` (`cb7f4031dad807f7d0276fcb5dbedee4cb93ec7b9ff9b2db410ab4b33a62fdb5`)
- **Strictly blind 10-protein single-coordinate-chain ligand-free globular panel (`experiments/lattice_physics/data/pdb_stageA5_globular_v1/`, Block 3B Part 2 — 745 modeled residues / 698 non-GLY):**
  - `pdb_00001bta.pdb.gz` (`7e74503c9c2787f0c9b1a5a32de1b6c8418804f9c73df1e6cbc63ce2bfab1f11`) — Barstar, $\alpha/\beta$, 89 res / 84 non-GLY (NMR single model; monomeric)
  - `pdb_00001enh.pdb.gz` (`14dfb3a25a70ee83e4d03abc3f011e5c44775865bc554f67b98378e58360d9d6`) — Engrailed homeodomain, all-$\alpha$, 54 res / 53 non-GLY (X-ray; monomeric)
  - `pdb_00001mjc.pdb.gz` (`44e3b85215e98ef340654a62f9ec40ccaa04ce7950290099188494a80d92503f`) — CspA, all-$\beta$, 69 res / 59 non-GLY (X-ray; monomeric)
  - `pdb_00001r69.pdb.gz` (`99a6849c9f5f9a8d59799496a539d2d03ef4729721b8d6fc33d96b76922fdab1`) — 434 repressor, all-$\alpha$, 63 res / 58 non-GLY (X-ray; monomeric; 6 unmodeled terminal residues in `REMARK 465`)
  - `pdb_00001ris.pdb.gz` (`d3d32e651ceed8335ed1e394b6b06d7ee3be2a08dcd5bc013910fee4c20b8dfd`) — Ribosomal S6, $\alpha+\beta$, 97 res / 94 non-GLY (X-ray; single asymmetric-unit chain, `REMARK 350` tetrameric; 4 unmodeled terminal residues)
  - `pdb_00001shg.pdb.gz` (`45e2962288e4e0e114162a07adb238e2370f2991fa5ebeee3fe799a617dc6636`) — $\alpha$-spectrin SH3, all-$\beta$, 57 res / 55 non-GLY (X-ray; monomeric; 5 unmodeled terminal residues)
  - `pdb_00001tit.pdb.gz` (`21123bae8c0d663aa8892085a99652ad7ed1d875879a724736875e237d9bc353`) — Titin I27, all-$\beta$, 89 res / 82 non-GLY (NMR single model; monomeric; 9 unmodeled terminal residues)
  - `pdb_00001ubq.pdb.gz` (`7237647385310e80f89d8291a04eba7c5db91d799503220314a16fbe7e9151c9`) — Ubiquitin, $\alpha/\beta$, 76 res / 70 non-GLY (X-ray; monomeric)
  - `pdb_00002abd.pdb.gz` (`f7af3b1b266a4e1a3a3b36951e5d0ef9d0b05852afbc543955fc220986567961`) — ACBP, all-$\alpha$, 86 res / 81 non-GLY (NMR Model 1 of 29; monomeric)
  - `pdb_00002ci2.pdb.gz` (`95a4ee315c1405a600c6773377956e80d3fbc0b6fe9c109cb434ea51b1553e17`) — CI2, $\alpha+\beta$, 65 res / 62 non-GLY (X-ray, Chain I; single asymmetric-unit chain, `REMARK 350` hexameric; 18 unmodeled terminal residues)

## 3. Four Computational Blocks

### Block 1 — Exact Symmetrized IEF-PCM Sphere Benchmarks, Bulk Solvents & Living Curved `CliffordCLR`
1. **Zero-Parameter Symmetrized Gaussian-Boundary IEF-PCM Solver:**
   On any dielectric boundary $\Gamma = \partial\bigcup_i B(\mathbf{c}_i, R_i)$ with $E(3)$-equivariant
   intrinsic-frame exposed boundary points $\{(\mathbf{s}_a, \mathbf{n}_a, w_a)\}_{a=1}^M$
   ($N_{\text{pts}} = 194$ mirror-symmetric Fibonacci points per atom for centered single-sphere
   monopoles and non-collinear multi-atom molecules; $16 \times 12 = 192$ axisymmetric Gauss–Legendre
   points aligned to the exact charge-scatter principal axis for axisymmetric single-sphere charge
   clouds [Onsager dipole, Kirkwood eccentric ion] and collinear multi-atom molecules; strict
   exclusion threshold $\|\mathbf{s}_a - \mathbf{c}_j\|^2 > R_j^2 (1 + 10^{-12})$):
   - Exact spherical-cap Coulomb self-potential $S_{aa} = \sqrt{4\pi / w_a}$ fixes Gaussian width
     $\zeta_a = \pi\sqrt{2 / w_a}$ analytically (zero empirical constant, proved in `DielectricBurialBridge.lean`).
   - Strictly SPD single-layer matrix $S_{ab} = \operatorname{erf}(\zeta_{ab} r_{ab}) / r_{ab}$
     ($a \ne b$), $\zeta_{ab} = \zeta_a \zeta_b / \sqrt{\zeta_a^2 + \zeta_b^2}$.
   - Outward-normal double-layer matrix $D_{ab} = \frac{w_b}{4\pi}\frac{(\mathbf{s}_b - \mathbf{s}_a)\cdot\mathbf{n}_b}{r_{ab}^3}[\operatorname{erf}(\zeta_{ab} r_{ab}) - \frac{2}{\sqrt{\pi}}\zeta_{ab} r_{ab} e^{-(\zeta_{ab} r_{ab})^2}]$
     with exact Gauss solid-angle row sum $D_{aa} = \frac{1}{2} - \sum_{b \ne a} D_{ab}$.
   - Symmetrized Neumann–Poincaré operator $K_{\text{sym}} = \frac{1}{2}(S^{-1/2} D S^{1/2} + S^{1/2} D^\top S^{-1/2}) = V \operatorname{diag}(\mu) V^\top$,
     spectral clamping $\tilde{\mu}_k = \operatorname{clip}(\mu_k, -\tfrac{1}{2}, +\tfrac{1}{2})$,
     and exact reaction-field energy:
     $$G_{\text{elec}}^{\text{IEF}}(\varepsilon)
       = -\frac{C_{\text{Coul}}}{2}\sum_{k=1}^M \frac{\frac{1}{2} + \tilde{\mu}_k}{\lambda(\varepsilon) + \tilde{\mu}_k}\,\big(V^\top S^{-1/2} \boldsymbol{\Phi}\big)_k^2 \le 0,
       \qquad \lambda(\varepsilon) = \frac{\varepsilon + 1}{2(\varepsilon - 1)}.$$
2. **Analytical Sphere Verification (Both $\varepsilon_{\text{oil}}$ and $\varepsilon_w$):**
   Verifies single-sphere Born ion ($l=0$), Onsager dipole ($l=1$, $d = 0.05\;\text{Å}$), and
   60-term Kirkwood eccentric ion ($a = R/2$) against exact closed-form analytical series.
3. **Pure 2-Solvent Immiscibility (`H₂O`, `C₆H₁₂`) & Living Curved `CliffordCLR`:**
   Evaluates `H₂O` (sealed Stage A ESP geometry/charges) and nonpolar chair `C₆H₁₂` (`q = 0`, matching Stage A.4)
   in sealed Stage A.3 water and Stage A.4 oil using exact IEF-PCM electrostatics; verifies
   living-vs-frozen curved `CliffordCLR` across all 5 water radii and all 5 oil radii.

### Block 2 — Exact IEF-PCM Oil→Water Transfer Across All 24 Species (22 Stage A + `NMA` + `Ac-Pyr`)
1. **Ab Initio Peptide-Context Proline (`Ac-Pyr`):**
   Constructs idealized trans **N-acetylpyrrolidine** (`CH₃–C(=O)–N(CH₂)₄`, 19 atoms) and runs the
   exact locked Stage A Block 4 `LP096` quantum pipeline (`HF/6-31G` BFGS opt to `gmax < 5e-5 Ha/bohr`,
   `grms < 2e-5 Ha/bohr` → `HF/6-31G(d,p)` single-point SCF `tol = 1e-10` with canonical density
   rebuild residual `scf_err < 1e-9` → `ChElPG-Fibonacci ESP` charges; full `6-31G` gradient vector
   and `6-31G(d,p)` SCF residual stored for independent verification — identical level of theory to
   all 22 sealed Stage A amino-acid analogs in `block4_amino_acids.json`), paired with sealed Stage A
   `trans-NMA` (`docs/audits/amino-chemistry/block3_peptide.json`).
2. **Exact Solvation in Both Solvents (`living` and `frozen` arms):**
   For all 24 molecules (`22` sealed Stage A species + `NMA` + `Ac-Pyr`), combines:
   - Exact Minkowski + RSPT cavity work $W_{\text{cav}}^{\text{water}}$ (Stage A.3) & $W_{\text{cav}}^{\text{oil}}$ (Stage A.4),
   - Exact force-balanced full-$E(3)$ ray-interval TT dispersion + Pauli repulsion $\Delta G_{\text{vdW}}^{\text{water}}$ & $\Delta G_{\text{vdW}}^{\text{oil}}$ (`N_rays = 2048`),
   - Exact symmetrized IEF-PCM electrostatics $G_{\text{elec}}^{\text{IEF,water}}(K_{\text{vdW}}, \varepsilon_w)$ and $G_{\text{elec}}^{\text{IEF,oil}}(K_{\text{SAS,oil}}, \varepsilon_{\text{oil}})$ (`N_pts = 194`, plus full `E(3)` check and `N_pts = 386` convergence audit on all 24 living molecules!).
3. **Composite Scale `h_A5` & Transfer Tension `γ_oil→water^A5`:**
   - All non-PRO species use $\Delta G_{\text{oil}\to\text{water}}^{\text{A5}}(M) = \Delta G_{\text{vap}\to\text{water}}^{\text{A5}}(M) - \Delta G_{\text{vap}\to\text{oil}}^{\text{A5}}(M)$.
   - Primary `PRO` uses exact peptide-context $\Delta G_{\text{oil}\to\text{water}}^{\text{A5}}(\text{PRO}) = \Delta G_{\text{oil}\to\text{water}}^{\text{A5}}(\text{Ac-Pyr}) - \Delta G_{\text{oil}\to\text{water}}^{\text{A5}}(\text{NMA})$; ablations `PRO_amine` (`N-methylpyrrolidine`) and `PRO_amide_intact` (`Ac-Pyr`) are recorded alongside.
   - Normalized core weights $h_{\text{A5}}(\text{Xaa}) = 0$ for `GLY`, else $\max(0, \Delta G_{\text{oil}\to\text{water}}^{\text{A5}}(\text{Xaa})) / \max_{u \in \text{N14}} \Delta G_{\text{oil}\to\text{water}}^{\text{A5}}(u)$; $\gamma_{\text{oil}\to\text{water}}^{\text{A5}}$ = mean over `{ALA, VAL, LEU, ILE}` of $\Delta G_{\text{oil}\to\text{water}}^{\text{A5}}(a) / A_{\text{SAS}}^{\text{water}}(a)$.
   - Evaluated against repeat RW1988 Table II col a (`N = 14`) and 4 physiological ions.

### Block 3A — Locked Repeat Protein Panel (`1VII`, `1CRN`, `1PGB`)
Evaluates 14 named arms + 200-seed shuffled nulls (`seeds 3201..3400`) at BOTH $\gamma_{\text{oil}\to\text{water}}^{\text{A5}}$ and $\gamma_{\text{eff}}^{\text{A3}}$:
`baseline`, `replace_burial_living` (`h_A5` at `γ_A5`), `replace_burial_frozen` (expected null),
`h_A5_pro_amine_at_gamma_A5`, `h_A5_pro_amide_at_gamma_A5`, `h_A4_at_gamma_A5`, `h_A3_at_gamma_A5`,
`h_A5_at_gamma_eff_A3`, `h_A5_pro_amine_at_gamma_eff_A3`, `h_A5_pro_amide_at_gamma_eff_A3`,
`h_A4_at_gamma_eff_A3`, `stageA3_h_at_gamma_eff_A3` (Stage A.3 anchor), `stageA2_h_at_gamma_eff_A3`
(Stage A.2 anchor), and `stageA_unbalanced_reference` (Stage A anchor).

### Block 3B — Direct All-Atom vs. Single-Sphere Burial (`1LE1, 1L2Y, 1FSD`) & Strictly Blind 10-Protein Globular Panel (`698` Non-GLY)
For every non-GLY residue $r$ in every pinned PDB (Model 1, single chain, altloc `""/"A"`, all standard heavy atoms `C, N, O, S` with sealed Stage A living radii $R_{\text{vdW},a} + R_w$, excluding hydrogens and `OXT`):
1. **Exact analytical all-atom self-referenced fractional burial** (zero empirical max-ASA lookup table, exact $E(3)$-invariant, conditionally bounded in $[0, 1]$ per Lean 4 theorem `allAtomBurial_mem_Icc`):
   $$A_{\text{sc}}^{\text{folded}}(r) = \sum_{a \in \text{SC}(r)} (R_{\text{vdW},a} + R_w)^2\,\Omega_a^{\text{folded}}, \qquad
     A_{\text{sc}}^{\text{self}}(r) = \sum_{a \in \text{SC}(r)} (R_{\text{vdW},a} + R_w)^2\,\Omega_a^{\text{self}(r)},$$
   $$b_r^{\text{all-atom}} = 1 - \frac{A_{\text{sc}}^{\text{folded}}(r)}{A_{\text{sc}}^{\text{self}}(r)} \in [0, 1],$$
   where $\Omega_a^{\text{folded}}$ uses all heavy atoms of the folded chain and $\Omega_a^{\text{self}(r)}$ uses only residue $r$'s own heavy atoms (`N, CA, C, O` + `SC(r)`).
2. **Paired single-sphere `CB` burial** $b_r^{\text{sphere}} = 1 - \Omega_{\text{CB}}(r)/(4\pi)$ (identical to Stage A.4) computed on the exact same residues for direct paired comparison.
3. Evaluated across all 7 scales (`h_A5`, `h_A5_pro_amine`, `h_A5_pro_amide`, `h_A4`, `h_A3`, `h_A2`, `h_A`) with pooled Spearman, size-residualized partial Spearman (controlling for $A_{\text{sc}}^{\text{self}}(r)$ on all-atom and $R_{\text{tip},r}$ on single-sphere), per-PDB correlations, and 200-seed AA-weight permutation nulls (`seeds 3201..3400`) separately on:
   - **Panel B1 (Geometry Intervention):** `1LE1, 1L2Y, 1FSD` (`54` non-GLY residues),
   - **Panel B2 (Strictly Blind Globular Panel):** `1BTA, 1ENH, 1MJC, 1R69, 1RIS, 1SHG, 1TIT, 1UBQ, 2ABD, 2CI2` (`698` non-GLY residues).

## 4. Pre-Registered Acceptance Gates (Strict Code = Protocol Parity)

| Gate | Pass Condition |
|---|---|
| **E1** | Single-sphere IEF-PCM (`N_pts = 194` Fibonacci for centered Born; `16 × 12 = 192` axisymmetric Gauss–Legendre aligned to charge axis for Onsager/Kirkwood) reproduces exact Born, Onsager dipole, and 60-term Kirkwood eccentric ion within `< 2.0%` at BOTH `ε_oil` and `ε_w` (`min_eig_S > 0.01`, unclipped `μ ∈ [-0.55, +0.55]`); 2-solvent immiscibility with IEF-PCM satisfies `ΔG_o2w(H₂O) < -2.0`, `ΔG_o2w(C₆H₁₂) > +3.0 kcal/mol`, `ΔG_elec^oil(H₂O) ≤ 0`, `ΔG_elec^water(H₂O) ≤ ΔG_elec^oil(H₂O)`; living curved `CliffordCLR` strictly `<` frozen-bulk across all 5 water radii (`3.5..10.0 Å`) and all 5 oil radii (`3.5..16.0 Å`). |
| **E2** | Across all **24** molecules (`22` sealed Stage A + `NMA` + `Ac-Pyr`, living arm): `dG_elec_water_IEF ≤ 0.0`, `dG_elec_oil_IEF ≤ 0.0`, `dG_elec_water_IEF ≤ dG_elec_oil_IEF + 1e-12`, `min_eig_S > 1e-4`, unclipped `μ ∈ [-0.60, +0.55]`, `χ_vdW == 1`, `stokes_closure_norm < 1e-12`, `W_cav > 0`, `dG_vdW < 0` in both solvents; full `E(3)` mixed error `< 1e-11` on `dG_elec_water_IEF` and `dG_elec_oil_IEF`; mesh refinement `194 vs 386` (taking `max(|ΔG_o2w diff|, |ΔG_elec_water diff|, |ΔG_elec_oil diff|)` to prevent leg cancellation) `< 0.15 kcal/mol` on all 14 RW1988 neutrals and `< 0.50 kcal/mol` across ALL **24** species (`22` sealed Stage A including `GLY, PRO, CSS, HIP, ASP, GLU, LYS, ARG` + `NMA` + `Ac-Pyr`); `Ac-Pyr` `6-31G` opt converged (`gmax_631G < 5e-5`) + `6-31G(d,p)` SP SCF converged (`scf_err < 1e-9`) + `\|∑q_esp\| < 1e-12`; `0 < γ_oil→water^A5 < γ_CP`. |
| **E3** | On RW1988 Table II col a (`N = 14`, repeat benchmark; asymptotic SciPy Spearman $p$): `ρ_s ≥ 0.88`, `p < 1e-3`, beats `\|ρ(SASA_tot)\|`, `MAE < 2.5 kcal/mol`, `\|mean(Pred − Exp)\| < 2.0 kcal/mol`, `8/8` hydrophobic neutrals `> 0` (`h_A5 > 0`), `5/5` strongly hydrophilic neutrals `< 0` (`h_A5 == 0.0`); all 4 physiological ions `< -20.0 kcal/mol` and `< min_neutral` (`h_A5 == 0.0`); peptide-context proline strictly less hydrophobic than `N-methylpyrrolidine` (`h_A5(PRO) < h_A4(PRO)`; same-solver `h_A5(PRO) < h_A5_pro_amine(PRO)` also recorded explicitly for causal attribution). |
| **E4** | **E4a (Locked Repeat Panel `1VII, 1CRN, 1PGB`):** BOTH `replace_burial_living` (`h_A5` at `γ_A5`) and `h_A5_at_gamma_eff_A3` achieve `≥ 58/72` wins, `0/48` below native per target, integer superiority vs 200-seed shuffle mean, plus `ΔP_R(ext) > +0.5` and `P_R(ext) > P_R(cmp)` at `γ_eff^A3`. **E4b (3-PDB All-Atom Geometry Intervention `1LE1, 1L2Y, 1FSD`, 54 non-GLY):** `ρ(h_A5, b_allatom) > 0.35`, 200-seed AA-shuffle `p ≤ 0.05`, `ρ(h_A5, b_allatom) > ρ(h_A5, b_sphere)`, and positive correlation on all 3 folds (`1FSD > 0`, `1L2Y > 0`, `1LE1 > 0`). **E4c (Strictly Blind 10-Protein Globular Panel, 698 non-GLY):** pooled `ρ(h_A5, b_allatom) ≥ 0.45`, 200-seed AA-shuffle `p ≤ 0.01`, size-residualized partial `ρ_partial ≥ 0.35`, `ρ(h_A5, b_allatom) > ρ(h_A5, b_sphere)`, `ρ(h_A5, b_allatom) > ρ(h_A3, b_allatom)`, and `min_pdb ρ > 0.20` across all 10 proteins. Overall **E4 = `E4a ∧ E4b ∧ E4c`**. |
| **E5** | `Tools/DielectricBurialBridge.lean` compiles with `-DwarningAsError=true` (`32/32` pure axiom lines, `0 sorryAx`); `Tools/test_dielectric_burial_bridge.py` 100% PASS (8/8 off-panel & blind-safe sealed-keypath tests, including rotated single-sphere Onsager/Kirkwood invariance and driver-vs-checker parity); standalone `Tools/check_dielectric_burial_bridge.py` independently verifies all 29 upstream pins, all manifested files on disk, Stage A/A.2/A.3/A.4 regression anchors (`< 1e-11`, including nonpolar `W_cav`/`dG_vdW` and 3-PDB `h_A4`), all Block 1–3B downstream quantities (recomputing all `75 × 2 × 3` breathing areas directly from perturbed backbones, all `7 × 200` Block 3B permutations, and verifying pinned-kernel `Ac-Pyr` gradient/connectivity/SCF-residual receipts & Phase 5 breathing energy components), and Gates E1–E4 at `< 1e-11`; clean locked Git commit + bit-exact sequential Run 1 vs Run 2 (`diff -qr` exit `0`). |

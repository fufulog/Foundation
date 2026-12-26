---
doc_id: foundation-signed-amphipathic-living-transfer-protocol-001
version: 1.0.1
last_updated: 2026-12-26
status: preregistered
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-smooth-dielectric-allatom-bridge-results-001
    relationship: follows
  - doc_id: foundation-dielectric-burial-bridge-results-001
    relationship: extends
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
keywords: [CliffordCLR, curved-interface, signed-transfer, per-atom-amphipathic, disulfide, CSS, QM-SCRF, SES, all-atom-burial, globular-proteins, stageA7]
last_sync: 2026-12-26
sync_notes: Revision v1.0.1 addressing all Round 1 pre-run audit findings from Astra and Fable prior to R2 verification and clean Git lock.
---

# Rung 31 Stage A.7 — Living Curved-Interface `CliffordCLR`, Signed Per-Atom Amphipathic Transfer & Disulfide Protein Bridge Protocol (v1.0.1)

## 1. Objective & Physical Hypotheses

Sealed Stage A.6 (`docs/audits/smooth-dielectric-allatom-bridge/`, sealed locally at `d03f050d508e2931fbeabb543b6b270a5b08309f`)
passed Gates F1, F2 (`24/24` smooth Connolly–Richards SES `μ ∈ [-0.1371, 0.5004]`), F3 (`ρ_s = 0.9945`,
`MAE = 0.746 kcal/mol`, `mean(Pred − Exp) = -0.039 kcal/mol` on RW1988 Neutral-14), F4b (rebuilt-vs-reference
fidelity `ρ = 0.9331`, repeat 10-PDB `+0.5262`), and F5, while leaving three explicit, untested physical
hypotheses from its narrow misses on `F4a` (`57/72` at `γ_eff^A3`, losing `1` pair on disulfide-rich `1CRN`)
and `F4c` (blind-10 reference `ρ = +0.4286 < 0.45`, `1HOE = +0.19997 < 0.20`, and `h_A6_qm_rigid` slightly
outscoring `h_A6_living`):

1. **Hypothesis 1 — Living Curved-Interface `CliffordCLR` Molecular Cavity Tension (`dK/dt ≠ 0` LIVE in Blocks 1, 2 & 3):**
   In Stages A.3–A.6, curved-interface `CliffordCLR` (`K̇_e = η [c_e R_G(K_e) − 2 K_e / r_e]`) was verified in
   Block 1 while Blocks 2–3 held water's cavity tension at the flat-wall limit `γ_CP`, yielding a near-zero
   `~2.3e-10` living-vs-frozen contrast in Blocks 2–3 and `+0.64` to `+1.02 kcal/mol` positive residuals on
   the four curved alkanes (`ALA, VAL, LEU, ILE`). Here we wire the exact zero-parameter curved-interface
   `CliffordCLR` water tension directly into `W_cav_water` using each molecule's exact analytical Minkowski
   water-SAS mean radius of curvature $R_{\text{eff},w} = A_{\text{SAS},w} / H_{\text{SAS},w}$:
   $$f_{\text{block}}(R) = \frac{1}{2}\max\!\left(0,\; 1 - \frac{r_{OO}}{2 R}\right), \qquad c_{\text{loc}}(R) = c_{\text{bulk}}\!\left(1 - \frac{1}{2} f_{\text{block}}(R)\right),$$
   $$\gamma_w^{\text{living}}(R) = \gamma_{\text{CP}}\,\frac{V_{\text{CLR}}(K_{\text{eq}}(c_{\text{loc}}),\, c_{\text{loc}}) - V_{\text{bulk}}}{-V_{\text{bulk}}}, \qquad \gamma_w^{\text{frozen}}(R) = \gamma_{\text{CP}}\,\frac{V_{\text{CLR}}(K_{\text{bulk}},\, c_{\text{loc}}) - V_{\text{bulk}}}{-V_{\text{bulk}}}.$$
   For $R \ge R_{\text{crit}} = \frac{5}{2} r_{OO} = 7.47\text{ Å}$ (`c_loc ≤ 2/3`), $\gamma_w^{\text{living}}(R) \equiv \gamma_{\text{CP}}$
   identically (exact Lum–Chandler–Weeks planar crossover), while for molecular-scale cavities ($R \in (2.51\text{ Å}, R_{\text{crit}})$)
   living `CliffordCLR` softens interfacial stress strictly below both the flat wall (`planar_flat_wall`, Stage A.6
   anchor) and the non-relaxing static lattice (`frozen_static_CLR`, `dK/dt = 0`, `K_wall ≡ K_bulk`, which serves as
   our static-lattice baseline control). Notice that the decisive test of Hypothesis 1 is the direct **living-curved
   vs. planar-flat-wall** comparison (specifically whether curved-interface relaxation reduces the 4-alkane MAE
   without degrading overall RW1988 MAE), while `frozen_static_CLR` verifies that static non-relaxation produces
   severe interfacial frustration.

2. **Hypothesis 2 — Continuous Signed Transfer Energy & Zero-Parameter Per-Atom Amphipathic Decomposition (Removing `max(0, ΔG)` Zero-Clipping):**
   Stage A.6 clipped all 10 non-positive amino acids (`TYR, THR, SER, HIS, GLN, ASN, ASP, GLU, LYS, ARG`) to
   `h_A6 = 0.000`, erasing all ordering across polar/charged residues and hiding the amphipathic structure
   of `TYR`, `TRP`, `THR`, `LYS`, `ARG`, `HIS`, `GLN`, `GLU`, `ASN`, and `ASP`. Here we:
   - Remove the `max(0, ·)` floor at the residue level (`s_A7_signed` = exact signed $\Delta G_{\text{o}\to\text{w}}$), and
   - Partition every molecule's exact Stage A.6 sealed continuous-density `QM-SCRF` + living curved-CLR
     nonpolar + 2048-ray TT-vdW transfer free energy across its individual heavy atoms by folding each `H` into
     its unique nearest bonded heavy atom (element-aware cutoff: `S–H < 1.50 Å` for thiol `CYS` where `d(S–H) = 1.3545 Å`,
     and `C/N/O–H < 1.25 Å` for all other elements; `GLY = H2` has zero heavy atoms and is explicitly skipped from
     heavy-atom folding) and area-weighted averaging over chemically symmetry-equivalent heavy-atom orbits
     (`CD1↔CD2`, `CE1↔CE2`, `OD1↔OD2`, `OE1↔OE2`, `NH1↔NH2`, `CG1↔CG2`, `CB↔CD1↔CD2`, `CSS` halves), yielding
     exact zero-parameter atomic surface transfer densities
     $\sigma_a = \Delta G_{\text{o}\to\text{w}}^{\text{grp}}(a) / A_{\text{heavy}}^{\text{analog}}(a)$ across
     all `89` unique `(eff_aa, atom_name)` protein side-chain atom types obeying
     $\sum_{a \in \mathcal{H}_r} \sigma_a A_{\text{heavy}}^{\text{analog}}(a) \equiv \Delta G_{\text{o}\to\text{w}}(r)$
     to `< 1e-11 kcal/mol` on all 19 mapped analogs (`18` standard non-GLY/non-PRO AAs + `CSS`) and peptide-context
     `PRO = Ac_Pyr − NMA` (with per-species reaction-field scaling ratios `λ_w = G_SCRF / G_rf` and `λ_o` reported).

3. **Hypothesis 3 — Purely Geometric Disulfide-State Chemistry (`CSS` vs. Free-Thiol `CYS`) & Fresh Strictly Blind Monomeric 10-PDB Validation:**
   Classify disulfide-bonded half-cystines purely geometrically (`E(3)`-invariant, ZERO `SSBOND` header peeking!) via deterministic greedy 1-to-1 matching over `CYS` pairs (`|i - j| ≥ 2`):
   - On deposited reference coordinates (`crystal_all_atom`): match pairs with `‖SG_i − SG_j‖ < 2.50 Å` sorted by increasing `‖SG_i − SG_j‖`.
   - On backbone-reconstructed coordinates (`rebuilt_all_atom`, backbone-only `single_sphere`, and Phase 5 decoys/natives; fixed at base state `bb0` across breathing perturbations): because Stage A.6's untouched steric packer repels non-bonded sulfurs (`2 R_vdW(S) ≈ 3.74 Å`), match pairs whose backbone geometry satisfies `‖CB_i − CB_j‖ < 4.80 Å` and `min_{χ1^i, χ1^j ∈ {180°, -60°, +60°}} ‖SG_i(χ1^i) − SG_j(χ1^j)‖ < 2.50 Å` sorted by increasing `min_rot_SG`. Both backbone-only PDB modes (`rebuilt_all_atom` and `single_sphere`) use strictly backbone-derived disulfides with zero crystal side-chain peeking.
   Score matched half-cystines with our exact Block 2 `CSS` (`CH3SSCH3`) chemistry ($\frac{1}{2}\Delta G_{\text{o}\to\text{w}}(\text{CSS})$ at the residue level; exact symmetry-averaged $(\sigma_{\text{CB}}^{\text{CSS}}, \sigma_{\text{SG}}^{\text{CSS}})$ at the atom level).
   Test all three mechanisms in a clean **nested factorial design** (living vs. planar vs. frozen CLR;
   clipped vs. signed; no-CSS vs. geometric-CSS; whole-residue vs. per-atom amphipathic) on:
   - Upgraded Phase 5 (`1VII, 1CRN, 1PGB`; **non-double-counting** primary arm replacing `burial` with
     $\sum_{r,a} \sigma_a^{+, \text{living}} A_{\text{exp}}(r,a)$ in direct physical `kcal/(mol·Å²)` while keeping
     `polar_fwd_sc` untouched; breathing-tension rescaled living and frozen arms using exact
     `scale_g3 = γ_eff^A3 / γ_alkane(all-atom SASA)` where `γ_alkane` is the 4-alkane mean `ΔG_o2w / A_SAS_allatom`;
     frozen-CLR control, no-CSS ablation, whole-residue ablation, Stage A.6 full anchor verifying wins/natives/mean-gap/breathing,
     and transparent static-only diagnostic unified-signed arm subtracting `burial + polar_fwd_sc` with
     `breathing_tug_of_war = null` because locked Phase 5 breathing rows store `d_bur` only),
   - Repeat `3-PDB` (`54` non-GLY), Stage A.5 `10-PDB` (`698` non-GLY), and Stage A.6 `10-PDB` (`858` non-GLY), and
   - A **brand-new strictly blind 10-protein biologically monomeric globular PDB panel**
     (`pdb_stageA7_blind10_v1/`, `1,054` residues / `978` non-GLY; 10/10 single-biomolecule `REMARK 350`
     author-determined `MONOMERIC` with zero software-determined oligomers, 10/10 compact globular with
     `R_g / (2.2 N^0.38) ∈ [0.935, 1.041]`, 10/10 `REMARK 465 = 0`, 0 ligands, 0 missing heavy atoms,
     5 X-ray `1.15–1.96 Å` + 5 NMR, 14 disulfides across 4 disulfide-bearing + 6 disulfide-free folds,
     0 PDB ID overlap and max pairwise sequence similarity `< 0.35` against all 23 prior PDBs; total across
     all 4 panels = `33` PDBs / `2,588` non-GLY!).

> **Explicit Scope, Zero-Parameter Hygiene & Pre-Registered Disclosures:**
> 1. **Zero-parameter scope:** Zero continuous fitted parameters, zero neural networks, zero empirical rotamer
>    or max-ASA lookup tables, and zero `SSBOND` header peeking. Stage A.6's sealed `LP096` `QM-SCRF` surface
>    potentials (`Phi_sol_au`, `G_rf_kcal`, `G_QM_SCRF_kcal`, `G_QM_rigid_kcal`) are pinned by SHA-256 and
>    re-verified `< 1e-11` against independently reconstructed `build_ses_watertight` operators (avoiding
>    redundant 76-minute ERI recomputation while preserving bit-exact verification).
> 2. **Formal proof scope (`Tools/SignedAmphipathicLivingTransfer.lean`):** Proves 30 Lean 4 theorems with
>    `0 sorryAx` and strictly pure axioms `[propext, Classical.choice, Quot.sound]`: exact clamped
>    `fBlock rOO R = (1/2) max(0, 1 - rOO/(2R))` (including `fBlock_eq_zero_of_le_half`, `fBlock_pos`,
>    `fBlock_lt_half`, `fBlock_strictMono` for `rOO/2 < R1 < R2`), `cLocal` bounds/antitonicity and exact
>    LCW bifurcation `cLocal (5/6) rOO R ≤ 2/3 ↔ (5/2) rOO ≤ R` for all `R > 0`, exact sphere `A/H = R`,
>    **conditional** potential-dependent `CliffordCLR` tension theorems (`gammaLiving_lt_gammaFrozen`,
>    `gammaLiving_eq_planar_of_zero_eq`, `gammaLiving_lt_planar_of_neg_v`, `waterCavWork_living_lt_frozen`,
>    taking numerical potential values `vLiv`, `vFrz`, `vLoc` verified by Blocks 1–2 as hypotheses), exact
>    hydrogen-folding conservation (`Finset.sum_fiberwise` on heavy-atom-bearing species), per-atom density
>    and symmetry-orbit conservation and relabeling invariance, apolar/polar Jordan split and burial
>    decomposition, geometric disulfide symmetry/isometry invariance and half-cystine conservation,
>    within-residue amphipathic burial gain algebra, and upstream `LP095` conjunction.
> 3. **Blindness & repeat-panel disclosures:**
>    - **Strictly blind (never evaluated prior to locked confirmatory run):** `pdb_stageA7_blind10_v1/`
>      (`1APS, 1E2B, 1HKA, 1IFB, 1IMQ, 1K0S, 1KF5, 1NKL, 1UOY, 4PTI`; `1,054` residues / `978` non-GLY,
>      inspected strictly for header completeness, `REMARK 350` monomer status, `REMARK 465 = 0`, zero ligands,
>      zero missing heavy atoms, Cα `R_g` compactness, and sequence similarity — zero burial or correlation values
>      computed prior to lock!), ALL Stage A.7 living-curved-CLR & frozen-CLR RW1988 numbers, ALL per-atom `σ_a`
>      values on all 24 amino-acid analogs, ALL Phase 5 Stage A.7 arms, and ALL per-atom and within-residue burial
>      statistics across all 33 PDBs.
>    - **Repeat panels (previously unblinded in Stages A–A.6):** RW1988 Neutral-14 (`N = 14`), Phase 5
>      (`1VII, 1CRN, 1PGB`), `panel_3pdb` (`54`), `panel_10pdb_a5` (`698`), and `panel_10pdb_a6` (`858`).
>    - **Off-panel design visibility:** Only off-panel molecules (`H2O`, `C6H12`, `benzene`, `phenol`, `1-propanol`),
>      geometry-only bond-graph / dummy-energy folding checks, and synthetic mathematical/protein geometries were
>      evaluated prior to lock.

## 2. Immutable Pinned Upstream Inputs (55 Read-Only Files — Full SHA-256 Digests)

Every run verifies all 55 exact SHA-256 digests on disk before computing anything:
- **Stage A–A.6 sealed chemistry, quantum basis, water/oil EOS & sealed Stage A.6 SES `QM-SCRF` outputs (18 files):**
  - `experiments/lattice_physics/exp_lp096_living_covalent_bonding_and_cgc.py` (`415a1b2edd8177bc55fdf979d42cb65455288d687e439284be8538b9b5fd9c17`)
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
  - `docs/audits/smooth-dielectric-allatom-bridge/block1_ses_scrf_solvents.json` (`96ea0d19e5e8779c7fbf70c6636aae1eaa570a0536cb2872c3c483371a74af8d`)
  - `docs/audits/smooth-dielectric-allatom-bridge/block2_ses_qm_scrf.json` (`8ed0b05a867f7d6d5afb40a6cb7647e209aa81c1f250664c5f4080f5560f9885`)
  - `docs/audits/smooth-dielectric-allatom-bridge/block3_allatom_transfer.json` (`1f2d8df9e2fae98ed5870a405eddebe9805d643ebe34df71d71df7ffb79898e4`)
  - `docs/audits/smooth-dielectric-allatom-bridge/summary.json` (`7b1deaf35e0613cd7f2119478f4cd60e858c94f0041d52f8e8e81262a5ff14c4`)
  - `docs/audits/smooth-dielectric-allatom-bridge/source.json` (`a6f6f930ac689e8a5610dd864d05274139f8478723113f9067d898aa0e15f382`)
- **Locked Phase 5 repeat benchmark (`docs/audits/hydration-shell/`, 4 files):**
  - `inputs.json.gz` (`6414b94d124a0ced35d89e5d8462085616ce7e636346044e8aa35e522bb3bf08`)
  - `labels.json.gz` (`4ef3dac545f43028c4786f63e62a6db78e5d56e0fbc630488d013d77f8895c61`)
  - `graded.json.gz` (`1c1ce2a155d5689a5754596e4b3e71887baef4bdc5ad5fd9924d60b4f486e162`)
  - `native_trajectories.json.gz` (`57b3efb264129eabbc70a4450660b98a223a086b3c0d7d404555ebfeba4af1a1`)
- **Repeat PDB panels (23 files):**
  - `pdb_rung30_v1/` (`54` non-GLY): `1le1` (`0ccbb4ba35fcb21cfcd072ef70ba660cb4c2161f7b2d33721cd6de06a8cb7686`), `1l2y` (`7659989e3e743ef49db866b95b2178033997a065d5657d0e8f848e93ca583308`), `1fsd` (`cb7f4031dad807f7d0276fcb5dbedee4cb93ec7b9ff9b2db410ab4b33a62fdb5`)
  - `pdb_stageA5_globular_v1/` (`698` non-GLY): `1bta` (`7e74503c9c2787f0c9b1a5a32de1b6c8418804f9c73df1e6cbc63ce2bfab1f11`), `1enh` (`14dfb3a25a70ee83e4d03abc3f011e5c44775865bc554f67b98378e58360d9d6`), `1mjc` (`44e3b85215e98ef340654a62f9ec40ccaa04ce7950290099188494a80d92503f`), `1r69` (`99a6849c9f5f9a8d59799496a539d2d03ef4729721b8d6fc33d96b76922fdab1`), `1ris` (`d3d32e651ceed8335ed1e394b6b06d7ee3be2a08dcd5bc013910fee4c20b8dfd`), `1shg` (`45e2962288e4e0e114162a07adb238e2370f2991fa5ebeee3fe799a617dc6636`), `1tit` (`21123bae8c0d663aa8892085a99652ad7ed1d875879a724736875e237d9bc353`), `1ubq` (`7237647385310e80f89d8291a04eba7c5db91d799503220314a16fbe7e9151c9`), `2abd` (`f7af3b1b266a4e1a3a3b36951e5d0ef9d0b05852afbc543955fc220986567961`), `2ci2` (`95a4ee315c1405a600c6773377956e80d3fbc0b6fe9c109cb434ea51b1553e17`)
  - `pdb_stageA6_blind10_v1/` (`858` non-GLY): `1acf` (`64ffb431b72fac7d91cd99e57e465582f99dc41b9d0bcf0663f7f0260047028a`), `1bdd` (`8bdd2f4c0ca420a7da3e7603ddb718e02ad18164401b19889d7665945b127479`), `1fex` (`26fd0b68f961ca86b53fd22fbeded690f1d165a584463741fd2539270295644a`), `1hoe` (`680bf1d2a98b23a405f2adee63d26baf0c56bfc975b32d1892ead74d99dac5c4`), `1k85` (`819ac185191feeda614aca4064fa2475017cb34f22944bac8f50de532774dbcb`), `1lz1` (`7a2d2a5346ce67457861afe49b59b14228fb3db642b4f7525ca2e69422f9da92`), `1pou` (`af02cf97fc9304d98de2492a2d691aef45cfc6155e50228ce0b7e2e4e4657a62`), `1vcc` (`c1f717d50c2c06859981ec244685c9705ece4f964d227e3f363d6740690eabb3`), `1wit` (`55812b2de60d59596b0f62626c93998caea62343e53ca5daa667a40bffdaf0c9`), `2rn2` (`f0a759779fd06482b0f0bcebbe3ef45d4643d8c56c3f5a173a2ecc18e3ceb011`)
- **Strictly blind fresh Stage A.7 10-protein biologically monomeric globular panel (`experiments/lattice_physics/data/pdb_stageA7_blind10_v1/`, 10 files — 1,054 residues / 978 non-GLY, 10/10 single-biomolecule monomeric with 0 software dimers, `R_g / (2.2 N^0.38) ∈ [0.935, 1.041]`, 10/10 `REMARK 465 = 0`, 0 ligands, 0 missing heavy atoms, max sequence similarity `< 0.35` to all 23 prior PDBs):**
  - `pdb_00001aps.pdb.gz` (`7dfc5d4fc6afe7fac3b757e47cb41fc5cbf0873a27b9496e5901121bd1823e90`) — Acylphosphatase, $\alpha+\beta$, 98 res / 90 non-GLY, 0 SS, `R_g/R_glob = 1.001` (NMR)
  - `pdb_00001e2b.pdb.gz` (`0073f098034d21bcc1231b8e0b59f6ef91081ca7b00c0b001094470060e57911`) — Enzyme IIB cellobiose, $\alpha/\beta$, 106 res / 99 non-GLY, 0 SS, `R_g/R_glob = 0.958` (NMR)
  - `pdb_00001hka.pdb.gz` (`0aa0c8b572f22bad0b3b9478cc78a1095a19b2e8be11118debd8dff5363de748`) — E. coli HPPK, $\alpha+\beta$, 158 res / 150 non-GLY, 0 SS, `R_g/R_glob = 0.998` (X-ray `1.50 Å`)
  - `pdb_00001ifb.pdb.gz` (`307fd39be6bb4a0ff67a6c255d8b3962dd33ad3e580127b8fc7fef32c9149876`) — Rat I-FABP, all-$\beta$ barrel, 131 res / 119 non-GLY, 0 SS, `R_g/R_glob = 0.988` (X-ray `1.96 Å`)
  - `pdb_00001imq.pdb.gz` (`cbeca7471d52d3a2169837b1d9a980d7bb263bc4b036ce25809d1b2037c5932e`) — Colicin E9 Im9, all-$\alpha$, 86 res / 80 non-GLY, 0 SS, `R_g/R_glob = 0.989` (NMR)
  - `pdb_00001k0s.pdb.gz` (`6954f2ce43a25ba8fa678b7b7c8f9238db4e2151d3640e6ee1f7cdd23b5b66fb`) — Chemotaxis CheW, all-$\beta$, 151 res / 142 non-GLY, 0 SS, `R_g/R_glob = 1.035` (NMR)
  - `pdb_00001kf5.pdb.gz` (`feb5739e156bba12468eddda36c9fe4d94462760ee4fc0f9327757d89765d433`) — Bovine RNase A, $\alpha+\beta$, 124 res / 121 non-GLY, 4 SS / 8 CYS, `R_g/R_glob = 1.041` (X-ray `1.15 Å`)
  - `pdb_00001nkl.pdb.gz` (`970cf6535be7caed19edb01ba924e35a4d7b5e9891dcc533c3607aacd33d2753`) — Pig NK-lysin, all-$\alpha$, 78 res / 74 non-GLY, 3 SS / 6 CYS, `R_g/R_glob = 0.949` (NMR)
  - `pdb_00001uoy.pdb.gz` (`5cb40b742ed8fa6bfd4d60549c6318405cc707a8113710212c04f9f4e601bebe`) — Penicillium bubble protein, all-$\beta$ defensin-like, 64 res / 51 non-GLY, 4 SS / 8 CYS, `R_g/R_glob = 0.935` (X-ray `1.50 Å`, both author & software MONOMERIC)
  - `pdb_00004pti.pdb.gz` (`673a83165c106a3b7100c601f88bcf13fc7a8a8c2337ba6ea90925c3050ec151`) — Bovine BPTI, $\alpha+\beta$, 58 res / 52 non-GLY, 3 SS / 6 CYS, `R_g/R_glob = 1.030` (X-ray `1.50 Å`)

## 3. Pre-Registered Acceptance Gates (`G1–G5`, Strict Code = Protocol Parity)

| Gate | Pass Condition |
|---|---|
| **G1** | Across the 5-radius single-sphere sweep `R_0 ∈ {1.0, 2.0, 4.0, 6.0, 10.0 Å}` (`R_SAS = R_0 + R_w ∈ [2.548, 11.548 Å]`): exact $R_{\text{eff},w} = R_0 + R_w$ (`< 1e-12`); strict `0 < γ_w^{living}(R) < γ_CP < γ_w^{frozen}(R)` for every sweep sphere with `R < R_crit = 2.5 r_OO` and exact `|γ_w^{living}(R) - γ_CP| < 1e-12` with `γ_CP < γ_w^{frozen}(R)` for every sweep sphere with `R ≥ R_crit`; living `CliffordCLR` RK4 ODE at `R = 4.0 Å` (`dt = 0.5, steps = 1200`) converges from `K_bulk` to `K_eq(c_loc)` within `< 1e-8` with monotone Lyapunov descent (`max_step_dF ≤ 1e-12`); two-solvent living curved CLR immiscibility gives `ΔG_o2w(H₂O) < -2.0`, `ΔG_o2w(C₆H₁₂) > +3.0 kcal/mol`, and `W_cav_water_living < W_cav_water_frozen` strictly on both `H₂O` and `C₆H₁₂`. |
| **G2** | Across all `24/24` species: Stage A.6 `QM-SCRF` electrostatic anchor parity `< 1e-11 kcal/mol` AND planar-mode oil-to-water anchor parity `< 1e-11 kcal/mol`; across all `23/23` heavy-atom-bearing species (all except `GLY = H2`), hydrogen-folded heavy-group conservation `|∑_h ΔG_o2w^grp(h) − ΔG_o2w(mol)| < 1e-11`; across all `20/20` non-GLY protein residue types (`19` mapped analogs + peptide-context `PRO = Ac_Pyr − NMA`), per-atom density conservation `|∑_a σ_a A_heavy(a) − ΔG_o2w| < 1e-11` (all 3 CLR modes); full `E(3)` + reflection invariance of per-atom `σ_a` across `ALA, PHE, TRP, ASN, LYS, ASP` `< 1e-8`; on RW1988 Neutral-14 (`N = 14`), **living curved `CliffordCLR` achieves `ρ_s ≥ 0.90`, `p < 1e-3`, `MAE < 1.5 kcal/mol`, `abs(mean residual) < 1.0 kcal/mol`, `14/14` exact neutral signs (`8/8` hydrophobic `> 0`, `5/5` hydrophilic `< 0`, `TYR < 0`), `4/4` ions `< -20 kcal/mol`, strictly reduces 4-alkane MAE vs. `planar_flat_wall` (`MAE_alkanes4_living < MAE_alkanes4_planar`) with `MAE_living ≤ MAE_planar` (decisive Hypothesis 1 curvature test), AND strictly beats the non-relaxing static baseline `frozen_static_CLR` (`dK/dt = 0`) by `MAE_living < MAE_frozen - 1.0 kcal/mol` and `|mean_resid_living| < |mean_resid_frozen|`**; amphipathic physical signs hold (`σ_apolar > 0`, `σ_polar < 0` on `TYR, TRP, THR, LYS, ARG`) and `ΔG_o2w(CSS)/2 > ΔG_o2w(CYS)` & `σ_res(CSS) > σ_res(CYS)`. |
| **G3** | Upgraded Phase 5 (`1VII, 1CRN, 1PGB`, non-double-counting): full Stage A.6 anchor matches `replace_allatom_living` (`wins_total`, `decoys_below_native`, `mean_gap`, and extended/compact `mean_P_R` to `< 1e-11`); primary `replace_allatom_A7_living` (direct physical `σ_a^{+,living}`, ZERO rescaling!) achieves `≥ 58/72` static wins, `0/48` decoys below native per target, and exact integer superiority vs 200-seed 89-atom-type shuffle (`seeds 3401..3600`); rescaled breathing arm `replace_allatom_A7_living_at_gamma_eff_A3` (`scale_g3 = γ_eff^A3 / γ_alkane_allatom`) achieves `≥ 58/72` wins, `0/48` below native, exact integer shuffle superiority, `ΔP_R(ext) > +0.50`, and `P_R(ext) > P_R(cmp)`; genuine non-zero living-vs-frozen mean gap contrast `|gap_living - gap_frozen| > 0.1`. |
| **G4** | **G4a (Stage A.6 10-PDB Repeat Rescue, `858` non-GLY):** `s_A7_signed_css` deposited-reference pooled `ρ ≥ 0.45`, 200-seed perm `p ≤ 0.01`, size-controlled `ρ_partial ≥ 0.35`, strictly beats Stage A.6 clipped `h_A6_living`, strictly beats single-sphere, `min_pdb ρ > 0.20` (`10/10`). **G4b (Strictly Blind Stage A.7 Monomeric 10-PDB, `978` non-GLY — Residue Level):** `s_A7_signed_css` reference `ρ ≥ 0.45`, 200-seed perm `p ≤ 0.01`, `ρ_partial ≥ 0.35`, beats single-sphere (`reference` & `rebuilt`), beats Stage A.3 vapor→water, rebuilt fidelity `ρ(b_rebuilt, b_crystal) ≥ 0.85` and `> ρ(b_sphere, b_crystal)`, `min_pdb ρ > 0.20` (`10/10`). **G4c (Strictly Blind Stage A.7 Monomeric 10-PDB — Per-Atom Amphipathic Level, Unconfounded by Chain Depth):** across all side-chain heavy atoms, `ρ(σ_a^{living}, b_a) ≥ 0.35`, unrestricted 200-seed 89-atom-type perm `p ≤ 0.01`, covalent-depth-controlled `ρ_partial_depth ≥ 0.30`, AND **depth-stratified 200-seed atom-type permutation null (permuting `σ_a` strictly within each covalent-depth tier `d ∈ {1..6}`) `p ≤ 0.01`** (immune to lone-chain stem-vs-tip geometry!). Explicit fixed-chemistry within-residue contrasts (`TYR (CG,CD1,CD2,CE1,CE2,CZ) vs OH`, `LYS (CB,CG,CD,CE) vs NZ`), general sign-defined amphipathic contrast with tie-excluding one-sided binomial sign test + protein-level replication (`n_pdbs_positive / 10`), and an all-apolar `LEU/ILE/MET` stem-vs-tip geometric control are reported transparently as secondary diagnostics. Overall **G4 = `G4a ∧ G4b ∧ G4c`**. |
| **G5** | `Tools/SignedAmphipathicLivingTransfer.lean` compiles cleanly (`-DwarningAsError=true`, `30/30` pure axioms, `0 sorryAx`); `Tools/test_signed_amphipathic_living_transfer.py` 100% PASS; standalone zero-repo-physics-import `Tools/check_signed_amphipathic_living_transfer.py` verifies all 55 upstream pins, all manifested files, curved CLR, per-atom conservation, RW1988, Phase 5, all 33 PDBs (`2,588` non-GLY), per-atom/depth-stratified/within-residue statistics, and Gates `G1–G4` at `< 1e-11`; clean locked Git commit + bit-exact sequential dual replay (`diff -qr` exit `0`). |

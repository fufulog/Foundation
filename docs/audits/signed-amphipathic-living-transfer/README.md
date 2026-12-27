---
doc_id: foundation-signed-amphipathic-living-transfer-results-001
version: 1.0.1
last_updated: 2026-12-26
status: sealed
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-signed-amphipathic-living-transfer-protocol-001
    relationship: executes
  - doc_id: foundation-smooth-dielectric-allatom-bridge-results-001
    relationship: follows
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [CliffordCLR, curved-interface, signed-transfer, per-atom-amphipathic, disulfide, CSS, QM-SCRF, SES, all-atom-burial, globular-proteins, stageA7]
last_sync: 2026-12-26
sync_notes: Sealed prospective results for Rung 31 Stage A.7 from locked commit a84c60b97a8a67cab35580ce11c4e3f1c9ea0228; README revised per Astra post-run audit (0 P0 / 3 P1 + P2 fixes).
---

# Rung 31 Stage A.7 — Living Curved-Interface `CliffordCLR`, Signed Per-Atom Amphipathic Transfer & Disulfide Protein Bridge Results

## Plain-English Summary

**What were we testing?**
We set out to test whether real water and protein-folding geometry can be captured more faithfully without fitting any free parameters by combining a living, curvature-adapting model of water around small molecules, a continuous oil-versus-water scale that stops erasing the differences among water-loving building blocks, an atom-by-atom split of each building block into greasy and water-loving parts, and a purely geometric way to spot sulfur bridges from folded shape alone. We evaluated these ideas on water-and-oil chemical benchmarks, protein-decoy folding checks, and a fresh collection of completely unseen compact standalone proteins.

**Did it pass, fail, or come back mixed?**
The experiment came back genuinely mixed, with clear successes alongside instructive failures. The curvature-adapting water physics passed its foundational checks, and removing the artificial floor on water-loving building blocks produced a strong, clean pass across the entire unseen protein panel on deposited experimental structures as well as backbone-rebuilt shapes, improving overall burial agreement over the older clipped scale and coarse sphere baselines. However, the overall study missed its combined acceptance bar: the molecule-level chemistry benchmark, the decoy folding test, the repeat protein rescue, and the atom-level protein check each missed specific pre-registered thresholds.

**Mechanically, why did it behave that way?**
The controlled comparisons separate confirmed observations from open mechanistic hypotheses:
- **Stopping the clipping of water-loving building blocks improved burial agreement broadly.** Previously, every building block that preferred water over oil was flattened to the same floor, hiding the difference between mildly water-loving and strongly charged residues. Keeping the full continuous preference restored that natural ordering, lifted burial agreement across every unseen protein relative to the matched clipped scale using the same living water model, and improved the pooled agreement over the older clipped baseline (with most individual unseen proteins gaining and a minority edging lower against that older baseline).
- **Letting water relax around curved cavities cut greasy-chain errors substantially, yet exposed a competing shift and an unresolved ranking paradox.** Relaxing the living water shell around tightly curved molecules softened the cavity cost as expected and dramatically beat the stiff, frozen water control on chemical accuracy. Because the same softening also nudged slightly water-loving and borderline molecules downward, overall average error across the full chemical benchmark barely budged and unbridged cysteine tipped slightly across the neutral line. Notably, the stiff frozen water control—despite failing chemical accuracy badly and getting most water-loving signs wrong—still scored slightly higher on protein burial rank correlation even after accounting for residue size. Why that thermodynamically broken scale ranks burial slightly higher remains an open diagnostic observation rather than a settled mechanism.
- **Splitting water's electrical pull by outer surface patches produced negative scores on carbon stems alongside weaker atom-level and decoy scoring.** On strongly charged side chains such as lysine and arginine, the electrical pull from the charged tip reaches across the outer surface, including patches touching the greasy carbon stem. Assigning surface-patch energy to whichever atom lies underneath left those carbon stems with negative, water-loving scores, and buried junction carbons inside aromatic rings showed negative densities as well. At the same time, the atom-by-atom model missed its decoy-ranking threshold narrowly while the matched whole-residue model met it, and a diagnostic run that swapped burial scoring while also dropping the model's internal polar interactions sharply degraded decoy recognition. Neither observation isolates a lone cause on its own, yet together they point directly to specific physical mechanisms to test next.
- **Purely geometric sulfur-bridge detection worked reliably, yet changed burial rankings almost not at all.** Spotting bridged cysteines from shape alone closely matched deposited experimental bridges without reading any annotation headers, while swapping unbridged cysteine chemistry for bridged-sulfur chemistry shifted rankings only marginally compared with removing clipping.
- **Atom-level burial beat strict position-matched shuffles, while within-residue orientation remains only partially resolved.** Even when chemical scores are shuffled strictly among atoms at the same bond distance from the backbone, real proteins still bury higher-scoring atoms more deeply. That establishes chemical selectivity beyond chain-distance tiers, though it reflects differences across building-block types alongside internal side-chain orientation rather than proving internal orientation on its own. Explicit within-residue comparisons show strong stem-versus-tip separation for lysine, while tyrosine remains statistically uncertain on the unseen deposited panel, and comparisons against all-greasy control chains are descriptive rather than formally tested head-to-head.

**What does this tell us to try next?**
Keep the continuous signed chemical scale and the living curved-water shell, and directly test the specific hypotheses motivated by these failures: direct partitioning of water's electrical pull by the electric charge carried by each atom itself rather than by outer surface-patch proximity (to test whether removing stem spillover rescues atom-level and decoy scoring), and pairing buried polar transfer with explicit internal hydrogen-bond and salt-bridge compensation inside folded proteins rather than naked solvent transfer alone.


---

## Technical Details & Receipts

### 1. Pre-Registered Gate Scorecard (`G1–G5`)

| Gate | Status | Key Sealed Evidence |
|---|---|---|
| **G1** — Living curved-interface `CliffordCLR` spheres, RK4 ODE & 2-solvent | **PASS** | 5/5 sphere `R_eff` exact (`< 1e-13`); strict `0 < γ_living < γ_CP < γ_frozen` below `R_crit = 7.4707 Å` and exact `γ_living == γ_CP` above `R_crit`; RK4 ODE at `R = 4.0 Å` `K_end_err = 4.926e-10 < 1e-8`, `max_step_dF = 9.388e-15 ≤ 1e-12`; `ΔG_o2w(H₂O) = -7.150`, `ΔG_o2w(C₆H₁₂) = +6.401` living vs `+16.666 kcal/mol` frozen. |
| **G2** — 24-species living curved CLR, RW1988 & per-atom conservation | **FAIL** | **Passed:** 24/24 Stage A.6 elec (`1.01e-12`) & planar (`7.11e-14`) anchors; 23/23 heavy-group & 20/20 residue conservation (`≈ 1.42e-14`, `≤ 1.43e-14`); E(3)+refl invariance (`6.83e-12`); RW1988 `ρ_s = 0.9945` (`p = 3.95e-13`), `MAE = 0.7507 < 1.5`, `\|mres\| = 0.3727 < 1.0`, `4/4` ions `< -20`, **4-alkane MAE cut `41.5%` (`0.8408 → 0.4920 kcal/mol`)**, crushed frozen static CLR (`MAE 0.7507` vs `7.0241`), `CSS > CYS` (`ΔG` & `σ`). **Missed (3 clauses):** (i) `MAE_living = 0.7507 > MAE_planar = 0.7461` (`+0.0046 kcal/mol`); (ii) `CYS` tipped slightly negative (`-0.109` vs `+0.255` planar, `7/8` hydrophobic `> 0`); (iii) amphipathic stem-mean sign check failed on `LYS`, `ARG`, `TRP` where tessera-owner electrostatic assignment gave negative stem carbon densities (`TYR`, `THR` passed). |
| **G3** — Upgraded Phase 5 (`1VII, 1CRN, 1PGB`, non-double-counting) | **FAIL** | **Passed:** Full Stage A.6 anchor (`err = 8.88e-16`, `58/72` discrete match); rescaled arm `replace_allatom_A7_living_at_gamma_eff_A3` passed all own checks (`58/72`, `0/48` below native, integer shuffle beat `58 vs 51.955`, `p = 0.0299`, `ΔP_R(ext) = +1.4054 > +0.50`, `P_R(ext) = -0.4074 > P_R(cmp) = -1.7228`); living-vs-frozen mean gap contrast `\|7.1077 - 9.4238\| = 2.3161 > 0.10`. **Missed (1 clause):** primary unscaled `replace_allatom_A7_living` achieved `57/72` (`17/24` on `1CRN`, `21/24` `1PGB`, `19/24` `1VII`, `0/48` below native, beat shuffle mean `54.410`), missing `≥ 58/72` by **1 pair** (whole-residue `replace_allatom_A7_whole_res_living` achieved `58/72`). |
| **G4a** — Repeat Stage A.6 10-PDB Rescue (`858` non-GLY) | **FAIL** | **5/6 passed:** pooled reference jumped `+0.4286 → +0.4530 ≥ 0.45` (`perm p = 0.0050`, `ρ_partial = +0.4495 ≥ 0.35`, beat `h_A6_clipped` `+0.4286` and single-sphere `+0.3951`; rebuilt jumped `+0.4496 → +0.4904`, `10/10 > 0.2451`). **Missed (1 clause):** `min_pdb` crystal `1HOE = +0.1896 < 0.20` (missed by `0.0104`; `9/10` PDBs `> 0.233`). |
| **G4b** — Strictly Blind Stage A.7 Monomeric 10-PDB Residue Transfer (`978` non-GLY) | **PASS** | **9/9 passed:** reference `s_A7_signed_css` `ρ = +0.4773 ≥ 0.45`, `perm p = 0.0050 ≤ 0.01`, size-controlled `ρ_partial = +0.4703 ≥ 0.35`, beat single-sphere (`+0.4773` & rebuilt `+0.4969` vs `+0.4134`), beat Stage A.3 vapor→water (`+0.3135`), rebuilt fidelity `ρ = 0.9341 ≥ 0.85` (`> 0.9243` sphere), **`10/10` individual proteins `> 0.264`** (`min_pdb 4PTI = +0.2644` vs clipped `+0.1385`)! |
| **G4c** — Strictly Blind Stage A.7 Monomeric 10-PDB Per-Atom Level (`4,016` atoms) | **FAIL** | **3/4 unconfounded criteria passed:** unrestricted 89-atom-type perm `p = 0.0050 ≤ 0.01`, covalent-depth-controlled `ρ_partial_depth = +0.3011 ≥ 0.30`, AND **depth-stratified 200-seed perm `p = 0.0050 ≤ 0.01`** (`0/200` exceedances!). **Missed (1 clause):** raw crystal `ρ(σ_a, b_a) = +0.3462` missed `0.35` by **`0.0038`** (`rebuilt = +0.4249`, `QM-rigid crystal = +0.3911`). |
| **G4** — Overall Protein Transfer (`G4a ∧ G4b ∧ G4c`) | **FAIL** | `G4b = PASS`; narrow misses on `G4a` (`1HOE = +0.1896`) and `G4c` (`ρ = +0.3462`). |
| **G5** — Lean 4, Off-Panel Tests, Standalone Checker & Dual Replay | **PASS** | 30/30 Lean theorems (`-DwarningAsError=true`, `0 sorryAx`), 7/7 off-panel tests PASS, bit-exact dual replay (`diff -qr` exit `0`), standalone zero-repo-physics-import checker PASS (`max_err = 1.158e-12 < 1e-11`, `git_dirty = false`). |

---

### 2. Block 1 & Block 2 — Living Curved `CliffordCLR` vs. Planar & Frozen Controls (`N = 24` Species)

- **RW1988 Neutral-14 (`N = 14`):**
  - `living_curved_CLR`: `ρ_s = 0.9945` (`p = 3.95e-13`), `MAE = 0.7507 kcal/mol`, `mean(Pred − Exp) = -0.3727`, **4-alkane MAE = `0.4920 kcal/mol`** (`γ_alk = 0.01772 kcal/(mol·Å²) = 12.31 mN/m`).
  - `planar_flat_wall` (Stage A.6 anchor): `ρ_s = 0.9945`, `MAE = 0.7461`, `mean resid = -0.0390`, 4-alkane MAE = `0.8408` (`γ_alk = 0.01924 = 13.37 mN/m`).
  - `frozen_static_CLR` (`dK/dt = 0` static baseline): `ρ_s = 0.9219`, `MAE = 7.0241`, `mean resid = +7.0241`, 4-alkane MAE = `7.0184` (`γ_alk = 0.04373 = 30.39 mN/m`; gets only `2/5` hydrophilic signs `< 0` [`SER = -0.068`, `ASN = -3.034`], missing `THR, HIS, GLN` as well as `TYR`).

| Species | `R_eff,w` (Å) | `γ_w^liv / γ_CP` | RW1988 Exp | Planar (A.6) | Living Curved | Living Resid | Frozen Static | `λ_w` (`G_SCRF/G_rf`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `ALA` | 3.615 | 0.9277 | +1.81 | +2.446 | +2.064 | +0.254 | +4.831 | 0.9635 |
| `VAL` | 4.287 | 0.9649 | +4.04 | +4.803 | +4.451 | +0.411 | +10.954 | 0.9693 |
| `LEU` | 4.520 | 0.9729 | +4.92 | +5.863 | +5.531 | +0.611 | +13.897 | 0.9649 |
| `ILE` | 4.535 | 0.9733 | +4.92 | +5.941 | +5.612 | +0.692 | +14.081 | 0.9689 |
| `PHE` | 4.730 | 0.9786 | +2.98 | +3.472 | +3.179 | +0.199 | +12.994 | 0.8623 |
| `MET` | 4.563 | 0.9741 | +2.35 | +2.498 | +2.174 | -0.176 | +10.825 | 0.8227 |
| `TRP` | 5.038 | 0.9851 | +2.33 | +1.294 | +1.040 | -1.290 | +13.954 | 0.8395 |
| `CYS` | 4.032 | 0.9537 | +1.28 | +0.255 | -0.109 | -1.389 | +4.639 | 0.8538 |
| `TYR` | 4.822 | 0.9808 | -0.14 | -0.383 | -0.667 | -0.527 | +10.048 | 0.8740 |
| `THR` | 4.135 | 0.9586 | -2.57 | -1.727 | -2.091 | +0.479 | +3.372 | 0.8737 |
| `SER` | 3.804 | 0.9410 | -3.40 | -3.297 | -3.675 | -0.275 | -0.068 | 0.8768 |
| `HIS` | 4.495 | 0.9721 | -4.66 | -5.359 | -5.683 | -1.023 | +2.221 | 0.7921 |
| `GLN` | 4.457 | 0.9709 | -5.54 | -6.160 | -6.496 | -0.956 | +1.305 | 0.8058 |
| `ASN` | 4.202 | 0.9615 | -6.64 | -8.513 | -8.868 | -2.228 | -3.034 | 0.8096 |
| `CSS` (half) | 4.602 | 0.9752 | — | +0.953 | +0.794 | — | +5.251 | 0.8340 |
| `PRO` (Ac-Pyr−NMA) | 4.744 | 0.9789 | — | +2.456 | +2.516 | — | +6.787 | 0.8761 |
| `ASP` (ion) | 4.075 | 0.9558 | — | -55.333 | -55.697 | — | -50.649 | 0.9481 |
| `GLU` (ion) | 4.349 | 0.9672 | — | -53.115 | -53.460 | — | -46.548 | 0.9394 |
| `LYS` (ion) | 4.732 | 0.9786 | — | -42.402 | -42.711 | — | -32.370 | 0.9648 |
| `ARG` (ion) | 4.897 | 0.9824 | — | -34.175 | -34.460 | — | -22.505 | 0.9823 |

- **Per-Atom Surface-Tessera Density Receipt (`sigma_atom_SCRF` vs. `sigma_atom_rigid`, `kcal/(mol·Å²)`, exact from JSON):**
  - `LYS` SCRF: `CB=+0.0274, CG=+0.0005, CD=-0.1270, CE=-0.1912, NZ=-0.4999` (long-range `+1` reaction potential assigned to outer surface tesserae leaves `CD, CE` negative).
  - `ARG` SCRF: `CB=+0.0170, CG=-0.0281, CD=-0.1254, NE=-0.2957, CZ=-0.2329, NH1/NH2=-0.2024`.
  - `TRP` SCRF: `CB=+0.0248, CE3=+0.0140, CH2=+0.0071, CZ3=+0.0046, CZ2=+0.0033, CD1=+0.0004, CE2=-0.0158, NE1=-0.0353, CG=-0.0367, CD2=-0.0502` (vs. `QM-rigid`: `CG=-0.0253, CD2=-0.0234, CE2=-0.0034`).
  - `TYR` SCRF: `CB=+0.0218, CD1/CD2=+0.0113, CE1/CE2=+0.0016, CZ=-0.0061, CG=-0.0154, OH=-0.0517` (vs. `QM-rigid`: `CZ=+0.0034`).
  - `PHE` SCRF: `CB=+0.0217, CD1/CD2=+0.0109, CZ=+0.0086, CE1/CE2=+0.0083, CG=-0.0132` (small exposed area on quaternary `CG` amplifies negative density).
  - `THR` SCRF: `CG2=+0.0130, CB=+0.0112, OG1=-0.0612`. `CYS` SCRF: `CB=+0.0097, SG=-0.0081`. `CSS` SCRF: `CB=+0.0122, SG=-0.0007`.

---

### 3. Block 3A — Upgraded Phase 5 Recognition & Breathing (`1VII, 1CRN, 1PGB`)

- **Geometric backbone disulfide recovery:** Native `1CRN` recovered **3/3** true disulfides (`(2,39) = 1.390 Å`, `(15,25) = 1.826 Å`, `(3,31) = 2.323 Å` min staggered `SG–SG`, zero `SSBOND` peeking); `41` decoys had at least one backbone-geometric disulfide pair.
- **200-seed 89-atom-type shuffles (`seeds 3401..3600`):**
  - Primary `replace_allatom_A7_living`: `57/72` vs null mean `54.410` (`max 58`, `p = 0.0945`, exact integer beat `True`).
  - Rescaled `replace_allatom_A7_living_at_gamma_eff_A3` (`scale_g3 = 2.9300`): `58/72` vs null mean `51.955` (`max 60`, `p = 0.0299`, exact integer beat `True`).
  - **Causal scope note on Phase 5 misses:** The `57/72` vs `58/72` (whole-residue) difference and the `47/72` collapse of `replace_burial_and_polar_sc_signed_living_diag` (which simultaneously swaps burial scoring and removes `polar_fwd_sc`) are diagnostic observations rather than single-factor causal proofs; isolating solute-source electrostatic partitioning and testing explicit internal H-bond/salt-bridge compensation remain next-step experiments.

| Phase 5 Arm | Static Wins (`1crn/1pgb/1vii`) | Mean Gap | Decoys < Native | `P_R(ext)` | `P_R(cmp)` | `P_R(nat)` |
|---|---:|---:|---:|---:|---:|---:|
| `baseline` | 58/72 (19/21/18) | +7.8040 | 0/0/0 | -1.8128 | -3.0503 | -0.2270 |
| `stageA6_allatom_anchor` | 58/72 (18/21/19) | +7.2236 | 0/0/0 | -1.8694 | -3.0991 | -0.3047 |
| `replace_allatom_A7_living` | 57/72 (17/21/19) | +7.1077 | 0/0/0 | -1.5951 | -2.8169 | -0.0720 |
| `replace_allatom_A7_living_no_css` | 57/72 (17/21/19) | +7.1084 | 0/0/0 | -1.5953 | -2.8171 | -0.0721 |
| `replace_allatom_A7_planar` | 57/72 (17/21/19) | +7.1614 | 0/0/0 | -1.5391 | -2.7654 | -0.0260 |
| `replace_allatom_A7_living_qm_rigid` | 57/72 (17/21/19) | +7.3445 | 0/0/0 | -1.6165 | -2.8633 | -0.1119 |
| `replace_allatom_A7_whole_res_living` | 58/72 (18/21/19) | +7.1123 | 0/0/0 | -1.9030 | -3.1255 | -0.3320 |
| `replace_allatom_A7_frozen_clr` | 58/72 (20/18/20) | +9.4238 | 0/0/0 | -0.2337 | -1.5986 | +1.0978 |
| `replace_allatom_A7_living_at_gamma_eff_A3` | 58/72 (19/19/20) | +8.5974 | 0/0/0 | -0.4074 | -1.7228 | +0.9276 |
| `replace_allatom_A7_whole_res_living_at_gamma_eff_A3` | 57/72 (17/21/19) | +8.6108 | 0/0/0 | -1.3093 | -2.6271 | +0.1657 |
| `replace_allatom_A7_frozen_clr_at_gamma_eff_A3` | 56/72 (20/18/18) | +10.0008 | 0/0/0 | +0.1357 | -1.2651 | +1.4131 |
| `replace_burial_and_polar_sc_signed_living_diag` | 47/72 (17/15/15) | +22.4952 | 0/0/1 | — | — | — |

---

### 4. Block 3B — All 4 Disjoint PDB Panels (`33` PDBs, `2,588` non-GLY)

#### 4.1 Residue-Level Factorial Comparison Across All Panels & Geometry Modes

| Panel | Geometry Mode | `h_A6` clip | `h_A7` clip | `s_A7` no-CSS | **`s_A7` signed+CSS** (`ρ_part`) | `min_pdb` | Perm `p` | Planar | Frozen | QM-rigid | `h_A3` vap→w |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Blind A.7 10-PDB (`978`) | `crystal_all_atom` | +0.4453 | +0.4010 | +0.4772 | **+0.4773** (+0.4703) | +0.2644 | 0.0050 | +0.4786 | +0.4930 | +0.4799 | +0.3135 |
| Blind A.7 10-PDB (`978`) | `rebuilt_all_atom` | +0.4568 | +0.4169 | +0.4968 | **+0.4969** (+0.4771) | +0.3098 | 0.0050 | +0.4976 | +0.5010 | +0.4974 | +0.3477 |
| Blind A.7 10-PDB (`978`) | `single_sphere` | +0.3856 | +0.3406 | +0.4134 | **+0.4134** (+0.4148) | +0.1396 | 0.0050 | +0.4159 | +0.4317 | +0.4167 | +0.2596 |
| Repeat A.6 10-PDB (`858`) | `crystal_all_atom` | +0.4286 | +0.4062 | +0.4530 | **+0.4530** (+0.4495) | +0.1896 | 0.0050 | +0.4538 | +0.4636 | +0.4587 | +0.3365 |
| Repeat A.6 10-PDB (`858`) | `rebuilt_all_atom` | +0.4496 | +0.4296 | +0.4904 | **+0.4904** (+0.4765) | +0.2451 | 0.0050 | +0.4912 | +0.4889 | +0.4928 | +0.3622 |
| Repeat A.6 10-PDB (`858`) | `single_sphere` | +0.3690 | +0.3474 | +0.3950 | **+0.3951** (+0.3957) | +0.1439 | 0.0050 | +0.3963 | +0.4070 | +0.3991 | +0.2851 |
| Repeat A.5 10-PDB (`698`) | `crystal_all_atom` | +0.5262 | +0.5186 | +0.5279 | **+0.5279** (+0.5169) | +0.2930 | 0.0050 | +0.5282 | +0.5258 | +0.5303 | +0.4693 |
| Repeat A.5 10-PDB (`698`) | `rebuilt_all_atom` | +0.5323 | +0.5251 | +0.5463 | **+0.5463** (+0.5210) | +0.3725 | 0.0050 | +0.5461 | +0.5366 | +0.5464 | +0.4896 |
| Repeat A.5 10-PDB (`698`) | `single_sphere` | +0.4386 | +0.4297 | +0.4425 | **+0.4425** (+0.4418) | +0.2009 | 0.0050 | +0.4434 | +0.4457 | +0.4446 | +0.3886 |
| Repeat 3-PDB (`54`) | `crystal_all_atom` | +0.4377 | +0.4377 | +0.4424 | **+0.4424** (+0.4407) | +0.0087 | 0.0100 | +0.4424 | +0.4263 | +0.4375 | +0.2687 |
| Repeat 3-PDB (`54`) | `rebuilt_all_atom` | +0.4563 | +0.4563 | +0.4339 | **+0.4339** (+0.4291) | +0.1855 | 0.0149 | +0.4339 | +0.4102 | +0.4281 | +0.2917 |
| Repeat 3-PDB (`54`) | `single_sphere` | +0.3299 | +0.3299 | +0.3145 | **+0.3145** (+0.3371) | -0.0047 | 0.0348 | +0.3145 | +0.2903 | +0.3079 | +0.1728 |

- **Burial fidelity (`rebuilt_all_atom` vs. `crystal_all_atom` [deposited 5 X-ray + 5 solution-NMR on Blind A.7] vs. `single_sphere`):**
  - Blind Stage A.7 10-PDB: rebuilt `ρ = 0.9341` (`MAE = 0.0755`) > sphere `ρ = 0.9243` (`MAE = 0.1437`); per-atom rebuilt fidelity `ρ = 0.7408`.
  - Matched-vs-prior clipping comparison on Blind A.7 10-PDB: `s_A7_signed_css` beats the matched Stage A.7 clipped living scale (`h_A7_clipped_living`) on **10/10** proteins on both deposited (`+0.4773` vs `+0.4010`) and rebuilt (`+0.4969` vs `+0.4169`) coordinates. Against the older Stage A.6 planar clipped baseline (`h_A6_clipped`), `s_A7_signed_css` raises pooled correlation (`+0.4453 → +0.4773` deposited, `+0.4568 → +0.4969` rebuilt) and wins on **8/10** individual proteins on both coordinate sets (`1NKL` and `1UOY` decline against `h_A6_clipped`).
  - Disulfide detection (`deposited / backbone-rebuilt`): Blind A.7 `14 / 13` (`12/14` exact pairs matched: `1KF5` 4/4, `1UOY` 4/4, `4PTI` 3/3, `1NKL` 1/3 exact plus 1 cross-pair `(69,75)` between adjacent terminal bridges → `26/28` disulfide cysteines labeled `CSS` and `0` false-positive cysteines on disulfide-free folds); Repeat A.6 `6 / 6` exact (`1HOE` 2/2, `1LZ1` 4/4); Repeat A.5 `0 / 0`; Repeat 3-PDB `0 / 0`.
  - **Frozen-CLR protein-ranking paradox (honest disclosure):** Despite failing Block 2 thermodynamics catastrophically (`MAE = 7.0241 kcal/mol`, getting only `2/5` hydrophilic signs `< 0` [`SER, ASN`] while flipping `THR, HIS, GLN, TYR` positive; frozen/living water cavity tension ratio spans `1.459–1.767×` across the 24 species and effective alkane transfer density is `2.4687×`), `frozen_static_CLR` achieves a slightly higher blind-panel protein burial Spearman `ρ` (`+0.4930` vs `+0.4773`, `58/72` Phase 5) and **retains that advantage even after residue-size adjustment** (`ρ_partial = +0.4898` vs `+0.4703`). Thus residue size alone does not account for this ranking advantage; why the thermodynamically broken frozen scale ranks burial slightly higher remains an open diagnostic observation, underscoring that chemical thermodynamics and protein burial must be evaluated jointly.

#### 4.2 Per-Protein Breakdown — Strictly Blind Stage A.7 Monomeric 10-PDB Panel (`978` non-GLY, Gate `G4b = PASS`)

| PDB | Non-GLY | SS (`cry/reb`) | Fid `ρ` | `h_A6` clip (cry) | **`s_A7` signed+CSS (cry)** | `s_A7` (reb) | `s_A7` (sph) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `1APS` | 90 | 0/0 | 0.9217 | +0.4895 | **+0.5355** | +0.5463 | +0.4755 |
| `1E2B` | 99 | 0/0 | 0.9507 | +0.3831 | **+0.4385** | +0.4259 | +0.3466 |
| `1HKA` | 150 | 0/0 | 0.9512 | +0.4990 | **+0.5368** | +0.5798 | +0.4736 |
| `1IFB` | 119 | 0/0 | 0.9162 | +0.4268 | **+0.4664** | +0.4852 | +0.3798 |
| `1IMQ` | 80 | 0/0 | 0.9345 | +0.5080 | **+0.5597** | +0.5413 | +0.4589 |
| `1K0S` | 142 | 0/0 | 0.9408 | +0.4441 | **+0.4752** | +0.4710 | +0.4430 |
| `1KF5` | 121 | 4/4 | 0.9427 | +0.4208 | **+0.4307** | +0.4366 | +0.3575 |
| `1NKL` | 74 | 3/2 | 0.9171 | +0.5711 | **+0.5164** | +0.6154 | +0.5457 |
| `1UOY` | 51 | 4/4 | 0.9355 | +0.5451 | **+0.4696** | +0.4779 | +0.4219 |
| `4PTI` | 52 | 3/3 | 0.8495 | +0.1385 | **+0.2644** | +0.3098 | +0.1396 |

#### 4.3 Per-Protein Breakdown — Repeat Stage A.6 10-PDB Panel (`858` non-GLY)

| PDB | Non-GLY | SS (`cry/reb`) | `h_A6` clip (cry) | **`s_A7` signed+CSS (cry)** | `s_A7` (reb) |
|---|---:|---:|---:|---:|---:|
| `1ACF` | 108 | 0/0 | +0.5006 | **+0.5534** | +0.6467 |
| `1BDD` | 59 | 0/0 | +0.5394 | **+0.5414** | +0.5964 |
| `1FEX` | 56 | 0/0 | +0.2069 | **+0.2337** | +0.3056 |
| `1HOE` | 67 | 2/2 | +0.2000 | **+0.1896** | +0.2451 |
| `1K85` | 82 | 0/0 | +0.3473 | **+0.3356** | +0.3001 |
| `1LZ1` | 119 | 4/4 | +0.4744 | **+0.5057** | +0.5191 |
| `1POU` | 66 | 0/0 | +0.5275 | **+0.4523** | +0.5236 |
| `1VCC` | 73 | 0/0 | +0.5228 | **+0.5502** | +0.6241 |
| `1WIT` | 87 | 0/0 | +0.4482 | **+0.4752** | +0.4329 |
| `2RN2` | 141 | 0/0 | +0.4394 | **+0.4757** | +0.4802 |

#### 4.4 Per-Atom Amphipathic Burial & Unconfounded Depth-Stratified Null + Secondary Within-Residue Diagnostics

> **Interpretive note (per Round 2 and Post-Run review cautions):** Passing the depth-stratified permutation null (`p = 0.0050`) and covalent-depth partial correlation (`ρ_partial_depth = +0.3011`) establishes genuine per-atom chemical association beyond covalent-depth tiers, though it combines both residue-type differences at fixed depth and internal orientation rather than isolating within-residue orientation alone. Purely within-residue orientation is inspected via fixed-chemistry `LYS (CB..CE vs NZ)` (strong on all panels) and `TYR (CG..CZ vs OH)` (positive point estimate but statistically uncertain on Blind A.7 deposited structures, `p = 0.428`), shown descriptively alongside the all-apolar `LEU/ILE/MET` stem-vs-tip geometric depth baseline (no formal between-group test comparing `LYS`/`TYR` directly against `LEU/ILE/MET` was run).

| Panel | Mode | Atoms | **`σ_liv` `ρ`** | `ρ_part(depth)` | Unres `p` | **Depth-Strat `p`** | `σ_frz` `ρ` | `σ_rig` `ρ` | Sign-Part `Δb` (`p`, PDBs+) | Fixed `TYR` ring−OH | Fixed `LYS` stem−NZ | Apolar `LIM` ctrl |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Blind A.7 10-PDB | `crystal_all_atom` | 4016 | **+0.3462** | +0.3011 | 0.0050 | 0.0050 | +0.3690 | +0.3911 | +0.1024 (`p=2.42e-14`, 10/10) | +0.0887 (`p=4.28e-01`) | +0.1803 (`p=4.25e-06`) | +0.0342 |
| Blind A.7 10-PDB | `rebuilt_all_atom` | 4016 | **+0.4249** | +0.3174 | 0.0050 | 0.0050 | +0.4405 | +0.4589 | +0.1848 (`p=8.01e-37`, 10/10) | +0.1779 (`p=1.00e-02`) | +0.3641 (`p=2.24e-17`) | +0.1153 |
| Repeat A.6 10-PDB | `crystal_all_atom` | 3477 | **+0.3305** | +0.3075 | 0.0050 | 0.0050 | +0.3752 | +0.3744 | +0.0807 (`p=1.32e-08`, 10/10) | +0.1544 (`p=9.39e-04`) | +0.2792 (`p=2.60e-09`) | +0.0594 |
| Repeat A.6 10-PDB | `rebuilt_all_atom` | 3477 | **+0.4059** | +0.3272 | 0.0050 | 0.0050 | +0.4343 | +0.4366 | +0.1676 (`p=3.23e-26`, 10/10) | +0.1544 (`p=9.39e-04`) | +0.3557 (`p=1.59e-15`) | +0.0797 |
| Repeat A.5 10-PDB | `crystal_all_atom` | 2994 | **+0.3874** | +0.3349 | 0.0050 | 0.0050 | +0.3928 | +0.4314 | +0.1435 (`p=3.35e-18`, 10/10) | +0.1160 (`p=2.07e-02`) | +0.2193 (`p=9.60e-06`) | +0.0307 |
| Repeat A.5 10-PDB | `rebuilt_all_atom` | 2994 | **+0.4449** | +0.3386 | 0.0050 | 0.0050 | +0.4476 | +0.4758 | +0.2249 (`p=5.65e-40`, 10/10) | +0.1750 (`p=3.77e-03`) | +0.3964 (`p=4.85e-17`) | +0.0893 |
| Repeat 3-PDB | `crystal_all_atom` | 274 | **+0.4364** | +0.3689 | 0.0050 | 0.0050 | +0.4561 | +0.4154 | +0.1860 (`p=9.57e-04`, 3/3) | +0.2097 (`p=2.50e-01`) | +0.2983 (`p=3.91e-03`) | +0.0903 |
| Repeat 3-PDB | `rebuilt_all_atom` | 274 | **+0.4384** | +0.3181 | 0.0050 | 0.0050 | +0.4221 | +0.4033 | +0.2167 (`p=9.57e-04`, 3/3) | +0.0808 (`p=2.50e-01`) | +0.3539 (`p=3.91e-03`) | +0.2525 |

---

### 5. Provenance, Immutability & Verification Receipts

- **Pre-run locked Git commit:** `a84c60b97a8a67cab35580ce11c4e3f1c9ea0228` (`git.dirty = False`, branch `exp/rung31-multiscale-protein-folding`)
- **`pre_run_bundle_sha256`:** `a743b39cd4de6b77e1b23c9f8f337e272290be3b2c02145ed5a24ef916fb6671` (`66` manifested files including all 55 pinned upstream inputs)
- **Lean 4 formalization:** `Tools/SignedAmphipathicLivingTransfer.lean` compiled with `-DwarningAsError=true` (`30/30` theorems, strictly `[propext, Classical.choice, Quot.sound]`, `0 sorryAx`), `axioms.txt` SHA-256 `ddf8af1e97c2cd9cbf176f63163d16d142f5186b133c1c6d3d3bb425091f2997`
- **Off-panel tests:** `python3 -B Tools/test_signed_amphipathic_living_transfer.py` — `7/7 PASS`
- **Sequential dual replay:** `diff -qr stagea7_run1 stagea7_run2` — exit `0` (byte-for-byte identical)
- **Standalone zero-repo-physics-import verifier:** `python3 -B Tools/check_signed_amphipathic_living_transfer.py docs/audits/signed-amphipathic-living-transfer --workers 8` — **`CHECK PASS`** (`max_err = 1.158e-12 < 1e-11`)
- **Sealed JSON SHA-256 digests:**
  - `source.json`: `5b48a93c3cf37f0669f3a06558c6702eb5e6b7b87346b55e02f9196bb5daa107`
  - `block1_living_curved_clr.json`: `16809740d656e0603a1d3eea82c2ee20321687abe4ac5b95099a756db35158d7`
  - `block2_amphipathic_clr_aa.json`: `4ae9540d3179d51f4ae335f434f966fc50f84b57e378ea3861c598a5bcb9cb19`
  - `block3_signed_protein_transfer.json`: `6c2e00e7409a4a693e3745ca3fe1b6440296fd8cc228cd66d79730ea1cde772f`
  - `summary.json`: `8d750a4d264cc59508b51f38fcd3ddaea0de18ed284f830d261dd46873bad884`

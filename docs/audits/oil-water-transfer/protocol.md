---
doc_id: foundation-oil-water-transfer-protocol-001
version: 1.0.1
last_updated: 2026-12-23
status: preregistered
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-hydration-zero-point-results-001
    relationship: follows
  - doc_id: foundation-whole-shell-hydration-results-001
    relationship: extends
  - doc_id: foundation-amino-chemistry-results-001
    relationship: extends
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [oil-water-transfer, cyclohexane, Carnahan-Starling, RSPT, Stokes-volume, Tang-Toennies, Grycuk-R6, Radzicka-Wolfenden, CliffordCLR, protein-folding, stageA4]
last_sync: 2026-12-23
sync_notes: R1 pre-run audit revisions (disclosed 1LE1/1L2Y/1FSD prior Rung 30/31 use as hydration-disjoint panel, added matched clipping-only isolation arm in Block 3A, tightened D1-D5 wording & RW1988 Table II col a citation, disclosed bulk-solvent visibility & oil-leg quadrature scope).
---

# Rung 31 Stage A.4 — Zero-Parameter Oil→Water Transfer Cycle Protocol (v1.0.1)

## 1. Objective & Physical Hypothesis

Sealed Stage A.3 (`docs/audits/hydration-zero-point/`, commit `d92bcfd3739f2bc9f6ed795e5fdbb1bbf67749fc`)
passed Gates C1, C2, C3, and C5 — collapsing Stage A.2's `+10.98 kcal/mol` vapor→water hydration
zero-point error down to **`MAE = 1.018 kcal/mol`**, **`mean(Pred − Exp) = -0.064 kcal/mol`**, and
**`ρ_s = 0.9604` (`p = 5.08 × 10⁻⁸`)** on the 14 Wolfenden 1981 Table I neutrals — while failing
Gate C4 (`54/72`, trailing both earlier scales at equal tension and matching random shuffles).

A concrete open mechanistic hypothesis emerged from Stage A.3: accurately computing **vapor→water**
hydration places aromatic and sulfur side chains (`PHE`, `MET`, `CYS`, `TRP`, `TYR`) on their true
slightly negative side of zero (because they slightly prefer liquid water over empty vacuum), so
the vapor→water clipping rule $h_{\text{A3}} \propto \max(0, \Delta G_{\text{vap}\to\text{water}})$
assigned zero burial weight to all five aromatic and sulfur residues. Real protein folding, however,
transfers side chains between an **oily hydrocarbon protein interior and surrounding liquid water**
(the classic **Radzicka & Wolfenden 1988**, *Biochemistry* 27(5):1664–1670, Table II, column a,
cyclohexane→water thermodynamic cycle), where aromatic and sulfur groups strongly prefer the
hydrocarbon medium over water:
$$\Delta G_{\text{oil}\to\text{water}}(M)
  = \Delta G_{\text{vap}\to\text{water}}(M) - \Delta G_{\text{vap}\to\text{oil}}(M).$$

**Stage A.4 hypothesis:** Applying the **exact same zero-parameter Stage A.3 physics engine**
(exact analytical Minkowski functionals + Scaled Particle Theory cavity work + full-$E(3)$
force-balanced Tang–Toennies Pauli repulsion & dispersion + Grycuk R6 Poisson Generalized Born
electrostatics) to a first-principles **liquid cyclohexane (`C₆H₁₂`)** hydrocarbon solvent built
strictly from our already-sealed Stage A atomic constants (`block1_atoms.json`, `block2_water.json`)
— with **zero continuous fitted parameters, zero empirical lookup tables in the new transfer
bridge, zero neural networks, and zero protein tuning** — will:
1. Reproduce bulk liquid cyclohexane (`ΔH_vap`, `ε_oil`, `γ_oil^SPT`) and basic oil–water
   immiscibility (`H₂O` prefers water; `C₆H₁₂` prefers oil);
2. Predict the **previously uninspected** 14-neutral Radzicka & Wolfenden (1988) Table II, column a
   cyclohexane→water laboratory benchmark accurately, recovering strictly positive transfer energies
   (`h_A4 > 0`) for all four alkanes AND aromatic/sulfur core residues (`PHE`, `MET`, `CYS`, `TRP`)
   while keeping strongly polar groups (`THR`, `SER`, `HIS`, `GLN`, `ASN`) and all four physiological
   ions strictly negative (`h_A4 == 0`);
3. Evaluate protein transfer on the locked repeat protein panel (`1VII`, `1CRN`, `1PGB`) across BOTH
   whole-scale replacement at microscopic $\gamma_{\text{oil}\to\text{water}}^{\text{A4}}$ and at
   Stage A.3's exact $\gamma_{\text{eff}}^{\text{A3}}$, PLUS a matched clipping-only isolation arm
   restoring solely the five previously vapor-clipped aromatic/sulfur residues (`PHE, MET, CYS, TRP, TYR`)
   at $\gamma_{\text{eff}}^{\text{A3}}$, AND evaluate native-core burial on a hydration-disjoint
   three-protein experimental PDB panel (`1LE1` Trpzip2, `1L2Y` Trp-cage, `1FSD` FSD-1).

> **Explicit Scope, Zero-Parameter Hygiene & Pre-Registered Disclosures:**
> 1. **Zero-table & zero-fitting scope:** Zero continuous fitted parameters and zero empirical lookup
>    tables apply strictly to the newly derived Stage A.4 oil medium and oil→water transfer bridge
>    ($V_{\text{vdW}}, y_{\text{cyc}}, \rho_{\text{CH}_2}, \varepsilon_{\text{oil}}, \gamma_{\text{oil}}^{\text{SPT}},
>    W_{\text{cav}}^{\text{oil}}, \Delta G_{\text{vdW}}^{\text{oil}}, \Delta G_{\text{elec}}^{\text{oil}},
>    \Delta G_{\text{oil}\to\text{water}}, \gamma_{\text{oil}\to\text{water}}^{\text{A4}}, h_{\text{A4}}$).
>    The locked Phase 5 protein background (`bend_model.py`, `hydration_model.cpp`) remains untouched.
> 2. **Bulk solvent design visibility & ablation disclosure (no amino-acid/protein leakage):**
>    The geometric relative covalent-contraction factor $f_{\text{rel}} = f_{\text{cov}}(\text{C}_6\text{H}_{12}) / f_{\text{cov}}(\text{H}_2\text{O})$
>    and the sterically excluded oil Born boundary $K_{\text{SAS,oil}}$ (versus $K_{\text{vdW}}$ in water)
>    were adopted with pure bulk cyclohexane properties (`ΔH_vap`, `ε_oil`, `γ_oil^SPT`) and pure
>    2-solvent immiscibility (`H₂O` vs `C₆H₁₂`) visible during Block 1 design, prior to running any
>    amino-acid or protein calculation. Note that the self-consistent methylene density
>    $\rho_{\text{CH}_2} \approx 0.0242\;\text{Å}^{-3}$ sits 28% below experimental liquid cyclohexane
>    (`0.0334 Å⁻³`), mirroring Stage A.3's tetrahedral water density `ρ_tet` (−27%), and is offset in
>    Clausius–Mossotti $\varepsilon_{\text{oil}}$ by the larger free-atom polarizability. Both the
>    unscaled `f_rel = 1.0` oil ablation and the unshifted `K_vdW` oil Born-boundary ablation are
>    computed on all 22 species in Block 2 and will be reported transparently in the final results
>    regardless of whether they diverge from the primary model. The 14-neutral Radzicka–Wolfenden (1988)
>    amino-acid benchmark (Block 2), the locked repeat protein panel (Block 3A), and the hydration-disjoint
>    3-PDB burial endpoint (Block 3B) remain **strictly blind** prior to the locked confirmatory run.
> 3. **Temperature, ionization & panel scope disclosures:**
>    - Bulk water and cyclohexane are evaluated at physiological `T = 310 K`, while Radzicka & Wolfenden
>      (1988, Table II, column a) was measured at `298 K` (`25 °C`) and includes a pH 7 ionization
>      correction (notably relevant for neutral-model `HIS`); Spearman $p$-values on $n = 14$ use SciPy's
>      asymptotic two-sided $t$-approximation with tied `ILE/LEU = 4.92` reference ranks.
>    - Block 3A (`1VII`, `1CRN`, `1PGB`) is a locked repeat panel. Block 3B (`1LE1`, `1L2Y`, `1FSD`) is
>      **disjoint from Block 3A and never used in Stages A–A.3** (`2GB1`, the NMR twin of `1PGB`, is
>      excluded), though these three structures previously served as reference folds in earlier Rung 30/31
>      backbone/contact audits; this Block 3B burial-correlation endpoint is new and strictly blind.
> 4. **Living-vs-frozen disclosures:** Block 1 tests a living curved-interface `CliffordCLR` oil
>    network against a frozen-bulk `CliffordCLR` control across 5 radii (`3.5..16.0 Å`), verifying
>    strict variational energy lowering and exact RK4 Lyapunov monotonicity. In Blocks 2–3, however,
>    the analytical SPT cavity law is anchored to bulk constants whose underlying Stage A `living`
>    vs `frozen` atomic clouds differ only by `~1e-9`; therefore `replace_burial_frozen` in Block 3A
>    is a pre-registered expected null control and **no living-vs-frozen protein-transfer advantage
>    claim** will be drawn from Stage A.4.

## 2. Immutable Pinned Upstream Inputs (14 Read-Only Files)

Every run verifies exact SHA-256 digests on disk before computing anything:
- **Stage A sealed chemistry library (`docs/audits/amino-chemistry/`):**
  - `block1_atoms.json` (`7e77e6165660ba1600f8510f43f29b8e934f3f8d2b06680e23d10e4941daa9e6`)
  - `block2_water.json` (`ca36e5cab71157f61d5d9cf2a99e5a86fc4ccd47bb6d0de3c889c8476241c74f`)
  - `block4_amino_acids.json` (`c7624da22fd827a7a47f52dafa3145eea4027ea8995fc66332fe17e82a22c223`)
  - `source.json` (`f195e7b3cbb6be573a77e5dca25acf17baebddcbc214a540726882dbfafdaef9`)
- **Stage A.2 & A.3 sealed hydration libraries:**
  - `docs/audits/whole-shell-hydration/block2_whole_shell_aa.json` (`b3748321f2c09e9ef43fde4f85f1630256cb8c511e41df2d887391014da91103`)
  - `docs/audits/hydration-zero-point/block1_water_rspt.json` (`283d7cbed7415f4517caec446c7dc148b8dfab12f93065c374810614a6681c92`)
  - `docs/audits/hydration-zero-point/block2_hydration_zero_point.json` (`fc4bc7ff733501cdabdf3e9811987f94c90ccdf9c1c84bd22efe91d53b24f89e`)
- **Locked Phase 5 repeat benchmark (`docs/audits/hydration-shell/`, accessed ONLY in Block 3A):**
  - `inputs.json.gz` (`6414b94d124a0ced35d89e5d8462085616ce7e636346044e8aa35e522bb3bf08`)
  - `labels.json.gz` (`4ef3dac545f43028c4786f63e62a6db78e5d56e0fbc630488d013d77f8895c61`)
  - `graded.json.gz` (`1c1ce2a155d5689a5754596e4b3e71887baef4bdc5ad5fd9924d60b4f486e162`)
  - `native_trajectories.json.gz` (`57b3efb264129eabbc70a4450660b98a223a086b3c0d7d404555ebfeba4af1a1`)
- **Pinned hydration-disjoint experimental RCSB PDBs (`experiments/lattice_physics/data/pdb_rung30_v1/`, accessed ONLY in Block 3B):**
  - `pdb_00001le1.pdb.gz` (`0ccbb4ba35fcb21cfcd072ef70ba660cb4c2161f7b2d33721cd6de06a8cb7686`)
  - `pdb_00001l2y.pdb.gz` (`7659989e3e743ef49db866b95b2178033997a065d5657d0e8f848e93ca583308`)
  - `pdb_00001fsd.pdb.gz` (`cb7f4031dad807f7d0276fcb5dbedee4cb93ec7b9ff9b2db410ab4b33a62fdb5`)

## 3. Four Computational Blocks

### Block 1 — Exact Stokes Volume, Liquid Cyclohexane (`C₆H₁₂`) EOS, Living Curved `CliffordCLR`, Pair Force Balance & 2-Solvent Immiscibility
1. **Exact Analytical Minkowski Volume $V_{\text{vdW}}(M)$ via Stokes' Theorem on $S^2$:**
   Extending Stage A.3's stereographic Green engine $(A_{\text{vdW}}, H_{\text{vdW}}, \chi)$, computes
   the exact analytical volume of any union of balls $K = \bigcup_i B(\mathbf{c}_i, R_i)$:
   $$V_{\text{vdW}}(M) = \frac{1}{3}\sum_{i=1}^N \big(R_i^3\,\Omega_i + R_i^2\,\mathbf{c}_i \cdot \mathbf{m}_i\big), \qquad
     \mathbf{m}_i = \int_{S_i^{\text{exp}}} \mathbf{u}\, d\Omega = \frac{1}{2}\oint_{\partial S_i^{\text{exp}}} \mathbf{u} \times d\mathbf{u},$$
   with closed-form latitude-arc antiderivatives certified in `Tools/OilWaterTransfer.lean` and exact
   closed-surface translation closure $\|\sum_i R_i^2 \mathbf{m}_i\| < 10^{-12}$.
2. **Exact Chair Cyclohexane (`C₆H₁₂`) & Relative Covalent-Volume Contraction $f_{\text{rel}}$:**
   Constructs idealized tetrahedral chair `C₆H₁₂` (`r_CC = 1.54 Å`, `r_CH = 1.09 Å`, `θ = arccos(-1/3)`)
   with sealed `R_vdW(C)`, `R_vdW(H)`. Computes exact analytical $V_{\text{vdW}}(\text{C}_6\text{H}_{12})$,
   $V_{\text{vdW}}(\text{H}_2\text{O})$, $R_{\text{cyc}} = (3 V_{\text{vdW}}(\text{C}_6\text{H}_{12}) / 4\pi)^{1/3}$,
   and the parameter-free geometric covalent-contraction ratio relative to Stage A.3's water reference:
   $$f_{\text{cov}}(M) = \frac{V_{\text{vdW}}(M)}{V_{\text{free}}(M)}, \qquad
     f_{\text{rel}} = \frac{f_{\text{cov}}(\text{C}_6\text{H}_{12})}{f_{\text{cov}}(\text{H}_2\text{O})}.$$
3. **Exact Force Balance Across All 12 `element–{C, H}` Pairs:**
   For every `{H, C, N, O, P, S} × {C, H}` pair in `block1_atoms.json`, solves $U'_{iw}(R_{c,iw}) = 0$
   analytically, verifying $|U'(R_c)| < 10^{-12}$, $A_{iw} > 0$, $x_c > 8.0$, and $U(R_c) < 0$.
4. **Self-Consistent Zero-Pressure Carnahan–Starling + TT-vdW Liquid Cyclohexane EOS (`T = 310 K`):**
   Evaluates chair `C₆H₁₂`'s exact ray-interval self-interaction $I_{\text{self}} < 0$ in a `{C, 2H}`
   continuum outside $R_{\text{vdW},i} + R_{\text{vdW}}(\text{C})$, sets $a_{\text{cyc}} = -3 f_{\text{rel}} I_{\text{self}}$,
   and solves the zero-pressure Carnahan–Starling liquid equilibrium equation
   $$g_{\text{CS}}(y_{\text{cyc}}) \equiv \frac{1 + y_{\text{cyc}} + y_{\text{cyc}}^2 - y_{\text{cyc}}^3}{y_{\text{cyc}}(1 - y_{\text{cyc}})^3}
     = \frac{a_{\text{cyc}}}{k_B T \, V_{\text{vdW}}(\text{C}_6\text{H}_{12})}$$
   for its unique liquid root $y_{\text{cyc}} \in (\tfrac{1}{4}, 1)$ (uniqueness proved in
   `Tools/OilWaterTransfer.lean`), yielding:
   - $\rho_{\text{cyc}} = y_{\text{cyc}} / V_{\text{vdW}}(\text{C}_6\text{H}_{12})$, $\rho_{\text{CH}_2} = 6 \rho_{\text{cyc}}$,
     $\Delta H_{\text{vap}} = a_{\text{cyc}} \rho_{\text{cyc}} + k_B T$;
   - Zero-dipole Clausius–Mossotti static dielectric:
     $\alpha_{\text{CH}_2}^{\text{eff}} = f_{\text{rel}}(\alpha_{\text{C}} + 2\alpha_{\text{H}})$,
     $\phi_{\text{oil}} = \frac{4\pi}{3}\rho_{\text{CH}_2}\alpha_{\text{CH}_2}^{\text{eff}}$,
     $\varepsilon_{\text{oil}} = (1 + 2\phi_{\text{oil}})/(1 - \phi_{\text{oil}})$;
   - Exact Reiss–Frisch–Lebowitz / Pierotti Scaled Particle Theory morphometric cavity coefficients at $P = 0$:
     $$c_0^{\text{oil}} = -k_B T \ln(1 - y_{\text{cyc}}), \quad
       c_1^{\text{oil}} = \frac{3 y_{\text{cyc}} k_B T}{4\pi (1 - y_{\text{cyc}}) R_{\text{cyc}}}, \quad
       \gamma_{\text{oil}}^{\text{SPT}} = \frac{k_B T}{4\pi R_{\text{cyc}}^2}
       \left[\frac{3 y_{\text{cyc}}}{1 - y_{\text{cyc}}} + \frac{9 y_{\text{cyc}}^2}{2(1 - y_{\text{cyc}})^2}\right].$$
5. **Living vs. Frozen-Bulk Curved `CliffordCLR` Oil Interface & Pure 2-Solvent Immiscibility:**
   Anchors the living oil-interface `CliffordCLR` network (`r_bulk = 6, c_bulk = 5/6, c_surf = 5/8`) to
   $\Delta F_{\text{surf}}^{\text{oil}} = \gamma_{\text{oil}}^{\text{SPT}} (\pi R_{\text{cyc}}^2)$,
   verifying RK4 Lyapunov monotonicity (`bulk -> wall`, `wall -> bulk`, stationary exact-zero control)
   and strict variational lowering $\Delta F_{\text{living}}(R) < \Delta F_{\text{frozen-bulk}}(R)$
   across $R_{\text{SAS}} \in \{3.5, 5.0, 7.5, 12.0, 16.0\}\;\text{Å}$ (spanning below and above
   the oil crossover $R_{\text{crit}}^{\text{oil}} = 5 R_{\text{cyc}}$). Evaluates pure `H₂O` and
   `C₆H₁₂` in both sealed Stage A.3 water and Stage A.4 cyclohexane oil to verify basic oil–water
   immiscibility before evaluating any amino acid.

### Block 2 — Exact Oil→Water Transfer Cycle Across All 22 Sealed Species & Blind Radzicka–Wolfenden (1988) Benchmark
For every sealed Stage A species $M$ (`block4_amino_acids.json`, reading `symbols`, `xyz_ang`, `q_esp`,
and directly reading SHA-256-verified sealed Stage A.3 $\Delta G_{\text{vap}\to\text{water}}^{\text{A3}}(M)$
from `docs/audits/hydration-zero-point/block2_hydration_zero_point.json`):
1. **Morphometric SPT Cavity Work in Liquid Cyclohexane:**
   $$W_{\text{cav}}^{\text{oil}}(M) = c_0^{\text{oil}}\,\chi(M) + c_1^{\text{oil}}\,H_{\text{vdW}}(M) + \gamma_{\text{oil}}^{\text{SPT}}\,A_{\text{vdW}}(M).$$
2. **Exact Full-$E(3)$ Ray-Interval TT Pauli Repulsion + Dispersion in `{C, 2H}` Oil (`N_rays = 2048` + `4096` oil-leg audit):**
   On $K_{\text{SAS,oil}}$ ($R_{\text{SAS,oil},k} = R_{\text{vdW},k} + R_{\text{vdW}}(\text{C})$),
   $$\Delta G_{\text{vdW}}^{\text{oil}}(M) = \rho_{\text{CH}_2}\,f_{\text{rel}}\sum_{i \in M}\frac{4\pi}{N_{\text{rays}}}
     \sum_{\hat{\mathbf{d}}}\sum_{[a,b]\subset [R_{\text{SAS,oil},i},\infty)} \sum_{s \in \{\text{C}, 2\text{H}\}}
     \Big[A_{is}\big(e_2(b_{is}, a) - e_2(b_{is}, b)\big) - C_{6,is}\big(w_6(b_{is}, a) - w_6(b_{is}, b)\big)\Big].$$
3. **Exact Grycuk R6 Poisson Generalized Born Electrostatics in Nonpolar Oil ($\Delta G_{\text{elec}}^{\text{oil}}$):**
   Because nonpolar cyclohexane has no hydrogen-bonding protons and its polarizable carbon centers are
   sterically excluded from $K_{\text{SAS,oil}}$, oil Born radii $B_i^{\text{R6,oil}}$ are integrated
   outside $K_{\text{SAS,oil}}$ ($R_{\text{vdW},k} + R_{\text{vdW}}(\text{C})$), certifying
   $R_{\text{vdW},i} + R_{\text{vdW}}(\text{C}) \le B_i^{\text{R6,oil}} \le B_i^{\text{CFA,oil}}$ and
   $B_i^{\text{R6,oil}} \ge B_i^{\text{R6,water}}$, feeding Still's GB equation with Stage A ESP
   charges $q_i$ and $\varepsilon_{\text{oil}}$. *(Explicit sensitivity ablations with unshifted
   `K_vdW` oil Born boundary AND unscaled `f_rel = 1.0` oil EOS are also recorded for all 22 species.)*
4. **Composite Oil→Water Transfer Energy, Transfer Tension & Normalized Core Weights:**
   $$\Delta G_{\text{vap}\to\text{oil}}^{\text{A4}}(M) = W_{\text{cav}}^{\text{oil}}(M) + \Delta G_{\text{vdW}}^{\text{oil}}(M) + \Delta G_{\text{elec}}^{\text{oil}}(M),$$
   $$\Delta G_{\text{oil}\to\text{water}}^{\text{A4}}(M) = \Delta G_{\text{vap}\to\text{water}}^{\text{A3}}(M) - \Delta G_{\text{vap}\to\text{oil}}^{\text{A4}}(M),$$
   $$\gamma_{\text{oil}\to\text{water}}^{\text{A4}} = \frac{1}{4}\sum_{a \in \{\text{ALA,VAL,LEU,ILE}\}} \frac{\Delta G_{\text{oil}\to\text{water}}^{\text{A4}}(a)}{A_{\text{SAS}}^{\text{water}}(a)},$$
   $$h_{\text{A4}}(\text{Xaa}) = \begin{cases} 0 & \text{if Xaa} = \text{GLY}, \\ \max\!\big(0, \Delta G_{\text{oil}\to\text{water}}^{\text{A4}}(\text{Xaa})\big) / \max_{u \in \text{N14}} \Delta G_{\text{oil}\to\text{water}}^{\text{A4}}(u) & \text{otherwise.} \end{cases}$$
   Benchmarked blind against **Radzicka & Wolfenden (1988), *Biochemistry* 27(5):1664–1670, Table II, column a**
   (14 neutral compounds: `ILE +4.92, LEU +4.92, VAL +4.04, PHE +2.98, MET +2.35, TRP +2.33, ALA +1.81, CYS +1.28, TYR -0.14, THR -2.57, SER -3.40, HIS -4.66, GLN -5.54, ASN -6.64 kcal/mol`).

### Block 3A — Read-Only Zero-Fitting Repeat Protein Transfer (`1VII`, `1CRN`, `1PGB`)
Evaluated with locked `hydration_model.cpp`, pinned `native_trajectories.json.gz`, exact `tip_coarse.py`
virtual `CB`, and exact analytical side-chain `SASA_shell` across **12 named arms** + 200-seed shuffled
nulls (`seeds 3201..3400`) at BOTH $\gamma_{\text{oil}\to\text{water}}^{\text{A4}}$ AND $\gamma_{\text{eff}}^{\text{A3}}$:
- `baseline`
- `replace_burial_living` (**Primary:** `h_A4` at $\gamma_{\text{oil}\to\text{water}}^{\text{A4}}$)
- `replace_burial_frozen` (expected-null control at $\gamma_{\text{oil}\to\text{water}}^{\text{A4}}$)
- `stageA3_h_at_gamma_A4`, `stageA2_h_at_gamma_A4`, `stageA_h_at_gamma_A4` (equal-tension isolation controls at $\gamma_{\text{oil}\to\text{water}}^{\text{A4}}$)
- `h_A4_at_gamma_eff_A3` (**Whole-Scale Equal-Tension Replacement:** `h_A4` at Stage A.3's exact $\gamma_{\text{eff}}^{\text{A3}} = 0.05191$)
- `stageA3_plus_unclipped_aromatic_sulfur_at_gamma_eff_A3` (**Matched Clipping-Only Isolation Arm:** retains exact `h_A3` weights on all residues except `PHE, MET, CYS, TRP, TYR`, which take `h_A4`, evaluated at Stage A.3's exact $\gamma_{\text{eff}}^{\text{A3}}$)
- `stageA3_h_at_gamma_eff_A3` (Stage A.3 regression anchor: `54/72`, `0/0/0`, `P_R(ext) = -1.485493`)
- `stageA2_h_at_gamma_eff_A3` (Stage A.2 regression anchor: `58/72`, `0/0/0`, `P_R(ext) = -0.588100`)
- `stageA_h_at_gamma_eff_A3` (equal-tension Stage A isolation control at $\gamma_{\text{eff}}^{\text{A3}}$)
- `stageA_unbalanced_reference` (Stage A regression anchor: `60/72`, `3` below `1VII`, `P_R(ext) = +5.028481`)
- `shuffled_h_null_at_gamma_A4` and `shuffled_h_null_at_gamma_eff_A3` (`200` permutations of `h_A4` each).

### Block 3B — Hydration-Disjoint 3-PDB Experimental Native-Core Burial (`1LE1`, `1L2Y`, `1FSD`)
Reads pinned experimental structures (`1LE1` Trpzip2, 12 res / 11 non-GLY; `1L2Y` Trp-cage, 20 res /
17 non-GLY; `1FSD` FSD-1, 28 res / 26 non-GLY; total 60 residues / 54 non-GLY side chains, Model 1,
Chain A, altloc `""/"A"`, complete `N, CA, C, O` backbones — disjoint from Block 3A and never used
in Stages A–A.3, previously used in earlier Rung 30/31 backbone/contact audits, strictly blind for
this burial endpoint), builds exact `tip_coarse.py` virtual `CB` side-chain spheres (same `R_tip` + `R_w`
shell geometry as Block 3A), and computes each non-GLY residue's exact analytical fractional burial:
$$b_r = 1 - \frac{\Omega_{\text{nat}}(r)}{4\pi}
  = 1 - \frac{\text{SASA}_{\text{nat}}(r)}{4\pi (R_{\text{tip},r} + R_w)^2} \in [0, 1].$$
Evaluates pooled (54 non-GLY residues) and per-protein Spearman rank correlation $\rho(h, b)$ (with
constant-vector guard reporting `null` on per-protein constant weights such as `h_A3` on `1LE1`),
exact 200-seed amino-acid-weight permutation null (`seeds 3201..3400` shuffling the 19 non-GLY
weights), size-residualized partial Spearman controlling for $R_{\text{tip},r}$, and direct
comparison against `h_A3`, `h_A2`, and `h_A`.

## 4. Pre-Registered Acceptance Gates (Strict Code = Protocol Parity)

| Gate | Pass Condition |
|---|---|
| **D1** | Exact Stokes analytical `V_vdW` has `\|\|Σ R_i² m_i\|\| < 1e-12` and `χ == 1` on `H₂O` and `C₆H₁₂`; `0 < f_cov(C₆H₁₂) < f_cov(H₂O) < 1`; all 12 `element–{C,H}` pairs satisfy `\|U'(R_c)\| < 1e-12`, `A_iw > 0`, `x_c > 8.0`, `U(R_c) < 0`; unique CS root `y_cyc ∈ (0.30, 0.65)` (`\|g_CS(y_cyc) - a_cyc/(k_B T V_cyc)\| < 1e-12`), `ΔH_vap ∈ [5.0, 11.0] kcal/mol`, `ε_oil ∈ [1.5, 2.8]`, `γ_oil^SPT ∈ [15.0, 35.0] mN/m` with `0 < γ_oil^SPT < γ_CP`, `c₀^oil, c₁^oil > 0`; living oil `CliffordCLR` RK4 `max_step_dF ≤ 1e-12` + convergence + exact-zero control AND strict `ΔF_living < ΔF_frozen_bulk` at all 5 test radii (`3.5..16.0 Å`); 2-solvent immiscibility `ΔG_oil→water(H₂O) < -2.0` AND `ΔG_oil→water(C₆H₁₂) > +3.0 kcal/mol`. |
| **D2** | Across all 22 species: `χ_vdW == 1`, `V_vdW > 0`, `A_vdW > 0`, `H_vdW > 0`, `\|\|Σ R_i² m_i\|\| < 1e-12`, `W_cav^oil > 0`, `ΔG_vdW^oil < 0`, `ΔG_elec^oil ≤ 0`; full `E(3)` (rotation + reflection + translation) mixed relative/absolute error `\|Δ\| / max(1, \|val\|) < 1e-10` on `V_vdW, A_vdW, H_vdW, W_cav^oil` and `< 1e-11` on `ΔG_vdW^oil, ΔG_elec^oil`; every atom satisfies `R_vdW,i + R_C - 1e-12 ≤ B_i^{R6,oil} ≤ B_i^{CFA,oil} + 1e-12` AND `B_i^{R6,oil} ≥ B_i^{R6,water} - 1e-12`; oil-leg quadrature refinement `max \|ΔG_vap→oil(2048) - ΔG_vap→oil(4096)\| < 0.05 kcal/mol` (sealed water fixed); `0 < γ_oil→water^A4 < γ_CP`. |
| **D3** | On the **blind** 14-neutral Radzicka–Wolfenden (1988) Table II, column a cyclohexane→water benchmark: `ρ_s ≥ 0.85` AND asymptotic two-sided `p < 1e-3`, beating `\|ρ(SASA_tot)\|` AND Stage A.3's vapor→water `ρ` vs RW1988; `MAE < 2.5 kcal/mol` AND `\|mean(Pred − Exp)\| < 2.0 kcal/mol`; **exact core-hydrophobic sign recovery:** all 8 hydrophobic neutrals (`ALA, VAL, LEU, ILE, PHE, MET, CYS, TRP`) strictly `> 0` (`h_A4 > 0`) AND all 5 strongly hydrophilic neutrals (`THR, SER, HIS, GLN, ASN`) strictly `< 0` (`h_A4 == 0.0`); AND all 4 physiological ions (`ASP⁻, GLU⁻, LYS⁺, ARG⁺`) strictly `< -20.0 kcal/mol` (below all 14 neutrals, `h_A4 == 0.0`). |
| **D4** | **D4a (Locked Repeat Panel):** BOTH whole-scale equal-tension replacement `h_A4_at_gamma_eff_A3` (`≥ 58/72` wins, `0/48` below native per target, exact integer superiority vs 200-seed shuffle mean at `γ_eff^A3`, `ΔP_R(ext) > +0.5` with `P_R(ext) > P_R(cmp)`) AND primary `replace_burial_living` (`≥ 58/72` wins, `0/48` below native per target, exact integer superiority vs 200-seed shuffle mean at `γ_oil→water^A4`); matched clipping-only arm `stageA3_plus_unclipped_aromatic_sulfur_at_gamma_eff_A3` is reported alongside to isolate aromatic/sulfur restoration from whole-scale renormalization. **D4b (Hydration-Disjoint 3-PDB Panel `1LE1, 1L2Y, 1FSD`, 54 non-GLY residues):** pooled `ρ(h_A4, burial) > 0.35`, one-sided permutation `p ≤ 0.05` (200 AA-weight shuffles), and `ρ(h_A4, burial) > ρ(h_A3, burial)` (with non-constant positive correlation on `1LE1` where `h_A3 ≡ 0`). *(Descriptive scale-specific advantage on D4a additionally requires beating all three prior scales at equal tension with shuffle `p ≤ 0.05` — note this tests significance against shuffled `h_A4`, not pairwise statistical superiority over prior scales.)* |
| **D5** | `Tools/OilWaterTransfer.lean` compiles with `-DwarningAsError=true` (`0 sorryAx`, `[propext, Classical.choice, Quot.sound]` only); `Tools/test_oil_water_transfer.py` 100% PASS (including off-panel driver-vs-checker kernel parity); standalone `Tools/check_oil_water_transfer.py` independently verifies all 14 upstream pins, all manifested files on disk, Stage A/A.2/A.3 regression anchors (`< 1e-11`), Blocks 1–3B (including ablations, oil-leg 4096-ray convergence, all 12 arms, compact/extended/native breathing, per-PDB/partial Spearman, and all 200 regenerated shuffles), and Gates D1–D4 at `< 1e-11`; clean locked Git commit + bit-exact sequential Run 1 vs Run 2 (`diff -qr` exit `0`). |

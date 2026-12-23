---
doc_id: foundation-oil-water-transfer-results-001
version: 1.0.1
last_updated: 2026-12-23
status: sealed
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-oil-water-transfer-protocol-001
    relationship: implements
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
sync_notes: Sealed Stage A.4 results after read-only Astra post-run audit revisions (count-free plain-English opening, qualified TYR and separate-ion sign recovery, precise repeat-panel total/pressure wording, corrected proline N-methylpyrrolidine chemistry, narrowed flat-hairpin burial explanation, precise checker-only relock description, and exact rounding in D1/D2 receipts).
---

# Rung 31 Stage A.4 — Zero-Parameter Oil→Water Transfer Cycle Results

## Plain-English Conceptual Story

### What was the hypothesis we were testing?
In our previous hydration study, modeling how amino-acid side chains move from empty vapor into liquid water reproduced measured water affinities closely, yet weakened folded-protein recognition. Because aromatic-ring and sulfur-containing side chains slightly prefer liquid water over empty vacuum, a vapor-to-water burial rule gave them no core-seeking reward.

Real protein folding, however, moves side chains between an oily hydrocarbon interior and surrounding liquid water rather than between empty space and water. Here we tested whether applying the same zero-tuning physics engine—built strictly from pure math, geometry, and our already-locked atomic properties, with no fitted knobs, no neural networks, no new lookup tables, and no protein tuning—to liquid cyclohexane would reproduce bulk oil properties and oil–water separation, accurately predict a previously uninspected laboratory benchmark of oil-to-water side-chain transfers, restore burial rewards for aromatic and sulfur side chains, rescue folded-protein recognition on our locked repeat proteins, and track core burial on a separate panel of experimental protein structures.

### Did it pass, fail, or come back mixed?
**Mixed—a clear advance on blind transfer chemistry and repeat-panel recovery, alongside important failures.**

- The first-principles liquid oil model passed its bulk-property, adaptive interfacial network, and oil–water separation checks.
- On the strictly blind laboratory benchmark of neutral side chains moving from oil into water, the zero-tuning cycle passed every preregistered criterion—sorting neutral side chains into nearly exact rank order, recovering every preregistered hydrophobic and strongly hydrophilic sign, and cutting prediction error sharply compared with vapor-to-water alone (while borderline tyrosine still landed slightly positive against a slightly negative measured value). On the separate charged-ion separation test, every physiological ion landed well on the water-preferring side of our predefined cutoff.
- On our locked repeat protein panel, the oil-to-water scale passed the rescue check across the tested surface tensions—restoring the earlier overall recognition score and reducing the average tendency of extended chains to open, while beating randomly shuffled weights at its own microscopic transfer tension. It matched the untouched baseline and tied or trailed the strongest earlier scales at the tested tensions.
- **The failed checks:**
  - Inside the oil-exactness check, every geometric, symmetry, shielding-order, and resolution check passed, yet the strict sign check on oil electrostatic energy caught a tiny positive numerical artifact on the purely oily alkane side chains and the neutral proline ring analogue.
  - On the separate experimental protein panel, pooled core-burial correlation rose well above the vapor-to-water scale and beat randomly shuffled amino-acid weights, yet fell slightly short of our preregistered correlation bar and turned slightly negative on the smallest flat hairpin structure.

### Mechanically, *why* did it behave that way?
- **Why blind oil-to-water chemistry improved so sharply:** Taking the difference between water affinity and oil affinity cancels out the short-range attraction that makes aromatic rings and sulfur groups look weakly water-loving relative to empty space. Because liquid oil supplies comparable short-range contact attraction without water's strong polarity, oily, aromatic, and sulfur side chains strongly favor the oil phase while strongly polar and charged side chains favor water. Our control comparisons confirm that both physical features of the oil medium—accounting for how covalent bonding shrinks molecular volume relative to free atoms, and keeping bulky nonpolar oil carbons outside the solute's contact shell when computing dielectric shielding—cut laboratory prediction error sharply. We note transparently that the bulk oil model runs at body temperature whereas the laboratory benchmark was measured at room temperature with a neutral-pH adjustment, and that pure bulk liquid cyclohexane properties and pure-solvent oil–water immiscibility were visible while formulating the oil medium before any amino-acid or protein calculation was run.
- **Why the strict oil-electrostatics sign check failed slightly:** The pairwise electrostatic shortcut carried over from the water model is not guaranteed to stay strictly negative when a neutral molecule carries small alternating partial charges inside a widened nonpolar dielectric cavity. That mathematical property of the shortcut produced a tiny positive electrostatic artifact on the alkane side chains and the neutral proline ring analogue while leaving strongly polar and charged molecules well-behaved.
- **What the repeat-protein controls actually isolate:** Comparing the full oil-to-water scale against a matched control that restored only the previously zeroed aromatic and sulfur side chains shows that unclipping those groups accounts for part of the overall recognition recovery and most of the reduction in extended-chain opening tendency, while full oil-to-water reweighting recovers the rest of the total score. Even so, individual lost pairs were not universally recovered, the extended-chain average pressure stayed negative rather than turning inward, the oil-to-water scale tied or trailed the strongest earlier scales at equal tension, and every low-tension test—including random weight shuffles—kept every decoy above the native structure. Thus the repeat panel confirms recovery of the overall score from the prior vapor-clipping drop without proving superior protein specificity over earlier scales.
- **Why the separate-protein burial test came back split:** On the largest fold in the panel, which has a true enclosed globular core, the oil-to-water scale tracked native burial much more strongly than every earlier scale. On the smaller structures, the residue-by-residue data point to plausible modeling limitations: proline's isolated nitrogen-containing ring analogue scores strongly oil-preferring in bulk cyclohexane even though real proline is fused into the protein backbone and often sits on exposed turns. On the flat hairpin, aromatic residues received relatively low burial scores compared with several other residues; the sensitivity to side-chain size suggests a possible limitation of the spherical representation, which requires a direct geometry comparison to establish.
- **Living versus frozen controls:** At the bulk curved-oil interface, allowing the interfacial coupling network to relax around curved pockets lowered interfacial free energy strictly below a frozen-bulk network across every tested pocket size. In the molecular and protein stages, however, the analytical cavity law uses bulk constants whose underlying living and frozen atomic clouds differ only by tiny numerical noise, so the frozen protein arm remained an expected null control and no living-versus-frozen protein-transfer advantage is claimed.
- **Provenance transparency note:** Back-to-back runs from our first clean locked commit matched byte-for-byte, and every scientific calculation verified cleanly except for an overly strict rounding check inside the standalone verifier that an independent reviewer had noted before the run. Applying a checker-only tolerance and error-reporting adjustment to align that check with the preregistered verification tolerance—with no changes to the physics driver, protocol, formal proofs, tests, or any gate rule—and re-locking reproduced all scientific output files byte-for-byte and passed standalone verification cleanly.

### What should we try next?
Targeted physical upgrades follow directly from the exact failure modes revealed here:
- Replace the heuristic pairwise electrostatic shortcut with a guaranteed-sign dielectric reaction-field solver so nonpolar neutral electrostatics cannot drift slightly positive on widened cavities.
- Represent proline's backbone-fused ring in its actual peptide context rather than as an isolated nitrogen-containing ring analogue, testing whether that removes the exposed-proline distortion seen on proline-rich turns.
- Move protein burial beyond single spherical side-chain beads toward multi-site or shaped side-chain geometry so flat aromatic hairpins and compact globular cores are measured faithfully, and validate on a larger, freshly collected set of compact experimental proteins before launching dynamical folding trials.

---

## Technical Details & Receipts

### Provenance, Custody & Formal Verification
- **Worktree / Branch:** `exp/rung31-multiscale-protein-folding`
- **Original blind confirmatory lock commit:** `a6bc26a5d73fab62ab5f9385598abd678d3a5e78` (`git.dirty = false`; sequential Run 1 vs Run 2 `diff -qr` exit `0`, `BIT_EXACT_DUAL_REPLAY_PASS`; produced exact `block1_oil_eos.json`, `block2_oil_water_aa.json`, and `block3_transfer.json` below).
- **Checker-only tolerance and error-reporting adjustment commit (zero driver/physics/Lean/test/protocol/gate changes):** `aae74a02a122929cac2cd2699691ac0984ea52ae` (`git.dirty = false`; 3-line replacement at `Tools/check_oil_water_transfer.py:1625` aligning `h_perm` tolerance from `< 1e-14` to preregistered `< 1e-11`, adding a diagnostic message, and folding `h_diff` into `max_b3_err`, matching Astra R2 non-blocking P2 note #3).
- **Byte-identity proof across relock:** Sequential Run 1 vs Run 2 from `aae74a02a` exited `0` (`BIT_EXACT_DUAL_REPLAY_V2_PASS`), AND `cmp` confirmed `block1_oil_eos.json`, `block2_oil_water_aa.json`, and `block3_transfer.json` are **byte-for-byte identical** to original blind commit `a6bc26a5d` (`BYTE_IDENTICAL_TO_ORIGINAL_BLIND_RUN_PASS`; `summary.json["gates"]` identical).
- **Pre-run bundle SHA-256 (`aae74a02a`):** `0a5fe02a2ab385cddc9fd28f33f10c34d57f72d2bff3256fea449438f151f072` (original `a6bc26a5d` bundle: `d0aa0d4f97bcedc40c35dfc474a0b34d843e8578450ee83befca831f2889fc54`).
- **Lean 4 formal verification:** `lake env lean -DwarningAsError=true Tools/OilWaterTransfer.lean` exited `0`, printing all **24/24** theorems in `axioms.txt` with `[propext, Classical.choice, Quot.sound]` only (`0 sorryAx`), certifying Carnahan–Starling `gCS` positivity/derivative/strict monotonicity/liquid-root uniqueness, Pierotti SPT `c0Oil, c1Oil, c2OilPY` positivity/monotonicity/`C¹` zero match, Clausius–Mossotti `epsOil` & Born factor monotonicity, dielectric boundary inflation `B_wat ≤ B_oil`, single-ion oil→water negativity, Stokes sphere-normal antiderivatives & full-circle `π sin²α` cap identity, transfer cycle additivity/antisymmetry, and `LP095` conjunction.
- **Off-panel unit tests:** `python3 -B Tools/test_oil_water_transfer.py` passed **8/8** (Stokes 2-sphere/coincident/4-sphere `E(3)`, CS EOS monotonicity & SPT `C¹`, 12-pair TT force balance, Born inflation & `E(3)`, chair `C₆H₁₂` geometry & Euler `χ = 1`, PDB parser & burial `E(3)` + tie-safety, cycle identities, and full driver-vs-checker off-panel kernel parity including a 50-residue compact synthetic protein on both living and frozen arms).
- **Independent standalone verification:** `python3 -B Tools/check_oil_water_transfer.py docs/audits/oil-water-transfer` returned **`CHECK PASS`** (independently reproduced in read-only post-run audit):
  - `git_head = aae74a02a122929cac2cd2699691ac0984ea52ae`, `git_dirty = false`
  - `n_files_verified = 5`, `n_upstream_pins_verified = 14`, `n_manifest_files_verified = 39`, `n_named_arms_verified = 12`, `n_shuffled_perms_regenerated = 200`
  - `max_b1_err = 9.095e-12`, `max_b2_err = 2.256e-13`, `max_b3_err = 3.375e-14` (all `< 1e-11`)

### Gate Scorecard (D1–D5)

| Gate | Verdict | Key Measured Values vs. Pre-Registered Thresholds |
|---|---|---|
| **D1 — Bulk Oil EOS, Living Curved `CliffordCLR`, Pair Force Balance & Immiscibility** | **PASS** | Exact Stokes `V_vdW`: `H₂O χ = 1` (`closure = 2.00e-15 < 1e-12`), `C₆H₁₂ χ = 1` (`closure = 7.25e-14 < 1e-12`), `f_cov(C₆H₁₂) = 0.4684 < f_cov(H₂O) = 0.6342` (`f_rel = 0.7385`); all 12 `element–{C,H}` pairs `max \|U'(R_c)\| = 2.22e-16 < 1e-12`, `A_iw > 0`, `min x_c = 8.407 > 8.0`, `max U(R_c) = -0.07085 < 0`; unique CS root `y_cyc = 0.4757 ∈ (0.30, 0.65)` (`res = 3.55e-15 < 1e-12`), `ΔH_vap = 7.430 kcal/mol ∈ [5, 11]` (vs. exp `7.89`, −5.8%), `ε_oil = 1.969 ∈ [1.5, 2.8]` (vs. exp `2.00`, −1.6%), `γ_oil^SPT = 23.64 mN/m ∈ [15, 35]` (vs. 310 K exp `23.5`, +0.6%; `0.03403 < γ_CP = 0.09635`), `c₀^oil = 0.3977 > 0`, `c₁^oil = 0.04385 > 0`; living oil `CliffordCLR` RK4 `max_step_dF ≈ 1.35e-14 ≤ 1e-12` (raw `1.35447e-14`), bulk→wall `k_end = 0.0105 < 0.05 K_bulk`, wall→bulk `\|k_end − K_bulk\| = 2.22e-8 < 1e-6`, exact-zero `k_end = 0.0`, `ΔF_living < ΔF_frozen` at all 5 radii (`3.5..16.0 Å`); 2-solvent immiscibility `ΔG_oil→water(H₂O) = -4.631 < -2.0` and `ΔG_oil→water(C₆H₁₂) = +7.096 > +3.0 kcal/mol`. |
| **D2 — Minkowski, R6 & Full `E(3)` Exactness** | **FAIL** *(4 alkanes + PRO analogue `ΔG_elec^oil > 0`)* | **Failed sub-clause ONLY:** `dG_elec_oil_kcal <= 0.0` failed on four alkanes (`ALA +0.0044`, `VAL +0.0019`, `ILE +0.0016`, `LEU +0.0110`) and the neutral proline analogue (`PRO`, N-methylpyrrolidine `C₅H₁₁N`, `+0.0075 kcal/mol`) due to Still's `1/f_GB` kernel negative-eigenvalue / non-PSD behavior when inflated `B_i^{R6,oil} ≫ r_bond`. **All other D2 clauses passed:** `χ_vdW == 1` on `22/22`, `max stokes_closure_norm = 8.86e-14 < 1e-12`, `W_cav^oil > 0`, `ΔG_vdW^oil < 0`, full `E(3)` max mixed error `8.28e-15` (`< 1e-10` geom / `< 1e-11` energy), `min(B_R6^oil − R_born) = +0.1284 Å`, `min(B_CFA^oil − B_R6^oil) = +0.0108 Å`, `min(B_R6^oil − B_R6^water) = +1.778 Å`, `max \|ΔG_oil(2048) − ΔG_oil(4096)\| = 0.00348 kcal/mol < 0.05`, `γ_oil→water^A4 = 0.01984 kcal/(mol·Å²) = 13.79 mN/m ∈ (0, γ_CP)`. |
| **D3 — Blind RW1988 Oil→Water Benchmark** *(Table II, col a; 310 K vs 298 K pH 7 ref)* | **PASS** | **14 neutrals:** **`ρ_s = 0.9813`, asymptotic two-sided `p = 5.93 × 10⁻¹⁰`** (`≥ 0.85`, `< 1e-3`; beats `\|ρ(SASA_tot)\| = 0.3366` AND Stage A.3 vapor→water `ρ = 0.8449`); **`MAE = 1.195 kcal/mol`** (`< 2.5`), **`mean(Pred − Exp) = +1.090 kcal/mol`** (`\|mean\| < 2.0`). **Exact preregistered sign recovery:** all `8/8` hydrophobic neutrals (`ALA +2.49, VAL +4.99, LEU +6.12, ILE +6.08, PHE +3.59, MET +4.26, CYS +1.87, TRP +1.60`) strictly `> 0` (`h_A4 > 0`); all `5/5` strongly hydrophilic neutrals (`THR -0.06, SER -1.65, HIS -3.10, GLN -3.96, ASN -5.92`) strictly `< 0` (`h_A4 == 0.0`); borderline `TYR` predicts `+0.65` vs. measured `-0.14 kcal/mol` (`h_A4 = 0.107`). **4 physiological ions (separate threshold check):** `ARG⁺ -31.27, LYS⁺ -40.49, GLU⁻ -55.35, ASP⁻ -58.56` (`max_ion = -31.27 < -20.0` and `< min_neutral = -5.92`, `h_A4 == 0.0`). |
| **D4a — Locked Repeat Protein Rescue** (`1VII, 1CRN, 1PGB`) | **PASS** *(no scale-specific superiority over prior scales)* | **Rescue at `γ_eff^A3 = 0.05191` (`h_A4_at_gamma_eff_A3`):** **`58/72`** (`≥ 58`, restoring overall total from Stage A.3's `54/72`, though 2 of 5 baseline wins lost under A.3 remain lost), `0/48` below native per target, integer superiority vs 200-seed shuffle (`200 × 58 = 11,600 > 10,786`, mean `53.93/72`, one-sided `p = 0.1443`), `ΔP_R(ext) = +0.683 > +0.5` with `P_R(ext) = -1.129 > P_R(cmp) = -2.498` (mean pressure remains negative). **Primary at `γ_oil→water^A4 = 0.01984` (`replace_burial_living`):** **`58/72`** (`≥ 58`, retaining 1 baseline pair loss), `0/48` below native, integer superiority vs shuffle (`200 × 58 = 11,600 > 10,825`, mean `54.125/72`, one-sided **`p = 0.0498`**). Descriptive scale-specific advantage flags `D4a_scale_specific_at_gA4 = false`, `D4a_scale_specific_at_gA3 = false` (tied/trailed `stageA2_h`/`stageA_h` at equal tension). |
| **D4b — Hydration-Disjoint 3-PDB Core Burial** (`1LE1, 1L2Y, 1FSD`; 54 non-GLY) | **FAIL** *(missed `0.35` bar & `1LE1 > 0`)* | Pooled **`ρ(h_A4, burial) = 0.3331`** (`p = 0.0139`, misses `> 0.35` by `0.0169`; nearly double `h_A3 = 0.1728`), one-sided 200-seed AA-weight permutation **`p = 0.0299 ≤ 0.05`** (null mean `0.0120`), size-residualized partial **`ρ_partial = +0.3844`** (highest of all 4 scales). Per-PDB: **`1FSD ρ = +0.7543`** (`p = 8.54 × 10⁻⁶`), `1L2Y ρ = +0.0795`, **`1LE1 ρ = -0.1793`** (misses `> 0.0`; size-controlled partial on `1LE1` = `+0.0359`). Overall **Gate D4 (`D4a ∧ D4b`) = FAIL**. |
| **D5 — Formal, Test, Checker & Dual Replay** | **PASS** *(after checker-only tolerance relock)* | `24/24` Lean theorems (`-DwarningAsError=true`), `8/8` off-panel tests, standalone `CHECK PASS` (`max_err = 9.095e-12 < 1e-11`), bit-exact sequential Run 1 vs Run 2 (`diff -qr` exit `0`) + byte-identical scientific outputs to original blind lock `a6bc26a5d`. |

### Block 1 — Liquid Cyclohexane (`C₆H₁₂`) EOS, Living Curved `CliffordCLR` & 2-Solvent Immiscibility (`block1_oil_eos.json`)

- **Geometry & EOS (`T = 310 K`, living arm, zero continuous fitted parameters):**
  - `H₂O`: `V_vdW = 22.672 Å³`, `V_free = 35.747 Å³`, `f_cov(H₂O) = 0.63423`, `χ = 1`, `closure = 2.00e-15`.
  - Chair `C₆H₁₂`: `V_vdW = 117.964 Å³`, `V_free = 251.853 Å³`, `A_vdW = 148.742 Å²`, `H_vdW = 51.080 Å`, `R_cyc = 3.0424 Å`, `f_cov(C₆H₁₂) = 0.46838`, `f_rel = 0.73851`, `χ = 1`, `closure = 7.25e-14`.
  - **Primary EOS (`f_scale = f_rel = 0.73851`):** `y_cyc = 0.47568`, `ρ_CH2 = 0.02419 Å⁻³` (−27.6% vs external liquid reference `0.0334 Å⁻³`, mirroring Stage A.3 `ρ_tet` −27%), `ΔH_vap = 7.430 kcal/mol` (external ref `7.89`), `ε_oil = 1.9685` (`n = 1.4030`, external ref `2.00`, −1.6%), `c₀^oil = 0.39774 kcal/mol`, `c₁^oil = 0.04385 kcal/(mol·Å)`, `γ_oil^SPT = 0.03403 kcal/(mol·Å²) = 23.64 mN/m` (external 310 K ref `23.5`).
  - **Unscaled EOS ablation (`f_scale = 1.0`):** `y_cyc = 0.53785`, `ρ_CH2 = 0.02736 Å⁻³`, `ΔH_vap = 11.048 kcal/mol`, `ε_oil = 2.7898`, `γ_oil^SPT = 35.27 mN/m`.
  - **Pure 2-solvent immiscibility:** `H₂O` in water `-5.450`, in oil `-0.819`, **`ΔG_oil→water(H₂O) = -4.631 kcal/mol`** (external ref `-5.80`); `C₆H₁₂` in water `+1.168` (external ref `+1.23`), in oil `-5.928`, **`ΔG_oil→water(C₆H₁₂) = +7.096 kcal/mol`** (external ref `+5.47`).
- **Living vs. frozen-bulk curved-interface `CliffordCLR` oil test (`R_crit^oil = 5 R_cyc = 15.212 Å`, `Λ_oil = 24.315 kcal/mol`):**

| Cavity Radius `R_SAS` (Å) | `f_block` | `c_local` | `K_eq` (Living) | `ΔF_living` (kcal/mol) | `ΔF_frozen_bulk` (kcal/mol) | `ΔF_living < ΔF_frozen` |
|---:|---:|---:|---:|---:|---:|---|
| `3.50` | `0.0654` | `0.8061` | `1.3393` | `0.2947` | `0.3202` | `true` |
| `5.00` | `0.1958` | `0.7518` | `1.0323` | `0.7288` | `0.9590` | `true` |
| `7.50` | `0.2972` | `0.7095` | `0.7248` | `0.9231` | `1.4558` | `true` |
| `12.00` | `0.3732` | `0.6778` | `0.3669` | `0.9850` | `1.8284` | `true` |
| `16.00` | `0.4049` | `0.6646` | `0.0000` | `0.9896` | `1.9836` | `true` |

### Block 2 — Blind RW1988 Ablations & All 22 Sealed Species (`block2_oil_water_aa.json`, Living Arm)

#### Blind Radzicka & Wolfenden (1988) Table II, Column a (`N = 14` Neutrals) — Primary vs. Controls & Ablations
| Model / Ablation | Spearman `ρ_s` | Two-sided `p` | `MAE` (kcal/mol) | `mean(Pred − Exp)` (kcal/mol) |
|---|---:|---:|---:|---:|
| **`Primary Stage A.4` (`f_rel` + `K_SAS,oil` Born)** | **`0.9813`** | **`5.93 × 10⁻¹⁰`** | **`1.195`** | **`+1.090`** |
| `Ablation 1: K_vdW` unshifted oil Born boundary | `0.9637` | `3.06 × 10⁻⁸` | `3.045` | `+3.045` |
| `Ablation 2: f_rel = 1.0` unscaled cyclohexane EOS | `0.9681` | `1.42 × 10⁻⁸` | `4.246` | `+4.246` |
| `Stage A.3 Vapor→Water baseline` vs. RW1988 | `0.8449` | `1.43 × 10⁻⁴` | `3.497` | `-3.497` |
| `SASA_tot` geometric null vs. RW1988 | `0.3366` | `2.39 × 10⁻¹` | — | — |

#### All 22 Sealed Species (Living Arm, Sorted Descending by `ΔG_oil→water^A4`)
| Species | `q` | `W_cav^oil` | `ΔG_vdW^oil` | `ΔG_elec^oil` | `ΔG_vap→oil` | `ΔG_vap→wat^A3` | **`ΔG_oil→wat^A4`** | RW1988 N14 | Residual | `h_A3` | **`h_A4`** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **LEU** | `0` | `+6.84` | `-10.98` | `+0.011*` | `-4.13` | `+1.99` | **`+6.12`** | `+4.92` | `+1.20` | `1.000` | **`1.000`** |
| **ILE** | `0` | `+6.94` | `-11.14` | `+0.002*` | `-4.20` | `+1.87` | **`+6.08`** | `+4.92` | `+1.16` | `0.942` | **`0.993`** |
| **PRO** | `0` | `+7.83` | `-13.32` | `+0.007*` | `-5.49` | `+0.16` | **`+5.64`** | — | — | `0.079` | **`0.923`** |
| **VAL** | `0` | `+5.83` | `-9.23` | `+0.002*` | `-3.39` | `+1.59` | **`+4.99`** | `+4.04` | `+0.95` | `0.801` | **`0.815`** |
| **MET** | `0` | `+7.02` | `-11.17` | `-0.12` | `-4.26` | `-0.00` | **`+4.26`** | `+2.35` | `+1.91` | `0.000` | **`0.696`** |
| **CSS** | `0` | `+7.13` | `-11.06` | `-0.20` | `-4.14` | `-0.05` | **`+4.09`** | — | — | — | — |
| **PHE** | `0` | `+7.46` | `-14.47` | `-0.07` | `-7.08` | `-3.49` | **`+3.59`** | `+2.98` | `+0.61` | `0.000` | **`0.587`** |
| **ALA** | `0` | `+3.48` | `-4.92` | `+0.004*` | `-1.44` | `+1.05` | **`+2.49`** | `+1.81` | `+0.68` | `0.528` | **`0.407`** |
| **CYS** | `0` | `+4.72` | `-7.10` | `-0.15` | `-2.53` | `-0.66` | **`+1.87`** | `+1.28` | `+0.59` | `0.000` | **`0.306`** |
| **TRP** | `0` | `+9.07` | `-17.95` | `-0.24` | `-9.13` | `-7.53` | **`+1.60`** | `+2.33` | `-0.73` | `0.000` | **`0.261`** |
| **GLY** | `0` | `+2.22` | `-1.77` | `-0.00` | `+0.45` | `+2.02` | **`+1.57`** | — | — | `0.000` | **`0.000`** |
| **TYR** | `0` | `+7.94` | `-15.28` | `-0.20` | `-7.54` | `-6.89` | **`+0.65`** | `-0.14` | `+0.79` | `0.000` | **`0.107`** |
| **THR** | `0` | `+5.22` | `-8.11` | `-0.16` | `-3.05` | `-3.11` | **`-0.06`** | `-2.57` | `+2.51` | `0.000` | **`0.000`** |
| **SER** | `0` | `+4.05` | `-5.97` | `-0.20` | `-2.11` | `-3.76` | **`-1.65`** | `-3.40` | `+1.75` | `0.000` | **`0.000`** |
| **HIS** | `0` | `+6.53` | `-12.17` | `-0.50` | `-6.14` | `-9.24` | **`-3.10`** | `-4.66` | `+1.56` | `0.000` | **`0.000`** |
| **GLN** | `0` | `+6.56` | `-10.81` | `-0.65` | `-4.90` | `-8.86` | **`-3.96`** | `-5.54` | `+1.58` | `0.000` | **`0.000`** |
| **ASN** | `0` | `+5.39` | `-8.95` | `-0.77` | `-4.33` | `-10.25` | **`-5.92`** | `-6.64` | `+0.72` | `0.000` | **`0.000`** |
| **ARG⁺** | `+1` | `+8.71` | `-15.02` | `-16.96` | `-23.27` | `-54.53` | **`-31.27`** | — | — | `0.000` | **`0.000`** |
| **HIP⁺** | `+1` | `+6.77` | `-12.42` | `-17.73` | `-23.38` | `-58.69` | **`-35.31`** | — | — | — | — |
| **LYS⁺** | `+1` | `+7.96` | `-12.73` | `-18.61` | `-23.37` | `-63.86` | **`-40.49`** | — | — | `0.000` | **`0.000`** |
| **GLU⁻** | `-1` | `+6.03` | `-9.91` | `-20.33` | `-24.21` | `-79.56` | **`-55.35`** | — | — | `0.000` | **`0.000`** |
| **ASP⁻** | `-1` | `+4.94` | `-7.97` | `-20.92` | `-23.95` | `-82.51` | **`-58.56`** | — | — | `0.000` | **`0.000`** |

*\*Denotes the four alkanes (`ALA, VAL, ILE, LEU`) and neutral proline analogue (`PRO`, N-methylpyrrolidine `C₅H₁₁N`) where Still's `1/f_GB` pairwise kernel yielded a tiny positive electrostatic artifact (`+0.0016` to `+0.0110 kcal/mol`), causing Gate D2 to fail. Living vs. frozen `max |ΔG_oil→water^living − ΔG_oil→water^frozen| = 2.321e-09 kcal/mol`.*

### Block 3A — Locked Repeat Protein Transfer (`block3_transfer.json`, `1VII, 1CRN, 1PGB`, 12 Named Arms + 2 Shuffle Nulls)

| Arm | `γ` (kcal/mol/Å²) | Wins `/72` (`cmp / ext`) | Mean Gap | Below Native (`1CRN / 1PGB / 1VII`) | `P_R(nat)` | `P_R(cmp)` | `P_R(ext)` |
|---|---:|---:|---:|---|---:|---:|---:|
| `baseline` | `0.00000` | `58 / 72` (`30 / 28`) | `+7.804` | `0 / 0 / 0` | `-0.227` | `-3.050` | `-1.813` |
| **`replace_burial_living` (Primary)** | **`0.01984`** | **`58 / 72` (`31 / 27`)** | **`+7.438`** | **`0 / 0 / 0`** | **`-0.291`** | **`-3.045`** | **`-1.797`** |
| `replace_burial_frozen` *(expected null)* | `0.01984` | `58 / 72` (`31 / 27`) | `+7.438` | `0 / 0 / 0` | `-0.291` | `-3.045` | `-1.797` |
| `stageA3_h_at_gamma_A4` | `0.01984` | `56 / 72` (`31 / 25`) | `+6.771` | `0 / 0 / 0` | `-0.375` | `-3.144` | `-1.933` |
| `stageA2_h_at_gamma_A4` | `0.01984` | `59 / 72` (`32 / 27`) | `+7.483` | `0 / 0 / 0` | `-0.090` | `-2.870` | `-1.590` |
| `stageA_h_at_gamma_A4` | `0.01984` | `58 / 72` (`31 / 27`) | `+7.726` | `0 / 0 / 0` | `-0.007` | `-2.801` | `-1.496` |
| **`h_A4_at_gamma_eff_A3` (Equal-γ Rescue)** | **`0.05191`** | **`58 / 72` (`31 / 27`)** | **`+9.218`** | **`0 / 0 / 0`** | **`+0.193`** | **`-2.498`** | **`-1.129`** |
| `stageA3_plus_unclipped_aromatic_sulfur_at_gamma_eff_A3` *(clipping-only)* | `0.05191` | `56 / 72` (`31 / 25`) | `+8.762` | `0 / 0 / 0` | `+0.190` | `-2.536` | `-1.181` |
| `stageA3_h_at_gamma_eff_A3` *(Stage A.3 anchor)* | `0.05191` | `54 / 72` (`30 / 24`) | `+7.473` | `0 / 0 / 0` | `-0.028` | `-2.757` | `-1.485` |
| `stageA2_h_at_gamma_eff_A3` *(Stage A.2 anchor)* | `0.05191` | `58 / 72` (`30 / 28`) | `+9.335` | `0 / 0 / 0` | `+0.718` | `-2.040` | `-0.588` |
| `stageA_h_at_gamma_eff_A3` | `0.05191` | `59 / 72` (`31 / 28`) | `+9.973` | `0 / 0 / 0` | `+0.936` | `-1.860` | `-0.342` |
| `stageA_unbalanced_reference` *(Stage A anchor)* | `0.20113` | `60 / 72` (`33 / 27`) | `+20.428` | `0 / 0 / 3` | `+5.323` | `+2.519` | `+5.028` |
| `shuffled_h_null_at_gamma_A4` (`200` perms) | `0.01984` | `54.125 / 72` (`sum=10825`, `p=0.0498`) | — | `0 / 0 / 0` all `200/200` | — | `-3.062` | `-1.835` |
| `shuffled_h_null_at_gamma_eff_A3` (`200` perms) | `0.05191` | `53.930 / 72` (`sum=10786`, `p=0.1443`) | — | `0 / 0 / 0` all `200/200` | — | `-2.542` | `-1.229` |

### Block 3B — Hydration-Disjoint 3-PDB Native-Core Burial (`1LE1, 1L2Y, 1FSD`; 54 Non-GLY Residues)

| Scale | Pooled `ρ_s` (`N=54`) | Two-sided `p` | Size-Controlled Partial `ρ` | `1FSD` (`26` res) `ρ` (`partial`) | `1L2Y` (`17` res) `ρ` (`partial`) | `1LE1` (`11` res) `ρ` (`partial`) |
|---|---:|---:|---:|---:|---:|---:|
| **`h_A4_living` (Oil→Water)** | **`0.3331`** | **`0.0139`** | **`0.3844`** | **`+0.7543`** (`+0.7607`) | `+0.0795` (`-0.0219`) | `-0.1793` (`+0.0359`) |
| `h_A3_living` (Vapor→Water) | `0.1728` | `0.2115` | `0.1731` | `+0.4079` (`+0.4138`) | `-0.0512` (`-0.1028`) | `null` *(all 0)* |
| `h_A2_living` (Whole-Shell) | `0.3374` | `0.0126` | `0.3345` | `+0.6597` (`+0.6697`) | `-0.0732` (`-0.1051`) | `+0.3673` (`+0.3157`) |
| `h_A_living` (Early Stage A) | `0.2920` | `0.0321` | `0.3591` | `+0.5061` (`+0.5209`) | `+0.1101` (`-0.0130`) | `+0.1730` (`+0.4814`) |
| `shuffled_h_null` (`200` AA-weight perms) | `0.0120` *(mean)* | `0.0299` *(one-sided perm `p`)* | — | — | — | — |

### Artifact SHA-256 Receipts (`docs/audits/oil-water-transfer/`)
```text
61840c9873a41a96f629772038f3b28fc3387c229b18f64866c017c3a41d7450  source.json
1f225958a0beaca5532ebdd66d5e1eb11451547124b79bbaf3502a66ffd2f486  block1_oil_eos.json
706ea4aa4dec5b96094106eee320d1024298a63b3b3f1f0cb14876418fd09ab7  block2_oil_water_aa.json
30095a422702f5bf9b4c44615a94688a944306e48182a17a3f6afaebb14bd9ad  block3_transfer.json
92ec0f6a72402d983b7044c88cee9fa41902a7981e6b5f91f1f0fa7f03df9612  summary.json
```

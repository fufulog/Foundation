---
doc_id: foundation-coupled-living-gauss-born-polar-lattice-results-001
version: 1.0.1
last_updated: 2026-12-28
status: sealed
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-coupled-living-gauss-born-polar-lattice-protocol-001
    relationship: fulfills
  - doc_id: foundation-maxwell-source-polar-compensated-transfer-results-001
    relationship: extends
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [CliffordCLR, Gauss-Born, dielectric-screening, MaxStress_tess, directional-hbond, valence-conservation, living-lattice, sidechain-packing, stageB1]
last_sync: 2026-12-28
sync_notes: Sealed prospective blind confirmatory results for Rung 31 Stage B.1 on pdb_stageB1_blind10_xray_v1 (clean lock commit 725a757066bceb0c11da5cf7417291f9ace8d2fc, standalone checker PASS max_err=1.137e-13; README revised per Astra post-run audit without modifying any locked or sealed data files).
---

# Rung 31 Stage B.1 — Coupled Living Water Screening, Directional Bonding & Side-Chain Packing Results

## Plain-English Story

### What hypothesis were we testing?
Earlier work hit a clear snag: when a water-loving atom sits partly tucked inside a protein, charging a straight-line penalty for hiding its surface over-penalizes folded proteins, making them look unstable when they are actually stable. Our hypothesis was that switching to a curved water-shielding rule—where surrounding water continues buffering a polar atom well until the atom is almost sealed off from liquid water—together with a directional, bond-limited living hydrogen-bond network and a bond-aware side-chain builder, would fix that over-penalty, recover realistic stabilizing folding energies, recognize real hydrogen-bond geometry in completely unseen crystal proteins, and rebuild cleaner side-chain shapes from bare protein backbones, without adding fitted parameters or machine learning.

### Did it pass, fail, or come back mixed?
The result came back **genuinely mixed**. Our isolated physics checks, molecular surface-energy splits, earlier protein-benchmark rescue, blind crystal hydrogen-bond chemistry checks, blind sequence-recognition tests, and formal mathematical verification passed cleanly and checked out independently. At the same time, the unseen crystal proteins fell short of our preset targets on per-atom burial strength and on side-chain shape accuracy, and a fair shared-ruler test between the living and frozen side-chain builders showed only a modest tilt rather than a decisive win.

### Mechanically, why did the system behave that way?
- **Why folding energies and sequence recognition improved so sharply:** Curved water shielding stopped the artificial energy penalty that previously made real folded proteins look unstable. Instead of charging a partly tucked polar atom steeply as soon as its surface gets shaded, water continues cushioning it until nearly sealed inside the water-fearing interior. On our earlier protein benchmark, bare curved water shielding alone accounted for the entire rescue; adding internal hydrogen-bond credit did not earn further wins beyond bare water shielding. On the unseen sequence-recognition test, bare water shielding again provided the largest leap, while adding a capped hydrogen-bond exchange credit delivered a verified extra improvement over bare water shielding and over deliberately wrong-chemistry controls. A stronger shielding-relief variant improved relative separation and gave stable negative energies across the unseen folds, though it narrowed the raw energy margin because the spread of shuffled-sequence energies shrank as well. Meanwhile, the frozen-water comparison produced slightly stronger sequence-separation scores alongside much larger water-fearing burial energies; whether that stronger surface tension explains the difference remains a plausible untested hypothesis rather than an established cause, while the solver convergence check showed that the living network settled tightly throughout whereas the frozen solver left large unresolved residuals on crowded sites.
- **Why crystal hydrogen-bond chemistry passed while crowding alone would not suffice:** In unseen crystal proteins, buried polar atoms form far stronger directional links to proper complementary partners than to deliberately mismatched same-polarity neighbors. Our added carbon-crowding control showed that ordinary dense packing near carbons can also produce a strong buried-versus-exposed contrast, so it was the complementary-versus-wrong-polarity test that separated genuine hydrogen-bond directionality and chemistry from plain crowding.
- **Why per-atom burial fell short of the bar on the unseen panel:** Our updated molecular stress split still clearly outperformed the older surface split, outperformed frozen water, and decisively beat depth-matched shuffles on the unseen crystal proteins. Even so, the overall correlation landed below our ambitious preset bar on this compact crystal panel, and within individual building-block types, tryptophan and threonine did not follow the pattern seen in lysine, arginine, and tyrosine. A plausible hypothesis—not yet directly tested—is that few bulky aromatic tryptophans occur in these small folds and that short branched threonine frequently aims its polar tip inward toward local backbone partners.
- **Why bond-aware side-chain rebuilding lifted bonding satisfaction yet missed crystal shape accuracy:** Teaching the side-chain builder to seek hydrogen bonds strongly lifted buried polar and charged bonding satisfaction—even when restricted to the shared subset of atoms buried by clash-only and bond-aware packing alike—and preserved strong overall burial fidelity. Yet side-chain shape accuracy against crystal coordinates improved on only a slight majority of unseen folds and slightly worsened on polar atoms overall. The measurements directly show a sharp rise in how many polar and charged atoms the builder pulled inward into burial, and an especially sharp inward flip for threonine. Because this builder weighed atomic bumps against uncapped pairwise hydrogen-bond rewards without including the full water-transfer balance or bond-budget limits while choosing side-chain angles, a plausible—but still untested—hypothesis is that surface polar arms bent inward to manufacture artificial internal bonds at the expense of true crystal orientations. Finally, when living and frozen builders were judged fairly under a shared living ruler, the living builder's margin remained modest and shape accuracy was virtually tied; a plausible untested hypothesis is that living and frozen bonding rules diverge mainly on stretched links, leaving compact sites largely unchanged.

### What does this tell us to try next?
These findings point toward concrete, **untested hypotheses** for the next stage rather than settled fixes:
- Place the full parameter-free water-transfer energy (water-fearing burial plus curved water shielding) and finite bond-budget limits directly inside the side-chain builder, so surface polar arms feel the real cost of leaving liquid water instead of diving inward for uncapped bonds.
- Test whether keeping the living water-shielding law while allowing gentle backbone adjustment alongside full-energy side-chain packing closes the remaining shape gap against unseen crystal structures.

---

## Technical Details & Receipts

### 1. Provenance, Immutability & Formal Verification (`G5 = PASS`)
- **Pre-run clean lock commit (`git_head`):** `725a757066bceb0c11da5cf7417291f9ace8d2fc` (`git_dirty = false`) on branch `exp/rung31-multiscale-protein-folding`.
- **Pre-run bundle digest (`pre_run_bundle_sha256`):** `482fa40762187efc7ed3429b20ae196a0485fa7e205a2092937bc08d5c9a8a64` (`85` pinned upstream inputs including all `10` blind atomic-resolution X-ray PDBs + `7` locked Stage B.1 files).
- **Machine-verified artifacts (`G5_driver_provisional = True`):** [summary.json](summary.json), [source.json](source.json), all `6` JSON `.sha256` sidecars, [axioms.txt](axioms.txt) (`51` distinct theorems, `0 sorryAx`, strictly `[propext, Classical.choice, Quot.sound]`; `stageB1_foundation_conjunction` conjoins Stage B.1 laws alongside locked Foundation `LP095`), standalone zero-repo-import checker [check_coupled_living_gauss_born_polar_lattice.py](../../../Tools/check_coupled_living_gauss_born_polar_lattice.py) (`CHECK PASS`, `max_err = 1.137e-13`, `0` errors), and off-panel test suite [test_coupled_living_gauss_born_polar_lattice.py](../../../Tools/test_coupled_living_gauss_born_polar_lattice.py) (`6/6 PASS`, `0` reads of blind panel).
- **Author-reported execution evidence:** [CoupledLivingGaussBornPolarLattice.lean](../../../Tools/CoupledLivingGaussBornPolarLattice.lean) compiled with `lake env lean -DwarningAsError=true` (`exit 0`, stdout matching [axioms.txt](axioms.txt) byte-for-byte); sequential dual replay (`--workers 8`, `391.63s` and `429.21s`) produced bit-for-bit identical output directories (`diff -qr` exit `0`).

| Artifact | SHA-256 |
|---|---|
| [protocol.md](protocol.md) (`v1.0.2`) | `de97e27181346371caf70fe1bfc4fc1633740e771c26f831e9bd5c2704973420` |
| [axioms.txt](axioms.txt) (`51` theorems) | `4017a6d312c9bff8dbbbd3b9cab08a7aed48c2db221d73e0ef335c045cb962ec` |
| [source.json](source.json) | `d883599d10bc764cde5534902602b878dd16dd621336376ce7eba133bdf976ed` |
| [block1_gauss_born_clr_physics.json](block1_gauss_born_clr_physics.json) | `fff8b293eed57bd118a59f40d8f50c0574510860cc4e927141cc96744539cad9` |
| [block2_maxstress_tess_split.json](block2_maxstress_tess_split.json) | `716f17edcb136b53e76d0a8d92787c20da4b5567921e26dc67056a48f222a83d` |
| [block3_phase5_regression.json](block3_phase5_regression.json) | `8842fc993215bf14aaed1fbe0ce9fa0a52efc001f3ef8b3abff8abd4caefd1e3` |
| [block4_blind_xray10.json](block4_blind_xray10.json) | `5b1065884e59fba68dd4c2e0722a2c1e54bd42877c54d3851c3ff1effe91af69` |
| [summary.json](summary.json) | `743a11e204ee37620afd6a6a725835f7b1668615c4e2024b3d7f86cdfdc21961` |

### 2. Pre-Registered Gate Summary (`G1–G5`)

| Gate | Description | Verdict | Key Numbers |
|---|---|---|---|
| **G1** | Isolated Gauss-Born, QM cones, Pauli onset, RK4 ODE & valence cluster | **PASS** (5/5) | $\kappa=36.799$, $f(0.5)=0.02646$, QM cone $\text{MAE}=0.0239$, $h(2.09\,\text{\AA})=0$, $h(2.68\,\text{\AA})=0.4219$, ODE err $3.55\times 10^{-15}$, cluster living $1.000$ vs frozen $0.0395$ (`res=6.66e-12`) |
| **G2** | Locked 24-species `MaxStress_tess` `np + el` split & `E(3)+refl` | **PASS** (4/4) | Stage A.8 anchor err $1.42\times 10^{-14}$, orbit err $2.13\times 10^{-14}$ ($\sigma$) / $2.84\times 10^{-14}$ ($dG$), $\min\sigma_{\text{np}}=+0.01355$, $\max\sigma_{\text{el}}=0.0$, $E(3)+\text{refl}$ $6.88\times 10^{-12}$ ($\sigma$) / $2.65\times 10^{-10}$ ($dG$) |
| **G3** | Reused Phase 5 (`1VII, 1CRN, 1PGB`) dev/regression *(non-blind)* | **PASS** (4/4) | `born_occl` $57/72$ ($0/144<\text{nat}$, $+9$ vs `lin_comp`, $p=0.00498$), `born_cap_hb` $58/72$ ($0<\text{nat}$, $p=0.00498$); **causal attribution: `born_unc` $= 58/72$ (Born screening alone sufficient)** |
| **G4a** | Blind 10-PDB `MaxStress_tess` per-atom burial | **FAIL** (0/3) | Crystal $dG$ $\rho=0.3640$ (partial $0.3468$, beats `A7_tess` $0.3281$ & frozen $0.3330$, shuffle $p=0.00498$, intensive $\sigma$ $\rho=0.4068$); rebuilt $dG$ $\rho=0.3682$ (intensive $\sigma$ $\rho=0.4180$); within-residue amphipathic $3/5$ (`LYS, ARG, TYR` pass; `THR, TRP` fail) |
| **G4b** | Blind 10-PDB directional + valence-capped living `CliffordCLR` specificity | **PASS** (3/3) | Buried vs exposed $10/10$ ($0.2665$ vs $0.0131$, $p=0.000977$); pure donors vs same-pol $10/10$ ($0.3034$ vs $0.0300$, $10.1\times$, $p=0.000977$); pure acceptors vs same-pol $9/10$ ($0.2391$ vs $0.0507$, $4.7\times$, $p=0.00293$); `apolar_c` buried $0.5036$ vs exposed $0.0218$ |
| **G4c** | Blind 10-PDB polar-coupled living side-chain packing | **FAIL** (1/3) | `G4c.1` **PASS**: buried polar rescued $10/10$ ($p=0.000977$), ionic lift $+233.8\%$ ($0.0899\to 0.3000$; common cohort $0.0992\to 0.2544$); `G4c.2` **FAIL**: SASA $r=0.9362$ ($\ge 0.90$) but RMSD improved $6/10$ ($p=0.392$, $2.155\to 2.142\,\text{\AA}$); `G4c.3` **FAIL**: common living ruler $7/10$ ($p=0.127$, 1 tie, 2 losses; RMSD liv vs frz $5/10$, $p=0.480$) |
| **G4d** | Blind 10-PDB zero-legacy composition-matched sequence threading | **PASS** (3/3) | `living__born_occl`: $10/10$ negative native ($-126.33\,\text{kcal/mol}$ vs `lin_comp` $0/10$, $+314.49$), $10/10$ $Z<0$ ($\bar{Z}=-3.137$, $9/10$ rank #1, $p=0.000977$); `living__born_cap_hb`: $9/10$ negative, $10/10$ $Z<0$ ($\bar{Z}=-2.820$, gap $+190.05$, **passes strict causal attribution over both `born_unc` & `same_pol_ctrl`**) |
| **G4** | Overall blind confirmatory conjunction (`G4a & G4b & G4c & G4d`) | **FAIL** (2/4) | Honest mixed blind result (`G4b, G4d` PASS; `G4a, G4c` FAIL) |
| **G5** | Lean 4 proofs, clean lock, dual replay & standalone check | **PASS** | `G5_driver_provisional=True`, `51` theorems (`0 sorryAx`), standalone checker `max_err = 1.137e-13`; author-reported bit-exact `diff -qr` exit `0` |

### 3. Block 3 — Reused Phase 5 (`1VII, 1CRN, 1PGB`, Non-Blind Regression) & Causal Attribution

Solver convergence telemetry: `max_fp_residual_living = 1.00e-11` vs `max_fp_residual_frozen = 0.4790`.

| Arm (`clash_only`, `legacy_clash` unless noted) | Mode / Control | Wins / 72 (`ext`, `cmp`) | Decoys `< nat` (/144) | Mean Gap (`kcal/mol`) | 200-Seed Shuffle $p$ |
|---|---|---:|---:|---:|---:|
| Stage A.8 baseline (`lin_comp`, prior audit) | `living` | `39/72` | `7` | — | — |
| Stage B.1 `lin_unc` | `living` | `49/72` (`22, 27`) | `3` | `+20.835` | — |
| Stage B.1 `lin_comp` | `living` | `48/72` (`21, 27`) | `3` | `+19.318` | — |
| **Stage B.1 `born_unc` (bare Gauss-Born)** | `living` | **`58/72`** (`26, 32`) | **`0`** | **`+19.863`** | — |
| **Stage B.1 `born_occl` (Primary)** | `living` | **`57/72`** (`26, 31`) | **`0`** | `+14.297` | `0.00498` (`0/200`) |
| Stage B.1 `born_occl` | `frozen` | `55/72` (`25, 30`) | `0` | `+16.355` | — |
| Stage B.1 `born_occl` | `same_pol_ctrl` | `56/72` (`25, 31`) | `0` | `+15.246` | — |
| Stage B.1 `born_occl` | `apolar_c_ctrl` | `53/72` (`26, 27`) | `0` | `+7.214` | — |
| **Stage B.1 `born_cap_hb` (Secondary)** | `living` | **`58/72`** (`26, 32`) | **`0`** | `+18.828` | `0.00498` (`0/200`) |
| Stage B.1 `born_cap_hb` | `frozen` | `58/72` (`27, 31`) | `0` | `+20.015` | — |
| Stage B.1 `born_cap_hb` | `same_pol_ctrl` | `57/72` (`26, 31`) | `0` | `+19.062` | — |
| Stage B.1 `born_cap_hb` | `apolar_c_ctrl` | `57/72` (`26, 31`) | `0` | `+15.961` | — |
| `polar_coupled_living` pack + `born_occl` | `living` | `55/72` (`26, 29`) | `0` | `+12.397` | — |
| `polar_coupled_living` pack + `born_unc` | `living` | `56/72` (`25, 31`) | `0` | `+17.941` | — |
| `clash_only` + `unified_pauli_clash` + `born_occl` | `living` | `51/72` (`24, 27`) | `2` | `+255.771` | — |

**Causal Attribution on `G3` (per [protocol.md](protocol.md) §3):** Because neither `born_occl` (`57/72`) nor `born_cap_hb` (`58/72`) strictly exceeded `born_unc` (`58/72`), the Phase 5 energetic rescue from `39/72 (7 < nat)` to `57–58/72 (0 < nat)` is attributed strictly to **Gauss-flux Born dielectric screening alone (`f_Born`)**.

### 4. Block 4 — Strictly Blind Atomic-Resolution X-Ray 10-PDB Panel (`pdb_stageB1_blind10_xray_v1`)

Solver convergence telemetry across all 10 crystals, 30 base packings, and 160 threads: **`max_fp_residual_living = 9.94e-12`** vs **`max_fp_residual_frozen = 0.3277`** (establishing poorer fixed-point convergence for the frozen solver on crowded sites).

#### 4A. `G4a` Per-Atom Burial (`4,095` heavy side-chain atoms across `962` non-GLY residues)

| Geometry | `MaxStress_tess dG ρ` (partial depth) | `MaxStress_tess σ ρ` | `A7_tess dG ρ` (`σ ρ`) | Frozen `MaxStress dG ρ` | 200-Seed Depth Null $p$ (max) | Amphipathic (`LYS / ARG / TYR / TRP / THR` vs apolar ctrl) |
|---|---:|---:|---:|---:|---:|---|
| Crystal | `0.3640` (`0.3468`) | `0.4068` | `0.3281` (`0.3564`) | `0.3330` | `0.00498` (`0.1948`) | `+0.287 / +0.059 / +0.162 / -0.022 / +0.008` vs `+0.054` (`3/5`) |
| Rebuilt (`polar_coupled_living`) | `0.3682` (`0.3079`) | `0.4180` | `0.3554` (`0.3836`) | `0.3480` | `0.00498` (`0.2337`) | `+0.160 / +0.120 / +0.149 / -0.019 / -0.169` vs `+0.113` (`3/5`) |

#### 4B. `G4b` Directional + Valence-Capped Specificity on Blind Crystals

| Contrast | Pooled Mean (Signal vs Control) | Ratio | Wins / 10 PDBs | Exact Sign-Flip $p$ | Status |
|---|---:|---:|---:|---:|---|
| Buried (`n=477`) vs Exposed (`n=441`) polar `I_val` | `0.2665` vs `0.0131` | `20.4×` | `10/10` | `0.000977` | **PASS** (`G4b.1`) |
| Buried Pure Donors (`n=176`): Comp vs `pure_same` | `0.3034` vs `0.0300` | `10.1×` | `10/10` | `0.000977` | **PASS** (`G4b.2`) |
| Buried Pure Acceptors (`n=203`): Comp vs `pure_same` | `0.2391` vs `0.0507` | `4.7×` | `9/10` | `0.002930` | **PASS** (`G4b.3`; `1tqg` `-0.061`) |
| Carbon-crowding control `I_apolar_c` (Buried vs Exposed) | `0.5036` vs `0.0218` | `23.1×` | — | — | Diagnostic (shows that crowding can also produce a strong buried-versus-exposed contrast, whereas `G4b.2–3` isolate H-bond chemistry) |
| Identical-crystal Living vs Frozen `I_val` | `0.2665` vs `0.2636` | `1.011×` | `10/10` | `0.000977` | Descriptive consistency telemetry |

#### 4C. `G4c` Polar-Coupled Side-Chain Packing & Unconfounded `2×2` Living vs. Frozen Matrix

Pooled SASA burial fidelity vs crystal: `r = 0.9362` (`polar_coupled_living`) vs `0.9334` (`clash_only`). Pooled buried polar `I_val` under the common living evaluator: `0.1043` (`n=384`, clash-only) → `0.2643` (`n=485`, polar-coupled living) vs `0.2637` (`polar_coupled_frozen`; crystal `0.2665`, `n=477`); common-buried-site cohort (`n=334`): `0.1167 → 0.2367`. Pooled buried ionic `I_val` under the common living evaluator: `0.0899` (`n=146`, clash-only) → `0.3000` (`n=213`, polar-coupled living, **`+233.8%`**) vs `0.2989` (`polar_coupled_frozen`; crystal `0.3113`, `n=211`); common-buried-site cohort (`n=126`): `0.0992 → 0.2544` (`+156.5%`). Mean all-atom side-chain RMSD: `2.155 Å` (`clash_only`), `2.142 Å` (`polar_coupled_living`, `6/10` improved, `p = 0.392`), `2.142 Å` (`polar_coupled_frozen`, living better than frozen `5/10`, `p = 0.480`). Mean polar-only RMSD: `2.950 Å` (`clash_only`), `2.966 Å` (`polar_coupled_living`, `5/10`, `p = 0.595`), and `2.972 Å` (`polar_coupled_frozen`).

| PDB | Bur. Polar $\Delta I$ | RMSD `CL` (`Å`) | RMSD `PL` (`Å`) | RMSD `PF` (`Å`) | $\sum h$ `L/L` | $\sum h$ `F/L` | Common Ruler `L/L - F/L` | $\sum h$ `L/F` | $\sum h$ `F/F` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1tqg` | `+0.134` | `2.244` | `2.194` | `2.209` | `102.72` | `100.92` | **`+1.799`** | `101.77` | `100.03` |
| `1ucs` | `+0.072` | `1.817` | `1.641` | `1.663` | `35.46` | `35.25` | **`+0.204`** | `35.09` | `35.09` |
| `1zlb` | `+0.067` | `2.267` | `2.353` | `2.353` | `94.27` | `94.27` | `0.000` (tie) | `93.40` | `93.40` |
| `2pnd` | `+0.192` | `1.978` | `1.914` | `1.913` | `89.02` | `89.79` | `-0.769` | `88.12` | `88.90` |
| `2ppn` | `+0.217` | `1.898` | `1.938` | `1.961` | `87.79` | `87.42` | **`+0.361`** | `87.00` | `86.88` |
| `3zsl` | `+0.202` | `2.057` | `2.030` | `2.015` | `106.83` | `106.40` | **`+0.430`** | `105.88` | `105.72` |
| `5d14` | `+0.263` | `2.490` | `2.775` | `2.703` | `50.66` | `49.49` | **`+1.169`** | `49.81` | `49.28` |
| `6exx` | `+0.135` | `2.355` | `2.266` | `2.290` | `65.06` | `64.74` | **`+0.323`** | `63.79` | `63.79` |
| `8ere` | `+0.165` | `2.115` | `1.924` | `1.940` | `111.12` | `112.02` | `-0.906` | `110.25` | `111.24` |
| `9v62` | `+0.130` | `2.327` | `2.382` | `2.376` | `86.76` | `86.23` | **`+0.533`** | `85.95` | `85.76` |
| **Summary** | **`10/10` (`p=0.001`)** | `2.155` | `2.142` (`6/10`, `p=0.392`) | `2.142` (`5/10`, `p=0.480`) | `82.97` | `82.65` | **`7/10` (`p=0.127`; conf. `9/10`)** | `82.11` | `82.01` |

#### 4D. `G4d` Blind Zero-Legacy Sequence Threading (`10` PDBs × `16` Composition-Matched Threads, ZERO `score_common`)

| Mode | Mechanism | Native `< 0` | Mean Native (`kcal/mol`) | Mean $Z$ | Mean Gap (`kcal/mol`) | $Z<0$ (/10) | Rank #1 (/10) | Exact Sign-Flip $p$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`living`** | **`born_occl` (Primary)** | **`10/10`** | **`-126.33`** | **`-3.137`** | `+141.05` | **`10/10`** | `9/10` | `0.000977` |
| **`living`** | **`born_cap_hb` (Secondary)** | **`9/10`** | `-77.62` | **`-2.820`** | **`+190.05`** | **`10/10`** | `9/10` | `0.000977` |
| `living` | `born_unc` (bare Gauss-Born) | `8/10` | `-39.26` | `-2.711` | `+187.04` | `10/10` | `8/10` | `0.000977` |
| `living` | `e_np` (nonpolar only) | `10/10` | `-216.24` | `-1.757` | `+8.51` | `9/10` | `5/10` | `0.001953` |
| `living` | `lin_comp` (linear SASA) | **`0/10`** | **`+314.49`** | `-4.113` | `+201.69` | `10/10` | `9/10` | `0.000977` |
| `living_same_pol_ctrl` | `born_occl` (wrong chem.) | `8/10` | `-57.56` | `-2.427` | `+142.03` | `10/10` | `8/10` | `0.000977` |
| `living_same_pol_ctrl` | `born_cap_hb` (wrong chem.) | `8/10` | `-43.33` | `-2.688` | `+183.11` | `10/10` | `8/10` | `0.000977` |
| `living_same_pol_ctrl` | `born_unc` / `e_np` / `lin_comp` | `8/10` / `10/10` / `0/10` | `-39.26` / `-216.24` / `+428.90` | `-2.711` / `-1.757` / `-3.382` | `+187.04` / `+8.51` / `+166.12` | `10` / `9` / `10` | `8` / `5` / `8` | `0.001` / `0.002` / `0.001` |
| `living_no_css` | `born_occl` / `born_cap_hb` | `10/10` / `9/10` | `-126.39` / `-77.27` | `-3.138` / `-2.815` | `+141.13` / `+189.71` | `10/10` / `10/10` | `10/10` / `9/10` | `0.000977` |
| `living_no_css` | `born_unc` / `e_np` / `lin_comp` | `8/10` / `10/10` / `0/10` | `-38.42` / `-215.49` / `+314.52` | `-2.699` / `-1.604` / `-4.113` | `+186.22` / `+7.78` / `+201.67` | `10` / `8` / `10` | `8` / `5` / `9` | `0.001` / `0.006` / `0.001` |
| `frozen` | `born_occl` | `10/10` | `-440.57` | `-3.265` | `+155.56` | `10/10` | `10/10` | `0.000977` |
| `frozen` | `born_cap_hb` | `10/10` | `-397.72` | `-3.019` | `+204.56` | `10/10` | `10/10` | `0.000977` |
| `frozen` | `born_unc` | `10/10` | `-360.80` | `-2.906` | `+201.64` | `10/10` | `10/10` | `0.000977` |
| `frozen` | `e_np` | `10/10` | `-533.97` | `-1.641` | `+20.95` | `9/10` | `3/10` | `0.003906` |
| `frozen` | `lin_comp` | `4/10` | `-0.10` | `-4.258` | `+212.48` | `10/10` | `10/10` | `0.000977` |

**Causal Attribution on `G4d` (per [protocol.md](protocol.md) §3):**
1. **`living__born_cap_hb` PASSES the strict pre-committed causal attribution rule:** it achieves BOTH strictly more negative `mean_z` (`-2.820` vs `-2.711` `born_unc` and `-2.688` `same_pol_ctrl`) AND strictly larger `mean_gap_kcal` (`+190.05` vs `+187.04` `born_unc` and `+183.11` `same_pol_ctrl`), alongside `9/10` stabilizing native signs (`8/10` for both controls) and `9/10` rank #1 (`8/10` for both controls).
2. **`living__born_occl` shows a split attribution profile:** it improves `mean_z` substantially (`-3.137` vs `-2.711` `born_unc` and `-2.427` `same_pol_ctrl`) and stabilizes `10/10` native signs (`8/10` for both controls), but reduces `mean_gap_kcal` (`+141.05` vs `+187.04` `born_unc` and `+142.03` `same_pol_ctrl`). Under the strict conjunctive rule (`mean_z` AND `mean_gap_kcal`), incremental energetic credit over bare Gauss-Born screening belongs specifically to `born_cap_hb`, not `born_occl`. For `born_occl`, the raw gap narrowed while the spread of shuffled-sequence energies also decreased.
3. **Living vs. Frozen transparency:** `frozen` yields slightly stronger threading Z-scores (`-3.265` vs `-3.137`), larger gaps (`+155.56` vs `+141.05 kcal/mol`), and much more negative native energies (`-440.57` vs `-126.33 kcal/mol`), alongside much larger nonpolar burial energies (`frozen__e_np = -533.97` vs `living__e_np = -216.24 kcal/mol`, `gap +20.95` vs `+8.51`). Whether frozen water's higher surface tension accounts for the threading difference is a plausible untested hypothesis rather than an established causal finding. Meanwhile, `living` converged tightly (`max_fp_residual_living <= 1.00e-11` across Blocks 3 and 4) whereas `frozen` showed poorer fixed-point convergence (`max_fp_residual_frozen = 0.3277–0.4790`). Sub-linearity sanity check (`born_occl < lin_comp` on natives): `10/10` (`p = 0.000977`, mathematical consequence of `gaussBorn_strictly_sublinear`).

---
doc_id: foundation-maxwell-source-polar-compensated-transfer-results-001
version: 1.0.1
last_updated: 2026-12-27
status: sealed
author: Antigravity
contributors: [Astra, Fable]
parent_docs:
  - doc_id: foundation-maxwell-source-polar-compensated-transfer-protocol-001
    relationship: fulfills
  - doc_id: foundation-signed-amphipathic-living-transfer-results-001
    relationship: extends
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [CliffordCLR, Maxwell-boundary-stress, solute-source-partition, polar-compensation, hydrogen-bond, salt-bridge, amphipathic, living-lattice, stageA8, sealed-results]
last_sync: 2026-12-27
sync_notes: Sealed prospective results for Rung 31 Stage A.8 (v1.0.1 incorporates all Astra post-run audit README-only refinements; zero locked files touched).
---

# Rung 31 Stage A.8 — Maxwell-Inspired Boundary Partitioning & Living `CliffordCLR` Internal Polar Compensation

## Conceptual Story (Plain English)

### What were we testing?
When proteins fold in water, greasy parts tend to tuck inside while electrically charged and water-loving parts usually face water—unless they can form a matching internal chemical bond with an opposite neighbor inside the fold. We tested linked physical ideas built from our self-adjusting water lattice without fitted knobs:

- **Fairer atom-level electrical accounting:** Previously, assigning a molecule's electrical water attraction by outer surface patch caused charged tips on long side chains to make their neighboring greasy stems look water-loving. We tested whether concentrating that energy on high-stress surface patches and tracing it back to the inner atom groups whose electric pull created it would clean up those stems and sharpen atom-by-atom burial predictions in real proteins.
- **Crediting internal chemical bonds for buried water-loving atoms:** Previously, charging a steep cost whenever a water-loving atom was buried—without crediting internal bonds—damaged how well our energy law distinguished realistic folds from distorted shapes. We tested whether letting our self-adjusting water lattice sense when a buried polar atom sits near a chemically opposite partner, and relaxing its burial cost accordingly, would restore fold recognition while outperforming wrong-chemistry crowding and mismatched-polarity controls.

### Did it pass, fail, or come back mixed?
**It came back decisively mixed.** The formal math, self-adjusting water-lattice laws, and independent checks passed cleanly, and whole-residue burial predictions replicated strongly on a brand-new unseen set of standalone proteins. However, our headline atom-level rerouting test and our internal-bond fold-ranking test failed their pass bars. On unseen real proteins, the distance-based chemical detector showed an encouraging overall gap between matching and mismatched polar neighbors, yet performed inconsistently across individual proteins and therefore fell short of its full consistency bar.

### Mechanically, why did the system behave that way?
Because we tested the change in controlled steps rather than all together, the data separated a sharp gain from a sharp loss:

- **The simpler surface-stress change helped across the larger protein sets, while tracing energy back to inner atom groups undid that gain:** Keeping the stress-weighted electrical share directly on each atom's surface patch consistently improved atom-by-atom burial predictions across the larger protein collections, including the unseen blind set. Adding the inner-group rerouting step shifted large amounts of water attraction onto buried aromatic ring carbons and lifted the greasy score of charged-chain stems, which coincided with a steep drop in atom-by-atom accuracy. Why that redistribution hurt accuracy so strongly—whether from unbalanced partial charges on hydrogen-free ring carbons, from losing the solvation pull of a tethered charged tip on its own stem, or a combination of them—is a concrete physical explanation that still needs direct causal testing.
- **Rewarding unoriented internal contacts hurt fold recognition:** On the fold-ranking benchmark, crediting distance-based internal contacts shrank the average energy gap separating worse-folded shapes from closer-to-native shapes, dropped ranking accuracy well below leaving buried polar atoms uncompensated, and allowed more distorted shapes to outscore the true native fold. In unseen real proteins, buried hydrogen-bond donors consistently preferred chemically opposite neighbors, whereas acceptors showed a noticeably weaker, protein-dependent gap. Plausible hypotheses to test next (not yet established by this run) are that an unoriented, unlimited-partner distance rule lets compact misfolded shapes earn unearned bond credit from grazing contacts—and that buried acceptors experience crowding from nearby backbone oxygens that a distance-only rule cannot distinguish from real bonds.
- **Self-adjusting versus frozen static lattice:** Results between the self-adjusting lattice and its frozen static control were split across protein metrics—the static version tied or edged ahead on fold wins, buried-atom density correlation, and unseen deposited residue ranking, while the self-adjusting version edged ahead on some extensive energy measures and rebuilt residue ranking. Superiority of the self-adjusting lattice at the protein level was not established here.

### What does this tell us to try next?
Promote and independently test the simpler **surface-patch stress weighting**—the piece that consistently lifted atom-by-atom predictions across the larger protein collections—without inner-group charge rerouting. For internal polar compensation, test directly whether adding **real bond directionality (donor-to-acceptor angle geometry) and finite partner limits** sharpens acceptor specificity in real proteins and prevents distorted folds from earning false bond credit.

---

## Technical Details & Receipts

### 1. Pre-Registered Gate Scorecard (`G1–G5`)

Locked pre-run Git commit: `e8879a4c69d815b761558f808747cd40eac39c2b` on `exp/rung31-multiscale-protein-folding` (`git.dirty = false`).
`pre_run_bundle_sha256`: `63fd04ab3a67738b089593205c9d676cba201c145cd22ca0c1a7517763770cc0`.
Sequential dual replay (`stagea8_run1` vs `stagea8_run2`): `diff -qr` exit `0` (byte-for-byte identical).
Standalone zero-repo-import verifier ([check_maxwell_source_polar_compensated_transfer.py](../../../Tools/check_maxwell_source_polar_compensated_transfer.py)): **`CHECK PASS`**, `max_err = 2.132e-13 < 1e-11`, `70/70` upstream pins verified, `43/43` pure Lean 4 theorems verified. *(Note: `G5` is externally verified per protocol and is not an entry in `summary.json["gates"]`.)*

| Gate | Verdict | Passed / Total Subchecks | Key Result & Exact Failure Attribution |
|---|---:|---:|---|
| **`G1`** (Living `CliffordCLR` curved cavity + H-bond phase transition) | **PASS** | `10 / 10` | Stage A.7 anchor err `< 1e-12`; `s_crit = 0.80`; `d_half(N–O) = 3.6514 Å`, `d_crit(N–O) = 4.0815 Å`; RK4 `K_end_err = 3.55e-15` (`s=0.90`), `k_end = 9.41e-12` (`s=0.75`); exact union/compensation bounds. |
| **`G2`** (24-species `MaxStress+E2` molecular & amphipathic checks) | **FAIL** | `11 / 12` | Passed molecular anchor (`7.82e-14`), conservation (`2.84e-14`), non-positive group electrostatics (water max `-0.0405171 kcal/mol`, oil max `-0.000230143 kcal/mol`), `5/5` amphipathic checks, `CSS.SG > 0 > CYS.SG`, `LYS/ARG` stem spillover elimination, and `E(3)+refl` on `σ_a` (`max = 9.21e-11 < 1e-10`). Missed **only** `e3_dG_invariant < 1e-10` (`PHE = 5.04e-10`, `ASP = 2.30e-10 kcal/mol`, area-scaled from `~1e-11` `σ` noise). |
| **`G3a`** (Phase 5 `H1` burial-only replacement; reused dev set) | **FAIL** | `9 / 10` | Rescaled `H1` passed all `5` checks (`58/72`, `0/48` below native, 200-seed perm `p = 0.0149`, breathing `ext = -0.058` vs baseline `-1.813` [`+1.755` gain] and `ext > cmp [-1.454]`); living vs frozen far-vs-near decoy gap contrast `+7.098` vs `+9.500` (**frozen higher gap**, tied at `57/72`). Missed **only** unscaled `h1_wins_ge_58` (`57/72`, `0/48` below native, identical to Stage A.7 `57/72`). |
| **`G3b`** (Phase 5 `H2` unified burial + polar compensation; reused dev set) | **FAIL** | `2 / 9` | Passed Stage A.7 uncompensated anchor (`47/72`, `{"1crn":0,"1pgb":0,"1vii":1}`, err `1.07e-14`) and beat partner-matched `same_pol` (`39/72` vs `36/72`, gap `+8.398` vs `+5.224`). **Failed** all primary rescue checks: regressed below uncompensated `A7` (`47/72`) & `A8` (`49/72`), `7` decoys below native on `1VII`, below `frozen` (`40/72`, `6` below native, though living had slightly higher gap `+8.398` vs `+8.311`), below `apolar_ctrl` (`40/72`, `5` below native), and below 200-seed shuffle (`mean = 39.83/72`, `p = 0.6169`). |
| **`G4a`** (Non-blind repeat Stage A.7 10-PDB per-atom rescue, `4,016` atoms) | **FAIL** | `2 / 7` | Primary `MaxStress_E2` dropped to `dG ρ = +0.2657` (`pr = +0.1974`, `ds_p = 0.0050`), `σ ρ = +0.2450` (`pr = +0.1765`, `ds_p = 0.0100`), losing to Stage A.7 `A7_tess` (`+0.3462`). **Secondary ablation `MaxStress_tess` surged to `σ ρ = +0.3869` (`+0.0407` over `A7_tess`).** |
| **`G4b`** (Strictly blind Stage A.8 10-PDB, `977` non-GLY / `4,063` atoms) | **FAIL** | `12 / 17` | **Residue replication: `9 / 9 PASS`** (`s_A8_signed_css` deposited `ρ = +0.4701`, `pr = +0.4732`, `perm_p = 0.0050`, `min_pdb = +0.3378`, rebuilt `+0.4882` vs sphere `+0.3930`, beat CSS-matched clipped `+0.4606` and vapor-water `+0.3880`, burial fidelity `+0.9404` vs sphere `+0.9247`). **Per-atom primary `MaxStress_E2`: `3 / 8`** (`dG ρ = +0.2786`, depth-adjusted `pr = +0.2266 < 0.30`; `σ ρ = +0.2853`, depth-adjusted `pr = +0.2354 < 0.30`; depth-stratified `p = 0.0050`; losing to `A7_tess` `+0.3499`). **Secondary ablation `MaxStress_tess` surged to `σ ρ = +0.3966` (`+0.0467` over `A7_tess`).** |
| **`G4c`** (Strictly blind Stage A.8 10-PDB protein-blocked H-bond detector) | **FAIL** | `5 / 6` | Geometric baseline: `10/10` PDBs (`0.719` vs `0.174`, sign-flip `p = 0.00098`; `I_apolar_ctrl` also rises `0.792` vs `0.189`). **Primary pure-vs-pure chemical specificity:** `0.634` vs `0.284` (`+0.350`), exact protein sign-flip **PASSED (`p = 0.00391 ≤ 0.01`)**, pure donors **`10/10` PDBs (`p = 0.00098`)**, pure acceptors **`7/10` PDBs (`p = 0.01660`)**. Missed **only** `pure_comp_gt_same_pol_9of10_pdbs` (`8/10`, due to NMR `1JLI [-0.0236]` and `2HQI [-0.0463]`). Consistency check `G4c.3`: `10/10` (`0.7195 > 0.6990`). |
| **`G5`** (Formal Lean proofs, off-panel tests, dual replay, standalone checker; external) | **PASS** | `4 / 4` | `43/43` Lean theorems (`-DwarningAsError=true`, `0 sorryAx`), `8/8` off-panel tests, `diff -qr` exit `0`, standalone checker `CHECK PASS` (`max_err = 2.132e-13`, `git_dirty = False`). |

---

### 2. Complete Living vs. Frozen Static Control Summary (Pre-Committed Direction Disclosure)

No Stage A.8 gate certified living over frozen at the protein level. Across protein metrics, directions were split:

| Metric | Living (`dK/dt ≠ 0`) | Frozen (`dK/dt = 0`) | Direction |
|---|---:|---:|---|
| Phase 5 `H1` wins (`/72`) | `57` | `57` | Tie |
| Phase 5 `H1` far-vs-near decoy mean gap (`kcal/mol`) | `+7.098` | `+9.500` | Frozen higher |
| Phase 5 `H2` wins (`/72`) | `39` | `40` | Frozen higher |
| Phase 5 `H2` decoys below native (`1VII`) | `7` | `6` | Frozen fewer |
| Phase 5 `H2` far-vs-near decoy mean gap (`kcal/mol`) | `+8.398` | `+8.311` | Living higher |
| Blind Stage A.8 deposited residue `ρ` | `+0.4701` | `+0.4723` | Frozen higher |
| Blind Stage A.8 deposited atom `σ` `ρ` (`MaxStress_E2`) | `+0.2853` | `+0.3004` | Frozen higher |
| Blind Stage A.8 deposited atom `ΔG` `ρ` (`MaxStress_E2`) | `+0.2786` | `+0.2744` | Living higher |
| Blind Stage A.8 rebuilt residue `ρ` | `+0.4882` | `+0.4863` | Living higher |
| Blind Stage A.8 rebuilt atom `σ` `ρ` (`MaxStress_E2`) | `+0.3487` | `+0.3546` | Frozen higher |
| Blind Stage A.8 rebuilt atom `ΔG` `ρ` (`MaxStress_E2`) | `+0.3433` | `+0.3377` | Living higher |

---

### 3. Block 2 Ablation: Per-Atom Transfer Densities (`σ_a`, `kcal/(mol·Å²)`, Living Mode)

| Residue & Atom | `A7_tess` | `MaxStress_tess` (Step 1) | `MaxStress_E2` (Step 2 Primary) | Key Observed Shift |
|---|---:|---:|---:|---|
| `LEU.CB / CD1 / CD2` | `+0.0250` | `+0.0249` | `+0.0255` | Stable apolar reference across all 3 partitions |
| `PHE.CG` (quaternary ring junction) | `-0.0132` | `-0.0137` | **`-0.0912`** | Large negative shift on H-less ring `CG` under `MaxStress_E2` |
| `TYR.CG` / `TYR.OH` | `-0.0154` / `-0.0517` | `-0.0163` / `-0.0553` | **`-0.1300`** / `-0.0522` | `MaxStress_E2` places `TYR.CG` `2.5×` more negative than `TYR.OH` |
| `TRP.CG` / `TRP.NE1` | `-0.0367` / `-0.0353` | `-0.0451` / `-0.0361` | **`-0.1725`** / `-0.0506` | `MaxStress_E2` places `TRP.CG` `3.4×` more negative than `TRP.NE1` |
| `LYS` stem (`CB, CG, CD, CE`) unw. mean | `-0.0726` | `-0.0458` | **`+0.0122`** (`CD=+0.0299`) | `MaxStress_E2` clears stem sign but ranks `LYS.CD > LEU.CD` |
| `LYS.NZ` | `-0.4999` | `-0.5528` | `-0.6691` | Sharper polar concentration under squared surface-charge stress |
| `ARG` stem (`CB, CG, CD`) unw. mean | `-0.0455` | `-0.0101` | **`+0.0067`** | `MaxStress_tess` turns `ARG.CG` positive (`+0.0029`); `E2` turns mean positive |
| `CSS.SG` vs `CYS.SG` | `-0.0007` vs `-0.0081` | `-0.0043` vs `-0.0105` | **`+0.0007` vs `-0.0032`** | `MaxStress_E2` achieves `CSS.SG > 0 > CYS.SG` |

---

### 4. Block 3A Phase 5 Causal 2×2 Summary (`1VII, 1CRN, 1PGB`, `72` Pairs, `48` Decoys/Target)

*Scope reminder:* Reused 3-target development benchmark (zero H2 arms run prior to protocol drafting). Mean gap is the matched far-minus-near decoy energy difference (`ef - en`); decoys below native are counted separately.

| Phase 5 Arm | Mode | Wins `/72` | Extended `/36` | Compact `/36` | By Target (`1CRN/1PGB/1VII`) | Decoys `<` Native | Mean Gap (`kcal/mol`) | Breathing `P_R` (`ext / cmp`) |
|---|---|---:|---:|---:|---|---:|---:|---|
| `baseline` | Ref | `58` | `28` | `30` | `19 / 21 / 18` | `0/0/0` | `+7.804` | `-1.813 / -3.050` |
| `stageA7_per_atom_tess_anchor` | `H1` | `57` | `27` | `30` | `17 / 21 / 19` | `0/0/0` | `+7.108` | `-1.595 / -2.817` |
| `H1_burial_only_A8_maxwell_tess_living` | `H1` | `57` | `27` | `30` | `17 / 21 / 19` | `0/0/0` | `+7.385` | `-1.623 / -2.872` |
| `H1_burial_only_A8_maxwell_e2_living` | `H1` | `57` | `27` | `30` | `17 / 21 / 19` | `0/0/0` | `+7.098` | `-1.476 / -2.725` |
| `H1_burial_only_A8_maxwell_e2_frozen_clr` | `H1` ctrl | `57` | `27` | `30` | `20 / 19 / 18` | `0/0/0` | **`+9.500`** | `-0.017 / -1.437` |
| `H1_burial_only_A8_maxwell_e2_living_at_gamma_eff_A3` | `H1` rescaled | **`58`** | `29` | `29` | `20 / 20 / 18` | `0/0/0` | `+8.568` | **`-0.058 / -1.454`** |
| `H2_both_uncompensated_A7_tess_anchor` | `H2` base | `47` | `20` | `27` | `17 / 15 / 15` | `0/0/1` | `+22.495` | — |
| `H2_both_uncompensated_A8_foldDelta` | `H2` base | **`49`** | `22` | `27` | `18 / 16 / 15` | `0/0/3` | `+21.846` | — |
| `H2_both_compensated_A8_living_clr` | `H2` primary | **`39`** | `19` | `20` | `15 / 10 / 14` | `0/0/7` | `+8.398` | — |
| `H2_both_compensated_A8_frozen_clr` | `H2` ctrl | `40` | `20` | `20` | `16 / 11 / 13` | `0/0/6` | `+8.311` | — |
| `H2_both_same_polarity_ctrl_living` | `H2` ctrl | `36` | `16` | `20` | `14 / 11 / 11` | `0/2/8` | `+5.224` | — |
| `H2_both_apolar_crowd_ctrl_living` | `H2` ctrl | `40` | `18` | `22` | `18 / 10 / 12` | `0/0/5` | `+3.417` | — |
| `H2_both_compensated_A8_living_clr_at_gamma_eff_A3` | `H2` rescaled | `37` | `18` | `19` | `16 / 10 / 11` | `1/2/18` | `+13.912` | — |

- **200-seed 89-atom-type shuffles (`3601..3800`):** `H1_living`: `obs=57` vs `mean=54.23` (`p = 0.0697`); `H1_rescaled`: `obs=58` vs `mean=50.97` (**`p = 0.0149`**); `H2_living`: `obs=39` vs `mean=39.83` (`p = 0.6169`).
- **`phase5_h2_diagnostics`:** Mean `I` across polar atoms (`σ < 0`, `is_d ∨ is_a`): `apolar_ctrl = 0.3782`, `living = 0.3037`, `same_pol = 0.2913`, `frozen = 0.2853`; uncompensated negative-$\sigma$, non-donor/non-acceptor atoms (negative-$\sigma$ carbons and thioether `MET.SD`) account for `2.64%` (`0.02637`) of total negative-$\sigma$ burial penalty.

---

### 5. Block 3B Across All 5 Disjoint Globular PDB Panels (`43` PDBs, `3,565` Non-GLY)

*Blind panel disclosure (`panel_10pdb_blind_a8`, deposited `5` X-ray `1.04–1.80 Å` + `5` NMR):* `1HCD, 1I2T, 1JLI, 1PBA, 1T2I, 1TEN, 2CHF, 2HQI, 2LZM, 2VIK` (`977` retained non-GLY / `4,063` side-chain heavy atoms; `1TEN` incomplete terminal `ARG A 802` per `REMARK 470` excluded by both parsers; `2VIK` and Phase 5 `1VII` are non-overlapping domains of chicken villin `UniProt P02640`).

#### A. Residue Replication & Per-Atom Ablation Ladder (Deposited Structures)

| Panel (`N` non-GLY / atoms) | Residue `s_A8_css` (`living` / `frozen`) | Residue `min_pdb` / `h_clip` / `h_A3` | Per-Atom `A7_tess` `σ` | **Per-Atom `MaxStress_tess` `σ` (Step 1 Ablation)** | Per-Atom `MaxStress_E2` `σ` / `dG` (Primary) | `frozen` `MaxStress_E2` `σ` / `dG` |
|---|---:|---|---:|---:|---:|---:|
| `panel_3pdb` (`54` / `274`) | `+0.4424` / `+0.4263` | `+0.0087` / `+0.4377` / `+0.2687` | `+0.4364` | `+0.4177` | `+0.3183` / `+0.3546` | `+0.3199` / `+0.3295` |
| `panel_10pdb_a5` (`698` / `2,994`) | `+0.5279` / `+0.5258` | `+0.2930` / `+0.5186` / `+0.4693` | `+0.3874` | **`+0.4446`** (`+0.0573`) | `+0.3284` / `+0.3441` | `+0.3206` / `+0.3320` |
| `panel_10pdb_a6` (`858` / `3,477`) | `+0.4530` / `+0.4636` | `+0.1896` / `+0.4231` / `+0.3365` | `+0.3305` | **`+0.3727`** (`+0.0421`) | `+0.2597` / `+0.2572` | `+0.2773` / `+0.2470` |
| `panel_10pdb_a7` (`978` / `4,016`, non-blind) | `+0.4773` / `+0.4930` | `+0.2644` / `+0.4435` / `+0.3135` | `+0.3462` | **`+0.3869`** (`+0.0407`) | `+0.2450` / `+0.2657` | `+0.2501` / `+0.2628` |
| **`panel_10pdb_blind_a8` (`977` / `4,063`, BLIND)** | **`+0.4701`** / `+0.4723` | **`+0.3378`** / `+0.4606` / `+0.3880` | `+0.3499` | **`+0.3966`** (**`+0.0467`**) | `+0.2853` / `+0.2786` | `+0.3004` / `+0.2744` |

*(Improvements computed from unrounded values before rounding to four decimal places.)*

- **Within-residue amphipathic contrasts on strictly blind Stage A.8 (`panel_10pdb_blind_a8`, Mann–Whitney vs `LEU/ILE/MET` depth control `mean_diff = +0.0429`, `n = 180`):**
  - `TYR` ring vs `OH` (`n = 34`): `mean_diff = +0.2331` (`MW p = 2.04e-6`).
  - `LYS` stem vs `NZ` (`n = 68`): `mean_diff = +0.1731` (`MW p = 3.02e-5`).
  - `ARG` stem vs guanidinium (`n = 46`): `mean_diff = +0.1288` (`MW p = 4.21e-3`).
  - Sign-partitioned `MaxStress_E2` (`n = 628`): `mean_diff = +0.0886` (`MW p = 2.22e-3`).
  - `TRP` ring vs `NE1` (`n = 10`): `mean_diff = +0.1272` (`MW p = 0.347`); `THR` `CG2` vs `OG1` (`n = 73`): `mean_diff = -0.0981` (`MW p = 0.9998`).

#### B. Protein-Blocked Living `CliffordCLR` H-Bond & Salt-Bridge Detector (`G4c`)

*Scope reminder:* Validates geometric and chemical contact detection on native proteins, NOT H2 decoy energetics.

| Panel | Buried vs Exposed `I_living` (`PDBs+`, sign-flip `p`) | Side-by-Side `I_apolar_ctrl` (`bur / exp`) | Pure-Only `I_pure_comp` vs `I_pure_same_pol` (`n`, `PDBs+`, sign-flip `p`) | Pure Donors Only (`n`, `PDBs+`, sign-flip `p`) | Pure Acceptors Only (`n`, `PDBs+`, sign-flip `p`) | Buried Ionic Satisfied (`n_bur`, `mean I`, `% > 0`) |
|---|---|---|---|---|---|---|
| `panel_3pdb` | `0.531` vs `0.119` (`3/3`, `0.125`) | `0.823` / `0.150` | `0.462` vs `0.139` (`11`, `2/2`, `0.250`) | `0.398` vs `0.000` (`5`, `1/2`, `0.500`) | `0.515` vs `0.255` (`6`, `2/2`, `0.250`) | `6`, `0.348`, `50.0%` |
| `panel_10pdb_a5` | `0.690` vs `0.154` (`10/10`, `0.00098`) | `0.779` / `0.172` | `0.631` vs `0.211` (`255`, `9/10`, `0.00195`) | `0.639` vs `0.210` (`121`, **`10/10`**, `0.00098`) | `0.623` vs `0.213` (`134`, `9/10`, `0.00195`) | `177`, `0.684`, `79.7%` |
| `panel_10pdb_a6` | `0.700` vs `0.181` (`10/10`, `0.00098`) | `0.812` / `0.186` | `0.580` vs `0.220` (`290`, `8/10`, `0.00586`) | `0.591` vs `0.216` (`137`, **`10/10`**, `0.00098`) | `0.570` vs `0.224` (`153`, `8/10`, `0.01172`) | `179`, `0.691`, `82.7%` |
| `panel_10pdb_a7` | `0.732` vs `0.207` (`10/10`, `0.00098`) | `0.834` / `0.209` | `0.625` vs `0.227` (`336`, `10/10`, `0.00098`) | `0.606` vs `0.201` (`165`, **`10/10`**, `0.00098`) | `0.643` vs `0.251` (`171`, `9/10`, `0.00195`) | `233`, `0.690`, `80.7%` |
| **`panel_10pdb_blind_a8` (BLIND)** | **`0.719` vs `0.174` (`10/10`, `0.00098`)** | `0.792` / `0.189` | **`0.634` vs `0.284`** (`335`, **`8/10`**, **`0.00391`**) | **`0.666` vs `0.211`** (`151`, **`10/10`**, **`0.00098`**) | `0.608` vs `0.345` (`184`, `7/10`, `0.01660`) | **`253`, `0.716`, `83.8%`** |

- **Per-PDB `pure_buried_comp_vs_same_pol` mean differences on blind Stage A.8:** `1PBA (+0.727)`, `1I2T (+0.575)`, `1TEN (+0.514)`, `2CHF (+0.511)`, `2LZM (+0.364)`, `1T2I (+0.198)`, `2VIK (+0.192)`, `1HCD (+0.189)`, `1JLI (-0.024, NMR; donors +0.164, acceptors -0.233)`, `2HQI (-0.046, NMR; donors +0.042, acceptors -0.091)`. Partner pools on blind A.8: `1,314` pure donors, `1,409` pure acceptors, `265` amphiprotic, `5,196` carbons.

---

### 6. Artifacts, Formal Proofs, Delegates & SHA-256 Receipts

- **Protocol:** [protocol.md](./protocol.md)
- **Lean 4 Proofs (`43/43` pure `[propext, Classical.choice, Quot.sound]`, `0 sorryAx`, `-DwarningAsError=true`):** [MaxwellSourcePolarCompensatedTransfer.lean](../../../Tools/MaxwellSourcePolarCompensatedTransfer.lean) · [axioms.txt](./axioms.txt) (`5bac01e9b5c0d848999b537f0ca025f78b9afabf9a11ace6c50d10bc42d90406`)
- **Driver, Standalone Checker & Off-Panel Tests:** [maxwell_source_polar_compensated_transfer.py](../../../Tools/maxwell_source_polar_compensated_transfer.py) · [check_maxwell_source_polar_compensated_transfer.py](../../../Tools/check_maxwell_source_polar_compensated_transfer.py) · [test_maxwell_source_polar_compensated_transfer.py](../../../Tools/test_maxwell_source_polar_compensated_transfer.py) (`8/8 PASS`)
- **Sealed JSON Outputs & SHA-256 Digests:**
  - [source.json](./source.json): `789f0abea4d0df8057c551d1d1a07bbbefd42b808f9f33d45682d07d5c61dac0`
  - [block1_living_clr_hbond.json](./block1_living_clr_hbond.json): `53ed41eef4c16bd6d9edccb6219c87b02e25092eceec214347f4d0a4940b6445`
  - [block2_maxwell_source_aa.json](./block2_maxwell_source_aa.json): `0a51a752ddd51f1b5e41033839365b418ed1b172a6c57067296e48780529315d`
  - [block3_compensated_protein_transfer.json](./block3_compensated_protein_transfer.json): `4277a357fac194fc6e081e5ce3b94cd0d78cf5b33648ba6305413bd5fd73fedf`
  - [summary.json](./summary.json): `dd78bde28daf4c47b2d14bf1132230b9abb267e9fb7bfa1d72e5c9452a366c3d`
- **Adversarial Audit Trail:**
  - [Astra R1 Pre-Run Adversarial Audit: Rung 31 Stage A.8](t3-thread://v2/ca1e0d6c-caa5-40a8-bc9c-c907a214af4f/thread:delegated-task:command%3Amcp%3A2f7bbede-fe77-4210-b7c8-d4183a5a2d15%3Adelegate-task%3Aastra-r1-review-stageA8-01) (`HOLD` → 2 P0 / 6 P1 fixed)
  - [Fable R1 Pre-Run Adversarial Audit: Rung 31 Stage A.8](t3-thread://v2/ca1e0d6c-caa5-40a8-bc9c-c907a214af4f/thread:delegated-task:command%3Amcp%3A2f7bbede-fe77-4210-b7c8-d4183a5a2d15%3Adelegate-task%3Afable-r1-review-stageA8-01) (`HOLD` → 0 P0 / 3 P1 fixed)
  - [Astra R2 Focused Pre-Run Verification: Rung 31 Stage A.8](t3-thread://v2/ca1e0d6c-caa5-40a8-bc9c-c907a214af4f/thread:delegated-task:command%3Amcp%3Ac7bb7b77-91ff-43ce-949a-5f5e6d77ed6a%3Adelegate-task%3Aastra-r2-review-stageA8-01) (`APPROVE TO LOCK`, 0 P0 / 0 P1)
  - [Fable R2 Focused Pre-Run Verification: Rung 31 Stage A.8](t3-thread://v2/ca1e0d6c-caa5-40a8-bc9c-c907a214af4f/thread:delegated-task:command%3Amcp%3Ac7bb7b77-91ff-43ce-949a-5f5e6d77ed6a%3Adelegate-task%3Afable-r2-review-stageA8-01) (`APPROVE TO LOCK`, 0 P0 / 0 P1)
  - [Astra Post-Run Scientific Audit: Rung 31 Stage A.8](t3-thread://v2/ca1e0d6c-caa5-40a8-bc9c-c907a214af4f/thread:delegated-task:command%3Amcp%3A5ad997f1-b521-4342-b6f1-d95104250c5e%3Adelegate-task%3Aastra-post-run-audit-stageA8-01) (`REVISE BEFORE SEAL — README only` → all 5 items A–E applied in `v1.0.1`)

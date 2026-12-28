---
doc_id: foundation-full-energy-continuous-packing-backrub-results-001
version: 1.0.0
last_updated: 2026-12-28
status: sealed
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-full-energy-continuous-packing-backrub-protocol-001
    relationship: implements
  - doc_id: foundation-coupled-living-gauss-born-polar-lattice-results-001
    relationship: extends
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [CliffordCLR, Gauss-Born, full-energy-packing, continuous-chi, backrub, living-lattice, stageB2, sealed-results]
last_sync: 2026-12-28
sync_notes: Sealed results report for Rung 31 Stage B.2 from bit-exact dual replay locked at commit 6f1799dbc3cb24c5f5e3c40d7397a557e078f00c.
---

# Rung 31 Stage B.2 — Full-Energy Continuous Packing and Gentle Backbone Adjustment

## Plain-English Story

### What we were testing
Earlier work showed that our water-and-hydrogen-bond physics could score finished crystal proteins accurately, yet still struggled when asked to rebuild side chains from scratch on an empty protein backbone. We tested a linked hypothesis: giving the builder the full water-transfer balance while letting side chains twist smoothly off rigid angles should let them settle closer to crystal shapes, and adding gentle local backbone hinges should keep real crystal backbones steady while pulling disturbed backbones back toward their true shape. We checked an earlier protein set deliberately as a non-blind regression test, while drawing our main conclusions strictly from a brand-new set of unseen high-resolution crystal proteins with fixed geometric rules and without any fitted parameters or learned models.

### Did it pass, fail, or come back mixed?
The experiment came back genuinely mixed, with clear wins alongside honest misses. Gentle local backbone adjustment passed its full blind test cleanly: real crystal backbones stayed steady, and disturbed backbones pulled noticeably closer to their true crystal shapes across the entire unseen set, beating pure collision-avoidance controls cleanly. Inside side-chain rebuilding, directional hydrogen-bond relief also proved its causal value decisively, rescuing buried polar chemistry, lowering the model's calculated water-transfer energy across all unseen proteins, and outperforming stripped electrical-shielding and wrong-chemistry controls. However, overall side-chain shape accuracy missed its blind targets against rigid baselines, and the isolated adaptive-water versus rigid-water comparison ended in a near tie on hydrogen-bond scores and shapes.

### Mechanically, why did it behave that way?
On disturbed backbones, gentle local hinge moves let colliding atoms step apart while directional backbone hydrogen bonds pulled the disturbed chain measurably closer to the crystal backbone. Our isolated controls show that the backbone hydrogen-bond network accounts for the bulk of the gain beyond simple collision relief, while side-chain water transfer adds only a small, unconfirmed extra nudge.

On side-chain rebuilding, letting angles twist freely relaxed the tight atom crowding that blocks rigid grids, yet even a pure collision-avoidance builder drifted farther from crystal shapes on several unseen folds when allowed to twist freely. A plausible explanation—not yet isolated experimentally—is that allowing unrestricted twisting without natural staggered rotational grooves lets carbon chains drift into strained angles instead of settling in the right resting pocket. Likewise, adaptive water and rigid water behaved almost identically when their water-avoidance scales were matched; a plausible, untested explanation is that relaxed hydrogen bonds sit in a tight distance range where the adaptive and rigid response curves nearly overlap, leaving cleaner solver convergence on crowded test cases as the main observed difference here.

### What this tells us to try next
The results point directly to a focused next set of physical ingredients to test, treated as plausible untested hypotheses rather than established causes. Adding a natural staggered rotational barrier along covalent bonds may let smooth side-chain twisting relieve atom crowding without drifting into strained shapes. Adding short-range sticky attraction between neighboring atoms and explicit sulfur cross-link geometry may also help pin tightly packed and surface-rich folds where collision avoidance and water transfer alone are too soft. Finally, testing adaptive versus rigid water behavior on stretched or strained transition geometries—rather than relaxed resting bonds—should provide a sharper physical separator.

---

## Technical Details & Receipts

### 1. Provenance, Immutability & Standalone Verification (`G5 = PASS`)

- **Pre-run clean Git lock commit:** `6f1799dbc3cb24c5f5e3c40d7397a557e078f00c` (`git_dirty = false`, branch `exp/rung31-multiscale-protein-folding`)
- **Pre-run bundle SHA-256 (`101` upstream pins + `7` locked Stage B.2 files):** `9d84ab75f1b5a45f518b0a55490bfdfe55968e03638d2c3ec2e39abc2239ed33`
- **Bit-exact sequential dual replay (`--workers 8`):** Run 1 (`3511.28 s`) vs. Run 2 (`2966.60 s`) — `diff -qr` exited `0` (`BIT_EXACT_DUAL_REPLAY=PASS`).
- **Standalone zero-repo-import verifier:** [`check_full_energy_continuous_packing_backrub.py`](../../../Tools/check_full_energy_continuous_packing_backrub.py) returned `CHECK PASS (max_err=0.000e+00, allow_dirty=False)`.
- **Formal Lean 4 verification:** [`FullEnergyContinuousPackingBackrub.lean`](../../../Tools/FullEnergyContinuousPackingBackrub.lean) built cleanly with `-DwarningAsError=true`; [`axioms.txt`](./axioms.txt) certifies `36/36` theorems, `0 sorryAx`, strictly `[propext, Classical.choice, Quot.sound]`, conjoined alongside locked Foundation `LP095`.
- **Fixed-point residuals (`max_iter = 400`, damping `0.85/0.15`):**
  - **Living (`dK/dt ≠ 0`) — ALL strictly `< 1e-11` (`G5` hard-checked):**
    - Block 2 eval / search: `9.959e-12` / `9.999e-12`
    - Block 3 eval / search: `9.985e-12` / `9.998e-12`
    - Block 4 Backrub: `1.000e-11` (`9.99978e-12 < 1e-11`)
  - **Frozen (`dK/dt = 0`) — report-only per [`protocol.md`](./protocol.md) §3:**
    - Block 2 eval / search: `9.698e-12` / `0.1078` (search-time residual exceeded `1e-11` on crowded sites)
    - Block 3 eval / search: `9.798e-12` / `9.999e-12` (every blind Block 3 frozen run converged `< 1e-11`)
    - Block 4 Backrub: `0.07376` (specifically on native `3s0a`, `frozen_clr_liv_tab`; every perturbed Block 4 frozen run converged `< 1e-11`, max `9.993e-12`)

| Artifact | SHA-256 |
|---|---|
| [`source.json`](./source.json) | `18666e0ebec60274fe6a1836e6b26cf440d041c432d1e287ae1d16626d8dc9d1` |
| [`block1_isolated_invariants.json`](./block1_isolated_invariants.json) | `581d36bd1b4a572cb4b66209564d32144b451d91e348902b5263d8dfa0f0eb3d` |
| [`block2_stageB1_regression.json`](./block2_stageB1_regression.json) | `d2014d1dc5f0e860c8e820056f50510b1651156c296c65c4bd36d5ded3d72462` |
| [`block3_blind_packing.json`](./block3_blind_packing.json) | `aaad35c4c462c06f23f1656f9a280271edfc83c95a8b38772ff1ba9e92f04739` |
| [`block4_blind_backrub.json`](./block4_blind_backrub.json) | `bff56218cedac23db62f6eddda6a5e59162df61cca93704d6906c15789a13beb` |
| [`summary.json`](./summary.json) | `a9f542651f65b301e792a8ebf9d751e2d8ed62aa152aaa9d86afb9b0894f05ca` |

---

### 2. Pre-Registered Gate Scorecard (`G1–G5`)

| Gate | Subcheck | Outcome | Key Measurement |
|---|---|---:|---|
| **`G1`** | `fast_clr_exact_lt_1e13` | **PASS** | `max_err_living = 1.09e-14`, `max_err_frozen = 0.0` (`200` pts incl. `s=0.80003`) |
| **`G1`** | `backrub_rigid_invariants_exact` | **PASS** | hinge `0.0`, bond dist `1.33e-15 Å`, angle cos `7.22e-16`, roundtrip `8.88e-16 Å` |
| **`G1`** | `packer_se3_and_geodesic_refl_exact` | **PASS** | `SE(3)` coord err `1.99e-13 Å` (`chi` exact match), `U162` $z$-refl `0.0` |
| **`G1`** | `zero_surface_overforgiveness_verified` | **PASS** | `born_occl(b=0)=0.0`, `born_cap_hb(b=0)=0.0` vs. Stage B.1 `-4.440 kcal/mol` |
| **`G2`** *(non-blind)* | `oracle_3k_clash_wall_gt_5x_crystal` | **PASS** | Median `ORACLE_3k / CRYSTAL` raw Pauli clash `50.72×` (`2818.9` vs `280.8`) |
| **`G2`** *(non-blind)* | `stageB1_rmsd_rescued_vs_clash3k_and_b1` | **FAIL** | vs `clash_3k`: `8/10` (`p=0.0098`, target `>=9/10`); vs `b1`: `8/10` (`p=0.0293`); `E_occ` lower `10/10` (`-37.69 kcal/mol`, `p=0.000977`) |
| **`G2`** *(non-blind)* | `stageB1_born_occl_beats_lin_comp_9of10` | **PASS** | `9/10` (`+0.1621 Å`, `p=0.00586`) |
| **`G3a`** *(blind)* | `born_occl_cont_beats_clash_3k_9of10` | **FAIL** | `5/10` (`+0.0490 Å`, `p=0.408`); SASA fidelity `r = 0.9334` (`>=0.90`) |
| **`G3a`** *(blind)* | `born_occl_cont_beats_b1_uncapped_8of10` | **FAIL** | RMSD `3/10` (`-0.0393 Å`, `p=0.642`); `E_occ` lower `10/10` (`-35.20 kcal/mol`, `p=0.000977`) |
| **`G3a`** *(blind)* | `born_occl_cont_beats_lin_comp_cont_9of10` | **FAIL** | `8/10` (`+0.0874 Å`, `p=0.0664`, target `>=9/10, p<=0.01`) |
| **`G3b`** *(blind)* | `born_occl_cont_beats_born_unc_cont_8of10` | **PASS** | RMSD `9/10` (`+0.0951 Å`, `p=0.00195`); buried polar `I_val` `10/10` (`p=0.000977`) |
| **`G3b`** *(blind)* | `buried_polar_and_ionic_rescued_vs_clash_cont_9of10` | **PASS** | Buried polar `I_val` `10/10` (`p=0.000977`); pooled buried ionic lift `+266.2%` |
| **`G3b`** *(blind)* | `living_gt_frozen_common_ruler_8of10` | **FAIL** | Single-factor `sum_h` diff `+0.304`, `5/10` (`2` exact ties, `p=0.211`) |
| **`G3c`** *(blind)* | `crystal_buried_gt_exposed_9of10` | **PASS** | `10/10` (`0.3010` vs `0.0192`, `p=0.000977`) |
| **`G3c`** *(blind)* | `crystal_pure_donors_gt_same_pol_9of10` | **PASS** | `10/10` (`0.3294` vs `0.0266`, `p=0.000977`) |
| **`G3c`** *(blind)* | `crystal_pure_acceptors_gt_same_pol_9of10` | **PASS** | `10/10` (`0.2703` vs `0.0489`, `p=0.000977`) |
| **`G4`** *(blind)* | `native_bb_stable_drift_lt_020A` | **PASS** | Mean CA drift `0.1265 Å` (`max = 0.1455 Å`, `10/10 < 0.25 Å`) |
| **`G4`** *(blind)* | `perturbed_bb_ca_recovered_9of10` | **PASS** | `10/10` recovered (`0.4293 → 0.3435 Å`, `-19.72%`, `p=0.000977`) |
| **`G4`** *(blind)* | `living_backrub_beats_clash_only_8of10` | **PASS** | `10/10` vs `clash_only` (`+0.0155 Å`, `p=0.000977`) & `9/10` vs `clash_soft` (`+0.0143 Å`, `p=0.00488`) |
| **`G5`** | Formal proof + clean lock + replay + checker | **PASS** | `36/36` Lean theorems, bit-exact replay, `CHECK PASS (max_err=0.000e+00)` |

---

### 3. Strictly Blind 10-PDB Packing Ladder (`Block 3`: `pdb_stageB2_blind10_xray_v1`)

Oracle rigid-$3^k$ baseline: mean crystal RMSD `0.8327 Å`, median `ORACLE_3k / CRYSTAL` Pauli clash ratio `9.20×` (range `1.6×` on `2PNE` to `182.6×` on `5ILU`).

| Packing Arm | Mode / Tables | RMSD All (Å) | RMSD Polar (Å) | SASA `r` | Bur. Polar `I_val` (`n`) | Bur. Ionic `I_val` (`n`) | Common Living `sum_h` | Analytical `E_born_occl` (kcal/mol) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `clash_3k` | rigid / — | 2.1888 | 2.9403 | 0.9324 | 0.1004 (314) | 0.0802 (141) | 58.81 | -68.34 |
| `b1_uncapped_3k` | rigid / living | 2.1005 | 2.7704 | 0.9339 | 0.2653 (386) | 0.2698 (187) | 70.04 | -89.37 |
| `clash_cont` | cont / — | 2.2045 | 2.9344 | 0.9321 | 0.1143 (280) | 0.1049 (119) | 57.96 | -74.65 |
| `clash_soft_cont` | cont / — | 2.1774 | 2.9082 | 0.9319 | 0.1144 (289) | 0.1118 (123) | 58.32 | -73.92 |
| `np_only_cont_liv` | cont / living | 2.2085 | 3.0311 | 0.9279 | 0.1244 (402) | 0.1120 (208) | 60.35 | -68.85 |
| `born_unc_cont_liv` | cont / living | 2.2349 | 3.0760 | 0.9255 | 0.1173 (264) | 0.0919 (82) | 57.80 | -111.50 |
| `born_occl_cont_same_pol_ctrl` | cont / `pure_same` | 2.2265 | 3.0598 | 0.9268 | 0.0912 (278) | 0.0679 (101) | 56.78 | -99.85 |
| `lin_comp_cont_liv` | cont / living | 2.2271 | 3.1288 | 0.9172 | 0.3890 (217) | 0.4673 (77) | 65.79 | -112.05 |
| `born_cap_cont_liv` | cont / living | 2.1788 | 3.0381 | 0.9304 | 0.2642 (321) | 0.2954 (139) | 66.16 | -118.50 |
| **`born_occl_cont_liv`** *(primary)* | **cont / liv+liv** | **2.1397** | **2.9159** | **0.9334** | **0.3149 (300)** | **0.3842 (120)** | **66.83** | **-124.57** |
| `born_occl_cont_frz_clr_liv_tab` | cont / frz+liv | 2.1517 | 2.9532 | 0.9338 | 0.3049 (303) | 0.3720 (121) | 66.53 | -124.46 |
| `born_occl_cont_frz` *(2-factor)* | cont / frz+frz | 2.1948 | 3.0272 | 0.9298 | 0.2936 (371) | 0.3447 (169) | 68.00 | -122.62 |

#### Pre-Committed Causal Attribution — Blind Side-Chain Packing (`Block 3`)
1. **Directional `CliffordCLR` H-bond relief inside full-energy Gauss-Born packing — ESTABLISHED:** `born_occl_cont_liv` beat **both** `born_unc_cont_liv` (`9/10`, `+0.0951 Å`, `p = 0.00195`; buried polar `10/10`, common-site `n = 230`: `0.2861` vs `0.1250`, common ionic `n = 69`: `0.3603` vs `0.0952`) **and** wrong-chemistry `born_occl_cont_same_pol_ctrl` (`10/10`, `+0.0867 Å`, `p = 0.000977`).
2. **Buried polar & ionic chemistry rescue — ESTABLISHED:** `born_occl_cont_liv` beat `clash_cont` on `10/10` (`p = 0.000977`, ionic lift `+266.2%`, common polar `n = 213`: `0.3211` vs `0.1289`, common ionic `n = 78`: `0.3944` vs `0.1111`) and beat `clash_soft_cont` on `10/10` (`p = 0.000977`, ionic lift `+243.6%`, common polar `n = 220`: `0.3215` vs `0.1242`, common ionic `n = 80`: `0.3912` vs `0.1115`).
3. **Overall crystal RMSD vs. steric/nonpolar/rigid baselines — NOT ESTABLISHED:** `born_occl_cont_liv` achieved `5/10` vs `clash_3k` (`p = 0.408`), `5/10` vs `clash_cont` (`p = 0.260`), `5/10` vs `clash_soft_cont` (`p = 0.372`), `5/10` vs `np_only_cont_liv` (`p = 0.233`), `3/10` vs `b1_uncapped_3k` (`p = 0.642`), and `8/10` vs `lin_comp_cont_liv` (`p = 0.0664`). On non-blind Block 2, `born_occl_cont_liv` (`2.0374 Å`) scored `8/10` vs `clash_3k` (`p = 0.0098`), `8/10` vs `b1_uncapped_3k` (`p = 0.0293`), `9/10` vs `lin_comp_cont_liv` (`p = 0.00586`), `9/10` vs `born_unc_cont_liv` (`p = 0.00195`), `9/10` vs `born_occl_cont_same_pol_ctrl` (`p = 0.00293`), `8/10` vs `clash_cont` (`p = 0.252`), `6/10` vs `clash_soft_cont` (`p = 0.249`), and `4/10` vs `np_only_cont_liv` (`p = 0.832`).
4. **Single-factor Living (`dK/dt ≠ 0`) vs. Frozen (`dK/dt = 0`) packing — NULL ON ACCURACY (CONVERGENCE DIFFERENCE SCOPED TO BLOCK 2 SEARCH & NATIVE BLOCK 4):** Against single-factor `born_occl_cont_frz_clr_liv_tab`, living had `sum_h` diff `+0.304` (`5/10`, `2` ties, `p = 0.211`) and RMSD diff `+0.0119 Å` (`7/10`, `p = 0.121`), while both living and frozen converged `< 1e-11` across all blind Block 3 runs (frozen search non-convergence `0.1078` occurred only in non-blind Block 2). Against the two-factor whole-frozen model `born_occl_cont_frz` (which combines frozen `dK/dt = 0` CLR with frozen `sigma_np` approximately `2.7×` higher on average and buried `371` polar atoms vs. `300`), living had lower mean RMSD (`2.1397` vs `2.1948 Å`, `5/10`, `p = 0.120`) and lower `sum_h` (`66.83` vs `68.00`, `3/10`, `p = 0.953`).

#### Per-PDB Blind Packing RMSD (Å) (`Block 3`)

| PDB | `ORACLE_3k` (Clash ×) | `clash_3k` | `b1_unc_3k` | `clash_cont` | `clash_soft` | `np_only` | `born_unc` | `same_pol` | `lin_comp` | **`born_occl_liv`** | `frz_sf` | `frz_full` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1lwb` | 0.86 (9.0×) | 2.266 | 2.152 | 2.347 | 2.186 | 2.077 | 2.338 | 2.279 | 1.872 | **2.096** | 2.099 | 2.054 |
| `1y0m` | 0.82 (68.1×) | 2.936 | 2.613 | 2.566 | 2.585 | 2.571 | 2.125 | 2.041 | 2.033 | **1.907** | 1.907 | 2.239 |
| `1zvg` | 0.88 (2.4×) | 2.191 | 2.152 | 2.550 | 2.540 | 2.275 | 2.466 | 2.519 | 2.580 | **2.435** | 2.441 | 2.382 |
| `2cg7` | 0.80 (2.4×) | 2.348 | 2.279 | 2.558 | 2.539 | 2.613 | 2.564 | 2.591 | 2.584 | **2.568** | 2.633 | 2.621 |
| `2frg` | 0.91 (6.3×) | 1.972 | 1.941 | 1.906 | 1.898 | 2.023 | 2.142 | 2.192 | 2.172 | **2.033** | 1.986 | 2.085 |
| `2pne` | 0.64 (1.6×) | 1.548 | 1.226 | 1.544 | 1.485 | 1.790 | 1.685 | 1.665 | 1.748 | **1.592** | 1.592 | 1.773 |
| `3s0a` | 0.77 (9.4×) | 1.967 | 2.021 | 1.871 | 1.870 | 1.731 | 1.888 | 1.887 | 2.094 | **1.817** | 1.852 | 1.800 |
| `5ilu` | 0.95 (182.6×) | 2.360 | 2.330 | 2.291 | 2.290 | 2.424 | 2.377 | 2.349 | 2.382 | **2.349** | 2.368 | 2.274 |
| `6dga` | 0.87 (95.0×) | 2.114 | 1.977 | 2.080 | 2.114 | 2.089 | 2.137 | 2.118 | 2.334 | **2.027** | 2.036 | 2.198 |
| `6elm` | 0.83 (79.3×) | 2.185 | 2.314 | 2.332 | 2.267 | 2.493 | 2.627 | 2.625 | 2.473 | **2.572** | 2.602 | 2.522 |

---

### 4. Strictly Blind Gentle Local `SO(3)` Backrub Backbone Adjustment (`Block 4`, `G4 = PASS`)

Initial perturbed state (`seed = 5101 + p_idx`, `sigma = 12°`): mean CA RMSD `0.4293 Å`, hinge `N–CA–C` angle strain mean `4.99°` / max `22.80°`.

| Backrub Arm | Native Mean / Max CA Drift (Å) | Native SC RMSD Before → After (Å) | Native Hinge Strain Mean / Max (°) | Perturbed Final CA RMSD (Å) | Perturbed CA Reduction (%) | Perturbed Wins (p) | Perturbed SC Improve (Å, Wins) | Perturbed Hinge Strain Mean / Max (°) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `clash_only` | 0.1564 / 0.1722 | 2.1397 → 2.1809 | 1.95 / 7.79 | 0.3591 | 16.13% | 10/10 (0.000977) | +0.0184 (9/10) | 4.12 / 17.15 |
| `clash_soft` | 0.1610 / 0.1798 | 2.1397 → 2.1729 | 2.04 / 8.18 | 0.3578 | 16.43% | 10/10 (0.000977) | +0.0299 (7/10) | 4.11 / 19.04 |
| `bb_hb_only` | 0.1435 / 0.1636 | 2.1397 → 2.1685 | 1.78 / 7.90 | 0.3461 | 19.17% | 10/10 (0.000977) | +0.0376 (8/10) | 3.95 / 17.11 |
| **`living_born_occl`** | **0.1265 / 0.1455** | **2.1397 → 2.1642** | **1.56 / 7.76** | **0.3435** | **19.72%** | **10/10 (0.000977)** | **+0.0464 (9/10)** | **4.01 / 16.62** |
| `frozen_clr_liv_tab` | 0.1288 / 0.1509 | 2.1517 → 2.1683 | 1.61 / 7.88 | 0.3438 | 19.65% | 10/10 (0.000977) | +0.0450 (9/10) | 3.99 / 16.62 |
| `frozen_born_occl` | 0.1145 / 0.1328 | 2.1948 → 2.1980 | 1.36 / 7.67 | 0.3474 | 18.85% | 10/10 (0.000977) | +0.0431 (9/10) | 4.03 / 16.26 |

*Note on native-backbone side-chain RMSD:* Starting from exact crystal backbones (`mean initial_sc_rmsd_living = 2.1397 Å`), `living_born_occl` Backrub stayed tightly locked (`0.1265 Å` CA drift) while nudging packed side-chain RMSD slightly upward by `+0.0245 Å` (`1/10` improved, `mean_sc_improve = -0.0245 Å`); the other five arms showed the same small upward drift (`+0.0032` to `+0.0412 Å`, listed above).

#### Pre-Committed Causal Attribution — Blind Perturbed Backbone Recovery (`Block 4`)
- `living_born_occl` vs. `clash_only`: **`10/10` (`+0.0155 Å`, `p = 0.000977`)** — **ESTABLISHED** beyond unsoftened sterics.
- `living_born_occl` vs. `clash_soft`: **`9/10` (`+0.0143 Å`, `p = 0.00488`)** — **ESTABLISHED** beyond directional H-bond steric softening.
- `living_born_occl` vs. `bb_hb_only`: **`7/10` (`+0.0026 Å`, `p = 0.168`)** — **NOT ESTABLISHED** beyond backbone H-bonds alone; per [`protocol.md`](./protocol.md) §3, beyond-steric backbone recovery is attributed primarily to the coupled `CliffordCLR` backbone–backbone H-bond network (`-16.43% → -19.17%`), with side-chain transfer adding a non-significant `7/10` trend.
- `living_born_occl` vs. `frozen_clr_liv_tab`: **`4/10` (`+0.00024 Å`, `p = 0.412`)** (vs. two-factor `frozen_born_occl`: `7/10`, `+0.00387 Å`, `p = 0.111`) — **NOT ESTABLISHED** as a living `dK/dt ≠ 0` vs. single-factor frozen `dK/dt = 0` recovery-accuracy separation. Every perturbed Block 4 frozen run converged `< 1e-11` (max `9.993e-12`); the lone Block 4 frozen residual exceedance (`0.07376`) occurred on native crystal `3s0a` (`frozen_clr_liv_tab`), whereas living converged `< 1e-11` across all native and perturbed sweeps.

#### Per-PDB Blind Perturbed CA RMSD (Å) (`Block 4`)

| PDB | Native Drift (`living`) | Initial Perturbed | `clash_only` | `clash_soft` | `bb_hb_only` | **`living_born_occl`** | `frozen_clr_liv_tab` | `frozen_born_occl` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `1lwb` | 0.146 | 0.532 | 0.429 | 0.417 | 0.410 | **0.404** | 0.403 | 0.407 |
| `1y0m` | 0.123 | 0.406 | 0.329 | 0.349 | 0.309 | **0.323** | 0.320 | 0.337 |
| `1zvg` | 0.143 | 0.418 | 0.333 | 0.342 | 0.332 | **0.325** | 0.325 | 0.348 |
| `2cg7` | 0.110 | 0.394 | 0.338 | 0.332 | 0.330 | **0.318** | 0.317 | 0.318 |
| `2frg` | 0.120 | 0.374 | 0.315 | 0.319 | 0.296 | **0.302** | 0.309 | 0.297 |
| `2pne` | 0.122 | 0.360 | 0.320 | 0.290 | 0.306 | **0.304** | 0.300 | 0.300 |
| `3s0a` | 0.119 | 0.519 | 0.412 | 0.404 | 0.399 | **0.393** | 0.391 | 0.397 |
| `5ilu` | 0.131 | 0.427 | 0.370 | 0.368 | 0.350 | **0.355** | 0.356 | 0.351 |
| `6dga` | 0.123 | 0.428 | 0.363 | 0.383 | 0.366 | **0.356** | 0.358 | 0.360 |
| `6elm` | 0.128 | 0.435 | 0.381 | 0.374 | 0.364 | **0.356** | 0.359 | 0.359 |

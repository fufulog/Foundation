---
doc_id: foundation-covalent-force-balanced-living-packing-results-001
version: 1.0.0
last_updated: 2026-12-29
status: sealed
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-covalent-force-balanced-living-packing-protocol-001
    relationship: implements
  - doc_id: foundation-full-energy-continuous-packing-backrub-results-001
    relationship: extends
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [CliffordCLR, Gauss-Born, convex-dual, disulfide, sp3-torsion, local-patch, interface-coulomb, two-water-release, living-lattice, stageB3, blind-xray]
last_sync: 2026-12-29
sync_notes: Sealed Stage B.3 blind confirmatory results (genuinely mixed outcome; bit-exact dual replay and zero-error standalone checker pass).
---

# Rung 31 Stage B.3 — Covalent, Reciprocal, Water-Release & Maxwell-Screened Living Side-Chain Packing

## Plain-English Summary

**What were we testing?**
In our earlier packing test, a smooth continuous search improved clash relief and local backbone recovery, yet the full self-adjusting physics model still trailed a simpler rigid baseline on side-chain accuracy and its frozen control suffered an annoying back-and-forth solver oscillation. Here we followed a strict proof-before-testing workflow: we wrote and machine-checked the underlying mathematical laws up front, verified the full model on the already-opened earlier proteins, and then locked everything down for a brand-new strictly blind test on freshly chosen high-resolution crystal structures. Our hypothesis was that bringing together a cleanly convergent network solver, a backbone-only sulfur-bridge bond switch, bond-rotation barriers, reciprocal backbone relief, simpler linear burial for non-bonding atoms, water-edge electric screening, and a water-release reward for internal bridges would push blind side-chain accuracy decisively past all prior baselines, with each added physical law contributing a clear blind improvement of its own.

**Did it pass, fail, or come back mixed?**
The blind experiment came back **genuinely mixed**. Every mathematical proof check, the isolated off-panel physics checks, the non-blind regression check, the exact replay verification, and the full suite of blind crystal-specificity, solver-convergence, and scrambled-sequence recognition gates passed cleanly. Inside the blind packing matrix itself, the sulfur-bridge switch and the wrong-chemistry control also passed decisively. However, the primary accuracy family against prior baselines failed to clear statistical significance, and most of the newly added individual packing terms did not beat their isolated ablations on the unseen crystals — in fact, switching non-bonding atoms to simple linear burial and testing against the bundled frozen control reversed direction completely compared to what we had seen on the earlier development proteins.

**Mechanically, why did it behave that way?**
The blind controls cleanly separate what clearly held up from directional observations and blind reversals:

- **What the blind controls clearly established:**
  - *Observed solver convergence across every test:* Replacing damped iteration with bounded numerical coordinate minimization (whose mathematical formulation has a proved unique optimum) eliminated the oscillation that had broken the earlier frozen control, converging tightly across every blind packing run, crystal check, and sequence-threading test.
  - *Dedicated sulfur-bridge chemistry:* Turning on the dedicated sulfur-bridge bond — guided purely by backbone geometry with no crystal-header peeking — pulled paired sulfur-bearing side chains sharply into position, slashing their position error roughly in half compared to leaving sulfur atoms on the ordinary repulsive wall.
  - *Real complementary bonding and leak-free sequence recognition:* Real donor-to-acceptor chemistry decisively outperformed the deliberately wrong-chemistry control on both side-chain placement and bridge-network satisfaction. Likewise, starting strictly from bare stripped backbones with no crystal side-chain information leaked, native sequences beat the shuffled sequence average on every blind protein and beat every individual shuffled draw across most of the panel.
- **Directional observation (not statistically established on placement):**
  - *Isolated self-adjusting versus frozen network dynamics:* When the water-response tables and bond-release scales were held identical and only the self-adjusting network dynamics were swapped for a frozen network, the self-adjusting network leaned slightly ahead on overall and water-loving side-chain placement without clearing statistical significance, while showing a modest unadjusted gain on bridge-network satisfaction — consistent with our mathematical result showing that both responses meet with matching slopes at saturation.
- **What reversed on unseen crystals — and plausible, still-untested explanations:**
  - *Linear burial on non-bonding atoms hurt rather than helped:* Reverting non-bonding atoms back to the earlier curved screening law lowered the blind panel's average packing error — improving overall placement across most unseen proteins, with lower panel averages on both water-avoiding residue types and water-loving side-chain atoms (improving water-loving atoms on most proteins and water-avoiding residue types on roughly half). A plausible — though not yet prospectively tested — explanation suggested by inspecting the underlying water-response tables is that applying simple linear burial to every non-bonding atom accidentally hit carbons and sulfurs sitting right next to charged or water-loving groups with a steep uncompensated burial penalty, whereas the curved screening law kept that penalty very small during partial burial.
  - *The bundled frozen package achieved the lowest blind error overall:* Unlike the earlier development panel, the full frozen package — which changes network dynamics, water-repulsion tables, and the water-release reward all at once — beat the full self-adjusting model on most blind proteins. Because our isolated dynamics control did not show frozen network dynamics beating the self-adjusting network when tables were held equal, it is a plausible — though still untested — hypothesis that the bundled frozen package's advantage comes from the stronger water-repulsion or bond-release scales inside the frozen tables rather than frozen network dynamics themselves; isolating which bundled scale drives that gain remains a future experiment.
  - *Abrupt-cutoff water-edge electrostatics slightly degraded blind packing:* Removing the electric term improved overall placement on a slight majority of blind folds. As an untested working hypothesis, either the abrupt distance cutoff or applying a uniform water-edge screening strength to fully exposed surface charges may be distorting exposed side-chain orientations.

**What does this tell us to try next?**
We keep every sealed blind number exactly as observed and avoid tuning on this panel. The path forward is clear: carry over the components that proved themselves blind — the convergent coordinate-minimization network solver, the backbone-only sulfur-bridge switch, and the leak-free repacked sequence-threading benchmark — and design a fresh blind follow-up stage to test the specific hypotheses exposed here: protecting carbons sitting next to water-loving groups from spurious linear burial taxes, smoothing and solvent-adapting the electric screening term, and independently testing whether the self-adjusting model's water-repulsion scale or bond-release scale is under-weighted relative to the steric repulsive wall.

---

## Technical Details & Receipts

### Overall Verdict & Provenance

- **Overall Confirmatory Verdict:** **GENUINELY MIXED** (`G1 = PASS`, `G2 = PASS`, `G3a = FAIL [1/4]`, `G3b = FAIL [1/5]`, `G3c = PASS [5/5]`, `G3 = FAIL`, `G4 = PASS`).
- **Locked Pre-Run Git Commit:** `53a7878019a2a2276ce07689089a218f83c00d01` (`git.dirty = false`, branch `exp/rung31-multiscale-protein-folding`).
- **Pre-Run Bundle SHA-256:** `3331baa529f3fb33b18ea22884c612fe0a00b1017c64cd4aeaa00f6f460a2146`.
- **Lean 4 Proof Receipt:** [CovalentForceBalancedLivingPacking.lean](../../../Tools/CovalentForceBalancedLivingPacking.lean) (`55` theorems + `6` lemmas compiled cleanly with `-DwarningAsError=true`; `44` declarations audited via `#print axioms` in [axioms.txt](./axioms.txt), `0 sorryAx`, strictly `[propext, Classical.choice, Quot.sound]`).
- **Bit-Exact Sequential Dual Replay:** Raw scratch directories `stageb3_run1` (`5763.7s`) vs. `stageb3_run2` (`2372.2s`) verified `diff -qr` exit `0` (`DIFF_ZERO_OK`); the published audit directory `docs/audits/covalent-force-balanced-living-packing/` holds the exact `run1` JSONs and `.sha256` sidecars alongside `protocol.md`, `axioms.txt`, and this `README.md`.
- **Zero-Repo-Import Standalone Checker:** Run under `pyenv Python 3.11.2`: `python3 Tools/check_covalent_force_balanced_living_packing.py --out-dir docs/audits/covalent-force-balanced-living-packing --compare-dir <stageb3_run2>` → **`CHECK PASS (max_err=0.000e+00, 0 errors)`**.
- **Blind Panel:** `pdb_stageB3_blind10_xray_v1` (`10` unseen `1.21–1.33 Å` monomeric X-ray folds: `2qt4`, `3a7l`, `4b50`, `4pqd`, `6tg6`, `6ufw`, `7chr`, `8gc6`, `8jn0`, `9dw2`; `1,129` residues / `1,033` non-GLY; strictly disjoint from all `67` prior PDBs including Phase 5, max cross-panel `difflib = 0.3299`, max intra-panel `0.3096`).

---

### Gate Summary (`G1–G4`)

| Gate | Scope | Outcome | Key Quantitative Summary |
|---|---|---|---|
| **`G1`** | Off-panel isolated physics, convex dual `Ψ(u)`, disulfide `SE(3)` | **PASS (5/5)** | Max stiff KKT residual `3.96e-13`; all 4 `Ψ(u)` traces monotone within the preregistered `1e-12` tolerance (`max_up = 2.50e-16 <= 1e-12`, all `psi_drop < 0`); `2·ΔF_surf^liv = 1.720825` vs. `2·ΔF_surf^frz = 4.259451 kcal/mol` (`2.4752×`); `PHE CD1` Born slope `+13.330 kcal/mol`; Maxwell images err `0.0`; non-vacuous SS (`n=1`) preserved under `SE(3)` (`max_err = 1.32e-14 Å`) |
| **`G2`** | **Explicitly Non-Blind** Stage B.2 regression (`pdb_stageB2_blind10_xray_v1`) | **PASS (1/1)** | `b3_full_liv` `All(nm) = 1.9792 Å`, `All(sy) = 1.8234 Å` (`-0.1605 Å` vs. sealed B.2 `2.1397 Å`, `-0.2095 Å` vs. sealed `clash_3k` `2.1888 Å`, `-0.1212 Å` vs. sealed B.1 `2.1005 Å`; `max_fp = 1.84e-13`) |
| **`G3a`** | **Strictly Blind** primary family (`4` tests, Holm–Bonferroni `α = 0.05`) | **FAIL (1/4)** | Passed wrong-chemistry `b3_same_pol_ctrl` (`-0.1711 Å`, `9/10`, `p_holm = 0.0352`, `sum_h +21.73`, `10/10`, `p = 0.000977`); missed Holm significance vs. `clash_3k` (`-0.1267 Å`, `7/10`, `p_raw = 0.0654`, `p_holm = 0.1963`), `b2_born_occl_liv` (`-0.0258 Å`, `5/10`, `p_holm = 0.5039`), `b1_uncapped_3k` (`-0.0161 Å`, `5/10`, `p_holm = 0.5039`) |
| **`G3b`** | **Strictly Blind** mechanistic ablations (`5` checks) | **FAIL (1/5)** | Passed `LP096` disulfide switch (`1.3167 → 0.7056 Å`, **`-46.41%`**, `SG–SG 4.489 → 2.362 Å`); missed `two_water_release` (`-0.0042 Å`, `4/10`, `p = 0.4473`, though `sum_h +8.72`, `10/10`, `p = 0.000977`), `coulomb` (`+0.0272 Å`, `4/10`, `p = 0.8477`), `local_patch_nonpolar` (`+0.0698 Å`, `3/10`, `p = 0.9453`), `living_vs_frozen_full_polar` (`+0.0532 Å`, `4/10`, `p = 0.7480`) |
| **`G3c`** | **Strictly Blind** crystal specificity, leak-free repacked threading & dual convergence | **PASS (5/5)** | Buried > exposed `10/10` (`p = 0.000977`); pure donors > same-pol `10/10` (`p = 0.000977`); pure acceptors > same-pol `10/10` (`p = 0.000977`); 100% leak-free backbone-repacked F1 threading `10/10` beat shuffle mean (`p = 0.000977`, `8/10` strict wins, `mean Z = -2.60`); universal convex-dual `max_fp = 2.33e-13 < 1e-11` |
| **`G4`** | Lean 4 receipt, clean Git lock, bit-exact dual replay & standalone checker | **PASS** | `44` `#print axioms`-audited Lean declarations (`0 sorryAx`), clean `HEAD 53a787801`, raw replay `diff -qr` exit `0`, standalone checker `CHECK PASS (max_err=0.000e+00, 0 errors)` |

---

### Block 3 — Complete 11-Arm Strictly Blind Summary (`pdb_stageB3_blind10_xray_v1`)

All named and symmetry-aware RMSDs evaluate identical atom populations (`n_all`, `n_polar`, `n_apolar`).

| Arm | All(nm) Å | All(sy) Å | Apol(nm) Å | Apol(sy) Å | Pol(nm) Å | Pol(sy) Å | SS_bb Å (`n=36` atoms / `9` pairs) | SS_cry Å (`n=40` atoms / `10` pairs) | Mean `d_SG` (bb) Å | `sum_h` (Liv ruler) | Max Search FP |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `clash_3k` | `2.0615` | `1.8910` | `1.8160` | `1.2643` | `2.8407` | `2.7488` | `1.359` | `1.445` | `4.31` | `70.85` | `0.00e+00` |
| `b1_uncapped_3k` | `1.9509` | `1.7679` | `1.6383` | `1.0548` | `2.7132` | `2.6151` | `1.359` | `1.445` | `4.31` | `88.61` | `0.00e+00` |
| `b2_born_occl_liv` | `1.9606` | `1.8063` | `1.5931` | `1.1270` | `2.7905` | `2.7025` | `1.257` | `1.309` | `4.34` | `79.60` | `1.00e-11` |
| **`b3_full_liv` (primary)** | **`1.9348`** | **`1.7325`** | `1.7519` | `1.1449` | `2.6884` | `2.5557` | **`0.706`** | **`0.906`** | **`2.36`** | `91.53` | `1.87e-13` |
| `b3_frz_clr_liv_tab` (1-factor frz) | `1.9449` | `1.7447` | `1.7516` | `1.1363` | `2.7060` | `2.5771` | `0.706` | `0.906` | `2.36` | `90.71` | `2.03e-13` |
| `b3_frz_full` (3-factor frz pkg) | `1.8279` | `1.6179` | `1.6600` | `1.0062` | `2.6352` | `2.5195` | `0.705` | `0.906` | `2.35` | `95.79` | `2.04e-13` |
| `b3_same_pol_ctrl` (wrong-chem) | `2.1059` | `1.9320` | `1.6618` | `1.0356` | `2.9901` | `2.8994` | `0.706` | `0.907` | `2.36` | `69.80` | `5.05e-14` |
| `b3_no_coul` | `1.9076` | `1.7095` | `1.6868` | `1.0588` | `2.6473` | `2.5315` | `0.706` | `0.906` | `2.36` | `90.72` | `1.92e-13` |
| `b3_no_2dF` | `1.9390` | `1.7371` | `1.7015` | `1.0610` | `2.7130` | `2.5884` | `0.705` | `0.906` | `2.35` | `82.81` | `2.33e-13` |
| `b3_born_nonpol` | `1.8650` | `1.6617` | `1.6377` | `1.0091` | `2.6041` | `2.4803` | `0.706` | `0.906` | `2.36` | `90.53` | `1.87e-13` |
| `b3_no_ss` (pure SS switch off) | `1.9548` | `1.7544` | `1.7656` | `1.1610` | `2.7209` | `2.5920` | `1.317` | `1.391` | `4.49` | `91.04` | `1.87e-13` |

---

### Detailed Paired Inferential Tests (`2^10 = 1,024` Exact Protein-Blocked Sign Flips)

| Family / Test | Metric | `b3_full_liv` − Opponent | Wins | `p_raw` | `p_holm` | Gate Result |
|---|---|---:|---:|---:|---:|---|
| `G3a.1` vs. `clash_3k` | `rmsd_all_named` | `-0.1267 Å` | `7/10` | `0.065430` | `0.196289` | FAIL |
| `G3a.2` vs. `b2_born_occl_liv` | `rmsd_all_named` | `-0.0258 Å` | `5/10` | `0.251953` | `0.503906` | FAIL |
| `G3a.3` vs. `b3_same_pol_ctrl` | `rmsd_all_named` | `-0.1711 Å` | `9/10` | `0.008789` | `0.035156` | **PASS** |
| `G3a.3` aux vs. `b3_same_pol_ctrl` | `sum_h_living_ruler` | `+21.7267` | `10/10` | `0.000977` | — | **PASS** |
| `G3a.4` vs. `b1_uncapped_3k` | `rmsd_all_named` | `-0.0161 Å` | `5/10` | `0.425781` | `0.503906` | FAIL |
| `G3b.1` vs. `b3_no_coul` | `rmsd_all_named` | `+0.0272 Å` | `4/10` | `0.847656` | `1.000000` | FAIL |
| `G3b.2` vs. `b3_no_2dF` | `rmsd_all_named` | `-0.0042 Å` | `4/10` | `0.447266` | `1.000000` | FAIL |
| `G3b.2` aux vs. `b3_no_2dF` | `sum_h_living_ruler` | `+8.7189` | `10/10` | `0.000977` | — | (aux met) |
| `G3b.3` vs. `b3_born_nonpol` | `rmsd_all_named` | `+0.0698 Å` | `3/10` | `0.945312` | `1.000000` | FAIL |
| `G3b.4` vs. `b3_no_ss` | `pooled_ss_bb_rmsd` | `0.7056` vs. `1.3167 Å` (`-46.41%`) | — | — | — | **PASS** |
| `G3b.5` vs. `b3_frz_full` (3-factor) | `rmsd_polar_named` | `+0.0532 Å` | `4/10` | `0.748047` | `1.000000` | FAIL |
| *Supp.* vs. `b3_frz_full` (3-factor) | `rmsd_all_named` | `+0.1069 Å` | `3/10` | `0.960938` | — | (reported) |
| *Supp.* vs. `b3_frz_clr_liv_tab` (1-factor) | `rmsd_all_named` | `-0.0101 Å` | `6/10` | `0.201172` | — | (reported) |
| *Supp.* vs. `b3_frz_clr_liv_tab` (1-factor) | `rmsd_polar_named` | `-0.0175 Å` | `6/10` | `0.277344` | — | (reported) |
| *Supp.* vs. `b3_frz_clr_liv_tab` (1-factor) | `sum_h_living_ruler` | `+0.8174` | `7/10` | `0.043945` | — | (reported) |

*Preregistered Lean Theorem `1B` tangency disclosure (protocol §3):* Holding the `sigma_np`/`sigma_el` tables and `2·ΔF_surf^liv` fixed (`b3_full_liv` vs. `b3_frz_clr_liv_tab`), Lean Theorem `1B` proves exact envelope-theorem tangency (`V'_liv(c_0) = V'_frz(c_0)`) and matching left derivatives of `[0, 1]`-clipped responses at saturation `s = 1`; consistent with this theorem, the blind single-factor living-vs-frozen RMSD differences (`-0.0101 Å` all-atom, `p = 0.2012`; `-0.0175 Å` polar, `p = 0.2773`) are small directional differences rather than statistically significant separations, while common-ruler `sum_h` shows a modest unadjusted edge (`+0.8174`, `7/10`, `p_raw = 0.0439`).

*Per-protein win counts for `b3_born_nonpol` vs. `b3_full_liv`:* `b3_born_nonpol` lowered `rmsd_all_named` on `7/10` blind folds (`1.8650` vs. `1.9348 Å`), `rmsd_polar_named` on `8/10` (`2.6041` vs. `2.6884 Å`), `rmsd_apolar_named` (apolar residue types `{VAL, ILE, LEU, PHE, MET, CYS, PRO}`, distinct from experimentally buried-core residues) on `5/10` (`1.6377` vs. `1.7519 Å`), and both `rmsd_apolar_named` and `rmsd_polar_named` simultaneously on `4/10`.

---

### Per-PDB Blind Breakdown (`rmsd_all_named` Å, Disulfide Pairs, & Repacked Threading `Z`)

| PDB | `clash_3k` | `b1_3k` | `b2_liv` | `b3_full_liv` | `frz_1fac` | `frz_full` | `same_pol` | `no_coul` | `no_2dF` | `born_np` | `no_ss` | SS (bb/cry) | Threading `Z` (Strict Win) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|---:|
| `2qt4` | `1.9603` | `1.3592` | `1.7800` | `1.7892` | `1.7606` | `1.5201` | `2.0400` | `1.7890` | `1.8119` | `1.7761` | `1.9791` | `5/5` | `-1.48` (No) |
| `3a7l` | `1.9340` | `1.8116` | `1.8484` | `1.6803` | `1.7679` | `1.7565` | `1.9873` | `1.6814` | `1.6802` | `1.8246` | `1.6803` | `0/0` | `-3.24` (Yes) |
| `4b50` | `1.9739` | `1.7763` | `2.1163` | `2.0090` | `2.0028` | `1.9414` | `2.3051` | `1.9340` | `2.1718` | `2.0181` | `2.0095` | `1/1` | `-2.29` (Yes) |
| `4pqd` | `1.9452` | `2.0093` | `1.8226` | `1.7699` | `1.7717` | `1.8525` | `1.8422` | `1.6433` | `1.7237` | `1.8355` | `1.7757` | `2/3` | `-2.68` (Yes) |
| `6tg6` | `2.1732` | `2.1578` | `2.0506` | `2.2018` | `2.2082` | `1.9749` | `2.4387` | `2.2016` | `2.1662` | `2.0224` | `2.2018` | `0/0` | `-4.66` (Yes) |
| `6ufw` | `1.8155` | `1.8234` | `1.9965` | `2.0429` | `2.0339` | `1.8687` | `2.0483` | `2.0677` | `2.0305` | `1.8333` | `2.0468` | `1/1` | `-3.04` (Yes) |
| `7chr` | `1.9892` | `2.1913` | `2.0669` | `1.9687` | `1.9843` | `1.9419` | `1.9974` | `1.9784` | `1.9010` | `1.8826` | `1.9687` | `0/0` | `-0.52` (No) |
| `8gc6` | `2.6061` | `2.4522` | `2.0646` | `1.8842` | `1.9029` | `1.8983` | `2.2865` | `1.9978` | `1.9067` | `1.7840` | `1.8842` | `0/0` | `-1.91` (Yes) |
| `8jn0` | `2.1763` | `1.8047` | `2.0251` | `2.0305` | `2.0180` | `1.5697` | `2.2551` | `1.8966` | `2.0204` | `1.9580` | `2.0305` | `0/0` | `-2.88` (Yes) |
| `9dw2` | `2.0415` | `2.1236` | `1.8347` | `1.9713` | `1.9991` | `1.9547` | `1.8580` | `1.8864` | `1.9775` | `1.7155` | `1.9713` | `0/0` | `-3.27` (Yes) |
| **Mean** | **`2.0615`** | **`1.9509`** | **`1.9606`** | **`1.9348`** | **`1.9449`** | **`1.8279`** | **`2.1059`** | **`1.9076`** | **`1.9390`** | **`1.8650`** | **`1.9548`** | **`9/10`** | **`-2.60` (`8/10`)** |

---

### Post-Hoc Exploratory Diagnostic (Non-Confirmatory — Surface-Tension Inspection Only)

*Scope note: The following diagnostic inspects only the previously sealed Stage B.1 `MaxStress_tess` surface-tension tables (`block2_maxstress_tess_split.json`) to formulate testable hypotheses for a future blind stage; it is not a confirmatory finding of Stage B.3.*

- Across all `70` non-`SC_POLAR_META` side-chain atom types, `22/70` have `sigma_np + sigma_el < 0` in the `living` table (selected negative values: `ARG CZ -0.1942`, `LYS CE -0.1373`, `ASP CG -0.1034`, `LYS CD -0.0883`, `GLU CD -0.0757`, `ARG CD -0.0559`, `TRP CG -0.0451`, `ASN CG -0.0391`, `TRP CD2 -0.0343`, `GLN CD -0.0315`, `HIS CG -0.0303`, `MET SD -0.0237`, `PHE CG -0.0137 kcal/(mol·Å²)`), whereas only `5/70` are negative in the `frozen` table (positive-subset `mean net_lin`: `+0.01583` across `48` living positive-net atom types vs. `+0.04800` across `65` frozen positive-net atom types).
- Replacing `f_Born(b; κ = 36.7991)` (`f_Born(0.5) = 0.0265`) with linear `b = 0.5` on those `22` high-`|sigma_el|` atoms increases their electrostatic burial tax by `~18.9×` at half-burial. This provides a concrete, untested hypothesis for why both `b3_born_nonpol` (`1.8650 Å`, restoring `f_Born` on non-H-bonding atoms) and `b3_frz_full` (`1.8279 Å`, whose frozen tables raise `sigma_np` by `2.2–5.2×` — from `2.22×` on `ALA CB` to `5.20×` on `TYR CG` — and raise `2·ΔF_surf` by `2.48×`) outperformed `b3_full_liv` (`1.9348 Å`) on the blind panel while single-factor `b3_full_liv` directionally edged `b3_frz_clr_liv_tab` (`1.9449 Å`) when tables were held equal.

---

### Cryptographic SHA-256 Receipts

| Artifact | SHA-256 |
|---|---|
| [block1_isolated_physics.json](./block1_isolated_physics.json) | `a4055d533374baaf40dfd89a44f78de9dc051449734695e627defa388e28293e` |
| [block2_nonblind_regression.json](./block2_nonblind_regression.json) | `61ebe2f71f542c5b39208bd09797e9489907098328011aa0f2c40e9e8ba8b70a` |
| [block3_blind_packing.json](./block3_blind_packing.json) | `c29b00906547f10b078ba06ee2e5e1183017a1bbb793761fee6190ea0f8eec5f` |
| [summary.json](./summary.json) | `7fde956cd920c8d4c45a8223a95a2140d4bed5f845628f13596c3a39bfe51f3a` |
| [source.json](./source.json) | `9ba35bda8c3d83d857fc3e0ff87ac075f63a7a3994d0da978d822679305bbb44` |
| [protocol.md](./protocol.md) | `31095e39ff7c96c5e11e6a4358bcd1907ae1b9c3753725f57b985ab52a3d6d0f` |
| [axioms.txt](./axioms.txt) | `e6061a634177042219bc44ef65847709ba02df27f57971cef27f7feb1efb4c5e` |
| [CovalentForceBalancedLivingPacking.lean](../../../Tools/CovalentForceBalancedLivingPacking.lean) | `d96af59b62dc521327e88cc62c7d460f74d6e11c29d8851994b94db08b0329ef` |
| [covalent_force_balanced_living_packing.py](../../../Tools/covalent_force_balanced_living_packing.py) | `49e4883cdb8e3668dc15a0c0ec5dc5dfe55b9100eb7755c85e3d27fff15e7793` |
| [check_covalent_force_balanced_living_packing.py](../../../Tools/check_covalent_force_balanced_living_packing.py) | `6eb8e751b6e121c2b0f262cb49330739892c79fd026d44de86ce87ab13fbea08` |
| [test_covalent_force_balanced_living_packing.py](../../../Tools/test_covalent_force_balanced_living_packing.py) | `9e605680ea115b65a4d7acf707d14d4741f7aae1d052446ddd6596f614d4b967` |
| [MANIFEST.json](../../../experiments/lattice_physics/data/pdb_stageB3_blind10_xray_v1/MANIFEST.json) | `82a2b66673cfeade7655281de09697533bce5109d935e5e2807746966a6ae03c` |
| `pre_run_bundle_sha256` | `3331baa529f3fb33b18ea22884c612fe0a00b1017c64cd4aeaa00f6f460a2146` |

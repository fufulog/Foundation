---
doc_id: foundation-smooth-dielectric-allatom-bridge-results-001
version: 1.0.1
last_updated: 2026-12-26
status: verified
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-smooth-dielectric-allatom-bridge-protocol-001
    relationship: fulfills
  - doc_id: foundation-dielectric-burial-bridge-results-001
    relationship: follows
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [Connolly-Richards, SES, morphological-closing, QM-SCRF, IEF-PCM, all-atom-sidechain, rotamer-packing, CliffordCLR, globular-proteins, stageA6, results]
last_sync: 2026-12-26
sync_notes: Post-audit README revision (v1.0.1) incorporating every Astra post-run audit correction (ordinary jargon-free opening, exact 3-PDB permutation p-values, visible 1HOE 0.19997 and repeat-10 minimum qualifiers, conditional Lean variational proof scope, explicit ESP_SES 194-vs-386 scope, Markdown table pipe fix, crystal-field definition and fold-level disclosure, and explicit untested-hypothesis framing); all 5 sealed experimental JSONs, SHA-256 sidecars, and locked code remain untouched.
---

# Smooth Solvent-Excluded Quantum Solvation & All-Atom Protein Transfer

## Plain-English Summary

**What we were testing.** We wanted to know whether describing molecules and folded proteins more faithfully — without tuning any fudge factors — would improve how well we predict both how amino-acid building blocks behave between oil and water and which parts of a folded protein end up tucked away inside its core. Specifically, we replaced sharp intersecting-sphere molecular outlines with a smooth outer boundary, let each molecule's electron cloud shift in response to the surrounding water or oil instead of locking charges in place, and replaced simple ball stand-ins for protein side chains with full atomic shapes rebuilt from the protein backbone alone.

**Did it pass, fail, or come back mixed?** The outcome was **mixed — strongly positive on the oil-to-water chemistry and on the atomic protein-shape upgrade, while still coming up narrowly short on our hardest pre-registered protein checks.** Every chemistry, smoothness, and transfer check passed cleanly: the smoother boundary cleared the earlier surface warning across the board, and letting the electron cloud respond to the solvent cut our average chemistry error to our best level yet while wiping out nearly all systematic offset. On folded proteins, rebuilding realistic atomic side-chain shapes consistently outperformed smooth-ball stand-ins across every collection of proteins we tested, matched our baseline decoy ranking at the natural oil-to-water tension, and passed our repeat globular-protein check cleanly. However, when surface tension was increased to our stronger breathing setting on the legacy decoy test, overall ranking fell just shy of its cutoff; and on a brand-new, strictly blind collection of unfamiliar proteins, although realistic atomic shapes decisively beat smooth balls, beat random shuffles, and survived size controls, both the overall burial score and the weakest individual protein landed narrowly below their pre-set thresholds.

**Mechanically, why did it behave that way?** Our step-by-step controls isolate what each upgrade did. Smoothing the molecular boundary removed the earlier surface-smoothness warning, though on its own it increased the average chemistry error. Replacing rigid point charges with a continuous rigid electron cloud sharpened the ordering of side chains, and letting that electron cloud adjust to the surrounding water removed nearly all of the leftover average offset and reduced overall error further. On folded proteins, moving from smooth balls to individual atoms reliably improved how closely our predictions tracked actual buried interiors across every collection we tested. What the experiment does *not* yet settle is why a simpler rigid-electron description still slightly outscored the fully responsive electron description on protein burial, or which missing piece explains the narrow shortfall on unfamiliar proteins.

**What does this tell us to try next?** Keep the smooth molecular boundary, responsive electron-cloud solvation, and atomic side-chain builder as our foundation, and test the remaining open explanations directly on folded proteins without fitting parameters: stop flattening all water-loving side chains to the same floor so burying polar groups carries a real penalty (and test separating greasy ring parts from polar tips), distinguish chemically linked cysteine pairs from unlinked ones, and wire the surrounding living-lattice relaxation directly into the molecular cavity physics used for protein transfer.

---

## Technical Details & Receipts

### Pre-Registered Gate Scorecard (`F1–F5`)

- **Locked clean pre-run Git commit:** `3fa91fb169ac66d4a263ebf1a9c44ea942801540` (`exp/rung31-multiscale-protein-folding`, `git_dirty = false`)
- **`pre_run_bundle_sha256`:** `b72c6899c35ea355aea07b7ea2654aea5ecec33872f814bee3e8af1836d827df` (`67` manifested files, `40` immutable upstream pins, untouched `LP096` C99 SHA `efe7cba95bc70d6ef77d1b8989750fcb6140a18e65ac8b53536bee196198b8dc`)
- **Sequential bit-exact dual replay (`stagea6_run1` vs `stagea6_run2`):** `diff -qr` exit `0` (**BIT-EXACT**)
- **Standalone zero-physics-import verifier (`Tools/check_smooth_dielectric_allatom.py`):** **`CHECK PASS`** (`max_b1_err = 9.77e-14`, `max_b2_err = 2.13e-13`, `max_b3_err = 2.73e-14`, `23` PDB structures, `1,610` non-GLY residues, `16` named arms, `200` regenerated shuffles, `ok = true`)

| Gate | Verdict | Key Measured Values vs. Preregistered Thresholds |
|---|---|---|
| **F1** | **PASS** | Single-sphere SES (`ε_oil = 1.9685` / `ε_w = 72.4407`): Born `0.559%` / `0.566%` (refining at 386 pts to `0.430%` / `0.434%`), Onsager `0.416%` / `0.423%`, 60-term Kirkwood `0.196%` / `0.258%` (all `< 2.0%`), `min_eig_S = 0.0363 > 0.01`, `μ ∈ [0.0065, 0.5001]`; 2-solvent QM-SCRF immiscibility `ΔG_o2w(H₂O) = -6.769 < -2.0`, `ΔG_o2w(C₆H₁₂) = +6.704 > +3.0 kcal/mol`, `G_SCRF_w(H₂O) = -9.072 ≤ G_rigid_w = -8.037 ≤ 0` (`ΔG_pol = -1.035`, `ΔE_dist = +1.166`); curved `CliffordCLR` living `<` frozen across all `5/5` water and `5/5` oil radii. |
| **F2** | **PASS** | Across ALL **24/24** molecules (living arm): smooth water SES `min_eig_S = 0.0247 > 0.01`, oil `min_eig_S = 0.0200 > 1e-4`, **raw unclipped `μ ∈ [-0.1371, 0.5004] ⊂ [-0.55, +0.55]` on all 24/24 species** (legacy `PRO` amine dropped from Stage A.5's `+0.6048` to `0.5001`!), water SES Stokes closure `max = 0.0202 < 0.05`; 24/24 vacuum/water/oil SCF converged (`max E_vac anchor err = 1.21e-11 Ha`), all variational SCRF inequalities satisfied; full `E(3)` + reflection max err `= 2.22e-14 < 1e-11` (`ESP_SES`, all 24) and `1.28e-09 < 1e-8` (`QM_SCRF`, 6 species); `194 vs 386` point-charge `ESP_SES` leg/net mesh max error `= 0.0222 < 0.25 kcal/mol` (N14) and `0.0735 < 0.60 kcal/mol` (all 24; does not test full `QM_SCRF` mesh refinement); `γ_A6 = 0.01924 kcal/(mol·Å²)` (`13.37 mN/m`, `< γ_CP = 0.09635`). |
| **F3** | **PASS** | Repeat RW1988 (`N = 14`, 310 K model vs 298 K pH 7 ref): **`ρ_s = 0.9945`** (asymptotic `p = 3.95e-13`, beats SASA null `0.3366`), **`MAE = 0.746 kcal/mol`** (`< 2.0`), **`mean(Pred − Exp) = -0.039 kcal/mol`** (`abs(mean residual) < 1.5`), `8/8` hydrophobic `> 0`, `5/5` hydrophilic `< 0` (`h = 0`), `TYR = -0.38` vs `-0.14`; `4/4` ions `≤ -34.17 < -20.0` (`< min_neutral = -8.51`); peptide proline `h_A6(PRO) = 0.413 < h_A4(PRO) = 0.923` and `< h_A6_pro_amine = 0.765`. |
| **F4a** | **FAIL** | **7/8 sub-checks passed.** Primary `replace_allatom_living` (`h_A6` at `γ_A6`) passed all recognition checks: **`58/72` wins** (`≥ 58`, beating sphere control `57/72`), `0/48` decoys below native, beats 200-shuffle mean (`54.085`, `p = 0.0299`). Rescaled `h_A6_allatom_at_gamma_eff_A3` passed `0/48` below native, 200-shuffle superiority (`57 > 52.465`), breathing inward pull `ΔP_R(ext) = +0.5226 > +0.50`, `P_R(ext) > P_R(cmp)` (`-1.290 > -2.616`), and beat sphere control (`57 > 56`), **sole failing sub-check:** static wins `= 57/72` (`1` pair short of `58/72`, on `1CRN`: `17/24`). |
| **F4b** | **PASS** | Repeat 10-PDB (`698` non-GLY): zero-parameter rebuilt-vs-crystal burial fidelity **`ρ = 0.9331 ≥ 0.85`** (`MAE = 0.0746`), decisively beating single-sphere (`ρ = 0.9153`, `MAE = 0.1530`); deposited-coordinate (`crystal_all_atom`) **`ρ(h_A6, b) = +0.5262 ≥ 0.45`** (`perm p = 0.0050 ≤ 0.01`, `ρ_partial = +0.5158 ≥ 0.35`, beats single-sphere `+0.4386` by `+0.0876`, `10/10` PDBs `> 0.20` with `minimum ≈ 0.3261`, exact `0.32609` on `2CI2`); rebuilt all-atom achieved `+0.5323`. |
| **F4c** | **FAIL** | **6/8 sub-checks passed** on strictly blind fresh monomeric 10-PDB (`858` non-GLY): passed `perm p = 0.0050 ≤ 0.01`, `ρ_partial = +0.4242 ≥ 0.35`, crystal all-atom (`+0.4286`) `>` sphere (`+0.3690`), crystal `>` Stage A.3 (`+0.3365`), rebuilt (`+0.4496`) `>` sphere (`+0.3690`), and rebuilt-vs-crystal fidelity **`ρ = 0.9337 ≥ 0.85`** (`MAE = 0.0711` vs sphere `0.1469`). **Two narrow failing sub-checks:** (1) crystal pooled `ρ = +0.4286 < 0.45` (rebuilt reached `+0.4496`), and (2) `min_pdb` crystal `ρ = 0.19997` on `1HOE` (`2.7e-5` below `0.20`; rebuilt `1HOE = +0.2196`, all 10 rebuilt `≥ 0.2196`). |
| **F4** | **FAIL** | Conjunction `F4a ∧ F4b ∧ F4c` = `False ∧ True ∧ False` = **FAIL**. |
| **F5** | **PASS** | `Tools/SmoothDielectricAllAtomBridge.lean` compiles cleanly (`-DwarningAsError=true`, `35/35` pure axioms, `0 sorryAx`); `Tools/test_smooth_dielectric_allatom.py` `10/10 PASS`; `Tools/check_smooth_dielectric_allatom.py` `CHECK PASS` (`< 2.2e-13`); bit-exact sequential dual replay (`diff -qr` exit `0`). |

---

### Block 2 — Nested Electrostatics Ablation & 24-Species Smooth SES QM-SCRF Breakdown (Living Arm)

#### Four-Step Nested Ablation on Radzicka–Wolfenden (1988) Neutral-14 (`N = 14`, Zero Fitted Parameters)

| Level | Cavity / Dielectric Physics | Spearman `ρ_s` (asymptotic `p`) | `MAE` (kcal/mol) | Mean Signed Resid (`Pred − Exp`) | Min / Max Resid (kcal/mol) |
|---|---|---:|---:|---:|---:|
| 1. `Stage A.5 ESP_vdW` | Rigid ESP charges on intersecting vdW spheres | `0.9813` (`5.93e-10`) | `0.885` | `+0.511` | `-1.94` / `+1.42` |
| 2. `Stage A.6 ESP_SES` | Rigid ESP charges on watertight smooth SES | `0.9813` (`5.93e-10`) | `1.002` | `+0.790` | `-1.48` / `+1.94` |
| 3. `Stage A.6 QM_rigid_SES` | Continuous vacuum HF density on smooth SES (frozen) | **`0.9945`** (`3.95e-13`) | `0.904` | `+0.834` | `-0.49` / `+1.68` |
| 4. **`Stage A.6 QM_SCRF_SES`** | **Variational self-consistent HF+IEF-PCM on smooth SES** | **`0.9945`** (`3.95e-13`) | **`0.746`** | **`-0.039`** | `-1.87` / `+1.02` |

Peptide-context proline: `ΔG_o2w(Ac-Pyr) = -2.800 kcal/mol` minus `ΔG_o2w(NMA) = -5.256 kcal/mol` gives `ΔG_o2w^A6(PRO_pep) = +2.456 kcal/mol` (`h_A6(PRO) = 0.413` vs. bare amine `0.765` and Stage A.4 `0.923`; intact `Ac-Pyr` gives `h_A6_pro_amide = 0.000`). Disulfide analog `CSS` (`CH3SSCH3`) gives `ΔG_o2w = +1.91 kcal/mol` (normalized equivalent `0.321`), compared to free-thiol `CYS` (`+0.25 kcal/mol`, `h_A6 = 0.043`).

#### All 24 Species Breakdown (Living Arm)

| Species | `N_AO` | `e_w` (`ESP_SES`) | `e_w` (`QM_rigid`) | `e_w` (`QM_SCRF`) | `ΔG_pol,w` | `ΔG_o2w` A5 | `ΔG_o2w` A6 | RW1988 Exp | A6 Resid | `h_A6` | `194 vs 386 ESP_SES` max | `w_muMax` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ILE` | `110` | `-0.17` | `-0.30` | `-0.31` | `-0.01` | `+6.03` | `+5.94` | `+4.92` | `+1.02` | `1.000` | `0.002` | `0.5001` |
| `LEU` | `110` | `-0.35` | `-0.33` | `-0.35` | `-0.01` | `+5.77` | `+5.86` | `+4.92` | `+0.94` | `0.987` | `0.005` | `0.5001` |
| `VAL` | `85` | `-0.13` | `-0.26` | `-0.26` | `-0.01` | `+4.91` | `+4.80` | `+4.04` | `+0.76` | `0.809` | `0.001` | `0.5001` |
| `PHE` | `145` | `-3.55` | `-2.67` | `-3.09` | `-0.42` | `+2.81` | `+3.47` | `+2.98` | `+0.49` | `0.584` | `0.002` | `0.5001` |
| `MET` | `104` | `-2.56` | `-3.41` | `-4.07` | `-0.66` | `+3.67` | `+2.50` | `+2.35` | `+0.15` | `0.421` | `0.008` | `0.5001` |
| `ALA` | `35` | `-0.24` | `-0.20` | `-0.21` | `-0.01` | `+2.39` | `+2.45` | `+1.81` | `+0.64` | `0.412` | `0.001` | `0.5001` |
| `TRP` | `195` | `-7.42` | `-5.91` | `-6.98` | `-1.07` | `+0.39` | `+1.29` | `+2.33` | `-1.04` | `0.218` | `0.016` | `0.5001` |
| `CYS` | `54` | `-2.52` | `-3.42` | `-3.95` | `-0.54` | `+1.60` | `+0.25` | `+1.28` | `-1.03` | `0.043` | `0.005` | `0.5001` |
| `TYR` | `160` | `-7.24` | `-6.60` | `-7.51` | `-0.91` | `-0.65` | `-0.38` | `-0.14` | `-0.24` | `0.000` | `0.002` | `0.5001` |
| `THR` | `75` | `-5.15` | `-5.49` | `-6.26` | `-0.76` | `-1.15` | `-1.73` | `-2.57` | `+0.84` | `0.000` | `0.007` | `0.5001` |
| `SER` | `50` | `-5.64` | `-5.87` | `-6.67` | `-0.81` | `-2.45` | `-3.30` | `-3.40` | `+0.10` | `0.000` | `0.017` | `0.5001` |
| `HIS` | `120` | `-9.31` | `-9.06` | `-11.30` | `-2.23` | `-3.89` | `-5.36` | `-4.66` | `-0.70` | `0.000` | `0.005` | `0.5001` |
| `GLN` | `110` | `-10.04` | `-10.11` | `-12.43` | `-2.32` | `-4.45` | `-6.16` | `-5.54` | `-0.62` | `0.000` | `0.016` | `0.5001` |
| `ASN` | `85` | `-10.91` | `-11.10` | `-13.62` | `-2.52` | `-6.16` | `-8.51` | `-6.64` | `-1.87` | `0.000` | `0.022` | `0.5001` |
| `PRO` (amine / pep `h`) | `145` | `-1.80` | `-2.30` | `-2.60` | `-0.30` | `+4.57` | `+4.54` | `—` | `—` | `0.413` | `0.003` | `0.5001` |
| `Ac_Pyr` | `175` | `-8.60` | `-9.05` | `-11.37` | `-2.31` | `-0.64` | `-2.80` | `—` | `—` | `—` | `0.019` | `0.5001` |
| `NMA` | `110` | `-8.89` | `-9.21` | `-11.42` | `-2.21` | `-3.45` | `-5.26` | `—` | `—` | `—` | `0.008` | `0.5001` |
| `CSS` | `98` | `-2.85` | `-4.22` | `-4.97` | `-0.75` | `+3.69` | `+1.91` | `—` | `—` | `—` | `0.003` | `0.5001` |
| `GLY` | `10` | `-0.00` | `-0.17` | `-0.17` | `-0.00` | `+1.57` | `+1.40` | `—` | `—` | `0.000` | `0.000` | `0.5001` |
| `ARG` | `165` | `-55.54` | `-57.68` | `-58.60` | `-0.92` | `-32.79` | `-34.17` | `—` | `—` | `0.000` | `0.024` | `0.5001` |
| `HIP` | `125` | `-58.40` | `-60.33` | `-61.15` | `-0.82` | `-36.36` | `-38.10` | `—` | `—` | `—` | `0.025` | `0.5001` |
| `LYS` | `135` | `-64.48` | `-65.63` | `-67.74` | `-2.11` | `-41.36` | `-42.40` | `—` | `—` | `0.000` | `0.073` | `0.5001` |
| `GLU` | `120` | `-80.06` | `-73.86` | `-78.09` | `-4.23` | `-56.68` | `-53.11` | `—` | `—` | `0.000` | `0.034` | `0.5001` |
| `ASP` | `91` | `-82.82` | `-76.03` | `-79.76` | `-3.72` | `-59.40` | `-55.33` | `—` | `—` | `0.000` | `0.049` | `0.5001` |

`living` vs. `frozen` sensitivity in Blocks 2–3: as pre-registered, isolated-molecule atomic radii and equilibrium constants have negligible living/frozen contrast (`γ_A6`: `0.019240820996` living vs. `0.019240820996` frozen; across primary recognition and breathing summaries in Block 3A, the maximum absolute living-vs-frozen difference is `~2.30e-10`). Genuine living-vs-frozen contrast is verified in Block 1 curved `CliffordCLR` across all `5/5` water and `5/5` oil radii (`living < frozen` at every radius).

---

### Block 3A — Upgraded All-Atom Phase 5 Recognition & Breathing (`1VII`, `1CRN`, `1PGB`)

| Arm | `γ` (kcal/mol/Å²) | Static Wins (`1CRN/1PGB/1VII`) | Below Native | Mean Gap | `P_R` (ext) | `P_R` (cmp) | `P_R` (nat) |
|---|---:|---:|---|---:|---:|---:|---:|
| baseline (legacy buried) | `0.00000` | `58/72` (`19/21/18`) | `0/0/0` | `+7.804` | `-1.813` | `-3.050` | `-0.227` |
| `replace_allatom_living` (**primary**, `h_A6`) | `0.01924` | `58/72` (`18/21/19`) | `0/0/0` | `+7.224` | `-1.869` | `-3.099` | `-0.305` |
| `replace_allatom_frozen` (expected null) | `0.01924` | `58/72` (`18/21/19`) | `0/0/0` | `+7.224` | `-1.869` | `-3.099` | `-0.305` |
| `h_A6_sphere_at_gamma_A6` (sphere control) | `0.01924` | `57/72` (`17/21/19`) | `0/0/0` | `+7.107` | `-1.855` | `-3.089` | `-0.328` |
| `h_A6_qm_rigid_allatom_at_gamma_A6` | `0.01924` | `58/72` (`18/21/19`) | `0/0/0` | `+7.349` | `-1.842` | `-3.078` | `-0.281` |
| `h_A6_esp_ses_allatom_at_gamma_A6` | `0.01924` | `58/72` (`18/21/19`) | `0/0/0` | `+7.288` | `-1.863` | `-3.094` | `-0.311` |
| `h_A6_pro_amine_allatom_at_gamma_A6` | `0.01924` | `58/72` (`18/21/19`) | `0/0/0` | `+7.268` | `-1.863` | `-3.094` | `-0.302` |
| `h_A6_pro_amide_allatom_at_gamma_A6` | `0.01924` | `57/72` (`17/21/19`) | `0/0/0` | `+7.171` | `-1.877` | `-3.105` | `-0.308` |
| `h_A5_allatom_at_gamma_A5` | `0.01927` | `58/72` (`18/21/19`) | `0/0/0` | `+7.270` | `-1.869` | `-3.099` | `-0.318` |
| `h_A4_allatom_at_gamma_A5` | `0.01927` | `58/72` (`18/21/19`) | `0/0/0` | `+7.464` | `-1.824` | `-3.065` | `-0.279` |
| `shuffled_h_null_allatom_at_gamma_A6` (200) | `0.01924` | `54.085` mean (`p=0.0299`) | — | — | `-1.920` | `-3.122` | — |
| `h_A6_allatom_at_gamma_eff_A3` (**rescaled**) | `0.05191` | `57/72` (`17/21/19`) | `0/0/0` | `+8.731` | `-1.290` | `-2.616` | `+0.179` |
| `h_A6_sphere_at_gamma_eff_A3` (sphere control) | `0.05191` | `56/72` (`16/20/20`) | `0/0/0` | `+8.417` | `-1.252` | `-2.589` | `+0.117` |
| `h_A5_allatom_at_gamma_eff_A3` | `0.05191` | `57/72` (`17/21/19`) | `0/0/0` | `+8.851` | `-1.290` | `-2.617` | `+0.142` |
| `stageA2_h_at_gamma_eff_A3` (sphere anchor) | `0.05191` | `58/72` (`19/18/21`) | `0/0/0` | `+9.335` | `-0.588` | `-2.040` | `+0.718` |
| `stageA3_h_at_gamma_eff_A3` (sphere anchor) | `0.05191` | `54/72` (`16/19/19`) | `0/0/0` | `+7.473` | `-1.485` | `-2.757` | `-0.028` |
| `stageA_unbalanced_reference` (anchor) | `0.20113` | `60/72` (`22/19/19`) | `0/0/3` | `+20.428` | `+5.028` | `+2.519` | `+5.323` |
| `shuffled_h_null_allatom_at_gamma_eff_A3` (200) | `0.05191` | `52.465` mean (`p=0.1045`) | — | — | `-1.428` | `-2.679` | — |

Exact `1CRN` pair-flip attribution (verified against sealed `graded.json.gz` and `block3_allatom_transfer.json`):
- **All-atom vs. single-sphere at natural `γ_A6` (`58/72` vs `57/72`):** Switching to all-atom side chains rescued `1crn_extended (97, 101)` (`-0.343 → +0.062`) and `1crn_extended (98, 27)` (`-0.991 → +0.745`) while flipping `1crn_compact (86, 93)` (`+1.165 → -0.947`), yielding a net `+1` win and matching `baseline` (`58/72`).
- **Tension rescaling `γ_A6 → γ_eff^A3` (`58/72 → 57/72`):** `1crn_compact (86, 93)` recovered (`-0.947 → +0.987`), while `1crn_extended (97, 101)` (`+0.062 → -0.984`) and `(98, 27)` (`+0.745 → -1.588`) flipped negative; on those two pairs the far decoy exposed less `ILE` (`ΔA_ILE = -57.7` and `-83.6 Å²`) and substantially more `CYS` (`ΔA_CYS = +46.8` and `+108.8 Å²`), where free-thiol `h_A6(CYS) = 0.043` assigns nearly zero weight.

---

### Block 3B — Deposited-Coordinate (`crystal_all_atom`) & Backbone-Reconstructed All-Atom Burial Across All 3 Panels (`1,610` Non-GLY)

*Coordinate-field & panel-relationship note:* Throughout Block 3B and the JSON schema, `"crystal"` / `crystal_all_atom` denotes the deposited experimental all-atom reference coordinates from each PDB file (which comprise 5 X-ray and 5 NMR structures in `panel_10pdb_blind_a6`, 6 X-ray and 4 NMR in `panel_10pdb_a5`, and 3 NMR in `panel_3pdb`). As disclosed in `protocol.md`, all 23 PDB IDs are strictly disjoint (`≤ 16%` sequence identity), while three structures in `panel_10pdb_blind_a6` share broad fold-level superfamilies with earlier panel members at low sequence identity (`Ig-like` `1WIT`/`1TIT`, and `HTH/homeodomain-like` `1POU`/`1R69` and `1FEX`/`1ENH`).

#### Rebuilt-vs-Reference (`crystal_all_atom`) Burial Fidelity (Zero-Parameter Backbone Reconstruction)

| Panel | Non-GLY | Rebuilt vs Reference `ρ_s` (`MAE`) | Single-Sphere vs Reference `ρ_s` (`MAE`) |
|---|---:|---:|---:|
| `panel_3pdb` (`1LE1, 1L2Y, 1FSD`, repeat) | `54` | **`0.9110`** (`0.0812`) | `0.8870` (`0.2479`) |
| `panel_10pdb_a5` (Stage A.5 10-PDB, repeat) | `698` | **`0.9331`** (`0.0746`) | `0.9153` (`0.1530`) |
| `panel_10pdb_blind_a6` (**strictly blind** 10-PDB) | `858` | **`0.9337`** (`0.0711`) | `0.9228` (`0.1469`) |

#### Pooled Scale Comparison Across All Three Panels

Explicit control disclosure: all-atom geometry (both deposited reference coordinates and zero-parameter backbone-reconstructed coordinates) strictly beats single-sphere geometry across every scale on all three panels. However, primary `h_A6_living` (`QM_SCRF_SES`) does **not** beat every scale control on folded-protein burial: `h_A6_qm_rigid` (`+0.4486` reference / `+0.4691` rebuilt on blind-10; `+0.5359` / `+0.5441` on repeat-10) and `h_A6_pro_amide` (`+0.4418` reference / `+0.4561` rebuilt on blind-10) outscore `h_A6_living` (`+0.4286` / `+0.4496`), and on blind-10 `h_A4_living` (`+0.4322`) and `h_A2_living` (`+0.4318`) also sit within `+0.004` of `h_A6_living`. Exact 200-seed permutation nulls for `h_A6_living`: on both 10-PDB panels, all three geometries (`crystal_all_atom`, `rebuilt_all_atom`, `single_sphere`) gave `1/201 = 0.0050` (`0.004975`); on the 3-PDB panel, `crystal_all_atom` and `rebuilt_all_atom` gave `2/201 = 0.0100` (`0.009950`), while `single_sphere` gave `7/201 = 0.0348` (`0.034826`).

| Scale | 3-PDB Crystal / Rebuilt / Sphere `ρ` | Repeat 10-PDB Crystal / Rebuilt / Sphere `ρ` | Blind 10-PDB Crystal `ρ` (`ρ_partial`) | Blind 10-PDB Rebuilt `ρ` | Blind 10-PDB Sphere `ρ` |
|---|---:|---:|---:|---:|---:|
| **`h_A6_living` (QM-SCRF, primary)** | `+0.4377` / `+0.4563` / `+0.3299` | `+0.5262` / `+0.5323` / `+0.4386` | `+0.4286` (`+0.4242`) | `+0.4496` | `+0.3690` |
| `h_A6_qm_rigid` (QM rigid SES) | `+0.4825` / `+0.4826` / `+0.3669` | `+0.5359` / `+0.5441` / `+0.4506` | `+0.4486` (`+0.4457`) | `+0.4691` | `+0.3935` |
| `h_A6_esp_ses` (ESP SES) | `+0.4377` / `+0.4563` / `+0.3299` | `+0.5252` / `+0.5313` / `+0.4377` | `+0.4282` (`+0.4239`) | `+0.4497` | `+0.3688` |
| `h_A6_pro_amide` (`h(PRO)=0`) | `+0.4306` / `+0.4387` / `+0.4046` | `+0.5307` / `+0.5309` / `+0.4622` | `+0.4418` (`+0.4380`) | `+0.4561` | `+0.3988` |
| `h_A6_pro_amine` (amine PRO) | `+0.4194` / `+0.4390` / `+0.2973` | `+0.5223` / `+0.5300` / `+0.4325` | `+0.4239` (`+0.4194`) | `+0.4453` | `+0.3625` |
| `h_A5_living` (ESP vdW) | `+0.4377` / `+0.4563` / `+0.3299` | `+0.5252` / `+0.5313` / `+0.4377` | `+0.4282` (`+0.4239`) | `+0.4497` | `+0.3688` |
| `h_A4_living` (Still-GB) | `+0.4639` / `+0.4554` / `+0.3331` | `+0.5225` / `+0.5323` / `+0.4326` | `+0.4322` (`+0.4287`) | `+0.4539` | `+0.3737` |
| `h_A3_living` (vap→wat) | `+0.2687` / `+0.2917` / `+0.1728` | `+0.4693` / `+0.4896` / `+0.3886` | `+0.3365` (`+0.3319`) | `+0.3622` | `+0.2851` |
| `h_A2_living` | `+0.4550` / `+0.4587` / `+0.3374` | `+0.5177` / `+0.5460` / `+0.4215` | `+0.4318` (`+0.4373`) | `+0.4781` | `+0.3690` |
| `h_A_living` | `+0.3976` / `+0.4012` / `+0.2920` | `+0.5063` / `+0.5153` / `+0.4443` | `+0.4352` (`+0.4424`) | `+0.4577` | `+0.3888` |

#### Per-Protein Strictly Blind Monomeric 10-PDB Breakdown (`858` Non-GLY)

| PDB (Protein) | Fold | Method / Assembly | Non-GLY | `h_A6` Crystal `ρ` | `h_A6` Rebuilt `ρ` | `h_A6` Sphere `ρ` | Crystal vs Sphere `Δρ` | `h_A6_qm_rigid` Crystal `ρ` | `h_A3` Crystal `ρ` | Rebuilt Fidelity `ρ` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `1BDD` (Protein A B-domain) | All-$\alpha$ | NMR single / Monomeric | `59` | `+0.5394` | `+0.5651` | `+0.4667` | `+0.0727` | `+0.5217` | `+0.4411` | `0.8695` |
| `1POU` (Oct-1 POU-specific) | All-$\alpha$ | NMR M1 / Monomeric | `66` | `+0.5275` | `+0.5895` | `+0.4958` | `+0.0317` | `+0.5419` | `+0.3100` | `0.9019` |
| `1VCC` (Vaccinia TopoI NTD) | $\alpha+\beta$ | X-ray / Monomeric | `73` | `+0.5228` | `+0.5981` | `+0.4869` | `+0.0359` | `+0.5536` | `+0.4790` | `0.9107` |
| `1ACF` (Profilin IB) | $\alpha+\beta$ | X-ray / Monomeric | `108` | `+0.5006` | `+0.5585` | `+0.4825` | `+0.0180` | `+0.5164` | `+0.4625` | `0.9287` |
| `1LZ1` (Human lysozyme) | $\alpha+\beta$ | X-ray / Monomeric | `119` | `+0.4744` | `+0.4823` | `+0.4018` | `+0.0726` | `+0.4849` | `+0.2758` | `0.9442` |
| `1WIT` (Twitchin Ig18') | All-$\beta$ | NMR single / Monomeric | `87` | `+0.4482` | `+0.3961` | `+0.3128` | `+0.1353` | `+0.4606` | `+0.3599` | `0.9433` |
| `2RN2` (E. coli RNase H) | $\alpha/\beta$ | X-ray / Monomeric | `141` | `+0.4394` | `+0.4346` | `+0.3543` | `+0.0850` | `+0.4717` | `+0.3806` | `0.9406` |
| `1K85` (Bacillus FN3) | All-$\beta$ | NMR M1 / Monomeric | `82` | `+0.3473` | `+0.3223` | `+0.2965` | `+0.0507` | `+0.3752` | `+0.2913` | `0.9670` |
| `1FEX` (Human RAP1 Myb) | All-$\alpha$ | NMR M1 / Monomeric | `56` | `+0.2069` | `+0.2497` | `+0.1318` | `+0.0750` | `+0.2361` | `+0.0618` | `0.9557` |
| `1HOE` (Tendamistat) | All-$\beta$ | X-ray / Monomeric | `67` | `+0.19997` | `+0.2196` | `+0.1333` | `+0.0666` | `+0.2093` | `+0.1902` | `0.9345` |
| **Pooled (`10/10` monomeric)** | All 10 | 10/10 Monomeric, 0 missing | **`858`** | **`+0.4286`** | **`+0.4496`** | `+0.3690` | **`+0.0596`** | `+0.4486` | `+0.3365` | **`0.9337`** |

#### Untested Mechanistic Hypotheses Motivated by Observed Block 2–3 Data

The following candidate explanations are **not established** by this study and must be tested directly in a follow-on stage before claiming causal attribution for the `F4a`/`F4c` misses or the `h_A6_qm_rigid` burial edge:
1. **Zero-clipping (`max(0, ΔG)`) & amphipathic per-atom polarity:** Under `max(0, ΔG)`, all 10 non-positive side chains (`TYR`, `THR`, `SER`, `HIS`, `GLN`, `ASN`, `ASP`, `GLU`, `LYS`, `ARG`) collapse to `h_A6 = 0.000`, despite spanning a wide experimental transfer range (`-0.14` to `-55.3 kcal/mol`) and a wide blind-10 burial range (`TYR` mean burial `0.769` vs. `LYS` `0.421`). By contrast, `h_A6_qm_rigid` retains `TYR = 0.089 > 0` alongside higher `TRP` (`0.397` vs. `0.218`) and `CYS` (`0.133` vs. `0.043`). Whether replacing zero-clipping with signed transfer energies or per-atom (apolar ring vs. polar headgroup) burial decomposition rescues `F4a`/`F4c` remains to be tested.
2. **Disulfide chemical state (`CSS` vs. free-thiol `CYS`):** In `panel_10pdb_blind_a6`, `CYS` (`n = 16`, largely disulfide-bonded in `1HOE`, `1LZ1`, `2RN2`) has the highest mean burial of any amino acid (`0.902`), and `1CRN` contains 6 disulfide-bonded cysteines, yet all cysteines are currently scored with free-thiol `h_A6(CYS) = 0.043` rather than Block 2's disulfide `CSS` (`ΔG_o2w = +1.91 kcal/mol`, normalized equivalent `0.321`). Whether explicit disulfide-state assignment improves recognition or blind burial remains to be tested.
3. **Direct coupling of living curved-interface `CliffordCLR` into molecular cavity tension:** Living-vs-frozen separation was verified in Block 1 (`5/5` water, `5/5` oil radii) while Blocks 2–3 had the expected `~2.30e-10` null contrast; wiring curved-interface CLR directly into molecular cavity tension remains a separate hypothesis for future work.

---

### Formal Lean 4 Proofs & Cryptographic Receipts

- **Lean 4 (`Tools/SmoothDielectricAllAtomBridge.lean`):** `35/35` theorems compiled cleanly with `lake env lean -DwarningAsError=true` (`0` warnings, `0 sorryAx`, strictly `[propext, Classical.choice, Quot.sound]`, saved in `docs/audits/smooth-dielectric-allatom-bridge/axioms.txt`). Proves exact 3D Euclidean morphological-closing equivalence (`morphDilate_vdw_eq_sasOpen`, `sesDomain_eq_morphClosing_vdw`, `sesDomain_idempotent`, `ses_single_sphere_exact`), conditional variational `QM-SCRF` energy inequalities (`ΔE_dist ≥ 0`, `G_QM_SCRF ≤ G_QM_rigid ≤ 0`, `ΔG_pol ≤ 0`) under the stated variational optimality and vacuum-energy distortion hypotheses (with the molecular calculations independently satisfying the distortion and energy inequalities numerically), exact 1D linear-response stability and catastrophe results in the strict regimes (excluding the degenerate equality boundary), proline 5-membered ring closure, steric overlap non-negativity & coordinate-descent monotonicity, and all-atom burial/breathing identities.
- **File SHA-256 Receipts:**
  - `Tools/SmoothDielectricAllAtomBridge.lean`: `bed250aeb79f16fb71bdf085e0b2d934cf49eab949ee4283e291a68a48870161`
  - `Tools/smooth_dielectric_allatom.py`: `d6b94c97ddb2474cd2aaeff9e623b2facecddd5a5912dd90b4dd09095ffa611d`
  - `Tools/check_smooth_dielectric_allatom.py`: `43c49eccb646540104993ab99fb422a4af579a3836260ec63b2692ac35cff845`
  - `Tools/test_smooth_dielectric_allatom.py`: `5de2e9826abf4f6e94f963d1e62b3e12fa259e046c97390e5f188faa219a8b55`
  - `docs/audits/smooth-dielectric-allatom-bridge/protocol.md`: `77a04102e05543c56e3f2db5ff1a9f57df09a4212d3a195ebae0633ff5316e77`
  - `docs/audits/smooth-dielectric-allatom-bridge/axioms.txt`: `39eefd1cce7827486c996dfe478bb712263df202734889ddb478b51a8676b417`
  - `docs/audits/smooth-dielectric-allatom-bridge/source.json`: `a6f6f930ac689e8a5610dd864d05274139f8478723113f9067d898aa0e15f382`
  - `docs/audits/smooth-dielectric-allatom-bridge/block1_ses_scrf_solvents.json`: `96ea0d19e5e8779c7fbf70c6636aae1eaa570a0536cb2872c3c483371a74af8d`
  - `docs/audits/smooth-dielectric-allatom-bridge/block2_ses_qm_scrf.json`: `8ed0b05a867f7d6d5afb40a6cb7647e209aa81c1f250664c5f4080f5560f9885`
  - `docs/audits/smooth-dielectric-allatom-bridge/block3_allatom_transfer.json`: `1f2d8df9e2fae98ed5870a405eddebe9805d643ebe34df71d71df7ffb79898e4`
  - `docs/audits/smooth-dielectric-allatom-bridge/summary.json`: `7b1deaf35e0613cd7f2119478f4cd60e858c94f0041d52f8e8e81262a5ff14c4`

---
doc_id: foundation-dielectric-burial-bridge-results-001
version: 1.0.1
last_updated: 2026-12-26
status: verified
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-dielectric-burial-bridge-protocol-001
    relationship: fulfills
  - doc_id: foundation-oil-water-transfer-results-001
    relationship: follows
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [IEF-PCM, Neumann-Poincare, boundary-element, electrostatics, proline, N-acetylpyrrolidine, NMA, all-atom-burial, CliffordCLR, globular-proteins, stageA5, results]
last_sync: 2026-12-26
sync_notes: Post-audit README revision (v1.0.1) incorporating every Astra post-run audit correction (exact R6-GB water comparator, exact tensions/shuffles/pooled correlations, exact 1CRN PRO/TYR flip attribution, strictly count-free opening story, and explicit control/hypothesis framing); all 5 sealed experimental JSONs and SHA-256 receipts remain untouched.
---

# Exact Boundary Electrostatics, Peptide Proline & All-Atom Core Burial

## Plain-English Summary

**What we were testing.** Our earlier oil-to-water protein study ran into concrete modeling limitations. Its approximate electrical solver occasionally pointed slightly backward on greasy hydrocarbon side chains in oil, making them look faintly repelled by an oil-like medium instead of weakly attracted. In addition, when we checked whether our chemistry predicts which side chains hide inside real folded proteins, the test fell short because it approximated each side chain as a single smooth ball and represented proline as an isolated ring that double-counted backbone atoms. We tested whether replacing those shortcuts with uncalibrated geometry and physics — an exact boundary-surface electrical solver proved to never point backward, proline placed inside its real peptide-bond neighborhood, and an exact all-atom measure of how much each real side chain is tucked away — would repair those weaknesses and predict buried cores blindly across a fresh set of globular proteins.

**Did it pass, fail, or come back mixed?** It came back **genuinely strong on transfer chemistry and blind protein-core predictions, but mixed on our full pre-registered checklist.** The exact electrical solver eliminated every backward oil sign and lowered our average error on measured oil-to-water transfer energies substantially without tuning parameters. Placing proline in its real peptide neighborhood lowered its inflated oil-loving weight relative to both the earlier stand-in and the same-solver isolated ring. Switching from single-sphere balls to real all-atom side-chain geometry rescued the earlier failed small-protein panel and cleared every pre-registered threshold on the brand-new, strictly blind globular protein set — beating single-sphere geometry, beating our earlier vapor-to-water scale, remaining strong after controlling for side-chain size, and scoring positively on every blind protein. However, two pre-registered checks honestly failed: a raw surface-mode smoothness diagnostic exceeded its ceiling on the older retired proline-amine stand-in molecule, and our legacy single-sphere coarse-grained protein-ranking benchmark slipped narrowly short of its target threshold. Even on the burial panels where the new geometry succeeded, the peptide-context proline scale did not clearly beat every control — the intact amide control edged it slightly on the blind globular panel, and the previous oil-to-water scale edged it slightly on the small all-atom panel.

**Mechanically, why did it behave that way?** Comparing the controls separates what this experiment directly established from what remains an untested hypothesis. Replacing the pairwise electrical approximation with an exact boundary-surface calculation removed the backward oil sign unconditionally and shifted neutral polar and aromatic transfer energies — including flipping tyrosine to the right sign — closer to measured values. On the folded proteins, swapping single-sphere balls for all-atom side-chain geometry directly drove a consistent burial-correlation jump across both panels, confirming a genuine geometry effect (specific detailed explanations such as flat aromatic packing remain hypotheses rather than established mechanisms). Meanwhile, the misses came from distinct places: on the legacy coarse-grained ranking benchmark, every flipped decoy pair occurred on crambin (which contains no tryptophan) and was dominated by the reduced proline weight together with tyrosine's drop to zero, while the benchmark itself still scores side chains as single spheres; on the retired proline-amine stand-in, a raw surface eigenvalue rose slightly past our smoothness ceiling even though the clamped solver kept the sign non-positive (whether sharp atomic intersections caused that excursion has not yet been tested directly).

**What does this tell us to try next?** Two focused, testable hypotheses emerge from these results — neither is established yet, and both can be tested cleanly without parameter fitting. First, testing a smooth solvent-excluded dielectric surface together with self-consistent in-solvent polarization would directly check whether the remaining raw surface-mode excursion and the remaining tryptophan transfer error improve together. Second, upgrading the folded-protein decoy and breathing engine itself from single-sphere side chains to all-atom side-chain geometry will directly test whether the coarse-grained protein-ranking shortfall resolves once the scorer matches the all-atom core geometry that succeeded on the blind globular panel.

---

## Technical Details & Receipts

### Pre-Registered Gate Scorecard (`E1–E5`)

Locked clean Git commit: `a0defd26ba1df51c6a495dc52d5e7821f08805ba` (`exp/rung31-multiscale-protein-folding`, `git_dirty = false`, following pre-unblinding `v1.1.1` alignment of `Ac-Pyr` to Stage A Block 4's `HF/6-31G` opt → `HF/6-31G(d,p)` SP level).
`pre_run_bundle_sha256`: `4fa0183719493b718ea6dc6fccb32720354befab7049696841e04ccf826b53b4` (55 manifested files, 29 immutable upstream pins, embedded `LP096` C99 SHA `efe7cba95bc70d6ef77d1b8989750fcb6140a18e65ac8b53536bee196198b8dc`).
Dual sequential replay (`stagea5_run1` vs `stagea5_run2`): `diff -qr` exit `0` (**BIT-EXACT**).
Standalone independent verifier (`Tools/check_dielectric_burial_bridge.py`): **`CHECK PASS`** (`max_b1_err = 9.95e-14`, `max_b2_err = 3.84e-13`, `max_b3_err = 2.37e-14`, `ok = true`).

| Gate | Verdict | Key Measured Values vs. Preregistered Thresholds |
|---|---|---|
| **E1** | **PASS** | Single-sphere IEF-PCM (`ε_oil = 1.9685` / `ε_w = 72.4407`): Born `0.559%` / `0.566%`, Onsager `0.416%` / `0.423%`, 60-term Kirkwood `0.196%` / `0.258%` (all `< 2.0%`); `min_eig_S = 0.0363 > 0.01`, `μ ∈ [0.0065, 0.5001]`; 2-solvent `ΔG_o2w(H₂O) = -5.691 < -2.0`, `ΔG_o2w(C₆H₁₂) = +7.096 > +3.0 kcal/mol`, `e_w(H₂O) = -7.978 ≤ e_o(H₂O) = -0.360 ≤ 0`; curved `CliffordCLR` living `<` frozen across all `5/5` water and `5/5` oil radii. |
| **E2** | **FAIL** | **23/24 species passed every sub-clause** and **all 24/24** satisfied `dG_elec_water ≤ dG_elec_oil ≤ 0` (`max e_oil = -2.42e-7`, `max e_water = -5.54e-6 kcal/mol`), `min_eig_S ≥ 0.00301 > 1e-4`, `χ_vdW = 1`, `closure < 1e-12`, `W_cav > 0`, `dG_vdW < 0`, full `E(3) ≤ 7.98e-15 < 1e-11`, `194 vs 386` max leg/net mesh error `= 0.112 kcal/mol` (`< 0.15` on N14 and `< 0.50` on all 24), `Ac-Pyr` `6-31G` opt (`112` steps, `gmax = 4.73e-5 < 5e-5`) & `6-31G(d,p)` SCF (`scf_err = 3.20e-11 < 1e-9`, `|∑q_esp| = 1.39e-17`), and `γ_A5 = 0.01927 < γ_CP = 0.09635`. **Sole failing sub-clause:** legacy ablation `PRO` (`N-methylpyrrolidine`, unused in primary `h_A5`) had raw unclipped `water_ief_mu_max = +0.6048 > 0.55` (all other 23 species, including `Ac_Pyr = 0.5001` and `NMA = 0.5001`, lay inside `[-0.4117, +0.5052]`). |
| **E3** | **PASS** | Repeat RW1988 Table II col a (`N = 14`, 310 K model vs 298 K pH 7 ref): `ρ_s = 0.9813` (asymptotic `p = 5.93e-10`, beats SASA null `0.3366`), **`MAE = 0.885 kcal/mol`** (`< 2.5`; improved from Stage A.4's `1.195`), `mean(Pred − Exp) = +0.511 kcal/mol` (`|.| < 2.0`), `8/8` hydrophobic `> 0`, `5/5` hydrophilic `< 0` (`h = 0`), `4/4` ions `≤ -32.79 < -20.0` (`< min_neutral = -6.163`), peptide proline `h_A5(PRO) = 0.465 < h_A4(PRO) = 0.923` (and `<` same-solver `h_A5_pro_amine = 0.757`). |
| **E4a** | **FAIL** | Locked repeat panel (`1VII, 1CRN, 1PGB`, single-sphere CB): `replace_burial_living` (`h_A5` at `γ_A5`) scored **`57/72`** (`1` pair below `58/72`: `1crn_extended (97, 101)` gap `-0.007`; `0/48` below native per target; beats 200-seed shuffle mean `54.065`, `p = 0.0746`). `h_A5_at_gamma_eff_A3` scored **`56/72`** (`2` pairs below `58/72` on `1CRN`, `0/48` below native, beats shuffle mean `54.025`, `ΔP_R(ext) = +0.554 > +0.5`, `P_R(ext) = -1.259 > P_R(cmp) = -2.588`). Both `h_A5_pro_amine` and `h_A5_pro_amide` scored `58/72` at `γ_A5` and `56/72` at `γ_eff^A3`. |
| **E4b** | **PASS** | 3-PDB all-atom geometry intervention (`1LE1, 1L2Y, 1FSD`, `54` non-GLY): `ρ(h_A5, b_allatom) = +0.4377 > 0.35` (`200`-seed perm `p = 0.0100 ≤ 0.05`, `ρ_partial = +0.440`), beating paired single-sphere `ρ = +0.3299` by `+0.1078`; all 3 folds positive (`1LE1: +0.3586` vs `-0.1793` single-sphere, `1L2Y: +0.0468`, `1FSD: +0.6968`). |
| **E4c** | **PASS** | **Strictly blind 10-protein globular panel (`698` non-GLY):** pooled `ρ(h_A5, b_allatom) = +0.5252 ≥ 0.45`, 200-seed perm **`p = 0.0050 ≤ 0.01`** (`1/201`, beat `200/200` shuffles), size-controlled **`ρ_partial = +0.5147 ≥ 0.35`**, beats paired single-sphere (`+0.4377`, `+0.0876` gain, winning `9/10` folds) and Stage A.3 vapor→water (`+0.4693`, `+0.0559` gain), and `10/10` blind proteins `> 0.20` (`min = +0.3236` on `2CI2`, `max = +0.6519` on `1BTA`). |
| **E4** | **FAIL** | Conjunction `E4a ∧ E4b ∧ E4c` = `False ∧ True ∧ True` = **FAIL** (due solely to `E4a`). |
| **E5** | **PASS** | `Tools/DielectricBurialBridge.lean` compiles cleanly (`-DwarningAsError=true`, `32/32` pure axioms, `0 sorryAx`); `Tools/test_dielectric_burial_bridge.py` `8/8 PASS`; `Tools/check_dielectric_burial_bridge.py` `CHECK PASS` (`< 4e-13`); bit-exact dual replay (`diff -qr` exit `0`). |

---

### Block 2 — Exact Symmetrized IEF-PCM Oil→Water Transfer & RW1988 Breakdown (Living Arm)

All 24 species have strictly negative IEF-PCM electrostatic energies in both solvents (`max e_oil = -2.42e-7`, `max e_water = -5.54e-6 kcal/mol`), eliminating Stage A.4's Still-GB positive-energy failure on `ALA (+0.0044)`, `VAL (+0.0019)`, `ILE (+0.0016)`, `LEU (+0.0110)`, and `PRO (+0.0075)`. The historical water comparator column uses `dG_elec_R6_GB_kcal` from sealed Stage A.3 (`block2_hydration_zero_point.json`), which is the exact water electrostatic leg inherited by Stage A.4 (`hydration_zero_point.py:879`, `oil_water_transfer.py:759`).

Peptide-context proline: `ΔG_o2w(Ac-Pyr) = -0.643 kcal/mol` (`6-31G` 112 steps, `gmax = 4.73e-5`, `6-31G(d,p)` `scf_err = 3.20e-11`, dipole `4.531 D`) minus `ΔG_o2w(NMA) = -3.449 kcal/mol` gives `ΔG_o2w^A5(PRO_pep) = +2.806 kcal/mol` (`h_A5 = 0.465`). Relative to Stage A.4 (`h_A4 = 0.923`), this combines dielectric-solver and analog changes; isolating peptide context under the same IEF-PCM solver compares `h_A5_pro_amine = 0.757` (`+4.570 kcal/mol`) against `h_A5 = 0.465` (`~39%` reduction), while intact `Ac-Pyr` gives `h_A5_pro_amide = 0.000`. Note that `Ac-Pyr − NMA` cancels molecule-level cavity zero-point constants retained by single-molecule analogs.

| Species | `e_oil` (Still-GB → IEF-PCM) | `e_water` (`R6`-GB → IEF-PCM) | `ΔG_o2w` A4 → A5 (kcal/mol) | RW1988 Exp | A5 Resid | `h_A4` → `h_A5` | `194 vs 386` max err | `w_muMax` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `ILE` | `+0.0016` → `-0.0010` | `-0.17` → `-0.22` | `+6.08` → `+6.03` | `+4.92` | `+1.11` | `0.993` → `1.000` | `0.001` | `0.5001` |
| `LEU` | `+0.0110` → `-0.0023` | `-0.08` → `-0.44` | `+6.12` → `+5.77` | `+4.92` | `+0.85` | `1.000` → `0.956` | `0.018` | `0.5052` |
| `VAL` | `+0.0019` → `-0.0009` | `-0.08` → `-0.15` | `+4.99` → `+4.91` | `+4.04` | `+0.87` | `0.815` → `0.814` | `0.005` | `0.5001` |
| `MET` | `-0.1153` → `-0.1394` | `-2.25` → `-2.86` | `+4.26` → `+3.67` | `+2.35` | `+1.32` | `0.696` → `0.609` | `0.006` | `0.5001` |
| `PHE` | `-0.0681` → `-0.0987` | `-2.93` → `-3.74` | `+3.59` → `+2.81` | `+2.98` | `-0.17` | `0.587` → `0.466` | `0.112` | `0.5001` |
| `PRO` (pep) | `—` (`-0.613` / `-0.570`) | `—` (`-9.19` / `-9.60`) | `+5.64` → `+2.81` | `—` | `—` | `0.923` → `0.465` | `0.015` / `0.004` | `0.5001` / `0.5001` |
| `PRO` (amine) | `+0.0075` → `-0.0348` | `-1.45` → `-2.57` | `+5.64` → `+4.57` | `—` | `—` | `0.923` → `0.757` | `0.028` | **`0.6048`** |
| `ALA` | `+0.0044` → `-0.0011` | `-0.16` → `-0.26` | `+2.49` → `+2.39` | `+1.81` | `+0.58` | `0.407` → `0.397` | `0.001` | `0.5002` |
| `CYS` | `-0.1466` → `-0.1524` | `-2.30` → `-2.58` | `+1.87` → `+1.60` | `+1.28` | `+0.32` | `0.306` → `0.265` | `0.008` | `0.5001` |
| `TRP` | `-0.2440` → `-0.2933` | `-6.62` → `-7.88` | `+1.60` → `+0.39` | `+2.33` | `-1.94` | `0.261` → `0.065` | `0.042` | `0.5001` |
| `TYR` | `-0.2033` → `-0.2324` | `-6.44` → `-7.77` | `+0.65` → `-0.65` | `-0.14` | `-0.51` | `0.107` → `0.000` | `0.063` | `0.5001` |
| `THR` | `-0.1558` → `-0.1785` | `-4.56` → `-5.67` | `-0.06` → `-1.15` | `-2.57` | `+1.42` | `0.000` → `0.000` | `0.039` | `0.5001` |
| `SER` | `-0.2016` → `-0.2215` | `-4.99` → `-5.81` | `-1.65` → `-2.45` | `-3.40` | `+0.95` | `0.000` → `0.000` | `0.003` | `0.5001` |
| `HIS` | `-0.5038` → `-0.4912` | `-9.01` → `-9.79` | `-3.10` → `-3.89` | `-4.66` | `+0.77` | `0.000` → `0.000` | `0.067` | `0.5001` |
| `GLN` | `-0.6463` → `-0.6040` | `-10.26` → `-10.71` | `-3.96` → `-4.45` | `-5.54` | `+1.09` | `0.000` → `0.000` | `0.004` | `0.5001` |
| `ASN` | `-0.7669` → `-0.7047` | `-11.08` → `-11.26` | `-5.92` → `-6.16` | `-6.64` | `+0.48` | `0.000` → `0.000` | `0.042` | `0.5001` |
| `ASP/GLU/LYS/ARG` | `-20.47..-16.50` | `-83.78..-57.20` | `-59.40..-32.79` | `—` | `—` | `0.000` | `0.015..0.046` | `0.5001..0.5002` |

`living` vs. `frozen` sensitivity in Blocks 2–3: as pre-registered, atomic-radius/bulk-cavity differences remain `~1e-9` (`replace_burial_living` and `replace_burial_frozen` are identical to 6+ digits; no living-vs-frozen protein-transfer advantage is claimed).

---

### Block 3A — Locked Repeat Protein Panel (`1VII`, `1CRN`, `1PGB`, Single-Sphere CB)

| Arm | `γ` (kcal/mol/Å²) | Static Wins | Below Native | Mean Gap | `P_R` (ext) | `P_R` (cmp) | `P_R` (nat) |
|---|---:|---:|---|---:|---:|---:|---:|
| `baseline` | `0.00000` | `58/72` | `0/0/0` | `+7.804` | `-1.813` | `-3.050` | `-0.227` |
| `replace_burial_living` (`h_A5`) | `0.01927` | `57/72` | `0/0/0` | `+7.196` | `-1.857` | `-3.088` | `-0.333` |
| `replace_burial_frozen` (null) | `0.01927` | `57/72` | `0/0/0` | `+7.196` | `-1.857` | `-3.088` | `-0.333` |
| `h_A5_pro_amine_at_gamma_A5` | `0.01927` | `58/72` | `0/0/0` | `+7.253` | `-1.850` | `-3.084` | `-0.330` |
| `h_A5_pro_amide_at_gamma_A5` | `0.01927` | `58/72` | `0/0/0` | `+7.104` | `-1.869` | `-3.095` | `-0.338` |
| `h_A4_at_gamma_A5` | `0.01927` | `58/72` | `0/0/0` | `+7.406` | `-1.809` | `-3.055` | `-0.299` |
| `h_A3_at_gamma_A5` | `0.01927` | `56/72` | `0/0/0` | `+6.758` | `-1.941` | `-3.151` | `-0.381` |
| `shuffled_h_null_at_gamma_A5` (200) | `0.01927` | `54.065` mean | — | — | `-1.909` | `-3.124` | — |
| `h_A5_at_gamma_eff_A3` | `0.05191` | `56/72` | `0/0/0` | `+8.651` | `-1.259` | `-2.588` | `+0.101` |
| `h_A5_pro_amine_at_gamma_eff_A3` | `0.05191` | `56/72` | `0/0/0` | `+8.806` | `-1.239` | `-2.576` | `+0.109` |
| `h_A5_pro_amide_at_gamma_eff_A3` | `0.05191` | `56/72` | `0/0/0` | `+8.404` | `-1.291` | `-2.607` | `+0.088` |
| `h_A4_at_gamma_eff_A3` | `0.05191` | `58/72` | `0/0/0` | `+9.218` | `-1.129` | `-2.498` | `+0.193` |
| `stageA3_h_at_gamma_eff_A3` (anchor) | `0.05191` | `54/72` | `0/0/0` | `+7.473` | `-1.485` | `-2.757` | `-0.028` |
| `stageA2_h_at_gamma_eff_A3` (anchor) | `0.05191` | `58/72` | `0/0/0` | `+9.335` | `-0.588` | `-2.040` | `+0.718` |
| `stageA_unbalanced_reference` (anchor) | `0.20113` | `60/72` | `0/0/3` | `+20.428` | `+5.028` | `+2.519` | `+5.323` |
| `shuffled_h_null_at_gamma_eff_A3` (200) | `0.05191` | `54.025` mean | — | — | `-1.397` | `-2.685` | — |

Exact pair flips vs `h_A4`: every flipped pair belongs to `1CRN` (which contains **zero `TRP`**, so tryptophan contributes `0.0`). At `γ_A5`, `1crn_extended (97, 101)` flipped (`+0.697 → -0.007`, where `PRO` contributed `-0.609` of the `-0.703` gap change). At `γ_eff^A3`, `1crn_extended (88, 0)` (`+0.684 → -0.767`, dominated by `PRO` and `TYR`) and `(97, 101)` (`+0.727 → -1.167`) flipped.

---

### Block 3B — All-Atom vs. Single-Sphere Core Burial (3-PDB Intervention & Strictly Blind 10-PDB Panel)

#### Pooled Scale Comparison

Explicit control disclosure: while all-atom geometry strictly outperforms single-sphere geometry across every scale on both panels, primary peptide-context `h_A5_living` does **not** beat every scale control — intact amide `h_A5_pro_amide` (`+0.5297` all-atom, `+0.4612` single-sphere) wins the blind 10-PDB pooled comparison, and Stage A.4 `h_A4_living` (`+0.4639`) wins the 3-PDB all-atom comparison.

| Scale | 3-PDB All-Atom `ρ` (`p_shuf`) | 3-PDB Sphere `ρ` (`p_shuf`) | 3-PDB All-Atom `1LE1 / 1L2Y / 1FSD` | Blind 10-PDB All-Atom `ρ` (`p_shuf`, `ρ_partial`) | Blind 10-PDB Sphere `ρ` (`ρ_partial`) |
|---|---:|---:|---|---:|---:|
| **`h_A5_living` (primary)** | `+0.4377` (`0.0100`) | `+0.3299` (`0.0348`) | `+0.3586 / +0.0468 / +0.6968` | `+0.5252` (`0.0050`, `+0.5147`) | `+0.4377` (`+0.4371`) |
| `h_A5_pro_amine` | `+0.4194` (`0.0100`) | `+0.2973` (`0.0498`) | `+0.3586 / +0.0468 / +0.6968` | `+0.5213` (`0.0050`, `+0.5103`) | `+0.4315` (`+0.4309`) |
| `h_A5_pro_amide` (`h(PRO)=0`) | `+0.4306` (`0.0100`) | `+0.4046` (`0.0100`) | `+0.3586 / +0.0808 / +0.6968` | **`+0.5297`** (`0.0050`, **`+0.5212`**) | **`+0.4612`** (`+0.4604`) |
| `h_A4_living` | **`+0.4639`** (`0.0100`) | `+0.3331` (`0.0299`) | `+0.3586 / +0.1134 / +0.7610` | `+0.5225` (`0.0050`, `+0.5124`) | `+0.4326` (`+0.4341`) |
| `h_A3_living` (vap→wat) | `+0.2687` (`0.1045`) | `+0.1728` (`0.2090`) | `None / -0.0360 / +0.5146` | `+0.4693` (`0.0050`, `+0.4576`) | `+0.3886` (`+0.3901`) |
| `h_A2_living` | `+0.4550` (`0.0149`) | `+0.3374` (`0.0249`) | `+0.6828 / -0.0682 / +0.7365` | `+0.5177` (`0.0050`, `+0.5121`) | `+0.4215` (`+0.4230`) |
| `h_A_living` | `+0.3976` (`0.0199`) | `+0.2920` (`0.0498`) | `+0.7012 / +0.1794 / +0.4817` | `+0.5063` (`0.0050`, `+0.5150`) | `+0.4443` (`+0.4619`) |

#### Per-Protein Strictly Blind 10-PDB Breakdown (`698` Non-GLY)

| PDB | Fold | Method / Assembly (`REMARK 350`) | Non-GLY | `h_A5` All-Atom `ρ` | `h_A5` Sphere `ρ` | All-Atom Gain `Δρ` | `h_A4` All-Atom `ρ` | `h_A3` All-Atom `ρ` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `1BTA` | $\alpha/\beta$ | NMR single / Monomeric | `84` | **`+0.6519`** | `+0.5040` | `+0.1479` | `+0.6710` | `+0.5890` |
| `1R69` | All-$\alpha$ | X-ray / Monomeric | `58` | **`+0.6272`** | `+0.5522` | `+0.0750` | `+0.6372` | `+0.6118` |
| `1UBQ` | $\alpha/\beta$ | X-ray / Monomeric | `70` | **`+0.6092`** | `+0.4955` | `+0.1137` | `+0.5851` | `+0.5336` |
| `1MJC` | All-$\beta$ | X-ray / Monomeric | `59` | **`+0.5873`** | `+0.6569` | `-0.0695` | `+0.6044` | `+0.4893` |
| `1SHG` | All-$\beta$ | X-ray / Monomeric | `55` | **`+0.5313`** | `+0.4818` | `+0.0496` | `+0.5157` | `+0.4504` |
| `1TIT` | All-$\beta$ | NMR single / Monomeric | `82` | **`+0.4940`** | `+0.3981` | `+0.0959` | `+0.4404` | `+0.3824` |
| `1RIS` | $\alpha+\beta$ | X-ray / Tetrameric (1 chain) | `94` | **`+0.4880`** | `+0.3453` | `+0.1427` | `+0.5018` | `+0.4768` |
| `1ENH` | All-$\alpha$ | X-ray / Monomeric | `53` | **`+0.4528`** | `+0.4104` | `+0.0424` | `+0.4185` | `+0.2613` |
| `2ABD` | All-$\alpha$ | NMR M1 / Monomeric | `81` | **`+0.4315`** | `+0.3926` | `+0.0389` | `+0.4835` | `+0.4278` |
| `2CI2` | $\alpha+\beta$ | X-ray I / Hexameric (1 chain) | `62` | **`+0.3236`** | `+0.2186` | `+0.1050` | `+0.2826` | `+0.3339` |
| **Pooled** | All 10 | 8 Monomeric + 2 Oligomeric | **`698`** | **`+0.5252`** | `+0.4377` | **`+0.0876`** | `+0.5225` | `+0.4693` |

---

### Formal Lean 4 Proofs & Cryptographic Receipts

- **Lean 4 (`Tools/DielectricBurialBridge.lean`):** `32/32` theorems compiled with `lake env lean -DwarningAsError=true` (`0` warnings, `0 sorryAx`, strictly `[propext, Classical.choice, Quot.sound]`, saved in `docs/audits/dielectric-burial-bridge/axioms.txt`). Proves exact spherical-cap Coulomb antiderivative derivative & Gaussian self-width matching ($c_{\text{self}} = \sqrt{4\pi}$), conditional analytical Neumann–Poincaré/Kirkwood ($l=0,1,\dots$) spectral laws, unconditional non-positivity of the discretized clipped IEF-PCM energy, single-cavity dielectric antitonicity, the explicit exact tetrahedral Still-GB positive-energy methane counterexample (`stillGB_methane_energy_pos`), peptide-context proline additivity, conditional all-atom burial $[0, 1]$ bounds/monotonicity, and upstream conjunction with `LP095`. Finite-mesh SPD, raw eigenvalue bounds, and two-cavity water $\le$ oil ordering are numerical gates verified in Gates E1–E2.
- **File SHA-256 Receipts:**
  - `Tools/DielectricBurialBridge.lean`: `4dbee5c253ca14977b0d581b7371d1f59a3dd79e6c6185d931f048b2286f68d7`
  - `Tools/dielectric_burial_bridge.py`: `f0f5bea31457d523297e7f3ad1257dfe181de349c65160c4c4068fb88a9e2133`
  - `Tools/check_dielectric_burial_bridge.py`: `82854add4550328916e09b0838a5438c6d11e38fb5f7c98c6b4f116672e5f858`
  - `Tools/test_dielectric_burial_bridge.py`: `44f22fe8e71c8bfffcf70ea92fabc2eafda75361bd8a4020798ea4bc10cab1fd`
  - `docs/audits/dielectric-burial-bridge/protocol.md`: `c5b7eaf7ab6f6c9e3677550b6d24f60b089c813fe2efe9ef48f5c145990caa41`
  - `docs/audits/dielectric-burial-bridge/axioms.txt`: `f7cc804dbc3d297f7246b3bf52d723d8ae5463c0f06b1df8f547215c2d8475d6`
  - `docs/audits/dielectric-burial-bridge/source.json`: `d0dff820f51ab293b19e65a9db259bccfd524837ad7cf2d660580f050ea613d4`
  - `docs/audits/dielectric-burial-bridge/block1_iefpcm_solvents.json`: `0362504242f4db8e07eee9f629b28ad5922c309f1e3b0663a11bee4ae20b064a`
  - `docs/audits/dielectric-burial-bridge/block2_iefpcm_aa.json`: `ed636b77a8e61f3588b7a66b3b8ef8933cf1e87b31a6ec9e47d4f21c6c913f26`
  - `docs/audits/dielectric-burial-bridge/block3_burial_and_transfer.json`: `1af4863b5a4368a422b724070ad2ce3948a7bbdf785a56ee5100df5e61cf602c`
  - `docs/audits/dielectric-burial-bridge/summary.json`: `cb9abf9a1705b542b7cf1c0fa73167d9a1b03d6c0418426eea62292836be5d7e`

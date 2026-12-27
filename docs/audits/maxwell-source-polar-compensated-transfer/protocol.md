---
doc_id: foundation-maxwell-source-polar-compensated-transfer-protocol-001
version: 1.0.0
last_updated: 2026-12-26
status: preregistered
author: Antigravity
contributors: []
parent_docs:
  - doc_id: foundation-signed-amphipathic-living-transfer-results-001
    relationship: extends
  - doc_id: foundation-smooth-dielectric-allatom-bridge-results-001
    relationship: follows
child_docs: []
related_docs: []
domain: intelligence
sub_domain: coherence_lattice
keywords: [CliffordCLR, Maxwell-boundary-stress, solute-source-partition, polar-compensation, hydrogen-bond, salt-bridge, amphipathic, living-lattice, stageA8]
last_sync: 2026-12-26
sync_notes: Pre-run preregistered protocol for Rung 31 Stage A.8 — Maxwell Boundary-Stress Solute-Source Partitioning & Living CliffordCLR Internal Polar Compensation.
---

# Rung 31 Stage A.8 — Pre-Registered Protocol: Maxwell Boundary-Stress Solute-Source Partitioning & Living `CliffordCLR` Internal Polar Compensation

## 1. Scientific Motivation & Hypotheses (Zero Free Parameters, Living Lattice `dK/dt ≠ 0`)

Sealed Stage A.7 (`2e13f4fd06e449a63a8b04b773d73509f88d646b`, `docs/audits/signed-amphipathic-living-transfer/`) delivered two clean successes (`G1 = PASS` living curved-interface `CliffordCLR`, cutting 4-alkane MAE by `41.5%`; `G4b = PASS 9/9` on a strictly blind monomeric 10-PDB panel via continuous signed transfer energy `s_A7_signed_css`) alongside two crisp, concrete physical failures:
1. Assigning `QM-SCRF` electrostatic energy $\frac{1}{2}\Phi_{\text{sol}}(r_t) q_{\text{ind}}(r_t)$ to the outer surface-patch owner allowed the long-range $+1$ Born potential of `LYS.NZ` and `ARG` guanidinium to spill onto nearby hydrocarbon stem tesserae (`LYS.CD = -0.1270, CE = -0.1912`; `ARG.CG = -0.0281, CD = -0.1254`), while unscaled per-atom Phase 5 scored `57/72` (1 pair shy of whole-residue `58/72`) and blind per-atom intensive `ρ(σ_a, b_a) = +0.3462` missed `0.35` by `0.0038`.
2. Replacing both `burial` and `polar_fwd_sc` in Phase 5 with uncompensated raw oil-to-water transfer (`replace_burial_and_polar_sc_signed_living_diag`) dropped static recognition to `47/72` (1 decoy below native on `1VII`), motivating a direct controlled test of whether internal hydrogen-bond and salt-bridge compensation rescues buried polar/ionic transfer.

Stage A.8 tests **both hypotheses directly, independently, and jointly** with **ZERO continuous fitted parameters, ZERO neural networks, ZERO empirical rotamer/max-ASA tables, ZERO `SSBOND` header peeking, and strictly living `CliffordCLR` (`dK/dt ≠ 0`) physics paired against explicit frozen static (`dK/dt = 0`) and wrong-chemistry controls**:

- **Hypothesis 1 (`H1` — Maxwell-Inspired Squared Surface-Charge Density & Solute-Group Electric-Field Attribution, `MaxStress+E2`):**
  On any molecular cavity boundary $\partial \Omega$ with sealed Stage A.6 continuous-density `QM-SCRF` induced polarization charges $q_{\text{ind}}(r_t) = (Q_{\text{rf}} \Phi_{\text{sol}})_t$ and tessera areas $W_t$ (under the sealed Stage A.6 IEF-PCM potential convention, noting $G_{\text{QM-SCRF}}$ includes electronic distortion energy), we define a conservative conductor-limit Maxwell-inspired squared surface-charge density boundary weight (omitting tangential-field dielectric terms; strictly scale-invariant under uniform nonzero scaling of $q_{\text{ind}}$):
  $$w_t^{\text{Max}} = \frac{q_{\text{ind}}(r_t)^2}{W_t} \ge 0, \qquad g_t^{\text{Max}} = G_{\text{QM-SCRF}} \cdot \frac{w_t^{\text{Max}}}{\sum_u w_u^{\text{Max}}} \le 0.$$
  Each tessera's stress-weighted energy $g_t^{\text{Max}}$ is attributed to heavy-atom solute source groups $I$ (heavy atom + its element-aware covalently bonded hydrogens, using sealed Stage A `q_lowdin`) in proportion to each group's normalized squared local electric field at $r_t$ (dropping intergroup cross terms):
  $$\mathbf{E}_I(\mathbf{r}_t) = \sum_{a \in I} q_a^{\text{Löwdin}} \frac{\mathbf{r}_t - \mathbf{R}_a}{|\mathbf{r}_t - \mathbf{R}_a|^3}, \qquad f_{I}(r_t) = \frac{|\mathbf{E}_I(\mathbf{r}_t)|^2}{\sum_J |\mathbf{E}_J(\mathbf{r}_t)|^2}, \qquad G_{\text{elec}, I} = \sum_t g_t^{\text{Max}} f_I(r_t).$$
  - **Exact conservation, conditional sign & zero-field isolation:** $\sum_I G_{\text{elec}, I} = G_{\text{QM-SCRF}}$ identically (leaving all 24 whole-molecule transfer energies **bit-identical** to Stage A.7), $G_{\text{elec}, I} \le 0$ whenever $G_{\text{QM-SCRF}} \le 0$, strictly `E(3)+reflection` invariant, and identically $0$ for any neutral group with $\mathbf{E}_I(\mathbf{r}_t) \equiv \mathbf{0}$ (while neutral groups with nonzero multipole fields still receive local dipolar share).
  - **Analog extensive vs. intensive per-atom predictors:** Alongside intensive surface density $\sigma_a = \Delta G_a / A_{\text{heavy}}(a)$ (area-weighted over `SYMMETRY_ORBITS`), we report the orbit-averaged **analog extensive per-atom energy** $\Delta G_a^{\text{orb}} = \frac{1}{|O(a)|}\sum_{b \in O(a)} \Delta G_b = \sigma_a^{\text{orb}} \bar{A}_{O(a)}$ ($\sum_a \Delta G_a^{\text{orb}} = \Delta G_{\text{mol}}$). Note: relative to an analog reference area $A_{\text{analog}}$, $\Delta G_a$ is the exact conjugate to fractional burial $1 - A_{\text{folded}}/A_{\text{analog}}$; in real proteins where measured burial uses the isolated-residue reference $b_a = 1 - A_{\text{folded}}/A_{\text{self}}$ (whose exact conjugate is $\sigma_a A_{\text{self}}$), $\Delta G_a^{\text{orb}}$ serves as a clean analog-reference extensive predictor that avoids the $1/A_{\text{heavy}}$ rank distortion on buried `5–11 Å²` quaternary carbons.
  - **Two-step ablation ladder:** Compare `A7_tess` ($\frac{1}{2}\Phi q$ by tessera owner) → `MaxStress_tess` ($q^2/W$ by tessera owner) → primary `MaxStress+E2` ($q^2/W$ attributed by $|\mathbf{E}_I|^2$).

- **Hypothesis 2 (`H2` — Living `CliffordCLR` Internal Hydrogen-Bond & Salt-Bridge Compensation for Buried Polar/Ionic Side-Chain Atoms):**
  For any polar side-chain heavy atom $a$ (`N, O, S` with $\sigma_a < 0$ and standard IUPAC pH 7.0 donor/acceptor valency) and any non-self ($i \ne j$) chemically complementary partner $b$ (donor $\leftrightarrow$ acceptor, including backbone `N` [non-`PRO`], backbone `O`, and polar/ionic side-chain `N, O, S` — excluding disulfide `CSS.SG` and thioether `MET.SD`):
  - Exact zero-parameter water-exclusion radii from sealed Stage A living `R_vdW`:
    $$d_{\text{lo}}(a,b) = R_{\text{vdW}}(a) + R_{\text{vdW}}(b), \qquad d_{\text{hi}}(a,b) = d_{\text{lo}}(a,b) + 2 R_w.$$
  - Smooth $C^1$ cosine solvent-exclusion switch $s_{ab}(d) \in [0, 1]$ on $[d_{\text{lo}}, d_{\text{hi}}]$.
  - **Living `CliffordCLR` H-bond phase-transition satisfaction (`dK/dt ≠ 0`):** With sealed bulk water parameters $(r_{\text{bulk}} = 6, c_{\text{bulk}} = 5/6, K_{\text{bulk}}, V_{\text{bulk}} < 0)$, local support $c_{\text{loc}} = c_{\text{bulk}} s_{ab}$ relaxes dynamically to $K_{\text{eq}}(c_{\text{loc}}, r_{\text{bulk}})$:
    $$h_{ab}^{\text{living}} = \max\!\left(0,\, \frac{V(K_{\text{eq}}(c_{\text{loc}}),\, c_{\text{loc}},\, r_{\text{bulk}})}{V_{\text{bulk}}}\right) \in [0, 1],$$
    snapping strictly to zero below the exact `CliffordCLR` critical threshold $s_{\text{crit}} = 4 / (r_{\text{bulk}} c_{\text{bulk}}) = 4/5 = 0.80$ (yielding $d_{\text{crit}}(\text{N–O}) = 4.081\text{ Å}$ and half-strength $d_{1/2}(\text{N–O}) = 3.65\text{ Å}$ with **zero fitted parameters**).
  - **Frozen static control (`dK/dt = 0`):** $h_{ab}^{\text{frozen}} = \max(0, V(K_{\text{bulk}}, c_{\text{loc}}, r_{\text{bulk}}) / V_{\text{bulk}}) \le h_{ab}^{\text{living}}$ (proved in Lean 4 conditional on variational energy ordering $V_{\text{liv}} \le V_{\text{frz}}$; note protein scoring uses locally adaptive equilibrium $K_{\text{eq}}(c_{\text{loc}})$ with distance-only chemical contact proxy without angular or coordination-capacity limits, paired with separate RK4 ODE validation in Block 1).
  - **Independent-partner union:** $I_a = 1 - \prod_{b \in \mathcal{P}(a)} (1 - h_{ab}) \in [0, 1]$.
  - **Unified folding transfer free energy relative to the isolated-residue exposed reference (`ΔE_fold`):**
    $$\Delta E_{\text{fold}} = -\sum_{\sigma_a \ge 0} \sigma_a \, A_{\text{buried}}(a) \;+\; \sum_{\sigma_a < 0} |\sigma_a| \, (1 - I_a) \, A_{\text{buried}}(a), \qquad A_{\text{buried}}(a) = \max(0, A_{\text{self}}(a) - A_{\text{folded}}(a)).$$
    *(Note: negative-$\sigma$ carbon atoms such as `ARG.CZ` or carboxyl/amide carbons carry no H-bond valency and remain conservatively uncompensated with $I_a \equiv 0$; their share of total polar burial penalty is reported transparently.)*
  - **Explicit matched causal controls:** (i) uncompensated `I ≡ 0` (exact single-factor baseline), (ii) frozen static H-bond `I = I_frozen` (`dK/dt = 0`), (iii) wrong-chemistry apolar carbon-crowding null `I = I_apolar_ctrl` (pairing polar atoms against `i ≠ j` carbon atoms `el == 'C'` at `R_vdW(a)+R_vdW(C)` — noting dense carbon crowding can saturate near `I ≈ 1`, so mean `I` per arm is reported), and (iv) **partner-matched incompatible same-polarity null**:
    - In Phase 5 (`I_same_pol`): amphiprotic (`D∩A`: `SER/THR/TYR/HIS`) focal atoms AND amphiprotic partners are held **identical** between `living` and `same_pol`, reversing strictly pure-donor (`D\A`) ↔ pure-acceptor (`A\D`) polarity into pure-donor ↔ pure-donor and pure-acceptor ↔ pure-acceptor (matching partner availability without dropping amphiprotic partners!).
    - In blind real-protein `G4c.2` (`I_pure_comp` vs `I_pure_same_pol`): evaluated strictly on buried pure donors (`D\A`) and pure acceptors (`A\D`) against **pure-only** partners (`D\A ↔ A\D` vs `D\A ↔ D\A, A\D ↔ A\D`), excluding amphiprotic partners from BOTH sides and reporting pure-donor, pure-acceptor, and partner-pool splits separately!

---

## 2. Immutable Upstream Pins (70 Files) & Strictly Blind Stage A.8 10-PDB Panel

All 55 pinned upstream inputs from Stage A.7 plus all 5 sealed Stage A.7 JSONs (`source.json`, `block1_living_curved_clr.json`, `block2_amphipathic_clr_aa.json`, `block3_signed_protein_transfer.json`, `summary.json`) plus 10 brand-new strictly blind biologically monomeric globular PDB structures (`experiments/lattice_physics/data/pdb_stageA8_blind10_v1/`, `977` retained non-GLY residues / `4,063` side-chain heavy atoms, `5` high-res X-ray `1.04–1.80 Å` + `5` solution NMR, `10/10` `REMARK 350 AUTHOR DETERMINED BIOLOGICAL UNIT: MONOMERIC`, `0` non-water `HETATM` ligands, `0` missing heavy atoms across all retained residues [disclosing that `1TEN` has incomplete N-terminal `ARG A 802` per `REMARK 470`, cleanly excluded by both parsers], `0` chain breaks, `Rg/(2.2 N^0.38) ∈ [0.932, 1.065]`, symmetric `difflib.SequenceMatcher` max `0.368` within panel and `0.337` vs all `33` prior PDBs + Phase 5 with local-alignment max `8/13` identities — zero homologs; disclosing that `2VIK` [villin 14T] and Phase 5 `1VII` [villin headpiece] are non-overlapping domains of chicken villin `UniProt P02640`):

- `1HCD` (NMR, `105` non-GLY, β-trefoil) — `473be78ded15ea86eca8e783a4772b0ddf8f446cea718ff397f65273261af92a`
- `1I2T` (X-ray `1.04 Å`, `58` non-GLY, all-α) — `ba142fe8e9de141d5f1ec378f71c761cd158513f789c490322de606b89e60fb6`
- `1JLI` (NMR, `111` non-GLY, 4-helix bundle, `1` SS) — `5936ed42940da60ff200ff2aaba6d8a8666e31f2ea9559bc783c9590ae2444fb`
- `1PBA` (NMR, `79` non-GLY, α/β activation domain) — `605d6a22d046c7ab2dfaa7714fc3b3f68c99074e15997796bb381c35ffc54114`
- `1T2I` (X-ray `1.10 Å`, `88` non-GLY, RNase Sa α+β, `1` SS) — `74470ef13aa41c801a956ef8ddf8a94346f62428da8b41ac05954bf35c8aa29e`
- `1TEN` (X-ray `1.80 Å`, `84` non-GLY, FnIII all-β) — `00dc6b9229ec17236e9f233ec515988494a10e6c8dc075b72d0eea6b567e21a5`
- `2CHF` (X-ray `1.80 Å`, `119` non-GLY, CheY α/β) — `031290783d7f697723ae00c21868e0d2273814639423138df86db2067c9b25ca`
- `2HQI` (NMR, `68` non-GLY, MerP α+β, `1` SS) — `ded5bd1857e3a59760f0964b9d6900049a41845211e0fa6007f51d1372629d67`
- `2LZM` (X-ray `1.70 Å`, `153` non-GLY, T4 lysozyme) — `8778a820467fc269f162e5b5924149bf25390ce155a82471e6e3918d73eaf388`
- `2VIK` (NMR, `112` non-GLY, Villin 14T α+β) — `ee6adc3f329d9937c9898ef0877ef18ffd6f03cf5a41c4e537a9efcc1ab074c2`

Zero burial, SASA, H-bond, or transfer computations were run on `pdb_stageA8_blind10_v1/` prior to the clean pre-run Git lock commit.

---

## 3. Exact Pre-Registered Acceptance Gates (`G1–G5`)

Deterministic fresh permutation seed family: `SHUFFLE_SEEDS_A8 = 3601..3800` (`200` seeds).

### Gate `G1` — Living `CliffordCLR` Curved Cavity & Internal H-Bond Phase-Transition Physics
1. Exact Stage A.7 Block 1 living curved-cavity anchor (`< 1e-12` error across sphere sweep, RK4 ODE at `R = 4.0 Å`, and 2-solvent `H2O / C6H12`).
2. Living `CliffordCLR` internal H-bond sweep across `N–O, O–O, N–N, S–O`: `h_living(d) == 1.0` for `d ≤ d_lo`, `h_living(d) == 0.0` for all `d ≥ d_crit` (`s ≤ 0.80`), monotone non-increasing, and strict variational dominance `h_living(s) > h_frozen(s)` at all interior points `s ∈ {0.82, 0.85, 0.90, 0.95}` (`h_living ≥ h_frozen` everywhere).
3. Living `CliffordCLR` RK4 ODE (`dK/dt ≠ 0`, `dt = 0.5`, `steps = 2400`) at stretched H-bond `s = 0.90` (`c_loc = 0.75`): `K_end_err < 1e-8`, monotone Lyapunov descent `max_step_dF ≤ 1e-12`; and at subcritical `s = 0.75` (`c_loc = 0.625`): `K_eq == 0`, `k_end < 1e-6`, `h_living == 0`.
4. Exact partner-union bounds (`0 ≤ I_a ≤ 1`) and compensated polar energy boundary identities (`I=0 → σ A_f`, `I=1 → σ A_s`, exact fold penalty `|σ|(1-I)(A_s-A_f) ≥ 0` to `< 1e-13`).

### Gate `G2` — 24-Species `MaxStress+E2` Per-Atom Solute-Source Attribution
1. Exact Stage A.7 molecular anchor reproduction across all `24/24` species (`living`, `planar`, `frozen` `< 1e-11 kcal/mol`).
2. Exact heavy-group (`23/23`) and symmetry-orbit (`20/20`) conservation for both `σ_a` (`∑ σ_a A_a == ΔG_mol`) and extensive `ΔG_a^orb` (`∑ ΔG_a^orb == ΔG_mol`) (`< 1e-12 kcal/mol`), AND strict non-positivity of every heavy group's water & oil electrostatic attribution (`max_group_elec_w ≤ 1e-15`, `max_group_elec_o ≤ 1e-15` across all `23` heavy-bearing species).
3. Exact `E(3) + reflection` invariance across all `6` `E3_SPECIES` (`< 1e-10` on both `σ_a` and `ΔG_a^orb`).
4. **5/5 Amphipathic Physical Sign Checks (area-weighted conservative core/stem density $\bar{\sigma}_S = \sum_{a \in S} \Delta G_a / \sum_{a \in S} A_a > 0$, polar tip `< 0`):** `TYR` (ring `CB..CZ > 0`, `OH < 0`), `TRP` (indole carbons `> 0`, `NE1 < 0`), `THR` (`CG2 > 0`, `CB+CG2 > 0`, `OG1 < 0`), `LYS` (butyl stem `CB..CE > 0` both area-weighted and unweighted, `NZ < 0`), `ARG` (propyl stem `CB..CD > 0` both area-weighted and unweighted, guanidinium `< 0`).
5. Disulfide separation: `CSS.SG > 0 > CYS.SG` (`σ` and `ΔG`) and `CSS_half_dG > CYS_dG`.
6. Spillover elimination vs Stage A.7: `LYS` and `ARG` unweighted stem mean `σ` both strictly exceed Stage A.7 `A7_tess` and are strictly positive.

### Gate `G3` — Upgraded Phase 5 (`1VII, 1CRN, 1PGB`): Causal Tests of `H1` (`G3a`) and `H2` (`G3b`)
*Scope disclosure:* Phase 5 (`1VII, 1CRN, 1PGB`) is a reused 3-target development benchmark (zero H2 arms were run on Phase 5 prior to drafting this protocol). Passing `G3b` (`≥ 55/72`, below the `58/72` sealed baseline) certifies causal rescue above uncompensated `47/72`, NOT superiority over the baseline or a blind test of H2 energetics. Moreover, the living-vs-frozen subchecks (`G3a.4`, `G3b.3`, `G4c.3`) are **descriptive / mathematical consistency checks** — no Stage A.8 gate certifies living over frozen at the protein level, and we pre-commit to reporting the exact sign/direction of living vs. frozen on every protein metric.

- **`G3a` (Hypothesis 1 — `burial`-only replacement, keeping `polar_fwd_sc` intact):**
  1. Exact Stage A.7 `A7_tess` anchor reproduction (`57/72`, `stageA7_phase5_h1_anchor_err < 1e-12`).
  2. Primary `H1_burial_only_A8_maxwell_e2_living`: `wins ≥ 58/72` (rescuing Stage A.7's `57/72`), `0/48` decoys below native on all 3 targets, beats its 200-seed 89-atom-type shuffle mean (exact integer).
  3. Rescaled `H1_burial_only_A8_maxwell_e2_living_at_gamma_eff_A3`: `wins ≥ 58/72`, `0/48` below native, 200-seed shuffle `p ≤ 0.05`, breathing `ΔP_R(ext) > +0.50` and `P_R(ext) > P_R(cmp)`.
  4. Descriptive living-vs-frozen sensitivity check: `|gap(living) - gap(frozen)| > 0.10` (pre-committed to report direction explicitly).
- **`G3b` (Hypothesis 2 — Unified Signed Transfer + Living `CliffordCLR` Internal Polar Compensation, replacing BOTH `burial` AND `polar_fwd_sc`):**
  1. Exact Stage A.7 uncompensated anchor reproduction (`47/72`, `decoys_below_native == {"1crn": 0, "1pgb": 0, "1vii": 1}`, `stageA7_phase5_h2_anchor_err < 1e-12`).
  2. Primary `H2_both_compensated_A8_living_clr` (`ΔE_fold` with `I = I_living`): strictly beats BOTH uncompensated baselines (`wins > H2_both_uncompensated_A7_tess_anchor` AND `wins > H2_both_uncompensated_A8_foldDelta`), achieves `wins ≥ 55/72`, `0/48` decoys below native on all 3 targets, and beats its 200-seed 89-atom-type shuffle null (`wins > mean_null`, `p ≤ 0.05`).
  3. **Causal chemistry controls:** `H2_both_compensated_A8_living_clr` strictly beats wrong-chemistry apolar crowding (`wins > H2_both_apolar_crowd_ctrl_living`), strictly beats partner-matched incompatible same-polarity compensation (`wins > H2_both_same_polarity_ctrl_living`), and matches or exceeds frozen static H-bond compensation (`wins ≥ H2_both_compensated_A8_frozen_clr`, descriptive tie-tolerant check — direction reported explicitly).
- **`G3 = G3a ∧ G3b`** (with `G3a` and `G3b` reported separately).

### Gate `G4` — 5 Disjoint PDB Panels (`43` PDBs, `3,565` non-GLY), Centered on Strictly Blind Stage A.8 10-PDB (`977` non-GLY)
- **`G4a` (Non-Blind Repeat Stage A.7 10-PDB Per-Atom Rescue, `4,016` atoms):**
  - Under `MaxStress+E2` on deposited structures: analog-extensive `ρ(ΔG_a, b_a) ≥ 0.40` (`ρ_partial_depth ≥ 0.30`, depth-stratified 200-seed perm `p ≤ 0.01`) AND intensive `ρ(σ_a, b_a) ≥ 0.35` (`ρ_partial_depth ≥ 0.30`, depth-stratified perm `p ≤ 0.01`, strictly beating Stage A.7 `A7_tess` `+0.3462`).
- **`G4b` (Strictly Blind Stage A.8 Monomeric 10-PDB — Residue Replication & Per-Atom Blind Test, `977` non-GLY):**
  - Residue-level replication (`s_A8_signed_css`): deposited `ρ ≥ 0.45`, perm `p ≤ 0.01`, size-controlled `ρ_partial ≥ 0.35`, beats single-sphere (deposited & rebuilt) & disulfide-matched clipped (`h_A8_clipped_living` with CSS enabled on both) & vapor→water (`h_A3`), rebuilt burial fidelity `ρ ≥ 0.85` (`> sphere`), `min_pdb ≥ 0.20`.
  - Per-atom blind test (`MaxStress+E2`):
    - Analog-extensive `ΔG_a`: deposited `ρ(ΔG_a, b_a) ≥ 0.40`, `ρ_partial_depth ≥ 0.30`, unrestricted perm `p ≤ 0.01`, depth-stratified perm `p ≤ 0.01`.
    - Intensive `σ_a`: deposited `ρ(σ_a, b_a) ≥ 0.35`, `ρ_partial_depth ≥ 0.30`, depth-stratified perm `p ≤ 0.01`, strictly beats Stage A.7 `A7_tess` on deposited `ρ`.
  - Secondary within-residue contrasts (`LYS`, `ARG`, `TYR`, `TRP`, `THR`, sign-partitioned) reported transparently with **formal two-sample Mann–Whitney tests** against the all-apolar `LEU/ILE/MET` depth control.
- **`G4c` (Strictly Blind Stage A.8 Monomeric 10-PDB — Protein-Blocked Real-Protein Living `CliffordCLR` Internal H-Bond & Salt-Bridge Detector Validation):**
  *Scope disclosure:* `G4c` validates the geometric and chemical H-bond/salt-bridge detector on blind native proteins (NOT H2's energetic decoy discrimination). All confirmatory significance tests are **strictly protein-blocked** across the `10` independent blind proteins (exact `2^10 = 1,024` paired sign-flip randomization test on per-protein means), avoiding pseudoreplication across correlated atoms; pooled atom-level tests are reported descriptively only.
  1. **Geometric consistency check (necessary baseline, NOT standalone chemistry proof; `I_apolar_ctrl` reported side-by-side):** Across all polar side-chain heavy atoms (`N, O, S` with `σ_a < 0`, excluding `CSS.SG` and `MET.SD`) in deposited blind structures, buried polar atoms (`b_a ≥ 0.5`) have higher mean $I_a^{\text{living}}$ than exposed polar atoms (`b_a < 0.5`) on `≥ 9/10` blind proteins with exact protein-level sign-flip `p ≤ 0.01`.
  2. **Primary confirmatory chemical specificity control (strictly pure-vs-pure, strictly protein-blocked):** Across buried unambiguous pure-donor (`D\A`) and pure-acceptor (`A\D`) side-chain atoms (`b_a ≥ 0.5`) evaluated strictly against **pure-only** partners (`I_pure_comp`: `D\A ↔ A\D` vs `I_pure_same_pol`: `D\A ↔ D\A, A\D ↔ A\D`, excluding amphiprotic partners from BOTH sides): pooled `mean(I_pure_comp) > mean(I_pure_same_pol)`, positive per-protein mean difference on `≥ 9/10` individual blind proteins, AND exact one-sided protein-level sign-flip `p ≤ 0.01` (donor-only, acceptor-only, and partner-pool splits reported transparently).
  3. **Mathematical living-vs-frozen consistency check (guaranteed by variational dominance, NOT standalone protein evidence):** Mean buried $I_a^{\text{living}} > I_a^{\text{frozen}}$ on `10/10` blind proteins.
- **`G4 = G4a ∧ G4b ∧ G4c`** (with `G4a`, `G4b`, `G4c` reported separately).

### Gate `G5` — Formal Proofs, Off-Panel Tests, Bit-Exact Dual Replay & Standalone Checker
1. `Tools/MaxwellSourcePolarCompensatedTransfer.lean` compiles cleanly under `lake env lean -DwarningAsError=true` (`43/43` theorems, strictly `[propext, Classical.choice, Quot.sound]`, `0 sorryAx`).
2. `python3 -B Tools/test_maxwell_source_polar_compensated_transfer.py` passes `100%` strictly blind off-panel tests (including synthetic checker PDB-worker-to-aggregator integration).
3. Clean-tree check captured BEFORE writing any outputs (`--allow-dirty` required for scratch runs); sequential dual replay (`run1` vs `run2`) is byte-for-byte identical (`diff -qr` exit `0`).
4. Standalone zero-repo-physics-import checker `Tools/check_maxwell_source_polar_compensated_transfer.py` passes (`max_err < 1e-11`, `git.dirty == False`, all 70 upstream pins & all sealed SHA-256 sidecars exact).

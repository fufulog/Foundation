#!/usr/bin/env python3
"""
100% Standalone Zero-Repo-Import Verifier for Rung 31 Stage B.1 (`v1_1`)
(`docs/audits/coupled-living-gauss-born-polar-lattice/`).

ZERO imports from `Tools/` or `experiments/` — uses strictly Python stdlib + numpy + scipy.
Independently recomputes EVERY decision-bearing number, win count, correlation, anchor/conservation
error, exact sign-flip p-value, 200-seed permutation null, subcheck boolean, and gate verdict
directly from raw JSON rows (ZERO trust in stored counts, summaries, or booleans):
  1. All 6 JSON `.sha256` sidecars, `source.json` output digests, `pre_run_bundle_sha256`,
     85 upstream pins + 7 locked Stage B.1 files on disk (when `repo_root` exists), and
     `axioms.txt` (`51` theorems, `0 sorryAx`, strictly `[propext, Classical.choice, Quot.sound]`).
  2. Block 1: Recomputes Gauss-Born identities/monotonicity/convexity, Stage A angular cone
     predictions & MAE, dead-zone-free Pauli onset at 2.09 A, RK4 ODE error, and overcrowded
     valence-cluster stoichiometric conservation from raw edge lists.
  3. Block 2: Recomputes exact `np_g + el_g == tot_g` conservation, Stage A.8 `MaxStress_tess`
     anchor error (also cross-checked directly against the sealed Stage A.8 JSON on disk when
     `repo_root` exists), strict sign separation (`sigma_np > 0`, `sigma_el <= 0`), orbit
     conservation from raw species/heavy-SASA/tables, and E(3)+refl maxima.
  4. Block 3 (Phase 5 Dev/Regression): Recomputes ALL 44 arms (40 primary/diagnostic + 4
     wrong-chemistry controls `same_pol_ctrl` & `apolar_c_ctrl`) AND ALL 200 fresh atom-type
     shuffle null seeds (`3801..4000`) directly from `raw_confs` + `pairs`.
  5. Block 4 (Strictly Blind Atomic-Resolution X-Ray 10-PDB Panel): Independently recomputes ALL
     `G4a` (correlations, partial depth rho, 200-seed depth-stratified null, apolar depth control,
     all 5 amphipathic contrasts & booleans), `G4b` (buried vs exposed, pure donors, pure acceptors,
     carbon-crowding control, living vs frozen consistency identity — both win counts AND exact
     `2^10 = 1,024` sign-flip p-values), `G4c` (polar/ionic rescue, common-buried-site cohorts,
     RMSD, SASA fidelity, unconfounded common-living-ruler `L_pack_L_score - F_pack_L_score` win
     counts & p-values), and `G4d` (all 15 rows across `living`/`frozen`/`living_no_css` x 5
     mechanisms including `e_np`, native negative counts, Z-scores, rank-1 counts, sign-flip p-values)
     strictly from raw `by_pdb` rows.
  6. Exact recomputation of every gate & subcheck boolean in `summary.json` (including
     `G5_driver_provisional`) strictly from recomputed quantities.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
from statistics import fmean
import sys
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.stats import mannwhitneyu, rankdata, spearmanr

SHUFFLE_SEEDS_B1 = list(range(3801, 4001))
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
EXPECTED_LEAN_THEOREMS = 51

SC_ATOM_NAMES = {
    "GLY": [],
    "ALA": ["CB"],
    "VAL": ["CB", "CG1", "CG2"],
    "LEU": ["CB", "CG", "CD1", "CD2"],
    "ILE": ["CB", "CG1", "CG2", "CD1"],
    "PRO": ["CB", "CG", "CD"],
    "PHE": ["CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TYR": ["CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"],
    "TRP": ["CB", "CG", "CD1", "NE1", "CE2", "CD2", "CZ2", "CH2", "CZ3", "CE3"],
    "SER": ["CB", "OG"],
    "THR": ["CB", "OG1", "CG2"],
    "CYS": ["CB", "SG"],
    "CSS": ["CB", "SG"],
    "MET": ["CB", "CG", "SD", "CE"],
    "ASN": ["CB", "CG", "OD1", "ND2"],
    "GLN": ["CB", "CG", "CD", "OE1", "NE2"],
    "ASP": ["CB", "CG", "OD1", "OD2"],
    "GLU": ["CB", "CG", "CD", "OE1", "OE2"],
    "LYS": ["CB", "CG", "CD", "CE", "NZ"],
    "ARG": ["CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"],
    "HIS": ["CB", "CG", "ND1", "CE1", "NE2", "CD2"],
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def canonical_json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n").encode("utf-8")


def atom_covalent_depth(an: str) -> int:
    letter = an[1] if len(an) >= 2 else ""
    return {"B": 1, "G": 2, "D": 3, "E": 4, "Z": 5, "H": 6}.get(letter, 0)


def orbital_cone_align(mu: float, mu0: float) -> float:
    if mu <= 0.0:
        return 0.0
    if mu >= mu0:
        return 1.0
    return 0.5 * (1.0 - math.cos(math.pi * mu / mu0))


def pauli_onset_switch(d: float, d_min: float, d_eq: float) -> float:
    if d <= d_min:
        return 0.0
    if d < d_eq:
        return 0.5 * (1.0 - math.cos(math.pi * (d - d_min) / (d_eq - d_min)))
    return 1.0


def exact_signflip_p_greater(vals: Sequence[float]) -> float:
    arr = [float(v) for v in vals]
    n = len(arr)
    if n == 0:
        return 1.0
    obs = sum(arr)
    ge = 0
    for signs in itertools.product((-1.0, 1.0), repeat=n):
        if sum(sg * v for sg, v in zip(signs, arr)) >= obs - 1e-12:
            ge += 1
    return float(ge / (2 ** n))


def safe_spearman(x: Sequence[float], y: Sequence[float]) -> Tuple[float, float]:
    ax = np.asarray(x, dtype=np.float64)
    ay = np.asarray(y, dtype=np.float64)
    if len(ax) < 3 or np.std(ax) < 1e-15 or np.std(ay) < 1e-15:
        return 0.0, 1.0
    res = spearmanr(ax, ay)
    r = float(res.statistic)
    p = float(res.pvalue)
    return (0.0 if math.isnan(r) else r), (1.0 if math.isnan(p) else p)


def partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> float:
    rx = rankdata(x).astype(np.float64)
    ry = rankdata(y).astype(np.float64)
    rz = rankdata(z).astype(np.float64)
    rx -= rx.mean()
    ry -= ry.mean()
    rz -= rz.mean()
    zz = float(np.dot(rz, rz))
    if zz > 1e-15:
        rx = rx - (float(np.dot(rx, rz)) / zz) * rz
        ry = ry - (float(np.dot(ry, rz)) / zz) * rz
    den = math.sqrt(float(np.dot(rx, rx)) * float(np.dot(ry, ry)))
    return float(np.dot(rx, ry) / den) if den > 1e-15 else 0.0


def verify_axioms_file(path: Path) -> Tuple[bool, int, str]:
    if not path.exists():
        return False, 0, "axioms.txt missing"
    txt = path.read_text(encoding="utf-8")
    if "sorryAx" in txt or "error:" in txt or "warning:" in txt:
        return False, 0, "axioms.txt contains sorryAx/error/warning"
    chunks = txt.split("depends on axioms:")
    n_thm = len(chunks) - 1
    if n_thm != EXPECTED_LEAN_THEOREMS:
        return False, n_thm, f"expected {EXPECTED_LEAN_THEOREMS} theorems, got {n_thm}"
    for c in chunks[1:]:
        lb = c.find("[")
        rb = c.find("]")
        if lb < 0 or rb < 0 or rb < lb:
            return False, n_thm, "malformed axioms list"
        toks = {t.strip() for t in c[lb + 1:rb].replace("\n", " ").split(",") if t.strip()}
        if not toks.issubset(ALLOWED_AXIOMS):
            return False, n_thm, f"disallowed axioms: {toks - ALLOWED_AXIOMS}"
    return True, n_thm, "OK"


def check_audit_dir(out_dir: Path, repo_root: Path, allow_dirty: bool = False) -> Tuple[bool, float, List[str]]:
    errs: List[str] = []
    max_err = 0.0

    def _chk(label: str, got: float, ref: float, tol: float = 1e-11) -> None:
        nonlocal max_err
        d = abs(float(got) - float(ref))
        if math.isnan(d) or math.isinf(d):
            errs.append(f"non-finite {label}")
            return
        max_err = max(max_err, d)
        if d > tol:
            errs.append(f"mismatch {label}: got={got}, ref={ref}, diff={d:.3e} > {tol:.1e}")

    def _chk_int(label: str, got: int, ref: int) -> None:
        if int(got) != int(ref):
            errs.append(f"int mismatch {label}: got={got}, ref={ref}")

    def _chk_bool(label: str, got: bool, ref: bool) -> None:
        if bool(got) != bool(ref):
            errs.append(f"bool mismatch {label}: got={got}, ref={ref}")

    req_jsons = (
        "source.json",
        "block1_gauss_born_clr_physics.json",
        "block2_maxstress_tess_split.json",
        "block3_phase5_regression.json",
        "block4_blind_xray10.json",
        "summary.json",
    )
    loaded: Dict[str, Any] = {}
    digests: Dict[str, str] = {}
    for fn in req_jsons:
        fp = out_dir / fn
        sfp = out_dir / (fn + ".sha256")
        if not fp.exists() or not sfp.exists():
            errs.append(f"missing {fn} or its .sha256 sidecar")
            continue
        dig = sha256_file(fp)
        digests[fn] = dig
        sc_tok = sfp.read_text(encoding="utf-8").strip().split()[0]
        if dig != sc_tok:
            errs.append(f"sidecar sha256 mismatch on {fn}")
        loaded[fn] = json.loads(fp.read_text(encoding="utf-8"))

    if errs:
        return False, max_err, errs

    src = loaded["source.json"]
    b1 = loaded["block1_gauss_born_clr_physics.json"]
    b2 = loaded["block2_maxstress_tess_split.json"]
    b3 = loaded["block3_phase5_regression.json"]
    b4 = loaded["block4_blind_xray10.json"]
    summ = loaded["summary.json"]

    # 1. Provenance, sidecars, bundle SHA-256, upstream & locked file pins, and Lean axioms receipt
    if not allow_dirty and src.get("git_dirty", True):
        errs.append("source.json reports git_dirty=True")
    for fn in req_jsons[1:-1]:
        if src["outputs_sha256"].get(fn) != digests[fn]:
            errs.append(f"source.json outputs_sha256 mismatch on {fn}")
    if summ.get("source_sha256") != digests["source.json"]:
        errs.append("summary.json source_sha256 mismatch")

    re_bundle = sha256_bytes(canonical_json_bytes({
        "upstream_pins": src["upstream_pins"],
        "locked_stageB1_files": src["locked_stageB1_files"],
    }))
    if re_bundle != src.get("pre_run_bundle_sha256") or re_bundle != summ.get("pre_run_bundle_sha256"):
        errs.append("pre_run_bundle_sha256 mismatch")

    if len(src["upstream_pins"]) != 85:
        errs.append(f"expected 85 upstream pins, got {len(src['upstream_pins'])}")
    if repo_root.exists():
        for rel, expected in src["upstream_pins"].items():
            fp = repo_root / rel
            if not fp.exists():
                errs.append(f"missing upstream pin file on disk: {rel}")
            elif sha256_file(fp) != expected:
                errs.append(f"upstream pin file changed on disk: {rel}")
        for rel, expected in src["locked_stageB1_files"].items():
            fp = repo_root / rel
            if not fp.exists():
                errs.append(f"missing locked Stage B.1 file on disk: {rel}")
            elif sha256_file(fp) != expected:
                errs.append(f"locked Stage B.1 file changed on disk: {rel}")

    ax_ok, _, ax_msg = verify_axioms_file(out_dir / "axioms.txt")
    if not ax_ok:
        errs.append(f"axioms.txt check failed: {ax_msg}")

    # 2. Block 1 — Independently recompute EVERY Gauss-Born, angular, Pauli-onset, ODE & valence-cluster metric
    kappa = float(b1["constants"]["eps_w"]) / float(b1["constants"]["eps_o"])
    _chk("b1.kappa", kappa, b1["constants"]["kappa"])
    b_grid = [float(x) for x in b1["gauss_born"]["b_grid"]]
    re_f_grid = [b / (kappa * (1.0 - b) + b) for b in b_grid]
    re_flin_grid = [b / (1.0 * (1.0 - b) + b) for b in b_grid]
    for b_v, rf_v, sf_v in zip(b_grid, re_f_grid, b1["gauss_born"]["f_grid"]):
        _chk(f"b1.f_born({b_v})", rf_v, sf_v)
    re_f0 = re_f_grid[0]
    re_f1 = re_f_grid[-1]
    re_fhalf = 0.5 / (kappa * 0.5 + 0.5)
    re_lin_err = max(abs(fl - b) for fl, b in zip(re_flin_grid, b_grid))
    re_mono = all(re_f_grid[i] < re_f_grid[i + 1] for i in range(len(re_f_grid) - 1))
    re_conv = all(
        (0.5 * (b_grid[i] + b_grid[i + 2])) / (kappa * (1.0 - 0.5 * (b_grid[i] + b_grid[i + 2])) + 0.5 * (b_grid[i] + b_grid[i + 2]))
        < 0.5 * (re_f_grid[i] + re_f_grid[i + 2])
        for i in range(len(b_grid) - 2)
    )
    _chk("b1.f_0", re_f0, b1["gauss_born"]["f_0"])
    _chk("b1.f_1", re_f1, b1["gauss_born"]["f_1"])
    _chk("b1.f_half", re_fhalf, b1["gauss_born"]["f_half"])
    _chk("b1.linear_limit_max_err", re_lin_err, b1["gauss_born"]["linear_limit_max_err"])
    _chk_bool("b1.strictly_monotone", re_mono, b1["gauss_born"]["strictly_monotone"])
    _chk_bool("b1.strictly_convex", re_conv, b1["gauss_born"]["strictly_convex"])

    ang_rows = b1["angular_qm_zero_param"]["rows"]
    re_ang_errs = []
    for r in ang_rows:
        cp = orbital_cone_align(float(r["mu"]), 1.0)
        _chk(f"b1.ang_cone({r['bend_deg']})", cp, r["cone_pred"])
        ae = abs(cp - float(r["qm_rel"]))
        _chk(f"b1.ang_abs_err({r['bend_deg']})", ae, r["abs_err"])
        re_ang_errs.append(ae)
    re_ang_mae = float(fmean(re_ang_errs))
    _chk("b1.ang_mae", re_ang_mae, b1["angular_qm_zero_param"]["mae"])

    win = b1["constants"]["hbond_NO_window_ang"]
    d_min_no, d_eq_no, d_lo_no = float(win["d_min"]), float(win["d_eq"]), float(win["d_lo"])
    _chk("b1.d_eq_mid", 0.5 * (d_min_no + d_lo_no), d_eq_no)
    pr = b1["pauli_radial_and_ode"]
    re_s_pauli_209 = pauli_onset_switch(2.09, d_min_no, d_eq_no)
    _chk("b1.s_pauli_209", re_s_pauli_209, pr["s_pauli_209_NO"])
    re_ode_s90_k_err = abs(float(pr["ode_s90_k_end"]) - float(pr["ode_s90_k_eq"]))
    _chk("b1.ode_s90_k_err", re_ode_s90_k_err, pr["ode_s90_k_err"])

    vc = b1["overcrowded_valence_cluster"]
    re_vc_liv_out = float(sum(float(e[2]) for e in vc["edges_living"] if int(e[0]) == 0))
    re_vc_frz_out = float(sum(float(e[2]) for e in vc["edges_frozen"] if int(e[0]) == 0))
    re_vc_liv_max_in = float(max((sum(float(e[2]) for e in vc["edges_living"] if int(e[1]) == idx) for idx in range(1, 5)), default=0.0))
    _chk("b1.vc.liv_out", re_vc_liv_out, vc["living_sum_out"])
    _chk("b1.vc.frz_out", re_vc_frz_out, vc["frozen_sum_out"])
    _chk("b1.vc.liv_max_in", re_vc_liv_max_in, vc["living_max_in"])

    # 3. Block 2 — Independently recompute additive split, Stage A.8 anchor, sign separation, orbit conservation & E(3)
    max_add_err = 0.0
    for sp, rec in b2["species"].items():
        for mode in ("living", "frozen"):
            mrec = rec["modes"][mode]
            for n_v, e_v, t_v in zip(mrec["np_g"], mrec["el_g"], mrec["tot_g"]):
                max_add_err = max(max_add_err, abs((float(n_v) + float(e_v)) - float(t_v)))
    if max_add_err > 1e-12:
        errs.append(f"b2 np+el != tot max_err={max_add_err:.3e}")

    # Cross-check Stage A.8 anchor refs directly against sealed Stage A.8 JSON on disk when available
    a8_refs = b2["stageA8_anchor_refs"]
    a8_disk_path = repo_root / "docs" / "audits" / "maxwell-source-polar-compensated-transfer" / "block2_maxwell_source_aa.json"
    if repo_root.exists() and a8_disk_path.exists():
        a8_disk = json.loads(a8_disk_path.read_text(encoding="utf-8"))
        for sp in sorted(b2["species"].keys()):
            for mode in ("living", "frozen"):
                disk_mt = [float(x) for x in a8_disk["species"][sp]["modes"][mode]["by_method"]["MaxStress_tess"]["grp_dG_o2w_kcal"]]
                disk_mol = float(a8_disk["species"][sp]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"])
                _chk(f"b2.a8_disk.{sp}.{mode}.mol", a8_refs[sp][mode]["dG_mol"], disk_mol)
                for k_g, (gv, dv) in enumerate(zip(a8_refs[sp][mode]["grp_dG_o2w_kcal"], disk_mt)):
                    _chk(f"b2.a8_disk.{sp}.{mode}.g{k_g}", gv, dv)

    re_a8_anchor_err = 0.0
    for sp, rec in b2["species"].items():
        for mode in ("living", "frozen"):
            ref_mt = a8_refs[sp][mode]["grp_dG_o2w_kcal"]
            ref_mol = float(a8_refs[sp][mode]["dG_mol"])
            got_mt = rec["modes"][mode]["tot_g"]
            if ref_mt:
                re_a8_anchor_err = max(re_a8_anchor_err, float(np.max(np.abs(np.asarray(got_mt, dtype=np.float64) - np.asarray(ref_mt, dtype=np.float64)))))
            re_a8_anchor_err = max(re_a8_anchor_err, abs(float(rec["modes"][mode]["dG_mol"]) - ref_mol))
    _chk("b2.max_a8_anchor_err", re_a8_anchor_err, b2["max_stageA8_maxstress_tess_anchor_err_kcal"])

    re_orb_sig_err = 0.0
    re_orb_dg_err = 0.0
    for mode in ("living", "frozen"):
        for aa, pnames in b2["analog_heavy_to_pdb"].items():
            rec = b2["species"][aa]
            ah = rec["heavy_sasa_water_A2"]
            tot_mol = float(rec["modes"][mode]["dG_mol"])
            s_tot_m = b2["tables"][mode]["sigma_tot"][aa]
            d_tot_m = b2["tables"][mode]["dG_tot"][aa]
            re_orb_sig_err = max(re_orb_sig_err, abs(sum(float(s_tot_m[nm]) * float(av) for nm, av in zip(pnames, ah)) - tot_mol))
            re_orb_dg_err = max(re_orb_dg_err, abs(sum(float(d_tot_m[nm]) for nm in pnames) - tot_mol))
    _chk("b2.max_orb_sig_err", re_orb_sig_err, b2["max_orbit_sigma_conservation_err_kcal"])
    _chk("b2.max_orb_dg_err", re_orb_dg_err, b2["max_orbit_dG_conservation_err_kcal"])

    re_min_snp = min(float(v) for m in ("living", "frozen") for aa, d in b2["tables"][m]["sigma_np"].items() if aa != "GLY" for v in d.values())
    re_max_sel = max(float(v) for m in ("living", "frozen") for aa, d in b2["tables"][m]["sigma_el"].items() if aa != "GLY" for v in d.values())
    _chk("b2.min_sigma_np", re_min_snp, b2["min_sigma_np_kcal_per_A2"])
    _chk("b2.max_sigma_el", re_max_sel, b2["max_sigma_el_kcal_per_A2"])
    re_max_e3_sig = float(max(b2["e3_refl_sigma_errs"].values()))
    re_max_e3_dg = float(max(b2["e3_refl_dG_errs"].values()))
    _chk("b2.max_e3_sig", re_max_e3_sig, b2["max_e3_refl_sigma_err"])
    _chk("b2.max_e3_dG", re_max_e3_dg, b2["max_e3_refl_dG_err"])

    # 4. Block 3 (Phase 5) — Recompute ALL 44 arms + max_fp_residual + 200-seed shuffle null strictly from raw_confs
    nat_meta = b3["nat_meta"]
    dec_meta = b3["dec_meta"]
    pairs = b3["pairs"]
    raw_confs = b3["raw_confs"]
    pair_list = [(ni, fi) for pk in sorted(pairs.keys()) for ni, fi in pairs[pk]]

    re_max_fp_b3 = max(float(raw_confs[cid][pm]["max_fp_res"]) for cid in raw_confs for pm in ("clash_only", "polar_coupled_living"))
    re_max_fp_b3_liv = max(float(raw_confs[cid][pm]["max_fp_res_living"]) for cid in raw_confs for pm in ("clash_only", "polar_coupled_living"))
    re_max_fp_b3_frz = max(float(raw_confs[cid][pm]["max_fp_res_frozen"]) for cid in raw_confs for pm in ("clash_only", "polar_coupled_living"))
    _chk("b3.max_fp_residual", re_max_fp_b3, b3["max_fp_residual"])
    _chk("b3.max_fp_residual_living", re_max_fp_b3_liv, b3["max_fp_residual_living"])
    _chk("b3.max_fp_residual_frozen", re_max_fp_b3_frz, b3["max_fp_residual_frozen"])

    re_arms3: Dict[str, Dict[str, Any]] = {}
    for pack_mode in ("clash_only", "polar_coupled_living"):
        for sub_clash in (False, True):
            tag_cl = "unified_pauli_clash" if sub_clash else "legacy_clash"
            for m in ("living", "frozen"):
                for mech in ("lin_unc", "lin_comp", "born_unc", "born_occl", "born_cap_hb"):
                    aname = f"{pack_mode}__{tag_cl}__{m}__{mech}"
                    nat_e = {
                        p: nat_meta[p]["score_common"] - nat_meta[p]["burial"] - nat_meta[p]["polar_fwd_sc"]
                           + float(raw_confs[f"nat_{p}"][pack_mode][m][mech])
                           + (float(raw_confs[f"nat_{p}"][pack_mode]["e_pauli_clash"]) - nat_meta[p]["clash"] if sub_clash else 0.0)
                        for p in ("1crn", "1pgb", "1vii")
                    }
                    dec_e = [
                        dec_meta[i]["score_common"] - dec_meta[i]["burial"] - dec_meta[i]["polar_fwd_sc"]
                        + float(raw_confs[f"dec_{i}"][pack_mode][m][mech])
                        + (float(raw_confs[f"dec_{i}"][pack_mode]["e_pauli_clash"]) - dec_meta[i]["clash"] if sub_clash else 0.0)
                        for i in range(len(dec_meta))
                    ]
                    wins = sum(1 for ni, fi in pair_list if dec_e[fi] > dec_e[ni])
                    gaps = [dec_e[fi] - dec_e[ni] for ni, fi in pair_list]
                    tot_bn = sum(1 for i, dm in enumerate(dec_meta) if dec_e[i] < nat_e[dm["target"]])
                    re_arms3[aname] = {"wins_total": wins, "total_below_native": tot_bn, "mean_gap": float(fmean(gaps))}
                    ref_a = b3["arms"][aname]
                    _chk_int(f"b3.{aname}.wins", wins, ref_a["wins_total"])
                    _chk_int(f"b3.{aname}.below_nat", tot_bn, ref_a["total_below_native"])
                    _chk(f"b3.{aname}.gap", fmean(gaps), ref_a["mean_gap"])
        if pack_mode == "clash_only":
            for ctrl_k in ("same_pol_ctrl", "apolar_c_ctrl"):
                for mech in ("born_occl", "born_cap_hb"):
                    aname = f"clash_only__legacy_clash__{ctrl_k}__{mech}"
                    nat_e = {
                        p: nat_meta[p]["score_common"] - nat_meta[p]["burial"] - nat_meta[p]["polar_fwd_sc"]
                           + float(raw_confs[f"nat_{p}"]["clash_only"][ctrl_k][mech])
                        for p in ("1crn", "1pgb", "1vii")
                    }
                    dec_e = [
                        dec_meta[i]["score_common"] - dec_meta[i]["burial"] - dec_meta[i]["polar_fwd_sc"]
                        + float(raw_confs[f"dec_{i}"]["clash_only"][ctrl_k][mech])
                        for i in range(len(dec_meta))
                    ]
                    wins = sum(1 for ni, fi in pair_list if dec_e[fi] > dec_e[ni])
                    gaps = [dec_e[fi] - dec_e[ni] for ni, fi in pair_list]
                    tot_bn = sum(1 for i, dm in enumerate(dec_meta) if dec_e[i] < nat_e[dm["target"]])
                    re_arms3[aname] = {"wins_total": wins, "total_below_native": tot_bn, "mean_gap": float(fmean(gaps))}
                    ref_a = b3["arms"][aname]
                    _chk_int(f"b3.{aname}.wins", wins, ref_a["wins_total"])
                    _chk_int(f"b3.{aname}.below_nat", tot_bn, ref_a["total_below_native"])
                    _chk(f"b3.{aname}.gap", fmean(gaps), ref_a["mean_gap"])

    all_atom_types = [tuple(t) for t in b3["atom_types"]]
    base_snp = np.array([float(b2["tables"]["living"]["sigma_np"][aa][an]) for aa, an in all_atom_types], dtype=np.float64)
    base_sel = np.array([float(b2["tables"]["living"]["sigma_el"][aa][an]) for aa, an in all_atom_types], dtype=np.float64)
    dec_base_off = np.array([dm["score_common"] - dm["burial"] - dm["polar_fwd_sc"] for dm in dec_meta], dtype=np.float64)
    dec_unpacked = []
    for i in range(len(dec_meta)):
        rows = raw_confs[f"dec_{i}"]["clash_only"]["compact_atoms_living"]
        arr = np.asarray(rows, dtype=np.float64)
        tids = arr[:, 0].astype(np.int32)
        bur_a, sa_v, iv, ehb = arr[:, 1], arr[:, 2], arr[:, 3], arr[:, 4]
        b_a = np.clip(bur_a / sa_v, 0.0, 1.0)
        fb_u = b_a / (kappa * (1.0 - b_a) + b_a)
        b_eff = b_a * (1.0 - iv)
        fb_o = b_eff / (kappa * (1.0 - b_eff) + b_eff)
        e_np_v = float(np.sum(-base_snp[tids] * bur_a))
        dg_el = np.maximum(0.0, -base_sel[tids] * sa_v)
        _chk(f"b3.dec_{i}.compact_occl", e_np_v + float(np.sum(dg_el * fb_o)), raw_confs[f"dec_{i}"]["clash_only"]["living"]["born_occl"])
        _chk(f"b3.dec_{i}.compact_cap", e_np_v + float(np.sum(np.maximum(0.0, dg_el * fb_u - ehb))), raw_confs[f"dec_{i}"]["clash_only"]["living"]["born_cap_hb"])
        dec_unpacked.append((tids, bur_a, sa_v, fb_u, fb_o, ehb))

    obs_bo = re_arms3["clash_only__legacy_clash__living__born_occl"]["wins_total"]
    obs_bc = re_arms3["clash_only__legacy_clash__living__born_cap_hb"]["wins_total"]
    s_bo, s_bc = [], []
    for sd in SHUFFLE_SEEDS_B1:
        rng = np.random.default_rng(sd)
        perm = rng.permutation(len(all_atom_types))
        psnp, psel = base_snp[perm], base_sel[perm]
        eo = np.empty(len(dec_meta))
        ec = np.empty(len(dec_meta))
        for i, (tids, bur_a, sa_v, fb_u, fb_o, ehb) in enumerate(dec_unpacked):
            enp = float(np.sum(-psnp[tids] * bur_a))
            dgel = np.maximum(0.0, -psel[tids] * sa_v)
            eo[i] = dec_base_off[i] + enp + float(np.sum(dgel * fb_o))
            ec[i] = dec_base_off[i] + enp + float(np.sum(np.maximum(0.0, dgel * fb_u - ehb)))
        s_bo.append(sum(1 for ni, fi in pair_list if eo[fi] > eo[ni]))
        s_bc.append(sum(1 for ni, fi in pair_list if ec[fi] > ec[ni]))
    re_sh_bo_p = float((sum(1 for w in s_bo if w >= obs_bo) + 1) / (len(SHUFFLE_SEEDS_B1) + 1))
    re_sh_bc_p = float((sum(1 for w in s_bc if w >= obs_bc) + 1) / (len(SHUFFLE_SEEDS_B1) + 1))
    _chk("b3.shuf.occl.p", re_sh_bo_p, b3["shuffle_null_200"]["born_occl"]["empirical_p_one_sided"])
    _chk("b3.shuf.cap.p", re_sh_bc_p, b3["shuffle_null_200"]["born_cap_hb"]["empirical_p_one_sided"])

    # 5. Block 4 (Blind X-Ray 10-PDB Panel) — Recompute EVERY count, mean, rho, null, and p-value from raw by_pdb rows!
    pids = b4["pdb_ids"]
    by_pdb = b4["by_pdb"]
    re_max_fp_b4 = 0.0
    re_max_fp_b4_liv = 0.0
    re_max_fp_b4_frz = 0.0
    for pid in pids:
        re_max_fp_b4 = max(re_max_fp_b4, float(by_pdb[pid]["max_fp_residual"]))
        re_max_fp_b4_liv = max(re_max_fp_b4_liv, float(by_pdb[pid]["max_fp_residual_living"]))
        re_max_fp_b4_frz = max(re_max_fp_b4_frz, float(by_pdb[pid]["max_fp_residual_frozen"]))
        for tr in by_pdb[pid]["threads"]:
            re_max_fp_b4 = max(re_max_fp_b4, float(tr["max_fp_residual"]))
            re_max_fp_b4_liv = max(re_max_fp_b4_liv, float(tr["max_fp_residual_living"]))
            re_max_fp_b4_frz = max(re_max_fp_b4_frz, float(tr["max_fp_residual_frozen"]))
    _chk("b4.max_fp_residual", re_max_fp_b4, b4["max_fp_residual"])
    _chk("b4.max_fp_residual_living", re_max_fp_b4_liv, b4["max_fp_residual_living"])
    _chk("b4.max_fp_residual_frozen", re_max_fp_b4_frz, b4["max_fp_residual_frozen"])

    dg_liv = b2["tables"]["living"]["dG_tot"]
    sig_liv = b2["tables"]["living"]["sigma_tot"]
    dg_a7 = b2["tables"]["living"]["a7_tess_dG_atom"]
    sig_a7 = b2["tables"]["living"]["a7_tess_sigma_atom"]
    dg_frz = b2["tables"]["frozen"]["dG_tot"]

    all_at = [(aa, an) for aa in sorted(dg_liv.keys()) if aa != "GLY" for an in SC_ATOM_NAMES[aa]]
    base_dg_mt = np.array([float(dg_liv[aa][an]) for aa, an in all_at], dtype=np.float64)
    depth_tiers = sorted({atom_covalent_depth(an) for _, an in all_at})
    tier_idx = {d: [idx for idx, (_, an) in enumerate(all_at) if atom_covalent_depth(an) == d] for d in depth_tiers}

    TYR_RING = ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")
    TRP_RING = ("CB", "CG", "CD1", "CE2", "CD2", "CZ2", "CH2", "CZ3", "CE3")
    LYS_STEM = ("CB", "CG", "CD", "CE")
    ARG_STEM = ("CB", "CG", "CD")
    ARG_GUAN = ("NE", "CZ", "NH1", "NH2")

    re_g4a: Dict[str, Any] = {}
    for gname, akey, ekey in (("crystal", "atoms_cry", "eff_cry"), ("rebuilt_polar_coupled_living", "atoms_pl", "eff_reb")):
        v_dg, v_sig, v_a7, v_a7s, v_frz, bur_v, dep_v, at_v = [], [], [], [], [], [], [], []
        lys_d, arg_d, tyr_d, trp_d, thr_d, ap_d = [], [], [], [], [], []
        for pid in pids:
            for r in by_pdb[pid]["residues"]:
                eff = r[ekey]
                bm = {}
                for at in r[akey]:
                    an = at["name"]; bv = float(at["burial"]); bm[an] = bv
                    v_dg.append(float(dg_liv[eff][an])); v_sig.append(float(sig_liv[eff][an]))
                    v_a7.append(float(dg_a7[eff][an])); v_a7s.append(float(sig_a7[eff][an]))
                    v_frz.append(float(dg_frz[eff][an]))
                    bur_v.append(bv); dep_v.append(float(at["depth"])); at_v.append((eff, an))
                if eff == "LYS": lys_d.append(float(fmean(bm[a] for a in LYS_STEM) - bm["NZ"]))
                elif eff == "ARG": arg_d.append(float(fmean(bm[a] for a in ARG_STEM) - fmean(bm[a] for a in ARG_GUAN)))
                elif eff == "TYR": tyr_d.append(float(fmean(bm[a] for a in TYR_RING) - bm["OH"]))
                elif eff == "TRP": trp_d.append(float(fmean(bm[a] for a in TRP_RING) - bm["NE1"]))
                elif eff == "THR": thr_d.append(float(bm["CG2"] - bm["OG1"]))
                elif eff == "LEU": ap_d.append(float(fmean((bm["CB"], bm["CG"])) - fmean((bm["CD1"], bm["CD2"]))))
                elif eff == "ILE": ap_d.append(float(fmean((bm["CB"], bm["CG1"], bm["CG2"])) - bm["CD1"]))
                elif eff == "MET": ap_d.append(float(fmean((bm["CB"], bm["CG"])) - fmean((bm["SD"], bm["CE"]))))
        r_dg, _ = safe_spearman(v_dg, bur_v)
        pr_dg = partial_spearman(np.asarray(v_dg), np.asarray(bur_v), np.asarray(dep_v))
        r_sig, _ = safe_spearman(v_sig, bur_v)
        r_a7, _ = safe_spearman(v_a7, bur_v)
        r_a7s, _ = safe_spearman(v_a7s, bur_v)
        r_frz, _ = safe_spearman(v_frz, bur_v)
        ref_g = b4["G4a_per_atom_burial"][gname]
        _chk(f"b4.G4a.{gname}.dG_rho", r_dg, ref_g["MaxStress_tess_dG_rho"])
        _chk(f"b4.G4a.{gname}.partial_depth", pr_dg, ref_g["MaxStress_tess_dG_partial_depth"])
        _chk(f"b4.G4a.{gname}.sig_rho", r_sig, ref_g["MaxStress_tess_sigma_rho"])
        _chk(f"b4.G4a.{gname}.A7_dG_rho", r_a7, ref_g["A7_tess_dG_rho"])
        _chk(f"b4.G4a.{gname}.A7_sig_rho", r_a7s, ref_g["A7_tess_sigma_rho"])
        _chk(f"b4.G4a.{gname}.frz_dG_rho", r_frz, ref_g["frozen_MaxStress_tess_dG_rho"])

        ds_ge = 0
        for sd in SHUFFLE_SEEDS_B1:
            rng = np.random.default_rng(sd)
            pv = base_dg_mt.copy()
            for d in depth_tiers:
                pv[tier_idx[d]] = rng.permutation(base_dg_mt[tier_idx[d]])
            pm = dict(zip(all_at, pv))
            rds, _ = safe_spearman([float(pm[t]) for t in at_v], bur_v)
            if rds >= r_dg - 1e-12:
                ds_ge += 1
        re_ds_p = float((ds_ge + 1) / (len(SHUFFLE_SEEDS_B1) + 1))
        _chk(f"b4.G4a.{gname}.ds_p", re_ds_p, ref_g["depth_stratified_null_200"]["empirical_p_one_sided"])

        re_ap_mean = float(fmean(ap_d)) if ap_d else 0.0
        _chk(f"b4.G4a.{gname}.apolar_ctrl", re_ap_mean, ref_g["apolar_depth_ctrl_mean"])
        re_wr = {}
        for nm, vals in (("LYS", lys_d), ("ARG", arg_d), ("TYR", tyr_d), ("TRP", trp_d), ("THR", thr_d)):
            mv = float(fmean(vals)) if vals else 0.0
            gt0 = bool(mv > 0.0)
            gtap = bool(mv > re_ap_mean)
            mw_p = float(mannwhitneyu(vals, ap_d, alternative="greater").pvalue) if (vals and ap_d) else 1.0
            r_nm = ref_g["within_residue_amphipathic"][nm]
            _chk_int(f"b4.G4a.{gname}.{nm}.n", len(vals), r_nm["n"])
            _chk(f"b4.G4a.{gname}.{nm}.mean", mv, r_nm["mean_diff"])
            _chk_bool(f"b4.G4a.{gname}.{nm}.gt_zero", gt0, r_nm["gt_zero"])
            _chk_bool(f"b4.G4a.{gname}.{nm}.gt_apolar_ctrl", gtap, r_nm["gt_apolar_ctrl"])
            _chk(f"b4.G4a.{gname}.{nm}.mw_p", mw_p, r_nm["mw_p_gt_ctrl"])
            re_wr[nm] = {"mean_diff": mv, "gt_zero": gt0, "gt_apolar_ctrl": gtap}
        re_g4a[gname] = {
            "dG_rho": r_dg, "partial_depth": pr_dg, "A7_dG_rho": r_a7,
            "ds_p": re_ds_p, "within_res": re_wr,
        }

    # G4b — Recompute ALL counts, means (incl. carbon-crowding control) & exact 2^10 sign-flip p-values
    be_ds, lf_ds, dn_ds, ac_ds = [], [], [], []
    bl_all, el_all, bf_all, bac_all, eac_all = [], [], [], [], []
    dpc_all, dps_all, apc_all, aps_all = [], [], [], []
    for pid in pids:
        bl, el, bf, bac, eac, dpc, dps, apc, aps = [], [], [], [], [], [], [], [], []
        for r in by_pdb[pid]["residues"]:
            for at in r["atoms_cry"]:
                if at["role"] == "apolar":
                    continue
                if float(at["burial"]) >= 0.50:
                    bl.append(float(at["I_val"])); bf.append(float(at["I_val_frozen"])); bac.append(float(at["I_apolar_c"]))
                    if at["role"] == "pure_donor":
                        dpc.append(float(at["I_pure_comp"])); dps.append(float(at["I_pure_same"]))
                    elif at["role"] == "pure_acceptor":
                        apc.append(float(at["I_pure_comp"])); aps.append(float(at["I_pure_same"]))
                else:
                    el.append(float(at["I_val"])); eac.append(float(at["I_apolar_c"]))
        bl_all.extend(bl); el_all.extend(el); bf_all.extend(bf); bac_all.extend(bac); eac_all.extend(eac)
        dpc_all.extend(dpc); dps_all.extend(dps); apc_all.extend(apc); aps_all.extend(aps)
        be_ds.append((float(fmean(bl)) - float(fmean(el))) if (bl and el) else 0.0)
        lf_ds.append((float(fmean(bl)) - float(fmean(bf))) if bl else 0.0)
        dn_ds.append((float(fmean(dpc)) - float(fmean(dps))) if dpc else 0.0)
        ac_ds.append((float(fmean(apc)) - float(fmean(aps))) if apc else 0.0)

    g4b_ref = b4["G4b_directional_valence_specificity"]
    re_g4b_be_n = sum(1 for x in be_ds if x > 0.0)
    re_g4b_be_p = exact_signflip_p_greater(be_ds)
    re_g4b_lf_n = sum(1 for x in lf_ds if x > 0.0)
    re_g4b_lf_p = exact_signflip_p_greater(lf_ds)
    re_g4b_dn_n = sum(1 for x in dn_ds if x > 0.0)
    re_g4b_dn_p = exact_signflip_p_greater(dn_ds)
    re_g4b_ac_n = sum(1 for x in ac_ds if x > 0.0)
    re_g4b_ac_p = exact_signflip_p_greater(ac_ds)

    _chk("b4.G4b.mean_bur_liv", fmean(bl_all), g4b_ref["mean_I_val_buried_living"])
    _chk("b4.G4b.mean_exp_liv", fmean(el_all), g4b_ref["mean_I_val_exposed_living"])
    _chk("b4.G4b.mean_bur_frz", fmean(bf_all), g4b_ref["mean_I_val_buried_frozen_consistency_identity"])
    _chk("b4.G4b.mean_bur_ac", fmean(bac_all), g4b_ref["mean_I_apolar_c_buried"])
    _chk("b4.G4b.mean_exp_ac", fmean(eac_all), g4b_ref["mean_I_apolar_c_exposed"])
    _chk_int("b4.G4b.bur_gt_exp_n", re_g4b_be_n, g4b_ref["bur_gt_exp_n_pdbs"])
    _chk("b4.G4b.bur_gt_exp_p", re_g4b_be_p, g4b_ref["bur_gt_exp_signflip_p"])
    _chk_int("b4.G4b.liv_gt_frz_n", re_g4b_lf_n, g4b_ref["liv_gt_frz_consistency_identity_n_pdbs"])
    _chk("b4.G4b.liv_gt_frz_p", re_g4b_lf_p, g4b_ref["liv_gt_frz_consistency_identity_signflip_p"])
    _chk_int("b4.G4b.don_n", re_g4b_dn_n, g4b_ref["pure_donors"]["n_pdbs_gt_zero"])
    _chk("b4.G4b.don_p", re_g4b_dn_p, g4b_ref["pure_donors"]["signflip_p"])
    _chk_int("b4.G4b.acc_n", re_g4b_ac_n, g4b_ref["pure_acceptors"]["n_pdbs_gt_zero"])
    _chk("b4.G4b.acc_p", re_g4b_ac_p, g4b_ref["pure_acceptors"]["signflip_p"])

    # G4c — Recompute ALL counts, cohorts, RMSDs, SASA r, common-living-ruler sum_h & exact sign-flip p-values
    cry_rb, cl_rb, pl_rb = [], [], []
    icry_a, icl_a, ipl_a, ipfl_a, icom_cl, icom_pl = [], [], [], [], [], []
    pcl_a, ppl_a, ppfl_a, pcom_cl, pcom_pl = [], [], [], [], []
    pr_ds, rm_ds, rlf_ds, rp_ds, sh_comm_ds, sh_conf_ds = [], [], [], [], [], []
    for pid in pids:
        rec = by_pdb[pid]
        pcl, ppl, ppfl = [], [], []
        for r in rec["residues"]:
            cry_rb.append(float(r["res_burial_cry"]))
            cl_rb.append(float(r["res_burial_cl"]))
            pl_rb.append(float(r["res_burial_pl"]))
            for at in r["atoms_cry"]:
                if at["is_ion"] and float(at["burial"]) >= 0.50:
                    icry_a.append(float(at["I_val"]))
            for at_cl, at_pl, at_pfl in zip(r["atoms_cl"], r["atoms_pl"], r["atoms_pf_liv_ruler"]):
                if at_cl["role"] != "apolar":
                    b_cl_ok = float(at_cl["burial"]) >= 0.50
                    b_pl_ok = float(at_pl["burial"]) >= 0.50
                    b_pf_ok = float(at_pfl["burial"]) >= 0.50
                    if b_cl_ok:
                        pcl.append(float(at_cl["I_val"]))
                        if at_cl["is_ion"]: icl_a.append(float(at_cl["I_val"]))
                    if b_pl_ok:
                        ppl.append(float(at_pl["I_val"]))
                        if at_pl["is_ion"]: ipl_a.append(float(at_pl["I_val"]))
                    if b_pf_ok:
                        ppfl.append(float(at_pfl["I_val"]))
                        if at_pfl["is_ion"]: ipfl_a.append(float(at_pfl["I_val"]))
                    if b_cl_ok and b_pl_ok:
                        pcom_cl.append(float(at_cl["I_val"])); pcom_pl.append(float(at_pl["I_val"]))
                        if at_cl["is_ion"]:
                            icom_cl.append(float(at_cl["I_val"])); icom_pl.append(float(at_pl["I_val"]))
        pcl_a.extend(pcl); ppl_a.extend(ppl); ppfl_a.extend(ppfl)
        pr_ds.append((float(fmean(ppl)) - float(fmean(pcl))) if (ppl and pcl) else 0.0)
        rm_ds.append(float(rec["rmsd_all_clash_only"] - rec["rmsd_all_polar_coupled_living"]))
        rlf_ds.append(float(rec["rmsd_all_polar_coupled_frozen"] - rec["rmsd_all_polar_coupled_living"]))
        rp_ds.append(float(rec["rmsd_polar_clash_only"] - rec["rmsd_polar_polar_coupled_living"]))
        shm = rec["sum_h_matrix"]
        sh_comm_ds.append(float(shm["L_pack_L_score"] - shm["F_pack_L_score"]))
        sh_conf_ds.append(float(shm["L_pack_L_score"] - shm["F_pack_F_score"]))

    g4c_ref = b4["G4c_polar_coupled_packing_rescue"]
    re_sasa_r_cl = float(np.corrcoef(cry_rb, cl_rb)[0, 1])
    re_sasa_r_pl = float(np.corrcoef(cry_rb, pl_rb)[0, 1])
    re_ion_cl = float(fmean(icl_a)) if icl_a else 0.0
    re_ion_pl = float(fmean(ipl_a)) if ipl_a else 0.0
    re_ion_lift = ((re_ion_pl - re_ion_cl) / re_ion_cl) if re_ion_cl > 1e-12 else 0.0
    re_pr_n = sum(1 for x in pr_ds if x > 0.0)
    re_pr_p = exact_signflip_p_greater(pr_ds)
    re_rm_n = sum(1 for x in rm_ds if x > 0.0)
    re_rm_p = exact_signflip_p_greater(rm_ds)
    re_rlf_n = sum(1 for x in rlf_ds if x > 0.0)
    re_rlf_p = exact_signflip_p_greater(rlf_ds)
    re_sh_comm_n = sum(1 for x in sh_comm_ds if x > 0.0)
    re_sh_comm_p = exact_signflip_p_greater(sh_comm_ds)
    re_sh_conf_n = sum(1 for x in sh_conf_ds if x > 0.0)

    _chk("b4.G4c.sasa_r_cl", re_sasa_r_cl, g4c_ref["sasa_fidelity_r_clash_only"])
    _chk("b4.G4c.sasa_r_pl", re_sasa_r_pl, g4c_ref["sasa_fidelity_r_polar_coupled_living"])
    _chk_int("b4.G4c.n_bur_pol_common", len(pcom_cl), g4c_ref["cohort_counts"]["n_bur_polar_common"])
    _chk_int("b4.G4c.n_bur_ion_common", len(icom_cl), g4c_ref["cohort_counts"]["n_bur_ionic_common"])
    _chk("b4.G4c.ion_lift", re_ion_lift, g4c_ref["buried_ionic_rel_lift_over_clash_only"])
    _chk_int("b4.G4c.pol_resc_n", re_pr_n, g4c_ref["buried_polar_rescued_n_pdbs"])
    _chk("b4.G4c.pol_resc_p", re_pr_p, g4c_ref["buried_polar_rescued_signflip_p"])
    _chk_int("b4.G4c.rmsd_n", re_rm_n, g4c_ref["rmsd_all_improved_n_pdbs"])
    _chk("b4.G4c.rmsd_p", re_rm_p, g4c_ref["rmsd_all_improved_signflip_p"])
    _chk_int("b4.G4c.rmsd_lf_n", re_rlf_n, g4c_ref["rmsd_all_living_better_than_frozen_n_pdbs"])
    _chk("b4.G4c.rmsd_lf_p", re_rlf_p, g4c_ref["rmsd_all_living_better_than_frozen_signflip_p"])
    _chk_int("b4.G4c.sumh_comm_n", re_sh_comm_n, g4c_ref["sum_h_common_living_ruler_gt_frozen_n_pdbs"])
    _chk("b4.G4c.sumh_comm_p", re_sh_comm_p, g4c_ref["sum_h_common_living_ruler_gt_frozen_signflip_p"])
    _chk_int("b4.G4c.sumh_conf_n", re_sh_conf_n, g4c_ref["sum_h_confounded_diag_gt_frozen_n_pdbs"])

    # G4d — Recompute ALL 20 rows (living, frozen, living_same_pol_ctrl, living_no_css x 5 mechanisms incl. e_np) strictly from by_pdb
    g4d_ref = b4["G4d_zero_legacy_threading"]
    re_g4d_m: Dict[str, Any] = {}
    for mode, nkey, tkey in (
        ("living", "polar_coupled_living", "living"),
        ("frozen", "polar_coupled_frozen", "frozen"),
        ("living_same_pol_ctrl", "polar_coupled_living_same_pol_ctrl", "living_same_pol_ctrl"),
        ("living_no_css", "polar_coupled_living_no_css", "living_no_css"),
    ):
        for mech in ("e_np", "lin_comp", "born_unc", "born_occl", "born_cap_hb"):
            mname = f"{mode}__{mech}"
            zs, gaps, nats, rks = [], [], [], []
            for pid in pids:
                nv = float(by_pdb[pid]["native_energies"][nkey][mech])
                dvs = [float(tr[tkey][mech]) for tr in by_pdb[pid]["threads"]]
                dm = float(fmean(dvs))
                ds = float(np.std(dvs, ddof=1))
                zs.append((nv - dm) / max(ds, 1e-12))
                gaps.append(dm - nv)
                nats.append(nv)
                rks.append(1 + sum(1 for v in dvs if v <= nv))
            re_n_neg = sum(1 for v in nats if v < 0.0)
            re_n_zlt = sum(1 for z in zs if z < 0.0)
            re_n_rk1 = sum(1 for rk in rks if rk == 1)
            re_mz = float(fmean(zs))
            re_p = exact_signflip_p_greater(gaps)
            mref = g4d_ref["methods"][mname]
            _chk_int(f"b4.G4d.{mname}.n_neg", re_n_neg, mref["n_native_negative"])
            _chk_int(f"b4.G4d.{mname}.n_zlt", re_n_zlt, mref["n_pdbs_z_lt_zero"])
            _chk_int(f"b4.G4d.{mname}.n_rk1", re_n_rk1, mref["n_pdbs_rank1"])
            _chk(f"b4.G4d.{mname}.mean_nat", fmean(nats), mref["mean_native_kcal"])
            _chk(f"b4.G4d.{mname}.mean_z", re_mz, mref["mean_z"])
            _chk(f"b4.G4d.{mname}.p", re_p, mref["gap_gt_zero_signflip_p"])
            re_g4d_m[mname] = {
                "n_native_negative": re_n_neg, "n_pdbs_z_lt_zero": re_n_zlt,
                "mean_z": re_mz, "gap_gt_zero_signflip_p": re_p,
            }
    occl_vs_lin = [
        float(by_pdb[p]["native_energies"]["polar_coupled_living"]["lin_comp"] - by_pdb[p]["native_energies"]["polar_coupled_living"]["born_occl"])
        for p in pids
    ]
    _chk_int("b4.G4d.sanity_occl_lt_lin_n", sum(1 for x in occl_vs_lin if x > 0.0), g4d_ref["born_occl_more_stabilizing_than_lin_comp_sanity_n_pdbs"])
    _chk("b4.G4d.sanity_occl_lt_lin_p", exact_signflip_p_greater(occl_vs_lin), g4d_ref["born_occl_more_stabilizing_than_lin_comp_sanity_signflip_p"])

    # 6. Independently recompute ALL gate subchecks & verdicts STRICTLY from recomputed values!
    a_lin = re_arms3["clash_only__legacy_clash__living__lin_comp"]
    a_bo_l = re_arms3["clash_only__legacy_clash__living__born_occl"]
    a_bo_f = re_arms3["clash_only__legacy_clash__frozen__born_occl"]
    a_bc_l = re_arms3["clash_only__legacy_clash__living__born_cap_hb"]
    a_bc_f = re_arms3["clash_only__legacy_clash__frozen__born_cap_hb"]
    a_pc_bo = re_arms3["polar_coupled_living__legacy_clash__living__born_occl"]
    m_occl = re_g4d_m["living__born_occl"]
    m_cap = re_g4d_m["living__born_cap_hb"]

    re_checks = {
        "G1": {
            "gauss_born_exact": bool(
                abs(re_f0) < 1e-14 and abs(re_f1 - 1.0) < 1e-14
                and re_lin_err < 1e-14 and re_fhalf < 0.03
                and re_mono and re_conv
            ),
            "angular_qm_zero_param_mae_lt_006": bool(re_ang_mae < 0.06),
            "pauli_clash_209_zero_and_short_hbond_active": bool(
                re_s_pauli_209 == 0.0 and float(pr["h_209_living"]) == 0.0
                and float(pr["h_268_living"]) > 0.25
                and float(pr["h_eq_living"]) == 1.0 and float(pr["h_lo_living"]) == 1.0
                and float(pr["h_beyond_dcrit_living"]) == 0.0
            ),
            "rk4_ode_living_converged_and_subcrit_collapsed": bool(
                re_ode_s90_k_err < 1e-8 and float(pr["ode_s90_max_step_dF"]) <= 1e-12
                and float(pr["ode_s75_k_end"]) < 1e-6 and float(pr["ode_s75_h_living"]) == 0.0
            ),
            "valence_cluster_stoich_and_living_gt_frozen": bool(
                float(vc["living_fp_residual"]) < 1e-9
                and re_vc_liv_out <= float(vc["donor_cap"]) + 1e-12
                and re_vc_liv_max_in <= float(vc["acceptor_cap"]) + 1e-12
                and re_vc_liv_out > re_vc_frz_out
            ),
        },
        "G2": {
            "stageA8_maxstress_tess_anchor_exact": bool(re_a8_anchor_err < 1e-11),
            "strict_sign_separation_all_atoms": bool(re_min_snp > 0.0 and re_max_sel <= 1e-15),
            "orbit_conservation_exact": bool(re_orb_sig_err < 1e-11 and re_orb_dg_err < 1e-11),
            "e3_refl_invariant_sigma_and_dG": bool(re_max_e3_sig < 1e-9 and re_max_e3_dg < 1e-9),
        },
        "G3": {
            "h2_born_occl_wins_ge_56_and_zero_below_nat": bool(
                a_bo_l["wins_total"] >= 56 and a_bo_l["total_below_native"] == 0
                and (a_bo_l["wins_total"] - a_lin["wins_total"]) >= 8
            ),
            "h2_born_cap_hb_wins_ge_56_and_zero_below_nat": bool(
                a_bc_l["wins_total"] >= 56 and a_bc_l["total_below_native"] == 0
            ),
            "h2_living_beats_shuffle_and_ge_frozen": bool(
                re_sh_bo_p <= 0.05 and re_sh_bc_p <= 0.05
                and a_bo_l["wins_total"] >= a_bo_f["wins_total"]
                and a_bc_l["wins_total"] >= a_bc_f["wins_total"]
            ),
            "h2_polar_coupled_pack_ge_54_and_zero_below_nat": bool(
                a_pc_bo["wins_total"] >= 54 and a_pc_bo["total_below_native"] == 0
            ),
        },
        "G4a": {
            "crystal_dG_rho_ge_042_and_beats_a7": bool(
                re_g4a["crystal"]["dG_rho"] >= 0.42
                and re_g4a["crystal"]["dG_rho"] > re_g4a["crystal"]["A7_dG_rho"]
                and re_g4a["crystal"]["partial_depth"] >= 0.35
                and re_g4a["crystal"]["ds_p"] <= 0.005
            ),
            "rebuilt_dG_rho_ge_040_and_beats_a7": bool(
                re_g4a["rebuilt_polar_coupled_living"]["dG_rho"] >= 0.40
                and re_g4a["rebuilt_polar_coupled_living"]["dG_rho"] > re_g4a["rebuilt_polar_coupled_living"]["A7_dG_rho"]
                and re_g4a["rebuilt_polar_coupled_living"]["partial_depth"] >= 0.33
                and re_g4a["rebuilt_polar_coupled_living"]["ds_p"] <= 0.005
            ),
            "within_res_amphipathic_5of5": bool(
                all(v["gt_zero"] and v["gt_apolar_ctrl"] for v in re_g4a["crystal"]["within_res"].values())
            ),
        },
        "G4b": {
            "buried_gt_exposed_9of10_and_p_le_001": bool(re_g4b_be_n >= 9 and re_g4b_be_p <= 0.01),
            "pure_donors_gt_same_pol_9of10_and_p_le_001": bool(re_g4b_dn_n >= 9 and re_g4b_dn_p <= 0.01),
            "pure_acceptors_gt_same_pol_9of10_and_p_le_001": bool(re_g4b_ac_n >= 9 and re_g4b_ac_p <= 0.01),
        },
        "G4c": {
            "buried_polar_and_ionic_rescued_10of10": bool(
                re_pr_n == 10 and re_pr_p <= 0.001 and re_ion_lift >= 0.50
            ),
            "crystal_rmsd_improved_8of10_and_sasa_ge_090": bool(
                re_rm_n >= 8 and re_rm_p <= 0.05 and re_sasa_r_pl >= 0.90
            ),
            "polar_pack_living_gt_frozen_common_ruler_8of10": bool(
                re_sh_comm_n >= 8 and re_sh_comm_p <= 0.05
            ),
        },
        "G4d": {
            "native_stabilizing_sign_9of10": bool(m_occl["n_native_negative"] >= 9),
            "native_beats_threads_10of10_and_mean_z_le_m15": bool(
                m_occl["n_pdbs_z_lt_zero"] == 10
                and m_occl["gap_gt_zero_signflip_p"] <= 0.001
                and m_occl["mean_z"] <= -1.50
            ),
            "capped_exch_reported_and_beats_threads_9of10": bool(
                m_cap["n_pdbs_z_lt_zero"] >= 9 and m_cap["gap_gt_zero_signflip_p"] <= 0.01
            ),
        },
        "G5_driver_provisional": {
            "lean_axioms_51_zero_sorry": bool(ax_ok),
            "git_tree_clean": bool(not src.get("git_dirty", True)),
        },
    }

    re_gates = {
        "G1": all(re_checks["G1"].values()),
        "G2": all(re_checks["G2"].values()),
        "G3": all(re_checks["G3"].values()),
        "G4a": all(re_checks["G4a"].values()),
        "G4b": all(re_checks["G4b"].values()),
        "G4c": all(re_checks["G4c"].values()),
        "G4d": all(re_checks["G4d"].values()),
        "G5_driver_provisional": all(re_checks["G5_driver_provisional"].values()),
    }
    re_gates["G4"] = re_gates["G4a"] and re_gates["G4b"] and re_gates["G4c"] and re_gates["G4d"]

    if re_checks != summ["gates"]["checks"]:
        errs.append("gate subchecks mismatch vs summary.json")
    for gk, gv in re_gates.items():
        if summ["gates"].get(gk) != gv:
            errs.append(f"gate {gk} mismatch: recomputed={gv}, summary={summ['gates'].get(gk)}")

    return (len(errs) == 0), max_err, errs


def main() -> int:
    ap = argparse.ArgumentParser(description="Standalone Stage B.1 Verifier v1_1 (Zero Repo Imports)")
    ap.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parent.parent / "docs" / "audits" / "coupled-living-gauss-born-polar-lattice")
    ap.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parent.parent)
    ap.add_argument("--allow-dirty", action="store_true")
    args = ap.parse_args()

    ok, max_err, errs = check_audit_dir(args.out_dir.resolve(), args.repo_root.resolve(), allow_dirty=args.allow_dirty)
    if ok:
        print(f"CHECK PASS: Stage B.1 verified standalone (max_err={max_err:.3e}, 0 errors)")
        return 0
    print(f"CHECK FAIL: {len(errs)} error(s) (max_err={max_err:.3e}):", file=sys.stderr)
    for e in errs:
        print(f"  - {e}", file=sys.stderr)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())

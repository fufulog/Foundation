#!/usr/bin/env python3
"""
100% Standalone Zero-Repo-Import Verifier for Rung 31 Stage B.2 (`v1_1`)
(`docs/audits/full-energy-continuous-packing-backrub/`).

ZERO imports from `Tools/` or `experiments/` — uses strictly Python stdlib + numpy.
Independently recomputes EVERY decision-bearing number, mean, median, Pearson r,
win count, common-buried-site cohort, exact 2^10 = 1,024 sign-flip p-value,
search & evaluation fixed-point residuals, hinge strain summaries, subcheck booleans,
and gate verdicts directly from raw JSON rows (ZERO trust in stored summaries, counts,
or booleans):
  1. All 6 JSON `.sha256` sidecars, `source.json` output digests, `summary.json`
     `source_sha256`, `pre_run_bundle_sha256`, all 101 upstream pins + 7 locked
     Stage B.2 files on disk (when `repo_root` exists), `git_dirty == False`
     (unless `--allow-dirty`), and `axioms.txt` (`36` theorems, `0 sorryAx`,
     strictly `[propext, Classical.choice, Quot.sound]`).
  2. Block 1: Finiteness & gate checks on `FastExactCLR` (200 pts including near-critical),
     `SO(3)` Backrub invariants, geodesic z-reflection & packer SE(3) invariance, and
     zero surface over-forgiveness.
  3. Block 2 (Non-Blind Stage B.1 10-PDB Regression): Recomputes ALL 12 packing arm
     summaries, all 16 pairwise comparisons, oracle clash ratios & median, and BOTH
     search + eval FP residuals strictly from raw `by_pdb` rows (living hard-checked
     `< 1e-11`, frozen verified for exact recomputation & reported transparently).
  4. Block 3 (Strictly Blind 10-PDB Packing & `G3c` Replication): Recomputes ALL 12
     packing arm summaries, all 16 pairwise comparisons (including single-factor
     `born_occl_cont_liv` vs `born_occl_cont_frz_clr_liv_tab` and full frozen
     `born_occl_cont_frz`), oracle summary, ALL `G3c` crystal directional specificity
     counts/means/sign-flip p-values, and search + eval FP residuals strictly from
     raw `by_pdb` rows (living hard-checked `< 1e-11`).
  5. Block 4 (Strictly Blind 10-PDB Gentle Local `SO(3)` Backrub): Recomputes ALL
     6 native-backbone arm drift/strain summaries, ALL 6 perturbed-backbone arm metrics
     plus all 5 pairwise comparisons (`living_beats_clash_only`, `living_beats_clash_soft`,
     `living_beats_bb_hb_only`, `living_vs_frozen_clr_liv_tab`, `living_vs_frozen_full`),
     and Backrub living/frozen FP residuals strictly from raw `by_pdb` rows (living
     hard-checked `< 1e-11`).
  6. Exact recomputation of every gate & subcheck boolean in `summary.json`
     (`G1, G2, G3a, G3b, G3c, G3, G4, G5_driver_provisional`) strictly from
     recomputed quantities.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
from statistics import fmean, median
import sys
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
EXPECTED_LEAN_THEOREMS = 36
EXPECTED_UPSTREAM_PINS = 101
EXPECTED_LOCKED_FILES = 7
LIVING_FP_TOL = 1e-11

PACK_ARM_NAMES: Tuple[str, ...] = (
    "clash_3k",
    "b1_uncapped_3k",
    "clash_cont",
    "clash_soft_cont",
    "np_only_cont_liv",
    "born_unc_cont_liv",
    "born_occl_cont_liv",
    "born_occl_cont_same_pol_ctrl",
    "born_cap_cont_liv",
    "lin_comp_cont_liv",
    "born_occl_cont_frz_clr_liv_tab",
    "born_occl_cont_frz",
)

LIVING_PACK_ARMS = {
    "clash_3k", "b1_uncapped_3k", "clash_cont", "clash_soft_cont",
    "np_only_cont_liv", "born_unc_cont_liv", "born_occl_cont_liv",
    "born_occl_cont_same_pol_ctrl", "born_cap_cont_liv", "lin_comp_cont_liv",
}
FROZEN_PACK_ARMS = {"born_occl_cont_frz_clr_liv_tab", "born_occl_cont_frz"}

BACKRUB_ARMS: Tuple[str, ...] = (
    "clash_only",
    "clash_soft",
    "bb_hb_only",
    "living_born_occl",
    "frozen_clr_liv_tab",
    "frozen_born_occl",
)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def canonical_json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n").encode("utf-8")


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


def _recompute_packing_panel(pids: Sequence[str], by_pdb: Dict[str, Any]) -> Dict[str, Any]:
    cry_rb = [float(v) for p in pids for v in by_pdb[p]["res_burial_crystal"]]

    arm_summ: Dict[str, Any] = {}
    for an in PACK_ARM_NAMES:
        ras = [float(by_pdb[p]["arms"][an]["rmsd_all"]) for p in pids]
        rps = [float(by_pdb[p]["arms"][an]["rmsd_polar"]) for p in pids]
        rb = [float(v) for p in pids for v in by_pdb[p]["arms"][an]["res_burial"]]
        shl = [float(by_pdb[p]["arms"][an]["sum_h_living_ruler"]) for p in pids]
        e_occ = [float(by_pdb[p]["arms"][an]["energies_living"]["born_occl"]) for p in pids]
        e_cap = [float(by_pdb[p]["arms"][an]["energies_living"]["born_cap_hb"]) for p in pids]
        thrs = [float(v) for p in pids for v in by_pdb[p]["arms"][an]["thr_diffs"]]
        bp_all: List[float] = []
        bi_all: List[float] = []
        for p in pids:
            for at in by_pdb[p]["arms"][an]["polar_atoms"]:
                if float(at["burial"]) >= 0.50:
                    bp_all.append(float(at["I_val"]))
                    if at["is_ion"]:
                        bi_all.append(float(at["I_val"]))
        arm_summ[an] = {
            "rmsd_all_mean": float(fmean(ras)),
            "rmsd_polar_mean": float(fmean(rps)),
            "sasa_fidelity_r": float(np.corrcoef(cry_rb, rb)[0, 1]),
            "n_bur_polar": len(bp_all),
            "mean_I_bur_polar": float(fmean(bp_all)) if bp_all else 0.0,
            "n_bur_ionic": len(bi_all),
            "mean_I_bur_ionic": float(fmean(bi_all)) if bi_all else 0.0,
            "thr_mean_diff": float(fmean(thrs)) if thrs else 0.0,
            "mean_sum_h_living_ruler": float(fmean(shl)),
            "mean_E_born_occl": float(fmean(e_occ)),
            "mean_E_born_cap_hb": float(fmean(e_cap)),
        }

    def _pair_rmsd(arm_a: str, arm_b: str) -> Dict[str, Any]:
        diffs = [float(by_pdb[p]["arms"][arm_b]["rmsd_all"]) - float(by_pdb[p]["arms"][arm_a]["rmsd_all"]) for p in pids]
        return {
            "mean_improve_ang": float(fmean(diffs)),
            "n_pdbs_better": int(sum(1 for x in diffs if x > 0.0)),
            "signflip_p": exact_signflip_p_greater(diffs),
        }

    def _pair_bur_pol(arm_a: str, arm_b: str) -> Dict[str, Any]:
        diffs: List[float] = []
        com_a: List[float] = []
        com_b: List[float] = []
        icom_a: List[float] = []
        icom_b: List[float] = []
        for p in pids:
            pa = by_pdb[p]["arms"][arm_a]["polar_atoms"]
            pb = by_pdb[p]["arms"][arm_b]["polar_atoms"]
            ba = [float(x["I_val"]) for x in pa if float(x["burial"]) >= 0.50]
            bb = [float(x["I_val"]) for x in pb if float(x["burial"]) >= 0.50]
            diffs.append((float(fmean(ba)) - float(fmean(bb))) if (ba and bb) else 0.0)
            if len(pa) != len(pb):
                raise ValueError(f"polar_atoms length mismatch on {p} ({arm_a} vs {arm_b})")
            for xa, xb in zip(pa, pb):
                if xa["res_idx"] != xb["res_idx"] or xa["name"] != xb["name"]:
                    raise ValueError(f"polar_atoms alignment mismatch on {p}")
                if float(xa["burial"]) >= 0.50 and float(xb["burial"]) >= 0.50:
                    com_a.append(float(xa["I_val"]))
                    com_b.append(float(xb["I_val"]))
                    if xa["is_ion"]:
                        icom_a.append(float(xa["I_val"]))
                        icom_b.append(float(xb["I_val"]))
        ia_m = arm_summ[arm_a]["mean_I_bur_ionic"]
        ib_m = arm_summ[arm_b]["mean_I_bur_ionic"]
        return {
            "n_pdbs_better": int(sum(1 for x in diffs if x > 0.0)),
            "signflip_p": exact_signflip_p_greater(diffs),
            "ionic_rel_lift": float((ia_m - ib_m) / ib_m) if ib_m > 1e-12 else 0.0,
            "common_n_polar": len(com_a),
            "common_mean_I_a": float(fmean(com_a)) if com_a else 0.0,
            "common_mean_I_b": float(fmean(com_b)) if com_b else 0.0,
            "common_n_ionic": len(icom_a),
            "common_ionic_I_a": float(fmean(icom_a)) if icom_a else 0.0,
            "common_ionic_I_b": float(fmean(icom_b)) if icom_b else 0.0,
        }

    e_b2_vs_b1 = [
        float(by_pdb[p]["arms"]["b1_uncapped_3k"]["energies_living"]["born_occl"])
        - float(by_pdb[p]["arms"]["born_occl_cont_liv"]["energies_living"]["born_occl"])
        for p in pids
    ]
    sh_sf_lf = [
        float(by_pdb[p]["arms"]["born_occl_cont_liv"]["sum_h_living_ruler"])
        - float(by_pdb[p]["arms"]["born_occl_cont_frz_clr_liv_tab"]["sum_h_living_ruler"])
        for p in pids
    ]
    sh_sf_conf = [
        float(by_pdb[p]["arms"]["born_occl_cont_liv"]["sum_h_living_ruler"])
        - float(by_pdb[p]["arms"]["born_occl_cont_frz_clr_liv_tab"]["sum_h_frozen_ruler"])
        for p in pids
    ]
    sh_full_lf = [
        float(by_pdb[p]["arms"]["born_occl_cont_liv"]["sum_h_living_ruler"])
        - float(by_pdb[p]["arms"]["born_occl_cont_frz"]["sum_h_living_ruler"])
        for p in pids
    ]
    sh_full_conf = [
        float(by_pdb[p]["arms"]["born_occl_cont_liv"]["sum_h_living_ruler"])
        - float(by_pdb[p]["arms"]["born_occl_cont_frz"]["sum_h_frozen_ruler"])
        for p in pids
    ]

    comparisons = {
        "rmsd_born_occl_vs_clash_3k": _pair_rmsd("born_occl_cont_liv", "clash_3k"),
        "rmsd_born_occl_vs_b1_uncapped_3k": _pair_rmsd("born_occl_cont_liv", "b1_uncapped_3k"),
        "rmsd_born_occl_vs_clash_cont": _pair_rmsd("born_occl_cont_liv", "clash_cont"),
        "rmsd_born_occl_vs_clash_soft_cont": _pair_rmsd("born_occl_cont_liv", "clash_soft_cont"),
        "rmsd_born_occl_vs_np_only_cont": _pair_rmsd("born_occl_cont_liv", "np_only_cont_liv"),
        "rmsd_born_occl_vs_born_unc_cont": _pair_rmsd("born_occl_cont_liv", "born_unc_cont_liv"),
        "rmsd_born_occl_vs_same_pol_ctrl": _pair_rmsd("born_occl_cont_liv", "born_occl_cont_same_pol_ctrl"),
        "rmsd_born_occl_vs_lin_comp_cont": _pair_rmsd("born_occl_cont_liv", "lin_comp_cont_liv"),
        "rmsd_born_occl_liv_vs_frz_clr_liv_tab": _pair_rmsd("born_occl_cont_liv", "born_occl_cont_frz_clr_liv_tab"),
        "rmsd_born_occl_liv_vs_frz": _pair_rmsd("born_occl_cont_liv", "born_occl_cont_frz"),
        "rmsd_born_cap_vs_clash_3k": _pair_rmsd("born_cap_cont_liv", "clash_3k"),
        "E_born_occl_lower_than_b1_uncapped": {
            "mean_drop_kcal": float(fmean(e_b2_vs_b1)),
            "n_pdbs_lower": int(sum(1 for x in e_b2_vs_b1 if x > 0.0)),
            "signflip_p": exact_signflip_p_greater(e_b2_vs_b1),
        },
        "bur_polar_born_occl_vs_born_unc": _pair_bur_pol("born_occl_cont_liv", "born_unc_cont_liv"),
        "bur_polar_born_occl_vs_clash_cont": _pair_bur_pol("born_occl_cont_liv", "clash_cont"),
        "bur_polar_born_occl_vs_clash_soft_cont": _pair_bur_pol("born_occl_cont_liv", "clash_soft_cont"),
        "sum_h_living_vs_frozen_single_factor_common_ruler": {
            "mean_diff": float(fmean(sh_sf_lf)),
            "n_pdbs_gt_zero": int(sum(1 for x in sh_sf_lf if x > 0.0)),
            "signflip_p": exact_signflip_p_greater(sh_sf_lf),
            "confounded_diag_n_pdbs_gt_zero": int(sum(1 for x in sh_sf_conf if x > 0.0)),
        },
        "sum_h_living_vs_frozen_full_common_ruler": {
            "mean_diff": float(fmean(sh_full_lf)),
            "n_pdbs_gt_zero": int(sum(1 for x in sh_full_lf if x > 0.0)),
            "signflip_p": exact_signflip_p_greater(sh_full_lf),
            "confounded_diag_n_pdbs_gt_zero": int(sum(1 for x in sh_full_conf if x > 0.0)),
        },
    }
    return {"arms": arm_summ, "comparisons": comparisons}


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

    def _cmp_dict_tree(prefix: str, re_d: Dict[str, Any], st_d: Dict[str, Any]) -> None:
        for k, rv in re_d.items():
            if k not in st_d:
                errs.append(f"missing stored key {prefix}.{k}")
                continue
            sv = st_d[k]
            if isinstance(rv, dict):
                _cmp_dict_tree(f"{prefix}.{k}", rv, sv)
            elif isinstance(rv, bool):
                _chk_bool(f"{prefix}.{k}", rv, sv)
            elif isinstance(rv, int):
                _chk_int(f"{prefix}.{k}", rv, sv)
            elif isinstance(rv, float):
                _chk(f"{prefix}.{k}", rv, sv)

    req_jsons = (
        "source.json",
        "block1_isolated_invariants.json",
        "block2_stageB1_regression.json",
        "block3_blind_packing.json",
        "block4_blind_backrub.json",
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
    b1 = loaded["block1_isolated_invariants.json"]
    b2 = loaded["block2_stageB1_regression.json"]
    b3 = loaded["block3_blind_packing.json"]
    b4 = loaded["block4_blind_backrub.json"]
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
        "locked_stageB2_files": src["locked_stageB2_files"],
    }))
    if re_bundle != src.get("pre_run_bundle_sha256") or re_bundle != summ.get("pre_run_bundle_sha256"):
        errs.append("pre_run_bundle_sha256 mismatch")

    if len(src["upstream_pins"]) != EXPECTED_UPSTREAM_PINS:
        errs.append(f"expected {EXPECTED_UPSTREAM_PINS} upstream pins, got {len(src['upstream_pins'])}")
    if len(src["locked_stageB2_files"]) != EXPECTED_LOCKED_FILES:
        errs.append(f"expected {EXPECTED_LOCKED_FILES} locked Stage B.2 files, got {len(src['locked_stageB2_files'])}")
    if repo_root.exists():
        for rel, expected in src["upstream_pins"].items():
            fp = repo_root / rel
            if not fp.exists():
                errs.append(f"missing upstream pin file on disk: {rel}")
            elif sha256_file(fp) != expected:
                errs.append(f"upstream pin file changed on disk: {rel}")
        for rel, expected in src["locked_stageB2_files"].items():
            fp = repo_root / rel
            if not fp.exists():
                errs.append(f"missing locked Stage B.2 file on disk: {rel}")
            elif sha256_file(fp) != expected:
                errs.append(f"locked Stage B.2 file changed on disk: {rel}")

    ax_ok, _, ax_msg = verify_axioms_file(out_dir / "axioms.txt")
    if not ax_ok:
        errs.append(f"axioms.txt check failed: {ax_msg}")

    # 2. Block 1 — Isolated invariants finiteness & checks
    fc = b1["fast_exact_clr"]
    br = b1["backrub_so3_invariants"]
    gp = b1["geodesic_and_packer_invariance"]
    so = b1["surface_overforgiveness_check"]
    for lbl, val in (
        ("b1.fast_clr.living", fc["max_err_living"]),
        ("b1.fast_clr.frozen", fc["max_err_frozen"]),
        ("b1.backrub.hinge", br["hinge_max_err_ang"]),
        ("b1.backrub.bond_dist", br["internal_bond_dist_max_err_ang"]),
        ("b1.backrub.bond_ang", br["internal_bond_angle_cos_max_err"]),
        ("b1.backrub.roundtrip", br["roundtrip_max_err_ang"]),
        ("b1.geodesic.z_refl", gp["z_reflection_max_err"]),
        ("b1.packer.se3", gp["packer_se3_max_coord_err_ang"]),
        ("b1.surf.born_occl", so["born_occl_b0_iv1_kcal"]),
        ("b1.surf.born_cap", so["born_cap_hb_b0_ehb_kcal"]),
        ("b1.surf.uncapped", so["stageB1_uncapped_b0_h1_kcal"]),
    ):
        if not math.isfinite(float(val)):
            errs.append(f"non-finite {lbl}")
    _chk_int("b1.n_test_points", fc["n_test_points"], 200)
    _chk_int("b1.n_geodesic_vertices", gp["n_geodesic_vertices"], 162)

    # 3. Block 2 — Non-Blind Stage B.1 10-PDB Regression recomputed strictly from raw by_pdb
    pids2 = list(b2["pdb_ids"])
    by_pdb2 = b2["by_pdb"]
    if len(pids2) != 10 or set(pids2) != set(by_pdb2.keys()):
        errs.append("block2 pdb_ids/by_pdb mismatch or count != 10")
    for p in pids2:
        re_s_liv_p = max(float(by_pdb2[p]["arms"][an]["search_max_fp_residual"]) for an in LIVING_PACK_ARMS)
        re_s_frz_p = max(float(by_pdb2[p]["arms"][an]["search_max_fp_residual"]) for an in FROZEN_PACK_ARMS)
        _chk(f"b2.{p}.search_fp_liv", re_s_liv_p, by_pdb2[p]["search_max_fp_residual_living"])
        _chk(f"b2.{p}.search_fp_frz", re_s_frz_p, by_pdb2[p]["search_max_fp_residual_frozen"])
    re_b2_efp_liv = max(float(by_pdb2[p]["eval_max_fp_residual_living"]) for p in pids2)
    re_b2_efp_frz = max(float(by_pdb2[p]["eval_max_fp_residual_frozen"]) for p in pids2)
    re_b2_sfp_liv = max(float(by_pdb2[p]["search_max_fp_residual_living"]) for p in pids2)
    re_b2_sfp_frz = max(float(by_pdb2[p]["search_max_fp_residual_frozen"]) for p in pids2)
    _chk("b2.eval_max_fp_residual_living", re_b2_efp_liv, b2["eval_max_fp_residual_living"])
    _chk("b2.eval_max_fp_residual_frozen", re_b2_efp_frz, b2["eval_max_fp_residual_frozen"])
    _chk("b2.search_max_fp_residual_living", re_b2_sfp_liv, b2["search_max_fp_residual_living"])
    _chk("b2.search_max_fp_residual_frozen", re_b2_sfp_frz, b2["search_max_fp_residual_frozen"])
    if re_b2_efp_liv >= LIVING_FP_TOL or re_b2_sfp_liv >= LIVING_FP_TOL:
        errs.append(f"b2 LIVING FP residual >= {LIVING_FP_TOL:.1e}: eval={re_b2_efp_liv:.3e}, search={re_b2_sfp_liv:.3e}")

    re_agg2 = _recompute_packing_panel(pids2, by_pdb2)
    _cmp_dict_tree("b2.summary", re_agg2, b2["summary"])

    ratios2 = [float(by_pdb2[p]["oracle"]["clash_ratio_oracle_over_crystal"]) for p in pids2]
    for p in pids2:
        oc = by_pdb2[p]["oracle"]
        _chk(
            f"b2.{p}.oracle_ratio",
            float(oc["oracle_3k_raw_pauli_clash"]) / max(float(oc["crystal_raw_pauli_clash"]), 1e-6),
            oc["clash_ratio_oracle_over_crystal"],
        )
    re_or2 = {
        "mean_oracle_3k_rmsd_all": float(fmean(float(by_pdb2[p]["oracle"]["oracle_3k_rmsd_all"]) for p in pids2)),
        "mean_crystal_raw_clash": float(fmean(float(by_pdb2[p]["oracle"]["crystal_raw_pauli_clash"]) for p in pids2)),
        "mean_oracle_3k_raw_clash": float(fmean(float(by_pdb2[p]["oracle"]["oracle_3k_raw_pauli_clash"]) for p in pids2)),
        "median_clash_ratio_oracle_over_crystal": float(median(ratios2)),
    }
    _cmp_dict_tree("b2.oracle_summary", re_or2, b2["oracle_summary"])

    # 4. Block 3 — Strictly Blind 10-PDB Packing & G3c Replication recomputed strictly from raw by_pdb
    pids3 = list(b3["pdb_ids"])
    by_pdb3 = b3["by_pdb"]
    if len(pids3) != 10 or set(pids3) != set(by_pdb3.keys()):
        errs.append("block3 pdb_ids/by_pdb mismatch or count != 10")
    if set(pids2) & set(pids3):
        errs.append(f"block2 and block3 PDB panels overlap: {set(pids2) & set(pids3)}")

    for p in pids3:
        re_s_liv_p = max(float(by_pdb3[p]["arms"][an]["search_max_fp_residual"]) for an in LIVING_PACK_ARMS)
        re_s_frz_p = max(float(by_pdb3[p]["arms"][an]["search_max_fp_residual"]) for an in FROZEN_PACK_ARMS)
        _chk(f"b3.{p}.search_fp_liv", re_s_liv_p, by_pdb3[p]["search_max_fp_residual_living"])
        _chk(f"b3.{p}.search_fp_frz", re_s_frz_p, by_pdb3[p]["search_max_fp_residual_frozen"])
    re_b3_efp_liv = max(float(by_pdb3[p]["eval_max_fp_residual_living"]) for p in pids3)
    re_b3_efp_frz = max(float(by_pdb3[p]["eval_max_fp_residual_frozen"]) for p in pids3)
    re_b3_sfp_liv = max(float(by_pdb3[p]["search_max_fp_residual_living"]) for p in pids3)
    re_b3_sfp_frz = max(float(by_pdb3[p]["search_max_fp_residual_frozen"]) for p in pids3)
    _chk("b3.eval_max_fp_residual_living", re_b3_efp_liv, b3["eval_max_fp_residual_living"])
    _chk("b3.eval_max_fp_residual_frozen", re_b3_efp_frz, b3["eval_max_fp_residual_frozen"])
    _chk("b3.search_max_fp_residual_living", re_b3_sfp_liv, b3["search_max_fp_residual_living"])
    _chk("b3.search_max_fp_residual_frozen", re_b3_sfp_frz, b3["search_max_fp_residual_frozen"])
    if re_b3_efp_liv >= LIVING_FP_TOL or re_b3_sfp_liv >= LIVING_FP_TOL:
        errs.append(f"b3 LIVING FP residual >= {LIVING_FP_TOL:.1e}: eval={re_b3_efp_liv:.3e}, search={re_b3_sfp_liv:.3e}")

    re_agg3 = _recompute_packing_panel(pids3, by_pdb3)
    _cmp_dict_tree("b3.summary", re_agg3, b3["summary"])

    for p in pids3:
        oc = by_pdb3[p]["oracle"]
        _chk(
            f"b3.{p}.oracle_ratio",
            float(oc["oracle_3k_raw_pauli_clash"]) / max(float(oc["crystal_raw_pauli_clash"]), 1e-6),
            oc["clash_ratio_oracle_over_crystal"],
        )
    re_or3 = {
        "mean_oracle_3k_rmsd_all": float(fmean(float(by_pdb3[p]["oracle"]["oracle_3k_rmsd_all"]) for p in pids3)),
        "median_clash_ratio_oracle_over_crystal": float(median(float(by_pdb3[p]["oracle"]["clash_ratio_oracle_over_crystal"]) for p in pids3)),
    }
    _cmp_dict_tree("b3.oracle_summary", re_or3, b3["oracle_summary"])

    be_ds, dn_ds, ac_ds = [], [], []
    bl_all, el_all, bac_all, eac_all, dpc_all, dps_all, apc_all, aps_all = [], [], [], [], [], [], [], []
    for p in pids3:
        bl, el, bac, eac, dpc, dps, apc, aps = [], [], [], [], [], [], [], []
        for at in by_pdb3[p]["crystal_g3c"]["polar_atoms"]:
            if float(at["burial"]) >= 0.50:
                bl.append(float(at["I_val"]))
                bac.append(float(at["I_apolar_c"]))
                if at["role"] == "pure_donor":
                    dpc.append(float(at["I_pure_comp"]))
                    dps.append(float(at["I_pure_same"]))
                elif at["role"] == "pure_acceptor":
                    apc.append(float(at["I_pure_comp"]))
                    aps.append(float(at["I_pure_same"]))
            else:
                el.append(float(at["I_val"]))
                eac.append(float(at["I_apolar_c"]))
        bl_all.extend(bl); el_all.extend(el); bac_all.extend(bac); eac_all.extend(eac)
        dpc_all.extend(dpc); dps_all.extend(dps); apc_all.extend(apc); aps_all.extend(aps)
        be_ds.append((float(fmean(bl)) - float(fmean(el))) if (bl and el) else 0.0)
        dn_ds.append((float(fmean(dpc)) - float(fmean(dps))) if dpc else 0.0)
        ac_ds.append((float(fmean(apc)) - float(fmean(aps))) if apc else 0.0)
    re_g3c = {
        "n_bur_polar": len(bl_all),
        "n_exp_polar": len(el_all),
        "mean_I_buried": float(fmean(bl_all)) if bl_all else 0.0,
        "mean_I_exposed": float(fmean(el_all)) if el_all else 0.0,
        "mean_I_apolar_c_buried": float(fmean(bac_all)) if bac_all else 0.0,
        "mean_I_apolar_c_exposed": float(fmean(eac_all)) if eac_all else 0.0,
        "bur_gt_exp_n_pdbs": int(sum(1 for x in be_ds if x > 0.0)),
        "bur_gt_exp_signflip_p": exact_signflip_p_greater(be_ds),
        "pure_donors": {
            "n_atoms": len(dpc_all),
            "mean_comp": float(fmean(dpc_all)) if dpc_all else 0.0,
            "mean_same": float(fmean(dps_all)) if dps_all else 0.0,
            "n_pdbs_gt_zero": int(sum(1 for x in dn_ds if x > 0.0)),
            "signflip_p": exact_signflip_p_greater(dn_ds),
        },
        "pure_acceptors": {
            "n_atoms": len(apc_all),
            "mean_comp": float(fmean(apc_all)) if apc_all else 0.0,
            "mean_same": float(fmean(aps_all)) if aps_all else 0.0,
            "n_pdbs_gt_zero": int(sum(1 for x in ac_ds if x > 0.0)),
            "signflip_p": exact_signflip_p_greater(ac_ds),
        },
    }
    _cmp_dict_tree("b3.G3c_crystal_specificity", re_g3c, b3["G3c_crystal_specificity"])

    # 5. Block 4 — Strictly Blind 10-PDB Gentle Local SO(3) Backrub recomputed strictly from raw by_pdb
    pids4 = list(b4["pdb_ids"])
    by_pdb4 = b4["by_pdb"]
    if pids4 != pids3 or set(pids4) != set(by_pdb4.keys()):
        errs.append("block4 pdb_ids/by_pdb mismatch vs block3")

    re_b4_fp_liv = max(float(by_pdb4[p]["backrub_max_fp_residual_living"]) for p in pids4)
    re_b4_fp_frz = max(float(by_pdb4[p]["backrub_max_fp_residual_frozen"]) for p in pids4)
    _chk("b4.backrub_max_fp_residual_living", re_b4_fp_liv, b4["backrub_max_fp_residual_living"])
    _chk("b4.backrub_max_fp_residual_frozen", re_b4_fp_frz, b4["backrub_max_fp_residual_frozen"])
    if re_b4_fp_liv >= LIVING_FP_TOL:
        errs.append(f"b4 LIVING Backrub FP residual >= {LIVING_FP_TOL:.1e}: {re_b4_fp_liv:.3e}")

    nat_drifts_liv = [float(by_pdb4[p]["native_bb"]["living_born_occl"]["ca_drift_ang"]) for p in pids4]
    nat_sc_imp = [
        float(by_pdb4[p]["native_bb"]["initial_sc_rmsd_living"])
        - float(by_pdb4[p]["native_bb"]["living_born_occl"]["sc_rmsd_after_backrub"])
        for p in pids4
    ]
    re_nat_arms: Dict[str, Any] = {}
    for b_arm in BACKRUB_ARMS:
        drifts = [float(by_pdb4[p]["native_bb"][b_arm]["ca_drift_ang"]) for p in pids4]
        hmeans = [float(by_pdb4[p]["native_bb"][b_arm]["hinge_n_ca_c_strain_mean_deg"]) for p in pids4]
        hmaxs = [float(by_pdb4[p]["native_bb"][b_arm]["hinge_n_ca_c_strain_max_deg"]) for p in pids4]
        re_nat_arms[b_arm] = {
            "mean_ca_drift_ang": float(fmean(drifts)),
            "max_ca_drift_ang": float(max(drifts)),
            "n_pdbs_drift_lt_025A": int(sum(1 for x in drifts if x < 0.25)),
            "mean_hinge_strain_deg": float(fmean(hmeans)),
            "max_hinge_strain_deg": float(max(hmaxs)),
        }
    re_nat4 = {
        "living_mean_ca_drift_ang": float(fmean(nat_drifts_liv)),
        "living_max_ca_drift_ang": float(max(nat_drifts_liv)),
        "living_n_pdbs_drift_lt_025A": int(sum(1 for x in nat_drifts_liv if x < 0.25)),
        "living_mean_sc_improve_ang": float(fmean(nat_sc_imp)),
        "living_n_pdbs_sc_improved": int(sum(1 for x in nat_sc_imp if x > 0.0)),
        "arms": re_nat_arms,
    }
    _cmp_dict_tree("b4.native_bb_summary", re_nat4, b4["native_bb_summary"])

    pert_init_ca = [float(by_pdb4[p]["perturbed_bb"]["initial_ca_rmsd"]) for p in pids4]
    pert_init_strain = [float(by_pdb4[p]["perturbed_bb"]["initial_hinge_n_ca_c_strain_mean_deg"]) for p in pids4]
    re_pert_arms: Dict[str, Any] = {}
    for b_arm in BACKRUB_ARMS:
        fins, imps, rels, sc_imps, hmeans = [], [], [], [], []
        for p in pids4:
            pr = by_pdb4[p]["perturbed_bb"]
            c0 = float(pr["initial_ca_rmsd"])
            cf = float(pr[b_arm]["final_ca_rmsd"])
            imp = c0 - cf
            rel = imp / max(c0, 1e-12)
            _chk(f"b4.{p}.{b_arm}.ca_improve_ang", imp, pr[b_arm]["ca_improve_ang"])
            _chk(f"b4.{p}.{b_arm}.ca_rel_improve", rel, pr[b_arm]["ca_rel_improve"])
            fins.append(cf)
            imps.append(imp)
            rels.append(rel)
            sc_imps.append(float(pr["initial_sc_rmsd"]) - float(pr[b_arm]["final_sc_rmsd"]))
            hmeans.append(float(pr[b_arm]["hinge_n_ca_c_strain_mean_deg"]))
        re_pert_arms[b_arm] = {
            "mean_final_ca_rmsd": float(fmean(fins)),
            "mean_ca_improve_ang": float(fmean(imps)),
            "mean_ca_rel_improve": float(fmean(rels)),
            "n_pdbs_ca_recovered": int(sum(1 for x in imps if x > 0.0)),
            "ca_recovered_signflip_p": exact_signflip_p_greater(imps),
            "mean_sc_rmsd_improve": float(fmean(sc_imps)),
            "n_pdbs_sc_improved": int(sum(1 for x in sc_imps if x > 0.0)),
            "mean_hinge_strain_deg": float(fmean(hmeans)),
        }

    def _re_pair_ca(arm_a: str, arm_b: str) -> Dict[str, Any]:
        diffs = [
            float(by_pdb4[p]["perturbed_bb"][arm_b]["final_ca_rmsd"])
            - float(by_pdb4[p]["perturbed_bb"][arm_a]["final_ca_rmsd"])
            for p in pids4
        ]
        return {
            "mean_better_ang": float(fmean(diffs)),
            "n_pdbs_better": int(sum(1 for x in diffs if x > 0.0)),
            "signflip_p": exact_signflip_p_greater(diffs),
        }

    re_pert4 = {
        "mean_initial_ca_rmsd": float(fmean(pert_init_ca)),
        "mean_initial_hinge_strain_deg": float(fmean(pert_init_strain)),
        "arms": re_pert_arms,
        "living_beats_clash_only": _re_pair_ca("living_born_occl", "clash_only"),
        "living_beats_clash_soft": _re_pair_ca("living_born_occl", "clash_soft"),
        "living_beats_bb_hb_only": _re_pair_ca("living_born_occl", "bb_hb_only"),
        "living_vs_frozen_clr_liv_tab": _re_pair_ca("living_born_occl", "frozen_clr_liv_tab"),
        "living_vs_frozen_full": _re_pair_ca("living_born_occl", "frozen_born_occl"),
    }
    _cmp_dict_tree("b4.perturbed_bb_summary", re_pert4, b4["perturbed_bb_summary"])

    # 6. Recompute EVERY gate & subcheck boolean strictly from independently recomputed quantities
    re_g1_c = {
        "fast_clr_exact_lt_1e13": bool(float(fc["max_err_living"]) < 1e-13 and float(fc["max_err_frozen"]) < 1e-13),
        "backrub_rigid_invariants_exact": bool(
            float(br["hinge_max_err_ang"]) < 1e-14
            and float(br["internal_bond_dist_max_err_ang"]) < 1e-14
            and float(br["internal_bond_angle_cos_max_err"]) < 1e-14
            and float(br["roundtrip_max_err_ang"]) < 1e-14
        ),
        "packer_se3_and_geodesic_refl_exact": bool(
            float(gp["z_reflection_max_err"]) < 1e-14 and float(gp["packer_se3_max_coord_err_ang"]) < 1e-10
        ),
        "zero_surface_overforgiveness_verified": bool(
            float(so["born_occl_b0_iv1_kcal"]) == 0.0
            and float(so["born_cap_hb_b0_ehb_kcal"]) == 0.0
            and float(so["stageB1_uncapped_b0_h1_kcal"]) < -4.0
        ),
    }

    c2 = re_agg2["comparisons"]
    re_g2_c = {
        "oracle_3k_clash_wall_gt_5x_crystal": bool(re_or2["median_clash_ratio_oracle_over_crystal"] >= 5.0),
        "stageB1_rmsd_rescued_vs_clash3k_and_b1": bool(
            c2["rmsd_born_occl_vs_clash_3k"]["n_pdbs_better"] >= 9
            and c2["rmsd_born_occl_vs_clash_3k"]["signflip_p"] <= 0.01
            and c2["rmsd_born_occl_vs_b1_uncapped_3k"]["n_pdbs_better"] >= 8
            and c2["rmsd_born_occl_vs_b1_uncapped_3k"]["signflip_p"] <= 0.05
            and c2["E_born_occl_lower_than_b1_uncapped"]["n_pdbs_lower"] == 10
            and c2["E_born_occl_lower_than_b1_uncapped"]["signflip_p"] <= 0.001
        ),
        "stageB1_born_occl_beats_lin_comp_9of10": bool(
            c2["rmsd_born_occl_vs_lin_comp_cont"]["n_pdbs_better"] >= 9
            and c2["rmsd_born_occl_vs_lin_comp_cont"]["signflip_p"] <= 0.01
        ),
    }

    a3 = re_agg3["arms"]
    c3 = re_agg3["comparisons"]
    re_g3a_c = {
        "born_occl_cont_beats_clash_3k_9of10": bool(
            c3["rmsd_born_occl_vs_clash_3k"]["n_pdbs_better"] >= 9
            and c3["rmsd_born_occl_vs_clash_3k"]["signflip_p"] <= 0.01
            and a3["born_occl_cont_liv"]["sasa_fidelity_r"] >= 0.90
        ),
        "born_occl_cont_beats_b1_uncapped_8of10": bool(
            c3["rmsd_born_occl_vs_b1_uncapped_3k"]["n_pdbs_better"] >= 8
            and c3["rmsd_born_occl_vs_b1_uncapped_3k"]["signflip_p"] <= 0.05
            and c3["E_born_occl_lower_than_b1_uncapped"]["n_pdbs_lower"] == 10
            and c3["E_born_occl_lower_than_b1_uncapped"]["signflip_p"] <= 0.001
        ),
        "born_occl_cont_beats_lin_comp_cont_9of10": bool(
            c3["rmsd_born_occl_vs_lin_comp_cont"]["n_pdbs_better"] >= 9
            and c3["rmsd_born_occl_vs_lin_comp_cont"]["signflip_p"] <= 0.01
        ),
    }

    re_g3b_c = {
        "born_occl_cont_beats_born_unc_cont_8of10": bool(
            c3["rmsd_born_occl_vs_born_unc_cont"]["n_pdbs_better"] >= 8
            and c3["rmsd_born_occl_vs_born_unc_cont"]["signflip_p"] <= 0.05
            and c3["bur_polar_born_occl_vs_born_unc"]["n_pdbs_better"] == 10
            and c3["bur_polar_born_occl_vs_born_unc"]["signflip_p"] <= 0.001
        ),
        "buried_polar_and_ionic_rescued_vs_clash_cont_9of10": bool(
            c3["bur_polar_born_occl_vs_clash_cont"]["n_pdbs_better"] >= 9
            and c3["bur_polar_born_occl_vs_clash_cont"]["signflip_p"] <= 0.01
            and c3["bur_polar_born_occl_vs_clash_cont"]["ionic_rel_lift"] >= 0.50
        ),
        "living_gt_frozen_common_ruler_8of10": bool(
            c3["sum_h_living_vs_frozen_single_factor_common_ruler"]["n_pdbs_gt_zero"] >= 8
            and c3["sum_h_living_vs_frozen_single_factor_common_ruler"]["signflip_p"] <= 0.05
        ),
    }

    re_g3c_c = {
        "crystal_buried_gt_exposed_9of10": bool(
            re_g3c["bur_gt_exp_n_pdbs"] >= 9 and re_g3c["bur_gt_exp_signflip_p"] <= 0.01
        ),
        "crystal_pure_donors_gt_same_pol_9of10": bool(
            re_g3c["pure_donors"]["n_pdbs_gt_zero"] >= 9 and re_g3c["pure_donors"]["signflip_p"] <= 0.01
        ),
        "crystal_pure_acceptors_gt_same_pol_9of10": bool(
            re_g3c["pure_acceptors"]["n_pdbs_gt_zero"] >= 9 and re_g3c["pure_acceptors"]["signflip_p"] <= 0.01
        ),
    }

    pliv = re_pert4["arms"]["living_born_occl"]
    re_g4_c = {
        "native_bb_stable_drift_lt_020A": bool(
            re_nat4["living_mean_ca_drift_ang"] < 0.20 and re_nat4["living_n_pdbs_drift_lt_025A"] == 10
        ),
        "perturbed_bb_ca_recovered_9of10": bool(
            pliv["n_pdbs_ca_recovered"] >= 9
            and pliv["ca_recovered_signflip_p"] <= 0.01
            and pliv["mean_ca_rel_improve"] >= 0.10
        ),
        "living_backrub_beats_clash_only_8of10": bool(
            re_pert4["living_beats_clash_only"]["n_pdbs_better"] >= 8
            and re_pert4["living_beats_clash_only"]["signflip_p"] <= 0.05
        ),
    }

    liv_fp_ok = (
        re_b2_efp_liv < LIVING_FP_TOL
        and re_b2_sfp_liv < LIVING_FP_TOL
        and re_b3_efp_liv < LIVING_FP_TOL
        and re_b3_sfp_liv < LIVING_FP_TOL
        and re_b4_fp_liv < LIVING_FP_TOL
    )
    re_g5_c = {
        "lean_axioms_36_zero_sorry": bool(ax_ok),
        "git_tree_clean": bool(not src.get("git_dirty", True)),
        "living_fp_residuals_lt_1e11": bool(liv_fp_ok),
    }

    re_gates = {
        "G1": all(re_g1_c.values()),
        "G2": all(re_g2_c.values()),
        "G3": all(re_g3a_c.values()) and all(re_g3b_c.values()) and all(re_g3c_c.values()),
        "G3a": all(re_g3a_c.values()),
        "G3b": all(re_g3b_c.values()),
        "G3c": all(re_g3c_c.values()),
        "G4": all(re_g4_c.values()),
        "G5_driver_provisional": all(re_g5_c.values()),
        "checks": {
            "G1": re_g1_c,
            "G2": re_g2_c,
            "G3a": re_g3a_c,
            "G3b": re_g3b_c,
            "G3c": re_g3c_c,
            "G4": re_g4_c,
            "G5_driver_provisional": re_g5_c,
        },
    }
    _cmp_dict_tree("summary.gates", re_gates, summ["gates"])

    return (len(errs) == 0), max_err, errs


def main() -> int:
    default_repo = Path(__file__).resolve().parent.parent
    default_out = default_repo / "docs" / "audits" / "full-energy-continuous-packing-backrub"
    ap = argparse.ArgumentParser(description="Standalone zero-repo-import verifier for Rung 31 Stage B.2")
    ap.add_argument("--out-dir", type=Path, default=default_out)
    ap.add_argument("--repo-root", type=Path, default=default_repo)
    ap.add_argument("--allow-dirty", action="store_true")
    args = ap.parse_args()

    ok, max_err, errs = check_audit_dir(args.out_dir.resolve(), args.repo_root.resolve(), allow_dirty=args.allow_dirty)
    if ok:
        print(f"CHECK PASS (max_err={max_err:.3e}, allow_dirty={args.allow_dirty})")
        return 0
    print(f"CHECK FAIL ({len(errs)} errors, max_err={max_err:.3e}):", file=sys.stderr)
    for e in errs[:40]:
        print(f"  - {e}", file=sys.stderr)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())

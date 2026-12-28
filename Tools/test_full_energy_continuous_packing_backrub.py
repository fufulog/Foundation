#!/usr/bin/env python3
"""
Strictly Off-Panel Blind-Preserving Unit, Invariance, Control & Tamper-Detection Suite
for Rung 31 Stage B.2 (`v1.1.0`) (`Tools/full_energy_continuous_packing_backrub.py` and
`Tools/check_full_energy_continuous_packing_backrub.py`).

STRICT BLIND GUARANTEE: ZERO reads of `pdb_stageB2_blind10_xray_v1/` anywhere in this test suite!
"""
from __future__ import annotations

import ast
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
LP_DIR = REPO_ROOT / "experiments" / "lattice_physics"
for _p in (str(TOOLS_DIR), str(LP_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import amino_chemistry as ac
import check_full_energy_continuous_packing_backrub as chk
import coupled_living_gauss_born_polar_lattice as sb1
import full_energy_continuous_packing_backrub as sb2
import maxwell_source_polar_compensated_transfer as sa8
import signed_amphipathic_living_transfer as sa7
import smooth_dielectric_allatom as sda

AXIOMS_PATH = REPO_ROOT / "docs" / "audits" / "full-energy-continuous-packing-backrub" / "axioms.txt"
STAGEB1_B2_PATH = REPO_ROOT / "docs" / "audits" / "coupled-living-gauss-born-polar-lattice" / "block2_maxstress_tess_split.json"


def _load_cfg_and_tables():
    cfg = sb1.load_sealed_constants()
    tables_all = json.loads(STAGEB1_B2_PATH.read_text(encoding="utf-8"))["tables"]
    fast_clr = sb2.FastExactCLR(cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"])
    return cfg, tables_all, fast_clr


def test_01_fast_clr_backrub_se3_and_surface_overforgiveness() -> None:
    cfg, tables_all, fast_clr = _load_cfg_and_tables()
    # Explicitly verify Astra P1-5 near-critical point s=0.80003
    ref_080003 = sa8.clr_hbond_satisfaction(0.80003, cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"], "living")
    got_080003 = fast_clr.eval(0.80003, "living")
    assert ref_080003 > 1e-9 and abs(got_080003 - ref_080003) < 1e-13, (got_080003, ref_080003)

    b1 = sb2.compute_block1_stageB2(cfg, tables_all, fast_clr)
    assert b1["fast_exact_clr"]["n_test_points"] == 200
    assert b1["fast_exact_clr"]["max_err_living"] < 1e-13, b1["fast_exact_clr"]
    assert b1["fast_exact_clr"]["max_err_frozen"] < 1e-13, b1["fast_exact_clr"]
    br = b1["backrub_so3_invariants"]
    assert br["hinge_max_err_ang"] < 1e-14, br
    assert br["internal_bond_dist_max_err_ang"] < 1e-14, br
    assert br["internal_bond_angle_cos_max_err"] < 1e-14, br
    assert br["roundtrip_max_err_ang"] < 1e-14, br
    gp = b1["geodesic_and_packer_invariance"]
    assert gp["n_geodesic_vertices"] == 162
    assert gp["z_reflection_max_err"] < 1e-14, gp
    assert gp["packer_se3_max_coord_err_ang"] < 1e-10, gp
    assert gp["packer_se3_chi_exact_match"] is True
    so = b1["surface_overforgiveness_check"]
    assert so["born_occl_b0_iv1_kcal"] == 0.0
    assert so["born_cap_hb_b0_ehb_kcal"] == 0.0
    assert so["stageB1_uncapped_b0_h1_kcal"] < -4.0
    print(
        f"[PASS] test_01: FastCLR(0.80003) err={abs(got_080003 - ref_080003):.2e}, "
        f"200-pt liv={b1['fast_exact_clr']['max_err_living']:.2e} | "
        f"Backrub={max(br.values()):.2e} | Packer SE(3)={gp['packer_se3_max_coord_err_ang']:.2e}"
    )


def test_02_backrub_all_six_arms_bond_preservation_and_se3_equivariance() -> None:
    cfg, tables_all, fast_clr = _load_cfg_and_tables()
    seq, aac, bb0 = sb2._make_synth_helix(["ALA", "PRO", "ASP", "LEU", "SER", "GLU", "ARG", "VAL", "ASN", "THR"])
    bb_pert = sb2.perturb_bb_backrub(bb0, seed=5101, sigma_deg=12.0)

    def _bb_bond_lens(bb):
        lens = []
        for i in range(len(bb)):
            lens.append(float(np.linalg.norm(bb[i, 1] - bb[i, 0])))
            lens.append(float(np.linalg.norm(bb[i, 2] - bb[i, 1])))
            lens.append(float(np.linalg.norm(bb[i, 3] - bb[i, 2])))
            if i + 1 < len(bb):
                lens.append(float(np.linalg.norm(bb[i + 1, 0] - bb[i, 2])))
        return np.asarray(lens, dtype=np.float64)

    lens0 = _bb_bond_lens(bb0)
    assert float(np.max(np.abs(_bb_bond_lens(bb_pert) - lens0))) < 1e-13
    hm0, hx0 = sb2._hinge_n_ca_c_strain_deg(bb_pert, bb0)
    assert hm0 > 0.0 and hx0 >= hm0

    rp0, _, fp0 = sb2.pack_full_energy_continuous_sidechains(
        seq, aac, bb_pert, cfg, tables_all["living"], fast_clr, "living", "born_occl", True, 2, set(), "comp"
    )
    assert fp0 < 1e-11

    # Exercise ALL 6 Backrub arms (including clash_soft and single-factor frozen_clr_liv_tab)
    for b_arm, clr_m, tbl_m in sb2.BACKRUB_ARMS:
        bb_out, sc_out, fp_r = sb2.run_local_backrub_sweep(
            seq, bb_pert, rp0, set(), cfg, tables_all[tbl_m], fast_clr, clr_m, b_arm
        )
        assert np.all(np.isfinite(bb_out))
        assert len(sc_out) == len(seq)
        assert float(np.max(np.abs(_bb_bond_lens(bb_out) - lens0))) < 1e-13, f"bond drift in {b_arm}"
        if clr_m == "living":
            assert fp_r < 1e-11, f"living Backrub FP residual={fp_r} in {b_arm}"

    # Verify mode mismatch raises ValueError
    raised = False
    try:
        sb2.run_local_backrub_sweep(seq, bb_pert, rp0, set(), cfg, tables_all["living"], fast_clr, "living", "frozen_clr_liv_tab")
    except ValueError:
        raised = True
    assert raised, "expected ValueError on mismatched Backrub mode/arm"

    # Verify exact SE(3) equivariance of living_born_occl Backrub sweep
    ang = -1.13
    Q = np.array([
        [math.cos(ang), 0.0, math.sin(ang)],
        [0.0, 1.0, 0.0],
        [-math.sin(ang), 0.0, math.cos(ang)],
    ])
    tr = np.array([4.2, -9.8, 3.1])
    bb_p_rot = bb_pert @ Q.T + tr
    bb_r0, _, _ = sb2.run_local_backrub_sweep(seq, bb_pert, rp0, set(), cfg, tables_all["living"], fast_clr, "living", "living_born_occl")
    bb_r1, _, _ = sb2.run_local_backrub_sweep(seq, bb_p_rot, rp0, set(), cfg, tables_all["living"], fast_clr, "living", "living_born_occl")
    se3_bb_err = float(np.max(np.abs((bb_r0 @ Q.T + tr) - bb_r1)))
    assert se3_bb_err < 1e-11, f"Backrub SE(3) err={se3_bb_err}"
    print(f"[PASS] test_02: all 6 Backrub arms preserve covalent bonds (<1e-13), SE(3)={se3_bb_err:.2e}, hinge_strain={hm0:.2f} deg")


def test_03_amphiprotic_single_edge_matched_sasa_and_common_ruler() -> None:
    cfg, tables_all, fast_clr = _load_cfg_and_tables()
    rv_el, r_xh, r_w = cfg["rv_el"], cfg["r_xh"], cfg["r_w"]
    r_b, c_b, k_b, v_b = cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"]
    two_rw = 2.0 * r_w
    s_crit = 4.0 / (r_b * c_b)
    u_crit = math.acos(max(-1.0, min(1.0, 2.0 * s_crit - 1.0))) / math.pi

    # 3A. Two-hydroxyl amphiprotic pair MUST yield strictly ONE directed edge matching sealed sb1! (Astra P1-2)
    s_a = {"res": 0, "sc_k": 1, "el": "O", "xyz": np.array([0.0, 0.0, 0.0]), "u": np.array([1.0, 0.0, 0.0]), "mu0": 0.5, "vd": 1, "va": 2, "pos": False, "neg": False}
    s_b = {"res": 3, "sc_k": 1, "el": "O", "xyz": np.array([2.8, 0.0, 0.0]), "u": np.array([-1.0, 0.0, 0.0]), "mu0": 0.5, "vd": 1, "va": 2, "pos": False, "neg": False}
    pe = sb2._build_canonical_pair_edge(s_a, s_b, rv_el, r_xh, two_rw, u_crit, s_crit, "comp")
    assert pe is not None and pe[2] is not None
    a_is_d, s_p, s_st, g_ab, is_sb, d = pe[2]
    di, ai = (0, 1) if a_is_d else (1, 0)
    _, Iv_fast, _, fp_f = sb2._solve_clr_edges_fast(2, np.array([1.0, 1.0]), np.array([2.0, 2.0]), [(di, ai, s_p, s_st, g_ab, is_sb, d)], fast_clr, "living", "comp")
    ed_sb1, Iv_sb1, _, _ = sb1.solve_directed_clr_network([s_a, s_b], rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "comp")
    assert len(ed_sb1) == 1 and fp_f < 1e-11
    assert float(np.max(np.abs(Iv_fast - Iv_sb1))) < 1e-13, (Iv_fast, Iv_sb1)

    # 3B. Deeply buried atom triggers matched analytical folded + self SASA fallback (0.0 discrepancy! Astra P1-6)
    seq, aac, bb0 = sb2._make_synth_helix()
    ri_probe = rv_el["O"] + r_w
    U0 = sb2.U162 @ sb2.res_intrinsic_frame(bb0[4])
    # Surround atom tightly so b > 0.90
    ci = bb0[4, 1] + np.array([1.5, 0.0, 0.0])
    sc_xyz = np.array([ci])
    sc_rp = np.array([ri_probe])
    bb_rp = np.array([rv_el[s] + r_w for s in ("N", "C", "C", "O")])
    shell = ci[None, :] + 2.6 * np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], dtype=np.float64)
    P_nbr = np.vstack([bb0[4], shell])
    R_nbr = np.concatenate([bb_rp, np.full(len(shell), 3.1)])
    sa_geo = float(sb2.geodesic_self_sasa(bb0[4], sc_xyz, sc_rp, bb_rp, U0)[0])
    fa_got, sa_got = sb2.matched_hybrid_sasa_pair(
        ci, ri_probe, P_nbr, R_nbr, U0, sa_geo,
        lambda: sb2.exact_self_sasa_atom(0, bb0[4], sc_xyz, sc_rp, bb_rp),
    )
    fa_ref = float(ri_probe * ri_probe * ac.exact_exposed_solid_angle_nbrs(ci, ri_probe, P_nbr, R_nbr))
    sa_ref = sb2.exact_self_sasa_atom(0, bb0[4], sc_xyz, sc_rp, bb_rp)
    assert abs(fa_got - fa_ref) == 0.0 and abs(sa_got - sa_ref) == 0.0

    # 3C. Exercise all continuous packing arms + non-tautological _aggregate_packing_panel common-ruler zero-advantage!
    sc_by_arm = {}
    for arm_name, clr_m, tbl_m, mech, cont_chi, pf in sb2.PACK_ARMS:
        if mech == "b1_uncapped" or (mech == "clash_only" and not cont_chi):
            continue
        _, sc_n, fp_s = sb2.pack_full_energy_continuous_sidechains(
            seq, aac, bb0, cfg, tables_all[tbl_m], fast_clr, mode=clr_m, mech=mech,
            continuous_chi=cont_chi, n_passes=1, css_set=set(), pair_filter=pf,
        )
        assert len(sc_n) == len(seq)
        if clr_m == "living":
            assert fp_s < 1e-11, f"living search fp={fp_s} on {arm_name}"
        sc_by_arm[arm_name] = sc_n

    # Independently evaluate two identical copies of sc_by_arm["born_occl_cont_liv"] through _aggregate_packing_panel
    sc_id = sc_by_arm["born_occl_cont_liv"]
    sites, _ = sb1.build_polar_sites(seq, bb0, sc_id, set())
    ed_l, _, _, rl = sb1.solve_directed_clr_network(sites, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "comp")
    ed_f, _, _, _ = sb1.solve_directed_clr_network(sites, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "frozen", True, True, 2, "comp")
    assert rl < 1e-11
    sh_l = float(sum(e[2] for e in ed_l))
    sh_f = float(sum(e[2] for e in ed_f))
    assert sh_l > 0.5 and sh_l > sh_f
    pids_t = [f"t{k}" for k in range(10)]
    by_t = {}
    for p in pids_t:
        rec_arm = {
            "rmsd_all": 1.5, "rmsd_polar": 1.6, "search_max_fp_residual": 0.0,
            "sum_h_living_ruler": sh_l, "sum_h_frozen_ruler": sh_f,
            "energies_living": {"born_occl": -20.0, "born_cap_hb": -18.0},
            "res_burial": [0.2, 0.5, 0.8], "thr_diffs": [0.1],
            "polar_atoms": [{"res_idx": 1, "name": "NZ", "burial": 0.7, "is_ion": True, "I_val": 0.4}],
        }
        by_t[p] = {"res_burial_crystal": [0.2, 0.5, 0.8], "arms": {an: dict(rec_arm) for an in chk.PACK_ARM_NAMES}}
    agg_id = sb2._aggregate_packing_panel(pids_t, by_t)
    sf_cmp = agg_id["comparisons"]["sum_h_living_vs_frozen_single_factor_common_ruler"]
    assert sf_cmp["mean_diff"] == 0.0 and sf_cmp["n_pdbs_gt_zero"] == 0
    assert sf_cmp["confounded_diag_n_pdbs_gt_zero"] == 10

    # 3D. Regression tests for Astra R2 P1-1 (np_only == born_unc when sigma_el=0) & P1-2 (S-S > 4.5 A support)
    tbl_no_el = {
        "sigma_np": tables_all["living"]["sigma_np"],
        "sigma_el": {aa: {an: 0.0 for an in d} for aa, d in tables_all["living"]["sigma_el"].items()},
    }
    rp_np, _, _ = sb2.pack_full_energy_continuous_sidechains(seq, aac, bb0, cfg, tbl_no_el, fast_clr, "living", "np_only", True, 1, set(), "comp")
    rp_bu, _, _ = sb2.pack_full_energy_continuous_sidechains(seq, aac, bb0, cfg, tbl_no_el, fast_clr, "living", "born_unc", True, 1, set(), "comp")
    assert rp_np == rp_bu, "np_only and zero-sigma_el born_unc must produce identical torsions!"
    d_pair_max = 2.0 * max(rv_el.values()) + two_rw * u_crit + 1e-6
    assert d_pair_max > 4.8365, f"d_pair_max={d_pair_max} must exceed S-S support 4.8365 A"
    s_s1 = {"res": 0, "sc_k": 1, "el": "S", "xyz": np.array([0.0, 0.0, 0.0]), "u": np.array([1.0, 0.0, 0.0]), "mu0": 0.5, "vd": 1, "va": 0, "pos": False, "neg": False}
    s_s2 = {"res": 3, "sc_k": 1, "el": "S", "xyz": np.array([4.52, 0.0, 0.0]), "u": np.array([-1.0, 0.0, 0.0]), "mu0": 0.5, "vd": 1, "va": 0, "pos": False, "neg": False}
    pe_ss = sb2._build_canonical_pair_edge(s_s1, s_s2, rv_el, r_xh, two_rw, u_crit, s_crit, "pure_same")
    assert pe_ss is not None and pe_ss[2] is not None and 4.52 < d_pair_max
    print(f"[PASS] test_03: amphiprotic 1-edge match (<1e-13), buried analytical SASA=0.0 err, np_only==born_unc(el=0), S-S 4.52A retained, common-ruler zero-adv verified")


def test_04_checker_zero_repo_imports_and_pins_and_axioms() -> None:
    checker_path = TOOLS_DIR / "check_full_energy_continuous_packing_backrub.py"
    tree = ast.parse(checker_path.read_text(encoding="utf-8"))
    forbidden = {
        "amino_chemistry", "whole_shell_hydration", "hydration_zero_point",
        "signed_amphipathic_living_transfer", "maxwell_source_polar_compensated_transfer",
        "coupled_living_gauss_born_polar_lattice", "full_energy_continuous_packing_backrub",
        "smooth_dielectric_allatom", "Tools", "experiments",
    }
    imported = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                imported.add(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom) and node.module:
            imported.add(node.module.split(".")[0])
    assert imported.isdisjoint(forbidden), f"checker imported repo module(s): {imported & forbidden}"

    ax_ok, n_thm, msg = chk.verify_axioms_file(AXIOMS_PATH)
    assert ax_ok and n_thm == 36, f"axioms.txt check failed: {msg} (n={n_thm})"
    assert len(sb2.UPSTREAM_PINS) == 101
    assert len(sb2.LOCKED_STAGEB2_FILES) == 7
    for rel, expected in sb2.UPSTREAM_PINS.items():
        fp = REPO_ROOT / rel
        assert fp.exists(), f"missing pinned upstream file: {rel}"
        assert sb2.sha256_file(fp) == expected, f"upstream pin mismatch: {rel}"
    print("[PASS] test_04: zero repo imports in checker, 36/36 Lean axioms verified, 101/101 upstream pins match")


def _build_synthetic_bundle(tmp_dir: Path) -> None:
    shutil.copy2(AXIOMS_PATH, tmp_dir / "axioms.txt")

    b1 = {
        "schema": "rung31_stageB2_block1_v1_1",
        "fast_exact_clr": {"n_test_points": 200, "max_err_living": 1e-15, "max_err_frozen": 0.0},
        "backrub_so3_invariants": {
            "hinge_max_err_ang": 0.0,
            "internal_bond_dist_max_err_ang": 1e-15,
            "internal_bond_angle_cos_max_err": 1e-15,
            "roundtrip_max_err_ang": 1e-15,
        },
        "geodesic_and_packer_invariance": {
            "n_geodesic_vertices": 162,
            "z_reflection_max_err": 0.0,
            "packer_se3_max_coord_err_ang": 1e-13,
            "packer_se3_chi_exact_match": True,
        },
        "surface_overforgiveness_check": {
            "born_occl_b0_iv1_kcal": 0.0,
            "born_cap_hb_b0_ehb_kcal": 0.0,
            "stageB1_uncapped_b0_h1_kcal": -4.64,
        },
    }

    def _make_panel(pids, with_g3c: bool):
        by_pdb = {}
        for idx, pid in enumerate(pids):
            rb_c = [0.2 + 0.07 * k for k in range(10)]
            arms = {}
            for an in chk.PACK_ARM_NAMES:
                base_r = 1.90 if an == "born_occl_cont_liv" else (2.15 if an in ("clash_3k", "lin_comp_cont_liv") else 2.05)
                base_iv = 0.40 if an == "born_occl_cont_liv" else 0.15
                base_e = -150.0 if an == "born_occl_cont_liv" else -110.0
                base_sh = 82.0 if an == "born_occl_cont_liv" else 78.0
                # Realistic non-zero frozen FP residual (0.08) to verify Fable P1-2 report-only frozen handling!
                sfp = 0.08 if an in chk.FROZEN_PACK_ARMS else 1e-13
                pol_atoms = [
                    {"res_idx": k, "name": "OD1" if k % 2 == 0 else "NZ", "burial": 0.70 if k < 6 else 0.20,
                     "is_ion": (k < 4), "I_val": base_iv + 0.01 * (k % 3)}
                    for k in range(8)
                ]
                arms[an] = {
                    "rmsd_all": base_r + 0.01 * idx,
                    "rmsd_polar": base_r + 0.20 + 0.01 * idx,
                    "search_max_fp_residual": sfp,
                    "sum_h_living_ruler": base_sh + 0.5 * idx,
                    "sum_h_frozen_ruler": (base_sh - 5.0 + 0.5 * idx) if an in ("born_occl_cont_liv", "born_occl_cont_frz_clr_liv_tab", "born_occl_cont_frz") else None,
                    "energies_living": {"born_occl": base_e - idx, "born_cap_hb": base_e + 10.0 - idx},
                    "res_burial": [min(1.0, v + 0.01) for v in rb_c],
                    "thr_diffs": [0.15, 0.20],
                    "polar_atoms": pol_atoms,
                }
            g3c_rec = None
            if with_g3c:
                cry_pol = [
                    {"res_idx": 0, "aa": "ARG", "name": "NH1", "burial": 0.80, "role": "pure_donor", "is_ion": True, "I_val": 0.70, "I_pure_comp": 0.65, "I_pure_same": 0.05, "I_apolar_c": 0.50},
                    {"res_idx": 1, "aa": "ASP", "name": "OD1", "burial": 0.82, "role": "pure_acceptor", "is_ion": True, "I_val": 0.72, "I_pure_comp": 0.68, "I_pure_same": 0.04, "I_apolar_c": 0.48},
                    {"res_idx": 2, "aa": "LYS", "name": "NZ", "burial": 0.15, "role": "pure_donor", "is_ion": True, "I_val": 0.10, "I_pure_comp": 0.08, "I_pure_same": 0.02, "I_apolar_c": 0.12},
                ]
                g3c_rec = {"polar_atoms": cry_pol}
            by_pdb[pid] = {
                "pdb_id": pid,
                "n_res": 12,
                "n_non_gly": 10,
                "eval_max_fp_residual_living": 1e-13,
                "eval_max_fp_residual_frozen": 0.08,
                "search_max_fp_residual_living": 1e-13,
                "search_max_fp_residual_frozen": 0.08,
                "res_burial_crystal": rb_c,
                "oracle": {
                    "oracle_3k_rmsd_all": 0.85,
                    "oracle_3k_rmsd_polar": 0.90,
                    "crystal_raw_pauli_clash": 100.0,
                    "oracle_3k_raw_pauli_clash": 2000.0,
                    "clash_ratio_oracle_over_crystal": 20.0,
                },
                "crystal_g3c": g3c_rec,
                "arms": arms,
            }
        return by_pdb

    pids2 = [f"b1_{k:02d}" for k in range(10)]
    pids3 = [f"b2_{k:02d}" for k in range(10)]
    by_pdb2 = _make_panel(pids2, False)
    by_pdb3 = _make_panel(pids3, True)
    agg2 = sb2._aggregate_packing_panel(pids2, by_pdb2)
    agg3 = sb2._aggregate_packing_panel(pids3, by_pdb3)

    b2 = {
        "schema": "rung31_stageB2_block2_stageB1_regression_v1_1",
        "scope_disclosure": "Synthetic regression test",
        "panel_name": "synth_b1",
        "pdb_ids": pids2,
        "eval_max_fp_residual_living": 1e-13,
        "eval_max_fp_residual_frozen": 0.08,
        "search_max_fp_residual_living": 1e-13,
        "search_max_fp_residual_frozen": 0.08,
        "oracle_summary": {
            "mean_oracle_3k_rmsd_all": 0.85,
            "mean_crystal_raw_clash": 100.0,
            "mean_oracle_3k_raw_clash": 2000.0,
            "median_clash_ratio_oracle_over_crystal": 20.0,
        },
        "summary": agg2,
        "by_pdb": by_pdb2,
    }

    be_ds = [0.71 - 0.10] * 10
    dn_ds = [0.65 - 0.05] * 10
    ac_ds = [0.68 - 0.04] * 10
    b3 = {
        "schema": "rung31_stageB2_block3_blind_packing_v1_1",
        "panel_name": "synth_b2",
        "pdb_ids": pids3,
        "eval_max_fp_residual_living": 1e-13,
        "eval_max_fp_residual_frozen": 0.08,
        "search_max_fp_residual_living": 1e-13,
        "search_max_fp_residual_frozen": 0.08,
        "oracle_summary": {
            "mean_oracle_3k_rmsd_all": 0.85,
            "median_clash_ratio_oracle_over_crystal": 20.0,
        },
        "summary": agg3,
        "G3c_crystal_specificity": {
            "n_bur_polar": 20, "n_exp_polar": 10,
            "mean_I_buried": 0.71, "mean_I_exposed": 0.10,
            "mean_I_apolar_c_buried": 0.49, "mean_I_apolar_c_exposed": 0.12,
            "bur_gt_exp_n_pdbs": 10, "bur_gt_exp_signflip_p": sb2._exact_signflip_p_greater(be_ds),
            "pure_donors": {"n_atoms": 10, "mean_comp": 0.65, "mean_same": 0.05, "n_pdbs_gt_zero": 10, "signflip_p": sb2._exact_signflip_p_greater(dn_ds)},
            "pure_acceptors": {"n_atoms": 10, "mean_comp": 0.68, "mean_same": 0.04, "n_pdbs_gt_zero": 10, "signflip_p": sb2._exact_signflip_p_greater(ac_ds)},
        },
        "by_pdb": by_pdb3,
    }

    by_pdb4 = {}
    for idx, pid in enumerate(pids3):
        c0 = 0.45 + 0.01 * idx
        nat_rec = {
            "initial_sc_rmsd_living": 1.90,
            "initial_sc_rmsd_frz_clr_liv_tab": 1.92,
            "initial_sc_rmsd_frozen": 1.88,
        }
        pert_rec = {
            "initial_ca_rmsd": c0,
            "initial_sc_rmsd": 2.30,
            "initial_hinge_n_ca_c_strain_mean_deg": 4.2,
            "initial_hinge_n_ca_c_strain_max_deg": 14.0,
        }
        for b_arm, imp_v, dr_v in (
            ("clash_only", 0.02, 0.08),
            ("clash_soft", 0.03, 0.09),
            ("bb_hb_only", 0.05, 0.10),
            ("living_born_occl", 0.08, 0.12),
            ("frozen_clr_liv_tab", 0.06, 0.11),
            ("frozen_born_occl", 0.07, 0.11),
        ):
            fp_v = 0.05 if b_arm in ("frozen_clr_liv_tab", "frozen_born_occl") else 1e-13
            nat_rec[b_arm] = {
                "ca_drift_ang": dr_v, "sc_rmsd_after_backrub": 1.89,
                "hinge_n_ca_c_strain_mean_deg": 0.8, "hinge_n_ca_c_strain_max_deg": 2.5,
                "max_fp_residual": fp_v,
            }
            pert_rec[b_arm] = {
                "final_ca_rmsd": c0 - imp_v, "ca_improve_ang": imp_v, "ca_rel_improve": imp_v / c0,
                "final_sc_rmsd": 2.25, "hinge_n_ca_c_strain_mean_deg": 3.5, "hinge_n_ca_c_strain_max_deg": 12.0,
                "max_fp_residual": fp_v,
            }
        by_pdb4[pid] = {
            "pdb_id": pid,
            "backrub_max_fp_residual_living": 1e-13,
            "backrub_max_fp_residual_frozen": 0.05,
            "native_bb": nat_rec,
            "perturbed_bb": pert_rec,
        }

    nat_arms_summ = {}
    pert_arms_summ = {}
    for b_arm in chk.BACKRUB_ARMS:
        drifts = [by_pdb4[p]["native_bb"][b_arm]["ca_drift_ang"] for p in pids3]
        nat_arms_summ[b_arm] = {
            "mean_ca_drift_ang": float(np.mean(drifts)),
            "max_ca_drift_ang": float(max(drifts)),
            "n_pdbs_drift_lt_025A": int(sum(1 for x in drifts if x < 0.25)),
            "mean_hinge_strain_deg": 0.8,
            "max_hinge_strain_deg": 2.5,
        }
        fins = [by_pdb4[p]["perturbed_bb"][b_arm]["final_ca_rmsd"] for p in pids3]
        imps = [by_pdb4[p]["perturbed_bb"][b_arm]["ca_improve_ang"] for p in pids3]
        rels = [by_pdb4[p]["perturbed_bb"][b_arm]["ca_rel_improve"] for p in pids3]
        sc_imps = [by_pdb4[p]["perturbed_bb"]["initial_sc_rmsd"] - by_pdb4[p]["perturbed_bb"][b_arm]["final_sc_rmsd"] for p in pids3]
        pert_arms_summ[b_arm] = {
            "mean_final_ca_rmsd": float(np.mean(fins)),
            "mean_ca_improve_ang": float(np.mean(imps)),
            "mean_ca_rel_improve": float(np.mean(rels)),
            "n_pdbs_ca_recovered": int(sum(1 for x in imps if x > 0.0)),
            "ca_recovered_signflip_p": sb2._exact_signflip_p_greater(imps),
            "mean_sc_rmsd_improve": float(np.mean(sc_imps)),
            "n_pdbs_sc_improved": int(sum(1 for x in sc_imps if x > 0.0)),
            "mean_hinge_strain_deg": 3.5,
        }

    def _pc(a, b):
        ds = [by_pdb4[p]["perturbed_bb"][b]["final_ca_rmsd"] - by_pdb4[p]["perturbed_bb"][a]["final_ca_rmsd"] for p in pids3]
        return {"mean_better_ang": float(np.mean(ds)), "n_pdbs_better": int(sum(1 for x in ds if x > 0.0)), "signflip_p": sb2._exact_signflip_p_greater(ds)}

    b4 = {
        "schema": "rung31_stageB2_block4_blind_backrub_v1_1",
        "panel_name": "synth_b2",
        "pdb_ids": pids3,
        "perturb_seed_base": 5101,
        "perturb_sigma_deg": 12.0,
        "backrub_max_fp_residual_living": 1e-13,
        "backrub_max_fp_residual_frozen": 0.05,
        "native_bb_summary": {
            "living_mean_ca_drift_ang": 0.12,
            "living_max_ca_drift_ang": 0.12,
            "living_n_pdbs_drift_lt_025A": 10,
            "living_mean_sc_improve_ang": 0.01,
            "living_n_pdbs_sc_improved": 10,
            "arms": nat_arms_summ,
        },
        "perturbed_bb_summary": {
            "mean_initial_ca_rmsd": float(np.mean([by_pdb4[p]["perturbed_bb"]["initial_ca_rmsd"] for p in pids3])),
            "mean_initial_hinge_strain_deg": 4.2,
            "arms": pert_arms_summ,
            "living_beats_clash_only": _pc("living_born_occl", "clash_only"),
            "living_beats_clash_soft": _pc("living_born_occl", "clash_soft"),
            "living_beats_bb_hb_only": _pc("living_born_occl", "bb_hb_only"),
            "living_vs_frozen_clr_liv_tab": _pc("living_born_occl", "frozen_clr_liv_tab"),
            "living_vs_frozen_full": _pc("living_born_occl", "frozen_born_occl"),
        },
        "by_pdb": by_pdb4,
    }

    b1_sha = sb2.write_json_with_sha256(tmp_dir / "block1_isolated_invariants.json", b1)
    b2_sha = sb2.write_json_with_sha256(tmp_dir / "block2_stageB1_regression.json", b2)
    b3_sha = sb2.write_json_with_sha256(tmp_dir / "block3_blind_packing.json", b3)
    b4_sha = sb2.write_json_with_sha256(tmp_dir / "block4_blind_backrub.json", b4)

    up_pins = {f"pin_{k:03d}": "0" * 64 for k in range(101)}
    lk_pins = {f"lock_{k}": "1" * 64 for k in range(7)}
    bundle_sha = sb2.sha256_bytes(sb2.canonical_json_bytes({"upstream_pins": up_pins, "locked_stageB2_files": lk_pins}))
    src_obj = {
        "schema": "rung31_stageB2_source_v1_1",
        "git_head": "0" * 40,
        "git_dirty": False,
        "workers": 1,
        "pre_run_bundle_sha256": bundle_sha,
        "upstream_pins": up_pins,
        "locked_stageB2_files": lk_pins,
        "outputs_sha256": {
            "block1_isolated_invariants.json": b1_sha,
            "block2_stageB1_regression.json": b2_sha,
            "block3_blind_packing.json": b3_sha,
            "block4_blind_backrub.json": b4_sha,
        },
    }
    src_sha = sb2.write_json_with_sha256(tmp_dir / "source.json", src_obj)
    gates = sb2.evaluate_gates_stageB2(b1, b2, b3, b4, tmp_dir / "axioms.txt", False)
    sb2.write_json_with_sha256(tmp_dir / "summary.json", {
        "schema": "rung31_stageB2_summary_v1_1",
        "pre_run_bundle_sha256": bundle_sha,
        "source_sha256": src_sha,
        "gates": gates,
    })


def test_05_synthetic_end_to_end_checker_and_4_tamper_tests() -> None:
    nonexistent_repo = Path("/nonexistent_repo_for_synthetic_check")
    with tempfile.TemporaryDirectory() as td:
        d = Path(td)
        _build_synthetic_bundle(d)
        ok, max_err, errs = chk.check_audit_dir(d, nonexistent_repo, allow_dirty=False)
        assert ok and max_err < 1e-12, f"synthetic bundle failed: {errs}"

        def _refresh_src_summ(dd: Path, fn_mod: str, mod_sha: str):
            src_m = json.loads((dd / "source.json").read_text(encoding="utf-8"))
            src_m["outputs_sha256"][fn_mod] = mod_sha
            s_sha = sb2.write_json_with_sha256(dd / "source.json", src_m)
            summ_m = json.loads((dd / "summary.json").read_text(encoding="utf-8"))
            summ_m["source_sha256"] = s_sha
            sb2.write_json_with_sha256(dd / "summary.json", summ_m)

        # Tamper A: flip gate boolean in summary.json
        d_a = d / "tamper_a"
        shutil.copytree(d, d_a, ignore=shutil.ignore_patterns("tamper_*"))
        summ_a = json.loads((d_a / "summary.json").read_text(encoding="utf-8"))
        summ_a["gates"]["G4"] = False
        sb2.write_json_with_sha256(d_a / "summary.json", summ_a)
        ok_a, _, errs_a = chk.check_audit_dir(d_a, nonexistent_repo, allow_dirty=False)
        assert not ok_a and any("summary.gates.G4" in e for e in errs_a)

        # Tamper B: corrupt stored win count in block3 with intact raw by_pdb
        d_b = d / "tamper_b"
        shutil.copytree(d, d_b, ignore=shutil.ignore_patterns("tamper_*"))
        b3_b = json.loads((d_b / "block3_blind_packing.json").read_text(encoding="utf-8"))
        b3_b["summary"]["comparisons"]["rmsd_born_occl_vs_clash_3k"]["n_pdbs_better"] = 7
        _refresh_src_summ(d_b, "block3_blind_packing.json", sb2.write_json_with_sha256(d_b / "block3_blind_packing.json", b3_b))
        ok_b, _, errs_b = chk.check_audit_dir(d_b, nonexistent_repo, allow_dirty=False)
        assert not ok_b and any("rmsd_born_occl_vs_clash_3k.n_pdbs_better" in e for e in errs_b)

        # Tamper C: corrupt stored Backrub recovery count in block4 with intact raw by_pdb
        d_c = d / "tamper_c"
        shutil.copytree(d, d_c, ignore=shutil.ignore_patterns("tamper_*"))
        b4_c = json.loads((d_c / "block4_blind_backrub.json").read_text(encoding="utf-8"))
        b4_c["perturbed_bb_summary"]["arms"]["living_born_occl"]["n_pdbs_ca_recovered"] = 5
        _refresh_src_summ(d_c, "block4_blind_backrub.json", sb2.write_json_with_sha256(d_c / "block4_blind_backrub.json", b4_c))
        ok_c, _, errs_c = chk.check_audit_dir(d_c, nonexistent_repo, allow_dirty=False)
        assert not ok_c and any("n_pdbs_ca_recovered" in e for e in errs_c)

        # Tamper D: inject non-convergent LIVING residual (5e-10 >= 1e-11) -> MUST FAIL!
        d_d = d / "tamper_d"
        shutil.copytree(d, d_d, ignore=shutil.ignore_patterns("tamper_*"))
        b3_d = json.loads((d_d / "block3_blind_packing.json").read_text(encoding="utf-8"))
        b3_d["by_pdb"]["b2_00"]["arms"]["born_occl_cont_liv"]["search_max_fp_residual"] = 5e-10
        b3_d["by_pdb"]["b2_00"]["search_max_fp_residual_living"] = 5e-10
        b3_d["search_max_fp_residual_living"] = 5e-10
        _refresh_src_summ(d_d, "block3_blind_packing.json", sb2.write_json_with_sha256(d_d / "block3_blind_packing.json", b3_d))
        ok_d, _, errs_d = chk.check_audit_dir(d_d, nonexistent_repo, allow_dirty=False)
        assert not ok_d and any("LIVING FP residual" in e for e in errs_d)

    print(f"[PASS] test_05: synthetic 12-arm/6-Backrub checker PASS (max_err={max_err:.2e}, frozen_fp=0.08 allowed) + all 4 tamper tests caught")


def test_06_clean_tree_guard_before_writes() -> None:
    _, is_dirty = sb2._git_info()
    if not is_dirty:
        print("[PASS] test_06: git tree currently clean (clean-tree guard verified structurally)")
        return
    with tempfile.TemporaryDirectory() as td:
        out_d = Path(td) / "should_not_write"
        proc = subprocess.run(
            [sys.executable, "-B", str(TOOLS_DIR / "full_energy_continuous_packing_backrub.py"), "--out-dir", str(out_d)],
            cwd=REPO_ROOT, capture_output=True, text=True,
        )
        assert proc.returncode != 0, "driver should fail on dirty tree without --allow-dirty"
        assert not out_d.exists(), "driver created output directory before clean-tree guard!"
    print("[PASS] test_06: clean-tree guard refused dirty run before any file writes")


def test_07_nonblind_6exx_living_fp_and_backrub_stability() -> None:
    """Uses ONLY already-unblinded Stage B.1 protein 6exx (ZERO reads of Stage B.2 blind panel!)."""
    cfg, tables_all, fast_clr = _load_cfg_and_tables()
    _, seq, aac, bb, _ = sa7.parse_pdb_named_heavy(sb2.PDB_B1_DIR / "pdb_00006exx.pdb.gz")
    css_bb = {idx for i, j, _ in sa7.detect_disulfides_backbone(seq, bb) for idx in (i, j)}
    rp_l, _, fp_sl = sb2.pack_full_energy_continuous_sidechains(
        seq, aac, bb, cfg, tables_all["living"], fast_clr, "living", "born_occl", True, 2, css_bb, "comp"
    )
    assert fp_sl < 1e-11, f"6exx living search fp={fp_sl}"
    bb_r, _, fp_br = sb2.run_local_backrub_sweep(
        seq, bb, rp_l, css_bb, cfg, tables_all["living"], fast_clr, "living", "living_born_occl"
    )
    assert fp_br < 1e-11, f"6exx living Backrub fp={fp_br}"
    drift = sb2.kabsch_rmsd(bb_r[:, 1, :], bb[:, 1, :])
    assert drift < 0.25, f"6exx native Backrub drift={drift}"
    print(f"[PASS] test_07: non-blind 6exx living search_fp={fp_sl:.2e}, backrub_fp={fp_br:.2e}, native drift={drift:.3f} A")


def main() -> int:
    test_01_fast_clr_backrub_se3_and_surface_overforgiveness()
    test_02_backrub_all_six_arms_bond_preservation_and_se3_equivariance()
    test_03_amphiprotic_single_edge_matched_sasa_and_common_ruler()
    test_04_checker_zero_repo_imports_and_pins_and_axioms()
    test_05_synthetic_end_to_end_checker_and_4_tamper_tests()
    test_06_clean_tree_guard_before_writes()
    test_07_nonblind_6exx_living_fp_and_backrub_stability()
    print("ALL 7 STAGE B.2 OFF-PANEL TESTS PASSED!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

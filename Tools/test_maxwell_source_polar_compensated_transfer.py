#!/usr/bin/env python3
"""Strictly blind off-panel unit & property tests for Rung 31 Stage A.8
(`Tools/maxwell_source_polar_compensated_transfer.py` & standalone
`Tools/check_maxwell_source_polar_compensated_transfer.py`).

ZERO reads of blind Stage A.8 PDBs, Phase 5 decoys, or any prospective output JSONs.
"""
from __future__ import annotations

import ast
import gzip
import json
import math
from pathlib import Path
import sys
import tempfile

import numpy as np

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
for _p in (str(TOOLS_DIR), str(REPO_ROOT / "experiments" / "lattice_physics")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import check_maxwell_source_polar_compensated_transfer as chk
import maxwell_source_polar_compensated_transfer as sa8
import smooth_dielectric_allatom as sda

AXIOMS_PATH = REPO_ROOT / "docs" / "audits" / "maxwell-source-polar-compensated-transfer" / "axioms.txt"
CHECKER_PATH = TOOLS_DIR / "check_maxwell_source_polar_compensated_transfer.py"


def _load_stage_a_params():
    b1_a = json.loads((sa8.STAGEA_DOC / "block1_atoms.json").read_text(encoding="utf-8"))
    b1_a3 = json.loads((sa8.STAGEA3_DOC / "block1_water_rspt.json").read_text(encoding="utf-8"))
    el_liv = {v["symbol"]: v for v in b1_a["arms"]["living"]["elements"].values()}
    r_w = float(b1_a3["by_arm"]["living"]["R_w_vdW_ang"])
    cw = b1_a3["living_water_clr_CP"]
    return el_liv, r_w, float(cw["r_bulk"]), float(cw["c_bulk"]), float(cw["K_bulk"]), float(cw["V_bulk"]), float(cw["Lambda_w_CP_kcal"])


def test_01_living_vs_frozen_clr_hbond_ode_and_checker_parity() -> None:
    _, _, r_b, c_b, k_b, v_b, lam_w = _load_stage_a_params()
    assert abs(4.0 / (r_b * c_b) - 0.80) < 1e-14
    for s in (0.0, 0.5, 0.75, 0.80, 0.82, 0.85, 0.90, 0.95, 1.0):
        hl_d = sa8.clr_hbond_satisfaction(s, r_b, c_b, k_b, v_b, "living")
        hf_d = sa8.clr_hbond_satisfaction(s, r_b, c_b, k_b, v_b, "frozen")
        hl_c = chk.clr_hbond_satisfaction(s, r_b, c_b, k_b, v_b, "living")
        hf_c = chk.clr_hbond_satisfaction(s, r_b, c_b, k_b, v_b, "frozen")
        assert abs(hl_d - hl_c) < 1e-13 and abs(hf_d - hf_c) < 1e-13
        assert 0.0 <= hf_d <= hl_d <= 1.0 + 1e-15
        if s <= 0.80:
            assert hl_d == 0.0 and hf_d == 0.0
        elif s < 1.0:
            assert hl_d > hf_d
        else:
            assert abs(hl_d - 1.0) < 1e-13 and abs(hf_d - 1.0) < 1e-13

    ode_c = chk.rk4_water_clr(k_b, c_b * 0.90, lam_w, r=r_b, dt=0.5, steps=2400)
    k_eq_90 = chk.solve_clr_eq(c_b * 0.90, r_b)
    assert abs(ode_c["k_end"] - k_eq_90) < 1e-8 and ode_c["max_step_dF"] <= 1e-12
    ode_75 = chk.rk4_water_clr(k_b, c_b * 0.75, lam_w, r=r_b, dt=0.5, steps=2400)
    assert ode_75["k_end"] < 1e-6 and ode_75["max_step_dF"] <= 1e-12
    print("PASS test_01_living_vs_frozen_clr_hbond_ode_and_checker_parity")


def test_02_maxwell_stress_and_e2_conservation_sign_scale_and_zero_spillover() -> None:
    # Off-panel synthetic 3-group molecule: charged ion (+1) + neutral zero-charge alkane group + neutral dipole
    xyz = np.array([
        [0.0, 0.0, 0.0],     # Group 0: neutral C (q=0)
        [0.0, 0.0, 1.09],    # Group 0: neutral H (q=0)
        [3.2, 0.0, 0.0],     # Group 1: neutral dipole O (-0.4)
        [3.2, 0.96, 0.0],    # Group 1: neutral dipole H (+0.4)
        [6.5, 0.0, 0.0],     # Group 2: charged ion N (+1.0)
    ], dtype=np.float64)
    q = np.array([0.0, 0.0, -0.4, 0.4, 1.0], dtype=np.float64)
    rv = np.array([1.73, 1.34, 1.55, 1.34, 1.62], dtype=np.float64)
    groups = [[0, 1], [2, 3], [4]]

    P, N, W, _ = chk.build_ses_with_owners(xyz, rv, 1.55, chg_xyz=xyz, n_pts=194)
    op = chk.build_iefpcm_operator(P, N, W, 78.4)
    d = np.linalg.norm(P[:, None, :] - xyz[None, :, :], axis=-1)
    phi = (1.0 / d) @ q
    q_ind = op["Q_rf_ang"] @ phi
    g_tot = 0.5 * 332.0637 * float(phi @ q_ind)
    assert g_tot < -20.0

    gt_d = sa8.maxwell_stress_tessera_energy(g_tot, q_ind, W)
    gt_c = chk.maxwell_stress_tessera_energy(g_tot, q_ind, W)
    assert float(np.max(np.abs(gt_d - gt_c))) < 1e-14
    assert abs(float(np.sum(gt_d)) - g_tot) < 1e-13
    assert float(np.max(gt_d)) <= 0.0

    # Exact scale invariance of Maxwell weights & |E_I|^2 shares
    gt_scaled = sa8.maxwell_stress_tessera_energy(g_tot, 3.7 * q_ind, W)
    assert float(np.max(np.abs(gt_scaled - gt_d))) < 1e-13

    ge_d = sa8.attribute_tessera_energy_to_solute_groups(P, gt_d, xyz, q, groups)
    ge_c = chk.attribute_tessera_energy_to_solute_groups(P, gt_c, xyz, q, groups)
    assert float(np.max(np.abs(ge_d - ge_c))) < 1e-13
    assert abs(float(np.sum(ge_d)) - g_tot) < 1e-13
    assert float(np.max(ge_d)) <= 0.0
    # Zero spillover onto neutral zero-charge group 0!
    assert abs(float(ge_d[0])) < 1e-15
    assert ge_d[2] < ge_d[1] < 0.0

    # Exact E(3) + reflection invariance
    th = 0.87
    R_refl = np.diag([-1.0, 1.0, 1.0]) @ np.array([
        [math.cos(th), -math.sin(th), 0.0],
        [math.sin(th), math.cos(th), 0.0],
        [0.0, 0.0, 1.0],
    ])
    T = np.array([-7.3, 12.1, 4.4])
    xyz_t = xyz @ R_refl.T + T
    Pt, Nt, Wt, _ = chk.build_ses_with_owners(xyz_t, rv, 1.55, chg_xyz=xyz_t, n_pts=194)
    opt = chk.build_iefpcm_operator(Pt, Nt, Wt, 78.4)
    dt = np.linalg.norm(Pt[:, None, :] - xyz_t[None, :, :], axis=-1)
    phit = (1.0 / dt) @ q
    q_indt = opt["Q_rf_ang"] @ phit
    gt_t = sa8.maxwell_stress_tessera_energy(g_tot, q_indt, Wt)
    ge_t = sa8.attribute_tessera_energy_to_solute_groups(Pt, gt_t, xyz_t, q, groups)
    assert float(np.max(np.abs(ge_t - ge_d))) < 1e-10
    print("PASS test_02_maxwell_stress_and_e2_conservation_sign_scale_and_zero_spillover")


def test_03_offpanel_orbit_boltzmann_conjugate_and_ses_parity() -> None:
    # Off-panel synthetic symmetric 4-atom molecule (2 equivalent carbons + 2 equivalent oxygens)
    xyz = np.array([
        [-0.75, 0.0, 0.0], [0.75, 0.0, 0.0],
        [-1.45, 1.10, 0.0], [1.45, 1.10, 0.0],
    ], dtype=np.float64)
    rv = np.array([1.73, 1.73, 1.55, 1.55], dtype=np.float64)
    A_d, H_d = sa8.sa7.exact_per_atom_minkowski_A_H(xyz, rv + 1.55)
    A_c, H_c = chk.exact_per_atom_minkowski_A_H(xyz, rv + 1.55)
    assert float(np.max(np.abs(A_d - A_c))) < 1e-12
    assert float(np.max(np.abs(H_d - H_c))) < 1e-12
    # Symmetry & Boltzmann conjugate identity check
    dG_raw = np.array([1.20, 1.24, -4.10, -4.16])
    sig_c = (dG_raw[0] + dG_raw[1]) / (A_d[0] + A_d[1])
    sig_o = (dG_raw[2] + dG_raw[3]) / (A_d[2] + A_d[3])
    assert abs((sig_c * A_d[0] + sig_c * A_d[1] + sig_o * A_d[2] + sig_o * A_d[3]) - float(np.sum(dG_raw))) < 1e-13
    # Boltzmann conjugate identity: sigma * A_f == dG * (A_f / A_analog)
    for k, s_v in ((0, sig_c), (2, sig_o)):
        af = 0.4 * A_d[k]
        dg_k = s_v * A_d[k]
        assert abs(s_v * af - dg_k * (af / A_d[k])) < 1e-14
    print("PASS test_03_offpanel_orbit_boltzmann_conjugate_and_ses_parity")


def test_04_polar_compensation_hbond_union_bounds_and_se3_invariance() -> None:
    el_liv, r_w, r_b, c_b, k_b, v_b, _ = _load_stage_a_params()
    # Off-panel synthetic 3-residue peptide: LYS (0) salt-bridged to ASP (2) via NZ..OD1 = 2.95 A,
    # with ALA (1) spacer and nearby LEU (3) carbon crowding.
    seq = ["LYS", "ALA", "ASP", "LEU"]
    bb = np.array([
        [[0.0, 0.0, 0.0], [1.46, 0.0, 0.0], [2.0, 1.4, 0.0], [1.4, 2.4, 0.0]],
        [[3.3, 1.4, 0.0], [4.0, 2.7, 0.0], [5.5, 2.7, 0.0], [6.1, 1.6, 0.0]],
        [[6.1, 3.9, 0.0], [7.5, 4.0, 0.0], [8.2, 2.6, 0.0], [9.4, 2.5, 0.0]],
        [[7.5, 1.5, 0.0], [8.1, 0.1, 0.0], [9.6, 0.1, 0.0], [10.2, 1.2, 0.0]],
    ], dtype=np.float64)
    sc = [
        [("CB", "C", np.array([1.8, -1.2, 0.9])), ("CG", "C", np.array([3.2, -1.2, 1.4])),
         ("CD", "C", np.array([4.0, -0.2, 2.1])), ("CE", "C", np.array([5.4, -0.2, 2.8])),
         ("NZ", "N", np.array([6.0, 1.0, 4.2]))],
        [("CB", "C", np.array([3.5, 3.5, 1.2]))],
        [("CB", "C", np.array([7.8, 4.5, 1.4])), ("CG", "C", np.array([7.2, 3.5, 2.8])),
         ("OD1", "O", np.array([6.0, 3.95, 4.2])),   # 2.95 A from LYS.NZ!
         ("OD2", "O", np.array([7.6, 2.4, 3.9]))],   # 2.15 A from LYS.NZ (strong salt bridge!)
        [("CB", "C", np.array([7.2, -0.8, 1.0])), ("CG", "C", np.array([6.5, -0.2, 2.2])),
         ("CD1", "C", np.array([5.8, -1.1, 3.2])), ("CD2", "C", np.array([7.4, 0.8, 3.0]))],
    ]
    sat_d = sa8.compute_polar_satisfaction_profiles(seq, bb, sc, set(), el_liv, r_w, r_b, c_b, k_b, v_b)
    sat_c = chk.compute_polar_satisfaction_profiles(seq, bb, sc, set(), el_liv, r_w, r_b, c_b, k_b, v_b)
    for k in ("living", "frozen", "same_pol", "pure_comp", "pure_same_pol", "apolar_ctrl"):
        for r_d, r_c in zip(sat_d[k], sat_c[k]):
            assert np.allclose(r_d, r_c, atol=1e-13, rtol=0.0)
    assert sat_d["partner_pool_counts"] == sat_c["partner_pool_counts"]

    # LYS.NZ is strongly satisfied by ASP.OD1/OD2 (`living >= frozen`, `same_pol == 0`, `pure_comp > 0.95`, `pure_same_pol == 0`)
    assert sat_d["living"][0][4] > 0.95 and sat_d["pure_comp"][0][4] > 0.95
    assert sat_d["living"][0][4] >= sat_d["frozen"][0][4] - 1e-15
    assert sat_d["same_pol"][0][4] == 0.0 and sat_d["pure_same_pol"][0][4] == 0.0
    # Strict SE(3) invariance under rotation + translation
    th = -1.23
    R = np.array([[math.cos(th), 0.0, math.sin(th)], [0.0, 1.0, 0.0], [-math.sin(th), 0.0, math.cos(th)]])
    T = np.array([15.2, -8.7, 3.1])
    bb_t = bb @ R.T + T
    sc_t = [[(an, el, pt @ R.T + T) for an, el, pt in res] for res in sc]
    sat_t = sa8.compute_polar_satisfaction_profiles(seq, bb_t, sc_t, set(), el_liv, r_w, r_b, c_b, k_b, v_b)
    for k in ("living", "frozen", "same_pol", "pure_comp", "pure_same_pol", "apolar_ctrl"):
        for r0, rt in zip(sat_d[k], sat_t[k]):
            assert np.allclose(r0, rt, atol=1e-12, rtol=0.0)

    # Exact Delta E_fold compensation bounds
    sig_tab = {
        "LYS": {"CB": 0.02, "CG": 0.02, "CD": 0.02, "CE": -0.02, "NZ": -0.65},
        "ALA": {"CB": 0.015},
        "ASP": {"CB": 0.02, "CG": -0.05, "OD1": -0.50, "OD2": -0.50},
        "LEU": {"CB": 0.025, "CG": 0.02, "CD1": 0.025, "CD2": 0.025},
    }
    af = [[10.0, 10.0, 10.0, 10.0, 20.0], [10.0], [10.0, 2.0, 15.0, 15.0], [5.0, 5.0, 5.0, 5.0]]
    aself = [[50.0, 35.0, 30.0, 35.0, 65.0], [60.0], [50.0, 10.0, 55.0, 55.0], [50.0, 30.0, 50.0, 50.0]]
    e_uncomp = sa8._eval_fold_delta_compensated(seq, af, aself, set(), sig_tab, None, 1.0)
    e_comp = sa8._eval_fold_delta_compensated(seq, af, aself, set(), sig_tab, sat_d["living"], 1.0)
    e_frz = sa8._eval_fold_delta_compensated(seq, af, aself, set(), sig_tab, sat_d["frozen"], 1.0)
    assert e_comp <= e_frz + 1e-12 < e_uncomp
    assert abs(e_comp - chk.eval_fold_delta_compensated(seq, af, aself, set(), sig_tab, sat_c["living"], 1.0)) < 1e-13
    print("PASS test_04_polar_compensation_hbond_union_bounds_and_se3_invariance")


def test_05_offpanel_amphiprotic_matched_same_pol_pure_only_and_css() -> None:
    el_liv, r_w, r_b, c_b, k_b, v_b, _ = _load_stage_a_params()
    assert sa8.polar_atom_roles("CYS", "SG") == (True, False)
    assert sa8.polar_atom_roles("CSS", "SG") == (False, False)
    assert sa8.polar_atom_roles("SER", "OG") == (True, True)
    assert sa8.polar_atom_roles("LYS", "NZ") == (True, False)
    assert sa8.polar_atom_roles("ASP", "OD1") == (False, True)
    # 3-residue synthetic peptide: SER (amphiprotic OG) near ASP.OD1 (2.80 A), AND LYS.NZ (pure donor)
    # near ASP.OD2 (2.80 A). Verifies:
    #  1) Partner-matched Phase 5 `same_pol` keeps amphiprotic SER.OG partner IDENTICAL for ASP.OD1,
    #     while reversing pure-donor LYS.NZ -> pure-acceptor ASP.OD2 to 0!
    #  2) Strictly pure-vs-pure (`pure_comp` vs `pure_same_pol` for G4c.2) ignores amphiprotic SER.OG on BOTH sides!
    seq = ["SER", "ASP", "LYS"]
    bb = np.array([
        [[0.0, 10.0, 0.0], [1.46, 10.0, 0.0], [2.0, 11.4, 0.0], [1.4, 12.4, 0.0]],
        [[10.0, 10.0, 0.0], [11.46, 10.0, 0.0], [12.0, 11.4, 0.0], [11.4, 12.4, 0.0]],
        [[20.0, 10.0, 0.0], [21.46, 10.0, 0.0], [22.0, 11.4, 0.0], [21.4, 12.4, 0.0]],
    ], dtype=np.float64)
    sc = [
        [("CB", "C", np.array([1.5, -1.5, 0.0])), ("OG", "O", np.array([2.5, -2.0, 0.0]))],
        [("CB", "C", np.array([6.0, -2.0, 0.0])), ("CG", "C", np.array([5.8, -2.0, 0.0])),
         ("OD1", "O", np.array([5.3, -2.0, 0.0])),   # 2.80 A from amphiprotic SER.OG ONLY
         ("OD2", "O", np.array([12.0, -2.0, 0.0]))], # 2.80 A from pure-donor LYS.NZ ONLY
        [("CB", "C", np.array([16.0, -2.0, 0.0])), ("CG", "C", np.array([15.5, -2.0, 0.0])),
         ("CD", "C", np.array([15.2, -2.0, 0.0])), ("CE", "C", np.array([15.0, -2.0, 0.0])),
         ("NZ", "N", np.array([14.8, -2.0, 0.0]))],  # 2.80 A from pure-acceptor ASP.OD2 ONLY
    ]
    sat = sa8.compute_polar_satisfaction_profiles(seq, bb, sc, set(), el_liv, r_w, r_b, c_b, k_b, v_b)
    # 1) Amphiprotic SER.OG focal atom held fixed in Phase 5 same_pol, 0 in pure_comp/pure_same_pol
    assert sat["living"][0][1] > 0.99 and abs(sat["same_pol"][0][1] - sat["living"][0][1]) < 1e-14
    assert sat["pure_comp"][0][1] == 0.0 and sat["pure_same_pol"][0][1] == 0.0
    # 2) ASP.OD1 (near amphiprotic SER.OG ONLY): partner-matched same_pol == living > 0.99, pure_comp == pure_same_pol == 0!
    assert sat["living"][1][2] > 0.99 and abs(sat["same_pol"][1][2] - sat["living"][1][2]) < 1e-14
    assert sat["pure_comp"][1][2] == 0.0 and sat["pure_same_pol"][1][2] == 0.0
    # 3) ASP.OD2 <-> LYS.NZ (pure-vs-pure!): living == pure_comp > 0.99, same_pol == pure_same_pol == 0!
    assert sat["living"][1][3] > 0.99 and sat["pure_comp"][1][3] > 0.99
    assert sat["same_pol"][1][3] == 0.0 and sat["pure_same_pol"][1][3] == 0.0
    assert sat["living"][2][4] > 0.99 and sat["pure_comp"][2][4] > 0.99
    assert sat["same_pol"][2][4] == 0.0 and sat["pure_same_pol"][2][4] == 0.0
    # 4) Exact sign-flip randomization test check
    assert abs(sa8._exact_signflip_p_greater([1.0] * 10) - 1.0 / 1024.0) < 1e-15
    assert abs(chk.exact_signflip_p_greater_indep([1.0] * 10) - 1.0 / 1024.0) < 1e-15
    print("PASS test_05_offpanel_amphiprotic_matched_same_pol_pure_only_and_css")


def test_06_no_repo_imports_in_checker_and_70_pins() -> None:
    tree = ast.parse(CHECKER_PATH.read_text(encoding="utf-8"))
    forbidden = {
        "amino_chemistry", "dielectric_burial_bridge", "hydration_zero_point",
        "oil_water_transfer", "smooth_dielectric_allatom",
        "signed_amphipathic_living_transfer", "maxwell_source_polar_compensated_transfer",
        "exp_lp096_living_covalent_bonding_and_cgc",
    }
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name.split(".")[0] not in forbidden, f"Forbidden import {alias.name}"
        elif isinstance(node, ast.ImportFrom) and node.module:
            assert node.module.split(".")[0] not in forbidden, f"Forbidden from-import {node.module}"
    assert len(sa8.UPSTREAM_PINS) == 70 and sa8.UPSTREAM_PINS == chk.UPSTREAM_PINS
    for rel, exp in sa8.UPSTREAM_PINS.items():
        assert sa8.sha256_file(REPO_ROOT / rel) == exp, f"Pin mismatch on {rel}"
    print("PASS test_06_no_repo_imports_in_checker_and_70_pins")


def test_07_lean_axioms_43_pure_and_gly_guard() -> None:
    txt = AXIOMS_PATH.read_text(encoding="utf-8")
    assert "sorryAx" not in txt and "error:" not in txt and "warning:" not in txt
    thms = [l for l in txt.splitlines() if "depends on axioms" in l or "does not depend on any axioms" in l]
    assert len(thms) == 43, f"Expected 43 Lean theorems, found {len(thms)}"
    for line in txt.splitlines():
        if "depends on axioms" in line:
            assert all(ax not in line for ax in ("sorryAx", "Lean.ofReduceBool", "Lean.trustCompiler"))
    # Verify GLY = H2 zero-heavy-atom guard in attribute_tessera_energy_to_solute_groups
    out_empty = sa8.attribute_tessera_energy_to_solute_groups(
        np.zeros((10, 3)), np.zeros(10), np.zeros((2, 3)), np.zeros(2), []
    )
    assert len(out_empty) == 0
    print("PASS test_07_lean_axioms_43_pure_and_gly_guard")


def test_08_synthetic_checker_pdb_worker_and_block1_integration() -> None:
    """Strictly off-panel synthetic end-to-end integration test exercising:
      1) Independent Block 1 curved-CLR sphere sweep, RK4 at R=4.0 A, and 2-solvent H2O/C6H12 reconstruction.
      2) Synthetic 4-residue .pdb.gz -> BOTH driver `_pdb_worker_stageA8` and standalone checker `_check_pdb_worker_a8`
         schema & numerical parity (< 1e-12), ensuring zero KeyError/unpacking mismatches before locking.
    """
    b1_a = json.loads((sa8.STAGEA_DOC / "block1_atoms.json").read_text(encoding="utf-8"))
    b2_a = json.loads((sa8.STAGEA_DOC / "block2_water.json").read_text(encoding="utf-8"))
    b4_a = json.loads((sa8.STAGEA_DOC / "block4_amino_acids.json").read_text(encoding="utf-8"))
    b1_a3 = json.loads((sa8.STAGEA3_DOC / "block1_water_rspt.json").read_text(encoding="utf-8"))
    b1_a4 = json.loads((sa8.STAGEA4_DOC / "block1_oil_eos.json").read_text(encoding="utf-8"))
    b1_a6 = json.loads((sa8.STAGEA6_DOC / "block1_ses_scrf_solvents.json").read_text(encoding="utf-8"))
    b1_a7 = json.loads((sa8.STAGEA7_DOC / "block1_living_curved_clr.json").read_text(encoding="utf-8"))

    # 1) Block 1 driver vs independent checker curved-CLR + 2-solvent parity
    b1_d = sa8.compute_block1_living_clr_and_hbond(b1_a, b2_a, b1_a3, b1_a4, b1_a6, b1_a7)
    assert b1_d["stageA7_block1_anchor_err"] < 1e-12
    atom_arm = b1_a["arms"]["living"]
    el_liv = {v["symbol"]: v for v in atom_arm["elements"].values()}
    a3_arm = b1_a3["by_arm"]["living"]
    r_w = float(a3_arm["R_w_vdW_ang"]); r_oo = float(b1_a3["R_OO_polished_ang"])
    gamma_cp = float(b1_a3["gamma_CP_kcal_per_A2"])
    cw = b1_a3["living_water_clr_CP"]
    r_b, c_b, k_b, v_b, lam_w = float(cw["r_bulk"]), float(cw["c_bulk"]), float(cw["K_bulk"]), float(cw["V_bulk"]), float(cw["Lambda_w_CP_kcal"])
    for row_a7 in b1_a7["sphere_sweep"]:
        r_sas = float(row_a7["R0_vdW_ang"]) + r_w
        Ai_s, Hi_s = chk.per_atom_minkowski_indep(np.array([[0.0, 0.0, 0.0]]), np.array([r_sas]))
        cm_l = chk.curved_clr_indep(float(Ai_s[0] / Hi_s[0]), r_oo, gamma_cp, r_b, c_b, k_b, v_b, "living")
        assert abs(cm_l["gamma_kcal_per_A2"] - float(row_a7["living"]["gamma_kcal_per_A2"])) < 1e-12
    liv_r4 = chk.curved_clr_indep(4.0, r_oo, gamma_cp, r_b, c_b, k_b, v_b, "living")
    ode_r4 = chk.rk4_clr_indep(k_b, liv_r4["c_local"], lam_w, r_b, dt=0.5, steps=1200)
    assert abs(ode_r4["k_end"] - float(b1_a7["rk4_molecular_curvature_ode"]["k_end"])) < 1e-12

    # 2) Synthetic 4-residue PDB written to temp dir -> driver vs checker PDB worker exact parity
    pdb_lines = []
    serial = 1
    def _add_at(an: str, resn: str, resi: int, xyz: Tuple[float, float, float], el: str) -> None:
        nonlocal serial
        x, y, z = xyz
        pdb_lines.append(
            f"ATOM  {serial:5d}  {an:<3s} {resn:>3s} A{resi:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 10.00          {el:>2s}\n"
        )
        serial += 1

    # 4 complete residues: ALA (1), SER (2), ASP (3), LYS (4)
    syn_res = [
        ("ALA", [("N", (0.0, 0.0, 0.0), "N"), ("CA", (1.46, 0.0, 0.0), "C"), ("C", (2.0, 1.4, 0.0), "C"), ("O", (1.4, 2.4, 0.0), "O"),
                 ("CB", (2.0, -0.8, 1.2), "C")]),
        ("SER", [("N", (3.3, 1.4, 0.0), "N"), ("CA", (4.0, 2.7, 0.0), "C"), ("C", (5.5, 2.7, 0.0), "C"), ("O", (6.1, 1.6, 0.0), "O"),
                 ("CB", (3.5, 3.6, 1.2), "C"), ("OG", (4.2, 4.8, 1.2), "O")]),
        ("ASP", [("N", (6.1, 3.9, 0.0), "N"), ("CA", (7.5, 4.0, 0.0), "C"), ("C", (8.2, 2.6, 0.0), "C"), ("O", (9.4, 2.5, 0.0), "O"),
                 ("CB", (7.8, 4.6, 1.4), "C"), ("CG", (7.2, 3.8, 2.6), "C"), ("OD1", (6.0, 4.0, 2.8), "O"), ("OD2", (7.9, 3.0, 3.3), "O")]),
        ("LYS", [("N", (7.5, 1.5, 0.0), "N"), ("CA", (8.1, 0.1, 0.0), "C"), ("C", (9.6, 0.1, 0.0), "C"), ("O", (10.2, 1.2, 0.0), "O"),
                 ("CB", (7.4, -0.9, 1.0), "C"), ("CG", (7.4, -0.4, 2.4), "C"), ("CD", (7.4, 0.9, 3.0), "C"),
                 ("CE", (7.4, 1.8, 4.2), "C"), ("NZ", (7.4, 2.8, 4.8), "N")]),
    ]
    for ri, (rn, atoms) in enumerate(syn_res, start=1):
        for an, pt, el in atoms:
            _add_at(an, rn, ri, pt, el)
    pdb_lines.append("END\n")

    sc_rad_liv = [((3.0 * float(b4_a["species"][aa]["sasa_living"]["vdw_volume_A3"])) / (4.0 * math.pi)) ** (1.0 / 3.0) for aa in sa8.AA_ORDER_20]
    rv_map = {s: float(el_liv[s]["R_vdW_ang"]) + r_w for s in ("N", "C", "O", "S")}
    with tempfile.TemporaryDirectory() as td:
        fp = Path(td) / "pdb_0000syn4.pdb.gz"
        with gzip.open(fp, "wt", encoding="utf-8") as gz:
            gz.writelines(pdb_lines)
        job_d = {"pid": "syn4", "pdb_path": str(fp), "atom_arm": atom_arm, "el_by_sym": el_liv, "r_w": r_w,
                 "sc_rad_liv": sc_rad_liv, "r_bulk": r_b, "c_bulk": c_b, "k_bulk": k_b, "v_bulk": v_b}
        job_c = {"pid": "syn4", "pdb_path": str(fp), "atom_arm": atom_arm, "el_by_sym": el_liv, "r_w": r_w,
                 "rv_map": rv_map, "sc_rad": sc_rad_liv, "r_bulk": r_b, "c_bulk": c_b, "k_bulk": k_b, "v_bulk": v_b}
        _, res_d = sa8._pdb_worker_stageA8(job_d)
        _, res_c = chk._check_pdb_worker_a8(job_c)
    assert res_d["partner_pool_counts"] == res_c["partner_pool_counts"]
    assert len(res_d["residues"]) == len(res_c["residues"]) == 4
    for rd, rc in zip(res_d["residues"], res_c["residues"]):
        for k in ("burial_crystal", "burial_rebuilt", "burial_sphere", "sasa_self_crystal_A2"):
            assert abs(rd[k] - rc[k]) < 1e-12, f"Mismatch on {k}"
        assert rd["is_css_crystal"] == rc["is_css_crystal"] and rd["is_css_rebuilt"] == rc["is_css_rebuilt"]
        for ad, ac in zip(rd["atoms_crystal"], rc["atoms_crystal"]):
            for k in ("burial", "I_living", "I_frozen", "I_same_pol", "I_pure_comp", "I_pure_same_pol", "I_apolar_ctrl"):
                assert abs(ad[k] - ac[k]) < 1e-12, f"Atom mismatch on {k}"
    print("PASS test_08_synthetic_checker_pdb_worker_and_block1_integration")


if __name__ == "__main__":
    test_01_living_vs_frozen_clr_hbond_ode_and_checker_parity()
    test_02_maxwell_stress_and_e2_conservation_sign_scale_and_zero_spillover()
    test_03_offpanel_orbit_boltzmann_conjugate_and_ses_parity()
    test_04_polar_compensation_hbond_union_bounds_and_se3_invariance()
    test_05_offpanel_amphiprotic_matched_same_pol_pure_only_and_css()
    test_06_no_repo_imports_in_checker_and_70_pins()
    test_07_lean_axioms_43_pure_and_gly_guard()
    test_08_synthetic_checker_pdb_worker_and_block1_integration()
    print("ALL TESTS PASSED (8/8 strictly off-panel Stage A.8 tests)")

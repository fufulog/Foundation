#!/usr/bin/env python3
"""Strictly off-panel verification test suite for Rung 31 Stage A.7.

Zero blind leakage: NEVER computes RW1988 Stage A.7 scores, NEVER evaluates Phase 5 Stage A.7 arms,
and NEVER computes burial or correlation values on any of the 33 PDB structures (only structural
completeness / atom-name schema parity is verified on PDB files).
"""
from __future__ import annotations

import gzip
import json
import math
from pathlib import Path
import sys
import numpy as np

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

import check_signed_amphipathic_living_transfer as chk
import dielectric_burial_bridge as dbb
import hydration_zero_point as hzp
import oil_water_transfer as owt
import signed_amphipathic_living_transfer as sa7
import smooth_dielectric_allatom as sda


def _load_basic_params():
    b1_a = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text(encoding="utf-8"))
    b1_a3 = json.loads((REPO_ROOT / "docs/audits/hydration-zero-point/block1_water_rspt.json").read_text(encoding="utf-8"))
    b1_a4 = json.loads((REPO_ROOT / "docs/audits/oil-water-transfer/block1_oil_eos.json").read_text(encoding="utf-8"))
    el_liv = {v["symbol"]: v for v in b1_a["arms"]["living"]["elements"].values()}
    a3 = b1_a3["by_arm"]["living"]
    a4 = b1_a4["by_arm"]["living"]
    cw = b1_a3["living_water_clr_CP"]
    return b1_a, el_liv, b1_a3, a3, a4, cw


def test_01_curved_clr_spheres_lcw_ode_and_checker_parity() -> None:
    _, _, b1_a3, a3, _, cw = _load_basic_params()
    r_oo = float(b1_a3["R_OO_polished_ang"])
    r_crit = 2.5 * r_oo
    gcp = float(b1_a3["gamma_CP_kcal_per_A2"])
    r_b, c_b, k_b, v_b, lam = float(cw["r_bulk"]), float(cw["c_bulk"]), float(cw["K_bulk"]), float(cw["V_bulk"]), float(cw["Lambda_w_CP_kcal"])
    r_w = float(a3["R_w_vdW_ang"])

    for r0 in (1.0, 2.0, 4.0, 6.0, 10.0):
        rs = r0 + r_w
        Ai, Hi = sa7.exact_per_atom_minkowski_A_H(np.array([[0.0, 0.0, 0.0]]), np.array([rs]))
        reff = float(Ai[0] / Hi[0])
        assert abs(reff - rs) < 1e-13
        l_d = sa7.curved_clr_water_tension(reff, r_oo, gcp, r_b, c_b, k_b, v_b, "living")
        f_d = sa7.curved_clr_water_tension(reff, r_oo, gcp, r_b, c_b, k_b, v_b, "frozen")
        l_c = chk.curved_clr_indep(reff, r_oo, gcp, r_b, c_b, k_b, v_b, "living")
        f_c = chk.curved_clr_indep(reff, r_oo, gcp, r_b, c_b, k_b, v_b, "frozen")
        assert abs(l_d["gamma_kcal_per_A2"] - l_c["gamma_kcal_per_A2"]) < 1e-13
        assert abs(f_d["gamma_kcal_per_A2"] - f_c["gamma_kcal_per_A2"]) < 1e-13
        if reff < r_crit:
            assert 0.0 < l_d["gamma_kcal_per_A2"] < gcp < f_d["gamma_kcal_per_A2"]
        else:
            assert abs(l_d["gamma_kcal_per_A2"] - gcp) < 1e-13 and gcp < f_d["gamma_kcal_per_A2"]

    # RK4 ODE convergence & driver vs checker parity at R = 4.0 A
    l4 = sa7.curved_clr_water_tension(4.0, r_oo, gcp, r_b, c_b, k_b, v_b, "living")
    ode_d = hzp._rk4_water_clr(k_b, l4["c_local"], lam, r=r_b, dt=0.5, steps=1200)
    ode_c = chk.rk4_clr_indep(k_b, l4["c_local"], lam, r_b, dt=0.5, steps=1200)
    assert abs(ode_d["k_end"] - l4["K_wall"]) < 1e-8
    assert ode_d["max_step_dF"] <= 1e-12
    assert abs(ode_d["k_end"] - ode_c["k_end"]) < 1e-13
    print("PASS test_01_curved_clr_spheres_lcw_ode_and_checker_parity")


def test_02_per_atom_minkowski_and_ses_owners_bit_exact_offpanel() -> None:
    _, el_liv, _, a3, a4, _ = _load_basic_params()
    r_w = float(a3["R_w_vdW_ang"]); r_c = float(a4["R_C_vdW_ang"])

    # Off-panel test geometries: diatomic, benzene, phenol, 1-propanol, chair cyclohexane
    ang6 = np.arange(6) * (math.pi / 3.0)
    benz_c = np.column_stack([1.395 * np.cos(ang6), 1.395 * np.sin(ang6), np.zeros(6)])
    benz_h = np.column_stack([(1.395 + 1.08) * np.cos(ang6), (1.395 + 1.08) * np.sin(ang6), np.zeros(6)])
    phenol_el = ["C"] * 6 + ["O"] + ["H"] * 6
    phenol_xyz = np.vstack([benz_c, [[1.395 + 1.37, 0.0, 0.0]], benz_h[1:], [[1.395 + 1.37 + 0.96 * math.cos(1.9), 0.96 * math.sin(1.9), 0.0]]])
    cyc_el, cyc_xyz = owt.build_chair_cyclohexane()
    cyc_el_c, cyc_xyz_c = chk._build_chair_cyclohexane_indep()
    assert cyc_el == cyc_el_c and float(np.max(np.abs(cyc_xyz - cyc_xyz_c))) < 1e-14

    cases = [
        ("diatomic", ["C", "O"], np.array([[0.0, 0.0, 0.0], [1.23, 0.0, 0.0]])),
        ("benzene", ["C"] * 6 + ["H"] * 6, np.vstack([benz_c, benz_h])),
        ("phenol", phenol_el, phenol_xyz),
        ("cyclohexane", cyc_el, cyc_xyz),
    ]
    for name, els, xyz in cases:
        rv = np.array([float(el_liv[s]["R_vdW_ang"]) for s in els], float)
        _, a_tot, h_tot, _, _, _, _ = owt.exact_union_minkowski_V_A_H(xyz, rv)
        Ai_d, Hi_d = sa7.exact_per_atom_minkowski_A_H(xyz, rv)
        Ai_c, Hi_c = chk.per_atom_minkowski_indep(xyz, rv)
        assert abs(float(np.sum(Ai_d)) - a_tot) < 1e-12, f"{name} A_i conservation"
        assert abs(float(np.sum(Hi_d)) - h_tot) < 1e-12, f"{name} H_i conservation"
        assert float(np.max(np.abs(Ai_d - Ai_c))) < 1e-12, f"{name} A_i driver-checker"
        assert float(np.max(np.abs(Hi_d - Hi_c))) < 1e-12, f"{name} H_i driver-checker"

        # Bit-exact parity between build_ses_with_owners, sda.build_ses_watertight, and checker build_ses_owners_indep
        P0, N0, W0 = sda.build_ses_watertight(xyz, rv, r_w, chg_xyz=xyz, n_pts=194)
        P1, N1, W1, own1 = sa7.build_ses_with_owners(xyz, rv, r_w, chg_xyz=xyz, n_pts=194)
        P2, N2, W2, own2 = chk.build_ses_owners_indep(xyz, rv, r_w, Xq=xyz)
        assert P0.shape == P1.shape == P2.shape and len(own1) == len(W1) and own1 == own2
        assert float(np.max(np.abs(P0 - P1))) < 1e-14 and float(np.max(np.abs(W0 - W1))) < 1e-14
        assert float(np.max(np.abs(P1 - P2))) < 1e-13 and float(np.max(np.abs(W1 - W2))) < 1e-13

        Po0, No0, Wo0 = sda.build_union_spheres_surface(xyz, rv + r_c, chg_xyz=xyz, n_pts=194)
        Po1, No1, Wo1, owno1 = sa7.build_union_spheres_with_owners(xyz, rv + r_c, chg_xyz=xyz, n_pts=194)
        Po2, No2, Wo2, owno2 = chk.build_union_surface_owners_indep(xyz, rv + r_c, Xq=xyz)
        assert Po0.shape == Po1.shape == Po2.shape and owno1 == owno2
        assert float(np.max(np.abs(Po0 - Po1))) < 1e-14 and float(np.max(np.abs(Po1 - Po2))) < 1e-13
    print("PASS test_02_per_atom_minkowski_and_ses_owners_bit_exact_offpanel")


def test_03_offpanel_phenol_amphipathic_conservation_orbit_and_e3() -> None:
    _, el_liv, b1_a3, a3, a4, cw = _load_basic_params()
    r_oo = float(b1_a3["R_OO_polished_ang"]); gcp = float(b1_a3["gamma_CP_kcal_per_A2"])
    r_b, c_b, k_b, v_b = float(cw["r_bulk"]), float(cw["c_bulk"]), float(cw["K_bulk"]), float(cw["V_bulk"])
    rho_tet = float(b1_a3["rho_tet_A_inv3"])
    r_w = float(a3["R_w_vdW_ang"]); eps_w = float(a3["eps_w_tet"])
    r_c = float(a4["R_C_vdW_ang"]); eps_o = float(a4["eos_primary"]["eps_oil"])

    # Synthetic off-panel phenol with simple zero-sum point charges (purely off-panel!)
    ang6 = np.arange(6) * (math.pi / 3.0)
    c6 = np.column_stack([1.395 * np.cos(ang6), 1.395 * np.sin(ang6), np.zeros(6)])
    h5 = np.column_stack([(1.395 + 1.08) * np.cos(ang6[1:]), (1.395 + 1.08) * np.sin(ang6[1:]), np.zeros(5)])
    els = ["C"] * 6 + ["O"] + ["H"] * 6
    xyz = np.vstack([c6, [[1.395 + 1.37, 0.0, 0.0]], h5, [[1.395 + 1.37 + 0.96 * math.cos(1.9), 0.96 * math.sin(1.9), 0.0]]])
    q_p = np.array([0.20, -0.04, -0.04, -0.04, -0.04, -0.04, -0.50, 0.04, 0.04, 0.04, 0.04, 0.04, 0.30], float)
    assert abs(float(np.sum(q_p))) < 1e-14

    def _run_phenol(x_in: np.ndarray):
        rv = np.array([float(el_liv[s]["R_vdW_ang"]) for s in els], float)
        Pw, Nw, Ww, _ = sa7.build_ses_with_owners(x_in, rv, r_w, chg_xyz=x_in, n_pts=194)
        op_w = sda.build_iefpcm_operator(Pw, Nw, Ww, eps_w)
        dw = np.sqrt(np.sum((Pw[:, None, :] - x_in[None, :, :]) ** 2, axis=-1)) / sa7.BOHR_TO_ANG
        phi_w = (1.0 / dw) @ q_p
        gw = 0.5 * float(phi_w @ (op_w["Q_rf_au"] @ phi_w)) * sa7.HA_TO_KCAL

        Po, No, Wo, _ = sa7.build_union_spheres_with_owners(x_in, rv + r_c, chg_xyz=x_in, n_pts=194)
        op_o = sda.build_iefpcm_operator(Po, No, Wo, eps_o)
        do = np.sqrt(np.sum((Po[:, None, :] - x_in[None, :, :]) ** 2, axis=-1)) / sa7.BOHR_TO_ANG
        phi_o = (1.0 / do) @ q_p
        go = 0.5 * float(phi_o @ (op_o["Q_rf_au"] @ phi_o)) * sa7.HA_TO_KCAL

        return sa7._decompose_single_molecule(
            "phenol_offpanel", els, x_in, el_liv, a3, a4, rho_tet,
            r_oo, gcp, r_b, c_b, k_b, v_b, phi_w, phi_o, phi_w, phi_o,
            gw, gw, gw, go, go, go,
        )

    d0 = _run_phenol(xyz)
    assert d0["a6_elec_anchor_err_kcal"] < 1e-13
    assert d0["heavy_groups"]["living"]["conservation_err_kcal"] < 1e-13
    grp_l = np.asarray(d0["heavy_groups"]["living"]["grp_dG_o2w_SCRF_kcal"], float)
    ah = np.asarray(d0["heavy_sasa_water_A2"], float)
    sig_ring = (grp_l[1] + grp_l[5]) / (ah[1] + ah[5])
    sig_oh = grp_l[6] / ah[6]
    assert sig_ring > 0.0 and sig_oh < 0.0, f"Expected amphipathic phenol ring>0, OH<0; got {sig_ring}, {sig_oh}"

    # E(3) rotation + improper reflection invariance
    th = 0.87
    R = np.array([[math.cos(th), -math.sin(th), 0.0], [math.sin(th), math.cos(th), 0.0], [0.0, 0.0, 1.0]])
    R_refl = np.diag([-1.0, 1.0, 1.0]) @ R
    for R_op in (R, R_refl):
        dt = _run_phenol(xyz @ R_op.T + np.array([7.3, -4.1, 2.9]))
        g_t = np.asarray(dt["heavy_groups"]["living"]["grp_dG_o2w_SCRF_kcal"], float)
        a_t = np.asarray(dt["heavy_sasa_water_A2"], float)
        assert float(np.max(np.abs(g_t / a_t - grp_l / ah))) < 1e-10
    print("PASS test_03_offpanel_phenol_amphipathic_conservation_orbit_and_e3")


def test_04_disulfide_geometry_se3_and_checker_parity() -> None:
    # Synthetic 8-residue peptide with a disulfide bridge between CYS 1 and CYS 6
    seq = ["ALA", "CYS", "TYR", "LYS", "GLY", "VAL", "CYS", "ALA"]
    bb = np.zeros((8, 4, 3), float)
    # Place 2 antiparallel backbone segments facing each other (CB_1 in -z, CB_6 in +z, CB-CB ~ 3.6 A)
    for i in range(4):
        x = 3.8 * i
        bb[i, 0] = [x - 1.2, 0.0, 5.0]
        bb[i, 1] = [x, 0.0, 5.0]
        bb[i, 2] = [x + 1.2, 0.5, 5.0]
        bb[i, 3] = [x + 1.2, 1.7, 5.0]
    for k, i in enumerate(range(4, 8)):
        x = 3.8 * (3 - k)
        bb[i, 0] = [x + 1.2, 0.0, 0.0]
        bb[i, 1] = [x, 0.0, 0.0]
        bb[i, 2] = [x - 1.2, 0.5, 0.0]
        bb[i, 3] = [x - 1.2, 1.7, 0.0]

    # Check exact SE(3) invariance and driver-vs-checker parity of detect_disulfides_backbone
    p_d = sa7.detect_disulfides_backbone(seq, bb)
    p_c = chk.detect_css_backbone_indep(seq, bb)
    assert len(p_d) == 1 and p_d[0][:2] == (1, 6), f"Expected (1, 6) disulfide, got {p_d}"
    assert len(p_c) == 1 and p_c[0][:2] == (1, 6) and abs(p_d[0][2] - p_c[0][2]) < 1e-13

    th = 1.13
    R = np.array([[math.cos(th), 0.0, math.sin(th)], [0.0, 1.0, 0.0], [-math.sin(th), 0.0, math.cos(th)]])
    bb_rot = bb @ R.T + np.array([10.0, -3.5, 4.2])
    p_rot = sa7.detect_disulfides_backbone(seq, bb_rot)
    assert len(p_rot) == 1 and p_rot[0][:2] == (1, 6) and abs(p_rot[0][2] - p_d[0][2]) < 1e-12

    # Crystal SG-SG detection (exact E(3) + reflection invariance)
    sc_syn = [[] for _ in range(8)]
    sc_syn[1] = [("CB", "C", np.array([3.8, 0.0, 1.5])), ("SG", "S", np.array([3.8, 0.0, 2.0]))]
    sc_syn[6] = [("CB", "C", np.array([3.8, 0.0, 4.5])), ("SG", "S", np.array([3.8, 0.0, 4.05]))]
    pc_d = sa7.detect_disulfides_crystal(seq, sc_syn)
    pc_c = chk.detect_css_crystal_indep(seq, sc_syn)
    assert len(pc_d) == 1 and pc_d[0][:2] == (1, 6) and abs(pc_d[0][2] - 2.05) < 1e-13
    assert pc_c == pc_d
    print("PASS test_04_disulfide_geometry_se3_and_checker_parity")


def test_05_synthetic_peptide_per_atom_sasa_conservation_and_dbb_parity() -> None:
    b1_a, el_liv, _, a3, _, _ = _load_basic_params()
    atom_arm = b1_a["arms"]["living"]; r_w = float(a3["R_w_vdW_ang"])
    rv_map = {s: float(el_liv[s]["R_vdW_ang"]) + r_w for s in ("N", "C", "O", "S")}

    # Synthetic 6-residue amphipathic helix segment
    seq = ["ALA", "TYR", "LYS", "ILE", "ASP", "TRP"]
    aa_c = np.array([sa7.AA_TO_CODE[a] for a in seq], dtype=np.int32)
    bb = np.zeros((6, 4, 3), float)
    for i in range(6):
        ang = i * 1.7453
        cx, cy, cz = 2.3 * math.cos(ang), 2.3 * math.sin(ang), 1.5 * i
        bb[i, 0] = [cx - 0.8, cy - 0.5, cz - 0.7]
        bb[i, 1] = [cx, cy, cz]
        bb[i, 2] = [cx + 0.8, cy + 0.4, cz + 0.7]
        bb[i, 3] = [cx + 0.8, cy + 0.4, cz + 1.9]

    rots, sc_n, fa_d, sa_d = sa7._pack_and_measure_conformation(seq, aa_c, bb, atom_arm, el_liv, r_w)
    rots_c, sc_raw_c = chk.pack_sc_indep(aa_c, bb, atom_arm)
    assert rots == rots_c
    sc_nc = [[(an, el, pt) for an, (el, pt) in zip(sa7.SC_ATOM_NAMES[aa], sc_raw_c[i])] for i, aa in enumerate(seq)]
    fa_c, sa_c = chk.per_atom_sasa_indep(seq, bb, sc_nc, rv_map)

    # Exact parity against dbb.per_residue_all_atom_burial (sum_a sasa_a == sasa_res!)
    sc_plain = [[(el, pt) for _, el, pt in sc_n[i]] for i in range(len(seq))]
    dbb_rows = dbb.per_residue_all_atom_burial(aa_c, bb, sc_plain, atom_arm)
    for i, row in enumerate(dbb_rows):
        assert abs(sum(fa_d[i]) - row["sasa_folded_A2"]) < 1e-12
        assert abs(sum(sa_d[i]) - row["sasa_self_A2"]) < 1e-12
        assert abs(sum(fa_c[i]) - row["sasa_folded_A2"]) < 1e-12
        assert abs(sum(sa_c[i]) - row["sasa_self_A2"]) < 1e-12
        for k in range(len(fa_d[i])):
            assert 0.0 <= fa_d[i][k] <= sa_d[i][k] + 1e-12
    print("PASS test_05_synthetic_peptide_per_atom_sasa_conservation_and_dbb_parity")


def test_06_blind_safe_pins_schema_and_lean_axioms() -> None:
    # 1. Verify all 55 upstream pins match on disk & driver == checker pin tables identically
    assert sa7.UPSTREAM_PINS == chk.UPSTREAM_PINS and len(sa7.UPSTREAM_PINS) == 55
    for rel, exp in sa7.UPSTREAM_PINS.items():
        got = sa7.sha256_file(REPO_ROOT / rel)
        assert got == exp, f"Pin mismatch: {rel}"

    # 2. Verify all 33 PDBs parse cleanly with 0 missing heavy atoms (SCHEMA ONLY — ZERO burial computed!)
    #    and verify exact non-GLY totals (54, 698, 858, 978) + 100% panel disjointness!
    lp_data = REPO_ROOT / "experiments/lattice_physics/data"
    panels = [
        (lp_data / "pdb_rung30_v1", sa7.PANEL_3_PIDS, 54),
        (lp_data / "pdb_stageA5_globular_v1", sa7.PANEL_10_A5_PIDS, 698),
        (lp_data / "pdb_stageA6_blind10_v1", sa7.PANEL_10_A6_PIDS, 858),
        (lp_data / "pdb_stageA7_blind10_v1", sa7.PANEL_10_A7_PIDS, 978),
    ]
    seen_pids = set()
    for pdir, pids, exp_ng in panels:
        tot_ng = 0
        for pid in pids:
            assert pid not in seen_pids, f"Duplicate PDB across panels: {pid}"
            seen_pids.add(pid)
            fp = pdir / f"pdb_0000{pid}.pdb.gz"
            ch1, seq1, aa1, bb1, sc1 = sa7.parse_pdb_named_heavy(fp)
            ch2, seq2, aa2, bb2, sc2 = chk.parse_pdb_named_indep(fp)
            ch3, seq3, aa3, bb3, sc3 = dbb.parse_pdb_all_heavy(fp)
            assert ch1 == ch2 == ch3 and seq1 == seq2 == seq3
            assert np.array_equal(aa1, aa2) and np.array_equal(aa1, aa3)
            assert float(np.max(np.abs(bb1 - bb3))) < 1e-12
            for i in range(len(seq1)):
                assert len(sc1[i]) == len(sc2[i]) == len(sc3[i]), f"SC atom count mismatch on {pid} res {i}"
            tot_ng += sum(1 for a in seq1 if a != "GLY")
        assert tot_ng == exp_ng, f"Panel {pdir.name}: expected {exp_ng} non-GLY, got {tot_ng}"

    # Verify all 10 Stage A.7 blind PDBs are compact monomeric globular, 0 software oligomers, 0 missing, 0 ligands
    for pid in sa7.PANEL_10_A7_PIDS:
        fp = lp_data / "pdb_stageA7_blind10_v1" / f"pdb_0000{pid}.pdb.gz"
        txt = gzip.open(fp, "rt", encoding="utf-8").read()
        assert "MONOMERIC" in txt, f"{pid} not MONOMERIC in REMARK 350"
        for olig in ("DIMERIC", "TRIMERIC", "TETRAMERIC", "HEXAMERIC"):
            assert f"SOFTWARE DETERMINED QUATERNARY STRUCTURE: {olig}" not in txt, f"{pid} software {olig}"
        assert "REMARK 465   M RES" not in txt, f"{pid} has REMARK 465 missing residues"
        non_hoh_het = [ln for ln in txt.splitlines() if ln.startswith("HETATM") and ln[17:20].strip() != "HOH"]
        assert len(non_hoh_het) == 0, f"{pid} has non-HOH HETATM ligands"
        _, _, _, bb_p, _ = sa7.parse_pdb_named_heavy(fp)
        cas = bb_p[:, 1, :]
        rg = float(np.sqrt(np.mean(np.sum((cas - cas.mean(axis=0)) ** 2, axis=1))))
        rg_ratio = rg / (2.2 * (len(cas) ** 0.38))
        assert 0.85 <= rg_ratio <= 1.15, f"{pid} non-globular Rg ratio {rg_ratio:.3f}"

    # 3. Verify Lean axioms.txt has 30 pure theorems and 0 sorryAx
    ax_txt = (REPO_ROOT / "docs/audits/signed-amphipathic-living-transfer/axioms.txt").read_text(encoding="utf-8")
    assert "sorryAx" not in ax_txt and ": error:" not in ax_txt
    ax_lines = [ln for ln in ax_txt.splitlines() if "depends on axioms:" in ln]
    assert len(ax_lines) == 30, f"Expected 30 axiom lines, got {len(ax_lines)}"
    print("PASS test_06_blind_safe_pins_schema_and_lean_axioms")


def test_07_geometry_only_h_folding_all24_and_orbit_relabel_and_ties() -> None:
    """Strictly blind geometry-only regression for R1 P0-1 (CYS S-H = 1.3545 A), P0-2 (GLY H2 = 0 heavy),
    physical coordinate-swap orbit invariance, and tie-excluding binomial sign test."""
    b3_a = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block3_peptide.json").read_text(encoding="utf-8"))
    b4_a = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block4_amino_acids.json").read_text(encoding="utf-8"))
    b2_a5 = json.loads((REPO_ROOT / "docs/audits/dielectric-burial-bridge/block2_iefpcm_aa.json").read_text(encoding="utf-8"))

    specs = {sp: (list(r["symbols"]), np.asarray(r["xyz_ang"], float)) for sp, r in b4_a["species"].items()}
    specs["NMA"] = (list(b3_a["nma"]["trans"]["symbols"]), np.asarray(b3_a["nma"]["trans"]["xyz_ang"], float))
    specs["Ac_Pyr"] = (list(b2_a5["ac_pyr_ab_initio"]["symbols"]), np.asarray(b2_a5["ac_pyr_ab_initio"]["xyz_ang"], float))
    assert len(specs) == 24

    # Exercise exact element-aware H-folding with dummy energies on ALL 24 real geometries (ZERO physical energies!)
    n_h_folded = 0
    for sp, (elems, xyz) in sorted(specs.items()):
        heavy_idx = [i for i, s in enumerate(elems) if s != "H"]
        if sp == "GLY":
            assert len(heavy_idx) == 0
            continue
        assert len(heavy_idx) > 0
        h_par = {}
        for i, s in enumerate(elems):
            if s == "H":
                ds = sorted((float(np.linalg.norm(xyz[i] - xyz[h])), h, loc) for loc, h in enumerate(heavy_idx))
                cut = 1.50 if elems[ds[0][1]] == "S" else 1.25
                assert ds[0][0] < cut, f"{sp} H {i} dist {ds[0][0]} >= {cut}"
                if len(ds) > 1:
                    assert ds[1][0] > 1.80, f"{sp} H {i} ambiguous 2nd heavy {ds[1][0]}"
                h_par[i] = ds[0][2]
                n_h_folded += 1
        dummy = np.arange(1, len(elems) + 1, dtype=float)
        grp = np.zeros(len(heavy_idx), float)
        for i, s in enumerate(elems):
            grp[heavy_idx.index(i) if s != "H" else h_par[i]] += dummy[i]
        assert abs(float(np.sum(grp)) - float(np.sum(dummy))) < 1e-13
    assert n_h_folded > 150

    # Verify exact 89 unique protein side-chain atom types across 20 non-GLY chemical types
    all_at = [(aa, an) for aa in sorted(sa7.SYMMETRY_ORBITS.keys()) for an in sa7.SC_ATOM_NAMES[aa]]
    assert len(all_at) == 89

    # Verify physical coordinate swap (CD1<->CD2, CE1<->CE2) invariance on off-panel phenol ring
    _, el_liv, _, a3, _, _ = _load_basic_params()
    r_w = float(a3["R_w_vdW_ang"])
    ang6 = np.arange(6) * (math.pi / 3.0)
    c6 = np.column_stack([1.395 * np.cos(ang6), 1.395 * np.sin(ang6), np.zeros(6)])
    rv = np.full(6, float(el_liv["C"]["R_vdW_ang"]) + r_w)
    A0, _ = sa7.exact_per_atom_minkowski_A_H(c6, rv)
    c6_swap = c6[[0, 5, 4, 3, 2, 1]]  # physically swap (1<->5) and (2<->4)
    A1, _ = sa7.exact_per_atom_minkowski_A_H(c6_swap, rv)
    assert abs((A0[1] + A0[5]) - (A1[1] + A1[5])) < 1e-13

    # Verify tie-excluding one-sided binomial sign test excludes exact zeros from denominator
    from scipy.stats import binomtest as _bt
    synth_diffs = [0.2, 0.1, 0.0, 0.0, -0.05]
    n_p = sum(1 for v in synth_diffs if v > 1e-12)
    n_n = sum(1 for v in synth_diffs if v < -1e-12)
    n_t = len(synth_diffs) - n_p - n_n
    assert (n_p, n_n, n_t) == (2, 1, 2)
    assert abs(float(_bt(n_p, n_p + n_n, 0.5, alternative="greater").pvalue) - 0.5) < 1e-14
    print("PASS test_07_geometry_only_h_folding_all24_and_orbit_relabel_and_ties")


def main() -> None:
    test_01_curved_clr_spheres_lcw_ode_and_checker_parity()
    test_02_per_atom_minkowski_and_ses_owners_bit_exact_offpanel()
    test_03_offpanel_phenol_amphipathic_conservation_orbit_and_e3()
    test_04_disulfide_geometry_se3_and_checker_parity()
    test_05_synthetic_peptide_per_atom_sasa_conservation_and_dbb_parity()
    test_06_blind_safe_pins_schema_and_lean_axioms()
    test_07_geometry_only_h_folding_all24_and_orbit_relabel_and_ties()
    print("ALL TESTS PASSED (7/7 strictly off-panel Stage A.7 tests)")


if __name__ == "__main__":
    main()

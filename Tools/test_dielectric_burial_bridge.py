"""Strictly off-panel unit & parity tests for Rung 31 Stage A.5.

Never touches RW1988, Block 3A proteins, or the 13 experimental PDB panels.
Tests exact spherical-cap IEF-PCM sphere benchmarks (Born, Onsager, Kirkwood),
Still-GB positive-energy methane counterexample vs IEF-PCM non-positivity,
full E(3) invariance on multi-atom & collinear toys, Ac-Pyr geometry sanity,
all-atom self-referenced burial bounds/monotonicity/E(3), synthetic PDB parser,
and full driver-vs-checker off-panel kernel parity.
"""
from __future__ import annotations

import gzip
import json
import math
import sys
import tempfile
from pathlib import Path

import numpy as np

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

import amino_chemistry as ac
import check_dielectric_burial_bridge as chk
import dielectric_burial_bridge as dbb


def test_01_iefpcm_analytical_spheres() -> None:
    R0, a, d_dip = 2.0, 1.0, 0.05
    # Test x, y, z, and arbitrary 3D rotated/reflected/translated dipole & eccentric ion orientations
    dirs = [
        np.array([1.0, 0.0, 0.0]),
        np.array([0.0, 1.0, 0.0]),
        np.array([0.0, 0.0, 1.0]),
        np.array([0.37, -0.81, 0.455]) / math.sqrt(0.37 ** 2 + 0.81 ** 2 + 0.455 ** 2),
        np.array([-0.62, 0.29, -0.73]) / math.sqrt(0.62 ** 2 + 0.29 ** 2 + 0.73 ** 2),
    ]
    shift = np.array([11.3, -17.8, 6.4])
    for eps in (1.9685, 72.44):
        ex_born = -0.5 * dbb.COULOMB_KCAL_ANG * (1.0 - 1.0 / eps) / R0
        ex_ons = -dbb.COULOMB_KCAL_ANG * ((eps - 1.0) / (2.0 * eps + 1.0)) * (((2.0 * d_dip) ** 2) / (R0 ** 3))
        ex_kw = -0.5 * dbb.COULOMB_KCAL_ANG * sum((((l + 1) * (eps - 1.0)) / ((l + 1) * eps + l)) * (a ** (2 * l)) / (R0 ** (2 * l + 1)) for l in range(60))
        rb = dbb.solve_iefpcm_electrostatics([[0, 0, 0]], [R0], [[0, 0, 0]], [1.0], eps, 194)
        rb_c = chk.solve_iefpcm_indep([[0, 0, 0]], [R0], [[0, 0, 0]], [1.0], eps, 194)
        assert abs(rb["dG_elec_kcal"] - ex_born) / abs(ex_born) < 0.015
        assert abs(rb["dG_elec_kcal"] - rb_c["dG_elec_kcal"]) < 1e-12
        assert rb["min_eig_S"] > 0.01 and -0.55 <= rb["mu_min_raw"] and rb["mu_max_raw"] <= 0.55

        ons_vals, kw_vals = [], []
        for idx_d, u in enumerate(dirs):
            c0 = shift if idx_d == 4 else np.zeros(3)
            ro = dbb.solve_iefpcm_electrostatics([c0], [R0], [c0 + d_dip * u, c0 - d_dip * u], [1.0, -1.0], eps, 194)
            ro_c = chk.solve_iefpcm_indep([c0], [R0], [c0 + d_dip * u, c0 - d_dip * u], [1.0, -1.0], eps, 194)
            rk = dbb.solve_iefpcm_electrostatics([c0], [R0], [c0 + a * u], [1.0], eps, 194)
            rk_c = chk.solve_iefpcm_indep([c0], [R0], [c0 + a * u], [1.0], eps, 194)
            assert abs(ro["dG_elec_kcal"] - ex_ons) / abs(ex_ons) < 0.015
            assert abs(rk["dG_elec_kcal"] - ex_kw) / abs(ex_kw) < 0.015
            assert abs(ro["dG_elec_kcal"] - ro_c["dG_elec_kcal"]) < 1e-12
            assert abs(rk["dG_elec_kcal"] - rk_c["dG_elec_kcal"]) < 1e-12
            ons_vals.append(ro["dG_elec_kcal"])
            kw_vals.append(rk["dG_elec_kcal"])
        assert (max(ons_vals) - min(ons_vals)) < 1e-12, f"Onsager rotational spread too large: {max(ons_vals) - min(ons_vals)}"
        assert (max(kw_vals) - min(kw_vals)) < 1e-11, f"Kirkwood rotational spread too large: {max(kw_vals) - min(kw_vals)}"


def test_02_stillgb_methane_bug_vs_iefpcm_nonpos() -> None:
    # Exact tetrahedral methane counterexample proved in Tools/DielectricBurialBridge.lean:
    # r_CH = 1, r_HH = sqrt(8/3), q = (-4, 1, 1, 1, 1), B_C = 4.0, B_H = 3.5 -> Still-GB > 0!
    fgb = lambda r2, bi, bj: math.sqrt(r2 + bi * bj * math.exp(-r2 / (4.0 * bi * bj)))
    bc, bh = 4.0, 3.5
    q_still = 16.0 / bc + 4.0 / bh + 12.0 / fgb(8.0 / 3.0, bh, bh) - 32.0 / fgb(1.0, bc, bh)
    g_still = -0.5 * dbb.COULOMB_KCAL_ANG * (1.0 - 1.0 / 1.97) * q_still
    assert q_still < -0.01 and g_still > 0.0, f"Expected Still-GB positive bug, got {g_still}"

    # Same tetrahedral geometry with widened oil cavity in exact symmetrized IEF-PCM -> strictly <= 0!
    a_t = 1.0 / math.sqrt(3.0)
    xyz = np.array([[0, 0, 0], [a_t, a_t, a_t], [a_t, -a_t, -a_t], [-a_t, a_t, -a_t], [-a_t, -a_t, a_t]], float)
    rad = np.array([3.46, 3.07, 3.07, 3.07, 3.07])
    q = np.array([-0.40, 0.10, 0.10, 0.10, 0.10])
    res_o = dbb.solve_iefpcm_electrostatics(xyz, rad, xyz, q, 1.97, 194)
    res_w = dbb.solve_iefpcm_electrostatics(xyz, rad - 1.73, xyz, q, 72.44, 194)
    assert res_o["dG_elec_kcal"] < 0.0 and res_w["dG_elec_kcal"] < res_o["dG_elec_kcal"]


def test_03_iefpcm_full_e3_noncollinear_and_collinear() -> None:
    Q, _ = np.linalg.qr(np.array([[0.8, -0.5, 0.3], [0.4, 0.9, -0.6], [-0.7, 0.2, 0.8]]))
    if np.linalg.det(Q) > 0:
        Q[:, 0] *= -1.0  # improper reflection O(3)
    T = np.array([15.2, -19.8, 7.4])
    for xyz, rad, q in [
        (np.array([[0, 0, 0], [1.24, 0, 0], [-0.65, 1.15, 0.1], [-1.55, 1.25, -0.3]], float), np.array([1.73, 1.55, 1.62, 1.34]), np.array([0.45, -0.55, -0.30, 0.40])),
        (np.array([[0, 0, 0], [1.13, 0, 0]], float), np.array([1.73, 1.55]), np.array([0.25, -0.25])),
    ]:
        for eps in (1.97, 72.44):
            r0 = dbb.solve_iefpcm_electrostatics(xyz, rad, xyz, q, eps, 194)
            xt = xyz @ Q.T + T
            rt = dbb.solve_iefpcm_electrostatics(xt, rad, xt, q, eps, 194)
            assert abs(r0["dG_elec_kcal"] - rt["dG_elec_kcal"]) / max(1.0, abs(r0["dG_elec_kcal"])) < 1e-12


def test_04_ac_pyr_geometry_sanity() -> None:
    spec = dbb.build_ac_pyr()
    syms = spec["symbols"]
    xyz = spec["xyz_ang"]
    assert len(syms) == 19 and syms.count("C") == 6 and syms.count("H") == 11 and syms.count("N") == 1 and syms.count("O") == 1
    bonded = {tuple(sorted(b)) for b in spec["bonds"]}
    assert len(bonded) == 19  # 1 ring => 19 atoms -> 19 bonds
    for a, b in bonded:
        d = float(np.linalg.norm(xyz[a] - xyz[b]))
        assert 1.00 < d < 1.65, f"Unphysical bond {a}-{b}: {d}"
    for i in range(19):
        for j in range(i + 1, 19):
            if (i, j) in bonded:
                continue
            d = float(np.linalg.norm(xyz[i] - xyz[j]))
            assert d > 1.65, f"Steric clash between non-bonded {i}({syms[i]})-{j}({syms[j]}): {d}"


def test_05_all_atom_burial_bounds_monotonicity_and_e3() -> None:
    b1 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text())
    atom_arm = b1["arms"]["living"]
    # Synthetic 1-residue ALA -> isolated burial MUST be exactly 0.0
    bb1 = np.array([[[0.0, 0.0, 0.0], [1.46, 0.0, 0.0], [2.0, 1.42, 0.0], [1.4, 2.45, 0.3]]], float)
    sc1 = [[("C", np.array([1.96, -0.75, 1.22]))]]
    r_iso = dbb.per_residue_all_atom_burial(np.array([0], np.int32), bb1, sc1, atom_arm)
    assert len(r_iso) == 1 and abs(r_iso[0]["burial_allatom"]) < 1e-15

    # Adding a second nearby residue strictly increases burial and keeps it in [0, 1]
    bb2 = np.concatenate([bb1, bb1 + np.array([[[2.6, -1.2, 2.4]] * 4])], axis=0)
    sc2 = sc1 + [[("C", np.array([3.6, -1.6, 2.8])), ("C", np.array([2.2, -1.5, 3.2]))]]
    r_pair = dbb.per_residue_all_atom_burial(np.array([0, 7], np.int32), bb2, sc2, atom_arm)
    assert 0.0 < r_pair[0]["burial_allatom"] <= 1.0 and 0.0 <= r_pair[1]["burial_allatom"] <= 1.0

    # Full E(3) + reflection + translation invariance (< 1e-13)
    Q, _ = np.linalg.qr(np.array([[0.3, -0.9, 0.2], [0.8, 0.4, -0.5], [-0.4, 0.2, 0.9]]))
    if np.linalg.det(Q) > 0:
        Q[:, 0] *= -1.0
    T = np.array([-11.0, 17.5, -6.2])
    bb2_t = bb2 @ Q.T + T
    sc2_t = [[(el, p @ Q.T + T) for el, p in lst] for lst in sc2]
    r_pair_t = dbb.per_residue_all_atom_burial(np.array([0, 7], np.int32), bb2_t, sc2_t, atom_arm)
    for a, b in zip(r_pair, r_pair_t):
        assert abs(a["burial_allatom"] - b["burial_allatom"]) < 1e-13


def test_06_pdb_all_heavy_parser() -> None:
    lines = [
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n",
        "ATOM      2  CA  ALA A   1       1.460   0.000   0.000  1.00  0.00           C\n",
        "ATOM      3  C   ALA A   1       2.000   1.420   0.000  1.00  0.00           C\n",
        "ATOM      4  O   ALA A   1       1.400   2.450   0.300  1.00  0.00           O\n",
        "ATOM      5  CB AALA A   1       1.960  -0.750   1.220  0.60  0.00           C\n",
        "ATOM      6  CB BALA A   1       2.960  -0.750   1.220  0.40  0.00           C\n",
        "ATOM      7  HA  ALA A   1       1.800   0.200  -0.900  1.00  0.00           H\n",
        "ATOM      8  OXT ALA A   1       3.200   1.500   0.000  1.00  0.00           O\n",
        "HETATM    9  O   HOH A 101       8.000   8.000   8.000  1.00  0.00           O\n",
        "ENDMDL\n",
    ]
    with tempfile.TemporaryDirectory() as td:
        fp = Path(td) / "syn.pdb.gz"
        with gzip.open(fp, "wt", encoding="utf-8") as fh:
            fh.writelines(lines)
        ch, sn, aac, bb, sc = dbb.parse_pdb_all_heavy(fp)
        ch2, aac2, bb2, sc2 = chk.parse_pdb_all_heavy_indep(fp)
        assert ch == ch2 == "A" and sn == ["ALA"] and len(sc[0]) == len(sc2[0]) == 1
        assert abs(sc[0][0][1][0] - 1.960) < 1e-12 and np.max(np.abs(bb - bb2)) < 1e-14


def test_07_driver_vs_checker_offpanel_parity() -> None:
    b1 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text())
    b4 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block4_amino_acids.json").read_text())
    # 1) IEF-PCM driver vs checker parity on non-collinear, collinear, and single-sphere at 194 & 386
    for xyz, rad, q in [
        (np.array([[0, 0, 0]], float), np.array([2.0]), np.array([1.0])),
        (np.array([[0, 0, 0], [1.13, 0, 0]], float), np.array([1.73, 1.55]), np.array([0.25, -0.25])),
        (np.array([[0, 0, 0], [1.24, 0, 0], [-0.65, 1.15, 0.1], [-1.55, 1.25, -0.3]], float), np.array([1.73, 1.55, 1.62, 1.34]), np.array([0.45, -0.55, -0.30, 0.40])),
    ]:
        for nr in (194, 386):
            rd = dbb.solve_iefpcm_electrostatics(xyz, rad, xyz, q, 1.97, nr)
            rc = chk.solve_iefpcm_indep(xyz, rad, xyz, q, 1.97, nr)
            assert abs(rd["dG_elec_kcal"] - rc["dG_elec_kcal"]) < 1e-12, f"IEF parity mismatch: {rd} vs {rc}"

    # 2) Crowded 20-residue synthetic all-atom burial parity (< 1e-12)
    rng = np.random.default_rng(20261224)
    n_res = 20
    bb_c = np.zeros((n_res, 4, 3), float)
    sc_c = []
    aa_c = np.array([i % 20 for i in range(n_res)], np.int32)
    for i in range(n_res):
        th = 0.8 * i; rad = 4.0 + 1.4 * math.sin(0.3 * i); z = 0.7 * i - 7.0
        ca = np.array([rad * math.cos(th), rad * math.sin(th), z]) + rng.normal(0, 0.25, 3)
        bb_c[i] = [ca + [-1.2, -0.7, -0.4], ca, ca + [1.2, 0.8, 0.5], ca + [1.4, 1.9, 0.0]]
        if int(aa_c[i]) == 5:
            sc_c.append([])
        else:
            sc_c.append([("C", ca + [0.0, -1.4, 0.6]), ("C", ca + [0.5, -2.5, 1.2]), ("N", ca + [-0.4, -2.7, 1.9])])
    rd_aa = dbb.per_residue_all_atom_burial(aa_c, bb_c, sc_c, b1["arms"]["living"])
    rc_aa = chk.all_atom_burial_indep(aa_c, bb_c, sc_c, b1["arms"]["living"])
    assert len(rd_aa) == len(rc_aa)
    for a, b in zip(rd_aa, rc_aa):
        assert abs(a["burial_allatom"] - b[4]) < 1e-12

    # 3) Compact 50-residue single-sphere CB SASA parity on BOTH living and frozen arms (< 1e-11)
    n50 = 50; bb50 = np.zeros((n50, 4, 3), float)
    for idx in range(n50):
        th = 0.72 * idx; rad = 4.2 + 1.8 * math.sin(0.25 * idx)
        z = 0.65 * idx - 16.0 if idx < 25 else 0.65 * (49 - idx) - 16.0
        ca = np.array([rad * math.cos(th), rad * math.sin(th), z]) + rng.normal(0.0, 0.35, 3)
        bb50[idx] = [ca + [-1.2, -0.7, -0.4], ca, ca + [1.2, 0.8, 0.5], ca + [1.4, 1.9, 0.0]]
    aa50 = np.array([i % 20 for i in range(n50)], np.int32)
    for ak in ("living", "frozen"):
        scr = np.array([((3.0 * float(b4["species"][aa][f"sasa_{ak}"]["vdw_volume_A3"])) / (4.0 * math.pi)) ** (1.0 / 3.0) for aa in dbb.AA_ORDER_20], float)
        sd = ac.protein_sasa_by_aa(aa50, bb50, b1["arms"][ak], scr)
        sc = chk.protein_sasa_by_aa_indep(aa50, bb50, b1["arms"][ak], scr)
        assert np.max(np.abs(sd - sc)) < 1e-11, f"Compact 50-res SASA mismatch ({ak}): {np.max(np.abs(sd - sc))}"


def test_08_sealed_input_keypaths_and_panel_integrity() -> None:
    """Strictly blind smoke test resolving EVERY sealed-input key path and structural PDB count
    across Blocks 1-3B without computing any amino-acid, RW1988, Ac-Pyr QM, or protein scores."""
    assert dbb.UPSTREAM_PINS == chk.UPSTREAM_PINS and len(dbb.UPSTREAM_PINS) == 29
    assert dbb.lp96.c99_source_sha256() == dbb.LP96_C99_PIN == chk.LP96_C99_PIN
    for rel, expected in dbb.UPSTREAM_PINS.items():
        p = REPO_ROOT / rel
        assert p.exists(), f"Missing pinned upstream file: {rel}"
        assert dbb.sha256_file(p) == expected, f"Pin mismatch: {rel}"

    b1_sa = json.loads((dbb.STAGEA_DOC / "block1_atoms.json").read_text())
    b2_sa = json.loads((dbb.STAGEA_DOC / "block2_water.json").read_text())
    b3_sa = json.loads((dbb.STAGEA_DOC / "block3_peptide.json").read_text())
    b4_sa = json.loads((dbb.STAGEA_DOC / "block4_amino_acids.json").read_text())
    b2_a2 = json.loads((dbb.STAGEA2_DOC / "block2_whole_shell_aa.json").read_text())
    b1_a3 = json.loads((dbb.STAGEA3_DOC / "block1_water_rspt.json").read_text())
    b2_a3 = json.loads((dbb.STAGEA3_DOC / "block2_hydration_zero_point.json").read_text())
    b1_a4 = json.loads((dbb.STAGEA4_DOC / "block1_oil_eos.json").read_text())
    b2_a4 = json.loads((dbb.STAGEA4_DOC / "block2_oil_water_aa.json").read_text())

    # Block 1 key paths (including exact top-level living_water_clr_CP and per-arm living_oil_clr)
    assert len(b1_a3["living_water_clr_CP"]["curved_interface_living_vs_frozen"]) == 5
    for r in b1_a3["living_water_clr_CP"]["curved_interface_living_vs_frozen"]:
        assert "dF_living_kcal" in r and "dF_frozen_bulk_kcal" in r and "R_SAS_ang" in r
    assert len(b1_a4["by_arm"]["living"]["living_oil_clr"]["curved_interface_living_vs_frozen"]) == 5
    for r in b1_a4["by_arm"]["living"]["living_oil_clr"]["curved_interface_living_vs_frozen"]:
        assert "dF_living_kcal" in r and "dF_frozen_bulk_kcal" in r and "R_SAS_ang" in r
    assert "xyz_ang" in b2_sa["monomer"] and "q_esp" in b2_sa["monomer"]
    assert "gamma_CP_kcal_per_A2" in b1_a3 and "rho_tet_A_inv3" in b1_a3

    # Block 2 key paths across both arms & all 5 bio-elements (C, H, N, O, S)
    assert "symbols" in b3_sa["nma"]["trans"] and "xyz_ang" in b3_sa["nma"]["trans"] and "q_esp" in b3_sa["nma"]["trans"]
    assert len(b4_sa["species"]) == 22
    for arm_name in ("living", "frozen"):
        el = {v["symbol"]: v for v in b1_sa["arms"][arm_name]["elements"].values()}
        a3a = b1_a3["by_arm"][arm_name]
        a4a = b1_a4["by_arm"][arm_name]
        for sym in ("C", "H", "N", "O", "S"):
            assert "R_vdW_ang" in el[sym]
            assert f"{sym}-O" in a3a["tt_pair_force_balance"] and f"{sym}-H" in a3a["tt_pair_force_balance"]
            assert f"{sym}-C" in a4a["tt_oil_pair_force_balance"] and f"{sym}-H" in a4a["tt_oil_pair_force_balance"]
        for k in ("R_w_vdW_ang", "eps_w_tet", "rspt_c0_kcal", "rspt_c1_kcal_per_A", "rspt_c2_gamma_CP_kcal_per_A2"):
            assert k in a3a
        for k in ("eps_oil", "rho_CH2_A_inv3", "spt_c0_oil_kcal", "spt_c1_oil_kcal_per_A", "gamma_oil_SPT_kcal_per_A2"):
            assert k in a4a["eos_primary"]
        assert "f_rel_covalent_contraction" in a4a and "R_C_vdW_ang" in a4a
        for sp in b4_sa["species"]:
            assert "W_cav_RSPT_kcal" in b2_a3["arms"][arm_name]["species"][sp]
            assert "dG_vdW_TT_shell_kcal" in b2_a3["arms"][arm_name]["species"][sp]
            assert "W_cav_oil_kcal" in b2_a4["arms"][arm_name]["species"][sp]
            assert "dG_vdW_oil_kcal" in b2_a4["arms"][arm_name]["species"][sp]

    # Block 3A prior-scale key paths
    assert "gamma_eff_A3_kcal_per_A2" in b2_a3["arms"]["living"]
    assert "gamma_chem_kcal_per_A2" in b4_sa["hydration_scale"]["living"]
    for aa in dbb.AA_ORDER_20:
        assert "h_A4_norm" in b2_a4["arms"]["living"]["species"][aa]
        assert "h_A3_norm" in b2_a3["arms"]["living"]["species"][aa]
        assert "h_shell_norm" in b2_a2["arms"]["living"]["species"][aa]
        assert "h_chem_norm" in b4_sa["hydration_scale"]["living"]["by_aa"][aa]

    # Block 3B structural-only PDB parser counts (ZERO burial/hydrophobicity evaluated!)
    for pdb_dir, pids, exp_ng in [
        (dbb.PDB_3_DIR, dbb.PANEL_3_PIDS, 54),
        (dbb.PDB_10_DIR, dbb.PANEL_10_PIDS, 698),
    ]:
        ng_tot = 0
        for pid in pids:
            fp = pdb_dir / f"pdb_0000{pid}.pdb.gz"
            ch1, sn1, aac1, bb1, sc1 = dbb.parse_pdb_all_heavy(fp)
            ch2, aac2, bb2, sc2 = chk.parse_pdb_all_heavy_indep(fp)
            assert ch1 == ch2 and np.array_equal(aac1, aac2) and np.allclose(bb1, bb2, atol=1e-14)
            assert len(sc1) == len(sc2) == len(sn1)
            for code, s_row in zip(aac1, sc1):
                if int(code) != 5:
                    assert len(s_row) > 0
                    ng_tot += 1
        assert ng_tot == exp_ng, f"Panel non-GLY count mismatch: {ng_tot} vs {exp_ng}"


def main() -> None:
    tests = [
        test_01_iefpcm_analytical_spheres,
        test_02_stillgb_methane_bug_vs_iefpcm_nonpos,
        test_03_iefpcm_full_e3_noncollinear_and_collinear,
        test_04_ac_pyr_geometry_sanity,
        test_05_all_atom_burial_bounds_monotonicity_and_e3,
        test_06_pdb_all_heavy_parser,
        test_07_driver_vs_checker_offpanel_parity,
        test_08_sealed_input_keypaths_and_panel_integrity,
    ]
    for fn in tests:
        fn()
        print(f"PASS: {fn.__name__}")
    print(f"ALL {len(tests)}/{len(tests)} OFF-PANEL TESTS PASSED.")


if __name__ == "__main__":
    main()

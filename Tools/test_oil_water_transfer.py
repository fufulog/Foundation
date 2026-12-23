"""Off-panel unit tests for Rung 31 Stage A.4 (Zero-Parameter Oil->Water Transfer Cycle).

Tests ONLY analytical geometry, equation-of-state math, pair force balance, Born
inflation monotonicity, E(3) symmetry, chair cyclohexane, PDB parser, and cycle
identities on synthetic / off-panel inputs (never touches protein benchmarks or RW1988).
"""
from __future__ import annotations

import gzip
import json
import math
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

import hydration_zero_point as hzp
import oil_water_transfer as owt


def test_01_stokes_volume_2sphere_and_4sphere() -> None:
    # 1) Exact 2-unequal-sphere analytical lens volume
    r1, r2, d = 1.73, 1.34, 1.54
    v_lens = math.pi * ((r1 + r2 - d) ** 2) * (d * d + 2 * d * (r1 + r2) - 3 * ((r1 - r2) ** 2)) / (12.0 * d)
    v_exact = (4.0 / 3.0) * math.pi * (r1 ** 3 + r2 ** 3) - v_lens
    c2 = np.array([[0.3, -0.7, 1.1], [0.3 + d, -0.7, 1.1]])
    v2, a2, h2, _, _, chi2, cl2 = owt.exact_union_minkowski_V_A_H(c2, np.array([r1, r2]))
    assert chi2 == 1 and abs(v2 - v_exact) < 1e-14 and cl2 < 1e-14

    # 2) Coincident duplicate sphere deduplication
    c_dup = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [1.5, 0.0, 0.0]])
    r_dup = np.array([1.2, 1.2, 1.2])
    vd, ad, _, _, _, chid, cld = owt.exact_union_minkowski_V_A_H(c_dup, r_dup)
    v_ref, a_ref, _, _, _, _, _ = owt.exact_union_minkowski_V_A_H(c_dup[1:], r_dup[1:])
    assert chid == 1 and abs(vd - v_ref) < 1e-14 and abs(ad - a_ref) < 1e-14 and cld < 1e-14

    # 3) 4-sphere asymmetric tetrahedron: full E(3) (SO(3) rot + O(3) refl + large translation)
    c4 = np.array([[0.0, 0.0, 0.0], [1.4, 0.1, -0.2], [0.5, 1.3, 0.4], [0.6, 0.4, 1.5]])
    r4 = np.array([1.7, 1.4, 1.5, 1.3])
    v4, a4, h4, _, _, chi4, cl4 = owt.exact_union_minkowski_V_A_H(c4, r4)
    Q, _ = np.linalg.qr(np.array([[1.2, -0.4, 0.7], [0.5, 1.1, -0.9], [-0.3, 0.8, 1.3]]))
    if np.linalg.det(Q) > 0:
        Q[:, 0] *= -1.0
    c4_t = c4 @ Q.T + np.array([17.3, -42.1, 9.8])
    v4t, a4t, h4t, _, _, chi4t, cl4t = owt.exact_union_minkowski_V_A_H(c4_t, r4)
    assert chi4 == 1 and chi4t == 1
    assert cl4 < 1e-13 and cl4t < 1e-13
    assert abs(v4 - v4t) < 1e-13 and abs(a4 - a4t) < 1e-13 and abs(h4 - h4t) < 1e-13


def test_02_cs_eos_monotonicity_and_spt_c1() -> None:
    ys = np.linspace(0.25, 0.85, 61)
    gs = [owt.g_cs(float(y)) for y in ys]
    assert all(gs[i] < gs[i + 1] for i in range(len(gs) - 1)), "g_CS must be strictly increasing on [0.25, 0.85]"
    # Finite-difference check on g_CS'(y)
    for y in (0.3, 0.48, 0.65):
        eps = 1e-7
        fd = (owt.g_cs(y + eps) - owt.g_cs(y - eps)) / (2.0 * eps)
        an = (-1.0 + 4.0 * y + 4.0 * y * y - y ** 4) / ((y ** 2) * ((1.0 - y) ** 4))
        assert abs(fd - an) / abs(an) < 1e-7
    # Unique root check
    y_root = brentq(lambda y: owt.g_cs(y) - 23.25, 0.25, 0.85, xtol=1e-15, rtol=1e-15)
    assert abs(owt.g_cs(y_root) - 23.25) < 1e-13
    # Pierotti SPT C^1 match at R = 0
    kbt, rs = 0.616, 3.04
    c0 = -kbt * math.log(1.0 - y_root)
    c1 = 3.0 * y_root * kbt / (4.0 * math.pi * (1.0 - y_root) * rs)
    zr = y_root / (1.0 - y_root)
    c2 = (kbt / (4.0 * math.pi * rs * rs)) * (3.0 * zr + 4.5 * zr * zr)
    w_sph = lambda R: c0 + c1 * (4.0 * math.pi * R) + c2 * (4.0 * math.pi * R * R)
    assert abs(w_sph(0.0) - (-kbt * math.log(1.0 - y_root))) < 1e-15
    fd_slope = (w_sph(1e-7) - w_sph(0.0)) / 1e-7
    assert abs(fd_slope - (3.0 * y_root * kbt / ((1.0 - y_root) * rs))) < 1e-5


def test_03_tt_oil_pair_force_balance_12pairs() -> None:
    b1 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text(encoding="utf-8"))
    pr = b1["arms"]["living"]["pairs"]
    cnt = 0
    for s in ("H", "C", "N", "O", "P", "S"):
        for so in ("C", "H"):
            pk = f"{s}-{so}" if f"{s}-{so}" in pr else f"{so}-{s}"
            fb = hzp.tt_pair_force_balance(pr[pk])
            assert abs(fb["U_prime_contact"]) < 1e-13
            assert fb["A_kcal"] > 0.0 and fb["x_c"] > 8.0 and fb["U_contact_kcal"] < 0.0
            # Independent finite-difference derivative check at R_c
            rc, A, b, c6 = fb["R_contact_ang"], fb["A_kcal"], fb["b_ang_inv"], fb["C6_kcal_A6"]
            u = lambda r: A * math.exp(-b * r) - c6 * hzp.tt_damp6(b * r) / (r ** 6)
            fd = (u(rc + 1e-6) - u(rc - 1e-6)) / 2e-6
            assert abs(fd) < 1e-8
            cnt += 1
    assert cnt == 12


def test_04_born_inflation_monotonicity_and_e3() -> None:
    b1 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text(encoding="utf-8"))
    el = {v["symbol"]: v for v in b1["arms"]["living"]["elements"].values()}
    pr = b1["arms"]["living"]["pairs"]
    fb_oil = {f"{s}-{so}": hzp.tt_pair_force_balance(pr[f"{s}-{so}" if f"{s}-{so}" in pr else f"{so}-{s}"]) for s in ("H","C","N","O","P","S") for so in ("C","H")}
    elems = ["C", "O", "N", "H"]
    xyz = np.array([[0.0, 0.0, 0.0], [1.24, 0.0, 0.0], [-0.65, 1.15, 0.1], [-1.55, 1.25, -0.3]])
    q = np.array([0.45, -0.55, -0.30, 0.40])
    rc = float(el["C"]["R_vdW_ang"])
    r_vdw = np.array([float(el[s]["R_vdW_ang"]) for s in elems])

    res0 = owt.eval_molecule_in_oil(elems, xyz, q, el, fb_oil, 0.0242, 0.74, rc, 0.40, 0.045, 0.034, 1.97, born_offset=rc, n_rays=2048)
    b_wat = np.array([hzp.ray_born_cfa_and_r6(xyz, r_vdw, i, n_rays=2048)[1] ** (-1.0 / 3.0) for i in range(4)])
    b_oil = np.asarray(res0["born_radii_R6_oil_ang"])
    assert res0["min_B_R6_oil_minus_R_born_ang"] >= -1e-12
    assert res0["min_B_CFA_oil_minus_B_R6_oil_ang"] >= -1e-12
    assert float(np.min(b_oil - b_wat)) > 1.0, "Inflated oil Born radii must strictly exceed water Born radii"

    # Full E(3) + reflection + translation
    Q, _ = np.linalg.qr(np.array([[0.8, -0.5, 0.3], [0.4, 0.9, -0.6], [-0.7, 0.2, 0.8]]))
    if np.linalg.det(Q) > 0:
        Q[:, 0] *= -1.0
    xyz_t = xyz @ Q.T + np.array([-19.2, 11.4, 7.7])
    rest = owt.eval_molecule_in_oil(elems, xyz_t, q, el, fb_oil, 0.0242, 0.74, rc, 0.40, 0.045, 0.034, 1.97, born_offset=rc, n_rays=2048)
    for k in ("V_vdW_A3", "A_vdW_A2", "H_vdW_A", "W_cav_oil_kcal", "dG_vdW_oil_kcal", "dG_elec_oil_kcal"):
        assert abs(res0[k] - rest[k]) / max(1.0, abs(res0[k])) < 1e-12


def test_05_chair_cyclohexane_geometry_and_clr() -> None:
    elems, xyz = owt.build_chair_cyclohexane()
    assert len(elems) == 18 and elems[:6] == ["C"] * 6 and elems[6:] == ["H"] * 12
    for k in range(6):
        assert abs(float(np.linalg.norm(xyz[k] - xyz[(k + 1) % 6])) - 1.54) < 1e-12
        u1 = xyz[(k - 1) % 6] - xyz[k]; u2 = xyz[(k + 1) % 6] - xyz[k]
        cos_t = float(np.dot(u1, u2) / (np.linalg.norm(u1) * np.linalg.norm(u2)))
        assert abs(cos_t - (-1.0 / 3.0)) < 1e-12
        for h_i in (6 + 2 * k, 6 + 2 * k + 1):
            assert abs(float(np.linalg.norm(xyz[h_i] - xyz[k])) - 1.09) < 1e-12
    r = np.array([1.73 if s == "C" else 1.34 for s in elems])
    v, a, h, _, _, chi, cl = owt.exact_union_minkowski_V_A_H(xyz, r)
    assert chi == 1 and cl < 1e-13 and 110.0 < v < 125.0 and a > 140.0 and h > 45.0


def test_06_pdb_parser_and_burial_e3() -> None:
    # Build synthetic 4-residue peptide in temp .pdb.gz (including GLY, TRP, ALA, SER)
    lines = []
    seq = [("ALA", 1), ("GLY", 2), ("TRP", 3), ("SER", 4)]
    atom_id = 1
    for idx, (rn, rs) in enumerate(seq):
        x0 = 3.8 * idx
        coords = [("N", x0, 0.0, 0.0), ("CA", x0 + 1.46, 0.0, 0.0), ("C", x0 + 2.0, 1.42, 0.0), ("O", x0 + 1.4, 2.45, 0.3)]
        for an, x, y, z in coords:
            lines.append(f"ATOM  {atom_id:5d}  {an:<3s} {rn:>3s} A{rs:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           {an[0]}\n")
            atom_id += 1
    lines.append("ENDMDL\n")
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "synth.pdb.gz"
        with gzip.open(p, "wt", encoding="utf-8") as fh:
            fh.writelines(lines)
        sn, aa_c, bb = owt.parse_pdb_backbone(p)
        assert sn == ["ALA", "GLY", "TRP", "SER"] and bb.shape == (4, 4, 3)

    b1 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text(encoding="utf-8"))
    atom_arm = b1["arms"]["living"]
    sc_rad = np.full(20, 2.5, dtype=np.float64)
    r0 = owt.per_residue_sidechain_burial(aa_c, bb, atom_arm, sc_rad)
    assert len(r0) == 3  # GLY skipped
    assert all(0.0 <= row["burial_fraction"] <= 1.0 for row in r0)
    # Full E(3) check on burial_fraction
    Q, _ = np.linalg.qr(np.array([[0.3, -0.9, 0.2], [0.8, 0.4, -0.5], [-0.4, 0.2, 0.9]]))
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1.0  # proper SO(3) rotation preserves L-amino acid virtual CB handedness!
    bb_rot = bb @ Q.T + np.array([12.0, -5.0, 8.0])
    r1 = owt.per_residue_sidechain_burial(aa_c, bb_rot, atom_arm, sc_rad)
    for a, b in zip(r0, r1):
        assert abs(a["burial_fraction"] - b["burial_fraction"]) < 1e-12
    # Constant vector tie-safety
    assert owt._safe_spearman(np.zeros(5), np.arange(5, dtype=float)) == (None, None)
    assert owt._partial_spearman(np.zeros(5), np.arange(5, dtype=float), np.arange(5, dtype=float)) is None


def test_07_cycle_identities() -> None:
    ga, gb, gc = -5.45, -0.82, 1.17
    assert abs(((gc - gb) + (gb - ga)) - (gc - ga)) < 1e-15
    assert abs((ga - gb) + (gb - ga)) < 1e-15


def test_08_driver_vs_checker_offpanel_parity() -> None:
    """End-to-end parity between driver (oil_water_transfer + hydration_zero_point + amino_chemistry)
    and 100% standalone checker (check_oil_water_transfer) on off-panel shapes & sealed schema."""
    import amino_chemistry as ac
    import check_oil_water_transfer as chk

    # 1) Sealed block4_amino_acids.json schema key check ("symbols", never "elements") — no energy inspection
    b4 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block4_amino_acids.json").read_text(encoding="utf-8"))
    for sp, rec in b4["species"].items():
        assert "symbols" in rec and len(rec["symbols"]) == len(rec["xyz_ang"]) == len(rec["q_esp"]), f"Bad schema on {sp}"

    # 2) Quadrature grids & TT tail integral parity (< 1e-14)
    assert np.max(np.abs(hzp.RAYS_2048 - chk.RAYS_2048)) < 1e-15
    assert np.max(np.abs(hzp.RAYS_4096 - chk.RAYS_4096)) < 1e-15
    assert np.max(np.abs(hzp.GL_DIRS_2048 - chk.GL_D_2048)) < 1e-15
    assert np.max(np.abs(hzp.GL_WTS_2048 - chk.GL_W_2048)) < 1e-15
    assert np.max(np.abs(hzp.GL_DIRS_4096 - chk.GL_D_4096)) < 1e-15
    assert np.max(np.abs(hzp.GL_WTS_4096 - chk.GL_W_4096)) < 1e-15
    for b, r in [(2.1, 3.0), (3.5, 2.2), (1.8, 5.1), (4.2, 15.0)]:
        assert abs(hzp.w6_tail_scalar(b, r) - chk.w6_tail(b, r)) < 1e-14
        assert abs(hzp.e2_tail_scalar(b, r) - chk.e2_tail(b, r)) < 1e-14

    # 3) Chair C6H12 Euler characteristic + Stokes V/A/H/closure parity
    c_elems, c_xyz = owt.build_chair_cyclohexane()
    c_r = np.array([1.73 if s == "C" else 1.34 for s in c_elems])
    v_d, a_d, h_d, _, _, chi_d, cl_d = owt.exact_union_minkowski_V_A_H(c_xyz, c_r)
    v_c, a_c, h_c, chi_c, cl_c = chk.exact_minkowski_V_A_H(c_xyz, c_r)
    assert chi_d == 1 and chi_c == 1
    assert abs(v_d - v_c) < 1e-13 and abs(a_d - a_c) < 1e-13 and abs(h_d - h_c) < 1e-13 and abs(cl_d - cl_c) < 1e-13

    # 4) Single-sphere & multi-sphere Born + TT + full synthetic molecule oil solvation parity (2048 & 4096 rays)
    b1 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text(encoding="utf-8"))
    el = {v["symbol"]: v for v in b1["arms"]["living"]["elements"].values()}
    pr = b1["arms"]["living"]["pairs"]
    fb_d = {f"{s}-{so}": hzp.tt_pair_force_balance(pr[f"{s}-{so}" if f"{s}-{so}" in pr else f"{so}-{s}"]) for s in ("H","C","N","O","P","S") for so in ("C","H")}
    fb_c = {f"{s}-{so}": chk.tt_pair_fb(pr[f"{s}-{so}" if f"{s}-{so}" in pr else f"{so}-{s}"]) for s in ("H","C","N","O","P","S") for so in ("C","H")}
    bcfa1, br61 = chk.ray_born_r6(np.array([[0.0, 0.0, 0.0]]), np.array([2.5]), 0)
    assert abs(bcfa1 - 2.5) < 1e-15 and abs(br61 - 2.5) < 1e-15

    # Off-panel synthetic 4-atom molecule (non-collinear) + collinear diatomic
    rc = float(el["C"]["R_vdW_ang"])
    for elems, xyz, q in [
        (["C", "O", "N", "H"], np.array([[0.0, 0.0, 0.0], [1.24, 0.0, 0.0], [-0.65, 1.15, 0.1], [-1.55, 1.25, -0.3]]), np.array([0.45, -0.55, -0.30, 0.40])),
        (["C", "O"], np.array([[0.0, 0.0, 0.0], [1.13, 0.0, 0.0]]), np.array([0.15, -0.15])),
    ]:
        for nr in (2048, 4096):
            rd = owt.eval_molecule_in_oil(elems, xyz, q, el, fb_d, 0.0242, 0.74, rc, 0.40, 0.045, 0.034, 1.97, born_offset=rc, n_rays=nr)
            rc_res = chk._eval_mol_oil_indep(elems, xyz, q, el, fb_c, 0.0242, 0.74, rc, 0.40, 0.045, 0.034, 1.97, born_offset=rc, n_rays=nr)
            for k in ("V_vdW_A3", "A_vdW_A2", "H_vdW_A", "W_cav_oil_kcal", "dG_disp_oil_kcal", "dG_rep_oil_kcal", "dG_elec_oil_kcal", "dG_vap_to_oil_kcal"):
                assert abs(rd[k] - rc_res[k]) < 1e-12, f"Driver/checker mismatch on {k} (n_rays={nr}): {rd[k]} vs {rc_res[k]}"

    # 5) Locked virtual CB & per-AA protein SASA parity on synthetic 4-residue AND compact 50-residue backbones (both arms)
    bb_syn = np.array([
        [[0.0, 0.0, 0.0], [1.46, 0.0, 0.0], [2.0, 1.42, 0.0], [1.4, 2.45, 0.3]],
        [[3.8, 0.2, 0.1], [5.26, 0.1, -0.1], [5.8, 1.52, 0.2], [5.2, 2.55, 0.5]],
        [[7.6, -0.1, 0.3], [9.06, 0.0, 0.2], [9.6, 1.42, -0.1], [9.0, 2.45, -0.3]],
        [[11.4, 0.1, -0.2], [12.86, 0.2, 0.0], [13.4, 1.62, 0.1], [12.8, 2.65, 0.4]],
    ], dtype=np.float64)
    assert np.max(np.abs(ac.tip_coarse_cb(bb_syn) - chk.tip_coarse_cb(bb_syn))) < 1e-14
    aa_syn = np.array([0, 5, 18, 15], dtype=np.int32)
    sc_r = np.full(20, 2.5, dtype=np.float64)
    s_d = ac.protein_sasa_by_aa(aa_syn, bb_syn, b1["arms"]["living"], sc_r)
    s_c = chk.protein_sasa_by_aa_indep(aa_syn, bb_syn, b1["arms"]["living"], sc_r)
    assert np.max(np.abs(s_d - s_c)) < 1e-12

    # Compact crowded 50-residue helical-bundle synthetic backbone (exposes multi-cap pole sensitivity)
    rng = np.random.default_rng(20261223)
    n_res = 50
    bb_cmp = np.zeros((n_res, 4, 3), dtype=np.float64)
    for idx in range(n_res):
        th = 0.72 * idx
        rad = 4.2 + 1.8 * math.sin(0.25 * idx)
        z = 0.65 * idx - 16.0 if idx < 25 else 0.65 * (49 - idx) - 16.0
        ca = np.array([rad * math.cos(th), rad * math.sin(th), z]) + rng.normal(0.0, 0.35, 3)
        bb_cmp[idx, 1] = ca
        bb_cmp[idx, 0] = ca + np.array([-1.2, -0.7, -0.4])
        bb_cmp[idx, 2] = ca + np.array([1.2, 0.8, 0.5])
        bb_cmp[idx, 3] = bb_cmp[idx, 2] + np.array([0.2, 1.1, -0.5])
    aa_cmp = np.array([i % 20 for i in range(n_res)], dtype=np.int32)
    for arm_key in ("living", "frozen"):
        sc_arm = np.array([
            ((3.0 * float(b4["species"][aa][f"sasa_{arm_key}"]["vdw_volume_A3"])) / (4.0 * math.pi)) ** (1.0 / 3.0)
            for aa in owt.AA_ORDER_20
        ], float)
        sd_c = ac.protein_sasa_by_aa(aa_cmp, bb_cmp, b1["arms"][arm_key], sc_arm)
        sc_c = chk.protein_sasa_by_aa_indep(aa_cmp, bb_cmp, b1["arms"][arm_key], sc_arm)
        assert np.max(np.abs(sd_c - sc_c)) < 1e-11, f"Compact 50-res SASA mismatch ({arm_key}): {np.max(np.abs(sd_c - sc_c))}"


def main() -> None:
    tests = [
        test_01_stokes_volume_2sphere_and_4sphere,
        test_02_cs_eos_monotonicity_and_spt_c1,
        test_03_tt_oil_pair_force_balance_12pairs,
        test_04_born_inflation_monotonicity_and_e3,
        test_05_chair_cyclohexane_geometry_and_clr,
        test_06_pdb_parser_and_burial_e3,
        test_07_cycle_identities,
        test_08_driver_vs_checker_offpanel_parity,
    ]
    for fn in tests:
        fn()
        print(f"PASS: {fn.__name__}")
    print(f"ALL {len(tests)}/{len(tests)} OFF-PANEL TESTS PASSED.")


if __name__ == "__main__":
    main()

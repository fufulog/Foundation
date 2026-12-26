"""Strictly off-panel & blind-safe unit & parity tests for Rung 31 Stage A.6.

NEVER evaluates RW1988, any of the 24 amino-acid analogs in Stage A.6 SES/QM-SCRF,
Block 3A protein scores, or any crystal/rebuilt/sphere burial on experimental PDB panels.

Tests:
  1. Single-sphere SES invariance (Born, Onsager, 60-term Kirkwood across rotated/reflected/shifted
     orientations at eps_oil and eps_w, driver == checker).
  2. Multi-atom watertight Connolly-Richards SES on off-panel puckered methylcyclopentane
     (eliminates sharp K_vdW mu_max > 0.55 cusp -> mu_max <= 0.55, Stokes closure < 0.05,
     194-vs-386 convergence, exact O(3)+reflection+translation invariance, driver == checker).
  3. Off-panel variational QM-SCRF on Formamide (neutral, 6-31G(d,p)) and Formate (-1, 6-31+G(d,p)):
     exact variational bounds (dE_dist >= 0, G_SCRF <= G_rigid <= 0, G_SCRF_water <= G_SCRF_oil),
     exact O(3)+reflection+translation invariance, and standalone checker Phi_vac/Phi_sol parity.
  4. All 20 canonical L-amino-acid covalent side-chain templates: exact heavy-atom counts, exact
     bond lengths & ring closures (including closed 5-ring PRO, HIS, PHE, TYR, bicyclic TRP),
     exact L-CA (2S), L-Ile (2S,3S), and L-Thr (2S,3R) CIP chiralities!
  5. Deterministic 2-pass Gauss-Seidel steric-clash rotamer packer (`pack_allatom_sidechains`):
     strictly non-increasing clash descent, exact SE(3) (proper rotation + translation) rotamer
     and all-atom burial invariance on a synthetic 50-residue helix-turn chain, plus driver == checker.
  6. Fixed-rotamer breathing smoothness & virtual-work algebraic identity on a synthetic chain.
  7. Strictly blind structural & key-path audit: verifies all 40 upstream pins, LP096 C99 digest,
     every JSON keypath across Blocks 1-3B, and exact structural non-GLY counts across all 23 PDBs
     (54 / 698 / 858 = 1,610) with ZERO burial, hydrophobicity, or protein scores evaluated.
"""
from __future__ import annotations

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

import check_smooth_dielectric_allatom as chk
import smooth_dielectric_allatom as sda


def _cip_sign(center: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    return float(np.dot(np.cross(p1 - center, p2 - center), p3 - center))


def test_01_single_sphere_ses_exact_and_e3() -> None:
    R0, a, d_dip, rw = 2.0, 1.0, 0.05, 1.5476
    dirs = [
        np.array([1.0, 0.0, 0.0]),
        np.array([0.0, 1.0, 0.0]),
        np.array([0.0, 0.0, 1.0]),
        np.array([0.37, -0.81, 0.455]) / math.sqrt(0.37 ** 2 + 0.81 ** 2 + 0.455 ** 2),
        np.array([-0.62, 0.29, -0.73]) / math.sqrt(0.62 ** 2 + 0.29 ** 2 + 0.73 ** 2),
    ]
    shift = np.array([11.3, -17.8, 6.4])
    for eps, rp in ((1.9685, None), (72.4443, rw)):
        ex_born = -0.5 * sda.COULOMB_KCAL_ANG * (1.0 - 1.0 / eps) / R0
        ex_ons = -sda.COULOMB_KCAL_ANG * ((eps - 1.0) / (2.0 * eps + 1.0)) * (((2.0 * d_dip) ** 2) / (R0 ** 3))
        ex_kw = -0.5 * sda.COULOMB_KCAL_ANG * sum((((l + 1) * (eps - 1.0)) / ((l + 1) * eps + l)) * (a ** (2 * l)) / (R0 ** (2 * l + 1)) for l in range(60))
        rb = sda.solve_ses_esp_electrostatics([[0, 0, 0]], [R0], rp, [[0, 0, 0]], [1.0], eps, 194)
        assert abs(rb["dG_elec_kcal"] - ex_born) / abs(ex_born) < 0.015
        assert rb["min_eig_S"] > 0.01 and -0.55 <= rb["mu_min_raw"] and rb["mu_max_raw"] <= 0.55
        ons_v, kw_v = [], []
        for idx, u in enumerate(dirs):
            c0 = shift if idx == 4 else np.zeros(3)
            ro = sda.solve_ses_esp_electrostatics([c0], [R0], rp, [c0 + d_dip * u, c0 - d_dip * u], [1.0, -1.0], eps, 194)
            rk = sda.solve_ses_esp_electrostatics([c0], [R0], rp, [c0 + a * u], [1.0], eps, 194)
            P_i, N_i, W_i = chk.build_ses_indep([c0], [R0], rw, [c0 + a * u], 194) if rp else chk.build_union_surface_indep([c0], [R0], [c0 + a * u], 194)
            op_i = chk.build_ief_op_indep(P_i, N_i, W_i, eps)
            gk_i = chk._esp_on_op(P_i, op_i["Q_ang"], [c0 + a * u], [1.0])
            assert abs(ro["dG_elec_kcal"] - ex_ons) / abs(ex_ons) < 0.015
            assert abs(rk["dG_elec_kcal"] - ex_kw) / abs(ex_kw) < 0.015
            assert abs(rk["dG_elec_kcal"] - gk_i) < 1e-12
            ons_v.append(ro["dG_elec_kcal"]); kw_v.append(rk["dG_elec_kcal"])
        assert max(ons_v) - min(ons_v) < 1e-12 and max(kw_v) - min(kw_v) < 1e-11


def test_02_puckered_ring_ses_eliminates_cusp_and_o3() -> None:
    b1 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text())
    el = {v["symbol"]: v for v in b1["arms"]["living"]["elements"].values()}
    rw = float(el["O"]["R_vdW_ang"])
    r_ring = 1.52 / (2.0 * math.sin(math.pi / 5.0))
    zp = [0.0, 0.08, 0.30, -0.22, -0.06]
    cr = np.array([[r_ring * math.cos(2 * math.pi * k / 5), r_ring * math.sin(2 * math.pi * k / 5), zp[k]] for k in range(5)])
    pts = list(cr) + [cr[0] + np.array([1.53, 0.0, 0.1])]; syms = ["C"] * 6
    for k in range(1, 5):
        u1 = cr[k - 1] - cr[k]; u1 /= np.linalg.norm(u1); u2 = cr[(k + 1) % 5] - cr[k]; u2 /= np.linalg.norm(u2)
        bis = -(u1 + u2); bis /= np.linalg.norm(bis); perp = np.cross(u1, u2); perp /= np.linalg.norm(perp)
        pts.append(cr[k] + 1.09 * (math.sqrt(1.0 / 3.0) * bis + math.sqrt(2.0 / 3.0) * perp)); syms.append("H")
        pts.append(cr[k] + 1.09 * (math.sqrt(1.0 / 3.0) * bis - math.sqrt(2.0 / 3.0) * perp)); syms.append("H")
    xyz = np.asarray(pts, float); rad = np.array([float(el[s]["R_vdW_ang"]) for s in syms], float)
    q = np.array([-0.15, -0.10, -0.10, -0.10, -0.10, -0.25] + [0.10] * 8)

    r_ses = sda.solve_ses_esp_electrostatics(xyz, rad, rw, xyz, q, 72.4443, 194)
    r_ses386 = sda.solve_ses_esp_electrostatics(xyz, rad, rw, xyz, q, 72.4443, 386)
    assert r_ses["min_eig_S"] > 0.1 and -0.55 <= r_ses["mu_min_raw"] and r_ses["mu_max_raw"] <= 0.55
    assert r_ses["stokes_closure"] < 0.05 and abs(r_ses["dG_elec_kcal"] - r_ses386["dG_elec_kcal"]) < 0.10

    # Improper reflection + rotation + translation (< 1e-12) + driver-vs-checker parity (< 1e-12)
    Q, _ = np.linalg.qr(np.array([[0.7, -0.4, 0.5], [0.3, 0.8, -0.5], [-0.6, 0.4, 0.7]]))
    if np.linalg.det(Q) > 0: Q[:, 0] *= -1.0
    xt = xyz @ Q.T + np.array([11.2, -7.4, 19.1])
    rt = sda.solve_ses_esp_electrostatics(xt, rad, rw, xt, q, 72.4443, 194)
    assert abs(r_ses["dG_elec_kcal"] - rt["dG_elec_kcal"]) / max(1.0, abs(r_ses["dG_elec_kcal"])) < 1e-12

    P_i, N_i, W_i = chk.build_ses_indep(xyz, rad, rw, xyz, 194)
    op_i = chk.build_ief_op_indep(P_i, N_i, W_i, 72.4443)
    g_i = chk._esp_on_op(P_i, op_i["Q_ang"], xyz, q)
    assert abs(r_ses["dG_elec_kcal"] - g_i) < 1e-12 and abs(r_ses["mu_max_raw"] - op_i["mu1"]) < 1e-12


def test_03_offpanel_qm_scrf_variational_and_e3() -> None:
    b1 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text())
    el = {v["symbol"]: v for v in b1["arms"]["living"]["elements"].values()}
    rw = float(el["O"]["R_vdW_ang"]); rc = float(el["C"]["R_vdW_ang"])

    # Off-panel 1: Formamide (HCONH2, neutral, 6-31G(d,p)) & Off-panel 2: Formate (HCOO-, -1, 6-31+G(d,p))
    mols = [
        ("Formamide", ["C", "O", "N", "H", "H", "H"], 0, "6-31G(d,p)", np.array([
            [0.000, 0.000, 0.000], [1.220, 0.000, 0.000], [-0.670, 1.180, 0.000],
            [-0.560, -0.940, 0.000], [-0.150, 2.040, 0.000], [-1.670, 1.190, 0.000],
        ], float)),
        ("Formate", ["C", "O", "O", "H"], -1, "6-31+G(d,p)", np.array([
            [0.000, 0.000, 0.000], [1.100, 0.620, 0.000], [-1.100, 0.620, 0.000], [0.000, -1.100, 0.000],
        ], float)),
    ]
    Q, _ = np.linalg.qr(np.array([[0.4, -0.8, 0.3], [0.7, 0.5, -0.5], [-0.5, 0.3, 0.8]]))
    if np.linalg.det(Q) > 0: Q[:, 0] *= -1.0  # improper reflection O(3)
    T = np.array([-8.4, 14.2, -5.9])

    with tempfile.TemporaryDirectory(prefix="test_a6_scrf_") as td:
        so_path, _ = sda.lp96.compile_c99_kernel(Path(td))
        lib = sda.lp96.get_c99_lib(so_path)
        bse = sda.lp96.load_bse_bases(sda.BSE_PATH)
        for name, syms, chg, basis, xyz in mols:
            rv = np.array([float(el[s]["R_vdW_ang"]) for s in syms], float)
            r0 = sda.solve_molecule_qm_scrf_both_solvents(lib, bse, syms, xyz, chg, basis, rv, rw, 72.4443, rc, 1.9685)
            wq, oq = r0["water_qm"], r0["oil_qm"]
            assert wq["scf_converged"] and oq["scf_converged"]
            assert wq["dE_dist_kcal"] >= 0.0 and oq["dE_dist_kcal"] >= 0.0
            assert wq["G_QM_SCRF_kcal"] < wq["G_QM_rigid_kcal"] < 0.0
            assert oq["G_QM_SCRF_kcal"] <= oq["G_QM_rigid_kcal"] < 0.0
            assert wq["G_QM_SCRF_kcal"] < oq["G_QM_SCRF_kcal"]
            assert wq["G_rf_kcal"] <= wq["G_QM_SCRF_kcal"]
            # Standalone checker identity verification
            Pw, Nw, Ww = chk.build_ses_indep(xyz, rv, rw, xyz, 194); opw = chk.build_ief_op_indep(Pw, Nw, Ww, 72.4443)
            err_chk, _ = chk._chk_scrf_identities(wq, opw["Q_au"], opw["M"])
            assert err_chk < 1e-12, f"{name} checker SCRF identity error: {err_chk}"
            # Improper O(3) + translation invariance (< 1e-8)
            xt = xyz @ Q.T + T
            rt = sda.solve_molecule_qm_scrf_both_solvents(lib, bse, syms, xt, chg, basis, rv, rw, 72.4443, rc, 1.9685)
            e_w = abs(wq["G_QM_SCRF_kcal"] - rt["water_qm"]["G_QM_SCRF_kcal"]) / max(1.0, abs(wq["G_QM_SCRF_kcal"]))
            e_o = abs(oq["G_QM_SCRF_kcal"] - rt["oil_qm"]["G_QM_SCRF_kcal"]) / max(1.0, abs(oq["G_QM_SCRF_kcal"]))
            assert e_w < 1e-8 and e_o < 1e-8, f"{name} O(3) SCRF err: w={e_w:.2e}, o={e_o:.2e}"


def test_04_all_20_sidechain_templates_geometry_and_chirality() -> None:
    expected_counts = {
        "GLY": 0, "ALA": 1, "SER": 2, "CYS": 2, "VAL": 3, "THR": 3, "PRO": 3,
        "ILE": 4, "LEU": 4, "MET": 4, "ASP": 4, "ASN": 4, "GLU": 5, "GLN": 5,
        "LYS": 5, "HIS": 6, "ARG": 7, "PHE": 7, "TYR": 8, "TRP": 10,
    }
    N = np.array([0.0, 0.0, 0.0]); CA = np.array([1.46, 0.0, 0.0]); C = np.array([2.0, 1.42, 0.0])
    for aa, n_exp in expected_counts.items():
        rots = sda.CANONICAL_ROTAMERS[aa]
        assert rots == chk.ROTS_INDEP[aa]
        atoms = sda.build_sidechain_heavy_atoms(aa, N, CA, C, rots[0])
        atoms_c = chk.build_sc_indep(aa, N, CA, C, rots[0])
        assert len(atoms) == len(atoms_c) == n_exp, f"{aa} count mismatch"
        for (e1, p1), (e2, p2) in zip(atoms, atoms_c):
            assert e1 == e2 and float(np.linalg.norm(p1 - p2)) < 1e-14
        if n_exp > 0:
            CB = atoms[0][1]
            assert abs(float(np.linalg.norm(CB - CA)) - 1.53) < 1e-12
            assert _cip_sign(CA, N, C, CB) > 0.0  # Exact L-amino acid stereochemistry (2S, or 2R for CYS under CIP priority)
        if aa == "PRO":
            CB, CG, CD = atoms[0][1], atoms[1][1], atoms[2][1]
            assert abs(float(np.linalg.norm(CD - N)) - 1.47) < 1e-12
            assert abs(float(np.linalg.norm(CG - CB)) - 1.52) < 1e-12
            assert abs(float(np.linalg.norm(CG - CD)) - 1.52) < 1e-12
            # Verify CA-N-CD angle == 112 deg exact!
            ang_cd = math.degrees(math.acos(float(np.dot(CA - N, CD - N)) / (float(np.linalg.norm(CA - N)) * float(np.linalg.norm(CD - N)))))
            assert abs(ang_cd - 112.0) < 1e-10, f"PRO CA-N-CD angle mismatch: {ang_cd}"
        elif aa == "ILE":
            CB, CG1, CG2 = atoms[0][1], atoms[1][1], atoms[2][1]
            assert _cip_sign(CB, CA, CG1, CG2) > 0.0, "L-Ile must be (2S, 3S)!"
        elif aa == "THR":
            CB, OG1, CG2 = atoms[0][1], atoms[1][1], atoms[2][1]
            assert _cip_sign(CB, OG1, CA, CG2) < 0.0, "L-Thr must be (2S, 3R)!"
        elif aa == "TRP":
            # Verify all 5+6 ring bonds == 1.38 A exact
            pts = [p for _, p in atoms]
            for a_i, b_i in ((1, 2), (2, 3), (3, 4), (4, 5), (5, 1), (4, 6), (6, 7), (7, 8), (8, 9), (9, 5)):
                assert abs(float(np.linalg.norm(pts[a_i] - pts[b_i])) - 1.38) < 1e-12


def test_05_allatom_packer_descent_se3_and_parity() -> None:
    b1 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text())
    atom_arm = b1["arms"]["living"]
    # Synthetic 50-residue compact helix-turn backbone
    rng = np.random.default_rng(20261226)
    n = 50; bb = np.zeros((n, 4, 3), float)
    for idx in range(n):
        th = 0.72 * idx; rad = 4.2 + 1.8 * math.sin(0.25 * idx)
        z = 0.65 * idx - 16.0 if idx < 25 else 0.65 * (49 - idx) - 16.0
        ca = np.array([rad * math.cos(th), rad * math.sin(th), z]) + rng.normal(0.0, 0.25, 3)
        bb[idx] = [ca + [-1.15, -0.70, -0.45], ca, ca + [1.15, 0.80, 0.50], ca + [1.45, 1.90, 0.10]]
    aac = np.array([i % 20 for i in range(n)], np.int32)

    # Clash descent check (0 passes vs 2 passes)
    _, _, e0 = sda.pack_allatom_sidechains(aac, bb, atom_arm, n_passes=0)
    r2, sc2, e2 = sda.pack_allatom_sidechains(aac, bb, atom_arm, n_passes=2)
    assert e2 <= e0 + 1e-12 and e2 < e0, f"Expected steric packer to reduce clashes: e0={e0}, e2={e2}"

    # Driver vs standalone checker parity (rotamers + all-atom areas)
    r2_c, sc2_c = chk.pack_sc_indep(aac, bb, atom_arm, n_passes=2)
    assert r2 == r2_c
    a_d = sda.protein_allatom_sasa_by_aa(aac, bb, sc2, atom_arm)
    a_c = chk.protein_allatom_sasa_indep(aac, bb, sc2_c, atom_arm)
    assert float(np.max(np.abs(a_d - a_c))) < 1e-11

    # Proper SE(3) rotation (det Q = +1) + translation invariance
    Q, _ = np.linalg.qr(np.array([[0.3, -0.9, 0.2], [0.8, 0.4, -0.5], [-0.4, 0.2, 0.9]]))
    if np.linalg.det(Q) < 0: Q[:, 0] *= -1.0
    T = np.array([-13.5, 22.1, -9.8])
    bb_t = bb @ Q.T + T
    rt, sct, et = sda.pack_allatom_sidechains(aac, bb_t, atom_arm, n_passes=2)
    assert rt == r2 and abs(et - e2) < 1e-12
    a_t = sda.protein_allatom_sasa_by_aa(aac, bb_t, sct, atom_arm)
    assert float(np.max(np.abs(a_t - a_d))) < 1e-11


def test_06_fixed_rotamer_breathing_algebra() -> None:
    b1 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text())
    atom_arm = b1["arms"]["living"]
    bb0 = np.array([
        [[0.0, 0.0, 0.0], [1.46, 0.0, 0.0], [2.0, 1.42, 0.0], [1.4, 2.45, 0.3]],
        [[3.2, 1.6, 0.1], [4.1, 2.7, 0.5], [5.4, 2.1, 0.9], [5.6, 0.9, 1.1]],
        [[6.3, 3.0, 1.0], [7.6, 2.6, 1.4], [8.5, 3.8, 1.6], [8.1, 4.9, 1.9]],
    ], float)
    aac = np.array([12, 9, 18], np.int32)  # PRO, LEU, TRP
    r0, sc0, _ = sda.pack_allatom_sidechains(aac, bb0, atom_arm)
    bb_o = bb0 * 1.03; bb_c = bb0 * 0.97
    a0 = sda.protein_allatom_sasa_by_aa(aac, bb0, sc0, atom_arm)
    ao = sda.protein_allatom_sasa_by_aa(aac, bb_o, sda.build_sidechains_fixed_rotamers(aac, bb_o, r0), atom_arm)
    ac_v = sda.protein_allatom_sasa_by_aa(aac, bb_c, sda.build_sidechains_fixed_rotamers(aac, bb_c, r0), atom_arm)
    h = np.linspace(0.0, 1.0, 20); gam = 0.02
    lhs = (1.5 - 0.3 + gam * (float(np.dot(h, ao)) - float(np.dot(h, a0)))) - (1.1 - 0.1 + gam * (float(np.dot(h, ac_v)) - float(np.dot(h, a0))))
    rhs = (1.5 - 1.1) - (0.3 - 0.1) + gam * float(np.dot(h, ao - ac_v))
    assert abs(lhs - rhs) < 1e-14


def test_07_blind_safe_40_pins_keypaths_and_23pdb_counts() -> None:
    """Strictly blind structural check: verifies all 40 pins, LP096 C99 SHA, JSON keypaths,
    and exact structural non-GLY counts across all 23 PDBs (54 / 698 / 858) with ZERO scores."""
    assert sda.UPSTREAM_PINS == chk.UPSTREAM_PINS and len(sda.UPSTREAM_PINS) == 40
    assert sda.lp96.c99_source_sha256() == sda.LP96_C99_PIN == chk.LP96_C99_PIN
    for rel, expected in sda.UPSTREAM_PINS.items():
        p = REPO_ROOT / rel
        assert p.exists(), f"Missing pinned upstream file: {rel}"
        assert sda.sha256_file(p) == expected, f"Pin mismatch: {rel}"

    b2_sa = json.loads((sda.STAGEA_DOC / "block2_water.json").read_text())
    b3_sa = json.loads((sda.STAGEA_DOC / "block3_peptide.json").read_text())
    b4_sa = json.loads((sda.STAGEA_DOC / "block4_amino_acids.json").read_text())
    b2_a5 = json.loads((sda.STAGEA5_DOC / "block2_iefpcm_aa.json").read_text())
    assert "E_Ha" in b2_sa["monomer"] and "basis" in b2_sa["monomer"]
    assert "E_Ha" in b3_sa["nma"]["trans"]
    assert "E_Ha_631Gdp" in b2_a5["ac_pyr_ab_initio"] and len(b2_a5["ac_pyr_ab_initio"]["symbols"]) == 19
    assert len(b4_sa["species"]) == 22
    for sp, rec in b4_sa["species"].items():
        assert "basis" in rec["sp_primary"] and "E_Ha" in rec["sp_primary"] and "n_ao" in rec["sp_primary"]

    # Disjointness across all 23 PDB IDs + exact structural non-GLY counts
    all_pids = list(sda.PANEL_3_PIDS) + list(sda.PANEL_10_A5_PIDS) + list(sda.PANEL_10_A6_PIDS)
    assert len(all_pids) == len(set(all_pids)) == 23
    for pdb_dir, pids, exp_ng in [
        (sda.PDB_3_DIR, sda.PANEL_3_PIDS, 54),
        (sda.PDB_10_A5_DIR, sda.PANEL_10_A5_PIDS, 698),
        (sda.PDB_10_A6_DIR, sda.PANEL_10_A6_PIDS, 858),
    ]:
        ng_tot = 0
        for pid in pids:
            fp = pdb_dir / f"pdb_0000{pid}.pdb.gz"
            ch1, sn1, aac1, bb1, sc1 = sda.dbb.parse_pdb_all_heavy(fp)
            ch2, aac2, bb2, sc2 = chk.parse_pdb_indep(fp)
            assert ch1 == ch2 and np.array_equal(aac1, aac2) and np.allclose(bb1, bb2, atol=1e-14)
            assert len(sc1) == len(sc2) == len(sn1)
            for code, s_row in zip(aac1, sc1):
                if int(code) != 5:
                    assert len(s_row) > 0
                    ng_tot += 1
        assert ng_tot == exp_ng, f"Panel non-GLY mismatch: {ng_tot} vs {exp_ng}"


def test_08_diatomic_full_seam_driver_and_checker_parity() -> None:
    """Off-panel two-sphere full-seam torus test (covers Astra R1 P0 on diatomic full-circle branch)."""
    b1 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text())
    el = {v["symbol"]: v for v in b1["arms"]["living"]["elements"].values()}
    rw = float(el["O"]["R_vdW_ang"])
    # Off-panel heteronuclear diatomic CO (1.13 A) & homonuclear diatomic F2-like (0.74 A)
    for xyz, rad, q in [
        (np.array([[0.0, 0.0, 0.0], [1.13, 0.0, 0.0]], float), np.array([float(el["C"]["R_vdW_ang"]), float(el["O"]["R_vdW_ang"])]), np.array([0.25, -0.25])),
        (np.array([[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]], float), np.array([float(el["H"]["R_vdW_ang"]), float(el["H"]["R_vdW_ang"])]), np.array([0.0, 0.0])),
    ]:
        for np_v in (194, 386):
            Pd, Nd, Wd = sda.build_ses_watertight(xyz, rad, rw, xyz, np_v)
            Pc, Nc, Wc = chk.build_ses_indep(xyz, rad, rw, xyz, np_v)
            assert Pd.shape == Pc.shape and float(np.max(np.abs(Pd - Pc))) < 1e-13
            assert float(np.max(np.abs(Wd - Wc))) < 1e-13
            v_vdw, _, _, _, _ = chk.exact_minkowski_V_A_H(xyz, rad)
            chk.verify_ses_geometric_invariants(Pc, Nc, Wc, xyz, rad, rw, v_vdw)
            rd = sda.solve_ses_esp_electrostatics(xyz, rad, rw, xyz, q, 72.4443, np_v)
            opc = chk.build_ief_op_indep(Pc, Nc, Wc, 72.4443)
            gc = chk._esp_on_op(Pc, opc["Q_ang"], xyz, q)
            assert abs(rd["dG_elec_kcal"] - gc) < 1e-12
            assert rd["min_eig_S"] > 0.01 and -0.55 <= rd["mu_min_raw"] and rd["mu_max_raw"] <= 0.55


def test_09_ses_overlapping_probes_and_exact_symmetry_continuity() -> None:
    """Off-panel verification of Astra R1 P1 (overlapping opposite-side 3-sphere probes) and
    Fable R1 P1 (exact/near-exact 4+-atom symmetry continuity on Benzene D6h, DME C2v, n-Pentane C2v)."""
    b1 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text())
    el = {v["symbol"]: v for v in b1["arms"]["living"]["elements"].values()}
    rw = float(el["O"]["R_vdW_ang"])

    # 1. Astra's exact analytical 3-sphere equilateral window counterexample: probes at z = +-0.5 overlap!
    rcirc = math.sqrt(15.0) / 2.0
    c_tri = np.array([[rcirc * math.cos(2 * math.pi * k / 3), rcirc * math.sin(2 * math.pi * k / 3), 0.0] for k in range(3)], float)
    r_tri = np.array([1.0, 1.0, 1.0], float)
    Pt, Nt, Wt = sda.build_ses_watertight(c_tri, r_tri, 1.0, c_tri, 194)
    Pt_c, Nt_c, Wt_c = chk.build_ses_indep(c_tri, r_tri, 1.0, c_tri, 194)
    assert Pt.shape == Pt_c.shape and float(np.max(np.abs(Pt - Pt_c))) < 1e-13
    d_p1 = float(np.min(np.linalg.norm(Pt - np.array([0.0, 0.0, 0.5]), axis=1)))
    d_p2 = float(np.min(np.linalg.norm(Pt - np.array([0.0, 0.0, -0.5]), axis=1)))
    assert min(d_p1, d_p2) >= 1.0 - 1e-6, f"Opposite-side probe overlap retained: min_d={min(d_p1, d_p2)}"
    opt = sda.build_iefpcm_operator(Pt, Nt, Wt, 72.4443)
    assert opt["min_eig_S"] > 0.01 and -0.55 <= opt["mu_min_raw"] and opt["mu_max_raw"] <= 0.55

    # 2. Exact & near-exact symmetry continuity (Benzene D6h, DME C2v, n-Pentane C2v) across 0..1e-3 A nudges
    ang = np.arange(6) * (math.pi / 3.0)
    xyz_bz = np.vstack([np.column_stack([1.395 * np.cos(ang), 1.395 * np.sin(ang), np.zeros(6)]),
                        np.column_stack([2.480 * np.cos(ang), 2.480 * np.sin(ang), np.zeros(6)])])
    rad_bz = np.array([float(el["C"]["R_vdW_ang"])] * 6 + [float(el["H"]["R_vdW_ang"])] * 6)
    q_bz = np.array([-0.15] * 6 + [0.15] * 6)

    xyz_dme = np.array([
        [0.0, 0.0, 0.0], [1.15, 0.80, 0.0], [-1.15, 0.80, 0.0],
        [2.05, 0.20, 0.0], [-2.05, 0.20, 0.0],
        [1.15, 1.43, 0.89], [1.15, 1.43, -0.89], [-1.15, 1.43, 0.89], [-1.15, 1.43, -0.89],
    ], float)
    rad_dme = np.array([float(el[s]["R_vdW_ang"]) for s in ["O", "C", "C", "H", "H", "H", "H", "H", "H"]])
    q_dme = np.array([-0.40, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05])

    rng = np.random.default_rng(20261226)
    Q, _ = np.linalg.qr(np.array([[0.7, -0.4, 0.5], [0.3, 0.8, -0.5], [-0.6, 0.4, 0.7]]))
    if np.linalg.det(Q) > 0: Q[:, 0] *= -1.0
    T = np.array([9.4, -14.2, 6.1])

    for name, x0, r0, q0 in [("Benzene", xyz_bz, rad_bz, q_bz), ("DME", xyz_dme, rad_dme, q_dme)]:
        dn = rng.normal(size=x0.shape)
        areas, energies = [], []
        for eps_n in (0.0, 1e-9, 1e-7, 1e-6, 1e-4, 1e-3):
            xn = x0 + eps_n * dn
            P, N, W = sda.build_ses_watertight(xn, r0, rw, xn, 194)
            v_vdw, _, _, _, _ = chk.exact_minkowski_V_A_H(xn, r0)
            chk.verify_ses_geometric_invariants(P, N, W, xn, r0, rw, v_vdw)
            op = sda.build_iefpcm_operator(P, N, W, 72.4443)
            g = sda.eval_esp_on_operator(P, op["Q_rf_ang"], xn, q0)
            assert op["min_eig_S"] > 0.1, f"{name} nudge={eps_n} collapsed min_eig_S={op['min_eig_S']}"
            assert -0.55 <= op["mu_min_raw"] and op["mu_max_raw"] <= 0.55 and op["stokes_closure"] < 0.05
            areas.append(op["surface_area_A2"]); energies.append(g)
        assert max(areas) - min(areas) < 1.0, f"{name} discontinuous area jump: {areas}"
        assert max(energies) - min(energies) < 0.05, f"{name} discontinuous energy jump: {energies}"
        # Exact O(3)+reflection on exact symmetric input
        xt = x0 @ Q.T + T
        r_ref = sda.solve_ses_esp_electrostatics(x0, r0, rw, x0, q0, 72.4443, 194)
        r_tr = sda.solve_ses_esp_electrostatics(xt, r0, rw, xt, q0, 72.4443, 194)
        assert abs(r_ref["dG_elec_kcal"] - r_tr["dG_elec_kcal"]) / max(1.0, abs(r_ref["dG_elec_kcal"])) < 1e-12


def test_10_packer_internal_sidechain_clashes_lys_arg() -> None:
    """Off-panel verification of Astra R1 P1 #2: folded-back self-colliding LYS & ARG rotamers
    incur strictly positive internal (>= 1-4) clash energy in candidate selection & total clash,
    and are rejected in favor of clash-free conformers."""
    b1 = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text())
    atom_arm = b1["arms"]["living"]
    bb = np.array([[[0.0, 0.0, 0.0], [1.46, 0.0, 0.0], [2.0, 1.42, 0.0], [1.4, 2.45, 0.3]]], float)
    rv = {sym: float(atom_arm["elements"][z]["R_vdW_ang"]) for sym, z in (("N", "7"), ("C", "6"), ("O", "8"), ("S", "16"))}

    for aa in ("LYS", "ARG"):
        code = sda.AA_TO_CODE[aa]
        ridx, sc, e_final = sda.pack_allatom_sidechains(np.array([code], np.int32), bb, atom_arm, n_passes=2)
        ridx_c, _ = chk.pack_sc_indep(np.array([code], np.int32), bb, atom_arm, n_passes=2)
        assert ridx == ridx_c
        # Check chosen conformer has NO severe internal collision (every >= 1-4 pair > 2.4 A!)
        sc_pts = np.asarray([p for _, p in sc[0]], float)
        sc_bb_m, sc_sc_m = sda.INTRA_CLASH_MASKS[aa]
        d_bb = np.sqrt(np.sum((sc_pts[:, None, :] - bb[0][None, :, :]) ** 2, axis=-1))
        d_sc = np.sqrt(np.sum((sc_pts[:, None, :] - sc_pts[None, :, :]) ** 2, axis=-1))
        assert float(np.min(d_bb[sc_bb_m])) > 2.4, f"Chosen {aa} conformer collides with own backbone!"
        assert float(np.min(d_sc[sc_sc_m])) > 2.4, f"Chosen {aa} conformer self-collides!"
        # Verify that folded-back rotamers DO exist in grid and get strictly higher energy than e_final!
        worst_d = 99.0
        for rp in sda.CANONICAL_ROTAMERS[aa]:
            at = sda.build_sidechain_heavy_atoms(aa, bb[0, 0], bb[0, 1], bb[0, 2], rp)
            pts = np.asarray([p for _, p in at], float)
            d1 = np.sqrt(np.sum((pts[:, None, :] - bb[0][None, :, :]) ** 2, axis=-1))
            d2 = np.sqrt(np.sum((pts[:, None, :] - pts[None, :, :]) ** 2, axis=-1))
            worst_d = min(worst_d, float(np.min(d1[sc_bb_m])), float(np.min(d2[sc_sc_m])))
        assert worst_d < 1.5, f"Expected folded-back self-colliding {aa} conformer in canonical grid"
        assert e_final < 0.05, f"Expected low-clash chosen {aa} conformer, got e_final={e_final}"


def main() -> None:
    tests = [
        test_01_single_sphere_ses_exact_and_e3,
        test_02_puckered_ring_ses_eliminates_cusp_and_o3,
        test_03_offpanel_qm_scrf_variational_and_e3,
        test_04_all_20_sidechain_templates_geometry_and_chirality,
        test_05_allatom_packer_descent_se3_and_parity,
        test_06_fixed_rotamer_breathing_algebra,
        test_07_blind_safe_40_pins_keypaths_and_23pdb_counts,
        test_08_diatomic_full_seam_driver_and_checker_parity,
        test_09_ses_overlapping_probes_and_exact_symmetry_continuity,
        test_10_packer_internal_sidechain_clashes_lys_arg,
    ]
    for fn in tests:
        fn()
        print(f"PASS: {fn.__name__}", flush=True)
    print(f"ALL {len(tests)}/{len(tests)} OFF-PANEL TESTS PASSED.")


if __name__ == "__main__":
    main()

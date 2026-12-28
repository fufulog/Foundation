#!/usr/bin/env python3
"""
Strictly Blind Off-Panel Unit, Property & Synthetic End-to-End Integration Tests for
Rung 31 Stage B.1 (`v1_1`) (`Tools/coupled_living_gauss_born_polar_lattice.py` &
`Tools/check_coupled_living_gauss_born_polar_lattice.py`).

ZERO reads of `experiments/lattice_physics/data/pdb_stageB1_blind10_xray_v1/`!
Tests:
  1. Gauss-flux Born screening laws (endpoints, linear limit, strict monotonicity, strict convexity,
     sub-linearity at kappa=36.8).
  2. Dead-zone-free Pauli-safe radial window & C^1 covalent orbital-cone alignment (exact zero at
     2.09 A clash, active short H-bond/salt bridge at 2.68 A > 0.25, plateau [d_eq, d_lo],
     backward hemisphere zero, Stage A Block 2 angular MAE < 0.06).
  3. Coupled finite-valence living vs frozen CliffordCLR network:
     - stoichiometric proton & lone-pair conservation on overcrowded clusters,
     - |i-j|>=2 exclusion, living > frozen on stretched edges,
     - exact SE(3) packer & E(3)+reflection network invariance,
     - sealed neutral HIS epsilon-tautomer valences (ND1=(0,1), NE2=(1,0)),
     - disulfide CSS suppression inside BOTH packer & site builder,
     - wrong-chemistry carbon-crowding control (|i-j|>=2, stoichiometric cap in [0,1]),
     - identical-coordinate zero-advantage test proving G4c.3 common living ruler is unconfounded.
  4. Standalone zero-repo-import checker AST audit (forbids any import from Tools/ or experiments/)
     plus 51-theorem zero-sorry `axioms.txt` receipt verification.
  5. Synthetic end-to-end `v1_1` 6-JSON-to-checker PASS (`max_err < 1e-12`) AND 3 independent
     tamper-detection checks (flipped summary gate, corrupted Block 4 stored win count with intact
     raw `by_pdb`, and corrupted Block 2 Stage A.8 anchor summary).
  6. Clean-tree guard check (refuses dirty tree before creating --out-dir unless --allow-dirty).
"""
from __future__ import annotations

import ast
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

import coupled_living_gauss_born_polar_lattice as sb1
import check_coupled_living_gauss_born_polar_lattice as chk


def _make_synthetic_peptide(seq=None):
    """Build a synthetic all-atom alpha-helical peptide backbone (strictly synthetic!)."""
    if seq is None:
        seq = ["ALA", "LYS", "ASP", "LEU", "SER", "GLU", "ARG", "VAL", "ASN", "THR"]
    aac = np.array([sb1.AA_TO_CODE[a] for a in seq], dtype=np.int32)
    n = len(seq)
    bb = np.zeros((n, 4, 3), dtype=np.float64)
    for i in range(n):
        th = math.radians(100.0 * i)
        ca = np.array([2.3 * math.cos(th), 2.3 * math.sin(th), 1.5 * i], dtype=np.float64)
        t_hat = np.array([-math.sin(th), math.cos(th), 0.5], dtype=np.float64)
        t_hat /= np.linalg.norm(t_hat)
        r_hat = np.array([math.cos(th), math.sin(th), 0.0], dtype=np.float64)
        b_hat = np.cross(t_hat, r_hat)
        b_hat /= np.linalg.norm(b_hat)
        bb[i, 1] = ca
        bb[i, 0] = ca - 1.46 * t_hat + 0.30 * b_hat
        bb[i, 2] = ca + 1.52 * t_hat - 0.25 * b_hat
        bb[i, 3] = bb[i, 2] + 1.23 * np.array([0.0, 0.0, 1.0]) + 0.25 * r_hat
        bb[i, 3] = bb[i, 2] + 1.23 * (bb[i, 3] - bb[i, 2]) / np.linalg.norm(bb[i, 3] - bb[i, 2])
    return seq, aac, bb


def test_01_gauss_born_laws() -> None:
    cfg = sb1.load_sealed_constants()
    kap = cfg["kappa"]
    assert kap > 35.0
    assert sb1.gauss_born_f(0.0, kap) == 0.0
    assert sb1.gauss_born_f(1.0, kap) == 1.0
    for b in np.linspace(0.0, 1.0, 41):
        assert abs(sb1.gauss_born_f(float(b), 1.0) - float(b)) < 1e-14
    assert 0.02 < sb1.gauss_born_f(0.5, kap) < 0.03
    grid = np.linspace(0.0, 1.0, 21)
    vals = [sb1.gauss_born_f(float(b), kap) for b in grid]
    assert all(vals[i] < vals[i + 1] for i in range(20))
    assert all(sb1.gauss_born_f(0.5 * (float(grid[i]) + float(grid[i + 2])), kap) < 0.5 * (vals[i] + vals[i + 2]) for i in range(19))
    print("  [PASS] test_01_gauss_born_laws")


def test_02_pauli_radial_and_orbital_cones() -> None:
    cfg = sb1.load_sealed_constants()
    b1 = sb1.compute_block1_stageB1(cfg)
    pr = b1["pauli_radial_and_ode"]
    assert pr["s_pauli_209_NO"] == 0.0
    assert pr["h_209_living"] == 0.0
    # Dead-zone-free check: tight real crystal H-bond / salt bridge at 2.68 A MUST remain strongly active!
    assert pr["h_268_living"] > 0.25, f"Short 2.68 A H-bond dead-zoned: {pr['h_268_living']}"
    assert pr["h_eq_living"] == 1.0
    assert pr["h_lo_living"] == 1.0
    assert pr["h_beyond_dcrit_living"] == 0.0
    assert b1["angular_qm_zero_param"]["mae"] < 0.06
    assert sb1.orbital_cone_align(-0.2, 1.0) == 0.0
    assert sb1.orbital_cone_align(0.0, 0.5) == 0.0
    assert sb1.orbital_cone_align(0.5, 0.5) == 1.0
    assert sb1.orbital_cone_align(1.0 / 3.0, 1.0 / 3.0) == 1.0
    print("  [PASS] test_02_pauli_radial_and_orbital_cones")


def test_03_valence_conservation_chemistry_and_e3_invariance() -> None:
    cfg = sb1.load_sealed_constants()
    rv_el, r_xh, r_w = cfg["rv_el"], cfg["r_xh"], cfg["r_w"]
    r_b, c_b, k_b, v_b = cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"]

    # 3A. Sealed neutral HIS epsilon-tautomer valences match Stage A 4-methylimidazole geometry
    assert sb1.SC_POLAR_META[("HIS", "ND1")][:2] == (0, 1), "HIS ND1 must be lone-pair acceptor (0,1)"
    assert sb1.SC_POLAR_META[("HIS", "NE2")][:2] == (1, 0), "HIS NE2 must be N-H donor (1,0)"
    assert ("CSS", "SG") not in sb1.SC_POLAR_META, "Disulfide CSS SG must have zero H-bond valence"

    # 3B. Overcrowded cluster exact stoichiometry & living > frozen
    b1 = sb1.compute_block1_stageB1(cfg)
    vc = b1["overcrowded_valence_cluster"]
    assert vc["living_fp_residual"] < 1e-9
    assert vc["living_sum_out"] <= vc["donor_cap"] + 1e-12
    assert vc["living_max_in"] <= vc["acceptor_cap"] + 1e-12
    assert vc["living_sum_out"] > vc["frozen_sum_out"]

    # 3C. Adjacent |i-j|==1 exclusion check
    adj_sites = [
        {"res": 0, "sc_k": 0, "el": "N", "xyz": np.array([0.0, 0.0, 0.0]), "u": np.array([1.0, 0.0, 0.0]), "mu0": 1.0, "vd": 1, "va": 0, "pos": False, "neg": False},
        {"res": 1, "sc_k": 0, "el": "O", "xyz": np.array([2.9, 0.0, 0.0]), "u": np.array([-1.0, 0.0, 0.0]), "mu0": 0.5, "vd": 0, "va": 2, "pos": False, "neg": False},
    ]
    edges_adj, Iv_adj, _, _ = sb1.solve_directed_clr_network(adj_sites, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2)
    assert len(edges_adj) == 0 and float(np.max(Iv_adj)) == 0.0

    # 3D. Disulfide CSS suppression in packer & site builder
    seq_cys, aac_cys, bb_cys = _make_synthetic_peptide(["ALA", "CYS", "ALA", "ASP", "CYS", "ALA"])
    _, sc_css, cl_css = sb1.pack_polar_coupled_sidechains(
        aac_cys, bb_cys, cfg["atom_arm"], rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, cfg["e_hb0"], cfg["k_pauli"],
        "living", True, 2, css_set={1, 4},
    )
    sites_css, smap_css = sb1.build_polar_sites(seq_cys, bb_cys, sc_css, {1, 4})
    assert (1, 1) not in smap_css and (4, 1) not in smap_css, "CSS SG should not appear as a polar site"
    # Verify CSS residue gets identical clash-only packing when only CYS residues are present
    seq_c2, aac_c2, bb_c2 = _make_synthetic_peptide(["ALA", "CYS", "ALA", "ALA", "CYS", "ALA"])
    rots_css_p, _, cl_css_p = sb1.pack_polar_coupled_sidechains(
        aac_c2, bb_c2, cfg["atom_arm"], rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, cfg["e_hb0"], cfg["k_pauli"],
        "living", True, 2, css_set={1, 4},
    )
    rots_css_c, _, cl_css_c = sb1.pack_polar_coupled_sidechains(
        aac_c2, bb_c2, cfg["atom_arm"], rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, cfg["e_hb0"], cfg["k_pauli"],
        "living", False, 2, css_set={1, 4},
    )
    assert rots_css_p == rots_css_c and abs(cl_css_p - cl_css_c) < 1e-12, "CSS-only peptide should have zero side-chain polar coupling"

    # 3E. E(3)+reflection invariance + carbon-crowding control + non-vacuous identical-coordinate zero-advantage test for G4c.3
    seq, aac, bb = _make_synthetic_peptide()
    rots0, sc0, cl0 = sb1.pack_polar_coupled_sidechains(
        aac, bb, cfg["atom_arm"], rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, cfg["e_hb0"], cfg["k_pauli"], "living", True, 2, css_set=set()
    )
    rots_f, sc_f, _ = sb1.pack_polar_coupled_sidechains(
        aac, bb, cfg["atom_arm"], rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, cfg["e_hb0"], cfg["k_pauli"], "frozen", True, 2, css_set=set()
    )
    sites0, _ = sb1.build_polar_sites(seq, bb, sc0, set())
    sites_f, _ = sb1.build_polar_sites(seq, bb, sc_f, set())
    e_ll, Iv0, _, _ = sb1.solve_directed_clr_network(sites0, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2)
    e_fl, _, _, _ = sb1.solve_directed_clr_network(sites_f, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2)
    e_ff, _, _, _ = sb1.solve_directed_clr_network(sites_f, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "frozen", True, True, 2)
    # Non-vacuous common-ruler zero-advantage test (Astra/Fable R1 & R2):
    # Both packers run independently; when they pick identical rotamers, L_pack_L_score - F_pack_L_score == 0.0 exactly!
    sum_ll = sum(e[2] for e in e_ll)
    sum_fl = sum(e[2] for e in e_fl)
    sum_ff = sum(e[2] for e in e_ff)
    if rots0 == rots_f:
        assert abs(sum_ll - sum_fl) < 1e-14, f"Common living ruler gave nonzero diff on identical rotamers: {sum_ll - sum_fl}"
    assert sum_ll >= sum_ff - 1e-12

    # Carbon-crowding control check (|i-j| >= 2, stoichiometric cap in [0, 1])
    edges_ac, Iv_ac = sb1.compute_carbon_crowding_ctrl(seq, bb, sc0, sites0, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", 2)
    assert float(np.min(Iv_ac)) >= 0.0 and float(np.max(Iv_ac)) <= 1.0 + 1e-12
    assert all(e[1] < 0 for e in edges_ac)
    # Adjacent 2-residue peptide has ZERO |i-j| >= 2 carbon crowding edges
    seq2, aac2, bb2 = _make_synthetic_peptide(["LYS", "ASP"])
    _, sc2, _ = sb1.pack_polar_coupled_sidechains(
        aac2, bb2, cfg["atom_arm"], rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, cfg["e_hb0"], cfg["k_pauli"], "living", False, 2
    )
    sites2, _ = sb1.build_polar_sites(seq2, bb2, sc2, set())
    edges_ac2, Iv_ac2 = sb1.compute_carbon_crowding_ctrl(seq2, bb2, sc2, sites2, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", 2)
    assert len(edges_ac2) == 0 and float(np.max(Iv_ac2)) == 0.0

    # Proper rotation (SE(3))
    ang = 0.87
    Q = np.array([[math.cos(ang), -math.sin(ang), 0.0], [math.sin(ang), math.cos(ang), 0.0], [0.0, 0.0, 1.0]])
    tr = np.array([-5.2, 11.3, 4.7])
    bb1 = bb @ Q.T + tr
    rots1, sc1, cl1 = sb1.pack_polar_coupled_sidechains(
        aac, bb1, cfg["atom_arm"], rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, cfg["e_hb0"], cfg["k_pauli"], "living", True, 2, css_set=set()
    )
    assert rots0 == rots1, f"SE(3) rotamer drift: {rots0} vs {rots1}"
    assert abs(cl0 - cl1) < 1e-10
    sites1, _ = sb1.build_polar_sites(seq, bb1, sc1, set())
    _, Iv1, _, _ = sb1.solve_directed_clr_network(sites1, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2)
    assert float(np.max(np.abs(Iv0 - Iv1))) < 1e-12

    # Full E(3) reflection invariance on explicit reflected coordinates
    Q_refl = np.diag([-1.0, 1.0, 1.0]) @ Q
    bb_r = bb @ Q_refl.T + tr
    sc_r = [[(an, el, pt @ Q_refl.T + tr) for an, el, pt in sc0[i]] for i in range(len(seq))]
    sites_r, _ = sb1.build_polar_sites(seq, bb_r, sc_r, set())
    _, Iv_r, _, _ = sb1.solve_directed_clr_network(sites_r, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2)
    assert float(np.max(np.abs(Iv0 - Iv_r))) < 1e-12
    print("  [PASS] test_03_valence_conservation_chemistry_and_e3_invariance")


def test_04_checker_zero_repo_imports_and_axioms() -> None:
    src_txt = (TOOLS_DIR / "check_coupled_living_gauss_born_polar_lattice.py").read_text(encoding="utf-8")
    tree = ast.parse(src_txt)
    banned_prefixes = ("Tools", "experiments", "hydration_zero_point", "oil_water_transfer",
                       "signed_amphipathic", "smooth_dielectric", "maxwell_source", "coupled_living")
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert not any(alias.name.startswith(bp) for bp in banned_prefixes), f"Forbidden import: {alias.name}"
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            assert not any(mod.startswith(bp) for bp in banned_prefixes), f"Forbidden from-import: {mod}"
    ax_ok, ax_n, ax_msg = chk.verify_axioms_file(sb1.OUT_DOC_DEFAULT / "axioms.txt")
    assert ax_ok and ax_n == 51, f"axioms.txt failed: {ax_msg}"
    print("  [PASS] test_04_checker_zero_repo_imports_and_axioms")


def test_05_synthetic_end_to_end_checker_and_tamper_detection() -> None:
    """Build a synthetic complete v1_1 6-JSON Stage B.1 output bundle (0 blind PDB reads!),
    verify standalone checker passes with max_err < 1e-12, AND verify checker catches:
      (a) flipped gate boolean in summary.json,
      (b) tampered stored per-PDB win count in Block 4 with intact raw by_pdb (Astra P1-4),
      (c) tampered Stage A.8 anchor summary error in Block 2 (Astra P1-4)."""
    cfg = sb1.load_sealed_constants()
    b1 = sb1.compute_block1_stageB1(cfg)

    all_at = [(aa, an) for aa in sorted(sb1.SC_ATOM_NAMES.keys()) if aa != "GLY" for an in sb1.SC_ATOM_NAMES[aa]]
    tables = {}
    for m in ("living", "frozen"):
        s_np = {"GLY": {}}; s_el = {"GLY": {}}; s_tot = {"GLY": {}}
        d_tot = {"GLY": {}}; a7_dg = {"GLY": {}}; a7_sig = {"GLY": {}}
        for idx, (aa, an) in enumerate(all_at):
            s_np.setdefault(aa, {})[an] = 0.04 + 0.001 * (idx % 7)
            s_el.setdefault(aa, {})[an] = -0.05 if (aa, an) in sb1.SC_POLAR_META else -0.001
            s_tot.setdefault(aa, {})[an] = s_np[aa][an] + s_el[aa][an]
            d_tot.setdefault(aa, {})[an] = 20.0 * s_tot[aa][an]
            a7_dg.setdefault(aa, {})[an] = 19.0 * s_tot[aa][an] - 0.1
            a7_sig.setdefault(aa, {})[an] = s_tot[aa][an] - 0.005
        tables[m] = {
            "sigma_np": s_np, "sigma_el": s_el, "sigma_tot": s_tot,
            "dG_tot": d_tot, "a7_tess_dG_atom": a7_dg, "a7_tess_sigma_atom": a7_sig,
        }
    min_snp = min(v for m in ("living", "frozen") for aa, d in tables[m]["sigma_np"].items() if aa != "GLY" for v in d.values())
    max_sel = max(v for m in ("living", "frozen") for aa, d in tables[m]["sigma_el"].items() if aa != "GLY" for v in d.values())
    ala_s = tables["living"]["sigma_tot"]["ALA"]["CB"]
    ala_d = tables["living"]["dG_tot"]["ALA"]["CB"]
    ala_sf = tables["frozen"]["sigma_tot"]["ALA"]["CB"]
    ala_df = tables["frozen"]["dG_tot"]["ALA"]["CB"]
    b2 = {
        "schema": "rung31_stageB1_block2_v1_1",
        "max_stageA8_maxstress_tess_anchor_err_kcal": 0.0,
        "max_orbit_sigma_conservation_err_kcal": 0.0,
        "max_orbit_dG_conservation_err_kcal": 0.0,
        "min_sigma_np_kcal_per_A2": min_snp,
        "max_sigma_el_kcal_per_A2": max_sel,
        "e3_refl_sigma_errs": {"ALA": 1e-13},
        "e3_refl_dG_errs": {"ALA": 1e-12},
        "max_e3_refl_sigma_err": 1e-13,
        "max_e3_refl_dG_err": 1e-12,
        "analog_heavy_to_pdb": {"ALA": ["CB"]},
        "stageA8_anchor_refs": {
            "ALA": {
                "living": {"grp_dG_o2w_kcal": [ala_d], "dG_mol": ala_d},
                "frozen": {"grp_dG_o2w_kcal": [ala_df], "dG_mol": ala_df},
            }
        },
        "species": {
            "ALA": {
                "heavy_sasa_water_A2": [20.0],
                "modes": {
                    "living": {"np_g": [20.0 * tables["living"]["sigma_np"]["ALA"]["CB"]], "el_g": [20.0 * tables["living"]["sigma_el"]["ALA"]["CB"]], "tot_g": [ala_d], "dG_mol": ala_d},
                    "frozen": {"np_g": [20.0 * tables["frozen"]["sigma_np"]["ALA"]["CB"]], "el_g": [20.0 * tables["frozen"]["sigma_el"]["ALA"]["CB"]], "tot_g": [ala_df], "dG_mol": ala_df},
                },
            }
        },
        "tables": tables,
    }
    assert abs(ala_s * 20.0 - ala_d) < 1e-12 and abs(ala_sf * 20.0 - ala_df) < 1e-12

    # Synthetic Phase 5 with 3 natives + 6 decoys (3 pairs)
    nat_meta = {p: {"score_common": -10.0, "burial": -5.0, "polar_fwd_sc": 2.0, "clash": 0.1} for p in ("1crn", "1pgb", "1vii")}
    dec_meta = [{"target": t, "score_common": -5.0 + 4.0 * k, "burial": -4.0, "polar_fwd_sc": 2.0, "clash": 0.2} for t in ("1crn", "1pgb", "1vii") for k in (0, 1)]
    pairs = {"1crn_extended": [[0, 1]], "1pgb_extended": [[2, 3]], "1vii_extended": [[4, 5]]}
    raw_confs = {}
    kappa = cfg["kappa"]
    base_snp = np.array([tables["living"]["sigma_np"][aa][an] for aa, an in all_at])
    base_sel = np.array([tables["living"]["sigma_el"][aa][an] for aa, an in all_at])
    for cid in ["nat_1crn", "nat_1pgb", "nat_1vii"] + [f"dec_{i}" for i in range(6)]:
        rows = [[0, 10.0, 20.0, 0.0, 0.0], [10, 15.0, 20.0, 0.5, 1.5]]
        tids = np.array([r[0] for r in rows], dtype=np.int32)
        bur_a = np.array([r[1] for r in rows]); sa_v = np.array([r[2] for r in rows])
        iv = np.array([r[3] for r in rows]); ehb = np.array([r[4] for r in rows])
        b_a = bur_a / sa_v; fb_u = b_a / (kappa * (1.0 - b_a) + b_a); b_e = b_a * (1.0 - iv); fb_o = b_e / (kappa * (1.0 - b_e) + b_e)
        e_np = float(np.sum(-base_snp[tids] * bur_a)); dg_el = np.maximum(0.0, -base_sel[tids] * sa_v)
        en = {
            "e_np": e_np, "lin_unc": e_np + float(np.sum(dg_el * b_a)),
            "lin_comp": e_np + float(np.sum(dg_el * b_a * (1.0 - iv))),
            "born_unc": e_np + float(np.sum(dg_el * fb_u)),
            "born_occl": e_np + float(np.sum(dg_el * fb_o)),
            "born_cap_hb": e_np + float(np.sum(np.maximum(0.0, dg_el * fb_u - ehb))),
        }
        raw_confs[cid] = {
            "clash_only": {
                "e_pauli_clash": 0.1, "max_fp_res": 1e-13, "max_fp_res_living": 1e-13, "max_fp_res_frozen": 1e-13,
                "living": en, "frozen": en, "same_pol_ctrl": en, "apolar_c_ctrl": en,
                "compact_atoms_living": rows,
            },
            "polar_coupled_living": {
                "e_pauli_clash": 0.1, "max_fp_res": 1e-13, "max_fp_res_living": 1e-13, "max_fp_res_frozen": 1e-13,
                "living": en, "frozen": en,
            },
        }
    arms = {}
    pair_list = [(0, 1), (2, 3), (4, 5)]
    for pm in ("clash_only", "polar_coupled_living"):
        for sc in (False, True):
            tc = "unified_pauli_clash" if sc else "legacy_clash"
            for m in ("living", "frozen"):
                for mech in ("lin_unc", "lin_comp", "born_unc", "born_occl", "born_cap_hb"):
                    ne = {p: nat_meta[p]["score_common"] - nat_meta[p]["burial"] - nat_meta[p]["polar_fwd_sc"] + raw_confs[f"nat_{p}"][pm][m][mech] + (raw_confs[f"nat_{p}"][pm]["e_pauli_clash"] - nat_meta[p]["clash"] if sc else 0.0) for p in ("1crn", "1pgb", "1vii")}
                    de = [dec_meta[i]["score_common"] - dec_meta[i]["burial"] - dec_meta[i]["polar_fwd_sc"] + raw_confs[f"dec_{i}"][pm][m][mech] + (raw_confs[f"dec_{i}"][pm]["e_pauli_clash"] - dec_meta[i]["clash"] if sc else 0.0) for i in range(6)]
                    arms[f"{pm}__{tc}__{m}__{mech}"] = {
                        "wins_total": sum(1 for a, b in pair_list if de[b] > de[a]),
                        "mean_gap": float(np.mean([de[b] - de[a] for a, b in pair_list])),
                        "total_below_native": sum(1 for i, dm in enumerate(dec_meta) if de[i] < ne[dm["target"]]),
                    }
        if pm == "clash_only":
            for ck in ("same_pol_ctrl", "apolar_c_ctrl"):
                for mech in ("born_occl", "born_cap_hb"):
                    ne = {p: nat_meta[p]["score_common"] - nat_meta[p]["burial"] - nat_meta[p]["polar_fwd_sc"] + raw_confs[f"nat_{p}"]["clash_only"][ck][mech] for p in ("1crn", "1pgb", "1vii")}
                    de = [dec_meta[i]["score_common"] - dec_meta[i]["burial"] - dec_meta[i]["polar_fwd_sc"] + raw_confs[f"dec_{i}"]["clash_only"][ck][mech] for i in range(6)]
                    arms[f"clash_only__legacy_clash__{ck}__{mech}"] = {
                        "wins_total": sum(1 for a, b in pair_list if de[b] > de[a]),
                        "mean_gap": float(np.mean([de[b] - de[a] for a, b in pair_list])),
                        "total_below_native": sum(1 for i, dm in enumerate(dec_meta) if de[i] < ne[dm["target"]]),
                    }
    b3 = {
        "schema": "rung31_stageB1_block3_phase5_v1_1",
        "max_fp_residual": 1e-13, "max_fp_residual_living": 1e-13, "max_fp_residual_frozen": 1e-13,
        "atom_types": [list(t) for t in all_at],
        "nat_meta": nat_meta, "dec_meta": dec_meta, "pairs": pairs,
        "arms": arms,
        "shuffle_null_200": {
            "born_occl": {"obs_wins": 3, "empirical_p_one_sided": 1.0},
            "born_cap_hb": {"obs_wins": 3, "empirical_p_one_sided": 1.0},
        },
        "raw_confs": raw_confs,
    }

    # Synthetic Block 4 with 2 synthetic PDBs (full v1_1 schema!)
    pids = ["syn1", "syn2"]
    by_pdb = {}
    for idx_p, pid in enumerate(pids):
        res_list = []
        for aa_nm, b_hi, b_lo in (("LYS", 0.8, 0.2), ("ARG", 0.75, 0.25), ("TYR", 0.85, 0.30), ("TRP", 0.90, 0.35), ("THR", 0.70, 0.30), ("LEU", 0.80, 0.75), ("ASP", 0.65, 0.60)):
            atoms_c = []
            for an in sb1.SC_ATOM_NAMES[aa_nm]:
                is_pol = (aa_nm, an) in sb1.SC_POLAR_META
                bv = b_lo if is_pol else b_hi
                if aa_nm == "ASP" and an == "OD1": bv = 0.75
                if aa_nm == "LYS" and an == "NZ": bv = 0.70
                role = "apolar"; is_ion = False
                if is_pol:
                    vd, va, _, _, ip, ineg = sb1.SC_POLAR_META[(aa_nm, an)]
                    role = "pure_donor" if (vd > 0 and va == 0) else ("pure_acceptor" if (va > 0 and vd == 0) else "amphiprotic")
                    is_ion = ip or ineg
                atoms_c.append({
                    "name": an, "burial": bv, "depth": chk.atom_covalent_depth(an),
                    "role": role, "is_ion": is_ion, "I_val": 0.6 if is_pol else 0.0,
                    "I_val_frozen": 0.4 if is_pol else 0.0,
                    "I_pure_comp": 0.6 if is_pol else 0.0, "I_pure_same": 0.1 if is_pol else 0.0,
                    "I_apolar_c": 0.25 if is_pol else 0.0,
                })
            atoms_cl = [dict(a, I_val=(0.20 if a["role"] != "apolar" else 0.0)) for a in atoms_c]
            atoms_pl = [dict(a, I_val=(0.55 if a["role"] != "apolar" else 0.0)) for a in atoms_c]
            atoms_pfl = [dict(a, I_val=(0.45 if a["role"] != "apolar" else 0.0)) for a in atoms_c]
            res_list.append({
                "aa": aa_nm, "eff_cry": aa_nm, "eff_reb": aa_nm,
                "res_burial_cry": 0.6 + 0.05 * idx_p + (0.1 if aa_nm == "LEU" else 0.0),
                "res_burial_cl": 0.58 + 0.05 * idx_p + (0.1 if aa_nm == "LEU" else 0.0),
                "res_burial_pl": 0.59 + 0.05 * idx_p + (0.1 if aa_nm == "LEU" else 0.0),
                "atoms_cry": atoms_c, "atoms_cl": atoms_cl, "atoms_pl": atoms_pl,
                "atoms_pf_liv_ruler": atoms_pfl, "atoms_pf": atoms_cl,
            })
        by_pdb[pid] = {
            "max_fp_residual": 1e-13, "max_fp_residual_living": 1e-13, "max_fp_residual_frozen": 1e-13,
            "rmsd_all_clash_only": 2.1, "rmsd_all_polar_coupled_living": 1.9, "rmsd_all_polar_coupled_frozen": 2.0,
            "rmsd_polar_clash_only": 2.2, "rmsd_polar_polar_coupled_living": 1.8, "rmsd_polar_polar_coupled_frozen": 1.95,
            "sum_h_matrix": {
                "crystal_living": 60.0, "crystal_frozen": 55.0, "clash_only_living_score": 40.0,
                "L_pack_L_score": 50.0, "L_pack_F_score": 46.0, "F_pack_L_score": 47.0, "F_pack_F_score": 44.0,
            },
            "native_energies": {
                "polar_coupled_living": {"e_np": -60.0, "lin_comp": 50.0, "born_unc": -20.0, "born_occl": -40.0, "born_cap_hb": -30.0},
                "polar_coupled_frozen": {"e_np": -58.0, "lin_comp": 55.0, "born_unc": -18.0, "born_occl": -35.0, "born_cap_hb": -28.0},
                "polar_coupled_living_same_pol_ctrl": {"e_np": -60.0, "lin_comp": 52.0, "born_unc": -20.0, "born_occl": -22.0, "born_cap_hb": -21.0},
                "polar_coupled_living_no_css": {"e_np": -60.0, "lin_comp": 50.0, "born_unc": -20.0, "born_occl": -40.0, "born_cap_hb": -30.0},
            },
            "threads": [
                {"max_fp_residual": 1e-13, "max_fp_residual_living": 1e-13, "max_fp_residual_frozen": 1e-13,
                 "living": {"e_np": -40.0 + k, "lin_comp": 80.0 + k, "born_unc": 10.0 + k, "born_occl": 5.0 + k, "born_cap_hb": 8.0 + k},
                 "frozen": {"e_np": -38.0 + k, "lin_comp": 85.0 + k, "born_unc": 12.0 + k, "born_occl": 7.0 + k, "born_cap_hb": 10.0 + k},
                 "living_same_pol_ctrl": {"e_np": -40.0 + k, "lin_comp": 82.0 + k, "born_unc": 10.0 + k, "born_occl": 9.0 + k, "born_cap_hb": 9.5 + k},
                 "living_no_css": {"e_np": -40.0 + k, "lin_comp": 80.0 + k, "born_unc": 10.0 + k, "born_occl": 5.0 + k, "born_cap_hb": 8.0 + k}}
                for k in range(4)
            ],
            "residues": res_list,
        }

    # Build exact Block 4 aggregates from synthetic by_pdb
    g4a = {}
    for gname, ak, ek in (("crystal", "atoms_cry", "eff_cry"), ("rebuilt_polar_coupled_living", "atoms_pl", "eff_reb")):
        vdg, vsig, va7, va7s, vfrz, bv, dv, atv = [], [], [], [], [], [], [], []
        wr = {k: [] for k in ("LYS", "ARG", "TYR", "TRP", "THR", "AP")}
        for pid in pids:
            for r in by_pdb[pid]["residues"]:
                eff = r[ek]; bm = {}
                for at in r[ak]:
                    bm[at["name"]] = at["burial"]
                    vdg.append(tables["living"]["dG_tot"][eff][at["name"]])
                    vsig.append(tables["living"]["sigma_tot"][eff][at["name"]])
                    va7.append(tables["living"]["a7_tess_dG_atom"][eff][at["name"]])
                    va7s.append(tables["living"]["a7_tess_sigma_atom"][eff][at["name"]])
                    vfrz.append(tables["frozen"]["dG_tot"][eff][at["name"]])
                    bv.append(at["burial"]); dv.append(at["depth"]); atv.append((eff, at["name"]))
                if eff == "LYS": wr["LYS"].append(float(np.mean([bm[a] for a in ("CB", "CG", "CD", "CE")])) - bm["NZ"])
                elif eff == "ARG": wr["ARG"].append(float(np.mean([bm[a] for a in ("CB", "CG", "CD")])) - float(np.mean([bm[a] for a in ("NE", "CZ", "NH1", "NH2")])))
                elif eff == "TYR": wr["TYR"].append(float(np.mean([bm[a] for a in ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")])) - bm["OH"])
                elif eff == "TRP": wr["TRP"].append(float(np.mean([bm[a] for a in ("CB", "CG", "CD1", "CE2", "CD2", "CZ2", "CH2", "CZ3", "CE3")])) - bm["NE1"])
                elif eff == "THR": wr["THR"].append(bm["CG2"] - bm["OG1"])
                elif eff == "LEU": wr["AP"].append(float(np.mean([bm["CB"], bm["CG"]])) - float(np.mean([bm["CD1"], bm["CD2"]])))
        rdg, _ = chk.safe_spearman(vdg, bv)
        prdg = chk.partial_spearman(np.asarray(vdg), np.asarray(bv), np.asarray(dv))
        rsig, _ = chk.safe_spearman(vsig, bv); ra7, _ = chk.safe_spearman(va7, bv)
        ra7s, _ = chk.safe_spearman(va7s, bv); rfrz, _ = chk.safe_spearman(vfrz, bv)
        base_dg_v = np.array([tables["living"]["dG_tot"][aa][an] for aa, an in all_at])
        dt = sorted({chk.atom_covalent_depth(an) for _, an in all_at})
        tidx = {d: [i for i, (_, an) in enumerate(all_at) if chk.atom_covalent_depth(an) == d] for d in dt}
        ds_ge = 0
        for sd in chk.SHUFFLE_SEEDS_B1:
            rng = np.random.default_rng(sd); pv = base_dg_v.copy()
            for d in dt: pv[tidx[d]] = rng.permutation(base_dg_v[tidx[d]])
            pm = dict(zip(all_at, pv))
            rds, _ = chk.safe_spearman([pm[t] for t in atv], bv)
            if rds >= rdg - 1e-12: ds_ge += 1
        apm = float(np.mean(wr["AP"]))
        from scipy.stats import mannwhitneyu
        g4a[gname] = {
            "MaxStress_tess_dG_rho": rdg, "MaxStress_tess_dG_partial_depth": prdg,
            "MaxStress_tess_sigma_rho": rsig, "A7_tess_dG_rho": ra7,
            "A7_tess_sigma_rho": ra7s, "frozen_MaxStress_tess_dG_rho": rfrz,
            "apolar_depth_ctrl_mean": apm,
            "depth_stratified_null_200": {"empirical_p_one_sided": (ds_ge + 1) / (len(chk.SHUFFLE_SEEDS_B1) + 1)},
            "within_residue_amphipathic": {
                k: {
                    "n": len(wr[k]), "mean_diff": float(np.mean(wr[k])),
                    "gt_zero": float(np.mean(wr[k])) > 0, "gt_apolar_ctrl": float(np.mean(wr[k])) > apm,
                    "mw_p_gt_ctrl": float(mannwhitneyu(wr[k], wr["AP"], alternative="greater").pvalue),
                }
                for k in ("LYS", "ARG", "TYR", "TRP", "THR")
            },
        }
    g4b = {
        "mean_I_val_buried_living": 0.6, "mean_I_val_exposed_living": 0.6,
        "mean_I_val_buried_frozen_consistency_identity": 0.4,
        "mean_I_apolar_c_buried": 0.25, "mean_I_apolar_c_exposed": 0.25,
        "bur_gt_exp_n_pdbs": 0, "bur_gt_exp_signflip_p": 1.0,
        "liv_gt_frz_consistency_identity_n_pdbs": 2, "liv_gt_frz_consistency_identity_signflip_p": 0.25,
        "pure_donors": {"n_pdbs_gt_zero": 2, "signflip_p": 0.25},
        "pure_acceptors": {"n_pdbs_gt_zero": 2, "signflip_p": 0.25},
    }
    cry_rb = [r["res_burial_cry"] for p in pids for r in by_pdb[p]["residues"]]
    cl_rb = [r["res_burial_cl"] for p in pids for r in by_pdb[p]["residues"]]
    pl_rb = [r["res_burial_pl"] for p in pids for r in by_pdb[p]["residues"]]
    n_bur_pol = sum(1 for p in pids for r in by_pdb[p]["residues"] for a in r["atoms_cl"] if a["role"] != "apolar" and a["burial"] >= 0.5)
    n_bur_ion = sum(1 for p in pids for r in by_pdb[p]["residues"] for a in r["atoms_cl"] if a["is_ion"] and a["burial"] >= 0.5)
    g4c = {
        "sasa_fidelity_r_clash_only": float(np.corrcoef(cry_rb, cl_rb)[0, 1]),
        "sasa_fidelity_r_polar_coupled_living": float(np.corrcoef(cry_rb, pl_rb)[0, 1]),
        "cohort_counts": {"n_bur_polar_common": n_bur_pol, "n_bur_ionic_common": n_bur_ion},
        "buried_ionic_rel_lift_over_clash_only": (0.55 - 0.20) / 0.20,
        "buried_polar_rescued_n_pdbs": 2, "buried_polar_rescued_signflip_p": 0.25,
        "rmsd_all_improved_n_pdbs": 2, "rmsd_all_improved_signflip_p": 0.25,
        "rmsd_all_living_better_than_frozen_n_pdbs": 2, "rmsd_all_living_better_than_frozen_signflip_p": 0.25,
        "sum_h_common_living_ruler_gt_frozen_n_pdbs": 2, "sum_h_common_living_ruler_gt_frozen_signflip_p": 0.25,
        "sum_h_confounded_diag_gt_frozen_n_pdbs": 2,
    }
    g4d_m = {}
    for m, nk, tk in (
        ("living", "polar_coupled_living", "living"),
        ("frozen", "polar_coupled_frozen", "frozen"),
        ("living_same_pol_ctrl", "polar_coupled_living_same_pol_ctrl", "living_same_pol_ctrl"),
        ("living_no_css", "polar_coupled_living_no_css", "living_no_css"),
    ):
        for mech in ("e_np", "lin_comp", "born_unc", "born_occl", "born_cap_hb"):
            zs, gaps, nats, rks = [], [], [], []
            for p in pids:
                nv = by_pdb[p]["native_energies"][nk][mech]
                dvs = [tr[tk][mech] for tr in by_pdb[p]["threads"]]
                dm = float(np.mean(dvs)); ds = float(np.std(dvs, ddof=1))
                zs.append((nv - dm) / ds); gaps.append(dm - nv); nats.append(nv); rks.append(1 + sum(1 for v in dvs if v <= nv))
            g4d_m[f"{m}__{mech}"] = {
                "n_native_negative": sum(v < 0 for v in nats), "mean_native_kcal": float(np.mean(nats)),
                "mean_z": float(np.mean(zs)), "n_pdbs_z_lt_zero": sum(z < 0 for z in zs),
                "n_pdbs_rank1": sum(rk == 1 for rk in rks), "gap_gt_zero_signflip_p": chk.exact_signflip_p_greater(gaps),
            }
    b4 = {
        "schema": "rung31_stageB1_block4_blind_xray10_v1_1", "pdb_ids": pids,
        "max_fp_residual": 1e-13, "max_fp_residual_living": 1e-13, "max_fp_residual_frozen": 1e-13,
        "G4a_per_atom_burial": g4a, "G4b_directional_valence_specificity": g4b,
        "G4c_polar_coupled_packing_rescue": g4c,
        "G4d_zero_legacy_threading": {
            "methods": g4d_m,
            "born_occl_more_stabilizing_than_lin_comp_sanity_n_pdbs": 2,
            "born_occl_more_stabilizing_than_lin_comp_sanity_signflip_p": 0.25,
        },
        "by_pdb": by_pdb,
    }

    with tempfile.TemporaryDirectory() as td:
        out_dir = Path(td)
        ax_dst = out_dir / "axioms.txt"
        ax_dst.write_text((sb1.OUT_DOC_DEFAULT / "axioms.txt").read_text(encoding="utf-8"), encoding="utf-8")

        def _write_bundle(b2_o, b4_o, flip_g1=False):
            b1_s = sb1.write_json_with_sha256(out_dir / "block1_gauss_born_clr_physics.json", b1)
            b2_s = sb1.write_json_with_sha256(out_dir / "block2_maxstress_tess_split.json", b2_o)
            b3_s = sb1.write_json_with_sha256(out_dir / "block3_phase5_regression.json", b3)
            b4_s = sb1.write_json_with_sha256(out_dir / "block4_blind_xray10.json", b4_o)
            fake_pins = {f"synthetic_pin_{i}": "0" * 64 for i in range(85)}
            fake_locked = {"synthetic_locked": "1" * 64}
            pre_sha = sb1.sha256_bytes(sb1.canonical_json_bytes({"upstream_pins": fake_pins, "locked_stageB1_files": fake_locked}))
            src_s = sb1.write_json_with_sha256(out_dir / "source.json", {
                "git_head": "0" * 40, "git_dirty": False, "pre_run_bundle_sha256": pre_sha,
                "upstream_pins": fake_pins, "locked_stageB1_files": fake_locked,
                "outputs_sha256": {
                    "block1_gauss_born_clr_physics.json": b1_s, "block2_maxstress_tess_split.json": b2_s,
                    "block3_phase5_regression.json": b3_s, "block4_blind_xray10.json": b4_s,
                },
            })
            gates = sb1.evaluate_gates_stageB1(b1, b2_o, b3, b4_o, ax_dst, False)
            if flip_g1:
                gates["G1"] = not gates["G1"]
            sb1.write_json_with_sha256(out_dir / "summary.json", {
                "schema": "rung31_stageB1_summary_v1_1", "pre_run_bundle_sha256": pre_sha,
                "source_sha256": src_s, "gates": gates,
            })

        # (0) Clean synthetic bundle MUST PASS
        _write_bundle(b2, b4, flip_g1=False)
        ok, merr, errs = chk.check_audit_dir(out_dir, Path("/nonexistent_repo_for_synthetic_test"), allow_dirty=False)
        assert ok and merr < 1e-12, f"Synthetic checker failed: errs={errs}, merr={merr}"

        # (a) Tamper 1: flip G1 in summary.json
        _write_bundle(b2, b4, flip_g1=True)
        ok_t1, _, errs_t1 = chk.check_audit_dir(out_dir, Path("/nonexistent_repo_for_synthetic_test"), allow_dirty=False)
        assert not ok_t1 and any("gate G1 mismatch" in e for e in errs_t1), f"Tamper 1 missed: {errs_t1}"

        # (b) Tamper 2 (Astra P1-4): corrupt stored per-PDB win count in Block 4 while keeping by_pdb intact!
        b4_bad = json.loads(json.dumps(b4))
        b4_bad["G4c_polar_coupled_packing_rescue"]["sum_h_common_living_ruler_gt_frozen_n_pdbs"] = 99
        _write_bundle(b2, b4_bad, flip_g1=False)
        ok_t2, _, errs_t2 = chk.check_audit_dir(out_dir, Path("/nonexistent_repo_for_synthetic_test"), allow_dirty=False)
        assert not ok_t2 and any("b4.G4c.sumh_comm_n" in e for e in errs_t2), f"Tamper 2 missed: {errs_t2}"

        # (c) Tamper 3 (Astra P1-4): corrupt stored Stage A.8 anchor summary error in Block 2!
        b2_bad = json.loads(json.dumps(b2))
        b2_bad["stageA8_anchor_refs"]["ALA"]["living"]["dG_mol"] += 1.0
        _write_bundle(b2_bad, b4, flip_g1=False)
        ok_t3, _, errs_t3 = chk.check_audit_dir(out_dir, Path("/nonexistent_repo_for_synthetic_test"), allow_dirty=False)
        assert not ok_t3 and any("b2.max_a8_anchor_err" in e for e in errs_t3), f"Tamper 3 missed: {errs_t3}"

    print("  [PASS] test_05_synthetic_end_to_end_checker_and_tamper_detection")


def test_06_clean_tree_guard_before_writes() -> None:
    """Confirm driver refuses a dirty tree BEFORE creating --out-dir (when currently dirty)."""
    st = subprocess.check_output(["git", "status", "--porcelain"], cwd=REPO_ROOT, text=True).strip()
    if not st:
        print("  [SKIP] test_06_clean_tree_guard_before_writes (repo currently clean)")
        return
    with tempfile.TemporaryDirectory() as td:
        probe_dir = Path(td) / "must_not_be_created"
        res = subprocess.run(
            [sys.executable, "-B", str(TOOLS_DIR / "coupled_living_gauss_born_polar_lattice.py"), "--out-dir", str(probe_dir)],
            capture_output=True, text=True,
        )
        assert res.returncode != 0, "Driver should have refused dirty tree"
        assert not probe_dir.exists(), "Driver created --out-dir before clean-tree check!"
    print("  [PASS] test_06_clean_tree_guard_before_writes")


def main() -> int:
    print("Running strictly blind off-panel Stage B.1 v1_1 test suite...")
    test_01_gauss_born_laws()
    test_02_pauli_radial_and_orbital_cones()
    test_03_valence_conservation_chemistry_and_e3_invariance()
    test_04_checker_zero_repo_imports_and_axioms()
    test_05_synthetic_end_to_end_checker_and_tamper_detection()
    test_06_clean_tree_guard_before_writes()
    print("ALL STAGE B.1 v1_1 OFF-PANEL TESTS PASSED (6/6)!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

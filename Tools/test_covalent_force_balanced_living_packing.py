#!/usr/bin/env python3
"""
Strictly Off-Panel Unit Tests for Rung 31 Stage B.3 (`Tools/covalent_force_balanced_living_packing.py`).
ZERO reads or computations on `pdb_stageB3_blind10_xray_v1/`!
Tests synthetic fixtures and already-unblinded Stage B.2 (`1y0m`, `1lwb`) ONLY.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
from pathlib import Path
import sys
import unittest

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "Tools"))
sys.path.insert(0, str(REPO_ROOT / "experiments" / "lattice_physics"))

import covalent_force_balanced_living_packing as sb3
import coupled_living_gauss_born_polar_lattice as sb1
import full_energy_continuous_packing_backrub as sb2
import signed_amphipathic_living_transfer as sa7
import smooth_dielectric_allatom as sda


class TestStageB3OffPanel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cfg = sb1.load_sealed_constants()
        b1_b2 = json.loads((sb1.OUT_DOC_DEFAULT / "block2_maxstress_tess_split.json").read_text())
        cls.tables_liv = b1_b2["tables"]["living"]
        cls.tables_frz = b1_b2["tables"]["frozen"]
        bb_all = sb3.compute_bb_trans_nma_sigma(cls.cfg)
        cls.bb_el_liv = bb_all["living"]
        cls.bb_el_frz = bb_all["frozen"]
        cls.ss_liv = sb3.extract_ss_morse_params(cls.cfg, "living")
        cls.ss_frz = sb3.extract_ss_morse_params(cls.cfg, "frozen")
        cls.water_scales = sb3.compute_interfacial_water_release_scales(cls.cfg)
        cls.fast_clr = sb2.FastExactCLR(cls.cfg["r_b"], cls.cfg["c_b"], cls.cfg["k_b"], cls.cfg["v_b"])

    def test_01_convex_dual_matches_fixed_point_monotone_psi_and_kills_frozen_bifurcation(self):
        vd = np.array([1.0, 1.0, 2.0, 0.0, 0.0, 1.0], dtype=np.float64)
        va = np.array([0.0, 0.0, 1.0, 2.0, 1.0, 1.0], dtype=np.float64)
        comp_edges = [
            (0, 3, 1.0, 0.96, 0.95, False, 2.82),
            (1, 3, 1.0, 0.94, 0.92, False, 2.86),
            (2, 3, 1.0, 0.92, 0.90, False, 2.89),
            (2, 4, 1.0, 0.98, 0.97, False, 2.79),
            (5, 4, 1.0, 0.95, 0.91, False, 2.84),
            (0, 5, 1.0, 0.93, 0.88, False, 2.88),
        ]
        tr_l = []
        h_d, iv_d, _, fp_d = sb3.solve_clr_edges_convex_dual(6, vd, va, comp_edges, self.fast_clr, "living", "comp", trace_psi=tr_l)
        h_l, iv_l, _, fp_l = sb2._solve_clr_edges_fast(6, vd, va, comp_edges, self.fast_clr, "living", "comp")
        self.assertLess(fp_d, 1e-12)
        self.assertLess(fp_l, 1e-10)
        self.assertLess(float(np.max(np.abs(h_d - h_l))), 1e-10)
        self.assertLess(float(np.max(np.abs(iv_d - iv_l))), 1e-10)
        self.assertGreaterEqual(len(tr_l), 2)
        self.assertLess(tr_l[-1], tr_l[0])
        self.assertLessEqual(max(tr_l[k + 1] - tr_l[k] for k in range(len(tr_l) - 1)), 1e-12)

        same_edges = [
            (0, 1, 1.0, 0.98, 0.95, False, 2.80),
            (1, 2, 1.0, 0.96, 0.93, False, 2.83),
            (2, 0, 1.0, 0.97, 0.94, False, 2.81),
            (0, 5, 1.0, 0.95, 0.90, False, 2.85),
        ]
        h_sd, iv_sd, _, fp_sd = sb3.solve_clr_edges_convex_dual(6, vd, va, same_edges, self.fast_clr, "living", "pure_same")
        h_sl, iv_sl, _, fp_sl = sb2._solve_clr_edges_fast(6, vd, va, same_edges, self.fast_clr, "living", "pure_same")
        self.assertLess(fp_sd, 1e-12)
        self.assertLess(float(np.max(np.abs(h_sd - h_sl))), 1e-10)
        self.assertLess(float(np.max(np.abs(iv_sd - iv_sl))), 1e-10)

        vd_f = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0], dtype=np.float64)
        va_f = np.array([0.0, 0.0, 0.0, 1.0, 1.0, 1.0], dtype=np.float64)
        stiff_f = [
            (0, 3, 1.0, 0.995, 1.0, False, 2.8),
            (0, 4, 1.0, 0.990, 1.0, False, 2.81),
            (1, 3, 1.0, 0.992, 1.0, False, 2.81),
            (1, 5, 1.0, 0.988, 1.0, False, 2.82),
            (2, 4, 1.0, 0.994, 1.0, False, 2.80),
            (2, 5, 1.0, 0.991, 1.0, False, 2.81),
        ]
        tr_f = []
        _, _, _, fp_frz_dual = sb3.solve_clr_edges_convex_dual(6, vd_f, va_f, stiff_f, self.fast_clr, "frozen", "comp", trace_psi=tr_f)
        self.assertLess(fp_frz_dual, 1e-12)
        self.assertLess(tr_f[-1], tr_f[0])
        self.assertLessEqual(max(tr_f[k + 1] - tr_f[k] for k in range(len(tr_f) - 1)), 1e-12)

    def test_02_interfacial_water_living_lt_frozen_and_stoich_bound(self):
        ws = self.water_scales
        self.assertGreater(ws["dF_surf_living_kcal"], 0.0)
        self.assertLess(ws["dF_surf_living_kcal"], ws["dF_surf_frozen_kcal"])
        self.assertAlmostEqual(ws["dF_surf_frozen_kcal"], ws["dF_surf_frozen_alg_kcal"], places=13)
        self.assertAlmostEqual(ws["two_dF_surf_living_kcal"], 1.7208246574346468, places=10)
        self.assertGreater(ws["frozen_to_living_ratio"], 2.4)

    def test_03_nonpolar_born_wall_vs_local_patch_and_block1(self):
        kappa = float(self.cfg["kappa"])
        for aa, an in (("PHE", "CD1"), ("TRP", "CE3"), ("TYR", "CD1")):
            e_np = float(self.tables_liv["sigma_np"][aa][an]) * 25.0
            e_el = max(0.0, -float(self.tables_liv["sigma_el"][aa][an]) * 25.0)
            self.assertLess(e_el, e_np)
            self.assertGreater(kappa * e_el, e_np)
            e_b1 = -e_np + e_el * sb1.gauss_born_f(1.0, kappa)
            e_b09 = -e_np * 0.9 + e_el * sb1.gauss_born_f(0.9, kappa)
            self.assertLess(e_b09, e_b1)
            e_l1 = -(e_np - e_el) * 1.0
            e_l09 = -(e_np - e_el) * 0.9
            self.assertLess(e_l1, e_l09)
        b1 = sb3.run_block1_isolated_physics(
            self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.water_scales, self.fast_clr
        )
        self.assertTrue(b1["G1_pass"], f"Block 1 failed: {b1['checks']}")
        self.assertEqual(b1["synthetic_se3_and_disulfide"]["n_ss_matched"], 1)

    def test_04_maxwell_interface_coulomb_method_of_images(self):
        eps_w, eps_o = float(self.cfg["eps_w"]), float(self.cfg["eps_o"])
        eps_int = 0.5 * (eps_w + eps_o)
        self.assertLess(eps_o, eps_int)
        self.assertLess(eps_int, eps_w)
        for q in (-1.0, -0.5, 0.5, 1.0):
            q_img = q * (eps_w - eps_o) / (eps_w + eps_o)
            self.assertAlmostEqual((q + q_img) / eps_w, q / eps_int, places=15)
        u_salt = sb3.COULOMB_KCAL_A * (1.0 * -0.5) / (eps_int * 3.0)
        u_like = sb3.COULOMB_KCAL_A * (1.0 * 0.5) / (eps_int * 3.0)
        self.assertLess(u_salt, 0.0)
        self.assertGreater(u_like, 0.0)
        self.assertLess(sb3.COULOMB_KCAL_A * (-0.5) / (eps_o * 3.0), u_salt)
        self.assertLess(u_salt, sb3.COULOMB_KCAL_A * (-0.5) / (eps_w * 3.0))

    def test_05_monogamous_nonvacuous_disulfide_matching_and_morse_well(self):
        # Non-vacuous 3-CYS frustrated cluster: CYS 0 and CYS 2 close (CB~3.7 A), CYS 4 also within CB<4.8 A of CYS 2
        # Mutual-nearest MUST return EXACTLY 1 matched pair [(0, 2)] (non-empty AND degree <= 1)!
        hp = sb3._build_synthetic_disulfide_peptide_bb()
        bb = np.zeros((5, 4, 3), dtype=np.float64)
        bb[0] = hp[0]                                # CYS 0 facing +y
        bb[1] = hp[1] + np.array([20.0, 0.0, 0.0])   # ALA spacer
        bb[2] = hp[6]                                # CYS 2 facing -y (d_CB(0,2) ~ 3.9 A)
        bb[3] = hp[2] + np.array([20.0, 0.0, 0.0])   # ALA spacer
        bb[4] = hp[0] + np.array([0.8, 0.4, 0.3])    # CYS 4 slightly farther from CYS 2 than CYS 0 is
        pairs = sb3.detect_disulfides_mutual_nearest(["CYS", "ALA", "CYS", "ALA", "CYS"], bb)
        self.assertEqual(len(pairs), 1, f"Expected non-vacuous single match, got {pairs}")
        deg: dict[int, int] = {}
        for i, j, _ in pairs:
            deg[i] = deg.get(i, 0) + 1
            deg[j] = deg.get(j, 0) + 1
        self.assertTrue(all(v <= 1 for v in deg.values()))
        # Morse well attains exact minimum -D_SS at r_ss_eq
        D = self.ss_liv["d_ss_morse_kcal"]
        a = self.ss_liv["a_ss_morse_ang_inv"]
        req = self.ss_liv["r_ss_eq_ang"]
        v_eq = D * ((1.0 - math.exp(-a * (req - req))) ** 2 - 1.0)
        self.assertAlmostEqual(v_eq, -D, places=12)
        for r in (1.5, 2.0, 2.5, 4.0):
            self.assertGreater(D * ((1.0 - math.exp(-a * (r - req))) ** 2 - 1.0), v_eq)

    def test_06_sp3_torsion_wells_and_bond_classification(self):
        b_cc = float(self.cfg["b4_a"]["chi_torsions"]["C-C_sp3_VAL"]["barrier_kcal"])
        for ang in (-60.0, 60.0, 180.0):
            self.assertAlmostEqual(0.5 * b_cc * (1.0 + math.cos(3.0 * math.radians(ang))), 0.0, places=13)
        for ang in (0.0, 120.0, -120.0):
            self.assertAlmostEqual(0.5 * b_cc * (1.0 + math.cos(3.0 * math.radians(ang))), b_cc, places=13)
        for aa in ("PHE", "TYR", "TRP", "HIS", "ASN", "ASP"):
            self.assertEqual([ci for ci, _ in sb3.SP3_TORSION_BONDS[aa]], [0])

    def test_07_nonvacuous_disulfide_se3_invariance(self):
        seq_syn = list(sb3.SYNTHETIC_PEPTIDE_SEQ)
        aac_syn = np.array([sa7.AA_ORDER_20.index(a) for a in seq_syn], dtype=np.int32)
        bb_syn = sb3._build_synthetic_disulfide_peptide_bb()
        ss0 = sb3.detect_disulfides_mutual_nearest(seq_syn, bb_syn)
        self.assertEqual(len(ss0), 1, f"Synthetic peptide must trigger covalent SS switch! got {ss0}")

        ang = -0.83
        axis = np.array([-0.5, 0.6, 0.6244997998398398], dtype=np.float64)
        axis /= np.linalg.norm(axis)
        K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]], dtype=np.float64)
        R = np.eye(3) + math.sin(ang) * K + (1.0 - math.cos(ang)) * (K @ K)
        t_vec = np.array([-7.3, 11.4, 2.9], dtype=np.float64)
        bb_rot = bb_syn @ R.T + t_vec[None, None, :]
        ss1 = sb3.detect_disulfides_mutual_nearest(seq_syn, bb_rot)
        self.assertEqual([(i, j) for i, j, _ in ss0], [(i, j) for i, j, _ in ss1])

        for mode, pfilt in (("living", "comp"), ("frozen", "comp"), ("living", "pure_same")):
            opts = {
                "mode": mode, "pair_filter": pfilt, "lin_nonpol": True,
                "two_df_release": self.water_scales["two_dF_surf_living_kcal"],
                "use_coulomb": True, "use_bb_relief": True, "use_ss_switch": True, "use_tor": True, "n_passes": 2,
            }
            sc1, fp1 = sb3.pack_stageB3_sidechains(seq_syn, aac_syn, bb_syn, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts)
            sc2, fp2 = sb3.pack_stageB3_sidechains(seq_syn, aac_syn, bb_rot, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts)
            self.assertLess(max(fp1, fp2), 1e-12)
            max_err = max(
                float(np.linalg.norm((p1 @ R.T + t_vec) - p2))
                for r in range(len(seq_syn)) for (_, _, p1), (_, _, p2) in zip(sc1[r], sc2[r])
            )
            self.assertLess(max_err, 1e-10)

    def test_08_exact_signflip_and_holm_bonferroni(self):
        all_neg = [-0.2] * 10
        self.assertAlmostEqual(sb3.exact_signflip_p_le(all_neg), 1.0 / 1024.0, places=15)
        self.assertAlmostEqual(sb3.exact_signflip_p_ge([-x for x in all_neg]), 1.0 / 1024.0, places=15)
        hb = sb3.holm_bonferroni({"a": 0.001, "b": 0.01, "c": 0.03, "d": 0.20})
        self.assertAlmostEqual(hb["a"], 0.004, places=15)
        self.assertAlmostEqual(hb["b"], 0.03, places=15)
        self.assertAlmostEqual(hb["c"], 0.06, places=15)
        self.assertAlmostEqual(hb["d"], 0.20, places=15)

    def test_09_coulomb_long_range_arg_arg_22p5A_included(self):
        """Regression test for Astra P1-3: ARG-GLY-ARG with CA-CA = 22.5 A and NH-NH < 10 A MUST feel
        Maxwell-screened Coulomb repulsion in BOTH global energy AND pack_stageB3_sidechains's local search!"""
        hp = sb3._build_synthetic_disulfide_peptide_bb()
        bb0 = hp[0].copy()
        # Use ARG's preferred steric/SASA isolated rotamer (69, 180, 180, 180) so use_coulomb=False
        # picks it cleanly (facing straight toward ARG 2 at d_CA = 22.50 A, NH-NH < 10 A!), while
        # use_coulomb=True feels > 0.5 kcal/mol Maxwell-screened repulsion and MUST swing away!
        rp_ext = (69.0, 180.0, 180.0, 180.0)
        atoms0 = sda.build_sidechain_heavy_atoms("ARG", bb0[0], bb0[1], bb0[2], rp_ext)
        cz0 = np.asarray(atoms0[4][1], dtype=np.float64)
        u_dir = cz0 - bb0[1]
        u_dir = u_dir / np.linalg.norm(u_dir)
        # 180-deg rotation around an axis perpendicular to u_dir reverses u_dir cleanly (proper SO(3)!)
        perp = np.array([1.0, 0.0, 0.0], dtype=np.float64)
        if abs(float(np.dot(perp, u_dir))) > 0.9:
            perp = np.array([0.0, 1.0, 0.0], dtype=np.float64)
        perp = perp - float(np.dot(perp, u_dir)) * u_dir
        perp = perp / np.linalg.norm(perp)
        R180 = 2.0 * np.outer(perp, perp) - np.eye(3)
        bb2 = (bb0 - bb0[1][None, :]) @ R180.T + (bb0[1] + 22.5 * u_dir)[None, :]
        bb = np.zeros((3, 4, 3), dtype=np.float64)
        bb[0] = bb0
        bb[1] = bb0 + np.array([0.0, 0.0, 15.0])  # GLY spacer off-axis
        bb[2] = bb2
        d_ca = float(np.linalg.norm(bb[0, 1] - bb[2, 1]))
        self.assertAlmostEqual(d_ca, 22.5, places=6)

        seq = ["ARG", "GLY", "ARG"]
        aac = np.array([sa7.AA_ORDER_20.index(a) for a in seq], dtype=np.int32)
        # Verify NH-NH distance is well inside 10.0 A cutoff when both are extended
        atoms2 = sda.build_sidechain_heavy_atoms("ARG", bb[2, 0], bb[2, 1], bb[2, 2], rp_ext)
        min_nh_d = min(
            float(np.linalg.norm(np.asarray(atoms0[k0][1]) - np.asarray(atoms2[k2][1])))
            for k0 in (5, 6) for k2 in (5, 6)
        )
        self.assertLess(min_nh_d, 10.0, f"Expected NH-NH < 10 A, got {min_nh_d:.3f} A")

        opts_on = {
            "mode": "living", "pair_filter": "comp", "lin_nonpol": True,
            "two_df_release": self.water_scales["two_dF_surf_living_kcal"],
            "use_coulomb": True, "use_bb_relief": True, "use_ss_switch": True, "use_tor": True, "n_passes": 1,
        }
        opts_off = dict(opts_on, use_coulomb=False)
        rp_pair = [rp_ext, (), rp_ext]
        sc_ext, pol_ext = [], []
        for idx, aa in enumerate(seq):
            atoms = sda.build_sidechain_heavy_atoms(aa, bb[idx, 0], bb[idx, 1], bb[idx, 2], rp_pair[idx])
            arr = np.asarray([p for _, p in atoms], dtype=np.float64) if atoms else np.zeros((0, 3))
            sc_ext.append(arr)
            anames = list(sb2.SC_ATOM_NAMES[aa])
            amap = {anames[k]: arr[k] for k in range(len(anames))}
            pmap = {}
            for k, an in enumerate(anames):
                meta = sb2.SC_POLAR_META.get((aa, an))
                if meta is None:
                    continue
                vd, va, mu0, pspec, is_pos, is_neg = meta
                u_sc = sb1._unit(arr[k] - amap[pspec[0]]) if len(pspec) == 1 else sb1._unit(-(sb1._unit(amap[pspec[0]] - arr[k]) + sb1._unit(amap[pspec[1]] - arr[k])))
                pmap[k] = {"res": idx, "sc_k": k, "el": atoms[k][0], "xyz": arr[k], "u": u_sc, "mu0": mu0, "vd": vd, "va": va, "pos": is_pos, "neg": is_neg, "q": sb3.site_formal_charge(aa, an)}
            pol_ext.append(pmap)
        e_on = sb3.eval_stageB3_global_energy(seq, bb, rp_pair, sc_ext, pol_ext, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts_on)
        e_off = sb3.eval_stageB3_global_energy(seq, bb, rp_pair, sc_ext, pol_ext, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts_off)
        self.assertGreater(e_on - e_off, 0.5, f"Expected > 0.5 kcal/mol ARG-ARG repulsion at d_CA={d_ca:.2f} A, got {e_on - e_off}")

        # Also verify pack_stageB3_sidechains itself responds to the 22.5 A Coulomb interaction (moves ARG apart!)
        sc_p_on, _, rp_p_on, sc_arr_on, pol_p_on = sb3.pack_stageB3_sidechains(seq, aac, bb, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts_on, return_state=True)
        sc_p_off, _, rp_p_off, sc_arr_off, pol_p_off = sb3.pack_stageB3_sidechains(seq, aac, bb, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts_off, return_state=True)
        # Under opts_on, the packed state must have strictly <= energy than the opts_off packed state evaluated under opts_on!
        e_on_of_on = sb3.eval_stageB3_global_energy(seq, bb, rp_p_on, sc_arr_on, pol_p_on, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts_on)
        e_on_of_off = sb3.eval_stageB3_global_energy(seq, bb, rp_p_off, sc_arr_off, pol_p_off, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts_on)
        self.assertLessEqual(e_on_of_on, e_on_of_off + 1e-9)
        self.assertNotEqual(rp_p_on, rp_p_off, "Expected 22.5 A ARG-ARG Coulomb repulsion to alter packed rotamers!")

    def test_10_local_vs_global_energy_monotone_and_exact_on_unblinded_1lwb(self):
        """Regression test for Astra P1-2: verify global E_B3 decreases monotonically through packing
        AND single-residue local move delta on unblinded 1LWB (incl. ARG 27 & ARG 93, Astra's exact failing cases!)
        matches whole-protein global E_B3 delta to < 1e-10 kcal/mol!"""
        seq = list(sb3.SYNTHETIC_PEPTIDE_SEQ)
        aac = np.array([sa7.AA_ORDER_20.index(a) for a in seq], dtype=np.int32)
        bb = sb3._build_synthetic_disulfide_peptide_bb()
        opts = {
            "mode": "living", "pair_filter": "comp", "lin_nonpol": True,
            "two_df_release": self.water_scales["two_dF_surf_living_kcal"],
            "use_coulomb": True, "use_bb_relief": True, "use_ss_switch": True, "use_tor": True, "n_passes": 1,
        }
        _, _, rp0, sc0, pol0 = sb3.pack_stageB3_sidechains(seq, aac, bb, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, dict(opts, n_passes=0), return_state=True)
        _, _, rp1, sc1, pol1 = sb3.pack_stageB3_sidechains(seq, aac, bb, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, dict(opts, n_passes=1), return_state=True)
        _, _, rp2, sc2, pol2 = sb3.pack_stageB3_sidechains(seq, aac, bb, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, dict(opts, n_passes=2), return_state=True)
        e0 = sb3.eval_stageB3_global_energy(seq, bb, rp0, sc0, pol0, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts)
        e1 = sb3.eval_stageB3_global_energy(seq, bb, rp1, sc1, pol1, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts)
        e2 = sb3.eval_stageB3_global_energy(seq, bb, rp2, sc2, pol2, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts)
        self.assertLessEqual(e1, e0 + 1e-9)
        self.assertLessEqual(e2, e1 + 1e-9)

        # Direct exact local-vs-global energy parity check on unblinded 1LWB (specifically ARG 27 & ARG 93,
        # Astra P1-2's exact 0.010958 kcal/mol failing cases!). Assert abs(local_dE - global_dE) < 1e-10!
        _, seq_1lwb, aac_1lwb, bb_1lwb, _ = sa7.parse_pdb_named_heavy(sb3.PDB_B2_DIR / "pdb_00001lwb.pdb.gz")
        aud = {27: [], 93: []}
        _, _, rp_l0, sc_l0, pol_l0 = sb3.pack_stageB3_sidechains(seq_1lwb, aac_1lwb, bb_1lwb, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, dict(opts, n_passes=0), return_state=True)
        _, _, rp_l1, sc_l1, pol_l1 = sb3.pack_stageB3_sidechains(seq_1lwb, aac_1lwb, bb_1lwb, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, dict(opts, n_passes=1), return_state=True, audit_residues=aud)
        e_l0 = sb3.eval_stageB3_global_energy(seq_1lwb, bb_1lwb, rp_l0, sc_l0, pol_l0, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts)
        e_l1 = sb3.eval_stageB3_global_energy(seq_1lwb, bb_1lwb, rp_l1, sc_l1, pol_l1, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts)
        self.assertLess(e_l1, e_l0 - 1.0, f"Expected pass-1 global E drop on 1LWB, got {e_l0:.4f} -> {e_l1:.4f}")

        max_local_global_err = 0.0
        for target_idx in (27, 93):
            self.assertEqual(seq_1lwb[target_idx], "ARG")
            recs = aud[target_idx]
            self.assertGreater(len(recs), 0)
            base_rp, base_sc, base_pol = recs[0]["base"]
            e_base_glob = sb3.eval_stageB3_global_energy(seq_1lwb, bb_1lwb, base_rp, base_sc, base_pol, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts)
            # Check first 6 candidates (covering diverse rotamers & H-bond components) to < 1e-10 kcal/mol!
            for rec in recs[:6]:
                cand_rp = list(base_rp)
                cand_sc = list(base_sc)
                cand_pol = list(base_pol)
                cand_rp[target_idx] = rec["rp_c"]
                cand_sc[target_idx] = rec["sc_c"]
                cand_pol[target_idx] = rec["pol_c"]
                e_cand_glob = sb3.eval_stageB3_global_energy(seq_1lwb, bb_1lwb, cand_rp, cand_sc, cand_pol, self.cfg, self.tables_liv, self.bb_el_liv, self.ss_liv, self.fast_clr, opts)
                glob_dE = e_cand_glob - e_base_glob
                err = abs(rec["local_dE"] - glob_dE)
                if err > max_local_global_err:
                    max_local_global_err = err
                self.assertLess(err, 1e-10, f"1LWB res {target_idx}: local_dE={rec['local_dE']:.12f} vs global_dE={glob_dE:.12f} (err={err:.3e})")
        print(f" [1LWB ARG 27/93 max |local_dE - global_dE| = {max_local_global_err:.3e} kcal/mol]", end="", flush=True)

    def test_11_all_11_arms_job_path_and_identical_rmsd_populations_on_unblinded_1y0m(self):
        """Regression test for BOTH P0-1 (clash_3k crash) and P1-4 (identical named/sym RMSD atom sets):
        pushes ALL 11 arms through `_pack_one_job` on already-unblinded Stage B.2 `1y0m`, verifying
        sealed B.2 bit-exactness on clash_3k/b1/b2 and identical atom counts + sym <= named."""
        b2_sealed = json.loads((REPO_ROOT / "docs/audits/full-energy-continuous-packing-backrub/block3_blind_packing.json").read_text())["by_pdb"]["1y0m"]["arms"]
        two_df_liv = self.water_scales["two_dF_surf_living_kcal"]
        two_df_frz = self.water_scales["two_dF_surf_frozen_kcal"]
        arm_specs = [
            ("clash_3k",           {}, self.tables_liv, self.bb_el_liv, self.ss_liv),
            ("b1_uncapped_3k",     {}, self.tables_liv, self.bb_el_liv, self.ss_liv),
            ("b2_born_occl_liv",   {}, self.tables_liv, self.bb_el_liv, self.ss_liv),
            ("b3_full_liv",        {"mode": "living", "pair_filter": "comp",      "lin_nonpol": True,  "two_df_release": two_df_liv, "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, self.tables_liv, self.bb_el_liv, self.ss_liv),
            ("b3_frz_clr_liv_tab", {"mode": "frozen", "pair_filter": "comp",      "lin_nonpol": True,  "two_df_release": two_df_liv, "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, self.tables_liv, self.bb_el_liv, self.ss_liv),
            ("b3_frz_full",        {"mode": "frozen", "pair_filter": "comp",      "lin_nonpol": True,  "two_df_release": two_df_frz, "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, self.tables_frz, self.bb_el_frz, self.ss_frz),
            ("b3_same_pol_ctrl",   {"mode": "living", "pair_filter": "pure_same", "lin_nonpol": True,  "two_df_release": two_df_liv, "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, self.tables_liv, self.bb_el_liv, self.ss_liv),
            ("b3_no_coul",         {"mode": "living", "pair_filter": "comp",      "lin_nonpol": True,  "two_df_release": two_df_liv, "use_coulomb": False, "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, self.tables_liv, self.bb_el_liv, self.ss_liv),
            ("b3_no_2dF",          {"mode": "living", "pair_filter": "comp",      "lin_nonpol": True,  "two_df_release": 0.0,        "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, self.tables_liv, self.bb_el_liv, self.ss_liv),
            ("b3_born_nonpol",     {"mode": "living", "pair_filter": "comp",      "lin_nonpol": False, "two_df_release": two_df_liv, "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, self.tables_liv, self.bb_el_liv, self.ss_liv),
            ("b3_no_ss",           {"mode": "living", "pair_filter": "comp",      "lin_nonpol": True,  "two_df_release": two_df_liv, "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": False, "use_tor": True}, self.tables_liv, self.bb_el_liv, self.ss_liv),
        ]
        jobs = [(str(sb3.PDB_B2_DIR), "1y0m", aname, opts, self.cfg, tbl, bbel, ssv) for aname, opts, tbl, bbel, ssv in arm_specs]
        got = {}
        with ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 4)) as ex:
            for _, aname, mets in ex.map(sb3._pack_one_job, jobs):
                got[aname] = mets
        for aname, _, _, _, _ in arm_specs:
            mets = got[aname]
            self.assertEqual(mets["n_all_atoms"], 263)
            self.assertEqual(mets["n_polar_atoms"], 57)
            self.assertLessEqual(mets["rmsd_all_sym"], mets["rmsd_all_named"] + 1e-12)
            self.assertLessEqual(mets["rmsd_polar_sym"], mets["rmsd_polar_named"] + 1e-12)
            self.assertLess(mets["eval_fp_living"], 1e-11)
            self.assertLess(mets["eval_fp_frozen"], 1e-11)
            if aname.startswith("b3_"):
                self.assertLess(mets["search_max_fp_residual"], 1e-11)

        # Verify exact reproduction of sealed Stage B.2 legacy baselines on 1y0m
        self.assertAlmostEqual(got["clash_3k"]["rmsd_all_named"], b2_sealed["clash_3k"]["rmsd_all"], places=12)
        self.assertAlmostEqual(got["b1_uncapped_3k"]["rmsd_all_named"], b2_sealed["b1_uncapped_3k"]["rmsd_all"], places=12)
        self.assertAlmostEqual(got["b2_born_occl_liv"]["rmsd_all_named"], b2_sealed["born_occl_cont_liv"]["rmsd_all"], places=12)


if __name__ == "__main__":
    unittest.main(verbosity=2)

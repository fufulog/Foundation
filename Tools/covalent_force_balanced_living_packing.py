#!/usr/bin/env python3
"""
Rung 31 Stage B.3 — Covalent, Reciprocal, Water-Release & Maxwell-Screened Living Side-Chain Packing.

Strictly zero continuous fitted parameters, zero neural networks / ML, zero empirical
rotamer/Ramachandran/max-ASA libraries, and zero SSBOND header peeking.

Implements the discrete packing counterpart of the six theorem families certified in
`Tools/CovalentForceBalancedLivingPacking.lean` (44 theorems, -DwarningAsError=true, 0 sorryAx):
  1. Exact strictly convex valence-crowding dual Psi(u) solver (living AND frozen < 1e-11!)
  2. Mutual-nearest monogamous LP096 covalent disulfide channel switch + Stage A Morse well
  3. Stage A sp3-sp3 torsional confinement V_3(B_3, chi)
  4. Two-submanifold (SC + BB) incumbent-burial Gauss-Born reciprocity via sealed trans-NMA
  5. Local-patch linear nonpolar desolvation vs. monopole Gauss-Born polar heteroatom desolvation
  6. Maxwell method-of-images interface screened Coulomb + Stage A.3 living two-water release
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
import math
from pathlib import Path
from statistics import fmean
import subprocess
import sys
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.special import i0

REPO_ROOT = Path(__file__).resolve().parents[1]
TOOLS_DIR = REPO_ROOT / "Tools"
LP_DIR = REPO_ROOT / "experiments" / "lattice_physics"
sys.path.insert(0, str(TOOLS_DIR))
sys.path.insert(0, str(LP_DIR))

import coupled_living_gauss_born_polar_lattice as sb1
import full_energy_continuous_packing_backrub as sb2
import maxwell_source_polar_compensated_transfer as sa8
import signed_amphipathic_living_transfer as sa7
import smooth_dielectric_allatom as sda

OUT_DOC_DEFAULT = REPO_ROOT / "docs" / "audits" / "covalent-force-balanced-living-packing"
PDB_B2_DIR = LP_DIR / "data" / "pdb_stageB2_blind10_xray_v1"
PDB_B3_DIR = LP_DIR / "data" / "pdb_stageB3_blind10_xray_v1"
LEAN_FILE = TOOLS_DIR / "CovalentForceBalancedLivingPacking.lean"
AXIOMS_FILE = OUT_DOC_DEFAULT / "axioms.txt"
PROTOCOL_FILE = OUT_DOC_DEFAULT / "protocol.md"
CHECKER_FILE = TOOLS_DIR / "check_covalent_force_balanced_living_packing.py"
TEST_FILE = TOOLS_DIR / "test_covalent_force_balanced_living_packing.py"

BOHR_TO_ANG = 0.529177210903
HA_TO_KCAL = 627.5094740631
COULOMB_KCAL_A = 332.063713  # exact e^2 / (4 pi eps_0) in kcal/mol * A
SHUFFLE_SEED_BASE = 20260310
N_THREAD_SHUFFLES = 20

PANEL_B2_PIDS = list(sb2.PANEL_B2_PIDS)
PANEL_B3_PIDS = ["2qt4", "3a7l", "4b50", "4pqd", "6tg6", "6ufw", "7chr", "8gc6", "8jn0", "9dw2"]

PINNED_UPSTREAM_SHA256: Dict[str, str] = {
    "Tools/CovalentForceBalancedLivingPacking.lean": "d96af59b62dc521327e88cc62c7d460f74d6e11c29d8851994b94db08b0329ef",
    "docs/audits/covalent-force-balanced-living-packing/axioms.txt": "e6061a634177042219bc44ef65847709ba02df27f57971cef27f7feb1efb4c5e",
    "experiments/lattice_physics/data/pdb_stageB3_blind10_xray_v1/MANIFEST.json": "82a2b66673cfeade7655281de09697533bce5109d935e5e2807746966a6ae03c",
    "experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/MANIFEST.json": "0d4bb00099654bf13a06bded66936ce416daad2ce17f8406584f82ea880327bf",
    "docs/audits/amino-chemistry/block1_atoms.json": "7e77e6165660ba1600f8510f43f29b8e934f3f8d2b06680e23d10e4941daa9e6",
    "docs/audits/amino-chemistry/block3_peptide.json": "c24ff9d58d83c14390170ceacc4e50d9d49572afa56dd8f4c1918f3b057ca70e",
    "docs/audits/amino-chemistry/block4_amino_acids.json": "c7624da22fd827a7a47f52dafa3145eea4027ea8995fc66332fe17e82a22c223",
    "docs/audits/hydration-zero-point/block1_water_rspt.json": "283d7cbed7415f4517caec446c7dc148b8dfab12f93065c374810614a6681c92",
    "docs/audits/coupled-living-gauss-born-polar-lattice/block2_maxstress_tess_split.json": "716f17edcb136b53e76d0a8d92787c20da4b5567921e26dc67056a48f222a83d",
    "docs/audits/full-energy-continuous-packing-backrub/block3_blind_packing.json": "aaad35c4c462c06f23f1656f9a280271edfc83c95a8b38772ff1ba9e92f04739",
}

EXPECTED_LEAN_THEOREMS = 44

SYM_SWAPS: Dict[str, List[List[Tuple[str, str]]]] = {
    "ASP": [[("OD1", "OD2")]],
    "GLU": [[("OE1", "OE2")]],
    "PHE": [[("CD1", "CD2"), ("CE1", "CE2")]],
    "TYR": [[("CD1", "CD2"), ("CE1", "CE2")]],
    "VAL": [[("CG1", "CG2")]],
    "LEU": [[("CD1", "CD2")]],
    "ARG": [[("NH1", "NH2")]],
}

SP3_TORSION_BONDS: Dict[str, List[Tuple[int, str]]] = {
    "VAL": [(0, "C-C_sp3_VAL")],
    "ILE": [(0, "C-C_sp3_VAL"), (1, "C-C_sp3_VAL")],
    "LEU": [(0, "C-C_sp3_VAL"), (1, "C-C_sp3_VAL")],
    "MET": [(0, "C-C_sp3_VAL"), (1, "C-C_sp3_VAL"), (2, "C-S_CYS")],
    "SER": [(0, "C-C_sp3_VAL")],
    "THR": [(0, "C-C_sp3_VAL")],
    "CYS": [(0, "C-C_sp3_VAL")],
    "ASN": [(0, "C-C_sp3_VAL")],
    "ASP": [(0, "C-C_sp3_VAL")],
    "GLN": [(0, "C-C_sp3_VAL"), (1, "C-C_sp3_VAL")],
    "GLU": [(0, "C-C_sp3_VAL"), (1, "C-C_sp3_VAL")],
    "HIS": [(0, "C-C_sp3_VAL")],
    "PHE": [(0, "C-C_sp3_VAL")],
    "TYR": [(0, "C-C_sp3_VAL")],
    "TRP": [(0, "C-C_sp3_VAL")],
    "LYS": [(0, "C-C_sp3_VAL"), (1, "C-C_sp3_VAL"), (2, "C-C_sp3_VAL"), (3, "C-C_sp3_VAL")],
    "ARG": [(0, "C-C_sp3_VAL"), (1, "C-C_sp3_VAL"), (2, "C-C_sp3_VAL")],
}

APOLAR_FLEX_AAS = {"VAL", "ILE", "LEU", "PHE", "MET", "CYS", "PRO"}
GL16_X, GL16_W = np.polynomial.legendre.leggauss(16)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def write_sealed_json(out_dir: Path, name: str, obj: Any) -> str:
    raw = (json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    (out_dir / name).write_bytes(raw)
    dig = sha256_bytes(raw)
    (out_dir / f"{name}.sha256").write_text(f"{dig}  {name}\n", encoding="utf-8")
    return dig


def git_info() -> Dict[str, Any]:
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True).strip()
    branch = subprocess.check_output(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=REPO_ROOT, text=True).strip()
    dirty = bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=REPO_ROOT, text=True).strip())
    return {"head": head, "branch": branch, "dirty": dirty}


def exact_signflip_p_le(diffs: Sequence[float]) -> float:
    arr = [float(x) for x in diffs]
    n = len(arr)
    obs = sum(arr)
    cnt = 0
    for mask in range(1 << n):
        s = 0.0
        for i in range(n):
            s += arr[i] if ((mask >> i) & 1) else -arr[i]
        if s <= obs + 1e-12:
            cnt += 1
    return cnt / float(1 << n)


def exact_signflip_p_ge(diffs: Sequence[float]) -> float:
    return exact_signflip_p_le([-float(x) for x in diffs])


def holm_bonferroni(p_map: Dict[str, float]) -> Dict[str, float]:
    items = sorted(p_map.items(), key=lambda kv: (kv[1], kv[0]))
    m = len(items)
    adj: Dict[str, float] = {}
    running_max = 0.0
    for idx, (k, pv) in enumerate(items):
        val = min(1.0, float(pv) * (m - idx))
        if val > running_max:
            running_max = val
        adj[k] = running_max
    return adj


def site_formal_charge(aa_eff: str, an: str) -> float:
    if aa_eff == "ASP" and an in ("OD1", "OD2"):
        return -0.5
    if aa_eff == "GLU" and an in ("OE1", "OE2"):
        return -0.5
    if aa_eff == "LYS" and an == "NZ":
        return 1.0
    if aa_eff == "ARG" and an in ("NH1", "NH2"):
        return 0.5
    return 0.0


# =============================================================================
# Upstream Sealed Zero-Parameter Constants
# =============================================================================

def verify_pinned_upstream() -> Dict[str, str]:
    digests: Dict[str, str] = {}
    for rel, expected in PINNED_UPSTREAM_SHA256.items():
        got = sha256_file(REPO_ROOT / rel)
        if got != expected:
            raise RuntimeError(f"Pinned upstream SHA-256 mismatch for {rel}: got {got}, expected {expected}")
        digests[rel] = got
    return digests


def compute_bb_trans_nma_sigma(cfg: Dict[str, Any]) -> Dict[str, Dict[str, float]]:
    nma = cfg["b3_a"]["nma"]["trans"]
    elems = list(nma["symbols"])
    xyz = np.asarray(nma["xyz_ang"], dtype=np.float64)
    q_esp = np.asarray(nma["q_esp"], dtype=np.float64)
    rv_el = cfg["rv_el"]
    rv = np.array([rv_el[s] for s in elems], dtype=np.float64)
    n_at = len(elems)
    hidx = [i for i, s in enumerate(elems) if s != "H"]
    hpar = {i: int(np.argmin([np.linalg.norm(xyz[i] - xyz[h]) for h in hidx])) for i, s in enumerate(elems) if s == "H"}
    groups = [[hi] + [i for i, p in hpar.items() if p == k] for k, hi in enumerate(hidx)]

    out: Dict[str, Dict[str, float]] = {}
    for arm in ("living", "frozen"):
        a3_arm = cfg["b1_a3"]["by_arm"][arm]
        a4_arm = cfg["b1_a4"]["by_arm"][arm]
        r_w = float(a3_arm["R_w_vdW_ang"])
        eps_w = float(a3_arm["eps_w_tet"])
        r_c = float(a4_arm["R_C_vdW_ang"])
        eps_o = float(a4_arm["eos_primary"]["eps_oil"])
        A_h, _ = sa7.exact_per_atom_minkowski_A_H(xyz[hidx], rv[hidx] + r_w)

        def _solve(P, N, W, own, eps):
            op = sda.build_iefpcm_operator(P, N, W, eps)
            d_bohr = np.linalg.norm((P[:, None, :] - xyz[None, :, :]) / BOHR_TO_ANG, axis=-1)
            phi = np.sum(q_esp[None, :] / np.maximum(d_bohr, 1e-9), axis=1)
            q_ind = op["Q_rf_au"] @ phi
            g_kcal = 0.5 * float(np.dot(phi, q_ind)) * HA_TO_KCAL
            gt = sa8.maxwell_stress_tessera_energy(g_kcal, q_ind, W)
            return np.array([float(np.sum(sa7._accumulate_by_owners(gt, own, n_at)[g])) for g in groups])

        Pw, Nw, Ww, own_w = sa7.build_ses_with_owners(xyz, rv, r_w, chg_xyz=xyz, n_pts=194)
        ewg = _solve(Pw, Nw, Ww, own_w, eps_w)
        Po, No, Wo, own_o = sa7.build_union_spheres_with_owners(xyz, rv + r_c, chg_xyz=xyz, n_pts=194)
        eog = _solve(Po, No, Wo, own_o, eps_o)
        el_g = ewg - eog
        out[arm] = {
            "N": float(el_g[3] / A_h[3]),
            "O": float(el_g[2] / A_h[2]),
            "C": float(el_g[1] / A_h[1]),
            "CA": float(0.5 * (el_g[0] / A_h[0] + el_g[4] / A_h[4])),
            "dG_O_ref": float(-el_g[2]),
            "dG_N_ref": float(-el_g[3]),
        }
    return out


def compute_interfacial_water_release_scales(cfg: Dict[str, Any]) -> Dict[str, float]:
    w_clr = cfg["b1_a3"]["living_water_clr_CP"]
    lam_w = float(w_clr["Lambda_w_CP_kcal"])
    k_b = float(w_clr["K_bulk"])
    r_b = float(w_clr["r_bulk"])
    c_surf = float(w_clr["c_surf"])
    c_bulk = float(w_clr["c_bulk"])
    v_bulk = float(w_clr["V_bulk"])
    df_liv = float(cfg["b1_a3"]["dF_surf_CP_kcal"])
    v_frz_surf = (k_b * k_b) / r_b - c_surf * math.log(float(i0(k_b)))
    df_frz = lam_w * (v_frz_surf - v_bulk)
    df_frz_alg = lam_w * (c_bulk - c_surf) * math.log(float(i0(k_b)))
    return {
        "Lambda_w_CP_kcal": lam_w,
        "K_bulk": k_b,
        "r_bulk": r_b,
        "c_surf": c_surf,
        "c_bulk": c_bulk,
        "V_bulk": v_bulk,
        "V_frozen_surf": v_frz_surf,
        "dF_surf_living_kcal": df_liv,
        "dF_surf_frozen_kcal": df_frz,
        "dF_surf_frozen_alg_kcal": df_frz_alg,
        "two_dF_surf_living_kcal": 2.0 * df_liv,
        "two_dF_surf_frozen_kcal": 2.0 * df_frz,
        "frozen_to_living_ratio": df_frz / df_liv,
    }


def extract_ss_morse_params(cfg: Dict[str, Any], arm: str = "living") -> Dict[str, float]:
    ss_redox = cfg["b4_a"]["reference_pairs"]["Disulfide_redox"]
    p_ss = cfg["b1_a"]["arms"][arm]["pairs"]["S-S"]
    b_ss = float(p_ss["b_ov_inv_bohr"]) / BOHR_TO_ANG
    return {
        "r_ss_eq_ang": float(ss_redox["r_SS_ang"]),
        "d_ss_morse_kcal": float(ss_redox["dE_rxn_631Gdp_kcal"]),
        "a_ss_morse_ang_inv": 0.5 * b_ss,
    }


# =============================================================================
# Lean Theorem 3B: Monogamous Mutual-Nearest Disulfide Matcher
# =============================================================================

def detect_disulfides_mutual_nearest(seq_names: Sequence[str], bb_arr: np.ndarray) -> List[Tuple[int, int, float]]:
    cys_data: List[Tuple[int, np.ndarray, List[np.ndarray]]] = []
    for i, aa in enumerate(seq_names):
        if aa == "CYS":
            N, CA, C = bb_arr[i, 0], bb_arr[i, 1], bb_arr[i, 2]
            cb = sda._place_tetrahedral_cb(N, CA, C)
            sgs = [sda.build_sidechain_heavy_atoms("CYS", N, CA, C, rp)[1][1] for rp in sda.CANONICAL_ROTAMERS["CYS"]]
            cys_data.append((i, cb, sgs))
    m = len(cys_data)
    if m < 2:
        return []
    INF = 1e9
    dist = np.full((m, m), INF, dtype=np.float64)
    for a in range(m):
        ia, cba, sgsa = cys_data[a]
        for b in range(a + 1, m):
            ib, cbb, sgsb = cys_data[b]
            if abs(ia - ib) < 2:
                continue
            if float(np.linalg.norm(cba - cbb)) >= sa7.DISULFIDE_CB_CUT_ANG:
                continue
            d_min = min(float(np.linalg.norm(pa - pb)) for pa in sgsa for pb in sgsb)
            if d_min < sa7.DISULFIDE_SG_CUT_ANG:
                dist[a, b] = d_min
                dist[b, a] = d_min
    pairs: List[Tuple[int, int, float]] = []
    for a in range(m):
        row_a = dist[a]
        b = int(np.argmin(row_a))
        if row_a[b] >= INF or b <= a:
            continue
        if int(np.sum(row_a <= row_a[b] + 1e-12)) != 1:
            continue
        row_b = dist[b]
        if int(np.argmin(row_b)) != a or int(np.sum(row_b <= row_b[a] + 1e-12)) != 1:
            continue
        ia, ib = cys_data[a][0], cys_data[b][0]
        pairs.append((min(ia, ib), max(ia, ib), float(row_a[b])))
    return pairs


# =============================================================================
# Lean Theorem 1A: Exact Strictly Convex Valence-Crowding Dual Psi(u) Solver
# =============================================================================

def eval_crowding_dual_psi(
    u: np.ndarray,
    v_role: np.ndarray,
    edge_roles: List[Tuple[int, int]],
    a_e: np.ndarray,
    s_e: np.ndarray,
    fast_clr: sb2.FastExactCLR,
    mode: str,
) -> float:
    """Exact numerical evaluation of the Lean Theorem 1A strictly convex dual Psi(u):
    Psi(u) = sum_r (v_r/2)*(exp(2*u_r) - 1) - sum_e a_e * int_0^{u_{r1}+u_{r2}} H(s_e * exp(-z)) dz."""
    psi = float(np.sum(0.5 * v_role * (np.exp(2.0 * u) - 1.0)))
    for idx, (r1, r2) in enumerate(edge_roles):
        z_hi = float(u[r1] + u[r2])
        if z_hi <= 0.0:
            continue
        half = 0.5 * z_hi
        integ = 0.0
        se = float(s_e[idx])
        for gx, gw in zip(GL16_X, GL16_W):
            z = half * (float(gx) + 1.0)
            integ += float(gw) * fast_clr.eval(se * math.exp(-z), mode)
        psi -= float(a_e[idx]) * half * integ
    return psi


def solve_clr_edges_convex_dual(
    n_sites: int,
    vd_arr: np.ndarray,
    va_arr: np.ndarray,
    raw_edges: List[Tuple[int, int, float, float, float, bool, float]],
    fast_clr: sb2.FastExactCLR,
    mode: str,
    pair_filter: str = "comp",
    max_sweeps: int = 160,
    trace_psi: Optional[List[float]] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    n_e = len(raw_edges)
    if n_e == 0:
        return np.zeros(0), np.zeros(n_sites), np.zeros(n_sites), 0.0
    cap_tot = np.maximum(vd_arr + va_arr, 1.0)
    h = np.empty(n_e, dtype=np.float64)
    a_e = np.empty(n_e, dtype=np.float64)
    s_e = np.empty(n_e, dtype=np.float64)
    u_node = np.empty(n_e, dtype=np.int32)
    v_node = np.empty(n_e, dtype=np.int32)
    for idx, (di, ai, s_p, s_st, g_ab, _, _) in enumerate(raw_edges):
        u_node[idx] = di
        v_node[idx] = ai
        a_e[idx] = s_p * g_ab
        s_e[idx] = s_st
        h[idx] = a_e[idx] * fast_clr.eval(s_st, mode)

    fp_res = 0.0
    if pair_filter == "pure_same":
        ld_t = np.zeros(n_sites, dtype=np.float64)
        for idx in range(n_e):
            ld_t[u_node[idx]] += h[idx]
            ld_t[v_node[idx]] += h[idx]
        if np.any(ld_t > cap_tot + 1e-12):
            n_roles = n_sites
            v_role = cap_tot
            inc: List[List[Tuple[int, int]]] = [[] for _ in range(n_roles)]
            edge_roles = []
            for idx in range(n_e):
                ra, rb = int(u_node[idx]), int(v_node[idx])
                inc[ra].append((idx, rb))
                inc[rb].append((idx, ra))
                edge_roles.append((ra, rb))
            active_roles = [r for r in range(n_roles) if v_role[r] > 0.0 and len(inc[r]) > 0]
            u = _solve_dual_coordinates(n_roles, v_role, inc, active_roles, a_e, s_e, fast_clr, mode, max_sweeps, edge_roles if trace_psi is not None else None, trace_psi)
            for idx in range(n_e):
                ra, rb = int(u_node[idx]), int(v_node[idx])
                h[idx] = a_e[idx] * fast_clr.eval(s_e[idx] * math.exp(-(u[ra] + u[rb])), mode)
            ld_t.fill(0.0)
            for idx in range(n_e):
                ld_t[u_node[idx]] += h[idx]
                ld_t[v_node[idx]] += h[idx]
            phi = np.where(ld_t > cap_tot, cap_tot / np.maximum(ld_t, 1e-12), 1.0)
            max_df = 0.0
            for idx in range(n_e):
                hn = a_e[idx] * fast_clr.eval(s_e[idx] * math.sqrt(phi[u_node[idx]] * phi[v_node[idx]]), mode)
                df = abs(hn - h[idx])
                if df > max_df:
                    max_df = df
            fp_res = max_df
            for idx in range(n_e):
                ra, rb = int(u_node[idx]), int(v_node[idx])
                sc = 1.0
                if ld_t[ra] > cap_tot[ra] and ld_t[ra] > 1e-12:
                    sc = min(sc, cap_tot[ra] / ld_t[ra])
                if ld_t[rb] > cap_tot[rb] and ld_t[rb] > 1e-12:
                    sc = min(sc, cap_tot[rb] / ld_t[rb])
                h[idx] *= sc
            ld_t.fill(0.0)
            for idx in range(n_e):
                ld_t[u_node[idx]] += h[idx]
                ld_t[v_node[idx]] += h[idx]
        load_tot = np.minimum(ld_t, cap_tot)
        I_val = np.minimum(1.0, load_tot / cap_tot)
        exch = np.zeros(n_sites, dtype=np.float64)
        for idx in range(n_e):
            exch[u_node[idx]] += 0.5 * h[idx]
            exch[v_node[idx]] += 0.5 * h[idx]
        return h, I_val, exch, float(fp_res)

    ld_d = np.zeros(n_sites, dtype=np.float64)
    ld_a = np.zeros(n_sites, dtype=np.float64)
    for idx in range(n_e):
        ld_d[u_node[idx]] += h[idx]
        ld_a[v_node[idx]] += h[idx]
    if np.any((vd_arr > 0) & (ld_d > vd_arr + 1e-12)) or np.any((va_arr > 0) & (ld_a > va_arr + 1e-12)):
        n_roles = 2 * n_sites
        v_role = np.concatenate([vd_arr, va_arr])
        inc_c: List[List[Tuple[int, int]]] = [[] for _ in range(n_roles)]
        edge_roles = []
        for idx in range(n_e):
            rd = int(u_node[idx])
            ra = n_sites + int(v_node[idx])
            inc_c[rd].append((idx, ra))
            inc_c[ra].append((idx, rd))
            edge_roles.append((rd, ra))
        active_roles = [r for r in range(n_roles) if v_role[r] > 0.0 and len(inc_c[r]) > 0]
        u = _solve_dual_coordinates(n_roles, v_role, inc_c, active_roles, a_e, s_e, fast_clr, mode, max_sweeps, edge_roles if trace_psi is not None else None, trace_psi)
        for idx in range(n_e):
            rd = int(u_node[idx])
            ra = n_sites + int(v_node[idx])
            h[idx] = a_e[idx] * fast_clr.eval(s_e[idx] * math.exp(-(u[rd] + u[ra])), mode)
        ld_d.fill(0.0)
        ld_a.fill(0.0)
        for idx in range(n_e):
            ld_d[u_node[idx]] += h[idx]
            ld_a[v_node[idx]] += h[idx]
        phi_d = np.where((vd_arr > 0) & (ld_d > vd_arr), vd_arr / np.maximum(ld_d, 1e-12), 1.0)
        phi_a = np.where((va_arr > 0) & (ld_a > va_arr), va_arr / np.maximum(ld_a, 1e-12), 1.0)
        max_df = 0.0
        for idx in range(n_e):
            hn = a_e[idx] * fast_clr.eval(s_e[idx] * math.sqrt(phi_d[u_node[idx]] * phi_a[v_node[idx]]), mode)
            df = abs(hn - h[idx])
            if df > max_df:
                max_df = df
        fp_res = max_df
        for idx in range(n_e):
            di, ai = int(u_node[idx]), int(v_node[idx])
            sc = 1.0
            if ld_d[di] > vd_arr[di] and ld_d[di] > 1e-12:
                sc = min(sc, vd_arr[di] / ld_d[di])
            if ld_a[ai] > va_arr[ai] and ld_a[ai] > 1e-12:
                sc = min(sc, va_arr[ai] / ld_a[ai])
            h[idx] *= sc
        ld_d.fill(0.0)
        ld_a.fill(0.0)
        for idx in range(n_e):
            ld_d[u_node[idx]] += h[idx]
            ld_a[v_node[idx]] += h[idx]
    load_tot = np.minimum(ld_d, vd_arr) + np.minimum(ld_a, va_arr)
    I_val = np.minimum(1.0, load_tot / cap_tot)
    exch = np.zeros(n_sites, dtype=np.float64)
    for idx in range(n_e):
        exch[u_node[idx]] += 0.5 * h[idx]
        exch[v_node[idx]] += 0.5 * h[idx]
    return h, I_val, exch, float(fp_res)


def _solve_dual_coordinates(
    n_roles: int,
    v_role: np.ndarray,
    inc: List[List[Tuple[int, int]]],
    active_roles: List[int],
    a_e: np.ndarray,
    s_e: np.ndarray,
    fast_clr: sb2.FastExactCLR,
    mode: str,
    max_sweeps: int,
    edge_roles: Optional[List[Tuple[int, int]]] = None,
    trace_psi: Optional[List[float]] = None,
) -> np.ndarray:
    u = np.zeros(n_roles, dtype=np.float64)
    if trace_psi is not None and edge_roles is not None:
        trace_psi.append(eval_crowding_dual_psi(u, v_role, edge_roles, a_e, s_e, fast_clr, mode))
    for _ in range(max_sweeps):
        max_du = 0.0
        for r in active_roles:
            vr = float(v_role[r])
            l0 = 0.0
            for ei, ro in inc[r]:
                l0 += a_e[ei] * fast_clr.eval(s_e[ei] * math.exp(-u[ro]), mode)
            if l0 <= vr:
                new_u = 0.0
            else:
                lo = 0.0
                hi = 0.5 * math.log(l0 / vr)
                f_lo = vr - l0
                eh = math.exp(-hi)
                l_hi = 0.0
                for ei, ro in inc[r]:
                    l_hi += a_e[ei] * fast_clr.eval(s_e[ei] * eh * math.exp(-u[ro]), mode)
                f_hi = vr * math.exp(2.0 * hi) - l_hi
                if abs(f_hi) < 1e-15:
                    new_u = hi
                else:
                    for _it in range(56):
                        if hi - lo < 1e-15:
                            break
                        if f_hi > f_lo + 1e-15:
                            mid = lo - f_lo * (hi - lo) / (f_hi - f_lo)
                            if not (lo + 0.1 * (hi - lo) <= mid <= hi - 0.1 * (hi - lo)):
                                mid = 0.5 * (lo + hi)
                        else:
                            mid = 0.5 * (lo + hi)
                        em = math.exp(-mid)
                        lm = 0.0
                        for ei, ro in inc[r]:
                            lm += a_e[ei] * fast_clr.eval(s_e[ei] * em * math.exp(-u[ro]), mode)
                        fm = vr * math.exp(2.0 * mid) - lm
                        if abs(fm) < 1e-15:
                            lo = hi = mid
                            break
                        if fm < 0.0:
                            lo, f_lo = mid, fm
                        else:
                            hi, f_hi = mid, fm
                    new_u = 0.5 * (lo + hi)
            du = abs(new_u - u[r])
            if du > max_du:
                max_du = du
            u[r] = new_u
        if trace_psi is not None and edge_roles is not None:
            trace_psi.append(eval_crowding_dual_psi(u, v_role, edge_roles, a_e, s_e, fast_clr, mode))
        if max_du < 1e-14:
            break
    return u


def solve_full_protein_clr_convex_dual(
    sites: List[Dict[str, Any]],
    cfg: Dict[str, Any],
    fast_clr: sb2.FastExactCLR,
    mode: str = "living",
    pair_filter: str = "comp",
) -> Tuple[List[Tuple[int, int, float, bool, float]], np.ndarray, np.ndarray, float]:
    rv_el, r_xh, r_w = cfg["rv_el"], cfg["r_xh"], cfg["r_w"]
    r_b, c_b = cfg["r_b"], cfg["c_b"]
    two_rw = 2.0 * r_w
    s_crit = 4.0 / (r_b * c_b)
    u_crit = math.acos(max(-1.0, min(1.0, 2.0 * s_crit - 1.0))) / math.pi
    d_pair_max = 2.0 * max(rv_el.values()) + two_rw * u_crit + 1e-6
    d2_pair_max = d_pair_max * d_pair_max

    n_s = len(sites)
    if n_s == 0:
        return [], np.zeros(0), np.zeros(0), 0.0
    xyz = np.asarray([s["xyz"] for s in sites], dtype=np.float64)
    vd = np.array([float(s["vd"]) for s in sites], dtype=np.float64)
    va = np.array([float(s["va"]) for s in sites], dtype=np.float64)
    raw_edges: List[Tuple[int, int, float, float, float, bool, float]] = []
    for a in range(n_s):
        sa = sites[a]
        d2 = np.sum((xyz[a + 1:] - xyz[a]) ** 2, axis=-1)
        for off_b in np.flatnonzero(d2 < d2_pair_max):
            b = a + 1 + int(off_b)
            pe = sb2._build_canonical_pair_edge(sa, sites[b], rv_el, r_xh, two_rw, u_crit, s_crit, pair_filter)
            if pe is None or pe[2] is None:
                continue
            a_is_d, s_p, s_st, g_ab, is_sb, d = pe[2]
            di, ai = (a, b) if a_is_d else (b, a)
            raw_edges.append((di, ai, s_p, s_st, g_ab, is_sb, d))
    h, I_val, _, fp_res = solve_clr_edges_convex_dual(n_s, vd, va, raw_edges, fast_clr, mode, pair_filter=pair_filter)
    edges_out = [
        (raw_edges[i][0], raw_edges[i][1], float(h[i]), bool(raw_edges[i][5]), float(raw_edges[i][6]))
        for i in range(len(raw_edges))
    ]
    load_out = np.zeros(n_s, dtype=np.float64)
    for di, ai, hv, _, _ in edges_out:
        load_out[di] += hv
        load_out[ai] += hv
    return edges_out, I_val, load_out, float(fp_res)


# =============================================================================
# Stage B.3 Global Energy Evaluator & Exact Local-Global-Consistent Packer
# =============================================================================

def eval_stageB3_global_energy(
    seq_names: Sequence[str],
    bb_arr: np.ndarray,
    cur_rp: Sequence[Tuple[float, ...]],
    cur_sc: Sequence[np.ndarray],
    cur_pol: Sequence[Dict[int, Dict[str, Any]]],
    cfg: Dict[str, Any],
    tables_mode: Dict[str, Any],
    bb_el_mode: Dict[str, float],
    ss_params: Dict[str, float],
    fast_clr: sb2.FastExactCLR,
    opts: Dict[str, Any],
) -> float:
    """Whole-protein Stage B.3 energy E_B3 using matched-hybrid SASA & untruncated convex-dual CLR.
    Used in off-panel regression tests to certify exact local-vs-global energy consistency (< 1e-10)."""
    n = len(seq_names)
    mode = str(opts.get("mode", "living"))
    pair_filter = str(opts.get("pair_filter", "comp"))
    lin_nonpol = bool(opts.get("lin_nonpol", True))
    two_df_release = float(opts.get("two_df_release", 0.0))
    use_coulomb = bool(opts.get("use_coulomb", True))
    use_bb_relief = bool(opts.get("use_bb_relief", True))
    use_ss_switch = bool(opts.get("use_ss_switch", True))
    use_tor = bool(opts.get("use_tor", True))

    rv_el, r_xh, r_w = cfg["rv_el"], cfg["r_xh"], cfg["r_w"]
    r_b, c_b, kappa, k_pauli = cfg["r_b"], cfg["c_b"], cfg["kappa"], cfg["k_pauli"]
    eps_int = 0.5 * (cfg["eps_w"] + cfg["eps_o"])
    rv_probe = {s: rv_el[s] + r_w for s in ("N", "C", "O", "S")}
    two_rw = 2.0 * r_w
    s_crit = 4.0 / (r_b * c_b)
    u_crit = math.acos(max(-1.0, min(1.0, 2.0 * s_crit - 1.0))) / math.pi
    d_pair_max = 2.0 * max(rv_el.values()) + two_rw * u_crit + 1e-6

    chi_barriers = {k: float(v["barrier_kcal"]) for k, v in cfg["b4_a"]["chi_torsions"].items()}
    r_ss_eq = float(ss_params["r_ss_eq_ang"])
    d_ss_morse = float(ss_params["d_ss_morse_kcal"])
    a_ss_morse = float(ss_params["a_ss_morse_ang_inv"])

    ss_pairs_list = detect_disulfides_mutual_nearest(seq_names, bb_arr)
    css_set = {idx for i, j, _ in ss_pairs_list for idx in (i, j)}
    ss_pair_set = {(min(i, j), max(i, j)) for i, j, _ in ss_pairs_list} if use_ss_switch else set()

    sig_np, sig_el = tables_mode["sigma_np"], tables_mode["sigma_el"]
    bb_r = np.array([rv_el["N"], rv_el["C"], rv_el["C"], rv_el["O"]], dtype=np.float64)
    bb_rp = np.array([rv_probe["N"], rv_probe["C"], rv_probe["C"], rv_probe["O"]], dtype=np.float64)
    bb_flat_xyz = bb_arr.reshape(-1, 3)
    bb_flat_rad = np.tile(bb_r, n)
    bb_flat_rp = np.tile(bb_rp, n)
    res_U = [sb2.U162 @ sb2.res_intrinsic_frame(bb_arr[i]) for i in range(n)]

    bb_polar: Dict[int, Dict[str, Any]] = {}
    all_sites: List[Dict[str, Any]] = []
    bb_sidx_to_fidx: Dict[int, int] = {}
    for i, aa in enumerate(seq_names):
        if aa != "PRO":
            pt_n = bb_arr[i, 0]
            u_nh = sb1._unit(-(sb1._unit(bb_arr[i - 1, 2] - pt_n) + sb1._unit(bb_arr[i, 1] - pt_n))) if i > 0 else sb1._unit(pt_n - bb_arr[i, 1])
            st = {"res": i, "sc_k": -1, "el": "N", "xyz": pt_n, "u": u_nh, "mu0": 1.0 if i > 0 else 1.0 / 3.0, "vd": 1 if i > 0 else 3, "va": 0, "pos": (i == 0), "neg": False}
            bb_polar[4 * i] = st
            bb_sidx_to_fidx[len(all_sites)] = 4 * i
            all_sites.append(st)
        pt_o = bb_arr[i, 3]
        st = {"res": i, "sc_k": -2, "el": "O", "xyz": pt_o, "u": sb1._unit(pt_o - bb_arr[i, 2]), "mu0": 0.5, "vd": 0, "va": 2, "pos": False, "neg": (i == n - 1)}
        bb_polar[4 * i + 3] = st
        bb_sidx_to_fidx[len(all_sites)] = 4 * i + 3
        all_sites.append(st)

    sc_smap: Dict[Tuple[int, int], int] = {}
    for i in range(n):
        for k in sorted(cur_pol[i].keys()):
            sc_smap[(i, k)] = len(all_sites)
            all_sites.append(cur_pol[i][k])

    edges, Iv, _, _ = solve_full_protein_clr_convex_dual(all_sites, cfg, fast_clr, mode=mode, pair_filter=pair_filter)
    e_tot = -two_df_release * sum(hv for _, _, hv, _, _ in edges)

    # Torsion + intra-SC clash + SC-BB clash
    res_rad, res_rp, res_names = [], [], []
    for i, aa in enumerate(seq_names):
        anames = list(sb2.SC_ATOM_NAMES[aa])
        atoms0 = sda.build_sidechain_heavy_atoms(aa, bb_arr[i, 0], bb_arr[i, 1], bb_arr[i, 2], sda.CANONICAL_ROTAMERS[aa][0])
        els = [el for el, _ in atoms0]
        res_rad.append(np.array([rv_el[el] for el in els], dtype=np.float64))
        res_rp.append(np.array([rv_probe[el] for el in els], dtype=np.float64))
        res_names.append(anames)

    for i, aa in enumerate(seq_names):
        if use_tor and aa in SP3_TORSION_BONDS:
            e_tot += sum(0.5 * chi_barriers[bk] * (1.0 + math.cos(3.0 * math.radians(cur_rp[i][ci]))) for ci, bk in SP3_TORSION_BONDS[aa] if ci < len(cur_rp[i]))
        sc_i = cur_sc[i]
        if len(sc_i) == 0:
            continue
        ri = res_rad[i]
        sc_bb_mask, sc_sc_mask = sda.INTRA_CLASH_MASKS[aa]
        if np.any(sc_sc_mask):
            d_in = np.sqrt(np.sum((sc_i[:, None, :] - sc_i[None, :, :]) ** 2, axis=-1))
            e_tot += k_pauli * float(np.sum(np.where(sc_sc_mask, np.maximum(0.0, 1.0 - d_in / (ri[:, None] + ri[None, :])), 0.0) ** 4))
        # SC-BB clash against ALL bb atoms
        d_bb = np.sqrt(np.sum((sc_i[:, None, :] - bb_flat_xyz[None, :, :]) ** 2, axis=-1))
        mask_bb = np.ones((len(sc_i), 4 * n), dtype=bool)
        mask_bb[:, 4 * i:4 * i + 4] = sc_bb_mask
        if aa == "PRO" and i > 0:
            mask_bb[2, 4 * (i - 1) + 2] = False
        cut_bb = ri[:, None] + bb_flat_rad[None, :]
        for k, pa in cur_pol[i].items():
            for fj in np.where(d_bb[k] < d_pair_max)[0]:
                pb = bb_polar.get(int(fj))
                if pb is None:
                    continue
                pe = sb2._build_canonical_pair_edge(pa, pb, rv_el, r_xh, two_rw, u_crit, s_crit, "comp")
                if pe is not None:
                    cut_bb[k, int(fj)] = pe[1]
        e_tot += k_pauli * float(np.sum(np.where(mask_bb, np.maximum(0.0, 1.0 - d_bb / cut_bb), 0.0) ** 4))

    # SC-SC clash + SS Morse + Coulomb over all pairs i < j
    for i in range(n):
        if len(cur_sc[i]) == 0:
            continue
        for j in range(i + 1, n):
            if len(cur_sc[j]) == 0:
                continue
            d_sc = np.sqrt(np.sum((cur_sc[i][:, None, :] - cur_sc[j][None, :, :]) ** 2, axis=-1))
            cut_sc = res_rad[i][:, None] + res_rad[j][None, :]
            mask_sc = np.ones_like(d_sc, dtype=bool)
            if (i, j) in ss_pair_set:
                mask_sc[1, 1] = False
                d_ss = float(d_sc[1, 1])
                e_tot += d_ss_morse * ((1.0 - math.exp(-a_ss_morse * (d_ss - r_ss_eq))) ** 2 - 1.0)
            if use_coulomb and cur_pol[i] and cur_pol[j] and abs(i - j) >= 2:
                for ka, pa in cur_pol[i].items():
                    qa = pa["q"]
                    if qa == 0.0:
                        continue
                    for kb, pb in cur_pol[j].items():
                        qb = pb["q"]
                        if qb == 0.0:
                            continue
                        dij = float(d_sc[ka, kb])
                        if dij < 10.0:
                            e_tot += COULOMB_KCAL_A * qa * qb / (eps_int * max(dij, 2.2))
            if cur_pol[i] and cur_pol[j] and abs(i - j) >= 2:
                for ka, pa in cur_pol[i].items():
                    for kb, pb in cur_pol[j].items():
                        if d_sc[ka, kb] < d_pair_max:
                            pe = sb2._build_canonical_pair_edge(pa, pb, rv_el, r_xh, two_rw, u_crit, s_crit, "comp")
                            if pe is not None:
                                cut_sc[ka, kb] = pe[1]
            e_tot += k_pauli * float(np.sum(np.where(mask_sc, np.maximum(0.0, 1.0 - d_sc / cut_sc), 0.0) ** 4))

    # BB incumbent-burial desolvation
    if use_bb_relief:
        all_bb_idx = np.arange(4 * n)
        for sidx, fidx in bb_sidx_to_fidx.items():
            r = fidx // 4
            bk = fidx % 4
            loc_res = [q for q in (r - 1, r, r + 1) if 0 <= q < n]
            loc_pts = bb_arr[loc_res].reshape(-1, 3)
            loc_rad = np.tile(bb_rp, len(loc_res))
            g_loc = loc_res.index(r) * 4 + bk
            ci = bb_flat_xyz[fidx]
            Ri = float(bb_flat_rp[fidx])
            ds_l = np.linalg.norm(loc_pts - ci[None, :], axis=1)
            nb_l = np.flatnonzero((ds_l < (Ri + loc_rad)) & (np.arange(len(loc_rad)) != g_loc))
            sa_b = sb2.geodesic_sasa_atom(ci, Ri, loc_pts[nb_l], loc_rad[nb_l], res_U[r])
            ds_f = np.linalg.norm(bb_flat_xyz - ci[None, :], axis=1)
            nb_f = np.flatnonzero((ds_f < (Ri + bb_flat_rp)) & (all_bb_idx != fidx))
            fa_b = sb2.geodesic_sasa_atom(ci, Ri, bb_flat_xyz[nb_f], bb_flat_rp[nb_f], res_U[r])
            if sa_b > 1e-6:
                b0 = max(0.0, min(1.0, (sa_b - fa_b) / sa_b))
                dg_b = max(0.0, -float(bb_el_mode[bb_polar[fidx]["el"]]) * sa_b)
                e_tot += dg_b * sb1.gauss_born_f(b0 * (1.0 - float(Iv[sidx])), kappa)

    # Whole-protein SC SASA transfer
    pts_l = [bb_flat_xyz] + [cur_sc[r] for r in range(n) if len(cur_sc[r])]
    rp_l = [bb_flat_rp] + [res_rp[r] for r in range(n) if len(cur_sc[r])]
    P_all = np.vstack(pts_l)
    R_all = np.concatenate(rp_l)
    idx_all = np.arange(len(R_all))
    off = 4 * n
    for i, aa in enumerate(seq_names):
        m_i = len(cur_sc[i])
        if m_i == 0:
            continue
        eff = "CSS" if (aa == "CYS" and i in css_set) else aa
        sa_geo = sb2.geodesic_self_sasa(bb_arr[i], cur_sc[i], res_rp[i], bb_rp, res_U[i])
        for k in range(m_i):
            g = off + k
            Rk = float(res_rp[i][k])
            ck = cur_sc[i][k]
            ds = np.linalg.norm(P_all - ck[None, :], axis=1)
            nb = np.flatnonzero((ds < (Rk + R_all)) & (idx_all != g))
            sidx = sc_smap.get((i, k))
            fa_v, sa_v = sb2.matched_hybrid_sasa_pair(
                ck, Rk, P_all[nb], R_all[nb], res_U[i], float(sa_geo[k]),
                lambda _k=k, _i=i: sb2.exact_self_sasa_atom(_k, bb_arr[_i], cur_sc[_i], res_rp[_i], bb_rp),
                use_exact_buried_fallback=(sidx is not None),
            )
            if sa_v >= 1e-6:
                an = res_names[i][k]
                bur = max(0.0, sa_v - fa_v)
                ba = max(0.0, min(1.0, bur / sa_v))
                dgel = max(0.0, -float(sig_el[eff][an]) * sa_v)
                if sidx is not None:
                    e_tot += -float(sig_np[eff][an]) * bur + dgel * sb1.gauss_born_f(ba * (1.0 - float(Iv[sidx])), kappa)
                else:
                    e_tot += -float(sig_np[eff][an]) * bur + dgel * (ba if lin_nonpol else sb1.gauss_born_f(ba, kappa))
        off += m_i
    return float(e_tot)


def pack_stageB3_sidechains(
    seq_names: Sequence[str],
    aa_codes: np.ndarray,
    bb_arr: np.ndarray,
    cfg: Dict[str, Any],
    tables_mode: Dict[str, Any],
    bb_el_mode: Dict[str, float],
    ss_params: Dict[str, float],
    fast_clr: sb2.FastExactCLR,
    opts: Dict[str, Any],
    return_state: bool = False,
    audit_residues: Optional[Dict[int, List[Dict[str, Any]]]] = None,
) -> Any:
    """Strictly monotone, SE(3)-invariant Stage B.3 continuous-chi Gauss-Seidel packer with
    untruncated full-protein polar component traversal and exact local-vs-global energy consistency."""
    n = len(seq_names)
    mode = str(opts.get("mode", "living"))
    pair_filter = str(opts.get("pair_filter", "comp"))
    lin_nonpol = bool(opts.get("lin_nonpol", True))
    two_df_release = float(opts.get("two_df_release", 0.0))
    use_coulomb = bool(opts.get("use_coulomb", True))
    use_bb_relief = bool(opts.get("use_bb_relief", True))
    use_ss_switch = bool(opts.get("use_ss_switch", True))
    use_tor = bool(opts.get("use_tor", True))
    n_passes = int(opts.get("n_passes", 2))

    rv_el, r_xh, r_w = cfg["rv_el"], cfg["r_xh"], cfg["r_w"]
    r_b, c_b, kappa, k_pauli = cfg["r_b"], cfg["c_b"], cfg["kappa"], cfg["k_pauli"]
    eps_int = 0.5 * (cfg["eps_w"] + cfg["eps_o"])
    rv_probe = {s: rv_el[s] + r_w for s in ("N", "C", "O", "S")}
    max_rp = max(rv_probe.values())

    two_rw = 2.0 * r_w
    s_crit = 4.0 / (r_b * c_b)
    u_crit = math.acos(max(-1.0, min(1.0, 2.0 * s_crit - 1.0))) / math.pi
    d_pair_max = 2.0 * max(rv_el.values()) + two_rw * u_crit + 1e-6
    d2_pair_max = d_pair_max * d_pair_max

    chi_barriers = {k: float(v["barrier_kcal"]) for k, v in cfg["b4_a"]["chi_torsions"].items()}
    r_ss_eq = float(ss_params["r_ss_eq_ang"])
    d_ss_morse = float(ss_params["d_ss_morse_kcal"])
    a_ss_morse = float(ss_params["a_ss_morse_ang_inv"])

    # Always use identical mutual-nearest CSS membership; use_ss_switch toggles ONLY Morse/Pauli channel switch!
    ss_pairs_list = detect_disulfides_mutual_nearest(seq_names, bb_arr)
    css_set = {idx for i, j, _ in ss_pairs_list for idx in (i, j)}
    ss_partner: Dict[int, int] = {}
    if use_ss_switch:
        for i, j, _ in ss_pairs_list:
            ss_partner[i] = j
            ss_partner[j] = i

    sig_np = tables_mode["sigma_np"]
    sig_el = tables_mode["sigma_el"]
    bb_r = np.array([rv_el["N"], rv_el["C"], rv_el["C"], rv_el["O"]], dtype=np.float64)
    bb_rp = np.array([rv_probe["N"], rv_probe["C"], rv_probe["C"], rv_probe["O"]], dtype=np.float64)
    bb_flat_xyz = bb_arr.reshape(-1, 3)
    bb_flat_rad = np.tile(bb_r, n)
    bb_flat_rp = np.tile(bb_rp, n)
    res_U = [sb2.U162 @ sb2.res_intrinsic_frame(bb_arr[i]) for i in range(n)]

    bb_polar: Dict[int, Dict[str, Any]] = {}
    bb_polar_list: List[Dict[str, Any]] = []
    bb_sidx_to_fidx: Dict[int, int] = {}
    for i, aa in enumerate(seq_names):
        if aa != "PRO":
            pt_n = bb_arr[i, 0]
            u_nh = sb1._unit(-(sb1._unit(bb_arr[i - 1, 2] - pt_n) + sb1._unit(bb_arr[i, 1] - pt_n))) if i > 0 else sb1._unit(pt_n - bb_arr[i, 1])
            st = {"res": i, "sc_k": -1, "el": "N", "xyz": pt_n, "u": u_nh, "mu0": 1.0 if i > 0 else 1.0 / 3.0, "vd": 1 if i > 0 else 3, "va": 0, "pos": (i == 0), "neg": False}
            bb_polar[4 * i] = st
            bb_sidx_to_fidx[len(bb_polar_list)] = 4 * i
            bb_polar_list.append(st)
        pt_o = bb_arr[i, 3]
        st = {"res": i, "sc_k": -2, "el": "O", "xyz": pt_o, "u": sb1._unit(pt_o - bb_arr[i, 2]), "mu0": 0.5, "vd": 0, "va": 2, "pos": False, "neg": (i == n - 1)}
        bb_polar[4 * i + 3] = st
        bb_sidx_to_fidx[len(bb_polar_list)] = 4 * i + 3
        bb_polar_list.append(st)
    n_bb_pol = len(bb_polar_list)

    bb_b0: Dict[int, float] = {}
    bb_dg_el: Dict[int, float] = {}
    if use_bb_relief:
        all_bb_idx = np.arange(4 * n)
        for i in range(n):
            loc_res = [r for r in (i - 1, i, i + 1) if 0 <= r < n]
            loc_pts = bb_arr[loc_res].reshape(-1, 3)
            loc_rad = np.tile(bb_rp, len(loc_res))
            my_off = loc_res.index(i) * 4
            for bk, fidx in ((0, 4 * i), (3, 4 * i + 3)):
                if fidx not in bb_polar:
                    continue
                ci = bb_flat_xyz[fidx]
                Ri = float(bb_flat_rp[fidx])
                g_loc = my_off + bk
                ds_l = np.linalg.norm(loc_pts - ci[None, :], axis=1)
                nb_l = np.flatnonzero((ds_l < (Ri + loc_rad)) & (np.arange(len(loc_rad)) != g_loc))
                sa_b = sb2.geodesic_sasa_atom(ci, Ri, loc_pts[nb_l], loc_rad[nb_l], res_U[i])
                ds_f = np.linalg.norm(bb_flat_xyz - ci[None, :], axis=1)
                nb_f = np.flatnonzero((ds_f < (Ri + bb_flat_rp)) & (all_bb_idx != fidx))
                fa_b = sb2.geodesic_sasa_atom(ci, Ri, bb_flat_xyz[nb_f], bb_flat_rp[nb_f], res_U[i])
                bb_b0[fidx] = max(0.0, min(1.0, (sa_b - fa_b) / max(sa_b, 1e-6))) if sa_b > 1e-6 else 0.0
                bb_dg_el[fidx] = max(0.0, -float(bb_el_mode[bb_polar[fidx]["el"]]) * sa_b) if sa_b > 1e-6 else 0.0

    # Separate conservative steric neighborhood (22 A CA >= 2*7.3 + 6.9 = 21.5 A),
    # exact SASA occluder-of-affected-atom neighborhood (29 A CA > 2*7.3 + 2*6.5 = 27.6 A),
    # and long-range charged-site Coulomb neighborhood (30 A CA >= 2*7.3 + 10.0 = 24.6 A)!
    ca = bb_arr[:, 1, :]
    d2_ca = np.sum((ca[:, None, :] - ca[None, :, :]) ** 2, axis=-1)
    nbrs = [[j for j in range(n) if j != i and d2_ca[i, j] <= 484.0] for i in range(n)]
    sasa_nbrs = [[j for j in range(n) if j != i and d2_ca[i, j] <= 841.0] for i in range(n)]
    charged_res_set = {r for r, aa in enumerate(seq_names) if aa in ("ASP", "GLU", "LYS", "ARG")}
    coul_nbrs = [
        [j for j in range(n) if j in charged_res_set and abs(i - j) >= 2 and d2_ca[i, j] <= 900.0]
        if i in charged_res_set else []
        for i in range(n)
    ]

    def _tor(aa: str, rp: Tuple[float, ...]) -> float:
        if not use_tor:
            return 0.0
        bonds = SP3_TORSION_BONDS.get(aa)
        if not bonds:
            return 0.0
        return sum(0.5 * chi_barriers[bk] * (1.0 + math.cos(3.0 * math.radians(rp[ci]))) for ci, bk in bonds if ci < len(rp))

    def _build_one(i: int, rp: Tuple[float, ...]):
        aa = seq_names[i]
        eff = "CSS" if (aa == "CYS" and i in css_set) else aa
        anames = list(sb2.SC_ATOM_NAMES[aa])
        atoms = sda.build_sidechain_heavy_atoms(aa, bb_arr[i, 0], bb_arr[i, 1], bb_arr[i, 2], rp)
        els = [el for el, _ in atoms]
        arr = np.asarray([p for _, p in atoms], dtype=np.float64) if atoms else np.zeros((0, 3))
        amap = {anames[k]: arr[k] for k in range(len(anames))}
        pol_i: Dict[int, Dict[str, Any]] = {}
        for k, an in enumerate(anames):
            meta = sb2.SC_POLAR_META.get((eff, an))
            if meta is None:
                continue
            vd, va, mu0, pspec, is_pos, is_neg = meta
            u_sc = sb1._unit(arr[k] - amap[pspec[0]]) if len(pspec) == 1 else sb1._unit(-(sb1._unit(amap[pspec[0]] - arr[k]) + sb1._unit(amap[pspec[1]] - arr[k])))
            pol_i[k] = {
                "res": i, "sc_k": k, "el": els[k], "xyz": arr[k], "u": u_sc,
                "mu0": mu0, "vd": vd, "va": va, "pos": is_pos, "neg": is_neg,
                "q": site_formal_charge(eff, an),
            }
        return arr, pol_i

    res_rad, res_rp, res_el, res_names, res_snp, res_sel = [], [], [], [], [], []
    bb_ctx = []
    for i, aa in enumerate(seq_names):
        eff = "CSS" if (aa == "CYS" and i in css_set) else aa
        anames = list(sb2.SC_ATOM_NAMES[aa])
        atoms0 = sda.build_sidechain_heavy_atoms(aa, bb_arr[i, 0], bb_arr[i, 1], bb_arr[i, 2], sda.CANONICAL_ROTAMERS[aa][0])
        els = [el for el, _ in atoms0]
        ri = np.array([rv_el[el] for el in els], dtype=np.float64)
        rpi = np.array([rv_probe[el] for el in els], dtype=np.float64)
        res_rad.append(ri)
        res_rp.append(rpi)
        res_el.append(els)
        res_names.append(anames)
        res_snp.append(np.array([float(sig_np[eff][an]) for an in anames], dtype=np.float64) if anames else np.zeros(0))
        res_sel.append(np.array([float(sig_el[eff][an]) for an in anames], dtype=np.float64) if anames else np.zeros(0))
        sc_bb_mask, sc_sc_mask = sda.INTRA_CLASH_MASKS[aa]
        nb_res = [i] + [j for j in nbrs[i] if d2_ca[i, j] <= 324.0]
        bb_idx_loc = np.array([4 * r + kk for r in nb_res for kk in range(4)], dtype=np.int32)
        bb_xyz_loc = bb_flat_xyz[bb_idx_loc]
        bb_rad_loc = bb_flat_rad[bb_idx_loc]
        m_i = len(els)
        if m_i == 0:
            bb_ctx.append(None)
        else:
            mask_loc = np.ones((m_i, len(bb_idx_loc)), dtype=bool)
            mask_loc[:, 0:4] = sc_bb_mask
            if aa == "PRO" and i > 0:
                pos_prev_c = np.where(bb_idx_loc == 4 * (i - 1) + 2)[0]
                if len(pos_prev_c):
                    mask_loc[2, pos_prev_c[0]] = False
            cut_base = ri[:, None] + bb_rad_loc[None, :]
            bb_ctx.append((bb_idx_loc, bb_xyz_loc, mask_loc, cut_base, sc_sc_mask))

    def _nb_of(i, sc_i, pol_i, cur_sc, cur_pol, nbs_ne) -> float:
        if len(sc_i) == 0:
            return 0.0
        bb_idx_loc, bb_xyz_loc, mask_loc, cut_base, sc_sc_mask = bb_ctx[i]
        ri = res_rad[i]
        d_bb = np.sqrt(np.sum((sc_i[:, None, :] - bb_xyz_loc[None, :, :]) ** 2, axis=-1))
        cut_bb = cut_base.copy() if pol_i else cut_base
        if pol_i:
            for k, pa in pol_i.items():
                for loc_j in np.where(d_bb[k] < d_pair_max)[0]:
                    pb = bb_polar.get(int(bb_idx_loc[loc_j]))
                    if pb is None:
                        continue
                    pe = sb2._build_canonical_pair_edge(pa, pb, rv_el, r_xh, two_rw, u_crit, s_crit, "comp")
                    if pe is not None:
                        cut_bb[k, loc_j] = pe[1]
        e_nb = k_pauli * float(np.sum(np.where(mask_loc, np.maximum(0.0, 1.0 - d_bb / cut_bb), 0.0) ** 4))
        if np.any(sc_sc_mask):
            d_in = np.sqrt(np.sum((sc_i[:, None, :] - sc_i[None, :, :]) ** 2, axis=-1))
            e_nb += k_pauli * float(np.sum(np.where(sc_sc_mask, np.maximum(0.0, 1.0 - d_in / (ri[:, None] + ri[None, :])), 0.0) ** 4))
        my_ss_j = ss_partner.get(i, -1) if use_ss_switch else -1
        for j in nbs_ne:
            sc_j = cur_sc[j]
            pol_j = cur_pol[j]
            d_sc = np.sqrt(np.sum((sc_i[:, None, :] - sc_j[None, :, :]) ** 2, axis=-1))
            cut_sc = ri[:, None] + res_rad[j][None, :]
            mask_sc = np.ones_like(d_sc, dtype=bool)
            if j == my_ss_j:
                mask_sc[1, 1] = False
                d_ss = float(d_sc[1, 1])
                e_nb += d_ss_morse * ((1.0 - math.exp(-a_ss_morse * (d_ss - r_ss_eq))) ** 2 - 1.0)
            if pol_i and pol_j and abs(i - j) >= 2:
                cut_sc = cut_sc.copy()
                for ka, pa in pol_i.items():
                    for kb, pb in pol_j.items():
                        if d_sc[ka, kb] < d_pair_max:
                            pe = sb2._build_canonical_pair_edge(pa, pb, rv_el, r_xh, two_rw, u_crit, s_crit, "comp")
                            if pe is not None:
                                cut_sc[ka, kb] = pe[1]
            e_nb += k_pauli * float(np.sum(np.where(mask_sc, np.maximum(0.0, 1.0 - d_sc / cut_sc), 0.0) ** 4))
        # Conservative 30 A CA Coulomb neighborhood (captures extended ARG-ARG up to 24.6 A CA!)
        if use_coulomb and pol_i and coul_nbrs[i]:
            for j in coul_nbrs[i]:
                pol_j = cur_pol[j]
                if not pol_j:
                    continue
                for ka, pa in pol_i.items():
                    qa = pa["q"]
                    if qa == 0.0:
                        continue
                    pa_xyz = pa["xyz"]
                    for kb, pb in pol_j.items():
                        qb = pb["q"]
                        if qb == 0.0:
                            continue
                        dij = float(np.linalg.norm(pa_xyz - pb["xyz"]))
                        if dij < 10.0:
                            e_nb += COULOMB_KCAL_A * qa * qb / (eps_int * max(dij, 2.2))
        return e_nb

    rot_idx0, _, _ = sda.pack_allatom_sidechains(aa_codes, bb_arr, cfg["atom_arm"], n_passes=1)
    cur_rp = [sda.CANONICAL_ROTAMERS[seq_names[i]][rot_idx0[i]] for i in range(n)]
    cur_sc, cur_pol, cur_self_geo = [], [], []
    cur_self_exact: List[Optional[np.ndarray]] = [None] * n
    for i in range(n):
        arr, pol = _build_one(i, cur_rp[i])
        cur_sc.append(arr)
        cur_pol.append(pol)
        cur_self_geo.append(sb2.geodesic_self_sasa(bb_arr[i], arr, res_rp[i], bb_rp, res_U[i]))
    disc_cands = [[(rp,) + _build_one(i, rp) for rp in sda.CANONICAL_ROTAMERS[aa]] for i, aa in enumerate(seq_names)]
    max_fp = 0.0

    def _get_nbr_exact_sa(j: int, kj: int) -> float:
        if cur_self_exact[j] is None:
            cur_self_exact[j] = sb2.exact_self_sasa_all(bb_arr[j], cur_sc[j], res_rp[j], bb_rp)
        return float(cur_self_exact[j][kj])

    # Precompute exact initial burial & self-SASA for ALL SC polar sites (for exact untruncated component updates!)
    cur_sc_bur: Dict[Tuple[int, int], float] = {}
    cur_sc_sa: Dict[Tuple[int, int], float] = {}
    P_init_l = [bb_flat_xyz] + [cur_sc[r] for r in range(n) if len(cur_sc[r])]
    R_init_l = [bb_flat_rp] + [res_rp[r] for r in range(n) if len(cur_sc[r])]
    P_init = np.vstack(P_init_l)
    R_init = np.concatenate(R_init_l)
    idx_init = np.arange(len(R_init))
    off_init = 4 * n
    for r in range(n):
        m_r = len(cur_sc[r])
        if m_r == 0:
            continue
        for k in cur_pol[r]:
            g = off_init + k
            Rk = float(res_rp[r][k])
            ck = cur_sc[r][k]
            ds = np.linalg.norm(P_init - ck[None, :], axis=1)
            nb = np.flatnonzero((ds < (Rk + R_init)) & (idx_init != g))
            fa_v, sa_v = sb2.matched_hybrid_sasa_pair(
                ck, Rk, P_init[nb], R_init[nb], res_U[r], float(cur_self_geo[r][k]),
                lambda _r=r, _k=k: _get_nbr_exact_sa(_r, _k), use_exact_buried_fallback=True,
            )
            cur_sc_sa[(r, k)] = sa_v
            cur_sc_bur[(r, k)] = max(0.0, min(1.0, (sa_v - fa_v) / max(sa_v, 1e-6))) if sa_v >= 1e-6 else 0.0
        off_init += m_r

    # Build incremental UNTRUNCATED full-protein polar graph ONCE (O(1) updates when a residue moves!)
    pol_sites: List[Dict[str, Any]] = list(bb_polar_list)
    sc_pol_slot: Dict[Tuple[int, int], int] = {}
    slot_sc_key: Dict[int, Tuple[int, int]] = {}
    res_pol_slots: List[List[int]] = [[] for _ in range(n)]
    for r in range(n):
        for k in sorted(cur_pol[r].keys()):
            slot = len(pol_sites)
            sc_pol_slot[(r, k)] = slot
            slot_sc_key[slot] = (r, k)
            res_pol_slots[r].append(slot)
            pol_sites.append(cur_pol[r][k])
    n_pol_all = len(pol_sites)
    pol_xyz = np.asarray([s["xyz"] for s in pol_sites], dtype=np.float64) if n_pol_all else np.zeros((0, 3))
    vd_all = np.array([float(s["vd"]) for s in pol_sites], dtype=np.float64)
    va_all = np.array([float(s["va"]) for s in pol_sites], dtype=np.float64)
    # adj_map[a][b] = (di, ai, s_p, s_st, g_ab, is_sb, d) with a != b (stored symmetrically on both endpoints)
    adj_map: List[Dict[int, Tuple[int, int, float, float, float, bool, float]]] = [{} for _ in range(n_pol_all)]
    if n_pol_all > 1:
        for a in range(n_pol_all):
            sa = pol_sites[a]
            d2_a = np.sum((pol_xyz[a + 1:] - pol_xyz[a]) ** 2, axis=-1)
            for off_b in np.flatnonzero(d2_a < d2_pair_max):
                b = a + 1 + int(off_b)
                pe = sb2._build_canonical_pair_edge(sa, pol_sites[b], rv_el, r_xh, two_rw, u_crit, s_crit, pair_filter)
                if pe is None or pe[2] is None:
                    continue
                a_is_d, s_p, s_st, g_ab, is_sb, d = pe[2]
                di, ai = (a, b) if a_is_d else (b, a)
                et = (di, ai, s_p, s_st, g_ab, is_sb, d)
                adj_map[a][b] = et
                adj_map[b][a] = et

    for _pass in range(n_passes):
        for i in range(n):
            aa = seq_names[i]
            if len(res_rad[i]) == 0 or len(sda.CANONICAL_ROTAMERS[aa]) <= 1:
                continue
            rpi = res_rp[i]
            m_i = len(rpi)
            nbs_ne = [j for j in nbrs[i] if len(cur_sc[j]) > 0]
            cand_list = [(cur_rp[i], cur_sc[i], cur_pol[i])] + disc_cands[i]
            nb_vals = [_nb_of(i, sc_c, pol_c, cur_sc, cur_pol, nbs_ne) + _tor(aa, rp_c) for rp_c, sc_c, pol_c in cand_list]
            incumbent = (cur_rp[i], cur_sc[i], cur_pol[i], nb_vals[0])

            if aa != "PRO":
                by_c1: Dict[int, List[Tuple[float, int]]] = {}
                for idx_c, (rp_c, _, _) in enumerate(cand_list):
                    if idx_c == 0:
                        continue
                    by_c1.setdefault(int(round(rp_c[0])), []).append((nb_vals[idx_c], idx_c))
                seed_idxs = [0]
                for c1k in sorted(by_c1.keys()):
                    by_c1[c1k].sort()
                    seed_idxs.extend(idx_c for _, idx_c in by_c1[c1k][:3])
                relaxed_cands = [incumbent]
                for idx_c in seed_idxs:
                    rp_b, sc_b, pol_b = cand_list[idx_c]
                    nb_b = nb_vals[idx_c]
                    changed = False
                    if nb_b > 1.0:
                        rp_cur = list(rp_b)
                        for step_d in (18.0, 9.0):
                            for d_chi in range(len(rp_cur)):
                                best_v = rp_cur[d_chi]
                                for sgn in (-1.0, 1.0):
                                    rp_try = list(rp_cur)
                                    rp_try[d_chi] += sgn * step_d
                                    if abs(rp_try[d_chi] - rp_b[d_chi]) > 30.1:
                                        continue
                                    sc_t, pol_t = _build_one(i, tuple(rp_try))
                                    nb_t = _nb_of(i, sc_t, pol_t, cur_sc, cur_pol, nbs_ne) + _tor(aa, tuple(rp_try))
                                    if nb_t < nb_b - 1e-9:
                                        nb_b = nb_t
                                        best_v = rp_try[d_chi]
                                        sc_b = sc_t
                                        pol_b = pol_t
                                        changed = True
                                rp_cur[d_chi] = best_v
                        rp_b = tuple(rp_cur)
                    if idx_c != 0 or changed:
                        relaxed_cands.append((rp_b, sc_b, pol_b, nb_b))
            else:
                min_nb = min(nb_vals)
                relaxed_cands = [incumbent] + [
                    (cand_list[idx_c][0], cand_list[idx_c][1], cand_list[idx_c][2], nb_vals[idx_c])
                    for idx_c in range(1, len(cand_list)) if nb_vals[idx_c] <= min_nb + 60.0
                ]

            min_nb = min(x[3] for x in relaxed_cands)
            active_cands = [incumbent] + [x for x in relaxed_cands[1:] if x[3] <= min_nb + 50.0]
            all_ci = np.vstack([x[1] for x in active_cands])
            ci_ctr = np.mean(all_ci, axis=0)
            ci_rad = float(np.max(np.linalg.norm(all_ci - ci_ctr[None, :], axis=1))) + float(np.max(rpi)) + 2.5
            sasa_cut = ci_rad + 3.0 * max_rp + 0.5
            bb_keep = np.flatnonzero(np.linalg.norm(bb_flat_xyz - ci_ctr[None, :], axis=1) <= sasa_cut)
            env_pts_l = [bb_flat_xyz[bb_keep]]
            env_rp_l = [bb_flat_rp[bb_keep]]
            nbr_sc_slices = []
            cur_off = len(bb_keep)
            for j in sasa_nbrs[i]:
                sc_j = cur_sc[j]
                if len(sc_j) > 0 and float(np.min(np.linalg.norm(sc_j - ci_ctr[None, :], axis=1))) <= sasa_cut:
                    lj = len(sc_j)
                    env_pts_l.append(sc_j)
                    env_rp_l.append(res_rp[j])
                    nbr_sc_slices.append((j, cur_off, lj))
                    cur_off += lj
            P_env = np.vstack(env_pts_l)
            R_env = np.concatenate(env_rp_l)
            n_env = len(R_env)
            env_idx = np.arange(n_env)
            aff_atoms = []
            aff_pol_keys = set()
            for j, st_off, lj in nbr_sc_slices:
                for kj in range(lj):
                    gidx = st_off + kj
                    Rj = float(R_env[gidx])
                    cj = P_env[gidx]
                    if float(np.linalg.norm(cj - ci_ctr)) < ci_rad + Rj + 0.05:
                        ds = np.linalg.norm(P_env - cj[None, :], axis=1)
                        nbr_f = np.flatnonzero((ds < (Rj + R_env)) & (env_idx != gidx))
                        is_pol_j = (kj in cur_pol[j])
                        base_fa, base_sa = sb2.matched_hybrid_sasa_pair(
                            cj, Rj, P_env[nbr_f], R_env[nbr_f], res_U[j],
                            float(cur_self_geo[j][kj]),
                            lambda _j=j, _kj=kj: _get_nbr_exact_sa(_j, _kj),
                            use_exact_buried_fallback=is_pol_j,
                        )
                        aff_atoms.append((j, kj, gidx, base_fa, base_sa, nbr_f, is_pol_j))
                        if is_pol_j:
                            aff_pol_keys.add((j, kj))

            i_slots_list = res_pol_slots[i]
            i_slots_set = set(i_slots_list)
            # Lazily cached base component solutions (ONLY solves components touched by residue i or aff_pol_keys!)
            comp_base_cache: Dict[frozenset, Tuple[Dict[int, float], float]] = {}

            def _get_base_comp_iv_and_h(seed_nodes: set) -> Tuple[List[int], List[Tuple[int, int, float, float, float, bool, float]], Dict[int, float], float]:
                nonlocal max_fp
                comp_nodes = set(seed_nodes)
                queue = list(seed_nodes)
                comp_edge_keys = set()
                comp_edges: List[Tuple[int, int, float, float, float, bool, float]] = []
                while queue:
                    u = queue.pop()
                    for nb_u, et in adj_map[u].items():
                        if nb_u in i_slots_set:
                            continue
                        ek = (u, nb_u) if u < nb_u else (nb_u, u)
                        if ek not in comp_edge_keys:
                            comp_edge_keys.add(ek)
                            comp_edges.append(et)
                        if nb_u not in comp_nodes:
                            comp_nodes.add(nb_u)
                            queue.append(nb_u)
                comp_list = sorted(comp_nodes)
                ckey = frozenset(comp_list)
                cached = comp_base_cache.get(ckey)
                if cached is not None:
                    return comp_list, comp_edges, cached[0], cached[1]
                if not comp_edges:
                    iv_map = {g: 0.0 for g in comp_list}
                    comp_base_cache[ckey] = (iv_map, 0.0)
                    return comp_list, comp_edges, iv_map, 0.0
                remap_b = {g: loc for loc, g in enumerate(comp_list)}
                vd_b = vd_all[comp_list]
                va_b = va_all[comp_list]
                sub_b = [(remap_b[e[0]], remap_b[e[1]], e[2], e[3], e[4], e[5], e[6]) for e in comp_edges]
                h_b, Iv_b, _, fp_b = solve_clr_edges_convex_dual(len(comp_list), vd_b, va_b, sub_b, fast_clr, mode, pair_filter=pair_filter)
                if fp_b > max_fp:
                    max_fp = fp_b
                iv_map = {g: float(Iv_b[loc]) for g, loc in remap_b.items()}
                h_sum_b = float(np.sum(h_b))
                comp_base_cache[ckey] = (iv_map, h_sum_b)
                return comp_list, comp_edges, iv_map, h_sum_b

            # Precompute base I_val for all polar atoms in aff_atoms (excluding residue i)
            aff_base_iv: Dict[Tuple[int, int], float] = {}
            if aff_pol_keys:
                aff_seed_slots = {sc_pol_slot[jk] for jk in aff_pol_keys}
                _, _, iv_aff_map, _ = _get_base_comp_iv_and_h(aff_seed_slots)
                for jk in aff_pol_keys:
                    aff_base_iv[jk] = iv_aff_map.get(sc_pol_slot[jk], 0.0)

            def _score(sc_i, pol_i, nb_i):
                nonlocal max_fp
                e_tot = float(nb_i)
                h_sum_delta = 0.0
                touched_comp_list: List[int] = []
                base_iv_comp: Dict[int, float] = {}
                new_iv_comp: Dict[int, float] = {}
                i_iv_by_ka: Dict[int, float] = {}

                if pol_i:
                    new_edges = []
                    touched_env = set()
                    ka_sorted = sorted(pol_i.keys())
                    for p_local, ka in enumerate(ka_sorted):
                        st = pol_i[ka]
                        slot_i = i_slots_list[p_local]
                        if n_pol_all:
                            d2_i = np.sum((pol_xyz - st["xyz"]) ** 2, axis=-1)
                            for eb in np.flatnonzero(d2_i < d2_pair_max):
                                eb_i = int(eb)
                                if eb_i in i_slots_set:
                                    continue
                                pe = sb2._build_canonical_pair_edge(st, pol_sites[eb_i], rv_el, r_xh, two_rw, u_crit, s_crit, pair_filter)
                                if pe is None or pe[2] is None:
                                    continue
                                a_is_d, s_p, s_st, g_ab, is_sb, d = pe[2]
                                touched_env.add(eb_i)
                                di = slot_i if a_is_d else eb_i
                                ai = eb_i if a_is_d else slot_i
                                new_edges.append((di, ai, s_p, s_st, g_ab, is_sb, d))
                    if new_edges:
                        comp_list, comp_env_edges, base_iv_comp, old_h_sum = _get_base_comp_iv_and_h(touched_env)
                        touched_comp_list = comp_list
                        full_nodes = comp_list + i_slots_list
                        remap = {g: loc for loc, g in enumerate(full_nodes)}
                        vd_c = vd_all[full_nodes]
                        va_c = va_all[full_nodes]
                        sub_edges = [(remap[e[0]], remap[e[1]], e[2], e[3], e[4], e[5], e[6]) for e in comp_env_edges]
                        for ne in new_edges:
                            sub_edges.append((remap[ne[0]], remap[ne[1]], ne[2], ne[3], ne[4], ne[5], ne[6]))
                        h_c, Iv_c, _, fp_c = solve_clr_edges_convex_dual(len(full_nodes), vd_c, va_c, sub_edges, fast_clr, mode, pair_filter=pair_filter)
                        if fp_c > max_fp:
                            max_fp = fp_c
                        for g in comp_list:
                            new_iv_comp[g] = float(Iv_c[remap[g]])
                        for p_local, ka in enumerate(ka_sorted):
                            i_iv_by_ka[ka] = float(Iv_c[remap[i_slots_list[p_local]]])
                        h_sum_delta = float(np.sum(h_c)) - old_h_sum

                if two_df_release > 0.0:
                    e_tot -= two_df_release * h_sum_delta

                # Exact component-wide desolvation deltas for ALL BB sites AND non-aff_atoms SC polar sites!
                if touched_comp_list:
                    for g in touched_comp_list:
                        iv_new = new_iv_comp[g]
                        iv_old = base_iv_comp[g]
                        if abs(iv_new - iv_old) < 1e-15:
                            continue
                        if g < n_bb_pol:
                            if not use_bb_relief:
                                continue
                            fidx_b = bb_sidx_to_fidx[g]
                            b0 = bb_b0[fidx_b]
                            dg_b = bb_dg_el[fidx_b]
                            if b0 > 1e-6 and dg_b > 1e-12:
                                e_tot += dg_b * (
                                    sb1.gauss_born_f(b0 * (1.0 - iv_new), kappa)
                                    - sb1.gauss_born_f(b0 * (1.0 - iv_old), kappa)
                                )
                        else:
                            jk = slot_sc_key[g]
                            if jk in aff_pol_keys:
                                continue
                            j_s, kj_s = jk
                            sa_s = cur_sc_sa.get(jk, 0.0)
                            b_s = cur_sc_bur.get(jk, 0.0)
                            if sa_s >= 1e-6 and b_s > 1e-12:
                                dgel_s = max(0.0, -float(res_sel[j_s][kj_s]) * sa_s)
                                e_tot += dgel_s * (
                                    sb1.gauss_born_f(b_s * (1.0 - iv_new), kappa)
                                    - sb1.gauss_born_f(b_s * (1.0 - iv_old), kappa)
                                )

                sa_i_geo = sb2.geodesic_self_sasa(bb_arr[i], sc_i, rpi, bb_rp, res_U[i])
                P_full = np.vstack([P_env, sc_i])
                R_full = np.concatenate([R_env, rpi])
                full_idx = np.arange(n_env + m_i)
                i_pol_sasa: Dict[int, Tuple[float, float]] = {}
                for ka in range(m_i):
                    g_ka = n_env + ka
                    Ri = float(rpi[ka])
                    ci = sc_i[ka]
                    ds = np.linalg.norm(P_full - ci[None, :], axis=1)
                    nbr_f = np.flatnonzero((ds < (Ri + R_full)) & (full_idx != g_ka))
                    fa_v, sa_v = sb2.matched_hybrid_sasa_pair(
                        ci, Ri, P_full[nbr_f], R_full[nbr_f], res_U[i],
                        float(sa_i_geo[ka]),
                        lambda _ka=ka: sb2.exact_self_sasa_atom(_ka, bb_arr[i], sc_i, rpi, bb_rp),
                        use_exact_buried_fallback=(ka in pol_i),
                    )
                    if sa_v >= 1e-6:
                        bur_a = max(0.0, sa_v - fa_v)
                        b_a = max(0.0, min(1.0, bur_a / sa_v))
                        dgel = max(0.0, -float(res_sel[i][ka]) * sa_v)
                        if ka in pol_i:
                            i_pol_sasa[ka] = (b_a, sa_v)
                            iv_a = i_iv_by_ka.get(ka, 0.0)
                            e_tot += -float(res_snp[i][ka]) * bur_a + dgel * sb1.gauss_born_f(b_a * (1.0 - iv_a), kappa)
                        else:
                            e_tot += -float(res_snp[i][ka]) * bur_a + dgel * (b_a if lin_nonpol else sb1.gauss_born_f(b_a, kappa))
                    elif ka in pol_i:
                        i_pol_sasa[ka] = (0.0, 0.0)

                aff_pol_sasa: Dict[Tuple[int, int], Tuple[float, float]] = {}
                for j, kj, gidx, base_fa, base_sa, nbr_env_j, is_pol_j in aff_atoms:
                    Rj = float(R_env[gidx])
                    cj = P_env[gidx]
                    ds_i = np.linalg.norm(sc_i - cj[None, :], axis=1)
                    hit_i = np.flatnonzero(ds_i < (Rj + rpi))
                    if len(hit_i):
                        P_nj = np.vstack([P_env[nbr_env_j], sc_i[hit_i]]) if len(nbr_env_j) else sc_i[hit_i]
                        R_nj = np.concatenate([R_env[nbr_env_j], rpi[hit_i]]) if len(nbr_env_j) else rpi[hit_i]
                        fa_v, sa_v = sb2.matched_hybrid_sasa_pair(
                            cj, Rj, P_nj, R_nj, res_U[j], float(cur_self_geo[j][kj]),
                            lambda _j=j, _kj=kj: _get_nbr_exact_sa(_j, _kj),
                            use_exact_buried_fallback=is_pol_j,
                        )
                    else:
                        fa_v, sa_v = base_fa, base_sa
                    if sa_v >= 1e-6:
                        bur_a = max(0.0, sa_v - fa_v)
                        b_a = max(0.0, min(1.0, bur_a / sa_v))
                        dgel = max(0.0, -float(res_sel[j][kj]) * sa_v)
                        if is_pol_j:
                            jk = (j, kj)
                            aff_pol_sasa[jk] = (b_a, sa_v)
                            slot_j = sc_pol_slot[jk]
                            iv_j = new_iv_comp.get(slot_j, aff_base_iv.get(jk, 0.0))
                            e_tot += -float(res_snp[j][kj]) * bur_a + dgel * sb1.gauss_born_f(b_a * (1.0 - iv_j), kappa)
                        else:
                            e_tot += -float(res_snp[j][kj]) * bur_a + dgel * (b_a if lin_nonpol else sb1.gauss_born_f(b_a, kappa))
                    elif is_pol_j:
                        aff_pol_sasa[(j, kj)] = (0.0, 0.0)
                return e_tot, sa_i_geo, i_pol_sasa, aff_pol_sasa

            best_rp, best_sc, best_pol, best_nb = incumbent
            best_e, best_sa, best_ips, best_aps = _score(best_sc, best_pol, best_nb)
            inc_e = best_e
            aud_list = audit_residues.get(i) if (audit_residues is not None and _pass == 0) else None
            if aud_list is not None:
                base_snap = (list(cur_rp), [x.copy() for x in cur_sc], [dict(p) for p in cur_pol])
            for rp_c, sc_c, pol_c, nb_c in active_cands[1:]:
                ev, sa_c, ips_c, aps_c = _score(sc_c, pol_c, nb_c)
                if aud_list is not None:
                    aud_list.append({"base": base_snap, "rp_c": rp_c, "sc_c": sc_c.copy(), "pol_c": dict(pol_c), "local_dE": float(ev - inc_e)})
                if ev < best_e - 1e-12:
                    best_e, best_nb, best_rp, best_sc, best_pol, best_sa, best_ips, best_aps = ev, nb_c, rp_c, sc_c, pol_c, sa_c, ips_c, aps_c
            if aa != "PRO":
                rp_cur = list(best_rp)
                for step_d in (12.0, 6.0):
                    for d_chi in range(len(rp_cur)):
                        for sgn in (-1.0, 1.0):
                            rp_try = list(rp_cur)
                            rp_try[d_chi] += sgn * step_d
                            sc_t, pol_t = _build_one(i, tuple(rp_try))
                            nb_t = _nb_of(i, sc_t, pol_t, cur_sc, cur_pol, nbs_ne) + _tor(aa, tuple(rp_try))
                            if nb_t > best_nb + 50.0:
                                continue
                            ev, sa_t, ips_t, aps_t = _score(sc_t, pol_t, nb_t)
                            if ev < best_e - 1e-12:
                                best_e, best_nb, rp_cur[d_chi], best_sc, best_pol, best_sa, best_ips, best_aps = ev, nb_t, rp_try[d_chi], sc_t, pol_t, sa_t, ips_t, aps_t
                best_rp = tuple(rp_cur)
            if best_rp != cur_rp[i]:
                cur_rp[i], cur_sc[i], cur_pol[i], cur_self_geo[i], cur_self_exact[i] = best_rp, best_sc, best_pol, best_sa, None
                for ka, (bv, sv) in best_ips.items():
                    cur_sc_bur[(i, ka)] = bv
                    cur_sc_sa[(i, ka)] = sv
                for jk, (bv, sv) in best_aps.items():
                    cur_sc_bur[jk] = bv
                    cur_sc_sa[jk] = sv
                # Incrementally update ONLY residue i's polar slots in the untruncated graph!
                if i_slots_list:
                    for slot_i in i_slots_list:
                        for nb_s in list(adj_map[slot_i].keys()):
                            adj_map[nb_s].pop(slot_i, None)
                        adj_map[slot_i].clear()
                    for p_local, ka in enumerate(sorted(best_pol.keys())):
                        slot_i = i_slots_list[p_local]
                        st = best_pol[ka]
                        pol_sites[slot_i] = st
                        pol_xyz[slot_i] = st["xyz"]
                    for slot_i in i_slots_list:
                        st = pol_sites[slot_i]
                        d2_i = np.sum((pol_xyz - st["xyz"]) ** 2, axis=-1)
                        for eb in np.flatnonzero(d2_i < d2_pair_max):
                            eb_i = int(eb)
                            if eb_i in i_slots_set:
                                continue
                            pe = sb2._build_canonical_pair_edge(st, pol_sites[eb_i], rv_el, r_xh, two_rw, u_crit, s_crit, pair_filter)
                            if pe is None or pe[2] is None:
                                continue
                            a_is_d, s_p, s_st, g_ab, is_sb, d = pe[2]
                            di = slot_i if a_is_d else eb_i
                            ai = eb_i if a_is_d else slot_i
                            et = (di, ai, s_p, s_st, g_ab, is_sb, d)
                            adj_map[slot_i][eb_i] = et
                            adj_map[eb_i][slot_i] = et

    sc_out = [[(res_names[i][k], res_el[i][k], cur_sc[i][k].copy()) for k in range(len(res_el[i]))] for i in range(n)]
    if return_state:
        return sc_out, float(max_fp), cur_rp, cur_sc, cur_pol
    return sc_out, float(max_fp)


# =============================================================================
# Exact Analytical Evaluation & Identical-Population Named/Sym RMSD Metrics
# =============================================================================

def eval_rmsd_metrics(
    seq: Sequence[str],
    sc_pred,
    sc_nat,
    bb_ss_pairs: Sequence[Tuple[int, int, float]],
    cry_ss_pairs: Sequence[Tuple[int, int, float]],
) -> Dict[str, Any]:
    """Exact global heavy-atom RMSDs on IDENTICAL atom populations for named vs. symmetry-aware:
      - all_named / all_sym: ALL non-GLY side-chain heavy atoms (including ALA CB), matching sb1._sc_rmsd(False)
      - polar_named / polar_sym: ALL SC_POLAR_META heteroatoms, matching sb1._sc_rmsd(True)
      - apolar_named / apolar_sym: ALL side-chain heavy atoms of {VAL, ILE, LEU, PHE, MET, CYS, PRO}."""
    sq_all_n, sq_all_s = [], []
    sq_ap_n, sq_ap_s = [], []
    sq_pol_n, sq_pol_s = [], []
    sq_ss_bb, sq_ss_cry = [], []
    bb_ss_set = {idx for i, j, _ in bb_ss_pairs for idx in (i, j)}
    cry_ss_set = {idx for i, j, _ in cry_ss_pairs for idx in (i, j)}

    for i, aa in enumerate(seq):
        if aa == "GLY":
            continue
        p_map = {an: pt for an, _, pt in sc_pred[i]}
        n_map = {an: pt for an, _, pt in sc_nat[i]}
        common = [an for an in sb2.SC_ATOM_NAMES[aa] if an in p_map and an in n_map]
        if not common:
            continue
        d2_named = [float(np.sum((p_map[an] - n_map[an]) ** 2)) for an in common]
        best_map = p_map
        best_d2 = d2_named
        for swaps in SYM_SWAPS.get(aa, []):
            sw_map = dict(p_map)
            ok = True
            for a1, a2 in swaps:
                if a1 in sw_map and a2 in sw_map:
                    sw_map[a1], sw_map[a2] = sw_map[a2], sw_map[a1]
                else:
                    ok = False
            if ok:
                d2_alt = [float(np.sum((sw_map[an] - n_map[an]) ** 2)) for an in common]
                if sum(d2_alt) < sum(best_d2):
                    best_d2 = d2_alt
                    best_map = sw_map
        sq_all_n.extend(d2_named)
        sq_all_s.extend(best_d2)
        if aa in APOLAR_FLEX_AAS:
            sq_ap_n.extend(d2_named)
            sq_ap_s.extend(best_d2)
        # Identical polar heteroatom population (matching sb1._sc_rmsd(..., polar_only=True))
        for an in common:
            if (aa, an) in sb1.SC_POLAR_META:
                sq_pol_n.append(float(np.sum((p_map[an] - n_map[an]) ** 2)))
                sq_pol_s.append(float(np.sum((best_map[an] - n_map[an]) ** 2)))
        if aa == "CYS" and i in bb_ss_set:
            sq_ss_bb.extend(d2_named)
        if aa == "CYS" and i in cry_ss_set:
            sq_ss_cry.extend(d2_named)

    def _r(arr):
        return math.sqrt(fmean(arr)) if arr else None

    ss_bb_dists = [
        float(np.linalg.norm({an: pt for an, _, pt in sc_pred[i]}["SG"] - {an: pt for an, _, pt in sc_pred[j]}["SG"]))
        for i, j, _ in bb_ss_pairs
    ]
    ss_cry_dists = [
        float(np.linalg.norm({an: pt for an, _, pt in sc_pred[i]}["SG"] - {an: pt for an, _, pt in sc_pred[j]}["SG"]))
        for i, j, _ in cry_ss_pairs
    ]

    return {
        "rmsd_all_named": float(_r(sq_all_n)),
        "rmsd_all_sym": float(_r(sq_all_s)),
        "rmsd_apolar_named": float(_r(sq_ap_n)) if sq_ap_n else None,
        "rmsd_apolar_sym": float(_r(sq_ap_s)) if sq_ap_s else None,
        "rmsd_polar_named": float(_r(sq_pol_n)) if sq_pol_n else 0.0,
        "rmsd_polar_sym": float(_r(sq_pol_s)) if sq_pol_s else 0.0,
        "n_all_atoms": int(len(sq_all_n)),
        "n_polar_atoms": int(len(sq_pol_n)),
        "ss_bb_sum_d2": float(sum(sq_ss_bb)),
        "ss_bb_n_atoms": int(len(sq_ss_bb)),
        "ss_bb_rmsd": float(_r(sq_ss_bb)) if sq_ss_bb else None,
        "ss_bb_sg_dists": ss_bb_dists,
        "ss_cry_sum_d2": float(sum(sq_ss_cry)),
        "ss_cry_n_atoms": int(len(sq_ss_cry)),
        "ss_cry_rmsd": float(_r(sq_ss_cry)) if sq_ss_cry else None,
        "ss_cry_sg_dists": ss_cry_dists,
    }


def eval_common_living_ruler(
    seq: Sequence[str],
    bb: np.ndarray,
    sc_pred,
    css_set: set,
    cfg: Dict[str, Any],
    fast_clr: sb2.FastExactCLR,
) -> Dict[str, float]:
    sites, _ = sb1.build_polar_sites(seq, bb, sc_pred, css_set)
    e_liv, _, _, fp_liv = solve_full_protein_clr_convex_dual(sites, cfg, fast_clr, mode="living", pair_filter="comp")
    e_frz, _, _, fp_frz = solve_full_protein_clr_convex_dual(sites, cfg, fast_clr, mode="frozen", pair_filter="comp")
    return {
        "sum_h_living_ruler": float(sum(hv for _, _, hv, _, _ in e_liv)),
        "sum_h_frozen_ruler": float(sum(hv for _, _, hv, _, _ in e_frz)),
        "eval_fp_living": float(fp_liv),
        "eval_fp_frozen": float(fp_frz),
    }


# =============================================================================
# Block 1: Gate G1 — Isolated Lean-Matched Physics, Monotone Psi(u) & Non-Vacuous SS + SE(3)
# =============================================================================

def _build_synthetic_disulfide_peptide_bb() -> np.ndarray:
    """Deterministic 8-residue beta-hairpin synthetic backbone where CYS 0 and CYS 5 sit
    directly across the hairpin with d(CB_0, CB_5) ~ 4.1 A < 4.8 A and min d(SG_0, SG_5) ~ 2.1 A < 2.6 A,
    guaranteeing a NON-EMPTY monogamous disulfide matching under detect_disulfides_mutual_nearest!"""
    # Place strand 1 (res 0..3 along +x) and antiparallel strand 2 (res 4..7 back along -x) with CYS 0 opposite CYS 5
    ca_pts = np.array([
        [0.0,  0.0, 0.0],   # 0 CYS
        [3.8,  0.2, 0.5],   # 1 ASP
        [7.6,  0.0, 0.0],   # 2 LEU
        [9.8,  2.8, 0.6],   # 3 ARG (turn)
        [7.6,  5.2, 0.1],   # 4 PHE
        [3.8,  4.8, 0.4],   # 5 SER
        [0.2,  4.1, 0.2],   # 6 CYS (directly across from CYS 0, d_CA ~ 4.1 A!)
        [-3.4, 4.4, 0.6],   # 7 GLU
    ], dtype=np.float64)
    n = len(ca_pts)
    bb = np.zeros((n, 4, 3), dtype=np.float64)
    for i in range(n):
        ca = ca_pts[i]
        t_dir = (ca_pts[min(i + 1, n - 1)] - ca_pts[max(i - 1, 0)])
        t_dir /= np.linalg.norm(t_dir)
        # Point CB inward between strands for res 0 (+y) and res 6 (-y) so CB_0 and CB_6 face each other!
        if i == 0:
            cb_hint = np.array([0.0, 1.0, 0.0])
        elif i == 6:
            cb_hint = np.array([0.0, -1.0, 0.0])
        else:
            cb_hint = np.array([0.0, 0.0, 1.0 if i % 2 == 0 else -1.0])
        # Construct orthonormal local peptide frame (N, CA, C, O) with exact bond lengths and tetrahedral CB along cb_hint
        u_side = cb_hint - np.dot(cb_hint, t_dir) * t_dir
        u_side /= np.linalg.norm(u_side)
        u_perp = np.cross(t_dir, u_side)
        u_perp /= np.linalg.norm(u_perp)
        # Bisector of (-u_N, -u_C) points along -u_side so CB points along +u_side (tetrahedral rule!)
        bb[i, 1] = ca
        bb[i, 0] = ca + 1.458 * (-0.82 * t_dir - 0.57236352 * u_side)
        bb[i, 2] = ca + 1.525 * (0.82 * t_dir - 0.57236352 * u_side)
        bb[i, 3] = bb[i, 2] + 1.231 * (0.35 * t_dir + 0.9367497 * u_perp)
    return bb


SYNTHETIC_PEPTIDE_SEQ = ["CYS", "ASP", "LEU", "ARG", "PHE", "SER", "CYS", "GLU"]


def run_block1_isolated_physics(
    cfg: Dict[str, Any],
    tables_liv: Dict[str, Any],
    bb_el_liv: Dict[str, float],
    ss_liv: Dict[str, float],
    water_scales: Dict[str, float],
    fast_clr: sb2.FastExactCLR,
) -> Dict[str, Any]:
    # 1. Stiff overcrowded cluster: KKT < 1e-12 AND explicit monotonic Psi(u) descent at every sweep!
    vd = np.array([1.0, 1.0, 1.0, 1.0, 0.0, 0.0], dtype=np.float64)
    va = np.array([0.0, 0.0, 0.0, 1.0, 1.0, 1.0], dtype=np.float64)
    stiff_comp = [
        (0, 4, 1.0, 0.99, 1.0, False, 2.8),
        (0, 5, 1.0, 0.96, 1.0, False, 2.85),
        (1, 4, 1.0, 0.98, 1.0, False, 2.82),
        (1, 3, 1.0, 0.97, 1.0, False, 2.84),
        (2, 3, 1.0, 0.95, 1.0, False, 2.86),
        (2, 5, 1.0, 0.99, 1.0, False, 2.81),
        (3, 4, 1.0, 0.94, 1.0, False, 2.88),
        (3, 5, 1.0, 0.93, 1.0, False, 2.89),
    ]
    stiff_same = [
        (0, 1, 1.0, 0.99, 1.0, False, 2.8),
        (1, 2, 1.0, 0.98, 1.0, False, 2.82),
        (2, 0, 1.0, 0.97, 1.0, False, 2.84),
        (0, 3, 1.0, 0.96, 1.0, False, 2.85),
        (1, 3, 1.0, 0.95, 1.0, False, 2.86),
    ]
    tr_cl, tr_cf, tr_sl, tr_sf = [], [], [], []
    _, _, _, fp_comp_liv = solve_clr_edges_convex_dual(6, vd, va, stiff_comp, fast_clr, "living", "comp", trace_psi=tr_cl)
    _, _, _, fp_comp_frz = solve_clr_edges_convex_dual(6, vd, va, stiff_comp, fast_clr, "frozen", "comp", trace_psi=tr_cf)
    _, _, _, fp_same_liv = solve_clr_edges_convex_dual(6, vd, va, stiff_same, fast_clr, "living", "pure_same", trace_psi=tr_sl)
    _, _, _, fp_same_frz = solve_clr_edges_convex_dual(6, vd, va, stiff_same, fast_clr, "frozen", "pure_same", trace_psi=tr_sf)

    def _psi_monotone(tr: List[float]) -> Tuple[bool, float]:
        if len(tr) < 2:
            return False, 0.0
        max_up = max(tr[k + 1] - tr[k] for k in range(len(tr) - 1))
        return (max_up <= 1e-12) and (tr[-1] < tr[0]), float(max_up)

    m_cl, up_cl = _psi_monotone(tr_cl)
    m_cf, up_cf = _psi_monotone(tr_cf)
    m_sl, up_sl = _psi_monotone(tr_sl)
    m_sf, up_sf = _psi_monotone(tr_sf)
    max_stiff_fp = max(fp_comp_liv, fp_comp_frz, fp_same_liv, fp_same_frz)
    dual_ok = (max_stiff_fp < 1e-12) and m_cl and m_cf and m_sl and m_sf

    # 2. Living-vs-frozen interfacial water ordering (Lean Theorem 6A)
    df_liv = water_scales["dF_surf_living_kcal"]
    df_frz = water_scales["dF_surf_frozen_kcal"]
    df_frz_alg = water_scales["dF_surf_frozen_alg_kcal"]
    water_ok = (0.0 < df_liv < df_frz) and (abs(df_frz - df_frz_alg) < 1e-13)

    # 3. Nonpolar monopole Gauss-Born wall vs. local-patch monotonicity (Lean Theorem 6C on PHE CD1)
    kappa = float(cfg["kappa"])
    e_np_phe = float(tables_liv["sigma_np"]["PHE"]["CD1"]) * 25.0
    e_el_phe = max(0.0, -float(tables_liv["sigma_el"]["PHE"]["CD1"]) * 25.0)
    born_slope_at_1 = kappa * e_el_phe - e_np_phe
    e_born_1 = -e_np_phe + e_el_phe * sb1.gauss_born_f(1.0, kappa)
    e_born_09 = -e_np_phe * 0.9 + e_el_phe * sb1.gauss_born_f(0.9, kappa)
    e_lin_1 = -(e_np_phe - e_el_phe) * 1.0
    e_lin_09 = -(e_np_phe - e_el_phe) * 0.9
    nonpol_ok = (0.0 < e_el_phe < e_np_phe) and (born_slope_at_1 > 0.0) and (e_born_09 < e_born_1) and (e_lin_1 < e_lin_09)

    # 4. Maxwell method-of-images interface permittivity & Coulomb sign separation (Lean Theorem 6D)
    eps_w, eps_o = float(cfg["eps_w"]), float(cfg["eps_o"])
    eps_int = 0.5 * (eps_w + eps_o)
    q_img = 1.0 * (eps_w - eps_o) / (eps_w + eps_o)
    img_err = abs((1.0 + q_img) / eps_w - 1.0 / eps_int)
    u_salt = COULOMB_KCAL_A * (1.0 * -0.5) / (eps_int * 2.8)
    u_like = COULOMB_KCAL_A * (1.0 * 0.5) / (eps_int * 2.8)
    coul_ok = (img_err < 1e-15) and (eps_o < eps_int < eps_w) and (u_salt < 0.0) and (u_like > 0.0)

    # 5. NON-VACUOUS disulfide matching + SE(3) invariance (strictly asserting n_ss_matched == 1 & preserved!)
    seq_syn = list(SYNTHETIC_PEPTIDE_SEQ)
    aac_syn = np.array([sa7.AA_ORDER_20.index(a) for a in seq_syn], dtype=np.int32)
    bb_syn = _build_synthetic_disulfide_peptide_bb()
    ss_syn = detect_disulfides_mutual_nearest(seq_syn, bb_syn)
    deg: Dict[int, int] = {}
    for i, j, _ in ss_syn:
        deg[i] = deg.get(i, 0) + 1
        deg[j] = deg.get(j, 0) + 1
    monogamous_ok = (len(ss_syn) == 1) and all(v <= 1 for v in deg.values())

    opts_liv = {
        "mode": "living", "pair_filter": "comp", "lin_nonpol": True,
        "two_df_release": water_scales["two_dF_surf_living_kcal"],
        "use_coulomb": True, "use_bb_relief": True, "use_ss_switch": True, "use_tor": True, "n_passes": 2,
    }
    sc1, fp_syn1 = pack_stageB3_sidechains(seq_syn, aac_syn, bb_syn, cfg, tables_liv, bb_el_liv, ss_liv, fast_clr, opts_liv)
    ang = 1.17
    axis = np.array([0.3, -0.7, 0.648074069840786], dtype=np.float64)
    axis /= np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]], dtype=np.float64)
    R = np.eye(3) + math.sin(ang) * K + (1.0 - math.cos(ang)) * (K @ K)
    t_vec = np.array([13.7, -4.2, 8.9], dtype=np.float64)
    bb_rot = bb_syn @ R.T + t_vec[None, None, :]
    ss_syn_rot = detect_disulfides_mutual_nearest(seq_syn, bb_rot)
    ss_preserved = ([(i, j) for i, j, _ in ss_syn] == [(i, j) for i, j, _ in ss_syn_rot])
    sc2, fp_syn2 = pack_stageB3_sidechains(seq_syn, aac_syn, bb_rot, cfg, tables_liv, bb_el_liv, ss_liv, fast_clr, opts_liv)
    max_se3_err = 0.0
    for r in range(len(seq_syn)):
        for (_, _, p1), (_, _, p2) in zip(sc1[r], sc2[r]):
            err = float(np.linalg.norm((p1 @ R.T + t_vec) - p2))
            if err > max_se3_err:
                max_se3_err = err
    se3_ok = monogamous_ok and ss_preserved and (max_se3_err < 1e-10) and (max(fp_syn1, fp_syn2) < 1e-12)

    checks = {
        "convex_dual_kkt_and_monotone_psi": bool(dual_ok),
        "interfacial_water_living_lt_frozen_exact": bool(water_ok),
        "nonpolar_born_wall_vs_local_patch_exact": bool(nonpol_ok),
        "maxwell_interface_coulomb_identity_exact": bool(coul_ok),
        "disulfide_matching_nonvacuous_and_se3_exact": bool(se3_ok),
    }
    return {
        "schema": "rung31_stageB3_block1_isolated_physics_v1_1",
        "stiff_cluster_fp_residuals": {
            "comp_living": float(fp_comp_liv),
            "comp_frozen": float(fp_comp_frz),
            "pure_same_living": float(fp_same_liv),
            "pure_same_frozen": float(fp_same_frz),
        },
        "stiff_cluster_psi_monotonicity": {
            "comp_living_monotone": m_cl, "comp_living_max_up": up_cl, "comp_living_psi_drop": float(tr_cl[-1] - tr_cl[0]),
            "comp_frozen_monotone": m_cf, "comp_frozen_max_up": up_cf, "comp_frozen_psi_drop": float(tr_cf[-1] - tr_cf[0]),
            "pure_same_living_monotone": m_sl, "pure_same_living_max_up": up_sl, "pure_same_living_psi_drop": float(tr_sl[-1] - tr_sl[0]),
            "pure_same_frozen_monotone": m_sf, "pure_same_frozen_max_up": up_sf, "pure_same_frozen_psi_drop": float(tr_sf[-1] - tr_sf[0]),
        },
        "interfacial_water_scales": water_scales,
        "phe_nonpolar_born_wall": {
            "e_np_kcal": e_np_phe, "e_el_kcal": e_el_phe, "kappa": kappa,
            "born_slope_at_1": born_slope_at_1, "e_born_1": e_born_1, "e_born_09": e_born_09,
            "e_lin_1": e_lin_1, "e_lin_09": e_lin_09,
        },
        "maxwell_interface_coulomb": {
            "eps_w": eps_w, "eps_o": eps_o, "eps_int": eps_int,
            "method_of_images_err": float(img_err), "u_salt_2p8A_kcal": float(u_salt), "u_like_2p8A_kcal": float(u_like),
        },
        "synthetic_se3_and_disulfide": {
            "n_ss_matched": len(ss_syn),
            "matched_pairs": [[int(i), int(j), float(d)] for i, j, d in ss_syn],
            "monogamous_deg_le_1": monogamous_ok,
            "ss_preserved_under_se3": ss_preserved,
            "max_se3_coord_err_ang": float(max_se3_err),
            "max_fp_residual": float(max(fp_syn1, fp_syn2)),
        },
        "checks": checks,
        "G1_pass": all(checks.values()),
    }


# =============================================================================
# Parallel Workers for Block 2, Block 3 Packing, & Leak-Free Repacked G3c Threading
# =============================================================================

def _pack_one_job(args):
    pdb_dir_str, pid, arm_name, opts, cfg, tables_use, bb_el_use, ss_use = args
    p = Path(pdb_dir_str) / f"pdb_0000{pid}.pdb.gz"
    _, seq, aac, bb, sc_nat = sa7.parse_pdb_named_heavy(p)
    fast_clr = sb2.FastExactCLR(cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"])
    bb_ss_pairs = detect_disulfides_mutual_nearest(seq, bb)
    cry_ss_pairs = sa7.detect_disulfides_crystal(seq, sc_nat)
    css_bb_legacy = {idx for i, j, _ in sa7.detect_disulfides_backbone(seq, bb) for idx in (i, j)}
    css_bb_mn = {idx for i, j, _ in bb_ss_pairs for idx in (i, j)}

    if arm_name == "clash_3k":
        # Sealed Stage B.1/B.2 named-atom clash_3k adapter (returns exact (atom_name, el, xyz) triples!)
        _, sc_pred, _ = sb1.pack_polar_coupled_sidechains(
            aac, bb, cfg["atom_arm"], cfg["rv_el"], cfg["r_xh"], cfg["r_w"],
            cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"], cfg["e_hb0"], cfg["k_pauli"],
            mode="living", polar_coupled=False, n_passes=2, css_set=css_bb_legacy,
        )
        search_fp = 0.0
    elif arm_name == "b1_uncapped_3k":
        _, sc_pred, _ = sb1.pack_polar_coupled_sidechains(
            aac, bb, cfg["atom_arm"], cfg["rv_el"], cfg["r_xh"], cfg["r_w"],
            cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"], cfg["e_hb0"], cfg["k_pauli"],
            mode="living", polar_coupled=True, n_passes=2, css_set=css_bb_legacy,
        )
        search_fp = 0.0
    elif arm_name == "b2_born_occl_liv":
        _, sc_pred, search_fp = sb2.pack_full_energy_continuous_sidechains(
            seq, aac, bb, cfg, tables_use, fast_clr,
            mode="living", mech="born_occl", continuous_chi=True, n_passes=2,
            css_set=css_bb_legacy, pair_filter="comp",
        )
    else:
        sc_pred, search_fp = pack_stageB3_sidechains(
            seq, aac, bb, cfg, tables_use, bb_el_use, ss_use, fast_clr, opts
        )

    mets = eval_rmsd_metrics(seq, sc_pred, sc_nat, bb_ss_pairs, cry_ss_pairs)
    ruler = eval_common_living_ruler(seq, bb, sc_pred, css_bb_mn, cfg, fast_clr)
    mets.update(ruler)
    mets["search_max_fp_residual"] = float(search_fp)
    return pid, arm_name, mets


def _repacked_thread_worker(args):
    """100% leak-free single sequence thread evaluation starting strictly from stripped backbone bb."""
    pdb_dir_str, pid, tidx, seq_t, aac_t, cfg, tables_liv, two_df_liv = args
    p = Path(pdb_dir_str) / f"pdb_0000{pid}.pdb.gz"
    _, _, _, bb, _ = sa7.parse_pdb_named_heavy(p)
    fast_clr = sb2.FastExactCLR(cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"])
    rv_el, r_w, kappa = cfg["rv_el"], cfg["r_w"], cfg["kappa"]
    eps_int = 0.5 * (cfg["eps_w"] + cfg["eps_o"])
    rv_p = {s: rv_el[s] + r_w for s in ("N", "C", "O", "S")}
    bb_rp = np.array([rv_p["N"], rv_p["C"], rv_p["C"], rv_p["O"]], dtype=np.float64)
    sig_np, sig_el = tables_liv["sigma_np"], tables_liv["sigma_el"]
    n = len(seq_t)

    _, sc_raw, _ = sda.pack_allatom_sidechains(aac_t, bb, cfg["atom_arm"], n_passes=1)
    sc = [[(sb2.SC_ATOM_NAMES[seq_t[i]][k], el, pt) for k, (el, pt) in enumerate(sc_raw[i])] for i in range(n)]
    css = {idx for i, j, _ in detect_disulfides_mutual_nearest(seq_t, bb) for idx in (i, j)}

    pts_l = [bb.reshape(-1, 3)]
    rp_l = [np.tile(bb_rp, n)]
    sc_off = []
    o = 4 * n
    for i in range(n):
        sc_off.append(o)
        if sc[i]:
            pts_l.append(np.array([pt for _, _, pt in sc[i]], dtype=np.float64))
            rp_l.append(np.array([rv_p[el] for _, el, _ in sc[i]], dtype=np.float64))
            o += len(sc[i])
    P_all = np.vstack(pts_l)
    R_all = np.concatenate(rp_l)
    idx_all = np.arange(len(R_all))

    sites, _ = sb1.build_polar_sites(seq_t, bb, sc, css)
    edges, Iv, _, fp = solve_full_protein_clr_convex_dual(sites, cfg, fast_clr, "living", "comp")
    smap = {(int(st["res"]), int(st["sc_k"])): idx for idx, st in enumerate(sites) if st["sc_k"] >= 0}

    e_tr = -two_df_liv * sum(hv for _, _, hv, _, _ in edges)
    q_atoms = []
    for i, aa in enumerate(seq_t):
        if not sc[i]:
            continue
        eff = "CSS" if (aa == "CYS" and i in css) else aa
        U_i = sb2.U162 @ sb2.res_intrinsic_frame(bb[i])
        sc_arr = np.array([pt for _, _, pt in sc[i]], dtype=np.float64)
        sc_rp = np.array([rv_p[el] for _, el, _ in sc[i]], dtype=np.float64)
        sa_all = sb2.geodesic_self_sasa(bb[i], sc_arr, sc_rp, bb_rp, U_i)
        for k, (an, el, pt) in enumerate(sc[i]):
            qv = site_formal_charge(eff, an)
            if qv != 0.0:
                q_atoms.append((i, qv, pt))
            sa0 = float(sa_all[k])
            if sa0 < 1e-6:
                continue
            g = sc_off[i] + k
            Rk = float(sc_rp[k])
            ds = np.linalg.norm(P_all - pt[None, :], axis=1)
            nb = np.flatnonzero((ds < (Rk + R_all)) & (idx_all != g))
            sidx = smap.get((i, k))
            fa, sa = sb2.matched_hybrid_sasa_pair(
                pt, Rk, P_all[nb], R_all[nb], U_i, sa0,
                lambda _k=k, _bb=bb[i], _sa=sc_arr, _sr=sc_rp: sb2.exact_self_sasa_atom(_k, _bb, _sa, _sr, bb_rp),
                use_exact_buried_fallback=(sidx is not None),
            )
            if sa < 1e-6:
                continue
            bur = max(0.0, sa - fa)
            ba = max(0.0, min(1.0, bur / sa))
            dgel = max(0.0, -float(sig_el[eff][an]) * sa)
            if sidx is not None:
                e_tr += -float(sig_np[eff][an]) * bur + dgel * sb1.gauss_born_f(ba * (1.0 - float(Iv[sidx])), kappa)
            else:
                e_tr += -float(sig_np[eff][an]) * bur + dgel * ba
    for a in range(len(q_atoms)):
        ra, qa, pa = q_atoms[a]
        for b in range(a + 1, len(q_atoms)):
            rb, qb, pb = q_atoms[b]
            if abs(ra - rb) < 2:
                continue
            d = float(np.linalg.norm(pa - pb))
            if d < 10.0:
                e_tr += COULOMB_KCAL_A * qa * qb / (eps_int * max(d, 2.2))
    return pid, tidx, float(e_tr), float(fp)


def run_block2_nonblind_regression(
    cfg: Dict[str, Any],
    tables_liv: Dict[str, Any],
    bb_el_liv: Dict[str, float],
    ss_liv: Dict[str, float],
    water_scales: Dict[str, float],
    workers: int,
) -> Dict[str, Any]:
    b2_sealed = json.loads((REPO_ROOT / "docs/audits/full-energy-continuous-packing-backrub/block3_blind_packing.json").read_text())
    opts_liv = {
        "mode": "living", "pair_filter": "comp", "lin_nonpol": True,
        "two_df_release": water_scales["two_dF_surf_living_kcal"],
        "use_coulomb": True, "use_bb_relief": True, "use_ss_switch": True, "use_tor": True, "n_passes": 2,
    }
    pids = list(PANEL_B2_PIDS)
    pid_sizes = {pid: len(sa7.parse_pdb_named_heavy(PDB_B2_DIR / f"pdb_0000{pid}.pdb.gz")[1]) for pid in pids}
    tasks = [
        (str(PDB_B2_DIR), pid, "b3_full_liv", opts_liv, cfg, tables_liv, bb_el_liv, ss_liv)
        for pid in sorted(pids, key=lambda x: -pid_sizes[x])
    ]
    res_b3: Dict[str, Dict[str, Any]] = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for fut in as_completed([ex.submit(_pack_one_job, t) for t in tasks]):
            pid, _, mets = fut.result()
            res_b3[pid] = mets

    per_pdb = {}
    for pid in sorted(pids):
        b2_rec = b2_sealed["by_pdb"][pid]["arms"]
        per_pdb[pid] = {
            "b3_full_liv": res_b3[pid],
            "sealed_b2_born_occl_liv_rmsd_all": float(b2_rec["born_occl_cont_liv"]["rmsd_all"]),
            "sealed_b2_clash_3k_rmsd_all": float(b2_rec["clash_3k"]["rmsd_all"]),
            "sealed_b2_b1_uncapped_3k_rmsd_all": float(b2_rec["b1_uncapped_3k"]["rmsd_all"]),
        }

    mean_b3_nm = fmean(per_pdb[p]["b3_full_liv"]["rmsd_all_named"] for p in pids)
    mean_b3_sy = fmean(per_pdb[p]["b3_full_liv"]["rmsd_all_sym"] for p in pids)
    mean_b2_nm = fmean(per_pdb[p]["sealed_b2_born_occl_liv_rmsd_all"] for p in pids)
    mean_cl3k_nm = fmean(per_pdb[p]["sealed_b2_clash_3k_rmsd_all"] for p in pids)
    mean_b1_nm = fmean(per_pdb[p]["sealed_b2_b1_uncapped_3k_rmsd_all"] for p in pids)
    max_fp = max(max(per_pdb[p]["b3_full_liv"]["search_max_fp_residual"], per_pdb[p]["b3_full_liv"]["eval_fp_living"]) for p in pids)

    checks = {
        "stageB2_all_rmsd_below_2A": bool(
            (mean_b3_nm < 2.00)
            and (mean_b3_sy < 1.90)
            and ((mean_b2_nm - mean_b3_nm) >= 0.12)
            and ((mean_cl3k_nm - mean_b3_nm) >= 0.15)
            and (max_fp < 1e-11)
        ),
    }
    return {
        "schema": "rung31_stageB3_block2_nonblind_regression_v1_1",
        "scope_disclosure": "EXPLICITLY NON-BLIND regression panel (pdb_stageB2_blind10_xray_v1 was unblinded in Stage B.2). Confirmatory blind inference is strictly Block 3.",
        "summary": {
            "mean_b3_full_liv_rmsd_all_named": float(mean_b3_nm),
            "mean_b3_full_liv_rmsd_all_sym": float(mean_b3_sy),
            "mean_sealed_b2_rmsd_all_named": float(mean_b2_nm),
            "mean_sealed_clash_3k_rmsd_all_named": float(mean_cl3k_nm),
            "mean_sealed_b1_uncapped_3k_rmsd_all_named": float(mean_b1_nm),
            "delta_vs_b2_ang": float(mean_b3_nm - mean_b2_nm),
            "delta_vs_clash_3k_ang": float(mean_b3_nm - mean_cl3k_nm),
            "delta_vs_b1_uncapped_3k_ang": float(mean_b3_nm - mean_b1_nm),
            "max_fp_residual": float(max_fp),
        },
        "by_pdb": per_pdb,
        "checks": checks,
        "G2_pass": all(checks.values()),
    }


def run_blind_g3c_crystal_and_repacked_threading(
    cfg: Dict[str, Any],
    tables_liv: Dict[str, Any],
    two_df_liv: float,
    fast_clr: sb2.FastExactCLR,
    workers: int,
) -> Dict[str, Any]:
    r_w = cfg["r_w"]
    per_pdb: Dict[str, Any] = {}
    bur_gt_exp_diffs: List[float] = []
    don_diffs: List[float] = []
    acc_diffs: List[float] = []
    max_cry_fp = 0.0

    # Prepare flat pool of 10 * (1 + N_THREAD_SHUFFLES) leak-free repacked threading tasks
    thread_tasks = []
    pids_sorted = sorted(PANEL_B3_PIDS)
    for p_idx, pid in enumerate(pids_sorted):
        p = PDB_B3_DIR / f"pdb_0000{pid}.pdb.gz"
        _, seq, aac, bb, sc_cry = sa7.parse_pdb_named_heavy(p)
        cry_ss = sa7.detect_disulfides_crystal(seq, sc_cry)
        bb_ss = detect_disulfides_mutual_nearest(seq, bb)
        css_cry = {idx for i, j, _ in cry_ss for idx in (i, j)}

        f_a, s_a = sa7.compute_per_atom_exposed_and_self_sasa(seq, bb, sc_cry, cfg["el_by_sym"], r_w)
        sites, _ = sb1.build_polar_sites(seq, bb, sc_cry, css_cry)
        edges_comp, Iv_comp, _, fp_c = solve_full_protein_clr_convex_dual(sites, cfg, fast_clr, "living", "comp")
        _, Iv_same, _, fp_s = solve_full_protein_clr_convex_dual(sites, cfg, fast_clr, "living", "pure_same")
        max_cry_fp = max(max_cry_fp, fp_c, fp_s)
        smap = {(int(st["res"]), int(st["sc_k"])): idx for idx, st in enumerate(sites) if st["sc_k"] >= 0}

        bur_vals, exp_vals, don_c, don_s, acc_c, acc_s = [], [], [], [], [], []
        for r, aa in enumerate(seq):
            for k in range(len(sc_cry[r])):
                sa = float(s_a[r][k])
                fa = float(f_a[r][k])
                if sa < 1e-6:
                    continue
                ba = max(0.0, min(1.0, (sa - fa) / sa))
                sidx = smap.get((r, k))
                if sidx is not None:
                    ivc = float(Iv_comp[sidx])
                    ivs = float(Iv_same[sidx])
                    st = sites[sidx]
                    if ba >= 0.5:
                        bur_vals.append(ivc)
                        if st["vd"] > 0 and st["va"] == 0:
                            don_c.append(ivc)
                            don_s.append(ivs)
                        elif st["va"] > 0 and st["vd"] == 0:
                            acc_c.append(ivc)
                            acc_s.append(ivs)
                    else:
                        exp_vals.append(ivc)

        m_bur = fmean(bur_vals) if bur_vals else 0.0
        m_exp = fmean(exp_vals) if exp_vals else 0.0
        m_dc = fmean(don_c) if don_c else 0.0
        m_ds = fmean(don_s) if don_s else 0.0
        m_ac = fmean(acc_c) if acc_c else 0.0
        m_as = fmean(acc_s) if acc_s else 0.0
        bur_gt_exp_diffs.append(m_bur - m_exp)
        don_diffs.append(m_dc - m_ds)
        acc_diffs.append(m_ac - m_as)

        per_pdb[pid] = {
            "n_res": len(seq),
            "n_bb_ss_pairs": len(bb_ss),
            "n_cry_ss_pairs": len(cry_ss),
            "bb_ss_pairs": [[int(i), int(j), float(d)] for i, j, d in bb_ss],
            "cry_ss_pairs": [[int(i), int(j), float(d)] for i, j, d in cry_ss],
            "crystal_sum_h_living": float(sum(hv for _, _, hv, _, _ in edges_comp)),
            "mean_I_buried": float(m_bur),
            "mean_I_exposed": float(m_exp),
            "pure_donors_comp": float(m_dc),
            "pure_donors_same": float(m_ds),
            "pure_acceptors_comp": float(m_ac),
            "pure_acceptors_same": float(m_as),
            "n_bur_polar": len(bur_vals),
            "n_exp_polar": len(exp_vals),
            "n_bur_pure_donors": len(don_c),
            "n_bur_pure_acceptors": len(acc_c),
            "fp_comp": float(fp_c),
            "fp_same": float(fp_s),
        }

        # Enqueue 100% leak-free repacked threading tasks (tidx=0 native, 1..N_THREAD_SHUFFLES shuffled)
        thread_tasks.append((str(PDB_B3_DIR), pid, 0, list(seq), aac.copy(), cfg, tables_liv, two_df_liv))
        rng = np.random.default_rng(SHUFFLE_SEED_BASE + p_idx)
        for s_idx in range(1, N_THREAD_SHUFFLES + 1):
            perm = rng.permutation(len(seq))
            thread_tasks.append((str(PDB_B3_DIR), pid, s_idx, [seq[j] for j in perm], aac[perm], cfg, tables_liv, two_df_liv))

    # Schedule largest proteins first for optimal 8-worker load balance
    thread_tasks.sort(key=lambda t: (-len(t[3]), t[1], t[2]))
    thr_raw: Dict[str, Dict[int, Tuple[float, float]]] = {pid: {} for pid in pids_sorted}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for fut in as_completed([ex.submit(_repacked_thread_worker, t) for t in thread_tasks]):
            pid, tidx, etr, fpt = fut.result()
            thr_raw[pid][tidx] = (etr, fpt)

    thr_z_list: List[float] = []
    thr_mean_diffs: List[float] = []
    thr_beat_mean = 0
    thr_strict_wins = 0
    for pid in pids_sorted:
        e_nat, fp0 = thr_raw[pid][0]
        shuf_es = [thr_raw[pid][k][0] for k in range(1, N_THREAD_SHUFFLES + 1)]
        fp_t_max = max([fp0] + [thr_raw[pid][k][1] for k in range(1, N_THREAD_SHUFFLES + 1)])
        max_cry_fp = max(max_cry_fp, fp_t_max)
        mu = fmean(shuf_es)
        sd = math.sqrt(fmean((x - mu) ** 2 for x in shuf_es))
        z_val = (e_nat - mu) / max(sd, 1e-9)
        beat_mu = bool(e_nat < mu)
        strict_win = bool(e_nat < min(shuf_es))
        if beat_mu:
            thr_beat_mean += 1
        if strict_win:
            thr_strict_wins += 1
        thr_z_list.append(z_val)
        thr_mean_diffs.append(e_nat - mu)
        per_pdb[pid].update({
            "f1_threading_e_nat": float(e_nat),
            "f1_threading_shuf_energies": [float(x) for x in shuf_es],
            "f1_threading_shuf_mean": float(mu),
            "f1_threading_shuf_min": float(min(shuf_es)),
            "f1_threading_z": float(z_val),
            "f1_threading_beats_mean": beat_mu,
            "f1_threading_strict_win": strict_win,
            "f1_threading_max_fp": float(fp_t_max),
        })

    return {
        "per_pdb": per_pdb,
        "summary": {
            "bur_gt_exp_n_pdbs": sum(1 for d in bur_gt_exp_diffs if d > 0.0),
            "bur_gt_exp_signflip_p": exact_signflip_p_ge(bur_gt_exp_diffs),
            "pure_donors_gt_same_n_pdbs": sum(1 for d in don_diffs if d > 0.0),
            "pure_donors_signflip_p": exact_signflip_p_ge(don_diffs),
            "pure_acceptors_gt_same_n_pdbs": sum(1 for d in acc_diffs if d > 0.0),
            "pure_acceptors_signflip_p": exact_signflip_p_ge(acc_diffs),
            "f1_threading_beats_mean_n_pdbs": thr_beat_mean,
            "f1_threading_signflip_p": exact_signflip_p_le(thr_mean_diffs),
            "f1_threading_strict_wins": thr_strict_wins,
            "f1_threading_mean_z": float(fmean(thr_z_list)),
            "max_crystal_and_threading_fp_residual": float(max_cry_fp),
        },
    }


def run_block3_blind_packing(
    cfg: Dict[str, Any],
    tables_liv: Dict[str, Any],
    tables_frz: Dict[str, Any],
    bb_el_liv: Dict[str, float],
    bb_el_frz: Dict[str, float],
    ss_liv: Dict[str, float],
    ss_frz: Dict[str, float],
    water_scales: Dict[str, float],
    fast_clr: sb2.FastExactCLR,
    workers: int,
) -> Dict[str, Any]:
    two_df_liv = water_scales["two_dF_surf_living_kcal"]
    two_df_frz = water_scales["two_dF_surf_frozen_kcal"]
    g3c_data = run_blind_g3c_crystal_and_repacked_threading(cfg, tables_liv, two_df_liv, fast_clr, workers)

    arm_specs: List[Tuple[str, Dict[str, Any], Dict[str, Any], Dict[str, float], Dict[str, float]]] = [
        ("clash_3k",           {}, tables_liv, bb_el_liv, ss_liv),
        ("b1_uncapped_3k",     {}, tables_liv, bb_el_liv, ss_liv),
        ("b2_born_occl_liv",   {}, tables_liv, bb_el_liv, ss_liv),
        ("b3_full_liv",        {"mode": "living", "pair_filter": "comp",      "lin_nonpol": True,  "two_df_release": two_df_liv, "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, tables_liv, bb_el_liv, ss_liv),
        ("b3_frz_clr_liv_tab", {"mode": "frozen", "pair_filter": "comp",      "lin_nonpol": True,  "two_df_release": two_df_liv, "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, tables_liv, bb_el_liv, ss_liv),
        ("b3_frz_full",        {"mode": "frozen", "pair_filter": "comp",      "lin_nonpol": True,  "two_df_release": two_df_frz, "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, tables_frz, bb_el_frz, ss_frz),
        ("b3_same_pol_ctrl",   {"mode": "living", "pair_filter": "pure_same", "lin_nonpol": True,  "two_df_release": two_df_liv, "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, tables_liv, bb_el_liv, ss_liv),
        ("b3_no_coul",         {"mode": "living", "pair_filter": "comp",      "lin_nonpol": True,  "two_df_release": two_df_liv, "use_coulomb": False, "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, tables_liv, bb_el_liv, ss_liv),
        ("b3_no_2dF",          {"mode": "living", "pair_filter": "comp",      "lin_nonpol": True,  "two_df_release": 0.0,        "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, tables_liv, bb_el_liv, ss_liv),
        ("b3_born_nonpol",     {"mode": "living", "pair_filter": "comp",      "lin_nonpol": False, "two_df_release": two_df_liv, "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": True,  "use_tor": True}, tables_liv, bb_el_liv, ss_liv),
        ("b3_no_ss",           {"mode": "living", "pair_filter": "comp",      "lin_nonpol": True,  "two_df_release": two_df_liv, "use_coulomb": True,  "use_bb_relief": True, "use_ss_switch": False, "use_tor": True}, tables_liv, bb_el_liv, ss_liv),
    ]
    arm_names = [a[0] for a in arm_specs]
    pids = sorted(PANEL_B3_PIDS)
    pid_sizes = {pid: len(sa7.parse_pdb_named_heavy(PDB_B3_DIR / f"pdb_0000{pid}.pdb.gz")[1]) for pid in pids}
    pids_sched = sorted(pids, key=lambda x: -pid_sizes[x])

    tasks = [
        (str(PDB_B3_DIR), pid, aname, opts, cfg, tbl, bbel, ssv)
        for pid in pids_sched
        for aname, opts, tbl, bbel, ssv in arm_specs
    ]
    by_pdb: Dict[str, Dict[str, Any]] = {pid: {"arms": {}} for pid in pids}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for fut in as_completed([ex.submit(_pack_one_job, t) for t in tasks]):
            pid, aname, mets = fut.result()
            by_pdb[pid]["arms"][aname] = mets

    arm_summary: Dict[str, Any] = {}
    max_fp_convex_dual = g3c_data["summary"]["max_crystal_and_threading_fp_residual"]
    for aname in arm_names:
        rows = [by_pdb[p]["arms"][aname] for p in pids]
        ss_bb_d2 = sum(r["ss_bb_sum_d2"] for r in rows)
        ss_bb_na = sum(r["ss_bb_n_atoms"] for r in rows)
        ss_cry_d2 = sum(r["ss_cry_sum_d2"] for r in rows)
        ss_cry_na = sum(r["ss_cry_n_atoms"] for r in rows)
        ss_bb_dists = [d for r in rows for d in r["ss_bb_sg_dists"]]
        ss_cry_dists = [d for r in rows for d in r["ss_cry_sg_dists"]]
        s_fp = max(r["search_max_fp_residual"] for r in rows)
        e_fp = max(max(r["eval_fp_living"], r["eval_fp_frozen"]) for r in rows)
        if aname.startswith("b3_"):
            max_fp_convex_dual = max(max_fp_convex_dual, s_fp)
        max_fp_convex_dual = max(max_fp_convex_dual, e_fp)
        arm_summary[aname] = {
            "mean_rmsd_all_named": float(fmean(r["rmsd_all_named"] for r in rows)),
            "mean_rmsd_all_sym": float(fmean(r["rmsd_all_sym"] for r in rows)),
            "mean_rmsd_apolar_named": float(fmean(r["rmsd_apolar_named"] for r in rows if r["rmsd_apolar_named"] is not None)),
            "mean_rmsd_apolar_sym": float(fmean(r["rmsd_apolar_sym"] for r in rows if r["rmsd_apolar_sym"] is not None)),
            "mean_rmsd_polar_named": float(fmean(r["rmsd_polar_named"] for r in rows)),
            "mean_rmsd_polar_sym": float(fmean(r["rmsd_polar_sym"] for r in rows)),
            "pooled_ss_bb_rmsd": float(math.sqrt(ss_bb_d2 / ss_bb_na)) if ss_bb_na > 0 else None,
            "pooled_ss_bb_n_atoms": int(ss_bb_na),
            "mean_ss_bb_sg_dist": float(fmean(ss_bb_dists)) if ss_bb_dists else None,
            "pooled_ss_cry_rmsd": float(math.sqrt(ss_cry_d2 / ss_cry_na)) if ss_cry_na > 0 else None,
            "pooled_ss_cry_n_atoms": int(ss_cry_na),
            "mean_ss_cry_sg_dist": float(fmean(ss_cry_dists)) if ss_cry_dists else None,
            "mean_sum_h_living_ruler": float(fmean(r["sum_h_living_ruler"] for r in rows)),
            "mean_sum_h_frozen_ruler": float(fmean(r["sum_h_frozen_ruler"] for r in rows)),
            "max_search_fp_residual": float(s_fp),
            "max_eval_fp_residual": float(e_fp),
        }

    def _paired(opp: str, metric: str = "rmsd_all_named", lower_better: bool = True) -> Dict[str, Any]:
        diffs = [by_pdb[p]["arms"]["b3_full_liv"][metric] - by_pdb[p]["arms"][opp][metric] for p in pids]
        wins = sum(1 for d in diffs if (d < 0.0 if lower_better else d > 0.0))
        pval = exact_signflip_p_le(diffs) if lower_better else exact_signflip_p_ge(diffs)
        return {
            "opponent": opp,
            "metric": metric,
            "mean_delta": float(fmean(diffs)),
            "n_wins": int(wins),
            "n_pdbs": len(pids),
            "signflip_p_raw": float(pval),
            "per_pdb_deltas": {p: float(d) for p, d in zip(pids, diffs)},
        }

    g3a_tests = {
        "b3_beats_clash_3k": _paired("clash_3k", "rmsd_all_named", True),
        "b3_beats_b2_born_occl": _paired("b2_born_occl_liv", "rmsd_all_named", True),
        "b3_beats_same_pol_ctrl": _paired("b3_same_pol_ctrl", "rmsd_all_named", True),
        "b3_beats_b1_uncapped_3k": _paired("b1_uncapped_3k", "rmsd_all_named", True),
    }
    g3a_holm = holm_bonferroni({k: v["signflip_p_raw"] for k, v in g3a_tests.items()})
    for k, v in g3a_tests.items():
        v["signflip_p_holm"] = float(g3a_holm[k])
    same_pol_h = _paired("b3_same_pol_ctrl", "sum_h_living_ruler", False)

    g3b_tests = {
        "coulomb_causal_gain": _paired("b3_no_coul", "rmsd_all_named", True),
        "two_water_release_causal_gain": _paired("b3_no_2dF", "rmsd_all_named", True),
        "local_patch_nonpolar_causal_gain": _paired("b3_born_nonpol", "rmsd_all_named", True),
        "living_vs_frozen_full_polar_gain": _paired("b3_frz_full", "rmsd_polar_named", True),
    }
    g3b_holm = holm_bonferroni({k: v["signflip_p_raw"] for k, v in g3b_tests.items()})
    for k, v in g3b_tests.items():
        v["signflip_p_holm"] = float(g3b_holm[k])
    no_2df_h = _paired("b3_no_2dF", "sum_h_living_ruler", False)
    frz_full_all = _paired("b3_frz_full", "rmsd_all_named", True)
    frz_single_all = _paired("b3_frz_clr_liv_tab", "rmsd_all_named", True)
    frz_single_pol = _paired("b3_frz_clr_liv_tab", "rmsd_polar_named", True)
    frz_single_h = _paired("b3_frz_clr_liv_tab", "sum_h_living_ruler", False)

    ss_liv_r = arm_summary["b3_full_liv"]["pooled_ss_bb_rmsd"]
    ss_noss_r = arm_summary["b3_no_ss"]["pooled_ss_bb_rmsd"]
    ss_rel_red = ((ss_noss_r - ss_liv_r) / ss_noss_r) if (ss_liv_r is not None and ss_noss_r is not None and ss_noss_r > 0) else 0.0

    g3a_checks = {
        "b3_beats_clash_3k": bool(g3a_tests["b3_beats_clash_3k"]["mean_delta"] < 0.0 and g3a_tests["b3_beats_clash_3k"]["signflip_p_holm"] <= 0.05),
        "b3_beats_b2_born_occl": bool(g3a_tests["b3_beats_b2_born_occl"]["mean_delta"] < 0.0 and g3a_tests["b3_beats_b2_born_occl"]["signflip_p_holm"] <= 0.05),
        "b3_beats_same_pol_ctrl": bool(
            g3a_tests["b3_beats_same_pol_ctrl"]["mean_delta"] < 0.0
            and g3a_tests["b3_beats_same_pol_ctrl"]["signflip_p_holm"] <= 0.05
            and same_pol_h["n_wins"] == 10
            and same_pol_h["signflip_p_raw"] <= 0.001
        ),
        "b3_beats_b1_uncapped_3k": bool(g3a_tests["b3_beats_b1_uncapped_3k"]["mean_delta"] < 0.0 and g3a_tests["b3_beats_b1_uncapped_3k"]["signflip_p_holm"] <= 0.05),
    }
    g3b_checks = {
        "coulomb_causal_gain": bool(g3b_tests["coulomb_causal_gain"]["mean_delta"] < 0.0 and g3b_tests["coulomb_causal_gain"]["signflip_p_raw"] <= 0.05),
        "two_water_release_causal_gain": bool(
            g3b_tests["two_water_release_causal_gain"]["mean_delta"] < 0.0
            and g3b_tests["two_water_release_causal_gain"]["signflip_p_raw"] <= 0.05
            and no_2df_h["n_wins"] >= 9
            and no_2df_h["signflip_p_raw"] <= 0.01
        ),
        "local_patch_nonpolar_causal_gain": bool(g3b_tests["local_patch_nonpolar_causal_gain"]["mean_delta"] < 0.0 and g3b_tests["local_patch_nonpolar_causal_gain"]["signflip_p_raw"] <= 0.05),
        "disulfide_switch_causal_gain": bool(ss_liv_r is not None and ss_rel_red >= 0.30),
        "living_vs_frozen_full_polar_gain": bool(g3b_tests["living_vs_frozen_full_polar_gain"]["mean_delta"] < 0.0 and g3b_tests["living_vs_frozen_full_polar_gain"]["signflip_p_raw"] <= 0.05),
    }
    g3c_sum = g3c_data["summary"]
    g3c_checks = {
        "crystal_buried_gt_exposed_9of10": bool(g3c_sum["bur_gt_exp_n_pdbs"] >= 9 and g3c_sum["bur_gt_exp_signflip_p"] <= 0.01),
        "crystal_pure_donors_gt_same_pol_9of10": bool(g3c_sum["pure_donors_gt_same_n_pdbs"] >= 9 and g3c_sum["pure_donors_signflip_p"] <= 0.01),
        "crystal_pure_acceptors_gt_same_pol_9of10": bool(g3c_sum["pure_acceptors_gt_same_n_pdbs"] >= 9 and g3c_sum["pure_acceptors_signflip_p"] <= 0.01),
        "blind_repacked_f1_sequence_threading": bool(
            g3c_sum["f1_threading_beats_mean_n_pdbs"] >= 9
            and g3c_sum["f1_threading_signflip_p"] <= 0.01
            and g3c_sum["f1_threading_mean_z"] <= -1.5
        ),
        "convex_dual_converged_all_arms": bool(max_fp_convex_dual < 1e-11),
    }

    return {
        "schema": "rung31_stageB3_block3_blind_packing_v1_1",
        "panel_name": "pdb_stageB3_blind10_xray_v1",
        "arm_names": arm_names,
        "arm_summary": arm_summary,
        "G3a_primary_tests": g3a_tests,
        "G3a_same_pol_sum_h": same_pol_h,
        "G3b_causal_tests": g3b_tests,
        "G3b_no_2dF_sum_h": no_2df_h,
        "G3b_disulfide_comparison": {
            "b3_full_liv_pooled_ss_bb_rmsd": ss_liv_r,
            "b3_no_ss_pooled_ss_bb_rmsd": ss_noss_r,
            "relative_reduction": float(ss_rel_red),
            "b3_full_liv_mean_sg_dist": arm_summary["b3_full_liv"]["mean_ss_bb_sg_dist"],
            "b3_no_ss_mean_sg_dist": arm_summary["b3_no_ss"]["mean_ss_bb_sg_dist"],
            "b3_full_liv_pooled_ss_cry_rmsd": arm_summary["b3_full_liv"]["pooled_ss_cry_rmsd"],
            "b3_no_ss_pooled_ss_cry_rmsd": arm_summary["b3_no_ss"]["pooled_ss_cry_rmsd"],
        },
        "G3b_supplementary_living_vs_frozen": {
            "frz_full_all_named": frz_full_all,
            "frz_single_factor_all_named": frz_single_all,
            "frz_single_factor_polar_named": frz_single_pol,
            "frz_single_factor_sum_h_living_ruler": frz_single_h,
        },
        "G3c_crystal_and_threading": g3c_data,
        "max_fp_residual_convex_dual": float(max_fp_convex_dual),
        "G3a_checks": g3a_checks,
        "G3b_checks": g3b_checks,
        "G3c_checks": g3c_checks,
        "G3a_pass": all(g3a_checks.values()),
        "G3b_pass": all(g3b_checks.values()),
        "G3c_pass": all(g3c_checks.values()),
        "G3_pass": all(g3a_checks.values()) and all(g3b_checks.values()) and all(g3c_checks.values()),
        "by_pdb": by_pdb,
    }


def check_lean_axioms_receipt() -> Dict[str, Any]:
    txt = AXIOMS_FILE.read_text(encoding="utf-8")
    n_decl = txt.count("depends on axioms:")
    has_sorry = ("sorryAx" in txt)
    bad_ax = any(bad in txt for bad in ("Lean.ofReduceBool", "Lean.trustCompiler"))
    return {
        "axioms_file_sha256": sha256_file(AXIOMS_FILE),
        "lean_file_sha256": sha256_file(LEAN_FILE),
        "n_axiom_declarations": n_decl,
        "expected_declarations": EXPECTED_LEAN_THEOREMS,
        "has_sorryAx": has_sorry,
        "has_unsafe_axiom": bad_ax,
        "ok": (n_decl == EXPECTED_LEAN_THEOREMS) and (not has_sorry) and (not bad_ax),
    }


def compute_pre_run_bundle_sha256() -> Tuple[str, Dict[str, str]]:
    files = [
        PROTOCOL_FILE,
        LEAN_FILE,
        AXIOMS_FILE,
        Path(__file__).resolve(),
        CHECKER_FILE,
        TEST_FILE,
        PDB_B3_DIR / "MANIFEST.json",
    ]
    hashes: Dict[str, str] = {}
    for fp in files:
        if fp.exists():
            rel = str(fp.relative_to(REPO_ROOT))
            hashes[rel] = sha256_file(fp)
    payload = json.dumps(hashes, sort_keys=True).encode("utf-8")
    return sha256_bytes(payload), hashes


def main():
    parser = argparse.ArgumentParser(description="Rung 31 Stage B.3 Prospective Living Side-Chain Packing Study")
    parser.add_argument("--out-dir", type=Path, default=OUT_DOC_DEFAULT)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--allow-dirty", action="store_true", help="Allow running on a dirty Git worktree (diagnostic only)")
    args = parser.parse_args()

    gi = git_info()
    if gi["dirty"] and not args.allow_dirty:
        raise RuntimeError("Refusing confirmatory run on a dirty Git worktree! Commit clean lock first or pass --allow-dirty.")

    t0 = time.time()
    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    upstream_digests = verify_pinned_upstream()
    lean_info = check_lean_axioms_receipt()
    bundle_sha, bundle_map = compute_pre_run_bundle_sha256()

    cfg = sb1.load_sealed_constants()
    b1_b2 = json.loads((sb1.OUT_DOC_DEFAULT / "block2_maxstress_tess_split.json").read_text())
    tables_liv = b1_b2["tables"]["living"]
    tables_frz = b1_b2["tables"]["frozen"]
    bb_all = compute_bb_trans_nma_sigma(cfg)
    bb_el_liv, bb_el_frz = bb_all["living"], bb_all["frozen"]
    ss_liv = extract_ss_morse_params(cfg, "living")
    ss_frz = extract_ss_morse_params(cfg, "frozen")
    water_scales = compute_interfacial_water_release_scales(cfg)
    fast_clr = sb2.FastExactCLR(cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"])

    print("[Stage B.3] Running Block 1 (Isolated Lean-Matched Physics, Monotone Psi(u) & Non-Vacuous SS + SE(3))...", flush=True)
    b1 = run_block1_isolated_physics(cfg, tables_liv, bb_el_liv, ss_liv, water_scales, fast_clr)
    b1_sha = write_sealed_json(out_dir, "block1_isolated_physics.json", b1)
    print(f"  Block 1 G1_pass={b1['G1_pass']} ({time.time() - t0:.1f}s)", flush=True)

    print("[Stage B.3] Running Block 2 (Explicitly Non-Blind Stage B.2 Regression Check)...", flush=True)
    b2 = run_block2_nonblind_regression(cfg, tables_liv, bb_el_liv, ss_liv, water_scales, args.workers)
    b2_sha = write_sealed_json(out_dir, "block2_nonblind_regression.json", b2)
    print(
        f"  Block 2 G2_pass={b2['G2_pass']} | B3 All(nm)={b2['summary']['mean_b3_full_liv_rmsd_all_named']:.4f}A "
        f"(vs B2 {b2['summary']['mean_sealed_b2_rmsd_all_named']:.4f}A) ({time.time() - t0:.1f}s)",
        flush=True,
    )

    print("[Stage B.3] Running Block 3 (Strictly Blind 10-PDB Confirmatory Panel pdb_stageB3_blind10_xray_v1)...", flush=True)
    b3 = run_block3_blind_packing(cfg, tables_liv, tables_frz, bb_el_liv, bb_el_frz, ss_liv, ss_frz, water_scales, fast_clr, args.workers)
    b3_sha = write_sealed_json(out_dir, "block3_blind_packing.json", b3)
    print(
        f"  Block 3 G3a={b3['G3a_pass']} G3b={b3['G3b_pass']} G3c={b3['G3c_pass']} | "
        f"B3_full_liv All(nm)={b3['arm_summary']['b3_full_liv']['mean_rmsd_all_named']:.4f}A "
        f"All(sy)={b3['arm_summary']['b3_full_liv']['mean_rmsd_all_sym']:.4f}A "
        f"maxFP={b3['max_fp_residual_convex_dual']:.2e} ({time.time() - t0:.1f}s)",
        flush=True,
    )

    g4_prov = {
        "lean_axioms_44_zero_sorry": bool(lean_info["ok"]),
        "git_tree_clean": bool(not gi["dirty"]),
        "all_arms_fp_residuals_lt_1e11": bool(b3["max_fp_residual_convex_dual"] < 1e-11 and b2["summary"]["max_fp_residual"] < 1e-11),
    }
    summary = {
        "schema": "rung31_stageB3_summary_v1_1",
        "G1_pass": b1["G1_pass"],
        "G2_pass": b2["G2_pass"],
        "G3a_pass": b3["G3a_pass"],
        "G3b_pass": b3["G3b_pass"],
        "G3c_pass": b3["G3c_pass"],
        "G3_pass": b3["G3_pass"],
        "G4_driver_provisional": g4_prov,
        "G4_provisional_pass": all(g4_prov.values()),
        "blind_arm_summary": b3["arm_summary"],
        "blind_G3a_primary_tests": {
            k: {f: v[f] for f in ("opponent", "mean_delta", "n_wins", "n_pdbs", "signflip_p_raw", "signflip_p_holm")}
            for k, v in b3["G3a_primary_tests"].items()
        },
        "blind_G3b_causal_tests": {
            k: {f: v[f] for f in ("opponent", "metric", "mean_delta", "n_wins", "n_pdbs", "signflip_p_raw", "signflip_p_holm")}
            for k, v in b3["G3b_causal_tests"].items()
        },
        "blind_G3b_disulfide": b3["G3b_disulfide_comparison"],
        "blind_G3c_summary": b3["G3c_crystal_and_threading"]["summary"],
        "output_digests": {
            "block1_isolated_physics.json": b1_sha,
            "block2_nonblind_regression.json": b2_sha,
            "block3_blind_packing.json": b3_sha,
        },
    }
    sum_sha = write_sealed_json(out_dir, "summary.json", summary)

    source_obj = {
        "schema": "rung31_stageB3_source_v1_1",
        "git": gi,
        "pre_run_bundle_sha256": bundle_sha,
        "pre_run_bundle_files": bundle_map,
        "pinned_upstream_sha256": upstream_digests,
        "lean_receipt": lean_info,
        "trans_nma_bb_sigma_el": bb_all,
        "ss_morse_params": {"living": ss_liv, "frozen": ss_frz},
        "interfacial_water_scales": water_scales,
        "output_digests": {
            "block1_isolated_physics.json": b1_sha,
            "block2_nonblind_regression.json": b2_sha,
            "block3_blind_packing.json": b3_sha,
            "summary.json": sum_sha,
        },
    }
    write_sealed_json(out_dir, "source.json", source_obj)
    print(f"[Stage B.3] DONE in {time.time() - t0:.1f}s -> {out_dir}", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Rung 31 Stage B.2 — Full-Energy Continuous-Torsion Living Side-Chain Packing &
Gentle Local `SO(3)` Backrub Backbone Adjustment (`v1.1.0`)
(`docs/audits/full-energy-continuous-packing-backrub/`).

Zero continuous fitted parameters, zero neural networks / ML, zero empirical rotamer,
Ramachandran, or max-ASA tables, zero `SSBOND` header peeking, and strictly living
`CliffordCLR` (`dK/dt != 0`) paired transparently against single-factor controls:
  - Packing (12 arms): rigid `clash_3k` & `b1_uncapped_3k`, continuous `clash_cont`,
    `clash_soft_cont`, `np_only_cont_liv`, `born_unc_cont_liv`, `born_occl_cont_liv`,
    `born_occl_cont_same_pol_ctrl` (`pure_same`), `born_cap_cont_liv`, `lin_comp_cont_liv`,
    single-factor `born_occl_cont_frz_clr_liv_tab` (`dK/dt = 0` + living tables), and
    full self-consistent `born_occl_cont_frz` (`dK/dt = 0` + frozen tables).
  - Local `SO(3)` Backrub (6 arms on both native & perturbed backbones): `clash_only`,
    `clash_soft`, `bb_hb_only`, `living_born_occl`, single-factor `frozen_clr_liv_tab`,
    and full `frozen_born_occl`.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import itertools
import json
import math
from pathlib import Path
import shutil
from statistics import fmean, median
import subprocess
import sys
import time
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.special import i0, i1

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
LP_DIR = REPO_ROOT / "experiments" / "lattice_physics"
for _p in (str(TOOLS_DIR), str(LP_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import amino_chemistry as ac
import coupled_living_gauss_born_polar_lattice as sb1
import hydration_zero_point as hzp
import maxwell_source_polar_compensated_transfer as sa8
import signed_amphipathic_living_transfer as sa7
import smooth_dielectric_allatom as sda

AA_ORDER_20 = list(sb1.AA_ORDER_20)
AA_TO_CODE = dict(sb1.AA_TO_CODE)
SC_ATOM_NAMES = dict(sb1.SC_ATOM_NAMES)
SC_POLAR_META = dict(sb1.SC_POLAR_META)

STAGEB1_DOC = sb1.OUT_DOC_DEFAULT
OUT_DOC_DEFAULT = REPO_ROOT / "docs" / "audits" / "full-energy-continuous-packing-backrub"

PDB_B1_DIR = sb1.PDB_10_B1_DIR
PANEL_B1_PIDS = sb1.PANEL_10_B1_PIDS

PDB_B2_DIR = LP_DIR / "data" / "pdb_stageB2_blind10_xray_v1"
PANEL_B2_PIDS = ("1lwb", "1y0m", "1zvg", "2cg7", "2frg", "2pne", "3s0a", "5ilu", "6dga", "6elm")

BACKRUB_PERTURB_SEED_BASE = 5101
BACKRUB_PERTURB_SIGMA_DEG = 12.0

# Exact 101 immutable pinned upstream inputs (85 Stage B.1 + 6 sealed Stage B.1 JSONs + 10 blind B.2 PDBs)
UPSTREAM_PINS: Dict[str, str] = {
    **sb1.UPSTREAM_PINS,
    "docs/audits/coupled-living-gauss-born-polar-lattice/source.json":
        "d883599d10bc764cde5534902602b878dd16dd621336376ce7eba133bdf976ed",
    "docs/audits/coupled-living-gauss-born-polar-lattice/block1_gauss_born_clr_physics.json":
        "fff8b293eed57bd118a59f40d8f50c0574510860cc4e927141cc96744539cad9",
    "docs/audits/coupled-living-gauss-born-polar-lattice/block2_maxstress_tess_split.json":
        "716f17edcb136b53e76d0a8d92787c20da4b5567921e26dc67056a48f222a83d",
    "docs/audits/coupled-living-gauss-born-polar-lattice/block3_phase5_regression.json":
        "8842fc993215bf14aaed1fbe0ce9fa0a52efc001f3ef8b3abff8abd4caefd1e3",
    "docs/audits/coupled-living-gauss-born-polar-lattice/block4_blind_xray10.json":
        "5b1065884e59fba68dd4c2e0722a2c1e54bd42877c54d3851c3ff1effe91af69",
    "docs/audits/coupled-living-gauss-born-polar-lattice/summary.json":
        "743a11e204ee37620afd6a6a725835f7b1668615c4e2024b3d7f86cdfdc21961",
    "experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/pdb_00001lwb.pdb.gz":
        "235d4aaf2fe11e2f2dd090b5920fcc825f4ab98ef5d21ec845a565d0f1452e97",
    "experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/pdb_00001y0m.pdb.gz":
        "357fe9293d33e4222a93a7f00e7e9da36388b85aecebe7b0d8090e6cd7cbdca2",
    "experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/pdb_00001zvg.pdb.gz":
        "7c805cec407906ee67f36138616068b0a1a529c73a6cea65e6dd5bd71d2a3c96",
    "experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/pdb_00002cg7.pdb.gz":
        "cefa8b28b061138931859f0085ac6ca2849d828a282a13d68c9d03106b140a85",
    "experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/pdb_00002frg.pdb.gz":
        "9cde921593555d8f56248f982d110ba59cb54cdff309bc4e854e092cbb3b81e3",
    "experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/pdb_00002pne.pdb.gz":
        "6699d6c4cd2d85fd8c97eca9a3638332bc3cd92ab5c57140573ade3dbfa95947",
    "experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/pdb_00003s0a.pdb.gz":
        "b17adffefd9c7640c8b40e5c4fd4f11eb7d181b430ca17863278a54deb7b6cf8",
    "experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/pdb_00005ilu.pdb.gz":
        "e6a1038ca9c4a17738b84a65465d141fd311fd8d75a1812bd8c5af01c1c43ffc",
    "experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/pdb_00006dga.pdb.gz":
        "1e4713d7af5b2dbd5b0679842925a1e89beb60cc4626fbe099212a85b66ec5ad",
    "experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/pdb_00006elm.pdb.gz":
        "53c3a2259760e41cca098a71739a0677573e1d73aa5e7ceabe209c441586ad77",
}

LOCKED_STAGEB2_FILES: Tuple[str, ...] = (
    "docs/audits/full-energy-continuous-packing-backrub/protocol.md",
    "docs/audits/full-energy-continuous-packing-backrub/axioms.txt",
    "Tools/FullEnergyContinuousPackingBackrub.lean",
    "Tools/full_energy_continuous_packing_backrub.py",
    "Tools/check_full_energy_continuous_packing_backrub.py",
    "Tools/test_full_energy_continuous_packing_backrub.py",
    "experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/MANIFEST.json",
)

# 12 Packing Arms: (arm_name, clr_mode, table_mode, mech, continuous_chi, pair_filter)
PACK_ARMS: Tuple[Tuple[str, str, str, str, bool, str], ...] = (
    ("clash_3k", "living", "living", "clash_only", False, "comp"),
    ("b1_uncapped_3k", "living", "living", "b1_uncapped", False, "comp"),
    ("clash_cont", "living", "living", "clash_only", True, "comp"),
    ("clash_soft_cont", "living", "living", "clash_soft", True, "comp"),
    ("np_only_cont_liv", "living", "living", "np_only", True, "comp"),
    ("born_unc_cont_liv", "living", "living", "born_unc", True, "comp"),
    ("born_occl_cont_liv", "living", "living", "born_occl", True, "comp"),
    ("born_occl_cont_same_pol_ctrl", "living", "living", "born_occl", True, "pure_same"),
    ("born_cap_cont_liv", "living", "living", "born_cap_hb", True, "comp"),
    ("lin_comp_cont_liv", "living", "living", "lin_comp", True, "comp"),
    ("born_occl_cont_frz_clr_liv_tab", "frozen", "living", "born_occl", True, "comp"),
    ("born_occl_cont_frz", "frozen", "frozen", "born_occl", True, "comp"),
)

# 6 Backrub Arms: (arm_name, clr_mode, table_mode)
BACKRUB_ARMS: Tuple[Tuple[str, str, str], ...] = (
    ("clash_only", "living", "living"),
    ("clash_soft", "living", "living"),
    ("bb_hb_only", "living", "living"),
    ("living_born_occl", "living", "living"),
    ("frozen_clr_liv_tab", "frozen", "living"),
    ("frozen_born_occl", "frozen", "frozen"),
)


# =============================================================================
# Core Exact Geometry, Quadrature & FastExactCLR Helpers
# =============================================================================

def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def canonical_json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n").encode("utf-8")


def write_json_with_sha256(path: Path, obj: Any) -> str:
    data = canonical_json_bytes(obj)
    path.write_bytes(data)
    digest = sha256_bytes(data)
    path.with_name(path.name + ".sha256").write_text(f"{digest}  {path.name}\n", encoding="utf-8")
    return digest


def _git_info() -> Tuple[str, bool]:
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True).strip()
    st = subprocess.check_output(["git", "status", "--porcelain"], cwd=REPO_ROOT, text=True).strip()
    return head, bool(st)


def _exact_signflip_p_greater(vals: Sequence[float]) -> float:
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


def geodesic_icosahedron(subdiv: int = 2) -> np.ndarray:
    """Exact reflection-symmetric 162-vertex geodesic icosahedron (subdiv=2)."""
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    verts = [
        (-1, phi, 0), (1, phi, 0), (-1, -phi, 0), (1, -phi, 0),
        (0, -1, phi), (0, 1, phi), (0, -1, -phi), (0, 1, -phi),
        (phi, 0, -1), (phi, 0, 1), (-phi, 0, -1), (-phi, 0, 1),
    ]
    verts = [np.array(v, dtype=np.float64) / math.sqrt(1.0 + phi * phi) for v in verts]
    faces = [
        (0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11),
        (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
        (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9),
        (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1),
    ]
    for _ in range(subdiv):
        mid_cache: Dict[Tuple[int, int], int] = {}
        new_faces = []

        def _mid(a: int, b: int) -> int:
            key = (min(a, b), max(a, b))
            if key not in mid_cache:
                v = verts[a] + verts[b]
                v /= np.linalg.norm(v)
                mid_cache[key] = len(verts)
                verts.append(v)
            return mid_cache[key]

        for a, b, c in faces:
            ab, bc, ca = _mid(a, b), _mid(b, c), _mid(c, a)
            new_faces.extend([(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)])
        faces = new_faces
    return np.asarray(verts, dtype=np.float64)


U162 = geodesic_icosahedron(2)


class FastExactCLR:
    """Exact (< 1e-13 vs 120-step bisection across all s in (s_crit, 1], including near-critical)
    O(1) evaluator for clr_hbond_satisfaction."""
    def __init__(self, r_b: float, c_b: float, k_b: float, v_b: float, n_grid: int = 2048):
        self.r_b = float(r_b)
        self.c_b = float(c_b)
        self.k_b = float(k_b)
        self.v_b = float(v_b)
        self.s_crit = 4.0 / (self.r_b * self.c_b)
        self.log_i0_kb = math.log(float(i0(self.k_b)))
        self.kb2_r = (self.k_b * self.k_b) / self.r_b
        self.n_grid = n_grid
        self.s_grid = np.linspace(self.s_crit + 1e-12, 1.0, n_grid)
        self.k_grid = np.array([hzp._solve_clr_eq(self.c_b * float(s), self.r_b) for s in self.s_grid], dtype=np.float64)
        self.ds = (1.0 - (self.s_crit + 1e-12)) / (n_grid - 1)
        self.inv_ds = 1.0 / self.ds
        self.near_crit_band = 3.0 * self.ds

    def eval(self, s: float, mode: str) -> float:
        if s <= 0.0:
            return 0.0
        if mode == "frozen":
            v_loc = self.kb2_r - (self.c_b * s) * self.log_i0_kb
            if v_loc >= 0.0:
                return 0.0
            h = v_loc / self.v_b
            return 1.0 if h > 1.0 else (0.0 if h < 0.0 else h)
        if s <= self.s_crit:
            return 0.0
        if s >= 1.0:
            return 1.0
        # Exact bisection in the near-critical pitchfork boundary band (first 3 grid cells)
        if (s - self.s_crit) < self.near_crit_band:
            return float(sa8.clr_hbond_satisfaction(s, self.r_b, self.c_b, self.k_b, self.v_b, mode))
        pos = (s - (self.s_crit + 1e-12)) * self.inv_ds
        idx = int(pos)
        if idx >= self.n_grid - 1:
            k = float(self.k_grid[-1])
        elif idx < 0:
            k = float(self.k_grid[0])
        else:
            frac = pos - idx
            k = float(self.k_grid[idx] * (1.0 - frac) + self.k_grid[idx + 1] * frac)
        c_loc = self.c_b * s
        inv_r = 2.0 / self.r_b
        for _ in range(3):
            if k <= 1e-12:
                return float(sa8.clr_hbond_satisfaction(s, self.r_b, self.c_b, self.k_b, self.v_b, mode))
            rg = float(i1(k) / i0(k))
            f = c_loc * rg - inv_r * k
            df = c_loc * (1.0 - rg * rg - rg / k) - inv_r
            if abs(df) < 1e-15:
                break
            k -= f / df
        if k <= 0.0:
            return float(sa8.clr_hbond_satisfaction(s, self.r_b, self.c_b, self.k_b, self.v_b, mode))
        v_loc = (k * k) / self.r_b - c_loc * math.log(float(i0(k)))
        if v_loc >= 0.0:
            return 0.0
        h = v_loc / self.v_b
        return 1.0 if h > 1.0 else (0.0 if h < 0.0 else h)


def res_intrinsic_frame(bb_i: np.ndarray) -> np.ndarray:
    """Intrinsic orthonormal 3x3 frame for residue i (N, CA, C): exact SE(3)-equivariant & z-refl compatible."""
    e1 = sb1._unit(bb_i[2] - bb_i[1])
    v = bb_i[0] - bb_i[1]
    e2 = sb1._unit(v - float(np.dot(v, e1)) * e1)
    e3 = np.cross(e1, e2)
    return np.stack([e1, e2, e3], axis=0)


def geodesic_sasa_atom(ci: np.ndarray, Ri: float, P_nbr: np.ndarray, R_nbr: np.ndarray, U_rot: np.ndarray) -> float:
    full_area = 4.0 * math.pi * Ri * Ri
    if len(R_nbr) == 0:
        return full_area
    sp = ci[None, :] + Ri * U_rot
    d2 = np.sum((sp[:, None, :] - P_nbr[None, :, :]) ** 2, axis=-1)
    cov = np.any(d2 < (R_nbr * R_nbr)[None, :], axis=1)
    return full_area * float(np.mean(~cov))


def geodesic_self_sasa(bb_i: np.ndarray, sc_xyz: np.ndarray, sc_rp: np.ndarray, bb_rp: np.ndarray, U_rot: np.ndarray) -> np.ndarray:
    m = len(sc_rp)
    if m == 0:
        return np.zeros(0, dtype=np.float64)
    loc_pts = np.vstack([bb_i, sc_xyz])
    loc_rad = np.concatenate([bb_rp, sc_rp])
    loc_idx = np.arange(4 + m)
    out = np.empty(m, dtype=np.float64)
    for k in range(m):
        j_loc = 4 + k
        Ri = float(sc_rp[k])
        ci = sc_xyz[k]
        ds = np.linalg.norm(loc_pts - ci[None, :], axis=1)
        nbr = np.flatnonzero((ds < (Ri + loc_rad)) & (loc_idx != j_loc))
        out[k] = geodesic_sasa_atom(ci, Ri, loc_pts[nbr], loc_rad[nbr], U_rot)
    return out


def exact_self_sasa_atom(k: int, bb_i: np.ndarray, sc_xyz: np.ndarray, sc_rp: np.ndarray, bb_rp: np.ndarray) -> float:
    loc_pts = np.vstack([bb_i, sc_xyz])
    loc_rad = np.concatenate([bb_rp, sc_rp])
    j_loc = 4 + k
    Ri = float(sc_rp[k])
    ci = sc_xyz[k]
    ds = np.linalg.norm(loc_pts - ci[None, :], axis=1)
    nbr = np.flatnonzero((ds < (Ri + loc_rad)) & (np.arange(len(loc_rad)) != j_loc))
    return float(Ri * Ri * ac.exact_exposed_solid_angle_nbrs(ci, Ri, loc_pts[nbr], loc_rad[nbr]))


def exact_self_sasa_all(bb_i: np.ndarray, sc_xyz: np.ndarray, sc_rp: np.ndarray, bb_rp: np.ndarray) -> np.ndarray:
    m = len(sc_rp)
    if m == 0:
        return np.zeros(0, dtype=np.float64)
    loc_pts = np.vstack([bb_i, sc_xyz])
    loc_rad = np.concatenate([bb_rp, sc_rp])
    loc_idx = np.arange(4 + m)
    out = np.empty(m, dtype=np.float64)
    for k in range(m):
        j_loc = 4 + k
        Ri = float(sc_rp[k])
        ci = sc_xyz[k]
        ds = np.linalg.norm(loc_pts - ci[None, :], axis=1)
        nbr = np.flatnonzero((ds < (Ri + loc_rad)) & (loc_idx != j_loc))
        out[k] = float(Ri * Ri * ac.exact_exposed_solid_angle_nbrs(ci, Ri, loc_pts[nbr], loc_rad[nbr]))
    return out


U162_MAX_CHORD_SAFE = 0.22  # strict upper bound on U162 covering chord on unit sphere (exact spherical Voronoi max = 0.18843)


def matched_hybrid_sasa_pair(
    ci: np.ndarray,
    Ri: float,
    P_nbr: np.ndarray,
    R_nbr: np.ndarray,
    U_rot: np.ndarray,
    sa_geo: float,
    get_exact_sa: Callable[[], float],
    use_exact_buried_fallback: bool = True,
) -> Tuple[float, float]:
    """Matched folded + isolated SASA: uses intrinsic-frame 162-pt geodesic for BOTH when b <= 0.85
    (or non-polar-site atoms), and switches BOTH folded exposure and isolated self-exposure to
    100% exact analytical Gauss-Bonnet for polar heteroatom sites (`SC_POLAR_META`) whenever
    geodesic burial exceeds 0.85 (`fa_geo < 0.15 * sa_geo`). Includes an exact triangle-inequality
    zero-exposure certificate (`||p_m - c_k|| <= R_k - 0.22*Ri` for all 162 vertices -> exact 0.0
    exposed solid angle) so completely buried core atoms skip O(m^2) circle-intersection loops with
    strictly zero error."""
    full_area = 4.0 * math.pi * Ri * Ri
    if len(R_nbr) == 0:
        return full_area, sa_geo
    sp = ci[None, :] + Ri * U_rot
    d2 = np.sum((sp[:, None, :] - P_nbr[None, :, :]) ** 2, axis=-1)
    cov = np.any(d2 < (R_nbr * R_nbr)[None, :], axis=1)
    fa_geo = full_area * float(np.mean(~cov))
    if use_exact_buried_fallback and sa_geo > 1e-6 and fa_geo < 0.15 * sa_geo:
        if fa_geo == 0.0:
            rm = np.maximum(0.0, R_nbr - U162_MAX_CHORD_SAFE * Ri)
            if np.all(np.any(d2 <= (rm * rm)[None, :], axis=1)):
                return 0.0, float(get_exact_sa())
        fa_ex = float(Ri * Ri * ac.exact_exposed_solid_angle_nbrs(ci, Ri, P_nbr, R_nbr))
        sa_ex = float(get_exact_sa())
        return fa_ex, sa_ex
    return fa_geo, sa_geo


def rodrigues_rotate(pts: np.ndarray, origin: np.ndarray, axis_u: np.ndarray, deg: float) -> np.ndarray:
    th = math.radians(deg)
    c, s = math.cos(th), math.sin(th)
    v = pts - origin[None, :]
    dot = np.sum(v * axis_u[None, :], axis=-1, keepdims=True)
    return origin[None, :] + v * c + np.cross(axis_u[None, :], v) * s + axis_u[None, :] * dot * (1.0 - c)


def apply_backrub_to_bb(bb: np.ndarray, i: int, deg: float) -> np.ndarray:
    """Exact local SO(3) Backrub rotation of {C_{i-1},O_{i-1},N_i,CA_i,C_i,O_i,N_{i+1}} around CA_{i-1}--CA_{i+1}."""
    out = bb.copy()
    if i <= 0 or i >= len(bb) - 1 or abs(deg) < 1e-12:
        return out
    orig = bb[i - 1, 1]
    axis = sb1._unit(bb[i + 1, 1] - orig)
    seg = np.stack([bb[i - 1, 2], bb[i - 1, 3], bb[i, 0], bb[i, 1], bb[i, 2], bb[i, 3], bb[i + 1, 0]], axis=0)
    rot = rodrigues_rotate(seg, orig, axis, deg)
    out[i - 1, 2], out[i - 1, 3] = rot[0], rot[1]
    out[i, 0], out[i, 1], out[i, 2], out[i, 3] = rot[2], rot[3], rot[4], rot[5]
    out[i + 1, 0] = rot[6]
    return out


def perturb_bb_backrub(bb: np.ndarray, seed: int, sigma_deg: float = BACKRUB_PERTURB_SIGMA_DEG) -> np.ndarray:
    """Deterministic local Backrub perturbation (exact backbone covalent bond lengths!)."""
    rng = np.random.default_rng(seed)
    out = bb.copy()
    for i in range(1, len(bb) - 1):
        out = apply_backrub_to_bb(out, i, float(np.clip(rng.normal(0.0, sigma_deg), -20.0, 20.0)))
    return out


def kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> float:
    pc = P - P.mean(axis=0)
    qc = Q - Q.mean(axis=0)
    U, _, Vt = np.linalg.svd(pc.T @ qc)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = Vt.T @ U.T
    return float(math.sqrt(np.mean(np.sum(((pc @ R.T) - qc) ** 2, axis=-1))))


def _hinge_n_ca_c_strain_deg(bb_cur: np.ndarray, bb_ref: np.ndarray) -> Tuple[float, float]:
    """Mean and max |N-CA-C angle(bb_cur) - N-CA-C angle(bb_ref)| in degrees across all residues."""
    diffs = []
    for i in range(len(bb_cur)):
        c0 = float(np.clip(np.dot(sb1._unit(bb_ref[i, 0] - bb_ref[i, 1]), sb1._unit(bb_ref[i, 2] - bb_ref[i, 1])), -1.0, 1.0))
        c1 = float(np.clip(np.dot(sb1._unit(bb_cur[i, 0] - bb_cur[i, 1]), sb1._unit(bb_cur[i, 2] - bb_cur[i, 1])), -1.0, 1.0))
        diffs.append(abs(math.degrees(math.acos(c1)) - math.degrees(math.acos(c0))))
    return (float(fmean(diffs)) if diffs else 0.0), (float(max(diffs)) if diffs else 0.0)


def _site_order_key(site: Dict[str, Any]) -> Tuple[int, int]:
    """Exact total site order matching sb1.build_polar_sites (res, N=0 < O=1 < sc_k+2)."""
    sk = int(site["sc_k"])
    sub = 0 if sk == -1 else (1 if sk == -2 else 2 + sk)
    return (int(site["res"]), sub)


def _build_canonical_pair_edge(
    pa: Dict[str, Any],
    pb: Dict[str, Any],
    rv_el: Dict[str, float],
    r_xh: Dict[str, float],
    two_rw: float,
    u_crit: float,
    s_crit: float,
    pair_filter: str = "comp",
) -> Optional[Tuple[bool, float, Optional[Tuple[bool, float, float, float, bool, float]]]]:
    """Canonical pair edge evaluator matching sealed sb1.solve_directed_clr_network lines 360-420.
    Returns `(is_valid_soft_pair, d_eff_cut, directed_edge_or_None)` where `directed_edge_or_None` is
    `(a_is_donor, s_p, s_st, g_ab, is_sb, d)` when `s_st > s_crit` and `s_p > 1e-12`, strictly
    selecting ONE directed H-bond for amphiprotic pairs via sb1's exact tie-breaking rule."""
    if abs(int(pa["res"]) - int(pb["res"])) < 2:
        return None
    if pair_filter == "pure_same":
        a_pd = (pa["vd"] > 0 and pa["va"] == 0)
        b_pd = (pb["vd"] > 0 and pb["va"] == 0)
        a_pa = (pa["va"] > 0 and pa["vd"] == 0)
        b_pa = (pb["va"] > 0 and pb["vd"] == 0)
        if not ((a_pd and b_pd) or (a_pa and b_pa)):
            return None
        can_ab, can_ba = True, False
    else:
        can_ab = (pa["vd"] > 0 and pb["va"] > 0)
        can_ba = (pb["vd"] > 0 and pa["va"] > 0)
        if not (can_ab or can_ba):
            return None

    dv = pb["xyz"] - pa["xyz"]
    d2 = float(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2])
    d_lo = rv_el[pa["el"]] + rv_el[pb["el"]]
    d_cut = d_lo + two_rw * u_crit + 1e-9
    if d2 >= d_cut * d_cut:
        return None
    d = math.sqrt(d2)
    rhat = dv / max(d, 1e-12)
    mu_a = float(np.dot(pa["u"], rhat))
    mu_b = float(np.dot(pb["u"], -rhat))
    g_ab = sb1.orbital_cone_align(mu_a, pa["mu0"]) * sb1.orbital_cone_align(mu_b, pb["mu0"])
    if g_ab <= 1e-12:
        return None

    ka_ord = _site_order_key(pa)
    kb_ord = _site_order_key(pb)

    if pair_filter == "pure_same":
        # Match sb1 line 400: lower canonical site index is `a`, higher is `b`
        p_lo, p_hi = (pa, pb) if ka_ord < kb_ord else (pb, pa)
        d_min = r_xh.get(p_lo["el"], r_xh["N"]) + rv_el[p_hi["el"]]
        d_eff_cut = d_lo - g_ab * (d_lo - d_min)
        s_st = sb1.stretch_switch(d, d_lo, two_rw)
        if s_st <= s_crit:
            return (True, d_eff_cut, None)
        s_p = sb1.pauli_onset_switch(d, d_min, 0.5 * (d_min + d_lo))
        if s_p <= 1e-12:
            return (True, d_eff_cut, None)
        return (True, d_eff_cut, (ka_ord < kb_ord, s_p, s_st, g_ab, False, d))

    dmins = []
    if can_ab:
        dmins.append(r_xh[pa["el"]] + rv_el[pb["el"]])
    if can_ba:
        dmins.append(r_xh[pb["el"]] + rv_el[pa["el"]])
    d_eff_cut = d_lo - g_ab * (d_lo - min(dmins))
    s_st = sb1.stretch_switch(d, d_lo, two_rw)
    if s_st <= s_crit:
        return (True, d_eff_cut, None)

    is_sb = (pa["pos"] and pb["neg"]) or (pa["neg"] and pb["pos"])
    cands: List[Tuple[float, float, Tuple[int, int], bool, float]] = []
    if can_ab:
        dm_ab = r_xh[pa["el"]] + rv_el[pb["el"]]
        sp_ab = sb1.pauli_onset_switch(d, dm_ab, 0.5 * (dm_ab + d_lo))
        if sp_ab > 1e-12:
            cands.append((sp_ab * s_st, mu_a - mu_b, ka_ord, True, sp_ab))
    if can_ba:
        dm_ba = r_xh[pb["el"]] + rv_el[pa["el"]]
        sp_ba = sb1.pauli_onset_switch(d, dm_ba, 0.5 * (dm_ba + d_lo))
        if sp_ba > 1e-12:
            cands.append((sp_ba * s_st, mu_b - mu_a, kb_ord, False, sp_ba))
    if not cands:
        return (True, d_eff_cut, None)
    _, _, _, a_is_donor, s_p_win = max(cands, key=lambda t: (round(t[0], 12), round(t[1], 12), -t[2][0], -t[2][1]))
    return (True, d_eff_cut, (a_is_donor, s_p_win, s_st, g_ab, is_sb, d))


def _solve_clr_edges_fast(
    n_sites: int,
    vd_arr: np.ndarray,
    va_arr: np.ndarray,
    raw_edges: List[Tuple[int, int, float, float, float, bool, float]],
    fast_clr: FastExactCLR,
    mode: str,
    pair_filter: str = "comp",
    max_iter: int = 400,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Exact fixed-point coupled CliffordCLR solver matching sb1.solve_directed_clr_network
    (`max_iter = 400`, damping `0.85/0.15`, convergence tolerance `1e-11`)."""
    n_e = len(raw_edges)
    if n_e == 0:
        return np.zeros(0), np.zeros(n_sites), np.zeros(n_sites), 0.0
    cap_tot = np.maximum(vd_arr + va_arr, 1.0)
    h = np.empty(n_e, dtype=np.float64)
    for idx, (_, _, s_p, s_st, g_ab, _, _) in enumerate(raw_edges):
        h[idx] = s_p * g_ab * fast_clr.eval(s_st, mode)
    fp_res = 0.0

    if pair_filter == "pure_same":
        ld_t = np.zeros(n_sites, dtype=np.float64)
        for idx, (a, b, _, _, _, _, _) in enumerate(raw_edges):
            ld_t[a] += h[idx]
            ld_t[b] += h[idx]
        if np.any(ld_t > cap_tot + 1e-12):
            for _ in range(max_iter):
                phi = np.where(ld_t > cap_tot, cap_tot / np.maximum(ld_t, 1e-12), 1.0)
                max_df = 0.0
                for idx, (a, b, s_p, s_st, g_ab, _, _) in enumerate(raw_edges):
                    hn = s_p * g_ab * fast_clr.eval(s_st * math.sqrt(phi[a] * phi[b]), mode)
                    df = abs(hn - h[idx])
                    if df > max_df:
                        max_df = df
                    h[idx] = 0.85 * h[idx] + 0.15 * hn
                fp_res = max_df
                if fp_res < 1e-11:
                    break
                ld_t.fill(0.0)
                for idx, (a, b, _, _, _, _, _) in enumerate(raw_edges):
                    ld_t[a] += h[idx]
                    ld_t[b] += h[idx]
            ld_t.fill(0.0)
            for idx, (a, b, _, _, _, _, _) in enumerate(raw_edges):
                ld_t[a] += h[idx]
                ld_t[b] += h[idx]
            for idx, (a, b, _, _, _, _, _) in enumerate(raw_edges):
                sc = 1.0
                if ld_t[a] > cap_tot[a] and ld_t[a] > 1e-12:
                    sc = min(sc, cap_tot[a] / ld_t[a])
                if ld_t[b] > cap_tot[b] and ld_t[b] > 1e-12:
                    sc = min(sc, cap_tot[b] / ld_t[b])
                h[idx] *= sc
            ld_t.fill(0.0)
            for idx, (a, b, _, _, _, _, _) in enumerate(raw_edges):
                ld_t[a] += h[idx]
                ld_t[b] += h[idx]
        load_tot = np.minimum(ld_t, cap_tot)
        I_val = np.minimum(1.0, load_tot / cap_tot)
        exch = np.zeros(n_sites, dtype=np.float64)
        for idx, (a, b, _, _, _, _, _) in enumerate(raw_edges):
            exch[a] += 0.5 * h[idx]
            exch[b] += 0.5 * h[idx]
        return h, I_val, exch, float(fp_res)

    ld_d = np.zeros(n_sites, dtype=np.float64)
    ld_a = np.zeros(n_sites, dtype=np.float64)
    for idx, (di, ai, _, _, _, _, _) in enumerate(raw_edges):
        ld_d[di] += h[idx]
        ld_a[ai] += h[idx]
    if np.any((vd_arr > 0) & (ld_d > vd_arr + 1e-12)) or np.any((va_arr > 0) & (ld_a > va_arr + 1e-12)):
        for _ in range(max_iter):
            phi_d = np.where((vd_arr > 0) & (ld_d > vd_arr), vd_arr / np.maximum(ld_d, 1e-12), 1.0)
            phi_a = np.where((va_arr > 0) & (ld_a > va_arr), va_arr / np.maximum(ld_a, 1e-12), 1.0)
            max_df = 0.0
            for idx, (di, ai, s_p, s_st, g_ab, _, _) in enumerate(raw_edges):
                hn = s_p * g_ab * fast_clr.eval(s_st * math.sqrt(phi_d[di] * phi_a[ai]), mode)
                df = abs(hn - h[idx])
                if df > max_df:
                    max_df = df
                h[idx] = 0.85 * h[idx] + 0.15 * hn
            fp_res = max_df
            if fp_res < 1e-11:
                break
            ld_d.fill(0.0)
            ld_a.fill(0.0)
            for idx, (di, ai, _, _, _, _, _) in enumerate(raw_edges):
                ld_d[di] += h[idx]
                ld_a[ai] += h[idx]
        ld_d.fill(0.0)
        ld_a.fill(0.0)
        for idx, (di, ai, _, _, _, _, _) in enumerate(raw_edges):
            ld_d[di] += h[idx]
            ld_a[ai] += h[idx]
        for idx, (di, ai, _, _, _, _, _) in enumerate(raw_edges):
            sc = 1.0
            if ld_d[di] > vd_arr[di] and ld_d[di] > 1e-12:
                sc = min(sc, vd_arr[di] / ld_d[di])
            if ld_a[ai] > va_arr[ai] and ld_a[ai] > 1e-12:
                sc = min(sc, va_arr[ai] / ld_a[ai])
            h[idx] *= sc
        ld_d.fill(0.0)
        ld_a.fill(0.0)
        for idx, (di, ai, _, _, _, _, _) in enumerate(raw_edges):
            ld_d[di] += h[idx]
            ld_a[ai] += h[idx]
    load_tot = np.minimum(ld_d, vd_arr) + np.minimum(ld_a, va_arr)
    I_val = np.minimum(1.0, load_tot / cap_tot)
    exch = np.zeros(n_sites, dtype=np.float64)
    for idx, (di, ai, _, _, _, _, _) in enumerate(raw_edges):
        exch[di] += 0.5 * h[idx]
        exch[ai] += 0.5 * h[idx]
    return h, I_val, exch, float(fp_res)


# =============================================================================
# Full-Energy Continuous-Torsion Living Side-Chain Packer & Local Backrub
# =============================================================================

def pack_full_energy_continuous_sidechains(
    seq_names: Sequence[str],
    aa_codes: np.ndarray,
    bb_arr: np.ndarray,
    cfg: Dict[str, Any],
    tables_mode: Dict[str, Any],
    fast_clr: FastExactCLR,
    mode: str = "living",
    mech: str = "born_occl",   # 'clash_only', 'clash_soft', 'np_only', 'born_unc', 'born_occl', 'born_cap_hb', 'lin_comp'
    continuous_chi: bool = True,
    n_passes: int = 2,
    css_set: Optional[set] = None,
    pair_filter: str = "comp",
) -> Tuple[List[Tuple[float, ...]], List[List[Tuple[str, str, np.ndarray]]], float]:
    """Zero-parameter strictly-monotone Gauss-Seidel side-chain packer with matched analytical SASA
    fallback, exact single-direction finite-valence CliffordCLR (comp or pure_same control), and
    continuous chi-torsion relaxation around symmetric canonical staggered sp3/planar basins."""
    n = len(seq_names)
    rv_el = cfg["rv_el"]
    r_xh = cfg["r_xh"]
    r_w = cfg["r_w"]
    r_b, c_b = cfg["r_b"], cfg["c_b"]
    e_hb0 = cfg["e_hb0"]
    k_pauli = cfg["k_pauli"]
    kappa = cfg["kappa"]
    rv_probe = {s: rv_el[s] + r_w for s in ("N", "C", "O", "S")}
    two_rw = 2.0 * r_w
    s_crit = 4.0 / (r_b * c_b)
    u_crit = math.acos(max(-1.0, min(1.0, 2.0 * s_crit - 1.0))) / math.pi
    d_pair_max = 2.0 * max(rv_el.values()) + two_rw * u_crit + 1e-6
    d2_pair_max = d_pair_max * d_pair_max

    if css_set is None:
        css_set = {idx for i, j, _ in sa7.detect_disulfides_backbone(seq_names, bb_arr) for idx in (i, j)}

    sig_np = tables_mode["sigma_np"]
    sig_el = tables_mode["sigma_el"]
    bb_r = np.array([rv_el["N"], rv_el["C"], rv_el["C"], rv_el["O"]], dtype=np.float64)
    bb_rp = np.array([rv_probe["N"], rv_probe["C"], rv_probe["C"], rv_probe["O"]], dtype=np.float64)
    bb_flat_xyz = bb_arr.reshape(-1, 3)
    bb_flat_rad = np.tile(bb_r, n)
    bb_flat_rp = np.tile(bb_rp, n)
    res_U = [U162 @ res_intrinsic_frame(bb_arr[i]) for i in range(n)]

    bb_polar: Dict[int, Dict[str, Any]] = {}
    bb_polar_list: List[Dict[str, Any]] = []
    for i, aa in enumerate(seq_names):
        if aa != "PRO":
            pt_n = bb_arr[i, 0]
            u_nh = sb1._unit(-(sb1._unit(bb_arr[i - 1, 2] - pt_n) + sb1._unit(bb_arr[i, 1] - pt_n))) if i > 0 else sb1._unit(pt_n - bb_arr[i, 1])
            st = {"res": i, "sc_k": -1, "el": "N", "xyz": pt_n, "u": u_nh, "mu0": 1.0 if i > 0 else 1.0 / 3.0, "vd": 1 if i > 0 else 3, "va": 0, "pos": (i == 0), "neg": False}
            bb_polar[4 * i] = st
            bb_polar_list.append(st)
        pt_o = bb_arr[i, 3]
        st = {"res": i, "sc_k": -2, "el": "O", "xyz": pt_o, "u": sb1._unit(pt_o - bb_arr[i, 2]), "mu0": 0.5, "vd": 0, "va": 2, "pos": False, "neg": (i == n - 1)}
        bb_polar[4 * i + 3] = st
        bb_polar_list.append(st)

    ca = bb_arr[:, 1, :]
    d2_ca = np.sum((ca[:, None, :] - ca[None, :, :]) ** 2, axis=-1)
    nbrs = [[j for j in range(n) if j != i and d2_ca[i, j] <= 484.0] for i in range(n)]

    use_polar_soft = (mech != "clash_only")
    need_sasa = (mech not in ("clash_only", "clash_soft"))
    need_hb = (mech in ("born_occl", "born_cap_hb", "lin_comp"))
    max_search_fp_res = 0.0

    def _build_one(i: int, rp: Tuple[float, ...]):
        aa = seq_names[i]
        eff = "CSS" if (aa == "CYS" and i in css_set) else aa
        anames = list(SC_ATOM_NAMES[aa])
        atoms = sda.build_sidechain_heavy_atoms(aa, bb_arr[i, 0], bb_arr[i, 1], bb_arr[i, 2], rp)
        els = [el for el, _ in atoms]
        arr = np.asarray([p for _, p in atoms], dtype=np.float64) if atoms else np.zeros((0, 3), dtype=np.float64)
        amap = {anames[k]: arr[k] for k in range(len(anames))}
        pol_i: Dict[int, Dict[str, Any]] = {}
        for k, an in enumerate(anames):
            meta = SC_POLAR_META.get((eff, an))
            if meta is None:
                continue
            vd, va, mu0, pspec, is_pos, is_neg = meta
            u_sc = sb1._unit(arr[k] - amap[pspec[0]]) if len(pspec) == 1 else sb1._unit(-(sb1._unit(amap[pspec[0]] - arr[k]) + sb1._unit(amap[pspec[1]] - arr[k])))
            pol_i[k] = {"res": i, "sc_k": k, "el": els[k], "xyz": arr[k], "u": u_sc, "mu0": mu0, "vd": vd, "va": va, "pos": is_pos, "neg": is_neg}
        return arr, pol_i

    res_rad, res_rp, res_el, res_names, res_snp, res_sel = [], [], [], [], [], []
    bb_ctx = []
    for i, aa in enumerate(seq_names):
        eff = "CSS" if (aa == "CYS" and i in css_set) else aa
        anames = list(SC_ATOM_NAMES[aa])
        atoms0 = sda.build_sidechain_heavy_atoms(aa, bb_arr[i, 0], bb_arr[i, 1], bb_arr[i, 2], sda.CANONICAL_ROTAMERS[aa][0])
        els = [el for el, _ in atoms0]
        ri = np.array([rv_el[el] for el in els], dtype=np.float64)
        rpi = np.array([rv_probe[el] for el in els], dtype=np.float64)
        snp_i = np.array([float(sig_np[eff][an]) for an in anames], dtype=np.float64) if anames else np.zeros(0)
        sel_i = np.array([float(sig_el[eff][an]) for an in anames], dtype=np.float64) if anames else np.zeros(0)
        res_rad.append(ri); res_rp.append(rpi); res_el.append(els); res_names.append(anames)
        res_snp.append(snp_i); res_sel.append(sel_i)

        sc_bb_mask, sc_sc_mask = sda.INTRA_CLASH_MASKS[aa]
        nb_res = [i] + [j for j in nbrs[i] if d2_ca[i, j] <= 256.0]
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

    def _clash_of(i: int, sc_i: np.ndarray, pol_i: Dict[int, Dict[str, Any]], cur_sc, cur_pol, nbs_ne) -> float:
        if len(sc_i) == 0:
            return 0.0
        bb_idx_loc, bb_xyz_loc, mask_loc, cut_base, sc_sc_mask = bb_ctx[i]
        ri = res_rad[i]
        d_bb = np.sqrt(np.sum((sc_i[:, None, :] - bb_xyz_loc[None, :, :]) ** 2, axis=-1))
        cut_bb = cut_base.copy() if (use_polar_soft and pol_i) else cut_base
        if use_polar_soft and pol_i:
            for k, pa in pol_i.items():
                for loc_j in np.where(d_bb[k] < d_pair_max)[0]:
                    pb = bb_polar.get(int(bb_idx_loc[loc_j]))
                    if pb is None:
                        continue
                    pe = _build_canonical_pair_edge(pa, pb, rv_el, r_xh, two_rw, u_crit, s_crit, "comp")
                    if pe is not None:
                        cut_bb[k, loc_j] = pe[1]
        e_cl = float(np.sum(np.where(mask_loc, np.maximum(0.0, 1.0 - d_bb / cut_bb), 0.0) ** 4))
        if np.any(sc_sc_mask):
            d_in = np.sqrt(np.sum((sc_i[:, None, :] - sc_i[None, :, :]) ** 2, axis=-1))
            cut_in = ri[:, None] + ri[None, :]
            e_cl += float(np.sum(np.where(sc_sc_mask, np.maximum(0.0, 1.0 - d_in / cut_in), 0.0) ** 4))
        for j in nbs_ne:
            sc_j = cur_sc[j]
            pol_j = cur_pol[j]
            d_sc = np.sqrt(np.sum((sc_i[:, None, :] - sc_j[None, :, :]) ** 2, axis=-1))
            cut_sc = ri[:, None] + res_rad[j][None, :]
            if use_polar_soft and pol_i and pol_j and abs(i - j) >= 2:
                cut_sc = cut_sc.copy()
                for ka, pa in pol_i.items():
                    for kb, pb in pol_j.items():
                        if d_sc[ka, kb] < d_pair_max:
                            pe = _build_canonical_pair_edge(pa, pb, rv_el, r_xh, two_rw, u_crit, s_crit, "comp")
                            if pe is not None:
                                cut_sc[ka, kb] = pe[1]
            e_cl += float(np.sum(np.maximum(0.0, 1.0 - d_sc / cut_sc) ** 4))
        return k_pauli * e_cl

    def _eval_atom_transfer(sa_v: float, fa_v: float, snp: float, sel: float, iv: float, ehb: float) -> float:
        if sa_v < 1e-6:
            return 0.0
        bur_a = max(0.0, sa_v - fa_v)
        b_a = max(0.0, min(1.0, bur_a / sa_v))
        e_np = -snp * bur_a
        if mech == "np_only":
            return e_np
        dg_el = max(0.0, -sel * sa_v)
        if mech == "born_unc":
            return e_np + dg_el * sb1.gauss_born_f(b_a, kappa)
        if mech == "born_occl":
            return e_np + dg_el * sb1.gauss_born_f(b_a * (1.0 - iv), kappa)
        if mech == "born_cap_hb":
            return e_np + max(0.0, dg_el * sb1.gauss_born_f(b_a, kappa) - ehb)
        if mech == "lin_comp":
            return e_np + dg_el * b_a * (1.0 - iv)
        return 0.0

    rot_idx0, _, _ = sda.pack_allatom_sidechains(aa_codes, bb_arr, cfg["atom_arm"], n_passes=1)
    cur_rp: List[Tuple[float, ...]] = [sda.CANONICAL_ROTAMERS[seq_names[i]][rot_idx0[i]] for i in range(n)]
    cur_sc: List[np.ndarray] = []
    cur_pol: List[Dict[int, Dict[str, Any]]] = []
    cur_self_geo: List[np.ndarray] = []
    cur_self_exact: List[Optional[np.ndarray]] = [None] * n
    for i in range(n):
        arr, pol = _build_one(i, cur_rp[i])
        cur_sc.append(arr)
        cur_pol.append(pol)
        cur_self_geo.append(geodesic_self_sasa(bb_arr[i], arr, res_rp[i], bb_rp, res_U[i]) if need_sasa else np.zeros(0))

    def _get_nbr_exact_sa(j: int, kj: int) -> float:
        if cur_self_exact[j] is None:
            cur_self_exact[j] = exact_self_sasa_all(bb_arr[j], cur_sc[j], res_rp[j], bb_rp)
        return float(cur_self_exact[j][kj])

    disc_cands = []
    for i, aa in enumerate(seq_names):
        disc_cands.append([(rp,) + _build_one(i, rp) for rp in sda.CANONICAL_ROTAMERS[aa]])

    for _pass in range(n_passes):
        for i in range(n):
            aa = seq_names[i]
            if len(res_rad[i]) == 0 or len(sda.CANONICAL_ROTAMERS[aa]) <= 1:
                continue
            ri = res_rad[i]
            rpi = res_rp[i]
            m_i = len(ri)
            nbs_ne = [j for j in nbrs[i] if len(cur_sc[j]) > 0]

            cand_list = [(cur_rp[i], cur_sc[i], cur_pol[i])] + disc_cands[i]
            cl_vals = [_clash_of(i, sc_c, pol_c, cur_sc, cur_pol, nbs_ne) for _, sc_c, pol_c in cand_list]

            # ALWAYS preserve the unmodified incumbent as entry 0 (strict monotonicity: zero uphill moves!)
            incumbent = (cur_rp[i], cur_sc[i], cur_pol[i], cl_vals[0])
            if continuous_chi and aa != "PRO":
                by_c1: Dict[int, List[Tuple[float, int]]] = {}
                for idx_c, (rp_c, _, _) in enumerate(cand_list):
                    if idx_c == 0:
                        continue
                    by_c1.setdefault(int(round(rp_c[0])), []).append((cl_vals[idx_c], idx_c))
                seed_idxs = [0]
                for c1_key in sorted(by_c1.keys()):
                    by_c1[c1_key].sort()
                    seed_idxs.extend(idx_c for _, idx_c in by_c1[c1_key][:3])
                relaxed_cands = [incumbent]
                for idx_c in seed_idxs:
                    rp_b, sc_b, pol_b = cand_list[idx_c]
                    cl_b = cl_vals[idx_c]
                    changed = False
                    if cl_b > 1.0:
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
                                    cl_t = _clash_of(i, sc_t, pol_t, cur_sc, cur_pol, nbs_ne)
                                    if cl_t < cl_b - 1e-9:
                                        cl_b = cl_t
                                        best_v = rp_try[d_chi]
                                        sc_b = sc_t
                                        pol_b = pol_t
                                        changed = True
                                rp_cur[d_chi] = best_v
                        rp_b = tuple(rp_cur)
                    # Do not duplicate unmodified incumbent (already entry 0); append if idx_c != 0 or relaxed
                    if idx_c != 0 or changed:
                        relaxed_cands.append((rp_b, sc_b, pol_b, cl_b))
            else:
                min_cl = min(cl_vals)
                relaxed_cands = [incumbent] + [
                    (cand_list[idx_c][0], cand_list[idx_c][1], cand_list[idx_c][2], cl_vals[idx_c])
                    for idx_c in range(1, len(cand_list))
                    if cl_vals[idx_c] <= min_cl + 60.0
                ]

            if mech in ("clash_only", "clash_soft"):
                best_rp, best_sc, best_pol, best_e = incumbent
                for rp_c, sc_c, pol_c, cl_c in relaxed_cands[1:]:
                    if cl_c < best_e - 1e-9:
                        best_rp, best_sc, best_pol, best_e = rp_c, sc_c, pol_c, cl_c
                if continuous_chi and aa != "PRO":
                    rp_cur = list(best_rp)
                    for step_d in (12.0, 6.0):
                        for d_chi in range(len(rp_cur)):
                            for sgn in (-1.0, 1.0):
                                rp_try = list(rp_cur)
                                rp_try[d_chi] += sgn * step_d
                                sc_t, pol_t = _build_one(i, tuple(rp_try))
                                cl_t = _clash_of(i, sc_t, pol_t, cur_sc, cur_pol, nbs_ne)
                                if cl_t < best_e - 1e-9:
                                    best_e = cl_t
                                    rp_cur[d_chi] = rp_try[d_chi]
                                    best_sc = sc_t
                                    best_pol = pol_t
                    best_rp = tuple(rp_cur)
                cur_rp[i] = best_rp
                cur_sc[i] = best_sc
                cur_pol[i] = best_pol
                continue

            min_cl = min(x[3] for x in relaxed_cands)
            active_cands = [incumbent] + [x for x in relaxed_cands[1:] if x[3] <= min_cl + 50.0]

            all_ci = np.vstack([x[1] for x in active_cands])
            ci_ctr = np.mean(all_ci, axis=0)
            ci_rad = float(np.max(np.linalg.norm(all_ci - ci_ctr[None, :], axis=1))) + float(np.max(rpi)) + 1.5

            sasa_cut = ci_rad + 7.5
            bb_keep = np.flatnonzero(np.linalg.norm(bb_flat_xyz - ci_ctr[None, :], axis=1) <= sasa_cut)
            env_pts_l = [bb_flat_xyz[bb_keep]]
            env_rp_l = [bb_flat_rp[bb_keep]]
            nbr_sc_slices = []
            cur_off = len(bb_keep)
            for j in nbs_ne:
                if d2_ca[i, j] <= 324.0:
                    sc_j = cur_sc[j]
                    if float(np.min(np.linalg.norm(sc_j - ci_ctr[None, :], axis=1))) <= sasa_cut:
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
            for j, st_off, lj in nbr_sc_slices:
                for kj in range(lj):
                    gidx = st_off + kj
                    Rj = float(R_env[gidx])
                    cj = P_env[gidx]
                    if float(np.linalg.norm(cj - ci_ctr)) < ci_rad + Rj + 0.05:
                        ds = np.linalg.norm(P_env - cj[None, :], axis=1)
                        nbr_f = np.flatnonzero((ds < (Rj + R_env)) & (env_idx != gidx))
                        sa_g_j = float(cur_self_geo[j][kj])
                        is_pol_j = (kj in cur_pol[j])
                        base_fa, base_sa = matched_hybrid_sasa_pair(
                            cj, Rj, P_env[nbr_f], R_env[nbr_f], res_U[j], sa_g_j,
                            lambda _j=j, _kj=kj: _get_nbr_exact_sa(_j, _kj),
                            use_exact_buried_fallback=is_pol_j,
                        )
                        aff_atoms.append((j, kj, gidx, base_fa, base_sa, nbr_f, is_pol_j))

            env_pol: List[Dict[str, Any]] = []
            env_pol_map: Dict[Tuple[int, int], int] = {}
            env_edges: List[Tuple[int, int, float, float, float, bool, float]] = []
            env_adj: List[List[int]] = []
            if need_hb:
                pol_cut = ci_rad + 8.5
                for st in bb_polar_list:
                    if float(np.linalg.norm(st["xyz"] - ci_ctr)) <= pol_cut:
                        env_pol.append(st)
                for j in nbs_ne:
                    for kj, st in cur_pol[j].items():
                        if float(np.linalg.norm(st["xyz"] - ci_ctr)) <= pol_cut:
                            env_pol_map[(j, kj)] = len(env_pol)
                            env_pol.append(st)
                ne_p = len(env_pol)
                env_adj = [[] for _ in range(ne_p)]
                ep_xyz = np.asarray([s["xyz"] for s in env_pol], dtype=np.float64) if ne_p else np.zeros((0, 3))
                if ne_p > 1:
                    for a in range(ne_p):
                        sa = env_pol[a]
                        d2_a = np.sum((ep_xyz[a + 1:] - ep_xyz[a]) ** 2, axis=-1)
                        for off_b in np.flatnonzero(d2_a < d2_pair_max):
                            b = a + 1 + int(off_b)
                            pe = _build_canonical_pair_edge(sa, env_pol[b], rv_el, r_xh, two_rw, u_crit, s_crit, pair_filter)
                            if pe is None or pe[2] is None:
                                continue
                            a_is_d, s_p, s_st, g_ab, is_sb, d = pe[2]
                            di, ai = (a, b) if a_is_d else (b, a)
                            eidx = len(env_edges)
                            env_edges.append((di, ai, s_p, s_st, g_ab, is_sb, d))
                            env_adj[a].append(eidx)
                            env_adj[b].append(eidx)
                vd_env = np.array([float(s["vd"]) for s in env_pol], dtype=np.float64)
                va_env = np.array([float(s["va"]) for s in env_pol], dtype=np.float64)
                _, base_Iv, base_exch, fp_env = _solve_clr_edges_fast(ne_p, vd_env, va_env, env_edges, fast_clr, mode, pair_filter)
                if fp_env > max_search_fp_res:
                    max_search_fp_res = fp_env

            def _score_candidate(sc_i: np.ndarray, pol_i: Dict[int, Dict[str, Any]], cl_i: float) -> Tuple[float, np.ndarray]:
                nonlocal max_search_fp_res
                e_tot = float(cl_i)
                Iv_loc = None
                exch_loc = None
                i_pol_map: Dict[int, int] = {}
                if need_hb:
                    if pol_i:
                        new_edges = []
                        touched_env = set()
                        n_i_pol = len(pol_i)
                        i_vd = np.empty(n_i_pol)
                        i_va = np.empty(n_i_pol)
                        p_local = 0
                        for ka, st in pol_i.items():
                            i_pol_map[ka] = len(env_pol) + p_local
                            i_vd[p_local] = float(st["vd"])
                            i_va[p_local] = float(st["va"])
                            if len(env_pol):
                                d2_i = np.sum((ep_xyz - st["xyz"]) ** 2, axis=-1)
                                for eb in np.flatnonzero(d2_i < d2_pair_max):
                                    pe = _build_canonical_pair_edge(st, env_pol[int(eb)], rv_el, r_xh, two_rw, u_crit, s_crit, pair_filter)
                                    if pe is None or pe[2] is None:
                                        continue
                                    a_is_d, s_p, s_st, g_ab, is_sb, d = pe[2]
                                    touched_env.add(int(eb))
                                    di = (len(env_pol) + p_local) if a_is_d else int(eb)
                                    ai = int(eb) if a_is_d else (len(env_pol) + p_local)
                                    new_edges.append((di, ai, s_p, s_st, g_ab, is_sb, d))
                            p_local += 1
                        if not new_edges:
                            Iv_loc = np.concatenate([base_Iv, np.zeros(n_i_pol)])
                            exch_loc = np.concatenate([base_exch, np.zeros(n_i_pol)]) * e_hb0
                        else:
                            comp_nodes = set(touched_env)
                            queue = list(touched_env)
                            comp_env_eids = set()
                            while queue:
                                u = queue.pop()
                                for eid in env_adj[u]:
                                    if eid not in comp_env_eids:
                                        comp_env_eids.add(eid)
                                        da, db = env_edges[eid][0], env_edges[eid][1]
                                        if da not in comp_nodes:
                                            comp_nodes.add(da)
                                            queue.append(da)
                                        if db not in comp_nodes:
                                            comp_nodes.add(db)
                                            queue.append(db)
                            comp_list = sorted(comp_nodes) + [len(env_pol) + q for q in range(n_i_pol)]
                            remap = {g: loc for loc, g in enumerate(comp_list)}
                            vd_c = np.array([vd_env[g] if g < len(env_pol) else i_vd[g - len(env_pol)] for g in comp_list], dtype=np.float64)
                            va_c = np.array([va_env[g] if g < len(env_pol) else i_va[g - len(env_pol)] for g in comp_list], dtype=np.float64)
                            sub_edges = [(remap[env_edges[eid][0]], remap[env_edges[eid][1]], env_edges[eid][2], env_edges[eid][3], env_edges[eid][4], env_edges[eid][5], env_edges[eid][6]) for eid in comp_env_eids]
                            for ne in new_edges:
                                sub_edges.append((remap[ne[0]], remap[ne[1]], ne[2], ne[3], ne[4], ne[5], ne[6]))
                            _, Iv_c, exch_c, fp_c = _solve_clr_edges_fast(len(comp_list), vd_c, va_c, sub_edges, fast_clr, mode, pair_filter)
                            if fp_c > max_search_fp_res:
                                max_search_fp_res = fp_c
                            Iv_loc = np.concatenate([base_Iv, np.zeros(n_i_pol)])
                            exch_loc = np.concatenate([base_exch, np.zeros(n_i_pol)])
                            for g, loc in remap.items():
                                Iv_loc[g] = Iv_c[loc]
                                exch_loc[g] = exch_c[loc]
                            exch_loc *= e_hb0
                    else:
                        Iv_loc = base_Iv
                        exch_loc = base_exch * e_hb0

                sa_i_geo = geodesic_self_sasa(bb_arr[i], sc_i, rpi, bb_rp, res_U[i])
                P_full = np.vstack([P_env, sc_i])
                R_full = np.concatenate([R_env, rpi])
                full_idx = np.arange(n_env + m_i)
                for ka in range(m_i):
                    g_ka = n_env + ka
                    Ri = float(rpi[ka])
                    ci = sc_i[ka]
                    ds = np.linalg.norm(P_full - ci[None, :], axis=1)
                    nbr_f = np.flatnonzero((ds < (Ri + R_full)) & (full_idx != g_ka))
                    fa_v, sa_v = matched_hybrid_sasa_pair(
                        ci, Ri, P_full[nbr_f], R_full[nbr_f], res_U[i], float(sa_i_geo[ka]),
                        lambda _ka=ka: exact_self_sasa_atom(_ka, bb_arr[i], sc_i, rpi, bb_rp),
                        use_exact_buried_fallback=(ka in pol_i),
                    )
                    sidx = i_pol_map.get(ka)
                    iv = float(Iv_loc[sidx]) if (Iv_loc is not None and sidx is not None) else 0.0
                    ehb = float(exch_loc[sidx]) if (exch_loc is not None and sidx is not None) else 0.0
                    e_tot += _eval_atom_transfer(sa_v, fa_v, float(res_snp[i][ka]), float(res_sel[i][ka]), iv, ehb)

                for j, kj, gidx, base_fa, base_sa, nbr_env_j, is_pol_j in aff_atoms:
                    Rj = float(R_env[gidx])
                    cj = P_env[gidx]
                    ds_i = np.linalg.norm(sc_i - cj[None, :], axis=1)
                    hit_i = np.flatnonzero(ds_i < (Rj + rpi))
                    if len(hit_i):
                        P_nj = np.vstack([P_env[nbr_env_j], sc_i[hit_i]]) if len(nbr_env_j) else sc_i[hit_i]
                        R_nj = np.concatenate([R_env[nbr_env_j], rpi[hit_i]]) if len(nbr_env_j) else rpi[hit_i]
                        fa_v, sa_v = matched_hybrid_sasa_pair(
                            cj, Rj, P_nj, R_nj, res_U[j], float(cur_self_geo[j][kj]),
                            lambda _j=j, _kj=kj: _get_nbr_exact_sa(_j, _kj),
                            use_exact_buried_fallback=is_pol_j,
                        )
                    else:
                        fa_v, sa_v = base_fa, base_sa
                    sidx = env_pol_map.get((j, kj))
                    iv = float(Iv_loc[sidx]) if (Iv_loc is not None and sidx is not None) else 0.0
                    ehb = float(exch_loc[sidx]) if (exch_loc is not None and sidx is not None) else 0.0
                    e_tot += _eval_atom_transfer(sa_v, fa_v, float(res_snp[j][kj]), float(res_sel[j][kj]), iv, ehb)
                return e_tot, sa_i_geo

            # Initialize directly from the unmodified incumbent (strict monotone guarantee!)
            best_rp, best_sc, best_pol, best_cl = incumbent
            best_e, best_sa = _score_candidate(best_sc, best_pol, best_cl)
            for rp_c, sc_c, pol_c, cl_c in active_cands[1:]:
                ev, sa_c = _score_candidate(sc_c, pol_c, cl_c)
                if ev < best_e - 1e-12:
                    best_e = ev
                    best_cl = cl_c
                    best_rp = rp_c
                    best_sc = sc_c
                    best_pol = pol_c
                    best_sa = sa_c

            if continuous_chi and aa != "PRO":
                rp_cur = list(best_rp)
                for step_d in (12.0, 6.0):
                    for d_chi in range(len(rp_cur)):
                        for sgn in (-1.0, 1.0):
                            rp_try = list(rp_cur)
                            rp_try[d_chi] += sgn * step_d
                            sc_t, pol_t = _build_one(i, tuple(rp_try))
                            cl_t = _clash_of(i, sc_t, pol_t, cur_sc, cur_pol, nbs_ne)
                            if cl_t > best_cl + 50.0:
                                continue
                            ev, sa_t = _score_candidate(sc_t, pol_t, cl_t)
                            if ev < best_e - 1e-12:
                                best_e = ev
                                best_cl = cl_t
                                rp_cur[d_chi] = rp_try[d_chi]
                                best_sc = sc_t
                                best_pol = pol_t
                                best_sa = sa_t
                best_rp = tuple(rp_cur)

            if best_rp != cur_rp[i]:
                cur_rp[i] = best_rp
                cur_sc[i] = best_sc
                cur_pol[i] = best_pol
                cur_self_geo[i] = best_sa
                cur_self_exact[i] = None

    sc_named = [
        [(res_names[i][k], res_el[i][k], cur_sc[i][k].copy()) for k in range(len(res_el[i]))]
        for i in range(n)
    ]
    return cur_rp, sc_named, float(max_search_fp_res)


def run_local_backrub_sweep(
    seq: Sequence[str],
    bb_init: np.ndarray,
    cur_rp: List[Tuple[float, ...]],
    css_bb: set,
    cfg: Dict[str, Any],
    tables_mode: Dict[str, Any],
    fast_clr: FastExactCLR,
    mode: str = "living",
    backrub_arm: str = "living_born_occl",  # 'clash_only', 'clash_soft', 'bb_hb_only', 'living_born_occl', 'frozen_clr_liv_tab', 'frozen_born_occl'
) -> Tuple[np.ndarray, List[List[Tuple[str, str, np.ndarray]]], float]:
    """Deterministic gentle local SO(3) Backrub sweep (+/-4 deg, +/-2 deg) preserving exact rotated-segment
    covalent bond lengths/angles and hinge CA_{i-1}, CA_{i+1} invariance, with FIXED shared environment &
    transfer cohorts across incumbent and proposals and exact packer-consistent topology clash exclusions."""
    n = len(seq)
    rv_el = cfg["rv_el"]
    r_xh = cfg["r_xh"]
    r_w = cfg["r_w"]
    r_b, c_b = cfg["r_b"], cfg["c_b"]
    k_pauli = cfg["k_pauli"]
    e_hb0 = cfg["e_hb0"]
    kappa = cfg["kappa"]
    rv_probe = {s: rv_el[s] + r_w for s in ("N", "C", "O", "S")}
    two_rw = 2.0 * r_w
    s_crit = 4.0 / (r_b * c_b)
    u_crit = math.acos(max(-1.0, min(1.0, 2.0 * s_crit - 1.0))) / math.pi
    d_pair_max = 2.0 * max(rv_el.values()) + two_rw * u_crit + 1e-6
    d2_pair_max = d_pair_max * d_pair_max
    sig_np = tables_mode["sigma_np"]
    sig_el = tables_mode["sigma_el"]
    bb_rp = np.array([rv_probe["N"], rv_probe["C"], rv_probe["C"], rv_probe["O"]], dtype=np.float64)

    use_polar_soft = (backrub_arm != "clash_only")
    use_bb_hb = (backrub_arm in ("bb_hb_only", "living_born_occl", "frozen_clr_liv_tab", "frozen_born_occl"))
    use_sc_tr = (backrub_arm in ("living_born_occl", "frozen_clr_liv_tab", "frozen_born_occl"))
    clr_mode = "frozen" if backrub_arm in ("frozen_clr_liv_tab", "frozen_born_occl") else "living"
    if mode != clr_mode:
        raise ValueError(f"Mismatched mode={mode} for backrub_arm={backrub_arm} (expected {clr_mode})")

    bb = bb_init.copy()
    max_br_fp_res = 0.0

    def _build_sc_i(bb_cur, r_idx):
        return [
            (SC_ATOM_NAMES[seq[r_idx]][k], el, pt)
            for k, (el, pt) in enumerate(sda.build_sidechain_heavy_atoms(seq[r_idx], bb_cur[r_idx, 0], bb_cur[r_idx, 1], bb_cur[r_idx, 2], cur_rp[r_idx]))
        ]

    sc = [_build_sc_i(bb, i) for i in range(n)]

    def _local_energy(bb_cur, sc_cur, center_i: int, nbr_set: List[int], tr_res_set: List[int]) -> float:
        nonlocal max_br_fp_res
        core_set = {center_i - 1, center_i, center_i + 1}
        sub_res = sorted(set(nbr_set) | set(tr_res_set) | core_set)

        st_cut_map: Dict[Tuple[Tuple[int, int], Tuple[int, int]], float] = {}
        e_bb_hb = 0.0
        sites: List[Dict[str, Any]] = []
        smap: Dict[Tuple[int, int], int] = {}
        Iv = np.zeros(0, dtype=np.float64)

        if use_polar_soft or use_bb_hb or use_sc_tr:
            for r in sub_res:
                aa = seq[r]
                eff = "CSS" if (aa == "CYS" and r in css_bb) else aa
                if aa != "PRO":
                    pt_n = bb_cur[r, 0]
                    u_nh = sb1._unit(-(sb1._unit(bb_cur[r - 1, 2] - pt_n) + sb1._unit(bb_cur[r, 1] - pt_n))) if r > 0 else sb1._unit(pt_n - bb_cur[r, 1])
                    sites.append({"res": r, "sc_k": -1, "el": "N", "xyz": pt_n, "u": u_nh, "mu0": 1.0 if r > 0 else 1.0 / 3.0, "vd": 1 if r > 0 else 3, "va": 0, "pos": (r == 0), "neg": False})
                pt_o = bb_cur[r, 3]
                sites.append({"res": r, "sc_k": -2, "el": "O", "xyz": pt_o, "u": sb1._unit(pt_o - bb_cur[r, 2]), "mu0": 0.5, "vd": 0, "va": 2, "pos": False, "neg": (r == n - 1)})
                amap = {an: pt for an, _, pt in sc_cur[r]}
                for k, (an, el, pt) in enumerate(sc_cur[r]):
                    meta = SC_POLAR_META.get((eff, an))
                    if meta is None:
                        continue
                    vd, va, mu0, pspec, ip, ineg = meta
                    u_sc = sb1._unit(pt - amap[pspec[0]]) if len(pspec) == 1 else sb1._unit(-(sb1._unit(amap[pspec[0]] - pt) + sb1._unit(amap[pspec[1]] - pt)))
                    smap[(r, k)] = len(sites)
                    sites.append({"res": r, "sc_k": k, "el": el, "xyz": pt, "u": u_sc, "mu0": mu0, "vd": vd, "va": va, "pos": ip, "neg": ineg})

            m_s = len(sites)
            s_xyz = np.asarray([s["xyz"] for s in sites], dtype=np.float64)
            raw_edges = []
            for a in range(m_s):
                sa = sites[a]
                d2_a = np.sum((s_xyz[a + 1:] - s_xyz[a]) ** 2, axis=-1)
                for off_b in np.flatnonzero(d2_a < d2_pair_max):
                    b = a + 1 + int(off_b)
                    s_b = sites[b]
                    pe = _build_canonical_pair_edge(sa, s_b, rv_el, r_xh, two_rw, u_crit, s_crit, "comp")
                    if pe is None:
                        continue
                    _, d_cut, edge_rec = pe
                    ka_key = (sa["res"], -1 if sa["sc_k"] == -1 else (-4 if sa["sc_k"] == -2 else sa["sc_k"]))
                    kb_key = (s_b["res"], -1 if s_b["sc_k"] == -1 else (-4 if s_b["sc_k"] == -2 else s_b["sc_k"]))
                    st_cut_map[(ka_key, kb_key)] = d_cut
                    st_cut_map[(kb_key, ka_key)] = d_cut
                    if (use_bb_hb or use_sc_tr) and edge_rec is not None:
                        a_is_d, s_p, s_st, g_ab, is_sb, d = edge_rec
                        di, ai = (a, b) if a_is_d else (b, a)
                        raw_edges.append((di, ai, s_p, s_st, g_ab, is_sb, d))
            if use_bb_hb or use_sc_tr:
                vd_a = np.array([float(s["vd"]) for s in sites], dtype=np.float64)
                va_a = np.array([float(s["va"]) for s in sites], dtype=np.float64)
                h_e, Iv, _, fp_br = _solve_clr_edges_fast(m_s, vd_a, va_a, raw_edges, fast_clr, clr_mode, "comp")
                if fp_br > max_br_fp_res:
                    max_br_fp_res = fp_br
                if use_bb_hb:
                    for idx_e, (di, ai, _, _, _, _, _) in enumerate(raw_edges):
                        if sites[di]["sc_k"] < 0 and sites[ai]["sc_k"] < 0:
                            if sites[di]["res"] in core_set or sites[ai]["res"] in core_set:
                                e_bb_hb += -e_hb0 * float(h_e[idx_e])

        # Topology-consistent steric clash (exact match to packer: d_seq>=2 all, d_seq==1 sc-sc & sc-bb
        # excluding PRO CD vs prev C, and d_seq==0 intra-residue via sda.INTRA_CLASH_MASKS)
        pts, rads, rids, keys = [], [], [], []
        for r in sub_res:
            for bk, sym in enumerate(("N", "C", "C", "O")):
                pts.append(bb_cur[r, bk])
                rads.append(rv_el[sym])
                rids.append(r)
                keys.append((r, -1 - bk))
            for k, (_, el, pt) in enumerate(sc_cur[r]):
                pts.append(pt)
                rads.append(rv_el[el])
                rids.append(r)
                keys.append((r, k))
        P = np.asarray(pts)
        R = np.asarray(rads)
        RID = np.asarray(rids)
        TAGS = np.array([k[1] for k in keys], dtype=np.int32)
        IS_SC = (TAGS >= 0)
        in_core = np.array([r in core_set for r in rids], dtype=bool)
        n_p = len(P)
        idx_arr = np.arange(n_p)
        tot_cl = 0.0
        for a in np.flatnonzero(in_core):
            ra = int(RID[a])
            ta = int(TAGS[a])
            d_seq = np.abs(RID - ra)
            pair_ord = (~in_core) | (idx_arr > a)
            m = ((d_seq >= 2) | ((d_seq == 1) & (IS_SC[a] | IS_SC))) & pair_ord
            # Exclude covalent PRO CD (tag=2) vs previous residue C (tag=-3)
            if ta == 2 and seq[ra] == "PRO":
                m &= ~((RID == ra - 1) & (TAGS == -3))
            elif ta == -3 and ra + 1 < n and seq[ra + 1] == "PRO":
                m &= ~((RID == ra + 1) & (TAGS == 2))
            # Include intra-residue (d_seq == 0) via sda.INTRA_CLASH_MASKS
            sc_bb_m, sc_sc_m = sda.INTRA_CLASH_MASKS[seq[ra]]
            same_r = np.flatnonzero((RID == ra) & pair_ord)
            for b in same_r:
                tb = int(TAGS[b])
                if ta >= 0 and tb < 0:
                    if sc_bb_m[ta, -1 - tb]:
                        m[b] = True
                elif ta < 0 and tb >= 0:
                    if sc_bb_m[tb, -1 - ta]:
                        m[b] = True
                elif ta >= 0 and tb >= 0:
                    if sc_sc_m[ta, tb]:
                        m[b] = True
            if not np.any(m):
                continue
            idxs = np.flatnonzero(m)
            ds = np.linalg.norm(P[idxs] - P[a], axis=1)
            cuts = R[a] + R[idxs]
            if st_cut_map:
                ka = keys[a]
                for loc_j in np.flatnonzero(ds < d_pair_max):
                    dc = st_cut_map.get((ka, keys[int(idxs[loc_j])]))
                    if dc is not None:
                        cuts[loc_j] = dc
            tot_cl += float(np.sum(np.maximum(0.0, 1.0 - ds / cuts) ** 4))

        e_tr = 0.0
        if use_sc_tr:
            P_rp = np.array([r + r_w for r in rads], dtype=np.float64)
            r_start: Dict[int, int] = {}
            off = 0
            for r in sub_res:
                r_start[r] = off
                off += 4 + len(sc_cur[r])
            for r in tr_res_set:
                if len(sc_cur[r]) == 0:
                    continue
                aa = seq[r]
                eff = "CSS" if (aa == "CYS" and r in css_bb) else aa
                U_r = U162 @ res_intrinsic_frame(bb_cur[r])
                sc_xyz_r = np.asarray([pt for _, _, pt in sc_cur[r]], dtype=np.float64)
                sc_rp_r = np.array([rv_probe[el] for _, el, _ in sc_cur[r]], dtype=np.float64)
                sa_geo_r = geodesic_self_sasa(bb_cur[r], sc_xyz_r, sc_rp_r, bb_rp, U_r)
                sa_ex_cache: Optional[np.ndarray] = None

                def _get_r_exact(k_idx: int) -> float:
                    nonlocal sa_ex_cache
                    if sa_ex_cache is None:
                        sa_ex_cache = exact_self_sasa_all(bb_cur[r], sc_xyz_r, sc_rp_r, bb_rp)
                    return float(sa_ex_cache[k_idx])

                base_off = r_start[r] + 4
                for k, (an, el, pt) in enumerate(sc_cur[r]):
                    gi = base_off + k
                    Ri = float(sc_rp_r[k])
                    ds = np.linalg.norm(P - pt[None, :], axis=1)
                    nb = np.flatnonzero((ds < Ri + P_rp) & (idx_arr != gi))
                    snp = float(sig_np[eff][an])
                    sel = float(sig_el[eff][an])
                    fa_v, sa_v = matched_hybrid_sasa_pair(
                        pt, Ri, P[nb], P_rp[nb], U_r, float(sa_geo_r[k]),
                        lambda _k=k: _get_r_exact(_k),
                        use_exact_buried_fallback=((eff, an) in SC_POLAR_META),
                    )
                    if sa_v < 1e-6:
                        continue
                    bur_a = max(0.0, sa_v - fa_v)
                    b_a = max(0.0, min(1.0, bur_a / sa_v))
                    dg_el = max(0.0, -sel * sa_v)
                    sidx = smap.get((r, k))
                    iv = float(Iv[sidx]) if sidx is not None else 0.0
                    e_tr += -snp * bur_a + dg_el * sb1.gauss_born_f(b_a * (1.0 - iv), kappa)

        return k_pauli * tot_cl + e_tr + e_bb_hb

    for step_deg in (4.0, 2.0):
        for i in range(1, n - 1):
            # Recompute incumbent neighborhood & fix ONE shared (nbr_set, tr_res_set) across incumbent and proposals!
            ca_cur = bb[:, 1, :]
            d2_i = np.sum((ca_cur - ca_cur[i][None, :]) ** 2, axis=-1)
            nbr_set = [int(j) for j in np.flatnonzero(d2_i <= 256.0)]   # 16 A outer environment
            tr_res_set = sorted(set([i - 1, i, i + 1]) | {int(j) for j in np.flatnonzero(d2_i <= 100.0)})  # 10 A fixed cohort
            e0 = _local_energy(bb, sc, i, nbr_set, tr_res_set)
            best_e = e0
            best_bb = bb
            best_sc = sc
            for ang in (-step_deg, step_deg):
                bb_t = apply_backrub_to_bb(bb, i, ang)
                sc_t = list(sc)
                for r_upd in (i - 1, i, i + 1):
                    sc_t[r_upd] = _build_sc_i(bb_t, r_upd)
                ev = _local_energy(bb_t, sc_t, i, nbr_set, tr_res_set)
                if ev < best_e - 1e-6:
                    best_e = ev
                    best_bb = bb_t
                    best_sc = sc_t
            bb = best_bb
            sc = best_sc
    return bb, sc, float(max_br_fp_res)


# =============================================================================
# Block 1: Isolated Physics, Backrub SO(3) Invariants & Zero Over-Forgiveness
# =============================================================================

def _make_synth_helix(seq=None):
    if seq is None:
        seq = ["ALA", "LYS", "ASP", "LEU", "SER", "GLU", "ARG", "VAL", "ASN", "THR"]
    aac = np.array([AA_TO_CODE[a] for a in seq], dtype=np.int32)
    n = len(seq)
    bb = np.zeros((n, 4, 3), dtype=np.float64)
    for i in range(n):
        th = math.radians(100.0 * i)
        ca = np.array([2.3 * math.cos(th), 2.3 * math.sin(th), 1.5 * i], dtype=np.float64)
        t_hat = sb1._unit(np.array([-math.sin(th), math.cos(th), 0.5], dtype=np.float64))
        r_hat = np.array([math.cos(th), math.sin(th), 0.0], dtype=np.float64)
        b_hat = sb1._unit(np.cross(t_hat, r_hat))
        bb[i, 1] = ca
        bb[i, 0] = ca - 1.46 * t_hat + 0.30 * b_hat
        bb[i, 2] = ca + 1.52 * t_hat - 0.25 * b_hat
        bb[i, 3] = bb[i, 2] + 1.23 * sb1._unit(np.array([0.0, 0.0, 1.0]) + 0.25 * r_hat)
    return seq, aac, bb


def compute_block1_stageB2(cfg: Dict[str, Any], tables_all: Dict[str, Any], fast_clr: FastExactCLR) -> Dict[str, Any]:
    r_b, c_b, k_b, v_b = cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"]
    s_crit = 4.0 / (r_b * c_b)
    # Include near-critical pitchfork onset points (s_crit + 1e-6 and 0.80003) + 198 points to 1.0
    test_s = np.concatenate(([s_crit + 1e-6, 0.80003], np.linspace(s_crit + 2e-5, 1.0, 198)))
    err_l = max(abs(fast_clr.eval(float(s), "living") - sa8.clr_hbond_satisfaction(float(s), r_b, c_b, k_b, v_b, "living")) for s in test_s)
    err_f = max(abs(fast_clr.eval(float(s), "frozen") - sa8.clr_hbond_satisfaction(float(s), r_b, c_b, k_b, v_b, "frozen")) for s in test_s)

    # Exact SO(3) Backrub invariants on synthetic 10-res alpha-helix (9-atom rotated segment including hinge CAs)
    seq, aac, bb0 = _make_synth_helix()
    i_rub = 4
    bb_p = apply_backrub_to_bb(bb0, i_rub, 10.0)
    bb_rt = apply_backrub_to_bb(bb_p, i_rub, -10.0)
    hinge_err = max(
        float(np.linalg.norm(bb_p[i_rub - 1, 1] - bb0[i_rub - 1, 1])),
        float(np.linalg.norm(bb_p[i_rub + 1, 1] - bb0[i_rub + 1, 1])),
    )
    seg0 = np.stack([bb0[i_rub - 1, 1], bb0[i_rub - 1, 2], bb0[i_rub - 1, 3], bb0[i_rub, 0], bb0[i_rub, 1], bb0[i_rub, 2], bb0[i_rub, 3], bb0[i_rub + 1, 0], bb0[i_rub + 1, 1]], axis=0)
    seg1 = np.stack([bb_p[i_rub - 1, 1], bb_p[i_rub - 1, 2], bb_p[i_rub - 1, 3], bb_p[i_rub, 0], bb_p[i_rub, 1], bb_p[i_rub, 2], bb_p[i_rub, 3], bb_p[i_rub + 1, 0], bb_p[i_rub + 1, 1]], axis=0)
    dmat0 = np.linalg.norm(seg0[:, None, :] - seg0[None, :, :], axis=-1)
    dmat1 = np.linalg.norm(seg1[:, None, :] - seg1[None, :, :], axis=-1)
    bond_dist_err = float(np.max(np.abs(dmat1 - dmat0)))
    ang_err = 0.0
    for a, c, b in ((0, 1, 2), (0, 1, 3), (1, 3, 4), (3, 4, 5), (4, 5, 6), (4, 5, 7), (5, 7, 8)):
        c0 = float(np.dot(sb1._unit(seg0[a] - seg0[c]), sb1._unit(seg0[b] - seg0[c])))
        c1 = float(np.dot(sb1._unit(seg1[a] - seg1[c]), sb1._unit(seg1[b] - seg1[c])))
        ang_err = max(ang_err, abs(c1 - c0))
    rt_err = float(np.max(np.abs(bb_rt - bb0)))

    # Geodesic icosahedron exact z-reflection symmetry + SE(3) invariance of full-energy continuous packer
    z_refl_err = float(np.max(np.min(np.linalg.norm(U162[:, None, :] - (U162 * np.array([1.0, 1.0, -1.0]))[None, :, :], axis=-1), axis=1)))
    rp0, sc0, _ = pack_full_energy_continuous_sidechains(seq, aac, bb0, cfg, tables_all["living"], fast_clr, "living", "born_occl", True, 2, set(), "comp")
    ang = 0.79
    Q = np.array([[math.cos(ang), -math.sin(ang), 0.0], [math.sin(ang), math.cos(ang), 0.0], [0.0, 0.0, 1.0]])
    tr = np.array([-7.1, 13.4, 5.2])
    bb1 = bb0 @ Q.T + tr
    rp1, sc1, _ = pack_full_energy_continuous_sidechains(seq, aac, bb1, cfg, tables_all["living"], fast_clr, "living", "born_occl", True, 2, set(), "comp")
    se3_coord_err = 0.0
    for i in range(len(seq)):
        for (_, _, p0), (_, _, p1) in zip(sc0[i], sc1[i]):
            se3_coord_err = max(se3_coord_err, float(np.linalg.norm((p0 @ Q.T + tr) - p1)))

    # Zero-surface-over-forgiveness check at b=0, I_val=1.0, E_hb=e_hb0
    dG_sample = 12.0
    el_occl_surf = dG_sample * sb1.gauss_born_f(0.0 * (1.0 - 1.0), cfg["kappa"])
    el_cap_surf = max(0.0, dG_sample * sb1.gauss_born_f(0.0, cfg["kappa"]) - cfg["e_hb0"])
    uncapped_surf = -cfg["e_hb0"]

    return {
        "schema": "rung31_stageB2_block1_v1_1",
        "fast_exact_clr": {
            "n_test_points": int(len(test_s)),
            "max_err_living": float(err_l),
            "max_err_frozen": float(err_f),
        },
        "backrub_so3_invariants": {
            "hinge_max_err_ang": hinge_err,
            "internal_bond_dist_max_err_ang": bond_dist_err,
            "internal_bond_angle_cos_max_err": ang_err,
            "roundtrip_max_err_ang": rt_err,
        },
        "geodesic_and_packer_invariance": {
            "n_geodesic_vertices": int(len(U162)),
            "z_reflection_max_err": z_refl_err,
            "packer_se3_max_coord_err_ang": se3_coord_err,
            "packer_se3_chi_exact_match": bool(rp0 == rp1),
        },
        "surface_overforgiveness_check": {
            "born_occl_b0_iv1_kcal": float(el_occl_surf),
            "born_cap_hb_b0_ehb_kcal": float(el_cap_surf),
            "stageB1_uncapped_b0_h1_kcal": float(uncapped_surf),
        },
    }


# =============================================================================
# Shared Panel Evaluation Workers (Blocks 2, 3, and 4)
# =============================================================================

def _raw_pauli_clash(seq, bb, sc_named, rv_el, k_pauli) -> float:
    pts, rads, res = [], [], []
    for i in range(len(seq)):
        for bk, sym in enumerate(("N", "C", "C", "O")):
            pts.append(bb[i, bk]); rads.append(rv_el[sym]); res.append(i)
        for _, el, pt in sc_named[i]:
            pts.append(pt); rads.append(rv_el[el]); res.append(i)
    P = np.asarray(pts); R = np.asarray(rads); RES = np.asarray(res)
    tot = 0.0
    for a in range(len(P)):
        m = (RES > RES[a] + 1)
        if not np.any(m):
            continue
        ds = np.linalg.norm(P[m] - P[a], axis=1)
        tot += float(np.sum(np.maximum(0.0, 1.0 - ds / (R[a] + R[m])) ** 4))
    return float(k_pauli * tot)


def _eval_packing_panel_worker(args):
    pid, fp_str, cfg, tables_all, compute_oracle, compute_crystal_g3c = args
    fast_clr = FastExactCLR(cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"])
    _, seq, aac, bb, sc_cry = sa7.parse_pdb_named_heavy(Path(fp_str))
    css_cry = {idx for i, j, _ in sa7.detect_disulfides_crystal(seq, sc_cry) for idx in (i, j)}
    css_bb = {idx for i, j, _ in sa7.detect_disulfides_backbone(seq, bb) for idx in (i, j)}

    rv_el, r_xh, r_w = cfg["rv_el"], cfg["r_xh"], cfg["r_w"]
    r_b, c_b, k_b, v_b = cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"]
    kappa, e_hb0, k_pauli = cfg["kappa"], cfg["e_hb0"], cfg["k_pauli"]

    f_cry, s_cry = sa7.compute_per_atom_exposed_and_self_sasa(seq, bb, sc_cry, cfg["el_by_sym"], r_w)
    res_bur_cry = [
        (max(0.0, min(1.0, 1.0 - sum(f_cry[i]) / sum(s_cry[i]))) if sum(s_cry[i]) > 1e-6 else 0.0)
        for i, aa in enumerate(seq) if aa != "GLY"
    ]

    oracle_rec = None
    if compute_oracle:
        sc_or = []
        for i, aa in enumerate(seq):
            anames = list(SC_ATOM_NAMES[aa])
            if not anames:
                sc_or.append([])
                continue
            cmap = {an: pt for an, _, pt in sc_cry[i]}
            best_r = None
            best_sq = 1e30
            for rp in sda.CANONICAL_ROTAMERS[aa]:
                atoms = sda.build_sidechain_heavy_atoms(aa, bb[i, 0], bb[i, 1], bb[i, 2], rp)
                sq = sum(float(np.sum((pt - cmap[an]) ** 2)) for (_, pt), an in zip(atoms, anames) if an in cmap)
                if sq < best_sq:
                    best_sq = sq
                    best_r = [(an, el, pt) for (el, pt), an in zip(atoms, anames)]
            sc_or.append(best_r)
        cl_cry = _raw_pauli_clash(seq, bb, sc_cry, rv_el, k_pauli)
        cl_or = _raw_pauli_clash(seq, bb, sc_or, rv_el, k_pauli)
        oracle_rec = {
            "oracle_3k_rmsd_all": sb1._sc_rmsd(seq, sc_cry, sc_or, False),
            "oracle_3k_rmsd_polar": sb1._sc_rmsd(seq, sc_cry, sc_or, True),
            "crystal_raw_pauli_clash": cl_cry,
            "oracle_3k_raw_pauli_clash": cl_or,
            "clash_ratio_oracle_over_crystal": float(cl_or / max(cl_cry, 1e-6)),
        }

    eval_fp_liv = 0.0
    eval_fp_frz = 0.0
    search_fp_liv = 0.0
    search_fp_frz = 0.0

    crystal_g3c = None
    if compute_crystal_g3c:
        sites_c, smap_c = sb1.build_polar_sites(seq, bb, sc_cry, css_cry)
        _, Iv_cl, _, rc1 = sb1.solve_directed_clr_network(sites_c, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "comp", max_iter=400)
        _, Iv_cpc, _, rc2 = sb1.solve_directed_clr_network(sites_c, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "pure_comp", max_iter=400)
        _, Iv_cps, _, rc3 = sb1.solve_directed_clr_network(sites_c, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "pure_same", max_iter=400)
        _, Iv_cac = sb1.compute_carbon_crowding_ctrl(seq, bb, sc_cry, sites_c, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", 2)
        eval_fp_liv = max(eval_fp_liv, float(rc1), float(rc2), float(rc3))
        cry_atoms = []
        for i, aa in enumerate(seq):
            if aa == "GLY":
                continue
            for k, (an, _, _) in enumerate(sc_cry[i]):
                sidx = smap_c.get((i, k))
                if sidx is None:
                    continue
                st = sites_c[sidx]
                role = "pure_donor" if (st["vd"] > 0 and st["va"] == 0) else ("pure_acceptor" if (st["va"] > 0 and st["vd"] == 0) else "amphiprotic")
                bv = max(0.0, min(1.0, 1.0 - f_cry[i][k] / s_cry[i][k])) if s_cry[i][k] > 1e-6 else 0.0
                cry_atoms.append({
                    "res_idx": i, "aa": aa, "name": an, "burial": bv, "role": role,
                    "is_ion": bool(st["pos"] or st["neg"]),
                    "I_val": float(Iv_cl[sidx]),
                    "I_pure_comp": float(Iv_cpc[sidx]),
                    "I_pure_same": float(Iv_cps[sidx]),
                    "I_apolar_c": float(Iv_cac[sidx]),
                })
        crystal_g3c = {"polar_atoms": cry_atoms}

    arms_out: Dict[str, Any] = {}
    rp_saved: Dict[str, List[Tuple[float, ...]]] = {}
    for arm_name, clr_mode, tbl_mode, mech, cont_chi, pf in PACK_ARMS:
        s_fp = 0.0
        if mech == "b1_uncapped":
            _, sc_n, _ = sb1.pack_polar_coupled_sidechains(
                aac, bb, cfg["atom_arm"], rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, e_hb0, k_pauli, "living", True, 2, css_set=css_bb
            )
        elif mech == "clash_only" and not cont_chi:
            _, sc_n, _ = sb1.pack_polar_coupled_sidechains(
                aac, bb, cfg["atom_arm"], rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, e_hb0, k_pauli, "living", False, 2, css_set=css_bb
            )
        else:
            rp_n, sc_n, s_fp = pack_full_energy_continuous_sidechains(
                seq, aac, bb, cfg, tables_all[tbl_mode], fast_clr, mode=clr_mode, mech=mech,
                continuous_chi=cont_chi, n_passes=2, css_set=css_bb, pair_filter=pf,
            )
            if clr_mode == "living":
                search_fp_liv = max(search_fp_liv, float(s_fp))
            else:
                search_fp_frz = max(search_fp_frz, float(s_fp))
            if arm_name in ("born_occl_cont_liv", "born_occl_cont_frz_clr_liv_tab", "born_occl_cont_frz"):
                rp_saved[arm_name] = rp_n

        # 100% exact analytical Stage B.1 evaluation under common living ruler (+ frozen ruler for L/F contrasts)
        fa, sa = sa7.compute_per_atom_exposed_and_self_sasa(seq, bb, sc_n, cfg["el_by_sym"], r_w)
        sites, smap = sb1.build_polar_sites(seq, bb, sc_n, css_bb)
        ed_l, Iv_l, _, r_l = sb1.solve_directed_clr_network(sites, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "comp", max_iter=400)
        eval_fp_liv = max(eval_fp_liv, float(r_l))
        en_l, _ = sb1.score_conformation_energies(seq, sc_n, fa, sa, css_bb, sites, smap, ed_l, Iv_l, tables_all["living"], kappa, e_hb0)

        sum_h_frz = None
        if arm_name in ("born_occl_cont_liv", "born_occl_cont_frz_clr_liv_tab", "born_occl_cont_frz"):
            ed_f, _, _, r_f = sb1.solve_directed_clr_network(sites, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "frozen", True, True, 2, "comp", max_iter=400)
            eval_fp_frz = max(eval_fp_frz, float(r_f))
            sum_h_frz = float(sum(e[2] for e in ed_f))

        res_bur = [
            (max(0.0, min(1.0, 1.0 - sum(fa[i]) / sum(sa[i]))) if sum(sa[i]) > 1e-6 else 0.0)
            for i, aa in enumerate(seq) if aa != "GLY"
        ]
        pol_atoms = []
        thr_diffs = []
        for i, aa in enumerate(seq):
            if aa == "GLY":
                continue
            bm = {}
            for k, (an, _, _) in enumerate(sc_n[i]):
                bv = max(0.0, min(1.0, 1.0 - fa[i][k] / sa[i][k])) if sa[i][k] > 1e-6 else 0.0
                bm[an] = bv
                sidx = smap.get((i, k))
                if sidx is not None:
                    st = sites[sidx]
                    pol_atoms.append({
                        "res_idx": i, "name": an, "burial": bv,
                        "is_ion": bool(st["pos"] or st["neg"]),
                        "I_val": float(Iv_l[sidx]),
                    })
            if aa == "THR":
                thr_diffs.append(float(bm["CG2"] - bm["OG1"]))

        arms_out[arm_name] = {
            "rmsd_all": sb1._sc_rmsd(seq, sc_cry, sc_n, False),
            "rmsd_polar": sb1._sc_rmsd(seq, sc_cry, sc_n, True),
            "search_max_fp_residual": float(s_fp),
            "sum_h_living_ruler": float(sum(e[2] for e in ed_l)),
            "sum_h_frozen_ruler": sum_h_frz,
            "energies_living": en_l,
            "res_burial": res_bur,
            "thr_diffs": thr_diffs,
            "polar_atoms": pol_atoms,
        }

    return pid, {
        "pdb_id": pid,
        "n_res": len(seq),
        "n_non_gly": len(res_bur_cry),
        "eval_max_fp_residual_living": eval_fp_liv,
        "eval_max_fp_residual_frozen": eval_fp_frz,
        "search_max_fp_residual_living": search_fp_liv,
        "search_max_fp_residual_frozen": search_fp_frz,
        "res_burial_crystal": res_bur_cry,
        "oracle": oracle_rec,
        "crystal_g3c": crystal_g3c,
        "arms": arms_out,
    }, rp_saved


def _aggregate_packing_panel(pids: Sequence[str], by_pdb: Dict[str, Any]) -> Dict[str, Any]:
    arm_names = [a[0] for a in PACK_ARMS]
    cry_rb = [v for p in pids for v in by_pdb[p]["res_burial_crystal"]]

    arm_summ: Dict[str, Any] = {}
    for an in arm_names:
        ras = [float(by_pdb[p]["arms"][an]["rmsd_all"]) for p in pids]
        rps = [float(by_pdb[p]["arms"][an]["rmsd_polar"]) for p in pids]
        rb = [v for p in pids for v in by_pdb[p]["arms"][an]["res_burial"]]
        shl = [float(by_pdb[p]["arms"][an]["sum_h_living_ruler"]) for p in pids]
        e_occ = [float(by_pdb[p]["arms"][an]["energies_living"]["born_occl"]) for p in pids]
        e_cap = [float(by_pdb[p]["arms"][an]["energies_living"]["born_cap_hb"]) for p in pids]
        thrs = [v for p in pids for v in by_pdb[p]["arms"][an]["thr_diffs"]]
        bp_all, bi_all = [], []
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
        diffs = [float(by_pdb[p]["arms"][arm_b]["rmsd_all"] - by_pdb[p]["arms"][arm_a]["rmsd_all"]) for p in pids]
        return {
            "mean_improve_ang": float(fmean(diffs)),
            "n_pdbs_better": int(sum(1 for x in diffs if x > 0.0)),
            "signflip_p": _exact_signflip_p_greater(diffs),
        }

    def _pair_bur_pol(arm_a: str, arm_b: str) -> Dict[str, Any]:
        diffs = []
        com_a, com_b, icom_a, icom_b = [], [], [], []
        for p in pids:
            pa = by_pdb[p]["arms"][arm_a]["polar_atoms"]
            pb = by_pdb[p]["arms"][arm_b]["polar_atoms"]
            ba = [float(x["I_val"]) for x in pa if float(x["burial"]) >= 0.50]
            bb = [float(x["I_val"]) for x in pb if float(x["burial"]) >= 0.50]
            diffs.append((float(fmean(ba)) - float(fmean(bb))) if (ba and bb) else 0.0)
            for xa, xb in zip(pa, pb):
                if xa["res_idx"] != xb["res_idx"] or xa["name"] != xb["name"]:
                    raise ValueError(f"Misaligned polar atoms on {p}: {xa} vs {xb}")
                if float(xa["burial"]) >= 0.50 and float(xb["burial"]) >= 0.50:
                    com_a.append(float(xa["I_val"])); com_b.append(float(xb["I_val"]))
                    if xa["is_ion"]:
                        icom_a.append(float(xa["I_val"])); icom_b.append(float(xb["I_val"]))
        ia_m = arm_summ[arm_a]["mean_I_bur_ionic"]
        ib_m = arm_summ[arm_b]["mean_I_bur_ionic"]
        return {
            "n_pdbs_better": int(sum(1 for x in diffs if x > 0.0)),
            "signflip_p": _exact_signflip_p_greater(diffs),
            "ionic_rel_lift": float((ia_m - ib_m) / ib_m) if ib_m > 1e-12 else 0.0,
            "common_n_polar": len(com_a),
            "common_mean_I_a": float(fmean(com_a)) if com_a else 0.0,
            "common_mean_I_b": float(fmean(com_b)) if com_b else 0.0,
            "common_n_ionic": len(icom_a),
            "common_ionic_I_a": float(fmean(icom_a)) if icom_a else 0.0,
            "common_ionic_I_b": float(fmean(icom_b)) if icom_b else 0.0,
        }

    e_b2_vs_b1 = [
        float(by_pdb[p]["arms"]["b1_uncapped_3k"]["energies_living"]["born_occl"] - by_pdb[p]["arms"]["born_occl_cont_liv"]["energies_living"]["born_occl"])
        for p in pids
    ]
    # Primary single-factor living vs frozen-CLR (identical living tables) under common living ruler
    sh_sf_lf = [
        float(by_pdb[p]["arms"]["born_occl_cont_liv"]["sum_h_living_ruler"] - by_pdb[p]["arms"]["born_occl_cont_frz_clr_liv_tab"]["sum_h_living_ruler"])
        for p in pids
    ]
    sh_sf_conf = [
        float(by_pdb[p]["arms"]["born_occl_cont_liv"]["sum_h_living_ruler"] - by_pdb[p]["arms"]["born_occl_cont_frz_clr_liv_tab"]["sum_h_frozen_ruler"])
        for p in pids
    ]
    # Full two-factor living vs full frozen-model (frozen CLR + frozen tables) under common living ruler
    sh_full_lf = [
        float(by_pdb[p]["arms"]["born_occl_cont_liv"]["sum_h_living_ruler"] - by_pdb[p]["arms"]["born_occl_cont_frz"]["sum_h_living_ruler"])
        for p in pids
    ]
    sh_full_conf = [
        float(by_pdb[p]["arms"]["born_occl_cont_liv"]["sum_h_living_ruler"] - by_pdb[p]["arms"]["born_occl_cont_frz"]["sum_h_frozen_ruler"])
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
            "signflip_p": _exact_signflip_p_greater(e_b2_vs_b1),
        },
        "bur_polar_born_occl_vs_born_unc": _pair_bur_pol("born_occl_cont_liv", "born_unc_cont_liv"),
        "bur_polar_born_occl_vs_clash_cont": _pair_bur_pol("born_occl_cont_liv", "clash_cont"),
        "bur_polar_born_occl_vs_clash_soft_cont": _pair_bur_pol("born_occl_cont_liv", "clash_soft_cont"),
        "sum_h_living_vs_frozen_single_factor_common_ruler": {
            "mean_diff": float(fmean(sh_sf_lf)),
            "n_pdbs_gt_zero": int(sum(1 for x in sh_sf_lf if x > 0.0)),
            "signflip_p": _exact_signflip_p_greater(sh_sf_lf),
            "confounded_diag_n_pdbs_gt_zero": int(sum(1 for x in sh_sf_conf if x > 0.0)),
        },
        "sum_h_living_vs_frozen_full_common_ruler": {
            "mean_diff": float(fmean(sh_full_lf)),
            "n_pdbs_gt_zero": int(sum(1 for x in sh_full_lf if x > 0.0)),
            "signflip_p": _exact_signflip_p_greater(sh_full_lf),
            "confounded_diag_n_pdbs_gt_zero": int(sum(1 for x in sh_full_conf if x > 0.0)),
        },
    }
    return {"arms": arm_summ, "comparisons": comparisons}


def _backrub_blind_worker(args):
    p_idx, pid, fp_str, rp_liv, rp_frz_sf, rp_frz_full, cfg, tables_all = args
    fast_clr = FastExactCLR(cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"])
    _, seq, aac, bb_cry, sc_cry = sa7.parse_pdb_named_heavy(Path(fp_str))
    css_bb = {idx for i, j, _ in sa7.detect_disulfides_backbone(seq, bb_cry) for idx in (i, j)}

    def _sc_from_rp(bb_use, rp_use):
        return [
            [(SC_ATOM_NAMES[seq[i]][k], el, pt) for k, (el, pt) in enumerate(sda.build_sidechain_heavy_atoms(seq[i], bb_use[i, 0], bb_use[i, 1], bb_use[i, 2], rp_use[i]))]
            for i in range(len(seq))
        ]

    br_fp_liv = 0.0
    br_fp_frz = 0.0

    # 4A. Native crystal backbone stability under gentle Backrub (all 6 arms; separate initial baselines recorded!)
    nat_out: Dict[str, Any] = {
        "initial_sc_rmsd_living": sb1._sc_rmsd(seq, sc_cry, _sc_from_rp(bb_cry, rp_liv), False),
        "initial_sc_rmsd_frz_clr_liv_tab": sb1._sc_rmsd(seq, sc_cry, _sc_from_rp(bb_cry, rp_frz_sf), False),
        "initial_sc_rmsd_frozen": sb1._sc_rmsd(seq, sc_cry, _sc_from_rp(bb_cry, rp_frz_full), False),
    }
    nat_rp_map = {
        "clash_only": rp_liv,
        "clash_soft": rp_liv,
        "bb_hb_only": rp_liv,
        "living_born_occl": rp_liv,
        "frozen_clr_liv_tab": rp_frz_sf,
        "frozen_born_occl": rp_frz_full,
    }
    for b_arm, clr_m, tbl_m in BACKRUB_ARMS:
        bb_r, sc_r, fp_r = run_local_backrub_sweep(seq, bb_cry, nat_rp_map[b_arm], css_bb, cfg, tables_all[tbl_m], fast_clr, clr_m, b_arm)
        if clr_m == "living":
            br_fp_liv = max(br_fp_liv, float(fp_r))
        else:
            br_fp_frz = max(br_fp_frz, float(fp_r))
        hm, hx = _hinge_n_ca_c_strain_deg(bb_r, bb_cry)
        nat_out[b_arm] = {
            "ca_drift_ang": kabsch_rmsd(bb_r[:, 1, :], bb_cry[:, 1, :]),
            "sc_rmsd_after_backrub": sb1._sc_rmsd(seq, sc_cry, sc_r, False),
            "hinge_n_ca_c_strain_mean_deg": hm,
            "hinge_n_ca_c_strain_max_deg": hx,
            "max_fp_residual": float(fp_r),
        }

    # 4B. Deterministically Backrub-perturbed backbone recovery (ALL 6 arms from IDENTICAL perturbed state!)
    bb_pert = perturb_bb_backrub(bb_cry, seed=BACKRUB_PERTURB_SEED_BASE + p_idx, sigma_deg=BACKRUB_PERTURB_SIGMA_DEG)
    css_pert = {idx for i, j, _ in sa7.detect_disulfides_backbone(seq, bb_pert) for idx in (i, j)}
    ca_init = kabsch_rmsd(bb_pert[:, 1, :], bb_cry[:, 1, :])
    hm0, hx0 = _hinge_n_ca_c_strain_deg(bb_pert, bb_cry)
    rp_p_liv, sc_p0, fp_p0 = pack_full_energy_continuous_sidechains(
        seq, aac, bb_pert, cfg, tables_all["living"], fast_clr, "living", "born_occl", True, 2, css_pert, "comp"
    )
    br_fp_liv = max(br_fp_liv, float(fp_p0))
    sc_p0_rmsd = sb1._sc_rmsd(seq, sc_cry, sc_p0, False)
    pert_out: Dict[str, Any] = {
        "initial_ca_rmsd": ca_init,
        "initial_sc_rmsd": sc_p0_rmsd,
        "initial_hinge_n_ca_c_strain_mean_deg": hm0,
        "initial_hinge_n_ca_c_strain_max_deg": hx0,
    }
    for b_arm, clr_m, tbl_m in BACKRUB_ARMS:
        bb_r, sc_r, fp_r = run_local_backrub_sweep(seq, bb_pert, rp_p_liv, css_pert, cfg, tables_all[tbl_m], fast_clr, clr_m, b_arm)
        if clr_m == "living":
            br_fp_liv = max(br_fp_liv, float(fp_r))
        else:
            br_fp_frz = max(br_fp_frz, float(fp_r))
        ca_fin = kabsch_rmsd(bb_r[:, 1, :], bb_cry[:, 1, :])
        hm, hx = _hinge_n_ca_c_strain_deg(bb_r, bb_cry)
        pert_out[b_arm] = {
            "final_ca_rmsd": ca_fin,
            "ca_improve_ang": float(ca_init - ca_fin),
            "ca_rel_improve": float((ca_init - ca_fin) / max(ca_init, 1e-12)),
            "final_sc_rmsd": sb1._sc_rmsd(seq, sc_cry, sc_r, False),
            "hinge_n_ca_c_strain_mean_deg": hm,
            "hinge_n_ca_c_strain_max_deg": hx,
            "max_fp_residual": float(fp_r),
        }

    return pid, {
        "pdb_id": pid,
        "backrub_max_fp_residual_living": br_fp_liv,
        "backrub_max_fp_residual_frozen": br_fp_frz,
        "native_bb": nat_out,
        "perturbed_bb": pert_out,
    }


def compute_block2_stageB1_regression(cfg: Dict[str, Any], tables_all: Dict[str, Any], max_workers: int = 8) -> Dict[str, Any]:
    pids = list(PANEL_B1_PIDS)
    jobs = [(pid, str(PDB_B1_DIR / f"pdb_0000{pid}.pdb.gz"), cfg, tables_all, True, False) for pid in pids]
    by_pdb: Dict[str, Any] = {}
    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=min(max_workers, len(pids))) as ex:
            for pid, rec, _ in ex.map(_eval_packing_panel_worker, jobs):
                by_pdb[pid] = rec
    else:
        for j in jobs:
            pid, rec, _ = _eval_packing_panel_worker(j)
            by_pdb[pid] = rec

    agg = _aggregate_packing_panel(pids, by_pdb)
    ratios = [float(by_pdb[p]["oracle"]["clash_ratio_oracle_over_crystal"]) for p in pids]
    oracle_summ = {
        "mean_oracle_3k_rmsd_all": float(fmean(by_pdb[p]["oracle"]["oracle_3k_rmsd_all"] for p in pids)),
        "mean_crystal_raw_clash": float(fmean(by_pdb[p]["oracle"]["crystal_raw_pauli_clash"] for p in pids)),
        "mean_oracle_3k_raw_clash": float(fmean(by_pdb[p]["oracle"]["oracle_3k_raw_pauli_clash"] for p in pids)),
        "median_clash_ratio_oracle_over_crystal": float(median(ratios)),
    }
    return {
        "schema": "rung31_stageB2_block2_stageB1_regression_v1_1",
        "scope_disclosure": "Non-blind regression on Stage B.1's 10 X-ray PDBs (`pdb_stageB1_blind10_xray_v1`); blind confirmatory validation is strictly in Blocks 3-4.",
        "panel_name": "pdb_stageB1_blind10_xray_v1",
        "pdb_ids": pids,
        "eval_max_fp_residual_living": max(float(by_pdb[p]["eval_max_fp_residual_living"]) for p in pids),
        "eval_max_fp_residual_frozen": max(float(by_pdb[p]["eval_max_fp_residual_frozen"]) for p in pids),
        "search_max_fp_residual_living": max(float(by_pdb[p]["search_max_fp_residual_living"]) for p in pids),
        "search_max_fp_residual_frozen": max(float(by_pdb[p]["search_max_fp_residual_frozen"]) for p in pids),
        "oracle_summary": oracle_summ,
        "summary": agg,
        "by_pdb": by_pdb,
    }


def compute_block3_and_block4_blind(cfg: Dict[str, Any], tables_all: Dict[str, Any], max_workers: int = 8) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    pids = list(PANEL_B2_PIDS)
    jobs3 = [(pid, str(PDB_B2_DIR / f"pdb_0000{pid}.pdb.gz"), cfg, tables_all, True, True) for pid in pids]
    by_pdb3: Dict[str, Any] = {}
    rps_by_pdb: Dict[str, Dict[str, List[Tuple[float, ...]]]] = {}
    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=min(max_workers, len(pids))) as ex:
            for pid, rec, rps in ex.map(_eval_packing_panel_worker, jobs3):
                by_pdb3[pid] = rec
                rps_by_pdb[pid] = rps
    else:
        for j in jobs3:
            pid, rec, rps = _eval_packing_panel_worker(j)
            by_pdb3[pid] = rec
            rps_by_pdb[pid] = rps

    agg3 = _aggregate_packing_panel(pids, by_pdb3)

    # G3c: Blind Crystal Directional Chemistry Replication
    be_ds, dn_ds, ac_ds = [], [], []
    bl_all, el_all, bac_all, eac_all, dpc_all, dps_all, apc_all, aps_all = [], [], [], [], [], [], [], []
    for pid in pids:
        bl, el, bac, eac, dpc, dps, apc, aps = [], [], [], [], [], [], [], []
        for at in by_pdb3[pid]["crystal_g3c"]["polar_atoms"]:
            if float(at["burial"]) >= 0.50:
                bl.append(float(at["I_val"])); bac.append(float(at["I_apolar_c"]))
                if at["role"] == "pure_donor":
                    dpc.append(float(at["I_pure_comp"])); dps.append(float(at["I_pure_same"]))
                elif at["role"] == "pure_acceptor":
                    apc.append(float(at["I_pure_comp"])); aps.append(float(at["I_pure_same"]))
            else:
                el.append(float(at["I_val"])); eac.append(float(at["I_apolar_c"]))
        bl_all.extend(bl); el_all.extend(el); bac_all.extend(bac); eac_all.extend(eac)
        dpc_all.extend(dpc); dps_all.extend(dps); apc_all.extend(apc); aps_all.extend(aps)
        be_ds.append((float(fmean(bl)) - float(fmean(el))) if (bl and el) else 0.0)
        dn_ds.append((float(fmean(dpc)) - float(fmean(dps))) if dpc else 0.0)
        ac_ds.append((float(fmean(apc)) - float(fmean(aps))) if apc else 0.0)
    g3c_out = {
        "n_bur_polar": len(bl_all), "n_exp_polar": len(el_all),
        "mean_I_buried": float(fmean(bl_all)) if bl_all else 0.0,
        "mean_I_exposed": float(fmean(el_all)) if el_all else 0.0,
        "mean_I_apolar_c_buried": float(fmean(bac_all)) if bac_all else 0.0,
        "mean_I_apolar_c_exposed": float(fmean(eac_all)) if eac_all else 0.0,
        "bur_gt_exp_n_pdbs": int(sum(1 for x in be_ds if x > 0.0)),
        "bur_gt_exp_signflip_p": _exact_signflip_p_greater(be_ds),
        "pure_donors": {
            "n_atoms": len(dpc_all),
            "mean_comp": float(fmean(dpc_all)) if dpc_all else 0.0,
            "mean_same": float(fmean(dps_all)) if dps_all else 0.0,
            "n_pdbs_gt_zero": int(sum(1 for x in dn_ds if x > 0.0)),
            "signflip_p": _exact_signflip_p_greater(dn_ds),
        },
        "pure_acceptors": {
            "n_atoms": len(apc_all),
            "mean_comp": float(fmean(apc_all)) if apc_all else 0.0,
            "mean_same": float(fmean(aps_all)) if aps_all else 0.0,
            "n_pdbs_gt_zero": int(sum(1 for x in ac_ds if x > 0.0)),
            "signflip_p": _exact_signflip_p_greater(ac_ds),
        },
    }

    b3 = {
        "schema": "rung31_stageB2_block3_blind_packing_v1_1",
        "panel_name": "pdb_stageB2_blind10_xray_v1",
        "pdb_ids": pids,
        "eval_max_fp_residual_living": max(float(by_pdb3[p]["eval_max_fp_residual_living"]) for p in pids),
        "eval_max_fp_residual_frozen": max(float(by_pdb3[p]["eval_max_fp_residual_frozen"]) for p in pids),
        "search_max_fp_residual_living": max(float(by_pdb3[p]["search_max_fp_residual_living"]) for p in pids),
        "search_max_fp_residual_frozen": max(float(by_pdb3[p]["search_max_fp_residual_frozen"]) for p in pids),
        "oracle_summary": {
            "mean_oracle_3k_rmsd_all": float(fmean(by_pdb3[p]["oracle"]["oracle_3k_rmsd_all"] for p in pids)),
            "median_clash_ratio_oracle_over_crystal": float(median(by_pdb3[p]["oracle"]["clash_ratio_oracle_over_crystal"] for p in pids)),
        },
        "summary": agg3,
        "G3c_crystal_specificity": g3c_out,
        "by_pdb": by_pdb3,
    }

    # Block 4: Blind Gentle Local SO(3) Backrub Backbone Adjustment (all 6 single-factor arms)
    jobs4 = [
        (p_idx, pid, str(PDB_B2_DIR / f"pdb_0000{pid}.pdb.gz"),
         rps_by_pdb[pid]["born_occl_cont_liv"],
         rps_by_pdb[pid]["born_occl_cont_frz_clr_liv_tab"],
         rps_by_pdb[pid]["born_occl_cont_frz"], cfg, tables_all)
        for p_idx, pid in enumerate(pids)
    ]
    by_pdb4: Dict[str, Any] = {}
    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=min(max_workers, len(pids))) as ex:
            for pid, rec in ex.map(_backrub_blind_worker, jobs4):
                by_pdb4[pid] = rec
    else:
        for j in jobs4:
            pid, rec = _backrub_blind_worker(j)
            by_pdb4[pid] = rec

    nat_drifts_liv = [float(by_pdb4[p]["native_bb"]["living_born_occl"]["ca_drift_ang"]) for p in pids]
    nat_sc_imp = [float(by_pdb4[p]["native_bb"]["initial_sc_rmsd_living"] - by_pdb4[p]["native_bb"]["living_born_occl"]["sc_rmsd_after_backrub"]) for p in pids]
    pert_init_ca = [float(by_pdb4[p]["perturbed_bb"]["initial_ca_rmsd"]) for p in pids]
    pert_init_strain = [float(by_pdb4[p]["perturbed_bb"]["initial_hinge_n_ca_c_strain_mean_deg"]) for p in pids]

    nat_arms_summ: Dict[str, Any] = {}
    for b_arm, _, _ in BACKRUB_ARMS:
        drifts = [float(by_pdb4[p]["native_bb"][b_arm]["ca_drift_ang"]) for p in pids]
        hmeans = [float(by_pdb4[p]["native_bb"][b_arm]["hinge_n_ca_c_strain_mean_deg"]) for p in pids]
        hmaxs = [float(by_pdb4[p]["native_bb"][b_arm]["hinge_n_ca_c_strain_max_deg"]) for p in pids]
        nat_arms_summ[b_arm] = {
            "mean_ca_drift_ang": float(fmean(drifts)),
            "max_ca_drift_ang": float(max(drifts)),
            "n_pdbs_drift_lt_025A": int(sum(1 for x in drifts if x < 0.25)),
            "mean_hinge_strain_deg": float(fmean(hmeans)),
            "max_hinge_strain_deg": float(max(hmaxs)),
        }

    pert_arms_summ: Dict[str, Any] = {}
    for b_arm, _, _ in BACKRUB_ARMS:
        fins = [float(by_pdb4[p]["perturbed_bb"][b_arm]["final_ca_rmsd"]) for p in pids]
        imps = [float(by_pdb4[p]["perturbed_bb"][b_arm]["ca_improve_ang"]) for p in pids]
        rels = [float(by_pdb4[p]["perturbed_bb"][b_arm]["ca_rel_improve"]) for p in pids]
        sc_imps = [float(by_pdb4[p]["perturbed_bb"]["initial_sc_rmsd"] - by_pdb4[p]["perturbed_bb"][b_arm]["final_sc_rmsd"]) for p in pids]
        hmeans = [float(by_pdb4[p]["perturbed_bb"][b_arm]["hinge_n_ca_c_strain_mean_deg"]) for p in pids]
        pert_arms_summ[b_arm] = {
            "mean_final_ca_rmsd": float(fmean(fins)),
            "mean_ca_improve_ang": float(fmean(imps)),
            "mean_ca_rel_improve": float(fmean(rels)),
            "n_pdbs_ca_recovered": int(sum(1 for x in imps if x > 0.0)),
            "ca_recovered_signflip_p": _exact_signflip_p_greater(imps),
            "mean_sc_rmsd_improve": float(fmean(sc_imps)),
            "n_pdbs_sc_improved": int(sum(1 for x in sc_imps if x > 0.0)),
            "mean_hinge_strain_deg": float(fmean(hmeans)),
        }

    def _pair_ca(arm_a: str, arm_b: str) -> Dict[str, Any]:
        diffs = [float(by_pdb4[p]["perturbed_bb"][arm_b]["final_ca_rmsd"] - by_pdb4[p]["perturbed_bb"][arm_a]["final_ca_rmsd"]) for p in pids]
        return {
            "mean_better_ang": float(fmean(diffs)),
            "n_pdbs_better": int(sum(1 for x in diffs if x > 0.0)),
            "signflip_p": _exact_signflip_p_greater(diffs),
        }

    b4 = {
        "schema": "rung31_stageB2_block4_blind_backrub_v1_1",
        "panel_name": "pdb_stageB2_blind10_xray_v1",
        "pdb_ids": pids,
        "perturb_seed_base": BACKRUB_PERTURB_SEED_BASE,
        "perturb_sigma_deg": BACKRUB_PERTURB_SIGMA_DEG,
        "backrub_max_fp_residual_living": max(float(by_pdb4[p]["backrub_max_fp_residual_living"]) for p in pids),
        "backrub_max_fp_residual_frozen": max(float(by_pdb4[p]["backrub_max_fp_residual_frozen"]) for p in pids),
        "native_bb_summary": {
            "living_mean_ca_drift_ang": float(fmean(nat_drifts_liv)),
            "living_max_ca_drift_ang": float(max(nat_drifts_liv)),
            "living_n_pdbs_drift_lt_025A": int(sum(1 for x in nat_drifts_liv if x < 0.25)),
            "living_mean_sc_improve_ang": float(fmean(nat_sc_imp)),
            "living_n_pdbs_sc_improved": int(sum(1 for x in nat_sc_imp if x > 0.0)),
            "arms": nat_arms_summ,
        },
        "perturbed_bb_summary": {
            "mean_initial_ca_rmsd": float(fmean(pert_init_ca)),
            "mean_initial_hinge_strain_deg": float(fmean(pert_init_strain)),
            "arms": pert_arms_summ,
            "living_beats_clash_only": _pair_ca("living_born_occl", "clash_only"),
            "living_beats_clash_soft": _pair_ca("living_born_occl", "clash_soft"),
            "living_beats_bb_hb_only": _pair_ca("living_born_occl", "bb_hb_only"),
            "living_vs_frozen_clr_liv_tab": _pair_ca("living_born_occl", "frozen_clr_liv_tab"),
            "living_vs_frozen_full": _pair_ca("living_born_occl", "frozen_born_occl"),
        },
        "by_pdb": by_pdb4,
    }
    return b3, b4


# =============================================================================
# Pre-Registered Gate Evaluation (`G1–G5`)
# =============================================================================

def evaluate_gates_stageB2(
    b1: Dict[str, Any], b2: Dict[str, Any], b3: Dict[str, Any], b4: Dict[str, Any],
    axioms_txt_path: Path, git_dirty: bool,
) -> Dict[str, Any]:
    fc = b1["fast_exact_clr"]
    br = b1["backrub_so3_invariants"]
    gp = b1["geodesic_and_packer_invariance"]
    so = b1["surface_overforgiveness_check"]
    g1_c = {
        "fast_clr_exact_lt_1e13": bool(fc["max_err_living"] < 1e-13 and fc["max_err_frozen"] < 1e-13),
        "backrub_rigid_invariants_exact": bool(
            br["hinge_max_err_ang"] < 1e-14
            and br["internal_bond_dist_max_err_ang"] < 1e-14
            and br["internal_bond_angle_cos_max_err"] < 1e-14
            and br["roundtrip_max_err_ang"] < 1e-14
        ),
        "packer_se3_and_geodesic_refl_exact": bool(
            gp["z_reflection_max_err"] < 1e-14 and gp["packer_se3_max_coord_err_ang"] < 1e-10
        ),
        "zero_surface_overforgiveness_verified": bool(
            so["born_occl_b0_iv1_kcal"] == 0.0 and so["born_cap_hb_b0_ehb_kcal"] == 0.0
            and so["stageB1_uncapped_b0_h1_kcal"] < -4.0
        ),
    }

    c2 = b2["summary"]["comparisons"]
    g2_c = {
        "oracle_3k_clash_wall_gt_5x_crystal": bool(b2["oracle_summary"]["median_clash_ratio_oracle_over_crystal"] >= 5.0),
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

    a3 = b3["summary"]["arms"]
    c3 = b3["summary"]["comparisons"]
    g3a_c = {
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

    g3b_c = {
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

    g3c_d = b3["G3c_crystal_specificity"]
    g3c_c = {
        "crystal_buried_gt_exposed_9of10": bool(
            g3c_d["bur_gt_exp_n_pdbs"] >= 9 and g3c_d["bur_gt_exp_signflip_p"] <= 0.01
        ),
        "crystal_pure_donors_gt_same_pol_9of10": bool(
            g3c_d["pure_donors"]["n_pdbs_gt_zero"] >= 9 and g3c_d["pure_donors"]["signflip_p"] <= 0.01
        ),
        "crystal_pure_acceptors_gt_same_pol_9of10": bool(
            g3c_d["pure_acceptors"]["n_pdbs_gt_zero"] >= 9 and g3c_d["pure_acceptors"]["signflip_p"] <= 0.01
        ),
    }

    ns4 = b4["native_bb_summary"]
    ps4 = b4["perturbed_bb_summary"]
    pliv = ps4["arms"]["living_born_occl"]
    g4_c = {
        "native_bb_stable_drift_lt_020A": bool(
            ns4["living_mean_ca_drift_ang"] < 0.20 and ns4["living_n_pdbs_drift_lt_025A"] == 10
        ),
        "perturbed_bb_ca_recovered_9of10": bool(
            pliv["n_pdbs_ca_recovered"] >= 9
            and pliv["ca_recovered_signflip_p"] <= 0.01
            and pliv["mean_ca_rel_improve"] >= 0.10
        ),
        "living_backrub_beats_clash_only_8of10": bool(
            ps4["living_beats_clash_only"]["n_pdbs_better"] >= 8
            and ps4["living_beats_clash_only"]["signflip_p"] <= 0.05
        ),
    }

    ax_txt = axioms_txt_path.read_text(encoding="utf-8") if axioms_txt_path.exists() else ""
    ax_n = ax_txt.count("depends on axioms:")
    liv_fp_ok = (
        float(b2["eval_max_fp_residual_living"]) < 1e-11
        and float(b2["search_max_fp_residual_living"]) < 1e-11
        and float(b3["eval_max_fp_residual_living"]) < 1e-11
        and float(b3["search_max_fp_residual_living"]) < 1e-11
        and float(b4["backrub_max_fp_residual_living"]) < 1e-11
    )
    g5_c = {
        "lean_axioms_36_zero_sorry": bool(ax_n == 36 and "sorryAx" not in ax_txt),
        "git_tree_clean": bool(not git_dirty),
        "living_fp_residuals_lt_1e11": bool(liv_fp_ok),
    }

    g1 = all(g1_c.values())
    g2 = all(g2_c.values())
    g3a = all(g3a_c.values())
    g3b = all(g3b_c.values())
    g3c = all(g3c_c.values())
    g3 = g3a and g3b and g3c
    g4 = all(g4_c.values())
    g5_prov = all(g5_c.values())
    return {
        "G1": g1, "G2": g2,
        "G3": g3, "G3a": g3a, "G3b": g3b, "G3c": g3c,
        "G4": g4, "G5_driver_provisional": g5_prov,
        "checks": {
            "G1": g1_c, "G2": g2_c,
            "G3a": g3a_c, "G3b": g3b_c, "G3c": g3c_c,
            "G4": g4_c, "G5_driver_provisional": g5_c,
        },
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Rung 31 Stage B.2 Prospective Driver")
    ap.add_argument("--out-dir", type=Path, default=OUT_DOC_DEFAULT)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--allow-dirty", action="store_true")
    args = ap.parse_args()

    git_head, git_dirty = _git_info()
    if git_dirty and not args.allow_dirty:
        raise RuntimeError("Refusing confirmatory run on dirty git tree (pass --allow-dirty only for dev tests).")

    upstream_hashes: Dict[str, str] = {}
    for rel, expected in sorted(UPSTREAM_PINS.items()):
        fp = REPO_ROOT / rel
        if not fp.exists():
            raise FileNotFoundError(f"Missing pinned upstream file: {rel}")
        got = sha256_file(fp)
        if got != expected:
            raise ValueError(f"Upstream pin mismatch on {rel}: expected {expected}, got {got}")
        upstream_hashes[rel] = got

    locked_hashes: Dict[str, str] = {}
    for rel in sorted(LOCKED_STAGEB2_FILES):
        fp = REPO_ROOT / rel
        if not fp.exists():
            raise FileNotFoundError(f"Missing locked Stage B.2 file: {rel}")
        locked_hashes[rel] = sha256_file(fp)

    bundle_manifest = {"upstream_pins": upstream_hashes, "locked_stageB2_files": locked_hashes}
    pre_run_bundle_sha256 = sha256_bytes(canonical_json_bytes(bundle_manifest))

    out_dir: Path = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    src_axioms = OUT_DOC_DEFAULT / "axioms.txt"
    dst_axioms = out_dir / "axioms.txt"
    if src_axioms.resolve() != dst_axioms.resolve():
        shutil.copy2(src_axioms, dst_axioms)

    t0 = time.time()
    cfg = sb1.load_sealed_constants()
    b2_sb1 = json.loads((STAGEB1_DOC / "block2_maxstress_tess_split.json").read_text(encoding="utf-8"))
    tables_all = b2_sb1["tables"]
    fast_clr = FastExactCLR(cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"])

    print("[Stage B.2] Running Block 1 (Isolated Physics, SO(3) Backrub, FastExactCLR & Zero Over-Forgiveness)...", flush=True)
    b1 = compute_block1_stageB2(cfg, tables_all, fast_clr)
    print(f"[Stage B.2] Block 1 done ({time.time() - t0:.2f}s). Running Block 2 (Non-Blind Stage B.1 10-PDB Regression)...", flush=True)
    t1 = time.time()
    b2 = compute_block2_stageB1_regression(cfg, tables_all, max_workers=args.workers)
    print(f"[Stage B.2] Block 2 done ({time.time() - t1:.2f}s). Running Blocks 3-4 (Strictly Blind X-Ray 10-PDB Panel)...", flush=True)
    t2 = time.time()
    b3, b4 = compute_block3_and_block4_blind(cfg, tables_all, max_workers=args.workers)
    print(f"[Stage B.2] Blocks 3-4 done ({time.time() - t2:.2f}s). Writing sealed receipts...", flush=True)

    b1_sha = write_json_with_sha256(out_dir / "block1_isolated_invariants.json", b1)
    b2_sha = write_json_with_sha256(out_dir / "block2_stageB1_regression.json", b2)
    b3_sha = write_json_with_sha256(out_dir / "block3_blind_packing.json", b3)
    b4_sha = write_json_with_sha256(out_dir / "block4_blind_backrub.json", b4)

    source_obj = {
        "schema": "rung31_stageB2_source_v1_1",
        "git_head": git_head,
        "git_dirty": git_dirty,
        "workers": int(args.workers),
        "pre_run_bundle_sha256": pre_run_bundle_sha256,
        "upstream_pins": upstream_hashes,
        "locked_stageB2_files": locked_hashes,
        "outputs_sha256": {
            "block1_isolated_invariants.json": b1_sha,
            "block2_stageB1_regression.json": b2_sha,
            "block3_blind_packing.json": b3_sha,
            "block4_blind_backrub.json": b4_sha,
        },
    }
    source_sha = write_json_with_sha256(out_dir / "source.json", source_obj)

    gates = evaluate_gates_stageB2(b1, b2, b3, b4, dst_axioms, git_dirty)
    summary_obj = {
        "schema": "rung31_stageB2_summary_v1_1",
        "pre_run_bundle_sha256": pre_run_bundle_sha256,
        "source_sha256": source_sha,
        "gates": gates,
    }
    write_json_with_sha256(out_dir / "summary.json", summary_obj)

    print(
        f"[Stage B.2] COMPLETE in {time.time() - t0:.2f}s | Gates: "
        f"G1={gates['G1']} G2={gates['G2']} "
        f"G3={gates['G3']} (G3a={gates['G3a']} G3b={gates['G3b']} G3c={gates['G3c']}) "
        f"G4={gates['G4']} G5_prov={gates['G5_driver_provisional']}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

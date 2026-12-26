"""Rung 31 Stage A.6 (v1.0.0) — Zero-Parameter Smooth Connolly-Richards SES
Quantum-SCRF & All-Atom Protein Transfer Bridge.

Directly tests BOTH zero-parameter physical hypotheses motivated by Stage A.5
with ZERO continuous fitted parameters, ZERO neural networks, ZERO empirical
rotamer or max-ASA lookup tables, and Lean 4 formal proofs
(`Tools/SmoothDielectricAllAtomBridge.lean`):

  - Block 1: Watertight zero-parameter Connolly-Richards Solvent-Excluded Surface
    (`build_ses_watertight`: exact morphological closing of K_vdW by sealed Stage A
    water probe B(R_w), preserving single spheres identically) verified on analytical
    Born / Onsager / 60-term Kirkwood spheres at eps_oil and eps_w, pure 2-solvent
    variational QM-SCRF immiscibility (H2O, chair C6H12), and living vs. frozen-bulk
    curved CliffordCLR across both water and oil.
  - Block 2: Exact continuous-density variational Quantum SCRF (`QM-SCRF`) coupling
    our untouched, pinned Stage A LP096 C99 quantum engine directly to the symmetrized
    IEF-PCM reaction-field Green's operator in BOTH water (Omega_SES, eps_w) and oil
    (K_SAS,oil, eps_oil) across all 24 molecules (22 Stage A species + sealed trans-NMA
    + sealed Stage A.5 Ac-Pyr) in living & frozen arms, with 3 nested ablations
    (`ESP_SES`, `QM_rigid_SES`, primary `QM_SCRF_SES`), full E(3)+reflection checks
    (all 24 ESP_SES + 6 representative QM_SCRF_SES), 194-vs-386 mesh convergence,
    repeat RW1988 (N=14) & 4-ion separation, and peptide-context proline transfer.
  - Block 3A: Zero-parameter covalent all-atom side-chain builder & deterministic
    2-pass Gauss-Seidel steric-clash rotamer packer (`pack_allatom_sidechains`, exact
    closed 5-membered PRO ring, exact L-Ile (2S,3S) & L-Thr (2S,3R) chiralities,
    SE(3)-invariant) upgrading the locked Phase 5 recognition & breathing benchmark
    (`1VII, 1CRN, 1PGB`; 144 decoys + 3 natives + 75x3 breathing states with fixed
    base-state rotamers) from single-sphere CB to exact analytical all-atom side-chain
    exposed surface area, alongside 200-seed shuffled AA-weight nulls.
  - Block 3B: Crystal all-atom, backbone-rebuilt all-atom, and single-sphere burial
    plus rebuilt-vs-crystal burial fidelity across all 10 scales x 200-seed permutation
    nulls on:
      (1) Repeat 3-PDB panel (`1LE1, 1L2Y, 1FSD`; 54 non-GLY),
      (2) Repeat Stage A.5 10-PDB panel (`698` non-GLY),
      (3) Strictly blind fresh 10-protein biologically monomeric (`REMARK 350 MONOMERIC`),
          zero-unmodeled-residue (`REMARK 465 = 0`), ligand-free globular PDB panel
          (`1ACF, 1BDD, 1FEX, 1HOE, 1K85, 1LZ1, 1POU, 1VCC, 1WIT, 2RN2`; `858` non-GLY).
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import ctypes
import gzip
import hashlib
import json
import math
import os
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from pathlib import Path
from statistics import fmean
import subprocess
import sys
import tempfile
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.linalg import eigh
from scipy.special import erf
from scipy.stats import spearmanr

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
LP_DIR = REPO_ROOT / "experiments" / "lattice_physics"
for _p in (str(TOOLS_DIR), str(LP_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import amino_chemistry as ac
import dielectric_burial_bridge as dbb
import exp_lp096_living_covalent_bonding_and_cgc as lp96
import hydration_zero_point as hzp
import oil_water_transfer as owt

T_PHYS_K = hzp.T_PHYS_K
KB_KCAL_PER_MOL_K = hzp.KB_KCAL_PER_MOL_K
BOHR_TO_ANG = hzp.BOHR_TO_ANG
ANG_TO_BOHR = 1.0 / BOHR_TO_ANG
HA_TO_KCAL = ac.HA_TO_KCAL
COULOMB_KCAL_ANG = hzp.COULOMB_KCAL_ANG
AU_TO_DEBYE = ac.AU_TO_DEBYE
KCAL_A2_TO_MN_M = 694.77
AA_ORDER_20 = list(hzp.AA_ORDER_20)
AA_TO_CODE = {aa: idx for idx, aa in enumerate(AA_ORDER_20)}
SHUFFLE_SEEDS = list(hzp.SHUFFLE_SEEDS)

STAGEA_DOC = REPO_ROOT / "docs" / "audits" / "amino-chemistry"
STAGEA2_DOC = REPO_ROOT / "docs" / "audits" / "whole-shell-hydration"
STAGEA3_DOC = REPO_ROOT / "docs" / "audits" / "hydration-zero-point"
STAGEA4_DOC = REPO_ROOT / "docs" / "audits" / "oil-water-transfer"
STAGEA5_DOC = REPO_ROOT / "docs" / "audits" / "dielectric-burial-bridge"
HYD_DOC = REPO_ROOT / "docs" / "audits" / "hydration-shell"
PDB_3_DIR = LP_DIR / "data" / "pdb_rung30_v1"
PDB_10_A5_DIR = LP_DIR / "data" / "pdb_stageA5_globular_v1"
PDB_10_A6_DIR = LP_DIR / "data" / "pdb_stageA6_blind10_v1"
BSE_PATH = LP_DIR / "data" / "bse_pople_bio_v1.json"
OUT_DOC_DEFAULT = REPO_ROOT / "docs" / "audits" / "smooth-dielectric-allatom-bridge"

LP96_C99_PIN = "efe7cba95bc70d6ef77d1b8989750fcb6140a18e65ac8b53536bee196198b8dc"
PANEL_3_PIDS = ("1le1", "1l2y", "1fsd")
PANEL_10_A5_PIDS = ("1bta", "1enh", "1mjc", "1r69", "1ris", "1shg", "1tit", "1ubq", "2abd", "2ci2")
PANEL_10_A6_PIDS = ("1acf", "1bdd", "1fex", "1hoe", "1k85", "1lz1", "1pou", "1vcc", "1wit", "2rn2")
E3_QM_SPECIES = ("ALA", "PHE", "TRP", "ASN", "LYS", "ASP")

RW1988_NEUTRAL14_KCAL = dict(owt.RW1988_NEUTRAL14_KCAL)
HYDROPHOBIC8_RW = owt.HYDROPHOBIC8_RW
HYDROPHILIC5_RW = owt.HYDROPHILIC5_RW
IONIC_4 = owt.IONIC_4
ALKANES_4 = owt.ALKANES_4

SYM_TO_Z = {"H": 1.0, "C": 6.0, "N": 7.0, "O": 8.0, "P": 15.0, "S": 16.0}

# All 40 immutable pinned upstream inputs
UPSTREAM_PINS: Dict[str, str] = {
    **dbb.UPSTREAM_PINS,
    "docs/audits/dielectric-burial-bridge/block2_iefpcm_aa.json":
        "ed636b77a8e61f3588b7a66b3b8ef8933cf1e87b31a6ec9e47d4f21c6c913f26",
    "experiments/lattice_physics/data/pdb_stageA6_blind10_v1/pdb_00001acf.pdb.gz":
        "64ffb431b72fac7d91cd99e57e465582f99dc41b9d0bcf0663f7f0260047028a",
    "experiments/lattice_physics/data/pdb_stageA6_blind10_v1/pdb_00001bdd.pdb.gz":
        "8bdd2f4c0ca420a7da3e7603ddb718e02ad18164401b19889d7665945b127479",
    "experiments/lattice_physics/data/pdb_stageA6_blind10_v1/pdb_00001fex.pdb.gz":
        "26fd0b68f961ca86b53fd22fbeded690f1d165a584463741fd2539270295644a",
    "experiments/lattice_physics/data/pdb_stageA6_blind10_v1/pdb_00001hoe.pdb.gz":
        "680bf1d2a98b23a405f2adee63d26baf0c56bfc975b32d1892ead74d99dac5c4",
    "experiments/lattice_physics/data/pdb_stageA6_blind10_v1/pdb_00001k85.pdb.gz":
        "819ac185191feeda614aca4064fa2475017cb34f22944bac8f50de532774dbcb",
    "experiments/lattice_physics/data/pdb_stageA6_blind10_v1/pdb_00001lz1.pdb.gz":
        "7a2d2a5346ce67457861afe49b59b14228fb3db642b4f7525ca2e69422f9da92",
    "experiments/lattice_physics/data/pdb_stageA6_blind10_v1/pdb_00001pou.pdb.gz":
        "af02cf97fc9304d98de2492a2d691aef45cfc6155e50228ce0b7e2e4e4657a62",
    "experiments/lattice_physics/data/pdb_stageA6_blind10_v1/pdb_00001vcc.pdb.gz":
        "c1f717d50c2c06859981ec244685c9705ece4f964d227e3f363d6740690eabb3",
    "experiments/lattice_physics/data/pdb_stageA6_blind10_v1/pdb_00001wit.pdb.gz":
        "55812b2de60d59596b0f62626c93998caea62343e53ca5daa667a40bffdaf0c9",
    "experiments/lattice_physics/data/pdb_stageA6_blind10_v1/pdb_00002rn2.pdb.gz":
        "f0a759779fd06482b0f0bcebbe3ef45d4643d8c56c3f5a173a2ecc18e3ceb011",
}
assert len(UPSTREAM_PINS) == 40

FIB_194 = hzp.fib_sphere(194)
FIB_386 = hzp.fib_sphere(386)
GL_192_D, GL_192_W = hzp.axisymmetric_gl_sphere(16, 12)
GL_384_D, GL_384_W = hzp.axisymmetric_gl_sphere(24, 16)

# Worker-process globals for parallel LP096 QM-SCRF execution
_W_LIB: Optional[ctypes.CDLL] = None
_W_BSE: Optional[Dict[str, Any]] = None


def _init_qm_worker(so_path: str, bse_path: str) -> None:
    global _W_LIB, _W_BSE
    _W_LIB = lp96.get_c99_lib(so_path)
    _W_BSE = lp96.load_bse_bases(Path(bse_path))


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(p: Path) -> str:
    return sha256_bytes(p.read_bytes())


def encode_json(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def write_sealed_json(out_dir: Path, name: str, obj: Any) -> str:
    raw = encode_json(obj)
    dig = sha256_bytes(raw)
    (out_dir / name).write_bytes(raw)
    (out_dir / f"{name}.sha256").write_text(f"{dig}  {name}\n", encoding="utf-8")
    return dig


def git_info() -> Dict[str, Any]:
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True).strip()
    branch = subprocess.check_output(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=REPO_ROOT, text=True).strip()
    dirty = bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=REPO_ROOT, text=True).strip())
    return {"head": head, "branch": branch, "dirty": dirty}


# =============================================================================
# Core Physics 1: Watertight Zero-Parameter Connolly-Richards SES & IEF-PCM
# =============================================================================

def _single_sphere_frame(c0: np.ndarray, chg_xyz: np.ndarray) -> Tuple[np.ndarray, bool]:
    rel = chg_xyz - c0[None, :]
    nz = np.flatnonzero(np.linalg.norm(rel, axis=1) > 1e-12)
    if len(nz) == 0:
        return np.eye(3, dtype=np.float64), False
    pts_nz = rel[nz]
    evals, evecs = np.linalg.eigh(pts_nz.T @ pts_nz)
    if evals[1] <= 1e-12 * max(float(evals[2]), 1e-30):
        ez = evecs[:, 2]
        ref = np.array([1.0, 0.0, 0.0]) if abs(float(ez[0])) < 0.9 else np.array([0.0, 1.0, 0.0])
        ex = np.cross(ez, ref)
        ex /= float(np.linalg.norm(ex))
        return np.column_stack([ex, np.cross(ez, ex), ez]), True
    Q, _ = hzp.intrinsic_frame(np.vstack([c0[None, :], chg_xyz[nz]]), 0)
    return Q, False


def build_union_spheres_surface(
    cav_xyz: np.ndarray,
    cav_radii: np.ndarray,
    chg_xyz: Optional[np.ndarray] = None,
    n_pts: int = 194,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exposed boundary tessellation of a sphere union K = U_i B(c_i, R_i) (used for oil K_SAS,oil)."""
    C = np.asarray(cav_xyz, dtype=np.float64)
    R = np.asarray(cav_radii, dtype=np.float64)
    Xq = C if chg_xyz is None else np.asarray(chg_xyz, dtype=np.float64)
    if n_pts == 194:
        fp, fw, gp, gw = FIB_194, np.full(194, 1.0 / 194.0), GL_192_D, GL_192_W
    elif n_pts == 386:
        fp, fw, gp, gw = FIB_386, np.full(386, 1.0 / 386.0), GL_384_D, GL_384_W
    else:
        raise ValueError(f"Unsupported n_pts={n_pts}")
    n = len(R)
    pts_l, nrm_l, w_l = [], [], []
    for i in range(n):
        Ri = float(R[i])
        ci = C[i]
        if n == 1:
            Q, is_col = _single_sphere_frame(ci, Xq)
        else:
            Q, is_col = hzp.intrinsic_frame(C, i)
        bd, bw = (gp, gw) if is_col else (fp, fw)
        nrm = bd @ Q.T
        cand = ci[None, :] + Ri * nrm
        keep = np.ones(len(bd), dtype=bool)
        for j in range(n):
            if j == i:
                continue
            d2 = np.sum((cand - C[j][None, :]) ** 2, axis=1)
            keep &= d2 > (float(R[j]) ** 2) * (1.0 + 1e-12)
        if np.any(keep):
            pts_l.append(cand[keep])
            nrm_l.append(nrm[keep])
            w_l.append((4.0 * math.pi * Ri * Ri) * bw[keep])
    return np.vstack(pts_l), np.vstack(nrm_l), np.concatenate(w_l)


def _min_dist2_to_arc(
    p: np.ndarray, tc: np.ndarray, rt: float, e1: np.ndarray, e2: np.ndarray, u: np.ndarray,
    ph_lo: float, ph_hi: float, is_full: bool,
) -> float:
    """Exact closed-form minimum squared distance from point p to circular arc
    y(phi) = tc + rt * (cos(phi)*e1 + sin(phi)*e2), phi in [ph_lo, ph_hi]."""
    v = p - tc
    vx = float(np.dot(v, e1))
    vy = float(np.dot(v, e2))
    vz = float(np.dot(v, u))
    base = vx * vx + vy * vy + vz * vz + rt * rt
    rxy = math.hypot(vx, vy)
    if rxy < 1e-14:
        return base
    if is_full:
        return base - 2.0 * rt * rxy
    phi_p = math.atan2(vy, vx)
    d_lo = (phi_p - ph_lo) % (2.0 * math.pi)
    if d_lo <= (ph_hi - ph_lo) + 1e-12:
        return base - 2.0 * rt * rxy
    c_best = max(vx * math.cos(ph_lo) + vy * math.sin(ph_lo), vx * math.cos(ph_hi) + vy * math.sin(ph_hi))
    return base - 2.0 * rt * c_best


def _order_convex_spherical_polygon(v_list: List[np.ndarray]) -> List[np.ndarray]:
    """Order unit contact vectors on a hemisphere into cyclic boundary order around their centroid
    via gnomonic tangent-plane 2D convex hull (exact O(3)-equivariant & permutation-invariant)."""
    V = np.asarray(v_list, dtype=np.float64)
    if len(V) <= 3:
        return list(V)
    vm = np.sum(V, axis=0)
    vm /= float(np.linalg.norm(vm))
    d_perp = V - (V @ vm)[:, None] * vm[None, :]
    n_perp = np.linalg.norm(d_perp, axis=1)
    i0 = int(np.argmax(n_perp))
    b1 = d_perp[i0] / max(float(n_perp[i0]), 1e-15)
    b2 = np.cross(vm, b1)
    dots = V @ vm
    pts2 = np.column_stack([(V @ b1) / np.maximum(dots, 1e-9), (V @ b2) / np.maximum(dots, 1e-9)])
    idx_s = sorted(range(len(pts2)), key=lambda i: (round(float(pts2[i, 0]), 8), round(float(pts2[i, 1]), 8)))

    def cross2(o: int, a: int, b: int) -> float:
        return float((pts2[a, 0] - pts2[o, 0]) * (pts2[b, 1] - pts2[o, 1]) - (pts2[a, 1] - pts2[o, 1]) * (pts2[b, 0] - pts2[o, 0]))

    lo: List[int] = []
    for i in idx_s:
        while len(lo) >= 2 and cross2(lo[-2], lo[-1], i) <= -1e-8:
            lo.pop()
        lo.append(i)
    hi: List[int] = []
    for i in reversed(idx_s):
        while len(hi) >= 2 and cross2(hi[-2], hi[-1], i) <= -1e-8:
            hi.pop()
        hi.append(i)
    hull = lo[:-1] + hi[:-1]
    return [V[i] for i in hull]


def build_ses_watertight(
    cav_xyz: np.ndarray,
    cav_radii: np.ndarray,
    r_probe: float,
    chg_xyz: Optional[np.ndarray] = None,
    n_pts: int = 194,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Watertight zero-parameter Connolly-Richards Solvent-Excluded Surface (SES):
    morphological closing Omega_SES(K_vdW, R_probe) composed of:
      (1) Contact patches on B(c_i, R_i) whose probe B(c_i + (R_i+R_p)n, R_p) is accessible,
      (2) Concave-spherical polygon patches from tangency-admissible open-ball probe centers
          clustered at 5e-4 A (handling exact and near-exact 4+-atom symmetry continuously via
          symmetric centroid fan-triangulation and exact Van Oosterom-Strackee solid angles),
      (3) Toroidal re-entrant patches on exact analytical exposed SAS-seam arcs with spindle
          cutoff cos(alpha) < r_t / R_p,
    with every re-entrant point trimmed against ALL non-incident clustered probes (by unique probe
    index, including opposite-side mirror twins) and ALL non-incident exposed toroidal arcs via
    closed-form point-to-arc distance. Preserves isolated spheres identically (`ses_single_sphere_exact`)
    and is strictly O(3) + improper reflection + translation equivariant."""
    C = np.asarray(cav_xyz, dtype=np.float64)
    R = np.asarray(cav_radii, dtype=np.float64)
    assert r_probe > 0.0
    n = len(R)
    if n_pts == 194:
        fp, fw, gp, gw = FIB_194, np.full(194, 1.0 / 194.0), GL_192_D, GL_192_W
        na_max, nsub_max = 4, 3
    elif n_pts == 386:
        fp, fw, gp, gw = FIB_386, np.full(386, 1.0 / 386.0), GL_384_D, GL_384_W
        na_max, nsub_max = 6, 4
    else:
        raise ValueError(f"Unsupported n_pts={n_pts}")

    if n == 1:
        ci = C[0]
        Ri = float(R[0])
        Xq = C if chg_xyz is None else np.asarray(chg_xyz, dtype=np.float64)
        Q, is_col = _single_sphere_frame(ci, Xq)
        bd, bw = (gp, gw) if is_col else (fp, fw)
        nrm = bd @ Q.T
        return ci[None, :] + Ri * nrm, nrm, (4.0 * math.pi * Ri * Ri) * bw

    Rs = R + r_probe
    ds = math.sqrt(4.0 * math.pi / float(n_pts)) * r_probe
    A_tgt = ds * ds
    TWO_PI = 2.0 * math.pi
    EPS_TANG = 1e-6
    EPS_CLUST = 5e-4
    pts_l: List[np.ndarray] = []
    nrm_l: List[np.ndarray] = []
    w_l: List[np.ndarray] = []

    # 1. Convex contact patches
    for i in range(n):
        Ri = float(R[i])
        Ris = float(Rs[i])
        ci = C[i]
        Q, is_col = hzp.intrinsic_frame(C, i)
        bd, bw = (gp, gw) if is_col else (fp, fw)
        nrm = bd @ Q.T
        probe = ci[None, :] + Ris * nrm
        keep = np.ones(len(bd), dtype=bool)
        for j in range(n):
            if j == i:
                continue
            d2 = np.sum((probe - C[j][None, :]) ** 2, axis=1)
            keep &= d2 > (float(Rs[j]) ** 2) * (1.0 + 1e-12)
        if np.any(keep):
            pts_l.append(ci[None, :] + Ri * nrm[keep])
            nrm_l.append(nrm[keep])
            w_l.append((4.0 * math.pi * Ri * Ri) * bw[keep])

    # 2. Analytical exposed torus arcs (needed for both toroidal tiling and competing-arc trimming)
    torus_records: List[Tuple[int, int, float, np.ndarray, float, float, np.ndarray, np.ndarray, np.ndarray, List[Tuple[float, float, bool]]]] = []
    for i in range(n):
        for j in range(i + 1, n):
            dv = C[j] - C[i]
            dij = float(np.linalg.norm(dv))
            if dij <= abs(Rs[i] - Rs[j]) + 1e-10 or dij >= Rs[i] + Rs[j] - 1e-10:
                continue
            u = dv / dij
            hi = (Rs[i] ** 2 - Rs[j] ** 2 + dij ** 2) / (2.0 * dij)
            rt2 = Rs[i] ** 2 - hi ** 2
            if rt2 <= 1e-12:
                continue
            rt = math.sqrt(rt2)
            tc = C[i] + hi * u

            e1 = None
            best_nv = 1e-6
            for k in range(n):
                if k == i or k == j:
                    continue
                vp = (C[k] - tc) - float(np.dot(C[k] - tc, u)) * u
                nv = float(np.linalg.norm(vp))
                if nv > best_nv + 1e-9:
                    best_nv = nv
                    e1 = vp / nv
            if e1 is None:
                ref = np.array([1.0, 0.0, 0.0]) if abs(float(u[0])) < 0.8 else np.array([0.0, 1.0, 0.0])
                e1 = np.cross(u, ref)
                e1 /= float(np.linalg.norm(e1))
            else:
                e1 = e1 - float(np.dot(e1, u)) * u
                e1 /= float(np.linalg.norm(e1))
            e2 = np.cross(u, e1)

            blocked: List[Tuple[float, float]] = []
            fully_blocked = False
            for k in range(n):
                if k == i or k == j:
                    continue
                wk = C[k] - tc
                d1 = float(np.dot(wk, e1))
                d2 = float(np.dot(wk, e2))
                rkp = math.hypot(d1, d2)
                rhs = float(np.dot(wk, wk)) + rt * rt - float(Rs[k]) ** 2
                if rkp < 1e-12:
                    if rhs <= 1e-12:
                        fully_blocked = True
                        break
                    continue
                cth = rhs / (2.0 * rt * rkp)
                if cth <= -1.0 + 1e-12:
                    fully_blocked = True
                    break
                if cth >= 1.0 - 1e-12:
                    continue
                pk = math.atan2(d2, d1) % TWO_PI
                dp = math.acos(max(-1.0, min(1.0, cth)))
                lo = (pk - dp) % TWO_PI
                span = 2.0 * dp
                if lo + span <= TWO_PI:
                    blocked.append((lo, lo + span))
                else:
                    blocked.append((lo, TWO_PI))
                    blocked.append((0.0, lo + span - TWO_PI))
            if fully_blocked:
                continue

            if not blocked:
                exposed: List[Tuple[float, float, bool]] = [(0.0, TWO_PI, True)]
            else:
                blocked.sort()
                mg = [list(blocked[0])]
                for lo, hb in blocked[1:]:
                    if lo <= mg[-1][1] + 1e-12:
                        mg[-1][1] = max(mg[-1][1], hb)
                    else:
                        mg.append([lo, hb])
                rexp: List[Tuple[float, float]] = []
                cur = 0.0
                for lo, hb in mg:
                    if lo > cur + 1e-10:
                        rexp.append((cur, lo))
                    cur = max(cur, hb)
                if cur < TWO_PI - 1e-10:
                    rexp.append((cur, TWO_PI))
                if not rexp:
                    continue
                if len(rexp) >= 2 and rexp[0][0] < 1e-12 and abs(rexp[-1][1] - TWO_PI) < 1e-12:
                    rexp = rexp[1:-1] + [(rexp[-1][0], TWO_PI + rexp[0][1])]
                exposed = [(a, b, False) for a, b in rexp if (b - a) * rt >= 2.0 * EPS_CLUST]
            if not exposed:
                continue
            torus_records.append((i, j, dij, u, hi, rt, tc, e1, e2, exposed))

    # 3. Tangency-admissible open-ball triple probes + connected-component clustering
    raw_tp: List[Tuple[np.ndarray, Tuple[int, int, int]]] = []
    for i in range(n):
        for j in range(i + 1, n):
            dij = float(np.linalg.norm(C[j] - C[i]))
            if dij <= abs(Rs[i] - Rs[j]) + 1e-10 or dij >= Rs[i] + Rs[j] - 1e-10:
                continue
            for k in range(j + 1, n):
                dik = float(np.linalg.norm(C[k] - C[i]))
                djk = float(np.linalg.norm(C[k] - C[j]))
                if dik <= abs(Rs[i] - Rs[k]) + 1e-10 or dik >= Rs[i] + Rs[k] - 1e-10:
                    continue
                if djk <= abs(Rs[j] - Rs[k]) + 1e-10 or djk >= Rs[j] + Rs[k] - 1e-10:
                    continue
                ex = (C[j] - C[i]) / dij
                v2 = C[k] - C[i]
                x2 = float(np.dot(v2, ex))
                v2p = v2 - x2 * ex
                y2 = float(np.linalg.norm(v2p))
                if y2 < 1e-10:
                    continue
                ey = v2p / y2
                ez = np.cross(ex, ey)
                x = (Rs[i] ** 2 - Rs[j] ** 2 + dij ** 2) / (2.0 * dij)
                y = (Rs[i] ** 2 - Rs[k] ** 2 + x2 ** 2 + y2 ** 2 - 2.0 * x2 * x) / (2.0 * y2)
                z2 = Rs[i] ** 2 - x * x - y * y
                if z2 <= 1e-12:
                    continue
                z = math.sqrt(z2)
                for sgn in (1.0, -1.0):
                    yt = C[i] + x * ex + y * ey + sgn * z * ez
                    if any(
                        float(np.linalg.norm(yt - C[m])) < float(Rs[m]) - EPS_TANG
                        for m in range(n) if m not in (i, j, k)
                    ):
                        continue
                    raw_tp.append((yt, (i, j, k)))

    n_rt = len(raw_tp)
    visited = [False] * n_rt
    clusters: List[Tuple[np.ndarray, List[int]]] = []
    for idx0 in range(n_rt):
        if visited[idx0]:
            continue
        stack = [idx0]
        visited[idx0] = True
        comp: List[int] = []
        while stack:
            u_i = stack.pop()
            comp.append(u_i)
            yu = raw_tp[u_i][0]
            for v_i in range(n_rt):
                if not visited[v_i] and float(np.linalg.norm(yu - raw_tp[v_i][0])) < EPS_CLUST:
                    visited[v_i] = True
                    stack.append(v_i)
        yc = np.mean([raw_tp[u_i][0] for u_i in comp], axis=0)
        atoms_set = set()
        for u_i in comp:
            atoms_set.update(raw_tp[u_i][1])
        for m in range(n):
            if abs(float(np.linalg.norm(yc - C[m])) - float(Rs[m])) < EPS_CLUST:
                atoms_set.add(m)
        clusters.append((yc, sorted(atoms_set)))

    rp2_trim = (r_probe ** 2) * (1.0 - 1e-8)

    def _is_inside_other_probe(
        p: np.ndarray,
        skip_cluster_idx: int = -1,
        skip_cluster_atoms: Optional[set] = None,
        skip_torus_pair: Optional[Tuple[int, int]] = None,
    ) -> bool:
        for c_idx, (y0, atoms0) in enumerate(clusters):
            if c_idx == skip_cluster_idx:
                continue
            if skip_torus_pair is not None and skip_torus_pair[0] in atoms0 and skip_torus_pair[1] in atoms0:
                continue
            if float(np.sum((p - y0) ** 2)) < rp2_trim:
                return True
        for ti, tj, _, tu, _, trt, ttc, te1, te2, texp in torus_records:
            if skip_torus_pair is not None and (ti, tj) == skip_torus_pair:
                continue
            if skip_cluster_atoms is not None and ti in skip_cluster_atoms and tj in skip_cluster_atoms:
                continue
            for ph_lo, ph_hi, isf in texp:
                if _min_dist2_to_arc(p, ttc, trt, te1, te2, tu, ph_lo, ph_hi, isf) < rp2_trim:
                    return True
        return False

    # 4. Tile clustered concave spherical polygons (k=3 triangle or k>=4 symmetric centroid fan)
    for c_idx, (yc, atoms_c) in enumerate(clusters):
        atoms_c_set = set(atoms_c)
        v_raw = [(C[a] - yc) / float(np.linalg.norm(C[a] - yc)) for a in atoms_c]
        v_poly = _order_convex_spherical_polygon(v_raw)
        k_v = len(v_poly)
        if k_v < 3:
            continue
        if k_v == 3:
            base_tris = [(v_poly[0], v_poly[1], v_poly[2])]
        else:
            vm = np.sum(v_poly, axis=0)
            vm /= float(np.linalg.norm(vm))
            base_tris = [(vm, v_poly[m], v_poly[(m + 1) % k_v]) for m in range(k_v)]
        tp_p, tp_n, tp_w = [], [], []
        for vi, vj, vk in base_tris:
            det0 = abs(float(np.dot(vi, np.cross(vj, vk))))
            den0 = 1.0 + float(np.dot(vi, vj)) + float(np.dot(vj, vk)) + float(np.dot(vk, vi))
            om0 = 2.0 * math.atan2(det0, den0)
            if om0 <= 1e-10:
                continue
            area0 = (r_probe * r_probe) * om0
            nsub = max(1, min(nsub_max, int(math.ceil(round(math.sqrt(area0 / A_tgt), 7)))))
            grid: Dict[Tuple[int, int], np.ndarray] = {}
            for a in range(nsub + 1):
                for b in range(nsub + 1 - a):
                    c = nsub - a - b
                    v = (a * vi + b * vj + c * vk) / float(nsub)
                    v /= float(np.linalg.norm(v))
                    grid[(a, b)] = v
            for a in range(nsub):
                for b in range(nsub - a):
                    tris = [(grid[(a, b)], grid[(a + 1, b)], grid[(a, b + 1)])]
                    if a + b + 1 < nsub:
                        tris.append((grid[(a + 1, b)], grid[(a + 1, b + 1)], grid[(a, b + 1)]))
                    for va, vb, vc in tris:
                        det = abs(float(np.dot(va, np.cross(vb, vc))))
                        den = 1.0 + float(np.dot(va, vb)) + float(np.dot(vb, vc)) + float(np.dot(vc, va))
                        om = 2.0 * math.atan2(det, den)
                        w_tri = (r_probe * r_probe) * om
                        if w_tri < 1e-4:
                            continue
                        mv = va + vb + vc
                        mv /= float(np.linalg.norm(mv))
                        p = yc + r_probe * mv
                        if _is_inside_other_probe(p, skip_cluster_idx=c_idx, skip_cluster_atoms=atoms_c_set):
                            continue
                        tp_p.append(p)
                        tp_n.append(-mv)
                        tp_w.append(w_tri)
        if tp_p:
            pts_l.append(np.asarray(tp_p, dtype=np.float64))
            nrm_l.append(np.asarray(tp_n, dtype=np.float64))
            w_l.append(np.asarray(tp_w, dtype=np.float64))

    # 5. Tile exposed toroidal saddle patches with exact competing-probe & competing-arc trimming
    for i, j, dij, u, hi, rt, tc, e1, e2, exposed in torus_records:
        ai = math.atan2(-hi, rt)
        aj = math.atan2(dij - hi, rt)
        if rt >= r_probe:
            segs = [(ai, aj)]
        else:
            acut = math.acos(max(-1.0, min(1.0, rt / r_probe)))
            segs = []
            if ai < -acut - 1e-9:
                segs.append((ai, min(aj, -acut)))
            if aj > acut + 1e-9:
                segs.append((max(ai, acut), aj))
        if not segs:
            continue

        tp_p, tp_n, tp_w = [], [], []
        for alo, ahi in segs:
            dal = ahi - alo
            if dal * r_probe < 2.0 * EPS_CLUST:
                continue
            na = max(1, min(na_max, int(math.ceil(round(dal * r_probe / ds, 7)))))
            xi, wi = np.polynomial.legendre.leggauss(na)
            als = 0.5 * dal * xi + 0.5 * (alo + ahi)
            wals = 0.5 * dal * wi
            for plo, phi_h, isf in exposed:
                Lp = phi_h - plo
                nph = max(6 if isf else 1, int(math.ceil(round(Lp * rt / ds, 7))))
                if isf:
                    phis = (TWO_PI / nph) * (np.arange(nph, dtype=np.float64) + 0.5)
                    wphis = np.full(nph, TWO_PI / nph)
                else:
                    xp, wp = np.polynomial.legendre.leggauss(nph)
                    phis = 0.5 * Lp * xp + 0.5 * (plo + phi_h)
                    wphis = 0.5 * Lp * wp
                for ph, wph in zip(phis, wphis):
                    er = math.cos(ph) * e1 + math.sin(ph) * e2
                    ypr = tc + rt * er
                    for al, wal in zip(als, wals):
                        ca, sa = math.cos(al), math.sin(al)
                        ra = rt - r_probe * ca
                        if ra <= 1e-12:
                            continue
                        w_el = r_probe * ra * float(wph) * float(wal)
                        if w_el < 1e-4:
                            continue
                        no = ca * er - sa * u
                        p = ypr - r_probe * no
                        if _is_inside_other_probe(p, skip_torus_pair=(i, j)):
                            continue
                        tp_p.append(p)
                        tp_n.append(no)
                        tp_w.append(w_el)
        if tp_p:
            pts_l.append(np.asarray(tp_p, dtype=np.float64))
            nrm_l.append(np.asarray(tp_n, dtype=np.float64))
            w_l.append(np.asarray(tp_w, dtype=np.float64))

    return np.vstack(pts_l), np.vstack(nrm_l), np.concatenate(w_l)


def build_iefpcm_operator(
    P: np.ndarray,
    N: np.ndarray,
    W: np.ndarray,
    eps: float,
) -> Dict[str, Any]:
    """Exact symmetrized Gaussian-boundary IEF-PCM reaction-field Green's operator Q_rf_ang
    (in Angstrom units; Q_rf_au = Q_rf_ang / BOHR_TO_ANG) with unconditional negative-semidefiniteness."""
    assert eps > 1.0, f"Dielectric constant must exceed 1, got {eps}"
    diff = P[None, :, :] - P[:, None, :]
    r2 = np.sum(diff * diff, axis=-1)
    r = np.sqrt(np.maximum(0.0, r2))

    c_self = math.sqrt(4.0 * math.pi)
    zeta = math.pi * np.sqrt(2.0 / W)
    z2 = zeta * zeta
    zab = (zeta[:, None] * zeta[None, :]) / np.sqrt(z2[:, None] + z2[None, :])
    with np.errstate(divide="ignore", invalid="ignore"):
        S = np.where(r > 1e-12, erf(zab * r) / r, c_self / np.sqrt(W)[:, None])
    np.fill_diagonal(S, c_self / np.sqrt(W))

    zr = zab * r
    ge = erf(zr) - (2.0 / math.sqrt(math.pi)) * zr * np.exp(-zr * zr)
    dot_nb = np.sum(diff * N[None, :, :], axis=-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        D = np.where(r > 1e-12, (W[None, :] / (4.0 * math.pi)) * dot_nb * ge / (r2 * r), 0.0)
    np.fill_diagonal(D, 0.0)
    np.fill_diagonal(D, 0.5 - np.sum(D, axis=1))

    es, vs = np.linalg.eigh(S)
    min_eig_S = float(es[0])
    assert min_eig_S > 0.0, f"Single-layer matrix S not SPD: min_eig={min_eig_S}"
    Sih = (vs * (es ** -0.5)[None, :]) @ vs.T
    Sh = (vs * (es ** 0.5)[None, :]) @ vs.T
    K_raw = Sih @ D @ Sh
    K_sym = 0.5 * (K_raw + K_raw.T)
    mu, V = np.linalg.eigh(K_sym)

    lam = (eps + 1.0) / (2.0 * (eps - 1.0))
    mu_c = np.clip(mu, -0.5, 0.5)
    r_mode = (0.5 + mu_c) / (lam + mu_c)
    U = Sih @ V
    Q_rf_ang = -(U * r_mode[None, :]) @ U.T
    Q_rf_ang = 0.5 * (Q_rf_ang + Q_rf_ang.T)
    closure = float(np.linalg.norm(np.sum(W[:, None] * N, axis=0))) / float(np.sum(W))
    return {
        "Q_rf_ang": Q_rf_ang,
        "Q_rf_au": Q_rf_ang / BOHR_TO_ANG,
        "n_tesserae": int(len(W)),
        "surface_area_A2": float(np.sum(W)),
        "stokes_closure": closure,
        "min_eig_S": min_eig_S,
        "mu_min_raw": float(mu[0]),
        "mu_max_raw": float(mu[-1]),
    }


def eval_esp_on_operator(
    P: np.ndarray,
    Q_rf_ang: np.ndarray,
    chg_xyz: np.ndarray,
    charges: np.ndarray,
) -> float:
    Xq = np.asarray(chg_xyz, dtype=np.float64)
    q = np.asarray(charges, dtype=np.float64)
    d_sc = np.sqrt(np.sum((P[:, None, :] - Xq[None, :, :]) ** 2, axis=-1))
    Phi = (1.0 / d_sc) @ q
    return 0.5 * COULOMB_KCAL_ANG * float(Phi @ Q_rf_ang @ Phi)


def solve_ses_esp_electrostatics(
    cav_xyz: np.ndarray,
    cav_radii: np.ndarray,
    r_probe: Optional[float],
    chg_xyz: np.ndarray,
    charges: np.ndarray,
    eps: float,
    n_pts: int = 194,
) -> Dict[str, Any]:
    if r_probe is None:
        P, N, W = build_union_spheres_surface(cav_xyz, cav_radii, chg_xyz=chg_xyz, n_pts=n_pts)
    else:
        P, N, W = build_ses_watertight(cav_xyz, cav_radii, r_probe, chg_xyz=chg_xyz, n_pts=n_pts)
    op = build_iefpcm_operator(P, N, W, eps)
    dg = eval_esp_on_operator(P, op["Q_rf_ang"], chg_xyz, charges)
    return {
        "dG_elec_kcal": dg,
        "n_tesserae": op["n_tesserae"],
        "surface_area_A2": op["surface_area_A2"],
        "stokes_closure": op["stokes_closure"],
        "min_eig_S": op["min_eig_S"],
        "mu_min_raw": op["mu_min_raw"],
        "mu_max_raw": op["mu_max_raw"],
    }


# =============================================================================
# Core Physics 2: Exact Continuous-Density Variational Quantum SCRF (LP096 C99)
# =============================================================================

def _precompute_surface_v_tri(
    lib: ctypes.CDLL,
    xyz_bohr: np.ndarray,
    bas: Dict[str, Any],
    P_bohr: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Precompute upper-triangular AO electrostatic potential integrals V^(a)_{mu,nu} = <mu|-1/|r-P_a||nu>
    at every surface tessera P_a using untouched pinned LP096 `c_compute_1e`."""
    n_atoms = len(xyz_bohr)
    n_ao = bas["n_ao"]
    M = len(P_bohr)
    iu, ju = np.triu_indices(n_ao)
    w_tri = np.where(iu == ju, 1.0, 2.0)
    V_tri = np.empty((M, len(iu)), dtype=np.float64)

    S_t = np.zeros((n_ao, n_ao), dtype=np.float64)
    T_t = np.zeros((n_ao, n_ao), dtype=np.float64)
    V_t = np.zeros((n_ao, n_ao), dtype=np.float64)
    xyz_ext = np.zeros((n_atoms + 1, 3), dtype=np.float64)
    xyz_ext[:n_atoms] = xyz_bohr
    Z_probe = np.zeros(n_atoms + 1, dtype=np.float64)
    Z_probe[n_atoms] = 1.0

    p_sh_atom = bas["sh_atom"].ctypes.data_as(lp96._C_IP)
    p_sh_L = bas["sh_L"].ctypes.data_as(lp96._C_IP)
    p_sh_ao0 = bas["sh_ao0"].ctypes.data_as(lp96._C_IP)
    p_sh_p0 = bas["sh_p0"].ctypes.data_as(lp96._C_IP)
    p_sh_np = bas["sh_np"].ctypes.data_as(lp96._C_IP)
    p_exp = bas["prim_exp"].ctypes.data_as(lp96._C_DP)
    p_coef = bas["prim_coef"].ctypes.data_as(lp96._C_DP)
    p_S = S_t.ctypes.data_as(lp96._C_DP)
    p_T = T_t.ctypes.data_as(lp96._C_DP)
    p_V = V_t.ctypes.data_as(lp96._C_DP)
    p_Z = Z_probe.ctypes.data_as(lp96._C_DP)

    for a in range(M):
        xyz_ext[n_atoms] = P_bohr[a]
        lib.c_compute_1e(
            n_atoms + 1, xyz_ext.ctypes.data_as(lp96._C_DP), p_Z,
            bas["n_shells"], p_sh_atom, p_sh_L, p_sh_ao0, p_sh_p0, p_sh_np,
            p_exp, p_coef, n_ao, p_S, p_T, p_V,
        )
        V_tri[a] = V_t[iu, ju]
    return V_tri, iu, ju, w_tri


def _run_rhf_scrf_with_handle(
    lib: ctypes.CDLL,
    handle: int,
    xyz_bohr: np.ndarray,
    Z: np.ndarray,
    bas: Dict[str, Any],
    r_vac: Dict[str, Any],
    P_ang: np.ndarray,
    Q_rf_au: np.ndarray,
    scf_tol: float = 1e-9,
    max_iter: int = 160,
) -> Dict[str, Any]:
    """Exact variational closed-shell RHF + symmetrized IEF-PCM SCRF using a prebuilt LP096 ERI handle.
    Minimizes G_SCRF(P) = (E_vac(P) - E_vac(P_vac)) + 1/2 Phi_au(P)^T Q_rf_au Phi_au(P)."""
    n_ao = bas["n_ao"]
    n_a = int(r_vac["n_a"])
    S = r_vac["S"]
    h = r_vac["h"]
    W_o = r_vac["W"]
    E_nuc = float(r_vac["E_nuc"])
    E_vac = float(r_vac["E"])
    P_bohr = P_ang / BOHR_TO_ANG

    V_tri, iu, ju, w_tri = _precompute_surface_v_tri(lib, xyz_bohr, bas, P_bohr)
    d_sb = np.sqrt(np.sum((P_bohr[:, None, :] - xyz_bohr[None, :, :]) ** 2, axis=-1))
    Phi_nuc = (1.0 / d_sb) @ Z

    # 1. Exact continuous-density rigid vacuum potential
    Phi_vac = Phi_nuc + V_tri @ (w_tri * r_vac["Ptot"][iu, ju])
    G_rigid_kcal = 0.5 * float(Phi_vac @ Q_rf_au @ Phi_vac) * HA_TO_KCAL

    # 2. Exact variational QM-SCRF DIIS iteration
    Pa = np.ascontiguousarray(r_vac["Pa"].copy(), dtype=np.float64)
    J = np.zeros((n_ao, n_ao), dtype=np.float64)
    K = np.zeros((n_ao, n_ao), dtype=np.float64)
    Kb = np.zeros((n_ao, n_ao), dtype=np.float64)
    V_rf = np.zeros((n_ao, n_ao), dtype=np.float64)

    diis_F: List[np.ndarray] = []
    diis_e: List[np.ndarray] = []
    F_prev: Optional[np.ndarray] = None
    damp_left = 0
    converged = False
    err_norm = 1e9
    it_used = 0
    Phi_sol = Phi_vac.copy()

    for it in range(max_iter):
        it_used = it + 1
        lib.c_build_jk_direct(
            handle, 0,
            Pa.ctypes.data_as(lp96._C_DP), Pa.ctypes.data_as(lp96._C_DP),
            J.ctypes.data_as(lp96._C_DP), K.ctypes.data_as(lp96._C_DP), Kb.ctypes.data_as(lp96._C_DP),
            1e-15,
        )
        Ptot = 2.0 * Pa
        Phi_sol = Phi_nuc + V_tri @ (w_tri * Ptot[iu, ju])
        q_ind = Q_rf_au @ Phi_sol
        v_tri = q_ind @ V_tri
        V_rf[iu, ju] = v_tri
        V_rf[ju, iu] = v_tri
        F = h + J - K + V_rf
        err_m = W_o @ (F @ Pa @ S - S @ Pa @ F) @ W_o
        err_norm = float(np.linalg.norm(err_m))
        if err_norm < scf_tol and it > 0:
            converged = True
            break

        if it > 0 and it % 45 == 0 and err_norm > 1e-6:
            diis_F.clear()
            diis_e.clear()
            damp_left = 4

        if damp_left > 0 and F_prev is not None:
            F_use = 0.5 * F + 0.5 * F_prev
            damp_left -= 1
        else:
            diis_F.append(F.copy())
            diis_e.append(err_m.ravel().copy())
            if len(diis_F) > 10:
                diis_F.pop(0)
                diis_e.pop(0)
            nd = len(diis_F)
            if nd >= 2:
                B = np.empty((nd + 1, nd + 1), dtype=np.float64)
                B[-1, :] = -1.0
                B[:, -1] = -1.0
                B[-1, -1] = 0.0
                for a_i in range(nd):
                    for b_i in range(a_i, nd):
                        v_ab = float(np.dot(diis_e[a_i], diis_e[b_i]))
                        B[a_i, b_i] = B[b_i, a_i] = v_ab
                rhs = np.zeros(nd + 1, dtype=np.float64)
                rhs[-1] = -1.0
                try:
                    coef = np.linalg.solve(B, rhs)[:nd]
                    F_use = sum(float(c) * fm for c, fm in zip(coef, diis_F))
                except np.linalg.LinAlgError:
                    F_use = F
                    diis_F.clear()
                    diis_e.clear()
            else:
                F_use = F
        F_prev = F.copy()
        _, Ct = eigh(W_o @ F_use @ W_o)
        C_mo = W_o @ Ct
        Pa = np.ascontiguousarray(C_mo[:, :n_a] @ C_mo[:, :n_a].T, dtype=np.float64)

    assert converged, f"QM-SCRF failed to converge after {it_used} iters (err={err_norm:.3e})"
    Ptot = 2.0 * Pa
    E_vac_at_Psol = float(np.sum(Ptot * (h + 0.5 * (J - K)))) + E_nuc
    dE_dist_kcal = (E_vac_at_Psol - E_vac) * HA_TO_KCAL
    G_rf_kcal = 0.5 * float(Phi_sol @ Q_rf_au @ Phi_sol) * HA_TO_KCAL
    G_scrf_kcal = dE_dist_kcal + G_rf_kcal
    dG_pol_kcal = G_scrf_kcal - G_rigid_kcal

    # Lowdin atomic charges & COM dipole in solvent (diagnostic only)
    D_low_sol, _ = lp96._compute_intra_atomic_lowdin(S, Ptot, bas, len(Z))
    q_low_sol = ac.compute_lowdin_charges(Z, D_low_sol, bas)
    q_low_vac = ac.compute_lowdin_charges(Z, r_vac["D_low"], bas)
    dip_vac = ac.compute_multipoles_and_e3_check(xyz_bohr, Z, q_low_vac)["dipole_debye"]
    dip_sol = ac.compute_multipoles_and_e3_check(xyz_bohr, Z, q_low_sol)["dipole_debye"]

    return {
        "E_vac_Ha": E_vac,
        "E_vac_at_Psol_Ha": E_vac_at_Psol,
        "dE_dist_kcal": dE_dist_kcal,
        "G_rf_kcal": G_rf_kcal,
        "G_QM_rigid_kcal": G_rigid_kcal,
        "G_QM_SCRF_kcal": G_scrf_kcal,
        "dG_pol_kcal": dG_pol_kcal,
        "scf_converged": bool(converged),
        "scf_iters": int(it_used),
        "scf_err": float(err_norm),
        "lowdin_dipole_vac_debye": float(dip_vac),
        "lowdin_dipole_sol_debye": float(dip_sol),
        "Phi_vac_au": Phi_vac.tolist(),
        "Phi_sol_au": Phi_sol.tolist(),
    }


def solve_molecule_qm_scrf_both_solvents(
    lib: ctypes.CDLL,
    bse: Dict[str, Any],
    symbols: List[str],
    xyz_ang: np.ndarray,
    charge: int,
    basis_name: str,
    r_vdw: np.ndarray,
    r_w: float,
    eps_w: float,
    r_c: float,
    eps_o: float,
    q_esp: Optional[np.ndarray] = None,
    n_pts: int = 194,
    scf_tol: float = 1e-9,
) -> Dict[str, Any]:
    """Run exact vacuum HF + water SES QM-SCRF + oil SAS QM-SCRF (and nested ESP_SES / QM_rigid)
    sharing a single LP096 C99 ERI handle per geometry."""
    xyz = np.asarray(xyz_ang, dtype=np.float64)
    xyz_bohr = np.ascontiguousarray(xyz / BOHR_TO_ANG, dtype=np.float64)
    Z = np.array([SYM_TO_Z[s] for s in symbols], dtype=np.float64)
    bas = lp96.build_basis(lib, bse, Z, basis_name)
    r_vac = ac.solve_scf_robust(lib, xyz_bohr, Z, bas, charge=charge, mult=1, tol=1e-10, need_grad=False)

    Pw, Nw, Ww = build_ses_watertight(xyz, r_vdw, r_w, chg_xyz=xyz, n_pts=n_pts)
    op_w = build_iefpcm_operator(Pw, Nw, Ww, eps_w)

    Po, No, Wo = build_union_spheres_surface(xyz, r_vdw + r_c, chg_xyz=xyz, n_pts=n_pts)
    op_o = build_iefpcm_operator(Po, No, Wo, eps_o)

    handle = lib.c_eri_handle_create(
        xyz_bohr.ctypes.data_as(lp96._C_DP), bas["n_shells"],
        bas["sh_atom"].ctypes.data_as(lp96._C_IP), bas["sh_L"].ctypes.data_as(lp96._C_IP),
        bas["sh_ao0"].ctypes.data_as(lp96._C_IP), bas["sh_p0"].ctypes.data_as(lp96._C_IP),
        bas["sh_np"].ctypes.data_as(lp96._C_IP), bas["prim_exp"].ctypes.data_as(lp96._C_DP),
        bas["prim_coef"].ctypes.data_as(lp96._C_DP), bas["n_ao"], 0, 1e-13,
    )
    try:
        scrf_w = _run_rhf_scrf_with_handle(lib, handle, xyz_bohr, Z, bas, r_vac, Pw, op_w["Q_rf_au"], scf_tol=scf_tol)
        scrf_o = _run_rhf_scrf_with_handle(lib, handle, xyz_bohr, Z, bas, r_vac, Po, op_o["Q_rf_au"], scf_tol=scf_tol)
    finally:
        lib.c_eri_handle_free(handle)

    esp_w = eval_esp_on_operator(Pw, op_w["Q_rf_ang"], xyz, q_esp) if q_esp is not None else None
    esp_o = eval_esp_on_operator(Po, op_o["Q_rf_ang"], xyz, q_esp) if q_esp is not None else None

    return {
        "basis": basis_name,
        "n_ao": int(bas["n_ao"]),
        "E_vac_Ha": float(r_vac["E"]),
        "vac_scf_converged": bool(r_vac["converged"]),
        "vac_scf_err": float(r_vac["err"]),
        "water_ses_n_tesserae": op_w["n_tesserae"],
        "water_ses_area_A2": op_w["surface_area_A2"],
        "water_ses_stokes_closure": op_w["stokes_closure"],
        "water_ses_min_eig_S": op_w["min_eig_S"],
        "water_ses_mu_min": op_w["mu_min_raw"],
        "water_ses_mu_max": op_w["mu_max_raw"],
        "oil_n_tesserae": op_o["n_tesserae"],
        "oil_stokes_closure": op_o["stokes_closure"],
        "oil_min_eig_S": op_o["min_eig_S"],
        "oil_mu_min": op_o["mu_min_raw"],
        "oil_mu_max": op_o["mu_max_raw"],
        "dG_elec_water_ESP_SES_kcal": esp_w,
        "dG_elec_oil_ESP_kcal": esp_o,
        "water_qm": scrf_w,
        "oil_qm": scrf_o,
    }


def _qm_worker_task(job: Dict[str, Any]) -> Tuple[str, str, Dict[str, Any]]:
    assert _W_LIB is not None and _W_BSE is not None
    res = solve_molecule_qm_scrf_both_solvents(
        _W_LIB, _W_BSE,
        job["symbols"], np.asarray(job["xyz_ang"], dtype=np.float64),
        int(job["charge"]), job["basis"],
        np.asarray(job["r_vdw"], dtype=np.float64),
        float(job["r_w"]), float(job["eps_w"]),
        float(job["r_c"]), float(job["eps_o"]),
        q_esp=np.asarray(job["q_esp"], dtype=np.float64) if job.get("q_esp") is not None else None,
        n_pts=int(job.get("n_pts", 194)),
        scf_tol=float(job.get("scf_tol", 1e-9)),
    )
    return job["tag"], job["key"], res


# =============================================================================
# Core Physics 3: Zero-Parameter All-Atom Side-Chain Builder & Steric Packer
# (Exact L-chirality including L-Ile (2S,3S), L-Thr (2S,3R), closed PRO 5-ring)
# =============================================================================

def _unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-15 else np.array([1.0, 0.0, 0.0], dtype=np.float64)


def _nerf(A: np.ndarray, B: np.ndarray, C: np.ndarray, r: float, deg_ang: float, deg_dih: float) -> np.ndarray:
    """Internal-coordinate NeRF placement of D bonded to C at bond length r, angle B-C-D,
    dihedral deg_dih (clockwise-positive around B->C, opposite sign to amino_geometries.py;
    sign-symmetric canonical grids and exact L-CA, L-Ile (2S,3S), L-Thr (2S,3R) chiralities verified)."""
    bc = _unit(C - B)
    ab = B - A
    n = np.cross(ab, bc)
    nn = float(np.linalg.norm(n))
    if nn < 1e-12:
        ref = np.array([1.0, 0.0, 0.0]) if abs(float(bc[0])) < 0.8 else np.array([0.0, 1.0, 0.0])
        n = _unit(np.cross(ref, bc))
    else:
        n = n / nn
    m = np.cross(n, bc)
    th = math.radians(deg_ang)
    ch = math.radians(deg_dih)
    return C + r * (-math.cos(th) * bc + math.sin(th) * (math.cos(ch) * m - math.sin(ch) * n))


def _place_tetrahedral_cb(N: np.ndarray, CA: np.ndarray, C: np.ndarray) -> np.ndarray:
    """Exact SE(3)-equivariant L-amino-acid tetrahedral CB placement (`1.53 A` from CA)."""
    u = _unit(N - CA)
    v = _unit(C - CA)
    bis = _unit(u + v)
    z = _unit(np.cross(u, v))
    c_bis = min(0.95, (1.0 / 3.0) / max(0.2, float(np.dot(u, bis))))
    c_z = math.sqrt(max(0.0, 1.0 - c_bis * c_bis))
    return CA + 1.53 * (-c_bis * bis + c_z * z)


def _canonical_rotamers_for_aa(aa: str) -> List[Tuple[float, ...]]:
    """Strictly zero-parameter symmetric canonical staggered sp3 / planar torsion grids.
    Zero empirical PDB rotamer frequencies or Dunbrack tables. All-trans (180 deg) comes first."""
    STAG = (180.0, -60.0, 60.0)
    PLANAR_2FOLD = (90.0, 30.0, 150.0)
    PLANAR_1FOLD = (90.0, -90.0, 30.0, -30.0, 150.0, -150.0)
    if aa in ("GLY", "ALA"):
        return [()]
    if aa == "PRO":
        return [(-25.0,), (25.0,)]  # symmetric Cg-endo / Cg-exo envelope pucker
    if aa in ("SER", "CYS", "VAL", "THR"):
        return [(c1,) for c1 in STAG]
    if aa in ("ILE", "LEU"):
        return [(c1, c2) for c1 in STAG for c2 in STAG]
    if aa == "MET":
        return [(c1, c2, c3) for c1 in STAG for c2 in STAG for c3 in STAG]
    if aa in ("ASP", "PHE", "TYR"):
        return [(c1, c2) for c1 in STAG for c2 in PLANAR_2FOLD]
    if aa in ("ASN", "HIS", "TRP"):
        return [(c1, c2) for c1 in STAG for c2 in PLANAR_1FOLD]
    if aa == "GLU":
        return [(c1, c2, c3) for c1 in STAG for c2 in STAG for c3 in PLANAR_2FOLD]
    if aa == "GLN":
        return [(c1, c2, c3) for c1 in STAG for c2 in STAG for c3 in PLANAR_1FOLD]
    if aa in ("LYS", "ARG"):
        return [(c1, c2, c3, c4) for c1 in STAG for c2 in STAG for c3 in STAG for c4 in STAG]
    raise ValueError(f"Unknown AA: {aa}")


CANONICAL_ROTAMERS: Dict[str, List[Tuple[float, ...]]] = {
    aa: _canonical_rotamers_for_aa(aa) for aa in AA_ORDER_20
}


def build_sidechain_heavy_atoms(
    aa: str,
    N: np.ndarray,
    CA: np.ndarray,
    C: np.ndarray,
    rot_params: Tuple[float, ...],
) -> List[Tuple[str, np.ndarray]]:
    """Universal covalent heavy-atom side-chain builder for all 20 canonical L-amino acids.
    Returns list of (element_symbol, xyz_ang) strictly in SE(3)-equivariant internal coordinates."""
    if aa == "GLY":
        return []
    CB = _place_tetrahedral_cb(N, CA, C)
    if aa == "ALA":
        return [("C", CB)]

    if aa == "PRO":
        # Exact closed 5-membered pyrrolidine ring CA-CB-CG-CD-N (proved in Lean 4!)
        puck_deg = float(rot_params[0])
        u_nc = _unit(CA - N)
        # In-plane direction from N toward CB side
        v_cb = CB - N
        v_perp = v_cb - float(np.dot(v_cb, u_nc)) * u_nc
        e_in = _unit(v_perp)
        th_cd = math.radians(112.0)
        CD = N + 1.47 * (math.cos(th_cd) * u_nc + math.sin(th_cd) * e_in)
        mid = 0.5 * (CB + CD)
        d_bd = float(np.linalg.norm(CD - CB))
        r_cc = 1.52
        # Defensive clamp only if a distorted decoy backbone violates 0 < d_bd < 2*r_cc
        if 0.5 * d_bd >= r_cc - 0.05:
            print(f"[stageA6] warning: PRO ring closure clamp activated (d_bd={d_bd:.4f} A)", file=sys.stderr, flush=True)
        half_d = min(0.5 * d_bd, r_cc - 0.05)
        h_cg = math.sqrt(max(1e-6, r_cc * r_cc - half_d * half_d))
        axis_bd = _unit(CD - CB)
        mid_bb = 0.5 * (N + CA)
        out_raw = mid - mid_bb
        out_raw = out_raw - float(np.dot(out_raw, axis_bd)) * axis_bd
        e_out = _unit(out_raw)
        e_nrm = _unit(np.cross(axis_bd, e_out))
        pr = math.radians(puck_deg)
        CG = mid + h_cg * (math.cos(pr) * e_out + math.sin(pr) * e_nrm)
        return [("C", CB), ("C", CG), ("C", CD)]

    c1 = float(rot_params[0])
    if aa == "SER":
        OG = _nerf(N, CA, CB, 1.43, 111.0, c1)
        return [("C", CB), ("O", OG)]
    if aa == "CYS":
        SG = _nerf(N, CA, CB, 1.81, 114.0, c1)
        return [("C", CB), ("S", SG)]
    if aa == "VAL":
        CG1 = _nerf(N, CA, CB, 1.53, 110.5, c1)
        CG2 = _nerf(N, CA, CB, 1.53, 110.5, c1 + 120.0)
        return [("C", CB), ("C", CG1), ("C", CG2)]
    if aa == "THR":
        # Exact natural (2S, 3R) L-Threonine: OG1 at chi1, CG2 at chi1 + 120 deg
        OG1 = _nerf(N, CA, CB, 1.43, 109.5, c1)
        CG2 = _nerf(N, CA, CB, 1.53, 110.5, c1 + 120.0)
        return [("C", CB), ("O", OG1), ("C", CG2)]
    if aa == "ILE":
        # Exact natural (2S, 3S) L-Isoleucine: CG1 at chi1, CG2 at chi1 + 120 deg
        c2 = float(rot_params[1])
        CG1 = _nerf(N, CA, CB, 1.53, 111.0, c1)
        CG2 = _nerf(N, CA, CB, 1.53, 110.5, c1 + 120.0)
        CD1 = _nerf(CA, CB, CG1, 1.53, 114.0, c2)
        return [("C", CB), ("C", CG1), ("C", CG2), ("C", CD1)]
    if aa == "LEU":
        c2 = float(rot_params[1])
        CG = _nerf(N, CA, CB, 1.53, 116.0, c1)
        CD1 = _nerf(CA, CB, CG, 1.53, 110.5, c2)
        CD2 = _nerf(CA, CB, CG, 1.53, 110.5, c2 + 120.0)
        return [("C", CB), ("C", CG), ("C", CD1), ("C", CD2)]
    if aa == "MET":
        c2, c3 = float(rot_params[1]), float(rot_params[2])
        CG = _nerf(N, CA, CB, 1.53, 114.0, c1)
        SD = _nerf(CA, CB, CG, 1.81, 112.5, c2)
        CE = _nerf(CB, CG, SD, 1.79, 100.5, c3)
        return [("C", CB), ("C", CG), ("S", SD), ("C", CE)]
    if aa == "ASP":
        c2 = float(rot_params[1])
        CG = _nerf(N, CA, CB, 1.52, 113.0, c1)
        OD1 = _nerf(CA, CB, CG, 1.25, 118.5, c2)
        OD2 = _nerf(CA, CB, CG, 1.25, 118.5, c2 + 180.0)
        return [("C", CB), ("C", CG), ("O", OD1), ("O", OD2)]
    if aa == "ASN":
        c2 = float(rot_params[1])
        CG = _nerf(N, CA, CB, 1.52, 113.0, c1)
        OD1 = _nerf(CA, CB, CG, 1.23, 120.5, c2)
        ND2 = _nerf(CA, CB, CG, 1.33, 116.5, c2 + 180.0)
        return [("C", CB), ("C", CG), ("O", OD1), ("N", ND2)]
    if aa == "GLU":
        c2, c3 = float(rot_params[1]), float(rot_params[2])
        CG = _nerf(N, CA, CB, 1.53, 114.0, c1)
        CD = _nerf(CA, CB, CG, 1.52, 113.0, c2)
        OE1 = _nerf(CB, CG, CD, 1.25, 118.5, c3)
        OE2 = _nerf(CB, CG, CD, 1.25, 118.5, c3 + 180.0)
        return [("C", CB), ("C", CG), ("C", CD), ("O", OE1), ("O", OE2)]
    if aa == "GLN":
        c2, c3 = float(rot_params[1]), float(rot_params[2])
        CG = _nerf(N, CA, CB, 1.53, 114.0, c1)
        CD = _nerf(CA, CB, CG, 1.52, 113.0, c2)
        OE1 = _nerf(CB, CG, CD, 1.23, 120.5, c3)
        NE2 = _nerf(CB, CG, CD, 1.33, 116.5, c3 + 180.0)
        return [("C", CB), ("C", CG), ("C", CD), ("O", OE1), ("N", NE2)]
    if aa == "LYS":
        c2, c3, c4 = float(rot_params[1]), float(rot_params[2]), float(rot_params[3])
        CG = _nerf(N, CA, CB, 1.53, 114.0, c1)
        CD = _nerf(CA, CB, CG, 1.53, 112.0, c2)
        CE = _nerf(CB, CG, CD, 1.53, 112.0, c3)
        NZ = _nerf(CG, CD, CE, 1.49, 112.0, c4)
        return [("C", CB), ("C", CG), ("C", CD), ("C", CE), ("N", NZ)]
    if aa == "ARG":
        c2, c3, c4 = float(rot_params[1]), float(rot_params[2]), float(rot_params[3])
        CG = _nerf(N, CA, CB, 1.53, 114.0, c1)
        CD = _nerf(CA, CB, CG, 1.53, 112.0, c2)
        NE = _nerf(CB, CG, CD, 1.46, 112.0, c3)
        CZ = _nerf(CG, CD, NE, 1.33, 124.0, c4)
        NH1 = _nerf(CD, NE, CZ, 1.33, 120.0, 0.0)
        NH2 = _nerf(CD, NE, CZ, 1.33, 120.0, 180.0)
        return [("C", CB), ("C", CG), ("C", CD), ("N", NE), ("C", CZ), ("N", NH1), ("N", NH2)]
    if aa in ("PHE", "TYR"):
        c2 = float(rot_params[1])
        CG = _nerf(N, CA, CB, 1.51, 113.5, c1)
        CD1 = _nerf(CA, CB, CG, 1.395, 120.0, c2)
        # Exact planar regular 6-ring built from (CB, CG, CD1)
        u_ax = _unit(CG - CB)
        v_cd = CD1 - CG
        e_perp = _unit(v_cd - float(np.dot(v_cd, u_ax)) * u_ax)
        # Regular hexagon of side r_ar = 1.395 A along u_ax
        r_ar = 1.395
        c60, s60 = 0.5, math.sqrt(3.0) * 0.5
        CD1 = CG + r_ar * (c60 * u_ax + s60 * e_perp)
        CD2 = CG + r_ar * (c60 * u_ax - s60 * e_perp)
        CE1 = CG + r_ar * ((c60 + 1.0) * u_ax + s60 * e_perp)
        CE2 = CG + r_ar * ((c60 + 1.0) * u_ax - s60 * e_perp)
        CZ = CG + (2.0 * r_ar) * u_ax
        atoms = [("C", CB), ("C", CG), ("C", CD1), ("C", CD2), ("C", CE1), ("C", CE2), ("C", CZ)]
        if aa == "TYR":
            OH = CZ + 1.37 * u_ax
            atoms.append(("O", OH))
        return atoms
    if aa == "HIS":
        c2 = float(rot_params[1])
        CG = _nerf(N, CA, CB, 1.50, 113.5, c1)
        ND1_ref = _nerf(CA, CB, CG, 1.37, 126.0, c2)
        # Exact planar regular 5-ring (side = 1.36 A) in plane of (CB, CG, ND1_ref)
        u_ax = _unit(CG - CB)
        vp = ND1_ref - CG
        e_perp = _unit(vp - float(np.dot(vp, u_ax)) * u_ax)
        r5 = 1.36 / (2.0 * math.sin(math.pi / 5.0))
        ctr = CG + r5 * u_ax
        # Vertices around ctr: CG at pi; ND1 at pi - 2pi/5; CE1 at pi - 4pi/5; NE2 at pi + 4pi/5; CD2 at pi + 2pi/5
        def _v5(k: int) -> np.ndarray:
            ang = math.pi - 2.0 * math.pi * k / 5.0
            return ctr + r5 * (math.cos(ang) * u_ax + math.sin(ang) * e_perp)
        return [("C", CB), ("C", CG), ("N", _v5(1)), ("C", _v5(2)), ("N", _v5(3)), ("C", _v5(4))]
    if aa == "TRP":
        c2 = float(rot_params[1])
        CG = _nerf(N, CA, CB, 1.50, 113.5, c1)
        CD1_ref = _nerf(CA, CB, CG, 1.37, 126.0, c2)
        # Exact planar bicyclic indole (regular 5-ring fused to regular 6-ring along CD2-CE2)
        u_ax = _unit(CG - CB)
        vp = CD1_ref - CG
        e_perp = _unit(vp - float(np.dot(vp, u_ax)) * u_ax)
        s5 = 1.38
        r5 = s5 / (2.0 * math.sin(math.pi / 5.0))
        ctr5 = CG + r5 * u_ax
        def _v5(k: int) -> np.ndarray:
            ang = math.pi - 2.0 * math.pi * k / 5.0
            return ctr5 + r5 * (math.cos(ang) * u_ax + math.sin(ang) * e_perp)
        CD1 = _v5(1)  # +e_perp side
        NE1 = _v5(2)
        CE2 = _v5(3)
        CD2 = _v5(4)  # -e_perp side
        # Fuse regular 6-ring of side s6 = ||CE2 - CD2|| = s5 on outer side of edge CD2->CE2
        edge = CE2 - CD2
        s6 = float(np.linalg.norm(edge))
        e_edge = edge / s6
        mid_e = 0.5 * (CD2 + CE2)
        out_raw = mid_e - ctr5
        out_raw = out_raw - float(np.dot(out_raw, e_edge)) * e_edge
        e_out = _unit(out_raw)
        ctr6 = mid_e + (s6 * math.sqrt(3.0) * 0.5) * e_out
        # Vertices of 6-ring: CE2, CZ2, CH2, CZ3, CE3, CD2
        # CE2 = ctr6 + (s6/2)*e_edge - (s6*sqrt(3)/2)*e_out
        CZ2 = ctr6 + s6 * e_edge
        CH2 = ctr6 + (0.5 * s6) * e_edge + (s6 * math.sqrt(3.0) * 0.5) * e_out
        CZ3 = ctr6 - (0.5 * s6) * e_edge + (s6 * math.sqrt(3.0) * 0.5) * e_out
        CE3 = ctr6 - s6 * e_edge
        return [
            ("C", CB), ("C", CG), ("C", CD1), ("N", NE1), ("C", CE2), ("C", CD2),
            ("C", CZ2), ("C", CH2), ("C", CZ3), ("C", CE3),
        ]
    raise ValueError(f"Unsupported AA: {aa}")


def build_sidechains_fixed_rotamers(
    aa_codes: np.ndarray,
    bb: np.ndarray,
    rot_indices: List[int],
) -> List[List[Tuple[str, np.ndarray]]]:
    sc_out: List[List[Tuple[str, np.ndarray]]] = []
    for i, (code, ridx) in enumerate(zip(aa_codes, rot_indices)):
        aa = AA_ORDER_20[int(code)]
        rp = CANONICAL_ROTAMERS[aa][int(ridx)]
        sc_out.append(build_sidechain_heavy_atoms(aa, bb[i, 0], bb[i, 1], bb[i, 2], rp))
    return sc_out


# Exact covalent heavy-atom bond graphs per AA on nodes [0=N, 1=CA, 2=C, 3=O, 4=CB, ...]
# Used to compute exact topological graph distance (exclude ONLY 1-2 bonded & 1-3 bond-angle pairs!)
_RESIDUE_SC_BONDS: Dict[str, Tuple[int, List[Tuple[int, int]]]] = {
    "GLY": (0, []),
    "ALA": (1, [(1, 4)]),
    "SER": (2, [(1, 4), (4, 5)]),
    "CYS": (2, [(1, 4), (4, 5)]),
    "VAL": (3, [(1, 4), (4, 5), (4, 6)]),
    "THR": (3, [(1, 4), (4, 5), (4, 6)]),
    "PRO": (3, [(1, 4), (4, 5), (5, 6), (6, 0)]),
    "ILE": (4, [(1, 4), (4, 5), (4, 6), (5, 7)]),
    "LEU": (4, [(1, 4), (4, 5), (5, 6), (5, 7)]),
    "MET": (4, [(1, 4), (4, 5), (5, 6), (6, 7)]),
    "ASP": (4, [(1, 4), (4, 5), (5, 6), (5, 7)]),
    "ASN": (4, [(1, 4), (4, 5), (5, 6), (5, 7)]),
    "GLU": (5, [(1, 4), (4, 5), (5, 6), (6, 7), (6, 8)]),
    "GLN": (5, [(1, 4), (4, 5), (5, 6), (6, 7), (6, 8)]),
    "LYS": (5, [(1, 4), (4, 5), (5, 6), (6, 7), (7, 8)]),
    "HIS": (6, [(1, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 5)]),
    "ARG": (7, [(1, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9), (8, 10)]),
    "PHE": (7, [(1, 4), (4, 5), (5, 6), (5, 7), (6, 8), (7, 9), (8, 10), (9, 10)]),
    "TYR": (8, [(1, 4), (4, 5), (5, 6), (5, 7), (6, 8), (7, 9), (8, 10), (9, 10), (10, 11)]),
    "TRP": (10, [(1, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 5), (8, 10), (10, 11), (11, 12), (12, 13), (13, 9)]),
}


def _build_intra_clash_masks() -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """Precompute exact topological >= 1-4 (graph distance >= 3) masks for (SC vs own BB) and
    (SC vs own SC upper-triangle) directly from each residue's covalent bond graph."""
    out: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
    for aa, (m_sc, sc_edges) in _RESIDUE_SC_BONDS.items():
        n_tot = 4 + m_sc
        adj: List[List[int]] = [[] for _ in range(n_tot)]
        for u, v in [(0, 1), (1, 2), (2, 3)] + sc_edges:
            adj[u].append(v)
            adj[v].append(u)
        dist = np.full((n_tot, n_tot), 99, dtype=np.int32)
        for s in range(n_tot):
            dist[s, s] = 0
            q = [s]
            for u in q:
                for v in adj[u]:
                    if dist[s, v] > dist[s, u] + 1:
                        dist[s, v] = dist[s, u] + 1
                        q.append(v)
        sc_bb = dist[4:, :4] >= 3
        sc_sc = np.zeros((m_sc, m_sc), dtype=bool)
        for a in range(m_sc):
            for b in range(a + 1, m_sc):
                if dist[4 + a, 4 + b] >= 3:
                    sc_sc[a, b] = True
        out[aa] = (sc_bb, sc_sc)
    return out


INTRA_CLASH_MASKS: Dict[str, Tuple[np.ndarray, np.ndarray]] = _build_intra_clash_masks()


def pack_allatom_sidechains(
    aa_codes: np.ndarray,
    bb: np.ndarray,
    atom_arm: Dict[str, Any],
    n_passes: int = 2,
) -> Tuple[List[int], List[List[Tuple[str, np.ndarray]]], float]:
    """Deterministic zero-parameter 2-pass Gauss-Seidel steric-clash rotamer packer.
    Minimizes E_clash = sum max(0, 1 - d / (R_vdW(i) + R_vdW(j)))^4 over canonical symmetric
    staggered sp3/planar wells using sealed Stage A R_vdW (ZERO fitted parameters, SE(3)-invariant!).
    Includes ALL inter-residue pairs within 22 A CA-CA AND ALL intra-residue covalent-graph >= 1-4
    pairs (SC vs own BB and SC vs own SC), excluding only topological 1-2/1-3 pairs and PRO CD-C_{i-1}.
    Candidate selection and reported total clash energy optimize the EXACT SAME objective function."""
    n = len(aa_codes)
    rv_map = {sym: float(atom_arm["elements"][z]["R_vdW_ang"]) for sym, z in (("N", "7"), ("C", "6"), ("O", "8"), ("S", "16"))}
    bb_r = np.array([rv_map["N"], rv_map["C"], rv_map["C"], rv_map["O"]], dtype=np.float64)

    cand_xyz: List[List[np.ndarray]] = []
    cand_rad: List[np.ndarray] = []
    cand_el: List[List[str]] = []
    for i in range(n):
        aa = AA_ORDER_20[int(aa_codes[i])]
        rots = CANONICAL_ROTAMERS[aa]
        c_list = []
        els: List[str] = []
        for rp in rots:
            atoms = build_sidechain_heavy_atoms(aa, bb[i, 0], bb[i, 1], bb[i, 2], rp)
            if not els:
                els = [el for el, _ in atoms]
            if atoms:
                c_list.append(np.asarray([p for _, p in atoms], dtype=np.float64))
            else:
                c_list.append(np.zeros((0, 3), dtype=np.float64))
        cand_xyz.append(c_list)
        cand_el.append(els)
        cand_rad.append(np.array([rv_map[el] for el in els], dtype=np.float64))

    rot_idx = [0] * n
    cur_sc = [cand_xyz[i][0] for i in range(n)]

    bb_flat_xyz = bb.reshape(-1, 3)
    bb_flat_rad = np.tile(bb_r, n)
    bb_flat_res = np.repeat(np.arange(n, dtype=np.int32), 4)
    bb_flat_kind = np.tile(np.arange(4, dtype=np.int32), n)

    def _intra_and_bb_clash(i: int, sc_i: np.ndarray) -> float:
        m_i = len(sc_i)
        if m_i == 0:
            return 0.0
        ri = cand_rad[i]
        aa_i = AA_ORDER_20[int(aa_codes[i])]
        sc_bb_mask, sc_sc_mask = INTRA_CLASH_MASKS[aa_i]

        # 1. SC vs ALL backbone atoms (own backbone governed strictly by covalent-graph >= 1-4 mask)
        d_bb = np.sqrt(np.sum((sc_i[:, None, :] - bb_flat_xyz[None, :, :]) ** 2, axis=-1))
        cut_bb = ri[:, None] + bb_flat_rad[None, :]
        mask_bb = np.ones((m_i, 4 * n), dtype=bool)
        mask_bb[:, 4 * i:4 * i + 4] = sc_bb_mask
        if aa_i == "PRO" and i > 0:
            # PRO CD (idx 2) is covalently 1-3 to C_{i-1} (kind 2) across the peptide bond
            mask_bb[2, 4 * (i - 1) + 2] = False
        e_bb = float(np.sum(np.where(mask_bb, np.maximum(0.0, 1.0 - d_bb / cut_bb), 0.0) ** 4))

        # 2. SC vs own SC non-bonded (>= 1-4) internal clashes
        e_int = 0.0
        if np.any(sc_sc_mask):
            d_in = np.sqrt(np.sum((sc_i[:, None, :] - sc_i[None, :, :]) ** 2, axis=-1))
            cut_in = ri[:, None] + ri[None, :]
            e_int = float(np.sum(np.where(sc_sc_mask, np.maximum(0.0, 1.0 - d_in / cut_in), 0.0) ** 4))
        return e_bb + e_int

    def _pair_clash_residue(i: int, sc_i: np.ndarray) -> float:
        m_i = len(sc_i)
        if m_i == 0:
            return 0.0
        ri = cand_rad[i]
        e_tot = _intra_and_bb_clash(i, sc_i)
        ca_i = bb[i, 1]
        for j in range(n):
            if j == i or len(cur_sc[j]) == 0:
                continue
            if float(np.sum((bb[j, 1] - ca_i) ** 2)) > 484.0:  # 22 A CA-CA cutoff (> max 2x ARG span + R_vdW)
                continue
            d_sc = np.sqrt(np.sum((sc_i[:, None, :] - cur_sc[j][None, :, :]) ** 2, axis=-1))
            cut_sc = ri[:, None] + cand_rad[j][None, :]
            e_tot += float(np.sum(np.maximum(0.0, 1.0 - d_sc / cut_sc) ** 4))
        return e_tot

    for _ in range(n_passes):
        for i in range(n):
            n_cand = len(cand_xyz[i])
            if n_cand <= 1:
                continue
            best_k = rot_idx[i]
            best_e = _pair_clash_residue(i, cand_xyz[i][best_k])
            for k in range(n_cand):
                if k == best_k:
                    continue
                ek = _pair_clash_residue(i, cand_xyz[i][k])
                if ek < best_e - 1e-12:
                    best_e = ek
                    best_k = k
            rot_idx[i] = best_k
            cur_sc[i] = cand_xyz[i][best_k]

    # Exact final total clash energy (identical objective: sum_i intra_and_bb(i) + sum_{i<j} sc_sc(i,j))
    tot_clash = 0.0
    for i in range(n):
        sc_i = cur_sc[i]
        if len(sc_i) == 0:
            continue
        tot_clash += _intra_and_bb_clash(i, sc_i)
        ri = cand_rad[i]
        for j in range(i + 1, n):
            if len(cur_sc[j]) == 0:
                continue
            if float(np.sum((bb[j, 1] - bb[i, 1]) ** 2)) > 484.0:
                continue
            d_sc = np.sqrt(np.sum((sc_i[:, None, :] - cur_sc[j][None, :, :]) ** 2, axis=-1))
            cut_sc = ri[:, None] + cand_rad[j][None, :]
            tot_clash += float(np.sum(np.maximum(0.0, 1.0 - d_sc / cut_sc) ** 4))

    sc_out = [[(el, cur_sc[i][k].copy()) for k, el in enumerate(cand_el[i])] for i in range(n)]
    return rot_idx, sc_out, tot_clash


def protein_allatom_sasa_by_aa(
    aa_codes: np.ndarray,
    bb: np.ndarray,
    sc_heavy: List[List[Tuple[str, np.ndarray]]],
    atom_arm: Dict[str, Any],
) -> np.ndarray:
    """Exact analytical exposed all-atom side-chain surface area summed per AA type (length-20 vector).
    Uses identical radii (R_vdW(elem) + R_w) and stereographic Green's-theorem SASA as Block 3B."""
    n = len(aa_codes)
    r_w = float(atom_arm["elements"]["8"]["R_vdW_ang"])
    r_elem = {sym: float(atom_arm["elements"][z]["R_vdW_ang"]) + r_w for sym, z in (("N", "7"), ("C", "6"), ("O", "8"), ("S", "16"))}
    bb_elems = ("N", "C", "C", "O")

    centers: List[np.ndarray] = []
    radii: List[float] = []
    res_idx: List[int] = []
    is_sc: List[bool] = []
    for i in range(n):
        for j in range(4):
            centers.append(bb[i, j])
            radii.append(r_elem[bb_elems[j]])
            res_idx.append(i)
            is_sc.append(False)
        for el, xyz in sc_heavy[i]:
            centers.append(xyz)
            radii.append(r_elem[el])
            res_idx.append(i)
            is_sc.append(True)

    C = np.asarray(centers, dtype=np.float64)
    R = np.asarray(radii, dtype=np.float64)
    RI = np.asarray(res_idx, dtype=np.int32)
    ISC = np.asarray(is_sc, dtype=bool)
    dmat = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1))
    m = len(C)

    out = np.zeros(20, dtype=np.float64)
    for a in range(m):
        if not ISC[a]:
            continue
        code = int(aa_codes[RI[a]])
        if code == 5:
            continue
        Ra = float(R[a])
        nbrs = np.flatnonzero((dmat[a] < (Ra + R)) & (np.arange(m) != a))
        om = ac.exact_exposed_solid_angle_nbrs(C[a], Ra, C[nbrs], R[nbrs])
        out[code] += (Ra * Ra) * om
    return out


# =============================================================================
# Block 1: Watertight SES Spheres, 2-Solvent QM-SCRF Immiscibility & Curved CLR
# =============================================================================

def eval_nonpolar_both_solvents(
    elems: List[str], xyz: np.ndarray,
    el_by_sym: Dict[str, Any], w_pair_fb: Dict[str, Any], oil_pair_fb: Dict[str, Any],
    a3_arm: Dict[str, Any], rho_tet: float,
    eos_oil: Dict[str, Any], f_rel: float, r_c: float,
    n_rays: int = 2048,
) -> Dict[str, Any]:
    r_vdw = np.array([float(el_by_sym[s]["R_vdW_ang"]) for s in elems], dtype=np.float64)
    v_vdw, a_vdw, h_vdw, _, _, chi, cl_norm = owt.exact_union_minkowski_V_A_H(xyz, r_vdw)

    r_w = float(a3_arm["R_w_vdW_ang"])
    w_cav_w = float(a3_arm["rspt_c0_kcal"]) * float(chi) + float(a3_arm["rspt_c1_kcal_per_A"]) * h_vdw + float(a3_arm["rspt_c2_gamma_CP_kcal_per_A2"]) * a_vdw
    r_sas_w = r_vdw + r_w
    dd_w = dr_w = 0.0
    for i, sym in enumerate(elems):
        po, ph = w_pair_fb[f"{sym}-O"], w_pair_fb[f"{sym}-H"]
        ido, idh, iro, irh = hzp.ray_tt_shell_integrals(xyz, r_sas_w, i, po["b_ang_inv"], ph["b_ang_inv"], n_rays=n_rays)
        dd_w -= rho_tet * (po["C6_kcal_A6"] * ido + 2.0 * ph["C6_kcal_A6"] * idh)
        dr_w += rho_tet * (po["A_kcal"] * iro + 2.0 * ph["A_kcal"] * irh)

    rho_ch2 = float(eos_oil["rho_CH2_A_inv3"])
    w_cav_o = float(eos_oil["spt_c0_oil_kcal"]) * float(chi) + float(eos_oil["spt_c1_oil_kcal_per_A"]) * h_vdw + float(eos_oil["gamma_oil_SPT_kcal_per_A2"]) * a_vdw
    r_sas_o = r_vdw + r_c
    dd_o = dr_o = 0.0
    for i, sym in enumerate(elems):
        pc, ph = oil_pair_fb[f"{sym}-C"], oil_pair_fb[f"{sym}-H"]
        idc, idh, irc, irh = hzp.ray_tt_shell_integrals(xyz, r_sas_o, i, pc["b_ang_inv"], ph["b_ang_inv"], n_rays=n_rays)
        dd_o -= rho_ch2 * f_rel * (pc["C6_kcal_A6"] * idc + 2.0 * ph["C6_kcal_A6"] * idh)
        dr_o += rho_ch2 * f_rel * (pc["A_kcal"] * irc + 2.0 * ph["A_kcal"] * irh)

    _, sasa_w, _, _, _, _, _ = owt.exact_union_minkowski_V_A_H(xyz, r_sas_w)
    return {
        "V_vdW_A3": v_vdw, "A_vdW_A2": a_vdw, "H_vdW_A": h_vdw, "chi_vdW": chi,
        "stokes_closure_norm": cl_norm, "sasa_water_A2": sasa_w,
        "W_cav_water_kcal": w_cav_w, "dG_vdW_water_kcal": dd_w + dr_w,
        "W_cav_oil_kcal": w_cav_o, "dG_vdW_oil_kcal": dd_o + dr_o,
    }


def compute_block1_ses_scrf_solvents(
    lib: ctypes.CDLL, bse: Dict[str, Any],
    b1_stagea: Dict[str, Any], b2_stagea: Dict[str, Any],
    b1_a3: Dict[str, Any], b1_a4: Dict[str, Any],
) -> Dict[str, Any]:
    eps_w = float(b1_a3["by_arm"]["living"]["eps_w_tet"])
    eps_o = float(b1_a4["by_arm"]["living"]["eos_primary"]["eps_oil"])
    r_w_liv = float(b1_a3["by_arm"]["living"]["R_w_vdW_ang"])
    R0, a_ecc, d_dip = 2.0, 1.0, 0.05

    sphere_bench: Dict[str, Any] = {}
    for s_tag, eps_val in (("oil", eps_o), ("water", eps_w)):
        ex_born = -0.5 * COULOMB_KCAL_ANG * (1.0 - 1.0 / eps_val) * (1.0 / R0)
        ex_ons = -COULOMB_KCAL_ANG * ((eps_val - 1.0) / (2.0 * eps_val + 1.0)) * (((2.0 * d_dip) ** 2) / (R0 ** 3))
        ex_kw = -0.5 * COULOMB_KCAL_ANG * sum(
            (((l + 1) * (eps_val - 1.0)) / ((l + 1) * eps_val + l)) * (a_ecc ** (2 * l)) / (R0 ** (2 * l + 1))
            for l in range(60)
        )
        # Single-sphere SES (with water probe R_w) equals exact sphere identically!
        rp = r_w_liv if s_tag == "water" else None
        res_b = solve_ses_esp_electrostatics([[0.0, 0.0, 0.0]], [R0], rp, [[0.0, 0.0, 0.0]], [1.0], eps_val, n_pts=194)
        res_o = solve_ses_esp_electrostatics([[0.0, 0.0, 0.0]], [R0], rp, [[0.0, 0.0, d_dip], [0.0, 0.0, -d_dip]], [1.0, -1.0], eps_val, n_pts=194)
        res_k = solve_ses_esp_electrostatics([[0.0, 0.0, 0.0]], [R0], rp, [[0.0, 0.0, a_ecc]], [1.0], eps_val, n_pts=194)
        res_b386 = solve_ses_esp_electrostatics([[0.0, 0.0, 0.0]], [R0], rp, [[0.0, 0.0, 0.0]], [1.0], eps_val, n_pts=386)
        sphere_bench[s_tag] = {
            "eps": eps_val,
            "born_exact_kcal": ex_born, "born_ses194_kcal": res_b["dG_elec_kcal"],
            "born_rel_err": abs(res_b["dG_elec_kcal"] - ex_born) / abs(ex_born),
            "born_ses386_rel_err": abs(res_b386["dG_elec_kcal"] - ex_born) / abs(ex_born),
            "onsager_exact_kcal": ex_ons, "onsager_ses194_kcal": res_o["dG_elec_kcal"],
            "onsager_rel_err": abs(res_o["dG_elec_kcal"] - ex_ons) / abs(ex_ons),
            "kirkwood_exact_kcal": ex_kw, "kirkwood_ses194_kcal": res_k["dG_elec_kcal"],
            "kirkwood_rel_err": abs(res_k["dG_elec_kcal"] - ex_kw) / abs(ex_kw),
            "min_eig_S": min(res_b["min_eig_S"], res_o["min_eig_S"], res_k["min_eig_S"]),
            "mu_min_raw": min(res_b["mu_min_raw"], res_o["mu_min_raw"], res_k["mu_min_raw"]),
            "mu_max_raw": max(res_b["mu_max_raw"], res_o["mu_max_raw"], res_k["mu_max_raw"]),
        }

    # Pure 2-solvent QM-SCRF immiscibility on H2O (6-31+G(d,p)) & chair C6H12 (6-31G(d,p))
    cyc_elems, cyc_xyz = owt.build_chair_cyclohexane()
    w_elems = ["O", "H", "H"]
    w_xyz = np.asarray(b2_stagea["monomer"]["xyz_ang"], dtype=np.float64)
    w_q = np.asarray(b2_stagea["monomer"]["q_esp"], dtype=np.float64)
    w_basis = str(b2_stagea["monomer"]["basis"])

    by_arm: Dict[str, Any] = {}
    for arm_name in ("living", "frozen"):
        el_by_sym = {v["symbol"]: v for v in b1_stagea["arms"][arm_name]["elements"].values()}
        a3_arm = b1_a3["by_arm"][arm_name]
        a4_arm = b1_a4["by_arm"][arm_name]
        rho_tet = float(b1_a3["rho_tet_A_inv3"])
        eos_o = a4_arm["eos_primary"]
        f_rel = float(a4_arm["f_rel_covalent_contraction"])
        r_c = float(a4_arm["R_C_vdW_ang"])
        r_w = float(a3_arm["R_w_vdW_ang"])
        ew_a = float(a3_arm["eps_w_tet"])
        eo_a = float(eos_o["eps_oil"])

        h2o_np = eval_nonpolar_both_solvents(w_elems, w_xyz, el_by_sym, a3_arm["tt_pair_force_balance"], a4_arm["tt_oil_pair_force_balance"], a3_arm, rho_tet, eos_o, f_rel, r_c)
        h2o_rv = np.array([float(el_by_sym[s]["R_vdW_ang"]) for s in w_elems], dtype=np.float64)
        h2o_qm = solve_molecule_qm_scrf_both_solvents(lib, bse, w_elems, w_xyz, 0, w_basis, h2o_rv, r_w, ew_a, r_c, eo_a, q_esp=w_q)

        cyc_np = eval_nonpolar_both_solvents(cyc_elems, cyc_xyz, el_by_sym, a3_arm["tt_pair_force_balance"], a4_arm["tt_oil_pair_force_balance"], a3_arm, rho_tet, eos_o, f_rel, r_c)
        cyc_rv = np.array([float(el_by_sym[s]["R_vdW_ang"]) for s in cyc_elems], dtype=np.float64)
        cyc_qm = solve_molecule_qm_scrf_both_solvents(lib, bse, cyc_elems, cyc_xyz, 0, "6-31G(d,p)", cyc_rv, r_w, ew_a, r_c, eo_a, q_esp=np.zeros(len(cyc_elems)))

        h2o_w_tot = h2o_np["W_cav_water_kcal"] + h2o_np["dG_vdW_water_kcal"] + h2o_qm["water_qm"]["G_QM_SCRF_kcal"]
        h2o_o_tot = h2o_np["W_cav_oil_kcal"] + h2o_np["dG_vdW_oil_kcal"] + h2o_qm["oil_qm"]["G_QM_SCRF_kcal"]
        cyc_w_tot = cyc_np["W_cav_water_kcal"] + cyc_np["dG_vdW_water_kcal"] + cyc_qm["water_qm"]["G_QM_SCRF_kcal"]
        cyc_o_tot = cyc_np["W_cav_oil_kcal"] + cyc_np["dG_vdW_oil_kcal"] + cyc_qm["oil_qm"]["G_QM_SCRF_kcal"]

        by_arm[arm_name] = {
            "two_solvent_immiscibility_qm_scrf": {
                "H2O_in_water_kcal": h2o_w_tot,
                "H2O_in_oil_kcal": h2o_o_tot,
                "H2O_oil_to_water_kcal": h2o_w_tot - h2o_o_tot,
                "H2O_G_SCRF_water_kcal": h2o_qm["water_qm"]["G_QM_SCRF_kcal"],
                "H2O_G_rigid_water_kcal": h2o_qm["water_qm"]["G_QM_rigid_kcal"],
                "H2O_G_SCRF_oil_kcal": h2o_qm["oil_qm"]["G_QM_SCRF_kcal"],
                "H2O_G_rigid_oil_kcal": h2o_qm["oil_qm"]["G_QM_rigid_kcal"],
                "H2O_dE_dist_water_kcal": h2o_qm["water_qm"]["dE_dist_kcal"],
                "H2O_dG_pol_water_kcal": h2o_qm["water_qm"]["dG_pol_kcal"],
                "C6H12_in_water_kcal": cyc_w_tot,
                "C6H12_in_oil_kcal": cyc_o_tot,
                "C6H12_oil_to_water_kcal": cyc_w_tot - cyc_o_tot,
                "C6H12_G_SCRF_water_kcal": cyc_qm["water_qm"]["G_QM_SCRF_kcal"],
                "C6H12_G_rigid_water_kcal": cyc_qm["water_qm"]["G_QM_rigid_kcal"],
                "C6H12_G_SCRF_oil_kcal": cyc_qm["oil_qm"]["G_QM_SCRF_kcal"],
                "C6H12_G_rigid_oil_kcal": cyc_qm["oil_qm"]["G_QM_rigid_kcal"],
            },
            "H2O_details": {**h2o_np, **h2o_qm},
            "C6H12_details": {**cyc_np, **cyc_qm},
        }

    clr_w_rows = b1_a3["living_water_clr_CP"]["curved_interface_living_vs_frozen"]
    clr_o_rows = b1_a4["by_arm"]["living"]["living_oil_clr"]["curved_interface_living_vs_frozen"]
    assert len(clr_w_rows) == 5 and len(clr_o_rows) == 5
    clr_w_ok = all(float(r["dF_living_kcal"]) < float(r["dF_frozen_bulk_kcal"]) for r in clr_w_rows)
    clr_o_ok = all(float(r["dF_living_kcal"]) < float(r["dF_frozen_bulk_kcal"]) for r in clr_o_rows)

    return {
        "schema": "rung31_stageA6_block1_ses_scrf_solvents_v1_0",
        "eps_water": eps_w,
        "eps_oil": eps_o,
        "R_w_vdW_ang": r_w_liv,
        "gamma_CP_water_kcal_per_A2": float(b1_a3["gamma_CP_kcal_per_A2"]),
        "analytical_sphere_benchmarks": sphere_bench,
        "curved_clr_verification": {
            "water_n_radii": len(clr_w_rows),
            "water_radii_ang": [float(r["R_SAS_ang"]) for r in clr_w_rows],
            "water_all_living_lt_frozen": clr_w_ok,
            "oil_n_radii": len(clr_o_rows),
            "oil_radii_ang": [float(r["R_SAS_ang"]) for r in clr_o_rows],
            "oil_all_living_lt_frozen": clr_o_ok,
        },
        "by_arm": by_arm,
    }


# =============================================================================
# Block 2: All 24 Species with Watertight SES + Continuous-Density QM-SCRF
# =============================================================================

def compute_block2_ses_qm_scrf(
    so_path: str,
    b1_stagea: Dict[str, Any], b3_stagea: Dict[str, Any], b4_stagea: Dict[str, Any],
    b1_a3: Dict[str, Any], b1_a4: Dict[str, Any], b2_a4: Dict[str, Any], b2_a5: Dict[str, Any],
    max_workers: int = 8,
) -> Dict[str, Any]:
    nma_trans = b3_stagea["nma"]["trans"]
    ac_pyr_a5 = b2_a5["ac_pyr_ab_initio"]

    mol_specs: Dict[str, Dict[str, Any]] = {}
    for sp in sorted(b4_stagea["species"].keys()):
        rec = b4_stagea["species"][sp]
        mol_specs[sp] = {
            "analog": rec["analog"],
            "charge": int(rec["charge"]),
            "basis": str(rec["sp_primary"]["basis"]),
            "ref_E_vac_Ha": float(rec["sp_primary"]["E_Ha"]),
            "n_ao_est": int(rec["sp_primary"]["n_ao"]),
            "symbols": list(rec["symbols"]),
            "xyz_ang": np.asarray(rec["xyz_ang"], dtype=np.float64),
            "q_esp": np.asarray(rec["q_esp"], dtype=np.float64),
        }
    mol_specs["NMA"] = {
        "analog": "trans-N-methylacetamide",
        "charge": 0,
        "basis": "6-31G(d,p)",
        "ref_E_vac_Ha": float(nma_trans["E_Ha"]),
        "n_ao_est": 110,
        "symbols": list(nma_trans["symbols"]),
        "xyz_ang": np.asarray(nma_trans["xyz_ang"], dtype=np.float64),
        "q_esp": np.asarray(nma_trans["q_esp"], dtype=np.float64),
    }
    mol_specs["Ac_Pyr"] = {
        "analog": "N-acetylpyrrolidine",
        "charge": 0,
        "basis": "6-31G(d,p)",
        "ref_E_vac_Ha": float(ac_pyr_a5["E_Ha_631Gdp"]),
        "n_ao_est": 171,
        "symbols": list(ac_pyr_a5["symbols"]),
        "xyz_ang": np.asarray(ac_pyr_a5["xyz_ang"], dtype=np.float64),
        "q_esp": np.asarray(ac_pyr_a5["q_esp"], dtype=np.float64),
    }

    # Deterministic SO(3) rotation + O(3) improper reflection + non-zero translation
    ang1, ang2, ang3 = 0.73, -1.12, 0.48
    c1, s1 = math.cos(ang1), math.sin(ang1)
    c2, s2 = math.cos(ang2), math.sin(ang2)
    c3, s3 = math.cos(ang3), math.sin(ang3)
    R_rot = (
        np.array([[c1, -s1, 0.0], [s1, c1, 0.0], [0.0, 0.0, 1.0]])
        @ np.array([[c2, 0.0, s2], [0.0, 1.0, 0.0], [-s2, 0.0, c2]])
        @ np.array([[1.0, 0.0, 0.0], [0.0, c3, -s3], [0.0, s3, c3]])
    )
    R_refl = np.diag([-1.0, 1.0, 1.0]) @ R_rot
    T_shift = np.array([13.7, -21.4, 8.9], dtype=np.float64)

    # Dispatch all 24x2 arm QM-SCRF jobs + 6x2 E(3) QM-SCRF jobs sorted largest-first to ProcessPoolExecutor
    qm_jobs: List[Dict[str, Any]] = []
    for arm_name in ("living", "frozen"):
        el_by_sym = {v["symbol"]: v for v in b1_stagea["arms"][arm_name]["elements"].values()}
        a3_arm = b1_a3["by_arm"][arm_name]
        a4_arm = b1_a4["by_arm"][arm_name]
        r_w = float(a3_arm["R_w_vdW_ang"])
        eps_w = float(a3_arm["eps_w_tet"])
        r_c = float(a4_arm["R_C_vdW_ang"])
        eps_o = float(a4_arm["eos_primary"]["eps_oil"])
        for sp, mspec in sorted(mol_specs.items()):
            rv = [float(el_by_sym[s]["R_vdW_ang"]) for s in mspec["symbols"]]
            qm_jobs.append({
                "tag": arm_name, "key": sp, "n_ao_est": mspec["n_ao_est"],
                "symbols": mspec["symbols"], "xyz_ang": mspec["xyz_ang"].tolist(),
                "charge": mspec["charge"], "basis": mspec["basis"],
                "r_vdw": rv, "r_w": r_w, "eps_w": eps_w, "r_c": r_c, "eps_o": eps_o,
                "q_esp": mspec["q_esp"].tolist(), "n_pts": 194, "scf_tol": 1e-9,
            })
            if arm_name == "living" and sp in E3_QM_SPECIES:
                for op_tag, R_op in (("e3_rot", R_rot), ("e3_refl", R_refl)):
                    xt = mspec["xyz_ang"] @ R_op.T + T_shift
                    qm_jobs.append({
                        "tag": op_tag, "key": sp, "n_ao_est": mspec["n_ao_est"],
                        "symbols": mspec["symbols"], "xyz_ang": xt.tolist(),
                        "charge": mspec["charge"], "basis": mspec["basis"],
                        "r_vdw": rv, "r_w": r_w, "eps_w": eps_w, "r_c": r_c, "eps_o": eps_o,
                        "q_esp": mspec["q_esp"].tolist(), "n_pts": 194, "scf_tol": 1e-9,
                    })

    qm_jobs.sort(key=lambda j: (-j["n_ao_est"], j["tag"], j["key"]))
    qm_results: Dict[Tuple[str, str], Dict[str, Any]] = {}
    t_qm0 = time.time()
    n_tot_jobs = len(qm_jobs)
    done_jobs = 0
    print(f"[stageA6] Block 2: dispatching {n_tot_jobs} QM-SCRF jobs across {max_workers} workers...", file=sys.stderr, flush=True)
    with ProcessPoolExecutor(
        max_workers=max_workers,
        initializer=_init_qm_worker,
        initargs=(so_path, str(BSE_PATH)),
    ) as ex:
        for tag, key, res in ex.map(_qm_worker_task, qm_jobs):
            qm_results[(tag, key)] = res
            done_jobs += 1
            if done_jobs % 10 == 0 or done_jobs == n_tot_jobs:
                print(
                    f"[stageA6] Block 2 QM-SCRF progress: {done_jobs}/{n_tot_jobs} ({time.time() - t_qm0:.1f}s)",
                    file=sys.stderr, flush=True,
                )

    arms_out: Dict[str, Any] = {}
    for arm_name in ("living", "frozen"):
        el_by_sym = {v["symbol"]: v for v in b1_stagea["arms"][arm_name]["elements"].values()}
        a3_arm = b1_a3["by_arm"][arm_name]
        a4_arm = b1_a4["by_arm"][arm_name]
        rho_tet = float(b1_a3["rho_tet_A_inv3"])
        eos_o = a4_arm["eos_primary"]
        f_rel = float(a4_arm["f_rel_covalent_contraction"])
        r_c = float(a4_arm["R_C_vdW_ang"])
        r_w = float(a3_arm["R_w_vdW_ang"])
        eps_w = float(a3_arm["eps_w_tet"])
        eps_o = float(eos_o["eps_oil"])

        sp_out: Dict[str, Any] = {}
        max_e3_esp = {"dG_elec_water": 0.0, "dG_elec_oil": 0.0}
        max_e3_qm = {"G_QM_SCRF_water": 0.0, "G_QM_SCRF_oil": 0.0, "G_QM_rigid_water": 0.0, "G_QM_rigid_oil": 0.0}
        max_mesh_n14 = 0.0
        max_mesh_all = 0.0
        max_nonpolar_closure = 0.0
        max_ses_closure = 0.0
        min_eig_S_water = float("inf")
        min_eig_S_oil = float("inf")
        mu_min_all = float("inf")
        mu_max_all = -float("inf")
        max_evac_anchor_err = 0.0

        for sp, mspec in sorted(mol_specs.items()):
            elems = mspec["symbols"]
            xyz = mspec["xyz_ang"]
            q_esp = mspec["q_esp"]
            np_res = eval_nonpolar_both_solvents(
                elems, xyz, el_by_sym, a3_arm["tt_pair_force_balance"],
                a4_arm["tt_oil_pair_force_balance"], a3_arm, rho_tet,
                eos_o, f_rel, r_c, n_rays=2048,
            )
            qm_res = qm_results[(arm_name, sp)]
            max_evac_anchor_err = max(max_evac_anchor_err, abs(qm_res["E_vac_Ha"] - mspec["ref_E_vac_Ha"]))
            assert abs(qm_res["E_vac_Ha"] - mspec["ref_E_vac_Ha"]) < 1e-8, f"Vacuum HF anchor mismatch on {sp}"

            wq = qm_res["water_qm"]
            oq = qm_res["oil_qm"]
            dg_w_np = np_res["W_cav_water_kcal"] + np_res["dG_vdW_water_kcal"]
            dg_o_np = np_res["W_cav_oil_kcal"] + np_res["dG_vdW_oil_kcal"]

            dg_w_scrf = dg_w_np + wq["G_QM_SCRF_kcal"]
            dg_o_scrf = dg_o_np + oq["G_QM_SCRF_kcal"]
            dg_w_rigid = dg_w_np + wq["G_QM_rigid_kcal"]
            dg_o_rigid = dg_o_np + oq["G_QM_rigid_kcal"]
            dg_w_esp = dg_w_np + qm_res["dG_elec_water_ESP_SES_kcal"]
            dg_o_esp = dg_o_np + qm_res["dG_elec_oil_ESP_kcal"]

            max_nonpolar_closure = max(max_nonpolar_closure, np_res["stokes_closure_norm"])
            max_ses_closure = max(max_ses_closure, qm_res["water_ses_stokes_closure"])
            min_eig_S_water = min(min_eig_S_water, qm_res["water_ses_min_eig_S"])
            min_eig_S_oil = min(min_eig_S_oil, qm_res["oil_min_eig_S"])
            mu_min_all = min(mu_min_all, qm_res["water_ses_mu_min"], qm_res["oil_mu_min"])
            mu_max_all = max(mu_max_all, qm_res["water_ses_mu_max"], qm_res["oil_mu_max"])

            entry: Dict[str, Any] = {
                "analog": mspec["analog"],
                "charge": mspec["charge"],
                "basis": mspec["basis"],
                "n_ao": qm_res["n_ao"],
                "E_vac_Ha": qm_res["E_vac_Ha"],
                "vac_scf_converged": qm_res["vac_scf_converged"],
                "vac_scf_err": qm_res["vac_scf_err"],
                **np_res,
                "water_ses_n_tesserae": qm_res["water_ses_n_tesserae"],
                "water_ses_area_A2": qm_res["water_ses_area_A2"],
                "water_ses_stokes_closure": qm_res["water_ses_stokes_closure"],
                "water_ses_min_eig_S": qm_res["water_ses_min_eig_S"],
                "water_ses_mu_min": qm_res["water_ses_mu_min"],
                "water_ses_mu_max": qm_res["water_ses_mu_max"],
                "oil_n_tesserae": qm_res["oil_n_tesserae"],
                "oil_stokes_closure": qm_res["oil_stokes_closure"],
                "oil_min_eig_S": qm_res["oil_min_eig_S"],
                "oil_mu_min": qm_res["oil_mu_min"],
                "oil_mu_max": qm_res["oil_mu_max"],
                # Three nested electrostatic levels
                "dG_elec_water_ESP_SES_kcal": qm_res["dG_elec_water_ESP_SES_kcal"],
                "dG_elec_oil_ESP_kcal": qm_res["dG_elec_oil_ESP_kcal"],
                "dG_elec_water_QM_rigid_kcal": wq["G_QM_rigid_kcal"],
                "dG_elec_oil_QM_rigid_kcal": oq["G_QM_rigid_kcal"],
                "dG_elec_water_QM_SCRF_kcal": wq["G_QM_SCRF_kcal"],
                "dG_elec_oil_QM_SCRF_kcal": oq["G_QM_SCRF_kcal"],
                "dG_pol_water_kcal": wq["dG_pol_kcal"],
                "dG_pol_oil_kcal": oq["dG_pol_kcal"],
                # Totals & oil->water transfers at all three nested levels
                "dG_vap_to_water_QM_SCRF_kcal": dg_w_scrf,
                "dG_vap_to_oil_QM_SCRF_kcal": dg_o_scrf,
                "dG_oil_to_water_QM_SCRF_kcal": dg_w_scrf - dg_o_scrf,
                "dG_vap_to_water_QM_rigid_kcal": dg_w_rigid,
                "dG_vap_to_oil_QM_rigid_kcal": dg_o_rigid,
                "dG_oil_to_water_QM_rigid_kcal": dg_w_rigid - dg_o_rigid,
                "dG_vap_to_water_ESP_SES_kcal": dg_w_esp,
                "dG_vap_to_oil_ESP_SES_kcal": dg_o_esp,
                "dG_oil_to_water_ESP_SES_kcal": dg_w_esp - dg_o_esp,
                "water_qm": wq,
                "oil_qm": oq,
                "rw1988_neutral14_kcal": RW1988_NEUTRAL14_KCAL.get(sp),
            }

            if arm_name == "living":
                r_vdw = np.array([float(el_by_sym[s]["R_vdW_ang"]) for s in elems], dtype=np.float64)
                e3_esp_sp = {"dG_elec_water": 0.0, "dG_elec_oil": 0.0}
                for R_op in (R_rot, R_refl):
                    xt = xyz @ R_op.T + T_shift
                    ew_t = solve_ses_esp_electrostatics(xt, r_vdw, r_w, xt, q_esp, eps_w, n_pts=194)["dG_elec_kcal"]
                    eo_t = solve_ses_esp_electrostatics(xt, r_vdw + r_c, None, xt, q_esp, eps_o, n_pts=194)["dG_elec_kcal"]
                    erw = abs(qm_res["dG_elec_water_ESP_SES_kcal"] - ew_t) / max(1.0, abs(qm_res["dG_elec_water_ESP_SES_kcal"]))
                    ero = abs(qm_res["dG_elec_oil_ESP_kcal"] - eo_t) / max(1.0, abs(qm_res["dG_elec_oil_ESP_kcal"]))
                    e3_esp_sp["dG_elec_water"] = max(e3_esp_sp["dG_elec_water"], erw)
                    e3_esp_sp["dG_elec_oil"] = max(e3_esp_sp["dG_elec_oil"], ero)
                    max_e3_esp["dG_elec_water"] = max(max_e3_esp["dG_elec_water"], erw)
                    max_e3_esp["dG_elec_oil"] = max(max_e3_esp["dG_elec_oil"], ero)
                entry["e3_esp_ses_errors"] = e3_esp_sp

                if sp in E3_QM_SPECIES:
                    e3_qm_sp = {"G_QM_SCRF_water": 0.0, "G_QM_SCRF_oil": 0.0, "G_QM_rigid_water": 0.0, "G_QM_rigid_oil": 0.0}
                    e3_qm_raw: Dict[str, Any] = {}
                    for op_tag in ("e3_rot", "e3_refl"):
                        qr = qm_results[(op_tag, sp)]
                        wqr, oqr = qr["water_qm"], qr["oil_qm"]
                        d_sw = abs(wq["G_QM_SCRF_kcal"] - wqr["G_QM_SCRF_kcal"]) / max(1.0, abs(wq["G_QM_SCRF_kcal"]))
                        d_so = abs(oq["G_QM_SCRF_kcal"] - oqr["G_QM_SCRF_kcal"]) / max(1.0, abs(oq["G_QM_SCRF_kcal"]))
                        d_rw = abs(wq["G_QM_rigid_kcal"] - wqr["G_QM_rigid_kcal"]) / max(1.0, abs(wq["G_QM_rigid_kcal"]))
                        d_ro = abs(oq["G_QM_rigid_kcal"] - oqr["G_QM_rigid_kcal"]) / max(1.0, abs(oq["G_QM_rigid_kcal"]))
                        e3_qm_sp["G_QM_SCRF_water"] = max(e3_qm_sp["G_QM_SCRF_water"], d_sw)
                        e3_qm_sp["G_QM_SCRF_oil"] = max(e3_qm_sp["G_QM_SCRF_oil"], d_so)
                        e3_qm_sp["G_QM_rigid_water"] = max(e3_qm_sp["G_QM_rigid_water"], d_rw)
                        e3_qm_sp["G_QM_rigid_oil"] = max(e3_qm_sp["G_QM_rigid_oil"], d_ro)
                        for k_e in e3_qm_sp:
                            max_e3_qm[k_e] = max(max_e3_qm[k_e], e3_qm_sp[k_e])
                        e3_qm_raw[op_tag] = {
                            "E_vac_Ha": qr["E_vac_Ha"],
                            "water_E_vac_at_Psol_Ha": wqr["E_vac_at_Psol_Ha"],
                            "water_G_QM_rigid_kcal": wqr["G_QM_rigid_kcal"],
                            "water_G_QM_SCRF_kcal": wqr["G_QM_SCRF_kcal"],
                            "water_Phi_vac_au": wqr["Phi_vac_au"],
                            "water_Phi_sol_au": wqr["Phi_sol_au"],
                            "oil_E_vac_at_Psol_Ha": oqr["E_vac_at_Psol_Ha"],
                            "oil_G_QM_rigid_kcal": oqr["G_QM_rigid_kcal"],
                            "oil_G_QM_SCRF_kcal": oqr["G_QM_SCRF_kcal"],
                            "oil_Phi_vac_au": oqr["Phi_vac_au"],
                            "oil_Phi_sol_au": oqr["Phi_sol_au"],
                        }
                    entry["e3_qm_scrf_errors"] = e3_qm_sp
                    entry["e3_qm_scrf_raw"] = e3_qm_raw

                # 194 vs 386 ESP_SES mesh convergence (water leg, oil leg, and net transfer)
                ew_386 = solve_ses_esp_electrostatics(xyz, r_vdw, r_w, xyz, q_esp, eps_w, n_pts=386)["dG_elec_kcal"]
                eo_386 = solve_ses_esp_electrostatics(xyz, r_vdw + r_c, None, xyz, q_esp, eps_o, n_pts=386)["dG_elec_kcal"]
                dg_o2w_386 = (dg_w_np + ew_386) - (dg_o_np + eo_386)
                mw_err = abs(qm_res["dG_elec_water_ESP_SES_kcal"] - ew_386)
                mo_err = abs(qm_res["dG_elec_oil_ESP_kcal"] - eo_386)
                mo2w_err = abs((dg_w_esp - dg_o_esp) - dg_o2w_386)
                merr = max(mw_err, mo_err, mo2w_err)
                max_mesh_all = max(max_mesh_all, merr)
                if sp in RW1988_NEUTRAL14_KCAL:
                    max_mesh_n14 = max(max_mesh_n14, merr)
                entry["mesh_194_vs_386_water_err_kcal"] = mw_err
                entry["mesh_194_vs_386_oil_err_kcal"] = mo_err
                entry["mesh_194_vs_386_o2w_err_kcal"] = mo2w_err
                entry["mesh_194_vs_386_max_err_kcal"] = merr

            sp_out[sp] = entry

        # Build normalized hydrophobicity scales for all 3 nested electrostatic levels + PRO ablations
        n14_keys = list(RW1988_NEUTRAL14_KCAL.keys())

        def _build_scale(field: str, pro_mode: str = "peptide") -> Tuple[Dict[str, float], float]:
            max_v = max(sp_out[k][field] for k in n14_keys)
            dg_pro = (
                sp_out["Ac_Pyr"][field] - sp_out["NMA"][field] if pro_mode == "peptide"
                else (sp_out["PRO"][field] if pro_mode == "amine" else sp_out["Ac_Pyr"][field])
            )
            sc: Dict[str, float] = {}
            for aa in AA_ORDER_20:
                if aa == "GLY":
                    sc[aa] = 0.0
                elif aa == "PRO":
                    sc[aa] = max(0.0, dg_pro) / max_v
                else:
                    sc[aa] = max(0.0, sp_out[aa][field]) / max_v
            return sc, max_v

        h_a6, max_n14_scrf = _build_scale("dG_oil_to_water_QM_SCRF_kcal", "peptide")
        h_a6_am, _ = _build_scale("dG_oil_to_water_QM_SCRF_kcal", "amine")
        h_a6_ad, _ = _build_scale("dG_oil_to_water_QM_SCRF_kcal", "amide")
        h_a6_rigid, _ = _build_scale("dG_oil_to_water_QM_rigid_kcal", "peptide")
        h_a6_esp, _ = _build_scale("dG_oil_to_water_ESP_SES_kcal", "peptide")
        for aa in AA_ORDER_20:
            sp_out[aa]["h_A6_norm"] = h_a6[aa]
            sp_out[aa]["h_A6_pro_amine_norm"] = h_a6_am[aa]
            sp_out[aa]["h_A6_pro_amide_norm"] = h_a6_ad[aa]
            sp_out[aa]["h_A6_qm_rigid_norm"] = h_a6_rigid[aa]
            sp_out[aa]["h_A6_esp_ses_norm"] = h_a6_esp[aa]

        gamma_scrf = fmean(sp_out[a]["dG_oil_to_water_QM_SCRF_kcal"] / sp_out[a]["sasa_water_A2"] for a in ALKANES_4)
        gamma_rigid = fmean(sp_out[a]["dG_oil_to_water_QM_rigid_kcal"] / sp_out[a]["sasa_water_A2"] for a in ALKANES_4)
        gamma_esp = fmean(sp_out[a]["dG_oil_to_water_ESP_SES_kcal"] / sp_out[a]["sasa_water_A2"] for a in ALKANES_4)

        exp_n14 = [RW1988_NEUTRAL14_KCAL[k] for k in n14_keys]
        pred_scrf = [sp_out[k]["dG_oil_to_water_QM_SCRF_kcal"] for k in n14_keys]
        pred_rigid = [sp_out[k]["dG_oil_to_water_QM_rigid_kcal"] for k in n14_keys]
        pred_esp = [sp_out[k]["dG_oil_to_water_ESP_SES_kcal"] for k in n14_keys]
        pred_a5 = [float(b2_a5["arms"][arm_name]["species"][k]["dG_oil_to_water_A5_kcal"]) for k in n14_keys]
        sasa_n14 = [sp_out[k]["sasa_water_A2"] for k in n14_keys]

        m_scrf = owt._rw1988_metrics(pred_scrf, exp_n14)
        m_rigid = owt._rw1988_metrics(pred_rigid, exp_n14)
        m_esp = owt._rw1988_metrics(pred_esp, exp_n14)
        m_a5 = owt._rw1988_metrics(pred_a5, exp_n14)
        sr_sasa = spearmanr(sasa_n14, exp_n14)

        ion_vals = [sp_out[k]["dG_oil_to_water_QM_SCRF_kcal"] for k in IONIC_4]
        min_n14_v = min(pred_scrf)
        max_ion_v = max(ion_vals)
        h_pro_a4 = float(b2_a4["arms"][arm_name]["species"]["PRO"]["h_A4_norm"])
        dg_pro_pep = sp_out["Ac_Pyr"]["dG_oil_to_water_QM_SCRF_kcal"] - sp_out["NMA"]["dG_oil_to_water_QM_SCRF_kcal"]

        arms_out[arm_name] = {
            "gamma_oil_to_water_A6_kcal_per_A2": gamma_scrf,
            "gamma_oil_to_water_A6_mN_per_m": gamma_scrf * KCAL_A2_TO_MN_M,
            "gamma_oil_to_water_QM_rigid_kcal_per_A2": gamma_rigid,
            "gamma_oil_to_water_ESP_SES_kcal_per_A2": gamma_esp,
            "max_neutral14_dG_oil_to_water_kcal": max_n14_scrf,
            "max_evac_stageA_anchor_err_Ha": max_evac_anchor_err,
            "proline_context": {
                "dG_oil_to_water_NMA_kcal": sp_out["NMA"]["dG_oil_to_water_QM_SCRF_kcal"],
                "dG_oil_to_water_AcPyr_kcal": sp_out["Ac_Pyr"]["dG_oil_to_water_QM_SCRF_kcal"],
                "dG_oil_to_water_PRO_pep_kcal": dg_pro_pep,
                "dG_oil_to_water_PRO_amine_kcal": sp_out["PRO"]["dG_oil_to_water_QM_SCRF_kcal"],
                "h_A6_PRO_pep": h_a6["PRO"],
                "h_A6_PRO_amine": h_a6_am["PRO"],
                "h_A6_PRO_amide_intact": h_a6_ad["PRO"],
                "h_A4_PRO_ref": h_pro_a4,
                "pro_pep_less_hydrophobic_than_A4": bool(h_a6["PRO"] < h_pro_a4),
                "pro_pep_less_hydrophobic_than_A6_amine": bool(h_a6["PRO"] < h_a6_am["PRO"]),
            },
            "max_nonpolar_stokes_closure_norm": max_nonpolar_closure,
            "max_water_ses_stokes_closure": max_ses_closure,
            "min_eig_S_water_all": min_eig_S_water,
            "min_eig_S_oil_all": min_eig_S_oil,
            "mu_min_raw_all": mu_min_all,
            "mu_max_raw_all": mu_max_all,
            "max_e3_esp_ses_errors": max_e3_esp if arm_name == "living" else None,
            "max_e3_esp_ses_overall": max(max_e3_esp.values()) if arm_name == "living" else None,
            "max_e3_qm_scrf_errors": max_e3_qm if arm_name == "living" else None,
            "max_e3_qm_scrf_overall": max(max_e3_qm.values()) if arm_name == "living" else None,
            "max_mesh_194_vs_386_n14_kcal": max_mesh_n14 if arm_name == "living" else None,
            "max_mesh_194_vs_386_all24_kcal": max_mesh_all if arm_name == "living" else None,
            "rw1988_neutral14_benchmark": {
                "n": len(n14_keys),
                "residues": n14_keys,
                **m_scrf,
                "nested_ablations": {
                    "stageA5_ESP_vdW": m_a5,
                    "stageA6_ESP_SES": m_esp,
                    "stageA6_QM_rigid_SES": m_rigid,
                    "stageA6_QM_SCRF_SES": m_scrf,
                },
                "null_sasa_tot_spearman_rho": float(sr_sasa.statistic),
                "null_sasa_tot_spearman_p": float(sr_sasa.pvalue),
                "beats_sasa_null": bool(m_scrf["spearman_rho"] > abs(float(sr_sasa.statistic))),
                "all_hydrophobic8_positive": all(sp_out[k]["dG_oil_to_water_QM_SCRF_kcal"] > 0.0 for k in HYDROPHOBIC8_RW),
                "all_hydrophobic8_h_pos": all(h_a6[k] > 0.0 for k in HYDROPHOBIC8_RW),
                "all_hydrophilic5_negative": all(sp_out[k]["dG_oil_to_water_QM_SCRF_kcal"] < 0.0 for k in HYDROPHILIC5_RW),
                "all_hydrophilic5_h_zero": all(h_a6[k] == 0.0 for k in HYDROPHILIC5_RW),
            },
            "ionic4_separation": {
                "max_ion_dG_oil_to_water_kcal": max_ion_v,
                "min_neutral14_dG_oil_to_water_kcal": min_n14_v,
                "all_ions_below_minus20": bool(max_ion_v < -20.0),
                "ions_strictly_below_neutrals": bool(max_ion_v < min_n14_v),
                "all_ions_h_zero": all(h_a6[k] == 0.0 for k in IONIC_4),
            },
            "species": sp_out,
        }

    return {
        "schema": "rung31_stageA6_block2_ses_qm_scrf_v1_0",
        "e3_qm_species": list(E3_QM_SPECIES),
        "arms": arms_out,
    }


# =============================================================================
# Block 3A (Upgraded All-Atom Phase 5) & Block 3B (3-PDB + Repeat 10 + Blind 10)
# =============================================================================

def _pack_and_area_worker(task: Tuple[str, np.ndarray, np.ndarray, Dict[str, Any], Optional[List[int]]]) -> Tuple[str, List[int], float, np.ndarray]:
    tag, aa_c, bb, atom_arm, fixed_rot = task
    if fixed_rot is None:
        ridx, sc, clash = pack_allatom_sidechains(aa_c, bb, atom_arm)
    else:
        ridx = list(fixed_rot)
        sc = build_sidechains_fixed_rotamers(aa_c, bb, ridx)
        clash = -1.0
    area = protein_allatom_sasa_by_aa(aa_c, bb, sc, atom_arm)
    return tag, ridx, clash, area


def _pdb_panel_worker(task: Tuple[str, Path, Dict[str, Any], np.ndarray]) -> Tuple[str, Dict[str, Any]]:
    pid, fp, atom_liv, sc_rad_liv = task
    ch0, seq_names, aa_c, bb_arr, sc_cryst = dbb.parse_pdb_all_heavy(fp)
    rows_cryst = dbb.per_residue_all_atom_burial(aa_c, bb_arr, sc_cryst, atom_liv)
    rot_idx, sc_rebuilt, clash_e = pack_allatom_sidechains(aa_c, bb_arr, atom_liv)
    rows_reb = dbb.per_residue_all_atom_burial(aa_c, bb_arr, sc_rebuilt, atom_liv)
    rows_sp = owt.per_residue_sidechain_burial(aa_c, bb_arr, atom_liv, sc_rad_liv)
    assert len(rows_cryst) == len(rows_reb) == len(rows_sp), f"Burial row count mismatch on {pid}"
    merged: List[Dict[str, Any]] = []
    for rc, rr, rs in zip(rows_cryst, rows_reb, rows_sp):
        assert rc["res_index"] == rr["res_index"] == rs["res_index"]
        assert rc["code"] == rr["code"] == rs["code"]
        merged.append({
            "res_index": rc["res_index"],
            "aa": rc["aa"],
            "code": rc["code"],
            "rotamer_idx": int(rot_idx[rc["res_index"]]),
            "n_sc_heavy": rc["n_sc_heavy"],
            "sasa_folded_crystal_A2": rc["sasa_folded_A2"],
            "sasa_self_crystal_A2": rc["sasa_self_A2"],
            "burial_crystal": rc["burial_allatom"],
            "sasa_folded_rebuilt_A2": rr["sasa_folded_A2"],
            "sasa_self_rebuilt_A2": rr["sasa_self_A2"],
            "burial_rebuilt": rr["burial_allatom"],
            "r_tip_ang": rs["r_tip_ang"],
            "burial_sphere": rs["burial_fraction"],
        })
    return pid, {
        "chain": ch0,
        "n_residues_total": len(seq_names),
        "n_non_gly": len(merged),
        "rebuilt_rotamers": [int(x) for x in rot_idx],
        "rebuilt_clash_energy": float(clash_e),
        "residues": merged,
    }


def _eval_burial_panel_3modes(
    pdb_dir: Path,
    pdb_ids: Tuple[str, ...],
    atom_liv: Dict[str, Any],
    sc_rad_liv: np.ndarray,
    scales_map: Dict[str, np.ndarray],
    expected_n_non_gly: int,
    max_workers: int = 8,
) -> Dict[str, Any]:
    non_gly = [i for i, aa in enumerate(AA_ORDER_20) if aa != "GLY"]
    tasks = [(pid, pdb_dir / f"pdb_0000{pid}.pdb.gz", atom_liv, sc_rad_liv) for pid in pdb_ids]
    by_pdb: Dict[str, Any] = {}
    with ProcessPoolExecutor(max_workers=min(max_workers, len(tasks))) as ex:
        for pid, prec in ex.map(_pdb_panel_worker, tasks):
            by_pdb[pid] = prec

    pooled_rows: List[Dict[str, Any]] = []
    for pid in pdb_ids:
        for row in by_pdb[pid]["residues"]:
            rc = dict(row)
            rc["pdb"] = pid
            pooled_rows.append(rc)
    assert len(pooled_rows) == expected_n_non_gly, f"Expected {expected_n_non_gly} non-GLY, got {len(pooled_rows)}"

    codes_pool = np.array([r["code"] for r in pooled_rows], dtype=np.int32)
    b_cr_p = np.array([r["burial_crystal"] for r in pooled_rows], dtype=np.float64)
    s_cr_p = np.array([r["sasa_self_crystal_A2"] for r in pooled_rows], dtype=np.float64)
    b_rb_p = np.array([r["burial_rebuilt"] for r in pooled_rows], dtype=np.float64)
    s_rb_p = np.array([r["sasa_self_rebuilt_A2"] for r in pooled_rows], dtype=np.float64)
    b_sp_p = np.array([r["burial_sphere"] for r in pooled_rows], dtype=np.float64)
    s_sp_p = np.array([r["r_tip_ang"] for r in pooled_rows], dtype=np.float64)

    # Burial fidelity: rebuilt-all-atom vs crystal and single-sphere vs crystal
    r_rb_cr, p_rb_cr = owt._safe_spearman(b_rb_p, b_cr_p)
    r_sp_cr, p_sp_cr = owt._safe_spearman(b_sp_p, b_cr_p)
    rb_by_pdb: Dict[str, Any] = {}
    sp_by_pdb: Dict[str, Any] = {}
    for pid in pdb_ids:
        rl = by_pdb[pid]["residues"]
        bc = np.array([r["burial_crystal"] for r in rl], float)
        br = np.array([r["burial_rebuilt"] for r in rl], float)
        bs = np.array([r["burial_sphere"] for r in rl], float)
        rr1, _ = owt._safe_spearman(br, bc)
        rs1, _ = owt._safe_spearman(bs, bc)
        rb_by_pdb[pid] = {"spearman_rho": rr1, "mae": float(np.mean(np.abs(br - bc)))}
        sp_by_pdb[pid] = {"spearman_rho": rs1, "mae": float(np.mean(np.abs(bs - bc)))}

    burial_fidelity = {
        "rebuilt_vs_crystal_spearman_rho": r_rb_cr,
        "rebuilt_vs_crystal_spearman_p": p_rb_cr,
        "rebuilt_vs_crystal_mae": float(np.mean(np.abs(b_rb_p - b_cr_p))),
        "rebuilt_vs_crystal_by_pdb": rb_by_pdb,
        "sphere_vs_crystal_spearman_rho": r_sp_cr,
        "sphere_vs_crystal_spearman_p": p_sp_cr,
        "sphere_vs_crystal_mae": float(np.mean(np.abs(b_sp_p - b_cr_p))),
        "sphere_vs_crystal_by_pdb": sp_by_pdb,
    }

    def _eval_mode(bur_key: str, size_key: str, bur_pool: np.ndarray, size_pool: np.ndarray) -> Dict[str, Any]:
        scales_out: Dict[str, Any] = {}
        for s_name, h_vec in scales_map.items():
            h_pool = h_vec[codes_pool]
            rho_p, p_p = owt._safe_spearman(h_pool, bur_pool)
            part_p = owt._partial_spearman(h_pool, bur_pool, size_pool)
            per_p: Dict[str, Any] = {}
            for pid in pdb_ids:
                rlist = by_pdb[pid]["residues"]
                bp = np.array([r[bur_key] for r in rlist], dtype=np.float64)
                sz = np.array([r[size_key] for r in rlist], dtype=np.float64)
                hp = np.array([float(h_vec[r["code"]]) for r in rlist], dtype=np.float64)
                rs, ps = owt._safe_spearman(hp, bp)
                per_p[pid] = {
                    "spearman_rho": rs,
                    "spearman_p": ps,
                    "partial_spearman_ctrl_size": owt._partial_spearman(hp, bp, sz),
                    "n_nonzero_h": int(np.sum(hp > 0.0)),
                }
            s_rho_v = 0.0 if rho_p is None else float(rho_p)
            shuf_rhos: List[float] = []
            for sd in SHUFFLE_SEEDS:
                rng = np.random.default_rng(sd)
                perm = rng.permutation(non_gly)
                h_s = h_vec.copy()
                for dst, src in zip(non_gly, perm):
                    h_s[dst] = h_vec[src]
                rs, _ = owt._safe_spearman(h_s[codes_pool], bur_pool)
                shuf_rhos.append(0.0 if rs is None else rs)
            n_ge = sum(1 for r in shuf_rhos if r >= s_rho_v)
            scales_out[s_name] = {
                "n_pooled_non_gly": len(pooled_rows),
                "pooled_spearman_rho": rho_p,
                "pooled_spearman_p": p_p,
                "pooled_partial_spearman_ctrl_size": part_p,
                "by_pdb": per_p,
                "shuffled_h_null": {
                    "n_perms": len(shuf_rhos),
                    "mean_rho": fmean(shuf_rhos),
                    "empirical_perm_p_one_sided": (1 + n_ge) / (len(shuf_rhos) + 1),
                    "rhos": shuf_rhos,
                },
            }
        return {
            "scales": scales_out,
            "shuffled_h_null": scales_out["h_A6_living"]["shuffled_h_null"],
        }

    return {
        "pdb_ids": list(pdb_ids),
        "n_pooled_non_gly": len(pooled_rows),
        "by_pdb": by_pdb,
        "burial_fidelity": burial_fidelity,
        "crystal_all_atom": _eval_mode("burial_crystal", "sasa_self_crystal_A2", b_cr_p, s_cr_p),
        "rebuilt_all_atom": _eval_mode("burial_rebuilt", "sasa_self_rebuilt_A2", b_rb_p, s_rb_p),
        "single_sphere": _eval_mode("burial_sphere", "r_tip_ang", b_sp_p, s_sp_p),
    }


def compute_block3_allatom_transfer_and_blind10(
    b1_stagea: Dict[str, Any], b4_stagea: Dict[str, Any],
    b2_stagea2: Dict[str, Any], b2_stagea3: Dict[str, Any],
    b2_stagea4: Dict[str, Any], b2_stagea5: Dict[str, Any],
    b2_a6: Dict[str, Any],
    max_workers: int = 8,
) -> Dict[str, Any]:
    from bend_model import properties
    from fit_angles import angles
    from funnel_model import initialize
    from hydration_calibrate import build_hydration_lib, compose_burial, eval_hydration_shell
    from tip_coarse import pose

    inputs = json.loads(gzip.decompress((HYD_DOC / "inputs.json.gz").read_bytes()))
    labels = json.loads(gzip.decompress((HYD_DOC / "labels.json.gz").read_bytes()))
    grd = json.loads(gzip.decompress((HYD_DOC / "graded.json.gz").read_bytes()))
    ntraj = json.loads(gzip.decompress((HYD_DOC / "native_trajectories.json.gz").read_bytes()))
    springs = np.array(inputs["springs"], dtype=np.float64)
    gcases = grd["cases"]

    seq_by_pid: Dict[str, List[int]] = {}
    for it, lab in zip(inputs["items"], labels["cases"]):
        seq_by_pid.setdefault(lab["target"].lower(), it["sequence"])

    nat_base_score = {pid: float(ntraj[pid]["neutral"]["score_common"]) for pid in ("1vii", "1crn", "1pgb")}
    nat_burial = {pid: float(ntraj[pid]["initial"]["terms"]["burial"]) for pid in ("1vii", "1crn", "1pgb")}
    nat_bb = {pid: np.asarray(ntraj[pid]["neutral"]["bb"], dtype=np.float64) for pid in ("1vii", "1crn", "1pgb")}
    nat_aa = {pid: np.array(seq_by_pid[pid], np.int32) for pid in ("1vii", "1crn", "1pgb")}
    dec_base_score = [float(gcases[i]["neutral"]["score_common"]) for i in range(len(inputs["items"]))]
    dec_burial = [float(gcases[i]["neutral"]["burial"]) for i in range(len(inputs["items"]))]

    # 1. Generate exact Phase 5 breathing perturbations (identical to Stage A - A.5)
    breath_cache: List[Dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="stagea6_b3_") as td:
        td_p = Path(td)
        tlib = ac.compile_transfer_probe(td_p)
        hlib = build_hydration_lib(td_p)

        def _eval_breath(pid: str, grp: str, idx: int, seq: List[int], bb_in: Any) -> Dict[str, Any]:
            aa = np.array(seq, np.int32)
            n = len(aa)
            data = properties(aa)
            t = initialize(hlib, aa, data, springs, bb_in)
            xyz = np.ascontiguousarray(pose(aa, t), dtype=np.float64)
            theta = np.ascontiguousarray(angles(t["bb"]), dtype=np.float64)
            sh0 = eval_hydration_shell(hlib, aa, data, xyz, need_edges=True)
            b_init = np.ascontiguousarray(compose_burial(2, 1, sh0), dtype=np.float64)
            d_tor = ac._build_collective_mode(tlib, aa, data, xyz, b_init, springs, theta, t["bb"])
            eb, eo, ec = np.zeros(10), np.zeros(10), np.zeros(10)
            bb_o = np.zeros((n, 4, 3))
            bb_c = np.zeros((n, 4, 3))
            rc = tlib.stagea_breathing_counterfactual(
                n, aa.ctypes.data, data.ctypes.data, xyz.ctypes.data,
                b_init.ctypes.data, springs.ctypes.data, theta.ctypes.data,
                d_tor.ctypes.data, eb.ctypes.data, eo.ctypes.data, ec.ctypes.data,
                bb_o.ctypes.data, bb_c.ctypes.data,
            )
            assert rc == 0, f"Breathing counterfactual failed on {pid}/{grp}/{idx}: rc={rc}"
            drg_o = float(eo[8] - eb[8])
            drg_c = float(ec[8] - eb[8])
            assert drg_o > 0.0 and drg_c < 0.0
            return {
                "pid": pid, "grp": grp, "idx": idx,
                "aa": aa, "bb0": np.asarray(t["bb"], float), "bb_o": bb_o, "bb_c": bb_c,
                "e_base": eb.tolist(), "e_open": eo.tolist(), "e_close": ec.tolist(),
                "wo_base": float(eo[0] - eb[0]), "wc_base": float(ec[0] - eb[0]),
                "d_bur_o": float(eo[5] - eb[5]), "d_bur_c": float(ec[5] - eb[5]),
                "drg_o": drg_o, "drg_c": drg_c,
            }

        for pid in ("1vii", "1crn", "1pgb"):
            breath_cache.append(_eval_breath(pid, "native", -1, seq_by_pid[pid], nat_bb[pid].tolist()))
        for idx, lab in enumerate(labels["cases"]):
            if lab["band"] != "near":
                continue
            grp = "compact" if lab["stratum"] == "compact" else "extended"
            it = inputs["items"][idx]
            breath_cache.append(_eval_breath(lab["target"], grp, idx, it["sequence"], it["bb"]))

    # 2. Compute BOTH single-sphere CB AND upgraded all-atom side-chain exposed areas (living & frozen)
    sc_rad_map: Dict[str, np.ndarray] = {}
    sphere_areas: Dict[str, Any] = {}
    allatom_areas: Dict[str, Any] = {}
    allatom_rots: Dict[str, Any] = {}

    for arm_name in ("living", "frozen"):
        atom_arm = b1_stagea["arms"][arm_name]
        sc_rad = np.array([
            ((3.0 * float(b4_stagea["species"][aa][f"sasa_{arm_name}"]["vdw_volume_A3"])) / (4.0 * math.pi)) ** (1.0 / 3.0)
            for aa in AA_ORDER_20
        ], dtype=np.float64)
        sc_rad_map[arm_name] = sc_rad

        # Single-sphere areas (for direct comparison + Stage A/A.2/A.3 anchors)
        s_nat = {pid: ac.protein_sasa_by_aa(nat_aa[pid], nat_bb[pid], atom_arm, sc_rad) for pid in ("1vii", "1crn", "1pgb")}
        s_dec = [ac.protein_sasa_by_aa(np.array(it["sequence"], np.int32), np.asarray(it["bb"], float), atom_arm, sc_rad) for it in inputs["items"]]
        s_br = [
            (
                ac.protein_sasa_by_aa(bc["aa"], bc["bb0"], atom_arm, sc_rad),
                ac.protein_sasa_by_aa(bc["aa"], bc["bb_o"], atom_arm, sc_rad),
                ac.protein_sasa_by_aa(bc["aa"], bc["bb_c"], atom_arm, sc_rad),
            )
            for bc in breath_cache
        ]
        sphere_areas[arm_name] = (s_nat, s_dec, s_br)

        # All-atom areas: pack natives, decoys, and base breathing states in parallel; then fixed-rotamer open/close
        tasks_p1: List[Tuple[str, np.ndarray, np.ndarray, Dict[str, Any], Optional[List[int]]]] = []
        for pid in ("1vii", "1crn", "1pgb"):
            tasks_p1.append((f"nat:{pid}", nat_aa[pid], nat_bb[pid], atom_arm, None))
        for idx, it in enumerate(inputs["items"]):
            tasks_p1.append((f"dec:{idx}", np.array(it["sequence"], np.int32), np.asarray(it["bb"], float), atom_arm, None))
        for bi, bc in enumerate(breath_cache):
            tasks_p1.append((f"br0:{bi}", bc["aa"], bc["bb0"], atom_arm, None))

        p1_map: Dict[str, Tuple[List[int], float, np.ndarray]] = {}
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            for tag, ridx, clash, area in ex.map(_pack_and_area_worker, tasks_p1):
                p1_map[tag] = (ridx, clash, area)

        # Fixed-rotamer open & closed breathing states (zero discontinuous rotamer jumps!)
        tasks_p2: List[Tuple[str, np.ndarray, np.ndarray, Dict[str, Any], Optional[List[int]]]] = []
        for bi, bc in enumerate(breath_cache):
            r0 = p1_map[f"br0:{bi}"][0]
            tasks_p2.append((f"bro:{bi}", bc["aa"], bc["bb_o"], atom_arm, r0))
            tasks_p2.append((f"brc:{bi}", bc["aa"], bc["bb_c"], atom_arm, r0))

        p2_map: Dict[str, np.ndarray] = {}
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            for tag, _, _, area in ex.map(_pack_and_area_worker, tasks_p2):
                p2_map[tag] = area

        aa_nat = {pid: p1_map[f"nat:{pid}"][2] for pid in ("1vii", "1crn", "1pgb")}
        aa_dec = [p1_map[f"dec:{idx}"][2] for idx in range(len(inputs["items"]))]
        aa_br = [(p1_map[f"br0:{bi}"][2], p2_map[f"bro:{bi}"], p2_map[f"brc:{bi}"]) for bi in range(len(breath_cache))]
        allatom_areas[arm_name] = (aa_nat, aa_dec, aa_br)
        allatom_rots[arm_name] = {
            "native_rotamers": {pid: p1_map[f"nat:{pid}"][0] for pid in ("1vii", "1crn", "1pgb")},
            "decoy_rotamers": [p1_map[f"dec:{idx}"][0] for idx in range(len(inputs["items"]))],
            "breathing_rotamers": [p1_map[f"br0:{bi}"][0] for bi in range(len(breath_cache))],
        }

    def _dot_h(mode: str, arm_name: str, h_vec: np.ndarray):
        h_pos = np.maximum(0.0, np.asarray(h_vec, dtype=np.float64))
        a_nat, a_dec, a_br = allatom_areas[arm_name] if mode == "all_atom" else sphere_areas[arm_name]
        s_nat = {pid: float(np.dot(h_pos, a_nat[pid])) for pid in ("1vii", "1crn", "1pgb")}
        s_dec = [float(np.dot(h_pos, av)) for av in a_dec]
        s_br = [(float(np.dot(h_pos, a0)), float(np.dot(h_pos, ao)), float(np.dot(h_pos, ac_v))) for a0, ao, ac_v in a_br]
        return s_nat, s_dec, s_br

    def _score_arm(gamma: float, subtract_burial: bool, mode: str, s_nat, s_dec, s_br) -> Dict[str, Any]:
        sub_f = 1.0 if subtract_burial else 0.0
        wins_cmp = wins_ext = 0
        wins_by_tgt = {"1vii": 0, "1crn": 0, "1pgb": 0}
        gaps = []
        for ck, pl in grd["pairs"].items():
            is_cmp = "compact" in ck
            for i_near, j_far in pl:
                en = dec_base_score[i_near] - sub_f * dec_burial[i_near] + gamma * s_dec[i_near]
                ef = dec_base_score[j_far] - sub_f * dec_burial[j_far] + gamma * s_dec[j_far]
                gaps.append(ef - en)
                if en < ef:
                    if is_cmp:
                        wins_cmp += 1
                    else:
                        wins_ext += 1
                    wins_by_tgt[labels["cases"][i_near]["target"].lower()] += 1
        below = {"1vii": 0, "1crn": 0, "1pgb": 0}
        for idx, lab in enumerate(labels["cases"]):
            pid = lab["target"]
            if (dec_base_score[idx] - sub_f * dec_burial[idx] + gamma * s_dec[idx]) < (nat_base_score[pid] - sub_f * nat_burial[pid] + gamma * s_nat[pid]):
                below[pid] += 1
        by_grp: Dict[str, Any] = {}
        for grp in ("native", "compact", "extended"):
            wo_l, wc_l, pr_l, per_nat = [], [], [], {}
            for bc, (s0, so, sc_v) in zip(breath_cache, s_br):
                if bc["grp"] != grp:
                    continue
                wo = bc["wo_base"] - sub_f * bc["d_bur_o"] + gamma * (so - s0)
                wc = bc["wc_base"] - sub_f * bc["d_bur_c"] + gamma * (sc_v - s0)
                pr = wo - wc
                wo_l.append(wo)
                wc_l.append(wc)
                pr_l.append(pr)
                if grp == "native":
                    per_nat[bc["pid"]] = {"W_open": wo, "W_close": wc, "P_R": pr}
            by_grp[grp] = {
                "n": len(pr_l), "inward_wins": sum(1 for x in pr_l if x > 0.0),
                "mean_W_open": fmean(wo_l), "mean_W_close": fmean(wc_l), "mean_P_R": fmean(pr_l),
            }
            if grp == "native":
                by_grp[grp]["by_target"] = per_nat
        return {
            "geometry_mode": mode,
            "gamma_kcal_per_A2": gamma,
            "subtract_burial": subtract_burial,
            "static_recognition": {
                "wins_total": wins_cmp + wins_ext, "n_pairs": 72,
                "accuracy": (wins_cmp + wins_ext) / 72.0,
                "wins_compact": wins_cmp, "wins_extended": wins_ext,
                "wins_by_target": wins_by_tgt,
                "mean_gap": fmean(gaps), "decoys_below_native": below,
            },
            "breathing_tug_of_war": by_grp,
        }

    arm_a6_l = b2_a6["arms"]["living"]
    arm_a6_f = b2_a6["arms"]["frozen"]
    g_a6_l = float(arm_a6_l["gamma_oil_to_water_A6_kcal_per_A2"])
    g_a6_f = float(arm_a6_f["gamma_oil_to_water_A6_kcal_per_A2"])
    g_a5_l = float(b2_stagea5["arms"]["living"]["gamma_oil_to_water_A5_kcal_per_A2"])
    g_a3_l = float(b2_stagea3["arms"]["living"]["gamma_eff_A3_kcal_per_A2"])
    g_stagea = float(b4_stagea["hydration_scale"]["living"]["gamma_chem_kcal_per_A2"])

    h_a6_l = np.array([float(arm_a6_l["species"][aa]["h_A6_norm"]) for aa in AA_ORDER_20], float)
    h_a6_f = np.array([float(arm_a6_f["species"][aa]["h_A6_norm"]) for aa in AA_ORDER_20], float)
    h_a6_rigid = np.array([float(arm_a6_l["species"][aa]["h_A6_qm_rigid_norm"]) for aa in AA_ORDER_20], float)
    h_a6_esp = np.array([float(arm_a6_l["species"][aa]["h_A6_esp_ses_norm"]) for aa in AA_ORDER_20], float)
    h_a6_am = np.array([float(arm_a6_l["species"][aa]["h_A6_pro_amine_norm"]) for aa in AA_ORDER_20], float)
    h_a6_ad = np.array([float(arm_a6_l["species"][aa]["h_A6_pro_amide_norm"]) for aa in AA_ORDER_20], float)
    h_a5_l = np.array([float(b2_stagea5["arms"]["living"]["species"][aa]["h_A5_norm"]) for aa in AA_ORDER_20], float)
    h_a4_l = np.array([float(b2_stagea4["arms"]["living"]["species"][aa]["h_A4_norm"]) for aa in AA_ORDER_20], float)
    h_a3_l = np.array([float(b2_stagea3["arms"]["living"]["species"][aa]["h_A3_norm"]) for aa in AA_ORDER_20], float)
    h_a2_l = np.array([float(b2_stagea2["arms"]["living"]["species"][aa]["h_shell_norm"]) for aa in AA_ORDER_20], float)
    h_a1_l = np.array([float(b4_stagea["hydration_scale"]["living"]["by_aa"][aa]["h_chem_norm"]) for aa in AA_ORDER_20], float)

    z_nat = {pid: 0.0 for pid in ("1vii", "1crn", "1pgb")}
    z_dec = [0.0] * len(inputs["items"])
    z_br = [(0.0, 0.0, 0.0)] * len(breath_cache)

    arms_out: Dict[str, Any] = {
        "baseline": _score_arm(0.0, False, "baseline", z_nat, z_dec, z_br),
        "replace_allatom_living": _score_arm(g_a6_l, True, "all_atom", *_dot_h("all_atom", "living", h_a6_l)),
        "replace_allatom_frozen": _score_arm(g_a6_f, True, "all_atom", *_dot_h("all_atom", "frozen", h_a6_f)),
        "h_A6_allatom_at_gamma_eff_A3": _score_arm(g_a3_l, True, "all_atom", *_dot_h("all_atom", "living", h_a6_l)),
        "h_A6_sphere_at_gamma_A6": _score_arm(g_a6_l, True, "single_sphere", *_dot_h("single_sphere", "living", h_a6_l)),
        "h_A6_sphere_at_gamma_eff_A3": _score_arm(g_a3_l, True, "single_sphere", *_dot_h("single_sphere", "living", h_a6_l)),
        "h_A6_qm_rigid_allatom_at_gamma_A6": _score_arm(g_a6_l, True, "all_atom", *_dot_h("all_atom", "living", h_a6_rigid)),
        "h_A6_esp_ses_allatom_at_gamma_A6": _score_arm(g_a6_l, True, "all_atom", *_dot_h("all_atom", "living", h_a6_esp)),
        "h_A6_pro_amine_allatom_at_gamma_A6": _score_arm(g_a6_l, True, "all_atom", *_dot_h("all_atom", "living", h_a6_am)),
        "h_A6_pro_amide_allatom_at_gamma_A6": _score_arm(g_a6_l, True, "all_atom", *_dot_h("all_atom", "living", h_a6_ad)),
        "h_A5_allatom_at_gamma_A5": _score_arm(g_a5_l, True, "all_atom", *_dot_h("all_atom", "living", h_a5_l)),
        "h_A5_allatom_at_gamma_eff_A3": _score_arm(g_a3_l, True, "all_atom", *_dot_h("all_atom", "living", h_a5_l)),
        "h_A4_allatom_at_gamma_A5": _score_arm(g_a5_l, True, "all_atom", *_dot_h("all_atom", "living", h_a4_l)),
        "stageA3_h_at_gamma_eff_A3": _score_arm(g_a3_l, True, "single_sphere", *_dot_h("single_sphere", "living", h_a3_l)),
        "stageA2_h_at_gamma_eff_A3": _score_arm(g_a3_l, True, "single_sphere", *_dot_h("single_sphere", "living", h_a2_l)),
        "stageA_unbalanced_reference": _score_arm(g_stagea, True, "single_sphere", *_dot_h("single_sphere", "living", h_a1_l)),
    }

    non_gly = [i for i, aa in enumerate(AA_ORDER_20) if aa != "GLY"]

    def _run_shuffles_allatom(gamma_val: float, target_wins: int) -> Dict[str, Any]:
        rows = []
        for sd in SHUFFLE_SEEDS:
            rng = np.random.default_rng(sd)
            perm = rng.permutation(non_gly)
            h_s = h_a6_l.copy()
            for dst, src in zip(non_gly, perm):
                h_s[dst] = h_a6_l[src]
            sn_s, sd_s, sb_s = _dot_h("all_atom", "living", h_s)
            res_s = _score_arm(gamma_val, True, "all_atom", sn_s, sd_s, sb_s)
            rows.append({
                "seed": int(sd), "h_perm": h_s.tolist(),
                "wins_total": res_s["static_recognition"]["wins_total"],
                "accuracy": res_s["static_recognition"]["accuracy"],
                "mean_gap": res_s["static_recognition"]["mean_gap"],
                "decoys_below_native": res_s["static_recognition"]["decoys_below_native"],
                "ext_mean_P_R": res_s["breathing_tug_of_war"]["extended"]["mean_P_R"],
                "cmp_mean_P_R": res_s["breathing_tug_of_war"]["compact"]["mean_P_R"],
            })
        wlist = [r["wins_total"] for r in rows]
        n_ge = sum(1 for w in wlist if w >= target_wins)
        return {
            "gamma_kcal_per_A2": gamma_val, "n_perms": len(rows),
            "sum_wins": int(sum(wlist)), "mean_wins": fmean(wlist),
            "mean_accuracy": sum(wlist) / (72.0 * len(rows)),
            "mean_ext_P_R": fmean(r["ext_mean_P_R"] for r in rows),
            "mean_cmp_P_R": fmean(r["cmp_mean_P_R"] for r in rows),
            "target_strictly_beats_null_int": bool(len(rows) * target_wins > sum(wlist)),
            "empirical_perm_p_one_sided": (1 + n_ge) / (len(rows) + 1),
            "perms": rows,
        }

    arms_out["shuffled_h_null_allatom_at_gamma_A6"] = _run_shuffles_allatom(
        g_a6_l, arms_out["replace_allatom_living"]["static_recognition"]["wins_total"]
    )
    arms_out["shuffled_h_null_allatom_at_gamma_eff_A3"] = _run_shuffles_allatom(
        g_a3_l, arms_out["h_A6_allatom_at_gamma_eff_A3"]["static_recognition"]["wins_total"]
    )

    # 3. Block 3B: All 3 PDB panels x 3 burial modes x 10 scales x 200 permutations
    scales_3b = {
        "h_A6_living": h_a6_l,
        "h_A6_qm_rigid": h_a6_rigid,
        "h_A6_esp_ses": h_a6_esp,
        "h_A6_pro_amine": h_a6_am,
        "h_A6_pro_amide": h_a6_ad,
        "h_A5_living": h_a5_l,
        "h_A4_living": h_a4_l,
        "h_A3_living": h_a3_l,
        "h_A2_living": h_a2_l,
        "h_A_living": h_a1_l,
    }
    atom_liv = b1_stagea["arms"]["living"]
    sc_rad_liv = sc_rad_map["living"]
    print("[stageA6] Block 3B: evaluating 3-PDB, repeat 10-PDB, and strictly blind monomeric 10-PDB panels...", file=sys.stderr, flush=True)
    panel_3 = _eval_burial_panel_3modes(PDB_3_DIR, PANEL_3_PIDS, atom_liv, sc_rad_liv, scales_3b, 54, max_workers=max_workers)
    panel_10_a5 = _eval_burial_panel_3modes(PDB_10_A5_DIR, PANEL_10_A5_PIDS, atom_liv, sc_rad_liv, scales_3b, 698, max_workers=max_workers)
    panel_10_blind = _eval_burial_panel_3modes(PDB_10_A6_DIR, PANEL_10_A6_PIDS, atom_liv, sc_rad_liv, scales_3b, 858, max_workers=max_workers)

    raw_cases = {
        "allatom_native_area_by_aa_living": {pid: allatom_areas["living"][0][pid].tolist() for pid in ("1vii", "1crn", "1pgb")},
        "allatom_native_area_by_aa_frozen": {pid: allatom_areas["frozen"][0][pid].tolist() for pid in ("1vii", "1crn", "1pgb")},
        "allatom_decoy_area_by_aa_living": [av.tolist() for av in allatom_areas["living"][1]],
        "allatom_decoy_area_by_aa_frozen": [av.tolist() for av in allatom_areas["frozen"][1]],
        "sphere_native_area_by_aa_living": {pid: sphere_areas["living"][0][pid].tolist() for pid in ("1vii", "1crn", "1pgb")},
        "sphere_decoy_area_by_aa_living": [av.tolist() for av in sphere_areas["living"][1]],
        "allatom_rotamers_living": allatom_rots["living"],
        "allatom_rotamers_frozen": allatom_rots["frozen"],
        "breathing_rows": [
            {
                "pid": bc["pid"], "grp": bc["grp"], "idx": bc["idx"],
                "bb0": bc["bb0"].tolist(), "bb_o": bc["bb_o"].tolist(), "bb_c": bc["bb_c"].tolist(),
                "e_base": bc["e_base"], "e_open": bc["e_open"], "e_close": bc["e_close"],
                "wo_base": bc["wo_base"], "wc_base": bc["wc_base"],
                "d_bur_o": bc["d_bur_o"], "d_bur_c": bc["d_bur_c"],
                "drg_o": bc["drg_o"], "drg_c": bc["drg_c"],
                "allatom_area0_living": aal[0].tolist(), "allatom_area_o_living": aal[1].tolist(), "allatom_area_c_living": aal[2].tolist(),
                "allatom_area0_frozen": aaf[0].tolist(), "allatom_area_o_frozen": aaf[1].tolist(), "allatom_area_c_frozen": aaf[2].tolist(),
                "sphere_area0_living": spl[0].tolist(), "sphere_area_o_living": spl[1].tolist(), "sphere_area_c_living": spl[2].tolist(),
            }
            for bc, aal, aaf, spl in zip(breath_cache, allatom_areas["living"][2], allatom_areas["frozen"][2], sphere_areas["living"][2])
        ],
    }

    return {
        "schema": "rung31_stageA6_block3_allatom_transfer_v1_0",
        "arms": arms_out,
        "panel_3pdb": panel_3,
        "panel_10pdb_a5": panel_10_a5,
        "panel_10pdb_blind_a6": panel_10_blind,
        "raw": raw_cases,
    }


# =============================================================================
# Pre-Registered Gate Evaluation (F1-F4; strict code = protocol parity)
# =============================================================================

def evaluate_gates(b1: Dict[str, Any], b2: Dict[str, Any], b3: Dict[str, Any]) -> Dict[str, Any]:
    sb = b1["analytical_sphere_benchmarks"]
    c1_sph = all(
        sb[tag]["born_rel_err"] < 0.02 and sb[tag]["onsager_rel_err"] < 0.02 and sb[tag]["kirkwood_rel_err"] < 0.02
        and sb[tag]["min_eig_S"] > 0.01 and sb[tag]["mu_min_raw"] >= -0.55 and sb[tag]["mu_max_raw"] <= 0.55
        for tag in ("oil", "water")
    )
    imm = b1["by_arm"]["living"]["two_solvent_immiscibility_qm_scrf"]
    c1_imm = (
        imm["H2O_oil_to_water_kcal"] < -2.0 and imm["C6H12_oil_to_water_kcal"] > 3.0
        and imm["H2O_G_SCRF_water_kcal"] <= imm["H2O_G_rigid_water_kcal"] <= 0.0
        and imm["H2O_G_SCRF_water_kcal"] <= imm["H2O_G_SCRF_oil_kcal"] <= 0.0
        and imm["C6H12_G_SCRF_water_kcal"] <= 0.0 and imm["C6H12_G_SCRF_oil_kcal"] <= 0.0
    )
    c1_clr = bool(
        b1["curved_clr_verification"]["water_all_living_lt_frozen"]
        and b1["curved_clr_verification"]["oil_all_living_lt_frozen"]
    )
    gate_f1 = bool(c1_sph and c1_imm and c1_clr)

    dl2 = b2["arms"]["living"]
    sp_map = dl2["species"]
    gate_f2 = bool(
        len(sp_map) == 24
        and all(
            s["water_ses_min_eig_S"] > 0.01 and s["oil_min_eig_S"] > 1e-4
            and -0.55 <= s["water_ses_mu_min"] and s["water_ses_mu_max"] <= 0.55
            and -0.55 <= s["oil_mu_min"] and s["oil_mu_max"] <= 0.55
            and s["water_ses_stokes_closure"] < 0.05
            and s["vac_scf_converged"] and s["water_qm"]["scf_converged"] and s["oil_qm"]["scf_converged"]
            and s["water_qm"]["dE_dist_kcal"] >= -1e-7 and s["oil_qm"]["dE_dist_kcal"] >= -1e-7
            and s["dG_elec_water_QM_SCRF_kcal"] <= s["dG_elec_water_QM_rigid_kcal"] + 1e-7
            and s["dG_elec_water_QM_rigid_kcal"] <= 1e-7
            and s["dG_elec_oil_QM_SCRF_kcal"] <= s["dG_elec_oil_QM_rigid_kcal"] + 1e-7
            and s["dG_elec_oil_QM_rigid_kcal"] <= 1e-7
            and s["dG_elec_water_QM_SCRF_kcal"] <= s["dG_elec_oil_QM_SCRF_kcal"] + 1e-7
            and s["dG_elec_water_ESP_SES_kcal"] <= s["dG_elec_oil_ESP_kcal"] + 1e-7
            and s["dG_elec_oil_ESP_kcal"] <= 1e-7
            and s["chi_vdW"] == 1 and s["stokes_closure_norm"] < 1e-12
            and s["W_cav_water_kcal"] > 0.0 and s["W_cav_oil_kcal"] > 0.0
            and s["dG_vdW_water_kcal"] < 0.0 and s["dG_vdW_oil_kcal"] < 0.0
            for s in sp_map.values()
        )
        and dl2["max_e3_esp_ses_overall"] < 1e-11
        and dl2["max_e3_qm_scrf_overall"] < 1e-8
        and dl2["max_mesh_194_vs_386_n14_kcal"] < 0.25
        and dl2["max_mesh_194_vs_386_all24_kcal"] < 0.60
        and 0.0 < dl2["gamma_oil_to_water_A6_kcal_per_A2"] < float(b1["gamma_CP_water_kcal_per_A2"])
    )

    rw = dl2["rw1988_neutral14_benchmark"]
    ion = dl2["ionic4_separation"]
    pro_c = dl2["proline_context"]
    gate_f3 = bool(
        rw["spearman_rho"] >= 0.88 and rw["spearman_p"] < 1e-3 and rw["beats_sasa_null"]
        and rw["mae_kcal"] < 2.0 and abs(rw["mean_signed_residual_kcal"]) < 1.5
        and rw["all_hydrophobic8_positive"] and rw["all_hydrophobic8_h_pos"]
        and rw["all_hydrophilic5_negative"] and rw["all_hydrophilic5_h_zero"]
        and ion["all_ions_below_minus20"] and ion["ions_strictly_below_neutrals"] and ion["all_ions_h_zero"]
        and pro_c["pro_pep_less_hydrophobic_than_A4"] and pro_c["pro_pep_less_hydrophobic_than_A6_amine"]
    )

    arms = b3["arms"]
    base = arms["baseline"]
    prim = arms["replace_allatom_living"]
    resc = arms["h_A6_allatom_at_gamma_eff_A3"]
    sh_a6 = arms["shuffled_h_null_allatom_at_gamma_A6"]
    sh_a3 = arms["shuffled_h_null_allatom_at_gamma_eff_A3"]
    gate_f4a = bool(
        prim["static_recognition"]["wins_total"] >= 58
        and all(v == 0 for v in prim["static_recognition"]["decoys_below_native"].values())
        and sh_a6["target_strictly_beats_null_int"]
        and resc["static_recognition"]["wins_total"] >= 58
        and all(v == 0 for v in resc["static_recognition"]["decoys_below_native"].values())
        and sh_a3["target_strictly_beats_null_int"]
        and (resc["breathing_tug_of_war"]["extended"]["mean_P_R"] - base["breathing_tug_of_war"]["extended"]["mean_P_R"]) > 0.5
        and resc["breathing_tug_of_war"]["extended"]["mean_P_R"] > resc["breathing_tug_of_war"]["compact"]["mean_P_R"]
    )

    p10_r = b3["panel_10pdb_a5"]
    p10_r_fid = p10_r["burial_fidelity"]
    p10_r_cr = p10_r["crystal_all_atom"]["scales"]["h_A6_living"]
    p10_r_sp = p10_r["single_sphere"]["scales"]["h_A6_living"]
    p10_r_sh = p10_r["crystal_all_atom"]["shuffled_h_null"]
    p10_r_by = [p10_r_cr["by_pdb"][pid]["spearman_rho"] for pid in PANEL_10_A5_PIDS]
    gate_f4b = bool(
        p10_r_fid["rebuilt_vs_crystal_spearman_rho"] is not None
        and p10_r_fid["sphere_vs_crystal_spearman_rho"] is not None
        and p10_r_fid["rebuilt_vs_crystal_spearman_rho"] >= 0.85
        and p10_r_fid["rebuilt_vs_crystal_spearman_rho"] > p10_r_fid["sphere_vs_crystal_spearman_rho"]
        and p10_r_cr["pooled_spearman_rho"] is not None
        and p10_r_cr["pooled_partial_spearman_ctrl_size"] is not None
        and p10_r_sp["pooled_spearman_rho"] is not None
        and p10_r_cr["pooled_spearman_rho"] >= 0.45
        and p10_r_sh["empirical_perm_p_one_sided"] <= 0.01
        and p10_r_cr["pooled_partial_spearman_ctrl_size"] >= 0.35
        and p10_r_cr["pooled_spearman_rho"] > p10_r_sp["pooled_spearman_rho"]
        and all(v is not None and v > 0.20 for v in p10_r_by)
    )

    p10_b = b3["panel_10pdb_blind_a6"]
    p10_b_fid = p10_b["burial_fidelity"]
    p10_b_cr = p10_b["crystal_all_atom"]["scales"]["h_A6_living"]
    p10_b_rb = p10_b["rebuilt_all_atom"]["scales"]["h_A6_living"]
    p10_b_sp = p10_b["single_sphere"]["scales"]["h_A6_living"]
    p10_b_a3 = p10_b["crystal_all_atom"]["scales"]["h_A3_living"]
    p10_b_sh = p10_b["crystal_all_atom"]["shuffled_h_null"]
    p10_b_by = [p10_b_cr["by_pdb"][pid]["spearman_rho"] for pid in PANEL_10_A6_PIDS]
    gate_f4c = bool(
        p10_b_cr["pooled_spearman_rho"] is not None
        and p10_b_cr["pooled_partial_spearman_ctrl_size"] is not None
        and p10_b_rb["pooled_spearman_rho"] is not None
        and p10_b_sp["pooled_spearman_rho"] is not None
        and p10_b_a3["pooled_spearman_rho"] is not None
        and p10_b_fid["rebuilt_vs_crystal_spearman_rho"] is not None
        and p10_b_cr["pooled_spearman_rho"] >= 0.45
        and p10_b_sh["empirical_perm_p_one_sided"] <= 0.01
        and p10_b_cr["pooled_partial_spearman_ctrl_size"] >= 0.35
        and p10_b_cr["pooled_spearman_rho"] > p10_b_sp["pooled_spearman_rho"]
        and p10_b_cr["pooled_spearman_rho"] > p10_b_a3["pooled_spearman_rho"]
        and p10_b_rb["pooled_spearman_rho"] > p10_b_sp["pooled_spearman_rho"]
        and p10_b_fid["rebuilt_vs_crystal_spearman_rho"] >= 0.85
        and all(v is not None and v > 0.20 for v in p10_b_by)
    )
    gate_f4 = bool(gate_f4a and gate_f4b and gate_f4c)

    return {
        "gate_F1_ses_spheres_qm_immiscibility_clr": gate_f1,
        "gate_F2_smooth_ses_variational_scrf_e3_mesh": gate_f2,
        "gate_F3_rw1988_repeat_and_proline_context": gate_f3,
        "gate_F4a_allatom_phase5_recognition_breathing": gate_f4a,
        "gate_F4b_rebuilt_validator_and_repeat_10pdb": gate_f4b,
        "gate_F4c_strictly_blind_monomeric_10pdb": gate_f4c,
        "gate_F4_protein_allatom_and_blind_transfer": gate_f4,
        "diagnostics": {
            "F1_oil_onsager_rel_err": sb["oil"]["onsager_rel_err"],
            "F1_water_kirkwood_rel_err": sb["water"]["kirkwood_rel_err"],
            "F1_H2O_o2w_kcal": imm["H2O_oil_to_water_kcal"],
            "F1_C6H12_o2w_kcal": imm["C6H12_oil_to_water_kcal"],
            "F2_min_eig_S_water": dl2["min_eig_S_water_all"],
            "F2_min_eig_S_oil": dl2["min_eig_S_oil_all"],
            "F2_mu_min_raw_all": dl2["mu_min_raw_all"],
            "F2_mu_max_raw_all": dl2["mu_max_raw_all"],
            "F2_max_water_ses_closure": dl2["max_water_ses_stokes_closure"],
            "F2_max_e3_esp_ses": dl2["max_e3_esp_ses_overall"],
            "F2_max_e3_qm_scrf": dl2["max_e3_qm_scrf_overall"],
            "F2_max_mesh_n14_kcal": dl2["max_mesh_194_vs_386_n14_kcal"],
            "F2_max_mesh_all24_kcal": dl2["max_mesh_194_vs_386_all24_kcal"],
            "F2_gamma_A6": dl2["gamma_oil_to_water_A6_kcal_per_A2"],
            "F3_rw1988_rho": rw["spearman_rho"],
            "F3_rw1988_mae_kcal": rw["mae_kcal"],
            "F3_rw1988_mean_resid_kcal": rw["mean_signed_residual_kcal"],
            "F3_h_A6_PRO_pep": pro_c["h_A6_PRO_pep"],
            "F3_h_A6_PRO_amine": pro_c["h_A6_PRO_amine"],
            "F4a_allatom_primary_wins": prim["static_recognition"]["wins_total"],
            "F4a_allatom_primary_shuf_p": sh_a6["empirical_perm_p_one_sided"],
            "F4a_allatom_gA3_wins": resc["static_recognition"]["wins_total"],
            "F4a_allatom_gA3_dPR_ext": resc["breathing_tug_of_war"]["extended"]["mean_P_R"] - base["breathing_tug_of_war"]["extended"]["mean_P_R"],
            "F4a_sphere_gA6_wins": arms["h_A6_sphere_at_gamma_A6"]["static_recognition"]["wins_total"],
            "F4a_hA5_allatom_wins": arms["h_A5_allatom_at_gamma_A5"]["static_recognition"]["wins_total"],
            "F4b_repeat10_rebuilt_fidelity_rho": p10_r_fid["rebuilt_vs_crystal_spearman_rho"],
            "F4b_repeat10_sphere_fidelity_rho": p10_r_fid["sphere_vs_crystal_spearman_rho"],
            "F4b_repeat10_crystal_rho": p10_r_cr["pooled_spearman_rho"],
            "F4c_blind10_rebuilt_fidelity_rho": p10_b_fid["rebuilt_vs_crystal_spearman_rho"],
            "F4c_blind10_sphere_fidelity_rho": p10_b_fid["sphere_vs_crystal_spearman_rho"],
            "F4c_blind10_crystal_rho": p10_b_cr["pooled_spearman_rho"],
            "F4c_blind10_crystal_partial": p10_b_cr["pooled_partial_spearman_ctrl_size"],
            "F4c_blind10_rebuilt_rho": p10_b_rb["pooled_spearman_rho"],
            "F4c_blind10_sphere_rho": p10_b_sp["pooled_spearman_rho"],
            "F4c_blind10_a3_crystal_rho": p10_b_a3["pooled_spearman_rho"],
            "F4c_blind10_perm_p": p10_b_sh["empirical_perm_p_one_sided"],
            "F4c_blind10_min_pdb_rho": min(v for v in p10_b_by if v is not None) if any(v is not None for v in p10_b_by) else None,
        },
    }


def run_study(out_dir: Path, allow_dirty: bool = False, max_workers: int = 8) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    ginfo = git_info()
    if ginfo["dirty"] and not allow_dirty:
        raise RuntimeError("Refusing confirmatory run on dirty Git working tree (use --allow-dirty for scratch tests).")

    assert lp96.c99_source_sha256() == LP96_C99_PIN, "LP096 C99 source SHA mismatch"
    for rel, expected in UPSTREAM_PINS.items():
        got = sha256_file(REPO_ROOT / rel)
        if got != expected:
            raise RuntimeError(f"Upstream pin mismatch for {rel}: expected {expected}, got {got}")

    manifest_files = [
        "Tools/SmoothDielectricAllAtomBridge.lean",
        "Tools/smooth_dielectric_allatom.py",
        "Tools/check_smooth_dielectric_allatom.py",
        "Tools/test_smooth_dielectric_allatom.py",
        "Tools/dielectric_burial_bridge.py",
        "Tools/oil_water_transfer.py",
        "Tools/hydration_zero_point.py",
        "Tools/amino_chemistry.py",
        "Tools/amino_geometries.py",
        "Tools/backbone_model.cpp",
        "Tools/bend_model.py",
        "Tools/capacity_model.cpp",
        "Tools/centered_contact.py",
        "Tools/contact_panel.py",
        "Tools/directional_model.cpp",
        "Tools/fit_angles.py",
        "Tools/fit_model.py",
        "Tools/funnel_model.py",
        "Tools/funnel_relax.cpp",
        "Tools/hydration_calibrate.py",
        "Tools/hydration_model.cpp",
        "Tools/pocket_contacts.py",
        "Tools/side_rotor.py",
        "Tools/tip_archive.py",
        "Tools/tip_coarse.py",
        "docs/audits/smooth-dielectric-allatom-bridge/protocol.md",
        "docs/audits/smooth-dielectric-allatom-bridge/axioms.txt",
        *sorted(UPSTREAM_PINS.keys()),
    ]
    manifest = {rel: sha256_file(REPO_ROOT / rel) for rel in sorted(set(manifest_files))}
    bundle_sha = sha256_bytes(encode_json(manifest))
    source_obj = {
        "schema": "rung31_stageA6_source_v1_0",
        "git": ginfo,
        "lp96_c99_sha256": lp96.c99_source_sha256(),
        "manifest": manifest,
        "pre_run_bundle_sha256": bundle_sha,
    }

    b1_stagea = json.loads((STAGEA_DOC / "block1_atoms.json").read_text(encoding="utf-8"))
    b2_stagea = json.loads((STAGEA_DOC / "block2_water.json").read_text(encoding="utf-8"))
    b3_stagea = json.loads((STAGEA_DOC / "block3_peptide.json").read_text(encoding="utf-8"))
    b4_stagea = json.loads((STAGEA_DOC / "block4_amino_acids.json").read_text(encoding="utf-8"))
    b2_stagea2 = json.loads((STAGEA2_DOC / "block2_whole_shell_aa.json").read_text(encoding="utf-8"))
    b1_stagea3 = json.loads((STAGEA3_DOC / "block1_water_rspt.json").read_text(encoding="utf-8"))
    b2_stagea3 = json.loads((STAGEA3_DOC / "block2_hydration_zero_point.json").read_text(encoding="utf-8"))
    b1_stagea4 = json.loads((STAGEA4_DOC / "block1_oil_eos.json").read_text(encoding="utf-8"))
    b2_stagea4 = json.loads((STAGEA4_DOC / "block2_oil_water_aa.json").read_text(encoding="utf-8"))
    b2_stagea5 = json.loads((STAGEA5_DOC / "block2_iefpcm_aa.json").read_text(encoding="utf-8"))

    with tempfile.TemporaryDirectory(prefix="stagea6_lp96_") as td:
        so_path, _ = lp96.compile_c99_kernel(Path(td))
        lib = lp96.get_c99_lib(so_path)
        bse = lp96.load_bse_bases(BSE_PATH)

        print("[stageA6] Starting Block 1 (SES spheres, 2-solvent QM-SCRF, curved CLR)...", file=sys.stderr, flush=True)
        b1 = compute_block1_ses_scrf_solvents(lib, bse, b1_stagea, b2_stagea, b1_stagea3, b1_stagea4)
        print("[stageA6] Block 1 done. Starting Block 2 (24 species SES + QM-SCRF)...", file=sys.stderr, flush=True)
        b2 = compute_block2_ses_qm_scrf(
            so_path, b1_stagea, b3_stagea, b4_stagea, b1_stagea3, b1_stagea4, b2_stagea4, b2_stagea5,
            max_workers=max_workers,
        )
    print("[stageA6] Block 2 done. Starting Block 3 (all-atom Phase 5 + 23 PDB panels)...", file=sys.stderr, flush=True)
    b3 = compute_block3_allatom_transfer_and_blind10(
        b1_stagea, b4_stagea, b2_stagea2, b2_stagea3, b2_stagea4, b2_stagea5, b2,
        max_workers=max_workers,
    )
    print("[stageA6] Block 3 done. Writing sealed JSON + SHA-256 outputs...", file=sys.stderr, flush=True)
    gates = evaluate_gates(b1, b2, b3)
    summary = {
        "schema": "rung31_stageA6_summary_v1_0",
        "pre_run_bundle_sha256": bundle_sha,
        "gates": gates,
    }

    write_sealed_json(out_dir, "source.json", source_obj)
    write_sealed_json(out_dir, "block1_ses_scrf_solvents.json", b1)
    write_sealed_json(out_dir, "block2_ses_qm_scrf.json", b2)
    write_sealed_json(out_dir, "block3_allatom_transfer.json", b3)
    write_sealed_json(out_dir, "summary.json", summary)
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description="Rung 31 Stage A.6 Smooth Connolly-Richards SES QM-SCRF & All-Atom Bridge")
    ap.add_argument("--out-dir", type=Path, default=OUT_DOC_DEFAULT)
    ap.add_argument("--allow-dirty", action="store_true")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 4))
    args = ap.parse_args()
    summ = run_study(args.out_dir, allow_dirty=args.allow_dirty, max_workers=args.workers)
    print(json.dumps(summ, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

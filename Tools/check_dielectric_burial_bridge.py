"""100% standalone independent verifier for Rung 31 Stage A.5
(Zero-Parameter Symmetrized IEF-PCM Dielectric, Peptide-Context Proline & All-Atom Core Burial).

Zero imports from Tools/dielectric_burial_bridge.py, Tools/oil_water_transfer.py,
Tools/hydration_zero_point.py, Tools/amino_chemistry.py, or Tools/tip_coarse.py.
Independently recomputes and asserts (< 1e-11) every downstream scientific quantity while
explicitly distinguishing deterministic pinned-kernel receipts (LP096 C99 SCF/gradient
outputs for Ac-Pyr and Phase 5 hydration_model.cpp breathing base/open/closed energies):
  1. All 5 output JSON SHA-256 sidecars, all 29 immutable upstream pins, embedded LP096 C99
     digest, all manifested files on disk, pre_run_bundle_sha256, and clean Git status.
  2. Block 1: all 6 analytical IEF-PCM sphere benchmarks (Born, Onsager, 60-term Kirkwood
     at eps_oil and eps_w with E(3)-equivariant single-sphere frame), 2-solvent IEF-PCM
     immiscibility (H2O, C6H12) across living & frozen arms, and curved CliffordCLR
     inequalities recomputed directly from numeric pinned energy rows (5 water + 5 oil).
  3. Block 2: all 24 molecules (22 Stage A + sealed NMA + Ac-Pyr) across living & frozen
     arms (exact Minkowski V/A/H/chi/closure, RSPT/SPT cavity, 2048-ray TT-vdW, 194-pt
     symmetrized IEF-PCM in both water & oil, full E(3) + per-leg & net 386-pt mesh
     refinement on all 24 living molecules), exact Stage A.3/A.4 nonpolar regression anchors
     (< 1e-11), peptide-context PRO + amine/amide ablations, RW1988 metrics & sign flags,
     4-ion separations, and Ac-Pyr QM receipts (gradient max recomputed from grad_631Gdp_au,
     SCF residual < 1e-9, charge neutrality, and optimized covalent bond-graph sanity).
  4. Block 3A: living & frozen native+decoy SASAs (147 x 2), full independent recomputation
     of ALL 75 x 2 x 3 breathing areas directly from perturbed backbones (bb0/bb_o/bb_c) +
     group/energy-diff checks from e_base/e_open/e_close, all 14 named arms, Stage A / A.2 /
     A.3 anchors (< 1e-11), and BOTH 200-seed regenerated shuffle nulls.
  5. Block 3B: independent all-heavy PDB parsing of ALL 13 structures with exact count
     assertions (3-PDB = 54 non-GLY, blind 10-PDB = 698 non-GLY), independent recomputation
     of all 752 all-atom self-referenced burials AND all 752 single-sphere CB burials, exact
     Stage A.4 3-PDB single-sphere h_A4 regression anchor (< 1e-11), all 7 scales (pooled,
     partial, per-PDB), and ALL 7 x 200 regenerated AA-weight shuffles on both panels/modes.
  6. Independent Gate E1-E4 evaluation strictly from checker-computed quantities.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import itertools
import json
import math
import sys
from pathlib import Path
from statistics import fmean
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.spatial import ConvexHull
from scipy.special import erf
from scipy.stats import rankdata, spearmanr

REPO_ROOT = Path(__file__).resolve().parent.parent
BOHR_TO_ANG = 0.529177210903
HA_TO_KCAL = 627.5094740631
C6_AU_TO_KCAL_A6 = HA_TO_KCAL * (BOHR_TO_ANG ** 6)
COULOMB_KCAL_ANG = HA_TO_KCAL * BOHR_TO_ANG
KCAL_A2_TO_MN_M = 694.77
AA_ORDER_20 = [
    "ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS", "LEU",
    "MET", "ASN", "PRO", "GLN", "ARG", "SER", "THR", "VAL", "TRP", "TYR",
]
AA_TO_CODE = {aa: idx for idx, aa in enumerate(AA_ORDER_20)}
SHUFFLE_SEEDS = list(range(3201, 3401))
PANEL_3_PIDS = ("1le1", "1l2y", "1fsd")
PANEL_10_PIDS = ("1bta", "1enh", "1mjc", "1r69", "1ris", "1shg", "1tit", "1ubq", "2abd", "2ci2")
LP96_C99_PIN = "efe7cba95bc70d6ef77d1b8989750fcb6140a18e65ac8b53536bee196198b8dc"

RW1988_NEUTRAL14_KCAL: Dict[str, float] = {
    "ALA": 1.81, "VAL": 4.04, "LEU": 4.92, "ILE": 4.92,
    "PHE": 2.98, "MET": 2.35, "TRP": 2.33, "CYS": 1.28,
    "TYR": -0.14,
    "THR": -2.57, "SER": -3.40, "HIS": -4.66, "GLN": -5.54, "ASN": -6.64,
}
HYDROPHOBIC8_RW = ("ALA", "VAL", "LEU", "ILE", "PHE", "MET", "CYS", "TRP")
HYDROPHILIC5_RW = ("THR", "SER", "HIS", "GLN", "ASN")
IONIC_4 = ("ASP", "GLU", "LYS", "ARG")
ALKANES_4 = ("ALA", "VAL", "LEU", "ILE")

UPSTREAM_PINS: Dict[str, str] = {
    "experiments/lattice_physics/exp_lp096_living_covalent_bonding_and_cgc.py":
        "415a1b2edd8177bc55fdf979d42cb65455288d687e439284be8538b9b5fd9c17",
    "experiments/lattice_physics/data/bse_pople_bio_v1.json":
        "2ca943393cefaba1fc21f3f7fc86932803439448539f6ae7876340a6c41408f4",
    "docs/audits/amino-chemistry/block1_atoms.json":
        "7e77e6165660ba1600f8510f43f29b8e934f3f8d2b06680e23d10e4941daa9e6",
    "docs/audits/amino-chemistry/block2_water.json":
        "ca36e5cab71157f61d5d9cf2a99e5a86fc4ccd47bb6d0de3c889c8476241c74f",
    "docs/audits/amino-chemistry/block3_peptide.json":
        "c24ff9d58d83c14390170ceacc4e50d9d49572afa56dd8f4c1918f3b057ca70e",
    "docs/audits/amino-chemistry/block4_amino_acids.json":
        "c7624da22fd827a7a47f52dafa3145eea4027ea8995fc66332fe17e82a22c223",
    "docs/audits/amino-chemistry/source.json":
        "f195e7b3cbb6be573a77e5dca25acf17baebddcbc214a540726882dbfafdaef9",
    "docs/audits/whole-shell-hydration/block2_whole_shell_aa.json":
        "b3748321f2c09e9ef43fde4f85f1630256cb8c511e41df2d887391014da91103",
    "docs/audits/hydration-zero-point/block1_water_rspt.json":
        "283d7cbed7415f4517caec446c7dc148b8dfab12f93065c374810614a6681c92",
    "docs/audits/hydration-zero-point/block2_hydration_zero_point.json":
        "fc4bc7ff733501cdabdf3e9811987f94c90ccdf9c1c84bd22efe91d53b24f89e",
    "docs/audits/oil-water-transfer/block1_oil_eos.json":
        "1f225958a0beaca5532ebdd66d5e1eb11451547124b79bbaf3502a66ffd2f486",
    "docs/audits/oil-water-transfer/block2_oil_water_aa.json":
        "706ea4aa4dec5b96094106eee320d1024298a63b3b3f1f0cb14876418fd09ab7",
    "docs/audits/hydration-shell/inputs.json.gz":
        "6414b94d124a0ced35d89e5d8462085616ce7e636346044e8aa35e522bb3bf08",
    "docs/audits/hydration-shell/labels.json.gz":
        "4ef3dac545f43028c4786f63e62a6db78e5d56e0fbc630488d013d77f8895c61",
    "docs/audits/hydration-shell/graded.json.gz":
        "1c1ce2a155d5689a5754596e4b3e71887baef4bdc5ad5fd9924d60b4f486e162",
    "docs/audits/hydration-shell/native_trajectories.json.gz":
        "57b3efb264129eabbc70a4450660b98a223a086b3c0d7d404555ebfeba4af1a1",
    "experiments/lattice_physics/data/pdb_rung30_v1/pdb_00001le1.pdb.gz":
        "0ccbb4ba35fcb21cfcd072ef70ba660cb4c2161f7b2d33721cd6de06a8cb7686",
    "experiments/lattice_physics/data/pdb_rung30_v1/pdb_00001l2y.pdb.gz":
        "7659989e3e743ef49db866b95b2178033997a065d5657d0e8f848e93ca583308",
    "experiments/lattice_physics/data/pdb_rung30_v1/pdb_00001fsd.pdb.gz":
        "cb7f4031dad807f7d0276fcb5dbedee4cb93ec7b9ff9b2db410ab4b33a62fdb5",
    "experiments/lattice_physics/data/pdb_stageA5_globular_v1/pdb_00001bta.pdb.gz":
        "7e74503c9c2787f0c9b1a5a32de1b6c8418804f9c73df1e6cbc63ce2bfab1f11",
    "experiments/lattice_physics/data/pdb_stageA5_globular_v1/pdb_00001enh.pdb.gz":
        "14dfb3a25a70ee83e4d03abc3f011e5c44775865bc554f67b98378e58360d9d6",
    "experiments/lattice_physics/data/pdb_stageA5_globular_v1/pdb_00001mjc.pdb.gz":
        "44e3b85215e98ef340654a62f9ec40ccaa04ce7950290099188494a80d92503f",
    "experiments/lattice_physics/data/pdb_stageA5_globular_v1/pdb_00001r69.pdb.gz":
        "99a6849c9f5f9a8d59799496a539d2d03ef4729721b8d6fc33d96b76922fdab1",
    "experiments/lattice_physics/data/pdb_stageA5_globular_v1/pdb_00001ris.pdb.gz":
        "d3d32e651ceed8335ed1e394b6b06d7ee3be2a08dcd5bc013910fee4c20b8dfd",
    "experiments/lattice_physics/data/pdb_stageA5_globular_v1/pdb_00001shg.pdb.gz":
        "45e2962288e4e0e114162a07adb238e2370f2991fa5ebeee3fe799a617dc6636",
    "experiments/lattice_physics/data/pdb_stageA5_globular_v1/pdb_00001tit.pdb.gz":
        "21123bae8c0d663aa8892085a99652ad7ed1d875879a724736875e237d9bc353",
    "experiments/lattice_physics/data/pdb_stageA5_globular_v1/pdb_00001ubq.pdb.gz":
        "7237647385310e80f89d8291a04eba7c5db91d799503220314a16fbe7e9151c9",
    "experiments/lattice_physics/data/pdb_stageA5_globular_v1/pdb_00002abd.pdb.gz":
        "f7af3b1b266a4e1a3a3b36951e5d0ef9d0b05852afbc543955fc220986567961",
    "experiments/lattice_physics/data/pdb_stageA5_globular_v1/pdb_00002ci2.pdb.gz":
        "95a4ee315c1405a600c6773377956e80d3fbc0b6fe9c109cb434ea51b1553e17",
}


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(p: Path) -> str:
    return sha256_bytes(p.read_bytes())


def _fib(n_pts: int) -> np.ndarray:
    nh = n_pts // 2
    i = np.arange(nh, dtype=np.float64)
    phi = math.pi * (3.0 - math.sqrt(5.0))
    y = (i + 0.5) / nh
    r = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    th = phi * i
    return np.concatenate([
        np.stack([np.cos(th) * r, y, np.sin(th) * r], axis=1),
        np.stack([np.cos(th) * r, -y, np.sin(th) * r], axis=1),
    ], axis=0)


def _gl(n_th: int, n_ph: int) -> Tuple[np.ndarray, np.ndarray]:
    ct, wt = np.polynomial.legendre.leggauss(n_th)
    st = np.sqrt(np.maximum(0.0, 1.0 - ct * ct))
    phis = (2.0 * math.pi / n_ph) * np.arange(n_ph, dtype=np.float64)
    d, w = [], []
    for c_i, s_i, w_i in zip(ct, st, wt):
        wc = 0.5 * float(w_i) / n_ph
        for ph in phis:
            d.append([s_i * math.cos(ph), s_i * math.sin(ph), c_i])
            w.append(wc)
    return np.asarray(d, np.float64), np.asarray(w, np.float64)


FIB_194, FIB_386 = _fib(194), _fib(386)
GL_192_D, GL_192_W = _gl(16, 12)
GL_384_D, GL_384_W = _gl(24, 16)
RAYS_2048 = _fib(2048)
GL_D_2048, GL_W_2048 = _gl(64, 32)


def _f6(x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x > 50.0:
        return 1.0
    ex = math.exp(-x)
    p6 = 1.0 + x * (1.0 + x * (0.5 + x * (1.0 / 6.0 + x * (1.0 / 24.0 + x * (1.0 / 120.0 + x / 720.0)))))
    return max(0.0, 1.0 - ex * p6)


def w6_tail(b: float, r: float) -> float:
    x = b * r
    if x > 50.0:
        return 1.0 / (3.0 * r * r * r)
    ex = math.exp(-x)
    return _f6(x) / (3.0 * r * r * r) + (b ** 3) * ex * (x ** 3 + 3.0 * x * x + 6.0 * x + 6.0) / 2160.0


def e2_tail(b: float, r: float) -> float:
    x = b * r
    if x > 700.0:
        return 0.0
    return math.exp(-x) * (x * x + 2.0 * x + 2.0) / (b ** 3)


def intrinsic_frame(xyz: np.ndarray, idx: int) -> Tuple[np.ndarray, bool]:
    n = len(xyz)
    o = xyz[idx]
    e3 = None
    for j in range(n):
        if j == idx:
            continue
        v = xyz[j] - o
        nv = float(np.linalg.norm(v))
        if nv > 1e-8:
            e3 = v / nv
            break
    if e3 is None:
        return np.eye(3, dtype=np.float64), True
    e1 = None
    for j in range(n):
        if j == idx:
            continue
        v = xyz[j] - o
        p = v - float(np.dot(v, e3)) * e3
        np_ = float(np.linalg.norm(p))
        if np_ > 1e-6:
            e1 = p / np_
            break
    if e1 is None:
        ref = np.array([1.0, 0.0, 0.0]) if abs(e3[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        e1 = np.cross(e3, ref)
        e1 /= np.linalg.norm(e1)
        return np.column_stack([e1, np.cross(e3, e1), e3]), True
    return np.column_stack([e1, np.cross(e3, e1), e3]), False


def _single_sphere_frame_indep(c0: np.ndarray, chg_xyz: np.ndarray) -> Tuple[np.ndarray, bool]:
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
    Q, _ = intrinsic_frame(np.vstack([c0[None, :], chg_xyz[nz]]), 0)
    return Q, False


def solve_iefpcm_indep(
    cav_xyz: np.ndarray, cav_radii: np.ndarray, chg_xyz: np.ndarray, charges: np.ndarray, eps: float, n_pts: int = 194,
) -> Dict[str, Any]:
    C = np.asarray(cav_xyz, dtype=np.float64)
    R = np.asarray(cav_radii, dtype=np.float64)
    Xq = np.asarray(chg_xyz, dtype=np.float64)
    q = np.asarray(charges, dtype=np.float64)
    if n_pts == 194:
        fp, fw, gp, gw = FIB_194, np.full(194, 1.0 / 194.0), GL_192_D, GL_192_W
    elif n_pts == 386:
        fp, fw, gp, gw = FIB_386, np.full(386, 1.0 / 386.0), GL_384_D, GL_384_W
    else:
        raise ValueError(f"Unsupported n_pts={n_pts}")
    n = len(R)
    Sp, Sn, Sw = [], [], []
    for i in range(n):
        Ri = float(R[i])
        ci = C[i]
        if n == 1:
            Q, is_col = _single_sphere_frame_indep(ci, Xq)
        else:
            Q, is_col = intrinsic_frame(C, i)
        bd, bw = (gp, gw) if is_col else (fp, fw)
        nrm = bd @ Q.T
        cand = ci[None, :] + Ri * nrm
        keep = np.ones(len(bd), dtype=bool)
        for j in range(n):
            if j == i:
                continue
            d2 = np.sum((cand - C[j][None, :]) ** 2, axis=1)
            keep &= d2 > (float(R[j]) ** 2) * (1.0 + 1e-12)
        if not np.any(keep):
            continue
        Sp.append(cand[keep])
        Sn.append(nrm[keep])
        Sw.append((4.0 * math.pi * Ri * Ri) * bw[keep])
    P = np.vstack(Sp)
    N = np.vstack(Sn)
    W = np.concatenate(Sw)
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
    Sih = (vs * (es ** -0.5)[None, :]) @ vs.T
    Sh = (vs * (es ** 0.5)[None, :]) @ vs.T
    K = Sih @ D @ Sh
    Ks = 0.5 * (K + K.T)
    mu, V = np.linalg.eigh(Ks)
    lam = (eps + 1.0) / (2.0 * (eps - 1.0))
    rm = (0.5 + np.clip(mu, -0.5, 0.5)) / (lam + np.clip(mu, -0.5, 0.5))
    dsc = np.sqrt(np.sum((P[:, None, :] - Xq[None, :, :]) ** 2, axis=-1))
    Phi = (1.0 / dsc) @ q
    proj = V.T @ (Sih @ Phi)
    G = -0.5 * COULOMB_KCAL_ANG * float(np.sum(rm * proj * proj))
    return {
        "dG_elec_kcal": G, "n_tesserae": int(len(W)),
        "min_eig_S": float(es[0]), "mu_min_raw": float(mu[0]), "mu_max_raw": float(mu[-1]),
    }


def _stereo_arc(a: float, b: float, rho: float, sa: float, t1: float, t2: float) -> Tuple[float, float]:
    dt = t2 - t1
    if dt <= 1e-15:
        return 0.0, 0.0
    c = math.hypot(a, b)
    A = 1.0 + c * c + rho * rho
    B = 2.0 * c * rho
    disc = math.sqrt(max((1.0 + (c - rho) ** 2) * (1.0 + (c + rho) ** 2), 1e-30))
    coef = (rho * rho - c * c - 1.0) / disc
    if dt >= 2.0 * math.pi - 1e-13:
        return 2.0 * math.pi * (1.0 + coef), 2.0 * math.pi * sa
    if c < 1e-14:
        return dt * (1.0 + coef), dt * sa
    phi0 = math.atan2(b, a)
    k = math.sqrt((A - B) / (A + B))

    def _F(s: float) -> float:
        turns = math.floor((s + math.pi) / (2.0 * math.pi))
        hw = 0.5 * (s - turns * 2.0 * math.pi)
        return 2.0 * (math.atan2(k * math.sin(hw), math.cos(hw)) + turns * math.pi)

    dF = _F(t2 - phi0) - _F(t1 - phi0)
    return dt + coef * dF, sa * dF


def _power_center(pts: np.ndarray, r2: np.ndarray) -> Tuple[Optional[np.ndarray], float]:
    if len(pts) == 1:
        return pts[0].copy(), -float(r2[0])
    p0 = pts[0]
    D = pts[1:] - p0[None, :]
    G = 2.0 * (D @ D.T)
    rhs = np.sum(D * D, axis=1) - r2[1:] + r2[0]
    try:
        alpha = np.linalg.solve(G, rhs)
    except np.linalg.LinAlgError:
        return None, float("inf")
    p = p0 + D.T @ alpha
    return p, float(np.sum((p - p0) ** 2) - r2[0])


def exact_euler(C: np.ndarray, R: np.ndarray) -> int:
    C = np.asarray(C, dtype=np.float64)
    R = np.asarray(R, dtype=np.float64)
    n = len(R)
    if n == 0:
        return 0
    keep = []
    for i in range(n):
        cov = False
        for j in range(n):
            if i == j:
                continue
            d = float(np.linalg.norm(C[i] - C[j]))
            if d + R[i] < R[j] + 1e-12:
                if d < 1e-12 and abs(R[i] - R[j]) < 1e-12 and i < j:
                    continue
                cov = True
                break
        if not cov:
            keep.append(i)
    C, R = C[keep], R[keep]
    n = len(R)
    if n == 1:
        return 1
    mu = C.mean(axis=0)
    X = C - mu[None, :]
    _, s, vt = np.linalg.svd(X, full_matrices=False)
    dim = int(np.sum(s > 1e-9))
    if dim == 0:
        return 1
    P = X @ vt[:dim].T
    R2 = R * R
    if dim == 1:
        ivs = sorted((float(P[i, 0] - R[i]), float(P[i, 0] + R[i])) for i in range(n))
        mg = [list(ivs[0])]
        for lo, hi in ivs[1:]:
            if lo <= mg[-1][1] + 1e-12:
                mg[-1][1] = max(mg[-1][1], hi)
            else:
                mg.append([lo, hi])
        return len(mg)
    z = np.sum(P * P, axis=1) - R2
    sp2 = max(1.0, float(np.max(np.sum(P * P, axis=1))))
    ap = np.zeros(dim + 1, dtype=np.float64)
    ap[-1] = float(np.max(z)) + 10.0 * sp2
    hull = ConvexHull(np.vstack([np.column_stack([P, z]), ap[None, :]]), qhull_options="Qt")
    ts = [tuple(sorted(int(v) for v in smp)) for smp, eq in zip(hull.simplices, hull.equations) if (n not in smp) and (eq[-2] < -1e-12)]
    sbk = [set() for _ in range(dim + 1)]
    for t in ts:
        for k in range(dim + 1):
            for sub in itertools.combinations(t, k + 1):
                sbk[k].add(sub)
    abk = [set() for _ in range(dim + 1)]
    for k in range(dim, -1, -1):
        if k < dim:
            for sup in abk[k + 1]:
                for sub in itertools.combinations(sup, k + 1):
                    abk[k].add(sub)
        for sig in sbk[k]:
            if sig in abk[k]:
                continue
            ix = list(sig)
            pc, w = _power_center(P[ix], R2[ix])
            if pc is None or w > 1e-11:
                continue
            pwa = np.sum((P - pc[None, :]) ** 2, axis=1) - R2
            msk = np.ones(n, dtype=bool)
            msk[ix] = False
            if np.any(pwa[msk] < w - 1e-9):
                continue
            abk[k].add(sig)
    return int(sum(((-1) ** k) * len(abk[k]) for k in range(dim + 1)))


def exact_minkowski_V_A_H(C: np.ndarray, R: np.ndarray) -> Tuple[float, float, float, int, float]:
    C = np.asarray(C, dtype=np.float64)
    R = np.asarray(R, dtype=np.float64)
    chi = exact_euler(C, R)
    keep = [i for i in range(len(R)) if not any(float(np.linalg.norm(C[i] - C[j])) < 1e-12 and abs(float(R[i] - R[j])) < 1e-12 for j in range(i))]
    C, R = C[keep], R[keep]
    n = len(R)
    dm = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1))
    V_tot = A_tot = H_sph = H_seam = 0.0
    cl_vec = np.zeros(3, dtype=np.float64)
    TWO_PI = 2.0 * math.pi

    def inv_st(x, y, ex, ey, npole):
        r2 = x * x + y * y
        invd = 1.0 / (1.0 + r2)
        return (2.0 * x * invd) * ex + (2.0 * y * invd) * ey + ((r2 - 1.0) * invd) * npole

    def stokes_arc(ej, ca, sa, ac_v, bc_v, rc_v, t1, t2, dl, ex, ey, npole):
        if sa < 1e-14 or dl < 1e-15:
            return np.zeros(3)
        dphi = dl / sa
        if abs(dphi - TWO_PI) < 1e-12:
            return -math.pi * (sa * sa) * ej
        ref = np.array([1.0, 0.0, 0.0]) if abs(float(ej[0])) < 0.8 else np.array([0.0, 1.0, 0.0])
        ea = np.cross(ej, ref)
        ea /= np.linalg.norm(ea)
        eb = np.cross(ej, ea)
        u1 = inv_st(ac_v + rc_v * math.cos(t1), bc_v + rc_v * math.sin(t1), ex, ey, npole)
        tm = 0.5 * (t1 + t2)
        xm, ym = ac_v + rc_v * math.cos(tm), bc_v + rc_v * math.sin(tm)
        um = inv_st(xm, ym, ex, ey, npole)
        dxm, dym = -rc_v * math.sin(tm), rc_v * math.cos(tm)
        r2 = xm * xm + ym * ym
        invd = 1.0 / (1.0 + r2)
        dr2 = 2.0 * (xm * dxm + ym * dym)
        dudt = ((2.0 * dxm * invd - 2.0 * xm * dr2 * invd * invd) * ex
                + (2.0 * dym * invd - 2.0 * ym * dr2 * invd * invd) * ey
                + (2.0 * dr2 * invd * invd) * npole)
        u2 = inv_st(ac_v + rc_v * math.cos(t2), bc_v + rc_v * math.sin(t2), ex, ey, npole)
        u_s = u1 if float(np.dot(np.cross(um, dudt), ej)) < 0.0 else u2
        phi1 = math.atan2(float(np.dot(u_s, eb)), float(np.dot(u_s, ea)))
        phi2 = phi1 - dphi
        i2 = 0.5 * (sa * sa * phi2 * ej - sa * ca * (math.sin(phi2) * ea - math.cos(phi2) * eb))
        i1 = 0.5 * (sa * sa * phi1 * ej - sa * ca * (math.sin(phi1) * ea - math.cos(phi1) * eb))
        return i2 - i1

    for i in range(n):
        Ri = float(R[i])
        ci = C[i]
        nbr = np.flatnonzero((dm[i] < (Ri + R)) & (np.arange(n) != i))
        if len(nbr) == 0:
            om = 4.0 * math.pi
            A_tot += Ri * Ri * om
            H_sph += Ri * om
            V_tot += (Ri ** 3) * om / 3.0
            continue
        cn, rn = C[nbr], R[nbr]
        dv = cn - ci[None, :]
        d = np.sqrt(np.sum(dv * dv, axis=1))
        if np.any(d + Ri <= rn + 1e-12):
            continue
        keep_n = (d > 1e-12) & (d < Ri + rn - 1e-12) & (d + rn > Ri + 1e-12)
        if not np.any(keep_n):
            om = 4.0 * math.pi
            A_tot += Ri * Ri * om
            H_sph += Ri * om
            V_tot += (Ri ** 3) * om / 3.0
            continue
        dv, d, rn = dv[keep_n], d[keep_n], rn[keep_n]
        U = dv / d[:, None]
        CA = np.clip((Ri * Ri + d * d - rn * rn) / (2.0 * Ri * d), -1.0, 1.0)
        uniq = []
        for idx in range(len(CA)):
            if not any(float(np.dot(U[idx], U[u])) > 1.0 - 1e-12 and abs(float(CA[idx] - CA[u])) < 1e-11 for u in uniq):
                uniq.append(idx)
        U, CA, d, rn = U[uniq], CA[uniq], d[uniq], rn[uniq]
        SA = np.sqrt(np.maximum(0.0, 1.0 - CA * CA))
        m = len(CA)
        if m == 1:
            om = 2.0 * math.pi * (1.0 + float(CA[0]))
            mi = -math.pi * (float(SA[0]) ** 2) * U[0]
            A_tot += Ri * Ri * om
            H_sph += Ri * om
            V_tot += ((Ri ** 3) * om + (Ri ** 2) * float(np.dot(ci, mi))) / 3.0
            cl_vec += (Ri ** 2) * mi
            beta = math.acos(max(-1.0, min(1.0, (Ri * Ri + float(rn[0]) ** 2 - float(d[0]) ** 2) / (2.0 * Ri * float(rn[0])))))
            H_seam -= 0.25 * beta * (2.0 * math.pi * Ri * float(SA[0]))
            continue
        bg = -1.0
        Np = U[0].copy()
        for qi in range(m):
            gp = float(np.min(np.abs(U @ U[qi] - CA)))
            if gp > bg:
                bg, Np = gp, U[qi].copy()
        if bg < 5e-2:
            for qi in range(m):
                u0 = U[qi]
                rf = np.array([1.0, 0.0, 0.0]) if abs(u0[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
                e1 = np.cross(u0, rf); e1 /= np.linalg.norm(e1); e2 = np.cross(u0, e1)
                a0 = math.acos(float(CA[qi]))
                for st in range(1, 64):
                    ra = min(0.5 * a0, 0.05 * (st / 8.0)); ph = st * 2.399963229728653
                    cd = math.cos(ra) * u0 + math.sin(ra) * (math.cos(ph) * e1 + math.sin(ph) * e2); cd /= np.linalg.norm(cd)
                    if float(cd @ u0) <= float(CA[qi]) + 1e-5:
                        continue
                    gp = float(np.min(np.abs(U @ cd - CA)))
                    if gp > bg:
                        bg, Np = gp, cd
                    if bg > 0.15:
                        break
                if bg > 0.15:
                    break
            if bg < 5e-2:
                gd = math.pi * (3.0 - math.sqrt(5.0))
                for k in range(256):
                    z = 1.0 - 2.0 * (k + 0.5) / 256.0; rx = math.sqrt(max(0.0, 1.0 - z * z))
                    cd = np.array([rx * math.cos(gd * k), rx * math.sin(gd * k), z]); dt_c = U @ cd
                    if np.any(dt_c > CA + 1e-5):
                        gp = float(np.min(np.abs(dt_c - CA)))
                        if gp > bg:
                            bg, Np = gp, cd
        rf = np.array([1.0, 0.0, 0.0]) if abs(Np[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        ex = np.cross(Np, rf); ex /= np.linalg.norm(ex); ey = np.cross(Np, ex)
        ux, uy, uz = U @ ex, U @ ey, U @ Np
        Dj = CA - uz; a, b_c, rho, is_out = ux / Dj, uy / Dj, SA / np.abs(Dj), Dj < 0.0
        om = 0.0; mi = np.zeros(3)
        for j in range(m):
            aj, bj, rj, sj, cj = float(a[j]), float(b_c[j]), float(rho[j]), float(SA[j]), float(CA[j])
            blocked, fb = [], False
            for k in range(m):
                if k == j:
                    continue
                ak, bk, rk = float(a[k]), float(b_c[k]), float(rho[k])
                dist = math.hypot(ak - aj, bk - bj)
                if not is_out[k]:
                    if dist >= rj + rk - 1e-13: continue
                    if dist + rj <= rk + 1e-13: fb = True; break
                    if dist + rk <= rj + 1e-13: continue
                    g = math.acos(max(-1.0, min(1.0, (rj * rj + dist * dist - rk * rk) / (2.0 * rj * dist))))
                    p = math.atan2(bk - bj, ak - aj); lo, hi = p - g, p + g
                else:
                    if dist + rj <= rk - 1e-13: continue
                    if dist >= rj + rk - 1e-13 or dist + rk <= rj + 1e-13: fb = True; break
                    g = math.acos(max(-1.0, min(1.0, (rj * rj + dist * dist - rk * rk) / (2.0 * rj * dist))))
                    p = math.atan2(bk - bj, ak - aj); lo, hi = p + g, p - g + TWO_PI
                lm, sp = lo % TWO_PI, hi - lo
                if sp >= TWO_PI - 1e-13: fb = True; break
                if sp <= 1e-13: continue
                if lm + sp <= TWO_PI: blocked.append((lm, lm + sp))
                else: blocked.append((lm, TWO_PI)); blocked.append((0.0, lm + sp - TWO_PI))
            if fb: continue
            sgn = 1.0 if is_out[j] else -1.0
            beta = math.acos(max(-1.0, min(1.0, (Ri * Ri + float(rn[j]) ** 2 - float(d[j]) ** 2) / (2.0 * Ri * float(rn[j])))))
            if not blocked:
                da, dl = _stereo_arc(aj, bj, rj, sj, 0.0, TWO_PI)
                om += sgn * da; H_seam -= 0.25 * beta * Ri * dl
                mi += stokes_arc(U[j], cj, sj, aj, bj, rj, 0.0, TWO_PI, dl, ex, ey, Np)
                continue
            blocked.sort(); merged = [list(blocked[0])]
            for lo, hi in blocked[1:]:
                if lo <= merged[-1][1] + 1e-13: merged[-1][1] = max(merged[-1][1], hi)
                else: merged.append([lo, hi])
            cur = 0.0
            for lo, hi in merged:
                if lo > cur + 1e-13:
                    da, dl = _stereo_arc(aj, bj, rj, sj, cur, lo)
                    om += sgn * da; H_seam -= 0.25 * beta * Ri * dl
                    mi += stokes_arc(U[j], cj, sj, aj, bj, rj, cur, lo, dl, ex, ey, Np)
                cur = max(cur, hi)
            if cur < TWO_PI - 1e-13:
                da, dl = _stereo_arc(aj, bj, rj, sj, cur, TWO_PI)
                om += sgn * da; H_seam -= 0.25 * beta * Ri * dl
                mi += stokes_arc(U[j], cj, sj, aj, bj, rj, cur, TWO_PI, dl, ex, ey, Np)
        om = max(0.0, min(4.0 * math.pi, om))
        A_tot += Ri * Ri * om; H_sph += Ri * om
        V_tot += ((Ri ** 3) * om + (Ri ** 2) * float(np.dot(ci, mi))) / 3.0
        cl_vec += (Ri ** 2) * mi
    return V_tot, A_tot, H_sph + H_seam, chi, float(np.linalg.norm(cl_vec))


def ray_tt(xyz: np.ndarray, radii: np.ndarray, idx: int, b1: float, b2: float) -> Tuple[float, float, float, float]:
    n = len(radii); Ri = float(radii[idx])
    if n == 1:
        return 4 * math.pi * w6_tail(b1, Ri), 4 * math.pi * w6_tail(b2, Ri), 4 * math.pi * e2_tail(b1, Ri), 4 * math.pi * e2_tail(b2, Ri)
    Q, is_col = intrinsic_frame(xyz, idx)
    bd, wts = (GL_D_2048, GL_W_2048) if is_col else (RAYS_2048, np.full(2048, 1.0 / 2048.0))
    dirs = bd @ Q.T
    others = [j for j in range(n) if j != idx]
    rel = xyz[others] - xyz[idx][None, :]; r_o = radii[others]
    proj = dirs @ rel.T; rel_sq = np.sum(rel * rel, axis=1)[None, :]
    disc = proj * proj - (rel_sq - (r_o * r_o)[None, :])
    hit = disc > 0.0; sd = np.sqrt(np.maximum(0.0, disc))
    rlo = proj - sd; rhi = proj + sd
    valid = hit & (rhi > Ri + 1e-13)
    w1_0, w2_0, e1_0, e2_0 = w6_tail(b1, Ri), w6_tail(b2, Ri), e2_tail(b1, Ri), e2_tail(b2, Ri)
    s1 = s2 = r1 = r2 = 0.0
    for m in range(len(dirs)):
        wm = 4.0 * math.pi * float(wts[m]); ks = np.flatnonzero(valid[m])
        if len(ks) == 0:
            s1 += wm * w1_0; s2 += wm * w2_0; r1 += wm * e1_0; r2 += wm * e2_0; continue
        cur = Ri
        for lo, hi in sorted((max(Ri, float(rlo[m, k])), float(rhi[m, k])) for k in ks):
            if lo > cur + 1e-13:
                s1 += wm * (w6_tail(b1, cur) - w6_tail(b1, lo))
                s2 += wm * (w6_tail(b2, cur) - w6_tail(b2, lo))
                r1 += wm * (e2_tail(b1, cur) - e2_tail(b1, lo))
                r2 += wm * (e2_tail(b2, cur) - e2_tail(b2, lo))
            if hi > cur:
                cur = hi
        s1 += wm * w6_tail(b1, cur); s2 += wm * w6_tail(b2, cur)
        r1 += wm * e2_tail(b1, cur); r2 += wm * e2_tail(b2, cur)
    return s1, s2, r1, r2


def tip_coarse_cb(bb: np.ndarray) -> np.ndarray:
    bb = np.asarray(bb, dtype=np.float64)
    n_at, ca, carbon = bb[:, 0], bb[:, 1], bb[:, 2]
    _u = lambda v: v / np.sqrt(np.sum(v * v, axis=-1, keepdims=True))
    u = _u(n_at - ca); v = _u(carbon - ca); z = _u(np.cross(u, v))
    t = _u(v - u * np.sum(v * u, axis=-1, keepdims=True))
    op, of = math.radians(110.5), math.radians(-122.68)
    ray = _u(u * math.cos(op) + (t * math.cos(of) - z * math.sin(of)) * math.sin(op))
    ray[0] = _u(-0.57735026919 * _u(u[0] + v[0]) + 0.81649658093 * z[0])
    return ca + ray * 1.53


def exposed_solid_angle(ci: np.ndarray, Ri: float, cn: np.ndarray, rn: np.ndarray) -> float:
    """Exact driver-matched protein/all-atom stereographic exposed solid angle."""
    if len(rn) == 0:
        return 4.0 * math.pi
    dv = cn - ci[None, :]; d = np.sqrt(np.sum(dv * dv, axis=1))
    if np.any(d + Ri <= rn + 1e-12):
        return 0.0
    keep = (d > 1e-12) & (d < Ri + rn - 1e-12) & (d + rn > Ri + 1e-12)
    if not np.any(keep):
        return 4.0 * math.pi
    dv, d, rn = dv[keep], d[keep], rn[keep]; U = dv / d[:, None]
    CA = np.clip((Ri * Ri + d * d - rn * rn) / (2.0 * Ri * d), -1.0, 1.0)
    uniq = []
    for idx in range(len(CA)):
        if not any(float(np.dot(U[idx], U[u])) > 1.0 - 1e-12 and abs(float(CA[idx] - CA[u])) < 1e-11 for u in uniq):
            uniq.append(idx)
    U, CA = U[uniq], CA[uniq]; SA = np.sqrt(np.maximum(0.0, 1.0 - CA * CA)); m = len(CA)
    if m == 1:
        return 2.0 * math.pi * (1.0 + float(CA[0]))
    Np = U[0].copy(); bg = float(np.min(np.abs(U @ Np - CA)))
    if bg < 1e-2:
        u0 = U[0]; rf0 = np.array([1.0, 0.0, 0.0]) if abs(u0[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        e1 = np.cross(u0, rf0); e1 /= np.linalg.norm(e1); e2 = np.cross(u0, e1); a0 = math.acos(float(CA[0]))
        for st in range(1, 64):
            ra = min(0.5 * a0, 0.05 * (st / 8.0)); ph = st * 2.399963229728653
            cd = math.cos(ra) * u0 + math.sin(ra) * (math.cos(ph) * e1 + math.sin(ph) * e2); cd /= np.linalg.norm(cd)
            if float(cd @ u0) <= float(CA[0]) + 1e-5:
                continue
            gp = float(np.min(np.abs(U @ cd - CA)))
            if gp > bg:
                bg, Np = gp, cd
            if bg > 5e-2:
                break
        if bg < 1e-4:
            gd = math.pi * (3.0 - math.sqrt(5.0))
            for k in range(256):
                z = 1.0 - 2.0 * (k + 0.5) / 256.0; rx = math.sqrt(max(0.0, 1.0 - z * z))
                cd = np.array([rx * math.cos(gd * k), rx * math.sin(gd * k), z]); dt_c = U @ cd
                if np.any(dt_c > CA + 1e-5):
                    gp = float(np.min(np.abs(dt_c - CA)))
                    if gp > bg:
                        bg, Np = gp, cd
    rf = np.array([1.0, 0.0, 0.0]) if abs(Np[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
    ex = np.cross(Np, rf); ex /= np.linalg.norm(ex); ey = np.cross(Np, ex)
    ux, uy, uz = U @ ex, U @ ey, U @ Np; Dj = CA - uz
    a, bc, rho, iso = ux / Dj, uy / Dj, SA / np.abs(Dj), Dj < 0.0
    TP = 2.0 * math.pi; om = 0.0
    for j in range(m):
        aj, bj, rj, sj = float(a[j]), float(bc[j]), float(rho[j]), float(SA[j]); blk, fb = [], False
        for k in range(m):
            if k == j: continue
            ak, bk, rk = float(a[k]), float(bc[k]), float(rho[k]); dist = math.hypot(ak - aj, bk - bj)
            if not iso[k]:
                if dist >= rj + rk - 1e-13: continue
                if dist + rj <= rk + 1e-13: fb = True; break
                if dist + rk <= rj + 1e-13: continue
                g = math.acos(max(-1.0, min(1.0, (rj * rj + dist * dist - rk * rk) / (2.0 * rj * dist))))
                p = math.atan2(bk - bj, ak - aj); lo, hi = p - g, p + g
            else:
                if dist + rj <= rk - 1e-13: continue
                if dist >= rj + rk - 1e-13 or dist + rk <= rj + 1e-13: fb = True; break
                g = math.acos(max(-1.0, min(1.0, (rj * rj + dist * dist - rk * rk) / (2.0 * rj * dist))))
                p = math.atan2(bk - bj, ak - aj); lo, hi = p + g, p - g + TP
            lm, sp = lo % TP, hi - lo
            if sp >= TP - 1e-13: fb = True; break
            if sp <= 1e-13: continue
            if lm + sp <= TP: blk.append((lm, lm + sp))
            else: blk.append((lm, TP)); blk.append((0.0, lm + sp - TP))
        if fb: continue
        sgn = 1.0 if iso[j] else -1.0
        if not blk:
            om += sgn * _stereo_arc(aj, bj, rj, sj, 0.0, TP)[0]; continue
        blk.sort(); mg = [list(blk[0])]
        for lo, hi in blk[1:]:
            if lo <= mg[-1][1] + 1e-13: mg[-1][1] = max(mg[-1][1], hi)
            else: mg.append([lo, hi])
        cur = 0.0
        for lo, hi in mg:
            if lo > cur + 1e-13: om += sgn * _stereo_arc(aj, bj, rj, sj, cur, lo)[0]
            cur = max(cur, hi)
        if cur < TP - 1e-13: om += sgn * _stereo_arc(aj, bj, rj, sj, cur, TP)[0]
    return max(0.0, min(4.0 * math.pi, om))


def protein_sasa_by_aa_indep(aa_codes: np.ndarray, bb: np.ndarray, atom_arm: Dict[str, Any], sc_rad: np.ndarray) -> np.ndarray:
    n = len(aa_codes); cbs = tip_coarse_cb(bb)
    r_w = float(atom_arm["elements"]["8"]["R_vdW_ang"])
    r_bb = [float(atom_arm["elements"][z]["R_vdW_ang"]) for z in ("7", "6", "6", "8")]
    Cl, Rl, Kl, RIl = [], [], [], []
    for i in range(n):
        for j in range(4): Cl.append(bb[i, j]); Rl.append(r_bb[j] + r_w); Kl.append(j); RIl.append(i)
        if int(aa_codes[i]) != 5: Cl.append(cbs[i]); Rl.append(float(sc_rad[aa_codes[i]]) + r_w); Kl.append(4); RIl.append(i)
    C, R, K, RI = np.asarray(Cl), np.asarray(Rl), np.asarray(Kl), np.asarray(RIl)
    dm = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1))
    out = np.zeros(20, dtype=np.float64); m = len(C)
    for a in range(m):
        if K[a] != 4: continue
        nbrs = np.flatnonzero((dm[a] < (R[a] + R)) & (np.arange(m) != a))
        out[int(aa_codes[RI[a]])] += (float(R[a]) ** 2) * exposed_solid_angle(C[a], float(R[a]), C[nbrs], R[nbrs])
    return out


def parse_pdb_all_heavy_indep(fp: Path):
    chains: Dict[str, Dict[Tuple[int, str, str], Dict[str, Tuple[str, List[float]]]]] = {}
    with gzip.open(fp, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("ENDMDL"): break
            if not line.startswith("ATOM  "): continue
            if line[16].strip() not in ("", "A"): continue
            an = line[12:16].strip()
            el = line[76:78].strip().upper() or an[0].upper()
            if el == "H" or an.startswith("H") or (len(an) >= 2 and an[0].isdigit() and an[1] == "H") or an == "OXT": continue
            rn = line[17:20].strip(); ch = line[21].strip(); key = (int(line[22:26]), line[26].strip(), rn)
            chains.setdefault(ch, {}).setdefault(key, {}).setdefault(an, (el, [float(line[30:38]), float(line[38:46]), float(line[46:54])]))
    ch0 = "A" if "A" in chains else sorted(chains.keys())[0]
    rm = chains[ch0]; ks = sorted(rm.keys(), key=lambda k: (k[0], k[1]))
    aa_c = np.array([AA_TO_CODE[k[2]] for k in ks], np.int32)
    bb = np.array([[rm[k][a][1] for a in ("N", "CA", "C", "O")] for k in ks], float)
    sc = [[(rm[k][an][0], np.asarray(rm[k][an][1], float)) for an in sorted(rm[k]) if an not in ("N", "CA", "C", "O")] for k in ks]
    return ch0, aa_c, bb, sc


def all_atom_burial_indep(aa_codes: np.ndarray, bb: np.ndarray, sc_heavy, atom_arm: Dict[str, Any]):
    r_w = float(atom_arm["elements"]["8"]["R_vdW_ang"])
    re = {sym: float(atom_arm["elements"][z]["R_vdW_ang"]) + r_w for sym, z in (("N", "7"), ("C", "6"), ("O", "8"), ("S", "16"))}
    bbe = ("N", "C", "C", "O")
    Cl, Rl, RIl, ISc = [], [], [], []
    for i in range(len(aa_codes)):
        for j in range(4): Cl.append(bb[i, j]); Rl.append(re[bbe[j]]); RIl.append(i); ISc.append(False)
        for el, xyz in sc_heavy[i]: Cl.append(xyz); Rl.append(re[el]); RIl.append(i); ISc.append(True)
    C, R, RI, ISC = np.asarray(Cl), np.asarray(Rl), np.asarray(RIl), np.asarray(ISc)
    dm = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1)); m = len(C)
    by_r: Dict[int, List[int]] = {}
    for a in range(m): by_r.setdefault(int(RI[a]), []).append(a)
    rows = []
    for i in range(len(aa_codes)):
        code = int(aa_codes[i])
        if code == 5: continue
        ra = by_r[i]; sca = [a for a in ra if ISC[a]]
        af = aself = 0.0
        for a in sca:
            Ra = float(R[a])
            nf = np.flatnonzero((dm[a] < (Ra + R)) & (np.arange(m) != a))
            om_f = exposed_solid_angle(C[a], Ra, C[nf], R[nf])
            oo = np.array([b for b in ra if b != a], np.int32)
            ns = oo[dm[a, oo] < (Ra + R[oo])]
            om_s = exposed_solid_angle(C[a], Ra, C[ns], R[ns])
            af += Ra * Ra * om_f; aself += Ra * Ra * om_s
        rows.append((i, code, af, aself, 1.0 - af / aself))
    return rows


def _safe_spearman(x: np.ndarray, y: np.ndarray) -> Tuple[Optional[float], Optional[float]]:
    if float(np.std(x)) < 1e-15 or float(np.std(y)) < 1e-15:
        return None, None
    sr = spearmanr(x, y)
    return float(sr.statistic), float(sr.pvalue)


def _partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> Optional[float]:
    if float(np.std(x)) < 1e-15 or float(np.std(y)) < 1e-15:
        return None
    rx = rankdata(x).astype(float); ry = rankdata(y).astype(float); rz = rankdata(z).astype(float)
    rzc = rz - np.mean(rz); den = float(np.dot(rzc, rzc))
    if den < 1e-15: return float(np.corrcoef(rx, ry)[0, 1])
    rxr = (rx - np.mean(rx)) - (float(np.dot(rx - np.mean(rx), rzc)) / den) * rzc
    ryr = (ry - np.mean(ry)) - (float(np.dot(ry - np.mean(ry), rzc)) / den) * rzc
    nx, ny = float(np.linalg.norm(rxr)), float(np.linalg.norm(ryr))
    return None if (nx < 1e-15 or ny < 1e-15) else float(np.dot(rxr, ryr) / (nx * ny))


def _check_opt(a: Optional[float], b: Optional[float]) -> float:
    if a is None or b is None:
        assert a is None and b is None, f"Optional float mismatch: {a} vs {b}"
        return 0.0
    return abs(float(a) - float(b))


def _eval_mol_both_indep(
    elems: List[str], xyz: np.ndarray, q: np.ndarray,
    el: Dict[str, Any], w_fb: Dict[str, Any], o_fb: Dict[str, Any],
    a3_arm: Dict[str, Any], rho_tet: float, eos_o: Dict[str, Any], f_rel: float, r_c: float,
    n_pts: int = 194,
) -> Dict[str, Any]:
    rv = np.array([float(el[s]["R_vdW_ang"]) for s in elems], float)
    vv, av, hv, chiv, cl = exact_minkowski_V_A_H(xyz, rv)
    rw = float(a3_arm["R_w_vdW_ang"]); eps_w = float(a3_arm["eps_w_tet"])
    wcw = float(a3_arm["rspt_c0_kcal"]) * float(chiv) + float(a3_arm["rspt_c1_kcal_per_A"]) * hv + float(a3_arm["rspt_c2_gamma_CP_kcal_per_A2"]) * av
    rsas_w = rv + rw
    ddw = drw = 0.0
    for i, sym in enumerate(elems):
        po, ph = w_fb[f"{sym}-O"], w_fb[f"{sym}-H"]
        ido, idh, iro, irh = ray_tt(xyz, rsas_w, i, po["b_ang_inv"], ph["b_ang_inv"])
        ddw -= rho_tet * (po["C6_kcal_A6"] * ido + 2.0 * ph["C6_kcal_A6"] * idh)
        drw += rho_tet * (po["A_kcal"] * iro + 2.0 * ph["A_kcal"] * irh)
    ief_w = solve_iefpcm_indep(xyz, rv, xyz, q, eps_w, n_pts=n_pts)
    dg_w = wcw + ddw + drw + ief_w["dG_elec_kcal"]

    eps_o = float(eos_o["eps_oil"]); rho_ch2 = float(eos_o["rho_CH2_A_inv3"])
    wco = float(eos_o["spt_c0_oil_kcal"]) * float(chiv) + float(eos_o["spt_c1_oil_kcal_per_A"]) * hv + float(eos_o["gamma_oil_SPT_kcal_per_A2"]) * av
    rsas_o = rv + r_c
    ddo = dro = 0.0
    for i, sym in enumerate(elems):
        pc, ph = o_fb[f"{sym}-C"], o_fb[f"{sym}-H"]
        idc, idh, irc, irh = ray_tt(xyz, rsas_o, i, pc["b_ang_inv"], ph["b_ang_inv"])
        ddo -= rho_ch2 * f_rel * (pc["C6_kcal_A6"] * idc + 2.0 * ph["C6_kcal_A6"] * idh)
        dro += rho_ch2 * f_rel * (pc["A_kcal"] * irc + 2.0 * ph["A_kcal"] * irh)
    ief_o = solve_iefpcm_indep(xyz, rsas_o, xyz, q, eps_o, n_pts=n_pts)
    dg_o = wco + ddo + dro + ief_o["dG_elec_kcal"]
    _, sasa_w, _, _, _ = exact_minkowski_V_A_H(xyz, rsas_w)
    return {
        "V_vdW_A3": vv, "A_vdW_A2": av, "H_vdW_A": hv, "chi_vdW": chiv, "stokes_closure_norm": cl,
        "sasa_water_A2": sasa_w,
        "W_cav_water_kcal": wcw, "dG_vdW_water_kcal": ddw + drw,
        "dG_elec_water_IEF_kcal": ief_w["dG_elec_kcal"], "dG_vap_to_water_A5_kcal": dg_w,
        "water_ief_min_eig_S": ief_w["min_eig_S"], "water_ief_mu_min": ief_w["mu_min_raw"], "water_ief_mu_max": ief_w["mu_max_raw"],
        "W_cav_oil_kcal": wco, "dG_vdW_oil_kcal": ddo + dro,
        "dG_elec_oil_IEF_kcal": ief_o["dG_elec_kcal"], "dG_vap_to_oil_A5_kcal": dg_o,
        "oil_ief_min_eig_S": ief_o["min_eig_S"], "oil_ief_mu_min": ief_o["mu_min_raw"], "oil_ief_mu_max": ief_o["mu_max_raw"],
        "dG_oil_to_water_A5_kcal": dg_w - dg_o,
    }


def verify_dir(out_dir: Path, allow_dirty: bool = False) -> Dict[str, Any]:
    files = ["source.json", "block1_iefpcm_solvents.json", "block2_iefpcm_aa.json", "block3_burial_and_transfer.json", "summary.json"]
    for name in files:
        p = out_dir / name; sp = out_dir / f"{name}.sha256"
        assert p.exists() and sp.exists(), f"Missing {name} or sidecar"
        assert sha256_file(p) == sp.read_text(encoding="utf-8").strip().split()[0], f"SHA mismatch on {name}"

    src = json.loads((out_dir / "source.json").read_text(encoding="utf-8"))
    b1 = json.loads((out_dir / "block1_iefpcm_solvents.json").read_text(encoding="utf-8"))
    b2 = json.loads((out_dir / "block2_iefpcm_aa.json").read_text(encoding="utf-8"))
    b3 = json.loads((out_dir / "block3_burial_and_transfer.json").read_text(encoding="utf-8"))
    summ = json.loads((out_dir / "summary.json").read_text(encoding="utf-8"))

    git_dirty = bool(src["git"]["dirty"])
    if not allow_dirty:
        assert not git_dirty, f"Sealed source.json reports dirty Git tree: {src['git']}"
    assert src.get("lp96_c99_sha256") == LP96_C99_PIN, f"LP096 C99 SHA mismatch: {src.get('lp96_c99_sha256')}"
    for req_rel in (
        "Tools/DielectricBurialBridge.lean", "Tools/dielectric_burial_bridge.py",
        "Tools/check_dielectric_burial_bridge.py", "Tools/test_dielectric_burial_bridge.py",
        "docs/audits/dielectric-burial-bridge/protocol.md", "docs/audits/dielectric-burial-bridge/axioms.txt",
    ):
        assert req_rel in src["manifest"], f"Required file missing from source.json manifest: {req_rel}"
    for rel, expected in UPSTREAM_PINS.items():
        assert sha256_file(REPO_ROOT / rel) == expected, f"Upstream pin mismatch: {rel}"
        assert src["manifest"].get(rel) == expected, f"Manifest pin mismatch: {rel}"
    for rel, m_sha in src["manifest"].items():
        assert sha256_file(REPO_ROOT / rel) == m_sha, f"Manifest file drifted: {rel}"
    re_bundle = sha256_bytes((json.dumps(src["manifest"], indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8"))
    assert re_bundle == src["pre_run_bundle_sha256"] == summ["pre_run_bundle_sha256"], "Bundle SHA mismatch"

    b1_sa = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text())
    b2_sa = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block2_water.json").read_text())
    b3_sa = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block3_peptide.json").read_text())
    b4_sa = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block4_amino_acids.json").read_text())
    b2_a2 = json.loads((REPO_ROOT / "docs/audits/whole-shell-hydration/block2_whole_shell_aa.json").read_text())
    b1_a3 = json.loads((REPO_ROOT / "docs/audits/hydration-zero-point/block1_water_rspt.json").read_text())
    b2_a3 = json.loads((REPO_ROOT / "docs/audits/hydration-zero-point/block2_hydration_zero_point.json").read_text())
    b1_a4 = json.loads((REPO_ROOT / "docs/audits/oil-water-transfer/block1_oil_eos.json").read_text())
    b2_a4 = json.loads((REPO_ROOT / "docs/audits/oil-water-transfer/block2_oil_water_aa.json").read_text())

    # --- Block 1 independent verification ---
    eps_w = float(b1_a3["by_arm"]["living"]["eps_w_tet"])
    eps_o = float(b1_a4["by_arm"]["living"]["eos_primary"]["eps_oil"])
    gamma_cp = float(b1_a3["gamma_CP_kcal_per_A2"])
    max_b1_err = max(abs(eps_w - b1["eps_water"]), abs(eps_o - b1["eps_oil"]), abs(gamma_cp - b1["gamma_CP_water_kcal_per_A2"]))
    sb_ind = {}
    for tag, ev in (("oil", eps_o), ("water", eps_w)):
        ex_b = -0.5 * COULOMB_KCAL_ANG * (1.0 - 1.0 / ev) / 2.0
        ex_o = -COULOMB_KCAL_ANG * ((ev - 1.0) / (2.0 * ev + 1.0)) * (0.01 / 8.0)
        ex_k = -0.5 * COULOMB_KCAL_ANG * sum((((l + 1) * (ev - 1.0)) / ((l + 1) * ev + l)) / (2.0 ** (2 * l + 1)) for l in range(60))
        rb = solve_iefpcm_indep([[0, 0, 0]], [2.0], [[0, 0, 0]], [1.0], ev, 194)
        rb386 = solve_iefpcm_indep([[0, 0, 0]], [2.0], [[0, 0, 0]], [1.0], ev, 386)
        ro = solve_iefpcm_indep([[0, 0, 0]], [2.0], [[0, 0, 0.05], [0, 0, -0.05]], [1.0, -1.0], ev, 194)
        rk = solve_iefpcm_indep([[0, 0, 0]], [2.0], [[0, 0, 1.0]], [1.0], ev, 194)
        rec = b1["analytical_sphere_benchmarks"][tag]
        min_s_sb = min(rb["min_eig_S"], ro["min_eig_S"], rk["min_eig_S"])
        mu0_sb = min(rb["mu_min_raw"], ro["mu_min_raw"], rk["mu_min_raw"])
        mu1_sb = max(rb["mu_max_raw"], ro["mu_max_raw"], rk["mu_max_raw"])
        sb_ind[tag] = {
            "b_err": abs(rb["dG_elec_kcal"] - ex_b) / abs(ex_b),
            "o_err": abs(ro["dG_elec_kcal"] - ex_o) / abs(ex_o),
            "k_err": abs(rk["dG_elec_kcal"] - ex_k) / abs(ex_k),
            "minS": min_s_sb, "mu0": mu0_sb, "mu1": mu1_sb,
        }
        for gv, rv in [
            (rb["dG_elec_kcal"], rec["born_ief194_kcal"]), (ro["dG_elec_kcal"], rec["onsager_ief194_kcal"]),
            (rk["dG_elec_kcal"], rec["kirkwood_ief194_kcal"]), (min_s_sb, rec["min_eig_S"]),
            (mu0_sb, rec["mu_min_raw"]), (mu1_sb, rec["mu_max_raw"]),
            (abs(rb386["dG_elec_kcal"] - ex_b) / abs(ex_b), rec["born_ief386_rel_err"]),
        ]:
            max_b1_err = max(max_b1_err, abs(gv - float(rv)))

    # Chair C6H12 & H2O 2-solvent immiscibility
    r_cc, r_ch = 1.54, 1.09
    rr = r_cc * 2.0 * math.sqrt(2.0) / 3.0; hz = r_cc / 6.0
    cs = [np.array([rr * math.cos(k * math.pi / 3.0), rr * math.sin(k * math.pi / 3.0), hz if k % 2 == 0 else -hz]) for k in range(6)]
    cyc_elems = ["C"] * 6; cyc_xyz_l = list(cs)
    ca_t, sa_t = math.sqrt(1.0 / 3.0), math.sqrt(2.0 / 3.0)
    for k in range(6):
        c = cs[k]; u1 = cs[(k - 1) % 6] - c; u1 /= np.linalg.norm(u1); u2 = cs[(k + 1) % 6] - c; u2 /= np.linalg.norm(u2)
        bis = -(u1 + u2); bis /= np.linalg.norm(bis); perp = np.cross(u1, u2); perp /= np.linalg.norm(perp)
        cyc_elems.extend(["H", "H"]); cyc_xyz_l.append(c + r_ch * (ca_t * bis + sa_t * perp)); cyc_xyz_l.append(c + r_ch * (ca_t * bis - sa_t * perp))
    cyc_xyz = np.asarray(cyc_xyz_l)
    w_elems = ["O", "H", "H"]; w_xyz = np.asarray(b2_sa["monomer"]["xyz_ang"], float); w_q = np.asarray(b2_sa["monomer"]["q_esp"], float)
    imm_liv = None; clr_w_ok = clr_o_ok = False
    for arm_name in ("living", "frozen"):
        el = {v["symbol"]: v for v in b1_sa["arms"][arm_name]["elements"].values()}
        a3a = b1_a3["by_arm"][arm_name]; a4a = b1_a4["by_arm"][arm_name]
        h2o_r = _eval_mol_both_indep(w_elems, w_xyz, w_q, el, a3a["tt_pair_force_balance"], a4a["tt_oil_pair_force_balance"], a3a, float(b1_a3["rho_tet_A_inv3"]), a4a["eos_primary"], float(a4a["f_rel_covalent_contraction"]), float(a4a["R_C_vdW_ang"]))
        cyc_r = _eval_mol_both_indep(cyc_elems, cyc_xyz, np.zeros(len(cyc_elems)), el, a3a["tt_pair_force_balance"], a4a["tt_oil_pair_force_balance"], a3a, float(b1_a3["rho_tet_A_inv3"]), a4a["eos_primary"], float(a4a["f_rel_covalent_contraction"]), float(a4a["R_C_vdW_ang"]))
        irec = b1["by_arm"][arm_name]["two_solvent_immiscibility_iefpcm"]
        for gv, rv in [
            (h2o_r["dG_vap_to_water_A5_kcal"], irec["H2O_in_water_kcal"]),
            (h2o_r["dG_vap_to_oil_A5_kcal"], irec["H2O_in_oil_kcal"]),
            (h2o_r["dG_elec_water_IEF_kcal"], irec["H2O_elec_water_kcal"]),
            (h2o_r["dG_elec_oil_IEF_kcal"], irec["H2O_elec_oil_kcal"]),
            (h2o_r["dG_oil_to_water_A5_kcal"], irec["H2O_oil_to_water_kcal"]),
            (cyc_r["dG_oil_to_water_A5_kcal"], irec["C6H12_oil_to_water_kcal"]),
        ]:
            max_b1_err = max(max_b1_err, abs(gv - float(rv)))
        if arm_name == "living":
            imm_liv = (h2o_r, cyc_r)
    clr_w_rows = b1_a3["living_water_clr_CP"]["curved_interface_living_vs_frozen"]
    clr_o_rows = b1_a4["by_arm"]["living"]["living_oil_clr"]["curved_interface_living_vs_frozen"]
    assert len(clr_w_rows) == 5 and len(clr_o_rows) == 5
    clr_w_ok = all(float(r["dF_living_kcal"]) < float(r["dF_frozen_bulk_kcal"]) for r in clr_w_rows)
    clr_o_ok = all(float(r["dF_living_kcal"]) < float(r["dF_frozen_bulk_kcal"]) for r in clr_o_rows)
    assert b1["curved_clr_verification"]["water_n_radii"] == 5 and b1["curved_clr_verification"]["oil_n_radii"] == 5
    assert b1["curved_clr_verification"]["water_all_living_lt_frozen"] == clr_w_ok
    assert b1["curved_clr_verification"]["oil_all_living_lt_frozen"] == clr_o_ok
    assert max_b1_err < 1e-11, f"Block 1 mismatch: {max_b1_err}"

    # --- Block 2 independent verification (all 24 species, living & frozen, E(3) + 386 mesh) ---
    qm = b2["ac_pyr_ab_initio"]
    q_syms = list(qm["symbols"]); q_xyz = np.asarray(qm["xyz_ang"], float); q_grad = np.asarray(qm["grad_631Gdp_au"], float)
    assert len(q_syms) == 19 and q_syms.count("C") == 6 and q_syms.count("H") == 11 and q_syms.count("N") == 1 and q_syms.count("O") == 1
    assert q_xyz.shape == (19, 3) and q_grad.shape == (19, 3)
    assert abs(float(np.sum(np.asarray(qm["q_esp"], float))) - float(qm["sum_q_esp"])) < 1e-14
    gmax_indep = float(np.max(np.abs(q_grad)))
    assert abs(gmax_indep - float(qm["gmax_631Gdp_au"])) < 1e-14, f"Ac-Pyr gmax mismatch: {gmax_indep} vs {qm['gmax_631Gdp_au']}"
    # Independent Ac-Pyr optimized covalent connectivity & clash sanity (19 atoms, 1 ring => 19 bonds)
    n_bonds_acpyr = 0
    for i in range(19):
        for j in range(i + 1, 19):
            d_ij = float(np.linalg.norm(q_xyz[i] - q_xyz[j]))
            is_h = (q_syms[i] == "H" or q_syms[j] == "H")
            cut = 1.25 if is_h else 1.75
            if d_ij < cut:
                assert 0.95 < d_ij < 1.70, f"Unphysical optimized Ac-Pyr bond {i}-{j}: {d_ij}"
                n_bonds_acpyr += 1
            else:
                assert d_ij > 1.55, f"Steric clash in optimized Ac-Pyr {i}-{j}: {d_ij}"
    assert n_bonds_acpyr == 19, f"Expected 19 covalent bonds in optimized Ac-Pyr, found {n_bonds_acpyr}"
    mol_specs = {}
    for sp, rec in sorted(b4_sa["species"].items()):
        mol_specs[sp] = (list(rec["symbols"]), np.asarray(rec["xyz_ang"], float), np.asarray(rec["q_esp"], float))
    nma_t = b3_sa["nma"]["trans"]
    mol_specs["NMA"] = (list(nma_t["symbols"]), np.asarray(nma_t["xyz_ang"], float), np.asarray(nma_t["q_esp"], float))
    mol_specs["Ac_Pyr"] = (list(qm["symbols"]), np.asarray(qm["xyz_ang"], float), np.asarray(qm["q_esp"], float))

    ang1, ang2, ang3 = 0.73, -1.12, 0.48
    c1, s1 = math.cos(ang1), math.sin(ang1); c2, s2 = math.cos(ang2), math.sin(ang2); c3, s3 = math.cos(ang3), math.sin(ang3)
    R_rot = np.array([[c1, -s1, 0], [s1, c1, 0], [0, 0, 1]]) @ np.array([[c2, 0, s2], [0, 1, 0], [-s2, 0, c2]]) @ np.array([[1, 0, 0], [0, c3, -s3], [0, s3, c3]])
    R_refl = np.diag([-1.0, 1.0, 1.0]) @ R_rot
    T_shift = np.array([13.7, -21.4, 8.9], float)

    max_b2_err = 0.0
    indep_b2 = {}
    for arm_name in ("living", "frozen"):
        el = {v["symbol"]: v for v in b1_sa["arms"][arm_name]["elements"].values()}
        a3a = b1_a3["by_arm"][arm_name]; a4a = b1_a4["by_arm"][arm_name]
        rho_t = float(b1_a3["rho_tet_A_inv3"]); eos_o = a4a["eos_primary"]
        f_rel = float(a4a["f_rel_covalent_contraction"]); rc = float(a4a["R_C_vdW_ang"])
        ew_a = float(a3a["eps_w_tet"]); eo_a = float(eos_o["eps_oil"])
        arm2 = b2["arms"][arm_name]
        sp_ind = {}
        max_e3 = {"dG_elec_water": 0.0, "dG_elec_oil": 0.0}
        max_m_n14 = max_m_all = 0.0
        for sp, (elems, xyz, q) in sorted(mol_specs.items()):
            res = _eval_mol_both_indep(elems, xyz, q, el, a3a["tt_pair_force_balance"], a4a["tt_oil_pair_force_balance"], a3a, rho_t, eos_o, f_rel, rc, 194)
            rec = arm2["species"][sp]
            assert res["chi_vdW"] == rec["chi_vdW"]
            for k in ("V_vdW_A3", "A_vdW_A2", "H_vdW_A", "stokes_closure_norm", "sasa_water_A2",
                      "W_cav_water_kcal", "dG_vdW_water_kcal", "dG_elec_water_IEF_kcal", "dG_vap_to_water_A5_kcal",
                      "water_ief_min_eig_S", "water_ief_mu_min", "water_ief_mu_max",
                      "W_cav_oil_kcal", "dG_vdW_oil_kcal", "dG_elec_oil_IEF_kcal", "dG_vap_to_oil_A5_kcal",
                      "oil_ief_min_eig_S", "oil_ief_mu_min", "oil_ief_mu_max", "dG_oil_to_water_A5_kcal"):
                max_b2_err = max(max_b2_err, abs(res[k] - float(rec[k])))
            if arm_name == "living":
                rv = np.array([float(el[s]["R_vdW_ang"]) for s in elems], float)
                for R_op in (R_rot, R_refl):
                    xt = xyz @ R_op.T + T_shift
                    ewt = solve_iefpcm_indep(xt, rv, xt, q, ew_a, 194)["dG_elec_kcal"]
                    eot = solve_iefpcm_indep(xt, rv + rc, xt, q, eo_a, 194)["dG_elec_kcal"]
                    max_e3["dG_elec_water"] = max(max_e3["dG_elec_water"], abs(res["dG_elec_water_IEF_kcal"] - ewt) / max(1.0, abs(res["dG_elec_water_IEF_kcal"])))
                    max_e3["dG_elec_oil"] = max(max_e3["dG_elec_oil"], abs(res["dG_elec_oil_IEF_kcal"] - eot) / max(1.0, abs(res["dG_elec_oil_IEF_kcal"])))
                ew386 = solve_iefpcm_indep(xyz, rv, xyz, q, ew_a, 386)["dG_elec_kcal"]
                eo386 = solve_iefpcm_indep(xyz, rv + rc, xyz, q, eo_a, 386)["dG_elec_kcal"]
                dgo386 = (res["W_cav_water_kcal"] + res["dG_vdW_water_kcal"] + ew386) - (res["W_cav_oil_kcal"] + res["dG_vdW_oil_kcal"] + eo386)
                mw_err = abs(res["dG_elec_water_IEF_kcal"] - ew386)
                mo_err = abs(res["dG_elec_oil_IEF_kcal"] - eo386)
                mo2w_err = abs(res["dG_oil_to_water_A5_kcal"] - dgo386)
                merr = max(mw_err, mo_err, mo2w_err)
                max_m_all = max(max_m_all, merr)
                if sp in RW1988_NEUTRAL14_KCAL:
                    max_m_n14 = max(max_m_n14, merr)
                max_b2_err = max(
                    max_b2_err,
                    abs(mw_err - float(rec["mesh_194_vs_386_water_err_kcal"])),
                    abs(mo_err - float(rec["mesh_194_vs_386_oil_err_kcal"])),
                    abs(mo2w_err - float(rec["mesh_194_vs_386_o2w_err_kcal"])),
                    abs(merr - float(rec["mesh_194_vs_386_max_err_kcal"])),
                )
            # Exact Stage A.3 / A.4 nonpolar regression anchors across all 22 Stage A species
            if sp in b2_a3["arms"][arm_name]["species"]:
                s3 = b2_a3["arms"][arm_name]["species"][sp]
                s4 = b2_a4["arms"][arm_name]["species"][sp]
                max_b2_err = max(
                    max_b2_err,
                    abs(res["W_cav_water_kcal"] - float(s3["W_cav_RSPT_kcal"])),
                    abs(res["dG_vdW_water_kcal"] - float(s3["dG_vdW_TT_shell_kcal"])),
                    abs(res["W_cav_oil_kcal"] - float(s4["W_cav_oil_kcal"])),
                    abs(res["dG_vdW_oil_kcal"] - float(s4["dG_vdW_oil_kcal"])),
                )
            sp_ind[sp] = res

        dg_pro_pep = sp_ind["Ac_Pyr"]["dG_oil_to_water_A5_kcal"] - sp_ind["NMA"]["dG_oil_to_water_A5_kcal"]
        dg_pro_am = sp_ind["PRO"]["dG_oil_to_water_A5_kcal"]
        dg_pro_ad = sp_ind["Ac_Pyr"]["dG_oil_to_water_A5_kcal"]
        n14_k = list(RW1988_NEUTRAL14_KCAL.keys())
        max_n14 = max(sp_ind[k]["dG_oil_to_water_A5_kcal"] for k in n14_k)
        h_a5 = np.zeros(20); h_am = np.zeros(20); h_ad = np.zeros(20)
        for idx, aa in enumerate(AA_ORDER_20):
            if aa == "GLY": continue
            elif aa == "PRO":
                h_a5[idx] = max(0.0, dg_pro_pep) / max_n14
                h_am[idx] = max(0.0, dg_pro_am) / max_n14
                h_ad[idx] = max(0.0, dg_pro_ad) / max_n14
            else:
                v = max(0.0, sp_ind[aa]["dG_oil_to_water_A5_kcal"]) / max_n14
                h_a5[idx] = h_am[idx] = h_ad[idx] = v
            max_b2_err = max(max_b2_err, abs(h_a5[idx] - float(arm2["species"][aa]["h_A5_norm"])), abs(h_am[idx] - float(arm2["species"][aa]["h_A5_pro_amine_norm"])), abs(h_ad[idx] - float(arm2["species"][aa]["h_A5_pro_amide_norm"])))
        g_o2w = fmean(sp_ind[a]["dG_oil_to_water_A5_kcal"] / sp_ind[a]["sasa_water_A2"] for a in ALKANES_4)
        max_b2_err = max(max_b2_err, abs(g_o2w - float(arm2["gamma_oil_to_water_A5_kcal_per_A2"])), abs(dg_pro_pep - float(arm2["proline_context"]["dG_oil_to_water_PRO_pep_kcal"])))
        exp14 = [RW1988_NEUTRAL14_KCAL[k] for k in n14_k]
        pred14 = [sp_ind[k]["dG_oil_to_water_A5_kcal"] for k in n14_k]
        sasa14 = [sp_ind[k]["sasa_water_A2"] for k in n14_k]
        sr = spearmanr(pred14, exp14); sr_s = spearmanr(sasa14, exp14)
        res14 = [p - e for p, e in zip(pred14, exp14)]
        mae14 = fmean(abs(r) for r in res14); mres14 = fmean(res14)
        max_b2_err = max(max_b2_err, abs(float(sr.statistic) - float(arm2["rw1988_neutral14_benchmark"]["spearman_rho"])), abs(mae14 - float(arm2["rw1988_neutral14_benchmark"]["mae_kcal"])))
        ion_vals = [sp_ind[k]["dG_oil_to_water_A5_kcal"] for k in IONIC_4]
        h_pro_a4 = float(b2_a4["arms"][arm_name]["species"]["PRO"]["h_A4_norm"])
        indep_b2[arm_name] = {
            "sp": sp_ind, "h_a5": h_a5, "h_am": h_am, "h_ad": h_ad, "gamma": g_o2w,
            "max_e3": max_e3, "max_m_n14": max_m_n14, "max_m_all": max_m_all,
            "rw_rho": float(sr.statistic), "rw_p": float(sr.pvalue), "rw_mae": mae14, "rw_mres": mres14,
            "beats_sasa": float(sr.statistic) > abs(float(sr_s.statistic)),
            "h8_pos": all(sp_ind[k]["dG_oil_to_water_A5_kcal"] > 0.0 and h_a5[AA_TO_CODE[k]] > 0.0 for k in HYDROPHOBIC8_RW),
            "p5_neg": all(sp_ind[k]["dG_oil_to_water_A5_kcal"] < 0.0 and h_a5[AA_TO_CODE[k]] == 0.0 for k in HYDROPHILIC5_RW),
            "ions_ok": max(ion_vals) < -20.0 and max(ion_vals) < min(pred14) and all(h_a5[AA_TO_CODE[k]] == 0.0 for k in IONIC_4),
            "pro_lt_a4": bool(h_a5[AA_TO_CODE["PRO"]] < h_pro_a4),
        }
    assert max_b2_err < 1e-11, f"Block 2 mismatch: {max_b2_err}"

    # --- Block 3A independent verification ---
    inputs = json.loads(gzip.decompress((REPO_ROOT / "docs/audits/hydration-shell/inputs.json.gz").read_bytes()))
    labels = json.loads(gzip.decompress((REPO_ROOT / "docs/audits/hydration-shell/labels.json.gz").read_bytes()))
    grd = json.loads(gzip.decompress((REPO_ROOT / "docs/audits/hydration-shell/graded.json.gz").read_bytes()))
    ntraj = json.loads(gzip.decompress((REPO_ROOT / "docs/audits/hydration-shell/native_trajectories.json.gz").read_bytes()))
    seq_by_pid = {}
    for it, lab in zip(inputs["items"], labels["cases"]):
        seq_by_pid.setdefault(lab["target"].lower(), it["sequence"])
    max_b3_err = 0.0
    an_ind, ad_ind, sc_rad_map = {}, {}, {}
    for ak in ("living", "frozen"):
        scr = np.array([((3.0 * float(b4_sa["species"][aa][f"sasa_{ak}"]["vdw_volume_A3"])) / (4.0 * math.pi)) ** (1.0 / 3.0) for aa in AA_ORDER_20])
        sc_rad_map[ak] = scr; an_ind[ak] = {}
        for pid in ("1vii", "1crn", "1pgb"):
            an = protein_sasa_by_aa_indep(np.array(seq_by_pid[pid], np.int32), np.asarray(ntraj[pid]["neutral"]["bb"], float), b1_sa["arms"][ak], scr)
            an_ind[ak][pid] = an
            max_b3_err = max(max_b3_err, float(np.max(np.abs(an - np.asarray(b3["raw"][f"native_area_by_aa_{ak}"][pid], float)))))
        ad_ind[ak] = []
        for idx, it in enumerate(inputs["items"]):
            ad = protein_sasa_by_aa_indep(np.array(it["sequence"], np.int32), np.asarray(it["bb"], float), b1_sa["arms"][ak], scr)
            ad_ind[ak].append(ad)
            max_b3_err = max(max_b3_err, float(np.max(np.abs(ad - np.asarray(b3["raw"][f"decoy_area_by_aa_{ak}"][idx], float)))))

    b_rows = b3["raw"]["breathing_rows"]
    exp_br_meta = [("1vii", "native", -1), ("1crn", "native", -1), ("1pgb", "native", -1)] + [
        (lab["target"], "compact" if lab["stratum"] == "compact" else "extended", idx)
        for idx, lab in enumerate(labels["cases"]) if lab["band"] == "near"
    ]
    assert len(b_rows) == len(exp_br_meta) == 75
    br_ind: List[Dict[str, Any]] = []
    for br, (e_pid, e_grp, e_idx) in zip(b_rows, exp_br_meta):
        assert br["pid"] == e_pid and br["grp"] == e_grp and br["idx"] == e_idx, f"Breathing row metadata mismatch: {br['pid']}/{br['grp']}/{br['idx']}"
        eb = np.asarray(br["e_base"], float); eo = np.asarray(br["e_open"], float); ec = np.asarray(br["e_close"], float)
        wo_b = float(eo[0] - eb[0]); wc_b = float(ec[0] - eb[0])
        dbo = float(eo[5] - eb[5]); dbc = float(ec[5] - eb[5])
        drgo = float(eo[8] - eb[8]); drgc = float(ec[8] - eb[8])
        assert drgo > 0.0 and drgc < 0.0
        max_b3_err = max(
            max_b3_err,
            abs(wo_b - float(br["wo_base"])), abs(wc_b - float(br["wc_base"])),
            abs(dbo - float(br["d_bur_o"])), abs(dbc - float(br["d_bur_c"])),
            abs(drgo - float(br["drg_o"])), abs(drgc - float(br["drg_c"])),
        )
        aa_row = np.array(seq_by_pid[e_pid] if e_idx == -1 else inputs["items"][e_idx]["sequence"], np.int32)
        bb0 = np.asarray(br["bb0"], float); bbo = np.asarray(br["bb_o"], float); bbc = np.asarray(br["bb_c"], float)
        areas_ak = {}
        for ak in ("living", "frozen"):
            a0_i = protein_sasa_by_aa_indep(aa_row, bb0, b1_sa["arms"][ak], sc_rad_map[ak])
            ao_i = protein_sasa_by_aa_indep(aa_row, bbo, b1_sa["arms"][ak], sc_rad_map[ak])
            ac_i = protein_sasa_by_aa_indep(aa_row, bbc, b1_sa["arms"][ak], sc_rad_map[ak])
            a0r = an_ind[ak][e_pid] if e_idx == -1 else ad_ind[ak][e_idx]
            max_b3_err = max(
                max_b3_err,
                float(np.max(np.abs(a0_i - np.asarray(br[f"area0_{ak}"], float)))),
                float(np.max(np.abs(ao_i - np.asarray(br[f"area_o_{ak}"], float)))),
                float(np.max(np.abs(ac_i - np.asarray(br[f"area_c_{ak}"], float)))),
                float(np.max(np.abs(a0r - a0_i))) / max(1.0, float(np.max(a0r))),
            )
            areas_ak[ak] = (a0_i, ao_i, ac_i)
        br_ind.append({"pid": e_pid, "grp": e_grp, "wo_base": wo_b, "wc_base": wc_b, "d_bur_o": dbo, "d_bur_c": dbc, "areas": areas_ak})

    dec_base = [float(grd["cases"][i]["neutral"]["score_common"]) for i in range(len(inputs["items"]))]
    dec_bur = [float(grd["cases"][i]["neutral"]["burial"]) for i in range(len(inputs["items"]))]
    nat_base = {p: float(ntraj[p]["neutral"]["score_common"]) for p in ("1vii", "1crn", "1pgb")}
    nat_bur = {p: float(ntraj[p]["initial"]["terms"]["burial"]) for p in ("1vii", "1crn", "1pgb")}
    indep_arms = {}

    def chk_arm(name: str, gam: float, sub: bool, hv: np.ndarray, ak: str = "living"):
        nonlocal max_b3_err
        hp = np.maximum(0.0, hv); sf = 1.0 if sub else 0.0
        sd = [float(np.dot(hp, a)) for a in ad_ind[ak]]
        sn = {p: float(np.dot(hp, an_ind[ak][p])) for p in ("1vii", "1crn", "1pgb")}
        wc = we = 0; gaps = []
        for ck, pl in grd["pairs"].items():
            ic = "compact" in ck
            for i_n, j_f in pl:
                en = dec_base[i_n] - sf * dec_bur[i_n] + gam * sd[i_n]
                ef = dec_base[j_f] - sf * dec_bur[j_f] + gam * sd[j_f]
                gaps.append(ef - en)
                if en < ef:
                    if ic: wc += 1
                    else: we += 1
        bel = {"1vii": 0, "1crn": 0, "1pgb": 0}
        for ic, lab in enumerate(labels["cases"]):
            p = lab["target"]
            if (dec_base[ic] - sf * dec_bur[ic] + gam * sd[ic]) < (nat_base[p] - sf * nat_bur[p] + gam * sn[p]):
                bel[p] += 1
        prs = {}
        for grp in ("native", "compact", "extended"):
            pl_g = [
                (br["wo_base"] - sf * br["d_bur_o"] + gam * (float(np.dot(hp, br["areas"][ak][1])) - float(np.dot(hp, br["areas"][ak][0]))))
                - (br["wc_base"] - sf * br["d_bur_c"] + gam * (float(np.dot(hp, br["areas"][ak][2])) - float(np.dot(hp, br["areas"][ak][0]))))
                for br in br_ind if br["grp"] == grp
            ]
            prs[grp] = fmean(pl_g)
        rec = b3["arms"][name]
        assert rec["static_recognition"]["wins_total"] == wc + we and rec["static_recognition"]["decoys_below_native"] == bel
        max_b3_err = max(max_b3_err, abs(fmean(gaps) - float(rec["static_recognition"]["mean_gap"])),
                         *(abs(prs[g] - float(rec["breathing_tug_of_war"][g]["mean_P_R"])) for g in ("native", "compact", "extended")))
        indep_arms[name] = {"wins": wc + we, "below": bel, "ext_pr": prs["extended"], "cmp_pr": prs["compact"]}

    h5_l, h5_f = indep_b2["living"]["h_a5"], indep_b2["frozen"]["h_a5"]
    h5_am, h5_ad = indep_b2["living"]["h_am"], indep_b2["living"]["h_ad"]
    h4_l = np.array([float(b2_a4["arms"]["living"]["species"][aa]["h_A4_norm"]) for aa in AA_ORDER_20])
    h3_l = np.array([float(b2_a3["arms"]["living"]["species"][aa]["h_A3_norm"]) for aa in AA_ORDER_20])
    h2_l = np.array([float(b2_a2["arms"]["living"]["species"][aa]["h_shell_norm"]) for aa in AA_ORDER_20])
    h1_l = np.array([float(b4_sa["hydration_scale"]["living"]["by_aa"][aa]["h_chem_norm"]) for aa in AA_ORDER_20])
    g5_l, g5_f = indep_b2["living"]["gamma"], indep_b2["frozen"]["gamma"]
    g3_l = float(b2_a3["arms"]["living"]["gamma_eff_A3_kcal_per_A2"])
    g1_l = float(b4_sa["hydration_scale"]["living"]["gamma_chem_kcal_per_A2"])

    for args in [
        ("baseline", 0.0, False, np.zeros(20), "living"),
        ("replace_burial_living", g5_l, True, h5_l, "living"),
        ("replace_burial_frozen", g5_f, True, h5_f, "frozen"),
        ("h_A5_pro_amine_at_gamma_A5", g5_l, True, h5_am, "living"),
        ("h_A5_pro_amide_at_gamma_A5", g5_l, True, h5_ad, "living"),
        ("h_A4_at_gamma_A5", g5_l, True, h4_l, "living"),
        ("h_A3_at_gamma_A5", g5_l, True, h3_l, "living"),
        ("h_A5_at_gamma_eff_A3", g3_l, True, h5_l, "living"),
        ("h_A5_pro_amine_at_gamma_eff_A3", g3_l, True, h5_am, "living"),
        ("h_A5_pro_amide_at_gamma_eff_A3", g3_l, True, h5_ad, "living"),
        ("h_A4_at_gamma_eff_A3", g3_l, True, h4_l, "living"),
        ("stageA3_h_at_gamma_eff_A3", g3_l, True, h3_l, "living"),
        ("stageA2_h_at_gamma_eff_A3", g3_l, True, h2_l, "living"),
        ("stageA_unbalanced_reference", g1_l, True, h1_l, "living"),
    ]:
        chk_arm(*args)

    # Exact Stage A / A.2 / A.3 anchors (< 1e-11)
    assert indep_arms["stageA_unbalanced_reference"]["wins"] == 60 and abs(indep_arms["stageA_unbalanced_reference"]["ext_pr"] - 5.028481118672967) < 1e-11
    assert indep_arms["stageA2_h_at_gamma_eff_A3"]["wins"] == 58 and abs(indep_arms["stageA2_h_at_gamma_eff_A3"]["ext_pr"] - (-0.5880996983577564)) < 1e-11
    assert indep_arms["stageA3_h_at_gamma_eff_A3"]["wins"] == 54 and abs(indep_arms["stageA3_h_at_gamma_eff_A3"]["ext_pr"] - (-1.4854929960553347)) < 1e-11

    non_gly = [i for i, aa in enumerate(AA_ORDER_20) if aa != "GLY"]
    indep_shuf = {}
    for sk, gv, tw in [("shuffled_h_null_at_gamma_A5", g5_l, indep_arms["replace_burial_living"]["wins"]), ("shuffled_h_null_at_gamma_eff_A3", g3_l, indep_arms["h_A5_at_gamma_eff_A3"]["wins"])]:
        sh = b3["arms"][sk]; assert sh["n_perms"] == 200
        tot = nge = 0
        for row, sd in zip(sh["perms"], SHUFFLE_SEEDS):
            rng = np.random.default_rng(sd); perm = rng.permutation(non_gly)
            hs = h5_l.copy()
            for dst, src_i in zip(non_gly, perm): hs[dst] = h5_l[src_i]
            hd = float(np.max(np.abs(hs - np.asarray(row["h_perm"], float))))
            assert hd < 1e-11, f"h_perm mismatch {sk} seed={sd}: {hd}"
            max_b3_err = max(max_b3_err, hd)
            sd_v = [float(np.dot(np.maximum(0.0, hs), a)) for a in ad_ind["living"]]
            ws = sum(1 for pl in grd["pairs"].values() for i_n, j_f in pl if (dec_base[i_n] - dec_bur[i_n] + gv * sd_v[i_n]) < (dec_base[j_f] - dec_bur[j_f] + gv * sd_v[j_f]))
            assert ws == row["wins_total"]
            tot += ws
            if ws >= tw: nge += 1
        assert tot == sh["sum_wins"]
        indep_shuf[sk] = {"beats_int": bool(200 * tw > tot), "p": (1 + nge) / 201.0}
        max_b3_err = max(max_b3_err, abs((1 + nge) / 201.0 - float(sh["empirical_perm_p_one_sided"])))

    # --- Block 3B independent all-atom & single-sphere burial across ALL 13 PDBs (752 non-GLY) ---
    scales_3b = {"h_A5_living": h5_l, "h_A5_pro_amine": h5_am, "h_A5_pro_amide": h5_ad, "h_A4_living": h4_l, "h_A3_living": h3_l, "h_A2_living": h2_l, "h_A_living": h1_l}
    r_w = float(b1_sa["arms"]["living"]["elements"]["8"]["R_vdW_ang"])
    r_bb = [float(b1_sa["arms"]["living"]["elements"][z]["R_vdW_ang"]) for z in ("7", "6", "6", "8")]
    sc_r_l = sc_rad_map["living"]

    def chk_panel(panel_key: str, pdb_dir: Path, pids: Tuple[str, ...], exp_n_non_gly: int):
        nonlocal max_b3_err
        prec = b3[panel_key]
        pc, paa, saa, psp, ssp = [], [], [], [], []
        by_p = {}
        for pid in pids:
            ch0, aac, bb, sch = parse_pdb_all_heavy_indep(pdb_dir / f"pdb_0000{pid}.pdb.gz")
            rows_aa = all_atom_burial_indep(aac, bb, sch, b1_sa["arms"]["living"])
            # Single-sphere CB burial
            cbs = tip_coarse_cb(bb); Cl, Rl, Kl, RIl = [], [], [], []
            for i in range(len(aac)):
                for j in range(4): Cl.append(bb[i, j]); Rl.append(r_bb[j] + r_w); Kl.append(j); RIl.append(i)
                if int(aac[i]) != 5: Cl.append(cbs[i]); Rl.append(float(sc_r_l[aac[i]]) + r_w); Kl.append(4); RIl.append(i)
            C, R, K, RI = np.asarray(Cl), np.asarray(Rl), np.asarray(Kl), np.asarray(RIl)
            dm = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1))
            sp_bur = []
            for a in range(len(C)):
                if K[a] != 4: continue
                nb = np.flatnonzero((dm[a] < (R[a] + R)) & (np.arange(len(C)) != a))
                sp_bur.append(1.0 - exposed_solid_angle(C[a], float(R[a]), C[nb], R[nb]) / (4.0 * math.pi))
            rrec = prec["by_pdb"][pid]["residues"]
            assert len(rows_aa) == len(sp_bur) == len(rrec)
            by_p[pid] = []
            for (ri, ci, af, aself, baa), bsp, rr in zip(rows_aa, sp_bur, rrec):
                assert ri == rr["res_index"] and ci == rr["code"]
                assert -1e-12 <= baa <= 1.0 + 1e-12 and -1e-12 <= bsp <= 1.0 + 1e-12
                max_b3_err = max(max_b3_err, abs(baa - float(rr["burial_allatom"])), abs(bsp - float(rr["burial_sphere"])), abs(aself - float(rr["sasa_self_A2"])))
                pc.append(ci); paa.append(baa); saa.append(aself); psp.append(bsp); ssp.append(float(sc_r_l[ci]))
                by_p[pid].append((ci, baa, aself, bsp, float(sc_r_l[ci])))
        assert len(pc) == exp_n_non_gly == prec["n_pooled_non_gly"], f"Panel count mismatch on {panel_key}: {len(pc)} vs {exp_n_non_gly}"
        ca, baa_a, saa_a, bsp_a, ssp_a = np.asarray(pc), np.asarray(paa), np.asarray(saa), np.asarray(psp), np.asarray(ssp)
        out_m = {}
        for mk, ba, sza, bi, si in [("all_atom", baa_a, saa_a, 1, 2), ("single_sphere", bsp_a, ssp_a, 3, 4)]:
            mrec = prec[mk]; out_s = {}
            for sn, hv in scales_3b.items():
                rp, pp = _safe_spearman(hv[ca], ba); pt = _partial_spearman(hv[ca], ba, sza)
                srec = mrec["scales"][sn]
                max_b3_err = max(max_b3_err, _check_opt(rp, srec["pooled_spearman_rho"]), _check_opt(pt, srec["pooled_partial_spearman_ctrl_size"]))
                pb = {}
                for pid in pids:
                    bv = np.array([x[bi] for x in by_p[pid]]); sv = np.array([x[si] for x in by_p[pid]])
                    hvp = np.array([hv[x[0]] for x in by_p[pid]])
                    r1, _ = _safe_spearman(hvp, bv); pt1 = _partial_spearman(hvp, bv, sv)
                    max_b3_err = max(max_b3_err, _check_opt(r1, srec["by_pdb"][pid]["spearman_rho"]), _check_opt(pt1, srec["by_pdb"][pid]["partial_spearman_ctrl_size"]))
                    pb[pid] = r1
                # Regenerate all 200 AA-weight shuffles for every scale
                rv0 = 0.0 if rp is None else float(rp)
                nge = 0
                for sd, r_rec in zip(SHUFFLE_SEEDS, srec["shuffled_h_null"]["rhos"]):
                    rng = np.random.default_rng(sd); perm = rng.permutation(non_gly); hs = hv.copy()
                    for dst, src_i in zip(non_gly, perm): hs[dst] = hv[src_i]
                    rs, _ = _safe_spearman(hs[ca], ba); rv = 0.0 if rs is None else rs
                    max_b3_err = max(max_b3_err, abs(rv - float(r_rec)))
                    if rv >= rv0: nge += 1
                pu_s = (1 + nge) / 201.0
                max_b3_err = max(max_b3_err, abs(pu_s - float(srec["shuffled_h_null"]["empirical_perm_p_one_sided"])))
                out_s[sn] = {"rho": rp, "partial": pt, "by_pdb": pb, "perm_p": pu_s}
            max_b3_err = max(max_b3_err, abs(out_s["h_A5_living"]["perm_p"] - float(mrec["shuffled_h_null"]["empirical_perm_p_one_sided"])))
            out_m[mk] = {"scales": out_s, "perm_p": out_s["h_A5_living"]["perm_p"]}
        return out_m

    p3_i = chk_panel("panel_3pdb", REPO_ROOT / "experiments/lattice_physics/data/pdb_rung30_v1", PANEL_3_PIDS, 54)
    p10_i = chk_panel("panel_10pdb_globular", REPO_ROOT / "experiments/lattice_physics/data/pdb_stageA5_globular_v1", PANEL_10_PIDS, 698)
    # Exact sealed Stage A.4 3-PDB single-sphere h_A4 regression anchors (< 1e-11)
    assert abs(float(p3_i["single_sphere"]["scales"]["h_A4_living"]["rho"]) - 0.3330707821464916) < 1e-11
    assert abs(float(p3_i["single_sphere"]["scales"]["h_A4_living"]["by_pdb"]["1le1"]) - (-0.17928429140015906)) < 1e-11
    assert max_b3_err < 1e-11, f"Block 3 mismatch: {max_b3_err}"

    # --- Independent Gate E1-E4 evaluation strictly from checker-computed quantities ---
    g_e1 = bool(
        all(sb_ind[t]["b_err"] < 0.02 and sb_ind[t]["o_err"] < 0.02 and sb_ind[t]["k_err"] < 0.02
            and sb_ind[t]["minS"] > 0.01 and sb_ind[t]["mu0"] >= -0.55 and sb_ind[t]["mu1"] <= 0.55 for t in ("oil", "water"))
        and imm_liv[0]["dG_oil_to_water_A5_kcal"] < -2.0 and imm_liv[1]["dG_oil_to_water_A5_kcal"] > 3.0
        and imm_liv[0]["dG_elec_oil_IEF_kcal"] <= 0.0 and imm_liv[0]["dG_elec_water_IEF_kcal"] <= imm_liv[0]["dG_elec_oil_IEF_kcal"]
        and clr_w_ok and clr_o_ok
    )
    l2 = indep_b2["living"]
    g_e2 = bool(
        len(l2["sp"]) == 24
        and all(
            s["dG_elec_water_IEF_kcal"] <= 0.0 and s["dG_elec_oil_IEF_kcal"] <= 0.0
            and s["dG_elec_water_IEF_kcal"] <= s["dG_elec_oil_IEF_kcal"] + 1e-12
            and s["water_ief_min_eig_S"] > 1e-4 and s["oil_ief_min_eig_S"] > 1e-4
            and s["water_ief_mu_min"] >= -0.60 and s["water_ief_mu_max"] <= 0.55
            and s["oil_ief_mu_min"] >= -0.60 and s["oil_ief_mu_max"] <= 0.55
            and s["chi_vdW"] == 1 and s["stokes_closure_norm"] < 1e-12
            and s["W_cav_water_kcal"] > 0.0 and s["W_cav_oil_kcal"] > 0.0
            and s["dG_vdW_water_kcal"] < 0.0 and s["dG_vdW_oil_kcal"] < 0.0
            for s in l2["sp"].values()
        )
        and max(l2["max_e3"]["dG_elec_water"], l2["max_e3"]["dG_elec_oil"]) < 1e-11
        and l2["max_m_n14"] < 0.15 and l2["max_m_all"] < 0.50
        and qm["scf_converged"] and float(qm["scf_err_631Gdp"]) < 1e-9
        and qm["opt_converged_631Gdp"] and gmax_indep < 5e-5 and abs(float(np.sum(np.asarray(qm["q_esp"], float)))) < 1e-12
        and 0.0 < l2["gamma"] < gamma_cp
    )
    g_e3 = bool(
        l2["rw_rho"] >= 0.88 and l2["rw_p"] < 1e-3 and l2["beats_sasa"]
        and l2["rw_mae"] < 2.5 and abs(l2["rw_mres"]) < 2.0
        and l2["h8_pos"] and l2["p5_neg"] and l2["ions_ok"] and l2["pro_lt_a4"]
    )
    b3_base, b3_prim, b3_resc = indep_arms["baseline"], indep_arms["replace_burial_living"], indep_arms["h_A5_at_gamma_eff_A3"]
    g_e4a = bool(
        b3_prim["wins"] >= 58 and all(v == 0 for v in b3_prim["below"].values()) and indep_shuf["shuffled_h_null_at_gamma_A5"]["beats_int"]
        and b3_resc["wins"] >= 58 and all(v == 0 for v in b3_resc["below"].values()) and indep_shuf["shuffled_h_null_at_gamma_eff_A3"]["beats_int"]
        and (b3_resc["ext_pr"] - b3_base["ext_pr"]) > 0.5 and b3_resc["ext_pr"] > b3_resc["cmp_pr"]
    )
    p3aa, p3sp = p3_i["all_atom"]["scales"]["h_A5_living"], p3_i["single_sphere"]["scales"]["h_A5_living"]
    g_e4b = bool(
        p3aa["rho"] is not None and p3sp["rho"] is not None
        and p3aa["rho"] > 0.35 and p3_i["all_atom"]["perm_p"] <= 0.05 and p3aa["rho"] > p3sp["rho"]
        and all(p3aa["by_pdb"][pid] is not None and p3aa["by_pdb"][pid] > 0.0 for pid in PANEL_3_PIDS)
    )
    p10aa, p10sp = p10_i["all_atom"]["scales"]["h_A5_living"], p10_i["single_sphere"]["scales"]["h_A5_living"]
    p10a3 = p10_i["all_atom"]["scales"]["h_A3_living"]
    g_e4c = bool(
        p10aa["rho"] is not None and p10aa["partial"] is not None and p10sp["rho"] is not None and p10a3["rho"] is not None
        and p10aa["rho"] >= 0.45 and p10_i["all_atom"]["perm_p"] <= 0.01 and p10aa["partial"] >= 0.35
        and p10aa["rho"] > p10sp["rho"] and p10aa["rho"] > p10a3["rho"]
        and all(p10aa["by_pdb"][pid] is not None and p10aa["by_pdb"][pid] > 0.20 for pid in PANEL_10_PIDS)
    )
    re_gates = {
        "gate_E1_iefpcm_spheres_immiscibility_clr": g_e1,
        "gate_E2_unconditional_nonpos_e3_mesh_qm": g_e2,
        "gate_E3_rw1988_repeat_and_proline_context": g_e3,
        "gate_E4a_repeat_protein_nonregression": g_e4a,
        "gate_E4b_3pdb_allatom_intervention": g_e4b,
        "gate_E4c_blind_10pdb_globular_burial": g_e4c,
        "gate_E4_protein_burial_and_transfer": bool(g_e4a and g_e4b and g_e4c),
    }
    for gk, gv in re_gates.items():
        assert summ["gates"][gk] == gv, f"Gate parity mismatch on {gk}: summary={summ['gates'][gk]} vs indep={gv}"

    return {
        "ok": True, "git_head": src["git"]["head"], "git_branch": src["git"]["branch"], "git_dirty": git_dirty,
        "bundle_sha256": re_bundle, "n_files_verified": len(files),
        "n_upstream_pins_verified": len(UPSTREAM_PINS), "n_manifest_files_verified": len(src["manifest"]),
        "n_named_arms_verified": len(indep_arms), "n_pdb_structures_verified": len(PANEL_3_PIDS) + len(PANEL_10_PIDS),
        "n_shuffled_perms_regenerated": 200,
        "max_b1_err": max_b1_err, "max_b2_err": max_b2_err, "max_b3_err": max_b3_err,
        "gates": {k: v for k, v in summ["gates"].items() if k.startswith("gate_")},
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Standalone independent verifier for Rung 31 Stage A.5")
    ap.add_argument("out_dir", nargs="?", type=Path, default=REPO_ROOT / "docs/audits/dielectric-burial-bridge")
    ap.add_argument("--allow-dirty", action="store_true")
    args = ap.parse_args()
    res = verify_dir(args.out_dir, allow_dirty=args.allow_dirty)
    print("CHECK PASS:", json.dumps(res, sort_keys=True))


if __name__ == "__main__":
    main()

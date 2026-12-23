"""100% standalone independent verifier for Rung 31 Stage A.4 (Oil->Water Transfer Cycle).

Zero imports from Tools/oil_water_transfer.py, Tools/hydration_zero_point.py,
Tools/whole_shell_hydration.py, Tools/amino_chemistry.py, or Tools/tip_coarse.py.
Independently recomputes and asserts (< 1e-11) every decision-bearing quantity:
  1. All 5 output JSON SHA-256 sidecars, all 14 immutable upstream input SHA-256 pins,
     all 39 manifested files on disk, pre_run_bundle_sha256, and clean Git status.
  2. Block 1 (living & frozen): independent Stokes analytical V_vdW/A_vdW/H_vdW/chi +
     closure on H2O and chair C6H12, f_rel, all 12 element-{C,H} pair force balances,
     both primary and unscaled (f_rel=1) CS zero-pressure EOS roots, living vs frozen
     curved CliffordCLR oil network (all 3 RK4 ODEs + 5 curved radii), and pure 2-solvent
     immiscibility (H2O and C6H12 in Stage A.3 water vs Stage A.4 oil).
  3. Block 2 (living & frozen): independent oil cavity/TT-vdW/R6-GB + oil->water transfer
     across all 22 species, both ablations (K_vdW Born & f_rel=1.0), full E(3) + 4096-ray
     oil quadrature convergence on all 22 living species, Born monotonicity margins,
     all RW1988 N14 metrics + nulls, 4 ion separations, gamma_oil->water^A4, and h_A4.
  4. Block 3A: independent locked virtual CB + analytical per-AA side-chain SASA across
     all 3 natives and 144 decoys (living & frozen), all 12 named arms (including
     clipping-only aromatic/sulfur isolation arm) across static recognition AND native/
     compact/extended breathing, exact Stage A / A.2 / A.3 regression anchors (< 1e-11),
     and BOTH 200-seed regenerated shuffled nulls.
  5. Block 3B: independent PDB parsing of 1LE1, 1L2Y, 1FSD, all 54 non-GLY analytical
     fractional burials, pooled + per-PDB + size-residualized partial Spearman across all
     4 scales (h_A4, h_A3, h_A2, h_A), and all 200 regenerated unseen AA-weight shuffles.
  6. Independent Gate D1-D4 evaluation strictly from checker-computed quantities.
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
from scipy.optimize import brentq
from scipy.spatial import ConvexHull
from scipy.special import i0, i1
from scipy.stats import rankdata, spearmanr

REPO_ROOT = Path(__file__).resolve().parent.parent
T_PHYS_K = 310.0
KB_KCAL_PER_MOL_K = 0.00198720425864083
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
CURVED_RADII_OIL_TEST = (3.5, 5.0, 7.5, 12.0, 16.0)
UNSEEN_PDB_IDS = ("1le1", "1l2y", "1fsd")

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
    "docs/audits/amino-chemistry/block1_atoms.json":
        "7e77e6165660ba1600f8510f43f29b8e934f3f8d2b06680e23d10e4941daa9e6",
    "docs/audits/amino-chemistry/block2_water.json":
        "ca36e5cab71157f61d5d9cf2a99e5a86fc4ccd47bb6d0de3c889c8476241c74f",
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


RAYS_2048, RAYS_4096 = _fib(2048), _fib(4096)
GL_D_2048, GL_W_2048 = _gl(64, 32)
GL_D_4096, GL_W_4096 = _gl(128, 32)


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


def tt_pair_fb(pair_rec: Dict[str, Any]) -> Dict[str, float]:
    c6 = float(pair_rec["C6_au"]) * C6_AU_TO_KCAL_A6
    b = float(pair_rec["b_ov_inv_bohr"]) / BOHR_TO_ANG
    rc = float(pair_rec["R_contact_ang"])
    x = b * rc
    f6 = _f6(x)
    df6 = math.exp(-x) * (x ** 6) / 720.0
    a_ex = (c6 / (b * (rc ** 7))) * (6.0 * f6 - x * df6)
    a_pref = a_ex * math.exp(x)
    up = -b * a_ex + c6 * (6.0 * f6 / (rc ** 7) - b * df6 / (rc ** 6))
    return {
        "b_ang_inv": b, "R_contact_ang": rc, "x_c": x,
        "C6_kcal_A6": c6, "A_kcal": a_pref,
        "E_rep_contact_kcal": a_ex,
        "E_disp_contact_kcal": -c6 * f6 / (rc ** 6),
        "U_contact_kcal": a_ex - c6 * f6 / (rc ** 6),
        "U_prime_contact": up,
    }


def _solve_clr_eq(c: float, r: float = 6.0) -> float:
    if c * r <= 4.0:
        return 0.0
    lo, hi = 1e-9, max(1.0, c * r)
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if c * float(i1(mid) / i0(mid)) - 2.0 * mid / r > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _clr_V(k: float, c: float, r: float = 6.0) -> float:
    return (k * k) / r - c * math.log(float(i0(k)))


def _rk4_clr(k0: float, c_target: float, lam: float, r: float = 6.0, dt: float = 0.5, steps: int = 400) -> Dict[str, float]:
    k = float(k0)
    f_prev = lam * _clr_V(k, c_target, r)
    max_df = -1e9
    for _ in range(steps):
        d1 = c_target * float(i1(k) / i0(k)) - 2.0 * k / r
        k2a = max(0.0, k + 0.5 * dt * d1)
        d2 = c_target * float(i1(k2a) / i0(k2a)) - 2.0 * k2a / r
        k3a = max(0.0, k + 0.5 * dt * d2)
        d3 = c_target * float(i1(k3a) / i0(k3a)) - 2.0 * k3a / r
        k4a = max(0.0, k + dt * d3)
        d4 = c_target * float(i1(k4a) / i0(k4a)) - 2.0 * k4a / r
        k = max(0.0, k + (dt / 6.0) * (d1 + 2.0 * d2 + 2.0 * d3 + d4))
        f_now = lam * _clr_V(k, c_target, r)
        max_df = max(max_df, f_now - f_prev)
        f_prev = f_now
    return {"k_start": float(k0), "k_end": float(k), "f_end": float(f_prev), "max_step_dF": float(max_df)}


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
    C = C[keep]
    R = R[keep]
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
    ts = [
        tuple(sorted(int(v) for v in smp))
        for smp, eq in zip(hull.simplices, hull.equations)
        if (n not in smp) and (eq[-2] < -1e-12)
    ]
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


def _choose_stereo_pole(U: np.ndarray, CA: np.ndarray) -> np.ndarray:
    m = len(CA)
    best_gap = -1.0
    N_pole = U[0].copy()
    for qi in range(m):
        cand = U[qi]
        gap = float(np.min(np.abs(U @ cand - CA)))
        if gap > best_gap:
            best_gap, N_pole = gap, cand.copy()
    if best_gap < 5e-2:
        for qi in range(m):
            u0 = U[qi]
            ref = np.array([1.0, 0.0, 0.0]) if abs(u0[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
            e1 = np.cross(u0, ref)
            e1 /= np.linalg.norm(e1)
            e2 = np.cross(u0, e1)
            a0 = math.acos(float(CA[qi]))
            for st in range(1, 64):
                ra = min(0.5 * a0, 0.05 * (st / 8.0))
                ph = st * 2.399963229728653
                cand = math.cos(ra) * u0 + math.sin(ra) * (math.cos(ph) * e1 + math.sin(ph) * e2)
                cand /= np.linalg.norm(cand)
                if float(cand @ u0) <= float(CA[qi]) + 1e-5:
                    continue
                gap = float(np.min(np.abs(U @ cand - CA)))
                if gap > best_gap:
                    best_gap, N_pole = gap, cand
                if best_gap > 0.15:
                    break
            if best_gap > 0.15:
                break
        if best_gap < 5e-2:
            gd = math.pi * (3.0 - math.sqrt(5.0))
            for k in range(256):
                z = 1.0 - 2.0 * (k + 0.5) / 256.0
                r_xy = math.sqrt(max(0.0, 1.0 - z * z))
                cand = np.array([r_xy * math.cos(gd * k), r_xy * math.sin(gd * k), z])
                dots = U @ cand
                if np.any(dots > CA + 1e-5):
                    gap = float(np.min(np.abs(dots - CA)))
                    if gap > best_gap:
                        best_gap, N_pole = gap, cand
    return N_pole


def exact_minkowski_V_A_H(C: np.ndarray, R: np.ndarray) -> Tuple[float, float, float, int, float]:
    C = np.asarray(C, dtype=np.float64)
    R = np.asarray(R, dtype=np.float64)
    chi = exact_euler(C, R)
    keep = []
    for i in range(len(R)):
        if not any(float(np.linalg.norm(C[i] - C[j])) < 1e-12 and abs(float(R[i] - R[j])) < 1e-12 for j in range(i)):
            keep.append(i)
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
        dudt = (
            (2.0 * dxm * invd - 2.0 * xm * dr2 * invd * invd) * ex
            + (2.0 * dym * invd - 2.0 * ym * dr2 * invd * invd) * ey
            + (2.0 * dr2 * invd * invd) * npole
        )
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
        N_pole = _choose_stereo_pole(U, CA)
        ref = np.array([1.0, 0.0, 0.0]) if abs(N_pole[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        ex = np.cross(N_pole, ref)
        ex /= np.linalg.norm(ex)
        ey = np.cross(N_pole, ex)
        ux, uy, uz = U @ ex, U @ ey, U @ N_pole
        Dj = CA - uz
        a, b_c, rho, is_out = ux / Dj, uy / Dj, SA / np.abs(Dj), Dj < 0.0
        om = 0.0
        mi = np.zeros(3)
        for j in range(m):
            aj, bj, rj, sj, cj = float(a[j]), float(b_c[j]), float(rho[j]), float(SA[j]), float(CA[j])
            blocked, fb = [], False
            for k in range(m):
                if k == j:
                    continue
                ak, bk, rk = float(a[k]), float(b_c[k]), float(rho[k])
                dist = math.hypot(ak - aj, bk - bj)
                if not is_out[k]:
                    if dist >= rj + rk - 1e-13:
                        continue
                    if dist + rj <= rk + 1e-13:
                        fb = True
                        break
                    if dist + rk <= rj + 1e-13:
                        continue
                    g = math.acos(max(-1.0, min(1.0, (rj * rj + dist * dist - rk * rk) / (2.0 * rj * dist))))
                    p = math.atan2(bk - bj, ak - aj)
                    lo, hi = p - g, p + g
                else:
                    if dist + rj <= rk - 1e-13:
                        continue
                    if dist >= rj + rk - 1e-13 or dist + rk <= rj + 1e-13:
                        fb = True
                        break
                    g = math.acos(max(-1.0, min(1.0, (rj * rj + dist * dist - rk * rk) / (2.0 * rj * dist))))
                    p = math.atan2(bk - bj, ak - aj)
                    lo, hi = p + g, p - g + TWO_PI
                lm, sp = lo % TWO_PI, hi - lo
                if sp >= TWO_PI - 1e-13:
                    fb = True
                    break
                if sp <= 1e-13:
                    continue
                if lm + sp <= TWO_PI:
                    blocked.append((lm, lm + sp))
                else:
                    blocked.append((lm, TWO_PI))
                    blocked.append((0.0, lm + sp - TWO_PI))
            if fb:
                continue
            sgn = 1.0 if is_out[j] else -1.0
            beta = math.acos(max(-1.0, min(1.0, (Ri * Ri + float(rn[j]) ** 2 - float(d[j]) ** 2) / (2.0 * Ri * float(rn[j])))))
            if not blocked:
                da, dl = _stereo_arc(aj, bj, rj, sj, 0.0, TWO_PI)
                om += sgn * da
                H_seam -= 0.25 * beta * Ri * dl
                mi += stokes_arc(U[j], cj, sj, aj, bj, rj, 0.0, TWO_PI, dl, ex, ey, N_pole)
                continue
            blocked.sort()
            merged = [list(blocked[0])]
            for lo, hi in blocked[1:]:
                if lo <= merged[-1][1] + 1e-13:
                    merged[-1][1] = max(merged[-1][1], hi)
                else:
                    merged.append([lo, hi])
            cur = 0.0
            for lo, hi in merged:
                if lo > cur + 1e-13:
                    da, dl = _stereo_arc(aj, bj, rj, sj, cur, lo)
                    om += sgn * da
                    H_seam -= 0.25 * beta * Ri * dl
                    mi += stokes_arc(U[j], cj, sj, aj, bj, rj, cur, lo, dl, ex, ey, N_pole)
                cur = max(cur, hi)
            if cur < TWO_PI - 1e-13:
                da, dl = _stereo_arc(aj, bj, rj, sj, cur, TWO_PI)
                om += sgn * da
                H_seam -= 0.25 * beta * Ri * dl
                mi += stokes_arc(U[j], cj, sj, aj, bj, rj, cur, TWO_PI, dl, ex, ey, N_pole)
        om = max(0.0, min(4.0 * math.pi, om))
        A_tot += Ri * Ri * om
        H_sph += Ri * om
        V_tot += ((Ri ** 3) * om + (Ri ** 2) * float(np.dot(ci, mi))) / 3.0
        cl_vec += (Ri ** 2) * mi
    return V_tot, A_tot, H_sph + H_seam, chi, float(np.linalg.norm(cl_vec))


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


def _ray_grid(is_col: bool, n_rays: int) -> Tuple[np.ndarray, np.ndarray]:
    if n_rays == 2048:
        return (GL_D_2048, GL_W_2048) if is_col else (RAYS_2048, np.full(2048, 1.0 / 2048.0))
    if n_rays == 4096:
        return (GL_D_4096, GL_W_4096) if is_col else (RAYS_4096, np.full(4096, 1.0 / 4096.0))
    raise ValueError(f"Unsupported n_rays={n_rays}")


def ray_born_r6(xyz: np.ndarray, radii: np.ndarray, idx: int, n_rays: int = 2048) -> Tuple[float, float]:
    n = len(radii)
    Ri = float(radii[idx])
    if n == 1:
        return Ri, Ri
    Q, is_col = intrinsic_frame(xyz, idx)
    bd, wts = _ray_grid(is_col, n_rays)
    dirs = bd @ Q.T
    others = [j for j in range(n) if j != idx]
    rel = xyz[others] - xyz[idx][None, :]
    r_o = radii[others]
    proj = dirs @ rel.T
    rel_sq = np.sum(rel * rel, axis=1)[None, :]
    disc = proj * proj - (rel_sq - (r_o * r_o)[None, :])
    hit = disc > 0.0
    sd = np.sqrt(np.maximum(0.0, disc))
    rlo = proj - sd
    rhi = proj + sd
    valid = hit & (rhi > Ri + 1e-13)
    a4 = a6 = 0.0
    for m in range(len(dirs)):
        wm = float(wts[m])
        ks = np.flatnonzero(valid[m])
        if len(ks) == 0:
            a4 += wm / Ri
            a6 += wm / (Ri ** 3)
            continue
        cur = Ri
        for lo, hi in sorted((max(Ri, float(rlo[m, k])), float(rhi[m, k])) for k in ks):
            if lo > cur + 1e-13:
                a4 += wm * (1.0 / cur - 1.0 / lo)
                a6 += wm * (1.0 / (cur ** 3) - 1.0 / (lo ** 3))
            if hi > cur:
                cur = hi
        a4 += wm / cur
        a6 += wm / (cur ** 3)
    return 1.0 / a4, a6 ** (-1.0 / 3.0)


def ray_tt(xyz: np.ndarray, radii: np.ndarray, idx: int, b1: float, b2: float, n_rays: int = 2048) -> Tuple[float, float, float, float]:
    n = len(radii)
    Ri = float(radii[idx])
    if n == 1:
        return 4 * math.pi * w6_tail(b1, Ri), 4 * math.pi * w6_tail(b2, Ri), 4 * math.pi * e2_tail(b1, Ri), 4 * math.pi * e2_tail(b2, Ri)
    Q, is_col = intrinsic_frame(xyz, idx)
    bd, wts = _ray_grid(is_col, n_rays)
    dirs = bd @ Q.T
    others = [j for j in range(n) if j != idx]
    rel = xyz[others] - xyz[idx][None, :]
    r_o = radii[others]
    proj = dirs @ rel.T
    rel_sq = np.sum(rel * rel, axis=1)[None, :]
    disc = proj * proj - (rel_sq - (r_o * r_o)[None, :])
    hit = disc > 0.0
    sd = np.sqrt(np.maximum(0.0, disc))
    rlo = proj - sd
    rhi = proj + sd
    valid = hit & (rhi > Ri + 1e-13)
    w1_0, w2_0, e1_0, e2_0 = w6_tail(b1, Ri), w6_tail(b2, Ri), e2_tail(b1, Ri), e2_tail(b2, Ri)
    s1 = s2 = r1 = r2 = 0.0
    for m in range(len(dirs)):
        wm = 4.0 * math.pi * float(wts[m])
        ks = np.flatnonzero(valid[m])
        if len(ks) == 0:
            s1 += wm * w1_0
            s2 += wm * w2_0
            r1 += wm * e1_0
            r2 += wm * e2_0
            continue
        cur = Ri
        for lo, hi in sorted((max(Ri, float(rlo[m, k])), float(rhi[m, k])) for k in ks):
            if lo > cur + 1e-13:
                s1 += wm * (w6_tail(b1, cur) - w6_tail(b1, lo))
                s2 += wm * (w6_tail(b2, cur) - w6_tail(b2, lo))
                r1 += wm * (e2_tail(b1, cur) - e2_tail(b1, lo))
                r2 += wm * (e2_tail(b2, cur) - e2_tail(b2, lo))
            if hi > cur:
                cur = hi
        s1 += wm * w6_tail(b1, cur)
        s2 += wm * w6_tail(b2, cur)
        r1 += wm * e2_tail(b1, cur)
        r2 += wm * e2_tail(b2, cur)
    return s1, s2, r1, r2


def tip_coarse_cb(bb: np.ndarray) -> np.ndarray:
    """Exact virtual CB placement matching locked Tools/tip_coarse.py (110.5 deg / -122.68 deg)."""
    bb = np.asarray(bb, dtype=np.float64)
    n_at, ca, carbon = bb[:, 0], bb[:, 1], bb[:, 2]

    def _u(v: np.ndarray) -> np.ndarray:
        return v / np.sqrt(np.sum(v * v, axis=-1, keepdims=True))

    u = _u(n_at - ca)
    v = _u(carbon - ca)
    z = _u(np.cross(u, v))
    tangent = _u(v - u * np.sum(v * u, axis=-1, keepdims=True))
    opening = math.radians(110.5)
    offset = math.radians(-122.68)
    ray = _u(u * math.cos(opening) + (tangent * math.cos(offset) - z * math.sin(offset)) * math.sin(opening))
    ray[0] = -0.57735026919 * _u(u[0] + v[0]) + 0.81649658093 * z[0]
    ray[0] = _u(ray[0])
    return ca + ray * 1.53


def exposed_solid_angle(ci: np.ndarray, Ri: float, cn: np.ndarray, rn: np.ndarray) -> float:
    if len(rn) == 0:
        return 4.0 * math.pi
    dv = cn - ci[None, :]
    d = np.sqrt(np.sum(dv * dv, axis=1))
    if np.any(d + Ri <= rn + 1e-12):
        return 0.0
    keep = (d > 1e-12) & (d < Ri + rn - 1e-12) & (d + rn > Ri + 1e-12)
    if not np.any(keep):
        return 4.0 * math.pi
    dv, d, rn = dv[keep], d[keep], rn[keep]
    U = dv / d[:, None]
    CA = np.clip((Ri * Ri + d * d - rn * rn) / (2.0 * Ri * d), -1.0, 1.0)
    uniq = []
    for idx in range(len(CA)):
        if not any(float(np.dot(U[idx], U[u])) > 1.0 - 1e-12 and abs(float(CA[idx] - CA[u])) < 1e-11 for u in uniq):
            uniq.append(idx)
    U, CA = U[uniq], CA[uniq]
    SA = np.sqrt(np.maximum(0.0, 1.0 - CA * CA))
    m = len(CA)
    if m == 1:
        return 2.0 * math.pi * (1.0 + float(CA[0]))
    N_pole = U[0].copy()
    best_gap = float(np.min(np.abs(U @ N_pole - CA)))
    if best_gap < 1e-2:
        u0 = U[0]
        ref0 = np.array([1.0, 0.0, 0.0]) if abs(u0[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        e1 = np.cross(u0, ref0)
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(u0, e1)
        a0 = math.acos(float(CA[0]))
        for step in range(1, 64):
            ra = min(0.5 * a0, 0.05 * (step / 8.0))
            ph = step * 2.399963229728653
            cand = math.cos(ra) * u0 + math.sin(ra) * (math.cos(ph) * e1 + math.sin(ph) * e2)
            cand /= np.linalg.norm(cand)
            if float(cand @ u0) <= float(CA[0]) + 1e-5:
                continue
            gp = float(np.min(np.abs(U @ cand - CA)))
            if gp > best_gap:
                best_gap, N_pole = gp, cand
            if best_gap > 5e-2:
                break
        if best_gap < 1e-4:
            gd = math.pi * (3.0 - math.sqrt(5.0))
            for k in range(256):
                z = 1.0 - 2.0 * (k + 0.5) / 256.0
                r_xy = math.sqrt(max(0.0, 1.0 - z * z))
                cand = np.array([r_xy * math.cos(gd * k), r_xy * math.sin(gd * k), z])
                dots = U @ cand
                if np.any(dots > CA + 1e-5):
                    gp = float(np.min(np.abs(dots - CA)))
                    if gp > best_gap:
                        best_gap, N_pole = gp, cand
    ref = np.array([1.0, 0.0, 0.0]) if abs(N_pole[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
    ex = np.cross(N_pole, ref)
    ex /= np.linalg.norm(ex)
    ey = np.cross(N_pole, ex)
    ux, uy, uz = U @ ex, U @ ey, U @ N_pole
    Dj = CA - uz
    a, b_c, rho, is_out = ux / Dj, uy / Dj, SA / np.abs(Dj), Dj < 0.0
    TWO_PI = 2.0 * math.pi
    om = 0.0
    for j in range(m):
        aj, bj, rj, sj = float(a[j]), float(b_c[j]), float(rho[j]), float(SA[j])
        blocked, fb = [], False
        for k in range(m):
            if k == j:
                continue
            ak, bk, rk = float(a[k]), float(b_c[k]), float(rho[k])
            dist = math.hypot(ak - aj, bk - bj)
            if not is_out[k]:
                if dist >= rj + rk - 1e-13:
                    continue
                if dist + rj <= rk + 1e-13:
                    fb = True
                    break
                if dist + rk <= rj + 1e-13:
                    continue
                g = math.acos(max(-1.0, min(1.0, (rj * rj + dist * dist - rk * rk) / (2.0 * rj * dist))))
                p = math.atan2(bk - bj, ak - aj)
                lo, hi = p - g, p + g
            else:
                if dist + rj <= rk - 1e-13:
                    continue
                if dist >= rj + rk - 1e-13 or dist + rk <= rj + 1e-13:
                    fb = True
                    break
                g = math.acos(max(-1.0, min(1.0, (rj * rj + dist * dist - rk * rk) / (2.0 * rj * dist))))
                p = math.atan2(bk - bj, ak - aj)
                lo, hi = p + g, p - g + TWO_PI
            lm, sp = lo % TWO_PI, hi - lo
            if sp >= TWO_PI - 1e-13:
                fb = True
                break
            if sp <= 1e-13:
                continue
            if lm + sp <= TWO_PI:
                blocked.append((lm, lm + sp))
            else:
                blocked.append((lm, TWO_PI))
                blocked.append((0.0, lm + sp - TWO_PI))
        if fb:
            continue
        sgn = 1.0 if is_out[j] else -1.0
        if not blocked:
            om += sgn * _stereo_arc(aj, bj, rj, sj, 0.0, TWO_PI)[0]
            continue
        blocked.sort()
        merged = [list(blocked[0])]
        for lo, hi in blocked[1:]:
            if lo <= merged[-1][1] + 1e-13:
                merged[-1][1] = max(merged[-1][1], hi)
            else:
                merged.append([lo, hi])
        cur = 0.0
        for lo, hi in merged:
            if lo > cur + 1e-13:
                om += sgn * _stereo_arc(aj, bj, rj, sj, cur, lo)[0]
            cur = max(cur, hi)
        if cur < TWO_PI - 1e-13:
            om += sgn * _stereo_arc(aj, bj, rj, sj, cur, TWO_PI)[0]
    return max(0.0, min(4.0 * math.pi, om))


def protein_sasa_by_aa_indep(aa_codes: np.ndarray, bb: np.ndarray, atom_arm: Dict[str, Any], sc_rad: np.ndarray) -> np.ndarray:
    n = len(aa_codes)
    cbs = tip_coarse_cb(bb)
    r_w = float(atom_arm["elements"]["8"]["R_vdW_ang"])
    r_bb = [float(atom_arm["elements"][z]["R_vdW_ang"]) for z in ("7", "6", "6", "8")]
    C_l, R_l, K_l, RI_l = [], [], [], []
    for i in range(n):
        for j in range(4):
            C_l.append(bb[i, j])
            R_l.append(r_bb[j] + r_w)
            K_l.append(j)
            RI_l.append(i)
        code = int(aa_codes[i])
        if code != 5:
            C_l.append(cbs[i])
            R_l.append(float(sc_rad[code]) + r_w)
            K_l.append(4)
            RI_l.append(i)
    C = np.asarray(C_l)
    R = np.asarray(R_l)
    K = np.asarray(K_l)
    RI = np.asarray(RI_l)
    dm = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1))
    out = np.zeros(20, dtype=np.float64)
    m = len(C)
    for a in range(m):
        if K[a] != 4:
            continue
        nbrs = np.flatnonzero((dm[a] < (R[a] + R)) & (np.arange(m) != a))
        out[int(aa_codes[RI[a]])] += (float(R[a]) ** 2) * exposed_solid_angle(C[a], float(R[a]), C[nbrs], R[nbrs])
    return out


def _eval_mol_oil_indep(
    elems: List[str], xyz: np.ndarray, q: np.ndarray,
    el: Dict[str, Any], fb_oil: Dict[str, Dict[str, float]],
    rho_ch2: float, f_scale: float, r_c: float,
    c0: float, c1: float, gamma_o: float, eps_o: float,
    born_offset: float, n_rays: int = 2048,
) -> Dict[str, Any]:
    r_v = np.array([float(el[s]["R_vdW_ang"]) for s in elems], dtype=np.float64)
    vv, av, hv, chiv, cl = exact_minkowski_V_A_H(xyz, r_v)
    wcav = c0 * float(chiv) + c1 * hv + gamma_o * av
    rsas = r_v + r_c
    dd = dr = 0.0
    for i_a, sym in enumerate(elems):
        pc, ph = fb_oil[f"{sym}-C"], fb_oil[f"{sym}-H"]
        idc, idh, irc, irh = ray_tt(xyz, rsas, i_a, pc["b_ang_inv"], ph["b_ang_inv"], n_rays=n_rays)
        dd -= rho_ch2 * f_scale * (pc["C6_kcal_A6"] * idc + 2.0 * ph["C6_kcal_A6"] * idh)
        dr += rho_ch2 * f_scale * (pc["A_kcal"] * irc + 2.0 * ph["A_kcal"] * irh)
    r_born = r_v + born_offset
    bcfa = np.zeros(len(elems), dtype=np.float64)
    br6 = np.zeros(len(elems), dtype=np.float64)
    for i_a in range(len(elems)):
        bcfa[i_a], br6[i_a] = ray_born_r6(xyz, r_born, i_a, n_rays=n_rays)
    pref_o = -0.5 * (1.0 - 1.0 / eps_o) * COULOMB_KCAL_ANG
    de = 0.0
    for i_a in range(len(elems)):
        if float(q[i_a]) == 0.0:
            continue
        for j_a in range(len(elems)):
            if float(q[j_a]) == 0.0:
                continue
            r2 = float(np.sum((xyz[i_a] - xyz[j_a]) ** 2))
            bb = br6[i_a] * br6[j_a]
            de += pref_o * float(q[i_a]) * float(q[j_a]) / math.sqrt(r2 + bb * math.exp(-r2 / (4.0 * bb)))
    return {
        "V_vdW_A3": vv, "A_vdW_A2": av, "H_vdW_A": hv, "chi_vdW": chiv, "stokes_closure_norm": cl,
        "W_cav_oil_kcal": wcav, "dG_disp_oil_kcal": dd, "dG_rep_oil_kcal": dr,
        "dG_vdW_oil_kcal": dd + dr, "dG_elec_oil_kcal": de, "dG_vap_to_oil_kcal": wcav + dd + dr + de,
        "born_radii_CFA_oil_ang": bcfa, "born_radii_R6_oil_ang": br6,
        "min_B_R6_oil_minus_R_born_ang": float(np.min(br6 - r_born)),
        "min_B_CFA_oil_minus_B_R6_oil_ang": float(np.min(bcfa - br6)),
    }


def _safe_spearman(x: np.ndarray, y: np.ndarray) -> Tuple[Optional[float], Optional[float]]:
    if float(np.std(x)) < 1e-15 or float(np.std(y)) < 1e-15:
        return None, None
    sr = spearmanr(x, y)
    return float(sr.statistic), float(sr.pvalue)


def _partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> Optional[float]:
    if float(np.std(x)) < 1e-15 or float(np.std(y)) < 1e-15:
        return None
    rx = rankdata(x).astype(np.float64)
    ry = rankdata(y).astype(np.float64)
    rz = rankdata(z).astype(np.float64)
    rz_c = rz - np.mean(rz)
    denom = float(np.dot(rz_c, rz_c))
    if denom < 1e-15:
        return float(np.corrcoef(rx, ry)[0, 1])
    rx_res = (rx - np.mean(rx)) - (float(np.dot(rx - np.mean(rx), rz_c)) / denom) * rz_c
    ry_res = (ry - np.mean(ry)) - (float(np.dot(ry - np.mean(ry), rz_c)) / denom) * rz_c
    nx, ny = float(np.linalg.norm(rx_res)), float(np.linalg.norm(ry_res))
    if nx < 1e-15 or ny < 1e-15:
        return None
    return float(np.dot(rx_res, ry_res) / (nx * ny))


def _rw_metrics_indep(vals: List[float], exp: List[float]) -> Dict[str, float]:
    sr = spearmanr(vals, exp)
    res = [v - e for v, e in zip(vals, exp)]
    return {
        "spearman_rho": float(sr.statistic),
        "spearman_p": float(sr.pvalue),
        "mae_kcal": float(fmean(abs(r) for r in res)),
        "mean_signed_residual_kcal": float(fmean(res)),
        "min_residual_kcal": float(min(res)),
        "max_residual_kcal": float(max(res)),
    }


def _solve_eos_indep(
    el: Dict[str, Any], fb_oil: Dict[str, Dict[str, float]],
    cyc_elems: List[str], cyc_xyz: np.ndarray, vc: float, r_cyc: float, f_scale: float, kbt: float,
) -> Dict[str, float]:
    rc = float(el["C"]["R_vdW_ang"])
    c_r = np.array([float(el[s]["R_vdW_ang"]) for s in cyc_elems], dtype=np.float64)
    rsas = c_r + rc
    id_s = ir_s = 0.0
    for i_a, sym in enumerate(cyc_elems):
        pc, ph = fb_oil[f"{sym}-C"], fb_oil[f"{sym}-H"]
        idc, idh, irc, irh = ray_tt(cyc_xyz, rsas, i_a, pc["b_ang_inv"], ph["b_ang_inv"], n_rays=2048)
        id_s -= pc["C6_kcal_A6"] * idc + 2.0 * ph["C6_kcal_A6"] * idh
        ir_s += pc["A_kcal"] * irc + 2.0 * ph["A_kcal"] * irh
    i_self = id_s + ir_s
    a_cyc = -3.0 * f_scale * i_self
    rhs = a_cyc / (kbt * vc)
    g_cs = lambda y: (1.0 + y + y * y - y ** 3) / (y * ((1.0 - y) ** 3))
    y_cyc = float(brentq(lambda y: g_cs(y) - rhs, 0.25, 0.85, xtol=1e-15, rtol=1e-15))
    cs_res = abs(g_cs(y_cyc) - rhs)
    rho_cyc = y_cyc / vc
    rho_ch2 = 6.0 * rho_cyc
    dh_vap = a_cyc * rho_cyc + kbt
    alpha_free = (float(el["C"]["alpha_kw_au"]) + 2.0 * float(el["H"]["alpha_kw_au"])) * (BOHR_TO_ANG ** 3)
    alpha_eff = f_scale * alpha_free
    phi_o = (4.0 * math.pi / 3.0) * rho_ch2 * alpha_eff
    eps_o = (1.0 + 2.0 * phi_o) / (1.0 - phi_o)
    c0_o = -kbt * math.log(1.0 - y_cyc)
    c1_o = 3.0 * y_cyc * kbt / (4.0 * math.pi * (1.0 - y_cyc) * r_cyc)
    zr = y_cyc / (1.0 - y_cyc)
    g_o = (kbt / (4.0 * math.pi * r_cyc * r_cyc)) * (3.0 * zr + 4.5 * zr * zr)
    return {
        "f_scale": f_scale,
        "I_self_disp_raw_kcal_A3": id_s, "I_self_rep_raw_kcal_A3": ir_s, "I_self_raw_kcal_A3": i_self,
        "a_cyc_kcal_A3": a_cyc, "eos_rhs_dimensionless": rhs,
        "y_cyc_packing": y_cyc, "cs_eos_residual": cs_res,
        "rho_cyc_A_inv3": rho_cyc, "rho_CH2_A_inv3": rho_ch2, "dH_vap_kcal": dh_vap,
        "alpha_CH2_free_A3": alpha_free, "alpha_CH2_eff_A3": alpha_eff,
        "phi_CM_oil": phi_o, "eps_oil": eps_o, "n_optical_oil": math.sqrt(eps_o),
        "spt_c0_oil_kcal": c0_o, "spt_c1_oil_kcal_per_A": c1_o,
        "gamma_oil_SPT_kcal_per_A2": g_o, "gamma_oil_SPT_mN_per_m": g_o * KCAL_A2_TO_MN_M,
    }


def _check_opt_float(got: Optional[float], rec: Optional[float]) -> float:
    if got is None or rec is None:
        assert got is None and rec is None, f"Optional float mismatch: {got} vs {rec}"
        return 0.0
    return abs(float(got) - float(rec))


def verify_dir(out_dir: Path, allow_dirty: bool = False) -> Dict[str, Any]:
    files = ["source.json", "block1_oil_eos.json", "block2_oil_water_aa.json", "block3_transfer.json", "summary.json"]
    for name in files:
        p = out_dir / name
        sp = out_dir / f"{name}.sha256"
        assert p.exists() and sp.exists(), f"Missing {name} or sidecar"
        expected = sp.read_text(encoding="utf-8").strip().split()[0]
        got = sha256_file(p)
        assert got == expected, f"SHA mismatch on {name}"

    src = json.loads((out_dir / "source.json").read_text(encoding="utf-8"))
    b1 = json.loads((out_dir / "block1_oil_eos.json").read_text(encoding="utf-8"))
    b2 = json.loads((out_dir / "block2_oil_water_aa.json").read_text(encoding="utf-8"))
    b3 = json.loads((out_dir / "block3_transfer.json").read_text(encoding="utf-8"))
    summ = json.loads((out_dir / "summary.json").read_text(encoding="utf-8"))

    git_dirty = bool(src["git"]["dirty"])
    if not allow_dirty:
        assert not git_dirty, f"Sealed source.json reports dirty Git working tree: {src['git']}"

    for rel, expected in UPSTREAM_PINS.items():
        assert sha256_file(REPO_ROOT / rel) == expected, f"Upstream pin mismatch: {rel}"
        assert src["manifest"].get(rel) == expected, f"Manifest pin mismatch: {rel}"
    for rel, m_sha in src["manifest"].items():
        assert sha256_file(REPO_ROOT / rel) == m_sha, f"Manifest file drifted on disk: {rel}"
    re_bundle = sha256_bytes((json.dumps(src["manifest"], indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8"))
    assert re_bundle == src["pre_run_bundle_sha256"] == summ["pre_run_bundle_sha256"], "Bundle SHA mismatch"

    b1_sa = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text(encoding="utf-8"))
    b2_sa = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block2_water.json").read_text(encoding="utf-8"))
    b4_sa = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block4_amino_acids.json").read_text(encoding="utf-8"))
    b2_a2 = json.loads((REPO_ROOT / "docs/audits/whole-shell-hydration/block2_whole_shell_aa.json").read_text(encoding="utf-8"))
    b1_a3 = json.loads((REPO_ROOT / "docs/audits/hydration-zero-point/block1_water_rspt.json").read_text(encoding="utf-8"))
    b2_a3 = json.loads((REPO_ROOT / "docs/audits/hydration-zero-point/block2_hydration_zero_point.json").read_text(encoding="utf-8"))

    # --- Block 1 independent verification (living & frozen) ---
    kbt = KB_KCAL_PER_MOL_K * T_PHYS_K
    gamma_cp_water = float(b1_a3["gamma_CP_kcal_per_A2"])
    r_cc, r_ch = 1.54, 1.09
    rr = r_cc * 2.0 * math.sqrt(2.0) / 3.0
    hz = r_cc / 6.0
    cs = [np.array([rr * math.cos(k * math.pi / 3.0), rr * math.sin(k * math.pi / 3.0), hz if k % 2 == 0 else -hz]) for k in range(6)]
    cyc_elems = ["C"] * 6
    cyc_xyz_l = list(cs)
    ca_t, sa_t = math.sqrt(1.0 / 3.0), math.sqrt(2.0 / 3.0)
    for k in range(6):
        c = cs[k]
        u1 = cs[(k - 1) % 6] - c
        u1 /= np.linalg.norm(u1)
        u2 = cs[(k + 1) % 6] - c
        u2 /= np.linalg.norm(u2)
        bis = -(u1 + u2)
        bis /= np.linalg.norm(bis)
        perp = np.cross(u1, u2)
        perp /= np.linalg.norm(perp)
        cyc_elems.extend(["H", "H"])
        cyc_xyz_l.append(c + r_ch * (ca_t * bis + sa_t * perp))
        cyc_xyz_l.append(c + r_ch * (ca_t * bis - sa_t * perp))
    cyc_xyz = np.asarray(cyc_xyz_l)
    w_elems = ["O", "H", "H"]
    w_xyz = np.asarray(b2_sa["monomer"]["xyz_ang"], float)
    w_q = np.asarray(b2_sa["monomer"]["q_esp"], float)

    max_b1_err = abs(gamma_cp_water - float(b1["gamma_CP_water_kcal_per_A2"]))
    indep_b1: Dict[str, Any] = {}
    for arm_name in ("living", "frozen"):
        el = {v["symbol"]: v for v in b1_sa["arms"][arm_name]["elements"].values()}
        pr = b1_sa["arms"][arm_name]["pairs"]
        fb_oil = {
            f"{s}-{so}": tt_pair_fb(pr[f"{s}-{so}" if f"{s}-{so}" in pr else f"{so}-{s}"])
            for s in ("H", "C", "N", "O", "P", "S") for so in ("C", "H")
        }
        arm_rec = b1["by_arm"][arm_name]
        assert len(arm_rec["tt_oil_pair_force_balance"]) == 12
        for pk, pval in fb_oil.items():
            prec = arm_rec["tt_oil_pair_force_balance"][pk]
            for fk, fv in pval.items():
                max_b1_err = max(max_b1_err, abs(fv - float(prec[fk])))

        w_r = np.array([float(el[s]["R_vdW_ang"]) for s in w_elems])
        vw, aw, hw, chiw, clw = exact_minkowski_V_A_H(w_xyz, w_r)
        vw_free = float(sum((4.0 * math.pi / 3.0) * (r ** 3) for r in w_r))
        fw = vw / vw_free
        c_r = np.array([float(el[s]["R_vdW_ang"]) for s in cyc_elems])
        vc, ac_a, hc, chic, clc = exact_minkowski_V_A_H(cyc_xyz, c_r)
        vc_free = float(sum((4.0 * math.pi / 3.0) * (r ** 3) for r in c_r))
        fc = vc / vc_free
        f_rel = fc / fw
        r_cyc = (3.0 * vc / (4.0 * math.pi)) ** (1.0 / 3.0)
        rc = float(el["C"]["R_vdW_ang"])

        wg_rec = arm_rec["water_monomer_geometry"]
        cg_rec = arm_rec["cyclohexane_geometry"]
        assert chiw == wg_rec["chi_vdW"], f"Water chi mismatch ({arm_name}): {chiw} vs {wg_rec['chi_vdW']}"
        assert chic == cg_rec["chi_vdW"], f"Cyclohexane chi mismatch ({arm_name}): {chic} vs {cg_rec['chi_vdW']}"
        for gv, rv in [
            (vw, wg_rec["V_vdW_A3"]), (vw_free, wg_rec["V_free_A3"]), (aw, wg_rec["A_vdW_A2"]),
            (hw, wg_rec["H_vdW_A"]), (clw, wg_rec["stokes_closure_norm"]), (fw, wg_rec["f_cov"]),
            (vc, cg_rec["V_vdW_A3"]), (vc_free, cg_rec["V_free_A3"]), (ac_a, cg_rec["A_vdW_A2"]),
            (hc, cg_rec["H_vdW_A"]), (clc, cg_rec["stokes_closure_norm"]), (fc, cg_rec["f_cov"]),
            (r_cyc, cg_rec["R_cyc_eq_ang"]), (f_rel, arm_rec["f_rel_covalent_contraction"]),
        ]:
            max_b1_err = max(max_b1_err, abs(gv - float(rv)))

        eos_p = _solve_eos_indep(el, fb_oil, cyc_elems, cyc_xyz, vc, r_cyc, f_rel, kbt)
        eos_u = _solve_eos_indep(el, fb_oil, cyc_elems, cyc_xyz, vc, r_cyc, 1.0, kbt)
        for fk, fv in eos_p.items():
            max_b1_err = max(max_b1_err, abs(fv - float(arm_rec["eos_primary"][fk])))
        for fk, fv in eos_u.items():
            max_b1_err = max(max_b1_err, abs(fv - float(arm_rec["eos_unscaled_frel1"][fk])))

        # Living oil CliffordCLR (3 RK4 ODEs + 5 curved cavity rows)
        r_bulk, c_bulk, c_surf = 6.0, 5.0 / 6.0, 5.0 / 8.0
        k_b = _solve_clr_eq(c_bulk, r_bulk)
        k_s = _solve_clr_eq(c_surf, r_bulk)
        v_b = _clr_V(k_b, c_bulk, r_bulk)
        df_s = eos_p["gamma_oil_SPT_kcal_per_A2"] * math.pi * r_cyc * r_cyc
        lam_o = df_s / (-v_b)
        ode_des = _rk4_clr(k_b, c_surf, lam_o, r=r_bulk)
        ode_heal = _rk4_clr(ode_des["k_end"], c_bulk, lam_o, r=r_bulk)
        ode_zero = _rk4_clr(0.0, c_bulk, lam_o, r=r_bulk)
        clr_rec = arm_rec["living_oil_clr"]
        for gv, rv in [
            (k_b, clr_rec["K_bulk"]), (k_s, clr_rec["K_surf"]), (v_b, clr_rec["V_bulk"]),
            (df_s, clr_rec["dF_surf_oil_kcal"]), (lam_o, clr_rec["Lambda_oil_kcal"]),
            (5.0 * r_cyc, clr_rec["R_crit_oil_ang"]),
        ]:
            max_b1_err = max(max_b1_err, abs(gv - float(rv)))
        for oname, odict in [
            ("ode_bulk_to_wall", ode_des),
            ("ode_wall_to_bulk", ode_heal),
            ("ode_wall_exact_zero_control", ode_zero),
        ]:
            for fk, fv in odict.items():
                max_b1_err = max(max_b1_err, abs(fv - float(clr_rec[oname][fk])))
        r_nn = 2.0 * r_cyc
        curved_ind = []
        assert len(clr_rec["curved_interface_living_vs_frozen"]) == len(CURVED_RADII_OIL_TEST)
        for r_s, crow in zip(CURVED_RADII_OIL_TEST, clr_rec["curved_interface_living_vs_frozen"]):
            f_blk = 0.5 * (1.0 - r_nn / (2.0 * r_s))
            c_loc = c_bulk * (1.0 - 0.5 * f_blk)
            k_loc = _solve_clr_eq(c_loc, r_bulk)
            df_l = lam_o * (_clr_V(k_loc, c_loc, r_bulk) - v_b)
            df_f = lam_o * (_clr_V(k_b, c_loc, r_bulk) - v_b)
            l_lt_f = bool(df_l < df_f)
            assert l_lt_f == bool(crow["living_lt_frozen"]), f"Curved CLR flag mismatch at R={r_s}"
            for gv, rv in [
                (r_s, crow["R_SAS_ang"]), (f_blk, crow["f_block"]), (c_loc, crow["c_local"]),
                (k_loc, crow["K_eq_living"]), (df_l, crow["dF_living_kcal"]), (df_f, crow["dF_frozen_bulk_kcal"]),
            ]:
                max_b1_err = max(max_b1_err, abs(gv - float(rv)))
            curved_ind.append({"living_lt_frozen": l_lt_f})

        # Pure 2-solvent immiscibility (H2O and C6H12 in Stage A.3 water vs Stage A.4 oil)
        a3_arm = b1_a3["by_arm"][arm_name]
        w_fb = a3_arm["tt_pair_force_balance"]
        r_w_a3 = float(a3_arm["R_w_vdW_ang"])
        rho_t = float(b1_a3["rho_tet_A_inv3"])
        pref_w = -0.5 * (1.0 - 1.0 / float(a3_arm["eps_w_tet"])) * COULOMB_KCAL_ANG

        def _in_water_ind(elems_m: List[str], xyz_m: np.ndarray, q_m: np.ndarray) -> float:
            rm = np.array([float(el[s]["R_vdW_ang"]) for s in elems_m], dtype=np.float64)
            _, am, hm, chim, _ = exact_minkowski_V_A_H(xyz_m, rm)
            wc = float(a3_arm["rspt_c0_kcal"]) * float(chim) + float(a3_arm["rspt_c1_kcal_per_A"]) * hm + float(a3_arm["rspt_c2_gamma_CP_kcal_per_A2"]) * am
            rsas_w = rm + r_w_a3
            ddw = drw = 0.0
            for i_a, sym_a in enumerate(elems_m):
                po, ph = w_fb[f"{sym_a}-O"], w_fb[f"{sym_a}-H"]
                ido, idh, iro, irh = ray_tt(xyz_m, rsas_w, i_a, po["b_ang_inv"], ph["b_ang_inv"], n_rays=2048)
                ddw -= rho_t * (po["C6_kcal_A6"] * ido + 2.0 * ph["C6_kcal_A6"] * idh)
                drw += rho_t * (po["A_kcal"] * iro + 2.0 * ph["A_kcal"] * irh)
            br6_w = np.array([ray_born_r6(xyz_m, rm, i_a, n_rays=2048)[1] for i_a in range(len(elems_m))])
            dew = 0.0
            for i_a in range(len(elems_m)):
                if float(q_m[i_a]) == 0.0:
                    continue
                for j_a in range(len(elems_m)):
                    if float(q_m[j_a]) == 0.0:
                        continue
                    r2 = float(np.sum((xyz_m[i_a] - xyz_m[j_a]) ** 2))
                    bb = br6_w[i_a] * br6_w[j_a]
                    dew += pref_w * float(q_m[i_a]) * float(q_m[j_a]) / math.sqrt(r2 + bb * math.exp(-r2 / (4.0 * bb)))
            return wc + ddw + drw + dew

        h2o_w = _in_water_ind(w_elems, w_xyz, w_q)
        cyc_w = _in_water_ind(cyc_elems, cyc_xyz, np.zeros(len(cyc_elems)))
        h2o_o = _eval_mol_oil_indep(
            w_elems, w_xyz, w_q, el, fb_oil, eos_p["rho_CH2_A_inv3"], f_rel, rc,
            eos_p["spt_c0_oil_kcal"], eos_p["spt_c1_oil_kcal_per_A"],
            eos_p["gamma_oil_SPT_kcal_per_A2"], eos_p["eps_oil"], born_offset=rc, n_rays=2048,
        )["dG_vap_to_oil_kcal"]
        cyc_o = _eval_mol_oil_indep(
            cyc_elems, cyc_xyz, np.zeros(len(cyc_elems)), el, fb_oil, eos_p["rho_CH2_A_inv3"], f_rel, rc,
            eos_p["spt_c0_oil_kcal"], eos_p["spt_c1_oil_kcal_per_A"],
            eos_p["gamma_oil_SPT_kcal_per_A2"], eos_p["eps_oil"], born_offset=rc, n_rays=2048,
        )["dG_vap_to_oil_kcal"]
        imm_ind = {
            "H2O_in_water_kcal": h2o_w, "H2O_in_oil_kcal": h2o_o, "H2O_oil_to_water_kcal": h2o_w - h2o_o,
            "C6H12_in_water_kcal": cyc_w, "C6H12_in_oil_kcal": cyc_o, "C6H12_oil_to_water_kcal": cyc_w - cyc_o,
        }
        for fk, fv in imm_ind.items():
            max_b1_err = max(max_b1_err, abs(fv - float(arm_rec["two_solvent_immiscibility"][fk])))

        indep_b1[arm_name] = {
            "el": el, "fb_oil": fb_oil, "rc": rc, "f_rel": f_rel,
            "wg": {"chi": chiw, "cl": clw, "f_cov": fw},
            "cg": {"chi": chic, "cl": clc, "f_cov": fc},
            "eos_p": eos_p, "eos_u": eos_u,
            "clr": {"K_bulk": k_b, "ode_des": ode_des, "ode_heal": ode_heal, "ode_zero": ode_zero, "curved": curved_ind},
            "imm": imm_ind,
        }
    l1_top = indep_b1["living"]
    for gv, rv in [
        (l1_top["f_rel"], b1["f_rel_covalent_contraction"]),
        (l1_top["eos_p"]["y_cyc_packing"], b1["y_cyc_packing"]),
        (l1_top["eos_p"]["rho_CH2_A_inv3"], b1["rho_CH2_A_inv3"]),
        (l1_top["eos_p"]["dH_vap_kcal"], b1["dH_vap_kcal"]),
        (l1_top["eos_p"]["eps_oil"], b1["eps_oil"]),
        (l1_top["eos_p"]["gamma_oil_SPT_kcal_per_A2"], b1["gamma_oil_SPT_kcal_per_A2"]),
        (l1_top["eos_p"]["gamma_oil_SPT_mN_per_m"], b1["gamma_oil_SPT_mN_per_m"]),
    ]:
        max_b1_err = max(max_b1_err, abs(gv - float(rv)))
    assert max_b1_err < 1e-11, f"Block 1 mismatch: {max_b1_err}"

    # --- Block 2 independent verification (living & frozen, all 22 species, ablations, E(3), 4096-ray) ---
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

    max_b2_err = 0.0
    indep_b2: Dict[str, Any] = {}
    for arm_name in ("living", "frozen"):
        ib1 = indep_b1[arm_name]
        el, fb_oil, rc, f_rel = ib1["el"], ib1["fb_oil"], ib1["rc"], ib1["f_rel"]
        ep, eu = ib1["eos_p"], ib1["eos_u"]
        arm2 = b2["arms"][arm_name]
        a3_sp_map = b2_a3["arms"][arm_name]["species"]

        sp_ind: Dict[str, Any] = {}
        max_e3 = {k: 0.0 for k in ("V_vdW", "A_vdW", "H_vdW", "W_cav_oil", "dG_vdW_oil", "dG_elec_oil")}
        max_quad = 0.0
        max_cl_b2 = 0.0
        min_b_rb = float("inf")
        min_bcfa_r6 = float("inf")
        min_boil_bwat = float("inf")

        for sp, sp_rec in sorted(b4_sa["species"].items()):
            elems = list(sp_rec["symbols"])
            xyz = np.asarray(sp_rec["xyz_ang"], float)
            q = np.asarray(sp_rec["q_esp"], float)
            a3_sp = a3_sp_map[sp]
            dg_w = float(a3_sp["dG_hyd_A3_kcal"])
            sasa_w = float(a3_sp["sasa_total_A2"])
            b_r6_w = np.asarray(a3_sp["born_radii_R6_ang"], float)

            o_prim = _eval_mol_oil_indep(
                elems, xyz, q, el, fb_oil, ep["rho_CH2_A_inv3"], f_rel, rc,
                ep["spt_c0_oil_kcal"], ep["spt_c1_oil_kcal_per_A"], ep["gamma_oil_SPT_kcal_per_A2"],
                ep["eps_oil"], born_offset=rc, n_rays=2048,
            )
            o_kvdw = _eval_mol_oil_indep(
                elems, xyz, q, el, fb_oil, ep["rho_CH2_A_inv3"], f_rel, rc,
                ep["spt_c0_oil_kcal"], ep["spt_c1_oil_kcal_per_A"], ep["gamma_oil_SPT_kcal_per_A2"],
                ep["eps_oil"], born_offset=0.0, n_rays=2048,
            )
            o_f1 = _eval_mol_oil_indep(
                elems, xyz, q, el, fb_oil, eu["rho_CH2_A_inv3"], 1.0, rc,
                eu["spt_c0_oil_kcal"], eu["spt_c1_oil_kcal_per_A"], eu["gamma_oil_SPT_kcal_per_A2"],
                eu["eps_oil"], born_offset=rc, n_rays=2048,
            )
            dg_o2w = dg_w - o_prim["dG_vap_to_oil_kcal"]
            dg_o2w_kvdw = dg_w - o_kvdw["dG_vap_to_oil_kcal"]
            dg_o2w_f1 = dg_w - o_f1["dG_vap_to_oil_kcal"]
            boil_m_bwat = float(np.min(o_prim["born_radii_R6_oil_ang"] - b_r6_w))
            min_b_rb = min(min_b_rb, o_prim["min_B_R6_oil_minus_R_born_ang"])
            min_bcfa_r6 = min(min_bcfa_r6, o_prim["min_B_CFA_oil_minus_B_R6_oil_ang"])
            min_boil_bwat = min(min_boil_bwat, boil_m_bwat)
            max_cl_b2 = max(max_cl_b2, o_prim["stokes_closure_norm"])

            rec = arm2["species"][sp]
            assert o_prim["chi_vdW"] == rec["chi_vdW"], f"chi mismatch on {arm_name}/{sp}"
            for gv, rv in [
                (o_prim["V_vdW_A3"], rec["V_vdW_A3"]), (o_prim["A_vdW_A2"], rec["A_vdW_A2"]),
                (o_prim["H_vdW_A"], rec["H_vdW_A"]), (o_prim["stokes_closure_norm"], rec["stokes_closure_norm"]),
                (o_prim["W_cav_oil_kcal"], rec["W_cav_oil_kcal"]),
                (o_prim["dG_disp_oil_kcal"], rec["dG_disp_oil_kcal"]),
                (o_prim["dG_rep_oil_kcal"], rec["dG_rep_oil_kcal"]),
                (o_prim["dG_vdW_oil_kcal"], rec["dG_vdW_oil_kcal"]),
                (o_prim["dG_elec_oil_kcal"], rec["dG_elec_oil_kcal"]),
                (o_prim["dG_vap_to_oil_kcal"], rec["dG_vap_to_oil_kcal"]),
                (dg_w, rec["dG_vap_to_water_A3_kcal"]),
                (dg_o2w, rec["dG_oil_to_water_A4_kcal"]),
                (dg_o2w_kvdw, rec["ablation_KvdW_born_oil_to_water_kcal"]),
                (dg_o2w_f1, rec["ablation_unscaled_frel1_oil_to_water_kcal"]),
                (o_prim["min_B_R6_oil_minus_R_born_ang"], rec["min_B_R6_oil_minus_R_born_ang"]),
                (o_prim["min_B_CFA_oil_minus_B_R6_oil_ang"], rec["min_B_CFA_oil_minus_B_R6_oil_ang"]),
                (boil_m_bwat, rec["min_B_R6_oil_minus_B_R6_water_ang"]),
            ]:
                max_b2_err = max(max_b2_err, abs(gv - float(rv)))
            max_b2_err = max(max_b2_err, float(np.max(np.abs(o_prim["born_radii_R6_oil_ang"] - np.asarray(rec["born_radii_R6_oil_ang"], float)))))

            if arm_name == "living":
                e3_sp = {k: 0.0 for k in max_e3}
                for R_op in (R_rot, R_refl):
                    xyz_t = xyz @ R_op.T + T_shift
                    ot = _eval_mol_oil_indep(
                        elems, xyz_t, q, el, fb_oil, ep["rho_CH2_A_inv3"], f_rel, rc,
                        ep["spt_c0_oil_kcal"], ep["spt_c1_oil_kcal_per_A"], ep["gamma_oil_SPT_kcal_per_A2"],
                        ep["eps_oil"], born_offset=rc, n_rays=2048,
                    )
                    for k_e, v0, vt in [
                        ("V_vdW", o_prim["V_vdW_A3"], ot["V_vdW_A3"]),
                        ("A_vdW", o_prim["A_vdW_A2"], ot["A_vdW_A2"]),
                        ("H_vdW", o_prim["H_vdW_A"], ot["H_vdW_A"]),
                        ("W_cav_oil", o_prim["W_cav_oil_kcal"], ot["W_cav_oil_kcal"]),
                        ("dG_vdW_oil", o_prim["dG_vdW_oil_kcal"], ot["dG_vdW_oil_kcal"]),
                        ("dG_elec_oil", o_prim["dG_elec_oil_kcal"], ot["dG_elec_oil_kcal"]),
                    ]:
                        err = abs(v0 - vt) / max(1.0, abs(v0))
                        e3_sp[k_e] = max(e3_sp[k_e], err)
                        max_e3[k_e] = max(max_e3[k_e], err)
                o_4096 = _eval_mol_oil_indep(
                    elems, xyz, q, el, fb_oil, ep["rho_CH2_A_inv3"], f_rel, rc,
                    ep["spt_c0_oil_kcal"], ep["spt_c1_oil_kcal_per_A"], ep["gamma_oil_SPT_kcal_per_A2"],
                    ep["eps_oil"], born_offset=rc, n_rays=4096,
                )
                q_diff = abs(o_prim["dG_vap_to_oil_kcal"] - o_4096["dG_vap_to_oil_kcal"])
                max_quad = max(max_quad, q_diff)
                max_b2_err = max(max_b2_err, abs(q_diff - float(rec["quad_oil_2048_vs_4096_err_kcal"])))
                for k_e, ev in e3_sp.items():
                    max_b2_err = max(max_b2_err, abs(ev - float(rec["e3_errors"][k_e])))

            sp_ind[sp] = {
                **o_prim,
                "sasa_water_A2": sasa_w,
                "dG_vap_to_water_A3_kcal": dg_w,
                "dG_oil_to_water_A4_kcal": dg_o2w,
                "ablation_KvdW_born_oil_to_water_kcal": dg_o2w_kvdw,
                "ablation_unscaled_frel1_oil_to_water_kcal": dg_o2w_f1,
            }

        n14_keys = list(RW1988_NEUTRAL14_KCAL.keys())
        max_n14 = max(sp_ind[k]["dG_oil_to_water_A4_kcal"] for k in n14_keys)
        h_vec = np.zeros(20, dtype=np.float64)
        for i_aa, aa in enumerate(AA_ORDER_20):
            hv = 0.0 if aa == "GLY" else max(0.0, sp_ind[aa]["dG_oil_to_water_A4_kcal"]) / max_n14
            h_vec[i_aa] = hv
            sp_ind[aa]["h_A4_norm"] = hv
            max_b2_err = max(max_b2_err, abs(hv - float(arm2["species"][aa]["h_A4_norm"])))
        gamma_o2w = fmean(sp_ind[a]["dG_oil_to_water_A4_kcal"] / sp_ind[a]["sasa_water_A2"] for a in ALKANES_4)
        max_b2_err = max(
            max_b2_err,
            abs(gamma_o2w - float(arm2["gamma_oil_to_water_A4_kcal_per_A2"])),
            abs(gamma_o2w * KCAL_A2_TO_MN_M - float(arm2["gamma_oil_to_water_A4_mN_per_m"])),
            abs(max_n14 - float(arm2["max_neutral14_dG_oil_to_water_kcal"])),
            abs(max_cl_b2 - float(arm2["max_stokes_closure_norm"])),
            abs(min_b_rb - float(arm2["min_B_R6_oil_minus_R_born_ang"])),
            abs(min_bcfa_r6 - float(arm2["min_B_CFA_oil_minus_B_R6_oil_ang"])),
            abs(min_boil_bwat - float(arm2["min_B_R6_oil_minus_B_R6_water_ang"])),
        )
        if arm_name == "living":
            max_b2_err = max(
                max_b2_err,
                abs(max_quad - float(arm2["max_quad_oil_2048_vs_4096_err_kcal"])),
                abs(max(max_e3.values()) - float(arm2["max_e3_err_overall"])),
            )
            for k_e, ev in max_e3.items():
                max_b2_err = max(max_b2_err, abs(ev - float(arm2["max_e3_errors"][k_e])))

        exp14 = [RW1988_NEUTRAL14_KCAL[k] for k in n14_keys]
        pred_a4 = [sp_ind[k]["dG_oil_to_water_A4_kcal"] for k in n14_keys]
        pred_a3 = [sp_ind[k]["dG_vap_to_water_A3_kcal"] for k in n14_keys]
        pred_kvdw = [sp_ind[k]["ablation_KvdW_born_oil_to_water_kcal"] for k in n14_keys]
        pred_f1 = [sp_ind[k]["ablation_unscaled_frel1_oil_to_water_kcal"] for k in n14_keys]
        sasa14 = [sp_ind[k]["sasa_water_A2"] for k in n14_keys]

        m_a4 = _rw_metrics_indep(pred_a4, exp14)
        m_a3 = _rw_metrics_indep(pred_a3, exp14)
        m_kvdw = _rw_metrics_indep(pred_kvdw, exp14)
        m_f1 = _rw_metrics_indep(pred_f1, exp14)
        sr_sasa = spearmanr(sasa14, exp14)
        rw_rec = arm2["rw1988_neutral14_benchmark"]
        for fk, fv in m_a4.items():
            max_b2_err = max(max_b2_err, abs(fv - float(rw_rec[fk])))
        for ab_k, m_ab in [
            ("primary_stageA4", m_a4), ("stageA3_vapor_baseline", m_a3),
            ("ablation_KvdW_born_oil", m_kvdw), ("ablation_unscaled_frel1", m_f1),
        ]:
            for fk, fv in m_ab.items():
                max_b2_err = max(max_b2_err, abs(fv - float(arm2["ablations_rw1988_n14"][ab_k][fk])))
        max_b2_err = max(max_b2_err, abs(float(sr_sasa.statistic) - float(rw_rec["null_sasa_tot_spearman_rho"])))

        rw_flags = {
            "beats_sasa_null": bool(m_a4["spearman_rho"] > abs(float(sr_sasa.statistic))),
            "beats_stageA3_vapor_rho": bool(m_a4["spearman_rho"] > m_a3["spearman_rho"]),
            "all_hydrophobic8_positive": all(sp_ind[k]["dG_oil_to_water_A4_kcal"] > 0.0 for k in HYDROPHOBIC8_RW),
            "all_hydrophobic8_h_pos": all(sp_ind[k]["h_A4_norm"] > 0.0 for k in HYDROPHOBIC8_RW),
            "all_hydrophilic5_negative": all(sp_ind[k]["dG_oil_to_water_A4_kcal"] < 0.0 for k in HYDROPHILIC5_RW),
            "all_hydrophilic5_h_zero": all(sp_ind[k]["h_A4_norm"] == 0.0 for k in HYDROPHILIC5_RW),
        }
        for fk, fv in rw_flags.items():
            assert rw_rec[fk] == fv, f"RW1988 flag mismatch on {arm_name}/{fk}: {rw_rec[fk]} vs {fv}"

        ion_vals = [sp_ind[k]["dG_oil_to_water_A4_kcal"] for k in IONIC_4]
        min_n14_v = min(pred_a4)
        max_ion_v = max(ion_vals)
        ion_rec = arm2["ionic4_separation"]
        max_b2_err = max(
            max_b2_err,
            abs(max_ion_v - float(ion_rec["max_ion_dG_oil_to_water_kcal"])),
            abs(min_n14_v - float(ion_rec["min_neutral14_dG_oil_to_water_kcal"])),
        )
        ion_flags = {
            "all_ions_below_minus20": bool(max_ion_v < -20.0),
            "ions_strictly_below_neutrals": bool(max_ion_v < min_n14_v),
            "all_ions_h_zero": all(sp_ind[k]["h_A4_norm"] == 0.0 for k in IONIC_4),
        }
        for fk, fv in ion_flags.items():
            assert ion_rec[fk] == fv, f"Ion flag mismatch on {arm_name}/{fk}"

        indep_b2[arm_name] = {
            "species": sp_ind, "h_vec": h_vec, "gamma_o2w": gamma_o2w,
            "max_e3": max_e3, "max_quad": max_quad,
            "min_b_rb": min_b_rb, "min_bcfa_r6": min_bcfa_r6, "min_boil_bwat": min_boil_bwat,
            "rw_m": m_a4, "rw_flags": rw_flags, "ion_flags": ion_flags,
        }
    assert max_b2_err < 1e-11, f"Block 2 mismatch: {max_b2_err}"

    # --- Block 3A independent verification (living & frozen SASAs, all 12 arms, 3 anchors, BOTH shuffles) ---
    inputs = json.loads(gzip.decompress((REPO_ROOT / "docs/audits/hydration-shell/inputs.json.gz").read_bytes()))
    labels = json.loads(gzip.decompress((REPO_ROOT / "docs/audits/hydration-shell/labels.json.gz").read_bytes()))
    grd = json.loads(gzip.decompress((REPO_ROOT / "docs/audits/hydration-shell/graded.json.gz").read_bytes()))
    ntraj = json.loads(gzip.decompress((REPO_ROOT / "docs/audits/hydration-shell/native_trajectories.json.gz").read_bytes()))
    seq_by_pid = {}
    for it, lab in zip(inputs["items"], labels["cases"]):
        seq_by_pid.setdefault(lab["target"].lower(), it["sequence"])

    max_b3_err = 0.0
    an_ind: Dict[str, Dict[str, np.ndarray]] = {}
    ad_ind: Dict[str, List[np.ndarray]] = {}
    sc_rad_map: Dict[str, np.ndarray] = {}
    for arm_key in ("living", "frozen"):
        sc_rad = np.array([
            ((3.0 * float(b4_sa["species"][aa][f"sasa_{arm_key}"]["vdw_volume_A3"])) / (4.0 * math.pi)) ** (1.0 / 3.0)
            for aa in AA_ORDER_20
        ], float)
        sc_rad_map[arm_key] = sc_rad
        an_ind[arm_key] = {}
        for pid in ("1vii", "1crn", "1pgb"):
            an = protein_sasa_by_aa_indep(
                np.array(seq_by_pid[pid], np.int32), np.asarray(ntraj[pid]["neutral"]["bb"], float),
                b1_sa["arms"][arm_key], sc_rad,
            )
            an_ind[arm_key][pid] = an
            max_b3_err = max(max_b3_err, float(np.max(np.abs(an - np.asarray(b3["raw"][f"native_area_by_aa_{arm_key}"][pid], float)))))
        ad_ind[arm_key] = []
        for i_it, it in enumerate(inputs["items"]):
            ad = protein_sasa_by_aa_indep(
                np.array(it["sequence"], np.int32), np.asarray(it["bb"], float),
                b1_sa["arms"][arm_key], sc_rad,
            )
            ad_ind[arm_key].append(ad)
            max_b3_err = max(max_b3_err, float(np.max(np.abs(ad - np.asarray(b3["raw"][f"decoy_area_by_aa_{arm_key}"][i_it], float)))))

    dec_base = [float(grd["cases"][i]["neutral"]["score_common"]) for i in range(len(inputs["items"]))]
    dec_bur = [float(grd["cases"][i]["neutral"]["burial"]) for i in range(len(inputs["items"]))]
    nat_base = {p: float(ntraj[p]["neutral"]["score_common"]) for p in ("1vii", "1crn", "1pgb")}
    nat_bur = {p: float(ntraj[p]["initial"]["terms"]["burial"]) for p in ("1vii", "1crn", "1pgb")}
    b_rows = b3["raw"]["breathing_rows"]
    assert len(b_rows) == 75, f"Expected 75 breathing rows, got {len(b_rows)}"
    for br in b_rows:
        assert br["drg_o"] > 0.0 and br["drg_c"] < 0.0, f"Breathing Rg sign violation: {br['pid']}/{br['grp']}/{br['idx']}"
        for arm_key in ("living", "frozen"):
            a0_ref = an_ind[arm_key][br["pid"]] if br["idx"] == -1 else ad_ind[arm_key][br["idx"]]
            a0_rec = np.asarray(br[f"area0_{arm_key}"], float)
            max_b3_err = max(max_b3_err, float(np.max(np.abs(a0_ref - a0_rec))) / max(1.0, float(np.max(a0_ref))))

    indep_arms: Dict[str, Any] = {}

    def check_arm(name: str, gamma: float, sub: bool, h_vec: np.ndarray, arm_key: str = "living") -> Dict[str, Any]:
        nonlocal max_b3_err
        an_m = an_ind[arm_key]
        ad_l = ad_ind[arm_key]
        h_pos = np.maximum(0.0, h_vec)
        sf = 1.0 if sub else 0.0
        s_dec = [float(np.dot(h_pos, a)) for a in ad_l]
        s_nat = {p: float(np.dot(h_pos, an_m[p])) for p in ("1vii", "1crn", "1pgb")}
        w_c = w_e = 0
        gaps = []
        for ck, pl in grd["pairs"].items():
            isc = "compact" in ck
            for i_n, j_f in pl:
                en = dec_base[i_n] - sf * dec_bur[i_n] + gamma * s_dec[i_n]
                ef = dec_base[j_f] - sf * dec_bur[j_f] + gamma * s_dec[j_f]
                gaps.append(ef - en)
                if en < ef:
                    if isc:
                        w_c += 1
                    else:
                        w_e += 1
        bel = {"1vii": 0, "1crn": 0, "1pgb": 0}
        for i_c, lab in enumerate(labels["cases"]):
            p = lab["target"]
            if (dec_base[i_c] - sf * dec_bur[i_c] + gamma * s_dec[i_c]) < (nat_base[p] - sf * nat_bur[p] + gamma * s_nat[p]):
                bel[p] += 1
        by_grp: Dict[str, Any] = {}
        for grp in ("native", "compact", "extended"):
            wo_l, wc_l, pr_l, per_nat = [], [], [], {}
            for br in b_rows:
                if br["grp"] != grp:
                    continue
                s0 = float(np.dot(h_pos, np.asarray(br[f"area0_{arm_key}"], float)))
                so = float(np.dot(h_pos, np.asarray(br[f"area_o_{arm_key}"], float)))
                sc = float(np.dot(h_pos, np.asarray(br[f"area_c_{arm_key}"], float)))
                wo = br["wo_base"] - sf * br["d_bur_o"] + gamma * (so - s0)
                wc = br["wc_base"] - sf * br["d_bur_c"] + gamma * (sc - s0)
                pr = wo - wc
                wo_l.append(wo)
                wc_l.append(wc)
                pr_l.append(pr)
                if grp == "native":
                    per_nat[br["pid"]] = {"W_open": wo, "W_close": wc, "P_R": pr}
            by_grp[grp] = {
                "n": len(pr_l), "inward_wins": sum(1 for x in pr_l if x > 0.0),
                "mean_W_open": fmean(wo_l), "mean_W_close": fmean(wc_l), "mean_P_R": fmean(pr_l),
                "by_target": per_nat if grp == "native" else None,
            }
        rec = b3["arms"][name]
        sr_rec = rec["static_recognition"]
        assert sr_rec["wins_total"] == w_c + w_e, f"Wins mismatch on {name}"
        assert sr_rec["wins_compact"] == w_c and sr_rec["wins_extended"] == w_e, f"Split wins mismatch on {name}"
        assert sr_rec["decoys_below_native"] == bel, f"Below mismatch on {name}"
        max_b3_err = max(
            max_b3_err,
            abs(gamma - float(rec["gamma_kcal_per_A2"])),
            abs((w_c + w_e) / 72.0 - float(sr_rec["accuracy"])),
            abs(fmean(gaps) - float(sr_rec["mean_gap"])),
        )
        for grp in ("native", "compact", "extended"):
            gr_rec = rec["breathing_tug_of_war"][grp]
            assert gr_rec["n"] == by_grp[grp]["n"] and gr_rec["inward_wins"] == by_grp[grp]["inward_wins"]
            max_b3_err = max(
                max_b3_err,
                abs(by_grp[grp]["mean_W_open"] - float(gr_rec["mean_W_open"])),
                abs(by_grp[grp]["mean_W_close"] - float(gr_rec["mean_W_close"])),
                abs(by_grp[grp]["mean_P_R"] - float(gr_rec["mean_P_R"])),
            )
            if grp == "native":
                for pid_n, nd in by_grp["native"]["by_target"].items():
                    for fk, fv in nd.items():
                        max_b3_err = max(max_b3_err, abs(fv - float(gr_rec["by_target"][pid_n][fk])))
        out = {"wins": w_c + w_e, "below": bel, "ext_pr": by_grp["extended"]["mean_P_R"], "cmp_pr": by_grp["compact"]["mean_P_R"]}
        indep_arms[name] = out
        return out

    h_a4_l = indep_b2["living"]["h_vec"]
    h_a4_f = indep_b2["frozen"]["h_vec"]
    h_a3_l = np.array([float(b2_a3["arms"]["living"]["species"][aa]["h_A3_norm"]) for aa in AA_ORDER_20])
    h_a2_l = np.array([float(b2_a2["arms"]["living"]["species"][aa]["h_shell_norm"]) for aa in AA_ORDER_20])
    h_a1_l = np.array([float(b4_sa["hydration_scale"]["living"]["by_aa"][aa]["h_chem_norm"]) for aa in AA_ORDER_20])
    h_unc_l = h_a3_l.copy()
    for aa_c in ("PHE", "MET", "CYS", "TRP", "TYR"):
        h_unc_l[AA_TO_CODE[aa_c]] = h_a4_l[AA_TO_CODE[aa_c]]

    g_a4_l = indep_b2["living"]["gamma_o2w"]
    g_a4_f = indep_b2["frozen"]["gamma_o2w"]
    g_a3_l = float(b2_a3["arms"]["living"]["gamma_eff_A3_kcal_per_A2"])
    g_a1_l = float(b4_sa["hydration_scale"]["living"]["gamma_chem_kcal_per_A2"])

    check_arm("baseline", 0.0, False, np.zeros(20))
    check_arm("replace_burial_living", g_a4_l, True, h_a4_l)
    check_arm("replace_burial_frozen", g_a4_f, True, h_a4_f, arm_key="frozen")
    check_arm("stageA3_h_at_gamma_A4", g_a4_l, True, h_a3_l)
    check_arm("stageA2_h_at_gamma_A4", g_a4_l, True, h_a2_l)
    check_arm("stageA_h_at_gamma_A4", g_a4_l, True, h_a1_l)
    check_arm("h_A4_at_gamma_eff_A3", g_a3_l, True, h_a4_l)
    check_arm("stageA3_plus_unclipped_aromatic_sulfur_at_gamma_eff_A3", g_a3_l, True, h_unc_l)
    check_arm("stageA3_h_at_gamma_eff_A3", g_a3_l, True, h_a3_l)
    check_arm("stageA2_h_at_gamma_eff_A3", g_a3_l, True, h_a2_l)
    check_arm("stageA_h_at_gamma_eff_A3", g_a3_l, True, h_a1_l)
    check_arm("stageA_unbalanced_reference", g_a1_l, True, h_a1_l)

    # Exact Stage A, Stage A.2, and Stage A.3 regression anchors (< 1e-11!)
    assert indep_arms["stageA_unbalanced_reference"]["wins"] == 60
    assert indep_arms["stageA_unbalanced_reference"]["below"] == {"1crn": 0, "1pgb": 0, "1vii": 3}
    assert abs(indep_arms["stageA_unbalanced_reference"]["ext_pr"] - 5.028481118672967) < 1e-11

    assert indep_arms["stageA2_h_at_gamma_eff_A3"]["wins"] == 58
    assert indep_arms["stageA2_h_at_gamma_eff_A3"]["below"] == {"1crn": 0, "1pgb": 0, "1vii": 0}
    assert abs(indep_arms["stageA2_h_at_gamma_eff_A3"]["ext_pr"] - (-0.5880996983577564)) < 1e-11

    assert indep_arms["stageA3_h_at_gamma_eff_A3"]["wins"] == 54
    assert indep_arms["stageA3_h_at_gamma_eff_A3"]["below"] == {"1crn": 0, "1pgb": 0, "1vii": 0}
    assert abs(indep_arms["stageA3_h_at_gamma_eff_A3"]["ext_pr"] - (-1.4854929960553347)) < 1e-11

    # Regenerate BOTH 200-seed shuffled nulls completely
    non_gly = [i for i, aa in enumerate(AA_ORDER_20) if aa != "GLY"]
    indep_shuf: Dict[str, Any] = {}
    for sh_key, g_val, targ_wins in [
        ("shuffled_h_null_at_gamma_A4", g_a4_l, indep_arms["replace_burial_living"]["wins"]),
        ("shuffled_h_null_at_gamma_eff_A3", g_a3_l, indep_arms["h_A4_at_gamma_eff_A3"]["wins"]),
    ]:
        sh = b3["arms"][sh_key]
        assert sh["n_perms"] == 200 and len(sh["perms"]) == 200
        tot_w = 0
        n_ge = 0
        ext_l, cmp_l = [], []
        for row, sd in zip(sh["perms"], SHUFFLE_SEEDS):
            rng = np.random.default_rng(sd)
            perm = rng.permutation(non_gly)
            h_s = h_a4_l.copy()
            for dst, src_i in zip(non_gly, perm):
                h_s[dst] = h_a4_l[src_i]
            h_diff = float(np.max(np.abs(h_s - np.asarray(row["h_perm"], float))))
            assert h_diff < 1e-11, f"h_perm mismatch on {sh_key} seed={sd}: {h_diff}"
            max_b3_err = max(max_b3_err, h_diff)
            hp = np.maximum(0.0, h_s)
            s_d = [float(np.dot(hp, a)) for a in ad_ind["living"]]
            s_n = {p: float(np.dot(hp, an_ind["living"][p])) for p in ("1vii", "1crn", "1pgb")}
            gaps_s = []
            w_s = 0
            for pl in grd["pairs"].values():
                for i_n, j_f in pl:
                    en = dec_base[i_n] - dec_bur[i_n] + g_val * s_d[i_n]
                    ef = dec_base[j_f] - dec_bur[j_f] + g_val * s_d[j_f]
                    gaps_s.append(ef - en)
                    if en < ef:
                        w_s += 1
            bel_s = {"1vii": 0, "1crn": 0, "1pgb": 0}
            for i_c, lab in enumerate(labels["cases"]):
                p = lab["target"]
                if (dec_base[i_c] - dec_bur[i_c] + g_val * s_d[i_c]) < (nat_base[p] - nat_bur[p] + g_val * s_n[p]):
                    bel_s[p] += 1
            epr_s, cpr_s = [], []
            for br in b_rows:
                if br["grp"] not in ("extended", "compact"):
                    continue
                s0 = float(np.dot(hp, np.asarray(br["area0_living"], float)))
                so = float(np.dot(hp, np.asarray(br["area_o_living"], float)))
                sc = float(np.dot(hp, np.asarray(br["area_c_living"], float)))
                pr = (br["wo_base"] - br["d_bur_o"] + g_val * (so - s0)) - (br["wc_base"] - br["d_bur_c"] + g_val * (sc - s0))
                if br["grp"] == "extended":
                    epr_s.append(pr)
                else:
                    cpr_s.append(pr)
            assert w_s == row["wins_total"] and bel_s == row["decoys_below_native"]
            max_b3_err = max(
                max_b3_err,
                abs(fmean(gaps_s) - float(row["mean_gap"])),
                abs(fmean(epr_s) - float(row["ext_mean_P_R"])),
                abs(fmean(cpr_s) - float(row["cmp_mean_P_R"])),
            )
            tot_w += w_s
            if w_s >= targ_wins:
                n_ge += 1
            ext_l.append(fmean(epr_s))
            cmp_l.append(fmean(cpr_s))
        beats_int = bool(200 * targ_wins > tot_w)
        emp_p = (1 + n_ge) / 201.0
        assert tot_w == sh["sum_wins"] and beats_int == sh["target_strictly_beats_null_int"]
        max_b3_err = max(
            max_b3_err,
            abs(tot_w / 200.0 - float(sh["mean_wins"])),
            abs(emp_p - float(sh["empirical_perm_p_one_sided"])),
            abs(fmean(ext_l) - float(sh["mean_ext_P_R"])),
            abs(fmean(cmp_l) - float(sh["mean_cmp_P_R"])),
        )
        indep_shuf[sh_key] = {"beats_int": beats_int, "emp_p": emp_p, "sum_wins": tot_w}

    # --- Block 3B independent hydration-disjoint 3-PDB verification (all 4 scales + per-PDB + partial) ---
    unseen_rec = b3["unseen_3pdb"]
    r_w = float(b1_sa["arms"]["living"]["elements"]["8"]["R_vdW_ang"])
    r_bb = [float(b1_sa["arms"]["living"]["elements"][z]["R_vdW_ang"]) for z in ("7", "6", "6", "8")]
    sc_rad_l = sc_rad_map["living"]
    by_pdb_rows: Dict[str, List[Tuple[int, float, float]]] = {}
    pooled_bur, pooled_codes, pooled_rads = [], [], []
    for pid in UNSEEN_PDB_IDS:
        fp = REPO_ROOT / f"experiments/lattice_physics/data/pdb_rung30_v1/pdb_0000{pid}.pdb.gz"
        ra: Dict[Tuple[str, int, str], Dict[str, List[float]]] = {}
        with gzip.open(fp, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("ENDMDL"):
                    break
                if not line.startswith("ATOM  "):
                    continue
                at = line[12:16].strip()
                if at not in ("N", "CA", "C", "O"):
                    continue
                if line[16].strip() not in ("", "A") or line[21].strip() != "A":
                    continue
                key = ("A", int(line[22:26]), line[17:20].strip())
                ra.setdefault(key, {}).setdefault(at, [float(line[30:38]), float(line[38:46]), float(line[46:54])])
        ks = sorted(ra.keys(), key=lambda x: x[1])
        aa_c = np.array([AA_TO_CODE[k[2]] for k in ks], np.int32)
        bb = np.array([[ra[k][a] for a in ("N", "CA", "C", "O")] for k in ks], float)
        cbs = tip_coarse_cb(bb)
        C_l, R_l, K_l, RI_l = [], [], [], []
        for i in range(len(aa_c)):
            for j in range(4):
                C_l.append(bb[i, j])
                R_l.append(r_bb[j] + r_w)
                K_l.append(j)
                RI_l.append(i)
            if int(aa_c[i]) != 5:
                C_l.append(cbs[i])
                R_l.append(float(sc_rad_l[aa_c[i]]) + r_w)
                K_l.append(4)
                RI_l.append(i)
        C = np.asarray(C_l)
        R = np.asarray(R_l)
        K = np.asarray(K_l)
        RI = np.asarray(RI_l)
        dm = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1))
        rows_ind = []
        for a in range(len(C)):
            if K[a] != 4:
                continue
            nbrs = np.flatnonzero((dm[a] < (R[a] + R)) & (np.arange(len(C)) != a))
            om = exposed_solid_angle(C[a], float(R[a]), C[nbrs], R[nbrs])
            bur = 1.0 - om / (4.0 * math.pi)
            ri = int(RI[a])
            code = int(aa_c[ri])
            rows_ind.append((code, bur, float(sc_rad_l[code])))
        rec_rows = unseen_rec["by_pdb"][pid]["residues"]
        assert len(rows_ind) == len(rec_rows)
        by_pdb_rows[pid] = rows_ind
        for (c_i, b_i, r_i), rr_rec in zip(rows_ind, rec_rows):
            assert c_i == rr_rec["code"]
            max_b3_err = max(max_b3_err, abs(b_i - float(rr_rec["burial_fraction"])), abs(r_i - float(rr_rec["r_tip_ang"])))
            pooled_codes.append(c_i)
            pooled_bur.append(b_i)
            pooled_rads.append(r_i)

    assert len(pooled_bur) == 54 == unseen_rec["n_pooled_non_gly"]
    bur_a = np.asarray(pooled_bur)
    codes_a = np.asarray(pooled_codes)
    rads_a = np.asarray(pooled_rads)

    indep_u_scales: Dict[str, Any] = {}
    for s_name, h_v in [
        ("h_A4_living", h_a4_l), ("h_A3_living", h_a3_l),
        ("h_A2_living", h_a2_l), ("h_A_living", h_a1_l),
    ]:
        h_pool = h_v[codes_a]
        rho_p, p_p = _safe_spearman(h_pool, bur_a)
        part_p = _partial_spearman(h_pool, bur_a, rads_a)
        s_rec = unseen_rec["scales"][s_name]
        max_b3_err = max(
            max_b3_err,
            _check_opt_float(rho_p, s_rec["pooled_spearman_rho"]),
            _check_opt_float(p_p, s_rec["pooled_spearman_p"]),
            _check_opt_float(part_p, s_rec["pooled_partial_spearman_ctrl_size"]),
        )
        per_p: Dict[str, Any] = {}
        for pid in UNSEEN_PDB_IDS:
            bp = np.array([x[1] for x in by_pdb_rows[pid]], float)
            rp = np.array([x[2] for x in by_pdb_rows[pid]], float)
            hp = np.array([h_v[x[0]] for x in by_pdb_rows[pid]], float)
            r_s, p_s = _safe_spearman(hp, bp)
            pt_s = _partial_spearman(hp, bp, rp)
            pr_rec = s_rec["by_pdb"][pid]
            assert int(np.sum(hp > 0.0)) == pr_rec["n_nonzero_h"]
            max_b3_err = max(
                max_b3_err,
                _check_opt_float(r_s, pr_rec["spearman_rho"]),
                _check_opt_float(p_s, pr_rec["spearman_p"]),
                _check_opt_float(pt_s, pr_rec["partial_spearman_ctrl_size"]),
            )
            per_p[pid] = {"rho": r_s, "p": p_s, "partial": pt_s}
        indep_u_scales[s_name] = {"rho": rho_p, "p": p_p, "partial": part_p, "by_pdb": per_p}

    rho_a4_u = 0.0 if indep_u_scales["h_A4_living"]["rho"] is None else float(indep_u_scales["h_A4_living"]["rho"])
    n_ge_u = 0
    u_rhos = []
    for sd, rec_rho in zip(SHUFFLE_SEEDS, unseen_rec["shuffled_h_null"]["rhos"]):
        rng = np.random.default_rng(sd)
        perm = rng.permutation(non_gly)
        h_s = h_a4_l.copy()
        for dst, src_i in zip(non_gly, perm):
            h_s[dst] = h_a4_l[src_i]
        rs, _ = _safe_spearman(h_s[codes_a], bur_a)
        rv = 0.0 if rs is None else rs
        u_rhos.append(rv)
        max_b3_err = max(max_b3_err, abs(rv - float(rec_rho)))
        if rv >= rho_a4_u:
            n_ge_u += 1
    p_u = (1 + n_ge_u) / (len(SHUFFLE_SEEDS) + 1)
    max_b3_err = max(
        max_b3_err,
        abs(fmean(u_rhos) - float(unseen_rec["shuffled_h_null"]["mean_rho"])),
        abs(p_u - float(unseen_rec["shuffled_h_null"]["empirical_perm_p_one_sided"])),
    )
    assert max_b3_err < 1e-11, f"Block 3 mismatch: {max_b3_err}"

    # --- Independent Gate D1-D4 evaluation STRICTLY from checker-computed quantities ---
    l1 = indep_b1["living"]
    ep1 = l1["eos_p"]
    clr1 = l1["clr"]
    imm1 = l1["imm"]
    pfb1 = l1["fb_oil"]
    g_d1 = bool(
        l1["wg"]["chi"] == 1 and l1["cg"]["chi"] == 1
        and l1["wg"]["cl"] < 1e-12 and l1["cg"]["cl"] < 1e-12
        and 0.0 < l1["cg"]["f_cov"] < l1["wg"]["f_cov"] < 1.0
        and len(pfb1) == 12
        and all(abs(p["U_prime_contact"]) < 1e-12 and p["A_kcal"] > 0.0 and p["x_c"] > 8.0 and p["U_contact_kcal"] < 0.0 for p in pfb1.values())
        and 0.30 < ep1["y_cyc_packing"] < 0.65 and ep1["cs_eos_residual"] < 1e-12
        and 5.0 <= ep1["dH_vap_kcal"] <= 11.0 and 1.5 <= ep1["eps_oil"] <= 2.8
        and 15.0 <= ep1["gamma_oil_SPT_mN_per_m"] <= 35.0
        and 0.0 < ep1["gamma_oil_SPT_kcal_per_A2"] < gamma_cp_water
        and ep1["spt_c0_oil_kcal"] > 0.0 and ep1["spt_c1_oil_kcal_per_A"] > 0.0
        and clr1["ode_des"]["max_step_dF"] <= 1e-12 and clr1["ode_des"]["k_end"] < 0.05 * clr1["K_bulk"]
        and clr1["ode_heal"]["max_step_dF"] <= 1e-12 and abs(clr1["ode_heal"]["k_end"] - clr1["K_bulk"]) < 1e-6
        and clr1["ode_zero"]["k_end"] == 0.0
        and all(row["living_lt_frozen"] for row in clr1["curved"])
        and imm1["H2O_oil_to_water_kcal"] < -2.0 and imm1["C6H12_oil_to_water_kcal"] > 3.0
    )

    l2 = indep_b2["living"]
    e3_l = l2["max_e3"]
    g_d2 = bool(
        all(
            s["chi_vdW"] == 1 and s["V_vdW_A3"] > 0.0 and s["A_vdW_A2"] > 0.0 and s["H_vdW_A"] > 0.0
            and s["stokes_closure_norm"] < 1e-12 and s["W_cav_oil_kcal"] > 0.0
            and s["dG_vdW_oil_kcal"] < 0.0 and s["dG_elec_oil_kcal"] <= 0.0
            for s in l2["species"].values()
        )
        and max(e3_l["V_vdW"], e3_l["A_vdW"], e3_l["H_vdW"], e3_l["W_cav_oil"]) < 1e-10
        and max(e3_l["dG_vdW_oil"], e3_l["dG_elec_oil"]) < 1e-11
        and l2["min_b_rb"] >= -1e-12
        and l2["min_bcfa_r6"] >= -1e-12
        and l2["min_boil_bwat"] >= -1e-12
        and l2["max_quad"] < 0.05
        and 0.0 < l2["gamma_o2w"] < gamma_cp_water
    )

    rwm, rwf, ionf = l2["rw_m"], l2["rw_flags"], l2["ion_flags"]
    g_d3 = bool(
        rwm["spearman_rho"] >= 0.85 and rwm["spearman_p"] < 1e-3
        and rwf["beats_sasa_null"] and rwf["beats_stageA3_vapor_rho"]
        and rwm["mae_kcal"] < 2.5 and abs(rwm["mean_signed_residual_kcal"]) < 2.0
        and rwf["all_hydrophobic8_positive"] and rwf["all_hydrophobic8_h_pos"]
        and rwf["all_hydrophilic5_negative"] and rwf["all_hydrophilic5_h_zero"]
        and ionf["all_ions_below_minus20"] and ionf["ions_strictly_below_neutrals"] and ionf["all_ions_h_zero"]
    )

    base_i = indep_arms["baseline"]
    prim_i = indep_arms["replace_burial_living"]
    resc_i = indep_arms["h_A4_at_gamma_eff_A3"]
    g_d4a = bool(
        resc_i["wins"] >= 58 and all(v == 0 for v in resc_i["below"].values())
        and indep_shuf["shuffled_h_null_at_gamma_eff_A3"]["beats_int"]
        and (resc_i["ext_pr"] - base_i["ext_pr"]) > 0.5
        and resc_i["ext_pr"] > resc_i["cmp_pr"]
        and prim_i["wins"] >= 58 and all(v == 0 for v in prim_i["below"].values())
        and indep_shuf["shuffled_h_null_at_gamma_A4"]["beats_int"]
    )

    u_a4_i = indep_u_scales["h_A4_living"]
    u_a3_i = indep_u_scales["h_A3_living"]
    r_1le1_i = u_a4_i["by_pdb"]["1le1"]["rho"]
    g_d4b = bool(
        u_a4_i["rho"] is not None and u_a3_i["rho"] is not None
        and u_a4_i["rho"] > 0.35
        and p_u <= 0.05
        and u_a4_i["rho"] > u_a3_i["rho"]
        and r_1le1_i is not None and r_1le1_i > 0.0
    )

    re_gates = {
        "gate_D1_oil_eos_clr_immiscibility": g_d1,
        "gate_D2_minkowski_r6_exactness": g_d2,
        "gate_D3_rw1988_oil_water_transfer": g_d3,
        "gate_D4a_repeat_protein_rescue": g_d4a,
        "gate_D4b_unseen_3pdb_core_burial": g_d4b,
        "gate_D4_protein_transfer": bool(g_d4a and g_d4b),
    }
    for gk, gv in re_gates.items():
        assert summ["gates"][gk] == gv, f"Gate parity mismatch on {gk}: summary={summ['gates'][gk]} vs indep={gv}"

    # Also verify descriptive scale-specific flags in summary diagnostics
    spec_gA4_i = bool(
        prim_i["wins"] > max(
            indep_arms["stageA_h_at_gamma_A4"]["wins"],
            indep_arms["stageA2_h_at_gamma_A4"]["wins"],
            indep_arms["stageA3_h_at_gamma_A4"]["wins"],
        )
        and all(v == 0 for v in prim_i["below"].values())
        and indep_shuf["shuffled_h_null_at_gamma_A4"]["emp_p"] <= 0.05
    )
    spec_gA3_i = bool(
        resc_i["wins"] > max(
            indep_arms["stageA_h_at_gamma_eff_A3"]["wins"],
            indep_arms["stageA2_h_at_gamma_eff_A3"]["wins"],
            indep_arms["stageA3_h_at_gamma_eff_A3"]["wins"],
        )
        and all(v == 0 for v in resc_i["below"].values())
        and indep_shuf["shuffled_h_null_at_gamma_eff_A3"]["emp_p"] <= 0.05
    )
    assert summ["gates"]["diagnostics"]["D4a_scale_specific_at_gA4"] == spec_gA4_i
    assert summ["gates"]["diagnostics"]["D4a_scale_specific_at_gA3"] == spec_gA3_i

    return {
        "ok": True,
        "git_head": src["git"]["head"],
        "git_branch": src["git"]["branch"],
        "git_dirty": git_dirty,
        "bundle_sha256": re_bundle,
        "n_files_verified": len(files),
        "n_upstream_pins_verified": len(UPSTREAM_PINS),
        "n_manifest_files_verified": len(src["manifest"]),
        "n_named_arms_verified": len(indep_arms),
        "n_shuffled_perms_regenerated": 200,
        "max_b1_err": max_b1_err,
        "max_b2_err": max_b2_err,
        "max_b3_err": max_b3_err,
        "gates": {k: v for k, v in summ["gates"].items() if k.startswith("gate_")},
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Standalone independent verifier for Rung 31 Stage A.4")
    ap.add_argument("out_dir", nargs="?", type=Path, default=REPO_ROOT / "docs/audits/oil-water-transfer")
    ap.add_argument("--allow-dirty", action="store_true")
    args = ap.parse_args()
    res = verify_dir(args.out_dir, allow_dirty=args.allow_dirty)
    print("CHECK PASS:", json.dumps(res, sort_keys=True))


if __name__ == "__main__":
    main()

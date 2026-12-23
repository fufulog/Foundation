"""Rung 31 Stage A.4 (v1.0) — Zero-Parameter Oil->Water Transfer Cycle.

Closes the physical cyclohexane->water transfer cycle:
    Delta_G_oil->water(M) = Delta_G_vap->water^A3(M) - Delta_G_vap->oil^A4(M)
with ZERO continuous fitted parameters, ZERO empirical lookup tables in the new
oil/transfer bridge, ZERO neural networks, and ZERO protein tuning, strictly from
our immutable sealed Stage A atomic/water/amino-acid library and Stage A.3 water bridge:
  - Block 1: Exact analytical Stokes Minkowski volume V_vdW (1e-15 E(3)+translation
    invariant, closure < 1e-13), tetrahedral chair C6H12 geometry & relative covalent
    contraction f_rel = f_cov(C6H12)/f_cov(H2O), exact pair force balance for all 12
    element-{C,H} pairs, self-consistent zero-pressure Carnahan-Starling + TT-vdW
    cyclohexane liquid EOS (y_cyc, rho_cyc, rho_CH2, dH_vap, Clausius-Mossotti eps_oil,
    exact Pierotti/RFL SPT cavity coeffs c0_oil, c1_oil, gamma_oil^SPT), living vs
    frozen-bulk curved-interface CliffordCLR oil network, and pure 2-solvent
    immiscibility check (H2O & C6H12 in water vs oil).
  - Block 2: Exact Morphometric SPT + full-E(3) TT-oil repulsion/dispersion + Grycuk R6
    Poisson GB on K_SAS,oil (with K_vdW-Born and unscaled f_rel=1.0 ablations, full E(3)
    invariance, Born monotonicity B_R6^oil >= B_R6^water, and N_rays=4096 convergence)
    across all 22 sealed species, benchmarked blind against Radzicka & Wolfenden (1988)
    Biochemistry 27:1664 Table II, column a (14 neutrals) + 4 physiological ions.
  - Block 3A: Read-only zero-fitting repeat transfer on locked Phase 5 panel (1VII, 1CRN,
    1PGB) across 12 named arms (primary gamma_oil->water^A4, whole-scale replacement at
    Stage A.3's gamma_eff^A3, matched clipping-only aromatic/sulfur isolation arm at
    gamma_eff^A3, all 3 prior-scale equal-tension controls at BOTH tensions, frozen null,
    and Stage A/A.2/A.3 anchors) + 200-seed shuffled nulls at BOTH tensions.
  - Block 3B: Hydration-disjoint 3-PDB experimental native-core burial check (1LE1 Trpzip2,
    1L2Y Trp-cage, 1FSD FSD-1; 54 non-GLY side chains, complete N/CA/C/O backbones —
    disjoint from Block 3A and never used in Stages A-A.3, previously used in earlier Rung
    30/31 backbone/contact audits) with exact analytical fractional burial, 200-seed
    AA-weight permutation null, size-residualized partial Spearman, and direct comparison
    against h_A3, h_A2, and h_A.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path
from statistics import fmean
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import brentq
from scipy.stats import rankdata, spearmanr

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

import amino_chemistry as ac
import hydration_zero_point as hzp

SCHEMA_VERSION = "1.0"
T_PHYS_K = hzp.T_PHYS_K
KB_KCAL_PER_MOL_K = hzp.KB_KCAL_PER_MOL_K
BOHR_TO_ANG = hzp.BOHR_TO_ANG
COULOMB_KCAL_ANG = hzp.COULOMB_KCAL_ANG
KCAL_A2_TO_MN_M = 694.77
AA_ORDER_20 = hzp.AA_ORDER_20
AA_TO_CODE = {aa: idx for idx, aa in enumerate(AA_ORDER_20)}
SHUFFLE_SEEDS = hzp.SHUFFLE_SEEDS

STAGEA_DOC = REPO_ROOT / "docs" / "audits" / "amino-chemistry"
STAGEA2_DOC = REPO_ROOT / "docs" / "audits" / "whole-shell-hydration"
STAGEA3_DOC = REPO_ROOT / "docs" / "audits" / "hydration-zero-point"
HYD_DOC = REPO_ROOT / "docs" / "audits" / "hydration-shell"
PDB_UNSEEN_DIR = REPO_ROOT / "experiments" / "lattice_physics" / "data" / "pdb_rung30_v1"
OUT_DOC_DEFAULT = REPO_ROOT / "docs" / "audits" / "oil-water-transfer"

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

# Radzicka & Wolfenden (1988), Biochemistry 27(5):1664-1670, Table II, column a
# Cyclohexane -> Water transfer free energies (kcal/mol at 25 C, pH 7 corrected; + hydrophobic, - hydrophilic)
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
CURVED_RADII_OIL_TEST = (3.5, 5.0, 7.5, 12.0, 16.0)
UNSEEN_PDB_IDS = ("1le1", "1l2y", "1fsd")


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
# Exact Analytical Stokes Volume + Stereographic Minkowski Functionals
# =============================================================================

def _inv_stereo(x: float, y: float, ex: np.ndarray, ey: np.ndarray, npole: np.ndarray) -> np.ndarray:
    r2 = x * x + y * y
    invd = 1.0 / (1.0 + r2)
    return (2.0 * x * invd) * ex + (2.0 * y * invd) * ey + ((r2 - 1.0) * invd) * npole


def _stokes_arc_normal_integral(
    ej: np.ndarray, ca: float, sa: float, a_c: float, b_c: float, r_c: float,
    t1: float, t2: float, dl: float, ex: np.ndarray, ey: np.ndarray, npole: np.ndarray,
) -> np.ndarray:
    """Exact closed-form Stokes integral (1/2) int u x du along an exposed boundary arc
    of cap j (center ej, half-angle alpha with cos=ca, sin=sa) traversed with exposed
    region on the left (decreasing azimuth phi around +ej)."""
    TWO_PI = 2.0 * math.pi
    if sa < 1e-14 or dl < 1e-15:
        return np.zeros(3, dtype=np.float64)
    dphi = dl / sa
    if abs(dphi - TWO_PI) < 1e-12:
        return -math.pi * (sa * sa) * ej
    ref = np.array([1.0, 0.0, 0.0]) if abs(float(ej[0])) < 0.8 else np.array([0.0, 1.0, 0.0])
    ea = np.cross(ej, ref)
    ea /= np.linalg.norm(ea)
    eb = np.cross(ej, ea)
    u1 = _inv_stereo(a_c + r_c * math.cos(t1), b_c + r_c * math.sin(t1), ex, ey, npole)
    tm = 0.5 * (t1 + t2)
    xm = a_c + r_c * math.cos(tm)
    ym = b_c + r_c * math.sin(tm)
    um = _inv_stereo(xm, ym, ex, ey, npole)
    dxm = -r_c * math.sin(tm)
    dym = r_c * math.cos(tm)
    r2 = xm * xm + ym * ym
    invd = 1.0 / (1.0 + r2)
    dr2 = 2.0 * (xm * dxm + ym * dym)
    dudt = (
        (2.0 * dxm * invd - 2.0 * xm * dr2 * invd * invd) * ex
        + (2.0 * dym * invd - 2.0 * ym * dr2 * invd * invd) * ey
        + (2.0 * dr2 * invd * invd) * npole
    )
    u2 = _inv_stereo(a_c + r_c * math.cos(t2), b_c + r_c * math.sin(t2), ex, ey, npole)
    if float(np.dot(np.cross(um, dudt), ej)) < 0.0:
        phi1 = math.atan2(float(np.dot(u1, eb)), float(np.dot(u1, ea)))
    else:
        phi1 = math.atan2(float(np.dot(u2, eb)), float(np.dot(u2, ea)))
    phi2 = phi1 - dphi
    i2 = 0.5 * (sa * sa * phi2 * ej - sa * ca * (math.sin(phi2) * ea - math.cos(phi2) * eb))
    i1 = 0.5 * (sa * sa * phi1 * ej - sa * ca * (math.sin(phi1) * ea - math.cos(phi1) * eb))
    return i2 - i1


def exact_union_minkowski_V_A_H(C: np.ndarray, R: np.ndarray) -> Tuple[float, float, float, float, float, int, float]:
    """Exact analytical volume V (via Stokes' theorem on S^2), surface area A, integrated
    mean curvature H (H_sph + H_seam), H_sph, H_seam, Euler characteristic chi, and
    closed-surface translation closure ||sum_i R_i^2 m_i|| of union_i B(C[i], R[i])."""
    C = np.asarray(C, dtype=np.float64)
    R = np.asarray(R, dtype=np.float64)
    chi = hzp.exact_ball_union_euler_char(C, R)
    keep_idx = []
    for i in range(len(R)):
        if not any(float(np.linalg.norm(C[i] - C[j])) < 1e-12 and abs(float(R[i] - R[j])) < 1e-12 for j in range(i)):
            keep_idx.append(i)
    C = C[keep_idx]
    R = R[keep_idx]
    n = len(R)
    dm = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1))
    V_tot = 0.0
    A_tot = 0.0
    H_sph = 0.0
    H_seam = 0.0
    closure_vec = np.zeros(3, dtype=np.float64)
    TWO_PI = 2.0 * math.pi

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
        keep = (d > 1e-12) & (d < Ri + rn - 1e-12) & (d + rn > Ri + 1e-12)
        if not np.any(keep):
            om = 4.0 * math.pi
            A_tot += Ri * Ri * om
            H_sph += Ri * om
            V_tot += (Ri ** 3) * om / 3.0
            continue
        dv, d, rn = dv[keep], d[keep], rn[keep]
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
            closure_vec += (Ri ** 2) * mi
            beta = math.acos(max(-1.0, min(1.0, (Ri * Ri + float(rn[0]) ** 2 - float(d[0]) ** 2) / (2.0 * Ri * float(rn[0])))))
            H_seam -= 0.25 * beta * (2.0 * math.pi * Ri * float(SA[0]))
            continue

        best_gap = -1.0
        N_pole = U[0].copy()
        for q_i in range(m):
            cand = U[q_i]
            gap = float(np.min(np.abs(U @ cand - CA)))
            if gap > best_gap:
                best_gap, N_pole = gap, cand.copy()
        if best_gap < 5e-2:
            for q_i in range(m):
                u0 = U[q_i]
                ref = np.array([1.0, 0.0, 0.0]) if abs(u0[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
                e1 = np.cross(u0, ref); e1 /= np.linalg.norm(e1); e2 = np.cross(u0, e1)
                a0 = math.acos(float(CA[q_i]))
                for step in range(1, 64):
                    r_ang = min(0.5 * a0, 0.05 * (step / 8.0))
                    phi = step * 2.399963229728653
                    cand = math.cos(r_ang) * u0 + math.sin(r_ang) * (math.cos(phi) * e1 + math.sin(phi) * e2)
                    cand /= np.linalg.norm(cand)
                    if float(cand @ u0) <= float(CA[q_i]) + 1e-5:
                        continue
                    gap = float(np.min(np.abs(U @ cand - CA)))
                    if gap > best_gap:
                        best_gap, N_pole = gap, cand
                    if best_gap > 0.15:
                        break
                if best_gap > 0.15:
                    break
            if best_gap < 5e-2:
                golden = math.pi * (3.0 - math.sqrt(5.0))
                for k in range(256):
                    z = 1.0 - 2.0 * (k + 0.5) / 256.0
                    r_xy = math.sqrt(max(0.0, 1.0 - z * z))
                    cand = np.array([r_xy * math.cos(golden * k), r_xy * math.sin(golden * k), z])
                    dots = U @ cand
                    if np.any(dots > CA + 1e-5):
                        gap = float(np.min(np.abs(dots - CA)))
                        if gap > best_gap:
                            best_gap, N_pole = gap, cand

        ref = np.array([1.0, 0.0, 0.0]) if abs(N_pole[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        ex = np.cross(N_pole, ref); ex /= np.linalg.norm(ex); ey = np.cross(N_pole, ex)
        ux, uy, uz = U @ ex, U @ ey, U @ N_pole
        Dj = CA - uz
        a, b_c, rho, is_outer = ux / Dj, uy / Dj, SA / np.abs(Dj), Dj < 0.0
        om = 0.0
        mi = np.zeros(3, dtype=np.float64)
        for j in range(m):
            aj, bj, rj, sj, cj_val = float(a[j]), float(b_c[j]), float(rho[j]), float(SA[j]), float(CA[j])
            blocked, fb = [], False
            for k in range(m):
                if k == j:
                    continue
                ak, bk, rk = float(a[k]), float(b_c[k]), float(rho[k])
                dist = math.hypot(ak - aj, bk - bj)
                if not is_outer[k]:
                    if dist >= rj + rk - 1e-13:
                        continue
                    if dist + rj <= rk + 1e-13:
                        fb = True; break
                    if dist + rk <= rj + 1e-13:
                        continue
                    g = math.acos(max(-1.0, min(1.0, (rj * rj + dist * dist - rk * rk) / (2.0 * rj * dist))))
                    p = math.atan2(bk - bj, ak - aj); lo, hi = p - g, p + g
                else:
                    if dist + rj <= rk - 1e-13:
                        continue
                    if dist >= rj + rk - 1e-13 or dist + rk <= rj + 1e-13:
                        fb = True; break
                    g = math.acos(max(-1.0, min(1.0, (rj * rj + dist * dist - rk * rk) / (2.0 * rj * dist))))
                    p = math.atan2(bk - bj, ak - aj); lo, hi = p + g, p - g + TWO_PI
                lo_m, span = lo % TWO_PI, hi - lo
                if span >= TWO_PI - 1e-13:
                    fb = True; break
                if span <= 1e-13:
                    continue
                if lo_m + span <= TWO_PI:
                    blocked.append((lo_m, lo_m + span))
                else:
                    blocked.append((lo_m, TWO_PI)); blocked.append((0.0, lo_m + span - TWO_PI))
            if fb:
                continue
            sgn = 1.0 if is_outer[j] else -1.0
            beta = math.acos(max(-1.0, min(1.0, (Ri * Ri + float(rn[j]) ** 2 - float(d[j]) ** 2) / (2.0 * Ri * float(rn[j])))))
            if not blocked:
                da, dl = hzp._stereo_arc_solid_and_len(aj, bj, rj, sj, 0.0, TWO_PI)
                om += sgn * da
                H_seam -= 0.25 * beta * Ri * dl
                mi += _stokes_arc_normal_integral(U[j], cj_val, sj, aj, bj, rj, 0.0, TWO_PI, dl, ex, ey, N_pole)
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
                    da, dl = hzp._stereo_arc_solid_and_len(aj, bj, rj, sj, cur, lo)
                    om += sgn * da
                    H_seam -= 0.25 * beta * Ri * dl
                    mi += _stokes_arc_normal_integral(U[j], cj_val, sj, aj, bj, rj, cur, lo, dl, ex, ey, N_pole)
                cur = max(cur, hi)
            if cur < TWO_PI - 1e-13:
                da, dl = hzp._stereo_arc_solid_and_len(aj, bj, rj, sj, cur, TWO_PI)
                om += sgn * da
                H_seam -= 0.25 * beta * Ri * dl
                mi += _stokes_arc_normal_integral(U[j], cj_val, sj, aj, bj, rj, cur, TWO_PI, dl, ex, ey, N_pole)
        om = max(0.0, min(4.0 * math.pi, om))
        A_tot += Ri * Ri * om
        H_sph += Ri * om
        V_tot += ((Ri ** 3) * om + (Ri ** 2) * float(np.dot(ci, mi))) / 3.0
        closure_vec += (Ri ** 2) * mi
    return V_tot, A_tot, H_sph + H_seam, H_sph, H_seam, chi, float(np.linalg.norm(closure_vec))


def build_chair_cyclohexane() -> Tuple[List[str], np.ndarray]:
    """Exact idealized tetrahedral chair cyclohexane C6H12 (r_CC = 1.54 A, r_CH = 1.09 A,
    tetrahedral bond angle arccos(-1/3), D3d symmetry)."""
    r_cc, r_ch = 1.54, 1.09
    r_ring = r_cc * 2.0 * math.sqrt(2.0) / 3.0
    h_z = r_cc / 6.0
    cs = [
        np.array([r_ring * math.cos(k * math.pi / 3.0), r_ring * math.sin(k * math.pi / 3.0), h_z if k % 2 == 0 else -h_z], dtype=np.float64)
        for k in range(6)
    ]
    elems = ["C"] * 6
    coords = list(cs)
    ca = math.sqrt(1.0 / 3.0)
    sa = math.sqrt(2.0 / 3.0)
    for k in range(6):
        c = cs[k]
        u1 = cs[(k - 1) % 6] - c; u1 /= np.linalg.norm(u1)
        u2 = cs[(k + 1) % 6] - c; u2 /= np.linalg.norm(u2)
        bis = -(u1 + u2); bis /= np.linalg.norm(bis)
        perp = np.cross(u1, u2); perp /= np.linalg.norm(perp)
        elems.extend(["H", "H"])
        coords.append(c + r_ch * (ca * bis + sa * perp))
        coords.append(c + r_ch * (ca * bis - sa * perp))
    return elems, np.asarray(coords, dtype=np.float64)


def g_cs(y: float) -> float:
    return (1.0 + y + y * y - y ** 3) / (y * ((1.0 - y) ** 3))


# =============================================================================
# Block 1: Liquid Cyclohexane EOS, Living Curved CLR, Pair Force Balance & 2-Solvent Check
# =============================================================================

def eval_molecule_in_oil(
    elems: List[str], xyz: np.ndarray, q_esp: np.ndarray,
    el_by_sym: Dict[str, Dict[str, Any]], oil_pair_fb: Dict[str, Dict[str, float]],
    rho_ch2: float, f_scale: float, r_probe_c: float,
    c0_oil: float, c1_oil: float, gamma_oil: float, eps_oil: float,
    born_offset: float, n_rays: int = 2048,
) -> Dict[str, Any]:
    r_vdw = np.array([float(el_by_sym[s]["R_vdW_ang"]) for s in elems], dtype=np.float64)
    v_vdw, a_vdw, h_vdw, h_sph, h_seam, chi, cl_norm = exact_union_minkowski_V_A_H(xyz, r_vdw)
    w_cav = c0_oil * float(chi) + c1_oil * h_vdw + gamma_oil * a_vdw

    r_sas_oil = r_vdw + r_probe_c
    dg_disp = 0.0
    dg_rep = 0.0
    for i, sym in enumerate(elems):
        pc = oil_pair_fb[f"{sym}-C"]
        ph = oil_pair_fb[f"{sym}-H"]
        idc, idh, irc, irh = hzp.ray_tt_shell_integrals(
            xyz, r_sas_oil, i, pc["b_ang_inv"], ph["b_ang_inv"], n_rays=n_rays
        )
        dg_disp -= rho_ch2 * f_scale * (pc["C6_kcal_A6"] * idc + 2.0 * ph["C6_kcal_A6"] * idh)
        dg_rep += rho_ch2 * f_scale * (pc["A_kcal"] * irc + 2.0 * ph["A_kcal"] * irh)

    r_born = r_vdw + born_offset
    b_cfa = np.zeros(len(elems), dtype=np.float64)
    b_r6 = np.zeros(len(elems), dtype=np.float64)
    for i in range(len(elems)):
        a4, a6 = hzp.ray_born_cfa_and_r6(xyz, r_born, i, n_rays=n_rays)
        b_cfa[i] = 1.0 / a4
        b_r6[i] = a6 ** (-1.0 / 3.0)

    pref = -0.5 * (1.0 - 1.0 / eps_oil) * COULOMB_KCAL_ANG
    dg_elec = 0.0
    for i in range(len(elems)):
        qi = float(q_esp[i])
        if qi == 0.0:
            continue
        for j in range(len(elems)):
            qj = float(q_esp[j])
            if qj == 0.0:
                continue
            r2 = float(np.sum((xyz[i] - xyz[j]) ** 2))
            bb = b_r6[i] * b_r6[j]
            dg_elec += pref * qi * qj / math.sqrt(r2 + bb * math.exp(-r2 / (4.0 * bb)))

    return {
        "V_vdW_A3": v_vdw, "A_vdW_A2": a_vdw, "H_vdW_A": h_vdw,
        "H_sph_A": h_sph, "H_seam_A": h_seam, "chi_vdW": chi,
        "stokes_closure_norm": cl_norm,
        "W_cav_oil_kcal": w_cav,
        "dG_disp_oil_kcal": dg_disp, "dG_rep_oil_kcal": dg_rep,
        "dG_vdW_oil_kcal": dg_disp + dg_rep,
        "dG_elec_oil_kcal": dg_elec,
        "dG_vap_to_oil_kcal": w_cav + dg_disp + dg_rep + dg_elec,
        "born_radii_CFA_oil_ang": b_cfa.tolist(),
        "born_radii_R6_oil_ang": b_r6.tolist(),
        "min_B_R6_oil_minus_R_born_ang": float(np.min(b_r6 - r_born)),
        "min_B_CFA_oil_minus_B_R6_oil_ang": float(np.min(b_cfa - b_r6)),
    }


def _solve_oil_eos_arm(
    el_by_sym: Dict[str, Dict[str, Any]], oil_pair_fb: Dict[str, Dict[str, float]],
    cyc_elems: List[str], cyc_xyz: np.ndarray,
    v_cyc: float, r_cyc: float, f_scale: float, kbt: float,
) -> Dict[str, Any]:
    r_c = float(el_by_sym["C"]["R_vdW_ang"])
    cyc_r = np.array([float(el_by_sym[s]["R_vdW_ang"]) for s in cyc_elems], dtype=np.float64)
    r_sas = cyc_r + r_c
    i_disp = 0.0
    i_rep = 0.0
    for i, sym in enumerate(cyc_elems):
        pc = oil_pair_fb[f"{sym}-C"]
        ph = oil_pair_fb[f"{sym}-H"]
        idc, idh, irc, irh = hzp.ray_tt_shell_integrals(
            cyc_xyz, r_sas, i, pc["b_ang_inv"], ph["b_ang_inv"], n_rays=2048
        )
        i_disp -= pc["C6_kcal_A6"] * idc + 2.0 * ph["C6_kcal_A6"] * idh
        i_rep += pc["A_kcal"] * irc + 2.0 * ph["A_kcal"] * irh
    i_self_raw = i_disp + i_rep
    a_cyc = -3.0 * f_scale * i_self_raw
    rhs = a_cyc / (kbt * v_cyc)
    y_cyc = float(brentq(lambda y: g_cs(y) - rhs, 0.25, 0.85, xtol=1e-15, rtol=1e-15))
    cs_res = abs(g_cs(y_cyc) - rhs)
    rho_cyc = y_cyc / v_cyc
    rho_ch2 = 6.0 * rho_cyc
    dh_vap = a_cyc * rho_cyc + kbt
    alpha_ch2_free = (float(el_by_sym["C"]["alpha_kw_au"]) + 2.0 * float(el_by_sym["H"]["alpha_kw_au"])) * (BOHR_TO_ANG ** 3)
    alpha_ch2_eff = f_scale * alpha_ch2_free
    phi_oil, eps_oil = hzp.clausius_mossotti_eps_inf(rho_ch2, alpha_ch2_eff)
    c0_oil = -kbt * math.log(1.0 - y_cyc)
    c1_oil = (3.0 * y_cyc * kbt) / (4.0 * math.pi * (1.0 - y_cyc) * r_cyc)
    z_rat = y_cyc / (1.0 - y_cyc)
    gamma_oil = (kbt / (4.0 * math.pi * r_cyc * r_cyc)) * (3.0 * z_rat + 4.5 * z_rat * z_rat)
    return {
        "f_scale": f_scale,
        "I_self_disp_raw_kcal_A3": i_disp,
        "I_self_rep_raw_kcal_A3": i_rep,
        "I_self_raw_kcal_A3": i_self_raw,
        "a_cyc_kcal_A3": a_cyc,
        "eos_rhs_dimensionless": rhs,
        "y_cyc_packing": y_cyc,
        "cs_eos_residual": cs_res,
        "rho_cyc_A_inv3": rho_cyc,
        "rho_CH2_A_inv3": rho_ch2,
        "dH_vap_kcal": dh_vap,
        "alpha_CH2_free_A3": alpha_ch2_free,
        "alpha_CH2_eff_A3": alpha_ch2_eff,
        "phi_CM_oil": phi_oil,
        "eps_oil": eps_oil,
        "n_optical_oil": math.sqrt(eps_oil),
        "spt_c0_oil_kcal": c0_oil,
        "spt_c1_oil_kcal_per_A": c1_oil,
        "gamma_oil_SPT_kcal_per_A2": gamma_oil,
        "gamma_oil_SPT_mN_per_m": gamma_oil * KCAL_A2_TO_MN_M,
    }


def compute_block1_oil_eos(
    b1_stagea: Dict[str, Any], b2_stagea: Dict[str, Any], b1_a3: Dict[str, Any],
) -> Dict[str, Any]:
    kbt = KB_KCAL_PER_MOL_K * T_PHYS_K
    cyc_elems, cyc_xyz = build_chair_cyclohexane()
    mon = b2_stagea["monomer"]
    w_elems = ["O", "H", "H"]
    w_xyz = np.asarray(mon["xyz_ang"], dtype=np.float64)
    w_q = np.asarray(mon["q_esp"], dtype=np.float64)

    by_arm: Dict[str, Any] = {}
    for arm_name in ("living", "frozen"):
        el_raw = b1_stagea["arms"][arm_name]["elements"]
        el_by_sym = {v["symbol"]: v for v in el_raw.values()}
        pr = b1_stagea["arms"][arm_name]["pairs"]

        oil_pair_fb: Dict[str, Dict[str, float]] = {}
        for s in ("H", "C", "N", "O", "P", "S"):
            for s_oil in ("C", "H"):
                pk = f"{s}-{s_oil}" if f"{s}-{s_oil}" in pr else f"{s_oil}-{s}"
                oil_pair_fb[f"{s}-{s_oil}"] = hzp.tt_pair_force_balance(pr[pk])

        # Exact analytical Stokes Minkowski functionals on H2O and chair C6H12
        w_rad = np.array([float(el_by_sym[s]["R_vdW_ang"]) for s in w_elems], dtype=np.float64)
        vw, aw, hw, _, _, chi_w, cl_w = exact_union_minkowski_V_A_H(w_xyz, w_rad)
        vw_free = float(sum((4.0 * math.pi / 3.0) * (r ** 3) for r in w_rad))
        f_cov_w = vw / vw_free

        cyc_rad = np.array([float(el_by_sym[s]["R_vdW_ang"]) for s in cyc_elems], dtype=np.float64)
        vc, ac_a, hc, _, _, chi_c, cl_c = exact_union_minkowski_V_A_H(cyc_xyz, cyc_rad)
        vc_free = float(sum((4.0 * math.pi / 3.0) * (r ** 3) for r in cyc_rad))
        f_cov_c = vc / vc_free
        f_rel = f_cov_c / f_cov_w
        r_cyc = (3.0 * vc / (4.0 * math.pi)) ** (1.0 / 3.0)

        eos_primary = _solve_oil_eos_arm(el_by_sym, oil_pair_fb, cyc_elems, cyc_xyz, vc, r_cyc, f_rel, kbt)
        eos_unscaled = _solve_oil_eos_arm(el_by_sym, oil_pair_fb, cyc_elems, cyc_xyz, vc, r_cyc, 1.0, kbt)

        # Living oil-interface CliffordCLR RK4 + curved cavity test (anchored to gamma_oil^SPT * pi R_cyc^2)
        r_bulk, c_bulk, c_surf = 6.0, 5.0 / 6.0, 5.0 / 8.0
        k_bulk = hzp._solve_clr_eq(c_bulk, r_bulk)
        k_surf = hzp._solve_clr_eq(c_surf, r_bulk)
        v_bulk = hzp._clr_V(k_bulk, c_bulk, r_bulk)
        df_surf_oil = eos_primary["gamma_oil_SPT_kcal_per_A2"] * (math.pi * r_cyc * r_cyc)
        lam_oil = df_surf_oil / (-v_bulk)
        ode_des = hzp._rk4_water_clr(k_bulk, c_surf, lam_oil, r=r_bulk)
        ode_heal = hzp._rk4_water_clr(ode_des["k_end"], c_bulk, lam_oil, r=r_bulk)
        ode_zero_ctrl = hzp._rk4_water_clr(0.0, c_bulk, lam_oil, r=r_bulk)

        r_nn_oil = 2.0 * r_cyc
        curved_clr = []
        for r_s in CURVED_RADII_OIL_TEST:
            f_blk = 0.5 * (1.0 - r_nn_oil / (2.0 * r_s))
            c_loc = c_bulk * (1.0 - 0.5 * f_blk)
            k_loc = hzp._solve_clr_eq(c_loc, r_bulk)
            df_liv = lam_oil * (hzp._clr_V(k_loc, c_loc, r_bulk) - v_bulk)
            df_frz = lam_oil * (hzp._clr_V(k_bulk, c_loc, r_bulk) - v_bulk)
            curved_clr.append({
                "R_SAS_ang": r_s, "f_block": f_blk, "c_local": c_loc,
                "K_eq_living": k_loc, "dF_living_kcal": df_liv,
                "dF_frozen_bulk_kcal": df_frz, "living_lt_frozen": bool(df_liv < df_frz),
            })

        # Pure 2-solvent immiscibility check (H2O and C6H12 in sealed Stage A.3 water vs Stage A.4 oil)
        a3_arm = b1_a3["by_arm"][arm_name]
        w_pair_fb = a3_arm["tt_pair_force_balance"]
        r_w = float(a3_arm["R_w_vdW_ang"])
        r_c = float(el_by_sym["C"]["R_vdW_ang"])

        def _in_water(elems_m: List[str], xyz_m: np.ndarray, q_m: np.ndarray) -> Dict[str, float]:
            rad_m = np.array([float(el_by_sym[s]["R_vdW_ang"]) for s in elems_m], dtype=np.float64)
            _, am, hm, _, _, chim, _ = exact_union_minkowski_V_A_H(xyz_m, rad_m)
            wcav = float(a3_arm["rspt_c0_kcal"]) * chim + float(a3_arm["rspt_c1_kcal_per_A"]) * hm + float(a3_arm["rspt_c2_gamma_CP_kcal_per_A2"]) * am
            rsas = rad_m + r_w
            rho_t = float(b1_a3["rho_tet_A_inv3"])
            dd = dr = 0.0
            for i_a, sym_a in enumerate(elems_m):
                po = w_pair_fb[f"{sym_a}-O"]
                ph = w_pair_fb[f"{sym_a}-H"]
                ido, idh, iro, irh = hzp.ray_tt_shell_integrals(xyz_m, rsas, i_a, po["b_ang_inv"], ph["b_ang_inv"], n_rays=2048)
                dd -= rho_t * (po["C6_kcal_A6"] * ido + 2.0 * ph["C6_kcal_A6"] * idh)
                dr += rho_t * (po["A_kcal"] * iro + 2.0 * ph["A_kcal"] * irh)
            br6 = np.array([hzp.ray_born_cfa_and_r6(xyz_m, rad_m, i_a, n_rays=2048)[1] ** (-1.0 / 3.0) for i_a in range(len(elems_m))])
            pref_w = -0.5 * (1.0 - 1.0 / float(a3_arm["eps_w_tet"])) * COULOMB_KCAL_ANG
            de = 0.0
            for i_a in range(len(elems_m)):
                if float(q_m[i_a]) == 0.0:
                    continue
                for j_a in range(len(elems_m)):
                    if float(q_m[j_a]) == 0.0:
                        continue
                    r2 = float(np.sum((xyz_m[i_a] - xyz_m[j_a]) ** 2))
                    bb = br6[i_a] * br6[j_a]
                    de += pref_w * float(q_m[i_a]) * float(q_m[j_a]) / math.sqrt(r2 + bb * math.exp(-r2 / (4.0 * bb)))
            return {"W_cav": wcav, "dG_vdW": dd + dr, "dG_elec": de, "dG_vap_to_water": wcav + dd + dr + de}

        h2o_w = _in_water(w_elems, w_xyz, w_q)
        cyc_w = _in_water(cyc_elems, cyc_xyz, np.zeros(len(cyc_elems)))
        h2o_o = eval_molecule_in_oil(
            w_elems, w_xyz, w_q, el_by_sym, oil_pair_fb,
            eos_primary["rho_CH2_A_inv3"], f_rel, r_c,
            eos_primary["spt_c0_oil_kcal"], eos_primary["spt_c1_oil_kcal_per_A"],
            eos_primary["gamma_oil_SPT_kcal_per_A2"], eos_primary["eps_oil"], born_offset=r_c, n_rays=2048,
        )
        cyc_o = eval_molecule_in_oil(
            cyc_elems, cyc_xyz, np.zeros(len(cyc_elems)), el_by_sym, oil_pair_fb,
            eos_primary["rho_CH2_A_inv3"], f_rel, r_c,
            eos_primary["spt_c0_oil_kcal"], eos_primary["spt_c1_oil_kcal_per_A"],
            eos_primary["gamma_oil_SPT_kcal_per_A2"], eos_primary["eps_oil"], born_offset=r_c, n_rays=2048,
        )

        by_arm[arm_name] = {
            "R_C_vdW_ang": r_c,
            "water_monomer_geometry": {
                "V_vdW_A3": vw, "V_free_A3": vw_free, "A_vdW_A2": aw, "H_vdW_A": hw,
                "chi_vdW": chi_w, "stokes_closure_norm": cl_w, "f_cov": f_cov_w,
            },
            "cyclohexane_geometry": {
                "V_vdW_A3": vc, "V_free_A3": vc_free, "A_vdW_A2": ac_a, "H_vdW_A": hc,
                "chi_vdW": chi_c, "stokes_closure_norm": cl_c, "f_cov": f_cov_c,
                "R_cyc_eq_ang": r_cyc,
            },
            "f_rel_covalent_contraction": f_rel,
            "tt_oil_pair_force_balance": oil_pair_fb,
            "eos_primary": eos_primary,
            "eos_unscaled_frel1": eos_unscaled,
            "living_oil_clr": {
                "r_bulk": r_bulk, "c_bulk": c_bulk, "c_surf": c_surf,
                "K_bulk": k_bulk, "K_surf": k_surf, "V_bulk": v_bulk,
                "dF_surf_oil_kcal": df_surf_oil, "Lambda_oil_kcal": lam_oil,
                "R_crit_oil_ang": 2.5 * r_nn_oil,
                "ode_bulk_to_wall": ode_des, "ode_wall_to_bulk": ode_heal,
                "ode_wall_exact_zero_control": ode_zero_ctrl,
                "curved_interface_living_vs_frozen": curved_clr,
            },
            "two_solvent_immiscibility": {
                "H2O_in_water_kcal": h2o_w["dG_vap_to_water"],
                "H2O_in_oil_kcal": h2o_o["dG_vap_to_oil_kcal"],
                "H2O_oil_to_water_kcal": h2o_w["dG_vap_to_water"] - h2o_o["dG_vap_to_oil_kcal"],
                "C6H12_in_water_kcal": cyc_w["dG_vap_to_water"],
                "C6H12_in_oil_kcal": cyc_o["dG_vap_to_oil_kcal"],
                "C6H12_oil_to_water_kcal": cyc_w["dG_vap_to_water"] - cyc_o["dG_vap_to_oil_kcal"],
            },
        }

    dl = by_arm["living"]
    return {
        "schema": "rung31_stageA4_block1_oil_eos_v1_0",
        "T_K": T_PHYS_K,
        "kBT_kcal": kbt,
        "gamma_CP_water_kcal_per_A2": float(b1_a3["gamma_CP_kcal_per_A2"]),
        "f_rel_covalent_contraction": dl["f_rel_covalent_contraction"],
        "y_cyc_packing": dl["eos_primary"]["y_cyc_packing"],
        "rho_CH2_A_inv3": dl["eos_primary"]["rho_CH2_A_inv3"],
        "dH_vap_kcal": dl["eos_primary"]["dH_vap_kcal"],
        "eps_oil": dl["eos_primary"]["eps_oil"],
        "gamma_oil_SPT_kcal_per_A2": dl["eos_primary"]["gamma_oil_SPT_kcal_per_A2"],
        "gamma_oil_SPT_mN_per_m": dl["eos_primary"]["gamma_oil_SPT_mN_per_m"],
        "by_arm": by_arm,
    }


# =============================================================================
# Block 2: Oil->Water Transfer Across All 22 Species & Blind RW1988 Benchmark
# =============================================================================

def _rw1988_metrics(vals: List[float], exp: List[float]) -> Dict[str, float]:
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


def compute_block2_oil_water_aa(
    b1_stagea: Dict[str, Any], b4_stagea: Dict[str, Any],
    b1_a3: Dict[str, Any], b2_a3: Dict[str, Any], b1_a4: Dict[str, Any],
) -> Dict[str, Any]:
    species_names = sorted(b4_stagea["species"].keys())
    # Deterministic SO(3) rotation + O(3) reflection + non-zero translation for full E(3) check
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

    arms_out: Dict[str, Any] = {}
    for arm_name in ("living", "frozen"):
        el_by_sym = {v["symbol"]: v for v in b1_stagea["arms"][arm_name]["elements"].values()}
        arm_oil = b1_a4["by_arm"][arm_name]
        eos_p = arm_oil["eos_primary"]
        eos_u = arm_oil["eos_unscaled_frel1"]
        oil_fb = arm_oil["tt_oil_pair_force_balance"]
        r_c = float(arm_oil["R_C_vdW_ang"])
        f_rel = float(arm_oil["f_rel_covalent_contraction"])
        a3_sp_map = b2_a3["arms"][arm_name]["species"]

        sp_out: Dict[str, Any] = {}
        max_e3 = {k: 0.0 for k in ("V_vdW", "A_vdW", "H_vdW", "W_cav_oil", "dG_vdW_oil", "dG_elec_oil")}
        max_quad_diff = 0.0
        max_closure = 0.0
        min_b_oil_minus_rb = float("inf")
        min_bcfa_minus_br6 = float("inf")
        min_boil_minus_bwat = float("inf")

        for sp in species_names:
            sp_rec = b4_stagea["species"][sp]
            elems = list(sp_rec["symbols"])
            xyz = np.asarray(sp_rec["xyz_ang"], dtype=np.float64)
            q_esp = np.asarray(sp_rec["q_esp"], dtype=np.float64)
            a3_sp = a3_sp_map[sp]
            dg_water = float(a3_sp["dG_hyd_A3_kcal"])
            sasa_water = float(a3_sp["sasa_total_A2"])
            b_r6_water = np.asarray(a3_sp["born_radii_R6_ang"], dtype=np.float64)

            oil_res = eval_molecule_in_oil(
                elems, xyz, q_esp, el_by_sym, oil_fb,
                eos_p["rho_CH2_A_inv3"], f_rel, r_c,
                eos_p["spt_c0_oil_kcal"], eos_p["spt_c1_oil_kcal_per_A"],
                eos_p["gamma_oil_SPT_kcal_per_A2"], eos_p["eps_oil"], born_offset=r_c, n_rays=2048,
            )
            # Sensitivity ablation 1: K_vdW unshifted oil Born boundary
            oil_kvdw = eval_molecule_in_oil(
                elems, xyz, q_esp, el_by_sym, oil_fb,
                eos_p["rho_CH2_A_inv3"], f_rel, r_c,
                eos_p["spt_c0_oil_kcal"], eos_p["spt_c1_oil_kcal_per_A"],
                eos_p["gamma_oil_SPT_kcal_per_A2"], eos_p["eps_oil"], born_offset=0.0, n_rays=2048,
            )
            # Sensitivity ablation 2: unscaled f_rel = 1.0 cyclohexane EOS (with K_SAS,oil Born)
            oil_f1 = eval_molecule_in_oil(
                elems, xyz, q_esp, el_by_sym, oil_fb,
                eos_u["rho_CH2_A_inv3"], 1.0, r_c,
                eos_u["spt_c0_oil_kcal"], eos_u["spt_c1_oil_kcal_per_A"],
                eos_u["gamma_oil_SPT_kcal_per_A2"], eos_u["eps_oil"], born_offset=r_c, n_rays=2048,
            )

            dg_o2w = dg_water - oil_res["dG_vap_to_oil_kcal"]
            dg_o2w_kvdw = dg_water - oil_kvdw["dG_vap_to_oil_kcal"]
            dg_o2w_f1 = dg_water - oil_f1["dG_vap_to_oil_kcal"]

            b_r6_oil = np.asarray(oil_res["born_radii_R6_oil_ang"], dtype=np.float64)
            boil_m_bwat = float(np.min(b_r6_oil - b_r6_water))
            min_boil_minus_bwat = min(min_boil_minus_bwat, boil_m_bwat)
            min_b_oil_minus_rb = min(min_b_oil_minus_rb, oil_res["min_B_R6_oil_minus_R_born_ang"])
            min_bcfa_minus_br6 = min(min_bcfa_minus_br6, oil_res["min_B_CFA_oil_minus_B_R6_oil_ang"])
            max_closure = max(max_closure, oil_res["stokes_closure_norm"])

            entry: Dict[str, Any] = {
                "analog": sp_rec["analog"],
                "charge": int(sp_rec["charge"]),
                "sasa_water_A2": sasa_water,
                "V_vdW_A3": oil_res["V_vdW_A3"],
                "A_vdW_A2": oil_res["A_vdW_A2"],
                "H_vdW_A": oil_res["H_vdW_A"],
                "chi_vdW": oil_res["chi_vdW"],
                "stokes_closure_norm": oil_res["stokes_closure_norm"],
                "W_cav_oil_kcal": oil_res["W_cav_oil_kcal"],
                "dG_disp_oil_kcal": oil_res["dG_disp_oil_kcal"],
                "dG_rep_oil_kcal": oil_res["dG_rep_oil_kcal"],
                "dG_vdW_oil_kcal": oil_res["dG_vdW_oil_kcal"],
                "dG_elec_oil_kcal": oil_res["dG_elec_oil_kcal"],
                "dG_vap_to_oil_kcal": oil_res["dG_vap_to_oil_kcal"],
                "dG_vap_to_water_A3_kcal": dg_water,
                "dG_oil_to_water_A4_kcal": dg_o2w,
                "ablation_KvdW_born_oil_to_water_kcal": dg_o2w_kvdw,
                "ablation_unscaled_frel1_oil_to_water_kcal": dg_o2w_f1,
                "rw1988_neutral14_kcal": RW1988_NEUTRAL14_KCAL.get(sp),
                "min_B_R6_oil_minus_R_born_ang": oil_res["min_B_R6_oil_minus_R_born_ang"],
                "min_B_CFA_oil_minus_B_R6_oil_ang": oil_res["min_B_CFA_oil_minus_B_R6_oil_ang"],
                "min_B_R6_oil_minus_B_R6_water_ang": boil_m_bwat,
                "born_radii_R6_oil_ang": oil_res["born_radii_R6_oil_ang"],
            }

            if arm_name == "living":
                # Full E(3) invariance (SO(3) rot + O(3) refl + translation) & 4096-ray convergence
                e3_sp = {k: 0.0 for k in max_e3}
                for R_op in (R_rot, R_refl):
                    xyz_t = xyz @ R_op.T + T_shift
                    ot = eval_molecule_in_oil(
                        elems, xyz_t, q_esp, el_by_sym, oil_fb,
                        eos_p["rho_CH2_A_inv3"], f_rel, r_c,
                        eos_p["spt_c0_oil_kcal"], eos_p["spt_c1_oil_kcal_per_A"],
                        eos_p["gamma_oil_SPT_kcal_per_A2"], eos_p["eps_oil"], born_offset=r_c, n_rays=2048,
                    )
                    pairs_chk = [
                        ("V_vdW", oil_res["V_vdW_A3"], ot["V_vdW_A3"]),
                        ("A_vdW", oil_res["A_vdW_A2"], ot["A_vdW_A2"]),
                        ("H_vdW", oil_res["H_vdW_A"], ot["H_vdW_A"]),
                        ("W_cav_oil", oil_res["W_cav_oil_kcal"], ot["W_cav_oil_kcal"]),
                        ("dG_vdW_oil", oil_res["dG_vdW_oil_kcal"], ot["dG_vdW_oil_kcal"]),
                        ("dG_elec_oil", oil_res["dG_elec_oil_kcal"], ot["dG_elec_oil_kcal"]),
                    ]
                    for k_e, v0, vt in pairs_chk:
                        err = abs(v0 - vt) / max(1.0, abs(v0))
                        e3_sp[k_e] = max(e3_sp[k_e], err)
                        max_e3[k_e] = max(max_e3[k_e], err)
                oil_4096 = eval_molecule_in_oil(
                    elems, xyz, q_esp, el_by_sym, oil_fb,
                    eos_p["rho_CH2_A_inv3"], f_rel, r_c,
                    eos_p["spt_c0_oil_kcal"], eos_p["spt_c1_oil_kcal_per_A"],
                    eos_p["gamma_oil_SPT_kcal_per_A2"], eos_p["eps_oil"], born_offset=r_c, n_rays=4096,
                )
                q_diff = abs(oil_res["dG_vap_to_oil_kcal"] - oil_4096["dG_vap_to_oil_kcal"])
                max_quad_diff = max(max_quad_diff, q_diff)
                entry["e3_errors"] = e3_sp
                entry["quad_oil_2048_vs_4096_err_kcal"] = q_diff

            sp_out[sp] = entry

        # Normalized hydrophobic weights h_A4 and microscopic oil->water transfer tension
        n14_keys = list(RW1988_NEUTRAL14_KCAL.keys())
        max_n14 = max(sp_out[k]["dG_oil_to_water_A4_kcal"] for k in n14_keys)
        for aa in AA_ORDER_20:
            if aa == "GLY":
                sp_out[aa]["h_A4_norm"] = 0.0
            else:
                sp_out[aa]["h_A4_norm"] = max(0.0, sp_out[aa]["dG_oil_to_water_A4_kcal"]) / max_n14

        gamma_o2w = fmean(sp_out[a]["dG_oil_to_water_A4_kcal"] / sp_out[a]["sasa_water_A2"] for a in ALKANES_4)

        # Blind Radzicka-Wolfenden 1988 N14 benchmark + ablations
        exp_n14 = [RW1988_NEUTRAL14_KCAL[k] for k in n14_keys]
        pred_a4 = [sp_out[k]["dG_oil_to_water_A4_kcal"] for k in n14_keys]
        pred_a3_vap = [sp_out[k]["dG_vap_to_water_A3_kcal"] for k in n14_keys]
        pred_kvdw = [sp_out[k]["ablation_KvdW_born_oil_to_water_kcal"] for k in n14_keys]
        pred_f1 = [sp_out[k]["ablation_unscaled_frel1_oil_to_water_kcal"] for k in n14_keys]
        sasa_n14 = [sp_out[k]["sasa_water_A2"] for k in n14_keys]

        m_a4 = _rw1988_metrics(pred_a4, exp_n14)
        m_a3_vap = _rw1988_metrics(pred_a3_vap, exp_n14)
        m_kvdw = _rw1988_metrics(pred_kvdw, exp_n14)
        m_f1 = _rw1988_metrics(pred_f1, exp_n14)
        sr_sasa = spearmanr(sasa_n14, exp_n14)

        ion_vals = [sp_out[k]["dG_oil_to_water_A4_kcal"] for k in IONIC_4]
        min_n14_val = min(pred_a4)
        max_ion_val = max(ion_vals)

        arms_out[arm_name] = {
            "gamma_oil_to_water_A4_kcal_per_A2": gamma_o2w,
            "gamma_oil_to_water_A4_mN_per_m": gamma_o2w * KCAL_A2_TO_MN_M,
            "max_neutral14_dG_oil_to_water_kcal": max_n14,
            "max_stokes_closure_norm": max_closure,
            "min_B_R6_oil_minus_R_born_ang": min_b_oil_minus_rb,
            "min_B_CFA_oil_minus_B_R6_oil_ang": min_bcfa_minus_br6,
            "min_B_R6_oil_minus_B_R6_water_ang": min_boil_minus_bwat,
            "max_e3_errors": max_e3 if arm_name == "living" else None,
            "max_e3_err_overall": max(max_e3.values()) if arm_name == "living" else None,
            "max_quad_oil_2048_vs_4096_err_kcal": max_quad_diff if arm_name == "living" else None,
            "rw1988_neutral14_benchmark": {
                "n": len(n14_keys),
                "residues": n14_keys,
                **m_a4,
                "null_sasa_tot_spearman_rho": float(sr_sasa.statistic),
                "null_sasa_tot_spearman_p": float(sr_sasa.pvalue),
                "stageA3_vapor_vs_rw1988_rho": m_a3_vap["spearman_rho"],
                "stageA3_vapor_vs_rw1988_mae": m_a3_vap["mae_kcal"],
                "beats_sasa_null": bool(m_a4["spearman_rho"] > abs(float(sr_sasa.statistic))),
                "beats_stageA3_vapor_rho": bool(m_a4["spearman_rho"] > m_a3_vap["spearman_rho"]),
                "all_hydrophobic8_positive": all(sp_out[k]["dG_oil_to_water_A4_kcal"] > 0.0 for k in HYDROPHOBIC8_RW),
                "all_hydrophobic8_h_pos": all(sp_out[k]["h_A4_norm"] > 0.0 for k in HYDROPHOBIC8_RW),
                "all_hydrophilic5_negative": all(sp_out[k]["dG_oil_to_water_A4_kcal"] < 0.0 for k in HYDROPHILIC5_RW),
                "all_hydrophilic5_h_zero": all(sp_out[k]["h_A4_norm"] == 0.0 for k in HYDROPHILIC5_RW),
            },
            "ablations_rw1988_n14": {
                "primary_stageA4": m_a4,
                "stageA3_vapor_baseline": m_a3_vap,
                "ablation_KvdW_born_oil": m_kvdw,
                "ablation_unscaled_frel1": m_f1,
            },
            "ionic4_separation": {
                "max_ion_dG_oil_to_water_kcal": max_ion_val,
                "min_neutral14_dG_oil_to_water_kcal": min_n14_val,
                "all_ions_below_minus20": bool(max_ion_val < -20.0),
                "ions_strictly_below_neutrals": bool(max_ion_val < min_n14_val),
                "all_ions_h_zero": all(sp_out[k]["h_A4_norm"] == 0.0 for k in IONIC_4),
            },
            "species": sp_out,
        }

    return {
        "schema": "rung31_stageA4_block2_oil_water_aa_v1_0",
        "arms": arms_out,
    }


# =============================================================================
# Block 3A (Locked Repeat Transfer) & Block 3B (Hydration-Disjoint 3-PDB Native-Core Burial)
# =============================================================================

def parse_pdb_backbone(pdb_gz_path: Path) -> Tuple[List[str], np.ndarray, np.ndarray]:
    """Deterministic parser for Model 1, Chain A, altloc ''/'A' N, CA, C, O coordinates."""
    res_atoms: Dict[Tuple[str, int, str], Dict[str, List[float]]] = {}
    with gzip.open(pdb_gz_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith("ATOM  "):
                continue
            atom = line[12:16].strip()
            if atom not in ("N", "CA", "C", "O"):
                continue
            alt = line[16].strip()
            if alt not in ("", "A"):
                continue
            rname = line[17:20].strip()
            chain = line[21].strip()
            if chain != "A":
                continue
            rseq = int(line[22:26])
            key = (chain, rseq, rname)
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            res_atoms.setdefault(key, {}).setdefault(atom, xyz)
    keys = sorted(res_atoms.keys(), key=lambda k: k[1])
    seq_names: List[str] = []
    aa_codes: List[int] = []
    bb_list: List[List[List[float]]] = []
    for k in keys:
        ad = res_atoms[k]
        assert all(a in ad for a in ("N", "CA", "C", "O")), f"Missing backbone atom in {pdb_gz_path.name} {k}"
        rname = k[2]
        assert rname in AA_TO_CODE, f"Non-standard residue {rname} in {pdb_gz_path.name}"
        seq_names.append(rname)
        aa_codes.append(AA_TO_CODE[rname])
        bb_list.append([ad["N"], ad["CA"], ad["C"], ad["O"]])
    return seq_names, np.asarray(aa_codes, dtype=np.int32), np.asarray(bb_list, dtype=np.float64)


def per_residue_sidechain_burial(
    aa_codes: np.ndarray, bb: np.ndarray, atom_arm: Dict[str, Any], sc_rad_by_code: np.ndarray,
) -> List[Dict[str, Any]]:
    """Exact analytical per-residue fractional side-chain burial b_r = 1 - omega_r / (4*pi)
    for all non-GLY residues using identical radii and tip_coarse CB geometry as Block 3A."""
    n = len(aa_codes)
    cbs = ac.tip_coarse_cb(bb)
    r_w = float(atom_arm["elements"]["8"]["R_vdW_ang"])
    r_bb = [
        float(atom_arm["elements"]["7"]["R_vdW_ang"]),
        float(atom_arm["elements"]["6"]["R_vdW_ang"]),
        float(atom_arm["elements"]["6"]["R_vdW_ang"]),
        float(atom_arm["elements"]["8"]["R_vdW_ang"]),
    ]
    centers: List[np.ndarray] = []
    radii: List[float] = []
    kinds: List[int] = []
    res_idx: List[int] = []
    for i in range(n):
        for j in range(4):
            centers.append(bb[i, j])
            radii.append(r_bb[j] + r_w)
            kinds.append(j)
            res_idx.append(i)
        code = int(aa_codes[i])
        if code != 5:  # non-GLY
            centers.append(cbs[i])
            radii.append(float(sc_rad_by_code[code]) + r_w)
            kinds.append(4)
            res_idx.append(i)
    C = np.asarray(centers, dtype=np.float64)
    R = np.asarray(radii, dtype=np.float64)
    K = np.asarray(kinds, dtype=np.int32)
    RI = np.asarray(res_idx, dtype=np.int32)
    dmat = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1))
    m = len(C)
    rows: List[Dict[str, Any]] = []
    for a in range(m):
        if K[a] != 4:
            continue
        ri = int(RI[a])
        code = int(aa_codes[ri])
        nbrs = np.flatnonzero((dmat[a] < (R[a] + R)) & (np.arange(m) != a))
        omega = ac.exact_exposed_solid_angle_nbrs(C[a], float(R[a]), C[nbrs], R[nbrs])
        sasa_nat = (float(R[a]) ** 2) * omega
        sasa_iso = 4.0 * math.pi * (float(R[a]) ** 2)
        burial = 1.0 - omega / (4.0 * math.pi)
        rows.append({
            "res_index": ri,
            "aa": AA_ORDER_20[code],
            "code": code,
            "r_tip_ang": float(sc_rad_by_code[code]),
            "sasa_nat_A2": sasa_nat,
            "sasa_iso_A2": sasa_iso,
            "burial_fraction": burial,
        })
    return rows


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


def compute_block3_transfer(
    b1_stagea: Dict[str, Any], b4_stagea: Dict[str, Any],
    b2_stagea2: Dict[str, Any], b2_stagea3: Dict[str, Any], b2_a4: Dict[str, Any],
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

    seq_by_pid = {}
    for it, lab in zip(inputs["items"], labels["cases"]):
        seq_by_pid.setdefault(lab["target"].lower(), it["sequence"])

    nat_base_score = {pid: float(ntraj[pid]["neutral"]["score_common"]) for pid in ("1vii", "1crn", "1pgb")}
    nat_burial = {pid: float(ntraj[pid]["initial"]["terms"]["burial"]) for pid in ("1vii", "1crn", "1pgb")}
    nat_bb = {pid: np.asarray(ntraj[pid]["neutral"]["bb"], dtype=np.float64) for pid in ("1vii", "1crn", "1pgb")}
    nat_aa = {pid: np.array(seq_by_pid[pid], np.int32) for pid in ("1vii", "1crn", "1pgb")}
    dec_base_score = [float(gcases[i]["neutral"]["score_common"]) for i in range(len(inputs["items"]))]
    dec_burial = [float(gcases[i]["neutral"]["burial"]) for i in range(len(inputs["items"]))]

    breath_cache: List[Dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="stagea4_b3_") as td:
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
            bb_o = np.zeros((n, 4, 3)); bb_c = np.zeros((n, 4, 3))
            rc = tlib.stagea_breathing_counterfactual(
                n, aa.ctypes.data, data.ctypes.data, xyz.ctypes.data,
                b_init.ctypes.data, springs.ctypes.data, theta.ctypes.data,
                d_tor.ctypes.data, eb.ctypes.data, eo.ctypes.data, ec.ctypes.data,
                bb_o.ctypes.data, bb_c.ctypes.data,
            )
            assert rc == 0, f"Breathing counterfactual failed on {pid}/{grp}/{idx}: rc={rc}"
            drg_o = float(eo[8] - eb[8]); drg_c = float(ec[8] - eb[8])
            assert drg_o > 0.0 and drg_c < 0.0, f"Breathing sign violation on {pid}/{grp}/{idx}"
            return {
                "pid": pid, "grp": grp, "idx": idx,
                "aa": aa, "bb0": np.asarray(t["bb"], float), "bb_o": bb_o, "bb_c": bb_c,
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

    area_cache: Dict[str, Any] = {}
    sc_rad_cache: Dict[str, np.ndarray] = {}

    def _get_sc_rad(arm_name: str) -> np.ndarray:
        if arm_name not in sc_rad_cache:
            sc_rad_cache[arm_name] = np.array([
                ((3.0 * float(b4_stagea["species"][aa][f"sasa_{arm_name}"]["vdw_volume_A3"])) / (4.0 * math.pi)) ** (1.0 / 3.0)
                for aa in AA_ORDER_20
            ], float)
        return sc_rad_cache[arm_name]

    def _get_areas(arm_name: str):
        if arm_name in area_cache:
            return area_cache[arm_name]
        atom_arm = b1_stagea["arms"][arm_name]
        sc_rad = _get_sc_rad(arm_name)
        a_nat = {pid: ac.protein_sasa_by_aa(nat_aa[pid], nat_bb[pid], atom_arm, sc_rad) for pid in ("1vii", "1crn", "1pgb")}
        a_dec = [ac.protein_sasa_by_aa(np.array(it["sequence"], np.int32), np.asarray(it["bb"], float), atom_arm, sc_rad) for it in inputs["items"]]
        a_br = [
            (
                ac.protein_sasa_by_aa(bc["aa"], bc["bb0"], atom_arm, sc_rad),
                ac.protein_sasa_by_aa(bc["aa"], bc["bb_o"], atom_arm, sc_rad),
                ac.protein_sasa_by_aa(bc["aa"], bc["bb_c"], atom_arm, sc_rad),
            )
            for bc in breath_cache
        ]
        area_cache[arm_name] = (a_nat, a_dec, a_br)
        return area_cache[arm_name]

    def _dot_h(arm_name: str, h_vec: np.ndarray):
        h_pos = np.maximum(0.0, np.asarray(h_vec, dtype=np.float64))
        a_nat, a_dec, a_br = _get_areas(arm_name)
        s_nat = {pid: float(np.dot(h_pos, a_nat[pid])) for pid in ("1vii", "1crn", "1pgb")}
        s_dec = [float(np.dot(h_pos, av)) for av in a_dec]
        s_br = [(float(np.dot(h_pos, a0)), float(np.dot(h_pos, ao)), float(np.dot(h_pos, ac_v))) for a0, ao, ac_v in a_br]
        return s_nat, s_dec, s_br

    def _score_arm(gamma: float, subtract_burial: bool, s_nat, s_dec, s_br) -> Dict[str, Any]:
        sub_f = 1.0 if subtract_burial else 0.0
        wins_cmp = wins_ext = 0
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
                wo_l.append(wo); wc_l.append(wc); pr_l.append(pr)
                if grp == "native":
                    per_nat[bc["pid"]] = {"W_open": wo, "W_close": wc, "P_R": pr}
            by_grp[grp] = {
                "n": len(pr_l), "inward_wins": sum(1 for x in pr_l if x > 0.0),
                "mean_W_open": fmean(wo_l), "mean_W_close": fmean(wc_l), "mean_P_R": fmean(pr_l),
            }
            if grp == "native":
                by_grp[grp]["by_target"] = per_nat
        return {
            "gamma_kcal_per_A2": gamma,
            "subtract_burial": subtract_burial,
            "static_recognition": {
                "wins_total": wins_cmp + wins_ext, "n_pairs": 72,
                "accuracy": (wins_cmp + wins_ext) / 72.0,
                "wins_compact": wins_cmp, "wins_extended": wins_ext,
                "mean_gap": fmean(gaps), "decoys_below_native": below,
            },
            "breathing_tug_of_war": by_grp,
        }

    arm_a4_l = b2_a4["arms"]["living"]
    arm_a4_f = b2_a4["arms"]["frozen"]
    g_a4_l = float(arm_a4_l["gamma_oil_to_water_A4_kcal_per_A2"])
    g_a4_f = float(arm_a4_f["gamma_oil_to_water_A4_kcal_per_A2"])
    g_a3_l = float(b2_stagea3["arms"]["living"]["gamma_eff_A3_kcal_per_A2"])
    g_stagea = float(b4_stagea["hydration_scale"]["living"]["gamma_chem_kcal_per_A2"])

    h_a4_l = np.array([float(arm_a4_l["species"][aa]["h_A4_norm"]) for aa in AA_ORDER_20], float)
    h_a4_f = np.array([float(arm_a4_f["species"][aa]["h_A4_norm"]) for aa in AA_ORDER_20], float)
    h_a3_l = np.array([float(b2_stagea3["arms"]["living"]["species"][aa]["h_A3_norm"]) for aa in AA_ORDER_20], float)
    h_a2_l = np.array([float(b2_stagea2["arms"]["living"]["species"][aa]["h_shell_norm"]) for aa in AA_ORDER_20], float)
    h_a1_l = np.array([float(b4_stagea["hydration_scale"]["living"]["by_aa"][aa]["h_chem_norm"]) for aa in AA_ORDER_20], float)
    # Matched clipping-only isolation vector: retain exact h_A3 weights on all residues except
    # the 5 vapor-clipped aromatic/sulfur residues (PHE, MET, CYS, TRP, TYR), which take h_A4.
    h_unclip_l = h_a3_l.copy()
    for aa_c in ("PHE", "MET", "CYS", "TRP", "TYR"):
        h_unclip_l[AA_TO_CODE[aa_c]] = h_a4_l[AA_TO_CODE[aa_c]]

    sn_a4_l, sd_a4_l, sb_a4_l = _dot_h("living", h_a4_l)
    sn_a4_f, sd_a4_f, sb_a4_f = _dot_h("frozen", h_a4_f)
    sn_a3_l, sd_a3_l, sb_a3_l = _dot_h("living", h_a3_l)
    sn_a2_l, sd_a2_l, sb_a2_l = _dot_h("living", h_a2_l)
    sn_a1_l, sd_a1_l, sb_a1_l = _dot_h("living", h_a1_l)
    sn_unc_l, sd_unc_l, sb_unc_l = _dot_h("living", h_unclip_l)
    z_nat = {pid: 0.0 for pid in ("1vii", "1crn", "1pgb")}
    z_dec = [0.0] * len(inputs["items"])
    z_br = [(0.0, 0.0, 0.0)] * len(breath_cache)

    arms_out: Dict[str, Any] = {
        "baseline": _score_arm(0.0, False, z_nat, z_dec, z_br),
        "replace_burial_living": _score_arm(g_a4_l, True, sn_a4_l, sd_a4_l, sb_a4_l),
        "replace_burial_frozen": _score_arm(g_a4_f, True, sn_a4_f, sd_a4_f, sb_a4_f),
        "stageA3_h_at_gamma_A4": _score_arm(g_a4_l, True, sn_a3_l, sd_a3_l, sb_a3_l),
        "stageA2_h_at_gamma_A4": _score_arm(g_a4_l, True, sn_a2_l, sd_a2_l, sb_a2_l),
        "stageA_h_at_gamma_A4": _score_arm(g_a4_l, True, sn_a1_l, sd_a1_l, sb_a1_l),
        "h_A4_at_gamma_eff_A3": _score_arm(g_a3_l, True, sn_a4_l, sd_a4_l, sb_a4_l),
        "stageA3_plus_unclipped_aromatic_sulfur_at_gamma_eff_A3": _score_arm(g_a3_l, True, sn_unc_l, sd_unc_l, sb_unc_l),
        "stageA3_h_at_gamma_eff_A3": _score_arm(g_a3_l, True, sn_a3_l, sd_a3_l, sb_a3_l),
        "stageA2_h_at_gamma_eff_A3": _score_arm(g_a3_l, True, sn_a2_l, sd_a2_l, sb_a2_l),
        "stageA_h_at_gamma_eff_A3": _score_arm(g_a3_l, True, sn_a1_l, sd_a1_l, sb_a1_l),
        "stageA_unbalanced_reference": _score_arm(g_stagea, True, sn_a1_l, sd_a1_l, sb_a1_l),
    }

    non_gly = [i for i, aa in enumerate(AA_ORDER_20) if aa != "GLY"]

    def _run_shuffles(gamma_val: float, target_wins: int) -> Dict[str, Any]:
        rows = []
        for sd in SHUFFLE_SEEDS:
            rng = np.random.default_rng(sd)
            perm = rng.permutation(non_gly)
            h_s = h_a4_l.copy()
            for dst, src in zip(non_gly, perm):
                h_s[dst] = h_a4_l[src]
            sn_s, sd_s, sb_s = _dot_h("living", h_s)
            res_s = _score_arm(gamma_val, True, sn_s, sd_s, sb_s)
            rows.append({
                "seed": int(sd),
                "h_perm": h_s.tolist(),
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
            "gamma_kcal_per_A2": gamma_val,
            "n_perms": len(rows),
            "sum_wins": int(sum(wlist)),
            "mean_wins": fmean(wlist),
            "mean_accuracy": sum(wlist) / (72.0 * len(rows)),
            "mean_ext_P_R": fmean(r["ext_mean_P_R"] for r in rows),
            "mean_cmp_P_R": fmean(r["cmp_mean_P_R"] for r in rows),
            "target_strictly_beats_null_int": bool(len(rows) * target_wins > sum(wlist)),
            "empirical_perm_p_one_sided": (1 + n_ge) / (len(rows) + 1),
            "perms": rows,
        }

    arms_out["shuffled_h_null_at_gamma_A4"] = _run_shuffles(
        g_a4_l, arms_out["replace_burial_living"]["static_recognition"]["wins_total"]
    )
    arms_out["shuffled_h_null_at_gamma_eff_A3"] = _run_shuffles(
        g_a3_l, arms_out["h_A4_at_gamma_eff_A3"]["static_recognition"]["wins_total"]
    )

    # Block 3B: Hydration-disjoint 3-PDB experimental native-core burial (1LE1, 1L2Y, 1FSD)
    atom_liv = b1_stagea["arms"]["living"]
    sc_rad_liv = _get_sc_rad("living")
    unseen_by_pdb: Dict[str, Any] = {}
    pooled_rows: List[Dict[str, Any]] = []
    for pid in UNSEEN_PDB_IDS:
        fp = PDB_UNSEEN_DIR / f"pdb_0000{pid}.pdb.gz"
        seq_names, aa_c, bb_arr = parse_pdb_backbone(fp)
        r_rows = per_residue_sidechain_burial(aa_c, bb_arr, atom_liv, sc_rad_liv)
        for rr in r_rows:
            rr_copy = dict(rr)
            rr_copy["pdb"] = pid
            pooled_rows.append(rr_copy)
        unseen_by_pdb[pid] = {
            "n_residues_total": len(seq_names),
            "n_non_gly": len(r_rows),
            "sequence": seq_names,
            "residues": r_rows,
        }

    def _eval_unseen_scale(h_vec: np.ndarray) -> Dict[str, Any]:
        bur_all = np.array([r["burial_fraction"] for r in pooled_rows], dtype=np.float64)
        rad_all = np.array([r["r_tip_ang"] for r in pooled_rows], dtype=np.float64)
        h_all = np.array([float(h_vec[r["code"]]) for r in pooled_rows], dtype=np.float64)
        rho_p, p_p = _safe_spearman(h_all, bur_all)
        part_p = _partial_spearman(h_all, bur_all, rad_all)
        per_p: Dict[str, Any] = {}
        for pid in UNSEEN_PDB_IDS:
            rows_p = unseen_by_pdb[pid]["residues"]
            bp = np.array([r["burial_fraction"] for r in rows_p], dtype=np.float64)
            rp = np.array([r["r_tip_ang"] for r in rows_p], dtype=np.float64)
            hp = np.array([float(h_vec[r["code"]]) for r in rows_p], dtype=np.float64)
            r_s, p_s = _safe_spearman(hp, bp)
            per_p[pid] = {
                "spearman_rho": r_s,
                "spearman_p": p_s,
                "partial_spearman_ctrl_size": _partial_spearman(hp, bp, rp),
                "n_nonzero_h": int(np.sum(hp > 0.0)),
            }
        return {
            "n_pooled_non_gly": len(pooled_rows),
            "pooled_spearman_rho": rho_p,
            "pooled_spearman_p": p_p,
            "pooled_partial_spearman_ctrl_size": part_p,
            "by_pdb": per_p,
        }

    unseen_scales = {
        "h_A4_living": _eval_unseen_scale(h_a4_l),
        "h_A3_living": _eval_unseen_scale(h_a3_l),
        "h_A2_living": _eval_unseen_scale(h_a2_l),
        "h_A_living": _eval_unseen_scale(h_a1_l),
    }

    # 200-seed AA-weight permutation null on hydration-disjoint 3-PDB pooled burial correlation
    bur_pool = np.array([r["burial_fraction"] for r in pooled_rows], dtype=np.float64)
    codes_pool = np.array([r["code"] for r in pooled_rows], dtype=np.int32)
    a4_pool_raw = unseen_scales["h_A4_living"]["pooled_spearman_rho"]
    a4_pool_rho = 0.0 if a4_pool_raw is None else float(a4_pool_raw)
    unseen_shuf_rhos: List[float] = []
    for sd in SHUFFLE_SEEDS:
        rng = np.random.default_rng(sd)
        perm = rng.permutation(non_gly)
        h_s = h_a4_l.copy()
        for dst, src in zip(non_gly, perm):
            h_s[dst] = h_a4_l[src]
        hs_pool = h_s[codes_pool]
        rs, _ = _safe_spearman(hs_pool, bur_pool)
        unseen_shuf_rhos.append(0.0 if rs is None else rs)
    n_ge_u = sum(1 for r in unseen_shuf_rhos if r >= a4_pool_rho)
    unseen_out = {
        "pdb_ids": list(UNSEEN_PDB_IDS),
        "n_pooled_non_gly": len(pooled_rows),
        "by_pdb": unseen_by_pdb,
        "scales": unseen_scales,
        "shuffled_h_null": {
            "n_perms": len(unseen_shuf_rhos),
            "mean_rho": fmean(unseen_shuf_rhos),
            "empirical_perm_p_one_sided": (1 + n_ge_u) / (len(unseen_shuf_rhos) + 1),
            "rhos": unseen_shuf_rhos,
        },
    }

    a_nat_l, a_dec_l, a_br_l = _get_areas("living")
    a_nat_f, a_dec_f, a_br_f = _get_areas("frozen")
    raw_cases = {
        "native_area_by_aa_living": {pid: a_nat_l[pid].tolist() for pid in ("1vii", "1crn", "1pgb")},
        "native_area_by_aa_frozen": {pid: a_nat_f[pid].tolist() for pid in ("1vii", "1crn", "1pgb")},
        "decoy_area_by_aa_living": [av.tolist() for av in a_dec_l],
        "decoy_area_by_aa_frozen": [av.tolist() for av in a_dec_f],
        "breathing_rows": [
            {
                "pid": bc["pid"], "grp": bc["grp"], "idx": bc["idx"],
                "wo_base": bc["wo_base"], "wc_base": bc["wc_base"],
                "d_bur_o": bc["d_bur_o"], "d_bur_c": bc["d_bur_c"],
                "drg_o": bc["drg_o"], "drg_c": bc["drg_c"],
                "area0_living": al[0].tolist(), "area_o_living": al[1].tolist(), "area_c_living": al[2].tolist(),
                "area0_frozen": af[0].tolist(), "area_o_frozen": af[1].tolist(), "area_c_frozen": af[2].tolist(),
            }
            for bc, al, af in zip(breath_cache, a_br_l, a_br_f)
        ],
    }

    return {
        "schema": "rung31_stageA4_block3_transfer_v1_0",
        "arms": arms_out,
        "unseen_3pdb": unseen_out,
        "raw": raw_cases,
    }


# =============================================================================
# Pre-Registered Gate Evaluation (D1-D4; strict code = protocol parity)
# =============================================================================

def evaluate_gates(b1: Dict[str, Any], b2: Dict[str, Any], b3: Dict[str, Any]) -> Dict[str, Any]:
    dl1 = b1["by_arm"]["living"]
    eos1 = dl1["eos_primary"]
    clr1 = dl1["living_oil_clr"]
    imm = dl1["two_solvent_immiscibility"]
    pfb = dl1["tt_oil_pair_force_balance"]
    wg = dl1["water_monomer_geometry"]
    cg = dl1["cyclohexane_geometry"]

    c1_geom = (
        wg["chi_vdW"] == 1 and cg["chi_vdW"] == 1
        and wg["stokes_closure_norm"] < 1e-12 and cg["stokes_closure_norm"] < 1e-12
        and 0.0 < cg["f_cov"] < wg["f_cov"] < 1.0
    )
    c1_fb = (len(pfb) == 12) and all(
        abs(p["U_prime_contact"]) < 1e-12 and p["A_kcal"] > 0.0 and p["x_c"] > 8.0 and p["U_contact_kcal"] < 0.0
        for p in pfb.values()
    )
    c1_eos = (
        0.30 < eos1["y_cyc_packing"] < 0.65
        and eos1["cs_eos_residual"] < 1e-12
        and 5.0 <= eos1["dH_vap_kcal"] <= 11.0
        and 1.5 <= eos1["eps_oil"] <= 2.8
        and 15.0 <= eos1["gamma_oil_SPT_mN_per_m"] <= 35.0
        and 0.0 < eos1["gamma_oil_SPT_kcal_per_A2"] < float(b1["gamma_CP_water_kcal_per_A2"])
        and eos1["spt_c0_oil_kcal"] > 0.0 and eos1["spt_c1_oil_kcal_per_A"] > 0.0
    )
    c1_clr = (
        clr1["ode_bulk_to_wall"]["max_step_dF"] <= 1e-12
        and clr1["ode_bulk_to_wall"]["k_end"] < 0.05 * clr1["K_bulk"]
        and clr1["ode_wall_to_bulk"]["max_step_dF"] <= 1e-12
        and abs(clr1["ode_wall_to_bulk"]["k_end"] - clr1["K_bulk"]) < 1e-6
        and clr1["ode_wall_exact_zero_control"]["k_end"] == 0.0
        and all(row["living_lt_frozen"] for row in clr1["curved_interface_living_vs_frozen"])
    )
    c1_imm = (imm["H2O_oil_to_water_kcal"] < -2.0 and imm["C6H12_oil_to_water_kcal"] > 3.0)
    gate_d1 = bool(c1_geom and c1_fb and c1_eos and c1_clr and c1_imm)

    dl2 = b2["arms"]["living"]
    sp_map = dl2["species"]
    e3 = dl2["max_e3_errors"]
    gate_d2 = bool(
        all(
            s["chi_vdW"] == 1 and s["V_vdW_A3"] > 0.0 and s["A_vdW_A2"] > 0.0 and s["H_vdW_A"] > 0.0
            and s["stokes_closure_norm"] < 1e-12
            and s["W_cav_oil_kcal"] > 0.0 and s["dG_vdW_oil_kcal"] < 0.0 and s["dG_elec_oil_kcal"] <= 0.0
            for s in sp_map.values()
        )
        and max(e3["V_vdW"], e3["A_vdW"], e3["H_vdW"], e3["W_cav_oil"]) < 1e-10
        and max(e3["dG_vdW_oil"], e3["dG_elec_oil"]) < 1e-11
        and dl2["min_B_R6_oil_minus_R_born_ang"] >= -1e-12
        and dl2["min_B_CFA_oil_minus_B_R6_oil_ang"] >= -1e-12
        and dl2["min_B_R6_oil_minus_B_R6_water_ang"] >= -1e-12
        and dl2["max_quad_oil_2048_vs_4096_err_kcal"] < 0.05
        and 0.0 < dl2["gamma_oil_to_water_A4_kcal_per_A2"] < float(b1["gamma_CP_water_kcal_per_A2"])
    )

    rw = dl2["rw1988_neutral14_benchmark"]
    ion = dl2["ionic4_separation"]
    gate_d3 = bool(
        rw["spearman_rho"] >= 0.85
        and rw["spearman_p"] < 1e-3
        and rw["beats_sasa_null"]
        and rw["beats_stageA3_vapor_rho"]
        and rw["mae_kcal"] < 2.5
        and abs(rw["mean_signed_residual_kcal"]) < 2.0
        and rw["all_hydrophobic8_positive"]
        and rw["all_hydrophobic8_h_pos"]
        and rw["all_hydrophilic5_negative"]
        and rw["all_hydrophilic5_h_zero"]
        and ion["all_ions_below_minus20"]
        and ion["ions_strictly_below_neutrals"]
        and ion["all_ions_h_zero"]
    )

    arms = b3["arms"]
    base = arms["baseline"]
    prim = arms["replace_burial_living"]
    resc = arms["h_A4_at_gamma_eff_A3"]
    sh_a4 = arms["shuffled_h_null_at_gamma_A4"]
    sh_a3 = arms["shuffled_h_null_at_gamma_eff_A3"]

    d4a_resc = (
        resc["static_recognition"]["wins_total"] >= 58
        and all(v == 0 for v in resc["static_recognition"]["decoys_below_native"].values())
        and sh_a3["target_strictly_beats_null_int"]
        and (resc["breathing_tug_of_war"]["extended"]["mean_P_R"] - base["breathing_tug_of_war"]["extended"]["mean_P_R"]) > 0.5
        and resc["breathing_tug_of_war"]["extended"]["mean_P_R"] > resc["breathing_tug_of_war"]["compact"]["mean_P_R"]
    )
    d4a_prim = (
        prim["static_recognition"]["wins_total"] >= 58
        and all(v == 0 for v in prim["static_recognition"]["decoys_below_native"].values())
        and sh_a4["target_strictly_beats_null_int"]
    )
    gate_d4a = bool(d4a_resc and d4a_prim)

    unseen = b3["unseen_3pdb"]
    u_a4 = unseen["scales"]["h_A4_living"]
    u_a3 = unseen["scales"]["h_A3_living"]
    u_sh = unseen["shuffled_h_null"]
    r_1le1 = u_a4["by_pdb"]["1le1"]["spearman_rho"]
    gate_d4b = bool(
        u_a4["pooled_spearman_rho"] is not None
        and u_a3["pooled_spearman_rho"] is not None
        and u_a4["pooled_spearman_rho"] > 0.35
        and u_sh["empirical_perm_p_one_sided"] <= 0.05
        and u_a4["pooled_spearman_rho"] > u_a3["pooled_spearman_rho"]
        and r_1le1 is not None and r_1le1 > 0.0
    )
    gate_d4 = bool(gate_d4a and gate_d4b)

    w_a4 = prim["static_recognition"]["wins_total"]
    w_r = resc["static_recognition"]["wins_total"]
    spec_gA4 = (
        w_a4 > max(
            arms["stageA_h_at_gamma_A4"]["static_recognition"]["wins_total"],
            arms["stageA2_h_at_gamma_A4"]["static_recognition"]["wins_total"],
            arms["stageA3_h_at_gamma_A4"]["static_recognition"]["wins_total"],
        )
        and all(v == 0 for v in prim["static_recognition"]["decoys_below_native"].values())
        and sh_a4["empirical_perm_p_one_sided"] <= 0.05
    )
    spec_gA3 = (
        w_r > max(
            arms["stageA_h_at_gamma_eff_A3"]["static_recognition"]["wins_total"],
            arms["stageA2_h_at_gamma_eff_A3"]["static_recognition"]["wins_total"],
            arms["stageA3_h_at_gamma_eff_A3"]["static_recognition"]["wins_total"],
        )
        and all(v == 0 for v in resc["static_recognition"]["decoys_below_native"].values())
        and sh_a3["empirical_perm_p_one_sided"] <= 0.05
    )

    return {
        "gate_D1_oil_eos_clr_immiscibility": gate_d1,
        "gate_D2_minkowski_r6_exactness": gate_d2,
        "gate_D3_rw1988_oil_water_transfer": gate_d3,
        "gate_D4a_repeat_protein_rescue": gate_d4a,
        "gate_D4b_unseen_3pdb_core_burial": gate_d4b,
        "gate_D4_protein_transfer": gate_d4,
        "diagnostics": {
            "D1_y_cyc": eos1["y_cyc_packing"],
            "D1_dH_vap_kcal": eos1["dH_vap_kcal"],
            "D1_eps_oil": eos1["eps_oil"],
            "D1_gamma_oil_mN_m": eos1["gamma_oil_SPT_mN_per_m"],
            "D1_H2O_oil_to_water_kcal": imm["H2O_oil_to_water_kcal"],
            "D1_C6H12_oil_to_water_kcal": imm["C6H12_oil_to_water_kcal"],
            "D2_max_e3_err": dl2["max_e3_err_overall"],
            "D2_max_quad_diff": dl2["max_quad_oil_2048_vs_4096_err_kcal"],
            "D2_gamma_oil_to_water_A4": dl2["gamma_oil_to_water_A4_kcal_per_A2"],
            "D3_rw1988_rho": rw["spearman_rho"],
            "D3_rw1988_p": rw["spearman_p"],
            "D3_rw1988_mae_kcal": rw["mae_kcal"],
            "D3_rw1988_mean_resid_kcal": rw["mean_signed_residual_kcal"],
            "D3_max_ion_dG_kcal": ion["max_ion_dG_oil_to_water_kcal"],
            "D4a_primary_wins": w_a4,
            "D4a_primary_shuf_mean": sh_a4["mean_wins"],
            "D4a_primary_shuf_p": sh_a4["empirical_perm_p_one_sided"],
            "D4a_rescue_at_gA3_wins": w_r,
            "D4a_unclipped_only_at_gA3_wins": arms["stageA3_plus_unclipped_aromatic_sulfur_at_gamma_eff_A3"]["static_recognition"]["wins_total"],
            "D4a_unclipped_only_at_gA3_dPR_ext": arms["stageA3_plus_unclipped_aromatic_sulfur_at_gamma_eff_A3"]["breathing_tug_of_war"]["extended"]["mean_P_R"] - base["breathing_tug_of_war"]["extended"]["mean_P_R"],
            "D4a_rescue_at_gA3_dPR_ext": resc["breathing_tug_of_war"]["extended"]["mean_P_R"] - base["breathing_tug_of_war"]["extended"]["mean_P_R"],
            "D4a_rescue_at_gA3_shuf_mean": sh_a3["mean_wins"],
            "D4a_rescue_at_gA3_shuf_p": sh_a3["empirical_perm_p_one_sided"],
            "D4a_scale_specific_at_gA4": bool(spec_gA4),
            "D4a_scale_specific_at_gA3": bool(spec_gA3),
            "D4b_unseen_pooled_rho_A4": u_a4["pooled_spearman_rho"],
            "D4b_unseen_pooled_rho_A3": u_a3["pooled_spearman_rho"],
            "D4b_unseen_partial_rho_A4": u_a4["pooled_partial_spearman_ctrl_size"],
            "D4b_unseen_perm_p": u_sh["empirical_perm_p_one_sided"],
            "D4b_1le1_rho_A4": r_1le1,
        },
    }


def run_study(out_dir: Path, allow_dirty: bool = False) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    ginfo = git_info()
    if ginfo["dirty"] and not allow_dirty:
        raise RuntimeError("Refusing confirmatory run on dirty Git working tree (use --allow-dirty for scratch tests).")

    for rel, expected in UPSTREAM_PINS.items():
        got = sha256_file(REPO_ROOT / rel)
        if got != expected:
            raise RuntimeError(f"Upstream pin mismatch for {rel}: expected {expected}, got {got}")

    manifest_files = [
        "Tools/OilWaterTransfer.lean",
        "Tools/oil_water_transfer.py",
        "Tools/check_oil_water_transfer.py",
        "Tools/test_oil_water_transfer.py",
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
        "docs/audits/oil-water-transfer/protocol.md",
        "docs/audits/oil-water-transfer/axioms.txt",
        *sorted(UPSTREAM_PINS.keys()),
    ]
    manifest = {rel: sha256_file(REPO_ROOT / rel) for rel in sorted(set(manifest_files))}
    bundle_sha = sha256_bytes(encode_json(manifest))
    source_obj = {
        "schema": "rung31_stageA4_source_v1_0",
        "git": ginfo,
        "manifest": manifest,
        "pre_run_bundle_sha256": bundle_sha,
    }

    b1_stagea = json.loads((STAGEA_DOC / "block1_atoms.json").read_text(encoding="utf-8"))
    b2_stagea = json.loads((STAGEA_DOC / "block2_water.json").read_text(encoding="utf-8"))
    b4_stagea = json.loads((STAGEA_DOC / "block4_amino_acids.json").read_text(encoding="utf-8"))
    b2_stagea2 = json.loads((STAGEA2_DOC / "block2_whole_shell_aa.json").read_text(encoding="utf-8"))
    b1_stagea3 = json.loads((STAGEA3_DOC / "block1_water_rspt.json").read_text(encoding="utf-8"))
    b2_stagea3 = json.loads((STAGEA3_DOC / "block2_hydration_zero_point.json").read_text(encoding="utf-8"))

    b1 = compute_block1_oil_eos(b1_stagea, b2_stagea, b1_stagea3)
    b2 = compute_block2_oil_water_aa(b1_stagea, b4_stagea, b1_stagea3, b2_stagea3, b1)
    b3 = compute_block3_transfer(b1_stagea, b4_stagea, b2_stagea2, b2_stagea3, b2)
    gates = evaluate_gates(b1, b2, b3)
    summary = {
        "schema": "rung31_stageA4_summary_v1_0",
        "pre_run_bundle_sha256": bundle_sha,
        "gates": gates,
    }

    # Write all 5 sealed artifacts only after all blocks finish cleanly (prevents partial unblinding on error)
    write_sealed_json(out_dir, "source.json", source_obj)
    write_sealed_json(out_dir, "block1_oil_eos.json", b1)
    write_sealed_json(out_dir, "block2_oil_water_aa.json", b2)
    write_sealed_json(out_dir, "block3_transfer.json", b3)
    write_sealed_json(out_dir, "summary.json", summary)
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description="Rung 31 Stage A.4 Zero-Parameter Oil->Water Transfer Cycle")
    ap.add_argument("--out-dir", type=Path, default=OUT_DOC_DEFAULT)
    ap.add_argument("--allow-dirty", action="store_true")
    args = ap.parse_args()
    summ = run_study(args.out_dir, allow_dirty=args.allow_dirty)
    print(json.dumps(summ, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

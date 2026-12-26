"""100% standalone independent verifier for Rung 31 Stage A.6
(Zero-Parameter Smooth Connolly-Richards SES Quantum-SCRF & All-Atom Protein Transfer Bridge).

ZERO imports from Tools/smooth_dielectric_allatom.py, Tools/dielectric_burial_bridge.py,
Tools/oil_water_transfer.py, Tools/hydration_zero_point.py, Tools/amino_chemistry.py,
Tools/tip_coarse.py, or experiments/lattice_physics/exp_lp096_*.

Independently recomputes and verifies (< 1e-11) every downstream scientific quantity while
explicitly verifying pinned-kernel quantum receipts (LP096 C99 vacuum & SCRF potentials/energies
and Phase 5 hydration_model.cpp breathing base/open/closed energies):
  1. All 5 sealed JSON + SHA-256 sidecars, all 40 immutable upstream pins, embedded LP096 C99
     digest, all manifested files on disk, pre_run_bundle_sha256, and clean Git status.
  2. Block 1: all 6 analytical single-sphere SES benchmarks (Born, Onsager, 60-term Kirkwood at
     eps_oil and eps_w), 2-solvent QM-SCRF immiscibility on H2O & chair C6H12 (rebuilding SES,
     oil K_SAS, Q_rf_au, exact Minkowski V/A/H/chi, RSPT/SPT cavity, 2048-ray TT-vdW, and all
     variational QM-SCRF energy identities from stored Phi_vac_au / Phi_sol_au), plus curved
     CliffordCLR living < frozen directly from numeric pinned rows (5 water + 5 oil).
  3. Block 2: all 24 molecules (22 Stage A + sealed NMA + sealed Stage A.5 Ac-Pyr) across living
     & frozen arms: exact Minkowski/RSPT/SPT/2048-ray TT-vdW + Stage A.3/A.4 nonpolar anchors
     (< 1e-11), watertight Connolly-Richards SES + oil K_SAS + Q_rf_au, exact variational QM-SCRF
     identities (G_QM_rigid, G_rf, dE_dist, G_QM_SCRF, dG_pol) & Stage A/A.5 vacuum HF energy
     anchors, nested ESP_SES / QM_rigid_SES / QM_SCRF_SES transfers, full E(3)+reflection on all
     24 living ESP_SES and all 6 living QM_SCRF_SES (rebuilding rotated/reflected SES & Q_rf_au!),
     194-vs-386 ESP_SES mesh convergence on all 24 living species, peptide-context PRO + ablations,
     RW1988 metrics & sign flags, 4-ion separation, and gamma_A6.
  4. Block 3A: independent zero-parameter covalent all-atom side-chain builder & 2-pass steric-clash
     rotamer packer across ALL 3 natives, 144 decoys, and 75x3 breathing states (living & frozen),
     asserting bit-exact rotamer-index agreement, exact fixed-rotamer open/closed breathing areas,
     single-sphere areas + Stage A/A.2/A.3 anchors (< 1e-11), all 16 named arms, and BOTH 200-seed
     regenerated all-atom shuffle nulls.
  5. Block 3B: independent all-heavy PDB parsing of ALL 23 structures with exact count assertions
     (3-PDB = 54, repeat 10-PDB = 698, strictly blind monomeric 10-PDB = 858; total = 1,610 non-GLY),
     independent recomputation of crystal all-atom, rebuilt all-atom (from independent packer!),
     and single-sphere burial + rebuilt-vs-crystal fidelity + Stage A.4 3-PDB anchors (< 1e-11) +
     all 10 scales x 200 regenerated permutations across all 3 panels & 3 modes.
  6. Independent Gate F1-F4 evaluation strictly from checker-computed quantities.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import itertools
import json
import math
import os
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from pathlib import Path
from statistics import fmean
import sys
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.spatial import ConvexHull
from scipy.special import erf
from scipy.stats import rankdata, spearmanr

REPO_ROOT = Path(__file__).resolve().parent.parent
BOHR_TO_ANG = 0.529177210903
HA_TO_KCAL = 627.5094740631
COULOMB_KCAL_ANG = HA_TO_KCAL * BOHR_TO_ANG
KCAL_A2_TO_MN_M = 694.77
AA_ORDER_20 = [
    "ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS", "LEU",
    "MET", "ASN", "PRO", "GLN", "ARG", "SER", "THR", "VAL", "TRP", "TYR",
]
AA_TO_CODE = {aa: idx for idx, aa in enumerate(AA_ORDER_20)}
SHUFFLE_SEEDS = list(range(3201, 3401))
PANEL_3_PIDS = ("1le1", "1l2y", "1fsd")
PANEL_10_A5_PIDS = ("1bta", "1enh", "1mjc", "1r69", "1ris", "1shg", "1tit", "1ubq", "2abd", "2ci2")
PANEL_10_A6_PIDS = ("1acf", "1bdd", "1fex", "1hoe", "1k85", "1lz1", "1pou", "1vcc", "1wit", "2rn2")
E3_QM_SPECIES = ("ALA", "PHE", "TRP", "ASN", "LYS", "ASP")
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
    "docs/audits/dielectric-burial-bridge/block2_iefpcm_aa.json":
        "ed636b77a8e61f3588b7a66b3b8ef8933cf1e87b31a6ec9e47d4f21c6c913f26",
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


def intrinsic_frame(xyz: np.ndarray, idx: int) -> Tuple[np.ndarray, bool]:
    n = len(xyz); o = xyz[idx]; e3 = None
    for j in range(n):
        if j == idx: continue
        v = xyz[j] - o; nv = float(np.linalg.norm(v))
        if nv > 1e-8: e3 = v / nv; break
    if e3 is None: return np.eye(3, dtype=np.float64), True
    e1 = None
    for j in range(n):
        if j == idx: continue
        v = xyz[j] - o; p = v - float(np.dot(v, e3)) * e3; np_ = float(np.linalg.norm(p))
        if np_ > 1e-6: e1 = p / np_; break
    if e1 is None:
        ref = np.array([1.0, 0.0, 0.0]) if abs(e3[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        e1 = np.cross(e3, ref); e1 /= np.linalg.norm(e1)
        return np.column_stack([e1, np.cross(e3, e1), e3]), True
    return np.column_stack([e1, np.cross(e3, e1), e3]), False


def _single_sphere_frame_indep(c0: np.ndarray, chg_xyz: np.ndarray) -> Tuple[np.ndarray, bool]:
    rel = chg_xyz - c0[None, :]
    nz = np.flatnonzero(np.linalg.norm(rel, axis=1) > 1e-12)
    if len(nz) == 0: return np.eye(3, dtype=np.float64), False
    pts_nz = rel[nz]; evals, evecs = np.linalg.eigh(pts_nz.T @ pts_nz)
    if evals[1] <= 1e-12 * max(float(evals[2]), 1e-30):
        ez = evecs[:, 2]
        ref = np.array([1.0, 0.0, 0.0]) if abs(float(ez[0])) < 0.9 else np.array([0.0, 1.0, 0.0])
        ex = np.cross(ez, ref); ex /= float(np.linalg.norm(ex))
        return np.column_stack([ex, np.cross(ez, ex), ez]), True
    Q, _ = intrinsic_frame(np.vstack([c0[None, :], chg_xyz[nz]]), 0)
    return Q, False


def build_union_surface_indep(C: np.ndarray, R: np.ndarray, Xq: Optional[np.ndarray] = None, n_pts: int = 194):
    C = np.asarray(C, float); R = np.asarray(R, float)
    Xq = C if Xq is None else np.asarray(Xq, float)
    fp, fw, gp, gw = (FIB_194, np.full(194, 1.0 / 194.0), GL_192_D, GL_192_W) if n_pts == 194 else (FIB_386, np.full(386, 1.0 / 386.0), GL_384_D, GL_384_W)
    n = len(R); Sp, Sn, Sw = [], [], []
    for i in range(n):
        Ri = float(R[i]); ci = C[i]
        Q, is_col = _single_sphere_frame_indep(ci, Xq) if n == 1 else intrinsic_frame(C, i)
        bd, bw = (gp, gw) if is_col else (fp, fw)
        nrm = bd @ Q.T; cand = ci[None, :] + Ri * nrm; keep = np.ones(len(bd), dtype=bool)
        for j in range(n):
            if j == i: continue
            keep &= np.sum((cand - C[j][None, :]) ** 2, axis=1) > (float(R[j]) ** 2) * (1.0 + 1e-12)
        if np.any(keep):
            Sp.append(cand[keep]); Sn.append(nrm[keep]); Sw.append((4.0 * math.pi * Ri * Ri) * bw[keep])
    return np.vstack(Sp), np.vstack(Sn), np.concatenate(Sw)


def _min_dist2_to_arc_indep(p: np.ndarray, tc: np.ndarray, rt: float, e1: np.ndarray, e2: np.ndarray, u: np.ndarray, ph_lo: float, ph_hi: float, is_full: bool) -> float:
    v = p - tc; vx = float(np.dot(v, e1)); vy = float(np.dot(v, e2)); vz = float(np.dot(v, u))
    base = vx * vx + vy * vy + vz * vz + rt * rt; rxy = math.hypot(vx, vy)
    if rxy < 1e-14: return base
    if is_full: return base - 2.0 * rt * rxy
    d_lo = (math.atan2(vy, vx) - ph_lo) % (2.0 * math.pi)
    if d_lo <= (ph_hi - ph_lo) + 1e-12: return base - 2.0 * rt * rxy
    return base - 2.0 * rt * max(vx * math.cos(ph_lo) + vy * math.sin(ph_lo), vx * math.cos(ph_hi) + vy * math.sin(ph_hi))


def _order_sph_poly_indep(v_list: List[np.ndarray]) -> List[np.ndarray]:
    V = np.asarray(v_list, float)
    if len(V) <= 3: return list(V)
    vm = np.sum(V, axis=0); vm /= float(np.linalg.norm(vm))
    dp = V - (V @ vm)[:, None] * vm[None, :]; np_ = np.linalg.norm(dp, axis=1)
    i0 = int(np.argmax(np_)); b1 = dp[i0] / max(float(np_[i0]), 1e-15); b2 = np.cross(vm, b1)
    dots = V @ vm; pts2 = np.column_stack([(V @ b1) / np.maximum(dots, 1e-9), (V @ b2) / np.maximum(dots, 1e-9)])
    idx_s = sorted(range(len(pts2)), key=lambda i: (round(float(pts2[i, 0]), 8), round(float(pts2[i, 1]), 8)))
    c2 = lambda o, a, b: float((pts2[a, 0] - pts2[o, 0]) * (pts2[b, 1] - pts2[o, 1]) - (pts2[a, 1] - pts2[o, 1]) * (pts2[b, 0] - pts2[o, 0]))
    lo, hi = [], []
    for i in idx_s:
        while len(lo) >= 2 and c2(lo[-2], lo[-1], i) <= -1e-8: lo.pop()
        lo.append(i)
    for i in reversed(idx_s):
        while len(hi) >= 2 and c2(hi[-2], hi[-1], i) <= -1e-8: hi.pop()
        hi.append(i)
    return [V[i] for i in lo[:-1] + hi[:-1]]


def build_ses_indep(C: np.ndarray, R: np.ndarray, rp: float, Xq: Optional[np.ndarray] = None, n_pts: int = 194):
    C = np.asarray(C, float); R = np.asarray(R, float); n = len(R)
    if n_pts == 194:
        fp, fw, gp, gw, na_max, nsub_max = FIB_194, np.full(194, 1.0 / 194.0), GL_192_D, GL_192_W, 4, 3
    else:
        fp, fw, gp, gw, na_max, nsub_max = FIB_386, np.full(386, 1.0 / 386.0), GL_384_D, GL_384_W, 6, 4
    if n == 1:
        ci = C[0]; Ri = float(R[0]); Xq = C if Xq is None else np.asarray(Xq, float)
        Q, ic = _single_sphere_frame_indep(ci, Xq); bd, bw = (gp, gw) if ic else (fp, fw)
        nrm = bd @ Q.T
        return ci[None, :] + Ri * nrm, nrm, (4.0 * math.pi * Ri * Ri) * bw
    Rs = R + rp; ds = math.sqrt(4.0 * math.pi / float(n_pts)) * rp; A_tgt = ds * ds; TWO_PI = 2.0 * math.pi
    EPS_TANG, EPS_CLUST = 1e-6, 5e-4
    pts_l, nrm_l, w_l = [], [], []
    for i in range(n):
        Ri = float(R[i]); Ris = float(Rs[i]); ci = C[i]
        Q, ic = intrinsic_frame(C, i); bd, bw = (gp, gw) if ic else (fp, fw)
        nrm = bd @ Q.T; probe = ci[None, :] + Ris * nrm; keep = np.ones(len(bd), dtype=bool)
        for j in range(n):
            if j == i: continue
            keep &= np.sum((probe - C[j][None, :]) ** 2, axis=1) > (float(Rs[j]) ** 2) * (1.0 + 1e-12)
        if np.any(keep):
            pts_l.append(ci[None, :] + Ri * nrm[keep]); nrm_l.append(nrm[keep]); w_l.append((4.0 * math.pi * Ri * Ri) * bw[keep])
    torus_records = []
    for i in range(n):
        for j in range(i + 1, n):
            dv = C[j] - C[i]; dij = float(np.linalg.norm(dv))
            if dij <= abs(Rs[i] - Rs[j]) + 1e-10 or dij >= Rs[i] + Rs[j] - 1e-10: continue
            u = dv / dij; hi = (Rs[i] ** 2 - Rs[j] ** 2 + dij ** 2) / (2.0 * dij); rt2 = Rs[i] ** 2 - hi ** 2
            if rt2 <= 1e-12: continue
            rt = math.sqrt(rt2); tc = C[i] + hi * u; e1 = None; best_nv = 1e-6
            for k in range(n):
                if k == i or k == j: continue
                vp = (C[k] - tc) - float(np.dot(C[k] - tc, u)) * u; nv = float(np.linalg.norm(vp))
                if nv > best_nv + 1e-9: best_nv = nv; e1 = vp / nv
            if e1 is None:
                rf = np.array([1.0, 0.0, 0.0]) if abs(float(u[0])) < 0.8 else np.array([0.0, 1.0, 0.0])
                e1 = np.cross(u, rf); e1 /= float(np.linalg.norm(e1))
            else:
                e1 = e1 - float(np.dot(e1, u)) * u; e1 /= float(np.linalg.norm(e1))
            e2 = np.cross(u, e1)
            blocked, fb = [], False
            for k in range(n):
                if k == i or k == j: continue
                wk = C[k] - tc; d1 = float(np.dot(wk, e1)); d2 = float(np.dot(wk, e2))
                rkp = math.hypot(d1, d2); rhs = float(np.dot(wk, wk)) + rt * rt - float(Rs[k]) ** 2
                if rkp < 1e-12:
                    if rhs <= 1e-12: fb = True; break
                    continue
                cth = rhs / (2.0 * rt * rkp)
                if cth <= -1.0 + 1e-12: fb = True; break
                if cth >= 1.0 - 1e-12: continue
                pk = math.atan2(d2, d1) % TWO_PI; dp = math.acos(max(-1.0, min(1.0, cth)))
                lo = (pk - dp) % TWO_PI; sp = 2.0 * dp
                if lo + sp <= TWO_PI: blocked.append((lo, lo + sp))
                else: blocked.append((lo, TWO_PI)); blocked.append((0.0, lo + sp - TWO_PI))
            if fb: continue
            if not blocked:
                exposed = [(0.0, TWO_PI, True)]
            else:
                blocked.sort(); mg = [list(blocked[0])]
                for lo, hb in blocked[1:]:
                    if lo <= mg[-1][1] + 1e-12: mg[-1][1] = max(mg[-1][1], hb)
                    else: mg.append([lo, hb])
                rexp = []; cur = 0.0
                for lo, hb in mg:
                    if lo > cur + 1e-10: rexp.append((cur, lo))
                    cur = max(cur, hb)
                if cur < TWO_PI - 1e-10: rexp.append((cur, TWO_PI))
                if not rexp: continue
                if len(rexp) >= 2 and rexp[0][0] < 1e-12 and abs(rexp[-1][1] - TWO_PI) < 1e-12:
                    rexp = rexp[1:-1] + [(rexp[-1][0], TWO_PI + rexp[0][1])]
                exposed = [(a, b, False) for a, b in rexp if (b - a) * rt >= 2.0 * EPS_CLUST]
            if not exposed: continue
            torus_records.append((i, j, dij, u, hi, rt, tc, e1, e2, exposed))
    raw_tp = []
    for i in range(n):
        for j in range(i + 1, n):
            dij = float(np.linalg.norm(C[j] - C[i]))
            if dij <= abs(Rs[i] - Rs[j]) + 1e-10 or dij >= Rs[i] + Rs[j] - 1e-10: continue
            for k in range(j + 1, n):
                dik = float(np.linalg.norm(C[k] - C[i])); djk = float(np.linalg.norm(C[k] - C[j]))
                if dik <= abs(Rs[i] - Rs[k]) + 1e-10 or dik >= Rs[i] + Rs[k] - 1e-10: continue
                if djk <= abs(Rs[j] - Rs[k]) + 1e-10 or djk >= Rs[j] + Rs[k] - 1e-10: continue
                ex = (C[j] - C[i]) / dij; v2 = C[k] - C[i]; x2 = float(np.dot(v2, ex))
                v2p = v2 - x2 * ex; y2 = float(np.linalg.norm(v2p))
                if y2 < 1e-10: continue
                ey = v2p / y2; ez = np.cross(ex, ey)
                x = (Rs[i] ** 2 - Rs[j] ** 2 + dij ** 2) / (2.0 * dij)
                y = (Rs[i] ** 2 - Rs[k] ** 2 + x2 ** 2 + y2 ** 2 - 2.0 * x2 * x) / (2.0 * y2)
                z2 = Rs[i] ** 2 - x * x - y * y
                if z2 <= 1e-12: continue
                z = math.sqrt(z2)
                for sgn in (1.0, -1.0):
                    yt = C[i] + x * ex + y * ey + sgn * z * ez
                    if any(float(np.linalg.norm(yt - C[m])) < float(Rs[m]) - EPS_TANG for m in range(n) if m not in (i, j, k)): continue
                    raw_tp.append((yt, (i, j, k)))
    n_rt = len(raw_tp); vis = [False] * n_rt; clusters = []
    for idx0 in range(n_rt):
        if vis[idx0]: continue
        st = [idx0]; vis[idx0] = True; comp = []
        while st:
            ui = st.pop(); comp.append(ui); yu = raw_tp[ui][0]
            for vi in range(n_rt):
                if not vis[vi] and float(np.linalg.norm(yu - raw_tp[vi][0])) < EPS_CLUST:
                    vis[vi] = True; st.append(vi)
        yc = np.mean([raw_tp[ui][0] for ui in comp], axis=0); aset = set()
        for ui in comp: aset.update(raw_tp[ui][1])
        for m in range(n):
            if abs(float(np.linalg.norm(yc - C[m])) - float(Rs[m])) < EPS_CLUST: aset.add(m)
        clusters.append((yc, sorted(aset)))
    rp2_trim = (rp ** 2) * (1.0 - 1e-8)
    def _in_other(p, sc_idx=-1, sc_atoms=None, st_pair=None):
        for ci0, (y0, a0) in enumerate(clusters):
            if ci0 == sc_idx: continue
            if st_pair is not None and st_pair[0] in a0 and st_pair[1] in a0: continue
            if float(np.sum((p - y0) ** 2)) < rp2_trim: return True
        for ti, tj, _, tu, _, trt, ttc, te1, te2, texp in torus_records:
            if st_pair is not None and (ti, tj) == st_pair: continue
            if sc_atoms is not None and ti in sc_atoms and tj in sc_atoms: continue
            for plo, phi_h, isf in texp:
                if _min_dist2_to_arc_indep(p, ttc, trt, te1, te2, tu, plo, phi_h, isf) < rp2_trim: return True
        return False
    for c_idx, (yc, atoms_c) in enumerate(clusters):
        aset_c = set(atoms_c)
        vp = _order_sph_poly_indep([(C[a] - yc) / float(np.linalg.norm(C[a] - yc)) for a in atoms_c])
        kv = len(vp)
        if kv < 3: continue
        if kv == 3: btris = [(vp[0], vp[1], vp[2])]
        else:
            vm = np.sum(vp, axis=0); vm /= float(np.linalg.norm(vm))
            btris = [(vm, vp[m], vp[(m + 1) % kv]) for m in range(kv)]
        tp_p, tp_n, tp_w = [], [], []
        for vi, vj, vk in btris:
            om0 = 2.0 * math.atan2(abs(float(np.dot(vi, np.cross(vj, vk)))), 1.0 + float(np.dot(vi, vj)) + float(np.dot(vj, vk)) + float(np.dot(vk, vi)))
            if om0 <= 1e-10: continue
            nsub = max(1, min(nsub_max, int(math.ceil(round(math.sqrt((rp * rp) * om0 / A_tgt), 7)))))
            grid = {}
            for a in range(nsub + 1):
                for b in range(nsub + 1 - a):
                    v = (a * vi + b * vj + (nsub - a - b) * vk) / float(nsub); v /= float(np.linalg.norm(v))
                    grid[(a, b)] = v
            for a in range(nsub):
                for b in range(nsub - a):
                    tris = [(grid[(a, b)], grid[(a + 1, b)], grid[(a, b + 1)])]
                    if a + b + 1 < nsub: tris.append((grid[(a + 1, b)], grid[(a + 1, b + 1)], grid[(a, b + 1)]))
                    for va, vb, vc in tris:
                        om = 2.0 * math.atan2(abs(float(np.dot(va, np.cross(vb, vc)))), 1.0 + float(np.dot(va, vb)) + float(np.dot(vb, vc)) + float(np.dot(vc, va)))
                        wt = (rp * rp) * om
                        if wt < 1e-4: continue
                        mv = va + vb + vc; mv /= float(np.linalg.norm(mv)); p = yc + rp * mv
                        if _in_other(p, sc_idx=c_idx, sc_atoms=aset_c): continue
                        tp_p.append(p); tp_n.append(-mv); tp_w.append(wt)
        if tp_p: pts_l.append(np.asarray(tp_p)); nrm_l.append(np.asarray(tp_n)); w_l.append(np.asarray(tp_w))
    for i, j, dij, u, hi, rt, tc, e1, e2, exposed in torus_records:
        ai = math.atan2(-hi, rt); aj = math.atan2(dij - hi, rt)
        if rt >= rp: segs = [(ai, aj)]
        else:
            acut = math.acos(max(-1.0, min(1.0, rt / rp))); segs = []
            if ai < -acut - 1e-9: segs.append((ai, min(aj, -acut)))
            if aj > acut + 1e-9: segs.append((max(ai, acut), aj))
        tp_p, tp_n, tp_w = [], [], []
        for alo, ahi in segs:
            dal = ahi - alo
            if dal * rp < 2.0 * EPS_CLUST: continue
            na = max(1, min(na_max, int(math.ceil(round(dal * rp / ds, 7)))))
            xi, wi = np.polynomial.legendre.leggauss(na)
            als = 0.5 * dal * xi + 0.5 * (alo + ahi); wals = 0.5 * dal * wi
            for plo, phi_h, isf in exposed:
                Lp = phi_h - plo
                nph = max(6 if isf else 1, int(math.ceil(round(Lp * rt / ds, 7))))
                if isf: phis = (TWO_PI / nph) * (np.arange(nph, dtype=np.float64) + 0.5); wphis = np.full(nph, TWO_PI / nph)
                else:
                    xp, wp = np.polynomial.legendre.leggauss(nph)
                    phis = 0.5 * Lp * xp + 0.5 * (plo + phi_h); wphis = 0.5 * Lp * wp
                for ph, wph in zip(phis, wphis):
                    er = math.cos(ph) * e1 + math.sin(ph) * e2; ypr = tc + rt * er
                    for al, wal in zip(als, wals):
                        ca, sa = math.cos(al), math.sin(al); ra = rt - rp * ca
                        if ra <= 1e-12: continue
                        we = rp * ra * float(wph) * float(wal)
                        if we < 1e-4: continue
                        no = ca * er - sa * u; p = ypr - rp * no
                        if _in_other(p, st_pair=(i, j)): continue
                        tp_p.append(p); tp_n.append(no); tp_w.append(we)
        if tp_p: pts_l.append(np.asarray(tp_p)); nrm_l.append(np.asarray(tp_n)); w_l.append(np.asarray(tp_w))
    return np.vstack(pts_l), np.vstack(nrm_l), np.concatenate(w_l)


def verify_ses_geometric_invariants(P: np.ndarray, N: np.ndarray, W: np.ndarray, C: np.ndarray, R: np.ndarray, rp: float, v_vdw: float) -> None:
    """Independent geometric audit of any built SES surface (NOT a tessellation transliteration):
    checks unit normals, outside-open-vdW containment, inside-closed-SAS containment, and
    divergence-theorem volume sandwich V_vdW <= V_SES <= V_SAS (from Lean vdw_subset_ses & ses_subset_sas_closed)."""
    n_norms = np.linalg.norm(N, axis=1)
    assert float(np.max(np.abs(n_norms - 1.0))) < 1e-12, "Non-unit SES surface normals"
    assert np.all(W > 0.0), "Non-positive SES area weights"
    d_atoms = np.sqrt(np.sum((P[:, None, :] - C[None, :, :]) ** 2, axis=-1))
    # Every SES point lies outside every open vdW ball and inside closed SAS union
    assert float(np.min(d_atoms - R[None, :])) >= -1e-6, f"SES point penetrated vdW ball: {np.min(d_atoms - R[None, :])}"
    assert float(np.max(np.min(d_atoms - (R[None, :] + rp), axis=1))) <= 1e-6, "SES point outside SAS union"
    # Divergence-theorem enclosed volume sandwich V_vdW <= V_SES <= V_SAS
    v_ses = float(np.sum(W * np.sum(P * N, axis=1))) / 3.0
    v_sas, _, _, _, _ = exact_minkowski_V_A_H(C, R + rp)
    assert v_vdw - 0.5 <= v_ses <= v_sas + 0.5, f"SES divergence volume out of [V_vdW, V_SAS]: {v_ses} vs [{v_vdw}, {v_sas}]"


def build_ief_op_indep(P: np.ndarray, N: np.ndarray, W: np.ndarray, eps: float) -> Dict[str, Any]:
    diff = P[None, :, :] - P[:, None, :]; r2 = np.sum(diff * diff, axis=-1); r = np.sqrt(np.maximum(0.0, r2))
    cs = math.sqrt(4.0 * math.pi); z = math.pi * np.sqrt(2.0 / W); z2 = z * z
    zab = (z[:, None] * z[None, :]) / np.sqrt(z2[:, None] + z2[None, :])
    with np.errstate(divide="ignore", invalid="ignore"):
        S = np.where(r > 1e-12, erf(zab * r) / r, cs / np.sqrt(W)[:, None])
    np.fill_diagonal(S, cs / np.sqrt(W))
    zr = zab * r; ge = erf(zr) - (2.0 / math.sqrt(math.pi)) * zr * np.exp(-zr * zr)
    dnb = np.sum(diff * N[None, :, :], axis=-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        D = np.where(r > 1e-12, (W[None, :] / (4.0 * math.pi)) * dnb * ge / (r2 * r), 0.0)
    np.fill_diagonal(D, 0.0); np.fill_diagonal(D, 0.5 - np.sum(D, axis=1))
    es, vs = np.linalg.eigh(S); Sih = (vs * (es ** -0.5)[None, :]) @ vs.T; Sh = (vs * (es ** 0.5)[None, :]) @ vs.T
    K = Sih @ D @ Sh; Ks = 0.5 * (K + K.T); mu, V = np.linalg.eigh(Ks)
    lam = (eps + 1.0) / (2.0 * (eps - 1.0)); rm = (0.5 + np.clip(mu, -0.5, 0.5)) / (lam + np.clip(mu, -0.5, 0.5))
    U = Sih @ V; Q_ang = -(U * rm[None, :]) @ U.T; Q_ang = 0.5 * (Q_ang + Q_ang.T)
    cl = float(np.linalg.norm(np.sum(W[:, None] * N, axis=0))) / float(np.sum(W))
    return {"Q_ang": Q_ang, "Q_au": Q_ang / BOHR_TO_ANG, "M": len(W), "minS": float(es[0]), "mu0": float(mu[0]), "mu1": float(mu[-1]), "cl": cl}


def _esp_on_op(P: np.ndarray, Q_ang: np.ndarray, Xq: np.ndarray, q: np.ndarray) -> float:
    d = np.sqrt(np.sum((P[:, None, :] - np.asarray(Xq, float)[None, :, :]) ** 2, axis=-1))
    Phi = (1.0 / d) @ np.asarray(q, float)
    return 0.5 * COULOMB_KCAL_ANG * float(Phi @ Q_ang @ Phi)


# --- Independent Minkowski, Ray-TT, Stereographic SASA ---

def _f6(x: float) -> float:
    if x <= 0.0: return 0.0
    if x > 50.0: return 1.0
    return max(0.0, 1.0 - math.exp(-x) * (1.0 + x * (1.0 + x * (0.5 + x * (1.0 / 6.0 + x * (1.0 / 24.0 + x * (1.0 / 120.0 + x / 720.0)))))))


def w6_tail(b: float, r: float) -> float:
    x = b * r
    if x > 50.0: return 1.0 / (3.0 * r * r * r)
    return _f6(x) / (3.0 * r * r * r) + (b ** 3) * math.exp(-x) * (x ** 3 + 3.0 * x * x + 6.0 * x + 6.0) / 2160.0


def e2_tail(b: float, r: float) -> float:
    x = b * r
    return 0.0 if x > 700.0 else math.exp(-x) * (x * x + 2.0 * x + 2.0) / (b ** 3)


def _stereo_arc(a: float, b: float, rho: float, sa: float, t1: float, t2: float) -> Tuple[float, float]:
    dt = t2 - t1
    if dt <= 1e-15: return 0.0, 0.0
    c = math.hypot(a, b); A = 1.0 + c * c + rho * rho; B = 2.0 * c * rho
    disc = math.sqrt(max((1.0 + (c - rho) ** 2) * (1.0 + (c + rho) ** 2), 1e-30))
    coef = (rho * rho - c * c - 1.0) / disc
    if dt >= 2.0 * math.pi - 1e-13: return 2.0 * math.pi * (1.0 + coef), 2.0 * math.pi * sa
    if c < 1e-14: return dt * (1.0 + coef), dt * sa
    phi0 = math.atan2(b, a); k = math.sqrt((A - B) / (A + B))
    def _F(s: float) -> float:
        turns = math.floor((s + math.pi) / (2.0 * math.pi))
        hw = 0.5 * (s - turns * 2.0 * math.pi)
        return 2.0 * (math.atan2(k * math.sin(hw), math.cos(hw)) + turns * math.pi)
    dF = _F(t2 - phi0) - _F(t1 - phi0)
    return dt + coef * dF, sa * dF


def _power_center(pts: np.ndarray, r2: np.ndarray):
    if len(pts) == 1: return pts[0].copy(), -float(r2[0])
    p0 = pts[0]; D = pts[1:] - p0[None, :]
    try: alpha = np.linalg.solve(2.0 * (D @ D.T), np.sum(D * D, axis=1) - r2[1:] + r2[0])
    except np.linalg.LinAlgError: return None, float("inf")
    p = p0 + D.T @ alpha
    return p, float(np.sum((p - p0) ** 2) - r2[0])


def exact_euler(C: np.ndarray, R: np.ndarray) -> int:
    C = np.asarray(C, float); R = np.asarray(R, float); n = len(R)
    if n == 0: return 0
    keep = []
    for i in range(n):
        cov = False
        for j in range(n):
            if i == j: continue
            d = float(np.linalg.norm(C[i] - C[j]))
            if d + R[i] < R[j] + 1e-12:
                if d < 1e-12 and abs(R[i] - R[j]) < 1e-12 and i < j: continue
                cov = True; break
        if not cov: keep.append(i)
    C, R = C[keep], R[keep]; n = len(R)
    if n == 1: return 1
    X = C - C.mean(axis=0)[None, :]; _, s, vt = np.linalg.svd(X, full_matrices=False)
    dim = int(np.sum(s > 1e-9))
    if dim == 0: return 1
    P = X @ vt[:dim].T; R2 = R * R
    if dim == 1:
        ivs = sorted((float(P[i, 0] - R[i]), float(P[i, 0] + R[i])) for i in range(n))
        mg = [list(ivs[0])]
        for lo, hi in ivs[1:]:
            if lo <= mg[-1][1] + 1e-12: mg[-1][1] = max(mg[-1][1], hi)
            else: mg.append([lo, hi])
        return len(mg)
    z = np.sum(P * P, axis=1) - R2; sp2 = max(1.0, float(np.max(np.sum(P * P, axis=1))))
    ap = np.zeros(dim + 1, float); ap[-1] = float(np.max(z)) + 10.0 * sp2
    hull = ConvexHull(np.vstack([np.column_stack([P, z]), ap[None, :]]), qhull_options="Qt")
    ts = [tuple(sorted(int(v) for v in smp)) for smp, eq in zip(hull.simplices, hull.equations) if (n not in smp) and (eq[-2] < -1e-12)]
    sbk = [set() for _ in range(dim + 1)]
    for t in ts:
        for k in range(dim + 1):
            for sub in itertools.combinations(t, k + 1): sbk[k].add(sub)
    abk = [set() for _ in range(dim + 1)]
    for k in range(dim, -1, -1):
        if k < dim:
            for sup in abk[k + 1]:
                for sub in itertools.combinations(sup, k + 1): abk[k].add(sub)
        for sig in sbk[k]:
            if sig in abk[k]: continue
            ix = list(sig); pc, w = _power_center(P[ix], R2[ix])
            if pc is None or w > 1e-11: continue
            pwa = np.sum((P - pc[None, :]) ** 2, axis=1) - R2; msk = np.ones(n, dtype=bool); msk[ix] = False
            if np.any(pwa[msk] < w - 1e-9): continue
            abk[k].add(sig)
    return int(sum(((-1) ** k) * len(abk[k]) for k in range(dim + 1)))


def exact_minkowski_V_A_H(C: np.ndarray, R: np.ndarray) -> Tuple[float, float, float, int, float]:
    C = np.asarray(C, float); R = np.asarray(R, float); chi = exact_euler(C, R)
    keep = [i for i in range(len(R)) if not any(float(np.linalg.norm(C[i] - C[j])) < 1e-12 and abs(float(R[i] - R[j])) < 1e-12 for j in range(i))]
    C, R = C[keep], R[keep]; n = len(R); dm = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1))
    V_tot = A_tot = H_sph = H_seam = 0.0; cl_vec = np.zeros(3, float); TWO_PI = 2.0 * math.pi
    def inv_st(x, y, ex, ey, npole):
        r2 = x * x + y * y; invd = 1.0 / (1.0 + r2)
        return (2.0 * x * invd) * ex + (2.0 * y * invd) * ey + ((r2 - 1.0) * invd) * npole
    def stokes_arc(ej, ca, sa, ac_v, bc_v, rc_v, t1, t2, dl, ex, ey, npole):
        if sa < 1e-14 or dl < 1e-15: return np.zeros(3)
        dphi = dl / sa
        if abs(dphi - TWO_PI) < 1e-12: return -math.pi * (sa * sa) * ej
        ref = np.array([1.0, 0.0, 0.0]) if abs(float(ej[0])) < 0.8 else np.array([0.0, 1.0, 0.0])
        ea = np.cross(ej, ref); ea /= np.linalg.norm(ea); eb = np.cross(ej, ea)
        u1 = inv_st(ac_v + rc_v * math.cos(t1), bc_v + rc_v * math.sin(t1), ex, ey, npole)
        tm = 0.5 * (t1 + t2); xm, ym = ac_v + rc_v * math.cos(tm), bc_v + rc_v * math.sin(tm)
        um = inv_st(xm, ym, ex, ey, npole); dxm, dym = -rc_v * math.sin(tm), rc_v * math.cos(tm)
        r2 = xm * xm + ym * ym; invd = 1.0 / (1.0 + r2); dr2 = 2.0 * (xm * dxm + ym * dym)
        dudt = ((2.0 * dxm * invd - 2.0 * xm * dr2 * invd * invd) * ex + (2.0 * dym * invd - 2.0 * ym * dr2 * invd * invd) * ey + (2.0 * dr2 * invd * invd) * npole)
        u2 = inv_st(ac_v + rc_v * math.cos(t2), bc_v + rc_v * math.sin(t2), ex, ey, npole)
        u_s = u1 if float(np.dot(np.cross(um, dudt), ej)) < 0.0 else u2
        phi1 = math.atan2(float(np.dot(u_s, eb)), float(np.dot(u_s, ea))); phi2 = phi1 - dphi
        i2 = 0.5 * (sa * sa * phi2 * ej - sa * ca * (math.sin(phi2) * ea - math.cos(phi2) * eb))
        i1 = 0.5 * (sa * sa * phi1 * ej - sa * ca * (math.sin(phi1) * ea - math.cos(phi1) * eb))
        return i2 - i1
    for i in range(n):
        Ri = float(R[i]); ci = C[i]; nbr = np.flatnonzero((dm[i] < (Ri + R)) & (np.arange(n) != i))
        if len(nbr) == 0:
            om = 4.0 * math.pi; A_tot += Ri * Ri * om; H_sph += Ri * om; V_tot += (Ri ** 3) * om / 3.0; continue
        cn, rn = C[nbr], R[nbr]; dv = cn - ci[None, :]; d = np.sqrt(np.sum(dv * dv, axis=1))
        if np.any(d + Ri <= rn + 1e-12): continue
        keep_n = (d > 1e-12) & (d < Ri + rn - 1e-12) & (d + rn > Ri + 1e-12)
        if not np.any(keep_n):
            om = 4.0 * math.pi; A_tot += Ri * Ri * om; H_sph += Ri * om; V_tot += (Ri ** 3) * om / 3.0; continue
        dv, d, rn = dv[keep_n], d[keep_n], rn[keep_n]; U = dv / d[:, None]
        CA = np.clip((Ri * Ri + d * d - rn * rn) / (2.0 * Ri * d), -1.0, 1.0)
        uniq = []
        for idx in range(len(CA)):
            if not any(float(np.dot(U[idx], U[u])) > 1.0 - 1e-12 and abs(float(CA[idx] - CA[u])) < 1e-11 for u in uniq): uniq.append(idx)
        U, CA, d, rn = U[uniq], CA[uniq], d[uniq], rn[uniq]; SA = np.sqrt(np.maximum(0.0, 1.0 - CA * CA)); m = len(CA)
        if m == 1:
            om = 2.0 * math.pi * (1.0 + float(CA[0])); mi = -math.pi * (float(SA[0]) ** 2) * U[0]
            A_tot += Ri * Ri * om; H_sph += Ri * om; V_tot += ((Ri ** 3) * om + (Ri ** 2) * float(np.dot(ci, mi))) / 3.0; cl_vec += (Ri ** 2) * mi
            beta = math.acos(max(-1.0, min(1.0, (Ri * Ri + float(rn[0]) ** 2 - float(d[0]) ** 2) / (2.0 * Ri * float(rn[0])))))
            H_seam -= 0.25 * beta * (2.0 * math.pi * Ri * float(SA[0])); continue
        bg = -1.0; Np = U[0].copy()
        for qi in range(m):
            gp = float(np.min(np.abs(U @ U[qi] - CA)))
            if gp > bg: bg, Np = gp, U[qi].copy()
        if bg < 5e-2:
            for qi in range(m):
                u0 = U[qi]; rf = np.array([1.0, 0.0, 0.0]) if abs(u0[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
                e1 = np.cross(u0, rf); e1 /= np.linalg.norm(e1); e2 = np.cross(u0, e1); a0 = math.acos(float(CA[qi]))
                for st in range(1, 64):
                    ra = min(0.5 * a0, 0.05 * (st / 8.0)); ph = st * 2.399963229728653
                    cd = math.cos(ra) * u0 + math.sin(ra) * (math.cos(ph) * e1 + math.sin(ph) * e2); cd /= np.linalg.norm(cd)
                    if float(cd @ u0) <= float(CA[qi]) + 1e-5: continue
                    gp = float(np.min(np.abs(U @ cd - CA)))
                    if gp > bg: bg, Np = gp, cd
                    if bg > 0.15: break
                if bg > 0.15: break
            if bg < 5e-2:
                gd = math.pi * (3.0 - math.sqrt(5.0))
                for k in range(256):
                    z = 1.0 - 2.0 * (k + 0.5) / 256.0; rx = math.sqrt(max(0.0, 1.0 - z * z))
                    cd = np.array([rx * math.cos(gd * k), rx * math.sin(gd * k), z]); dt_c = U @ cd
                    if np.any(dt_c > CA + 1e-5):
                        gp = float(np.min(np.abs(dt_c - CA)))
                        if gp > bg: bg, Np = gp, cd
        rf = np.array([1.0, 0.0, 0.0]) if abs(Np[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        ex = np.cross(Np, rf); ex /= np.linalg.norm(ex); ey = np.cross(Np, ex)
        ux, uy, uz = U @ ex, U @ ey, U @ Np; Dj = CA - uz; a, b_c, rho, is_out = ux / Dj, uy / Dj, SA / np.abs(Dj), Dj < 0.0
        om = 0.0; mi = np.zeros(3)
        for j in range(m):
            aj, bj, rj, sj, cj = float(a[j]), float(b_c[j]), float(rho[j]), float(SA[j]), float(CA[j])
            blocked, fb = [], False
            for k in range(m):
                if k == j: continue
                ak, bk, rk = float(a[k]), float(b_c[k]), float(rho[k]); dist = math.hypot(ak - aj, bk - bj)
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
                da, dl = _stereo_arc(aj, bj, rj, sj, 0.0, TWO_PI); om += sgn * da; H_seam -= 0.25 * beta * Ri * dl
                mi += stokes_arc(U[j], cj, sj, aj, bj, rj, 0.0, TWO_PI, dl, ex, ey, Np); continue
            blocked.sort(); merged = [list(blocked[0])]
            for lo, hi in blocked[1:]:
                if lo <= merged[-1][1] + 1e-13: merged[-1][1] = max(merged[-1][1], hi)
                else: merged.append([lo, hi])
            cur = 0.0
            for lo, hi in merged:
                if lo > cur + 1e-13:
                    da, dl = _stereo_arc(aj, bj, rj, sj, cur, lo); om += sgn * da; H_seam -= 0.25 * beta * Ri * dl
                    mi += stokes_arc(U[j], cj, sj, aj, bj, rj, cur, lo, dl, ex, ey, Np)
                cur = max(cur, hi)
            if cur < TWO_PI - 1e-13:
                da, dl = _stereo_arc(aj, bj, rj, sj, cur, TWO_PI); om += sgn * da; H_seam -= 0.25 * beta * Ri * dl
                mi += stokes_arc(U[j], cj, sj, aj, bj, rj, cur, TWO_PI, dl, ex, ey, Np)
        om = max(0.0, min(4.0 * math.pi, om))
        A_tot += Ri * Ri * om; H_sph += Ri * om; V_tot += ((Ri ** 3) * om + (Ri ** 2) * float(np.dot(ci, mi))) / 3.0; cl_vec += (Ri ** 2) * mi
    return V_tot, A_tot, H_sph + H_seam, chi, float(np.linalg.norm(cl_vec))


def ray_tt(xyz: np.ndarray, radii: np.ndarray, idx: int, b1: float, b2: float) -> Tuple[float, float, float, float]:
    n = len(radii); Ri = float(radii[idx])
    if n == 1: return 4 * math.pi * w6_tail(b1, Ri), 4 * math.pi * w6_tail(b2, Ri), 4 * math.pi * e2_tail(b1, Ri), 4 * math.pi * e2_tail(b2, Ri)
    Q, is_col = intrinsic_frame(xyz, idx)
    bd, wts = (GL_D_2048, GL_W_2048) if is_col else (RAYS_2048, np.full(2048, 1.0 / 2048.0))
    dirs = bd @ Q.T; others = [j for j in range(n) if j != idx]
    rel = xyz[others] - xyz[idx][None, :]; r_o = radii[others]
    proj = dirs @ rel.T; rel_sq = np.sum(rel * rel, axis=1)[None, :]
    disc = proj * proj - (rel_sq - (r_o * r_o)[None, :]); hit = disc > 0.0; sd = np.sqrt(np.maximum(0.0, disc))
    rlo = proj - sd; rhi = proj + sd; valid = hit & (rhi > Ri + 1e-13)
    w1_0, w2_0, e1_0, e2_0 = w6_tail(b1, Ri), w6_tail(b2, Ri), e2_tail(b1, Ri), e2_tail(b2, Ri)
    s1 = s2 = r1 = r2 = 0.0
    for m in range(len(dirs)):
        wm = 4.0 * math.pi * float(wts[m]); ks = np.flatnonzero(valid[m])
        if len(ks) == 0: s1 += wm * w1_0; s2 += wm * w2_0; r1 += wm * e1_0; r2 += wm * e2_0; continue
        cur = Ri
        for lo, hi in sorted((max(Ri, float(rlo[m, k])), float(rhi[m, k])) for k in ks):
            if lo > cur + 1e-13:
                s1 += wm * (w6_tail(b1, cur) - w6_tail(b1, lo)); s2 += wm * (w6_tail(b2, cur) - w6_tail(b2, lo))
                r1 += wm * (e2_tail(b1, cur) - e2_tail(b1, lo)); r2 += wm * (e2_tail(b2, cur) - e2_tail(b2, lo))
            if hi > cur: cur = hi
        s1 += wm * w6_tail(b1, cur); s2 += wm * w6_tail(b2, cur); r1 += wm * e2_tail(b1, cur); r2 += wm * e2_tail(b2, cur)
    return s1, s2, r1, r2


def exposed_solid_angle(ci: np.ndarray, Ri: float, cn: np.ndarray, rn: np.ndarray) -> float:
    if len(rn) == 0: return 4.0 * math.pi
    dv = cn - ci[None, :]; d = np.sqrt(np.sum(dv * dv, axis=1))
    if np.any(d + Ri <= rn + 1e-12): return 0.0
    keep = (d > 1e-12) & (d < Ri + rn - 1e-12) & (d + rn > Ri + 1e-12)
    if not np.any(keep): return 4.0 * math.pi
    dv, d, rn = dv[keep], d[keep], rn[keep]; U = dv / d[:, None]
    CA = np.clip((Ri * Ri + d * d - rn * rn) / (2.0 * Ri * d), -1.0, 1.0)
    uniq = []
    for idx in range(len(CA)):
        if not any(float(np.dot(U[idx], U[u])) > 1.0 - 1e-12 and abs(float(CA[idx] - CA[u])) < 1e-11 for u in uniq): uniq.append(idx)
    U, CA = U[uniq], CA[uniq]; SA = np.sqrt(np.maximum(0.0, 1.0 - CA * CA)); m = len(CA)
    if m == 1: return 2.0 * math.pi * (1.0 + float(CA[0]))
    Np = U[0].copy(); bg = float(np.min(np.abs(U @ Np - CA)))
    if bg < 1e-2:
        u0 = U[0]; rf0 = np.array([1.0, 0.0, 0.0]) if abs(u0[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        e1 = np.cross(u0, rf0); e1 /= np.linalg.norm(e1); e2 = np.cross(u0, e1); a0 = math.acos(float(CA[0]))
        for st in range(1, 64):
            ra = min(0.5 * a0, 0.05 * (st / 8.0)); ph = st * 2.399963229728653
            cd = math.cos(ra) * u0 + math.sin(ra) * (math.cos(ph) * e1 + math.sin(ph) * e2); cd /= np.linalg.norm(cd)
            if float(cd @ u0) <= float(CA[0]) + 1e-5: continue
            gp = float(np.min(np.abs(U @ cd - CA)))
            if gp > bg: bg, Np = gp, cd
            if bg > 5e-2: break
        if bg < 1e-4:
            gd = math.pi * (3.0 - math.sqrt(5.0))
            for k in range(256):
                z = 1.0 - 2.0 * (k + 0.5) / 256.0; rx = math.sqrt(max(0.0, 1.0 - z * z))
                cd = np.array([rx * math.cos(gd * k), rx * math.sin(gd * k), z]); dt_c = U @ cd
                if np.any(dt_c > CA + 1e-5):
                    gp = float(np.min(np.abs(dt_c - CA)))
                    if gp > bg: bg, Np = gp, cd
    rf = np.array([1.0, 0.0, 0.0]) if abs(Np[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
    ex = np.cross(Np, rf); ex /= np.linalg.norm(ex); ey = np.cross(Np, ex)
    ux, uy, uz = U @ ex, U @ ey, U @ Np; Dj = CA - uz; a, bc, rho, iso = ux / Dj, uy / Dj, SA / np.abs(Dj), Dj < 0.0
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
        if not blk: om += sgn * _stereo_arc(aj, bj, rj, sj, 0.0, TP)[0]; continue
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


# --- Independent Covalent All-Atom Side-Chain Builder & Packer ---

def _unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-15 else np.array([1.0, 0.0, 0.0], float)


def _nerf_indep(A: np.ndarray, B: np.ndarray, C: np.ndarray, r: float, ang_d: float, dih_d: float) -> np.ndarray:
    bc = _unit(C - B); ab = B - A; n = np.cross(ab, bc); nn = float(np.linalg.norm(n))
    if nn < 1e-12:
        rf = np.array([1.0, 0.0, 0.0]) if abs(float(bc[0])) < 0.8 else np.array([0.0, 1.0, 0.0])
        n = _unit(np.cross(rf, bc))
    else:
        n = n / nn
    m = np.cross(n, bc); th = math.radians(ang_d); ch = math.radians(dih_d)
    return C + r * (-math.cos(th) * bc + math.sin(th) * (math.cos(ch) * m - math.sin(ch) * n))


def _cb_indep(N: np.ndarray, CA: np.ndarray, C: np.ndarray) -> np.ndarray:
    u = _unit(N - CA); v = _unit(C - CA); bis = _unit(u + v); z = _unit(np.cross(u, v))
    cb = min(0.95, (1.0 / 3.0) / max(0.2, float(np.dot(u, bis))))
    return CA + 1.53 * (-cb * bis + math.sqrt(max(0.0, 1.0 - cb * cb)) * z)


def _rots_indep(aa: str) -> List[Tuple[float, ...]]:
    S = (180.0, -60.0, 60.0); P2 = (90.0, 30.0, 150.0); P1 = (90.0, -90.0, 30.0, -30.0, 150.0, -150.0)
    if aa in ("GLY", "ALA"): return [()]
    if aa == "PRO": return [(-25.0,), (25.0,)]
    if aa in ("SER", "CYS", "VAL", "THR"): return [(c1,) for c1 in S]
    if aa in ("ILE", "LEU"): return [(c1, c2) for c1 in S for c2 in S]
    if aa == "MET": return [(c1, c2, c3) for c1 in S for c2 in S for c3 in S]
    if aa in ("ASP", "PHE", "TYR"): return [(c1, c2) for c1 in S for c2 in P2]
    if aa in ("ASN", "HIS", "TRP"): return [(c1, c2) for c1 in S for c2 in P1]
    if aa == "GLU": return [(c1, c2, c3) for c1 in S for c2 in S for c3 in P2]
    if aa == "GLN": return [(c1, c2, c3) for c1 in S for c2 in S for c3 in P1]
    if aa in ("LYS", "ARG"): return [(c1, c2, c3, c4) for c1 in S for c2 in S for c3 in S for c4 in S]
    raise ValueError(aa)


ROTS_INDEP = {aa: _rots_indep(aa) for aa in AA_ORDER_20}


def build_sc_indep(aa: str, N: np.ndarray, CA: np.ndarray, C: np.ndarray, rp: Tuple[float, ...]) -> List[Tuple[str, np.ndarray]]:
    if aa == "GLY": return []
    CB = _cb_indep(N, CA, C)
    if aa == "ALA": return [("C", CB)]
    if aa == "PRO":
        puck = float(rp[0]); u_nc = _unit(CA - N); v = CB - N
        e_in = _unit(v - float(np.dot(v, u_nc)) * u_nc); th = math.radians(112.0)
        CD = N + 1.47 * (math.cos(th) * u_nc + math.sin(th) * e_in)
        mid = 0.5 * (CB + CD); d_bd = float(np.linalg.norm(CD - CB)); r_cc = 1.52
        hd = min(0.5 * d_bd, r_cc - 0.05); h_cg = math.sqrt(max(1e-6, r_cc * r_cc - hd * hd))
        ax = _unit(CD - CB); out_r = mid - 0.5 * (N + CA); e_out = _unit(out_r - float(np.dot(out_r, ax)) * ax)
        e_nrm = _unit(np.cross(ax, e_out)); pr = math.radians(puck)
        return [("C", CB), ("C", mid + h_cg * (math.cos(pr) * e_out + math.sin(pr) * e_nrm)), ("C", CD)]
    c1 = float(rp[0])
    if aa == "SER": return [("C", CB), ("O", _nerf_indep(N, CA, CB, 1.43, 111.0, c1))]
    if aa == "CYS": return [("C", CB), ("S", _nerf_indep(N, CA, CB, 1.81, 114.0, c1))]
    if aa == "VAL": return [("C", CB), ("C", _nerf_indep(N, CA, CB, 1.53, 110.5, c1)), ("C", _nerf_indep(N, CA, CB, 1.53, 110.5, c1 + 120.0))]
    if aa == "THR": return [("C", CB), ("O", _nerf_indep(N, CA, CB, 1.43, 109.5, c1)), ("C", _nerf_indep(N, CA, CB, 1.53, 110.5, c1 + 120.0))]
    if aa == "ILE":
        CG1 = _nerf_indep(N, CA, CB, 1.53, 111.0, c1); CG2 = _nerf_indep(N, CA, CB, 1.53, 110.5, c1 + 120.0)
        return [("C", CB), ("C", CG1), ("C", CG2), ("C", _nerf_indep(CA, CB, CG1, 1.53, 114.0, float(rp[1])))]
    if aa == "LEU":
        CG = _nerf_indep(N, CA, CB, 1.53, 116.0, c1); c2 = float(rp[1])
        return [("C", CB), ("C", CG), ("C", _nerf_indep(CA, CB, CG, 1.53, 110.5, c2)), ("C", _nerf_indep(CA, CB, CG, 1.53, 110.5, c2 + 120.0))]
    if aa == "MET":
        CG = _nerf_indep(N, CA, CB, 1.53, 114.0, c1); SD = _nerf_indep(CA, CB, CG, 1.81, 112.5, float(rp[1]))
        return [("C", CB), ("C", CG), ("S", SD), ("C", _nerf_indep(CB, CG, SD, 1.79, 100.5, float(rp[2])))]
    if aa == "ASP":
        CG = _nerf_indep(N, CA, CB, 1.52, 113.0, c1); c2 = float(rp[1])
        return [("C", CB), ("C", CG), ("O", _nerf_indep(CA, CB, CG, 1.25, 118.5, c2)), ("O", _nerf_indep(CA, CB, CG, 1.25, 118.5, c2 + 180.0))]
    if aa == "ASN":
        CG = _nerf_indep(N, CA, CB, 1.52, 113.0, c1); c2 = float(rp[1])
        return [("C", CB), ("C", CG), ("O", _nerf_indep(CA, CB, CG, 1.23, 120.5, c2)), ("N", _nerf_indep(CA, CB, CG, 1.33, 116.5, c2 + 180.0))]
    if aa == "GLU":
        CG = _nerf_indep(N, CA, CB, 1.53, 114.0, c1); CD = _nerf_indep(CA, CB, CG, 1.52, 113.0, float(rp[1])); c3 = float(rp[2])
        return [("C", CB), ("C", CG), ("C", CD), ("O", _nerf_indep(CB, CG, CD, 1.25, 118.5, c3)), ("O", _nerf_indep(CB, CG, CD, 1.25, 118.5, c3 + 180.0))]
    if aa == "GLN":
        CG = _nerf_indep(N, CA, CB, 1.53, 114.0, c1); CD = _nerf_indep(CA, CB, CG, 1.52, 113.0, float(rp[1])); c3 = float(rp[2])
        return [("C", CB), ("C", CG), ("C", CD), ("O", _nerf_indep(CB, CG, CD, 1.23, 120.5, c3)), ("N", _nerf_indep(CB, CG, CD, 1.33, 116.5, c3 + 180.0))]
    if aa == "LYS":
        CG = _nerf_indep(N, CA, CB, 1.53, 114.0, c1); CD = _nerf_indep(CA, CB, CG, 1.53, 112.0, float(rp[1]))
        CE = _nerf_indep(CB, CG, CD, 1.53, 112.0, float(rp[2]))
        return [("C", CB), ("C", CG), ("C", CD), ("C", CE), ("N", _nerf_indep(CG, CD, CE, 1.49, 112.0, float(rp[3])))]
    if aa == "ARG":
        CG = _nerf_indep(N, CA, CB, 1.53, 114.0, c1); CD = _nerf_indep(CA, CB, CG, 1.53, 112.0, float(rp[1]))
        NE = _nerf_indep(CB, CG, CD, 1.46, 112.0, float(rp[2])); CZ = _nerf_indep(CG, CD, NE, 1.33, 124.0, float(rp[3]))
        return [("C", CB), ("C", CG), ("C", CD), ("N", NE), ("C", CZ), ("N", _nerf_indep(CD, NE, CZ, 1.33, 120.0, 0.0)), ("N", _nerf_indep(CD, NE, CZ, 1.33, 120.0, 180.0))]
    if aa in ("PHE", "TYR"):
        CG = _nerf_indep(N, CA, CB, 1.51, 113.5, c1); CD1_r = _nerf_indep(CA, CB, CG, 1.395, 120.0, float(rp[1]))
        u_ax = _unit(CG - CB); vp = CD1_r - CG; ep = _unit(vp - float(np.dot(vp, u_ax)) * u_ax)
        r_ar = 1.395; c60, s60 = 0.5, math.sqrt(3.0) * 0.5
        CZ = CG + (2.0 * r_ar) * u_ax
        out = [("C", CB), ("C", CG), ("C", CG + r_ar * (c60 * u_ax + s60 * ep)), ("C", CG + r_ar * (c60 * u_ax - s60 * ep)),
               ("C", CG + r_ar * ((c60 + 1.0) * u_ax + s60 * ep)), ("C", CG + r_ar * ((c60 + 1.0) * u_ax - s60 * ep)), ("C", CZ)]
        if aa == "TYR": out.append(("O", CZ + 1.37 * u_ax))
        return out
    if aa == "HIS":
        CG = _nerf_indep(N, CA, CB, 1.50, 113.5, c1); nr = _nerf_indep(CA, CB, CG, 1.37, 126.0, float(rp[1]))
        u_ax = _unit(CG - CB); ep = _unit((nr - CG) - float(np.dot(nr - CG, u_ax)) * u_ax)
        r5 = 1.36 / (2.0 * math.sin(math.pi / 5.0)); ctr = CG + r5 * u_ax
        v5 = lambda k: ctr + r5 * (math.cos(math.pi - 2.0 * math.pi * k / 5.0) * u_ax + math.sin(math.pi - 2.0 * math.pi * k / 5.0) * ep)
        return [("C", CB), ("C", CG), ("N", v5(1)), ("C", v5(2)), ("N", v5(3)), ("C", v5(4))]
    if aa == "TRP":
        CG = _nerf_indep(N, CA, CB, 1.50, 113.5, c1); dr = _nerf_indep(CA, CB, CG, 1.37, 126.0, float(rp[1]))
        u_ax = _unit(CG - CB); ep = _unit((dr - CG) - float(np.dot(dr - CG, u_ax)) * u_ax)
        s5 = 1.38; r5 = s5 / (2.0 * math.sin(math.pi / 5.0)); ctr5 = CG + r5 * u_ax
        v5 = lambda k: ctr5 + r5 * (math.cos(math.pi - 2.0 * math.pi * k / 5.0) * u_ax + math.sin(math.pi - 2.0 * math.pi * k / 5.0) * ep)
        CD1, NE1, CE2, CD2 = v5(1), v5(2), v5(3), v5(4)
        edge = CE2 - CD2; s6 = float(np.linalg.norm(edge)); ee = edge / s6; me = 0.5 * (CD2 + CE2)
        eo = _unit((me - ctr5) - float(np.dot(me - ctr5, ee)) * ee); c6 = me + (s6 * math.sqrt(3.0) * 0.5) * eo
        return [("C", CB), ("C", CG), ("C", CD1), ("N", NE1), ("C", CE2), ("C", CD2),
                ("C", c6 + s6 * ee), ("C", c6 + 0.5 * s6 * ee + s6 * math.sqrt(3.0) * 0.5 * eo),
                ("C", c6 - 0.5 * s6 * ee + s6 * math.sqrt(3.0) * 0.5 * eo), ("C", c6 - s6 * ee)]
    raise ValueError(aa)


_SC_BONDS_INDEP: Dict[str, Tuple[int, List[Tuple[int, int]]]] = {
    "GLY": (0, []), "ALA": (1, [(1, 4)]), "SER": (2, [(1, 4), (4, 5)]), "CYS": (2, [(1, 4), (4, 5)]),
    "VAL": (3, [(1, 4), (4, 5), (4, 6)]), "THR": (3, [(1, 4), (4, 5), (4, 6)]), "PRO": (3, [(1, 4), (4, 5), (5, 6), (6, 0)]),
    "ILE": (4, [(1, 4), (4, 5), (4, 6), (5, 7)]), "LEU": (4, [(1, 4), (4, 5), (5, 6), (5, 7)]), "MET": (4, [(1, 4), (4, 5), (5, 6), (6, 7)]),
    "ASP": (4, [(1, 4), (4, 5), (5, 6), (5, 7)]), "ASN": (4, [(1, 4), (4, 5), (5, 6), (5, 7)]),
    "GLU": (5, [(1, 4), (4, 5), (5, 6), (6, 7), (6, 8)]), "GLN": (5, [(1, 4), (4, 5), (5, 6), (6, 7), (6, 8)]),
    "LYS": (5, [(1, 4), (4, 5), (5, 6), (6, 7), (7, 8)]),
    "HIS": (6, [(1, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 5)]),
    "ARG": (7, [(1, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9), (8, 10)]),
    "PHE": (7, [(1, 4), (4, 5), (5, 6), (5, 7), (6, 8), (7, 9), (8, 10), (9, 10)]),
    "TYR": (8, [(1, 4), (4, 5), (5, 6), (5, 7), (6, 8), (7, 9), (8, 10), (9, 10), (10, 11)]),
    "TRP": (10, [(1, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 5), (8, 10), (10, 11), (11, 12), (12, 13), (13, 9)]),
}


def _mk_intra_masks_indep():
    out = {}
    for aa, (msc, edges) in _SC_BONDS_INDEP.items():
        nt = 4 + msc; adj = [[] for _ in range(nt)]
        for u, v in [(0, 1), (1, 2), (2, 3)] + edges: adj[u].append(v); adj[v].append(u)
        dm = np.full((nt, nt), 99, dtype=np.int32)
        for s in range(nt):
            dm[s, s] = 0; q = [s]
            for u in q:
                for v in adj[u]:
                    if dm[s, v] > dm[s, u] + 1: dm[s, v] = dm[s, u] + 1; q.append(v)
        sc_bb = dm[4:, :4] >= 3; sc_sc = np.zeros((msc, msc), dtype=bool)
        for a in range(msc):
            for b in range(a + 1, msc):
                if dm[4 + a, 4 + b] >= 3: sc_sc[a, b] = True
        out[aa] = (sc_bb, sc_sc)
    return out


INTRA_MASKS_INDEP = _mk_intra_masks_indep()


def pack_sc_indep(aa_codes: np.ndarray, bb: np.ndarray, atom_arm: Dict[str, Any], n_passes: int = 2):
    n = len(aa_codes)
    rv = {sym: float(atom_arm["elements"][z]["R_vdW_ang"]) for sym, z in (("N", "7"), ("C", "6"), ("O", "8"), ("S", "16"))}
    bbr = np.array([rv["N"], rv["C"], rv["C"], rv["O"]], float)
    c_xyz, c_rad, c_el = [], [], []
    for i in range(n):
        aa = AA_ORDER_20[int(aa_codes[i])]; cl, els = [], []
        for rp in ROTS_INDEP[aa]:
            at = build_sc_indep(aa, bb[i, 0], bb[i, 1], bb[i, 2], rp)
            if not els: els = [e for e, _ in at]
            cl.append(np.asarray([p for _, p in at], float) if at else np.zeros((0, 3), float))
        c_xyz.append(cl); c_el.append(els); c_rad.append(np.array([rv[e] for e in els], float))
    rot_idx = [0] * n; cur_sc = [c_xyz[i][0] for i in range(n)]
    bb_f = bb.reshape(-1, 3); bb_fr = np.tile(bbr, n)
    def _ce(i: int, sci: np.ndarray) -> float:
        mi = len(sci)
        if mi == 0: return 0.0
        ri = c_rad[i]; aa_i = AA_ORDER_20[int(aa_codes[i])]
        sc_bb_m, sc_sc_m = INTRA_MASKS_INDEP[aa_i]
        dbb_m = np.sqrt(np.sum((sci[:, None, :] - bb_f[None, :, :]) ** 2, axis=-1))
        cut = ri[:, None] + bb_fr[None, :]; msk = np.ones((mi, 4 * n), dtype=bool)
        msk[:, 4 * i:4 * i + 4] = sc_bb_m
        if aa_i == "PRO" and i > 0: msk[2, 4 * (i - 1) + 2] = False
        et = float(np.sum(np.where(msk, np.maximum(0.0, 1.0 - dbb_m / cut), 0.0) ** 4))
        if np.any(sc_sc_m):
            din = np.sqrt(np.sum((sci[:, None, :] - sci[None, :, :]) ** 2, axis=-1))
            et += float(np.sum(np.where(sc_sc_m, np.maximum(0.0, 1.0 - din / (ri[:, None] + ri[None, :])), 0.0) ** 4))
        cai = bb[i, 1]
        for j in range(n):
            if j == i or len(cur_sc[j]) == 0 or float(np.sum((bb[j, 1] - cai) ** 2)) > 484.0: continue
            dsc = np.sqrt(np.sum((sci[:, None, :] - cur_sc[j][None, :, :]) ** 2, axis=-1))
            et += float(np.sum(np.maximum(0.0, 1.0 - dsc / (ri[:, None] + c_rad[j][None, :])) ** 4))
        return et
    for _ in range(n_passes):
        for i in range(n):
            if len(c_xyz[i]) <= 1: continue
            bk = rot_idx[i]; be = _ce(i, c_xyz[i][bk])
            for k in range(len(c_xyz[i])):
                if k == bk: continue
                ek = _ce(i, c_xyz[i][k])
                if ek < be - 1e-12: be, bk = ek, k
            rot_idx[i] = bk; cur_sc[i] = c_xyz[i][bk]
    return rot_idx, [[(e, cur_sc[i][k].copy()) for k, e in enumerate(c_el[i])] for i in range(n)]


def tip_coarse_cb(bb: np.ndarray) -> np.ndarray:
    bb = np.asarray(bb, float); n_at, ca, carbon = bb[:, 0], bb[:, 1], bb[:, 2]
    _u = lambda v: v / np.sqrt(np.sum(v * v, axis=-1, keepdims=True))
    u = _u(n_at - ca); v = _u(carbon - ca); z = _u(np.cross(u, v))
    t = _u(v - u * np.sum(v * u, axis=-1, keepdims=True))
    op, of = math.radians(110.5), math.radians(-122.68)
    ray = _u(u * math.cos(op) + (t * math.cos(of) - z * math.sin(of)) * math.sin(op))
    ray[0] = _u(-0.57735026919 * _u(u[0] + v[0]) + 0.81649658093 * z[0])
    return ca + ray * 1.53


def protein_sphere_sasa_indep(aa_codes: np.ndarray, bb: np.ndarray, atom_arm: Dict[str, Any], sc_rad: np.ndarray) -> np.ndarray:
    n = len(aa_codes); cbs = tip_coarse_cb(bb); r_w = float(atom_arm["elements"]["8"]["R_vdW_ang"])
    r_bb = [float(atom_arm["elements"][z]["R_vdW_ang"]) for z in ("7", "6", "6", "8")]
    Cl, Rl, Kl, RIl = [], [], [], []
    for i in range(n):
        for j in range(4): Cl.append(bb[i, j]); Rl.append(r_bb[j] + r_w); Kl.append(j); RIl.append(i)
        if int(aa_codes[i]) != 5: Cl.append(cbs[i]); Rl.append(float(sc_rad[aa_codes[i]]) + r_w); Kl.append(4); RIl.append(i)
    C, R, K, RI = np.asarray(Cl), np.asarray(Rl), np.asarray(Kl), np.asarray(RIl)
    dm = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1)); out = np.zeros(20, float); m = len(C)
    for a in range(m):
        if K[a] != 4: continue
        nb = np.flatnonzero((dm[a] < (R[a] + R)) & (np.arange(m) != a))
        out[int(aa_codes[RI[a]])] += (float(R[a]) ** 2) * exposed_solid_angle(C[a], float(R[a]), C[nb], R[nb])
    return out


def protein_allatom_sasa_indep(aa_codes: np.ndarray, bb: np.ndarray, sc_heavy, atom_arm: Dict[str, Any]) -> np.ndarray:
    r_w = float(atom_arm["elements"]["8"]["R_vdW_ang"])
    re = {sym: float(atom_arm["elements"][z]["R_vdW_ang"]) + r_w for sym, z in (("N", "7"), ("C", "6"), ("O", "8"), ("S", "16"))}
    bbe = ("N", "C", "C", "O"); Cl, Rl, RIl, ISc = [], [], [], []
    for i in range(len(aa_codes)):
        for j in range(4): Cl.append(bb[i, j]); Rl.append(re[bbe[j]]); RIl.append(i); ISc.append(False)
        for el, xyz in sc_heavy[i]: Cl.append(xyz); Rl.append(re[el]); RIl.append(i); ISc.append(True)
    C, R, RI, ISC = np.asarray(Cl), np.asarray(Rl), np.asarray(RIl), np.asarray(ISc)
    dm = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1)); out = np.zeros(20, float); m = len(C)
    for a in range(m):
        if not ISC[a]: continue
        code = int(aa_codes[RI[a]])
        if code == 5: continue
        nb = np.flatnonzero((dm[a] < (R[a] + R)) & (np.arange(m) != a))
        out[code] += (float(R[a]) ** 2) * exposed_solid_angle(C[a], float(R[a]), C[nb], R[nb])
    return out


def parse_pdb_indep(fp: Path):
    chains: Dict[str, Dict[Tuple[int, str, str], Dict[str, Tuple[str, List[float]]]]] = {}
    with gzip.open(fp, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("ENDMDL"): break
            if not line.startswith("ATOM  "): continue
            if line[16].strip() not in ("", "A"): continue
            an = line[12:16].strip(); el = line[76:78].strip().upper() or an[0].upper()
            if el == "H" or an.startswith("H") or (len(an) >= 2 and an[0].isdigit() and an[1] == "H") or an == "OXT": continue
            rn = line[17:20].strip(); ch = line[21].strip(); key = (int(line[22:26]), line[26].strip(), rn)
            chains.setdefault(ch, {}).setdefault(key, {}).setdefault(an, (el, [float(line[30:38]), float(line[38:46]), float(line[46:54])]))
    ch0 = "A" if "A" in chains else sorted(chains.keys())[0]
    rm = chains[ch0]; ks = sorted(rm.keys(), key=lambda k: (k[0], k[1]))
    aa_c = np.array([AA_TO_CODE[k[2]] for k in ks], np.int32)
    bb = np.array([[rm[k][a][1] for a in ("N", "CA", "C", "O")] for k in ks], float)
    sc = [[(rm[k][an][0], np.asarray(rm[k][an][1], float)) for an in sorted(rm[k]) if an not in ("N", "CA", "C", "O")] for k in ks]
    return ch0, aa_c, bb, sc


def allatom_burial_indep(aa_codes: np.ndarray, bb: np.ndarray, sc_heavy, atom_arm: Dict[str, Any]):
    r_w = float(atom_arm["elements"]["8"]["R_vdW_ang"])
    re = {sym: float(atom_arm["elements"][z]["R_vdW_ang"]) + r_w for sym, z in (("N", "7"), ("C", "6"), ("O", "8"), ("S", "16"))}
    bbe = ("N", "C", "C", "O"); Cl, Rl, RIl, ISc = [], [], [], []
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
        ra = by_r[i]; sca = [a for a in ra if ISC[a]]; af = aself = 0.0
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
    if float(np.std(x)) < 1e-15 or float(np.std(y)) < 1e-15: return None, None
    sr = spearmanr(x, y)
    return float(sr.statistic), float(sr.pvalue)


def _partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> Optional[float]:
    if float(np.std(x)) < 1e-15 or float(np.std(y)) < 1e-15: return None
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


def _eval_nonpolar_indep(elems, xyz, el, w_fb, o_fb, a3a, rho_t, eos_o, f_rel, r_c):
    rv = np.array([float(el[s]["R_vdW_ang"]) for s in elems], float)
    vv, av, hv, chiv, cl = exact_minkowski_V_A_H(xyz, rv)
    rw = float(a3a["R_w_vdW_ang"])
    wcw = float(a3a["rspt_c0_kcal"]) * float(chiv) + float(a3a["rspt_c1_kcal_per_A"]) * hv + float(a3a["rspt_c2_gamma_CP_kcal_per_A2"]) * av
    rsas_w = rv + rw; ddw = drw = 0.0
    for i, sym in enumerate(elems):
        po, ph = w_fb[f"{sym}-O"], w_fb[f"{sym}-H"]
        ido, idh, iro, irh = ray_tt(xyz, rsas_w, i, po["b_ang_inv"], ph["b_ang_inv"])
        ddw -= rho_t * (po["C6_kcal_A6"] * ido + 2.0 * ph["C6_kcal_A6"] * idh)
        drw += rho_t * (po["A_kcal"] * iro + 2.0 * ph["A_kcal"] * irh)
    rho_ch2 = float(eos_o["rho_CH2_A_inv3"])
    wco = float(eos_o["spt_c0_oil_kcal"]) * float(chiv) + float(eos_o["spt_c1_oil_kcal_per_A"]) * hv + float(eos_o["gamma_oil_SPT_kcal_per_A2"]) * av
    rsas_o = rv + r_c; ddo = dro = 0.0
    for i, sym in enumerate(elems):
        pc, ph = o_fb[f"{sym}-C"], o_fb[f"{sym}-H"]
        idc, idh, irc, irh = ray_tt(xyz, rsas_o, i, pc["b_ang_inv"], ph["b_ang_inv"])
        ddo -= rho_ch2 * f_rel * (pc["C6_kcal_A6"] * idc + 2.0 * ph["C6_kcal_A6"] * idh)
        dro += rho_ch2 * f_rel * (pc["A_kcal"] * irc + 2.0 * ph["A_kcal"] * irh)
    _, sasa_w, _, _, _ = exact_minkowski_V_A_H(xyz, rsas_w)
    return {
        "V_vdW_A3": vv, "A_vdW_A2": av, "H_vdW_A": hv, "chi_vdW": chiv, "stokes_closure_norm": cl,
        "sasa_water_A2": sasa_w, "W_cav_water_kcal": wcw, "dG_vdW_water_kcal": ddw + drw,
        "W_cav_oil_kcal": wco, "dG_vdW_oil_kcal": ddo + dro, "r_vdw": rv,
    }


def _chk_scrf_identities(qm_rec: Dict[str, Any], Q_au: np.ndarray, expected_M: int) -> Tuple[float, Dict[str, float]]:
    pv = np.asarray(qm_rec["Phi_vac_au"], float); ps = np.asarray(qm_rec["Phi_sol_au"], float)
    assert len(pv) == len(ps) == expected_M, f"Phi len mismatch: {len(pv)}/{len(ps)} vs {expected_M}"
    g_rig = 0.5 * float(pv @ Q_au @ pv) * HA_TO_KCAL
    g_rf = 0.5 * float(ps @ Q_au @ ps) * HA_TO_KCAL
    de_dist = (float(qm_rec["E_vac_at_Psol_Ha"]) - float(qm_rec["E_vac_Ha"])) * HA_TO_KCAL
    g_scrf = de_dist + g_rf
    dg_pol = g_scrf - g_rig
    err = max(
        abs(g_rig - float(qm_rec["G_QM_rigid_kcal"])),
        abs(g_rf - float(qm_rec["G_rf_kcal"])),
        abs(de_dist - float(qm_rec["dE_dist_kcal"])),
        abs(g_scrf - float(qm_rec["G_QM_SCRF_kcal"])),
        abs(dg_pol - float(qm_rec["dG_pol_kcal"])),
    )
    return err, {"G_rigid": g_rig, "G_rf": g_rf, "dE_dist": de_dist, "G_SCRF": g_scrf, "dG_pol": dg_pol}


def _chk_pack_area_worker(task):
    tag, aac, bb, atom_arm, expected_rot, fixed_rot = task
    if fixed_rot is None:
        ridx, sc = pack_sc_indep(aac, bb, atom_arm)
        assert ridx == expected_rot, f"Rotamer mismatch on {tag}: indep={ridx[:8]} vs driver={expected_rot[:8]}"
    else:
        ridx = list(fixed_rot)
        sc = [build_sc_indep(AA_ORDER_20[int(c)], bb[i, 0], bb[i, 1], bb[i, 2], ROTS_INDEP[AA_ORDER_20[int(c)]][int(r)]) for i, (c, r) in enumerate(zip(aac, ridx))]
    area = protein_allatom_sasa_indep(aac, bb, sc, atom_arm)
    return tag, area


def _chk_pdb_worker(task):
    pid, fp, atom_liv, sc_rad_liv, exp_rot = task
    ch0, aac, bb, sc_cr = parse_pdb_indep(fp)
    rows_cr = allatom_burial_indep(aac, bb, sc_cr, atom_liv)
    ridx, sc_rb = pack_sc_indep(aac, bb, atom_liv)
    assert ridx == exp_rot, f"Rebuilt PDB rotamer mismatch on {pid}"
    rows_rb = allatom_burial_indep(aac, bb, sc_rb, atom_liv)
    # Single-sphere burial
    r_w = float(atom_liv["elements"]["8"]["R_vdW_ang"])
    r_bb = [float(atom_liv["elements"][z]["R_vdW_ang"]) for z in ("7", "6", "6", "8")]
    cbs = tip_coarse_cb(bb); Cl, Rl, Kl, RIl = [], [], [], []
    for i in range(len(aac)):
        for j in range(4): Cl.append(bb[i, j]); Rl.append(r_bb[j] + r_w); Kl.append(j); RIl.append(i)
        if int(aac[i]) != 5: Cl.append(cbs[i]); Rl.append(float(sc_rad_liv[aac[i]]) + r_w); Kl.append(4); RIl.append(i)
    C, R, K, RI = np.asarray(Cl), np.asarray(Rl), np.asarray(Kl), np.asarray(RIl)
    dm = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1))
    sp_bur = []
    for a in range(len(C)):
        if K[a] != 4: continue
        nb = np.flatnonzero((dm[a] < (R[a] + R)) & (np.arange(len(C)) != a))
        sp_bur.append(1.0 - exposed_solid_angle(C[a], float(R[a]), C[nb], R[nb]) / (4.0 * math.pi))
    return pid, ch0, rows_cr, rows_rb, sp_bur


def verify_dir(out_dir: Path, allow_dirty: bool = False, max_workers: int = 8) -> Dict[str, Any]:
    files = ["source.json", "block1_ses_scrf_solvents.json", "block2_ses_qm_scrf.json", "block3_allatom_transfer.json", "summary.json"]
    for name in files:
        p = out_dir / name; sp = out_dir / f"{name}.sha256"
        assert p.exists() and sp.exists(), f"Missing {name} or sidecar"
        assert sha256_file(p) == sp.read_text(encoding="utf-8").strip().split()[0], f"SHA mismatch on {name}"

    src = json.loads((out_dir / "source.json").read_text(encoding="utf-8"))
    b1 = json.loads((out_dir / "block1_ses_scrf_solvents.json").read_text(encoding="utf-8"))
    b2 = json.loads((out_dir / "block2_ses_qm_scrf.json").read_text(encoding="utf-8"))
    b3 = json.loads((out_dir / "block3_allatom_transfer.json").read_text(encoding="utf-8"))
    summ = json.loads((out_dir / "summary.json").read_text(encoding="utf-8"))

    git_dirty = bool(src["git"]["dirty"])
    if not allow_dirty:
        assert not git_dirty, f"Sealed source.json reports dirty Git tree: {src['git']}"
    assert src.get("lp96_c99_sha256") == LP96_C99_PIN
    for req_rel in (
        "Tools/SmoothDielectricAllAtomBridge.lean", "Tools/smooth_dielectric_allatom.py",
        "Tools/check_smooth_dielectric_allatom.py", "Tools/test_smooth_dielectric_allatom.py",
        "docs/audits/smooth-dielectric-allatom-bridge/protocol.md",
        "docs/audits/smooth-dielectric-allatom-bridge/axioms.txt",
    ):
        assert req_rel in src["manifest"], f"Required file missing from manifest: {req_rel}"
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
    b2_a5 = json.loads((REPO_ROOT / "docs/audits/dielectric-burial-bridge/block2_iefpcm_aa.json").read_text())

    # --- Block 1 independent verification ---
    eps_w = float(b1_a3["by_arm"]["living"]["eps_w_tet"])
    eps_o = float(b1_a4["by_arm"]["living"]["eos_primary"]["eps_oil"])
    rw_liv = float(b1_a3["by_arm"]["living"]["R_w_vdW_ang"])
    gamma_cp = float(b1_a3["gamma_CP_kcal_per_A2"])
    max_b1_err = max(abs(eps_w - b1["eps_water"]), abs(eps_o - b1["eps_oil"]), abs(gamma_cp - b1["gamma_CP_water_kcal_per_A2"]))
    sb_ind = {}
    for tag, ev in (("oil", eps_o), ("water", eps_w)):
        ex_b = -0.5 * COULOMB_KCAL_ANG * (1.0 - 1.0 / ev) / 2.0
        ex_o = -COULOMB_KCAL_ANG * ((ev - 1.0) / (2.0 * ev + 1.0)) * (0.01 / 8.0)
        ex_k = -0.5 * COULOMB_KCAL_ANG * sum((((l + 1) * (ev - 1.0)) / ((l + 1) * ev + l)) / (2.0 ** (2 * l + 1)) for l in range(60))
        def _sp(xq, qv, np_v):
            if tag == "water": P, N, W = build_ses_indep([[0, 0, 0]], [2.0], rw_liv, xq, np_v)
            else: P, N, W = build_union_surface_indep([[0, 0, 0]], [2.0], xq, np_v)
            op = build_ief_op_indep(P, N, W, ev)
            return _esp_on_op(P, op["Q_ang"], xq, qv), op
        gb, ob = _sp([[0, 0, 0]], [1.0], 194); gb3, _ = _sp([[0, 0, 0]], [1.0], 386)
        go, oo = _sp([[0, 0, 0.05], [0, 0, -0.05]], [1.0, -1.0], 194)
        gk, ok_ = _sp([[0, 0, 1.0]], [1.0], 194)
        rec = b1["analytical_sphere_benchmarks"][tag]
        sb_ind[tag] = {
            "b_err": abs(gb - ex_b) / abs(ex_b), "o_err": abs(go - ex_o) / abs(ex_o), "k_err": abs(gk - ex_k) / abs(ex_k),
            "minS": min(ob["minS"], oo["minS"], ok_["minS"]),
            "mu0": min(ob["mu0"], oo["mu0"], ok_["mu0"]), "mu1": max(ob["mu1"], oo["mu1"], ok_["mu1"]),
        }
        for gv, rv in [
            (gb, rec["born_ses194_kcal"]), (go, rec["onsager_ses194_kcal"]), (gk, rec["kirkwood_ses194_kcal"]),
            (sb_ind[tag]["minS"], rec["min_eig_S"]), (sb_ind[tag]["mu0"], rec["mu_min_raw"]), (sb_ind[tag]["mu1"], rec["mu_max_raw"]),
            (abs(gb3 - ex_b) / abs(ex_b), rec["born_ses386_rel_err"]),
        ]:
            max_b1_err = max(max_b1_err, abs(gv - float(rv)))

    # 2-solvent QM-SCRF immiscibility
    r_cc, r_ch = 1.54, 1.09; rr = r_cc * 2.0 * math.sqrt(2.0) / 3.0; hz = r_cc / 6.0
    cs = [np.array([rr * math.cos(k * math.pi / 3.0), rr * math.sin(k * math.pi / 3.0), hz if k % 2 == 0 else -hz]) for k in range(6)]
    cyc_el = ["C"] * 6; cyc_xyz_l = list(cs); ca_t, sa_t = math.sqrt(1.0 / 3.0), math.sqrt(2.0 / 3.0)
    for k in range(6):
        c = cs[k]; u1 = _unit(cs[(k - 1) % 6] - c); u2 = _unit(cs[(k + 1) % 6] - c)
        bis = _unit(-(u1 + u2)); perp = _unit(np.cross(u1, u2))
        cyc_el.extend(["H", "H"]); cyc_xyz_l.append(c + r_ch * (ca_t * bis + sa_t * perp)); cyc_xyz_l.append(c + r_ch * (ca_t * bis - sa_t * perp))
    cyc_xyz = np.asarray(cyc_xyz_l); w_el = ["O", "H", "H"]; w_xyz = np.asarray(b2_sa["monomer"]["xyz_ang"], float)
    imm_liv = None
    for arm_name in ("living", "frozen"):
        el = {v["symbol"]: v for v in b1_sa["arms"][arm_name]["elements"].values()}
        a3a = b1_a3["by_arm"][arm_name]; a4a = b1_a4["by_arm"][arm_name]
        rw_a, ew_a = float(a3a["R_w_vdW_ang"]), float(a3a["eps_w_tet"])
        rc_a, eo_a = float(a4a["R_C_vdW_ang"]), float(a4a["eos_primary"]["eps_oil"])
        res_pair = {}
        for mtag, mel, mxyz, drec in [("H2O", w_el, w_xyz, b1["by_arm"][arm_name]["H2O_details"]), ("C6H12", cyc_el, cyc_xyz, b1["by_arm"][arm_name]["C6H12_details"])]:
            npr = _eval_nonpolar_indep(mel, mxyz, el, a3a["tt_pair_force_balance"], a4a["tt_oil_pair_force_balance"], a3a, float(b1_a3["rho_tet_A_inv3"]), a4a["eos_primary"], float(a4a["f_rel_covalent_contraction"]), rc_a)
            Pw, Nw, Ww = build_ses_indep(mxyz, npr["r_vdw"], rw_a, mxyz, 194); opw = build_ief_op_indep(Pw, Nw, Ww, ew_a)
            Po, No, Wo = build_union_surface_indep(mxyz, npr["r_vdw"] + rc_a, mxyz, 194); opo = build_ief_op_indep(Po, No, Wo, eo_a)
            ew_err, wq = _chk_scrf_identities(drec["water_qm"], opw["Q_au"], opw["M"])
            eo_err, oq = _chk_scrf_identities(drec["oil_qm"], opo["Q_au"], opo["M"])
            max_b1_err = max(max_b1_err, ew_err, eo_err)
            if mtag == "H2O":
                assert abs(float(drec["E_vac_Ha"]) - float(b2_sa["monomer"]["E_Ha"])) < 1e-8
            w_tot = npr["W_cav_water_kcal"] + npr["dG_vdW_water_kcal"] + wq["G_SCRF"]
            o_tot = npr["W_cav_oil_kcal"] + npr["dG_vdW_oil_kcal"] + oq["G_SCRF"]
            res_pair[mtag] = {"w_tot": w_tot, "o_tot": o_tot, "o2w": w_tot - o_tot, "wq": wq, "oq": oq}
        irec = b1["by_arm"][arm_name]["two_solvent_immiscibility_qm_scrf"]
        for gv, rv in [
            (res_pair["H2O"]["o2w"], irec["H2O_oil_to_water_kcal"]),
            (res_pair["C6H12"]["o2w"], irec["C6H12_oil_to_water_kcal"]),
            (res_pair["H2O"]["wq"]["G_SCRF"], irec["H2O_G_SCRF_water_kcal"]),
            (res_pair["H2O"]["oq"]["G_SCRF"], irec["H2O_G_SCRF_oil_kcal"]),
        ]:
            max_b1_err = max(max_b1_err, abs(gv - float(rv)))
        if arm_name == "living": imm_liv = res_pair
    clr_w_rows = b1_a3["living_water_clr_CP"]["curved_interface_living_vs_frozen"]
    clr_o_rows = b1_a4["by_arm"]["living"]["living_oil_clr"]["curved_interface_living_vs_frozen"]
    clr_w_ok = len(clr_w_rows) == 5 and all(float(r["dF_living_kcal"]) < float(r["dF_frozen_bulk_kcal"]) for r in clr_w_rows)
    clr_o_ok = len(clr_o_rows) == 5 and all(float(r["dF_living_kcal"]) < float(r["dF_frozen_bulk_kcal"]) for r in clr_o_rows)
    assert max_b1_err < 1e-11, f"Block 1 mismatch: {max_b1_err}"

    # --- Block 2 independent verification (all 24 species, living & frozen, E(3) + 386 mesh) ---
    mol_specs = {}
    for sp, rec in sorted(b4_sa["species"].items()):
        mol_specs[sp] = (list(rec["symbols"]), np.asarray(rec["xyz_ang"], float), np.asarray(rec["q_esp"], float), float(rec["sp_primary"]["E_Ha"]))
    nma_t = b3_sa["nma"]["trans"]
    mol_specs["NMA"] = (list(nma_t["symbols"]), np.asarray(nma_t["xyz_ang"], float), np.asarray(nma_t["q_esp"], float), float(nma_t["E_Ha"]))
    acp = b2_a5["ac_pyr_ab_initio"]
    mol_specs["Ac_Pyr"] = (list(acp["symbols"]), np.asarray(acp["xyz_ang"], float), np.asarray(acp["q_esp"], float), float(acp["E_Ha_631Gdp"]))

    ang1, ang2, ang3 = 0.73, -1.12, 0.48
    c1, s1 = math.cos(ang1), math.sin(ang1); c2, s2 = math.cos(ang2), math.sin(ang2); c3, s3 = math.cos(ang3), math.sin(ang3)
    R_rot = np.array([[c1, -s1, 0], [s1, c1, 0], [0, 0, 1]]) @ np.array([[c2, 0, s2], [0, 1, 0], [-s2, 0, c2]]) @ np.array([[1, 0, 0], [0, c3, -s3], [0, s3, c3]])
    R_refl = np.diag([-1.0, 1.0, 1.0]) @ R_rot; T_shift = np.array([13.7, -21.4, 8.9], float)

    max_b2_err = 0.0; indep_b2 = {}
    for arm_name in ("living", "frozen"):
        el = {v["symbol"]: v for v in b1_sa["arms"][arm_name]["elements"].values()}
        a3a = b1_a3["by_arm"][arm_name]; a4a = b1_a4["by_arm"][arm_name]
        rho_t = float(b1_a3["rho_tet_A_inv3"]); eos_o = a4a["eos_primary"]
        f_rel = float(a4a["f_rel_covalent_contraction"]); rc_a = float(a4a["R_C_vdW_ang"])
        rw_a = float(a3a["R_w_vdW_ang"]); ew_a = float(a3a["eps_w_tet"]); eo_a = float(eos_o["eps_oil"])
        arm2 = b2["arms"][arm_name]; sp_ind = {}
        max_e3_esp = 0.0; max_e3_qm = 0.0; max_m_n14 = max_m_all = 0.0

        for sp, (elems, xyz, q_esp, ref_evac) in sorted(mol_specs.items()):
            rec = arm2["species"][sp]
            npr = _eval_nonpolar_indep(elems, xyz, el, a3a["tt_pair_force_balance"], a4a["tt_oil_pair_force_balance"], a3a, rho_t, eos_o, f_rel, rc_a)
            assert npr["chi_vdW"] == rec["chi_vdW"]
            assert abs(float(rec["E_vac_Ha"]) - ref_evac) < 1e-8, f"Vacuum HF anchor mismatch on {sp}"
            Pw, Nw, Ww = build_ses_indep(xyz, npr["r_vdw"], rw_a, xyz, 194); opw = build_ief_op_indep(Pw, Nw, Ww, ew_a)
            if arm_name == "living":
                verify_ses_geometric_invariants(Pw, Nw, Ww, xyz, npr["r_vdw"], rw_a, npr["V_vdW_A3"])
            Po, No, Wo = build_union_surface_indep(xyz, npr["r_vdw"] + rc_a, xyz, 194); opo = build_ief_op_indep(Po, No, Wo, eo_a)
            ew_esp = _esp_on_op(Pw, opw["Q_ang"], xyz, q_esp); eo_esp = _esp_on_op(Po, opo["Q_ang"], xyz, q_esp)
            err_wq, wq = _chk_scrf_identities(rec["water_qm"], opw["Q_au"], opw["M"])
            err_oq, oq = _chk_scrf_identities(rec["oil_qm"], opo["Q_au"], opo["M"])
            max_b2_err = max(max_b2_err, err_wq, err_oq)

            dg_w_np = npr["W_cav_water_kcal"] + npr["dG_vdW_water_kcal"]
            dg_o_np = npr["W_cav_oil_kcal"] + npr["dG_vdW_oil_kcal"]
            o2w_scrf = (dg_w_np + wq["G_SCRF"]) - (dg_o_np + oq["G_SCRF"])
            o2w_rig = (dg_w_np + wq["G_rigid"]) - (dg_o_np + oq["G_rigid"])
            o2w_esp = (dg_w_np + ew_esp) - (dg_o_np + eo_esp)
            for gv, rv in [
                (npr["V_vdW_A3"], rec["V_vdW_A3"]), (npr["A_vdW_A2"], rec["A_vdW_A2"]), (npr["H_vdW_A"], rec["H_vdW_A"]),
                (npr["stokes_closure_norm"], rec["stokes_closure_norm"]), (npr["sasa_water_A2"], rec["sasa_water_A2"]),
                (npr["W_cav_water_kcal"], rec["W_cav_water_kcal"]), (npr["dG_vdW_water_kcal"], rec["dG_vdW_water_kcal"]),
                (npr["W_cav_oil_kcal"], rec["W_cav_oil_kcal"]), (npr["dG_vdW_oil_kcal"], rec["dG_vdW_oil_kcal"]),
                (opw["minS"], rec["water_ses_min_eig_S"]), (opw["mu0"], rec["water_ses_mu_min"]), (opw["mu1"], rec["water_ses_mu_max"]),
                (opw["cl"], rec["water_ses_stokes_closure"]), (opo["minS"], rec["oil_min_eig_S"]), (opo["mu0"], rec["oil_mu_min"]),
                (opo["mu1"], rec["oil_mu_max"]), (ew_esp, rec["dG_elec_water_ESP_SES_kcal"]), (eo_esp, rec["dG_elec_oil_ESP_kcal"]),
                (o2w_scrf, rec["dG_oil_to_water_QM_SCRF_kcal"]), (o2w_rig, rec["dG_oil_to_water_QM_rigid_kcal"]), (o2w_esp, rec["dG_oil_to_water_ESP_SES_kcal"]),
            ]:
                max_b2_err = max(max_b2_err, abs(gv - float(rv)))

            # Stage A.3 / A.4 nonpolar anchors across all 22 Stage A species
            if sp in b2_a3["arms"][arm_name]["species"]:
                s3 = b2_a3["arms"][arm_name]["species"][sp]; s4 = b2_a4["arms"][arm_name]["species"][sp]
                max_b2_err = max(
                    max_b2_err,
                    abs(npr["W_cav_water_kcal"] - float(s3["W_cav_RSPT_kcal"])),
                    abs(npr["dG_vdW_water_kcal"] - float(s3["dG_vdW_TT_shell_kcal"])),
                    abs(npr["W_cav_oil_kcal"] - float(s4["W_cav_oil_kcal"])),
                    abs(npr["dG_vdW_oil_kcal"] - float(s4["dG_vdW_oil_kcal"])),
                )

            if arm_name == "living":
                for op_tag, R_op in (("e3_rot", R_rot), ("e3_refl", R_refl)):
                    xt = xyz @ R_op.T + T_shift
                    Pwt, Nwt, Wwt = build_ses_indep(xt, npr["r_vdw"], rw_a, xt, 194); opwt = build_ief_op_indep(Pwt, Nwt, Wwt, ew_a)
                    Pot, Not, Wot = build_union_surface_indep(xt, npr["r_vdw"] + rc_a, xt, 194); opot = build_ief_op_indep(Pot, Not, Wot, eo_a)
                    ewt = _esp_on_op(Pwt, opwt["Q_ang"], xt, q_esp); eot = _esp_on_op(Pot, opot["Q_ang"], xt, q_esp)
                    max_e3_esp = max(max_e3_esp, abs(ew_esp - ewt) / max(1.0, abs(ew_esp)), abs(eo_esp - eot) / max(1.0, abs(eo_esp)))
                    if sp in E3_QM_SPECIES:
                        raw_t = rec["e3_qm_scrf_raw"][op_tag]
                        pvw = np.asarray(raw_t["water_Phi_vac_au"], float); psw = np.asarray(raw_t["water_Phi_sol_au"], float)
                        pvo = np.asarray(raw_t["oil_Phi_vac_au"], float); pso = np.asarray(raw_t["oil_Phi_sol_au"], float)
                        assert len(pvw) == len(psw) == opwt["M"] and len(pvo) == len(pso) == opot["M"]
                        grw_t = 0.5 * float(pvw @ opwt["Q_au"] @ pvw) * HA_TO_KCAL
                        gsw_t = (float(raw_t["water_E_vac_at_Psol_Ha"]) - float(raw_t["E_vac_Ha"])) * HA_TO_KCAL + 0.5 * float(psw @ opwt["Q_au"] @ psw) * HA_TO_KCAL
                        gro_t = 0.5 * float(pvo @ opot["Q_au"] @ pvo) * HA_TO_KCAL
                        gso_t = (float(raw_t["oil_E_vac_at_Psol_Ha"]) - float(raw_t["E_vac_Ha"])) * HA_TO_KCAL + 0.5 * float(pso @ opot["Q_au"] @ pso) * HA_TO_KCAL
                        max_b2_err = max(max_b2_err, abs(grw_t - float(raw_t["water_G_QM_rigid_kcal"])), abs(gsw_t - float(raw_t["water_G_QM_SCRF_kcal"])),
                                         abs(gro_t - float(raw_t["oil_G_QM_rigid_kcal"])), abs(gso_t - float(raw_t["oil_G_QM_SCRF_kcal"])))
                        max_e3_qm = max(
                            max_e3_qm,
                            abs(wq["G_SCRF"] - gsw_t) / max(1.0, abs(wq["G_SCRF"])),
                            abs(oq["G_SCRF"] - gso_t) / max(1.0, abs(oq["G_SCRF"])),
                            abs(wq["G_rigid"] - grw_t) / max(1.0, abs(wq["G_rigid"])),
                            abs(oq["G_rigid"] - gro_t) / max(1.0, abs(oq["G_rigid"])),
                        )
                Pw3, Nw3, Ww3 = build_ses_indep(xyz, npr["r_vdw"], rw_a, xyz, 386); opw3 = build_ief_op_indep(Pw3, Nw3, Ww3, ew_a)
                Po3, No3, Wo3 = build_union_surface_indep(xyz, npr["r_vdw"] + rc_a, xyz, 386); opo3 = build_ief_op_indep(Po3, No3, Wo3, eo_a)
                ew3 = _esp_on_op(Pw3, opw3["Q_ang"], xyz, q_esp); eo3 = _esp_on_op(Po3, opo3["Q_ang"], xyz, q_esp)
                o2w3 = (dg_w_np + ew3) - (dg_o_np + eo3)
                merr = max(abs(ew_esp - ew3), abs(eo_esp - eo3), abs(o2w_esp - o2w3))
                max_b2_err = max(max_b2_err, abs(merr - float(rec["mesh_194_vs_386_max_err_kcal"])))
                max_m_all = max(max_m_all, merr)
                if sp in RW1988_NEUTRAL14_KCAL: max_m_n14 = max(max_m_n14, merr)

            sp_ind[sp] = {
                **npr, "opw": opw, "opo": opo, "wq": wq, "oq": oq,
                "ew_esp": ew_esp, "eo_esp": eo_esp,
                "o2w_scrf": o2w_scrf, "o2w_rig": o2w_rig, "o2w_esp": o2w_esp,
                "vac_conv": bool(rec["vac_scf_converged"]),
                "w_conv": bool(rec["water_qm"]["scf_converged"]), "o_conv": bool(rec["oil_qm"]["scf_converged"]),
            }

        n14_k = list(RW1988_NEUTRAL14_KCAL.keys())
        def _mk_sc(key_f: str, pmode: str = "peptide") -> np.ndarray:
            mv = max(sp_ind[k][key_f] for k in n14_k)
            dp = sp_ind["Ac_Pyr"][key_f] - sp_ind["NMA"][key_f] if pmode == "peptide" else (sp_ind["PRO"][key_f] if pmode == "amine" else sp_ind["Ac_Pyr"][key_f])
            vec = np.zeros(20)
            for idx, aa in enumerate(AA_ORDER_20):
                if aa == "GLY": continue
                vec[idx] = max(0.0, dp if aa == "PRO" else sp_ind[aa][key_f]) / mv
            return vec

        h6 = _mk_sc("o2w_scrf", "peptide"); h6_am = _mk_sc("o2w_scrf", "amine"); h6_ad = _mk_sc("o2w_scrf", "amide")
        h6_rig = _mk_sc("o2w_rig", "peptide"); h6_esp = _mk_sc("o2w_esp", "peptide")
        for idx, aa in enumerate(AA_ORDER_20):
            srec = arm2["species"][aa]
            max_b2_err = max(max_b2_err, abs(h6[idx] - float(srec["h_A6_norm"])), abs(h6_am[idx] - float(srec["h_A6_pro_amine_norm"])),
                             abs(h6_ad[idx] - float(srec["h_A6_pro_amide_norm"])), abs(h6_rig[idx] - float(srec["h_A6_qm_rigid_norm"])),
                             abs(h6_esp[idx] - float(srec["h_A6_esp_ses_norm"])))
        g6 = fmean(sp_ind[a]["o2w_scrf"] / sp_ind[a]["sasa_water_A2"] for a in ALKANES_4)
        max_b2_err = max(max_b2_err, abs(g6 - float(arm2["gamma_oil_to_water_A6_kcal_per_A2"])))
        exp14 = [RW1988_NEUTRAL14_KCAL[k] for k in n14_k]; pred14 = [sp_ind[k]["o2w_scrf"] for k in n14_k]
        sasa14 = [sp_ind[k]["sasa_water_A2"] for k in n14_k]
        sr = spearmanr(pred14, exp14); sr_s = spearmanr(sasa14, exp14)
        res14 = [p - e for p, e in zip(pred14, exp14)]; mae14 = fmean(abs(r) for r in res14); mres14 = fmean(res14)
        max_b2_err = max(max_b2_err, abs(float(sr.statistic) - float(arm2["rw1988_neutral14_benchmark"]["spearman_rho"])), abs(mae14 - float(arm2["rw1988_neutral14_benchmark"]["mae_kcal"])))
        # Also verify nested RW1988 ablations (ESP_SES, QM_rigid_SES)
        for ab_key, f_key in (("stageA6_ESP_SES", "o2w_esp"), ("stageA6_QM_rigid_SES", "o2w_rig")):
            p_ab = [sp_ind[k][f_key] for k in n14_k]
            sr_ab = spearmanr(p_ab, exp14); mae_ab = fmean(abs(p - e) for p, e in zip(p_ab, exp14))
            ab_rec = arm2["rw1988_neutral14_benchmark"]["nested_ablations"][ab_key]
            max_b2_err = max(max_b2_err, abs(float(sr_ab.statistic) - float(ab_rec["spearman_rho"])), abs(mae_ab - float(ab_rec["mae_kcal"])))
        ion_vals = [sp_ind[k]["o2w_scrf"] for k in IONIC_4]; h_pro_a4 = float(b2_a4["arms"][arm_name]["species"]["PRO"]["h_A4_norm"])
        indep_b2[arm_name] = {
            "sp": sp_ind, "h6": h6, "h6_am": h6_am, "h6_ad": h6_ad, "h6_rig": h6_rig, "h6_esp": h6_esp, "gamma": g6,
            "max_e3_esp": max_e3_esp, "max_e3_qm": max_e3_qm, "max_m_n14": max_m_n14, "max_m_all": max_m_all,
            "rw_rho": float(sr.statistic), "rw_p": float(sr.pvalue), "rw_mae": mae14, "rw_mres": mres14,
            "beats_sasa": float(sr.statistic) > abs(float(sr_s.statistic)),
            "h8_pos": all(sp_ind[k]["o2w_scrf"] > 0.0 and h6[AA_TO_CODE[k]] > 0.0 for k in HYDROPHOBIC8_RW),
            "p5_neg": all(sp_ind[k]["o2w_scrf"] < 0.0 and h6[AA_TO_CODE[k]] == 0.0 for k in HYDROPHILIC5_RW),
            "ions_ok": max(ion_vals) < -20.0 and max(ion_vals) < min(pred14) and all(h6[AA_TO_CODE[k]] == 0.0 for k in IONIC_4),
            "pro_ok": bool(h6[AA_TO_CODE["PRO"]] < h_pro_a4 and h6[AA_TO_CODE["PRO"]] < h6_am[AA_TO_CODE["PRO"]]),
        }
    assert max_b2_err < 1e-11, f"Block 2 mismatch: {max_b2_err}"

    # --- Block 3A independent verification (all-atom + single-sphere) ---
    inputs = json.loads(gzip.decompress((REPO_ROOT / "docs/audits/hydration-shell/inputs.json.gz").read_bytes()))
    labels = json.loads(gzip.decompress((REPO_ROOT / "docs/audits/hydration-shell/labels.json.gz").read_bytes()))
    grd = json.loads(gzip.decompress((REPO_ROOT / "docs/audits/hydration-shell/graded.json.gz").read_bytes()))
    ntraj = json.loads(gzip.decompress((REPO_ROOT / "docs/audits/hydration-shell/native_trajectories.json.gz").read_bytes()))
    seq_by_pid = {}
    for it, lab in zip(inputs["items"], labels["cases"]):
        seq_by_pid.setdefault(lab["target"].lower(), it["sequence"])

    max_b3_err = 0.0
    b_rows = b3["raw"]["breathing_rows"]
    exp_br_meta = [("1vii", "native", -1), ("1crn", "native", -1), ("1pgb", "native", -1)] + [
        (lab["target"], "compact" if lab["stratum"] == "compact" else "extended", idx)
        for idx, lab in enumerate(labels["cases"]) if lab["band"] == "near"
    ]
    assert len(b_rows) == len(exp_br_meta) == 75

    sc_rad_map = {}
    aa_ind: Dict[str, Any] = {}
    sp_ind_3a: Dict[str, Any] = {}
    for ak in ("living", "frozen"):
        atom_arm = b1_sa["arms"][ak]
        scr = np.array([((3.0 * float(b4_sa["species"][aa][f"sasa_{ak}"]["vdw_volume_A3"])) / (4.0 * math.pi)) ** (1.0 / 3.0) for aa in AA_ORDER_20])
        sc_rad_map[ak] = scr
        rots_ak = b3["raw"][f"allatom_rotamers_{ak}"]

        tasks = []
        for pid in ("1vii", "1crn", "1pgb"):
            tasks.append((f"nat:{pid}", np.array(seq_by_pid[pid], np.int32), np.asarray(ntraj[pid]["neutral"]["bb"], float), atom_arm, rots_ak["native_rotamers"][pid], None))
        for idx, it in enumerate(inputs["items"]):
            tasks.append((f"dec:{idx}", np.array(it["sequence"], np.int32), np.asarray(it["bb"], float), atom_arm, rots_ak["decoy_rotamers"][idx], None))
        for bi, (br, (e_pid, e_grp, e_idx)) in enumerate(zip(b_rows, exp_br_meta)):
            aa_r = np.array(seq_by_pid[e_pid] if e_idx == -1 else inputs["items"][e_idx]["sequence"], np.int32)
            r0 = rots_ak["breathing_rotamers"][bi]
            tasks.append((f"br0:{bi}", aa_r, np.asarray(br["bb0"], float), atom_arm, r0, None))
            tasks.append((f"bro:{bi}", aa_r, np.asarray(br["bb_o"], float), atom_arm, r0, r0))
            tasks.append((f"brc:{bi}", aa_r, np.asarray(br["bb_c"], float), atom_arm, r0, r0))

        amap = {}
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            for tag, area in ex.map(_chk_pack_area_worker, tasks):
                amap[tag] = area

        an_aa = {pid: amap[f"nat:{pid}"] for pid in ("1vii", "1crn", "1pgb")}
        ad_aa = [amap[f"dec:{idx}"] for idx in range(len(inputs["items"]))]
        ab_aa = [(amap[f"br0:{bi}"], amap[f"bro:{bi}"], amap[f"brc:{bi}"]) for bi in range(75)]
        for pid in ("1vii", "1crn", "1pgb"):
            max_b3_err = max(max_b3_err, float(np.max(np.abs(an_aa[pid] - np.asarray(b3["raw"][f"allatom_native_area_by_aa_{ak}"][pid], float)))))
        for idx in range(len(inputs["items"])):
            max_b3_err = max(max_b3_err, float(np.max(np.abs(ad_aa[idx] - np.asarray(b3["raw"][f"allatom_decoy_area_by_aa_{ak}"][idx], float)))))
        for bi, br in enumerate(b_rows):
            for k_a, arr_i in ((f"allatom_area0_{ak}", ab_aa[bi][0]), (f"allatom_area_o_{ak}", ab_aa[bi][1]), (f"allatom_area_c_{ak}", ab_aa[bi][2])):
                max_b3_err = max(max_b3_err, float(np.max(np.abs(arr_i - np.asarray(br[k_a], float)))))
        aa_ind[ak] = (an_aa, ad_aa, ab_aa)

        if ak == "living":
            sn_sp = {pid: protein_sphere_sasa_indep(np.array(seq_by_pid[pid], np.int32), np.asarray(ntraj[pid]["neutral"]["bb"], float), atom_arm, scr) for pid in ("1vii", "1crn", "1pgb")}
            sd_sp = [protein_sphere_sasa_indep(np.array(it["sequence"], np.int32), np.asarray(it["bb"], float), atom_arm, scr) for it in inputs["items"]]
            sb_sp = []
            for bi, (br, (e_pid, e_grp, e_idx)) in enumerate(zip(b_rows, exp_br_meta)):
                aa_r = np.array(seq_by_pid[e_pid] if e_idx == -1 else inputs["items"][e_idx]["sequence"], np.int32)
                s0 = protein_sphere_sasa_indep(aa_r, np.asarray(br["bb0"], float), atom_arm, scr)
                so = protein_sphere_sasa_indep(aa_r, np.asarray(br["bb_o"], float), atom_arm, scr)
                sc_v = protein_sphere_sasa_indep(aa_r, np.asarray(br["bb_c"], float), atom_arm, scr)
                sb_sp.append((s0, so, sc_v))
                max_b3_err = max(max_b3_err, float(np.max(np.abs(s0 - np.asarray(br["sphere_area0_living"], float)))),
                                 float(np.max(np.abs(so - np.asarray(br["sphere_area_o_living"], float)))),
                                 float(np.max(np.abs(sc_v - np.asarray(br["sphere_area_c_living"], float)))))
            sp_ind_3a["living"] = (sn_sp, sd_sp, sb_sp)

    br_meta_ind = []
    for br, (e_pid, e_grp, e_idx) in zip(b_rows, exp_br_meta):
        assert br["pid"] == e_pid and br["grp"] == e_grp and br["idx"] == e_idx
        eb = np.asarray(br["e_base"], float); eo = np.asarray(br["e_open"], float); ec = np.asarray(br["e_close"], float)
        wo_b, wc_b, dbo, dbc = float(eo[0] - eb[0]), float(ec[0] - eb[0]), float(eo[5] - eb[5]), float(ec[5] - eb[5])
        assert (eo[8] - eb[8]) > 0.0 and (ec[8] - eb[8]) < 0.0
        max_b3_err = max(max_b3_err, abs(wo_b - float(br["wo_base"])), abs(wc_b - float(br["wc_base"])), abs(dbo - float(br["d_bur_o"])), abs(dbc - float(br["d_bur_c"])))
        br_meta_ind.append({"grp": e_grp, "wo_base": wo_b, "wc_base": wc_b, "d_bur_o": dbo, "d_bur_c": dbc})

    dec_base = [float(grd["cases"][i]["neutral"]["score_common"]) for i in range(len(inputs["items"]))]
    dec_bur = [float(grd["cases"][i]["neutral"]["burial"]) for i in range(len(inputs["items"]))]
    nat_base = {p: float(ntraj[p]["neutral"]["score_common"]) for p in ("1vii", "1crn", "1pgb")}
    nat_bur = {p: float(ntraj[p]["initial"]["terms"]["burial"]) for p in ("1vii", "1crn", "1pgb")}
    indep_arms = {}

    def chk_arm(name: str, gam: float, sub: bool, mode: str, hv: np.ndarray, ak: str = "living"):
        nonlocal max_b3_err
        hp = np.maximum(0.0, hv); sf = 1.0 if sub else 0.0
        if mode == "baseline":
            sn = {p: 0.0 for p in ("1vii", "1crn", "1pgb")}; sd = [0.0] * len(inputs["items"]); sb = [(0.0, 0.0, 0.0)] * 75
        else:
            an_m, ad_m, ab_m = aa_ind[ak] if mode == "all_atom" else sp_ind_3a[ak]
            sn = {p: float(np.dot(hp, an_m[p])) for p in ("1vii", "1crn", "1pgb")}
            sd = [float(np.dot(hp, a)) for a in ad_m]
            sb = [(float(np.dot(hp, a0)), float(np.dot(hp, ao)), float(np.dot(hp, ac_v))) for a0, ao, ac_v in ab_m]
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
            pl_g = [(bm["wo_base"] - sf * bm["d_bur_o"] + gam * (so - s0)) - (bm["wc_base"] - sf * bm["d_bur_c"] + gam * (sc_v - s0))
                    for bm, (s0, so, sc_v) in zip(br_meta_ind, sb) if bm["grp"] == grp]
            prs[grp] = fmean(pl_g)
        rec = b3["arms"][name]
        assert rec["static_recognition"]["wins_total"] == wc + we and rec["static_recognition"]["decoys_below_native"] == bel
        max_b3_err = max(max_b3_err, abs(fmean(gaps) - float(rec["static_recognition"]["mean_gap"])),
                         *(abs(prs[g] - float(rec["breathing_tug_of_war"][g]["mean_P_R"])) for g in ("native", "compact", "extended")))
        indep_arms[name] = {"wins": wc + we, "below": bel, "ext_pr": prs["extended"], "cmp_pr": prs["compact"]}

    h6_l, h6_f = indep_b2["living"]["h6"], indep_b2["frozen"]["h6"]
    h6_rig, h6_esp = indep_b2["living"]["h6_rig"], indep_b2["living"]["h6_esp"]
    h6_am, h6_ad = indep_b2["living"]["h6_am"], indep_b2["living"]["h6_ad"]
    h5_l = np.array([float(b2_a5["arms"]["living"]["species"][aa]["h_A5_norm"]) for aa in AA_ORDER_20])
    h4_l = np.array([float(b2_a4["arms"]["living"]["species"][aa]["h_A4_norm"]) for aa in AA_ORDER_20])
    h3_l = np.array([float(b2_a3["arms"]["living"]["species"][aa]["h_A3_norm"]) for aa in AA_ORDER_20])
    h2_l = np.array([float(b2_a2["arms"]["living"]["species"][aa]["h_shell_norm"]) for aa in AA_ORDER_20])
    h1_l = np.array([float(b4_sa["hydration_scale"]["living"]["by_aa"][aa]["h_chem_norm"]) for aa in AA_ORDER_20])
    g6_l, g6_f = indep_b2["living"]["gamma"], indep_b2["frozen"]["gamma"]
    g5_l = float(b2_a5["arms"]["living"]["gamma_oil_to_water_A5_kcal_per_A2"])
    g3_l = float(b2_a3["arms"]["living"]["gamma_eff_A3_kcal_per_A2"])
    g1_l = float(b4_sa["hydration_scale"]["living"]["gamma_chem_kcal_per_A2"])

    for args in [
        ("baseline", 0.0, False, "baseline", np.zeros(20), "living"),
        ("replace_allatom_living", g6_l, True, "all_atom", h6_l, "living"),
        ("replace_allatom_frozen", g6_f, True, "all_atom", h6_f, "frozen"),
        ("h_A6_allatom_at_gamma_eff_A3", g3_l, True, "all_atom", h6_l, "living"),
        ("h_A6_sphere_at_gamma_A6", g6_l, True, "single_sphere", h6_l, "living"),
        ("h_A6_sphere_at_gamma_eff_A3", g3_l, True, "single_sphere", h6_l, "living"),
        ("h_A6_qm_rigid_allatom_at_gamma_A6", g6_l, True, "all_atom", h6_rig, "living"),
        ("h_A6_esp_ses_allatom_at_gamma_A6", g6_l, True, "all_atom", h6_esp, "living"),
        ("h_A6_pro_amine_allatom_at_gamma_A6", g6_l, True, "all_atom", h6_am, "living"),
        ("h_A6_pro_amide_allatom_at_gamma_A6", g6_l, True, "all_atom", h6_ad, "living"),
        ("h_A5_allatom_at_gamma_A5", g5_l, True, "all_atom", h5_l, "living"),
        ("h_A5_allatom_at_gamma_eff_A3", g3_l, True, "all_atom", h5_l, "living"),
        ("h_A4_allatom_at_gamma_A5", g5_l, True, "all_atom", h4_l, "living"),
        ("stageA3_h_at_gamma_eff_A3", g3_l, True, "single_sphere", h3_l, "living"),
        ("stageA2_h_at_gamma_eff_A3", g3_l, True, "single_sphere", h2_l, "living"),
        ("stageA_unbalanced_reference", g1_l, True, "single_sphere", h1_l, "living"),
    ]:
        chk_arm(*args)

    # Exact Stage A / A.2 / A.3 single-sphere regression anchors (< 1e-11)
    assert indep_arms["stageA_unbalanced_reference"]["wins"] == 60 and abs(indep_arms["stageA_unbalanced_reference"]["ext_pr"] - 5.028481118672967) < 1e-11
    assert indep_arms["stageA2_h_at_gamma_eff_A3"]["wins"] == 58 and abs(indep_arms["stageA2_h_at_gamma_eff_A3"]["ext_pr"] - (-0.5880996983577564)) < 1e-11
    assert indep_arms["stageA3_h_at_gamma_eff_A3"]["wins"] == 54 and abs(indep_arms["stageA3_h_at_gamma_eff_A3"]["ext_pr"] - (-1.4854929960553347)) < 1e-11

    non_gly = [i for i, aa in enumerate(AA_ORDER_20) if aa != "GLY"]
    indep_shuf = {}
    for sk, gv, tw in [("shuffled_h_null_allatom_at_gamma_A6", g6_l, indep_arms["replace_allatom_living"]["wins"]),
                       ("shuffled_h_null_allatom_at_gamma_eff_A3", g3_l, indep_arms["h_A6_allatom_at_gamma_eff_A3"]["wins"])]:
        sh = b3["arms"][sk]; assert sh["n_perms"] == 200; tot = nge = 0; ext_prs, cmp_prs = [], []
        for row, sd in zip(sh["perms"], SHUFFLE_SEEDS):
            rng = np.random.default_rng(sd); perm = rng.permutation(non_gly); hs = h6_l.copy()
            for dst, src_i in zip(non_gly, perm): hs[dst] = h6_l[src_i]
            max_b3_err = max(max_b3_err, float(np.max(np.abs(hs - np.asarray(row["h_perm"], float)))))
            hp_s = np.maximum(0.0, hs)
            sd_v = [float(np.dot(hp_s, a)) for a in aa_ind["living"][1]]
            ws = sum(1 for pl in grd["pairs"].values() for i_n, j_f in pl if (dec_base[i_n] - dec_bur[i_n] + gv * sd_v[i_n]) < (dec_base[j_f] - dec_bur[j_f] + gv * sd_v[j_f]))
            assert ws == row["wins_total"]; tot += ws
            if ws >= tw: nge += 1
            sb_s = [(float(np.dot(hp_s, a0)), float(np.dot(hp_s, ao)), float(np.dot(hp_s, ac_v))) for a0, ao, ac_v in aa_ind["living"][2]]
            epr = fmean((bm["wo_base"] - bm["d_bur_o"] + gv * (so - s0)) - (bm["wc_base"] - bm["d_bur_c"] + gv * (sc_v - s0)) for bm, (s0, so, sc_v) in zip(br_meta_ind, sb_s) if bm["grp"] == "extended")
            cpr = fmean((bm["wo_base"] - bm["d_bur_o"] + gv * (so - s0)) - (bm["wc_base"] - bm["d_bur_c"] + gv * (sc_v - s0)) for bm, (s0, so, sc_v) in zip(br_meta_ind, sb_s) if bm["grp"] == "compact")
            max_b3_err = max(max_b3_err, abs(epr - float(row["ext_mean_P_R"])), abs(cpr - float(row["cmp_mean_P_R"])))
            ext_prs.append(epr); cmp_prs.append(cpr)
        assert tot == sh["sum_wins"]
        indep_shuf[sk] = {"beats_int": bool(200 * tw > tot), "p": (1 + nge) / 201.0}
        max_b3_err = max(max_b3_err, abs((1 + nge) / 201.0 - float(sh["empirical_perm_p_one_sided"])),
                         abs(fmean(ext_prs) - float(sh["mean_ext_P_R"])), abs(fmean(cmp_prs) - float(sh["mean_cmp_P_R"])))

    # --- Block 3B independent verification across ALL 23 PDBs (1,610 non-GLY, 3 modes x 10 scales x 200 shuffles) ---
    scales_3b = {
        "h_A6_living": h6_l, "h_A6_qm_rigid": h6_rig, "h_A6_esp_ses": h6_esp,
        "h_A6_pro_amine": h6_am, "h_A6_pro_amide": h6_ad, "h_A5_living": h5_l,
        "h_A4_living": h4_l, "h_A3_living": h3_l, "h_A2_living": h2_l, "h_A_living": h1_l,
    }
    atom_liv = b1_sa["arms"]["living"]; sc_r_l = sc_rad_map["living"]

    def chk_panel(panel_key: str, pdb_dir: Path, pids: Tuple[str, ...], exp_n: int):
        nonlocal max_b3_err
        prec = b3[panel_key]
        tasks = [(pid, pdb_dir / f"pdb_0000{pid}.pdb.gz", atom_liv, sc_r_l, prec["by_pdb"][pid]["rebuilt_rotamers"]) for pid in pids]
        p_res = {}
        with ProcessPoolExecutor(max_workers=min(max_workers, len(tasks))) as ex:
            for pid, ch0, rcr, rrb, spb in ex.map(_chk_pdb_worker, tasks):
                p_res[pid] = (ch0, rcr, rrb, spb)
        pc, pcr, scr_l, prb, srb_l, psp, ssp_l = [], [], [], [], [], [], []
        by_p = {}
        for pid in pids:
            _, rcr, rrb, spb = p_res[pid]; rrec = prec["by_pdb"][pid]["residues"]
            assert len(rcr) == len(rrb) == len(spb) == len(rrec)
            by_p[pid] = []
            for (ri, ci, afc, asc, bc), (ri2, ci2, afr, asr, br), bs, rr in zip(rcr, rrb, spb, rrec):
                assert ri == ri2 == rr["res_index"] and ci == ci2 == rr["code"]
                assert -1e-12 <= bc <= 1.0 + 1e-12 and -1e-12 <= br <= 1.0 + 1e-12 and -1e-12 <= bs <= 1.0 + 1e-12
                max_b3_err = max(max_b3_err, abs(bc - float(rr["burial_crystal"])), abs(br - float(rr["burial_rebuilt"])),
                                 abs(bs - float(rr["burial_sphere"])), abs(asc - float(rr["sasa_self_crystal_A2"])), abs(asr - float(rr["sasa_self_rebuilt_A2"])))
                pc.append(ci); pcr.append(bc); scr_l.append(asc); prb.append(br); srb_l.append(asr); psp.append(bs); ssp_l.append(float(sc_r_l[ci]))
                by_p[pid].append((ci, bc, asc, br, asr, bs, float(sc_r_l[ci])))
        assert len(pc) == exp_n == prec["n_pooled_non_gly"]
        ca = np.asarray(pc); bcr_a, scr_a = np.asarray(pcr), np.asarray(scr_l)
        brb_a, srb_a = np.asarray(prb), np.asarray(srb_l); bsp_a, ssp_a = np.asarray(psp), np.asarray(ssp_l)

        r_rb_cr, _ = _safe_spearman(brb_a, bcr_a); r_sp_cr, _ = _safe_spearman(bsp_a, bcr_a)
        mae_rb_cr = float(np.mean(np.abs(brb_a - bcr_a))); mae_sp_cr = float(np.mean(np.abs(bsp_a - bcr_a)))
        max_b3_err = max(max_b3_err, _check_opt(r_rb_cr, prec["burial_fidelity"]["rebuilt_vs_crystal_spearman_rho"]),
                         _check_opt(r_sp_cr, prec["burial_fidelity"]["sphere_vs_crystal_spearman_rho"]),
                         abs(mae_rb_cr - float(prec["burial_fidelity"]["rebuilt_vs_crystal_mae"])),
                         abs(mae_sp_cr - float(prec["burial_fidelity"]["sphere_vs_crystal_mae"])))
        for pid in pids:
            bc_p = np.array([x[1] for x in by_p[pid]]); br_p = np.array([x[3] for x in by_p[pid]]); bs_p = np.array([x[5] for x in by_p[pid]])
            rr_p, _ = _safe_spearman(br_p, bc_p); rs_p, _ = _safe_spearman(bs_p, bc_p)
            max_b3_err = max(max_b3_err, _check_opt(rr_p, prec["burial_fidelity"]["rebuilt_vs_crystal_by_pdb"][pid]["spearman_rho"]),
                             _check_opt(rs_p, prec["burial_fidelity"]["sphere_vs_crystal_by_pdb"][pid]["spearman_rho"]))

        out_m = {"fid_rb": r_rb_cr, "fid_sp": r_sp_cr}
        for mk, ba, sza, bi, si in [("crystal_all_atom", bcr_a, scr_a, 1, 2), ("rebuilt_all_atom", brb_a, srb_a, 3, 4), ("single_sphere", bsp_a, ssp_a, 5, 6)]:
            mrec = prec[mk]; out_s = {}
            for sn, hv in scales_3b.items():
                rp, _ = _safe_spearman(hv[ca], ba); pt = _partial_spearman(hv[ca], ba, sza); srec = mrec["scales"][sn]
                max_b3_err = max(max_b3_err, _check_opt(rp, srec["pooled_spearman_rho"]), _check_opt(pt, srec["pooled_partial_spearman_ctrl_size"]))
                pb = {}
                for pid in pids:
                    bv = np.array([x[bi] for x in by_p[pid]]); sv = np.array([x[si] for x in by_p[pid]]); hvp = np.array([hv[x[0]] for x in by_p[pid]])
                    r1, _ = _safe_spearman(hvp, bv); pt1 = _partial_spearman(hvp, bv, sv)
                    max_b3_err = max(max_b3_err, _check_opt(r1, srec["by_pdb"][pid]["spearman_rho"]), _check_opt(pt1, srec["by_pdb"][pid]["partial_spearman_ctrl_size"]))
                    pb[pid] = r1
                rv0 = 0.0 if rp is None else float(rp); nge = 0
                for sd, r_rec in zip(SHUFFLE_SEEDS, srec["shuffled_h_null"]["rhos"]):
                    rng = np.random.default_rng(sd); perm = rng.permutation(non_gly); hs = hv.copy()
                    for dst, src_i in zip(non_gly, perm): hs[dst] = hv[src_i]
                    rs, _ = _safe_spearman(hs[ca], ba); rv = 0.0 if rs is None else rs
                    max_b3_err = max(max_b3_err, abs(rv - float(r_rec)))
                    if rv >= rv0: nge += 1
                pu = (1 + nge) / 201.0
                max_b3_err = max(max_b3_err, abs(pu - float(srec["shuffled_h_null"]["empirical_perm_p_one_sided"])))
                out_s[sn] = {"rho": rp, "partial": pt, "by_pdb": pb, "perm_p": pu}
            max_b3_err = max(max_b3_err, abs(out_s["h_A6_living"]["perm_p"] - float(mrec["shuffled_h_null"]["empirical_perm_p_one_sided"])))
            out_m[mk] = {"scales": out_s, "perm_p": out_s["h_A6_living"]["perm_p"]}
        return out_m

    p3_i = chk_panel("panel_3pdb", REPO_ROOT / "experiments/lattice_physics/data/pdb_rung30_v1", PANEL_3_PIDS, 54)
    p10_r = chk_panel("panel_10pdb_a5", REPO_ROOT / "experiments/lattice_physics/data/pdb_stageA5_globular_v1", PANEL_10_A5_PIDS, 698)
    p10_b = chk_panel("panel_10pdb_blind_a6", REPO_ROOT / "experiments/lattice_physics/data/pdb_stageA6_blind10_v1", PANEL_10_A6_PIDS, 858)

    # Exact Stage A.4 / Stage A.5 regression anchors (< 1e-11)
    assert abs(float(p3_i["single_sphere"]["scales"]["h_A4_living"]["rho"]) - 0.3330707821464916) < 1e-11
    assert abs(float(p3_i["single_sphere"]["scales"]["h_A4_living"]["by_pdb"]["1le1"]) - (-0.17928429140015906)) < 1e-11
    assert abs(float(p10_r["crystal_all_atom"]["scales"]["h_A5_living"]["rho"]) - 0.5252145944727029) < 1e-11
    assert max_b3_err < 1e-11, f"Block 3 mismatch: {max_b3_err}"

    # --- Independent Gate F1-F4 evaluation strictly from checker-computed quantities ---
    g_f1 = bool(
        all(sb_ind[t]["b_err"] < 0.02 and sb_ind[t]["o_err"] < 0.02 and sb_ind[t]["k_err"] < 0.02
            and sb_ind[t]["minS"] > 0.01 and sb_ind[t]["mu0"] >= -0.55 and sb_ind[t]["mu1"] <= 0.55 for t in ("oil", "water"))
        and imm_liv["H2O"]["o2w"] < -2.0 and imm_liv["C6H12"]["o2w"] > 3.0
        and imm_liv["H2O"]["wq"]["G_SCRF"] <= imm_liv["H2O"]["wq"]["G_rigid"] <= 0.0
        and imm_liv["H2O"]["wq"]["G_SCRF"] <= imm_liv["H2O"]["oq"]["G_SCRF"] <= 0.0
        and imm_liv["C6H12"]["wq"]["G_SCRF"] <= 0.0 and imm_liv["C6H12"]["oq"]["G_SCRF"] <= 0.0
        and clr_w_ok and clr_o_ok
    )
    l2 = indep_b2["living"]
    g_f2 = bool(
        len(l2["sp"]) == 24
        and all(
            s["opw"]["minS"] > 0.01 and s["opo"]["minS"] > 1e-4
            and -0.55 <= s["opw"]["mu0"] and s["opw"]["mu1"] <= 0.55
            and -0.55 <= s["opo"]["mu0"] and s["opo"]["mu1"] <= 0.55
            and s["opw"]["cl"] < 0.05
            and s["vac_conv"] and s["w_conv"] and s["o_conv"]
            and s["wq"]["dE_dist"] >= -1e-7 and s["oq"]["dE_dist"] >= -1e-7
            and s["wq"]["G_SCRF"] <= s["wq"]["G_rigid"] + 1e-7 and s["wq"]["G_rigid"] <= 1e-7
            and s["oq"]["G_SCRF"] <= s["oq"]["G_rigid"] + 1e-7 and s["oq"]["G_rigid"] <= 1e-7
            and s["wq"]["G_SCRF"] <= s["oq"]["G_SCRF"] + 1e-7
            and s["ew_esp"] <= s["eo_esp"] + 1e-7 and s["eo_esp"] <= 1e-7
            and s["chi_vdW"] == 1 and s["stokes_closure_norm"] < 1e-12
            and s["W_cav_water_kcal"] > 0.0 and s["W_cav_oil_kcal"] > 0.0
            and s["dG_vdW_water_kcal"] < 0.0 and s["dG_vdW_oil_kcal"] < 0.0
            for s in l2["sp"].values()
        )
        and l2["max_e3_esp"] < 1e-11 and l2["max_e3_qm"] < 1e-8
        and l2["max_m_n14"] < 0.25 and l2["max_m_all"] < 0.60
        and 0.0 < l2["gamma"] < gamma_cp
    )
    g_f3 = bool(
        l2["rw_rho"] >= 0.88 and l2["rw_p"] < 1e-3 and l2["beats_sasa"]
        and l2["rw_mae"] < 2.0 and abs(l2["rw_mres"]) < 1.5
        and l2["h8_pos"] and l2["p5_neg"] and l2["ions_ok"] and l2["pro_ok"]
    )
    b3_base, b3_prim, b3_resc = indep_arms["baseline"], indep_arms["replace_allatom_living"], indep_arms["h_A6_allatom_at_gamma_eff_A3"]
    g_f4a = bool(
        b3_prim["wins"] >= 58 and all(v == 0 for v in b3_prim["below"].values()) and indep_shuf["shuffled_h_null_allatom_at_gamma_A6"]["beats_int"]
        and b3_resc["wins"] >= 58 and all(v == 0 for v in b3_resc["below"].values()) and indep_shuf["shuffled_h_null_allatom_at_gamma_eff_A3"]["beats_int"]
        and (b3_resc["ext_pr"] - b3_base["ext_pr"]) > 0.5 and b3_resc["ext_pr"] > b3_resc["cmp_pr"]
    )
    rcr, rsp = p10_r["crystal_all_atom"]["scales"]["h_A6_living"], p10_r["single_sphere"]["scales"]["h_A6_living"]
    g_f4b = bool(
        p10_r["fid_rb"] is not None and p10_r["fid_sp"] is not None and p10_r["fid_rb"] >= 0.85 and p10_r["fid_rb"] > p10_r["fid_sp"]
        and rcr["rho"] is not None and rcr["partial"] is not None and rsp["rho"] is not None
        and rcr["rho"] >= 0.45 and p10_r["crystal_all_atom"]["perm_p"] <= 0.01 and rcr["partial"] >= 0.35
        and rcr["rho"] > rsp["rho"] and all(rcr["by_pdb"][pid] is not None and rcr["by_pdb"][pid] > 0.20 for pid in PANEL_10_A5_PIDS)
    )
    bcr = p10_b["crystal_all_atom"]["scales"]["h_A6_living"]
    brb = p10_b["rebuilt_all_atom"]["scales"]["h_A6_living"]
    bsp = p10_b["single_sphere"]["scales"]["h_A6_living"]
    ba3 = p10_b["crystal_all_atom"]["scales"]["h_A3_living"]
    g_f4c = bool(
        bcr["rho"] is not None and bcr["partial"] is not None and brb["rho"] is not None and bsp["rho"] is not None and ba3["rho"] is not None
        and p10_b["fid_rb"] is not None and p10_b["fid_rb"] >= 0.85
        and bcr["rho"] >= 0.45 and p10_b["crystal_all_atom"]["perm_p"] <= 0.01 and bcr["partial"] >= 0.35
        and bcr["rho"] > bsp["rho"] and bcr["rho"] > ba3["rho"] and brb["rho"] > bsp["rho"]
        and all(bcr["by_pdb"][pid] is not None and bcr["by_pdb"][pid] > 0.20 for pid in PANEL_10_A6_PIDS)
    )
    re_gates = {
        "gate_F1_ses_spheres_qm_immiscibility_clr": g_f1,
        "gate_F2_smooth_ses_variational_scrf_e3_mesh": g_f2,
        "gate_F3_rw1988_repeat_and_proline_context": g_f3,
        "gate_F4a_allatom_phase5_recognition_breathing": g_f4a,
        "gate_F4b_rebuilt_validator_and_repeat_10pdb": g_f4b,
        "gate_F4c_strictly_blind_monomeric_10pdb": g_f4c,
        "gate_F4_protein_allatom_and_blind_transfer": bool(g_f4a and g_f4b and g_f4c),
    }
    for gk, gv in re_gates.items():
        assert summ["gates"][gk] == gv, f"Gate parity mismatch on {gk}: summary={summ['gates'][gk]} vs indep={gv}"

    return {
        "ok": True, "git_head": src["git"]["head"], "git_branch": src["git"]["branch"], "git_dirty": git_dirty,
        "bundle_sha256": re_bundle, "n_files_verified": len(files),
        "n_upstream_pins_verified": len(UPSTREAM_PINS), "n_manifest_files_verified": len(src["manifest"]),
        "n_named_arms_verified": len(indep_arms),
        "n_pdb_structures_verified": len(PANEL_3_PIDS) + len(PANEL_10_A5_PIDS) + len(PANEL_10_A6_PIDS),
        "n_non_gly_residues_verified": 54 + 698 + 858,
        "n_shuffled_perms_regenerated": 200,
        "max_b1_err": max_b1_err, "max_b2_err": max_b2_err, "max_b3_err": max_b3_err,
        "gates": {k: v for k, v in summ["gates"].items() if k.startswith("gate_")},
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Standalone independent verifier for Rung 31 Stage A.6")
    ap.add_argument("out_dir", nargs="?", type=Path, default=REPO_ROOT / "docs/audits/smooth-dielectric-allatom-bridge")
    ap.add_argument("--allow-dirty", action="store_true")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 4))
    args = ap.parse_args()
    res = verify_dir(args.out_dir, allow_dirty=args.allow_dirty, max_workers=args.workers)
    print("CHECK PASS:", json.dumps(res, sort_keys=True))


if __name__ == "__main__":
    main()

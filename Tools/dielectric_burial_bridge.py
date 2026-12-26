"""Rung 31 Stage A.5 (v1.1.1) — Zero-Parameter Symmetrized IEF-PCM Dielectric,
Peptide-Context Proline & All-Atom Core Burial Bridge.

Addresses both honest gate failures from Stage A.4 with ZERO fitted parameters,
ZERO neural networks, ZERO new empirical lookup tables, and Lean 4 formal proofs:
  - Block 1: Exact symmetrized Gaussian-boundary IEF-PCM solver (exact spherical-cap
    c_self = sqrt(4*pi), exact Neumann-Poincare spectral operator recovering Born l=0,
    Onsager l=1, and Kirkwood multipoles with unconditional G_elec <= 0), verified on
    analytical spheres at eps_oil and eps_w, pure 2-solvent immiscibility (H2O, C6H12),
    and living vs. frozen-bulk curved CliffordCLR across both water and oil.
  - Block 2: Ab initio HF/6-31G opt -> HF/6-31G(d,p) SP + ChElPG-Fibonacci ESP for
    N-acetylpyrrolidine (Ac-Pyr, matching Stage A Block 4's exact amino-acid level) via
    locked Stage A LP096 C99 engine paired with sealed trans-NMA; exact Minkowski/RSPT +
    TT-vdW + symmetrized IEF-PCM solvation across all 24 molecules (22 Stage A species +
    NMA + Ac-Pyr) in both water and oil (living & frozen arms, full E(3) check + 386-pt
    mesh refinement), peptide-context proline transfer dG(Ac-Pyr) - dG(NMA) plus
    amine/amide ablations, and repeat RW1988 + 4-ion checks.
  - Block 3A: Read-only repeat transfer on locked Phase 5 panel (1VII, 1CRN, 1PGB)
    across 14 named arms + 200-seed shuffled nulls at gamma_A5 and gamma_eff^A3.
  - Block 3B: Exact analytical all-atom self-referenced side-chain burial b_allatom in
    [0, 1] paired against single-sphere CB burial b_sphere on BOTH:
      (1) Hydration-disjoint 3-PDB geometry-intervention panel (1LE1, 1L2Y, 1FSD; 54 non-GLY),
      (2) Strictly blind fresh 10-protein single-coordinate-chain ligand-free globular
          PDB panel (1BTA, 1ENH, 1MJC, 1R69, 1RIS, 1SHG, 1TIT, 1UBQ, 2ABD, 2CI2; 698 non-GLY).
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import subprocess
import sys
import tempfile
from pathlib import Path
from statistics import fmean
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.special import erf
from scipy.stats import rankdata, spearmanr

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
LP_DIR = REPO_ROOT / "experiments" / "lattice_physics"
for _p in (str(TOOLS_DIR), str(LP_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import amino_chemistry as ac
import amino_geometries as ag
import exp_lp096_living_covalent_bonding_and_cgc as lp96
import hydration_zero_point as hzp
import oil_water_transfer as owt

T_PHYS_K = hzp.T_PHYS_K
KB_KCAL_PER_MOL_K = hzp.KB_KCAL_PER_MOL_K
BOHR_TO_ANG = hzp.BOHR_TO_ANG
ANG_TO_BOHR = 1.0 / BOHR_TO_ANG
COULOMB_KCAL_ANG = hzp.COULOMB_KCAL_ANG
KCAL_A2_TO_MN_M = 694.77
AA_ORDER_20 = list(hzp.AA_ORDER_20)
AA_TO_CODE = {aa: idx for idx, aa in enumerate(AA_ORDER_20)}
SHUFFLE_SEEDS = list(hzp.SHUFFLE_SEEDS)

STAGEA_DOC = REPO_ROOT / "docs" / "audits" / "amino-chemistry"
STAGEA2_DOC = REPO_ROOT / "docs" / "audits" / "whole-shell-hydration"
STAGEA3_DOC = REPO_ROOT / "docs" / "audits" / "hydration-zero-point"
STAGEA4_DOC = REPO_ROOT / "docs" / "audits" / "oil-water-transfer"
HYD_DOC = REPO_ROOT / "docs" / "audits" / "hydration-shell"
PDB_3_DIR = LP_DIR / "data" / "pdb_rung30_v1"
PDB_10_DIR = LP_DIR / "data" / "pdb_stageA5_globular_v1"
BSE_PATH = LP_DIR / "data" / "bse_pople_bio_v1.json"
OUT_DOC_DEFAULT = REPO_ROOT / "docs" / "audits" / "dielectric-burial-bridge"

LP96_C99_PIN = "efe7cba95bc70d6ef77d1b8989750fcb6140a18e65ac8b53536bee196198b8dc"
PANEL_3_PIDS = ("1le1", "1l2y", "1fsd")
PANEL_10_PIDS = ("1bta", "1enh", "1mjc", "1r69", "1ris", "1shg", "1tit", "1ubq", "2abd", "2ci2")

RW1988_NEUTRAL14_KCAL = dict(owt.RW1988_NEUTRAL14_KCAL)
HYDROPHOBIC8_RW = owt.HYDROPHOBIC8_RW
HYDROPHILIC5_RW = owt.HYDROPHILIC5_RW
IONIC_4 = owt.IONIC_4
ALKANES_4 = owt.ALKANES_4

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

ELEM_TO_Z = {"H": "1", "C": "6", "N": "7", "O": "8", "P": "15", "S": "16"}

# Precomputed E(3)-equivariant surface tessellation grids (194 primary, 386 refinement)
FIB_194 = hzp.fib_sphere(194)
FIB_386 = hzp.fib_sphere(386)
GL_192_D, GL_192_W = hzp.axisymmetric_gl_sphere(16, 12)
GL_384_D, GL_384_W = hzp.axisymmetric_gl_sphere(24, 16)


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
# Core Physics 1: Zero-Parameter Exact Symmetrized IEF-PCM Dielectric Solver
# (Matched 1-to-1 to Tools/DielectricBurialBridge.lean)
# =============================================================================

def _single_sphere_frame(c0: np.ndarray, chg_xyz: np.ndarray) -> Tuple[np.ndarray, bool]:
    """E(3)-equivariant orthonormal frame for a single-sphere dielectric cavity (n == 1).
    - Centered monopole (all charges at c0): canonical identity frame + Fibonacci grid.
    - Axisymmetric off-center charges (dipole, eccentric ion): principal axis of charge
      scatter matrix + axisymmetric Gauss-Legendre quadrature (exact E(3) invariance!).
    - Non-axisymmetric multi-charge interior: E(3)-equivariant intrinsic frame + Fibonacci."""
    rel = chg_xyz - c0[None, :]
    norms = np.linalg.norm(rel, axis=1)
    nz = np.flatnonzero(norms > 1e-12)
    if len(nz) == 0:
        return np.eye(3, dtype=np.float64), False
    pts_nz = rel[nz]
    evals, evecs = np.linalg.eigh(pts_nz.T @ pts_nz)
    if evals[1] <= 1e-12 * max(float(evals[2]), 1e-30):
        ez = evecs[:, 2]
        ref = np.array([1.0, 0.0, 0.0]) if abs(float(ez[0])) < 0.9 else np.array([0.0, 1.0, 0.0])
        ex = np.cross(ez, ref)
        ex /= float(np.linalg.norm(ex))
        ey = np.cross(ez, ex)
        return np.column_stack([ex, ey, ez]), True
    Q, _ = hzp.intrinsic_frame(np.vstack([c0[None, :], chg_xyz[nz]]), 0)
    return Q, False


def solve_iefpcm_electrostatics(
    cav_xyz: np.ndarray,
    cav_radii: np.ndarray,
    chg_xyz: np.ndarray,
    charges: np.ndarray,
    eps: float,
    n_pts: int = 194,
) -> Dict[str, Any]:
    """Exact symmetrized Gaussian-boundary IEF-PCM solver with ZERO fitted parameters:
      - Exposed surface tesserae generated in each atom's E(3)-equivariant intrinsic frame
      - Exact curvature-independent spherical-cap self-potential S_aa = sqrt(4*pi / w_a)
        <=> Gaussian width zeta_a = pi * sqrt(2 / w_a) (proved in DielectricBurialBridge.lean)
      - Strictly SPD single-layer matrix S_ab = erf(zeta_ab r_ab) / r_ab
      - Outward-normal double-layer matrix D_ab with exact Gauss solid-angle row sum +1/2
      - Symmetrized Neumann-Poincare operator K_sym = 0.5*(S^{-1/2} D S^{1/2} + sym)
      - Unconditionally non-positive reaction-field energy G_IEF <= 0!
    """
    C = np.asarray(cav_xyz, dtype=np.float64)
    R = np.asarray(cav_radii, dtype=np.float64)
    X_q = np.asarray(chg_xyz, dtype=np.float64)
    q = np.asarray(charges, dtype=np.float64)
    assert eps > 1.0, f"Dielectric constant must exceed 1, got {eps}"

    if n_pts == 194:
        fib_pts, fib_w = FIB_194, np.full(194, 1.0 / 194.0)
        gl_pts, gl_w = GL_192_D, GL_192_W
    elif n_pts == 386:
        fib_pts, fib_w = FIB_386, np.full(386, 1.0 / 386.0)
        gl_pts, gl_w = GL_384_D, GL_384_W
    else:
        raise ValueError(f"Unsupported n_pts={n_pts}")

    n = len(R)
    S_pts, S_nrm, S_w = [], [], []
    for i in range(n):
        Ri = float(R[i])
        ci = C[i]
        if n == 1:
            Q, is_col = _single_sphere_frame(ci, X_q)
        else:
            Q, is_col = hzp.intrinsic_frame(C, i)
        bd, bw = (gl_pts, gl_w) if is_col else (fib_pts, fib_w)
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
        S_pts.append(cand[keep])
        S_nrm.append(nrm[keep])
        S_w.append((4.0 * math.pi * Ri * Ri) * bw[keep])

    P = np.vstack(S_pts)
    N = np.vstack(S_nrm)
    W = np.concatenate(S_w)
    M = len(W)

    diff = P[None, :, :] - P[:, None, :]
    r2 = np.sum(diff * diff, axis=-1)
    r = np.sqrt(np.maximum(0.0, r2))

    # Exact spherical-cap Coulomb self-potential c_self = sqrt(4*pi) => zeta_a = pi*sqrt(2/w_a)
    c_self = math.sqrt(4.0 * math.pi)
    zeta = math.pi * np.sqrt(2.0 / W)
    z2 = zeta * zeta
    z_ab = (zeta[:, None] * zeta[None, :]) / np.sqrt(z2[:, None] + z2[None, :])

    with np.errstate(divide="ignore", invalid="ignore"):
        S = np.where(r > 1e-12, erf(z_ab * r) / r, c_self / np.sqrt(W)[:, None])
    np.fill_diagonal(S, c_self / np.sqrt(W))

    zr = z_ab * r
    g_erf = erf(zr) - (2.0 / math.sqrt(math.pi)) * zr * np.exp(-zr * zr)
    dot_nb = np.sum(diff * N[None, :, :], axis=-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        D = np.where(r > 1e-12, (W[None, :] / (4.0 * math.pi)) * dot_nb * g_erf / (r2 * r), 0.0)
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

    d_sc = np.sqrt(np.sum((P[:, None, :] - X_q[None, :, :]) ** 2, axis=-1))
    Phi = (1.0 / d_sc) @ q
    proj = V.T @ (Sih @ Phi)
    G_elec = -0.5 * COULOMB_KCAL_ANG * float(np.sum(r_mode * proj * proj))
    return {
        "dG_elec_kcal": G_elec,
        "n_tesserae": int(M),
        "min_eig_S": min_eig_S,
        "mu_min_raw": float(mu[0]),
        "mu_max_raw": float(mu[-1]),
    }


# =============================================================================
# Core Physics 2: Peptide-Context Proline (N-acetylpyrrolidine, Ac-Pyr) Builder
# =============================================================================

def build_ac_pyr() -> Dict[str, Any]:
    """Idealized trans N-acetylpyrrolidine (CH3-C(=O)-N(CH2)4, C6H11NO, 19 atoms)
    representing proline's pyrrolidine ring fused onto the real peptide amide bond."""
    m = ag.MolBuilder("Ac_Pyr")
    r_ring = 1.50 / (2.0 * math.sin(math.pi / 5.0))
    # Envelope pucker: N(0) at (-r_ring, 0, 0), ring extending toward +x
    z_puck = [0.0, 0.08, 0.28, -0.22, -0.06]
    ring: List[int] = []
    for k, sym in enumerate(("N", "C", "C", "C", "C")):
        th = math.pi + 2.0 * math.pi * k / 5.0
        ring.append(m.add(sym, [r_ring * math.cos(th), r_ring * math.sin(th), z_puck[k]]))
    for k in range(5):
        m.bond(ring[k], ring[(k + 1) % 5])

    # Planar peptide acetyl group attached to N(0) along -x
    n_pos = m.xyz[ring[0]]
    c_ac = m.add("C", n_pos + np.array([-1.35, 0.0, 0.0]), bond_to=ring[0])
    th_o = math.radians(122.0)
    th_me = math.radians(-118.0)
    o_ac = m.add("O", m.xyz[c_ac] + 1.22 * np.array([math.cos(th_o), math.sin(th_o), 0.0]), bond_to=c_ac)
    c_me = m.add("C", m.xyz[c_ac] + 1.51 * np.array([math.cos(th_me), math.sin(th_me), 0.0]), bond_to=c_ac)

    # Methyl hydrogens on acetyl C_me + CH2 hydrogens on all 4 ring carbons
    m.add_methyl_H(c_me, c_ac, o_ac, base_dih=60.0)
    for k in range(1, 5):
        m.add_ch2_H(ring[k], ring[k - 1], ring[(k + 1) % 5])
    return m.build({
        "analog": "N-acetylpyrrolidine",
        "idx_n": ring[0], "idx_c_ac": c_ac, "idx_o_ac": o_ac, "idx_c_me": c_me,
    })


def run_ab_initio_ac_pyr(b1_stagea: Dict[str, Any]) -> Dict[str, Any]:
    """Run exact locked Stage A Block 4 LP096 pipeline (HF/6-31G BFGS opt -> HF/6-31G(d,p) SP
    + ChElPG-Fibonacci ESP) on Ac-Pyr, matching all 22 sealed amino-acid analogs."""
    assert lp96.c99_source_sha256() == LP96_C99_PIN, "LP096 C99 kernel SHA mismatch"
    spec = build_ac_pyr()
    Z = spec["Z"]
    with tempfile.TemporaryDirectory(prefix="stagea5_acpyr_") as td:
        so_path, _ = lp96.compile_c99_kernel(Path(td))
        lib = lp96.get_c99_lib(so_path)
        bse = lp96.load_bse_bases(BSE_PATH)

        # Stage 1: HF/6-31G full BFGS optimization (identical to Stage A Block 4 amino acids)
        print("[stageA5] Ac-Pyr: starting HF/6-31G BFGS optimization...", file=sys.stderr, flush=True)
        xyz_opt, r_631g, st1, conv1 = ac.optimize_min_robust(
            lib, bse, spec["xyz_bohr"], Z, "6-31G",
            charge=0, mult=1, max_steps=160, gmax_tol=5e-5, grms_tol=2e-5,
        )
        gmax_631g = float(np.max(np.abs(r_631g["grad"])))
        print(f"[stageA5] Ac-Pyr: 6-31G opt done (steps={st1}, conv={conv1}, gmax={gmax_631g:.2e}); running 6-31G(d,p) SP+ESP...", file=sys.stderr, flush=True)

        # Stage 2: HF/6-31G(d,p) single-point wavefunction + ChElPG-Fibonacci ESP (identical to Stage A Block 4)
        bas = lp96.build_basis(lib, bse, Z, "6-31G(d,p)")
        r_pr = ac.solve_scf_robust(lib, xyz_opt, Z, bas, charge=0, mult=1, tol=1e-10, need_grad=False)
        q_low = ac.compute_lowdin_charges(Z, r_pr["D_low"], bas)
        q_esp, esp_rms, n_g = ac.compute_esp_charges(
            lib, xyz_opt, Z, bas, r_pr["Ptot"], q_low, 0, b1_stagea["arms"]["living"]
        )
        mp_esp = ac.compute_multipoles_and_e3_check(xyz_opt, Z, q_esp)
        print(f"[stageA5] Ac-Pyr: 6-31G(d,p) SP+ESP done (scf_conv={r_pr['converged']}, err={r_pr['err']:.2e}).", file=sys.stderr, flush=True)
        return {
            "analog": "N-acetylpyrrolidine",
            "charge": 0,
            "symbols": list(spec["symbols"]),
            "xyz_ang": (xyz_opt * BOHR_TO_ANG).tolist(),
            "q_esp": q_esp.tolist(),
            "q_lowdin": q_low.tolist(),
            "E_Ha_631G": float(r_631g["E"]),
            "E_Ha_631Gdp": float(r_pr["E"]),
            "scf_converged": bool(r_pr["converged"]),
            "scf_err_631Gdp": float(r_pr["err"]),
            "opt_steps_631G": int(st1),
            "opt_converged_631G": bool(conv1),
            "gmax_631G_au": gmax_631g,
            "grad_631G_au": np.asarray(r_631g["grad"], dtype=np.float64).tolist(),
            "esp_rms_kcal": float(esp_rms),
            "esp_n_grid": int(n_g),
            "dipole_debye": float(mp_esp["dipole_debye"]),
            "sum_q_esp": float(np.sum(q_esp)),
        }


# =============================================================================
# Core Physics 3: Exact All-Atom Self-Referenced Side-Chain Burial & PDB Parser
# =============================================================================

def parse_pdb_all_heavy(pdb_gz_path: Path) -> Tuple[str, List[str], np.ndarray, np.ndarray, List[List[Tuple[str, np.ndarray]]]]:
    """Deterministic parser for Model 1, primary single chain, altloc ''/'A' heavy atoms.
    Returns (chain_id, seq_names, aa_codes, bb_array[N,4,3], sc_heavy_per_res[N]).
    Excludes hydrogens and terminal OXT."""
    chains: Dict[str, Dict[Tuple[int, str, str], Dict[str, Tuple[str, List[float]]]]] = {}
    with gzip.open(pdb_gz_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith("ATOM  "):
                continue
            alt = line[16].strip()
            if alt not in ("", "A"):
                continue
            an = line[12:16].strip()
            elem = line[76:78].strip().upper()
            if not elem:
                elem = an[0].upper()
            if elem == "H" or an.startswith("H") or (len(an) >= 2 and an[0].isdigit() and an[1] == "H"):
                continue
            if an == "OXT":
                continue
            rn = line[17:20].strip()
            ch = line[21].strip()
            rseq = int(line[22:26])
            icode = line[26].strip()
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            chains.setdefault(ch, {}).setdefault((rseq, icode, rn), {}).setdefault(an, (elem, xyz))

    ch0 = "A" if "A" in chains else sorted(chains.keys())[0]
    res_map = chains[ch0]
    keys = sorted(res_map.keys(), key=lambda k: (k[0], k[1]))
    seq_names: List[str] = []
    aa_codes: List[int] = []
    bb_list: List[List[List[float]]] = []
    sc_heavy: List[List[Tuple[str, np.ndarray]]] = []
    for k in keys:
        ad = res_map[k]
        rn = k[2]
        assert rn in AA_TO_CODE, f"Non-standard residue {rn} in {pdb_gz_path.name}"
        assert all(a in ad for a in ("N", "CA", "C", "O")), f"Missing backbone in {pdb_gz_path.name} {k}"
        seq_names.append(rn)
        aa_codes.append(AA_TO_CODE[rn])
        bb_list.append([ad["N"][1], ad["CA"][1], ad["C"][1], ad["O"][1]])
        sc_atoms: List[Tuple[str, np.ndarray]] = []
        for an in sorted(ad.keys()):
            if an in ("N", "CA", "C", "O"):
                continue
            elem, xyz = ad[an]
            assert elem in ("C", "N", "O", "S"), f"Unexpected element {elem} in {pdb_gz_path.name} {k} {an}"
            sc_atoms.append((elem, np.asarray(xyz, dtype=np.float64)))
        sc_heavy.append(sc_atoms)
    return ch0, seq_names, np.asarray(aa_codes, dtype=np.int32), np.asarray(bb_list, dtype=np.float64), sc_heavy


def per_residue_all_atom_burial(
    aa_codes: np.ndarray,
    bb: np.ndarray,
    sc_heavy: List[List[Tuple[str, np.ndarray]]],
    atom_arm: Dict[str, Any],
) -> List[Dict[str, Any]]:
    """Exact analytical all-atom self-referenced fractional side-chain burial:
       b_allatom(r) = 1 - A_sc_folded(r) / A_sc_self(r) in [0, 1]
    (proved in [0, 1] in Tools/DielectricBurialBridge.lean; zero empirical max-ASA table!)."""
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
        for elem, xyz in sc_heavy[i]:
            centers.append(xyz)
            radii.append(r_elem[elem])
            res_idx.append(i)
            is_sc.append(True)

    C = np.asarray(centers, dtype=np.float64)
    R = np.asarray(radii, dtype=np.float64)
    RI = np.asarray(res_idx, dtype=np.int32)
    ISC = np.asarray(is_sc, dtype=bool)
    dmat = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1))
    m = len(C)

    # Group atom indices by residue
    by_res: Dict[int, List[int]] = {}
    for a in range(m):
        by_res.setdefault(int(RI[a]), []).append(a)

    rows: List[Dict[str, Any]] = []
    for i in range(n):
        code = int(aa_codes[i])
        if code == 5:  # skip GLY
            continue
        res_atoms = by_res[i]
        sc_atoms = [a for a in res_atoms if ISC[a]]
        assert len(sc_atoms) > 0, f"Non-GLY residue {i} ({AA_ORDER_20[code]}) has no side-chain heavy atoms"
        a_fold = 0.0
        a_self = 0.0
        for a in sc_atoms:
            Ra = float(R[a])
            # Folded protein neighbors
            nbr_f = np.flatnonzero((dmat[a] < (Ra + R)) & (np.arange(m) != a))
            om_f = ac.exact_exposed_solid_angle_nbrs(C[a], Ra, C[nbr_f], R[nbr_f])
            # Self-residue neighbors only (own N,CA,C,O + own SC)
            own_o = np.array([b for b in res_atoms if b != a], dtype=np.int32)
            nbr_s = own_o[dmat[a, own_o] < (Ra + R[own_o])]
            om_s = ac.exact_exposed_solid_angle_nbrs(C[a], Ra, C[nbr_s], R[nbr_s])
            a_fold += (Ra * Ra) * om_f
            a_self += (Ra * Ra) * om_s
        assert a_self > 0.0
        burial = 1.0 - (a_fold / a_self)
        rows.append({
            "res_index": i,
            "aa": AA_ORDER_20[code],
            "code": code,
            "n_sc_heavy": len(sc_atoms),
            "sasa_folded_A2": a_fold,
            "sasa_self_A2": a_self,
            "burial_allatom": burial,
        })
    return rows


# =============================================================================
# Block 1: IEF-PCM Analytical Sphere Validation, 2-Solvent Check & Curved CLR
# =============================================================================

def eval_molecule_both_solvents(
    elems: List[str], xyz: np.ndarray, q_esp: np.ndarray,
    el_by_sym: Dict[str, Any], w_pair_fb: Dict[str, Any], oil_pair_fb: Dict[str, Any],
    a3_arm: Dict[str, Any], b1_a3_rho_tet: float,
    eos_oil: Dict[str, Any], f_rel: float, r_c: float,
    n_rays: int = 2048, n_pts: int = 194,
) -> Dict[str, Any]:
    r_vdw = np.array([float(el_by_sym[s]["R_vdW_ang"]) for s in elems], dtype=np.float64)
    v_vdw, a_vdw, h_vdw, _, _, chi, cl_norm = owt.exact_union_minkowski_V_A_H(xyz, r_vdw)

    # Water leg (sealed Stage A.3 cavity + TT-vdW + exact IEF-PCM on K_vdW at eps_w)
    r_w = float(a3_arm["R_w_vdW_ang"])
    eps_w = float(a3_arm["eps_w_tet"])
    w_cav_w = float(a3_arm["rspt_c0_kcal"]) * float(chi) + float(a3_arm["rspt_c1_kcal_per_A"]) * h_vdw + float(a3_arm["rspt_c2_gamma_CP_kcal_per_A2"]) * a_vdw
    r_sas_w = r_vdw + r_w
    dd_w = dr_w = 0.0
    for i, sym in enumerate(elems):
        po, ph = w_pair_fb[f"{sym}-O"], w_pair_fb[f"{sym}-H"]
        ido, idh, iro, irh = hzp.ray_tt_shell_integrals(xyz, r_sas_w, i, po["b_ang_inv"], ph["b_ang_inv"], n_rays=n_rays)
        dd_w -= b1_a3_rho_tet * (po["C6_kcal_A6"] * ido + 2.0 * ph["C6_kcal_A6"] * idh)
        dr_w += b1_a3_rho_tet * (po["A_kcal"] * iro + 2.0 * ph["A_kcal"] * irh)
    ief_w = solve_iefpcm_electrostatics(xyz, r_vdw, xyz, q_esp, eps_w, n_pts=n_pts)
    dg_wat = w_cav_w + dd_w + dr_w + ief_w["dG_elec_kcal"]

    # Oil leg (sealed Stage A.4 cavity + TT-vdW + exact IEF-PCM on K_SAS,oil at eps_oil)
    eps_o = float(eos_oil["eps_oil"])
    rho_ch2 = float(eos_oil["rho_CH2_A_inv3"])
    w_cav_o = float(eos_oil["spt_c0_oil_kcal"]) * float(chi) + float(eos_oil["spt_c1_oil_kcal_per_A"]) * h_vdw + float(eos_oil["gamma_oil_SPT_kcal_per_A2"]) * a_vdw
    r_sas_o = r_vdw + r_c
    dd_o = dr_o = 0.0
    for i, sym in enumerate(elems):
        pc, ph = oil_pair_fb[f"{sym}-C"], oil_pair_fb[f"{sym}-H"]
        idc, idh, irc, irh = hzp.ray_tt_shell_integrals(xyz, r_sas_o, i, pc["b_ang_inv"], ph["b_ang_inv"], n_rays=n_rays)
        dd_o -= rho_ch2 * f_rel * (pc["C6_kcal_A6"] * idc + 2.0 * ph["C6_kcal_A6"] * idh)
        dr_o += rho_ch2 * f_rel * (pc["A_kcal"] * irc + 2.0 * ph["A_kcal"] * irh)
    ief_o = solve_iefpcm_electrostatics(xyz, r_sas_o, xyz, q_esp, eps_o, n_pts=n_pts)
    dg_oil = w_cav_o + dd_o + dr_o + ief_o["dG_elec_kcal"]

    # Exact analytical water SASA_tot for gamma_oil->water^A5
    _, sasa_w, _, _, _, _, _ = owt.exact_union_minkowski_V_A_H(xyz, r_sas_w)

    return {
        "V_vdW_A3": v_vdw, "A_vdW_A2": a_vdw, "H_vdW_A": h_vdw, "chi_vdW": chi,
        "stokes_closure_norm": cl_norm, "sasa_water_A2": sasa_w,
        "W_cav_water_kcal": w_cav_w, "dG_vdW_water_kcal": dd_w + dr_w,
        "dG_elec_water_IEF_kcal": ief_w["dG_elec_kcal"],
        "dG_vap_to_water_A5_kcal": dg_wat,
        "water_ief_n_tesserae": ief_w["n_tesserae"],
        "water_ief_min_eig_S": ief_w["min_eig_S"],
        "water_ief_mu_min": ief_w["mu_min_raw"],
        "water_ief_mu_max": ief_w["mu_max_raw"],
        "W_cav_oil_kcal": w_cav_o, "dG_vdW_oil_kcal": dd_o + dr_o,
        "dG_elec_oil_IEF_kcal": ief_o["dG_elec_kcal"],
        "dG_vap_to_oil_A5_kcal": dg_oil,
        "oil_ief_n_tesserae": ief_o["n_tesserae"],
        "oil_ief_min_eig_S": ief_o["min_eig_S"],
        "oil_ief_mu_min": ief_o["mu_min_raw"],
        "oil_ief_mu_max": ief_o["mu_max_raw"],
        "dG_oil_to_water_A5_kcal": dg_wat - dg_oil,
    }


def compute_block1_iefpcm_solvents(
    b1_stagea: Dict[str, Any], b2_stagea: Dict[str, Any],
    b1_a3: Dict[str, Any], b1_a4: Dict[str, Any],
) -> Dict[str, Any]:
    eps_w = float(b1_a3["by_arm"]["living"]["eps_w_tet"])
    eps_o = float(b1_a4["by_arm"]["living"]["eos_primary"]["eps_oil"])
    R0 = 2.0
    a_ecc = 1.0
    d_dip = 0.05

    sphere_bench: Dict[str, Any] = {}
    for s_tag, eps_val in (("oil", eps_o), ("water", eps_w)):
        ex_born = -0.5 * COULOMB_KCAL_ANG * (1.0 - 1.0 / eps_val) * (1.0 / R0)
        ex_ons = -COULOMB_KCAL_ANG * ((eps_val - 1.0) / (2.0 * eps_val + 1.0)) * (((2.0 * d_dip) ** 2) / (R0 ** 3))
        ex_kw = -0.5 * COULOMB_KCAL_ANG * sum(
            (((l + 1) * (eps_val - 1.0)) / ((l + 1) * eps_val + l)) * (a_ecc ** (2 * l)) / (R0 ** (2 * l + 1))
            for l in range(60)
        )
        res_b = solve_iefpcm_electrostatics([[0.0, 0.0, 0.0]], [R0], [[0.0, 0.0, 0.0]], [1.0], eps_val, n_pts=194)
        res_o = solve_iefpcm_electrostatics([[0.0, 0.0, 0.0]], [R0], [[0.0, 0.0, d_dip], [0.0, 0.0, -d_dip]], [1.0, -1.0], eps_val, n_pts=194)
        res_k = solve_iefpcm_electrostatics([[0.0, 0.0, 0.0]], [R0], [[0.0, 0.0, a_ecc]], [1.0], eps_val, n_pts=194)
        res_b386 = solve_iefpcm_electrostatics([[0.0, 0.0, 0.0]], [R0], [[0.0, 0.0, 0.0]], [1.0], eps_val, n_pts=386)
        sphere_bench[s_tag] = {
            "eps": eps_val,
            "born_exact_kcal": ex_born, "born_ief194_kcal": res_b["dG_elec_kcal"],
            "born_rel_err": abs(res_b["dG_elec_kcal"] - ex_born) / abs(ex_born),
            "born_ief386_rel_err": abs(res_b386["dG_elec_kcal"] - ex_born) / abs(ex_born),
            "onsager_exact_kcal": ex_ons, "onsager_ief194_kcal": res_o["dG_elec_kcal"],
            "onsager_rel_err": abs(res_o["dG_elec_kcal"] - ex_ons) / abs(ex_ons),
            "kirkwood_exact_kcal": ex_kw, "kirkwood_ief194_kcal": res_k["dG_elec_kcal"],
            "kirkwood_rel_err": abs(res_k["dG_elec_kcal"] - ex_kw) / abs(ex_kw),
            "min_eig_S": min(res_b["min_eig_S"], res_o["min_eig_S"], res_k["min_eig_S"]),
            "mu_min_raw": min(res_b["mu_min_raw"], res_o["mu_min_raw"], res_k["mu_min_raw"]),
            "mu_max_raw": max(res_b["mu_max_raw"], res_o["mu_max_raw"], res_k["mu_max_raw"]),
        }

    # Pure 2-solvent immiscibility with exact IEF-PCM + curved CLR pass-through verification
    cyc_elems, cyc_xyz = owt.build_chair_cyclohexane()
    w_elems = ["O", "H", "H"]
    w_xyz = np.asarray(b2_stagea["monomer"]["xyz_ang"], dtype=np.float64)
    w_q = np.asarray(b2_stagea["monomer"]["q_esp"], dtype=np.float64)

    by_arm: Dict[str, Any] = {}
    for arm_name in ("living", "frozen"):
        el_by_sym = {v["symbol"]: v for v in b1_stagea["arms"][arm_name]["elements"].values()}
        a3_arm = b1_a3["by_arm"][arm_name]
        a4_arm = b1_a4["by_arm"][arm_name]
        h2o_res = eval_molecule_both_solvents(
            w_elems, w_xyz, w_q, el_by_sym, a3_arm["tt_pair_force_balance"],
            a4_arm["tt_oil_pair_force_balance"], a3_arm, float(b1_a3["rho_tet_A_inv3"]),
            a4_arm["eos_primary"], float(a4_arm["f_rel_covalent_contraction"]),
            float(a4_arm["R_C_vdW_ang"]), n_rays=2048, n_pts=194,
        )
        cyc_res = eval_molecule_both_solvents(
            cyc_elems, cyc_xyz, np.zeros(len(cyc_elems)), el_by_sym, a3_arm["tt_pair_force_balance"],
            a4_arm["tt_oil_pair_force_balance"], a3_arm, float(b1_a3["rho_tet_A_inv3"]),
            a4_arm["eos_primary"], float(a4_arm["f_rel_covalent_contraction"]),
            float(a4_arm["R_C_vdW_ang"]), n_rays=2048, n_pts=194,
        )
        by_arm[arm_name] = {
            "two_solvent_immiscibility_iefpcm": {
                "H2O_in_water_kcal": h2o_res["dG_vap_to_water_A5_kcal"],
                "H2O_in_oil_kcal": h2o_res["dG_vap_to_oil_A5_kcal"],
                "H2O_elec_water_kcal": h2o_res["dG_elec_water_IEF_kcal"],
                "H2O_elec_oil_kcal": h2o_res["dG_elec_oil_IEF_kcal"],
                "H2O_oil_to_water_kcal": h2o_res["dG_oil_to_water_A5_kcal"],
                "C6H12_in_water_kcal": cyc_res["dG_vap_to_water_A5_kcal"],
                "C6H12_in_oil_kcal": cyc_res["dG_vap_to_oil_A5_kcal"],
                "C6H12_oil_to_water_kcal": cyc_res["dG_oil_to_water_A5_kcal"],
            },
        }

    # Curved living vs. frozen-bulk CliffordCLR verification directly from numeric pinned rows
    clr_w_rows = b1_a3["living_water_clr_CP"]["curved_interface_living_vs_frozen"]
    clr_o_rows = b1_a4["by_arm"]["living"]["living_oil_clr"]["curved_interface_living_vs_frozen"]
    assert len(clr_w_rows) == 5 and len(clr_o_rows) == 5
    clr_w_ok = all(float(r["dF_living_kcal"]) < float(r["dF_frozen_bulk_kcal"]) for r in clr_w_rows)
    clr_o_ok = all(float(r["dF_living_kcal"]) < float(r["dF_frozen_bulk_kcal"]) for r in clr_o_rows)

    return {
        "schema": "rung31_stageA5_block1_iefpcm_solvents_v1_0",
        "eps_water": eps_w,
        "eps_oil": eps_o,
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
# Block 2: All 24 Species (22 Stage A + NMA + Ac-Pyr) with Exact IEF-PCM
# =============================================================================

def compute_block2_iefpcm_aa(
    b1_stagea: Dict[str, Any], b3_stagea: Dict[str, Any], b4_stagea: Dict[str, Any],
    b1_a3: Dict[str, Any], b1_a4: Dict[str, Any], b2_a4: Dict[str, Any],
) -> Dict[str, Any]:
    ac_pyr_qm = run_ab_initio_ac_pyr(b1_stagea)
    nma_trans = b3_stagea["nma"]["trans"]

    # Assemble all 24 molecules (22 sealed Stage A species + NMA + Ac_Pyr)
    mol_specs: Dict[str, Dict[str, Any]] = {}
    for sp in sorted(b4_stagea["species"].keys()):
        rec = b4_stagea["species"][sp]
        mol_specs[sp] = {
            "analog": rec["analog"], "charge": int(rec["charge"]),
            "symbols": list(rec["symbols"]), "xyz_ang": np.asarray(rec["xyz_ang"], float),
            "q_esp": np.asarray(rec["q_esp"], float),
        }
    mol_specs["NMA"] = {
        "analog": "trans-N-methylacetamide", "charge": 0,
        "symbols": list(nma_trans["symbols"]), "xyz_ang": np.asarray(nma_trans["xyz_ang"], float),
        "q_esp": np.asarray(nma_trans["q_esp"], float),
    }
    mol_specs["Ac_Pyr"] = {
        "analog": "N-acetylpyrrolidine", "charge": 0,
        "symbols": list(ac_pyr_qm["symbols"]), "xyz_ang": np.asarray(ac_pyr_qm["xyz_ang"], float),
        "q_esp": np.asarray(ac_pyr_qm["q_esp"], float),
    }

    # Deterministic SO(3) rotation + O(3) reflection + non-zero translation for E(3) verification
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
        a3_arm = b1_a3["by_arm"][arm_name]
        a4_arm = b1_a4["by_arm"][arm_name]
        rho_tet = float(b1_a3["rho_tet_A_inv3"])
        eos_o = a4_arm["eos_primary"]
        f_rel = float(a4_arm["f_rel_covalent_contraction"])
        r_c = float(a4_arm["R_C_vdW_ang"])
        eps_w = float(a3_arm["eps_w_tet"])
        eps_o = float(eos_o["eps_oil"])

        sp_out: Dict[str, Any] = {}
        max_e3 = {"dG_elec_water": 0.0, "dG_elec_oil": 0.0}
        max_mesh_n14 = 0.0
        max_mesh_all = 0.0
        max_closure = 0.0
        min_eig_S_all = float("inf")
        mu_min_all = float("inf")
        mu_max_all = -float("inf")

        for sp, mspec in sorted(mol_specs.items()):
            elems = mspec["symbols"]
            xyz = mspec["xyz_ang"]
            q_esp = mspec["q_esp"]
            res = eval_molecule_both_solvents(
                elems, xyz, q_esp, el_by_sym, a3_arm["tt_pair_force_balance"],
                a4_arm["tt_oil_pair_force_balance"], a3_arm, rho_tet,
                eos_o, f_rel, r_c, n_rays=2048, n_pts=194,
            )
            max_closure = max(max_closure, res["stokes_closure_norm"])
            min_eig_S_all = min(min_eig_S_all, res["water_ief_min_eig_S"], res["oil_ief_min_eig_S"])
            mu_min_all = min(mu_min_all, res["water_ief_mu_min"], res["oil_ief_mu_min"])
            mu_max_all = max(mu_max_all, res["water_ief_mu_max"], res["oil_ief_mu_max"])

            entry: Dict[str, Any] = {
                "analog": mspec["analog"],
                "charge": mspec["charge"],
                **res,
                "rw1988_neutral14_kcal": RW1988_NEUTRAL14_KCAL.get(sp),
            }

            if arm_name == "living":
                r_vdw = np.array([float(el_by_sym[s]["R_vdW_ang"]) for s in elems], dtype=np.float64)
                r_sas_o = r_vdw + r_c
                e3_sp = {"dG_elec_water": 0.0, "dG_elec_oil": 0.0}
                for R_op in (R_rot, R_refl):
                    xyz_t = xyz @ R_op.T + T_shift
                    ew_t = solve_iefpcm_electrostatics(xyz_t, r_vdw, xyz_t, q_esp, eps_w, n_pts=194)["dG_elec_kcal"]
                    eo_t = solve_iefpcm_electrostatics(xyz_t, r_sas_o, xyz_t, q_esp, eps_o, n_pts=194)["dG_elec_kcal"]
                    err_w = abs(res["dG_elec_water_IEF_kcal"] - ew_t) / max(1.0, abs(res["dG_elec_water_IEF_kcal"]))
                    err_o = abs(res["dG_elec_oil_IEF_kcal"] - eo_t) / max(1.0, abs(res["dG_elec_oil_IEF_kcal"]))
                    e3_sp["dG_elec_water"] = max(e3_sp["dG_elec_water"], err_w)
                    e3_sp["dG_elec_oil"] = max(e3_sp["dG_elec_oil"], err_o)
                    max_e3["dG_elec_water"] = max(max_e3["dG_elec_water"], err_w)
                    max_e3["dG_elec_oil"] = max(max_e3["dG_elec_oil"], err_o)
                # Mesh refinement convergence: N_pts=194 vs 386 on water leg, oil leg, and net transfer
                ew_386 = solve_iefpcm_electrostatics(xyz, r_vdw, xyz, q_esp, eps_w, n_pts=386)["dG_elec_kcal"]
                eo_386 = solve_iefpcm_electrostatics(xyz, r_sas_o, xyz, q_esp, eps_o, n_pts=386)["dG_elec_kcal"]
                dg_o2w_386 = (res["W_cav_water_kcal"] + res["dG_vdW_water_kcal"] + ew_386) - (
                    res["W_cav_oil_kcal"] + res["dG_vdW_oil_kcal"] + eo_386
                )
                mesh_w_err = abs(res["dG_elec_water_IEF_kcal"] - ew_386)
                mesh_o_err = abs(res["dG_elec_oil_IEF_kcal"] - eo_386)
                mesh_o2w_err = abs(res["dG_oil_to_water_A5_kcal"] - dg_o2w_386)
                mesh_err = max(mesh_w_err, mesh_o_err, mesh_o2w_err)
                max_mesh_all = max(max_mesh_all, mesh_err)
                if sp in RW1988_NEUTRAL14_KCAL:
                    max_mesh_n14 = max(max_mesh_n14, mesh_err)
                entry["e3_errors"] = e3_sp
                entry["mesh_194_vs_386_water_err_kcal"] = mesh_w_err
                entry["mesh_194_vs_386_oil_err_kcal"] = mesh_o_err
                entry["mesh_194_vs_386_o2w_err_kcal"] = mesh_o2w_err
                entry["mesh_194_vs_386_max_err_kcal"] = mesh_err

            sp_out[sp] = entry

        # Peptide-context proline transfer energy & ablations
        dg_pro_pep = sp_out["Ac_Pyr"]["dG_oil_to_water_A5_kcal"] - sp_out["NMA"]["dG_oil_to_water_A5_kcal"]
        dg_pro_amine = sp_out["PRO"]["dG_oil_to_water_A5_kcal"]
        dg_pro_amide = sp_out["Ac_Pyr"]["dG_oil_to_water_A5_kcal"]

        n14_keys = list(RW1988_NEUTRAL14_KCAL.keys())
        max_n14 = max(sp_out[k]["dG_oil_to_water_A5_kcal"] for k in n14_keys)

        h_a5 = {}
        h_a5_pro_amine = {}
        h_a5_pro_amide = {}
        for aa in AA_ORDER_20:
            if aa == "GLY":
                h_a5[aa] = h_a5_pro_amine[aa] = h_a5_pro_amide[aa] = 0.0
            elif aa == "PRO":
                h_a5[aa] = max(0.0, dg_pro_pep) / max_n14
                h_a5_pro_amine[aa] = max(0.0, dg_pro_amine) / max_n14
                h_a5_pro_amide[aa] = max(0.0, dg_pro_amide) / max_n14
            else:
                v = max(0.0, sp_out[aa]["dG_oil_to_water_A5_kcal"]) / max_n14
                h_a5[aa] = h_a5_pro_amine[aa] = h_a5_pro_amide[aa] = v
            sp_out[aa]["h_A5_norm"] = h_a5[aa]
            sp_out[aa]["h_A5_pro_amine_norm"] = h_a5_pro_amine[aa]
            sp_out[aa]["h_A5_pro_amide_norm"] = h_a5_pro_amide[aa]

        gamma_o2w = fmean(sp_out[a]["dG_oil_to_water_A5_kcal"] / sp_out[a]["sasa_water_A2"] for a in ALKANES_4)

        exp_n14 = [RW1988_NEUTRAL14_KCAL[k] for k in n14_keys]
        pred_a5 = [sp_out[k]["dG_oil_to_water_A5_kcal"] for k in n14_keys]
        pred_a4 = [float(b2_a4["arms"][arm_name]["species"][k]["dG_oil_to_water_A4_kcal"]) for k in n14_keys]
        sasa_n14 = [sp_out[k]["sasa_water_A2"] for k in n14_keys]
        m_a5 = owt._rw1988_metrics(pred_a5, exp_n14)
        m_a4 = owt._rw1988_metrics(pred_a4, exp_n14)
        sr_sasa = spearmanr(sasa_n14, exp_n14)

        ion_vals = [sp_out[k]["dG_oil_to_water_A5_kcal"] for k in IONIC_4]
        min_n14_v = min(pred_a5)
        max_ion_v = max(ion_vals)
        h_pro_a4 = float(b2_a4["arms"][arm_name]["species"]["PRO"]["h_A4_norm"])

        arms_out[arm_name] = {
            "gamma_oil_to_water_A5_kcal_per_A2": gamma_o2w,
            "gamma_oil_to_water_A5_mN_per_m": gamma_o2w * KCAL_A2_TO_MN_M,
            "max_neutral14_dG_oil_to_water_kcal": max_n14,
            "proline_context": {
                "dG_oil_to_water_NMA_kcal": sp_out["NMA"]["dG_oil_to_water_A5_kcal"],
                "dG_oil_to_water_AcPyr_kcal": sp_out["Ac_Pyr"]["dG_oil_to_water_A5_kcal"],
                "dG_oil_to_water_PRO_pep_kcal": dg_pro_pep,
                "dG_oil_to_water_PRO_amine_kcal": dg_pro_amine,
                "h_A5_PRO_pep": h_a5["PRO"],
                "h_A5_PRO_amine": h_a5_pro_amine["PRO"],
                "h_A5_PRO_amide_intact": h_a5_pro_amide["PRO"],
                "h_A4_PRO_ref": h_pro_a4,
                "pro_pep_less_hydrophobic_than_A4": bool(h_a5["PRO"] < h_pro_a4),
                "pro_pep_less_hydrophobic_than_A5_amine": bool(h_a5["PRO"] < h_a5_pro_amine["PRO"]),
            },
            "max_stokes_closure_norm": max_closure,
            "min_eig_S_all": min_eig_S_all,
            "mu_min_raw_all": mu_min_all,
            "mu_max_raw_all": mu_max_all,
            "max_e3_errors": max_e3 if arm_name == "living" else None,
            "max_e3_err_overall": max(max_e3.values()) if arm_name == "living" else None,
            "max_mesh_194_vs_386_n14_kcal": max_mesh_n14 if arm_name == "living" else None,
            "max_mesh_194_vs_386_all24_kcal": max_mesh_all if arm_name == "living" else None,
            "rw1988_neutral14_benchmark": {
                "n": len(n14_keys),
                "residues": n14_keys,
                **m_a5,
                "stageA4_stillGB_rho": m_a4["spearman_rho"],
                "stageA4_stillGB_mae": m_a4["mae_kcal"],
                "null_sasa_tot_spearman_rho": float(sr_sasa.statistic),
                "null_sasa_tot_spearman_p": float(sr_sasa.pvalue),
                "beats_sasa_null": bool(m_a5["spearman_rho"] > abs(float(sr_sasa.statistic))),
                "all_hydrophobic8_positive": all(sp_out[k]["dG_oil_to_water_A5_kcal"] > 0.0 for k in HYDROPHOBIC8_RW),
                "all_hydrophobic8_h_pos": all(h_a5[k] > 0.0 for k in HYDROPHOBIC8_RW),
                "all_hydrophilic5_negative": all(sp_out[k]["dG_oil_to_water_A5_kcal"] < 0.0 for k in HYDROPHILIC5_RW),
                "all_hydrophilic5_h_zero": all(h_a5[k] == 0.0 for k in HYDROPHILIC5_RW),
            },
            "ionic4_separation": {
                "max_ion_dG_oil_to_water_kcal": max_ion_v,
                "min_neutral14_dG_oil_to_water_kcal": min_n14_v,
                "all_ions_below_minus20": bool(max_ion_v < -20.0),
                "ions_strictly_below_neutrals": bool(max_ion_v < min_n14_v),
                "all_ions_h_zero": all(h_a5[k] == 0.0 for k in IONIC_4),
            },
            "species": sp_out,
        }

    return {
        "schema": "rung31_stageA5_block2_iefpcm_aa_v1_0",
        "ac_pyr_ab_initio": ac_pyr_qm,
        "arms": arms_out,
    }


# =============================================================================
# Block 3A (Locked Repeat Panel) & Block 3B (3-PDB Intervention + Blind 10-PDB)
# =============================================================================

def _eval_burial_panel(
    pdb_dir: Path,
    pdb_ids: Tuple[str, ...],
    atom_liv: Dict[str, Any],
    sc_rad_liv: np.ndarray,
    scales_map: Dict[str, np.ndarray],
    expected_n_non_gly: int,
) -> Dict[str, Any]:
    non_gly = [i for i, aa in enumerate(AA_ORDER_20) if aa != "GLY"]
    by_pdb: Dict[str, Any] = {}
    pooled_rows: List[Dict[str, Any]] = []
    for pid in pdb_ids:
        fp = pdb_dir / f"pdb_0000{pid}.pdb.gz"
        ch0, seq_names, aa_c, bb_arr, sc_heavy = parse_pdb_all_heavy(fp)
        rows_aa = per_residue_all_atom_burial(aa_c, bb_arr, sc_heavy, atom_liv)
        rows_sp = owt.per_residue_sidechain_burial(aa_c, bb_arr, atom_liv, sc_rad_liv)
        assert len(rows_aa) == len(rows_sp), f"Burial row count mismatch on {pid}"
        merged_rows: List[Dict[str, Any]] = []
        for ra, rs in zip(rows_aa, rows_sp):
            assert ra["res_index"] == rs["res_index"] and ra["code"] == rs["code"]
            row = {
                "res_index": ra["res_index"],
                "aa": ra["aa"],
                "code": ra["code"],
                "n_sc_heavy": ra["n_sc_heavy"],
                "sasa_folded_A2": ra["sasa_folded_A2"],
                "sasa_self_A2": ra["sasa_self_A2"],
                "burial_allatom": ra["burial_allatom"],
                "r_tip_ang": rs["r_tip_ang"],
                "burial_sphere": rs["burial_fraction"],
            }
            merged_rows.append(row)
            rc = dict(row)
            rc["pdb"] = pid
            pooled_rows.append(rc)
        by_pdb[pid] = {
            "chain": ch0,
            "n_residues_total": len(seq_names),
            "n_non_gly": len(merged_rows),
            "residues": merged_rows,
        }

    assert len(pooled_rows) == expected_n_non_gly, f"Expected {expected_n_non_gly} non-GLY residues, got {len(pooled_rows)}"
    codes_pool = np.array([r["code"] for r in pooled_rows], dtype=np.int32)
    bur_aa_pool = np.array([r["burial_allatom"] for r in pooled_rows], dtype=np.float64)
    size_aa_pool = np.array([r["sasa_self_A2"] for r in pooled_rows], dtype=np.float64)
    bur_sp_pool = np.array([r["burial_sphere"] for r in pooled_rows], dtype=np.float64)
    size_sp_pool = np.array([r["r_tip_ang"] for r in pooled_rows], dtype=np.float64)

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
                sp_sz = np.array([r[size_key] for r in rlist], dtype=np.float64)
                hp = np.array([float(h_vec[r["code"]]) for r in rlist], dtype=np.float64)
                rs, ps = owt._safe_spearman(hp, bp)
                per_p[pid] = {
                    "spearman_rho": rs,
                    "spearman_p": ps,
                    "partial_spearman_ctrl_size": owt._partial_spearman(hp, bp, sp_sz),
                    "n_nonzero_h": int(np.sum(hp > 0.0)),
                }
            # 200-seed AA-weight permutation null for every evaluated scale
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
            "shuffled_h_null": scales_out["h_A5_living"]["shuffled_h_null"],
        }

    return {
        "pdb_ids": list(pdb_ids),
        "n_pooled_non_gly": len(pooled_rows),
        "by_pdb": by_pdb,
        "all_atom": _eval_mode("burial_allatom", "sasa_self_A2", bur_aa_pool, size_aa_pool),
        "single_sphere": _eval_mode("burial_sphere", "r_tip_ang", bur_sp_pool, size_sp_pool),
    }


def compute_block3_burial_and_transfer(
    b1_stagea: Dict[str, Any], b4_stagea: Dict[str, Any],
    b2_stagea2: Dict[str, Any], b2_stagea3: Dict[str, Any],
    b2_stagea4: Dict[str, Any], b2_a5: Dict[str, Any],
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
    with tempfile.TemporaryDirectory(prefix="stagea5_b3_") as td:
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
            assert drg_o > 0.0 and drg_c < 0.0, f"Breathing sign violation on {pid}/{grp}/{idx}"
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

    arm_a5_l = b2_a5["arms"]["living"]
    arm_a5_f = b2_a5["arms"]["frozen"]
    g_a5_l = float(arm_a5_l["gamma_oil_to_water_A5_kcal_per_A2"])
    g_a5_f = float(arm_a5_f["gamma_oil_to_water_A5_kcal_per_A2"])
    g_a3_l = float(b2_stagea3["arms"]["living"]["gamma_eff_A3_kcal_per_A2"])
    g_stagea = float(b4_stagea["hydration_scale"]["living"]["gamma_chem_kcal_per_A2"])

    h_a5_l = np.array([float(arm_a5_l["species"][aa]["h_A5_norm"]) for aa in AA_ORDER_20], float)
    h_a5_f = np.array([float(arm_a5_f["species"][aa]["h_A5_norm"]) for aa in AA_ORDER_20], float)
    h_a5_amine = np.array([float(arm_a5_l["species"][aa]["h_A5_pro_amine_norm"]) for aa in AA_ORDER_20], float)
    h_a5_amide = np.array([float(arm_a5_l["species"][aa]["h_A5_pro_amide_norm"]) for aa in AA_ORDER_20], float)
    h_a4_l = np.array([float(b2_stagea4["arms"]["living"]["species"][aa]["h_A4_norm"]) for aa in AA_ORDER_20], float)
    h_a3_l = np.array([float(b2_stagea3["arms"]["living"]["species"][aa]["h_A3_norm"]) for aa in AA_ORDER_20], float)
    h_a2_l = np.array([float(b2_stagea2["arms"]["living"]["species"][aa]["h_shell_norm"]) for aa in AA_ORDER_20], float)
    h_a1_l = np.array([float(b4_stagea["hydration_scale"]["living"]["by_aa"][aa]["h_chem_norm"]) for aa in AA_ORDER_20], float)

    sn_a5_l, sd_a5_l, sb_a5_l = _dot_h("living", h_a5_l)
    sn_a5_f, sd_a5_f, sb_a5_f = _dot_h("frozen", h_a5_f)
    sn_am_l, sd_am_l, sb_am_l = _dot_h("living", h_a5_amine)
    sn_ad_l, sd_ad_l, sb_ad_l = _dot_h("living", h_a5_amide)
    sn_a4_l, sd_a4_l, sb_a4_l = _dot_h("living", h_a4_l)
    sn_a3_l, sd_a3_l, sb_a3_l = _dot_h("living", h_a3_l)
    sn_a2_l, sd_a2_l, sb_a2_l = _dot_h("living", h_a2_l)
    sn_a1_l, sd_a1_l, sb_a1_l = _dot_h("living", h_a1_l)
    z_nat = {pid: 0.0 for pid in ("1vii", "1crn", "1pgb")}
    z_dec = [0.0] * len(inputs["items"])
    z_br = [(0.0, 0.0, 0.0)] * len(breath_cache)

    arms_out: Dict[str, Any] = {
        "baseline": _score_arm(0.0, False, z_nat, z_dec, z_br),
        "replace_burial_living": _score_arm(g_a5_l, True, sn_a5_l, sd_a5_l, sb_a5_l),
        "replace_burial_frozen": _score_arm(g_a5_f, True, sn_a5_f, sd_a5_f, sb_a5_f),
        "h_A5_pro_amine_at_gamma_A5": _score_arm(g_a5_l, True, sn_am_l, sd_am_l, sb_am_l),
        "h_A5_pro_amide_at_gamma_A5": _score_arm(g_a5_l, True, sn_ad_l, sd_ad_l, sb_ad_l),
        "h_A4_at_gamma_A5": _score_arm(g_a5_l, True, sn_a4_l, sd_a4_l, sb_a4_l),
        "h_A3_at_gamma_A5": _score_arm(g_a5_l, True, sn_a3_l, sd_a3_l, sb_a3_l),
        "h_A5_at_gamma_eff_A3": _score_arm(g_a3_l, True, sn_a5_l, sd_a5_l, sb_a5_l),
        "h_A5_pro_amine_at_gamma_eff_A3": _score_arm(g_a3_l, True, sn_am_l, sd_am_l, sb_am_l),
        "h_A5_pro_amide_at_gamma_eff_A3": _score_arm(g_a3_l, True, sn_ad_l, sd_ad_l, sb_ad_l),
        "h_A4_at_gamma_eff_A3": _score_arm(g_a3_l, True, sn_a4_l, sd_a4_l, sb_a4_l),
        "stageA3_h_at_gamma_eff_A3": _score_arm(g_a3_l, True, sn_a3_l, sd_a3_l, sb_a3_l),
        "stageA2_h_at_gamma_eff_A3": _score_arm(g_a3_l, True, sn_a2_l, sd_a2_l, sb_a2_l),
        "stageA_unbalanced_reference": _score_arm(g_stagea, True, sn_a1_l, sd_a1_l, sb_a1_l),
    }

    non_gly = [i for i, aa in enumerate(AA_ORDER_20) if aa != "GLY"]

    def _run_shuffles(gamma_val: float, target_wins: int) -> Dict[str, Any]:
        rows = []
        for sd in SHUFFLE_SEEDS:
            rng = np.random.default_rng(sd)
            perm = rng.permutation(non_gly)
            h_s = h_a5_l.copy()
            for dst, src in zip(non_gly, perm):
                h_s[dst] = h_a5_l[src]
            sn_s, sd_s, sb_s = _dot_h("living", h_s)
            res_s = _score_arm(gamma_val, True, sn_s, sd_s, sb_s)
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

    arms_out["shuffled_h_null_at_gamma_A5"] = _run_shuffles(
        g_a5_l, arms_out["replace_burial_living"]["static_recognition"]["wins_total"]
    )
    arms_out["shuffled_h_null_at_gamma_eff_A3"] = _run_shuffles(
        g_a3_l, arms_out["h_A5_at_gamma_eff_A3"]["static_recognition"]["wins_total"]
    )

    scales_3b = {
        "h_A5_living": h_a5_l,
        "h_A5_pro_amine": h_a5_amine,
        "h_A5_pro_amide": h_a5_amide,
        "h_A4_living": h_a4_l,
        "h_A3_living": h_a3_l,
        "h_A2_living": h_a2_l,
        "h_A_living": h_a1_l,
    }
    atom_liv = b1_stagea["arms"]["living"]
    sc_rad_liv = _get_sc_rad("living")
    panel_3 = _eval_burial_panel(PDB_3_DIR, PANEL_3_PIDS, atom_liv, sc_rad_liv, scales_3b, expected_n_non_gly=54)
    panel_10 = _eval_burial_panel(PDB_10_DIR, PANEL_10_PIDS, atom_liv, sc_rad_liv, scales_3b, expected_n_non_gly=698)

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
                "bb0": bc["bb0"].tolist(), "bb_o": bc["bb_o"].tolist(), "bb_c": bc["bb_c"].tolist(),
                "e_base": bc["e_base"], "e_open": bc["e_open"], "e_close": bc["e_close"],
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
        "schema": "rung31_stageA5_block3_burial_and_transfer_v1_0",
        "arms": arms_out,
        "panel_3pdb": panel_3,
        "panel_10pdb_globular": panel_10,
        "raw": raw_cases,
    }


# =============================================================================
# Pre-Registered Gate Evaluation (E1-E4; strict code = protocol parity)
# =============================================================================

def evaluate_gates(b1: Dict[str, Any], b2: Dict[str, Any], b3: Dict[str, Any]) -> Dict[str, Any]:
    sb = b1["analytical_sphere_benchmarks"]
    c1_sph = all(
        sb[tag]["born_rel_err"] < 0.02 and sb[tag]["onsager_rel_err"] < 0.02 and sb[tag]["kirkwood_rel_err"] < 0.02
        and sb[tag]["min_eig_S"] > 0.01 and sb[tag]["mu_min_raw"] >= -0.55 and sb[tag]["mu_max_raw"] <= 0.55
        for tag in ("oil", "water")
    )
    l1 = b1["by_arm"]["living"]
    imm = l1["two_solvent_immiscibility_iefpcm"]
    c1_imm = (
        imm["H2O_oil_to_water_kcal"] < -2.0 and imm["C6H12_oil_to_water_kcal"] > 3.0
        and imm["H2O_elec_oil_kcal"] <= 0.0 and imm["H2O_elec_water_kcal"] <= imm["H2O_elec_oil_kcal"]
    )
    c1_clr = bool(
        b1["curved_clr_verification"]["water_all_living_lt_frozen"]
        and b1["curved_clr_verification"]["oil_all_living_lt_frozen"]
    )
    gate_e1 = bool(c1_sph and c1_imm and c1_clr)

    dl2 = b2["arms"]["living"]
    qm = b2["ac_pyr_ab_initio"]
    e3 = dl2["max_e3_errors"]
    sp_map = dl2["species"]
    gate_e2 = bool(
        len(sp_map) == 24
        and all(
            s["dG_elec_water_IEF_kcal"] <= 0.0 and s["dG_elec_oil_IEF_kcal"] <= 0.0
            and s["dG_elec_water_IEF_kcal"] <= s["dG_elec_oil_IEF_kcal"] + 1e-12
            and s["water_ief_min_eig_S"] > 1e-4 and s["oil_ief_min_eig_S"] > 1e-4
            and s["water_ief_mu_min"] >= -0.60 and s["water_ief_mu_max"] <= 0.55
            and s["oil_ief_mu_min"] >= -0.60 and s["oil_ief_mu_max"] <= 0.55
            and s["chi_vdW"] == 1 and s["stokes_closure_norm"] < 1e-12
            and s["W_cav_water_kcal"] > 0.0 and s["W_cav_oil_kcal"] > 0.0
            and s["dG_vdW_water_kcal"] < 0.0 and s["dG_vdW_oil_kcal"] < 0.0
            for s in sp_map.values()
        )
        and max(e3["dG_elec_water"], e3["dG_elec_oil"]) < 1e-11
        and dl2["max_mesh_194_vs_386_n14_kcal"] < 0.15
        and dl2["max_mesh_194_vs_386_all24_kcal"] < 0.50
        and qm["scf_converged"] and qm["scf_err_631Gdp"] < 1e-9
        and qm["opt_converged_631G"] and qm["gmax_631G_au"] < 5e-5 and abs(qm["sum_q_esp"]) < 1e-12
        and 0.0 < dl2["gamma_oil_to_water_A5_kcal_per_A2"] < float(b1["gamma_CP_water_kcal_per_A2"])
    )

    rw = dl2["rw1988_neutral14_benchmark"]
    ion = dl2["ionic4_separation"]
    pro_c = dl2["proline_context"]
    gate_e3 = bool(
        rw["spearman_rho"] >= 0.88 and rw["spearman_p"] < 1e-3 and rw["beats_sasa_null"]
        and rw["mae_kcal"] < 2.5 and abs(rw["mean_signed_residual_kcal"]) < 2.0
        and rw["all_hydrophobic8_positive"] and rw["all_hydrophobic8_h_pos"]
        and rw["all_hydrophilic5_negative"] and rw["all_hydrophilic5_h_zero"]
        and ion["all_ions_below_minus20"] and ion["ions_strictly_below_neutrals"] and ion["all_ions_h_zero"]
        and pro_c["pro_pep_less_hydrophobic_than_A4"]
    )

    arms = b3["arms"]
    base = arms["baseline"]
    prim = arms["replace_burial_living"]
    resc = arms["h_A5_at_gamma_eff_A3"]
    sh_a5 = arms["shuffled_h_null_at_gamma_A5"]
    sh_a3 = arms["shuffled_h_null_at_gamma_eff_A3"]
    gate_e4a = bool(
        prim["static_recognition"]["wins_total"] >= 58
        and all(v == 0 for v in prim["static_recognition"]["decoys_below_native"].values())
        and sh_a5["target_strictly_beats_null_int"]
        and resc["static_recognition"]["wins_total"] >= 58
        and all(v == 0 for v in resc["static_recognition"]["decoys_below_native"].values())
        and sh_a3["target_strictly_beats_null_int"]
        and (resc["breathing_tug_of_war"]["extended"]["mean_P_R"] - base["breathing_tug_of_war"]["extended"]["mean_P_R"]) > 0.5
        and resc["breathing_tug_of_war"]["extended"]["mean_P_R"] > resc["breathing_tug_of_war"]["compact"]["mean_P_R"]
    )

    p3 = b3["panel_3pdb"]
    p3_aa = p3["all_atom"]["scales"]["h_A5_living"]
    p3_sp = p3["single_sphere"]["scales"]["h_A5_living"]
    p3_sh = p3["all_atom"]["shuffled_h_null"]
    gate_e4b = bool(
        p3_aa["pooled_spearman_rho"] is not None and p3_sp["pooled_spearman_rho"] is not None
        and p3_aa["pooled_spearman_rho"] > 0.35
        and p3_sh["empirical_perm_p_one_sided"] <= 0.05
        and p3_aa["pooled_spearman_rho"] > p3_sp["pooled_spearman_rho"]
        and all(
            p3_aa["by_pdb"][pid]["spearman_rho"] is not None and p3_aa["by_pdb"][pid]["spearman_rho"] > 0.0
            for pid in PANEL_3_PIDS
        )
    )

    p10 = b3["panel_10pdb_globular"]
    p10_aa = p10["all_atom"]["scales"]["h_A5_living"]
    p10_sp = p10["single_sphere"]["scales"]["h_A5_living"]
    p10_a3 = p10["all_atom"]["scales"]["h_A3_living"]
    p10_sh = p10["all_atom"]["shuffled_h_null"]
    p10_by = [p10_aa["by_pdb"][pid]["spearman_rho"] for pid in PANEL_10_PIDS]
    gate_e4c = bool(
        p10_aa["pooled_spearman_rho"] is not None
        and p10_aa["pooled_partial_spearman_ctrl_size"] is not None
        and p10_sp["pooled_spearman_rho"] is not None
        and p10_a3["pooled_spearman_rho"] is not None
        and p10_aa["pooled_spearman_rho"] >= 0.45
        and p10_sh["empirical_perm_p_one_sided"] <= 0.01
        and p10_aa["pooled_partial_spearman_ctrl_size"] >= 0.35
        and p10_aa["pooled_spearman_rho"] > p10_sp["pooled_spearman_rho"]
        and p10_aa["pooled_spearman_rho"] > p10_a3["pooled_spearman_rho"]
        and all(v is not None and v > 0.20 for v in p10_by)
    )
    gate_e4 = bool(gate_e4a and gate_e4b and gate_e4c)

    return {
        "gate_E1_iefpcm_spheres_immiscibility_clr": gate_e1,
        "gate_E2_unconditional_nonpos_e3_mesh_qm": gate_e2,
        "gate_E3_rw1988_repeat_and_proline_context": gate_e3,
        "gate_E4a_repeat_protein_nonregression": gate_e4a,
        "gate_E4b_3pdb_allatom_intervention": gate_e4b,
        "gate_E4c_blind_10pdb_globular_burial": gate_e4c,
        "gate_E4_protein_burial_and_transfer": gate_e4,
        "diagnostics": {
            "E1_oil_onsager_rel_err": sb["oil"]["onsager_rel_err"],
            "E1_water_kirkwood_rel_err": sb["water"]["kirkwood_rel_err"],
            "E1_H2O_o2w_kcal": imm["H2O_oil_to_water_kcal"],
            "E1_C6H12_o2w_kcal": imm["C6H12_oil_to_water_kcal"],
            "E2_max_elec_oil_kcal": max(s["dG_elec_oil_IEF_kcal"] for s in sp_map.values()),
            "E2_max_elec_water_kcal": max(s["dG_elec_water_IEF_kcal"] for s in sp_map.values()),
            "E2_min_eig_S_all": dl2["min_eig_S_all"],
            "E2_max_e3_err": dl2["max_e3_err_overall"],
            "E2_max_mesh_n14_kcal": dl2["max_mesh_194_vs_386_n14_kcal"],
            "E2_max_mesh_all24_kcal": dl2["max_mesh_194_vs_386_all24_kcal"],
            "E2_gamma_oil_to_water_A5": dl2["gamma_oil_to_water_A5_kcal_per_A2"],
            "E3_rw1988_rho": rw["spearman_rho"],
            "E3_rw1988_mae_kcal": rw["mae_kcal"],
            "E3_rw1988_mean_resid_kcal": rw["mean_signed_residual_kcal"],
            "E3_h_A5_PRO_pep": pro_c["h_A5_PRO_pep"],
            "E3_h_A4_PRO_ref": pro_c["h_A4_PRO_ref"],
            "E4a_primary_wins": prim["static_recognition"]["wins_total"],
            "E4a_primary_shuf_p": sh_a5["empirical_perm_p_one_sided"],
            "E4a_gA3_wins": resc["static_recognition"]["wins_total"],
            "E4a_gA3_dPR_ext": resc["breathing_tug_of_war"]["extended"]["mean_P_R"] - base["breathing_tug_of_war"]["extended"]["mean_P_R"],
            "E4b_3pdb_allatom_rho": p3_aa["pooled_spearman_rho"],
            "E4b_3pdb_sphere_rho": p3_sp["pooled_spearman_rho"],
            "E4b_3pdb_allatom_perm_p": p3_sh["empirical_perm_p_one_sided"],
            "E4b_1le1_allatom_rho": p3_aa["by_pdb"]["1le1"]["spearman_rho"],
            "E4c_10pdb_allatom_rho": p10_aa["pooled_spearman_rho"],
            "E4c_10pdb_allatom_partial": p10_aa["pooled_partial_spearman_ctrl_size"],
            "E4c_10pdb_sphere_rho": p10_sp["pooled_spearman_rho"],
            "E4c_10pdb_a3_allatom_rho": p10_a3["pooled_spearman_rho"],
            "E4c_10pdb_perm_p": p10_sh["empirical_perm_p_one_sided"],
            "E4c_10pdb_min_pdb_rho": min(v for v in p10_by if v is not None) if any(v is not None for v in p10_by) else None,
        },
    }


def run_study(out_dir: Path, allow_dirty: bool = False) -> Dict[str, Any]:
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
        "Tools/DielectricBurialBridge.lean",
        "Tools/dielectric_burial_bridge.py",
        "Tools/check_dielectric_burial_bridge.py",
        "Tools/test_dielectric_burial_bridge.py",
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
        "docs/audits/dielectric-burial-bridge/protocol.md",
        "docs/audits/dielectric-burial-bridge/axioms.txt",
        *sorted(UPSTREAM_PINS.keys()),
    ]
    manifest = {rel: sha256_file(REPO_ROOT / rel) for rel in sorted(set(manifest_files))}
    bundle_sha = sha256_bytes(encode_json(manifest))
    source_obj = {
        "schema": "rung31_stageA5_source_v1_0",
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

    print("[stageA5] Starting Block 1 (IEF-PCM spheres, 2-solvent, CLR)...", file=sys.stderr, flush=True)
    b1 = compute_block1_iefpcm_solvents(b1_stagea, b2_stagea, b1_stagea3, b1_stagea4)
    print("[stageA5] Block 1 done. Starting Block 2 (Ac-Pyr + 24 species IEF-PCM)...", file=sys.stderr, flush=True)
    b2 = compute_block2_iefpcm_aa(b1_stagea, b3_stagea, b4_stagea, b1_stagea3, b1_stagea4, b2_stagea4)
    print("[stageA5] Block 2 done. Starting Block 3 (repeat panel + 13 PDB all-atom burial)...", file=sys.stderr, flush=True)
    b3 = compute_block3_burial_and_transfer(b1_stagea, b4_stagea, b2_stagea2, b2_stagea3, b2_stagea4, b2)
    print("[stageA5] Block 3 done. Writing sealed JSON + SHA-256 outputs...", file=sys.stderr, flush=True)
    gates = evaluate_gates(b1, b2, b3)
    summary = {
        "schema": "rung31_stageA5_summary_v1_0",
        "pre_run_bundle_sha256": bundle_sha,
        "gates": gates,
    }

    # Write all 5 sealed artifacts only after all blocks finish cleanly
    write_sealed_json(out_dir, "source.json", source_obj)
    write_sealed_json(out_dir, "block1_iefpcm_solvents.json", b1)
    write_sealed_json(out_dir, "block2_iefpcm_aa.json", b2)
    write_sealed_json(out_dir, "block3_burial_and_transfer.json", b3)
    write_sealed_json(out_dir, "summary.json", summary)
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description="Rung 31 Stage A.5 Symmetrized IEF-PCM, Peptide-Context Proline & All-Atom Burial Bridge")
    ap.add_argument("--out-dir", type=Path, default=OUT_DOC_DEFAULT)
    ap.add_argument("--allow-dirty", action="store_true")
    args = ap.parse_args()
    summ = run_study(args.out_dir, allow_dirty=args.allow_dirty)
    print(json.dumps(summ, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

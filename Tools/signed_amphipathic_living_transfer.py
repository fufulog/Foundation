#!/usr/bin/env python3
"""
Rung 31 Stage A.7 — Living Curved-Interface CliffordCLR, Signed Per-Atom Amphipathic Transfer
& Geometric Disulfide Protein Bridge (`docs/audits/signed-amphipathic-living-transfer/`).

Zero continuous fitted parameters, zero neural networks, zero empirical rotamer or max-ASA tables,
and zero `SSBOND` header peeking.

Blocks:
  Block 1: Exact living curved-interface `CliffordCLR` water cavity physics (`dK/dt != 0` vs
           frozen static lattice `dK/dt = 0` vs planar `gamma_CP`), exact single-sphere Minkowski
           `R_eff = A_SAS / H_SAS`, RK4 ODE relaxation at molecular curvature `R = 4.0 A`, and
           2-solvent `H2O` / `C6H12` immiscibility using Stage A.6's sealed `QM-SCRF` potentials.
  Block 2: All 24 species (`22` Stage A + `NMA` + `Ac_Pyr`) evaluated under `living_curved_CLR`,
           `planar_flat_wall` (Stage A.6 anchor), and `frozen_static_CLR` (`dK/dt = 0`), plus
           exact zero-parameter per-atom amphipathic surface transfer densities `sigma_a`
           (`kcal/(mol*A^2)`) via topological SES/SAS patch ownership, hydrogen folding, and
           area-weighted symmetry-orbit averaging (`sum_a sigma_a A_heavy(a) == dG_o2w` to `< 1e-13`).
  Block 3A: Upgraded Phase 5 recognition & breathing (`1VII, 1CRN, 1PGB`, `144` decoys, `3` natives,
            `75 x 3` fixed-rotamer / fixed-disulfide breathing states) with clean non-double-counting
            factorial arms (living vs planar vs frozen CLR; geometric CSS vs no-CSS; per-atom apolar
            `sigma_a^+` vs whole-residue; direct physical units vs `gamma_eff_A3`; plus transparent
            diagnostic unified-signed arm subtracting `burial + polar_fwd_sc`).
  Block 3B: Residue-level factorial burial AND per-atom amphipathic / depth-stratified / within-residue
            burial across ALL 4 disjoint PDB panels (`33` PDBs, `2,588` non-GLY):
            `panel_3pdb` (54), `panel_10pdb_a5` (698), `panel_10pdb_a6` (858), and BRAND-NEW
            strictly blind `panel_10pdb_blind_a7` (978 non-GLY, 10/10 monomeric globular, 0 missing, 0 ligands).
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
from statistics import fmean
import subprocess
import sys
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.special import i0, i1
from scipy.stats import binomtest, spearmanr

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
LP_DIR = REPO_ROOT / "experiments" / "lattice_physics"
for _p in (str(TOOLS_DIR), str(LP_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import amino_chemistry as ac
import dielectric_burial_bridge as dbb
import hydration_zero_point as hzp
import oil_water_transfer as owt
import smooth_dielectric_allatom as sda

T_PHYS_K = hzp.T_PHYS_K
KB_KCAL_PER_MOL_K = hzp.KB_KCAL_PER_MOL_K
BOHR_TO_ANG = hzp.BOHR_TO_ANG
HA_TO_KCAL = sda.HA_TO_KCAL
KCAL_A2_TO_MN_M = 694.77
AA_ORDER_20 = list(sda.AA_ORDER_20)
AA_TO_CODE = dict(sda.AA_TO_CODE)
SHUFFLE_SEEDS_A7 = list(range(3401, 3601))  # 200 fresh deterministic seeds for Stage A.7

STAGEA_DOC = REPO_ROOT / "docs" / "audits" / "amino-chemistry"
STAGEA2_DOC = REPO_ROOT / "docs" / "audits" / "whole-shell-hydration"
STAGEA3_DOC = REPO_ROOT / "docs" / "audits" / "hydration-zero-point"
STAGEA4_DOC = REPO_ROOT / "docs" / "audits" / "oil-water-transfer"
STAGEA5_DOC = REPO_ROOT / "docs" / "audits" / "dielectric-burial-bridge"
STAGEA6_DOC = REPO_ROOT / "docs" / "audits" / "smooth-dielectric-allatom-bridge"
HYD_DOC = REPO_ROOT / "docs" / "audits" / "hydration-shell"
PDB_3_DIR = LP_DIR / "data" / "pdb_rung30_v1"
PDB_10_A5_DIR = LP_DIR / "data" / "pdb_stageA5_globular_v1"
PDB_10_A6_DIR = LP_DIR / "data" / "pdb_stageA6_blind10_v1"
PDB_10_A7_DIR = LP_DIR / "data" / "pdb_stageA7_blind10_v1"
OUT_DOC_DEFAULT = REPO_ROOT / "docs" / "audits" / "signed-amphipathic-living-transfer"

PANEL_3_PIDS = sda.PANEL_3_PIDS
PANEL_10_A5_PIDS = sda.PANEL_10_A5_PIDS
PANEL_10_A6_PIDS = sda.PANEL_10_A6_PIDS
PANEL_10_A7_PIDS = ("1aps", "1e2b", "1hka", "1ifb", "1imq", "1k0s", "1kf5", "1nkl", "1uoy", "4pti")
E3_SPECIES = ("ALA", "PHE", "TRP", "ASN", "LYS", "ASP")

RW1988_NEUTRAL14_KCAL = dict(owt.RW1988_NEUTRAL14_KCAL)
HYDROPHOBIC8_RW = owt.HYDROPHOBIC8_RW
HYDROPHILIC5_RW = owt.HYDROPHILIC5_RW
IONIC_4 = owt.IONIC_4
ALKANES_4 = owt.ALKANES_4
DISULFIDE_SG_CUT_ANG = 2.50
DISULFIDE_CB_CUT_ANG = 4.80

# Exact 55 immutable pinned upstream inputs (40 from Stage A.6 + 5 sealed Stage A.6 JSONs + 10 blind Stage A.7 PDBs)
UPSTREAM_PINS: Dict[str, str] = {
    **sda.UPSTREAM_PINS,
    "docs/audits/smooth-dielectric-allatom-bridge/block1_ses_scrf_solvents.json":
        "96ea0d19e5e8779c7fbf70c6636aae1eaa570a0536cb2872c3c483371a74af8d",
    "docs/audits/smooth-dielectric-allatom-bridge/block2_ses_qm_scrf.json":
        "8ed0b05a867f7d6d5afb40a6cb7647e209aa81c1f250664c5f4080f5560f9885",
    "docs/audits/smooth-dielectric-allatom-bridge/block3_allatom_transfer.json":
        "1f2d8df9e2fae98ed5870a405eddebe9805d643ebe34df71d71df7ffb79898e4",
    "docs/audits/smooth-dielectric-allatom-bridge/summary.json":
        "7b1deaf35e0613cd7f2119478f4cd60e858c94f0041d52f8e8e81262a5ff14c4",
    "docs/audits/smooth-dielectric-allatom-bridge/source.json":
        "a6f6f930ac689e8a5610dd864d05274139f8478723113f9067d898aa0e15f382",
    "experiments/lattice_physics/data/pdb_stageA7_blind10_v1/pdb_00001aps.pdb.gz":
        "7dfc5d4fc6afe7fac3b757e47cb41fc5cbf0873a27b9496e5901121bd1823e90",
    "experiments/lattice_physics/data/pdb_stageA7_blind10_v1/pdb_00001e2b.pdb.gz":
        "0073f098034d21bcc1231b8e0b59f6ef91081ca7b00c0b001094470060e57911",
    "experiments/lattice_physics/data/pdb_stageA7_blind10_v1/pdb_00001hka.pdb.gz":
        "0aa0c8b572f22bad0b3b9478cc78a1095a19b2e8be11118debd8dff5363de748",
    "experiments/lattice_physics/data/pdb_stageA7_blind10_v1/pdb_00001ifb.pdb.gz":
        "307fd39be6bb4a0ff67a6c255d8b3962dd33ad3e580127b8fc7fef32c9149876",
    "experiments/lattice_physics/data/pdb_stageA7_blind10_v1/pdb_00001imq.pdb.gz":
        "cbeca7471d52d3a2169837b1d9a980d7bb263bc4b036ce25809d1b2037c5932e",
    "experiments/lattice_physics/data/pdb_stageA7_blind10_v1/pdb_00001k0s.pdb.gz":
        "6954f2ce43a25ba8fa678b7b7c8f9238db4e2151d3640e6ee1f7cdd23b5b66fb",
    "experiments/lattice_physics/data/pdb_stageA7_blind10_v1/pdb_00001kf5.pdb.gz":
        "feb5739e156bba12468eddda36c9fe4d94462760ee4fc0f9327757d89765d433",
    "experiments/lattice_physics/data/pdb_stageA7_blind10_v1/pdb_00001nkl.pdb.gz":
        "970cf6535be7caed19edb01ba924e35a4d7b5e9891dcc533c3607aacd33d2753",
    "experiments/lattice_physics/data/pdb_stageA7_blind10_v1/pdb_00001uoy.pdb.gz":
        "5cb40b742ed8fa6bfd4d60549c6318405cc707a8113710212c04f9f4e601bebe",
    "experiments/lattice_physics/data/pdb_stageA7_blind10_v1/pdb_00004pti.pdb.gz":
        "673a83165c106a3b7100c601f88bcf13fc7a8a8c2337ba6ea90925c3050ec151",
}

# Exact side-chain heavy-atom names matching sda.build_sidechain_heavy_atoms order 1-to-1
SC_ATOM_NAMES: Dict[str, Tuple[str, ...]] = {
    "GLY": (),
    "ALA": ("CB",),
    "PRO": ("CB", "CG", "CD"),
    "SER": ("CB", "OG"),
    "CYS": ("CB", "SG"),
    "CSS": ("CB", "SG"),
    "VAL": ("CB", "CG1", "CG2"),
    "THR": ("CB", "OG1", "CG2"),
    "ILE": ("CB", "CG1", "CG2", "CD1"),
    "LEU": ("CB", "CG", "CD1", "CD2"),
    "MET": ("CB", "CG", "SD", "CE"),
    "ASP": ("CB", "CG", "OD1", "OD2"),
    "ASN": ("CB", "CG", "OD1", "ND2"),
    "GLU": ("CB", "CG", "CD", "OE1", "OE2"),
    "GLN": ("CB", "CG", "CD", "OE1", "NE2"),
    "LYS": ("CB", "CG", "CD", "CE", "NZ"),
    "ARG": ("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
    "PHE": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "TYR": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"),
    "HIS": ("CB", "CG", "ND1", "CE1", "NE2", "CD2"),
    "TRP": ("CB", "CG", "CD1", "NE1", "CE2", "CD2", "CZ2", "CH2", "CZ3", "CE3"),
}

# Shortest covalent bond distance from CA in the side-chain heavy-atom graph (matches Greek tier)
_TIER_TO_DEPTH = {"B": 1, "G": 2, "D": 3, "E": 4, "Z": 5, "H": 6}


def atom_covalent_depth(atom_name: str) -> int:
    assert len(atom_name) >= 2 and atom_name[1] in _TIER_TO_DEPTH, f"Unexpected side-chain atom name {atom_name}"
    return _TIER_TO_DEPTH[atom_name[1]]


# Exact 1-to-1 mapping from Stage A Block 4 analog heavy-atom order -> PDB side-chain atom names
# Verified directly against covalent bond graphs of `block4_amino_acids.json`.
ANALOG_HEAVY_TO_PDB: Dict[str, Tuple[str, ...]] = {
    "ALA": ("CB",),
    "ARG": ("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
    "ASN": ("CB", "CG", "OD1", "ND2"),
    "ASP": ("CB", "CG", "OD1", "OD2"),
    "CSS": ("CB", "SG", "SG", "CB"),  # C2-symmetric CH3-S-S-CH3 -> 2 half-cystines (CB, SG)
    "CYS": ("CB", "SG"),
    "GLN": ("CB", "CG", "CD", "OE1", "NE2"),
    "GLU": ("CB", "CG", "CD", "OE1", "OE2"),
    "HIS": ("CG", "CD2", "NE2", "CE1", "ND1", "CB"),
    "ILE": ("CG2", "CB", "CG1", "CD1"),  # n-butane C0(CH3)-C1(CH2)-C2(CH2)-C3(CH3)
    "LEU": ("CG", "CB", "CD1", "CD2"),   # isobutane C0(CH)-C1,C2,C3(CH3)
    "LYS": ("CB", "CG", "CD", "CE", "NZ"),
    "MET": ("CE", "SD", "CG", "CB"),     # ethyl_methyl_sulfide C0(CH3)-S1-C2(CH2)-C3(CH3)
    "PHE": ("CG", "CD1", "CE1", "CZ", "CE2", "CD2", "CB"),
    "SER": ("CB", "OG"),
    "THR": ("CG2", "CB", "OG1"),         # ethanol C0(CH3)-C1(CH2)-O2(OH)
    "TRP": ("CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3", "CG", "CD1", "NE1", "CB"),
    "TYR": ("CG", "CD1", "CE1", "CZ", "CE2", "CD2", "CB", "OH"),
    "VAL": ("CG1", "CB", "CG2"),         # propane C0(CH3)-C1(CH2)-C2(CH3)
}

# Chemically equivalent heavy-atom symmetry orbits (guarantees 100% invariance to PDB flip conventions)
SYMMETRY_ORBITS: Dict[str, Tuple[Tuple[str, ...], ...]] = {
    "ALA": (("CB",),),
    "ARG": (("CB",), ("CG",), ("CD",), ("NE",), ("CZ",), ("NH1", "NH2")),
    "ASN": (("CB",), ("CG",), ("OD1",), ("ND2",)),
    "ASP": (("CB",), ("CG",), ("OD1", "OD2")),
    "CSS": (("CB",), ("SG",)),  # both C's -> CB, both S's -> SG
    "CYS": (("CB",), ("SG",)),
    "GLN": (("CB",), ("CG",), ("CD",), ("OE1",), ("NE2",)),
    "GLU": (("CB",), ("CG",), ("CD",), ("OE1", "OE2")),
    "HIS": (("CB",), ("CG",), ("ND1",), ("CE1",), ("NE2",), ("CD2",)),
    "ILE": (("CB", "CG1"), ("CG2", "CD1")),
    "LEU": (("CG",), ("CB", "CD1", "CD2")),
    "LYS": (("CB",), ("CG",), ("CD",), ("CE",), ("NZ",)),
    "MET": (("CB",), ("CG",), ("SD",), ("CE",)),
    "PHE": (("CB",), ("CG",), ("CD1", "CD2"), ("CE1", "CE2"), ("CZ",)),
    "PRO": (("CB", "CG", "CD"),),
    "SER": (("CB",), ("OG",)),
    "THR": (("CB",), ("OG1",), ("CG2",)),
    "TRP": (("CB",), ("CG",), ("CD1",), ("NE1",), ("CE2",), ("CD2",), ("CZ2",), ("CH2",), ("CZ3",), ("CE3",)),
    "TYR": (("CB",), ("CG",), ("CD1", "CD2"), ("CE1", "CE2"), ("CZ",), ("OH",)),
    "VAL": (("CB",), ("CG1", "CG2")),
}


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(p: Path) -> str:
    return sha256_bytes(p.read_bytes())


def encode_json(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def write_sealed_json(out_dir: Path, name: str, obj: Any) -> str:
    raw = encode_json(obj)
    digest = sha256_bytes(raw)
    (out_dir / name).write_bytes(raw)
    (out_dir / f"{name}.sha256").write_text(f"{digest}  {name}\n", encoding="utf-8")
    return digest


def git_info() -> Dict[str, Any]:
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True).strip()
    branch = subprocess.check_output(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=REPO_ROOT, text=True).strip()
    dirty = bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=REPO_ROOT, text=True).strip())
    return {"head": head, "branch": branch, "dirty": dirty}


# =============================================================================
# Core Physics 1: Living Curved-Interface CliffordCLR Water Cavity Law
# =============================================================================

def curved_clr_water_tension(
    r_eff_ang: float,
    r_oo: float,
    gamma_cp: float,
    r_bulk: float,
    c_bulk: float,
    k_bulk: float,
    v_bulk: float,
    mode: str,
) -> Dict[str, float]:
    """Exact zero-parameter curved-interface CliffordCLR water surface tension:
      mode == 'planar': flat-wall limit gamma_CP (Stage A.6 anchor)
      mode == 'living': dK/dt != 0 equilibrium K_eq(c_loc(R_eff))
      mode == 'frozen': dK/dt == 0 static lattice K_wall == K_bulk.
    """
    if mode == "planar":
        return {
            "f_block": 0.5,
            "c_local": 0.75 * c_bulk,
            "K_wall": 0.0,
            "V_local": 0.0,
            "gamma_ratio": 1.0,
            "gamma_kcal_per_A2": float(gamma_cp),
        }
    f_blk = 0.5 * max(0.0, 1.0 - r_oo / (2.0 * float(r_eff_ang)))
    c_loc = c_bulk * (1.0 - 0.5 * f_blk)
    if mode == "living":
        k_wall = float(hzp._solve_clr_eq(c_loc, r_bulk))
    elif mode == "frozen":
        k_wall = float(k_bulk)
    else:
        raise ValueError(f"Unknown curved CLR mode: {mode}")
    v_loc = float(hzp._clr_V(k_wall, c_loc, r_bulk))
    ratio = (v_loc - v_bulk) / (-v_bulk)
    return {
        "f_block": float(f_blk),
        "c_local": float(c_loc),
        "K_wall": float(k_wall),
        "V_local": float(v_loc),
        "gamma_ratio": float(ratio),
        "gamma_kcal_per_A2": float(gamma_cp * ratio),
    }


# =============================================================================
# Core Physics 2: Exact Per-Atom Minkowski (A_i, H_i) & Topological SES Ownership
# =============================================================================

def exact_per_atom_minkowski_A_H(xyz: np.ndarray, rad: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Exact analytical per-atom exposed surface area A_i and mean curvature H_i = H_sph_i + H_seam_i
    matching `owt.exact_union_minkowski_V_A_H` identically (`sum A_i == A_tot`, `sum H_i == H_tot` < 1e-12)."""
    xyz = np.asarray(xyz, dtype=np.float64)
    rad = np.asarray(rad, dtype=np.float64)
    n = len(rad)
    two_pi = 2.0 * math.pi
    A_i = np.zeros(n, dtype=np.float64)
    H_i = np.zeros(n, dtype=np.float64)

    for i in range(n):
        Ri = float(rad[i])
        ci = xyz[i]
        d_vec = xyz - ci
        dists = np.linalg.norm(d_vec, axis=1)
        cov = False
        nbrs = []
        for j in range(n):
            if j == i:
                continue
            d, Rj = float(dists[j]), float(rad[j])
            if d + Ri <= Rj + 1e-13:
                cov = True
                break
            if d < Ri + Rj - 1e-13 and d + Rj > Ri + 1e-13:
                c_ij = (Ri * Ri + d * d - Rj * Rj) / (2.0 * Ri * d)
                nbrs.append((d_vec[j] / d, max(-1.0, min(1.0, c_ij)), Rj, d))
        if cov:
            continue
        if not nbrs:
            A_i[i] = 4.0 * math.pi * Ri * Ri
            H_i[i] = 4.0 * math.pi * Ri
            continue
        U = np.array([x[0] for x in nbrs], dtype=np.float64)
        CA = np.array([x[1] for x in nbrs], dtype=np.float64)
        SA = np.sqrt(np.maximum(0.0, 1.0 - CA * CA))
        rn = np.array([x[2] for x in nbrs], dtype=np.float64)
        dd = np.array([x[3] for x in nbrs], dtype=np.float64)
        m = len(nbrs)

        best_gap = -1.0
        N_pole = U[0].copy()
        for q_i in range(m):
            gap = float(np.min(np.abs(U @ U[q_i] - CA)))
            if gap > best_gap:
                best_gap, N_pole = gap, U[q_i].copy()
        if best_gap < 0.15:
            for q_i in range(m):
                u0 = U[q_i]
                rf = np.array([1.0, 0.0, 0.0]) if abs(u0[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
                e1 = np.cross(u0, rf); e1 /= np.linalg.norm(e1); e2 = np.cross(u0, e1)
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
        h_seam = 0.0
        for j in range(m):
            aj, bj, rj, sj = float(a[j]), float(b_c[j]), float(rho[j]), float(SA[j])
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
                    p = math.atan2(bk - bj, ak - aj); lo, hi = p + g, p - g + two_pi
                lo_m, span = lo % two_pi, hi - lo
                if span >= two_pi - 1e-13:
                    fb = True; break
                if span <= 1e-13:
                    continue
                if lo_m + span <= two_pi:
                    blocked.append((lo_m, lo_m + span))
                else:
                    blocked.append((lo_m, two_pi)); blocked.append((0.0, lo_m + span - two_pi))
            if fb:
                continue
            sgn = 1.0 if is_outer[j] else -1.0
            beta = math.acos(max(-1.0, min(1.0, (Ri * Ri + float(rn[j]) ** 2 - float(dd[j]) ** 2) / (2.0 * Ri * float(rn[j])))))
            if not blocked:
                da, dl = hzp._stereo_arc_solid_and_len(aj, bj, rj, sj, 0.0, two_pi)
                om += sgn * da
                h_seam -= 0.25 * beta * Ri * dl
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
                    h_seam -= 0.25 * beta * Ri * dl
                cur = max(cur, hi)
            if cur < two_pi - 1e-13:
                da, dl = hzp._stereo_arc_solid_and_len(aj, bj, rj, sj, cur, two_pi)
                om += sgn * da
                h_seam -= 0.25 * beta * Ri * dl
        om = max(0.0, min(4.0 * math.pi, om))
        A_i[i] = Ri * Ri * om
        H_i[i] = Ri * om + h_seam
    return A_i, H_i


def build_ses_with_owners(
    centers: np.ndarray,
    radii: np.ndarray,
    r_probe: float,
    chg_xyz: Optional[np.ndarray] = None,
    n_pts: int = 194,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, List[Tuple[int, ...]]]:
    """Exact bit-for-bit twin of `sda.build_ses_watertight` that additionally records each
    tessera's exact topological parent atom(s): (i,) for contact, clique for concave, (i,j) for torus."""
    C = np.asarray(centers, dtype=np.float64)
    R = np.asarray(radii, dtype=np.float64)
    assert r_probe > 0.0
    n = len(R)
    if n_pts == 194:
        fp, fw, gp, gw = sda.FIB_194, np.full(194, 1.0 / 194.0), sda.GL_192_D, sda.GL_192_W
        na_max, nsub_max = 4, 3
    elif n_pts == 386:
        fp, fw, gp, gw = sda.FIB_386, np.full(386, 1.0 / 386.0), sda.GL_384_D, sda.GL_384_W
        na_max, nsub_max = 6, 4
    else:
        raise ValueError(f"Unsupported n_pts={n_pts}")

    if n == 1:
        ci = C[0]
        Ri = float(R[0])
        Xq = C if chg_xyz is None else np.asarray(chg_xyz, dtype=np.float64)
        Q, is_col = sda._single_sphere_frame(ci, Xq)
        bd, bw = (gp, gw) if is_col else (fp, fw)
        nrm = bd @ Q.T
        W_out = (4.0 * math.pi * Ri * Ri) * bw
        return ci[None, :] + Ri * nrm, nrm, W_out, [(0,)] * len(W_out)

    Rs = R + r_probe
    ds = math.sqrt(4.0 * math.pi / float(n_pts)) * r_probe
    A_tgt = ds * ds
    TWO_PI = 2.0 * math.pi
    EPS_TANG = 1e-6
    EPS_CLUST = 5e-4
    pts_l: List[np.ndarray] = []
    nrm_l: List[np.ndarray] = []
    w_l: List[np.ndarray] = []
    owners: List[Tuple[int, ...]] = []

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
            k_keep = int(np.sum(keep))
            pts_l.append(ci[None, :] + Ri * nrm[keep])
            nrm_l.append(nrm[keep])
            w_l.append((4.0 * math.pi * Ri * Ri) * bw[keep])
            owners.extend([(i,)] * k_keep)

    # 2. Analytical exposed torus arcs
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
                if sda._min_dist2_to_arc(p, ttc, trt, te1, te2, tu, ph_lo, ph_hi, isf) < rp2_trim:
                    return True
        return False

    # 4. Tile clustered concave spherical polygons
    for c_idx, (yc, atoms_c) in enumerate(clusters):
        atoms_c_set = set(atoms_c)
        clique_t = tuple(atoms_c)
        v_raw = [(C[a] - yc) / float(np.linalg.norm(C[a] - yc)) for a in atoms_c]
        v_poly = sda._order_convex_spherical_polygon(v_raw)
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
            owners.extend([clique_t] * len(tp_p))

    # 5. Tile exposed toroidal saddle patches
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
            owners.extend([(i, j)] * len(tp_p))

    P = np.vstack(pts_l)
    N = np.vstack(nrm_l)
    W = np.concatenate(w_l)
    assert len(owners) == len(W)
    return P, N, W, owners


def build_union_spheres_with_owners(
    centers: np.ndarray,
    radii: np.ndarray,
    chg_xyz: Optional[np.ndarray] = None,
    n_pts: int = 194,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, List[Tuple[int, ...]]]:
    """Exact bit-for-bit twin of `sda.build_union_spheres_surface` with exact atom ownership."""
    C = np.asarray(centers, dtype=np.float64)
    R = np.asarray(radii, dtype=np.float64)
    Xq = C if chg_xyz is None else np.asarray(chg_xyz, dtype=np.float64)
    if n_pts == 194:
        fp, fw, gp, gw = sda.FIB_194, np.full(194, 1.0 / 194.0), sda.GL_192_D, sda.GL_192_W
    elif n_pts == 386:
        fp, fw, gp, gw = sda.FIB_386, np.full(386, 1.0 / 386.0), sda.GL_384_D, sda.GL_384_W
    else:
        raise ValueError(f"Unsupported n_pts={n_pts}")
    n = len(R)
    pts_l, nrm_l, w_l = [], [], []
    owners: List[Tuple[int, ...]] = []
    for i in range(n):
        Ri = float(R[i])
        ci = C[i]
        if n == 1:
            Q, is_col = sda._single_sphere_frame(ci, Xq)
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
            k_keep = int(np.sum(keep))
            pts_l.append(cand[keep])
            nrm_l.append(nrm[keep])
            w_l.append((4.0 * math.pi * Ri * Ri) * bw[keep])
            owners.extend([(i,)] * k_keep)
    P = np.vstack(pts_l)
    N = np.vstack(nrm_l)
    W = np.concatenate(w_l)
    assert len(owners) == len(W)
    return P, N, W, owners


def _accumulate_by_owners(vals: np.ndarray, owners: Sequence[Tuple[int, ...]], n_atoms: int) -> np.ndarray:
    out = np.zeros(n_atoms, dtype=np.float64)
    for m, own in enumerate(owners):
        share = float(vals[m]) / float(len(own))
        for idx in own:
            out[idx] += share
    return out


# =============================================================================
# Core Physics 3: Named Heavy-Atom PDB Parser, Geometric Disulfides & Per-Atom SASA
# =============================================================================

def parse_pdb_named_heavy(
    pdb_gz_path: Path,
) -> Tuple[str, List[str], np.ndarray, np.ndarray, List[List[Tuple[str, str, np.ndarray]]]]:
    """Deterministic parser for Model 1, primary single chain, altloc ''/'A' heavy atoms.
    Returns (chain_id, seq_names, aa_codes, bb_array[N,4,3], sc_named_per_res[N]),
    where each side-chain atom is `(atom_name, elem, xyz)`. Excludes H and terminal OXT."""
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
                elem = "".join(ch for ch in an if ch.isalpha())[:1].upper()
            if elem in ("H", "D") or an == "OXT":
                continue
            resn = line[17:20].strip()
            if resn not in AA_TO_CODE:
                continue
            ch = line[21].strip() or "A"
            resseq = int(line[22:26])
            icode = line[26].strip()
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            chains.setdefault(ch, {}).setdefault((resseq, icode, resn), {}).setdefault(an, (elem, xyz))

    best_ch = sorted(chains.keys(), key=lambda c: (-len(chains[c]), c))[0]
    res_map = chains[best_ch]
    seq_names: List[str] = []
    aa_codes: List[int] = []
    bb_list: List[np.ndarray] = []
    sc_named: List[List[Tuple[str, str, np.ndarray]]] = []

    for rkey in sorted(res_map.keys(), key=lambda k: (k[0], k[1])):
        resn = rkey[2]
        ad = res_map[rkey]
        if not all(k in ad for k in ("N", "CA", "C", "O")):
            continue
        seq_names.append(resn)
        aa_codes.append(AA_TO_CODE[resn])
        bb_list.append(np.array([ad[k][1] for k in ("N", "CA", "C", "O")], dtype=np.float64))
        expected = SC_ATOM_NAMES[resn]
        sc_items: List[Tuple[str, str, np.ndarray]] = []
        # Normalize legacy PDB ILE CD -> CD1 if needed
        ad_norm = dict(ad)
        if resn == "ILE" and "CD1" not in ad_norm and "CD" in ad_norm:
            ad_norm["CD1"] = ad_norm["CD"]
        for an in expected:
            assert an in ad_norm, f"Missing expected heavy atom {an} in {pdb_gz_path.name} {resn} {rkey}"
            el, pt = ad_norm[an]
            sc_items.append((an, el, np.array(pt, dtype=np.float64)))
        sc_named.append(sc_items)

    return best_ch, seq_names, np.asarray(aa_codes, dtype=np.int32), np.asarray(bb_list, dtype=np.float64), sc_named


def detect_disulfides_crystal(
    seq_names: Sequence[str],
    sc_named: Sequence[Sequence[Tuple[str, str, np.ndarray]]],
    sg_cut: float = DISULFIDE_SG_CUT_ANG,
) -> List[Tuple[int, int, float]]:
    """Purely geometric greedy 1-to-1 disulfide detection on deposited reference coordinates (`SG-SG < 2.50 A`).
    Zero `SSBOND` header peeking, strictly `E(3)`-invariant."""
    cys_sg: List[Tuple[int, np.ndarray]] = []
    for i, aa in enumerate(seq_names):
        if aa == "CYS":
            sg = [pt for an, _, pt in sc_named[i] if an == "SG"]
            if sg:
                cys_sg.append((i, sg[0]))
    cand: List[Tuple[float, int, int]] = []
    for a in range(len(cys_sg)):
        ia, pa = cys_sg[a]
        for b in range(a + 1, len(cys_sg)):
            ib, pb = cys_sg[b]
            if abs(ia - ib) < 2:
                continue
            d = float(np.linalg.norm(pa - pb))
            if d < sg_cut:
                cand.append((d, min(ia, ib), max(ia, ib)))
    cand.sort(key=lambda x: (x[0], x[1], x[2]))
    used = set()
    pairs: List[Tuple[int, int, float]] = []
    for d, i, j in cand:
        if i not in used and j not in used:
            used.add(i); used.add(j)
            pairs.append((i, j, d))
    return pairs


def detect_disulfides_backbone(
    seq_names: Sequence[str],
    bb_arr: np.ndarray,
    sg_cut: float = DISULFIDE_SG_CUT_ANG,
    cb_cut: float = DISULFIDE_CB_CUT_ANG,
) -> List[Tuple[int, int, float]]:
    """Purely backbone-geometric greedy 1-to-1 disulfide detection for rebuilt/decoy conformations
    where the untouched steric packer repels non-bonded S-S pairs: `CB-CB < 4.80 A` and
    `min_{chi1_i, chi1_j in staggered} ||SG_i - SG_j|| < 2.50 A`. Strictly `SE(3)`-invariant."""
    cys_data: List[Tuple[int, np.ndarray, List[np.ndarray]]] = []
    for i, aa in enumerate(seq_names):
        if aa == "CYS":
            N, CA, C = bb_arr[i, 0], bb_arr[i, 1], bb_arr[i, 2]
            cb = sda._place_tetrahedral_cb(N, CA, C)
            sgs = [sda.build_sidechain_heavy_atoms("CYS", N, CA, C, rp)[1][1] for rp in sda.CANONICAL_ROTAMERS["CYS"]]
            cys_data.append((i, cb, sgs))
    cand: List[Tuple[float, int, int]] = []
    for a in range(len(cys_data)):
        ia, cba, sgsa = cys_data[a]
        for b in range(a + 1, len(cys_data)):
            ib, cbb, sgsb = cys_data[b]
            if abs(ia - ib) < 2:
                continue
            if float(np.linalg.norm(cba - cbb)) >= cb_cut:
                continue
            d_min = min(float(np.linalg.norm(pa - pb)) for pa in sgsa for pb in sgsb)
            if d_min < sg_cut:
                cand.append((d_min, min(ia, ib), max(ia, ib)))
    cand.sort(key=lambda x: (x[0], x[1], x[2]))
    used = set()
    pairs: List[Tuple[int, int, float]] = []
    for d, i, j in cand:
        if i not in used and j not in used:
            used.add(i); used.add(j)
            pairs.append((i, j, d))
    return pairs


def compute_per_atom_exposed_and_self_sasa(
    seq_names: Sequence[str],
    bb_arr: np.ndarray,
    sc_named: Sequence[Sequence[Tuple[str, str, np.ndarray]]],
    el_by_sym: Dict[str, Dict[str, Any]],
    r_w: float,
) -> Tuple[List[List[float]], List[List[float]]]:
    """Compute exact analytical per-heavy-atom exposed SASA in the folded protein and in the
    isolated residue (backbone N,CA,C,O + own side chain) using `ac.exact_exposed_solid_angle_nbrs`,
    matching `dbb.per_residue_all_atom_burial` identically (`< 1e-13`)."""
    rv_map = {s: float(el_by_sym[s]["R_vdW_ang"]) + float(r_w) for s in ("N", "C", "O", "S")}
    n_res = len(seq_names)
    all_pts: List[np.ndarray] = []
    all_rad: List[float] = []
    res_sc_indices: List[List[int]] = []

    for i in range(n_res):
        for b_idx, sym in enumerate(("N", "C", "C", "O")):
            all_pts.append(bb_arr[i, b_idx])
            all_rad.append(rv_map[sym])
        idxs: List[int] = []
        for _, el, pt in sc_named[i]:
            idxs.append(len(all_pts))
            all_pts.append(pt)
            all_rad.append(rv_map[el])
        res_sc_indices.append(idxs)

    P_all = np.asarray(all_pts, dtype=np.float64)
    R_all = np.asarray(all_rad, dtype=np.float64)
    all_idx = np.arange(len(R_all))

    folded_out: List[List[float]] = []
    self_out: List[List[float]] = []

    for i in range(n_res):
        idxs = res_sc_indices[i]
        if not idxs:
            folded_out.append([])
            self_out.append([])
            continue
        loc_pts = np.vstack([bb_arr[i]] + [pt[None, :] for _, _, pt in sc_named[i]])
        loc_rad = np.array([rv_map["N"], rv_map["C"], rv_map["C"], rv_map["O"]] + [rv_map[el] for _, el, _ in sc_named[i]], dtype=np.float64)
        loc_idx = np.arange(len(loc_rad))

        f_list: List[float] = []
        s_list: List[float] = []
        for k_local, g_idx in enumerate(idxs):
            Ri = float(R_all[g_idx])
            ci = P_all[g_idx]
            ds = np.linalg.norm(P_all - ci[None, :], axis=1)
            nbr_f = np.flatnonzero((ds < (Ri + R_all)) & (all_idx != g_idx))
            om_f = ac.exact_exposed_solid_angle_nbrs(ci, Ri, P_all[nbr_f], R_all[nbr_f])
            f_list.append(float(Ri * Ri * om_f))

            j_loc = 4 + k_local
            ds_s = np.linalg.norm(loc_pts - ci[None, :], axis=1)
            nbr_s = np.flatnonzero((ds_s < (Ri + loc_rad)) & (loc_idx != j_loc))
            om_s = ac.exact_exposed_solid_angle_nbrs(ci, Ri, loc_pts[nbr_s], loc_rad[nbr_s])
            s_list.append(float(Ri * Ri * om_s))

        folded_out.append(f_list)
        self_out.append(s_list)

    return folded_out, self_out


def partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> Optional[float]:
    """Rank-residualized partial Spearman correlation of x and y controlling for z."""
    if len(x) < 4 or np.std(x) < 1e-14 or np.std(y) < 1e-14:
        return None
    from scipy.stats import rankdata
    rx = rankdata(x); ry = rankdata(y); rz = rankdata(z)
    rx = rx - np.mean(rx); ry = ry - np.mean(ry); rz = rz - np.mean(rz)
    denom = float(np.dot(rz, rz))
    if denom > 1e-14:
        rx = rx - (float(np.dot(rx, rz)) / denom) * rz
        ry = ry - (float(np.dot(ry, rz)) / denom) * rz
    nx = float(np.linalg.norm(rx)); ny = float(np.linalg.norm(ry))
    if nx < 1e-14 or ny < 1e-14:
        return None
    return float(np.dot(rx, ry) / (nx * ny))


def safe_spearman(x: Sequence[float], y: Sequence[float]) -> Tuple[Optional[float], Optional[float]]:
    xa = np.asarray(x, dtype=np.float64); ya = np.asarray(y, dtype=np.float64)
    if len(xa) < 3 or np.std(xa) < 1e-14 or np.std(ya) < 1e-14:
        return None, None
    r, p = spearmanr(xa, ya)
    return float(r), float(p)


# =============================================================================
# Block 1: Living Curved-Interface CliffordCLR Sphere, ODE & 2-Solvent Verification
# =============================================================================

def compute_block1_living_curved_clr(
    b1_a: Dict[str, Any], b2_a: Dict[str, Any],
    b1_a3: Dict[str, Any], b1_a4: Dict[str, Any], b1_a6: Dict[str, Any],
) -> Dict[str, Any]:
    r_oo = float(b1_a3["R_OO_polished_ang"])
    r_crit = 2.5 * r_oo
    gamma_cp = float(b1_a3["gamma_CP_kcal_per_A2"])
    cw = b1_a3["living_water_clr_CP"]
    r_bulk = float(cw["r_bulk"]); c_bulk = float(cw["c_bulk"])
    k_bulk = float(cw["K_bulk"]); v_bulk = float(cw["V_bulk"])
    lam_w_cp = float(cw["Lambda_w_CP_kcal"])

    a3_arm = b1_a3["by_arm"]["living"]
    a4_arm = b1_a4["by_arm"]["living"]
    el_liv = {v["symbol"]: v for v in b1_a["arms"]["living"]["elements"].values()}
    r_w = float(a3_arm["R_w_vdW_ang"])
    c0_w = float(a3_arm["rspt_c0_kcal"])
    c1_w = float(a3_arm["rspt_c1_kcal_per_A"])

    # 1. Single-sphere exact Minkowski R_eff = R0 + R_w & curved CLR sweep across 5 radii
    sphere_radii_r0 = [1.0, 2.0, 4.0, 6.0, 10.0]
    sphere_rows = []
    for r0 in sphere_radii_r0:
        r_sas = r0 + r_w
        _, a_s, h_s, _, _, _, _ = owt.exact_union_minkowski_V_A_H(np.array([[0.0, 0.0, 0.0]]), np.array([r_sas]))
        r_eff = a_s / h_s
        liv = curved_clr_water_tension(r_eff, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, "living")
        frz = curved_clr_water_tension(r_eff, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, "frozen")
        sphere_rows.append({
            "R0_vdW_ang": r0,
            "R_SAS_exact_ang": r_sas,
            "R_eff_minkowski_ang": r_eff,
            "R_eff_err_ang": abs(r_eff - r_sas),
            "above_lcw_crit": bool(r_eff >= r_crit),
            "living": liv,
            "frozen": frz,
        })

    # 2. Living CliffordCLR RK4 ODE relaxation at representative molecular curvature R_eff = 4.0 A
    r_ode = 4.0
    liv_ode_info = curved_clr_water_tension(r_ode, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, "living")
    ode_res = hzp._rk4_water_clr(k_bulk, liv_ode_info["c_local"], lam_w_cp, r=r_bulk, dt=0.5, steps=1200)
    ode_res["R_eff_ang"] = r_ode
    ode_res["c_local"] = liv_ode_info["c_local"]
    ode_res["K_eq_target"] = liv_ode_info["K_wall"]
    ode_res["K_end_err"] = abs(ode_res["k_end"] - liv_ode_info["K_wall"])

    # 3. Two-solvent immiscibility (H2O and chair C6H12) across planar / living / frozen curved CLR
    # Uses exact Stage A.6 sealed QM-SCRF electrostatics and vdW integrals!
    cyc_el, cyc_xyz = owt.build_chair_cyclohexane()
    w_el = ["O", "H", "H"]
    w_xyz = np.asarray(b2_a["monomer"]["xyz_ang"], dtype=np.float64)

    immisc_modes: Dict[str, Any] = {}
    h2o_a6 = b1_a6["by_arm"]["living"]["H2O_details"]
    cyc_a6 = b1_a6["by_arm"]["living"]["C6H12_details"]

    def _r_eff_mol(els: List[str], xyz: np.ndarray) -> float:
        rv = np.array([float(el_liv[s]["R_vdW_ang"]) for s in els], dtype=np.float64)
        _, a_s, h_s, _, _, _, _ = owt.exact_union_minkowski_V_A_H(xyz, rv + r_w)
        return float(a_s / h_s)

    r_eff_h2o = _r_eff_mol(w_el, w_xyz)
    r_eff_cyc = _r_eff_mol(cyc_el, cyc_xyz)

    for mode in ("planar", "living", "frozen"):
        gw_h2o = curved_clr_water_tension(r_eff_h2o, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, mode)
        gw_cyc = curved_clr_water_tension(r_eff_cyc, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, mode)

        wc_h2o = c0_w * float(h2o_a6["chi_vdW"]) + c1_w * float(h2o_a6["H_vdW_A"]) + gw_h2o["gamma_kcal_per_A2"] * float(h2o_a6["A_vdW_A2"])
        wc_cyc = c0_w * float(cyc_a6["chi_vdW"]) + c1_w * float(cyc_a6["H_vdW_A"]) + gw_cyc["gamma_kcal_per_A2"] * float(cyc_a6["A_vdW_A2"])

        h2o_in_w = wc_h2o + float(h2o_a6["dG_vdW_water_kcal"]) + float(h2o_a6["water_qm"]["G_QM_SCRF_kcal"])
        h2o_in_o = float(h2o_a6["W_cav_oil_kcal"]) + float(h2o_a6["dG_vdW_oil_kcal"]) + float(h2o_a6["oil_qm"]["G_QM_SCRF_kcal"])
        cyc_in_w = wc_cyc + float(cyc_a6["dG_vdW_water_kcal"]) + float(cyc_a6["water_qm"]["G_QM_SCRF_kcal"])
        cyc_in_o = float(cyc_a6["W_cav_oil_kcal"]) + float(cyc_a6["dG_vdW_oil_kcal"]) + float(cyc_a6["oil_qm"]["G_QM_SCRF_kcal"])

        immisc_modes[mode] = {
            "H2O_R_eff_ang": r_eff_h2o,
            "H2O_gamma_ratio": gw_h2o["gamma_ratio"],
            "H2O_W_cav_water_kcal": wc_h2o,
            "H2O_in_water_kcal": h2o_in_w,
            "H2O_in_oil_kcal": h2o_in_o,
            "H2O_oil_to_water_kcal": h2o_in_w - h2o_in_o,
            "C6H12_R_eff_ang": r_eff_cyc,
            "C6H12_gamma_ratio": gw_cyc["gamma_ratio"],
            "C6H12_W_cav_water_kcal": wc_cyc,
            "C6H12_in_water_kcal": cyc_in_w,
            "C6H12_in_oil_kcal": cyc_in_o,
            "C6H12_oil_to_water_kcal": cyc_in_w - cyc_in_o,
        }

    return {
        "schema": "rung31_stageA7_block1_living_curved_clr_v1_0",
        "R_OO_ang": r_oo,
        "R_crit_LCW_ang": r_crit,
        "R_w_vdW_ang": r_w,
        "gamma_CP_kcal_per_A2": gamma_cp,
        "r_bulk": r_bulk,
        "c_bulk": c_bulk,
        "K_bulk": k_bulk,
        "V_bulk": v_bulk,
        "sphere_sweep": sphere_rows,
        "rk4_molecular_curvature_ode": ode_res,
        "two_solvent_immiscibility": immisc_modes,
    }


# =============================================================================
# Block 2: All 24 Species Living/Planar/Frozen CLR + Per-Atom Amphipathic Densities
# =============================================================================

def _decompose_single_molecule(
    sp: str,
    elems: List[str],
    xyz: np.ndarray,
    el_by_sym: Dict[str, Dict[str, Any]],
    a3_arm: Dict[str, Any],
    a4_arm: Dict[str, Any],
    rho_tet: float,
    r_oo: float,
    gamma_cp: float,
    r_bulk: float,
    c_bulk: float,
    k_bulk: float,
    v_bulk: float,
    phi_sol_w: np.ndarray,
    phi_sol_o: np.ndarray,
    phi_vac_w: np.ndarray,
    phi_vac_o: np.ndarray,
    g_scrf_w_ref: float,
    g_rf_w_ref: Optional[float],
    g_rigid_w_ref: float,
    g_scrf_o_ref: float,
    g_rf_o_ref: Optional[float],
    g_rigid_o_ref: float,
) -> Dict[str, Any]:
    """Exact per-atom nonpolar + topological-owner QM-SCRF decomposition for one molecule."""
    r_w = float(a3_arm["R_w_vdW_ang"])
    eps_w = float(a3_arm["eps_w_tet"])
    r_c = float(a4_arm["R_C_vdW_ang"])
    eos_o = a4_arm["eos_primary"]
    eps_o = float(eos_o["eps_oil"])
    f_rel = float(a4_arm["f_rel_covalent_contraction"])
    c0_w = float(a3_arm["rspt_c0_kcal"])
    c1_w = float(a3_arm["rspt_c1_kcal_per_A"])
    c0_o = float(eos_o["spt_c0_oil_kcal"])
    c1_o = float(eos_o["spt_c1_oil_kcal_per_A"])
    g_o_spt = float(eos_o["gamma_oil_SPT_kcal_per_A2"])
    rho_ch2 = float(eos_o["rho_CH2_A_inv3"])

    rv = np.array([float(el_by_sym[s]["R_vdW_ang"]) for s in elems], dtype=np.float64)
    n_at = len(elems)

    # 1. Exact Minkowski totals & per-atom (A_i, H_i)
    v_vdw, a_vdw, h_vdw, _, _, chi, cl_norm = owt.exact_union_minkowski_V_A_H(xyz, rv)
    A_i, H_i = exact_per_atom_minkowski_A_H(xyz, rv)
    assert abs(float(np.sum(A_i)) - a_vdw) < 1e-11, f"Per-atom A_i conservation failed on {sp}"
    assert abs(float(np.sum(H_i)) - h_vdw) < 1e-11, f"Per-atom H_i conservation failed on {sp}"

    _, a_sas_w, h_sas_w, _, _, _, _ = owt.exact_union_minkowski_V_A_H(xyz, rv + r_w)
    r_eff_w = float(a_sas_w / h_sas_w)

    # 2. Exact per-atom 2048-ray TT-vdW in water & oil
    vdw_w_i = np.zeros(n_at, dtype=np.float64)
    vdw_o_i = np.zeros(n_at, dtype=np.float64)
    for i, sym in enumerate(elems):
        po, ph = a3_arm["tt_pair_force_balance"][f"{sym}-O"], a3_arm["tt_pair_force_balance"][f"{sym}-H"]
        ido, idh, iro, irh = hzp.ray_tt_shell_integrals(xyz, rv + r_w, i, po["b_ang_inv"], ph["b_ang_inv"], n_rays=2048)
        vdw_w_i[i] = -rho_tet * (po["C6_kcal_A6"] * ido + 2.0 * ph["C6_kcal_A6"] * idh) + rho_tet * (po["A_kcal"] * iro + 2.0 * ph["A_kcal"] * irh)
        pc, pho = a4_arm["tt_oil_pair_force_balance"][f"{sym}-C"], a4_arm["tt_oil_pair_force_balance"][f"{sym}-H"]
        idc, idho, irc, irho = hzp.ray_tt_shell_integrals(xyz, rv + r_c, i, pc["b_ang_inv"], pho["b_ang_inv"], n_rays=2048)
        vdw_o_i[i] = -rho_ch2 * f_rel * (pc["C6_kcal_A6"] * idc + 2.0 * pho["C6_kcal_A6"] * idho) + rho_ch2 * f_rel * (pc["A_kcal"] * irc + 2.0 * pho["A_kcal"] * irho)

    # 3. Exact topological-owner SES / oil-SAS QM-SCRF & QM-rigid reaction field verification
    Pw, Nw, Ww, own_w = build_ses_with_owners(xyz, rv, r_w, chg_xyz=xyz, n_pts=194)
    op_w = sda.build_iefpcm_operator(Pw, Nw, Ww, eps_w)
    assert len(phi_sol_w) == len(Ww), f"Water SES tessera count mismatch on {sp}: {len(phi_sol_w)} vs {len(Ww)}"
    q_sol_w = op_w["Q_rf_au"] @ phi_sol_w
    g_rf_w_t = 0.5 * phi_sol_w * q_sol_w * HA_TO_KCAL
    g_rf_w_recomp = float(np.sum(g_rf_w_t))
    q_vac_w = op_w["Q_rf_au"] @ phi_vac_w
    g_rig_w_t = 0.5 * phi_vac_w * q_vac_w * HA_TO_KCAL
    g_rig_w_recomp = float(np.sum(g_rig_w_t))

    Po, No, Wo, own_o = build_union_spheres_with_owners(xyz, rv + r_c, chg_xyz=xyz, n_pts=194)
    op_o = sda.build_iefpcm_operator(Po, No, Wo, eps_o)
    assert len(phi_sol_o) == len(Wo), f"Oil SAS tessera count mismatch on {sp}: {len(phi_sol_o)} vs {len(Wo)}"
    q_sol_o = op_o["Q_rf_au"] @ phi_sol_o
    g_rf_o_t = 0.5 * phi_sol_o * q_sol_o * HA_TO_KCAL
    g_rf_o_recomp = float(np.sum(g_rf_o_t))
    q_vac_o = op_o["Q_rf_au"] @ phi_vac_o
    g_rig_o_t = 0.5 * phi_vac_o * q_vac_o * HA_TO_KCAL
    g_rig_o_recomp = float(np.sum(g_rig_o_t))

    a6_elec_err = max(
        abs(g_rf_w_recomp - g_rf_w_ref) if g_rf_w_ref is not None else 0.0,
        abs(g_rig_w_recomp - g_rigid_w_ref),
        abs(g_rf_o_recomp - g_rf_o_ref) if g_rf_o_ref is not None else 0.0,
        abs(g_rig_o_recomp - g_rigid_o_ref),
    )

    lam_w = (g_scrf_w_ref / g_rf_w_recomp) if abs(g_rf_w_recomp) > 1e-15 else 1.0
    lam_o = (g_scrf_o_ref / g_rf_o_recomp) if abs(g_rf_o_recomp) > 1e-15 else 1.0
    g_scrf_w_i = _accumulate_by_owners(lam_w * g_rf_w_t, own_w, n_at)
    g_scrf_o_i = _accumulate_by_owners(lam_o * g_rf_o_t, own_o, n_at)
    g_rig_w_i = _accumulate_by_owners(g_rig_w_t, own_w, n_at)
    g_rig_o_i = _accumulate_by_owners(g_rig_o_t, own_o, n_at)

    # 4. Oil cavity per atom
    w_cav_o_i = c0_o * float(chi) * (A_i / a_vdw) + c1_o * H_i + g_o_spt * A_i

    # 5. Three water cavity modes (living, planar, frozen)
    modes_out: Dict[str, Any] = {}
    for mode in ("living", "planar", "frozen"):
        clr_m = curved_clr_water_tension(r_eff_w, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, mode)
        g_w_m = clr_m["gamma_kcal_per_A2"]
        w_cav_w_i = c0_w * float(chi) * (A_i / a_vdw) + c1_w * H_i + g_w_m * A_i
        dg_w_scrf_i = w_cav_w_i + vdw_w_i + g_scrf_w_i
        dg_o_scrf_i = w_cav_o_i + vdw_o_i + g_scrf_o_i
        dg_o2w_scrf_i = dg_w_scrf_i - dg_o_scrf_i

        dg_w_rig_i = w_cav_w_i + vdw_w_i + g_rig_w_i
        dg_o_rig_i = w_cav_o_i + vdw_o_i + g_rig_o_i
        dg_o2w_rig_i = dg_w_rig_i - dg_o_rig_i

        modes_out[mode] = {
            **clr_m,
            "W_cav_water_kcal": float(np.sum(w_cav_w_i)),
            "dG_vap_to_water_QM_SCRF_kcal": float(np.sum(dg_w_scrf_i)),
            "dG_vap_to_oil_QM_SCRF_kcal": float(np.sum(dg_o_scrf_i)),
            "dG_oil_to_water_QM_SCRF_kcal": float(np.sum(dg_o2w_scrf_i)),
            "dG_oil_to_water_QM_rigid_kcal": float(np.sum(dg_o2w_rig_i)),
            "atom_dG_o2w_SCRF_kcal": dg_o2w_scrf_i.tolist(),
            "atom_dG_o2w_rigid_kcal": dg_o2w_rig_i.tolist(),
        }

    # 6. Heavy-atom folding (element-aware X-H cutoff: S-H < 1.50 A, C/N/O-H < 1.25 A; GLY=H2 has 0 heavy atoms)
    heavy_idx = [i for i, s in enumerate(elems) if s != "H"]
    h_parents: Dict[int, int] = {}
    if heavy_idx:
        for i, s in enumerate(elems):
            if s == "H":
                ds = [float(np.linalg.norm(xyz[i] - xyz[h])) for h in heavy_idx]
                p_loc = int(np.argmin(ds))
                p_sym = elems[heavy_idx[p_loc]]
                cut = 1.50 if p_sym == "S" else 1.25
                assert ds[p_loc] < cut, f"Ambiguous H bond distance {ds[p_loc]} ({p_sym}-H, cut={cut}) on {sp}"
                h_parents[i] = p_loc
        h_xyz = xyz[heavy_idx]
        h_rv = rv[heavy_idx]
        A_heavy_sasa, _ = exact_per_atom_minkowski_A_H(h_xyz, h_rv + r_w)
    else:
        A_heavy_sasa = np.zeros(0, dtype=np.float64)

    heavy_groups: Dict[str, Any] = {}
    for mode in ("living", "planar", "frozen"):
        dg_a = np.asarray(modes_out[mode]["atom_dG_o2w_SCRF_kcal"], dtype=np.float64)
        dg_r = np.asarray(modes_out[mode]["atom_dG_o2w_rigid_kcal"], dtype=np.float64)
        if heavy_idx:
            grp_scrf = np.zeros(len(heavy_idx), dtype=np.float64)
            grp_rig = np.zeros(len(heavy_idx), dtype=np.float64)
            for i, s in enumerate(elems):
                pos = heavy_idx.index(i) if s != "H" else h_parents[i]
                grp_scrf[pos] += dg_a[i]
                grp_rig[pos] += dg_r[i]
            cons_err = abs(float(np.sum(grp_scrf)) - modes_out[mode]["dG_oil_to_water_QM_SCRF_kcal"])
        else:
            grp_scrf = np.zeros(0, dtype=np.float64)
            grp_rig = np.zeros(0, dtype=np.float64)
            cons_err = 0.0
        heavy_groups[mode] = {
            "grp_dG_o2w_SCRF_kcal": grp_scrf.tolist(),
            "grp_dG_o2w_rigid_kcal": grp_rig.tolist(),
            "conservation_err_kcal": cons_err,
        }

    return {
        "n_atoms": n_at,
        "heavy_indices": heavy_idx,
        "heavy_symbols": [elems[i] for i in heavy_idx],
        "heavy_sasa_water_A2": A_heavy_sasa.tolist(),
        "heavy_sasa_total_A2": float(np.sum(A_heavy_sasa)),
        "A_vdW_A2": float(a_vdw),
        "H_vdW_A": float(h_vdw),
        "chi_vdW": int(chi),
        "stokes_closure_norm": float(cl_norm),
        "sasa_water_A2": float(a_sas_w),
        "R_eff_water_ang": r_eff_w,
        "W_cav_oil_kcal": float(np.sum(w_cav_o_i)),
        "dG_vdW_water_kcal": float(np.sum(vdw_w_i)),
        "dG_vdW_oil_kcal": float(np.sum(vdw_o_i)),
        "rf_scale_water_lam": float(lam_w),
        "rf_scale_oil_lam": float(lam_o),
        "a6_elec_anchor_err_kcal": float(a6_elec_err),
        "modes": modes_out,
        "heavy_groups": heavy_groups,
    }


def _build_sigma_tables_for_mode(
    sp_data: Dict[str, Dict[str, Any]],
    mode: str,
    elec_level: str = "SCRF",
) -> Tuple[Dict[str, Dict[str, float]], Dict[str, float], Dict[str, float], Dict[str, float], float, float, float]:
    """Build exact symmetry-orbit-averaged per-atom `sigma_atom[aa][an]`, residue signed `s_dG[aa]`,
    intensive `s_sigma[aa]`, clipped `h_norm[aa]`, max group conservation err across all 24 species,
    max sigma-area conservation err, and max symmetry-orbit discrepancy."""
    grp_key = "grp_dG_o2w_SCRF_kcal" if elec_level == "SCRF" else "grp_dG_o2w_rigid_kcal"
    tot_key = "dG_oil_to_water_QM_SCRF_kcal" if elec_level == "SCRF" else "dG_oil_to_water_QM_rigid_kcal"

    sigma_atom: Dict[str, Dict[str, float]] = {"GLY": {}}
    s_dG: Dict[str, float] = {"GLY": 0.0}
    s_sigma: Dict[str, float] = {"GLY": 0.0}
    max_grp_cons_err = max(
        abs(float(sum(rec["heavy_groups"][mode][grp_key])) - float(rec["modes"][mode][tot_key]))
        for rec in sp_data.values()
        if rec["heavy_indices"]
    )
    max_cons_err = 0.0
    max_sym_orbit_err = 0.0

    # Standard 18 amino acids + CSS (all except GLY and PRO)
    for aa, pdb_names in ANALOG_HEAVY_TO_PDB.items():
        rec = sp_data[aa]
        grp_dg = np.asarray(rec["heavy_groups"][mode][grp_key], dtype=np.float64)
        a_h = np.asarray(rec["heavy_sasa_water_A2"], dtype=np.float64)
        assert len(pdb_names) == len(grp_dg) == len(a_h), f"Length mismatch on {aa}"

        # Accumulate per unique PDB name first (merges symmetric CSS halves C0+C3->CB, S1+S2->SG)
        dg_by_name: Dict[str, float] = {}
        a_by_name: Dict[str, float] = {}
        for nm, dg_v, a_v in zip(pdb_names, grp_dg, a_h):
            dg_by_name[nm] = dg_by_name.get(nm, 0.0) + float(dg_v)
            a_by_name[nm] = a_by_name.get(nm, 0.0) + float(a_v)

        # Symmetry-orbit area-weighted averaging
        sig_map: Dict[str, float] = {}
        for orbit in SYMMETRY_ORBITS[aa]:
            num = sum(dg_by_name[nm] for nm in orbit)
            den = sum(a_by_name[nm] for nm in orbit)
            assert den > 1e-9, f"Zero heavy SASA for orbit {orbit} in {aa}"
            sig_val = num / den
            for nm in orbit:
                sig_map[nm] = sig_val
            for na in orbit:
                for nb in orbit:
                    max_sym_orbit_err = max(max_sym_orbit_err, abs(sig_map[na] - sig_map[nb]))

        # Verify exact conservation: sum_a sigma_a * A_a == total dG_o2w
        reconst = sum(sig_map[nm] * a_v for nm, a_v in zip(pdb_names, a_h))
        tot_mol = float(rec["modes"][mode][tot_key])
        max_cons_err = max(max_cons_err, abs(reconst - tot_mol))

        sigma_atom[aa] = sig_map
        if aa == "CSS":
            # Half-cystine: exact 1/2 of C2-symmetric CH3SSCH3
            s_dG["CSS"] = 0.5 * tot_mol
            s_sigma["CSS"] = tot_mol / float(rec["heavy_sasa_total_A2"])
        else:
            s_dG[aa] = tot_mol
            s_sigma[aa] = tot_mol / float(rec["heavy_sasa_total_A2"])

    # Peptide-context PRO = Ac_Pyr - NMA distributed uniformly across the 3 pyrrolidine ring CH2 carbons (CB,CG,CD)
    dg_pro_pep = float(sp_data["Ac_Pyr"]["modes"][mode][tot_key]) - float(sp_data["NMA"]["modes"][mode][tot_key])
    # In Ac_Pyr, heavy indices 1,2,3,4 are the 4 pyrrolidine ring CH2 carbons (verified from bond graph)
    ac_pyr_ah = sp_data["Ac_Pyr"]["heavy_sasa_water_A2"]
    a_pro_3ring = 0.75 * sum(float(ac_pyr_ah[idx]) for idx in (1, 2, 3, 4))
    sig_pro = dg_pro_pep / a_pro_3ring
    sigma_atom["PRO"] = {"CB": sig_pro, "CG": sig_pro, "CD": sig_pro}
    s_dG["PRO"] = dg_pro_pep
    s_sigma["PRO"] = sig_pro
    max_cons_err = max(max_cons_err, abs(sig_pro * a_pro_3ring - dg_pro_pep))

    # Normalized clipped hydrophobicity scale h_norm (for clean clipped-vs-signed factorial ablation)
    max_n14 = max(s_dG[k] for k in RW1988_NEUTRAL14_KCAL)
    h_norm: Dict[str, float] = {aa: (0.0 if aa == "GLY" else max(0.0, s_dG[aa]) / max_n14) for aa in AA_ORDER_20}
    h_norm["CSS"] = max(0.0, s_dG["CSS"]) / max_n14

    return sigma_atom, s_dG, s_sigma, h_norm, max_grp_cons_err, max_cons_err, max_sym_orbit_err


def compute_block2_living_clr_and_amphipathic(
    b1_a: Dict[str, Any], b3_a: Dict[str, Any], b4_a: Dict[str, Any],
    b1_a3: Dict[str, Any], b1_a4: Dict[str, Any], b2_a5: Dict[str, Any], b2_a6: Dict[str, Any],
) -> Dict[str, Any]:
    el_liv = {v["symbol"]: v for v in b1_a["arms"]["living"]["elements"].values()}
    a3_arm = b1_a3["by_arm"]["living"]
    a4_arm = b1_a4["by_arm"]["living"]
    rho_tet = float(b1_a3["rho_tet_A_inv3"])
    r_oo = float(b1_a3["R_OO_polished_ang"])
    gamma_cp = float(b1_a3["gamma_CP_kcal_per_A2"])
    cw = b1_a3["living_water_clr_CP"]
    r_bulk, c_bulk, k_bulk, v_bulk = float(cw["r_bulk"]), float(cw["c_bulk"]), float(cw["K_bulk"]), float(cw["V_bulk"])

    nma_trans = b3_a["nma"]["trans"]
    ac_pyr_a5 = b2_a5["ac_pyr_ab_initio"]
    mol_specs: Dict[str, Dict[str, Any]] = {}
    for sp in sorted(b4_a["species"].keys()):
        rec = b4_a["species"][sp]
        mol_specs[sp] = {"symbols": list(rec["symbols"]), "xyz_ang": np.asarray(rec["xyz_ang"], dtype=np.float64)}
    mol_specs["NMA"] = {"symbols": list(nma_trans["symbols"]), "xyz_ang": np.asarray(nma_trans["xyz_ang"], dtype=np.float64)}
    mol_specs["Ac_Pyr"] = {"symbols": list(ac_pyr_a5["symbols"]), "xyz_ang": np.asarray(ac_pyr_a5["xyz_ang"], dtype=np.float64)}

    a6_sp = b2_a6["arms"]["living"]["species"]
    sp_data: Dict[str, Dict[str, Any]] = {}
    max_a6_elec_err = 0.0
    max_a6_planar_err = 0.0

    for sp, ms in sorted(mol_specs.items()):
        a6r = a6_sp[sp]
        wq, oq = a6r["water_qm"], a6r["oil_qm"]
        dec = _decompose_single_molecule(
            sp, ms["symbols"], ms["xyz_ang"], el_liv, a3_arm, a4_arm, rho_tet,
            r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk,
            np.asarray(wq["Phi_sol_au"], dtype=np.float64),
            np.asarray(oq["Phi_sol_au"], dtype=np.float64),
            np.asarray(wq["Phi_vac_au"], dtype=np.float64),
            np.asarray(oq["Phi_vac_au"], dtype=np.float64),
            float(wq["G_QM_SCRF_kcal"]), float(wq["G_rf_kcal"]), float(wq["G_QM_rigid_kcal"]),
            float(oq["G_QM_SCRF_kcal"]), float(oq["G_rf_kcal"]), float(oq["G_QM_rigid_kcal"]),
        )
        max_a6_elec_err = max(max_a6_elec_err, dec["a6_elec_anchor_err_kcal"])
        max_a6_planar_err = max(
            max_a6_planar_err,
            abs(dec["modes"]["planar"]["dG_oil_to_water_QM_SCRF_kcal"] - float(a6r["dG_oil_to_water_QM_SCRF_kcal"])),
        )
        sp_data[sp] = dec

    # E(3) + reflection check on per-atom sigma_a across the 6 E3_SPECIES (using Stage A.6 sealed e3_rot & e3_refl potentials!)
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

    sigma_liv, _, _, _, _, _, _ = _build_sigma_tables_for_mode(sp_data, "living", "SCRF")
    max_e3_sigma_err = 0.0
    e3_by_sp: Dict[str, float] = {}
    for sp in E3_SPECIES:
        a6r = a6_sp[sp]
        sp_err = 0.0
        for op_tag, R_op in (("e3_rot", R_rot), ("e3_refl", R_refl)):
            xt = mol_specs[sp]["xyz_ang"] @ R_op.T + T_shift
            er = a6r["e3_qm_scrf_raw"][op_tag]
            dec_t = _decompose_single_molecule(
                sp, mol_specs[sp]["symbols"], xt, el_liv, a3_arm, a4_arm, rho_tet,
                r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk,
                np.asarray(er["water_Phi_sol_au"], dtype=np.float64),
                np.asarray(er["oil_Phi_sol_au"], dtype=np.float64),
                np.asarray(er["water_Phi_vac_au"], dtype=np.float64),
                np.asarray(er["oil_Phi_vac_au"], dtype=np.float64),
                float(er["water_G_QM_SCRF_kcal"]), None, float(er["water_G_QM_rigid_kcal"]),
                float(er["oil_G_QM_SCRF_kcal"]), None, float(er["oil_G_QM_rigid_kcal"]),
            )
            # Compute orbit-averaged sigma on transformed molecule
            pdb_names = ANALOG_HEAVY_TO_PDB[sp]
            grp_dg = np.asarray(dec_t["heavy_groups"]["living"]["grp_dG_o2w_SCRF_kcal"], dtype=np.float64)
            a_h = np.asarray(dec_t["heavy_sasa_water_A2"], dtype=np.float64)
            dg_bn: Dict[str, float] = {}; a_bn: Dict[str, float] = {}
            for nm, dv, av in zip(pdb_names, grp_dg, a_h):
                dg_bn[nm] = dg_bn.get(nm, 0.0) + float(dv)
                a_bn[nm] = a_bn.get(nm, 0.0) + float(av)
            for orbit in SYMMETRY_ORBITS[sp]:
                sig_t = sum(dg_bn[nm] for nm in orbit) / sum(a_bn[nm] for nm in orbit)
                for nm in orbit:
                    err = abs(sig_t - sigma_liv[sp][nm])
                    sp_err = max(sp_err, err)
        e3_by_sp[sp] = sp_err
        max_e3_sigma_err = max(max_e3_sigma_err, sp_err)

    # Assemble mode summaries (living, planar, frozen) + QM-rigid living ablation
    n14_keys = list(RW1988_NEUTRAL14_KCAL.keys())
    exp_n14 = [RW1988_NEUTRAL14_KCAL[k] for k in n14_keys]
    sasa_n14 = [sp_data[k]["sasa_water_A2"] for k in n14_keys]
    sr_sasa_rho, sr_sasa_p = spearmanr(sasa_n14, exp_n14)

    mode_summaries: Dict[str, Any] = {}
    for mode in ("living", "planar", "frozen"):
        sig_m, sdg_m, ssig_m, h_m, grp_err, cons_err, sym_err = _build_sigma_tables_for_mode(sp_data, mode, "SCRF")
        sig_rig, sdg_rig, ssig_rig, h_rig, grp_err_rig, cons_err_rig, sym_err_rig = _build_sigma_tables_for_mode(sp_data, mode, "rigid")
        pred_n14 = [sp_data[k]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"] for k in n14_keys]
        rw_m = owt._rw1988_metrics(pred_n14, exp_n14)
        alk_resids = [sp_data[a]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"] - RW1988_NEUTRAL14_KCAL[a] for a in ALKANES_4]
        alk_mae = float(fmean(abs(x) for x in alk_resids))
        alk_mres = float(fmean(alk_resids))
        gamma_alk = fmean(sp_data[a]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"] / sp_data[a]["sasa_water_A2"] for a in ALKANES_4)
        ion_vals = [sp_data[k]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"] for k in IONIC_4]
        mode_summaries[mode] = {
            "gamma_alkane_kcal_per_A2": gamma_alk,
            "gamma_alkane_mN_per_m": gamma_alk * KCAL_A2_TO_MN_M,
            "alkanes4_mae_kcal": alk_mae,
            "alkanes4_mean_resid_kcal": alk_mres,
            "max_grp_conservation_err_kcal": max(grp_err, grp_err_rig),
            "max_atom_conservation_err_kcal": max(cons_err, cons_err_rig),
            "max_sym_orbit_err": max(sym_err, sym_err_rig),
            "rw1988_neutral14": {
                **rw_m,
                "null_sasa_rho": float(sr_sasa_rho),
                "null_sasa_p": float(sr_sasa_p),
                "all_hydrophobic8_positive": all(sp_data[k]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"] > 0.0 for k in HYDROPHOBIC8_RW),
                "all_hydrophilic5_negative": all(sp_data[k]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"] < 0.0 for k in HYDROPHILIC5_RW),
                "tyr_negative": bool(sp_data["TYR"]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"] < 0.0),
            },
            "ionic4_max_kcal": max(ion_vals),
            "all_ions_below_minus20": all(v < -20.0 for v in ion_vals),
            "css_half_dG_kcal": sdg_m["CSS"],
            "cys_dG_kcal": sdg_m["CYS"],
            "css_sigma": ssig_m["CSS"],
            "cys_sigma": ssig_m["CYS"],
            "pro_pep_dG_kcal": sdg_m["PRO"],
            "sigma_atom_SCRF": sig_m,
            "sigma_atom_rigid": sig_rig,
            "s_dG_SCRF": sdg_m,
            "s_dG_rigid": sdg_rig,
            "s_sigma_SCRF": ssig_m,
            "h_clipped_SCRF": h_m,
            "h_clipped_rigid": h_rig,
        }

    # Check amphipathic physical signs on living primary
    sig_l = mode_summaries["living"]["sigma_atom_SCRF"]
    amphipathic_checks = {
        "TYR_ring_pos_OH_neg": bool(fmean(sig_l["TYR"][a] for a in ("CB","CG","CD1","CD2","CE1","CE2","CZ")) > 0.0 and sig_l["TYR"]["OH"] < 0.0),
        "TRP_ring_pos_NE1_neg": bool(fmean(sig_l["TRP"][a] for a in ("CB","CG","CD1","CE2","CD2","CZ2","CH2","CZ3","CE3")) > 0.0 and sig_l["TRP"]["NE1"] < 0.0),
        "THR_CG2_pos_OG1_neg": bool(sig_l["THR"]["CG2"] > 0.0 and sig_l["THR"]["OG1"] < 0.0),
        "LYS_stem_pos_NZ_neg": bool(fmean(sig_l["LYS"][a] for a in ("CB","CG","CD","CE")) > 0.0 and sig_l["LYS"]["NZ"] < 0.0),
        "ARG_stem_pos_guan_neg": bool(fmean(sig_l["ARG"][a] for a in ("CB","CG","CD")) > 0.0 and fmean(sig_l["ARG"][a] for a in ("NE","CZ","NH1","NH2")) < 0.0),
    }

    return {
        "schema": "rung31_stageA7_block2_living_clr_amphipathic_v1_0",
        "max_a6_elec_anchor_err_kcal": max_a6_elec_err,
        "max_a6_planar_o2w_err_kcal": max_a6_planar_err,
        "e3_per_atom_sigma_errors": e3_by_sp,
        "max_e3_per_atom_sigma_err": max_e3_sigma_err,
        "amphipathic_physical_checks": amphipathic_checks,
        "modes": mode_summaries,
        "species": sp_data,
    }


# =============================================================================
# Block 3A & 3B: Upgraded All-Atom Phase 5 & 4 Disjoint PDB Panels (33 PDBs, 2,588 non-GLY)
# =============================================================================

def _pack_and_measure_conformation(
    seq_names: Sequence[str],
    aa_codes: np.ndarray,
    bb_arr: np.ndarray,
    atom_arm: Dict[str, Any],
    el_by_sym: Dict[str, Dict[str, Any]],
    r_w: float,
    fixed_rotamers: Optional[List[int]] = None,
) -> Tuple[List[int], List[List[Tuple[str, str, np.ndarray]]], List[List[float]], List[List[float]]]:
    """Deterministically pack side chains via untouched Stage A.6 packer and measure exact per-atom SASA."""
    if fixed_rotamers is None:
        rots, sc_raw, _ = sda.pack_allatom_sidechains(aa_codes, bb_arr, atom_arm)
    else:
        rots = list(fixed_rotamers)
        sc_raw = [
            sda.build_sidechain_heavy_atoms(
                seq_names[i], bb_arr[i, 0], bb_arr[i, 1], bb_arr[i, 2],
                sda.CANONICAL_ROTAMERS[seq_names[i]][rots[i]]
            )
            for i in range(len(seq_names))
        ]
    sc_named: List[List[Tuple[str, str, np.ndarray]]] = []
    for i, aa in enumerate(seq_names):
        names = SC_ATOM_NAMES[aa]
        assert len(names) == len(sc_raw[i])
        sc_named.append([(an, el, pt) for an, (el, pt) in zip(names, sc_raw[i])])
    folded_a, self_a = compute_per_atom_exposed_and_self_sasa(seq_names, bb_arr, sc_named, el_by_sym, r_w)
    return rots, sc_named, folded_a, self_a


def _eval_conformation_energy(
    seq_names: Sequence[str],
    folded_a: Sequence[Sequence[float]],
    css_set: set,
    sigma_table: Dict[str, Dict[str, float]],
    apolar_only: bool = True,
    scale_factor: float = 1.0,
) -> float:
    tot = 0.0
    for i, aa in enumerate(seq_names):
        if aa == "GLY":
            continue
        eff_aa = "CSS" if (aa == "CYS" and i in css_set) else aa
        smap = sigma_table[eff_aa]
        for an, area in zip(SC_ATOM_NAMES[aa], folded_a[i]):
            sig = float(smap[an])
            if apolar_only:
                sig = max(0.0, sig)
            tot += scale_factor * sig * float(area)
    return float(tot)


def _eval_conformation_whole_res(
    seq_names: Sequence[str],
    folded_a: Sequence[Sequence[float]],
    css_set: set,
    res_weights: Dict[str, float],
    gamma: float,
) -> float:
    tot = 0.0
    for i, aa in enumerate(seq_names):
        if aa == "GLY":
            continue
        eff_aa = "CSS" if (aa == "CYS" and i in css_set) else aa
        tot += gamma * float(res_weights[eff_aa]) * float(sum(folded_a[i]))
    return float(tot)


def _pdb_worker_task(job: Dict[str, Any]) -> Tuple[str, Dict[str, Any]]:
    pid = job["pid"]
    pdb_path = Path(job["pdb_path"])
    atom_arm = job["atom_arm"]
    el_by_sym = job["el_by_sym"]
    r_w = float(job["r_w"])

    ch, seq_names, aa_codes, bb_arr, sc_cry = parse_pdb_named_heavy(pdb_path)
    # 1. Crystal / deposited reference all-atom SASA & geometric disulfides
    cry_folded, cry_self = compute_per_atom_exposed_and_self_sasa(seq_names, bb_arr, sc_cry, el_by_sym, r_w)
    css_cry_pairs = detect_disulfides_crystal(seq_names, sc_cry)
    css_cry_set = {idx for i, j, _ in css_cry_pairs for idx in (i, j)}

    # 2. Backbone-only zero-parameter rebuilt all-atom SASA & backbone-geometric disulfides
    rots, sc_reb, reb_folded, reb_self = _pack_and_measure_conformation(seq_names, aa_codes, bb_arr, atom_arm, el_by_sym, r_w)
    css_reb_pairs = detect_disulfides_backbone(seq_names, bb_arr)
    css_reb_set = {idx for i, j, _ in css_reb_pairs for idx in (i, j)}

    # 3. Single-sphere burial (100% bit-exact parity with Stage A.5 / Stage A.6 via owt.per_residue_sidechain_burial)
    sc_rad_liv = np.asarray(job["sc_rad_liv"], dtype=np.float64)
    rows_sp = owt.per_residue_sidechain_burial(aa_codes, bb_arr, atom_arm, sc_rad_liv)
    sp_by_res = {int(r["res_index"]): (float(r["burial_fraction"]), float(r["r_tip_ang"])) for r in rows_sp}

    # Package per-residue & per-atom records (non-GLY)
    residues_out = []
    for i, aa in enumerate(seq_names):
        if aa == "GLY":
            continue
        sf_c = float(sum(cry_folded[i])); ss_c = float(sum(cry_self[i]))
        sf_r = float(sum(reb_folded[i])); ss_r = float(sum(reb_self[i]))
        bc = max(0.0, min(1.0, 1.0 - sf_c / ss_c)) if ss_c > 1e-12 else 1.0
        br = max(0.0, min(1.0, 1.0 - sf_r / ss_r)) if ss_r > 1e-12 else 1.0
        b_sp, r_tip = sp_by_res[i]
        atoms_c = []
        atoms_r = []
        for k, an in enumerate(SC_ATOM_NAMES[aa]):
            fc, sc = float(cry_folded[i][k]), float(cry_self[i][k])
            fr, sr = float(reb_folded[i][k]), float(reb_self[i][k])
            atoms_c.append({
                "name": an, "depth": atom_covalent_depth(an),
                "sasa_folded": fc, "sasa_self": sc,
                "burial": max(0.0, min(1.0, 1.0 - fc / sc)) if sc > 1e-12 else 1.0,
            })
            atoms_r.append({
                "name": an, "depth": atom_covalent_depth(an),
                "sasa_folded": fr, "sasa_self": sr,
                "burial": max(0.0, min(1.0, 1.0 - fr / sr)) if sr > 1e-12 else 1.0,
            })
        residues_out.append({
            "res_index": i, "aa": aa,
            "is_css_crystal": bool(i in css_cry_set),
            "is_css_rebuilt": bool(i in css_reb_set),
            "sasa_self_crystal_A2": ss_c,
            "sasa_self_rebuilt_A2": ss_r,
            "r_tip_ang": r_tip,
            "burial_crystal": bc,
            "burial_rebuilt": br,
            "burial_sphere": b_sp,
            "atoms_crystal": atoms_c,
            "atoms_rebuilt": atoms_r,
        })

    return pid, {
        "chain": ch,
        "n_residues_total": len(seq_names),
        "n_non_gly": len(residues_out),
        "disulfide_pairs_crystal": [[int(i), int(j), float(d)] for i, j, d in css_cry_pairs],
        "disulfide_pairs_rebuilt": [[int(i), int(j), float(d)] for i, j, d in css_reb_pairs],
        "residues": residues_out,
    }


def _evaluate_panel(
    panel_name: str,
    pids: Sequence[str],
    pdb_results: Dict[str, Dict[str, Any]],
    b2: Dict[str, Any],
    h_a3_map: Dict[str, float],
    h_a6_map: Dict[str, float],
) -> Dict[str, Any]:
    m_liv = b2["modes"]["living"]
    m_frz = b2["modes"]["frozen"]
    m_pln = b2["modes"]["planar"]

    # Residue-level scales to compare in factorial ablation
    res_scales: Dict[str, Tuple[Dict[str, float], bool]] = {
        "h_A6_clipped": (h_a6_map, False),
        "h_A7_clipped_living": (m_liv["h_clipped_SCRF"], False),
        "s_A7_signed_no_css": (m_liv["s_dG_SCRF"], False),
        "s_A7_signed_css": (m_liv["s_dG_SCRF"], True),
        "s_A7_sigma_css": (m_liv["s_sigma_SCRF"], True),
        "s_A7_signed_css_planar": (m_pln["s_dG_SCRF"], True),
        "s_A7_signed_css_frozen_clr": (m_frz["s_dG_SCRF"], True),
        "s_A7_signed_css_qm_rigid": (m_liv["s_dG_rigid"], True),
        "h_A3_vapor_water": (h_a3_map, False),
    }

    # Pool residue arrays
    b_cry_all = []; b_reb_all = []; b_sph_all = []
    sz_cry_all = []; sz_reb_all = []; sz_sph_all = []
    aa_all = []; css_c_all = []; css_r_all = []
    fid_by_pdb = {}

    for pid in pids:
        rows = pdb_results[pid]["residues"]
        bc = [r["burial_crystal"] for r in rows]
        br = [r["burial_rebuilt"] for r in rows]
        bs = [r["burial_sphere"] for r in rows]
        rc_r, _ = safe_spearman(br, bc)
        rs_r, _ = safe_spearman(bs, bc)
        fid_by_pdb[pid] = {
            "rebuilt_vs_crystal_rho": rc_r,
            "rebuilt_vs_crystal_mae": float(fmean(abs(x - y) for x, y in zip(br, bc))),
            "sphere_vs_crystal_rho": rs_r,
            "sphere_vs_crystal_mae": float(fmean(abs(x - y) for x, y in zip(bs, bc))),
        }
        b_cry_all.extend(bc); b_reb_all.extend(br); b_sph_all.extend(bs)
        sz_cry_all.extend(r["sasa_self_crystal_A2"] for r in rows)
        sz_reb_all.extend(r["sasa_self_rebuilt_A2"] for r in rows)
        sz_sph_all.extend(r["r_tip_ang"] for r in rows)
        aa_all.extend(r["aa"] for r in rows)
        css_c_all.extend(r["is_css_crystal"] for r in rows)
        css_r_all.extend(r["is_css_rebuilt"] for r in rows)

    fid_rc_rho, fid_rc_p = safe_spearman(b_reb_all, b_cry_all)
    fid_sc_rho, fid_sc_p = safe_spearman(b_sph_all, b_cry_all)
    burial_fidelity = {
        "rebuilt_vs_crystal_spearman_rho": fid_rc_rho,
        "rebuilt_vs_crystal_spearman_p": fid_rc_p,
        "rebuilt_vs_crystal_mae": float(fmean(abs(x - y) for x, y in zip(b_reb_all, b_cry_all))),
        "sphere_vs_crystal_spearman_rho": fid_sc_rho,
        "sphere_vs_crystal_spearman_p": fid_sc_p,
        "sphere_vs_crystal_mae": float(fmean(abs(x - y) for x, y in zip(b_sph_all, b_cry_all))),
        "by_pdb": fid_by_pdb,
    }

    # Evaluate residue-level scales across all 3 geometry modes
    # Backbone-only modes (rebuilt_all_atom and single_sphere) both use strictly backbone-only CSS (zero crystal peeking!)
    geom_modes_out: Dict[str, Any] = {}
    for gmode, b_vec, sz_vec, css_vec in (
        ("crystal_all_atom", b_cry_all, sz_cry_all, css_c_all),
        ("rebuilt_all_atom", b_reb_all, sz_reb_all, css_r_all),
        ("single_sphere", b_sph_all, sz_sph_all, css_r_all),
    ):
        scales_out: Dict[str, Any] = {}
        for sc_name, (w_map, use_css) in res_scales.items():
            xs = [float(w_map["CSS"] if (use_css and is_c) else w_map[aa]) for aa, is_c in zip(aa_all, css_vec)]
            rho, pv = safe_spearman(xs, b_vec)
            prho = partial_spearman(np.asarray(xs), np.asarray(b_vec), np.asarray(sz_vec))
            by_pdb = {}
            for pid in pids:
                rows = pdb_results[pid]["residues"]
                px = [float(w_map["CSS"] if (use_css and (r["is_css_crystal"] if gmode == "crystal_all_atom" else r["is_css_rebuilt"])) else w_map[r["aa"]]) for r in rows]
                py = [r["burial_rebuilt"] if gmode == "rebuilt_all_atom" else (r["burial_sphere"] if gmode == "single_sphere" else r["burial_crystal"]) for r in rows]
                pr, pp = safe_spearman(px, py)
                by_pdb[pid] = {"spearman_rho": pr, "spearman_p": pp, "n": len(rows)}
            scales_out[sc_name] = {
                "pooled_spearman_rho": rho,
                "pooled_spearman_p": pv,
                "pooled_partial_spearman_ctrl_size": prho,
                "min_pdb_rho": min(v["spearman_rho"] for v in by_pdb.values() if v["spearman_rho"] is not None),
                "by_pdb": by_pdb,
            }

        # 200-seed permutation null for primary s_A7_signed_css (permuting the 20 non-GLY chemical types: 19 AAs + CSS)
        non_gly_types = [aa for aa in AA_ORDER_20 if aa != "GLY"] + ["CSS"]
        base_vals = [float(m_liv["s_dG_SCRF"][t]) for t in non_gly_types]
        obs_rho = float(scales_out["s_A7_signed_css"]["pooled_spearman_rho"])
        perm_rhos = []
        n_ge = 0
        for sd in SHUFFLE_SEEDS_A7:
            rng = np.random.default_rng(sd)
            perm_v = rng.permutation(base_vals)
            pmap = dict(zip(non_gly_types, perm_v))
            px = [float(pmap["CSS"] if is_c else pmap[aa]) for aa, is_c in zip(aa_all, css_vec)]
            pr, _ = safe_spearman(px, b_vec)
            pr_f = float(pr) if pr is not None else 0.0
            perm_rhos.append(pr_f)
            if pr_f >= obs_rho - 1e-12:
                n_ge += 1
        geom_modes_out[gmode] = {
            "scales": scales_out,
            "shuffled_s_A7_null": {
                "n_perms": len(SHUFFLE_SEEDS_A7),
                "mean_rho": float(fmean(perm_rhos)),
                "max_rho": float(max(perm_rhos)),
                "n_ge_obs": int(n_ge),
                "empirical_perm_p_one_sided": float((n_ge + 1) / (len(SHUFFLE_SEEDS_A7) + 1)),
            },
        }

    # Per-atom amphipathic burial test (with unconfounded depth-stratified permutation null)
    # plus explicit fixed-chemistry & tie-corrected within-residue secondary diagnostics
    sig_liv = m_liv["sigma_atom_SCRF"]
    sig_frz = m_frz["sigma_atom_SCRF"]
    sig_rig = m_liv["sigma_atom_rigid"]

    # Canonical list of all 89 unique (eff_aa, atom_name) atom types for atom-type permutation nulls
    all_atom_types = [(aa, an) for aa in sorted(sig_liv.keys()) if aa != "GLY" for an in SC_ATOM_NAMES[aa]]
    base_sig_vec = [float(sig_liv[aa][an]) for aa, an in all_atom_types]
    depth_tiers = sorted({atom_covalent_depth(an) for _, an in all_atom_types})
    tier_indices = {d: [idx for idx, (_, an) in enumerate(all_atom_types) if atom_covalent_depth(an) == d] for d in depth_tiers}

    def _summarize_paired(diffs: List[float], by_pdb_diffs: Optional[Dict[str, List[float]]] = None) -> Dict[str, Any]:
        n_tot = len(diffs)
        n_pos = sum(1 for v in diffs if v > 1e-12)
        n_neg = sum(1 for v in diffs if v < -1e-12)
        n_ties = n_tot - n_pos - n_neg
        n_nt = n_pos + n_neg
        sp_p = float(binomtest(n_pos, n_nt, 0.5, alternative="greater").pvalue) if n_nt > 0 else 1.0
        out = {
            "n_residues": int(n_tot),
            "n_pos": int(n_pos),
            "n_neg": int(n_neg),
            "n_ties": int(n_ties),
            "n_non_tied": int(n_nt),
            "frac_pos_of_non_tied": float(n_pos / n_nt) if n_nt > 0 else 0.0,
            "mean_diff": float(fmean(diffs)) if n_tot > 0 else 0.0,
            "sign_test_p_one_sided_excl_ties": sp_p,
        }
        if by_pdb_diffs is not None:
            pos_pdbs = sum(1 for vs in by_pdb_diffs.values() if vs and fmean(vs) > 0.0)
            out["n_pdbs_with_data"] = int(sum(1 for vs in by_pdb_diffs.values() if vs))
            out["n_pdbs_positive_mean"] = int(pos_pdbs)
        return out

    TYR_RING = ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")
    LYS_STEM = ("CB", "CG", "CD", "CE")

    per_atom_out: Dict[str, Any] = {}
    for gmode, a_key, css_key in (
        ("crystal_all_atom", "atoms_crystal", "is_css_crystal"),
        ("rebuilt_all_atom", "atoms_rebuilt", "is_css_rebuilt"),
    ):
        sig_l_v = []; sig_f_v = []; sig_r_v = []
        bur_v = []; dep_v = []; atype_v = []
        within_diffs: List[float] = []
        within_by_pdb: Dict[str, List[float]] = {pid: [] for pid in pids}
        within_by_aa: Dict[str, List[float]] = {}
        tyr_fixed_diffs: List[float] = []
        tyr_by_pdb: Dict[str, List[float]] = {pid: [] for pid in pids}
        lys_fixed_diffs: List[float] = []
        lys_by_pdb: Dict[str, List[float]] = {pid: [] for pid in pids}
        apolar_ctrl_diffs: List[float] = []

        for pid in pids:
            for r in pdb_results[pid]["residues"]:
                eff_aa = "CSS" if (r["aa"] == "CYS" and r[css_key]) else r["aa"]
                ap_b = []; po_b = []
                b_by_an: Dict[str, float] = {}
                for at in r[a_key]:
                    an = at["name"]
                    sl = float(sig_liv[eff_aa][an])
                    bval = float(at["burial"])
                    b_by_an[an] = bval
                    sig_l_v.append(sl)
                    sig_f_v.append(float(sig_frz[eff_aa][an]))
                    sig_r_v.append(float(sig_rig[eff_aa][an]))
                    bur_v.append(bval)
                    dep_v.append(float(at["depth"]))
                    atype_v.append((eff_aa, an))
                    if sl > 0.0:
                        ap_b.append(bval)
                    elif sl < 0.0:
                        po_b.append(bval)
                if ap_b and po_b:
                    diff = float(fmean(ap_b) - fmean(po_b))
                    within_diffs.append(diff)
                    within_by_pdb[pid].append(diff)
                    within_by_aa.setdefault(eff_aa, []).append(diff)
                if eff_aa == "TYR":
                    td = float(fmean(b_by_an[a] for a in TYR_RING) - b_by_an["OH"])
                    tyr_fixed_diffs.append(td); tyr_by_pdb[pid].append(td)
                elif eff_aa == "LYS":
                    ld = float(fmean(b_by_an[a] for a in LYS_STEM) - b_by_an["NZ"])
                    lys_fixed_diffs.append(ld); lys_by_pdb[pid].append(ld)
                elif eff_aa == "LEU":
                    apolar_ctrl_diffs.append(float(fmean((b_by_an["CB"], b_by_an["CG"])) - fmean((b_by_an["CD1"], b_by_an["CD2"]))))
                elif eff_aa == "ILE":
                    apolar_ctrl_diffs.append(float(fmean((b_by_an["CB"], b_by_an["CG1"], b_by_an["CG2"])) - b_by_an["CD1"]))
                elif eff_aa == "MET":
                    apolar_ctrl_diffs.append(float(fmean((b_by_an["CB"], b_by_an["CG"])) - fmean((b_by_an["SD"], b_by_an["CE"]))))

        rho_l, p_l = safe_spearman(sig_l_v, bur_v)
        prho_dep_l = partial_spearman(np.asarray(sig_l_v), np.asarray(bur_v), np.asarray(dep_v))
        rho_f, _ = safe_spearman(sig_f_v, bur_v)
        prho_dep_f = partial_spearman(np.asarray(sig_f_v), np.asarray(bur_v), np.asarray(dep_v))
        rho_r, _ = safe_spearman(sig_r_v, bur_v)
        prho_dep_r = partial_spearman(np.asarray(sig_r_v), np.asarray(bur_v), np.asarray(dep_v))

        # 1. Unrestricted 200-seed permutation null across all 89 unique (eff_aa, atom_name) types
        perm_a_rhos = []
        n_ge_a = 0
        for sd in SHUFFLE_SEEDS_A7:
            rng = np.random.default_rng(sd)
            pv_arr = rng.permutation(base_sig_vec)
            pmap = dict(zip(all_atom_types, pv_arr))
            px = [float(pmap[atp]) for atp in atype_v]
            pr, _ = safe_spearman(px, bur_v)
            pr_f = float(pr) if pr is not None else 0.0
            perm_a_rhos.append(pr_f)
            if pr_f >= float(rho_l) - 1e-12:
                n_ge_a += 1

        # 2. Unconfounded depth-stratified 200-seed permutation null (permuting sigma strictly within each depth tier d=1..6!)
        perm_ds_rhos = []
        n_ge_ds = 0
        base_sig_arr = np.asarray(base_sig_vec, dtype=np.float64)
        for sd in SHUFFLE_SEEDS_A7:
            rng = np.random.default_rng(sd)
            pv_ds = base_sig_arr.copy()
            for d in depth_tiers:
                idxs_d = tier_indices[d]
                pv_ds[idxs_d] = rng.permutation(base_sig_arr[idxs_d])
            pmap_ds = dict(zip(all_atom_types, pv_ds))
            px_ds = [float(pmap_ds[atp]) for atp in atype_v]
            pr_ds, _ = safe_spearman(px_ds, bur_v)
            pr_ds_f = float(pr_ds) if pr_ds is not None else 0.0
            perm_ds_rhos.append(pr_ds_f)
            if pr_ds_f >= float(rho_l) - 1e-12:
                n_ge_ds += 1

        by_aa_summary = {aa_k: _summarize_paired(vs) for aa_k, vs in sorted(within_by_aa.items())}
        within_sum = _summarize_paired(within_diffs, by_pdb_diffs=within_by_pdb)

        per_atom_out[gmode] = {
            "n_sidechain_heavy_atoms": len(bur_v),
            "n_unique_atom_types": len(all_atom_types),
            "living_sigma_spearman_rho": rho_l,
            "living_sigma_spearman_p": p_l,
            "living_sigma_partial_ctrl_depth": prho_dep_l,
            "frozen_sigma_spearman_rho": rho_f,
            "frozen_sigma_partial_ctrl_depth": prho_dep_f,
            "rigid_sigma_spearman_rho": rho_r,
            "rigid_sigma_partial_ctrl_depth": prho_dep_r,
            "shuffled_atom_type_null": {
                "n_perms": len(SHUFFLE_SEEDS_A7),
                "mean_rho": float(fmean(perm_a_rhos)),
                "max_rho": float(max(perm_a_rhos)),
                "n_ge_obs": int(n_ge_a),
                "empirical_perm_p_one_sided": float((n_ge_a + 1) / (len(SHUFFLE_SEEDS_A7) + 1)),
            },
            "depth_stratified_atom_type_null": {
                "n_perms": len(SHUFFLE_SEEDS_A7),
                "mean_rho": float(fmean(perm_ds_rhos)),
                "max_rho": float(max(perm_ds_rhos)),
                "n_ge_obs": int(n_ge_ds),
                "empirical_perm_p_one_sided": float((n_ge_ds + 1) / (len(SHUFFLE_SEEDS_A7) + 1)),
            },
            "within_residue_diagnostics": {
                "sign_partitioned_all_amphipathic": within_sum,
                "fixed_chemistry_tyr_ring_vs_oh": _summarize_paired(tyr_fixed_diffs, by_pdb_diffs=tyr_by_pdb),
                "fixed_chemistry_lys_stem_vs_nz": _summarize_paired(lys_fixed_diffs, by_pdb_diffs=lys_by_pdb),
                "all_apolar_depth_control_leu_ile_met": _summarize_paired(apolar_ctrl_diffs),
                "by_aa_sign_partitioned": by_aa_summary,
            },
        }

    # Per-atom burial fidelity (rebuilt vs crystal across all heavy atoms)
    all_ac = [at["burial"] for pid in pids for r in pdb_results[pid]["residues"] for at in r["atoms_crystal"]]
    all_ar = [at["burial"] for pid in pids for r in pdb_results[pid]["residues"] for at in r["atoms_rebuilt"]]
    afid_rho, afid_p = safe_spearman(all_ar, all_ac)

    return {
        "panel_name": panel_name,
        "pdb_ids": list(pids),
        "n_pooled_non_gly": len(b_cry_all),
        "n_disulfide_pairs_crystal": sum(len(pdb_results[p]["disulfide_pairs_crystal"]) for p in pids),
        "n_disulfide_pairs_rebuilt": sum(len(pdb_results[p]["disulfide_pairs_rebuilt"]) for p in pids),
        "burial_fidelity": burial_fidelity,
        "per_atom_rebuilt_fidelity": {
            "n_atoms": len(all_ac),
            "spearman_rho": afid_rho,
            "spearman_p": afid_p,
            "mae": float(fmean(abs(x - y) for x, y in zip(all_ar, all_ac))),
        },
        "residue_level": geom_modes_out,
        "per_atom_level": per_atom_out,
        "by_pdb": {pid: pdb_results[pid] for pid in pids},
    }


def compute_block3_phase5_and_panels(
    b1_a: Dict[str, Any], b4_a: Dict[str, Any],
    b1_a3: Dict[str, Any], b2_a3: Dict[str, Any],
    b2_a6: Dict[str, Any], b3_a6: Dict[str, Any],
    b2_a7: Dict[str, Any],
    max_workers: int = 8,
) -> Dict[str, Any]:
    atom_arm = b1_a["arms"]["living"]
    el_by_sym = {v["symbol"]: v for v in atom_arm["elements"].values()}
    r_w = float(b1_a3["by_arm"]["living"]["R_w_vdW_ang"])

    # Build sc_rad_liv for single-sphere comparator (exact Stage A.5 / Stage A.6 formula)
    sc_rad_liv = np.array([
        ((3.0 * float(b4_a["species"][aa]["sasa_living"]["vdw_volume_A3"])) / (4.0 * math.pi)) ** (1.0 / 3.0)
        for aa in AA_ORDER_20
    ], dtype=np.float64)

    # -------------------------------------------------------------------------
    # Block 3A: Phase 5 Decoys (144), Natives (3), Breathing (75 x 3)
    # -------------------------------------------------------------------------
    inputs = json.loads(gzip.open(HYD_DOC / "inputs.json.gz", "rt", encoding="utf-8").read())
    labels = json.loads(gzip.open(HYD_DOC / "labels.json.gz", "rt", encoding="utf-8").read())
    graded = json.loads(gzip.open(HYD_DOC / "graded.json.gz", "rt", encoding="utf-8").read())
    ntraj = json.loads(gzip.open(HYD_DOC / "native_trajectories.json.gz", "rt", encoding="utf-8").read())

    seq_by_pid: Dict[str, List[int]] = {}
    for it, lab in zip(inputs["items"], labels["cases"]):
        seq_by_pid.setdefault(str(lab["target"]).lower(), list(it["sequence"]))

    # Precompute exact per-atom exposed areas + backbone-geometric disulfides on all 144 decoys, 3 natives, 75x3 breathing
    nat_data: Dict[str, Dict[str, Any]] = {}
    for pid in ("1vii", "1crn", "1pgb"):
        aa_c = np.asarray(seq_by_pid[pid], dtype=np.int32)
        seq_n = [AA_ORDER_20[int(c)] for c in aa_c]
        bb = np.asarray(ntraj[pid]["neutral"]["bb"], dtype=np.float64)
        rots, sc_n, fold_a, _ = _pack_and_measure_conformation(seq_n, aa_c, bb, atom_arm, el_by_sym, r_w)
        css_p = detect_disulfides_backbone(seq_n, bb)
        nat_data[pid] = {
            "seq": seq_n, "rots": rots, "folded_a": fold_a,
            "css_pairs": css_p, "css_set": {idx for i, j, _ in css_p for idx in (i, j)},
            "score_common": float(ntraj[pid]["neutral"]["score_common"]),
            "burial": float(ntraj[pid]["initial"]["terms"]["burial"]),
            "polar_fwd_sc": float(ntraj[pid]["neutral"]["polar_fwd_sc"]),
        }

    dec_data: List[Dict[str, Any]] = []
    for i, item in enumerate(inputs["items"]):
        aa_c = np.asarray(item["sequence"], dtype=np.int32)
        seq_n = [AA_ORDER_20[int(c)] for c in aa_c]
        bb = np.asarray(item["bb"], dtype=np.float64)
        rots, sc_n, fold_a, _ = _pack_and_measure_conformation(seq_n, aa_c, bb, atom_arm, el_by_sym, r_w)
        css_p = detect_disulfides_backbone(seq_n, bb)
        neu = graded["cases"][i]["neutral"]
        dec_data.append({
            "target": str(labels["cases"][i]["target"]).lower(),
            "seq": seq_n, "rots": rots, "folded_a": fold_a,
            "css_pairs": css_p, "css_set": {idx for ii, jj, _ in css_p for idx in (ii, jj)},
            "score_common": float(neu["score_common"]),
            "burial": float(neu["burial"]),
            "polar_fwd_sc": float(neu["polar_fwd_sc"]),
        })

    # Breathing rows: inherit exact Stage A.6 bb0 / bb_o / bb_c & d_bur_o / d_bur_c / wo_base / wc_base!
    br_rows_a6 = b3_a6["raw"]["breathing_rows"]
    br_data: List[Dict[str, Any]] = []
    for row in br_rows_a6:
        pid = str(row["pid"]).lower()
        idx = int(row["idx"])
        aa_c = np.asarray(seq_by_pid[pid] if idx < 0 else inputs["items"][idx]["sequence"], dtype=np.int32)
        seq_n = [AA_ORDER_20[int(c)] for c in aa_c]
        bb0 = np.asarray(row["bb0"], dtype=np.float64)
        bbo = np.asarray(row["bb_o"], dtype=np.float64)
        bbc = np.asarray(row["bb_c"], dtype=np.float64)
        rots0, _, f0, _ = _pack_and_measure_conformation(seq_n, aa_c, bb0, atom_arm, el_by_sym, r_w)
        _, _, fo, _ = _pack_and_measure_conformation(seq_n, aa_c, bbo, atom_arm, el_by_sym, r_w, fixed_rotamers=rots0)
        _, _, fc, _ = _pack_and_measure_conformation(seq_n, aa_c, bbc, atom_arm, el_by_sym, r_w, fixed_rotamers=rots0)
        css_p0 = detect_disulfides_backbone(seq_n, bb0)
        br_data.append({
            "pid": pid, "grp": str(row["grp"]), "idx": idx, "seq": seq_n,
            "css_set": {k for ii, jj, _ in css_p0 for k in (ii, jj)},
            "f0": f0, "fo": fo, "fc": fc,
            "wo_base": float(row["wo_base"]), "wc_base": float(row["wc_base"]),
            "d_bur_o": float(row["d_bur_o"]), "d_bur_c": float(row["d_bur_c"]),
        })

    pairs = graded["pairs"]

    def _score_phase5_arm(
        nat_e: Dict[str, float],
        dec_e: List[float],
        br_do: List[float],
        br_dc: List[float],
        sub_bur: bool = True,
        sub_polar_sc: bool = False,
    ) -> Dict[str, Any]:
        sb = 1.0 if sub_bur else 0.0
        sp = 1.0 if sub_polar_sc else 0.0
        wins_tot = 0; wins_ext = 0; wins_cmp = 0
        wins_by_t = {"1crn": 0, "1pgb": 0, "1vii": 0}
        gaps = []
        for pkey, plist in pairs.items():
            tgt = pkey.split("_")[0]
            fam = pkey.split("_")[1]
            for ni, fi in plist:
                en = dec_data[ni]["score_common"] - sb * dec_data[ni]["burial"] - sp * dec_data[ni]["polar_fwd_sc"] + dec_e[ni]
                ef = dec_data[fi]["score_common"] - sb * dec_data[fi]["burial"] - sp * dec_data[fi]["polar_fwd_sc"] + dec_e[fi]
                g = ef - en
                gaps.append(g)
                if g > 0.0:
                    wins_tot += 1
                    wins_by_t[tgt] += 1
                    if fam == "extended":
                        wins_ext += 1
                    else:
                        wins_cmp += 1

        dbn = {"1crn": 0, "1pgb": 0, "1vii": 0}
        for i, d in enumerate(dec_data):
            tgt = d["target"]
            ed = d["score_common"] - sb * d["burial"] - sp * d["polar_fwd_sc"] + dec_e[i]
            en = nat_data[tgt]["score_common"] - sb * nat_data[tgt]["burial"] - sp * nat_data[tgt]["polar_fwd_sc"] + nat_e[tgt]
            if ed < en:
                dbn[tgt] += 1

        # Breathing virtual work: only well-defined when sub_polar_sc is False (breathing_rows stores d_bur_o/c, not d_polar_fwd_sc).
        br_out: Optional[Dict[str, Any]]
        if sub_polar_sc:
            br_out = None
        else:
            br_grp: Dict[str, List[Tuple[float, float, float]]] = {"native": [], "extended": [], "compact": []}
            nat_br_by_t: Dict[str, Dict[str, float]] = {}
            for r_i, b in enumerate(br_data):
                wo = b["wo_base"] - sb * b["d_bur_o"] + br_do[r_i]
                wc = b["wc_base"] - sb * b["d_bur_c"] + br_dc[r_i]
                pr = wo - wc
                br_grp[b["grp"]].append((wo, wc, pr))
                if b["grp"] == "native":
                    nat_br_by_t[b["pid"]] = {"W_open": wo, "W_close": wc, "P_R": pr}

            br_out = {}
            for gname in ("native", "extended", "compact"):
                arr = br_grp[gname]
                entry = {
                    "n": len(arr),
                    "mean_W_open": float(fmean(x[0] for x in arr)),
                    "mean_W_close": float(fmean(x[1] for x in arr)),
                    "mean_P_R": float(fmean(x[2] for x in arr)),
                    "inward_wins": int(sum(1 for x in arr if x[2] > 0.0)),
                }
                if gname == "native":
                    entry["by_target"] = nat_br_by_t
                br_out[gname] = entry

        return {
            "subtract_burial": sub_bur,
            "subtract_polar_sc": sub_polar_sc,
            "static_recognition": {
                "n_pairs": len(gaps),
                "wins_total": int(wins_tot),
                "accuracy": float(wins_tot / len(gaps)),
                "wins_extended": int(wins_ext),
                "wins_compact": int(wins_cmp),
                "wins_by_target": wins_by_t,
                "mean_gap": float(fmean(gaps)),
                "decoys_below_native": dbn,
            },
            "breathing_tug_of_war": br_out,
        }

    def _run_per_atom_arm(
        sig_tab: Dict[str, Dict[str, float]],
        use_css: bool = True,
        apolar_only: bool = True,
        scale_factor: float = 1.0,
        sub_bur: bool = True,
        sub_polar_sc: bool = False,
    ) -> Dict[str, Any]:
        nat_e = {
            pid: _eval_conformation_energy(d["seq"], d["folded_a"], d["css_set"] if use_css else set(), sig_tab, apolar_only, scale_factor)
            for pid, d in nat_data.items()
        }
        dec_e = [
            _eval_conformation_energy(d["seq"], d["folded_a"], d["css_set"] if use_css else set(), sig_tab, apolar_only, scale_factor)
            for d in dec_data
        ]
        br_do = []
        br_dc = []
        for b in br_data:
            cs = b["css_set"] if use_css else set()
            e0 = _eval_conformation_energy(b["seq"], b["f0"], cs, sig_tab, apolar_only, scale_factor)
            eo = _eval_conformation_energy(b["seq"], b["fo"], cs, sig_tab, apolar_only, scale_factor)
            ec = _eval_conformation_energy(b["seq"], b["fc"], cs, sig_tab, apolar_only, scale_factor)
            br_do.append(eo - e0)
            br_dc.append(ec - e0)
        return _score_phase5_arm(nat_e, dec_e, br_do, br_dc, sub_bur=sub_bur, sub_polar_sc=sub_polar_sc)

    def _run_whole_res_arm(res_w: Dict[str, float], gamma: float, use_css: bool = True) -> Dict[str, Any]:
        nat_e = {
            pid: _eval_conformation_whole_res(d["seq"], d["folded_a"], d["css_set"] if use_css else set(), res_w, gamma)
            for pid, d in nat_data.items()
        }
        dec_e = [
            _eval_conformation_whole_res(d["seq"], d["folded_a"], d["css_set"] if use_css else set(), res_w, gamma)
            for d in dec_data
        ]
        br_do = []; br_dc = []
        for b in br_data:
            cs = b["css_set"] if use_css else set()
            e0 = _eval_conformation_whole_res(b["seq"], b["f0"], cs, res_w, gamma)
            eo = _eval_conformation_whole_res(b["seq"], b["fo"], cs, res_w, gamma)
            ec = _eval_conformation_whole_res(b["seq"], b["fc"], cs, res_w, gamma)
            br_do.append(eo - e0)
            br_dc.append(ec - e0)
        return _score_phase5_arm(nat_e, dec_e, br_do, br_dc, sub_bur=True, sub_polar_sc=False)

    sig_liv = b2_a7["modes"]["living"]["sigma_atom_SCRF"]
    sig_frz = b2_a7["modes"]["frozen"]["sigma_atom_SCRF"]
    sig_pln = b2_a7["modes"]["planar"]["sigma_atom_SCRF"]
    sig_rig = b2_a7["modes"]["living"]["sigma_atom_rigid"]
    gamma_a7 = float(b2_a7["modes"]["living"]["gamma_alkane_kcal_per_A2"])
    gamma_a7_frz = float(b2_a7["modes"]["frozen"]["gamma_alkane_kcal_per_A2"])
    gamma_eff_a3 = float(b3_a6["arms"]["h_A6_allatom_at_gamma_eff_A3"]["gamma_kcal_per_A2"])
    scale_g3 = gamma_eff_a3 / gamma_a7
    scale_g3_frz = gamma_eff_a3 / gamma_a7_frz
    gamma_a6 = float(b2_a6["arms"]["living"]["gamma_oil_to_water_A6_kcal_per_A2"])
    h_a6_map = {aa: float(b2_a6["arms"]["living"]["species"][aa]["h_A6_norm"]) for aa in AA_ORDER_20}
    h_a3_map = {aa: float(b2_a3["arms"]["living"]["species"][aa]["h_A3_norm"]) for aa in AA_ORDER_20}

    phase5_arms: Dict[str, Any] = {
        "baseline": _score_phase5_arm({p: 0.0 for p in nat_data}, [0.0] * len(dec_data), [0.0] * len(br_data), [0.0] * len(br_data), sub_bur=False),
        "replace_allatom_A7_living": _run_per_atom_arm(sig_liv, use_css=True, apolar_only=True, scale_factor=1.0),
        "replace_allatom_A7_frozen_clr": _run_per_atom_arm(sig_frz, use_css=True, apolar_only=True, scale_factor=1.0),
        "replace_allatom_A7_planar": _run_per_atom_arm(sig_pln, use_css=True, apolar_only=True, scale_factor=1.0),
        "replace_allatom_A7_living_no_css": _run_per_atom_arm(sig_liv, use_css=False, apolar_only=True, scale_factor=1.0),
        "replace_allatom_A7_living_qm_rigid": _run_per_atom_arm(sig_rig, use_css=True, apolar_only=True, scale_factor=1.0),
        "replace_allatom_A7_whole_res_living": _run_whole_res_arm(b2_a7["modes"]["living"]["h_clipped_SCRF"], gamma_a7, use_css=True),
        "replace_allatom_A7_living_at_gamma_eff_A3": _run_per_atom_arm(sig_liv, use_css=True, apolar_only=True, scale_factor=scale_g3),
        "replace_allatom_A7_frozen_clr_at_gamma_eff_A3": _run_per_atom_arm(sig_frz, use_css=True, apolar_only=True, scale_factor=scale_g3_frz),
        "replace_allatom_A7_whole_res_living_at_gamma_eff_A3": _run_whole_res_arm(b2_a7["modes"]["living"]["h_clipped_SCRF"], gamma_eff_a3, use_css=True),
        "replace_burial_and_polar_sc_signed_living_diag": _run_per_atom_arm(sig_liv, use_css=True, apolar_only=False, scale_factor=1.0, sub_bur=True, sub_polar_sc=True),
        "stageA6_allatom_anchor": _run_whole_res_arm(h_a6_map, gamma_a6, use_css=False),
    }

    # Full Stage A.6 Phase 5 anchor check (wins, decoys_below_native, mean_gap, and extended/compact breathing P_R)
    a6_ref = b3_a6["arms"]["replace_allatom_living"]
    anc = phase5_arms["stageA6_allatom_anchor"]
    a6_anchor_err = max(
        abs(anc["static_recognition"]["mean_gap"] - float(a6_ref["static_recognition"]["mean_gap"])),
        abs(anc["breathing_tug_of_war"]["extended"]["mean_P_R"] - float(a6_ref["breathing_tug_of_war"]["extended"]["mean_P_R"])),
        abs(anc["breathing_tug_of_war"]["compact"]["mean_P_R"] - float(a6_ref["breathing_tug_of_war"]["compact"]["mean_P_R"])),
    )
    a6_anchor_discrete_ok = bool(
        anc["static_recognition"]["wins_total"] == int(a6_ref["static_recognition"]["wins_total"])
        and anc["static_recognition"]["decoys_below_native"] == a6_ref["static_recognition"]["decoys_below_native"]
    )

    # 200-seed 89-atom-type permutation nulls for primary & rescaled Phase 5 arms
    all_atom_types = [(aa, an) for aa in sorted(sig_liv.keys()) if aa != "GLY" for an in SC_ATOM_NAMES[aa]]
    base_sig_pos = [max(0.0, float(sig_liv[aa][an])) for aa, an in all_atom_types]
    atype_to_idx = {tp: k for k, tp in enumerate(all_atom_types)}

    def _build_atype_area_matrix(records: List[Dict[str, Any]], key_f: str) -> np.ndarray:
        M = np.zeros((len(records), len(all_atom_types)), dtype=np.float64)
        for ri, d in enumerate(records):
            cs = d["css_set"]
            for i, aa in enumerate(d["seq"]):
                if aa == "GLY":
                    continue
                eff_aa = "CSS" if (aa == "CYS" and i in cs) else aa
                for an, ar in zip(SC_ATOM_NAMES[aa], d[key_f][i]):
                    M[ri, atype_to_idx[(eff_aa, an)]] += float(ar)
        return M

    M_dec = _build_atype_area_matrix(dec_data, "folded_a")
    M_br0 = _build_atype_area_matrix(br_data, "f0")
    M_bro = _build_atype_area_matrix(br_data, "fo")
    M_brc = _build_atype_area_matrix(br_data, "fc")
    dM_bro = M_bro - M_br0
    dM_brc = M_brc - M_br0

    # Verify exact matrix-vector parity with primary arm
    v_pos = np.asarray(base_sig_pos, dtype=np.float64)
    e_dec_vec = M_dec @ v_pos
    assert abs(float(e_dec_vec[0]) - _eval_conformation_energy(dec_data[0]["seq"], dec_data[0]["folded_a"], dec_data[0]["css_set"], sig_liv, True, 1.0)) < 1e-12

    for null_name, sf, target_arm_key in (
        ("shuffled_atom_null_A7_living", 1.0, "replace_allatom_A7_living"),
        ("shuffled_atom_null_A7_living_at_gamma_eff_A3", scale_g3, "replace_allatom_A7_living_at_gamma_eff_A3"),
    ):
        target_wins = int(phase5_arms[target_arm_key]["static_recognition"]["wins_total"])
        w_list = []; ext_pr_l = []; cmp_pr_l = []
        n_ge = 0
        for sd in SHUFFLE_SEEDS_A7:
            rng = np.random.default_rng(sd)
            vp = rng.permutation(v_pos) * sf
            de = M_dec @ vp
            wins = 0
            for plist in pairs.values():
                for ni, fi in plist:
                    en = dec_data[ni]["score_common"] - dec_data[ni]["burial"] + float(de[ni])
                    ef = dec_data[fi]["score_common"] - dec_data[fi]["burial"] + float(de[fi])
                    if ef > en:
                        wins += 1
            w_list.append(wins)
            if wins >= target_wins:
                n_ge += 1
            do = dM_bro @ vp; dc = dM_brc @ vp
            ext_pr = [br_data[k]["wo_base"] - br_data[k]["d_bur_o"] + float(do[k]) - (br_data[k]["wc_base"] - br_data[k]["d_bur_c"] + float(dc[k])) for k in range(len(br_data)) if br_data[k]["grp"] == "extended"]
            cmp_pr = [br_data[k]["wo_base"] - br_data[k]["d_bur_o"] + float(do[k]) - (br_data[k]["wc_base"] - br_data[k]["d_bur_c"] + float(dc[k])) for k in range(len(br_data)) if br_data[k]["grp"] == "compact"]
            ext_pr_l.append(float(fmean(ext_pr)))
            cmp_pr_l.append(float(fmean(cmp_pr)))
        phase5_arms[null_name] = {
            "scale_factor": sf,
            "n_perms": len(SHUFFLE_SEEDS_A7),
            "target_wins_total": target_wins,
            "sum_wins": int(sum(w_list)),
            "mean_wins": float(fmean(w_list)),
            "max_wins": int(max(w_list)),
            "n_ge_target": int(n_ge),
            "empirical_perm_p_one_sided": float((n_ge + 1) / (len(SHUFFLE_SEEDS_A7) + 1)),
            "target_strictly_beats_null_int": bool(len(w_list) * target_wins > sum(w_list)),
            "mean_ext_P_R": float(fmean(ext_pr_l)),
            "mean_cmp_P_R": float(fmean(cmp_pr_l)),
        }

    # -------------------------------------------------------------------------
    # Block 3B: All 4 Disjoint PDB Panels (33 PDBs, 2,588 non-GLY) in parallel
    # -------------------------------------------------------------------------
    pdb_jobs = []
    for pdir, pids in (
        (PDB_3_DIR, PANEL_3_PIDS),
        (PDB_10_A5_DIR, PANEL_10_A5_PIDS),
        (PDB_10_A6_DIR, PANEL_10_A6_PIDS),
        (PDB_10_A7_DIR, PANEL_10_A7_PIDS),
    ):
        for pid in pids:
            pdb_jobs.append({
                "pid": pid,
                "pdb_path": str(pdir / f"pdb_0000{pid}.pdb.gz"),
                "atom_arm": atom_arm,
                "el_by_sym": el_by_sym,
                "r_w": r_w,
                "sc_rad_liv": sc_rad_liv.tolist(),
            })

    pdb_results: Dict[str, Dict[str, Any]] = {}
    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        for pid, res in ex.map(_pdb_worker_task, pdb_jobs):
            pdb_results[pid] = res

    panel_3 = _evaluate_panel("panel_3pdb", PANEL_3_PIDS, pdb_results, b2_a7, h_a3_map, h_a6_map)
    panel_10_a5 = _evaluate_panel("panel_10pdb_a5", PANEL_10_A5_PIDS, pdb_results, b2_a7, h_a3_map, h_a6_map)
    panel_10_a6 = _evaluate_panel("panel_10pdb_a6", PANEL_10_A6_PIDS, pdb_results, b2_a7, h_a3_map, h_a6_map)
    panel_10_a7 = _evaluate_panel("panel_10pdb_blind_a7", PANEL_10_A7_PIDS, pdb_results, b2_a7, h_a3_map, h_a6_map)

    return {
        "schema": "rung31_stageA7_block3_phase5_and_panels_v1_0",
        "stageA6_phase5_anchor_err": float(a6_anchor_err),
        "stageA6_phase5_anchor_discrete_ok": bool(a6_anchor_discrete_ok),
        "gamma_A7_alkane_kcal_per_A2": gamma_a7,
        "gamma_eff_A3_kcal_per_A2": gamma_eff_a3,
        "scale_gamma_eff_A3_over_A7": scale_g3,
        "phase5_disulfide_counts": {
            "native_1crn_pairs": [[int(i), int(j), float(d)] for i, j, d in nat_data["1crn"]["css_pairs"]],
            "decoys_with_css": int(sum(1 for d in dec_data if d["css_pairs"])),
        },
        "phase5_arms": phase5_arms,
        "panel_3pdb": panel_3,
        "panel_10pdb_a5": panel_10_a5,
        "panel_10pdb_a6": panel_10_a6,
        "panel_10pdb_blind_a7": panel_10_a7,
    }


# =============================================================================
# Pre-Registered Gate Evaluation (`G1–G4`, Exact Protocol Parity)
# =============================================================================

def evaluate_gates(b1: Dict[str, Any], b2: Dict[str, Any], b3: Dict[str, Any]) -> Dict[str, Any]:
    gcp = float(b1["gamma_CP_kcal_per_A2"])
    sw = b1["sphere_sweep"]
    ode = b1["rk4_molecular_curvature_ode"]
    im_l = b1["two_solvent_immiscibility"]["living"]
    im_f = b1["two_solvent_immiscibility"]["frozen"]

    g1_spheres_ok = all(
        r["R_eff_err_ang"] < 1e-12
        and (
            (abs(r["living"]["gamma_kcal_per_A2"] - gcp) < 1e-12 and gcp < r["frozen"]["gamma_kcal_per_A2"])
            if r["above_lcw_crit"]
            else (0.0 < r["living"]["gamma_kcal_per_A2"] < gcp < r["frozen"]["gamma_kcal_per_A2"])
        )
        for r in sw
    )
    gate_g1 = bool(
        g1_spheres_ok
        and ode["K_end_err"] < 1e-8
        and ode["max_step_dF"] <= 1e-12
        and im_l["H2O_oil_to_water_kcal"] < -2.0
        and im_l["C6H12_oil_to_water_kcal"] > 3.0
        and im_l["H2O_W_cav_water_kcal"] < im_f["H2O_W_cav_water_kcal"]
        and im_l["C6H12_W_cav_water_kcal"] < im_f["C6H12_W_cav_water_kcal"]
    )

    ml = b2["modes"]["living"]
    mp = b2["modes"]["planar"]
    mf = b2["modes"]["frozen"]
    rw_l = ml["rw1988_neutral14"]
    rw_p = mp["rw1988_neutral14"]
    rw_f = mf["rw1988_neutral14"]
    amphi = b2["amphipathic_physical_checks"]

    gate_g2 = bool(
        b2["max_a6_elec_anchor_err_kcal"] < 1e-11
        and b2["max_a6_planar_o2w_err_kcal"] < 1e-11
        and all(b2["modes"][m]["max_grp_conservation_err_kcal"] < 1e-11 for m in ("living", "planar", "frozen"))
        and all(b2["modes"][m]["max_atom_conservation_err_kcal"] < 1e-11 for m in ("living", "planar", "frozen"))
        and b2["max_e3_per_atom_sigma_err"] < 1e-8
        and rw_l["spearman_rho"] >= 0.90
        and rw_l["spearman_p"] < 1e-3
        and rw_l["mae_kcal"] < 1.5
        and abs(rw_l["mean_signed_residual_kcal"]) < 1.0
        and rw_l["all_hydrophobic8_positive"]
        and rw_l["all_hydrophilic5_negative"]
        and rw_l["tyr_negative"]
        and ml["all_ions_below_minus20"]
        and ml["alkanes4_mae_kcal"] < mp["alkanes4_mae_kcal"]
        and rw_l["mae_kcal"] <= rw_p["mae_kcal"]
        and rw_l["mae_kcal"] < rw_f["mae_kcal"] - 1.0
        and abs(rw_l["mean_signed_residual_kcal"]) < abs(rw_f["mean_signed_residual_kcal"])
        and all(amphi.values())
        and ml["css_half_dG_kcal"] > ml["cys_dG_kcal"]
        and ml["css_sigma"] > ml["cys_sigma"]
    )

    p5 = b3["phase5_arms"]
    base = p5["baseline"]
    prim = p5["replace_allatom_A7_living"]
    frz_p5 = p5["replace_allatom_A7_frozen_clr"]
    resc = p5["replace_allatom_A7_living_at_gamma_eff_A3"]
    sh_p = p5["shuffled_atom_null_A7_living"]
    sh_r = p5["shuffled_atom_null_A7_living_at_gamma_eff_A3"]

    gate_g3 = bool(
        b3["stageA6_phase5_anchor_err"] < 1e-11
        and b3["stageA6_phase5_anchor_discrete_ok"]
        and prim["static_recognition"]["wins_total"] >= 58
        and all(v == 0 for v in prim["static_recognition"]["decoys_below_native"].values())
        and sh_p["target_strictly_beats_null_int"]
        and resc["static_recognition"]["wins_total"] >= 58
        and all(v == 0 for v in resc["static_recognition"]["decoys_below_native"].values())
        and sh_r["target_strictly_beats_null_int"]
        and (resc["breathing_tug_of_war"]["extended"]["mean_P_R"] - base["breathing_tug_of_war"]["extended"]["mean_P_R"]) > 0.50
        and resc["breathing_tug_of_war"]["extended"]["mean_P_R"] > resc["breathing_tug_of_war"]["compact"]["mean_P_R"]
        and abs(prim["static_recognition"]["mean_gap"] - frz_p5["static_recognition"]["mean_gap"]) > 0.10
    )

    # Gate G4a: Repeat Stage A.6 10-PDB rescue
    pa6 = b3["panel_10pdb_a6"]
    pa6_cr = pa6["residue_level"]["crystal_all_atom"]["scales"]["s_A7_signed_css"]
    pa6_h6 = pa6["residue_level"]["crystal_all_atom"]["scales"]["h_A6_clipped"]
    pa6_sp = pa6["residue_level"]["single_sphere"]["scales"]["s_A7_signed_css"]
    pa6_sh = pa6["residue_level"]["crystal_all_atom"]["shuffled_s_A7_null"]
    gate_g4a = bool(
        pa6_cr["pooled_spearman_rho"] >= 0.45
        and pa6_sh["empirical_perm_p_one_sided"] <= 0.01
        and pa6_cr["pooled_partial_spearman_ctrl_size"] >= 0.35
        and pa6_cr["pooled_spearman_rho"] > pa6_h6["pooled_spearman_rho"]
        and pa6_cr["pooled_spearman_rho"] > pa6_sp["pooled_spearman_rho"]
        and pa6_cr["min_pdb_rho"] > 0.20
    )

    # Gate G4b: Strictly Blind Stage A.7 Monomeric 10-PDB — Residue Level
    pa7 = b3["panel_10pdb_blind_a7"]
    pa7_cr = pa7["residue_level"]["crystal_all_atom"]["scales"]["s_A7_signed_css"]
    pa7_rb = pa7["residue_level"]["rebuilt_all_atom"]["scales"]["s_A7_signed_css"]
    pa7_sp = pa7["residue_level"]["single_sphere"]["scales"]["s_A7_signed_css"]
    pa7_a3 = pa7["residue_level"]["crystal_all_atom"]["scales"]["h_A3_vapor_water"]
    pa7_sh = pa7["residue_level"]["crystal_all_atom"]["shuffled_s_A7_null"]
    pa7_fid = pa7["burial_fidelity"]
    gate_g4b = bool(
        pa7_cr["pooled_spearman_rho"] >= 0.45
        and pa7_sh["empirical_perm_p_one_sided"] <= 0.01
        and pa7_cr["pooled_partial_spearman_ctrl_size"] >= 0.35
        and pa7_cr["pooled_spearman_rho"] > pa7_sp["pooled_spearman_rho"]
        and pa7_rb["pooled_spearman_rho"] > pa7_sp["pooled_spearman_rho"]
        and pa7_cr["pooled_spearman_rho"] > pa7_a3["pooled_spearman_rho"]
        and pa7_fid["rebuilt_vs_crystal_spearman_rho"] >= 0.85
        and pa7_fid["rebuilt_vs_crystal_spearman_rho"] > pa7_fid["sphere_vs_crystal_spearman_rho"]
        and pa7_cr["min_pdb_rho"] > 0.20
    )

    # Gate G4c: Strictly Blind Stage A.7 Monomeric 10-PDB — Per-Atom Amphipathic Level (unconfounded by chain depth)
    pa7_at = pa7["per_atom_level"]["crystal_all_atom"]
    wrd = pa7_at["within_residue_diagnostics"]
    gate_g4c = bool(
        pa7_at["living_sigma_spearman_rho"] >= 0.35
        and pa7_at["shuffled_atom_type_null"]["empirical_perm_p_one_sided"] <= 0.01
        and pa7_at["living_sigma_partial_ctrl_depth"] >= 0.30
        and pa7_at["depth_stratified_atom_type_null"]["empirical_perm_p_one_sided"] <= 0.01
    )

    gate_g4 = bool(gate_g4a and gate_g4b and gate_g4c)

    return {
        "gate_G1_living_curved_clr_spheres_ode_immiscibility": gate_g1,
        "gate_G2_living_vs_frozen_rw1988_and_per_atom_conservation": gate_g2,
        "gate_G3_phase5_amphipathic_disulfide_living_clr": gate_g3,
        "gate_G4a_stageA6_10pdb_signed_css_rescue": gate_g4a,
        "gate_G4b_blind_stageA7_10pdb_residue_transfer": gate_g4b,
        "gate_G4c_blind_stageA7_10pdb_per_atom_amphipathic": gate_g4c,
        "gate_G4_protein_signed_amphipathic_transfer": gate_g4,
        "diagnostics": {
            "G1_H2O_o2w_living_kcal": im_l["H2O_oil_to_water_kcal"],
            "G1_C6H12_o2w_living_kcal": im_l["C6H12_oil_to_water_kcal"],
            "G1_C6H12_o2w_frozen_kcal": im_f["C6H12_oil_to_water_kcal"],
            "G1_ode_K_end_err": ode["K_end_err"],
            "G2_rw1988_living_rho": rw_l["spearman_rho"],
            "G2_rw1988_living_mae": rw_l["mae_kcal"],
            "G2_rw1988_planar_mae": rw_p["mae_kcal"],
            "G2_rw1988_living_mean_resid": rw_l["mean_signed_residual_kcal"],
            "G2_alkanes4_living_mae": ml["alkanes4_mae_kcal"],
            "G2_alkanes4_planar_mae": mp["alkanes4_mae_kcal"],
            "G2_rw1988_frozen_mae": rw_f["mae_kcal"],
            "G2_rw1988_frozen_mean_resid": rw_f["mean_signed_residual_kcal"],
            "G2_max_atom_cons_err": ml["max_atom_conservation_err_kcal"],
            "G2_max_e3_sigma_err": b2["max_e3_per_atom_sigma_err"],
            "G3_primary_wins": prim["static_recognition"]["wins_total"],
            "G3_primary_mean_gap": prim["static_recognition"]["mean_gap"],
            "G3_frozen_wins": frz_p5["static_recognition"]["wins_total"],
            "G3_frozen_mean_gap": frz_p5["static_recognition"]["mean_gap"],
            "G3_rescaled_wins": resc["static_recognition"]["wins_total"],
            "G3_rescaled_dPR_ext": resc["breathing_tug_of_war"]["extended"]["mean_P_R"] - base["breathing_tug_of_war"]["extended"]["mean_P_R"],
            "G4a_a6_10pdb_sA7_rho": pa6_cr["pooled_spearman_rho"],
            "G4a_a6_10pdb_hA6_rho": pa6_h6["pooled_spearman_rho"],
            "G4a_a6_10pdb_min_pdb_rho": pa6_cr["min_pdb_rho"],
            "G4b_blind7_sA7_crystal_rho": pa7_cr["pooled_spearman_rho"],
            "G4b_blind7_sA7_rebuilt_rho": pa7_rb["pooled_spearman_rho"],
            "G4b_blind7_sA7_sphere_rho": pa7_sp["pooled_spearman_rho"],
            "G4b_blind7_sA7_partial_size": pa7_cr["pooled_partial_spearman_ctrl_size"],
            "G4b_blind7_rebuilt_fidelity_rho": pa7_fid["rebuilt_vs_crystal_spearman_rho"],
            "G4b_blind7_min_pdb_rho": pa7_cr["min_pdb_rho"],
            "G4c_blind7_per_atom_rho": pa7_at["living_sigma_spearman_rho"],
            "G4c_blind7_per_atom_partial_depth": pa7_at["living_sigma_partial_ctrl_depth"],
            "G4c_blind7_depth_stratified_perm_p": pa7_at["depth_stratified_atom_type_null"]["empirical_perm_p_one_sided"],
            "G4c_diag_within_res_mean_diff": wrd["sign_partitioned_all_amphipathic"]["mean_diff"],
            "G4c_diag_within_res_sign_p_excl_ties": wrd["sign_partitioned_all_amphipathic"]["sign_test_p_one_sided_excl_ties"],
            "G4c_diag_tyr_ring_vs_oh_diff": wrd["fixed_chemistry_tyr_ring_vs_oh"]["mean_diff"],
            "G4c_diag_lys_stem_vs_nz_diff": wrd["fixed_chemistry_lys_stem_vs_nz"]["mean_diff"],
            "G4c_diag_apolar_depth_ctrl_diff": wrd["all_apolar_depth_control_leu_ile_met"]["mean_diff"],
        },
    }


def run_study(out_dir: Path, allow_dirty: bool = False, max_workers: int = 8) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    ginfo = git_info()
    if ginfo["dirty"] and not allow_dirty:
        raise RuntimeError("Refusing confirmatory run on dirty Git working tree (use --allow-dirty for scratch tests).")

    for rel, expected in UPSTREAM_PINS.items():
        got = sha256_file(REPO_ROOT / rel)
        if got != expected:
            raise RuntimeError(f"Upstream pin mismatch for {rel}: expected {expected}, got {got}")

    manifest_files = [
        "Tools/SignedAmphipathicLivingTransfer.lean",
        "Tools/signed_amphipathic_living_transfer.py",
        "Tools/check_signed_amphipathic_living_transfer.py",
        "Tools/test_signed_amphipathic_living_transfer.py",
        "Tools/smooth_dielectric_allatom.py",
        "Tools/dielectric_burial_bridge.py",
        "Tools/oil_water_transfer.py",
        "Tools/hydration_zero_point.py",
        "Tools/amino_chemistry.py",
        "docs/audits/signed-amphipathic-living-transfer/protocol.md",
        "docs/audits/signed-amphipathic-living-transfer/axioms.txt",
        *sorted(UPSTREAM_PINS.keys()),
    ]
    manifest = {rel: sha256_file(REPO_ROOT / rel) for rel in sorted(set(manifest_files))}
    bundle_sha = sha256_bytes(encode_json(manifest))
    source_obj = {
        "schema": "rung31_stageA7_source_v1_0",
        "git": ginfo,
        "manifest": manifest,
        "pre_run_bundle_sha256": bundle_sha,
    }

    b1_a = json.loads((STAGEA_DOC / "block1_atoms.json").read_text(encoding="utf-8"))
    b2_a = json.loads((STAGEA_DOC / "block2_water.json").read_text(encoding="utf-8"))
    b3_a = json.loads((STAGEA_DOC / "block3_peptide.json").read_text(encoding="utf-8"))
    b4_a = json.loads((STAGEA_DOC / "block4_amino_acids.json").read_text(encoding="utf-8"))
    b1_a3 = json.loads((STAGEA3_DOC / "block1_water_rspt.json").read_text(encoding="utf-8"))
    b2_a3 = json.loads((STAGEA3_DOC / "block2_hydration_zero_point.json").read_text(encoding="utf-8"))
    b1_a4 = json.loads((STAGEA4_DOC / "block1_oil_eos.json").read_text(encoding="utf-8"))
    b2_a5 = json.loads((STAGEA5_DOC / "block2_iefpcm_aa.json").read_text(encoding="utf-8"))
    b1_a6 = json.loads((STAGEA6_DOC / "block1_ses_scrf_solvents.json").read_text(encoding="utf-8"))
    b2_a6 = json.loads((STAGEA6_DOC / "block2_ses_qm_scrf.json").read_text(encoding="utf-8"))
    b3_a6 = json.loads((STAGEA6_DOC / "block3_allatom_transfer.json").read_text(encoding="utf-8"))

    t0 = time.time()
    print("[stageA7] Starting Block 1 (Living curved-interface CliffordCLR spheres, ODE & 2-solvent)...", file=sys.stderr, flush=True)
    b1 = compute_block1_living_curved_clr(b1_a, b2_a, b1_a3, b1_a4, b1_a6)
    print(f"[stageA7] Block 1 done ({time.time()-t0:.1f}s). Starting Block 2 (24 species CLR + per-atom amphipathic)...", file=sys.stderr, flush=True)
    b2 = compute_block2_living_clr_and_amphipathic(b1_a, b3_a, b4_a, b1_a3, b1_a4, b2_a5, b2_a6)
    print(f"[stageA7] Block 2 done ({time.time()-t0:.1f}s). Starting Block 3 (Phase 5 + 33 PDBs / 2,588 non-GLY)...", file=sys.stderr, flush=True)
    b3 = compute_block3_phase5_and_panels(b1_a, b4_a, b1_a3, b2_a3, b2_a6, b3_a6, b2, max_workers=max_workers)
    print(f"[stageA7] Block 3 done ({time.time()-t0:.1f}s). Writing sealed JSON + SHA-256 outputs...", file=sys.stderr, flush=True)

    gates = evaluate_gates(b1, b2, b3)
    summary = {
        "schema": "rung31_stageA7_summary_v1_0",
        "pre_run_bundle_sha256": bundle_sha,
        "gates": gates,
    }

    write_sealed_json(out_dir, "source.json", source_obj)
    write_sealed_json(out_dir, "block1_living_curved_clr.json", b1)
    write_sealed_json(out_dir, "block2_amphipathic_clr_aa.json", b2)
    write_sealed_json(out_dir, "block3_signed_protein_transfer.json", b3)
    write_sealed_json(out_dir, "summary.json", summary)
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description="Rung 31 Stage A.7 Living Curved-CLR, Signed Amphipathic & Disulfide Protein Bridge")
    ap.add_argument("--out-dir", type=Path, default=OUT_DOC_DEFAULT)
    ap.add_argument("--allow-dirty", action="store_true")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 4))
    args = ap.parse_args()
    summ = run_study(args.out_dir, allow_dirty=args.allow_dirty, max_workers=args.workers)
    print(json.dumps(summ, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

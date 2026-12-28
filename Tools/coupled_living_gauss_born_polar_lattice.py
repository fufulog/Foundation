#!/usr/bin/env python3
"""
Rung 31 Stage B.1 — Coupled Living Gauss-Flux Born Screening, Directional Valence-Capped
`CliffordCLR` Polar Lattice & Polar-Coupled Side-Chain Packing
(`docs/audits/coupled-living-gauss-born-polar-lattice/`).

Zero continuous fitted parameters, zero neural networks / ML, zero empirical rotamer or max-ASA
tables, zero `SSBOND` header peeking, and strictly living `CliffordCLR` (`dK/dt != 0`) dynamics
paired against explicit frozen static (`dK/dt = 0`) and wrong-chemistry controls.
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
from pathlib import Path
import shutil
from statistics import fmean
import subprocess
import sys
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.stats import mannwhitneyu

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
LP_DIR = REPO_ROOT / "experiments" / "lattice_physics"
for _p in (str(TOOLS_DIR), str(LP_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import hydration_zero_point as hzp
import oil_water_transfer as owt
import signed_amphipathic_living_transfer as sa7
import smooth_dielectric_allatom as sda
import maxwell_source_polar_compensated_transfer as sa8

AA_ORDER_20 = list(sa7.AA_ORDER_20)
AA_TO_CODE = dict(sa7.AA_TO_CODE)
SC_ATOM_NAMES = dict(sa7.SC_ATOM_NAMES)
ANALOG_HEAVY_TO_PDB = dict(sa7.ANALOG_HEAVY_TO_PDB)
SYMMETRY_ORBITS = dict(sa7.SYMMETRY_ORBITS)
E3_SPECIES = sa7.E3_SPECIES

SHUFFLE_SEEDS_B1 = list(range(3801, 4001))  # 200 fresh deterministic seeds
THREAD_SEED_BASE_B1 = 4101
N_THREADS_PER_PDB = 16
COUL_KCAL_A = 332.063713  # exact CODATA e^2 / (4 pi eps_0) in kcal/mol * A

STAGEA_DOC = sa8.STAGEA_DOC
STAGEA3_DOC = sa8.STAGEA3_DOC
STAGEA4_DOC = sa8.STAGEA4_DOC
STAGEA5_DOC = sa8.STAGEA5_DOC
STAGEA6_DOC = sa8.STAGEA6_DOC
STAGEA7_DOC = sa8.STAGEA7_DOC
STAGEA8_DOC = sa8.OUT_DOC_DEFAULT
HYD_DOC = sa8.HYD_DOC

PDB_10_B1_DIR = LP_DIR / "data" / "pdb_stageB1_blind10_xray_v1"
PANEL_10_B1_PIDS = ("1tqg", "1ucs", "1zlb", "2pnd", "2ppn", "3zsl", "5d14", "6exx", "8ere", "9v62")
OUT_DOC_DEFAULT = REPO_ROOT / "docs" / "audits" / "coupled-living-gauss-born-polar-lattice"

# Exact 85 immutable pinned upstream inputs (70 Stage A.8 + 5 sealed Stage A.8 JSONs + 10 blind X-ray PDBs)
UPSTREAM_PINS: Dict[str, str] = {
    **sa8.UPSTREAM_PINS,
    "docs/audits/maxwell-source-polar-compensated-transfer/block1_living_clr_hbond.json":
        "53ed41eef4c16bd6d9edccb6219c87b02e25092eceec214347f4d0a4940b6445",
    "docs/audits/maxwell-source-polar-compensated-transfer/block2_maxwell_source_aa.json":
        "0a51a752ddd51f1b5e41033839365b418ed1b172a6c57067296e48780529315d",
    "docs/audits/maxwell-source-polar-compensated-transfer/block3_compensated_protein_transfer.json":
        "4277a357fac194fc6e081e5ce3b94cd0d78cf5b33648ba6305413bd5fd73fedf",
    "docs/audits/maxwell-source-polar-compensated-transfer/source.json":
        "789f0abea4d0df8057c551d1d1a07bbbefd42b808f9f33d45682d07d5c61dac0",
    "docs/audits/maxwell-source-polar-compensated-transfer/summary.json":
        "dd78bde28daf4c47b2d14bf1132230b9abb267e9fb7bfa1d72e5c9452a366c3d",
    "experiments/lattice_physics/data/pdb_stageB1_blind10_xray_v1/pdb_00001tqg.pdb.gz":
        "151d1fe06d0629f6949bf1b0fb7ad3f19c4556395ef79acda93ff5c4263dd9a4",
    "experiments/lattice_physics/data/pdb_stageB1_blind10_xray_v1/pdb_00001ucs.pdb.gz":
        "aa3d16de1949bf2f5554f3fb230348d8886368acd8454e2de6540db6f92f1790",
    "experiments/lattice_physics/data/pdb_stageB1_blind10_xray_v1/pdb_00001zlb.pdb.gz":
        "dc464c92ed02a73b3e041d544722fb8a962aaa74b2d7685558d5419217556402",
    "experiments/lattice_physics/data/pdb_stageB1_blind10_xray_v1/pdb_00002pnd.pdb.gz":
        "5c3c38f6bf566a2d91341270f222c6a0a4f9e9f746add72c7dcdc45134b10ac0",
    "experiments/lattice_physics/data/pdb_stageB1_blind10_xray_v1/pdb_00002ppn.pdb.gz":
        "72b5032a083ace5320f673c2f78cfcc31db5675673644bcef3df55704c3ccb4e",
    "experiments/lattice_physics/data/pdb_stageB1_blind10_xray_v1/pdb_00003zsl.pdb.gz":
        "45352e8dc9ca92ea722d9cc94542f5b42af4bf8d0d7e787a0c5cdf20aa494f9f",
    "experiments/lattice_physics/data/pdb_stageB1_blind10_xray_v1/pdb_00005d14.pdb.gz":
        "ea5b5c462c4d8e71ad28b77f820babc5ea26e63930a229f5423b0bcc4634703a",
    "experiments/lattice_physics/data/pdb_stageB1_blind10_xray_v1/pdb_00006exx.pdb.gz":
        "96fc7c03f6914a5b87ea6e7986eac990e90914528007e8db25539655cb9b97f1",
    "experiments/lattice_physics/data/pdb_stageB1_blind10_xray_v1/pdb_00008ere.pdb.gz":
        "5d832b49c06d775aebd7b0fa9fd81f522956bca8427916aa84f444ebd396d080",
    "experiments/lattice_physics/data/pdb_stageB1_blind10_xray_v1/pdb_00009v62.pdb.gz":
        "b43e6f58a9afc4f770a79a18c2bde52a8196759a17560cf688f5d5e68841a63a",
}

LOCKED_STAGEB1_FILES: Tuple[str, ...] = (
    "docs/audits/coupled-living-gauss-born-polar-lattice/protocol.md",
    "docs/audits/coupled-living-gauss-born-polar-lattice/axioms.txt",
    "Tools/CoupledLivingGaussBornPolarLattice.lean",
    "Tools/coupled_living_gauss_born_polar_lattice.py",
    "Tools/check_coupled_living_gauss_born_polar_lattice.py",
    "Tools/test_coupled_living_gauss_born_polar_lattice.py",
    "experiments/lattice_physics/data/pdb_stageB1_blind10_xray_v1/MANIFEST.json",
)

# Exact IUPAC pH 7.0 donor/acceptor valences matching sealed Stage A molecular geometries:
# Note neutral HIS epsilon-tautomer (4-methylimidazole in Tools/amino_geometries.py:698-711):
#   ND1 = unprotonated lone-pair acceptor (0, 1), NE2 = protonated N-H donor (1, 0).
# Disulfide CSS has no entry here (SG donor suppressed consistently in both packing & scoring).
SC_POLAR_META: Dict[Tuple[str, str], Tuple[int, int, float, Tuple[str, ...], bool, bool]] = {
    ("SER", "OG"):  (1, 2, 1.0 / 3.0, ("CB",), False, False),
    ("THR", "OG1"): (1, 2, 1.0 / 3.0, ("CB",), False, False),
    ("TYR", "OH"):  (1, 2, 1.0 / 3.0, ("CZ",), False, False),
    ("CYS", "SG"):  (1, 0, 1.0 / 3.0, ("CB",), False, False),
    ("ASN", "ND2"): (2, 0, 0.5, ("CG",), False, False),
    ("ASN", "OD1"): (0, 2, 0.5, ("CG",), False, False),
    ("GLN", "NE2"): (2, 0, 0.5, ("CD",), False, False),
    ("GLN", "OE1"): (0, 2, 0.5, ("CD",), False, False),
    ("TRP", "NE1"): (1, 0, 1.0, ("CD1", "CE2"), False, False),
    ("HIS", "ND1"): (0, 1, 1.0, ("CG", "CE1"), False, False),
    ("HIS", "NE2"): (1, 0, 1.0, ("CE1", "CD2"), False, False),
    ("LYS", "NZ"):  (3, 0, 1.0 / 3.0, ("CE",), True, False),
    ("ARG", "NE"):  (1, 0, 1.0, ("CD", "CZ"), True, False),
    ("ARG", "NH1"): (2, 0, 0.5, ("CZ",), True, False),
    ("ARG", "NH2"): (2, 0, 0.5, ("CZ",), True, False),
    ("ASP", "OD1"): (0, 2, 0.5, ("CG",), False, True),
    ("ASP", "OD2"): (0, 2, 0.5, ("CG",), False, True),
    ("GLU", "OE1"): (0, 2, 0.5, ("CD",), False, True),
    ("GLU", "OE2"): (0, 2, 0.5, ("CD",), False, True),
}

# =============================================================================
# Core Zero-Parameter Mathematical Laws (1-to-1 with Lean 4 Proofs)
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


def gauss_born_f(b: float, kappa: float) -> float:
    b_c = max(0.0, min(1.0, float(b)))
    return b_c / (kappa * (1.0 - b_c) + b_c)


def orbital_cone_align(mu: float, mu0: float) -> float:
    if mu <= 0.0:
        return 0.0
    if mu >= mu0:
        return 1.0
    return 0.5 * (1.0 - math.cos(math.pi * mu / mu0))


def pauli_onset_switch(d: float, d_min: float, d_eq: float) -> float:
    """Short-range Pauli onset factor s_pauli(d) in [0, 1]: 0 for d <= d_min, smooth C^1 rise on (d_min, d_eq), 1 for d >= d_eq."""
    if d <= d_min:
        return 0.0
    if d < d_eq:
        return 0.5 * (1.0 - math.cos(math.pi * (d - d_min) / (d_eq - d_min)))
    return 1.0


def stretch_switch(d: float, d_lo: float, two_rw: float) -> float:
    """Stretched solvent-exclusion support s_stretch(d) in [0, 1]: 1 for d <= d_lo, smooth C^1 cosine fall on (d_lo, d_lo+2*R_w), 0 above."""
    if d <= d_lo:
        return 1.0
    d_hi = d_lo + two_rw
    if d >= d_hi:
        return 0.0
    return 0.5 * (1.0 + math.cos(math.pi * (d - d_lo) / two_rw))


def pauli_safe_radial_switch(d: float, d_min: float, d_eq: float, d_lo: float, two_rw: float) -> float:
    return pauli_onset_switch(d, d_min, d_eq) * stretch_switch(d, d_lo, two_rw)


def _unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-12 else np.array([1.0, 0.0, 0.0], dtype=np.float64)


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


def _mean_xh_length(sp_rec: Dict[str, Any], heavy_el: str) -> float:
    syms = list(sp_rec.get("symbols", ["O", "H", "H"]))
    xyz = np.asarray(sp_rec["xyz_ang"], dtype=np.float64)
    ds: List[float] = []
    for i, s in enumerate(syms):
        if s == "H":
            dmin, elp = min(
                (float(np.linalg.norm(xyz[i] - xyz[j])), syms[j])
                for j, sj in enumerate(syms) if sj != "H"
            )
            if elp == heavy_el:
                ds.append(dmin)
    return float(fmean(ds))


def load_sealed_constants() -> Dict[str, Any]:
    b1_a = json.loads((STAGEA_DOC / "block1_atoms.json").read_text(encoding="utf-8"))
    b2_a = json.loads((STAGEA_DOC / "block2_water.json").read_text(encoding="utf-8"))
    b3_a = json.loads((STAGEA_DOC / "block3_peptide.json").read_text(encoding="utf-8"))
    b4_a = json.loads((STAGEA_DOC / "block4_amino_acids.json").read_text(encoding="utf-8"))
    b1_a3 = json.loads((STAGEA3_DOC / "block1_water_rspt.json").read_text(encoding="utf-8"))
    b1_a4 = json.loads((STAGEA4_DOC / "block1_oil_eos.json").read_text(encoding="utf-8"))
    b2_a5 = json.loads((STAGEA5_DOC / "block2_iefpcm_aa.json").read_text(encoding="utf-8"))
    b2_a6 = json.loads((STAGEA6_DOC / "block2_ses_qm_scrf.json").read_text(encoding="utf-8"))
    b2_a8 = json.loads((STAGEA8_DOC / "block2_maxwell_source_aa.json").read_text(encoding="utf-8"))

    atom_arm = b1_a["arms"]["living"]
    el_by_sym = {v["symbol"]: v for v in atom_arm["elements"].values()}
    rv_el = {s: float(el_by_sym[s]["R_vdW_ang"]) for s in ("H", "C", "N", "O", "S")}
    a3_arm = b1_a3["by_arm"]["living"]
    a4_arm = b1_a4["by_arm"]["living"]
    r_w = float(a3_arm["R_w_vdW_ang"])
    eps_w = float(a3_arm["eps_w_tet"])
    eps_o = float(a4_arm["eos_primary"]["eps_oil"])
    kappa = eps_w / eps_o
    cw = b1_a3["living_water_clr_CP"]
    r_b, c_b, k_b, v_b = float(cw["r_bulk"]), float(cw["c_bulk"]), float(cw["K_bulk"]), float(cw["V_bulk"])
    e_hb0 = abs(float(b2_a["dimer"]["dE_CP_kcal"]))
    r_xh = {
        "O": _mean_xh_length(b2_a["monomer"], "O"),
        "N": _mean_xh_length(b3_a["nma"]["trans"], "N"),
        "S": _mean_xh_length(b4_a["species"]["CYS"], "S"),
    }
    r250 = next(r for r in b2_a["radial_scan"] if abs(float(r["value"]) - 2.50) < 1e-6)
    r300 = next(r for r in b2_a["radial_scan"] if abs(float(r["value"]) - 3.00) < 1e-6)
    k_pauli = float(r250["dE_CP_kcal"] - r300["dE_CP_kcal"]) / ((1.0 - 2.50 / (2.0 * rv_el["O"])) ** 4)
    return {
        "b1_a": b1_a, "b2_a": b2_a, "b3_a": b3_a, "b4_a": b4_a,
        "b1_a3": b1_a3, "b1_a4": b1_a4, "b2_a5": b2_a5, "b2_a6": b2_a6, "b2_a8": b2_a8,
        "atom_arm": atom_arm, "el_by_sym": el_by_sym, "rv_el": rv_el,
        "r_w": r_w, "eps_w": eps_w, "eps_o": eps_o, "kappa": kappa,
        "r_b": r_b, "c_b": c_b, "k_b": k_b, "v_b": v_b,
        "e_hb0": e_hb0, "r_xh": r_xh, "k_pauli": k_pauli,
    }


def build_polar_sites(
    seq_names: Sequence[str],
    bb_arr: np.ndarray,
    sc_named: Sequence[Sequence[Tuple[str, str, np.ndarray]]],
    css_set: set,
) -> Tuple[List[Dict[str, Any]], Dict[Tuple[int, int], int]]:
    """Construct all polar heavy-atom sites with exact covalent orbital axes and sealed IUPAC valences."""
    sites: List[Dict[str, Any]] = []
    sc_site_map: Dict[Tuple[int, int], int] = {}
    n = len(seq_names)
    for i, aa in enumerate(seq_names):
        eff = "CSS" if (aa == "CYS" and i in css_set) else aa
        if aa != "PRO":
            pt_n = bb_arr[i, 0]
            if i > 0:
                u_nh = _unit(-(_unit(bb_arr[i - 1, 2] - pt_n) + _unit(bb_arr[i, 1] - pt_n)))
                mu0_n, vd_n = 1.0, 1
            else:
                u_nh = _unit(pt_n - bb_arr[i, 1])
                mu0_n, vd_n = 1.0 / 3.0, 3
            sites.append({
                "res": i, "sc_k": -1, "el": "N", "xyz": pt_n, "u": u_nh,
                "mu0": mu0_n, "vd": vd_n, "va": 0, "pos": (i == 0), "neg": False,
            })
        pt_o = bb_arr[i, 3]
        sites.append({
            "res": i, "sc_k": -2, "el": "O", "xyz": pt_o,
            "u": _unit(pt_o - bb_arr[i, 2]), "mu0": 0.5, "vd": 0, "va": 2,
            "pos": False, "neg": (i == n - 1),
        })
        amap = {an: pt for an, _, pt in sc_named[i]}
        for k, (an, el, pt) in enumerate(sc_named[i]):
            meta = SC_POLAR_META.get((eff, an))
            if meta is None:
                continue
            vd, va, mu0, pspec, is_pos, is_neg = meta
            if len(pspec) == 1:
                u_sc = _unit(pt - amap[pspec[0]])
            else:
                u_sc = _unit(-(_unit(amap[pspec[0]] - pt) + _unit(amap[pspec[1]] - pt)))
            sc_site_map[(i, k)] = len(sites)
            sites.append({
                "res": i, "sc_k": k, "el": el, "xyz": pt, "u": u_sc,
                "mu0": mu0, "vd": vd, "va": va, "pos": is_pos, "neg": is_neg,
            })
    return sites, sc_site_map


def solve_directed_clr_network(
    sites: Sequence[Dict[str, Any]],
    rv_el: Dict[str, float],
    r_xh: Dict[str, float],
    r_w: float,
    r_b: float,
    c_b: float,
    k_b: float,
    v_b: float,
    mode: str = "living",
    directional: bool = True,
    valence_cap: bool = True,
    min_seq_sep: int = 2,
    pair_filter: str = "comp",
    max_iter: int = 200,
) -> Tuple[List[Tuple[int, int, float, bool, float]], np.ndarray, np.ndarray, float]:
    """Solve coupled finite-valence living (`dK/dt != 0`) or frozen (`dK/dt = 0`) CliffordCLR H-bond network.
    Separated radial factors: h_e = s_pauli(d) * g_ab * h_CLR(s_stretch(d) * sqrt(phi_D * phi_A); mode),
    eliminating any short-bond dead zone while keeping exact zero on sub-Pauli collisions (d <= d_min).
    """
    m = len(sites)
    two_rw = 2.0 * r_w
    s_crit = 4.0 / (r_b * c_b)
    u_crit = math.acos(max(-1.0, min(1.0, 2.0 * s_crit - 1.0))) / math.pi

    # Edge tuple: (di, ai, s_pauli, s_stretch, g_ab, is_sb, d)
    edges: List[Tuple[int, int, float, float, float, bool, float]] = []
    for a in range(m):
        sa = sites[a]
        for b in range(a + 1, m):
            sb = sites[b]
            if abs(sa["res"] - sb["res"]) < min_seq_sep:
                continue
            a_pd = (sa["vd"] > 0 and sa["va"] == 0)
            a_pa = (sa["va"] > 0 and sa["vd"] == 0)
            b_pd = (sb["vd"] > 0 and sb["va"] == 0)
            b_pa = (sb["va"] > 0 and sb["vd"] == 0)
            if pair_filter == "comp":
                can_ab = (sa["vd"] > 0 and sb["va"] > 0)
                can_ba = (sb["vd"] > 0 and sa["va"] > 0)
            elif pair_filter == "pure_comp":
                can_ab = (a_pd and b_pa)
                can_ba = (b_pd and a_pa)
            elif pair_filter == "pure_same":
                can_ab = (a_pd and b_pd) or (a_pa and b_pa)
                can_ba = False
            else:
                raise ValueError(f"Unknown pair_filter: {pair_filter}")
            if not (can_ab or can_ba):
                continue

            dv = sb["xyz"] - sa["xyz"]
            d = float(np.linalg.norm(dv))
            d_lo = rv_el[sa["el"]] + rv_el[sb["el"]]
            if d >= d_lo + two_rw * u_crit + 1e-9:
                continue
            s_st = stretch_switch(d, d_lo, two_rw)
            if s_st <= s_crit:
                continue
            rhat = dv / max(d, 1e-12)
            mu_a = float(np.dot(sa["u"], rhat))
            mu_b = float(np.dot(sb["u"], -rhat))
            if directional:
                g_ab = orbital_cone_align(mu_a, sa["mu0"]) * orbital_cone_align(mu_b, sb["mu0"])
            else:
                g_ab = 1.0
            if g_ab <= 1e-12:
                continue

            is_sb = (sa["pos"] and sb["neg"]) or (sa["neg"] and sb["pos"])
            if pair_filter == "pure_same":
                d_min = r_xh.get(sa["el"], r_xh["N"]) + rv_el[sb["el"]]
                s_p = pauli_onset_switch(d, d_min, 0.5 * (d_min + d_lo))
                if s_p <= 1e-12:
                    continue
                edges.append((a, b, s_p, s_st, g_ab, False, d))
            else:
                cands: List[Tuple[float, float, int, int, float]] = []
                if can_ab:
                    d_min = r_xh[sa["el"]] + rv_el[sb["el"]]
                    s_p = pauli_onset_switch(d, d_min, 0.5 * (d_min + d_lo))
                    if s_p > 1e-12:
                        cands.append((s_p * s_st, mu_a - mu_b, a, b, s_p))
                if can_ba:
                    d_min = r_xh[sb["el"]] + rv_el[sa["el"]]
                    s_p = pauli_onset_switch(d, d_min, 0.5 * (d_min + d_lo))
                    if s_p > 1e-12:
                        cands.append((s_p * s_st, mu_b - mu_a, b, a, s_p))
                if not cands:
                    continue
                _, _, di, ai, s_p = max(cands, key=lambda t: (round(t[0], 12), round(t[1], 12), -t[2]))
                edges.append((di, ai, s_p, s_st, g_ab, is_sb, d))

    n_e = len(edges)
    if n_e == 0:
        return [], np.zeros(m, dtype=np.float64), np.zeros(m, dtype=np.float64), 0.0

    vd_arr = np.array([float(s["vd"]) for s in sites], dtype=np.float64)
    va_arr = np.array([float(s["va"]) for s in sites], dtype=np.float64)
    cap_tot = np.maximum(vd_arr + va_arr, 1.0)
    h = np.array([e[2] * e[4] * sa8.clr_hbond_satisfaction(e[3], r_b, c_b, k_b, v_b, mode) for e in edges], dtype=np.float64)
    fp_res = 0.0

    if valence_cap:
        if pair_filter == "pure_same":
            for _ in range(max_iter):
                ld_t = np.zeros(m, dtype=np.float64)
                for idx, (a, b, _, _, _, _, _) in enumerate(edges):
                    ld_t[a] += h[idx]
                    ld_t[b] += h[idx]
                phi_t = np.where(ld_t > cap_tot, cap_tot / np.maximum(ld_t, 1e-12), 1.0)
                h_new = np.empty(n_e, dtype=np.float64)
                for idx, (a, b, s_p, s_st, g_ab, _, _) in enumerate(edges):
                    s_eff = s_st * math.sqrt(phi_t[a] * phi_t[b])
                    h_new[idx] = s_p * g_ab * sa8.clr_hbond_satisfaction(s_eff, r_b, c_b, k_b, v_b, mode)
                fp_res = float(np.max(np.abs(h_new - h)))
                h = 0.85 * h + 0.15 * h_new
                if fp_res < 1e-11:
                    break
            ld_t = np.zeros(m, dtype=np.float64)
            for idx, (a, b, _, _, _, _, _) in enumerate(edges):
                ld_t[a] += h[idx]
                ld_t[b] += h[idx]
            for idx, (a, b, _, _, _, _, _) in enumerate(edges):
                sc = 1.0
                if ld_t[a] > cap_tot[a] and ld_t[a] > 1e-12:
                    sc = min(sc, cap_tot[a] / ld_t[a])
                if ld_t[b] > cap_tot[b] and ld_t[b] > 1e-12:
                    sc = min(sc, cap_tot[b] / ld_t[b])
                h[idx] *= sc
            ld_t = np.zeros(m, dtype=np.float64)
            for idx, (a, b, _, _, _, _, _) in enumerate(edges):
                ld_t[a] += h[idx]
                ld_t[b] += h[idx]
            load_tot = np.minimum(ld_t, cap_tot)
            I_val = np.minimum(1.0, load_tot / cap_tot)
            return [(edges[k][0], edges[k][1], float(h[k]), edges[k][5], edges[k][6]) for k in range(n_e)], I_val, load_tot, fp_res

        for _ in range(max_iter):
            ld_d = np.zeros(m, dtype=np.float64)
            ld_a = np.zeros(m, dtype=np.float64)
            for idx, (di, ai, _, _, _, _, _) in enumerate(edges):
                ld_d[di] += h[idx]
                ld_a[ai] += h[idx]
            phi_d = np.where((vd_arr > 0) & (ld_d > vd_arr), vd_arr / np.maximum(ld_d, 1e-12), 1.0)
            phi_a = np.where((va_arr > 0) & (ld_a > va_arr), va_arr / np.maximum(ld_a, 1e-12), 1.0)
            h_new = np.empty(n_e, dtype=np.float64)
            for idx, (di, ai, s_p, s_st, g_ab, _, _) in enumerate(edges):
                s_eff = s_st * math.sqrt(phi_d[di] * phi_a[ai])
                h_new[idx] = s_p * g_ab * sa8.clr_hbond_satisfaction(s_eff, r_b, c_b, k_b, v_b, mode)
            fp_res = float(np.max(np.abs(h_new - h)))
            h = 0.85 * h + 0.15 * h_new
            if fp_res < 1e-11:
                break
        ld_d = np.zeros(m, dtype=np.float64)
        ld_a = np.zeros(m, dtype=np.float64)
        for idx, (di, ai, _, _, _, _, _) in enumerate(edges):
            ld_d[di] += h[idx]
            ld_a[ai] += h[idx]
        for idx, (di, ai, _, _, _, _, _) in enumerate(edges):
            sc = 1.0
            if ld_d[di] > vd_arr[di] and ld_d[di] > 1e-12:
                sc = min(sc, vd_arr[di] / ld_d[di])
            if ld_a[ai] > va_arr[ai] and ld_a[ai] > 1e-12:
                sc = min(sc, va_arr[ai] / ld_a[ai])
            h[idx] *= sc

    ld_d = np.zeros(m, dtype=np.float64)
    ld_a = np.zeros(m, dtype=np.float64)
    for idx, (di, ai, _, _, _, _, _) in enumerate(edges):
        ld_d[di] += h[idx]
        ld_a[ai] += h[idx]
    load_tot = np.minimum(ld_d, vd_arr) + np.minimum(ld_a, va_arr)
    I_val = np.minimum(1.0, load_tot / cap_tot)
    return [(edges[k][0], edges[k][1], float(h[k]), edges[k][5], edges[k][6]) for k in range(n_e)], I_val, load_tot, fp_res


def compute_carbon_crowding_ctrl(
    seq_names: Sequence[str],
    bb_arr: np.ndarray,
    sc_named: Sequence[Sequence[Tuple[str, str, np.ndarray]]],
    sites: Sequence[Dict[str, Any]],
    rv_el: Dict[str, float],
    r_xh: Dict[str, float],
    r_w: float,
    r_b: float,
    c_b: float,
    k_b: float,
    v_b: float,
    mode: str = "living",
    min_seq_sep: int = 2,
) -> Tuple[List[Tuple[int, int, float, bool, float]], np.ndarray]:
    """Wrong-chemistry apolar carbon-crowding diagnostic: pairs each polar site against |res_a - res_b| >= 2
    heavy carbon atoms (backbone CA/C and side-chain C) using the same Pauli-safe radial + cone + CliffordCLR
    kernel and site valence capacity cap_tot = vd + va.
    """
    m = len(sites)
    two_rw = 2.0 * r_w
    s_crit = 4.0 / (r_b * c_b)
    u_crit = math.acos(max(-1.0, min(1.0, 2.0 * s_crit - 1.0))) / math.pi

    c_res: List[int] = []
    c_xyz: List[np.ndarray] = []
    for i in range(len(seq_names)):
        c_res.append(i); c_xyz.append(bb_arr[i, 1])  # CA
        c_res.append(i); c_xyz.append(bb_arr[i, 2])  # C
        for _, el, pt in sc_named[i]:
            if el == "C":
                c_res.append(i); c_xyz.append(pt)
    if not c_xyz:
        return [], np.zeros(m, dtype=np.float64)
    c_arr = np.asarray(c_xyz, dtype=np.float64)
    c_res_arr = np.asarray(c_res, dtype=np.int32)
    r_c_vdw = rv_el["C"]

    edges_c: List[Tuple[int, int, float, bool, float]] = []
    I_c = np.zeros(m, dtype=np.float64)
    for a, sa in enumerate(sites):
        cap_a = float(max(sa["vd"] + sa["va"], 1))
        d_lo = rv_el[sa["el"]] + r_c_vdw
        d_cut = d_lo + two_rw * u_crit + 1e-9
        d_min = r_xh.get(sa["el"], r_xh["N"]) + r_c_vdw
        d_eq = 0.5 * (d_min + d_lo)
        dv = c_arr - sa["xyz"][None, :]
        ds = np.sqrt(np.sum(dv ** 2, axis=-1))
        mask = (np.abs(c_res_arr - sa["res"]) >= min_seq_sep) & (ds < d_cut) & (ds > d_min)
        idxs = np.where(mask)[0]
        raw_h = []
        for ci in idxs:
            d = float(ds[ci])
            s_st = stretch_switch(d, d_lo, two_rw)
            if s_st <= s_crit:
                continue
            rhat = dv[ci] / max(d, 1e-12)
            ga = orbital_cone_align(float(np.dot(sa["u"], rhat)), sa["mu0"])
            if ga <= 1e-12:
                continue
            s_p = pauli_onset_switch(d, d_min, d_eq)
            hv = s_p * ga * sa8.clr_hbond_satisfaction(s_st, r_b, c_b, k_b, v_b, mode)
            if hv > 0.0:
                raw_h.append((int(ci), hv, d))
        tot_h = sum(x[1] for x in raw_h)
        sc = min(1.0, cap_a / tot_h) if tot_h > 1e-12 else 1.0
        for ci, hv, d in raw_h:
            edges_c.append((a, -1 - ci, hv * sc, False, d))
        I_c[a] = min(1.0, (tot_h * sc) / cap_a)
    return edges_c, I_c


def pack_polar_coupled_sidechains(
    aa_codes: np.ndarray,
    bb_arr: np.ndarray,
    atom_arm: Dict[str, Any],
    rv_el: Dict[str, float],
    r_xh: Dict[str, float],
    r_w: float,
    r_b: float,
    c_b: float,
    k_b: float,
    v_b: float,
    e_hb0: float,
    k_pauli: float,
    mode: str = "living",
    polar_coupled: bool = True,
    n_passes: int = 2,
    css_set: Optional[set] = None,
) -> Tuple[List[int], List[List[Tuple[str, str, np.ndarray]]], float]:
    """Deterministic zero-parameter 2-pass Gauss-Seidel polar-coupled living CliffordCLR side-chain packer.
    Identical canonical staggered rotamer wells, covalent >=1-4 masks, and backbone-only disulfide CSS
    suppression (zero SSBOND header peeking) as scoring.
    """
    n = len(aa_codes)
    seq_names = [AA_ORDER_20[int(c)] for c in aa_codes]
    if not polar_coupled:
        rots, sc_raw, e_cl = sda.pack_allatom_sidechains(aa_codes, bb_arr, atom_arm, n_passes=n_passes)
        sc_named = [
            [(SC_ATOM_NAMES[seq_names[i]][k], el, pt) for k, (el, pt) in enumerate(sc_raw[i])]
            for i in range(n)
        ]
        return rots, sc_named, float(k_pauli * e_cl)

    if css_set is None:
        css_set = {idx for i, j, _ in sa7.detect_disulfides_backbone(seq_names, bb_arr) for idx in (i, j)}

    two_rw = 2.0 * r_w
    s_crit = 4.0 / (r_b * c_b)
    u_crit = math.acos(max(-1.0, min(1.0, 2.0 * s_crit - 1.0))) / math.pi

    bb_r = np.array([rv_el["N"], rv_el["C"], rv_el["C"], rv_el["O"]], dtype=np.float64)
    bb_flat_xyz = bb_arr.reshape(-1, 3)
    bb_flat_rad = np.tile(bb_r, n)
    bb_polar: Dict[int, Tuple[int, str, np.ndarray, float, int, int, bool, bool]] = {}
    for i, aa in enumerate(seq_names):
        if aa != "PRO":
            pt_n = bb_arr[i, 0]
            u_nh = _unit(-(_unit(bb_arr[i - 1, 2] - pt_n) + _unit(bb_arr[i, 1] - pt_n))) if i > 0 else _unit(pt_n - bb_arr[i, 1])
            bb_polar[4 * i] = (i, "N", u_nh, 1.0 if i > 0 else 1.0 / 3.0, 1 if i > 0 else 3, 0, (i == 0), False)
        pt_o = bb_arr[i, 3]
        bb_polar[4 * i + 3] = (i, "O", _unit(pt_o - bb_arr[i, 2]), 0.5, 0, 2, False, (i == n - 1))

    ca = bb_arr[:, 1, :]
    d2_ca = np.sum((ca[:, None, :] - ca[None, :, :]) ** 2, axis=-1)
    nbrs = [[j for j in range(n) if j != i and d2_ca[i, j] <= 484.0] for i in range(n)]

    def _pair_polar(p_a, xyz_a, p_b, xyz_b) -> Tuple[Optional[float], float]:
        ra, ela, ua, m0a, vda, vaa, posa, nega = p_a
        rb, elb, ub, m0b, vdb, vab, posb, negb = p_b
        if abs(ra - rb) < 2:
            return None, 0.0
        can_ab = (vda > 0 and vab > 0)
        can_ba = (vdb > 0 and vaa > 0)
        if not (can_ab or can_ba):
            return None, 0.0
        dv = xyz_b - xyz_a
        d = float(np.linalg.norm(dv))
        d_lo = rv_el[ela] + rv_el[elb]
        if d >= d_lo + two_rw * u_crit + 1e-9:
            return None, 0.0
        rhat = dv / max(d, 1e-12)
        g_ab = orbital_cone_align(float(np.dot(ua, rhat)), m0a) * orbital_cone_align(float(np.dot(ub, -rhat)), m0b)
        if g_ab <= 1e-12:
            return None, 0.0
        dmins = []
        if can_ab:
            dmins.append(r_xh[ela] + rv_el[elb])
        if can_ba:
            dmins.append(r_xh[elb] + rv_el[ela])
        d_min = min(dmins)
        d_eff_cut = d_lo - g_ab * (d_lo - d_min)
        s_st = stretch_switch(d, d_lo, two_rw)
        if s_st <= s_crit:
            return d_eff_cut, 0.0
        s_p = pauli_onset_switch(d, d_min, 0.5 * (d_min + d_lo))
        if s_p <= 1e-12:
            return d_eff_cut, 0.0
        hv = s_p * g_ab * sa8.clr_hbond_satisfaction(s_st, r_b, c_b, k_b, v_b, mode)
        is_sb = (posa and negb) or (nega and posb)
        return d_eff_cut, -e_hb0 * (2.0 if is_sb else 1.0) * hv

    cand_xyz: List[List[np.ndarray]] = []
    cand_rad: List[np.ndarray] = []
    cand_el: List[List[str]] = []
    cand_names: List[List[str]] = []
    cand_pol: List[List[Dict[int, Any]]] = []
    cand_bb_e: List[List[float]] = []
    cand_bb_cl: List[List[float]] = []

    for i, aa in enumerate(seq_names):
        eff = "CSS" if (aa == "CYS" and i in css_set) else aa
        rots = sda.CANONICAL_ROTAMERS[aa]
        anames = list(SC_ATOM_NAMES[aa])
        c_list: List[np.ndarray] = []
        p_list: List[Dict[int, Any]] = []
        els: List[str] = []
        for rp in rots:
            atoms = sda.build_sidechain_heavy_atoms(aa, bb_arr[i, 0], bb_arr[i, 1], bb_arr[i, 2], rp)
            if not els:
                els = [el for el, _ in atoms]
            arr = np.asarray([p for _, p in atoms], dtype=np.float64) if atoms else np.zeros((0, 3), dtype=np.float64)
            c_list.append(arr)
            amap = {anames[k]: arr[k] for k in range(len(anames))}
            pol_i: Dict[int, Any] = {}
            for k, an in enumerate(anames):
                meta = SC_POLAR_META.get((eff, an))
                if meta is None:
                    continue
                vd, va, mu0, pspec, is_pos, is_neg = meta
                u_sc = _unit(arr[k] - amap[pspec[0]]) if len(pspec) == 1 else _unit(-(_unit(amap[pspec[0]] - arr[k]) + _unit(amap[pspec[1]] - arr[k])))
                pol_i[k] = (i, els[k], u_sc, mu0, vd, va, is_pos, is_neg)
            p_list.append(pol_i)
        ri = np.array([rv_el[el] for el in els], dtype=np.float64)
        cand_xyz.append(c_list)
        cand_el.append(els)
        cand_names.append(anames)
        cand_rad.append(ri)
        cand_pol.append(p_list)

        sc_bb_mask, sc_sc_mask = sda.INTRA_CLASH_MASKS[aa]
        nb_res = [i] + [j for j in nbrs[i] if d2_ca[i, j] <= 256.0]
        bb_idx_loc = np.array([4 * r + kk for r in nb_res for kk in range(4)], dtype=np.int32)
        bb_xyz_loc = bb_flat_xyz[bb_idx_loc]
        bb_rad_loc = bb_flat_rad[bb_idx_loc]
        bb_e_list: List[float] = []
        bb_cl_list: List[float] = []
        m_i = len(els)
        if m_i == 0:
            bb_e_list = [0.0]
            bb_cl_list = [0.0]
        else:
            mask_loc = np.ones((m_i, len(bb_idx_loc)), dtype=bool)
            mask_loc[:, 0:4] = sc_bb_mask
            if aa == "PRO" and i > 0:
                pos_prev_c = np.where(bb_idx_loc == 4 * (i - 1) + 2)[0]
                if len(pos_prev_c):
                    mask_loc[2, pos_prev_c[0]] = False
            cut_base = ri[:, None] + bb_rad_loc[None, :]
            for sc_i, pol_i in zip(c_list, p_list):
                d_bb = np.sqrt(np.sum((sc_i[:, None, :] - bb_xyz_loc[None, :, :]) ** 2, axis=-1))
                cut_bb = cut_base.copy() if pol_i else cut_base
                e_hb = 0.0
                for k, pa in pol_i.items():
                    for loc_j in np.where(d_bb[k] < 4.5)[0]:
                        pb = bb_polar.get(int(bb_idx_loc[loc_j]))
                        if pb is None:
                            continue
                        d_cut_ov, eh = _pair_polar(pa, sc_i[k], pb, bb_xyz_loc[loc_j])
                        if d_cut_ov is not None:
                            cut_bb[k, loc_j] = d_cut_ov
                        e_hb += eh
                e_cl = float(np.sum(np.where(mask_loc, np.maximum(0.0, 1.0 - d_bb / cut_bb), 0.0) ** 4))
                if np.any(sc_sc_mask):
                    d_in = np.sqrt(np.sum((sc_i[:, None, :] - sc_i[None, :, :]) ** 2, axis=-1))
                    cut_in = ri[:, None] + ri[None, :]
                    e_cl += float(np.sum(np.where(sc_sc_mask, np.maximum(0.0, 1.0 - d_in / cut_in), 0.0) ** 4))
                bb_cl_list.append(e_cl)
                bb_e_list.append(k_pauli * e_cl + e_hb)
        cand_bb_e.append(bb_e_list)
        cand_bb_cl.append(bb_cl_list)

    rot_idx = [0] * n
    cur_sc = [cand_xyz[i][0] for i in range(n)]
    cur_pol = [cand_pol[i][0] for i in range(n)]

    for _ in range(n_passes):
        for i in range(n):
            nc = len(cand_xyz[i])
            if nc <= 1:
                continue
            ri = cand_rad[i]
            nbs_nonempty = [j for j in nbrs[i] if len(cur_sc[j]) > 0]
            bk = rot_idx[i]
            be = 1e30
            order_k = [bk] + [k for k in range(nc) if k != bk]
            for k in order_k:
                sc_i = cand_xyz[i][k]
                pol_i = cand_pol[i][k]
                e_tot = cand_bb_e[i][k]
                if not pol_i and e_tot >= be + 1e-12:
                    continue
                for j in nbs_nonempty:
                    sc_j = cur_sc[j]
                    pol_j = cur_pol[j]
                    d_sc = np.sqrt(np.sum((sc_i[:, None, :] - sc_j[None, :, :]) ** 2, axis=-1))
                    cut_sc = ri[:, None] + cand_rad[j][None, :]
                    if pol_i and pol_j and abs(i - j) >= 2:
                        cut_sc = cut_sc.copy()
                        for ka, pa in pol_i.items():
                            for kb, pb in pol_j.items():
                                if d_sc[ka, kb] < 4.5:
                                    d_cut_ov, eh = _pair_polar(pa, sc_i[ka], pb, sc_j[kb])
                                    if d_cut_ov is not None:
                                        cut_sc[ka, kb] = d_cut_ov
                                    e_tot += eh
                    e_tot += k_pauli * float(np.sum(np.maximum(0.0, 1.0 - d_sc / cut_sc) ** 4))
                if e_tot < be - 1e-12:
                    be = e_tot
                    bk = k
            rot_idx[i] = bk
            cur_sc[i] = cand_xyz[i][bk]
            cur_pol[i] = cand_pol[i][bk]

    tot_cl = 0.0
    for i in range(n):
        sc_i = cur_sc[i]
        pol_i = cur_pol[i]
        if len(sc_i) == 0:
            continue
        tot_cl += cand_bb_cl[i][rot_idx[i]]
        ri = cand_rad[i]
        for j in nbrs[i]:
            if j <= i or len(cur_sc[j]) == 0:
                continue
            sc_j = cur_sc[j]
            pol_j = cur_pol[j]
            d_sc = np.sqrt(np.sum((sc_i[:, None, :] - sc_j[None, :, :]) ** 2, axis=-1))
            cut_sc = ri[:, None] + cand_rad[j][None, :]
            if pol_i and pol_j and abs(i - j) >= 2:
                cut_sc = cut_sc.copy()
                for ka, pa in pol_i.items():
                    for kb, pb in pol_j.items():
                        if d_sc[ka, kb] < 4.5:
                            d_cut_ov, _ = _pair_polar(pa, sc_i[ka], pb, sc_j[kb])
                            if d_cut_ov is not None:
                                cut_sc[ka, kb] = d_cut_ov
            tot_cl += float(np.sum(np.maximum(0.0, 1.0 - d_sc / cut_sc) ** 4))

    sc_named = [
        [(cand_names[i][k], cand_el[i][k], cur_sc[i][k].copy()) for k in range(len(cand_el[i]))]
        for i in range(n)
    ]
    return rot_idx, sc_named, float(k_pauli * tot_cl)


# =============================================================================
# Block 1: Isolated Physics, Gauss-Born, Orbital Cones & Valence CLR Network
# =============================================================================

def compute_block1_stageB1(cfg: Dict[str, Any]) -> Dict[str, Any]:
    kappa = cfg["kappa"]
    rv_el = cfg["rv_el"]
    r_xh = cfg["r_xh"]
    r_w = cfg["r_w"]
    r_b, c_b, k_b, v_b = cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"]
    b2_a = cfg["b2_a"]
    two_rw = 2.0 * r_w

    # 1A. Gauss-Flux Born screening identities & convexity grid
    b_grid = [i / 20.0 for i in range(21)]
    fb_grid = [gauss_born_f(b, kappa) for b in b_grid]
    fb_lin_grid = [gauss_born_f(b, 1.0) for b in b_grid]
    fb_lin_err = max(abs(fl - b) for fl, b in zip(fb_lin_grid, b_grid))
    mono_ok = all(fb_grid[i] < fb_grid[i + 1] for i in range(20))
    conv_ok = all(
        gauss_born_f(0.5 * (b_grid[i] + b_grid[i + 2]), kappa) < 0.5 * (fb_grid[i] + fb_grid[i + 2])
        for i in range(19)
    )
    f_half = gauss_born_f(0.5, kappa)

    # 1B. Zero-parameter orbital-cone prediction vs sealed Stage A Block 2 water-dimer angular scan
    e0_ang = abs(float(b2_a["angular_scan"][0]["dE_CP_kcal"]))
    ang_rows = []
    for row in b2_a["angular_scan"]:
        th_oho = float(row["angle_OHO_deg"])
        mu = math.cos(math.radians(180.0 - th_oho))
        qm_rel = max(0.0, -float(row["dE_CP_kcal"]) / e0_ang)
        g_pred = orbital_cone_align(mu, 1.0)
        ang_rows.append({
            "bend_deg": float(row["value"]),
            "angle_OHO_deg": th_oho,
            "mu": mu,
            "qm_rel": qm_rel,
            "cone_pred": g_pred,
            "abs_err": abs(g_pred - qm_rel),
        })
    ang_mae = float(fmean(r["abs_err"] for r in ang_rows))

    # 1C. Dead-zone-free Pauli-safe radial window (2.09 A zero, 2.68 A tight salt bridge > 0.25) + RK4 ODE
    d_min_no = r_xh["N"] + rv_el["O"]
    d_lo_no = rv_el["N"] + rv_el["O"]
    d_eq_no = 0.5 * (d_min_no + d_lo_no)
    s_crit = 4.0 / (r_b * c_b)
    u_crit = math.acos(max(-1.0, min(1.0, 2.0 * s_crit - 1.0))) / math.pi
    d_crit_no = d_lo_no + two_rw * u_crit

    def _h_rad_liv(d_val: float) -> float:
        return pauli_onset_switch(d_val, d_min_no, d_eq_no) * sa8.clr_hbond_satisfaction(
            stretch_switch(d_val, d_lo_no, two_rw), r_b, c_b, k_b, v_b, "living"
        )

    s_209 = pauli_onset_switch(2.09, d_min_no, d_eq_no)
    h_209_liv = _h_rad_liv(2.09)
    h_268_liv = _h_rad_liv(2.68)
    h_eq_liv = _h_rad_liv(d_eq_no)
    h_lo_liv = _h_rad_liv(d_lo_no)
    h_far_liv = _h_rad_liv(d_crit_no + 0.01)

    lam_w = float(cfg["b1_a3"]["living_water_clr_CP"]["Lambda_w_CP_kcal"])
    ode_90 = hzp._rk4_water_clr(k_b, c_b * 0.90, lam_w, r=r_b, dt=0.5, steps=2400)
    ode_75 = hzp._rk4_water_clr(k_b, c_b * 0.75, lam_w, r=r_b, dt=0.5, steps=2400)
    k_eq_90 = hzp._solve_clr_eq(c_b * 0.90, r=r_b)

    # 1D. Synthetic overcrowded 1-donor (v_D=1) / 4-acceptor cluster at stretched H-bond distance (s_stretch = 0.90)
    u_90 = math.acos(2.0 * 0.90 - 1.0) / math.pi
    d_s90 = d_lo_no + two_rw * u_90
    synth_sites: List[Dict[str, Any]] = [{
        "res": 0, "sc_k": 0, "el": "N", "xyz": np.array([0.0, 0.0, 0.0]),
        "u": np.array([1.0, 0.0, 0.0]), "mu0": 1.0, "vd": 1, "va": 0, "pos": False, "neg": False,
    }]
    ang15 = math.radians(15.0)
    for k_i, phi in enumerate((0.0, 0.5 * math.pi, math.pi, 1.5 * math.pi)):
        vec = np.array([math.cos(ang15), math.sin(ang15) * math.cos(phi), math.sin(ang15) * math.sin(phi)])
        pos = d_s90 * vec
        synth_sites.append({
            "res": 3 + 2 * k_i, "sc_k": 0, "el": "O", "xyz": pos,
            "u": -vec, "mu0": 0.5, "vd": 0, "va": 2, "pos": False, "neg": False,
        })
    e_cl_l, Iv_cl_l, _, res_cl_l = solve_directed_clr_network(
        synth_sites, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2
    )
    e_cl_f, Iv_cl_f, _, res_cl_f = solve_directed_clr_network(
        synth_sites, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "frozen", True, True, 2
    )
    sum_out_l = sum(e[2] for e in e_cl_l if e[0] == 0)
    sum_out_f = sum(e[2] for e in e_cl_f if e[0] == 0)
    max_in_l = max((sum(e[2] for e in e_cl_l if e[1] == idx) for idx in range(1, 5)), default=0.0)

    return {
        "schema": "rung31_stageB1_block1_v1_1",
        "constants": {
            "eps_w": cfg["eps_w"], "eps_o": cfg["eps_o"], "kappa": kappa,
            "r_w_ang": r_w, "e_hb0_kcal": cfg["e_hb0"], "k_pauli_kcal": cfg["k_pauli"],
            "r_xh_ang": r_xh,
            "hbond_NO_window_ang": {"d_min": d_min_no, "d_eq": d_eq_no, "d_lo": d_lo_no, "d_crit": d_crit_no},
        },
        "gauss_born": {
            "b_grid": b_grid, "f_grid": fb_grid, "f_linear_grid": fb_lin_grid,
            "f_0": fb_grid[0], "f_1": fb_grid[-1], "f_half": f_half,
            "linear_limit_max_err": fb_lin_err,
            "strictly_monotone": mono_ok, "strictly_convex": conv_ok,
        },
        "angular_qm_zero_param": {"rows": ang_rows, "mae": ang_mae},
        "pauli_radial_and_ode": {
            "s_pauli_209_NO": s_209, "h_209_living": h_209_liv,
            "h_268_living": h_268_liv, "h_eq_living": h_eq_liv, "h_lo_living": h_lo_liv,
            "h_beyond_dcrit_living": h_far_liv,
            "ode_s90_k_eq": k_eq_90, "ode_s90_k_end": float(ode_90["k_end"]),
            "ode_s90_k_err": abs(float(ode_90["k_end"]) - k_eq_90),
            "ode_s90_max_step_dF": float(ode_90["max_step_dF"]),
            "ode_s75_k_end": float(ode_75["k_end"]),
            "ode_s75_h_living": sa8.clr_hbond_satisfaction(0.75, r_b, c_b, k_b, v_b, "living"),
        },
        "overcrowded_valence_cluster": {
            "d_s90_ang": d_s90,
            "donor_cap": 1.0, "acceptor_cap": 2.0,
            "edges_living": [[int(e[0]), int(e[1]), float(e[2])] for e in e_cl_l],
            "edges_frozen": [[int(e[0]), int(e[1]), float(e[2])] for e in e_cl_f],
            "living_sum_out": float(sum_out_l), "living_max_in": float(max_in_l),
            "living_fp_residual": float(res_cl_l),
            "frozen_sum_out": float(sum_out_f), "frozen_fp_residual": float(res_cl_f),
            "living_I_donor": float(Iv_cl_l[0]), "frozen_I_donor": float(Iv_cl_f[0]),
        },
    }


# =============================================================================
# Block 2: Locked 24-Species MaxStress_tess Nonpolar / Electrostatic Split
# =============================================================================

def _species_split_worker(args):
    sp, ms, wq, oq, rv_el, a3_arm, a4_arm, rho_tet, r_oo, gamma_cp, r_b, c_b, k_b, v_b = args
    r_w = float(a3_arm["R_w_vdW_ang"])
    eps_w = float(a3_arm["eps_w_tet"])
    r_c = float(a4_arm["R_C_vdW_ang"])
    eos_o = a4_arm["eos_primary"]
    eps_o = float(eos_o["eps_oil"])
    f_rel = float(a4_arm["f_rel_covalent_contraction"])
    c0_w, c1_w = float(a3_arm["rspt_c0_kcal"]), float(a3_arm["rspt_c1_kcal_per_A"])
    c0_o, c1_o, g_o = float(eos_o["spt_c0_oil_kcal"]), float(eos_o["spt_c1_oil_kcal_per_A"]), float(eos_o["gamma_oil_SPT_kcal_per_A2"])
    rho_ch2 = float(eos_o["rho_CH2_A_inv3"])

    elems = list(ms["symbols"])
    xyz_in = np.asarray(ms["xyz_ang"], dtype=np.float64)
    rv = np.array([rv_el[s] for s in elems], dtype=np.float64)
    n_at = len(elems)
    _, a_vdw, _, _, _, chi, _ = owt.exact_union_minkowski_V_A_H(xyz_in, rv)
    A_i, H_i = sa7.exact_per_atom_minkowski_A_H(xyz_in, rv)
    _, a_sas_w, h_sas_w, _, _, _, _ = owt.exact_union_minkowski_V_A_H(xyz_in, rv + r_w)
    r_eff_w = float(a_sas_w / h_sas_w)
    vdw_w = np.zeros(n_at, dtype=np.float64)
    vdw_o = np.zeros(n_at, dtype=np.float64)
    for i, sym in enumerate(elems):
        po, ph = a3_arm["tt_pair_force_balance"][f"{sym}-O"], a3_arm["tt_pair_force_balance"][f"{sym}-H"]
        ido, idh, iro, irh = hzp.ray_tt_shell_integrals(xyz_in, rv + r_w, i, po["b_ang_inv"], ph["b_ang_inv"], n_rays=2048)
        vdw_w[i] = -rho_tet * (po["C6_kcal_A6"] * ido + 2.0 * ph["C6_kcal_A6"] * idh) + rho_tet * (po["A_kcal"] * iro + 2.0 * ph["A_kcal"] * irh)
        pc, pho = a4_arm["tt_oil_pair_force_balance"][f"{sym}-C"], a4_arm["tt_oil_pair_force_balance"][f"{sym}-H"]
        idc, idho, irc, irho = hzp.ray_tt_shell_integrals(xyz_in, rv + r_c, i, pc["b_ang_inv"], pho["b_ang_inv"], n_rays=2048)
        vdw_o[i] = -rho_ch2 * f_rel * (pc["C6_kcal_A6"] * idc + 2.0 * pho["C6_kcal_A6"] * idho) + rho_ch2 * f_rel * (pc["A_kcal"] * irc + 2.0 * pho["A_kcal"] * irho)
    hidx = [i for i, s in enumerate(elems) if s != "H"]
    if hidx:
        hpar = {i: int(np.argmin([np.linalg.norm(xyz_in[i] - xyz_in[h]) for h in hidx])) for i, s in enumerate(elems) if s == "H"}
        groups = [[hi] + [i for i, p in hpar.items() if p == k] for k, hi in enumerate(hidx)]
        A_h, _ = sa7.exact_per_atom_minkowski_A_H(xyz_in[hidx], rv[hidx] + r_w)
    else:
        groups = []
        A_h = np.zeros(0, dtype=np.float64)
    Pw, Nw, Ww, own_w = sa7.build_ses_with_owners(xyz_in, rv, r_w, chg_xyz=xyz_in, n_pts=194)
    op_w = sda.build_iefpcm_operator(Pw, Nw, Ww, eps_w)
    Po, No, Wo, own_o = sa7.build_union_spheres_with_owners(xyz_in, rv + r_c, chg_xyz=xyz_in, n_pts=194)
    op_o = sda.build_iefpcm_operator(Po, No, Wo, eps_o)
    qw = op_w["Q_rf_au"] @ np.asarray(wq["Phi_sol_au"], dtype=np.float64)
    qo = op_o["Q_rf_au"] @ np.asarray(oq["Phi_sol_au"], dtype=np.float64)
    gt_w = sa8.maxwell_stress_tessera_energy(float(wq["G_QM_SCRF_kcal"]), qw, Ww)
    gt_o = sa8.maxwell_stress_tessera_energy(float(oq["G_QM_SCRF_kcal"]), qo, Wo)
    ew_g = np.array([float(np.sum(sa7._accumulate_by_owners(gt_w, own_w, n_at)[g])) for g in groups], dtype=np.float64) if groups else np.zeros(0)
    eo_g = np.array([float(np.sum(sa7._accumulate_by_owners(gt_o, own_o, n_at)[g])) for g in groups], dtype=np.float64) if groups else np.zeros(0)
    el_g = ew_g - eo_g
    modes_out = {}
    for mode in ("living", "frozen"):
        clr_m = sa7.curved_clr_water_tension(r_eff_w, r_oo, gamma_cp, r_b, c_b, k_b, v_b, mode)
        wc_w = c0_w * float(chi) * (A_i / a_vdw) + c1_w * H_i + clr_m["gamma_kcal_per_A2"] * A_i
        wc_o = c0_o * float(chi) * (A_i / a_vdw) + c1_o * H_i + g_o * A_i
        np_g = np.array([float(np.sum(((wc_w + vdw_w) - (wc_o + vdw_o))[g])) for g in groups], dtype=np.float64) if groups else np.zeros(0)
        np_tot = float(np.sum((wc_w + vdw_w) - (wc_o + vdw_o)))
        el_tot = float(wq["G_QM_SCRF_kcal"]) - float(oq["G_QM_SCRF_kcal"])
        modes_out[mode] = {
            "np_g": np_g.tolist(),
            "el_g": el_g.tolist(),
            "tot_g": (np_g + el_g).tolist(),
            "np_tot": np_tot,
            "el_tot": el_tot,
            "dG_mol": np_tot + el_tot,
        }

    return sp, {
        "heavy_sasa_water_A2": A_h.tolist(),
        "ew_g_kcal": ew_g.tolist(),
        "eo_g_kcal": eo_g.tolist(),
        "modes": modes_out,
    }


def compute_block2_stageB1(cfg: Dict[str, Any], max_workers: int = 8) -> Dict[str, Any]:
    b3_a, b4_a = cfg["b3_a"], cfg["b4_a"]
    b1_a3, b1_a4 = cfg["b1_a3"], cfg["b1_a4"]
    b2_a5, b2_a6, b2_a8 = cfg["b2_a5"], cfg["b2_a6"], cfg["b2_a8"]

    mol_specs = {sp: {"symbols": list(r["symbols"]), "xyz_ang": list(r["xyz_ang"])} for sp, r in b4_a["species"].items()}
    mol_specs["NMA"] = {"symbols": list(b3_a["nma"]["trans"]["symbols"]), "xyz_ang": list(b3_a["nma"]["trans"]["xyz_ang"])}
    mol_specs["Ac_Pyr"] = {"symbols": list(b2_a5["ac_pyr_ab_initio"]["symbols"]), "xyz_ang": list(b2_a5["ac_pyr_ab_initio"]["xyz_ang"])}
    a6_sp = b2_a6["arms"]["living"]["species"]

    a3_arm = b1_a3["by_arm"]["living"]
    a4_arm = b1_a4["by_arm"]["living"]
    rho_tet = float(b1_a3["rho_tet_A_inv3"])
    r_oo = float(b1_a3["R_OO_polished_ang"])
    gamma_cp = float(b1_a3["gamma_CP_kcal_per_A2"])

    all_sp = sorted(mol_specs.keys())
    tasks = [
        (sp, mol_specs[sp], a6_sp[sp]["water_qm"], a6_sp[sp]["oil_qm"],
         cfg["rv_el"], a3_arm, a4_arm, rho_tet, r_oo, gamma_cp,
         cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"])
        for sp in all_sp
    ]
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
    for sp in E3_SPECIES:
        xyz0 = np.asarray(mol_specs[sp]["xyz_ang"], dtype=np.float64)
        for op_tag, R_op in (("e3_rot", R_rot), ("e3_refl", R_refl)):
            er = a6_sp[sp]["e3_qm_scrf_raw"][op_tag]
            ms_t = {"symbols": mol_specs[sp]["symbols"], "xyz_ang": (xyz0 @ R_op.T + T_shift).tolist()}
            wq_t = {"Phi_sol_au": er["water_Phi_sol_au"], "G_QM_SCRF_kcal": float(er["water_G_QM_SCRF_kcal"])}
            oq_t = {"Phi_sol_au": er["oil_Phi_sol_au"], "G_QM_SCRF_kcal": float(er["oil_G_QM_SCRF_kcal"])}
            tasks.append((f"{sp}__{op_tag}", ms_t, wq_t, oq_t,
                          cfg["rv_el"], a3_arm, a4_arm, rho_tet, r_oo, gamma_cp,
                          cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"]))

    raw_results: Dict[str, Any] = {}
    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            for sp, rec in ex.map(_species_split_worker, tasks):
                raw_results[sp] = rec
    else:
        for t in tasks:
            sp, rec = _species_split_worker(t)
            raw_results[sp] = rec
    species_out = {sp: raw_results[sp] for sp in all_sp}

    max_a8_anchor_err = 0.0
    a8_anchor_refs: Dict[str, Any] = {}
    for sp in all_sp:
        a8_anchor_refs[sp] = {}
        for mode in ("living", "frozen"):
            ref_mt = [float(x) for x in b2_a8["species"][sp]["modes"][mode]["by_method"]["MaxStress_tess"]["grp_dG_o2w_kcal"]]
            ref_mol = float(b2_a8["species"][sp]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"])
            a8_anchor_refs[sp][mode] = {"grp_dG_o2w_kcal": ref_mt, "dG_mol": ref_mol}
            got_mt = species_out[sp]["modes"][mode]["tot_g"]
            if ref_mt:
                max_a8_anchor_err = max(max_a8_anchor_err, float(np.max(np.abs(np.asarray(got_mt) - np.asarray(ref_mt)))))
            max_a8_anchor_err = max(max_a8_anchor_err, abs(float(species_out[sp]["modes"][mode]["dG_mol"]) - ref_mol))

    tables_out: Dict[str, Any] = {}
    max_orb_sig_err = 0.0
    max_orb_dg_err = 0.0
    min_sigma_np = 1e9
    max_sigma_el = -1e9

    for mode in ("living", "frozen"):
        sigma_np: Dict[str, Dict[str, float]] = {"GLY": {}}
        sigma_el: Dict[str, Dict[str, float]] = {"GLY": {}}
        sigma_tot: Dict[str, Dict[str, float]] = {"GLY": {}}
        dG_np: Dict[str, Dict[str, float]] = {"GLY": {}}
        dG_el: Dict[str, Dict[str, float]] = {"GLY": {}}
        dG_tot: Dict[str, Dict[str, float]] = {"GLY": {}}
        ref_area: Dict[str, Dict[str, float]] = {"GLY": {}}

        for aa, pnames in ANALOG_HEAVY_TO_PDB.items():
            rec = species_out[aa]
            ah = rec["heavy_sasa_water_A2"]
            npg = rec["modes"][mode]["np_g"]
            elg = rec["modes"][mode]["el_g"]
            a_bn: Dict[str, float] = {}
            np_bn: Dict[str, float] = {}
            el_bn: Dict[str, float] = {}
            cnt_bn: Dict[str, int] = {}
            for nm, av, nv, ev in zip(pnames, ah, npg, elg):
                a_bn[nm] = a_bn.get(nm, 0.0) + float(av)
                np_bn[nm] = np_bn.get(nm, 0.0) + float(nv)
                el_bn[nm] = el_bn.get(nm, 0.0) + float(ev)
                cnt_bn[nm] = cnt_bn.get(nm, 0) + 1

            s_np_m, s_el_m, s_tot_m = {}, {}, {}
            d_np_m, d_el_m, d_tot_m, r_a_m = {}, {}, {}, {}
            for orbit in SYMMETRY_ORBITS[aa]:
                den = sum(a_bn[nm] for nm in orbit)
                n_cnt = sum(cnt_bn[nm] for nm in orbit)
                num_np = sum(np_bn[nm] for nm in orbit)
                num_el = sum(el_bn[nm] for nm in orbit)
                snp = num_np / den
                sel = num_el / den
                stot = (num_np + num_el) / den
                dnp = num_np / float(n_cnt)
                delv = num_el / float(n_cnt)
                dtot = (num_np + num_el) / float(n_cnt)
                aorb = den / float(n_cnt)
                for nm in orbit:
                    s_np_m[nm] = snp
                    s_el_m[nm] = sel
                    s_tot_m[nm] = stot
                    d_np_m[nm] = dnp
                    d_el_m[nm] = delv
                    d_tot_m[nm] = dtot
                    r_a_m[nm] = aorb
                    min_sigma_np = min(min_sigma_np, snp)
                    max_sigma_el = max(max_sigma_el, sel)

            tot_mol = float(rec["modes"][mode]["dG_mol"])
            reconst_sig = sum(s_tot_m[nm] * float(av) for nm, av in zip(pnames, ah))
            reconst_dg = sum(d_tot_m[nm] for nm in pnames)
            max_orb_sig_err = max(max_orb_sig_err, abs(reconst_sig - tot_mol))
            max_orb_dg_err = max(max_orb_dg_err, abs(reconst_dg - tot_mol))

            sigma_np[aa], sigma_el[aa], sigma_tot[aa] = s_np_m, s_el_m, s_tot_m
            dG_np[aa], dG_el[aa], dG_tot[aa] = d_np_m, d_el_m, d_tot_m
            ref_area[aa] = r_a_m

        ac_r = species_out["Ac_Pyr"]
        nm_r = species_out["NMA"]
        a_pro_3 = 0.75 * sum(float(ac_r["heavy_sasa_water_A2"][idx]) for idx in (1, 2, 3, 4))
        np_pro = float(ac_r["modes"][mode]["np_tot"]) - float(nm_r["modes"][mode]["np_tot"])
        el_pro = float(ac_r["modes"][mode]["el_tot"]) - float(nm_r["modes"][mode]["el_tot"])
        if el_pro > 0.0:
            np_pro += el_pro
            el_pro = 0.0
        snp_p = np_pro / a_pro_3
        sel_p = el_pro / a_pro_3
        stot_p = (np_pro + el_pro) / a_pro_3
        min_sigma_np = min(min_sigma_np, snp_p)
        max_sigma_el = max(max_sigma_el, sel_p)
        sigma_np["PRO"] = {k: snp_p for k in ("CB", "CG", "CD")}
        sigma_el["PRO"] = {k: sel_p for k in ("CB", "CG", "CD")}
        sigma_tot["PRO"] = {k: stot_p for k in ("CB", "CG", "CD")}
        dG_np["PRO"] = {k: np_pro / 3.0 for k in ("CB", "CG", "CD")}
        dG_el["PRO"] = {k: el_pro / 3.0 for k in ("CB", "CG", "CD")}
        dG_tot["PRO"] = {k: (np_pro + el_pro) / 3.0 for k in ("CB", "CG", "CD")}
        ref_area["PRO"] = {k: a_pro_3 / 3.0 for k in ("CB", "CG", "CD")}

        a7_dg = b2_a8["modes"][mode]["A7_tess"]["dG_atom"]
        a7_sig = b2_a8["modes"][mode]["A7_tess"]["sigma_atom"]

        tables_out[mode] = {
            "sigma_np": sigma_np, "sigma_el": sigma_el, "sigma_tot": sigma_tot,
            "dG_np": dG_np, "dG_el": dG_el, "dG_tot": dG_tot,
            "ref_area": ref_area,
            "a7_tess_dG_atom": a7_dg,
            "a7_tess_sigma_atom": a7_sig,
        }

    e3_sig_errs: Dict[str, float] = {}
    e3_dg_errs: Dict[str, float] = {}
    for sp in E3_SPECIES:
        se_max = 0.0
        de_max = 0.0
        pnames = ANALOG_HEAVY_TO_PDB[sp]
        for op_tag in ("e3_rot", "e3_refl"):
            dec_t = raw_results[f"{sp}__{op_tag}"]
            ah_t = dec_t["heavy_sasa_water_A2"]
            npg_t = dec_t["modes"]["living"]["np_g"]
            elg_t = dec_t["modes"]["living"]["el_g"]
            a_bn: Dict[str, float] = {}; np_bn: Dict[str, float] = {}; el_bn: Dict[str, float] = {}; cnt_bn: Dict[str, int] = {}
            for nm, av, nv, ev in zip(pnames, ah_t, npg_t, elg_t):
                a_bn[nm] = a_bn.get(nm, 0.0) + float(av)
                np_bn[nm] = np_bn.get(nm, 0.0) + float(nv)
                el_bn[nm] = el_bn.get(nm, 0.0) + float(ev)
                cnt_bn[nm] = cnt_bn.get(nm, 0) + 1
            for orb in SYMMETRY_ORBITS[sp]:
                den = sum(a_bn[nm] for nm in orb)
                ncnt = float(sum(cnt_bn[nm] for nm in orb))
                snp_t = sum(np_bn[nm] for nm in orb) / den
                sel_t = sum(el_bn[nm] for nm in orb) / den
                dnp_t = sum(np_bn[nm] for nm in orb) / ncnt
                del_t = sum(el_bn[nm] for nm in orb) / ncnt
                for nm in orb:
                    se_max = max(
                        se_max,
                        abs(snp_t - tables_out["living"]["sigma_np"][sp][nm]),
                        abs(sel_t - tables_out["living"]["sigma_el"][sp][nm]),
                        abs((snp_t + sel_t) - tables_out["living"]["sigma_tot"][sp][nm]),
                    )
                    de_max = max(
                        de_max,
                        abs(dnp_t - tables_out["living"]["dG_np"][sp][nm]),
                        abs(del_t - tables_out["living"]["dG_el"][sp][nm]),
                        abs((dnp_t + del_t) - tables_out["living"]["dG_tot"][sp][nm]),
                    )
        e3_sig_errs[sp] = float(se_max)
        e3_dg_errs[sp] = float(de_max)

    return {
        "schema": "rung31_stageB1_block2_v1_1",
        "max_stageA8_maxstress_tess_anchor_err_kcal": max_a8_anchor_err,
        "max_orbit_sigma_conservation_err_kcal": max_orb_sig_err,
        "max_orbit_dG_conservation_err_kcal": max_orb_dg_err,
        "min_sigma_np_kcal_per_A2": min_sigma_np,
        "max_sigma_el_kcal_per_A2": max_sigma_el,
        "e3_refl_sigma_errs": e3_sig_errs,
        "e3_refl_dG_errs": e3_dg_errs,
        "max_e3_refl_sigma_err": max(e3_sig_errs.values()),
        "max_e3_refl_dG_err": max(e3_dg_errs.values()),
        "analog_heavy_to_pdb": {k: list(v) for k, v in ANALOG_HEAVY_TO_PDB.items()},
        "stageA8_anchor_refs": a8_anchor_refs,
        "species": species_out,
        "tables": tables_out,
    }


# =============================================================================
# Shared Conformation Scoring Helpers (Phase 5 & Blind X-Ray 10-PDB Panel)
# =============================================================================

def score_conformation_energies(
    seq_names: Sequence[str],
    sc_named: Sequence[Sequence[Tuple[str, str, np.ndarray]]],
    fold_a: Sequence[Sequence[float]],
    self_a: Sequence[Sequence[float]],
    css_set: set,
    sites: Sequence[Dict[str, Any]],
    smap_p: Dict[Tuple[int, int], int],
    edges: Sequence[Tuple[int, int, float, bool, float]],
    I_val: np.ndarray,
    tables_mode: Dict[str, Any],
    kappa: float,
    e_hb0: float,
    atom_type_to_id: Optional[Dict[Tuple[str, str], int]] = None,
) -> Tuple[Dict[str, float], List[List[float]]]:
    """Evaluate all Stage B.1 transfer energy mechanisms on one packed conformation."""
    sig_np = tables_mode["sigma_np"]
    sig_el = tables_mode["sigma_el"]
    exch_hb = np.zeros(len(sites), dtype=np.float64)
    for di, ai, hv, _, _ in edges:
        eh = 0.5 * hv * e_hb0
        if di >= 0:
            exch_hb[di] += eh
        if ai >= 0:
            exch_hb[ai] += eh

    e_np = 0.0
    e_lin_unc = 0.0
    e_lin_comp = 0.0
    e_born_unc = 0.0
    e_born_occl = 0.0
    e_born_cap_hb = 0.0
    compact_rows: List[List[float]] = []

    for i, aa in enumerate(seq_names):
        if aa == "GLY":
            continue
        eff = "CSS" if (aa == "CYS" and i in css_set) else aa
        for k, (an, _, _) in enumerate(sc_named[i]):
            sa_v = float(self_a[i][k])
            fa_v = float(fold_a[i][k])
            if sa_v < 1e-6:
                continue
            bur_a = max(0.0, sa_v - fa_v)
            b_a = max(0.0, min(1.0, bur_a / sa_v))
            snp = float(sig_np[eff][an])
            sel = float(sig_el[eff][an])
            e_np += -snp * bur_a
            dg_el_full = max(0.0, -sel * sa_v)
            sidx = smap_p.get((i, k))
            iv = float(I_val[sidx]) if sidx is not None else 0.0
            ehb = float(exch_hb[sidx]) if sidx is not None else 0.0

            e_lin_unc += dg_el_full * b_a
            e_lin_comp += dg_el_full * b_a * (1.0 - iv)
            fb_u = gauss_born_f(b_a, kappa)
            e_born_unc += dg_el_full * fb_u
            e_born_occl += dg_el_full * gauss_born_f(b_a * (1.0 - iv), kappa)
            e_born_cap_hb += max(0.0, dg_el_full * fb_u - ehb)
            if atom_type_to_id is not None:
                compact_rows.append([atom_type_to_id[(eff, an)], bur_a, sa_v, iv, ehb])

    energies = {
        "e_np": float(e_np),
        "lin_unc": float(e_np + e_lin_unc),
        "lin_comp": float(e_np + e_lin_comp),
        "born_unc": float(e_np + e_born_unc),
        "born_occl": float(e_np + e_born_occl),
        "born_cap_hb": float(e_np + e_born_cap_hb),
    }
    return energies, compact_rows


# =============================================================================
# Block 3: Reused Phase 5 (1VII, 1CRN, 1PGB) Dev/Regression Benchmark
# =============================================================================

def _p5_conf_worker(args):
    (cid, seq_n, aa_c, bb, atom_arm, el_by_sym, rv_el, r_xh,
     r_w, r_b, c_b, k_b, v_b, kappa, e_hb0, k_pauli, tables_all, atype_to_id) = args
    css_bb = {idx for i, j, _ in sa7.detect_disulfides_backbone(seq_n, bb) for idx in (i, j)}
    out: Dict[str, Any] = {}
    for pack_mode, pc_flag in (("clash_only", False), ("polar_coupled_living", True)):
        _, sc_n, e_cl = pack_polar_coupled_sidechains(
            aa_c, bb, atom_arm, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, e_hb0, k_pauli,
            mode="living", polar_coupled=pc_flag, n_passes=2, css_set=css_bb,
        )
        fold_a, self_a = sa7.compute_per_atom_exposed_and_self_sasa(seq_n, bb, sc_n, el_by_sym, r_w)
        sites, smap_p = build_polar_sites(seq_n, bb, sc_n, css_bb)
        p_res: Dict[str, Any] = {"e_pauli_clash": float(e_cl), "max_fp_res": 0.0, "max_fp_res_living": 0.0, "max_fp_res_frozen": 0.0}
        for m in ("living", "frozen"):
            edges, Iv, _, res_m = solve_directed_clr_network(
                sites, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, m, True, True, 2, "comp"
            )
            p_res["max_fp_res"] = max(p_res["max_fp_res"], float(res_m))
            p_res[f"max_fp_res_{m}"] = max(p_res[f"max_fp_res_{m}"], float(res_m))
            save_rows = (pack_mode == "clash_only" and m == "living")
            en, crows = score_conformation_energies(
                seq_n, sc_n, fold_a, self_a, css_bb, sites, smap_p, edges, Iv,
                tables_all[m], kappa, e_hb0, atype_to_id if save_rows else None,
            )
            p_res[m] = en
            if save_rows:
                p_res["compact_atoms_living"] = crows
            if pack_mode == "clash_only" and m == "living":
                edges_sp, Iv_sp, _, res_sp = solve_directed_clr_network(
                    sites, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "pure_same"
                )
                p_res["max_fp_res"] = max(p_res["max_fp_res"], float(res_sp))
                p_res["max_fp_res_living"] = max(p_res["max_fp_res_living"], float(res_sp))
                en_sp, _ = score_conformation_energies(
                    seq_n, sc_n, fold_a, self_a, css_bb, sites, smap_p, edges_sp, Iv_sp,
                    tables_all["living"], kappa, e_hb0, None,
                )
                p_res["same_pol_ctrl"] = en_sp
                edges_ac, Iv_ac = compute_carbon_crowding_ctrl(
                    seq_n, bb, sc_n, sites, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", 2
                )
                en_ac, _ = score_conformation_energies(
                    seq_n, sc_n, fold_a, self_a, css_bb, sites, smap_p, edges_ac, Iv_ac,
                    tables_all["living"], kappa, e_hb0, None,
                )
                p_res["apolar_c_ctrl"] = en_ac
        out[pack_mode] = p_res
    return cid, out


def compute_block3_stageB1(cfg: Dict[str, Any], b2: Dict[str, Any], max_workers: int = 8) -> Dict[str, Any]:
    inputs = json.loads(gzip.open(HYD_DOC / "inputs.json.gz", "rt", encoding="utf-8").read())
    labels = json.loads(gzip.open(HYD_DOC / "labels.json.gz", "rt", encoding="utf-8").read())
    graded = json.loads(gzip.open(HYD_DOC / "graded.json.gz", "rt", encoding="utf-8").read())
    ntraj = json.loads(gzip.open(HYD_DOC / "native_trajectories.json.gz", "rt", encoding="utf-8").read())

    tables_all = b2["tables"]
    all_atom_types = [
        (aa, an)
        for aa in sorted(tables_all["living"]["sigma_np"].keys()) if aa != "GLY"
        for an in SC_ATOM_NAMES[aa]
    ]
    atype_to_id = {t: idx for idx, t in enumerate(all_atom_types)}

    seq_by_pid: Dict[str, List[int]] = {}
    for it, lab in zip(inputs["items"], labels["cases"]):
        seq_by_pid.setdefault(str(lab["target"]).lower(), list(it["sequence"]))

    common_args = (
        cfg["atom_arm"], cfg["el_by_sym"], cfg["rv_el"], cfg["r_xh"],
        cfg["r_w"], cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"],
        cfg["kappa"], cfg["e_hb0"], cfg["k_pauli"], tables_all, atype_to_id,
    )
    jobs = []
    for pid in ("1crn", "1pgb", "1vii"):
        aa_c = np.asarray(seq_by_pid[pid], dtype=np.int32)
        jobs.append((f"nat_{pid}", [AA_ORDER_20[int(c)] for c in aa_c], aa_c, np.asarray(ntraj[pid]["neutral"]["bb"], dtype=np.float64)) + common_args)
    for i, it in enumerate(inputs["items"]):
        aa_c = np.asarray(it["sequence"], dtype=np.int32)
        jobs.append((f"dec_{i}", [AA_ORDER_20[int(c)] for c in aa_c], aa_c, np.asarray(it["bb"], dtype=np.float64)) + common_args)

    evals: Dict[str, Any] = {}
    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            for cid, res in ex.map(_p5_conf_worker, jobs):
                evals[cid] = res
    else:
        for j in jobs:
            cid, res = _p5_conf_worker(j)
            evals[cid] = res

    pairs = graded["pairs"]
    nat_meta = {
        p: {
            "score_common": float(ntraj[p]["neutral"]["score_common"]),
            "burial": float(ntraj[p]["initial"]["terms"]["burial"]),
            "polar_fwd_sc": float(ntraj[p]["neutral"]["polar_fwd_sc"]),
            "clash": float(ntraj[p]["neutral"]["clash"]),
        }
        for p in ("1crn", "1pgb", "1vii")
    }
    dec_meta = [
        {
            "target": str(labels["cases"][i]["target"]).lower(),
            "score_common": float(graded["cases"][i]["neutral"]["score_common"]),
            "burial": float(graded["cases"][i]["neutral"]["burial"]),
            "polar_fwd_sc": float(graded["cases"][i]["neutral"]["polar_fwd_sc"]),
            "clash": float(graded["cases"][i]["neutral"]["clash"]),
        }
        for i in range(len(inputs["items"]))
    ]

    def _grade_energies(nat_e: Dict[str, float], dec_e: Sequence[float]) -> Dict[str, Any]:
        wins = ext = cmp_w = 0
        by_t = {"1crn": 0, "1pgb": 0, "1vii": 0}
        gaps = []
        for pk in sorted(pairs.keys()):
            t, fam = pk.split("_")[0], pk.split("_")[1]
            for ni, fi in pairs[pk]:
                g = float(dec_e[fi] - dec_e[ni])
                gaps.append(g)
                if g > 0.0:
                    wins += 1
                    by_t[t] += 1
                    if fam == "extended":
                        ext += 1
                    else:
                        cmp_w += 1
        dbn = {"1crn": 0, "1pgb": 0, "1vii": 0}
        for i, dm in enumerate(dec_meta):
            t = dm["target"]
            if dec_e[i] < nat_e[t]:
                dbn[t] += 1
        return {
            "n_pairs": len(gaps),
            "wins_total": int(wins),
            "accuracy": float(wins / len(gaps)),
            "wins_extended": int(ext),
            "wins_compact": int(cmp_w),
            "wins_by_target": by_t,
            "mean_gap": float(fmean(gaps)),
            "decoys_below_native": dbn,
            "total_below_native": int(sum(dbn.values())),
        }

    arms_out: Dict[str, Any] = {}
    for pack_mode in ("clash_only", "polar_coupled_living"):
        for sub_clash in (False, True):
            tag_cl = "unified_pauli_clash" if sub_clash else "legacy_clash"
            for m in ("living", "frozen"):
                for mech in ("lin_unc", "lin_comp", "born_unc", "born_occl", "born_cap_hb"):
                    arm_name = f"{pack_mode}__{tag_cl}__{m}__{mech}"
                    nat_e = {
                        p: nat_meta[p]["score_common"] - nat_meta[p]["burial"] - nat_meta[p]["polar_fwd_sc"]
                           + float(evals[f"nat_{p}"][pack_mode][m][mech])
                           + (float(evals[f"nat_{p}"][pack_mode]["e_pauli_clash"]) - nat_meta[p]["clash"] if sub_clash else 0.0)
                        for p in ("1crn", "1pgb", "1vii")
                    }
                    dec_e = [
                        dec_meta[i]["score_common"] - dec_meta[i]["burial"] - dec_meta[i]["polar_fwd_sc"]
                        + float(evals[f"dec_{i}"][pack_mode][m][mech])
                        + (float(evals[f"dec_{i}"][pack_mode]["e_pauli_clash"]) - dec_meta[i]["clash"] if sub_clash else 0.0)
                        for i in range(len(dec_meta))
                    ]
                    arms_out[arm_name] = _grade_energies(nat_e, dec_e)
        if pack_mode == "clash_only":
            for ctrl_k in ("same_pol_ctrl", "apolar_c_ctrl"):
                for mech in ("born_occl", "born_cap_hb"):
                    nat_e = {
                        p: nat_meta[p]["score_common"] - nat_meta[p]["burial"] - nat_meta[p]["polar_fwd_sc"]
                           + float(evals[f"nat_{p}"]["clash_only"][ctrl_k][mech])
                        for p in ("1crn", "1pgb", "1vii")
                    }
                    dec_e = [
                        dec_meta[i]["score_common"] - dec_meta[i]["burial"] - dec_meta[i]["polar_fwd_sc"]
                        + float(evals[f"dec_{i}"]["clash_only"][ctrl_k][mech])
                        for i in range(len(dec_meta))
                    ]
                    arms_out[f"clash_only__legacy_clash__{ctrl_k}__{mech}"] = _grade_energies(nat_e, dec_e)

    base_snp = np.array([float(tables_all["living"]["sigma_np"][aa][an]) for aa, an in all_atom_types], dtype=np.float64)
    base_sel = np.array([float(tables_all["living"]["sigma_el"][aa][an]) for aa, an in all_atom_types], dtype=np.float64)
    kappa = cfg["kappa"]

    def _unpack_conf(cid: str):
        rows = evals[cid]["clash_only"]["compact_atoms_living"]
        if not rows:
            return np.zeros(0, dtype=np.int32), np.zeros(0), np.zeros(0), np.zeros(0), np.zeros(0), np.zeros(0)
        arr = np.asarray(rows, dtype=np.float64)
        tids = arr[:, 0].astype(np.int32)
        bur_a, sa_v, iv, ehb = arr[:, 1], arr[:, 2], arr[:, 3], arr[:, 4]
        b_a = np.clip(bur_a / sa_v, 0.0, 1.0)
        fb_u = b_a / (kappa * (1.0 - b_a) + b_a)
        b_eff = b_a * (1.0 - iv)
        fb_o = b_eff / (kappa * (1.0 - b_eff) + b_eff)
        return tids, bur_a, sa_v, fb_u, fb_o, ehb

    dec_unpacked = [_unpack_conf(f"dec_{i}") for i in range(len(dec_meta))]
    dec_base_off = np.array([dm["score_common"] - dm["burial"] - dm["polar_fwd_sc"] for dm in dec_meta], dtype=np.float64)
    obs_wins_occl = int(arms_out["clash_only__legacy_clash__living__born_occl"]["wins_total"])
    obs_wins_cap = int(arms_out["clash_only__legacy_clash__living__born_cap_hb"]["wins_total"])

    shuf_occl_wins: List[int] = []
    shuf_cap_wins: List[int] = []
    pair_list = [(ni, fi) for pk in sorted(pairs.keys()) for ni, fi in pairs[pk]]
    for sd in SHUFFLE_SEEDS_B1:
        rng = np.random.default_rng(sd)
        perm = rng.permutation(len(all_atom_types))
        p_snp, p_sel = base_snp[perm], base_sel[perm]
        eo_arr = np.empty(len(dec_meta), dtype=np.float64)
        ec_arr = np.empty(len(dec_meta), dtype=np.float64)
        for i, (tids, bur_a, sa_v, fb_u, fb_o, ehb) in enumerate(dec_unpacked):
            e_np_v = float(np.sum(-p_snp[tids] * bur_a))
            dg_el = np.maximum(0.0, -p_sel[tids] * sa_v)
            eo_arr[i] = dec_base_off[i] + e_np_v + float(np.sum(dg_el * fb_o))
            ec_arr[i] = dec_base_off[i] + e_np_v + float(np.sum(np.maximum(0.0, dg_el * fb_u - ehb)))
        shuf_occl_wins.append(sum(1 for ni, fi in pair_list if eo_arr[fi] > eo_arr[ni]))
        shuf_cap_wins.append(sum(1 for ni, fi in pair_list if ec_arr[fi] > ec_arr[ni]))

    ge_occl = sum(1 for w in shuf_occl_wins if w >= obs_wins_occl)
    ge_cap = sum(1 for w in shuf_cap_wins if w >= obs_wins_cap)
    max_fp_p5 = max(
        float(evals[cid][pm]["max_fp_res"])
        for cid in evals
        for pm in ("clash_only", "polar_coupled_living")
    )
    max_fp_p5_liv = max(
        float(evals[cid][pm]["max_fp_res_living"])
        for cid in evals
        for pm in ("clash_only", "polar_coupled_living")
    )
    max_fp_p5_frz = max(
        float(evals[cid][pm]["max_fp_res_frozen"])
        for cid in evals
        for pm in ("clash_only", "polar_coupled_living")
    )

    raw_confs = {cid: evals[cid] for cid in sorted(evals.keys())}
    return {
        "schema": "rung31_stageB1_block3_phase5_v1_1",
        "scope_disclosure": "Reused 3-target development/regression benchmark (non-blind); blind confirmatory validation is strictly in Block 4.",
        "max_fp_residual": max_fp_p5,
        "max_fp_residual_living": max_fp_p5_liv,
        "max_fp_residual_frozen": max_fp_p5_frz,
        "atom_types": [list(t) for t in all_atom_types],
        "nat_meta": nat_meta,
        "dec_meta": dec_meta,
        "pairs": {pk: pairs[pk] for pk in sorted(pairs.keys())},
        "arms": arms_out,
        "shuffle_null_200": {
            "seeds": [SHUFFLE_SEEDS_B1[0], SHUFFLE_SEEDS_B1[-1]],
            "n_perms": len(SHUFFLE_SEEDS_B1),
            "born_occl": {
                "obs_wins": obs_wins_occl,
                "mean_wins": float(fmean(shuf_occl_wins)),
                "max_wins": int(max(shuf_occl_wins)),
                "n_ge_obs": int(ge_occl),
                "empirical_p_one_sided": float((ge_occl + 1) / (len(SHUFFLE_SEEDS_B1) + 1)),
            },
            "born_cap_hb": {
                "obs_wins": obs_wins_cap,
                "mean_wins": float(fmean(shuf_cap_wins)),
                "max_wins": int(max(shuf_cap_wins)),
                "n_ge_obs": int(ge_cap),
                "empirical_p_one_sided": float((ge_cap + 1) / (len(SHUFFLE_SEEDS_B1) + 1)),
            },
        },
        "raw_confs": raw_confs,
    }


# =============================================================================
# Block 4: Strictly Blind Atomic-Resolution X-Ray 10-PDB Confirmatory Panel
# =============================================================================

def _sc_rmsd(seq: Sequence[str], sc_ref, sc_test, polar_only: bool = False) -> float:
    sq: List[float] = []
    for i, aa in enumerate(seq):
        if aa == "GLY":
            continue
        rmap = {an: pt for an, _, pt in sc_ref[i]}
        tmap = {an: pt for an, _, pt in sc_test[i]}
        for an, pt in rmap.items():
            if polar_only and (aa, an) not in SC_POLAR_META:
                continue
            if an in tmap:
                sq.append(float(np.sum((pt - tmap[an]) ** 2)))
    return math.sqrt(fmean(sq)) if sq else 0.0


def _blind_pdb_base_worker(args):
    (pid, fp_str, atom_arm, el_by_sym, rv_el, r_xh,
     r_w, r_b, c_b, k_b, v_b, kappa, e_hb0, k_pauli, tables_all) = args
    fp = Path(fp_str)
    ch, seq, aac, bb, sc_cry = sa7.parse_pdb_named_heavy(fp)
    css_cry = {idx for i, j, _ in sa7.detect_disulfides_crystal(seq, sc_cry) for idx in (i, j)}
    css_bb = {idx for i, j, _ in sa7.detect_disulfides_backbone(seq, bb) for idx in (i, j)}

    # 1. Crystal geometry SASA + networks + carbon-crowding control
    f_cry, s_cry = sa7.compute_per_atom_exposed_and_self_sasa(seq, bb, sc_cry, el_by_sym, r_w)
    sites_cry, smap_cry = build_polar_sites(seq, bb, sc_cry, css_cry)
    e_cry_l, Iv_cry_l, _, r1 = solve_directed_clr_network(sites_cry, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "comp")
    e_cry_f, Iv_cry_f, _, r2 = solve_directed_clr_network(sites_cry, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "frozen", True, True, 2, "comp")
    _, Iv_cry_pc, _, r3 = solve_directed_clr_network(sites_cry, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "pure_comp")
    _, Iv_cry_ps, _, r4 = solve_directed_clr_network(sites_cry, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "pure_same")
    _, Iv_cry_ac = compute_carbon_crowding_ctrl(seq, bb, sc_cry, sites_cry, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", 2)

    # 2. Three zero-parameter stripped-backbone reconstructions (passing backbone css_bb consistently!)
    _, sc_cl, _ = pack_polar_coupled_sidechains(aac, bb, atom_arm, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, e_hb0, k_pauli, "living", False, 2, css_set=css_bb)
    _, sc_pl, _ = pack_polar_coupled_sidechains(aac, bb, atom_arm, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, e_hb0, k_pauli, "living", True, 2, css_set=css_bb)
    _, sc_pf, _ = pack_polar_coupled_sidechains(aac, bb, atom_arm, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, e_hb0, k_pauli, "frozen", True, 2, css_set=css_bb)

    f_cl, s_cl = sa7.compute_per_atom_exposed_and_self_sasa(seq, bb, sc_cl, el_by_sym, r_w)
    f_pl, s_pl = sa7.compute_per_atom_exposed_and_self_sasa(seq, bb, sc_pl, el_by_sym, r_w)
    f_pf, s_pf = sa7.compute_per_atom_exposed_and_self_sasa(seq, bb, sc_pf, el_by_sym, r_w)

    sites_cl, smap_cl = build_polar_sites(seq, bb, sc_cl, css_bb)
    sites_pl, smap_pl = build_polar_sites(seq, bb, sc_pl, css_bb)
    sites_pf, smap_pf = build_polar_sites(seq, bb, sc_pf, css_bb)

    # Full 2x2 packing x scoring evaluation (unconfounded common-ruler G4c.3!) + same-polarity causal control on G4d
    e_cl_l, Iv_cl_l, _, r5 = solve_directed_clr_network(sites_cl, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "comp")
    e_pl_l, Iv_pl_l, _, r6 = solve_directed_clr_network(sites_pl, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "comp")
    e_pl_f, _, _, r7 = solve_directed_clr_network(sites_pl, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "frozen", True, True, 2, "comp")
    e_pf_l, Iv_pf_l, _, r8 = solve_directed_clr_network(sites_pf, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "comp")
    e_pf_f, Iv_pf_f, _, r9 = solve_directed_clr_network(sites_pf, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "frozen", True, True, 2, "comp")
    e_pl_sp, Iv_pl_sp, _, r10 = solve_directed_clr_network(sites_pl, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "pure_same")

    # Native energies (including fixed-free-CYS sensitivity & same-polarity wrong-chemistry control!)
    en_cry_l, _ = score_conformation_energies(seq, sc_cry, f_cry, s_cry, css_cry, sites_cry, smap_cry, e_cry_l, Iv_cry_l, tables_all["living"], kappa, e_hb0)
    en_cry_f, _ = score_conformation_energies(seq, sc_cry, f_cry, s_cry, css_cry, sites_cry, smap_cry, e_cry_f, Iv_cry_f, tables_all["frozen"], kappa, e_hb0)
    en_cl_l, _ = score_conformation_energies(seq, sc_cl, f_cl, s_cl, css_bb, sites_cl, smap_cl, e_cl_l, Iv_cl_l, tables_all["living"], kappa, e_hb0)
    en_pl_l, _ = score_conformation_energies(seq, sc_pl, f_pl, s_pl, css_bb, sites_pl, smap_pl, e_pl_l, Iv_pl_l, tables_all["living"], kappa, e_hb0)
    en_pf_f, _ = score_conformation_energies(seq, sc_pf, f_pf, s_pf, css_bb, sites_pf, smap_pf, e_pf_f, Iv_pf_f, tables_all["frozen"], kappa, e_hb0)
    en_pl_sp, _ = score_conformation_energies(seq, sc_pl, f_pl, s_pl, css_bb, sites_pl, smap_pl, e_pl_sp, Iv_pl_sp, tables_all["living"], kappa, e_hb0)
    # Fixed-free-CYS (no CSS) sensitivity row on polar-coupled living native
    sites_pl_nocss, smap_pl_nocss = build_polar_sites(seq, bb, sc_pl, set())
    e_pl_nocss, Iv_pl_nocss, _, r11 = solve_directed_clr_network(sites_pl_nocss, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "comp")
    en_pl_nocss, _ = score_conformation_energies(seq, sc_pl, f_pl, s_pl, set(), sites_pl_nocss, smap_pl_nocss, e_pl_nocss, Iv_pl_nocss, tables_all["living"], kappa, e_hb0)
    max_fp_res_liv = max(float(x) for x in (r1, r3, r4, r5, r6, r8, r10, r11))
    max_fp_res_frz = max(float(x) for x in (r2, r7, r9))
    max_fp_res = max(max_fp_res_liv, max_fp_res_frz)

    residues_rec: List[Dict[str, Any]] = []
    for i, aa in enumerate(seq):
        if aa == "GLY":
            continue
        eff_c = "CSS" if (aa == "CYS" and i in css_cry) else aa
        eff_b = "CSS" if (aa == "CYS" and i in css_bb) else aa
        tot_sc_c = sum(s_cry[i]); tot_sc_cl = sum(s_cl[i]); tot_sc_pl = sum(s_pl[i])
        res_b_cry = max(0.0, min(1.0, 1.0 - sum(f_cry[i]) / tot_sc_c)) if tot_sc_c > 1e-6 else 0.0
        res_b_cl = max(0.0, min(1.0, 1.0 - sum(f_cl[i]) / tot_sc_cl)) if tot_sc_cl > 1e-6 else 0.0
        res_b_pl = max(0.0, min(1.0, 1.0 - sum(f_pl[i]) / tot_sc_pl)) if tot_sc_pl > 1e-6 else 0.0

        def _atom_rows(sc_i, fa_i, sa_i, smap_i, sites_i, Iv_i, Iv_f_i=None, Iv_pc_i=None, Iv_ps_i=None, Iv_ac_i=None):
            rows = []
            for k, (an, _, _) in enumerate(sc_i):
                sv = float(sa_i[k]); fv = float(fa_i[k])
                bv = max(0.0, min(1.0, 1.0 - fv / sv)) if sv > 1e-6 else 0.0
                sidx = smap_i.get((i, k))
                role = "apolar"; is_ion = False
                if sidx is not None:
                    st = sites_i[sidx]
                    if st["vd"] > 0 and st["va"] == 0:
                        role = "pure_donor"
                    elif st["va"] > 0 and st["vd"] == 0:
                        role = "pure_acceptor"
                    else:
                        role = "amphiprotic"
                    is_ion = bool(st["pos"] or st["neg"])
                row = {
                    "name": an, "burial": bv, "depth": int(sa7.atom_covalent_depth(an)),
                    "role": role, "is_ion": is_ion,
                    "I_val": float(Iv_i[sidx]) if sidx is not None else 0.0,
                }
                if Iv_f_i is not None:
                    row["I_val_frozen"] = float(Iv_f_i[sidx]) if sidx is not None else 0.0
                if Iv_pc_i is not None:
                    row["I_pure_comp"] = float(Iv_pc_i[sidx]) if sidx is not None else 0.0
                    row["I_pure_same"] = float(Iv_ps_i[sidx]) if sidx is not None else 0.0
                if Iv_ac_i is not None:
                    row["I_apolar_c"] = float(Iv_ac_i[sidx]) if sidx is not None else 0.0
                rows.append(row)
            return rows

        residues_rec.append({
            "res_idx": i, "aa": aa, "eff_cry": eff_c, "eff_reb": eff_b,
            "res_burial_cry": res_b_cry, "res_burial_cl": res_b_cl, "res_burial_pl": res_b_pl,
            "atoms_cry": _atom_rows(sc_cry[i], f_cry[i], s_cry[i], smap_cry, sites_cry, Iv_cry_l, Iv_cry_f, Iv_cry_pc, Iv_cry_ps, Iv_cry_ac),
            "atoms_cl": _atom_rows(sc_cl[i], f_cl[i], s_cl[i], smap_cl, sites_cl, Iv_cl_l),
            "atoms_pl": _atom_rows(sc_pl[i], f_pl[i], s_pl[i], smap_pl, sites_pl, Iv_pl_l),
            "atoms_pf_liv_ruler": _atom_rows(sc_pf[i], f_pf[i], s_pf[i], smap_pf, sites_pf, Iv_pf_l),
            "atoms_pf": _atom_rows(sc_pf[i], f_pf[i], s_pf[i], smap_pf, sites_pf, Iv_pf_f),
        })

    return pid, {
        "pdb_id": pid, "chain": ch, "n_res": len(seq), "n_non_gly": len(residues_rec),
        "n_css_crystal": len(css_cry) // 2, "n_css_backbone": len(css_bb) // 2,
        "max_fp_residual": max_fp_res,
        "max_fp_residual_living": max_fp_res_liv,
        "max_fp_residual_frozen": max_fp_res_frz,
        "rmsd_all_clash_only": _sc_rmsd(seq, sc_cry, sc_cl, False),
        "rmsd_all_polar_coupled_living": _sc_rmsd(seq, sc_cry, sc_pl, False),
        "rmsd_all_polar_coupled_frozen": _sc_rmsd(seq, sc_cry, sc_pf, False),
        "rmsd_polar_clash_only": _sc_rmsd(seq, sc_cry, sc_cl, True),
        "rmsd_polar_polar_coupled_living": _sc_rmsd(seq, sc_cry, sc_pl, True),
        "rmsd_polar_polar_coupled_frozen": _sc_rmsd(seq, sc_cry, sc_pf, True),
        "sum_h_matrix": {
            "crystal_living": float(sum(e[2] for e in e_cry_l)),
            "crystal_frozen": float(sum(e[2] for e in e_cry_f)),
            "clash_only_living_score": float(sum(e[2] for e in e_cl_l)),
            "L_pack_L_score": float(sum(e[2] for e in e_pl_l)),
            "L_pack_F_score": float(sum(e[2] for e in e_pl_f)),
            "F_pack_L_score": float(sum(e[2] for e in e_pf_l)),
            "F_pack_F_score": float(sum(e[2] for e in e_pf_f)),
        },
        "native_energies": {
            "crystal_living": en_cry_l, "crystal_frozen": en_cry_f,
            "clash_only_living": en_cl_l,
            "polar_coupled_living": en_pl_l, "polar_coupled_frozen": en_pf_f,
            "polar_coupled_living_same_pol_ctrl": en_pl_sp,
            "polar_coupled_living_no_css": en_pl_nocss,
        },
        "residues": residues_rec,
    }


def _thread_worker(args):
    (pid, tidx, seq_d, aac_d, bb, atom_arm, el_by_sym, rv_el, r_xh,
     r_w, r_b, c_b, k_b, v_b, kappa, e_hb0, k_pauli, tables_all) = args
    css_d = {idx for i, j, _ in sa7.detect_disulfides_backbone(seq_d, bb) for idx in (i, j)}
    out: Dict[str, Any] = {}
    max_fp_liv = 0.0
    max_fp_frz = 0.0
    for mode in ("living", "frozen"):
        _, sc_d, _ = pack_polar_coupled_sidechains(
            aac_d, bb, atom_arm, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, e_hb0, k_pauli, mode, True, 2, css_set=css_d
        )
        fa_d, sa_d = sa7.compute_per_atom_exposed_and_self_sasa(seq_d, bb, sc_d, el_by_sym, r_w)
        sites_d, smap_d = build_polar_sites(seq_d, bb, sc_d, css_d)
        e_d, Iv_d, _, res_d = solve_directed_clr_network(sites_d, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, mode, True, True, 2, "comp")
        if mode == "living":
            max_fp_liv = max(max_fp_liv, float(res_d))
        else:
            max_fp_frz = max(max_fp_frz, float(res_d))
        en_d, _ = score_conformation_energies(seq_d, sc_d, fa_d, sa_d, css_d, sites_d, smap_d, e_d, Iv_d, tables_all[mode], kappa, e_hb0)
        out[mode] = en_d
        if mode == "living":
            # Same-polarity wrong-chemistry control on IDENTICAL living-packed thread coordinates (Astra R2 P1 / Fable P1-2)
            e_sp, Iv_sp, _, res_sp = solve_directed_clr_network(sites_d, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "pure_same")
            max_fp_liv = max(max_fp_liv, float(res_sp))
            en_sp, _ = score_conformation_energies(seq_d, sc_d, fa_d, sa_d, css_d, sites_d, smap_d, e_sp, Iv_sp, tables_all["living"], kappa, e_hb0)
            out["living_same_pol_ctrl"] = en_sp
            # Fixed-free-CYS (no CSS) sensitivity row on living threads
            sites_nc, smap_nc = build_polar_sites(seq_d, bb, sc_d, set())
            e_nc, Iv_nc, _, res_nc = solve_directed_clr_network(sites_nc, rv_el, r_xh, r_w, r_b, c_b, k_b, v_b, "living", True, True, 2, "comp")
            max_fp_liv = max(max_fp_liv, float(res_nc))
            en_nc, _ = score_conformation_energies(seq_d, sc_d, fa_d, sa_d, set(), sites_nc, smap_nc, e_nc, Iv_nc, tables_all["living"], kappa, e_hb0)
            out["living_no_css"] = en_nc
    out["max_fp_residual_living"] = max_fp_liv
    out["max_fp_residual_frozen"] = max_fp_frz
    out["max_fp_residual"] = max(max_fp_liv, max_fp_frz)
    return pid, tidx, out


def compute_block4_stageB1(cfg: Dict[str, Any], b2: Dict[str, Any], max_workers: int = 8) -> Dict[str, Any]:
    tables_all = b2["tables"]
    common_args = (
        cfg["atom_arm"], cfg["el_by_sym"], cfg["rv_el"], cfg["r_xh"],
        cfg["r_w"], cfg["r_b"], cfg["c_b"], cfg["k_b"], cfg["v_b"],
        cfg["kappa"], cfg["e_hb0"], cfg["k_pauli"], tables_all,
    )
    pids = list(PANEL_10_B1_PIDS)
    base_jobs = [(pid, str(PDB_10_B1_DIR / f"pdb_0000{pid}.pdb.gz")) + common_args for pid in pids]
    by_pdb: Dict[str, Any] = {}
    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=min(max_workers, len(pids))) as ex:
            for pid, rec in ex.map(_blind_pdb_base_worker, base_jobs):
                by_pdb[pid] = rec
    else:
        for j in base_jobs:
            pid, rec = _blind_pdb_base_worker(j)
            by_pdb[pid] = rec

    thread_jobs = []
    for p_idx, pid in enumerate(pids):
        fp = PDB_10_B1_DIR / f"pdb_0000{pid}.pdb.gz"
        _, seq, aac, bb, _ = sa7.parse_pdb_named_heavy(fp)
        mob = [i for i, aa in enumerate(seq) if aa not in ("GLY", "PRO")]
        rng = np.random.default_rng(THREAD_SEED_BASE_B1 + p_idx)
        for tidx in range(N_THREADS_PER_PDB):
            perm = rng.permutation(mob)
            seq_d = list(seq)
            aac_d = aac.copy()
            for src, dst in zip(mob, perm):
                seq_d[src] = seq[dst]
                aac_d[src] = aac[dst]
            thread_jobs.append((pid, tidx, seq_d, aac_d, bb) + common_args)

    threads_by_pdb: Dict[str, List[Dict[str, Any]]] = {pid: [None] * N_THREADS_PER_PDB for pid in pids}  # type: ignore
    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            for pid, tidx, res in ex.map(_thread_worker, thread_jobs):
                threads_by_pdb[pid][tidx] = res
    else:
        for j in thread_jobs:
            pid, tidx, res = _thread_worker(j)
            threads_by_pdb[pid][tidx] = res

    max_fp_b4 = 0.0
    max_fp_b4_liv = 0.0
    max_fp_b4_frz = 0.0
    for pid in pids:
        by_pdb[pid]["threads"] = threads_by_pdb[pid]
        max_fp_b4 = max(max_fp_b4, float(by_pdb[pid]["max_fp_residual"]))
        max_fp_b4_liv = max(max_fp_b4_liv, float(by_pdb[pid]["max_fp_residual_living"]))
        max_fp_b4_frz = max(max_fp_b4_frz, float(by_pdb[pid]["max_fp_residual_frozen"]))
        for tr in threads_by_pdb[pid]:
            max_fp_b4 = max(max_fp_b4, float(tr["max_fp_residual"]))
            max_fp_b4_liv = max(max_fp_b4_liv, float(tr["max_fp_residual_living"]))
            max_fp_b4_frz = max(max_fp_b4_frz, float(tr["max_fp_residual_frozen"]))

    # G4a: Per-Atom MaxStress_tess Burial Confirmation
    dg_liv = tables_all["living"]["dG_tot"]
    sig_liv = tables_all["living"]["sigma_tot"]
    dg_frz = tables_all["frozen"]["dG_tot"]
    dg_a7 = tables_all["living"]["a7_tess_dG_atom"]
    sig_a7 = tables_all["living"]["a7_tess_sigma_atom"]

    all_atom_types = [(aa, an) for aa in sorted(dg_liv.keys()) if aa != "GLY" for an in SC_ATOM_NAMES[aa]]
    base_dg_mt = np.array([float(dg_liv[aa][an]) for aa, an in all_atom_types], dtype=np.float64)
    depth_tiers = sorted({sa7.atom_covalent_depth(an) for _, an in all_atom_types})
    tier_indices = {d: [idx for idx, (_, an) in enumerate(all_atom_types) if sa7.atom_covalent_depth(an) == d] for d in depth_tiers}

    TYR_RING = ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")
    TRP_RING = ("CB", "CG", "CD1", "CE2", "CD2", "CZ2", "CH2", "CZ3", "CE3")
    LYS_STEM = ("CB", "CG", "CD", "CE")
    ARG_STEM = ("CB", "CG", "CD")
    ARG_GUAN = ("NE", "CZ", "NH1", "NH2")

    g4a_out: Dict[str, Any] = {}
    for gname, akey, ekey in (("crystal", "atoms_cry", "eff_cry"), ("rebuilt_polar_coupled_living", "atoms_pl", "eff_reb")):
        v_dg_mt, v_sig_mt, v_dg_a7, v_sig_a7, v_dg_frz = [], [], [], [], []
        bur_v, dep_v, atype_v = [], [], []
        lys_d, arg_d, tyr_d, trp_d, thr_d, ap_ctrl_d = [], [], [], [], [], []
        for pid in pids:
            for r in by_pdb[pid]["residues"]:
                eff = r[ekey]
                b_map = {}
                for at in r[akey]:
                    an = at["name"]; bv = float(at["burial"]); b_map[an] = bv
                    v_dg_mt.append(float(dg_liv[eff][an])); v_sig_mt.append(float(sig_liv[eff][an]))
                    v_dg_a7.append(float(dg_a7[eff][an])); v_sig_a7.append(float(sig_a7[eff][an]))
                    v_dg_frz.append(float(dg_frz[eff][an]))
                    bur_v.append(bv); dep_v.append(float(at["depth"])); atype_v.append((eff, an))
                if eff == "LYS": lys_d.append(float(fmean(b_map[a] for a in LYS_STEM) - b_map["NZ"]))
                elif eff == "ARG": arg_d.append(float(fmean(b_map[a] for a in ARG_STEM) - fmean(b_map[a] for a in ARG_GUAN)))
                elif eff == "TYR": tyr_d.append(float(fmean(b_map[a] for a in TYR_RING) - b_map["OH"]))
                elif eff == "TRP": trp_d.append(float(fmean(b_map[a] for a in TRP_RING) - b_map["NE1"]))
                elif eff == "THR": thr_d.append(float(b_map["CG2"] - b_map["OG1"]))
                elif eff == "LEU": ap_ctrl_d.append(float(fmean((b_map["CB"], b_map["CG"])) - fmean((b_map["CD1"], b_map["CD2"]))))
                elif eff == "ILE": ap_ctrl_d.append(float(fmean((b_map["CB"], b_map["CG1"], b_map["CG2"])) - b_map["CD1"]))
                elif eff == "MET": ap_ctrl_d.append(float(fmean((b_map["CB"], b_map["CG"])) - fmean((b_map["SD"], b_map["CE"]))))

        r_dg_mt, p_dg_mt = sa7.safe_spearman(v_dg_mt, bur_v)
        pr_dg_mt = sa7.partial_spearman(np.asarray(v_dg_mt), np.asarray(bur_v), np.asarray(dep_v))
        r_sig_mt, _ = sa7.safe_spearman(v_sig_mt, bur_v)
        r_dg_a7, _ = sa7.safe_spearman(v_dg_a7, bur_v)
        r_sig_a7, _ = sa7.safe_spearman(v_sig_a7, bur_v)
        r_dg_frz, _ = sa7.safe_spearman(v_dg_frz, bur_v)

        ds_rhos = []; ds_ge = 0
        for sd in SHUFFLE_SEEDS_B1:
            rng = np.random.default_rng(sd)
            pv = base_dg_mt.copy()
            for d in depth_tiers:
                idxs_d = tier_indices[d]
                pv[idxs_d] = rng.permutation(base_dg_mt[idxs_d])
            pm = dict(zip(all_atom_types, pv))
            rds, _ = sa7.safe_spearman([float(pm[t]) for t in atype_v], bur_v)
            rdsf = float(rds) if rds is not None else 0.0
            ds_rhos.append(rdsf)
            if rdsf >= float(r_dg_mt) - 1e-12:
                ds_ge += 1

        ap_mean = float(fmean(ap_ctrl_d)) if ap_ctrl_d else 0.0
        within_res = {}
        for nm, vals in (("LYS", lys_d), ("ARG", arg_d), ("TYR", tyr_d), ("TRP", trp_d), ("THR", thr_d)):
            mv = float(fmean(vals)) if vals else 0.0
            mw_p = float(mannwhitneyu(vals, ap_ctrl_d, alternative="greater").pvalue) if (vals and ap_ctrl_d) else 1.0
            within_res[nm] = {"n": len(vals), "mean_diff": mv, "gt_zero": mv > 0.0, "gt_apolar_ctrl": mv > ap_mean, "mw_p_gt_ctrl": mw_p}

        g4a_out[gname] = {
            "n_atoms": len(bur_v),
            "MaxStress_tess_dG_rho": float(r_dg_mt),
            "MaxStress_tess_dG_p": float(p_dg_mt),
            "MaxStress_tess_dG_partial_depth": float(pr_dg_mt),
            "MaxStress_tess_sigma_rho": float(r_sig_mt),
            "A7_tess_dG_rho": float(r_dg_a7),
            "A7_tess_sigma_rho": float(r_sig_a7),
            "frozen_MaxStress_tess_dG_rho": float(r_dg_frz),
            "depth_stratified_null_200": {
                "mean_rho": float(fmean(ds_rhos)),
                "max_rho": float(max(ds_rhos)),
                "n_ge_obs": int(ds_ge),
                "empirical_p_one_sided": float((ds_ge + 1) / (len(SHUFFLE_SEEDS_B1) + 1)),
            },
            "apolar_depth_ctrl_mean": ap_mean,
            "within_residue_amphipathic": within_res,
        }

    # G4b: Directional + Valence-Capped Specificity on Blind Crystals (+ carbon-crowding & consistency telemetry)
    bur_exp_diffs, liv_frz_diffs, don_diffs, acc_diffs = [], [], [], []
    bur_liv_all, exp_liv_all, bur_frz_all, bur_ac_all, exp_ac_all = [], [], [], [], []
    don_pc_all, don_ps_all, acc_pc_all, acc_ps_all = [], [], [], []
    g4b_by_pdb: Dict[str, Any] = {}
    for pid in pids:
        b_l, e_l, b_f, b_ac, e_ac, d_pc, d_ps, a_pc, a_ps = [], [], [], [], [], [], [], [], []
        for r in by_pdb[pid]["residues"]:
            for at in r["atoms_cry"]:
                if at["role"] == "apolar":
                    continue
                is_bur = (float(at["burial"]) >= 0.50)
                ivl = float(at["I_val"]); ivf = float(at["I_val_frozen"]); ivac = float(at["I_apolar_c"])
                if is_bur:
                    b_l.append(ivl); b_f.append(ivf); b_ac.append(ivac)
                    if at["role"] == "pure_donor":
                        d_pc.append(float(at["I_pure_comp"])); d_ps.append(float(at["I_pure_same"]))
                    elif at["role"] == "pure_acceptor":
                        a_pc.append(float(at["I_pure_comp"])); a_ps.append(float(at["I_pure_same"]))
                else:
                    e_l.append(ivl); e_ac.append(ivac)
        bur_liv_all.extend(b_l); exp_liv_all.extend(e_l); bur_frz_all.extend(b_f)
        bur_ac_all.extend(b_ac); exp_ac_all.extend(e_ac)
        don_pc_all.extend(d_pc); don_ps_all.extend(d_ps); acc_pc_all.extend(a_pc); acc_ps_all.extend(a_ps)
        be_d = (float(fmean(b_l)) - float(fmean(e_l))) if (b_l and e_l) else 0.0
        lf_d = (float(fmean(b_l)) - float(fmean(b_f))) if b_l else 0.0
        dn_d = (float(fmean(d_pc)) - float(fmean(d_ps))) if d_pc else 0.0
        ac_d = (float(fmean(a_pc)) - float(fmean(a_ps))) if a_pc else 0.0
        bur_exp_diffs.append(be_d); liv_frz_diffs.append(lf_d)
        don_diffs.append(dn_d); acc_diffs.append(ac_d)
        g4b_by_pdb[pid] = {
            "n_bur_polar": len(b_l), "n_exp_polar": len(e_l),
            "n_bur_pure_don": len(d_pc), "n_bur_pure_acc": len(a_pc),
            "bur_minus_exp": be_d, "liv_minus_frz_consistency_identity": lf_d,
            "don_comp_minus_same": dn_d, "acc_comp_minus_same": ac_d,
        }

    g4b_out = {
        "n_bur_polar_pooled": len(bur_liv_all), "n_exp_polar_pooled": len(exp_liv_all),
        "mean_I_val_buried_living": float(fmean(bur_liv_all)),
        "mean_I_val_exposed_living": float(fmean(exp_liv_all)),
        "mean_I_val_buried_frozen_consistency_identity": float(fmean(bur_frz_all)),
        "mean_I_apolar_c_buried": float(fmean(bur_ac_all)),
        "mean_I_apolar_c_exposed": float(fmean(exp_ac_all)),
        "bur_gt_exp_n_pdbs": int(sum(1 for x in bur_exp_diffs if x > 0.0)),
        "bur_gt_exp_signflip_p": _exact_signflip_p_greater(bur_exp_diffs),
        "liv_gt_frz_consistency_identity_n_pdbs": int(sum(1 for x in liv_frz_diffs if x > 0.0)),
        "liv_gt_frz_consistency_identity_signflip_p": _exact_signflip_p_greater(liv_frz_diffs),
        "pure_donors": {
            "n_atoms": len(don_pc_all),
            "mean_comp": float(fmean(don_pc_all)), "mean_same": float(fmean(don_ps_all)),
            "n_pdbs_gt_zero": int(sum(1 for x in don_diffs if x > 0.0)),
            "signflip_p": _exact_signflip_p_greater(don_diffs),
        },
        "pure_acceptors": {
            "n_atoms": len(acc_pc_all),
            "mean_comp": float(fmean(acc_pc_all)), "mean_same": float(fmean(acc_ps_all)),
            "n_pdbs_gt_zero": int(sum(1 for x in acc_diffs if x > 0.0)),
            "signflip_p": _exact_signflip_p_greater(acc_diffs),
        },
        "by_pdb": g4b_by_pdb,
    }

    # G4c: Polar-Coupled Living Side-Chain Packing Rescue (unconfounded common-ruler G4c.3 + full 2x2 + common-site cohort!)
    cry_res_b, cl_res_b, pl_res_b = [], [], []
    ion_cry_all, ion_cl_all, ion_pl_all, ion_pf_lr_all = [], [], [], []
    ion_common_cl, ion_common_pl = [], []
    pol_cl_all, pol_pl_all, pol_pf_lr_all = [], [], []
    pol_common_cl, pol_common_pl = [], []
    pol_rescue_diffs, rmsd_improve_diffs, rmsd_pol_improve_diffs = [], [], []
    rmsd_liv_vs_frz_diffs, common_ruler_sumh_diffs, confounded_sumh_diffs = [], [], []
    g4c_by_pdb: Dict[str, Any] = {}
    for pid in pids:
        rec = by_pdb[pid]
        p_cl, p_pl, p_pf_lr = [], [], []
        i_cry, i_cl, i_pl, i_pf_lr = [], [], [], []
        for r in rec["residues"]:
            cry_res_b.append(float(r["res_burial_cry"]))
            cl_res_b.append(float(r["res_burial_cl"]))
            pl_res_b.append(float(r["res_burial_pl"]))
            for at in r["atoms_cry"]:
                if at["is_ion"] and float(at["burial"]) >= 0.50:
                    i_cry.append(float(at["I_val"]))
            for at_cl, at_pl, at_pfl in zip(r["atoms_cl"], r["atoms_pl"], r["atoms_pf_liv_ruler"]):
                if at_cl["role"] != "apolar":
                    b_cl_ok = float(at_cl["burial"]) >= 0.50
                    b_pl_ok = float(at_pl["burial"]) >= 0.50
                    b_pf_ok = float(at_pfl["burial"]) >= 0.50
                    if b_cl_ok:
                        p_cl.append(float(at_cl["I_val"]))
                        if at_cl["is_ion"]:
                            i_cl.append(float(at_cl["I_val"]))
                    if b_pl_ok:
                        p_pl.append(float(at_pl["I_val"]))
                        if at_pl["is_ion"]:
                            i_pl.append(float(at_pl["I_val"]))
                    if b_pf_ok:
                        p_pf_lr.append(float(at_pfl["I_val"]))
                        if at_pfl["is_ion"]:
                            i_pf_lr.append(float(at_pfl["I_val"]))
                    if b_cl_ok and b_pl_ok:
                        pol_common_cl.append(float(at_cl["I_val"]))
                        pol_common_pl.append(float(at_pl["I_val"]))
                        if at_cl["is_ion"]:
                            ion_common_cl.append(float(at_cl["I_val"]))
                            ion_common_pl.append(float(at_pl["I_val"]))

        pol_cl_all.extend(p_cl); pol_pl_all.extend(p_pl); pol_pf_lr_all.extend(p_pf_lr)
        ion_cry_all.extend(i_cry); ion_cl_all.extend(i_cl); ion_pl_all.extend(i_pl); ion_pf_lr_all.extend(i_pf_lr)
        pr_d = (float(fmean(p_pl)) - float(fmean(p_cl))) if (p_pl and p_cl) else 0.0
        rm_d = float(rec["rmsd_all_clash_only"] - rec["rmsd_all_polar_coupled_living"])
        rp_d = float(rec["rmsd_polar_clash_only"] - rec["rmsd_polar_polar_coupled_living"])
        rlf_d = float(rec["rmsd_all_polar_coupled_frozen"] - rec["rmsd_all_polar_coupled_living"])
        shm = rec["sum_h_matrix"]
        sh_common_d = float(shm["L_pack_L_score"] - shm["F_pack_L_score"])
        sh_conf_d = float(shm["L_pack_L_score"] - shm["F_pack_F_score"])
        pol_rescue_diffs.append(pr_d); rmsd_improve_diffs.append(rm_d)
        rmsd_pol_improve_diffs.append(rp_d); rmsd_liv_vs_frz_diffs.append(rlf_d)
        common_ruler_sumh_diffs.append(sh_common_d); confounded_sumh_diffs.append(sh_conf_d)
        g4c_by_pdb[pid] = {
            "n_bur_polar_cl": len(p_cl), "n_bur_polar_pl": len(p_pl),
            "bur_polar_I_cl": float(fmean(p_cl)) if p_cl else 0.0,
            "bur_polar_I_pl": float(fmean(p_pl)) if p_pl else 0.0,
            "bur_polar_I_pf_common_living_ruler": float(fmean(p_pf_lr)) if p_pf_lr else 0.0,
            "bur_polar_rescue_diff": pr_d,
            "rmsd_all_cl": float(rec["rmsd_all_clash_only"]),
            "rmsd_all_pl": float(rec["rmsd_all_polar_coupled_living"]),
            "rmsd_all_pf": float(rec["rmsd_all_polar_coupled_frozen"]),
            "rmsd_all_improve": rm_d,
            "rmsd_all_living_better_than_frozen": rlf_d,
            "rmsd_polar_cl": float(rec["rmsd_polar_clash_only"]),
            "rmsd_polar_pl": float(rec["rmsd_polar_polar_coupled_living"]),
            "rmsd_polar_improve": rp_d,
            "sum_h_matrix": shm,
            "sum_h_common_living_ruler_diff": sh_common_d,
            "sum_h_confounded_diag_diff": sh_conf_d,
        }

    ion_cl_mean = float(fmean(ion_cl_all)) if ion_cl_all else 0.0
    ion_pl_mean = float(fmean(ion_pl_all)) if ion_pl_all else 0.0
    ion_rel_lift = ((ion_pl_mean - ion_cl_mean) / ion_cl_mean) if ion_cl_mean > 1e-12 else 0.0
    g4c_out = {
        "sasa_fidelity_r_clash_only": float(np.corrcoef(cry_res_b, cl_res_b)[0, 1]),
        "sasa_fidelity_r_polar_coupled_living": float(np.corrcoef(cry_res_b, pl_res_b)[0, 1]),
        "cohort_counts": {
            "n_bur_polar_cl": len(pol_cl_all), "n_bur_polar_pl": len(pol_pl_all), "n_bur_polar_common": len(pol_common_cl),
            "n_bur_ionic_cry": len(ion_cry_all), "n_bur_ionic_cl": len(ion_cl_all), "n_bur_ionic_pl": len(ion_pl_all), "n_bur_ionic_common": len(ion_common_cl),
        },
        "pooled_buried_polar_I_cl": float(fmean(pol_cl_all)),
        "pooled_buried_polar_I_pl": float(fmean(pol_pl_all)),
        "pooled_buried_polar_I_pf_common_living_ruler": float(fmean(pol_pf_lr_all)),
        "common_cohort_buried_polar_I_cl": float(fmean(pol_common_cl)) if pol_common_cl else 0.0,
        "common_cohort_buried_polar_I_pl": float(fmean(pol_common_pl)) if pol_common_pl else 0.0,
        "pooled_buried_ionic_I_crystal": float(fmean(ion_cry_all)),
        "pooled_buried_ionic_I_cl": ion_cl_mean,
        "pooled_buried_ionic_I_pl": ion_pl_mean,
        "pooled_buried_ionic_I_pf_common_living_ruler": float(fmean(ion_pf_lr_all)),
        "common_cohort_buried_ionic_I_cl": float(fmean(ion_common_cl)) if ion_common_cl else 0.0,
        "common_cohort_buried_ionic_I_pl": float(fmean(ion_common_pl)) if ion_common_pl else 0.0,
        "buried_ionic_rel_lift_over_clash_only": float(ion_rel_lift),
        "buried_polar_rescued_n_pdbs": int(sum(1 for x in pol_rescue_diffs if x > 0.0)),
        "buried_polar_rescued_signflip_p": _exact_signflip_p_greater(pol_rescue_diffs),
        "rmsd_all_mean_cl": float(fmean(by_pdb[p]["rmsd_all_clash_only"] for p in pids)),
        "rmsd_all_mean_pl": float(fmean(by_pdb[p]["rmsd_all_polar_coupled_living"] for p in pids)),
        "rmsd_all_mean_pf": float(fmean(by_pdb[p]["rmsd_all_polar_coupled_frozen"] for p in pids)),
        "rmsd_all_improved_n_pdbs": int(sum(1 for x in rmsd_improve_diffs if x > 0.0)),
        "rmsd_all_improved_signflip_p": _exact_signflip_p_greater(rmsd_improve_diffs),
        "rmsd_all_living_better_than_frozen_n_pdbs": int(sum(1 for x in rmsd_liv_vs_frz_diffs if x > 0.0)),
        "rmsd_all_living_better_than_frozen_signflip_p": _exact_signflip_p_greater(rmsd_liv_vs_frz_diffs),
        "rmsd_polar_mean_cl": float(fmean(by_pdb[p]["rmsd_polar_clash_only"] for p in pids)),
        "rmsd_polar_mean_pl": float(fmean(by_pdb[p]["rmsd_polar_polar_coupled_living"] for p in pids)),
        "rmsd_polar_improved_n_pdbs": int(sum(1 for x in rmsd_pol_improve_diffs if x > 0.0)),
        "rmsd_polar_improved_signflip_p": _exact_signflip_p_greater(rmsd_pol_improve_diffs),
        "sum_h_common_living_ruler_gt_frozen_n_pdbs": int(sum(1 for x in common_ruler_sumh_diffs if x > 0.0)),
        "sum_h_common_living_ruler_gt_frozen_signflip_p": _exact_signflip_p_greater(common_ruler_sumh_diffs),
        "sum_h_confounded_diag_gt_frozen_n_pdbs": int(sum(1 for x in confounded_sumh_diffs if x > 0.0)),
        "by_pdb": g4c_by_pdb,
    }

    # G4d: Blind Zero-Legacy Sequence-Threading Energy Discrimination (including e_np, same-pol causal control & fixed-free-CYS!)
    g4d_methods: Dict[str, Any] = {}
    for mode, nat_key, tr_key in (
        ("living", "polar_coupled_living", "living"),
        ("frozen", "polar_coupled_frozen", "frozen"),
        ("living_same_pol_ctrl", "polar_coupled_living_same_pol_ctrl", "living_same_pol_ctrl"),
        ("living_no_css", "polar_coupled_living_no_css", "living_no_css"),
    ):
        for mech in ("e_np", "lin_comp", "born_unc", "born_occl", "born_cap_hb"):
            key = f"{mode}__{mech}"
            zs, gaps, nat_vals, ranks = [], [], [], []
            per_pdb = {}
            for pid in pids:
                nat_v = float(by_pdb[pid]["native_energies"][nat_key][mech])
                dvs = [float(tr[tr_key][mech]) for tr in by_pdb[pid]["threads"]]
                d_mean = float(fmean(dvs))
                d_std = float(np.std(dvs, ddof=1))
                z = (nat_v - d_mean) / max(d_std, 1e-12)
                rk = 1 + sum(1 for v in dvs if v <= nat_v)
                zs.append(z); gaps.append(d_mean - nat_v); nat_vals.append(nat_v); ranks.append(rk)
                per_pdb[pid] = {"nat": nat_v, "dec_mean": d_mean, "dec_std": d_std, "z": z, "gap": d_mean - nat_v, "rank": rk}
            g4d_methods[key] = {
                "n_native_negative": int(sum(1 for v in nat_vals if v < 0.0)),
                "mean_native_kcal": float(fmean(nat_vals)),
                "mean_z": float(fmean(zs)),
                "mean_gap_kcal": float(fmean(gaps)),
                "n_pdbs_z_lt_zero": int(sum(1 for z in zs if z < 0.0)),
                "n_pdbs_rank1": int(sum(1 for rk in ranks if rk == 1)),
                "gap_gt_zero_signflip_p": _exact_signflip_p_greater(gaps),
                "by_pdb": per_pdb,
            }

    occl_vs_lin_nat_diffs = [
        float(g4d_methods["living__lin_comp"]["by_pdb"][p]["nat"] - g4d_methods["living__born_occl"]["by_pdb"][p]["nat"])
        for p in pids
    ]
    g4d_out = {
        "n_threads_per_pdb": N_THREADS_PER_PDB,
        "methods": g4d_methods,
        "born_occl_more_stabilizing_than_lin_comp_sanity_n_pdbs": int(sum(1 for x in occl_vs_lin_nat_diffs if x > 0.0)),
        "born_occl_more_stabilizing_than_lin_comp_sanity_signflip_p": _exact_signflip_p_greater(occl_vs_lin_nat_diffs),
    }

    return {
        "schema": "rung31_stageB1_block4_blind_xray10_v1_1",
        "panel_name": "pdb_stageB1_blind10_xray_v1",
        "pdb_ids": pids,
        "max_fp_residual": max_fp_b4,
        "max_fp_residual_living": max_fp_b4_liv,
        "max_fp_residual_frozen": max_fp_b4_frz,
        "G4a_per_atom_burial": g4a_out,
        "G4b_directional_valence_specificity": g4b_out,
        "G4c_polar_coupled_packing_rescue": g4c_out,
        "G4d_zero_legacy_threading": g4d_out,
        "by_pdb": by_pdb,
    }


# =============================================================================
# Pre-Registered Gate Evaluation (`G1–G5`)
# =============================================================================

def evaluate_gates_stageB1(
    b1: Dict[str, Any], b2: Dict[str, Any], b3: Dict[str, Any], b4: Dict[str, Any],
    axioms_txt_path: Path, git_dirty: bool,
) -> Dict[str, Any]:
    gb = b1["gauss_born"]
    pr = b1["pauli_radial_and_ode"]
    vc = b1["overcrowded_valence_cluster"]
    g1_c = {
        "gauss_born_exact": bool(
            abs(gb["f_0"]) < 1e-14 and abs(gb["f_1"] - 1.0) < 1e-14
            and gb["linear_limit_max_err"] < 1e-14 and gb["f_half"] < 0.03
            and gb["strictly_monotone"] and gb["strictly_convex"]
        ),
        "angular_qm_zero_param_mae_lt_006": bool(b1["angular_qm_zero_param"]["mae"] < 0.06),
        "pauli_clash_209_zero_and_short_hbond_active": bool(
            pr["s_pauli_209_NO"] == 0.0 and pr["h_209_living"] == 0.0
            and pr["h_268_living"] > 0.25
            and pr["h_eq_living"] == 1.0 and pr["h_lo_living"] == 1.0
            and pr["h_beyond_dcrit_living"] == 0.0
        ),
        "rk4_ode_living_converged_and_subcrit_collapsed": bool(
            pr["ode_s90_k_err"] < 1e-8 and pr["ode_s90_max_step_dF"] <= 1e-12
            and pr["ode_s75_k_end"] < 1e-6 and pr["ode_s75_h_living"] == 0.0
        ),
        "valence_cluster_stoich_and_living_gt_frozen": bool(
            vc["living_fp_residual"] < 1e-9
            and vc["living_sum_out"] <= vc["donor_cap"] + 1e-12
            and vc["living_max_in"] <= vc["acceptor_cap"] + 1e-12
            and vc["living_sum_out"] > vc["frozen_sum_out"]
        ),
    }

    g2_c = {
        "stageA8_maxstress_tess_anchor_exact": bool(b2["max_stageA8_maxstress_tess_anchor_err_kcal"] < 1e-11),
        "strict_sign_separation_all_atoms": bool(
            b2["min_sigma_np_kcal_per_A2"] > 0.0 and b2["max_sigma_el_kcal_per_A2"] <= 1e-15
        ),
        "orbit_conservation_exact": bool(
            b2["max_orbit_sigma_conservation_err_kcal"] < 1e-11
            and b2["max_orbit_dG_conservation_err_kcal"] < 1e-11
        ),
        "e3_refl_invariant_sigma_and_dG": bool(
            b2["max_e3_refl_sigma_err"] < 1e-9 and b2["max_e3_refl_dG_err"] < 1e-9
        ),
    }

    arms3 = b3["arms"]
    a_lin = arms3["clash_only__legacy_clash__living__lin_comp"]
    a_bo_l = arms3["clash_only__legacy_clash__living__born_occl"]
    a_bo_f = arms3["clash_only__legacy_clash__frozen__born_occl"]
    a_bc_l = arms3["clash_only__legacy_clash__living__born_cap_hb"]
    a_bc_f = arms3["clash_only__legacy_clash__frozen__born_cap_hb"]
    a_pc_bo = arms3["polar_coupled_living__legacy_clash__living__born_occl"]
    sh3 = b3["shuffle_null_200"]
    g3_c = {
        "h2_born_occl_wins_ge_56_and_zero_below_nat": bool(
            a_bo_l["wins_total"] >= 56 and a_bo_l["total_below_native"] == 0
            and (a_bo_l["wins_total"] - a_lin["wins_total"]) >= 8
        ),
        "h2_born_cap_hb_wins_ge_56_and_zero_below_nat": bool(
            a_bc_l["wins_total"] >= 56 and a_bc_l["total_below_native"] == 0
        ),
        "h2_living_beats_shuffle_and_ge_frozen": bool(
            sh3["born_occl"]["empirical_p_one_sided"] <= 0.05
            and sh3["born_cap_hb"]["empirical_p_one_sided"] <= 0.05
            and a_bo_l["wins_total"] >= a_bo_f["wins_total"]
            and a_bc_l["wins_total"] >= a_bc_f["wins_total"]
        ),
        "h2_polar_coupled_pack_ge_54_and_zero_below_nat": bool(
            a_pc_bo["wins_total"] >= 54 and a_pc_bo["total_below_native"] == 0
        ),
    }

    g4a_c_cry = b4["G4a_per_atom_burial"]["crystal"]
    g4a_c_reb = b4["G4a_per_atom_burial"]["rebuilt_polar_coupled_living"]
    g4a_c = {
        "crystal_dG_rho_ge_042_and_beats_a7": bool(
            g4a_c_cry["MaxStress_tess_dG_rho"] >= 0.42
            and g4a_c_cry["MaxStress_tess_dG_rho"] > g4a_c_cry["A7_tess_dG_rho"]
            and g4a_c_cry["MaxStress_tess_dG_partial_depth"] >= 0.35
            and g4a_c_cry["depth_stratified_null_200"]["empirical_p_one_sided"] <= 0.005
        ),
        "rebuilt_dG_rho_ge_040_and_beats_a7": bool(
            g4a_c_reb["MaxStress_tess_dG_rho"] >= 0.40
            and g4a_c_reb["MaxStress_tess_dG_rho"] > g4a_c_reb["A7_tess_dG_rho"]
            and g4a_c_reb["MaxStress_tess_dG_partial_depth"] >= 0.33
            and g4a_c_reb["depth_stratified_null_200"]["empirical_p_one_sided"] <= 0.005
        ),
        "within_res_amphipathic_5of5": bool(
            all(v["gt_zero"] and v["gt_apolar_ctrl"] for v in g4a_c_cry["within_residue_amphipathic"].values())
        ),
    }

    g4b_d = b4["G4b_directional_valence_specificity"]
    g4b_c = {
        "buried_gt_exposed_9of10_and_p_le_001": bool(
            g4b_d["bur_gt_exp_n_pdbs"] >= 9 and g4b_d["bur_gt_exp_signflip_p"] <= 0.01
        ),
        "pure_donors_gt_same_pol_9of10_and_p_le_001": bool(
            g4b_d["pure_donors"]["n_pdbs_gt_zero"] >= 9 and g4b_d["pure_donors"]["signflip_p"] <= 0.01
        ),
        "pure_acceptors_gt_same_pol_9of10_and_p_le_001": bool(
            g4b_d["pure_acceptors"]["n_pdbs_gt_zero"] >= 9 and g4b_d["pure_acceptors"]["signflip_p"] <= 0.01
        ),
    }

    g4c_d = b4["G4c_polar_coupled_packing_rescue"]
    g4c_c = {
        "buried_polar_and_ionic_rescued_10of10": bool(
            g4c_d["buried_polar_rescued_n_pdbs"] == 10
            and g4c_d["buried_polar_rescued_signflip_p"] <= 0.001
            and g4c_d["buried_ionic_rel_lift_over_clash_only"] >= 0.50
        ),
        "crystal_rmsd_improved_8of10_and_sasa_ge_090": bool(
            g4c_d["rmsd_all_improved_n_pdbs"] >= 8
            and g4c_d["rmsd_all_improved_signflip_p"] <= 0.05
            and g4c_d["sasa_fidelity_r_polar_coupled_living"] >= 0.90
        ),
        "polar_pack_living_gt_frozen_common_ruler_8of10": bool(
            g4c_d["sum_h_common_living_ruler_gt_frozen_n_pdbs"] >= 8
            and g4c_d["sum_h_common_living_ruler_gt_frozen_signflip_p"] <= 0.05
        ),
    }

    g4d_d = b4["G4d_zero_legacy_threading"]
    m_occl = g4d_d["methods"]["living__born_occl"]
    m_cap = g4d_d["methods"]["living__born_cap_hb"]
    g4d_c = {
        "native_stabilizing_sign_9of10": bool(m_occl["n_native_negative"] >= 9),
        "native_beats_threads_10of10_and_mean_z_le_m15": bool(
            m_occl["n_pdbs_z_lt_zero"] == 10
            and m_occl["gap_gt_zero_signflip_p"] <= 0.001
            and m_occl["mean_z"] <= -1.50
        ),
        "capped_exch_reported_and_beats_threads_9of10": bool(
            m_cap["n_pdbs_z_lt_zero"] >= 9 and m_cap["gap_gt_zero_signflip_p"] <= 0.01
        ),
    }

    ax_txt = axioms_txt_path.read_text(encoding="utf-8") if axioms_txt_path.exists() else ""
    ax_n = ax_txt.count("depends on axioms:")
    g5_c = {
        "lean_axioms_51_zero_sorry": bool(ax_n == 51 and "sorryAx" not in ax_txt),
        "git_tree_clean": bool(not git_dirty),
    }

    g1 = all(g1_c.values())
    g2 = all(g2_c.values())
    g3 = all(g3_c.values())
    g4a = all(g4a_c.values())
    g4b = all(g4b_c.values())
    g4c = all(g4c_c.values())
    g4d = all(g4d_c.values())
    g4 = g4a and g4b and g4c and g4d
    g5_prov = all(g5_c.values())
    return {
        "G1": g1, "G2": g2, "G3": g3,
        "G4": g4, "G4a": g4a, "G4b": g4b, "G4c": g4c, "G4d": g4d,
        "G5_driver_provisional": g5_prov,
        "checks": {
            "G1": g1_c, "G2": g2_c, "G3": g3_c,
            "G4a": g4a_c, "G4b": g4b_c, "G4c": g4c_c, "G4d": g4d_c,
            "G5_driver_provisional": g5_c,
        },
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Rung 31 Stage B.1 Prospective Driver")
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
    for rel in sorted(LOCKED_STAGEB1_FILES):
        fp = REPO_ROOT / rel
        if not fp.exists():
            raise FileNotFoundError(f"Missing locked Stage B.1 file: {rel}")
        locked_hashes[rel] = sha256_file(fp)

    bundle_manifest = {"upstream_pins": upstream_hashes, "locked_stageB1_files": locked_hashes}
    pre_run_bundle_sha256 = sha256_bytes(canonical_json_bytes(bundle_manifest))

    out_dir: Path = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    src_axioms = OUT_DOC_DEFAULT / "axioms.txt"
    dst_axioms = out_dir / "axioms.txt"
    if src_axioms.resolve() != dst_axioms.resolve():
        shutil.copy2(src_axioms, dst_axioms)

    t0 = time.time()
    cfg = load_sealed_constants()

    print("[Stage B.1] Running Block 1 (Isolated Gauss-Born, Cones & Coupled Living CLR)...", flush=True)
    b1 = compute_block1_stageB1(cfg)
    print(f"[Stage B.1] Block 1 done ({time.time() - t0:.2f}s). Running Block 2 (24-species MaxStress_tess split)...", flush=True)
    t1 = time.time()
    b2 = compute_block2_stageB1(cfg, max_workers=args.workers)
    print(f"[Stage B.1] Block 2 done ({time.time() - t1:.2f}s). Running Block 3 (Reused Phase 5 Regression)...", flush=True)
    t2 = time.time()
    b3 = compute_block3_stageB1(cfg, b2, max_workers=args.workers)
    print(f"[Stage B.1] Block 3 done ({time.time() - t2:.2f}s). Running Block 4 (Strictly Blind X-Ray 10-PDB Panel)...", flush=True)
    t3 = time.time()
    b4 = compute_block4_stageB1(cfg, b2, max_workers=args.workers)
    print(f"[Stage B.1] Block 4 done ({time.time() - t3:.2f}s). Writing sealed receipts...", flush=True)

    b1_sha = write_json_with_sha256(out_dir / "block1_gauss_born_clr_physics.json", b1)
    b2_sha = write_json_with_sha256(out_dir / "block2_maxstress_tess_split.json", b2)
    b3_sha = write_json_with_sha256(out_dir / "block3_phase5_regression.json", b3)
    b4_sha = write_json_with_sha256(out_dir / "block4_blind_xray10.json", b4)

    source_obj = {
        "schema": "rung31_stageB1_source_v1_1",
        "git_head": git_head,
        "git_dirty": git_dirty,
        "workers": int(args.workers),
        "pre_run_bundle_sha256": pre_run_bundle_sha256,
        "upstream_pins": upstream_hashes,
        "locked_stageB1_files": locked_hashes,
        "outputs_sha256": {
            "block1_gauss_born_clr_physics.json": b1_sha,
            "block2_maxstress_tess_split.json": b2_sha,
            "block3_phase5_regression.json": b3_sha,
            "block4_blind_xray10.json": b4_sha,
        },
    }
    source_sha = write_json_with_sha256(out_dir / "source.json", source_obj)

    gates = evaluate_gates_stageB1(b1, b2, b3, b4, dst_axioms, git_dirty)
    summary_obj = {
        "schema": "rung31_stageB1_summary_v1_1",
        "pre_run_bundle_sha256": pre_run_bundle_sha256,
        "source_sha256": source_sha,
        "gates": gates,
    }
    write_json_with_sha256(out_dir / "summary.json", summary_obj)

    print(f"[Stage B.1] COMPLETE in {time.time() - t0:.2f}s | Gates: "
          f"G1={gates['G1']} G2={gates['G2']} G3={gates['G3']} "
          f"G4={gates['G4']} (G4a={gates['G4a']} G4b={gates['G4b']} G4c={gates['G4c']} G4d={gates['G4d']}) "
          f"G5_prov={gates['G5_driver_provisional']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

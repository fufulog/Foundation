#!/usr/bin/env python3
"""
Rung 31 Stage A.8 — Maxwell Boundary-Stress Solute-Source Partitioning & Living CliffordCLR
Internal Polar Compensation (`docs/audits/maxwell-source-polar-compensated-transfer/`).

Zero continuous fitted parameters, zero neural networks, zero empirical rotamer or max-ASA tables,
and zero `SSBOND` header peeking. Strictly living `CliffordCLR` (`dK/dt != 0`) physics paired
against explicit frozen static (`dK/dt = 0`) and wrong-chemistry controls.

Blocks:
  Block 1: Living `CliffordCLR` curved cavity anchor + zero-parameter living vs frozen internal
           H-bond / salt-bridge phase-transition curve (`d_lo = R_vdW(a)+R_vdW(b)`,
           `d_hi = d_lo + 2*R_w`, exact critical break `s_crit = 4/(r_bulk*c_bulk) = 0.80`),
           RK4 ODE relaxation at stretched (`s = 0.90`) and subcritical (`s = 0.75`) geometries,
           and compensated polar transfer boundary checks.
  Block 2: All 24 species (`22` Stage A + `NMA` + `Ac_Pyr`) evaluated under living / planar / frozen
           curved `CliffordCLR` with a 2-step per-atom electrostatic ablation ladder:
             (i) `A7_tess` (Stage A.7 anchor: `1/2 Phi_sol * q_ind` by tessera owner),
             (ii) `MaxStress_tess` (Landau-Lifshitz `q_ind^2 / W` by tessera owner),
             (iii) `MaxStress_E2` (PRIMARY H1: Landau-Lifshitz `q_ind^2 / W` attributed to heavy-atom
                   source groups via `|E_I(r_t)|^2 / sum_J |E_J(r_t)|^2` using sealed Stage A `q_lowdin`),
           producing both intensive `sigma_a` (`kcal/(mol*A^2)`) and Boltzmann-conjugate extensive
           `dG_a_orb` (`kcal/mol`) with exact molecular conservation and `E(3)+refl` invariance.
  Block 3A: Upgraded Phase 5 (`1VII, 1CRN, 1PGB`, `144` decoys, `3` natives, `75 x 3` breathing states)
            directly testing Hypothesis 1 (`G3a`, burial-only replacement keeping `polar_fwd_sc`)
            and Hypothesis 2 (`G3b`, unified `Delta E_fold` replacing BOTH `burial` AND `polar_fwd_sc`
            with living `CliffordCLR` H-bond & salt-bridge compensation `I_a^living` vs uncompensated
            `I=0`, frozen static `I_frozen`, wrong-chemistry carbon crowding `I_apolar_ctrl`,
            incompatible same-polarity `I_same_pol`, and 200-seed 89-atom-type shuffles).
  Block 3B: All 5 disjoint globular PDB panels (`43` PDBs, `3,565` non-GLY), centered on brand-new
            strictly blind `panel_10pdb_blind_a8` (`977` non-GLY, `10/10` author-confirmed monomeric,
            `0` ligands, `0` missing heavy atoms): residue replication (`G4b`), per-atom `MaxStress+E2`
            `dG_a` & `sigma_a` vs `A7_tess` with depth-stratified 200-seed shuffles & formal
            Mann-Whitney within-residue controls (`G4a`, `G4b`), and real-protein living `CliffordCLR`
            buried polar H-bond/salt-bridge validation (`G4c`).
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
from scipy.stats import binomtest, mannwhitneyu, spearmanr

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

HA_TO_KCAL = sa7.HA_TO_KCAL
KCAL_A2_TO_MN_M = sa7.KCAL_A2_TO_MN_M
AA_ORDER_20 = list(sa7.AA_ORDER_20)
AA_TO_CODE = dict(sa7.AA_TO_CODE)
SC_ATOM_NAMES = dict(sa7.SC_ATOM_NAMES)
ANALOG_HEAVY_TO_PDB = dict(sa7.ANALOG_HEAVY_TO_PDB)
SYMMETRY_ORBITS = dict(sa7.SYMMETRY_ORBITS)
E3_SPECIES = sa7.E3_SPECIES
SHUFFLE_SEEDS_A8 = list(range(3601, 3801))  # 200 fresh deterministic seeds for Stage A.8

STAGEA_DOC = sa7.STAGEA_DOC
STAGEA3_DOC = sa7.STAGEA3_DOC
STAGEA4_DOC = sa7.STAGEA4_DOC
STAGEA5_DOC = sa7.STAGEA5_DOC
STAGEA6_DOC = sa7.STAGEA6_DOC
STAGEA7_DOC = sa7.OUT_DOC_DEFAULT
HYD_DOC = sa7.HYD_DOC

PDB_3_DIR = sa7.PDB_3_DIR
PDB_10_A5_DIR = sa7.PDB_10_A5_DIR
PDB_10_A6_DIR = sa7.PDB_10_A6_DIR
PDB_10_A7_DIR = sa7.PDB_10_A7_DIR
PDB_10_A8_DIR = LP_DIR / "data" / "pdb_stageA8_blind10_v1"
OUT_DOC_DEFAULT = REPO_ROOT / "docs" / "audits" / "maxwell-source-polar-compensated-transfer"

PANEL_3_PIDS = sa7.PANEL_3_PIDS
PANEL_10_A5_PIDS = sa7.PANEL_10_A5_PIDS
PANEL_10_A6_PIDS = sa7.PANEL_10_A6_PIDS
PANEL_10_A7_PIDS = sa7.PANEL_10_A7_PIDS
PANEL_10_A8_PIDS = ("1hcd", "1i2t", "1jli", "1pba", "1t2i", "1ten", "2chf", "2hqi", "2lzm", "2vik")

# Exact 70 immutable pinned upstream inputs (55 Stage A.7 + 5 sealed Stage A.7 JSONs + 10 blind Stage A.8 PDBs)
UPSTREAM_PINS: Dict[str, str] = {
    **sa7.UPSTREAM_PINS,
    "docs/audits/signed-amphipathic-living-transfer/source.json":
        "5b48a93c3cf37f0669f3a06558c6702eb5e6b7b87346b55e02f9196bb5daa107",
    "docs/audits/signed-amphipathic-living-transfer/block1_living_curved_clr.json":
        "16809740d656e0603a1d3eea82c2ee20321687abe4ac5b95099a756db35158d7",
    "docs/audits/signed-amphipathic-living-transfer/block2_amphipathic_clr_aa.json":
        "4ae9540d3179d51f4ae335f434f966fc50f84b57e378ea3861c598a5bcb9cb19",
    "docs/audits/signed-amphipathic-living-transfer/block3_signed_protein_transfer.json":
        "6c2e00e7409a4a693e3745ca3fe1b6440296fd8cc228cd66d79730ea1cde772f",
    "docs/audits/signed-amphipathic-living-transfer/summary.json":
        "8d750a4d264cc59508b51f38fcd3ddaea0de18ed284f830d261dd46873bad884",
    "experiments/lattice_physics/data/pdb_stageA8_blind10_v1/pdb_00001hcd.pdb.gz":
        "473be78ded15ea86eca8e783a4772b0ddf8f446cea718ff397f65273261af92a",
    "experiments/lattice_physics/data/pdb_stageA8_blind10_v1/pdb_00001i2t.pdb.gz":
        "ba142fe8e9de141d5f1ec378f71c761cd158513f789c490322de606b89e60fb6",
    "experiments/lattice_physics/data/pdb_stageA8_blind10_v1/pdb_00001jli.pdb.gz":
        "5936ed42940da60ff200ff2aaba6d8a8666e31f2ea9559bc783c9590ae2444fb",
    "experiments/lattice_physics/data/pdb_stageA8_blind10_v1/pdb_00001pba.pdb.gz":
        "605d6a22d046c7ab2dfaa7714fc3b3f68c99074e15997796bb381c35ffc54114",
    "experiments/lattice_physics/data/pdb_stageA8_blind10_v1/pdb_00001t2i.pdb.gz":
        "74470ef13aa41c801a956ef8ddf8a94346f62428da8b41ac05954bf35c8aa29e",
    "experiments/lattice_physics/data/pdb_stageA8_blind10_v1/pdb_00001ten.pdb.gz":
        "00dc6b9229ec17236e9f233ec515988494a10e6c8dc075b72d0eea6b567e21a5",
    "experiments/lattice_physics/data/pdb_stageA8_blind10_v1/pdb_00002chf.pdb.gz":
        "031290783d7f697723ae00c21868e0d2273814639423138df86db2067c9b25ca",
    "experiments/lattice_physics/data/pdb_stageA8_blind10_v1/pdb_00002hqi.pdb.gz":
        "ded5bd1857e3a59760f0964b9d6900049a41845211e0fa6007f51d1372629d67",
    "experiments/lattice_physics/data/pdb_stageA8_blind10_v1/pdb_00002lzm.pdb.gz":
        "8778a820467fc269f162e5b5924149bf25390ce155a82471e6e3918d73eaf388",
    "experiments/lattice_physics/data/pdb_stageA8_blind10_v1/pdb_00002vik.pdb.gz":
        "ee6adc3f329d9937c9898ef0877ef18ffd6f03cf5a41c4e537a9efcc1ab074c2",
}
assert len(UPSTREAM_PINS) == 70

# Standard IUPAC pH 7.0 heavy-atom hydrogen-bond / salt-bridge donor & acceptor chemistry
# (Zero empirical tables; purely covalent valency. Disulfide CSS.SG and thioether MET.SD have no H-bond valency.)
POLAR_SC_DONORS = {
    ("SER", "OG"), ("THR", "OG1"), ("TYR", "OH"), ("CYS", "SG"),
    ("ASN", "ND2"), ("GLN", "NE2"), ("TRP", "NE1"),
    ("HIS", "ND1"), ("HIS", "NE2"),
    ("LYS", "NZ"), ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"),
}
POLAR_SC_ACCEPTORS = {
    ("SER", "OG"), ("THR", "OG1"), ("TYR", "OH"),
    ("ASN", "OD1"), ("GLN", "OE1"),
    ("HIS", "ND1"), ("HIS", "NE2"),
    ("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2"),
}
PURE_SC_DONORS = POLAR_SC_DONORS - POLAR_SC_ACCEPTORS
PURE_SC_ACCEPTORS = POLAR_SC_ACCEPTORS - POLAR_SC_DONORS
IONIC_SC_ATOMS = {
    ("LYS", "NZ"), ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"),
    ("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2"),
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
# Core Physics 1: Living CliffordCLR Internal H-Bond & Salt-Bridge Law
# =============================================================================

def cosine_solvent_switch(d: float, d_lo: float, d_hi: float) -> float:
    """Zero-parameter smooth C^1 cosine solvent-exclusion switch on [d_lo, d_hi]."""
    if d <= d_lo:
        return 1.0
    if d >= d_hi:
        return 0.0
    u = (d - d_lo) / (d_hi - d_lo)
    return 0.5 * (1.0 + math.cos(math.pi * u))


def clr_hbond_satisfaction(
    s: float,
    r_bulk: float,
    c_bulk: float,
    k_bulk: float,
    v_bulk: float,
    mode: str = "living",
) -> float:
    """Zero-parameter CliffordCLR internal H-bond satisfaction h(s) in [0, 1]:
      mode == 'living': K_eq(c_bulk * s, r_bulk) (dK/dt != 0, exact phase-transition snap-off at s <= 4/(r*c) = 0.80)
      mode == 'frozen': K == K_bulk (dK/dt == 0 static control, strictly <= h_living by variational optimality).
    """
    if s <= 0.0:
        return 0.0
    c_loc = c_bulk * float(s)
    if mode == "living":
        k_val = float(hzp._solve_clr_eq(c_loc, r_bulk))
    elif mode == "frozen":
        k_val = float(k_bulk)
    else:
        raise ValueError(f"Unknown CLR H-bond mode: {mode}")
    v_loc = float(hzp._clr_V(k_val, c_loc, r_bulk))
    if v_loc >= 0.0:
        return 0.0
    return max(0.0, min(1.0, v_loc / v_bulk))


def polar_atom_roles(eff_aa: str, an: str) -> Tuple[bool, bool]:
    """Return (is_donor, is_acceptor) for side-chain heavy atom `(eff_aa, an)`."""
    key = (eff_aa, an)
    return (key in POLAR_SC_DONORS), (key in POLAR_SC_ACCEPTORS)


def compute_polar_satisfaction_profiles(
    seq_names: Sequence[str],
    bb_arr: np.ndarray,
    sc_named: Sequence[Sequence[Tuple[str, str, np.ndarray]]],
    css_set: set,
    el_by_sym: Dict[str, Dict[str, Any]],
    r_w: float,
    r_bulk: float,
    c_bulk: float,
    k_bulk: float,
    v_bulk: float,
) -> Dict[str, List[List[float]]]:
    """Compute exact SE(3)-invariant per-sidechain-atom satisfaction I_a in [0, 1] under:
      - 'living': complementary D<->A polar/salt-bridge partners via living CliffordCLR (dK/dt != 0)
      - 'frozen': complementary D<->A polar/salt-bridge partners via frozen static CLR (dK/dt = 0)
      - 'same_pol': incompatible same-polarity partners (pure D<->pure D or pure A<->pure A) via living CLR
      - 'apolar_ctrl': wrong-chemistry carbon neighbors (i != j, el == 'C') via living CLR.
    Strictly excludes intra-residue (i == j) pairs to eliminate covalent-proximity artifacts.
    """
    rv_el = {s: float(el_by_sym[s]["R_vdW_ang"]) for s in ("C", "N", "O", "S")}
    n_res = len(seq_names)

    # Collect all candidate partner atoms: (res_idx, xyz, r_vdw, is_donor, is_acceptor, is_pure_d, is_pure_a, is_carbon)
    partners: List[Tuple[int, np.ndarray, float, bool, bool, bool, bool, bool]] = []
    for i, aa in enumerate(seq_names):
        eff_aa = "CSS" if (aa == "CYS" and i in css_set) else aa
        # Backbone N (donor if not PRO), CA (C), C (C), O (acceptor)
        if aa != "PRO":
            partners.append((i, bb_arr[i, 0], rv_el["N"], True, False, True, False, False))
        partners.append((i, bb_arr[i, 1], rv_el["C"], False, False, False, False, True))
        partners.append((i, bb_arr[i, 2], rv_el["C"], False, False, False, False, True))
        partners.append((i, bb_arr[i, 3], rv_el["O"], False, True, False, True, False))
        for an, el, pt in sc_named[i]:
            is_d, is_a = polar_atom_roles(eff_aa, an)
            partners.append((
                i, pt, rv_el[el], is_d, is_a,
                bool(is_d and not is_a), bool(is_a and not is_d), bool(el == "C"),
            ))

    p_res = np.array([x[0] for x in partners], dtype=np.int32)
    p_xyz = np.asarray([x[1] for x in partners], dtype=np.float64)
    p_rv = np.array([x[2] for x in partners], dtype=np.float64)
    p_is_d = np.array([x[3] for x in partners], dtype=bool)
    p_is_a = np.array([x[4] for x in partners], dtype=bool)
    p_pure_d = np.array([x[5] for x in partners], dtype=bool)
    p_pure_a = np.array([x[6] for x in partners], dtype=bool)
    p_amphi = p_is_d & p_is_a
    p_is_c = np.array([x[7] for x in partners], dtype=bool)

    two_rw = 2.0 * float(r_w)
    # Precompute exact living critical u_crit = arccos(0.6)/pi for fast exact culling (h == 0 whenever d >= d_crit!)
    s_crit = 4.0 / (r_bulk * c_bulk)
    u_crit = math.acos(max(-1.0, min(1.0, 2.0 * s_crit - 1.0))) / math.pi

    out_liv: List[List[float]] = []
    out_frz: List[List[float]] = []
    out_sp: List[List[float]] = []
    out_pcomp: List[List[float]] = []
    out_psame: List[List[float]] = []
    out_ap: List[List[float]] = []

    for i, aa in enumerate(seq_names):
        eff_aa = "CSS" if (aa == "CYS" and i in css_set) else aa
        l_row: List[float] = []
        f_row: List[float] = []
        sp_row: List[float] = []
        pc_row: List[float] = []
        ps_row: List[float] = []
        ap_row: List[float] = []
        not_self = (p_res != i)

        for an, el, pt in sc_named[i]:
            is_d, is_a = polar_atom_roles(eff_aa, an)
            if not (is_d or is_a):
                l_row.append(0.0); f_row.append(0.0); sp_row.append(0.0)
                pc_row.append(0.0); ps_row.append(0.0); ap_row.append(0.0)
                continue
            ra = rv_el[el]
            dists = np.linalg.norm(p_xyz - pt[None, :], axis=1)
            d_lo = ra + p_rv
            d_cut = d_lo + two_rw * u_crit + 1e-9  # strictly outside living critical radius => h_liv = h_frz = 0!
            near = not_self & (dists < d_cut)

            # 1. Complementary polar/salt-bridge partners (living & frozen)
            comp_mask = near & (((is_d & p_is_a) | (is_a & p_is_d)))
            prod_l = 1.0
            prod_f = 1.0
            for idx in np.flatnonzero(comp_mask):
                s_val = cosine_solvent_switch(float(dists[idx]), float(d_lo[idx]), float(d_lo[idx] + two_rw))
                hl = clr_hbond_satisfaction(s_val, r_bulk, c_bulk, k_bulk, v_bulk, "living")
                hf = clr_hbond_satisfaction(s_val, r_bulk, c_bulk, k_bulk, v_bulk, "frozen")
                prod_l *= (1.0 - hl)
                prod_f *= (1.0 - hf)
            l_row.append(float(1.0 - prod_l))
            f_row.append(float(1.0 - prod_f))

            # 2. Partner-matched incompatible same-polarity control (Phase 5) + strictly pure-vs-pure (G4c.2):
            #    - Phase 5 `same_pol`: amphiprotic (D&A) focal atoms AND amphiprotic partners are held IDENTICAL
            #      to `living`, reversing strictly pure-donor <-> pure-acceptor polarity!
            #    - G4c.2 `pure_comp` vs `pure_same_pol`: excludes amphiprotic partners from BOTH sides on pure
            #      focal atoms (`is_d != is_a`), giving a 100% symmetric pure-vs-pure chemical specificity test.
            pure_d = bool(is_d and not is_a)
            pure_a = bool(is_a and not is_d)
            if pure_d or pure_a:
                sp_mask = near & ((pure_d & (p_pure_d | p_amphi)) | (pure_a & (p_pure_a | p_amphi)))
                prod_sp = 1.0
                for idx in np.flatnonzero(sp_mask):
                    s_val = cosine_solvent_switch(float(dists[idx]), float(d_lo[idx]), float(d_lo[idx] + two_rw))
                    hl = clr_hbond_satisfaction(s_val, r_bulk, c_bulk, k_bulk, v_bulk, "living")
                    prod_sp *= (1.0 - hl)
                sp_row.append(float(1.0 - prod_sp))

                pcomp_mask = near & ((pure_d & p_pure_a) | (pure_a & p_pure_d))
                prod_pc = 1.0
                for idx in np.flatnonzero(pcomp_mask):
                    s_val = cosine_solvent_switch(float(dists[idx]), float(d_lo[idx]), float(d_lo[idx] + two_rw))
                    hl = clr_hbond_satisfaction(s_val, r_bulk, c_bulk, k_bulk, v_bulk, "living")
                    prod_pc *= (1.0 - hl)
                pc_row.append(float(1.0 - prod_pc))

                psame_mask = near & ((pure_d & p_pure_d) | (pure_a & p_pure_a))
                prod_ps = 1.0
                for idx in np.flatnonzero(psame_mask):
                    s_val = cosine_solvent_switch(float(dists[idx]), float(d_lo[idx]), float(d_lo[idx] + two_rw))
                    hl = clr_hbond_satisfaction(s_val, r_bulk, c_bulk, k_bulk, v_bulk, "living")
                    prod_ps *= (1.0 - hl)
                ps_row.append(float(1.0 - prod_ps))
            else:
                sp_row.append(l_row[-1])
                pc_row.append(0.0)
                ps_row.append(0.0)

            # 3. Wrong-chemistry apolar carbon-crowding control
            ap_mask = near & p_is_c
            prod_ap = 1.0
            for idx in np.flatnonzero(ap_mask):
                s_val = cosine_solvent_switch(float(dists[idx]), float(d_lo[idx]), float(d_lo[idx] + two_rw))
                hl = clr_hbond_satisfaction(s_val, r_bulk, c_bulk, k_bulk, v_bulk, "living")
                prod_ap *= (1.0 - hl)
            ap_row.append(float(1.0 - prod_ap))

        out_liv.append(l_row)
        out_frz.append(f_row)
        out_sp.append(sp_row)
        out_pcomp.append(pc_row)
        out_psame.append(ps_row)
        out_ap.append(ap_row)

    return {
        "living": out_liv, "frozen": out_frz, "same_pol": out_sp,
        "pure_comp": out_pcomp, "pure_same_pol": out_psame, "apolar_ctrl": out_ap,
        "partner_pool_counts": {
            "n_pure_donors": int(np.sum(p_pure_d)),
            "n_pure_acceptors": int(np.sum(p_pure_a)),
            "n_amphiprotic": int(np.sum(p_amphi)),
            "n_carbons": int(np.sum(p_is_c)),
        },
    }


# =============================================================================
# Core Physics 2: Landau-Lifshitz Maxwell Boundary-Stress + Solute-Group |E_I|^2
# =============================================================================

def maxwell_stress_tessera_energy(g_tot: float, q_ind: np.ndarray, W: np.ndarray) -> np.ndarray:
    """Exact gauge-invariant Landau-Lifshitz Maxwell boundary-stress tessera energy:
    w_t = q_ind[t]^2 / W[t] >= 0, g_t = g_tot * (w_t / sum_u w_u)."""
    w = (q_ind * q_ind) / W
    w_sum = float(np.sum(w))
    if w_sum <= 1e-30:
        return np.full(len(W), float(g_tot) / float(len(W)), dtype=np.float64)
    return float(g_tot) * (w / w_sum)


def attribute_tessera_energy_to_solute_groups(
    P: np.ndarray,
    g_tess: np.ndarray,
    xyz: np.ndarray,
    q_lowdin: np.ndarray,
    groups: Sequence[Sequence[int]],
) -> np.ndarray:
    """Attribute each tessera's electrostatic energy g_tess[t] to heavy-atom solute source groups I
    in exact proportion to |E_I(r_t)|^2 / sum_J |E_J(r_t)|^2 (strictly E(3)+reflection invariant,
    exact conservation sum_I G_elec(I) == sum_t g_tess[t], non-positive whenever g_tess <= 0)."""
    n_g = len(groups)
    if n_g == 0:
        return np.zeros(0, dtype=np.float64)
    diff = P[:, None, :] - xyz[None, :, :]
    r2 = np.sum(diff * diff, axis=-1)
    r3 = r2 * np.sqrt(np.maximum(r2, 1e-24))
    E_atom = (q_lowdin[None, :, None] / r3[:, :, None]) * diff  # (M, n_at, 3)
    E2_grp = np.zeros((len(P), n_g), dtype=np.float64)
    for k, grp in enumerate(groups):
        Eg = np.sum(E_atom[:, grp, :], axis=1)
        E2_grp[:, k] = np.sum(Eg * Eg, axis=-1)
    denom = np.sum(E2_grp, axis=1, keepdims=True)
    frac = np.where(denom > 1e-30, E2_grp / np.maximum(denom, 1e-30), 1.0 / float(n_g))
    return np.asarray(g_tess @ frac, dtype=np.float64)


# =============================================================================
# Block 1: Living Curved Cavity Anchor + Living CliffordCLR H-Bond Verification
# =============================================================================

def compute_block1_living_clr_and_hbond(
    b1_a: Dict[str, Any], b2_a: Dict[str, Any],
    b1_a3: Dict[str, Any], b1_a4: Dict[str, Any], b1_a6: Dict[str, Any], b1_a7: Dict[str, Any],
) -> Dict[str, Any]:
    # 1. Exact Stage A.7 Block 1 curved cavity anchor reproduction
    b1_recomp = sa7.compute_block1_living_curved_clr(b1_a, b2_a, b1_a3, b1_a4, b1_a6)
    anchor_err = max(
        max(abs(a["living"]["gamma_kcal_per_A2"] - b["living"]["gamma_kcal_per_A2"])
            for a, b in zip(b1_recomp["sphere_sweep"], b1_a7["sphere_sweep"])),
        abs(b1_recomp["rk4_molecular_curvature_ode"]["k_end"] - b1_a7["rk4_molecular_curvature_ode"]["k_end"]),
        abs(b1_recomp["two_solvent_immiscibility"]["living"]["H2O_oil_to_water_kcal"]
            - b1_a7["two_solvent_immiscibility"]["living"]["H2O_oil_to_water_kcal"]),
        abs(b1_recomp["two_solvent_immiscibility"]["living"]["C6H12_oil_to_water_kcal"]
            - b1_a7["two_solvent_immiscibility"]["living"]["C6H12_oil_to_water_kcal"]),
    )

    # 2. Living vs Frozen CliffordCLR internal H-bond phase-transition sweeps
    el_liv = {v["symbol"]: float(v["R_vdW_ang"]) for v in b1_a["arms"]["living"]["elements"].values()}
    r_w = float(b1_a3["by_arm"]["living"]["R_w_vdW_ang"])
    cw = b1_a3["living_water_clr_CP"]
    r_bulk, c_bulk = float(cw["r_bulk"]), float(cw["c_bulk"])
    k_bulk, v_bulk = float(cw["K_bulk"]), float(cw["V_bulk"])
    lam_w_cp = float(cw["Lambda_w_CP_kcal"])
    s_crit = 4.0 / (r_bulk * c_bulk)
    u_crit = math.acos(2.0 * s_crit - 1.0) / math.pi

    s_grid = [0.0, 0.50, 0.70, 0.75, 0.80, 0.82, 0.85, 0.90, 0.95, 1.00]
    s_curve = []
    for s in s_grid:
        hl = clr_hbond_satisfaction(s, r_bulk, c_bulk, k_bulk, v_bulk, "living")
        hf = clr_hbond_satisfaction(s, r_bulk, c_bulk, k_bulk, v_bulk, "frozen")
        s_curve.append({
            "s": s, "c_loc": c_bulk * s,
            "K_eq_living": float(hzp._solve_clr_eq(c_bulk * s, r_bulk)),
            "h_living": hl, "h_frozen": hf, "delta_liv_minus_frz": hl - hf,
        })

    pair_sweeps: Dict[str, Any] = {}
    for pname, (e1, e2) in (("N-O", ("N", "O")), ("O-O", ("O", "O")), ("N-N", ("N", "N")), ("S-O", ("S", "O"))):
        d_lo = el_liv[e1] + el_liv[e2]
        d_hi = d_lo + 2.0 * r_w
        d_crit = d_lo + 2.0 * r_w * u_crit
        # Find exact half-strength distance d_half by bisection on [d_lo, d_crit]
        lo_b, hi_b = d_lo, d_crit
        for _ in range(60):
            mid = 0.5 * (lo_b + hi_b)
            sm = cosine_solvent_switch(mid, d_lo, d_hi)
            if clr_hbond_satisfaction(sm, r_bulk, c_bulk, k_bulk, v_bulk, "living") > 0.5:
                lo_b = mid
            else:
                hi_b = mid
        d_half = 0.5 * (lo_b + hi_b)
        d_samples = [d_lo - 0.25, d_lo, 0.5 * (d_lo + d_half), d_half, 0.5 * (d_half + d_crit), d_crit, d_crit + 0.25, d_hi]
        rows = []
        for dv in d_samples:
            sv = cosine_solvent_switch(dv, d_lo, d_hi)
            rows.append({
                "d_ang": dv, "s": sv,
                "h_living": clr_hbond_satisfaction(sv, r_bulk, c_bulk, k_bulk, v_bulk, "living"),
                "h_frozen": clr_hbond_satisfaction(sv, r_bulk, c_bulk, k_bulk, v_bulk, "frozen"),
            })
        pair_sweeps[pname] = {
            "d_lo_ang": d_lo, "d_hi_ang": d_hi, "d_half_living_ang": d_half, "d_crit_living_ang": d_crit,
            "samples": rows,
        }

    # 3. RK4 ODE verification of living CliffordCLR H-bond relaxation at s=0.90 (ordered) & s=0.75 (subcritical break)
    ode_s90 = hzp._rk4_water_clr(k_bulk, c_bulk * 0.90, lam_w_cp, r=r_bulk, dt=0.5, steps=2400)
    k_eq_90 = float(hzp._solve_clr_eq(c_bulk * 0.90, r_bulk))
    ode_s90["s"] = 0.90
    ode_s90["K_eq_target"] = k_eq_90
    ode_s90["K_end_err"] = abs(ode_s90["k_end"] - k_eq_90)

    ode_s75 = hzp._rk4_water_clr(k_bulk, c_bulk * 0.75, lam_w_cp, r=r_bulk, dt=0.5, steps=2400)
    ode_s75["s"] = 0.75
    ode_s75["K_eq_target"] = 0.0
    ode_s75["K_end_err"] = abs(ode_s75["k_end"] - 0.0)

    # 4. Compensated polar energy & partner union numerical sanity check
    test_hs = [0.25, 0.55]
    I_union = 1.0 - (1.0 - test_hs[0]) * (1.0 - test_hs[1])
    sig_t, af_t, as_t = -0.50, 20.0, 60.0
    e_uncomp = sig_t * af_t
    e_full = sig_t * as_t
    e_part = sig_t * (af_t + I_union * (as_t - af_t))
    fold_pen = e_part - sig_t * as_t
    fold_pen_exact = abs(sig_t) * (1.0 - I_union) * (as_t - af_t)

    return {
        "schema": "rung31_stageA8_block1_living_clr_hbond_v1_0",
        "stageA7_block1_anchor_err": float(anchor_err),
        "curved_cavity_anchor": b1_recomp,
        "R_w_ang": r_w,
        "R_vdW_living_ang": el_liv,
        "r_bulk": r_bulk, "c_bulk": c_bulk, "K_bulk": k_bulk, "V_bulk": v_bulk,
        "s_crit_exact": s_crit,
        "u_crit_exact": u_crit,
        "s_curve": s_curve,
        "pair_sweeps": pair_sweeps,
        "rk4_hbond_s90_ordered": ode_s90,
        "rk4_hbond_s75_subcritical": ode_s75,
        "compensation_identity_check": {
            "I_union": I_union,
            "E_uncomp": e_uncomp, "E_full": e_full, "E_part": e_part,
            "fold_penalty_err": abs(fold_pen - fold_pen_exact),
        },
    }


# =============================================================================
# Block 2: All 24 Species Maxwell Boundary-Stress + Solute-Group |E_I|^2
# =============================================================================

def _decompose_molecule_stageA8_worker(job: Dict[str, Any]) -> Tuple[str, Dict[str, Any]]:
    sp = job["sp"]
    elems = job["symbols"]
    xyz = np.asarray(job["xyz_ang"], dtype=np.float64)
    q_low = np.asarray(job["q_lowdin"], dtype=np.float64)
    el_by_sym = job["el_by_sym"]
    a3_arm = job["a3_arm"]
    a4_arm = job["a4_arm"]
    rho_tet = float(job["rho_tet"])
    r_oo = float(job["r_oo"])
    gamma_cp = float(job["gamma_cp"])
    r_bulk, c_bulk = float(job["r_bulk"]), float(job["c_bulk"])
    k_bulk, v_bulk = float(job["k_bulk"]), float(job["v_bulk"])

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
    A_i, H_i = sa7.exact_per_atom_minkowski_A_H(xyz, rv)
    assert abs(float(np.sum(A_i)) - a_vdw) < 1e-11
    assert abs(float(np.sum(H_i)) - h_vdw) < 1e-11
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

    # 3. Heavy-atom folding (element-aware X-H cutoff: S-H < 1.50 A, C/N/O-H < 1.25 A; GLY=H2 has 0 heavy atoms)
    heavy_idx = [i for i, s in enumerate(elems) if s != "H"]
    h_parents: Dict[int, int] = {}
    if heavy_idx:
        for i, s in enumerate(elems):
            if s == "H":
                ds = [float(np.linalg.norm(xyz[i] - xyz[h])) for h in heavy_idx]
                p_loc = int(np.argmin(ds))
                cut = 1.50 if elems[heavy_idx[p_loc]] == "S" else 1.25
                assert ds[p_loc] < cut, f"Ambiguous H bond {ds[p_loc]} on {sp}"
                h_parents[i] = p_loc
        groups = [[hi] + [i for i, p in h_parents.items() if p == k] for k, hi in enumerate(heavy_idx)]
        A_heavy_sasa, _ = sa7.exact_per_atom_minkowski_A_H(xyz[heavy_idx], rv[heavy_idx] + r_w)
    else:
        groups = []
        A_heavy_sasa = np.zeros(0, dtype=np.float64)

    # 4. Exact SES/SAS operators & 3-method electrostatic partitioning
    Pw, Nw, Ww, own_w = sa7.build_ses_with_owners(xyz, rv, r_w, chg_xyz=xyz, n_pts=194)
    op_w = sda.build_iefpcm_operator(Pw, Nw, Ww, eps_w)
    Po, No, Wo, own_o = sa7.build_union_spheres_with_owners(xyz, rv + r_c, chg_xyz=xyz, n_pts=194)
    op_o = sda.build_iefpcm_operator(Po, No, Wo, eps_o)

    phi_sol_w = np.asarray(job["Phi_sol_w"], dtype=np.float64)
    phi_sol_o = np.asarray(job["Phi_sol_o"], dtype=np.float64)
    g_scrf_w_ref = float(job["G_QM_SCRF_w"])
    g_scrf_o_ref = float(job["G_QM_SCRF_o"])

    q_sol_w = op_w["Q_rf_au"] @ phi_sol_w
    q_sol_o = op_o["Q_rf_au"] @ phi_sol_o
    g_rf_w_t = 0.5 * phi_sol_w * q_sol_w * HA_TO_KCAL
    g_rf_o_t = 0.5 * phi_sol_o * q_sol_o * HA_TO_KCAL
    g_rf_w_recomp = float(np.sum(g_rf_w_t))
    g_rf_o_recomp = float(np.sum(g_rf_o_t))
    lam_w = (g_scrf_w_ref / g_rf_w_recomp) if abs(g_rf_w_recomp) > 1e-15 else 1.0
    lam_o = (g_scrf_o_ref / g_rf_o_recomp) if abs(g_rf_o_recomp) > 1e-15 else 1.0

    # Method A: Stage A.7 tessera-owner (1/2 Phi_sol * q_ind)
    g_a7_w_i = sa7._accumulate_by_owners(lam_w * g_rf_w_t, own_w, n_at)
    g_a7_o_i = sa7._accumulate_by_owners(lam_o * g_rf_o_t, own_o, n_at)
    # Method B: Landau-Lifshitz Maxwell boundary stress by tessera owner
    gt_max_w = maxwell_stress_tessera_energy(g_scrf_w_ref, q_sol_w, Ww)
    gt_max_o = maxwell_stress_tessera_energy(g_scrf_o_ref, q_sol_o, Wo)
    g_mt_w_i = sa7._accumulate_by_owners(gt_max_w, own_w, n_at)
    g_mt_o_i = sa7._accumulate_by_owners(gt_max_o, own_o, n_at)

    def _fold_atoms(arr: np.ndarray) -> np.ndarray:
        if not groups:
            return np.zeros(0, dtype=np.float64)
        return np.array([float(np.sum(arr[grp])) for grp in groups], dtype=np.float64)

    elec_grp_w = {
        "A7_tess": _fold_atoms(g_a7_w_i),
        "MaxStress_tess": _fold_atoms(g_mt_w_i),
        "MaxStress_E2": attribute_tessera_energy_to_solute_groups(Pw, gt_max_w, xyz, q_low, groups),
    }
    elec_grp_o = {
        "A7_tess": _fold_atoms(g_a7_o_i),
        "MaxStress_tess": _fold_atoms(g_mt_o_i),
        "MaxStress_E2": attribute_tessera_energy_to_solute_groups(Po, gt_max_o, xyz, q_low, groups),
    }

    max_elec_w_e2 = float(np.max(elec_grp_w["MaxStress_E2"])) if len(groups) > 0 else 0.0
    max_elec_o_e2 = float(np.max(elec_grp_o["MaxStress_E2"])) if len(groups) > 0 else 0.0

    # 5. Nonpolar per heavy group across living / planar / frozen water cavity modes
    w_cav_o_i = c0_o * float(chi) * (A_i / a_vdw) + c1_o * H_i + g_o_spt * A_i
    w_cav_o_tot = float(np.sum(w_cav_o_i))
    vdw_w_tot = float(np.sum(vdw_w_i))
    vdw_o_tot = float(np.sum(vdw_o_i))

    modes_out: Dict[str, Any] = {}
    for mode in ("living", "planar", "frozen"):
        clr_m = sa7.curved_clr_water_tension(r_eff_w, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, mode)
        g_w_m = clr_m["gamma_kcal_per_A2"]
        w_cav_w_i = c0_w * float(chi) * (A_i / a_vdw) + c1_w * H_i + g_w_m * A_i
        nonpol_i = (w_cav_w_i + vdw_w_i) - (w_cav_o_i + vdw_o_i)
        nonpol_grp = _fold_atoms(nonpol_i)
        dg_mol = float(np.sum(w_cav_w_i) + vdw_w_tot + g_scrf_w_ref - (w_cav_o_tot + vdw_o_tot + g_scrf_o_ref))

        by_method: Dict[str, Any] = {}
        for mname in ("A7_tess", "MaxStress_tess", "MaxStress_E2"):
            grp_dg = nonpol_grp + (elec_grp_w[mname] - elec_grp_o[mname])
            cons_err = abs(float(np.sum(grp_dg)) - dg_mol) if len(groups) > 0 else 0.0
            by_method[mname] = {
                "grp_dG_o2w_kcal": grp_dg.tolist(),
                "conservation_err_kcal": float(cons_err),
            }
        modes_out[mode] = {
            **clr_m,
            "W_cav_water_kcal": float(np.sum(w_cav_w_i)),
            "dG_oil_to_water_QM_SCRF_kcal": dg_mol,
            "by_method": by_method,
        }

    return sp, {
        "n_atoms": n_at,
        "heavy_indices": heavy_idx,
        "heavy_symbols": [elems[i] for i in heavy_idx],
        "heavy_sasa_water_A2": A_heavy_sasa.tolist(),
        "heavy_sasa_total_A2": float(np.sum(A_heavy_sasa)),
        "sasa_water_A2": float(a_sas_w),
        "R_eff_water_ang": r_eff_w,
        "max_group_elec_water_MaxStress_E2_kcal": max_elec_w_e2,
        "max_group_elec_oil_MaxStress_E2_kcal": max_elec_o_e2,
        "modes": modes_out,
    }


def _build_stageA8_tables(
    sp_data: Dict[str, Dict[str, Any]],
    mode: str,
    method: str,
) -> Dict[str, Any]:
    """Build symmetry-orbit-averaged intensive `sigma_atom[aa][an]` and Boltzmann-conjugate
    extensive `dG_atom[aa][an]` (exact sum conservation to molecular dG_o2w), plus residue scales."""
    sigma_atom: Dict[str, Dict[str, float]] = {"GLY": {}}
    dG_atom: Dict[str, Dict[str, float]] = {"GLY": {}}
    s_dG: Dict[str, float] = {"GLY": 0.0}
    s_sigma: Dict[str, float] = {"GLY": 0.0}

    max_grp_err = max(
        rec["modes"][mode]["by_method"][method]["conservation_err_kcal"]
        for rec in sp_data.values()
        if rec["heavy_indices"]
    )
    max_sig_err = 0.0
    max_dg_err = 0.0
    max_orb_err = 0.0

    for aa, pdb_names in ANALOG_HEAVY_TO_PDB.items():
        rec = sp_data[aa]
        grp_dg = np.asarray(rec["modes"][mode]["by_method"][method]["grp_dG_o2w_kcal"], dtype=np.float64)
        a_h = np.asarray(rec["heavy_sasa_water_A2"], dtype=np.float64)
        assert len(pdb_names) == len(grp_dg) == len(a_h)

        dg_bn: Dict[str, float] = {}
        a_bn: Dict[str, float] = {}
        cnt_bn: Dict[str, int] = {}
        for nm, dv, av in zip(pdb_names, grp_dg, a_h):
            dg_bn[nm] = dg_bn.get(nm, 0.0) + float(dv)
            a_bn[nm] = a_bn.get(nm, 0.0) + float(av)
            cnt_bn[nm] = cnt_bn.get(nm, 0) + 1

        sig_map: Dict[str, float] = {}
        dg_map: Dict[str, float] = {}
        for orbit in SYMMETRY_ORBITS[aa]:
            num = sum(dg_bn[nm] for nm in orbit)
            den = sum(a_bn[nm] for nm in orbit)
            assert den > 1e-9
            sv = num / den
            # Mean per-atom extensive dG across equivalent atoms in the orbit (exact conservation!)
            n_tot_orb = sum(cnt_bn[nm] for nm in orbit)
            dg_per_atom = num / float(n_tot_orb)
            for nm in orbit:
                sig_map[nm] = sv
                dg_map[nm] = dg_per_atom
            for na in orbit:
                for nb in orbit:
                    max_orb_err = max(max_orb_err, abs(sig_map[na] - sig_map[nb]), abs(dg_map[na] - dg_map[nb]))

        tot_mol = float(rec["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"])
        reconst_sig = sum(sig_map[nm] * av for nm, av in zip(pdb_names, a_h))
        reconst_dg = sum(dg_map[nm] for nm in pdb_names)
        max_sig_err = max(max_sig_err, abs(reconst_sig - tot_mol))
        max_dg_err = max(max_dg_err, abs(reconst_dg - tot_mol))

        sigma_atom[aa] = sig_map
        dG_atom[aa] = dg_map
        if aa == "CSS":
            s_dG["CSS"] = 0.5 * tot_mol
            s_sigma["CSS"] = tot_mol / float(rec["heavy_sasa_total_A2"])
        else:
            s_dG[aa] = tot_mol
            s_sigma[aa] = tot_mol / float(rec["heavy_sasa_total_A2"])

    # Peptide-context PRO = Ac_Pyr - NMA across 3 pyrrolidine ring CH2 carbons (CB, CG, CD)
    dg_pro = float(sp_data["Ac_Pyr"]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"]) - float(sp_data["NMA"]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"])
    ac_pyr_ah = sp_data["Ac_Pyr"]["heavy_sasa_water_A2"]
    a_pro_3ring = 0.75 * sum(float(ac_pyr_ah[idx]) for idx in (1, 2, 3, 4))
    sig_pro = dg_pro / a_pro_3ring
    sigma_atom["PRO"] = {"CB": sig_pro, "CG": sig_pro, "CD": sig_pro}
    dG_atom["PRO"] = {"CB": dg_pro / 3.0, "CG": dg_pro / 3.0, "CD": dg_pro / 3.0}
    s_dG["PRO"] = dg_pro
    s_sigma["PRO"] = sig_pro
    max_sig_err = max(max_sig_err, abs(sig_pro * a_pro_3ring - dg_pro))
    max_dg_err = max(max_dg_err, abs(sum(dG_atom["PRO"].values()) - dg_pro))

    max_n14 = max(s_dG[k] for k in sa7.RW1988_NEUTRAL14_KCAL)
    h_clipped = {aa: (0.0 if aa == "GLY" else max(0.0, s_dG[aa]) / max_n14) for aa in AA_ORDER_20}
    h_clipped["CSS"] = max(0.0, s_dG["CSS"]) / max_n14

    return {
        "sigma_atom": sigma_atom,
        "dG_atom": dG_atom,
        "s_dG": s_dG,
        "s_sigma": s_sigma,
        "h_clipped": h_clipped,
        "max_grp_conservation_err_kcal": float(max_grp_err),
        "max_sigma_conservation_err_kcal": float(max_sig_err),
        "max_dG_conservation_err_kcal": float(max_dg_err),
        "max_sym_orbit_err": float(max_orb_err),
    }


def _area_weighted_subset_sigma(sp: str, atoms: Sequence[str], sp_data: Dict[str, Any], tables: Dict[str, Any]) -> float:
    """Exact area-weighted mean transfer density (sum_{a in S} dG_a) / (sum_{a in S} A_a)."""
    rec = sp_data[sp]
    pdb_names = ANALOG_HEAVY_TO_PDB[sp]
    a_h = rec["heavy_sasa_water_A2"]
    sig_m = tables["sigma_atom"][sp]
    aset = set(atoms)
    num = sum(float(sig_m[nm]) * float(av) for nm, av in zip(pdb_names, a_h) if nm in aset)
    den = sum(float(av) for nm, av in zip(pdb_names, a_h) if nm in aset)
    return float(num / den)


def compute_block2_maxwell_source_aa(
    b1_a: Dict[str, Any], b3_a: Dict[str, Any], b4_a: Dict[str, Any],
    b1_a3: Dict[str, Any], b1_a4: Dict[str, Any], b2_a5: Dict[str, Any],
    b2_a6: Dict[str, Any], b2_a7: Dict[str, Any],
    max_workers: int = 8,
) -> Dict[str, Any]:
    el_liv = {v["symbol"]: v for v in b1_a["arms"]["living"]["elements"].values()}
    a3_arm = b1_a3["by_arm"]["living"]
    a4_arm = b1_a4["by_arm"]["living"]
    rho_tet = float(b1_a3["rho_tet_A_inv3"])
    r_oo = float(b1_a3["R_OO_polished_ang"])
    gamma_cp = float(b1_a3["gamma_CP_kcal_per_A2"])
    cw = b1_a3["living_water_clr_CP"]
    r_bulk, c_bulk, k_bulk, v_bulk = float(cw["r_bulk"]), float(cw["c_bulk"]), float(cw["K_bulk"]), float(cw["V_bulk"])

    mol_specs: Dict[str, Dict[str, Any]] = {}
    for sp in sorted(b4_a["species"].keys()):
        rec = b4_a["species"][sp]
        mol_specs[sp] = {"symbols": list(rec["symbols"]), "xyz_ang": list(rec["xyz_ang"]), "q_lowdin": list(rec["q_lowdin"])}
    nma_t = b3_a["nma"]["trans"]
    mol_specs["NMA"] = {"symbols": list(nma_t["symbols"]), "xyz_ang": list(nma_t["xyz_ang"]), "q_lowdin": list(nma_t["q_lowdin"])}
    acp = b2_a5["ac_pyr_ab_initio"]
    mol_specs["Ac_Pyr"] = {"symbols": list(acp["symbols"]), "xyz_ang": list(acp["xyz_ang"]), "q_lowdin": list(acp["q_lowdin"])}

    a6_sp = b2_a6["arms"]["living"]["species"]
    jobs = []
    for sp, ms in sorted(mol_specs.items()):
        wq, oq = a6_sp[sp]["water_qm"], a6_sp[sp]["oil_qm"]
        jobs.append({
            "sp": sp, "symbols": ms["symbols"], "xyz_ang": ms["xyz_ang"], "q_lowdin": ms["q_lowdin"],
            "el_by_sym": el_liv, "a3_arm": a3_arm, "a4_arm": a4_arm, "rho_tet": rho_tet,
            "r_oo": r_oo, "gamma_cp": gamma_cp, "r_bulk": r_bulk, "c_bulk": c_bulk, "k_bulk": k_bulk, "v_bulk": v_bulk,
            "Phi_sol_w": wq["Phi_sol_au"], "Phi_sol_o": oq["Phi_sol_au"],
            "G_QM_SCRF_w": float(wq["G_QM_SCRF_kcal"]), "G_QM_SCRF_o": float(oq["G_QM_SCRF_kcal"]),
        })

    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            sp_data = dict(ex.map(_decompose_molecule_stageA8_worker, jobs))
    else:
        sp_data = dict(_decompose_molecule_stageA8_worker(j) for j in jobs)

    # Verify exact molecular anchor reproduction against Stage A.7 across all 24 species & all 3 modes
    max_a7_mol_err = 0.0
    for sp, dec in sp_data.items():
        for mode in ("living", "planar", "frozen"):
            err = abs(dec["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"]
                      - b2_a7["species"][sp]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"])
            max_a7_mol_err = max(max_a7_mol_err, err)

    # Exact E(3) + reflection invariance check on MaxStress_E2 across all 6 E3_SPECIES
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

    e3_jobs = []
    for sp in E3_SPECIES:
        a6r = a6_sp[sp]
        xyz0 = np.asarray(mol_specs[sp]["xyz_ang"], dtype=np.float64)
        for op_tag, R_op in (("e3_rot", R_rot), ("e3_refl", R_refl)):
            xt = xyz0 @ R_op.T + T_shift
            er = a6r["e3_qm_scrf_raw"][op_tag]
            e3_jobs.append({
                "sp": f"{sp}__{op_tag}", "symbols": mol_specs[sp]["symbols"],
                "xyz_ang": xt.tolist(), "q_lowdin": mol_specs[sp]["q_lowdin"],
                "el_by_sym": el_liv, "a3_arm": a3_arm, "a4_arm": a4_arm, "rho_tet": rho_tet,
                "r_oo": r_oo, "gamma_cp": gamma_cp, "r_bulk": r_bulk, "c_bulk": c_bulk, "k_bulk": k_bulk, "v_bulk": v_bulk,
                "Phi_sol_w": er["water_Phi_sol_au"], "Phi_sol_o": er["oil_Phi_sol_au"],
                "G_QM_SCRF_w": float(er["water_G_QM_SCRF_kcal"]), "G_QM_SCRF_o": float(er["oil_G_QM_SCRF_kcal"]),
            })
    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            e3_res = dict(ex.map(_decompose_molecule_stageA8_worker, e3_jobs))
    else:
        e3_res = dict(_decompose_molecule_stageA8_worker(j) for j in e3_jobs)

    tables_liv_e2 = _build_stageA8_tables(sp_data, "living", "MaxStress_E2")
    e3_sigma_errs: Dict[str, float] = {}
    e3_dg_errs: Dict[str, float] = {}
    for sp in E3_SPECIES:
        se_max = 0.0; de_max = 0.0
        pdb_names = ANALOG_HEAVY_TO_PDB[sp]
        for op_tag in ("e3_rot", "e3_refl"):
            dec_t = e3_res[f"{sp}__{op_tag}"]
            grp_dg = np.asarray(dec_t["modes"]["living"]["by_method"]["MaxStress_E2"]["grp_dG_o2w_kcal"], dtype=np.float64)
            a_h = np.asarray(dec_t["heavy_sasa_water_A2"], dtype=np.float64)
            dg_bn: Dict[str, float] = {}; a_bn: Dict[str, float] = {}; cnt_bn: Dict[str, int] = {}
            for nm, dv, av in zip(pdb_names, grp_dg, a_h):
                dg_bn[nm] = dg_bn.get(nm, 0.0) + float(dv)
                a_bn[nm] = a_bn.get(nm, 0.0) + float(av)
                cnt_bn[nm] = cnt_bn.get(nm, 0) + 1
            for orbit in SYMMETRY_ORBITS[sp]:
                sv = sum(dg_bn[nm] for nm in orbit) / sum(a_bn[nm] for nm in orbit)
                dgv = sum(dg_bn[nm] for nm in orbit) / float(sum(cnt_bn[nm] for nm in orbit))
                for nm in orbit:
                    se_max = max(se_max, abs(sv - tables_liv_e2["sigma_atom"][sp][nm]))
                    de_max = max(de_max, abs(dgv - tables_liv_e2["dG_atom"][sp][nm]))
        e3_sigma_errs[sp] = se_max
        e3_dg_errs[sp] = de_max

    # Build all mode x method tables
    methods_out: Dict[str, Dict[str, Any]] = {}
    for mode in ("living", "planar", "frozen"):
        methods_out[mode] = {}
        for mname in ("A7_tess", "MaxStress_tess", "MaxStress_E2"):
            methods_out[mode][mname] = _build_stageA8_tables(sp_data, mode, mname)

    # Amphipathic checks (area-weighted conservative + unweighted LYS/ARG + CSS>0>CYS)
    t_e2 = methods_out["living"]["MaxStress_E2"]
    t_a7 = methods_out["living"]["A7_tess"]
    sig_e2 = t_e2["sigma_atom"]
    sig_a7 = t_a7["sigma_atom"]
    dg_e2 = t_e2["dG_atom"]

    tyr_ring_aw = _area_weighted_subset_sigma("TYR", ("CB","CG","CD1","CD2","CE1","CE2","CZ"), sp_data, t_e2)
    trp_ring_aw = _area_weighted_subset_sigma("TRP", ("CB","CG","CD1","CE2","CD2","CZ2","CH2","CZ3","CE3"), sp_data, t_e2)
    thr_ap_aw = _area_weighted_subset_sigma("THR", ("CB","CG2"), sp_data, t_e2)
    lys_stem_aw = _area_weighted_subset_sigma("LYS", ("CB","CG","CD","CE"), sp_data, t_e2)
    arg_stem_aw = _area_weighted_subset_sigma("ARG", ("CB","CG","CD"), sp_data, t_e2)
    arg_guan_aw = _area_weighted_subset_sigma("ARG", ("NE","CZ","NH1","NH2"), sp_data, t_e2)

    lys_stem_unw_e2 = float(fmean(sig_e2["LYS"][a] for a in ("CB","CG","CD","CE")))
    lys_stem_unw_a7 = float(fmean(sig_a7["LYS"][a] for a in ("CB","CG","CD","CE")))
    arg_stem_unw_e2 = float(fmean(sig_e2["ARG"][a] for a in ("CB","CG","CD")))
    arg_stem_unw_a7 = float(fmean(sig_a7["ARG"][a] for a in ("CB","CG","CD")))

    amphipathic_checks = {
        "TYR_ring_aw_pos_OH_neg": bool(tyr_ring_aw > 0.0 and sig_e2["TYR"]["OH"] < 0.0),
        "TRP_ring_aw_pos_NE1_neg": bool(trp_ring_aw > 0.0 and sig_e2["TRP"]["NE1"] < 0.0),
        "THR_apolar_pos_OG1_neg": bool(sig_e2["THR"]["CG2"] > 0.0 and thr_ap_aw > 0.0 and sig_e2["THR"]["OG1"] < 0.0),
        "LYS_stem_pos_NZ_neg": bool(lys_stem_aw > 0.0 and lys_stem_unw_e2 > 0.0 and sig_e2["LYS"]["NZ"] < 0.0),
        "ARG_stem_pos_guan_neg": bool(arg_stem_aw > 0.0 and arg_stem_unw_e2 > 0.0 and arg_guan_aw < 0.0),
        "CSS_SG_pos_CYS_SG_neg": bool(sig_e2["CSS"]["SG"] > 0.0 and sig_e2["CYS"]["SG"] < 0.0 and dg_e2["CSS"]["SG"] > 0.0 and dg_e2["CYS"]["SG"] < 0.0),
        "LYS_ARG_spillover_eliminated_vs_A7": bool(lys_stem_unw_e2 > 0.0 and lys_stem_unw_e2 > lys_stem_unw_a7 and arg_stem_unw_e2 > 0.0 and arg_stem_unw_e2 > arg_stem_unw_a7),
        "values": {
            "TYR_ring_aw": tyr_ring_aw, "TYR_OH": sig_e2["TYR"]["OH"],
            "TRP_ring_aw": trp_ring_aw, "TRP_NE1": sig_e2["TRP"]["NE1"],
            "THR_ap_aw": thr_ap_aw, "THR_CG2": sig_e2["THR"]["CG2"], "THR_OG1": sig_e2["THR"]["OG1"],
            "LYS_stem_aw": lys_stem_aw, "LYS_stem_unw_E2": lys_stem_unw_e2, "LYS_stem_unw_A7": lys_stem_unw_a7, "LYS_NZ": sig_e2["LYS"]["NZ"],
            "ARG_stem_aw": arg_stem_aw, "ARG_stem_unw_E2": arg_stem_unw_e2, "ARG_stem_unw_A7": arg_stem_unw_a7, "ARG_guan_aw": arg_guan_aw,
            "CSS_SG_sigma": sig_e2["CSS"]["SG"], "CYS_SG_sigma": sig_e2["CYS"]["SG"],
        },
    }

    max_group_elec_w = max(rec["max_group_elec_water_MaxStress_E2_kcal"] for rec in sp_data.values() if rec["heavy_indices"])
    max_group_elec_o = max(rec["max_group_elec_oil_MaxStress_E2_kcal"] for rec in sp_data.values() if rec["heavy_indices"])

    return {
        "schema": "rung31_stageA8_block2_maxwell_source_aa_v1_0",
        "max_a7_molecular_anchor_err_kcal": float(max_a7_mol_err),
        "max_group_elec_water_MaxStress_E2_kcal": float(max_group_elec_w),
        "max_group_elec_oil_MaxStress_E2_kcal": float(max_group_elec_o),
        "e3_per_atom_sigma_errors": e3_sigma_errs,
        "e3_per_atom_dG_errors": e3_dg_errs,
        "max_e3_per_atom_sigma_err": float(max(e3_sigma_errs.values())),
        "max_e3_per_atom_dG_err": float(max(e3_dg_errs.values())),
        "amphipathic_checks": amphipathic_checks,
        "gamma_alkane_living_kcal_per_A2": float(b2_a7["modes"]["living"]["gamma_alkane_kcal_per_A2"]),
        "modes": methods_out,
        "species": sp_data,
    }


# =============================================================================
# Block 3A & 3B: Phase 5 Causal 2x2 (H1 & H2) + 5 Disjoint PDB Panels (43 PDBs)
# =============================================================================

def _eval_fold_delta_compensated(
    seq_names: Sequence[str],
    folded_a: Sequence[Sequence[float]],
    self_a: Sequence[Sequence[float]],
    css_set: set,
    sigma_table: Dict[str, Dict[str, float]],
    sat_profile: Optional[Sequence[Sequence[float]]] = None,
    scale_factor: float = 1.0,
) -> float:
    """Exact unified folding transfer free energy relative to isolated-residue exposed reference:
      Delta E_fold = -sum_{sigma >= 0} sigma * A_buried + sum_{sigma < 0} |sigma| * (1 - I_a) * A_buried.
    """
    tot = 0.0
    for i, aa in enumerate(seq_names):
        if aa == "GLY":
            continue
        eff_aa = "CSS" if (aa == "CYS" and i in css_set) else aa
        smap = sigma_table[eff_aa]
        sat_i = sat_profile[i] if sat_profile is not None else None
        for k, (an, af, aself) in enumerate(zip(SC_ATOM_NAMES[aa], folded_a[i], self_a[i])):
            ab = max(0.0, float(aself) - float(af))
            sig = float(smap[an])
            if sig >= 0.0:
                tot -= scale_factor * sig * ab
            else:
                iv = float(sat_i[k]) if sat_i is not None else 0.0
                tot += scale_factor * (-sig) * (1.0 - iv) * ab
    return float(tot)


def _exact_signflip_p_greater(vals: Sequence[float]) -> float:
    """Exact one-sided paired sign-flip randomization p-value over all 2^n protein sign assignments."""
    arr = [float(v) for v in vals]
    n = len(arr)
    if n == 0:
        return 1.0
    obs = sum(arr)
    n_ge = 0
    for signs in itertools.product((-1.0, 1.0), repeat=n):
        if sum(s * v for s, v in zip(signs, arr)) >= obs - 1e-12:
            n_ge += 1
    return float(n_ge / (2 ** n))


def _pdb_worker_stageA8(job: Dict[str, Any]) -> Tuple[str, Dict[str, Any]]:
    pid, base = sa7._pdb_worker_task(job)
    # Also compute living/frozen/same_pol/pure_comp/pure_same_pol/apolar_ctrl satisfaction on deposited structures!
    pdb_path = Path(job["pdb_path"])
    ch, seq_names, aa_codes, bb_arr, sc_cry = sa7.parse_pdb_named_heavy(pdb_path)
    css_cry_set = {idx for i, j, _ in base["disulfide_pairs_crystal"] for idx in (i, j)}
    sat_cry = compute_polar_satisfaction_profiles(
        seq_names, bb_arr, sc_cry, css_cry_set,
        job["el_by_sym"], float(job["r_w"]),
        float(job["r_bulk"]), float(job["c_bulk"]), float(job["k_bulk"]), float(job["v_bulk"]),
    )
    # Attach exact satisfaction profiles per non-GLY residue's deposited atoms
    non_gly_idx = [i for i, aa in enumerate(seq_names) if aa != "GLY"]
    assert len(non_gly_idx) == len(base["residues"])
    for res_row, i_res in zip(base["residues"], non_gly_idx):
        for k, at in enumerate(res_row["atoms_crystal"]):
            at["I_living"] = sat_cry["living"][i_res][k]
            at["I_frozen"] = sat_cry["frozen"][i_res][k]
            at["I_same_pol"] = sat_cry["same_pol"][i_res][k]
            at["I_pure_comp"] = sat_cry["pure_comp"][i_res][k]
            at["I_pure_same_pol"] = sat_cry["pure_same_pol"][i_res][k]
            at["I_apolar_ctrl"] = sat_cry["apolar_ctrl"][i_res][k]
    base["partner_pool_counts"] = sat_cry["partner_pool_counts"]
    return pid, base


def _summarize_paired_with_ctrl_mw(
    diffs: List[float],
    ctrl_diffs: List[float],
    by_pdb_diffs: Optional[Dict[str, List[float]]] = None,
) -> Dict[str, Any]:
    n_tot = len(diffs)
    n_pos = sum(1 for v in diffs if v > 1e-12)
    n_neg = sum(1 for v in diffs if v < -1e-12)
    n_ties = n_tot - n_pos - n_neg
    n_nt = n_pos + n_neg
    sp_p = float(binomtest(n_pos, n_nt, 0.5, alternative="greater").pvalue) if n_nt > 0 else 1.0
    mw_p = float(mannwhitneyu(diffs, ctrl_diffs, alternative="greater").pvalue) if (diffs and ctrl_diffs) else 1.0
    out: Dict[str, Any] = {
        "n_residues": int(n_tot),
        "n_pos": int(n_pos),
        "n_neg": int(n_neg),
        "n_ties": int(n_ties),
        "n_non_tied": int(n_nt),
        "frac_pos_of_non_tied": float(n_pos / n_nt) if n_nt > 0 else 0.0,
        "mean_diff": float(fmean(diffs)) if n_tot > 0 else 0.0,
        "sign_test_p_one_sided_excl_ties": sp_p,
        "mw_vs_apolar_ctrl_p_one_sided": mw_p,
    }
    if by_pdb_diffs is not None:
        out["n_pdbs_with_data"] = int(sum(1 for vs in by_pdb_diffs.values() if vs))
        out["n_pdbs_positive_mean"] = int(sum(1 for vs in by_pdb_diffs.values() if vs and fmean(vs) > 0.0))
    return out


def _evaluate_panel_stageA8(
    panel_name: str,
    pids: Sequence[str],
    pdb_results: Dict[str, Dict[str, Any]],
    b2: Dict[str, Any],
    h_a3_map: Dict[str, float],
    h_a6_map: Dict[str, float],
) -> Dict[str, Any]:
    t_liv_e2 = b2["modes"]["living"]["MaxStress_E2"]
    t_liv_mt = b2["modes"]["living"]["MaxStress_tess"]
    t_liv_a7 = b2["modes"]["living"]["A7_tess"]
    t_pln_e2 = b2["modes"]["planar"]["MaxStress_E2"]
    t_frz_e2 = b2["modes"]["frozen"]["MaxStress_E2"]

    # 1. Residue-level factorial (identical exact structure to Stage A.7!)
    res_scales: Dict[str, Tuple[Dict[str, float], bool]] = {
        "h_A6_clipped": (h_a6_map, False),
        "h_A8_clipped_living": (t_liv_e2["h_clipped"], True),
        "s_A8_signed_no_css": (t_liv_e2["s_dG"], False),
        "s_A8_signed_css": (t_liv_e2["s_dG"], True),
        "s_A8_signed_css_planar": (t_pln_e2["s_dG"], True),
        "s_A8_signed_css_frozen_clr": (t_frz_e2["s_dG"], True),
        "h_A3_vapor_water": (h_a3_map, False),
    }

    b_cry_all = []; b_reb_all = []; b_sph_all = []
    sz_cry_all = []; sz_reb_all = []; sz_sph_all = []
    aa_all = []; css_c_all = []; css_r_all = []
    fid_by_pdb = {}
    for pid in pids:
        rows = pdb_results[pid]["residues"]
        bc = [r["burial_crystal"] for r in rows]
        br = [r["burial_rebuilt"] for r in rows]
        bs = [r["burial_sphere"] for r in rows]
        rc_r, _ = sa7.safe_spearman(br, bc)
        rs_r, _ = sa7.safe_spearman(bs, bc)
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

    fid_rc_rho, fid_rc_p = sa7.safe_spearman(b_reb_all, b_cry_all)
    fid_sc_rho, fid_sc_p = sa7.safe_spearman(b_sph_all, b_cry_all)
    burial_fidelity = {
        "rebuilt_vs_crystal_spearman_rho": fid_rc_rho,
        "rebuilt_vs_crystal_spearman_p": fid_rc_p,
        "rebuilt_vs_crystal_mae": float(fmean(abs(x - y) for x, y in zip(b_reb_all, b_cry_all))),
        "sphere_vs_crystal_spearman_rho": fid_sc_rho,
        "sphere_vs_crystal_spearman_p": fid_sc_p,
        "sphere_vs_crystal_mae": float(fmean(abs(x - y) for x, y in zip(b_sph_all, b_cry_all))),
        "by_pdb": fid_by_pdb,
    }

    geom_modes_out: Dict[str, Any] = {}
    non_gly_types = [aa for aa in AA_ORDER_20 if aa != "GLY"] + ["CSS"]
    base_res_vals = [float(t_liv_e2["s_dG"][t]) for t in non_gly_types]
    for gmode, b_vec, sz_vec, css_vec in (
        ("crystal_all_atom", b_cry_all, sz_cry_all, css_c_all),
        ("rebuilt_all_atom", b_reb_all, sz_reb_all, css_r_all),
        ("single_sphere", b_sph_all, sz_sph_all, css_r_all),
    ):
        scales_out: Dict[str, Any] = {}
        for sc_name, (w_map, use_css) in res_scales.items():
            xs = [float(w_map["CSS"] if (use_css and is_c) else w_map[aa]) for aa, is_c in zip(aa_all, css_vec)]
            rho, pv = sa7.safe_spearman(xs, b_vec)
            prho = sa7.partial_spearman(np.asarray(xs), np.asarray(b_vec), np.asarray(sz_vec))
            by_pdb = {}
            for pid in pids:
                rows = pdb_results[pid]["residues"]
                px = [float(w_map["CSS"] if (use_css and (r["is_css_crystal"] if gmode == "crystal_all_atom" else r["is_css_rebuilt"])) else w_map[r["aa"]]) for r in rows]
                py = [r["burial_rebuilt"] if gmode == "rebuilt_all_atom" else (r["burial_sphere"] if gmode == "single_sphere" else r["burial_crystal"]) for r in rows]
                pr, pp = sa7.safe_spearman(px, py)
                by_pdb[pid] = {"spearman_rho": pr, "spearman_p": pp, "n": len(rows)}
            scales_out[sc_name] = {
                "pooled_spearman_rho": rho, "pooled_spearman_p": pv,
                "pooled_partial_spearman_ctrl_size": prho,
                "min_pdb_rho": min(v["spearman_rho"] for v in by_pdb.values() if v["spearman_rho"] is not None),
                "by_pdb": by_pdb,
            }
        obs_rho = float(scales_out["s_A8_signed_css"]["pooled_spearman_rho"])
        perm_rhos = []; n_ge = 0
        for sd in SHUFFLE_SEEDS_A8:
            rng = np.random.default_rng(sd)
            pmap = dict(zip(non_gly_types, rng.permutation(base_res_vals)))
            px = [float(pmap["CSS"] if is_c else pmap[aa]) for aa, is_c in zip(aa_all, css_vec)]
            pr, _ = sa7.safe_spearman(px, b_vec)
            pr_f = float(pr) if pr is not None else 0.0
            perm_rhos.append(pr_f)
            if pr_f >= obs_rho - 1e-12:
                n_ge += 1
        geom_modes_out[gmode] = {
            "scales": scales_out,
            "shuffled_s_A8_null": {
                "n_perms": len(SHUFFLE_SEEDS_A8),
                "mean_rho": float(fmean(perm_rhos)), "max_rho": float(max(perm_rhos)),
                "n_ge_obs": int(n_ge), "empirical_perm_p_one_sided": float((n_ge + 1) / (len(SHUFFLE_SEEDS_A8) + 1)),
            },
        }

    # 2. Per-atom H1 comparison: MaxStress_E2 (dG_a & sigma_a) vs MaxStress_tess vs A7_tess
    sig_e2 = t_liv_e2["sigma_atom"]; dg_e2 = t_liv_e2["dG_atom"]
    sig_mt = t_liv_mt["sigma_atom"]; dg_mt = t_liv_mt["dG_atom"]
    sig_a7 = t_liv_a7["sigma_atom"]; dg_a7 = t_liv_a7["dG_atom"]
    sig_frz = t_frz_e2["sigma_atom"]; dg_frz = t_frz_e2["dG_atom"]

    all_atom_types = [(aa, an) for aa in sorted(sig_e2.keys()) if aa != "GLY" for an in SC_ATOM_NAMES[aa]]
    base_sig_e2 = np.array([float(sig_e2[aa][an]) for aa, an in all_atom_types], dtype=np.float64)
    base_dg_e2 = np.array([float(dg_e2[aa][an]) for aa, an in all_atom_types], dtype=np.float64)
    depth_tiers = sorted({sa7.atom_covalent_depth(an) for _, an in all_atom_types})
    tier_indices = {d: [idx for idx, (_, an) in enumerate(all_atom_types) if sa7.atom_covalent_depth(an) == d] for d in depth_tiers}

    def _run_perm_nulls(base_vec: np.ndarray, obs_r: float, atype_v: Sequence[Tuple[str, str]], bur_v: Sequence[float]) -> Tuple[Dict[str, Any], Dict[str, Any]]:
        u_rhos = []; u_ge = 0; ds_rhos = []; ds_ge = 0
        for sd in SHUFFLE_SEEDS_A8:
            rng = np.random.default_rng(sd)
            pv_u = rng.permutation(base_vec)
            pm_u = dict(zip(all_atom_types, pv_u))
            ru, _ = sa7.safe_spearman([float(pm_u[t]) for t in atype_v], bur_v)
            ruf = float(ru) if ru is not None else 0.0
            u_rhos.append(ruf)
            if ruf >= obs_r - 1e-12: u_ge += 1

            rng2 = np.random.default_rng(sd)
            pv_ds = base_vec.copy()
            for d in depth_tiers:
                idxs_d = tier_indices[d]
                pv_ds[idxs_d] = rng2.permutation(base_vec[idxs_d])
            pm_ds = dict(zip(all_atom_types, pv_ds))
            rds, _ = sa7.safe_spearman([float(pm_ds[t]) for t in atype_v], bur_v)
            rdsf = float(rds) if rds is not None else 0.0
            ds_rhos.append(rdsf)
            if rdsf >= obs_r - 1e-12: ds_ge += 1
        return (
            {"n_perms": len(SHUFFLE_SEEDS_A8), "mean_rho": float(fmean(u_rhos)), "max_rho": float(max(u_rhos)),
             "n_ge_obs": int(u_ge), "empirical_perm_p_one_sided": float((u_ge + 1) / (len(SHUFFLE_SEEDS_A8) + 1))},
            {"n_perms": len(SHUFFLE_SEEDS_A8), "mean_rho": float(fmean(ds_rhos)), "max_rho": float(max(ds_rhos)),
             "n_ge_obs": int(ds_ge), "empirical_perm_p_one_sided": float((ds_ge + 1) / (len(SHUFFLE_SEEDS_A8) + 1))},
        )

    TYR_RING = ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")
    TRP_RING = ("CB", "CG", "CD1", "CE2", "CD2", "CZ2", "CH2", "CZ3", "CE3")
    LYS_STEM = ("CB", "CG", "CD", "CE")
    ARG_STEM = ("CB", "CG", "CD")
    ARG_GUAN = ("NE", "CZ", "NH1", "NH2")

    per_atom_out: Dict[str, Any] = {}
    for gmode, a_key, css_key in (
        ("crystal_all_atom", "atoms_crystal", "is_css_crystal"),
        ("rebuilt_all_atom", "atoms_rebuilt", "is_css_rebuilt"),
    ):
        v_sig_e2 = []; v_dg_e2 = []; v_sig_mt = []; v_dg_mt = []
        v_sig_a7 = []; v_dg_a7 = []; v_sig_frz = []; v_dg_frz = []
        bur_v = []; dep_v = []; atype_v = []

        within_diffs: List[float] = []; within_by_pdb = {pid: [] for pid in pids}
        tyr_diffs: List[float] = []; tyr_by_pdb = {pid: [] for pid in pids}
        trp_diffs: List[float] = []; trp_by_pdb = {pid: [] for pid in pids}
        thr_diffs: List[float] = []; thr_by_pdb = {pid: [] for pid in pids}
        lys_diffs: List[float] = []; lys_by_pdb = {pid: [] for pid in pids}
        arg_diffs: List[float] = []; arg_by_pdb = {pid: [] for pid in pids}
        apolar_ctrl_diffs: List[float] = []

        for pid in pids:
            for r in pdb_results[pid]["residues"]:
                eff_aa = "CSS" if (r["aa"] == "CYS" and r[css_key]) else r["aa"]
                ap_b = []; po_b = []; b_by_an: Dict[str, float] = {}
                for at in r[a_key]:
                    an = at["name"]
                    bv = float(at["burial"])
                    b_by_an[an] = bv
                    se = float(sig_e2[eff_aa][an])
                    v_sig_e2.append(se); v_dg_e2.append(float(dg_e2[eff_aa][an]))
                    v_sig_mt.append(float(sig_mt[eff_aa][an])); v_dg_mt.append(float(dg_mt[eff_aa][an]))
                    v_sig_a7.append(float(sig_a7[eff_aa][an])); v_dg_a7.append(float(dg_a7[eff_aa][an]))
                    v_sig_frz.append(float(sig_frz[eff_aa][an])); v_dg_frz.append(float(dg_frz[eff_aa][an]))
                    bur_v.append(bv); dep_v.append(float(at["depth"])); atype_v.append((eff_aa, an))
                    if se > 0.0: ap_b.append(bv)
                    elif se < 0.0: po_b.append(bv)
                if ap_b and po_b:
                    d_w = float(fmean(ap_b) - fmean(po_b))
                    within_diffs.append(d_w); within_by_pdb[pid].append(d_w)
                if eff_aa == "TYR":
                    td = float(fmean(b_by_an[a] for a in TYR_RING) - b_by_an["OH"])
                    tyr_diffs.append(td); tyr_by_pdb[pid].append(td)
                elif eff_aa == "TRP":
                    wd = float(fmean(b_by_an[a] for a in TRP_RING) - b_by_an["NE1"])
                    trp_diffs.append(wd); trp_by_pdb[pid].append(wd)
                elif eff_aa == "THR":
                    thd = float(b_by_an["CG2"] - b_by_an["OG1"])
                    thr_diffs.append(thd); thr_by_pdb[pid].append(thd)
                elif eff_aa == "LYS":
                    ld = float(fmean(b_by_an[a] for a in LYS_STEM) - b_by_an["NZ"])
                    lys_diffs.append(ld); lys_by_pdb[pid].append(ld)
                elif eff_aa == "ARG":
                    ad = float(fmean(b_by_an[a] for a in ARG_STEM) - fmean(b_by_an[a] for a in ARG_GUAN))
                    arg_diffs.append(ad); arg_by_pdb[pid].append(ad)
                elif eff_aa == "LEU":
                    apolar_ctrl_diffs.append(float(fmean((b_by_an["CB"], b_by_an["CG"])) - fmean((b_by_an["CD1"], b_by_an["CD2"]))))
                elif eff_aa == "ILE":
                    apolar_ctrl_diffs.append(float(fmean((b_by_an["CB"], b_by_an["CG1"], b_by_an["CG2"])) - b_by_an["CD1"]))
                elif eff_aa == "MET":
                    apolar_ctrl_diffs.append(float(fmean((b_by_an["CB"], b_by_an["CG"])) - fmean((b_by_an["SD"], b_by_an["CE"]))))

        r_sig_e2, p_sig_e2 = sa7.safe_spearman(v_sig_e2, bur_v)
        pr_sig_e2 = sa7.partial_spearman(np.asarray(v_sig_e2), np.asarray(bur_v), np.asarray(dep_v))
        r_dg_e2, p_dg_e2 = sa7.safe_spearman(v_dg_e2, bur_v)
        pr_dg_e2 = sa7.partial_spearman(np.asarray(v_dg_e2), np.asarray(bur_v), np.asarray(dep_v))

        r_sig_mt, _ = sa7.safe_spearman(v_sig_mt, bur_v)
        r_dg_mt, _ = sa7.safe_spearman(v_dg_mt, bur_v)
        r_sig_a7, _ = sa7.safe_spearman(v_sig_a7, bur_v)
        r_dg_a7, _ = sa7.safe_spearman(v_dg_a7, bur_v)
        r_sig_frz, _ = sa7.safe_spearman(v_sig_frz, bur_v)
        r_dg_frz, _ = sa7.safe_spearman(v_dg_frz, bur_v)

        sig_unres_null, sig_ds_null = _run_perm_nulls(base_sig_e2, float(r_sig_e2), atype_v, bur_v)
        dg_unres_null, dg_ds_null = _run_perm_nulls(base_dg_e2, float(r_dg_e2), atype_v, bur_v)

        per_atom_out[gmode] = {
            "n_sidechain_heavy_atoms": len(bur_v),
            "n_unique_atom_types": len(all_atom_types),
            "MaxStress_E2_dG_rho": r_dg_e2, "MaxStress_E2_dG_p": p_dg_e2, "MaxStress_E2_dG_partial_depth": pr_dg_e2,
            "MaxStress_E2_sigma_rho": r_sig_e2, "MaxStress_E2_sigma_p": p_sig_e2, "MaxStress_E2_sigma_partial_depth": pr_sig_e2,
            "MaxStress_tess_dG_rho": r_dg_mt, "MaxStress_tess_sigma_rho": r_sig_mt,
            "A7_tess_dG_rho": r_dg_a7, "A7_tess_sigma_rho": r_sig_a7,
            "frozen_MaxStress_E2_dG_rho": r_dg_frz, "frozen_MaxStress_E2_sigma_rho": r_sig_frz,
            "dG_unrestricted_null": dg_unres_null,
            "dG_depth_stratified_null": dg_ds_null,
            "sigma_unrestricted_null": sig_unres_null,
            "sigma_depth_stratified_null": sig_ds_null,
            "within_residue_diagnostics": {
                "sign_partitioned_MaxStress_E2": _summarize_paired_with_ctrl_mw(within_diffs, apolar_ctrl_diffs, within_by_pdb),
                "fixed_chemistry_lys_stem_vs_nz": _summarize_paired_with_ctrl_mw(lys_diffs, apolar_ctrl_diffs, lys_by_pdb),
                "fixed_chemistry_arg_stem_vs_guan": _summarize_paired_with_ctrl_mw(arg_diffs, apolar_ctrl_diffs, arg_by_pdb),
                "fixed_chemistry_tyr_ring_vs_oh": _summarize_paired_with_ctrl_mw(tyr_diffs, apolar_ctrl_diffs, tyr_by_pdb),
                "fixed_chemistry_trp_ring_vs_ne1": _summarize_paired_with_ctrl_mw(trp_diffs, apolar_ctrl_diffs, trp_by_pdb),
                "fixed_chemistry_thr_cg2_vs_og1": _summarize_paired_with_ctrl_mw(thr_diffs, apolar_ctrl_diffs, thr_by_pdb),
                "all_apolar_depth_control_leu_ile_met": _summarize_paired_with_ctrl_mw(apolar_ctrl_diffs, apolar_ctrl_diffs),
            },
        }

    # 3. Protein-blocked Real-Protein Living CliffordCLR Internal H-Bond & Salt-Bridge Validation (deposited, G4c)
    bur_liv = []; exp_liv = []; bur_frz = []; exp_frz = []; bur_ap = []; exp_ap = []
    bur_liv_pdb: Dict[str, List[float]] = {pid: [] for pid in pids}
    exp_liv_pdb: Dict[str, List[float]] = {pid: [] for pid in pids}
    bur_frz_pdb: Dict[str, List[float]] = {pid: [] for pid in pids}
    bur_ap_pdb: Dict[str, List[float]] = {pid: [] for pid in pids}
    exp_ap_pdb: Dict[str, List[float]] = {pid: [] for pid in pids}

    pure_bur_comp = []; pure_bur_same = []
    pure_bur_diff_by_pdb: Dict[str, List[float]] = {pid: [] for pid in pids}
    pure_don_comp = []; pure_don_same = []; pure_don_by_pdb: Dict[str, List[float]] = {pid: [] for pid in pids}
    pure_acc_comp = []; pure_acc_same = []; pure_acc_by_pdb: Dict[str, List[float]] = {pid: [] for pid in pids}
    ion_bur_liv = []; ion_exp_liv = []

    pool_totals = {"n_pure_donors": 0, "n_pure_acceptors": 0, "n_amphiprotic": 0, "n_carbons": 0}
    for pid in pids:
        pc_p = pdb_results[pid]["partner_pool_counts"]
        for k in pool_totals:
            pool_totals[k] += int(pc_p[k])
        for r in pdb_results[pid]["residues"]:
            eff_aa = "CSS" if (r["aa"] == "CYS" and r["is_css_crystal"]) else r["aa"]
            for at in r["atoms_crystal"]:
                an = at["name"]
                is_d, is_a = polar_atom_roles(eff_aa, an)
                if not (is_d or is_a) or float(sig_e2[eff_aa][an]) >= 0.0:
                    continue
                bval = float(at["burial"])
                il = float(at["I_living"]); ifr = float(at["I_frozen"]); iap = float(at["I_apolar_ctrl"])
                ipc = float(at["I_pure_comp"]); ips = float(at["I_pure_same_pol"])
                is_bur = (bval >= 0.5)
                if is_bur:
                    bur_liv.append(il); bur_frz.append(ifr); bur_ap.append(iap)
                    bur_liv_pdb[pid].append(il); bur_frz_pdb[pid].append(ifr); bur_ap_pdb[pid].append(iap)
                else:
                    exp_liv.append(il); exp_frz.append(ifr); exp_ap.append(iap)
                    exp_liv_pdb[pid].append(il); exp_ap_pdb[pid].append(iap)
                if (eff_aa, an) in IONIC_SC_ATOMS:
                    (ion_bur_liv if is_bur else ion_exp_liv).append(il)
                if is_bur and (is_d != is_a):  # unambiguous pure donor or pure acceptor against pure-only partners!
                    pure_bur_comp.append(ipc); pure_bur_same.append(ips)
                    pure_bur_diff_by_pdb[pid].append(ipc - ips)
                    if is_d:
                        pure_don_comp.append(ipc); pure_don_same.append(ips)
                        pure_don_by_pdb[pid].append(ipc - ips)
                    else:
                        pure_acc_comp.append(ipc); pure_acc_same.append(ips)
                        pure_acc_by_pdb[pid].append(ipc - ips)

    bur_vs_exp_p_desc = float(mannwhitneyu(bur_liv, exp_liv, alternative="greater").pvalue) if (bur_liv and exp_liv) else 1.0
    bur_gt_exp_pdb_diffs = [float(fmean(bur_liv_pdb[p]) - fmean(exp_liv_pdb[p])) for p in pids if bur_liv_pdb[p] and exp_liv_pdb[p]]
    ap_bur_gt_exp_pdb_diffs = [float(fmean(bur_ap_pdb[p]) - fmean(exp_ap_pdb[p])) for p in pids if bur_ap_pdb[p] and exp_ap_pdb[p]]
    liv_gt_frz_pdb_diffs = [float(fmean(bur_liv_pdb[p]) - fmean(bur_frz_pdb[p])) for p in pids if bur_liv_pdb[p]]

    def _pure_split_summary(comp_v: List[float], same_v: List[float], by_pdb_d: Dict[str, List[float]]) -> Dict[str, Any]:
        diffs = [a - b for a, b in zip(comp_v, same_v)]
        np_p = sum(1 for v in diffs if v > 1e-12)
        np_n = sum(1 for v in diffs if v < -1e-12)
        np_nt = np_p + np_n
        pdb_means = [float(fmean(by_pdb_d[p])) for p in pids if by_pdb_d[p]]
        return {
            "n_atoms": len(diffs),
            "mean_I_pure_comp": float(fmean(comp_v)) if comp_v else 0.0,
            "mean_I_pure_same_pol": float(fmean(same_v)) if same_v else 0.0,
            "mean_diff_comp_minus_same": float(fmean(diffs)) if diffs else 0.0,
            "pooled_n_pos": int(np_p), "pooled_n_neg": int(np_n), "pooled_n_non_tied": int(np_nt),
            "descriptive_pooled_sign_test_p_one_sided": float(binomtest(np_p, np_nt, 0.5, alternative="greater").pvalue) if np_nt > 0 else 1.0,
            "n_pdbs_with_data": len(pdb_means),
            "n_pdbs_positive_mean": int(sum(1 for v in pdb_means if v > 0.0)),
            "per_pdb_mean_diffs": {p: (float(fmean(by_pdb_d[p])) if by_pdb_d[p] else None) for p in pids},
            "protein_signflip_p_one_sided": _exact_signflip_p_greater(pdb_means),
        }

    polar_comp_validation = {
        "n_polar_buried": len(bur_liv),
        "n_polar_exposed": len(exp_liv),
        "partner_pool_totals": pool_totals,
        "mean_I_living_buried": float(fmean(bur_liv)) if bur_liv else 0.0,
        "mean_I_living_exposed": float(fmean(exp_liv)) if exp_liv else 0.0,
        "mean_I_frozen_buried": float(fmean(bur_frz)) if bur_frz else 0.0,
        "mean_I_frozen_exposed": float(fmean(exp_frz)) if exp_frz else 0.0,
        "mean_I_apolar_buried": float(fmean(bur_ap)) if bur_ap else 0.0,
        "mean_I_apolar_exposed": float(fmean(exp_ap)) if exp_ap else 0.0,
        "frac_buried_polar_satisfied_living": float(fmean(1.0 if v > 0.0 else 0.0 for v in bur_liv)) if bur_liv else 0.0,
        "frac_exposed_polar_satisfied_living": float(fmean(1.0 if v > 0.0 else 0.0 for v in exp_liv)) if exp_liv else 0.0,
        "n_pdbs_bur_gt_exp": int(sum(1 for v in bur_gt_exp_pdb_diffs if v > 0.0)),
        "protein_signflip_p_bur_gt_exp": _exact_signflip_p_greater(bur_gt_exp_pdb_diffs),
        "n_pdbs_apolar_bur_gt_exp": int(sum(1 for v in ap_bur_gt_exp_pdb_diffs if v > 0.0)),
        "n_pdbs_liv_gt_frz": int(sum(1 for v in liv_gt_frz_pdb_diffs if v > 0.0)),
        "descriptive_pooled_buried_gt_exposed_mw_p": bur_vs_exp_p_desc,
        "pure_buried_comp_vs_same_pol": _pure_split_summary(pure_bur_comp, pure_bur_same, pure_bur_diff_by_pdb),
        "pure_buried_donors_only": _pure_split_summary(pure_don_comp, pure_don_same, pure_don_by_pdb),
        "pure_buried_acceptors_only": _pure_split_summary(pure_acc_comp, pure_acc_same, pure_acc_by_pdb),
        "ionic_buried_vs_exposed": {
            "n_buried": len(ion_bur_liv), "n_exposed": len(ion_exp_liv),
            "mean_I_living_buried": float(fmean(ion_bur_liv)) if ion_bur_liv else 0.0,
            "mean_I_living_exposed": float(fmean(ion_exp_liv)) if ion_exp_liv else 0.0,
            "frac_buried_satisfied": float(fmean(1.0 if v > 0.0 else 0.0 for v in ion_bur_liv)) if ion_bur_liv else 0.0,
        },
    }

    return {
        "panel_name": panel_name,
        "pdb_ids": list(pids),
        "n_pooled_non_gly": len(b_cry_all),
        "n_disulfide_pairs_crystal": sum(len(pdb_results[p]["disulfide_pairs_crystal"]) for p in pids),
        "n_disulfide_pairs_rebuilt": sum(len(pdb_results[p]["disulfide_pairs_rebuilt"]) for p in pids),
        "burial_fidelity": burial_fidelity,
        "residue_level": geom_modes_out,
        "per_atom_level": per_atom_out,
        "polar_compensation_validation": polar_comp_validation,
        "by_pdb": {pid: pdb_results[pid] for pid in pids},
    }


def compute_block3_stageA8(
    b1_a: Dict[str, Any], b4_a: Dict[str, Any],
    b1_a3: Dict[str, Any], b2_a3: Dict[str, Any],
    b2_a6: Dict[str, Any], b3_a6: Dict[str, Any], b3_a7: Dict[str, Any],
    b2_a8: Dict[str, Any],
    max_workers: int = 8,
) -> Dict[str, Any]:
    atom_arm = b1_a["arms"]["living"]
    el_by_sym = {v["symbol"]: v for v in atom_arm["elements"].values()}
    r_w = float(b1_a3["by_arm"]["living"]["R_w_vdW_ang"])
    cw = b1_a3["living_water_clr_CP"]
    r_bulk, c_bulk, k_bulk, v_bulk = float(cw["r_bulk"]), float(cw["c_bulk"]), float(cw["K_bulk"]), float(cw["V_bulk"])

    sc_rad_liv = np.array([
        ((3.0 * float(b4_a["species"][aa]["sasa_living"]["vdw_volume_A3"])) / (4.0 * math.pi)) ** (1.0 / 3.0)
        for aa in AA_ORDER_20
    ], dtype=np.float64)

    # -------------------------------------------------------------------------
    # Block 3A: Phase 5 Causal 2x2 Testing H1 (burial-only) & H2 (burial+polar_sc)
    # -------------------------------------------------------------------------
    inputs = json.loads(gzip.open(HYD_DOC / "inputs.json.gz", "rt", encoding="utf-8").read())
    labels = json.loads(gzip.open(HYD_DOC / "labels.json.gz", "rt", encoding="utf-8").read())
    graded = json.loads(gzip.open(HYD_DOC / "graded.json.gz", "rt", encoding="utf-8").read())
    ntraj = json.loads(gzip.open(HYD_DOC / "native_trajectories.json.gz", "rt", encoding="utf-8").read())

    seq_by_pid: Dict[str, List[int]] = {}
    for it, lab in zip(inputs["items"], labels["cases"]):
        seq_by_pid.setdefault(str(lab["target"]).lower(), list(it["sequence"]))

    nat_data: Dict[str, Dict[str, Any]] = {}
    for pid in ("1vii", "1crn", "1pgb"):
        aa_c = np.asarray(seq_by_pid[pid], dtype=np.int32)
        seq_n = [AA_ORDER_20[int(c)] for c in aa_c]
        bb = np.asarray(ntraj[pid]["neutral"]["bb"], dtype=np.float64)
        rots, sc_n, fold_a, self_a = sa7._pack_and_measure_conformation(seq_n, aa_c, bb, atom_arm, el_by_sym, r_w)
        css_p = sa7.detect_disulfides_backbone(seq_n, bb)
        css_s = {idx for i, j, _ in css_p for idx in (i, j)}
        sats = compute_polar_satisfaction_profiles(seq_n, bb, sc_n, css_s, el_by_sym, r_w, r_bulk, c_bulk, k_bulk, v_bulk)
        nat_data[pid] = {
            "seq": seq_n, "folded_a": fold_a, "self_a": self_a, "css_set": css_s, "sats": sats,
            "score_common": float(ntraj[pid]["neutral"]["score_common"]),
            "burial": float(ntraj[pid]["initial"]["terms"]["burial"]),
            "polar_fwd_sc": float(ntraj[pid]["neutral"]["polar_fwd_sc"]),
        }

    dec_data: List[Dict[str, Any]] = []
    for i, item in enumerate(inputs["items"]):
        aa_c = np.asarray(item["sequence"], dtype=np.int32)
        seq_n = [AA_ORDER_20[int(c)] for c in aa_c]
        bb = np.asarray(item["bb"], dtype=np.float64)
        rots, sc_n, fold_a, self_a = sa7._pack_and_measure_conformation(seq_n, aa_c, bb, atom_arm, el_by_sym, r_w)
        css_p = sa7.detect_disulfides_backbone(seq_n, bb)
        css_s = {idx for ii, jj, _ in css_p for idx in (ii, jj)}
        sats = compute_polar_satisfaction_profiles(seq_n, bb, sc_n, css_s, el_by_sym, r_w, r_bulk, c_bulk, k_bulk, v_bulk)
        neu = graded["cases"][i]["neutral"]
        dec_data.append({
            "target": str(labels["cases"][i]["target"]).lower(),
            "seq": seq_n, "folded_a": fold_a, "self_a": self_a, "css_set": css_s, "sats": sats,
            "score_common": float(neu["score_common"]),
            "burial": float(neu["burial"]),
            "polar_fwd_sc": float(neu["polar_fwd_sc"]),
        })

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
        rots0, _, f0, _ = sa7._pack_and_measure_conformation(seq_n, aa_c, bb0, atom_arm, el_by_sym, r_w)
        _, _, fo, _ = sa7._pack_and_measure_conformation(seq_n, aa_c, bbo, atom_arm, el_by_sym, r_w, fixed_rotamers=rots0)
        _, _, fc, _ = sa7._pack_and_measure_conformation(seq_n, aa_c, bbc, atom_arm, el_by_sym, r_w, fixed_rotamers=rots0)
        css_p0 = sa7.detect_disulfides_backbone(seq_n, bb0)
        br_data.append({
            "pid": pid, "grp": str(row["grp"]), "idx": idx, "seq": seq_n,
            "css_set": {k for ii, jj, _ in css_p0 for k in (ii, jj)},
            "f0": f0, "fo": fo, "fc": fc,
            "wo_base": float(row["wo_base"]), "wc_base": float(row["wc_base"]),
            "d_bur_o": float(row["d_bur_o"]), "d_bur_c": float(row["d_bur_c"]),
        })

    pairs = graded["pairs"]

    def _score_arm(
        nat_e: Dict[str, float], dec_e: List[float],
        br_do: Optional[List[float]], br_dc: Optional[List[float]],
        sub_bur: bool, sub_polar_sc: bool,
    ) -> Dict[str, Any]:
        sb = 1.0 if sub_bur else 0.0
        sp = 1.0 if sub_polar_sc else 0.0
        wins_tot = 0; wins_ext = 0; wins_cmp = 0
        wins_by_t = {"1crn": 0, "1pgb": 0, "1vii": 0}
        gaps = []
        for pkey, plist in pairs.items():
            tgt, fam = pkey.split("_")[0], pkey.split("_")[1]
            for ni, fi in plist:
                en = dec_data[ni]["score_common"] - sb * dec_data[ni]["burial"] - sp * dec_data[ni]["polar_fwd_sc"] + dec_e[ni]
                ef = dec_data[fi]["score_common"] - sb * dec_data[fi]["burial"] - sp * dec_data[fi]["polar_fwd_sc"] + dec_e[fi]
                g = ef - en
                gaps.append(g)
                if g > 0.0:
                    wins_tot += 1; wins_by_t[tgt] += 1
                    if fam == "extended": wins_ext += 1
                    else: wins_cmp += 1
        dbn = {"1crn": 0, "1pgb": 0, "1vii": 0}
        for i, d in enumerate(dec_data):
            tgt = d["target"]
            ed = d["score_common"] - sb * d["burial"] - sp * d["polar_fwd_sc"] + dec_e[i]
            en = nat_data[tgt]["score_common"] - sb * nat_data[tgt]["burial"] - sp * nat_data[tgt]["polar_fwd_sc"] + nat_e[tgt]
            if ed < en:
                dbn[tgt] += 1
        br_out = None
        if br_do is not None and br_dc is not None and not sub_polar_sc:
            br_grp: Dict[str, List[Tuple[float, float, float]]] = {"native": [], "extended": [], "compact": []}
            nat_br = {}
            for r_i, b in enumerate(br_data):
                wo = b["wo_base"] - sb * b["d_bur_o"] + br_do[r_i]
                wc = b["wc_base"] - sb * b["d_bur_c"] + br_dc[r_i]
                pr = wo - wc
                br_grp[b["grp"]].append((wo, wc, pr))
                if b["grp"] == "native":
                    nat_br[b["pid"]] = {"W_open": wo, "W_close": wc, "P_R": pr}
            br_out = {}
            for gname in ("native", "extended", "compact"):
                arr = br_grp[gname]
                entry = {
                    "n": len(arr), "mean_W_open": float(fmean(x[0] for x in arr)),
                    "mean_W_close": float(fmean(x[1] for x in arr)), "mean_P_R": float(fmean(x[2] for x in arr)),
                    "inward_wins": int(sum(1 for x in arr if x[2] > 0.0)),
                }
                if gname == "native": entry["by_target"] = nat_br
                br_out[gname] = entry
        return {
            "subtract_burial": sub_bur, "subtract_polar_sc": sub_polar_sc,
            "static_recognition": {
                "n_pairs": len(gaps), "wins_total": int(wins_tot), "accuracy": float(wins_tot / len(gaps)),
                "wins_extended": int(wins_ext), "wins_compact": int(wins_cmp),
                "wins_by_target": wins_by_t, "mean_gap": float(fmean(gaps)), "decoys_below_native": dbn,
            },
            "breathing_tug_of_war": br_out,
        }

    def _run_h1_arm(sig_tab, use_css=True, apolar_only=True, scale_factor=1.0, sub_polar=False):
        nat_e = {pid: sa7._eval_conformation_energy(d["seq"], d["folded_a"], d["css_set"] if use_css else set(), sig_tab, apolar_only, scale_factor)
                 for pid, d in nat_data.items()}
        dec_e = [sa7._eval_conformation_energy(d["seq"], d["folded_a"], d["css_set"] if use_css else set(), sig_tab, apolar_only, scale_factor)
                 for d in dec_data]
        if sub_polar:
            return _score_arm(nat_e, dec_e, None, None, True, True)
        br_do = []; br_dc = []
        for b in br_data:
            cs = b["css_set"] if use_css else set()
            e0 = sa7._eval_conformation_energy(b["seq"], b["f0"], cs, sig_tab, apolar_only, scale_factor)
            eo = sa7._eval_conformation_energy(b["seq"], b["fo"], cs, sig_tab, apolar_only, scale_factor)
            ec = sa7._eval_conformation_energy(b["seq"], b["fc"], cs, sig_tab, apolar_only, scale_factor)
            br_do.append(eo - e0); br_dc.append(ec - e0)
        return _score_arm(nat_e, dec_e, br_do, br_dc, True, False)

    def _run_h2_arm(sig_tab, sat_key: Optional[str], use_css=True, scale_factor=1.0):
        nat_e = {pid: _eval_fold_delta_compensated(d["seq"], d["folded_a"], d["self_a"], d["css_set"] if use_css else set(),
                                                   sig_tab, d["sats"][sat_key] if sat_key else None, scale_factor)
                 for pid, d in nat_data.items()}
        dec_e = [_eval_fold_delta_compensated(d["seq"], d["folded_a"], d["self_a"], d["css_set"] if use_css else set(),
                                              sig_tab, d["sats"][sat_key] if sat_key else None, scale_factor)
                 for d in dec_data]
        return _score_arm(nat_e, dec_e, None, None, True, True)

    sig_liv_e2 = b2_a8["modes"]["living"]["MaxStress_E2"]["sigma_atom"]
    sig_liv_mt = b2_a8["modes"]["living"]["MaxStress_tess"]["sigma_atom"]
    sig_liv_a7 = b2_a8["modes"]["living"]["A7_tess"]["sigma_atom"]
    sig_frz_e2 = b2_a8["modes"]["frozen"]["MaxStress_E2"]["sigma_atom"]

    gamma_eff_a3 = float(b3_a7["gamma_eff_A3_kcal_per_A2"])
    gamma_alk_a8 = float(b2_a8["gamma_alkane_living_kcal_per_A2"])
    scale_g3 = gamma_eff_a3 / gamma_alk_a8

    p5_arms: Dict[str, Any] = {}
    p5_arms["baseline"] = _score_arm({p: 0.0 for p in nat_data}, [0.0] * len(dec_data), [0.0] * len(br_data), [0.0] * len(br_data), False, False)
    # Factor 1 (H1 — burial-only)
    p5_arms["stageA7_per_atom_tess_anchor"] = _run_h1_arm(sig_liv_a7, True, True, 1.0)
    p5_arms["H1_burial_only_A8_maxwell_tess_living"] = _run_h1_arm(sig_liv_mt, True, True, 1.0)
    p5_arms["H1_burial_only_A8_maxwell_e2_living"] = _run_h1_arm(sig_liv_e2, True, True, 1.0)
    p5_arms["H1_burial_only_A8_maxwell_e2_no_css"] = _run_h1_arm(sig_liv_e2, False, True, 1.0)
    p5_arms["H1_burial_only_A8_maxwell_e2_frozen_clr"] = _run_h1_arm(sig_frz_e2, True, True, 1.0)
    p5_arms["H1_burial_only_A8_maxwell_e2_living_at_gamma_eff_A3"] = _run_h1_arm(sig_liv_e2, True, True, scale_g3)
    # Factor 2 (H2 — unified burial + polar_fwd_sc replacement!)
    p5_arms["H2_both_uncompensated_A7_tess_anchor"] = _run_h1_arm(sig_liv_a7, True, False, 1.0, sub_polar=True)
    p5_arms["H2_both_uncompensated_A8_foldDelta"] = _run_h2_arm(sig_liv_e2, None, True, 1.0)
    p5_arms["H2_both_compensated_A8_living_clr"] = _run_h2_arm(sig_liv_e2, "living", True, 1.0)
    p5_arms["H2_both_compensated_A8_living_clr_at_gamma_eff_A3"] = _run_h2_arm(sig_liv_e2, "living", True, scale_g3)
    p5_arms["H2_both_compensated_A8_frozen_clr"] = _run_h2_arm(sig_liv_e2, "frozen", True, 1.0)
    p5_arms["H2_both_same_polarity_ctrl_living"] = _run_h2_arm(sig_liv_e2, "same_pol", True, 1.0)
    p5_arms["H2_both_apolar_crowd_ctrl_living"] = _run_h2_arm(sig_liv_e2, "apolar_ctrl", True, 1.0)

    # Verify exact Stage A.7 Phase 5 anchors SEPARATELY for G3a (H1) and G3b (H2)!
    a7_p5_h1_err = abs(
        p5_arms["stageA7_per_atom_tess_anchor"]["static_recognition"]["mean_gap"]
        - b3_a7["phase5_arms"]["replace_allatom_A7_living"]["static_recognition"]["mean_gap"]
    )
    a7_p5_h2_err = abs(
        p5_arms["H2_both_uncompensated_A7_tess_anchor"]["static_recognition"]["mean_gap"]
        - b3_a7["phase5_arms"]["replace_burial_and_polar_sc_signed_living_diag"]["static_recognition"]["mean_gap"]
    )

    # Diagnostic summary across Phase 5 conformations: mean I per H2 arm & uncompensated negative-sigma carbon penalty share
    h2_mean_I: Dict[str, List[float]] = {k: [] for k in ("living", "frozen", "same_pol", "apolar_ctrl")}
    neg_pen_total = 0.0
    neg_pen_uncomp_carbon = 0.0
    for conf in list(nat_data.values()) + dec_data:
        for i, aa in enumerate(conf["seq"]):
            if aa == "GLY":
                continue
            eff = "CSS" if (aa == "CYS" and i in conf["css_set"]) else aa
            for k_at, (an, af, aself) in enumerate(zip(SC_ATOM_NAMES[aa], conf["folded_a"][i], conf["self_a"][i])):
                sig = float(sig_liv_e2[eff][an])
                if sig < 0.0:
                    ab = max(0.0, float(aself) - float(af))
                    pen = (-sig) * ab
                    neg_pen_total += pen
                    is_d, is_a = polar_atom_roles(eff, an)
                    if is_d or is_a:
                        for sk in h2_mean_I:
                            h2_mean_I[sk].append(float(conf["sats"][sk][i][k_at]))
                    else:
                        neg_pen_uncomp_carbon += pen
    p5_h2_diag = {
        "mean_I_polar_by_arm": {sk: (float(fmean(vs)) if vs else 0.0) for sk, vs in h2_mean_I.items()},
        "neg_sigma_uncompensated_carbon_penalty_fraction": float(neg_pen_uncomp_carbon / neg_pen_total) if neg_pen_total > 1e-12 else 0.0,
    }

    # 200-seed 89-atom-type shuffles (`SHUFFLE_SEEDS_A8`) for H1 physical, H1 rescaled, and H2 primary
    all_atypes = [(aa, an) for aa in sorted(sig_liv_e2.keys()) if aa != "GLY" for an in SC_ATOM_NAMES[aa]]
    base_sig_vals = [float(sig_liv_e2[aa][an]) for aa, an in all_atypes]

    def _run_p5_shuffle(mode_tag: str, scale_f: float, obs_wins: int) -> Dict[str, Any]:
        wins_l = []; gaps_l = []; n_ge = 0
        for sd in SHUFFLE_SEEDS_A8:
            rng = np.random.default_rng(sd)
            pv = rng.permutation(base_sig_vals)
            ptab: Dict[str, Dict[str, float]] = {"GLY": {}}
            for (aa, an), v in zip(all_atypes, pv):
                ptab.setdefault(aa, {})[an] = float(v)
            if mode_tag == "H1":
                res = _run_h1_arm(ptab, True, True, scale_f)
            else:
                res = _run_h2_arm(ptab, "living", True, scale_f)
            w = int(res["static_recognition"]["wins_total"])
            wins_l.append(w); gaps_l.append(float(res["static_recognition"]["mean_gap"]))
            if w >= obs_wins:
                n_ge += 1
        return {
            "n_perms": len(SHUFFLE_SEEDS_A8),
            "obs_wins": int(obs_wins),
            "mean_wins": float(fmean(wins_l)),
            "max_wins": int(max(wins_l)),
            "mean_gap": float(fmean(gaps_l)),
            "n_ge_obs": int(n_ge),
            "empirical_perm_p_one_sided": float((n_ge + 1) / (len(SHUFFLE_SEEDS_A8) + 1)),
            "beats_mean_integer": bool(obs_wins > float(fmean(wins_l))),
        }

    p5_arms["shuffled_null_H1_living"] = _run_p5_shuffle("H1", 1.0, p5_arms["H1_burial_only_A8_maxwell_e2_living"]["static_recognition"]["wins_total"])
    p5_arms["shuffled_null_H1_living_at_gamma_eff_A3"] = _run_p5_shuffle("H1", scale_g3, p5_arms["H1_burial_only_A8_maxwell_e2_living_at_gamma_eff_A3"]["static_recognition"]["wins_total"])
    p5_arms["shuffled_null_H2_compensated_living"] = _run_p5_shuffle("H2", 1.0, p5_arms["H2_both_compensated_A8_living_clr"]["static_recognition"]["wins_total"])

    # -------------------------------------------------------------------------
    # Block 3B: All 5 Disjoint Globular PDB Panels (43 PDBs, 3,565 non-GLY)
    # -------------------------------------------------------------------------
    pdb_jobs = []
    for pdir, pids in (
        (PDB_3_DIR, PANEL_3_PIDS),
        (PDB_10_A5_DIR, PANEL_10_A5_PIDS),
        (PDB_10_A6_DIR, PANEL_10_A6_PIDS),
        (PDB_10_A7_DIR, PANEL_10_A7_PIDS),
        (PDB_10_A8_DIR, PANEL_10_A8_PIDS),
    ):
        for pid in pids:
            pdb_jobs.append({
                "pid": pid, "pdb_path": str(pdir / f"pdb_0000{pid}.pdb.gz"),
                "atom_arm": atom_arm, "el_by_sym": el_by_sym, "r_w": r_w,
                "sc_rad_liv": sc_rad_liv.tolist(),
                "r_bulk": r_bulk, "c_bulk": c_bulk, "k_bulk": k_bulk, "v_bulk": v_bulk,
            })

    if max_workers > 1:
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            pdb_results = dict(ex.map(_pdb_worker_stageA8, pdb_jobs))
    else:
        pdb_results = dict(_pdb_worker_stageA8(j) for j in pdb_jobs)

    h_a3_map = {aa: (0.0 if aa == "GLY" else float(b2_a3["arms"]["living"]["species"][aa]["h_A3_norm"])) for aa in AA_ORDER_20}
    h_a6_map = {aa: (0.0 if aa == "GLY" else float(b2_a6["arms"]["living"]["species"][aa]["h_A6_norm"])) for aa in AA_ORDER_20}

    p_3 = _evaluate_panel_stageA8("panel_3pdb", PANEL_3_PIDS, pdb_results, b2_a8, h_a3_map, h_a6_map)
    p_a5 = _evaluate_panel_stageA8("panel_10pdb_a5", PANEL_10_A5_PIDS, pdb_results, b2_a8, h_a3_map, h_a6_map)
    p_a6 = _evaluate_panel_stageA8("panel_10pdb_a6", PANEL_10_A6_PIDS, pdb_results, b2_a8, h_a3_map, h_a6_map)
    p_a7 = _evaluate_panel_stageA8("panel_10pdb_a7", PANEL_10_A7_PIDS, pdb_results, b2_a8, h_a3_map, h_a6_map)
    p_a8 = _evaluate_panel_stageA8("panel_10pdb_blind_a8", PANEL_10_A8_PIDS, pdb_results, b2_a8, h_a3_map, h_a6_map)

    return {
        "schema": "rung31_stageA8_block3_maxwell_polar_transfer_v1_0",
        "gamma_eff_A3_kcal_per_A2": gamma_eff_a3,
        "gamma_A8_alkane_kcal_per_A2": gamma_alk_a8,
        "scale_gamma_eff_A3_over_A8": scale_g3,
        "stageA7_phase5_h1_anchor_err": float(a7_p5_h1_err),
        "stageA7_phase5_h2_anchor_err": float(a7_p5_h2_err),
        "phase5_h2_diagnostics": p5_h2_diag,
        "phase5_arms": p5_arms,
        "panel_3pdb": p_3,
        "panel_10pdb_a5": p_a5,
        "panel_10pdb_a6": p_a6,
        "panel_10pdb_a7": p_a7,
        "panel_10pdb_blind_a8": p_a8,
    }


# =============================================================================
# Pre-Registered Gate Evaluation (`G1–G5`) — Exact 1-to-1 Match with protocol.md
# =============================================================================

def evaluate_gates_stageA8(b1: Dict[str, Any], b2: Dict[str, Any], b3: Dict[str, Any]) -> Dict[str, Any]:
    # G1: Living curved cavity anchor + living CliffordCLR H-bond phase transition
    s_map = {round(row["s"], 4): row for row in b1["s_curve"]}
    ci = b1["compensation_identity_check"]
    g1_checks = {
        "a7_block1_anchor_exact": b1["stageA7_block1_anchor_err"] < 1e-12,
        "hbond_s_crit_exact": abs(b1["s_crit_exact"] - 0.8) < 1e-12,
        "hbond_subcrit_exact_zero": all(s_map[s]["h_living"] == 0.0 for s in (0.0, 0.5, 0.7, 0.75, 0.8)),
        "hbond_bulk_exact_one": abs(s_map[1.0]["h_living"] - 1.0) < 1e-12,
        "hbond_living_gt_frozen_interior": all(s_map[s]["h_living"] > s_map[s]["h_frozen"] for s in (0.82, 0.85, 0.9, 0.95)),
        "hbond_living_ge_frozen_all": all(row["h_living"] >= row["h_frozen"] - 1e-15 for row in b1["s_curve"]),
        "hbond_pair_sweeps_monotone_and_zero_ge_dcrit": all(
            all(sw["samples"][k]["h_living"] >= sw["samples"][k + 1]["h_living"] - 1e-15 for k in range(len(sw["samples"]) - 1))
            and all(smp["h_living"] == 1.0 for smp in sw["samples"] if smp["d_ang"] <= sw["d_lo_ang"] + 1e-12)
            and all(smp["h_living"] == 0.0 for smp in sw["samples"] if smp["d_ang"] >= sw["d_crit_living_ang"] - 1e-12)
            for sw in b1["pair_sweeps"].values()
        ),
        "rk4_s90_converged": b1["rk4_hbond_s90_ordered"]["K_end_err"] < 1e-8 and b1["rk4_hbond_s90_ordered"]["max_step_dF"] <= 1e-12,
        "rk4_s75_collapsed": (
            b1["rk4_hbond_s75_subcritical"]["K_eq_target"] == 0.0
            and b1["rk4_hbond_s75_subcritical"]["k_end"] < 1e-6
            and b1["rk4_hbond_s75_subcritical"]["max_step_dF"] <= 1e-12
        ),
        "compensation_identity_and_union_bounds_exact": (
            0.0 <= ci["I_union"] <= 1.0
            and abs(ci["E_uncomp"] - (-0.50 * 20.0)) < 1e-13
            and abs(ci["E_full"] - (-0.50 * 60.0)) < 1e-13
            and ci["fold_penalty_err"] < 1e-13
        ),
    }
    G1 = all(g1_checks.values())

    # G2: 24-species MaxStress+E2 solute-source attribution
    t_e2 = b2["modes"]["living"]["MaxStress_E2"]
    ac = b2["amphipathic_checks"]
    g2_checks = {
        "a7_molecular_anchor_exact": b2["max_a7_molecular_anchor_err_kcal"] < 1e-11,
        "heavy_group_conservation": t_e2["max_grp_conservation_err_kcal"] < 1e-12,
        "orbit_sigma_conservation": t_e2["max_sigma_conservation_err_kcal"] < 1e-12,
        "orbit_dG_conservation": t_e2["max_dG_conservation_err_kcal"] < 1e-12,
        "nonpos_group_elec_water": b2["max_group_elec_water_MaxStress_E2_kcal"] <= 1e-15,
        "nonpos_group_elec_oil": b2["max_group_elec_oil_MaxStress_E2_kcal"] <= 1e-15,
        "e3_sigma_invariant": b2["max_e3_per_atom_sigma_err"] < 1e-10,
        "e3_dG_invariant": b2["max_e3_per_atom_dG_err"] < 1e-10,
        "amphipathic_5of5": (
            ac["TYR_ring_aw_pos_OH_neg"] and ac["TRP_ring_aw_pos_NE1_neg"]
            and ac["THR_apolar_pos_OG1_neg"] and ac["LYS_stem_pos_NZ_neg"] and ac["ARG_stem_pos_guan_neg"]
        ),
        "css_sg_pos_cys_sg_neg": ac["CSS_SG_pos_CYS_SG_neg"],
        "css_half_gt_cys": t_e2["s_dG"]["CSS"] > t_e2["s_dG"]["CYS"],
        "spillover_eliminated_vs_A7": ac["LYS_ARG_spillover_eliminated_vs_A7"],
    }
    G2 = all(g2_checks.values())

    # G3: Phase 5 Causal 2x2 (G3a for H1, G3b for H2)
    p5 = b3["phase5_arms"]
    base_br = p5["baseline"]["breathing_tug_of_war"]
    h1_liv = p5["H1_burial_only_A8_maxwell_e2_living"]
    h1_res = p5["H1_burial_only_A8_maxwell_e2_living_at_gamma_eff_A3"]
    h1_frz = p5["H1_burial_only_A8_maxwell_e2_frozen_clr"]
    h1_shuf = p5["shuffled_null_H1_living"]
    h1_res_shuf = p5["shuffled_null_H1_living_at_gamma_eff_A3"]
    g3a_checks = {
        "a7_h1_anchor_exact": b3["stageA7_phase5_h1_anchor_err"] < 1e-12 and p5["stageA7_per_atom_tess_anchor"]["static_recognition"]["wins_total"] == 57,
        "h1_wins_ge_58": h1_liv["static_recognition"]["wins_total"] >= 58,
        "h1_zero_below_native": sum(h1_liv["static_recognition"]["decoys_below_native"].values()) == 0,
        "h1_beats_shuffle_mean": h1_shuf["beats_mean_integer"],
        "h1_rescaled_wins_ge_58": h1_res["static_recognition"]["wins_total"] >= 58,
        "h1_rescaled_zero_below_native": sum(h1_res["static_recognition"]["decoys_below_native"].values()) == 0,
        "h1_rescaled_shuffle_p_le_005": h1_res_shuf["empirical_perm_p_one_sided"] <= 0.05,
        "h1_rescaled_breathing_ext_gain": (h1_res["breathing_tug_of_war"]["extended"]["mean_P_R"] - base_br["extended"]["mean_P_R"]) > 0.50,
        "h1_rescaled_breathing_ext_gt_cmp": h1_res["breathing_tug_of_war"]["extended"]["mean_P_R"] > h1_res["breathing_tug_of_war"]["compact"]["mean_P_R"],
        "h1_living_vs_frozen_gap_contrast": abs(h1_liv["static_recognition"]["mean_gap"] - h1_frz["static_recognition"]["mean_gap"]) > 0.10,
    }
    G3a = all(g3a_checks.values())

    h2_a7 = p5["H2_both_uncompensated_A7_tess_anchor"]
    h2_un = p5["H2_both_uncompensated_A8_foldDelta"]
    h2_liv = p5["H2_both_compensated_A8_living_clr"]
    h2_frz = p5["H2_both_compensated_A8_frozen_clr"]
    h2_ap = p5["H2_both_apolar_crowd_ctrl_living"]
    h2_sp = p5["H2_both_same_polarity_ctrl_living"]
    h2_shuf = p5["shuffled_null_H2_compensated_living"]
    w_h2 = h2_liv["static_recognition"]["wins_total"]
    g3b_checks = {
        "a7_h2_uncomp_anchor_exact": (
            b3["stageA7_phase5_h2_anchor_err"] < 1e-12
            and h2_a7["static_recognition"]["wins_total"] == 47
            and h2_a7["static_recognition"]["decoys_below_native"] == {"1crn": 0, "1pgb": 0, "1vii": 1}
        ),
        "h2_beats_a7_uncomp": w_h2 > h2_a7["static_recognition"]["wins_total"],
        "h2_beats_a8_uncomp": w_h2 > h2_un["static_recognition"]["wins_total"],
        "h2_wins_ge_55": w_h2 >= 55,
        "h2_zero_below_native": sum(h2_liv["static_recognition"]["decoys_below_native"].values()) == 0,
        "h2_beats_shuffle": h2_shuf["beats_mean_integer"] and h2_shuf["empirical_perm_p_one_sided"] <= 0.05,
        "h2_beats_apolar_crowd_ctrl": w_h2 > h2_ap["static_recognition"]["wins_total"],
        "h2_beats_same_polarity_ctrl": w_h2 > h2_sp["static_recognition"]["wins_total"],
        "h2_ge_frozen_hbond_ctrl": w_h2 >= h2_frz["static_recognition"]["wins_total"],
    }
    G3b = all(g3b_checks.values())
    G3 = G3a and G3b

    # G4a: Repeat Stage A.7 10-PDB per-atom rescue
    pa7 = b3["panel_10pdb_a7"]["per_atom_level"]["crystal_all_atom"]
    g4a_checks = {
        "a7_dG_rho_ge_040": pa7["MaxStress_E2_dG_rho"] >= 0.40,
        "a7_dG_partial_depth_ge_030": pa7["MaxStress_E2_dG_partial_depth"] >= 0.30,
        "a7_dG_depth_strat_p_le_001": pa7["dG_depth_stratified_null"]["empirical_perm_p_one_sided"] <= 0.01,
        "a7_sigma_rho_ge_035": pa7["MaxStress_E2_sigma_rho"] >= 0.35,
        "a7_sigma_partial_depth_ge_030": pa7["MaxStress_E2_sigma_partial_depth"] >= 0.30,
        "a7_sigma_depth_strat_p_le_001": pa7["sigma_depth_stratified_null"]["empirical_perm_p_one_sided"] <= 0.01,
        "a7_sigma_beats_A7_tess": pa7["MaxStress_E2_sigma_rho"] > pa7["A7_tess_sigma_rho"],
    }
    G4a = all(g4a_checks.values())

    # G4b: Strictly blind Stage A.8 10-PDB residue replication & per-atom blind test
    p8 = b3["panel_10pdb_blind_a8"]
    r8_c = p8["residue_level"]["crystal_all_atom"]
    r8_r = p8["residue_level"]["rebuilt_all_atom"]
    r8_s = p8["residue_level"]["single_sphere"]
    pa8 = p8["per_atom_level"]["crystal_all_atom"]
    g4b_checks = {
        "res_rho_ge_045": r8_c["scales"]["s_A8_signed_css"]["pooled_spearman_rho"] >= 0.45,
        "res_perm_p_le_001": r8_c["shuffled_s_A8_null"]["empirical_perm_p_one_sided"] <= 0.01,
        "res_partial_size_ge_035": r8_c["scales"]["s_A8_signed_css"]["pooled_partial_spearman_ctrl_size"] >= 0.35,
        "res_beats_sphere_cry": r8_c["scales"]["s_A8_signed_css"]["pooled_spearman_rho"] > r8_s["scales"]["s_A8_signed_css"]["pooled_spearman_rho"],
        "res_beats_sphere_reb": r8_r["scales"]["s_A8_signed_css"]["pooled_spearman_rho"] > r8_s["scales"]["s_A8_signed_css"]["pooled_spearman_rho"],
        "res_beats_clipped": r8_c["scales"]["s_A8_signed_css"]["pooled_spearman_rho"] > r8_c["scales"]["h_A8_clipped_living"]["pooled_spearman_rho"],
        "res_beats_vapor_water": r8_c["scales"]["s_A8_signed_css"]["pooled_spearman_rho"] > r8_c["scales"]["h_A3_vapor_water"]["pooled_spearman_rho"],
        "res_fidelity_ge_085_gt_sphere": (
            p8["burial_fidelity"]["rebuilt_vs_crystal_spearman_rho"] >= 0.85
            and p8["burial_fidelity"]["rebuilt_vs_crystal_spearman_rho"] > p8["burial_fidelity"]["sphere_vs_crystal_spearman_rho"]
        ),
        "res_min_pdb_ge_020": r8_c["scales"]["s_A8_signed_css"]["min_pdb_rho"] >= 0.20,
        "atom_dG_rho_ge_040": pa8["MaxStress_E2_dG_rho"] >= 0.40,
        "atom_dG_partial_depth_ge_030": pa8["MaxStress_E2_dG_partial_depth"] >= 0.30,
        "atom_dG_unres_p_le_001": pa8["dG_unrestricted_null"]["empirical_perm_p_one_sided"] <= 0.01,
        "atom_dG_depth_strat_p_le_001": pa8["dG_depth_stratified_null"]["empirical_perm_p_one_sided"] <= 0.01,
        "atom_sigma_rho_ge_035": pa8["MaxStress_E2_sigma_rho"] >= 0.35,
        "atom_sigma_partial_depth_ge_030": pa8["MaxStress_E2_sigma_partial_depth"] >= 0.30,
        "atom_sigma_depth_strat_p_le_001": pa8["sigma_depth_stratified_null"]["empirical_perm_p_one_sided"] <= 0.01,
        "atom_sigma_beats_A7_tess": pa8["MaxStress_E2_sigma_rho"] > pa8["A7_tess_sigma_rho"],
    }
    G4b = all(g4b_checks.values())

    # G4c: Strictly blind Stage A.8 10-PDB protein-blocked real-protein living CliffordCLR H-bond validation
    pc8 = p8["polar_compensation_validation"]
    ps8 = pc8["pure_buried_comp_vs_same_pol"]
    g4c_checks = {
        "buried_gt_exposed_9of10_pdbs": pc8["n_pdbs_bur_gt_exp"] >= 9,
        "buried_gt_exposed_signflip_p_le_001": pc8["protein_signflip_p_bur_gt_exp"] <= 0.01,
        "pure_comp_gt_same_pol_mean": ps8["mean_I_pure_comp"] > ps8["mean_I_pure_same_pol"],
        "pure_comp_gt_same_pol_9of10_pdbs": ps8["n_pdbs_positive_mean"] >= 9,
        "pure_comp_gt_same_pol_signflip_p_le_001": ps8["protein_signflip_p_one_sided"] <= 0.01,
        "buried_living_gt_frozen_10of10_pdbs": pc8["n_pdbs_liv_gt_frz"] == 10 and pc8["mean_I_living_buried"] > pc8["mean_I_frozen_buried"],
    }
    G4c = all(g4c_checks.values())
    G4 = G4a and G4b and G4c

    return {
        "G1": G1, "G2": G2, "G3a": G3a, "G3b": G3b, "G3": G3,
        "G4a": G4a, "G4b": G4b, "G4c": G4c, "G4": G4,
        "checks": {
            "G1": g1_checks, "G2": g2_checks, "G3a": g3a_checks, "G3b": g3b_checks,
            "G4a": g4a_checks, "G4b": g4b_checks, "G4c": g4c_checks,
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Rung 31 Stage A.8 prospective driver.")
    ap.add_argument("--out-dir", type=Path, default=OUT_DOC_DEFAULT)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--allow-dirty", action="store_true", help="Allow scratch run on dirty git tree.")
    args = ap.parse_args()

    # Capture git status BEFORE writing any output files!
    ginfo = git_info()
    if ginfo["dirty"] and not args.allow_dirty:
        raise RuntimeError("Refusing confirmatory Stage A.8 run on dirty git tree; commit first or pass --allow-dirty.")

    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    # Verify all 70 immutable upstream pins
    for rel, exp in sorted(UPSTREAM_PINS.items()):
        got = sha256_file(REPO_ROOT / rel)
        assert got == exp, f"Upstream pin mismatch for {rel}: got {got}, expected {exp}"

    manifest_files = sorted(set(list(UPSTREAM_PINS.keys()) + [
        "docs/audits/maxwell-source-polar-compensated-transfer/protocol.md",
        "docs/audits/maxwell-source-polar-compensated-transfer/axioms.txt",
        "Tools/MaxwellSourcePolarCompensatedTransfer.lean",
        "Tools/maxwell_source_polar_compensated_transfer.py",
        "Tools/check_maxwell_source_polar_compensated_transfer.py",
        "Tools/test_maxwell_source_polar_compensated_transfer.py",
    ]))
    manifest = {rel: sha256_file(REPO_ROOT / rel) for rel in manifest_files}
    bundle_sha = sha256_bytes(encode_json(manifest))

    # Copy locked axioms.txt into external replay output directory so every replay dir is self-contained
    ax_src = OUT_DOC_DEFAULT / "axioms.txt"
    ax_dst = out_dir / "axioms.txt"
    if ax_src.resolve() != ax_dst.resolve():
        shutil.copyfile(ax_src, ax_dst)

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
    b1_a7 = json.loads((STAGEA7_DOC / "block1_living_curved_clr.json").read_text(encoding="utf-8"))
    b2_a7 = json.loads((STAGEA7_DOC / "block2_amphipathic_clr_aa.json").read_text(encoding="utf-8"))
    b3_a7 = json.loads((STAGEA7_DOC / "block3_signed_protein_transfer.json").read_text(encoding="utf-8"))

    print("[stageA8] Block 1: Living CliffordCLR curved cavity anchor & H-bond phase transition...", flush=True)
    b1 = compute_block1_living_clr_and_hbond(b1_a, b2_a, b1_a3, b1_a4, b1_a6, b1_a7)
    d_b1 = write_sealed_json(out_dir, "block1_living_clr_hbond.json", b1)

    print("[stageA8] Block 2: 24-species MaxStress+E2 solute-source attribution...", flush=True)
    b2 = compute_block2_maxwell_source_aa(b1_a, b3_a, b4_a, b1_a3, b1_a4, b2_a5, b2_a6, b2_a7, max_workers=args.workers)
    d_b2 = write_sealed_json(out_dir, "block2_maxwell_source_aa.json", b2)

    print("[stageA8] Block 3: Phase 5 causal 2x2 (H1 & H2) & 5 disjoint PDB panels (43 PDBs)...", flush=True)
    b3 = compute_block3_stageA8(b1_a, b4_a, b1_a3, b2_a3, b2_a6, b3_a6, b3_a7, b2, max_workers=args.workers)
    d_b3 = write_sealed_json(out_dir, "block3_compensated_protein_transfer.json", b3)

    gates = evaluate_gates_stageA8(b1, b2, b3)
    src_obj = {
        "schema": "rung31_stageA8_source_v1_0",
        "git": ginfo,
        "pre_run_bundle_sha256": bundle_sha,
        "manifest": manifest,
        "outputs_sha256": {
            "block1_living_clr_hbond.json": d_b1,
            "block2_maxwell_source_aa.json": d_b2,
            "block3_compensated_protein_transfer.json": d_b3,
        },
    }
    d_src = write_sealed_json(out_dir, "source.json", src_obj)

    summary_obj = {
        "schema": "rung31_stageA8_summary_v1_0",
        "pre_run_bundle_sha256": bundle_sha,
        "source_sha256": d_src,
        "gates": gates,
    }
    write_sealed_json(out_dir, "summary.json", summary_obj)
    print(f"[stageA8] Done in {time.time() - t0:.1f}s: G1={gates['G1']} G2={gates['G2']} G3={gates['G3']} (G3a={gates['G3a']}, G3b={gates['G3b']}) G4={gates['G4']} (G4a={gates['G4a']}, G4b={gates['G4b']}, G4c={gates['G4c']})", flush=True)


if __name__ == "__main__":
    main()

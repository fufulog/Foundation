#!/usr/bin/env python3
"""100% standalone independent verifier for Rung 31 Stage A.7
(Living Curved-Interface CliffordCLR, Signed Per-Atom Amphipathic Transfer
 & Geometric Disulfide Protein Bridge).

ZERO imports from Tools/* or experiments/*. Independently recomputes and verifies
(< 1e-11) every decision-bearing scientific quantity from raw pinned inputs:
  1. All 55 immutable upstream pins, all manifested files on disk, pre_run_bundle_sha256,
     clean Git status (`git.dirty == False` unless `--allow-dirty`), all 5 sealed JSON +
     SHA-256 sidecars, and `axioms.txt` (29 pure Lean 4 axioms, 0 sorryAx).
  2. Block 1: independent Bessel I_1/I_0 equilibrium solver, curved-CLR water surface tension
     (living vs planar vs frozen), exact single-sphere Minkowski R_eff = A/H = R0 + R_w across
     R0 in {1, 2, 4, 6, 10}, RK4 ODE relaxation at R = 4.0 A, and 2-solvent H2O/C6H12 immiscibility.
  3. Block 2: independent exact per-atom Minkowski (A_i, H_i), 2048-ray TT-vdW, watertight SES
     & oil SAS tessellation with topological patch owners, IEF-PCM Q_rf_au reaction-field check
     against Stage A.6 sealed Phi_sol/Phi_vac, hydrogen folding, symmetry-orbit averaging,
     PRO = Ac_Pyr - NMA, CSS half-cystine, E(3) + reflection invariance on E3_SPECIES, RW1988
     living/planar/frozen metrics, IONIC_4, and amphipathic physical signs across all 24 species.
  4. Block 3A: independent covalent all-atom side-chain builder & 2-pass steric-clash packer,
     independent backbone-geometric disulfide detector, exact per-atom SASA across all 3 natives,
     144 decoys, and 75x3 breathing states, ALL 12 Phase 5 arms, Stage A.6 Phase 5 anchor, and
     BOTH 200-seed atom-type permutation nulls (`seeds 3401..3600`).
  5. Block 3B: independent named-heavy PDB parser, crystal & backbone disulfide detectors,
     all-atom crystal/rebuilt & single-sphere burial across ALL 33 PDBs (2,588 non-GLY:
     54 + 698 + 858 + 978), all 9 residue scales x 3 geometry modes, 200-seed residue-type
     permutation nulls, per-atom sigma vs burial Spearman (living, frozen, rigid) + depth-controlled
     partial Spearman + 200-seed unrestricted & depth-stratified 89-atom-type permutation nulls,
     and explicit fixed-chemistry & tie-excluding within-residue secondary diagnostics.
  6. Independent Gate G1, G2, G3, G4a, G4b, G4c, G4 recomputation strictly from checker values.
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
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.spatial import ConvexHull
from scipy.special import erf, i0, i1
from scipy.stats import binomtest, rankdata, spearmanr

REPO_ROOT = Path(__file__).resolve().parent.parent
BOHR_TO_ANG = 0.529177210903
HA_TO_KCAL = 627.5094740631
KCAL_A2_TO_MN_M = 694.77
AA_ORDER_20 = [
    "ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS", "LEU",
    "MET", "ASN", "PRO", "GLN", "ARG", "SER", "THR", "VAL", "TRP", "TYR",
]
AA_TO_CODE = {aa: idx for idx, aa in enumerate(AA_ORDER_20)}
SHUFFLE_SEEDS_A7 = list(range(3401, 3601))
PANEL_3_PIDS = ("1le1", "1l2y", "1fsd")
PANEL_10_A5_PIDS = ("1bta", "1enh", "1mjc", "1r69", "1ris", "1shg", "1tit", "1ubq", "2abd", "2ci2")
PANEL_10_A6_PIDS = ("1acf", "1bdd", "1fex", "1hoe", "1k85", "1lz1", "1pou", "1vcc", "1wit", "2rn2")
PANEL_10_A7_PIDS = ("1aps", "1e2b", "1hka", "1ifb", "1imq", "1k0s", "1kf5", "1nkl", "1uoy", "4pti")
E3_SPECIES = ("ALA", "PHE", "TRP", "ASN", "LYS", "ASP")
DISULFIDE_SG_CUT = 2.50
DISULFIDE_CB_CUT = 4.80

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

SC_ATOM_NAMES: Dict[str, Tuple[str, ...]] = {
    "GLY": (), "ALA": ("CB",), "PRO": ("CB", "CG", "CD"), "SER": ("CB", "OG"),
    "CYS": ("CB", "SG"), "CSS": ("CB", "SG"), "VAL": ("CB", "CG1", "CG2"),
    "THR": ("CB", "OG1", "CG2"), "ILE": ("CB", "CG1", "CG2", "CD1"),
    "LEU": ("CB", "CG", "CD1", "CD2"), "MET": ("CB", "CG", "SD", "CE"),
    "ASP": ("CB", "CG", "OD1", "OD2"), "ASN": ("CB", "CG", "OD1", "ND2"),
    "GLU": ("CB", "CG", "CD", "OE1", "OE2"), "GLN": ("CB", "CG", "CD", "OE1", "NE2"),
    "LYS": ("CB", "CG", "CD", "CE", "NZ"), "ARG": ("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
    "PHE": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "TYR": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"),
    "HIS": ("CB", "CG", "ND1", "CE1", "NE2", "CD2"),
    "TRP": ("CB", "CG", "CD1", "NE1", "CE2", "CD2", "CZ2", "CH2", "CZ3", "CE3"),
}
_TIER_TO_DEPTH = {"B": 1, "G": 2, "D": 3, "E": 4, "Z": 5, "H": 6}

ANALOG_HEAVY_TO_PDB: Dict[str, Tuple[str, ...]] = {
    "ALA": ("CB",),
    "ARG": ("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
    "ASN": ("CB", "CG", "OD1", "ND2"),
    "ASP": ("CB", "CG", "OD1", "OD2"),
    "CSS": ("CB", "SG", "SG", "CB"),
    "CYS": ("CB", "SG"),
    "GLN": ("CB", "CG", "CD", "OE1", "NE2"),
    "GLU": ("CB", "CG", "CD", "OE1", "OE2"),
    "HIS": ("CG", "CD2", "NE2", "CE1", "ND1", "CB"),
    "ILE": ("CG2", "CB", "CG1", "CD1"),
    "LEU": ("CG", "CB", "CD1", "CD2"),
    "LYS": ("CB", "CG", "CD", "CE", "NZ"),
    "MET": ("CE", "SD", "CG", "CB"),
    "PHE": ("CG", "CD1", "CE1", "CZ", "CE2", "CD2", "CB"),
    "SER": ("CB", "OG"),
    "THR": ("CG2", "CB", "OG1"),
    "TRP": ("CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3", "CG", "CD1", "NE1", "CB"),
    "TYR": ("CG", "CD1", "CE1", "CZ", "CE2", "CD2", "CB", "OH"),
    "VAL": ("CG1", "CB", "CG2"),
}

SYMMETRY_ORBITS: Dict[str, Tuple[Tuple[str, ...], ...]] = {
    "ALA": (("CB",),),
    "ARG": (("CB",), ("CG",), ("CD",), ("NE",), ("CZ",), ("NH1", "NH2")),
    "ASN": (("CB",), ("CG",), ("OD1",), ("ND2",)),
    "ASP": (("CB",), ("CG",), ("OD1", "OD2")),
    "CSS": (("CB",), ("SG",)),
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
assert len(UPSTREAM_PINS) == 55


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(p: Path) -> str:
    return sha256_bytes(p.read_bytes())


def close(a: float, b: float, tol: float = 1e-11, label: str = "") -> float:
    err = abs(float(a) - float(b))
    if not math.isfinite(err) or err > tol:
        raise AssertionError(f"Mismatch on {label}: got {a}, expected {b} (err={err:.3e} > {tol:.1e})")
    return err


# =============================================================================
# 1. Independent Curved-Interface CliffordCLR Primitives
# =============================================================================

def clr_V_indep(k: float, c_loc: float, r_bulk: float) -> float:
    return (k * k) / float(r_bulk) - float(c_loc) * math.log(float(i0(k)))


def clr_dK_indep(k: float, c_loc: float, r_bulk: float) -> float:
    rg = float(i1(k) / i0(k)) if k > 1e-12 else 0.5 * k
    return float(c_loc) * rg - 2.0 * k / float(r_bulk)


def solve_clr_eq_indep(c_loc: float, r_bulk: float) -> float:
    if c_loc * r_bulk <= 4.0:
        return 0.0
    lo, hi = 1e-12, 20.0
    while clr_dK_indep(hi, c_loc, r_bulk) > 0.0:
        hi *= 2.0
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if clr_dK_indep(mid, c_loc, r_bulk) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def curved_clr_indep(r_eff: float, r_oo: float, gamma_cp: float, r_bulk: float, c_bulk: float, k_bulk: float, v_bulk: float, mode: str) -> Dict[str, float]:
    if mode == "planar":
        return {"f_block": 0.5, "c_local": 0.75 * c_bulk, "K_wall": 0.0, "V_local": 0.0, "gamma_ratio": 1.0, "gamma_kcal_per_A2": float(gamma_cp)}
    fb = 0.5 * max(0.0, 1.0 - r_oo / (2.0 * float(r_eff)))
    cl = c_bulk * (1.0 - 0.5 * fb)
    kw = solve_clr_eq_indep(cl, r_bulk) if mode == "living" else float(k_bulk)
    vl = clr_V_indep(kw, cl, r_bulk)
    rat = (vl - v_bulk) / (-v_bulk)
    return {"f_block": fb, "c_local": cl, "K_wall": kw, "V_local": vl, "gamma_ratio": rat, "gamma_kcal_per_A2": float(gamma_cp * rat)}


def rk4_clr_indep(k0: float, c_loc: float, lam_w: float, r_bulk: float, dt: float = 0.5, steps: int = 600) -> Dict[str, float]:
    k = float(k0)
    f_prev = lam_w * clr_V_indep(k, c_loc, r_bulk)
    max_df = -1e99
    for _ in range(steps):
        k1 = clr_dK_indep(k, c_loc, r_bulk)
        k2 = clr_dK_indep(max(0.0, k + 0.5 * dt * k1), c_loc, r_bulk)
        k3 = clr_dK_indep(max(0.0, k + 0.5 * dt * k2), c_loc, r_bulk)
        k4 = clr_dK_indep(max(0.0, k + dt * k3), c_loc, r_bulk)
        k = max(0.0, k + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4))
        f_cur = lam_w * clr_V_indep(k, c_loc, r_bulk)
        max_df = max(max_df, f_cur - f_prev)
        f_prev = f_cur
    return {"k_start": float(k0), "k_end": float(k), "f_end": float(f_prev), "max_step_dF": float(max_df)}


# =============================================================================
# 2. Independent Minkowski, Ray-TT, SES/SAS with Owners, IEF-PCM, Solid Angle
# =============================================================================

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


FIB_194 = _fib(194)
GL_192_D, GL_192_W = _gl(16, 12)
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


def exact_euler_indep(C: np.ndarray, R: np.ndarray) -> int:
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


def per_atom_minkowski_indep(xyz: np.ndarray, rad: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    xyz = np.asarray(xyz, float); rad = np.asarray(rad, float); n = len(rad); TWO_PI = 2.0 * math.pi
    A_i = np.zeros(n, float); H_i = np.zeros(n, float)
    for i in range(n):
        Ri = float(rad[i]); ci = xyz[i]; dv = xyz - ci; ds = np.linalg.norm(dv, axis=1)
        cov = False; nbrs = []
        for j in range(n):
            if j == i: continue
            d, Rj = float(ds[j]), float(rad[j])
            if d + Ri <= Rj + 1e-13: cov = True; break
            if d < Ri + Rj - 1e-13 and d + Rj > Ri + 1e-13:
                nbrs.append((dv[j] / d, max(-1.0, min(1.0, (Ri * Ri + d * d - Rj * Rj) / (2.0 * Ri * d))), Rj, d))
        if cov: continue
        if not nbrs:
            A_i[i] = 4.0 * math.pi * Ri * Ri; H_i[i] = 4.0 * math.pi * Ri; continue
        U = np.array([x[0] for x in nbrs]); CA = np.array([x[1] for x in nbrs])
        SA = np.sqrt(np.maximum(0.0, 1.0 - CA * CA)); rn = np.array([x[2] for x in nbrs]); dd = np.array([x[3] for x in nbrs])
        m = len(nbrs)
        bg = -1.0; Np = U[0].copy()
        for qi in range(m):
            gp = float(np.min(np.abs(U @ U[qi] - CA)))
            if gp > bg: bg, Np = gp, U[qi].copy()
        if bg < 0.15:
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
        ux, uy, uz = U @ ex, U @ ey, U @ Np; Dj = CA - uz; a, b_c, rho, iso = ux / Dj, uy / Dj, SA / np.abs(Dj), Dj < 0.0
        om = 0.0; hs = 0.0
        for j in range(m):
            aj, bj, rj, sj = float(a[j]), float(b_c[j]), float(rho[j]), float(SA[j]); blk, fb = [], False
            for k in range(m):
                if k == j: continue
                ak, bk, rk = float(a[k]), float(b_c[k]), float(rho[k]); dist = math.hypot(ak - aj, bk - bj)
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
                    p = math.atan2(bk - bj, ak - aj); lo, hi = p + g, p - g + TWO_PI
                lm, sp = lo % TWO_PI, hi - lo
                if sp >= TWO_PI - 1e-13: fb = True; break
                if sp <= 1e-13: continue
                if lm + sp <= TWO_PI: blk.append((lm, lm + sp))
                else: blk.append((lm, TWO_PI)); blk.append((0.0, lm + sp - TWO_PI))
            if fb: continue
            sgn = 1.0 if iso[j] else -1.0
            beta = math.acos(max(-1.0, min(1.0, (Ri * Ri + float(rn[j]) ** 2 - float(dd[j]) ** 2) / (2.0 * Ri * float(rn[j])))))
            if not blk:
                da, dl = _stereo_arc(aj, bj, rj, sj, 0.0, TWO_PI); om += sgn * da; hs -= 0.25 * beta * Ri * dl; continue
            blk.sort(); mg = [list(blk[0])]
            for lo, hi in blk[1:]:
                if lo <= mg[-1][1] + 1e-13: mg[-1][1] = max(mg[-1][1], hi)
                else: mg.append([lo, hi])
            cur = 0.0
            for lo, hi in mg:
                if lo > cur + 1e-13:
                    da, dl = _stereo_arc(aj, bj, rj, sj, cur, lo); om += sgn * da; hs -= 0.25 * beta * Ri * dl
                cur = max(cur, hi)
            if cur < TWO_PI - 1e-13:
                da, dl = _stereo_arc(aj, bj, rj, sj, cur, TWO_PI); om += sgn * da; hs -= 0.25 * beta * Ri * dl
        om = max(0.0, min(4.0 * math.pi, om))
        A_i[i] = Ri * Ri * om; H_i[i] = Ri * om + hs
    return A_i, H_i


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


def ray_tt_indep(xyz: np.ndarray, radii: np.ndarray, idx: int, b1: float, b2: float) -> Tuple[float, float, float, float]:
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


def build_union_surface_owners_indep(C: np.ndarray, R: np.ndarray, Xq: Optional[np.ndarray] = None):
    C = np.asarray(C, float); R = np.asarray(R, float)
    Xq = C if Xq is None else np.asarray(Xq, float)
    fp, fw, gp, gw = FIB_194, np.full(194, 1.0 / 194.0), GL_192_D, GL_192_W
    n = len(R); Sp, Sn, Sw = [], [], []; owners: List[Tuple[int, ...]] = []
    for i in range(n):
        Ri = float(R[i]); ci = C[i]
        Q, is_col = _single_sphere_frame_indep(ci, Xq) if n == 1 else intrinsic_frame(C, i)
        bd, bw = (gp, gw) if is_col else (fp, fw)
        nrm = bd @ Q.T; cand = ci[None, :] + Ri * nrm; keep = np.ones(len(bd), dtype=bool)
        for j in range(n):
            if j == i: continue
            keep &= np.sum((cand - C[j][None, :]) ** 2, axis=1) > (float(R[j]) ** 2) * (1.0 + 1e-12)
        if np.any(keep):
            k_keep = int(np.sum(keep))
            Sp.append(cand[keep]); Sn.append(nrm[keep]); Sw.append((4.0 * math.pi * Ri * Ri) * bw[keep])
            owners.extend([(i,)] * k_keep)
    return np.vstack(Sp), np.vstack(Sn), np.concatenate(Sw), owners


def build_ses_owners_indep(C: np.ndarray, R: np.ndarray, rp: float, Xq: Optional[np.ndarray] = None):
    C = np.asarray(C, float); R = np.asarray(R, float); n = len(R)
    fp, fw, gp, gw, na_max, nsub_max = FIB_194, np.full(194, 1.0 / 194.0), GL_192_D, GL_192_W, 4, 3
    if n == 1:
        ci = C[0]; Ri = float(R[0]); Xq = C if Xq is None else np.asarray(Xq, float)
        Q, ic = _single_sphere_frame_indep(ci, Xq); bd, bw = (gp, gw) if ic else (fp, fw)
        nrm = bd @ Q.T; W_o = (4.0 * math.pi * Ri * Ri) * bw
        return ci[None, :] + Ri * nrm, nrm, W_o, [(0,)] * len(W_o)
    Rs = R + rp; ds = math.sqrt(4.0 * math.pi / 194.0) * rp; A_tgt = ds * ds; TWO_PI = 2.0 * math.pi
    EPS_TANG, EPS_CLUST = 1e-6, 5e-4
    pts_l, nrm_l, w_l = [], [], []; owners: List[Tuple[int, ...]] = []
    for i in range(n):
        Ri = float(R[i]); Ris = float(Rs[i]); ci = C[i]
        Q, ic = intrinsic_frame(C, i); bd, bw = (gp, gw) if ic else (fp, fw)
        nrm = bd @ Q.T; probe = ci[None, :] + Ris * nrm; keep = np.ones(len(bd), dtype=bool)
        for j in range(n):
            if j == i: continue
            keep &= np.sum((probe - C[j][None, :]) ** 2, axis=1) > (float(Rs[j]) ** 2) * (1.0 + 1e-12)
        if np.any(keep):
            k_keep = int(np.sum(keep))
            pts_l.append(ci[None, :] + Ri * nrm[keep]); nrm_l.append(nrm[keep]); w_l.append((4.0 * math.pi * Ri * Ri) * bw[keep])
            owners.extend([(i,)] * k_keep)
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
        aset_c = set(atoms_c); clique_t = tuple(atoms_c)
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
        if tp_p:
            pts_l.append(np.asarray(tp_p)); nrm_l.append(np.asarray(tp_n)); w_l.append(np.asarray(tp_w))
            owners.extend([clique_t] * len(tp_p))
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
        if tp_p:
            pts_l.append(np.asarray(tp_p)); nrm_l.append(np.asarray(tp_n)); w_l.append(np.asarray(tp_w))
            owners.extend([(i, j)] * len(tp_p))
    return np.vstack(pts_l), np.vstack(nrm_l), np.concatenate(w_l), owners


def build_ief_op_indep(P: np.ndarray, N: np.ndarray, W: np.ndarray, eps: float) -> np.ndarray:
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
    return Q_ang / BOHR_TO_ANG


def exposed_solid_angle_indep(ci: np.ndarray, Ri: float, cn: np.ndarray, rn: np.ndarray) -> float:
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


# =============================================================================
# 3. Independent Covalent All-Atom Builder, Packer, Disulfide & PDB SASA
# =============================================================================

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
    if aa in ("GLU",): return [(c1, c2, c3) for c1 in S for c2 in S for c3 in P2]
    if aa in ("GLN",): return [(c1, c2, c3) for c1 in S for c2 in S for c3 in P1]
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
        r_ar = 1.395; c60, s60 = 0.5, math.sqrt(3.0) * 0.5; CZ = CG + (2.0 * r_ar) * u_ax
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


def tip_coarse_cb_indep(bb: np.ndarray) -> np.ndarray:
    bb = np.asarray(bb, float); n_at, ca, carbon = bb[:, 0], bb[:, 1], bb[:, 2]
    _u = lambda v: v / np.sqrt(np.sum(v * v, axis=-1, keepdims=True))
    u = _u(n_at - ca); v = _u(carbon - ca); z = _u(np.cross(u, v))
    t = _u(v - u * np.sum(v * u, axis=-1, keepdims=True))
    op, of = math.radians(110.5), math.radians(-122.68)
    ray = _u(u * math.cos(op) + (t * math.cos(of) - z * math.sin(of)) * math.sin(op))
    ray[0] = _u(-0.57735026919 * _u(u[0] + v[0]) + 0.81649658093 * z[0])
    return ca + ray * 1.53


def parse_pdb_named_indep(fp: Path):
    chains: Dict[str, Dict[Tuple[int, str, str], Dict[str, Tuple[str, List[float]]]]] = {}
    with gzip.open(fp, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("ENDMDL"): break
            if not line.startswith("ATOM  "): continue
            if line[16].strip() not in ("", "A"): continue
            an = line[12:16].strip()
            el = line[76:78].strip().upper() or "".join(ch for ch in an if ch.isalpha())[:1].upper()
            if el in ("H", "D") or an == "OXT": continue
            rn = line[17:20].strip()
            if rn not in AA_TO_CODE: continue
            ch = line[21].strip() or "A"
            key = (int(line[22:26]), line[26].strip(), rn)
            chains.setdefault(ch, {}).setdefault(key, {}).setdefault(an, (el, [float(line[30:38]), float(line[38:46]), float(line[46:54])]))
    ch0 = sorted(chains.keys(), key=lambda c: (-len(chains[c]), c))[0]
    rm = chains[ch0]; ks = sorted(rm.keys(), key=lambda k: (k[0], k[1]))
    seq_n, aa_c, bb_l, sc_n = [], [], [], []
    for k in ks:
        ad = dict(rm[k]); rn = k[2]
        if not all(a in ad for a in ("N", "CA", "C", "O")): continue
        if rn == "ILE" and "CD1" not in ad and "CD" in ad: ad["CD1"] = ad["CD"]
        seq_n.append(rn); aa_c.append(AA_TO_CODE[rn])
        bb_l.append([ad[a][1] for a in ("N", "CA", "C", "O")])
        sc_n.append([(an, ad[an][0], np.asarray(ad[an][1], float)) for an in SC_ATOM_NAMES[rn]])
    return ch0, seq_n, np.asarray(aa_c, np.int32), np.asarray(bb_l, float), sc_n


def detect_css_crystal_indep(seq_n: Sequence[str], sc_n) -> List[Tuple[int, int, float]]:
    cys = [(i, [pt for an, _, pt in sc_n[i] if an == "SG"][0]) for i, aa in enumerate(seq_n) if aa == "CYS"]
    cand = []
    for a in range(len(cys)):
        ia, pa = cys[a]
        for b in range(a + 1, len(cys)):
            ib, pb = cys[b]
            if abs(ia - ib) < 2: continue
            d = float(np.linalg.norm(pa - pb))
            if d < DISULFIDE_SG_CUT: cand.append((d, min(ia, ib), max(ia, ib)))
    cand.sort(key=lambda x: (x[0], x[1], x[2]))
    used = set(); out = []
    for d, i, j in cand:
        if i not in used and j not in used:
            used.add(i); used.add(j); out.append((i, j, d))
    return out


def detect_css_backbone_indep(seq_n: Sequence[str], bb: np.ndarray) -> List[Tuple[int, int, float]]:
    cys = []
    for i, aa in enumerate(seq_n):
        if aa == "CYS":
            N, CA, C = bb[i, 0], bb[i, 1], bb[i, 2]
            cb = _cb_indep(N, CA, C)
            sgs = [build_sc_indep("CYS", N, CA, C, rp)[1][1] for rp in ROTS_INDEP["CYS"]]
            cys.append((i, cb, sgs))
    cand = []
    for a in range(len(cys)):
        ia, cba, sga = cys[a]
        for b in range(a + 1, len(cys)):
            ib, cbb, sgb = cys[b]
            if abs(ia - ib) < 2 or float(np.linalg.norm(cba - cbb)) >= DISULFIDE_CB_CUT: continue
            dm = min(float(np.linalg.norm(pa - pb)) for pa in sga for pb in sgb)
            if dm < DISULFIDE_SG_CUT: cand.append((dm, min(ia, ib), max(ia, ib)))
    cand.sort(key=lambda x: (x[0], x[1], x[2]))
    used = set(); out = []
    for d, i, j in cand:
        if i not in used and j not in used:
            used.add(i); used.add(j); out.append((i, j, d))
    return out


def per_atom_sasa_indep(seq_n: Sequence[str], bb: np.ndarray, sc_n, rv_map: Dict[str, float]):
    pts, rads, r_idxs = [], [], []
    for i in range(len(seq_n)):
        for bi, sym in enumerate(("N", "C", "C", "O")):
            pts.append(bb[i, bi]); rads.append(rv_map[sym])
        ix = []
        for _, el, pt in sc_n[i]:
            ix.append(len(pts)); pts.append(pt); rads.append(rv_map[el])
        r_idxs.append(ix)
    P = np.asarray(pts, float); R = np.asarray(rads, float); all_i = np.arange(len(R))
    f_out, s_out = [], []
    for i in range(len(seq_n)):
        ix = r_idxs[i]
        if not ix: f_out.append([]); s_out.append([]); continue
        lp = np.vstack([bb[i]] + [pt[None, :] for _, _, pt in sc_n[i]])
        lr = np.array([rv_map["N"], rv_map["C"], rv_map["C"], rv_map["O"]] + [rv_map[el] for _, el, _ in sc_n[i]], float)
        li = np.arange(len(lr))
        fl, sl = [], []
        for kl, gi in enumerate(ix):
            Ri = float(R[gi]); ci = P[gi]
            ds = np.linalg.norm(P - ci[None, :], axis=1)
            nf = np.flatnonzero((ds < (Ri + R)) & (all_i != gi))
            fl.append(float(Ri * Ri * exposed_solid_angle_indep(ci, Ri, P[nf], R[nf])))
            jl = 4 + kl
            dss = np.linalg.norm(lp - ci[None, :], axis=1)
            ns = np.flatnonzero((dss < (Ri + lr)) & (li != jl))
            sl.append(float(Ri * Ri * exposed_solid_angle_indep(ci, Ri, lp[ns], lr[ns])))
        f_out.append(fl); s_out.append(sl)
    return f_out, s_out


def sphere_burial_indep(aa_c: np.ndarray, bb: np.ndarray, atom_arm: Dict[str, Any], sc_rad: np.ndarray) -> Dict[int, Tuple[float, float]]:
    n = len(aa_c); cbs = tip_coarse_cb_indep(bb); r_w = float(atom_arm["elements"]["8"]["R_vdW_ang"])
    r_bb = [float(atom_arm["elements"][z]["R_vdW_ang"]) for z in ("7", "6", "6", "8")]
    Cl, Rl, Kl, RIl = [], [], [], []
    for i in range(n):
        for j in range(4): Cl.append(bb[i, j]); Rl.append(r_bb[j] + r_w); Kl.append(j); RIl.append(i)
        if int(aa_c[i]) != 5: Cl.append(cbs[i]); Rl.append(float(sc_rad[aa_c[i]]) + r_w); Kl.append(4); RIl.append(i)
    C, R, K, RI = np.asarray(Cl), np.asarray(Rl), np.asarray(Kl), np.asarray(RIl)
    dm = np.sqrt(np.sum((C[:, None, :] - C[None, :, :]) ** 2, axis=-1)); m = len(C)
    out = {}
    for a in range(m):
        if K[a] != 4: continue
        ri = int(RI[a]); nb = np.flatnonzero((dm[a] < (R[a] + R)) & (np.arange(m) != a))
        om = exposed_solid_angle_indep(C[a], float(R[a]), C[nb], R[nb])
        out[ri] = (1.0 - om / (4.0 * math.pi), float(sc_rad[aa_c[ri]]))
    return out


def safe_spearman_indep(x: Sequence[float], y: Sequence[float]) -> Tuple[Optional[float], Optional[float]]:
    xa = np.asarray(x, float); ya = np.asarray(y, float)
    if len(xa) < 3 or np.std(xa) < 1e-14 or np.std(ya) < 1e-14: return None, None
    r, p = spearmanr(xa, ya)
    return float(r), float(p)


def partial_spearman_indep(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> Optional[float]:
    if len(x) < 4 or np.std(x) < 1e-14 or np.std(y) < 1e-14: return None
    rx = rankdata(x); ry = rankdata(y); rz = rankdata(z)
    rx -= np.mean(rx); ry -= np.mean(ry); rz -= np.mean(rz)
    d = float(np.dot(rz, rz))
    if d > 1e-14:
        rx = rx - (float(np.dot(rx, rz)) / d) * rz
        ry = ry - (float(np.dot(ry, rz)) / d) * rz
    nx, ny = float(np.linalg.norm(rx)), float(np.linalg.norm(ry))
    return None if (nx < 1e-14 or ny < 1e-14) else float(np.dot(rx, ry) / (nx * ny))


def _pdb_check_worker(job: Dict[str, Any]) -> Tuple[str, Dict[str, Any]]:
    pid = job["pid"]; fp = Path(job["pdb_path"]); atom_arm = job["atom_arm"]
    rv_map = job["rv_map"]; sc_rad = np.asarray(job["sc_rad"], float)
    ch, seq_n, aa_c, bb, sc_cry = parse_pdb_named_indep(fp)
    cf, cs = per_atom_sasa_indep(seq_n, bb, sc_cry, rv_map)
    css_c = {k for i, j, _ in detect_css_crystal_indep(seq_n, sc_cry) for k in (i, j)}
    rots, sc_raw = pack_sc_indep(aa_c, bb, atom_arm)
    sc_reb = [[(an, el, pt) for an, (el, pt) in zip(SC_ATOM_NAMES[aa], sc_raw[i])] for i, aa in enumerate(seq_n)]
    rf, rs = per_atom_sasa_indep(seq_n, bb, sc_reb, rv_map)
    css_r = {k for i, j, _ in detect_css_backbone_indep(seq_n, bb) for k in (i, j)}
    sp_map = sphere_burial_indep(aa_c, bb, atom_arm, sc_rad)
    rows = []
    for i, aa in enumerate(seq_n):
        if aa == "GLY": continue
        sfc, ssc = float(sum(cf[i])), float(sum(cs[i]))
        sfr, ssr = float(sum(rf[i])), float(sum(rs[i]))
        bc = max(0.0, min(1.0, 1.0 - sfc / ssc)) if ssc > 1e-12 else 1.0
        br = max(0.0, min(1.0, 1.0 - sfr / ssr)) if ssr > 1e-12 else 1.0
        bsp, rtip = sp_map[i]
        ac_l = [{"name": an, "depth": _TIER_TO_DEPTH[an[1]], "burial": max(0.0, min(1.0, 1.0 - cf[i][k] / cs[i][k])) if cs[i][k] > 1e-12 else 1.0} for k, an in enumerate(SC_ATOM_NAMES[aa])]
        ar_l = [{"name": an, "depth": _TIER_TO_DEPTH[an[1]], "burial": max(0.0, min(1.0, 1.0 - rf[i][k] / rs[i][k])) if rs[i][k] > 1e-12 else 1.0} for k, an in enumerate(SC_ATOM_NAMES[aa])]
        rows.append({
            "res_index": i, "aa": aa, "is_css_crystal": i in css_c, "is_css_rebuilt": i in css_r,
            "sasa_self_crystal_A2": ssc, "sasa_self_rebuilt_A2": ssr, "r_tip_ang": rtip,
            "burial_crystal": bc, "burial_rebuilt": br, "burial_sphere": bsp,
            "atoms_crystal": ac_l, "atoms_rebuilt": ar_l,
        })
    return pid, {"chain": ch, "n_total": len(seq_n), "n_non_gly": len(rows), "n_css_cry": len(css_c) // 2, "n_css_reb": len(css_r) // 2, "residues": rows}


def _build_chair_cyclohexane_indep() -> Tuple[List[str], np.ndarray]:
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


def verify_audit_dir(audit_dir: Path, allow_dirty: bool = False, max_workers: int = 8) -> None:
    max_err = 0.0
    def _chk(a: float, b: float, label: str, tol: float = 1e-11) -> None:
        nonlocal max_err
        max_err = max(max_err, close(a, b, tol=tol, label=label))

    # 1. Verify all 55 upstream pins on disk
    for rel, expected in UPSTREAM_PINS.items():
        got = sha256_file(REPO_ROOT / rel)
        if got != expected:
            raise AssertionError(f"Upstream pin mismatch for {rel}: {got} != {expected}")

    # 2. Verify all 5 sealed output JSONs + SHA-256 sidecars + source.json manifest & clean Git
    out_names = [
        "source.json",
        "block1_living_curved_clr.json",
        "block2_amphipathic_clr_aa.json",
        "block3_signed_protein_transfer.json",
        "summary.json",
    ]
    loaded: Dict[str, Any] = {}
    for nm in out_names:
        fp = audit_dir / nm
        sf = audit_dir / f"{nm}.sha256"
        if not fp.exists() or not sf.exists():
            raise AssertionError(f"Missing sealed file or sidecar: {nm}")
        raw = fp.read_bytes()
        got_d = sha256_bytes(raw)
        exp_d = sf.read_text(encoding="utf-8").strip().split()[0]
        if got_d != exp_d:
            raise AssertionError(f"Sidecar SHA-256 mismatch on {nm}: {got_d} != {exp_d}")
        loaded[nm] = json.loads(raw.decode("utf-8"))

    src = loaded["source.json"]
    if not allow_dirty and src["git"]["dirty"]:
        raise AssertionError("Confirmatory source.json has git.dirty == True!")
    for rel, exp_h in src["manifest"].items():
        got_h = sha256_file(REPO_ROOT / rel)
        if got_h != exp_h:
            raise AssertionError(f"Manifest digest mismatch on {rel}: {got_h} != {exp_h}")
    recomp_bundle = sha256_bytes((json.dumps(src["manifest"], indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8"))
    if recomp_bundle != src["pre_run_bundle_sha256"] or recomp_bundle != loaded["summary.json"]["pre_run_bundle_sha256"]:
        raise AssertionError("pre_run_bundle_sha256 mismatch")

    # Verify Lean axioms.txt (30 pure axioms, 0 sorryAx, 0 errors/warnings)
    ax_txt = (REPO_ROOT / "docs/audits/signed-amphipathic-living-transfer/axioms.txt").read_text(encoding="utf-8")
    if "sorryAx" in ax_txt or ": error:" in ax_txt or ": warning:" in ax_txt:
        raise AssertionError("sorryAx, error, or warning detected in axioms.txt!")
    import re as _re
    matches = _re.findall(r"'SignedAmphipathicLivingTransfer\.[^']+' depends on axioms: \[([^\]]*)\]", ax_txt, flags=_re.S)
    if len(matches) != 30:
        raise AssertionError(f"Expected 30 theorem axiom blocks in axioms.txt, got {len(matches)}")
    for body in matches:
        for tok in body.split(","):
            t = tok.strip()
            if t and t not in ("propext", "Classical.choice", "Quot.sound"):
                raise AssertionError(f"Non-pure axiom in axioms.txt: {t}")

    # Load pinned upstream JSONs
    b1_a = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block1_atoms.json").read_text(encoding="utf-8"))
    b2_a = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block2_water.json").read_text(encoding="utf-8"))
    b3_a = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block3_peptide.json").read_text(encoding="utf-8"))
    b4_a = json.loads((REPO_ROOT / "docs/audits/amino-chemistry/block4_amino_acids.json").read_text(encoding="utf-8"))
    b1_a3 = json.loads((REPO_ROOT / "docs/audits/hydration-zero-point/block1_water_rspt.json").read_text(encoding="utf-8"))
    b2_a3 = json.loads((REPO_ROOT / "docs/audits/hydration-zero-point/block2_hydration_zero_point.json").read_text(encoding="utf-8"))
    b1_a4 = json.loads((REPO_ROOT / "docs/audits/oil-water-transfer/block1_oil_eos.json").read_text(encoding="utf-8"))
    b2_a5 = json.loads((REPO_ROOT / "docs/audits/dielectric-burial-bridge/block2_iefpcm_aa.json").read_text(encoding="utf-8"))
    b1_a6 = json.loads((REPO_ROOT / "docs/audits/smooth-dielectric-allatom-bridge/block1_ses_scrf_solvents.json").read_text(encoding="utf-8"))
    b2_a6 = json.loads((REPO_ROOT / "docs/audits/smooth-dielectric-allatom-bridge/block2_ses_qm_scrf.json").read_text(encoding="utf-8"))
    b3_a6 = json.loads((REPO_ROOT / "docs/audits/smooth-dielectric-allatom-bridge/block3_allatom_transfer.json").read_text(encoding="utf-8"))

    b1 = loaded["block1_living_curved_clr.json"]
    b2 = loaded["block2_amphipathic_clr_aa.json"]
    b3 = loaded["block3_signed_protein_transfer.json"]
    summ = loaded["summary.json"]

    atom_arm = b1_a["arms"]["living"]
    el_liv = {v["symbol"]: v for v in atom_arm["elements"].values()}
    a3_arm = b1_a3["by_arm"]["living"]
    a4_arm = b1_a4["by_arm"]["living"]
    r_oo = float(b1_a3["R_OO_polished_ang"])
    r_crit = 2.5 * r_oo
    gamma_cp = float(b1_a3["gamma_CP_kcal_per_A2"])
    cw = b1_a3["living_water_clr_CP"]
    r_bulk, c_bulk, k_bulk, v_bulk, lam_w_cp = float(cw["r_bulk"]), float(cw["c_bulk"]), float(cw["K_bulk"]), float(cw["V_bulk"]), float(cw["Lambda_w_CP_kcal"])
    r_w = float(a3_arm["R_w_vdW_ang"])
    eps_w = float(a3_arm["eps_w_tet"])
    rho_tet = float(b1_a3["rho_tet_A_inv3"])
    c0_w, c1_w = float(a3_arm["rspt_c0_kcal"]), float(a3_arm["rspt_c1_kcal_per_A"])
    r_c = float(a4_arm["R_C_vdW_ang"])
    eos_o = a4_arm["eos_primary"]
    eps_o = float(eos_o["eps_oil"]); f_rel = float(a4_arm["f_rel_covalent_contraction"])
    c0_o, c1_o, g_o_spt, rho_ch2 = float(eos_o["spt_c0_oil_kcal"]), float(eos_o["spt_c1_oil_kcal_per_A"]), float(eos_o["gamma_oil_SPT_kcal_per_A2"]), float(eos_o["rho_CH2_A_inv3"])

    # =========================================================================
    # Independent Block 1 Verification
    # =========================================================================
    indep_sw = []
    for row in b1["sphere_sweep"]:
        r0 = float(row["R0_vdW_ang"]); r_sas = r0 + r_w
        Ai, Hi = per_atom_minkowski_indep(np.array([[0.0, 0.0, 0.0]]), np.array([r_sas]))
        r_eff = float(Ai[0] / Hi[0])
        liv = curved_clr_indep(r_eff, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, "living")
        frz = curved_clr_indep(r_eff, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, "frozen")
        _chk(r_eff, row["R_eff_minkowski_ang"], f"B1 sphere R_eff {r0}")
        _chk(liv["gamma_kcal_per_A2"], row["living"]["gamma_kcal_per_A2"], f"B1 sphere gamma_liv {r0}")
        _chk(frz["gamma_kcal_per_A2"], row["frozen"]["gamma_kcal_per_A2"], f"B1 sphere gamma_frz {r0}")
        indep_sw.append({"R_eff_err": abs(r_eff - r_sas), "above": r_eff >= r_crit, "gl": liv["gamma_kcal_per_A2"], "gf": frz["gamma_kcal_per_A2"]})

    liv_ode = curved_clr_indep(4.0, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, "living")
    ode_i = rk4_clr_indep(k_bulk, liv_ode["c_local"], lam_w_cp, r_bulk, dt=0.5, steps=1200)
    _chk(ode_i["k_end"], b1["rk4_molecular_curvature_ode"]["k_end"], "B1 RK4 k_end")
    _chk(ode_i["max_step_dF"], b1["rk4_molecular_curvature_ode"]["max_step_dF"], "B1 RK4 max_step_dF")

    # 2-solvent immiscibility
    w_xyz = np.asarray(b2_a["monomer"]["xyz_ang"], float)
    w_rv = np.array([float(el_liv[s]["R_vdW_ang"]) for s in ("O", "H", "H")], float)
    c_els, c_xyz = _build_chair_cyclohexane_indep()
    c_rv = np.array([float(el_liv[s]["R_vdW_ang"]) for s in c_els], float)
    Aw, Hw = per_atom_minkowski_indep(w_xyz, w_rv + r_w); reff_w = float(np.sum(Aw) / np.sum(Hw))
    Ac, Hc = per_atom_minkowski_indep(c_xyz, c_rv + r_w); reff_c = float(np.sum(Ac) / np.sum(Hc))
    h2o_a6 = b1_a6["by_arm"]["living"]["H2O_details"]
    cyc_a6 = b1_a6["by_arm"]["living"]["C6H12_details"]
    im_chk: Dict[str, Any] = {}
    for mode in ("planar", "living", "frozen"):
        gw_h = curved_clr_indep(reff_w, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, mode)
        gw_c = curved_clr_indep(reff_c, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, mode)
        wc_h = c0_w * float(h2o_a6["chi_vdW"]) + c1_w * float(h2o_a6["H_vdW_A"]) + gw_h["gamma_kcal_per_A2"] * float(h2o_a6["A_vdW_A2"])
        wc_c = c0_w * float(cyc_a6["chi_vdW"]) + c1_w * float(cyc_a6["H_vdW_A"]) + gw_c["gamma_kcal_per_A2"] * float(cyc_a6["A_vdW_A2"])
        h_o2w = (wc_h + float(h2o_a6["dG_vdW_water_kcal"]) + float(h2o_a6["water_qm"]["G_QM_SCRF_kcal"])) - (float(h2o_a6["W_cav_oil_kcal"]) + float(h2o_a6["dG_vdW_oil_kcal"]) + float(h2o_a6["oil_qm"]["G_QM_SCRF_kcal"]))
        c_o2w = (wc_c + float(cyc_a6["dG_vdW_water_kcal"]) + float(cyc_a6["water_qm"]["G_QM_SCRF_kcal"])) - (float(cyc_a6["W_cav_oil_kcal"]) + float(cyc_a6["dG_vdW_oil_kcal"]) + float(cyc_a6["oil_qm"]["G_QM_SCRF_kcal"]))
        _chk(wc_h, b1["two_solvent_immiscibility"][mode]["H2O_W_cav_water_kcal"], f"B1 H2O W_cav {mode}")
        _chk(wc_c, b1["two_solvent_immiscibility"][mode]["C6H12_W_cav_water_kcal"], f"B1 C6H12 W_cav {mode}")
        _chk(h_o2w, b1["two_solvent_immiscibility"][mode]["H2O_oil_to_water_kcal"], f"B1 H2O o2w {mode}")
        _chk(c_o2w, b1["two_solvent_immiscibility"][mode]["C6H12_oil_to_water_kcal"], f"B1 C6H12 o2w {mode}")
        im_chk[mode] = {"wc_h": wc_h, "wc_c": wc_c, "h_o2w": h_o2w, "c_o2w": c_o2w}

    g1_chk = bool(
        all(r["R_eff_err"] < 1e-12 and ((abs(r["gl"] - gamma_cp) < 1e-12 and gamma_cp < r["gf"]) if r["above"] else (0.0 < r["gl"] < gamma_cp < r["gf"])) for r in indep_sw)
        and abs(ode_i["k_end"] - liv_ode["K_wall"]) < 1e-8
        and ode_i["max_step_dF"] <= 1e-12
        and im_chk["living"]["h_o2w"] < -2.0 and im_chk["living"]["c_o2w"] > 3.0
        and im_chk["living"]["wc_h"] < im_chk["frozen"]["wc_h"]
        and im_chk["living"]["wc_c"] < im_chk["frozen"]["wc_c"]
    )
    print(f"[check] Block 1 PASS (G1={g1_chk}, max_err={max_err:.2e})", file=sys.stderr, flush=True)

    # =========================================================================
    # Independent Block 2 Verification (All 24 Species + E(3) + RW1988)
    # =========================================================================
    mol_specs: Dict[str, Tuple[List[str], np.ndarray]] = {}
    for sp, rec in sorted(b4_a["species"].items()):
        mol_specs[sp] = (list(rec["symbols"]), np.asarray(rec["xyz_ang"], float))
    mol_specs["NMA"] = (list(b3_a["nma"]["trans"]["symbols"]), np.asarray(b3_a["nma"]["trans"]["xyz_ang"], float))
    mol_specs["Ac_Pyr"] = (list(b2_a5["ac_pyr_ab_initio"]["symbols"]), np.asarray(b2_a5["ac_pyr_ab_initio"]["xyz_ang"], float))
    a6_sp = b2_a6["arms"]["living"]["species"]

    def _accum(vals: np.ndarray, owners: Sequence[Tuple[int, ...]], n_at: int) -> np.ndarray:
        out = np.zeros(n_at, float)
        for m, own in enumerate(owners):
            sh = float(vals[m]) / float(len(own))
            for idx in own: out[idx] += sh
        return out

    def _decomp_indep(sp: str, elems: List[str], xyz: np.ndarray, pw_sol, po_sol, pw_vac, po_vac, gsw, grw, grigw, gso, gro, grigo):
        rv = np.array([float(el_liv[s]["R_vdW_ang"]) for s in elems], float)
        n_at = len(elems)
        A_i, H_i = per_atom_minkowski_indep(xyz, rv)
        a_vdw = float(np.sum(A_i)); chi = exact_euler_indep(xyz, rv)
        Asw, Hsw = per_atom_minkowski_indep(xyz, rv + r_w)
        a_sas_w = float(np.sum(Asw)); r_eff_w = float(a_sas_w / float(np.sum(Hsw)))
        vdw_w = np.zeros(n_at); vdw_o = np.zeros(n_at)
        for i, sym in enumerate(elems):
            po, ph = a3_arm["tt_pair_force_balance"][f"{sym}-O"], a3_arm["tt_pair_force_balance"][f"{sym}-H"]
            ido, idh, iro, irh = ray_tt_indep(xyz, rv + r_w, i, po["b_ang_inv"], ph["b_ang_inv"])
            vdw_w[i] = -rho_tet * (po["C6_kcal_A6"] * ido + 2.0 * ph["C6_kcal_A6"] * idh) + rho_tet * (po["A_kcal"] * iro + 2.0 * ph["A_kcal"] * irh)
            pc, pho = a4_arm["tt_oil_pair_force_balance"][f"{sym}-C"], a4_arm["tt_oil_pair_force_balance"][f"{sym}-H"]
            idc, idho, irc, irho = ray_tt_indep(xyz, rv + r_c, i, pc["b_ang_inv"], pho["b_ang_inv"])
            vdw_o[i] = -rho_ch2 * f_rel * (pc["C6_kcal_A6"] * idc + 2.0 * pho["C6_kcal_A6"] * idho) + rho_ch2 * f_rel * (pc["A_kcal"] * irc + 2.0 * pho["A_kcal"] * irho)
        Pw, Nw, Ww, own_w = build_ses_owners_indep(xyz, rv, r_w, Xq=xyz)
        Qw = build_ief_op_indep(Pw, Nw, Ww, eps_w)
        grf_wt = 0.5 * pw_sol * (Qw @ pw_sol) * HA_TO_KCAL; grf_wr = float(np.sum(grf_wt))
        grig_wt = 0.5 * pw_vac * (Qw @ pw_vac) * HA_TO_KCAL; grig_wr = float(np.sum(grig_wt))
        Po, No, Wo, own_o = build_union_surface_owners_indep(xyz, rv + r_c, Xq=xyz)
        Qo = build_ief_op_indep(Po, No, Wo, eps_o)
        grf_ot = 0.5 * po_sol * (Qo @ po_sol) * HA_TO_KCAL; grf_or = float(np.sum(grf_ot))
        grig_ot = 0.5 * po_vac * (Qo @ po_vac) * HA_TO_KCAL; grig_or = float(np.sum(grig_ot))
        elec_err = max(
            abs(grf_wr - grw) if grw is not None else 0.0,
            abs(grig_wr - grigw),
            abs(grf_or - gro) if gro is not None else 0.0,
            abs(grig_or - grigo),
        )
        lw = gsw / grf_wr if abs(grf_wr) > 1e-15 else 1.0
        lo = gso / grf_or if abs(grf_or) > 1e-15 else 1.0
        gsw_i = _accum(lw * grf_wt, own_w, n_at); gso_i = _accum(lo * grf_ot, own_o, n_at)
        grw_i = _accum(grig_wt, own_w, n_at); gro_i = _accum(grig_ot, own_o, n_at)
        wc_o_i = c0_o * float(chi) * (A_i / a_vdw) + c1_o * H_i + g_o_spt * A_i
        heavy_idx = [i for i, s in enumerate(elems) if s != "H"]
        h_par = {}
        if heavy_idx:
            for i, s in enumerate(elems):
                if s == "H":
                    ds = [float(np.linalg.norm(xyz[i] - xyz[h])) for h in heavy_idx]
                    p_l = int(np.argmin(ds))
                    cut = 1.50 if elems[heavy_idx[p_l]] == "S" else 1.25
                    assert ds[p_l] < cut, f"Ambiguous H bond {ds[p_l]} on {sp}"
                    h_par[i] = p_l
            Ah, _ = per_atom_minkowski_indep(xyz[heavy_idx], rv[heavy_idx] + r_w)
        else:
            Ah = np.zeros(0, float)
        m_out = {}
        for mode in ("living", "planar", "frozen"):
            gw = curved_clr_indep(r_eff_w, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, mode)["gamma_kcal_per_A2"]
            wc_w_i = c0_w * float(chi) * (A_i / a_vdw) + c1_w * H_i + gw * A_i
            dg_s = (wc_w_i + vdw_w + gsw_i) - (wc_o_i + vdw_o + gso_i)
            dg_r = (wc_w_i + vdw_w + grw_i) - (wc_o_i + vdw_o + gro_i)
            if heavy_idx:
                gs = np.zeros(len(heavy_idx)); gr = np.zeros(len(heavy_idx))
                for i, s in enumerate(elems):
                    pos = heavy_idx.index(i) if s != "H" else h_par[i]
                    gs[pos] += dg_s[i]; gr[pos] += dg_r[i]
            else:
                gs = np.zeros(0, float); gr = np.zeros(0, float)
            m_out[mode] = {"tot_s": float(np.sum(dg_s)), "tot_r": float(np.sum(dg_r)), "grp_s": gs, "grp_r": gr}
        return {"elec_err": elec_err, "sasa_w": a_sas_w, "Ah": Ah, "heavy_idx": heavy_idx, "modes": m_out}

    sp_indep: Dict[str, Any] = {}
    max_elec_err = 0.0; max_planar_err = 0.0
    for sp, (elems, xyz) in sorted(mol_specs.items()):
        a6r = a6_sp[sp]; wq, oq = a6r["water_qm"], a6r["oil_qm"]
        d = _decomp_indep(
            sp, elems, xyz,
            np.asarray(wq["Phi_sol_au"], float), np.asarray(oq["Phi_sol_au"], float),
            np.asarray(wq["Phi_vac_au"], float), np.asarray(oq["Phi_vac_au"], float),
            float(wq["G_QM_SCRF_kcal"]), float(wq["G_rf_kcal"]), float(wq["G_QM_rigid_kcal"]),
            float(oq["G_QM_SCRF_kcal"]), float(oq["G_rf_kcal"]), float(oq["G_QM_rigid_kcal"]),
        )
        max_elec_err = max(max_elec_err, d["elec_err"])
        max_planar_err = max(max_planar_err, abs(d["modes"]["planar"]["tot_s"] - float(a6r["dG_oil_to_water_QM_SCRF_kcal"])))
        for mode in ("living", "planar", "frozen"):
            _chk(d["modes"][mode]["tot_s"], b2["species"][sp]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"], f"B2 {sp} {mode} SCRF")
            _chk(d["modes"][mode]["tot_r"], b2["species"][sp]["modes"][mode]["dG_oil_to_water_QM_rigid_kcal"], f"B2 {sp} {mode} rigid")
        sp_indep[sp] = d

    # Recompute sigma tables across all 3 modes & verify exact match against Block 2
    def _build_sig_indep(mode: str, level: str):
        gk = "grp_s" if level == "SCRF" else "grp_r"
        tk = "tot_s" if level == "SCRF" else "tot_r"
        sig_a: Dict[str, Dict[str, float]] = {"GLY": {}}
        s_dg: Dict[str, float] = {"GLY": 0.0}; s_sig: Dict[str, float] = {"GLY": 0.0}
        mg_err = max(abs(float(np.sum(r["modes"][mode][gk])) - r["modes"][mode][tk]) for r in sp_indep.values() if r["heavy_idx"])
        mc_err = 0.0; ms_err = 0.0
        for aa, pnames in ANALOG_HEAVY_TO_PDB.items():
            r = sp_indep[aa]; gdg = r["modes"][mode][gk]; ah = r["Ah"]
            dbn: Dict[str, float] = {}; abn: Dict[str, float] = {}
            for nm, dv, av in zip(pnames, gdg, ah):
                dbn[nm] = dbn.get(nm, 0.0) + float(dv); abn[nm] = abn.get(nm, 0.0) + float(av)
            sm: Dict[str, float] = {}
            for orb in SYMMETRY_ORBITS[aa]:
                sv = sum(dbn[nm] for nm in orb) / sum(abn[nm] for nm in orb)
                for nm in orb: sm[nm] = sv
                for na in orb:
                    for nb in orb: ms_err = max(ms_err, abs(sm[na] - sm[nb]))
            mc_err = max(mc_err, abs(sum(sm[nm] * float(av) for nm, av in zip(pnames, ah)) - r["modes"][mode][tk]))
            sig_a[aa] = sm
            s_dg[aa] = (0.5 * r["modes"][mode][tk]) if aa == "CSS" else r["modes"][mode][tk]
            s_sig[aa] = r["modes"][mode][tk] / float(np.sum(ah))
        dg_pro = sp_indep["Ac_Pyr"]["modes"][mode][tk] - sp_indep["NMA"]["modes"][mode][tk]
        a_pro = 0.75 * sum(float(sp_indep["Ac_Pyr"]["Ah"][ix]) for ix in (1, 2, 3, 4))
        sp_v = dg_pro / a_pro
        sig_a["PRO"] = {"CB": sp_v, "CG": sp_v, "CD": sp_v}; s_dg["PRO"] = dg_pro; s_sig["PRO"] = sp_v
        mc_err = max(mc_err, abs(sp_v * a_pro - dg_pro))
        mx14 = max(s_dg[k] for k in RW1988_NEUTRAL14_KCAL)
        h_n = {aa: (0.0 if aa == "GLY" else max(0.0, s_dg[aa]) / mx14) for aa in AA_ORDER_20}
        h_n["CSS"] = max(0.0, s_dg["CSS"]) / mx14
        return sig_a, s_dg, s_sig, h_n, mg_err, mc_err, ms_err

    modes_indep: Dict[str, Any] = {}
    n14_keys = list(RW1988_NEUTRAL14_KCAL.keys()); exp_n14 = [RW1988_NEUTRAL14_KCAL[k] for k in n14_keys]
    for mode in ("living", "planar", "frozen"):
        sig_s, sdg_s, ssig_s, h_s, g_e, c_e, sym_e = _build_sig_indep(mode, "SCRF")
        sig_r, sdg_r, _, h_r, g_er, c_er, sym_er = _build_sig_indep(mode, "rigid")
        for aa in sig_s:
            for an, val in sig_s[aa].items():
                _chk(val, b2["modes"][mode]["sigma_atom_SCRF"][aa][an], f"B2 sigma {mode} {aa}.{an}")
        pred_n14 = [sp_indep[k]["modes"][mode]["tot_s"] for k in n14_keys]
        resids = [p - e for p, e in zip(pred_n14, exp_n14)]
        sr, spv = spearmanr(pred_n14, exp_n14)
        mae = float(fmean(abs(x) for x in resids)); mres = float(fmean(resids))
        alk_mae = float(fmean(abs(sp_indep[a]["modes"][mode]["tot_s"] - RW1988_NEUTRAL14_KCAL[a]) for a in ALKANES_4))
        _chk(float(sr), b2["modes"][mode]["rw1988_neutral14"]["spearman_rho"], f"B2 RW1988 rho {mode}")
        _chk(mae, b2["modes"][mode]["rw1988_neutral14"]["mae_kcal"], f"B2 RW1988 mae {mode}")
        _chk(mres, b2["modes"][mode]["rw1988_neutral14"]["mean_signed_residual_kcal"], f"B2 RW1988 mres {mode}")
        _chk(alk_mae, b2["modes"][mode]["alkanes4_mae_kcal"], f"B2 alkanes4_mae {mode}")
        g_alk = fmean(sp_indep[a]["modes"][mode]["tot_s"] / sp_indep[a]["sasa_w"] for a in ALKANES_4)
        _chk(g_alk, b2["modes"][mode]["gamma_alkane_kcal_per_A2"], f"B2 gamma_alk {mode}")
        modes_indep[mode] = {
            "sig_s": sig_s, "sig_r": sig_r, "sdg_s": sdg_s, "sdg_r": sdg_r, "ssig_s": ssig_s, "h_s": h_s,
            "g_alk": g_alk, "alk_mae": alk_mae, "rw_rho": float(sr), "rw_p": float(spv), "rw_mae": mae, "rw_mres": mres,
            "max_grp_err": max(g_e, g_er), "max_cons_err": max(c_e, c_er), "max_sym_err": max(sym_e, sym_er),
            "h8_pos": all(sp_indep[k]["modes"][mode]["tot_s"] > 0.0 for k in HYDROPHOBIC8_RW),
            "h5_neg": all(sp_indep[k]["modes"][mode]["tot_s"] < 0.0 for k in HYDROPHILIC5_RW),
            "tyr_neg": sp_indep["TYR"]["modes"][mode]["tot_s"] < 0.0,
            "ions_lt_m20": all(sp_indep[k]["modes"][mode]["tot_s"] < -20.0 for k in IONIC_4),
        }

    # Independent E(3) + reflection check on E3_SPECIES
    ang1, ang2, ang3 = 0.73, -1.12, 0.48
    c1, s1 = math.cos(ang1), math.sin(ang1); c2, s2 = math.cos(ang2), math.sin(ang2); c3, s3 = math.cos(ang3), math.sin(ang3)
    R_rot = np.array([[c1, -s1, 0.0], [s1, c1, 0.0], [0.0, 0.0, 1.0]]) @ np.array([[c2, 0.0, s2], [0.0, 1.0, 0.0], [-s2, 0.0, c2]]) @ np.array([[1.0, 0.0, 0.0], [0.0, c3, -s3], [0.0, s3, c3]])
    R_refl = np.diag([-1.0, 1.0, 1.0]) @ R_rot; T_shift = np.array([13.7, -21.4, 8.9])
    max_e3_err = 0.0
    for sp in E3_SPECIES:
        elems, xyz = mol_specs[sp]; a6r = a6_sp[sp]
        for op_tag, R_op in (("e3_rot", R_rot), ("e3_refl", R_refl)):
            xt = xyz @ R_op.T + T_shift; er = a6r["e3_qm_scrf_raw"][op_tag]
            dt = _decomp_indep(
                sp, elems, xt,
                np.asarray(er["water_Phi_sol_au"], float), np.asarray(er["oil_Phi_sol_au"], float),
                np.asarray(er["water_Phi_vac_au"], float), np.asarray(er["oil_Phi_vac_au"], float),
                float(er["water_G_QM_SCRF_kcal"]), None, float(er["water_G_QM_rigid_kcal"]),
                float(er["oil_G_QM_SCRF_kcal"]), None, float(er["oil_G_QM_rigid_kcal"]),
            )
            pnames = ANALOG_HEAVY_TO_PDB[sp]; gdg = dt["modes"]["living"]["grp_s"]; ah = dt["Ah"]
            dbn: Dict[str, float] = {}; abn: Dict[str, float] = {}
            for nm, dv, av in zip(pnames, gdg, ah):
                dbn[nm] = dbn.get(nm, 0.0) + float(dv); abn[nm] = abn.get(nm, 0.0) + float(av)
            for orb in SYMMETRY_ORBITS[sp]:
                sv = sum(dbn[nm] for nm in orb) / sum(abn[nm] for nm in orb)
                for nm in orb:
                    max_e3_err = max(max_e3_err, abs(sv - modes_indep["living"]["sig_s"][sp][nm]))
    _chk(max_e3_err, b2["max_e3_per_atom_sigma_err"], "B2 max_e3_sigma_err")

    sl = modes_indep["living"]["sig_s"]; ml_i = modes_indep["living"]; mp_i = modes_indep["planar"]; mf_i = modes_indep["frozen"]
    amphi_ok = (
        fmean(sl["TYR"][a] for a in ("CB","CG","CD1","CD2","CE1","CE2","CZ")) > 0.0 and sl["TYR"]["OH"] < 0.0
        and fmean(sl["TRP"][a] for a in ("CB","CG","CD1","CE2","CD2","CZ2","CH2","CZ3","CE3")) > 0.0 and sl["TRP"]["NE1"] < 0.0
        and sl["THR"]["CG2"] > 0.0 and sl["THR"]["OG1"] < 0.0
        and fmean(sl["LYS"][a] for a in ("CB","CG","CD","CE")) > 0.0 and sl["LYS"]["NZ"] < 0.0
        and fmean(sl["ARG"][a] for a in ("CB","CG","CD")) > 0.0 and fmean(sl["ARG"][a] for a in ("NE","CZ","NH1","NH2")) < 0.0
    )
    g2_chk = bool(
        max_elec_err < 1e-11 and max_planar_err < 1e-11
        and all(modes_indep[m]["max_grp_err"] < 1e-11 and modes_indep[m]["max_cons_err"] < 1e-11 for m in ("living", "planar", "frozen"))
        and max_e3_err < 1e-8
        and ml_i["rw_rho"] >= 0.90 and ml_i["rw_p"] < 1e-3 and ml_i["rw_mae"] < 1.5 and abs(ml_i["rw_mres"]) < 1.0
        and ml_i["h8_pos"] and ml_i["h5_neg"] and ml_i["tyr_neg"] and ml_i["ions_lt_m20"]
        and ml_i["alk_mae"] < mp_i["alk_mae"] and ml_i["rw_mae"] <= mp_i["rw_mae"]
        and ml_i["rw_mae"] < mf_i["rw_mae"] - 1.0 and abs(ml_i["rw_mres"]) < abs(mf_i["rw_mres"])
        and amphi_ok and ml_i["sdg_s"]["CSS"] > ml_i["sdg_s"]["CYS"] and ml_i["ssig_s"]["CSS"] > ml_i["ssig_s"]["CYS"]
    )
    print(f"[check] Block 2 PASS (G2={g2_chk}, max_err={max_err:.2e})", file=sys.stderr, flush=True)

    # =========================================================================
    # Independent Block 3A Verification (Phase 5 + All 12 Arms + Shuffles)
    # =========================================================================
    hyd_dir = REPO_ROOT / "docs/audits/hydration-shell"
    inputs = json.loads(gzip.decompress((hyd_dir / "inputs.json.gz").read_bytes()))
    labels = json.loads(gzip.decompress((hyd_dir / "labels.json.gz").read_bytes()))
    graded = json.loads(gzip.decompress((hyd_dir / "graded.json.gz").read_bytes()))
    ntraj = json.loads(gzip.decompress((hyd_dir / "native_trajectories.json.gz").read_bytes()))
    rv_map = {s: float(el_liv[s]["R_vdW_ang"]) + r_w for s in ("N", "C", "O", "S")}

    seq_by_pid: Dict[str, List[int]] = {}
    for it, lab in zip(inputs["items"], labels["cases"]):
        seq_by_pid.setdefault(str(lab["target"]).lower(), list(it["sequence"]))

    def _pack_measure_indep(seq_n, aa_c, bb, fixed_rots=None):
        if fixed_rots is None:
            rots, sc_raw = pack_sc_indep(aa_c, bb, atom_arm)
        else:
            rots = list(fixed_rots)
            sc_raw = [build_sc_indep(seq_n[i], bb[i, 0], bb[i, 1], bb[i, 2], ROTS_INDEP[seq_n[i]][rots[i]]) for i in range(len(seq_n))]
        sc_n = [[(an, el, pt) for an, (el, pt) in zip(SC_ATOM_NAMES[aa], sc_raw[i])] for i, aa in enumerate(seq_n)]
        fa, _ = per_atom_sasa_indep(seq_n, bb, sc_n, rv_map)
        return rots, fa

    nat_d = {}
    for pid in ("1vii", "1crn", "1pgb"):
        aa_c = np.asarray(seq_by_pid[pid], np.int32); seq_n = [AA_ORDER_20[int(c)] for c in aa_c]
        bb = np.asarray(ntraj[pid]["neutral"]["bb"], float)
        _, fa = _pack_measure_indep(seq_n, aa_c, bb)
        cp = detect_css_backbone_indep(seq_n, bb)
        nat_d[pid] = {"seq": seq_n, "fa": fa, "css": {k for i, j, _ in cp for k in (i, j)},
                      "sc": float(ntraj[pid]["neutral"]["score_common"]), "bur": float(ntraj[pid]["initial"]["terms"]["burial"]),
                      "psc": float(ntraj[pid]["neutral"]["polar_fwd_sc"])}

    dec_d = []
    for i, it in enumerate(inputs["items"]):
        aa_c = np.asarray(it["sequence"], np.int32); seq_n = [AA_ORDER_20[int(c)] for c in aa_c]
        bb = np.asarray(it["bb"], float)
        _, fa = _pack_measure_indep(seq_n, aa_c, bb)
        cp = detect_css_backbone_indep(seq_n, bb)
        neu = graded["cases"][i]["neutral"]
        dec_d.append({"tgt": str(labels["cases"][i]["target"]).lower(), "seq": seq_n, "fa": fa,
                      "css": {k for ii, jj, _ in cp for k in (ii, jj)}, "sc": float(neu["score_common"]),
                      "bur": float(neu["burial"]), "psc": float(neu["polar_fwd_sc"])})

    br_d = []
    for row in b3_a6["raw"]["breathing_rows"]:
        pid = str(row["pid"]).lower(); idx = int(row["idx"])
        aa_c = np.asarray(seq_by_pid[pid] if idx < 0 else inputs["items"][idx]["sequence"], np.int32)
        seq_n = [AA_ORDER_20[int(c)] for c in aa_c]
        bb0, bbo, bbc = np.asarray(row["bb0"], float), np.asarray(row["bb_o"], float), np.asarray(row["bb_c"], float)
        r0, f0 = _pack_measure_indep(seq_n, aa_c, bb0)
        _, fo = _pack_measure_indep(seq_n, aa_c, bbo, fixed_rots=r0)
        _, fc = _pack_measure_indep(seq_n, aa_c, bbc, fixed_rots=r0)
        cp = detect_css_backbone_indep(seq_n, bb0)
        br_d.append({"pid": pid, "grp": str(row["grp"]), "seq": seq_n, "css": {k for ii, jj, _ in cp for k in (ii, jj)},
                     "f0": f0, "fo": fo, "fc": fc, "wo": float(row["wo_base"]), "wc": float(row["wc_base"]),
                     "dbo": float(row["d_bur_o"]), "dbc": float(row["d_bur_c"])})

    def _ev_at(seq_n, fa, css, sig_t, ap_only, sf):
        t = 0.0
        for i, aa in enumerate(seq_n):
            if aa == "GLY": continue
            eaa = "CSS" if (aa == "CYS" and i in css) else aa
            for an, ar in zip(SC_ATOM_NAMES[aa], fa[i]):
                v = float(sig_t[eaa][an])
                if ap_only: v = max(0.0, v)
                t += sf * v * float(ar)
        return t

    def _ev_wr(seq_n, fa, css, rw, g):
        t = 0.0
        for i, aa in enumerate(seq_n):
            if aa == "GLY": continue
            eaa = "CSS" if (aa == "CYS" and i in css) else aa
            t += g * float(rw[eaa]) * float(sum(fa[i]))
        return t

    pairs = graded["pairs"]
    def _score_p5(ne, de, bdo, bdc, sb=True, sp=False):
        sbf = 1.0 if sb else 0.0; spf = 1.0 if sp else 0.0
        wt = 0; gaps = []
        for pl in pairs.values():
            for ni, fi in pl:
                en = dec_d[ni]["sc"] - sbf * dec_d[ni]["bur"] - spf * dec_d[ni]["psc"] + de[ni]
                ef = dec_d[fi]["sc"] - sbf * dec_d[fi]["bur"] - spf * dec_d[fi]["psc"] + de[fi]
                gaps.append(ef - en)
                if ef > en: wt += 1
        dbn = {"1crn": 0, "1pgb": 0, "1vii": 0}
        for i, d in enumerate(dec_d):
            ed = d["sc"] - sbf * d["bur"] - spf * d["psc"] + de[i]
            en = nat_d[d["tgt"]]["sc"] - sbf * nat_d[d["tgt"]]["bur"] - spf * nat_d[d["tgt"]]["psc"] + ne[d["tgt"]]
            if ed < en: dbn[d["tgt"]] += 1
        br_res = None
        if not sp:
            bg: Dict[str, List[float]] = {"native": [], "extended": [], "compact": []}
            for ri, b in enumerate(br_d):
                bg[b["grp"]].append((b["wo"] - sbf * b["dbo"] + bdo[ri]) - (b["wc"] - sbf * b["dbc"] + bdc[ri]))
            br_res = {g: float(fmean(vs)) for g, vs in bg.items()}
        return wt, float(fmean(gaps)), dbn, br_res

    g_a7 = ml_i["g_alk"]; g_a7_f = mf_i["g_alk"]
    g_e3 = float(b3_a6["arms"]["h_A6_allatom_at_gamma_eff_A3"]["gamma_kcal_per_A2"])
    g_a6 = float(b2_a6["arms"]["living"]["gamma_oil_to_water_A6_kcal_per_A2"])
    h_a6 = {aa: float(b2_a6["arms"]["living"]["species"][aa]["h_A6_norm"]) for aa in AA_ORDER_20}
    h_a3 = {aa: float(b2_a3["arms"]["living"]["species"][aa]["h_A3_norm"]) for aa in AA_ORDER_20}

    def _run_pa(st, ucss, ap, sf, sb=True, sp=False):
        ne = {p: _ev_at(d["seq"], d["fa"], d["css"] if ucss else set(), st, ap, sf) for p, d in nat_d.items()}
        de = [_ev_at(d["seq"], d["fa"], d["css"] if ucss else set(), st, ap, sf) for d in dec_d]
        bdo = [_ev_at(b["seq"], b["fo"], b["css"] if ucss else set(), st, ap, sf) - _ev_at(b["seq"], b["f0"], b["css"] if ucss else set(), st, ap, sf) for b in br_d]
        bdc = [_ev_at(b["seq"], b["fc"], b["css"] if ucss else set(), st, ap, sf) - _ev_at(b["seq"], b["f0"], b["css"] if ucss else set(), st, ap, sf) for b in br_d]
        return _score_p5(ne, de, bdo, bdc, sb=sb, sp=sp)

    def _run_wr(rw, g, ucss):
        ne = {p: _ev_wr(d["seq"], d["fa"], d["css"] if ucss else set(), rw, g) for p, d in nat_d.items()}
        de = [_ev_wr(d["seq"], d["fa"], d["css"] if ucss else set(), rw, g) for d in dec_d]
        bdo = [_ev_wr(b["seq"], b["fo"], b["css"] if ucss else set(), rw, g) - _ev_wr(b["seq"], b["f0"], b["css"] if ucss else set(), rw, g) for b in br_d]
        bdc = [_ev_wr(b["seq"], b["fc"], b["css"] if ucss else set(), rw, g) - _ev_wr(b["seq"], b["f0"], b["css"] if ucss else set(), rw, g) for b in br_d]
        return _score_p5(ne, de, bdo, bdc)

    p5_chk_specs = {
        "baseline": _score_p5({p: 0.0 for p in nat_d}, [0.0] * len(dec_d), [0.0] * len(br_d), [0.0] * len(br_d), sb=False),
        "replace_allatom_A7_living": _run_pa(ml_i["sig_s"], True, True, 1.0),
        "replace_allatom_A7_frozen_clr": _run_pa(mf_i["sig_s"], True, True, 1.0),
        "replace_allatom_A7_planar": _run_pa(modes_indep["planar"]["sig_s"], True, True, 1.0),
        "replace_allatom_A7_living_no_css": _run_pa(ml_i["sig_s"], False, True, 1.0),
        "replace_allatom_A7_living_qm_rigid": _run_pa(ml_i["sig_r"], True, True, 1.0),
        "replace_allatom_A7_whole_res_living": _run_wr(ml_i["h_s"], g_a7, True),
        "replace_allatom_A7_living_at_gamma_eff_A3": _run_pa(ml_i["sig_s"], True, True, g_e3 / g_a7),
        "replace_allatom_A7_frozen_clr_at_gamma_eff_A3": _run_pa(mf_i["sig_s"], True, True, g_e3 / g_a7_f),
        "replace_allatom_A7_whole_res_living_at_gamma_eff_A3": _run_wr(ml_i["h_s"], g_e3, True),
        "replace_burial_and_polar_sc_signed_living_diag": _run_pa(ml_i["sig_s"], True, False, 1.0, sb=True, sp=True),
        "stageA6_allatom_anchor": _run_wr(h_a6, g_a6, False),
    }
    for anm, (wt, mg, dbn, br_r) in p5_chk_specs.items():
        ref = b3["phase5_arms"][anm]
        if wt != ref["static_recognition"]["wins_total"] or dbn != ref["static_recognition"]["decoys_below_native"]:
            raise AssertionError(f"P5 discrete mismatch on {anm}")
        _chk(mg, ref["static_recognition"]["mean_gap"], f"P5 {anm} mean_gap")
        if br_r is None:
            if ref["breathing_tug_of_war"] is not None:
                raise AssertionError(f"Expected breathing_tug_of_war=None on {anm}")
        else:
            for g in ("native", "extended", "compact"):
                _chk(br_r[g], ref["breathing_tug_of_war"][g]["mean_P_R"], f"P5 {anm} br {g}")

    # Regenerate BOTH 200-seed Phase 5 atom-type shuffles
    all_at = [(aa, an) for aa in sorted(ml_i["sig_s"].keys()) if aa != "GLY" for an in SC_ATOM_NAMES[aa]]
    at_ix = {tp: k for k, tp in enumerate(all_at)}
    v_pos = np.array([max(0.0, float(ml_i["sig_s"][aa][an])) for aa, an in all_at], float)
    def _amat(recs, kf):
        M = np.zeros((len(recs), len(all_at)), float)
        for ri, d in enumerate(recs):
            for i, aa in enumerate(d["seq"]):
                if aa == "GLY": continue
                eaa = "CSS" if (aa == "CYS" and i in d["css"]) else aa
                for an, ar in zip(SC_ATOM_NAMES[aa], d[kf][i]):
                    M[ri, at_ix[(eaa, an)]] += float(ar)
        return M
    Md = _amat(dec_d, "fa")
    Mb0 = _amat(br_d, "f0"); Mbo = _amat(br_d, "fo"); Mbc = _amat(br_d, "fc")
    dMbo = Mbo - Mb0; dMbc = Mbc - Mb0
    sh_chk = {}
    for nnm, sf, tgt_k in (("shuffled_atom_null_A7_living", 1.0, "replace_allatom_A7_living"),
                           ("shuffled_atom_null_A7_living_at_gamma_eff_A3", g_e3 / g_a7, "replace_allatom_A7_living_at_gamma_eff_A3")):
        tw = p5_chk_specs[tgt_k][0]; wl = []; epr_l = []; cpr_l = []; nge_p = 0
        for sd in SHUFFLE_SEEDS_A7:
            rng = np.random.default_rng(sd); vp = rng.permutation(v_pos) * sf; de = Md @ vp; w = 0
            for pl in pairs.values():
                for ni, fi in pl:
                    if (dec_d[fi]["sc"] - dec_d[fi]["bur"] + float(de[fi])) > (dec_d[ni]["sc"] - dec_d[ni]["bur"] + float(de[ni])): w += 1
            wl.append(w)
            if w >= tw: nge_p += 1
            do = dMbo @ vp; dc = dMbc @ vp
            epr_l.append(float(fmean((br_d[k]["wo"] - br_d[k]["dbo"] + float(do[k])) - (br_d[k]["wc"] - br_d[k]["dbc"] + float(dc[k])) for k in range(len(br_d)) if br_d[k]["grp"] == "extended")))
            cpr_l.append(float(fmean((br_d[k]["wo"] - br_d[k]["dbo"] + float(do[k])) - (br_d[k]["wc"] - br_d[k]["dbc"] + float(dc[k])) for k in range(len(br_d)) if br_d[k]["grp"] == "compact")))
        _chk(fmean(wl), b3["phase5_arms"][nnm]["mean_wins"], f"P5 {nnm} mean_wins")
        _chk((nge_p + 1) / (len(wl) + 1), b3["phase5_arms"][nnm]["empirical_perm_p_one_sided"], f"P5 {nnm} perm p")
        _chk(fmean(epr_l), b3["phase5_arms"][nnm]["mean_ext_P_R"], f"P5 {nnm} ext_P_R")
        _chk(fmean(cpr_l), b3["phase5_arms"][nnm]["mean_cmp_P_R"], f"P5 {nnm} cmp_P_R")
        if sum(wl) != b3["phase5_arms"][nnm]["sum_wins"]:
            raise AssertionError(f"P5 {nnm} sum_wins mismatch")
        sh_chk[nnm] = (len(wl) * tw > sum(wl))

    a6_ref_arm = b3_a6["arms"]["replace_allatom_living"]
    anc_p5 = p5_chk_specs["stageA6_allatom_anchor"]
    a6_anc_err = max(
        abs(anc_p5[1] - float(a6_ref_arm["static_recognition"]["mean_gap"])),
        abs(anc_p5[3]["extended"] - float(a6_ref_arm["breathing_tug_of_war"]["extended"]["mean_P_R"])),
        abs(anc_p5[3]["compact"] - float(a6_ref_arm["breathing_tug_of_war"]["compact"]["mean_P_R"])),
    )
    a6_anc_disc = (anc_p5[0] == int(a6_ref_arm["static_recognition"]["wins_total"]) and anc_p5[2] == a6_ref_arm["static_recognition"]["decoys_below_native"])
    base_p5 = p5_chk_specs["baseline"]; prim_p5 = p5_chk_specs["replace_allatom_A7_living"]
    frz_p5 = p5_chk_specs["replace_allatom_A7_frozen_clr"]; resc_p5 = p5_chk_specs["replace_allatom_A7_living_at_gamma_eff_A3"]
    g3_chk = bool(
        a6_anc_err < 1e-11 and a6_anc_disc
        and prim_p5[0] >= 58 and all(v == 0 for v in prim_p5[2].values()) and sh_chk["shuffled_atom_null_A7_living"]
        and resc_p5[0] >= 58 and all(v == 0 for v in resc_p5[2].values()) and sh_chk["shuffled_atom_null_A7_living_at_gamma_eff_A3"]
        and (resc_p5[3]["extended"] - base_p5[3]["extended"]) > 0.50
        and resc_p5[3]["extended"] > resc_p5[3]["compact"]
        and abs(prim_p5[1] - frz_p5[1]) > 0.10
    )
    print(f"[check] Block 3A PASS (G3={g3_chk}, max_err={max_err:.2e})", file=sys.stderr, flush=True)

    # =========================================================================
    # Independent Block 3B Verification (All 33 PDBs / 2,588 non-GLY)
    # =========================================================================
    sc_rad = np.array([((3.0 * float(b4_a["species"][aa]["sasa_living"]["vdw_volume_A3"])) / (4.0 * math.pi)) ** (1.0 / 3.0) for aa in AA_ORDER_20], float)
    lp_data = REPO_ROOT / "experiments/lattice_physics/data"
    panel_specs = [
        ("panel_3pdb", lp_data / "pdb_rung30_v1", PANEL_3_PIDS, 54),
        ("panel_10pdb_a5", lp_data / "pdb_stageA5_globular_v1", PANEL_10_A5_PIDS, 698),
        ("panel_10pdb_a6", lp_data / "pdb_stageA6_blind10_v1", PANEL_10_A6_PIDS, 858),
        ("panel_10pdb_blind_a7", lp_data / "pdb_stageA7_blind10_v1", PANEL_10_A7_PIDS, 978),
    ]
    jobs = [{"pid": pid, "pdb_path": str(pdir / f"pdb_0000{pid}.pdb.gz"), "atom_arm": atom_arm, "rv_map": rv_map, "sc_rad": sc_rad.tolist()} for _, pdir, pids, _ in panel_specs for pid in pids]
    pdb_i: Dict[str, Any] = {}
    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        for pid, res in ex.map(_pdb_check_worker, jobs):
            pdb_i[pid] = res

    res_scales_i = {
        "h_A6_clipped": (h_a6, False), "h_A7_clipped_living": (ml_i["h_s"], False),
        "s_A7_signed_no_css": (ml_i["sdg_s"], False), "s_A7_signed_css": (ml_i["sdg_s"], True),
        "s_A7_sigma_css": (ml_i["ssig_s"], True), "s_A7_signed_css_planar": (modes_indep["planar"]["sdg_s"], True),
        "s_A7_signed_css_frozen_clr": (mf_i["sdg_s"], True), "s_A7_signed_css_qm_rigid": (ml_i["sdg_r"], True),
        "h_A3_vapor_water": (h_a3, False),
    }
    non_gly_types = [aa for aa in AA_ORDER_20 if aa != "GLY"] + ["CSS"]
    base_res_v = [float(ml_i["sdg_s"][t]) for t in non_gly_types]
    base_sig_v = [float(ml_i["sig_s"][aa][an]) for aa, an in all_at]

    pan_chk: Dict[str, Any] = {}
    for pname, _, pids, exp_n in panel_specs:
        ref_p = b3[pname]
        bc_a, br_a, bs_a, sc_a, sr_a, ss_a, aa_a, cc_a, cr_a = [], [], [], [], [], [], [], [], []
        for pid in pids:
            if pdb_i[pid]["n_non_gly"] != ref_p["by_pdb"][pid]["n_non_gly"]:
                raise AssertionError(f"Non-GLY count mismatch on {pid}")
            for r in pdb_i[pid]["residues"]:
                bc_a.append(r["burial_crystal"]); br_a.append(r["burial_rebuilt"]); bs_a.append(r["burial_sphere"])
                sc_a.append(r["sasa_self_crystal_A2"]); sr_a.append(r["sasa_self_rebuilt_A2"]); ss_a.append(r["r_tip_ang"])
                aa_a.append(r["aa"]); cc_a.append(r["is_css_crystal"]); cr_a.append(r["is_css_rebuilt"])
        if len(bc_a) != exp_n:
            raise AssertionError(f"{pname}: expected {exp_n} non-GLY, got {len(bc_a)}")
        frc, _ = safe_spearman_indep(br_a, bc_a); fsc, _ = safe_spearman_indep(bs_a, bc_a)
        _chk(frc, ref_p["burial_fidelity"]["rebuilt_vs_crystal_spearman_rho"], f"{pname} fid rc")
        _chk(fsc, ref_p["burial_fidelity"]["sphere_vs_crystal_spearman_rho"], f"{pname} fid sc")
        gm_c = {}
        for gm, bv, szv, cv in (("crystal_all_atom", bc_a, sc_a, cc_a), ("rebuilt_all_atom", br_a, sr_a, cr_a), ("single_sphere", bs_a, ss_a, cr_a)):
            sc_c = {}
            for snm, (wm, ucss) in res_scales_i.items():
                xs = [float(wm["CSS"] if (ucss and c) else wm[aa]) for aa, c in zip(aa_a, cv)]
                rh, _ = safe_spearman_indep(xs, bv)
                prh = partial_spearman_indep(np.asarray(xs), np.asarray(bv), np.asarray(szv))
                _chk(rh, ref_p["residue_level"][gm]["scales"][snm]["pooled_spearman_rho"], f"{pname} {gm} {snm} rho")
                _chk(prh, ref_p["residue_level"][gm]["scales"][snm]["pooled_partial_spearman_ctrl_size"], f"{pname} {gm} {snm} prho")
                bp_vals = [safe_spearman_indep(
                    [float(wm["CSS"] if (ucss and (r["is_css_crystal"] if gm == "crystal_all_atom" else r["is_css_rebuilt"])) else wm[r["aa"]]) for r in pdb_i[pid]["residues"]],
                    [r["burial_rebuilt"] if gm == "rebuilt_all_atom" else (r["burial_sphere"] if gm == "single_sphere" else r["burial_crystal"]) for r in pdb_i[pid]["residues"]]
                )[0] for pid in pids]
                bp_min = min(v for v in bp_vals if v is not None)
                _chk(bp_min, ref_p["residue_level"][gm]["scales"][snm]["min_pdb_rho"], f"{pname} {gm} {snm} min_pdb")
                sc_c[snm] = {"rho": rh, "prho": prh, "min_pdb": bp_min}
            obs = sc_c["s_A7_signed_css"]["rho"]; nge = 0
            for sd in SHUFFLE_SEEDS_A7:
                pmap = dict(zip(non_gly_types, np.random.default_rng(sd).permutation(base_res_v)))
                pr, _ = safe_spearman_indep([float(pmap["CSS"] if c else pmap[aa]) for aa, c in zip(aa_a, cv)], bv)
                if (pr or 0.0) >= obs - 1e-12: nge += 1
            pp = (nge + 1) / (len(SHUFFLE_SEEDS_A7) + 1)
            _chk(pp, ref_p["residue_level"][gm]["shuffled_s_A7_null"]["empirical_perm_p_one_sided"], f"{pname} {gm} perm p")
            gm_c[gm] = {"scales": sc_c, "perm_p": pp}

        # Per-atom + unconfounded depth-stratified null + fixed-chemistry/tie-corrected diagnostics
        depth_tiers = sorted({_TIER_TO_DEPTH[an[1]] for _, an in all_at})
        tier_ix = {d: [ix for ix, (_, an) in enumerate(all_at) if _TIER_TO_DEPTH[an[1]] == d] for d in depth_tiers}
        base_sig_arr = np.asarray(base_sig_v, float)
        TYR_RING = ("CG", "CD1", "CD2", "CE1", "CE2", "CZ"); LYS_STEM = ("CB", "CG", "CD", "CE")

        def _chk_paired(diffs: List[float], ref_blk: Dict[str, Any], tag: str):
            np_ = sum(1 for v in diffs if v > 1e-12); nn_ = sum(1 for v in diffs if v < -1e-12)
            nt_ = len(diffs) - np_ - nn_; nnt = np_ + nn_
            sp_ = float(binomtest(np_, nnt, 0.5, alternative="greater").pvalue) if nnt > 0 else 1.0
            if np_ != ref_blk["n_pos"] or nn_ != ref_blk["n_neg"] or nt_ != ref_blk["n_ties"]:
                raise AssertionError(f"Paired count mismatch on {tag}")
            _chk(float(fmean(diffs)) if diffs else 0.0, ref_blk["mean_diff"], f"{tag} mean_diff")
            _chk(sp_, ref_blk["sign_test_p_one_sided_excl_ties"], f"{tag} sign_p")

        pa_c = {}
        for gm, ak, ck in (("crystal_all_atom", "atoms_crystal", "is_css_crystal"), ("rebuilt_all_atom", "atoms_rebuilt", "is_css_rebuilt")):
            slv, sfv, srv, bv, dv, atv = [], [], [], [], [], []
            wdiffs, tdiffs, ldiffs, adiffs = [], [], [], []
            for pid in pids:
                for r in pdb_i[pid]["residues"]:
                    eaa = "CSS" if (r["aa"] == "CYS" and r[ck]) else r["aa"]
                    ap, po = [], []
                    bm: Dict[str, float] = {}
                    for at in r[ak]:
                        sv = float(ml_i["sig_s"][eaa][at["name"]])
                        bm[at["name"]] = at["burial"]
                        slv.append(sv); sfv.append(float(mf_i["sig_s"][eaa][at["name"]])); srv.append(float(ml_i["sig_r"][eaa][at["name"]]))
                        bv.append(at["burial"]); dv.append(at["depth"]); atv.append((eaa, at["name"]))
                        if sv > 0.0: ap.append(at["burial"])
                        elif sv < 0.0: po.append(at["burial"])
                    if ap and po: wdiffs.append(float(fmean(ap) - fmean(po)))
                    if eaa == "TYR": tdiffs.append(float(fmean(bm[a] for a in TYR_RING) - bm["OH"]))
                    elif eaa == "LYS": ldiffs.append(float(fmean(bm[a] for a in LYS_STEM) - bm["NZ"]))
                    elif eaa == "LEU": adiffs.append(float(fmean((bm["CB"], bm["CG"])) - fmean((bm["CD1"], bm["CD2"]))))
                    elif eaa == "ILE": adiffs.append(float(fmean((bm["CB"], bm["CG1"], bm["CG2"])) - bm["CD1"]))
                    elif eaa == "MET": adiffs.append(float(fmean((bm["CB"], bm["CG"])) - fmean((bm["SD"], bm["CE"]))))
            rl, _ = safe_spearman_indep(slv, bv); pl = partial_spearman_indep(np.asarray(slv), np.asarray(bv), np.asarray(dv))
            rf, _ = safe_spearman_indep(sfv, bv); rr, _ = safe_spearman_indep(srv, bv)
            _chk(rl, ref_p["per_atom_level"][gm]["living_sigma_spearman_rho"], f"{pname} {gm} atom rho")
            _chk(pl, ref_p["per_atom_level"][gm]["living_sigma_partial_ctrl_depth"], f"{pname} {gm} atom prho")
            _chk(rf, ref_p["per_atom_level"][gm]["frozen_sigma_spearman_rho"], f"{pname} {gm} frozen atom rho")
            _chk(rr, ref_p["per_atom_level"][gm]["rigid_sigma_spearman_rho"], f"{pname} {gm} rigid atom rho")
            nge_a = 0; nge_ds = 0
            for sd in SHUFFLE_SEEDS_A7:
                pm = dict(zip(all_at, np.random.default_rng(sd).permutation(base_sig_v)))
                pr, _ = safe_spearman_indep([float(pm[tp]) for tp in atv], bv)
                if (pr or 0.0) >= rl - 1e-12: nge_a += 1
                rng_ds = np.random.default_rng(sd); pv_ds = base_sig_arr.copy()
                for d in depth_tiers:
                    ixd = tier_ix[d]; pv_ds[ixd] = rng_ds.permutation(base_sig_arr[ixd])
                pm_ds = dict(zip(all_at, pv_ds))
                pr_ds, _ = safe_spearman_indep([float(pm_ds[tp]) for tp in atv], bv)
                if (pr_ds or 0.0) >= rl - 1e-12: nge_ds += 1
            ppa = (nge_a + 1) / (len(SHUFFLE_SEEDS_A7) + 1)
            ppds = (nge_ds + 1) / (len(SHUFFLE_SEEDS_A7) + 1)
            _chk(ppa, ref_p["per_atom_level"][gm]["shuffled_atom_type_null"]["empirical_perm_p_one_sided"], f"{pname} {gm} atom perm p")
            _chk(ppds, ref_p["per_atom_level"][gm]["depth_stratified_atom_type_null"]["empirical_perm_p_one_sided"], f"{pname} {gm} depth-strat perm p")
            wrd_r = ref_p["per_atom_level"][gm]["within_residue_diagnostics"]
            _chk_paired(wdiffs, wrd_r["sign_partitioned_all_amphipathic"], f"{pname} {gm} sign_part")
            _chk_paired(tdiffs, wrd_r["fixed_chemistry_tyr_ring_vs_oh"], f"{pname} {gm} tyr_fixed")
            _chk_paired(ldiffs, wrd_r["fixed_chemistry_lys_stem_vs_nz"], f"{pname} {gm} lys_fixed")
            _chk_paired(adiffs, wrd_r["all_apolar_depth_control_leu_ile_met"], f"{pname} {gm} apolar_ctrl")
            pa_c[gm] = {"rho": rl, "prho": pl, "perm_p": ppa, "ds_perm_p": ppds}
        pan_chk[pname] = {"fid_rc": frc, "fid_sc": fsc, "res": gm_c, "atom": pa_c}

    # Independent Gate G4a, G4b, G4c, G4 recomputation
    p6 = pan_chk["panel_10pdb_a6"]
    p6c = p6["res"]["crystal_all_atom"]["scales"]["s_A7_signed_css"]
    g4a_chk = bool(
        p6c["rho"] >= 0.45 and p6["res"]["crystal_all_atom"]["perm_p"] <= 0.01 and p6c["prho"] >= 0.35
        and p6c["rho"] > p6["res"]["crystal_all_atom"]["scales"]["h_A6_clipped"]["rho"]
        and p6c["rho"] > p6["res"]["single_sphere"]["scales"]["s_A7_signed_css"]["rho"]
        and p6c["min_pdb"] > 0.20
    )
    p7 = pan_chk["panel_10pdb_blind_a7"]
    p7c = p7["res"]["crystal_all_atom"]["scales"]["s_A7_signed_css"]
    p7r = p7["res"]["rebuilt_all_atom"]["scales"]["s_A7_signed_css"]
    p7s = p7["res"]["single_sphere"]["scales"]["s_A7_signed_css"]
    g4b_chk = bool(
        p7c["rho"] >= 0.45 and p7["res"]["crystal_all_atom"]["perm_p"] <= 0.01 and p7c["prho"] >= 0.35
        and p7c["rho"] > p7s["rho"] and p7r["rho"] > p7s["rho"]
        and p7c["rho"] > p7["res"]["crystal_all_atom"]["scales"]["h_A3_vapor_water"]["rho"]
        and p7["fid_rc"] >= 0.85 and p7["fid_rc"] > p7["fid_sc"] and p7c["min_pdb"] > 0.20
    )
    p7a = p7["atom"]["crystal_all_atom"]
    g4c_chk = bool(
        p7a["rho"] >= 0.35 and p7a["perm_p"] <= 0.01 and p7a["prho"] >= 0.30 and p7a["ds_perm_p"] <= 0.01
    )
    g4_chk = bool(g4a_chk and g4b_chk and g4c_chk)

    gs = summ["gates"]
    for k, v in (
        ("gate_G1_living_curved_clr_spheres_ode_immiscibility", g1_chk),
        ("gate_G2_living_vs_frozen_rw1988_and_per_atom_conservation", g2_chk),
        ("gate_G3_phase5_amphipathic_disulfide_living_clr", g3_chk),
        ("gate_G4a_stageA6_10pdb_signed_css_rescue", g4a_chk),
        ("gate_G4b_blind_stageA7_10pdb_residue_transfer", g4b_chk),
        ("gate_G4c_blind_stageA7_10pdb_per_atom_amphipathic", g4c_chk),
        ("gate_G4_protein_signed_amphipathic_transfer", g4_chk),
    ):
        if bool(gs[k]) != bool(v):
            raise AssertionError(f"Gate mismatch on {k}: summary={gs[k]}, checker={v}")

    print(
        f"CHECK PASS: Stage A.7 fully verified (55 upstream pins, 30 Lean axioms, 24 molecules, "
        f"144 Phase 5 decoys + 75x3 breathing + 12 arms, 33 PDBs / 2,588 non-GLY, "
        f"max_err={max_err:.3e} < 1e-11, git_dirty={src['git']['dirty']}, "
        f"G1={g1_chk}, G2={g2_chk}, G3={g3_chk}, G4={g4_chk} [G4a={g4a_chk}, G4b={g4b_chk}, G4c={g4c_chk}])."
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Standalone zero-repo-physics-import verifier for Rung 31 Stage A.7")
    ap.add_argument("audit_dir", type=Path)
    ap.add_argument("--allow-dirty", action="store_true")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 4))
    args = ap.parse_args()
    verify_audit_dir(args.audit_dir, allow_dirty=args.allow_dirty, max_workers=args.workers)


if __name__ == "__main__":
    main()

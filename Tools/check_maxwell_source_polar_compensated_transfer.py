#!/usr/bin/env python3
"""100% standalone independent verifier for Rung 31 Stage A.8
(Maxwell Boundary-Stress Solute-Source Partitioning & Living CliffordCLR
 Internal Polar Compensation).

ZERO imports from Tools/* or experiments/*. Independently recomputes and verifies
(< 1e-11) every decision-bearing scientific quantity from raw pinned inputs:
  1. All 70 immutable upstream pins, all 76 manifested files on disk, pre_run_bundle_sha256,
     clean Git status (`git.dirty == False` unless `--allow-dirty`), all 5 sealed JSON +
     SHA-256 sidecars, and `axioms.txt` (43 pure Lean 4 theorems, 0 sorryAx).
  2. Block 1: independent curved-CLR sphere sweep, RK4 at R=4.0 A, 2-solvent H2O/C6H12 anchor,
     living vs frozen CliffordCLR H-bond phase-transition sweeps (`s_crit = 0.80`), RK4 ODE at
     `s = 0.90` and `s = 0.75`, and compensated polar energy boundary/union checks.
  3. Block 2: independent exact Minkowski (A_i, H_i), 2048-ray TT-vdW, watertight SES &
     oil SAS, IEF-PCM Q_rf_au, Maxwell-inspired squared surface-charge density `q_ind^2 / W`,
     local `|E_I(r_t)|^2` solute-group attribution using sealed Stage A `q_lowdin`, hydrogen
     folding, symmetry-orbit averaging (both `sigma_a` and orbit-mean `dG_a`),
     `E(3) + reflection` invariance on 6 E3_SPECIES, and 5/5 amphipathic & CSS checks.
  4. Block 3A: independent Phase 5 side-chain builder/packer, backbone disulfide detector,
     per-atom SASA, living/frozen/same-pol/apolar-ctrl polar satisfaction, all 14 Phase 5
     arms, separate Stage A.7 H1/H2 anchors, and all 3 x 200-seed 89-atom-type shuffles (`3601..3800`).
  5. Block 3B: independent PDB parsing, SASA, protein-blocked living/frozen/pure-only/apolar-ctrl
     polar validation, residue & per-atom correlations, and depth-stratified 200-seed nulls
     across all 5 disjoint panels (43 PDBs, 3,565 non-GLY).
  6. Independent Gate G1, G2, G3a, G3b, G3, G4a, G4b, G4c, G4 recomputation.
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
from scipy.stats import binomtest, mannwhitneyu, rankdata, spearmanr

REPO_ROOT = Path(__file__).resolve().parent.parent
BOHR_TO_ANG = 0.529177210903
HA_TO_KCAL = 627.5094740631
KCAL_A2_TO_MN_M = 694.77
AA_ORDER_20 = [
    "ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS", "LEU",
    "MET", "ASN", "PRO", "GLN", "ARG", "SER", "THR", "VAL", "TRP", "TYR",
]
AA_TO_CODE = {aa: idx for idx, aa in enumerate(AA_ORDER_20)}
SHUFFLE_SEEDS_A8 = list(range(3601, 3801))
PANEL_3_PIDS = ("1le1", "1l2y", "1fsd")
PANEL_10_A5_PIDS = ("1bta", "1enh", "1mjc", "1r69", "1ris", "1shg", "1tit", "1ubq", "2abd", "2ci2")
PANEL_10_A6_PIDS = ("1acf", "1bdd", "1fex", "1hoe", "1k85", "1lz1", "1pou", "1vcc", "1wit", "2rn2")
PANEL_10_A7_PIDS = ("1aps", "1e2b", "1hka", "1ifb", "1imq", "1k0s", "1kf5", "1nkl", "1uoy", "4pti")
PANEL_10_A8_PIDS = ("1hcd", "1i2t", "1jli", "1pba", "1t2i", "1ten", "2chf", "2hqi", "2lzm", "2vik")
E3_SPECIES = ("ALA", "PHE", "TRP", "ASN", "LYS", "ASP")
DISULFIDE_SG_CUT = 2.50
DISULFIDE_CB_CUT = 4.80

RW1988_NEUTRAL14_KCAL: Dict[str, float] = {
    "ALA": 1.81, "VAL": 4.04, "LEU": 4.92, "ILE": 4.92,
    "PHE": 2.98, "MET": 2.35, "TRP": 2.33, "CYS": 1.28,
    "TYR": -0.14,
    "THR": -2.57, "SER": -3.40, "HIS": -4.66, "GLN": -5.54, "ASN": -6.64,
}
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
    "ALA": ("CB",), "ARG": ("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
    "ASN": ("CB", "CG", "OD1", "ND2"), "ASP": ("CB", "CG", "OD1", "OD2"),
    "CSS": ("CB", "SG", "SG", "CB"), "CYS": ("CB", "SG"),
    "GLN": ("CB", "CG", "CD", "OE1", "NE2"), "GLU": ("CB", "CG", "CD", "OE1", "OE2"),
    "HIS": ("CG", "CD2", "NE2", "CE1", "ND1", "CB"), "ILE": ("CG2", "CB", "CG1", "CD1"),
    "LEU": ("CG", "CB", "CD1", "CD2"), "LYS": ("CB", "CG", "CD", "CE", "NZ"),
    "MET": ("CE", "SD", "CG", "CB"), "PHE": ("CG", "CD1", "CE1", "CZ", "CE2", "CD2", "CB"),
    "SER": ("CB", "OG"), "THR": ("CG2", "CB", "OG1"),
    "TRP": ("CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3", "CG", "CD1", "NE1", "CB"),
    "TYR": ("CG", "CD1", "CE1", "CZ", "CE2", "CD2", "CB", "OH"), "VAL": ("CG1", "CB", "CG2"),
}
SYMMETRY_ORBITS: Dict[str, Tuple[Tuple[str, ...], ...]] = {
    "ALA": (("CB",),), "ARG": (("CB",), ("CG",), ("CD",), ("NE",), ("CZ",), ("NH1", "NH2")),
    "ASN": (("CB",), ("CG",), ("OD1",), ("ND2",)), "ASP": (("CB",), ("CG",), ("OD1", "OD2")),
    "CSS": (("CB",), ("SG",)), "CYS": (("CB",), ("SG",)),
    "GLN": (("CB",), ("CG",), ("CD",), ("OE1",), ("NE2",)), "GLU": (("CB",), ("CG",), ("CD",), ("OE1", "OE2")),
    "HIS": (("CB",), ("CG",), ("ND1",), ("CE1",), ("NE2",), ("CD2",)),
    "ILE": (("CB", "CG1"), ("CG2", "CD1")), "LEU": (("CG",), ("CB", "CD1", "CD2")),
    "LYS": (("CB",), ("CG",), ("CD",), ("CE",), ("NZ",)), "MET": (("CB",), ("CG",), ("SD",), ("CE",)),
    "PHE": (("CB",), ("CG",), ("CD1", "CD2"), ("CE1", "CE2"), ("CZ",)), "PRO": (("CB", "CG", "CD"),),
    "SER": (("CB",), ("OG",)), "THR": (("CB",), ("OG1",), ("CG2",)),
    "TRP": (("CB",), ("CG",), ("CD1",), ("NE1",), ("CE2",), ("CD2",), ("CZ2",), ("CH2",), ("CZ3",), ("CE3",)),
    "TYR": (("CB",), ("CG",), ("CD1", "CD2"), ("CE1", "CE2"), ("CZ",), ("OH",)),
    "VAL": (("CB",), ("CG1", "CG2")),
}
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
IONIC_SC_ATOMS = {
    ("LYS", "NZ"), ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"),
    ("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2"),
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



# =============================================================================
# Stage A.8 Standalone Independent Physics: Maxwell Stress+E2 & Living CLR H-Bond
# =============================================================================

# Aliases for off-panel test parity
solve_clr_eq = solve_clr_eq_indep
exact_per_atom_minkowski_A_H = per_atom_minkowski_indep


def rk4_water_clr(k0: float, c_eff: float, lam: float, r: float = 6.0, dt: float = 0.5, steps: int = 1200) -> Dict[str, float]:
    return rk4_clr_indep(k0, c_eff, lam, r, dt=dt, steps=steps)


def build_ses_with_owners(C: np.ndarray, R: np.ndarray, rp: float, chg_xyz: Optional[np.ndarray] = None, n_pts: int = 194):
    assert n_pts == 194
    return build_ses_owners_indep(C, R, rp, Xq=chg_xyz)


def build_iefpcm_operator(P: np.ndarray, N: np.ndarray, W: np.ndarray, eps: float) -> Dict[str, Any]:
    Q_au = build_ief_op_indep(P, N, W, eps)
    return {"Q_rf_au": Q_au, "Q_rf_ang": Q_au * BOHR_TO_ANG}


def cosine_solvent_switch(d: float, d_lo: float, d_hi: float) -> float:
    if d <= d_lo:
        return 1.0
    if d >= d_hi:
        return 0.0
    return 0.5 * (1.0 + math.cos(math.pi * (d - d_lo) / (d_hi - d_lo)))


def clr_hbond_satisfaction(s: float, r_bulk: float, c_bulk: float, k_bulk: float, v_bulk: float, mode: str = "living") -> float:
    if s <= 0.0:
        return 0.0
    c_loc = c_bulk * float(s)
    k_val = solve_clr_eq_indep(c_loc, r_bulk) if mode == "living" else float(k_bulk)
    v_loc = clr_V_indep(k_val, c_loc, r_bulk)
    if v_loc >= 0.0:
        return 0.0
    return max(0.0, min(1.0, v_loc / v_bulk))


def maxwell_stress_tessera_energy(g_tot: float, q_ind: np.ndarray, W: np.ndarray) -> np.ndarray:
    w = (q_ind * q_ind) / W
    ws = float(np.sum(w))
    if ws <= 1e-30:
        return np.full(len(W), float(g_tot) / float(len(W)), dtype=np.float64)
    return float(g_tot) * (w / ws)


def attribute_tessera_energy_to_solute_groups(
    P: np.ndarray, g_tess: np.ndarray, xyz: np.ndarray, q_low: np.ndarray, groups: Sequence[Sequence[int]]
) -> np.ndarray:
    ng = len(groups)
    if ng == 0:
        return np.zeros(0, dtype=np.float64)
    diff = P[:, None, :] - xyz[None, :, :]
    r2 = np.sum(diff * diff, axis=-1)
    r3 = r2 * np.sqrt(np.maximum(r2, 1e-24))
    E_at = (q_low[None, :, None] / r3[:, :, None]) * diff
    E2 = np.zeros((len(P), ng), dtype=np.float64)
    for k, grp in enumerate(groups):
        Eg = np.sum(E_at[:, grp, :], axis=1)
        E2[:, k] = np.sum(Eg * Eg, axis=-1)
    den = np.sum(E2, axis=1, keepdims=True)
    frac = np.where(den > 1e-30, E2 / np.maximum(den, 1e-30), 1.0 / float(ng))
    return np.asarray(g_tess @ frac, dtype=np.float64)


def polar_roles_indep(eff_aa: str, an: str) -> Tuple[bool, bool]:
    return ((eff_aa, an) in POLAR_SC_DONORS), ((eff_aa, an) in POLAR_SC_ACCEPTORS)


def compute_polar_satisfaction_profiles(
    seq_names: Sequence[str], bb_arr: np.ndarray, sc_named, css_set: set,
    el_by_sym: Dict[str, Dict[str, Any]], r_w: float,
    r_bulk: float, c_bulk: float, k_bulk: float, v_bulk: float,
) -> Dict[str, List[List[float]]]:
    rv_el = {s: float(el_by_sym[s]["R_vdW_ang"]) for s in ("C", "N", "O", "S")}
    partners = []
    for i, aa in enumerate(seq_names):
        eff = "CSS" if (aa == "CYS" and i in css_set) else aa
        if aa != "PRO":
            partners.append((i, bb_arr[i, 0], rv_el["N"], True, False, True, False, False))
        partners.append((i, bb_arr[i, 1], rv_el["C"], False, False, False, False, True))
        partners.append((i, bb_arr[i, 2], rv_el["C"], False, False, False, False, True))
        partners.append((i, bb_arr[i, 3], rv_el["O"], False, True, False, True, False))
        for an, el, pt in sc_named[i]:
            d, a = polar_roles_indep(eff, an)
            partners.append((i, pt, rv_el[el], d, a, bool(d and not a), bool(a and not d), bool(el == "C")))
    p_res = np.array([x[0] for x in partners], dtype=np.int32)
    p_xyz = np.asarray([x[1] for x in partners], dtype=np.float64)
    p_rv = np.array([x[2] for x in partners], dtype=np.float64)
    p_d = np.array([x[3] for x in partners], dtype=bool)
    p_a = np.array([x[4] for x in partners], dtype=bool)
    p_pd = np.array([x[5] for x in partners], dtype=bool)
    p_pa = np.array([x[6] for x in partners], dtype=bool)
    p_am = p_d & p_a
    p_c = np.array([x[7] for x in partners], dtype=bool)

    two_rw = 2.0 * float(r_w)
    s_crit = 4.0 / (r_bulk * c_bulk)
    u_crit = math.acos(max(-1.0, min(1.0, 2.0 * s_crit - 1.0))) / math.pi

    out_l, out_f, out_sp, out_pc, out_ps, out_ap = [], [], [], [], [], []
    for i, aa in enumerate(seq_names):
        eff = "CSS" if (aa == "CYS" and i in css_set) else aa
        lr, fr, spr, pcr, psr, apr = [], [], [], [], [], []
        ns = (p_res != i)
        for an, el, pt in sc_named[i]:
            is_d, is_a = polar_roles_indep(eff, an)
            if not (is_d or is_a):
                lr.append(0.0); fr.append(0.0); spr.append(0.0)
                pcr.append(0.0); psr.append(0.0); apr.append(0.0)
                continue
            ra = rv_el[el]
            dists = np.linalg.norm(p_xyz - pt[None, :], axis=1)
            d_lo = ra + p_rv
            near = ns & (dists < d_lo + two_rw * u_crit + 1e-9)

            pl = 1.0; pf = 1.0
            for idx in np.flatnonzero(near & ((is_d & p_a) | (is_a & p_d))):
                sv = cosine_solvent_switch(float(dists[idx]), float(d_lo[idx]), float(d_lo[idx] + two_rw))
                pl *= (1.0 - clr_hbond_satisfaction(sv, r_bulk, c_bulk, k_bulk, v_bulk, "living"))
                pf *= (1.0 - clr_hbond_satisfaction(sv, r_bulk, c_bulk, k_bulk, v_bulk, "frozen"))
            lr.append(1.0 - pl); fr.append(1.0 - pf)

            pd, pa = bool(is_d and not is_a), bool(is_a and not is_d)
            if pd or pa:
                psp = 1.0
                for idx in np.flatnonzero(near & ((pd & (p_pd | p_am)) | (pa & (p_pa | p_am)))):
                    sv = cosine_solvent_switch(float(dists[idx]), float(d_lo[idx]), float(d_lo[idx] + two_rw))
                    psp *= (1.0 - clr_hbond_satisfaction(sv, r_bulk, c_bulk, k_bulk, v_bulk, "living"))
                spr.append(1.0 - psp)

                ppc = 1.0
                for idx in np.flatnonzero(near & ((pd & p_pa) | (pa & p_pd))):
                    sv = cosine_solvent_switch(float(dists[idx]), float(d_lo[idx]), float(d_lo[idx] + two_rw))
                    ppc *= (1.0 - clr_hbond_satisfaction(sv, r_bulk, c_bulk, k_bulk, v_bulk, "living"))
                pcr.append(1.0 - ppc)

                pps = 1.0
                for idx in np.flatnonzero(near & ((pd & p_pd) | (pa & p_pa))):
                    sv = cosine_solvent_switch(float(dists[idx]), float(d_lo[idx]), float(d_lo[idx] + two_rw))
                    pps *= (1.0 - clr_hbond_satisfaction(sv, r_bulk, c_bulk, k_bulk, v_bulk, "living"))
                psr.append(1.0 - pps)
            else:
                spr.append(lr[-1]); pcr.append(0.0); psr.append(0.0)

            pap = 1.0
            for idx in np.flatnonzero(near & p_c):
                sv = cosine_solvent_switch(float(dists[idx]), float(d_lo[idx]), float(d_lo[idx] + two_rw))
                pap *= (1.0 - clr_hbond_satisfaction(sv, r_bulk, c_bulk, k_bulk, v_bulk, "living"))
            apr.append(1.0 - pap)
        out_l.append(lr); out_f.append(fr); out_sp.append(spr)
        out_pc.append(pcr); out_ps.append(psr); out_ap.append(apr)
    return {
        "living": out_l, "frozen": out_f, "same_pol": out_sp,
        "pure_comp": out_pc, "pure_same_pol": out_ps, "apolar_ctrl": out_ap,
        "partner_pool_counts": {
            "n_pure_donors": int(np.sum(p_pd)),
            "n_pure_acceptors": int(np.sum(p_pa)),
            "n_amphiprotic": int(np.sum(p_am)),
            "n_carbons": int(np.sum(p_c)),
        },
    }


def exact_signflip_p_greater_indep(vals: Sequence[float]) -> float:
    arr = [float(v) for v in vals]
    n = len(arr)
    if n == 0:
        return 1.0
    obs = sum(arr)
    nge = sum(1 for signs in itertools.product((-1.0, 1.0), repeat=n)
              if sum(s * v for s, v in zip(signs, arr)) >= obs - 1e-12)
    return float(nge / (2 ** n))


def eval_fold_delta_compensated(
    seq_names: Sequence[str], folded_a, self_a, css_set: set,
    sigma_table: Dict[str, Dict[str, float]], sat_profile=None, scale_factor: float = 1.0,
) -> float:
    tot = 0.0
    for i, aa in enumerate(seq_names):
        if aa == "GLY":
            continue
        eff = "CSS" if (aa == "CYS" and i in css_set) else aa
        smap = sigma_table[eff]
        si = sat_profile[i] if sat_profile is not None else None
        for k, (an, af, aself) in enumerate(zip(SC_ATOM_NAMES[aa], folded_a[i], self_a[i])):
            ab = max(0.0, float(aself) - float(af))
            sig = float(smap[an])
            if sig >= 0.0:
                tot -= scale_factor * sig * ab
            else:
                iv = float(si[k]) if si is not None else 0.0
                tot += scale_factor * (-sig) * (1.0 - iv) * ab
    return float(tot)


def _acc_owners(vals: np.ndarray, owners: Sequence[Tuple[int, ...]], n_at: int) -> np.ndarray:
    out = np.zeros(n_at, dtype=np.float64)
    for m, own in enumerate(owners):
        sh = float(vals[m]) / float(len(own))
        for ix in own:
            out[ix] += sh
    return out


def _check_b2_worker(job: Dict[str, Any]) -> Tuple[str, Dict[str, Any]]:
    sp = job["sp"]; elems = job["symbols"]; xyz = np.asarray(job["xyz_ang"], dtype=np.float64)
    q_low = np.asarray(job["q_lowdin"], dtype=np.float64)
    el_liv = job["el_liv"]; a3_arm = job["a3_arm"]; a4_arm = job["a4_arm"]
    rho_tet = float(job["rho_tet"]); r_oo = float(job["r_oo"]); gamma_cp = float(job["gamma_cp"])
    r_bulk, c_bulk, k_bulk, v_bulk = float(job["r_bulk"]), float(job["c_bulk"]), float(job["k_bulk"]), float(job["v_bulk"])

    r_w = float(a3_arm["R_w_vdW_ang"]); eps_w = float(a3_arm["eps_w_tet"])
    r_c = float(a4_arm["R_C_vdW_ang"]); eos_o = a4_arm["eos_primary"]; eps_o = float(eos_o["eps_oil"])
    f_rel = float(a4_arm["f_rel_covalent_contraction"])
    c0_w, c1_w = float(a3_arm["rspt_c0_kcal"]), float(a3_arm["rspt_c1_kcal_per_A"])
    c0_o, c1_o, g_o = float(eos_o["spt_c0_oil_kcal"]), float(eos_o["spt_c1_oil_kcal_per_A"]), float(eos_o["gamma_oil_SPT_kcal_per_A2"])
    rho_ch2 = float(eos_o["rho_CH2_A_inv3"])
    rv = np.array([float(el_liv[s]["R_vdW_ang"]) for s in elems], dtype=np.float64)
    n_at = len(elems)

    A_i, H_i = per_atom_minkowski_indep(xyz, rv)
    a_vdw = float(np.sum(A_i)); chi = exact_euler_indep(xyz, rv)
    As_i, Hs_i = per_atom_minkowski_indep(xyz, rv + r_w)
    r_eff_w = float(np.sum(As_i) / np.sum(Hs_i))

    vdw_w = np.zeros(n_at); vdw_o = np.zeros(n_at)
    for i, s in enumerate(elems):
        po, ph = a3_arm["tt_pair_force_balance"][f"{s}-O"], a3_arm["tt_pair_force_balance"][f"{s}-H"]
        ido, idh, iro, irh = ray_tt_indep(xyz, rv + r_w, i, po["b_ang_inv"], ph["b_ang_inv"])
        vdw_w[i] = -rho_tet * (po["C6_kcal_A6"] * ido + 2.0 * ph["C6_kcal_A6"] * idh) + rho_tet * (po["A_kcal"] * iro + 2.0 * ph["A_kcal"] * irh)
        pc, pho = a4_arm["tt_oil_pair_force_balance"][f"{s}-C"], a4_arm["tt_oil_pair_force_balance"][f"{s}-H"]
        idc, idho, irc, irho = ray_tt_indep(xyz, rv + r_c, i, pc["b_ang_inv"], pho["b_ang_inv"])
        vdw_o[i] = -rho_ch2 * f_rel * (pc["C6_kcal_A6"] * idc + 2.0 * pho["C6_kcal_A6"] * idho) + rho_ch2 * f_rel * (pc["A_kcal"] * irc + 2.0 * pho["A_kcal"] * irho)

    hidx = [i for i, s in enumerate(elems) if s != "H"]
    if hidx:
        hpar = {}
        for i, s in enumerate(elems):
            if s == "H":
                ds = [float(np.linalg.norm(xyz[i] - xyz[h])) for h in hidx]
                pl = int(np.argmin(ds))
                assert ds[pl] < (1.50 if elems[hidx[pl]] == "S" else 1.25)
                hpar[i] = pl
        groups = [[hi] + [i for i, p in hpar.items() if p == k] for k, hi in enumerate(hidx)]
        A_h, _ = per_atom_minkowski_indep(xyz[hidx], rv[hidx] + r_w)
    else:
        groups = []; A_h = np.zeros(0)

    Pw, Nw, Ww, own_w = build_ses_owners_indep(xyz, rv, r_w, Xq=xyz)
    Qw = build_ief_op_indep(Pw, Nw, Ww, eps_w)
    Po, No, Wo, own_o = build_union_surface_owners_indep(xyz, rv + r_c, Xq=xyz)
    Qo = build_ief_op_indep(Po, No, Wo, eps_o)
    phi_w = np.asarray(job["Phi_sol_w"], dtype=np.float64); phi_o = np.asarray(job["Phi_sol_o"], dtype=np.float64)
    gw_ref = float(job["G_QM_SCRF_w"]); go_ref = float(job["G_QM_SCRF_o"])
    qw = Qw @ phi_w; qo = Qo @ phi_o
    grf_w_t = 0.5 * phi_w * qw * HA_TO_KCAL; grf_o_t = 0.5 * phi_o * qo * HA_TO_KCAL
    lam_w = (gw_ref / float(np.sum(grf_w_t))) if abs(float(np.sum(grf_w_t))) > 1e-15 else 1.0
    lam_o = (go_ref / float(np.sum(grf_o_t))) if abs(float(np.sum(grf_o_t))) > 1e-15 else 1.0

    gt_max_w = maxwell_stress_tessera_energy(gw_ref, qw, Ww)
    gt_max_o = maxwell_stress_tessera_energy(go_ref, qo, Wo)

    def _fold(arr):
        return np.array([float(np.sum(arr[g])) for g in groups], dtype=np.float64) if groups else np.zeros(0)

    ew = {
        "A7_tess": _fold(_acc_owners(lam_w * grf_w_t, own_w, n_at)),
        "MaxStress_tess": _fold(_acc_owners(gt_max_w, own_w, n_at)),
        "MaxStress_E2": attribute_tessera_energy_to_solute_groups(Pw, gt_max_w, xyz, q_low, groups),
    }
    eo = {
        "A7_tess": _fold(_acc_owners(lam_o * grf_o_t, own_o, n_at)),
        "MaxStress_tess": _fold(_acc_owners(gt_max_o, own_o, n_at)),
        "MaxStress_E2": attribute_tessera_energy_to_solute_groups(Po, gt_max_o, xyz, q_low, groups),
    }
    wc_o = c0_o * float(chi) * (A_i / a_vdw) + c1_o * H_i + g_o * A_i
    modes = {}
    for mode in ("living", "planar", "frozen"):
        cm = curved_clr_indep(r_eff_w, r_oo, gamma_cp, r_bulk, c_bulk, k_bulk, v_bulk, mode)
        wc_w = c0_w * float(chi) * (A_i / a_vdw) + c1_w * H_i + cm["gamma_kcal_per_A2"] * A_i
        np_g = _fold((wc_w + vdw_w) - (wc_o + vdw_o))
        dg_mol = float(np.sum(wc_w) + np.sum(vdw_w) + gw_ref - (np.sum(wc_o) + np.sum(vdw_o) + go_ref))
        modes[mode] = {
            "dG": dg_mol,
            "by_method": {m: (np_g + (ew[m] - eo[m])).tolist() for m in ("A7_tess", "MaxStress_tess", "MaxStress_E2")},
        }
    return sp, {
        "heavy_indices": hidx, "A_h": A_h.tolist(), "A_h_tot": float(np.sum(A_h)),
        "max_ew_e2": float(np.max(ew["MaxStress_E2"])) if groups else 0.0,
        "max_eo_e2": float(np.max(eo["MaxStress_E2"])) if groups else 0.0,
        "modes": modes,
    }


def _check_pdb_worker_a8(job: Dict[str, Any]) -> Tuple[str, Dict[str, Any]]:
    pid, base = _pdb_check_worker(job)
    _, seq_n, _, bb, sc_cry = parse_pdb_named_indep(Path(job["pdb_path"]))
    css_c = {idx for i, j, _ in detect_css_crystal_indep(seq_n, sc_cry) for idx in (i, j)}
    sat_c = compute_polar_satisfaction_profiles(
        seq_n, bb, sc_cry, css_c, job["el_by_sym"], float(job["r_w"]),
        float(job["r_bulk"]), float(job["c_bulk"]), float(job["k_bulk"]), float(job["v_bulk"]),
    )
    ng_idx = [i for i, aa in enumerate(seq_n) if aa != "GLY"]
    for rr, ir in zip(base["residues"], ng_idx):
        for k, at in enumerate(rr["atoms_crystal"]):
            at["I_living"] = sat_c["living"][ir][k]
            at["I_frozen"] = sat_c["frozen"][ir][k]
            at["I_same_pol"] = sat_c["same_pol"][ir][k]
            at["I_pure_comp"] = sat_c["pure_comp"][ir][k]
            at["I_pure_same_pol"] = sat_c["pure_same_pol"][ir][k]
            at["I_apolar_ctrl"] = sat_c["apolar_ctrl"][ir][k]
    base["partner_pool_counts"] = sat_c["partner_pool_counts"]
    return pid, base


def verify_audit_dir(audit_dir: Path, allow_dirty: bool = False, max_workers: int = 8) -> None:
    audit_dir = audit_dir.resolve()
    max_err = 0.0
    def chk_close(a: float, b: float, tol: float = 1e-11, label: str = "") -> None:
        nonlocal max_err
        max_err = max(max_err, close(a, b, tol=tol, label=label))

    # 1. Verify all 5 sealed JSONs + .sha256 sidecars + source manifest + 70 pins + Lean axioms
    names = [
        "source.json", "block1_living_clr_hbond.json",
        "block2_maxwell_source_aa.json", "block3_compensated_protein_transfer.json", "summary.json",
    ]
    loaded = {}
    for nm in names:
        fp = audit_dir / nm
        sp = audit_dir / f"{nm}.sha256"
        assert fp.exists() and sp.exists(), f"Missing {nm} or sidecar"
        dig = sha256_file(fp)
        assert sp.read_text(encoding="utf-8").strip().split()[0] == dig, f"SHA mismatch on {nm}"
        loaded[nm] = json.loads(fp.read_text(encoding="utf-8"))

    src = loaded["source.json"]
    b1 = loaded["block1_living_clr_hbond.json"]
    b2 = loaded["block2_maxwell_source_aa.json"]
    b3 = loaded["block3_compensated_protein_transfer.json"]
    su = loaded["summary.json"]

    if not allow_dirty:
        assert src["git"]["dirty"] is False, "Confirmatory run must have git.dirty == False"
    for rel, exp in UPSTREAM_PINS.items():
        assert sha256_file(REPO_ROOT / rel) == exp, f"Upstream pin mismatch: {rel}"
        assert src["manifest"].get(rel) == exp, f"Manifest pin mismatch: {rel}"
    for rel, exp in src["manifest"].items():
        assert sha256_file(REPO_ROOT / rel) == exp, f"Manifest disk mismatch: {rel}"
    recomp_bundle = sha256_bytes((json.dumps(src["manifest"], indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8"))
    assert src["pre_run_bundle_sha256"] == recomp_bundle == su["pre_run_bundle_sha256"]

    ax_path = audit_dir / "axioms.txt"
    assert ax_path.exists(), f"Missing axioms.txt in {audit_dir}"
    assert sha256_file(ax_path) == src["manifest"]["docs/audits/maxwell-source-polar-compensated-transfer/axioms.txt"], "axioms.txt digest mismatch"
    ax_txt = ax_path.read_text(encoding="utf-8")
    assert "sorryAx" not in ax_txt and "error:" not in ax_txt and "warning:" not in ax_txt
    thms = [l for l in ax_txt.splitlines() if "depends on axioms" in l or "does not depend on any axioms" in l]
    assert len(thms) == 43, f"Expected 43 Lean theorems, found {len(thms)}"
    for l in thms:
        if "depends on axioms:" in l:
            body = l.split("[", 1)[1].rsplit("]", 1)[0]
            for tok in body.split(","):
                t = tok.strip()
                assert (not t) or t in ("propext", "Classical.choice", "Quot.sound"), f"Non-pure axiom: {t}"

    # Load raw pinned upstream inputs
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
    b1_a7 = json.loads((REPO_ROOT / "docs/audits/signed-amphipathic-living-transfer/block1_living_curved_clr.json").read_text(encoding="utf-8"))
    b2_a7 = json.loads((REPO_ROOT / "docs/audits/signed-amphipathic-living-transfer/block2_amphipathic_clr_aa.json").read_text(encoding="utf-8"))
    b3_a7 = json.loads((REPO_ROOT / "docs/audits/signed-amphipathic-living-transfer/block3_signed_protein_transfer.json").read_text(encoding="utf-8"))

    atom_arm = b1_a["arms"]["living"]
    el_liv = {v["symbol"]: v for v in atom_arm["elements"].values()}
    a3_arm = b1_a3["by_arm"]["living"]; a4_arm = b1_a4["by_arm"]["living"]
    r_w = float(a3_arm["R_w_vdW_ang"]); r_oo = float(b1_a3["R_OO_polished_ang"])
    gamma_cp = float(b1_a3["gamma_CP_kcal_per_A2"]); rho_tet = float(b1_a3["rho_tet_A_inv3"])
    cw = b1_a3["living_water_clr_CP"]
    r_b, c_b, k_b, v_b, lam_w = float(cw["r_bulk"]), float(cw["c_bulk"]), float(cw["K_bulk"]), float(cw["V_bulk"]), float(cw["Lambda_w_CP_kcal"])

    # 2. Block 1 independent verification (exact Stage A.7 curved cavity + 2-solvent + living/frozen H-bond + RK4 + G1)
    # 2a. Independent curved-CLR sphere sweep, RK4 at R = 4.0 A, and 2-solvent H2O/C6H12 against sealed Stage A.7 Block 1
    c0_w = float(a3_arm["rspt_c0_kcal"]); c1_w = float(a3_arm["rspt_c1_kcal_per_A"])
    b1_a7_err = 0.0
    for row_a7 in b1_a7["sphere_sweep"]:
        r0 = float(row_a7["R0_vdW_ang"]); r_sas = r0 + r_w
        Ai_s, Hi_s = per_atom_minkowski_indep(np.array([[0.0, 0.0, 0.0]]), np.array([r_sas]))
        r_eff = float(Ai_s[0] / Hi_s[0])
        cm_l = curved_clr_indep(r_eff, r_oo, gamma_cp, r_b, c_b, k_b, v_b, "living")
        b1_a7_err = max(b1_a7_err, abs(cm_l["gamma_kcal_per_A2"] - float(row_a7["living"]["gamma_kcal_per_A2"])))
    liv_r4 = curved_clr_indep(4.0, r_oo, gamma_cp, r_b, c_b, k_b, v_b, "living")
    ode_r4 = rk4_clr_indep(k_b, liv_r4["c_local"], lam_w, r_b, dt=0.5, steps=1200)
    b1_a7_err = max(b1_a7_err, abs(ode_r4["k_end"] - float(b1_a7["rk4_molecular_curvature_ode"]["k_end"])))

    w_xyz = np.asarray(b2_a["monomer"]["xyz_ang"], float)
    w_rv = np.array([float(el_liv[s]["R_vdW_ang"]) for s in ("O", "H", "H")], float)
    c_els, c_xyz = _build_chair_cyclohexane_indep()
    c_rv = np.array([float(el_liv[s]["R_vdW_ang"]) for s in c_els], float)
    Aw_s, Hw_s = per_atom_minkowski_indep(w_xyz, w_rv + r_w); reff_w_s = float(np.sum(Aw_s) / np.sum(Hw_s))
    Ac_s, Hc_s = per_atom_minkowski_indep(c_xyz, c_rv + r_w); reff_c_s = float(np.sum(Ac_s) / np.sum(Hc_s))
    h2o_a6 = b1_a6["by_arm"]["living"]["H2O_details"]
    cyc_a6 = b1_a6["by_arm"]["living"]["C6H12_details"]
    gw_h_l = curved_clr_indep(reff_w_s, r_oo, gamma_cp, r_b, c_b, k_b, v_b, "living")
    gw_c_l = curved_clr_indep(reff_c_s, r_oo, gamma_cp, r_b, c_b, k_b, v_b, "living")
    wc_h_l = c0_w * float(h2o_a6["chi_vdW"]) + c1_w * float(h2o_a6["H_vdW_A"]) + gw_h_l["gamma_kcal_per_A2"] * float(h2o_a6["A_vdW_A2"])
    wc_c_l = c0_w * float(cyc_a6["chi_vdW"]) + c1_w * float(cyc_a6["H_vdW_A"]) + gw_c_l["gamma_kcal_per_A2"] * float(cyc_a6["A_vdW_A2"])
    h2o_o2w_l = (wc_h_l + float(h2o_a6["dG_vdW_water_kcal"]) + float(h2o_a6["water_qm"]["G_QM_SCRF_kcal"])) - (float(h2o_a6["W_cav_oil_kcal"]) + float(h2o_a6["dG_vdW_oil_kcal"]) + float(h2o_a6["oil_qm"]["G_QM_SCRF_kcal"]))
    cyc_o2w_l = (wc_c_l + float(cyc_a6["dG_vdW_water_kcal"]) + float(cyc_a6["water_qm"]["G_QM_SCRF_kcal"])) - (float(cyc_a6["W_cav_oil_kcal"]) + float(cyc_a6["dG_vdW_oil_kcal"]) + float(cyc_a6["oil_qm"]["G_QM_SCRF_kcal"]))
    b1_a7_err = max(
        b1_a7_err,
        abs(h2o_o2w_l - float(b1_a7["two_solvent_immiscibility"]["living"]["H2O_oil_to_water_kcal"])),
        abs(cyc_o2w_l - float(b1_a7["two_solvent_immiscibility"]["living"]["C6H12_oil_to_water_kcal"])),
    )
    chk_close(b1_a7_err, b1["stageA7_block1_anchor_err"], 1e-11, "b1.a7_anchor_err")
    chk_close(ode_r4["k_end"], b1["curved_cavity_anchor"]["rk4_molecular_curvature_ode"]["k_end"], 1e-12, "b1.ode_r4")
    chk_close(h2o_o2w_l, b1["curved_cavity_anchor"]["two_solvent_immiscibility"]["living"]["H2O_oil_to_water_kcal"], 1e-11, "b1.h2o_o2w")
    chk_close(cyc_o2w_l, b1["curved_cavity_anchor"]["two_solvent_immiscibility"]["living"]["C6H12_oil_to_water_kcal"], 1e-11, "b1.cyc_o2w")

    s_crit_ind = 4.0 / (r_b * c_b)
    u_crit_ind = math.acos(2.0 * s_crit_ind - 1.0) / math.pi
    chk_close(s_crit_ind, b1["s_crit_exact"], 1e-12, "b1.s_crit")
    s_ind = {}
    for row in b1["s_curve"]:
        s = float(row["s"])
        hl = clr_hbond_satisfaction(s, r_b, c_b, k_b, v_b, "living")
        hf = clr_hbond_satisfaction(s, r_b, c_b, k_b, v_b, "frozen")
        chk_close(hl, row["h_living"], 1e-12, f"b1.h_liv({s})")
        chk_close(hf, row["h_frozen"], 1e-12, f"b1.h_frz({s})")
        s_ind[round(s, 4)] = (hl, hf)
    ode90 = rk4_clr_indep(k_b, c_b * 0.90, lam_w, r_b, dt=0.5, steps=2400)
    k_eq_90_ind = solve_clr_eq_indep(c_b * 0.90, r_b)
    chk_close(ode90["k_end"], b1["rk4_hbond_s90_ordered"]["k_end"], 1e-12, "b1.ode90")
    ode75 = rk4_clr_indep(k_b, c_b * 0.75, lam_w, r_b, dt=0.5, steps=2400)
    k_eq_75_ind = solve_clr_eq_indep(c_b * 0.75, r_b)
    chk_close(ode75["k_end"], b1["rk4_hbond_s75_subcritical"]["k_end"], 1e-12, "b1.ode75")
    pair_mono_ok = True
    for pname, (e1, e2) in (("N-O", ("N", "O")), ("O-O", ("O", "O")), ("N-N", ("N", "N")), ("S-O", ("S", "O"))):
        d_lo = float(el_liv[e1]["R_vdW_ang"]) + float(el_liv[e2]["R_vdW_ang"])
        d_hi = d_lo + 2.0 * r_w
        d_cr = d_lo + 2.0 * r_w * u_crit_ind
        chk_close(d_lo, b1["pair_sweeps"][pname]["d_lo_ang"], 1e-12, f"b1.{pname}.d_lo")
        chk_close(d_cr, b1["pair_sweeps"][pname]["d_crit_living_ang"], 1e-12, f"b1.{pname}.d_crit")
        hvals = []; dvals = []
        for smp in b1["pair_sweeps"][pname]["samples"]:
            dv = float(smp["d_ang"])
            sv = cosine_solvent_switch(dv, d_lo, d_hi)
            hl = clr_hbond_satisfaction(sv, r_b, c_b, k_b, v_b, "living")
            chk_close(hl, smp["h_living"], 1e-12, f"b1.{pname}.hl")
            hvals.append(hl); dvals.append(dv)
        if not (
            all(hvals[k] >= hvals[k + 1] - 1e-15 for k in range(len(hvals) - 1))
            and all(h == 1.0 for d, h in zip(dvals, hvals) if d <= d_lo + 1e-12)
            and all(h == 0.0 for d, h in zip(dvals, hvals) if d >= d_cr - 1e-12)
        ):
            pair_mono_ok = False
    i_u = 1.0 - (1.0 - 0.25) * (1.0 - 0.55)
    e_un_ind = -0.50 * 20.0; e_fl_ind = -0.50 * 60.0
    fpen_err_ind = abs((-0.50 * (20.0 + i_u * 40.0) - e_fl_ind) - (0.50 * (1.0 - i_u) * 40.0))
    chk_close(fpen_err_ind, b1["compensation_identity_check"]["fold_penalty_err"], 1e-13, "b1.fpen_err")
    g1_ind = (
        b1_a7_err < 1e-12
        and abs(s_crit_ind - 0.8) < 1e-12
        and all(s_ind[s][0] == 0.0 for s in (0.0, 0.5, 0.7, 0.75, 0.8))
        and abs(s_ind[1.0][0] - 1.0) < 1e-12
        and all(s_ind[s][0] > s_ind[s][1] for s in (0.82, 0.85, 0.9, 0.95))
        and all(hl >= hf - 1e-15 for hl, hf in s_ind.values())
        and pair_mono_ok
        and abs(ode90["k_end"] - k_eq_90_ind) < 1e-8 and ode90["max_step_dF"] <= 1e-12
        and k_eq_75_ind == 0.0 and ode75["k_end"] < 1e-6 and ode75["max_step_dF"] <= 1e-12
        and (0.0 <= i_u <= 1.0 and abs(e_un_ind - (-10.0)) < 1e-13 and abs(e_fl_ind - (-30.0)) < 1e-13 and fpen_err_ind < 1e-13)
    )
    print(f"[check] Block 1 PASS (max_err={max_err:.2e}, G1={g1_ind})", flush=True)

    # 3. Block 2 independent verification (24 species + 6 E3_SPECIES x 2 ops)
    mol_specs = {sp: {"symbols": list(r["symbols"]), "xyz_ang": list(r["xyz_ang"]), "q_lowdin": list(r["q_lowdin"])}
                 for sp, r in b4_a["species"].items()}
    mol_specs["NMA"] = {"symbols": list(b3_a["nma"]["trans"]["symbols"]), "xyz_ang": list(b3_a["nma"]["trans"]["xyz_ang"]),
                        "q_lowdin": list(b3_a["nma"]["trans"]["q_lowdin"])}
    mol_specs["Ac_Pyr"] = {"symbols": list(b2_a5["ac_pyr_ab_initio"]["symbols"]), "xyz_ang": list(b2_a5["ac_pyr_ab_initio"]["xyz_ang"]),
                           "q_lowdin": list(b2_a5["ac_pyr_ab_initio"]["q_lowdin"])}
    a6_sp = b2_a6["arms"]["living"]["species"]
    b2_jobs = [{
        "sp": sp, "symbols": ms["symbols"], "xyz_ang": ms["xyz_ang"], "q_lowdin": ms["q_lowdin"],
        "el_liv": el_liv, "a3_arm": a3_arm, "a4_arm": a4_arm, "rho_tet": rho_tet, "r_oo": r_oo,
        "gamma_cp": gamma_cp, "r_bulk": r_b, "c_bulk": c_b, "k_bulk": k_b, "v_bulk": v_b,
        "Phi_sol_w": a6_sp[sp]["water_qm"]["Phi_sol_au"], "Phi_sol_o": a6_sp[sp]["oil_qm"]["Phi_sol_au"],
        "G_QM_SCRF_w": float(a6_sp[sp]["water_qm"]["G_QM_SCRF_kcal"]), "G_QM_SCRF_o": float(a6_sp[sp]["oil_qm"]["G_QM_SCRF_kcal"]),
    } for sp, ms in sorted(mol_specs.items())]

    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        b2_ind = dict(ex.map(_check_b2_worker, b2_jobs))

    for sp, rec in b2_ind.items():
        for mode in ("living", "planar", "frozen"):
            chk_close(rec["modes"][mode]["dG"], b2["species"][sp]["modes"][mode]["dG_oil_to_water_QM_SCRF_kcal"], 1e-11, f"b2.{sp}.{mode}.dG")
            for m in ("A7_tess", "MaxStress_tess", "MaxStress_E2"):
                v_got = rec["modes"][mode]["by_method"][m]
                v_ref = b2["species"][sp]["modes"][mode]["by_method"][m]["grp_dG_o2w_kcal"]
                for k_i, (a, b) in enumerate(zip(v_got, v_ref)):
                    chk_close(a, b, 1e-11, f"b2.{sp}.{mode}.{m}[{k_i}]")
        chk_close(rec["max_ew_e2"], b2["species"][sp]["max_group_elec_water_MaxStress_E2_kcal"], 1e-12, f"b2.{sp}.max_ew")
        chk_close(rec["max_eo_e2"], b2["species"][sp]["max_group_elec_oil_MaxStress_E2_kcal"], 1e-12, f"b2.{sp}.max_eo")

    # Verify symmetry-orbit sigma & dG tables directly from checker b2_ind
    def _build_chk_tables(mode: str, mname: str):
        sig_t: Dict[str, Dict[str, float]] = {"GLY": {}}; dg_t: Dict[str, Dict[str, float]] = {"GLY": {}}
        s_dg: Dict[str, float] = {"GLY": 0.0}
        for aa, pnames in ANALOG_HEAVY_TO_PDB.items():
            rec = b2_ind[aa]
            gv = rec["modes"][mode]["by_method"][mname]; ah = rec["A_h"]
            dg_bn, a_bn, c_bn = {}, {}, {}
            for nm, dv, av in zip(pnames, gv, ah):
                dg_bn[nm] = dg_bn.get(nm, 0.0) + float(dv)
                a_bn[nm] = a_bn.get(nm, 0.0) + float(av)
                c_bn[nm] = c_bn.get(nm, 0) + 1
            sig_t[aa] = {}; dg_t[aa] = {}
            for orb in SYMMETRY_ORBITS[aa]:
                sv = sum(dg_bn[nm] for nm in orb) / sum(a_bn[nm] for nm in orb)
                dv = sum(dg_bn[nm] for nm in orb) / float(sum(c_bn[nm] for nm in orb))
                for nm in orb:
                    sig_t[aa][nm] = sv; dg_t[aa][nm] = dv
            s_dg[aa] = (0.5 if aa == "CSS" else 1.0) * rec["modes"][mode]["dG"]
        dg_pro = b2_ind["Ac_Pyr"]["modes"][mode]["dG"] - b2_ind["NMA"]["modes"][mode]["dG"]
        a_p = 0.75 * sum(b2_ind["Ac_Pyr"]["A_h"][i] for i in (1, 2, 3, 4))
        sig_t["PRO"] = {k: dg_pro / a_p for k in ("CB", "CG", "CD")}
        dg_t["PRO"] = {k: dg_pro / 3.0 for k in ("CB", "CG", "CD")}
        s_dg["PRO"] = dg_pro
        mx14 = max(s_dg[k] for k in RW1988_NEUTRAL14_KCAL)
        h_cl = {aa: (0.0 if aa == "GLY" else max(0.0, s_dg[aa]) / mx14) for aa in AA_ORDER_20}
        h_cl["CSS"] = max(0.0, s_dg["CSS"]) / mx14
        return sig_t, dg_t, s_dg, h_cl

    chk_tabs = {md: {mn: _build_chk_tables(md, mn) for mn in ("A7_tess", "MaxStress_tess", "MaxStress_E2")}
                for md in ("living", "planar", "frozen")}
    for md in ("living", "planar", "frozen"):
        for mn in ("A7_tess", "MaxStress_tess", "MaxStress_E2"):
            st, dt, sdg, hcl = chk_tabs[md][mn]
            ref_t = b2["modes"][md][mn]
            for aa in st:
                for an in st[aa]:
                    chk_close(st[aa][an], ref_t["sigma_atom"][aa][an], 1e-11, f"b2.{md}.{mn}.sig.{aa}.{an}")
                    chk_close(dt[aa][an], ref_t["dG_atom"][aa][an], 1e-11, f"b2.{md}.{mn}.dG.{aa}.{an}")

    # Independent E(3) + reflection verification on all 6 E3_SPECIES x 2 ops + full G2 recomputation
    ang1, ang2, ang3 = 0.73, -1.12, 0.48
    c1, s1 = math.cos(ang1), math.sin(ang1); c2, s2 = math.cos(ang2), math.sin(ang2); c3, s3 = math.cos(ang3), math.sin(ang3)
    R_rot = (np.array([[c1, -s1, 0.0], [s1, c1, 0.0], [0.0, 0.0, 1.0]])
             @ np.array([[c2, 0.0, s2], [0.0, 1.0, 0.0], [-s2, 0.0, c2]])
             @ np.array([[1.0, 0.0, 0.0], [0.0, c3, -s3], [0.0, s3, c3]]))
    R_refl = np.diag([-1.0, 1.0, 1.0]) @ R_rot
    T_sh = np.array([13.7, -21.4, 8.9], dtype=np.float64)
    e3_jobs = []
    for sp in E3_SPECIES:
        x0 = np.asarray(mol_specs[sp]["xyz_ang"], dtype=np.float64)
        for ot, Rop in (("e3_rot", R_rot), ("e3_refl", R_refl)):
            er = a6_sp[sp]["e3_qm_scrf_raw"][ot]
            e3_jobs.append({
                "sp": f"{sp}__{ot}", "symbols": mol_specs[sp]["symbols"],
                "xyz_ang": (x0 @ Rop.T + T_sh).tolist(), "q_lowdin": mol_specs[sp]["q_lowdin"],
                "el_liv": el_liv, "a3_arm": a3_arm, "a4_arm": a4_arm, "rho_tet": rho_tet, "r_oo": r_oo,
                "gamma_cp": gamma_cp, "r_bulk": r_b, "c_bulk": c_b, "k_bulk": k_b, "v_bulk": v_b,
                "Phi_sol_w": er["water_Phi_sol_au"], "Phi_sol_o": er["oil_Phi_sol_au"],
                "G_QM_SCRF_w": float(er["water_G_QM_SCRF_kcal"]), "G_QM_SCRF_o": float(er["oil_G_QM_SCRF_kcal"]),
            })
    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        e3_ind = dict(ex.map(_check_b2_worker, e3_jobs))

    st_e2, dt_e2, sdg_e2, _ = chk_tabs["living"]["MaxStress_E2"]
    st_a7 = chk_tabs["living"]["A7_tess"][0]
    max_e3_sig_ind = 0.0; max_e3_dg_ind = 0.0
    for sp in E3_SPECIES:
        se_sp = 0.0; de_sp = 0.0
        pnames = ANALOG_HEAVY_TO_PDB[sp]
        for ot in ("e3_rot", "e3_refl"):
            rt = e3_ind[f"{sp}__{ot}"]
            gv = rt["modes"]["living"]["by_method"]["MaxStress_E2"]; ah = rt["A_h"]
            dgb, ab, cb = {}, {}, {}
            for nm, dv, av in zip(pnames, gv, ah):
                dgb[nm] = dgb.get(nm, 0.0) + float(dv); ab[nm] = ab.get(nm, 0.0) + float(av); cb[nm] = cb.get(nm, 0) + 1
            for orb in SYMMETRY_ORBITS[sp]:
                sv = sum(dgb[nm] for nm in orb) / sum(ab[nm] for nm in orb)
                dv = sum(dgb[nm] for nm in orb) / float(sum(cb[nm] for nm in orb))
                for nm in orb:
                    se_sp = max(se_sp, abs(sv - st_e2[sp][nm]))
                    de_sp = max(de_sp, abs(dv - dt_e2[sp][nm]))
        chk_close(se_sp, b2["e3_per_atom_sigma_errors"][sp], 1e-11, f"b2.e3_sig.{sp}")
        chk_close(de_sp, b2["e3_per_atom_dG_errors"][sp], 1e-11, f"b2.e3_dG.{sp}")
        max_e3_sig_ind = max(max_e3_sig_ind, se_sp); max_e3_dg_ind = max(max_e3_dg_ind, de_sp)

    max_a7_mol_ind = max(
        abs(rec["modes"][md]["dG"] - b2_a7["species"][sp]["modes"][md]["dG_oil_to_water_QM_SCRF_kcal"])
        for sp, rec in b2_ind.items() for md in ("living", "planar", "frozen")
    )
    max_grp_cons_ind = max(
        abs(sum(rec["modes"]["living"]["by_method"]["MaxStress_E2"]) - rec["modes"]["living"]["dG"])
        for rec in b2_ind.values() if rec["heavy_indices"]
    )
    max_sig_cons_ind = max(
        [abs(sum(st_e2[aa][nm] * av for nm, av in zip(ANALOG_HEAVY_TO_PDB[aa], b2_ind[aa]["A_h"])) - b2_ind[aa]["modes"]["living"]["dG"])
         for aa in ANALOG_HEAVY_TO_PDB]
        + [abs(st_e2["PRO"]["CB"] * (0.75 * sum(b2_ind["Ac_Pyr"]["A_h"][i] for i in (1, 2, 3, 4))) - sdg_e2["PRO"])]
    )
    max_dg_cons_ind = max(
        [abs(sum(dt_e2[aa][nm] for nm in ANALOG_HEAVY_TO_PDB[aa]) - b2_ind[aa]["modes"]["living"]["dG"])
         for aa in ANALOG_HEAVY_TO_PDB]
        + [abs(sum(dt_e2["PRO"].values()) - sdg_e2["PRO"])]
    )
    max_ew_ind = max(rec["max_ew_e2"] for rec in b2_ind.values() if rec["heavy_indices"])
    max_eo_ind = max(rec["max_eo_e2"] for rec in b2_ind.values() if rec["heavy_indices"])

    def _aw_sig_chk(sp: str, atoms: Sequence[str]) -> float:
        aset = set(atoms)
        num = sum(st_e2[sp][nm] * av for nm, av in zip(ANALOG_HEAVY_TO_PDB[sp], b2_ind[sp]["A_h"]) if nm in aset)
        den = sum(av for nm, av in zip(ANALOG_HEAVY_TO_PDB[sp], b2_ind[sp]["A_h"]) if nm in aset)
        return float(num / den)

    lys_u_e2 = float(fmean(st_e2["LYS"][a] for a in ("CB", "CG", "CD", "CE")))
    lys_u_a7 = float(fmean(st_a7["LYS"][a] for a in ("CB", "CG", "CD", "CE")))
    arg_u_e2 = float(fmean(st_e2["ARG"][a] for a in ("CB", "CG", "CD")))
    arg_u_a7 = float(fmean(st_a7["ARG"][a] for a in ("CB", "CG", "CD")))
    g2_ind = (
        max_a7_mol_ind < 1e-11 and max_grp_cons_ind < 1e-12 and max_sig_cons_ind < 1e-12 and max_dg_cons_ind < 1e-12
        and max_ew_ind <= 1e-15 and max_eo_ind <= 1e-15 and max_e3_sig_ind < 1e-10 and max_e3_dg_ind < 1e-10
        and (_aw_sig_chk("TYR", ("CB","CG","CD1","CD2","CE1","CE2","CZ")) > 0.0 and st_e2["TYR"]["OH"] < 0.0)
        and (_aw_sig_chk("TRP", ("CB","CG","CD1","CE2","CD2","CZ2","CH2","CZ3","CE3")) > 0.0 and st_e2["TRP"]["NE1"] < 0.0)
        and (st_e2["THR"]["CG2"] > 0.0 and _aw_sig_chk("THR", ("CB","CG2")) > 0.0 and st_e2["THR"]["OG1"] < 0.0)
        and (_aw_sig_chk("LYS", ("CB","CG","CD","CE")) > 0.0 and lys_u_e2 > 0.0 and st_e2["LYS"]["NZ"] < 0.0)
        and (_aw_sig_chk("ARG", ("CB","CG","CD")) > 0.0 and arg_u_e2 > 0.0 and _aw_sig_chk("ARG", ("NE","CZ","NH1","NH2")) < 0.0)
        and (st_e2["CSS"]["SG"] > 0.0 and st_e2["CYS"]["SG"] < 0.0 and dt_e2["CSS"]["SG"] > 0.0 and dt_e2["CYS"]["SG"] < 0.0)
        and (sdg_e2["CSS"] > sdg_e2["CYS"])
        and (lys_u_e2 > 0.0 and lys_u_e2 > lys_u_a7 and arg_u_e2 > 0.0 and arg_u_e2 > arg_u_a7)
    )
    print(f"[check] Block 2 PASS (max_err={max_err:.2e}, G2={g2_ind})", flush=True)

    # 4. Block 3A independent verification (Phase 5 causal 2x2 + 3 x 200 shuffles)
    hyd = REPO_ROOT / "docs/audits/hydration-shell"
    inputs = json.loads(gzip.open(hyd / "inputs.json.gz", "rt", encoding="utf-8").read())
    labels = json.loads(gzip.open(hyd / "labels.json.gz", "rt", encoding="utf-8").read())
    graded = json.loads(gzip.open(hyd / "graded.json.gz", "rt", encoding="utf-8").read())
    ntraj = json.loads(gzip.open(hyd / "native_trajectories.json.gz", "rt", encoding="utf-8").read())
    rv_map = {s: float(el_liv[s]["R_vdW_ang"]) + r_w for s in ("N", "C", "O", "S")}
    seq_by_pid = {}
    for it, lb in zip(inputs["items"], labels["cases"]):
        seq_by_pid.setdefault(str(lb["target"]).lower(), list(it["sequence"]))

    def _pack_meas(seq_n, aa_c, bb, fixed_rots=None):
        if fixed_rots is None:
            rots, sc_raw = pack_sc_indep(aa_c, bb, atom_arm)
        else:
            rots = list(fixed_rots)
            sc_raw = [build_sc_indep(seq_n[i], bb[i, 0], bb[i, 1], bb[i, 2], _rots_indep(seq_n[i])[rots[i]]) for i in range(len(seq_n))]
        sc_n = [[(an, el, pt) for an, (el, pt) in zip(SC_ATOM_NAMES[aa], sc_raw[i])] for i, aa in enumerate(seq_n)]
        fa, sa = per_atom_sasa_indep(seq_n, bb, sc_n, rv_map)
        return rots, sc_n, fa, sa

    nat_d = {}
    for pid in ("1vii", "1crn", "1pgb"):
        aa_c = np.asarray(seq_by_pid[pid], dtype=np.int32); seq_n = [AA_ORDER_20[int(c)] for c in aa_c]
        bb = np.asarray(ntraj[pid]["neutral"]["bb"], dtype=np.float64)
        _, sc_n, fa, sa = _pack_meas(seq_n, aa_c, bb)
        cs = {k for i, j, _ in detect_css_backbone_indep(seq_n, bb) for k in (i, j)}
        sats = compute_polar_satisfaction_profiles(seq_n, bb, sc_n, cs, el_liv, r_w, r_b, c_b, k_b, v_b)
        nat_d[pid] = {"seq": seq_n, "fa": fa, "sa": sa, "cs": cs, "sats": sats,
                      "sc": float(ntraj[pid]["neutral"]["score_common"]), "bur": float(ntraj[pid]["initial"]["terms"]["burial"]),
                      "psc": float(ntraj[pid]["neutral"]["polar_fwd_sc"])}
    dec_d = []
    for i, it in enumerate(inputs["items"]):
        aa_c = np.asarray(it["sequence"], dtype=np.int32); seq_n = [AA_ORDER_20[int(c)] for c in aa_c]
        bb = np.asarray(it["bb"], dtype=np.float64)
        _, sc_n, fa, sa = _pack_meas(seq_n, aa_c, bb)
        cs = {k for ii, jj, _ in detect_css_backbone_indep(seq_n, bb) for k in (ii, jj)}
        sats = compute_polar_satisfaction_profiles(seq_n, bb, sc_n, cs, el_liv, r_w, r_b, c_b, k_b, v_b)
        neu = graded["cases"][i]["neutral"]
        dec_d.append({"tgt": str(labels["cases"][i]["target"]).lower(), "seq": seq_n, "fa": fa, "sa": sa, "cs": cs, "sats": sats,
                      "sc": float(neu["score_common"]), "bur": float(neu["burial"]), "psc": float(neu["polar_fwd_sc"])})
    br_d = []
    for row in b3_a6["raw"]["breathing_rows"]:
        pid = str(row["pid"]).lower(); idx = int(row["idx"])
        aa_c = np.asarray(seq_by_pid[pid] if idx < 0 else inputs["items"][idx]["sequence"], dtype=np.int32)
        seq_n = [AA_ORDER_20[int(c)] for c in aa_c]
        bb0, bbo, bbc = np.asarray(row["bb0"]), np.asarray(row["bb_o"]), np.asarray(row["bb_c"])
        r0, _, f0, _ = _pack_meas(seq_n, aa_c, bb0)
        _, _, fo, _ = _pack_meas(seq_n, aa_c, bbo, fixed_rots=r0)
        _, _, fc, _ = _pack_meas(seq_n, aa_c, bbc, fixed_rots=r0)
        cs0 = {k for ii, jj, _ in detect_css_backbone_indep(seq_n, bb0) for k in (ii, jj)}
        br_d.append({"pid": pid, "grp": str(row["grp"]), "seq": seq_n, "cs": cs0, "f0": f0, "fo": fo, "fc": fc,
                     "wo": float(row["wo_base"]), "wc": float(row["wc_base"]), "dbo": float(row["d_bur_o"]), "dbc": float(row["d_bur_c"])})

    pairs = graded["pairs"]
    def _eval_ap(seq_n, fa, cs, st, ap_only, scf):
        tot = 0.0
        for i, aa in enumerate(seq_n):
            if aa == "GLY": continue
            eff = "CSS" if (aa == "CYS" and i in cs) else aa
            for an, ar in zip(SC_ATOM_NAMES[aa], fa[i]):
                v = float(st[eff][an])
                tot += scf * (max(0.0, v) if ap_only else v) * float(ar)
        return tot

    def _score_p5(ne, de, bdo, bdc, sb_f, sp_f):
        sb = 1.0 if sb_f else 0.0; sp = 1.0 if sp_f else 0.0
        wt = 0; gaps = []
        for plist in pairs.values():
            for ni, fi in plist:
                en = dec_d[ni]["sc"] - sb * dec_d[ni]["bur"] - sp * dec_d[ni]["psc"] + de[ni]
                ef = dec_d[fi]["sc"] - sb * dec_d[fi]["bur"] - sp * dec_d[fi]["psc"] + de[fi]
                g = ef - en; gaps.append(g)
                if g > 0.0: wt += 1
        dbn = {"1crn": 0, "1pgb": 0, "1vii": 0}
        for i, d in enumerate(dec_d):
            if ((d["sc"] - sb * d["bur"] - sp * d["psc"] + de[i]) <
                    (nat_d[d["tgt"]]["sc"] - sb * nat_d[d["tgt"]]["bur"] - sp * nat_d[d["tgt"]]["psc"] + ne[d["tgt"]])):
                dbn[d["tgt"]] += 1
        pr_ext = pr_cmp = None
        if bdo is not None and not sp_f:
            ex_l = [b["wo"] - sb * b["dbo"] + bdo[k] - (b["wc"] - sb * b["dbc"] + bdc[k]) for k, b in enumerate(br_d) if b["grp"] == "extended"]
            cm_l = [b["wo"] - sb * b["dbo"] + bdo[k] - (b["wc"] - sb * b["dbc"] + bdc[k]) for k, b in enumerate(br_d) if b["grp"] == "compact"]
            pr_ext = float(fmean(ex_l)); pr_cmp = float(fmean(cm_l))
        return wt, float(fmean(gaps)), dbn, pr_ext, pr_cmp

    sig_l_e2 = chk_tabs["living"]["MaxStress_E2"][0]
    sig_l_mt = chk_tabs["living"]["MaxStress_tess"][0]
    sig_l_a7 = chk_tabs["living"]["A7_tess"][0]
    sig_f_e2 = chk_tabs["frozen"]["MaxStress_E2"][0]
    scale_g3 = float(b3_a7["gamma_eff_A3_kcal_per_A2"]) / float(b2_a7["modes"]["living"]["gamma_alkane_kcal_per_A2"])

    def _chk_h1(arm_name, st, ucss, ap_only, scf, sub_p=False):
        ne = {p: _eval_ap(d["seq"], d["fa"], d["cs"] if ucss else set(), st, ap_only, scf) for p, d in nat_d.items()}
        de = [_eval_ap(d["seq"], d["fa"], d["cs"] if ucss else set(), st, ap_only, scf) for d in dec_d]
        bdo = bdc = None
        if not sub_p:
            bdo, bdc = [], []
            for b in br_d:
                cs = b["cs"] if ucss else set()
                e0 = _eval_ap(b["seq"], b["f0"], cs, st, ap_only, scf)
                bdo.append(_eval_ap(b["seq"], b["fo"], cs, st, ap_only, scf) - e0)
                bdc.append(_eval_ap(b["seq"], b["fc"], cs, st, ap_only, scf) - e0)
        wt, mg, dbn, pe, pc = _score_p5(ne, de, bdo, bdc, True, sub_p)
        ref = b3["phase5_arms"][arm_name]
        assert wt == ref["static_recognition"]["wins_total"], f"{arm_name} wins mismatch: {wt} vs {ref['static_recognition']['wins_total']}"
        assert dbn == ref["static_recognition"]["decoys_below_native"], f"{arm_name} dbn mismatch: {dbn} vs {ref['static_recognition']['decoys_below_native']}"
        chk_close(mg, ref["static_recognition"]["mean_gap"], 1e-11, f"p5.{arm_name}.gap")
        if pe is not None:
            chk_close(pe, ref["breathing_tug_of_war"]["extended"]["mean_P_R"], 1e-11, f"p5.{arm_name}.pr_ext")
            chk_close(pc, ref["breathing_tug_of_war"]["compact"]["mean_P_R"], 1e-11, f"p5.{arm_name}.pr_cmp")
        return wt, mg, dbn, pe, pc

    def _chk_h2(arm_name, st, sat_key, scf=1.0):
        ne = {p: eval_fold_delta_compensated(d["seq"], d["fa"], d["sa"], d["cs"], st, d["sats"][sat_key] if sat_key else None, scf)
              for p, d in nat_d.items()}
        de = [eval_fold_delta_compensated(d["seq"], d["fa"], d["sa"], d["cs"], st, d["sats"][sat_key] if sat_key else None, scf)
              for d in dec_d]
        wt, mg, dbn, _, _ = _score_p5(ne, de, None, None, True, True)
        ref = b3["phase5_arms"][arm_name]
        assert wt == ref["static_recognition"]["wins_total"], f"{arm_name} wins mismatch"
        assert dbn == ref["static_recognition"]["decoys_below_native"], f"{arm_name} dbn mismatch"
        chk_close(mg, ref["static_recognition"]["mean_gap"], 1e-11, f"p5.{arm_name}.gap")
        return wt, mg, dbn

    base_wt, base_mg, _, base_pe, _ = _score_p5({p: 0.0 for p in nat_d}, [0.0]*len(dec_d), [0.0]*len(br_d), [0.0]*len(br_d), False, False)
    chk_close(base_mg, b3["phase5_arms"]["baseline"]["static_recognition"]["mean_gap"], 1e-11, "p5.base")
    a7_wt_ind, a7_mg_ind, _, _, _ = _chk_h1("stageA7_per_atom_tess_anchor", sig_l_a7, True, True, 1.0)
    _chk_h1("H1_burial_only_A8_maxwell_tess_living", sig_l_mt, True, True, 1.0)
    h1_wt, h1_mg, h1_dbn_d, _, _ = _chk_h1("H1_burial_only_A8_maxwell_e2_living", sig_l_e2, True, True, 1.0)
    _chk_h1("H1_burial_only_A8_maxwell_e2_no_css", sig_l_e2, False, True, 1.0)
    _, h1_f_mg, _, _, _ = _chk_h1("H1_burial_only_A8_maxwell_e2_frozen_clr", sig_f_e2, True, True, 1.0)
    h1r_wt, _, h1r_dbn_d, h1r_pe, h1r_pc = _chk_h1("H1_burial_only_A8_maxwell_e2_living_at_gamma_eff_A3", sig_l_e2, True, True, scale_g3)

    h2a7_wt, h2a7_mg_ind, h2a7_dbn_d, _, _ = _chk_h1("H2_both_uncompensated_A7_tess_anchor", sig_l_a7, True, False, 1.0, sub_p=True)
    a7_h1_err_ind = abs(a7_mg_ind - b3_a7["phase5_arms"]["replace_allatom_A7_living"]["static_recognition"]["mean_gap"])
    a7_h2_err_ind = abs(h2a7_mg_ind - b3_a7["phase5_arms"]["replace_burial_and_polar_sc_signed_living_diag"]["static_recognition"]["mean_gap"])
    chk_close(a7_h1_err_ind, b3["stageA7_phase5_h1_anchor_err"], 1e-12, "p5.a7_h1_anchor_err")
    chk_close(a7_h2_err_ind, b3["stageA7_phase5_h2_anchor_err"], 1e-12, "p5.a7_h2_anchor_err")
    h2un_wt, _, _ = _chk_h2("H2_both_uncompensated_A8_foldDelta", sig_l_e2, None, 1.0)
    h2lv_wt, _, h2lv_dbn_d = _chk_h2("H2_both_compensated_A8_living_clr", sig_l_e2, "living", 1.0)
    _chk_h2("H2_both_compensated_A8_living_clr_at_gamma_eff_A3", sig_l_e2, "living", scale_g3)
    h2fr_wt, _, _ = _chk_h2("H2_both_compensated_A8_frozen_clr", sig_l_e2, "frozen", 1.0)
    h2sp_wt, _, _ = _chk_h2("H2_both_same_polarity_ctrl_living", sig_l_e2, "same_pol", 1.0)
    h2ap_wt, _, _ = _chk_h2("H2_both_apolar_crowd_ctrl_living", sig_l_e2, "apolar_ctrl", 1.0)

    # Recompute all 3 x 200 Phase 5 shuffles
    all_at = [(aa, an) for aa in sorted(sig_l_e2.keys()) if aa != "GLY" for an in SC_ATOM_NAMES[aa]]
    base_sv = [float(sig_l_e2[aa][an]) for aa, an in all_at]
    def _chk_shuf(key, mode_tag, scf, obs_w):
        wl = []; nge = 0
        for sd in SHUFFLE_SEEDS_A8:
            rng = np.random.default_rng(sd)
            ptab = {"GLY": {}}
            for (aa, an), v in zip(all_at, rng.permutation(base_sv)):
                ptab.setdefault(aa, {})[an] = float(v)
            if mode_tag == "H1":
                ne = {p: _eval_ap(d["seq"], d["fa"], d["cs"], ptab, True, scf) for p, d in nat_d.items()}
                de = [_eval_ap(d["seq"], d["fa"], d["cs"], ptab, True, scf) for d in dec_d]
                w, _, _, _, _ = _score_p5(ne, de, None, None, True, False)
            else:
                ne = {p: eval_fold_delta_compensated(d["seq"], d["fa"], d["sa"], d["cs"], ptab, d["sats"]["living"], scf) for p, d in nat_d.items()}
                de = [eval_fold_delta_compensated(d["seq"], d["fa"], d["sa"], d["cs"], ptab, d["sats"]["living"], scf) for d in dec_d]
                w, _, _, _, _ = _score_p5(ne, de, None, None, True, True)
            wl.append(w)
            if w >= obs_w: nge += 1
        ref = b3["phase5_arms"][key]
        chk_close(float(fmean(wl)), ref["mean_wins"], 1e-12, f"p5.{key}.mean")
        assert nge == ref["n_ge_obs"], f"p5.{key}.nge mismatch"
        return float(fmean(wl)), float((nge + 1) / (len(SHUFFLE_SEEDS_A8) + 1))

    h1_sh_m, _ = _chk_shuf("shuffled_null_H1_living", "H1", 1.0, h1_wt)
    _, h1r_sh_p = _chk_shuf("shuffled_null_H1_living_at_gamma_eff_A3", "H1", scale_g3, h1r_wt)
    h2_sh_m, h2_sh_p = _chk_shuf("shuffled_null_H2_compensated_living", "H2", 1.0, h2lv_wt)
    print(f"[check] Block 3A PASS (max_err={max_err:.2e})", flush=True)

    # 5. Block 3B independent verification across all 5 disjoint PDB panels (43 PDBs, 3,565 non-GLY)
    sc_rad_liv = [((3.0 * float(b4_a["species"][aa]["sasa_living"]["vdw_volume_A3"])) / (4.0 * math.pi)) ** (1.0 / 3.0) for aa in AA_ORDER_20]
    pdirs = [
        ("panel_3pdb", REPO_ROOT / "experiments/lattice_physics/data/pdb_rung30_v1", PANEL_3_PIDS),
        ("panel_10pdb_a5", REPO_ROOT / "experiments/lattice_physics/data/pdb_stageA5_globular_v1", PANEL_10_A5_PIDS),
        ("panel_10pdb_a6", REPO_ROOT / "experiments/lattice_physics/data/pdb_stageA6_blind10_v1", PANEL_10_A6_PIDS),
        ("panel_10pdb_a7", REPO_ROOT / "experiments/lattice_physics/data/pdb_stageA7_blind10_v1", PANEL_10_A7_PIDS),
        ("panel_10pdb_blind_a8", REPO_ROOT / "experiments/lattice_physics/data/pdb_stageA8_blind10_v1", PANEL_10_A8_PIDS),
    ]
    pjobs = [{
        "pid": pid, "pdb_path": str(pdir / f"pdb_0000{pid}.pdb.gz"),
        "atom_arm": atom_arm, "el_by_sym": el_liv, "r_w": r_w, "rv_map": rv_map, "sc_rad": sc_rad_liv,
        "r_bulk": r_b, "c_bulk": c_b, "k_bulk": k_b, "v_bulk": v_b,
    } for _, pdir, pids in pdirs for pid in pids]

    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        pdb_ind = dict(ex.map(_check_pdb_worker_a8, pjobs))

    dg_l_e2 = chk_tabs["living"]["MaxStress_E2"][1]
    s_dg_liv = chk_tabs["living"]["MaxStress_E2"][2]
    h_cl_liv = chk_tabs["living"]["MaxStress_E2"][3]
    h_a3 = {aa: (0.0 if aa == "GLY" else float(b2_a3["arms"]["living"]["species"][aa]["h_A3_norm"])) for aa in AA_ORDER_20}
    depth_tiers = sorted({_TIER_TO_DEPTH[an[1]] for _, an in all_at})
    tier_idx = {d: [ix for ix, (_, an) in enumerate(all_at) if _TIER_TO_DEPTH[an[1]] == d] for d in depth_tiers}
    base_dg_v = np.array([float(dg_l_e2[aa][an]) for aa, an in all_at], dtype=np.float64)
    base_sg_v = np.array([float(sig_l_e2[aa][an]) for aa, an in all_at], dtype=np.float64)
    ng_types = [aa for aa in AA_ORDER_20 if aa != "GLY"] + ["CSS"]
    base_res_v = [float(s_dg_liv[t]) for t in ng_types]

    panel_chk = {}
    for pname, _, pids in pdirs:
        ref_p = b3[pname]
        bc_all, br_all, bs_all, sz_c, aa_all, cs_c, cs_r = [], [], [], [], [], [], []
        v_dg, v_sg, v_a7s, bur_a, dep_a, at_a = [], [], [], [], [], []
        bur_l, exp_l, bur_f, bur_ap, exp_ap, pbc, pbs = [], [], [], [], [], [], []
        bur_l_pdb = {pid: [] for pid in pids}; exp_l_pdb = {pid: [] for pid in pids}
        bur_f_pdb = {pid: [] for pid in pids}
        pb_pdb = {pid: [] for pid in pids}
        for pid in pids:
            for r in pdb_ind[pid]["residues"]:
                bc_all.append(r["burial_crystal"]); br_all.append(r["burial_rebuilt"]); bs_all.append(r["burial_sphere"])
                sz_c.append(r["sasa_self_crystal_A2"]); aa_all.append(r["aa"])
                cs_c.append(r["is_css_crystal"]); cs_r.append(r["is_css_rebuilt"])
                eff = "CSS" if (r["aa"] == "CYS" and r["is_css_crystal"]) else r["aa"]
                for at in r["atoms_crystal"]:
                    an = at["name"]; bv = float(at["burial"])
                    v_dg.append(float(dg_l_e2[eff][an])); v_sg.append(float(sig_l_e2[eff][an]))
                    v_a7s.append(float(sig_l_a7[eff][an])); bur_a.append(bv); dep_a.append(float(at["depth"])); at_a.append((eff, an))
                    is_d, is_a = polar_roles_indep(eff, an)
                    if (is_d or is_a) and float(sig_l_e2[eff][an]) < 0.0:
                        if bv >= 0.5:
                            bur_l.append(at["I_living"]); bur_f.append(at["I_frozen"]); bur_ap.append(at["I_apolar_ctrl"])
                            bur_l_pdb[pid].append(at["I_living"]); bur_f_pdb[pid].append(at["I_frozen"])
                            if is_d != is_a:
                                pbc.append(at["I_pure_comp"]); pbs.append(at["I_pure_same_pol"])
                                pb_pdb[pid].append(at["I_pure_comp"] - at["I_pure_same_pol"])
                        else:
                            exp_l.append(at["I_living"]); exp_ap.append(at["I_apolar_ctrl"])
                            exp_l_pdb[pid].append(at["I_living"])

        # Residue checks (including CSS-matched h_A8_clipped_living, h_A3_vapor_water, and min_pdb_rho for independent G4b!)
        xs_c = [float(s_dg_liv["CSS"] if c else s_dg_liv[a]) for a, c in zip(aa_all, cs_c)]
        xs_r = [float(s_dg_liv["CSS"] if c else s_dg_liv[a]) for a, c in zip(aa_all, cs_r)]
        xh_cl = [float(h_cl_liv["CSS"] if c else h_cl_liv[a]) for a, c in zip(aa_all, cs_c)]
        xh_a3 = [float(h_a3[a]) for a in aa_all]
        rc_r, _ = safe_spearman_indep(xs_c, bc_all)
        rr_r, _ = safe_spearman_indep(xs_r, br_all)
        rs_r, _ = safe_spearman_indep(xs_r, bs_all)
        rh_cl, _ = safe_spearman_indep(xh_cl, bc_all)
        rh_a3, _ = safe_spearman_indep(xh_a3, bc_all)
        prc_r = partial_spearman_indep(np.asarray(xs_c), np.asarray(bc_all), np.asarray(sz_c))
        fid_rc, _ = safe_spearman_indep(br_all, bc_all)
        fid_sc, _ = safe_spearman_indep(bs_all, bc_all)
        per_pdb_rhos = []
        for pid in pids:
            pr_rows = pdb_ind[pid]["residues"]
            px = [float(s_dg_liv["CSS"] if r["is_css_crystal"] else s_dg_liv[r["aa"]]) for r in pr_rows]
            py = [r["burial_crystal"] for r in pr_rows]
            rp_i, _ = safe_spearman_indep(px, py)
            per_pdb_rhos.append(float(rp_i))
        min_pdb_r = min(per_pdb_rhos)
        chk_close(rc_r, ref_p["residue_level"]["crystal_all_atom"]["scales"]["s_A8_signed_css"]["pooled_spearman_rho"], 1e-11, f"{pname}.res_c")
        chk_close(rr_r, ref_p["residue_level"]["rebuilt_all_atom"]["scales"]["s_A8_signed_css"]["pooled_spearman_rho"], 1e-11, f"{pname}.res_r")
        chk_close(rs_r, ref_p["residue_level"]["single_sphere"]["scales"]["s_A8_signed_css"]["pooled_spearman_rho"], 1e-11, f"{pname}.res_s")
        chk_close(rh_cl, ref_p["residue_level"]["crystal_all_atom"]["scales"]["h_A8_clipped_living"]["pooled_spearman_rho"], 1e-11, f"{pname}.res_cl")
        chk_close(rh_a3, ref_p["residue_level"]["crystal_all_atom"]["scales"]["h_A3_vapor_water"]["pooled_spearman_rho"], 1e-11, f"{pname}.res_a3")
        chk_close(prc_r, ref_p["residue_level"]["crystal_all_atom"]["scales"]["s_A8_signed_css"]["pooled_partial_spearman_ctrl_size"], 1e-11, f"{pname}.res_pr")
        chk_close(min_pdb_r, ref_p["residue_level"]["crystal_all_atom"]["scales"]["s_A8_signed_css"]["min_pdb_rho"], 1e-11, f"{pname}.min_pdb")
        chk_close(fid_rc, ref_p["burial_fidelity"]["rebuilt_vs_crystal_spearman_rho"], 1e-11, f"{pname}.fid")
        chk_close(fid_sc, ref_p["burial_fidelity"]["sphere_vs_crystal_spearman_rho"], 1e-11, f"{pname}.fid_s")

        # Per-atom checks
        rdg, _ = safe_spearman_indep(v_dg, bur_a); prdg = partial_spearman_indep(np.asarray(v_dg), np.asarray(bur_a), np.asarray(dep_a))
        rsg, _ = safe_spearman_indep(v_sg, bur_a); prsg = partial_spearman_indep(np.asarray(v_sg), np.asarray(bur_a), np.asarray(dep_a))
        ra7s, _ = safe_spearman_indep(v_a7s, bur_a)
        pa_ref = ref_p["per_atom_level"]["crystal_all_atom"]
        chk_close(rdg, pa_ref["MaxStress_E2_dG_rho"], 1e-11, f"{pname}.dG_rho")
        chk_close(prdg, pa_ref["MaxStress_E2_dG_partial_depth"], 1e-11, f"{pname}.dG_pr")
        chk_close(rsg, pa_ref["MaxStress_E2_sigma_rho"], 1e-11, f"{pname}.sig_rho")
        chk_close(prsg, pa_ref["MaxStress_E2_sigma_partial_depth"], 1e-11, f"{pname}.sig_pr")
        chk_close(ra7s, pa_ref["A7_tess_sigma_rho"], 1e-11, f"{pname}.a7_sig_rho")

        # Exact 200-seed depth-stratified nulls on blind_a8 & a7
        p_res_ind = p_dg_u_ind = p_dg_ds_ind = p_sg_ds_ind = None
        if pname in ("panel_10pdb_a7", "panel_10pdb_blind_a8"):
            nge_dg_ds = nge_sg_ds = nge_dg_u = nge_res = 0
            for sd in SHUFFLE_SEEDS_A8:
                rng = np.random.default_rng(sd)
                pm_r = dict(zip(ng_types, rng.permutation(base_res_v)))
                rrp, _ = safe_spearman_indep([float(pm_r["CSS"] if c else pm_r[a]) for a, c in zip(aa_all, cs_c)], bc_all)
                if float(rrp) >= rc_r - 1e-12: nge_res += 1

                rng_u = np.random.default_rng(sd)
                pm_du = dict(zip(all_at, rng_u.permutation(base_dg_v)))
                rdu, _ = safe_spearman_indep([float(pm_du[t]) for t in at_a], bur_a)
                if float(rdu) >= rdg - 1e-12: nge_dg_u += 1

                rng_d1 = np.random.default_rng(sd); pv1 = base_dg_v.copy()
                for d in depth_tiers: pv1[tier_idx[d]] = rng_d1.permutation(base_dg_v[tier_idx[d]])
                pm_d1 = dict(zip(all_at, pv1))
                rd1, _ = safe_spearman_indep([float(pm_d1[t]) for t in at_a], bur_a)
                if float(rd1) >= rdg - 1e-12: nge_dg_ds += 1

                rng_d2 = np.random.default_rng(sd); pv2 = base_sg_v.copy()
                for d in depth_tiers: pv2[tier_idx[d]] = rng_d2.permutation(base_sg_v[tier_idx[d]])
                pm_d2 = dict(zip(all_at, pv2))
                rd2, _ = safe_spearman_indep([float(pm_d2[t]) for t in at_a], bur_a)
                if float(rd2) >= rsg - 1e-12: nge_sg_ds += 1

            assert nge_res == ref_p["residue_level"]["crystal_all_atom"]["shuffled_s_A8_null"]["n_ge_obs"]
            assert nge_dg_u == pa_ref["dG_unrestricted_null"]["n_ge_obs"]
            assert nge_dg_ds == pa_ref["dG_depth_stratified_null"]["n_ge_obs"]
            assert nge_sg_ds == pa_ref["sigma_depth_stratified_null"]["n_ge_obs"]
            p_res_ind = float((nge_res + 1) / (len(SHUFFLE_SEEDS_A8) + 1))
            p_dg_u_ind = float((nge_dg_u + 1) / (len(SHUFFLE_SEEDS_A8) + 1))
            p_dg_ds_ind = float((nge_dg_ds + 1) / (len(SHUFFLE_SEEDS_A8) + 1))
            p_sg_ds_ind = float((nge_sg_ds + 1) / (len(SHUFFLE_SEEDS_A8) + 1))

        # Protein-blocked polar compensation validation check
        pc_ref = ref_p["polar_compensation_validation"]
        chk_close(float(fmean(bur_l)), pc_ref["mean_I_living_buried"], 1e-11, f"{pname}.I_bur_liv")
        chk_close(float(fmean(exp_l)), pc_ref["mean_I_living_exposed"], 1e-11, f"{pname}.I_exp_liv")
        chk_close(float(fmean(bur_f)), pc_ref["mean_I_frozen_buried"], 1e-11, f"{pname}.I_bur_frz")
        chk_close(float(fmean(bur_ap)), pc_ref["mean_I_apolar_buried"], 1e-11, f"{pname}.I_bur_ap")
        chk_close(float(fmean(exp_ap)), pc_ref["mean_I_apolar_exposed"], 1e-11, f"{pname}.I_exp_ap")
        geo_diffs = [float(fmean(bur_l_pdb[p]) - fmean(exp_l_pdb[p])) for p in pids if bur_l_pdb[p] and exp_l_pdb[p]]
        npdb_be = sum(1 for v in geo_diffs if v > 0.0)
        sf_be = exact_signflip_p_greater_indep(geo_diffs)
        assert npdb_be == pc_ref["n_pdbs_bur_gt_exp"]
        chk_close(sf_be, pc_ref["protein_signflip_p_bur_gt_exp"], 1e-12, f"{pname}.sf_be")
        lf_diffs = [float(fmean(bur_l_pdb[p]) - fmean(bur_f_pdb[p])) for p in pids if bur_l_pdb[p]]
        npdb_lf = sum(1 for v in lf_diffs if v > 0.0)
        assert npdb_lf == pc_ref["n_pdbs_liv_gt_frz"]

        pb_means = [float(fmean(pb_pdb[p])) for p in pids if pb_pdb[p]]
        npdb_pos = sum(1 for v in pb_means if v > 0.0)
        sf_chem = exact_signflip_p_greater_indep(pb_means)
        ps_ref = pc_ref["pure_buried_comp_vs_same_pol"]
        chk_close(float(fmean(pbc)), ps_ref["mean_I_pure_comp"], 1e-11, f"{pname}.pbc")
        chk_close(float(fmean(pbs)), ps_ref["mean_I_pure_same_pol"], 1e-11, f"{pname}.pbs")
        assert npdb_pos == ps_ref["n_pdbs_positive_mean"]
        chk_close(sf_chem, ps_ref["protein_signflip_p_one_sided"], 1e-12, f"{pname}.sf_chem")
        panel_chk[pname] = {
            "rc": rc_r, "rr": rr_r, "rs": rs_r, "rh_cl": rh_cl, "rh_a3": rh_a3, "prc": prc_r,
            "min_pdb": min_pdb_r, "fid": fid_rc, "fid_s": fid_sc,
            "rdg": rdg, "prdg": prdg, "rsg": rsg, "prsg": prsg, "ra7s": ra7s,
            "p_res": p_res_ind, "p_dg_u": p_dg_u_ind, "p_dg_ds": p_dg_ds_ind, "p_sg_ds": p_sg_ds_ind,
            "bur_l": float(fmean(bur_l)), "exp_l": float(fmean(exp_l)), "bur_f": float(fmean(bur_f)),
            "npdb_be": npdb_be, "sf_be": sf_be, "npdb_lf": npdb_lf,
            "pbc": float(fmean(pbc)), "pbs": float(fmean(pbs)), "npdb_pos": npdb_pos, "sf_chem": sf_chem,
        }

    # 6. 100% Independent Gate Recomputation Check (ALL 9 gates: G1, G2, G3a, G3b, G3, G4a, G4b, G4c, G4)
    g_rep = su["gates"]
    assert g1_ind == g_rep["G1"], f"G1 mismatch: {g1_ind} vs {g_rep['G1']}"
    assert g2_ind == g_rep["G2"], f"G2 mismatch: {g2_ind} vs {g_rep['G2']}"
    g3a_ind = (
        a7_h1_err_ind < 1e-12 and a7_wt_ind == 57 and h1_wt >= 58 and sum(h1_dbn_d.values()) == 0 and h1_wt > h1_sh_m
        and h1r_wt >= 58 and sum(h1r_dbn_d.values()) == 0 and h1r_sh_p <= 0.05
        and (h1r_pe - base_pe) > 0.50 and h1r_pe > h1r_pc and abs(h1_mg - h1_f_mg) > 0.10
    )
    g3b_ind = (
        a7_h2_err_ind < 1e-12 and h2a7_wt == 47 and h2a7_dbn_d == {"1crn": 0, "1pgb": 0, "1vii": 1}
        and h2lv_wt > h2a7_wt and h2lv_wt > h2un_wt
        and h2lv_wt >= 55 and sum(h2lv_dbn_d.values()) == 0 and h2lv_wt > h2_sh_m and h2_sh_p <= 0.05
        and h2lv_wt > h2ap_wt and h2lv_wt > h2sp_wt and h2lv_wt >= h2fr_wt
    )
    assert g3a_ind == g_rep["G3a"], f"G3a mismatch: {g3a_ind} vs {g_rep['G3a']}"
    assert g3b_ind == g_rep["G3b"], f"G3b mismatch: {g3b_ind} vs {g_rep['G3b']}"
    assert (g3a_ind and g3b_ind) == g_rep["G3"]

    c7 = panel_chk["panel_10pdb_a7"]; c8 = panel_chk["panel_10pdb_blind_a8"]
    g4a_ind = (
        c7["rdg"] >= 0.40 and c7["prdg"] >= 0.30 and c7["p_dg_ds"] <= 0.01
        and c7["rsg"] >= 0.35 and c7["prsg"] >= 0.30 and c7["p_sg_ds"] <= 0.01
        and c7["rsg"] > c7["ra7s"]
    )
    g4b_ind = (
        c8["rc"] >= 0.45 and c8["p_res"] <= 0.01 and c8["prc"] >= 0.35
        and c8["rc"] > c8["rs"] and c8["rr"] > c8["rs"]
        and c8["rc"] > c8["rh_cl"] and c8["rc"] > c8["rh_a3"]
        and c8["fid"] >= 0.85 and c8["fid"] > c8["fid_s"]
        and c8["min_pdb"] >= 0.20
        and c8["rdg"] >= 0.40 and c8["prdg"] >= 0.30 and c8["p_dg_u"] <= 0.01 and c8["p_dg_ds"] <= 0.01
        and c8["rsg"] >= 0.35 and c8["prsg"] >= 0.30 and c8["p_sg_ds"] <= 0.01
        and c8["rsg"] > c8["ra7s"]
    )
    g4c_ind = (
        c8["npdb_be"] >= 9 and c8["sf_be"] <= 0.01
        and c8["pbc"] > c8["pbs"] and c8["npdb_pos"] >= 9 and c8["sf_chem"] <= 0.01
        and c8["npdb_lf"] == 10 and c8["bur_l"] > c8["bur_f"]
    )
    assert g4a_ind == g_rep["G4a"], f"G4a mismatch: {g4a_ind} vs {g_rep['G4a']}"
    assert g4b_ind == g_rep["G4b"], f"G4b mismatch: {g4b_ind} vs {g_rep['G4b']}"
    assert g4c_ind == g_rep["G4c"], f"G4c mismatch: {g4c_ind} vs {g_rep['G4c']}"
    assert (g4a_ind and g4b_ind and g4c_ind) == g_rep["G4"]

    assert max_err < 1e-11, f"Max verification error {max_err:.3e} >= 1e-11"
    print(
        f"CHECK PASS: Stage A.8 fully verified (70 upstream pins, 43 Lean theorems, 24 molecules, "
        f"144 Phase 5 decoys + 75x3 breathing + 14 arms, 43 PDBs / 3,565 non-GLY, "
        f"max_err={max_err:.3e} < 1e-11, git_dirty={src['git']['dirty']}, "
        f"G1={g_rep['G1']}, G2={g_rep['G2']}, G3={g_rep['G3']} [G3a={g_rep['G3a']}, G3b={g_rep['G3b']}], "
        f"G4={g_rep['G4']} [G4a={g_rep['G4a']}, G4b={g_rep['G4b']}, G4c={g_rep['G4c']}])."
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Standalone zero-repo-import verifier for Rung 31 Stage A.8.")
    ap.add_argument("audit_dir", type=Path)
    ap.add_argument("--allow-dirty", action="store_true")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    verify_audit_dir(args.audit_dir, allow_dirty=args.allow_dirty, max_workers=args.workers)


if __name__ == "__main__":
    main()

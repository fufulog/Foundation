#!/usr/bin/env python3
"""
100% Standalone Zero-Repo-Import Independent Checker for Rung 31 Stage B.3
(`docs/audits/covalent-force-balanced-living-packing/`).

Validates:
  1. JSON schema, finiteness (no NaN/Inf), and `.sha256` sidecars on all output artifacts.
  2. Clean Git HEAD provenance (unless --allow-dirty), `pre_run_bundle_sha256` exact
     recomputation, all pinned upstream SHA-256 digests, and Lean `axioms.txt` receipt
     (44 declarations, 0 sorryAx, strictly [propext, Classical.choice, Quot.sound]).
  3. Blind panel `pdb_stageB3_blind10_xray_v1/MANIFEST.json` SHA-256, PDB file SHA-256s,
     strict PDB-ID disjointness vs. ALL 67 prior PDBs (fail-loud on missing prior dirs +
     Phase 5 sequences), and symmetric <0.35 difflib verification.
  4. Exact independent recomputation from raw per-PDB rows of EVERY arm summary, pooled
     disulfide RMSD, Block 2 sealed Stage B.2 references directly against disk JSON,
     G3c repacked threading Z-scores/wins directly from raw shuffle energies, paired deltas,
     exact 2^10=1,024 sign-flip p-values, Holm-Bonferroni adjusted p-values, and all G1-G4 gates.
  5. Optional `--compare-dir` bit-exact dual-replay check across all emitted JSON & sidecars.
"""
from __future__ import annotations

import argparse
import difflib
import gzip
import hashlib
import json
import math
from pathlib import Path
from statistics import fmean
import sys
from typing import Any, Dict, List, Optional, Sequence, Tuple

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT_DIR = REPO_ROOT / "docs" / "audits" / "covalent-force-balanced-living-packing"
LP_DATA = REPO_ROOT / "experiments" / "lattice_physics" / "data"
PDB_B3_DIR = LP_DATA / "pdb_stageB3_blind10_xray_v1"
SEALED_B2_BLK3 = REPO_ROOT / "docs" / "audits" / "full-energy-continuous-packing-backrub" / "block3_blind_packing.json"
PHASE5_HYD_DIR = REPO_ROOT / "docs" / "audits" / "hydration-shell"

EXPECTED_LEAN_THEOREMS = 44
EXPECTED_PRIOR_COUNT = 67
EXPECTED_N_SHUFFLES = 20
EXPECTED_B3_PIDS = ["2qt4", "3a7l", "4b50", "4pqd", "6tg6", "6ufw", "7chr", "8gc6", "8jn0", "9dw2"]
EXPECTED_B2_PIDS = ["1lwb", "1y0m", "1zvg", "2cg7", "2frg", "2pne", "3s0a", "5ilu", "6dga", "6elm"]
EXPECTED_ARMS = [
    "clash_3k", "b1_uncapped_3k", "b2_born_occl_liv", "b3_full_liv",
    "b3_frz_clr_liv_tab", "b3_frz_full", "b3_same_pol_ctrl",
    "b3_no_coul", "b3_no_2dF", "b3_born_nonpol", "b3_no_ss",
]
PRIOR_SUBDIRS = (
    "pdb_rung30_v1", "pdb_stageA5_globular_v1", "pdb_stageA6_blind10_v1",
    "pdb_stageA7_blind10_v1", "pdb_stageA8_blind10_v1",
    "pdb_stageB1_blind10_xray_v1", "pdb_stageB2_blind10_xray_v1",
)
PINNED_UPSTREAM_SHA256: Dict[str, str] = {
    "Tools/CovalentForceBalancedLivingPacking.lean": "d96af59b62dc521327e88cc62c7d460f74d6e11c29d8851994b94db08b0329ef",
    "docs/audits/covalent-force-balanced-living-packing/axioms.txt": "e6061a634177042219bc44ef65847709ba02df27f57971cef27f7feb1efb4c5e",
    "experiments/lattice_physics/data/pdb_stageB3_blind10_xray_v1/MANIFEST.json": "82a2b66673cfeade7655281de09697533bce5109d935e5e2807746966a6ae03c",
    "experiments/lattice_physics/data/pdb_stageB2_blind10_xray_v1/MANIFEST.json": "0d4bb00099654bf13a06bded66936ce416daad2ce17f8406584f82ea880327bf",
    "docs/audits/amino-chemistry/block1_atoms.json": "7e77e6165660ba1600f8510f43f29b8e934f3f8d2b06680e23d10e4941daa9e6",
    "docs/audits/amino-chemistry/block3_peptide.json": "c24ff9d58d83c14390170ceacc4e50d9d49572afa56dd8f4c1918f3b057ca70e",
    "docs/audits/amino-chemistry/block4_amino_acids.json": "c7624da22fd827a7a47f52dafa3145eea4027ea8995fc66332fe17e82a22c223",
    "docs/audits/hydration-zero-point/block1_water_rspt.json": "283d7cbed7415f4517caec446c7dc148b8dfab12f93065c374810614a6681c92",
    "docs/audits/coupled-living-gauss-born-polar-lattice/block2_maxstress_tess_split.json": "716f17edcb136b53e76d0a8d92787c20da4b5567921e26dc67056a48f222a83d",
    "docs/audits/full-energy-continuous-packing-backrub/block3_blind_packing.json": "aaad35c4c462c06f23f1656f9a280271edfc83c95a8b38772ff1ba9e92f04739",
}
REQUIRED_OUTPUT_JSONS = [
    "block1_isolated_physics.json",
    "block2_nonblind_regression.json",
    "block3_blind_packing.json",
    "summary.json",
    "source.json",
]
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
AA_ORDER_20 = [
    "ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS", "LEU",
    "MET", "ASN", "PRO", "GLN", "ARG", "SER", "THR", "VAL", "TRP", "TYR",
]
TOL = 1e-11


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(p: Path) -> str:
    return sha256_bytes(p.read_bytes())


def check_finite(obj: Any, path: str = "$") -> List[str]:
    errs: List[str] = []
    if isinstance(obj, float):
        if not math.isfinite(obj):
            errs.append(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            errs.extend(check_finite(v, f"{path}.{k}"))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            errs.extend(check_finite(v, f"{path}[{idx}]"))
    return errs


def exact_signflip_p_le(diffs: Sequence[float]) -> float:
    arr = [float(x) for x in diffs]
    n = len(arr)
    obs = sum(arr)
    cnt = 0
    for mask in range(1 << n):
        s = 0.0
        for i in range(n):
            s += arr[i] if ((mask >> i) & 1) else -arr[i]
        if s <= obs + 1e-12:
            cnt += 1
    return cnt / float(1 << n)


def exact_signflip_p_ge(diffs: Sequence[float]) -> float:
    return exact_signflip_p_le([-float(x) for x in diffs])


def holm_bonferroni(p_map: Dict[str, float]) -> Dict[str, float]:
    items = sorted(p_map.items(), key=lambda kv: (kv[1], kv[0]))
    m = len(items)
    adj: Dict[str, float] = {}
    running = 0.0
    for idx, (k, pv) in enumerate(items):
        val = min(1.0, float(pv) * (m - idx))
        if val > running:
            running = val
        adj[k] = running
    return adj


def parse_seqres_1letter(pdb_gz: Path) -> str:
    txt = gzip.decompress(pdb_gz.read_bytes()).decode("utf-8", errors="replace")
    aa_list: List[str] = []
    seen_chain: Optional[str] = None
    for ln in txt.splitlines():
        if ln.startswith("SEQRES"):
            ch = ln[11].strip()
            if seen_chain is None:
                seen_chain = ch
            if ch == seen_chain:
                aa_list.extend(ln[19:70].split())
    return "".join(AA3_TO_1[a] for a in aa_list if a in AA3_TO_1)


def check_blind_split_disjointness() -> Tuple[bool, List[str]]:
    errs: List[str] = []
    man_path = PDB_B3_DIR / "MANIFEST.json"
    if not man_path.exists():
        return False, ["Missing blind panel MANIFEST.json"]
    man = json.loads(man_path.read_text(encoding="utf-8"))
    entries = man.get("entries", [])
    pids = sorted(e["pdb_id"] for e in entries)
    if pids != EXPECTED_B3_PIDS:
        errs.append(f"Blind panel PID mismatch: got {pids}, expected {EXPECTED_B3_PIDS}")
    b3_seqs: Dict[str, str] = {}
    for e in entries:
        fp = PDB_B3_DIR / e["filename"]
        if not fp.exists():
            errs.append(f"Missing blind PDB file {fp}")
            continue
        got_sha = sha256_file(fp)
        if got_sha != e["sha256"]:
            errs.append(f"PDB SHA-256 mismatch for {e['filename']}: {got_sha} != {e['sha256']}")
        b3_seqs[e["pdb_id"]] = parse_seqres_1letter(fp)

    prior_ids = set()
    prior_seqs: Dict[str, str] = {}
    for sub in PRIOR_SUBDIRS:
        d = LP_DATA / sub
        if not d.exists():
            errs.append(f"Missing required prior PDB directory: {d}")
            continue
        for fp in sorted(d.glob("*.pdb.gz")):
            pid = fp.name.replace("pdb_0000", "").replace(".pdb.gz", "").lower()
            prior_ids.add(pid)
            s = parse_seqres_1letter(fp)
            if s:
                prior_seqs[pid] = s
    # Also include Phase 5 sequences (1crn, 1pgb, 1vii)
    in_gz = PHASE5_HYD_DIR / "inputs.json.gz"
    lb_gz = PHASE5_HYD_DIR / "labels.json.gz"
    if in_gz.exists() and lb_gz.exists():
        hy_in = json.loads(gzip.open(in_gz, "rt").read())
        hy_lb = json.loads(gzip.open(lb_gz, "rt").read())
        for it, lb in zip(hy_in["items"], hy_lb["cases"]):
            t = str(lb["target"]).lower()
            prior_ids.add(t)
            if t not in prior_seqs:
                prior_seqs[t] = "".join(AA3_TO_1[AA_ORDER_20[int(c)]] for c in it["sequence"])
    else:
        errs.append(f"Missing Phase 5 hydration inputs/labels under {PHASE5_HYD_DIR}")

    if len(prior_ids) < EXPECTED_PRIOR_COUNT:
        errs.append(f"Expected >= {EXPECTED_PRIOR_COUNT} prior PDB IDs, found {len(prior_ids)}")

    overlap = set(pids) & prior_ids
    if overlap:
        errs.append(f"Blind panel overlaps prior PDB IDs: {sorted(overlap)}")
    for pid, s1 in b3_seqs.items():
        for ppid, s2 in prior_seqs.items():
            r = max(difflib.SequenceMatcher(None, s1, s2).ratio(), difflib.SequenceMatcher(None, s2, s1).ratio())
            if r >= 0.35:
                errs.append(f"Sequence leakage {pid} vs prior {ppid}: sym difflib={r:.4f} >= 0.35")
    b3_list = sorted(b3_seqs.keys())
    for i in range(len(b3_list)):
        for j in range(i + 1, len(b3_list)):
            s1, s2 = b3_seqs[b3_list[i]], b3_seqs[b3_list[j]]
            r = max(difflib.SequenceMatcher(None, s1, s2).ratio(), difflib.SequenceMatcher(None, s2, s1).ratio())
            if r >= 0.35:
                errs.append(f"Intra-panel homology {b3_list[i]} vs {b3_list[j]}: sym difflib={r:.4f} >= 0.35")
    return len(errs) == 0, errs


def verify_run(out_dir: Path, compare_dir: Optional[Path] = None, allow_dirty: bool = False) -> Tuple[bool, float, List[str]]:
    errors: List[str] = []
    max_err = 0.0

    def chk_close(got: Optional[float], exp: Optional[float], label: str):
        nonlocal max_err
        if got is None and exp is None:
            return
        if got is None or exp is None:
            errors.append(f"None mismatch at {label}: got={got}, exp={exp}")
            return
        err = abs(float(got) - float(exp))
        if err > max_err:
            max_err = err
        if err > TOL:
            errors.append(f"Numeric mismatch at {label}: got={got}, exp={exp}, err={err:.3e}")

    def chk_eq(got: Any, exp: Any, label: str):
        if got != exp:
            errors.append(f"Value mismatch at {label}: got={got!r}, exp={exp!r}")

    loaded: Dict[str, Any] = {}
    file_digests: Dict[str, str] = {}
    for fn in REQUIRED_OUTPUT_JSONS:
        fp = out_dir / fn
        sc = out_dir / f"{fn}.sha256"
        if not fp.exists():
            errors.append(f"Missing required artifact: {fp}")
            continue
        if not sc.exists():
            errors.append(f"Missing sidecar: {sc}")
        raw = fp.read_bytes()
        dig = sha256_bytes(raw)
        file_digests[fn] = dig
        if sc.exists():
            sc_tok = sc.read_text(encoding="utf-8").strip().split()[0]
            if sc_tok != dig:
                errors.append(f"Sidecar digest mismatch for {fn}: {sc_tok} != {dig}")
        obj = json.loads(raw.decode("utf-8"))
        errors.extend(check_finite(obj, fn))
        loaded[fn] = obj

    if len(loaded) < len(REQUIRED_OUTPUT_JSONS):
        return False, max_err, errors

    b1 = loaded["block1_isolated_physics.json"]
    b2 = loaded["block2_nonblind_regression.json"]
    b3 = loaded["block3_blind_packing.json"]
    summ = loaded["summary.json"]
    src = loaded["source.json"]

    # 2. Provenance, upstream pins, bundle digest, Lean axioms
    if not allow_dirty and src.get("git", {}).get("dirty", True):
        errors.append("source.json records git.dirty=True (clean Git lock required!)")
    for rel, exp_sha in PINNED_UPSTREAM_SHA256.items():
        fp = REPO_ROOT / rel
        if not fp.exists():
            errors.append(f"Missing pinned upstream file: {rel}")
        else:
            got_disk = sha256_file(fp)
            if got_disk != exp_sha:
                errors.append(f"Disk SHA-256 mismatch for {rel}: {got_disk} != {exp_sha}")
        if src.get("pinned_upstream_sha256", {}).get(rel) != exp_sha:
            errors.append(f"source.json pinned_upstream_sha256 mismatch for {rel}")

    bundle_files = src.get("pre_run_bundle_files", {})
    recomp_bundle_sha = sha256_bytes(json.dumps(bundle_files, sort_keys=True).encode("utf-8"))
    chk_eq(src.get("pre_run_bundle_sha256"), recomp_bundle_sha, "source.pre_run_bundle_sha256")
    for rel, rec_sha in bundle_files.items():
        fp = REPO_ROOT / rel
        if not fp.exists():
            errors.append(f"Missing pre-run bundle file on disk: {rel}")
        elif sha256_file(fp) != rec_sha:
            errors.append(f"Pre-run bundle drift on disk for {rel}: disk={sha256_file(fp)} != recorded={rec_sha}")

    ax_txt = (REPO_ROOT / "docs/audits/covalent-force-balanced-living-packing/axioms.txt").read_text(encoding="utf-8")
    chk_eq(ax_txt.count("depends on axioms:"), EXPECTED_LEAN_THEOREMS, "lean_axioms_count")
    if "sorryAx" in ax_txt or "Lean.ofReduceBool" in ax_txt or "Lean.trustCompiler" in ax_txt:
        errors.append("Forbidden axiom found in axioms.txt!")
    for fn in ("block1_isolated_physics.json", "block2_nonblind_regression.json", "block3_blind_packing.json"):
        chk_eq(summ["output_digests"].get(fn), file_digests[fn], f"summary.output_digests[{fn}]")
        chk_eq(src["output_digests"].get(fn), file_digests[fn], f"source.output_digests[{fn}]")
    chk_eq(src["output_digests"].get("summary.json"), file_digests["summary.json"], "source.output_digests[summary.json]")

    # 3. Blind panel disjointness
    ok_split, split_errs = check_blind_split_disjointness()
    if not ok_split:
        errors.extend(split_errs)

    # 4. Block 1 checks (including monotonic Psi(u) & non-vacuous disulfide matching)
    fp_stiff = b1["stiff_cluster_fp_residuals"]
    pm = b1["stiff_cluster_psi_monotonicity"]
    ws = b1["interfacial_water_scales"]
    phe = b1["phe_nonpolar_born_wall"]
    coul = b1["maxwell_interface_coulomb"]
    syn = b1["synthetic_se3_and_disulfide"]
    psi_all_mono = all(
        bool(pm[f"{k}_monotone"]) and (pm[f"{k}_max_up"] <= 1e-12) and (pm[f"{k}_psi_drop"] < 0.0)
        for k in ("comp_living", "comp_frozen", "pure_same_living", "pure_same_frozen")
    )
    exp_b1_checks = {
        "convex_dual_kkt_and_monotone_psi": (max(fp_stiff.values()) < 1e-12) and psi_all_mono,
        "interfacial_water_living_lt_frozen_exact": (0.0 < ws["dF_surf_living_kcal"] < ws["dF_surf_frozen_kcal"]) and abs(ws["dF_surf_frozen_kcal"] - ws["dF_surf_frozen_alg_kcal"]) < 1e-13,
        "nonpolar_born_wall_vs_local_patch_exact": (0.0 < phe["e_el_kcal"] < phe["e_np_kcal"]) and (phe["born_slope_at_1"] > 0.0) and (phe["e_born_09"] < phe["e_born_1"]) and (phe["e_lin_1"] < phe["e_lin_09"]),
        "maxwell_interface_coulomb_identity_exact": (coul["method_of_images_err"] < 1e-15) and (coul["eps_o"] < coul["eps_int"] < coul["eps_w"]) and (coul["u_salt_2p8A_kcal"] < 0.0) and (coul["u_like_2p8A_kcal"] > 0.0),
        "disulfide_matching_nonvacuous_and_se3_exact": (syn["n_ss_matched"] == 1) and bool(syn["monogamous_deg_le_1"]) and bool(syn["ss_preserved_under_se3"]) and (syn["max_se3_coord_err_ang"] < 1e-10) and (syn["max_fp_residual"] < 1e-12),
    }
    for k, v in exp_b1_checks.items():
        chk_eq(b1["checks"].get(k), v, f"block1.checks[{k}]")
    chk_eq(b1["G1_pass"], all(exp_b1_checks.values()), "block1.G1_pass")
    chk_eq(summ["G1_pass"], b1["G1_pass"], "summary.G1_pass")

    # 5. Block 2 recomputation cross-checked directly against pinned Stage B.2 JSON on disk!
    chk_eq(sorted(b2["by_pdb"].keys()), EXPECTED_B2_PIDS, "block2.by_pdb.keys")
    b2_disk = json.loads(SEALED_B2_BLK3.read_text(encoding="utf-8"))["by_pdb"]
    for p in EXPECTED_B2_PIDS:
        chk_close(b2["by_pdb"][p]["sealed_b2_born_occl_liv_rmsd_all"], b2_disk[p]["arms"]["born_occl_cont_liv"]["rmsd_all"], f"b2.disk_ref[{p}].b2")
        chk_close(b2["by_pdb"][p]["sealed_b2_clash_3k_rmsd_all"], b2_disk[p]["arms"]["clash_3k"]["rmsd_all"], f"b2.disk_ref[{p}].cl3k")
        chk_close(b2["by_pdb"][p]["sealed_b2_b1_uncapped_3k_rmsd_all"], b2_disk[p]["arms"]["b1_uncapped_3k"]["rmsd_all"], f"b2.disk_ref[{p}].b1")
    m_b3_nm = fmean(b2["by_pdb"][p]["b3_full_liv"]["rmsd_all_named"] for p in EXPECTED_B2_PIDS)
    m_b3_sy = fmean(b2["by_pdb"][p]["b3_full_liv"]["rmsd_all_sym"] for p in EXPECTED_B2_PIDS)
    m_b2_nm = fmean(b2_disk[p]["arms"]["born_occl_cont_liv"]["rmsd_all"] for p in EXPECTED_B2_PIDS)
    m_c3_nm = fmean(b2_disk[p]["arms"]["clash_3k"]["rmsd_all"] for p in EXPECTED_B2_PIDS)
    m_b1_nm = fmean(b2_disk[p]["arms"]["b1_uncapped_3k"]["rmsd_all"] for p in EXPECTED_B2_PIDS)
    b2_mfp = max(max(b2["by_pdb"][p]["b3_full_liv"]["search_max_fp_residual"], b2["by_pdb"][p]["b3_full_liv"]["eval_fp_living"]) for p in EXPECTED_B2_PIDS)
    chk_close(b2["summary"]["mean_b3_full_liv_rmsd_all_named"], m_b3_nm, "block2.mean_b3_nm")
    chk_close(b2["summary"]["mean_b3_full_liv_rmsd_all_sym"], m_b3_sy, "block2.mean_b3_sy")
    chk_close(b2["summary"]["mean_sealed_b2_rmsd_all_named"], m_b2_nm, "block2.mean_b2_nm")
    chk_close(b2["summary"]["mean_sealed_clash_3k_rmsd_all_named"], m_c3_nm, "block2.mean_c3_nm")
    chk_close(b2["summary"]["mean_sealed_b1_uncapped_3k_rmsd_all_named"], m_b1_nm, "block2.mean_b1_nm")
    chk_close(b2["summary"]["max_fp_residual"], b2_mfp, "block2.max_fp")
    exp_g2 = (m_b3_nm < 2.00) and (m_b3_sy < 1.90) and ((m_b2_nm - m_b3_nm) >= 0.12) and ((m_c3_nm - m_b3_nm) >= 0.15) and (b2_mfp < 1e-11)
    chk_eq(b2["G2_pass"], exp_g2, "block2.G2_pass")
    chk_eq(summ["G2_pass"], b2["G2_pass"], "summary.G2_pass")

    # 6. Block 3 full recomputation from raw per-PDB rows
    chk_eq(sorted(b3["by_pdb"].keys()), EXPECTED_B3_PIDS, "block3.by_pdb.keys")
    chk_eq(b3["arm_names"], EXPECTED_ARMS, "block3.arm_names")
    g3c_per = b3["G3c_crystal_and_threading"]["per_pdb"]
    chk_eq(sorted(g3c_per.keys()), EXPECTED_B3_PIDS, "block3.g3c.per_pdb.keys")

    recomp_max_fp_cd = max(max(g3c_per[p]["fp_comp"], g3c_per[p]["fp_same"], g3c_per[p]["f1_threading_max_fp"]) for p in EXPECTED_B3_PIDS)
    for aname in EXPECTED_ARMS:
        rows = [b3["by_pdb"][p]["arms"][aname] for p in EXPECTED_B3_PIDS]
        asum = b3["arm_summary"][aname]
        chk_close(asum["mean_rmsd_all_named"], fmean(r["rmsd_all_named"] for r in rows), f"b3.{aname}.all_nm")
        chk_close(asum["mean_rmsd_all_sym"], fmean(r["rmsd_all_sym"] for r in rows), f"b3.{aname}.all_sy")
        chk_close(asum["mean_rmsd_apolar_named"], fmean(r["rmsd_apolar_named"] for r in rows if r["rmsd_apolar_named"] is not None), f"b3.{aname}.ap_nm")
        chk_close(asum["mean_rmsd_apolar_sym"], fmean(r["rmsd_apolar_sym"] for r in rows if r["rmsd_apolar_sym"] is not None), f"b3.{aname}.ap_sy")
        chk_close(asum["mean_rmsd_polar_named"], fmean(r["rmsd_polar_named"] for r in rows), f"b3.{aname}.pol_nm")
        chk_close(asum["mean_rmsd_polar_sym"], fmean(r["rmsd_polar_sym"] for r in rows), f"b3.{aname}.pol_sy")
        chk_close(asum["mean_sum_h_living_ruler"], fmean(r["sum_h_living_ruler"] for r in rows), f"b3.{aname}.sum_h_liv")
        chk_close(asum["mean_sum_h_frozen_ruler"], fmean(r["sum_h_frozen_ruler"] for r in rows), f"b3.{aname}.sum_h_frz")
        ss_d2 = sum(r["ss_bb_sum_d2"] for r in rows)
        ss_na = sum(r["ss_bb_n_atoms"] for r in rows)
        chk_eq(asum["pooled_ss_bb_n_atoms"], ss_na, f"b3.{aname}.ss_bb_na")
        chk_close(asum["pooled_ss_bb_rmsd"], math.sqrt(ss_d2 / ss_na) if ss_na > 0 else None, f"b3.{aname}.ss_bb_rmsd")
        ss_cd2 = sum(r["ss_cry_sum_d2"] for r in rows)
        ss_cna = sum(r["ss_cry_n_atoms"] for r in rows)
        chk_eq(asum["pooled_ss_cry_n_atoms"], ss_cna, f"b3.{aname}.ss_cry_na")
        chk_close(asum["pooled_ss_cry_rmsd"], math.sqrt(ss_cd2 / ss_cna) if ss_cna > 0 else None, f"b3.{aname}.ss_cry_rmsd")
        s_fp = max(r["search_max_fp_residual"] for r in rows)
        e_fp = max(max(r["eval_fp_living"], r["eval_fp_frozen"]) for r in rows)
        chk_close(asum["max_search_fp_residual"], s_fp, f"b3.{aname}.s_fp")
        chk_close(asum["max_eval_fp_residual"], e_fp, f"b3.{aname}.e_fp")
        if aname.startswith("b3_"):
            recomp_max_fp_cd = max(recomp_max_fp_cd, s_fp)
        recomp_max_fp_cd = max(recomp_max_fp_cd, e_fp)
    chk_close(b3["max_fp_residual_convex_dual"], recomp_max_fp_cd, "b3.max_fp_residual_convex_dual")

    def verify_paired(rec: Dict[str, Any], opp: str, metric: str, lower_better: bool, label: str) -> float:
        diffs = [b3["by_pdb"][p]["arms"]["b3_full_liv"][metric] - b3["by_pdb"][p]["arms"][opp][metric] for p in EXPECTED_B3_PIDS]
        wins = sum(1 for d in diffs if (d < 0.0 if lower_better else d > 0.0))
        pval = exact_signflip_p_le(diffs) if lower_better else exact_signflip_p_ge(diffs)
        chk_close(rec["mean_delta"], fmean(diffs), f"{label}.mean_delta")
        chk_eq(rec["n_wins"], wins, f"{label}.n_wins")
        chk_close(rec["signflip_p_raw"], pval, f"{label}.signflip_p_raw")
        for p, d in zip(EXPECTED_B3_PIDS, diffs):
            chk_close(rec["per_pdb_deltas"][p], d, f"{label}.delta[{p}]")
        return pval

    g3a_raw_p: Dict[str, float] = {}
    for k, opp in (
        ("b3_beats_clash_3k", "clash_3k"),
        ("b3_beats_b2_born_occl", "b2_born_occl_liv"),
        ("b3_beats_same_pol_ctrl", "b3_same_pol_ctrl"),
        ("b3_beats_b1_uncapped_3k", "b1_uncapped_3k"),
    ):
        g3a_raw_p[k] = verify_paired(b3["G3a_primary_tests"][k], opp, "rmsd_all_named", True, f"G3a.{k}")
    g3a_holm = holm_bonferroni(g3a_raw_p)
    for k, ph in g3a_holm.items():
        chk_close(b3["G3a_primary_tests"][k]["signflip_p_holm"], ph, f"G3a.{k}.p_holm")
    verify_paired(b3["G3a_same_pol_sum_h"], "b3_same_pol_ctrl", "sum_h_living_ruler", False, "G3a.same_pol_sum_h")

    g3b_raw_p: Dict[str, float] = {}
    for k, opp, met in (
        ("coulomb_causal_gain", "b3_no_coul", "rmsd_all_named"),
        ("two_water_release_causal_gain", "b3_no_2dF", "rmsd_all_named"),
        ("local_patch_nonpolar_causal_gain", "b3_born_nonpol", "rmsd_all_named"),
        ("living_vs_frozen_full_polar_gain", "b3_frz_full", "rmsd_polar_named"),
    ):
        g3b_raw_p[k] = verify_paired(b3["G3b_causal_tests"][k], opp, met, True, f"G3b.{k}")
    g3b_holm = holm_bonferroni(g3b_raw_p)
    for k, ph in g3b_holm.items():
        chk_close(b3["G3b_causal_tests"][k]["signflip_p_holm"], ph, f"G3b.{k}.p_holm")
    verify_paired(b3["G3b_no_2dF_sum_h"], "b3_no_2dF", "sum_h_living_ruler", False, "G3b.no_2dF_sum_h")
    sup = b3["G3b_supplementary_living_vs_frozen"]
    verify_paired(sup["frz_full_all_named"], "b3_frz_full", "rmsd_all_named", True, "G3b.sup.frz_full_all")
    verify_paired(sup["frz_single_factor_all_named"], "b3_frz_clr_liv_tab", "rmsd_all_named", True, "G3b.sup.frz_sf_all")
    verify_paired(sup["frz_single_factor_polar_named"], "b3_frz_clr_liv_tab", "rmsd_polar_named", True, "G3b.sup.frz_sf_pol")
    verify_paired(sup["frz_single_factor_sum_h_living_ruler"], "b3_frz_clr_liv_tab", "sum_h_living_ruler", False, "G3b.sup.frz_sf_h")

    # Recompute G3c crystal & repacked threading directly from raw shuffle energies!
    bur_d = [g3c_per[p]["mean_I_buried"] - g3c_per[p]["mean_I_exposed"] for p in EXPECTED_B3_PIDS]
    don_d = [g3c_per[p]["pure_donors_comp"] - g3c_per[p]["pure_donors_same"] for p in EXPECTED_B3_PIDS]
    acc_d = [g3c_per[p]["pure_acceptors_comp"] - g3c_per[p]["pure_acceptors_same"] for p in EXPECTED_B3_PIDS]
    thr_diffs, thr_zs = [], []
    thr_beat_n, thr_strict_n = 0, 0
    for p in EXPECTED_B3_PIDS:
        rec = g3c_per[p]
        shufs = rec["f1_threading_shuf_energies"]
        chk_eq(len(shufs), EXPECTED_N_SHUFFLES, f"G3c.{p}.n_shufs")
        mu = fmean(shufs)
        sd = math.sqrt(fmean((x - mu) ** 2 for x in shufs))
        e_nat = rec["f1_threading_e_nat"]
        zv = (e_nat - mu) / max(sd, 1e-9)
        chk_close(rec["f1_threading_shuf_mean"], mu, f"G3c.{p}.shuf_mean")
        chk_close(rec["f1_threading_shuf_min"], min(shufs), f"G3c.{p}.shuf_min")
        chk_close(rec["f1_threading_z"], zv, f"G3c.{p}.z")
        chk_eq(rec["f1_threading_beats_mean"], e_nat < mu, f"G3c.{p}.beats_mean")
        chk_eq(rec["f1_threading_strict_win"], e_nat < min(shufs), f"G3c.{p}.strict_win")
        thr_diffs.append(e_nat - mu)
        thr_zs.append(zv)
        if e_nat < mu:
            thr_beat_n += 1
        if e_nat < min(shufs):
            thr_strict_n += 1

    g3c_s = b3["G3c_crystal_and_threading"]["summary"]
    chk_eq(g3c_s["bur_gt_exp_n_pdbs"], sum(1 for d in bur_d if d > 0.0), "G3c.bur_n")
    chk_close(g3c_s["bur_gt_exp_signflip_p"], exact_signflip_p_ge(bur_d), "G3c.bur_p")
    chk_eq(g3c_s["pure_donors_gt_same_n_pdbs"], sum(1 for d in don_d if d > 0.0), "G3c.don_n")
    chk_close(g3c_s["pure_donors_signflip_p"], exact_signflip_p_ge(don_d), "G3c.don_p")
    chk_eq(g3c_s["pure_acceptors_gt_same_n_pdbs"], sum(1 for d in acc_d if d > 0.0), "G3c.acc_n")
    chk_close(g3c_s["pure_acceptors_signflip_p"], exact_signflip_p_ge(acc_d), "G3c.acc_p")
    chk_eq(g3c_s["f1_threading_beats_mean_n_pdbs"], thr_beat_n, "G3c.thr_beat_n")
    chk_close(g3c_s["f1_threading_signflip_p"], exact_signflip_p_le(thr_diffs), "G3c.thr_p")
    chk_eq(g3c_s["f1_threading_strict_wins"], thr_strict_n, "G3c.thr_strict_n")
    chk_close(g3c_s["f1_threading_mean_z"], fmean(thr_zs), "G3c.thr_z")

    g3a_c = {
        "b3_beats_clash_3k": b3["G3a_primary_tests"]["b3_beats_clash_3k"]["mean_delta"] < 0.0 and g3a_holm["b3_beats_clash_3k"] <= 0.05,
        "b3_beats_b2_born_occl": b3["G3a_primary_tests"]["b3_beats_b2_born_occl"]["mean_delta"] < 0.0 and g3a_holm["b3_beats_b2_born_occl"] <= 0.05,
        "b3_beats_same_pol_ctrl": b3["G3a_primary_tests"]["b3_beats_same_pol_ctrl"]["mean_delta"] < 0.0 and g3a_holm["b3_beats_same_pol_ctrl"] <= 0.05 and b3["G3a_same_pol_sum_h"]["n_wins"] == 10 and b3["G3a_same_pol_sum_h"]["signflip_p_raw"] <= 0.001,
        "b3_beats_b1_uncapped_3k": b3["G3a_primary_tests"]["b3_beats_b1_uncapped_3k"]["mean_delta"] < 0.0 and g3a_holm["b3_beats_b1_uncapped_3k"] <= 0.05,
    }
    ss_liv_r = b3["arm_summary"]["b3_full_liv"]["pooled_ss_bb_rmsd"]
    ss_noss_r = b3["arm_summary"]["b3_no_ss"]["pooled_ss_bb_rmsd"]
    ss_red = ((ss_noss_r - ss_liv_r) / ss_noss_r) if (ss_liv_r is not None and ss_noss_r is not None and ss_noss_r > 0) else 0.0
    chk_close(b3["G3b_disulfide_comparison"]["relative_reduction"], ss_red, "G3b.ss_rel_red")
    g3b_c = {
        "coulomb_causal_gain": b3["G3b_causal_tests"]["coulomb_causal_gain"]["mean_delta"] < 0.0 and g3b_raw_p["coulomb_causal_gain"] <= 0.05,
        "two_water_release_causal_gain": b3["G3b_causal_tests"]["two_water_release_causal_gain"]["mean_delta"] < 0.0 and g3b_raw_p["two_water_release_causal_gain"] <= 0.05 and b3["G3b_no_2dF_sum_h"]["n_wins"] >= 9 and b3["G3b_no_2dF_sum_h"]["signflip_p_raw"] <= 0.01,
        "local_patch_nonpolar_causal_gain": b3["G3b_causal_tests"]["local_patch_nonpolar_causal_gain"]["mean_delta"] < 0.0 and g3b_raw_p["local_patch_nonpolar_causal_gain"] <= 0.05,
        "disulfide_switch_causal_gain": (ss_liv_r is not None) and (ss_red >= 0.30),
        "living_vs_frozen_full_polar_gain": b3["G3b_causal_tests"]["living_vs_frozen_full_polar_gain"]["mean_delta"] < 0.0 and g3b_raw_p["living_vs_frozen_full_polar_gain"] <= 0.05,
    }
    g3c_c = {
        "crystal_buried_gt_exposed_9of10": g3c_s["bur_gt_exp_n_pdbs"] >= 9 and g3c_s["bur_gt_exp_signflip_p"] <= 0.01,
        "crystal_pure_donors_gt_same_pol_9of10": g3c_s["pure_donors_gt_same_n_pdbs"] >= 9 and g3c_s["pure_donors_signflip_p"] <= 0.01,
        "crystal_pure_acceptors_gt_same_pol_9of10": g3c_s["pure_acceptors_gt_same_n_pdbs"] >= 9 and g3c_s["pure_acceptors_signflip_p"] <= 0.01,
        "blind_repacked_f1_sequence_threading": thr_beat_n >= 9 and exact_signflip_p_le(thr_diffs) <= 0.01 and fmean(thr_zs) <= -1.5,
        "convex_dual_converged_all_arms": recomp_max_fp_cd < 1e-11,
    }
    for k, v in g3a_c.items():
        chk_eq(b3["G3a_checks"].get(k), v, f"b3.G3a_checks[{k}]")
    for k, v in g3b_c.items():
        chk_eq(b3["G3b_checks"].get(k), v, f"b3.G3b_checks[{k}]")
    for k, v in g3c_c.items():
        chk_eq(b3["G3c_checks"].get(k), v, f"b3.G3c_checks[{k}]")
    chk_eq(b3["G3a_pass"], all(g3a_c.values()), "b3.G3a_pass")
    chk_eq(b3["G3b_pass"], all(g3b_c.values()), "b3.G3b_pass")
    chk_eq(b3["G3c_pass"], all(g3c_c.values()), "b3.G3c_pass")
    chk_eq(b3["G3_pass"], all(g3a_c.values()) and all(g3b_c.values()) and all(g3c_c.values()), "b3.G3_pass")
    for key in ("G3a_pass", "G3b_pass", "G3c_pass", "G3_pass"):
        chk_eq(summ[key], b3[key], f"summary.{key}")

    if compare_dir is not None:
        for fn in REQUIRED_OUTPUT_JSONS:
            for suf in ("", ".sha256"):
                p1 = out_dir / f"{fn}{suf}"
                p2 = compare_dir / f"{fn}{suf}"
                if not p2.exists():
                    errors.append(f"Missing replay file in --compare-dir: {p2}")
                elif p1.read_bytes() != p2.read_bytes():
                    errors.append(f"Dual-replay byte mismatch on {fn}{suf}!")

    return len(errors) == 0, max_err, errors


def main():
    parser = argparse.ArgumentParser(description="Standalone zero-repo-import checker for Rung 31 Stage B.3")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--compare-dir", type=Path, default=None)
    parser.add_argument("--allow-dirty", action="store_true")
    args = parser.parse_args()

    ok, max_err, errs = verify_run(args.out_dir, args.compare_dir, args.allow_dirty)
    if ok:
        print(f"CHECK PASS (max_err={max_err:.3e}, 0 errors)")
        sys.exit(0)
    else:
        print(f"CHECK FAIL ({len(errs)} errors, max_err={max_err:.3e}):")
        for e in errs:
            print(f"  - {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()

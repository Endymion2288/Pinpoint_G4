#!/usr/bin/env python3
"""Parallel 4-core merge, histogram aggregation, and V1-V4 validation for birks_flavour_study.

Supports:
  --mode smoke : Validates C1 4-chunk (100-evt) smoke gate incl. exact B5 Chunk-0 bit-closure.
  --mode full  : Merges C2 (40k nominal), C3 (pilot D5 cut/step), C4 (single-particle guns),
                 produces merged/*.parquet + microphysics_hists_40k.root + validation_report.json.

Fork-safety guarantee:
  PyROOT (`ROOT`) is NEVER imported in the parent process; all PyROOT histogram merging and
  combining executes exclusively inside `multiprocessing.get_context("spawn")` workers with
  `ROOT.TH1.AddDirectory(False)` and explicit `IsZombie()` checks.

Hard-fails (exit code 1) if any V1-V4, C3, or C4 invariant fails.
"""

from __future__ import annotations

import argparse
import json
import multiprocessing
import os
import shutil
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import uproot

DEFAULT_STUDY = Path("/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study")
DEFAULT_INDEX = Path("/eos/home-x/xcheng/FASER/Pinpoint/scint_audit_study/manifests/genie_slices/stage_inputs_index.parquet")
DEFAULT_B5 = Path("/eos/home-x/xcheng/FASER/Pinpoint/scint_audit_study/analysis/stageC_results/events_B5.parquet")

CATEGORIES = ("CC_nue", "CC_numu", "CC_nutau", "NC_nu")
CC_EXPECTED_ABSPDG = {"CC_nue": 11, "CC_numu": 13, "CC_nutau": 15}
GUN_ENERGIES_GEV = (10, 50, 160, 500, 1000, 2000)
FINE_EM_EVENT_COUNTS = {500: 50, 1000: 25, 2000: 25}

HIST_CHANNELS = (
    "e_prim_e",
    "e_had_pi0",
    "e_prim_mu",
    "e_other",
    "mu_prim",
    "mu_sec",
    "pi_K",
    "proton",
    "light_ion",
    "heavy_ion",
    "gamma",
)

HIST_EDEP_PREFIXES = (
    "h1_ekin_edep",
    "h2_q_dedx_edep",
    "h2_q_ekin_edep",
    "h2_q_steplen_edep",
    "h2_trkq_T0_edep",
)

HIST_DE_PREFIXES = (
    "h1_ekin_de",
    "h2_q_dedx_de",
    "h2_q_ekin_de",
    "h2_q_steplen_de",
    "h2_trkq_T0_de",
)

HIST_PREFIXES = (
    "h1_ekin_edep",
    "h1_ekin_de",
    "h2_q_dedx_edep",
    "h2_q_dedx_de",
    "h2_q_ekin_edep",
    "h2_q_ekin_de",
    "h2_q_steplen_edep",
    "h2_q_steplen_de",
    "h2_trkq_T0_edep",
    "h2_trkq_T0_de",
)

BUDGET_KEY_COLS = [
    "ancestry_class",
    "is_delayed",
    "step_pdg_cat",
    "parent_pdg_cat",
    "creator_proc_id",
    "root_pdg_cat",
    "root_proc_id",
    "root_mat_id",
    "birth_mat_id",
    "vtx_mat_id",
]

BUDGET_VAL_COLS = [
    "sum_edep_mev",
    "sum_vis_mev",
    "sum_niel_mev",
    "sum_steplen_mm",
    "n_steps",
]

SPDG_PREFIXES = (
    "spdg_eminus",
    "spdg_eplus",
    "spdg_mu",
    "spdg_pi",
    "spdg_k",
    "spdg_p",
    "spdg_light_ion",
    "spdg_heavy_ion",
    "spdg_other",
)

LEP_PROC_PREFIXES = (
    "lep_proc_ioni_w",
    "lep_proc_ioni_pvt",
    "lep_proc_ioni_other",
    "lep_proc_brem",
    "lep_proc_pair",
    "lep_proc_annihil",
    "lep_proc_nuc",
    "lep_proc_decay",
    "lep_proc_other",
)

TAU_BRANCH_PREFIXES = ("tau_dir", "tau_e", "tau_mu", "tau_had_em", "tau_had_nuc")

EDEP_VIS_SUBCHANNELS = (
    ("edep_all_mev", "vis_all_mev"),
    ("edep_charged_mev", "vis_charged_mev"),
    ("edep_gamma_mev", "vis_gamma_mev"),
    ("edep_prompt_mev", "vis_prompt_mev"),
    ("edep_delayed_mev", "vis_delayed_mev"),
    ("lep_dir_edep_mev", "lep_dir_vis_mev"),
    ("lep_ioni_edep_mev", "lep_ioni_vis_mev"),
    ("lep_em_edep_mev", "lep_em_vis_mev"),
    ("lep_all_edep_mev", "lep_all_vis_mev"),
    ("lep_em_prompt_edep_mev", "lep_em_prompt_vis_mev"),
    ("lep_all_prompt_edep_mev", "lep_all_prompt_vis_mev"),
    ("had_em_edep_mev", "had_em_vis_mev"),
    ("had_nuc_edep_mev", "had_nuc_vis_mev"),
    ("charm_edep_mev", "charm_vis_mev"),
    ("sec_mu_dir_edep_mev", "sec_mu_dir_vis_mev"),
    ("sec_mu_tree_edep_mev", "sec_mu_tree_vis_mev"),
)


def atomic_write_parquet(df: pd.DataFrame, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f"{dst.name}.tmp.{os.getpid()}")
    df.to_parquet(tmp, compression="snappy", index=False)
    os.replace(tmp, dst)


def atomic_write_json(obj: Any, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f"{dst.name}.tmp.{os.getpid()}")
    tmp.write_text(json.dumps(obj, indent=2))
    os.replace(tmp, dst)


def assign_ev_bin(ev_gev: np.ndarray) -> np.ndarray:
    bins = [0.0, 100.0, 300.0, 600.0, 1000.0, 2000.0, 1e9]
    labels = ["<100", "100-300", "300-600", "600-1000", "1000-2000", ">2000"]
    return np.asarray(pd.cut(ev_gev, bins=bins, labels=labels, right=False).astype(str))


def safe_ratio(num: np.ndarray, den: np.ndarray) -> np.ndarray:
    out = np.full(len(num), np.nan, dtype=np.float64)
    m = den > 0.0
    out[m] = num[m] / den[m]
    return out


def _decode_str_array(arr: Any) -> List[str]:
    out = []
    for x in arr:
        if isinstance(x, bytes):
            out.append(x.decode("utf-8", errors="ignore"))
        else:
            out.append(str(x))
    return out


def _empty_unknown_procs_df() -> pd.DataFrame:
    return pd.DataFrame({
        "proc_name": pd.Series(dtype="object"),
        "n_tracks": pd.Series(dtype="int64"),
        "sum_edep_mev": pd.Series(dtype="float64"),
        "sum_vis_mev": pd.Series(dtype="float64"),
    })


def validate_sim_meta(
    sm: Dict[str, Any],
    exp_cut: float,
    exp_step: float,
    ref_git_sha: Optional[str] = None,
) -> List[str]:
    """Validate all critical sim_meta provenance fields against expected values."""
    errs: List[str] = []
    if int(sm.get("birks_study_enabled", 0)) != 1:
        errs.append(f"birks_study_enabled={sm.get('birks_study_enabled')}!=1")
    if int(sm.get("birks_enabled", 0)) != 1:
        errs.append(f"birks_enabled={sm.get('birks_enabled')}!=1")
    if abs(float(sm.get("birks_kb_mm_per_mev", -1.0)) - 0.126) > 1e-6:
        errs.append(f"birks_kb_mm_per_mev={sm.get('birks_kb_mm_per_mev')}!=0.126")
    if str(sm.get("neutral_mode", "")) != "charged_plus_gamma":
        errs.append(f"neutral_mode={sm.get('neutral_mode')!r}!='charged_plus_gamma'")
    if abs(float(sm.get("prompt_gate_ns", -1.0)) - 100.0) > 1e-4:
        errs.append(f"prompt_gate_ns={sm.get('prompt_gate_ns')}!=100.0")
    if abs(float(sm.get("default_range_cut_mm", -1.0)) - exp_cut) > 1e-4:
        errs.append(f"default_range_cut_mm={sm.get('default_range_cut_mm')}!={exp_cut}")
    if abs(float(sm.get("scint_max_step_mm", -1.0)) - exp_step) > 1e-4:
        errs.append(f"scint_max_step_mm={sm.get('scint_max_step_mm')}!={exp_step}")
    sha = str(sm.get("g4_git_sha", "")).strip()
    if not sha or sha == "unknown":
        errs.append(f"invalid g4_git_sha={sha!r}")
    elif ref_git_sha is not None and sha != ref_git_sha:
        errs.append(f"g4_git_sha={sha!r}!=ref {ref_git_sha!r}")
    return errs


def _check_df_finiteness(df: pd.DataFrame, skip_cols: Tuple[str, ...] = ()) -> Dict[str, int]:
    skip = set(skip_cols)
    bad: Dict[str, int] = {}
    for c in df.columns:
        if c in skip:
            continue
        arr = df[c].to_numpy(dtype=np.float64)
        n_bad = int(np.sum(~np.isfinite(arr)))
        if n_bad > 0:
            bad[c] = n_bad
    return bad


def _read_chunk_worker(task: Tuple[str, str, int, int, int, str]) -> Dict[str, Any]:
    """Read one chunk ROOT file (events, budget, unknown_procs, sim_meta, birks_dict, all 10 hist sums)."""
    root_path, category, exp_first, exp_last, exp_n_rows, run_tag = task
    with uproot.open(root_path) as f:
        be_df = f["birks_events"].arrays(library="pd")
        bg_df = f["genealogy_budget"].arrays(library="pd")

        unk_tree = f["unknown_procs"]
        if int(unk_tree.num_entries) > 0:
            unk_raw = unk_tree.arrays(library="np")
            unk_df = pd.DataFrame({
                "proc_name": _decode_str_array(unk_raw["proc_name"]),
                "n_tracks": unk_raw["n_tracks"].astype(np.int64),
                "sum_edep_mev": unk_raw["sum_edep_mev"].astype(np.float64),
                "sum_vis_mev": unk_raw["sum_vis_mev"].astype(np.float64),
            })
        else:
            unk_df = _empty_unknown_procs_df()

        bd_raw = f["birks_dict"].arrays(library="np")
        bd_df = pd.DataFrame({
            "dict_kind": _decode_str_array(bd_raw["dict_kind"]),
            "code": bd_raw["code"].astype(np.int32),
            "name": _decode_str_array(bd_raw["name"]),
        })

        sm_raw = f["sim_meta"].arrays(library="np")
        sim_meta: Dict[str, Any] = {}
        for k, v in sm_raw.items():
            val = v[0] if len(v) > 0 else v
            if isinstance(val, bytes):
                val = val.decode("utf-8", errors="ignore")
            elif hasattr(val, "item"):
                val = val.item()
            sim_meta[k] = val

        # Strictly require BirksHists/ and ALL 110 histograms (10 prefixes x 11 channels)
        if "BirksHists" not in f:
            raise RuntimeError(f"{root_path}: missing BirksHists TDirectory")
        hdir = f["BirksHists"]
        h_integrals: Dict[str, float] = {pfx: 0.0 for pfx in HIST_PREFIXES}
        for pfx in HIST_PREFIXES:
            for ch in HIST_CHANNELS:
                hname = f"{pfx}_{ch}"
                if hname not in hdir:
                    raise RuntimeError(f"{root_path}: missing histogram BirksHists/{hname}")
                h_integrals[pfx] += float(np.sum(hdir[hname].values(flow=True)))

    if len(be_df) != exp_n_rows:
        raise RuntimeError(f"{root_path}: birks_events row count={len(be_df)} != expected {exp_n_rows}")

    be_df["truth_category"] = category
    be_df["run_tag"] = run_tag
    if exp_first >= 0:
        be_df["slice_entry"] = be_df["evt_id"].astype(np.int64)
        got_min = int(be_df["slice_entry"].min()) if len(be_df) else -1
        got_max = int(be_df["slice_entry"].max()) if len(be_df) else -1
        if got_min != exp_first or got_max != exp_last:
            raise RuntimeError(
                f"{root_path}: evt_id range [{got_min}, {got_max}] != expected [{exp_first}, {exp_last}]"
            )
    bg_df["truth_category"] = category

    return {
        "root_path": root_path,
        "category": category,
        "run_tag": run_tag,
        "events": be_df,
        "budget": bg_df,
        "unknown_procs": unk_df,
        "birks_dict": bd_df,
        "sim_meta": sim_meta,
        "hist_integrals": h_integrals,
    }


def _merge_flavour_hists_spawned(args: Tuple[str, List[str], str]) -> Tuple[str, str]:
    """Spawned-process PyROOT worker: sums BirksHists/* for one flavour into a temp ROOT file."""
    import ROOT  # type: ignore[import-not-found]

    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    cat, root_paths, out_tmp_root = args
    summed: Dict[str, Any] = {}

    for p in root_paths:
        tf = ROOT.TFile.Open(p, "READ")
        if not tf or tf.IsZombie():
            raise RuntimeError(f"Failed to open ROOT file for hist merge: {p}")
        hdir = tf.Get("BirksHists")
        if not hdir:
            tf.Close()
            raise RuntimeError(f"Missing BirksHists TDirectory in {p}")
        for pfx in HIST_PREFIXES:
            for ch in HIST_CHANNELS:
                hname = f"{pfx}_{ch}"
                obj = hdir.Get(hname)
                if not obj:
                    tf.Close()
                    raise RuntimeError(f"Missing histogram BirksHists/{hname} in {p}")
                if hname not in summed:
                    summed[hname] = obj.Clone(hname)
                else:
                    summed[hname].Add(obj)
        tf.Close()

    out_f = ROOT.TFile.Open(out_tmp_root, "RECREATE")
    if not out_f or out_f.IsZombie():
        raise RuntimeError(f"Failed to create temp histogram ROOT file: {out_tmp_root}")
    out_f.cd()
    for hname, h in summed.items():
        h.Write(hname)
    out_f.Close()
    return cat, out_tmp_root


def _combine_flavour_hists_spawned(args: Tuple[List[Tuple[str, str]], str]) -> str:
    """Spawned-process PyROOT combiner: writes CC_nue..NC_nu + ALL/ into dst_root atomically."""
    import ROOT  # type: ignore[import-not-found]

    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    flavour_tmp_items, dst_root_str = args
    dst_root = Path(dst_root_str)
    dst_root.parent.mkdir(parents=True, exist_ok=True)
    tmp_combined = dst_root.with_name(f"{dst_root.name}.tmp.{os.getpid()}")

    out_f = ROOT.TFile.Open(str(tmp_combined), "RECREATE")
    if not out_f or out_f.IsZombie():
        raise RuntimeError(f"Failed to create combined histogram ROOT file: {tmp_combined}")

    all_summed: Dict[str, Any] = {}
    for cat, tmp_path in flavour_tmp_items:
        tf = ROOT.TFile.Open(tmp_path, "READ")
        if not tf or tf.IsZombie():
            out_f.Close()
            raise RuntimeError(f"Failed to reopen temp flavour ROOT file: {tmp_path}")
        cdir = out_f.mkdir(cat)
        if not cdir:
            tf.Close()
            out_f.Close()
            raise RuntimeError(f"Failed to create TDirectory '{cat}' in {tmp_combined}")
        for pfx in HIST_PREFIXES:
            for ch in HIST_CHANNELS:
                hname = f"{pfx}_{ch}"
                obj = tf.Get(hname)
                if not obj:
                    tf.Close()
                    out_f.Close()
                    raise RuntimeError(f"Missing {hname} in temp file {tmp_path}")
                cdir.cd()
                obj.Write(hname)
                if hname not in all_summed:
                    all_summed[hname] = obj.Clone(hname)
                else:
                    all_summed[hname].Add(obj)
        tf.Close()

    adir = out_f.mkdir("ALL")
    if not adir:
        out_f.Close()
        raise RuntimeError(f"Failed to create TDirectory 'ALL' in {tmp_combined}")
    adir.cd()
    for hname, h in all_summed.items():
        h.Write(hname)
    out_f.Close()
    os.replace(tmp_combined, dst_root)
    return str(dst_root)


def verify_combined_hist_root_uproot(dst_root: Path) -> Dict[str, Dict[str, float]]:
    """Re-read final microphysics_hists_40k.root via uproot and compute flow-inclusive sums for all 5 dirs x 10 prefixes."""
    expected_dirs = list(CATEGORIES) + ["ALL"]
    out: Dict[str, Dict[str, float]] = {}
    with uproot.open(str(dst_root)) as f:
        for dname in expected_dirs:
            if dname not in f:
                raise RuntimeError(f"{dst_root}: missing TDirectory '{dname}'")
            hdir = f[dname]
            sums: Dict[str, float] = {pfx: 0.0 for pfx in HIST_PREFIXES}
            for pfx in HIST_PREFIXES:
                for ch in HIST_CHANNELS:
                    hname = f"{pfx}_{ch}"
                    if hname not in hdir:
                        raise RuntimeError(f"{dst_root}: missing histogram '{dname}/{hname}'")
                    sums[pfx] += float(np.sum(hdir[hname].values(flow=True)))
            out[dname] = sums
    return out


def build_combined_hist_root(
    flavour_files: Dict[str, List[str]],
    dst_root: Path,
    tmp_dir: Path,
    workers: int,
) -> Dict[str, Dict[str, float]]:
    """Fork-safe spawned PyROOT histogram merge + uproot verification of final microphysics_hists_40k.root."""
    mp_spawn = multiprocessing.get_context("spawn")
    tasks = [
        (cat, flavour_files[cat], str(tmp_dir / f"hists_{cat}.root"))
        for cat in CATEGORIES
        if cat in flavour_files and flavour_files[cat]
    ]
    flavour_tmp: Dict[str, str] = {}
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks)), mp_context=mp_spawn) as ex:
        for cat, tmp_p in ex.map(_merge_flavour_hists_spawned, tasks):
            flavour_tmp[cat] = tmp_p

    ordered_items = [(cat, flavour_tmp[cat]) for cat in CATEGORIES if cat in flavour_tmp]
    with ProcessPoolExecutor(max_workers=1, mp_context=mp_spawn) as ex:
        ex.submit(_combine_flavour_hists_spawned, (ordered_items, str(dst_root))).result()

    return verify_combined_hist_root_uproot(dst_root)


def build_dict_maps(bd_df: pd.DataFrame) -> Dict[str, Dict[int, str]]:
    maps: Dict[str, Dict[int, str]] = {}
    for _, row in bd_df.iterrows():
        maps.setdefault(str(row["dict_kind"]), {})[int(row["code"])] = str(row["name"])
    return maps


def check_dict_consistency(results: List[Dict[str, Any]], bd_ref: pd.DataFrame) -> bool:
    for r in results:
        bd_i = r["birks_dict"].sort_values(["dict_kind", "code"]).reset_index(drop=True)
        if not bd_ref.equals(bd_i):
            return False
    return True


def add_event_derived_columns(df: pd.DataFrame, dict_maps: Dict[str, Dict[int, str]]) -> pd.DataFrame:
    mat_map = dict_maps.get("mat", {})
    df["vtx_mat_name"] = df["vtx_mat_id"].map(lambda c: mat_map.get(int(c), "UNKNOWN"))
    if "beam_energy_gev" in df.columns:
        df["Ev_bin"] = assign_ev_bin(df["beam_energy_gev"].to_numpy(dtype=np.float64))
    elif "Ev" in df.columns:
        df["Ev_bin"] = assign_ev_bin(df["Ev"].to_numpy(dtype=np.float64))
    else:
        df["Ev_bin"] = assign_ev_bin(df["nu_E_gev"].to_numpy(dtype=np.float64))

    ed_all = df["edep_all_mev"].to_numpy(dtype=np.float64)
    vi_all = df["vis_all_mev"].to_numpy(dtype=np.float64)
    ed_ch = df["edep_charged_mev"].to_numpy(dtype=np.float64)
    vi_ch = df["vis_charged_mev"].to_numpy(dtype=np.float64)

    df["vis_over_edep_all"] = safe_ratio(vi_all, ed_all)
    df["vis_over_edep_charged"] = safe_ratio(vi_ch, ed_ch)
    df["f_lep_all"] = safe_ratio(df["lep_all_edep_mev"].to_numpy(dtype=np.float64), ed_all)
    df["f_lep_em"] = safe_ratio(df["lep_em_edep_mev"].to_numpy(dtype=np.float64), ed_all)
    df["had_tot_edep_mev"] = (
        df["had_em_edep_mev"] + df["had_nuc_edep_mev"] + df["charm_edep_mev"]
    )
    df["had_tot_vis_mev"] = (
        df["had_em_vis_mev"] + df["had_nuc_vis_mev"] + df["charm_vis_mev"]
    )
    df["is_antineutrino"] = df["nu_pdg"] < 0
    return df


def decode_budget_labels(bg: pd.DataFrame, dict_maps: Dict[str, Dict[int, str]]) -> pd.DataFrame:
    anc_map = dict_maps.get("ancestry", {})
    pdg_map = dict_maps.get("pdg_cat", {})
    proc_map = dict_maps.get("proc", {})
    mat_map = dict_maps.get("mat", {})

    bg["sum_de_mev"] = bg["sum_edep_mev"] - bg["sum_vis_mev"]
    bg["ancestry_name"] = bg["ancestry_class"].map(lambda c: anc_map.get(int(c), "UNKNOWN"))
    bg["step_pdg_name"] = bg["step_pdg_cat"].map(lambda c: pdg_map.get(int(c), "OTHER"))
    bg["parent_pdg_name"] = bg["parent_pdg_cat"].map(lambda c: pdg_map.get(int(c), "OTHER"))
    bg["creator_proc_name"] = bg["creator_proc_id"].map(lambda c: proc_map.get(int(c), "OTHER"))
    bg["root_pdg_name"] = bg["root_pdg_cat"].map(lambda c: pdg_map.get(int(c), "OTHER"))
    bg["root_proc_name"] = bg["root_proc_id"].map(lambda c: proc_map.get(int(c), "OTHER"))
    bg["root_mat_name"] = bg["root_mat_id"].map(lambda c: mat_map.get(int(c), "UNKNOWN"))
    bg["birth_mat_name"] = bg["birth_mat_id"].map(lambda c: mat_map.get(int(c), "UNKNOWN"))
    bg["vtx_mat_name"] = bg["vtx_mat_id"].map(lambda c: mat_map.get(int(c), "UNKNOWN"))
    return bg


def check_event_closures_v3(df: pd.DataFrame, tol: float = 1e-9) -> Dict[str, Any]:
    """Verify all per-event algebraic sum-closure, monotonicity, and physical-bound invariants."""
    if len(df) == 0:
        return {"passed": False, "tol": tol, "error": "empty DataFrame", "max_rel_errors": {}}

    ed_all = df["edep_all_mev"].to_numpy(dtype=np.float64)
    vi_all = df["vis_all_mev"].to_numpy(dtype=np.float64)
    scale = np.maximum(1.0, np.abs(ed_all))

    def max_rel_err(lhs: np.ndarray, rhs: np.ndarray) -> float:
        return float(np.max(np.abs(lhs - rhs) / scale))

    checks: Dict[str, float] = {}
    checks["charged_plus_gamma_edep"] = max_rel_err(df["edep_charged_mev"].to_numpy() + df["edep_gamma_mev"].to_numpy(), ed_all)
    checks["charged_plus_gamma_vis"] = max_rel_err(df["vis_charged_mev"].to_numpy() + df["vis_gamma_mev"].to_numpy(), vi_all)
    checks["prompt_plus_delayed_edep"] = max_rel_err(df["edep_prompt_mev"].to_numpy() + df["edep_delayed_mev"].to_numpy(), ed_all)
    checks["prompt_plus_delayed_vis"] = max_rel_err(df["vis_prompt_mev"].to_numpy() + df["vis_delayed_mev"].to_numpy(), vi_all)

    anc_ed = (
        df["lep_all_edep_mev"].to_numpy()
        + df["had_em_edep_mev"].to_numpy()
        + df["had_nuc_edep_mev"].to_numpy()
        + df["charm_edep_mev"].to_numpy()
    )
    anc_vi = (
        df["lep_all_vis_mev"].to_numpy()
        + df["had_em_vis_mev"].to_numpy()
        + df["had_nuc_vis_mev"].to_numpy()
        + df["charm_vis_mev"].to_numpy()
    )
    checks["ancestry_sum_edep"] = max_rel_err(anc_ed, ed_all)
    checks["ancestry_sum_vis"] = max_rel_err(anc_vi, vi_all)

    spdg_ed = sum(df[f"{p}_edep_mev"].to_numpy(dtype=np.float64) for p in SPDG_PREFIXES) + df["edep_gamma_mev"].to_numpy(dtype=np.float64)
    spdg_vi = sum(df[f"{p}_vis_mev"].to_numpy(dtype=np.float64) for p in SPDG_PREFIXES) + df["vis_gamma_mev"].to_numpy(dtype=np.float64)
    checks["spdg_plus_gamma_edep"] = max_rel_err(spdg_ed, ed_all)
    checks["spdg_plus_gamma_vis"] = max_rel_err(spdg_vi, vi_all)

    lp_ed = df["lep_dir_edep_mev"].to_numpy(dtype=np.float64) + sum(
        df[f"{p}_edep_mev"].to_numpy(dtype=np.float64) for p in LEP_PROC_PREFIXES
    )
    lp_vi = df["lep_dir_vis_mev"].to_numpy(dtype=np.float64) + sum(
        df[f"{p}_vis_mev"].to_numpy(dtype=np.float64) for p in LEP_PROC_PREFIXES
    )
    checks["lep_proc_sum_edep"] = max_rel_err(lp_ed, df["lep_all_edep_mev"].to_numpy(dtype=np.float64))
    checks["lep_proc_sum_vis"] = max_rel_err(lp_vi, df["lep_all_vis_mev"].to_numpy(dtype=np.float64))

    # Tau branch closure on |lep_true_pdg| == 15
    tau_mask = df["lep_true_pdg"].abs().to_numpy() == 15
    if np.any(tau_mask):
        t_ed = sum(df.loc[tau_mask, f"{p}_edep_mev"].to_numpy(dtype=np.float64) for p in TAU_BRANCH_PREFIXES)
        t_vi = sum(df.loc[tau_mask, f"{p}_vis_mev"].to_numpy(dtype=np.float64) for p in TAU_BRANCH_PREFIXES)
        t_sc = np.maximum(1.0, np.abs(df.loc[tau_mask, "edep_all_mev"].to_numpy(dtype=np.float64)))
        checks["tau_branches_edep"] = float(np.max(np.abs(t_ed - df.loc[tau_mask, "lep_all_edep_mev"].to_numpy(dtype=np.float64)) / t_sc))
        checks["tau_branches_vis"] = float(np.max(np.abs(t_vi - df.loc[tau_mask, "lep_all_vis_mev"].to_numpy(dtype=np.float64)) / t_sc))
    else:
        checks["tau_branches_edep"] = 0.0
        checks["tau_branches_vis"] = 0.0

    # Scope monotonicity: lep_dir <= lep_ioni <= lep_em <= lep_all & prompt <= total
    for kind in ("edep", "vis"):
        d0 = df[f"lep_dir_{kind}_mev"].to_numpy(dtype=np.float64)
        d1 = df[f"lep_ioni_{kind}_mev"].to_numpy(dtype=np.float64)
        d2 = df[f"lep_em_{kind}_mev"].to_numpy(dtype=np.float64)
        d3 = df[f"lep_all_{kind}_mev"].to_numpy(dtype=np.float64)
        dp_em = df[f"lep_em_prompt_{kind}_mev"].to_numpy(dtype=np.float64)
        dp_all = df[f"lep_all_prompt_{kind}_mev"].to_numpy(dtype=np.float64)
        checks[f"mono_{kind}_dir_gt_ioni"] = float(np.max(np.maximum(0.0, d0 - d1) / scale))
        checks[f"mono_{kind}_ioni_gt_em"] = float(np.max(np.maximum(0.0, d1 - d2) / scale))
        checks[f"mono_{kind}_em_gt_all"] = float(np.max(np.maximum(0.0, d2 - d3) / scale))
        checks[f"prompt_{kind}_em_gt_em"] = float(np.max(np.maximum(0.0, dp_em - d2) / scale))
        checks[f"prompt_{kind}_all_gt_all"] = float(np.max(np.maximum(0.0, dp_all - d3) / scale))

    # Physical bounds: edep >= 0, vis >= 0, vis <= edep across all key sub-channels
    max_neg_ed = 0.0
    max_neg_vi = 0.0
    max_vi_gt_ed = 0.0
    for ed_col, vi_col in EDEP_VIS_SUBCHANNELS:
        e_arr = df[ed_col].to_numpy(dtype=np.float64)
        v_arr = df[vi_col].to_numpy(dtype=np.float64)
        max_neg_ed = max(max_neg_ed, float(np.max(np.maximum(0.0, -e_arr) / scale)))
        max_neg_vi = max(max_neg_vi, float(np.max(np.maximum(0.0, -v_arr) / scale)))
        max_vi_gt_ed = max(max_vi_gt_ed, float(np.max(np.maximum(0.0, v_arr - e_arr) / scale)))
    checks["neg_edep_subchannels"] = max_neg_ed
    checks["neg_vis_subchannels"] = max_neg_vi
    checks["vis_gt_edep_subchannels"] = max_vi_gt_ed

    passed = all(np.isfinite(v) and v <= tol for v in checks.values())
    return {"passed": passed, "tol": tol, "max_rel_errors": checks}


def run_v2_b5_parity(
    merged_df: pd.DataFrame,
    b5_path: Path,
    is_full: bool,
) -> Dict[str, Any]:
    """V2: Event-by-event & distributional parity vs scint_audit_study events_B5.parquet."""
    if not b5_path.is_file():
        return {"passed": False, "error": f"Missing B5 reference Parquet: {b5_path}"}

    b5_cols = [
        "truth_category",
        "slice_entry",
        "sum_edep_mev",
        "sum_vis_edep_mev",
        "sum_neutral_gamma_edep_mev",
        "sum_neutral_neutron_edep_mev",
        "vis_over_edep",
    ]
    b5 = pd.read_parquet(b5_path, columns=b5_cols)
    cmp = merged_df[
        [
            "truth_category",
            "slice_entry",
            "edep_charged_mev",
            "vis_charged_mev",
            "edep_gamma_mev",
            "edep_neutral_n_mev",
            "vis_over_edep_charged",
        ]
    ].merge(b5, on=["truth_category", "slice_entry"], how="inner", validate="one_to_one")

    if len(cmp) != len(merged_df):
        return {
            "passed": False,
            "error": f"B5 join mismatch: matched {len(cmp)} vs {len(merged_df)}",
        }

    ed_new = cmp["edep_charged_mev"].to_numpy(dtype=np.float64)
    ed_b5 = cmp["sum_edep_mev"].to_numpy(dtype=np.float64)
    vi_new = cmp["vis_charged_mev"].to_numpy(dtype=np.float64)
    vi_b5 = cmp["sum_vis_edep_mev"].to_numpy(dtype=np.float64)

    rel_ed = np.abs(ed_new - ed_b5) / np.maximum(ed_b5, 1.0)
    rel_vi = np.abs(vi_new - vi_b5) / np.maximum(vi_b5, 1.0)

    ng_new = float(cmp["edep_gamma_mev"].sum())
    ng_b5 = float(cmp["sum_neutral_gamma_edep_mev"].sum())
    nn_new = float(cmp["edep_neutral_n_mev"].sum())
    nn_b5 = float(cmp["sum_neutral_neutron_edep_mev"].sum())

    ev_metrics = {
        "n_matched": int(len(cmp)),
        "edep_rel_med": float(np.median(rel_ed)),
        "edep_rel_p95": float(np.quantile(rel_ed, 0.95)),
        "edep_rel_p99": float(np.quantile(rel_ed, 0.99)),
        "edep_rel_max": float(np.max(rel_ed)),
        "edep_frac_lt_1e5": float(np.mean(rel_ed < 1e-5)),
        "vis_rel_med": float(np.median(rel_vi)),
        "vis_rel_p95": float(np.quantile(rel_vi, 0.95)),
        "vis_rel_p99": float(np.quantile(rel_vi, 0.99)),
        "vis_rel_max": float(np.max(rel_vi)),
        "vis_frac_lt_1e5": float(np.mean(rel_vi < 1e-5)),
        "sum_edep_rel_diff": float(abs(ed_new.sum() - ed_b5.sum()) / max(1.0, ed_b5.sum())),
        "sum_vis_rel_diff": float(abs(vi_new.sum() - vi_b5.sum()) / max(1.0, vi_b5.sum())),
        "sum_neutral_gamma_new_mev": ng_new,
        "sum_neutral_gamma_b5_mev": ng_b5,
        "neutral_gamma_rel_diff": float(abs(ng_new - ng_b5) / max(1.0, ng_b5)),
        "sum_neutral_n_new_mev": nn_new,
        "sum_neutral_n_b5_mev": nn_b5,
        "neutral_n_rel_diff": float(abs(nn_new - nn_b5) / max(1.0, nn_b5)),
    }

    med_tol = 0.005 if is_full else 0.05
    cat_sum_tol = 0.015 if is_full else None
    tot_sum_tol = 0.01 if is_full else 0.25

    per_flavour: Dict[str, Any] = {}
    dist_ok = True
    for cat in CATEGORIES:
        cat_df = cmp[cmp["truth_category"] == cat]
        sub = cat_df[cat_df["edep_charged_mev"] > 10.0]
        sub_b5 = cat_df[cat_df["sum_edep_mev"] > 10.0]
        med_new = float(sub["vis_over_edep_charged"].median()) if len(sub) else float("nan")
        med_b5 = float(sub_b5["vis_over_edep"].median()) if len(sub_b5) else float("nan")
        diff_med = abs(med_new - med_b5) if np.isfinite(med_new) and np.isfinite(med_b5) else float("inf")

        s_ed_new = float(cat_df["edep_charged_mev"].sum())
        s_ed_b5 = float(cat_df["sum_edep_mev"].sum())
        s_vi_new = float(cat_df["vis_charged_mev"].sum())
        s_vi_b5 = float(cat_df["sum_vis_edep_mev"].sum())
        cat_ed_rel = abs(s_ed_new - s_ed_b5) / max(1.0, s_ed_b5)
        cat_vi_rel = abs(s_vi_new - s_vi_b5) / max(1.0, s_vi_b5)

        if diff_med >= med_tol:
            dist_ok = False
        if cat_sum_tol is not None and (cat_ed_rel >= cat_sum_tol or cat_vi_rel >= cat_sum_tol):
            dist_ok = False

        per_flavour[cat] = {
            "n_gt10_new": int(len(sub)),
            "n_gt10_b5": int(len(sub_b5)),
            "med_vis_over_edep_new": round(med_new, 6),
            "med_vis_over_edep_b5": round(med_b5, 6),
            "abs_med_diff": round(diff_med, 6),
            "mean_edep_new_mev": round(float(cat_df["edep_charged_mev"].mean()), 3),
            "mean_edep_b5_mev": round(float(cat_df["sum_edep_mev"].mean()), 3),
            "sum_edep_rel_diff": round(cat_ed_rel, 6),
            "sum_vis_rel_diff": round(cat_vi_rel, 6),
        }

    tot_ok = (
        ev_metrics["sum_edep_rel_diff"] < tot_sum_tol
        and ev_metrics["sum_vis_rel_diff"] < tot_sum_tol
    )
    return {
        "passed": bool(tot_ok and dist_ok),
        "rng_mode": "independent_157c7ac_stream",
        "thresholds": {
            "per_flavour_med_tol": med_tol,
            "per_flavour_sum_rel_tol": cat_sum_tol,
            "total_sum_rel_tol": tot_sum_tol,
        },
        "event_by_event": ev_metrics,
        "per_flavour": per_flavour,
    }


def run_v4_genealogy_hygiene(
    merged_df: pd.DataFrame,
    unk_df: pd.DataFrame,
) -> Dict[str, Any]:
    """V4: Zero unknown_procs edep, zero NC Dalitz leakage, 100% CC lepton & index truth parity."""
    tot_edep = float(merged_df["edep_all_mev"].sum())
    unk_edep = float(unk_df["sum_edep_mev"].sum()) if len(unk_df) else 0.0
    unk_tracks = int(unk_df["n_tracks"].sum()) if len(unk_df) else 0
    unk_frac = unk_edep / max(1.0, tot_edep)
    unk_list = (
        unk_df.groupby("proc_name", as_index=False)[["n_tracks", "sum_edep_mev", "sum_vis_mev"]]
        .sum()
        .to_dict(orient="records")
        if len(unk_df)
        else []
    )

    nc = merged_df[merged_df["truth_category"] == "NC_nu"]
    nc_bad_tid = int((nc["lep_track_id"] != -1).sum())
    nc_bad_pdg = int((nc["lep_true_pdg"] != 0).sum())
    nc_bad_edep = int((nc["lep_all_edep_mev"] != 0.0).sum())
    nc_bad_vis = int((nc["lep_all_vis_mev"] != 0.0).sum())

    cc_checks: Dict[str, Any] = {}
    cc_ok = True
    max_aborted_cc_allowed = 5
    for cat, exp_abs_pdg in CC_EXPECTED_ABSPDG.items():
        sub = merged_df[merged_df["truth_category"] == cat]
        aborted_entries = sorted(
            sub.loc[sub["lep_track_id"] <= 0, "slice_entry"].astype(int).tolist()
        )
        bad_tid = len(aborted_entries)
        bad_fsl = int((sub["lep_true_pdg"] != sub["fsl_pdg"]).sum())
        bad_abs = int((sub["lep_true_pdg"].abs() != exp_abs_pdg).sum())
        if bad_tid > max_aborted_cc_allowed or bad_fsl or bad_abs:
            cc_ok = False
        cc_checks[cat] = {
            "n": int(len(sub)),
            "bad_lep_track_id": bad_tid,
            "max_aborted_cc_allowed": max_aborted_cc_allowed,
            "aborted_cc_entries": aborted_entries,
            "bad_pdg_vs_fsl": bad_fsl,
            "bad_abs_pdg": bad_abs,
        }

    # Generator-vs-index truth parity across all rows
    idx_parity = {
        "bad_nu_pdg": int((merged_df["nu_pdg"] != merged_df["neu"]).sum()),
        "bad_fsl_pdg": int((merged_df["fsl_pdg"] != merged_df["fspl"]).sum()),
        "bad_is_cc": int((merged_df["is_cc"] != merged_df["cc"]).sum()),
        "bad_is_nc": int((merged_df["is_nc"] != merged_df["nc"]).sum()),
    }
    idx_ok = all(v == 0 for v in idx_parity.values())

    nc_ok = (nc_bad_tid == 0) and (nc_bad_pdg == 0) and (nc_bad_edep == 0) and (nc_bad_vis == 0)
    unk_ok = unk_frac <= 1e-4
    return {
        "passed": bool(nc_ok and cc_ok and idx_ok and unk_ok),
        "unknown_procs_warning": bool(unk_tracks > 0 or unk_edep > 0.0),
        "unknown_procs_total_tracks": unk_tracks,
        "unknown_procs_total_edep_mev": unk_edep,
        "unknown_procs_edep_frac": unk_frac,
        "unknown_procs_rows": unk_list,
        "nc_nu": {
            "n": int(len(nc)),
            "bad_lep_track_id": nc_bad_tid,
            "bad_lep_true_pdg": nc_bad_pdg,
            "nonzero_lep_all_edep": nc_bad_edep,
            "nonzero_lep_all_vis": nc_bad_vis,
        },
        "cc_flavours": cc_checks,
        "index_truth_parity": idx_parity,
    }


def merge_pilot_d5(
    study_dir: Path,
    nominal_40k: pd.DataFrame,
    index_df: pd.DataFrame,
    dict_maps: Dict[str, Dict[int, str]],
    bd_ref: pd.DataFrame,
    ref_git_sha: str,
    workers: int,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Merge 32 C3 pilot chunks (D5_cut005 & D5_cut005_step02) + paired nominal 0..499."""
    pdir = study_dir / "sim_outputs" / "pilot_d5_cut_step"
    tasks: List[Tuple[str, str, int, int, int, str]] = []
    missing: List[str] = []
    for tag in ("D5_cut005", "D5_cut005_step02"):
        for cat in CATEGORIES:
            for first in range(0, 500, 125):
                last = first + 124
                p = pdir / f"{tag}_{cat}_f{first}_l{last}.root"
                if not p.is_file():
                    missing.append(p.name)
                else:
                    tasks.append((str(p), cat, first, last, 125, tag))

    if missing:
        raise FileNotFoundError(f"Missing {len(missing)} C3 pilot chunks (first 5: {missing[:5]})")

    with ProcessPoolExecutor(max_workers=workers) as ex:
        res_list = list(ex.map(_read_chunk_worker, tasks))

    dict_ok = check_dict_consistency(res_list, bd_ref)
    sim_meta_errs: List[str] = []
    ev_parts = []
    unk_parts = []

    for r in res_list:
        df_c = r["events"]
        sm = r["sim_meta"]
        exp_step = 0.2 if r["run_tag"] == "D5_cut005_step02" else 0.0
        errs = validate_sim_meta(sm, exp_cut=0.05, exp_step=exp_step, ref_git_sha=ref_git_sha)
        if errs:
            sim_meta_errs.append(f"{Path(r['root_path']).name}: {'; '.join(errs)}")
        df_c["config_id"] = r["run_tag"]
        df_c["range_cut_mm"] = float(sm.get("default_range_cut_mm", -1.0))
        df_c["scint_max_step_mm"] = float(sm.get("scint_max_step_mm", -1.0))
        ev_parts.append(df_c)
        unk_parts.append(r["unknown_procs"])

    pilot_raw = pd.concat(ev_parts, ignore_index=True)
    pilot_unk = pd.concat(unk_parts, ignore_index=True)
    w_true_nan_count = int(np.sum(~np.isfinite(pilot_raw["W_true"].to_numpy(dtype=np.float64))))
    nan_cols = _check_df_finiteness(pilot_raw, skip_cols=("truth_category", "run_tag", "config_id", "W_true"))
    v3_pilot = check_event_closures_v3(pilot_raw)
    unk_edep = float(pilot_unk["sum_edep_mev"].sum()) if len(pilot_unk) else 0.0
    unk_frac = unk_edep / max(1.0, float(pilot_raw["edep_all_mev"].sum()))

    joined_parts = []
    for tag in ("D5_cut005", "D5_cut005_step02"):
        sub = pilot_raw[pilot_raw["config_id"] == tag].copy()
        m = index_df.merge(sub, on=["truth_category", "slice_entry"], how="inner", validate="one_to_one")
        m = add_event_derived_columns(m, dict_maps)
        joined_parts.append(m)

    nom_sub = nominal_40k[nominal_40k["slice_entry"] < 500].copy()
    nom_sub["config_id"] = "nominal"
    nom_sub["range_cut_mm"] = 0.7
    nom_sub["scint_max_step_mm"] = 0.0
    joined_parts.insert(0, nom_sub)

    out_df = pd.concat(joined_parts, ignore_index=True)
    out_df = out_df.sort_values(["config_id", "truth_category", "slice_entry"]).reset_index(drop=True)

    n_ok = len(out_df) == 6000
    sm_ok = len(sim_meta_errs) == 0
    nan_ok = (len(nan_cols) == 0) and (w_true_nan_count <= 20)
    unk_ok = unk_frac <= 1e-4
    summary = {
        "passed": bool(n_ok and sm_ok and dict_ok and nan_ok and unk_ok and v3_pilot["passed"]),
        "n_rows": int(len(out_df)),
        "expected_rows": 6000,
        "sim_meta_verified": sm_ok,
        "sim_meta_errors": sim_meta_errs[:10],
        "birks_dict_consistent": dict_ok,
        "nan_or_inf_columns": nan_cols,
        "w_true_nan_count": w_true_nan_count,
        "w_true_nan_max_allowed": 20,
        "unknown_procs_edep_frac": unk_frac,
        "v3_closures": v3_pilot,
    }
    return out_df, summary


def merge_single_guns(
    study_dir: Path,
    dict_maps: Dict[str, Dict[int, str]],
    bd_ref: pd.DataFrame,
    ref_git_sha: str,
    workers: int,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Merge 24 C4 monoenergetic e-/mu- sanity gun chunks (2,200 events total)."""
    gdir = study_dir / "sim_outputs" / "single_gun_sanity"
    tasks: List[Tuple[str, str, int, int, int, str]] = []
    meta_by_tag: Dict[str, Tuple[str, str, float, int]] = {}
    missing: List[str] = []
    expected_total = 0

    for cfg in ("nom", "fine"):
        for ptag, pname in (("em", "e-"), ("mum", "mu-")):
            for e_gev in GUN_ENERGIES_GEV:
                tag = f"GUN_{cfg}_{ptag}_{e_gev}GeV"
                n_exp = FINE_EM_EVENT_COUNTS.get(e_gev, 100) if (cfg == "fine" and ptag == "em") else 100
                expected_total += n_exp
                p = gdir / f"{tag}.root"
                meta_by_tag[tag] = (cfg, pname, float(e_gev), n_exp)
                if not p.is_file():
                    missing.append(p.name)
                else:
                    tasks.append((str(p), f"gun_{ptag}", -1, -1, n_exp, tag))

    if missing:
        raise FileNotFoundError(f"Missing {len(missing)} C4 gun files (first 5: {missing[:5]})")

    with ProcessPoolExecutor(max_workers=workers) as ex:
        res_list = list(ex.map(_read_chunk_worker, tasks))

    dict_ok = check_dict_consistency(res_list, bd_ref)
    sim_meta_errs: List[str] = []
    parts = []
    unk_parts = []
    bad_lep_tid = 0
    bad_lep_pdg = 0

    for r in res_list:
        df_g = r["events"]
        cfg, pname, e_gev, _ = meta_by_tag[r["run_tag"]]
        sm = r["sim_meta"]
        exp_cut = 0.05 if cfg == "fine" else 0.7
        exp_step = 0.2 if cfg == "fine" else 0.0
        errs = validate_sim_meta(sm, exp_cut=exp_cut, exp_step=exp_step, ref_git_sha=ref_git_sha)
        if errs:
            sim_meta_errs.append(f"{Path(r['root_path']).name}: {'; '.join(errs)}")

        exp_pdg = 11 if pname == "e-" else 13
        bad_lep_tid += int((df_g["lep_track_id"] <= 0).sum())
        bad_lep_pdg += int((df_g["lep_true_pdg"] != exp_pdg).sum())

        df_g["config_id"] = cfg
        df_g["particle"] = pname
        df_g["beam_energy_gev"] = e_gev
        df_g["range_cut_mm"] = float(sm.get("default_range_cut_mm", -1.0))
        df_g["scint_max_step_mm"] = float(sm.get("scint_max_step_mm", -1.0))
        df_g = add_event_derived_columns(df_g, dict_maps)
        df_g["vis_over_edep_lep_em"] = safe_ratio(
            df_g["lep_em_vis_mev"].to_numpy(dtype=np.float64),
            df_g["lep_em_edep_mev"].to_numpy(dtype=np.float64),
        )
        df_g["vis_over_edep_lep_dir"] = safe_ratio(
            df_g["lep_dir_vis_mev"].to_numpy(dtype=np.float64),
            df_g["lep_dir_edep_mev"].to_numpy(dtype=np.float64),
        )
        df_g["vis_over_edep_lep_ioni"] = safe_ratio(
            df_g["lep_ioni_vis_mev"].to_numpy(dtype=np.float64),
            df_g["lep_ioni_edep_mev"].to_numpy(dtype=np.float64),
        )
        parts.append(df_g)
        unk_parts.append(r["unknown_procs"])

    out_df = pd.concat(parts, ignore_index=True)
    gun_unk = pd.concat(unk_parts, ignore_index=True)
    raw_skip = (
        "truth_category", "run_tag", "config_id", "particle", "vtx_mat_name", "Ev_bin",
        "vis_over_edep_all", "vis_over_edep_charged", "f_lep_all", "f_lep_em",
        "vis_over_edep_lep_em", "vis_over_edep_lep_dir", "vis_over_edep_lep_ioni",
    )
    nan_cols = _check_df_finiteness(out_df, skip_cols=raw_skip)
    v3_gun = check_event_closures_v3(out_df)
    unk_edep = float(gun_unk["sum_edep_mev"].sum()) if len(gun_unk) else 0.0
    unk_frac = unk_edep / max(1.0, float(out_df["edep_all_mev"].sum()))

    n_ok = len(out_df) == expected_total
    sm_ok = len(sim_meta_errs) == 0
    nan_ok = len(nan_cols) == 0
    lep_ok = (bad_lep_tid == 0) and (bad_lep_pdg == 0)
    unk_ok = unk_frac <= 1e-4
    e_ok = bool(np.all(np.abs(out_df["lep_true_E_gev"] - out_df["beam_energy_gev"]) <= 0.02 * out_df["beam_energy_gev"] + 0.01))
    summary = {
        "passed": bool(n_ok and sm_ok and dict_ok and nan_ok and lep_ok and unk_ok and e_ok and v3_gun["passed"]),
        "n_rows": int(len(out_df)),
        "expected_rows": expected_total,
        "sim_meta_verified": sm_ok,
        "sim_meta_errors": sim_meta_errs[:10],
        "birks_dict_consistent": dict_ok,
        "nan_or_inf_columns": nan_cols,
        "bad_lep_track_id": bad_lep_tid,
        "bad_lep_true_pdg": bad_lep_pdg,
        "unknown_procs_edep_frac": unk_frac,
        "energy_match_ok": e_ok,
        "v3_closures": v3_gun,
    }
    return out_df, summary


def main() -> int:
    ap = argparse.ArgumentParser(description="Merge and validate birks_flavour_study Geant4 chunks")
    ap.add_argument("--mode", choices=("full", "smoke"), default="full")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--tmp-dir", type=Path, default=None)
    ap.add_argument("--study-dir", type=Path, default=DEFAULT_STUDY)
    ap.add_argument("--index-parquet", type=Path, default=DEFAULT_INDEX)
    ap.add_argument("--b5-parquet", type=Path, default=DEFAULT_B5)
    ap.add_argument("--skip-pilot", action="store_true", help="Skip C3 pilot merge in full mode")
    ap.add_argument("--skip-guns", action="store_true", help="Skip C4 single-gun merge in full mode")
    args = ap.parse_args()

    t0 = time.perf_counter()
    study_dir = args.study_dir
    merged_dir = study_dir / "merged"
    merged_dir.mkdir(parents=True, exist_ok=True)

    own_tmp = args.tmp_dir is None
    tmp_dir = Path(tempfile.mkdtemp(prefix="birks_merge_")) if own_tmp else args.tmp_dir
    tmp_dir.mkdir(parents=True, exist_ok=True)

    try:
        index_df = pd.read_parquet(args.index_parquet)

        # 1. Build task list for primary campaign (smoke or full nominal 40k)
        tasks: List[Tuple[str, str, int, int, int, str]] = []
        flavour_files: Dict[str, List[str]] = {c: [] for c in CATEGORIES}
        missing_chunks: List[str] = []

        if args.mode == "smoke":
            sdir = study_dir / "sim_outputs" / "smoke"
            exp_events = 100
            exp_per_cat = 25
            for cat in CATEGORIES:
                p = sdir / f"SMOKE_{cat}_f0_l24.root"
                if not p.is_file():
                    missing_chunks.append(p.name)
                else:
                    tasks.append((str(p), cat, 0, 24, 25, "SMOKE"))
                    flavour_files[cat].append(str(p))
        else:
            ndir = study_dir / "sim_outputs" / "stageC_nominal"
            exp_events = 40000
            exp_per_cat = 10000
            for cat in CATEGORIES:
                for first in range(0, 10000, 250):
                    last = first + 249
                    p = ndir / f"NOM_{cat}_f{first}_l{last}.root"
                    if not p.is_file():
                        missing_chunks.append(p.name)
                    else:
                        tasks.append((str(p), cat, first, last, 250, "NOM"))
                        flavour_files[cat].append(str(p))

        if missing_chunks:
            raise FileNotFoundError(
                f"Missing {len(missing_chunks)} {args.mode} chunks (first 10: {missing_chunks[:10]})"
            )

        print(f"[{args.mode}] Reading {len(tasks)} ROOT chunks with {args.workers} workers...")
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            results = list(ex.map(_read_chunk_worker, tasks))
        print(f"[{args.mode}] Read {len(results)} chunks in {time.perf_counter() - t0:.2f}s")

        # Dictionary & full sim_meta provenance consistency across all chunks
        bd_ref = results[0]["birks_dict"].sort_values(["dict_kind", "code"]).reset_index(drop=True)
        dict_consistent = check_dict_consistency(results, bd_ref)
        dict_maps = build_dict_maps(bd_ref)

        ref_git_sha = str(results[0]["sim_meta"].get("g4_git_sha", "")).strip()
        sim_meta_errs: List[str] = []
        for r in results:
            errs = validate_sim_meta(r["sim_meta"], exp_cut=0.7, exp_step=0.0, ref_git_sha=ref_git_sha)
            if errs:
                sim_meta_errs.append(f"{Path(r['root_path']).name}: {'; '.join(errs)}")
        sim_meta_ok = len(sim_meta_errs) == 0

        raw_events = pd.concat([r["events"] for r in results], ignore_index=True)
        raw_budget = pd.concat([r["budget"] for r in results], ignore_index=True)
        raw_unk = pd.concat([r["unknown_procs"] for r in results], ignore_index=True)

        # V1: Completeness & finiteness on simulation columns, index numeric columns, and genealogy_budget
        # Upstream GENIE gFaser.W is NaN on rare DIS/RES events (8/40,000); track separately with <=20 cap.
        w_true_nan_count = int(np.sum(~np.isfinite(raw_events["W_true"].to_numpy(dtype=np.float64))))
        ev_nan_counts = _check_df_finiteness(raw_events, skip_cols=("truth_category", "run_tag", "W_true"))
        bg_nan_counts = _check_df_finiteness(raw_budget, skip_cols=("truth_category",))
        cat_counts = {cat: int((raw_events["truth_category"] == cat).sum()) for cat in CATEGORIES}
        dup_keys = int(raw_events.duplicated(subset=["truth_category", "slice_entry"]).sum())
        total_vis_overshoot = int(raw_events["n_vis_overshoot"].sum()) if "n_vis_overshoot" in raw_events.columns else 0

        merged_ev = index_df.merge(
            raw_events,
            on=["truth_category", "slice_entry"],
            how="inner",
            validate="one_to_one",
        )
        idx_num_cols = [
            c for c in index_df.columns
            if pd.api.types.is_numeric_dtype(index_df[c]) and not pd.api.types.is_bool_dtype(index_df[c])
        ]
        idx_nan_counts = _check_df_finiteness(merged_ev[idx_num_cols])
        merged_ev = add_event_derived_columns(merged_ev, dict_maps)
        merged_ev = merged_ev.sort_values(["truth_category", "slice_entry"]).reset_index(drop=True)

        v1_passed = (
            len(merged_ev) == exp_events
            and all(cat_counts[c] == exp_per_cat for c in CATEGORIES)
            and dup_keys == 0
            and len(ev_nan_counts) == 0
            and len(idx_nan_counts) == 0
            and len(bg_nan_counts) == 0
            and w_true_nan_count <= 20
            and dict_consistent
            and sim_meta_ok
        )
        v1_report = {
            "passed": v1_passed,
            "n_chunks": len(results),
            "n_events": int(len(merged_ev)),
            "expected_events": exp_events,
            "per_category_counts": cat_counts,
            "duplicate_keys": dup_keys,
            "event_nan_or_inf_columns": ev_nan_counts,
            "index_nan_or_inf_columns": idx_nan_counts,
            "budget_nan_or_inf_columns": bg_nan_counts,
            "w_true_nan_count": w_true_nan_count,
            "w_true_nan_max_allowed": 20,
            "total_vis_overshoot_steps": total_vis_overshoot,
            "birks_dict_consistent": dict_consistent,
            "g4_git_sha": ref_git_sha,
            "sim_meta_nominal_ok": sim_meta_ok,
            "sim_meta_errors": sim_meta_errs[:10],
        }

        # Aggregate genealogy_budget
        grouped_bg = (
            raw_budget.groupby(["truth_category"] + BUDGET_KEY_COLS, as_index=False)[BUDGET_VAL_COLS]
            .sum()
            .sort_values(["truth_category"] + BUDGET_KEY_COLS)
            .reset_index(drop=True)
        )
        grouped_bg = decode_budget_labels(grouped_bg, dict_maps)

        # V2: Parity vs events_B5.parquet
        v2_report = run_v2_b5_parity(merged_ev, args.b5_parquet, is_full=(args.mode == "full"))

        # V3: Per-event + cross-table budget (edep, vis, niel, n_steps) + all 10 flow-inclusive hist prefixes
        v3_ev = check_event_closures_v3(merged_ev)

        bg_closure: Dict[str, Any] = {}
        bg_ok = True
        for cat in list(CATEGORIES) + ["ALL"]:
            ev_s = merged_ev if cat == "ALL" else merged_ev[merged_ev["truth_category"] == cat]
            bg_s = grouped_bg if cat == "ALL" else grouped_bg[grouped_bg["truth_category"] == cat]
            e_ev = float(ev_s["edep_all_mev"].sum())
            v_ev = float(ev_s["vis_all_mev"].sum())
            niel_ev = float(ev_s["edep_niel_mev"].sum())
            nst_ev = int(ev_s["n_scint_steps"].sum())
            e_bg = float(bg_s["sum_edep_mev"].sum())
            v_bg = float(bg_s["sum_vis_mev"].sum())
            niel_bg = float(bg_s["sum_niel_mev"].sum())
            nst_bg = int(bg_s["n_steps"].sum())
            re_e = abs(e_bg - e_ev) / max(1.0, e_ev)
            re_v = abs(v_bg - v_ev) / max(1.0, v_ev)
            re_niel = abs(niel_bg - niel_ev) / max(1.0, niel_ev)
            nst_ok = (nst_bg == nst_ev)
            if re_e > 1e-9 or re_v > 1e-9 or re_niel > 1e-9 or not nst_ok:
                bg_ok = False
            bg_closure[cat] = {
                "rel_err_edep": re_e,
                "rel_err_vis": re_v,
                "rel_err_niel": re_niel,
                "n_steps_diff": int(nst_bg - nst_ev),
            }

        # Histogram closure across ALL 10 prefixes (and ALL/ dir in full mode from final disk file)
        hist_closure: Dict[str, Any] = {}
        hist_ok = True
        if args.mode == "full":
            print("[full] Merging BirksHists/ into microphysics_hists_40k.root (spawned PyROOT)...")
            flavour_h_int = build_combined_hist_root(
                flavour_files,
                merged_dir / "microphysics_hists_40k.root",
                tmp_dir,
                args.workers,
            )
            check_dirs = list(CATEGORIES) + ["ALL"]
        else:
            flavour_h_int = {c: {pfx: 0.0 for pfx in HIST_PREFIXES} for c in CATEGORIES}
            for r in results:
                for pfx, val in r["hist_integrals"].items():
                    flavour_h_int[r["category"]][pfx] += val
            check_dirs = list(CATEGORIES)

        for cat in check_dirs:
            ev_s = merged_ev if cat == "ALL" else merged_ev[merged_ev["truth_category"] == cat]
            e_ev = float(ev_s["edep_all_mev"].sum())
            de_ev = float((ev_s["edep_all_mev"] - ev_s["vis_all_mev"]).sum())
            hi = flavour_h_int[cat]
            cat_errs: Dict[str, float] = {}
            for pfx in HIST_EDEP_PREFIXES:
                err = abs(hi[pfx] - e_ev) / max(1.0, e_ev)
                cat_errs[f"{pfx}_rel_err"] = err
                if err > 1e-6:
                    hist_ok = False
            for pfx in HIST_DE_PREFIXES:
                err = abs(hi[pfx] - de_ev) / max(1.0, de_ev)
                cat_errs[f"{pfx}_rel_err"] = err
                if err > 1e-6:
                    hist_ok = False
            hist_closure[cat] = cat_errs

        v3_report = {
            "passed": bool(v3_ev["passed"] and bg_ok and hist_ok),
            "per_event": v3_ev,
            "budget_cross_table": {"passed": bg_ok, "per_flavour": bg_closure},
            "hist_cross_table_flow_inclusive": {"passed": hist_ok, "per_flavour": hist_closure},
        }

        # V4: Genealogy hygiene & generator-index parity
        v4_report = run_v4_genealogy_hygiene(merged_ev, raw_unk)

        report: Dict[str, Any] = {
            "mode": args.mode,
            "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "V1_completeness": v1_report,
            "V2_b5_parity": v2_report,
            "V3_algebraic_closure": v3_report,
            "V4_genealogy_hygiene": v4_report,
        }

        all_passed = v1_report["passed"] and v2_report["passed"] and v3_report["passed"] and v4_report["passed"]

        if args.mode == "full":
            atomic_write_parquet(merged_ev, merged_dir / "birks_events_40k.parquet")
            atomic_write_parquet(grouped_bg, merged_dir / "genealogy_budget_40k.parquet")

            if not args.skip_pilot:
                print("[full] Merging C3 pilot_d5_cut_step (32 chunks + paired nominal)...")
                pilot_df, pilot_rep = merge_pilot_d5(
                    study_dir, merged_ev, index_df, dict_maps, bd_ref, ref_git_sha, args.workers
                )
                atomic_write_parquet(pilot_df, merged_dir / "pilot_d5_events.parquet")
                report["C3_pilot_d5"] = pilot_rep
                all_passed = all_passed and pilot_rep["passed"]

            if not args.skip_guns:
                print("[full] Merging C4 single_gun_sanity (24 chunks, 2,200 evts)...")
                gun_df, gun_rep = merge_single_guns(
                    study_dir, dict_maps, bd_ref, ref_git_sha, args.workers
                )
                atomic_write_parquet(gun_df, merged_dir / "single_gun_events.parquet")
                report["C4_single_guns"] = gun_rep
                all_passed = all_passed and gun_rep["passed"]

        report["all_passed"] = bool(all_passed)
        report["wall_sec"] = round(time.perf_counter() - t0, 2)

        rep_name = "smoke_validation_report.json" if args.mode == "smoke" else "validation_report.json"
        atomic_write_json(report, merged_dir / rep_name)
        summary_out: Dict[str, Any] = {
            "mode": args.mode,
            "all_passed": report["all_passed"],
            "V1": v1_report["passed"],
            "V2": v2_report["passed"],
            "V3": v3_report["passed"],
            "V4": v4_report["passed"],
            "wall_sec": report["wall_sec"],
            "report_path": str(merged_dir / rep_name),
        }
        if "C3_pilot_d5" in report:
            summary_out["C3_pilot_d5"] = report["C3_pilot_d5"]["passed"]
        if "C4_single_guns" in report:
            summary_out["C4_single_guns"] = report["C4_single_guns"]["passed"]
        print(json.dumps(summary_out, indent=2))
        return 0 if all_passed else 1
    finally:
        if own_tmp:
            shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())

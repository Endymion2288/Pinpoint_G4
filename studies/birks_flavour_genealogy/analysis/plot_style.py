"""Shared publication-quality plotting style, palettes, enum decoders & statistical helpers.

Birks Quenching Neutrino-Flavour & Genealogy Study (Unit 6).
Strictly uses Matplotlib's non-interactive Agg backend, colorblind-safe Tol/Okabe-Ito
palettes, and single-source-of-truth enum mappings matching BirksGenealogy.cc.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Canonical Study Paths
# ---------------------------------------------------------------------------
STUDY_DIR = Path("/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study")
MERGED_DIR = STUDY_DIR / "merged"
FIGURES_DIR = STUDY_DIR / "figures"
TABLES_DIR = STUDY_DIR / "reports" / "tables"

# Birks constant in PVT scintillator (G4_PLASTIC_SC_VINYLTOLUENE)
KB_PVT_MM_PER_MEV = 0.126
E_MUC_W_GEV = 160.0  # Muon critical energy in Tungsten [GeV]

# ---------------------------------------------------------------------------
# Colorblind-Safe Publication Palettes (Paul Tol Bright / Muted + Okabe-Ito)
# ---------------------------------------------------------------------------
FLAVOURS: tuple[str, ...] = ("CC_nue", "CC_numu", "CC_nutau", "NC_nu")

FLAVOUR_COLORS: dict[str, str] = {
    "CC_nue": "#0077BB",    # Strong blue
    "CC_numu": "#009988",   # Teal
    "CC_nutau": "#EE7733",  # Vivid orange
    "NC_nu": "#CC3311",     # Vermilion red
}

FLAVOUR_LABELS: dict[str, str] = {
    "CC_nue": r"$\nu_e$ CC",
    "CC_numu": r"$\nu_\mu$ CC",
    "CC_nutau": r"$\nu_\tau$ CC",
    "NC_nu": r"$\nu$ NC",
}

FLAVOUR_SHORT: dict[str, str] = {
    "CC_nue": r"$\nu_e$ CC",
    "CC_numu": r"$\nu_\mu$ CC",
    "CC_nutau": r"$\nu_\tau$ CC",
    "NC_nu": r"$\nu$ NC",
}

# Primary-lepton attribution scopes
SCOPE_COLORS: dict[str, str] = {
    "e_em": "#0077BB",      # Primary e (ii-EM) canonical
    "e_ioni": "#33BBEE",    # Primary e (ii-a) Direct+delta
    "e_dir": "#88CCEE",     # Primary e (i) Direct stub
    "mu_em": "#009988",     # Primary mu (ii-EM) canonical
    "mu_ioni": "#EE7733",   # Primary mu (ii-a) Direct+delta
    "mu_dir": "#AA3377",    # Primary mu (i) Direct
    "tau_e": "#332288",     # tau -> e daughter
    "tau_mu": "#DDCC77",    # tau -> mu daughter
}

# D3 histogram channel colors
HCHAN_COLORS: dict[str, str] = {
    "e_prim_e": "#0077BB",
    "e_had_pi0": "#33BBEE",
    "e_prim_mu": "#44AA99",
    "e_other": "#999933",
    "mu_prim": "#009988",
    "mu_sec": "#AA3377",
    "pi_K": "#EE7733",
    "proton": "#CC3311",
    "light_ion": "#882255",
    "heavy_ion": "#332288",
    "gamma": "#777777",
}

HCHAN_LABELS: dict[str, str] = {
    "e_prim_e": r"$e^\pm$ (primary $e$ EM)",
    "e_had_pi0": r"$e^\pm$ (had. $\pi^0/\eta$ EM)",
    "e_prim_mu": r"$e^\pm$ (primary $\mu$ EM)",
    "e_other": r"$e^\pm$ (other)",
    "mu_prim": r"$\mu^\pm$ (primary CC)",
    "mu_sec": r"$\mu^\pm$ (secondary $\pi/K$)",
    "pi_K": r"$\pi^\pm, K^\pm$",
    "proton": r"$p$",
    "light_ion": r"$d,t,{}^3\mathrm{He},\alpha$",
    "heavy_ion": r"Heavy ions ($Z\geq 3$)",
    "gamma": r"$\gamma$ (local PE)",
}

# Qualitative colorblind-safe stacked bar palette (Tol Bright + Muted)
STACK_PALETTE: list[str] = [
    "#0077BB",  # Blue
    "#33BBEE",  # Cyan
    "#009988",  # Teal
    "#EE7733",  # Orange
    "#CC3311",  # Red
    "#EE3377",  # Magenta
    "#AA3377",  # Purple
    "#999933",  # Olive
    "#DDCC77",  # Sand
    "#BBBBBB",  # Light grey
    "#444444",  # Dark grey
]

# ---------------------------------------------------------------------------
# Canonical Enum Decoders (exact 1-to-1 match with BirksGenealogy.cc)
# ---------------------------------------------------------------------------
MAT_NAMES: dict[int, str] = {
    0: "UNKNOWN",
    1: "W",
    2: "PVT",
    3: "Al",
    4: "Si",
    5: "SmCo",
    6: "AirOther",
}

PROC_NAMES: dict[int, str] = {
    0: "PRIMARY",
    1: "eIoni",
    2: "eBrem",
    3: "compt",
    4: "conv",
    5: "phot",
    6: "annihil",
    7: "otherEM",
    8: "muIoni",
    9: "muBrems",
    10: "muPairProd",
    11: "muonNuclear",
    12: "hIoni",
    13: "ionIoni",
    14: "hBremsPair",
    15: "hadElastic",
    16: "neutronInelastic",
    17: "protonInelastic",
    18: "pionInelastic",
    19: "otherHadInelastic",
    20: "nCapture",
    21: "photoLeptoNuclear",
    22: "captureAtRest",
    23: "Decay",
    24: "OTHER",
}

PDGCAT_NAMES: dict[int, str] = {
    0: "OTHER",
    1: "e-",
    2: "e+",
    3: "gamma",
    4: "mu",
    5: "pi_ch",
    6: "pi0_eta",
    7: "K",
    8: "proton",
    9: "neutron",
    10: "light_ion",
    11: "heavy_ion",
    12: "tau_charm",
}

ANCESTRY_NAMES: dict[int, str] = {
    0: "CCLepton",
    1: "HadEM",
    2: "HadNuclear",
    3: "CharmDecay",
}

TAU_BRANCH_NAMES: dict[int, str] = {
    0: "NONE",
    1: "TAU_DIRECT",
    2: "TAU_TO_E",
    3: "TAU_TO_MU",
    4: "TAU_TO_HAD_EM",
    5: "TAU_TO_HAD_NUC",
}

HIST_CHAN_NAMES: dict[int, str] = {
    0: "e_prim_e",
    1: "e_had_pi0",
    2: "e_prim_mu",
    3: "e_other",
    4: "mu_prim",
    5: "mu_sec",
    6: "pi_K",
    7: "proton",
    8: "light_ion",
    9: "heavy_ion",
    10: "gamma",
}


# ---------------------------------------------------------------------------
# Matplotlib Style & Export Helpers
# ---------------------------------------------------------------------------
def setup_pub_style() -> None:
    """Configure consistent publication-grade Matplotlib styling."""
    plt.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Liberation Sans", "Helvetica", "Arial"],
        "font.size": 10.0,
        "axes.titlesize": 11.2,
        "axes.titleweight": "bold",
        "axes.titlepad": 7.0,
        "axes.labelsize": 10.2,
        "axes.linewidth": 0.9,
        "axes.grid": True,
        "axes.unicode_minus": False,
        "grid.alpha": 0.24,
        "grid.linestyle": "--",
        "grid.linewidth": 0.6,
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.fontsize": 8.4,
        "legend.frameon": True,
        "legend.framealpha": 0.92,
        "legend.edgecolor": "#CCCCCC",
        "legend.borderpad": 0.4,
        "legend.handlelength": 1.8,
        "lines.linewidth": 1.8,
        "lines.markersize": 5.2,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def _to_json_safe(obj: Any) -> Any:
    """Recursively convert NumPy/Path scalars for clean JSON serialization."""
    if isinstance(obj, dict):
        return {str(k): _to_json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_json_safe(v) for v in obj]
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        return None if (np.isnan(obj) or np.isinf(obj)) else float(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return _to_json_safe(obj.tolist())
    return obj


def save_figure(
    fig: plt.Figure,
    stem: str,
    *,
    figures_dir: Path = FIGURES_DIR,
    dpi: int = 300,
) -> dict[str, str]:
    """Atomically save figure as BOTH 300-DPI PNG and vector PDF, then close it."""
    figures_dir.mkdir(parents=True, exist_ok=True)
    pid = os.getpid()
    png_path = figures_dir / f"{stem}.png"
    pdf_path = figures_dir / f"{stem}.pdf"
    png_tmp = figures_dir / f".{stem}.png.tmp.{pid}"
    pdf_tmp = figures_dir / f".{stem}.pdf.tmp.{pid}"
    try:
        fig.savefig(png_tmp, format="png", dpi=dpi, bbox_inches="tight", pad_inches=0.08)
        fig.savefig(pdf_tmp, format="pdf", bbox_inches="tight", pad_inches=0.08)
        os.replace(png_tmp, png_path)
        os.replace(pdf_tmp, pdf_path)
    finally:
        for tmp in (png_tmp, pdf_tmp):
            if tmp.exists():
                tmp.unlink(missing_ok=True)
        plt.close(fig)
    return {"png": str(png_path), "pdf": str(pdf_path)}


def save_table(
    df: pd.DataFrame,
    filename: str,
    *,
    tables_dir: Path = TABLES_DIR,
) -> str:
    """Atomically write machine-readable CSV summary table under reports/tables/."""
    tables_dir.mkdir(parents=True, exist_ok=True)
    out = tables_dir / filename
    tmp = tables_dir / f".{filename}.tmp.{os.getpid()}"
    try:
        df.to_csv(tmp, index=False)
        os.replace(tmp, out)
    finally:
        if tmp.exists():
            tmp.unlink(missing_ok=True)
    return str(out)


def save_json(
    payload: dict[str, Any],
    filename: str,
    *,
    tables_dir: Path = TABLES_DIR,
) -> str:
    """Atomically write machine-readable JSON summary under reports/tables/."""
    tables_dir.mkdir(parents=True, exist_ok=True)
    out = tables_dir / filename
    tmp = tables_dir / f".{filename}.tmp.{os.getpid()}"
    try:
        tmp.write_text(json.dumps(_to_json_safe(payload), indent=2) + "\n")
        os.replace(tmp, out)
    finally:
        if tmp.exists():
            tmp.unlink(missing_ok=True)
    return str(out)


# ---------------------------------------------------------------------------
# Defensive Schema Lookups & Data Loading Helpers
# ---------------------------------------------------------------------------
def get_col_name(df: pd.DataFrame, *candidates: str) -> str | None:
    """Return the first column name present in df from candidates."""
    cols = set(df.columns)
    for c in candidates:
        if c in cols:
            return c
    return None


def get_col(df: pd.DataFrame, *candidates: str, default: Any = np.nan) -> pd.Series:
    """Return the first matching column from df, or a constant fallback Series."""
    c = get_col_name(df, *candidates)
    if c is not None:
        return df[c]
    return pd.Series(default, index=df.index)


def safe_ratio(
    num: np.ndarray | pd.Series,
    den: np.ndarray | pd.Series,
    *,
    min_den: float = 0.0,
) -> np.ndarray:
    """Element-wise num/den returning NaN wherever den <= min_den (prevents 0/0)."""
    a = np.asarray(num, dtype=np.float64)
    b = np.asarray(den, dtype=np.float64)
    out = np.full_like(a, np.nan, dtype=np.float64)
    mask = np.isfinite(a) & np.isfinite(b) & (b > min_den)
    out[mask] = a[mask] / b[mask]
    return out


def add_event_derived_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Return a copy of birks_events with canonical derived physics columns."""
    out = df.copy()

    # Standardize truth category, neutrino energy, inelasticity, and neutrino sign
    if "truth_category" not in out.columns:
        out["truth_category"] = get_col(out, "category", "cat", default="UNKNOWN").astype(str)

    out["E_nu_gev"] = pd.to_numeric(get_col(out, "nu_E_gev", "Ev"), errors="coerce")
    out["y_kin"] = pd.to_numeric(get_col(out, "y_true", "y"), errors="coerce")
    nu_pdg = pd.to_numeric(get_col(out, "nu_pdg", "neu"), errors="coerce").fillna(0).astype(int)
    out["nu_pdg_std"] = nu_pdg
    out["is_antinu"] = nu_pdg < 0

    # Vertex material label
    if "vtx_mat_name" not in out.columns:
        vtx_id = pd.to_numeric(get_col(out, "vtx_mat_id", default=0), errors="coerce").fillna(0).astype(int)
        out["vtx_mat_name"] = vtx_id.map(MAT_NAMES).fillna("UNKNOWN")

    # Core event Birks ratios & losses
    out["de_all_mev"] = out["edep_all_mev"] - out["vis_all_mev"]
    out["R_evt"] = safe_ratio(out["vis_all_mev"], out["edep_all_mev"], min_den=0.0)
    out["R_charged"] = safe_ratio(out["vis_charged_mev"], out["edep_charged_mev"], min_den=0.0)
    out["R_prompt"] = safe_ratio(out["vis_prompt_mev"], out["edep_prompt_mev"], min_den=0.0)

    # Disjoint hadronic tree = had_em + had_nuc + charm (strictly complementary to lep_all)
    out["had_tot_edep_mev"] = (
        out["had_em_edep_mev"] + out["had_nuc_edep_mev"] + out["charm_edep_mev"]
    )
    out["had_tot_vis_mev"] = (
        out["had_em_vis_mev"] + out["had_nuc_vis_mev"] + out["charm_vis_mev"]
    )
    out["f_lep"] = safe_ratio(out["lep_all_edep_mev"], out["edep_all_mev"], min_den=0.0)
    out["R_lep_all"] = safe_ratio(out["lep_all_vis_mev"], out["lep_all_edep_mev"], min_den=0.0)
    out["R_lep_em"] = safe_ratio(out["lep_em_vis_mev"], out["lep_em_edep_mev"], min_den=0.0)
    out["R_lep_ioni"] = safe_ratio(out["lep_ioni_vis_mev"], out["lep_ioni_edep_mev"], min_den=0.0)
    out["R_lep_dir"] = safe_ratio(out["lep_dir_vis_mev"], out["lep_dir_edep_mev"], min_den=0.0)
    out["R_had"] = safe_ratio(out["had_tot_vis_mev"], out["had_tot_edep_mev"], min_den=0.0)

    return out


def load_birks_events(merged_dir: Path = MERGED_DIR) -> pd.DataFrame:
    """Load merged birks_events_40k.parquet with canonical derived columns."""
    p = merged_dir / "birks_events_40k.parquet"
    if not p.exists():
        raise FileNotFoundError(f"Missing merged events file: {p}")
    return add_event_derived_columns(pd.read_parquet(p))


def decode_budget_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Ensure human-readable decoded string columns exist on genealogy_budget DataFrame."""
    out = df.copy()
    mappings = [
        ("ancestry_class", ("ancestry_name", "ancestry_label"), ANCESTRY_NAMES),
        ("step_pdg_cat", ("step_pdg_name", "step_pdg_label"), PDGCAT_NAMES),
        ("parent_pdg_cat", ("parent_pdg_name", "parent_pdg_label"), PDGCAT_NAMES),
        ("creator_proc_id", ("creator_proc_name", "creator_proc_label"), PROC_NAMES),
        ("root_pdg_cat", ("root_pdg_name", "root_pdg_label"), PDGCAT_NAMES),
        ("root_proc_id", ("root_proc_name", "root_proc_label"), PROC_NAMES),
        ("root_mat_id", ("root_mat_name", "root_mat_label"), MAT_NAMES),
        ("birth_mat_id", ("birth_mat_name", "birth_mat_label"), MAT_NAMES),
        ("vtx_mat_id", ("vtx_mat_name", "vtx_mat_label"), MAT_NAMES),
    ]
    for code_col, target_names, lut in mappings:
        canonical = target_names[0]
        existing = get_col_name(out, *target_names)
        if existing is not None:
            if existing != canonical:
                out[canonical] = out[existing].astype(str)
            else:
                out[canonical] = out[canonical].astype(str)
        elif code_col in out.columns:
            out[canonical] = (
                pd.to_numeric(out[code_col], errors="coerce")
                .fillna(0)
                .astype(int)
                .map(lut)
                .fillna("UNKNOWN")
            )
        else:
            out[canonical] = "UNKNOWN"

    if "sum_de_mev" not in out.columns:
        out["sum_de_mev"] = out["sum_edep_mev"] - out["sum_vis_mev"]
    if "truth_category" not in out.columns:
        out["truth_category"] = get_col(out, "category", "cat", default="UNKNOWN").astype(str)
    return out


# ---------------------------------------------------------------------------
# Statistical Aggregation Helpers (Event-Median + Bin-Summed + Acceptance)
# ---------------------------------------------------------------------------
def binned_ratio_stats(
    x: np.ndarray | pd.Series,
    vis: np.ndarray | pd.Series,
    edep: np.ndarray | pd.Series,
    bin_edges: Sequence[float],
    *,
    min_edep: float = 0.1,
    min_active: int = 5,
    log_x: bool = True,
) -> pd.DataFrame:
    """Compute binned event-median [p16, p84], bin-summed sum(V)/sum(E), and active acceptance.

    Strictly guards against 0/0 by separating:
      - n_total: all events falling in the x-bin
      - active_frac = P(edep > min_edep | x in bin) with binomial SE
      - med_R, p16_R, p84_R, mean_R: computed over active events (edep > min_edep)
      - sum_R: bin-integrated calorimetric ratio sum(V)/sum(E) over all events in bin
      - sum_R_active: sum(V)/sum(E) over active events (edep > min_edep)
    """
    xv = np.asarray(x, dtype=np.float64)
    vv = np.asarray(vis, dtype=np.float64)
    ev = np.asarray(edep, dtype=np.float64)
    edges = np.asarray(bin_edges, dtype=np.float64)

    rows: list[dict[str, Any]] = []
    valid_x = np.isfinite(xv) & np.isfinite(vv) & np.isfinite(ev)

    for i in range(len(edges) - 1):
        lo, hi = float(edges[i]), float(edges[i + 1])
        center = float(np.sqrt(lo * hi)) if (log_x and lo > 0 and hi > 0) else 0.5 * (lo + hi)
        if i == len(edges) - 2:
            in_bin = valid_x & (xv >= lo) & (xv <= hi)
        else:
            in_bin = valid_x & (xv >= lo) & (xv < hi)

        n_tot = int(np.sum(in_bin))
        act = in_bin & (ev > min_edep)
        n_act = int(np.sum(act))
        p_act = (n_act / n_tot) if n_tot > 0 else np.nan
        p_se = float(np.sqrt(p_act * (1.0 - p_act) / n_tot)) if n_tot > 0 else np.nan

        sum_e_all = float(np.sum(ev[in_bin])) if n_tot > 0 else 0.0
        sum_v_all = float(np.sum(vv[in_bin])) if n_tot > 0 else 0.0
        sum_r_all = (sum_v_all / sum_e_all) if (n_act >= min_active and sum_e_all > min_edep) else np.nan

        if n_act >= min_active:
            e_a = ev[act]
            v_a = vv[act]
            de_a = e_a - v_a
            r_a = v_a / e_a
            sum_e_a = float(np.sum(e_a))
            sum_v_a = float(np.sum(v_a))
            row = {
                "bin_lo": lo,
                "bin_hi": hi,
                "bin_center": center,
                "n_total": n_tot,
                "n_active": n_act,
                "active_frac": p_act,
                "active_frac_se": p_se,
                "med_R": float(np.median(r_a)),
                "p16_R": float(np.quantile(r_a, 0.16)),
                "p84_R": float(np.quantile(r_a, 0.84)),
                "mean_R": float(np.mean(r_a)),
                "sum_R": sum_r_all,
                "sum_R_active": (sum_v_a / sum_e_a) if sum_e_a > 0 else np.nan,
                "med_edep_mev": float(np.median(e_a)),
                "p16_edep_mev": float(np.quantile(e_a, 0.16)),
                "p84_edep_mev": float(np.quantile(e_a, 0.84)),
                "mean_edep_mev": float(np.mean(ev[in_bin])),
                "med_vis_mev": float(np.median(v_a)),
                "p16_vis_mev": float(np.quantile(v_a, 0.16)),
                "p84_vis_mev": float(np.quantile(v_a, 0.84)),
                "mean_vis_mev": float(np.mean(vv[in_bin])),
                "med_de_mev": float(np.median(de_a)),
                "p16_de_mev": float(np.quantile(de_a, 0.16)),
                "p84_de_mev": float(np.quantile(de_a, 0.84)),
                "mean_de_mev": float(np.mean(ev[in_bin] - vv[in_bin])),
                "sum_edep_mev": sum_e_all,
                "sum_vis_mev": sum_v_all,
                "sum_de_mev": sum_e_all - sum_v_all,
            }
        else:
            row = {
                "bin_lo": lo,
                "bin_hi": hi,
                "bin_center": center,
                "n_total": n_tot,
                "n_active": n_act,
                "active_frac": p_act,
                "active_frac_se": p_se,
                "med_R": np.nan,
                "p16_R": np.nan,
                "p84_R": np.nan,
                "mean_R": np.nan,
                "sum_R": sum_r_all,
                "sum_R_active": np.nan,
                "med_edep_mev": np.nan,
                "p16_edep_mev": np.nan,
                "p84_edep_mev": np.nan,
                "mean_edep_mev": float(np.mean(ev[in_bin])) if n_tot > 0 else np.nan,
                "med_vis_mev": np.nan,
                "p16_vis_mev": np.nan,
                "p84_vis_mev": np.nan,
                "mean_vis_mev": float(np.mean(vv[in_bin])) if n_tot > 0 else np.nan,
                "med_de_mev": np.nan,
                "p16_de_mev": np.nan,
                "p84_de_mev": np.nan,
                "mean_de_mev": float(np.mean(ev[in_bin] - vv[in_bin])) if n_tot > 0 else np.nan,
                "sum_edep_mev": sum_e_all,
                "sum_vis_mev": sum_v_all,
                "sum_de_mev": sum_e_all - sum_v_all,
            }
        rows.append(row)
    return pd.DataFrame(rows)


def weighted_quantiles_1d(
    edges: np.ndarray,
    weights: np.ndarray,
    quantiles: Sequence[float] = (0.16, 0.50, 0.84),
) -> list[float]:
    """Compute exact piecewise-uniform binned weighted quantiles from bin edges (len N+1) & weights (len N)."""
    w = np.asarray(weights, dtype=np.float64)
    ed = np.asarray(edges, dtype=np.float64)
    if len(ed) != len(w) + 1:
        raise ValueError(f"Expected len(edges) == len(weights) + 1, got {len(ed)} vs {len(w)}")
    tot = float(np.sum(w))
    if tot <= 0.0 or not np.isfinite(tot):
        return [np.nan for _ in quantiles]
    cdf = np.concatenate(([0.0], np.cumsum(w) / tot))
    return [float(np.interp(q, cdf, ed)) for q in quantiles]


def log_cdf_fraction_at(
    edges: np.ndarray,
    vals: np.ndarray,
    underflow: float,
    overflow: float,
    x_cut: float,
) -> float:
    """Compute exact log-linear interpolated cumulative fraction F(x <= x_cut) including flow bins.

    Evaluates CDF at all N+1 bin edges:
      cdf[0] = underflow / tot
      cdf[k] = (underflow + sum(vals[:k])) / tot   for k = 1..N
    so total denominator strictly includes underflow + in-range + overflow, and
    thresholds falling inside a log bin are interpolated linearly in log10(x).
    """
    v = np.asarray(vals, dtype=np.float64)
    ed = np.asarray(edges, dtype=np.float64)
    if len(ed) != len(v) + 1:
        raise ValueError(f"Expected len(edges) == len(vals) + 1, got {len(ed)} vs {len(v)}")
    tot = float(underflow + np.sum(v) + overflow)
    if tot <= 0.0 or not np.isfinite(tot):
        return np.nan
    cdf_edges = np.concatenate(([float(underflow)], float(underflow) + np.cumsum(v))) / tot
    if x_cut <= ed[0]:
        return float(cdf_edges[0])
    if x_cut >= ed[-1]:
        return float(cdf_edges[-1])
    return float(np.interp(np.log10(x_cut), np.log10(ed), cdf_edges))


def open_uproot_hist(root_file: Any, category: str, hist_name: str) -> Any | None:
    """Resolve histogram cleanly across possible TDirectory layouts in microphysics_hists_40k.root."""
    candidates = (
        f"{category}/{hist_name}",
        f"{category}/BirksHists/{hist_name}",
        f"BirksHists/{category}/{hist_name}",
        f"{category}_{hist_name}",
    )
    for key in candidates:
        try:
            if key in root_file:
                return root_file[key]
        except Exception:
            continue
    return None

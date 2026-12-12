#!/usr/bin/env python3
"""Unit 6 — D1: Neutrino-Flavour Birks Mixture & Sub-Tree Decomposition.

Produces:
  - figures/figD1_flavour_mixture.{png,pdf}
  - reports/tables/d1_flavour_summary.csv
  - reports/tables/d1_mixture_profiles.csv
  - reports/tables/d1_vertex_material_summary.csv
  - reports/tables/d1_summary.json

Physics verified:
  - H-C1: Unclipped [0.35, 1.00] event R_evt (properly normalized over ALL active
    events without truncated-interval renormalization), marking the old fig06(c)
    0.70 cut and exact clipped tail fractions.
  - H-A1: Exact convex-mixture identity R_evt = f_lep * R_L + (1 - f_lep) * R_H,
    overlaid with isolated ANC_CC_LEPTON (R_L) and hadronic (R_H) trees, f_lep vs
    y_true (nu vs antinu), and W vs PVT_Scint / Z_vtx stratification.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib.pyplot as plt
from plot_style import (
    FIGURES_DIR,
    FLAVOUR_COLORS,
    FLAVOUR_LABELS,
    FLAVOURS,
    MERGED_DIR,
    TABLES_DIR,
    load_birks_events,
    save_figure,
    save_json,
    save_table,
    setup_pub_style,
)


def _unclipped_density_hist(
    values: np.ndarray,
    bins: np.ndarray,
) -> tuple[np.ndarray, float, float]:
    """Compute probability density normalized by TOTAL finite sample count (never clipped)."""
    v = values[np.isfinite(values)]
    n_tot = len(v)
    if n_tot == 0:
        return np.zeros(len(bins) - 1, dtype=np.float64), np.nan, np.nan
    counts, _ = np.histogram(v, bins=bins)
    widths = np.diff(bins)
    dens = counts / (n_tot * widths)
    frac_lt_070 = float(np.mean(v < 0.70))
    frac_lt_lo = float(np.mean(v < bins[0]))
    return dens, frac_lt_070, frac_lt_lo


def _binned_median_iqr(
    x: np.ndarray,
    y: np.ndarray,
    edges: np.ndarray,
    *,
    min_count: int = 8,
) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    valid = np.isfinite(x) & np.isfinite(y)
    for i in range(len(edges) - 1):
        lo, hi = float(edges[i]), float(edges[i + 1])
        m = valid & (x >= lo) & (x <= hi if i == len(edges) - 2 else x < hi)
        n = int(np.sum(m))
        if n >= min_count:
            yv = y[m]
            rows.append({
                "bin_lo": lo,
                "bin_hi": hi,
                "bin_center": 0.5 * (lo + hi),
                "n": n,
                "med": float(np.median(yv)),
                "p16": float(np.quantile(yv, 0.16)),
                "p84": float(np.quantile(yv, 0.84)),
                "p25": float(np.quantile(yv, 0.25)),
                "p75": float(np.quantile(yv, 0.75)),
                "mean": float(np.mean(yv)),
            })
        else:
            rows.append({
                "bin_lo": lo,
                "bin_hi": hi,
                "bin_center": 0.5 * (lo + hi),
                "n": n,
                "med": np.nan,
                "p16": np.nan,
                "p84": np.nan,
                "p25": np.nan,
                "p75": np.nan,
                "mean": np.nan,
            })
    return pd.DataFrame(rows)


def build_d1(
    merged_dir: Path = MERGED_DIR,
    figures_dir: Path = FIGURES_DIR,
    tables_dir: Path = TABLES_DIR,
    min_evt_edep_mev: float = 10.0,
) -> dict[str, Any]:
    setup_pub_style()
    df = load_birks_events(merged_dir)

    # -----------------------------------------------------------------------
    # 1. Per-flavour quantitative summary table
    # -----------------------------------------------------------------------
    summary_rows: list[dict[str, Any]] = []
    for cat in FLAVOURS:
        sub = df[df["truth_category"] == cat]
        act = sub[sub["edep_all_mev"] > min_evt_edep_mev]
        act_chg = sub[sub["edep_charged_mev"] > min_evt_edep_mev]
        r_all = act["R_evt"].dropna().to_numpy()
        r_chg = act_chg["R_charged"].dropna().to_numpy()

        lep_act = sub[sub["lep_all_edep_mev"] > 0.1]
        had_act = sub[sub["had_tot_edep_mev"] > 10.0]

        sum_e = float(sub["edep_all_mev"].sum())
        sum_v = float(sub["vis_all_mev"].sum())
        sum_e_lep = float(sub["lep_all_edep_mev"].sum())
        sum_v_lep = float(sub["lep_all_vis_mev"].sum())
        sum_e_had = float(sub["had_tot_edep_mev"].sum())
        sum_v_had = float(sub["had_tot_vis_mev"].sum())
        sum_de = sum_e - sum_v
        sum_de_lep = sum_e_lep - sum_v_lep
        sum_de_had = sum_e_had - sum_v_had

        # nu vs antinu f_lep split
        nu_act = act[~act["is_antinu"]]
        anu_act = act[act["is_antinu"]]

        summary_rows.append({
            "truth_category": cat,
            "n_total": int(len(sub)),
            "n_active_gt10MeV": int(len(act)),
            "mean_edep_gev": float(sub["edep_all_mev"].mean() / 1e3),
            "mean_vis_gev": float(sub["vis_all_mev"].mean() / 1e3),
            "mean_de_gev": float((sub["edep_all_mev"] - sub["vis_all_mev"]).mean() / 1e3),
            "med_R_evt": float(np.median(r_all)) if len(r_all) else np.nan,
            "p16_R_evt": float(np.quantile(r_all, 0.16)) if len(r_all) else np.nan,
            "p84_R_evt": float(np.quantile(r_all, 0.84)) if len(r_all) else np.nan,
            "mean_R_evt": float(np.mean(r_all)) if len(r_all) else np.nan,
            "sum_R_evt": (sum_v / sum_e) if sum_e > 0 else np.nan,
            "med_R_charged_B5parity": float(np.median(r_chg)) if len(r_chg) else np.nan,
            "frac_R_lt_070_pct": 100.0 * float(np.mean(r_all < 0.70)) if len(r_all) else np.nan,
            "frac_R_lt_035_pct": 100.0 * float(np.mean(r_all < 0.35)) if len(r_all) else np.nan,
            "mean_f_lep_evt": float(act["f_lep"].mean()) if len(act) else np.nan,
            "med_f_lep_evt": float(act["f_lep"].median()) if len(act) else np.nan,
            "sum_f_lep": (sum_e_lep / sum_e) if sum_e > 0 else np.nan,
            "mean_f_lep_nu": float(nu_act["f_lep"].mean()) if len(nu_act) else np.nan,
            "mean_f_lep_antinu": float(anu_act["f_lep"].mean()) if len(anu_act) else np.nan,
            "frac_de_from_lep_pct": 100.0 * (sum_de_lep / sum_de) if sum_de > 0 else np.nan,
            "frac_de_from_had_pct": 100.0 * (sum_de_had / sum_de) if sum_de > 0 else np.nan,
            "med_R_L": float(lep_act["R_lep_all"].median()) if len(lep_act) else np.nan,
            "sum_R_L": (sum_v_lep / sum_e_lep) if sum_e_lep > 0 else np.nan,
            "med_R_H": float(had_act["R_had"].median()) if len(had_act) else np.nan,
            "sum_R_H": (sum_v_had / sum_e_had) if sum_e_had > 0 else np.nan,
        })
    summary_df = pd.DataFrame(summary_rows)
    sum_by_cat = summary_df.set_index("truth_category")

    # -----------------------------------------------------------------------
    # 2. Build 2x2 Publication Figure
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(14.6, 11.0))
    fig.subplots_adjust(hspace=0.34, wspace=0.28, top=0.92, bottom=0.07, left=0.07, right=0.97)

    # ===== Panel (a): Unclipped [0.35, 1.00] R_evt + Isolated R_L & R_H =====
    ax = axes[0, 0]
    bins_r = np.linspace(0.35, 1.00, 66)
    centers_r = 0.5 * (bins_r[:-1] + bins_r[1:])

    # Shade old fig06(c) clipped region < 0.70
    ax.axvspan(0.35, 0.70, color="#CCCCCC", alpha=0.22, zorder=0)
    ax.axvline(0.70, color="#444444", ls="--", lw=1.3, zorder=2)
    ax.text(
        0.692, 0.96, "Old fig06(c)\n0.70 cut", transform=ax.get_xaxis_transform(),
        ha="right", va="top", fontsize=8.0, color="#333333", fontweight="bold",
    )

    clip_lines = ["Clipped $R_{\\mathrm{evt}} < 0.70$:"]
    ymax_a = 0.0
    for cat in FLAVOURS:
        act = df[(df["truth_category"] == cat) & (df["edep_all_mev"] > min_evt_edep_mev)]
        dens, f70, _ = _unclipped_density_hist(act["R_evt"].to_numpy(), bins_r)
        ymax_a = max(ymax_a, float(np.max(dens)))
        med_val = float(act["R_evt"].median()) if len(act) else np.nan
        ax.stairs(
            dens, bins_r, color=FLAVOUR_COLORS[cat], lw=2.0,
            label=f"{FLAVOUR_LABELS[cat]} (med={med_val:.3f})",
            zorder=4,
        )
        clip_lines.append(f"  {FLAVOUR_LABELS[cat]}: {100.0 * f70:.2f}%")

    # Overlay isolated hadronic trees R_H (dotted) & lepton trees R_L (dashed, scaled gently or exact density)
    for cat, ls_h, lbl_h in [
        ("CC_nue", ":", r"$\nu_e$ CC had. tree $R_H$"),
        ("CC_numu", "-.", r"$\nu_\mu$ CC had. tree $R_H$"),
    ]:
        sub_h = df[(df["truth_category"] == cat) & (df["had_tot_edep_mev"] > min_evt_edep_mev)]
        dens_h, _, _ = _unclipped_density_hist(sub_h["R_had"].to_numpy(), bins_r)
        ax.stairs(dens_h, bins_r, color=FLAVOUR_COLORS[cat], ls=ls_h, lw=1.5, alpha=0.85, label=lbl_h, zorder=3)

    # Mark isolated lepton-tree R_L medians cleanly as vertical markers at the top (so sharp narrow peaks at 0.96/0.978 don't crush the y-axis)
    rl_e = float(sum_by_cat.loc["CC_nue", "med_R_L"])
    rl_mu = float(sum_by_cat.loc["CC_numu", "med_R_L"])
    ax.axvline(rl_e, color=FLAVOUR_COLORS["CC_nue"], ls=(0, (4, 2)), lw=1.5, alpha=0.9,
               label=rf"Isolated $e^\pm$ tree med $R_L={rl_e:.3f}$")
    ax.axvline(rl_mu, color=FLAVOUR_COLORS["CC_numu"], ls=(0, (4, 2)), lw=1.5, alpha=0.9,
               label=rf"Isolated $\mu^\pm$ tree med $R_L={rl_mu:.3f}$")

    ax.set_xlim(0.35, 1.00)
    ax.set_ylim(0.0, max(ymax_a * 1.24, 1.0))
    ax.set_xlabel(r"Event Birks quenching ratio $R_{\mathrm{evt}} = \sum E_{\mathrm{Birks}} / \sum E_{\mathrm{dep}}$")
    ax.set_ylabel("Probability density (unclipped normalization)")
    ax.set_title("(a) Unclipped $R_{\\mathrm{evt}}$ & Isolated Lepton ($R_L$) / Hadronic ($R_H$) Trees")
    ax.legend(loc="upper left", fontsize=7.6, ncol=1, framealpha=0.94)
    ax.text(
        0.025, 0.36, "\n".join(clip_lines), transform=ax.transAxes,
        fontsize=7.8, va="center", ha="left",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F8F8", edgecolor="#BBBBBB", alpha=0.92),
    )

    # ===== Panel (b): f_lep vs y_true (nu vs antinu) =====
    ax = axes[0, 1]
    y_edges = np.linspace(0.0, 1.0, 11)
    profile_rows: list[pd.DataFrame] = []

    b_specs = [
        ("CC_nue", False, "-", "o", r"$\nu_e$ CC"),
        ("CC_nue", True, "--", "s", r"$\bar{\nu}_e$ CC"),
        ("CC_numu", False, "-", "^", r"$\nu_\mu$ CC"),
        ("CC_numu", True, "--", "v", r"$\bar{\nu}_\mu$ CC"),
        ("CC_nutau", None, "-.", "D", r"$\nu_\tau+\bar{\nu}_\tau$ CC"),
    ]
    for cat, is_anti, ls, mk, lbl in b_specs:
        m = (df["truth_category"] == cat) & (df["edep_all_mev"] > min_evt_edep_mev)
        if is_anti is not None:
            m = m & (df["is_antinu"] == is_anti)
        sub = df[m]
        prof = _binned_median_iqr(sub["y_kin"].to_numpy(), sub["f_lep"].to_numpy(), y_edges, min_count=8)
        prof["panel"] = "b_flep_vs_y"
        prof["series"] = f"{cat}_{'all' if is_anti is None else ('antinu' if is_anti else 'nu')}"
        profile_rows.append(prof)

        col = FLAVOUR_COLORS[cat]
        ok = prof["med"].notna()
        mean_fl = float(sub["f_lep"].mean()) if len(sub) else np.nan
        ax.plot(
            prof.loc[ok, "bin_center"], prof.loc[ok, "med"],
            linestyle=ls, marker=mk, markersize=4.5, color=col, lw=1.9,
            label=rf"{lbl} ($\langle f_{{\mathrm{{lep}}}}\rangle={mean_fl:.3f}$)",
        )
        if is_anti is False or is_anti is None:
            ax.fill_between(
                prof.loc[ok, "bin_center"], prof.loc[ok, "p16"], prof.loc[ok, "p84"],
                color=col, alpha=0.14, linewidth=0.0,
            )

    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(-0.03, 1.04)
    ax.set_xlabel(r"True DIS inelasticity $y_{\mathrm{true}} = E_{\mathrm{had}} / E_\nu$")
    ax.set_ylabel(r"Leptonic PVT energy share $f_{\mathrm{lep}} = E_{\mathrm{dep}}^L / E_{\mathrm{dep}}^{\mathrm{evt}}$")
    ax.set_title(r"(b) Leptonic Energy Share $f_{\mathrm{lep}}$ vs $y_{\mathrm{true}}$ ($\nu$ vs $\bar{\nu}$, med & p16–p84)")
    ax.legend(loc="upper right", fontsize=7.9, framealpha=0.94)

    # ===== Panel (c): Universal Convex Mixture Line R_evt vs f_lep =====
    ax = axes[1, 0]
    f_edges = np.linspace(0.0, 1.0, 11)
    for cat, mk in [("CC_nue", "o"), ("CC_numu", "s"), ("CC_nutau", "D")]:
        sub = df[(df["truth_category"] == cat) & (df["edep_all_mev"] > min_evt_edep_mev)]
        prof = _binned_median_iqr(sub["f_lep"].to_numpy(), sub["R_evt"].to_numpy(), f_edges, min_count=8)
        prof["panel"] = "c_Revt_vs_flep"
        prof["series"] = cat
        profile_rows.append(prof)

        col = FLAVOUR_COLORS[cat]
        ok = prof["med"].notna()
        ax.plot(
            prof.loc[ok, "bin_center"], prof.loc[ok, "med"],
            marker=mk, markersize=5.2, lw=2.0, color=col,
            label=f"{FLAVOUR_LABELS[cat]} (med, p16–p84)",
            zorder=4,
        )
        ax.fill_between(
            prof.loc[ok, "bin_center"], prof.loc[ok, "p16"], prof.loc[ok, "p84"],
            color=col, alpha=0.14, linewidth=0.0, zorder=2,
        )

    # Analytic convex-mixture line using NC_nu med_R_H and CC_nue / CC_numu med_R_L
    r_h_ref = float(sum_by_cat.loc["NC_nu", "med_R_H"])
    r_l_e_ref = float(sum_by_cat.loc["CC_nue", "med_R_L"])
    r_l_mu_ref = float(sum_by_cat.loc["CC_numu", "med_R_L"])
    f_grid = np.linspace(0.0, 1.0, 100)
    ax.plot(
        f_grid, f_grid * r_l_e_ref + (1.0 - f_grid) * r_h_ref,
        "k--", lw=1.7, zorder=5,
        label=rf"Mixture $f R_{{L,e}} + (1-f) R_H$ ($R_H={r_h_ref:.3f}$, $R_{{L,e}}={r_l_e_ref:.3f}$)",
    )
    ax.plot(
        f_grid, f_grid * r_l_mu_ref + (1.0 - f_grid) * r_h_ref,
        color="#555555", ls=":", lw=1.4, zorder=5,
        label=rf"Mixture w/ $R_{{L,\mu}}={r_l_mu_ref:.3f}$",
    )

    # Subtle bottom occupancy strip on twin y-axis showing where CC_nue vs CC_numu events live in f_lep
    ax_occ = ax.twinx()
    f_hist_bins = np.linspace(0.0, 1.0, 26)
    for cat in ("CC_nue", "CC_numu"):
        sub = df[(df["truth_category"] == cat) & (df["edep_all_mev"] > min_evt_edep_mev)]
        cnt, _ = np.histogram(sub["f_lep"].dropna(), bins=f_hist_bins)
        frac = cnt / max(len(sub), 1)
        ax_occ.stairs(frac, f_hist_bins, fill=True, color=FLAVOUR_COLORS[cat], alpha=0.12, zorder=1)
    ax_occ.set_ylim(0.0, 2.8)
    ax_occ.set_yticks([])
    ax_occ.spines["right"].set_visible(False)

    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.68, 1.01)
    ax.set_xlabel(r"Leptonic PVT energy share $f_{\mathrm{lep}} = E_{\mathrm{dep}}^L / E_{\mathrm{dep}}^{\mathrm{evt}}$")
    ax.set_ylabel(r"Event Birks quenching ratio $R_{\mathrm{evt}}$")
    ax.set_title(r"(c) Universal Convex Mixture Law: $R_{\mathrm{evt}} = f_{\mathrm{lep}} R_L + (1-f_{\mathrm{lep}}) R_H$")
    ax.legend(loc="lower right", fontsize=7.6, framealpha=0.94)

    # ===== Panel (d): W vs PVT_Scint Vertex & Z_vtx Stratification =====
    ax = axes[1, 1]
    act_all = df[df["edep_all_mev"] > min_evt_edep_mev]
    z_vals = act_all["vtx_z_mm"].dropna().to_numpy()
    if len(z_vals) >= 20:
        z_lo, z_hi = float(np.quantile(z_vals, 0.01)), float(np.quantile(z_vals, 0.99))
        z_edges = np.linspace(z_lo, z_hi, 6)
    else:
        z_edges = np.linspace(-3000.0, -1800.0, 6)

    vtx_rows: list[dict[str, Any]] = []
    for cat in FLAVOURS:
        sub_c = act_all[act_all["truth_category"] == cat]
        for mat_name in ("W", "PVT", "Al", "Si", "SmCo", "AirOther"):
            sub_m = sub_c[sub_c["vtx_mat_name"] == mat_name]
            if len(sub_m) == 0:
                continue
            r_v = sub_m["R_evt"].dropna().to_numpy()
            vtx_rows.append({
                "truth_category": cat,
                "vtx_mat_name": mat_name,
                "z_slice": "all",
                "n_events": int(len(sub_m)),
                "frac_of_cat_pct": 100.0 * len(sub_m) / max(len(sub_c), 1),
                "med_R_evt": float(np.median(r_v)) if len(r_v) else np.nan,
                "p25_R_evt": float(np.quantile(r_v, 0.25)) if len(r_v) else np.nan,
                "p75_R_evt": float(np.quantile(r_v, 0.75)) if len(r_v) else np.nan,
                "sum_R_evt": float(sub_m["vis_all_mev"].sum() / max(sub_m["edep_all_mev"].sum(), 1e-12)),
                "mean_f_lep": float(sub_m["f_lep"].mean()),
            })

    # Plot Z_vtx profiles for W (solid filled) vs PVT (dashed open) across CC_nue, CC_numu, NC_nu
    for cat, mk in [("CC_nue", "o"), ("CC_numu", "s"), ("NC_nu", "^")]:
        col = FLAVOUR_COLORS[cat]
        for mat_name, ls, mfc, offset, tag in [
            ("W", "-", col, -6.0, "W vtx"),
            ("PVT", "--", "white", +6.0, "PVT vtx"),
        ]:
            sub_m = act_all[(act_all["truth_category"] == cat) & (act_all["vtx_mat_name"] == mat_name)]
            prof = _binned_median_iqr(sub_m["vtx_z_mm"].to_numpy(), sub_m["R_evt"].to_numpy(), z_edges, min_count=5)
            prof["panel"] = f"d_Revt_vs_Zvtx_{mat_name}"
            prof["series"] = cat
            profile_rows.append(prof)

            for _, prow in prof.iterrows():
                if prow["n"] > 0:
                    vtx_rows.append({
                        "truth_category": cat,
                        "vtx_mat_name": mat_name,
                        "z_slice": f"[{prow['bin_lo']:.0f},{prow['bin_hi']:.0f}]",
                        "n_events": int(prow["n"]),
                        "frac_of_cat_pct": np.nan,
                        "med_R_evt": prow["med"],
                        "p25_R_evt": prow["p25"],
                        "p75_R_evt": prow["p75"],
                        "sum_R_evt": np.nan,
                        "mean_f_lep": np.nan,
                    })

            ok = prof["med"].notna()
            if ok.any():
                x_c = prof.loc[ok, "bin_center"].to_numpy() + offset
                y_m = prof.loc[ok, "med"].to_numpy()
                y_lo = y_m - prof.loc[ok, "p25"].to_numpy()
                y_hi = prof.loc[ok, "p75"].to_numpy() - y_m
                ax.errorbar(
                    x_c, y_m, yerr=[np.clip(y_lo, 0, None), np.clip(y_hi, 0, None)],
                    linestyle=ls, marker=mk, color=col, markerfacecolor=mfc,
                    markeredgecolor=col, markeredgewidth=1.4, markersize=5.2,
                    lw=1.7, capsize=2.8, elinewidth=1.1,
                    label=f"{FLAVOUR_LABELS[cat]} ({tag}, $N={len(sub_m)}$)",
                )

    ax.set_ylim(0.68, 1.00)
    ax.set_xlabel(r"Primary interaction vertex $Z_{\mathrm{vtx}}$ [mm] (upstream $\rightarrow$ downstream)")
    ax.set_ylabel(r"Median $R_{\mathrm{evt}}$ (IQR error bars)")
    ax.set_title(r"(d) Vertex Material (W vs PVT) & Longitudinal $Z_{\mathrm{vtx}}$ Stratification")
    ax.legend(loc="lower left", fontsize=7.4, ncol=2, framealpha=0.94)

    fig.suptitle(
        r"D1 — Neutrino-Flavour Birks Quenching: Finite-Detector Mixture Law & Sub-Tree Decomposition ($N=40{,}000$)",
        fontsize=12.8, fontweight="bold", y=0.975,
    )

    fig_paths = save_figure(fig, "figD1_flavour_mixture", figures_dir=figures_dir)
    prof_df = pd.concat(profile_rows, ignore_index=True) if profile_rows else pd.DataFrame()
    vtx_df = pd.DataFrame(vtx_rows)

    t1 = save_table(summary_df, "d1_flavour_summary.csv", tables_dir=tables_dir)
    t2 = save_table(prof_df, "d1_mixture_profiles.csv", tables_dir=tables_dir)
    t3 = save_table(vtx_df, "d1_vertex_material_summary.csv", tables_dir=tables_dir)
    payload = {
        "figure": fig_paths,
        "tables": {"flavour_summary": t1, "mixture_profiles": t2, "vertex_material": t3},
        "flavour_medians": {
            row["truth_category"]: {
                "med_R_evt": row["med_R_evt"],
                "sum_R_evt": row["sum_R_evt"],
                "frac_R_lt_070_pct": row["frac_R_lt_070_pct"],
                "sum_f_lep": row["sum_f_lep"],
                "frac_de_from_lep_pct": row["frac_de_from_lep_pct"],
                "med_R_L": row["med_R_L"],
                "med_R_H": row["med_R_H"],
            }
            for row in summary_rows
        },
    }
    t4 = save_json(payload, "d1_summary.json", tables_dir=tables_dir)
    print(f"[D1] Saved {fig_paths['png']} & {fig_paths['pdf']} + tables ({t1}, {t2}, {t3}, {t4})")
    return payload


def main() -> None:
    ap = argparse.ArgumentParser(description="Generate D1 Flavour Mixture figure & tables.")
    ap.add_argument("--merged-dir", type=Path, default=MERGED_DIR)
    ap.add_argument("--figures-dir", type=Path, default=FIGURES_DIR)
    ap.add_argument("--tables-dir", type=Path, default=TABLES_DIR)
    args = ap.parse_args()
    build_d1(args.merged_dir, args.figures_dir, args.tables_dir)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Unit 6 — D4 & D4_supp: Primary Neutrino-Produced e vs mu Birks ON vs OFF.

Produces:
  - figures/figD4_neutrino_e_vs_mu_birks.{png,pdf}
  - figures/figD4_supp_pvt_vs_w_and_gun.{png,pdf}
  - reports/tables/d4_vs_Elep.csv
  - reports/tables/d4_vs_Edep.csv
  - reports/tables/d4_vs_Enu.csv
  - reports/tables/d4_gun_summary.csv
  - reports/tables/d4_tau_daughters.csv
  - reports/tables/d4_supp_stratifications.csv
  - reports/tables/d4_summary.json

Physics verified:
  - Contrasts canonical (ii-EM) alongside (i) Direct and (ii-a) Direct+delta.
  - Plots BOTH event-median [p16, p84] AND bin-summed R_bar = sum(V)/sum(E).
  - Explicitly guards 0/0 via active acceptance P(E_dep > 0.1 MeV) strip + 0.5 MeV check.
  - Covers all 3 x-axes (E_lep^true, E_dep,S, E_nu^true), absolute ON/OFF & Delta E [MeV],
    monoenergetic e-/mu- gun overlays, tau -> e/mu daughters, PVT vs W vertex,
    nu vs antinu (e- vs e+ annihil), and prompt (<=100 ns) vs all-time.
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
from matplotlib.gridspec import GridSpec
from plot_style import (
    E_MUC_W_GEV,
    FIGURES_DIR,
    MERGED_DIR,
    SCOPE_COLORS,
    TABLES_DIR,
    add_event_derived_columns,
    binned_ratio_stats,
    get_col,
    load_birks_events,
    save_figure,
    save_json,
    save_table,
    setup_pub_style,
)

# Log-spaced energy bin edges matching physics blueprint §3.3 (extended to 5500 GeV to cover all Stage C events up to 5026.2 GeV)
ELEP_BINS = np.array([10.0, 25.0, 50.0, 100.0, 160.0, 300.0, 600.0, 1000.0, 2000.0, 5500.0])
ENU_BINS = np.array([20.0, 50.0, 100.0, 200.0, 400.0, 700.0, 1200.0, 2000.0, 5500.0])
EDEP_BINS = np.logspace(np.log10(0.5), np.log10(1.0e5), 14)  # 0.5 MeV .. 100 GeV


def _load_gun_summary(merged_dir: Path) -> pd.DataFrame:
    """Load and summarize monoenergetic e-/mu- sanity guns if available."""
    p = merged_dir / "single_gun_events.parquet"
    if not p.exists():
        return pd.DataFrame()
    gdf = add_event_derived_columns(pd.read_parquet(p))

    cfg_col = get_col(gdf, "config_id", "config", default="nom").astype(str)
    part_col = get_col(gdf, "particle", default="").astype(str)
    # Fallback particle inference from lep_true_pdg if needed
    missing_p = part_col.isin(["", "nan", "None"])
    if missing_p.any():
        pdg = pd.to_numeric(gdf["lep_true_pdg"], errors="coerce").fillna(0).astype(int)
        part_col = np.where(np.abs(pdg) == 11, "e-", np.where(np.abs(pdg) == 13, "mu-", part_col))
    e_col = pd.to_numeric(get_col(gdf, "beam_energy_gev", "lep_true_E_gev"), errors="coerce")

    gdf = gdf.copy()
    gdf["_cfg"] = cfg_col
    gdf["_part"] = part_col
    gdf["_egev"] = np.round(e_col, 2)

    rows: list[dict[str, Any]] = []
    for (cfg, part, egev), grp in gdf.groupby(["_cfg", "_part", "_egev"]):
        for scope, vcol, ecol in [
            ("ii-EM", "lep_em_vis_mev", "lep_em_edep_mev"),
            ("ii-a", "lep_ioni_vis_mev", "lep_ioni_edep_mev"),
            ("i-Direct", "lep_dir_vis_mev", "lep_dir_edep_mev"),
            ("ii-all", "lep_all_vis_mev", "lep_all_edep_mev"),
        ]:
            ev = grp[ecol].to_numpy(dtype=np.float64)
            vv = grp[vcol].to_numpy(dtype=np.float64)
            act = ev > 0.1
            r = vv[act] / ev[act] if np.any(act) else np.array([], dtype=np.float64)
            sum_e = float(np.sum(ev))
            sum_v = float(np.sum(vv))
            rows.append({
                "config_id": str(cfg),
                "particle": str(part),
                "beam_energy_gev": float(egev),
                "scope": scope,
                "n_total": int(len(grp)),
                "n_active": int(np.sum(act)),
                "active_frac": float(np.mean(act)) if len(grp) else np.nan,
                "med_R": float(np.median(r)) if len(r) else np.nan,
                "p16_R": float(np.quantile(r, 0.16)) if len(r) else np.nan,
                "p84_R": float(np.quantile(r, 0.84)) if len(r) else np.nan,
                "sum_R": (sum_v / sum_e) if sum_e > 0 else np.nan,
                "med_edep_mev": float(np.median(ev[act])) if np.any(act) else np.nan,
                "mean_edep_mev": float(np.mean(ev)) if len(ev) else np.nan,
                "mean_de_mev": float(np.mean(ev - vv)) if len(ev) else np.nan,
            })
    return pd.DataFrame(rows).sort_values(["config_id", "particle", "scope", "beam_energy_gev"]).reset_index(drop=True)


def _overall_scope_stats(
    sub: pd.DataFrame,
    vcol: str,
    ecol: str,
    *,
    min_edep: float = 0.1,
) -> dict[str, Any]:
    ev = sub[ecol].to_numpy(dtype=np.float64)
    vv = sub[vcol].to_numpy(dtype=np.float64)
    act = np.isfinite(ev) & np.isfinite(vv) & (ev > min_edep)
    r = vv[act] / ev[act] if np.any(act) else np.array([], dtype=np.float64)
    sum_e = float(np.sum(ev[np.isfinite(ev)]))
    sum_v = float(np.sum(vv[np.isfinite(vv)]))
    return {
        "n_total": int(len(sub)),
        "n_active": int(np.sum(act)),
        "active_frac": float(np.mean(act)) if len(sub) else np.nan,
        "med_R": float(np.median(r)) if len(r) else np.nan,
        "p16_R": float(np.quantile(r, 0.16)) if len(r) else np.nan,
        "p84_R": float(np.quantile(r, 0.84)) if len(r) else np.nan,
        "sum_R": (sum_v / sum_e) if sum_e > 0 else np.nan,
        "med_edep_mev": float(np.median(ev[act])) if np.any(act) else np.nan,
        "mean_edep_mev": float(np.mean(ev)) if len(ev) else np.nan,
        "med_de_mev": float(np.median(ev[act] - vv[act])) if np.any(act) else np.nan,
        "mean_de_mev": float(np.mean(ev - vv)) if len(ev) else np.nan,
    }


def build_d4(
    merged_dir: Path = MERGED_DIR,
    figures_dir: Path = FIGURES_DIR,
    tables_dir: Path = TABLES_DIR,
) -> dict[str, Any]:
    setup_pub_style()
    df = load_birks_events(merged_dir)
    gun_df = _load_gun_summary(merged_dir)

    sub_e = df[(df["truth_category"] == "CC_nue") & (df["lep_track_id"] > 0)].copy()
    sub_mu = df[(df["truth_category"] == "CC_numu") & (df["lep_track_id"] > 0)].copy()
    sub_tau_e = df[(df["truth_category"] == "CC_nutau") & (np.abs(df["tau_lep_daughter_pdg"]) == 11)].copy()
    sub_tau_mu = df[(df["truth_category"] == "CC_nutau") & (np.abs(df["tau_lep_daughter_pdg"]) == 13)].copy()

    # -----------------------------------------------------------------------
    # Compute binned statistics tables across all 3 x-axes
    # -----------------------------------------------------------------------
    elep_tables: list[pd.DataFrame] = []
    scope_defs = [
        ("e", sub_e, "ii-EM", "lep_em_vis_mev", "lep_em_edep_mev"),
        ("e", sub_e, "ii-a", "lep_ioni_vis_mev", "lep_ioni_edep_mev"),
        ("e", sub_e, "i-Direct", "lep_dir_vis_mev", "lep_dir_edep_mev"),
        ("e", sub_e, "ii-all", "lep_all_vis_mev", "lep_all_edep_mev"),
        ("mu", sub_mu, "ii-EM", "lep_em_vis_mev", "lep_em_edep_mev"),
        ("mu", sub_mu, "ii-a", "lep_ioni_vis_mev", "lep_ioni_edep_mev"),
        ("mu", sub_mu, "i-Direct", "lep_dir_vis_mev", "lep_dir_edep_mev"),
        ("mu", sub_mu, "ii-all", "lep_all_vis_mev", "lep_all_edep_mev"),
    ]
    elep_map: dict[tuple[str, str], pd.DataFrame] = {}
    for part, s_df, sc, vc, ec in scope_defs:
        st = binned_ratio_stats(s_df["lep_true_E_gev"], s_df[vc], s_df[ec], ELEP_BINS, min_edep=0.1)
        st["particle"] = part
        st["scope"] = sc
        elep_map[(part, sc)] = st
        elep_tables.append(st)

    # E_dep matched x-axis
    edep_tables: list[pd.DataFrame] = []
    edep_map: dict[tuple[str, str], pd.DataFrame] = {}
    for part, s_df, sc, vc, ec in [
        ("e", sub_e, "ii-EM", "lep_em_vis_mev", "lep_em_edep_mev"),
        ("mu", sub_mu, "ii-EM", "lep_em_vis_mev", "lep_em_edep_mev"),
        ("mu", sub_mu, "i-Direct", "lep_dir_vis_mev", "lep_dir_edep_mev"),
        ("mu", sub_mu, "ii-a", "lep_ioni_vis_mev", "lep_ioni_edep_mev"),
    ]:
        st = binned_ratio_stats(s_df[ec], s_df[vc], s_df[ec], EDEP_BINS, min_edep=0.1)
        st["particle"] = part
        st["scope"] = sc
        edep_map[(part, sc)] = st
        edep_tables.append(st)

    # E_nu x-axis (+ tau -> e / tau -> mu + full-event reference)
    enu_tables: list[pd.DataFrame] = []
    enu_map: dict[str, pd.DataFrame] = {}
    for key, s_df, vc, ec in [
        ("e_ii-EM", sub_e, "lep_em_vis_mev", "lep_em_edep_mev"),
        ("mu_ii-EM", sub_mu, "lep_em_vis_mev", "lep_em_edep_mev"),
        ("mu_i-Direct", sub_mu, "lep_dir_vis_mev", "lep_dir_edep_mev"),
        ("tau_to_e", sub_tau_e, "tau_e_vis_mev", "tau_e_edep_mev"),
        ("tau_to_mu", sub_tau_mu, "tau_mu_vis_mev", "tau_mu_edep_mev"),
        ("evt_CC_nue", sub_e, "vis_all_mev", "edep_all_mev"),
        ("evt_CC_numu", sub_mu, "vis_all_mev", "edep_all_mev"),
    ]:
        st = binned_ratio_stats(s_df["E_nu_gev"], s_df[vc], s_df[ec], ENU_BINS, min_edep=0.1)
        st["series"] = key
        enu_map[key] = st
        enu_tables.append(st)

    # Also compute tau daughters vs daughter true energy
    tau_tables: list[pd.DataFrame] = []
    for key, s_df, vc, ec in [
        ("tau_to_e", sub_tau_e, "tau_e_vis_mev", "tau_e_edep_mev"),
        ("tau_to_mu", sub_tau_mu, "tau_mu_vis_mev", "tau_mu_edep_mev"),
    ]:
        st = binned_ratio_stats(s_df["tau_lep_daughter_E_gev"], s_df[vc], s_df[ec], ELEP_BINS, min_edep=0.1)
        st["series"] = key
        tau_tables.append(st)

    # =======================================================================
    # FIGURE 1: figD4_neutrino_e_vs_mu_birks (2x2 with acceptance sub-strip on (a))
    # =======================================================================
    fig = plt.figure(figsize=(15.0, 11.8))
    gs_outer = GridSpec(2, 2, figure=fig, hspace=0.33, wspace=0.29, top=0.92, bottom=0.065, left=0.065, right=0.935)

    # Panel (a) split into main ratio axes (top 76%) + active acceptance strip (bottom 24%)
    gs_a = gs_outer[0, 0].subgridspec(2, 1, height_ratios=[3.2, 1.0], hspace=0.06)
    ax_a = fig.add_subplot(gs_a[0])
    ax_acc = fig.add_subplot(gs_a[1], sharex=ax_a)
    ax_b = fig.add_subplot(gs_outer[0, 1])
    ax_c = fig.add_subplot(gs_outer[1, 0])
    ax_d = fig.add_subplot(gs_outer[1, 1])

    # ===== Panel (a): R & (1-R) vs E_lep^true + Gun Overlays + Acceptance =====
    for part, sc, col, ls, lw, lbl, show_band, show_sum in [
        ("e", "ii-EM", SCOPE_COLORS["e_em"], "-", 2.2, r"Prim. $e^\pm$ (ii-EM, med [p16–p84])", True, True),
        ("e", "ii-a", SCOPE_COLORS["e_ioni"], "--", 1.4, r"Prim. $e^\pm$ (ii-a Direct+$\delta$)", False, False),
        ("e", "i-Direct", SCOPE_COLORS["e_dir"], ":", 1.5, r"Prim. $e^\pm$ (i Direct stub)", False, False),
        ("mu", "ii-EM", SCOPE_COLORS["mu_em"], "-", 2.2, r"Prim. $\mu^\pm$ (ii-EM, med [p16–p84])", True, True),
        ("mu", "ii-a", SCOPE_COLORS["mu_ioni"], "--", 1.6, r"Prim. $\mu^\pm$ (ii-a Direct+$\delta$)", False, False),
        ("mu", "i-Direct", SCOPE_COLORS["mu_dir"], ":", 1.7, r"Prim. $\mu^\pm$ (i Direct)", False, False),
    ]:
        st = elep_map[(part, sc)]
        ok = st["med_R"].notna()
        if not ok.any():
            continue
        ax_a.plot(
            st.loc[ok, "bin_center"], st.loc[ok, "med_R"],
            linestyle=ls, lw=lw, color=col, label=lbl, zorder=4,
        )
        if show_band:
            ax_a.fill_between(
                st.loc[ok, "bin_center"], st.loc[ok, "p16_R"], st.loc[ok, "p84_R"],
                color=col, alpha=0.16, linewidth=0.0, zorder=2,
            )
        if show_sum:
            ok_s = st["sum_R"].notna()
            mk = "D" if part == "e" else "s"
            ptex = r"$e^\pm$" if part == "e" else r"$\mu^\pm$"
            ax_a.plot(
                st.loc[ok_s, "bin_center"], st.loc[ok_s, "sum_R"],
                linestyle="none", marker=mk, markersize=5.0,
                color=col, markeredgecolor="#111111", markeredgewidth=0.6,
                label=f"Prim. {ptex} (ii-EM, " + r"$\sum V/\sum E$)",
                zorder=5,
            )

    # Overlay nominal monoenergetic e-/mu- sanity guns if present
    if not gun_df.empty:
        for part, col, mk, glbl in [
            ("e-", "#003366", "*", r"Gun $e^-$ nom (ii-EM, $\sum V/\sum E$)"),
            ("mu-", "#005544", "P", r"Gun $\mu^-$ nom (ii-EM, $\sum V/\sum E$)"),
        ]:
            sg = gun_df[(gun_df["config_id"] == "nom") & (gun_df["particle"] == part) & (gun_df["scope"] == "ii-EM")]
            if not sg.empty:
                ax_a.plot(
                    sg["beam_energy_gev"], sg["sum_R"],
                    linestyle="none", marker=mk, markersize=7.5 if mk == "*" else 6.0,
                    color=col, markeredgecolor="white", markeredgewidth=0.4,
                    label=glbl, zorder=6,
                )

    ax_a.axvline(E_MUC_W_GEV, color="#444444", ls="--", lw=1.1, zorder=1)
    ax_a.text(
        E_MUC_W_GEV * 1.08, 0.987, r"$E_{\mu,c}(W)\approx 160$ GeV",
        fontsize=7.6, color="#333333", fontweight="bold", va="center",
        bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="none", alpha=0.88),
        zorder=6,
    )

    ax_a.set_xscale("log")
    ax_a.set_xlim(10.0, 5500.0)
    ax_a.set_ylim(0.918, 0.992)
    ax_a.set_ylabel(r"Quenching ratio $R = E_{\mathrm{Birks}} / E_{\mathrm{dep}}$")
    ax_a.set_title(r"(a) Primary $e^\pm$ vs $\mu^\pm$ Scopes (i), (ii-a), (ii-EM) vs $E_\ell^{\mathrm{true}}$")
    plt.setp(ax_a.get_xticklabels(), visible=False)
    ax_a.legend(loc="lower left", fontsize=6.6, ncol=2, framealpha=0.94, columnspacing=0.8)

    # Right twin axis for Fractional Quenching Loss (1 - R) [%]
    ax_a_r = ax_a.twinx()
    y0, y1 = ax_a.get_ylim()
    ax_a_r.set_ylim(100.0 * (1.0 - y0), 100.0 * (1.0 - y1))
    ax_a_r.set_ylabel(r"Quenching loss $1 - R$ [%]", fontsize=9.0, color="#444444")
    ax_a_r.tick_params(axis="y", labelsize=8.4, colors="#444444")
    ax_a_r.grid(False)

    # Active acceptance sub-strip under Panel (a)
    for part, sc, col, ls, lbl in [
        ("e", "ii-EM", SCOPE_COLORS["e_em"], "-", r"$e$ (ii-EM)"),
        ("e", "i-Direct", SCOPE_COLORS["e_dir"], ":", r"$e$ (i)"),
        ("mu", "ii-EM", SCOPE_COLORS["mu_em"], "-", r"$\mu$ (ii-EM)"),
        ("mu", "i-Direct", SCOPE_COLORS["mu_dir"], ":", r"$\mu$ (i)"),
    ]:
        st = elep_map[(part, sc)]
        ok = st["active_frac"].notna()
        ax_acc.plot(
            st.loc[ok, "bin_center"], 100.0 * st.loc[ok, "active_frac"],
            linestyle=ls, lw=1.6, color=col, label=lbl,
        )
    ax_acc.axvline(E_MUC_W_GEV, color="#444444", ls="--", lw=1.1, zorder=1)
    ax_acc.set_ylim(0.0, 108.0)
    ax_acc.set_yticks([0, 50, 100])
    ax_acc.set_xlabel(r"True primary lepton energy $E_\ell^{\mathrm{true}}$ [GeV]")
    ax_acc.set_ylabel("Active\n>0.1 MeV [%]", fontsize=7.6)
    ax_acc.legend(loc="lower right", fontsize=6.5, ncol=4, framealpha=0.92, handlelength=1.2, columnspacing=0.6)

    # ===== Panel (b): Absolute ON/OFF & Delta E [MeV] vs E_lep^true =====
    for part, sc, col, lbl_p in [
        ("e", "ii-EM", SCOPE_COLORS["e_em"], r"Prim. $e^\pm$ (ii-EM)"),
        ("mu", "ii-EM", SCOPE_COLORS["mu_em"], r"Prim. $\mu^\pm$ (ii-EM)"),
    ]:
        st = elep_map[(part, sc)]
        ok = st["med_edep_mev"].notna() & (st["med_edep_mev"] > 0)
        if not ok.any():
            continue
        xc = st.loc[ok, "bin_center"]
        ax_b.plot(xc, st.loc[ok, "med_edep_mev"], "-", lw=2.0, color=col, label=rf"{lbl_p}: Birks OFF $E_{{\mathrm{{dep}}}}$")
        ax_b.plot(xc, st.loc[ok, "med_vis_mev"], "--", lw=1.6, color=col, alpha=0.85, label=rf"{lbl_p}: Birks ON $E_{{\mathrm{{Birks}}}}$")
        ax_b.fill_between(
            xc,
            np.clip(st.loc[ok, "p16_edep_mev"], 1e-2, None),
            np.clip(st.loc[ok, "p84_edep_mev"], 1e-2, None),
            color=col, alpha=0.12, linewidth=0.0,
        )
        ok_de = ok & (st["med_de_mev"] > 0)
        ax_b.plot(
            st.loc[ok_de, "bin_center"], st.loc[ok_de, "med_de_mev"],
            "o:", lw=1.8, markersize=4.4, color=col,
            label=rf"{lbl_p}: Quenching loss $\Delta E$ (med)",
        )
        ax_b.fill_between(
            st.loc[ok_de, "bin_center"],
            np.clip(st.loc[ok_de, "p16_de_mev"], 1e-2, None),
            np.clip(st.loc[ok_de, "p84_de_mev"], 1e-2, None),
            color=col, alpha=0.10, linewidth=0.0,
        )

    # Also show direct muon (i) median E_dep as faint reference
    st_mdir = elep_map[("mu", "i-Direct")]
    ok_md = st_mdir["med_edep_mev"].notna() & (st_mdir["med_edep_mev"] > 0)
    if ok_md.any():
        ax_b.plot(
            st_mdir.loc[ok_md, "bin_center"], st_mdir.loc[ok_md, "med_edep_mev"],
            "-.", lw=1.4, color=SCOPE_COLORS["mu_dir"],
            label=r"Prim. $\mu^\pm$ (i Direct): $E_{\mathrm{dep}}$",
        )

    ax_b.axvline(E_MUC_W_GEV, color="#444444", ls="--", lw=1.1, zorder=1)
    ax_b.text(
        E_MUC_W_GEV * 1.10, 1.0e6, r"$E_{\mu,c}(W)\approx 160$ GeV",
        fontsize=7.6, color="#333333", fontweight="bold", va="top",
        bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="none", alpha=0.88),
        zorder=6,
    )
    ax_b.set_xscale("log")
    ax_b.set_yscale("log")
    ax_b.set_xlim(10.0, 5500.0)
    ax_b.set_ylim(0.3, 2.5e6)
    ax_b.set_xlabel(r"True primary lepton energy $E_\ell^{\mathrm{true}}$ [GeV]")
    ax_b.set_ylabel(r"PVT energy deposit or loss $\Delta E$ [MeV] (med & p16–p84)")
    ax_b.set_title(r"(b) Absolute Birks OFF ($E_{\mathrm{dep}}$), ON ($E_{\mathrm{Birks}}$) & Loss $\Delta E$ vs $E_\ell^{\mathrm{true}}$")
    ax_b.legend(loc="upper left", fontsize=7.0, ncol=1, framealpha=0.94)

    # ===== Panel (c): R vs Matched Deposited Scintillator Energy E_dep,S =====
    for part, sc, col, ls, lbl, show_band, show_sum in [
        ("e", "ii-EM", SCOPE_COLORS["e_em"], "-", r"Prim. $e^\pm$ (ii-EM, med [p16–p84])", True, True),
        ("mu", "ii-EM", SCOPE_COLORS["mu_em"], "-", r"Prim. $\mu^\pm$ (ii-EM, med [p16–p84])", True, True),
        ("mu", "ii-a", SCOPE_COLORS["mu_ioni"], "--", r"Prim. $\mu^\pm$ (ii-a Direct+$\delta$)", False, False),
        ("mu", "i-Direct", SCOPE_COLORS["mu_dir"], ":", r"Prim. $\mu^\pm$ (i Direct)", False, False),
    ]:
        st = edep_map[(part, sc)]
        ok = st["med_R"].notna()
        if not ok.any():
            continue
        ax_c.plot(st.loc[ok, "bin_center"], st.loc[ok, "med_R"], linestyle=ls, lw=2.0, color=col, label=lbl, zorder=4)
        if show_band:
            ax_c.fill_between(
                st.loc[ok, "bin_center"], st.loc[ok, "p16_R"], st.loc[ok, "p84_R"],
                color=col, alpha=0.16, linewidth=0.0, zorder=2,
            )
        if show_sum:
            ok_s = st["sum_R"].notna()
            mk = "D" if part == "e" else "s"
            ptex = r"$e^\pm$" if part == "e" else r"$\mu^\pm$"
            ax_c.plot(
                st.loc[ok_s, "bin_center"], st.loc[ok_s, "sum_R"],
                linestyle="none", marker=mk, markersize=4.8,
                color=col, markeredgecolor="#111111", markeredgewidth=0.6,
                label=f"Prim. {ptex} (" + r"$\sum V/\sum E$)",
                zorder=5,
            )

    ax_c.axvline(55.0, color="#666666", ls=":", lw=1.1)
    ax_c.text(
        62.0, 0.987, r"Typical MIP $\mu$ (~55 MeV)",
        fontsize=7.4, color="#444444", va="center",
        bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="none", alpha=0.88),
        zorder=6,
    )
    ax_c.set_xscale("log")
    ax_c.set_xlim(0.5, 1.0e5)
    ax_c.set_ylim(0.912, 0.992)
    ax_c.set_xlabel(r"Deposited PVT scintillator energy $E_{\mathrm{dep},S}$ [MeV]")
    ax_c.set_ylabel(r"Quenching ratio $R = E_{\mathrm{Birks},S} / E_{\mathrm{dep},S}$")
    ax_c.set_title(r"(c) $R$ at Matched Deposited Energy $E_{\mathrm{dep},S}$ (MIP $\rightarrow$ Radiative Convergence)")
    ax_c.legend(loc="lower left", fontsize=7.2, ncol=2, framealpha=0.94)

    # ===== Panel (d): R vs True Neutrino Energy E_nu^true + tau -> e/mu =====
    for key, col, ls, mk, lbl, show_band, show_sum in [
        ("e_ii-EM", SCOPE_COLORS["e_em"], "-", "D", r"Prim. $e^\pm$ (ii-EM, $\nu_e$ CC)", True, True),
        ("mu_ii-EM", SCOPE_COLORS["mu_em"], "-", "s", r"Prim. $\mu^\pm$ (ii-EM, $\nu_\mu$ CC)", True, True),
        ("tau_to_e", SCOPE_COLORS["tau_e"], "--", "^", r"$\tau \rightarrow e$ tree ($\nu_\tau$ CC)", False, True),
        ("tau_to_mu", SCOPE_COLORS["tau_mu"], "--", "v", r"$\tau \rightarrow \mu$ tree ($\nu_\tau$ CC)", False, True),
        ("evt_CC_nue", "#0077BB", "-.", None, r"Full event $\nu_e$ CC (med)", False, False),
        ("evt_CC_numu", "#009988", "-.", None, r"Full event $\nu_\mu$ CC (med)", False, False),
    ]:
        st = enu_map[key]
        ok = st["med_R"].notna()
        if not ok.any():
            continue
        alpha_l = 0.55 if key.startswith("evt_") else 1.0
        lw_l = 1.4 if key.startswith("evt_") else 2.0
        ax_d.plot(
            st.loc[ok, "bin_center"], st.loc[ok, "med_R"],
            linestyle=ls, lw=lw_l, color=col, alpha=alpha_l, label=lbl, zorder=4,
        )
        if show_band:
            ax_d.fill_between(
                st.loc[ok, "bin_center"], st.loc[ok, "p16_R"], st.loc[ok, "p84_R"],
                color=col, alpha=0.15, linewidth=0.0, zorder=2,
            )
        if show_sum and mk is not None:
            ok_s = st["sum_R"].notna()
            ax_d.plot(
                st.loc[ok_s, "bin_center"], st.loc[ok_s, "sum_R"],
                linestyle="none", marker=mk, markersize=4.6,
                color=col, markeredgecolor="#111111", markeredgewidth=0.5, zorder=5,
            )

    ax_d.set_xscale("log")
    ax_d.set_xlim(20.0, 5500.0)
    ax_d.set_ylim(0.73, 0.995)
    ax_d.set_xlabel(r"True incoming neutrino energy $E_\nu^{\mathrm{true}}$ [GeV]")
    ax_d.set_ylabel(r"Quenching ratio $R$ (lines: med, markers: $\sum V/\sum E$)")
    ax_d.set_title(r"(d) $R$ vs $E_\nu^{\mathrm{true}}$: Primary $e/\mu$, $\tau \rightarrow e/\mu$ Daughters & Whole Event")
    ax_d.legend(loc="lower right", fontsize=7.3, ncol=2, framealpha=0.94)

    fig.suptitle(
        r"D4 — Primary Neutrino-Produced $e^\pm$ vs $\mu^\pm$ in PVT Scintillator: Birks ON vs OFF ($k_B=0.126$ mm/MeV)",
        fontsize=12.6, fontweight="bold", y=0.975,
    )
    fig1_paths = save_figure(fig, "figD4_neutrino_e_vs_mu_birks", figures_dir=figures_dir)

    # =======================================================================
    # FIGURE 2: figD4_supp_pvt_vs_w_and_gun (2x2 Supplemental Stratifications)
    # =======================================================================
    fig_s, s_axes = plt.subplots(2, 2, figsize=(14.6, 10.8))
    fig_s.subplots_adjust(hspace=0.34, wspace=0.28, top=0.92, bottom=0.07, left=0.07, right=0.97)
    supp_rows: list[pd.DataFrame] = []

    # ---- Supp (a): PVT_Scint vs W vertex stratification ----
    ax = s_axes[0, 0]
    for part, s_df, col in [("e", sub_e, SCOPE_COLORS["e_em"]), ("mu", sub_mu, SCOPE_COLORS["mu_em"])]:
        for mat, ls, mk, mfc in [("W", "-", "o", col), ("PVT", "--", "s", "white")]:
            sm = s_df[s_df["vtx_mat_name"] == mat]
            st = binned_ratio_stats(sm["lep_true_E_gev"], sm["lep_em_vis_mev"], sm["lep_em_edep_mev"], ELEP_BINS, min_edep=0.1, min_active=3)
            st["panel"] = "supp_a_vtx_mat"
            st["group"] = f"{part}_{mat}"
            supp_rows.append(st)
            ok = st["med_R"].notna()
            if ok.any():
                ov = _overall_scope_stats(sm, "lep_em_vis_mev", "lep_em_edep_mev")
                plbl = r"$e^\pm$" if part == "e" else r"$\mu^\pm$"
                ax.plot(
                    st.loc[ok, "bin_center"], st.loc[ok, "med_R"],
                    linestyle=ls, marker=mk, markersize=4.6, color=col,
                    markerfacecolor=mfc, markeredgecolor=col, markeredgewidth=1.3,
                    lw=1.8, label=f"{plbl} {mat} vtx ($N={len(sm)}$, $\\overline{{R}}={ov['sum_R']:.4f}$)",
                )
                if mat == "W":
                    ax.fill_between(
                        st.loc[ok, "bin_center"], st.loc[ok, "p16_R"], st.loc[ok, "p84_R"],
                        color=col, alpha=0.14, linewidth=0.0,
                    )
    ax.axvline(E_MUC_W_GEV, color="#444444", ls="--", lw=1.0)
    ax.text(
        E_MUC_W_GEV * 1.08, 0.985, r"$E_{\mu,c}(W)\approx 160$ GeV",
        fontsize=7.5, color="#333333", fontweight="bold", va="center",
        bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="none", alpha=0.88),
        zorder=6,
    )
    ax.set_xscale("log")
    ax.set_xlim(10.0, 5500.0)
    ax.set_ylim(0.920, 0.992)
    ax.set_xlabel(r"True primary lepton energy $E_\ell^{\mathrm{true}}$ [GeV]")
    ax.set_ylabel(r"Canonical (ii-EM) quenching ratio $R$")
    ax.set_title(r"(a) Vertex Material Stratification: W vs PVT Scintillator (ii-EM)")
    ax.legend(loc="lower left", fontsize=7.5, framealpha=0.94)

    # ---- Supp (b): nu vs antinu (e- vs e+ annihil & mu- vs mu+) ----
    ax = s_axes[0, 1]
    annihil_lines = [r"$e^+$ vs $e^-$ annihil share of $E_{\mathrm{lep,all}}$:"]
    for part, s_df, col in [("e", sub_e, SCOPE_COLORS["e_em"]), ("mu", sub_mu, SCOPE_COLORS["mu_em"])]:
        for is_anti, ls, mk, mfc, sign_lbl in [
            (False, "-", "o", col, r"$e^-$ ($\nu_e$)" if part == "e" else r"$\mu^-$ ($\nu_\mu$)"),
            (True, "--", "s", "white", r"$e^+$ ($\bar{\nu}_e$)" if part == "e" else r"$\mu^+$ ($\bar{\nu}_\mu$)"),
        ]:
            sm = s_df[s_df["is_antinu"] == is_anti]
            st = binned_ratio_stats(sm["lep_true_E_gev"], sm["lep_em_vis_mev"], sm["lep_em_edep_mev"], ELEP_BINS, min_edep=0.1)
            st["panel"] = "supp_b_nu_antinu"
            st["group"] = f"{part}_{'antinu' if is_anti else 'nu'}"
            supp_rows.append(st)
            ok = st["med_R"].notna()
            ov = _overall_scope_stats(sm, "lep_em_vis_mev", "lep_em_edep_mev")
            if ok.any():
                ax.plot(
                    st.loc[ok, "bin_center"], st.loc[ok, "med_R"],
                    linestyle=ls, marker=mk, markersize=4.5, color=col,
                    markerfacecolor=mfc, markeredgecolor=col, markeredgewidth=1.3,
                    lw=1.8, label=rf"{sign_lbl} ($\overline{{R}}={ov['sum_R']:.4f}$)",
                )
            if part == "e" and len(sm) > 0:
                ann_pct = 100.0 * float(sm["lep_proc_annihil_edep_mev"].sum()) / max(float(sm["lep_all_edep_mev"].sum()), 1e-12)
                annihil_lines.append(f"  {sign_lbl}: {ann_pct:.3f}%")

    ax.text(
        0.975, 0.96, "\n".join(annihil_lines), transform=ax.transAxes,
        ha="right", va="top", fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F8F8F8", edgecolor="#BBBBBB", alpha=0.92),
    )
    ax.axvline(E_MUC_W_GEV, color="#444444", ls="--", lw=1.0)
    ax.set_xscale("log")
    ax.set_xlim(10.0, 5500.0)
    ax.set_ylim(0.920, 0.992)
    ax.set_xlabel(r"True primary lepton energy $E_\ell^{\mathrm{true}}$ [GeV]")
    ax.set_ylabel(r"Canonical (ii-EM) quenching ratio $R$")
    ax.set_title(r"(b) $\nu$ vs $\bar{\nu}$ Stratification ($e^-$ vs $e^+$ annihil & $\mu^-$ vs $\mu^+$)")
    ax.legend(loc="lower left", fontsize=7.6, framealpha=0.94)

    # ---- Supp (c): Prompt (<=100 ns) vs All-Time & E_min in {0.1, 0.5} MeV ----
    ax = s_axes[1, 0]
    thr_lines = [r"$E_{\min}=0.5$ vs $0.1$ MeV check ($\Delta\mathrm{med}$, acc):"]
    for part, s_df, col, plbl in [
        ("e", sub_e, SCOPE_COLORS["e_em"], r"Prim. $e^\pm$"),
        ("mu", sub_mu, SCOPE_COLORS["mu_em"], r"Prim. $\mu^\pm$"),
    ]:
        # Prompt vs all-time for (ii-EM) and (ii-all)
        for tag, vc, ec, ls, mk in [
            ("ii-EM all-time", "lep_em_vis_mev", "lep_em_edep_mev", "-", "o"),
            ("ii-EM prompt ≤100ns", "lep_em_prompt_vis_mev", "lep_em_prompt_edep_mev", "--", "s"),
            ("ii-all all-time", "lep_all_vis_mev", "lep_all_edep_mev", ":", "^"),
        ]:
            st = binned_ratio_stats(s_df["lep_true_E_gev"], s_df[vc], s_df[ec], ELEP_BINS, min_edep=0.1)
            st["panel"] = "supp_c_prompt_time"
            st["group"] = f"{part}_{tag}"
            supp_rows.append(st)
            ok = st["sum_R"].notna()
            if ok.any():
                ax.plot(
                    st.loc[ok, "bin_center"], st.loc[ok, "sum_R"],
                    linestyle=ls, marker=mk, markersize=4.2, lw=1.7, color=col,
                    alpha=0.95 if "ii-EM" in tag else 0.70,
                    label=f"{plbl} {tag}",
                )

        # Threshold sensitivity E_min = 0.1 vs 0.5 MeV
        s01 = _overall_scope_stats(s_df, "lep_em_vis_mev", "lep_em_edep_mev", min_edep=0.1)
        s05 = _overall_scope_stats(s_df, "lep_em_vis_mev", "lep_em_edep_mev", min_edep=0.5)
        dmed_pp = 100.0 * (s05["med_R"] - s01["med_R"])
        thr_lines.append(
            f"  {plbl} (ii-EM): Δmed={dmed_pp:+.4f} pp | acc {100*s01['active_frac']:.1f}%→{100*s05['active_frac']:.1f}%"
        )
        # Also record E_min=0.5 binned table
        st05 = binned_ratio_stats(s_df["lep_true_E_gev"], s_df["lep_em_vis_mev"], s_df["lep_em_edep_mev"], ELEP_BINS, min_edep=0.5)
        st05["panel"] = "supp_c_emin_0p5"
        st05["group"] = f"{part}_ii-EM_emin0p5"
        supp_rows.append(st05)

    ax.text(
        0.025, 0.96, "\n".join(thr_lines), transform=ax.transAxes,
        ha="left", va="top", fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F8F8F8", edgecolor="#BBBBBB", alpha=0.93),
    )
    ax.axvline(E_MUC_W_GEV, color="#444444", ls="--", lw=1.0)
    ax.set_xscale("log")
    ax.set_xlim(10.0, 5500.0)
    ax.set_ylim(0.920, 0.992)
    ax.set_xlabel(r"True primary lepton energy $E_\ell^{\mathrm{true}}$ [GeV]")
    ax.set_ylabel(r"Bin-summed quenching ratio $\overline{R} = \sum V / \sum E$")
    ax.set_title(r"(c) Prompt ($\leq 100$ ns) vs All-Time & $E_{\min} \in \{0.1, 0.5\}$ MeV Guard")
    ax.legend(loc="lower left", fontsize=7.0, ncol=2, framealpha=0.94)

    # ---- Supp (d): Monoenergetic e-/mu- Guns (Nom vs Fine) vs Neutrino Leptons ----
    ax = s_axes[1, 1]
    # Background neutrino canonical (ii-EM) curves
    for part, col, lbl in [("e", SCOPE_COLORS["e_em"], r"$\nu_e$ CC prim. $e$ (ii-EM)"), ("mu", SCOPE_COLORS["mu_em"], r"$\nu_\mu$ CC prim. $\mu$ (ii-EM)")]:
        st = elep_map[(part, "ii-EM")]
        ok = st["sum_R"].notna()
        ax.plot(st.loc[ok, "bin_center"], st.loc[ok, "sum_R"], "-", lw=1.6, color=col, alpha=0.45, label=lbl)

    if not gun_df.empty:
        gun_specs = [
            ("nom", "e-", "ii-EM", SCOPE_COLORS["e_em"], "-", "o", r"Gun $e^-$ nom (ii-EM)"),
            ("fine", "e-", "ii-EM", "#332288", "--", "^", r"Gun $e^-$ fine (ii-EM)"),
            ("nom", "mu-", "ii-EM", SCOPE_COLORS["mu_em"], "-", "s", r"Gun $\mu^-$ nom (ii-EM)"),
            ("fine", "mu-", "ii-EM", "#228833", "--", "D", r"Gun $\mu^-$ fine (ii-EM)"),
            ("nom", "mu-", "i-Direct", SCOPE_COLORS["mu_dir"], ":", "v", r"Gun $\mu^-$ nom (i Direct)"),
            ("fine", "mu-", "i-Direct", "#CC3311", "-.", "P", r"Gun $\mu^-$ fine (i Direct)"),
        ]
        for cfg, part, sc, col, ls, mk, lbl in gun_specs:
            sg = gun_df[(gun_df["config_id"] == cfg) & (gun_df["particle"] == part) & (gun_df["scope"] == sc)]
            if sg.empty:
                continue
            ax.plot(
                sg["beam_energy_gev"], sg["sum_R"],
                linestyle=ls, marker=mk, markersize=5.4, lw=1.8, color=col, label=lbl,
            )
    else:
        ax.text(
            0.5, 0.5, "single_gun_events.parquet not present",
            transform=ax.transAxes, ha="center", va="center", fontsize=10.0, color="#666666",
        )

    ax.axvline(E_MUC_W_GEV, color="#444444", ls="--", lw=1.1)
    ax.set_xscale("log")
    ax.set_xlim(8.0, 2600.0)
    ax.set_ylim(0.935, 0.990)
    ax.set_xlabel(r"Beam / primary lepton energy $E_\ell^{\mathrm{true}}$ [GeV]")
    ax.set_ylabel(r"Bin-summed quenching ratio $\overline{R} = \sum V / \sum E$")
    ax.set_title(r"(d) Monoenergetic $e^-/\mu^-$ Guns (Nom vs Fine Cut/Step) vs $\nu$ Leptons")
    ax.legend(loc="lower left", fontsize=7.0, ncol=2, framealpha=0.94)

    fig_s.suptitle(
        r"D4 (Supplement) — Vertex Material (PVT vs W), $\nu$ vs $\bar{\nu}$, Prompt Gate, $E_{\min}$ Guard & Sanity Guns",
        fontsize=12.4, fontweight="bold", y=0.975,
    )
    fig2_paths = save_figure(fig_s, "figD4_supp_pvt_vs_w_and_gun", figures_dir=figures_dir)

    # -----------------------------------------------------------------------
    # Export machine-readable tables & JSON summary
    # -----------------------------------------------------------------------
    p_elep = save_table(pd.concat(elep_tables, ignore_index=True), "d4_vs_Elep.csv", tables_dir=tables_dir)
    p_edep = save_table(pd.concat(edep_tables, ignore_index=True), "d4_vs_Edep.csv", tables_dir=tables_dir)
    p_enu = save_table(pd.concat(enu_tables, ignore_index=True), "d4_vs_Enu.csv", tables_dir=tables_dir)
    p_tau = save_table(pd.concat(tau_tables, ignore_index=True), "d4_tau_daughters.csv", tables_dir=tables_dir)
    p_supp = save_table(pd.concat(supp_rows, ignore_index=True), "d4_supp_stratifications.csv", tables_dir=tables_dir)
    p_gun = save_table(gun_df, "d4_gun_summary.csv", tables_dir=tables_dir) if not gun_df.empty else ""

    overall_summary: dict[str, Any] = {}
    for part, s_df, sc, vc, ec in scope_defs:
        overall_summary[f"{part}_{sc}"] = _overall_scope_stats(s_df, vc, ec, min_edep=0.1)

    payload = {
        "figures": {"main": fig1_paths, "supp": fig2_paths},
        "tables": {
            "vs_Elep": p_elep,
            "vs_Edep": p_edep,
            "vs_Enu": p_enu,
            "tau_daughters": p_tau,
            "supp_stratifications": p_supp,
            "gun_summary": p_gun,
        },
        "overall_scopes": overall_summary,
    }
    p_json = save_json(payload, "d4_summary.json", tables_dir=tables_dir)
    print(f"[D4] Saved {fig1_paths['png']} & {fig2_paths['png']} + tables ({p_json})")
    return payload


def main() -> None:
    ap = argparse.ArgumentParser(description="Generate D4 & D4_supp Primary e vs mu Birks figures & tables.")
    ap.add_argument("--merged-dir", type=Path, default=MERGED_DIR)
    ap.add_argument("--figures-dir", type=Path, default=FIGURES_DIR)
    ap.add_argument("--tables-dir", type=Path, default=TABLES_DIR)
    args = ap.parse_args()
    build_d4(args.merged_dir, args.figures_dir, args.tables_dir)


if __name__ == "__main__":
    main()

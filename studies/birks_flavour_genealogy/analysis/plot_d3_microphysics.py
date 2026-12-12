#!/usr/bin/env python3
"""Unit 6 — D3: Step- & Track-Level Birks Microphysics (Strictly E_dep & Delta E Weighted).

Produces:
  - figures/figD3_step_microphysics.{png,pdf}
  - reports/tables/d3_channel_summary.csv
  - reports/tables/d3_cumulative_ekin.csv
  - reports/tables/d3_track_qt_summary.csv
  - reports/tables/d3_neutral_niel_audit.csv
  - reports/tables/d3_summary.json

Physics verified:
  - NEVER computes unweighted step means! Every distribution, profile, and quantile
    is strictly weighted by E_dep or Delta E = E_dep - E_Birks directly from the
    BirksHists/ TH1D & TH2D histograms (inclusive of underflow/overflow flow bins).
  - H-A3: Cumulative Delta E(< E_kin,pre) / Delta E_tot isolates the <500 keV
    stopping-e± Bragg tail in EM showers vs MIP muons.
  - H-B1: Exposes q_s vs S_eff along the analytic Birks curve 1/(1 + k_B S), track-level
    q_t vs T_{0,t}, and step-length Delta s chord-averaging / short-step Landau spikes.
  - H-B2: Neutral (gamma vs excluded neutron) & NIEL audit across all 4 flavours.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from plot_style import (
    FIGURES_DIR,
    FLAVOUR_LABELS,
    FLAVOURS,
    HCHAN_COLORS,
    HCHAN_LABELS,
    HIST_CHAN_NAMES,
    KB_PVT_MM_PER_MEV,
    MERGED_DIR,
    TABLES_DIR,
    load_birks_events,
    log_cdf_fraction_at,
    open_uproot_hist,
    save_figure,
    save_json,
    save_table,
    setup_pub_style,
    weighted_quantiles_1d,
)


def _read_th1(
    rf: Any,
    cat: str,
    name: str,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Read TH1D returning (in_range_vals, edges, underflow, overflow)."""
    h = open_uproot_hist(rf, cat, name)
    if h is None:
        raise KeyError(f"Missing TH1D '{cat}/{name}' in microphysics_hists_40k.root")
    vals_flow = np.asarray(h.values(flow=True), dtype=np.float64)
    edges = np.asarray(h.axis(0).edges(), dtype=np.float64)
    return vals_flow[1:-1], edges, float(vals_flow[0]), float(vals_flow[-1])


def _read_th2(
    rf: Any,
    cat: str,
    name: str,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Read TH2D returning (grid_xy[nx, ny], x_edges, y_edges, total_flow_sum).

    Folds y==1.0 exact upper-boundary overflow (vals[:, -1]) into the top y-bin
    (and y<0 underflow into y-bin 0) so zero q_s==1.0 weight is ever dropped.
    """
    h = open_uproot_hist(rf, cat, name)
    if h is None:
        raise KeyError(f"Missing TH2D '{cat}/{name}' in microphysics_hists_40k.root")
    vflow = np.asarray(h.values(flow=True), dtype=np.float64)
    x_edges = np.asarray(h.axis(0).edges(), dtype=np.float64)
    y_edges = np.asarray(h.axis(1).edges(), dtype=np.float64)
    tot_all = float(np.sum(vflow))

    grid = vflow[1:-1, 1:-1].copy()
    grid[:, 0] += vflow[1:-1, 0]
    grid[:, -1] += vflow[1:-1, -1]
    return grid, x_edges, y_edges, tot_all


def _profile_th2_y_given_x(
    grid: np.ndarray,
    x_edges: np.ndarray,
    y_edges: np.ndarray,
    *,
    rebin_x: int = 1,
    min_weight: float = 1e-3,
) -> pd.DataFrame:
    """Compute strictly weighted conditional mean & [p16, p50, p84] of y given x."""
    nx, ny = grid.shape
    y_centers = 0.5 * (y_edges[:-1] + y_edges[1:])
    rows: list[dict[str, Any]] = []

    for i0 in range(0, nx, rebin_x):
        i1 = min(i0 + rebin_x, nx)
        x_lo = float(x_edges[i0])
        x_hi = float(x_edges[i1])
        x_c = float(np.sqrt(x_lo * x_hi)) if (x_lo > 0 and x_hi > 0) else 0.5 * (x_lo + x_hi)
        wy = np.sum(grid[i0:i1, :], axis=0)
        wtot = float(np.sum(wy))
        if wtot > min_weight:
            wmean = float(np.sum(wy * y_centers) / wtot)
            p16, p50, p84 = weighted_quantiles_1d(y_edges, wy, (0.16, 0.50, 0.84))
        else:
            wmean, p16, p50, p84 = np.nan, np.nan, np.nan, np.nan
        rows.append({
            "x_lo": x_lo,
            "x_hi": x_hi,
            "x_center": x_c,
            "weight_sum": wtot,
            "wmean_y": wmean,
            "p16_y": p16,
            "p50_y": p50,
            "p84_y": p84,
        })
    return pd.DataFrame(rows)


def build_d3(
    merged_dir: Path = MERGED_DIR,
    figures_dir: Path = FIGURES_DIR,
    tables_dir: Path = TABLES_DIR,
) -> dict[str, Any]:
    setup_pub_style()
    hist_path = merged_dir / "microphysics_hists_40k.root"
    if not hist_path.exists():
        raise FileNotFoundError(f"Missing merged D3 histogram file: {hist_path}")

    events_df = load_birks_events(merged_dir)

    with uproot.open(hist_path) as rf:
        # Determine whether ALL/ directory exists; otherwise sum across the 4 flavours
        has_all_dir = open_uproot_hist(rf, "ALL", "h1_ekin_edep_e_prim_e") is not None

        def load_sum_th2(prefix: str, chan: str, cat: str = "ALL") -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
            hname = f"{prefix}_{chan}"
            if cat != "ALL" or has_all_dir:
                return _read_th2(rf, cat, hname)
            g_sum = None
            xe, ye = None, None
            t_sum = 0.0
            for c in FLAVOURS:
                g, xe, ye, t = _read_th2(rf, c, hname)
                g_sum = g if g_sum is None else (g_sum + g)
                t_sum += t
            assert g_sum is not None and xe is not None and ye is not None
            return g_sum, xe, ye, t_sum

        def load_sum_th1(prefix: str, chan: str, cat: str = "ALL") -> tuple[np.ndarray, np.ndarray, float, float]:
            hname = f"{prefix}_{chan}"
            if cat != "ALL" or has_all_dir:
                return _read_th1(rf, cat, hname)
            v_sum = None
            ed = None
            uf_sum, of_sum = 0.0, 0.0
            for c in FLAVOURS:
                v, ed, uf, of = _read_th1(rf, c, hname)
                v_sum = v if v_sum is None else (v_sum + v)
                uf_sum += uf
                of_sum += of
            assert v_sum is not None and ed is not None
            return v_sum, ed, uf_sum, of_sum

        # -------------------------------------------------------------------
        # 1. Per-channel summary table (inclusive over ALL 40k events)
        # -------------------------------------------------------------------
        chan_rows: list[dict[str, Any]] = []
        tot_dedx_edep_grid = None
        dedx_xe, dedx_ye = None, None

        for cid in range(len(HIST_CHAN_NAMES)):
            cname = HIST_CHAN_NAMES[cid]
            e_vals, e_edges, e_uf, e_of = load_sum_th1("h1_ekin_edep", cname, "ALL")
            de_vals, _, de_uf, de_of = load_sum_th1("h1_ekin_de", cname, "ALL")

            sum_e = float(e_uf + np.sum(e_vals) + e_of)
            sum_de = float(de_uf + np.sum(de_vals) + de_of)
            sum_v = sum_e - sum_de
            mean_q = (sum_v / sum_e) if sum_e > 0 else np.nan

            # Exact log-CDF interpolated cumulative fractions below 0.5 MeV and 1.0 MeV (incl. flow bins!)
            f_de_500 = log_cdf_fraction_at(e_edges, de_vals, de_uf, de_of, 0.5)
            f_de_1000 = log_cdf_fraction_at(e_edges, de_vals, de_uf, de_of, 1.0)
            f_e_500 = log_cdf_fraction_at(e_edges, e_vals, e_uf, e_of, 0.5)

            g_dedx, dedx_xe, dedx_ye, _ = load_sum_th2("h2_q_dedx_edep", cname, "ALL")
            tot_dedx_edep_grid = g_dedx if tot_dedx_edep_grid is None else (tot_dedx_edep_grid + g_dedx)

            chan_rows.append({
                "hist_chan": cname,
                "sum_edep_mev": sum_e,
                "sum_vis_mev": sum_v,
                "sum_de_mev": sum_de,
                "edep_weighted_mean_q": mean_q,
                "frac_de_lt_500keV_pct": 100.0 * f_de_500 if np.isfinite(f_de_500) else np.nan,
                "frac_de_lt_1MeV_pct": 100.0 * f_de_1000 if np.isfinite(f_de_1000) else np.nan,
                "frac_edep_lt_500keV_pct": 100.0 * f_e_500 if np.isfinite(f_e_500) else np.nan,
                "edep_underflow_mev": e_uf,
                "edep_overflow_mev": e_of,
                "de_underflow_mev": de_uf,
                "de_overflow_mev": de_of,
            })
        chan_df = pd.DataFrame(chan_rows)

        # -------------------------------------------------------------------
        # 2. Build 2x2 Publication Figure
        # -------------------------------------------------------------------
        fig, axes = plt.subplots(2, 2, figsize=(14.8, 11.2))
        fig.subplots_adjust(hspace=0.34, wspace=0.28, top=0.92, bottom=0.07, left=0.07, right=0.96)

        # ===== Panel (a): 2D E_dep-weighted q_s vs S_eff + Analytic Birks Curve =====
        ax = axes[0, 0]
        assert tot_dedx_edep_grid is not None and dedx_xe is not None and dedx_ye is not None
        pos = tot_dedx_edep_grid[tot_dedx_edep_grid > 0]
        vmin = max(float(np.quantile(pos, 0.05)), 1e-2) if len(pos) else 1e-2
        vmax = float(np.max(pos)) if len(pos) else 1.0
        if vmax <= vmin:
            vmax = vmin * 10.0

        mesh = ax.pcolormesh(
            dedx_xe, dedx_ye, np.ma.masked_less_equal(tot_dedx_edep_grid.T, 0.0),
            norm=LogNorm(vmin=vmin, vmax=vmax),
            cmap="viridis", shading="flat", rasterized=True, zorder=1,
        )
        cbar = fig.colorbar(mesh, ax=ax, pad=0.015, fraction=0.044)
        cbar.set_label(r"$E_{\mathrm{dep}}$-weighted density [MeV/bin]", fontsize=8.5)
        cbar.ax.tick_params(labelsize=8.0)

        # Analytic Birks curve q(S) = 1 / (1 + k_B * S)
        s_grid = np.logspace(-2, 3, 400)
        q_birks = 1.0 / (1.0 + KB_PVT_MM_PER_MEV * s_grid)
        ax.plot(
            s_grid, q_birks, color="#FFFFFF", lw=3.0, ls="-", zorder=4,
        )
        ax.plot(
            s_grid, q_birks, color="#CC3311", lw=1.8, ls="--", zorder=5,
            label=rf"Analytic Birks $1/(1+k_B S)$, $k_B={KB_PVT_MM_PER_MEV}$ mm/MeV",
        )

        # Overlay E_dep-weighted conditional mean markers for key species
        for cname, mk, col_o in [
            ("e_prim_e", "o", "#33BBEE"),
            ("mu_prim", "s", "#DDCC77"),
            ("proton", "^", "#EE7733"),
            ("light_ion", "D", "#EE3377"),
        ]:
            g_c, xe_c, ye_c, _ = load_sum_th2("h2_q_dedx_edep", cname, "ALL")
            prof_c = _profile_th2_y_given_x(g_c, xe_c, ye_c, rebin_x=4, min_weight=10.0)
            ok = prof_c["wmean_y"].notna()
            if ok.any():
                ax.plot(
                    prof_c.loc[ok, "x_center"], prof_c.loc[ok, "wmean_y"],
                    marker=mk, linestyle="none", markersize=4.4,
                    color=col_o, markeredgecolor="#111111", markeredgewidth=0.5,
                    label=rf"$\langle q_s\rangle_E$: {HCHAN_LABELS[cname]}", zorder=6,
                )

        ax.text(
            180.0, 0.265, r"$\gamma$ local PE (CSDA, $q\approx 0.23$)",
            ha="center", va="bottom", fontsize=7.2, color="#333333",
            bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor="#BBBBBB", alpha=0.90),
            zorder=7,
        )

        ax.set_xscale("log")
        ax.set_xlim(1e-2, 1e3)
        ax.set_ylim(0.0, 1.02)
        ax.set_xlabel(r"Effective stopping power $S_{\mathrm{eff}} = (E_{\mathrm{dep}} - E_{\mathrm{NIEL}})/\Delta s$ [MeV/mm]")
        ax.set_ylabel(r"Step Birks factor $q_s = E_{\mathrm{Birks},s} / E_{\mathrm{dep},s}$")
        ax.set_title(r"(a) $E_{\mathrm{dep}}$-Weighted Step $q_s$ vs $S_{\mathrm{eff}}$ & Analytic Birks Law")
        ax.legend(loc="lower left", fontsize=7.4, framealpha=0.93)

        # ===== Panel (b): Cumulative Delta E(< E_kin,pre) / Delta E_tot =====
        ax = axes[0, 1]
        cum_specs = [
            ("CC_nue", "e_prim_e", "-", r"$e^\pm$ (primary $e$ EM, $\nu_e$ CC)"),
            ("NC_nu", "e_had_pi0", "--", r"$e^\pm$ (had. $\pi^0/\eta$ EM, $\nu$ NC)"),
            ("CC_numu", "e_prim_mu", "-.", r"$e^\pm$ (primary $\mu$ EM, $\nu_\mu$ CC)"),
            ("CC_numu", "mu_prim", "-", r"$\mu^\pm$ (primary direct, $\nu_\mu$ CC)"),
            ("NC_nu", "proton", "-", r"$p$ (recoil/spall., $\nu$ NC)"),
            ("NC_nu", "light_ion", ":", r"$d,t,{}^3\mathrm{He},\alpha$ ($\nu$ NC)"),
        ]
        cum_table_rows: list[dict[str, Any]] = []

        ax.axvspan(1e-3, 0.5, color="#33BBEE", alpha=0.11, zorder=0)
        ax.axvline(0.5, color="#333333", ls="--", lw=1.2, zorder=2)
        ax.axvline(1.0, color="#777777", ls=":", lw=1.0, zorder=2)
        ax.text(
            0.38, 0.96, "Stopping-$e^\\pm$\n$<500$ keV",
            transform=ax.get_xaxis_transform(), ha="right", va="top",
            fontsize=7.8, color="#114466", fontweight="bold",
        )

        for cat, cname, ls, lbl in cum_specs:
            de_v, edges_k, de_uf, de_of = load_sum_th1("h1_ekin_de", cname, cat)
            e_v, _, e_uf, e_of = load_sum_th1("h1_ekin_edep", cname, cat)
            tot_de = float(de_uf + np.sum(de_v) + de_of)
            tot_e = float(e_uf + np.sum(e_v) + e_of)
            if tot_de <= 0.0:
                continue
            # Cumulative evaluated at upper bin edges (strictly includes underflow bin 0!)
            cum_de = (de_uf + np.cumsum(de_v)) / tot_de
            cum_e = (e_uf + np.cumsum(e_v)) / max(tot_e, 1e-12)
            x_upper = edges_k[1:]

            # Exact shared log-CDF interpolation matching d3_channel_summary.csv identically
            f500 = log_cdf_fraction_at(edges_k, de_v, de_uf, de_of, 0.5)
            f1000 = log_cdf_fraction_at(edges_k, de_v, de_uf, de_of, 1.0)
            ax.plot(
                x_upper, 100.0 * cum_de, linestyle=ls, lw=2.0,
                color=HCHAN_COLORS[cname],
                label=f"{lbl} (<0.5 MeV: {100.0 * f500:.1f}%)",
                zorder=4,
            )
            for bx, cde, ce in zip(x_upper, cum_de, cum_e):
                cum_table_rows.append({
                    "truth_category": cat,
                    "hist_chan": cname,
                    "ekin_upper_mev": float(bx),
                    "cum_frac_de": float(cde),
                    "cum_frac_edep": float(ce),
                    "frac_de_lt_500keV": f500,
                    "frac_de_lt_1MeV": f1000,
                })

        ax.set_xscale("log")
        ax.set_xlim(1e-3, 1e6)
        ax.set_ylim(0.0, 104.0)
        ax.set_xlabel(r"Pre-step kinetic energy $E_{\mathrm{kin,pre}}$ [MeV]")
        ax.set_ylabel(r"Cumulative quenching loss $\Delta E(< E_{\mathrm{kin,pre}}) / \Delta E_{\mathrm{tot}}$ [%]")
        ax.set_title(r"(b) Cumulative $\Delta E$ vs $E_{\mathrm{kin,pre}}$: Stopping-$e^\pm$ Bragg Tail")
        ax.legend(loc="lower right", fontsize=7.3, framealpha=0.94)

        # ===== Panel (c): Track-Level q_t vs Birth Kinetic Energy T_{0,t} =====
        ax = axes[1, 0]
        trk_specs = [
            ("CC_nue", "e_prim_e", "-", "o", r"$e^\pm$ (primary $e$ EM)"),
            ("NC_nu", "e_had_pi0", "--", None, r"$e^\pm$ ($\pi^0/\eta$ EM)"),
            ("CC_numu", "mu_prim", "-", "s", r"$\mu^\pm$ (primary CC)"),
            ("ALL", "mu_sec", "-.", None, r"$\mu^\pm$ (secondary $\pi/K$)"),
            ("NC_nu", "pi_K", "-", None, r"$\pi^\pm, K^\pm$"),
            ("NC_nu", "proton", "-", "^", r"$p$"),
            ("NC_nu", "light_ion", ":", "D", r"$d,t,{}^3\mathrm{He},\alpha$"),
        ]
        trk_rows: list[pd.DataFrame] = []
        for cat, cname, ls, mk, lbl in trk_specs:
            g_t, xe_t, ye_t, _ = load_sum_th2("h2_trkq_T0_edep", cname, cat)
            prof_t = _profile_th2_y_given_x(g_t, xe_t, ye_t, rebin_x=2, min_weight=5.0)
            prof_t["truth_category"] = cat
            prof_t["hist_chan"] = cname
            trk_rows.append(prof_t)

            ok = prof_t["wmean_y"].notna()
            if not ok.any():
                continue
            col = HCHAN_COLORS[cname]
            ax.plot(
                prof_t.loc[ok, "x_center"], prof_t.loc[ok, "wmean_y"],
                linestyle=ls, marker=mk, markersize=3.8, markevery=3,
                lw=1.9, color=col, label=lbl, zorder=4,
            )
            if cname in ("e_prim_e", "proton", "mu_prim"):
                ax.fill_between(
                    prof_t.loc[ok, "x_center"], prof_t.loc[ok, "p16_y"], prof_t.loc[ok, "p84_y"],
                    color=col, alpha=0.14, linewidth=0.0, zorder=2,
                )

        ax.axvline(0.5, color="#555555", ls="--", lw=1.0, alpha=0.8)
        ax.set_xscale("log")
        ax.set_xlim(1e-2, 1e6)
        ax.set_ylim(0.05, 1.03)
        ax.set_xlabel(r"Track birth kinetic energy $T_{0,t}$ [MeV]")
        ax.set_ylabel(r"$E_{\mathrm{dep}}$-weighted track quenching $\langle q_t \rangle_E$ (band: p16–p84)")
        ax.set_title(r"(c) Track-Level Quenching $q_t = (\sum V_s)/(\sum E_s)$ vs Birth Energy $T_{0,t}$")
        ax.legend(loc="lower right", fontsize=7.5, ncol=2, framealpha=0.94)

        # ===== Panel (d): Step-Length Delta s Dependence + Neutral & NIEL Audit =====
        ax = axes[1, 1]
        ds_specs = [
            ("CC_nue", "e_prim_e", "-", r"$e^\pm$ (primary $e$)"),
            ("CC_numu", "mu_prim", "-", r"$\mu^\pm$ (primary CC)"),
            ("NC_nu", "proton", "-", r"$p$ ($\nu$ NC)"),
            ("NC_nu", "light_ion", "--", r"$d,t,{}^3\mathrm{He},\alpha$"),
            ("ALL", "gamma", ":", r"$\gamma$ (local PE)"),
        ]
        for cat, cname, ls, lbl in ds_specs:
            g_s, xe_s, ye_s, _ = load_sum_th2("h2_q_steplen_edep", cname, cat)
            prof_s = _profile_th2_y_given_x(g_s, xe_s, ye_s, rebin_x=2, min_weight=5.0)
            ok = prof_s["wmean_y"].notna()
            if not ok.any():
                continue
            col = HCHAN_COLORS[cname]
            ax.plot(
                prof_s.loc[ok, "x_center"], prof_s.loc[ok, "wmean_y"],
                linestyle=ls, lw=2.0, color=col, label=lbl, zorder=4,
            )
            if cname in ("mu_prim", "proton"):
                ax.fill_between(
                    prof_s.loc[ok, "x_center"], prof_s.loc[ok, "p16_y"], prof_s.loc[ok, "p84_y"],
                    color=col, alpha=0.14, linewidth=0.0, zorder=2,
                )

        # Mark 0.2 mm D5 step-limit & 5 mm PVT bar thickness
        ax.axvline(0.2, color="#444444", ls="--", lw=1.1, zorder=2)
        ax.text(
            0.22, 0.76, r"$\Delta s_{\max}=0.2$ mm",
            fontsize=7.5, color="#333333", rotation=90, va="center", ha="left",
            bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="none", alpha=0.92),
            zorder=6,
        )
        ax.axvline(5.0, color="#666666", ls=":", lw=1.1, zorder=2)
        ax.text(5.4, 0.50, "5 mm bar", fontsize=7.5, color="#555555", rotation=90, va="center")

        # Neutral & NIEL Audit table across all 4 flavours from birks_events_40k.parquet
        audit_rows: list[dict[str, Any]] = []
        audit_lines = ["Neutral & NIEL Audit (% of $E_{\\mathrm{all}}$):"]
        for cat in FLAVOURS:
            sub = events_df[events_df["truth_category"] == cat]
            e_all = float(sub["edep_all_mev"].sum())
            e_gam = float(sub["edep_gamma_mev"].sum())
            v_gam = float(sub["vis_gamma_mev"].sum())
            e_niel = float(sub["edep_niel_mev"].sum())
            e_n = float(sub["edep_neutral_n_mev"].sum())
            e_oth = float(sub["edep_neutral_other_mev"].sum())
            q_gam = (v_gam / e_gam) if e_gam > 0 else np.nan
            p_gam = 100.0 * e_gam / max(e_all, 1e-12)
            p_niel = 100.0 * e_niel / max(e_all, 1e-12)
            p_n = 100.0 * e_n / max(e_all, 1e-12)
            p_oth = 100.0 * e_oth / max(e_all, 1e-12)
            audit_rows.append({
                "truth_category": cat,
                "sum_edep_all_mev": e_all,
                "sum_edep_gamma_mev": e_gam,
                "sum_vis_gamma_mev": v_gam,
                "gamma_mean_q": q_gam,
                "pct_edep_gamma": p_gam,
                "sum_edep_niel_mev": e_niel,
                "pct_edep_niel": p_niel,
                "sum_excluded_n_mev": e_n,
                "pct_excluded_n_of_all": p_n,
                "sum_excluded_other_mev": e_oth,
                "pct_excluded_other_of_all": p_oth,
                "n_vis_overshoot_total": int(sub["n_vis_overshoot"].sum()),
            })
            niel_str = (
                f"{p_niel:.3f}%" if p_niel >= 0.001
                else ("<0.001%" if p_niel > 0.0 else "0.000%")
            )
            audit_lines.append(
                f"  {FLAVOUR_LABELS[cat]}: γ={p_gam:.3f}% (q={q_gam:.2f}), NIEL={niel_str}, excl. n={p_n:.2f}%"
            )

        ax.text(
            0.02, 0.03, "\n".join(audit_lines), transform=ax.transAxes,
            ha="left", va="bottom", fontsize=7.0,
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#F9F9F9", edgecolor="#BBBBBB", alpha=0.93),
            zorder=6,
        )

        ax.set_xscale("log")
        ax.set_xlim(1e-4, 20.0)
        ax.set_ylim(0.0, 1.04)
        ax.set_xlabel(r"Geant4 step length $\Delta s$ [mm]")
        ax.set_ylabel(r"$E_{\mathrm{dep}}$-weighted $\langle q_s \rangle_E$ (band: p16–p84)")
        ax.set_title(r"(d) Step-Length $\Delta s$ Dependence & Neutral / NIEL Audit")
        ax.legend(loc="lower right", fontsize=7.5, framealpha=0.94)

        fig.suptitle(
            r"D3 — Step- & Track-Level Birks Microphysics (Strictly $E_{\mathrm{dep}}$- & $\Delta E$-Weighted, $N=40{,}000$)",
            fontsize=12.6, fontweight="bold", y=0.975,
        )

    fig_paths = save_figure(fig, "figD3_step_microphysics", figures_dir=figures_dir)
    cum_df = pd.DataFrame(cum_table_rows)
    trk_df = pd.concat(trk_rows, ignore_index=True) if trk_rows else pd.DataFrame()
    audit_df = pd.DataFrame(audit_rows)

    p1 = save_table(chan_df, "d3_channel_summary.csv", tables_dir=tables_dir)
    p2 = save_table(cum_df, "d3_cumulative_ekin.csv", tables_dir=tables_dir)
    p3 = save_table(trk_df, "d3_track_qt_summary.csv", tables_dir=tables_dir)
    p4 = save_table(audit_df, "d3_neutral_niel_audit.csv", tables_dir=tables_dir)

    payload = {
        "figure": fig_paths,
        "tables": {
            "channel_summary": p1,
            "cumulative_ekin": p2,
            "track_qt_summary": p3,
            "neutral_niel_audit": p4,
        },
        "channel_highlights": chan_df.set_index("hist_chan")[
            ["edep_weighted_mean_q", "frac_de_lt_500keV_pct", "frac_de_lt_1MeV_pct"]
        ].to_dict(orient="index"),
        "neutral_niel_audit": audit_rows,
    }
    p5 = save_json(payload, "d3_summary.json", tables_dir=tables_dir)
    print(f"[D3] Saved {fig_paths['png']} & {fig_paths['pdf']} + tables ({p1}, {p2}, {p3}, {p4}, {p5})")
    return payload


def main() -> None:
    ap = argparse.ArgumentParser(description="Generate D3 Step & Track Microphysics figure & tables.")
    ap.add_argument("--merged-dir", type=Path, default=MERGED_DIR)
    ap.add_argument("--figures-dir", type=Path, default=FIGURES_DIR)
    ap.add_argument("--tables-dir", type=Path, default=TABLES_DIR)
    args = ap.parse_args()
    build_d3(args.merged_dir, args.figures_dir, args.tables_dir)


if __name__ == "__main__":
    main()

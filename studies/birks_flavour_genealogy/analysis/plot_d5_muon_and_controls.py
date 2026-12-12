#!/usr/bin/env python3
"""Unit 6 — D5: Primary Muon Energy-Loss Anatomy, Secondary Muons & Systematic/Optical Controls.

Produces:
  - figures/figD5_muon_anatomy_and_controls.{png,pdf}
  - reports/tables/d5_muon_proc_vs_Emu.csv
  - reports/tables/d5_prim_vs_sec_muon.csv
  - reports/tables/d5_pilot_cut_step.csv
  - reports/tables/d5_optical_sat_controls.csv
  - reports/tables/d5_summary.json

Physics verified:
  - H-A4: Primary muon first_lepton_proc breakdown vs E_mu^true demonstrating
    radiative muPairProd + muBrems takeover above E_{mu,c}(W) ~ 160 GeV.
  - H-A5: Primary CC muon vs secondary hadronic-decay muons (pi/K -> mu)
    exposing low-energy stopping surface-muon Bragg quenching.
  - H-B1: D5 paired cut/step systematic pilot (R_cut in {0.7, 0.05} mm,
    MaxStep in {inf, 0.2} mm) proving (ii-EM) invariance vs (i) Direct shift
    and opposite-sign mu vs proton R_cut response.
  - H-B3: Pure visEdep/edep vs linear attenuated PE vs 14,400-cell SiPM-saturated
    nPE, preventing downstream saturation confounding.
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
    E_MUC_W_GEV,
    FIGURES_DIR,
    FLAVOUR_LABELS,
    FLAVOURS,
    MERGED_DIR,
    SCOPE_COLORS,
    TABLES_DIR,
    add_event_derived_columns,
    get_col,
    load_birks_events,
    log_cdf_fraction_at,
    open_uproot_hist,
    save_figure,
    save_json,
    save_table,
    setup_pub_style,
)

EMU_BINS = np.array([10.0, 30.0, 70.0, 160.0, 350.0, 700.0, 1400.0, 5500.0])

MU_PROC_SPECS: list[tuple[str, str, str]] = [
    ("DIRECT", "#009988", "DIRECT ($\\mu$ track)"),
    ("muIoni_W", "#33BBEE", "muIoni (W-born $\\delta$)"),
    ("muIoni_PVT", "#0077BB", "muIoni (PVT/other $\\delta$)"),
    ("muPairProd", "#EE7733", "muPairProd ($e^+e^-$)"),
    ("muBrems", "#CC3311", "muBrems ($\\gamma$ shower)"),
    ("muonNuclear", "#882255", "muonNuclear (had.)"),
    ("Decay_Other", "#BBBBBB", "Decay / other"),
]


def _compute_muon_proc_breakdown(sub_mu: pd.DataFrame) -> pd.DataFrame:
    """Compute exact disjoint first_lepton_proc shares of CC_numu lep_all_edep vs E_mu^true."""
    e_mu = sub_mu["lep_true_E_gev"].to_numpy(dtype=np.float64)
    rows: list[dict[str, Any]] = []

    for i in range(len(EMU_BINS) - 1):
        lo, hi = float(EMU_BINS[i]), float(EMU_BINS[i + 1])
        m = np.isfinite(e_mu) & (e_mu >= lo) & (e_mu <= hi if i == len(EMU_BINS) - 2 else e_mu < hi)
        g = sub_mu[m]
        n = int(len(g))
        comps_e = {
            "DIRECT": float(g["lep_dir_edep_mev"].sum()),
            "muIoni_W": float(g["lep_proc_ioni_w_edep_mev"].sum()),
            "muIoni_PVT": float(g["lep_proc_ioni_pvt_edep_mev"].sum() + g["lep_proc_ioni_other_edep_mev"].sum()),
            "muPairProd": float(g["lep_proc_pair_edep_mev"].sum()),
            "muBrems": float(g["lep_proc_brem_edep_mev"].sum()),
            "muonNuclear": float(g["lep_proc_nuc_edep_mev"].sum()),
            "Decay_Other": float(
                g["lep_proc_decay_edep_mev"].sum()
                + g["lep_proc_other_edep_mev"].sum()
                + g["lep_proc_annihil_edep_mev"].sum()
            ),
        }
        comps_v = {
            "DIRECT": float(g["lep_dir_vis_mev"].sum()),
            "muIoni_W": float(g["lep_proc_ioni_w_vis_mev"].sum()),
            "muIoni_PVT": float(g["lep_proc_ioni_pvt_vis_mev"].sum() + g["lep_proc_ioni_other_vis_mev"].sum()),
            "muPairProd": float(g["lep_proc_pair_vis_mev"].sum()),
            "muBrems": float(g["lep_proc_brem_vis_mev"].sum()),
            "muonNuclear": float(g["lep_proc_nuc_vis_mev"].sum()),
            "Decay_Other": float(
                g["lep_proc_decay_vis_mev"].sum()
                + g["lep_proc_other_vis_mev"].sum()
                + g["lep_proc_annihil_vis_mev"].sum()
            ),
        }
        tot_e = sum(comps_e.values())
        tot_v = sum(comps_v.values())
        row: dict[str, Any] = {
            "Emu_lo_gev": lo,
            "Emu_hi_gev": hi,
            "Emu_center_gev": float(np.sqrt(lo * hi)),
            "bin_label": f"{int(lo)}–{int(hi)}" if hi < 3000 else f">{int(lo)}",
            "n_events": n,
            "mean_lep_all_edep_mev": (tot_e / n) if n > 0 else np.nan,
            "sum_R_lep_all": (tot_v / tot_e) if tot_e > 0 else np.nan,
            "sum_R_lep_em": (
                float(g["lep_em_vis_mev"].sum() / g["lep_em_edep_mev"].sum())
                if float(g["lep_em_edep_mev"].sum()) > 0 else np.nan
            ),
            "pct_radiative_pair_plus_brem": (
                100.0 * (comps_e["muPairProd"] + comps_e["muBrems"]) / tot_e if tot_e > 0 else 0.0
            ),
        }
        for key, _, _ in MU_PROC_SPECS:
            row[f"pct_{key}"] = 100.0 * comps_e[key] / tot_e if tot_e > 0 else 0.0
            row[f"mean_q_{key}"] = (comps_v[key] / comps_e[key]) if comps_e[key] > 0 else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def _compute_pilot_shifts(merged_dir: Path) -> pd.DataFrame:
    """Compute paired R_sys - R_nom shifts across D5 cut/step systematic pilot."""
    p = merged_dir / "pilot_d5_events.parquet"
    if not p.exists():
        return pd.DataFrame()
    pdf = add_event_derived_columns(pd.read_parquet(p))
    cfg_col = get_col(pdf, "config_id", "config", "run_tag", default="").astype(str)
    pdf = pdf.copy()
    pdf["_cfg"] = cfg_col

    key_col = "slice_entry" if "slice_entry" in pdf.columns else "evt_id"
    nom = pdf[pdf["_cfg"] == "nominal"].copy()
    if nom.empty:
        return pd.DataFrame()

    # Paired observables proving (ii-EM) invariance vs (i) shift and opposite-sign mu/p shift
    obs_specs = [
        ("Prim. e± (ii-EM)", "CC_nue", "lep_em_vis_mev", "lep_em_edep_mev", 0.1),
        ("Prim. μ± (ii-EM)", "CC_numu", "lep_em_vis_mev", "lep_em_edep_mev", 0.1),
        ("Prim. μ± (ii-a)", "CC_numu", "lep_ioni_vis_mev", "lep_ioni_edep_mev", 0.1),
        ("Prim. μ± (i Direct)", "CC_numu", "lep_dir_vis_mev", "lep_dir_edep_mev", 0.1),
        ("Protons (spdg_p)", "HAD_POOL", "spdg_p_vis_mev", "spdg_p_edep_mev", 0.5),
        ("Event νe CC", "CC_nue", "vis_all_mev", "edep_all_mev", 10.0),
        ("Event νμ CC", "CC_numu", "vis_all_mev", "edep_all_mev", 10.0),
        ("Event ν NC", "NC_nu", "vis_all_mev", "edep_all_mev", 10.0),
    ]

    sys_cfgs = [c for c in ("D5_cut005", "D5_cut005_step02") if c in set(pdf["_cfg"])]
    rows: list[dict[str, Any]] = []

    for sys_cfg in sys_cfgs:
        sub_sys = pdf[pdf["_cfg"] == sys_cfg].copy()
        merged = nom.merge(
            sub_sys,
            on=["truth_category", key_col],
            suffixes=("_nom", "_sys"),
            how="inner",
        )
        if merged.empty:
            continue

        for label, cat_sel, vc, ec, min_e in obs_specs:
            if cat_sel == "HAD_POOL":
                m = merged["truth_category"].isin(["NC_nu", "CC_numu"])
            else:
                m = merged["truth_category"] == cat_sel
            g = merged[m]
            e_n = g[f"{ec}_nom"].to_numpy(dtype=np.float64)
            v_n = g[f"{vc}_nom"].to_numpy(dtype=np.float64)
            e_s = g[f"{ec}_sys"].to_numpy(dtype=np.float64)
            v_s = g[f"{vc}_sys"].to_numpy(dtype=np.float64)

            act = (e_n > min_e) & (e_s > min_e)
            n_pair = int(np.sum(act))
            fin = np.isfinite(e_n) & np.isfinite(v_n) & np.isfinite(e_s) & np.isfinite(v_s)
            en_f, vn_f, es_f, vs_f = e_n[fin], v_n[fin], e_s[fin], v_s[fin]
            sum_en = float(np.sum(en_f))
            sum_es = float(np.sum(es_f))
            sum_r_nom = float(np.sum(vn_f) / sum_en) if sum_en > 0.0 else np.nan
            sum_r_sys = float(np.sum(vs_f) / sum_es) if sum_es > 0.0 else np.nan
            d_sum_pp = 100.0 * (sum_r_sys - sum_r_nom)

            # Exact paired delta-method SE for ratio-of-sums difference delta_sum_R_pp
            n_fin = len(en_f)
            if n_fin >= 2 and sum_en > 0.0 and sum_es > 0.0:
                psi_nom = (vn_f - sum_r_nom * en_f) / (sum_en / n_fin)
                psi_sys = (vs_f - sum_r_sys * es_f) / (sum_es / n_fin)
                d_sum_se_pp = float(100.0 * np.std(psi_sys - psi_nom, ddof=1) / np.sqrt(n_fin))
            else:
                d_sum_se_pp = np.nan

            if n_pair >= 5:
                r_n = v_n[act] / e_n[act]
                r_s = v_s[act] / e_s[act]
                dr_pp = 100.0 * (r_s - r_n)
                mean_dr_pp = float(np.mean(dr_pp))
                sem_dr_pp = float(np.std(dr_pp, ddof=1) / np.sqrt(n_pair))
                med_dr_pp = float(np.median(dr_pp))
                med_r_nom = float(np.median(r_n))
                med_r_sys = float(np.median(r_s))
            else:
                mean_dr_pp = sem_dr_pp = med_dr_pp = med_r_nom = med_r_sys = np.nan

            rows.append({
                "sys_config": sys_cfg,
                "observable": label,
                "n_paired_total": n_fin,
                "n_paired_active": n_pair,
                "sum_R_nom": sum_r_nom,
                "sum_R_sys": sum_r_sys,
                "delta_sum_R_pp": d_sum_pp,
                "delta_sum_R_se_pp": d_sum_se_pp,
                "med_R_nom": med_r_nom,
                "med_R_sys": med_r_sys,
                "paired_mean_dR_pp": mean_dr_pp,
                "paired_sem_dR_pp": sem_dr_pp,
                "paired_med_dR_pp": med_dr_pp,
            })
    return pd.DataFrame(rows)


def _optional_mu_hist_low_ekin_fractions(merged_dir: Path) -> dict[str, float]:
    """Optionally extract <10 MeV Delta E fraction for mu_prim vs mu_sec from BirksHists."""
    hist_path = merged_dir / "microphysics_hists_40k.root"
    if not hist_path.exists():
        return {}
    try:
        import uproot
    except Exception:
        return {}
    out: dict[str, float] = {}
    with uproot.open(hist_path) as rf:
        for ch, cat in [("mu_prim", "CC_numu"), ("mu_sec", "ALL")]:
            h = open_uproot_hist(rf, cat, f"h1_ekin_de_{ch}")
            if h is None and cat == "ALL":
                h = open_uproot_hist(rf, "NC_nu", f"h1_ekin_de_{ch}")
            if h is None:
                continue
            vflow = np.asarray(h.values(flow=True), dtype=np.float64)
            edges = np.asarray(h.axis(0).edges(), dtype=np.float64)
            frac10 = log_cdf_fraction_at(edges, vflow[1:-1], float(vflow[0]), float(vflow[-1]), 10.0)
            if np.isfinite(frac10):
                out[ch] = 100.0 * frac10
    return out


def build_d5(
    merged_dir: Path = MERGED_DIR,
    figures_dir: Path = FIGURES_DIR,
    tables_dir: Path = TABLES_DIR,
) -> dict[str, Any]:
    setup_pub_style()
    df = load_birks_events(merged_dir)
    sub_mu = df[(df["truth_category"] == "CC_numu") & (df["lep_track_id"] > 0)].copy()

    proc_df = _compute_muon_proc_breakdown(sub_mu)
    pilot_df = _compute_pilot_shifts(merged_dir)
    mu_hist_low10 = _optional_mu_hist_low_ekin_fractions(merged_dir)

    fig, axes = plt.subplots(2, 2, figsize=(15.2, 12.4))
    fig.subplots_adjust(hspace=0.46, wspace=0.30, top=0.865, bottom=0.075, left=0.065, right=0.935)

    # ===== Panel (a): Primary Muon Process Breakdown vs E_mu^true =====
    ax = axes[0, 0]
    xb = np.arange(len(proc_df))
    bottom = np.zeros(len(proc_df), dtype=np.float64)
    for key, col, lbl in MU_PROC_SPECS:
        vals = proc_df[f"pct_{key}"].to_numpy(dtype=np.float64)
        ax.bar(
            xb, vals, width=0.72, bottom=bottom, color=col,
            edgecolor="#222222", linewidth=0.5, label=lbl, zorder=3,
        )
        bottom += vals

    # Vertical line at E_{mu,c}(W) = 160 GeV (exact boundary between bin 2 [70-160] and bin 3 [160-350])
    crit_idx = float(np.searchsorted(EMU_BINS, E_MUC_W_GEV)) - 0.5
    ax.axvline(crit_idx, color="#111111", ls="--", lw=1.6, zorder=5)
    ax.text(
        crit_idx + 0.08, 97.5, r"$E_{\mu,c}(W)\approx 160$ GeV",
        ha="left", va="top", fontsize=7.8, fontweight="bold", color="#111111",
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#999999", alpha=0.88),
        zorder=6,
    )

    ax.set_xticks(xb)
    ax.set_xticklabels(proc_df["bin_label"], rotation=22, ha="right", fontsize=8.4)
    ax.set_ylim(0.0, 102.0)
    ax.set_xlabel(r"True primary muon energy $E_\mu^{\mathrm{true}}$ [GeV] ($\nu_\mu$ CC)")
    ax.set_ylabel(r"Share of primary-$\mu$ tree $E_{\mathrm{dep}}$ [%]")
    ax.set_title(r"(a) Primary $\mu^\pm$ Tree Process Breakdown vs $E_\mu^{\mathrm{true}}$", pad=56.0)
    ax.grid(axis="x", visible=False)

    # Right twin log axis showing mean total primary-muon tree E_dep [MeV]
    ax_r = ax.twinx()
    ax_r.plot(
        xb, proc_df["mean_lep_all_edep_mev"], "ko-", lw=1.8, markersize=4.8,
        markerfacecolor="white", markeredgewidth=1.4, label=r"Mean $E_{\mathrm{dep}}^{\mu,\mathrm{all}}$ [MeV]",
        zorder=7,
    )
    ax_r.set_yscale("log")
    ax_r.set_ylabel(r"Mean primary-$\mu$ tree $E_{\mathrm{dep}}$ [MeV]", fontsize=9.2)
    ax_r.grid(False)

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax_r.get_legend_handles_labels()
    ax.legend(
        h1 + h2, l1 + l2,
        loc="lower center", bbox_to_anchor=(0.5, 1.015),
        fontsize=6.9, ncol=3, framealpha=0.94, columnspacing=0.85, handletextpad=0.4,
    )

    # ===== Panel (b): Primary CC Muon vs Secondary Hadronic-Decay Muons =====
    ax = axes[0, 1]
    bins_mu = np.linspace(0.55, 1.00, 46)
    mu_pop_specs = [
        ("prim_mu_dir", sub_mu, "lep_dir_vis_mev", "lep_dir_edep_mev", SCOPE_COLORS["mu_dir"], ":", r"Primary $\mu^\pm$ (i Direct)"),
        ("prim_mu_em", sub_mu, "lep_em_vis_mev", "lep_em_edep_mev", SCOPE_COLORS["mu_em"], "-", r"Primary $\mu^\pm$ (ii-EM)"),
        ("sec_mu_dir", df, "sec_mu_dir_vis_mev", "sec_mu_dir_edep_mev", "#CC3311", "-", r"Secondary $\pi/K\rightarrow\mu$ (direct)"),
        ("sec_mu_tree", df, "sec_mu_tree_vis_mev", "sec_mu_tree_edep_mev", "#EE7733", "--", r"Secondary $\pi/K\rightarrow\mu$ (full tree)"),
    ]
    mu_comp_rows: list[dict[str, Any]] = []
    ymax_b = 0.0
    for key, sdf, vc, ec, col, ls, lbl in mu_pop_specs:
        ev = sdf[ec].to_numpy(dtype=np.float64)
        vv = sdf[vc].to_numpy(dtype=np.float64)
        act = np.isfinite(ev) & np.isfinite(vv) & (ev > 0.1)
        r = vv[act] / ev[act] if np.any(act) else np.array([], dtype=np.float64)
        sum_e = float(np.sum(ev[np.isfinite(ev)]))
        sum_v = float(np.sum(vv[np.isfinite(vv)]))
        sum_r = (sum_v / sum_e) if sum_e > 0 else np.nan
        med_r = float(np.median(r)) if len(r) else np.nan
        frac_lt_085 = 100.0 * float(np.mean(r < 0.85)) if len(r) else np.nan
        frac_lt_055 = 100.0 * float(np.mean(r < 0.55)) if len(r) else np.nan

        mu_comp_rows.append({
            "population": key,
            "n_active_gt0p1MeV": int(len(r)),
            "med_R": med_r,
            "p16_R": float(np.quantile(r, 0.16)) if len(r) else np.nan,
            "p84_R": float(np.quantile(r, 0.84)) if len(r) else np.nan,
            "sum_R": sum_r,
            "mean_edep_mev_active": float(np.mean(ev[act])) if np.any(act) else np.nan,
            "frac_R_lt_085_pct": frac_lt_085,
            "frac_R_lt_055_pct": frac_lt_055,
        })
        if len(r) > 0:
            cnt, _ = np.histogram(r, bins=bins_mu)
            dens = cnt / (len(r) * np.diff(bins_mu))
            ymax_b = max(ymax_b, float(np.max(dens)))
            ax.stairs(
                dens, bins_mu, color=col, ls=ls, lw=2.0,
                label=f"{lbl} (med={med_r:.3f}, $\\overline{{R}}$={sum_r:.3f})",
                zorder=4,
            )

    note_lines = ["Stopping-$\mu$ tail ($R < 0.85$):"]
    for row in mu_comp_rows:
        note_lines.append(f"  {row['population']}: {row['frac_R_lt_085_pct']:.1f}% ($N={row['n_active_gt0p1MeV']}$)")
    if mu_hist_low10:
        note_lines.append("Stopping loss share $\\Delta E(<10$ MeV):")
        for k_h, v_h in mu_hist_low10.items():
            note_lines.append(f"  {k_h}: {v_h:.1f}%")
    ax.text(
        0.025, 0.52, "\n".join(note_lines), transform=ax.transAxes,
        ha="left", va="center", fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F8F8F8", edgecolor="#BBBBBB", alpha=0.93),
    )

    ax.set_xlim(0.55, 1.00)
    ax.set_ylim(0.0, max(ymax_b * 1.25, 1.0))
    ax.set_xlabel(r"Muon quenching ratio $R = E_{\mathrm{Birks}} / E_{\mathrm{dep}}$ ($E_{\mathrm{dep}} > 0.1$ MeV)")
    ax.set_ylabel("Probability density (unclipped normalization)")
    ax.set_title(r"(b) Primary CC $\mu^\pm$ vs Secondary Hadronic $\pi/K \rightarrow \mu^\pm$")
    ax.legend(loc="upper left", fontsize=7.1, framealpha=0.94)

    # ===== Panel (c): D5 Systematic Pilot (R_cut & MaxStep) =====
    ax = axes[1, 0]
    if not pilot_df.empty:
        obs_order = list(dict.fromkeys(pilot_df["observable"].tolist()))
        y_pos = np.arange(len(obs_order), dtype=np.float64)
        cfg_styles = [
            ("D5_cut005", -0.18, "#0077BB", "o", r"$R_{\mathrm{cut}}=0.05$ mm (no step cap)"),
            ("D5_cut005_step02", +0.18, "#CC3311", "s", r"$R_{\mathrm{cut}}=0.05$ mm + $\Delta s_{\max}=0.2$ mm"),
        ]
        # Precompute symmetric axis range across BOTH configs including error-bar caps & text labels
        cfg_arrays: list[tuple[str, float, str, str, str, np.ndarray, np.ndarray]] = []
        max_abs = 0.5
        for cfg_name, dy, col, mk, lbl in cfg_styles:
            sub_p = pilot_df[pilot_df["sys_config"] == cfg_name].set_index("observable")
            if sub_p.empty:
                continue
            vals = np.array([float(sub_p.loc[o, "delta_sum_R_pp"]) if o in sub_p.index else np.nan for o in obs_order])
            errs = np.array([float(sub_p.loc[o, "delta_sum_R_se_pp"]) if o in sub_p.index else 0.0 for o in obs_order])
            errs = np.where(np.isfinite(errs), errs, 0.0)
            ext = np.abs(vals) + errs
            finite_ext = ext[np.isfinite(ext)]
            if len(finite_ext):
                max_abs = max(max_abs, float(np.max(finite_ext)) * 1.42)
            cfg_arrays.append((cfg_name, dy, col, mk, lbl, vals, errs))

        for cfg_name, dy, col, mk, lbl, vals, errs in cfg_arrays:
            ax.barh(
                y_pos + dy, vals, height=0.33, color=col, alpha=0.82,
                edgecolor="#222222", linewidth=0.5, label=lbl, zorder=3,
            )
            ax.errorbar(
                vals, y_pos + dy, xerr=errs, fmt="none", ecolor="#111111",
                elinewidth=1.0, capsize=2.4, zorder=4,
            )
            for yi, v, e in zip(y_pos + dy, vals, errs):
                if np.isfinite(v):
                    sgn = 1.0 if v >= 0.0 else -1.0
                    ha_t = "left" if v >= 0.0 else "right"
                    anchor_x = v + sgn * (e + max_abs * 0.025)
                    ax.text(anchor_x, yi, f"{v:+.2f}", va="center", ha=ha_t, fontsize=7.0, color="#222222")

        ax.axvline(0.0, color="#222222", lw=1.1, zorder=2)
        ax.set_yticks(y_pos)
        ax.set_yticklabels(obs_order, fontsize=8.3)
        ax.invert_yaxis()
        ax.set_xlim(-max_abs, max_abs)
        ax.set_xlabel(r"Paired shift $\Delta \overline{R} = \overline{R}_{\mathrm{sys}} - \overline{R}_{\mathrm{nom}}$ [pp] ($\pm$ delta-method SE)")
        ax.set_title(r"(c) D5 Cut & Step Pilot: Paired $\Delta\overline{R}$ Shifts ($R_{\mathrm{cut}}$ & $\Delta s_{\max}$)")
        ax.legend(loc="lower right", fontsize=7.2, framealpha=0.94)
    else:
        ax.text(
            0.5, 0.5, "pilot_d5_events.parquet not present",
            transform=ax.transAxes, ha="center", va="center", fontsize=10.0, color="#666666",
        )
        ax.set_title(r"(c) D5 Cut & Step Pilot (R_cut & MaxStep)")

    # ===== Panel (d): Pure visEdep/edep vs Linear PE vs 14,400-Cell Saturated nPE =====
    ax = axes[1, 1]
    opt_rows: list[dict[str, Any]] = []
    for cat in FLAVOURS:
        sub = df[df["truth_category"] == cat]
        e_all = float(sub["edep_all_mev"].sum())
        v_all = float(sub["vis_all_mev"].sum())
        e_pr = float(sub["edep_prompt_mev"].sum())
        v_pr = float(sub["vis_prompt_mev"].sum())
        pe_on = float(sub["sum_pe_mean_birks_on"].sum())
        pe_off = float(sub["sum_pe_mean_birks_off"].sum())
        pe_pr_on = float(sub["sum_pe_mean_prompt_birks_on"].sum())
        pe_pr_off = float(sub["sum_pe_mean_prompt_birks_off"].sum())
        pe_raw = float(sub["sum_pe_raw"].sum())
        pe_sat = float(sub["sum_pe_sat"].sum())

        act = sub[sub["edep_all_mev"] > 10.0]
        frac_sat98 = 100.0 * float((sub["n_bars_sat98"] > 0).mean()) if len(sub) else np.nan
        frac_sat90 = 100.0 * float((sub["n_bars_sat90"] > 0).mean()) if len(sub) else np.nan

        opt_rows.append({
            "truth_category": cat,
            "pure_vis_over_edep_all": (v_all / e_all) if e_all > 0 else np.nan,
            "pure_vis_over_edep_prompt": (v_pr / e_pr) if e_pr > 0 else np.nan,
            "med_vis_over_edep_all": float(act["R_evt"].median()) if len(act) else np.nan,
            "lin_pe_on_over_off_all": (pe_on / pe_off) if pe_off > 0 else np.nan,
            "lin_pe_on_over_off_prompt": (pe_pr_on / pe_pr_off) if pe_pr_off > 0 else np.nan,
            "sipm_sat_over_raw": (pe_sat / pe_raw) if pe_raw > 0 else np.nan,
            "sipm_sat_over_lin_off": (pe_sat / pe_off) if pe_off > 0 else np.nan,
            "frac_evts_sat98_pct": frac_sat98,
            "frac_evts_sat90_pct": frac_sat90,
        })
    opt_df = pd.DataFrame(opt_rows)

    xc = np.arange(len(FLAVOURS), dtype=np.float64)
    w = 0.19
    bar_specs = [
        ("pure_vis_over_edep_all", -1.5 * w, "#0077BB", r"Pure Birks $\sum V/\sum E$ (all-time)"),
        ("pure_vis_over_edep_prompt", -0.5 * w, "#33BBEE", r"Pure Birks $\sum V/\sum E$ (prompt $\leq 100$ ns)"),
        ("lin_pe_on_over_off_prompt", +0.5 * w, "#009988", r"Linear PE Birks ON/OFF (prompt)"),
        ("sipm_sat_over_raw", +1.5 * w, "#CC3311", r"14.4k-cell SiPM $\sum \mathrm{PE}_{\mathrm{sat}}/\sum \mathrm{PE}_{\mathrm{raw}}$"),
    ]
    for col_k, dx, col, lbl in bar_specs:
        vals = opt_df[col_k].to_numpy(dtype=np.float64)
        ax.bar(
            xc + dx, vals, width=w, color=col, alpha=0.88,
            edgecolor="#222222", linewidth=0.5, label=lbl, zorder=3,
        )
        for xi, v in zip(xc + dx, vals):
            if np.isfinite(v):
                ax.text(xi, v + 0.012, f"{v:.3f}", ha="center", va="bottom", fontsize=6.7, rotation=90)

    # Annotate exact sat98 event clipping fraction cleanly at y=1.08 below the upper legend
    for ci, row in opt_df.iterrows():
        ax.text(
            xc[ci], 1.08, f"sat98: {row['frac_evts_sat98_pct']:.1f}%",
            ha="center", va="center", fontsize=7.5, fontweight="bold", color="#991111",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="#FFF2F0", edgecolor="#DDAAAA", alpha=0.92),
        )

    ax.axhline(1.0, color="#444444", ls=":", lw=1.0)
    ax.set_xticks(xc)
    ax.set_xticklabels([FLAVOUR_LABELS[c] for c in FLAVOURS], fontsize=9.2)
    ax.set_ylim(0.0, 1.34)
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_ylabel("Integrated light-yield / compression ratio")
    ax.set_title(r"(d) Optical & SiPM Control: Pure Birks vs Linear PE vs 14.4k-Cell Saturation")
    ax.legend(
        loc="upper center", bbox_to_anchor=(0.5, 0.99),
        ncol=2, fontsize=6.9, framealpha=0.95, columnspacing=0.9, handletextpad=0.45,
    )

    fig.suptitle(
        r"D5 — Muon Radiative Anatomy, Secondary $\pi/K\rightarrow\mu$, Cut/Step Systematics & SiPM Saturation Controls",
        fontsize=12.6, fontweight="bold", y=0.975,
    )

    fig_paths = save_figure(fig, "figD5_muon_anatomy_and_controls", figures_dir=figures_dir)
    mu_comp_df = pd.DataFrame(mu_comp_rows)

    p1 = save_table(proc_df, "d5_muon_proc_vs_Emu.csv", tables_dir=tables_dir)
    p2 = save_table(mu_comp_df, "d5_prim_vs_sec_muon.csv", tables_dir=tables_dir)
    p3 = save_table(pilot_df, "d5_pilot_cut_step.csv", tables_dir=tables_dir) if not pilot_df.empty else ""
    p4 = save_table(opt_df, "d5_optical_sat_controls.csv", tables_dir=tables_dir)

    payload = {
        "figure": fig_paths,
        "tables": {
            "muon_proc_vs_Emu": p1,
            "prim_vs_sec_muon": p2,
            "pilot_cut_step": p3,
            "optical_sat_controls": p4,
        },
        "prim_vs_sec_muon": mu_comp_rows,
        "optical_controls": opt_rows,
        "pilot_summary": pilot_df.to_dict(orient="records") if not pilot_df.empty else [],
    }
    p5 = save_json(payload, "d5_summary.json", tables_dir=tables_dir)
    print(f"[D5] Saved {fig_paths['png']} & {fig_paths['pdf']} + tables ({p5})")
    return payload


def main() -> None:
    ap = argparse.ArgumentParser(description="Generate D5 Muon Anatomy & Controls figure & tables.")
    ap.add_argument("--merged-dir", type=Path, default=MERGED_DIR)
    ap.add_argument("--figures-dir", type=Path, default=FIGURES_DIR)
    ap.add_argument("--tables-dir", type=Path, default=TABLES_DIR)
    args = ap.parse_args()
    build_d5(args.merged_dir, args.figures_dir, args.tables_dir)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Unit 6 — D2: 4-Level Triple-Weighted Genealogy Budget (E_dep, E_Birks, Delta E).

Produces:
  - figures/figD2_genealogy_budget.{png,pdf}
  - reports/tables/d2_level1_step_pdg.csv
  - reports/tables/d2_level2_parent_proc.csv
  - reports/tables/d2_level3_root_mat.csv
  - reports/tables/d2_level4_ancestry_time.csv
  - reports/tables/d2_top25_pathways_{CC_nue,CC_numu,CC_nutau,NC_nu,all}.csv
  - reports/tables/d2_summary.json

Physics verified:
  - H-A2 & H-A5: Shows simultaneously what carries unquenched E_dep, what survives
    in quenched E_Birks, and what drives absolute quenching loss Delta E = E_dep - E_Birks
    across all 4 attribution levels plus prompt (<=100 ns) vs delayed (>100 ns).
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
    FLAVOUR_LABELS,
    FLAVOURS,
    MERGED_DIR,
    TABLES_DIR,
    decode_budget_columns,
    save_figure,
    save_json,
    save_table,
    setup_pub_style,
)

WEIGHT_COLS: tuple[tuple[str, str], ...] = (
    ("sum_edep_mev", r"$E_{\mathrm{dep}}$"),
    ("sum_vis_mev", r"$E_{\mathrm{Birks}}$"),
    ("sum_de_mev", r"$\Delta E$"),
)

# ---------------------------------------------------------------------------
# Clean Physics Grouping Functions for Levels 1-4
# ---------------------------------------------------------------------------
L1_ORDER: list[tuple[str, str]] = [
    ("e-", "#0077BB"),
    ("e+", "#33BBEE"),
    ("mu", "#009988"),
    ("pi_ch / K", "#EE7733"),
    ("proton", "#CC3311"),
    ("light_ion", "#882255"),
    ("heavy_ion", "#332288"),
    ("gamma", "#999933"),
    ("other", "#BBBBBB"),
]

L2_ORDER: list[tuple[str, str]] = [
    ("Primary (Direct)", "#0077BB"),
    ("e/γ → EM cascade", "#33BBEE"),
    ("μ → EM (Ioni/Brem/Pair)", "#009988"),
    ("h/ion → δ-rays", "#DDCC77"),
    ("n → hadElastic (p/ion)", "#CC3311"),
    ("Hadron Inelastic", "#882255"),
    ("n → nCapture", "#EE7733"),
    ("Decay (π/K/τ/μ)", "#AA3377"),
    ("Other / Nuclear", "#BBBBBB"),
]

L3_ORDER: list[tuple[str, str]] = [
    ("Prim. e/τ→e EM (W)", "#0077BB"),
    ("Prim. e/τ→e EM (PVT)", "#6699CC"),
    ("π⁰/η/γ/n-γ EM (W)", "#33BBEE"),
    ("π⁰/η/γ/n-γ EM (PVT)", "#99DDFF"),
    ("μ Direct & EM", "#009988"),
    ("Had./Ion δ-rays", "#DDCC77"),
    ("n-ind. PVT recoils", "#CC3311"),
    ("W-born had./ions", "#882255"),
    ("PVT had. / Al / Si / Other", "#BBBBBB"),
]

L4_ORDER: list[tuple[str, str]] = [
    ("CCLepton (prompt)", "#0077BB"),
    ("HadEM (prompt)", "#33BBEE"),
    ("HadNuclear (prompt)", "#CC3311"),
    ("CharmDecay (prompt)", "#EE7733"),
    ("Delayed (>100 ns)", "#555555"),
]


def _assign_level_groups(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()

    # Level 1: step_pdg_name
    sp = out["step_pdg_name"]
    out["grp_l1"] = np.select(
        [
            sp == "e-",
            sp == "e+",
            sp == "mu",
            sp.isin(["pi_ch", "K"]),
            sp == "proton",
            sp == "light_ion",
            sp == "heavy_ion",
            sp == "gamma",
        ],
        [
            "e-",
            "e+",
            "mu",
            "pi_ch / K",
            "proton",
            "light_ion",
            "heavy_ion",
            "gamma",
        ],
        default="other",
    )

    # Level 2: (parent_pdg_name, creator_proc_name)
    pp = out["parent_pdg_name"]
    cp = out["creator_proc_name"]
    em_procs = {"eIoni", "eBrem", "compt", "conv", "phot", "annihil", "otherEM"}
    mu_em_procs = {"muIoni", "muBrems", "muPairProd"}
    had_inel_procs = {
        "neutronInelastic",
        "protonInelastic",
        "pionInelastic",
        "otherHadInelastic",
    }
    out["grp_l2"] = np.select(
        [
            cp == "PRIMARY",
            pp.isin(["e-", "e+", "gamma"]) & cp.isin(em_procs),
            (pp == "mu") & cp.isin(mu_em_procs),
            cp.isin(["hIoni", "ionIoni", "hBremsPair"]),
            (pp == "neutron") & (cp == "hadElastic"),
            cp.isin(had_inel_procs),
            cp == "nCapture",
            cp == "Decay",
        ],
        [
            "Primary (Direct)",
            "e/γ → EM cascade",
            "μ → EM (Ioni/Brem/Pair)",
            "h/ion → δ-rays",
            "n → hadElastic (p/ion)",
            "Hadron Inelastic",
            "n → nCapture",
            "Decay (π/K/τ/μ)",
        ],
        default="Other / Nuclear",
    )

    # Level 3: cascade_root x birth_mat (W vs PVT)
    rp = out["root_pdg_name"]
    rproc = out["root_proc_name"]
    rmat = out["root_mat_name"]
    bmat = out["birth_mat_name"]
    anc = out["ancestry_name"]
    is_em_step = sp.isin(["e-", "e+", "gamma"])

    # Primary CC e± & CC tau->e EM showers (never misrouted to W-born had./ions!)
    is_prim_e_em = (anc == "CCLepton") & (
        (rp.isin(["e-", "e+"]) & (rproc == "PRIMARY"))
        | ((rp == "tau_charm") & is_em_step)
    )
    # Non-primary EM showers: pi0/eta/gamma, HadEM, neutron-induced gamma->e±, charm->e/gamma
    is_nonprim_em = (
        rp.isin(["pi0_eta", "gamma"])
        | ((anc == "HadEM") & rp.isin(["e-", "e+", "gamma"]))
        | ((rp == "neutron") & is_em_step)
        | ((anc == "CharmDecay") & (rp == "tau_charm") & is_em_step)
    )
    # Primary & tau/charm-decay muons + muon EM cascades
    is_mu_em = (
        (rp == "mu")
        & ((rproc == "PRIMARY") | rproc.isin(["muIoni", "muBrems", "muPairProd"]))
    ) | ((rp == "tau_charm") & (sp == "mu"))
    is_had_delta = rproc.isin(["hIoni", "ionIoni", "hBremsPair"])
    # Strictly PVT-origin neutron-induced nuclear recoils (protons/ions, excluding gamma->e±!)
    is_n_pvt = (rp == "neutron") & (rmat == "PVT") & (~is_em_step)
    is_w_had = (
        (bmat == "W")
        & (~is_prim_e_em)
        & (~is_nonprim_em)
        & (~is_mu_em)
        & (~is_had_delta)
        & (~is_n_pvt)
    )

    out["grp_l3"] = np.select(
        [
            is_prim_e_em & (bmat == "W"),
            is_prim_e_em & (bmat == "PVT"),
            is_nonprim_em & (bmat == "W"),
            is_nonprim_em & (bmat == "PVT"),
            is_mu_em,
            is_had_delta,
            is_n_pvt,
            is_w_had,
        ],
        [
            "Prim. e/τ→e EM (W)",
            "Prim. e/τ→e EM (PVT)",
            "π⁰/η/γ/n-γ EM (W)",
            "π⁰/η/γ/n-γ EM (PVT)",
            "μ Direct & EM",
            "Had./Ion δ-rays",
            "n-ind. PVT recoils",
            "W-born had./ions",
        ],
        default="PVT had. / Al / Si / Other",
    )

    # Level 4: ancestry_class x prompt vs delayed
    delayed = pd.to_numeric(out["is_delayed"], errors="coerce").fillna(0).astype(int) == 1
    out["grp_l4"] = np.select(
        [
            delayed,
            anc == "CCLepton",
            anc == "HadEM",
            anc == "HadNuclear",
            anc == "CharmDecay",
        ],
        [
            "Delayed (>100 ns)",
            "CCLepton (prompt)",
            "HadEM (prompt)",
            "HadNuclear (prompt)",
            "CharmDecay (prompt)",
        ],
        default="HadNuclear (prompt)",
    )
    return out


def _aggregate_level_table(
    df: pd.DataFrame,
    group_col: str,
    group_order: list[tuple[str, str]],
) -> pd.DataFrame:
    """Aggregate sum_edep, sum_vis, sum_de and percentage shares per flavour & group."""
    order_names = [g for g, _ in group_order]
    rows: list[dict[str, Any]] = []
    for cat in FLAVOURS:
        sub = df[df["truth_category"] == cat]
        tot_e = float(sub["sum_edep_mev"].sum())
        tot_v = float(sub["sum_vis_mev"].sum())
        tot_de = float(sub["sum_de_mev"].sum())
        grp = (
            sub.groupby(group_col, as_index=False)[
                ["sum_edep_mev", "sum_vis_mev", "sum_de_mev", "sum_niel_mev", "n_steps"]
            ]
            .sum()
            .set_index(group_col)
        )
        for name in order_names:
            e = float(grp.loc[name, "sum_edep_mev"]) if name in grp.index else 0.0
            v = float(grp.loc[name, "sum_vis_mev"]) if name in grp.index else 0.0
            de = float(grp.loc[name, "sum_de_mev"]) if name in grp.index else 0.0
            niel = float(grp.loc[name, "sum_niel_mev"]) if name in grp.index else 0.0
            nst = int(grp.loc[name, "n_steps"]) if name in grp.index else 0
            rows.append({
                "truth_category": cat,
                "group": name,
                "sum_edep_mev": e,
                "sum_vis_mev": v,
                "sum_de_mev": de,
                "sum_niel_mev": niel,
                "n_steps": nst,
                "pct_edep": 100.0 * e / tot_e if tot_e > 0 else 0.0,
                "pct_vis": 100.0 * v / tot_v if tot_v > 0 else 0.0,
                "pct_de": 100.0 * de / tot_de if tot_de > 0 else 0.0,
                "mean_q": (v / e) if e > 0 else np.nan,
            })
    return pd.DataFrame(rows)


def _plot_triple_stacked_panel(
    ax: plt.Axes,
    agg_df: pd.DataFrame,
    group_order: list[tuple[str, str]],
    title: str,
    *,
    hatch_last: bool = False,
    legend_ncol: int = 3,
    title_pad: float = 40.0,
    ylim_top: float = 102.0,
) -> None:
    """Plot 4 flavour clusters x 3 bars (E_dep, E_Birks, Delta E) = 12 100%-stacked bars."""
    bar_w = 0.255
    offsets = (-bar_w - 0.025, 0.0, bar_w + 0.025)
    cluster_centers = np.arange(len(FLAVOURS), dtype=np.float64) * 1.15
    pct_cols = ("pct_edep", "pct_vis", "pct_de")
    sub_tags = ("E", "V", "ΔE")

    x_positions: list[float] = []
    for ci, cat in enumerate(FLAVOURS):
        sub = agg_df[agg_df["truth_category"] == cat].set_index("group")
        for wi, (pcol, dx) in enumerate(zip(pct_cols, offsets)):
            xpos = cluster_centers[ci] + dx
            x_positions.append(xpos)
            bottom = 0.0
            for gi, (gname, gcol) in enumerate(group_order):
                val = float(sub.loc[gname, pcol]) if gname in sub.index else 0.0
                val = max(0.0, val)
                lbl = gname if (ci == 0 and wi == 0) else None
                hatch = "///" if (hatch_last and gi == len(group_order) - 1) else None
                ax.bar(
                    xpos, val, width=bar_w, bottom=bottom, color=gcol,
                    edgecolor="#222222", linewidth=0.45, hatch=hatch, label=lbl, zorder=3,
                )
                bottom += val
            # Compact bar-weight tag right underneath bar (axes-fraction y so alignment is uniform across ylims)
            ax.text(
                xpos, -0.022, sub_tags[wi], transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=7.3, color="#333333", fontweight="bold",
            )

        # Flavour header centered below sub-tags
        ax.text(
            cluster_centers[ci], -0.090, FLAVOUR_LABELS[cat],
            transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=9.2, fontweight="bold", color="#111111",
        )
        if ci < len(FLAVOURS) - 1:
            sep_x = 0.5 * (cluster_centers[ci] + cluster_centers[ci + 1])
            ax.axvline(sep_x, color="#999999", ls=":", lw=0.9, zorder=1)

    ax.set_xlim(cluster_centers[0] - 0.55, cluster_centers[-1] + 0.55)
    ax.set_ylim(0.0, ylim_top)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_xticks([])
    ax.set_ylabel("Share of total [%]")
    ax.set_title(title, pad=title_pad)
    ax.grid(axis="x", visible=False)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.015),
        ncol=legend_ncol,
        fontsize=7.3,
        framealpha=0.95,
        columnspacing=0.9,
        handletextpad=0.4,
        borderpad=0.35,
    )


def _export_top25_pathways(df: pd.DataFrame, tables_dir: Path) -> dict[str, str]:
    """Export top-25 full-genealogy pathways sorted by Delta E per flavour and combined."""
    key_cols = [
        "ancestry_name",
        "is_delayed",
        "step_pdg_name",
        "parent_pdg_name",
        "creator_proc_name",
        "root_pdg_name",
        "root_proc_name",
        "root_mat_name",
        "birth_mat_name",
    ]
    saved: dict[str, str] = {}
    all_tops: list[pd.DataFrame] = []

    for cat in FLAVOURS:
        sub = df[df["truth_category"] == cat]
        tot_e = float(sub["sum_edep_mev"].sum())
        tot_v = float(sub["sum_vis_mev"].sum())
        tot_de = float(sub["sum_de_mev"].sum())

        grp = (
            sub.groupby(key_cols, as_index=False)[
                ["sum_edep_mev", "sum_vis_mev", "sum_de_mev", "sum_niel_mev", "n_steps"]
            ]
            .sum()
            .sort_values("sum_de_mev", ascending=False)
            .reset_index(drop=True)
        )
        grp["rank_by_de"] = np.arange(1, len(grp) + 1)
        grp["rank_by_edep"] = grp["sum_edep_mev"].rank(ascending=False, method="min").astype(int)
        grp["truth_category"] = cat
        grp["pct_edep"] = 100.0 * grp["sum_edep_mev"] / max(tot_e, 1e-12)
        grp["pct_vis"] = 100.0 * grp["sum_vis_mev"] / max(tot_v, 1e-12)
        grp["pct_de"] = 100.0 * grp["sum_de_mev"] / max(tot_de, 1e-12)
        grp["mean_q"] = np.where(
            grp["sum_edep_mev"] > 0.0,
            grp["sum_vis_mev"] / grp["sum_edep_mev"],
            np.nan,
        )
        delayed_tag = np.where(
            pd.to_numeric(grp["is_delayed"], errors="coerce").fillna(0).astype(int) == 1,
            " [delayed]",
            "",
        )
        grp["pathway_label"] = (
            grp["ancestry_name"]
            + " | root:"
            + grp["root_pdg_name"]
            + "("
            + grp["root_proc_name"]
            + "@"
            + grp["root_mat_name"]
            + ") -> "
            + grp["parent_pdg_name"]
            + " --["
            + grp["creator_proc_name"]
            + "@"
            + grp["birth_mat_name"]
            + "]--> "
            + grp["step_pdg_name"]
            + delayed_tag
        )
        top25 = grp.head(25)
        saved[cat] = save_table(top25, f"d2_top25_pathways_{cat}.csv", tables_dir=tables_dir)
        all_tops.append(top25)

    if all_tops:
        saved["all"] = save_table(
            pd.concat(all_tops, ignore_index=True),
            "d2_top25_pathways_all.csv",
            tables_dir=tables_dir,
        )
    return saved


def build_d2(
    merged_dir: Path = MERGED_DIR,
    figures_dir: Path = FIGURES_DIR,
    tables_dir: Path = TABLES_DIR,
) -> dict[str, Any]:
    setup_pub_style()
    budget_path = merged_dir / "genealogy_budget_40k.parquet"
    if not budget_path.exists():
        raise FileNotFoundError(f"Missing merged genealogy budget: {budget_path}")

    df = decode_budget_columns(pd.read_parquet(budget_path))
    df = _assign_level_groups(df)

    t_l1 = _aggregate_level_table(df, "grp_l1", L1_ORDER)
    t_l2 = _aggregate_level_table(df, "grp_l2", L2_ORDER)
    t_l3 = _aggregate_level_table(df, "grp_l3", L3_ORDER)
    t_l4 = _aggregate_level_table(df, "grp_l4", L4_ORDER)

    fig, axes = plt.subplots(2, 2, figsize=(15.6, 13.0))
    fig.subplots_adjust(hspace=0.60, wspace=0.22, top=0.875, bottom=0.075, left=0.06, right=0.98)

    _plot_triple_stacked_panel(
        axes[0, 0], t_l1, L1_ORDER,
        "(a) Level 1: Immediate Stepping Species (step_pdg)",
        legend_ncol=5,
        title_pad=40.0,
    )
    _plot_triple_stacked_panel(
        axes[0, 1], t_l2, L2_ORDER,
        "(b) Level 2: Immediate Parent → Creator Process",
        legend_ncol=3,
        title_pad=56.0,
    )
    _plot_triple_stacked_panel(
        axes[1, 0], t_l3, L3_ORDER,
        "(c) Level 3: Cascade Root × Birth Material (W vs PVT)",
        legend_ncol=3,
        title_pad=56.0,
    )
    _plot_triple_stacked_panel(
        axes[1, 1], t_l4, L4_ORDER,
        r"(d) Level 4: Primary Ancestry Class × Prompt ($\leq 100$ ns) vs Delayed ($>100$ ns)",
        hatch_last=True,
        legend_ncol=3,
        title_pad=40.0,
        ylim_top=132.0,
    )

    # Annotate exact delayed fractions on Panel (d) cleanly in open [102, 130] band above all bars
    del_lines = ["Delayed ($>100$ ns) share [E / ΔE]:"]
    for cat in FLAVOURS:
        row_d = t_l4[(t_l4["truth_category"] == cat) & (t_l4["group"] == "Delayed (>100 ns)")]
        pe = float(row_d["pct_edep"].iloc[0]) if len(row_d) else 0.0
        pde = float(row_d["pct_de"].iloc[0]) if len(row_d) else 0.0
        del_lines.append(f"  {FLAVOUR_LABELS[cat]}: {pe:.2f}% / {pde:.2f}%")
    axes[1, 1].text(
        0.985, 0.98, "\n".join(del_lines), transform=axes[1, 1].transAxes,
        ha="right", va="top", fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#999999", alpha=0.94),
        zorder=6,
    )

    fig.suptitle(
        r"D2 — 4-Level Triple-Weighted Genealogy Budget: Unquenched $E_{\mathrm{dep}}$ (E), "
        r"Quenched $E_{\mathrm{Birks}}$ (V), and Quenching Loss $\Delta E = E_{\mathrm{dep}} - E_{\mathrm{Birks}}$",
        fontsize=12.4, fontweight="bold", y=0.975,
    )

    fig_paths = save_figure(fig, "figD2_genealogy_budget", figures_dir=figures_dir)
    p_l1 = save_table(t_l1, "d2_level1_step_pdg.csv", tables_dir=tables_dir)
    p_l2 = save_table(t_l2, "d2_level2_parent_proc.csv", tables_dir=tables_dir)
    p_l3 = save_table(t_l3, "d2_level3_root_mat.csv", tables_dir=tables_dir)
    p_l4 = save_table(t_l4, "d2_level4_ancestry_time.csv", tables_dir=tables_dir)
    top25_paths = _export_top25_pathways(df, tables_dir)

    # Compact headline summary JSON
    headline: dict[str, Any] = {}
    for cat in FLAVOURS:
        sub = df[df["truth_category"] == cat]
        tot_e = float(sub["sum_edep_mev"].sum())
        tot_v = float(sub["sum_vis_mev"].sum())
        tot_de = float(sub["sum_de_mev"].sum())
        sub_l1 = t_l1[t_l1["truth_category"] == cat].set_index("group")
        sub_l4 = t_l4[t_l4["truth_category"] == cat].set_index("group")
        headline[cat] = {
            "sum_edep_gev": tot_e / 1e3,
            "sum_vis_gev": tot_v / 1e3,
            "sum_de_gev": tot_de / 1e3,
            "mean_R": (tot_v / tot_e) if tot_e > 0 else np.nan,
            "pct_de_proton_plus_ions": float(
                sub_l1.loc[["proton", "light_ion", "heavy_ion"], "pct_de"].sum()
            ),
            "pct_edep_e_pm": float(sub_l1.loc[["e-", "e+"], "pct_edep"].sum()),
            "pct_de_e_pm": float(sub_l1.loc[["e-", "e+"], "pct_de"].sum()),
            "pct_de_cc_lepton_prompt": float(sub_l4.loc["CCLepton (prompt)", "pct_de"]),
            "pct_edep_delayed": float(sub_l4.loc["Delayed (>100 ns)", "pct_edep"]),
            "pct_de_delayed": float(sub_l4.loc["Delayed (>100 ns)", "pct_de"]),
        }

    payload = {
        "figure": fig_paths,
        "tables": {
            "level1": p_l1,
            "level2": p_l2,
            "level3": p_l3,
            "level4": p_l4,
            "top25": top25_paths,
        },
        "headline": headline,
    }
    p_json = save_json(payload, "d2_summary.json", tables_dir=tables_dir)
    print(f"[D2] Saved {fig_paths['png']} & {fig_paths['pdf']} + level & top-25 CSVs ({p_json})")
    return payload


def main() -> None:
    ap = argparse.ArgumentParser(description="Generate D2 Triple-Weighted Genealogy Budget figure & tables.")
    ap.add_argument("--merged-dir", type=Path, default=MERGED_DIR)
    ap.add_argument("--figures-dir", type=Path, default=FIGURES_DIR)
    ap.add_argument("--tables-dir", type=Path, default=TABLES_DIR)
    args = ap.parse_args()
    build_d2(args.merged_dir, args.figures_dir, args.tables_dir)


if __name__ == "__main__":
    main()

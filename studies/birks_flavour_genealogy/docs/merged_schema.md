# Birks Flavour & Genealogy Study — Canonical Merged Parquet & ROOT Schema

**Producer:** `/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study/analysis/merge_and_validate.py`  
**Upstream C++ Schema:** `/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study/docs/birks_output_schema.md`  
**Compression:** Snappy Parquet (`pyarrow` in LCG_107).

---

## 1. `merged/birks_events_40k.parquet` (`40,000` rows = `10,000` per flavour)

Exact 1-to-1 inner join of `stage_inputs_index.parquet` (31 columns) + `birks_events` TTree (120 columns) on `(truth_category, slice_entry)` (where `slice_entry == evt_id`), plus `run_tag` (`"NOM"`) and 9 derived columns (**161 columns total**, zero naming collisions):

- **From `stage_inputs_index.parquet` (31 cols):**
  `slice_file`, `slice_entry`, `event_uid`, `source_file`, `flux_origin`, `truth_category` (`"CC_nue" | "CC_numu" | "CC_nutau" | "NC_nu"`), `truth_subcategory`, `tree_entry`, `iev`, `neu`, `fspl`, `tgt`, `Z`, `A`, `target_group` (`"W" | "PVT_Scint" | "Al" | ...`), `cc`, `nc`, `intType`, `scatteringType`, `Ev`, `XSec`, `weight`, `vx`, `vy`, `vz`, `vt`, `n_status1`, `n_valid_g4_primaries`, `n_skipped_pdg`, `primary_sha256`, `is_stage_b`.
- **From `birks_events` TTree (120 cols):**
  Every branch listed verbatim in `docs/birks_output_schema.md` §§2.1–2.9 (`evt_id`, `is_cc`, `is_nc`, `nu_pdg`, `fsl_pdg`, `int_type`, `scattering_type`, `nu_E_gev`, `Q2`, `xBj`, `y_true`, `W_true`, `vtx_{x,y,z}_mm`, `vtx_mat_id`, `vtx_mat_Z`, `lep_track_id`, `lep_true_{pdg,E_gev,p_gev,pt_gev,eta}`, `lep_reaches_faser`, `tau_lep_daughter_{pdg,E_gev}`, `edep_all_mev`, `vis_all_mev`, `edep_charged_mev`, `vis_charged_mev`, `edep_gamma_mev`, `vis_gamma_mev`, `edep_niel_mev`, `edep_neutral_{n,other}_mev`, `edep_prompt_mev`, `vis_prompt_mev`, `edep_delayed_mev`, `vis_delayed_mev`, `n_scint_steps`, `n_tracks_total`, `n_vis_overshoot`, `lep_all_{edep,vis}_mev`, `had_em_{edep,vis}_mev`, `had_nuc_{edep,vis}_mev`, `charm_{edep,vis}_mev`, `lep_{em,all}_prompt_{edep,vis}_mev`, `lep_{dir,ioni,em}_{edep,vis}_mev`, 9 `lep_proc_*_{edep,vis}_mev`, 5 `tau_*_{edep,vis}_mev`, 9 `spdg_*_{edep,vis}_mev`, `sec_mu_{dir,tree}_{edep,vis}_mev`, `sum_pe_mean_{birks_on,birks_off,prompt_birks_on,prompt_birks_off}`, `sum_pe_{raw,sat}`, `n_bars_{gt0,sat90,sat98}`, `t_prompt_ns`).
- **Added Metadata & Derived Columns (10 cols):**
  - `run_tag` (`string`, `"NOM"`)
  - `vtx_mat_name` (`string`, decoded from `birks_dict` `"mat"`: `"W"`, `"PVT"`, `"Al"`, `"Si"`, `"SmCo"`, `"AirOther"`, `"UNKNOWN"`)
  - `Ev_bin` (`string`: `"<100"`, `"100-300"`, `"300-600"`, `"600-1000"`, `"1000-2000"`, `">2000"`)
  - `vis_over_edep_all` (`float64`, `vis_all_mev / edep_all_mev`, `NaN` if `edep_all_mev <= 0`)
  - `vis_over_edep_charged` (`float64`, `vis_charged_mev / edep_charged_mev`, `NaN` if `edep_charged_mev <= 0`)
  - `f_lep_all` (`float64`, `lep_all_edep_mev / edep_all_mev`)
  - `f_lep_em` (`float64`, `lep_em_edep_mev / edep_all_mev`)
  - `had_tot_edep_mev` (`float64`, `had_em_edep_mev + had_nuc_edep_mev + charm_edep_mev`)
  - `had_tot_vis_mev` (`float64`, `had_em_vis_mev + had_nuc_vis_mev + charm_vis_mev`)
  - `is_antineutrino` (`bool`, `nu_pdg < 0`)

---

## 2. `merged/genealogy_budget_40k.parquet`

Grouped sum across all 160 chunks over `["truth_category"] + 10 integer key columns`:
- **Key columns (11):** `truth_category`, `ancestry_class`, `is_delayed`, `step_pdg_cat`, `parent_pdg_cat`, `creator_proc_id`, `root_pdg_cat`, `root_proc_id`, `root_mat_id`, `birth_mat_id`, `vtx_mat_id`.
- **Summed value columns (6):** `sum_edep_mev`, `sum_vis_mev`, `sum_de_mev` (`sum_edep_mev - sum_vis_mev`), `sum_niel_mev`, `sum_steplen_mm`, `n_steps`.
- **Decoded human-readable label columns from `birks_dict` (9):** `ancestry_name`, `step_pdg_name`, `parent_pdg_name`, `creator_proc_name`, `root_pdg_name`, `root_proc_name`, `root_mat_name`, `birth_mat_name`, `vtx_mat_name`.

---

## 3. `merged/microphysics_hists_40k.root`

Top-level ROOT `TDirectory` per flavour + inclusive sum:
- `CC_nue/<hist_name>`
- `CC_numu/<hist_name>`
- `CC_nutau/<hist_name>`
- `NC_nu/<hist_name>`
- `ALL/<hist_name>`

Each directory contains all **110** histograms (`11` channels × `10` prefixes) with exact names and binnings from `docs/birks_output_schema.md` §4 (`h1_ekin_{edep,de}_<chan>`, `h2_q_dedx_{edep,de}_<chan>`, `h2_q_ekin_{edep,de}_<chan>`, `h2_q_steplen_{edep,de}_<chan>`, `h2_trkq_T0_{edep,de}_<chan>`).

---

## 4. `merged/pilot_d5_events.parquet` (`6,000` rows = `2,000` paired events × `3` configs)

Exact same 161 columns as `birks_events_40k.parquet` PLUS:
- `config_id` (`"nominal" | "D5_cut005" | "D5_cut005_step02"`)
- `range_cut_mm` (`0.7` or `0.05`)
- `scint_max_step_mm` (`0.0` or `0.2`)

Covers `slice_entry` `0..499` for each of the 4 flavours (`500 × 4 = 2,000` paired events per config).

---

## 5. `merged/single_gun_events.parquet` (`2,200` rows across `24` gun jobs)

All 120 `birks_events` columns + derived columns (`Ev_bin` computed from `beam_energy_gev`) PLUS:
- `config_id` (`"nom" | "fine"`)
- `particle` (`"e-" | "mu-"`)
- `beam_energy_gev` (`10.0, 50.0, 160.0, 500.0, 1000.0, 2000.0`)
- Event counts: `100` evts/job for all 21 jobs except `GUN_fine_em_500GeV` (`50`), `GUN_fine_em_1000GeV` (`25`), and `GUN_fine_em_2000GeV` (`25`) (`2,200` total)
- `range_cut_mm` (`0.7` or `0.05`)
- `scint_max_step_mm` (`0.0` or `0.2`)
- `run_tag` (`GUN_{nom,fine}_{em,mum}_{E}GeV`)
- `vis_over_edep_lep_em`, `vis_over_edep_lep_dir`, `vis_over_edep_lep_ioni`

---

## 6. `merged/validation_report.json` (and `merged/smoke_validation_report.json`)

Top-level keys: `mode`, `generated_utc`, `all_passed` (bool), `wall_sec`, `V1_completeness`, `V2_b5_parity`, `V3_algebraic_closure`, `V4_genealogy_hygiene`, plus (in `full` mode) `C3_pilot_d5` and `C4_single_guns`.

# Birks Quenching Neutrino-Flavour & Track-Genealogy Study

Dedicated single-pass, 4-level $O(1)$ Geant4 track-genealogy and paired Birks ON/OFF ($k_B = 0.126\text{ mm/MeV}$ on `G4_PLASTIC_SC_VINYLTOLUENE`) study for the FASER/Pinpoint+Fortune calorimeter (`40,000` paired Stage C GENIE neutrino events: `10,000` each of $\nu_e$ CC, $\nu_\mu$ CC, $\nu_\tau$ CC, $\nu$ NC; plus `4,000` paired $R_{\text{cut}} / \Delta s_{\max}$ systematic pilot events and `2,200` monoenergetic $e^-/\mu^-$ sanity-gun events — `46,200` simulated Geant4 events total).

Full technical report: **[`reports/birks_flavour_study_report.md`](reports/birks_flavour_study_report.md)**

---

## Key Physics Findings

1. **Q1 — Calorimetric Containment Asymmetry Explains $\nu_e$ CC vs. $\nu_\mu$ CC $\approx$ NC (`figD1`):**
   - Every event satisfies the exact convex mixture identity $R_{\text{evt}} = f_{\text{lep}} R_L + (1 - f_{\text{lep}}) R_H$. Once separated by causal primary-vertex ancestry, **all four neutrino flavours share an identical hadronic recoil quenching distribution** (median $R_H$: `0.8145` $\nu_e$ CC, `0.8139` $\nu_\mu$ CC, `0.8129` $\nu_\tau$ CC, `0.8112` $\nu$ NC; spread `< 0.33 pp`), and both primary leptons are lightly quenched (median $R_L$: `0.9684` $e^\pm$, `0.9750` $\mu^\pm$).
   - Pinpoint+Fortune (`108 × 5 mm W` = $154\,X_0$, $5.4\,\lambda_I$) **fully contains the $\nu_e$ CC primary electron EM cascade** ($\sum f_{\text{lep}} = 60.23\%$, median `63.98%`, $\langle E_{\text{dep}}^e \rangle = 16.60\text{ GeV}$), lifting median $R_{\text{evt}}$ to **`0.9250`** ($\sum V/\sum E = 0.9154$).
   - Conversely, the multi-100 GeV $\nu_\mu$ CC primary muon punches straight out the rear of the calorimeter (`med E_dep = 80.8 MeV`, $\sum f_{\text{lep}} = 1.81\%$, median `1.24%`), leaving **`98.19%` of deposited energy and `99.62%` of Birks quenching loss in the hadronic recoil shower**, pulling median $R_{\text{evt}}$ to **`0.8216`** right onto pure hadronic `NC_nu` (`0.8112`).

2. **Q2 — Parent-Particle & Reaction Genealogy of Deposits and Quenching Loss (`figD2`, `figD3`):**
   - **$e^\pm$ dominate deposited energy, while nuclear recoils dominate quenching loss:** $e^\pm$ carry `86.69%` (`CC_nue`) / `68.57%` (`CC_numu`) / `68.18%` (`NC_nu`) of $E_{\text{dep}}$ at $\bar{q} \approx 0.970\text{–}0.977$, yet produce only `28.48%` / `12.16%` / `11.87%` of Birks loss $\Delta E$. Protons ($\bar{q}=0.510$), light ions $d/t/^3\text{He}/\alpha$ ($\bar{q}=0.311$), and heavy ions $Z \ge 3$ ($\bar{q}=0.021$) carry only `10.68%` / `24.84%` / `25.41%` of $E_{\text{dep}}$, yet generate **`70.39%` (`CC_nue`), `86.37%` (`CC_numu`), `84.82%` (`CC_nutau`), and `86.71%` (`NC_nu`) of all Birks quenching loss**.
   - **#1 microscopic reaction across every flavour:** W-spallation neutrons elastically/inelastically scattering in hydrogenous PVT (`n-ind. PVT recoils`, $\bar{q} = 0.213$) cause **`68.04%` (`CC_numu`), `68.36%` (`NC_nu`), `66.51%` (`CC_nutau`), and `55.19%` (`CC_nue`) of total $\Delta E$** (`neutron --[hadElastic@PVT]--> proton` alone accounts for `45.3%` / `48.9%` / `35.3%`).
   - Inside pure EM showers, `33.24%` (`42.58%`) of $\Delta E$ arises from stopping $e^\pm$ endpoints below `500 keV` (`1 MeV`), and giant-dipole-resonance photonuclear neutrons in W add `+17.7%` extra quenching loss (`+80.5 MeV/evt`) to primary $\nu_e$ CC electron showers.

3. **Q3 — Primary Neutrino-Produced $e^\pm$ vs. $\mu^\pm$ Birks ON/OFF & Radiative Crossover (`figD4`, `figD5`):**
   - In the canonical **`(ii-EM)`** scope (primary CC lepton + full EM descendant tree, excluding nuclear spallation & delayed decays):
     - **Primary $e^\pm$ (`CC_nue`):** $\text{med } E_{\text{dep}} = 10.87\text{ GeV}$ (`mean 16.45 GeV`), $\text{med } R = \mathbf{0.97233}$, $\overline{R} = \sum V/\sum E = \mathbf{0.97238}$ (`2.762%` quenched) — energy-scale-invariant to 4 decimal places from `10 GeV` to `3.3 TeV`.
     - **Primary $\mu^\pm$ (`CC_numu`):** $\text{med } E_{\text{dep}} = 80.39\text{ MeV}$ (`mean 224.1 MeV`), $\text{med } R = \mathbf{0.97510}$, $\overline{R} = \mathbf{0.97328}$ (`2.672%` quenched).
   - Above the muon critical energy in Tungsten ($E_{\mu,c}(\text{W}) \approx 160\text{ GeV}$), radiative `muPairProd + muBrems` EM sub-showers grow from `3.7%` (`10–30 GeV`) to `90.3%` (`>1.4 TeV`), pulling $\overline{R}_{\mu,\text{ii-EM}}$ smoothly from `0.9759` down to **`0.97252`**, converging asymptotically onto the electron EM-shower value (`0.97238`). Including `muonNuclear` in `(ii-all)` lowers $\overline{R}_\mu$ further to `0.96655`.
   - Controls (W vs. PVT vertices, $\nu$ vs. $\bar{\nu}$, $\tau \to e/\mu$, monoenergetic $e^-/\mu^-$ guns, D5 fine `R_cut = 0.05 mm` + `Δs_max = 0.2 mm` pilot, and linear vs. 14,400-cell saturated SiPM PE) confirm `< 0.05 pp` cross-channel closure and `0.04 pp` stability of $\overline{R}_\mu - \overline{R}_e$.

---

## Publication Figures

- **[`figures/figD1_flavour_mixture.png`](figures/figD1_flavour_mixture.png)** (`.pdf`) — Flavour-level $R_{\text{evt}}$, isolated hadronic/leptonic trees, $f_{\text{lep}}$ containment distributions, and $Z_{\text{vtx}}$ / W-vs-PVT dependence.
- **[`figures/figD2_genealogy_budget.png`](figures/figD2_genealogy_budget.png)** (`.pdf`) — 4-level track-genealogy decomposition of $E_{\text{dep}}$ vs. Birks quenching loss $\Delta E$ and top microscopic pathways.
- **[`figures/figD3_step_microphysics.png`](figures/figD3_step_microphysics.png)** (`.pdf`) — Step-level $dE/dx$, $q_s$, cumulative kinetic energy $T_{\text{pre}}$ curves, and track-level $q_t(T_0)$ microphysics.
- **[`figures/figD4_neutrino_e_vs_mu_birks.png`](figures/figD4_neutrino_e_vs_mu_birks.png)** (`.pdf`) — Direct comparison of primary $\nu_e$ CC $e^\pm$ vs. $\nu_\mu$ CC $\mu^\pm$ Birks ON/OFF across scopes `(i)`, `(ii-a)`, `(ii-EM)`, `(ii-all)` vs. $E_\nu$, $E_{\text{lep}}$, and $E_{\text{dep}}$.
- **[`figures/figD4_supp_pvt_vs_w_and_gun.png`](figures/figD4_supp_pvt_vs_w_and_gun.png)** (`.pdf`) — Supplementary W vs. PVT, $\nu$ vs. $\bar{\nu}$, $\tau \to e/\mu$, and monoenergetic $e^-/\mu^-$ gun controls.
- **[`figures/figD5_muon_anatomy_and_controls.png`](figures/figD5_muon_anatomy_and_controls.png)** (`.pdf`) — Muon radiative crossover anatomy vs. $E_\mu$, D5 $R_{\text{cut}}/\Delta s_{\max}$ step-limit pilot, and SiPM optical saturation control.

---

## Directory Layout

```text
studies/birks_flavour_genealogy/
├── README.md                  # Study overview, key physics results, and reproduction guide
├── analysis/                  # Merge/validation pipeline and D1–D5 publication plotting scripts
│   ├── merge_and_validate.py
│   ├── plot_style.py
│   └── plot_d{1..5}_*.py
├── condor/                    # CERN HTCondor submission templates, worker wrappers, and ops helpers
│   ├── ops/                   # select_schedd.py, verify_chunks.py
│   ├── submit/                # build, smoke, stageC_nominal_40k, pilot_d5_cut_step, single_gun, merge_and_plot
│   └── wrappers/              # build_pinpoint_worker.sh, run_birks_chunk.sh, run_single_gun.sh, run_merge_and_plot.sh
├── docs/                      # Raw ROOT and merged Parquet/HDF5 data schema specifications
│   ├── birks_output_schema.md
│   └── merged_schema.md
├── figures/                   # Final publication figures (figD1–figD5 + D4_supp, PNG & PDF)
├── reports/
│   ├── birks_flavour_study_report.md   # Full technical report
│   └── tables/                # 31 machine-readable CSV/JSON summary tables (d1_* through d5_*)
└── validation/                # Provenance manifests & automated validation reports (all_passed: true)
    ├── build_manifest.json
    ├── smoke_validation_report.json
    └── validation_report.json
```

---

## Reproducing via CERN HTCondor

Large raw Geant4 ROOT chunk outputs (`~317 MB` across C2–C4) and merged Parquet/ROOT products (`~51 MB`) remain on EOS under `/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study/{sim_outputs,merged}/` and are intentionally excluded from git.

To reproduce from this branch (`study/birks-flavour-genealogy`):

1. **Stage HTCondor scripts on AFS** (HTCondor schedds require AFS/local submission directories, not EOS):
   ```bash
   mkdir -p ~/condor/birks_flavour_study/{ops,submit,wrappers,logs}
   cp -r studies/birks_flavour_genealogy/condor/{ops,submit,wrappers} ~/condor/birks_flavour_study/
   ```
   Update the workspace/EOS paths in `wrappers/*.sh` and `submit/*.sub` if running in a different EOS directory.
2. **Build `pinpoint_birks` on HTCondor** (`LCG_107`, Geant4 `11.3.0`, ROOT `6.34.02`, GCC `11.3.0`):
   ```bash
   cd ~/condor/birks_flavour_study
   condor_submit submit/build_pinpoint.sub
   ```
3. **Run pre-production smoke gate (100 events) and production campaigns** (`PINPOINT_BIRKS_STUDY=1`, `PINPOINT_BIRKS_ONLY_OUTPUT=1`, `PINPOINT_USE_INPUT_Z=1`):
   ```bash
   condor_submit submit/smoke_test.sub
   condor_submit submit/stageC_nominal_40k.sub    # 160 jobs × 250 evts = 40,000 events
   condor_submit submit/pilot_d5_cut_step.sub     # 32 jobs × 125 evts = 4,000 paired sys events
   condor_submit submit/single_gun_sanity.sub     # 22 jobs × 100 evts = 2,200 e-/mu- gun events
   ```
4. **Verify chunks, merge/validate (`V1`–`V4`), and regenerate all tables & `figD1`–`figD5`:**
   ```bash
   python3 ops/verify_chunks.py
   condor_submit submit/merge_and_plot.sub
   ```

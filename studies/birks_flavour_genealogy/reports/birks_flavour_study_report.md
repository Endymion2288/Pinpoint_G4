# FASER/Pinpoint Scintillator Birks Quenching Flavour & Genealogy Study — Final Technical Report

**Date:** 2026-12-11  
**Workspace:** `/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study/`  
**Geant4 Instrumentation:** `pinpoint_birks` (branch `study/birks-flavour-genealogy`, git SHA `2c336c39c9094741728b94446fef67d4ce7e989d`, built cleanly on `LCG_107` / Geant4 `11.3.0` / ROOT `6.34.02` / GCC `11.3.0` from isolated clone of `Pinpoint_G4@157c7ac`)  
**Dataset:** `40,000` paired Stage C GENIE neutrino interactions (`10,000` each of $\nu_e$ CC, $\nu_\mu$ CC, $\nu_\tau$ CC, $\nu$ NC) + `4,000` paired systematic `R_cut` / `MaxStep` pilot events (`6,000` paired rows) + `2,200` monoenergetic $e^-/\mu^-$ sanity-gun events (`46,200` simulated Geant4 events total, $k_B = 0.126\text{ mm/MeV}$ on `G4_PLASTIC_SC_VINYLTOLUENE`).

---

## 1. Executive Summary

This study resolves the three core physics and detector-modeling questions raised by the previous flavour-stratified Birks quenching plot (`scint_audit_study/figures/fig06_stageC_energy_and_eh.png`, Panel c), using a dedicated single-pass, 4-level $O(1)$ Geant4 genealogy instrumentation across all `40,000` Stage C neutrino interactions (verified to $\le 1.66 \times 10^{-13}$ algebraic closure and $\le 0.19\text{ pp}$ median parity with `events_B5.parquet`).

### Question 1 — Why Do $\nu_e$ CC and $\nu_\mu$ CC Differ Dramatically, and Why Does $\nu_\mu$ CC Match Hadrons (`NC_nu`) Despite a Muon Being a MIP?
- **Finite-detector calorimetric containment asymmetry ($\sim 90\%$ of the effect):** Every event obeys the exact convex mixture identity $R_{\text{evt}} = f_{\text{lep}}\,R_L + (1 - f_{\text{lep}})\,R_H$. Once separated by causal primary-vertex ancestry, **all four neutrino flavours share an identical hadronic recoil quenching distribution** (`med R_H` = **`0.8145`** $\nu_e$ CC, **`0.8139`** $\nu_\mu$ CC, **`0.8129`** $\nu_\tau$ CC, **`0.8112`** $\nu$ NC; spread `< 0.33 pp`), AND both primary leptons are lightly quenched (`med R_L` = **`0.9684`** primary $e^\pm$ full tree; **`0.9750`** primary $\mu^\pm$ full tree).
- **The dramatic divergence is purely the leptonic energy share $f_{\text{lep}} \equiv E_{\text{dep}}^L / E_{\text{dep}}^{\text{evt}}$:** Pinpoint+Fortune (`108 × 5 mm W` = $154\,X_0$, $5.4\,\lambda_I$; `96 × 5 mm PVT` $\le 48\text{ cm}$ active thickness) **fully contains the $\nu_e$ CC primary electron EM cascade** ($\langle E_{\text{dep}}^e \rangle = 16.60\text{ GeV}$ out of $27.57\text{ GeV}$, $\sum f_{\text{lep}} = \mathbf{60.23\%}$, median $63.98\%$), lifting event median $R_{\text{evt}}$ to **`0.9250`** ($\sum V/\sum E = \mathbf{0.9154}$). Conversely, the multi-100 GeV $\nu_\mu$ CC primary muon **punches straight out the back of the calorimeter**, leaving a median of only **`80.8 MeV`** (`mean = 228.4 MeV` incl. radiative bursts; $\sum f_{\text{lep}} = \mathbf{1.81\%}$, median **`1.24%`** of $12.63\text{ GeV}$). Consequently, **`98.19%` of $\nu_\mu$ CC scintillator deposited energy and `99.62%` of its Birks energy loss (`1,995` of `2,003 MeV/evt`) IS the hadronic recoil shower**, forcing `med R_evt` = **`0.8216`** ($\sum V/\sum E = \mathbf{0.8414}$) right onto pure hadronic `NC_nu` (**`0.8112`**, $\sum V/\sum E = \mathbf{0.8382}$).
- **Secondary histogram artifact amplified the visual overlap:** The previous `fig06(c)` histogram (`[0.70, 1.00]` with `density=True`) silently clipped **`11.42%`** of `NC_nu` events and **`6.79%`** of `CC_numu` events (`0.84%` `CC_nue`), visually erasing `NC_nu`'s heavier low-$R$ tail (`p16 = 0.720` vs `0.741`) and making `CC_numu` and `NC_nu` appear even closer on `[0.70, 1.00]`.

### Question 2 — What Parent Particles and Reactions Produce Scintillator Energy Deposits ($E_{\text{dep}}$, $E_{\text{Birks}}$) and Quenching Loss ($\Delta E = E_{\text{dep}} - E_{\text{Birks}}$)?
- **Electrons/positrons dominate deposited energy, but nuclear recoils dominate quenching loss:** Across all flavours, $e^\pm$ carry **`86.69%`** (`CC_nue`), **`68.57%`** (`CC_numu`), **`71.67%`** (`CC_nutau`), and **`68.18%`** (`NC_nu`) of $E_{\text{dep}}$ (at `mean_q = 0.970` $e^-$, `0.977` $e^+$), yet account for only **`28.48%`**, **`12.16%`**, **`13.76%`**, and **`11.87%`** of quenching loss $\Delta E$. By contrast, **protons (`q = 0.510`) + light ions $d/t/^3\text{He}/\alpha$ (`q = 0.313`) + heavy ions $Z\ge 3$ (`q = 0.021`, 97.9% quenched!)** carry only **`10.68%` (`CC_nue`) / `24.84%` (`CC_numu`) / `25.41%` (`NC_nu`)** of $E_{\text{dep}}$, **yet generate `70.39%` (`CC_nue`), `86.37%` (`CC_numu`), `84.82%` (`CC_nutau`), and `86.71%` (`NC_nu`) of ALL Birks quenching loss $\Delta E$!**
- **The #1 microscopic reaction driving quenching across EVERY flavour is W-spallation neutrons scattering inside hydrogenous PVT (`n-ind. PVT recoils`, `mean_q = 0.213`):** Only **`13.71%` (`CC_numu`) / `14.05%` (`NC_nu`) / `5.91%` (`CC_nue`)** of $E_{\text{dep}}$, yet **`68.04%` (`CC_numu`), `68.36%` (`NC_nu`), `66.51%` (`CC_nutau`), and `55.19%` (`CC_nue`) of total $\Delta E$**! The single pathway `neutron --[hadElastic @ PVT]--> proton` ($np \to np$) alone causes **`45.28%` (`CC_numu`) / `48.86%` (`NC_nu`) / `35.32%` (`CC_nue`)** of total Birks loss!
- **Two unexpected EM/nuclear insights:** (1) Inside pure EM showers, **`33.24%`** (`42.58%`) of $\Delta E$ originates from sub-$500\text{ keV}$ ($<1\text{ MeV}$) stopping-$e^\pm$ endpoints (predominantly PVT Compton `γ --[compt@PVT]--> e-` at `q = 0.9582` vs W pair conversion `γ --[conv@W]--> e±` at `q = 0.9769`, also explaining why $e^+$ quenches `0.73 pp` less than $e^-$); (2) **giant-dipole-resonance photonuclear neutrons** spawned inside Tungsten by primary $\nu_e$ CC electron showers (`CCLepton: neutron --[hadElastic@PVT]--> proton`, Rank #10 $\Delta E$ pathway in `CC_nue`, `q = 0.161`) add **`+80.5 MeV/evt` (`+17.7%`)** extra Birks loss on top of pure EM (`454.3 -> 534.8 MeV/evt`, lowering `R_e` from `0.9724` to `0.9678`).

### Question 3 — How Do Birks ON vs OFF Compare Specifically for Primary Neutrino-Produced Electrons vs Muons in the Scintillator?
- **Canonical Scope `(ii-EM)` (Primary CC Lepton + Full EM Descendant Tree, excluding nuclear spallation & delayed decays):**
  - **Primary $e^\pm$ (`CC_nue`, `99.35%` active):** `med E_dep = 10.87 GeV` (`mean = 16.45 GeV`), **`med R = 0.97233` `[0.9721, 0.9728]`**, **$\overline{R} = \sum V/\sum E = \mathbf{0.97238}$ (`2.762%` quenched)**, **`med ΔE = 300.4 MeV` (`mean = 454.3 MeV`)** — **energy-scale-invariant to 4 decimal places (`0.97237 -> 0.97237`) from `10 GeV` to `3.3 TeV`**, while $\Delta E$ grows linearly from `20.0 MeV` to `3,055 MeV`.
  - **Primary $\mu^\pm$ (`CC_numu`, `98.89%` active):** `med E_dep = 80.39 MeV` (`mean = 224.1 MeV`), **`med R = 0.97510` `[0.9733, 0.9766]`**, **$\overline{R} = \mathbf{0.97328}$ (`2.672%` quenched)**, **`med ΔE = 1.97 MeV` (`mean = 5.99 MeV`)**.
- **Scope contrast & radiative crossover at $E_{\mu,c}(\text{W}) \approx 160\text{ GeV}$:**
  - Strictly direct track Scope `(i)` is an **unphysical `3.44 MeV` (`0.021%`) pre-brem stub** for primary $e^\pm$ (`R = 0.9784`, underestimating $\Delta E$ by **$6{,}000\times$**), whereas for primary $\mu^\pm$ it measures flat restricted MIP ionization (`40.35 MeV`, $\overline{R} = \mathbf{0.97815}$, `2.185%` quenched). Adding `muIoni` $\delta$-rays `(ii-a)` yields `62.23 MeV` at $\overline{R} = \mathbf{0.97559}$.
  - Above the muon critical energy in Tungsten ($E_{\mu,c}(\text{W}) \approx 160\text{ GeV}$), radiative `muPairProd + muBrems` EM sub-showers grow from **`3.7%`** (`10–30 GeV`) $\to$ **`53.5%`** (`160–350 GeV`) $\to$ **`90.3%`** (`>1.4 TeV`, `mean E_dep = 966 MeV`), pulling $\overline{R}_{\mu,\text{ii-EM}}$ smoothly from **`0.9759`** down to **`0.97252`** — **converging asymptotically onto the electron EM-shower value `0.97238`** (and matching $e^\pm$ identically at matched $E_{\text{dep},S} > 300\text{ MeV}$).
  - Including `muonNuclear` in `(ii-all)` pulls calorimetric $\overline{R}_{\mu,\text{ii-all}}$ down further to **`0.96655`** (`mean ΔE = 7.64 MeV`, `+1.65 MeV` from just `4.3 MeV` of `muonNuclear` spallation).
- **Controls & systematics:** W vs PVT vertices, $\nu$ vs $\bar{\nu}$, $\tau \to e/\mu$ daughters, and monoenergetic $e^-/\mu^-$ guns all close within `< 0.05 pp`. Under the D5 fine cut/step pilot ($R_{\text{cut}} = 0.05\text{ mm} + \Delta s_{\max} = 0.2\text{ mm}$), canonical `(ii-EM)` shifts identically for $e$ (`-0.48 pp`) and $\mu$ (`-0.44 pp`), keeping $\overline{R}_\mu - \overline{R}_e$ invariant to **`0.04 pp`** (while `(i Direct)` $\mu$ shifts opposite in sign, `+0.19 pp`, under $R_{\text{cut}} = 0.05\text{ mm}$). Unsaturated linear PE reproduces pure Birks $\sum V/\sum E$ to `0.01 pp`, whereas 14,400-cell SiPM saturation clips `96.25%` of `CC_nue` events ($\sum\text{PE}_{\text{sat}}/\sum\text{PE}_{\text{raw}} = 0.192$ vs `0.361` `CC_numu`), confirming why pure `visEdep/edep` must never be conflated with saturated `nPE`.

---

## 2. Experimental Setup, Geant4 Instrumentation & Validation Methodology

### 2.1 Detector Geometry & Simulation Baseline
- **Pinpoint + Fortune (`macros/geom.mac`):** `108 × 5 mm` Tungsten absorber plates (`540 mm` W = **$154\,X_0$, $5.4\,\lambda_I$**) interleaved with `96 × 5 mm` PVT scintillator panels (`G4_PLASTIC_SC_VINYLTOLUENE`, $k_B = 0.126\text{ mm/MeV}$, `480 mm` max active PVT; `12` vertical panels in Pinpoint + `42 V + 42 H` panels in Fortune), `15` silicon pixel layers, and the downstream FASER spectrometer (`Sm2Co17` magnets + `0.57 T` $B_x$ + `3` Si trackers).
- **Physics List & Inputs:** `FTFP_BERT+PY8DK` (Geant4 `11.3.0`, Pythia `8.313` external decayer for $\tau$/charm/$B$, stock default range cut $R_{\text{cut}} = 0.7\text{ mm}$), run with `PINPOINT_USE_INPUT_Z=1` on the canonical stratified GENIE slices `/eos/home-x/xcheng/FASER/Pinpoint/scint_audit_study/manifests/genie_slices/stageC_{CC_nue,CC_numu,CC_nutau,NC_nu}.gfaser.root` (`10,000` events each, joined to `stage_inputs_index.parquet`).
- **Zero-Pollution Repository Isolation:** `/eos/home-x/xcheng/FASER/Pinpoint/Pinpoint_G4` (HEAD `157c7ac`) remained **100% read-only and unmodified** (`git status` verified clean). All instrumentation was implemented in an independent standalone clone at `/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study/src/Pinpoint_G4` (branch `study/birks-flavour-genealogy`, exported to `patches/0001_birks_flavour_genealogy.patch`, `142 KB`).

### 2.2 Four-Level $O(1)$ Geant4 Genealogy & Single-Pass Birks Instrumentation
To eliminate the 4 ancestry bugs discovered in `Pinpoint_G4@157c7ac` (dead `fromMuon`, `PostUserTrackingAction` attachment after primary stepping, unguarded `|| parentID==0` fallback, and untagged muon EM descendants) and avoid the `178.15 GiB` disk footprint of raw step dumps (`C_STEP`), we engineered a native C++ single-pass collector (`BirksStudyCollector` + `BirksGenealogyTable` + `PrimaryParticleInfo`):

1. **Exact Primary-Lepton Truth (`GFaserGenerator` + `PrimaryParticleInfo`):**
   - Verified directly across **all `40,000 / 40,000` Stage C `gFaser` events (`100.000%`)**: the condition `status[j] == 1 && pdgc[j] == fspl && firstMother[j] == 0 && pdgc[0] == neu` uniquely identifies the weak-vertex outgoing lepton while excluding all `81` generator-level $\eta/\omega/\phi \to e^+e^- / \mu^+\mu^-$ Dalitz/vector-meson primary leptons (`24` in `CC_nue`, `18` `CC_numu`, `24` `CC_nutau`, `15` `NC_nu`, all having `firstMother != 0`).
   - Attaching `PrimaryParticleInfo` (`G4VUserPrimaryParticleInformation`) directly to each `G4PrimaryParticle` partitions primaries into 4 strictly disjoint classes (`kCCLepton`, `kHadEM`, `kHadNuclear`, `kCharmDecay`) and is 100% immune to the `37` events where a prompt $\gamma$ or recoil W nucleus precedes `fspl` (`trackID != 1`) or skipped GENIE pseudo-PDGs (`2000000101`).
2. **4-Level $O(1)$ Track Genealogy (`PreUserTrackingAction`):**
   - Populates a flat `40 B/track` contiguous `std::vector<TrackGenealogyEntry>` indexed by `trackID` (and updates `TrackInformation` **before Step 1** with suspend/resume idempotency guard), using a pointer-keyed `ProcID` cache (`25` Geant4 11.3.0 processes verified against LCG_107 headers, including exact `"muonNuclear"` rather than `"muNuclear"`, plus an `unknown_procs` audit tree).
   - **Level 1:** Immediate ionizing step (`step_pdg`, `edep`, `vis_edep`, `niel`, `step_len`, `kin_e_pre`, `t_dep`).
   - **Level 2:** Immediate parent & birth reaction (`parent_pdg`, `creator_proc_id`, `birth_mat_id`).
   - **Level 3:** Exact `cascade_root` recursion (inheriting `(root_pdg, root_proc, root_mat)` iff `IsEM(parent) && IsEM(track) && IsEMProc(creator)`, else resetting to `(parent.pdg, creator_proc, birth_mat)`) + `first_lepton_proc` + `tau_decay_branch` (`e`, `mu`, `had_em`, `had_nuc`).
   - **Level 4:** Primary neutrino-vertex ancestry (`CCLepton`, `HadEM`, `HadNuclear`, `CharmDecay`).
3. **Single-Pass Paired Birks ON/OFF & Compact C++ Outputs (`PINPOINT_BIRKS_STUDY=1`, `PINPOINT_BIRKS_ONLY_OUTPUT=1`):**
   - Evaluates **Birks OFF** (`edep = step->GetTotalEnergyDeposit()`) and **Birks ON** (`visEdep = G4EmSaturation::VisibleEnergyDepositionAtAStep(step)` at $k_B = 0.126\text{ mm/MeV}$) on the **exact same step** (zero RNG divergence, zero global `G4UniformRand` calls).
   - Neutral hadrons (`PDGCharge == 0 && PDG != 22`) are recorded strictly in diagnostic counter `edep_neutral_n_mev` before the `ScintSD` filter (never fed to `G4EmSaturation`). Accepted steps split `q != 0` (`edep_charged_mev`, exact `events_B5.parquet` `neutral_mode=0` parity) from `PDG == 22` (`edep_gamma_mev`, `157c7ac` `neutral_mode=1` parity) and prompt (`t_dep <= 100 ns`) from delayed (`> 100 ns`), while still executing `ScintSD` Philox4x32-10 digitization for `sum_pe_{raw,sat}` and `n_bars_sat98`.
   - Produces four compact outputs per chunk (`~1.5 MB/chunk` $\implies$ **`253 MB` total for all `40,000` events**, a **`720×` storage reduction** vs `178.15 GiB` `C_STEP`): `birks_events` (`120` scalars/event), `genealogy_budget` (exact 34-bit packed 10-tuple sparse accumulator), `BirksHists/` (`11` species/origin channels × `10` flow-inclusive `TH1D`/`TH2D` incl. individual track-level $q_t$ vs $T_{0,t}$), and `unknown_procs` / `birks_dict` / `sim_meta`.
   - For the D5 systematic pilot, `G4StepLimiterPhysics` + `G4UserLimits` on `ScintillatorVertLV`/`HorizLV` are registered **if and only if** `PINPOINT_SCINT_MAX_STEP_MM > 0`, leaving nominal transport untouched.

### 2.3 HTCondor Production Campaigns & Automated Validation (`V1`–`V4`, `C3`, `C4`)
All builds, simulations, merges, and plotting executed strictly on CERN HTCondor (`bigbird20.cern.ch`, `AlmaLinux9`, `LCG_107`, submitted exclusively from AFS `~/condor/birks_flavour_study/`):

| Campaign | Jobs | Events | Purpose & Configuration | Status & Storage |
|---|---:|---:|---|---|
| **C0: Build** | 1 | 2 (self-test) | `pinpoint_birks` Release build (`4 CPU, 6 GB, 66.6 s`) + 2-evt closure test | **PASS** (`793 KB` binary, SHA256 `c129e2c7...`) |
| **C1: Smoke Gate** | 4 | 100 | `25`/flavour pre-production closure & zero-unknown-proc gate | **PASS** (`all_passed: true`, `3.18 s` merge) |
| **C2: Stage C Nominal** | 160 | 40,000 | `4 flavours × 40 chunks × 250 evts`, nominal `R_cut=0.7 mm`, no step cap | **160/160 PASS** (`253 MB` raw $\to$ `46 MB` merged) |
| **C3: D5 Cut/Step Pilot** | 32 | 4,000 | `entries 0..499`/flavour (`4×4×125 × 2 sys`: `R_cut=0.05 mm` and `+Δs_max=0.2 mm`) paired vs C2 `0..499` (`6,000` paired rows) | **32/32 PASS** (`47 MB` raw $\to$ `3.9 MB` Parquet) |
| **C4: Single-Particle Guns** | 22 | 2,200 | Monoenergetic $e^-/\mu^-$ at `10, 50, 160, 500, 1000, 2000 GeV` from mid-W, nominal & fine (`0.05 mm + 0.2 mm`) | **22/22 PASS** (`17 MB` raw $\to$ `1.1 MB` Parquet) |
| **C5: Merge, Validate & Plot** | 1 | All 46,200 | `4 CPU, 12 GB`: `merge_and_validate.py` (`81.9 s`) + D1–D5 figures (`158 s` total) | **PASS** (`all_passed: true`, `0 B` stderr) |

**Automated Validation Results (`merged/validation_report.json` — `all_passed: true`):**
- **V1 (Completeness):** `40,000 / 40,000` unique events (`10,000`/flavour), `0` duplicates, `0` NaN/Inf across all `119` non-`W_true` simulation columns, all `stage_inputs_index` numeric columns, and `genealogy_budget`; `total_vis_overshoot_steps = 0`; `sim_meta_nominal_ok = true`. Exactly `8/40,000` events (`CC_nue:7950`, `CC_numu:499,4815`, `CC_nutau:3550,4742,8037`, `NC_nu:1889,9036`, plus `2` corresponding pilot rows for `CC_numu:499`) carry `W_true = NaN`, verified directly in the upstream GENIE `stageC_*.gfaser.root` inputs (`W_true` is unused in all Birks calculations).
- **V2 (`events_B5.parquet` Parity):** Event-median quenching ratios (`edep_charged > 10 MeV`) match `events_B5.parquet` to **`0.0003–0.0019`** (`CC_nue`: `0.92503` vs `0.92463`; `CC_numu`: `0.82164` vs `0.82194`; `CC_nutau`: `0.84934` vs `0.84815`; `NC_nu`: `0.81122` vs `0.80931`), total energy sums match to `0.151%` (`edep`) and `0.160%` (`vis`), neutral-neutron excluded energy matches to **`0.033%`** (`4,762.47` vs `4,760.90 GeV`), and neutral-$\gamma$ matches to `0.169%`.
- **V3 (Algebraic Sum-Closure):** Per-event max relative error across all 40,000 events (ancestry sum, step-PDG sum, prompt+delayed, charged+gamma, `lep_proc` sum, $\tau$ branches) is **`<= 1.21 × 10⁻¹³`** (`0` monotonicity or `vis > edep` violations); budget cross-table error **`<= 1.54 × 10⁻¹⁴`** (`0` step count difference); all 10 flow-inclusive `BirksHists` prefixes **`<= 1.66 × 10⁻¹³`**. C3 (`<= 1.52 × 10⁻¹³`) and C4 (`<= 1.86 × 10⁻¹³`) close identically.
- **V4 (Genealogy Hygiene):** Strictly **`0` unknown Geant4 processes** (`0.0 MeV`), `0` NC Dalitz leakage (`10,000/10,000` `NC_nu` have `lep_all_edep == 0.0`), `0` truth/PDG mismatches. Exactly **`1 / 10,000` (`0.01%`)** `CC_numu` event (`slice_entry = 3766`) experienced a rare Geant4 mid-event `EventMustBeAborted` (`GeomNav1002`) before the primary $\mu^-$ (sitting at the bottom of Geant4's LIFO stack) was popped (`lep_track_id = -1`, excluded from active lepton ratios; `0` in `CC_nue` and `CC_nutau`).

---

## 3. Q1: Why $\nu_e$ CC vs $\nu_\mu$ CC Differ Dramatically & Why $\nu_\mu$ CC $\approx$ Hadrons (`figD1`)

**Figure:** [`figures/figD1_flavour_mixture.png`](../figures/figD1_flavour_mixture.png) (`.pdf`) | **Tables:** `d1_flavour_summary.csv`, `d1_mixture_profiles.csv`, `d1_vertex_material_summary.csv`

### 3.1 Exact Sub-Tree Decomposition & Convex Mixture Identity
Partitioning every event's PVT scintillator deposit into its primary weak-lepton causal tree ($L$) and hadronic recoil causal tree ($H = \text{HadEM} + \text{HadNuclear} + \text{CharmDecay}$) gives the exact identity $R_{\text{evt}} = f_{\text{lep}} R_L + (1 - f_{\text{lep}}) R_H$:

| Flavour | Active Evts ($>10\text{ MeV}$) | Mean $E_{\text{dep}}$ [GeV] | Mean $E_{\text{Birks}}$ [GeV] | Mean Loss $\Delta E$ [GeV] | Med $R_{\text{evt}}$ `[p16, p84]` | $\sum V/\sum E$ | $\sum f_{\text{lep}}$ (Med $f_{\text{lep}}$) | Isolated Med $R_L$ ($\sum R_L$) | Isolated Med $R_H$ ($\sum R_H$) | Lepton Share of $\Delta E$ | Clipped $R<0.70$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **$\nu_e$ CC** | 9,964 | **27.57** | 25.23 | **2.332** | **`0.9250`** `[0.855, 0.958]` | **`0.9154`** | **`60.23%`** (`63.98%`) | **`0.9684`** (`0.9678`) | **`0.8145`** (`0.8361`) | **`22.93%`** (`77.07%` had) | `0.84%` |
| **$\nu_\mu$ CC** | 9,944 | **12.63** | 10.62 | **2.003** | **`0.8216`** `[0.741, 0.904]` | **`0.8414`** | **`1.81%`** (`1.24%`) | **`0.9750`** (`0.9665`) | **`0.8139`** (`0.8391`) | **`0.38%`** (**`99.62%` had**) | `6.79%` |
| **$\nu_\tau$ CC** | 9,917 | **16.41** | 14.02 | **2.397** | **`0.8493`** `[0.770, 0.923]` | **`0.8540`** | **`36.65%`** (`28.69%`) | **`0.9393`** (`0.8877`) | **`0.8129`** (`0.8344`) | **`28.18%`** (`71.82%` had) | `3.60%` |
| **$\nu$ NC** | 9,919 | **11.66** | 9.78 | **1.886** | **`0.8112`** `[0.720, 0.900]` | **`0.8382`** | **`0.00%`** (`0.00%`) | — | **`0.8112`** (`0.8382`) | **`0.00%`** (`100.00%` had) | **`11.42%`** |

### 3.2 Key Physical Conclusions from `figD1`
1. **Universal hadronic recoil quenching (`figD1 a`):** Dotted curves of the isolated hadronic trees $R_H$ in `CC_nue` (`0.8145`) and `CC_numu` (`0.8139`) collapse identically onto pure hadronic `NC_nu` (`0.8112`), proving the hadronic recoil physics is flavour-blind to `< 0.33 pp`.
2. **Containment asymmetry drives the entire gap (`figD1 b, c`):** In `CC_nue`, $154\,X_0$ of Tungsten completely absorbs the primary $e^\pm$ shower ($\langle E_{\text{dep}}^e \rangle = 16.60\text{ GeV}$), giving $f_{\text{lep}}$ spanning `[0.1, 0.96]` linearly with $(1 - y_{\text{true}})$ and piling low-$y$ events sharply against $R_L \approx 0.968$. In `CC_numu`, the penetrating MIP muon escapes out the downstream face, leaving `med = 80.8 MeV` (`1.24%` median share, `1.81%` energy-weighted share), so `CC_numu` populates the extreme left edge $f_{\text{lep}} < 0.05$ where $R_{\text{evt}} \approx R_H$ (and only very low-$y$ events with $E_{\text{had}} \lesssim 200\text{ MeV}$ produce the tiny MIP spike at $R \approx 0.975$).
3. **$\nu$ vs $\bar{\nu}$ helicity confirmation (`figD1 b`):** Antineutrino CC DIS carries $(1 - y)^2$ suppression of high-$y$ hadronic transfer, raising $\langle f_{\text{lep}} \rangle$ from `55.0%` ($\nu_e$) to **`66.2%`** ($\bar{\nu}_e$) and from `4.4%` ($\nu_\mu$) to **`7.7%`** ($\bar{\nu}_\mu$).
4. **Low-$W$ selection dip in `CC_numu` at $f_{\text{lep}} \approx 0.15$ (`figD1 c`):** Because $E_{\text{dep}}^\mu \sim 50\text{--}80\text{ MeV}$, `CC_numu` can only achieve $f_{\text{lep}} \in [0.10, 0.30]$ in low-recoil QE/RES events ($E_{\text{dep}}^H \sim 200\text{--}500\text{ MeV}$) that are depleted in $\pi^0 \to \gamma\gamma$ EM energy, lowering their hadronic $R_H$ to `~0.74` and creating the clean dip to `0.779` before rising back onto $R_L = 0.975$ as $f_{\text{lep}} \to 1$.
5. **Target material (`W` vs `PVT`) & longitudinal $Z_{\text{vtx}}$ neutron-leakage filtration (`figD1 d`):** Integrated over depth, `W`-vertex (`92.7%`) and `PVT`-vertex (`3.9%`) events agree within `< 0.4 pp` (`CC_nue`: `0.9253` vs `0.9264`; `CC_numu`: `0.8217` vs `0.8254`; `NC_nu`: `0.8117` vs `0.8143`). Along $Z_{\text{vtx}}$ from upstream (`-2982 mm`) to downstream (`-1815 mm`), median $R_{\text{evt}}$ rises by **`+5 to +9 pp`** even in pure hadronic `NC_nu` (`0.783 -> 0.872`) because compact $\pi^0$ EM cores (`3–10 X_0`) remain contained while penetrating multi-$\lambda_I$ spallation neutrons leak out the rear of Fortune!

---

## 4. Q2: Parent-Particle & Reaction Genealogy of Scintillator Deposits (`figD2` & `figD3`)

**Figures:** [`figures/figD2_genealogy_budget.png`](../figures/figD2_genealogy_budget.png), [`figures/figD3_step_microphysics.png`](../figures/figD3_step_microphysics.png) | **Tables:** `d2_level{1,2,3,4}_*.csv`, `d2_top25_pathways_*.csv`, `d3_channel_summary.csv`, `d3_neutral_niel_audit.csv`

### 4.1 Level-1 Immediate Stepping Species (`d2_level1_step_pdg.csv`)

| Stepping Species (`step_pdg`) | Mean $q_s$ | `CC_nue` $E_{\text{dep}}$ / $\Delta E$ [%] | `CC_numu` $E_{\text{dep}}$ / $\Delta E$ [%] | `CC_nutau` $E_{\text{dep}}$ / $\Delta E$ [%] | `NC_nu` $E_{\text{dep}}$ / $\Delta E$ [%] |
|---|---:|---:|---:|---:|---:|
| **$e^-$ (`+11`)** | `0.9698` | `58.98` / `20.92` | `47.47` / `9.09` | `49.38` / `10.23` | `47.21` / `8.87` |
| **$e^+$ (`-11`)** | `0.9769` | `27.71` / `7.57` | `21.10` / `3.08` | `22.29` / `3.53` | `20.97` / `3.00` |
| **$\mu^\pm$ (`±13`)** | `0.953` (`ν_μ`) / `0.873` (NC) | `0.05` / `0.07` | `0.43` / `0.13` | `0.14` / `0.09` | `0.11` / `0.08` |
| **$\pi^\pm / K^\pm$** | `0.9658` | `2.58` / `1.04` | `6.14` / `1.32` | `5.66` / `1.32` | `6.28` / `1.33` |
| **Proton (`2212`)** | **`0.5097`** | `8.63` / **`50.51`** | `20.15` / **`62.19`** | `18.24` / **`61.00`** | `20.61` / **`62.45`** |
| **Light ions ($d,t,{}^3\text{He},\alpha$)** | **`0.3108`** | `1.16` / **`9.55`** | `2.60` / **`11.27`** | `2.38` / **`11.17`** | `2.66` / **`11.30`** |
| **Heavy ions ($Z \ge 3$, $^{12}\text{C}$)** | **`0.0211`** | `0.89` / **`10.33`** | `2.09` / **`12.91`** | `1.89` / **`12.65`** | `2.14` / **`12.96`** |
| **$\gamma$ (local PE) + Other** | `0.231` ($\gamma$) | `0.01` / `0.02` | `0.02` / `0.01` | `0.03` / `0.01` | `0.02` / `0.01` |
| **Subtotal: $p$ + Light + Heavy Ions** | — | **`10.68` / `70.39`** | **`24.84` / `86.37`** | **`22.51` / `84.82`** | **`25.41` / `86.71`** |

### 4.2 Level-2/3 Microscopic Reactions & Top Quenching Pathways (`d2_level3_root_mat.csv`, `d2_top25_pathways_*.csv`)
Across ALL four flavours, **W-spallation neutrons scattering inside hydrogenous PVT (`n-ind. PVT recoils`, `mean_q = 0.213`)** generate **`55.19%` (`CC_nue`), `68.04%` (`CC_numu`), `66.51%` (`CC_nutau`), and `68.36%` (`NC_nu`) of total quenching loss $\Delta E$** from just `5.91%–14.05%` of $E_{\text{dep}}$. Adding W-born hadrons/ions (`10.1%–12.9%` of $\Delta E$, `q = 0.862`) and PVT-born non-neutron hadrons (`5.2%–6.6%` of $\Delta E$, `q = 0.676`) accounts for `>85%` of hadronic Birks loss.

**Top Individual Full-Genealogy Pathways Ranked by Quenching Loss $\Delta E$ (`CC_numu` vs `CC_nue`):**

| Rank | Pathway (`Ancestry | root -> parent --[proc @ birth_mat]--> step_pdg`) | Mean $q$ | `CC_numu` $E_{\text{dep}}$ [%] | `CC_numu` $\Delta E$ [%] | `CC_nue` $E_{\text{dep}}$ [%] | `CC_nue` $\Delta E$ [%] |
|---:|---|---:|---:|---:|---:|---:|
| 1 | `HadNuclear | neutron --[hadElastic @ PVT]--> proton` ($np \to np$) | **`0.2400`** | `9.45%` | **`45.28%`** | `3.93%` | **`35.32%`** |
| 2 | `HadNuclear | neutron --[hadElastic @ PVT]--> heavy_ion` ($n{}^{12}\text{C}$) | **`0.0241`** | `1.27%` | **`7.80%`** | `0.53%` | **`6.09%`** |
| 3 | `HadNuclear | neutron --[neutronInelastic @ PVT]--> light_ion` ($^{12}\text{C}(n,\alpha)$) | **`0.1075`** | `0.90%` | **`5.06%`** | `0.38%` | **`3.96%`** |
| 4 | `HadNuclear | pi± --[pionInelastic @ W]--> proton` (W-born $p$) | `0.8139` | `4.22%` | `4.95%` | `1.76%` | `3.87%` |
| 5 | `HadNuclear | neutron --[neutronInelastic @ PVT]--> heavy_ion` | **`0.0117`** | `0.54%` | `3.38%` | `0.23%` | `2.64%` |
| 6 | `CharmDecay | neutron --[hadElastic @ PVT]--> proton` | `0.2387` | `0.69%` | `3.31%` | `0.26%` | `2.33%` |
| 7 | `CCLepton | e- root -> gamma --[conv @ W]--> e+ / e-` (sum $e^++e^-$) | `0.9769` | — | — | `23.54%` | `6.42%` |
| 8 | `CCLepton | e- root -> gamma --[compt @ PVT]--> e-` | `0.9582` | — | — | `5.64%` | `2.79%` |
| 9 | **`CCLepton | neutron --[hadElastic @ PVT]--> proton`** *(photonuclear in $e$ shower!)* | **`0.1612`** | — | — | `0.21%` | **`2.13%`** |
| 10 | `HadEM/HadNuc | pi0/eta(Decay@W) -> gamma --[conv @ W]--> e±` (4 lines) | `0.9769` | `31.50%` | `4.58%` | — | — |

### 4.3 Step Microphysics, Stopping-$e^\pm$ Tail, Delayed Hits & Neutral/NIEL Audit (`figD3`)
- **Exact Analytic Birks Law & Sub-$500\text{ keV}$ Stopping-$e^\pm$ Tail (`figD3 a, b, c`):** Step-level $E_{\text{dep}}$-weighted $\langle q_s \rangle_E$ tracks $1/(1 + k_B S_{\text{eff}})$ across 5 decades of $S_{\text{eff}} \in [10^{-2}, 10^3]\text{ MeV/mm}$. In EM showers (`e_prim_e`, `e_had_pi0`, `e_prim_mu`), **`33.2%–34.1%` of total quenching loss $\Delta E$ occurs at $E_{\text{kin,pre}} < 500\text{ keV}$** (`42.6%–43.8%` below `1 MeV`), compared to **`0.0002%`** for direct primary muons (`mu_prim`). This soft stopping-$e^-$ tail also explains why `γ --[compt @ PVT]--> e-` (`q = 0.9582`) quenches `1.87 pp` more than `γ --[conv @ W]--> e±` (`q = 0.9769`) and why **$e^+$ quenches `0.73 pp` less than $e^-$** (`0.9769` vs `0.9696`: Compton/photoelectric knock-ons produce exclusively sub-MeV $e^-$, whereas $e^+$ are born at higher energy via `conv` and annihilate into $\gamma\gamma$).
- **Prompt ($\le 100\text{ ns}$) vs Delayed ($> 100\text{ ns}$) (`d2_level4_ancestry_time.csv`):** Delayed hits (thermal $2.22\text{ MeV}$ `nCapture` Compton $e^-$ and Michel $e^\pm$) represent only `0.86%` (`CC_nue`), `1.96%` (`CC_numu`), `1.74%` (`CC_nutau`), and `2.00%` (`NC_nu`) of $E_{\text{dep}}$ and `< 0.47%` of $\Delta E$ (`mean_q = 0.963`).
- **Neutral & NIEL Audit (`d3_neutral_niel_audit.csv`, `figD3 a, d`):** Included neutral $\gamma$ local photoelectric relaxation (`PDG == 22`) is `0.00055%–0.00069%` of $E_{\text{all}}$ at `mean_q = 0.2308` (appearing as the constant-$q$ CSDA band at `0.23` in `figD3 a`); NIEL is `< 0.00016%` (`6.6e-5%–1.6e-4%`); excluded `FTFP_BERT` neutral-neutron local deposits (`PDG == 2112`) equal `0.41%` (`CC_nue`), `0.92%` (`CC_numu`), `0.83%` (`CC_nutau`), and `0.95%` (`NC_nu`) of $E_{\text{all}}$, matching `events_B5.parquet` to `0.033%`.

---

## 5. Q3: Birks ON vs OFF for Primary Neutrino-Produced Electrons vs Muons (`figD4`, `figD4_supp`, `figD5`)

**Figures:** [`figures/figD4_neutrino_e_vs_mu_birks.png`](../figures/figD4_neutrino_e_vs_mu_birks.png), [`figures/figD4_supp_pvt_vs_w_and_gun.png`](../figures/figD4_supp_pvt_vs_w_and_gun.png), [`figures/figD5_muon_anatomy_and_controls.png`](../figures/figD5_muon_anatomy_and_controls.png) | **Tables:** `d4_*.csv`, `d5_*.csv`

### 5.1 Complete Scope Comparison: `(i)` Direct vs `(ii-a)` Direct+$\delta$ vs `(ii-EM)` Canonical vs `(ii-all)` Full Tree

| Primary Neutrino Lepton & Scope | Active Frac ($>0.1\text{ MeV}$) | Med $E_{\text{dep}}$ [MeV] | Mean $E_{\text{dep}}$ [MeV] | Event Med $R$ `[p16, p84]` | Calorimetric $\overline{R} = \sum V/\sum E$ | Quench Loss $1-\overline{R}$ | Med $\Delta E$ [MeV] | Mean $\Delta E$ [MeV] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Prim. $e^\pm$ `(ii-EM)` [Canonical]** | `99.35%` | **10,872** | **16,449** | **`0.97233`** `[0.9721, 0.9728]` | **`0.97238`** | **`2.762%`** | **300.4** | **454.3** |
| Prim. $e^\pm$ `(ii-all)` (+photonuclear) | `99.39%` | 10,971 | 16,602 | `0.96840` `[0.9659, 0.9704]` | `0.96779` | `3.221%` | 352.9 | 534.8 |
| Prim. $e^\pm$ `(ii-a)` (Direct + `eIoni`) | `97.82%` | 3.97 | 4.53 | `0.97684` `[0.9742, 0.9793]` | `0.97606` | `2.394%` | 0.092 | 0.108 |
| Prim. $e^\pm$ `(i Direct)` *(Unphysical stub)* | `97.70%` | **3.37** | **3.44** | `0.97839` `[0.9764, 0.9799]` | `0.97799` | `2.201%` | **0.072** | **0.076** |
| **Prim. $\mu^\pm$ `(ii-EM)` [Canonical]** | `98.89%` | **80.39** | **224.1** | **`0.97510`** `[0.9733, 0.9766]` | **`0.97328`** | **`2.672%`** | **1.971** | **5.988** |
| Prim. $\mu^\pm$ `(ii-all)` (+`muonNuclear`) | `98.90%` | 80.75 | 228.4 | `0.97498` `[0.9718, 0.9766]` | `0.96655` | `3.345%` | 2.033 | 7.642 |
| Prim. $\mu^\pm$ `(ii-a)` (Direct + `muIoni` $\delta$) | `98.77%` | 54.15 | 62.23 | `0.97617` `[0.9751, 0.9771]` | `0.97559` | `2.441%` | 1.292 | 1.519 |
| Prim. $\mu^\pm$ `(i Direct)` (Restricted MIP) | `98.56%` | **40.46** | **40.35** | **`0.97819`** `[0.9776, 0.9787]` | **`0.97815`** | **`2.185%`** | **0.880** | **0.882** |

### 5.2 Energy Dependence, Muon Radiative Crossover & Convergence (`figD4`, `figD5 a`)
- **Primary $e^\pm$ `(ii-EM)` scale invariance (`d4_vs_Elep.csv`):** From `10–25 GeV` to `2.0–5.5 TeV`, $\overline{R}_e$ is **constant to 4 decimal places (`0.97237 -> 0.97237`)**, while absolute quenching loss $\Delta E$ scales linearly by $150\times$ (`20.0 MeV` $\to$ `3,055 MeV`). By contrast, Scope `(i)` captures only a `3.44 MeV` pre-bremsstrahlung stub (`~3.4` PVT panels) and underestimates true electron quenching loss by **`6,000×`**.
- **Primary $\mu^\pm$ radiative crossover at $E_{\mu,c}(\text{W}) \approx 160\text{ GeV}$ (`d5_muon_proc_vs_Emu.csv`, `figD5 a`):**

| $E_\mu^{\text{true}}$ Bin [GeV] | $N_{\text{evt}}$ | Mean $E_{\text{dep}}^{\mu,\text{all}}$ [MeV] | `DIRECT` [%] | `muIoni` (W+PVT) [%] | `muPairProd` [%] | `muBrems` [%] | `muonNuclear` [%] | Radiative (`Pair+Brem`) | $\overline{R}_{\mu,\text{ii-EM}}$ | $\overline{R}_{\mu,\text{ii-all}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10–30` | 624 | 53.7 | `70.6%` | `25.4%` | `3.2%` | `0.5%` | `0.33%` | **`3.7%`** | `0.9759` | `0.9734` |
| `30–70` | 1,125 | 71.4 | `57.8%` | `26.1%` | `10.0%` | `5.5%` | `0.54%` | **`15.5%`** | `0.9753` | `0.9720` |
| `70–160` | 1,762 | 96.6 | `41.8%` | `22.3%` | `19.0%` | `14.6%` | `2.34%` | **`33.6%`** | `0.9745` | `0.9665` |
| **`160–350`** | 2,220 | 133.0 | `30.3%` | `15.8%` | `34.3%` | `19.2%` | `0.33%` | **`53.5%`** | `0.9739` | `0.9704` |
| `350–700` | 2,004 | 249.5 | `16.5%` | `10.9%` | `44.2%` | `28.2%` | `0.20%` | **`72.4%`** | `0.9732` | `0.9688` |
| `700–1400` | 1,436 | 470.9 | `8.8%` | `5.0%` | `49.8%` | `35.2%` | `1.26%` | **`85.0%`** | `0.9729` | `0.9659` |
| `>1400` | 535 | 966.0 | `4.3%` | `2.9%` | `47.4%` | `42.8%` | `2.55%` | **`90.3%`** | **`0.9726`** | `0.9616` |

- Above $160\text{ GeV}$, radiative `muPairProd + muBrems` EM sub-showers exceed $50\%$ of muon energy deposition and pull $\overline{R}_{\mu,\text{ii-EM}}$ smoothly from `0.9759` down to **`0.97252`** (`>2 TeV`), converging onto `Prim. e± (ii-EM)` (`0.97238`). At matched deposited scintillator energy $E_{\text{dep},S} > 300\text{ MeV}$ (`figD4 c`), radiative muons and primary electrons are indistinguishable (`0.9725` vs `0.9724`). Notice that event-median $R_{\mu,\text{ii-EM}}$ stays slightly higher (`0.9751` vs $\overline{R} = 0.9733$) because rare multi-GeV radiative bursts weight heavily in $\sum V / \sum E$.

### 5.3 Robustness Controls, Secondary Muons, D5 Cut/Step Pilot & SiPM Saturation (`figD4_supp`, `figD5 b–d`)
1. **Vertex material, charge/helicity, $\tau \to e/\mu$, and single-particle guns (`figD4 d`, `figD4_supp a–d`):**
   - `W` vs `PVT` vertex: `e (ii-EM)` `0.9724` vs `0.9724`; `μ (ii-EM)` `0.9733` vs `0.9728` (lineage separation cleanly removes target breakup inside the PVT vertex bar!).
   - $\nu$ vs $\bar{\nu}$: `e-` `0.9724` vs `e+` `0.9724` (`annihil` is `0.002%` of $E_{\text{dep}}$); `μ-` `0.9733` vs `μ+` `0.9733`. Changing $E_{\min}$ from `0.1` to `0.5 MeV` shifts medians by `<= 0.0001 pp`.
   - $\tau \to e\nu\bar\nu$ (`ii-all` med `0.9684`) and $\tau \to \mu\nu\bar\nu$ (`med 0.975`) match primary $\nu_e$/$\nu_\mu$ leptons.
   - Monoenergetic $e^-/\mu^-$ guns (`d4_gun_summary.csv`, `10–2000 GeV`, nominal): `e- (ii-EM)` $\overline{R} = \mathbf{0.97234\text{--}0.97240}$; `μ- (ii-EM)` bends from **`0.97592`** (`10 GeV`) $\to$ **`0.97452`** (`160 GeV`) $\to$ **`0.97272`** (`2000 GeV`), closing with neutrino-produced leptons to **`< 0.02 pp`**!
2. **Primary CC $\mu^\pm$ vs Secondary Hadronic $\pi/K \to \mu^\pm$ (`figD5 b`, `d5_prim_vs_sec_muon.csv`):**
   - Primary CC $\mu^\pm$ (`i Direct`) has `0.01%` of events below $R = 0.85$ (`med = 0.9782`). Secondary hadronic-decay muons (`sec_mu_dir`, $N=22,968$) have **`47.4%` with $R < 0.85$** (`med = 0.8596`, sharp spike at `R ≈ 0.67–0.68` from stopping $4.12\text{ MeV}$ $\pi^+ \to \mu^+$ surface muons; `81.1%` of `mu_sec` $\Delta E$ occurs below `10 MeV` vs `0.0%` for `mu_prim`), confirming why immediate `|step_pdg| == 13` selection must never substitute for primary-vertex ancestry!
3. **D5 Range-Cut & Max-Step Systematic Pilot (`figD5 c`, `d5_pilot_cut_step.csv`, 500 paired evts/flavour):**
   - Lowering $R_{\text{cut}}: 0.7 \to 0.05\text{ mm}$ (`D5_cut005`): canonical `(ii-EM)` shifts by only **`-0.20 pp` ($e$) / `-0.16 pp` ($\mu$)**; adding `MaxAllowedStep = 0.2 mm` (`D5_cut005_step02`) brings total shift to **`-0.48 pp` ($e$) / `-0.44 pp` ($\mu$)**, keeping the differential $e$–$\mu$ quenching difference $\overline{R}_\mu - \overline{R}_e$ invariant to **`0.04 pp`**!
   - By contrast, restricted `Prim. μ± (i Direct)` shifts **opposite in sign (`+0.19 pp`)** under `D5_cut005` because spawning `55–270 keV` $\delta$-rays explicitly removes energy from the muon's own track (lowering direct $dE/dx$ while adding high-endpoint-$dE/dx$ $\delta$-ray tracks into `(ii-a)`/`(ii-EM)`).
   - **Kinematic explanation of `Protons (spdg_p)` `-1.75 pp` shift (`0.5083 -> 0.4908`):** Because the maximum knock-on electron energy from a proton of kinetic energy $T_p$ is $T_{\delta,\max} \approx \frac{4 m_e}{m_p} T_p \approx T_p / 459$, lowering $T_{\text{cut},e}$ from $270 \to 55\text{ keV}$ cannot emit $\delta$-rays from slow $np$ recoil protons below $T_p = 459 \times 55\text{ keV} = \mathbf{25.2\text{ MeV}}$ (`q ~ 0.24`); it only strips lightly quenched energy off fast protons ($T_p > 25\text{ MeV}$, `q ~ 0.80–0.96`), pulling the remaining `step_pdg == 2212` average down by `-1.75 pp` (`-1.83 pp` with `Δs_max = 0.2 mm`).
4. **Optical & 14,400-Cell SiPM Saturation Control (`figD5 d`, `d5_optical_sat_controls.csv`):**
   - Unsaturated linear optical PE Birks ON/OFF matches pure Birks $\sum V/\sum E$ to **`0.01 pp`** across all 4 flavours (`CC_nue`: `0.9155` vs `0.9154`; `CC_numu`: `0.8415` vs `0.8414`; `CC_nutau`: `0.8540` vs `0.8540`; `NC_nu`: `0.8383` vs `0.8382`).
   - Adding `14,400`-cell SiPM saturation clips **`96.25%`** of `CC_nue` events (`64.86%` `CC_numu`, `82.56%` `CC_nutau`, `62.66%` `NC_nu`), compressing $\sum \text{PE}_{\text{sat}} / \sum \text{PE}_{\text{raw}}$ to **`0.192`** (`CC_nue`) vs **`0.361`** (`CC_numu`) and **`0.366`** (`NC_nu`) — inverting the pure-Birks $e/h$ ordering and confirming why pure Birks studies must use single-pass `visEdep/edep`.

---

## 6. Complete Artifact Inventory

| Category | Path | Contents / Size |
|---|---|---|
| **Publication Figures** | `/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study/figures/` | `figD1_flavour_mixture`, `figD2_genealogy_budget`, `figD3_step_microphysics`, `figD4_neutrino_e_vs_mu_birks`, `figD4_supp_pvt_vs_w_and_gun`, `figD5_muon_anatomy_and_controls` (each `.png` 300 dpi + vector `.pdf`, `12` files, `~5.2 MB`) |
| **Quantitative Tables** | `/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study/reports/tables/` | `31` CSV/JSON files (`d1_*` 4, `d2_*` 10 incl. top-25 pathways per flavour, `d3_*` 5, `d4_*` 7, `d5_*` 5; `437 KB`) |
| **Merged Datasets** | `/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study/merged/` | `birks_events_40k.parquet` (`32 MB`), `genealogy_budget_40k.parquet` (`1.9 MB`), `microphysics_hists_40k.root` (`12 MB`), `pilot_d5_events.parquet` (`3.9 MB`), `single_gun_events.parquet` (`1.1 MB`), `validation_report.json` (`13 KB`, `all_passed: true`) |
| **Raw Chunk Outputs** | `/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study/sim_outputs/` | `stageC_nominal/` (`160` chunks, `253 MB`), `pilot_d5_cut_step/` (`32` chunks, `47 MB`), `single_gun_sanity/` (`22` chunks, `17 MB`), `smoke/` (`4` chunks, `4.0 MB`) |
| **Instrumented C++ & Build** | `/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study/{src,patches,build}/` | Isolated clone `src/Pinpoint_G4` (`study/birks-flavour-genealogy` @ `2c336c39`), `patches/0001_birks_flavour_genealogy.patch` (`142 KB`), `build/pinpoint_birks` (`793 KB`) + `build_manifest.json` |
| **Analysis & Plotting Code** | `/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study/analysis/` | `merge_and_validate.py`, `plot_style.py`, `plot_d1_flavour_mixture.py`, `plot_d2_genealogy_budget.py`, `plot_d3_microphysics.py`, `plot_d4_e_vs_mu_birks.py`, `plot_d5_muon_and_controls.py` |
| **HTCondor Infrastructure** | `~/condor/birks_flavour_study/{bin,ops,wrappers,submit,logs}/` | `build_pinpoint.sub`, `smoke_test.sub`, `stageC_nominal_40k.sub`, `pilot_d5_cut_step.sub`, `single_gun_sanity.sub`, `merge_and_plot.sub`, `select_schedd.py`, `verify_chunks.py` |
| **Upstream Repo Integrity** | `/eos/home-x/xcheng/FASER/Pinpoint/Pinpoint_G4` | Verified 100% clean & untouched (`fix/audit-geometry-digitizer-physics` @ `157c7ac`) |

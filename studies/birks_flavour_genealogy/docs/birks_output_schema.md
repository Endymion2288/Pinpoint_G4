# Birks Flavour & Genealogy Study — Canonical ROOT Output Schema

**Source of Truth:** `/eos/home-x/xcheng/FASER/Pinpoint/birks_flavour_study/src/Pinpoint_G4` (branch `study/birks-flavour-genealogy`, based on `157c7ac`).  
**Activation:** `PINPOINT_BIRKS_STUDY=1` (adds `birks_events`, `genealogy_budget`, `unknown_procs`, `birks_dict`, `BirksHists/`, plus 4 provenance branches on `sim_meta`).  
**Compact Study Output:** `PINPOINT_BIRKS_ONLY_OUTPUT=1` (requires `PINPOINT_BIRKS_STUDY=1`) writes ONLY `event`, `geometry`, `sim_meta`, `birks_events`, `genealogy_budget`, `unknown_procs`, `birks_dict`, and `BirksHists/` (skips bulky `primaries`, `tau`, `charm`, `trajectories`, and `Hits/*`).

---

## 1. Environment Variables Controlling Output & Systematics

| Env Var | Default | Effect |
|---|---|---|
| `PINPOINT_BIRKS_STUDY` | `0` | `1` enables `BirksStudyCollector` single-pass ON/OFF recording & genealogy output |
| `PINPOINT_BIRKS_ONLY_OUTPUT` | `0` | `1` (with `PINPOINT_BIRKS_STUDY=1`) suppresses bulky `primaries`/`tau`/`charm`/`trajectories`/`Hits/*` trees |
| `PINPOINT_BIRKS_PROMPT_GATE_NS` | `100.0` | Prompt (`depTimeNs <= gate`) vs delayed (`depTimeNs > gate`) split threshold [ns] |
| `PINPOINT_SCINT_MAX_STEP_MM` | `0.0` | If `> 0.0`, registers `G4StepLimiterPhysics` in `Pinpoint.cc` AND attaches `G4UserLimits(val*mm)` to `ScintillatorVertLV`/`HorizLV` |
| `PINPOINT_USE_INPUT_Z` | `0` | `1` preserves exact GENIE `gFaser` input vertex Z |
| `PINPOINT_SKIP_GDML` | `0` | `1` skips writing `pinpoint.gdml` |
| `PINPOINT_COMPACT_TRUTH` | `0` | `1` uses 2-point `EndpointTrajectory` for primary tau/charm only |
| `PINPOINT_DISABLE_BIRKS` | `0` | `1` disables Birks in `ScintSD` digitized `nPE` (`birks_events` ALWAYS evaluates single-pass Birks ON `vis_*` AND OFF `edep_*`) |

---

## 2. Top-Level TTree: `birks_events` (1 entry per simulated event)

All energy deposits are in **MeV** (`*_mev`); true neutrino/lepton energies and momenta are in **GeV** (`*_gev`); vertex coordinates are in **mm** (`*_mm`); times are in **ns** (`*_ns`).

### 2.1 Event & Generator Truth (26 branches)
| Branch | ROOT Type | Description |
|---|---|---|
| `evt_id` | `Int_t` (`/I`) | Event ID (`gFaser` entry index when using `GFaserGenerator`) |
| `is_cc` | `Int_t` (`/I`) | `1` if weak CC (`gFaser.cc`), else `0` |
| `is_nc` | `Int_t` (`/I`) | `1` if weak NC (`gFaser.nc`), else `0` |
| `nu_pdg` | `Int_t` (`/I`) | Incoming neutrino PDG (`gFaser.neu`) |
| `fsl_pdg` | `Int_t` (`/I`) | Generator final-state lepton PDG (`gFaser.fspl`) |
| `int_type` | `Int_t` (`/I`) | GENIE interaction type enum |
| `scattering_type` | `Int_t` (`/I`) | GENIE scattering type enum |
| `nu_E_gev` | `Double_t` (`/D`) | True incoming neutrino energy [GeV] |
| `Q2` | `Double_t` (`/D`) | Four-momentum transfer squared [GeV²] |
| `xBj` | `Double_t` (`/D`) | Bjorken $x$ |
| `y_true` | `Double_t` (`/D`) | True inelasticity $y$ |
| `W_true` | `Double_t` (`/D`) | Hadronic invariant mass $W$ [GeV] |
| `vtx_x_mm` | `Double_t` (`/D`) | Primary vertex $x$ [mm] |
| `vtx_y_mm` | `Double_t` (`/D`) | Primary vertex $y$ [mm] |
| `vtx_z_mm` | `Double_t` (`/D`) | Primary vertex $z$ [mm] |
| `vtx_mat_id` | `Int_t` (`/I`) | Primary vertex material enum (`MatID`: `0..6`) |
| `vtx_mat_Z` | `Int_t` (`/I`) | Dominant atomic number $Z$ of vertex material (`-1` if gun/unknown) |
| `lep_track_id` | `Int_t` (`/I`) | Geant4 `trackID` of unique primary weak CC lepton (or GPS gun lepton); `-1` for NC |
| `lep_true_pdg` | `Int_t` (`/I`) | PDG of unique primary weak CC lepton (or GPS gun lepton); `0` for NC |
| `lep_true_E_gev` | `Double_t` (`/D`) | True total energy of primary weak CC lepton [GeV] |
| `lep_true_p_gev` | `Double_t` (`/D`) | True momentum magnitude $|\vec{p}|$ of primary weak CC lepton [GeV] |
| `lep_true_pt_gev` | `Double_t` (`/D`) | True transverse momentum $p_T$ of primary weak CC lepton [GeV] |
| `lep_true_eta` | `Double_t` (`/D`) | True pseudorapidity $\eta = \operatorname{asinh}(p_z / p_T)$ |
| `lep_reaches_faser` | `Int_t` (`/I`) | `1` if `lep_track_id` registers a hit in `FaserSD` (`Tracker1/2/3`), else `0` |
| `tau_lep_daughter_pdg` | `Int_t` (`/I`) | PDG of direct $\tau \to e/\mu$ decay daughter (`0` if hadronic/non-tau) |
| `tau_lep_daughter_E_gev` | `Double_t` (`/D`) | Total energy of direct $\tau \to e/\mu$ decay daughter [GeV] |

### 2.2 Total Scintillator Deposits, Charged/Gamma Split & Neutral/NIEL Diagnostics (16 branches)
| Branch | ROOT Type | Description |
|---|---|---|
| `edep_all_mev` | `Double_t` (`/D`) | Total unquenched `edep` over accepted steps (`q != 0 || PDG == 22`), matches `157c7ac` `neutral_mode=1` |
| `vis_all_mev` | `Double_t` (`/D`) | Total Birks-quenched `visEdep` (`k_B = 0.126 mm/MeV`) over accepted steps |
| `edep_charged_mev` | `Double_t` (`/D`) | Unquenched `edep` over `q != 0` steps only (exact `events_B5.parquet` `neutral_mode=0` parity) |
| `vis_charged_mev` | `Double_t` (`/D`) | Birks-quenched `visEdep` over `q != 0` steps only (`events_B5.parquet` parity) |
| `edep_gamma_mev` | `Double_t` (`/D`) | Unquenched `edep` over `PDG == 22` local deposits (`edep_charged + edep_gamma == edep_all`) |
| `vis_gamma_mev` | `Double_t` (`/D`) | Birks-quenched `visEdep` over `PDG == 22` local deposits (`vis_charged + vis_gamma == vis_all`) |
| `edep_niel_mev` | `Double_t` (`/D`) | Sum of `step->GetNonIonizingEnergyDeposit()` over accepted steps |
| `edep_neutral_n_mev` | `Double_t` (`/D`) | Diagnostic only: excluded `PDG == 2112` neutron local `edep` (NOT in `edep_all`) |
| `edep_neutral_other_mev` | `Double_t` (`/D`) | Diagnostic only: excluded other `q == 0 && PDG != 22 && PDG != 2112` `edep` (NOT in `edep_all`) |
| `edep_prompt_mev` | `Double_t` (`/D`) | Accepted `edep` with `depTimeNs <= prompt_gate_ns` |
| `vis_prompt_mev` | `Double_t` (`/D`) | Accepted `visEdep` with `depTimeNs <= prompt_gate_ns` |
| `edep_delayed_mev` | `Double_t` (`/D`) | Accepted `edep` with `depTimeNs > prompt_gate_ns` (`prompt + delayed == all`) |
| `vis_delayed_mev` | `Double_t` (`/D`) | Accepted `visEdep` with `depTimeNs > prompt_gate_ns` |
| `n_scint_steps` | `Int_t` (`/I`) | Count of accepted steps in PVT bars |
| `n_tracks_total` | `Int_t` (`/I`) | Total tracks registered in `BirksGenealogyTable` for this event |
| `n_vis_overshoot` | `Int_t` (`/I`) | Count of steps where raw `VisibleEnergyDepositionAtAStep > edep * (1 + 1e-9)` |

### 2.3 Level-4 Disjoint Primary-Ancestry Classes & Prompt Lepton Subsets (12 branches)
Exact closure: `lep_all + had_em + had_nuc + charm == all` (for both `edep` and `vis`).
- `lep_all_edep_mev`, `lep_all_vis_mev` (`/D`) — `PrimaryAncestryClass::kCCLepton` (`0`)
- `had_em_edep_mev`, `had_em_vis_mev` (`/D`) — `PrimaryAncestryClass::kHadEM` (`1`)
- `had_nuc_edep_mev`, `had_nuc_vis_mev` (`/D`) — `PrimaryAncestryClass::kHadNuclear` (`2`)
- `charm_edep_mev`, `charm_vis_mev` (`/D`) — `PrimaryAncestryClass::kCharmDecay` (`3`)
- `lep_em_prompt_edep_mev`, `lep_em_prompt_vis_mev` (`/D`) — Scope `(ii-EM)` with `depTimeNs <= prompt_gate_ns`
- `lep_all_prompt_edep_mev`, `lep_all_prompt_vis_mev` (`/D`) — Scope `(ii-all)` with `depTimeNs <= prompt_gate_ns`

### 2.4 Primary-Lepton Attribution Scopes `(i)`, `(ii-a)`, `(ii-EM)` (6 branches)
Monotonic hierarchy: `lep_dir <= lep_ioni <= lep_em <= lep_all` (for both `edep` and `vis`).
- `lep_dir_edep_mev`, `lep_dir_vis_mev` (`/D`) — Scope `(i)`: direct primary lepton track only
- `lep_ioni_edep_mev`, `lep_ioni_vis_mev` (`/D`) — Scope `(ii-a)`: direct + `eIoni`/`muIoni` $\delta$-ray EM cascade
- `lep_em_edep_mev`, `lep_em_vis_mev` (`/D`) — Scope `(ii-EM)` **(canonical)**: direct + pure EM/`muIoni`/`muBrems`/`muPairProd` EM descendant tree (excludes `muonNuclear`, `photoLeptoNuclear`, `Decay`, `captureAtRest`, non-EM particles)

### 2.5 Primary-Lepton `first_lepton_proc` Disjoint Breakdown (18 branches)
Exact closure: `lep_dir + sum(all 9 lep_proc_*) == lep_all` (for both `edep` and `vis`).
- `lep_proc_ioni_w_{edep,vis}_mev` (`/D`) — `eIoni`/`muIoni` born in `MAT_W`
- `lep_proc_ioni_pvt_{edep,vis}_mev` (`/D`) — `eIoni`/`muIoni` born in `MAT_PVT`
- `lep_proc_ioni_other_{edep,vis}_mev` (`/D`) — `eIoni`/`muIoni` born in other materials (`Al`, `Si`, `Air`, ...)
- `lep_proc_brem_{edep,vis}_mev` (`/D`) — `eBrem`/`muBrems`
- `lep_proc_pair_{edep,vis}_mev` (`/D`) — `muPairProd`
- `lep_proc_annihil_{edep,vis}_mev` (`/D`) — `annihil`
- `lep_proc_nuc_{edep,vis}_mev` (`/D`) — `muonNuclear` / `photoLeptoNuclear` / `captureAtRest`
- `lep_proc_decay_{edep,vis}_mev` (`/D`) — `Decay`
- `lep_proc_other_{edep,vis}_mev` (`/D`) — all other direct lepton processes (e.g. `hIoni` off $\tau$)

### 2.6 Primary Tau Decay Branches (10 branches)
Exact closure for `|lep_true_pdg| == 15`: `tau_dir + tau_e + tau_mu + tau_had_em + tau_had_nuc == lep_all`.
- `tau_dir_{edep,vis}_mev` (`/D`)
- `tau_e_{edep,vis}_mev` (`/D`)
- `tau_mu_{edep,vis}_mev` (`/D`)
- `tau_had_em_{edep,vis}_mev` (`/D`)
- `tau_had_nuc_{edep,vis}_mev` (`/D`)

### 2.7 Immediate Charged Step-Species Partition (18 branches)
Exact closure: `sum(all 9 spdg_*) + edep_gamma == edep_all` (same for `vis`).
- `spdg_eminus_{edep,vis}_mev` (`PDG == 11`)
- `spdg_eplus_{edep,vis}_mev` (`PDG == -11`)
- `spdg_mu_{edep,vis}_mev` (`|PDG| == 13`)
- `spdg_pi_{edep,vis}_mev` (`|PDG| == 211`)
- `spdg_k_{edep,vis}_mev` (`|PDG| == 321`)
- `spdg_p_{edep,vis}_mev` (`|PDG| == 2212`)
- `spdg_light_ion_{edep,vis}_mev` (`PDGCAT_LIGHT_ION`: $d, t, {}^3\text{He}, \alpha$)
- `spdg_heavy_ion_{edep,vis}_mev` (`PDGCAT_HEAVY_ION`: $Z \ge 3$)
- `spdg_other_{edep,vis}_mev` (all other `q != 0` particles)

### 2.8 Secondary Muon Diagnostics (4 branches)
- `sec_mu_dir_{edep,vis}_mev` (`/D`) — non-primary-CC-lepton `|PDG| == 13` steps
- `sec_mu_tree_{edep,vis}_mev` (`/D`) — non-primary-CC-lepton `|PDG| == 13` tracks + all their descendants

### 2.9 Optical & SiPM Digitization Control Summary (10 branches)
- `sum_pe_mean_birks_on` (`/D`) — sum of attenuated linear `stepPEMean` (Birks ON, all times)
- `sum_pe_mean_birks_off` (`/D`) — sum of attenuated linear `stepPEMean` (Birks OFF, all times)
- `sum_pe_mean_prompt_birks_on` (`/D`) — prompt (`<= prompt_gate_ns`) attenuated linear `stepPEMean` (Birks ON)
- `sum_pe_mean_prompt_birks_off` (`/D`) — prompt (`<= prompt_gate_ns`) attenuated linear `stepPEMean` (Birks OFF)
- `sum_pe_raw` (`/D`) — sum of Poisson pre-saturation bar PEs (`totalRaw`)
- `sum_pe_sat` (`/D`) — sum of SiPM-saturated bar PEs (`totalSat`, `14,400` microcells)
- `n_bars_gt0` (`/I`) — count of bars with `totalSat > 0`
- `n_bars_sat90` (`/I`) — count of bars with `totalSat >= 0.90 * sipmNPix`
- `n_bars_sat98` (`/I`) — count of bars with `totalSat >= 0.98 * sipmNPix`
- `t_prompt_ns` (`/D`) — earliest bar optical pulse time [ns] (`-999.0` if no pulse)

*Timing window note:* `edep_prompt_mev`/`vis_prompt_mev` (and `sum_pe_mean_prompt_*`, `is_delayed`) cut on absolute step deposit time `depTimeNs <= prompt_gate_ns` (`100.0 ns` from `t = 0`), whereas digitized `sum_pe_raw`/`sum_pe_sat` use `ScintSD`'s relative `[t_prompt, t_prompt + adcGateNs]` optical-arrival window.

**Total `birks_events` branches:** **120** (`101` `Double_t`, `19` `Int_t`).

---

## 3. Top-Level Run-Summary TTrees

### 3.1 `genealogy_budget` (1 entry per unique 34-bit packed 10-tuple)
| Branch | Type | Description |
|---|---|---|
| `ancestry_class` | `/I` | `PrimaryAncestryClass` (`0..3`) |
| `is_delayed` | `/I` | `0` prompt (`<= prompt_gate_ns`), `1` delayed (`> prompt_gate_ns`) |
| `step_pdg_cat` | `/I` | `PdgCat` (`0..12`) of stepping particle |
| `parent_pdg_cat` | `/I` | `PdgCat` (`0..12`) of immediate parent (`0` for primary) |
| `creator_proc_id` | `/I` | `ProcID` (`0..24`) creating the stepping track |
| `root_pdg_cat` | `/I` | `PdgCat` (`0..12`) of Level-3 `cascade_root` |
| `root_proc_id` | `/I` | `ProcID` (`0..24`) of Level-3 `cascade_root` |
| `root_mat_id` | `/I` | `MatID` (`0..6`) where `cascade_root` reaction occurred |
| `birth_mat_id` | `/I` | `MatID` (`0..6`) where stepping track was born |
| `vtx_mat_id` | `/I` | `MatID` (`0..6`) of primary neutrino interaction vertex |
| `sum_edep_mev` | `/D` | Summed unquenched `edep` [MeV] |
| `sum_vis_mev` | `/D` | Summed Birks-quenched `visEdep` [MeV] |
| `sum_niel_mev` | `/D` | Summed NIEL `edep` [MeV] |
| `sum_steplen_mm` | `/D` | Summed step length [mm] |
| `n_steps` | `/L` (`Long64_t`) | Total step count |

Exact closure across run: `sum(genealogy_budget.sum_edep_mev) == sum(birks_events.edep_all_mev)` and `sum(genealogy_budget.sum_vis_mev) == sum(birks_events.vis_all_mev)`.

### 3.2 `unknown_procs` (0 entries on clean FTFP_BERT+PY8DK)
| Branch | Type | Description |
|---|---|---|
| `proc_name` | `std::string` | Unmatched Geant4 process name |
| `n_tracks` | `/L` (`Long64_t`) | Number of tracks created by this process |
| `sum_edep_mev` | `/D` | Scintillator `edep` [MeV] from tracks created by this process |
| `sum_vis_mev` | `/D` | Scintillator `visEdep` [MeV] from tracks created by this process |

### 3.3 `birks_dict` (66 entries, single-source-of-truth integer enum decoder)
| Branch | Type | Values |
|---|---|---|
| `dict_kind` | `std::string` | `"mat"` (7), `"proc"` (25), `"pdg_cat"` (13), `"ancestry"` (4), `"tau_branch"` (6), `"hist_chan"` (11) |
| `code` | `/I` | Integer enum value |
| `name` | `std::string` | Human-readable label |

### 3.4 New Provenance Branches Added to `sim_meta` (1 entry/run, now 37 branches)
- `birks_study_enabled/I` (`0` or `1`)
- `scint_max_step_mm/D` (`0.0` when unset/nominal, else `PINPOINT_SCINT_MAX_STEP_MM`)
- `default_range_cut_mm/D` (from `G4VUserPhysicsList::GetDefaultCutValue() / mm`, e.g. `0.7` nominal or `0.05` pilot)
- `prompt_gate_ns/D` (`100.0` default or `PINPOINT_BIRKS_PROMPT_GATE_NS`)

### 3.5 Standard `Hits/scintHits` Addition (when `PINPOINT_BIRKS_ONLY_OUTPUT=0`)
- Added `visEdep` (`std::vector<float>`) storing per-bar-per-track accumulated `visEdep` alongside raw `edep`.

---

## 4. `BirksHists/` TDirectory (110 Histograms: 11 Channels × 10 Histograms)

### 4.1 11 Channels (`<chan>`)
`0=e_prim_e`, `1=e_had_pi0`, `2=e_prim_mu`, `3=e_other`, `4=mu_prim`, `5=mu_sec`, `6=pi_K`, `7=proton`, `8=light_ion`, `9=heavy_ion`, `10=gamma`.

### 4.2 10 Histograms per `<chan>`
| Name Pattern | Class | X Axis | Y Axis | Weight |
|---|---|---|---|---|
| `h1_ekin_edep_<chan>` | `TH1D` | `E_kin,pre` [MeV]: 90 log bins `[1e-3, 1e6]` | — | `edep_mev` |
| `h1_ekin_de_<chan>` | `TH1D` | `E_kin,pre` [MeV]: 90 log bins `[1e-3, 1e6]` | — | `edep_mev - vis_mev` |
| `h2_q_dedx_edep_<chan>` | `TH2D` | `S_eff = (edep-niel)/ds` [MeV/mm]: 80 log `[1e-2, 1e3]` | `q_s = vis/edep`: 100 lin `[0, 1]` | `edep_mev` |
| `h2_q_dedx_de_<chan>` | `TH2D` | `S_eff` [MeV/mm]: 80 log `[1e-2, 1e3]` | `q_s`: 100 lin `[0, 1]` | `edep_mev - vis_mev` |
| `h2_q_ekin_edep_<chan>` | `TH2D` | `E_kin,pre` [MeV]: 90 log `[1e-3, 1e6]` | `q_s`: 100 lin `[0, 1]` | `edep_mev` |
| `h2_q_ekin_de_<chan>` | `TH2D` | `E_kin,pre` [MeV]: 90 log `[1e-3, 1e6]` | `q_s`: 100 lin `[0, 1]` | `edep_mev - vis_mev` |
| `h2_q_steplen_edep_<chan>` | `TH2D` | `stepLen` [mm]: 60 log `[1e-4, 20.0]` | `q_s`: 100 lin `[0, 1]` | `edep_mev` |
| `h2_q_steplen_de_<chan>` | `TH2D` | `stepLen` [mm]: 60 log `[1e-4, 20.0]` | `q_s`: 100 lin `[0, 1]` | `edep_mev - vis_mev` |
| `h2_trkq_T0_edep_<chan>` | `TH2D` | Track birth `T_0` [MeV]: 90 log `[1e-3, 1e6]` | Track `q_t`: 100 lin `[0, 1]` | `sum_track_edep_mev` |
| `h2_trkq_T0_de_<chan>` | `TH2D` | Track birth `T_0` [MeV]: 90 log `[1e-3, 1e6]` | Track `q_t`: 100 lin `[0, 1]` | `sum_track_edep - vis` |

*Exact V3 closure:* `sum_{c=0..10} Integral(h1_ekin_edep_c, 0, 91) == sum(birks_events.edep_all_mev)` and `sum_{c=0..10} Integral(h1_ekin_de_c, 0, 91) == sum(birks_events.edep_all_mev - birks_events.vis_all_mev)` (inclusive of underflow bin `0` and overflow bin `91`).

#include "BirksStudyCollector.hh"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <sstream>
#include <string>
#include <vector>

#include "EventInformation.hh"
#include "G4Event.hh"
#include "G4Exception.hh"
#include "G4ParticleDefinition.hh"
#include "G4PrimaryVertex.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include "PinpointDigiRNG.hh"
#include "TDirectory.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TTree.h"

namespace {

std::vector<double> MakeLogEdges(int nBins, double xMin, double xMax)
{
  std::vector<double> edges(static_cast<std::size_t>(nBins) + 1u);
  const double logMin = std::log10(xMin);
  const double logMax = std::log10(xMax);
  const double step = (logMax - logMin) / static_cast<double>(nBins);
  for (int i = 0; i <= nBins; ++i) {
    edges[static_cast<std::size_t>(i)] = std::pow(10.0, logMin + step * static_cast<double>(i));
  }
  edges.front() = xMin;
  edges.back()  = xMax;
  return edges;
}

std::vector<double> MakeLinearEdges(int nBins, double xMin, double xMax)
{
  std::vector<double> edges(static_cast<std::size_t>(nBins) + 1u);
  const double step = (xMax - xMin) / static_cast<double>(nBins);
  for (int i = 0; i <= nBins; ++i) {
    edges[static_cast<std::size_t>(i)] = xMin + step * static_cast<double>(i);
  }
  edges.front() = xMin;
  edges.back()  = xMax;
  return edges;
}

} // namespace

BirksStudyCollector* BirksStudyCollector::GetInstance()
{
  static BirksStudyCollector instance;
  return &instance;
}

bool BirksStudyCollector::IsEnabled()
{
  static const bool enabled = ([]() {
    const char* env = std::getenv("PINPOINT_BIRKS_STUDY");
    return env && std::string(env) == "1";
  })();
  return enabled;
}

bool BirksStudyCollector::IsBirksOnlyOutput()
{
  static const bool birksOnly = ([]() {
    if (!IsEnabled()) return false;
    const char* env = std::getenv("PINPOINT_BIRKS_ONLY_OUTPUT");
    return env && std::string(env) == "1";
  })();
  return birksOnly;
}

double BirksStudyCollector::GetPromptGateNs()
{
  static const double gateNs = ([]() {
    const double val = pinpoint_digi::parse_env_double("PINPOINT_BIRKS_PROMPT_GATE_NS", 100.0);
    return (val > 0.0) ? val : 100.0;
  })();
  return gateNs;
}

BirksStudyCollector::~BirksStudyCollector()
{
  DeleteHistograms();
}

void BirksStudyCollector::BeginOfRun(TFile* file)
{
  if (!IsEnabled() || !file) return;

  BirksGenealogyTable::GetInstance()->BeginOfRun();
  fBudgetMap.clear();
  fUnknownProcSteps.clear();
  fTrackPvtSums.clear();
  fEvt.Reset();

  DeleteHistograms();
  BookEventTree(file);
  BookHistograms();
}

void BirksStudyCollector::BookEventTree(TFile* file)
{
  TDirectory* prevDir = gDirectory;
  file->cd();

  fBirksEvtTree = new TTree("birks_events", "Per-event Birks quenching & 4-level genealogy summary");

  // Event & generator truth
  fBirksEvtTree->Branch("evt_id",                 &fEvt.evt_id,                 "evt_id/I");
  fBirksEvtTree->Branch("is_cc",                  &fEvt.is_cc,                  "is_cc/I");
  fBirksEvtTree->Branch("is_nc",                  &fEvt.is_nc,                  "is_nc/I");
  fBirksEvtTree->Branch("nu_pdg",                 &fEvt.nu_pdg,                 "nu_pdg/I");
  fBirksEvtTree->Branch("fsl_pdg",                &fEvt.fsl_pdg,                "fsl_pdg/I");
  fBirksEvtTree->Branch("int_type",               &fEvt.int_type,               "int_type/I");
  fBirksEvtTree->Branch("scattering_type",        &fEvt.scattering_type,        "scattering_type/I");
  fBirksEvtTree->Branch("nu_E_gev",               &fEvt.nu_E_gev,               "nu_E_gev/D");
  fBirksEvtTree->Branch("Q2",                     &fEvt.Q2,                     "Q2/D");
  fBirksEvtTree->Branch("xBj",                    &fEvt.xBj,                    "xBj/D");
  fBirksEvtTree->Branch("y_true",                 &fEvt.y_true,                 "y_true/D");
  fBirksEvtTree->Branch("W_true",                 &fEvt.W_true,                 "W_true/D");
  fBirksEvtTree->Branch("vtx_x_mm",               &fEvt.vtx_x_mm,               "vtx_x_mm/D");
  fBirksEvtTree->Branch("vtx_y_mm",               &fEvt.vtx_y_mm,               "vtx_y_mm/D");
  fBirksEvtTree->Branch("vtx_z_mm",               &fEvt.vtx_z_mm,               "vtx_z_mm/D");
  fBirksEvtTree->Branch("vtx_mat_id",             &fEvt.vtx_mat_id,             "vtx_mat_id/I");
  fBirksEvtTree->Branch("vtx_mat_Z",              &fEvt.vtx_mat_Z,              "vtx_mat_Z/I");
  fBirksEvtTree->Branch("lep_track_id",           &fEvt.lep_track_id,           "lep_track_id/I");
  fBirksEvtTree->Branch("lep_true_pdg",           &fEvt.lep_true_pdg,           "lep_true_pdg/I");
  fBirksEvtTree->Branch("lep_true_E_gev",         &fEvt.lep_true_E_gev,         "lep_true_E_gev/D");
  fBirksEvtTree->Branch("lep_true_p_gev",         &fEvt.lep_true_p_gev,         "lep_true_p_gev/D");
  fBirksEvtTree->Branch("lep_true_pt_gev",        &fEvt.lep_true_pt_gev,        "lep_true_pt_gev/D");
  fBirksEvtTree->Branch("lep_true_eta",           &fEvt.lep_true_eta,           "lep_true_eta/D");
  fBirksEvtTree->Branch("lep_reaches_faser",      &fEvt.lep_reaches_faser,      "lep_reaches_faser/I");
  fBirksEvtTree->Branch("tau_lep_daughter_pdg",   &fEvt.tau_lep_daughter_pdg,   "tau_lep_daughter_pdg/I");
  fBirksEvtTree->Branch("tau_lep_daughter_E_gev", &fEvt.tau_lep_daughter_E_gev, "tau_lep_daughter_E_gev/D");

  // Totals, charged/gamma split, neutral & NIEL diagnostics
  fBirksEvtTree->Branch("edep_all_mev",           &fEvt.edep_all_mev,           "edep_all_mev/D");
  fBirksEvtTree->Branch("vis_all_mev",            &fEvt.vis_all_mev,            "vis_all_mev/D");
  fBirksEvtTree->Branch("edep_charged_mev",       &fEvt.edep_charged_mev,       "edep_charged_mev/D");
  fBirksEvtTree->Branch("vis_charged_mev",        &fEvt.vis_charged_mev,        "vis_charged_mev/D");
  fBirksEvtTree->Branch("edep_gamma_mev",         &fEvt.edep_gamma_mev,         "edep_gamma_mev/D");
  fBirksEvtTree->Branch("vis_gamma_mev",          &fEvt.vis_gamma_mev,          "vis_gamma_mev/D");
  fBirksEvtTree->Branch("edep_niel_mev",          &fEvt.edep_niel_mev,          "edep_niel_mev/D");
  fBirksEvtTree->Branch("edep_neutral_n_mev",     &fEvt.edep_neutral_n_mev,     "edep_neutral_n_mev/D");
  fBirksEvtTree->Branch("edep_neutral_other_mev", &fEvt.edep_neutral_other_mev, "edep_neutral_other_mev/D");
  fBirksEvtTree->Branch("edep_prompt_mev",        &fEvt.edep_prompt_mev,        "edep_prompt_mev/D");
  fBirksEvtTree->Branch("vis_prompt_mev",         &fEvt.vis_prompt_mev,         "vis_prompt_mev/D");
  fBirksEvtTree->Branch("edep_delayed_mev",       &fEvt.edep_delayed_mev,       "edep_delayed_mev/D");
  fBirksEvtTree->Branch("vis_delayed_mev",        &fEvt.vis_delayed_mev,        "vis_delayed_mev/D");
  fBirksEvtTree->Branch("n_scint_steps",          &fEvt.n_scint_steps,          "n_scint_steps/I");
  fBirksEvtTree->Branch("n_tracks_total",         &fEvt.n_tracks_total,         "n_tracks_total/I");
  fBirksEvtTree->Branch("n_vis_overshoot",        &fEvt.n_vis_overshoot,        "n_vis_overshoot/I");

  // 4 disjoint primary-ancestry classes
  fBirksEvtTree->Branch("lep_all_edep_mev",        &fEvt.lep_all_edep_mev,        "lep_all_edep_mev/D");
  fBirksEvtTree->Branch("lep_all_vis_mev",         &fEvt.lep_all_vis_mev,         "lep_all_vis_mev/D");
  fBirksEvtTree->Branch("had_em_edep_mev",         &fEvt.had_em_edep_mev,         "had_em_edep_mev/D");
  fBirksEvtTree->Branch("had_em_vis_mev",          &fEvt.had_em_vis_mev,          "had_em_vis_mev/D");
  fBirksEvtTree->Branch("had_nuc_edep_mev",        &fEvt.had_nuc_edep_mev,        "had_nuc_edep_mev/D");
  fBirksEvtTree->Branch("had_nuc_vis_mev",         &fEvt.had_nuc_vis_mev,         "had_nuc_vis_mev/D");
  fBirksEvtTree->Branch("charm_edep_mev",          &fEvt.charm_edep_mev,          "charm_edep_mev/D");
  fBirksEvtTree->Branch("charm_vis_mev",           &fEvt.charm_vis_mev,           "charm_vis_mev/D");
  fBirksEvtTree->Branch("lep_em_prompt_edep_mev",  &fEvt.lep_em_prompt_edep_mev,  "lep_em_prompt_edep_mev/D");
  fBirksEvtTree->Branch("lep_em_prompt_vis_mev",   &fEvt.lep_em_prompt_vis_mev,   "lep_em_prompt_vis_mev/D");
  fBirksEvtTree->Branch("lep_all_prompt_edep_mev", &fEvt.lep_all_prompt_edep_mev, "lep_all_prompt_edep_mev/D");
  fBirksEvtTree->Branch("lep_all_prompt_vis_mev",  &fEvt.lep_all_prompt_vis_mev,  "lep_all_prompt_vis_mev/D");

  // Primary-lepton scopes (i), (ii-a), (ii-EM)
  fBirksEvtTree->Branch("lep_dir_edep_mev",  &fEvt.lep_dir_edep_mev,  "lep_dir_edep_mev/D");
  fBirksEvtTree->Branch("lep_dir_vis_mev",   &fEvt.lep_dir_vis_mev,   "lep_dir_vis_mev/D");
  fBirksEvtTree->Branch("lep_ioni_edep_mev", &fEvt.lep_ioni_edep_mev, "lep_ioni_edep_mev/D");
  fBirksEvtTree->Branch("lep_ioni_vis_mev",  &fEvt.lep_ioni_vis_mev,  "lep_ioni_vis_mev/D");
  fBirksEvtTree->Branch("lep_em_edep_mev",   &fEvt.lep_em_edep_mev,   "lep_em_edep_mev/D");
  fBirksEvtTree->Branch("lep_em_vis_mev",    &fEvt.lep_em_vis_mev,    "lep_em_vis_mev/D");

  // Primary-lepton first_lepton_proc breakdown
  fBirksEvtTree->Branch("lep_proc_ioni_w_edep_mev",     &fEvt.lep_proc_ioni_w_edep_mev,     "lep_proc_ioni_w_edep_mev/D");
  fBirksEvtTree->Branch("lep_proc_ioni_w_vis_mev",      &fEvt.lep_proc_ioni_w_vis_mev,      "lep_proc_ioni_w_vis_mev/D");
  fBirksEvtTree->Branch("lep_proc_ioni_pvt_edep_mev",   &fEvt.lep_proc_ioni_pvt_edep_mev,   "lep_proc_ioni_pvt_edep_mev/D");
  fBirksEvtTree->Branch("lep_proc_ioni_pvt_vis_mev",    &fEvt.lep_proc_ioni_pvt_vis_mev,    "lep_proc_ioni_pvt_vis_mev/D");
  fBirksEvtTree->Branch("lep_proc_ioni_other_edep_mev", &fEvt.lep_proc_ioni_other_edep_mev, "lep_proc_ioni_other_edep_mev/D");
  fBirksEvtTree->Branch("lep_proc_ioni_other_vis_mev",  &fEvt.lep_proc_ioni_other_vis_mev,  "lep_proc_ioni_other_vis_mev/D");
  fBirksEvtTree->Branch("lep_proc_brem_edep_mev",       &fEvt.lep_proc_brem_edep_mev,       "lep_proc_brem_edep_mev/D");
  fBirksEvtTree->Branch("lep_proc_brem_vis_mev",        &fEvt.lep_proc_brem_vis_mev,        "lep_proc_brem_vis_mev/D");
  fBirksEvtTree->Branch("lep_proc_pair_edep_mev",       &fEvt.lep_proc_pair_edep_mev,       "lep_proc_pair_edep_mev/D");
  fBirksEvtTree->Branch("lep_proc_pair_vis_mev",        &fEvt.lep_proc_pair_vis_mev,        "lep_proc_pair_vis_mev/D");
  fBirksEvtTree->Branch("lep_proc_annihil_edep_mev",    &fEvt.lep_proc_annihil_edep_mev,    "lep_proc_annihil_edep_mev/D");
  fBirksEvtTree->Branch("lep_proc_annihil_vis_mev",     &fEvt.lep_proc_annihil_vis_mev,     "lep_proc_annihil_vis_mev/D");
  fBirksEvtTree->Branch("lep_proc_nuc_edep_mev",        &fEvt.lep_proc_nuc_edep_mev,        "lep_proc_nuc_edep_mev/D");
  fBirksEvtTree->Branch("lep_proc_nuc_vis_mev",         &fEvt.lep_proc_nuc_vis_mev,         "lep_proc_nuc_vis_mev/D");
  fBirksEvtTree->Branch("lep_proc_decay_edep_mev",      &fEvt.lep_proc_decay_edep_mev,      "lep_proc_decay_edep_mev/D");
  fBirksEvtTree->Branch("lep_proc_decay_vis_mev",       &fEvt.lep_proc_decay_vis_mev,       "lep_proc_decay_vis_mev/D");
  fBirksEvtTree->Branch("lep_proc_other_edep_mev",      &fEvt.lep_proc_other_edep_mev,      "lep_proc_other_edep_mev/D");
  fBirksEvtTree->Branch("lep_proc_other_vis_mev",       &fEvt.lep_proc_other_vis_mev,       "lep_proc_other_vis_mev/D");

  // Primary tau decay branches
  fBirksEvtTree->Branch("tau_dir_edep_mev",     &fEvt.tau_dir_edep_mev,     "tau_dir_edep_mev/D");
  fBirksEvtTree->Branch("tau_dir_vis_mev",      &fEvt.tau_dir_vis_mev,      "tau_dir_vis_mev/D");
  fBirksEvtTree->Branch("tau_e_edep_mev",       &fEvt.tau_e_edep_mev,       "tau_e_edep_mev/D");
  fBirksEvtTree->Branch("tau_e_vis_mev",        &fEvt.tau_e_vis_mev,        "tau_e_vis_mev/D");
  fBirksEvtTree->Branch("tau_mu_edep_mev",      &fEvt.tau_mu_edep_mev,      "tau_mu_edep_mev/D");
  fBirksEvtTree->Branch("tau_mu_vis_mev",       &fEvt.tau_mu_vis_mev,       "tau_mu_vis_mev/D");
  fBirksEvtTree->Branch("tau_had_em_edep_mev",  &fEvt.tau_had_em_edep_mev,  "tau_had_em_edep_mev/D");
  fBirksEvtTree->Branch("tau_had_em_vis_mev",   &fEvt.tau_had_em_vis_mev,   "tau_had_em_vis_mev/D");
  fBirksEvtTree->Branch("tau_had_nuc_edep_mev", &fEvt.tau_had_nuc_edep_mev, "tau_had_nuc_edep_mev/D");
  fBirksEvtTree->Branch("tau_had_nuc_vis_mev",  &fEvt.tau_had_nuc_vis_mev,  "tau_had_nuc_vis_mev/D");

  // Immediate charged step-PDG species
  fBirksEvtTree->Branch("spdg_eminus_edep_mev",    &fEvt.spdg_eminus_edep_mev,    "spdg_eminus_edep_mev/D");
  fBirksEvtTree->Branch("spdg_eminus_vis_mev",     &fEvt.spdg_eminus_vis_mev,     "spdg_eminus_vis_mev/D");
  fBirksEvtTree->Branch("spdg_eplus_edep_mev",     &fEvt.spdg_eplus_edep_mev,     "spdg_eplus_edep_mev/D");
  fBirksEvtTree->Branch("spdg_eplus_vis_mev",      &fEvt.spdg_eplus_vis_mev,      "spdg_eplus_vis_mev/D");
  fBirksEvtTree->Branch("spdg_mu_edep_mev",        &fEvt.spdg_mu_edep_mev,        "spdg_mu_edep_mev/D");
  fBirksEvtTree->Branch("spdg_mu_vis_mev",         &fEvt.spdg_mu_vis_mev,         "spdg_mu_vis_mev/D");
  fBirksEvtTree->Branch("spdg_pi_edep_mev",        &fEvt.spdg_pi_edep_mev,        "spdg_pi_edep_mev/D");
  fBirksEvtTree->Branch("spdg_pi_vis_mev",         &fEvt.spdg_pi_vis_mev,         "spdg_pi_vis_mev/D");
  fBirksEvtTree->Branch("spdg_k_edep_mev",         &fEvt.spdg_k_edep_mev,         "spdg_k_edep_mev/D");
  fBirksEvtTree->Branch("spdg_k_vis_mev",          &fEvt.spdg_k_vis_mev,          "spdg_k_vis_mev/D");
  fBirksEvtTree->Branch("spdg_p_edep_mev",         &fEvt.spdg_p_edep_mev,         "spdg_p_edep_mev/D");
  fBirksEvtTree->Branch("spdg_p_vis_mev",          &fEvt.spdg_p_vis_mev,          "spdg_p_vis_mev/D");
  fBirksEvtTree->Branch("spdg_light_ion_edep_mev", &fEvt.spdg_light_ion_edep_mev, "spdg_light_ion_edep_mev/D");
  fBirksEvtTree->Branch("spdg_light_ion_vis_mev",  &fEvt.spdg_light_ion_vis_mev,  "spdg_light_ion_vis_mev/D");
  fBirksEvtTree->Branch("spdg_heavy_ion_edep_mev", &fEvt.spdg_heavy_ion_edep_mev, "spdg_heavy_ion_edep_mev/D");
  fBirksEvtTree->Branch("spdg_heavy_ion_vis_mev",  &fEvt.spdg_heavy_ion_vis_mev,  "spdg_heavy_ion_vis_mev/D");
  fBirksEvtTree->Branch("spdg_other_edep_mev",     &fEvt.spdg_other_edep_mev,     "spdg_other_edep_mev/D");
  fBirksEvtTree->Branch("spdg_other_vis_mev",      &fEvt.spdg_other_vis_mev,      "spdg_other_vis_mev/D");

  // Secondary muon diagnostics
  fBirksEvtTree->Branch("sec_mu_dir_edep_mev",  &fEvt.sec_mu_dir_edep_mev,  "sec_mu_dir_edep_mev/D");
  fBirksEvtTree->Branch("sec_mu_dir_vis_mev",   &fEvt.sec_mu_dir_vis_mev,   "sec_mu_dir_vis_mev/D");
  fBirksEvtTree->Branch("sec_mu_tree_edep_mev", &fEvt.sec_mu_tree_edep_mev, "sec_mu_tree_edep_mev/D");
  fBirksEvtTree->Branch("sec_mu_tree_vis_mev",  &fEvt.sec_mu_tree_vis_mev,  "sec_mu_tree_vis_mev/D");

  // Optical / digitization summary
  fBirksEvtTree->Branch("sum_pe_mean_birks_on",         &fEvt.sum_pe_mean_birks_on,         "sum_pe_mean_birks_on/D");
  fBirksEvtTree->Branch("sum_pe_mean_birks_off",        &fEvt.sum_pe_mean_birks_off,        "sum_pe_mean_birks_off/D");
  fBirksEvtTree->Branch("sum_pe_mean_prompt_birks_on",  &fEvt.sum_pe_mean_prompt_birks_on,  "sum_pe_mean_prompt_birks_on/D");
  fBirksEvtTree->Branch("sum_pe_mean_prompt_birks_off", &fEvt.sum_pe_mean_prompt_birks_off, "sum_pe_mean_prompt_birks_off/D");
  fBirksEvtTree->Branch("sum_pe_raw",                   &fEvt.sum_pe_raw,                   "sum_pe_raw/D");
  fBirksEvtTree->Branch("sum_pe_sat",                   &fEvt.sum_pe_sat,                   "sum_pe_sat/D");
  fBirksEvtTree->Branch("n_bars_gt0",                   &fEvt.n_bars_gt0,                   "n_bars_gt0/I");
  fBirksEvtTree->Branch("n_bars_sat90",                 &fEvt.n_bars_sat90,                 "n_bars_sat90/I");
  fBirksEvtTree->Branch("n_bars_sat98",                 &fEvt.n_bars_sat98,                 "n_bars_sat98/I");
  fBirksEvtTree->Branch("t_prompt_ns",                  &fEvt.t_prompt_ns,                  "t_prompt_ns/D");

  if (prevDir) prevDir->cd();
}

void BirksStudyCollector::BookHistograms()
{
  const auto ekinEdges    = MakeLogEdges(90, 1e-3, 1e6);
  const auto dedxEdges    = MakeLogEdges(80, 1e-2, 1e3);
  const auto steplenEdges = MakeLogEdges(60, 1e-4, 20.0);
  const auto qEdges       = MakeLinearEdges(100, 0.0, 1.0);

  auto makeH1 = [&](const std::string& name, const std::string& title,
                    const std::vector<double>& xEdges) -> TH1D* {
    auto* h = new TH1D(name.c_str(), title.c_str(),
                       static_cast<int>(xEdges.size()) - 1, xEdges.data());
    h->SetDirectory(nullptr);
    return h;
  };
  auto makeH2 = [&](const std::string& name, const std::string& title,
                    const std::vector<double>& xEdges,
                    const std::vector<double>& yEdges) -> TH2D* {
    auto* h = new TH2D(name.c_str(), title.c_str(),
                       static_cast<int>(xEdges.size()) - 1, xEdges.data(),
                       static_cast<int>(yEdges.size()) - 1, yEdges.data());
    h->SetDirectory(nullptr);
    return h;
  };

  for (std::uint8_t c = 0; c < HIST_CHAN_COUNT; ++c) {
    const std::string cname = BirksGenealogyTable::HistChanName(c);
    auto& ch = fHists[c];
    ch.h1_ekin_edep = makeH1(
        "h1_ekin_edep_" + cname,
        "Edep-weighted step E_{kin,pre} (" + cname + ");E_{kin,pre} [MeV];E_{dep} [MeV]",
        ekinEdges);
    ch.h1_ekin_de = makeH1(
        "h1_ekin_de_" + cname,
        "#DeltaE-weighted step E_{kin,pre} (" + cname + ");E_{kin,pre} [MeV];#DeltaE_{Birks} [MeV]",
        ekinEdges);
    ch.h2_q_dedx_edep = makeH2(
        "h2_q_dedx_edep_" + cname,
        "Edep-weighted q_{s} vs S_{eff} (" + cname + ");S_{eff} [MeV/mm];q_{s} = E_{vis}/E_{dep}",
        dedxEdges, qEdges);
    ch.h2_q_dedx_de = makeH2(
        "h2_q_dedx_de_" + cname,
        "#DeltaE-weighted q_{s} vs S_{eff} (" + cname + ");S_{eff} [MeV/mm];q_{s} = E_{vis}/E_{dep}",
        dedxEdges, qEdges);
    ch.h2_q_ekin_edep = makeH2(
        "h2_q_ekin_edep_" + cname,
        "Edep-weighted q_{s} vs E_{kin,pre} (" + cname + ");E_{kin,pre} [MeV];q_{s} = E_{vis}/E_{dep}",
        ekinEdges, qEdges);
    ch.h2_q_ekin_de = makeH2(
        "h2_q_ekin_de_" + cname,
        "#DeltaE-weighted q_{s} vs E_{kin,pre} (" + cname + ");E_{kin,pre} [MeV];q_{s} = E_{vis}/E_{dep}",
        ekinEdges, qEdges);
    ch.h2_q_steplen_edep = makeH2(
        "h2_q_steplen_edep_" + cname,
        "Edep-weighted q_{s} vs #Deltas (" + cname + ");#Deltas [mm];q_{s} = E_{vis}/E_{dep}",
        steplenEdges, qEdges);
    ch.h2_q_steplen_de = makeH2(
        "h2_q_steplen_de_" + cname,
        "#DeltaE-weighted q_{s} vs #Deltas (" + cname + ");#Deltas [mm];q_{s} = E_{vis}/E_{dep}",
        steplenEdges, qEdges);
    ch.h2_trkq_T0_edep = makeH2(
        "h2_trkq_T0_edep_" + cname,
        "Edep-weighted track q_{t} vs T_{0} (" + cname + ");T_{0} [MeV];q_{t} = #SigmaE_{vis}/#SigmaE_{dep}",
        ekinEdges, qEdges);
    ch.h2_trkq_T0_de = makeH2(
        "h2_trkq_T0_de_" + cname,
        "#DeltaE-weighted track q_{t} vs T_{0} (" + cname + ");T_{0} [MeV];q_{t} = #SigmaE_{vis}/#SigmaE_{dep}",
        ekinEdges, qEdges);
  }
}

void BirksStudyCollector::DeleteHistograms()
{
  for (auto& ch : fHists) {
    delete ch.h1_ekin_edep;      ch.h1_ekin_edep = nullptr;
    delete ch.h1_ekin_de;        ch.h1_ekin_de = nullptr;
    delete ch.h2_q_dedx_edep;    ch.h2_q_dedx_edep = nullptr;
    delete ch.h2_q_dedx_de;      ch.h2_q_dedx_de = nullptr;
    delete ch.h2_q_ekin_edep;    ch.h2_q_ekin_edep = nullptr;
    delete ch.h2_q_ekin_de;      ch.h2_q_ekin_de = nullptr;
    delete ch.h2_q_steplen_edep; ch.h2_q_steplen_edep = nullptr;
    delete ch.h2_q_steplen_de;   ch.h2_q_steplen_de = nullptr;
    delete ch.h2_trkq_T0_edep;   ch.h2_trkq_T0_edep = nullptr;
    delete ch.h2_trkq_T0_de;     ch.h2_trkq_T0_de = nullptr;
  }
}

void BirksStudyCollector::BeginOfEvent(const G4Event* event)
{
  if (!IsEnabled()) return;

  const int eventID = event ? event->GetEventID() : -1;
  BirksGenealogyTable::GetInstance()->BeginOfEvent(eventID);

  fEvt.Reset();
  fTrackPvtSums.clear();
  fEvt.evt_id = eventID;

  if (!event) return;

  if (const auto* evtInfo = dynamic_cast<const EventInformation*>(event->GetUserInformation())) {
    const auto metaVec = evtInfo->GetEventMetadata();
    if (!metaVec.empty()) {
      const auto& m = metaVec[0];
      fEvt.is_cc           = m.is_cc ? 1 : 0;
      fEvt.is_nc           = m.is_nc ? 1 : 0;
      fEvt.nu_pdg          = m.pdg;
      fEvt.fsl_pdg         = m.fsl_pdg;
      fEvt.int_type        = m.intType;
      fEvt.scattering_type = m.scatteringType;
      fEvt.nu_E_gev        = m.p4.e() / GeV;
      fEvt.Q2              = m.Q2;
      fEvt.xBj             = m.xBj;
      fEvt.y_true          = m.y;
      fEvt.W_true          = m.W;
      fEvt.vtx_x_mm        = m.x4.x() / mm;
      fEvt.vtx_y_mm        = m.x4.y() / mm;
      fEvt.vtx_z_mm        = m.x4.z() / mm;
      fEvt.vtx_mat_id      = static_cast<int>(BirksGenealogyTable::ClassifyMaterialName(m.vtxMatName));
      fEvt.vtx_mat_Z       = m.vtxMatZ;
      fEvt.lep_true_pdg    = m.weak_lep_pdg;
      fEvt.lep_true_E_gev  = m.weak_lep_E_mev * 1e-3;
      fEvt.lep_true_p_gev  = m.weak_lep_p_mev * 1e-3;
      fEvt.lep_true_pt_gev = m.weak_lep_pt_mev * 1e-3;
      fEvt.lep_true_eta    = m.weak_lep_eta;
    }
  }

  // Fallback vertex position for GPS single-particle gun (which leaves metadata.x4 at 0)
  if (fEvt.vtx_mat_id == MAT_UNKNOWN && event->GetNumberOfPrimaryVertex() > 0) {
    if (const G4PrimaryVertex* pv = event->GetPrimaryVertex(0)) {
      const G4ThreeVector pos = pv->GetPosition();
      fEvt.vtx_x_mm = pos.x() / mm;
      fEvt.vtx_y_mm = pos.y() / mm;
      fEvt.vtx_z_mm = pos.z() / mm;
    }
  }
}

void BirksStudyCollector::RecordNeutralHadronStep(const G4Step* step)
{
  if (!IsEnabled() || !step) return;
  const G4double edep = step->GetTotalEnergyDeposit();
  if (edep <= 0.0) return;
  const G4Track* track = step->GetTrack();
  if (!track || !track->GetParticleDefinition()) return;
  const G4int pdg = track->GetParticleDefinition()->GetPDGEncoding();
  const double edepMeV = edep / MeV;
  if (pdg == 2112) {
    fEvt.edep_neutral_n_mev += edepMeV;
  } else {
    fEvt.edep_neutral_other_mev += edepMeV;
  }
}

void BirksStudyCollector::RecordScintStep(const G4Step* step,
                                          G4double edep,
                                          G4double visEdepBirks,
                                          G4double depTimeNs,
                                          G4double peBirksOn,
                                          G4double peBirksOff)
{
  if (!IsEnabled() || !step || edep <= 0.0) return;

  const G4Track* track = step->GetTrack();
  if (!track || !track->GetParticleDefinition()) return;

  const G4int trackID = track->GetTrackID();
  const G4int pdg     = track->GetParticleDefinition()->GetPDGEncoding();
  const G4double charge = track->GetParticleDefinition()->GetPDGCharge();

  const double edepMeV = edep / MeV;
  const double rawVisMeV = visEdepBirks / MeV;
  if (!std::isfinite(edepMeV) || edepMeV <= 0.0 || !std::isfinite(rawVisMeV)) {
    G4ExceptionDescription msg;
    msg << "Event " << fEvt.evt_id << " non-finite scintillator deposit: edepMeV="
        << edepMeV << ", rawVisMeV=" << rawVisMeV;
    G4Exception("BirksStudyCollector::RecordScintStep", "NonFiniteDeposit", FatalException, msg);
  }
  if (rawVisMeV > edepMeV * (1.0 + 1e-9)) {
    fEvt.n_vis_overshoot += 1;
  }
  const double visMeV  = std::clamp(rawVisMeV, 0.0, edepMeV);
  const double deMeV   = std::max(0.0, edepMeV - visMeV);
  const double nielMeV = std::max(0.0, step->GetNonIonizingEnergyDeposit() / MeV);
  const double stepLenMm = std::max(0.0, step->GetStepLength() / mm);

  const G4StepPoint* preStep = step->GetPreStepPoint();
  const double ekinPreMeV = preStep ? std::max(0.0, preStep->GetKineticEnergy() / MeV) : 0.0;

  auto* genealogy = BirksGenealogyTable::GetInstance();
  const TrackGenealogyEntry* g = genealogy->GetEntry(trackID);
  if (!g) {
    // Defensive fallback (PreUserTrackingAction should already have registered this track)
    g = genealogy->OnPreTrack(track, nullptr);
  }
  if (!g) return;

  // Populate vtx_mat_id lazily for GPS single-particle gun events
  if (fEvt.vtx_mat_id == MAT_UNKNOWN) {
    if (const TrackGenealogyEntry* pRoot = genealogy->GetEntry(g->primary_track_id)) {
      fEvt.vtx_mat_id = static_cast<int>(pRoot->vtx_mat_id);
    } else {
      fEvt.vtx_mat_id = static_cast<int>(g->vtx_mat_id);
    }
  }

  // Record step edep for any unexpected PROC_OTHER process
  if (g->creator_proc_id == PROC_OTHER) {
    const G4VProcess* cproc = track->GetCreatorProcess();
    const std::string pname = cproc ? std::string(cproc->GetProcessName()) : std::string("NULL");
    auto& uacc = fUnknownProcSteps[pname];
    uacc.sum_edep_mev += edepMeV;
    uacc.sum_vis_mev  += visMeV;
  }

  // 1. Totals, charged/gamma split, NIEL, prompt/delayed split
  fEvt.n_scint_steps += 1;
  fEvt.edep_all_mev  += edepMeV;
  fEvt.vis_all_mev   += visMeV;
  fEvt.edep_niel_mev += nielMeV;

  if (charge != 0.0) {
    fEvt.edep_charged_mev += edepMeV;
    fEvt.vis_charged_mev  += visMeV;
  } else {
    // Only PDG==22 passes ScintSD's neutral-hadron filter
    fEvt.edep_gamma_mev += edepMeV;
    fEvt.vis_gamma_mev  += visMeV;
  }

  const bool isDelayed = (depTimeNs > GetPromptGateNs());
  if (!isDelayed) {
    fEvt.edep_prompt_mev += edepMeV;
    fEvt.vis_prompt_mev  += visMeV;
  } else {
    fEvt.edep_delayed_mev += edepMeV;
    fEvt.vis_delayed_mev  += visMeV;
  }

  // Linear optical PE means (Birks ON vs OFF, all-time vs prompt)
  if (peBirksOn > 0.0)  fEvt.sum_pe_mean_birks_on  += peBirksOn;
  if (peBirksOff > 0.0) fEvt.sum_pe_mean_birks_off += peBirksOff;
  if (!isDelayed) {
    if (peBirksOn > 0.0)  fEvt.sum_pe_mean_prompt_birks_on  += peBirksOn;
    if (peBirksOff > 0.0) fEvt.sum_pe_mean_prompt_birks_off += peBirksOff;
  }

  // 2. 4 disjoint primary-ancestry classes
  switch (static_cast<PrimaryAncestryClass>(g->ancestry_class)) {
    case PrimaryAncestryClass::kCCLepton:
      fEvt.lep_all_edep_mev += edepMeV;
      fEvt.lep_all_vis_mev  += visMeV;
      if (!isDelayed) {
        fEvt.lep_all_prompt_edep_mev += edepMeV;
        fEvt.lep_all_prompt_vis_mev  += visMeV;
      }
      if (g->isLepDirect()) {
        fEvt.lep_dir_edep_mev += edepMeV;
        fEvt.lep_dir_vis_mev  += visMeV;
      } else {
        // Disjoint first_lepton_proc sub-channels for all non-direct primary-lepton descendants
        const std::uint8_t flp = g->first_lepton_proc_id;
        const std::uint8_t flm = g->first_lepton_mat_id;
        if (flp == PROC_E_IONI || flp == PROC_MU_IONI) {
          if (flm == MAT_W) {
            fEvt.lep_proc_ioni_w_edep_mev += edepMeV;
            fEvt.lep_proc_ioni_w_vis_mev  += visMeV;
          } else if (flm == MAT_PVT) {
            fEvt.lep_proc_ioni_pvt_edep_mev += edepMeV;
            fEvt.lep_proc_ioni_pvt_vis_mev  += visMeV;
          } else {
            fEvt.lep_proc_ioni_other_edep_mev += edepMeV;
            fEvt.lep_proc_ioni_other_vis_mev  += visMeV;
          }
        } else if (flp == PROC_E_BREM || flp == PROC_MU_BREMS) {
          fEvt.lep_proc_brem_edep_mev += edepMeV;
          fEvt.lep_proc_brem_vis_mev  += visMeV;
        } else if (flp == PROC_MU_PAIR_PROD) {
          fEvt.lep_proc_pair_edep_mev += edepMeV;
          fEvt.lep_proc_pair_vis_mev  += visMeV;
        } else if (flp == PROC_ANNIHIL) {
          fEvt.lep_proc_annihil_edep_mev += edepMeV;
          fEvt.lep_proc_annihil_vis_mev  += visMeV;
        } else if (flp == PROC_MUON_NUCLEAR || flp == PROC_PHOTO_LEPTO_NUCLEAR ||
                   flp == PROC_CAPTURE_AT_REST) {
          fEvt.lep_proc_nuc_edep_mev += edepMeV;
          fEvt.lep_proc_nuc_vis_mev  += visMeV;
        } else if (flp == PROC_DECAY) {
          fEvt.lep_proc_decay_edep_mev += edepMeV;
          fEvt.lep_proc_decay_vis_mev  += visMeV;
        } else {
          fEvt.lep_proc_other_edep_mev += edepMeV;
          fEvt.lep_proc_other_vis_mev  += visMeV;
        }
      }
      if (g->isLepIoni()) {
        fEvt.lep_ioni_edep_mev += edepMeV;
        fEvt.lep_ioni_vis_mev  += visMeV;
      }
      if (g->isLepEM()) {
        fEvt.lep_em_edep_mev += edepMeV;
        fEvt.lep_em_vis_mev  += visMeV;
        if (!isDelayed) {
          fEvt.lep_em_prompt_edep_mev += edepMeV;
          fEvt.lep_em_prompt_vis_mev  += visMeV;
        }
      }
      // Primary tau decay branch partition
      switch (g->tau_decay_branch) {
        case TAU_DIRECT:
          fEvt.tau_dir_edep_mev += edepMeV;
          fEvt.tau_dir_vis_mev  += visMeV;
          break;
        case TAU_TO_E:
          fEvt.tau_e_edep_mev += edepMeV;
          fEvt.tau_e_vis_mev  += visMeV;
          break;
        case TAU_TO_MU:
          fEvt.tau_mu_edep_mev += edepMeV;
          fEvt.tau_mu_vis_mev  += visMeV;
          break;
        case TAU_TO_HAD_EM:
          fEvt.tau_had_em_edep_mev += edepMeV;
          fEvt.tau_had_em_vis_mev  += visMeV;
          break;
        case TAU_TO_HAD_NUC:
          fEvt.tau_had_nuc_edep_mev += edepMeV;
          fEvt.tau_had_nuc_vis_mev  += visMeV;
          break;
        default:
          break;
      }
      break;
    case PrimaryAncestryClass::kHadEM:
      fEvt.had_em_edep_mev += edepMeV;
      fEvt.had_em_vis_mev  += visMeV;
      break;
    case PrimaryAncestryClass::kHadNuclear:
      fEvt.had_nuc_edep_mev += edepMeV;
      fEvt.had_nuc_vis_mev  += visMeV;
      break;
    case PrimaryAncestryClass::kCharmDecay:
      fEvt.charm_edep_mev += edepMeV;
      fEvt.charm_vis_mev  += visMeV;
      break;
  }

  // 3. Immediate charged step-PDG species partition (disjoint for q != 0; gamma counted in edep_gamma)
  const PdgCat stepPdgCat = BirksGenealogyTable::ClassifyPDG(pdg);
  if (charge != 0.0) {
    const G4int absPdg = std::abs(pdg);
    if (pdg == 11) {
      fEvt.spdg_eminus_edep_mev += edepMeV;
      fEvt.spdg_eminus_vis_mev  += visMeV;
    } else if (pdg == -11) {
      fEvt.spdg_eplus_edep_mev += edepMeV;
      fEvt.spdg_eplus_vis_mev  += visMeV;
    } else if (absPdg == 13) {
      fEvt.spdg_mu_edep_mev += edepMeV;
      fEvt.spdg_mu_vis_mev  += visMeV;
    } else if (absPdg == 211) {
      fEvt.spdg_pi_edep_mev += edepMeV;
      fEvt.spdg_pi_vis_mev  += visMeV;
    } else if (absPdg == 321) {
      fEvt.spdg_k_edep_mev += edepMeV;
      fEvt.spdg_k_vis_mev  += visMeV;
    } else if (absPdg == 2212) {
      fEvt.spdg_p_edep_mev += edepMeV;
      fEvt.spdg_p_vis_mev  += visMeV;
    } else if (stepPdgCat == PDGCAT_LIGHT_ION) {
      fEvt.spdg_light_ion_edep_mev += edepMeV;
      fEvt.spdg_light_ion_vis_mev  += visMeV;
    } else if (stepPdgCat == PDGCAT_HEAVY_ION) {
      fEvt.spdg_heavy_ion_edep_mev += edepMeV;
      fEvt.spdg_heavy_ion_vis_mev  += visMeV;
    } else {
      fEvt.spdg_other_edep_mev += edepMeV;
      fEvt.spdg_other_vis_mev  += visMeV;
    }
  }

  // 4. Secondary (non-primary-CC-lepton) muon diagnostics
  if (g->ancestry_class != static_cast<std::uint8_t>(PrimaryAncestryClass::kCCLepton) &&
      std::abs(pdg) == 13) {
    fEvt.sec_mu_dir_edep_mev += edepMeV;
    fEvt.sec_mu_dir_vis_mev  += visMeV;
  }
  if (g->isSecMuTree()) {
    fEvt.sec_mu_tree_edep_mev += edepMeV;
    fEvt.sec_mu_tree_vis_mev  += visMeV;
  }

  // 5. Sparse 34-bit packed 4-level genealogy step budget
  const PdgCat parentPdgCat = (g->parent_pdg != 0)
                                  ? BirksGenealogyTable::ClassifyPDG(g->parent_pdg)
                                  : PDGCAT_OTHER;
  const PdgCat rootPdgCat   = (g->cascade_root_pdg != 0)
                                  ? BirksGenealogyTable::ClassifyPDG(g->cascade_root_pdg)
                                  : PDGCAT_OTHER;
  const std::uint64_t key = PackBudgetKey(
      g->ancestry_class,
      isDelayed ? 1u : 0u,
      static_cast<std::uint8_t>(stepPdgCat),
      static_cast<std::uint8_t>(parentPdgCat),
      g->creator_proc_id,
      static_cast<std::uint8_t>(rootPdgCat),
      g->cascade_root_proc_id,
      g->cascade_root_mat_id,
      g->vtx_mat_id,
      static_cast<std::uint8_t>(fEvt.vtx_mat_id));
  auto& bacc = fBudgetMap[key];
  bacc.sum_edep_mev   += edepMeV;
  bacc.sum_vis_mev    += visMeV;
  bacc.sum_niel_mev   += nielMeV;
  bacc.sum_steplen_mm += stepLenMm;
  bacc.n_steps        += 1;

  // 6. Per-track PVT accumulator for D3 track-level q_t vs T_0 histogram (flushed at EndOfEvent)
  const std::uint8_t chan = (g->hist_chan < HIST_CHAN_COUNT) ? g->hist_chan : HCHAN_E_OTHER;
  auto [it, inserted] = fTrackPvtSums.try_emplace(trackID);
  if (inserted) {
    it->second.birth_kin_e = g->birth_kin_e_mev;
    it->second.hist_chan   = chan;
  }
  it->second.edep_mev += edepMeV;
  it->second.vis_mev  += visMeV;

  // 7. D3 step-level histograms (weighted by edep and de = edep - vis)
  auto& ch = fHists[chan];
  if (ch.h1_ekin_edep) {
    // Clamp q slightly below 1.0 so exact q=1.0 lands in visible bin [0.99, 1.00] rather than overflow.
    const double qFill = std::min(visMeV / edepMeV, 0.999999);
    const double ionLossMeV = std::max(0.0, edepMeV - nielMeV);
    const double seff = (stepLenMm > 1e-12) ? (ionLossMeV / stepLenMm) : 1e9;

    ch.h1_ekin_edep->Fill(ekinPreMeV, edepMeV);
    ch.h1_ekin_de->Fill(ekinPreMeV, deMeV);
    ch.h2_q_dedx_edep->Fill(seff, qFill, edepMeV);
    ch.h2_q_dedx_de->Fill(seff, qFill, deMeV);
    ch.h2_q_ekin_edep->Fill(ekinPreMeV, qFill, edepMeV);
    ch.h2_q_ekin_de->Fill(ekinPreMeV, qFill, deMeV);
    ch.h2_q_steplen_edep->Fill(stepLenMm, qFill, edepMeV);
    ch.h2_q_steplen_de->Fill(stepLenMm, qFill, deMeV);
  }
}

void BirksStudyCollector::RecordScintDigiSummary(double sumPeRaw,
                                                 double sumPeSat,
                                                 int    nBarsGt0,
                                                 int    nBarsSat90,
                                                 int    nBarsSat98,
                                                 double tPromptNs)
{
  if (!IsEnabled()) return;
  fEvt.sum_pe_raw   = sumPeRaw;
  fEvt.sum_pe_sat   = sumPeSat;
  fEvt.n_bars_gt0   = nBarsGt0;
  fEvt.n_bars_sat90 = nBarsSat90;
  fEvt.n_bars_sat98 = nBarsSat98;
  fEvt.t_prompt_ns  = tPromptNs;
}

void BirksStudyCollector::RecordFaserHit(G4int trackID)
{
  if (!IsEnabled() || trackID <= 0) return;
  if (trackID == BirksGenealogyTable::GetInstance()->GetPrimaryLepTrackID()) {
    fEvt.lep_reaches_faser = 1;
  }
}

void BirksStudyCollector::AssertEventClosure() const
{
  const double tol  = 1e-9 * std::max(1.0, fEvt.edep_all_mev);
  const double vtol = 1e-9 * std::max(1.0, fEvt.vis_all_mev);

  auto fail = [&](const std::string& label, double lhs, double rhs) {
    G4ExceptionDescription msg;
    msg << "Event " << fEvt.evt_id << " closure assertion failed (" << label
        << "): lhs=" << lhs << ", rhs=" << rhs << ", diff=" << (lhs - rhs)
        << ", tol=" << tol;
    G4Exception("BirksStudyCollector::AssertEventClosure", "ClosureViolation", FatalException, msg);
  };

  if (!std::isfinite(fEvt.edep_all_mev) || !std::isfinite(fEvt.vis_all_mev) ||
      !std::isfinite(fEvt.edep_charged_mev) || !std::isfinite(fEvt.vis_charged_mev) ||
      !std::isfinite(fEvt.edep_gamma_mev) || !std::isfinite(fEvt.vis_gamma_mev) ||
      !std::isfinite(fEvt.lep_all_edep_mev) || !std::isfinite(fEvt.lep_all_vis_mev)) {
    fail("finite_event_totals", fEvt.edep_all_mev, fEvt.vis_all_mev);
  }

  if (std::fabs((fEvt.edep_charged_mev + fEvt.edep_gamma_mev) - fEvt.edep_all_mev) > tol) {
    fail("edep_charged+gamma==all", fEvt.edep_charged_mev + fEvt.edep_gamma_mev, fEvt.edep_all_mev);
  }
  if (std::fabs((fEvt.vis_charged_mev + fEvt.vis_gamma_mev) - fEvt.vis_all_mev) > vtol) {
    fail("vis_charged+gamma==all", fEvt.vis_charged_mev + fEvt.vis_gamma_mev, fEvt.vis_all_mev);
  }
  if (std::fabs((fEvt.edep_prompt_mev + fEvt.edep_delayed_mev) - fEvt.edep_all_mev) > tol) {
    fail("edep_prompt+delayed==all", fEvt.edep_prompt_mev + fEvt.edep_delayed_mev, fEvt.edep_all_mev);
  }
  if (std::fabs((fEvt.vis_prompt_mev + fEvt.vis_delayed_mev) - fEvt.vis_all_mev) > vtol) {
    fail("vis_prompt+delayed==all", fEvt.vis_prompt_mev + fEvt.vis_delayed_mev, fEvt.vis_all_mev);
  }

  const double sumAncE = fEvt.lep_all_edep_mev + fEvt.had_em_edep_mev +
                         fEvt.had_nuc_edep_mev + fEvt.charm_edep_mev;
  const double sumAncV = fEvt.lep_all_vis_mev + fEvt.had_em_vis_mev +
                         fEvt.had_nuc_vis_mev + fEvt.charm_vis_mev;
  if (std::fabs(sumAncE - fEvt.edep_all_mev) > tol) fail("ancestry_edep==all", sumAncE, fEvt.edep_all_mev);
  if (std::fabs(sumAncV - fEvt.vis_all_mev) > vtol) fail("ancestry_vis==all", sumAncV, fEvt.vis_all_mev);

  const double sumSpdgE = fEvt.spdg_eminus_edep_mev + fEvt.spdg_eplus_edep_mev +
                          fEvt.spdg_mu_edep_mev + fEvt.spdg_pi_edep_mev +
                          fEvt.spdg_k_edep_mev + fEvt.spdg_p_edep_mev +
                          fEvt.spdg_light_ion_edep_mev + fEvt.spdg_heavy_ion_edep_mev +
                          fEvt.spdg_other_edep_mev + fEvt.edep_gamma_mev;
  const double sumSpdgV = fEvt.spdg_eminus_vis_mev + fEvt.spdg_eplus_vis_mev +
                          fEvt.spdg_mu_vis_mev + fEvt.spdg_pi_vis_mev +
                          fEvt.spdg_k_vis_mev + fEvt.spdg_p_vis_mev +
                          fEvt.spdg_light_ion_vis_mev + fEvt.spdg_heavy_ion_vis_mev +
                          fEvt.spdg_other_vis_mev + fEvt.vis_gamma_mev;
  if (std::fabs(sumSpdgE - fEvt.edep_all_mev) > tol) fail("spdg_edep+gamma==all", sumSpdgE, fEvt.edep_all_mev);
  if (std::fabs(sumSpdgV - fEvt.vis_all_mev) > vtol) fail("spdg_vis+gamma==all", sumSpdgV, fEvt.vis_all_mev);

  if (fEvt.lep_dir_edep_mev > fEvt.lep_ioni_edep_mev + tol)   fail("lep_dir<=lep_ioni edep", fEvt.lep_dir_edep_mev, fEvt.lep_ioni_edep_mev);
  if (fEvt.lep_ioni_edep_mev > fEvt.lep_em_edep_mev + tol)    fail("lep_ioni<=lep_em edep", fEvt.lep_ioni_edep_mev, fEvt.lep_em_edep_mev);
  if (fEvt.lep_em_edep_mev > fEvt.lep_all_edep_mev + tol)     fail("lep_em<=lep_all edep", fEvt.lep_em_edep_mev, fEvt.lep_all_edep_mev);
  if (fEvt.lep_dir_vis_mev > fEvt.lep_ioni_vis_mev + vtol)    fail("lep_dir<=lep_ioni vis", fEvt.lep_dir_vis_mev, fEvt.lep_ioni_vis_mev);
  if (fEvt.lep_ioni_vis_mev > fEvt.lep_em_vis_mev + vtol)     fail("lep_ioni<=lep_em vis", fEvt.lep_ioni_vis_mev, fEvt.lep_em_vis_mev);
  if (fEvt.lep_em_vis_mev > fEvt.lep_all_vis_mev + vtol)      fail("lep_em<=lep_all vis", fEvt.lep_em_vis_mev, fEvt.lep_all_vis_mev);

  if (fEvt.vis_all_mev < -vtol || fEvt.vis_all_mev > fEvt.edep_all_mev + tol) {
    fail("0<=vis_all<=edep_all", fEvt.vis_all_mev, fEvt.edep_all_mev);
  }

  const double sumLepProcE = fEvt.lep_dir_edep_mev +
                             fEvt.lep_proc_ioni_w_edep_mev +
                             fEvt.lep_proc_ioni_pvt_edep_mev +
                             fEvt.lep_proc_ioni_other_edep_mev +
                             fEvt.lep_proc_brem_edep_mev +
                             fEvt.lep_proc_pair_edep_mev +
                             fEvt.lep_proc_annihil_edep_mev +
                             fEvt.lep_proc_nuc_edep_mev +
                             fEvt.lep_proc_decay_edep_mev +
                             fEvt.lep_proc_other_edep_mev;
  const double sumLepProcV = fEvt.lep_dir_vis_mev +
                             fEvt.lep_proc_ioni_w_vis_mev +
                             fEvt.lep_proc_ioni_pvt_vis_mev +
                             fEvt.lep_proc_ioni_other_vis_mev +
                             fEvt.lep_proc_brem_vis_mev +
                             fEvt.lep_proc_pair_vis_mev +
                             fEvt.lep_proc_annihil_vis_mev +
                             fEvt.lep_proc_nuc_vis_mev +
                             fEvt.lep_proc_decay_vis_mev +
                             fEvt.lep_proc_other_vis_mev;
  if (std::fabs(sumLepProcE - fEvt.lep_all_edep_mev) > tol) fail("lep_dir+proc_edep==lep_all", sumLepProcE, fEvt.lep_all_edep_mev);
  if (std::fabs(sumLepProcV - fEvt.lep_all_vis_mev) > vtol) fail("lep_dir+proc_vis==lep_all", sumLepProcV, fEvt.lep_all_vis_mev);

  if (std::abs(fEvt.lep_true_pdg) == 15) {
    const double sumTauE = fEvt.tau_dir_edep_mev + fEvt.tau_e_edep_mev + fEvt.tau_mu_edep_mev +
                           fEvt.tau_had_em_edep_mev + fEvt.tau_had_nuc_edep_mev;
    const double sumTauV = fEvt.tau_dir_vis_mev + fEvt.tau_e_vis_mev + fEvt.tau_mu_vis_mev +
                           fEvt.tau_had_em_vis_mev + fEvt.tau_had_nuc_vis_mev;
    if (std::fabs(sumTauE - fEvt.lep_all_edep_mev) > tol) fail("tau_branches_edep==lep_all", sumTauE, fEvt.lep_all_edep_mev);
    if (std::fabs(sumTauV - fEvt.lep_all_vis_mev) > vtol) fail("tau_branches_vis==lep_all", sumTauV, fEvt.lep_all_vis_mev);
  }
}

void BirksStudyCollector::EndOfEvent(const G4Event* event)
{
  if (!IsEnabled()) return;

  if (event && fEvt.evt_id < 0) {
    fEvt.evt_id = event->GetEventID();
  }

  const auto* genealogy = BirksGenealogyTable::GetInstance();
  fEvt.lep_track_id           = genealogy->GetPrimaryLepTrackID();
  fEvt.tau_lep_daughter_pdg   = genealogy->GetTauLepDaughterPDG();
  fEvt.tau_lep_daughter_E_gev = genealogy->GetTauLepDaughterEMeV() * 1e-3;
  fEvt.n_tracks_total         = static_cast<int>(genealogy->GetNumRegisteredTracks());

  if (genealogy->HasGunFallbackLepton()) {
    fEvt.lep_true_pdg    = genealogy->GetGunFallbackLepPDG();
    fEvt.lep_true_E_gev  = genealogy->GetGunFallbackLepEMeV() * 1e-3;
    fEvt.lep_true_p_gev  = genealogy->GetGunFallbackLepPMeV() * 1e-3;
    fEvt.lep_true_pt_gev = genealogy->GetGunFallbackLepPtMeV() * 1e-3;
    fEvt.lep_true_eta    = genealogy->GetGunFallbackLepEta();
  }
  if (fEvt.vtx_mat_id == MAT_UNKNOWN) {
    const G4int refId = (fEvt.lep_track_id > 0) ? fEvt.lep_track_id : 1;
    if (const TrackGenealogyEntry* ref = genealogy->GetEntry(refId)) {
      fEvt.vtx_mat_id = static_cast<int>(ref->vtx_mat_id);
    }
  }

  // Flush per-track PVT totals into D3 track-level histograms & verify track-sum closure
  double sumTrackEdep = 0.0;
  for (const auto& [tid, acc] : fTrackPvtSums) {
    (void)tid;
    if (acc.edep_mev <= 0.0) continue;
    sumTrackEdep += acc.edep_mev;
    const double qTrack = std::min(std::clamp(acc.vis_mev / acc.edep_mev, 0.0, 1.0), 0.999999);
    const double deTrack = std::max(0.0, acc.edep_mev - acc.vis_mev);
    const std::uint8_t chan = (acc.hist_chan < HIST_CHAN_COUNT) ? acc.hist_chan : HCHAN_E_OTHER;
    auto& ch = fHists[chan];
    if (ch.h2_trkq_T0_edep) {
      ch.h2_trkq_T0_edep->Fill(static_cast<double>(acc.birth_kin_e), qTrack, acc.edep_mev);
      ch.h2_trkq_T0_de->Fill(static_cast<double>(acc.birth_kin_e), qTrack, deTrack);
    }
  }

  const double tol = 1e-9 * std::max(1.0, fEvt.edep_all_mev);
  if (std::fabs(sumTrackEdep - fEvt.edep_all_mev) > tol) {
    G4ExceptionDescription msg;
    msg << "Event " << fEvt.evt_id << " track-sum closure failed: sumTrackEdep="
        << sumTrackEdep << " != edep_all_mev=" << fEvt.edep_all_mev;
    G4Exception("BirksStudyCollector::EndOfEvent", "TrackClosureViolation", FatalException, msg);
  }

  AssertEventClosure();

  if (fBirksEvtTree) {
    fBirksEvtTree->Fill();
  }
  fTrackPvtSums.clear();
}

void BirksStudyCollector::WriteBudgetTree(TFile* file) const
{
  file->cd();
  auto* tree = new TTree("genealogy_budget", "Sparse 4-level scintillator energy-deposit genealogy budget");

  int          ancestry_class  = 0;
  int          is_delayed      = 0;
  int          step_pdg_cat    = 0;
  int          parent_pdg_cat  = 0;
  int          creator_proc_id = 0;
  int          root_pdg_cat    = 0;
  int          root_proc_id    = 0;
  int          root_mat_id     = 0;
  int          birth_mat_id    = 0;
  int          vtx_mat_id      = 0;
  double       sum_edep_mev    = 0.0;
  double       sum_vis_mev     = 0.0;
  double       sum_niel_mev    = 0.0;
  double       sum_steplen_mm  = 0.0;
  Long64_t     n_steps         = 0;

  tree->Branch("ancestry_class",  &ancestry_class,  "ancestry_class/I");
  tree->Branch("is_delayed",      &is_delayed,      "is_delayed/I");
  tree->Branch("step_pdg_cat",    &step_pdg_cat,    "step_pdg_cat/I");
  tree->Branch("parent_pdg_cat",  &parent_pdg_cat,  "parent_pdg_cat/I");
  tree->Branch("creator_proc_id", &creator_proc_id, "creator_proc_id/I");
  tree->Branch("root_pdg_cat",    &root_pdg_cat,    "root_pdg_cat/I");
  tree->Branch("root_proc_id",    &root_proc_id,    "root_proc_id/I");
  tree->Branch("root_mat_id",     &root_mat_id,     "root_mat_id/I");
  tree->Branch("birth_mat_id",    &birth_mat_id,    "birth_mat_id/I");
  tree->Branch("vtx_mat_id",      &vtx_mat_id,      "vtx_mat_id/I");
  tree->Branch("sum_edep_mev",    &sum_edep_mev,    "sum_edep_mev/D");
  tree->Branch("sum_vis_mev",     &sum_vis_mev,     "sum_vis_mev/D");
  tree->Branch("sum_niel_mev",    &sum_niel_mev,    "sum_niel_mev/D");
  tree->Branch("sum_steplen_mm",  &sum_steplen_mm,  "sum_steplen_mm/D");
  tree->Branch("n_steps",         &n_steps,         "n_steps/L");

  // Deterministic ordering by packed key
  std::vector<std::uint64_t> keys;
  keys.reserve(fBudgetMap.size());
  for (const auto& kv : fBudgetMap) keys.push_back(kv.first);
  std::sort(keys.begin(), keys.end());

  for (const std::uint64_t key : keys) {
    const UnpackedBudgetKey u = UnpackBudgetKey(key);
    const BudgetAccum& acc = fBudgetMap.at(key);
    ancestry_class  = u.ancestry;
    is_delayed      = u.isDelayed;
    step_pdg_cat    = u.stepPdgCat;
    parent_pdg_cat  = u.parentPdgCat;
    creator_proc_id = u.creatorProc;
    root_pdg_cat    = u.rootPdgCat;
    root_proc_id    = u.rootProc;
    root_mat_id     = u.rootMat;
    birth_mat_id    = u.birthMat;
    vtx_mat_id      = u.vtxMat;
    sum_edep_mev    = acc.sum_edep_mev;
    sum_vis_mev     = acc.sum_vis_mev;
    sum_niel_mev    = acc.sum_niel_mev;
    sum_steplen_mm  = acc.sum_steplen_mm;
    n_steps         = static_cast<Long64_t>(acc.n_steps);
    tree->Fill();
  }

  tree->Write();
  tree->ResetBranchAddresses();
  delete tree;
}

void BirksStudyCollector::WriteUnknownProcsTree(TFile* file) const
{
  file->cd();
  auto* tree = new TTree("unknown_procs", "Unmatched Geant4 creator processes audit table");

  std::string proc_name;
  Long64_t    n_tracks     = 0;
  double      sum_edep_mev = 0.0;
  double      sum_vis_mev  = 0.0;

  tree->Branch("proc_name",    &proc_name);
  tree->Branch("n_tracks",     &n_tracks,     "n_tracks/L");
  tree->Branch("sum_edep_mev", &sum_edep_mev, "sum_edep_mev/D");
  tree->Branch("sum_vis_mev",  &sum_vis_mev,  "sum_vis_mev/D");

  const auto& trackUnknowns = BirksGenealogyTable::GetInstance()->GetUnknownProcs();
  std::vector<std::string> names;
  names.reserve(trackUnknowns.size() + fUnknownProcSteps.size());
  for (const auto& kv : trackUnknowns) names.push_back(kv.first);
  for (const auto& kv : fUnknownProcSteps) {
    if (trackUnknowns.find(kv.first) == trackUnknowns.end()) {
      names.push_back(kv.first);
    }
  }
  std::sort(names.begin(), names.end());

  for (const auto& nm : names) {
    proc_name = nm;
    const auto tIt = trackUnknowns.find(nm);
    n_tracks = (tIt != trackUnknowns.end()) ? static_cast<Long64_t>(tIt->second) : 0;
    const auto sIt = fUnknownProcSteps.find(nm);
    sum_edep_mev = (sIt != fUnknownProcSteps.end()) ? sIt->second.sum_edep_mev : 0.0;
    sum_vis_mev  = (sIt != fUnknownProcSteps.end()) ? sIt->second.sum_vis_mev  : 0.0;
    tree->Fill();
  }

  tree->Write();
  tree->ResetBranchAddresses();
  delete tree;
}

void BirksStudyCollector::WriteDictTree(TFile* file) const
{
  file->cd();
  auto* tree = new TTree("birks_dict", "Single-source-of-truth integer enum dictionary");

  std::string dict_kind;
  int         code = 0;
  std::string name;

  tree->Branch("dict_kind", &dict_kind);
  tree->Branch("code",      &code, "code/I");
  tree->Branch("name",      &name);

  auto emit = [&](const char* kind, int c, const char* nm) {
    dict_kind = kind;
    code      = c;
    name      = nm;
    tree->Fill();
  };

  for (int i = 0; i < MAT_COUNT; ++i)        emit("mat",        i, BirksGenealogyTable::MatIDName(static_cast<std::uint8_t>(i)));
  for (int i = 0; i < PROC_COUNT; ++i)       emit("proc",       i, BirksGenealogyTable::ProcIDName(static_cast<std::uint8_t>(i)));
  for (int i = 0; i < PDGCAT_COUNT; ++i)     emit("pdg_cat",    i, BirksGenealogyTable::PdgCatName(static_cast<std::uint8_t>(i)));
  for (int i = 0; i < 4; ++i)                emit("ancestry",   i, BirksGenealogyTable::AncestryClassName(static_cast<std::uint8_t>(i)));
  for (int i = 0; i < TAU_BRANCH_COUNT; ++i) emit("tau_branch", i, BirksGenealogyTable::TauBranchName(static_cast<std::uint8_t>(i)));
  for (int i = 0; i < HIST_CHAN_COUNT; ++i)  emit("hist_chan",  i, BirksGenealogyTable::HistChanName(static_cast<std::uint8_t>(i)));

  tree->Write();
  tree->ResetBranchAddresses();
  delete tree;
}

void BirksStudyCollector::WriteHistograms(TFile* file)
{
  TDirectory* hDir = file->mkdir("BirksHists", "D3 Birks microphysics histograms", kTRUE);
  if (!hDir) {
    DeleteHistograms();
    return;
  }
  hDir->cd();
  for (auto& ch : fHists) {
    if (ch.h1_ekin_edep)      ch.h1_ekin_edep->Write();
    if (ch.h1_ekin_de)        ch.h1_ekin_de->Write();
    if (ch.h2_q_dedx_edep)    ch.h2_q_dedx_edep->Write();
    if (ch.h2_q_dedx_de)      ch.h2_q_dedx_de->Write();
    if (ch.h2_q_ekin_edep)    ch.h2_q_ekin_edep->Write();
    if (ch.h2_q_ekin_de)      ch.h2_q_ekin_de->Write();
    if (ch.h2_q_steplen_edep) ch.h2_q_steplen_edep->Write();
    if (ch.h2_q_steplen_de)   ch.h2_q_steplen_de->Write();
    if (ch.h2_trkq_T0_edep)   ch.h2_trkq_T0_edep->Write();
    if (ch.h2_trkq_T0_de)     ch.h2_trkq_T0_de->Write();
  }
  DeleteHistograms();
}

void BirksStudyCollector::EndOfRun(TFile* file)
{
  if (!IsEnabled() || !file) return;

  TDirectory* prevDir = gDirectory;
  file->cd();

  if (fBirksEvtTree) {
    fBirksEvtTree->Write();
    fBirksEvtTree = nullptr; // owned by TFile
  }
  WriteBudgetTree(file);
  WriteUnknownProcsTree(file);
  WriteDictTree(file);
  WriteHistograms(file);

  fBudgetMap.clear();
  fUnknownProcSteps.clear();
  fTrackPvtSums.clear();

  if (prevDir) prevDir->cd();
}

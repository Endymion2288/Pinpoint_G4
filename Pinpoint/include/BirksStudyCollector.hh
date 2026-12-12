#ifndef PINPOINT_BIRKS_STUDY_COLLECTOR_HH
#define PINPOINT_BIRKS_STUDY_COLLECTOR_HH

#include <array>
#include <cstdint>
#include <string>
#include <unordered_map>

#include "BirksGenealogy.hh"
#include "G4Types.hh"

class G4Event;
class G4Step;
class TFile;
class TH1D;
class TH2D;
class TTree;

// Symmetric 34-bit bit-packed key for sparse per-run 4-level genealogy step budget.
// Bit layout (zero overlap, bits 0..33):
//   [ 0.. 1] ancestry     (2 bits, 0..3)
//   [ 2]     isDelayed    (1 bit,  0..1)
//   [ 3.. 6] stepPdgCat   (4 bits, 0..12)
//   [ 7..10] parentPdgCat (4 bits, 0..12)
//   [11..15] creatorProc  (5 bits, 0..24)
//   [16..19] rootPdgCat   (4 bits, 0..12)
//   [20..24] rootProc     (5 bits, 0..24)
//   [25..27] rootMat      (3 bits, 0..6)
//   [28..30] birthMat     (3 bits, 0..6)
//   [31..33] vtxMat       (3 bits, 0..6)
inline std::uint64_t PackBudgetKey(std::uint8_t ancestry,
                                   std::uint8_t isDelayed,
                                   std::uint8_t stepPdgCat,
                                   std::uint8_t parentPdgCat,
                                   std::uint8_t creatorProc,
                                   std::uint8_t rootPdgCat,
                                   std::uint8_t rootProc,
                                   std::uint8_t rootMat,
                                   std::uint8_t birthMat,
                                   std::uint8_t vtxMat)
{
  return (static_cast<std::uint64_t>(ancestry     & 0x03u) <<  0) |
         (static_cast<std::uint64_t>(isDelayed    & 0x01u) <<  2) |
         (static_cast<std::uint64_t>(stepPdgCat   & 0x0Fu) <<  3) |
         (static_cast<std::uint64_t>(parentPdgCat & 0x0Fu) <<  7) |
         (static_cast<std::uint64_t>(creatorProc  & 0x1Fu) << 11) |
         (static_cast<std::uint64_t>(rootPdgCat   & 0x0Fu) << 16) |
         (static_cast<std::uint64_t>(rootProc     & 0x1Fu) << 20) |
         (static_cast<std::uint64_t>(rootMat      & 0x07u) << 25) |
         (static_cast<std::uint64_t>(birthMat     & 0x07u) << 28) |
         (static_cast<std::uint64_t>(vtxMat       & 0x07u) << 31);
}

struct UnpackedBudgetKey
{
  std::uint8_t ancestry     = 0;
  std::uint8_t isDelayed    = 0;
  std::uint8_t stepPdgCat   = 0;
  std::uint8_t parentPdgCat = 0;
  std::uint8_t creatorProc  = 0;
  std::uint8_t rootPdgCat   = 0;
  std::uint8_t rootProc     = 0;
  std::uint8_t rootMat      = 0;
  std::uint8_t birthMat     = 0;
  std::uint8_t vtxMat       = 0;
};

inline UnpackedBudgetKey UnpackBudgetKey(std::uint64_t key)
{
  UnpackedBudgetKey u;
  u.ancestry     = static_cast<std::uint8_t>((key >>  0) & 0x03u);
  u.isDelayed    = static_cast<std::uint8_t>((key >>  2) & 0x01u);
  u.stepPdgCat   = static_cast<std::uint8_t>((key >>  3) & 0x0Fu);
  u.parentPdgCat = static_cast<std::uint8_t>((key >>  7) & 0x0Fu);
  u.creatorProc  = static_cast<std::uint8_t>((key >> 11) & 0x1Fu);
  u.rootPdgCat   = static_cast<std::uint8_t>((key >> 16) & 0x0Fu);
  u.rootProc     = static_cast<std::uint8_t>((key >> 20) & 0x1Fu);
  u.rootMat      = static_cast<std::uint8_t>((key >> 25) & 0x07u);
  u.birthMat     = static_cast<std::uint8_t>((key >> 28) & 0x07u);
  u.vtxMat       = static_cast<std::uint8_t>((key >> 31) & 0x07u);
  return u;
}

struct BudgetAccum
{
  double       sum_edep_mev   = 0.0;
  double       sum_vis_mev    = 0.0;
  double       sum_niel_mev   = 0.0;
  double       sum_steplen_mm = 0.0;
  std::int64_t n_steps        = 0;
};

struct TrackPvtAccum
{
  double       edep_mev    = 0.0;
  double       vis_mev     = 0.0;
  float        birth_kin_e = 0.0f;
  std::uint8_t hist_chan   = HCHAN_E_OTHER;
};

struct UnknownProcStepAccum
{
  double sum_edep_mev = 0.0;
  double sum_vis_mev  = 0.0;
};

// Strictly 1-row-per-event scalar record streamed to birks_events TTree.
struct BirksEventRecord
{
  // Event & generator truth
  int    evt_id                 = -1;
  int    is_cc                  = 0;
  int    is_nc                  = 0;
  int    nu_pdg                 = 0;
  int    fsl_pdg                = 0;
  int    int_type               = -1;
  int    scattering_type        = -1;
  double nu_E_gev               = 0.0;
  double Q2                     = -1.0;
  double xBj                    = 0.0;
  double y_true                 = -1.0;
  double W_true                 = -1.0;
  double vtx_x_mm               = 0.0;
  double vtx_y_mm               = 0.0;
  double vtx_z_mm               = 0.0;
  int    vtx_mat_id             = MAT_UNKNOWN;
  int    vtx_mat_Z              = -1;
  int    lep_track_id           = -1;
  int    lep_true_pdg           = 0;
  double lep_true_E_gev         = 0.0;
  double lep_true_p_gev         = 0.0;
  double lep_true_pt_gev        = 0.0;
  double lep_true_eta           = 0.0;
  int    lep_reaches_faser      = 0;
  int    tau_lep_daughter_pdg   = 0;
  double tau_lep_daughter_E_gev = 0.0;

  // Total scintillator deposits, charged/gamma split, neutral & NIEL diagnostics
  double edep_all_mev           = 0.0;
  double vis_all_mev            = 0.0;
  double edep_charged_mev       = 0.0;
  double vis_charged_mev        = 0.0;
  double edep_gamma_mev         = 0.0;
  double vis_gamma_mev          = 0.0;
  double edep_niel_mev          = 0.0;
  double edep_neutral_n_mev     = 0.0;
  double edep_neutral_other_mev = 0.0;
  double edep_prompt_mev        = 0.0;
  double vis_prompt_mev         = 0.0;
  double edep_delayed_mev       = 0.0;
  double vis_delayed_mev        = 0.0;
  int    n_scint_steps          = 0;
  int    n_tracks_total         = 0;
  int    n_vis_overshoot        = 0;

  // 4 disjoint primary-ancestry classes (lep_all + had_em + had_nuc + charm == all)
  double lep_all_edep_mev        = 0.0;
  double lep_all_vis_mev         = 0.0;
  double had_em_edep_mev         = 0.0;
  double had_em_vis_mev          = 0.0;
  double had_nuc_edep_mev        = 0.0;
  double had_nuc_vis_mev         = 0.0;
  double charm_edep_mev          = 0.0;
  double charm_vis_mev           = 0.0;
  double lep_em_prompt_edep_mev  = 0.0;
  double lep_em_prompt_vis_mev   = 0.0;
  double lep_all_prompt_edep_mev = 0.0;
  double lep_all_prompt_vis_mev  = 0.0;

  // Primary-lepton attribution scopes: lep_dir <= lep_ioni <= lep_em <= lep_all
  double lep_dir_edep_mev  = 0.0;
  double lep_dir_vis_mev   = 0.0;
  double lep_ioni_edep_mev = 0.0;
  double lep_ioni_vis_mev  = 0.0;
  double lep_em_edep_mev   = 0.0;
  double lep_em_vis_mev    = 0.0;

  // Primary-lepton first_lepton_proc disjoint breakdown (lep_dir + sum(lep_proc_*) == lep_all)
  double lep_proc_ioni_w_edep_mev     = 0.0;
  double lep_proc_ioni_w_vis_mev      = 0.0;
  double lep_proc_ioni_pvt_edep_mev   = 0.0;
  double lep_proc_ioni_pvt_vis_mev    = 0.0;
  double lep_proc_ioni_other_edep_mev = 0.0;
  double lep_proc_ioni_other_vis_mev  = 0.0;
  double lep_proc_brem_edep_mev       = 0.0;
  double lep_proc_brem_vis_mev        = 0.0;
  double lep_proc_pair_edep_mev       = 0.0;
  double lep_proc_pair_vis_mev        = 0.0;
  double lep_proc_annihil_edep_mev    = 0.0;
  double lep_proc_annihil_vis_mev     = 0.0;
  double lep_proc_nuc_edep_mev        = 0.0;
  double lep_proc_nuc_vis_mev         = 0.0;
  double lep_proc_decay_edep_mev      = 0.0;
  double lep_proc_decay_vis_mev       = 0.0;
  double lep_proc_other_edep_mev      = 0.0;
  double lep_proc_other_vis_mev       = 0.0;

  // Primary tau decay branches (disjoint partition of lep_all when |lep_true_pdg| == 15)
  double tau_dir_edep_mev     = 0.0;
  double tau_dir_vis_mev      = 0.0;
  double tau_e_edep_mev       = 0.0;
  double tau_e_vis_mev        = 0.0;
  double tau_mu_edep_mev      = 0.0;
  double tau_mu_vis_mev       = 0.0;
  double tau_had_em_edep_mev  = 0.0;
  double tau_had_em_vis_mev   = 0.0;
  double tau_had_nuc_edep_mev = 0.0;
  double tau_had_nuc_vis_mev  = 0.0;

  // Immediate charged step-PDG species (sum(spdg_*) + edep_gamma == edep_all)
  double spdg_eminus_edep_mev    = 0.0;
  double spdg_eminus_vis_mev     = 0.0;
  double spdg_eplus_edep_mev     = 0.0;
  double spdg_eplus_vis_mev      = 0.0;
  double spdg_mu_edep_mev        = 0.0;
  double spdg_mu_vis_mev         = 0.0;
  double spdg_pi_edep_mev        = 0.0;
  double spdg_pi_vis_mev         = 0.0;
  double spdg_k_edep_mev         = 0.0;
  double spdg_k_vis_mev          = 0.0;
  double spdg_p_edep_mev         = 0.0;
  double spdg_p_vis_mev          = 0.0;
  double spdg_light_ion_edep_mev = 0.0;
  double spdg_light_ion_vis_mev  = 0.0;
  double spdg_heavy_ion_edep_mev = 0.0;
  double spdg_heavy_ion_vis_mev  = 0.0;
  double spdg_other_edep_mev     = 0.0;
  double spdg_other_vis_mev      = 0.0;

  // Secondary (non-primary-CC-lepton) muon diagnostics
  double sec_mu_dir_edep_mev  = 0.0;
  double sec_mu_dir_vis_mev   = 0.0;
  double sec_mu_tree_edep_mev = 0.0;
  double sec_mu_tree_vis_mev  = 0.0;

  // Optical & SiPM digitization control summary (D5)
  double sum_pe_mean_birks_on         = 0.0;
  double sum_pe_mean_birks_off        = 0.0;
  double sum_pe_mean_prompt_birks_on  = 0.0;
  double sum_pe_mean_prompt_birks_off = 0.0;
  double sum_pe_raw                   = 0.0;
  double sum_pe_sat                   = 0.0;
  int    n_bars_gt0                   = 0;
  int    n_bars_sat90                 = 0;
  int    n_bars_sat98                 = 0;
  double t_prompt_ns                  = -999.0;

  void Reset() { *this = BirksEventRecord{}; }
};

class BirksStudyCollector
{
  public:
    static BirksStudyCollector* GetInstance();

    // Runtime configuration parsed once from environment variables.
    static bool   IsEnabled();
    static bool   IsBirksOnlyOutput();
    static double GetPromptGateNs();

    // Lifecycle hooks invoked from AnalysisManager / EventAction.
    void BeginOfRun(TFile* file);
    void BeginOfEvent(const G4Event* event);
    void EndOfEvent(const G4Event* event);
    void EndOfRun(TFile* file);

    // Hot-path SD hooks invoked from ScintSD & FaserSD.
    void RecordNeutralHadronStep(const G4Step* step);
    void RecordScintStep(const G4Step* step,
                         G4double edep,
                         G4double visEdepBirks,
                         G4double depTimeNs,
                         G4double peBirksOn,
                         G4double peBirksOff);
    void RecordScintDigiSummary(double sumPeRaw,
                                double sumPeSat,
                                int    nBarsGt0,
                                int    nBarsSat90,
                                int    nBarsSat98,
                                double tPromptNs);
    void RecordFaserHit(G4int trackID);

  private:
    BirksStudyCollector() = default;
    ~BirksStudyCollector();
    BirksStudyCollector(const BirksStudyCollector&) = delete;
    BirksStudyCollector& operator=(const BirksStudyCollector&) = delete;

    void BookEventTree(TFile* file);
    void BookHistograms();
    void DeleteHistograms();
    void AssertEventClosure() const;
    void WriteBudgetTree(TFile* file) const;
    void WriteUnknownProcsTree(TFile* file) const;
    void WriteDictTree(TFile* file) const;
    void WriteHistograms(TFile* file);

    struct ChannelHists
    {
      TH1D* h1_ekin_edep      = nullptr;
      TH1D* h1_ekin_de        = nullptr;
      TH2D* h2_q_dedx_edep    = nullptr;
      TH2D* h2_q_dedx_de      = nullptr;
      TH2D* h2_q_ekin_edep    = nullptr;
      TH2D* h2_q_ekin_de      = nullptr;
      TH2D* h2_q_steplen_edep = nullptr;
      TH2D* h2_q_steplen_de   = nullptr;
      TH2D* h2_trkq_T0_edep   = nullptr;
      TH2D* h2_trkq_T0_de     = nullptr;
    };

    TTree* fBirksEvtTree = nullptr;
    BirksEventRecord fEvt{};

    std::unordered_map<std::int32_t, TrackPvtAccum> fTrackPvtSums;
    std::unordered_map<std::uint64_t, BudgetAccum>  fBudgetMap;
    std::unordered_map<std::string, UnknownProcStepAccum> fUnknownProcSteps;
    std::array<ChannelHists, HIST_CHAN_COUNT>       fHists{};
};

#endif // PINPOINT_BIRKS_STUDY_COLLECTOR_HH

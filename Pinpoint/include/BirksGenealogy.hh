#ifndef PINPOINT_BIRKS_GENEALOGY_HH
#define PINPOINT_BIRKS_GENEALOGY_HH

#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "G4Types.hh"
#include "PrimaryParticleInfo.hh"

class EventInformation;
class G4Material;
class G4Track;
class G4VProcess;

// Compact material categories exported via birks_dict TTree.
enum MatID : std::uint8_t
{
  MAT_UNKNOWN  = 0,
  MAT_W        = 1,
  MAT_PVT      = 2,
  MAT_AL       = 3,
  MAT_SI       = 4,
  MAT_SMCO     = 5,
  MAT_AIROTHER = 6,
  MAT_COUNT    = 7
};

// Compact creator/reaction process categories verified against Geant4 11.3.0 (LCG_107) headers.
enum ProcID : std::uint8_t
{
  PROC_PRIMARY             = 0,
  PROC_E_IONI              = 1,
  PROC_E_BREM              = 2,
  PROC_COMPT               = 3,
  PROC_CONV                = 4,
  PROC_PHOT                = 5,
  PROC_ANNIHIL             = 6,
  PROC_OTHER_EM            = 7,
  PROC_MU_IONI             = 8,
  PROC_MU_BREMS            = 9,
  PROC_MU_PAIR_PROD        = 10,
  PROC_MUON_NUCLEAR        = 11,
  PROC_H_IONI              = 12,
  PROC_ION_IONI            = 13,
  PROC_H_BREMS_PAIR        = 14,
  PROC_HAD_ELASTIC         = 15,
  PROC_NEUTRON_INELASTIC   = 16,
  PROC_PROTON_INELASTIC    = 17,
  PROC_PION_INELASTIC      = 18,
  PROC_OTHER_HAD_INELASTIC = 19,
  PROC_N_CAPTURE           = 20,
  PROC_PHOTO_LEPTO_NUCLEAR = 21,
  PROC_CAPTURE_AT_REST     = 22,
  PROC_DECAY               = 23,
  PROC_OTHER               = 24,
  PROC_COUNT               = 25
};

// Compact particle species categories for 64-bit BudgetKey packing.
enum PdgCat : std::uint8_t
{
  PDGCAT_OTHER     = 0,
  PDGCAT_EMINUS    = 1,
  PDGCAT_EPLUS     = 2,
  PDGCAT_GAMMA     = 3,
  PDGCAT_MU        = 4,
  PDGCAT_PI_CH     = 5,
  PDGCAT_PI0_ETA   = 6,
  PDGCAT_K         = 7,
  PDGCAT_PROTON    = 8,
  PDGCAT_NEUTRON   = 9,
  PDGCAT_LIGHT_ION = 10,
  PDGCAT_HEAVY_ION = 11,
  PDGCAT_TAU_CHARM = 12,
  PDGCAT_COUNT     = 13
};

// Primary tau decay branch classification (inherited down the decay tree).
enum TauDecayBranch : std::uint8_t
{
  TAU_NONE         = 0,
  TAU_DIRECT       = 1,
  TAU_TO_E         = 2,
  TAU_TO_MU        = 3,
  TAU_TO_HAD_EM    = 4,
  TAU_TO_HAD_NUC   = 5,
  TAU_BRANCH_COUNT = 6
};

// Precomputed per-track histogram channel (0..10) for D3 microphysics histograms.
enum HistChan : std::uint8_t
{
  HCHAN_E_PRIM_E  = 0,
  HCHAN_E_HAD_PI0 = 1,
  HCHAN_E_PRIM_MU = 2,
  HCHAN_E_OTHER   = 3,
  HCHAN_MU_PRIM   = 4,
  HCHAN_MU_SEC    = 5,
  HCHAN_PI_K      = 6,
  HCHAN_PROTON    = 7,
  HCHAN_LIGHT_ION = 8,
  HCHAN_HEAVY_ION = 9,
  HCHAN_GAMMA     = 10,
  HIST_CHAN_COUNT = 11
};

// Flat 40-byte per-track 4-level genealogy record indexed directly by Geant4 trackID.
struct TrackGenealogyEntry
{
  static constexpr std::uint8_t kFlagValid     = static_cast<std::uint8_t>(1u << 0);
  static constexpr std::uint8_t kFlagLepDir    = static_cast<std::uint8_t>(1u << 1);
  static constexpr std::uint8_t kFlagLepIoni   = static_cast<std::uint8_t>(1u << 2);
  static constexpr std::uint8_t kFlagLepEM     = static_cast<std::uint8_t>(1u << 3);
  static constexpr std::uint8_t kFlagLepAll    = static_cast<std::uint8_t>(1u << 4);
  static constexpr std::uint8_t kFlagFromCharm = static_cast<std::uint8_t>(1u << 5);
  static constexpr std::uint8_t kFlagFromTau   = static_cast<std::uint8_t>(1u << 6);
  static constexpr std::uint8_t kFlagSecMuTree = static_cast<std::uint8_t>(1u << 7);

  std::int32_t pdg                  = 0;
  std::int32_t parent_id            = -1;
  std::int32_t parent_pdg           = 0;
  std::int32_t primary_track_id     = -1;
  std::int32_t primary_pdg          = 0;
  std::int32_t cascade_root_pdg     = 0;
  float        birth_kin_e_mev      = 0.0f;
  std::uint8_t creator_proc_id      = PROC_PRIMARY;
  std::uint8_t vtx_mat_id           = MAT_UNKNOWN;
  std::uint8_t cascade_root_proc_id = PROC_PRIMARY;
  std::uint8_t cascade_root_mat_id  = MAT_UNKNOWN;
  std::uint8_t first_lepton_proc_id = PROC_PRIMARY;
  std::uint8_t first_lepton_mat_id  = MAT_UNKNOWN;
  std::uint8_t ancestry_class       = static_cast<std::uint8_t>(PrimaryAncestryClass::kHadNuclear);
  std::uint8_t tau_decay_branch     = TAU_NONE;
  std::uint8_t hist_chan            = HCHAN_E_OTHER;
  std::uint8_t flags                = 0;

  bool isValid()     const { return (flags & kFlagValid) != 0; }
  bool isLepDirect() const { return (flags & kFlagLepDir) != 0; }
  bool isLepIoni()   const { return (flags & kFlagLepIoni) != 0; }
  bool isLepEM()     const { return (flags & kFlagLepEM) != 0; }
  bool isLepAll()    const { return (flags & kFlagLepAll) != 0; }
  bool isFromCharm() const { return (flags & kFlagFromCharm) != 0; }
  bool isFromTau()   const { return (flags & kFlagFromTau) != 0; }
  bool isSecMuTree() const { return (flags & kFlagSecMuTree) != 0; }
};

static_assert(sizeof(TrackGenealogyEntry) == 40, "TrackGenealogyEntry expected to be 40 bytes");

// O(1) flat-vector track genealogy engine decoupled from BirksStudyCollector.
// Populated in TrackingAction::PreUserTrackingAction (before Step 1).
class BirksGenealogyTable
{
  public:
    static BirksGenealogyTable* GetInstance();

    void BeginOfRun();
    void BeginOfEvent(int eventID = -1);

    // Register a track before its first step (idempotent for suspend/resume).
    // Returns pointer to the registered entry (valid until next reallocation / BeginOfEvent).
    const TrackGenealogyEntry* OnPreTrack(const G4Track* track, const EventInformation* evtInfo);

    // O(1) bounds- and validity-checked lookup by trackID.
    const TrackGenealogyEntry* GetEntry(G4int trackID) const;

    // Per-event truth summary captured during tracking (used by BirksStudyCollector).
    G4int  GetPrimaryLepTrackID()    const { return fPrimaryLepTrackID; }
    bool   HasGunFallbackLepton()    const { return fHasGunFallbackLep; }
    int    GetGunFallbackLepPDG()    const { return fGunLepPDG; }
    double GetGunFallbackLepEMeV()   const { return fGunLepEMeV; }
    double GetGunFallbackLepPMeV()   const { return fGunLepPMeV; }
    double GetGunFallbackLepPtMeV()  const { return fGunLepPtMeV; }
    double GetGunFallbackLepEta()    const { return fGunLepEta; }
    int    GetTauLepDaughterPDG()    const { return fTauLepDaughterPDG; }
    double GetTauLepDaughterEMeV()   const { return fTauLepDaughterEMeV; }
    std::size_t GetNumRegisteredTracks() const { return fNumRegisteredTracks; }

    // Per-run audit map of any unmatched Geant4 process names (track counts).
    const std::unordered_map<std::string, std::uint64_t>& GetUnknownProcs() const { return fUnknownProcs; }

    // Process resolver (pointer-cached O(1) on hot path; GammaGeneralProc inspects creator model name).
    ProcID ResolveProcess(const G4VProcess* proc, const G4Track* track);

    // Shared pure classification & dictionary helpers (single source of truth for birks_dict).
    static bool        IsEM(G4int pdg);
    static bool        IsEMProc(std::uint8_t procId);
    static MatID       ClassifyMaterialName(const std::string& matName);
    static MatID       ClassifyMaterial(const G4Material* mat);
    static PdgCat      ClassifyPDG(G4int pdg);
    static HistChan    ComputeHistChan(const TrackGenealogyEntry& entry);
    static const char* MatIDName(std::uint8_t id);
    static const char* ProcIDName(std::uint8_t id);
    static const char* PdgCatName(std::uint8_t id);
    static const char* AncestryClassName(std::uint8_t id);
    static const char* TauBranchName(std::uint8_t id);
    static const char* HistChanName(std::uint8_t id);

  private:
    BirksGenealogyTable();
    ~BirksGenealogyTable() = default;
    BirksGenealogyTable(const BirksGenealogyTable&) = delete;
    BirksGenealogyTable& operator=(const BirksGenealogyTable&) = delete;

    ProcID ClassifyProcessUncached(const G4VProcess* proc, const G4Track* track);

    static constexpr std::size_t kInitialCapacity = 131072u;

    std::vector<TrackGenealogyEntry>               fEntries;
    std::unordered_map<const G4VProcess*, ProcID>  fProcCache;
    std::unordered_map<std::string, std::uint64_t> fUnknownProcs;

    int         fCurrentEventID      = -1;
    std::size_t fNumRegisteredTracks = 0;

    G4int  fPrimaryLepTrackID   = -1;
    bool   fHasGunFallbackLep   = false;
    int    fGunLepPDG           = 0;
    double fGunLepEMeV          = 0.0;
    double fGunLepPMeV          = 0.0;
    double fGunLepPtMeV         = 0.0;
    double fGunLepEta           = 0.0;
    int    fTauLepDaughterPDG   = 0;
    double fTauLepDaughterEMeV  = 0.0;
};

#endif // PINPOINT_BIRKS_GENEALOGY_HH

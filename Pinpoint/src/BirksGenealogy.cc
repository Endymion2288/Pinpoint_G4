#include "BirksGenealogy.hh"

#include <cmath>
#include <cstdlib>

#include "EventInformation.hh"
#include "G4DynamicParticle.hh"
#include "G4EmProcessSubType.hh"
#include "G4Event.hh"
#include "G4EventManager.hh"
#include "G4Exception.hh"
#include "G4HadronicProcessType.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4ParticleDefinition.hh"
#include "G4PrimaryParticle.hh"
#include "G4ProcessType.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"

namespace {

inline bool EndsWith(const std::string& s, const char* suffix)
{
  const std::string suf(suffix);
  return s.size() >= suf.size() &&
         s.compare(s.size() - suf.size(), suf.size(), suf) == 0;
}

inline bool Contains(const std::string& s, const char* needle)
{
  return s.find(needle) != std::string::npos;
}

inline double SafeEta(double pzMeV, double ptMeV)
{
  return (ptMeV > 1e-12) ? std::asinh(pzMeV / ptMeV) : (pzMeV >= 0.0 ? 99.0 : -99.0);
}

} // namespace

BirksGenealogyTable::BirksGenealogyTable()
{
  fEntries.reserve(kInitialCapacity);
}

BirksGenealogyTable* BirksGenealogyTable::GetInstance()
{
  static BirksGenealogyTable instance;
  return &instance;
}

void BirksGenealogyTable::BeginOfRun()
{
  fProcCache.clear();
  fUnknownProcs.clear();
  BeginOfEvent(-1);
}

void BirksGenealogyTable::BeginOfEvent(int eventID)
{
  fEntries.clear(); // preserves reserved capacity across events
  fCurrentEventID      = eventID;
  fNumRegisteredTracks = 0;

  fPrimaryLepTrackID  = -1;
  fHasGunFallbackLep  = false;
  fGunLepPDG          = 0;
  fGunLepEMeV         = 0.0;
  fGunLepPMeV         = 0.0;
  fGunLepPtMeV        = 0.0;
  fGunLepEta          = 0.0;
  fTauLepDaughterPDG  = 0;
  fTauLepDaughterEMeV = 0.0;
}

bool BirksGenealogyTable::IsEM(G4int pdg)
{
  return (std::abs(pdg) == 11 || pdg == 22);
}

bool BirksGenealogyTable::IsEMProc(std::uint8_t procId)
{
  return (procId == PROC_E_IONI  || procId == PROC_E_BREM ||
          procId == PROC_COMPT   || procId == PROC_CONV   ||
          procId == PROC_PHOT    || procId == PROC_ANNIHIL ||
          procId == PROC_OTHER_EM);
}

MatID BirksGenealogyTable::ClassifyMaterialName(const std::string& matName)
{
  if (matName.empty() || matName == "unknown") return MAT_UNKNOWN;
  if (matName == "G4_W" || matName == "Pinpoint_W_Scaled") return MAT_W;
  if (matName == "G4_PLASTIC_SC_VINYLTOLUENE") return MAT_PVT;
  if (matName == "G4_Al") return MAT_AL;
  if (matName == "G4_Si") return MAT_SI;
  if (matName == "Sm2Co17") return MAT_SMCO;
  return MAT_AIROTHER;
}

MatID BirksGenealogyTable::ClassifyMaterial(const G4Material* mat)
{
  if (!mat) return MAT_UNKNOWN;
  return ClassifyMaterialName(mat->GetName());
}

PdgCat BirksGenealogyTable::ClassifyPDG(G4int pdg)
{
  if (pdg == 11)  return PDGCAT_EMINUS;
  if (pdg == -11) return PDGCAT_EPLUS;
  if (pdg == 22)  return PDGCAT_GAMMA;

  const G4int absPdg = std::abs(pdg);
  if (absPdg == 13)  return PDGCAT_MU;
  if (absPdg == 211) return PDGCAT_PI_CH;
  if (pdg == 111 || pdg == 221 || pdg == 331) return PDGCAT_PI0_ETA;
  if (absPdg == 321 || pdg == 310 || pdg == 130 || absPdg == 311) return PDGCAT_K;
  if (absPdg == 2212) return PDGCAT_PROTON;
  if (absPdg == 2112) return PDGCAT_NEUTRON;

  // Geant4 nuclear ion PDG convention: +/-10LZZZAAAI (covers ions and FTFP_BERT anti-ions)
  if (absPdg >= 1000000000 && absPdg < 1100000000) {
    const int Z = (absPdg / 10000) % 1000;
    const int A = (absPdg / 10) % 1000;
    if (Z >= 3) return PDGCAT_HEAVY_ION;
    if (Z >= 1 && Z <= 2 && A >= 2) return PDGCAT_LIGHT_ION;
    return PDGCAT_OTHER;
  }

  if (absPdg == 15 || IsCharmedHadronPDG(absPdg)) return PDGCAT_TAU_CHARM;
  return PDGCAT_OTHER;
}

HistChan BirksGenealogyTable::ComputeHistChan(const TrackGenealogyEntry& entry)
{
  const G4int pdg    = entry.pdg;
  const G4int absPdg = std::abs(pdg);

  if (absPdg == 11) {
    const bool isCCLep =
        (entry.ancestry_class == static_cast<std::uint8_t>(PrimaryAncestryClass::kCCLepton));
    if (isCCLep && std::abs(entry.primary_pdg) == 11 && entry.isLepEM()) {
      return HCHAN_E_PRIM_E;
    }
    if (isCCLep && std::abs(entry.primary_pdg) == 13 && entry.isLepEM()) {
      return HCHAN_E_PRIM_MU;
    }
    if (entry.ancestry_class == static_cast<std::uint8_t>(PrimaryAncestryClass::kHadEM) ||
        entry.cascade_root_pdg == 111 ||
        entry.cascade_root_pdg == 221 ||
        entry.cascade_root_pdg == 331) {
      return HCHAN_E_HAD_PI0;
    }
    return HCHAN_E_OTHER;
  }

  if (pdg == 22) return HCHAN_GAMMA;

  if (absPdg == 13) {
    return entry.isLepDirect() ? HCHAN_MU_PRIM : HCHAN_MU_SEC;
  }

  if (absPdg == 211 || absPdg == 321) return HCHAN_PI_K;
  if (absPdg == 2212) return HCHAN_PROTON;

  const PdgCat pcat = ClassifyPDG(pdg);
  if (pcat == PDGCAT_LIGHT_ION) return HCHAN_LIGHT_ION;
  if (pcat == PDGCAT_HEAVY_ION) return HCHAN_HEAVY_ION;

  // Rare charged baryons (Sigma/Xi/Omega/Lambda_c) vs mesons/tau: keep total sum closure across 0..10.
  if (absPdg >= 2000 && absPdg < 1000000000) return HCHAN_PROTON;
  return HCHAN_PI_K;
}

ProcID BirksGenealogyTable::ClassifyProcessUncached(const G4VProcess* proc, const G4Track* track)
{
  if (!proc) return PROC_PRIMARY;

  const std::string name = proc->GetProcessName();
  const G4ProcessType type = proc->GetProcessType();
  const G4int subType = proc->GetProcessSubType();

  // GammaGeneralProc combines compt/conv/phot/Rayl under a single G4VProcess* pointer;
  // distinguish via creator model name (Geant4 11.3.0 G4Track::GetCreatorModelName()).
  if (subType == fGammaGeneralProcess || name == "GammaGeneralProc") {
    const std::string model = track ? std::string(track->GetCreatorModelName()) : std::string();
    if (Contains(model, "Nuclear") || Contains(model, "Cascade") ||
        Contains(model, "FTF") || Contains(model, "QGS")) {
      return PROC_PHOTO_LEPTO_NUCLEAR;
    }
    if (Contains(model, "MuPair")) return PROC_OTHER_EM;
    if (Contains(model, "Compt") || Contains(model, "KleinNishina")) return PROC_COMPT;
    if (Contains(model, "Conv")  || Contains(model, "BetheHeitler") || Contains(model, "Pair")) return PROC_CONV;
    if (Contains(model, "PhotoElectric") || Contains(model, "LivermorePh")) return PROC_PHOT;
    if (Contains(model, "Rayl")) return PROC_OTHER_EM;
    return PROC_OTHER;
  }

  // Exact electromagnetic electron/photon process names
  if (name == "eIoni") return PROC_E_IONI;
  if (name == "eBrem") return PROC_E_BREM;
  if (name == "compt") return PROC_COMPT;
  if (name == "conv")  return PROC_CONV;
  if (name == "phot")  return PROC_PHOT;
  if (name == "annihil" || name == "eplusAnnihilation") return PROC_ANNIHIL;

  // Exact muon process names (Geant4 11.3.0 G4MuonNuclearProcess.hh:44 uses "muonNuclear")
  if (name == "muIoni")     return PROC_MU_IONI;
  if (name == "muBrems")    return PROC_MU_BREMS;
  if (name == "muPairProd") return PROC_MU_PAIR_PROD;
  if (name == "muonNuclear" || name == "muNuclear") return PROC_MUON_NUCLEAR;

  // Hadron & ion electromagnetic processes (matched BEFORE generic fElectromagnetic fallback)
  if (name == "hIoni")   return PROC_H_IONI;
  if (name == "ionIoni") return PROC_ION_IONI;
  if (name == "hBrems" || name == "hPairProd") return PROC_H_BREMS_PAIR;

  // Photonuclear / electro-nuclear processes
  if (name == "photonNuclear" || name == "electronNuclear" || name == "positronNuclear") {
    return PROC_PHOTO_LEPTO_NUCLEAR;
  }

  // Capture / annihilation at rest (checked before general hadronic)
  if (name == "muMinusCaptureAtRest" ||
      Contains(name, "CaptureAtRest") ||
      Contains(name, "AnnihilationAtRest") ||
      subType == fMuAtomicCapture ||
      subType == fHadronAtRest ||
      subType == fLeptonAtRest) {
    return PROC_CAPTURE_AT_REST;
  }

  // Decay & radioactive decay
  if (name == "Decay" || name == "DecayWithSpin" ||
      name == "RadioactiveDecay" || name == "Radioactivation" ||
      type == fDecay || subType == fRadioactiveDecay) {
    return PROC_DECAY;
  }

  // Neutron capture
  if (name == "nCapture" || subType == fCapture) {
    return PROC_N_CAPTURE;
  }

  // Hadron elastic & inelastic
  if (name == "hadElastic" || subType == fHadronElastic) {
    return PROC_HAD_ELASTIC;
  }
  if (name == "neutronInelastic") return PROC_NEUTRON_INELASTIC;
  if (name == "protonInelastic")  return PROC_PROTON_INELASTIC;
  if (name == "pi+Inelastic" || name == "pi-Inelastic") return PROC_PION_INELASTIC;
  if (EndsWith(name, "Inelastic") ||
      subType == fHadronInelastic ||
      subType == fFission ||
      subType == fChargeExchange ||
      subType == fEMDissociation) {
    return PROC_OTHER_HAD_INELASTIC;
  }

  // Remaining EM processes
  if (name == "Rayl" || name == "GammaToMuPair" || name == "ee2hadr" ||
      name == "msc" || name == "ePairProd" || name == "CoulombScat" ||
      type == fElectromagnetic) {
    return PROC_OTHER_EM;
  }

  return PROC_OTHER;
}

ProcID BirksGenealogyTable::ResolveProcess(const G4VProcess* proc, const G4Track* track)
{
  if (!proc) return PROC_PRIMARY;

  // Bypass pointer cache for GammaGeneralProc because one G4VProcess* serves multiple models.
  if (proc->GetProcessSubType() == fGammaGeneralProcess || proc->GetProcessName() == "GammaGeneralProc") {
    const ProcID id = ClassifyProcessUncached(proc, track);
    if (id == PROC_OTHER) {
      const std::string model = track ? std::string(track->GetCreatorModelName()) : std::string();
      fUnknownProcs[std::string(proc->GetProcessName()) + ":" + model] += 1;
    }
    return id;
  }

  const auto it = fProcCache.find(proc);
  if (it != fProcCache.end()) {
    const ProcID cached = it->second;
    if (cached == PROC_OTHER) {
      fUnknownProcs[proc->GetProcessName()] += 1;
    }
    return cached;
  }

  const ProcID id = ClassifyProcessUncached(proc, track);
  fProcCache.emplace(proc, id);
  if (id == PROC_OTHER) {
    fUnknownProcs[proc->GetProcessName()] += 1;
  }
  return id;
}

const TrackGenealogyEntry* BirksGenealogyTable::OnPreTrack(const G4Track* track,
                                                           const EventInformation* evtInfo)
{
  if (!track) return nullptr;

  // Defensive event-boundary auto-reset when BeginOfEvent() was not invoked externally
  // (e.g., when running with PINPOINT_BIRKS_STUDY=0).
  const G4Event* curEvt = G4EventManager::GetEventManager()->GetConstCurrentEvent();
  const int evtID = curEvt ? curEvt->GetEventID() : -1;
  if (evtID >= 0 && evtID != fCurrentEventID) {
    if (fCurrentEventID != -1 || !fEntries.empty()) {
      BeginOfEvent(evtID);
    } else {
      fCurrentEventID = evtID;
    }
  }

  const G4int trackID = track->GetTrackID();
  if (trackID <= 0) return nullptr;

  // Idempotency guard for Geant4 track suspend/resume (same trackID re-entering PreUserTrackingAction).
  if (static_cast<std::size_t>(trackID) < fEntries.size() && fEntries[trackID].isValid()) {
    return &fEntries[trackID];
  }

  const G4int parentID = track->GetParentID();
  const G4ParticleDefinition* pdef = track->GetParticleDefinition();
  const G4int pdg    = pdef ? pdef->GetPDGEncoding() : 0;
  const G4int absPdg = std::abs(pdg);

  // Vertex material resolution: LogicalVolumeAtVertex -> current track material -> EventInformation fallback.
  MatID vtxMatId = MAT_UNKNOWN;
  if (const G4LogicalVolume* vtxLV = track->GetLogicalVolumeAtVertex()) {
    vtxMatId = ClassifyMaterial(vtxLV->GetMaterial());
  }
  if (vtxMatId == MAT_UNKNOWN && track->GetStep()) {
    vtxMatId = ClassifyMaterial(track->GetMaterial());
  }
  if (vtxMatId == MAT_UNKNOWN && parentID == 0 && evtInfo) {
    const auto meta = evtInfo->GetEventMetadata();
    if (!meta.empty()) {
      vtxMatId = ClassifyMaterialName(meta[0].vtxMatName);
    }
  }

  const G4double vtxKinE = track->GetVertexKineticEnergy();
  const float birthKinEMeV = static_cast<float>(
      ((vtxKinE > 0.0) ? vtxKinE : track->GetKineticEnergy()) / MeV);

  TrackGenealogyEntry entry{};
  entry.pdg             = pdg;
  entry.parent_id       = parentID;
  entry.birth_kin_e_mev = birthKinEMeV;
  entry.vtx_mat_id      = static_cast<std::uint8_t>(vtxMatId);

  if (parentID == 0) {
    entry.parent_pdg           = 0;
    entry.primary_track_id     = trackID;
    entry.primary_pdg          = pdg;
    entry.creator_proc_id      = PROC_PRIMARY;
    entry.cascade_root_pdg     = pdg;
    entry.cascade_root_proc_id = PROC_PRIMARY;
    entry.cascade_root_mat_id  = static_cast<std::uint8_t>(vtxMatId);

    const PrimaryParticleInfo* pinfo = nullptr;
    if (const G4DynamicParticle* dp = track->GetDynamicParticle()) {
      if (const G4PrimaryParticle* pp = dp->GetPrimaryParticle()) {
        pinfo = dynamic_cast<const PrimaryParticleInfo*>(pp->GetUserInformation());
      }
    }

    PrimaryAncestryClass cls = PrimaryAncestryClass::kHadNuclear;
    bool isWeak = false;
    if (pinfo) {
      cls    = pinfo->GetAncestryClass();
      isWeak = pinfo->IsWeakCCLepton();
    } else {
      bool isGun = false;
      if (evtInfo) {
        const auto meta = evtInfo->GetEventMetadata();
        if (!meta.empty() && meta[0].generatorType == "gun") {
          isGun = true;
        }
      }
      if (isGun && (absPdg == 11 || absPdg == 13 || absPdg == 15)) {
        cls    = PrimaryAncestryClass::kCCLepton;
        isWeak = true;
        fHasGunFallbackLep = true;
        fGunLepPDG   = pdg;
        fGunLepEMeV  = track->GetTotalEnergy() / MeV;
        const G4ThreeVector mom = track->GetMomentum();
        fGunLepPMeV  = mom.mag() / MeV;
        fGunLepPtMeV = mom.perp() / MeV;
        fGunLepEta   = SafeEta(mom.z() / MeV, fGunLepPtMeV);
      } else if (IsCharmedHadronPDG(absPdg)) {
        cls = PrimaryAncestryClass::kCharmDecay;
      } else if (pdg == 111 || pdg == 221 || pdg == 331 || pdg == 22 || absPdg == 11 || absPdg == 13) {
        cls = PrimaryAncestryClass::kHadEM;
      } else {
        cls = PrimaryAncestryClass::kHadNuclear;
      }
    }

    entry.ancestry_class = static_cast<std::uint8_t>(cls);
    entry.flags          = TrackGenealogyEntry::kFlagValid;

    if (cls == PrimaryAncestryClass::kCCLepton && isWeak) {
      fPrimaryLepTrackID         = trackID;
      entry.first_lepton_proc_id = PROC_PRIMARY;
      entry.first_lepton_mat_id  = static_cast<std::uint8_t>(vtxMatId);
      entry.flags |= TrackGenealogyEntry::kFlagLepDir  |
                     TrackGenealogyEntry::kFlagLepIoni |
                     TrackGenealogyEntry::kFlagLepEM   |
                     TrackGenealogyEntry::kFlagLepAll;
      if (absPdg == 15) {
        entry.tau_decay_branch = TAU_DIRECT;
        entry.flags |= TrackGenealogyEntry::kFlagFromTau;
      }
    }

    if (cls == PrimaryAncestryClass::kCharmDecay || IsCharmedHadronPDG(absPdg)) {
      entry.flags |= TrackGenealogyEntry::kFlagFromCharm;
    }

    if (cls != PrimaryAncestryClass::kCCLepton && absPdg == 13) {
      entry.flags |= TrackGenealogyEntry::kFlagSecMuTree;
    }
  } else {
    // Copy parent record by VALUE before resizing fEntries (avoids dangling reference on reallocation).
    const bool parentValid =
        (parentID > 0 &&
         static_cast<std::size_t>(parentID) < fEntries.size() &&
         fEntries[parentID].isValid());

    const ProcID creatorProc = ResolveProcess(track->GetCreatorProcess(), track);
    entry.creator_proc_id = static_cast<std::uint8_t>(creatorProc);
    entry.flags           = TrackGenealogyEntry::kFlagValid;

    if (!parentValid) {
      G4ExceptionDescription msg;
      msg << "Secondary trackID=" << trackID << " (PDG=" << pdg
          << ") has unregistered parentID=" << parentID << "; assigning fallback kHadNuclear.";
      G4Exception("BirksGenealogyTable::OnPreTrack", "MissingParent", JustWarning, msg);

      entry.parent_pdg           = 0;
      entry.primary_track_id     = -1;
      entry.primary_pdg          = 0;
      entry.ancestry_class       = static_cast<std::uint8_t>(PrimaryAncestryClass::kHadNuclear);
      entry.cascade_root_pdg     = 0;
      entry.cascade_root_proc_id = static_cast<std::uint8_t>(creatorProc);
      entry.cascade_root_mat_id  = static_cast<std::uint8_t>(vtxMatId);
    } else {
      const TrackGenealogyEntry P = fEntries[parentID];
      entry.parent_pdg       = P.pdg;
      entry.primary_track_id = P.primary_track_id;
      entry.primary_pdg      = P.primary_pdg;
      entry.ancestry_class   = P.ancestry_class;

      // Level-3 cascade_root recursion: inherit only across pure EM steps inside an EM cascade.
      if (IsEM(P.pdg) && IsEM(pdg) && IsEMProc(creatorProc)) {
        entry.cascade_root_pdg     = P.cascade_root_pdg;
        entry.cascade_root_proc_id = P.cascade_root_proc_id;
        entry.cascade_root_mat_id  = P.cascade_root_mat_id;
      } else {
        entry.cascade_root_pdg     = P.pdg;
        entry.cascade_root_proc_id = static_cast<std::uint8_t>(creatorProc);
        entry.cascade_root_mat_id  = static_cast<std::uint8_t>(vtxMatId);
      }

      // Level-3 first_lepton_proc & primary-lepton attribution scopes (i), (ii-a), (ii-EM), (ii-all).
      if (entry.ancestry_class == static_cast<std::uint8_t>(PrimaryAncestryClass::kCCLepton)) {
        if (P.isLepDirect()) {
          entry.first_lepton_proc_id = static_cast<std::uint8_t>(creatorProc);
          entry.first_lepton_mat_id  = static_cast<std::uint8_t>(vtxMatId);
        } else {
          entry.first_lepton_proc_id = P.first_lepton_proc_id;
          entry.first_lepton_mat_id  = P.first_lepton_mat_id;
        }

        entry.flags |= TrackGenealogyEntry::kFlagLepAll;

        const bool lepIoni =
            P.isLepIoni() && IsEM(pdg) &&
            (P.isLepDirect()
                 ? (creatorProc == PROC_E_IONI || creatorProc == PROC_MU_IONI)
                 : IsEMProc(creatorProc));
        if (lepIoni) {
          entry.flags |= TrackGenealogyEntry::kFlagLepIoni;
        }

        const bool lepEM =
            P.isLepEM() && IsEM(pdg) &&
            (IsEMProc(creatorProc) ||
             creatorProc == PROC_MU_IONI ||
             creatorProc == PROC_MU_BREMS ||
             creatorProc == PROC_MU_PAIR_PROD);
        if (lepEM) {
          entry.flags |= TrackGenealogyEntry::kFlagLepEM;
        }
      }

      // Primary tau decay branch classification (CC_nutau).
      if (P.tau_decay_branch == TAU_DIRECT && creatorProc == PROC_DECAY) {
        if (absPdg == 11) {
          entry.tau_decay_branch = TAU_TO_E;
          const double totEMeV = track->GetTotalEnergy() / MeV;
          if (totEMeV > fTauLepDaughterEMeV) {
            fTauLepDaughterPDG  = pdg;
            fTauLepDaughterEMeV = totEMeV;
          }
        } else if (absPdg == 13) {
          entry.tau_decay_branch = TAU_TO_MU;
          const double totEMeV = track->GetTotalEnergy() / MeV;
          if (totEMeV > fTauLepDaughterEMeV) {
            fTauLepDaughterPDG  = pdg;
            fTauLepDaughterEMeV = totEMeV;
          }
        } else if (pdg == 111 || pdg == 221 || pdg == 331 || pdg == 22) {
          entry.tau_decay_branch = TAU_TO_HAD_EM;
        } else {
          entry.tau_decay_branch = TAU_TO_HAD_NUC;
        }
      } else {
        entry.tau_decay_branch = P.tau_decay_branch;
      }

      if (P.isFromTau() || absPdg == 15) {
        entry.flags |= TrackGenealogyEntry::kFlagFromTau;
      }
      if (P.isFromCharm() || IsCharmedHadronPDG(absPdg)) {
        entry.flags |= TrackGenealogyEntry::kFlagFromCharm;
      }
      if (P.isSecMuTree() ||
          (entry.ancestry_class != static_cast<std::uint8_t>(PrimaryAncestryClass::kCCLepton) &&
           absPdg == 13)) {
        entry.flags |= TrackGenealogyEntry::kFlagSecMuTree;
      }
    }
  }

  entry.hist_chan = static_cast<std::uint8_t>(ComputeHistChan(entry));

  if (static_cast<std::size_t>(trackID) >= fEntries.size()) {
    fEntries.resize(static_cast<std::size_t>(trackID) + 1u);
  }
  fEntries[trackID] = entry;
  ++fNumRegisteredTracks;
  return &fEntries[trackID];
}

const TrackGenealogyEntry* BirksGenealogyTable::GetEntry(G4int trackID) const
{
  if (trackID <= 0 || static_cast<std::size_t>(trackID) >= fEntries.size()) {
    return nullptr;
  }
  const TrackGenealogyEntry& e = fEntries[trackID];
  return e.isValid() ? &e : nullptr;
}

const char* BirksGenealogyTable::MatIDName(std::uint8_t id)
{
  static constexpr const char* kNames[MAT_COUNT] = {
    "UNKNOWN", "W", "PVT", "Al", "Si", "SmCo", "AirOther"
  };
  return (id < MAT_COUNT) ? kNames[id] : "INVALID";
}

const char* BirksGenealogyTable::ProcIDName(std::uint8_t id)
{
  static constexpr const char* kNames[PROC_COUNT] = {
    "PRIMARY",
    "eIoni",
    "eBrem",
    "compt",
    "conv",
    "phot",
    "annihil",
    "otherEM",
    "muIoni",
    "muBrems",
    "muPairProd",
    "muonNuclear",
    "hIoni",
    "ionIoni",
    "hBremsPair",
    "hadElastic",
    "neutronInelastic",
    "protonInelastic",
    "pionInelastic",
    "otherHadInelastic",
    "nCapture",
    "photoLeptoNuclear",
    "captureAtRest",
    "Decay",
    "OTHER"
  };
  return (id < PROC_COUNT) ? kNames[id] : "INVALID";
}

const char* BirksGenealogyTable::PdgCatName(std::uint8_t id)
{
  static constexpr const char* kNames[PDGCAT_COUNT] = {
    "OTHER",
    "e-",
    "e+",
    "gamma",
    "mu",
    "pi_ch",
    "pi0_eta",
    "K",
    "proton",
    "neutron",
    "light_ion",
    "heavy_ion",
    "tau_charm"
  };
  return (id < PDGCAT_COUNT) ? kNames[id] : "INVALID";
}

const char* BirksGenealogyTable::AncestryClassName(std::uint8_t id)
{
  static constexpr const char* kNames[4] = {
    "CCLepton", "HadEM", "HadNuclear", "CharmDecay"
  };
  return (id < 4) ? kNames[id] : "INVALID";
}

const char* BirksGenealogyTable::TauBranchName(std::uint8_t id)
{
  static constexpr const char* kNames[TAU_BRANCH_COUNT] = {
    "NONE", "TAU_DIRECT", "TAU_TO_E", "TAU_TO_MU", "TAU_TO_HAD_EM", "TAU_TO_HAD_NUC"
  };
  return (id < TAU_BRANCH_COUNT) ? kNames[id] : "INVALID";
}

const char* BirksGenealogyTable::HistChanName(std::uint8_t id)
{
  static constexpr const char* kNames[HIST_CHAN_COUNT] = {
    "e_prim_e",
    "e_had_pi0",
    "e_prim_mu",
    "e_other",
    "mu_prim",
    "mu_sec",
    "pi_K",
    "proton",
    "light_ion",
    "heavy_ion",
    "gamma"
  };
  return (id < HIST_CHAN_COUNT) ? kNames[id] : "INVALID";
}

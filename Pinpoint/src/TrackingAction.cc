#include "TrackingAction.hh"
#include "TrackInformation.hh"
#include "AnalysisManager.hh"
#include "BirksGenealogy.hh"
#include "EventInformation.hh"
#include "PrimaryParticleInfo.hh"

#include "G4Event.hh"
#include "G4EventManager.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "G4TrackingManager.hh"
#include "G4Trajectory.hh"

#include <cmath>
#include <cstdlib>
#include <string>

namespace {

TrackInformation* EnsureTrackInfo(const G4Track* track)
{
  auto* info = static_cast<TrackInformation*>(track->GetUserInformation());
  if (!info) {
    info = new TrackInformation();
    track->SetUserInformation(info);
  }
  return info;
}

// Compact 2-point trajectory (production + stopping/decay endpoint) for primary tau/charm
// and their direct decay daughters, avoiding O(10^5) shower trajectory points in batch jobs.
class EndpointTrajectory : public G4Trajectory {
public:
  explicit EndpointTrajectory(const G4Track* track) : G4Trajectory(track) {}
  void AppendStep(const G4Step* step) override {
    if (step && step->GetTrack() && step->GetTrack()->GetTrackStatus() != fAlive) {
      G4Trajectory::AppendStep(step);
    }
  }
  void MergeTrajectory(G4VTrajectory*) override {}
};

} // namespace

TrackingAction::TrackingAction() : G4UserTrackingAction()
{
  const char* envCompact = std::getenv("PINPOINT_COMPACT_TRUTH");
  fCompactTruthEnabled = (envCompact && std::string(envCompact) == "1");
}

void TrackingAction::PreUserTrackingAction(const G4Track* aTrack)
{
  const G4Event* curEvt = G4EventManager::GetEventManager()->GetConstCurrentEvent();
  const auto* evtInfo =
      curEvt ? dynamic_cast<const EventInformation*>(curEvt->GetUserInformation()) : nullptr;

  // Populate O(1) 4-level genealogy table AND attach TrackInformation BEFORE Step 1
  // (fixes Step-1 nullptr TrackInformation on primaries and untagged muon descendants).
  auto* genealogy = BirksGenealogyTable::GetInstance();
  const TrackGenealogyEntry* g = genealogy->OnPreTrack(aTrack, evtInfo);
  if (g) {
    TrackInformation* info = EnsureTrackInfo(aTrack);
    const bool isCCLepTree =
        (g->ancestry_class == static_cast<std::uint8_t>(PrimaryAncestryClass::kCCLepton));
    const bool isPrimLepDirectOrDecay =
        isCCLepTree &&
        (g->isLepDirect() ||
         (g->parent_id == genealogy->GetPrimaryLepTrackID() &&
          g->creator_proc_id == PROC_DECAY));
    const bool isPrimEM =
        isCCLepTree && (std::abs(g->primary_pdg) == 11) && g->isLepEM();
    const bool isPrimMu =
        isCCLepTree && (std::abs(g->primary_pdg) == 13);
    const bool isPrimPi0Desc =
        (g->primary_pdg == 111 && g->parent_id > 0);
    const bool isFslPi0Desc =
        (isCCLepTree && g->tau_decay_branch == TAU_TO_HAD_EM &&
         g->cascade_root_pdg == 111 && g->cascade_root_proc_id == PROC_DECAY);

    info->SetTrackIsFromPrimaryLepton(isPrimLepDirectOrDecay ? 1 : 0);
    info->SetTrackIsFromPrimaryEMShower(isPrimEM ? 1 : 0);
    info->SetTrackIsFromPrimaryMuon(isPrimMu ? 1 : 0);
    info->SetTrackIsFromTau(g->isFromTau() ? 1 : 0);
    info->SetTrackIsFromCharmedHadron(g->isFromCharm() ? 1 : 0);
    info->SetTrackIsFromPrimaryPizero(isPrimPi0Desc ? 1 : 0);
    info->SetTrackIsFromFSLPizero(isFslPi0Desc ? 1 : 0);
  }

  if (!fCompactTruthEnabled) return;
  const int evtID = curEvt ? curEvt->GetEventID() : -1;
  if (evtID != fCurrentEventID) {
    fHeavyParents.clear();
    fCurrentEventID = evtID;
  }
  const G4int absPDG = std::abs(aTrack->GetParticleDefinition()->GetPDGEncoding());
  const bool isHeavyPrimary =
      (aTrack->GetParentID() == 0) && (absPDG == 15 || IsCharmedHadronPDG(absPDG));
  if (isHeavyPrimary) {
    fHeavyParents.insert(aTrack->GetTrackID());
  }
  const bool keep = isHeavyPrimary || (fHeavyParents.count(aTrack->GetParentID()) > 0);
  fpTrackingManager->SetStoreTrajectory(keep ? 1 : 0);
  if (keep) {
    fpTrackingManager->SetTrajectory(new EndpointTrajectory(aTrack));
  }
}

void TrackingAction::PostUserTrackingAction(const G4Track* aTrack)
{
  if (aTrack && aTrack->GetParentID() == 0) {
    AnalysisManager::GetInstance()->AddOnePrimaryTrack();
  }
}

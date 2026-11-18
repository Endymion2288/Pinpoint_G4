#include "TrackingAction.hh"
#include "TrackInformation.hh"
#include "AnalysisManager.hh"

#include "G4Event.hh"
#include "G4EventManager.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "G4TrackingManager.hh"
#include "G4Trajectory.hh"
#include "G4VProcess.hh"

#include <cmath>
#include <cstdlib>
#include <string>

namespace {

bool IsCharmedHadronPDG(G4int absPDG)
{
  return (absPDG == 411 || absPDG == 421 || absPDG == 431 ||
          absPDG == 4122 || absPDG == 4112 || absPDG == 4212 ||
          absPDG == 4222 || absPDG == 4132 || absPDG == 4232);
}

TrackInformation* EnsureTrackInfo(const G4Track* track)
{
  auto* info = static_cast<TrackInformation*>(track->GetUserInformation());
  if (!info) {
    info = new TrackInformation();
    track->SetUserInformation(info);
  }
  return info;
}

TrackInformation* PropagateShowerFlags(G4Track* secondary, const TrackInformation* parentInfo)
{
  auto* secInfo = EnsureTrackInfo(secondary);
  if (parentInfo) {
    if (parentInfo->IsTrackFromPrimaryPizero())   secInfo->SetTrackIsFromPrimaryPizero(1);
    if (parentInfo->IsTrackFromFSLPizero())       secInfo->SetTrackIsFromFSLPizero(1);
    if (parentInfo->IsTrackFromPrimaryEMShower()) secInfo->SetTrackIsFromPrimaryEMShower(1);
    if (parentInfo->IsTrackFromCharmedHadron())   secInfo->SetTrackIsFromCharmedHadron(1);
    if (parentInfo->IsTrackFromTau())             secInfo->SetTrackIsFromTau(1);
  }
  return secInfo;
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
  if (!fCompactTruthEnabled) return;
  const G4Event* curEvt = G4EventManager::GetEventManager()->GetConstCurrentEvent();
  const int evtID = curEvt ? curEvt->GetEventID() : -1;
  if (evtID != fCurrentEventID) {
    fHeavyParents.clear();
    fCurrentEventID = evtID;
  }
  const G4int absPDG = std::abs(aTrack->GetParticleDefinition()->GetPDGEncoding());
  const bool isHeavyPrimary = (aTrack->GetParentID() == 0) && (absPDG == 15 || IsCharmedHadronPDG(absPDG));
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
  const G4int pdg = aTrack->GetParticleDefinition()->GetPDGEncoding();
  const G4int absPDG = std::abs(pdg);
  const G4int parentID = aTrack->GetParentID();

  if (parentID == 0) {
    AnalysisManager::GetInstance()->AddOnePrimaryTrack();
    if (absPDG == 11) {
      TrackInformation* pInfo = EnsureTrackInfo(aTrack);
      pInfo->SetTrackIsFromPrimaryLepton(1);
      pInfo->SetTrackIsFromPrimaryEMShower(1);
    } else if (absPDG == 13 || absPDG == 15) {
      TrackInformation* pInfo = EnsureTrackInfo(aTrack);
      pInfo->SetTrackIsFromPrimaryLepton(1);
      if (absPDG == 15) {
        pInfo->SetTrackIsFromTau(1);
      }
    } else if (IsCharmedHadronPDG(absPDG)) {
      EnsureTrackInfo(aTrack)->SetTrackIsFromCharmedHadron(1);
    }
  }

  const auto* info = static_cast<const TrackInformation*>(aTrack->GetUserInformation());
  G4TrackVector* secondaries = fpTrackingManager->GimmeSecondaries();
  if (!secondaries || secondaries->empty()) {
    return;
  }

  const bool isPrimaryPizero = (parentID == 0 && pdg == 111);
  const bool isPrimaryHeavyLepton = (parentID == 0 && (absPDG == 15 || absPDG == 13));
  const bool isTau = (absPDG == 15);
  const bool fromTau = (info && info->IsTrackFromTau()) || isTau;
  const bool isCharm = IsCharmedHadronPDG(absPDG);
  const bool fromCharm = (info && info->IsTrackFromCharmedHadron()) || isCharm;
  const bool fromPrimaryEM = (info && info->IsTrackFromPrimaryEMShower()) && (absPDG == 11 || absPDG == 22);
  const bool isFSLDecayPizero = (pdg == 111) && info && info->IsTrackFromPrimaryLepton() &&
                                aTrack->GetCreatorProcess() &&
                                aTrack->GetCreatorProcess()->GetProcessName() == "Decay";

  for (std::size_t i = 0; i < secondaries->size(); ++i) {
    G4Track* sec = (*secondaries)[i];
    const G4VProcess* proc = sec->GetCreatorProcess();
    const bool isDecay = (proc && proc->GetProcessName() == "Decay");

    // Monotonically propagate existing ancestry flags without ever overwriting or leaking
    TrackInformation* secInfo = nullptr;
    if (fromTau || fromCharm || fromPrimaryEM ||
        (info && (info->IsTrackFromPrimaryPizero() || info->IsTrackFromFSLPizero()))) {
      secInfo = PropagateShowerFlags(sec, info);
      if (fromTau) secInfo->SetTrackIsFromTau(1);
      if (fromCharm) secInfo->SetTrackIsFromCharmedHadron(1);
      if (fromPrimaryEM) secInfo->SetTrackIsFromPrimaryEMShower(1);
    }

    if (isPrimaryPizero && isDecay) {
      if (!secInfo) secInfo = EnsureTrackInfo(sec);
      secInfo->SetTrackIsFromPrimaryPizero(1);
      AnalysisManager::GetInstance()->AddOnePrimaryTrack();
    }

    if (isPrimaryHeavyLepton && isDecay) {
      if (!secInfo) secInfo = EnsureTrackInfo(sec);
      secInfo->SetTrackIsFromPrimaryLepton(1);
      if (isTau) secInfo->SetTrackIsFromTau(1);
      AnalysisManager::GetInstance()->AddOnePrimaryTrack();
    } else if (isTau && (parentID == 1) && isDecay) {
      if (!secInfo) secInfo = EnsureTrackInfo(sec);
      secInfo->SetTrackIsFromTau(1);
      AnalysisManager::GetInstance()->AddOnePrimaryTrack();
    }

    if (isCharm && (parentID == 0 || parentID == 1) && isDecay) {
      if (!secInfo) secInfo = EnsureTrackInfo(sec);
      secInfo->SetTrackIsFromCharmedHadron(1);
      AnalysisManager::GetInstance()->AddOnePrimaryTrack();
    }

    if (isFSLDecayPizero && isDecay) {
      if (!secInfo) secInfo = EnsureTrackInfo(sec);
      secInfo->SetTrackIsFromFSLPizero(1);
      AnalysisManager::GetInstance()->AddOnePrimaryTrack();
    }
  }
}

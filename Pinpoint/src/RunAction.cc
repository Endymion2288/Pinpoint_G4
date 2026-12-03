#include "RunAction.hh"

#include "AnalysisManager.hh"
#include "DetectorConstruction.hh"
#include "PinpointDigiRNG.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "Randomize.hh"

RunAction::RunAction() :
  G4UserRunAction() 
{
  //* This will ensure that the AnalysisManager singleton is created at the start of the run action
  //* We need to do this so that we can pass macro commands to it before the run starts
  AnalysisManager* analysis = AnalysisManager::GetInstance();
}

void RunAction::BeginOfRunAction(const G4Run* run) {
  // Capture the initial Geant4 RNG seeds ONCE per run (after macro /random/setSeeds
  // and before Event 0 transport advances RanecuEngine) to seed isolated digitization RNG.
  const auto* engine = G4Random::getTheEngine();
  int64_t seed0 = 0;
  int64_t seed1 = 0;
  if (engine && engine->name() == "RanecuEngine") {
    const G4long* seeds = G4Random::getTheSeeds();
    seed0 = seeds ? static_cast<int64_t>(seeds[0]) : 0;
    seed1 = seeds ? static_cast<int64_t>(seeds[1]) : 0;
  } else {
    seed0 = static_cast<int64_t>(G4Random::getTheSeed());
    seed1 = 0;
  }
  const int64_t seedIdx = static_cast<int64_t>(G4Random::getTheSeed());
  const int64_t runId = run ? static_cast<int64_t>(run->GetRunID()) : 0;
  pinpoint_digi::CaptureRunDigitizationSeed(seed0, seed1, seedIdx, runId);

  if (const auto* det = dynamic_cast<const DetectorConstruction*>(
          G4RunManager::GetRunManager()->GetUserDetectorConstruction())) {
    det->VerifyGeometryWithNavigator();
  }
  AnalysisManager* analysis = AnalysisManager::GetInstance();
  analysis->BeginOfRun();
}

void RunAction::EndOfRunAction(const G4Run* run) {
  AnalysisManager* analysis = AnalysisManager::GetInstance();
  analysis->EndOfRun();

  // retrieve the number of events produced in the run
  G4int nofEvents = run->GetNumberOfEvent();

  // do nothing, if no events were processed
  if (nofEvents == 0) return;
}

RunAction::~RunAction() {;}

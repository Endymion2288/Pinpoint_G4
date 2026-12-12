#include "generators/GFaserGenerator.hh"
#include "generators/GFaserGeneratorMessenger.hh"
#include "DetectorConstruction.hh"
#include "PrimaryParticleInfo.hh"

#include "G4RunManager.hh"
#include "G4Box.hh"
#include "G4Event.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4SystemOfUnits.hh"
#include "G4PrimaryParticle.hh"
#include "G4PrimaryVertex.hh"
#include "Randomize.hh"
#include "G4String.hh"
#include "G4Types.hh"
#include "G4IonTable.hh"
#include "G4Material.hh"
#include "G4Navigator.hh"
#include "G4TransportationManager.hh"

#include "TFile.h"
#include "TTree.h"
#include "TApplication.h"
#include "TROOT.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>

GFaserGenerator::GFaserGenerator()
{

  fGeneratorName = "gfaser";
  fMessenger = new GFaserGeneratorMessenger(this);

  fGfaserFile = nullptr;
  fGfaserTree = nullptr;
}


GFaserGenerator::~GFaserGenerator()
{
  delete fName; fName = nullptr;
  delete fPdgc; fPdgc = nullptr;
  delete fStatus; fStatus = nullptr;
  delete fFirstMother; fFirstMother = nullptr;
  delete fPx; fPx = nullptr;
  delete fPy; fPy = nullptr;
  delete fPz; fPz = nullptr;
  delete fE; fE = nullptr;
  delete fGfaserTree; fGfaserTree = nullptr;
  delete fMessenger; fMessenger = nullptr;
  if (fGfaserFile) {
    fGfaserFile->Close();
    delete fGfaserFile;
    fGfaserFile = nullptr;
  }
}


void GFaserGenerator::LoadData()
{
  if (fInputFileName.empty()) {
    G4cout << "Error: Missing *.gfaser.root file." << G4endl;
    return;
  }
  
  fGfaserFile = TFile::Open(fInputFileName.c_str(), "READ");
  if (!fGfaserFile || fGfaserFile->IsZombie()) {
    G4ExceptionDescription msg;
    msg << "Cannot open Gfaser file: " << fInputFileName;
    G4Exception("GFaserGenerator::LoadData()", "FileError", FatalErrorInArgument, msg);
    return;
  }
  
  fGfaserTree = (TTree*)fGfaserFile->Get("gFaser");
  if (!fGfaserTree) {
    G4ExceptionDescription msg;
    msg << "Cannot find gFaser tree in file: " << fInputFileName;
    G4Exception("GFaserGenerator::LoadData()", "FileError", FatalErrorInArgument, msg);
    return;
  }

  fGfaserTree->SetBranchAddress("n", &fN);
  fGfaserTree->SetBranchAddress("vx", &fVx);
  fGfaserTree->SetBranchAddress("vy", &fVy);
  fGfaserTree->SetBranchAddress("vz", &fVz);
  fGfaserTree->SetBranchAddress("name", &fName);
  fGfaserTree->SetBranchAddress("pdgc", &fPdgc);
  fGfaserTree->SetBranchAddress("status", &fStatus);
  if (fGfaserTree->GetBranch("firstMother")) {
    fGfaserTree->SetBranchAddress("firstMother", &fFirstMother);
  }
  fGfaserTree->SetBranchAddress("px", &fPx);
  fGfaserTree->SetBranchAddress("py", &fPy);
  fGfaserTree->SetBranchAddress("pz", &fPz);
  fGfaserTree->SetBranchAddress("E", &fE);
  fGfaserTree->SetBranchAddress("pxv", &fPxv);
  fGfaserTree->SetBranchAddress("pyv", &fPyv);
  fGfaserTree->SetBranchAddress("pzv", &fPzv);
  fGfaserTree->SetBranchAddress("Ev", &fEv);
  fGfaserTree->SetBranchAddress("Q2", &fQ2);
  fGfaserTree->SetBranchAddress("W", &fW);
  fGfaserTree->SetBranchAddress("x", &fX);
  fGfaserTree->SetBranchAddress("y", &fY);
  fGfaserTree->SetBranchAddress("XSec", &xsec);
  fGfaserTree->SetBranchAddress("intType", &fIntType);
  fGfaserTree->SetBranchAddress("scatteringType", &fScatType);
  fGfaserTree->SetBranchAddress("cc", &fIsCc);
  fGfaserTree->SetBranchAddress("nc", &fIsNc);
  fGfaserTree->SetBranchAddress("Z", &fTgtZ);
  fGfaserTree->SetBranchAddress("A", &fTgtA);
  fGfaserTree->SetBranchAddress("tgt", &fTgtPdg);
  fGfaserTree->SetBranchAddress("neu", &fNuPdg);
  fGfaserTree->SetBranchAddress("fspl", &fLeptonPdg);
  fGfaserTree->SetBranchAddress("hitnuc", &fHitPdg);

  fCurrentEvent = fFirstEvent;
  fTotalEvents = fGfaserTree->GetEntries();
  
  G4cout << "Opened Gfaser file: " << fInputFileName << G4endl;
  G4cout << "Total events: " << fTotalEvents << G4endl;
}


G4String GFaserGenerator::EncodeProcessName() const
{
  // Interaction & scattering type enums match Pinpoint/convertGHEPPinPoint.C:73-97
  // (GENIE ScatteringType.h) and GENIEGenerator::EncodeProcessName() (audit H8).
  G4String process = "";
  if (fIsCc) process += "WeakCC";
  else if (fIsNc) process += "WeakNC";
  else if (fIntType == 1) process += "EM";

  if      (fScatType == 1)  process += " QE";
  else if (fScatType == 2)  process += " SingleKaon";
  else if (fScatType == 3)  process += " DIS";
  else if (fScatType == 4)  process += " RES";
  else if (fScatType == 5)  process += " COH";
  else if (fScatType == 6)  process += " DFR";
  else if (fScatType == 7)  process += " nuELASTIC";
  else if (fScatType == 8)  process += " IMD";
  else if (fScatType == 9)  process += " AMNuGamma";
  else if (fScatType == 10) process += " MEC";
  else if (fScatType == 14) process += " IMDAnnihilation";

  return process;
}


void GFaserGenerator::GeneratePrimaries(G4Event* event)
{
  static const bool sVerboseGen = ([]() {
    const char* env = std::getenv("PINPOINT_VERBOSE_GEN");
    return env && std::string(env) == "1";
  })();
  static const bool sUseInputZ = ([]() {
    const char* env = std::getenv("PINPOINT_USE_INPUT_Z");
    return env && std::string(env) == "1";
  })();
  static const double sTauMinusHelicity = ([]() {
    const char* env = std::getenv("PINPOINT_TAU_HELICITY");
    return env ? std::atof(env) : -1.0;
  })();
  static const bool sRequireWMaterial = ([]() {
    const char* env = std::getenv("PINPOINT_REQUIRE_W_MATERIAL");
    return env && std::string(env) == "1";
  })();
  static const bool sRequireWTarget = ([]() {
    const char* env = std::getenv("PINPOINT_REQUIRE_W_TARGET");
    return env && std::string(env) == "1";
  })();

  if (sVerboseGen) {
    G4cout << ") : GFaser Generator ===oooOOOooo===" << G4endl;
    G4cout << "oooOOOooo Event # " << fCurrentEvent << "/" << fTotalEvents << " oooOOOooo" << G4endl;
    G4cout << "GeneratePrimaries from file " << fInputFileName << G4endl;
  }

  if (!fGfaserTree) {
    G4cerr << "** GFaser tree not loaded !! **" << G4endl;
    return;
  }

  if (fCurrentEvent >= fTotalEvents) {
    G4cerr << "** event index beyond range !! **" << G4endl;
    return;
  }

  if (fLastEvent >= 0 && fCurrentEvent > fLastEvent) {
    G4cout << "fCurrentEvent " << fCurrentEvent
           << " exceeds lastEvent " << fLastEvent << ". Aborting run." << G4endl;
    G4RunManager::GetRunManager()->AbortRun(true);
    return;
  }

  const DetectorConstruction* detector =
    static_cast<const DetectorConstruction*>(
        G4RunManager::GetRunManager()->GetUserDetectorConstruction()
    );

  fGfaserTree->GetEntry(fCurrentEvent);

  // If fHitPixelArea is set, advance past any events whose neutrino transverse
  // position falls outside the pixel detector's world footprint (accounting for fDetectorYOffset)
  if (fHitPixelArea) {
    const G4double halfW = 0.5 * detector->GetPixelDetectorWidth();
    const G4double halfH = 0.5 * detector->GetPixelDetectorHeight();
    const G4double pixCenterX = detector->GetPixelDetectorOffsetX();
    const G4double pixCenterY = detector->GetPixelDetectorOffsetY() + detector->GetDetectorYOffset();
    while (std::abs(fVx * m - pixCenterX) > halfW || std::abs(fVy * m - pixCenterY) > halfH) {
      if (sVerboseGen) {
        G4cout << "Skipping event " << fCurrentEvent
               << " (Vx=" << fVx * 100 << " cm, Vy=" << fVy * 100 << " cm"
               << " outside pixel area)" << G4endl;
      }
      ++fCurrentEvent;
      if (fLastEvent >= 0 && fCurrentEvent > fLastEvent) {
        G4cout << "fCurrentEvent " << fCurrentEvent
               << " exceeds lastEvent " << fLastEvent << ". Aborting run." << G4endl;
        G4RunManager::GetRunManager()->AbortRun(true);
        return;
      }
      if (fCurrentEvent >= fTotalEvents) {
        G4cerr << "** No events within pixel area remain! **" << G4endl;
        return;
      }
      fGfaserTree->GetEntry(fCurrentEvent);
    }
  }

  event->SetEventID(fCurrentEvent);
  if (!sUseInputZ) {
    fVz = GenerateRandomZVertex();
  }

  const auto& wCentres = detector->GetTungstenZPositions();
  const auto& wThick = detector->GetTungstenThicknesses();
  if (!wCentres.empty()) {
    const G4double zMin = wCentres.front() - 0.5 * wThick.front() - 1.0 * um;
    const G4double zMax = wCentres.back() + 0.5 * wThick.back() + 1.0 * um;
    if (!sUseInputZ && (fVz * m < zMin || fVz * m > zMax)) {
      G4cerr << "** vertex z position out of tungsten stack range: " << (fVz * m) / mm << " mm !! **" << G4endl;
    }
  }

  G4ThreeVector vertexPosition(fVx * m, fVy * m, fVz * m);

  // Per-event G4Navigator vertex volume & material lookup (Stage 322-01 target-material closure)
  std::string vtxMatName = "unknown";
  std::string vtxVolName = "unknown";
  int vtxMatZ = -1;
  if (auto* tm = G4TransportationManager::GetTransportationManager()) {
    if (auto* nav = tm->GetNavigatorForTracking()) {
      if (G4VPhysicalVolume* vtxVol = nav->LocateGlobalPointAndSetup(vertexPosition, nullptr, false, true)) {
        vtxVolName = vtxVol->GetName();
        if (auto* lv = vtxVol->GetLogicalVolume()) {
          if (const G4Material* mat = lv->GetMaterial()) {
            vtxMatName = mat->GetName();
            const std::size_t nElem = mat->GetNumberOfElements();
            if (nElem == 1) {
              vtxMatZ = static_cast<int>(std::lround(mat->GetZ()));
            } else if (nElem > 1) {
              const G4double* fracs = mat->GetFractionVector();
              std::size_t bestIdx = 0;
              for (std::size_t ei = 1; ei < nElem; ++ei) {
                if (fracs[ei] > fracs[bestIdx]) bestIdx = ei;
              }
              vtxMatZ = static_cast<int>(std::lround(mat->GetElement(bestIdx)->GetZ()));
            }
          }
        }
      }
    }
  }
  if (sRequireWMaterial && (vtxMatName != "G4_W" || vtxMatZ != 74)) {
    G4ExceptionDescription msg;
    msg << "Event " << fCurrentEvent << " vertex (" << vertexPosition.x() / mm << ", "
        << vertexPosition.y() / mm << ", " << vertexPosition.z() / mm
        << ") mm landed in volume=" << vtxVolName << " material=" << vtxMatName
        << " (Z=" << vtxMatZ << ") != G4_W (Z=74) with PINPOINT_REQUIRE_W_MATERIAL=1";
    G4Exception("GFaserGenerator::GeneratePrimaries", "VertexMaterialMismatch", FatalException, msg);
  }
  if (sRequireWTarget) {
    // Stage 324-15 fix: require a genuine PDG nuclear ion code (10LZZZAAAI) for tungsten
    // so non-ion PDGs (e.g. free proton 2212 with mislabeled Z=74) or Z/A mismatches are rejected.
    const bool isIonPdg = (fTgtPdg >= 1000000000 && fTgtPdg < 1100000000);
    const int pdgZ = isIonPdg ? ((fTgtPdg / 10000) % 1000) : -1;
    const int pdgA = isIonPdg ? ((fTgtPdg / 10) % 1000) : -1;
    const bool isValidW = isIonPdg && (pdgZ == 74) && (fTgtZ == 74) &&
                          (pdgA == fTgtA) && (pdgA >= 180) && (pdgA <= 186);
    if (!isValidW) {
      G4ExceptionDescription msg;
      msg << "Event " << fCurrentEvent << " generator target rejected with PINPOINT_REQUIRE_W_TARGET=1: "
          << "tgtPDG=" << fTgtPdg << " (isIon=" << isIonPdg << ", pdgZ=" << pdgZ << ", pdgA=" << pdgA
          << "), declared Z=" << fTgtZ << ", A=" << fTgtA << " (expected natural W ion 1000741800..1000741860)";
      G4Exception("GFaserGenerator::GeneratePrimaries", "GeneratorTargetMismatch", FatalException, msg);
    }
  }

  // Identify unique weak CC final-state lepton before creating primaries:
  // status==1 && pdgc==fspl && firstMother==0 && pdgc[0]==neu excludes generator Dalitz leptons
  // (eta/omega/phi -> l+l-) and is immune to prompt gammas / recoil ions preceding fspl.
  int weakLepIdx = -1;
  if (fIsCc && fN > 0 && fPdgc && fStatus && fE &&
      static_cast<int>(fPdgc->size()) >= fN &&
      static_cast<int>(fStatus->size()) >= fN &&
      static_cast<int>(fE->size()) >= fN) {
    if (fFirstMother && static_cast<int>(fFirstMother->size()) >= fN && (*fPdgc)[0] == fNuPdg) {
      int nMatches = 0;
      for (int i = 0; i < fN; ++i) {
        if ((*fStatus)[i] == 1 && (*fPdgc)[i] == fLeptonPdg && (*fFirstMother)[i] == 0) {
          weakLepIdx = i;
          ++nMatches;
        }
      }
      if (nMatches != 1) {
        G4Exception("GFaserGenerator::GeneratePrimaries", "WeakLepCount", JustWarning,
                    "Expected unique status==1 fspl with firstMother==0; falling back to highest-E fspl.");
        double bestE = -1.0;
        weakLepIdx = -1;
        for (int i = 0; i < fN; ++i) {
          if ((*fStatus)[i] == 1 && (*fPdgc)[i] == fLeptonPdg && (*fE)[i] > bestE) {
            bestE = (*fE)[i];
            weakLepIdx = i;
          }
        }
      }
    } else {
      G4Exception("GFaserGenerator::GeneratePrimaries", "WeakLepNoFirstMother", JustWarning,
                  "firstMother branch unavailable or pdgc[0]!=neu; falling back to highest-E status==1 fspl.");
      double bestE = -1.0;
      for (int i = 0; i < fN; ++i) {
        if ((*fStatus)[i] == 1 && (*fPdgc)[i] == fLeptonPdg && (*fE)[i] > bestE) {
          bestE = (*fE)[i];
          weakLepIdx = i;
        }
      }
    }
  }

  int weakLepPdg = 0;
  double weakLepEMeV = 0.0;
  double weakLepPMeV = 0.0;
  double weakLepPtMeV = 0.0;
  double weakLepEta = 0.0;

  G4PrimaryVertex* vertex = new G4PrimaryVertex(vertexPosition, 0.);
  // Add primary particles
  for (int i = 0; i < fN; i++) {
    if ((*fStatus)[i] != 1) continue;
    G4int pdg = (*fPdgc)[i];
    G4ParticleDefinition* particleDefinition;
    if ( !FindParticleDefinition( pdg, particleDefinition) ) continue; //skip bad pdgs
    // Create primary particle
    G4LorentzVector p( (*fPx)[i]*GeV, (*fPy)[i]*GeV, (*fPz)[i]*GeV, (*fE)[i]*GeV );
    G4PrimaryParticle* primaryParticle = new G4PrimaryParticle(particleDefinition, p.x(), p.y(), p.z(), p.e());

    // Classify primary ancestry and attach G4VUserPrimaryParticleInformation (owned by G4PrimaryParticle)
    int motherPdg = 0;
    if (fFirstMother && i < static_cast<int>(fFirstMother->size())) {
      const int mIdx = (*fFirstMother)[i];
      if (mIdx >= 0 && mIdx < static_cast<int>(fPdgc->size())) {
        motherPdg = (*fPdgc)[mIdx];
      }
    }
    const bool isWeak = (fIsCc && i == weakLepIdx);
    const G4int absPdg = std::abs(pdg);
    PrimaryAncestryClass cls = PrimaryAncestryClass::kHadNuclear;
    if (isWeak) {
      cls = PrimaryAncestryClass::kCCLepton;
    } else if (IsCharmedHadronPDG(absPdg)) {
      cls = PrimaryAncestryClass::kCharmDecay;
    } else if (pdg == 111 || pdg == 221 || pdg == 331 || pdg == 22) {
      cls = PrimaryAncestryClass::kHadEM;
    } else if (absPdg == 11 || absPdg == 13) {
      cls = IsCharmedHadronPDG(std::abs(motherPdg))
                ? PrimaryAncestryClass::kCharmDecay
                : PrimaryAncestryClass::kHadEM;
    } else {
      cls = PrimaryAncestryClass::kHadNuclear;
    }

    const double trueEMeV  = p.e() / MeV;
    const double truePMeV  = p.vect().mag() / MeV;
    const double truePtMeV = p.perp() / MeV;
    const double truePzMeV = p.pz() / MeV;
    const double trueEta   = (truePtMeV > 1e-12)
                                 ? std::asinh(truePzMeV / truePtMeV)
                                 : (truePzMeV >= 0.0 ? 99.0 : -99.0);

    primaryParticle->SetUserInformation(
        new PrimaryParticleInfo(cls, isWeak, i, motherPdg, trueEMeV, truePMeV, truePtMeV, trueEta));

    if (isWeak) {
      weakLepPdg   = pdg;
      weakLepEMeV  = trueEMeV;
      weakLepPMeV  = truePMeV;
      weakLepPtMeV = truePtMeV;
      weakLepEta   = trueEta;
    }

    // Set V-A longitudinal helicity polarization for primary tau-/tau+ leptons
    if (std::abs(pdg) == 15 && p.vect().mag2() > 0.) {
      const double h = (pdg > 0) ? sTauMinusHelicity : -sTauMinusHelicity;
      if (std::abs(h) > 0.5) {
        const G4ThreeVector polVec = (h > 0. ? 1.0 : -1.0) * p.vect().unit();
        primaryParticle->SetPolarization(polVec.x(), polVec.y(), polVec.z());
      }
    }
    vertex->SetPrimary(primaryParticle);
  }
  if (sVerboseGen) {
    G4cout << "Placing Vertex at " << vertex->GetX0() / mm << ", "
           << vertex->GetY0() / mm << ", " << vertex->GetZ0() / mm << G4endl;
  }
  event->AddPrimaryVertex(vertex);

  GeneratorVertexMetadata metadata;
  metadata.generatorType = fGeneratorName;
  metadata.processName = EncodeProcessName();
  metadata.weight = 1.0;
  metadata.pdg = fNuPdg; 
  //// metadata.x4 = vertexPosition;
  //// metadata.p4 = G4LorentzVector(fPxv, fPyv, fPzv, fEv);
  metadata.x4 = G4LorentzVector(fVx*m, fVy*m, fVz*m, 0.);
  metadata.p4 = G4LorentzVector(fPxv*GeV, fPyv*GeV, fPzv*GeV, fEv*GeV);
  metadata.mass = 0.; // neutrinos always massless
  metadata.charge = 0.; // neutrinos always no charge
  metadata.intType = fIntType;
  metadata.scatteringType = fScatType;
  metadata.fsl_pdg = fLeptonPdg;
  metadata.tgt_pdg = fTgtPdg;
  metadata.tgt_A = fTgtA;
  metadata.tgt_Z = fTgtZ;
  metadata.hitnuc_pdg = fHitPdg;
  metadata.Q2 = fQ2;
  metadata.xBj = fX;
  metadata.y = fY;
  metadata.W = fW;
  metadata.xs = xsec;
  metadata.vtxMatName = vtxMatName;
  metadata.vtxVolName = vtxVolName;
  metadata.vtxMatZ = vtxMatZ;
  metadata.is_cc = fIsCc;
  metadata.is_nc = fIsNc;
  metadata.weak_lep_pdg = weakLepPdg;
  metadata.weak_lep_E_mev = weakLepEMeV;
  metadata.weak_lep_p_mev = weakLepPMeV;
  metadata.weak_lep_pt_mev = weakLepPtMeV;
  metadata.weak_lep_eta = weakLepEta;
  fVertexMetadata.push_back(metadata);

  fCurrentEvent++;
}


G4bool GFaserGenerator::FindParticleDefinition(G4int const pdg, G4ParticleDefinition* &particleDefinition) const
{
  // unknown pgd codes in GENIE --> skip it!
  // ref: https://internal.dunescience.org/doxygen/ConvertMCTruthToG4_8cxx_source.html
  // This has been a known issue with GENIE
  const int genieLo = 2000000001;
  const int genieHi = 2000000202;
  if ( pdg >= genieLo && pdg <= genieHi) {
    G4cout<< "This unknown PDG code [" << pdg << "] was present in the GENIE input, "
             << "but will not be processed by Geant4."
             << G4endl;
    return false; // return bad
  }
  
  if ( pdg == 0) {
    particleDefinition = G4ParticleTable::GetParticleTable()->FindParticle("opticalphoton");
  } else {
    particleDefinition = G4ParticleTable::GetParticleTable()->FindParticle(pdg);
  }
  
  if ( pdg > 1000000000) { // If the particle is a nucleus
    // If the particle table doesn't have a definition yet, ask the ion
    // table for one. This will create a new ion definition as needed.
    if (!particleDefinition) {
      int Z = (pdg % 10000000) / 10000; // atomic number
      int A = (pdg % 10000) / 10;       // mass number
      particleDefinition = G4ParticleTable::GetParticleTable()->GetIonTable()->GetIon(Z, A, 0.);
    }
  }

  return (particleDefinition != nullptr);
}


G4double GFaserGenerator::GenerateRandomZVertex() const
{
  auto* runManager = G4RunManager::GetRunManager();
  const auto* det = static_cast<const DetectorConstruction*>(
      runManager->GetUserDetectorConstruction());

  const auto& centres     = det->GetTungstenZPositions();
  const auto& thicknesses = det->GetTungstenThicknesses();

  if (centres.empty()) {
    G4cerr << "GFaserGenerator: tungsten z-positions not yet computed!" << G4endl;
    return 0.;
  }

  // Sample uniformly over all tungsten plates, weighted by plate thickness
  G4double totalT = 0.;
  for (size_t k = 0; k < centres.size(); ++k) totalT += thicknesses[k];

  G4double u     = G4UniformRand() * totalT;
  G4double cumul = 0.;
  G4double z     = 0.;
  G4int    chosen = -1;
  for (size_t k = 0; k < centres.size(); ++k) {
    if (u < cumul + thicknesses[k] || k + 1 == centres.size()) {
      const G4double localOffset = std::clamp(u - cumul, 0.0, thicknesses[k]);
      z      = (centres[k] - 0.5 * thicknesses[k]) + localOffset;
      chosen = static_cast<G4int>(k);
      break;
    }
    cumul += thicknesses[k];
  }

  static const bool sVerboseZ = ([]() {
    const char* env = std::getenv("PINPOINT_VERBOSE_GEN");
    return env && std::string(env) == "1";
  })();
  if (sVerboseZ) {
    G4cout << "Generated vertex z = " << z / mm << " mm"
           << " (plate " << chosen
           << ", total W = " << totalT / mm << " mm)" << G4endl;
  }

  return z / m;  // convert to metres for the vertex position
}


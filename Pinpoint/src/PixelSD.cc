#include "PixelSD.hh"
#include "G4HCofThisEvent.hh"
#include "G4Step.hh"
#include "G4ThreeVector.hh"
#include "G4SDManager.hh"
#include "G4Track.hh"
#include "G4VTouchable.hh"
#include "G4TouchableHistory.hh"
#include "G4ParticleDefinition.hh"
#include "G4ios.hh"
#include "G4LorentzVector.hh"
#include "G4RunManager.hh"
#include "G4Event.hh"
#include "TrackInformation.hh"
#include "DetectorConstruction.hh"
#include "Randomize.hh"
#include <algorithm>
#include <cmath>
#include <cstdlib>

void PixelHitAccumulator::Clear()
{
  fPixelHits.clear();
  fUIDToHitIndex.clear();
}

void PixelHitAccumulator::Init()
{
  Clear();
  fPixelHits.reserve(fNReservedHits);
  fUIDToHitIndex.reserve(fNReservedHits);
}


PixelHitAccumulator::PixelHitAccumulator()
{
  const auto* det =
    static_cast<const DetectorConstruction*>(
        G4RunManager::GetRunManager()->GetUserDetectorConstruction()
    );

  fNPixelsX = det->GetNPixelsX();
  fNPixelsY = det->GetNPixelsY();
  fNLayers = det->GetNLayers();
  fIPTLayerIDOffset = fNLayers - det->GetNIPTLayers(); // IPT layers are the last GetNIPTLayers()
                                                        // entries of pixel_Zpos
  fPixelWidth = det->GetPixelWidth();
  fPixelHeight = det->GetPixelHeight();
  fDetWidth = det->GetPixelDetectorWidth();
  fDetHeight = det->GetPixelDetectorHeight();
  fTotalPixelsPerLayer = fNPixelsX * fNPixelsY;
  Init();
}


PixelHitAccumulator::~PixelHitAccumulator()
{
}

G4bool PixelHitAccumulator::AddHit(G4Step* step)
{

  const auto* track = step->GetTrack();
  const auto* preStepPoint = step->GetPreStepPoint();
  const auto& touchable = preStepPoint->GetTouchableHandle();

  G4double edep = step->GetTotalEnergyDeposit();
  if (edep < fEdepThreshold) { // Ignore deposits less than threshold for one electron-hole pair
    return false;
  }

  G4double charge = track->GetDefinition()->GetPDGCharge();
  if (charge == 0.0) { // Only charged particles hit
    return false;
  }

  // Use step midpoint in sensor-local coordinates to avoid pre-step directional bias.
  const auto& topTransform = touchable->GetHistory()->GetTopTransform();
  const G4ThreeVector prePos = topTransform.TransformPoint(preStepPoint->GetPosition());
  const G4ThreeVector postPos = topTransform.TransformPoint(step->GetPostStepPoint()->GetPosition());
  const G4ThreeVector pos = 0.5 * (prePos + postPos);
  G4int colID = static_cast<G4int>(std::floor((pos.x() + 0.5 * fDetWidth) / fPixelWidth));
  G4int rowID = static_cast<G4int>(std::floor((pos.y() + 0.5 * fDetHeight) / fPixelHeight));

  if (colID < 0 || colID >= fNPixelsX || rowID < 0 || rowID >= fNPixelsY) {
    return false;
  }

  const G4int depth = touchable->GetHistoryDepth();

  G4int layerID = -1;
  for(G4int i = 0; i < depth; ++i) {
        const G4String& volName = touchable->GetVolume(i)->GetName();
        const G4int copyNum = touchable->GetCopyNumber(i);
        if(volName == "PinpointBlock")  layerID = copyNum;
        if(volName == "IPTPixelLayer")  layerID = fIPTLayerIDOffset + copyNum;
    }
  if (layerID < 0 || layerID >= fNLayers) {
    return false;
  }

  G4int trackID = track->GetTrackID();
  G4int parentID = track->GetParentID();
  G4int pdgid = track->GetParticleDefinition()->GetPDGEncoding();
  const auto* info =static_cast<const TrackInformation*>(track->GetUserInformation());
  G4bool fromPrimaryLepton = (info && info->IsTrackFromPrimaryLepton()) || parentID == 0;
  fromPrimaryLepton = fromPrimaryLepton && (std::abs(pdgid) == 11 || std::abs(pdgid) == 13 || std::abs(pdgid) == 15);
  G4bool fromPrimaryEMShower = info && info->IsTrackFromPrimaryEMShower();
  G4bool fromCharmedHadron = info && info->IsTrackFromCharmedHadron();
  G4bool fromTau = info && info->IsTrackFromTau();

  using PixelUID = std::uint64_t;

  // Thin-silicon (10 um ITS3 MOSAIX) lateral charge diffusion across 3x3 pixel neighborhood.
  // Default sigma_diff = 3.0 um; set PINPOINT_PIXEL_DIFFUSION_UM=0 to disable diffusion.
  static const G4double sDiffusionSigma = ([]() {
    const char* env = std::getenv("PINPOINT_PIXEL_DIFFUSION_UM");
    const double umVal = env ? std::max(0.0, std::atof(env)) : 3.0;
    return umVal * um;
  })();

  auto depositPixel = [&](G4int c, G4int r, G4double dE) {
    if (c < 0 || c >= fNPixelsX || r < 0 || r >= fNPixelsY || dE <= 0.) return;
    PixelUID uniqueID =
      static_cast<PixelUID>(layerID) * fTotalPixelsPerLayer +
      static_cast<PixelUID>(r)       * fNPixelsX +
      static_cast<PixelUID>(c);
    auto [it, inserted] = fUIDToHitIndex.try_emplace(uniqueID, fPixelHits.size());
    if (!inserted) {
      fPixelHits[it->second]->AddEnergyDeposit(dE);
    } else {
      fPixelHits.push_back(
        new PixelHit(dE, r, c, layerID,
                    trackID, parentID, pdgid, fromPrimaryLepton, fromPrimaryEMShower, fromCharmedHadron, fromTau)
      );
    }
  };

  if (sDiffusionSigma <= 0.0) {
    depositPixel(colID, rowID, edep);
  } else {
    const G4double invSqrt2Sig = 1.0 / (std::sqrt(2.0) * sDiffusionSigma);
    G4double wx[3] = {0., 0., 0.};
    G4double wy[3] = {0., 0., 0.};
    G4double sumWx = 0., sumWy = 0.;
    for (int d = -1; d <= 1; ++d) {
      const G4double x0 = -0.5 * fDetWidth + (colID + d) * fPixelWidth;
      const G4double x1 = x0 + fPixelWidth;
      wx[d + 1] = 0.5 * (std::erf((x1 - pos.x()) * invSqrt2Sig) - std::erf((x0 - pos.x()) * invSqrt2Sig));
      sumWx += wx[d + 1];

      const G4double y0 = -0.5 * fDetHeight + (rowID + d) * fPixelHeight;
      const G4double y1 = y0 + fPixelHeight;
      wy[d + 1] = 0.5 * (std::erf((y1 - pos.y()) * invSqrt2Sig) - std::erf((y0 - pos.y()) * invSqrt2Sig));
      sumWy += wy[d + 1];
    }
    const G4double norm = sumWx * sumWy;
    if (norm > 1e-12) {
      for (int dr = -1; dr <= 1; ++dr) {
        for (int dc = -1; dc <= 1; ++dc) {
          const G4double frac = (wx[dc + 1] * wy[dr + 1]) / norm;
          if (frac > 1e-6) {
            depositPixel(colID + dc, rowID + dr, edep * frac);
          }
        }
      }
    } else {
      depositPixel(colID, rowID, edep);
    }
  }

  return true;
}

void PixelHitAccumulator::FillHitCollection(PixelHitsCollection* hitCollection) const
{
  static const G4double sThrElectrons = ([]() {
    const char* env = std::getenv("PINPOINT_PIXEL_THR_E");
    return env ? std::max(1.0, std::atof(env)) : 100.0;
  })();
  static const G4double sNoiseElectrons = ([]() {
    const char* env = std::getenv("PINPOINT_PIXEL_NOISE_E");
    return env ? std::max(0.0, std::atof(env)) : 10.0;
  })();
  // Optional per-pixel-per-event fake/dark-noise firing rate (Stage 324-10; default 0.0)
  static const G4double sDarkHitRate = ([]() {
    const char* env = std::getenv("PINPOINT_PIXEL_DARK_RATE");
    return env ? std::clamp(std::atof(env), 0.0, 1e-3) : 0.0;
  })();

  for (size_t i = 0; i < fPixelHits.size(); ++i) {
    G4double nElectrons = fPixelHits[i]->GetEnergyDeposit() / fEdepThreshold;
    if (sNoiseElectrons > 0.0) {
      nElectrons += CLHEP::RandGauss::shoot(0.0, sNoiseElectrons);
    }
    if (nElectrons < sThrElectrons)
    {
      delete fPixelHits[i];
      continue;
    }

    hitCollection->insert(fPixelHits[i]);
  }

  if (sDarkHitRate > 0.0) {
    const double meanPerLayer = sDarkHitRate * static_cast<double>(fTotalPixelsPerLayer);
    for (G4int layerID = 0; layerID < fNLayers; ++layerID) {
      const long nFake = CLHEP::RandPoisson::shoot(meanPerLayer);
      for (long k = 0; k < nFake; ++k) {
        const G4int r = static_cast<G4int>(G4UniformRand() * fNPixelsY);
        const G4int c = static_cast<G4int>(G4UniformRand() * fNPixelsX);
        if (r < 0 || r >= fNPixelsY || c < 0 || c >= fNPixelsX) continue;
        const std::uint64_t uid =
          static_cast<std::uint64_t>(layerID) * fTotalPixelsPerLayer +
          static_cast<std::uint64_t>(r)       * fNPixelsX +
          static_cast<std::uint64_t>(c);
        if (fUIDToHitIndex.find(uid) != fUIDToHitIndex.end()) continue;
        hitCollection->insert(new PixelHit(
          sThrElectrons * fEdepThreshold, r, c, layerID,
          -1, -1, 0, false, false, false, false
        ));
      }
    }
  }
}


PixelSD::PixelSD(const G4String& name, const G4String& hitsCollectionName)
  : G4VSensitiveDetector(name)
{
  collectionName.insert(hitsCollectionName);
}


void PixelSD::Initialize(G4HCofThisEvent* hce)
{
  fHitsCollection = new PixelHitsCollection(SensitiveDetectorName, collectionName[0]);

  G4int hcID = G4SDManager::GetSDMpointer()->GetCollectionID(collectionName[0]);
  hce->AddHitsCollection(hcID, fHitsCollection);
  fCurrentHitId = 0;
  fHitAccumulator.Init();

}


G4bool PixelSD::ProcessHits(G4Step* step, G4TouchableHistory* /*history*/)
{
  return fHitAccumulator.AddHit(step);
}


void PixelSD::EndOfEvent(G4HCofThisEvent* /*hce*/)
{
  fHitAccumulator.FillHitCollection(fHitsCollection);
  fHitAccumulator.Clear();

  if (verboseLevel > 1) {
    std::size_t nofHits = fHitsCollection->entries();
    G4cout << G4endl << "-------->Hits Collection: in this event there are " << nofHits
           << " pixels with charge deposits in the pixel detector: " << G4endl;
    for (std::size_t i = 0; i < nofHits; i++)
      (*fHitsCollection)[i]->Print();
  }
}
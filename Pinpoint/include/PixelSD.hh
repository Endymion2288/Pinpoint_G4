#ifndef fasernux_PixelSD_hh
#define fasernux_PixelSD_hh

#include "PixelHit.hh"
#include "G4VSensitiveDetector.hh"
#include "G4SystemOfUnits.hh"
#include <cstdint>
#include <map>
#include <unordered_map>
#include <vector>

class G4Step;
class G4HCofThisEvent;

// Single-source-of-truth pixel digitizer configuration shared with AnalysisManager (sim_meta)
struct PixelDigitizerConfig {
    double diffusionUm    = 3.0;
    double thrElectrons   = 100.0;
    double noiseElectrons = 10.0;
    double darkHitRate    = 0.0;
};

class PixelHitAccumulator
{
  public:
    PixelHitAccumulator();
    ~PixelHitAccumulator();

    static const PixelDigitizerConfig& GetConfig();

    G4bool AddHit(G4Step* step);
    void FillHitCollection(PixelHitsCollection* hitCollection, std::uint64_t eventID) const;
    void Init();
    void Clear();

  private:
    
    std::vector<PixelHit*> fPixelHits;

    std::unordered_map<std::uint64_t, G4int> fUIDToHitIndex;
    
    G4int fNPixelsX{0};
    G4int fNPixelsY{0};
    G4int fNLayers{0};
    G4int fIPTLayerIDOffset{0}; // layerID of the first IPT layer in the flat pixel_Zpos ordering
                                 // (= fNLayers - number of IPT layers); Pinpoint/intermediate pixel
                                 // hits use the "PinpointBlock" copy number directly, which already
                                 // matches pixel_Zpos ordering with no offset needed.
    G4double fPixelWidth{0.0};
    G4double fPixelHeight{0.0};
    G4double fDetWidth{0.0};
    G4double fDetHeight{0.0};
    std::uint64_t fTotalPixelsPerLayer{0};
    
    G4int currentIndex{0};

    // Minimum energy deposit to register a hit
    // Based roughly on the fact that ~3.6 eV is needed to create an electron-hole pair in silicon
    // Roughly 100 electron-hole pairs to be accepted as a hit
    G4double fEdepThreshold = 3.6 * eV; // energy required for one electron-hole pair
    G4int fNElectronsThreshold = 100;   // minimum number of electron-hole pairs to register a hit

    // Number of hits to reserve memory for, 100,000 seems like a good starting point
    G4int fNReservedHits{100000};
};


class PixelSD : public G4VSensitiveDetector
{
public:
  PixelSD(const G4String& name, const G4String& hitsCollectionName);
  ~PixelSD() override = default;

  void Initialize(G4HCofThisEvent* hitCollection) override;
  G4bool ProcessHits(G4Step* step, G4TouchableHistory* history) override;
  void EndOfEvent(G4HCofThisEvent* hitCollection) override;

private:
  PixelHitsCollection* fHitsCollection = nullptr;

  PixelHitAccumulator fHitAccumulator;

  G4long fCurrentHitId = 0;
};


#endif
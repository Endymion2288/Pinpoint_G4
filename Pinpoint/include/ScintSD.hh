#ifndef fasernux_ScintillatorSD_hh
#define fasernux_ScintillatorSD_hh

#include "ScintHit.hh"
#include "G4VSensitiveDetector.hh"
#include <CLHEP/Units/PhysicalConstants.h>
#include <CLHEP/Units/SystemOfUnits.h>

#include <map>
#include <tuple>
#include <utility>
#include <vector>

class G4Step;
class G4HCofThisEvent;

// Single-source-of-truth configuration & nominal optical/digitizer constants shared
// between ScintillatorSD and AnalysisManager (sim_meta provenance TTree).
struct ScintDigitizerConfig {
    // BC-408 (Saint-Gobain) nominal analytic light/PE parameters.
    // NOTE (scint_audit_study): Kept strictly at nominal collaboration baseline values
    // until hardware optical coupling / wrapping / SiPM choice is finalized.
    // Standalone G4OpticalPhysics bar benchmarks (scint_audit_study) indicate that
    // kTransportEff, kQuantumEff, kAttenuationLength (bulk vs effective), kGroupVelocity
    // (chromatic + TIR dispersion), and single-exp kDecayConstant (omitted 0.9 ns rise time)
    // remain provisional/uncalibrated hardware parameters.
    static constexpr G4double kLightYield        = 10000.0 / CLHEP::MeV;  // BC-408 nominal photons/MeV
    static constexpr G4double kAttenuationLength = 380.0 * CLHEP::cm;     // BC-408 bulk attenuation length (provisional)
    static constexpr G4double kTransportEff      = 0.10;                  // provisional trapping+coupling eff (audit: 3x3 butt-coupled ~0.042-0.071)
    static constexpr G4double kQuantumEff        = 0.40;                  // provisional SiPM PDE at ~425 nm
    static constexpr G4double kGroupVelocity     = CLHEP::c_light / 1.58; // provisional n=1.58 (audit: Cauchy+TIR v_eff ~136-166 mm/ns)
    static constexpr G4double kDecayConstant     = 2.1 * CLHEP::ns;       // BC-408 decay constant (single-exp; 0.9 ns rise time not enabled)
    static constexpr G4double kRiseConstant      = 0.0 * CLHEP::ns;
    static constexpr G4double kInvalidHitTime    = -999.0 * CLHEP::ns;    // untriggered/invalid timestamp sentinel (audit D-03)

    bool     disableBirks     = false;
    double   sipmNPix         = 14400.0; // 3x3 mm^2, 25 um pitch SiPM microcell count (<=0 disables saturation)
    bool     deterministicSat = false;   // default false => exact conditional microcell occupancy (audit D-02)
    int      timeThrPE        = 3;       // 2.5 PE discriminator triggers on 3rd PE
    double   ttsNs            = 0.15;    // Gaussian TTS/electronics timing jitter [ns]
    double   adcGateNs        = 100.0;   // relative event-prompt ADC integration gate [ns] (<=0 disables gate)
};

// Key for bar-level grouping: one entry per (layer, panel, isHorizontal, bar, track)
struct ScintBarHitID {
    G4int layerID;
    G4int panelID;
    G4int barID;        // colID for vertical panels, rowID for horizontal panels
    G4bool isHorizontal;
    G4int trackID;
    G4int pdgCode;
    G4int parentID;
    G4bool fromPrimaryLepton;
    G4bool fromPrimaryEMShower;
    G4bool fromTau;

    bool operator<(const ScintBarHitID& other) const {
        if (layerID != other.layerID) return layerID < other.layerID;
        if (panelID != other.panelID) return panelID < other.panelID;
        if ((int)isHorizontal != (int)other.isHorizontal) return (int)isHorizontal < (int)other.isHorizontal;
        if (barID != other.barID) return barID < other.barID;
        return trackID < other.trackID;
    }
};

// Key for pixel-level grouping: one entry per (layer, panel, isHorizontal, col, row, track)
struct ScintPixelHitID {
    G4int layerID;
    G4int panelID;
    G4int colID;
    G4int rowID;
    G4bool isHorizontal;
    G4int trackID;
    G4int pdgCode;
    G4int parentID;
    G4bool fromPrimaryLepton;
    G4bool fromPrimaryEMShower;
    G4bool fromTau;

    bool operator<(const ScintPixelHitID& other) const {
        if (layerID != other.layerID) return layerID < other.layerID;
        if (panelID != other.panelID) return panelID < other.panelID;
        if ((int)isHorizontal != (int)other.isHorizontal) return (int)isHorizontal < (int)other.isHorizontal;
        if (colID != other.colID) return colID < other.colID;
        if (rowID != other.rowID) return rowID < other.rowID;
        return trackID < other.trackID;
    }
};

// Per-bar-per-track optical step accumulator for in-gate proportional PE apportionment
struct BarSignalAccum {
    std::vector<std::pair<long long, G4double>> stepPE; // (timeBinPs, stepPEMean)
};

using PhysicalBarKey = std::tuple<G4int, G4int, G4int>;

class ScintillatorSD : public G4VSensitiveDetector
{
public:
    ScintillatorSD(const G4String& name, const G4String& hitsCollectionName,
                   const G4String& pixelHitsCollectionName);
    ~ScintillatorSD() override = default;

    void Initialize(G4HCofThisEvent* hitCollection) override;
    G4bool ProcessHits(G4Step* step, G4TouchableHistory* history) override;
    void EndOfEvent(G4HCofThisEvent* hitCollection) override;

    static const ScintDigitizerConfig& GetConfig();

    // ---- Muon ancestry tracking (same as PixelSD) ----
    static void RecordMuonDescendant(G4int trackID, G4bool fromMuon);
    static G4bool IsFromMuon(G4int trackID);
    static void ClearMuonHistory();

    // panelID/layerID lookup tables built by DetectorConstruction::ComputeSiliconZPositions(),
    // indexed directly by the PinpointBlock/FortuneBlock G4 copy number seen in the touchable
    // hierarchy.
    void SetLayerIndexing(std::vector<G4int> pinpointPanelID, std::vector<G4int> pinpointLayerID,
                          std::vector<G4int> fortunePanelIDBase, std::vector<G4int> fortuneLayerID,
                          G4int numScintLayersPerModule) {
        fPinpointPanelID = std::move(pinpointPanelID);
        fPinpointLayerID = std::move(pinpointLayerID);
        fFortunePanelIDBase = std::move(fortunePanelIDBase);
        fFortuneLayerID = std::move(fortuneLayerID);
        fNumScintLayersPerModule = numScintLayersPerModule;
    }

private:
    ScintHitsCollection* fHitsCollection = nullptr;
    ScintHitsCollection* fPixelHitsCollection = nullptr;

    // Per-event member accumulators (replaces non-thread-safe file-scope statics; audit D-10)
    std::map<ScintBarHitID, G4double> fBarEnergyMap;
    std::map<ScintBarHitID, G4double> fBarVisEnergyMap;
    std::map<ScintBarHitID, G4bool>   fBarFromMuonMap;
    std::map<ScintPixelHitID, G4double> fPixelEnergyMap;
    std::map<ScintPixelHitID, G4bool>   fPixelFromMuonMap;
    std::map<ScintBarHitID, BarSignalAccum> fBarSignalMap;
    std::map<PhysicalBarKey, std::map<long long, G4double>> fBarPulseMap;

    std::vector<G4int> fPinpointPanelID;    // indexed by PinpointBlock copy number
    std::vector<G4int> fPinpointLayerID;    // indexed by PinpointBlock copy number
    std::vector<G4int> fFortunePanelIDBase; // indexed by FortuneBlock copy number
    std::vector<G4int> fFortuneLayerID;     // indexed by FortuneBlock copy number
    G4int fNumScintLayersPerModule = 0;
};

#endif

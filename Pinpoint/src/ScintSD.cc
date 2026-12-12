#include "ScintSD.hh"
#include "ScintHit.hh"
#include "BirksStudyCollector.hh"
#include "PinpointDigiRNG.hh"

#include "G4Box.hh"
#include "G4EmSaturation.hh"
#include "G4Event.hh"
#include "G4HCofThisEvent.hh"
#include "G4LossTableManager.hh"
#include "G4ParticleDefinition.hh"
#include "G4PhysicalConstants.hh"
#include "G4RunManager.hh"
#include "G4SDManager.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4TouchableHistory.hh"
#include "G4Track.hh"
#include "G4VTouchable.hh"
#include "G4ios.hh"
#include "TrackInformation.hh"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

namespace {
thread_local std::set<G4int> tlsScintMuonDescendants;
} // namespace

const ScintDigitizerConfig& ScintillatorSD::GetConfig()
{
    static const ScintDigitizerConfig cfg = ([]() {
        ScintDigitizerConfig c;
        if (const char* env = std::getenv("PINPOINT_DISABLE_BIRKS")) {
            c.disableBirks = (std::string(env) == "1");
        }
        c.sipmNPix = pinpoint_digi::parse_env_double("PINPOINT_SIPM_NPIX", c.sipmNPix);
        if (const char* env = std::getenv("PINPOINT_SIPM_DET_SAT")) {
            c.deterministicSat = (std::string(env) == "1");
        }
        c.timeThrPE = std::max(1, pinpoint_digi::parse_env_int("PINPOINT_SIPM_TIME_THR_PE", c.timeThrPE));
        c.ttsNs = std::max(0.0, pinpoint_digi::parse_env_double("PINPOINT_SIPM_TTS_NS", c.ttsNs));
        c.adcGateNs = pinpoint_digi::parse_env_double("PINPOINT_SIPM_GATE_NS", c.adcGateNs);
        return c;
    })();
    return cfg;
}

ScintillatorSD::ScintillatorSD(const G4String& name, const G4String& hitsCollectionName,
                               const G4String& pixelHitsCollectionName)
    : G4VSensitiveDetector(name)
{
    collectionName.insert(hitsCollectionName);
    collectionName.insert(pixelHitsCollectionName);
}

void ScintillatorSD::Initialize(G4HCofThisEvent* hce)
{
    fHitsCollection = new ScintHitsCollection(SensitiveDetectorName, collectionName[0]);
    G4int hcID = G4SDManager::GetSDMpointer()->GetCollectionID(collectionName[0]);
    hce->AddHitsCollection(hcID, fHitsCollection);

    fPixelHitsCollection = new ScintHitsCollection(SensitiveDetectorName, collectionName[1]);
    G4int pixelHcID = G4SDManager::GetSDMpointer()->GetCollectionID(collectionName[1]);
    hce->AddHitsCollection(pixelHcID, fPixelHitsCollection);

    fBarEnergyMap.clear();
    fBarVisEnergyMap.clear();
    fBarFromMuonMap.clear();
    fPixelEnergyMap.clear();
    fPixelFromMuonMap.clear();
    fBarSignalMap.clear();
    fBarPulseMap.clear();
}

G4bool ScintillatorSD::ProcessHits(G4Step* step, G4TouchableHistory*)
{
    G4Track* track = step->GetTrack();
    // Keep neutral-hadron filter under FTFP_BERT (audit D-05): live Geant4 11.3.0
    // tests on G4_PLASTIC_SC_VINYLTOLUENE (k_B = 0.126 mm/MeV) confirm that
    // G4EmSaturation returns Vis/E = 0.9839 (unquenched, independent of step length;
    // 7.2x higher than a 50 keV recoil proton's 0.1370) for neutral neutron (PDG==2112)
    // local deposits, whereas gamma (PDG==22) deposits are properly CSDA-quenched
    // (Vis/E = 0.8693 at 50 keV, matching a 50 keV electron's 0.8639).
    if (track->GetDefinition()->GetPDGCharge() == 0.0 &&
        track->GetDefinition()->GetPDGEncoding() != 22) {
        if (BirksStudyCollector::IsEnabled()) {
            BirksStudyCollector::GetInstance()->RecordNeutralHadronStep(step);
        }
        return false;
    }

    G4double edep = step->GetTotalEnergyDeposit();
    if (edep <= 0.) return false;

    G4StepPoint* preStep  = step->GetPreStepPoint();
    G4StepPoint* postStep = step->GetPostStepPoint();
    G4TouchableHandle touchable = preStep->GetTouchableHandle();

    G4int panelID      = -1;
    G4int layerID      = -1;
    G4int scintRowID   = -1;
    G4int scintColID   = -1;
    G4int scintPixelID = -1;
    G4bool isHorizontal = false;

    // Current geometry hierarchy (innermost -> outermost) for a scintillator hit:
    //   VertBar/HorizBar -> VertSlot/HorizSlot (replica, bar index)
    //   -> Scintillator (Pinpoint block's single panel) or Scintillator_Vertical/Scintillator_Horizontal
    //      (Fortune block's per-group panels, group index)
    //   -> PinpointBlock or FortuneBlock (block index) -> Detector -> World
    G4int barCopy   = -1;
    G4int groupCopy = -1;
    G4int blockCopy = -1;
    G4bool isFortuneBlock = false;

    const G4int depth = touchable->GetHistoryDepth();
    for (G4int i = 0; i < depth; ++i) {
        const G4String& volName = touchable->GetVolume(i)->GetName();
        const G4int copyNum = touchable->GetCopyNumber(i);

        if (volName == "VertSlot")               { barCopy = copyNum; }
        if (volName == "HorizSlot")              { barCopy = copyNum; isHorizontal = true; }
        if (volName == "Scintillator")             groupCopy = 0;
        if (volName == "Scintillator_Vertical")    groupCopy = copyNum;
        if (volName == "Scintillator_Horizontal")  groupCopy = copyNum;
        if (volName == "PinpointBlock")          { blockCopy = copyNum; isFortuneBlock = false; }
        if (volName == "FortuneBlock")           { blockCopy = copyNum; isFortuneBlock = true; }
        if (volName == "ScintPixel")               scintPixelID = copyNum;
    }

    if (barCopy < 0 || blockCopy < 0 || groupCopy < 0) {
        G4Exception("ScintillatorSD", "Hit001", JustWarning,
                    "Could not find scintillator bar/panel/block volume in touchable hierarchy!");
        return false;
    }

    if (isHorizontal) scintRowID = barCopy;
    else              scintColID = barCopy;

    if (!isFortuneBlock) {
        if (blockCopy < 0 || blockCopy >= static_cast<G4int>(fPinpointPanelID.size())) {
            G4Exception("ScintillatorSD", "Hit002", JustWarning,
                        "PinpointBlock copy number out of range for scint layer indexing!");
            return false;
        }
        layerID = fPinpointLayerID[blockCopy];
        panelID = fPinpointPanelID[blockCopy];
    } else {
        if (blockCopy < 0 || blockCopy >= static_cast<G4int>(fFortunePanelIDBase.size())) {
            G4Exception("ScintillatorSD", "Hit002", JustWarning,
                        "FortuneBlock copy number out of range for scint layer indexing!");
            return false;
        }
        layerID = fFortuneLayerID[blockCopy];
        panelID = fFortunePanelIDBase[blockCopy]
                + groupCopy * 2
                + (isHorizontal ? 1 : 0);
    }

    if (scintPixelID >= 0) {
        if (isHorizontal) scintColID = scintPixelID;
        else              scintRowID = scintPixelID;
    }

    G4int trackID  = track->GetTrackID();
    G4int parentID = track->GetParentID();
    G4int pdgCode  = track->GetParticleDefinition()->GetPDGEncoding();

    const auto* info = static_cast<const TrackInformation*>(track->GetUserInformation());
    G4bool fromPrimaryLepton = (info && info->IsTrackFromPrimaryLepton()) &&
                               (std::abs(pdgCode) == 11 || std::abs(pdgCode) == 13 || std::abs(pdgCode) == 15);
    G4bool fromPrimaryEMShower = info && info->IsTrackFromPrimaryEMShower();
    G4bool fromTau = info && info->IsTrackFromTau();
    G4bool fromPrimaryMuon = (info && info->IsTrackFromPrimaryMuon()) || IsFromMuon(trackID);

    // Bar-level: accumulate raw energy deposit per (layer, panel, isHorizontal, bar, track)
    G4int barID = isHorizontal ? scintRowID : scintColID;
    ScintBarHitID barID_key {layerID, panelID, barID, isHorizontal, trackID, pdgCode, parentID,
                             fromPrimaryLepton, fromPrimaryEMShower, fromTau};
    fBarEnergyMap[barID_key] += edep;
    if (fromPrimaryMuon) fBarFromMuonMap[barID_key] = true;

    // Fast BC-408 light/PE model with Birks' law quenching (k_B = 0.126 mm/MeV on vinyltoluene).
    // Uses step midpoint & clamped distance to SiPM (audit D-04).
    const auto& cfg = GetConfig();
    if (const G4Box* barBox = dynamic_cast<const G4Box*>(touchable->GetVolume()->GetLogicalVolume()->GetSolid())) {
        const G4double halfLength = isHorizontal ? barBox->GetXHalfLength() : barBox->GetYHalfLength();
        // Charged tracks deposit continuously along the step -> use step midpoint;
        // neutral gammas (PDG==22) deposit discretely at the interaction vertex -> use postStep.
        const bool isGamma = (pdgCode == 22);
        const G4ThreeVector depPos = postStep
            ? (isGamma ? postStep->GetPosition()
                       : 0.5 * (preStep->GetPosition() + postStep->GetPosition()))
            : preStep->GetPosition();
        const G4double depTime = postStep
            ? (isGamma ? postStep->GetGlobalTime()
                       : 0.5 * (preStep->GetGlobalTime() + postStep->GetGlobalTime()))
            : preStep->GetGlobalTime();

        const G4ThreeVector localPos = touchable->GetHistory()->GetTopTransform().TransformPoint(depPos);
        // Single-ended readout: SiPM at local +Y for vertical bars, local -X for horizontal bars.
        const G4double rawDist = isHorizontal ? (localPos.x() + halfLength) : (halfLength - localPos.y());
        const G4double distToSiPM = std::clamp(rawDist, 0.0, 2.0 * halfLength);

        G4double visEdepBirks = edep;
        if (!cfg.disableBirks || BirksStudyCollector::IsEnabled()) {
            if (G4EmSaturation* emSat = G4LossTableManager::Instance()->EmSaturation()) {
                visEdepBirks = emSat->VisibleEnergyDepositionAtAStep(step);
            }
        }
        const G4double visEdep = cfg.disableBirks ? edep : visEdepBirks;
        fBarVisEnergyMap[barID_key] += visEdep;

        const G4double attenExp = std::exp(-distToSiPM / ScintDigitizerConfig::kAttenuationLength);
        const G4double attenuated = visEdep * ScintDigitizerConfig::kLightYield * attenExp;
        const G4double arrivalTime = depTime + distToSiPM / ScintDigitizerConfig::kGroupVelocity;
        const G4double stepPEMean = attenuated
                                  * ScintDigitizerConfig::kTransportEff
                                  * ScintDigitizerConfig::kQuantumEff;

        if (BirksStudyCollector::IsEnabled()) {
            const G4double peBirksOn = visEdepBirks * ScintDigitizerConfig::kLightYield * attenExp
                                     * ScintDigitizerConfig::kTransportEff
                                     * ScintDigitizerConfig::kQuantumEff;
            const G4double peBirksOff = edep * ScintDigitizerConfig::kLightYield * attenExp
                                      * ScintDigitizerConfig::kTransportEff
                                      * ScintDigitizerConfig::kQuantumEff;
            BirksStudyCollector::GetInstance()->RecordScintStep(
                step, edep, visEdepBirks, depTime / ns, peBirksOn, peBirksOff);
        }

        if (stepPEMean > 0.0 && std::isfinite(arrivalTime)) {
            // Bound picosecond binning to +/-4e18 ps (~46 days) so ultra-late decays never trigger
            // std::llround UB / LLONG_MIN wraparound that would corrupt tEventPromptPs.
            constexpr double kMaxAbsTimePs = 4.0e18;
            const double arrivalPs = arrivalTime / (0.001 * CLHEP::ns);
            if (arrivalPs >= -kMaxAbsTimePs) {
                const long long timeBinPs = (arrivalPs > kMaxAbsTimePs)
                    ? static_cast<long long>(kMaxAbsTimePs)
                    : static_cast<long long>(std::llround(arrivalPs));
                fBarSignalMap[barID_key].stepPE.emplace_back(timeBinPs, stepPEMean);
                fBarPulseMap[{panelID, isHorizontal ? 1 : 0, barID}][timeBinPs] += stepPEMean;
            }
        }
    }

    // Pixel-level: accumulate energy per (layer, panel, isHorizontal, col, row, track)
    ScintPixelHitID pixelID_key {layerID, panelID, scintColID, scintRowID, isHorizontal, trackID,
                                 pdgCode, parentID, fromPrimaryLepton, fromPrimaryEMShower, fromTau};
    fPixelEnergyMap[pixelID_key] += edep;
    if (fromPrimaryMuon) fPixelFromMuonMap[pixelID_key] = true;

    return true;
}

void ScintillatorSD::EndOfEvent(G4HCofThisEvent*)
{
    const auto& cfg = GetConfig();
    const G4Event* evt = G4RunManager::GetRunManager()->GetCurrentEvent();
    const uint64_t eventID = evt ? static_cast<uint64_t>(evt->GetEventID()) : 0ULL;
    const auto [evK0, evK1] = pinpoint_digi::make_event_key(pinpoint_digi::GetRunDigitizationSeed(), eventID);

    // Relative event-prompt ADC integration gate (audit D-02):
    // Find earliest optical pulse bin across the event so delayed hadronic/Michel hits
    // (> t_prompt + adcGateNs) do not enter prompt saturation or steal prompt PE, while
    // events with shifted vertex time (vt > 0) are never falsely clipped.
    long long tEventPromptPs = std::numeric_limits<long long>::max();
    bool hasAnyPulse = false;
    for (const auto& [barKey, binMap] : fBarPulseMap) {
        for (const auto& [timeBinPs, peMean] : binMap) {
            if (peMean > 0.0) {
                if (!hasAnyPulse || timeBinPs < tEventPromptPs) {
                    tEventPromptPs = timeBinPs;
                    hasAnyPulse = true;
                }
                break; // std::map is ordered ascending by timeBinPs
            }
        }
    }
    const bool useGate = std::isfinite(cfg.adcGateNs) && (cfg.adcGateNs > 0.0) && hasAnyPulse;
    long long gateCutoffPs = std::numeric_limits<long long>::max();
    if (useGate) {
        constexpr double kMaxGateWidthPs = 4.0e18;
        const long long gateWidthPs = static_cast<long long>(
            std::llround(std::min(cfg.adcGateNs / 0.001, kMaxGateWidthPs)));
        gateCutoffPs = tEventPromptPs + gateWidthPs;
    }

    struct PendingHit {
        ScintHit* hit;
        G4double  trackPEMean;
    };
    std::map<PhysicalBarKey, std::vector<PendingHit>> barGroups;

    // Bar-level hits: sum of all energy in the same bar per track (raw edep preserved untouched)
    for (const auto& [hitID, edep] : fBarEnergyMap) {
        if (edep <= 0.) continue;
        auto* hit = new ScintHit();
        hit->SetLayerID(hitID.layerID);
        hit->SetPanelID(hitID.panelID);
        hit->SetColID(hitID.isHorizontal ? -1 : hitID.barID);
        hit->SetRowID(hitID.isHorizontal ? hitID.barID : -1);
        hit->SetIsHorizontal(hitID.isHorizontal);
        hit->SetTrackID(hitID.trackID);
        hit->SetParentID(hitID.parentID);
        hit->SetPDGCode(hitID.pdgCode);
        hit->SetEnergyDeposit(edep);
        hit->SetVisibleEnergyDeposit(fBarVisEnergyMap.count(hitID) ? fBarVisEnergyMap[hitID] : 0.0);
        hit->SetFromMuon(fBarFromMuonMap.count(hitID) ? fBarFromMuonMap[hitID] : false);
        hit->SetFromPrimaryLepton(hitID.fromPrimaryLepton);
        hit->SetFromPrimaryEMShower(hitID.fromPrimaryEMShower);
        hit->SetFromTau(hitID.fromTau);

        G4double trackPEMean = 0.0;
        const auto sigIt = fBarSignalMap.find(hitID);
        if (sigIt != fBarSignalMap.end()) {
            for (const auto& [binPs, peVal] : sigIt->second.stepPE) {
                if (!useGate || binPs <= gateCutoffPs) {
                    trackPEMean += peVal;
                }
            }
        }
        hit->SetPhotoelectrons(0);
        hit->SetHitTime(ScintDigitizerConfig::kInvalidHitTime);

        barGroups[{hitID.panelID, hitID.isHorizontal ? 1 : 0, hitID.barID}].push_back({hit, trackPEMean});
        fHitsCollection->insert(hit);
    }

    // Physical bar-channel PE generation, stochastic SiPM microcell saturation, and threshold-crossing
    // timing using stateless Philox4x32-10 RNG (audit D-01, D-02, D-03).
    // Retaining kKeepTop = timeThrPE earliest photons per bin is mathematically exact for the
    // global timeThrPE-th order statistic across all bins.
    const int kKeepTop = cfg.timeThrPE;
    const G4double jitterSigma = cfg.ttsNs * ns;
    const bool sipmSatEnabled =
        std::isfinite(cfg.sipmNPix) && (cfg.sipmNPix >= 1.0) && (cfg.sipmNPix < 1.0e18);
    double sumPeRawEvt = 0.0;
    double sumPeSatEvt = 0.0;
    int    nBarsGt0Evt = 0;
    int    nBarsSat90Evt = 0;
    int    nBarsSat98Evt = 0;

    for (auto& [barKey, vec] : barGroups) {
        const auto [panelID, isHorizInt, barID] = barKey;
        const uint32_t barCode = pinpoint_digi::make_bar_code(panelID, isHorizInt, barID);

        long long totalRaw = 0;
        std::vector<G4double> earliestPE;
        earliestPE.reserve(32);

        const auto pIt = fBarPulseMap.find(barKey);
        if (pIt != fBarPulseMap.end()) {
            uint32_t binOrdinal = 0;
            for (const auto& [timeBinPs, peMean] : pIt->second) {
                if (useGate && timeBinPs > gateCutoffPs) break; // map is sorted ascending
                if (peMean <= 0.0) continue;

                pinpoint_digi::PhiloxStream stPois(evK0, evK1, barCode, 1u, binOrdinal);
                const long long k = stPois.next_poisson(peMean);
                if (k > 0) {
                    totalRaw += k;
                    // Exact Renyi order-statistics sampling for the earliest m of k i.i.d. Exp(kDecayConstant)
                    const int m = static_cast<int>(std::min<long long>(k, kKeepTop));
                    pinpoint_digi::PhiloxStream stExp(evK0, evK1, barCode, 2u, binOrdinal);
                    G4double tOrd = static_cast<G4double>(timeBinPs) * (0.001 * ns);
                    for (int r = 0; r < m; ++r) {
                        tOrd += stExp.next_exp(ScintDigitizerConfig::kDecayConstant / static_cast<double>(k - r));
                        earliestPE.push_back(tOrd);
                    }
                }
                ++binOrdinal;
            }
        }

        if (totalRaw <= 0) {
            continue;
        }

        long long totalSat = totalRaw;
        if (sipmSatEnabled) {
            if (cfg.deterministicSat) {
                const double satMean = -cfg.sipmNPix * std::expm1(-static_cast<double>(totalRaw) / cfg.sipmNPix);
                totalSat = std::clamp(static_cast<long long>(std::llround(satMean)), 0LL, totalRaw);
            } else {
                pinpoint_digi::PhiloxStream stSat(evK0, evK1, barCode, 3u, 0u);
                totalSat = stSat.next_cond_occupancy(totalRaw, cfg.sipmNPix);
            }
        }
        sumPeRawEvt += static_cast<double>(totalRaw);
        if (totalSat <= 0) {
            continue;
        }
        sumPeSatEvt += static_cast<double>(totalSat);
        ++nBarsGt0Evt;
        if (sipmSatEnabled) {
            if (static_cast<double>(totalSat) >= 0.90 * cfg.sipmNPix) ++nBarsSat90Evt;
            if (static_cast<double>(totalSat) >= 0.98 * cfg.sipmNPix) ++nBarsSat98Evt;
        }

        // Unclamped valid threshold-crossing timing with explicit -999.0 ns invalid sentinel (audit D-03)
        bool hasValidBarTime = false;
        G4double barTime = ScintDigitizerConfig::kInvalidHitTime;
        if (totalSat >= cfg.timeThrPE && static_cast<int>(earliestPE.size()) >= cfg.timeThrPE) {
            std::sort(earliestPE.begin(), earliestPE.end());
            const G4double tCross = earliestPE[static_cast<std::size_t>(cfg.timeThrPE - 1)];
            G4double jitter = 0.0;
            if (jitterSigma > 0.0) {
                pinpoint_digi::PhiloxStream stJit(evK0, evK1, barCode, 4u, 0u);
                jitter = stJit.next_gauss(0.0, jitterSigma);
            }
            const G4double candidateTime = tCross + jitter;
            if (std::isfinite(candidateTime)) {
                barTime = candidateTime;
                hasValidBarTime = true;
            }
        }

        // Apportion integer saturated PEs across in-gate track records via largest-remainder rounding
        totalSat = std::min<long long>(totalSat, static_cast<long long>(std::numeric_limits<G4int>::max()));
        double sumMean = 0.0;
        for (const auto& ph : vec) sumMean += std::max(0.0, ph.trackPEMean);
        long long assigned = 0;
        std::vector<std::pair<double, std::size_t>> remainders;
        remainders.reserve(vec.size());
        std::vector<G4int> alloc(vec.size(), 0);
        for (std::size_t idx = 0; idx < vec.size(); ++idx) {
            const double posMean = std::max(0.0, vec[idx].trackPEMean);
            if (sumMean > 0.0 && posMean <= 0.0) {
                // Out-of-gate or zero-yield track receives strictly 0 PE and invalid sentinel time
                continue;
            }
            const double weight = (sumMean > 0.0)
                                      ? (posMean / sumMean)
                                      : (1.0 / static_cast<double>(vec.size()));
            const double exact = weight * static_cast<double>(totalSat);
            const auto fl = static_cast<long long>(std::floor(exact));
            alloc[idx] = static_cast<G4int>(fl);
            assigned += fl;
            remainders.emplace_back(exact - static_cast<double>(fl), idx);
        }
        std::sort(remainders.begin(), remainders.end(),
                  [](const auto& a, const auto& b) {
                      if (a.first != b.first) return a.first > b.first;
                      return a.second < b.second;
                  });
        long long rem = totalSat - assigned;
        for (std::size_t k = 0; k < remainders.size() && rem > 0; ++k, --rem) {
            alloc[remainders[k].second] += 1;
        }
        for (std::size_t idx = 0; idx < vec.size(); ++idx) {
            vec[idx].hit->SetPhotoelectrons(alloc[idx]);
            vec[idx].hit->SetHitTime((alloc[idx] > 0 && hasValidBarTime)
                                         ? barTime
                                         : ScintDigitizerConfig::kInvalidHitTime);
        }
    }

    // Pixel-level hits: individual scintillator pixel energy per track
    for (const auto& [hitID, edep] : fPixelEnergyMap) {
        if (edep <= 0.) continue;
        auto* hit = new ScintHit();
        hit->SetLayerID(hitID.layerID);
        hit->SetPanelID(hitID.panelID);
        hit->SetColID(hitID.colID);
        hit->SetRowID(hitID.rowID);
        hit->SetIsHorizontal(hitID.isHorizontal);
        hit->SetTrackID(hitID.trackID);
        hit->SetParentID(hitID.parentID);
        hit->SetPDGCode(hitID.pdgCode);
        hit->SetEnergyDeposit(edep);
        hit->SetFromMuon(fPixelFromMuonMap.count(hitID) ? fPixelFromMuonMap[hitID] : false);
        hit->SetFromPrimaryLepton(hitID.fromPrimaryLepton);
        hit->SetFromPrimaryEMShower(hitID.fromPrimaryEMShower);
        hit->SetFromTau(hitID.fromTau);
        fPixelHitsCollection->insert(hit);
    }

    if (BirksStudyCollector::IsEnabled()) {
        const double tPromptNs = hasAnyPulse
            ? (static_cast<double>(tEventPromptPs) * 0.001)
            : (ScintDigitizerConfig::kInvalidHitTime / ns);
        BirksStudyCollector::GetInstance()->RecordScintDigiSummary(
            sumPeRawEvt, sumPeSatEvt, nBarsGt0Evt, nBarsSat90Evt, nBarsSat98Evt, tPromptNs);
    }

    fBarEnergyMap.clear();
    fBarVisEnergyMap.clear();
    fBarFromMuonMap.clear();
    fPixelEnergyMap.clear();
    fPixelFromMuonMap.clear();
    fBarSignalMap.clear();
    fBarPulseMap.clear();

    if (verboseLevel > 1) {
        std::size_t nofHits = fHitsCollection->entries();
        G4cout << G4endl << "-------->Hits Collection: in this event there are " << nofHits
               << " hits in scintillator layers: " << G4endl;
        for (std::size_t i = 0; i < nofHits; ++i)
            (*fHitsCollection)[i]->Print();
    }
}

void ScintillatorSD::RecordMuonDescendant(G4int trackID, G4bool fromMuon)
{
    if (fromMuon) tlsScintMuonDescendants.insert(trackID);
}

G4bool ScintillatorSD::IsFromMuon(G4int trackID)
{
    return tlsScintMuonDescendants.find(trackID) != tlsScintMuonDescendants.end();
}

void ScintillatorSD::ClearMuonHistory()
{
    tlsScintMuonDescendants.clear();
}

#ifndef fasernux_ScintHit_hh
#define fasernux_ScintHit_hh

#include "G4VHit.hh"
#include "G4THitsCollection.hh"
#include "G4Allocator.hh"
#include "G4ThreeVector.hh"
#include "G4Threading.hh"
#include "G4LorentzVector.hh"
#include <CLHEP/Units/SystemOfUnits.h>

class ScintHit : public G4VHit
{
public:
  ScintHit() = default;
  ScintHit(const ScintHit&) = default;
  ~ScintHit() override = default;

  ScintHit& operator=(const ScintHit&) = default;
  G4bool operator==(const ScintHit&) const;

  inline void* operator new(size_t);
  inline void operator delete(void*);

  void Draw() override;
  void Print() override;

  // void SetTrackID(G4int track) { fTrackID = track; }
  // void SetPDGCode(G4int pdg) { fPDGCode = pdg; }
  //void SetRowID(G4int row) { fRowID = row; }
  // void SetColID(G4int column) { fColID = column; }
  void SetPDGCode(G4int pdg) { fPDGCode = pdg; }
  void SetLayerID(G4int layer) { fLayerID = layer; }
  void SetColID(G4int colID) { fColID = colID; }
  void SetRowID(G4int rowID) { fRowID = rowID; }
  void SetPanelID(G4int panelID) { fPanelID = panelID; }
  void SetTrackID(G4int trackID) { fTrackID = trackID; }
  void SetParentID(G4int parentID) { fParentID = parentID; }
  // void SetPos(G4ThreeVector xyz) { fPos = xyz; }
  // void SetIsFromPrimary(G4bool fromPrimary) { fIsFromPrimary = fromPrimary; }
  void SetEnergyDeposit(G4double edep) { fEnergyDeposit = edep; }
  void SetVisibleEnergyDeposit(G4double visEdep) { fVisibleEnergyDeposit = visEdep; }
  void SetFromMuon(G4bool fromMuon) { fFromMuon = fromMuon; }
  // void AddEnergyDeposit(G4double edep) { fEnergyDeposit += edep; }
  void SetP4(const G4LorentzVector& p4) { fP4 = p4; }
  void SetCharge(G4int charge) { fCharge = charge; }
  void SetFromPrimaryPizero(G4bool fromPrimaryPizero) { fFromPrimaryPizero = fromPrimaryPizero; }
  void SetFromFSLPizero(G4bool fromFSLPizero) { fFromFSLPizero = fromFSLPizero; }
  void SetFromPrimaryLepton(G4bool fromPrimaryLepton) { fFromPrimaryLepton = fromPrimaryLepton; }
  void SetFromPrimaryEMShower(G4bool fromPrimaryEMShower) { fFromPrimaryEMShower = fromPrimaryEMShower; }
  void SetFromTau(G4bool fromTau) { fFromTau = fromTau; }
  void SetTruthHitPos(G4ThreeVector pos) { fTruthHitPos = pos; }
  void SetIsHorizontal(G4bool isHorizontal) { fIsHorizontal = isHorizontal; }
  void SetPhotoelectrons(G4int nPE) { fPhotoelectrons = nPE; }
  void SetHitTime(G4double t) { fHitTime = t; }

  G4int GetPDGCode() const { return fPDGCode; }
  G4int GetLayerID() const { return fLayerID; }
  G4int GetPanelID() const { return fPanelID; }
  G4int GetColID() const { return fColID; }
  G4int GetRowID() const { return fRowID; }
  G4int GetTrackID() const { return fTrackID; }
  G4int GetParentID() const { return fParentID; }
  G4LorentzVector GetP4() const { return fP4; }
  G4int GetCharge() const { return fCharge; }
  G4ThreeVector GetTruthHitPos() const { return fTruthHitPos; }
  // G4bool GetIsFromPrimary() const { return fIsFromPrimary; }
  G4double GetEnergyDeposit() const { return fEnergyDeposit; }
  G4double GetVisibleEnergyDeposit() const { return fVisibleEnergyDeposit; }
  G4bool GetFromMuon() const { return fFromMuon; }
  G4double GetPx() const { return fP4.px(); }
  G4double GetPy() const { return fP4.py(); }
  G4double GetPz() const { return fP4.pz(); }
  G4double GetEnergy() const { return fP4.e(); }
  G4bool GetFromPrimaryPizero() const { return fFromPrimaryPizero; }
  G4bool GetFromFSLPizero() const { return fFromFSLPizero; }
  G4bool GetFromPrimaryLepton() const { return fFromPrimaryLepton; }
  G4bool GetFromPrimaryEMShower() const { return fFromPrimaryEMShower; }
  G4bool GetFromTau() const { return fFromTau; }
  G4bool GetIsHorizontal() const { return fIsHorizontal; }
  G4int GetPhotoelectrons() const { return fPhotoelectrons; }
  G4double GetHitTime() const { return fHitTime; }


private:
  G4int fTrackID = -1;
  G4int fParentID = -1;
  G4int fPDGCode = 0;
  G4LorentzVector fP4 = G4LorentzVector();
  G4int fRowID = -999;
  G4int fColID = -999;
  G4int fLayerID = -999;
  G4int fPanelID = -999;
  G4int fCharge = 0;
  G4bool fFromPrimaryLepton = false;
  G4bool fFromPrimaryPizero = false;
  G4bool fFromFSLPizero = false;
  G4ThreeVector fTruthHitPos;

  G4double fEnergyDeposit = 0.0;
  G4double fVisibleEnergyDeposit = 0.0;
  G4bool fFromMuon = false;
  G4bool fFromPrimaryEMShower = false;
  G4bool fFromTau = false;
  G4bool fIsHorizontal = false;

  G4int fPhotoelectrons = -1;  // Poisson-smeared PE count at the SiPM; -1 = not computed (e.g. pixel-level hits)
  G4double fHitTime = -999.0 * CLHEP::ns;  // global time the pulse crosses discriminator; -999.0 ns = invalid/untriggered sentinel (audit D-03)

};


using ScintHitsCollection = G4THitsCollection<ScintHit>;

extern G4ThreadLocal G4Allocator<ScintHit>* ScintHitAllocator;


inline void* ScintHit::operator new(size_t)
{
  if (!ScintHitAllocator) ScintHitAllocator = new G4Allocator<ScintHit>;
  return (void*)ScintHitAllocator->MallocSingle();
}


inline void ScintHit::operator delete(void* hit)
{
  ScintHitAllocator->FreeSingle((ScintHit*)hit);
}


#endif

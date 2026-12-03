#include "generators/GeneratorBase.hh"
#include "generators/GPSGenerator.hh"
#include "generators/GeneratorVertexMetadata.hh"

#include "G4GeneralParticleSource.hh"
#include "G4SystemOfUnits.hh"
#include "G4ParticleTable.hh"
#include "G4LorentzVector.hh"
#include "Randomize.hh"

GPSGenerator::GPSGenerator()
{
  fGeneratorName = "gun";
  fMessenger = nullptr; // rely on standard /gps/ directory

  fGPS = new G4GeneralParticleSource();
  if (fGPS->GetNumberofSource() == 0) {
    fGPS->AddaSource(1.0);
  }
  // Re-bind G4GeneralParticleSourceMessenger::fParticleGun to source 0 (Geant4 11.3.0
  // onlyOnce guard is not reset after ~G4GeneralParticleSource() destroys the messenger).
  fGPS->SetCurrentSourceto(0);

  // set GPS default values, 
  // this are usually overriden in macro
  G4ParticleDefinition* myParticle;
  myParticle = G4ParticleTable::GetParticleTable()->FindParticle("e-");
  fGPS->SetParticleDefinition(myParticle);
  fGPS->GetCurrentSource()->GetEneDist()->SetMonoEnergy(5*GeV);  // kinetic energy
  fGPS->GetCurrentSource()->GetAngDist()->SetParticleMomentumDirection(G4ThreeVector(0,0,1));
  // Do not clobber Geant4's global RNG seeds with time(NULL) here (audit H4):
  // macro /random/setSeeds must be honored regardless of command ordering.
  fGPS->GetCurrentSource()->GetPosDist()->SetPosDisType("Point");
  fGPS->GetCurrentSource()->GetPosDist()->SetCentreCoords(G4ThreeVector(0., 0., 0.));

}

GPSGenerator::~GPSGenerator()
{
  delete fGPS;
  delete fMessenger;
}

void GPSGenerator::LoadData()
{ // nothing to load!
} 

void GPSGenerator::GeneratePrimaries(G4Event* anEvent) 
{
  // complete line from PrimaryGeneratorAction..
  G4cout << "): General Particle Source ===oooOOOooo===" << G4endl;

  // preparing to ship metadata
  GeneratorVertexMetadata metadata;
  metadata.generatorType = fGeneratorName;
  metadata.processName = "Gun";
  metadata.weight = 1.0;
  metadata.pdg = fGPS->GetParticleDefinition()->GetPDGEncoding();
  metadata.mass = fGPS->GetParticleDefinition()->GetPDGMass(); 
  metadata.charge = fGPS->GetParticleDefinition()->GetPDGCharge(); 
  // G4cout << "Primary particle PDG code: " << metadata.pdg << G4endl;
  // G4PrimaryVertex* vtx = anEvent->GetPrimaryVertex();
  // if (!vtx) {
  //   G4cerr << "ERROR: No primary vertex or particles found!" << G4endl;
  //   return;
  // }

  // G4cout << "Primary vertex position (x,y,z,t) : (" << vtx->GetX0()/mm << ", " << vtx->GetY0()/mm << ", " << vtx->GetZ0()/mm << ", " << vtx->GetT0()/ns << ") mm, ns" << G4endl;
  // G4PrimaryParticle* pp = vtx->GetPrimary(0);
  // metadata.x4 = G4LorentzVector(vtx->GetX0(),vtx->GetY0(),vtx->GetZ0(),vtx->GetT0());
  // metadata.p4 = G4LorentzVector(pp->GetPx(),pp->GetPy(),pp->GetPz(),pp->GetTotalEnergy());
  fVertexMetadata.push_back(metadata);

  fGPS->GeneratePrimaryVertex(anEvent);
}




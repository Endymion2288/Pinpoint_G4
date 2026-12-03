#include "PrimaryGeneratorMessenger.hh"
#include "PrimaryGeneratorAction.hh"

#include "generators/GeneratorBase.hh"
#include "generators/GENIEGenerator.hh"
#include "generators/HepMCGenerator.hh"
#include "generators/GFaserGenerator.hh"
#include "generators/GPSGenerator.hh"

#include "EventInformation.hh"

#include "G4Event.hh"
#include "G4Exception.hh"
#include "G4RunManager.hh"

G4long PrimaryGeneratorAction::fFirstEvent = -1;
G4long PrimaryGeneratorAction::fLastEvent = -1;

PrimaryGeneratorAction::PrimaryGeneratorAction()
{
  // create a messenger for this class
  fGenMessenger = new PrimaryGeneratorMessenger(this);

  // start with default generator
  fGenerator = new GPSGenerator();
  fInitialized = false;

}

PrimaryGeneratorAction::~PrimaryGeneratorAction()
{
  delete fGenerator;
  delete fGenMessenger;
}

void PrimaryGeneratorAction::SetGenerator(G4String name)
{
  G4StrUtil::to_lower(name);

  if (name == "gun" && dynamic_cast<GPSGenerator*>(fGenerator) != nullptr) {
    // Reuse existing GPSGenerator to avoid tearing down Geant4's singleton
    // G4GeneralParticleSourceData / G4GeneralParticleSourceMessenger state.
    fInitialized = false;
    return;
  }

  delete fGenerator;
  fGenerator = nullptr;
  fInitialized = false;

  if( name == "genie" )
    fGenerator = new GENIEGenerator();
  else if ( name == "gfaser" ) {
    GFaserGenerator* gfaserGen = new GFaserGenerator();
    if (fFirstEvent >= 0) {
      gfaserGen->SetFirstEvent(fFirstEvent);
    }
    if (fLastEvent >= 0) {
      gfaserGen->SetLastEvent(fLastEvent);
    }
    fGenerator = gfaserGen;
  }
  else if( name == "hepmc" )
    fGenerator = new HepMCGenerator();
  else if ( name == "gun" )
    fGenerator = new GPSGenerator();
  else{
    G4String err = "Unknown generator option " + name;
    G4Exception("PrimaryGeneratorAction",
                "UnknownOption",
                FatalErrorInArgument,
                err.c_str());
  }
}


void PrimaryGeneratorAction::GeneratePrimaries(G4Event* anEvent)
{
  // load generator data at first event
  // this function opens files, reads trees, etc (if required)
  G4cout << "In PrimaryGeneratorAction::GeneratePrimaries" << G4endl;
  if(!fInitialized){
    fGenerator->LoadData();
    fInitialized = true;
  }

  G4cout << G4endl;
  G4cout << "===oooOOOooo=== Event Generator (# " << anEvent->GetEventID();

  // reset event metadata
  fGenerator->ResetEventMetadata();

  // produce an event with current generator
  fGenerator->GeneratePrimaries(anEvent);

  // save vertex metadata information into the event
  anEvent->SetUserInformation(new EventInformation(fGenerator->GetEventMetadata()));

}

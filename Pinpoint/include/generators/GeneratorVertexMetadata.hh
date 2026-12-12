#ifndef GENERATOR_VERTEX_METDATA_HH
#define GENERATOR_VERTEX_METDATA_HH

#include <string>
#include "G4LorentzVector.hh"

// Metadata information on each generated vertex
// Store input interaction/decay process information
struct GeneratorVertexMetadata 
{
  std::string generatorType;  ///< which generator class
  std::string processName;    ///< which process
  double weight = 1.0;        ///< process weight

  int pdg = -1;      ///< initiator pdg
  G4LorentzVector x4 = G4LorentzVector(); ///< initiator 4-position (vertex)
  G4LorentzVector p4 = G4LorentzVector(); ///< initiator 4-momentum
  double mass = -1;  ///< initiator mass
  double charge = 0; ///< initiator charge

  int intType = -1;           ///< interaction type 
  int scatteringType = -1;    ///< scattering type 
  int fsl_pdg = -1;           ///< final state lepton pdg

  int tgt_pdg = -1;     ///< target pdg
  int tgt_A = -1;       ///< nuclear target A
  int tgt_Z = -1;       ///< nuclear target Z
  int hitnuc_pdg = -1;  ///< hit nucleon pdg
  
  double xs = -1.0;  ///< cross-section
  double Q2 = -1.0;  ///< momentum transfer
  double xBj = 0.0;  ///< Bjorken x
  double y = -1.0;   ///< inelasticity
  double W = -1.0;   ///< hadronic invariant mass

  std::string vtxMatName = "unknown";  ///< G4Navigator material name at primary vertex
  std::string vtxVolName = "unknown";  ///< G4Navigator physical volume name at primary vertex
  int vtxMatZ = -1;                    ///< Dominant atomic number Z of G4Navigator vertex material

  bool is_cc = false;                  ///< Weak CC interaction flag from generator
  bool is_nc = false;                  ///< Weak NC interaction flag from generator
  int weak_lep_pdg = 0;                ///< PDG code of unique primary weak CC lepton (0 if none/NC)
  double weak_lep_E_mev = 0.0;         ///< True total energy of primary weak CC lepton [MeV]
  double weak_lep_p_mev = 0.0;         ///< True momentum magnitude of primary weak CC lepton [MeV]
  double weak_lep_pt_mev = 0.0;        ///< True transverse momentum of primary weak CC lepton [MeV]
  double weak_lep_eta = 0.0;           ///< True pseudorapidity of primary weak CC lepton

};

#endif
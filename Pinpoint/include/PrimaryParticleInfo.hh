#ifndef PINPOINT_PRIMARY_PARTICLE_INFO_HH
#define PINPOINT_PRIMARY_PARTICLE_INFO_HH

#include <cstdint>

#include "G4Types.hh"
#include "G4VUserPrimaryParticleInformation.hh"

// Disjoint primary-neutrino-product ancestry classes assigned at primary-vertex creation.
enum class PrimaryAncestryClass : std::uint8_t
{
  kCCLepton   = 0,  // Unique weak CC final-state lepton (status==1, pdg==fspl, firstMother==0)
  kHadEM      = 1,  // Primary pi0, eta, eta', prompt gamma, and non-weak meson Dalitz e/mu
  kHadNuclear = 2,  // Primary charged/neutral hadrons and recoil nuclei
  kCharmDecay = 3   // Primary charmed hadrons (and generator-level charm decay leptons)
};

// Single shared charmed-hadron PDG predicate used by GFaserGenerator, BirksGenealogy, and TrackingAction.
inline bool IsCharmedHadronPDG(G4int absPDG)
{
  return (absPDG == 411  || absPDG == 421  || absPDG == 431  ||
          absPDG == 4122 || absPDG == 4112 || absPDG == 4212 ||
          absPDG == 4222 || absPDG == 4132 || absPDG == 4232);
}

// Per-G4PrimaryParticle truth metadata owned and deleted by G4PrimaryParticle.
class PrimaryParticleInfo : public G4VUserPrimaryParticleInformation
{
  public:
    PrimaryParticleInfo(PrimaryAncestryClass ancestry,
                        bool isWeakCCLepton,
                        int gfaserIdx,
                        int gfaserMotherPDG,
                        double trueEMeV,
                        double truePMeV,
                        double truePtMeV,
                        double trueEta)
      : fAncestry(ancestry),
        fIsWeakCCLepton(isWeakCCLepton),
        fGfaserIdx(gfaserIdx),
        fGfaserMotherPDG(gfaserMotherPDG),
        fTrueEMeV(trueEMeV),
        fTruePMeV(truePMeV),
        fTruePtMeV(truePtMeV),
        fTrueEta(trueEta)
    {}

    ~PrimaryParticleInfo() override = default;

    void Print() const override {}

    PrimaryAncestryClass GetAncestryClass() const { return fAncestry; }
    bool IsWeakCCLepton() const { return fIsWeakCCLepton; }
    int GetGfaserIdx() const { return fGfaserIdx; }
    int GetGfaserMotherPDG() const { return fGfaserMotherPDG; }
    double GetTrueEMeV() const { return fTrueEMeV; }
    double GetTruePMeV() const { return fTruePMeV; }
    double GetTruePtMeV() const { return fTruePtMeV; }
    double GetTrueEta() const { return fTrueEta; }

  private:
    PrimaryAncestryClass fAncestry{PrimaryAncestryClass::kHadNuclear};
    bool fIsWeakCCLepton{false};
    int fGfaserIdx{-1};
    int fGfaserMotherPDG{0};
    double fTrueEMeV{0.0};
    double fTruePMeV{0.0};
    double fTruePtMeV{0.0};
    double fTrueEta{0.0};
};

#endif // PINPOINT_PRIMARY_PARTICLE_INFO_HH

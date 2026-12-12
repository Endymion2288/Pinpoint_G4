#include "G4SystemOfUnits.hh"
#include "G4NistManager.hh"
#include "DetectorConstruction.hh"
#include "PixelSD.hh"
#include "ScintSD.hh"
#include "FaserSD.hh"
#include "MagneticField.hh"
#include "PinpointDigiRNG.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4Cons.hh"
#include "G4PVReplica.hh"
#include "G4PVParameterised.hh"
#include "G4SDManager.hh"
#include "G4FieldManager.hh"
#include "G4UserLimits.hh"
#include "G4Mag_UsualEqRhs.hh"
#include "G4ClassicalRK4.hh"
#include "G4ChordFinder.hh"
#include <fstream>
#include "G4VisAttributes.hh"
#include "G4LogicalSkinSurface.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4Material.hh"
#include "G4Navigator.hh"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>

G4ThreadLocal MagneticField* DetectorConstruction::fMagneticField = nullptr;
G4ThreadLocal G4FieldManager* DetectorConstruction::fFieldMgr = nullptr;

DetectorConstruction::DetectorConstruction()
  : G4VUserDetectorConstruction()
{
  messenger = new DetectorConstructionMessenger(this);
  
  fMagneticField = new MagneticField();
}

DetectorConstruction::~DetectorConstruction()
{
  delete messenger;
}


void ConstructFR4() {
    G4NistManager* nist = G4NistManager::Instance();

    // 1. Fetch required basic elements from the NIST database
    G4Element* elH  = nist->FindOrBuildElement("H");
    G4Element* elC  = nist->FindOrBuildElement("C");
    G4Element* elO  = nist->FindOrBuildElement("O");
    G4Element* elSi = nist->FindOrBuildElement("Si");

    // 2. Define Epoxy Resin (Typical composition: C18 H19 O3)
    G4double densityEpoxy = 1.2 * g/cm3;
    G4Material* Epoxy = new G4Material("EpoxyResin", densityEpoxy, 3);
    Epoxy->AddElement(elC, 18);
    Epoxy->AddElement(elH, 19);
    Epoxy->AddElement(elO, 3);

    // 3. Define Woven Glass (Silicon Dioxide - SiO2)
    G4double densityGlass = 2.2 * g/cm3;
    G4Material* Glass = new G4Material("WovenGlass", densityGlass, 2);
    Glass->AddElement(elSi, 1);
    Glass->AddElement(elO,  2);

    // 4. Combine Epoxy and Glass to form FR-4 (Typical ratio: 60% Glass, 40% Epoxy by weight)
    G4double densityFR4 = 1.85 * g/cm3;
    G4Material* matFR4 = new G4Material("FR4", densityFR4, 2);
    matFR4->AddMaterial(Glass, 0.60);
    matFR4->AddMaterial(Epoxy, 0.40);
}


void DetectorConstruction::DefineMaterial()
{
  G4NistManager* nist = G4NistManager::Instance();
  scintillator = nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");
  scintillator->GetIonisation()->SetBirksConstant(0.126 * mm / MeV);

  if (!G4Material::GetMaterial("FR4", false)) {
    ConstructFR4();
  }
  if (!G4Material::GetMaterial("Sm2Co17", false)) {
    G4Element* elSm = nist->FindOrBuildElement("Sm");
    G4Element* elCo = nist->FindOrBuildElement("Co");
    auto* sm2co17 = new G4Material("Sm2Co17", 8.4 * g / cm3, 2);
    sm2co17->AddElement(elSm, 2);
    sm2co17->AddElement(elCo, 17);
  }
}

void DetectorConstruction::ConstructWorldLV()
{
  G4NistManager* nist = G4NistManager::Instance();
  G4Material* worldMaterial = nist->FindOrBuildMaterial("G4_AIR");
  G4Box* worldS = new G4Box("World", 0.5 * fWorldSizeX, 0.5 * fWorldSizeY, 0.5 * fWorldSizeZ);
  fWorldLV = new G4LogicalVolume(worldS, worldMaterial, "WorldLV");
  fWorldLV->SetVisAttributes(false);
}

void DetectorConstruction::ConstructTungstenPlateLV()
{
  G4NistManager* nist = G4NistManager::Instance();
  G4Material* tungstenMaterial = nist->FindOrBuildMaterial("G4_W");
  if (const char* scaleEnv = std::getenv("PINPOINT_W_DENSITY_SCALE")) {
    const double scale = std::atof(scaleEnv);
    if (scale > 0.0 && std::fabs(scale - 1.0) > 1e-9) {
      tungstenMaterial = new G4Material(
          "Pinpoint_W_Scaled", tungstenMaterial->GetDensity() * scale, tungstenMaterial);
      G4cout << "Applied tungsten density scale = " << scale << G4endl;
    }
  }
  G4Box* tungstenS = new G4Box("TungstenPlate", 0.5 * fTungstenWidth, 0.5 * fTungstenHeight, 0.5 * fTungstenPlateThickness);
  fTungstenPlateLV = new G4LogicalVolume(tungstenS, tungstenMaterial, "TungstenPlateLV");
  fTungstenPlateLV->SetVisAttributes(G4VisAttributes(G4Colour(0.5, 0.5, 0.5))); // Dark Gray color for tungsten
}

void DetectorConstruction::ConstructAlWallLV()
{
  G4NistManager* nist = G4NistManager::Instance();
  G4Material* aluminumMaterial = nist->FindOrBuildMaterial("G4_Al");
  G4Box* alWallS = new G4Box("AlWall", 0.5 * fAlWallWidth, 0.5 * fAlWallHeight, 0.5 * fAlWallThickness);
  fAlWallLV = new G4LogicalVolume(alWallS, aluminumMaterial, "AlWallLV");
  fAlWallLV->SetVisAttributes(G4VisAttributes(G4Colour(0.8, 0.8, 0.8))); // Light gray color for aluminum
}

void DetectorConstruction::ConstructPixelSensorLV()
{
  G4NistManager* nist = G4NistManager::Instance();
  G4Material* siliconMaterial = nist->FindOrBuildMaterial("G4_Si");
  G4Box* pixelSensorS = new G4Box("PixelSensor", 0.5 * fPixelSensorWidth, 0.5 * fPixelSensorHeight, 0.5 * fPixelSensorThickness);
  fPixelSensorLV = new G4LogicalVolume(pixelSensorS, siliconMaterial, "PixelSensorLV");

  auto visAttributes = new G4VisAttributes(G4Colour(1.0, 0.0, 0.0)); // Red color for silicon sensor
  visAttributes->SetForceSolid(true);
  visAttributes->SetVisibility(true);
  fPixelSensorLV->SetVisAttributes(visAttributes);

}

void DetectorConstruction::ConstructAlCoolingPlateLV()
{
  G4NistManager* nist = G4NistManager::Instance();
  G4Material* aluminumMaterial = nist->FindOrBuildMaterial("G4_Al");
  G4Box* alCoolingPlateS = new G4Box("AlCoolingPlate", 0.5 * fAlCoolingPlateWidth, 0.5 * fAlCoolingPlateHeight, 0.5 * fAlCoolingPlateThickness);
  fAlCoolingPlateLV = new G4LogicalVolume(alCoolingPlateS, aluminumMaterial, "AlCoolingPlateLV");
  fAlCoolingPlateLV->SetVisAttributes(G4VisAttributes(G4Colour(0.8, 0.8, 0.8))); // Light gray color for aluminum cooling plate
}

void DetectorConstruction::ConstructScintillatorBarLVs()
{
  G4NistManager* nist = G4NistManager::Instance();
  G4Material* scintillatorMaterial = nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");

  G4Box* scintillatorVertical = new G4Box("ScintillatorVert",
      0.5*fScintBarWidth, 0.5*fScintDetectorHeight, 0.5*fScintillatorThickness);
  G4Box* scintillatorHorizontal = new G4Box("ScintillatorHoriz",
      0.5*fScintDetectorWidth, 0.5*fScintBarHeight, 0.5*fScintillatorThickness);
  
  auto visAttributes = new G4VisAttributes(G4Colour(0.0, 0.0, 1.0)); // Blue color for scintillator
  // make invisible for now
  visAttributes->SetVisibility(false);
  visAttributes->SetForceSolid(false);

  fScintillatorVertLV = new G4LogicalVolume(scintillatorVertical, scintillatorMaterial, "ScintillatorVertLV");
  fScintillatorVertLV->SetVisAttributes(visAttributes);

  fScintillatorHorizLV = new G4LogicalVolume(scintillatorHorizontal, scintillatorMaterial, "ScintillatorHorizLV");
  fScintillatorHorizLV->SetVisAttributes(visAttributes);

  // D5 systematic control: attach scintillator step cap iff PINPOINT_SCINT_MAX_STEP_MM > 0
  const double scintMaxStepMm = pinpoint_digi::parse_env_double("PINPOINT_SCINT_MAX_STEP_MM", 0.0);
  if (scintMaxStepMm > 0.0) {
    auto* scintLimits = new G4UserLimits(scintMaxStepMm * mm);
    fScintillatorVertLV->SetUserLimits(scintLimits);
    fScintillatorHorizLV->SetUserLimits(scintLimits);
    G4cout << "Applied scintillator G4UserLimits MaxAllowedStep = " << scintMaxStepMm << " mm" << G4endl;
  }
}

void DetectorConstruction::ConstructScintillatorPanelLVs()
{
  G4NistManager* nist = G4NistManager::Instance();
  G4Material* air = nist->FindOrBuildMaterial("G4_AIR");
  G4bool checkOverlaps = fCheckOverlaps;

  ConstructScintillatorBarLVs();

  // Vertical bars are segmented in X (over the panel's width) and run the full panel height;
  // horizontal bars are segmented in Y (over the panel's height) and run the full panel width.
  const G4int nBarsVert  = NumScintBarsAcross(fScintDetectorWidth);  // vertical bars, across X
  const G4int nBarsHoriz = NumScintBarsAcross(fScintDetectorHeight); // horizontal bars, across Y
  G4double pitchVert = fScintDetectorWidth / nBarsVert;
  G4double pitchHoriz = fScintDetectorHeight / nBarsHoriz;
  G4cout << "Scintillator panels: " << nBarsVert << " vertical bars (pitch " << pitchVert/mm << " mm), "
         << nBarsHoriz << " horizontal bars (pitch " << pitchHoriz/mm << " mm)" << G4endl;

  // ---- Vertical panel: bars long along Y, arranged side-by-side along X ----
  G4Box* solidVertPanel = new G4Box("VertPanel",
      0.5*fScintDetectorWidth, 0.5*fScintDetectorHeight, 0.5*fScintillatorThickness);
  fScintillatorVertPanelLV = new G4LogicalVolume(solidVertPanel, air, "VertPanelLV");

  G4Box* solidVertSlot = new G4Box("VertSlot",
      0.5*pitchVert, 0.5*fScintDetectorHeight, 0.5*fScintillatorThickness);
  G4LogicalVolume* logicVertSlot = new G4LogicalVolume(solidVertSlot, air, "VertSlotLV");

  new G4PVReplica("VertSlot", logicVertSlot, fScintillatorVertPanelLV, kXAxis, nBarsVert, pitchVert);
  new G4PVPlacement(nullptr, G4ThreeVector(), fScintillatorVertLV, "VertBar",
      logicVertSlot, false, 0, checkOverlaps);

  // ---- Horizontal panel: bars long along X, stacked along Y ----
  G4Box* solidHorizPanel = new G4Box("HorizPanel",
      0.5*fScintDetectorWidth, 0.5*fScintDetectorHeight, 0.5*fScintillatorThickness);
  fScintillatorHorizPanelLV = new G4LogicalVolume(solidHorizPanel, air, "HorizPanelLV");

  G4Box* solidHorizSlot = new G4Box("HorizSlot",
      0.5*fScintDetectorWidth, 0.5*pitchHoriz, 0.5*fScintillatorThickness);
  G4LogicalVolume* logicHorizSlot = new G4LogicalVolume(solidHorizSlot, air, "HorizSlotLV");

  new G4PVReplica("HorizSlot", logicHorizSlot, fScintillatorHorizPanelLV, kYAxis, nBarsHoriz, pitchHoriz);
  new G4PVPlacement(nullptr, G4ThreeVector(), fScintillatorHorizLV, "HorizBar",
      logicHorizSlot, false, 0, checkOverlaps);

  auto visAttributesVert = new G4VisAttributes(G4Colour(0.0, 0.0, 1.0)); // Blue color for scintillator panels
  auto visAttributesHoriz = new G4VisAttributes(G4Colour(0.0, 1.0, 0.0)); // Green color for scintillator panels
  visAttributesVert->SetVisibility(true);
  visAttributesVert->SetForceSolid(true);

  visAttributesHoriz->SetVisibility(true);
  visAttributesHoriz->SetForceSolid(true);
  fScintillatorVertPanelLV->SetVisAttributes(visAttributesVert);
  fScintillatorHorizPanelLV->SetVisAttributes(visAttributesHoriz);
}

void DetectorConstruction::ConstructPixelModuleLV()
{
  // Pixel module LV.
  // Consists of Aluminium wall +  Air Gap + Silicon sensor + Aluminium cooling plate + Tungsten plate + Vertical Scintillator + Tungsten plate + Aluminium wall
  // Make air filled box to hold the module components
  // Tungsten plate, scintillator, aluminium cooling plate and BOTH aluminium walls are NOT centred
  // in X: they are all offset by fScintDetectorOffsetX (85mm, set via macro) to the same axis, due
  // to trench dimensions. The tungsten is additionally offset in Y by fTungstenCornerShiftY, to
  // preserve its (-Y, +X) corner as it grew from 42 to 43cm. Only the silicon pixel sensor stays
  // centred at (0,0) in the module.
  const G4double transverseMargin = 1.0 * cm; // extra clearance beyond the minimum required, matching the Fortune module

  const G4double alWallCenterX = fScintDetectorOffsetX; // wall centred on the same axis as the tungsten/scintillator planes
  // Y: the wall, scintillator and cooling plate are all centred at fScintDetectorOffsetY (set via
  // macro, currently 0), and the tungsten sits fTungstenCornerShiftY above that to keep the shared
  // (-X, -Y) corner.
  const G4double stackCenterY = fScintDetectorOffsetY;
  const G4double tungstenCenterX = fScintDetectorOffsetX + fTungstenCornerShiftX;
  const G4double tungstenCenterY = fScintDetectorOffsetY + fTungstenCornerShiftY;

  // Every offset component must fit inside the module's own G4Box bounds, which is symmetric
  // about local (0,0) -- otherwise it protrudes through the box and Geant4's overlap checker
  // (fCheckOverlaps) fatally flags a containment violation at construction time. So the module
  // half-width/half-height must be at least as large as whichever component reaches furthest.
  G4double requiredHalfWidth = std::max({
    0.5 * fPixelSensorWidth,
    std::fabs(alWallCenterX)         + 0.5 * fAlWallWidth,
    std::fabs(tungstenCenterX)       + 0.5 * fTungstenWidth,
    std::fabs(fScintDetectorOffsetX) + 0.5 * fScintDetectorWidth,
    std::fabs(fScintDetectorOffsetX) + 0.5 * fAlCoolingPlateWidth
  });
  G4double requiredHalfHeight = std::max({
    0.5 * fPixelSensorHeight,
    std::fabs(stackCenterY)    + 0.5 * fAlWallHeight,
    std::fabs(tungstenCenterY) + 0.5 * fTungstenHeight,
    std::fabs(stackCenterY)    + 0.5 * fScintDetectorHeight,
    std::fabs(stackCenterY)    + 0.5 * fAlCoolingPlateHeight
  });

  G4double moduleWidth = 2.0 * requiredHalfWidth + transverseMargin; // Width of the module, widened to contain the offset components
  G4double moduleHeight = 2.0 * requiredHalfHeight + transverseMargin; // Height of the module, widened to contain the offset components
  G4double moduleThickness = fAlWallThickness + fScintillatorThickness + fTungstenPlateThickness + fPixelAirGapThickness + fPixelSensorThickness + fAlCoolingPlateThickness + fTungstenPlateThickness + fAlWallThickness; // Total thickness of the module
  
  fPinpointBlockLength = moduleThickness; // Store the total length of the pixel module for later use
  fPinpointBlockWidth = moduleWidth; // Store the total width of the pixel module for later use
  fPinpointBlockHeight = moduleHeight; // Store the total height of the pixel module for later use

  G4cout << "Pixel module total thickness: " << fPinpointBlockLength/mm << " mm" << G4endl;
  G4cout << "Pixel module width: " << fPinpointBlockWidth/mm << " mm" << G4endl;
  G4cout << "Pixel module height: " << fPinpointBlockHeight/mm << " mm" << G4endl;
  G4cout << "Pixel module components:" << G4endl;
  G4cout << "  - Aluminum wall thickness: " << fAlWallThickness/mm << " mm" << G4endl;
  G4cout << "  - Scintillator thickness: " << fScintillatorThickness/mm << " mm" << G4endl;
  G4cout << "  - Tungsten plate thickness: " << fTungstenPlateThickness/mm << " mm" << G4endl;
  G4cout << "  - Air gap thickness: " << fPixelAirGapThickness/mm << " mm" << G4endl;
  G4cout << "  - Silicon sensor thickness: " << fPixelSensorThickness/mm << " mm" << G4endl;
  G4cout << "  - Aluminum cooling plate thickness: " << fAlCoolingPlateThickness/mm << " mm" << G4endl;


  G4Box* pixelModuleS = new G4Box("PixelModule", 0.5 * moduleWidth, 0.5 * moduleHeight, 0.5 * moduleThickness);
  G4NistManager* nist = G4NistManager::Instance();
  G4Material* airMaterial = nist->FindOrBuildMaterial("G4_AIR");
  G4LogicalVolume* pixelModuleLV = new G4LogicalVolume(pixelModuleS, airMaterial, "PixelModuleLV");
  pixelModuleLV->SetVisAttributes(G4VisAttributes(G4Colour(0.9, 0.9, 0.9, 0.1))); // Light gray with some transparency for the module
  fPixelModuleLV = pixelModuleLV; // Store for later use when placing PinpointBlock copies in Construct() (was previously left uninitialized -> segfault)

  // Ensure that the subcomponents are constructed before placing them
  ConstructAlWallLV();
  ConstructTungstenPlateLV();
  ConstructPixelSensorLV();
  fPixelLayerLV = fPixelSensorLV; // Store the sensitive silicon LV for SD attachment and true-position bookkeeping (was previously left uninitialized)
  ConstructAlCoolingPlateLV();
  ConstructScintillatorPanelLVs(); // constructs ScintillatorVertLV / ScintillatorHorizLV once
  scintLVs.push_back(fScintillatorVertLV);  // Register the shared scintillator bar LVs for SD attachment in ConstructSDandField()
  scintLVs.push_back(fScintillatorHorizLV); // (was never populated after the switch to shared vert/horiz bar LVs -> no scintillator hits)

  // Place the components inside the pixel module
  G4double zPosition = -0.5 * moduleThickness; // Start from the back of the module
  new G4PVPlacement(nullptr, G4ThreeVector(alWallCenterX, stackCenterY, zPosition + 0.5 * fAlWallThickness), fAlWallLV, "AlWall_Back", pixelModuleLV, false, 0, fCheckOverlaps);
  zPosition += fAlWallThickness  + fPixelAirGapThickness;
  new G4PVPlacement(nullptr, G4ThreeVector(0, 0, zPosition + 0.5 * fPixelSensorThickness), fPixelSensorLV, "PixelSensor", pixelModuleLV, false, 0, fCheckOverlaps);
  zPosition += fPixelSensorThickness;
  new G4PVPlacement(nullptr, G4ThreeVector(fScintDetectorOffsetX, stackCenterY, zPosition + 0.5 * fAlCoolingPlateThickness), fAlCoolingPlateLV, "AlCoolingPlate", pixelModuleLV, false, 0, fCheckOverlaps);
  zPosition += fAlCoolingPlateThickness;
  new G4PVPlacement(nullptr, G4ThreeVector(tungstenCenterX, tungstenCenterY, zPosition + 0.5 * fTungstenPlateThickness), fTungstenPlateLV, "TungstenPlate", pixelModuleLV, false, 0, fCheckOverlaps);
  zPosition += fTungstenPlateThickness;
  new G4PVPlacement(nullptr, G4ThreeVector(fScintDetectorOffsetX, stackCenterY, zPosition + 0.5 * fScintillatorThickness), fScintillatorVertPanelLV, "Scintillator", pixelModuleLV, false, 0, fCheckOverlaps);
  zPosition += fScintillatorThickness;
  new G4PVPlacement(nullptr, G4ThreeVector(tungstenCenterX, tungstenCenterY, zPosition + 0.5 * fTungstenPlateThickness), fTungstenPlateLV, "TungstenPlate_Front", pixelModuleLV, false, 0, fCheckOverlaps);
  zPosition += fTungstenPlateThickness;
  new G4PVPlacement(nullptr, G4ThreeVector(alWallCenterX, stackCenterY, zPosition + 0.5 * fAlWallThickness), fAlWallLV, "AlWall_Front", pixelModuleLV, false, 0, fCheckOverlaps);
}

void DetectorConstruction::ConstructScintModuleLV()
{
  // This is a module of fNumScintLayersPerModule repeated units of: a tungsten plate, a vertical
  // scintillator bar plane, a second tungsten plate, then a horizontal scintillator bar plane (no
  // air gap -- the second tungsten plate took its place). Both tungsten plates are the same shared
  // fTungstenPlateLV, fTungstenPlateThickness thick. Fortune modules have NO aluminum walls
  // (removed): the module is a bare stack of tungsten/scintillator layers, unlike the Pinpoint
  // (pixel) module, which still has aluminum walls front and back.
  // The tungsten and scintillator bars are NOT centred. They are offset by fScintDetectorOffsetX in
  // the x-direction due to trench dimensions (set via macro). The tungsten is additionally offset in
  // X and Y by fTungstenCornerShiftX/Y, to preserve its (-X, -Y) corner as it grew from 42 to 43cm.
  // Because the scintillator panels and tungsten plates are offset, the module must be wide/tall
  // enough to fully contain them -- otherwise they protrude through the module's own G4Box bounds
  // and Geant4's overlap checker (fCheckOverlaps) fatally flags a containment violation at
  // construction time.
  const G4double transverseMargin = 1.0 * cm; // extra clearance beyond the minimum required

  const G4double tungstenCenterX = fScintDetectorOffsetX + fTungstenCornerShiftX;
  const G4double tungstenCenterY = fScintDetectorOffsetY + fTungstenCornerShiftY; // same Y offset as the panels (see ConstructPixelModuleLV())

  G4double requiredHalfWidth = std::max(
    std::fabs(tungstenCenterX)       + 0.5 * fTungstenWidth,
    std::fabs(fScintDetectorOffsetX) + 0.5 * fScintDetectorWidth
  );
  G4double requiredHalfHeight = std::max(
    std::fabs(tungstenCenterY)       + 0.5 * fTungstenHeight,
    std::fabs(fScintDetectorOffsetY) + 0.5 * fScintDetectorHeight
  );

  G4double moduleWidth = 2.0 * requiredHalfWidth + transverseMargin; // Width of the module, widened to contain the offset panels
  G4double moduleHeight = 2.0 * requiredHalfHeight + transverseMargin; // Height of the module, widened to contain the offset panels
  G4double moduleThickness = fNumScintLayersPerModule * (fTungstenPlateThickness + fScintThickness + fTungstenPlateThickness + fScintThickness); // per layer: W, V, W, H; no aluminum walls in the Fortune module

  fFortuneModuleLength = moduleThickness; // Store the total length of the scintillator module for later use
  fFortuneModuleWidth = moduleWidth; // Store the total width of the scintillator module for later use
  fFortuneModuleHeight = moduleHeight; // Store the total height of the scintillator module for later use
  G4cout << "Scintillator module total thickness: " << fFortuneModuleLength/mm << " mm" << G4endl;
  G4cout << "Scintillator module width: " << fFortuneModuleWidth/mm << " mm" << G4endl;
  G4cout << "Scintillator module height: " << fFortuneModuleHeight/mm << " mm" << G4endl;
  G4cout << "Scintillator module components:" << G4endl;
  G4cout << "  - Scintillator thickness: " << fScintThickness/mm << " mm" << G4endl;
  G4cout << "  - Tungsten plate thickness: " << fTungstenPlateThickness/mm << " mm" << G4endl;
  G4cout << "  - Tungsten plates per layer: 2 (one before each scintillator panel)" << G4endl;
  G4cout << "  - Number of scintillator layers: " << fNumScintLayersPerModule << G4endl;


  G4Box* scintModuleS = new G4Box("ScintModule", 0.5 * moduleWidth, 0.5 * moduleHeight, 0.5 * moduleThickness);
  G4NistManager* nist = G4NistManager::Instance();
  G4Material* airMaterial = nist->FindOrBuildMaterial("G4_AIR");
  scintModuleLV = new G4LogicalVolume(scintModuleS, airMaterial, "ScintModuleLV");
  scintModuleLV->SetVisAttributes(G4VisAttributes(G4Colour(0.9, 0.9, 0.9, 0.1))); // Light gray with some transparency for the module

  // Place the components inside the scintillator module
  G4double zPosition = -0.5 * moduleThickness; // Start from the back of the module (no aluminum wall to skip past)
  // fNumScintPanelsPerLayer: 0=neither panel, 1=vertical only, 2=both (default -- current/original behavior).
  // Z-bookkeeping (cursor increments, module thickness, and the mirrored loop in
  // ComputeSiliconZPositions()) is deliberately left unchanged regardless of this setting, so a
  // skipped panel just leaves its slot as air rather than shifting anything else -- this keeps
  // ScintSD.cc's panelID/layerID lookup tables (bug #5) exactly as they are; a hit simply never
  // occurs for a panel that was never placed.
  // Per-layer order is Tungsten, Vertical bars, Tungsten ("TungstenPlate_Mid"), Horizontal bars.
  for (G4int i = 0; i < fNumScintLayersPerModule; ++i) {
    new G4PVPlacement(nullptr, G4ThreeVector(tungstenCenterX, tungstenCenterY, zPosition + 0.5 * fTungstenPlateThickness), fTungstenPlateLV, "TungstenPlate", scintModuleLV, false, i, fCheckOverlaps);
    zPosition += fTungstenPlateThickness;
    if (fNumScintPanelsPerLayer >= 1) {
      new G4PVPlacement(nullptr, G4ThreeVector(fScintDetectorOffsetX, fScintDetectorOffsetY, zPosition + 0.5 * fScintThickness), fScintillatorVertPanelLV, "Scintillator_Vertical", scintModuleLV, false, i, fCheckOverlaps);
    }
    zPosition += fScintThickness;
    new G4PVPlacement(nullptr, G4ThreeVector(tungstenCenterX, tungstenCenterY, zPosition + 0.5 * fTungstenPlateThickness), fTungstenPlateLV, "TungstenPlate_Mid", scintModuleLV, false, i, fCheckOverlaps);
    zPosition += fTungstenPlateThickness;
    if (fNumScintPanelsPerLayer >= 2) {
      new G4PVPlacement(nullptr, G4ThreeVector(fScintDetectorOffsetX, fScintDetectorOffsetY, zPosition + 0.5 * fScintThickness), fScintillatorHorizPanelLV, "Scintillator_Horizontal", scintModuleLV, false, i, fCheckOverlaps);
    }
    zPosition += fScintThickness;
  }
}

void DetectorConstruction::ConstructIPTPixelBlockLV()
{
    // Construct the Interface Pixel Tracker (IPT) pixel block logical volume
    // Note: this is currently a placeholder and can be modified to include more complex structures if needed in the future.
    G4double blockWidth = fPinpointBlockWidth; // Width of the IPT pixel block
    G4double blockHeight = fPinpointBlockHeight; // Height of the IPT pixel block
    G4double blockThickness = fPinpointBlockLength; // Thickness of the IPT pixel block

    fIPTPixelBlockThickness = blockThickness; // Store the thickness of the IPT pixel block for later use

    G4Box* iptPixelBlockS = new G4Box("IPTPixelBlock", 0.5 * blockWidth, 0.5 * blockHeight, 0.5 * blockThickness);
    G4NistManager* nist = G4NistManager::Instance();
    G4Material* airMaterial = nist->FindOrBuildMaterial("G4_AIR");
    fIPTPixelBlockLV = new G4LogicalVolume(iptPixelBlockS, airMaterial, "IPTPixelBlockLV");
    fIPTPixelBlockLV->SetVisAttributes(G4VisAttributes(G4Colour(0.9, 0.9, 0.9, 0.1))); // Light gray with some transparency for the IPT pixel block

    // Place the pixel module inside the IPT pixel block
    G4double zPosition = -0.5 * blockThickness; // Start from the back of the block
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, zPosition + 0.5 * fPinpointBlockLength), fPixelSensorLV, "IPTPixelModule", fIPTPixelBlockLV, false, 0, fCheckOverlaps);
}


G4VPhysicalVolume* DetectorConstruction::Construct()
{
  // Keep intermediate pixel count synchronized with nFortuneLayers even after macro overrides
  nIntermidiatePixelLayers = std::max(0, nFortuneLayers - 1);
  DefineMaterial();
  //cleaning scintillator logical volume container
  scintLVs.clear();

  // MOSAIX silcion pixel detectors for ALICE ITS3
  // https://iopscience.iop.org/article/10.1088/1748-0221/20/02/C02015
  fNPixelsX = static_cast<G4int>(fPixelSensorWidth / fPixelWidth);
  fNPixelsY = static_cast<G4int>(fPixelSensorHeight / fPixelHeight);

  // Construct the detector modules (pixel and scintillator)
  ConstructPixelModuleLV();
  ConstructScintModuleLV();
  ConstructIPTPixelBlockLV();

  // Construct the world volume - bounds are deliberately larger than the detector to avoid overlaps. TODO: calculate the world size based on the detector size and add some margin.
  fWorldSizeX = 10 * m;
  fWorldSizeY = 10 * m;
  fWorldSizeZ = 20 * m;
  ConstructWorldLV();
  G4VPhysicalVolume* worldPV = new G4PVPlacement(nullptr, G4ThreeVector(), fWorldLV, "World", nullptr, false, 0, fCheckOverlaps);


  // Create a detector LV to hold all the modules
  G4double detectorLength = (nPinpointLayers * fPinpointBlockLength) + (nFortuneLayers * fFortuneModuleLength) + (nIntermidiatePixelLayers * fPinpointBlockLength);
  G4double detectorWidth = std::max(fPinpointBlockWidth, fFortuneModuleWidth);
  G4double detectorHeight = std::max(fPinpointBlockHeight, fFortuneModuleHeight);
  G4Box* detectorS = new G4Box("Detector", 0.5 * detectorWidth, 0.5 * detectorHeight, 0.5 * detectorLength);
  G4NistManager* nist = G4NistManager::Instance();
  G4Material* worldMaterial = nist->FindOrBuildMaterial("G4_AIR");
  G4LogicalVolume* detectorLV = new G4LogicalVolume(detectorS, worldMaterial, "DetectorLV");
  detectorLV->SetVisAttributes(false);

  // Place detector modules inside the detector LV
  G4double zPosition = -0.5 * detectorLength; // Start from the back of the detector
  for (G4int i = 0; i < nPinpointLayers; ++i) {
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, zPosition + 0.5 * fPinpointBlockLength),
                      fPixelModuleLV, "PinpointBlock", detectorLV, false, i, fCheckOverlaps);
    zPosition += fPinpointBlockLength;
  }
  for (G4int i = 0; i < nFortuneLayers; ++i) {
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, zPosition + 0.5 * fFortuneModuleLength),
                      scintModuleLV, "FortuneBlock", detectorLV, false, i, fCheckOverlaps);
    zPosition += fFortuneModuleLength;
    
    if (i < nIntermidiatePixelLayers) {
      new G4PVPlacement(nullptr, G4ThreeVector(0, 0, zPosition + 0.5 * fPinpointBlockLength),
                        fPixelModuleLV, "PinpointBlock", detectorLV, false, nPinpointLayers + i, fCheckOverlaps);
      zPosition += fPinpointBlockLength;
    }
  }

  // Place the detector in the world volume
  auto DetectorPV = new G4PVPlacement(0, G4ThreeVector(0, fDetectorYOffset, fVetoNuPosition + 0.5 * detectorLength), detectorLV, "Detector", fWorldLV, false, 0, fCheckOverlaps);

  // Interface Pixel Tracker, keep separate from the main detector to allow for different placement and alignment.
  // fFortuneToIPTClearance is the required air gap between the end of the last Fortune block and
  // the start of the first IPT layer.
  zPosition = fVetoNuPosition + detectorLength + fFortuneToIPTClearance + 0.5 * fIPTPixelBlockThickness;
  for (G4int i = 0; i < fNIPTLayers; ++i) {
    new G4PVPlacement(0, G4ThreeVector(0, fDetectorYOffset, zPosition),
                      fIPTPixelBlockLV, "IPTPixelLayer", fWorldLV, false, i, fCheckOverlaps);
    zPosition += fIPTPixelBlockThickness;
  }
  zPosition += fIPTPixelBlockThickness; // Add extra spacing after the last IPT layer

  // Report detector Z extent, with and without the trailing IPT layers.
  {
    const G4double detStartZ = fVetoNuPosition; // front face of the first Pinpoint block
    const G4double detEndZ   = fVetoNuPosition + detectorLength; // back face of the last Fortune block (no IPT)
    const G4double iptStartZ = fVetoNuPosition + detectorLength + fFortuneToIPTClearance; // front face of first IPT layer
    const G4double iptEndZ   = iptStartZ + fNIPTLayers * fIPTPixelBlockThickness; // back face of last IPT layer

    G4cout << "Detector Z extent (Pinpoint+Fortune stack, no IPT): "
           << "start = " << detStartZ/mm << " mm, end = " << detEndZ/mm << " mm, "
           << "length = " << detectorLength/mm << " mm" << G4endl;
    G4cout << "Detector Z extent (including IPT, IPT spans " << iptStartZ/mm << " to " << iptEndZ/mm << " mm): "
           << "start = " << detStartZ/mm << " mm, end = " << iptEndZ/mm << " mm, "
           << "length = " << (iptEndZ - detStartZ)/mm << " mm" << G4endl;
  }

  if (fEnableFaserSpectrometer) {
    // Bore field regions and concentric Sm2Co17 Halbach permanent magnet shells
    // Shift in Y so the bottom edge (-fInnerRadius from centre) aligns with the pixel detector
    // bottom at world Y = -0.5*fPixelSensorHeight + fDetectorYOffset.
    G4double fieldYOffset = -0.5 * fPixelSensorHeight + fInnerRadius + fDetectorYOffset;

    auto longFieldS  = new G4Tubs("FieldRegion0",  0., fInnerRadius, 0.5 * fLongMagnetLength,  0., 2*M_PI);
    auto shortFieldS = new G4Tubs("FieldRegion12", 0., fInnerRadius, 0.5 * fShortMagnetLength, 0., 2*M_PI);

    const char* disableShells = std::getenv("PINPOINT_DISABLE_MAGNET_SHELLS");
    const bool buildShells = (!disableShells || std::string(disableShells) != "1");
    G4Material* sm2co17 = G4Material::GetMaterial("Sm2Co17", false);
    if (buildShells && sm2co17) {
      const G4double shellInnerRadius = fInnerRadius + 10.0 * um;
      auto longMagnetS  = new G4Tubs("Magnet0",  shellInnerRadius, fOuterRadius, 0.5 * fLongMagnetLength,  0., 2*M_PI);
      auto shortMagnetS = new G4Tubs("Magnet12", shellInnerRadius, fOuterRadius, 0.5 * fShortMagnetLength, 0., 2*M_PI);

      auto magnet0LV = new G4LogicalVolume(longMagnetS, sm2co17, "Magnet0");
      new G4PVPlacement(nullptr, G4ThreeVector(0., fieldYOffset, fMagnet0Position), magnet0LV, "Magnet0", fWorldLV, false, 0, fCheckOverlaps);
      magnet0LV->SetVisAttributes(G4VisAttributes(G4Colour(0.5, 0.5, 0.5, 0.5)));

      auto magnet1LV = new G4LogicalVolume(shortMagnetS, sm2co17, "Magnet1");
      new G4PVPlacement(nullptr, G4ThreeVector(0., fieldYOffset, fMagnet1Position), magnet1LV, "Magnet1", fWorldLV, false, 1, fCheckOverlaps);
      magnet1LV->SetVisAttributes(G4VisAttributes(G4Colour(0.5, 0.5, 0.5, 0.5)));

      auto magnet2LV = new G4LogicalVolume(shortMagnetS, sm2co17, "Magnet2");
      new G4PVPlacement(nullptr, G4ThreeVector(0., fieldYOffset, fMagnet2Position), magnet2LV, "Magnet2", fWorldLV, false, 2, fCheckOverlaps);
      magnet2LV->SetVisAttributes(G4VisAttributes(G4Colour(0.5, 0.5, 0.5, 0.5)));
    }

    auto fieldRegion0LV = new G4LogicalVolume(longFieldS, worldMaterial, "FieldRegion0");
    new G4PVPlacement(nullptr, G4ThreeVector(0., fieldYOffset, fMagnet0Position), fieldRegion0LV, "FieldRegion0", fWorldLV, false, 0, fCheckOverlaps);
    fieldRegion0LV->SetVisAttributes(G4VisAttributes::GetInvisible());

    auto fieldRegion1LV = new G4LogicalVolume(shortFieldS, worldMaterial, "FieldRegion1");
    new G4PVPlacement(nullptr, G4ThreeVector(0., fieldYOffset, fMagnet1Position), fieldRegion1LV, "FieldRegion1", fWorldLV, false, 1, fCheckOverlaps);
    fieldRegion1LV->SetVisAttributes(G4VisAttributes::GetInvisible());

    auto fieldRegion2LV = new G4LogicalVolume(shortFieldS, worldMaterial, "FieldRegion2");
    new G4PVPlacement(nullptr, G4ThreeVector(0., fieldYOffset, fMagnet2Position), fieldRegion2LV, "FieldRegion2", fWorldLV, false, 2, fCheckOverlaps);
    fieldRegion2LV->SetVisAttributes(G4VisAttributes::GetInvisible());


    // Set step limits in magnetic field regions for accurate tracking
    auto fieldRegionUserLimits = new G4UserLimits();
    fieldRegionUserLimits->SetMaxAllowedStep(1 * mm);
    // fieldRegionUserLimits->SetUserMinEkine(10.0 * MeV);
    fieldRegion0LV->SetUserLimits(fieldRegionUserLimits);
    fieldRegion1LV->SetUserLimits(fieldRegionUserLimits);
    fieldRegion2LV->SetUserLimits(fieldRegionUserLimits);

    // FASER spectrometer tracking layers (use single layer per station)
    // Y offset: bottom-align tracker with the pixel detector

    G4NistManager* nist = G4NistManager::Instance();
    G4Material* siliconMaterial = nist->FindOrBuildMaterial("G4_Si");

    G4double trackerYOffset = -0.5 * fPixelSensorHeight + 0.5 * fTrackerSize + fDetectorYOffset;
    auto trackerS = new G4Box("Tracker", 0.5 * fTrackerSize, 0.5 * fTrackerSize, 0.5 * fPixelSensorThickness);
  
    // Tracker 1
    auto tracker1LV = new G4LogicalVolume(trackerS, siliconMaterial, "Tracker1");
    new G4PVPlacement(nullptr, G4ThreeVector(0., trackerYOffset, fTracker1Position), tracker1LV, "Tracker1", fWorldLV, false, 0, fCheckOverlaps);
    tracker1LV->SetVisAttributes(G4VisAttributes(G4Colour(0.0, 1.0, 0.0, 0.7))); // Green, semi-transparent
  
    // Tracker 2
    auto tracker2LV = new G4LogicalVolume(trackerS, siliconMaterial, "Tracker2");
    new G4PVPlacement(nullptr, G4ThreeVector(0., trackerYOffset, fTracker2Position), tracker2LV, "Tracker2", fWorldLV, false, 1, fCheckOverlaps);
    tracker2LV->SetVisAttributes(G4VisAttributes(G4Colour(0.0, 1.0, 0.0, 0.7))); // Green, semi-transparent
  
    // Tracker 3
    auto tracker3LV = new G4LogicalVolume(trackerS, siliconMaterial, "Tracker3");
    new G4PVPlacement(nullptr, G4ThreeVector(0., trackerYOffset, fTracker3Position), tracker3LV, "Tracker3", fWorldLV, false, 2, fCheckOverlaps);
    tracker3LV->SetVisAttributes(G4VisAttributes(G4Colour(0.0, 1.0, 0.0, 0.7))); // Green, semi-transparent
  }

  fWorldPV = worldPV;

  const char* skipGdml = std::getenv("PINPOINT_SKIP_GDML");
  if (!skipGdml || std::string(skipGdml) != "1") {
    if (std::ifstream(fWriteFile).good()) {
      std::remove(fWriteFile.c_str());
    }
    fParser.Write(fWriteFile, worldPV);
  }

  return worldPV;
}

void DetectorConstruction::ConstructSDandField()
{
  // Compute lookup tables (silicon/tungsten/scint Z positions, pixel and scint bar centres) first,
  // before constructing any sensitive detector below: SD constructors (e.g. PixelHitAccumulator)
  // read geometry accessors like GetNLayers()/GetSiliconZPositions() that depend on these being
  // filled already, and previously running them afterward left those accessors returning stale
  // (empty/zero) values for anything read at SD-construction time.
  ComputeSiliconZPositions();
  ComputePixelCentersXY();
  ComputeScintCentersXY();

  // Create Scintillator SD
  auto scintSD = new ScintillatorSD("ScintillatorDetector", "ScintHitsCollection", "ScintPixelHitsCollection");
  scintSD->SetLayerIndexing(GetScintPanelIDForPinpointBlock(), GetScintLayerIDForPinpointBlock(),
                            GetScintPanelIDBaseForFortuneBlock(), GetScintLayerIDForFortuneBlock(),
                            fNumScintLayersPerModule);
  G4SDManager::GetSDMpointer()->AddNewDetector(scintSD);

  // Assign SD to all scintillator LVs
  if (scintLVs.empty()) {
    G4cout << "No scintillator layers to assign SD." << G4endl;
  } else {
    for (auto lv : scintLVs) {
      if (lv) lv->SetSensitiveDetector(scintSD);
    }
  }

  // Pixel SD
  if(fPixelLayerLV) {
    G4cout << "Adding pixel SD" << G4endl;
    auto pixelSD = new PixelSD("PixelDetector", "PixelHitsCollection");
    G4SDManager::GetSDMpointer()->AddNewDetector(pixelSD);
    fPixelLayerLV->SetSensitiveDetector(pixelSD);
  }

  if (fEnableFaserSpectrometer) {
    // FASER Tracking spectrometer SD
    G4cout << "Adding tracker SD" << G4endl;
    auto faserSD = new FaserSD("FaserSpectrometer", "FaserHitsCollection");
    G4SDManager::GetSDMpointer()->AddNewDetector(faserSD);
    
    G4LogicalVolume* tracker1LV = G4LogicalVolumeStore::GetInstance()->GetVolume("Tracker1");
    G4LogicalVolume* tracker2LV = G4LogicalVolumeStore::GetInstance()->GetVolume("Tracker2");
    G4LogicalVolume* tracker3LV = G4LogicalVolumeStore::GetInstance()->GetVolume("Tracker3");
    
    if(tracker1LV) tracker1LV->SetSensitiveDetector(faserSD);
    if(tracker2LV) tracker2LV->SetSensitiveDetector(faserSD);
    if(tracker3LV) tracker3LV->SetSensitiveDetector(faserSD);

    // Setup magnetic field manager
    fFieldMgr = new G4FieldManager();
    fFieldMgr->SetDetectorField(fMagneticField);
    fFieldMgr->CreateChordFinder(fMagneticField);

    // Get the air-filled field region logical volumes and assign field manager
    G4LogicalVolume* fieldRegion0LV = G4LogicalVolumeStore::GetInstance()->GetVolume("FieldRegion0");
    G4LogicalVolume* fieldRegion1LV = G4LogicalVolumeStore::GetInstance()->GetVolume("FieldRegion1");
    G4LogicalVolume* fieldRegion2LV = G4LogicalVolumeStore::GetInstance()->GetVolume("FieldRegion2");

    G4bool forceToAllDaughters = true;
    if(fieldRegion0LV) {
        fieldRegion0LV->SetFieldManager(fFieldMgr, forceToAllDaughters);
        G4cout << "Assigned magnetic field to FieldRegion0" << G4endl;
    }
    if(fieldRegion1LV) {
        fieldRegion1LV->SetFieldManager(fFieldMgr, forceToAllDaughters);
        G4cout << "Assigned magnetic field to FieldRegion1" << G4endl;
    }
    if(fieldRegion2LV) {
        fieldRegion2LV->SetFieldManager(fFieldMgr, forceToAllDaughters);
        G4cout << "Assigned magnetic field to FieldRegion2" << G4endl;
    }

    // Also apply field to the magnet shells (r = fInnerRadius..fOuterRadius)
    // G4LogicalVolume* magnet0LV = G4LogicalVolumeStore::GetInstance()->GetVolume("Magnet0");
    // G4LogicalVolume* magnet1LV = G4LogicalVolumeStore::GetInstance()->GetVolume("Magnet1");
    // G4LogicalVolume* magnet2LV = G4LogicalVolumeStore::GetInstance()->GetVolume("Magnet2");
    // if(magnet0LV) { magnet0LV->SetFieldManager(fFieldMgr, forceToAllDaughters); G4cout << "Assigned magnetic field to Magnet0" << G4endl; }
    // if(magnet1LV) { magnet1LV->SetFieldManager(fFieldMgr, forceToAllDaughters); G4cout << "Assigned magnetic field to Magnet1" << G4endl; }
    // if(magnet2LV) { magnet2LV->SetFieldManager(fFieldMgr, forceToAllDaughters); G4cout << "Assigned magnetic field to Magnet2" << G4endl; }

    G4cout << "Configured magnetic field using custom MagneticField class:" << G4endl;
    G4cout << "  Field strength: " << fMagneticField->GetField()/tesla << " T (X-direction)" << G4endl;
    G4cout << "  Applied to full magnet cross-section (r < " << fOuterRadius/mm << " mm)" << G4endl;
  }
}



void DetectorConstruction::ComputeSiliconZPositions()
{
  fSiliconZPositions.clear();
  fTungstenZPositions.clear();
  fTungstenThicknesses.clear();
  fScintZPositions.clear();
  fLayerIsPixel.clear();
  fScintPanelIDForPinpointBlock.clear();
  fScintLayerIDForPinpointBlock.clear();
  fScintPanelIDBaseForFortuneBlock.clear();
  fScintLayerIDForFortuneBlock.clear();

  if (!fWorldPV || !fWorldLV) {
    G4Exception("DetectorConstruction::ComputeSiliconZPositions", "Geom001", FatalException,
                "World physical/logical volume is null when computing Z positions.");
    return;
  }

  // Derive ALL exported Z positions directly from the placed G4PVPlacement translation vectors
  // inside fWorldLV -> Detector -> {PinpointBlock, FortuneBlock} and fWorldLV -> IPTPixelLayer.
  // This guarantees zero drift between Geant4 physical tracking volumes, GFaserGenerator tungsten
  // vertex sampling, ScintSD/PixelSD lookup indices, and the exported ROOT geometry tree.
  G4VPhysicalVolume* detectorPV = nullptr;
  std::vector<std::pair<G4int, G4VPhysicalVolume*>> iptPVs;

  const std::size_t nWorldDaughters = fWorldLV->GetNoDaughters();
  for (std::size_t i = 0; i < nWorldDaughters; ++i) {
    G4VPhysicalVolume* pv = fWorldLV->GetDaughter(i);
    if (pv->GetName() == "Detector") {
      detectorPV = pv;
    } else if (pv->GetName() == "IPTPixelLayer") {
      iptPVs.emplace_back(pv->GetCopyNo(), pv);
    }
  }

  if (!detectorPV) {
    G4Exception("DetectorConstruction::ComputeSiliconZPositions", "Geom002", FatalException,
                "Detector physical volume not found inside WorldLV.");
    return;
  }
  std::sort(iptPVs.begin(), iptPVs.end(),
            [](const auto& a, const auto& b) { return a.first < b.first; });

  const G4double detWorldZ = detectorPV->GetTranslation().z();
  G4LogicalVolume* detLV = detectorPV->GetLogicalVolume();
  G4int scintModuleIndex = 0;

  const std::size_t nBlocks = detLV->GetNoDaughters();
  for (std::size_t b = 0; b < nBlocks; ++b) {
    G4VPhysicalVolume* blockPV = detLV->GetDaughter(b);
    const G4double blockCenterWorldZ = detWorldZ + blockPV->GetTranslation().z();
    G4LogicalVolume* blockLV = blockPV->GetLogicalVolume();
    const std::size_t nSub = blockLV->GetNoDaughters();

    if (blockPV->GetName() == "PinpointBlock") {
      const G4int expectedCopy = static_cast<G4int>(fScintPanelIDForPinpointBlock.size());
      if (blockPV->GetCopyNo() != expectedCopy) {
        G4ExceptionDescription msg;
        msg << "PinpointBlock copyNo " << blockPV->GetCopyNo() << " != expected " << expectedCopy;
        G4Exception("DetectorConstruction::ComputeSiliconZPositions", "Geom003", FatalException, msg);
      }
      fScintPanelIDForPinpointBlock.push_back(static_cast<G4int>(fScintZPositions.size()));
      fScintLayerIDForPinpointBlock.push_back(scintModuleIndex++);

      bool foundSilicon = false;
      bool foundScint = false;
      G4int foundTungsten = 0;
      for (std::size_t c = 0; c < nSub; ++c) {
        G4VPhysicalVolume* subPV = blockLV->GetDaughter(c);
        G4LogicalVolume* subLV = subPV->GetLogicalVolume();
        const G4double subWorldZ = blockCenterWorldZ + subPV->GetTranslation().z();
        if (subLV == fPixelSensorLV) {
          fSiliconZPositions.push_back(subWorldZ);
          foundSilicon = true;
        } else if (subLV == fTungstenPlateLV) {
          const auto* box = dynamic_cast<const G4Box*>(subLV->GetSolid());
          const G4double thick = box ? (2.0 * box->GetZHalfLength()) : fTungstenPlateThickness;
          fTungstenZPositions.push_back(subWorldZ);
          fTungstenThicknesses.push_back(thick);
          ++foundTungsten;
        } else if (subLV == fScintillatorVertPanelLV || subLV == fScintillatorHorizPanelLV) {
          fScintZPositions.push_back(subWorldZ);
          foundScint = true;
        }
      }
      if (!foundSilicon || !foundScint || foundTungsten != 2) {
        G4Exception("DetectorConstruction::ComputeSiliconZPositions", "Geom004", FatalException,
                    "PinpointBlock missing expected PixelSensor, Scintillator, or 2 TungstenPlates.");
      }
      fLayerIsPixel.push_back(true);
    } else if (blockPV->GetName() == "FortuneBlock") {
      const G4int expectedCopy = static_cast<G4int>(fScintPanelIDBaseForFortuneBlock.size());
      if (blockPV->GetCopyNo() != expectedCopy) {
        G4ExceptionDescription msg;
        msg << "FortuneBlock copyNo " << blockPV->GetCopyNo() << " != expected " << expectedCopy;
        G4Exception("DetectorConstruction::ComputeSiliconZPositions", "Geom005", FatalException, msg);
      }
      fScintPanelIDBaseForFortuneBlock.push_back(static_cast<G4int>(fScintZPositions.size()));
      fScintLayerIDForFortuneBlock.push_back(scintModuleIndex++);

      // Map placed subvolumes per group copy j = 0 .. fNumScintLayersPerModule - 1
      for (G4int j = 0; j < fNumScintLayersPerModule; ++j) {
        G4VPhysicalVolume* wBackPV = nullptr;
        G4VPhysicalVolume* vScintPV = nullptr;
        G4VPhysicalVolume* wMidPV = nullptr;
        G4VPhysicalVolume* hScintPV = nullptr;
        for (std::size_t c = 0; c < nSub; ++c) {
          G4VPhysicalVolume* subPV = blockLV->GetDaughter(c);
          if (subPV->GetCopyNo() != j) continue;
          const G4String& nm = subPV->GetName();
          if (nm == "TungstenPlate") wBackPV = subPV;
          else if (nm == "Scintillator_Vertical") vScintPV = subPV;
          else if (nm == "TungstenPlate_Mid") wMidPV = subPV;
          else if (nm == "Scintillator_Horizontal") hScintPV = subPV;
        }
        if (!wBackPV || !wMidPV) {
          G4Exception("DetectorConstruction::ComputeSiliconZPositions", "Geom006", FatalException,
                      "FortuneBlock missing placed TungstenPlate or TungstenPlate_Mid.");
        }
        const G4double zW1 = blockCenterWorldZ + wBackPV->GetTranslation().z();
        const G4double zW2 = blockCenterWorldZ + wMidPV->GetTranslation().z();
        const auto* wBox = dynamic_cast<const G4Box*>(fTungstenPlateLV->GetSolid());
        const G4double wThick = wBox ? (2.0 * wBox->GetZHalfLength()) : fTungstenPlateThickness;

        fTungstenZPositions.push_back(zW1);
        fTungstenThicknesses.push_back(wThick);

        // If fNumScintPanelsPerLayer < 1, preserve unplaced slot Z for ScintSD panelID stride
        const G4double zV = vScintPV
            ? (blockCenterWorldZ + vScintPV->GetTranslation().z())
            : (zW1 + 0.5 * wThick + 0.5 * fScintThickness);
        fScintZPositions.push_back(zV);

        fTungstenZPositions.push_back(zW2);
        fTungstenThicknesses.push_back(wThick);

        const G4double zH = hScintPV
            ? (blockCenterWorldZ + hScintPV->GetTranslation().z())
            : (zW2 + 0.5 * wThick + 0.5 * fScintThickness);
        fScintZPositions.push_back(zH);
      }
      fLayerIsPixel.push_back(false);
    }
  }

  // Trailing IPT pixel layers placed directly in fWorldLV
  for (std::size_t idx = 0; idx < iptPVs.size(); ++idx) {
    G4VPhysicalVolume* iptPV = iptPVs[idx].second;
    const G4double iptCenterWorldZ = iptPV->GetTranslation().z();
    G4LogicalVolume* iptLV = iptPV->GetLogicalVolume();
    bool foundIptSi = false;
    for (std::size_t c = 0; c < iptLV->GetNoDaughters(); ++c) {
      G4VPhysicalVolume* subPV = iptLV->GetDaughter(c);
      if (subPV->GetLogicalVolume() == fPixelSensorLV) {
        fSiliconZPositions.push_back(iptCenterWorldZ + subPV->GetTranslation().z());
        foundIptSi = true;
        break;
      }
    }
    if (!foundIptSi) {
      G4Exception("DetectorConstruction::ComputeSiliconZPositions", "Geom007", FatalException,
                  "IPTPixelLayer missing placed PixelSensorLV.");
    }
    fLayerIsPixel.push_back(true);
  }

  G4cout << "Computed Z positions from physical G4PVPlacements: "
         << fSiliconZPositions.size()  << " silicon planes, "
         << fTungstenZPositions.size() << " tungsten plates, "
         << fScintZPositions.size()    << " scintillator panels" << G4endl;
}

void DetectorConstruction::VerifyGeometryWithNavigator() const
{
  G4Navigator nav;
  nav.SetWorldVolume(fWorldPV);

  // 1. Verify all Silicon pixel planes lie inside fPixelSensorLV (G4_Si)
  const G4double siX = fPixelDetectorOffsetX;
  const G4double siY = fPixelDetectorOffsetY + fDetectorYOffset;
  for (std::size_t i = 0; i < fSiliconZPositions.size(); ++i) {
    const G4ThreeVector pt(siX, siY, fSiliconZPositions[i]);
    G4VPhysicalVolume* pv = nav.LocateGlobalPointAndSetup(pt);
    if (!pv || pv->GetLogicalVolume() != fPixelSensorLV ||
        pv->GetLogicalVolume()->GetMaterial()->GetName() != "G4_Si") {
      G4ExceptionDescription msg;
      msg << "Silicon Z self-test failed at plane " << i << " (z=" << fSiliconZPositions[i] / mm
          << " mm): located volume=" << (pv ? pv->GetName() : "NULL")
          << ", material=" << (pv ? pv->GetLogicalVolume()->GetMaterial()->GetName() : "NULL");
      G4Exception("DetectorConstruction::VerifyGeometryWithNavigator", "GeomCheckSi", FatalException, msg);
    }
  }

  // 2. Verify all 108 Tungsten plates (centre and +/- 0.48*thickness faces) lie inside fTungstenPlateLV
  const G4double wX = fScintDetectorOffsetX + fTungstenCornerShiftX;
  const G4double wY = fScintDetectorOffsetY + fTungstenCornerShiftY + fDetectorYOffset;
  for (std::size_t i = 0; i < fTungstenZPositions.size(); ++i) {
    const G4double halfSpan = 0.48 * fTungstenThicknesses[i];
    for (G4double dz : {-halfSpan, 0.0, +halfSpan}) {
      const G4ThreeVector pt(wX, wY, fTungstenZPositions[i] + dz);
      G4VPhysicalVolume* pv = nav.LocateGlobalPointAndSetup(pt);
      if (!pv || pv->GetLogicalVolume() != fTungstenPlateLV) {
        G4ExceptionDescription msg;
        msg << "Tungsten Z self-test failed at plate " << i << " (z=" << (fTungstenZPositions[i] + dz) / mm
            << " mm): located volume=" << (pv ? pv->GetName() : "NULL")
            << ", material=" << (pv ? pv->GetLogicalVolume()->GetMaterial()->GetName() : "NULL");
        G4Exception("DetectorConstruction::VerifyGeometryWithNavigator", "GeomCheckW", FatalException, msg);
      }
    }
  }

  // 3. Verify all placed Scintillator panels lie inside active vinyltoluene bars
  if (fNumScintPanelsPerLayer == 2) {
    const G4double pitchX = fScintDetectorWidth / NumScintBarsAcross(fScintDetectorWidth);
    const G4double pitchY = fScintDetectorHeight / NumScintBarsAcross(fScintDetectorHeight);
    // Probe at +0.5*pitch from panel centre so point hits the exact centre of bar #20 (not inter-bar gap)
    const G4double scX = fScintDetectorOffsetX + 0.5 * pitchX;
    const G4double scY = fScintDetectorOffsetY + fDetectorYOffset + 0.5 * pitchY;
    for (std::size_t i = 0; i < fScintZPositions.size(); ++i) {
      const G4ThreeVector pt(scX, scY, fScintZPositions[i]);
      G4VPhysicalVolume* pv = nav.LocateGlobalPointAndSetup(pt);
      if (!pv || (pv->GetLogicalVolume() != fScintillatorVertLV &&
                  pv->GetLogicalVolume() != fScintillatorHorizLV)) {
        G4ExceptionDescription msg;
        msg << "Scintillator Z self-test failed at panel " << i << " (z=" << fScintZPositions[i] / mm
            << " mm): located volume=" << (pv ? pv->GetName() : "NULL")
            << ", material=" << (pv ? pv->GetLogicalVolume()->GetMaterial()->GetName() : "NULL");
        G4Exception("DetectorConstruction::VerifyGeometryWithNavigator", "GeomCheckScint", FatalException, msg);
      }
    }
  }

  // 4. Verify Sm2Co17 Halbach permanent magnet shells when spectrometer is enabled
  const char* disableShells = std::getenv("PINPOINT_DISABLE_MAGNET_SHELLS");
  const bool shellsEnabled = fEnableFaserSpectrometer && (!disableShells || std::string(disableShells) != "1");
  if (shellsEnabled) {
    const G4double fieldYOffset = -0.5 * fPixelSensorHeight + fInnerRadius + fDetectorYOffset;
    const G4double rMid = 0.5 * (fInnerRadius + fOuterRadius);
    for (G4double zMag : {fMagnet0Position, fMagnet1Position, fMagnet2Position}) {
      const G4ThreeVector pt(rMid, fieldYOffset, zMag);
      G4VPhysicalVolume* pv = nav.LocateGlobalPointAndSetup(pt);
      if (!pv || pv->GetLogicalVolume()->GetMaterial()->GetName() != "Sm2Co17") {
        G4ExceptionDescription msg;
        msg << "Magnet shell self-test failed at z=" << zMag / mm << " mm: material="
            << (pv ? pv->GetLogicalVolume()->GetMaterial()->GetName() : "NULL");
        G4Exception("DetectorConstruction::VerifyGeometryWithNavigator", "GeomCheckMagnet", FatalException, msg);
      }
    }
  }

  G4cout << "G4Navigator geometry & material startup self-test PASSED: "
         << fSiliconZPositions.size() << " G4_Si planes, "
         << fTungstenZPositions.size() << " G4_W plates (3-point check), "
         << fScintZPositions.size() << " vinyltoluene panels." << G4endl;
}


void DetectorConstruction::ComputePixelCentersXY()
{
  // X centres: symmetric about beam axis (world X = 0)
  fPixelCenterX.clear();
  fPixelCenterX.reserve(fNPixelsX);
  const G4double xMin = -0.5 * fPixelSensorWidth + fPixelDetectorOffsetX;
  for (G4int col = 0; col < fNPixelsX; ++col)
    fPixelCenterX.push_back(xMin + (col + 0.5) * fPixelWidth);

  // Y centres: pixel detector is centred on the beam axis, shifted by fDetectorYOffset to match
  // the real FASER world coordinate system
  fPixelCenterY.clear();
  fPixelCenterY.reserve(fNPixelsY);
  const G4double yMin = -0.5 * fPixelSensorHeight + fPixelDetectorOffsetY + fDetectorYOffset;
  for (G4int row = 0; row < fNPixelsY; ++row)
    fPixelCenterY.push_back(yMin + (row + 0.5) * fPixelHeight);

  G4cout << "Computed pixel centers: "
         << fPixelCenterX.size() << " x " << fPixelCenterY.size() << " centered at ("
         << fPixelCenterX[0] << ", " << fPixelCenterY[0] << ")" << G4endl;
}


void DetectorConstruction::ComputeScintCentersXY()
{
  // Panels are segmented into NumScintBarsAcross(extent) bars on each axis, at fScintBarPitch (see
  // ConstructScintillatorPanelLVs()) -- must use the same counts as the construction. fScintDetectorWidth/Height now drive the real built
  // geometry (panel X/Y extent), so the pitch on each axis is derived from the matching extent.

  // Vertical bars are segmented in X (bar runs full panel height, over the panel's width)
  const G4int nBarsVert = NumScintBarsAcross(fScintDetectorWidth);
  const G4double pitchVert = fScintDetectorWidth / nBarsVert;
  fScintBarCenterX.clear();
  fScintBarCenterX.reserve(nBarsVert);
  const G4double xMin = -0.5 * fScintDetectorWidth + fScintDetectorOffsetX;
  for (G4int i = 0; i < nBarsVert; ++i)
    fScintBarCenterX.push_back(xMin + (i + 0.5) * pitchVert);

  // Horizontal bars are segmented in Y (bar runs full panel width, over the panel's height)
  const G4int nBarsHoriz = NumScintBarsAcross(fScintDetectorHeight);
  const G4double pitchHoriz = fScintDetectorHeight / nBarsHoriz;
  fScintBarCenterY.clear();
  fScintBarCenterY.reserve(nBarsHoriz);
  const G4double yMin = -0.5 * fScintDetectorHeight + fScintDetectorOffsetY + fDetectorYOffset;
  for (G4int j = 0; j < nBarsHoriz; ++j)
    fScintBarCenterY.push_back(yMin + (j + 0.5) * pitchHoriz);

  G4cout << "Computed scint bar centers: "
         << fScintBarCenterX.size() << " x-bars, "
         << fScintBarCenterY.size() << " y-bars" << G4endl;
}


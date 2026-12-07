//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
//
/// \file hunt/include/DetectorConstruction.hh
/// \brief Definition of the hunt::DetectorConstruction class

#ifndef HuntDetectorConstruction_h
#define HuntDetectorConstruction_h 1

#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"
#include "G4SystemOfUnits.hh"
#include "G4NistManager.hh"

class G4VPhysicalVolume;
class G4LogicalVolume;

/// Detector construction class to define materials and geometry.

namespace hunt {

class DetectorConstruction : public G4VUserDetectorConstruction {
  public:
    DetectorConstruction() = default;
    ~DetectorConstruction() override = default;

    G4VPhysicalVolume *Construct() override;

    G4LogicalVolume *GetScoringVolume() const { return fScoringVolume; }

  protected:
    G4NistManager *nist = G4NistManager::Instance();
    G4double world_sizeXY = 1000 * m, world_sizeZ = 1000 * m;
    G4double OM_radius = 23.5 * 2.54 * cm;
    G4Material* ConstructMaterialWater();
    void ConstructSea(G4LogicalVolume *world_LV);
    void ConstructSeabed(G4LogicalVolume *world_LV);
    void ConstructOM(G4LogicalVolume *sea_LV);

    G4LogicalVolume *fScoringVolume = nullptr;
};

}

#endif

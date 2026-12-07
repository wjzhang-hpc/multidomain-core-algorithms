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
/// \file hunt/src/DetectorConstruction.cc
/// \brief Implementation of the hunt::DetectorConstruction class

#include "G4RunManager.hh"
#include "G4Box.hh"
#include "G4Cons.hh"
#include "G4Orb.hh"
#include "G4Sphere.hh"
#include "G4Trd.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4Version.hh"
#include "G4TransportationManager.hh"

#include "vector"

#include "DetectorConstruction.hh"
namespace hunt {

G4VPhysicalVolume *DetectorConstruction::Construct()
{
    G4Box *solidWorld = new G4Box("World",                                  // its name
                                  world_sizeXY, world_sizeXY, world_sizeZ); // its size

    G4LogicalVolume *logicWorld =
        new G4LogicalVolume(solidWorld,                          // its solid
                            nist->FindOrBuildMaterial("G4_AIR"), // its material
                            "World");                            // its name

    G4VPhysicalVolume *physWorld = new G4PVPlacement(0,               //  no rotation
                                                     G4ThreeVector(), //  at (0,0,0)
                                                     logicWorld,      //  its logical volume
                                                     "World",         //  its name
                                                     0,               //  its mother volume
                                                     false,           //  no boolean operation
                                                     0,               //  copy number
                                                     true);           //  overlaps checking

    ConstructSea(logicWorld);

    return physWorld;
}

void DetectorConstruction::ConstructSea(G4LogicalVolume *world_LV)
{
    G4Box *solid = new G4Box("Sea",                                                      // its name
                             0.9 * world_sizeXY, 0.9 * world_sizeXY, 0.9 * world_sizeZ); // its size

    G4LogicalVolume *logic = new G4LogicalVolume(solid,                    // its solid
                                                 ConstructMaterialWater(), // its material
                                                 "Sea");                   // its name

    new G4PVPlacement(0,                      // no rotation
                      G4ThreeVector(0, 0, 0), // at (0,0,0)
                      logic,                  // its logical volume
                      "Sea",                  // its name
                      world_LV,               // its mother volume
                      false,                  // no boolean operation
                      0,                      // copy number
                      true);                  // overlaps checking

    ConstructOM(logic);

    fScoringVolume = logic;
}

void DetectorConstruction::ConstructOM(G4LogicalVolume *sea_LV)
{
    G4Sphere *solid = new G4Sphere("OM", 0, OM_radius, 0, CLHEP::twopi, 0, CLHEP::pi);
    G4LogicalVolume *logic =
        new G4LogicalVolume(solid,                                       // its solid
                            nist->FindOrBuildMaterial("G4_Pyrex_Glass"), // its material
                            "OM");                                       // its name

    G4double xhalf = ((G4Box *) sea_LV->GetSolid())->GetXHalfLength();
    G4double yhalf = ((G4Box *) sea_LV->GetSolid())->GetYHalfLength();
    G4double zhalf = ((G4Box *) sea_LV->GetSolid())->GetZHalfLength();

    G4double xhlen = std::min(xhalf, 500 * m);
    G4double yhlen = std::min(yhalf, 500 * m);
    G4double zhlen = std::min(zhalf, 500 * m);

    G4int OM_copyno = 0;
    for (G4double x = -xhlen; x < xhlen; x += 50 * m) {
        for (G4double y = -yhlen; y < yhlen; y += 50 * m) {
            for (G4double z = -zhlen; z < zhlen; z += 50 * m) {
                new G4PVPlacement(0,                      // no rotation
                                  G4ThreeVector(x, y, z), // at (x, y, z)
                                  logic,                  // its logical volume
                                  "OM",                   // its name
                                  sea_LV,                 // its mother volume
                                  false,                  // no boolean operation
                                  ++OM_copyno,            // copy number
                                  false);                 // overlaps checking
            }
        }
    }
}
G4Material *DetectorConstruction::ConstructMaterialWater()
{
    G4Material *water = nist->FindOrBuildMaterial("G4_WATER");

    std::vector<G4double> photonEnergy = {
        2.034 * eV, 2.068 * eV, 2.103 * eV, 2.139 * eV, 2.177 * eV, 2.216 * eV, 2.256 * eV,
        2.298 * eV, 2.341 * eV, 2.386 * eV, 2.433 * eV, 2.481 * eV, 2.532 * eV, 2.585 * eV,
        2.640 * eV, 2.697 * eV, 2.757 * eV, 2.820 * eV, 2.885 * eV, 2.954 * eV, 3.026 * eV,
        3.102 * eV, 3.181 * eV, 3.265 * eV, 3.353 * eV, 3.446 * eV, 3.545 * eV, 3.649 * eV,
        3.760 * eV, 3.877 * eV, 4.002 * eV, 4.136 * eV};

    std::vector<G4double> refractiveIndex1 = {
        1.3435, 1.344, 1.3445, 1.345,  1.3455, 1.346,  1.3465, 1.347,  1.3475, 1.348,  1.3485,
        1.3492, 1.35,  1.3505, 1.351,  1.3518, 1.3522, 1.3530, 1.3535, 1.354,  1.3545, 1.355,
        1.3555, 1.356, 1.3568, 1.3572, 1.358,  1.3585, 1.359,  1.3595, 1.36,   1.3608};

    // // G4 Water from OpNovice
    // std::vector<G4double> absorption = {
    //          3.448*m,  4.082*m,  6.329*m,  9.174*m,  12.346*m, 13.889*m,
    //          15.152*m, 17.241*m, 18.868*m, 20.000*m, 26.316*m, 35.714*m,
    //          45.455*m, 47.619*m, 52.632*m, 52.632*m, 55.556*m, 52.632*m,
    //          52.632*m, 47.619*m, 45.455*m, 41.667*m, 37.037*m, 33.333*m,
    //          30.000*m, 28.500*m, 27.000*m, 24.500*m, 22.000*m, 19.500*m,
    //          17.500*m, 14.500*m
    // };

    // Baikal water at 600m depth
    std::vector<G4double> absorption = {5.568760180998863 * m,  6.341221564021758 * m,
                                        7.1912406601241585 * m, 8.865446146540203 * m,
                                        10.632663048868281 * m, 12.446385659152355 * m,
                                        14.289570606415433 * m, 16.039811222236363 * m,
                                        17.83172423367207 * m,  19.706982036337337 * m,
                                        21.32738618032607 * m,  22.976237931332992 * m,
                                        24.643404751669436 * m, 23.829405795775763 * m,
                                        21.124393142601978 * m, 18.133544806618097 * m,
                                        15.966099303787786 * m, 13.87676904330977 * m,
                                        12.874243764365353 * m, 11.786084409944376 * m,
                                        9.6783168817062 * m,    7.481592642898349 * m,
                                        6.790287610476029 * m,  6.055229094989006 * m,
                                        4.849072520779336 * m,  4.194913899516264 * m,
                                        3.593034948716106 * m,  2.9607580711078567 * m,
                                        2.2859240959682854 * m, 1.5746126086590055 * m,
                                        0.8146644384567838 * m, 0.0 * m};

    //ScatterLength of Water_4Degree
    std::vector<G4double> scat_eng = {
        2.034 * eV, 2.068 * eV, 2.103 * eV, 2.139 * eV, 2.177 * eV, 2.216 * eV, 2.256 * eV,
        2.298 * eV, 2.341 * eV, 2.386 * eV, 2.433 * eV, 2.481 * eV, 2.532 * eV, 2.585 * eV,
        2.640 * eV, 2.697 * eV, 2.757 * eV, 2.820 * eV, 2.885 * eV, 2.954 * eV, 3.026 * eV,
        3.102 * eV, 3.181 * eV, 3.265 * eV, 3.353 * eV, 3.446 * eV, 3.545 * eV, 3.649 * eV,
        3.760 * eV, 3.877 * eV, 4.002 * eV, 4.136 * eV};

    std::vector<G4double> scat_len = {
        92.98458629011193 * m,  91.95297225618808 * m,  90.89101663303117 * m,
        89.79871942064122 * m,  88.64573902978515 * m,  87.46241704969601 * m,
        86.24875348037385 * m,  84.97440673258555 * m,  83.6697183955642 * m,
        82.30434688007676 * m,  80.8782921861232 * m,   79.4218959029366 * m,
        77.87447485205081 * m,  76.26637062269893 * m,  74.59758321488093 * m,
        72.86811262859683 * m,  71.04761727461356 * m,  69.13609715293114 * m,
        67.1638938527826 * m,   65.07032419570183 * m,  62.88572977092193 * m,
        60.57976898920978 * m,  58.182783439798484 * m, 55.63408994422191 * m,
        52.96403009171311 * m,  50.14226229303905 * m,  47.13844495896667 * m,
        43.982919678729004 * m, 40.61500327385997 * m,  37.0650373335926 * m,
        33.27233867946079 * m,  29.20656572223149 * m};

    //Scatter angle of Water_4Degree
    std::vector<G4double> scat_angle = {
        -1.0, -0.6,    -0.2,    0.0,     0.1,     0.2,     0.3,     0.4,     0.5,     0.6,
        0.7,  0.74,    0.78,    0.82,    0.86,    0.9,     0.92,    0.94,    0.96,    0.97,
        0.98, 0.98481, 0.99452, 0.99756, 0.99905, 0.99939, 0.99966, 0.99985, 0.99996, 1.0};

    std::vector<G4double> scat_prob = {
        6.E-4, 6.3E-4, 7.9E-4, 9.3E-4, 0.001, 0.0012, 0.0014, 0.0018, 0.0024, 0.0028,
        0.004, 0.005,  0.0063, 0.0079, 0.009, 0.015,  0.02,   0.03,   0.0536, 0.074,
        0.121, 0.16,   0.43,   0.83,   2.0,   3.6,    5.8,    7.8,    15.,    20.};

    G4MaterialPropertiesTable *MPT = new G4MaterialPropertiesTable();
    MPT->AddProperty("RINDEX", photonEnergy, refractiveIndex1);
    MPT->AddProperty("ABSLENGTH", photonEnergy, absorption);
 
#if G4VERSION_NUMBER > 1100
    //createNewKey=true
    MPT->AddProperty("SCATLENGTH", scat_eng, scat_len, true);
    MPT->AddProperty("SCATANGLE", scat_angle, scat_prob, true);
#else
    MPT->AddProperty("SCATLENGTH", scat_eng, scat_len);
    MPT->AddProperty("SCATANGLE", scat_angle, scat_prob);
#endif

    water->SetMaterialPropertiesTable(MPT);

    return water;
}

}

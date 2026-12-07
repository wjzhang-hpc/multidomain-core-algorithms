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
/// \file hunt/src/PrimaryGeneratorAction.cc
/// \brief Implementation of the hunt::PrimaryGeneratorAction class

#include "G4LogicalVolumeStore.hh"
#include "G4LogicalVolume.hh"
#include "G4Box.hh"
#include "RunAction.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"
#include "G4Electron.hh"
#include "G4Positron.hh"
#include "G4PhysicalConstants.hh"
#include <cmath>
#include "G4SystemOfUnits.hh"
#include "DMTRunManager.hh"

#include "PrimaryGeneratorAction.hh"

using namespace g4dmt;

namespace hunt {

PrimaryGeneratorAction::PrimaryGeneratorAction()
{
    G4String particleName = "e-";
    G4int n_particle = 1;
    fParticleGun = new G4ParticleGun(n_particle);

    // default particle kinematic
    G4ParticleTable *particleTable = G4ParticleTable::GetParticleTable();
    G4ParticleDefinition *particle = particleTable->FindParticle(particleName);
    fParticleGun->SetParticleDefinition(particle);
    fParticleGun->SetParticleMomentumDirection(G4ThreeVector(0., 0., 1.));
    fParticleGun->SetParticleEnergy(1.0 * TeV);

    /* reset particle name/energy in Mac file
    /gun/particle e-
    /gun/energy 2 TeV
    */
}

PrimaryGeneratorAction::~PrimaryGeneratorAction()
{
    delete fParticleGun;
}

void PrimaryGeneratorAction::GeneratePrimaries(G4Event *anEvent)
{
    G4bool origin_generated = true;
    if (DMTRunManager::run_manager_type == DMTRunManager::DMT) {
        DMTRunManager *masterRunManger =
            static_cast<DMTRunManager *>(G4MTRunManager::GetMasterRunManager());
        origin_generated = !masterRunManger->GeneratePrimaries(anEvent);
    }

    if (origin_generated) {
        // the original particles
        // Run1: 20 electron events with the same energy but different initial momentum directions.
        G4ParticleDefinition* PDef = fParticleGun->GetParticleDefinition();

        if (PDef == G4Electron::Definition() || PDef == G4Positron::Definition()) {
            G4int eid = anEvent->GetEventID();

            G4double x0 = 0.;
            G4double y0 = 0.;
            G4double z0 = 0.;

            // Z-dir rotates around the X-axis, assume total events = 20 here.
            G4double theta = (eid % 20 - 5) * 0.1 * pi * 0.25;

            G4ThreeVector momentumDir(std::sin(theta), 0., std::cos(theta));
            fParticleGun->SetParticleMomentumDirection(momentumDir.unit());
            fParticleGun->SetParticlePosition(G4ThreeVector(x0, y0, z0));

            G4cout << "Run1 primary eid=" << eid
                   << " theta=" << theta
                   << " dir=(" << momentumDir.unit().x()
                   << "," << momentumDir.unit().y()
                   << "," << momentumDir.unit().z() << ")"
                   << " pos=(" << x0 / m << "," << y0 / m << "," << z0 / m << ") m"
                   << " particle=" << fParticleGun->GetParticleDefinition()->GetParticleName()
                   << " energy=" << fParticleGun->GetParticleEnergy() / TeV << " TeV"
                   << G4endl;
        }

        fParticleGun->GeneratePrimaryVertex(anEvent);
    }
}

}

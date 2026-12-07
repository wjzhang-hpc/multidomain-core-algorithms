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
/// \file hunt/src/SteppingAction.cc
/// \brief Implementation of the hunt::SteppingAction class

#include "G4Step.hh"
#include "G4Event.hh"
#include "G4RunManager.hh"
#include "G4LogicalVolume.hh"
#include "SteppingAction.hh"
#include "EventAction.hh"
#include "RunAction.hh"
#include "DetectorConstruction.hh"
#include "DMTRunManager.hh"

using namespace g4dmt;

namespace hunt {

SteppingAction::SteppingAction(EventAction *eventAction)
    : G4UserSteppingAction(), fEventAction(eventAction), fScoringVolume(0)
{
}

void SteppingAction::UserSteppingAction(const G4Step *step)
{
    /*
    if (DMTRunManager::run_manager_type == DMTRunManager::DMT) {
        DMTRunManager *masterRunManger =
            static_cast<DMTRunManager *>(G4MTRunManager::GetMasterRunManager());
        masterRunManger->PostponePrimary(step);
    }
    */
   
    G4Track *thisTrack = step->GetTrack();                                     //Get Track
    G4String particle = thisTrack->GetParticleDefinition()->GetParticleName(); // Get particle name
    G4double energy = thisTrack->GetTotalEnergy(); // Get energy, units in MeV.

    // Get Deposite Energy
    if (!fScoringVolume) {
        const DetectorConstruction *detectorConstruction =
            static_cast<const DetectorConstruction *>(
                G4RunManager::GetRunManager()->GetUserDetectorConstruction());
        fScoringVolume = detectorConstruction->GetScoringVolume();
    }

    // get volume of the current step
    G4LogicalVolume *volume =
        step->GetPreStepPoint()->GetTouchableHandle()->GetVolume()->GetLogicalVolume();

    // check if we are in scoring volume
    if (volume != fScoringVolume)
        return;

    // collect energy deposited in this step
    G4double edepStep = step->GetTotalEnergyDeposit();
    fEventAction->AddEdep(edepStep);

    // Just kill this particle. This allow you to stop any particle's simulation.
    // You can do it in stacking action too.
    // thisTrack->SetTrackStatus(fStopAndKill) ;
}

}

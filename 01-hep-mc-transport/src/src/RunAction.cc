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
/// \file hunt/src/RunAction.cc
/// \brief Implementation of the hunt::RunAction class

#include "G4Version.hh"
#include "G4Run.hh"
#include "G4AccumulableManager.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4LogicalVolume.hh"
#include "G4UnitsTable.hh"
#include "G4SystemOfUnits.hh"
#include "G4MTRunManager.hh"
#include "G4RunManagerFactory.hh"
#include "PrimaryGeneratorAction.hh"
#include "DetectorConstruction.hh"
#include "RayDetectedAction.hh"
#include "RunAction.hh"

using namespace g4art;

namespace hunt {

RunAction::RunAction()
{
    // add new units for dose
    const G4double milligray = 1.e-3 * gray;
    const G4double microgray = 1.e-6 * gray;
    const G4double nanogray = 1.e-9 * gray;
    const G4double picogray = 1.e-12 * gray;

    new G4UnitDefinition("milligray", "milliGy", "Dose", milligray);
    new G4UnitDefinition("microgray", "microGy", "Dose", microgray);
    new G4UnitDefinition("nanogray", "nanoGy", "Dose", nanogray);
    new G4UnitDefinition("picogray", "picoGy", "Dose", picogray);

    // Register accumulable to the accumulable manager
    G4AccumulableManager *accumulableManager = G4AccumulableManager::Instance();
#if G4VERSION_NUMBER >= 1130
    accumulableManager->Register(fEdep);
    accumulableManager->Register(fEdep2);
#else
    accumulableManager->RegisterAccumulable(fEdep);
    accumulableManager->RegisterAccumulable(fEdep2);
#endif
    // set printing event number per each event
    //  G4RunManager::GetRunManager()->SetPrintProgress(1);

    //master thread call it first, but IsMaster not set, call G4Threading::IsWorkerThread() instead.
}
RunAction::~RunAction()
{
}

void RunAction::BeginOfRunAction(const G4Run *run)
{
    // inform the runManager to save random number seed
    G4RunManager::GetRunManager()->SetRandomNumberStore(false);
    // reset accumulables to their initial values
    G4AccumulableManager *accumulableManager = G4AccumulableManager::Instance();
    accumulableManager->Reset();

    G4cout << "BeginOfRunAction  event = " << run->GetNumberOfEvent() << " / "
           << run->GetNumberOfEventToBeProcessed() << G4endl;

    //inform the runManager to save random number seed
    //G4RunManager::GetRunManager()->SetRandomNumberStore(true);

    if (ARTManager::IsInstance()) {
        auto artManager = ARTManager::Instance();
        if (IsMaster()) {
            artManager->BeginOfMasterRun(run);
        } else {
            artManager->SetUserDetectedAction(
                std::make_shared<RayDetectedAction>(run, artManager->GetRank()));
        }
    }
}
//run on each worker thread
void RunAction::EndOfRunAction(const G4Run *run)
{
    // auto* em = G4EventManager::GetEventManager();
    // auto* sm = em->GetStackManager();
    // auto num =sm->GetNPostponedTrack();
    // G4cout << "Num of pp " << num << G4endl;
    // em->ProcessOneEvent();

    G4int nofEvents = run->GetNumberOfEvent();
    if (nofEvents == 0)
        return;

    // Merge accumulables
    G4AccumulableManager *accumulableManager = G4AccumulableManager::Instance();
    accumulableManager->Merge();

    // Compute dose = total energy deposit in a run and its variance
    //
    G4double edep = fEdep.GetValue();
    G4cout << "Total energy deposite " << edep / TeV << " TeV." << G4endl;
    ////////////////
    // B1 Code
    ////////////////
    // G4double edep2 = fEdep2.GetValue();

    // G4double rms = edep2 - edep*edep/nofEvents;
    // if (rms > 0.) rms = std::sqrt(rms); else rms = 0.;

    // const B1DetectorConstruction* detectorConstruction
    //  = static_cast<const B1DetectorConstruction*>
    //    (G4RunManager::GetRunManager()->GetUserDetectorConstruction());
    // G4double mass = detectorConstruction->GetScoringVolume()->GetMass();
    // G4double dose = edep/mass;
    // G4double rmsDose = rms/mass;

    // // Run conditions
    // //  note: There is no primary generator action object for "master"
    // //        run manager for multi-threaded mode.
    // const B1PrimaryGeneratorAction* generatorAction
    //  = static_cast<const B1PrimaryGeneratorAction*>
    //    (G4RunManager::GetRunManager()->GetUserPrimaryGeneratorAction());
    // G4String runCondition;
    // if (generatorAction)
    // {
    //   const G4ParticleGun* particleGun = generatorAction->GetParticleGun();
    //   runCondition += particleGun->GetParticleDefinition()->GetParticleName();
    //   runCondition += " of ";
    //   G4double particleEnergy = particleGun->GetParticleEnergy();
    //   runCondition += G4BestUnit(particleEnergy,"Energy");
    // }

    if (IsMaster()) {
        G4cout << "--------------------End of Global Run-----------------------" << G4endl;
        if (ARTManager::IsInstance())
            ARTManager::Instance()->EndOfMasterRun(run);
    }
}

void RunAction::AddEdep(G4double edep)
{
    fEdep += edep;
    fEdep2 += edep * edep;
}

}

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
/// \file hunt.cc
/// \brief Main program of the HUNT

#include "G4RunManagerFactory.hh"
#include "G4SteppingVerbose.hh"
#include "G4UImanager.hh"
#include "G4VisExecutive.hh"
#include "G4UIExecutive.hh"
#include "RunAction.hh"
#include "EventAction.hh"
#include "SteppingAction.hh"
#include "StackingAction.hh"
#include "PrimaryGeneratorAction.hh"
#include "DetectorConstruction.hh"
#include "ActionInitialization.hh"
#include "PhysicsList.hh"
#include "ARTManager.hh"
#include "DMTRunManager.hh"

using namespace hunt;
using namespace g4art;
using namespace g4dmt;
/*argv options:
-mac  mac file
-seed random seed
-np number of threads
*/
int main(int argc, char **argv)
{
    G4int verbose_level = 1;
    int rank = 0;
    G4String macfile;
    G4long seed = 345478;
    G4int numThreads = G4Threading::G4GetNumberOfCores();
    G4bool use_ui = false;
    G4bool use_art = true;
    G4int gpu_id = -1;
    int i = 1;
    while (i < argc) {
        if (strcmp(argv[i], "-mac") == 0) {
            macfile = argv[i + 1];
            i++;
        } else if (strcmp(argv[i], "-seed") == 0) {
            seed = G4UIcommand::ConvertToLongInt(argv[i + 1]);
            i++;
        } else if (strcmp(argv[i], "-np") == 0) {
            numThreads = G4UIcommand::ConvertToInt(argv[i + 1]);
            i++;
        } else if (strcmp(argv[i], "-verbose") == 0) {
            verbose_level = G4UIcommand::ConvertToInt(argv[i + 1]);
            i++;
        } else if (strcmp(argv[i], "-ui") == 0) {
            use_ui = true;
        } else if (strcmp(argv[i], "-noart") == 0) {
            use_art = false;
        } else if (strcmp(argv[i], "-gpu") == 0) {
            gpu_id = G4UIcommand::ConvertToInt(argv[i + 1]);
            i++;
        } else {
            G4cerr << "Invalid argv[" << i << "]=" << argv[i] << G4endl;
        }
        i++;
    }

#ifdef USE_MPI
    initialize_mpi(&argc, &argv);
#endif
    G4UIExecutive *ui = nullptr;
    if (use_ui) {
        ui = new G4UIExecutive(argc, argv);
        if (verbose_level > 0) {
            G4cout << "Use GUI Session: " << ui->IsGUI() << G4endl;
        }
    }
    // Optionally: choose a different Random engine...
    // G4Random::setTheEngine(new CLHEP::MTwistEngine);

    //use G4SteppingVerboseWithUnits
    //G4int precision = 4;
    //G4SteppingVerbose::UseBestUnit(precision); //not found in Geant4-v10.7.1

    // Construct a run manager
    G4RunManager *runManager = DMTRunManager::CreateRunManager(rank);
    runManager->SetVerboseLevel(verbose_level);
    if (rank == 0)
        G4cout << "seed=" << seed << ", np=" << numThreads << ", macfile=" << macfile << G4endl;

    G4Random::setTheSeed(seed + (rank * 1345));
    //G4cout << G4Random::getTheSeed() << G4endl;//default seed=1;

    numThreads--; //leave one for master thread
    if (numThreads < 1)
        numThreads = 1;

    ARTManager *artManager = nullptr;
    if (use_art) {
        artManager = new ARTManager();
        artManager->SetVerboseLevel(verbose_level);
        artManager->SetSeed(seed + (rank * 4375));
        artManager->SetDevice(gpu_id, rank);
        artManager->SetNumberOfThreads(numThreads); // for worker threads
    }

    runManager->SetNumberOfThreads(numThreads); // for worker threads

    //G4EventManager::GetEventManager()->SetVerboseLevel(1);

    // Set mandatory initialization classes
    //
    // Detector construction
    runManager->SetUserInitialization(new DetectorConstruction());

    // Physics list
    G4VModularPhysicsList *physicsList = new PhysicsList();
    physicsList->SetVerboseLevel(verbose_level);
    runManager->SetUserInitialization(physicsList);

    runManager->SetUserInitialization(new ActionInitialization());

    // Initialize visualization
    //
    G4VisManager *visManager = new G4VisExecutive;
    // G4VisExecutive can take a verbosity argument - see /vis/verbose guidance.
    // G4VisManager* visManager = new G4VisExecutive("Quiet");
    visManager->Initialize();

    // Get the pointer to the User Interface manager
    G4UImanager *UImanager = G4UImanager::GetUIpointer();

    // Set prefix string for MPI
#ifdef USE_MPI
    // UImanager->SetThreadPrefixString("G4R" + std::to_string(rank) + "WT");//does't work?
    // UImanager->SetCoutFileName("G4cout" + std::to_string(rank) + ".txt");
    G4String command = "/control/cout/prefixString G4R" + std::to_string(rank) + "WT";
    UImanager->ApplyCommand(command);
#endif

    // Process macro or start UI session
    if (!macfile.empty()) {
        // batch mode
        G4String command = "/control/execute ";
        UImanager->ApplyCommand(command + macfile);
        if (ui) {
            ui->SessionStart(); //start after runing macfile
            delete ui;
            ui = nullptr;
        }
    } else {
        runManager->Initialize();
        runManager->BeamOn(1);
    }

    // Job termination
    // Free the store: user actions, physics_list and detector_description are
    // owned and deleted by the run manager, so they should not be deleted
    // in the main() program !
    delete artManager;
    delete visManager;
    delete runManager;
    if (ui)
        delete ui;

#ifdef USE_MPI
    finalize_mpi();
#endif
    return 0;
}

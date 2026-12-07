#include "G4SystemOfUnits.hh"
#include "G4UnitsTable.hh"

#include "G4HadronElasticPhysics.hh"
#include "G4HadronPhysicsFTFP_BERT.hh"
#include "G4IonPhysics.hh"
#include "G4StoppingPhysics.hh"
#include "G4EmStandardPhysics.hh"
#include "G4EmStandardPhysics_option3.hh"
#include "G4EmExtraPhysics.hh"
#include "G4DecayPhysics.hh"
#include "G4NeutronTrackingCut.hh"
#include "G4RadioactiveDecayPhysics.hh"

#include "G4Electron.hh"
#include "G4Gamma.hh"

#include "G4ProcessManager.hh"
//#include "G4HadronPhysicsCRMC.hh"
#include "G4ProductionCuts.hh"
#include "G4RegionStore.hh"
#include "G4Region.hh"

#include "G4OpticalPhysics.hh"
#include "ARTOpticalPhysics.hh"
#include "ARTManager.hh"
#include "PhysicsList.hh"

PhysicsList::PhysicsList() : G4VModularPhysicsList()
{
    G4int ver = 1;
    SetVerboseLevel(ver);
    defaultCutValue = 0.7 * mm;
    SetDefaultCutValue(defaultCutValue);

    // EM Physics
    RegisterPhysics(new G4EmStandardPhysics(ver));

    // Synchroton Radiation & GN Physics
    RegisterPhysics(new G4EmExtraPhysics(ver));

    // Decays
    RegisterPhysics(new G4DecayPhysics(ver));

    // Hadron Elastic scattering
    RegisterPhysics(new G4HadronElasticPhysics(ver));

    // Hadron Physics
    RegisterPhysics(new G4HadronPhysicsFTFP_BERT(ver));

    // Stopping Physics
    RegisterPhysics(new G4StoppingPhysics(ver));

    // Ion Physics
    RegisterPhysics(new G4IonPhysics(ver));

    // Neutron tracking cut
    RegisterPhysics(new G4NeutronTrackingCut(ver));

    // Radioactive decay physics
    RegisterPhysics(new G4RadioactiveDecayPhysics());

    // External Process
    // G4OpticalPhysics *ophy = new G4OpticalPhysics();
    // ophy->SetTrackSecondariesFirst(kCerenkov,false);
    if (g4art::ARTManager::IsInstance()) {
        RegisterPhysics(new g4art::ARTOpticalPhysics());
    } else {
        RegisterPhysics(new G4OpticalPhysics());
    } 
    //   CRMC Hadron Physics
    //   int crmc_model = 1;
    // 	// where
    // 	//   0 - EPOS LHC   1 - EPOS 1.99   12 - DPMJET3
    // 	//   see CRMC documentation for the complete list of
    // 	//   available models
    //   G4HadronPhysicsCRMC* crmc = new G4HadronPhysicsCRMC(crmc_model);
    //   //
    //   // <100TeV : FTFP_BERT
    //   // >100TeV : CRMC
    //   crmc->SetEnergyThreshold(100*TeV);
    //   RegisterPhysics(crmc);
    // Step Max
    //RegisterPhysics(new StepMaxBuilder());
}

PhysicsList::~PhysicsList()
{
}

// void PhysicsList::SetCuts()
// {
//   SetCutsWithDefault() ;

//   G4Region* region ;
//   G4String regName ;
//   G4ProductionCuts* cuts ;

//   regName = "WaBox" ;
//   region = G4RegionStore::GetInstance()->GetRegion(regName) ;
//   cuts = new G4ProductionCuts ;
//   cuts->SetProductionCut(0.7*mm, G4ProductionCuts::GetIndex("e-")); //0.7
//   cuts->SetProductionCut(490.*mm, G4ProductionCuts::GetIndex("gamma")); //490
//   region->SetProductionCuts(cuts) ;

// }

#include <cmath>
#include "G4Track.hh"
#include "G4UnitsTable.hh"
#include "G4SystemOfUnits.hh"
#include "StackingAction.hh"
#include "DMTRunManager.hh"
#include "ARTManager.hh"
#include "G4Threading.hh"

using namespace g4dmt;

namespace hunt {

StackingAction::StackingAction()
{
    preGlobalTime = 0.;
    postGlobalTime = 0.;
    photonSrc = std::make_shared<g4art::ParameterPhoton>();
}

StackingAction::~StackingAction()
{
}

/* Cascades parameterization and multi-thread parallelization by a Track*/
G4ClassificationOfNewTrack StackingAction::ClassifyNewTrack(const G4Track *aTrack)
{
    G4ClassificationOfNewTrack status = fUrgent;
    if (g4art::ARTManager::IsInstance())
        status = photonSrc->ClassifyNewTrack(aTrack);

    if (status != fKill && DMTRunManager::run_manager_type == DMTRunManager::DMT) {
        DMTRunManager *masterRunManger =
            static_cast<DMTRunManager *>(G4MTRunManager::GetMasterRunManager());
        status = masterRunManger->ClassifyNewTrack(aTrack);
    }
    return status;
}
}
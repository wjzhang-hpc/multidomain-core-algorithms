#include <cmath>
#include "G4Track.hh"
#include "G4RunManager.hh"
#include "G4UnitsTable.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "G4EventManager.hh"
#include "G4OpBoundaryProcess.hh"

#include "RunAction.hh"
#include "TrackingAction.hh"

TrackingAction::TrackingAction()
{
#ifdef DEBUG_PHOTON
    // 初始化时间分布为 1000 个 0
    photon_gen_time_distribution = std::vector<long>(1000, 0);
    G4cout << "TrackingAction starts photon distribution" << G4endl;
#endif
}

TrackingAction::~TrackingAction()
{
#ifdef DEBUG_PHOTON
    std::ofstream outFile("Tracking_optical_photons" + std::to_string((long) this) + ".txt");
    long sum = 0;
    if (outFile.is_open()) {
        for (size_t i = 0; i < photon_gen_time_distribution.size(); ++i) {
            outFile << i << " " << photon_gen_time_distribution[i] << "\n";
            sum += photon_gen_time_distribution[i];
        }
        outFile.close();
    }
    G4cout << "TrackingAction output photons " << sum << G4endl;
#endif
}

void TrackingAction::PreUserTrackingAction(const G4Track *aTrack)
{
#ifdef DEBUG_PHOTON
    if (aTrack->GetParticleDefinition()->GetParticleName() == "opticalphoton") {
        G4double time = aTrack->GetGlobalTime() / ns;
        G4cout << "opticalphoton" << G4endl;
        int binIndex = static_cast<int>(time);
        if (binIndex >= 0 && binIndex < 1000) {
            photon_gen_time_distribution[binIndex]++;
        }
    }
#endif
}

void TrackingAction::PostUserTrackingAction(const G4Track *aTrack)
{
#ifdef DEBUG_PHOTON
    if (aTrack->GetParticleDefinition()->GetParticleName() == "opticalphoton") {
        const G4Step *aStep = aTrack->GetStep();
        //  This is copied from OpNovice2.
    }
#endif
}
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
// DMTRunManager
//
// Class description:
//
// This is a class for run control in Geant4 of parallel Distributed and multi-threaded runs.
// It extends G4MTRunManager re-implementing multi-threaded behavior in key methods
// Users initialise an instance of this class instead of DMTRunManager
// to start a parallel distributed and multi-threaded simulation.

// Original authors: Shun Xu, Zike Wang - June 2023
// --------------------------------------------------------------------

#ifndef DMT_RUNMANAGER_HH
#define DMT_RUNMANAGER_HH 1
#include <queue>
#include "G4MTRunManager.hh"
#include "G4RunManagerFactory.hh"
#include "DMTConfig.hh"
#ifdef USE_MPI
#include "DMTParticleComm.hh"
#endif

class G4TrackStack;

namespace g4dmt {

typedef struct ParticleInfo {
    G4int track_id; //copy from the track
    G4int track_pid;
    G4int event_id;
    G4double energy;
    G4double charge;
    G4double time;
    G4String name; //undefined
    const G4ParticleDefinition *definition;
    G4ParticleMomentum momentum_direction;
    G4ThreeVector momentum;
    G4ThreeVector polarization;
    G4ThreeVector position;
} ParticleInfo;

typedef struct ThreadInfo {
    ParticleInfo cur_particle;
    int particle_valid;
    int setup_event;
} ThreadInfo;

class DMTRunManagerMessenger;

class DMTRunManager : public G4MTRunManager {
    friend class G4RunManagerFactory;

  protected:
    std::queue<ParticleInfo> particle_info_buffer;
    G4Condition m_cond_not_empty;
    std::vector<ThreadInfo> threads_info;
    G4double eng_low, eng_high; //threshold
    DMTRunManagerMessenger *theMessenger = nullptr;

#ifdef USE_MPI
  public:
    DMTParticleComm particle_comm;
    virtual void BalanceParticle();
    inline virtual void SetVerboseLevel(G4int vl)
    {
        G4MTRunManager::SetVerboseLevel(vl);
        particle_comm.SetVerboseLevel(vl);
    }
#endif

  public:
    DMTRunManager();
    virtual ~DMTRunManager();
    static G4RunManager *CreateRunManager(int &rank,
                                          G4RunManagerType _type = G4RunManagerType::Default);

    virtual void CreateAndStartWorkers();
    virtual void RunTermination();
    virtual void NewParticle(const G4Track *aTrack);
    virtual G4bool SetUpAnEvent(G4Event *, long &s1, long &s2, long &s3,
                                G4bool reseedRequired = true);
    virtual G4int SetUpNEvents(G4Event *, G4SeedsQueue *seedsQueue, G4bool reseedRequired = true);
    virtual G4bool GeneratePrimaries(G4Event *anEvent);
    virtual void GeneratePrimaryVertex(G4Event *evt);
    virtual void SetEnergyThresholdLow(G4double eng) { eng_low = eng; }
    virtual void SetEnergyThresholdHigh(G4double eng) { eng_high = eng; }
    virtual G4double GetEnergyThresholdLow() { return eng_low; }
    virtual G4double GetEnergyThresholdHigh() { return eng_high; }
    virtual G4Timer *GetTimer() { return timer; }
    virtual G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track *aTrack);
    virtual G4ClassificationOfNewTrack ClassifyNewTrack(G4double eth1, G4double eth2,
                                                        const G4Track *aTrack);
    virtual void PostponePrimary(const G4Step *aStep);
    static G4int run_manager_type;
    const static G4int DMT = int(G4RunManagerType::Default) + 1;
};

}
#endif // HuntDMTRunManager_hh

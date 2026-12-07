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
// DMTRunManager implementation
//
// Original authors: Shun Xu, Zike Wang - June 2023
// --------------------------------------------------------------------
#include "G4StackedTrack.hh"
#include "G4Timer.hh"
#include "G4Track.hh"
#include "G4Threading.hh"
#include "G4AutoLock.hh"
#include "G4UnitsTable.hh"
#include "G4SystemOfUnits.hh"
#include "G4StackManager.hh"
#include "G4SystemOfUnits.hh"
#include "DMTRunManager.hh"
#include "DMTRunManagerMessenger.hh"

namespace {
G4Mutex buffer_mutex = G4MUTEX_INITIALIZER;
std::atomic<bool> isProcessFinished(false); // the flag of process finished
}

namespace g4dmt {

G4int DMTRunManager::run_manager_type = 0;

DMTRunManager::DMTRunManager() : G4MTRunManager()
{
#ifdef USE_MPI
    particle_comm.Initialize();
#endif
    SetEnergyThresholdLow(10 * GeV);
    SetEnergyThresholdHigh(10 * TeV);
    run_manager_type = DMT;
    theMessenger = new DMTRunManagerMessenger(this);
}
G4RunManager *DMTRunManager::CreateRunManager(int &rank, G4RunManagerType _type)
{
    G4RunManager *runManager;
    auto force_rm =
        G4GetEnv<std::string>("G4FORCE_RUN_MANAGER_TYPE", "", "Forcing G4RunManager type...");

    if (force_rm.empty() || force_rm == "DMT") {
        runManager = new DMTRunManager();
#ifdef USE_MPI
        rank = static_cast<DMTRunManager *>(runManager)->particle_comm.GetRank();
#endif
    } else {
        runManager =
            G4RunManagerFactory::CreateRunManager(_type); //depend on G4FORCE_RUN_MANAGER_TYPE
        run_manager_type = int(_type);
    }
    return runManager;
}

void DMTRunManager::CreateAndStartWorkers()
{
    G4MTRunManager::CreateAndStartWorkers();
    G4int num_thread = GetNumberOfThreads();
    if (static_cast<G4int>(threads_info.size()) != num_thread) {
        threads_info.clear();
        ThreadInfo tinfo;
        tinfo.setup_event = 0;
        tinfo.particle_valid = 0;
        for (G4int tid = 0; tid < num_thread; tid++) {
            threads_info.push_back(tinfo);
        }
    }

    if (verboseLevel > 1) {
        G4cout << "DMTRunManager::CreateAndStartWorkers" << " fakeRun " << fakeRun << " size "
               << threads_info.size() << " " << num_thread << G4endl;
    }
}

/* After starting the worker threads, the main thread enters the RunTermination and blocks, 
and check if each worker thread performs the event-loop */
void DMTRunManager::RunTermination()
{
    if (verboseLevel > 1) {
        G4cout << "DMTRunManager::RunTermination" << " fakeRun " << fakeRun << G4endl;
    }
    if (!fakeRun) {
        G4int num_thread = GetNumberOfThreads();
        while (!isProcessFinished) {
            if (numberOfEventProcessed == 0) {
                isProcessFinished = false;
            } else {
                bool all_thread_setup = true;
                for (G4int tid = 0; tid < num_thread; tid++) {
                    all_thread_setup = all_thread_setup && (threads_info[tid].setup_event == 1);
                }
                isProcessFinished = (all_thread_setup && particle_info_buffer.size() == 0);
            }
#ifdef USE_MPI
            if (verboseLevel > 0) {
                timer->Stop();
                G4cout << "Rank=" << particle_comm.GetRank()
                       << "  ParticleBufferSize=" << particle_info_buffer.size() << " " << *timer
                       << G4endl;
            }
            isProcessFinished = particle_comm.AllreduceLAND(isProcessFinished);
#else
            if (verboseLevel > 0) {
                timer->Stop();
                G4cout << " ParticleBufferSize=" << particle_info_buffer.size() << "  " << *timer
                       << G4endl;
            }
#endif
            if (isProcessFinished) {
                if (verboseLevel > 1) {
                    G4cout << "All Process should be finished " << G4endl;
                }
                G4CONDITIONBROADCAST(&m_cond_not_empty);
                break;
#ifdef USE_MPI
            } else if (particle_comm.GetSize() > 1) {
                BalanceParticle();
#endif
            }
            G4THREADSLEEP(MASTER_SLEEP_SECONDS);
        }
    }
    G4MTRunManager::RunTermination();
}

#ifdef USE_MPI
void DMTRunManager::BalanceParticle()
{
    G4AutoLock aLock(&buffer_mutex);
    int size = particle_info_buffer.size();
    bool do_balance = particle_comm.DecideBalance(size);
    if (do_balance) {
        int nadd = particle_comm.BalanceBuffer(particle_info_buffer);
        numberOfEventToBeProcessed += nadd;

        int new_size = particle_info_buffer.size();
        if (verboseLevel > 0) {
            G4cout << "Rank " << particle_comm.GetRank() << " Balance particle " << size << "->"
                   << new_size << "=" << nadd << " N=" << numberOfEventToBeProcessed << G4endl;
        }
    }
    aLock.unlock();

    if (do_balance && particle_info_buffer.size() > 0)
        G4CONDITIONBROADCAST(&m_cond_not_empty);
}
#endif

/*Convert a Track to struct ParticleInfo for creating a Event*/
G4ClassificationOfNewTrack DMTRunManager::ClassifyNewTrack(const G4Track *aTrack)
{
    return ClassifyNewTrack(eng_low, eng_high, aTrack);
}
G4ClassificationOfNewTrack DMTRunManager::ClassifyNewTrack(G4double eth1, G4double eth2,
                                                           const G4Track *aTrack)
{
    const G4int id = aTrack->GetTrackID();
    const G4double energy = aTrack->GetTotalEnergy();
    //Skip the primary particles with id=1
    if ((id != 1) && (eth1 < energy && energy < eth2)) {

        //G4ParticleTable *particleTable = G4ParticleTable::GetParticleTable();
        G4String name = aTrack->GetParticleDefinition()->GetParticleName();
        //G4ParticleDefinition *definition = particleTable->FindParticle(name);
        //Only for e-,e+,gamma and skip C12,N15,N14
        if (name == "e-" || name == "e+" || name == "gamma") {
            NewParticle(aTrack);
            return fKill;
        }
    }
    return fUrgent;
}

void DMTRunManager::NewParticle(const G4Track *aTrack)
{
    G4AutoLock aLock(&buffer_mutex);
    ParticleInfo pinfo;

    pinfo.track_id = aTrack->GetTrackID();
    pinfo.track_pid = aTrack->GetParentID();
    pinfo.event_id = G4EventManager::GetEventManager()->GetConstCurrentEvent()->GetEventID();
    pinfo.definition = aTrack->GetParticleDefinition();
    //pinfo.definition = aTrack->GetDefinition();
    pinfo.name = aTrack->GetParticleDefinition()->GetParticleName();
    pinfo.energy = aTrack->GetKineticEnergy();
    pinfo.charge = aTrack->GetParticleDefinition()->GetPDGCharge();
    pinfo.time = aTrack->GetGlobalTime();
    // pinfo.momentum = aTrack->GetMomentum();
    pinfo.momentum_direction = aTrack->GetMomentumDirection(); //normalized
    pinfo.polarization = aTrack->GetPolarization();
    pinfo.position = aTrack->GetPosition();

    particle_info_buffer.push(pinfo);
    ++numberOfEventToBeProcessed;
    aLock.unlock();

    if (verboseLevel > 1) {
        G4cout << "Push particle " << pinfo.track_id << " s=" << aTrack->GetTrackStatus()
               << " e=" << pinfo.energy << " N=" << numberOfEventToBeProcessed << G4endl;
    }

    G4CONDITIONBROADCAST(&m_cond_not_empty);
}

/*return ture if generated by DMTRunManager*/
G4bool DMTRunManager::GeneratePrimaries(G4Event *anEvent)
{
    G4int eventID = anEvent->GetEventID();
    if (verboseLevel > 1) {
        G4cout << "DMT new event " << eventID << G4endl;
    }

    if (eventID == 0) {
#ifdef USE_MPI
        int rank = particle_comm.GetRank();
        if (rank == 0) {
            return false;
        } else { //skip
            return true;
        }
#else
        return false;
#endif
    } else {
        GeneratePrimaryVertex(anEvent);
        return true;
    }
}

void DMTRunManager::GeneratePrimaryVertex(G4Event *evt)
{
    G4int cur_tid = G4Threading::G4GetThreadId();
    ParticleInfo pinfo = threads_info[cur_tid].cur_particle;

    if (pinfo.definition == nullptr) {
        G4ParticleTable *particleTable = G4ParticleTable::GetParticleTable();
        pinfo.definition = particleTable->FindParticle(pinfo.name);
    }

    if (pinfo.definition == nullptr) {
        G4ExceptionDescription ED;
        ED << "Particle definition is not defined." << G4endl;
        ED << "SetParticleDefinition() has to be invoked beforehand." << G4endl;
        G4Exception("DMTRunManager::GeneratePrimaryVertex()", "Event0109", FatalException, ED);
        return;
    }

    // Create a new vertex
    auto *vertex = new G4PrimaryVertex(pinfo.position, pinfo.time);

    // Create new primaries and set them to the vertex
    G4double mass = pinfo.definition->GetPDGMass();

    auto *particle = new G4PrimaryParticle(pinfo.definition);
    particle->SetKineticEnergy(pinfo.energy);
    particle->SetMass(mass);
    particle->SetMomentumDirection(pinfo.momentum_direction);
    particle->SetCharge(pinfo.charge);
    particle->SetPolarization(pinfo.polarization.x(), pinfo.polarization.y(),
                              pinfo.polarization.z());
    vertex->SetPrimary(particle);

    evt->AddPrimaryVertex(vertex);
}

G4bool DMTRunManager::SetUpAnEvent(G4Event *evt, long &s1, long &s2, long &s3,
                                   G4bool reseedRequired)
{
    G4int cur_tid = G4Threading::G4GetThreadId();
    threads_info[cur_tid].setup_event = 1;
    if (verboseLevel > 1) {
        G4cout << "SetUpAnEvent " << numberOfEventProcessed << "/" << numberOfEventToBeProcessed
               << G4endl;
    }

    if (fakeRun) {
        if (verboseLevel > 1)
            G4cout << " fakeRun " << fakeRun << G4endl;
        return false;
    }

    G4AutoLock aLock(&buffer_mutex); //   Mutex is locked(1) ?

    if (!isProcessFinished) {

        if (numberOfEventProcessed > 0) {
            m_cond_not_empty.wait(
                aLock, [&] { return isProcessFinished || !particle_info_buffer.empty(); });
            if (isProcessFinished)
                return false;
            ParticleInfo pinfo = particle_info_buffer.front();
            particle_info_buffer.pop();
            threads_info[cur_tid].cur_particle = pinfo;
            threads_info[cur_tid].particle_valid = 1;
            if (verboseLevel > 1) {
                G4cout << "Pop particle e=" << pinfo.energy << " n=" << numberOfEventProcessed
                       << " N=" << numberOfEventToBeProcessed << G4endl;
            }
        }

        threads_info[cur_tid].setup_event = 0;

        evt->SetEventID(numberOfEventProcessed);
        if (reseedRequired) {
            G4RNGHelper *helper = G4RNGHelper::GetInstance();
            G4int idx_rndm = nSeedsPerEvent * nSeedsUsed;
            if (nSeedsUsed == nSeedsFilled)
                RefillSeeds();
            s1 = helper->GetSeed(idx_rndm);
            s2 = helper->GetSeed(idx_rndm + 1);
            if (nSeedsPerEvent == 3)
                s3 = helper->GetSeed(idx_rndm + 2);
            ++nSeedsUsed;
            if (nSeedsUsed == nSeedsFilled)
                RefillSeeds();
        }
        ++numberOfEventProcessed;
        // aLock.unlock();

        return true;
    }
    return false;
}

G4int DMTRunManager::SetUpNEvents(G4Event *evt, G4SeedsQueue *seedsQueue, G4bool reseedRequired)
{

    G4int cur_tid = G4Threading::G4GetThreadId();
    threads_info[cur_tid].setup_event = 1;
    if (verboseLevel > 1) {
        G4cout << "SetUpNEvents " << numberOfEventProcessed << "/" << numberOfEventToBeProcessed
               << G4endl;
    }

    if (fakeRun) {
        if (verboseLevel > 1)
            G4cout << " fakeRun " << fakeRun << " eventModulo " << eventModulo << G4endl;
        return 0;
    }

    G4AutoLock aLock(&buffer_mutex); //   Mutex is locked(1) ?

    if (!isProcessFinished && !runAborted) {
        if (numberOfEventProcessed > 0) {
            //G4CONDITIONWAITLAMBDA(m_cond_not_empty, &aLock, [&] { return isProcessFinished || !particle_info_buffer.empty(); });
            m_cond_not_empty.wait(
                aLock, [&] { return isProcessFinished || !particle_info_buffer.empty(); });
            if (isProcessFinished)
                return 0;
            ParticleInfo pinfo = particle_info_buffer.front();
            particle_info_buffer.pop();
            threads_info[cur_tid].cur_particle = pinfo;
            threads_info[cur_tid].particle_valid = 1;
            if (verboseLevel > 1) {
                G4cout << "Pop particle e=" << pinfo.energy << " n=" << numberOfEventProcessed
                       << " N=" << numberOfEventToBeProcessed << G4endl;
            }
        }
        threads_info[cur_tid].setup_event = 0;

        G4int nev = eventModulo;
        //   if (numberOfEventProcessed + nev > numberOfEventToBeProcessed) {
        //      nev = numberOfEventToBeProcessed - numberOfEventProcessed;
        // }
        evt->SetEventID(numberOfEventProcessed);
        if (reseedRequired) {
            G4RNGHelper *helper = G4RNGHelper::GetInstance();
            G4int nevRnd = nev;
            if (seedOncePerCommunication > 0)
                nevRnd = 1;
            for (G4int i = 0; i < nevRnd; ++i) {
                if (nSeedsUsed == nSeedsFilled)
                    RefillSeeds();
                seedsQueue->push(helper->GetSeed(nSeedsPerEvent * nSeedsUsed));
                seedsQueue->push(helper->GetSeed(nSeedsPerEvent * nSeedsUsed + 1));
                if (nSeedsPerEvent == 3)
                    seedsQueue->push(helper->GetSeed(nSeedsPerEvent * nSeedsUsed + 2));
                ++nSeedsUsed;
            }
            if (nSeedsUsed == nSeedsFilled)
                RefillSeeds();
        }
        numberOfEventProcessed += nev;

        return nev;
    }
    return 0;
}
void DMTRunManager::PostponePrimary(const G4Step *aStep)
{
#ifdef USE_MPI
    int rank = particle_comm.GetRank();
    if (rank != 0)
        return;
#endif
    G4Track *aTrack = aStep->GetTrack();
    const G4String name = aTrack->GetParticleDefinition()->GetParticleName();
    const G4double energy = aTrack->GetTotalEnergy();
    if ((name.substr(0, 2) == "mu" || name.substr(0, 3) == "tau") && (energy > 1.0 * TeV) &&
        aStep->GetNumberOfSecondariesInCurrentStep()) {
        aTrack->SetTrackStatus(fSuspend);
    }
}

DMTRunManager::~DMTRunManager()
{
    delete theMessenger;
    if (verboseLevel > 0) {
#ifdef USE_MPI
        if (particle_comm.GetRank() == 0) {
            G4cout << particle_comm.GetSize() << " ranks end of DMTRunManager, Rank 0 with "
                   << GetNumberActiveThreads() << " active threads, " << GetNumberOfThreads()
                   << " total threads" << G4endl;
        }
#else

        G4cout << "End of DMTRunManager with " << GetNumberActiveThreads() << " active threads, "
               << GetNumberOfThreads() << " total threads" << G4endl;
#endif
    }
}

}
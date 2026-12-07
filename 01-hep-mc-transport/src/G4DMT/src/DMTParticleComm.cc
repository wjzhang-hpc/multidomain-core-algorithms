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
// DMTParticleComm implementation
//
// Original authors: Shun Xu, Zike Wang - June 2023
// --------------------------------------------------------------------

#include "G4ios.hh"
#include "DMTRunManager.hh"
#if HAVE_UNISTD_H
#include <unistd.h>
#endif

#ifdef _MSC_VER
#define STDOUT_FILENO _fileno(stdout)
//sprintf
#pragma warning(disable : 4996)
#endif

#include <cstdlib>
#ifdef HAVE_EXECINFO_H
#include <execinfo.h>
#endif

//https://man7.org/linux/man-pages/man3/backtrace.3.html

void print_trace(FILE *fp)
{
#ifdef HAVE_EXECINFO_H
    void *array[20];
    char **strings;
    int size, i;

    size = backtrace(array, 20);
    strings = backtrace_symbols(array, size);
    if (strings != NULL) {

        fprintf(fp, "Obtained %d stack frames.\n", size);
        for (i = 0; i < size; i++)
            fprintf(fp, "%s\n", strings[i]);
    }

    free(strings);
#else
    fprintf(fp, "execinfo not compiled\n");
#endif
}
//fd=STDOUT_FILENO
void print_trace_fd(int fd)
{
#ifdef HAVE_EXECINFO_H
    void *array[20];
    int size;
    size = backtrace(array, 20);
    backtrace_symbols_fd(array, size, fd);
#else
    fprintf(stderr, "execinfo not compiled\n");
#endif
}

static int calls = 0;
static int errs = 0;
static int finalize_here = 0;
void myerr_handle(MPI_Comm *comm, int *err, ...)
{
    int rank;
    MPI_Comm_rank(*comm, &rank);
    if (*err != MPI_ERR_OTHER) {
        errs++;
        char aux_string[MPI_MAX_ERROR_STRING];
        int L;
        MPI_Error_string(*err, aux_string, &L);
        printf("MPI error code %d on rank %d, %s\n", *err, rank, aux_string);
        print_trace_fd(STDOUT_FILENO);
        fflush(stdout);
    } else {
        printf("myerr_handle called\n");
    }
    calls++;
    return;
}

void initialize_mpi(int *argc, char ***argv)
{
    /** MPI initalization */
    int flag = 0;
    MPI_Initialized(&flag);
    if (!flag) {
#if defined(MPI_VERSION) && (MPI_VERSION > 1)
        int required = MPI_THREAD_FUNNELED;
        int provided = MPI_THREAD_SINGLE;
        int rc = MPI_Init_thread(argc, argv, required, &provided);
        if (rc != 0 && provided < MPI_THREAD_FUNNELED) {
            fprintf(
                stderr,
                "Warning: there is no thread support in the MPI library. Use default MPI_Init.\n");
            MPI_Init(argc, argv);
            finalize_here = 1;
        } else {
            finalize_here = 2;
        }
#else
        MPI_Init(argc, argv);
        finalize_here = 1;
#endif
    }
#ifdef DEVEL
    cout << "initialize_mpi finalize_here =" << finalize_here << endl;
#endif
}

void finalize_mpi()
{
    /** MPI finalization */
    int flag = 0;
    MPI_Finalized(&flag);
    if (!flag)
        if (finalize_here)
            MPI_Finalize();
#ifdef DEVEL
    cout << "finalize_mpi finalize_here =" << finalize_here << ", flag=" << flag << endl;
#endif
}
void initialize_mpi_once(int *argc, char ***argv)
{
    int flag = 0;
    MPI_Initialized(&flag);
    if (!flag) {
        initialize_mpi(argc, argv);
        atexit(&finalize_mpi);
    }
}

namespace g4dmt {

DMTParticleComm::DMTParticleComm()
{
    rank = 0;
    nrank = 1;
    mpi_comm = MPI_COMM_WORLD;

    MPI_Datatype oldtypes[] = {MPI_INT,    MPI_INT,    MPI_INT,    MPI_INT,
                               MPI_DOUBLE, MPI_DOUBLE, MPI_DOUBLE, MPI_DOUBLE,
                               MPI_DOUBLE, MPI_DOUBLE, MPI_BYTE};
    int blockcounts[] = {1, 1, 1, 1, 1, 1, 1, 3, 3, 3, 16};
    MPI_Aint offsets[11];

    offsets[0] = offsetof(ParticleInfoComm, source_id);
    offsets[1] = offsetof(ParticleInfoComm, track_id);
    offsets[2] = offsetof(ParticleInfoComm, track_pid);
    offsets[3] = offsetof(ParticleInfoComm, event_id);
    offsets[4] = offsetof(ParticleInfoComm, energy);
    offsets[5] = offsetof(ParticleInfoComm, charge);
    offsets[6] = offsetof(ParticleInfoComm, time);
    offsets[7] = offsetof(ParticleInfoComm, momentum_direction);
    offsets[8] = offsetof(ParticleInfoComm, polarization);
    offsets[9] = offsetof(ParticleInfoComm, position);
    offsets[10] = offsetof(ParticleInfoComm, name);

    MPI_Type_create_struct(11, blockcounts, offsets, oldtypes, &particle_dtype);
    MPI_Type_commit(&particle_dtype);

    if (verboseLevel > 1) {
        G4cout << "Begin of DMTParticleComm" << G4endl;
    }
}
DMTParticleComm::~DMTParticleComm()
{
    MPI_Type_free(&particle_dtype);

    if (verboseLevel > 1) {
        G4cout << "End of DMTParticleComm" << G4endl;
    }
}

void DMTParticleComm::Initialize()
{
    int flag = 0;
    MPI_Initialized(&flag);
    if (!flag) {
        fprintf(stderr, "Error %s(%d) MPI not initialized\n", __FILE__, __LINE__);
        return;
    }

    MPI_Comm_rank(mpi_comm, &rank);
    MPI_Comm_size(mpi_comm, &nrank);
}

std::vector<int> DMTParticleComm::BalanceNumbers(const std::vector<int> &numbers)
{
    int N = numbers.size();
    int sum = 0;
    for (int num : numbers) {
        sum += num;
    }

    int targetSum = sum / N;
    int remainder = sum % N;

    std::vector<int> balancedNumbers(N, targetSum);
    /*Simple way: To assign the residues to the first remainder number individually
    for (int i = 0; i < remainder; ++i) {
        balancedNumbers[i]++;
    }*/

    //Efficient way: To reduce the number of moves
    int nready = 0;
    for (int i = 0; i < N; ++i) {
        if (numbers[i] == targetSum + 1 && nready < remainder) {
            balancedNumbers[i]++;
            nready++;
        }
    }
    int nadd = remainder - nready;
    // G4cout << targetSum << " " << remainder << " " << nready << " " << nadd << G4endl;
    for (int i = 0, j = 0; i < N && j < nadd; ++i) {
        if (numbers[i] == targetSum + 1 && balancedNumbers[i] == targetSum + 1) {
            continue;
        }
        balancedNumbers[i]++;
        j++;
    }
    return balancedNumbers;
}

int DMTParticleComm::GetBalance(int size, std::vector<int> &allSizes,
                                std::vector<int> &balanceSizes)
{
    if (rank == 0) {
        allSizes.resize(nrank);
    }
    MPI_Gather(&size, 1, MPI_INT, allSizes.data(), 1, MPI_INT, 0, mpi_comm);
    int balance_size;
    if (rank == 0) {
        balanceSizes = BalanceNumbers(allSizes);
    }
    MPI_Scatter(balanceSizes.data(), 1, MPI_INT, &balance_size, 1, MPI_INT, 0, mpi_comm);
    return balance_size;
}
bool DMTParticleComm::AllreduceLAND(bool s)
{
    bool s_all = s;
    MPI_Allreduce(&s, &s_all, 1, MPI_C_BOOL, MPI_LAND, mpi_comm);
    return s_all;
}
bool DMTParticleComm::DecideBalance(int size)
{
    std::vector<int> allSizes;
    if (rank == 0) {
        allSizes.resize(nrank);
    }
    MPI_Gather(&size, 1, MPI_INT, allSizes.data(), 1, MPI_INT, 0, mpi_comm);

    bool do_balance = false;
    if (rank == 0) {
        int minSize = size;
        int recvBufferSize = 0;
        std::vector<int> balanceSizes = BalanceNumbers(allSizes);

        for (int i = 0; i < nrank; ++i) {
            if (allSizes[i] < minSize)
                minSize = allSizes[i];

            int scount = allSizes[i] - balanceSizes[i];
            if (scount < 0)
                scount = 0;
            recvBufferSize += scount;
        }
        do_balance = (recvBufferSize > 0 && minSize == 0);
    }
    MPI_Bcast(&do_balance, 1, MPI_C_BOOL, 0, mpi_comm);
    return do_balance;
}

int DMTParticleComm::PackBufferLocal(std::queue<ParticleInfo> &particle_info_buffer,
                                     int balance_size)
{
    int size = particle_info_buffer.size();
    int scount = size - balance_size;
    if (scount <= 0) {
        scount = 0;
    } else {
        buffer_local.resize(scount);
        for (int i = 0; i < scount; i++) {
            ParticleInfo particle_info = particle_info_buffer.front();
            particle_info_buffer.pop();
            buffer_local[i].source_id = rank;
            buffer_local[i].track_id = particle_info.track_id;
            buffer_local[i].track_pid = particle_info.track_pid;
            buffer_local[i].event_id = particle_info.event_id;
            buffer_local[i].energy = particle_info.energy;
            buffer_local[i].charge = particle_info.charge;
            buffer_local[i].time = particle_info.time;
            for (int j = 0; j < 3; j++) {
                buffer_local[i].momentum_direction[j] = particle_info.momentum_direction[j];
                buffer_local[i].polarization[j] = particle_info.polarization[j];
                buffer_local[i].position[j] = particle_info.position[j];
            }
            strncpy(buffer_local[i].name, particle_info.name, 15);
            if (verboseLevel > 1) {
                G4cout << "particle_info[" << i << "].name=" << particle_info.name
                       << ", charge=" << particle_info.charge << ", energy=" << particle_info.energy
                       << G4endl;
            }
        }
    }
    return scount;
}
int DMTParticleComm::UnPackBufferLocal(std::queue<ParticleInfo> &particle_info_buffer, int rcount)
{
    if (rcount > 0 && rcount != static_cast<int>(buffer_local.size())) {
        G4Exception("DMTParticleComm::UnPackBufferLocal", "Run1000", FatalException,
                    "buffer_local size error.");
    }

    for (int i = 0; i < rcount; i++) {
        ParticleInfo pinfo;
        pinfo.track_id = buffer_local[i].track_id;
        pinfo.track_pid = buffer_local[i].track_pid;
        pinfo.event_id = buffer_local[i].event_id;
        pinfo.energy = buffer_local[i].energy;
        pinfo.charge = buffer_local[i].charge;
        pinfo.time = buffer_local[i].time;
        // pinfo.momentum = buffer_local[i].momentum;
        for (int j = 0; j < 3; j++) {
            pinfo.momentum_direction[j] = buffer_local[i].momentum_direction[j];
            pinfo.polarization[j] = buffer_local[i].polarization[j];
            pinfo.position[j] = buffer_local[i].position[j];
        }
        pinfo.name = G4String(buffer_local[i].name);
        pinfo.definition = nullptr;
        particle_info_buffer.push(pinfo);
    }
    return rcount;
}

int DMTParticleComm::BalanceBuffer(std::queue<ParticleInfo> &particle_info_buffer)
{
    std::vector<int> allSizes;
    std::vector<int> balanceSizes;
    int size = particle_info_buffer.size();
    int balance_size = GetBalance(size, allSizes, balanceSizes);
    if (verboseLevel > 0) {
        G4cout << "Process " << rank << ": " << size << " -> " << balance_size << G4endl;
    }
    int sendcount = PackBufferLocal(particle_info_buffer, balance_size);

    // Create the offset vector to gatherv
    std::vector<int> recvdisps;
    std::vector<int> recvcounts;
    std::vector<int> sendcounts;
    std::vector<int> senddisps;

    int recvBufferSize = 0;
    int sendBufferSize = 0;

    if (rank == 0) {
        recvdisps.resize(nrank);
        recvcounts.resize(nrank);

        sendcounts.resize(nrank);
        senddisps.resize(nrank);

        for (int i = 0; i < nrank; ++i) {
            int scount = allSizes[i] - balanceSizes[i];
            if (scount < 0)
                scount = 0;
            recvcounts[i] = scount;
            recvdisps[i] = recvBufferSize;
            recvBufferSize += scount;

            int rcount = balanceSizes[i] - allSizes[i];
            if (rcount < 0)
                rcount = 0;
            sendcounts[i] = rcount;
            senddisps[i] = sendBufferSize;
            sendBufferSize += rcount;
        }
        if (sendBufferSize != recvBufferSize) {
            G4Exception("DMTParticleComm::BalanceBuffer", "Run1001", FatalException,
                        "sendBufferSize != recvBufferSize, balance numbers may be invalid");
        }
        buffer_comm.resize(recvBufferSize);
        if (verboseLevel > 1) {
            G4cout << "buffer_comm " << recvBufferSize << " = " << sendBufferSize << G4endl;
        }
    }

    MPI_Gatherv(buffer_local.data(), sendcount, particle_dtype, buffer_comm.data(),
                recvcounts.data(), recvdisps.data(), particle_dtype, 0, mpi_comm);

    int recvcount = balance_size - size;
    if (recvcount <= 0) {
        recvcount = 0;
    } else {
        buffer_local.resize(recvcount);
    }

    MPI_Scatterv(buffer_comm.data(), sendcounts.data(), senddisps.data(), particle_dtype,
                 buffer_local.data(), recvcount, particle_dtype, 0, mpi_comm);

    UnPackBufferLocal(particle_info_buffer, recvcount);
    size = particle_info_buffer.size();
    if (verboseLevel > 1) {
        G4cout << "Process " << rank << "> " << size << " ~ " << balance_size << " add "
               << recvcount << "-" << sendcount << G4endl;
    }
    return recvcount - sendcount;
}
}
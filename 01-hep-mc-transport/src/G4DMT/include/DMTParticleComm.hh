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
// DMTParticleComm
//
// Class description:
//
// This is a class for DMTRunManager to call MPI communication.
// Original authors: Shun Xu, Zike Wang - June 2023
// --------------------------------------------------------------------

#ifndef DMT_PARTICLECOMM_HH
#define DMT_PARTICLECOMM_HH 1

#include "G4Types.hh"
#include <vector>
#include <queue>
#include <mpi.h>

void initialize_mpi(int *argc, char ***argv);
void finalize_mpi();
void initialize_mpi_once(int *argc, char ***argv);

namespace g4dmt {

class ParticleInfo;

typedef struct ParticleInfoComm {
    int source_id; //original rank
    int track_id;  //copy from the track
    int track_pid;
    int event_id;
    double energy;
    double charge;
    double time;
    double momentum_direction[3];
    double polarization[3];
    double position[3];
    char name[16];  //undefined
} ParticleInfoComm; //sizeof=128

class DMTParticleComm {

  protected:
    G4int verboseLevel = 0;
    int rank, nrank;
    MPI_Comm mpi_comm;
    MPI_Datatype particle_dtype;
    std::vector<ParticleInfoComm> buffer_local, buffer_comm;

    /// helpers to determine the MPI_Datatype of a pointer
    /// const T * is ok for T *
    MPI_Datatype GetDataType(const char *) { return MPI_CHAR; }
    MPI_Datatype GetDataType(const signed char *) { return MPI_SIGNED_CHAR; }
    MPI_Datatype GetDataType(const unsigned char *) { return MPI_UNSIGNED_CHAR; }
    MPI_Datatype GetDataType(const int *) { return MPI_INT; }
    MPI_Datatype GetDataType(const float *) { return MPI_FLOAT; }
    MPI_Datatype GetDataType(const double *) { return MPI_DOUBLE; }
    MPI_Datatype GetDataType(const long *) { return MPI_LONG; }
    MPI_Datatype GetDataType(const long long *) { return MPI_LONG_LONG_INT; }
    MPI_Datatype GetDataType(const size_t *)
    {
        return sizeof(size_t) == 4 ? MPI_UNSIGNED : MPI_LONG_LONG_INT;
    }
    MPI_Datatype GetDataType(const bool *) { return MPI_C_BOOL; }
    // MPI_Datatype GetDataType(const G4int *) { return MPI_INT; }
    // MPI_Datatype GetDataType(const G4long *) { return MPI_LONG; }
    // MPI_Datatype GetDataType(const G4float *) { return MPI_FLOAT; }
    // MPI_Datatype GetDataType(const G4double *) { return MPI_DOUBLE; }

  public:
    DMTParticleComm();
    virtual ~DMTParticleComm();
    virtual void Initialize();
    virtual int GetRank() { return rank; }
    virtual int GetSize() { return nrank; }
    virtual MPI_Comm &GetComm() { return mpi_comm; }
    virtual void SetVerboseLevel(G4int vl) { verboseLevel = vl; }
    virtual bool AllreduceLAND(bool s);
    virtual bool DecideBalance(int s);
    virtual int GetBalance(int size, std::vector<int> &allSizes, std::vector<int> &balanceSizes);
    virtual int PackBufferLocal(std::queue<ParticleInfo> &particle_info_buffer,
                                int balance_size);
    virtual int UnPackBufferLocal(std::queue<ParticleInfo> &particle_info_buffer, int rcount);
    virtual int BalanceBuffer(std::queue<ParticleInfo> &particle_info_buffer);
    static std::vector<int> BalanceNumbers(const std::vector<int> &numbers);
    ///
    int Bcast(void *sendData, int count, MPI_Datatype dataType, int srcRank)
    {
        return MPI_Bcast(sendData, count, dataType, srcRank, mpi_comm);
    }
    template <typename T>
    int Bcast(T *sendData, size_t count, int srcRank)
    {
        return MPI_Bcast(sendData, (int) count, GetDataType(sendData), srcRank, mpi_comm);
    }
    template <typename T>
    int Bcast(std::vector<T> &sendData, int srcRank)
    {
        T *dataptr;
        size_t count = sendData.size();
        Bcast(&count, 1, srcRank); //get data size first
        if (rank != srcRank) {
            sendData.resize(count);
        }
        dataptr = sendData.data();
        return Bcast(dataptr, count, srcRank);
    }
    ///
    int Allreduce(void *sendData, void *recvData, int count, MPI_Datatype dataType, MPI_Op op)
    {
        return MPI_Allreduce(sendData, recvData, count, dataType, op, mpi_comm);
    }
    template <typename T>
    int Allreduce(T *sendData, T *recvData, size_t count, MPI_Op op)
    {
        return MPI_Allreduce(sendData, recvData, (int) count, GetDataType(sendData), op, mpi_comm);
    }
    template <typename T>
    int Allreduce(std::vector<T> &accumulator, MPI_Op op)
    {
        auto *dataptr = accumulator.data();
        size_t count = accumulator.size();
        return Allreduce(static_cast<T *>(MPI_IN_PLACE), dataptr, count, op);
    }
    ///
    int Gather(const void *sendData, int sendCount, MPI_Datatype sendDataType, void *recvData,
               int recvCount, MPI_Datatype recvDataType, int root)
    {
        return MPI_Gather(sendData, sendCount, sendDataType, recvData, (int) recvCount,
                          recvDataType, root, mpi_comm);
    }
    template <typename T>
    int Gather(const T *sendData, size_t sendCount, T *recvData, size_t recvCount, int root)
    {
        return MPI_Gather(sendData, (int) sendCount, GetDataType(sendData), recvData,
                          (int) recvCount, GetDataType(recvData), root, mpi_comm);
    }
    template <typename T>
    int Gather(const T *sendData, size_t count, std::vector<T> &recvData, int root)
    {
        size_t recvCount = recvData.size();
        size_t numRecv = nrank * count;
        if (rank == root && recvCount < numRecv) {
            recvData.resize(numRecv);
            recvCount = count; //not nrank * count
        }
        auto *dataptr = recvData.data();
        return Gather(sendData, count, dataptr, recvCount, root);
    }
    ///
    //join sendData in recvData of vector<T> on root rank
    template <typename T>
    int Gatherv(const T *sendData, size_t count, std::vector<T> &recvData, int root)
    {
        int *recv_counts = nullptr;
        int *displs = nullptr;
        if (rank == root) {
            recv_counts = new int[nrank];
            displs = new int[nrank];
        }
        // gather lengths of buffers
        int icount = count;
        MPI_Gather(&icount, 1, MPI_INT, recv_counts, 1, MPI_INT, root, mpi_comm);

        int len = 0;
        if (rank == root) {
            // allocate receiver buffer
            displs[0] = 0;
            len = recv_counts[0];
            for (int i = 1; i < nrank; i++) {
                displs[i] = displs[i - 1] + recv_counts[i - 1];
                len += recv_counts[i];
            }
            // allocate memory for buffer lengths
            recvData.resize(len);
        }
        // now gather actual objects
        MPI_Gatherv((void *) sendData, icount, GetDataType(sendData), recvData.data(), recv_counts,
                    displs, GetDataType(sendData), root, mpi_comm);

        if (rank == root) {
            delete[] displs;
            delete[] recv_counts;
        }
        return len;
    }
};

}

#endif // HuntDMTParticleComm_hh

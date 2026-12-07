#include "ARTManager.hh"
#include "RayDetectedAction.hh"

using namespace g4art;

namespace hunt {

RayDetectedAction::RayDetectedAction(const G4Run *run, int r) : ARTUserDetectedAction(run, r)
{
    pre_name = "raydata";
    file_name = GetFileName(run->GetRunID());
}
RayDetectedAction::~RayDetectedAction()
{
}

G4String RayDetectedAction::GetFileName(G4int runid)
{
    G4String fileName =
        pre_name + "-rank" + std::to_string(rank) + "run" + std::to_string(runid) + ".root";
    return fileName;
}
void RayDetectedAction::UserDetectedAction(photon_t type, const ray_data_t *data, size_t nsize)
{
#if 0
    G4cout << nsize << " rays of type " << type << " detected, save to " << file_name << G4endl;

    VEC3_CAST(G4ThreeVector, dir_last, data[0].dir_last);
    G4VPhysicalVolume *pv = ARTManager::Instance()->MapContainerPV(data[0].container_id);
    G4cout << "data[0]: id= " << data[0].id << " time= " << data[0].time
           << " dir= " << data[0].dir_first << " -> " << data[0].dir_last << " on PhysicalVolume "
           << pv->GetName() << G4endl;
#endif
}

}
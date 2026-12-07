#ifndef RayDetectedAction_hh
#define RayDetectedAction_hh 1

#include "G4Run.hh"
#include "ARTUserDetectedAction.hh"

namespace hunt {

class RayDetectedAction : public g4art::ARTUserDetectedAction {
  public:
    RayDetectedAction(const G4Run *run, int rank);
    virtual ~RayDetectedAction();
    virtual void UserDetectedAction(g4art::photon_t type, const g4art::ray_data_t *data,
                                    size_t nsize);
    G4String GetFileName(G4int runid);

  protected:
    G4String pre_name;
    G4String file_name;
};

}
#endif
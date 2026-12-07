#ifndef TrackingAction_h
#define TrackingAction_h
#include <vector>
#include "G4UserTrackingAction.hh"
#include "globals.hh"
#include "G4TrackStatus.hh"

class TrackingAction : public G4UserTrackingAction {

  public:
    TrackingAction();
    virtual ~TrackingAction();

    void PreUserTrackingAction(const G4Track *);
    void PostUserTrackingAction(const G4Track *);

  private:
    // track information
    // 添加时间分布
    std::vector<long> photon_gen_time_distribution;
};

#endif /* TrackingAction_hh */

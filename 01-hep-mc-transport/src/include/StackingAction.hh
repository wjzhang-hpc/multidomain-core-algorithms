#ifndef HuntStackingAction_h
#define HuntStackingAction_h 1

#include "G4UserStackingAction.hh"
#include "G4TouchableHandle.hh"
#include "ParameterPhoton.hh"
#include "globals.hh"

class G4TrackStack;

/// Stacking action class : manage the newly generated particles
///
/// One wishes do not track secondary neutrino.Therefore one kills it
/// immediately, before created particles will  put in a stack.

namespace hunt {

class StackingAction : public G4UserStackingAction {
  public:
    StackingAction();
    virtual ~StackingAction();

    virtual G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track *);
    //  virtual void PrepareNewEvent();
    G4TouchableHandle fpTouchable, fpNextTouchable;
    std::shared_ptr<g4art::ParameterPhoton> photonSrc;

  private:
    G4double preGlobalTime;
    G4double postGlobalTime;
};

}
#endif
// --------------------------------------------------------------
// PhysicsList header
//
// 2020/12/14 build by Wang Zike
// FTFP_BERT with the addition of cherenkov and absorption process
//
// --------------------------------------------------------------

#ifndef HuntPhysicsList_h
#define HuntPhysicsList_h 1

#include "G4SystemOfUnits.hh"

#include "G4VModularPhysicsList.hh"

class PhysicsList : public G4VModularPhysicsList {
  public:
    PhysicsList();
    ~PhysicsList();

    // virtual void ConstructOp() ;
    // virtual void SetCuts() ;
};

#endif

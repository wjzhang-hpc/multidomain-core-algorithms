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
// DMTRunManagerMessenger
//
// Class description:
//
// This is a concrete class of DMTRunManagerMessenger which handles commands for
// DMTRunManager

// Author: Shun Xu  - Oct 2023
// --------------------------------------------------------------------
#ifndef DMT_RUNMANAGERMESSENGER_HH
#define DMT_RUNMANAGERMESSENGER_HH 1

#include "globals.hh"
#include "G4UImessenger.hh"

class G4UIcommand;
class G4UIdirectory;
class G4UIcmdWithADoubleAndUnit;

namespace g4dmt {

class DMTRunManager;

class DMTRunManagerMessenger : public G4UImessenger {
  public:
    explicit DMTRunManagerMessenger(DMTRunManager *fDMT);
    ~DMTRunManagerMessenger() override;

    void SetNewValue(G4UIcommand *command, G4String newValues) override;
    G4String GetCurrentValue(G4UIcommand *command) override;

  private:
    DMTRunManager *fDMTRunManager;

    // Commands
    G4UIdirectory *DMTDirectory;
    G4UIcmdWithADoubleAndUnit *elowCmd;
    G4UIcmdWithADoubleAndUnit *ehighCmd;
};

}
#endif // HuntDMTRunManagerMessenger_hh
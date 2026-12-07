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
// DMTRunManagerMessenger class implementation
//
// Author: Shun Xu  - Oct 2023
// --------------------------------------------------------------------

#include "DMTRunManager.hh"
#include "DMTRunManagerMessenger.hh"
#include "G4SystemOfUnits.hh"
#include "G4UIdirectory.hh"
#include "G4UIcmdWithADoubleAndUnit.hh"

namespace g4dmt {
DMTRunManagerMessenger::DMTRunManagerMessenger(DMTRunManager *fDMT) : fDMTRunManager(fDMT)
{

    DMTDirectory = new G4UIdirectory("/DMT/");
    DMTDirectory->SetGuidance("DMT library control commands.");

    elowCmd = new G4UIcmdWithADoubleAndUnit("/DMT/elow", this);
    elowCmd->SetGuidance("Set threshold low energy.");
    elowCmd->SetParameterName("elow", true, true);
    elowCmd->SetDefaultUnit("GeV");
    //energyCmd->SetUnitCategory("Energy");
    //energyCmd->SetUnitCandidates("eV keV MeV GeV TeV");

    ehighCmd = new G4UIcmdWithADoubleAndUnit("/DMT/ehigh", this);
    ehighCmd->SetGuidance("Set threshold high energy.");
    ehighCmd->SetParameterName("elow", true, true);
    ehighCmd->SetDefaultUnit("TeV");
    //energyCmd->SetUnitCategory("Energy");
    //energyCmd->SetUnitCandidates("eV keV MeV GeV TeV");
}

DMTRunManagerMessenger::~DMTRunManagerMessenger()
{
    delete elowCmd;
    delete ehighCmd;
    delete DMTDirectory;
}

void DMTRunManagerMessenger::SetNewValue(G4UIcommand *command, G4String newValues)
{
    G4cout << "DMTRunManagerMessenger::SetNewValue " << newValues << G4endl;

    G4ExceptionDescription ed;
    if (command == elowCmd) {
        fDMTRunManager->SetEnergyThresholdLow(elowCmd->GetNewDoubleValue(newValues));
    } else if (command == ehighCmd) {
        fDMTRunManager->SetEnergyThresholdHigh(ehighCmd->GetNewDoubleValue(newValues));
    } else {
        ed << "Set /DMT command failed";
        command->CommandFailed(ed);
    }
}

G4String DMTRunManagerMessenger::GetCurrentValue(G4UIcommand *command)
{
    G4String cv;
    if (command == elowCmd) {
        cv = elowCmd->ConvertToString(fDMTRunManager->GetEnergyThresholdLow(), "GeV");
    } else if (command == ehighCmd) {
        cv = ehighCmd->ConvertToString(fDMTRunManager->GetEnergyThresholdHigh(), "TeV");
    }
    return cv;
}

}
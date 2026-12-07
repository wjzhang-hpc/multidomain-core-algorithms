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
//
/// \file hunt/src/EventAction.cc
/// \brief Implementation of the hunt::EventAction class

#include "G4Event.hh"
#include "G4RunManager.hh"
#include "DMTRunManager.hh"
#include "ARTManager.hh"

#include "EventAction.hh"
#include "RunAction.hh"

namespace hunt {

//for each worker thread
EventAction::EventAction(RunAction *runAction) : fRunAction(runAction), fEdep(0.)
{
    //  G4cout << "new EventAction" << G4endl;
}

//for each event
void EventAction::BeginOfEventAction(const G4Event *)
{
    fEdep = 0.;
}

void EventAction::EndOfEventAction(const G4Event *evt)
{
    // accumulate statistics in run action
    if (g4art::ARTManager::IsInstance())
        g4art::ARTManager::Instance()->EndOfEventAction(evt);
    fRunAction->AddEdep(fEdep);
}

}

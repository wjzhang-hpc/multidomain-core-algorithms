#include "G4Run.hh"
#include "G4Step.hh"
#include "G4AutoLock.hh"
#include "G4SystemOfUnits.hh"
#include "DMTAnalysisManager.hh"
#ifdef USE_ROOT
#include "TROOT.h"
#include "TMath.h"
#include "TH1.h"
#include "TH2.h"
#include "TFile.h"
#endif

namespace g4dmt {

G4Mutex root_fill_elec_mutex = G4MUTEX_INITIALIZER;
G4Mutex root_fill_posi_mutex = G4MUTEX_INITIALIZER;
G4Mutex root_fill_gamm_mutex = G4MUTEX_INITIALIZER;

DMTAnalysisManager *DMTAnalysisManager::Instance()
{
    return fgMasterInstance;
}

G4bool DMTAnalysisManager::IsInstance()
{
    return fgMasterInstance != nullptr;
}

DMTAnalysisManager::DMTAnalysisManager()
{
    if (fgMasterInstance) {
        G4Exception("DMTAnalysisManager::DMTAnalysisManager()", "Run0032", FatalException,
                    "DMTAnalysisManager constructed twice.");
    }
    fgMasterInstance = this;
    pre_name = "hunt";
    /*
#ifdef USE_ROOT
    ROOT::EnableThreadSafety();
#endif
*/
}

DMTAnalysisManager::~DMTAnalysisManager()
{
    fgMasterInstance = nullptr;
}

void DMTAnalysisManager::CreateData()
{
    if (verboseLevel > 0) {
        G4cout << "DMTAnalysisManager::CreateData" << G4endl;
    }
#ifdef USE_ROOT
    electron_vertex =
        new TH2F("electron_vertex",
                 "electron_vertex_distribution;Longitudinal distance / m;Lateral distance / m", 200,
                 0, 20, 100, 0, 10);

    positron_vertex =
        new TH2F("positron_vertex",
                 "positron_vertex_distribution;Longitudinal distance / m;Lateral distance / m", 200,
                 0, 20, 100, 0, 10);

    gamma_vertex = new TH2F(
        "gamma_vertex", "gamma_vertex_distribution;Longitudinal distance / m;Lateral distance / m",
        200, 0, 20, 100, 0, 10);

    electron_spectrum = new TH1F(
        "electron_spectrum", "electron_energy_distribution;log_{10}#frac{Energy}{eV}", 150, 0, 15);
    positron_spectrum = new TH1F(
        "positron_spectrum", "positron_energy_distribution;log_{10}#frac{Energy}{eV}", 150, 0, 15);
    gamma_spectrum = new TH1F("gamma_spectrum",
                              "gamma_energy_distribution;log_{10}#frac{Energy}{eV}", 150, 0, 15);

    electron_temporal =
        new TH1F("electron_temporal", "electron_birth_time;Time / ns", 1000, 0, 100);
    positron_temporal =
        new TH1F("positron_temporal", "positron_birth_time;TIme / ns", 1000, 0, 100);
    gamma_temporal =
        new TH1F("gamma_temporal", "gamma_birth_time;log_{10}(Time / ns)", 1000, 0, 100);

#endif
}
void DMTAnalysisManager::DeleteData()
{
    if (verboseLevel > 0) {
        G4cout << "DMTAnalysisManager::DeleteData" << G4endl;
    }
#ifdef USE_ROOT
    delete electron_vertex;
    delete positron_vertex;
    delete gamma_vertex;
    delete electron_spectrum;
    delete positron_spectrum;
    delete gamma_spectrum;
    delete electron_temporal;
    delete positron_temporal;
    delete gamma_temporal;
#endif
}

G4String DMTAnalysisManager::GetAnalysisFileName(G4int runid)
{
#ifdef USE_MPI
    G4String fileName = pre_name + std::to_string(runid) + "r" + std::to_string(rank) + ".root";
#else
    G4String fileName = pre_name + std::to_string(runid) + ".root";
#endif
    return fileName;
}

void DMTAnalysisManager::BeginOfRunAction(const G4Run *run)
{
    // Open an output file
    G4int runid = run->GetRunID();
    G4String fileName = GetAnalysisFileName(runid);
    // Other supported output types:
    // G4String fileName = "B4.csv";
    // G4String fileName = "B4.hdf5";
    // G4String fileName = "B4.xml";
    // Creating histograms
    CreateData();
    OpenFile(fileName);
}
void DMTAnalysisManager::EndOfRunAction(const G4Run *run)
{
    WriteFile();
    CloseFile();
    DeleteData();
}

void DMTAnalysisManager::Fill(const G4Step *step)
{
    auto secondaries = step->GetSecondaryInCurrentStep();
    auto nos = step->GetNumberOfSecondariesInCurrentStep();
    if (nos <= 0)
        return;

    G4String sec_name;
    G4ThreeVector sec_vertex;
    G4double sec_energy;
    G4double sec_time;

    for (auto &it : *secondaries) {
        sec_name = it->GetParticleDefinition()->GetParticleName();

        // In this experiment, the primary particle should always be shot along z plus and from (0,0,0).
        // It would be greatly helpful for simplifying the computation.
        G4int cls = -1;
        // fill histograms
        if (sec_name == "e-") {
            cls = Electron;
        } else if (sec_name == "e+") {
            cls = Positron;
        } else if (sec_name == "gamma") {
            cls = Gamma;
        }
        if (cls != -1) {
            sec_vertex = it->GetPosition();
            sec_energy = it->GetTotalEnergy();
            sec_time = it->GetGlobalTime();

            Fill(cls, sec_vertex, sec_energy, sec_time);
        }
    }
}

void DMTAnalysisManager::Fill(G4int cls, const G4ThreeVector &vertex, const G4double energy,
                              const G4double time)
{

    if (verboseLevel > 1) {
        G4cout << "DMTAnalysisManager::Fill " << cls << G4endl;
    }
#ifdef USE_ROOT
    auto v = vertex / m;
    auto e = TMath::Log10(energy / eV); // Logarithm of energy/eV to the base 10.
    auto t = time / ns;

    // In this experiment, the primary particle should always be shot along z plus and from (0,0,0).
    // It would be greatly helpful for simplifying the computation.
    G4double lgt = v.dot(G4ThreeVector(0, 0, 1));
    G4double ltr = sqrt(v.mag2() - pow(v.dot(G4ThreeVector(0, 0, 1)), 2));

    if (cls == Electron) {
        G4AutoLock aLock_elec(&root_fill_elec_mutex);
        electron_vertex->Fill(lgt, ltr);
        electron_spectrum->Fill(e);
        electron_temporal->Fill(t);
    } else if (cls == Positron) {
        G4AutoLock aLock_posi(&root_fill_posi_mutex);
        positron_vertex->Fill(lgt, ltr);
        positron_spectrum->Fill(e);
        positron_temporal->Fill(t);
    } else if (cls == Gamma) {
        G4AutoLock aLock_gamm(&root_fill_gamm_mutex);
        gamma_vertex->Fill(lgt, ltr);
        gamma_spectrum->Fill(e);
        gamma_temporal->Fill(t);
    } else {
        G4Exception("DMTAnalysisManager::Fill", "Run1001", FatalException, "class number error.");
    }
#endif
}

void DMTAnalysisManager::Merge(const DMTAnalysisManager *v)
{
#ifdef USE_ROOT
    electron_vertex->Add(v->electron_vertex);
    electron_spectrum->Add(v->electron_spectrum);
    electron_temporal->Add(v->electron_temporal);

    positron_vertex->Add(v->positron_vertex);
    positron_spectrum->Add(v->positron_spectrum);
    positron_temporal->Add(v->positron_temporal);

    gamma_vertex->Add(v->gamma_vertex);
    gamma_spectrum->Add(v->gamma_spectrum);
    gamma_temporal->Add(v->gamma_temporal);
#endif
}
G4bool DMTAnalysisManager::OpenFile(const G4String &fileName)
{
    if (verboseLevel > 0) {
        G4cout << "DMTAnalysisManager::OpenFile " << fileName << G4endl;
    }
#ifdef USE_ROOT
    if (tfile != nullptr && tfile->IsOpen()) {
        G4cout << "Error: another file is opened" << G4endl;
        return false;
    }

    file_name = fileName;
    if (dir_name.empty()) {
        tfile = TFile::Open(file_name.c_str(), "RECREATE");
    } else {
        std::string dfname = dir_name + "/" + file_name; //TODO mkdir in advanced
        tfile = TFile::Open(dfname.c_str(), "RECREATE");
    }

    if (!tfile->IsOpen()) {
        G4cerr << "Failed to open file: " << fileName << G4endl;
        return false;
    }
#endif
    return true;
}
G4bool DMTAnalysisManager::WriteFile()
{
    if (verboseLevel > 0) {
        G4cout << "DMTAnalysisManager::WriteFile" << G4endl;
    }
#ifdef USE_ROOT
    if (tfile == nullptr || !tfile->IsOpen()) {
        return false;
    }
    electron_vertex->Write();
    electron_spectrum->Write();
    electron_temporal->Write();

    positron_vertex->Write();
    positron_spectrum->Write();
    positron_temporal->Write();

    gamma_vertex->Write();
    gamma_spectrum->Write();
    gamma_temporal->Write();
#endif
    return true;
}

G4bool DMTAnalysisManager::CloseFile()
{
#ifdef USE_ROOT
    tfile->Close();
    delete tfile;
    tfile = nullptr;
#endif
    return true;
}

}
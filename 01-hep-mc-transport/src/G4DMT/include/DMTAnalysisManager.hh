#ifndef DMT_ANALYSISMANAGER_HH
#define DMT_ANALYSISMANAGER_HH 1

// class ShowerParticle
// Member: 1.Create 2d histogram for elcetrons, positrons, gamma photons and optical photons. The size is (20m/10cm)*(5m/10cm).
//          2. Create a 1d histogram in logspace for elctrons, positrons, gamma photons. The x axis is energy in logspace from 0 eV to 100TeV. 5 bins for each magnitude.
// Method: 1.To store these plots as a root file.
//          2. Fill methods for each one.
//          3. Merge histogram together from different ShowerParticle objects.
#include "DMTConfig.hh"
#include "G4ThreeVector.hh"
#include <string>
#include <memory>

class G4Step;
#ifdef USE_ROOT
class TH1F;
class TH2F;
class TFile;
#endif

namespace g4dmt {

class DMTAnalysisManager {

  public:
    DMTAnalysisManager();
    virtual ~DMTAnalysisManager();

    // Static methods
    static DMTAnalysisManager *Instance();
    static G4bool IsInstance();

    virtual void SetHistoDirectoryName(const G4String &dirName) { dir_name = dirName; }
    virtual void SetVerboseLevel(G4int v) { verboseLevel = v; }
    virtual void SetRank(G4int r) { rank = r; }

    virtual void CreateData();
    virtual void DeleteData();

    virtual void SetFileNamePrefix(G4String pre) { pre_name = pre; }
    virtual G4String GetAnalysisFileName(G4int runid);

    virtual void Fill(G4int cls, const G4ThreeVector &vertex, const G4double energy,
                      const G4double time);
    virtual void Fill(const G4Step *step);

    virtual void Merge(const DMTAnalysisManager *v);

    virtual G4bool OpenFile(const G4String &fileName);
    virtual G4bool WriteFile();
    virtual G4bool CloseFile();
    enum ehist_name { Electron = 0, Positron, Gamma };

    virtual void BeginOfRunAction(const G4Run *run);
    virtual void EndOfRunAction(const G4Run *run);

  protected:
#ifdef USE_ROOT
    // Electron
    TH2F *electron_vertex;
    TH1F *electron_spectrum;
    TH1F *electron_temporal;
    // Positron
    TH2F *positron_vertex;
    TH1F *positron_spectrum;
    TH1F *positron_temporal;
    // Gamma
    TH2F *gamma_vertex;
    TH1F *gamma_spectrum;
    TH1F *gamma_temporal;
    TFile *tfile = nullptr;
#endif
    G4String file_name;
    G4String dir_name;
    G4String pre_name;
    G4int verboseLevel = 0;
    G4int rank = 0;

  private:
    // Static data members
    inline static DMTAnalysisManager *fgMasterInstance{nullptr};
};

}
#endif
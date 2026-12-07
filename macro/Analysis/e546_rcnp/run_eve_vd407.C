/*#include "TString.h"
#include "AtEventDrawTask.h"
#include "AtEventManager.h"

#include "FairLogger.h"
#include "FairParRootFileIo.h"
#include "FairRunAna.h"
*/

void run_eve_vd407(int runNum = 52){

   //   TString InputDataFile = TString::Format("./vd_check_data/vd4.07_files/run_%04d.root", runNum);
   //   TString InputDataFile = TString::Format("./vd_check_data/for_raw_eve_ana/run_%04d.root", runNum);
   TString InputDataFile = TString::Format("./decode_data/run_%04d.root", runNum);
   //   TString OutputDataFile = TString::Format("./vd_data/display/run_%04d_display.root", runNum);
   TString OutputDataFile = TString::Format("./data2/display/run_%04d_display.root", runNum);
   std::cout << "Opening: " << InputDataFile << std::endl;

   TString dir = getenv("VMCWORKDIR");
   //   TString geoFile = "ATTPC_C4H10_57_7torr_geomanager.root";
   TString geoFile = "rcnp_76matm_e546_geomanager.root";
   //   TString geoFile = "rcnp_129matm_e546_geomanager.root";
   //   TString mapFile = "rcnp_map.xml";
   TString mapFile = "rcnp_map_size.xml";

   TString InputDataPath = InputDataFile;
   TString OutputDataPath = OutputDataFile;
   TString GeoDataPath = dir + "/geometry/" + geoFile;
   TString mapDir = dir + "/scripts/" + mapFile;

   FairRunAna *fRun = new FairRunAna();
   FairRootFileSink *sink = new FairRootFileSink(OutputDataFile);
   FairFileSource *source = new FairFileSource(InputDataFile);
   fRun->SetSource(source);
   fRun->SetSink(sink);
   fRun->SetGeomFile(GeoDataPath);

   FairRuntimeDb *rtdb = fRun->GetRuntimeDb();
   FairParRootFileIo *parIo1 = new FairParRootFileIo();
   // parIo1->open("param.dummy.root");
   rtdb->setFirstInput(parIo1);

   auto fMap = std::make_shared<AtTpcMap>();
   fMap->ParseXMLMap(mapDir.Data());
   AtViewerManager *eveMan = new AtViewerManager(fMap);

   auto tabMain = std::make_unique<AtTabMain>();
   tabMain->SetMultiHit(100); // Set the maximum number of multihits in the visualization

   auto tabBraggCurve = std::make_unique<AtTabBraggCurve>();
   tabBraggCurve->SetMultiHit(100);

   eveMan->AddTab(std::move(tabMain));
   eveMan->AddTab(std::move(tabBraggCurve));

   eveMan->Init();

   std::cout << "Finished init" << std::endl;
   // eveMan->RunEvent(27);
}

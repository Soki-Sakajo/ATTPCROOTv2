#define cRED "\033[1;31m"
#define cYELLOW "\033[1;33m"
#define cNORMAL "\033[0m"
#define cGREEN "\033[1;32m"

bool reduceFunc(AtRawEvent *evt){
  return (evt->GetNumPads() > 0) && evt->IsGood();
}

void unpack_rcnp_76matm(int run_num = 52){

  // Load the library for unpacking and reconstruction
  //  gSystem->Load("libAtRecoMediumnstruction.so");

  TStopwatch timer;
  timer.Start();

  TString fileName = TString::Format("run_%04d", run_num);
  TString mappath = "";
  TString parameterFile = "ATTPC.E546_76matm.par"; // need to check
  TString beampadsfile = "BeamPads_RCNP.csv";
  TString filepath = "./h5_files/";
  TString fileExt = ".h5";
  //  TString outputpath = "./decode_data/";
  //  TString outputpath = "./vd_check_data/";
  //  TString outputpath = "./vd_check_data/for_raw_eve_ana/";
  //TString outputpath = "./vd_check_data/vd4.05_files/";
  //  TString outputpath = "./vd_check_data/vd4.06_files/";
  //  TString outputpath = "./vd_check_data/vd4.07_files/";
  //  TString outputpath = "./vd_check_data/vd4.08_files/";
  TString outputpath = "./mini_hits_line_15/";

  TString inputFile = filepath + fileName + fileExt;
  TString scriptfile = "rcnp_map_size.xml";
  TString dir = getenv("VMCWORKDIR");
  TString mapDir = dir + "/scripts/" + scriptfile;
  TString scriptdir = dir + "/scripts/" + scriptfile;
  TString beampadsdir = dir + "/scripts/" + beampadsfile;
  TString dataDir = dir + "/macro/data/";
  TString geomDir = dir + "/geometry/";
  gSystem->Setenv("GEOMPATH", geomDir.Data());
  TString outputFile = outputpath + fileName + ".root";
  TString loggerFile = dataDir + "ATTPCLog.log";
  TString digiParFile = dir + "/parameters/RCNP/" + parameterFile;
  //  TString geoManFile = dir + "/geometry/ATTPC_C4H10_57_7torr.root";
  TString geoManFile = dir + "/geometry/rcnp_76matm_e546.root";
  //  TString geoManFile = dir + "/geometry/rcnp_129matm_e546.root";

  // set the value for AtFitterTask task.
  //  double density = 1.835e-4; //density of IsoButane at 57.7torr; the same value as media.geo
  double density = 1.7884e-4; //density of IsoButane at 76matm; the same value as media.geo
  //  double density = 3.0406e-4; //density of IsoButane at 129matm; the same value as media.geo

  // Specific paths for three LUT for electric field correction
  TString zlutFile = dir + "/resources/corrections/a1954/zLUT.txt";
  TString radlutFile = dir + "/resources/corrections/a1954/radLUT.txt";
  TString tralutFile = dir + "/resources/corrections/a1954/traLUT.txt";

  FairRunAna *run = new FairRunAna();
  run->SetOutputFile(outputFile);
  run->SetGeomFile(geoManFile);

  // Set the parameter file
  FairRuntimeDb *rtdb = run->GetRuntimeDb();
  FairParAsciiFileIo *parIo1 = new FairParAsciiFileIo();

  std::cout << "Setting par file: " << digiParFile << std::endl;
  parIo1->open(digiParFile.Data(), "in");
  rtdb->setFirstInput(parIo1);
  std::cout << "Getting containers..." << std::endl;
  // We must get the container before initializing a run
  rtdb->getContainer("AtDigiPar");

  auto fAtMapPtr = std::make_shared<AtTpcMap>();
  fAtMapPtr->ParseXMLMap(mapDir.Data());
  fAtMapPtr->GeneratePadPlane();
  //  fAtMapPtr->InhibitBeamPads(beampadsdir); //veto of the pads in beam region

  //auto unpacker = std::make_unique<AtHDFUnpacker>(fAtMapPtr);
  auto unpacker = std::make_unique<AtFRIBLinkedHDFUnpacker>(fAtMapPtr);
  unpacker->SetInputFileName(inputFile.Data());
  unpacker->SetNumberTimestamps(2);
  unpacker->SetBaseLineSubtraction(true);

  auto unpackTask = new AtUnpackTask(std::move(unpacker));
  unpackTask->SetPersistence(false); // true: saving AtRawEvents data. "false" is better for data saving process.

  /*
  auto ICTask = new AtICTask();
  ICTask->SetPersistence(true);
  */
  
  AtFilterSubtraction *filter = new AtFilterSubtraction(fAtMapPtr);
  filter->SetThreshold(50);
  filter->SetIsGood(false);

  AtFilterTask *filterTask = new AtFilterTask(filter);
  filterTask->SetPersistence(false);
  filterTask->SetFilterAux(false);

  auto threshold = 60;

  // auto psa = new AtPSASimple2();
  auto psa = new AtPSAMax();
  psa->SetThreshold(threshold);
  // psa->SetMaxFinder();

  // Create PSA task
  AtPSAtask *psaTask = new AtPSAtask(psa);
  psaTask->SetPersistence(kTRUE);// false
  // psaTask->SetInputBranch("AtRawEventFiltered");
  psaTask->SetOutputBranch("AtEventH");

  auto SCModel = std::make_unique<AtEDistortionModel>();
  SCModel->SetCorrectionMaps(zlutFile.Data(), radlutFile.Data(), tralutFile.Data());
  auto SCTask = new AtSpaceChargeCorrectionTask(std::move(SCModel));
  SCTask->SetInputBranch("AtEventH");

  AtRansacTask *ransacTask = new AtRansacTask();
  ransacTask->SetPersistence(kTRUE);
  ransacTask->SetVerbose(kTRUE);
  ransacTask->SetDistanceThreshold(15.0); //12
  //  ransacTask->SetMinHitsLine(30); //10
  ransacTask->SetMinHitsLine(15); //10
  // in AtRansacTask pattern tyepe set to line: auto patternType = AtPatternType::kLine;
  //1=Homemade Ransac(default); 2=Homemade Mlesac; 3=Homemade Lmeds; //4
  ransacTask->SetAlgorithm(1);
  // SampleMethod{kUniform=0,kChargeWeighted=1,kGaussian=2, kWeightGaussian=3, kWeightedY=4};//2
  ransacTask->SetRanSamMode(5);
  ransacTask->SetChargeThreshold(1); //150
  // ransacTask->SetNumItera(500);

  //Create the AtPatternModification task.
  std::vector<std::unique_ptr<AtPatternModification>> patternModifications;
  auto braggCurveFinder = std::make_unique<AtBraggCurveFinder>();
  braggCurveFinder->SetBinSize(3.0);
  braggCurveFinder->SetNumTracksPerVtx(2); //findvertex parameter, 1: find vertex single line, rather than 1: find vertex multiple lines
  braggCurveFinder->SetNumSmoothingSteps(200);
  patternModifications.push_back(std::move(braggCurveFinder));
  AtPatternModificationTask *patternModTask = new AtPatternModificationTask(std::move(patternModifications));
  //  patternModTask->SetOutputBranch("AtPatternEvent");
  patternModTask->SetPersistence(kTRUE);

  // Create the AtFitterTask task.
  std::vector<std::unique_ptr<AtTools::AtELossModel>> eLossModels;

  std::vector<std::tuple<int, int, int>> materialComponents;
  materialComponents.push_back(std::make_tuple(12, 6, 4));
  materialComponents.push_back(std::make_tuple(1, 1, 10));

  std::unique_ptr<AtTools::AtELossCATIMA> eLossModelC4H10_alpha = std::make_unique<AtTools::AtELossCATIMA>(density, "CATima_C4H10_alpha");
  eLossModelC4H10_alpha->SetMaterial(materialComponents);
  eLossModelC4H10_alpha->SetProjectile(4, 2, 4.00260325413);
  eLossModels.push_back(std::move(eLossModelC4H10_alpha));

  std::unique_ptr<AtTools::AtELossCATIMA> eLossModelC4H10_12C = std::make_unique<AtTools::AtELossCATIMA>(density, "CATima_C4H10_12C");
  eLossModelC4H10_12C->SetMaterial(materialComponents);
  eLossModelC4H10_12C->SetProjectile(12, 6, 12);
  eLossModels.push_back(std::move(eLossModelC4H10_12C));

  std::unique_ptr<EventFit::AtBraggCurveFitter> braggCurveFitter = std::make_unique<EventFit::AtBraggCurveFitter>(std::move(eLossModels));
  braggCurveFitter->SetEstimatedAmplitudeFactor(6000);
  braggCurveFitter->SetEstimatedAmplitudeFactorPrecision(1000);
  braggCurveFitter->SetDistanceThreshold(10);
  braggCurveFitter->Init();

  AtFitterTask *fitterTask = new AtFitterTask(std::move(braggCurveFitter));
  fitterTask->SetPersistence(kTRUE);
  fitterTask->SetInputBranch("AtPatternEventModified");
  fitterTask->SetFitMetadataBranch("AtFitMetadata");

  run->AddTask(unpackTask);
  //  run->AddTask(ICTask);
  //  run->AddTask(filterTask);
  run->AddTask(psaTask);
  run->AddTask(SCTask);
  run->AddTask(ransacTask);
  run->AddTask(patternModTask);
  //  run->AddTask(fitterTask);

  std::cout << "***** Starting Init ******" << std::endl;
  run->Init();
  std::cout << "***** Ending Init ******" << std::endl;

  // Get the number of events and unpack the whole run
  auto numEvents = unpackTask->GetNumEvents();
  //numEvents = 100;
  std::cout << "Unpacking " << numEvents << " events. " << std::endl;

  run->Run(0, numEvents);

  std::cout << std::endl << std::endl;
  std::cout << "Done unpacking events" << std::endl << std::endl;
  std::cout << "- Output file : " << outputFile << std::endl << std::endl;
  // -----   Finish   -------------------------------------------------------
  timer.Stop();
  Double_t rtime = timer.RealTime();
  Double_t ctime = timer.CpuTime();
  cout << endl << endl;
  cout << "Real time " << rtime << " s, CPU time " << ctime << " s" << endl;
  cout << endl;
  // ------------------------------------------------------------------------
}

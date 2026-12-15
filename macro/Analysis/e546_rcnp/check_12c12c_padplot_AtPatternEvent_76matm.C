//#define debug_mode
//#define catima_check

#include <cmath>
#include <utility>
#include <stdexcept>
#include <string>
#include <sstream>
#include <fstream>
#include <vector>
#include "TMath.h"
#include "TFile.h"
#include "TString.h"
#include "TObject.h"
#include "TCanvas.h"
#include "TH2Poly.h"
#include "Math/Point3D.h"

std::vector<Double_t> cal_Ebeam_para(vector<pair<Double_t, Double_t>> lise_data);
Double_t est_Ebeam(std::vector<Double_t> &Ebeam_para, Double_t vertz);
std::vector<Double_t> cal_vertz_para(vector<pair<Double_t, Double_t>> lise_data);
Double_t est_vertz(std::vector<Double_t> &vertz_para, Double_t Ebeam);

void check_12c12c_padplot_AtPatternEvent_76matm(){
   //copy from kine.C 2026/05/06 12:20

   //set timer
   TStopwatch timer;
   timer.Start();

   // set parameters
   Double_t del_phi = 10; // cut value; phi1 - phi2 - 180 deg < del_phi
   Double_t range_phi = del_phi + 5; // for hist range of phi difference
   Double_t dp_rb = 2; // rebin parameter for phi difference
   Double_t phi_rb = 4; // rebin parameter for phi distribution

   // directory (drift velocity)
   Double_t vd_val = 4.07;

   // files.
   //   std::vector runNums = {52};
   //   std::vector runNums = {50,51,52,53,54,55,56,57,58};

   // evt file run
   std::vector runNums = {
      28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,47,50,
      51,52,53,54,55,56,57,58,62,63,64,66,67,68,69,70,71,75,76,77,
      78,79,80,81,82,83,84,85,86,87,88,90,91,92,95,107,108,109,110,111,
      112
   };
   /*
   */

   /*
   // all run
   std::vector runNums = {
      28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,47,50,
      51,52,53,54,55,56,57,58,62,63,64,66,67,68,69,70,71,75,76,77,
      78,79,80,81,82,83,84,85,86,87,88,89,90,91,92,95,96,97,98,99,
      100,101,102,103,104,105,106,107,108,109,110,111,112
   };
   */

   Int_t run_start = runNums.front();
   Int_t run_end = runNums.back();
   Double_t r = 0;
   std::vector<Double_t> Ebeam_para(0);
   std::vector<Double_t> vertz_para(0);

   TString f_Re = TString::Format("data2/c12_12c12c/check_padplot_results_AtPatternEvent_76matm_run%d-run%d_vd%.2f.root", run_start, run_end, vd_val);
   TFile * Results = new TFile(f_Re,"recreate");

   FairRunAna *run = new FairRunAna(); // Forcing a dummy run
#ifdef debug_mode
   // Debug: Check working directory and file existence
   std::cout << "DEBUG: Current working directory: " << gSystem->pwd() << std::endl;
   std::cout << "DEBUG: Checking kinematic files..." << std::endl;
   std::string testFile = "./two-body_kine_files/kine_12c12c_gsex_4.44_60.7.txt";
   if (gSystem->AccessPathName(testFile.c_str(), kFileExists)) {
      std::cout << "ERROR: File NOT found: " << testFile << std::endl;
   } else {
      std::cout << "OK: File found: " << testFile << std::endl;
   }
#endif

   // AtMap to check if a hit belong to a big pad or small pad.
   TString scriptfile = "rcnp_map_size.xml";
   TString dir = getenv("VMCWORKDIR");
   TString mapDir = dir + "/scripts/" + scriptfile;
   AtTpcMap *map = new AtTpcMap();
   map->ParseXMLMap(mapDir.Data());
   map->GeneratePadPlane();

   auto makePad = [&](const char *name) {
      auto *h = map->GetPadPlane();
      h->SetName(name);
      h->SetDirectory(Results);
      h->SetStats(false);
      h->SetTitle(";x [mm];y [mm];Total charge");
      return h;
   };
   auto *pad_blank = makePad("pad_blank");
   auto *pad_12c12c = makePad("pad_12c12c");
   auto *pad_12c12c_ver = makePad("pad_12c12c_ver");
   auto *pad_gsgs = makePad("pad_gsgs");
   auto *pad_gsgs_cm90 = makePad("pad_gsgs_cm90");

   // Punch through filter.
   double punchThroughThreshold = 20;
   AtTools::AtPunchThroughChecker punchThroughChecker = AtTools::AtPunchThroughChecker();
   punchThroughChecker.SetDistanceThreshold(punchThroughThreshold);

   // ELoss model for kinetic energy estimations.
   // ... ATTPC
   double density = 1.7884e-4; // 76 matm
   //   double density = 3.0406e-4; // 129 matm
   std::vector<std::tuple<int, int, int>> materialComponents;
   materialComponents.push_back(std::make_tuple(12, 6, 4));
   materialComponents.push_back(std::make_tuple(1, 1, 10));

   std::unique_ptr<AtTools::AtELossCATIMA> eLossModelC4H10_p = std::make_unique<AtTools::AtELossCATIMA>(density, "CATima_C4H10_p");
   eLossModelC4H10_p->SetMaterial(materialComponents);
   eLossModelC4H10_p->SetProjectile(1, 1, 1.007825031898);
   //   eLossModels.push_back(std::move(eLossModelC4H10_p));
   //   eLossModelC4H10_p->SetPDGCode("1000010010");

   std::unique_ptr<AtTools::AtELossCATIMA> eLossModelC4H10_alpha = std::make_unique<AtTools::AtELossCATIMA>(density, "CATima_C4H10_alpha");
   eLossModelC4H10_alpha->SetMaterial(materialComponents);
   eLossModelC4H10_alpha->SetProjectile(4, 2, 4.00260325413);
   //   eLossModels.push_back(std::move(eLossModelC4H10_alpha));
   //   eLossModelC4H10_alpha->SetPDGCode("1000010010");

   std::unique_ptr<AtTools::AtELossCATIMA> eLossModelC4H10_12C = std::make_unique<AtTools::AtELossCATIMA>(density, "CATima_C4H10_12C");
   eLossModelC4H10_12C->SetMaterial(materialComponents);
   eLossModelC4H10_12C->SetProjectile(12, 6, 12);
   //   eLossModels.push_back(std::move(eLossModelC4H10_12C));
   //   eLossModelC4H10_12C->SetPDGCode("1000120060");

   //For warming up CATIMA calculations.
   const Double_t warmupRangeP = eLossModelC4H10_p->GetRange(0.1);
   const Double_t warmupRangeAlpha = eLossModelC4H10_alpha->GetRange(0.1);
   const Double_t warmupRange12C = eLossModelC4H10_12C->GetRange(0.1);

   if (!std::isfinite(warmupRangeP) || !std::isfinite(warmupRangeAlpha) || !std::isfinite(warmupRange12C)) {
      throw std::runtime_error( "Failed to initialize CATIMA energy-loss tables");
   }

#ifdef catima_check
   std::cout << "Catima check... After definition. " << std::flush;
   r = eLossModelC4H10_12C->GetRange(0.1);
   std::cout << " range = " << r << ", density = " << eLossModelC4H10_12C->GetDensity()
            << ", A = " << eLossModelC4H10_12C->GetAtomicMassNumber() << ", Z = " << eLossModelC4H10_12C->GetChargeNumber()
            << ", mass = " << eLossModelC4H10_12C->GetMassAmu() << ", dEdx = " << eLossModelC4H10_12C->GetdEdx(0.1) << std::endl;
   /*
   std::cout << std::endl << std::endl;
   std::cout << "DEBUG: Checking catima calculations for C4H10_12C." << std::endl;
   for (double e : {0.05, 0.1, 0.5, 1.0, 5.0, 10.0, 50.0}) {
      const double r = eLossModelC4H10_12C->GetRange(e);
      std::cout << "E = " << e << " range = " << r << " finite = " << std::isfinite(r) << std::endl;
   }
   */
#endif

   // Cut files.
   gROOT->ProcessLine(".x ./cut_files/charge_range_12c.C");
   TCutG *cut12c = (TCutG*) gROOT->FindObject("charge_range_12c");

   gROOT->ProcessLine(".x ./cut_files/theta_theta_12c_gs-gs.C");
   TCutG *theta_gsgs = (TCutG*) gROOT->FindObject("theta_theta_gs-gs");

   gROOT->ProcessLine(".x ./cut_files/theta_theta_12c_gs-ex.C");
   TCutG *theta_gsex = (TCutG*) gROOT->FindObject("theta_theta_gs-ex");

   gROOT->ProcessLine(".x ./cut_files/theta_theta_12c_ex-ex.C");
   TCutG *theta_exex = (TCutG*) gROOT->FindObject("theta_theta_ex-ex");

   //  69.5 MeV injection energy to ATTPC
   vector<pair<Double_t, Double_t>> lise_data={
         {0, 69.500}, {50, 66.899}, {100, 64.228}, {150, 61.468}, {200, 58.618}, {250, 55.662}, {300, 52.594},
         {350, 49.391},{400, 46.046},{450, 42.514}, {500, 38.797}, {550, 34.822},{600, 30.545}, {650, 25.892},
         {700, 20.728}, {750, 14.821}, {800, 7.705}, {840, 0.723}, {848, 0.028}
   };

   Ebeam_para = cal_Ebeam_para(lise_data);
   TF1 *f_Ebeam = new TF1("f_Ebeam", "[0]+[1]*x+[2]*x^2+[3]*x^3+[4]*x^4+[5]*x^5", 0, 1000);
   f_Ebeam->SetParameters(Ebeam_para[0], Ebeam_para[1], Ebeam_para[2], Ebeam_para[3], Ebeam_para[4], Ebeam_para[5]);

   vertz_para = cal_vertz_para(lise_data);
   TF1 *f_vertz = new TF1("f_vertz", "[1]+[2]*([0]-x)+[3]*([0]-x)^2+[4]*([0]-x)^3+[5]*([0]-x)^4+[6]*([0]-x)^5", 0, 1000);
   f_vertz->SetParameters(vertz_para[0], vertz_para[1], vertz_para[2], vertz_para[3], vertz_para[4], vertz_para[5], vertz_para[6]);

   // Characteristic definitions
   bool tracks_vertex = false;
   bool alpha_tracks = false;
   bool proton_tracks = false;
   Int_t nruns = 1;
   Int_t nevents = 0;
   Int_t narray = 10;
   Int_t ntrack = 0;
   Int_t itrack = 0;
   Int_t nalpha = 0;
   Int_t nproton = 0;
   Int_t nbragg = 0;
   Int_t nbrain = 0;
   Int_t nbrano = 0;
   Int_t vindex = 0;
   Int_t n_bragg_true = 0;
   Int_t n_bragg_false = 0;
   Int_t n_12c12c = 0;
   Int_t n_no_vertex = 0;
   Int_t n_ver_z_01 = 0;
   Double_t rad = -100;
   Double_t r_tem = 0;
   Double_t r_max = 0;
   Double_t r_tri = 300;
   Double_t r_tri_12c = 300;
   Double_t max_r_max = 0;
   Double_t max_r_max_12c = 0;
   Double_t track_lastx = 0;
   Double_t track_lasty = 0;
   Double_t track_lastz = 0;
   Double_t vtx = 0;
   Double_t vty = 0;
   Double_t vtz = 0;
   Double_t Ebeam = 0;
   Double_t Ebeam_cm = 0;
   Double_t SumkineE = 0;
   Double_t DeltaE = 0;
   Double_t dif_phi = 0;
   Double_t ave_phi = 0;
   Double_t track_theta[narray];
   Double_t track_phi[narray];
   Double_t track_range[narray];
   Double_t track_charge[narray];
   Double_t track_r[narray];
   Double_t track_dedx[narray];
   Double_t track_KinE[narray];
   Double_t vertx[narray];
   Double_t verty[narray];
   Double_t vertz[narray];
   Double_t vertex_theta[narray];
   Double_t vertex_phi[narray];
   Double_t vertex_range[narray];
   Double_t vertex_KinE[narray];
   ROOT::Math::XYZPoint vertexPoint(0, 0, 0);
   ROOT::Math::XYZPoint vertexPoint2(0, 0, 0);
   std::vector<Int_t> track6(0);
   std::vector<Int_t> peak1(0);
   std::vector<Int_t> peak2(0);
   std::vector<Int_t> peak3(0);
   std::vector<Double_t> v_distance(0);
   std::vector<ROOT::Math::XYZPoint> v_lastPoint{};
   std::vector<std::vector<Int_t>> track2_ver0(2, std::vector<Int_t>(0));
   std::vector<std::vector<Int_t>> vertex_z_01(2, std::vector<Int_t>(0));

   // Histogram definitions.
   // ... TH1 hist for checking something.

   // ... ATTPC PID
   
   // ... .. using dEdx

   // ... kinematics 

   // ... angle correlations

   // ... .. theta distribution

   // ... .. theta vs theta

   // ... .. phi distribution

   // ... .. average of phi

   // ... .. phi differences

   // ... .. phi vs phi

   // ... vertex of tracks

   //kinetic energy

   // ... Beam energy estimation

   // ... reaction energy

   // ... Excitation energy 

   // ... others ...

   // ... index hist.

#ifdef catima_check
   std::cout << "Catima check... Before loop of run. " << std::flush;
   r = eLossModelC4H10_12C->GetRange(0.1);
   std::cout << " range = " << r << ", density = " << eLossModelC4H10_12C->GetDensity()
            << ", A = " << eLossModelC4H10_12C->GetAtomicMassNumber() << ", Z = " << eLossModelC4H10_12C->GetChargeNumber()
            << ", mass = " << eLossModelC4H10_12C->GetMassAmu() << ", dEdx = " << eLossModelC4H10_12C->GetdEdx(0.1) << std::endl;
#endif

   std::cout << std::endl;
   std::cout << "Directory of unpacked files: decode_data " << std::endl;
   for (int runNum: runNums) {
      // Open the digitalization file and get the TTree.
      //      TString unpackFileName = TString::Format("./vd_check_data/run_%04d.root", runNum);
      //      TString unpackFileName = TString::Format("./vd_check_data/vd%.2f_files/run_%04d.root", vd_val, runNum);
      TString unpackFileName = TString::Format("./decode_data/run_%04d.root", runNum);
      TFile *unpackFile = new TFile(unpackFileName, "READ");
      TTree *unpackTree = (TTree *)unpackFile->Get("cbmsim");
      int nUnpackEvents = unpackTree->GetEntries();
      //      std::cout << "Number of unpacked events in run " << runNum << ": " << nUnpackEvents << std::endl;
      std::cout << "Reading files: " << nruns << "/" << runNums.size() << "; run: " << runNum
                  << ", events: " << nUnpackEvents << std::string(50, ' ') << "\r" << std::flush;
      int nEventsWith2Tracks = 0;
      // Creare the TTreeReader to read the AtTrackingEvents and simulation.
      TTreeReader unpackReader("cbmsim", unpackFile);
      //      TTreeReaderValue<TClonesArray> patternArray(unpackReader, "AtPatternEvent");
      TTreeReaderValue<TClonesArray> patternArray(unpackReader, "AtPatternEventModified");

      // Loop over events.
#ifdef catima_check
      std::cout << "Catima check... Before loop of event. " << std::flush;
      r = eLossModelC4H10_12C->GetRange(0.1);
      std::cout << " range = " << r << ", density = " << eLossModelC4H10_12C->GetDensity()
               << ", A = " << eLossModelC4H10_12C->GetAtomicMassNumber() << ", Z = " << eLossModelC4H10_12C->GetChargeNumber()
               << ", mass = " << eLossModelC4H10_12C->GetMassAmu() << ", dEdx = " << eLossModelC4H10_12C->GetdEdx(0.1) << std::endl;
#endif

      for (int i = 0; i < nUnpackEvents; i++) {
         unpackReader.Next();
         // First, we obtain some rough kinematics just by using the AtPatternEvent.
         AtPatternEvent *patternEvent = (AtPatternEvent *)patternArray->At(0);
         if (!patternEvent){continue;}

         auto &tracks = patternEvent->GetTrackCand();
         ntrack = tracks.size();
         std::vector<bool> track_braggd(ntrack, false);
         std::vector<bool> track_12c(ntrack, false);
         std::vector<bool> track_alpha(ntrack, false);
         std::vector<bool> track_proton(ntrack, false);
         tracks_vertex = false;
         alpha_tracks = false;
         proton_tracks = false;
         rad = 0;
         r_max = 0;
         r_tem = 0;
         itrack = 0;
         nbragg = 0;
         nbrain = 0;
         nbrano = 0;
         vindex = 0;
         n_bragg_true = 0;
         n_bragg_false = 0;
         nalpha = 0;
         nproton = 0;
         vtx = 0;
         vty = 0;
         vtz = 0;
         SumkineE = 0;
         DeltaE = 0;
         for (Int_t i = 0; i < narray; i ++){
            vertex_theta[i] = 0;
            vertex_phi[i] = 0;
            vertex_range[i] = 0;
            vertex_KinE[i] = 0;
         }
         vertexPoint.SetXYZ(0, 0, 0);
         vertexPoint2.SetXYZ(0, 0, 0);
         v_distance.clear();
         v_lastPoint.clear();

         if (ntrack == 6){
            track6.push_back(i);
         }
         if (ntrack > narray){
            std::cout << "Warning: Too many tracks. (narray = " << narray << "), run: " << runNum << ", event: " << i 
                        << ", ntrack: " << ntrack << std::endl;
         }
         //         int maxTrackNum{4};
         //         if (tracks.size() > maxTrackNum) continue;
         //         if (tracks.size() == 2) nEventsWith2Tracks++;
         int trackIndex = 0;
         double thetaLABArray[2] = {0.0,0.0};
         double estimatedKineEArray[2] = {0.0,0.0};

#ifdef catima_check
         std::cout << "Catima check... Before loop of track. " << std::flush;
         r = eLossModelC4H10_12C->GetRange(0.1);
         std::cout << " range = " << r << ", density = " << eLossModelC4H10_12C->GetDensity()
                  << ", A = " << eLossModelC4H10_12C->GetAtomicMassNumber() << ", Z = " << eLossModelC4H10_12C->GetChargeNumber()
                  << ", mass = " << eLossModelC4H10_12C->GetMassAmu() << ", dEdx = " << eLossModelC4H10_12C->GetdEdx(0.1) << std::endl;
#endif

         // Iterate over AtTracks and extract their kinematics.
         for (auto &track: tracks) {
            bool isPunchThrough = punchThroughChecker.IsPunchThrough(&track);
            // if (isPunchThrough) continue;
            double smallPadCharge{};
            double bigPadCharge{};
            double rangeInSmallPads{};
            auto *pattern = track.GetPattern();
            auto firstPoint = track.GetFirstPoint();
            auto lastPoint = track.GetLastPoint();
            auto pseudoVertex = pattern->ClosestPointOnPattern(firstPoint);
            auto braggCurvePairs = track.GetBraggCurveValues();
            auto &hits = track.GetHitArray();
            auto braggCurve = track.GetBraggCurve();
            if (braggCurve.RangeValues.size() > 0){
               track_braggd[itrack] = true;
               //               std::cout << "test! run:" << runNum << ", event:"<< i << ", track:" << itrack << ", check_bragg == true !!"<< std::endl;
            }

            v_lastPoint.push_back(lastPoint);
            track_range[itrack] = pattern->DistanceAlongPattern(lastPoint, firstPoint);
            track_charge[itrack] = track.GetGeoQEnergy();
            //            track_theta[itrack] = 180 - track.GetGeoTheta() * 180 / TMath::Pi();
            track_theta[itrack] = track.GetGeoTheta() * 180 / TMath::Pi();
            track_phi[itrack] = track.GetGeoPhi() * 180 / TMath::Pi();

            track_lastx = lastPoint.X();
            track_lasty = lastPoint.Y();
            track_lastz = lastPoint.Z();
            rad = TMath::Sqrt(track_lastx * track_lastx + track_lasty * track_lasty);

            if (track_braggd[itrack]){
               vertx[itrack] = braggCurve.vertexX;
               verty[itrack] = braggCurve.vertexY;
               vertz[itrack] = 1000.0 - braggCurve.vertexZ;
               if (abs(vertx[itrack]) < 1e-6 && abs(verty[itrack]) < 1e-6 && abs(vertz[itrack] + 999 ) < 1e-6 ){
                  nbrain ++;
                  std::cout << " Something wrong with vertex! run:" << runNum << ", event;" << i << ", itracks:" << itrack 
                        << ", vetex: (" << vertx[itrack] << ", " << verty[itrack] << ", " << vertz[itrack] << ")"  << std::endl;
               }
               if (abs(vtx) < 1e-6 && abs(vty) < 1e-6 && abs(vtz) < 1e-6){
                  nbragg ++;
                  vtx = vertx[itrack];
                  vty = verty[itrack];
                  vtz = vertz[itrack];
                  vertexPoint.SetXYZ(vtx, vty, 1000.0 - vtz);
               }
               else if (abs(vertx[itrack] - vtx) < 1e-6 && abs(verty[itrack] - vty) < 1e-6 && abs(vertz[itrack] - vtz) < 1e-6){
                  nbragg ++;
               }
               else {
                  std::cout << std::endl;
                  std::cout << " Multiple vertices in one run! run:" << runNum << ", event;" << i << ", track:" << itrack << std::endl;
               }
               /*
               if (ntrack > 3){
                  std::cout << "test! run:" << runNum << ", event:"<< i << ", track:" << itrack 
                  << ", vertex: (" << vertx[itrack] <<",  " << verty[itrack] << ", " << vertz[itrack] << " )"<< std::endl;
               }
               */
            }
            else {
               nbrano ++;
               //               std::cout << "test! check_bragg == false !!"<< std::endl;
            }

            for (auto &hit: hits) {
               auto pos = hit->GetPosition();
               int padNum = hit->GetPadNum();
               int sizeID = map->GetPadSize(padNum);
               if (sizeID == 1) {
                  bigPadCharge += hit->GetCharge();
                  continue;
               }
               smallPadCharge += hit->GetCharge();
               double currentRangeInSmallPads = pattern->DistanceAlongPattern(hit->GetPosition(), firstPoint);
               if (currentRangeInSmallPads > rangeInSmallPads){
                  rangeInSmallPads = currentRangeInSmallPads;
               }
            }
            if (rad > r_tem){
               r_tem = rad;
            }
            track_r[itrack] = r_tem;
            if (track_r[itrack] > r_max){
               r_max = track_r[itrack];
            }

            track_dedx[itrack] = smallPadCharge / rangeInSmallPads;
            double rangeInBigPads = track_range[itrack] - rangeInSmallPads;
            bool reachedBigPads = true;
            if (rangeInBigPads / track_range[itrack] < 0.05){
               reachedBigPads = false;
            }
            //            double estimatedKinE{0.1};
            track_KinE[itrack] = 0.1;

#ifdef catima_check
            std::cout << "Catima check... Before calculation. " << std::flush;
            r = eLossModelC4H10_12C->GetRange(0.1);
            std::cout << " range = " << r << ", density = " << eLossModelC4H10_12C->GetDensity()
                     << ", A = " << eLossModelC4H10_12C->GetAtomicMassNumber() << ", Z = " << eLossModelC4H10_12C->GetChargeNumber()
                     << ", mass = " << eLossModelC4H10_12C->GetMassAmu() << ", dEdx = " << eLossModelC4H10_12C->GetdEdx(0.1) << std::endl;
#endif

            if (cut12c->IsInside(track_range[itrack], track_charge[itrack])){
#if defined (debug_mode) || defined (catima_check)
               const double measuredRange = track_range[itrack];
               const double modelRange = eLossModelC4H10_12C->GetRange(track_KinE[itrack]);
               std::cout <<  "Catima check. run:" << runNum << ", event:" << i << ", ntrack = " << ntrack << " itrack = " << itrack
                           << " measuredRange = " << measuredRange << " E = " << track_KinE[itrack] << " modelRange=" << modelRange
                           << " punchThrough=" << isPunchThrough << " first=(" << firstPoint.X() << "," << firstPoint.Y() << "," << firstPoint.Z()
                           << ") last=(" << lastPoint.X() << "," << lastPoint.Y() << "," << lastPoint.Z() << ")" << std::endl;
#endif
               while (eLossModelC4H10_12C->GetRange(track_KinE[itrack]) < track_range[itrack]){
                  track_KinE[itrack] += 0.01;
               }
            }
            else {
               track_KinE[itrack] = -1;
            }
            itrack ++;
         }

         // check bragg curve
         n_bragg_true = std::count(track_braggd.begin(), track_braggd.end(), true);
         n_bragg_false = std::count(track_braggd.begin(), track_braggd.end(), false);

         if (ntrack != nbragg + nbrain + nbrano){
            std::cout << " Something wrong with vertex! run:" << runNum << ", event;" << i << ", ntracks:" << ntrack 
                     << ", nbragg:" << nbragg << ", nbrain:" << nbrain << ", nbrano:" << nbrano << std::endl;
         }
         if (nbragg != n_bragg_true){
            std::cout << " Something wrong with vertex! run:" << runNum << ", event;" << i << ", ntracks:" << ntrack 
                     << ", nbragg:" << nbragg << ", nbrain:" << nbrain << ", nbrano:" << nbrano << std::endl;
         }

         if (ntrack == n_bragg_true){
            // all true
            tracks_vertex = true;
         }
         else if (ntrack == n_bragg_false){
            // all false
         }
         else {
            // mixed
            tracks_vertex = true;
         }
         if (tracks_vertex){
            itrack = 0;
            for(auto &track: tracks){
               auto *pattern = track.GetPattern();
               auto lastPoint = track.GetLastPoint();
               auto direvertra = lastPoint - vertexPoint;
               vertex_range[itrack] = pattern->DistanceAlongPattern(lastPoint, vertexPoint);
               vertex_theta[itrack] = 180 - direvertra.Theta() * 180 / TMath::Pi();
               vertex_phi[itrack] = direvertra.Phi() * 180 / TMath::Pi();
               vertex_KinE[itrack] = 0.1;
               if (cut12c->IsInside(track_range[itrack], track_charge[itrack])){
                  const Double_t warmupRange12C_2 = eLossModelC4H10_12C->GetRange(0.1);
                  if (abs(warmupRange12C - warmupRange12C_2) > 1e-6){
                     std::cout << "Something worng with warmupRange12C. run: " << runNum << ", event: " << i
                              << ", itrack: " << itrack << ", warmupRange12C: " << warmupRange12C
                              << ", warmupRange12C_2: " << warmupRange12C_2 << ", distance: "
                              << abs(warmupRange12C - warmupRange12C_2) << std::endl;
                  }
                  while (eLossModelC4H10_12C->GetRange(vertex_KinE[itrack]) < vertex_range[itrack]){
                     vertex_KinE[itrack] += 0.01;
                  }
               }
               else {
                  vertex_KinE[itrack] = -1.0;
               }
               itrack ++;
            }
            if (ntrack != itrack){
               std::cout << " Something wrong with kineE calculation by using vertex!" << std::endl;
               std::cout << "  run:" << runNum << ", event;" << i << ", ntracks:" << ntrack << ", itrack:" << itrack << std::endl;
            }
         }
         auto fillPad = [&tracks, patternEvent](TH2Poly *h){
            auto fillHits = [&](const auto &hits){
               for (const auto &hit: hits){
                  if (!hit){
                     continue;
                  }
                  const auto &p = hit->GetPosition();
                  h->Fill(p.X(), p.Y(), hit->GetCharge());
               }
            };
            // for tracks
            for (const auto &track: tracks){
               fillHits(track.GetHitArray());
            }
            // for noise
            fillHits(patternEvent->GetNoiseHits());
         };
         if (abs(abs(track_phi[0] - track_phi[1]) - 180) < del_phi){
            // pid
            for (Int_t k = 0; k < ntrack; k++){
               if (cut12c->IsInside(track_range[k], track_charge[k])) {
                  //                  std::cout << "event num:" << i << ", tracks: " << ntrack << ", track: "<< k << ", particle: 12c " << std::endl;
                  track_12c[k]=true;
               }
            }
            // fill to histograms
            if (ntrack == 2){
               if (track_12c[0] && track_12c[1]){
                  fillPad(pad_12c12c);
                  n_12c12c ++;
                  if (tracks_vertex){
                     Ebeam = est_Ebeam(Ebeam_para, vtz);
                     SumkineE = vertex_KinE[0] + vertex_KinE[1];
                     DeltaE = Ebeam - SumkineE;
                     fillPad(pad_12c12c_ver);
                  }
                  if (DeltaE > -2.0 && DeltaE <= 2.25){
                     if (tracks_vertex){
                        fillPad(pad_gsgs);
                        /*
                        if ((track_theta[0] > 23 && track_theta[0] < 27) || (track_theta[1] > 23 && track_theta[1] < 27)){
                        }
                        if ((track_theta[0] > 28 && track_theta[0] < 32) || (track_theta[1] > 28 && track_theta[1] < 32)){
                        }
                        if ((track_theta[0] > 33 && track_theta[0] < 37) || (track_theta[1] > 33 && track_theta[1] < 37)){
                        }
                        if ((track_theta[0] > 38 && track_theta[0] < 42) || (track_theta[1] > 38 && track_theta[1] < 42)){
                        }
                        */
                        if ((track_theta[0] > 43 && track_theta[0] < 47) || (track_theta[1] > 43 && track_theta[1] < 47)){
                           fillPad(pad_gsgs_cm90);
                        }
                     }
                  } 
                  else if (DeltaE > 2.25 && DeltaE <= 7.00){
                     //gsex
                     if (tracks_vertex){
                     }
                  }
                  else if (DeltaE > 7.00 && DeltaE < 13.00){
                     //exex
                     if (tracks_vertex){
                     }
                  }
               }
            }
         }
         if (i%500==0){
            std::cout << "Reading files: " << nruns << "/" << runNums.size() << "; run: " << runNum << ", events: " << nUnpackEvents 
                        << ". Filling data: " << 100*i/nUnpackEvents << " %!" << std::string(10, ' ') << "\r" << std::flush;
         }
         nevents ++;
      }
      //      std::cout << "  Filled data: 100 %!, " << nUnpackEvents << " events" << std::endl;
      //      std::cout << "Number of 2 tracks events in run" << runNum << ":" << nEventsWith2Tracks << std::endl;
      // Close files.
      unpackFile->Close();
      std::cout << "Reading files: " << nruns << "/" << runNums.size() << "; run: " << runNum << ", events: " << nUnpackEvents 
                  << ". Filling data: 100 %!" << std::string(10, ' ') << "\r" << std::flush;
      nruns ++;
   }

   std::cout << "Finished read data. Starting drawing histograms." << std::string(30, ' ') << std::endl;
   // Draw histograms in TCanvas.
   //  Reset canvas c0
   if (gROOT->FindObject("c0")){
      delete gROOT->FindObject("c0");
   }
   //  Reset canvas c1
   if (gROOT->FindObject("c1")){
      delete gROOT->FindObject("c1");
   }

   TCanvas *c0=new TCanvas("c0","c0",1250,1000);
   c0->cd();
   c0->SetLeftMargin(0.15);
   c0->SetRightMargin(0.23);
   c0->SetTopMargin(0.08);
   c0->SetBottomMargin(0.13);
   pad_blank->SetDirectory(0);
   pad_blank->SetStats(0);
   pad_blank->SetTitle("blank padplot");
   pad_blank->GetYaxis()->SetTitle("y [mm]");
   pad_blank->GetZaxis()->SetTitle("charge");
   //   pad_blank->SetMinimum(0);
   //   pad_blank->SetMaximum(3e4);
   pad_blank->Draw("colz");
   /*
   pad_blank->GetXaxis()->SetLabelSize(0.06);
   pad_blank->GetYaxis()->SetLabelSize(0.06);
   pad_blank->GetZaxis()->SetLabelSize(0.06);
   pad_blank->GetXaxis()->SetTitleSize(0.06);
   pad_blank->GetYaxis()->SetTitleSize(0.06);
   pad_blank->GetYaxis()->SetTitleOffset(1.2);
   pad_blank->GetZaxis()->SetTitleSize(0.06);
   pad_blank->GetZaxis()->SetTitleOffset(1.6);
   gStyle->SetOptTitle(0);
   */
   gPad->Update();

   TCanvas *c1=new TCanvas("c1","c1",1250,1000);
   c1->cd();
   c1->SetLeftMargin(0.15);
   c1->SetRightMargin(0.23);
   c1->SetTopMargin(0.08);
   c1->SetBottomMargin(0.13);
   pad_12c12c->SetDirectory(0);
   pad_12c12c->SetStats(0);
   pad_12c12c->SetTitle("All padplot in 12c12c");
   pad_12c12c->GetXaxis()->SetTitle("x [mm]");
   pad_12c12c->GetYaxis()->SetTitle("y [mm]");
   pad_12c12c->GetZaxis()->SetTitle("charge");
   gPad->SetLogz();
   //   pad_12c12c->SetMinimum(1);
   pad_12c12c->SetMinimum(1e3);
   //   pad_12c12c->SetMinimum(1e4);
   pad_12c12c->SetMaximum(1e7);
   //   pad_12c12c->SetMaximum(5e6);
   pad_12c12c->Draw("colz0");
   /*
   pad_12c12c->GetXaxis()->SetLabelSize(0.06);
   pad_12c12c->GetYaxis()->SetLabelSize(0.06);
   pad_12c12c->GetZaxis()->SetLabelSize(0.06);
   pad_12c12c->GetXaxis()->SetTitleSize(0.06);
   pad_12c12c->GetYaxis()->SetTitleSize(0.06);
   pad_12c12c->GetYaxis()->SetTitleOffset(1.2);
   pad_12c12c->GetZaxis()->SetTitleSize(0.06);
   pad_12c12c->GetZaxis()->SetTitleOffset(1.6);
   gStyle->SetOptTitle(0);
   */
   gPad->Update();

   TCanvas *c2=new TCanvas("c2","c2",1250,1000);
   c2->cd();
   c2->SetLeftMargin(0.15);
   c2->SetRightMargin(0.23);
   c2->SetTopMargin(0.08);
   c2->SetBottomMargin(0.13);
   pad_12c12c_ver->SetDirectory(0);
   pad_12c12c_ver->SetStats(0);
   pad_12c12c_ver->SetTitle("All padplot in 12c12c vertex == true");
   pad_12c12c_ver->GetXaxis()->SetTitle("x [mm]");
   pad_12c12c_ver->GetYaxis()->SetTitle("y [mm]");
   pad_12c12c_ver->GetZaxis()->SetTitle("charge");
   gPad->SetLogz();
   //   pad_12c12c_ver->SetMinimum(1);
   pad_12c12c_ver->SetMinimum(1e3);
   //   pad_12c12c_ver->SetMinimum(1e4);
   pad_12c12c_ver->SetMaximum(1e7);
   //   pad_12c12c_ver->SetMaximum(5e6);
   pad_12c12c_ver->Draw("colz0");
   /*
   pad_12c12c_ver->GetXaxis()->SetLabelSize(0.06);
   pad_12c12c_ver->GetYaxis()->SetLabelSize(0.06);
   pad_12c12c_ver->GetZaxis()->SetLabelSize(0.06);
   pad_12c12c_ver->GetXaxis()->SetTitleSize(0.06);
   pad_12c12c_ver->GetYaxis()->SetTitleSize(0.06);
   pad_12c12c_ver->GetYaxis()->SetTitleOffset(1.2);
   pad_12c12c_ver->GetZaxis()->SetTitleSize(0.06);
   pad_12c12c_ver->GetZaxis()->SetTitleOffset(1.6);
   gStyle->SetOptTitle(0);
   */
   gPad->Update();

   TCanvas *c3=new TCanvas("c3","c3",1250,1000);
   c3->cd();
   c3->SetLeftMargin(0.15);
   c3->SetRightMargin(0.23);
   c3->SetTopMargin(0.08);
   c3->SetBottomMargin(0.13);
   pad_gsgs->SetDirectory(0);
   pad_gsgs->SetStats(0);
   pad_gsgs->SetTitle("All padplot in gsgs");
   pad_gsgs->GetXaxis()->SetTitle("x [mm]");
   pad_gsgs->GetYaxis()->SetTitle("y [mm]");
   pad_gsgs->GetZaxis()->SetTitle("charge");
   gPad->SetLogz();
   //   pad_gsgs->SetMinimum(1);
   pad_gsgs->SetMinimum(1e3);
   //   pad_gsgs->SetMinimum(1e4);
   pad_gsgs->SetMaximum(1e7);
   //   pad_gsgs->SetMaximum(5e6);
   pad_gsgs->Draw("colz0");
   /*
   pad_gsgs->GetXaxis()->SetLabelSize(0.06);
   pad_gsgs->GetYaxis()->SetLabelSize(0.06);
   pad_gsgs->GetZaxis()->SetLabelSize(0.06);
   pad_gsgs->GetXaxis()->SetTitleSize(0.06);
   pad_gsgs->GetYaxis()->SetTitleSize(0.06);
   pad_gsgs->GetYaxis()->SetTitleOffset(1.2);
   pad_gsgs->GetZaxis()->SetTitleSize(0.06);
   pad_gsgs->GetZaxis()->SetTitleOffset(1.6);
   gStyle->SetOptTitle(0);
   */
   gPad->Update();

   TCanvas *c4=new TCanvas("c4","c4",1250,1000);
   c4->cd();
   c4->SetLeftMargin(0.15);
   c4->SetRightMargin(0.23);
   c4->SetTopMargin(0.08);
   c4->SetBottomMargin(0.13);
   pad_gsgs_cm90->SetDirectory(0);
   pad_gsgs_cm90->SetStats(0);
   pad_gsgs_cm90->SetTitle("All padplot in gsgs cm90");
   pad_gsgs_cm90->GetXaxis()->SetTitle("x [mm]");
   pad_gsgs_cm90->GetYaxis()->SetTitle("y [mm]");
   pad_gsgs_cm90->GetZaxis()->SetTitle("charge");
   gPad->SetLogz();
   //   pad_gsgs_cm90->SetMinimum(1);
   pad_gsgs_cm90->SetMinimum(1e3);
   //   pad_gsgs_cm90->SetMinimum(1e4);
   pad_gsgs_cm90->SetMaximum(1e7);
   //   pad_gsgs_cm90->SetMaximum(5e6);
   pad_gsgs_cm90->Draw("colz0");
   /*
   pad_gsgs_cm90->GetXaxis()->SetLabelSize(0.06);
   pad_gsgs_cm90->GetYaxis()->SetLabelSize(0.06);
   pad_gsgs_cm90->GetZaxis()->SetLabelSize(0.06);
   pad_gsgs_cm90->GetXaxis()->SetTitleSize(0.06);
   pad_gsgs_cm90->GetYaxis()->SetTitleSize(0.06);
   pad_gsgs_cm90->GetYaxis()->SetTitleOffset(1.2);
   pad_gsgs_cm90->GetZaxis()->SetTitleSize(0.06);
   pad_gsgs_cm90->GetZaxis()->SetTitleOffset(1.6);
   gStyle->SetOptTitle(0);
   */
   gPad->Update();

   // Saving histograms in a .root file ...
   Results->cd();
   pad_blank->Write();
   pad_12c12c->Write();
   pad_12c12c_ver->Write();
   pad_gsgs->Write();
   pad_gsgs_cm90->Write();
   // save lines
   Results->Close();

   // cout of information
   std::cout << std::string(70, ' ') << std::endl;
   std::cout << "Finished analysis. Displaying analysis results..." << std::endl;
   std::cout << " Number of all events: " << nevents << std::endl;
   /*
   std::cout << " Maximum radius of hits: " << max_r_max << " mm, Trigger radius: " << r_tri << " mm" << std::endl;
   std::cout << " Maximum radius of hits in 12c22c events: " << max_r_max_12c << " mm, Trigger radius: " << r_tri_12c << " mm" << std::endl;
   */

   // stop timer
   timer.Stop();
   Double_t rtime = timer.RealTime();
   Double_t ctime = timer.CpuTime();
   std::cout << std::endl;
   std::cout << " Real time: " << rtime << " s, CPU time: " << ctime << " s" << std::endl << std::endl;

}

std::vector<Double_t> cal_Ebeam_para(vector<pair<Double_t, Double_t>> lise_data){

   Int_t n_data = lise_data.size();
   std::vector<std::vector<Double_t>> Ebeam(2, std::vector<Double_t>(n_data, 0));
   for (Int_t i = 0; i < n_data; i++){
      Ebeam.at(0).at(i) = lise_data[i].first;
      Ebeam.at(1).at(i) = lise_data[i].second;
   }
   TGraph *h_Ebeam_est = new TGraph(n_data, Ebeam.at(0).data(), Ebeam.at(1).data());
   TF1 *f1 = new TF1("f1", "[0]+[1]*x+[2]*x^2+[3]*x^3+[4]*x^4+[5]*x^5", 0, 1000);

   f1->FixParameter(0, Ebeam.at(1).at(0));
   h_Ebeam_est->Fit(f1, "QRN", "", 0, Ebeam.at(0).at(n_data - 1));

   TCanvas *c_Ebeam = new TCanvas("c_Ebeam", "c_Ebeam");
   h_Ebeam_est->SetMarkerStyle(20);
   h_Ebeam_est->SetMarkerSize(1.2);
   h_Ebeam_est->SetMarkerColor(kBlue);
   h_Ebeam_est->SetLineColor(kRed);
   h_Ebeam_est->SetTitle("Beam energy vs Depth");
   h_Ebeam_est->GetXaxis()->SetTitle("Depth [mm]");
   h_Ebeam_est->GetYaxis()->SetTitle("beam energy [MeV]");
   h_Ebeam_est->GetXaxis()->SetLimits(0, 1000);
   h_Ebeam_est->Draw("AP");
   f1->SetNpx(1000);
   f1->SetLineColor(kBlack);
   f1->Draw("P same");

   Double_t a = f1->GetParameter(0);
   Double_t b = f1->GetParameter(1);
   Double_t c = f1->GetParameter(2);
   Double_t d = f1->GetParameter(3);
   Double_t e = f1->GetParameter(4);
   Double_t f = f1->GetParameter(5);
   std::vector<Double_t> Ebeam_para;
   Ebeam_para.push_back(a);
   Ebeam_para.push_back(b);
   Ebeam_para.push_back(c);
   Ebeam_para.push_back(d);
   Ebeam_para.push_back(e);
   Ebeam_para.push_back(f);

   std::cout << std::setprecision(4) << std::endl;
   std::cout << "Set estimation of beam energy." << std::endl;
   std::cout << "  function: a + b * x + c * x^2 + d * x^3 + e * x^4 + f * x^5" << std::endl;
   std::cout << "  a:" << a << ", b:" << b << ", c:" << c << ", d:" << d << ", e:" << e << ", f:" << f << std::endl;

   return Ebeam_para;
}

Double_t est_Ebeam(std::vector<Double_t> &Ebeam_para, Double_t vertz){

   Double_t Ebeam = -1;
   if (Ebeam_para.size() != 6){
      std::cout << "Error: Ebeam_para should have 6 parameters. Current size: " << Ebeam_para.size() << std::endl;
      return -1;
   }
   else {
      Double_t a = Ebeam_para[0];
      Double_t b = Ebeam_para[1];
      Double_t c = Ebeam_para[2];
      Double_t d = Ebeam_para[3];
      Double_t e = Ebeam_para[4];
      Double_t f = Ebeam_para[5];
      Ebeam = a + b * vertz + c * pow(vertz, 2) + d * pow(vertz, 3) + e * pow(vertz, 4) + f * pow(vertz, 5);
   }

   return Ebeam;
}

std::vector<Double_t> cal_vertz_para(vector<pair<Double_t, Double_t>> lise_data){

   Int_t n_data = lise_data.size();
   std::vector<std::vector<Double_t>> vertz(2, std::vector<Double_t>(n_data, 0));
   for (Int_t i = 0; i < n_data; i++){
      vertz.at(0).at(i) = lise_data[i].second;
      vertz.at(1).at(i) = lise_data[i].first;
   }
   TGraph *h_vertz_est = new TGraph(n_data, vertz.at(0).data(), vertz.at(1).data());
   TF1 *f1 = new TF1("f1", "([0]-x)*([1]+[2]*x+[3]*x^2+[4]*x^3+[5]*x^4)", 0, 80);

   f1->FixParameter(0, vertz.at(0).at(0));
   h_vertz_est->Fit(f1, "QRN", "", 0, vertz.at(0).at(0));

   TCanvas *c_vertz = new TCanvas("c_vertz", "c_vertz");
   h_vertz_est->SetMarkerStyle(20);
   h_vertz_est->SetMarkerSize(1.2);
   h_vertz_est->SetMarkerColor(kBlue);
   h_vertz_est->SetLineColor(kRed);
   h_vertz_est->SetTitle("Beam energy vs Depth");
   h_vertz_est->GetXaxis()->SetTitle("beam energy [MeV]");
   h_vertz_est->GetYaxis()->SetTitle("Depth [mm]");
   h_vertz_est->GetXaxis()->SetLimits(0, 80);
   h_vertz_est->Draw("AP");
   f1->SetNpx(1000);
   f1->SetLineColor(kBlack);
   f1->Draw("P same");

   Double_t q = f1->GetParameter(0);
   Double_t a = f1->GetParameter(1);
   Double_t b = f1->GetParameter(2);
   Double_t c = f1->GetParameter(3);
   Double_t d = f1->GetParameter(4);
   Double_t e = f1->GetParameter(5);
   //   Double_t f = f1->GetParameter(6);
   std::vector<Double_t> vertz_para;
   vertz_para.push_back(q);
   vertz_para.push_back(a);
   vertz_para.push_back(b);
   vertz_para.push_back(c);
   vertz_para.push_back(d);
   vertz_para.push_back(e);
   //   vertz_para.push_back(f);

   std::cout << std::setprecision(4) << std::endl;
   std::cout << "Set estimation of vertex z." << std::endl;
   std::cout << "  function: (q-x) * (a + b * x + c * x^2 + d * x^3 + e * x^4)" << std::endl;
   std::cout << "  q:" << q << ", a:" << a << ", b:" << b << ", c:" << c << ", d:" << d << ", e:" << e << std::endl;

   return vertz_para;
}

Double_t est_vertz(std::vector<Double_t> &vertz_para, Double_t Ebeam){

   Double_t vertz = -1;
   if (vertz_para.size() != 6){
   //   if (vertz_para.size() != 7){
      std::cout << "Error: vertz_para should have 7 parameters. Current size: " << vertz_para.size() << std::endl;
      return -1;
   }
   else {
      Double_t q = vertz_para[0];
      Double_t a = vertz_para[1];
      Double_t b = vertz_para[2];
      Double_t c = vertz_para[3];
      Double_t d = vertz_para[4];
      Double_t e = vertz_para[5];
      //      Double_t f = vertz_para[6];
      vertz = (q - Ebeam) * (a + b * Ebeam + c * pow(Ebeam, 2) + d * pow(Ebeam, 3) + e * pow(Ebeam, 4));
   }

   return vertz;
}

Double_t cal_rho(Double_t Pmatm){

   const Int_t N_rate1 = 4;         // (number of scatterd particle)/molecular
   const Double_t T = 300;          // K; thermodynamic temparature
   const Double_t P = Pmatm * 1e-3; // atm; gas pressure
   const Double_t k_b = 1.38065e-23;// J/K ; Bolzman constant
   const Double_t atmtoPa = 101325; // Pa
   Double_t rho = P * atmtoPa * N_rate1 * 1e-34 / (k_b * T);

   return rho;
}

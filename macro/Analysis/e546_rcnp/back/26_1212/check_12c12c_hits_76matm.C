//#define debug_mode
//#define catima_check
//#define no_vertex_write
//#define hits_check_write
#include <string>
#include <sstream>
#include <fstream>
#include "TMath.h"
#include "TFile.h"
#include "TString.h"
#include "TObject.h"
#include "TCanvas.h"
#include "Math/Point3D.h"

TGraph* ReadKinematics(TString kineFile, TString ReturnType);
Double_t omega(Double_t x, Double_t y, Double_t z);
std::tuple<double, double> kine_2b(Double_t m1, Double_t m2, Double_t m3, Double_t m4, Double_t K_proj, Double_t thetalab, Double_t K_eject);
void draw_ind(TString cname, TString states, Int_t n_group, Int_t n_h_z, TH1D* h_ver, TH2F* h_verxy, TH2F* h_E_theta, TH2F* h_theta_theta, 
         std::vector<TH1D*> &h_verz_i, std::vector<TH2F*> &h_verxy_i, std::vector<TH2F*> &h_E_theta_i, std::vector<TH2F*> &h_theta_theta_i,
         TGraph *kine_gsgs, TGraph *kine_gsex, TGraph *kine_exex, TGraph *ang_gsgs, TGraph *ang_gsex, TGraph *ang_exex);
void draw_dep(TString cname, TString states, TString LineType, Int_t n_group, Int_t n_div,
         std::vector<TH2F*> &h_E_theta_i, std::vector<TGraph*> &kine_i);

std::vector<Double_t> cal_Ebeam_para(vector<pair<Double_t, Double_t>> lise_data);
Double_t est_Ebeam(std::vector<Double_t> &Ebeam_para, Double_t vertz);
std::vector<Double_t> cal_vertz_para(vector<pair<Double_t, Double_t>> lise_data);
Double_t est_vertz(std::vector<Double_t> &vertz_para, Double_t Ebeam);
Double_t cal_rho(Double_t Pmatm); //particle number density; Y = sigm * Ib * rho * dz

void check_12c12c_hits_76matm(){
   //copy from c12_12c12c_ana_76matm_vertcorre.C 2026/12/01 10:50

   //set timer
   TStopwatch timer;
   timer.Start();

   // set parameters
   Int_t me_nHits = 450; // mean of number of hits
   Int_t ra_nHits = 5; // range of number of hits

   Double_t del_phi = 10; // cut value; phi1 - phi2 - 180 deg < del_phi
   Double_t range_phi = del_phi + 5; // for hist range of phi difference
   Double_t dp_rb = 2; // rebin parameter for hist range of phi difference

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

   const Int_t n_group = 9; // group number of vertex z: 0-100, ... 700-800, 800-1000.
   //   const Int_t verz_h = 600;
   const Int_t verz_h = (n_group - 1) * 100;
   const Int_t n_div = 3; // number of divided canvas for each line
   const Int_t n_dep = 17; // number of hists by vertex z
   const Int_t Pmatm = 76; // gas pressure, matm

   //For calculating cross-section
   const Double_t rho = cal_rho(Pmatm);
   //  From evt file 
   const Double_t req = 1.9988e9; //clock 
   const Double_t acc = 1.8545e9; //clock live time
   const Double_t icc = 1.2869e9; //IC req
   const Double_t n_b = icc * acc / req;
   //  Set histogram
   const Int_t Emax = 40; // CAUTION! This is C.M.!! 
   const Int_t Ebin = 40;
   const Int_t hEbin = Ebin * 10;
   std::vector<std::vector<Double_t>> sig_E(3, std::vector<Double_t>(0));

   Int_t run_start = runNums.front();
   Int_t run_end = runNums.back();
   Double_t r = 0;
   std::vector<Double_t> Ebeam_para(0);
   std::vector<Double_t> vertz_para(0);

   TString f_Re = TString::Format("data2/c12_12c12c/check_hits_results_76matm_run%d-run%d_vd%.2f.root", run_start, run_end, vd_val);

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

   // Kinematic lines.
   TGraph *angle_gsgs_0 = ReadKinematics("gsgs_69.5_verz_0", "angle");
   TGraph *angle_gsex_0 = ReadKinematics("gsex_69.5_verz_0", "angle");
   TGraph *angle_exex_0 = ReadKinematics("exex_69.5_verz_0", "angle");

   TF1 *sum_kine_beam = new TF1("sum_kine_beam", "x", 0, 70);
   TF1 *angle_xy = new TF1("angle_xy", "x", -200, 200);

   TF1 *nhits_xy = new TF1("nhits_xy", "x", 0, 800);
   //   TF1 *nhits_xy = new TF1("nhits_xy", "x-30", 0, 800);

   // set data for Ebeam and vertex z function
   /*
   //  60.7 MeV injection energy to ATTPC
   vector<pair<Double_t, Double_t>> lise_data={
         {0, 60.724}, {50, 57.862}, {100, 54.873}, {150, 51.775}, {200, 48.529}, {250, 45.143}, {300, 41.562},
         {350, 37.779},{400, 33.736},{450, 29.363}, {500, 24.589}, {550, 19.089},{600, 13.089}, {650, 5.513},
         {680, 0.360}
   };

   //  69.0 MeV injection energy to ATTPC
   vector<pair<Double_t, Double_t>> lise_data={
         {0, 69.027}, {50, 66.411}, {100, 63.727}, {150, 60.949}, {200, 58.083}, {250, 55.105}, {300, 52.061},
         {350, 48.784},{400, 45.411},{450, 41.844}, {500, 38.084}, {550, 34.062},{600, 29.719}, {650, 24.984},
         {700, 19.708}, {750, 13.621}, {800, 6.194}, {830, 0.832}, {835, 0.271}
   };
   */

   //  69.5 MeV injection energy to ATTPC
   vector<pair<Double_t, Double_t>> lise_data={
         {0, 69.500}, {50, 66.899}, {100, 64.228}, {150, 61.468}, {200, 58.618}, {250, 55.662}, {300, 52.594},
         {350, 49.391},{400, 46.046},{450, 42.514}, {500, 38.797}, {550, 34.822},{600, 30.545}, {650, 25.892},
         {700, 20.728}, {750, 14.821}, {800, 7.705}, {840, 0.723}, {848, 0.028}
   };

   /*
   //  70.0 MeV injection energy to ATTPC
   vector<pair<Double_t, Double_t>> lise_data={
         {0, 70.000}, {50, 67.414}, {100, 64.757}, {150, 62.016}, {200, 59.183}, {250, 56.251}, {300, 53.203},
         {350, 50.031},{400, 46.713},{450, 43.222}, {500, 39.545}, {550, 35.617},{600, 31.411}, {650, 26.837},
         {700, 21.788}, {750, 16.056}, {800, 9.230}, {850, 0.695}, {858, 0.019}
   };
   */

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
   bool hits_check = false;
   bool nhits_list_check = false;
   const Int_t n_h_z = n_group +1;
   Int_t nruns = 1;
   Int_t nevents = 0;
   Int_t narray = 10;
   Int_t ntrack = 0;
   Int_t itrack = 0;
   Int_t nHits = 0;
   Int_t nHits_track_all = 0;
   Int_t nHits_track[narray];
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
   Int_t n_match_hits = 0;
   Int_t n_no_match_hits = 0;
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
   std::vector<std::array<Int_t, 4>> nhits_list{};
   std::vector<std::vector<Int_t>> track2_ver0(2, std::vector<Int_t>(0));
   std::vector<std::vector<Int_t>> vertex_z_01(2, std::vector<Int_t>(0));

   // Histogram definitions.
   // ... TH1 hist for checking something.

   // ... nHits
   TH1D *h_nhits = new TH1D("h_nHits", "h_nHits;Number of Hits (AtEvent)", 51, -20, 1000);
   TH1D *h_nhits_p = new TH1D("h_nHits_p", "h_nHits_p;Number of Hits (AtPatternEvent)", 51, -20, 1000);
   TH2F *h_comp_nhits = new TH2F("h_comp_nHits", "h_comp_nHits:AtEvent:AtPatternEvent", 101, -10, 1000, 101, -10, 1000);

   TH1D *h_nhits_12c12c = new TH1D("h_nHits_12c12c", "h_nHits_12c12c;Number of Hits (AtEvent)", 41, -20, 800);
   TH1D *h_nhits_p_12c12c = new TH1D("h_nHits_p_12c12c", "h_nHits_p_12c12c;Number of Hits (AtPatternEvent)", 41, -20, 800);
   TH2F *h_comp_nhits_12c12c = new TH2F("h_comp_nHits_12c12c", "h_comp_nHits_12c12c:AtEvent:AtPatternEvent", 81, -10, 800, 81, -10, 800);

   TH1D *h_nhits_12c12c_ver = new TH1D("h_nHits_12c12c_ver", "h_nHits_12c12c_ver;Number of Hits (AtEvent)", 41, -20, 800);
   TH1D *h_nhits_p_12c12c_ver = new TH1D("h_nHits_p_12c12c_ver", "h_nHits_p_12c12c_ver;Number of Hits (AtPatternEvent)", 41, -20, 800);
   TH2F *h_comp_nhits_12c12c_ver = new TH2F("h_comp_nHits_12c12c_ver", "h_comp_nHits_12c12c_ver:AtEvent:AtPatternEvent",  81, -10, 800, 81, -10, 800);

   TH1D *h_nhits_gsgs = new TH1D("h_nHits_gsgs", "h_nHits_gsgs;Number of Hits (AtEvent)", 41, -20, 800);
   TH1D *h_nhits_p_gsgs = new TH1D("h_nHits_p_gsgs", "h_nHits_p_gsgs;Number of Hits (AtPatternEvent)", 41, -20, 800);
   TH2F *h_comp_nhits_gsgs = new TH2F("h_comp_nHits_gsgs", "h_comp_nHits_gsgs:AtEvent:AtPatternEvent", 81, -10, 800, 81, -10, 800);

   TH1D *h_nhits_gsex = new TH1D("h_nHits_gsex", "h_nHits_gsex;Number of Hits (AtEvent)", 41, -20, 800);
   TH1D *h_nhits_p_gsex = new TH1D("h_nHits_p_gsex", "h_nHits_p_gsex;Number of Hits (AtPatternEvent)", 41, -20, 800);
   TH2F *h_comp_nhits_gsex = new TH2F("h_comp_nHits_gsex", "h_comp_nHits_gsex:AtEvent:AtPatternEvent", 81, -10, 800, 81, -10, 800);

   TH1D *h_nhits_exex = new TH1D("h_nHits_exex", "h_nHits_exex;Number of Hits (AtEvent)", 41, -20, 800);
   TH1D *h_nhits_p_exex = new TH1D("h_nHits_p_exex", "h_nHits_p_exex;Number of Hits (AtPatternEvent)", 41, -20, 800);
   TH2F *h_comp_nhits_exex = new TH2F("h_comp_nHits_exex", "h_comp_nHits_exex:AtEvent:AtPatternEvent",  81, -10, 800, 81, -10, 800);

   // ... ATTPC PID

   // ... .. using dEdx

   // ... kinematics 

   // ... angle correlations

   // ... .. theta vs theta
   TH2F *h_thetalab_thetalab_cut12c_ela = new TH2F("h_thetalab_thetalab_cut12c_ela", "h_thetalab_thetalab_cut12c_ela", 200, 0, 100, 200, 0, 100);
   TH2F *h_thetalab_thetalab_gsgs = new TH2F("h_thetalab_thetalab_gsgs", "h_thetalab_thetalab_gsgs", 200, 0, 100, 200, 0, 100);
   TH2F *h_thetalab_thetalab_gsex = new TH2F("h_thetalab_thetalab_gsex", "h_thetalab_thetalab_gsex", 200, 0, 100, 200, 0, 100);
   TH2F *h_thetalab_thetalab_exex = new TH2F("h_thetalab_thetalab_exex", "h_thetalab_thetalab_exex", 200, 0, 100, 200, 0, 100);

   // ... .. phi vs phi
   TH2F *h_philab_philab = new TH2F("h_philab_philab", "h_philab_philab", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_cutphi = new TH2F("h_philab_philab_cutphi", "h_philab_philab_cutphi", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_12c12c = new TH2F("h_philab_philab_12c12c", "h_philab_philab_12c12c", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_12c12c_ver = new TH2F("h_philab_philab_12c12c_ver", "h_philab_philab_12c12c_ver", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_gsgs = new TH2F("h_philab_philab_gsgs", "h_philab_philab_gsgs", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_gsgs_cm90 = new TH2F("h_philab_philab_gsgs_cm90", "h_philab_philab_gsgs_cm90", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_gsex = new TH2F("h_philab_philab_gsex", "h_philab_philab_gsex", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_exex = new TH2F("h_philab_philab_exex", "h_philab_philab_exex", 360, -180, 180, 360, -180, 180);

   // ... .. phi differences
   TH1D *h_dif_phi_lab = new TH1D("h_dif_phi_lab", "h_dif_phi_lab", 360, -179, 181);
   TH1D *h_dif_phi_lab_cutphi = new TH1D("h_dif_phi_lab_cutphi", "h_dif_phi_lab_cutphi", 360, -179, 181);
   TH1D *h_dif_phi_lab_12c12c = new TH1D("h_dif_phi_lab_12c12c", "h_dif_phi_lab_12c12c", 360, -179, 181);
   TH1D *h_dif_phi_lab_12c12c_ver = new TH1D("h_dif_phi_lab_12c12c_ver", "h_dif_phi_lab_12c12c_ver", 360, -179, 181);
   TH1D *h_dif_phi_lab_gsgs = new TH1D("h_dif_phi_lab_gsgs", "h_dif_phi_lab_gsgs", 360, -179, 181);
   TH1D *h_dif_phi_lab_gsex = new TH1D("h_dif_phi_lab_gsex", "h_dif_phi_lab_gsex", 360, -179, 181);
   TH1D *h_dif_phi_lab_exex = new TH1D("h_dif_phi_lab_exex", "h_dif_phi_lab_exex", 360, -179, 181);

   // ... vertex of tracks
   TH1D *h_verz_cut12c_ela = new TH1D("h_verz_cut12c_ela", "h_verz_cut12c_ela;Vertex Z [mm]", 102, -10, 1010);
   TH1D *h_verz_gsgs = new TH1D("h_verz_gsgs", "h_verz_gsgs;Vertex Z [mm]", 102, -10, 1010);
   TH1D *h_verz_gsex = new TH1D("h_verz_gsex", "h_verz_gsex;Vertex Z [mm]", 102, -10, 1010);
   TH1D *h_verz_exex = new TH1D("h_verz_exex", "h_verz_exex;Vertex Z [mm]", 102, -10, 1010);

   //kinetic energy

   // ... Beam energy estimation

   // ... Excitation energy 
   TH1F *h_dE_12c = new TH1F("h_dE_12c", "h_dE_12c;Ex [MeV]", 200, -5, 15);
   TH1F *h_dE_gsgs = new TH1F("h_dE_gsgs", "h_dE_gsgs;Ex [MeV]", 60, -5, 15);
   TH1F *h_dE_gsex = new TH1F("h_dE_gsex", "h_dE_gsex;Ex [MeV]", 60, -5, 15);
   TH1F *h_dE_exex = new TH1F("h_dE_exex", "h_dE_exex;Ex [MeV]", 60, -5, 15);
   /*
   TH1F *h_Exdp = new TH1F("h_Exdp", "h_Exdp;Ex [MeV]", 80, -5, 15);
   TH1F *h_Exdp_extended = new TH1F("h_Exdp_extended", "h_Exdp_extended;Ex [MeV]", 80, -5, 15);
   TH1F *h_Exdp_CarbonSi = new TH1F("h_Exdp_CarbonSi", "h_Exdp_CarbonSi;Ex [MeV]", 80, -5, 15);
   TH1F *h_Exdd = new TH1F("h_Exdd", "h_Exdd;Ex [MeV]",80 , -5, 15);

   // ... center-of-mass angular distributions
   TH1F *h_AngDist_elastic = new TH1F("h_AngDist_elastic", "h_AngDist_elastic;#theta_{c.m.} [deg]", 180, 0, 180);
   TH1F *h_AngDist_dp = new TH1F("h_AngDist_dp", "h_AngDist_dp;#theta_{c.m.} [deg];Counts / deg", 180, 0, 180);
   TH1F *h_AngDist_dp_CarbonSi = new TH1F("h_AngDist_dp_CarbonSi", "h_AngDist_dp_CarbonSi;#theta_{c.m.} [deg];Counts / deg", 180, 0, 180);
   */
   // ... others ...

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
      TTreeReaderValue<TClonesArray> eventArray(unpackReader, "AtEventH");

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

         // For prevent error and skip the unreadable event.
         if (unpackReader.GetEntryStatus() != TTreeReader::kEntryValid){
            std::cerr << "Entry is valid. Breaking run: " << runNum << ", event: " << i << std::endl;
            break;
         }
         if (eventArray.ProxyRead()   != eventArray.kReadSuccess ||
               patternArray.ProxyRead() != patternArray.kReadSuccess ||
               !eventArray.Get() || !patternArray.Get()) {
            std::cerr << "Something wrong with decode data. Skipping run: " << runNum << ", event: " << i << std::endl;
            continue;
         }

         AtEvent *event = (AtEvent *)eventArray->At(0);
         // First, we obtain some rough kinematics just by using the AtPatternEvent.
         AtPatternEvent *patternEvent = (AtPatternEvent *)patternArray->At(0);
         if (!patternEvent || !event){
               std::cout << "Warning: patternEvent or event is null, run: " << runNum << ", event: " << i << std::endl;
            continue;
         }

         auto &tracks = patternEvent->GetTrackCand();
         ntrack = tracks.size();
         std::vector<bool> track_braggd(ntrack, false);
         std::vector<bool> track_12c(ntrack, false);
         std::vector<bool> track_alpha(ntrack, false);
         std::vector<bool> track_proton(ntrack, false);
         tracks_vertex = false;
         alpha_tracks = false;
         proton_tracks = false;
         //         hits_check = false;
         nhits_list_check = false;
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
         nHits = 0;
         nHits_track_all = 0;
         for (Int_t i = 0; i < narray; i ++){
            nHits_track[i] = 0;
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

         nHits = event->GetNumHits();
         //         std::cout << "testing " << " run: " << runNum << ", event: " << i << ", ntrack: " << ntrack << ", nHits: " << nHits << std::endl;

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
            nHits_track[itrack] = track.GetHitArray().size();
            if(braggCurve.RangeValues.size() > 0){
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

            if(track_braggd[itrack]){
               vertx[itrack] = braggCurve.vertexX;
               verty[itrack] = braggCurve.vertexY;
               vertz[itrack] = 1000.0 - braggCurve.vertexZ;
               if(abs(vertx[itrack]) < 1e-6 && abs(verty[itrack]) < 1e-6 && abs(vertz[itrack] + 999 ) < 1e-6 ){
                  nbrain ++;
                  std::cout << " Something wrong with vertex! run:" << runNum << ", event;" << i << ", itracks:" << itrack 
                        << ", vetex: (" << vertx[itrack] << ", " << verty[itrack] << ", " << vertz[itrack] << ")"  << std::endl;
               }
               if(abs(vtx) < 1e-6 && abs(vty) < 1e-6 && abs(vtz) < 1e-6){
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
               if(ntrack > 3){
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
            if(track_r[itrack] > r_max){
               r_max = track_r[itrack];
            }

            track_dedx[itrack] = smallPadCharge / rangeInSmallPads;
            double rangeInBigPads = track_range[itrack] - rangeInSmallPads;
            bool reachedBigPads = true;
            if (rangeInBigPads / track_range[itrack] < 0.05){
               reachedBigPads = false;
            }

            /*
            if (!reachedBigPads){
               h_Esmall_range->Fill(track_range[itrack], smallPadCharge);
            }
            else {
               h_Ebig_rangebig->Fill(rangeInBigPads, bigPadCharge);
            }
            if (track_theta[itrack] > 100){
               h_dEdx_range_backwards->Fill(track_range[itrack], track_dedx[itrack]);
            }
            */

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

            // Kinematics plots
            /*
            // .... 12c in ATTPC
            if (cutPIDdeuteron->IsInside(track_range[itrack], track_dedx[itrack])) {
               histSiPIDADCMax_DeuteronATTPC->Fill(maxADCFront2, maxADCFront1);
               histEstimatedKinEVThetaLAB_DeuteronATTPC->Fill(trackThetaLAB, track_KinE[itrack]);

               auto [Ex, thetaCM] = kine_2b(m_17C, m_d, m_d, m_17C, eLossModelC3D8_17C->GetEnergy(E_beam, 1000 - pseudoVertex.z() * 1000), trackThetaLAB * TMath::DegToRad(), track_KinE[itrack]);
               histExdd->Fill(Ex);

               if ((Ex >= -4.75) && (Ex <= 4.73)) {
                  histAngDist_elastic->Fill(thetaCM, 1 / TMath::Sin(thetaCM * TMath::DegToRad()));
               }
            }
            // .... alpha in ATTPC
            if (cutPIDdeuteron->IsInside(track_range[itrack], track_dedx[itrack])) {
               histSiPIDADCMax_DeuteronATTPC->Fill(maxADCFront2, maxADCFront1);
               histEstimatedKinEVThetaLAB_DeuteronATTPC->Fill(trackThetaLAB, track_KinE[itrack]);

               auto [Ex, thetaCM] = kine_2b(m_17C, m_d, m_d, m_17C, eLossModelC3D8_17C->GetEnergy(E_beam, 1000 - pseudoVertex.z() * 1000), trackThetaLAB * TMath::DegToRad(), track_KinE[itrack]);
               histExdd->Fill(Ex);

               if ((Ex >= -4.75) && (Ex <= 4.73)) {
                  histAngDist_elastic->Fill(thetaCM, 1 / TMath::Sin(thetaCM * TMath::DegToRad()));
               }
            }
            // .... protons in ATTPC
            if (cutPIDproton->IsInside(track_range[itrack], track_dedx[itrack])) {
               histSiPIDADCMax_ProtonATTPC->Fill(maxADCFront2, maxADCFront1);
               histEstimatedKinEVThetaLAB_ProtonATTPC->Fill(trackThetaLAB, track_KinE[itrack]);

               auto [Ex, thetaCM] = kine_2b(m_17C, m_d, m_p, m_18C, eLossModelC3D8_17C->GetEnergy(E_beam, 1000 - pseudoVertex.z() * 1000), trackThetaLAB * TMath::DegToRad(), track_KinE[itrack]);
               histExdp->Fill(Ex);            
            }
            if (cutPIDproton->IsInside(track_range[itrack], track_dedx[itrack]) or cutPIDproton_extension->IsInside(track_range[itrack], track_dedx[itrack])) {
               histEstimatedKinEVThetaLAB_ProtonATTPC_extended->Fill(trackThetaLAB, track_KinE[itrack]);

               auto [Ex, thetaCM] = kine_2b(m_17C, m_d, m_p, m_18C, eLossModelC3D8_17C->GetEnergy(E_beam, 1000 - pseudoVertex.z() * 1000), trackThetaLAB * TMath::DegToRad(), track_KinE[itrack]);
               histExdp_extended->Fill(Ex);

               histAngDist_dp->Fill(thetaCM, 1 / TMath::Sin(thetaCM * TMath::DegToRad()));

               // Also add condition of Carbon in Si
               if (cutSiC->IsInside(maxADCFront2, maxADCFront1)) {
                  histEstimatedKinEVThetaLAB_ProtonATTPC_CarbonSi->Fill(trackThetaLAB, track_KinE[itrack]);
                  histExdp_CarbonSi->Fill(Ex);
                  histAngDist_dp_CarbonSi->Fill(thetaCM, 1 / TMath::Sin(thetaCM * TMath::DegToRad()));
               }
            }
            */
            itrack ++;
         }

         // check hits
         if(itrack != ntrack){
            std::cout << " Warning: itrack != ntrack, skipping hits checking process. run:" << runNum 
                     << ", event;" << i << ", ntracks:" << ntrack << ", itrack:" << itrack << std::endl;
         }
         else if(itrack == 10){
            std::cout << " Warning: itrack == 10, skipping hits checking process. run:" << runNum 
                     << ", event;" << i << ", ntracks:" << ntrack << ", itrack:" << itrack << std::endl;
         }
         else {
            hits_check = true;
            nHits_track[itrack + 1] = patternEvent->GetNoiseHits().size();
            for (Int_t j = 0; j < ntrack + 1; j++){
               nHits_track_all += nHits_track[j];
            }
            if (nHits != nHits_track_all){
               /*
               std::cout << " Hit number is different between AtEvent and AtPatternEvent. run:" << runNum
                     << ", event;" << i << ", ntracks:" << ntrack << ", itrack:" << itrack
                     << ", nHits (AtEvent):" << nHits << ", nHits (AtPatternEvent):" << nHits_track_all << std::endl;
               */
               n_no_match_hits ++;
            }
            else{
               /*
               std::cout << " Hit number is the same between AtEvent and AtPatternEvent. run:" << runNum
                     << ", event;" << i << ", ntracks:" << ntrack << ", itrack:" << itrack
                     << ", nHits (AtEvent):" << nHits << ", nHits (AtPatternEvent):" << nHits_track_all << std::endl;
               */
               n_match_hits ++;
            }
            h_nhits->Fill(nHits);
            h_nhits_p->Fill(nHits_track_all);
            h_comp_nhits->Fill(nHits, nHits_track_all);

            if(me_nHits - ra_nHits < nHits && nHits < me_nHits + ra_nHits){
               nhits_list_check = true;
               nhits_list.push_back({runNum, i, nHits, 0});
            }
         }

         // check phi
         dif_phi = abs(track_phi[0] - track_phi[1])-180;
         h_dif_phi_lab->Fill(dif_phi);
         h_philab_philab->Fill(track_phi[0], track_phi[1]);

         // check bragg curve
         n_bragg_true = std::count(track_braggd.begin(), track_braggd.end(), true);
         n_bragg_false = std::count(track_braggd.begin(), track_braggd.end(), false);

         if(ntrack != nbragg + nbrain + nbrano){
            std::cout << " Something wrong with vertex! run:" << runNum << ", event;" << i << ", ntracks:" << ntrack 
                     << ", nbragg:" << nbragg << ", nbrain:" << nbrain << ", nbrano:" << nbrano << std::endl;
         }
         if(nbragg != n_bragg_true){
            std::cout << " Something wrong with vertex! run:" << runNum << ", event;" << i << ", ntracks:" << ntrack 
                     << ", nbragg:" << nbragg << ", nbrain:" << nbrain << ", nbrano:" << nbrano << std::endl;
         }

         if(ntrack == n_bragg_true){
            // all true
            tracks_vertex = true;
         }
         else if(ntrack == n_bragg_false){
            // all false
         }
         else{
            // mixed
            tracks_vertex = true;
            /*
            std::cout << "bragg check run:" << runNum << ", event;" << i 
               << ", ntracks:" << ntrack << ", nbragg:" << nbragg << ", nbrain:" << nbrain << ", nbrano:" << nbrano << std::endl;
            */
         }
         if(vtz >= 0 && vtz < verz_h){
            vindex = int (vtz/100.0);
         }
         else {
            vindex = n_group - 1;
         }

         if(r_tri > r_max && r_max > 0){
            r_tri = r_max;
         }
         if(r_max > max_r_max){
            max_r_max = r_max;
         }

         if(tracks_vertex){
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
                     std::cout << "Something wrong with warmupRange12C. run: " << runNum << ", event: " << i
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
         if(abs(abs(track_phi[0] - track_phi[1]) - 180) < del_phi){
            // pid
            for (Int_t k = 0; k < ntrack; k++){
               if (cut12c->IsInside(track_range[k], track_charge[k])) {
                  //                  std::cout << "event num:" << i << ", tracks: " << ntrack << ", track: "<< k << ", particle: 12c " << std::endl;
                  track_12c[k]=true;
               }
            }
            // fill to histograms
            h_dif_phi_lab_cutphi->Fill(dif_phi);
            h_philab_philab_cutphi -> Fill(track_phi[0], track_phi[1]);
            if (nhits_list_check){
               if (nhits_list[nhits_list.size() - 1][3] == 0){
                  nhits_list[nhits_list.size() - 1][3] = 1;
               }
               else {
                  std::cout << "Warning: nhist_list does not collectly work at cutphi. run:" << runNum << ", event:" << i 
                           << ", nhits_list size:" << nhits_list.size() << ", nhits_list[last][3]: " << nhits_list[nhits_list.size() - 1][3] << std::endl;
               }
            }
            if (ntrack == 2){
               if (track_12c[0] && track_12c[1]){
                  Double_t sum_theta = track_theta[0] + track_theta[1];
                  h_thetalab_thetalab_cut12c_ela -> Fill(track_theta[0], track_theta[1]);
                  h_philab_philab_12c12c -> Fill(track_phi[0], track_phi[1]);
                  h_dif_phi_lab_12c12c->Fill(dif_phi);
                  h_nhits_12c12c->Fill(nHits);
                  h_nhits_p_12c12c->Fill(nHits_track_all);
                  h_comp_nhits_12c12c->Fill(nHits, nHits_track_all);
                  if(r_tri_12c > r_max && r_max > 0){
                     r_tri_12c = r_max;
                  }
                  if(r_max > max_r_max_12c){
                     max_r_max_12c = r_max;
                  }
                  if (nhits_list_check){
                     if (nhits_list[nhits_list.size() - 1][3] == 1){
                        nhits_list[nhits_list.size() - 1][3] = 2;
                     }
                     else {
                        std::cout << "Warning: nhist_list does not collectly work at cutphi. run:" << runNum << ", event:" << i 
                                 << ", nhits_list size:" << nhits_list.size() << ", nhits_list[last][3]: " << nhits_list[nhits_list.size() - 1][3] << std::endl;
                     }
                  }
                  n_12c12c ++;
                  if(tracks_vertex){
                     h_verz_cut12c_ela -> Fill(vtz);
                     Ebeam = est_Ebeam(Ebeam_para, vtz);
                     Ebeam_cm = Ebeam/2.0;
                     SumkineE = vertex_KinE[0] + vertex_KinE[1];
                     DeltaE = Ebeam - SumkineE;
                     h_philab_philab_12c12c_ver->Fill(track_phi[0], track_phi[1]);
                     h_dif_phi_lab_12c12c_ver->Fill(dif_phi);
                     h_nhits_12c12c_ver->Fill(nHits);
                     h_nhits_p_12c12c_ver->Fill(nHits_track_all);
                     h_comp_nhits_12c12c_ver->Fill(nHits, nHits_track_all);
                     h_dE_12c->Fill(DeltaE);
                     if (nhits_list_check){
                        if (nhits_list[nhits_list.size() - 1][3] == 2){
                           nhits_list[nhits_list.size() - 1][3] = 3;
                        }
                        else {
                           std::cout << "Warning: nhist_list does not collectly work at cutphi. run:" << runNum << ", event:" << i 
                                    << ", nhits_list size:" << nhits_list.size() << ", nhits_list[last][3]: " << nhits_list[nhits_list.size() - 1][3] << std::endl;
                        }
                     }
                  }
                  else {
                     //#ifdef vertex_check
                     n_no_vertex ++;
                     //                     std::cout << "  No vertex (12c12c); run: " << runNum << ", event:" << i << ", count:" << n_no_vertex << std::string(30, ' ') << std::endl;
                     track2_ver0[0].push_back(runNum);
                     track2_ver0[1].push_back(i);
                     //#endif
                  }
                  //                  if (theta_gsgs->IsInside(track_theta[0], track_theta[1])){
                  //                  if (theta_gsgs->IsInside(track_theta[0], track_theta[1]) && kine_gsgs_cut->IsInside(Ebeam, vertex_KinE[0] + vertex_KinE[1])){
                  //                  if (kine_gsgs_cut->IsInside(Ebeam, SumkineE)){
                  //                  if (DeltaE > -4.0 && DeltaE <= 2.25){
                  if (DeltaE > -2.0 && DeltaE <= 2.25){
                     // Using new kinematics energy by calculation of new range from vertex to last point of track
                     //                     h_kineE_thetalab_gsgs -> Fill(track_theta[0], vertex_KinE[0]);
                     //                     h_kineE_thetalab_gsgs -> Fill(track_theta[1], vertex_KinE[1]);
                     //                     h_thetalab_thetalab_gsgs -> Fill(track_theta[0], track_theta[1]);
                     if(tracks_vertex){
                        h_verz_gsgs->Fill(vtz);
                        h_thetalab_thetalab_gsgs -> Fill(track_theta[0], track_theta[1]);
                        h_philab_philab_gsgs -> Fill(track_phi[0], track_phi[1]);
                        h_dif_phi_lab_gsgs->Fill(dif_phi);
                        h_dE_gsgs->Fill(DeltaE);
                        h_nhits_gsgs->Fill(nHits);
                        h_nhits_p_gsgs->Fill(nHits_track_all);
                        h_comp_nhits_gsgs->Fill(nHits, nHits_track_all);
                        if (nhits_list_check){
                           if (nhits_list[nhits_list.size() - 1][3] == 3){
                              nhits_list[nhits_list.size() - 1][3] = 4;
                           }
                           else {
                              std::cout << "Warning: nhist_list does not collectly work at cutphi. run:" << runNum << ", event:" << i 
                                       << ", nhits_list size:" << nhits_list.size() << ", nhits_list[last][3]: " << nhits_list[nhits_list.size() - 1][3] << std::endl;
                           }
                        }
                        if ((track_theta[0] > 23 && track_theta[0] < 27) || (track_theta[1] > 23 && track_theta[1] < 27)){
                        }
                        if ((track_theta[0] > 28 && track_theta[0] < 32) || (track_theta[1] > 28 && track_theta[1] < 32)){
                        }
                        if ((track_theta[0] > 33 && track_theta[0] < 37) || (track_theta[1] > 33 && track_theta[1] < 37)){
                        }
                        if ((track_theta[0] > 38 && track_theta[0] < 42) || (track_theta[1] > 38 && track_theta[1] < 42)){
                        }
                        if ((track_theta[0] > 43 && track_theta[0] < 47) || (track_theta[1] > 43 && track_theta[1] < 47)){
                        }
                     }
                  } 
                  //                  else if (theta_gsex->IsInside(track_theta[0],track_theta[1])){
                  //                  else if (theta_gsex->IsInside(track_theta[0],track_theta[1]) && kine_gsex_cut->IsInside(Ebeam, vertex_KinE[0] + vertex_KinE[1])){
                  //                  else if (kine_gsex_cut->IsInside(Ebeam, SumkineE)){
                  else if (DeltaE > 2.25 && DeltaE <= 7.00){
                     //                     h_thetalab_thetalab_gsex -> Fill(track_theta[0], track_theta[1]);
                     if(tracks_vertex){
                        h_verz_gsex -> Fill(vtz);
                        h_thetalab_thetalab_gsex -> Fill(track_theta[0], track_theta[1]);
                        h_philab_philab_gsex->Fill(track_phi[0], track_phi[1]);
                        h_dif_phi_lab_gsex->Fill(dif_phi);
                        h_dE_gsex->Fill(DeltaE);
                        h_nhits_gsex->Fill(nHits);
                        h_nhits_p_gsex->Fill(nHits_track_all);
                        h_comp_nhits_gsex->Fill(nHits, nHits_track_all);
                        if (nhits_list_check){
                           if (nhits_list[nhits_list.size() - 1][3] == 3){
                              nhits_list[nhits_list.size() - 1][3] = 5;
                           }
                           else {
                              std::cout << "Warning: nhist_list does not collectly work at cutphi. run:" << runNum << ", event:" << i 
                                       << ", nhits_list size:" << nhits_list.size() << ", nhits_list[last][3]: " << nhits_list[nhits_list.size() - 1][3] << std::endl;
                           }
                        }
                     }
                  }
                  //                  else if (theta_exex->IsInside(track_theta[0], track_theta[1])){
                  //                  else if (theta_exex->IsInside(track_theta[0], track_theta[1]) && kine_exex_cut->IsInside(Ebeam, vertex_KinE[0] + vertex_KinE[1])){
                  //                  else if (kine_exex_cut->IsInside(Ebeam, SumkineE)){
                  else if (DeltaE > 7.00 && DeltaE < 13.00){
                     if(tracks_vertex){
                        h_thetalab_thetalab_exex -> Fill(track_theta[0], track_theta[1]);
                        h_philab_philab_exex->Fill(track_phi[0], track_phi[1]);
                        h_dif_phi_lab_exex->Fill(dif_phi);
                        h_dE_exex->Fill(DeltaE);
                        h_nhits_exex->Fill(nHits);
                        h_nhits_p_exex->Fill(nHits_track_all);
                        h_comp_nhits_exex->Fill(nHits, nHits_track_all);
                        if (nhits_list_check){
                           if (nhits_list[nhits_list.size() - 1][3] == 3){
                              nhits_list[nhits_list.size() - 1][3] = 6;
                           }
                           else {
                              std::cout << "Warning: nhist_list does not collectly work at cutphi. run:" << runNum << ", event:" << i 
                                       << ", nhits_list size:" << nhits_list.size() << ", nhits_list[last][3]: " << nhits_list[nhits_list.size() - 1][3] << std::endl;
                           }
                        }
                     }
                  }
               }
            }
         }
         if(i%500==0){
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

   std::cout << "Finished read data. Starting drawing histograms." << std::string(30, ' ') << "\r" << std::flush;
   // Draw histograms in TCanvas.
   //  Reset canvas c0
   if (gROOT->FindObject("c0")){
      delete gROOT->FindObject("c0");
   }
   //  Reset canvas c1
   if (gROOT->FindObject("c1")){
      delete gROOT->FindObject("c1");
   }
   // Delete Ebeam and vertz hist
   if (gROOT->FindObject("c_Ebeam")){
      delete gROOT->FindObject("c_Ebeam");
   }
   if (gROOT->FindObject("c_vertz")){
      delete gROOT->FindObject("c_vertz");
   }
   //  set color
   angle_gsgs_0 -> SetLineColor(kRed);
   angle_gsgs_0 -> SetLineWidth(1);
   angle_exex_0 -> SetLineColor(kRed);

   f_Ebeam->SetMinimum(0);
   f_Ebeam->SetLineWidth(2);
   f_Ebeam->SetLineColor(kRed);
   sum_kine_beam->SetLineWidth(2);
   sum_kine_beam->SetLineColor(kRed);
   angle_xy->SetLineWidth(1);
   angle_xy->SetLineColor(kRed);
   nhits_xy->SetLineWidth(1);
   nhits_xy->SetLineColor(kRed);

   // scale hist of cross section

   TGraph *sigma_Ebcm_gsgs_cm90 = new TGraph(sig_E.at(0).size(), sig_E.at(0).data(), sig_E.at(1).data());
   TGraphErrors *sigma_Ebcm_gsgs_cm90_e = new TGraphErrors(sig_E.at(0).size(), sig_E.at(0).data(), sig_E.at(1).data(), 0, sig_E.at(2).data());
   //   TGraph *sigma_Ebcm_gsgs_cm90_sub = (TGraph*) sigma_Ebcm_gsgs_cm90 -> Clone("sigma_Ebcm_gsgs_cm90_sub");

   TCanvas *c1 = new TCanvas("c1", "c1", 1600, 1000);
   c1->Divide(6,2);
   c1->cd(1);
   h_nhits->SetDirectory(0);
   h_nhits->SetLineColor(kBlue);
   //   h_nhits->SetLineWidth(2);
   //   h_nhits->GetXaxis()->SetRangeUser(0, 35);
   h_nhits->GetXaxis()->SetTitle("N_{hits}");
   h_nhits->SetTitle(Form("Number of Hits (AtEvent)"));
   h_nhits->Draw("");
   c1->cd(2);
   h_nhits_12c12c->SetDirectory(0);
   h_nhits_12c12c->SetLineColor(kBlue);
   //   h_nhits_12c12c->SetLineWidth(2);
   //   h_nhits_12c12c->GetXaxis()->SetRangeUser(0, 35);
   h_nhits_12c12c->GetXaxis()->SetTitle("N_{hits}");
   h_nhits_12c12c->SetTitle(Form("Number of Hits (AtEvent) in 12c12c"));
   h_nhits_12c12c->Draw("");
   c1->cd(3);
   h_nhits_12c12c_ver->SetDirectory(0);
   h_nhits_12c12c_ver->SetLineColor(kBlue);
   //   h_nhits_12c12c_ver->SetLineWidth(2);
   //   h_nhits_12c12c_ver->GetXaxis()->SetRangeUser(0, 35);
   h_nhits_12c12c_ver->GetXaxis()->SetTitle("N_{hits}");
   h_nhits_12c12c_ver->SetTitle(Form("Number of Hits (AtEvent) in 12c12c (tracks_vertex==true)"));
   h_nhits_12c12c_ver->Draw("");
   c1->cd(4);
   h_nhits_gsgs->SetDirectory(0);
   h_nhits_gsgs->SetLineColor(kBlue);
   //   h_nhits_gsgs->SetLineWidth(2);
   //   h_nhits_gsgs->GetXaxis()->SetRangeUser(0, 35);
   h_nhits_gsgs->GetXaxis()->SetTitle("N_{hits}");
   h_nhits_gsgs->SetTitle(Form("Number of Hits (AtEvent) in gsgs"));
   h_nhits_gsgs->Draw("");
   c1->cd(5);
   h_nhits_gsex->SetDirectory(0);
   h_nhits_gsex->SetLineColor(kBlue);
   //   h_nhits_gsex->SetLineWidth(2);
   //   h_nhits_gsex->GetXaxis()->SetRangeUser(0, 35);
   h_nhits_gsex->GetXaxis()->SetTitle("N_{hits}");
   h_nhits_gsex->SetTitle(Form("Number of Hits (AtEvent) in gsex"));
   h_nhits_gsex->Draw("");
   c1->cd(6);
   h_nhits_exex->SetDirectory(0);
   h_nhits_exex->SetLineColor(kBlue);
   //   h_nhits_exex->SetLineWidth(2);
   //   h_nhits_exex->GetXaxis()->SetRangeUser(0, 35);
   h_nhits_exex->GetXaxis()->SetTitle("N_{hits}");
   h_nhits_exex->SetTitle(Form("Number of Hits (AtEvent) in exex"));
   h_nhits_exex->Draw("");
   c1->cd(7);
   h_nhits_p->SetDirectory(0);
   h_nhits_p->SetLineColor(kBlue);
   //   h_nhits_p->SetLineWidth(2);
   //   h_nhits_p->GetXaxis()->SetRangeUser(0, 35);
   h_nhits_p->GetXaxis()->SetTitle("N_{hits}");
   h_nhits_p->SetTitle(Form("Number of Hits (AtPatternEvent)"));
   h_nhits_p->Draw("");
   c1->cd(8);
   h_nhits_p_12c12c->SetDirectory(0);
   h_nhits_p_12c12c->SetLineColor(kBlue);
   //   h_nhits_p_12c12c->SetLineWidth(2);
   //   h_nhits_p_12c12c->GetXaxis()->SetRangeUser(0, 35);
   h_nhits_p_12c12c->GetXaxis()->SetTitle("N_{hits}");
   h_nhits_p_12c12c->SetTitle(Form("Number of Hits (AtPatternEvent) in 12c12c"));
   h_nhits_p_12c12c->Draw("");
   c1->cd(9);
   h_nhits_p_12c12c_ver->SetDirectory(0);
   h_nhits_p_12c12c_ver->SetLineColor(kBlue);
   //   h_nhits_p_12c12c_ver->SetLineWidth(2);
   //   h_nhits_p_12c12c_ver->GetXaxis()->SetRangeUser(0, 35);
   h_nhits_p_12c12c_ver->GetXaxis()->SetTitle("N_{hits}");
   h_nhits_p_12c12c_ver->SetTitle(Form("Number of Hits (AtPatternEvent) in 12c12c (tracks_vertex==true)"));
   h_nhits_p_12c12c_ver->Draw("");
   c1->cd(10);
   h_nhits_p_gsgs->SetDirectory(0);
   h_nhits_p_gsgs->SetLineColor(kBlue);
   //   h_nhits_p_gsgs->SetLineWidth(2);
   //   h_nhits_p_gsgs->GetXaxis()->SetRangeUser(0, 35);
   h_nhits_p_gsgs->GetXaxis()->SetTitle("N_{hits}");
   h_nhits_p_gsgs->SetTitle(Form("Number of Hits (AtPatternEvent) in gsgs"));
   h_nhits_p_gsgs->Draw("");
   c1->cd(11);
   h_nhits_p_gsex->SetDirectory(0);
   h_nhits_p_gsex->SetLineColor(kBlue);
   //   h_nhits_p_gsex->SetLineWidth(2);
   //   h_nhits_p_gsex->GetXaxis()->SetRangeUser(0, 35);
   h_nhits_p_gsex->GetXaxis()->SetTitle("N_{hits}");
   h_nhits_p_gsex->SetTitle(Form("Number of Hits (AtPatternEvent) in gsex"));
   h_nhits_p_gsex->Draw("");
   c1->cd(12);
   h_nhits_p_exex->SetDirectory(0);
   h_nhits_p_exex->SetLineColor(kBlue);
   //   h_nhits_p_exex->SetLineWidth(2);
   //   h_nhits_p_exex->GetXaxis()->SetRangeUser(0, 35);
   h_nhits_p_exex->GetXaxis()->SetTitle("N_{hits}");
   h_nhits_p_exex->SetTitle(Form("Number of Hits (AtPatternEvent) in exex"));
   h_nhits_p_exex->Draw("");

   TCanvas *c2 = new TCanvas("c2", "c2", 1600, 800);
   c2->Divide(3,2);
   c2->cd(1);
   h_comp_nhits->SetDirectory(0);
   h_comp_nhits->GetXaxis()->SetTitle("N_{hits} (AtEvent)");
   h_comp_nhits->GetYaxis()->SetTitle("N_{hits} (AtPatternEvent)");
   h_comp_nhits->SetTitle(Form("Comp N_{hits} (AtEvent vs AtPatternEvent)"));
   gPad->SetLogz();
   h_comp_nhits->SetMinimum(1);
   //   h_comp_nhits->SetMaximum(100);
   h_comp_nhits->Draw("colz");
   nhits_xy->Draw("same");
   c2->cd(2);
   h_comp_nhits_12c12c->SetDirectory(0);
   h_comp_nhits_12c12c->GetXaxis()->SetTitle("N_{hits} (AtEvent)");
   h_comp_nhits_12c12c->GetYaxis()->SetTitle("N_{hits} (AtPatternEvent)");
   h_comp_nhits_12c12c->SetTitle(Form("Comp N_{hits} (AtEvent vs AtPatternEvent) in 12c12c"));
   gPad->SetLogz();
   h_comp_nhits_12c12c->SetMinimum(1);
   //   h_comp_nhits_12c12c->SetMaximum(100);
   h_comp_nhits_12c12c->Draw("colz");
   nhits_xy->Draw("same");
   c2->cd(3);
   h_comp_nhits_12c12c_ver->SetDirectory(0);
   h_comp_nhits_12c12c_ver->GetXaxis()->SetTitle("N_{hits} (AtEvent)");
   h_comp_nhits_12c12c_ver->GetYaxis()->SetTitle("N_{hits} (AtPatternEvent)");
   h_comp_nhits_12c12c_ver->SetTitle(Form("Comp N_{hits} (AtEvent vs AtPatternEvent) in 12c12c (tracks_vertex==true)"));
   gPad->SetLogz();
   h_comp_nhits_12c12c_ver->SetMinimum(1);
   //   h_comp_nhits_12c12c_ver->SetMaximum(100);
   h_comp_nhits_12c12c_ver->Draw("colz");
   nhits_xy->Draw("same");
   c2->cd(4);
   h_comp_nhits_gsgs->SetDirectory(0);
   h_comp_nhits_gsgs->GetXaxis()->SetTitle("N_{hits} (AtEvent)");
   h_comp_nhits_gsgs->GetYaxis()->SetTitle("N_{hits} (AtPatternEvent)");
   h_comp_nhits_gsgs->SetTitle(Form("Comp N_{hits} (AtEvent vs AtPatternEvent) in gsgs"));
   gPad->SetLogz();
   h_comp_nhits_gsgs->SetMinimum(1);
   //   h_comp_nhits_gsgs->SetMaximum(100);
   h_comp_nhits_gsgs->Draw("colz");
   nhits_xy->Draw("same");
   c2->cd(5);
   h_comp_nhits_gsex->SetDirectory(0);
   h_comp_nhits_gsex->GetXaxis()->SetTitle("N_{hits} (AtEvent)");
   h_comp_nhits_gsex->GetYaxis()->SetTitle("N_{hits} (AtPatternEvent)");
   h_comp_nhits_gsex->SetTitle(Form("Comp N_{hits} (AtEvent vs AtPatternEvent) in gsex"));
   gPad->SetLogz();
   h_comp_nhits_gsex->SetMinimum(1);
   //   h_comp_nhits_gsex->SetMaximum(100);
   h_comp_nhits_gsex->Draw("colz");
   nhits_xy->Draw("same");
   c2->cd(6);
   h_comp_nhits_exex->SetDirectory(0);
   h_comp_nhits_exex->GetXaxis()->SetTitle("N_{hits} (AtEvent)");
   h_comp_nhits_exex->GetYaxis()->SetTitle("N_{hits} (AtPatternEvent)");
   h_comp_nhits_exex->SetTitle(Form("Comp N_{hits} (AtEvent vs AtPatternEvent) in exex"));
   gPad->SetLogz();
   h_comp_nhits_exex->SetMinimum(1);
   //   h_comp_nhits_exex->SetMaximum(100);
   h_comp_nhits_exex->Draw("colz");
   nhits_xy->Draw("same");

   /*
   TCanvas *c3 = new TCanvas("c3", "c3", 1700, 800);
   c3->Divide(4,2);
   c3->cd(1);
   h_philab_philab->SetDirectory(0);
   h_philab_philab->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   h_philab_philab->SetTitle(Form("Phi_LAB Phi_LAB"));
   gPad->SetLogz();
   h_philab_philab->SetMinimum(1);
   h_philab_philab->Draw("colz");
   c3->cd(2);
   h_philab_philab_cutphi->SetDirectory(0);
   h_philab_philab_cutphi->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_cutphi->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   h_philab_philab_cutphi->SetTitle(Form("Phi_LAB Phi_LAB (phi1-phi2-180 < %d )", (int)del_phi));
   gPad->SetLogz();
   h_philab_philab_cutphi->SetMinimum(1);
   h_philab_philab_cutphi->Draw("colz");
   c3->cd(3);
   h_philab_philab_12c12c->SetDirectory(0);
   h_philab_philab_12c12c->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_12c12c->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   h_philab_philab_12c12c->SetTitle(Form("Phi_LAB Phi_LAB (12c12c)"));
   gPad->SetLogz();
   h_philab_philab_12c12c->SetMinimum(1);
   h_philab_philab_12c12c->Draw("colz");
   c3->cd(4);
   h_philab_philab_12c12c_ver->SetDirectory(0);
   h_philab_philab_12c12c_ver->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_12c12c_ver->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   h_philab_philab_12c12c_ver->SetTitle(Form("Phi_LAB Phi_LAB (12c12c, tracks_vertex==true)"));
   gPad->SetLogz();
   h_philab_philab_12c12c_ver->SetMinimum(1);
   h_philab_philab_12c12c_ver->Draw("colz");
   c3->cd(5);
   h_dif_phi_lab->SetDirectory(0);
   h_dif_phi_lab->SetLineColor(kBlue);
   h_dif_phi_lab->SetLineWidth(2);
   h_dif_phi_lab->Rebin(dp_rb);
   //   h_dif_phi_lab->GetXaxis()->SetRangeUser(0, 35);
   h_dif_phi_lab->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_phi_lab->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180"));
   h_dif_phi_lab->Draw("");
   c3->cd(6);
   h_dif_phi_lab_cutphi->SetDirectory(0);
   h_dif_phi_lab_cutphi->SetLineColor(kBlue);
   h_dif_phi_lab_cutphi->SetLineWidth(2);
   h_dif_phi_lab_cutphi->Rebin(dp_rb);
   h_dif_phi_lab_cutphi->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_phi_lab_cutphi->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_phi_lab_cutphi->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (phi1-phi2-180 < %d )", (int)del_phi));
   h_dif_phi_lab_cutphi->Draw("");
   c3->cd(7);
   h_dif_phi_lab_12c12c->SetDirectory(0);
   h_dif_phi_lab_12c12c->SetLineColor(kBlue);
   h_dif_phi_lab_12c12c->SetLineWidth(2);
   h_dif_phi_lab_12c12c->Rebin(dp_rb);
   h_dif_phi_lab_12c12c->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_phi_lab_12c12c->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_phi_lab_12c12c->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (12c12c)"));
   h_dif_phi_lab_12c12c->Draw("");
   c3->cd(8);
   h_dif_phi_lab_12c12c_ver->SetDirectory(0);
   h_dif_phi_lab_12c12c_ver->SetLineColor(kBlue);
   h_dif_phi_lab_12c12c_ver->SetLineWidth(2);
   h_dif_phi_lab_12c12c_ver->Rebin(dp_rb);
   h_dif_phi_lab_12c12c_ver->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_phi_lab_12c12c_ver->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_phi_lab_12c12c_ver->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (12c12c tracks_vertex==true)"));
   h_dif_phi_lab_12c12c_ver->Draw("");

   TCanvas *c4 = new TCanvas("c4", "c4", 1700, 800);
   c4->Divide(4,2);
   c4->cd(1);
   h_philab_philab_12c12c_ver->SetDirectory(0);
   h_philab_philab_12c12c_ver->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_12c12c_ver->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   h_philab_philab_12c12c_ver->SetTitle(Form("Phi_LAB Phi_LAB (12c12c, tracks_vertex==true)"));
   gPad->SetLogz();
   h_philab_philab_12c12c_ver->SetMinimum(1);
   h_philab_philab_12c12c_ver->Draw("colz");
   c4->cd(2);
   h_philab_philab_gsgs->SetDirectory(0);
   h_philab_philab_gsgs->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_gsgs->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   h_philab_philab_gsgs->SetTitle(Form("Phi_LAB Phi_LAB (gsgs)"));
   gPad->SetLogz();
   h_philab_philab_gsgs->SetMinimum(1);
   h_philab_philab_gsgs->Draw("colz");
   c4->cd(3);
   h_philab_philab_gsex->SetDirectory(0);
   h_philab_philab_gsex->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_gsex->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   h_philab_philab_gsex->SetTitle(Form("Phi_LAB Phi_LAB (gsex)"));
   gPad->SetLogz();
   h_philab_philab_gsex->SetMinimum(1);
   h_philab_philab_gsex->Draw("colz");
   c4->cd(4);
   h_philab_philab_exex->SetDirectory(0);
   h_philab_philab_exex->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_exex->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   h_philab_philab_exex->SetTitle(Form("Phi_LAB Phi_LAB (exex)"));
   gPad->SetLogz();
   h_philab_philab_exex->SetMinimum(1);
   h_philab_philab_exex->Draw("colz");
   c4->cd(5);
   h_dif_phi_lab_12c12c_ver->SetDirectory(0);
   h_dif_phi_lab_12c12c_ver->SetLineColor(kBlue);
   h_dif_phi_lab_12c12c_ver->SetLineWidth(2);
   h_dif_phi_lab_12c12c_ver->Rebin(dp_rb);
   h_dif_phi_lab_12c12c_ver->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_phi_lab_12c12c_ver->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_phi_lab_12c12c_ver->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (12c12c tracks_vertex==true)"));
   h_dif_phi_lab_12c12c_ver->Draw("");
   c4->cd(6);
   h_dif_phi_lab_gsgs->SetDirectory(0);
   h_dif_phi_lab_gsgs->SetLineColor(kBlue);
   h_dif_phi_lab_gsgs->SetLineWidth(2);
   h_dif_phi_lab_gsgs->Rebin(dp_rb);
   h_dif_phi_lab_gsgs->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_phi_lab_gsgs->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_phi_lab_gsgs->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (gsgs)"));
   h_dif_phi_lab_gsgs->Draw("");
   c4->cd(7);
   h_dif_phi_lab_gsex->SetDirectory(0);
   h_dif_phi_lab_gsex->SetLineColor(kBlue);
   h_dif_phi_lab_gsex->SetLineWidth(2);
   h_dif_phi_lab_gsex->Rebin(dp_rb);
   h_dif_phi_lab_gsex->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_phi_lab_gsex->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_phi_lab_gsex->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (gsex)"));
   h_dif_phi_lab_gsex->Draw("");
   c4->cd(8);
   h_dif_phi_lab_exex->SetDirectory(0);
   h_dif_phi_lab_exex->SetLineColor(kBlue);
   h_dif_phi_lab_exex->SetLineWidth(2);
   h_dif_phi_lab_exex->Rebin(dp_rb);
   h_dif_phi_lab_exex->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_phi_lab_exex->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_phi_lab_exex->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (exex)"));
   h_dif_phi_lab_exex->Draw("");
   */

#ifndef hits_check_write
   TCanvas *c5 = new TCanvas("c5", "c5");
   c5->cd();
   h_nhits_12c12c_ver->SetDirectory(0);
   h_nhits_12c12c_ver->SetLineColor(kBlue);
   //   h_nhits_12c12c_ver->SetLineWidth(2);
   //   h_nhits_12c12c_ver->GetXaxis()->SetRangeUser(0, 35);
   h_nhits_12c12c_ver->GetXaxis()->SetTitle("N_{hits}");
   h_nhits_12c12c_ver->SetTitle(Form("Number of Hits (AtEvent) in 12c12c (tracks_vertex==true)"));
   h_nhits_12c12c_ver->Draw("");
   h_nhits_12c12c_ver->Fit("gaus", "QR", "", 300, 600);

   TF1 *f_gaus = h_nhits_12c12c_ver->GetFunction("gaus");
   Double_t g_a = f_gaus->GetParameter(0);
   Double_t g_m = f_gaus->GetParameter(1);
   Double_t g_s = f_gaus->GetParameter(2);

   std::cout << std::setprecision(4) << std::endl << std::endl;
   std::cout << " nHits histogram (12c12c) fit. function: gaus" << std::flush;
   std::cout << "  A:" << g_a << ", mean:" << g_m << ", sigma:" << g_s << std::endl;

#endif

   // Saving histograms in a .root file ...
   Results->cd();

   // nHits
   h_nhits->Write();
   h_nhits_12c12c->Write();
   h_nhits_12c12c_ver->Write();
   h_nhits_gsgs->Write();
   h_nhits_gsex->Write();
   h_nhits_exex->Write();

   h_nhits_p->Write();
   h_nhits_p_12c12c->Write();
   h_nhits_p_12c12c_ver->Write();
   h_nhits_p_gsgs->Write();
   h_nhits_p_gsex->Write();
   h_nhits_p_exex->Write();

   h_comp_nhits->Write();
   h_comp_nhits_12c12c->Write();
   h_comp_nhits_12c12c_ver->Write();
   h_comp_nhits_gsgs->Write();
   h_comp_nhits_gsex->Write();
   h_comp_nhits_exex->Write();

   // charge range

   // dEdx Vs Total Range

   // Kinematics

   // angle correlations
   //  range vs theta

   //  theta vs theta
   h_thetalab_thetalab_cut12c_ela->Write();
   h_thetalab_thetalab_gsgs->Write();
   h_thetalab_thetalab_gsex->Write();
   h_thetalab_thetalab_exex->Write();

   //  phi vs phi
   h_philab_philab_cutphi->Write();
   h_philab_philab_12c12c->Write();
   h_philab_philab_gsgs->Write();
   h_philab_philab_gsgs_cm90->Write();
   // phi differences
   h_dif_phi_lab->Write();
   h_dif_phi_lab_cutphi->Write();
   h_dif_phi_lab_12c12c->Write();
   h_dif_phi_lab_12c12c_ver->Write();
   h_dif_phi_lab_gsgs->Write();
   h_dif_phi_lab_gsex->Write();
   h_dif_phi_lab_exex->Write();

   // vertex of tracks
   h_verz_cut12c_ela->Write();
   h_verz_gsgs->Write();

   h_verz_gsex->Write();
   h_verz_exex->Write();

   // Beam energy estimation

   // Excitation energy
   h_dE_12c->Write();
   h_dE_gsgs->Write();
   h_dE_gsex->Write();
   h_dE_exex->Write();

   // Others ...

   // save cuts
   cut12c->Write("charge_range_12c");
   theta_gsgs->Write("theta_cut_gsgs");
   theta_gsex->Write("theta_cut_gsex");
   theta_exex->Write("theta_cut_exex");

   // save lines
   angle_gsgs_0->Write("angle_12c_gsgs_z0");
   angle_gsex_0->Write("angle_12c_gsex_z0");
   angle_exex_0->Write("angle_12c_exex_z0");

   sum_kine_beam->Write("sum_kine_beam");
   //   f_Ebeam->Write("f_Ebeam_vertz");
   //   f_vertz->Write("f_vertz_Ebeam");

   sigma_Ebcm_gsgs_cm90->Write("cs_thiswork_gsgs_theta_90_Ecm_0-35MeV");
   sigma_Ebcm_gsgs_cm90_e->Write("cs_thiswork_gsgs_theta_90_Ecm_0-35MeV_error");
   Results->Close();

   // cout of information
   std::cout << std::string(50, ' ') << std::endl;
   std::cout << "Finished analysis. Displaying analysis results..." << std::endl;
   std::cout << " Number of all events: " << nevents << std::endl;
   //   std::cout << " Maximum radius of hits: " << max_r_max << " mm, Trigger radius: " << r_tri << " mm" << std::endl;
   //   std::cout << " Maximum radius of hits in 12c12c events: " << max_r_max_12c << " mm, Trigger radius: " << r_tri_12c << " mm" << std::endl;

   std::cout << " 12c12c elastic events: " << n_12c12c << std::flush;
   std::cout << " (no vertex: " << n_no_vertex << " events.)" << std::endl;
   if(n_no_vertex != track2_ver0.at(1).size()){
      std::cout << "  something is wrong with the vector. vector size: " << track2_ver0.at(1).size() << std::endl;
   }
#ifdef no_vertex_write
   if (n_no_vertex != 0){
      for (Int_t i = 0; i < track2_ver0.at(0).size(); i++){
         if (i == 0){
            std::cout << "  runNum: " << track2_ver0[0].at(i)<< std::flush;
            std::cout << "; events: " << track2_ver0.at(1).at(i) << std::flush;
         }
         else if(track2_ver0.at(0).at(i) != track2_ver0.at(0).at(i - 1)){
            std::cout << std::endl;
            std::cout << "  runNum: " << track2_ver0[0].at(i)<< std::flush;
            std::cout << "; events: " << track2_ver0.at(1).at(i) << std::flush;
         }
         else{
            std::cout << ", " << track2_ver0.at(1).at(i) << std::flush;
         }
      }
      std::cout << std::endl;
   }
   else {
      std::cout << std::endl;
   }
#endif

#ifdef hits_check_write
   if (hits_check){
      std::cout << " nHits range: " << me_nHits << " +- " << ra_nHits << std::flush;
      std::cout << " (" << nhits_list.size() << " events found.)" << std::endl;
      bool first_check = true;
      Int_t n_out_nhit = 0;
      Int_t reaction_para = -1;
      std::vector<std::string> list_num = {"none", "cutphi", "12c12c", "12c12c_ver", "gsgs", "gsex", "exex"};
      std::stable_sort(nhits_list.begin(), nhits_list.end(), [](const auto &a, const auto &b){return a[3] < b[3];});
      for (Int_t i = 0; i < nhits_list.size(); i++){
         if (nhits_list[i][3] == reaction_para){
            first_check = false;
         }
         else if (nhits_list[i][3] != reaction_para){
            reaction_para = nhits_list[i][3];
            first_check = true;
         }
         else {
            std::cout << "Warning: reaction_para value is not correctly ordered. Exit the loop." << std::endl;
            break;
         }
         if (first_check && -1 < reaction_para && reaction_para < 7){
            std::cout << "  Reaction type: " << list_num[reaction_para] << std::endl;
            first_check = false;
         }
         else if (first_check){
            std::cout << std::endl;
            std::cout << "Warning: something wrong with reaction type. Breaking... " << std::endl;
            std::cout << "   number:" << n_out_nhit + 1 << ", run: " << nhits_list[i][0] << std::flush;
            std::cout << ", events: " << nhits_list[i][1] << ", hits: " << nhits_list[i][2] << ", type: " << nhits_list[i][3] << std::endl;
            break;
         }
         n_out_nhit ++;
         //         std::cout << "   run: " << nhits_list[i][0] << std::flush;
         std::cout << "   number:" << n_out_nhit << ", run: " << nhits_list[i][0] << std::flush;
         std::cout << ", events: " << nhits_list[i][1] << ", hits: " << nhits_list[i][2] << ", type: " << nhits_list[i][3] << std::endl;
      }
      std::cout << std::endl;
   }
   else {
      std::cout << std::endl;
   }
#endif
   std::cout << std::endl;

// stop timer
   timer.Stop();
   Double_t rtime = timer.RealTime();
   Double_t ctime = timer.CpuTime();
   std::cout << " Real time: " << rtime << " s, CPU time: " << ctime << " s" << std::endl << std::endl;

}

TGraph* ReadKinematics(TString kineFileName, TString ReturnType){

   TString kineder = "./two-body_kine_files/out_kinema_69.5/";
   TString kineFile = kineder + "kine_12c12c_" + kineFileName + ".txt";
   //   std::vector<Double_t> ThetacmS, ThetalabR, ElabR, ThetalabS, ElabS, MomlabR;
   std::vector<Double_t> Thetacm, Theta3lab, E3lab, Theta4lab, E4lab;
#ifdef debug_mode
   // Debug: Check if file exists and current working directory
   std::cout << "DEBUG ReadKinematics: pwd = " << gSystem->pwd() << std::endl;
   std::cout << "DEBUG ReadKinematics: Attempting to read: " << kineFile << std::endl;
   if (gSystem->AccessPathName(kineFile.Data(), kFileExists)) {
      std::cout << "DEBUG ReadKinematics: FILE NOT FOUND!" << std::endl;
   } else {
      std::cout << "DEBUG ReadKinematics: File found" << std::endl;
   }
#endif

   std::ifstream *kineStr = new std::ifstream(kineFile.Data());
   Int_t numKin = 0;

   if (!kineStr -> is_open() || !kineStr -> good()){
      std::cout << "Warning : No kinematics file found or cannot read: " << kineFile << std::endl;
      return new TGraph();
   }
   /*
   while (!kineStr->eof()){
   //	      *kineStr >> ThetaCMS[numKin] >> ThetaLabRec[numKin] >> EnerLabRec[numKin] >> ThetaLabSca[numKin] >> EnerLabSca[numKin];
	   *kineStr >> ThetaLabRec[numKin] >> EnerLabRec[numKin];
      numKin++;
      }
   */
   double tcm, t3lab, e3lab, t4lab, e4lab;
   string line;
   while (getline(*kineStr, line)){
      if(line.empty() || line[0] == '#'){
         continue;
      }
      istringstream iss(line);
      if (iss >> tcm >> t3lab >> e3lab >> t4lab >> e4lab){
         Thetacm.push_back(tcm);
         Theta3lab.push_back(t3lab);
         E3lab.push_back(e3lab);
         Theta4lab.push_back(t4lab);
         E4lab.push_back(e4lab);
      }
   }

   /*
   while ( *kineStr >> tlabr >> elabr){
      ThetalabR.push_back(tlabr);
      ElabR.push_back(elabr);
   }
   */
#ifdef debug_mode
      std::cout << "DEBUG ReadKinematics: Successfully read " << Theta3lab.size() << " points" << std::endl;
#endif
   if (Theta3lab.size() == 0){
      std::cout << " Warning : No data read from kinematics file: " << kineFile << std::endl;
   }
   //   TGraph *kine = new TGraph(numKin, ThetaLabRec, EnerLabRec);
   TGraph *kine  = new TGraph(Theta3lab.size(), Theta3lab.data(), E3lab.data());
   TGraph *angle = new TGraph(Theta3lab.size(), Theta3lab.data(), Theta4lab.data());
   //   kine->Sort();

   if (ReturnType == "kine"){
      return kine;
   }
   else if (ReturnType == "angle"){
      return angle;
   }
   else {
      std::cout << "Warning: Invalid ReturnType specified. Returning empty TGraph." << std::endl;
      return new TGraph();
   }

}

Double_t omega(Double_t x, Double_t y, Double_t z)
{
   return sqrt(x * x + y * y + z * z - 2 * x * y - 2 * y * z - 2 * x * z);
}

std::tuple<double, double>
kine_2b(Double_t m1, Double_t m2, Double_t m3, Double_t m4, Double_t K_proj, Double_t thetalab, Double_t K_eject)
{

   // in this definition: m1(projectile); m2(target); m3(ejectile); and m4(recoil);
   double Et1 = K_proj + m1;
   double Et2 = m2;
   double Et3 = K_eject + m3;
   double Et4 = Et1 + Et2 - Et3;
   double m4_ex, Ex, theta_cm;
   double s, t, u; //---Mandelstam variables

   s = pow(m1, 2) + pow(m2, 2) + 2 * m2 * Et1;
   u = pow(m2, 2) + pow(m3, 2) - 2 * m2 * Et3;

   m4_ex = sqrt((cos(thetalab) * omega(s, pow(m1, 2), pow(m2, 2)) * omega(u, pow(m2, 2), pow(m3, 2)) -
                 (s - pow(m1, 2) - pow(m2, 2)) * (pow(m2, 2) + pow(m3, 2) - u)) /
                   (2 * pow(m2, 2)) + s + u - pow(m2, 2));
   Ex = m4_ex - m4;

   t = pow(m2, 2) + pow(m4_ex, 2) - 2 * m2 * Et4;

   // for inverse kinematics Note: this angle corresponds to the recoil
    theta_cm = TMath::Pi() - acos((pow(s, 2) + s * (2 * t - pow(m1, 2) - pow(m2, 2) - pow(m3, 2) - pow(m4_ex, 2)) +
                                  (pow(m1, 2) - pow(m2, 2)) * (pow(m3, 2) - pow(m4_ex, 2))) /
                                 (omega(s, pow(m1, 2), pow(m2, 2)) * omega(s, pow(m3, 2), pow(m4_ex, 2))));

   /*theta_cm = acos((pow(s, 2) + s * (2 * u - pow(m1, 2) - pow(m2, 2) - pow(m3, 2) - pow(m4_ex, 2)) +
                                  (pow(m1, 2) - pow(m2, 2)) * (pow(m4_ex, 2) - pow(m3, 2))) /
                                 (omega(s, pow(m1, 2), pow(m2, 2)) * omega(s, pow(m4_ex, 2), pow(m3, 2))));*/

   theta_cm = theta_cm * TMath::RadToDeg();
   return std::make_tuple(Ex, theta_cm);
}

void draw_dep(TString cname, TString states, TString LineType, Int_t n_group, Int_t n_div,
            std::vector<TH2F*> &h_E_theta_i, std::vector<TGraph*> &kine_i)
{

   Int_t n_l = 0;
   Int_t n_kine = kine_i.size();
   if (LineType == "full" || LineType == "center"){
      std::cout << std::endl;
      std::cout << "Canvas info; canvas: " << cname << ", states: " << states << ", type: " << LineType << std::endl;
   }
   else{
      std::cout << "Warning!! Invalid LineType specified. No lines will be drawn." << std::endl;
   } 

   TCanvas *c = new TCanvas(cname, cname, 1600, 1000);
   c->Divide(n_div, n_div);
   for (Int_t i = 0; i < n_group; i++){
      c->cd(i + 1);
      h_E_theta_i[i]->SetDirectory(0);
      //      h_E_theta_i[i]->SetStats(0);
      gPad->SetLogz(1);
      h_E_theta_i[i]->SetMinimum(1);
      h_E_theta_i[i]->Draw("colz");

      if (LineType == "full"){
         if (n_kine > 2 * i + 1){
            kine_i[2 * i]->Draw("PL same");
         }
         if (n_kine > 2 * i + 2){
            kine_i[2 * i + 1]->Draw("PL same");
         }
         if (n_kine > 2 * i + 3){
            kine_i[2 * i + 2]->Draw("PL same");
         }
      }
      else if (LineType == "center"){
         if (n_kine > 2 * i + 2){
            kine_i[2 * i + 1]->Draw("PL same");
         }
      }
      else if (LineType == "edge"){
         if (n_kine > 2 * i + 1){
            kine_i[2 * i]->Draw("PL same");
         }
         if (n_kine > 2 * i + 3){
            kine_i[2 * i + 2]->Draw("PL same");
         }
      }
      n_l ++;
   }
   c->Update();
   //   c->SaveAs(Form("can_output/c12_" + states + "_kine_vectcorre_" + LineType + "_E69.5_z0-%d.pdf", (n_kine - 1) * 50));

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
   h_Ebeam_est->GetXaxis()->SetTitle("Depth [mm]");
   h_Ebeam_est->GetYaxis()->SetTitle("beam energy [MeV]");
   h_Ebeam_est->SetTitle("Beam energy vs Depth");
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
   h_vertz_est->GetXaxis()->SetTitle("beam energy [MeV]");
   h_vertz_est->GetYaxis()->SetTitle("Depth [mm]");
   h_vertz_est->SetTitle("Beam energy vs Depth");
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

//#define debug_mode
//#define catima_check
//#define nom_check
//#define kine_comp //compare kinematics with bragg curve fits or not.
//#define states_check //when this is on, states_phi_check is　"automatically" on.
//#define states_phi_check
//#define gsgs_check
//#define vertex_depth
#define rough_cross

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
TGraph* read_crosssection(TString crossFile);
TGraph* read_crosssection_lab(TString crossFile);
TH2F* Rebin2DCentering(TH2F *h, Double_t dx, Double_t dy, const char *name, Double_t x_cen, Double_t y_cen);

void check_12c12c_cs_76matm_vertcorre(){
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
   //  Set for histogram
   const Int_t Emax = 40; // CAUTION! This is C.M.!! 
   const Int_t Ebin = 40;
   const Int_t hEbin = Ebin * 10;
   const Double_t dE = (double)(Emax) / Ebin;
   std::vector<std::vector<Double_t>> sig_E_old(3, std::vector<Double_t>(0));
   std::vector<std::vector<Double_t>> sig_E(3, std::vector<Double_t>(0));

   //  Set energy and angle 2D plot
   const Double_t w_E = 0.01;
   const Double_t w_theta = 0.1;
   const Int_t nE = std::lround(Emax/w_E);
   const Int_t nTheta = std::lround(180/w_theta);
   const Double_t re_dE = dE; // for Rebin of x
   const Double_t re_dtheta = 8; // for Rebin of y

   bool kine_comp_b = false;
   Int_t run_start = runNums.front();
   Int_t run_end = runNums.back();
   Double_t r = 0;
   std::vector<Double_t> Ebeam_para(0);
   std::vector<Double_t> vertz_para(0);
#ifdef kine_comp
   kine_comp_b = true;
   //   TString f_Re = TString::Format("data2/c12_12c12c/ana_results_all_hists_kine_comp_76matm_run%d-run%d_vd%.2f.root", run_start, run_end, vd_val);
   TString f_Re = TString::Format("data2/c12_12c12c/ana_results_kine_comp_76matm_run%d-run%d_vd%.2f.root", run_start, run_end, vd_val);
#else
   kine_comp_b = false;
   //   TString f_Re = TString::Format("data2/c12_12c12c/ana_results_all_hists_76matm_run%d-run%d_vd%.2f.root", run_start, run_end, vd_val);
   TString f_Re = TString::Format("data2/c12_12c12c/ana_results_76matm_run%d-run%d_vd%.2f.root", run_start, run_end, vd_val);
#endif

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
   kine_comp_b = true;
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

   /*
   gROOT->ProcessLine(".x ./cut_files/sumkineE_Ebeam_12c_gsgs.C");
   TCutG *kine_gsgs_cut = (TCutG*) gROOT->FindObject("gsgs");
   gROOT->ProcessLine(".x ./cut_files/sumkineE_Ebeam_12c_gsex.C");
   TCutG *kine_gsex_cut = (TCutG*) gROOT->FindObject("gsex");
   gROOT->ProcessLine(".x ./cut_files/sumkineE_Ebeam_12c_exex.C");
   TCutG *kine_exex_cut = (TCutG*) gROOT->FindObject("exex");
   */

   // Kinematic lines.
   TGraph *kine_gsgs_0   = ReadKinematics("gsgs_69.5_verz_0",   "kine");
   TGraph *kine_gsgs_50  = ReadKinematics("gsgs_66.9_verz_50",  "kine");
   TGraph *kine_gsgs_100 = ReadKinematics("gsgs_64.2_verz_100", "kine");
   TGraph *kine_gsgs_150 = ReadKinematics("gsgs_61.5_verz_150", "kine");
   TGraph *kine_gsgs_200 = ReadKinematics("gsgs_58.6_verz_200", "kine");
   TGraph *kine_gsgs_250 = ReadKinematics("gsgs_55.7_verz_250", "kine");
   TGraph *kine_gsgs_300 = ReadKinematics("gsgs_52.6_verz_300", "kine");
   TGraph *kine_gsgs_350 = ReadKinematics("gsgs_49.4_verz_350", "kine");
   TGraph *kine_gsgs_400 = ReadKinematics("gsgs_46.0_verz_400", "kine");
   TGraph *kine_gsgs_450 = ReadKinematics("gsgs_42.5_verz_450", "kine");
   TGraph *kine_gsgs_500 = ReadKinematics("gsgs_38.8_verz_500", "kine");
   TGraph *kine_gsgs_550 = ReadKinematics("gsgs_34.8_verz_550", "kine");
   TGraph *kine_gsgs_600 = ReadKinematics("gsgs_30.5_verz_600", "kine");
   TGraph *kine_gsgs_650 = ReadKinematics("gsgs_25.9_verz_650", "kine");
   TGraph *kine_gsgs_700 = ReadKinematics("gsgs_20.7_verz_700", "kine");
   TGraph *kine_gsgs_750 = ReadKinematics("gsgs_14.8_verz_750", "kine");
   TGraph *kine_gsgs_800 = ReadKinematics( "gsgs_7.7_verz_800", "kine");

   TGraph *kine_gsex_0   = ReadKinematics("gsex_69.5_verz_0",   "kine");
   TGraph *kine_gsex_50  = ReadKinematics("gsex_66.9_verz_50",  "kine");
   TGraph *kine_gsex_100 = ReadKinematics("gsex_64.2_verz_100", "kine");
   TGraph *kine_gsex_150 = ReadKinematics("gsex_61.5_verz_150", "kine");
   TGraph *kine_gsex_200 = ReadKinematics("gsex_58.6_verz_200", "kine");
   TGraph *kine_gsex_250 = ReadKinematics("gsex_55.7_verz_250", "kine");
   TGraph *kine_gsex_300 = ReadKinematics("gsex_52.6_verz_300", "kine");
   TGraph *kine_gsex_350 = ReadKinematics("gsex_49.4_verz_350", "kine");
   TGraph *kine_gsex_400 = ReadKinematics("gsex_46.0_verz_400", "kine");
   TGraph *kine_gsex_450 = ReadKinematics("gsex_42.5_verz_450", "kine");
   TGraph *kine_gsex_500 = ReadKinematics("gsex_38.8_verz_500", "kine");
   TGraph *kine_gsex_550 = ReadKinematics("gsex_34.8_verz_550", "kine");
   TGraph *kine_gsex_600 = ReadKinematics("gsex_30.5_verz_600", "kine");
   TGraph *kine_gsex_650 = ReadKinematics("gsex_25.9_verz_650", "kine");
   TGraph *kine_gsex_700 = ReadKinematics("gsex_20.7_verz_700", "kine");
   TGraph *kine_gsex_750 = ReadKinematics("gsex_14.8_verz_750", "kine");

   TGraph *kine_exex_0   = ReadKinematics("exex_69.5_verz_0",   "kine");
   TGraph *kine_exex_50  = ReadKinematics("exex_66.9_verz_50",  "kine");
   TGraph *kine_exex_100 = ReadKinematics("exex_64.2_verz_100", "kine");
   TGraph *kine_exex_150 = ReadKinematics("exex_61.5_verz_150", "kine");
   TGraph *kine_exex_200 = ReadKinematics("exex_58.6_verz_200", "kine");
   TGraph *kine_exex_250 = ReadKinematics("exex_55.7_verz_250", "kine");
   TGraph *kine_exex_300 = ReadKinematics("exex_52.6_verz_300", "kine");
   TGraph *kine_exex_350 = ReadKinematics("exex_49.4_verz_350", "kine");
   TGraph *kine_exex_400 = ReadKinematics("exex_46.0_verz_400", "kine");
   TGraph *kine_exex_450 = ReadKinematics("exex_42.5_verz_450", "kine");
   TGraph *kine_exex_500 = ReadKinematics("exex_38.8_verz_500", "kine");
   TGraph *kine_exex_550 = ReadKinematics("exex_34.8_verz_550", "kine");
   TGraph *kine_exex_600 = ReadKinematics("exex_30.5_verz_600", "kine");
   TGraph *kine_exex_650 = ReadKinematics("exex_25.9_verz_650", "kine");
   TGraph *kine_exex_700 = ReadKinematics("exex_20.7_verz_700", "kine");

   TGraph *angle_gsgs_0 = ReadKinematics("gsgs_69.5_verz_0", "angle");
   TGraph *angle_gsex_0 = ReadKinematics("gsex_69.5_verz_0", "angle");
   TGraph *angle_exex_0 = ReadKinematics("exex_69.5_verz_0", "angle");

   TF1 *sum_kine_beam = new TF1("sum_kine_beam", "x", 0, 70);
   TF1 *angle_xy = new TF1("angle_xy", "x", -200, 200);

   //   TGraph *cross_gsgs_cm90 = read_crosssection("./sim_temp/c12c12_gsgs_theta_90_Ecm_mb_sr_10-38MeV.txt");
   TGraph *emlin_90 = read_crosssection_lab("./cross_section_files/c12c12_gsgs_theta_90_Elab_mb_sr_10-38MeV.txt"); //H.Emling et.al NPA 211 (1973) 600-616 fig.3
   TGraph *reill_90 = read_crosssection("./cross_section_files/c12c12_gsgs_theta_90_Ecm_mb_sr_13-38MeV.txt"); //W.Reilly et.al Nuovo Cimento A 13 (1973) 913-922 fig.2
   TGraph *wiela_gsgs_90 = read_crosssection("./cross_section_files/c12c12_gsgs_theta_90_Ecm_mb_sr_20-30MeV.txt"); //R.Wieland et.al PRC vol.8 num.1 (1973) 37-45 fig.8

   std::vector<TGraph*> kine_gsgs_i = {
      kine_gsgs_0, kine_gsgs_50, kine_gsgs_100, kine_gsgs_150, kine_gsgs_200, kine_gsgs_250,
      kine_gsgs_300, kine_gsgs_350, kine_gsgs_400, kine_gsgs_450, kine_gsgs_500, kine_gsgs_550,
      kine_gsgs_600, kine_gsgs_650, kine_gsgs_700, kine_gsgs_750, kine_gsgs_800
   };
   std::vector<TGraph*> kine_gsex_i = {
      kine_gsex_0, kine_gsex_50, kine_gsex_100, kine_gsex_150, kine_gsex_200, kine_gsex_250,
      kine_gsex_300, kine_gsex_350, kine_gsex_400, kine_gsex_450, kine_gsex_500, kine_gsex_550,
      kine_gsex_600, kine_gsex_650, kine_gsex_700, kine_gsex_750
   };
   std::vector<TGraph*> kine_exex_i = {
      kine_exex_0, kine_exex_50, kine_exex_100, kine_exex_150, kine_exex_200, kine_exex_250,
      kine_exex_300, kine_exex_350, kine_exex_400, kine_exex_450, kine_exex_500, kine_exex_550,
      kine_exex_600, kine_exex_650, kine_exex_700
   };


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
   TF1 *f_vertz = new TF1("f_vertz", "([0]-x)*([1]+[2]*x+[3]*x^2+[4]*x^3+[5]*x^4)", 0, 80);
   f_vertz->SetParameters(vertz_para[0], vertz_para[1], vertz_para[2], vertz_para[3], vertz_para[4], vertz_para[5]);

   // Characteristic definitions
   bool tracks_vertex = false;
   bool alpha_tracks = false;
   bool proton_tracks = false;
   const Int_t n_h_z = n_group +1;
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
   TH1D *h_rmax = new TH1D("h_rmax", "h_rmax;Rmax [mm]", 150, 0, 300);
   TH1D *h_rmax_12c = new TH1D("h_rmax_12c", "h_rmax_12c;Rmax [mm]", 75, 0, 300);

   // ... ATTPC PID
   
   // ... .. using dEdx

   // ... kinematics 

   // ... angle correlations

   // ... .. theta distribution

   //   TH1D *h_sum_theta_cut12c_ela = new TH1D("h_sum_theta_cut12c_ela", "h_sum_theta_cut12c_ela;theta", 100, 40, 140);
   TH1D *h_sum_theta_cut12c_ela = new TH1D("h_sum_theta_cut12c_ela", "h_sum_theta_cut12c_ela;theta", 200, 40, 140);
   TH1D *h_sum_theta_gsgs = new TH1D("h_sum_theta_gsgs", "h_sum_theta_gsgs;theta", 80, 70, 110);
   TH1D *h_sum_theta_gsex = new TH1D("h_sum_theta_gsex", "h_sum_theta_gsex;theta", 80, 70, 110);
   TH1D *h_sum_theta_exex = new TH1D("h_sum_theta_exex", "h_sum_theta_exex;theta", 80, 70, 110);

   TH1D *h_dif_thetalab_gsgs = new TH1D("h_dif_thetalab_gsgs", "h_dif_thetalab_gsgs;theta", 180, -89, 91);

   // ... .. theta vs theta
   TH2F *h_thetalab_thetalab_cut12c_ela = new TH2F("h_thetalab_thetalab_cut12c_ela", "h_thetalab_thetalab_cut12c_ela", 200, 0, 100, 200, 0, 100);
   TH2F *h_thetalab_thetalab_gsgs = new TH2F("h_thetalab_thetalab_gsgs", "h_thetalab_thetalab_gsgs", 200, 0, 100, 200, 0, 100);
   TH2F *h_thetalab_thetalab_gsgs_cm50 = new TH2F("h_thetalab_thetalab_gsgs_cm50", "h_thetalab_thetalab_gsgs_cm50", 200, 0, 100, 200, 0, 100);
   TH2F *h_thetalab_thetalab_gsgs_cm60 = new TH2F("h_thetalab_thetalab_gsgs_cm60", "h_thetalab_thetalab_gsgs_cm60", 200, 0, 100, 200, 0, 100);
   TH2F *h_thetalab_thetalab_gsgs_cm70 = new TH2F("h_thetalab_thetalab_gsgs_cm70", "h_thetalab_thetalab_gsgs_cm70", 200, 0, 100, 200, 0, 100);
   TH2F *h_thetalab_thetalab_gsgs_cm80 = new TH2F("h_thetalab_thetalab_gsgs_cm80", "h_thetalab_thetalab_gsgs_cm80", 200, 0, 100, 200, 0, 100);
   TH2F *h_thetalab_thetalab_gsgs_cm90 = new TH2F("h_thetalab_thetalab_gsgs_cm90", "h_thetalab_thetalab_gsgs_cm90", 200, 0, 100, 200, 0, 100);
   TH2F *h_thetalab_thetalab_gsex = new TH2F("h_thetalab_thetalab_gsex", "h_thetalab_thetalab_gsex", 200, 0, 100, 200, 0, 100);
   TH2F *h_thetalab_thetalab_exex = new TH2F("h_thetalab_thetalab_exex", "h_thetalab_thetalab_exex", 200, 0, 100, 200, 0, 100);

   // ... .. phi distribution
   TH1D *h_philab1 = new TH1D("h_philab1", "h_philab1", 400, -199, 201);
   TH1D *h_philab1_cutphi = new TH1D("h_philab1_cutphi", "h_philab1_cutphi", 400, -199, 201);
   TH1D *h_philab1_12c12c = new TH1D("h_philab1_12c12c", "h_philab1_12c12c", 400, -199, 201);
   TH1D *h_philab1_12c12c_ver = new TH1D("h_philab1_12c12c_ver", "h_philab1_12c12c_ver", 400, -199, 201);
   TH1D *h_philab1_gsgs = new TH1D("h_philab1_gsgs", "h_philab1_gsgs", 400, -199, 201);
   TH1D *h_philab1_gsex = new TH1D("h_philab1_gsex", "h_philab1_gsex", 400, -199, 201);
   TH1D *h_philab1_exex = new TH1D("h_philab1_exex", "h_philab1_exex", 400, -199, 201);

   TH1D *h_philab2 = new TH1D("h_philab2", "h_philab2", 400, -199, 201);
   TH1D *h_philab2_cutphi = new TH1D("h_philab2_cutphi", "h_philab2_cutphi", 400, -199, 201);
   TH1D *h_philab2_12c12c = new TH1D("h_philab2_12c12c", "h_philab2_12c12c", 400, -199, 201);
   TH1D *h_philab2_12c12c_ver = new TH1D("h_philab2_12c12c_ver", "h_philab2_12c12c_ver", 400, -199, 201);
   TH1D *h_philab2_gsgs = new TH1D("h_philab2_gsgs", "h_philab2_gsgs", 400, -199, 201);
   TH1D *h_philab2_gsex = new TH1D("h_philab2_gsex", "h_philab2_gsex", 400, -199, 201);
   TH1D *h_philab2_exex = new TH1D("h_philab2_exex", "h_philab2_exex", 400, -199, 201);

   TH1D *h_philab = new TH1D("h_philab", "h_philab", 400, -199, 201);
   TH1D *h_philab_cutphi = new TH1D("h_philab_cutphi", "h_philab_cutphi", 400, -199, 201);
   TH1D *h_philab_12c12c = new TH1D("h_philab_12c12c", "h_philab_12c12c", 400, -199, 201);
   TH1D *h_philab_12c12c_ver = new TH1D("h_philab_12c12c_ver", "h_philab_12c12c_ver", 400, -199, 201);
   TH1D *h_philab_gsgs = new TH1D("h_philab_gsgs", "h_philab_gsgs", 400, -199, 201);
   TH1D *h_philab_gsex = new TH1D("h_philab_gsex", "h_philab_gsex", 400, -199, 201);
   TH1D *h_philab_exex = new TH1D("h_philab_exex", "h_philab_exex", 400, -199, 201);

   // ... .. average of phi
   TH1D *h_ave_philab = new TH1D("h_ave_philab", "h_ave_phi_lab", 360, -179, 181);
   TH1D *h_ave_philab_cutphi = new TH1D("h_ave_philab_cutphi", "h_ave_philab_cutphi", 200, -99, 101);
   TH1D *h_ave_philab_12c12c = new TH1D("h_ave_philab_12c12c", "h_ave_philab_12c12c", 200, -99, 101);
   TH1D *h_ave_philab_12c12c_ver = new TH1D("h_ave_philab_12c12c_ver", "h_ave_philab_12c12c_ver", 200, -99, 101);
   TH1D *h_ave_philab_gsgs = new TH1D("h_ave_philab_gsgs", "h_ave_philab_gsgs", 200, -99, 101);
   TH1D *h_ave_philab_gsex = new TH1D("h_ave_philab_gsex", "h_ave_philab_gsex", 200, -99, 101);
   TH1D *h_ave_philab_exex = new TH1D("h_ave_philab_exex", "h_ave_philab_exex", 200, -99, 101);

   TH1D *h_ave_philab_gsgs_Ere = new TH1D("h_ave_philab_gsgs_Ere", "h_ave_philab_gsgs_Ere", 200, -99, 101);

   // ... .. phi differences
   TH1D *h_dif_philab = new TH1D("h_dif_philab", "h_dif_phi_lab", 360, -179, 181);
   TH1D *h_dif_philab_cutphi = new TH1D("h_dif_philab_cutphi", "h_dif_philab_cutphi", 360, -179, 181);
   TH1D *h_dif_philab_12c12c = new TH1D("h_dif_philab_12c12c", "h_dif_philab_12c12c", 360, -179, 181);
   TH1D *h_dif_philab_12c12c_ver = new TH1D("h_dif_philab_12c12c_ver", "h_dif_philab_12c12c_ver", 360, -179, 181);
   TH1D *h_dif_philab_gsgs = new TH1D("h_dif_philab_gsgs", "h_dif_philab_gsgs", 360, -179, 181);
   TH1D *h_dif_philab_gsex = new TH1D("h_dif_philab_gsex", "h_dif_philab_gsex", 360, -179, 181);
   TH1D *h_dif_philab_exex = new TH1D("h_dif_philab_exex", "h_dif_philab_exex", 360, -179, 181);

   // ... .. phi vs phi
   TH2F *h_philab_philab = new TH2F("h_philab_philab", "h_philab_philab", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_cutphi = new TH2F("h_philab_philab_cutphi", "h_philab_philab_cutphi", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_12c12c = new TH2F("h_philab_philab_12c12c", "h_philab_philab_12c12c", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_12c12c_ver = new TH2F("h_philab_philab_12c12c_ver", "h_philab_philab_12c12c_ver", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_gsgs = new TH2F("h_philab_philab_gsgs", "h_philab_philab_gsgs", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_gsex = new TH2F("h_philab_philab_gsex", "h_philab_philab_gsex", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_exex = new TH2F("h_philab_philab_exex", "h_philab_philab_exex", 360, -180, 180, 360, -180, 180);
   TH2F *h_philab_philab_gsgs_cm90 = new TH2F("h_philab_philab_gsgs_cm90", "h_philab_philab_gsgs_cm90", 360, -180, 180, 360, -180, 180);

   // ... vertex of tracks
   TH1D *h_verz_cut12c_ela = new TH1D("h_verz_cut12c_ela", "h_verz_cut12c_ela;Vertex Z [mm]", 102, -10, 1010);
   TH1D *h_verz_gsgs = new TH1D("h_verz_gsgs", "h_verz_gsgs;Vertex Z [mm]", 102, -10, 1010);
   TH1D *h_verz_gsgs_cm50 = new TH1D("h_verz_gsgs_cm50", "h_verz_gsgs_cm50;Vertex Z [mm]", 102, -10, 1010);
   TH1D *h_verz_gsgs_cm60 = new TH1D("h_verz_gsgs_cm60", "h_verz_gsgs_cm60;Vertex Z [mm]", 102, -10, 1010);
   TH1D *h_verz_gsgs_cm70 = new TH1D("h_verz_gsgs_cm70", "h_verz_gsgs_cm70;Vertex Z [mm]", 102, -10, 1010);
   TH1D *h_verz_gsgs_cm80 = new TH1D("h_verz_gsgs_cm80", "h_verz_gsgs_cm80;Vertex Z [mm]", 102, -10, 1010);
   TH1D *h_verz_gsgs_cm90 = new TH1D("h_verz_gsgs_cm90", "h_verz_gsgs_cm90;Vertex Z [mm]", 102, -10, 1010);
   TH1D *h_verz_gsex = new TH1D("h_verz_gsex", "h_verz_gsex;Vertex Z [mm]", 102, -10, 1010);
   TH1D *h_verz_exex = new TH1D("h_verz_exex", "h_verz_exex;Vertex Z [mm]", 102, -10, 1010);

   TH2F *h_verxy_cut12c_ela = new TH2F("h_verxy_cut12c_ela", "h_verxy_cut12c_ela", 50, -50, 50, 50, -50, 50);
   TH2F *h_verxy_gsgs = new TH2F("h_verxy_gsgs", "h_verxy_gsgs", 50, -50, 50, 50, -50, 50);
   TH2F *h_verxy_gsex = new TH2F("h_verxy_gsex", "h_verxy_gsex", 50, -50, 50, 50, -50, 50);
   TH2F *h_verxy_exex = new TH2F("h_verxy_exex", "h_verxy_exex", 50, -50, 50, 50, -50, 50);

   //kinetic energy
   TH2F *h_kineE_thetalab_carbon = new TH2F("h_kineE_thetalab_carbon", "h_kineE_thetalab_carbon;#theta_{LAB} [deg];roughKinE [MeV]", 180, 0, 180, 700, 0, 70);
   TH2F *h_kineE_thetalab_gsgs = new TH2F("h_kineE_thetalab_gsgs", "h_kineE_thetalab_gsgs;#theta_{LAB} [deg];roughKinE [MeV]", 100, 0, 100, 70, 0, 70);
   TH2F *h_kineE_thetalab_gsex = new TH2F("h_kineE_thetalab_gsex", "h_kineE_thetalab_gsex;#theta_{LAB} [deg];roughKinE [MeV]", 100, 0, 100, 70, 0, 70);
   TH2F *h_kineE_thetalab_exex = new TH2F("h_kineE_thetalab_exex", "h_kineE_thetalab_exex;#theta_{LAB} [deg];roughKinE [MeV]", 100, 0, 100, 70, 0, 70);

   TH2F *h_kineE_range_cut12c_ela = new TH2F("h_kineE_range_cut12c_ela", "h_kineE_range_cut12c_ela;Range [mm];vertKinE [MeV]", 350, 0, 700, 65, 0, 65);
   TH2F *h_kineE_range_gsgs = new TH2F("h_kineE_range_gsgs", "h_kineE_range_gsgs;Range [mm];vertKinE [MeV]", 350, 0, 700, 65, 0, 65);

   TH2F *h_sumkine_kineE_gsgs = new TH2F("h_sumkine_kineE_gsgs", "h_sumkine_kineE_gsgs;E_{kine} [MeV];sum_kineE [MeV]", 160, 0, 80, 160, 0, 80);
   TH2F *h_sumkine_kineE_ver_gsgs = new TH2F("h_sumkine_kineE_ver_gsgs", "h_sumkine_kineE_gsgs;E_{kine} [MeV];sum_kineE [MeV]", 160, 0, 80, 160, 0, 80);
   TH2F *h_sumkine_kineE_gsgs_cm90 = new TH2F("h_sumkine_kineE_gsgs_cm90", "h_sumkine_kineE_gsgs_cm90;E_{kine} [MeV];sum_kineE [MeV]", 160, 0, 80, 160, 0, 80);
   TH2F *h_sumkine_verz_cut12c_ela = new TH2F("h_sumkine_verz_cut12c_ela", "h_sumkine_verz_gsgs;vertex_z [mm];sum_kineE [MeV]", 121, -10, 1200, 160, 0, 80);
   TH2F *h_sumkine_verz_gsgs = new TH2F("h_sumkine_verz_gsgs", "h_sumkine_verz_gsgs;vertex_z [mm];sum_kineE [MeV]", 121, -10, 1200, 160, 0, 80);

   // ... Beam energy estimation
   TH1D *h_Ebeam_gsgs = new TH1D("h_Ebeam_gsgs", "h_Ebeam_gsgs;E_{beam} [MeV]", 70, 0, 70);
   TH1D *h_Ebeam_gsgs_cm50 = new TH1D("h_Ebeam_gsgs_cm50", "h_Ebeam_gsgs_cm50;E_{beam} [MeV]", 70, 0, 70);
   TH1D *h_Ebeam_gsgs_cm60 = new TH1D("h_Ebeam_gsgs_cm60", "h_Ebeam_gsgs_cm60;E_{beam} [MeV]", 70, 0, 70);
   TH1D *h_Ebeam_gsgs_cm70 = new TH1D("h_Ebeam_gsgs_cm70", "h_Ebeam_gsgs_cm70;E_{beam} [MeV]", 70, 0, 70);
   TH1D *h_Ebeam_gsgs_cm80 = new TH1D("h_Ebeam_gsgs_cm80", "h_Ebeam_gsgs_cm80;E_{beam} [MeV]", 70, 0, 70);
   TH1D *h_Ebeam_gsgs_cm90 = new TH1D("h_Ebeam_gsgs_cm90", "h_Ebeam_gsgs_cm90;E_{beam} [MeV]", 70, 0, 70);

   TH2F *h_ver_Ebeam_gsgs = new TH2F("h_ver_Ebeam_gsgs", "h_ver_Ebeam_gsgs;vertex z [mm];E_{re} [MeV]", 121, -10, 1200, 160, 0, 80);

   TH2F *h_sumkine_ver_Ebeam_cut12c_ela = new TH2F("h_sumkine_ver_Ebeam_cut12c_ela", "h_sumkine_Ebeam_gsgs;E_{beam} [MeV];sum_kineE [MeV]", 425, 0, 85, 425, 0, 85);
   TH2F *h_sumkine_Ebeam_gsgs = new TH2F("h_sumkine_Ebeam_gsgs", "h_sumkine_Ebeam_gsgs;E_{beam} [MeV];sum_kineE [MeV]", 160, 0, 80, 160, 0, 80);
   TH2F *h_sumkine_Ebeam_gsgs_cm90 = new TH2F("h_sumkine_Ebeam_gsgs_cm90", "h_sumkine_Ebeam_gsgs_cm90;E_{beam} [MeV];sum_kineE [MeV]", 160, 0, 80, 160, 0, 80);
   TH2F *h_sumkine_ver_Ebeam_gsgs = new TH2F("h_sumkine_ver_Ebeam_gsgs", "h_sumkine_ver_Ebeam_gsgs;E_{beam} [MeV];sum_kineE [MeV]", 160, 0, 80, 160, 0, 80);

   // ... reaction energy
   TH1D *h_Ebcm_gsgs = new TH1D("h_Ebcm_gsgs", "h_Ebcm_gsgs;E_{bc} [MeV]", 80, 0, 40);
   TH1D *h_Ebcm_gsgs_cm50 = new TH1D("h_Ebcm_gsgs_cm50", "h_Ebcm_gsgs_cm50;E_{bc} [MeV]", 80, 0, 40);
   TH1D *h_Ebcm_gsgs_cm60 = new TH1D("h_Ebcm_gsgs_cm60", "h_Ebcm_gsgs_cm60;E_{bc} [MeV]", 80, 0, 40);
   TH1D *h_Ebcm_gsgs_cm70 = new TH1D("h_Ebcm_gsgs_cm70", "h_Ebcm_gsgs_cm70;E_{bc} [MeV]", 80, 0, 40);
   TH1D *h_Ebcm_gsgs_cm80 = new TH1D("h_Ebcm_gsgs_cm80", "h_Ebcm_gsgs_cm80;E_{bc} [MeV]", 80, 0, 40);
   TH1D *h_Ebcm_gsgs_cm90 = new TH1D("h_Ebcm_gsgs_cm90", "h_Ebcm_gsgs_cm90;E_{bc} [MeV]", 80, 0, 40);

   TH1D *h_Ebcm_gsgs_cm90_cs = new TH1D("h_Ebcm_gsgs_cm90_cs", "h_Ebcm_gsgs_cm90;E_{bc} [MeV]", hEbin * 10, 0, Emax);
   TH2F *h_Ebcm_DeltaE_gsgs_cm90 = new TH2F("h_Ebcm_DeltaE_gsgs_cm90", "h_Ebcm_DeltaE_gsgs_cm90;E_{beam.cm} [MeV];#DeltaE [MeV]", 80, 0, 40, 200, -5, 15);

   TH2F *h_Ebcm_theta_gsgs = new TH2F("h_Ebcm_theta_gsgs", "h_Ebcm_theta_gsgs;E_{beam.cm} [MeV];#theta [deg]", nE, 0, Emax, nTheta, 0, 180);
   TH2F *h_Ebcm_theta1_gsgs = new TH2F("h_Ebcm_theta1_gsgs", "h_Ebcm_theta1_gsgs;E_{beam.cm} [MeV];#theta [deg]", nE, 0, Emax, nTheta, 0, 180);
   TH2F *h_Ebcm_theta2_gsgs = new TH2F("h_Ebcm_theta2_gsgs", "h_Ebcm_theta2_gsgs;E_{beam.cm} [MeV];#theta [deg]", nE, 0, Emax, nTheta, 0, 180);
   TH2F *h_Ebcm_theta_all_gsgs = new TH2F("h_Ebcm_theta_all_gsgs", "h_Ebcm_theta_all_gsgs;E_{beam.cm} [MeV];#theta [deg]", nE, 0, Emax, nTheta, 0, 180);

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
   TH2F *h_Esmall_range = new TH2F("h_ESmallVTotalRange", "h_ESmallVTotalRange", 500, 0, 1030, 1600, 0, 160000);
   TH2F *h_Ebig_rangebig = new TH2F("h_EBigVBigRange", "h_EBigVBigRange", 500, 0, 1030, 1600, 0, 160000);

   // ... index hist.
#ifdef vertex_depth
   std::vector<TH1D*> h_verz_gsgs_index(n_group);
   std::vector<TH1D*> h_verz_gsex_index(n_group);
   std::vector<TH1D*> h_verz_exex_index(n_group);
   std::vector<TH2F*> h_verxy_gsgs_index(n_group);
   std::vector<TH2F*> h_verxy_gsex_index(n_group);
   std::vector<TH2F*> h_verxy_exex_index(n_group);
   std::vector<TH2F*> h_kineE_thetalab_gsgs_index(n_group);
   std::vector<TH2F*> h_kineE_thetalab_gsex_index(n_group);
   std::vector<TH2F*> h_kineE_thetalab_exex_index(n_group);
   std::vector<TH2F*> h_thetalab_thetalab_gsgs_index(n_group);
   std::vector<TH2F*> h_thetalab_thetalab_gsex_index(n_group);
   std::vector<TH2F*> h_thetalab_thetalab_exex_index(n_group);

   for (int i = 0; i < n_group; i++){
      if (i == n_group - 1){
         h_verz_gsgs_index[i] 
            = new TH1D("h_verz_gsgs_index_other", "h_verz_gsgs_z_others;Vertex Z [mm]", 112, -10, 1010);
         h_verz_gsex_index[i] 
            = new TH1D("h_verz_gsex_index_other", "h_verz_gsex_z_others;Vertex Z [mm]", 112, -10, 1010);
         h_verz_exex_index[i] 
            = new TH1D("h_verz_exex_index_other", "h_verz_exex_z_others;Vertex Z [mm]", 112, -10, 1010);
         h_verxy_gsgs_index[i] 
            = new TH2F("h_verxy_gsgs_index_other", "h_verxy_gsgs_z_others;Vertex X [mm];Vertex Y [mm]", 50, -50, 50, 50, -50, 50);
         h_verxy_gsex_index[i] 
            = new TH2F("h_verxy_gsex_index_other", "h_verxy_gsex_z_others;Vertex X [mm];Vertex Y [mm]", 50, -50, 50, 50, -50, 50);
         h_verxy_exex_index[i] 
            = new TH2F("h_verxy_exex_index_other", "h_verxy_exex_z_others;Vertex X [mm];Vertex Y [mm]", 50, -50, 50, 50, -50, 50);
         h_kineE_thetalab_gsgs_index[i] 
            = new TH2F("h_kineE_thetalab_gsgs_index_other","h_kineE_gsgs_thetalab_z_others;#theta_{LAB} [deg];roughKinE [MeV]", 100, 0, 100, 700, 0, 70);
         h_kineE_thetalab_gsex_index[i] 
            = new TH2F("h_kineE_thetalab_gsex_index_other","h_kineE_gsex_thetalab_z_others;#theta_{LAB} [deg];roughKinE [MeV]", 100, 0, 100, 700, 0, 70);
         h_kineE_thetalab_exex_index[i] 
            = new TH2F("h_kineE_thetalab_exex_index_other","h_kineE_exex_thetalab_z_others;#theta_{LAB} [deg];roughKinE [MeV]", 100, 0, 100, 700, 0, 70);
         h_thetalab_thetalab_gsgs_index[i]
            = new TH2F("h_thetalab_thetalab_gsgs_index_other","h_thetalab_thetalab_gsgs_z_others;#theta_{LAB} [deg];#theta_{LAB} [deg]", 200, 0, 100, 200, 0, 100);
         h_thetalab_thetalab_gsex_index[i]
            = new TH2F("h_thetalab_thetalab_gsex_index_other","h_thetalab_thetalab_gsex_z_others;#theta_{LAB} [deg];#theta_{LAB} [deg]", 200, 0, 100, 200, 0, 100);
         h_thetalab_thetalab_exex_index[i]
            = new TH2F("h_thetalab_thetalab_exex_index_other","h_thetalab_thetalab_exex_z_others;#theta_{LAB} [deg];#theta_{LAB} [deg]", 200, 0, 100, 200, 0, 100);
      }
      else {
         h_verz_gsgs_index[i] 
            = new TH1D(Form("h_verz_gsgs_index_%d", i),
               Form("h_verz_gsgs_z_%d--%d;Vertex Z [mm]", i*100, (i+1)*100), 112, -10, 1010);
         h_verz_gsex_index[i] 
            = new TH1D(Form("h_verz_gsex_index_%d", i),
               Form("h_verz_gsex_z_%d--%d;Vertex Z [mm]", i*100, (i+1)*100), 112, -10, 1010);
         h_verz_exex_index[i] 
            = new TH1D(Form("h_verz_exex_index_%d", i), 
               Form("h_verz_exex_z_%d--%d;Vertex Z [mm]", i*100, (i+1)*100), 112, -10, 1010);
         h_verxy_gsgs_index[i] 
            = new TH2F(Form("h_verxy_gsgs_index_%d", i),
               Form("h_verxy_gsgs_z_%d--%d;Vertex X [mm];Vertex Y [mm]", i*100, (i+1)*100), 50, -50, 50, 50, -50, 50);
         h_verxy_gsex_index[i] 
            = new TH2F(Form("h_verxy_gsex_index_%d", i),
               Form("h_verxy_gsex_z_%d--%d;Vertex X [mm];Vertex Y [mm]", i*100, (i+1)*100), 50, -50, 50, 50, -50, 50);
         h_verxy_exex_index[i] 
            = new TH2F(Form("h_verxy_exex_index_%d", i),
               Form("h_verxy_exex_z_%d--%d;Vertex X [mm];Vertex Y [mm]", i*100, (i+1)*100), 50, -50, 50, 50, -50, 50);
         h_kineE_thetalab_gsgs_index[i] 
            = new TH2F(Form("h_kineE_thetalab_gsgs_index_%d", i),
               Form("h_kineE_thetalab_gsgs_z_%d--%d;#theta_{LAB} [deg];roughKinE [MeV]", i*100, (i+1)*100), 100, 0, 100, 700, 0,70);
         h_kineE_thetalab_gsex_index[i] 
            = new TH2F(Form("h_kineE_thetalab_gsex_index_%d", i),
               Form("h_kineE_thetalab_gsex_z_%d--%d;#theta_{LAB} [deg];roughKinE [MeV]", i*100, (i+1)*100), 100, 0, 100, 700, 0, 70);
         h_kineE_thetalab_exex_index[i] 
            = new TH2F(Form("h_kineE_thetalab_exex_index_%d", i),
               Form("h_kineE_thetalab_exex_z_%d--%d;#theta_{LAB} [deg];roughKinE [MeV]", i*100, (i+1)*100), 100, 0, 100, 700, 0, 70);
         h_thetalab_thetalab_gsgs_index[i]
            = new TH2F(Form("h_thetalab_thetalab_gsgs_index_%d", i),
               Form("h_thetalab_thetalab_gsgs_z_%d--%d;#theta_{LAB} [deg];#theta_{LAB} [deg]", i*100, (i+1)*100), 200, 0, 100, 200, 0, 100);
         h_thetalab_thetalab_gsex_index[i]
            = new TH2F(Form("h_thetalab_thetalab_gsex_index_%d", i),
               Form("h_thetalab_thetalab_gsex_z_%d--%d;#theta_{LAB} [deg];#theta_{LAB} [deg]", i*100, (i+1)*100), 200, 0, 100, 200, 0, 100);
         h_thetalab_thetalab_exex_index[i]
            = new TH2F(Form("h_thetalab_thetalab_exex_index_%d", i),
               Form("h_thetalab_thetalab_exex_z_%d--%d;#theta_{LAB} [deg];#theta_{LAB} [deg]", i*100, (i+1)*100), 200, 0, 100, 200, 0, 100);
      }
   }

#endif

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

         h_philab_philab->Fill(track_phi[0], track_phi[1]);
         h_philab1->Fill(track_phi[0]);
         h_philab2->Fill(track_phi[1]);
         h_philab->Fill(track_phi[0]);
         h_philab->Fill(track_phi[1]);
         ave_phi = (track_phi[0] + track_phi[1])/2;
         h_ave_philab->Fill(ave_phi);
         dif_phi = abs(track_phi[0] - track_phi[1])-180;
         h_dif_philab->Fill(dif_phi);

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

         h_rmax->Fill(r_max);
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
               if (kine_comp_b){
                  auto braggCurve = track.GetBraggCurve();
                  if (braggCurve.RangeValues.size() > 0){
                     vertexPoint2.SetXYZ(braggCurve.vertexX, braggCurve.vertexY, braggCurve.vertexZ);
                  }
                  /*
                  if (abs(vertexPoint2.R() - 1000.0) <= 1){
                     std::cout << " vertexPoint2 check. run: " << runNum << ", event: " << i << ", itrack: " << itrack << std::endl;
                     std::cout << "    vertexPoint  = (" << vertexPoint.X() << ", " << vertexPoint.Y() << ", " << vertexPoint.Z() << ")" << std::endl;
                     std::cout << "    vertexPoint2 = (" << vertexPoint2.X() << ", " << vertexPoint2.Y() << ", " << vertexPoint2.Z() << ")" << std::endl;
                  }
                  */
               }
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
         if(abs(abs(track_phi[0] - track_phi[1]) - 180) < del_phi){
            // pid
            for (Int_t k = 0; k < ntrack; k++){
               if (cut12c->IsInside(track_range[k], track_charge[k])) {
                  //                  std::cout << "event num:" << i << ", tracks: " << ntrack << ", track: "<< k << ", particle: 12c " << std::endl;
                  track_12c[k]=true;
               }
            }
            // fill to histograms
            h_philab_philab_cutphi -> Fill(track_phi[0], track_phi[1]);
            h_philab1_cutphi->Fill(track_phi[0]);
            h_philab2_cutphi->Fill(track_phi[1]);
            h_philab_cutphi->Fill(track_phi[0]);
            h_philab_cutphi->Fill(track_phi[1]);
            h_ave_philab_cutphi->Fill(ave_phi);
            h_dif_philab_cutphi->Fill(dif_phi);
            if (ntrack == 2){
               if (track_12c[0] && track_12c[1]){
                  Double_t sum_theta = track_theta[0] + track_theta[1];
                  Double_t theta_sma = -200;
                  Double_t theta_big = 200;
                  h_kineE_thetalab_carbon->Fill(track_theta[0], vertex_KinE[0]);
                  h_kineE_thetalab_carbon->Fill(track_theta[1], vertex_KinE[1]);
                  h_thetalab_thetalab_cut12c_ela->Fill(track_theta[0], track_theta[1]);
                  h_philab_philab_12c12c->Fill(track_phi[0], track_phi[1]);
                  h_philab1_12c12c->Fill(track_phi[0]);
                  h_philab2_12c12c->Fill(track_phi[1]);
                  h_philab_12c12c->Fill(track_phi[0]);
                  h_philab_12c12c->Fill(track_phi[1]);
                  h_sum_theta_cut12c_ela->Fill(sum_theta);
                  h_ave_philab_12c12c->Fill(ave_phi);
                  h_dif_philab_12c12c->Fill(dif_phi);
                  h_rmax_12c->Fill(r_max);
                  if(r_tri_12c > r_max && r_max > 0){
                     r_tri_12c = r_max;
                  }
                  if(r_max > max_r_max_12c){
                     max_r_max_12c = r_max;
                  }
                  if(track_theta[0] <= track_theta[1]){
                     theta_sma = track_theta[0];
                     theta_big = track_theta[1];
                  }
                  else if(track_theta[1] < track_theta[0]){
                     theta_sma = track_theta[1];
                     theta_big = track_theta[0];
                  }
                  n_12c12c ++;
                  if(tracks_vertex){
                     h_verxy_cut12c_ela -> Fill(vtx, vty);
                     h_verz_cut12c_ela -> Fill(vtz);
                     Ebeam = est_Ebeam(Ebeam_para, vtz);
                     Ebeam_cm = Ebeam/2.0;
                     SumkineE = vertex_KinE[0] + vertex_KinE[1];
                     DeltaE = Ebeam - SumkineE;
                     h_philab_philab_12c12c_ver->Fill(track_phi[0], track_phi[1]);
                     h_philab1_12c12c_ver->Fill(track_phi[0]);
                     h_philab2_12c12c_ver->Fill(track_phi[1]);
                     h_philab_12c12c_ver->Fill(track_phi[0]);
                     h_philab_12c12c_ver->Fill(track_phi[1]);
                     h_ave_philab_12c12c_ver->Fill(ave_phi);
                     h_dif_philab_12c12c_ver->Fill(dif_phi);
                     h_sumkine_verz_cut12c_ela->Fill(vtz, SumkineE);
                     h_sumkine_ver_Ebeam_cut12c_ela->Fill(Ebeam, SumkineE);
                     h_kineE_range_cut12c_ela->Fill(vertex_range[0], vertex_KinE[0]);
                     h_kineE_range_cut12c_ela->Fill(vertex_range[1], vertex_KinE[1]);
                     h_dE_12c->Fill(DeltaE);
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
                     if (!kine_comp_b){
                        h_sumkine_kineE_gsgs->Fill(SumkineE, vertex_KinE[0]);
                        h_sumkine_kineE_gsgs->Fill(SumkineE, vertex_KinE[1]);
                     }
                     if(tracks_vertex){
                        h_sum_theta_gsgs -> Fill(sum_theta);
                        h_verz_gsgs->Fill(vtz);
                        h_verxy_gsgs->Fill(vtx, vty);
                        h_Ebeam_gsgs->Fill(Ebeam);
                        h_Ebcm_gsgs->Fill(Ebeam_cm);
                        h_thetalab_thetalab_gsgs->Fill(track_theta[0], track_theta[1]);
                        h_dif_thetalab_gsgs->Fill(track_theta[0] - track_theta[1]);
                        h_philab_philab_gsgs->Fill(track_phi[0], track_phi[1]);
                        h_philab1_gsgs->Fill(track_phi[0]);
                        h_philab2_gsgs->Fill(track_phi[1]);
                        h_philab_gsgs->Fill(track_phi[0]);
                        h_philab_gsgs->Fill(track_phi[1]);
                        h_ave_philab_gsgs->Fill(ave_phi);
                        h_dif_philab_gsgs->Fill(dif_phi);
                        h_dE_gsgs->Fill(DeltaE);
                        h_kineE_thetalab_gsgs -> Fill(track_theta[0], vertex_KinE[0]);
                        h_kineE_thetalab_gsgs -> Fill(track_theta[1], vertex_KinE[1]);
                        h_kineE_range_gsgs->Fill(vertex_range[0], vertex_KinE[0]);
                        h_kineE_range_gsgs->Fill(vertex_range[1], vertex_KinE[1]);
                        h_ver_Ebeam_gsgs->Fill(vtz, Ebeam);
                        h_Ebcm_theta_gsgs->Fill(Ebeam_cm, theta_sma*2);
                        h_Ebcm_theta1_gsgs->Fill(Ebeam_cm, track_theta[0]*2);
                        h_Ebcm_theta2_gsgs->Fill(Ebeam_cm, track_theta[1]*2);
                        h_Ebcm_theta_all_gsgs->Fill(Ebeam_cm, track_theta[0]*2);
                        h_Ebcm_theta_all_gsgs->Fill(Ebeam_cm, track_theta[1]*2);
                        if(Ebeam_cm > 30 ){
                           h_ave_philab_gsgs_Ere->Fill(ave_phi);
                        }
                        if(!kine_comp_b){
                           h_sumkine_verz_gsgs->Fill(vtz, SumkineE);
                           h_sumkine_Ebeam_gsgs->Fill(Ebeam, SumkineE);
                        }
                        else if (kine_comp_b){
                           h_sumkine_verz_gsgs->Fill(vtz, SumkineE);
                           h_sumkine_Ebeam_gsgs->Fill(Ebeam, track_KinE[0] + track_KinE[1]);
                           h_sumkine_ver_Ebeam_gsgs->Fill(Ebeam, SumkineE);
                           h_sumkine_kineE_gsgs->Fill(track_KinE[0] + track_KinE[1], track_KinE[0]);
                           h_sumkine_kineE_gsgs->Fill(track_KinE[0] + track_KinE[1], track_KinE[1]);
                           h_sumkine_kineE_ver_gsgs->Fill(SumkineE, vertex_KinE[0]);
                           h_sumkine_kineE_ver_gsgs->Fill(SumkineE, vertex_KinE[1]);
                        }
                        if ((track_theta[0] > 23 && track_theta[0] < 27) || (track_theta[1] > 23 && track_theta[1] < 27)){
                           h_thetalab_thetalab_gsgs_cm50 -> Fill(track_theta[0], track_theta[1]);
                           h_verz_gsgs_cm50 -> Fill(vtz);
                           h_Ebeam_gsgs_cm50->Fill(Ebeam);
                           h_Ebcm_gsgs_cm50->Fill(Ebeam_cm);
                        }
                        if ((track_theta[0] > 28 && track_theta[0] < 32) || (track_theta[1] > 28 && track_theta[1] < 32)){
                           h_thetalab_thetalab_gsgs_cm60 -> Fill(track_theta[0], track_theta[1]);
                           h_verz_gsgs_cm60 -> Fill(vtz);
                           h_Ebeam_gsgs_cm60->Fill(Ebeam);
                           h_Ebcm_gsgs_cm60->Fill(Ebeam_cm);
                        }
                        if ((track_theta[0] > 33 && track_theta[0] < 37) || (track_theta[1] > 33 && track_theta[1] < 37)){
                           h_thetalab_thetalab_gsgs_cm70 -> Fill(track_theta[0], track_theta[1]);
                           h_verz_gsgs_cm70 -> Fill(vtz);
                           h_Ebeam_gsgs_cm70->Fill(Ebeam);
                           h_Ebcm_gsgs_cm70->Fill(Ebeam_cm);
                        }
                        if ((track_theta[0] > 38 && track_theta[0] < 42) || (track_theta[1] > 38 && track_theta[1] < 42)){
                           h_thetalab_thetalab_gsgs_cm80 -> Fill(track_theta[0], track_theta[1]);
                           h_verz_gsgs_cm80 -> Fill(vtz);
                           h_Ebeam_gsgs_cm80->Fill(Ebeam);
                           h_Ebcm_gsgs_cm80->Fill(Ebeam_cm);
                        }
                        if ((track_theta[0] > 43 && track_theta[0] < 47) || (track_theta[1] > 43 && track_theta[1] < 47)){
                           h_verz_gsgs_cm90 -> Fill(vtz);
                           h_Ebeam_gsgs_cm90->Fill(Ebeam);
                           h_Ebcm_gsgs_cm90->Fill(Ebeam_cm);
                           h_thetalab_thetalab_gsgs_cm90 -> Fill(track_theta[0], track_theta[1]);
                           h_sumkine_kineE_gsgs_cm90->Fill(SumkineE, vertex_KinE[0]);
                           h_sumkine_kineE_gsgs_cm90->Fill(SumkineE, vertex_KinE[1]);
                           h_sumkine_Ebeam_gsgs_cm90->Fill(Ebeam, SumkineE);

                           h_philab_philab_gsgs_cm90 -> Fill(track_phi[0], track_phi[1]);
                           h_Ebcm_DeltaE_gsgs_cm90->Fill(Ebeam_cm, DeltaE);
                           h_Ebcm_gsgs_cm90_cs->Fill(Ebeam_cm);
                        }
#ifdef vertex_depth
                        h_verz_gsgs_index[vindex] -> Fill(vtz);
                        h_verxy_gsgs_index[vindex] -> Fill(vtx, vty);
                        h_thetalab_thetalab_gsgs_index[vindex] -> Fill(track_theta[0], track_theta[1]);
                        // For using new kinematics energy by calculation of new range from vertex to last point of track
                        h_kineE_thetalab_gsgs_index[vindex] -> Fill(track_theta[0], vertex_KinE[0]);
                        h_kineE_thetalab_gsgs_index[vindex] -> Fill(track_theta[1], vertex_KinE[1]);
#endif
                     }
                  } 
                  //                  else if (theta_gsex->IsInside(track_theta[0],track_theta[1])){
                  //                  else if (theta_gsex->IsInside(track_theta[0],track_theta[1]) && kine_gsex_cut->IsInside(Ebeam, vertex_KinE[0] + vertex_KinE[1])){
                  //                  else if (kine_gsex_cut->IsInside(Ebeam, SumkineE)){
                  else if (DeltaE > 2.25 && DeltaE <= 7.00){
                     h_sum_theta_gsex -> Fill(sum_theta);
                     h_kineE_thetalab_gsex -> Fill(track_theta[0], vertex_KinE[0]);
                     h_kineE_thetalab_gsex -> Fill(track_theta[1], vertex_KinE[1]);
                     //                     h_thetalab_thetalab_gsex -> Fill(track_theta[0], track_theta[1]);
                     if(tracks_vertex){
                        h_verxy_gsex -> Fill(vtx, vty);
                        h_verz_gsex -> Fill(vtz);
                        h_thetalab_thetalab_gsex -> Fill(track_theta[0], track_theta[1]);
                        h_philab_philab_gsex -> Fill(track_phi[0], track_phi[1]);
                        h_philab1_gsex->Fill(track_phi[0]);
                        h_philab2_gsex->Fill(track_phi[1]);
                        h_philab_gsex->Fill(track_phi[0]);
                        h_philab_gsex->Fill(track_phi[1]);
                        h_ave_philab_gsex->Fill(ave_phi);
                        h_dif_philab_gsex->Fill(dif_phi);
                        h_dE_gsex->Fill(DeltaE);
#ifdef vertex_depth
                        h_verz_gsex_index[vindex] -> Fill(vtz);
                        h_verxy_gsex_index[vindex] -> Fill(vtx, vty);
                        h_thetalab_thetalab_gsex_index[vindex] -> Fill(track_theta[0], track_theta[1]);
                        // For using new kinematics energy by calculation of new range from vertex to last point of track
                        h_kineE_thetalab_gsex_index[vindex] -> Fill(track_theta[0], vertex_KinE[0]);
                        h_kineE_thetalab_gsex_index[vindex] -> Fill(track_theta[1], vertex_KinE[1]);
#endif
                     }
                  }
                  //                  else if (theta_exex->IsInside(track_theta[0], track_theta[1])){
                  //                  else if (theta_exex->IsInside(track_theta[0], track_theta[1]) && kine_exex_cut->IsInside(Ebeam, vertex_KinE[0] + vertex_KinE[1])){
                  //                  else if (kine_exex_cut->IsInside(Ebeam, SumkineE)){
                  else if (DeltaE > 7.00 && DeltaE < 13.00){
                     h_sum_theta_exex -> Fill(sum_theta);
                     h_kineE_thetalab_exex -> Fill(track_theta[0], vertex_KinE[0]);
                     h_kineE_thetalab_exex -> Fill(track_theta[1], vertex_KinE[1]);            
                     //                     h_thetalab_thetalab_exex -> Fill(track_theta[0], track_theta[1]);
                     if(tracks_vertex){
                        h_verxy_exex -> Fill(vtx, vty);
                        h_verz_exex -> Fill(vtz);
                        h_thetalab_thetalab_exex -> Fill(track_theta[0], track_theta[1]);
                        h_philab_philab_exex -> Fill(track_phi[0], track_phi[1]);
                        h_philab1_exex->Fill(track_phi[0]);
                        h_philab2_exex->Fill(track_phi[1]);
                        h_philab_exex->Fill(track_phi[0]);
                        h_philab_exex->Fill(track_phi[1]);
                        h_ave_philab_exex->Fill(ave_phi);
                        h_dif_philab_exex->Fill(dif_phi);
                        h_dE_exex->Fill(DeltaE);
#ifdef vertex_depth
                        h_verz_exex_index[vindex] -> Fill(vtz);
                        h_verxy_exex_index[vindex] -> Fill(vtx, vty);
                        h_thetalab_thetalab_exex_index[vindex] -> Fill(track_theta[0], track_theta[1]);
                        // For using new kinematics energy by calculation of new range from vertex to last point of track
                        h_kineE_thetalab_exex_index[vindex] -> Fill(track_theta[0], vertex_KinE[0]);
                        h_kineE_thetalab_exex_index[vindex] -> Fill(track_theta[1], vertex_KinE[1]);
#endif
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

   // Rebin for Ere vs theta
   TH2F *h_Ebcm_theta_gsgs_rebin = Rebin2DCentering(h_Ebcm_theta_gsgs, re_dE, re_dtheta, "h_Ebcm_theta_gsgs_rebin", 20, 90);
   TH2F *h_Ebcm_theta1_gsgs_rebin = Rebin2DCentering(h_Ebcm_theta1_gsgs, re_dE, re_dtheta, "h_Ebcm_theta1_gsgs_rebin", 20, 90);
   TH2F *h_Ebcm_theta2_gsgs_rebin = Rebin2DCentering(h_Ebcm_theta2_gsgs, re_dE, re_dtheta, "h_Ebcm_theta2_gsgs_rebin", 20, 90);
   TH2F *h_Ebcm_theta_all_gsgs_rebin = Rebin2DCentering(h_Ebcm_theta_all_gsgs, re_dE, re_dtheta, "h_Ebcm_theta_all_gsgs_rebin", 20, 90);

#ifdef rough_cross
   std::cout << "Starting cross-section calculation." << std::string(10, ' ') << "\r" << std::flush;
   // start point
   const Double_t theta_min = 43.0 * 2 * TMath::DegToRad();
   const Double_t theta_max = 47.0 * 2 * TMath::DegToRad();
   const Double_t domega = 2 * TMath::Pi() * (std::cos(theta_min) - std::cos(theta_max));
   //   std::cout << std::setprecision(4) << "debug: for cross rho = " << rho << " /(mb*mm), dE = " << dE << " MeV" << std::endl;
   for (Int_t i = 0; i < Ebin; i++){
      //      Int_t nbin = Ebin - i +1;
      Double_t Y = 0;
      Double_t dz = -1;
      Double_t Etem = -1;
      Double_t sigm = -1;
      Double_t err_sigm = -1;
      Etem = Emax - dE * i;
      if (est_vertz(vertz_para, 2 * Etem) < 0 && est_vertz(vertz_para, 2 * (Etem - dE)) < 0){
         continue;
      }
      else if (est_vertz(vertz_para, 2 * Etem) < 0){
         dz = est_vertz(vertz_para, 2 * (Etem - dE));
      }
      else {
         dz = est_vertz(vertz_para, 2 * (Etem - dE)) - est_vertz(vertz_para, 2 * Etem);
      }
      //      std::cout << "debug: for cross i = " << i << ", Etem = " << Etem << ", Elab = " << Etem * 2 << ", z = " << est_vertz(vertz_para, 2 * Etem) << std::endl;
      /*
      if (nbin != h_Ebcm_gsgs_cm90_cs -> FindBin(Etem)){
         std::cout << "Somthing worng with nbin in cross-section calculation!! i: " << i << ", Etem: " << Etem << ", dz: " << dz
                     << ", nbin: " << nbin << ", findbin: " << h_Ebcm_gsgs_cm90_cs -> FindBin(Etem) << std::endl;
      }
      */
      Y = h_Ebcm_gsgs_cm90_cs -> Integral(h_Ebcm_gsgs_cm90_cs -> FindBin(Etem - dE), h_Ebcm_gsgs_cm90_cs -> FindBin(Etem));
      /*
      std::cout << "debug: cross-section calculation!! i: " << i << ", Etem: " << Etem << ", z = " << est_vertz(vertz_para, 2 * Etem)
                  << ", z' = " << est_vertz(vertz_para, 2 * (Etem - dE)) << ", dz: " << dz << "Y = " << Y << std::endl;
      std::cout << "debug: for cross i = " << i << ", Etem = " << Etem << ", Elab = " << Etem * 2 
                  << ", z = " << est_vertz(vertz_para, 2 * Etem) << ", start bin = " << h_Ebcm_gsgs_cm90_cs -> FindBin(Etem) 
                  << ", endbin = " << h_Ebcm_gsgs_cm90_cs -> FindBin(Etem -dE) << ", Y = " << Y << std::endl;
      */
      sigm = Y / n_b / rho / dz / domega;
      err_sigm = TMath::Sqrt(Y) / n_b / rho / dz / domega;
      /*
      std::cout << "debug: cross-section calculation!! i: " << i << ", Y: " << Y << ", n_b: " << n_b << ", rho: " << rho
                  << ", dz: " << dz << ", domega: " << domega << ", Y: " << Y << ", sigm: " << sigm << std::endl;
      */
      sig_E_old[0].push_back(Etem - dE /2);
      sig_E_old[1].push_back(sigm);
      sig_E_old[2].push_back(err_sigm);
   }
   /*
   if (Ebin != sig_E.at(0).size()){
      std::cout << "Somthing worng with n_data in cross-section calculation!! Ebin: " << Ebin << ", sig_E: " << sig_E.at(0).size() << std::endl;
   }
   */
   TGraph *sigma_Ebcm_gsgs_cm90 =
      new TGraph(sig_E_old.at(0).size(), sig_E_old.at(0).data(), sig_E_old.at(1).data());
   TGraphErrors *sigma_Ebcm_gsgs_cm90_e = 
      new TGraphErrors(sig_E_old.at(0).size(), sig_E_old.at(0).data(), sig_E_old.at(1).data(), 0, sig_E_old.at(2).data());
   //   TGraph *sigma_Ebcm_gsgs_cm90_sub = (TGraph*) sigma_Ebcm_gsgs_cm90 -> Clone("sigma_Ebcm_gsgs_cm90_sub");

   // need to check the code from here

   // Make clone histogram which is same as bin arrangement
   TH2F *h_cross_gsgs = static_cast<TH2F*>(h_Ebcm_theta_gsgs_rebin->Clone("h_cross_gsgs"));
   h_cross_gsgs->Reset();
   h_cross_gsgs->SetDirectory(0);
   h_cross_gsgs->SetTitle("Differential cross section (gsgs);" "Reaction energy (c.m.) [MeV];""#theta_{c.m.} [deg];""d#sigma/d#Omega [mb/sr]");
   //  Check the hist
   if (!h_cross_gsgs->GetSumw2N()){
      h_cross_gsgs->Sumw2();
   }

   //  Get the info of x and y axis
   const TAxis *xaxis = h_Ebcm_theta_gsgs_rebin->GetXaxis();
   const TAxis *yaxis = h_Ebcm_theta_gsgs_rebin->GetYaxis();
   const Int_t nx = xaxis->GetNbins();
   const Int_t ny = yaxis->GetNbins();

   //  Get the range of energy by LISE++
   const Double_t Ecm_min = lise_data.back().second / 2.;
   const Double_t Ecm_max = lise_data.front().second / 2.;

   //  For the effective range of cross_section
   std::vector<bool> valid_cs(h_cross_gsgs->GetNcells(), false);

   if (vertz_para.size() != 6 || !std::isfinite(n_b) || n_b <= 0. || !std::isfinite(rho) || rho <= 0.) {
      std::cout << "Warning: Invalid cross-section parameters. Finishing this macro..." << std::endl << std::endl;
      //      throw std::invalid_argument("Invalid cross-section parameters");
   }

   // Loop over energy bins
   for (Int_t ix = 1; ix <= nx; ix++) {
      //  Set the range of reaction energy in c.m.
      const Double_t E_min = xaxis->GetBinLowEdge(ix);
      const Double_t E_max = xaxis->GetBinUpEdge(ix);
      //  Skip the bin out of the energy range
      if (E_min < Ecm_min || E_max > Ecm_max){
         continue;
      }

      //  Get the vertex z from energy by est_verz function
      const Double_t z_min = est_vertz(vertz_para, 2. * E_max);
      const Double_t z_max = est_vertz(vertz_para, 2. * E_min);
      const Double_t dz = z_max - z_min;
      //  Skip the bin out of the vertex z range
      if (!std::isfinite(z_min) || !std::isfinite(z_max) || z_min < 0. || dz <= 0.){
         continue;
      }

      // Loop over angle bins
      for (Int_t iy = 1; iy <= ny; iy++) {
         //  Set the range of angle in c.m., change from deg to rad, and calculate solid angle
         const Double_t theta_min = yaxis->GetBinLowEdge(iy) * TMath::DegToRad();
         const Double_t theta_max = yaxis->GetBinUpEdge(iy) * TMath::DegToRad();
         const Double_t domega = 2. * TMath::Pi() * (std::cos(theta_min) - std::cos(theta_max));
         //  Skip the solid angle out of the range
         if (!std::isfinite(domega) || domega <= 0.){
            continue;
         }
         //  Get the count and statistical error in the bin
         const Double_t Y = h_Ebcm_theta_gsgs_rebin->GetBinContent(ix, iy);
         const Double_t err_Y = h_Ebcm_theta_gsgs_rebin->GetBinError(ix, iy);

         // Calculate differential cross section and statistial error
         const Double_t sigm = Y / n_b / rho / dz / domega;
         const Double_t err_sigm = err_Y / n_b / rho / dz / domega;

         // Fill the data to new hist
         h_cross_gsgs->SetBinContent(ix, iy, sigm);
         h_cross_gsgs->SetBinError(ix, iy, err_sigm);
         valid_cs[h_cross_gsgs->GetBin(ix, iy)] = true;
      }
   }

   std::cout << "Finished cross-section calculation. Making cross-section hists" << "\r" << std::flush;

   // Make the hist for cross-section
   //  Initialize data
   for (auto &v : sig_E){
      v.clear();
   }
   //  Get the data of 90 deg
   const Int_t iy = h_cross_gsgs->GetYaxis()->FindFixBin(90.);
   //  Energy loop
   for (Int_t ix = 1; ix <= h_cross_gsgs->GetNbinsX(); ix++) {
      Int_t bin = h_cross_gsgs->GetBin(ix, iy);
      if (!valid_cs[bin]){
         continue;
      }
      const Double_t E = h_cross_gsgs->GetXaxis()->GetBinCenter(ix);
      const Double_t sigm = h_cross_gsgs->GetBinContent(ix, iy);
      const Double_t err_sigm = h_cross_gsgs->GetBinError(ix, iy);
      sig_E[0].push_back(E);
      sig_E[1].push_back(sigm);
      sig_E[2].push_back(err_sigm);
   }

   TGraphErrors *sigma_gsgs_cm90 =
      new TGraphErrors(sig_E[0].size(), sig_E[0].data(), sig_E[1].data(), nullptr, sig_E[2].data());

#endif
   // need to delete from here
   std::cout << std::string(70, ' ') << "\r" << std::endl;
   std::cout << "Need to upgrade the calculation code of cross-section." << std::endl << std::endl;
   // Change the method of calculation to use TH2F hist
   // to here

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
   //  set color
   kine_exex_0  -> SetLineColor(kRed);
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

   // set lines for cross-section
   emlin_90->SetMarkerColor(kRed);
   emlin_90->SetLineColor(kRed);
   emlin_90->SetMarkerSize(0.8);
   emlin_90->SetMarkerStyle(20);

   wiela_gsgs_90->SetMarkerColor(kViolet);
   wiela_gsgs_90->SetLineColor(kViolet);
   wiela_gsgs_90->SetMarkerSize(0.8);
   wiela_gsgs_90->SetMarkerStyle(20);

   reill_90->SetMarkerColor(kBlack);
   reill_90->SetLineColor(kBlack);
   reill_90->SetMarkerSize(0.8);
   reill_90->SetMarkerStyle(20);

   /*
   // scale hist of cross section
   TGraph *scale_gsgs_cm90 = (TGraph*) reill_90 -> Clone("scale_gsgs_cm90");
   // scale factor for cross section
   Double_t scale = 1e-1;
   //   Double_t scale = h_Ebcm_gsgs_cm90 -> GetMinimum(0.0) / TMath::MinElement(scale_gsgs_cm90->GetN(), scale_gsgs_cm90->GetY());
   Double_t gmin_ori = TMath::MinElement(scale_gsgs_cm90->GetN(), scale_gsgs_cm90->GetY()) * scale;
   Double_t gmax_ori = TMath::MaxElement(scale_gsgs_cm90->GetN(), scale_gsgs_cm90->GetY()) * scale;
   for (Int_t i = 0; i < scale_gsgs_cm90 -> GetN(); i++){
      Double_t x, y;
      scale_gsgs_cm90 -> GetPoint(i, x, y);
      scale_gsgs_cm90 -> SetPoint(i, x, y * scale);
   }
   scale_gsgs_cm90 -> SetMarkerColor(kBlack);
   scale_gsgs_cm90 -> SetMarkerStyle(20);
   scale_gsgs_cm90 -> SetMarkerSize(0.8);
   //   scale_gsgs_cm90 -> SetMinimum(gmin_ori);
   //   scale_gsgs_cm90 -> SetMaximum(gmax_ori);
   */

#ifdef nom_check
   TCanvas *c1 = new TCanvas("c1", "c1");
   c1->Divide(2,1);
   c1->cd(1);
   h_rmax->SetDirectory(0);
   h_rmax->GetXaxis()->SetTitle("Rmax [mm]");
   h_rmax->Draw();
   c1->cd(2);
   h_rmax_12c->SetDirectory(0);
   h_rmax_12c->GetXaxis()->SetTitle("Rmax [mm]");
   h_rmax_12c->Draw();

   TCanvas *c2 = new TCanvas("c2", "c2");
   c2->cd();
   h_thetalab_thetalab_cut12c_ela->SetDirectory(0);
   h_thetalab_thetalab_cut12c_ela->SetTitle(Form("Theta_LAB Theta_LAB (phi1-phi2-180 < %d, track == 2, 12c12c )", (int)del_phi));
   h_thetalab_thetalab_cut12c_ela->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_cut12c_ela->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_cut12c_ela->SetMinimum(1);
   h_thetalab_thetalab_cut12c_ela->Draw("colz");
   angle_gsgs_0->Draw("same");
   angle_gsex_0->Draw("same");
   angle_exex_0->Draw("same");
   theta_gsgs->Draw("same");
   theta_gsex->Draw("same");
   theta_exex->Draw("same");

   TCanvas *c3 = new TCanvas("c3", "c3", 1600,600);
   c3->Divide(4,1);
   c3->cd(1);
   h_sum_theta_cut12c_ela->SetDirectory(0);
   h_sum_theta_cut12c_ela->GetXaxis()->SetTitle("Sum of tracks [deg]");
   h_sum_theta_cut12c_ela->Draw();
   c3->cd(2);
   h_sum_theta_gsgs->SetDirectory(0);
   h_sum_theta_gsgs->GetXaxis()->SetTitle("Sum of tracks [deg] cut 12c gsgs");
   h_sum_theta_gsgs->Draw();
   c3->cd(3);
   h_sum_theta_gsex->SetDirectory(0);
   h_sum_theta_gsex->GetXaxis()->SetTitle("Sum of tracks [deg] cut 12c (gsex)");
   h_sum_theta_gsex->Draw();
   c3->cd(4);
   h_sum_theta_exex->SetDirectory(0);
   h_sum_theta_exex->GetXaxis()->SetTitle("Sum of tracks [deg] cut 12c (exex)");
   h_sum_theta_exex->Draw();

   TCanvas *c4 = new TCanvas("c4", "c4");
   c4->cd();
   h_sum_theta_gsgs->SetDirectory(0);
   h_sum_theta_gsgs->GetXaxis()->SetTitle("Sum of tracks [deg] cut 12c gsgs");
   h_sum_theta_gsgs->GetXaxis()->SetRangeUser(85, 100);
   h_sum_theta_gsgs->Draw();

   TCanvas *c5 = new TCanvas("c5", "c5", 1200, 1000);
   c5->Divide(4,4);
   c5->cd(1);
   h_sum_theta_cut12c_ela->SetDirectory(0);
   h_sum_theta_cut12c_ela->GetXaxis()->SetTitle("Sum of tracks [deg]");
   h_sum_theta_cut12c_ela->Draw();
   c5->cd(2);
   h_sum_theta_gsgs->SetDirectory(0);
   h_sum_theta_gsgs->GetXaxis()->SetTitle("Sum of tracks [deg] cut 12c gsgs");
   h_sum_theta_gsgs->Draw();
   c5->cd(3);
   h_sum_theta_gsex->SetDirectory(0);
   h_sum_theta_gsex->GetXaxis()->SetTitle("Sum of tracks [deg] cut 12c (gsex)");
   h_sum_theta_gsex->Draw();
   c5->cd(4);
   h_sum_theta_exex->SetDirectory(0);
   h_sum_theta_exex->GetXaxis()->SetTitle("Sum of tracks [deg] cut 12c (exex)");
   h_sum_theta_exex->Draw();
   c5->cd(5);
   h_kineE_thetalab_carbon->SetDirectory(0);
   h_kineE_thetalab_carbon->SetTitle(Form("KinE Theta_LAB (phi1-phi2-180 < %d, track ==2, 12c12c)", (int)del_phi));
   h_kineE_thetalab_carbon->GetXaxis()->SetTitle("#theta_{LAB} [deg]");
   h_kineE_thetalab_carbon->GetYaxis()->SetTitle("roughKineE [MeV]");
   gPad->SetLogz();
   h_kineE_thetalab_carbon->SetMinimum(1);
   h_kineE_thetalab_carbon->Draw("colz");
   kine_gsgs_0->Draw("same");
   kine_gsex_0->Draw("same");
   kine_exex_0->Draw("same");
   c5->cd(6);
   h_kineE_thetalab_gsgs->SetDirectory(0);
   h_kineE_thetalab_gsgs->SetTitle(Form("KinE Theta_LAB (phi1-phi2-180 < %d, track ==2, 12c12c, gsgs)", (int)del_phi));
   h_kineE_thetalab_gsgs->GetXaxis()->SetTitle("#theta_{LAB} [deg]");
   h_kineE_thetalab_gsgs->GetYaxis()->SetTitle("roughKineE [MeV]");
   gPad->SetLogz();
   h_kineE_thetalab_gsgs->SetMinimum(1);
   h_kineE_thetalab_gsgs->Draw("colz");
   kine_gsgs_0->Draw("same");
   kine_gsex_0->Draw("same");
   kine_exex_0->Draw("same");
   c5->cd(7);
   h_kineE_thetalab_gsex->SetDirectory(0);
   h_kineE_thetalab_gsex->SetTitle(Form("KinE Theta_LAB (phi1-phi2-180 < %d, track ==2, 12c12c, gsex)", (int)del_phi));
   h_kineE_thetalab_gsex->GetXaxis()->SetTitle("#theta_{LAB} [deg]");
   h_kineE_thetalab_gsex->GetYaxis()->SetTitle("roughKineE [MeV]");
   gPad->SetLogz();
   h_kineE_thetalab_gsex->SetMinimum(1);
   h_kineE_thetalab_gsex->Draw("colz");
   kine_gsgs_0->Draw("same");
   kine_gsex_0->Draw("same");
   kine_exex_0->Draw("same");
   c5->cd(8);
   h_kineE_thetalab_exex->SetDirectory(0);
   h_kineE_thetalab_exex->SetTitle(Form("KinE Theta_LAB (phi1-phi2-180 < %d, track ==2, 12c12c, exex)", (int)del_phi));
   h_kineE_thetalab_exex->GetXaxis()->SetTitle("#theta_{LAB} [deg]");
   h_kineE_thetalab_exex->GetYaxis()->SetTitle("roughKineE [MeV]");
   gPad->SetLogz();
   h_kineE_thetalab_exex->SetMinimum(1);
   h_kineE_thetalab_exex->Draw("colz");
   kine_gsgs_0->Draw("same");
   kine_gsex_0->Draw("same");
   kine_exex_0->Draw("same");
   c5->cd(9);
   h_verxy_cut12c_ela->SetDirectory(0);
   h_verxy_cut12c_ela->SetTitle(Form("vertex xy (phi1-phi2-180 < %d, track == 2, 12c12c)", (int)del_phi));
   h_verxy_cut12c_ela->GetXaxis()->SetTitle("vertex x [mm]");
   h_verxy_cut12c_ela->GetYaxis()->SetTitle("vertex y [mm]");
   h_verxy_cut12c_ela->Draw("colz");
   c5->cd(10);
   h_verxy_gsgs->SetDirectory(0);
   h_verxy_gsgs->SetTitle(Form("vertex xy (phi1-phi2-180 < %d, track == 2, 12c12c, gsgs)", (int)del_phi));
   h_verxy_gsgs->GetXaxis()->SetTitle("vertex x [mm]");
   h_verxy_gsgs->GetYaxis()->SetTitle("vertex y [mm]");
   h_verxy_gsgs->Draw("colz");
   c5->cd(11);
   h_verxy_gsex->SetDirectory(0);
   h_verxy_gsex->SetTitle(Form("vertex xy (phi1-phi2-180 < %d, track == 2, 12c12c, gsex)", (int)del_phi));
   h_verxy_gsex->GetXaxis()->SetTitle("vertex x [mm]");
   h_verxy_gsex->GetYaxis()->SetTitle("vertex y [mm]");
   h_verxy_gsex->Draw("colz");
   c5->cd(12);
   h_verxy_exex->SetDirectory(0);
   h_verxy_exex->SetTitle(Form("vertex xy (phi1-phi2-180 < %d, track == 2, 12c12c, exex)", (int)del_phi));
   h_verxy_exex->GetXaxis()->SetTitle("vertex x [mm]");
   h_verxy_exex->GetYaxis()->SetTitle("vertex y [mm]");
   h_verxy_exex->Draw("colz");
   c5->cd(13);
   h_verz_cut12c_ela->SetDirectory(0);
   h_verz_cut12c_ela->SetTitle(Form("vertex z (phi1-phi2-180 < %d, track == 2, 12c12c)", (int)del_phi));
   h_verz_cut12c_ela->GetXaxis()->SetTitle("vertex z [mm]");
   h_verz_cut12c_ela->Draw();
   c5->cd(14);
   h_verz_gsgs->SetDirectory(0);
   h_verz_gsgs->SetTitle(Form("vertex z (phi1-phi2-180 < %d, track == 2, 12c12c, gsgs)", (int)del_phi));
   h_verz_gsgs->GetXaxis()->SetTitle("vertex z [mm]");
   h_verz_gsgs->Draw();
   c5->cd(15);
   h_verz_gsex->SetDirectory(0);
   h_verz_gsex->SetTitle(Form("vertex z (phi1-phi2-180 < %d, track == 2, 12c12c, gsex)", (int)del_phi));
   h_verz_gsex->GetXaxis()->SetTitle("vertex z [mm]");
   h_verz_gsex->Draw();
   c5->cd(16);
   h_verz_exex->SetDirectory(0);
   h_verz_exex->SetTitle(Form("vertex z (phi1-phi2-180 < %d, track == 2, 12c12c, exex)", (int)del_phi));
   h_verz_exex->GetXaxis()->SetTitle("vertex z [mm]");
   h_verz_exex->Draw();
   //   c5->SaveAs("can_output/check_vd_76matm_c5_vertex_states.pdf");

   TCanvas *c6 = new TCanvas("c6", "c6");
   c6->Divide(2,1);
   c6->cd(1);
   h_kineE_range_cut12c_ela->SetDirectory(0);
   h_kineE_range_cut12c_ela->SetTitle(Form("Range vs Ekine (12c12c)"));
   h_kineE_range_cut12c_ela->GetXaxis()->SetTitle("Range [mm]");
   h_kineE_range_cut12c_ela->GetYaxis()->SetTitle("Ekine [MeV]");
   h_kineE_range_cut12c_ela->Draw("colz");
   c6->cd(2);
   h_kineE_range_gsgs->SetDirectory(0);
   h_kineE_range_gsgs->SetTitle(Form("Range vs Ekine (gsgs)"));
   h_kineE_range_gsgs->GetXaxis()->SetTitle("Range [mm]");
   h_kineE_range_gsgs->GetYaxis()->SetTitle("Ekine [MeV]");
   h_kineE_range_gsgs->Draw("colz");

#endif

#ifdef kine_comp
   TCanvas *c10 = new TCanvas("c10", "c10", 1000, 1000);
   c10->Divide(2,2);
   c10->cd(1);
   h_sumkine_Ebeam_gsgs->SetDirectory(0);
   h_sumkine_Ebeam_gsgs->SetTitle(Form("Sum KineE vs Estimated E_{beam} , (gsgs)"));
   h_sumkine_Ebeam_gsgs->GetXaxis()->SetTitle("E_{beam} [MeV]");
   h_sumkine_Ebeam_gsgs->GetYaxis()->SetTitle("roughKineE [MeV]");
   gPad->SetLogz();
   //   h_sumkine_Ebeam_gsgs->SetMaximum(100);
   h_sumkine_Ebeam_gsgs->SetMinimum(1);
   h_sumkine_Ebeam_gsgs->Draw("colz");
   sum_kine_beam->Draw("same");
   c10->cd(2);
   h_sumkine_ver_Ebeam_gsgs->SetDirectory(0);
   h_sumkine_ver_Ebeam_gsgs->SetTitle(Form("Sum KineE vs Estimated E_{beam} , (gsgs)"));
   h_sumkine_ver_Ebeam_gsgs->GetXaxis()->SetTitle("E_{beam} [MeV]");
   h_sumkine_ver_Ebeam_gsgs->GetYaxis()->SetTitle("vertexKineE [MeV]");
   gPad->SetLogz();
   //   h_sumkine_ver_Ebeam_gsgs->SetMaximum(100);
   h_sumkine_ver_Ebeam_gsgs->SetMinimum(1);
   h_sumkine_ver_Ebeam_gsgs->Draw("colz");
   sum_kine_beam->Draw("same");
   c10->cd(3);
   h_sumkine_kineE_gsgs->SetDirectory(0);
   h_sumkine_kineE_gsgs->SetTitle(Form("Sum E_{kine} vs E_{kine} , (gsgs)"));
   h_sumkine_kineE_gsgs->GetXaxis()->SetTitle("E_{kine} [MeV]");
   h_sumkine_kineE_gsgs->GetYaxis()->SetTitle("sum E_{kine} [MeV]");
   gPad->SetLogz();
   //   h_sumkine_kineE_gsgs->SetMaximum(100);
   h_sumkine_kineE_gsgs->SetMinimum(1);
   h_sumkine_kineE_gsgs->Draw("colz");
   sum_kine_beam->Draw("same");
   c10->cd(4);
   h_sumkine_kineE_ver_gsgs->SetDirectory(0);
   h_sumkine_kineE_ver_gsgs->SetTitle(Form("Sum E_{kine} vs E_{kine} , (gsgs)"));
   h_sumkine_kineE_ver_gsgs->GetXaxis()->SetTitle("E_{kine} [MeV]");
   h_sumkine_kineE_ver_gsgs->GetYaxis()->SetTitle("sum E_{kine} [MeV]");
   gPad->SetLogz();
   //   h_sumkine_kineE_ver_gsgs->SetMaximum(100);
   h_sumkine_kineE_ver_gsgs->SetMinimum(1);
   h_sumkine_kineE_ver_gsgs->Draw("colz");
   sum_kine_beam->Draw("same");

   TCanvas *c11 = new TCanvas("c11", "c11", 1200, 1200);
   c11->Divide(2,2);
   c11->cd(1);
   h_sumkine_verz_cut12c_ela->SetDirectory(0);
   h_sumkine_verz_cut12c_ela->SetTitle(Form("Sum KineE vs vertex z, (12c12c)"));
   h_sumkine_verz_cut12c_ela->GetXaxis()->SetTitle("vertex z [mm]");
   h_sumkine_verz_cut12c_ela->GetYaxis()->SetTitle("vertexKineE [MeV]");
   gPad->SetLogz();
   //   h_sumkine_ver_Ebeam_gsgs->SetMaximum(100);
   h_sumkine_verz_cut12c_ela->SetMinimum(1);
   h_sumkine_verz_cut12c_ela->Draw("colz");
   f_Ebeam->Draw("same");
   c11->cd(2);
   h_sumkine_ver_Ebeam_cut12c_ela->SetDirectory(0);
   h_sumkine_ver_Ebeam_cut12c_ela->SetTitle(Form("Sum KineE vs Estimated E_{beam} , (12c12c)"));
   h_sumkine_ver_Ebeam_cut12c_ela->GetXaxis()->SetTitle("E_{beam} [MeV]");
   h_sumkine_ver_Ebeam_cut12c_ela->GetYaxis()->SetTitle("vertexKineE [MeV]");
   gPad->SetLogz();
   //   h_sumkine_ver_Ebeam_gsgs->SetMaximum(100);
   h_sumkine_ver_Ebeam_cut12c_ela->SetMinimum(1);
   h_sumkine_ver_Ebeam_cut12c_ela->Draw("colz");
   sum_kine_beam->Draw("same");
   c11->cd(3);
   h_sumkine_verz_gsgs->SetDirectory(0);
   h_sumkine_verz_gsgs->SetTitle(Form("Sum KineE vs vertex z, (gsgs)"));
   h_sumkine_verz_gsgs->GetXaxis()->SetTitle("vertex z [mm]");
   h_sumkine_verz_gsgs->GetYaxis()->SetTitle("vertexKineE [MeV]");
   gPad->SetLogz();
   //   h_sumkine_ver_Ebeam_gsgs->SetMaximum(100);
   h_sumkine_verz_gsgs->SetMinimum(1);
   h_sumkine_verz_gsgs->Draw("colz");
   f_Ebeam->Draw("same");
   c11->cd(4);
   h_sumkine_ver_Ebeam_gsgs->SetDirectory(0);
   h_sumkine_ver_Ebeam_gsgs->SetTitle(Form("Sum KineE vs Estimated E_{beam} , (gsgs)"));
   h_sumkine_ver_Ebeam_gsgs->GetXaxis()->SetTitle("E_{beam} [MeV]");
   h_sumkine_ver_Ebeam_gsgs->GetYaxis()->SetTitle("vertexKineE [MeV]");
   gPad->SetLogz();
   //   h_sumkine_ver_Ebeam_gsgs->SetMaximum(100);
   h_sumkine_ver_Ebeam_gsgs->SetMinimum(1);
   h_sumkine_ver_Ebeam_gsgs->Draw("colz");
   sum_kine_beam->Draw("same");

#endif

#ifdef states_check
   TCanvas *c20 = new TCanvas("c20", "c20", 1000, 1000);
   c20->cd();
   h_sumkine_ver_Ebeam_cut12c_ela->SetDirectory(0);
   h_sumkine_ver_Ebeam_cut12c_ela->SetTitle(Form("Sum KineE vs Estimated E_{beam} , (12c12c)"));
   h_sumkine_ver_Ebeam_cut12c_ela->GetXaxis()->SetTitle("E_{beam} [MeV]");
   h_sumkine_ver_Ebeam_cut12c_ela->GetYaxis()->SetTitle("vertexKineE [MeV]");
   gPad->SetLogz();
   //   h_sumkine_ver_Ebeam_gsgs->SetMaximum(100);
   h_sumkine_ver_Ebeam_cut12c_ela->SetMinimum(1);
   h_sumkine_ver_Ebeam_cut12c_ela->Draw("colz");
   sum_kine_beam->Draw("same");
   /*
   kine_gsgs_cut->Draw("same");
   kine_gsex_cut->Draw("same");
   kine_exex_cut->Draw("same");
   */

   TCanvas *c21 = new TCanvas("c21", "c21");
   c21->cd();
   h_ver_Ebeam_gsgs->SetDirectory(0);
   h_ver_Ebeam_gsgs->SetTitle(Form("vertex z vs E_{re} (gsgs)"));
   h_ver_Ebeam_gsgs->GetXaxis()->SetTitle("vertex z [mm]");
   h_ver_Ebeam_gsgs->GetYaxis()->SetTitle("E_{re} [MeV]");
   h_ver_Ebeam_gsgs->GetXaxis()->SetRangeUser(0, 750);
   h_ver_Ebeam_gsgs->Draw("colz");

   TCanvas *c22 = new TCanvas("c22", "c22", 1000, 1000);
   c22->Divide(2,2);
   c22->cd(1);
   h_thetalab_thetalab_cut12c_ela->SetDirectory(0);
   h_thetalab_thetalab_cut12c_ela->SetTitle(Form("Theta_LAB Theta_LAB (phi1-phi2-180 < %d, track == 2, 12c12c )", (int)del_phi));
   h_thetalab_thetalab_cut12c_ela->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_cut12c_ela->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_cut12c_ela->SetMinimum(1);
   h_thetalab_thetalab_cut12c_ela->Draw("colz");
   angle_gsgs_0->Draw("same");
   angle_gsex_0->Draw("same");
   angle_exex_0->Draw("same");
   theta_gsgs->Draw("same");
   theta_gsex->Draw("same");
   theta_exex->Draw("same");
   c22->cd(2);
   h_thetalab_thetalab_gsgs->SetDirectory(0);
   h_thetalab_thetalab_gsgs->SetTitle(Form("Theta_LAB Theta_LAB (phi1-phi2-180 < %d, track == 2, 12c12c )", (int)del_phi));
   h_thetalab_thetalab_gsgs->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs->SetMinimum(1);
   h_thetalab_thetalab_gsgs->Draw("colz");
   angle_gsgs_0->Draw("same");
   angle_gsex_0->Draw("same");
   angle_exex_0->Draw("same");
   theta_gsgs->Draw("same");
   theta_gsex->Draw("same");
   theta_exex->Draw("same");
   c22->cd(3);
   h_thetalab_thetalab_gsex->SetDirectory(0);
   h_thetalab_thetalab_gsex->SetTitle(Form("Theta_LAB Theta_LAB (phi1-phi2-180 < %d, track == 2, 12c12c )", (int)del_phi));
   h_thetalab_thetalab_gsex->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsex->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsex->SetMinimum(1);
   h_thetalab_thetalab_gsex->Draw("colz");
   angle_gsgs_0->Draw("same");
   angle_gsex_0->Draw("same");
   angle_exex_0->Draw("same");
   theta_gsgs->Draw("same");
   theta_gsex->Draw("same");
   theta_exex->Draw("same");
   c22->cd(4);
   h_thetalab_thetalab_exex->SetDirectory(0);
   h_thetalab_thetalab_exex->SetTitle(Form("Theta_LAB Theta_LAB (phi1-phi2-180 < %d, track == 2, 12c12c )", (int)del_phi));
   h_thetalab_thetalab_exex->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_exex->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_exex->SetMinimum(1);
   h_thetalab_thetalab_exex->Draw("colz");
   angle_gsgs_0->Draw("same");
   angle_gsex_0->Draw("same");
   angle_exex_0->Draw("same");
   theta_gsgs->Draw("same");
   theta_gsex->Draw("same");
   theta_exex->Draw("same");

   TCanvas *c23 = new TCanvas("c23", "c23", 1000, 1000);
   c23->Divide(2,2);
   c23->cd(1);
   h_dE_12c->SetDirectory(0);
   h_dE_12c->SetTitle(Form("#DeltaE (= Sum kineE - Ebeam) (12c12c)"));
   h_dE_12c->GetXaxis()->SetTitle("#DeltaE [MeV]");
   h_dE_12c->GetYaxis()->SetTitle("count");
   //   gPad->SetLogz();
   //   h_dE_12c->SetMinimum(1);
   h_dE_12c->Draw();
   c23->cd(2);
   h_dE_gsgs->SetDirectory(0);
   h_dE_gsgs->SetTitle(Form("#DeltaE (= Sum kineE - Ebeam) (gsgs)"));
   h_dE_gsgs->GetXaxis()->SetTitle("#DeltaE [MeV]");
   h_dE_gsgs->GetYaxis()->SetTitle("count");
   //   gPad->SetLogz();
   //   h_dE_gsgs->SetMinimum(1);
   h_dE_gsgs->Draw();
   c23->cd(3);
   h_dE_gsex->SetDirectory(0);
   h_dE_gsex->SetTitle(Form("#DeltaE (= Sum kineE - Ebeam) (gsex)"));
   h_dE_gsex->GetXaxis()->SetTitle("#DeltaE [MeV]");
   h_dE_gsex->GetYaxis()->SetTitle("count");
   //   gPad->SetLogz();
   //   h_dE_gsex->SetMinimum(1);
   h_dE_gsex->Draw();
   c23->cd(4);
   h_dE_exex->SetDirectory(0);
   h_dE_exex->SetTitle(Form("#DeltaE (= Sum kineE - Ebeam) (exex)"));
   h_dE_exex->GetXaxis()->SetTitle("#DeltaE [MeV]");
   h_dE_exex->GetYaxis()->SetTitle("count");
   //   gPad->SetLogz();
   //   h_dE_exex->SetMinimum(1);
   h_dE_exex->Draw();

#endif

#if defined(states_check) || defined(states_phi_check)
   TCanvas *c24 = new TCanvas("c24", "c24", 1600, 1000);
   c24->Divide(4,3);
   c24->cd(1);
   h_philab_philab->SetDirectory(0);
   h_philab_philab->SetTitle(Form("Phi_LAB Phi_LAB"));
   h_philab_philab->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab->SetMinimum(1);
   h_philab_philab->Draw("colz");
   c24->cd(2);
   h_philab_philab_cutphi->SetDirectory(0);
   h_philab_philab_cutphi->SetTitle(Form("Phi_LAB Phi_LAB (phi1-phi2-180 < %d )", (int)del_phi));
   h_philab_philab_cutphi->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_cutphi->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_cutphi->SetMinimum(1);
   h_philab_philab_cutphi->Draw("colz");
   c24->cd(3);
   h_philab_philab_12c12c->SetDirectory(0);
   h_philab_philab_12c12c->SetTitle(Form("Phi_LAB Phi_LAB (12c12c)"));
   h_philab_philab_12c12c->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_12c12c->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_12c12c->SetMinimum(1);
   h_philab_philab_12c12c->Draw("colz");
   c24->cd(4);
   h_philab_philab_12c12c_ver->SetDirectory(0);
   h_philab_philab_12c12c_ver->SetTitle(Form("Phi_LAB Phi_LAB (12c12c, tracks_vertex==true)"));
   h_philab_philab_12c12c_ver->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_12c12c_ver->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_12c12c_ver->SetMinimum(1);
   h_philab_philab_12c12c_ver->Draw("colz");

   c24->cd(5);
   h_ave_philab->SetDirectory(0);
   h_ave_philab->SetLineColor(kBlue);
   //   h_ave_philab->SetLineWidth(2);
   h_ave_philab->Rebin(phi_rb);
   //   h_ave_philab->GetXaxis()->SetRangeUser(0, 35);
   h_ave_philab->SetTitle(Form("average of Phi_lab"));
   h_ave_philab->GetXaxis()->SetTitle("ave_phi [deg]");
   h_ave_philab->Draw("");
   c24->cd(6);
   h_ave_philab_cutphi->SetDirectory(0);
   h_ave_philab_cutphi->SetLineColor(kBlue);
   //   h_ave_philab_cutphi->SetLineWidth(2);
   h_ave_philab_cutphi->Rebin(phi_rb);
   h_ave_philab_cutphi->SetTitle(Form("average of Phi_lab (phi1-phi2-180 < %d )", (int)del_phi));
   h_ave_philab_cutphi->GetXaxis()->SetTitle("ave_phi [deg]");
   h_ave_philab_cutphi->Draw("");
   c24->cd(7);
   h_ave_philab_12c12c->SetDirectory(0);
   h_ave_philab_12c12c->SetLineColor(kBlue);
   //   h_ave_philab_12c12c->SetLineWidth(2);
   h_ave_philab_12c12c->Rebin(phi_rb);
   h_ave_philab_12c12c->SetTitle(Form("average of Phi_lab (12c12c)"));
   h_ave_philab_12c12c->GetXaxis()->SetTitle("ave_phi [deg]");
   h_ave_philab_12c12c->Draw("");
   c24->cd(8);
   h_ave_philab_12c12c_ver->SetDirectory(0);
   h_ave_philab_12c12c_ver->SetLineColor(kBlue);
   //   h_ave_philab_12c12c_ver->SetLineWidth(2);
   h_ave_philab_12c12c_ver->Rebin(phi_rb);
   h_ave_philab_12c12c_ver->SetTitle(Form("average of Phi_lab (12c12c tracks_vertex==true)"));
   h_ave_philab_12c12c_ver->GetXaxis()->SetTitle("ave_phi [deg]");
   h_ave_philab_12c12c_ver->Draw("");

   c24->cd(9);
   h_dif_philab->SetDirectory(0);
   h_dif_philab->SetLineColor(kBlue);
   //   h_dif_philab->SetLineWidth(2);
   h_dif_philab->Rebin(dp_rb);
   //   h_dif_philab->GetXaxis()->SetRangeUser(0, 35);
   h_dif_philab->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180"));
   h_dif_philab->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_philab->Draw("");
   c24->cd(10);
   h_dif_philab_cutphi->SetDirectory(0);
   h_dif_philab_cutphi->SetLineColor(kBlue);
   //   h_dif_philab_cutphi->SetLineWidth(2);
   h_dif_philab_cutphi->Rebin(dp_rb);
   h_dif_philab_cutphi->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_philab_cutphi->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (phi1-phi2-180 < %d )", (int)del_phi));
   h_dif_philab_cutphi->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_philab_cutphi->Draw("");
   c24->cd(11);
   h_dif_philab_12c12c->SetDirectory(0);
   h_dif_philab_12c12c->SetLineColor(kBlue);
   //   h_dif_philab_12c12c->SetLineWidth(2);
   h_dif_philab_12c12c->Rebin(dp_rb);
   h_dif_philab_12c12c->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_philab_12c12c->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (12c12c)"));
   h_dif_philab_12c12c->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_philab_12c12c->Draw("");
   c24->cd(12);
   h_dif_philab_12c12c_ver->SetDirectory(0);
   h_dif_philab_12c12c_ver->SetLineColor(kBlue);
   //   h_dif_philab_12c12c_ver->SetLineWidth(2);
   h_dif_philab_12c12c_ver->Rebin(dp_rb);
   h_dif_philab_12c12c_ver->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_philab_12c12c_ver->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (12c12c tracks_vertex==true)"));
   h_dif_philab_12c12c_ver->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_philab_12c12c_ver->Draw("");

   TCanvas *c25 = new TCanvas("c25", "c25", 1600, 1000);
   c25->Divide(4,3);
   c25->cd(1);
   h_philab_philab_12c12c_ver->SetDirectory(0);
   h_philab_philab_12c12c_ver->SetTitle(Form("Phi_LAB Phi_LAB (12c12c, tracks_vertex==true)"));
   h_philab_philab_12c12c_ver->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_12c12c_ver->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_12c12c_ver->SetMinimum(1);
   h_philab_philab_12c12c_ver->Draw("colz");
   c25->cd(2);
   h_philab_philab_gsgs->SetDirectory(0);
   h_philab_philab_gsgs->SetTitle(Form("Phi_LAB Phi_LAB (gsgs)"));
   h_philab_philab_gsgs->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_gsgs->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_gsgs->SetMinimum(1);
   h_philab_philab_gsgs->Draw("colz");
   c25->cd(3);
   h_philab_philab_gsex->SetDirectory(0);
   h_philab_philab_gsex->SetTitle(Form("Phi_LAB Phi_LAB (gsex)"));
   h_philab_philab_gsex->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_gsex->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_gsex->SetMinimum(1);
   h_philab_philab_gsex->Draw("colz");
   c25->cd(4);
   h_philab_philab_exex->SetDirectory(0);
   h_philab_philab_exex->SetTitle(Form("Phi_LAB Phi_LAB (exex)"));
   h_philab_philab_exex->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_exex->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_exex->SetMinimum(1);
   h_philab_philab_exex->Draw("colz");

   c25->cd(5);
   h_ave_philab_12c12c_ver->SetDirectory(0);
   h_ave_philab_12c12c_ver->SetLineColor(kBlue);
   //   h_ave_philab_12c12c_ver->SetLineWidth(2);
   //   h_ave_philab_12c12c_ver->Rebin(phi_rb);
   h_ave_philab_12c12c_ver->SetTitle(Form("average of Phi_lab (12c12c tracks_vertex==true)"));
   h_ave_philab_12c12c_ver->GetXaxis()->SetTitle("ave_phi [deg]");
   h_ave_philab_12c12c_ver->Draw("");
   c25->cd(6);
   h_ave_philab_gsgs->SetDirectory(0);
   h_ave_philab_gsgs->SetLineColor(kBlue);
   //   h_ave_philab_gsgs->SetLineWidth(2);
   h_ave_philab_gsgs->Rebin(phi_rb);
   h_ave_philab_gsgs->SetTitle(Form("average of Phi_lab (gsgs)"));
   h_ave_philab_gsgs->GetXaxis()->SetTitle("ave_phi [deg]");
   h_ave_philab_gsgs->Draw("");
   c25->cd(7);
   h_ave_philab_gsex->SetDirectory(0);
   h_ave_philab_gsex->SetLineColor(kBlue);
   //   h_ave_philab_gsex->SetLineWidth(2);
   h_ave_philab_gsex->Rebin(phi_rb);
   h_ave_philab_gsex->SetTitle(Form("average of Phi_lab (gsex)"));
   h_ave_philab_gsex->GetXaxis()->SetTitle("ave_phi [deg]");
   h_ave_philab_gsex->Draw("");
   c25->cd(8);
   h_ave_philab_exex->SetDirectory(0);
   h_ave_philab_exex->SetLineColor(kBlue);
   //   h_ave_philab_exex->SetLineWidth(2);
   h_ave_philab_exex->Rebin(phi_rb);
   h_ave_philab_exex->SetTitle(Form("average of Phi_lab (exex)"));
   h_ave_philab_exex->GetXaxis()->SetTitle("ave_phi [deg]");
   h_ave_philab_exex->Draw("");

   c25->cd(9);
   h_dif_philab_12c12c_ver->SetDirectory(0);
   h_dif_philab_12c12c_ver->SetLineColor(kBlue);
   //   h_dif_philab_12c12c_ver->SetLineWidth(2);
   //   h_dif_philab_12c12c_ver->Rebin(dp_rb);
   h_dif_philab_12c12c_ver->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_philab_12c12c_ver->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (12c12c tracks_vertex==true)"));
   h_dif_philab_12c12c_ver->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_philab_12c12c_ver->Draw("");
   c25->cd(10);
   h_dif_philab_gsgs->SetDirectory(0);
   h_dif_philab_gsgs->SetLineColor(kBlue);
   //   h_dif_philab_gsgs->SetLineWidth(2);
   h_dif_philab_gsgs->Rebin(dp_rb);
   h_dif_philab_gsgs->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_philab_gsgs->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (gsgs)"));
   h_dif_philab_gsgs->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_philab_gsgs->Draw("");
   c25->cd(11);
   h_dif_philab_gsex->SetDirectory(0);
   h_dif_philab_gsex->SetLineColor(kBlue);
   //   h_dif_philab_gsex->SetLineWidth(2);
   h_dif_philab_gsex->Rebin(dp_rb);
   h_dif_philab_gsex->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_philab_gsex->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (gsex)"));
   h_dif_philab_gsex->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_philab_gsex->Draw("");
   c25->cd(12);
   h_dif_philab_exex->SetDirectory(0);
   h_dif_philab_exex->SetLineColor(kBlue);
   //   h_dif_philab_exex->SetLineWidth(2);
   h_dif_philab_exex->Rebin(dp_rb);
   h_dif_philab_exex->GetXaxis()->SetRangeUser(-range_phi, range_phi);
   h_dif_philab_exex->SetTitle(Form("Difference of Phi_lab = |phi_1 - phi_2| - 180 (exex)"));
   h_dif_philab_exex->GetXaxis()->SetTitle("dif_phi [deg]");
   h_dif_philab_exex->Draw("");

   TCanvas *c26 = new TCanvas("c26", "c26", 1200, 1000);
   c26->Divide(4,4);
   c26->cd(1);
   h_philab_philab->SetDirectory(0);
   h_philab_philab->SetTitle(Form("Phi_LAB Phi_LAB"));
   h_philab_philab->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab->SetMinimum(1);
   h_philab_philab->Draw("colz");
   c26->cd(2);
   h_philab_philab_cutphi->SetDirectory(0);
   h_philab_philab_cutphi->SetTitle(Form("Phi_LAB Phi_LAB (phi1-phi2-180 < %d )", (int)del_phi));
   h_philab_philab_cutphi->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_cutphi->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_cutphi->SetMinimum(1);
   h_philab_philab_cutphi->Draw("colz");
   c26->cd(3);
   h_philab_philab_12c12c->SetDirectory(0);
   h_philab_philab_12c12c->SetTitle(Form("Phi_LAB Phi_LAB (12c12c)"));
   h_philab_philab_12c12c->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_12c12c->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_12c12c->SetMinimum(1);
   h_philab_philab_12c12c->Draw("colz");
   c26->cd(4);
   h_philab_philab_12c12c_ver->SetDirectory(0);
   h_philab_philab_12c12c_ver->SetTitle(Form("Phi_LAB Phi_LAB (12c12c, tracks_vertex==true)"));
   h_philab_philab_12c12c_ver->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_12c12c_ver->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_12c12c_ver->SetMinimum(1);
   h_philab_philab_12c12c_ver->Draw("colz");

   c26->cd(5);
   h_philab1->SetDirectory(0);
   h_philab1->SetLineColor(kBlue);
   //   h_philab1->SetLineWidth(2);
   h_philab1->Rebin(phi_rb);
   h_philab1->SetTitle(Form("#phi_{1, lab} (all events)"));
   h_philab1->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab1->Draw("");
   c26->cd(6);
   h_philab1_cutphi->SetDirectory(0);
   h_philab1_cutphi->SetLineColor(kBlue);
   //   h_philab1_cutphi->SetLineWidth(2);
   h_philab1_cutphi->Rebin(phi_rb);
   h_philab1_cutphi->SetTitle(Form("#phi_{1, lab} (phi1-phi2-180 < %d )", (int)del_phi));
   h_philab1_cutphi->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab1_cutphi->Draw("");
   c26->cd(7);
   h_philab1_12c12c->SetDirectory(0);
   h_philab1_12c12c->SetLineColor(kBlue);
   //   h_philab1_12c12c->SetLineWidth(2);
   h_philab1_12c12c->Rebin(phi_rb);
   h_philab1_12c12c->SetTitle(Form("#phi_{1, lab} (12c12c)"));
   h_philab1_12c12c->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab1_12c12c->Draw("");
   c26->cd(8);
   h_philab1_12c12c_ver->SetDirectory(0);
   h_philab1_12c12c_ver->SetLineColor(kBlue);
   //   h_philab1_12c12c_ver->SetLineWidth(2);
   h_philab1_12c12c_ver->Rebin(phi_rb);
   h_philab1_12c12c_ver->SetTitle(Form("#phi_{1, lab} (12c12c tracks_vertex==true)"));
   h_philab1_12c12c_ver->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab1_12c12c_ver->Draw("");

   c26->cd(9);
   h_philab2->SetDirectory(0);
   h_philab2->SetLineColor(kBlue);
   //   h_philab2->SetLineWidth(2);
   h_philab2->Rebin(phi_rb);
   h_philab2->SetTitle(Form("#phi_{2, lab} (all events)"));
   h_philab2->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab2->Draw("");
   c26->cd(10);
   h_philab2_cutphi->SetDirectory(0);
   h_philab2_cutphi->SetLineColor(kBlue);
   //   h_philab2_cutphi->SetLineWidth(2);
   h_philab2_cutphi->Rebin(phi_rb);
   h_philab2_cutphi->SetTitle(Form("#phi_{2, lab} (phi1-phi2-180 < %d )", (int)del_phi));
   h_philab2_cutphi->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab2_cutphi->Draw("");
   c26->cd(11);
   h_philab2_12c12c->SetDirectory(0);
   h_philab2_12c12c->SetLineColor(kBlue);
   //   h_philab2_12c12c->SetLineWidth(2);
   h_philab2_12c12c->Rebin(phi_rb);
   h_philab2_12c12c->SetTitle(Form("#phi_{2, lab} (12c12c)"));
   h_philab2_12c12c->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab2_12c12c->Draw("");
   c26->cd(12);
   h_philab2_12c12c_ver->SetDirectory(0);
   h_philab2_12c12c_ver->SetLineColor(kBlue);
   //   h_philab2_12c12c_ver->SetLineWidth(2);
   h_philab2_12c12c_ver->Rebin(phi_rb);
   h_philab2_12c12c_ver->SetTitle(Form("#phi_{2, lab} (12c12c tracks_vertex==true)"));
   h_philab2_12c12c_ver->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab2_12c12c_ver->Draw("");

   c26->cd(13);
   h_philab->SetDirectory(0);
   h_philab->SetLineColor(kBlue);
   //   h_philab->SetLineWidth(2);
   h_philab->Rebin(phi_rb);
   h_philab->SetTitle(Form("#phi_{lab} track1 and track2 (all events)"));
   h_philab->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab->Draw("");
   c26->cd(14);
   h_philab_cutphi->SetDirectory(0);
   h_philab_cutphi->SetLineColor(kBlue);
   //   h_philab_cutphi->SetLineWidth(2);
   h_philab_cutphi->Rebin(phi_rb);
   h_philab_cutphi->SetTitle(Form("#phi_{lab} track1 and track2 (phi1-phi2-180 < %d )", (int)del_phi));
   h_philab_cutphi->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab_cutphi->Draw("");
   c26->cd(15);
   h_philab_12c12c->SetDirectory(0);
   h_philab_12c12c->SetLineColor(kBlue);
   //   h_philab_12c12c->SetLineWidth(2);
   h_philab_12c12c->Rebin(phi_rb);
   h_philab_12c12c->SetTitle(Form("#phi_{lab} track1 and track2 (12c12c)"));
   h_philab_12c12c->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab_12c12c->Draw("");
   c26->cd(16);
   h_philab_12c12c_ver->SetDirectory(0);
   h_philab_12c12c_ver->SetLineColor(kBlue);
   //   h_philab_12c12c_ver->SetLineWidth(2);
   h_philab_12c12c_ver->Rebin(phi_rb);
   h_philab_12c12c_ver->SetTitle(Form("#phi_{lab} track1 and track2 (12c12c tracks_vertex==true)"));
   h_philab_12c12c_ver->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab_12c12c_ver->Draw("");

   TCanvas *c27 = new TCanvas("c27", "c27", 1200, 1000);
   c27->Divide(4,4);
   c27->cd(1);
   h_philab_philab_12c12c_ver->SetDirectory(0);
   h_philab_philab_12c12c_ver->SetTitle(Form("Phi_LAB Phi_LAB (12c12c, tracks_vertex==true)"));
   h_philab_philab_12c12c_ver->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_12c12c_ver->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_12c12c_ver->SetMinimum(1);
   h_philab_philab_12c12c_ver->Draw("colz");
   c27->cd(2);
   h_philab_philab_gsgs->SetDirectory(0);
   h_philab_philab_gsgs->SetTitle(Form("Phi_LAB Phi_LAB (gsgs)"));
   h_philab_philab_gsgs->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_gsgs->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_gsgs->SetMinimum(1);
   h_philab_philab_gsgs->Draw("colz");
   c27->cd(3);
   h_philab_philab_gsex->SetDirectory(0);
   h_philab_philab_gsex->SetTitle(Form("Phi_LAB Phi_LAB (gsex)"));
   h_philab_philab_gsex->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_gsex->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_gsex->SetMinimum(1);
   h_philab_philab_gsex->Draw("colz");
   c27->cd(4);
   h_philab_philab_exex->SetDirectory(0);
   h_philab_philab_exex->SetTitle(Form("Phi_LAB Phi_LAB (exex)"));
   h_philab_philab_exex->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_exex->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_exex->SetMinimum(1);
   h_philab_philab_exex->Draw("colz");

   c27->cd(5);
   h_philab1_12c12c_ver->SetDirectory(0);
   h_philab1_12c12c_ver->SetLineColor(kBlue);
   //   h_philab1_12c12c_ver->SetLineWidth(2);
   //   h_philab1_12c12c_ver->Rebin(phi_rb);
   h_philab1_12c12c_ver->SetTitle(Form("#phi_{1, lab} (12c12c tracks_vertex==true)"));
   h_philab1_12c12c_ver->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab1_12c12c_ver->Draw("");
   c27->cd(6);
   h_philab1_gsgs->SetDirectory(0);
   h_philab1_gsgs->SetLineColor(kBlue);
   //   h_philab1_gsgs->SetLineWidth(2);
   h_philab1_gsgs->Rebin(phi_rb);
   h_philab1_gsgs->SetTitle(Form("#phi_{1, lab} (gsgs)"));
   h_philab1_gsgs->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab1_gsgs->Draw("");
   c27->cd(7);
   h_philab1_gsex->SetDirectory(0);
   h_philab1_gsex->SetLineColor(kBlue);
   //   h_philab1_gsex->SetLineWidth(2);
   h_philab1_gsex->Rebin(phi_rb);
   h_philab1_gsex->SetTitle(Form("#phi_{1, lab} (gsex)"));
   h_philab1_gsex->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab1_gsex->Draw("");
   c27->cd(8);
   h_philab1_exex->SetDirectory(0);
   h_philab1_exex->SetLineColor(kBlue);
   //   h_philab1_exex->SetLineWidth(2);
   h_philab1_exex->Rebin(phi_rb);
   h_philab1_exex->SetTitle(Form("#phi_{1, lab} (exex)"));
   h_philab1_exex->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab1_exex->Draw("");

   c27->cd(9);
   h_philab2_12c12c_ver->SetDirectory(0);
   h_philab2_12c12c_ver->SetLineColor(kBlue);
   //   h_philab2_12c12c_ver->SetLineWidth(2);
   //   h_philab2_12c12c_ver->Rebin(phi_rb);
   h_philab2_12c12c_ver->SetTitle(Form("#phi_{2, lab} (12c12c tracks_vertex==true)"));
   h_philab2_12c12c_ver->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab2_12c12c_ver->Draw("");
   c27->cd(10);
   h_philab2_gsgs->SetDirectory(0);
   h_philab2_gsgs->SetLineColor(kBlue);
   //   h_philab2_gsgs->SetLineWidth(2);
   h_philab2_gsgs->Rebin(phi_rb);
   h_philab2_gsgs->SetTitle(Form("#phi_{2, lab} (gsgs)"));
   h_philab2_gsgs->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab2_gsgs->Draw("");
   c27->cd(11);
   h_philab2_gsex->SetDirectory(0);
   h_philab2_gsex->SetLineColor(kBlue);
   //   h_philab2_gsex->SetLineWidth(2);
   h_philab2_gsex->Rebin(phi_rb);
   h_philab2_gsex->SetTitle(Form("#phi_{2, lab} (gsex)"));
   h_philab2_gsex->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab2_gsex->Draw("");
   c27->cd(12);
   h_philab2_exex->SetDirectory(0);
   h_philab2_exex->SetLineColor(kBlue);
   //   h_philab2_exex->SetLineWidth(2);
   h_philab2_exex->Rebin(phi_rb);
   h_philab2_exex->SetTitle(Form("#phi_{2, lab} (exex)"));
   h_philab2_exex->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab2_exex->Draw("");

   c27->cd(13);
   h_philab_12c12c_ver->SetDirectory(0);
   h_philab_12c12c_ver->SetLineColor(kBlue);
   //   h_philab_12c12c_ver->SetLineWidth(2);
   //   h_philab_12c12c_ver->Rebin(phi_rb);
   h_philab_12c12c_ver->SetTitle(Form("#phi_{lab} (12c12c tracks_vertex==true)"));
   h_philab_12c12c_ver->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab_12c12c_ver->Draw("");
   c27->cd(14);
   h_philab_gsgs->SetDirectory(0);
   h_philab_gsgs->SetLineColor(kBlue);
   //   h_philab_gsgs->SetLineWidth(2);
   h_philab_gsgs->Rebin(phi_rb);
   h_philab_gsgs->SetTitle(Form("#phi_{lab} (gsgs)"));
   h_philab_gsgs->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab_gsgs->Draw("");
   c27->cd(15);
   h_philab_gsex->SetDirectory(0);
   h_philab_gsex->SetLineColor(kBlue);
   //   h_philab_gsex->SetLineWidth(2);
   h_philab_gsex->Rebin(phi_rb);
   h_philab_gsex->SetTitle(Form("#phi_{lab} (gsex)"));
   h_philab_gsex->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab_gsex->Draw("");
   c27->cd(16);
   h_philab_exex->SetDirectory(0);
   h_philab_exex->SetLineColor(kBlue);
   //   h_philab_exex->SetLineWidth(2);
   h_philab_exex->Rebin(phi_rb);
   h_philab_exex->SetTitle(Form("#phi_{lab} (exex)"));
   h_philab_exex->GetXaxis()->SetTitle("#phi_{lab} [deg]");
   h_philab_exex->Draw("");

#endif

#ifdef gsgs_check
   TCanvas *c30 = new TCanvas("c30", "c30", 1600, 1000);
   c30->Divide(6,3);
   c30->cd(1);
   h_thetalab_thetalab_gsgs->SetDirectory(0);
   h_thetalab_thetalab_gsgs->SetTitle(Form("Theta_LAB Theta_LAB (phi1-phi2-180 < %d, track == 2, 12c12c, gsgs)", (int)del_phi));
   h_thetalab_thetalab_gsgs->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs->SetMinimum(1);
   h_thetalab_thetalab_gsgs->Draw("colz");
   angle_gsgs_0->Draw("same");
   theta_gsgs->Draw("same");
   c30->cd(2);
   h_thetalab_thetalab_gsgs_cm50->SetDirectory(0);
   h_thetalab_thetalab_gsgs_cm50->SetTitle(Form("Theta_LAB Theta_LAB (12c12c, gsgs, 23<#theta_1<27 or 23<#theta_2<27)"));
   h_thetalab_thetalab_gsgs_cm50->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs_cm50->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs_cm50->SetMinimum(1);
   h_thetalab_thetalab_gsgs_cm50->Draw("colz");
   angle_gsgs_0->Draw("same");
   theta_gsgs->Draw("same");
   c30->cd(3);
   h_thetalab_thetalab_gsgs_cm60->SetDirectory(0);
   h_thetalab_thetalab_gsgs_cm60->SetTitle(Form("Theta_LAB Theta_LAB (12c12c, gsgs, 28<#theta_1<32 or 28<#theta_2<32)"));
   h_thetalab_thetalab_gsgs_cm60->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs_cm60->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs_cm60->SetMinimum(1);
   h_thetalab_thetalab_gsgs_cm60->Draw("colz");
   angle_gsgs_0->Draw("same");
   theta_gsgs->Draw("same");
   c30->cd(4);
   h_thetalab_thetalab_gsgs_cm70->SetDirectory(0);
   h_thetalab_thetalab_gsgs_cm70->SetTitle(Form("Theta_LAB Theta_LAB (12c12c, gsgs, 33<#theta_1<37 or 33<#theta_2<37)"));
   h_thetalab_thetalab_gsgs_cm70->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs_cm70->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs_cm70->SetMinimum(1);
   h_thetalab_thetalab_gsgs_cm70->Draw("colz");
   angle_gsgs_0->Draw("same");
   theta_gsgs->Draw("same");
   c30->cd(5);
   h_thetalab_thetalab_gsgs_cm80->SetDirectory(0);
   h_thetalab_thetalab_gsgs_cm80->SetTitle(Form("Theta_LAB Theta_LAB (12c12c, gsgs, 38<#theta_1<42 or 38<#theta_2<42)"));
   h_thetalab_thetalab_gsgs_cm80->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs_cm80->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs_cm80->SetMinimum(1);
   h_thetalab_thetalab_gsgs_cm80->Draw("colz");
   angle_gsgs_0->Draw("same");
   theta_gsgs->Draw("same");
   c30->cd(6);
   h_thetalab_thetalab_gsgs_cm90->SetDirectory(0);
   h_thetalab_thetalab_gsgs_cm90->SetTitle(Form("Theta_LAB Theta_LAB (12c12c, gsgs, 43<#theta_1<47 or 43<#theta_2<47)"));
   h_thetalab_thetalab_gsgs_cm90->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs_cm90->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs_cm90->SetMinimum(1);
   h_thetalab_thetalab_gsgs_cm90->Draw("colz");
   angle_gsgs_0->Draw("same");
   theta_gsgs->Draw("same");

   c30->cd(7);
   h_verz_gsgs->SetDirectory(0);
   h_verz_gsgs->SetTitle(Form("vertex z (12c12c, gsgs)"));
   h_verz_gsgs->GetXaxis()->SetTitle("vertex z [mm]");
   gPad->SetLogy();
   h_verz_gsgs->Draw();
   c30->cd(8);
   h_verz_gsgs_cm50->SetDirectory(0);
   h_verz_gsgs_cm50->SetTitle(Form("vertex z (12c12c, gsgs, 23<#theta_1<27 or 23<#theta_2<27)"));
   h_verz_gsgs_cm50->GetXaxis()->SetTitle("vertex z [mm]");
   gPad->SetLogy();
   h_verz_gsgs_cm50->Draw();
   c30->cd(9);
   h_verz_gsgs_cm60->SetDirectory(0);
   h_verz_gsgs_cm60->SetTitle(Form("vertex z (12c12c, gsgs, 28<#theta_1<32 or 28<#theta_2<32)"));
   h_verz_gsgs_cm60->GetXaxis()->SetTitle("vertex z [mm]");
   gPad->SetLogy();
   h_verz_gsgs_cm60->Draw();
   c30->cd(10);
   h_verz_gsgs_cm70->SetDirectory(0);
   h_verz_gsgs_cm70->SetTitle(Form("vertex z (12c12c, gsgs, 33<#theta_1<37 or 33<#theta_2<37)"));
   h_verz_gsgs_cm70->GetXaxis()->SetTitle("vertex z [mm]");
   gPad->SetLogy();
   h_verz_gsgs_cm70->Draw();
   c30->cd(11);
   h_verz_gsgs_cm80->SetDirectory(0);
   h_verz_gsgs_cm80->SetTitle(Form("vertex z (12c12c, gsgs, 38<#theta_1<42 or 38<#theta_2<42)"));
   h_verz_gsgs_cm80->GetXaxis()->SetTitle("vertex z [mm]");
   gPad->SetLogy();
   h_verz_gsgs_cm80->Draw();
   c30->cd(12);
   h_verz_gsgs_cm90->SetDirectory(0);
   h_verz_gsgs_cm90->SetTitle(Form("vertex z (12c12c, gsgs, 43<#theta_1<47 or 43<#theta_2<47)"));
   h_verz_gsgs_cm90->GetXaxis()->SetTitle("vertex z [mm]");
   gPad->SetLogy();
   h_verz_gsgs_cm90->Draw();

   c30->cd(13);
   h_Ebeam_gsgs->SetDirectory(0);
   h_Ebeam_gsgs->SetTitle(Form("Estimated E_{beam} (12c12c, gsgs)"));
   h_Ebeam_gsgs->GetXaxis()->SetTitle("E_{beam} [MeV]");
   gPad->SetLogy();
   h_Ebeam_gsgs->Draw();
   c30->cd(14);
   h_Ebeam_gsgs_cm50->SetDirectory(0);
   h_Ebeam_gsgs_cm50->SetTitle(Form("Estimated E_{beam} (12c12c, gsgs, 23<#theta_1<27 or 23<#theta_2<27)"));
   h_Ebeam_gsgs_cm50->GetXaxis()->SetTitle("E_{beam} [MeV]");
   gPad->SetLogy();
   h_Ebeam_gsgs_cm50->Draw();
   c30->cd(15);
   h_Ebeam_gsgs_cm60->SetDirectory(0);
   h_Ebeam_gsgs_cm60->SetTitle(Form("Estimated E_{beam} (12c12c, gsgs, 28<#theta_1<32 or 28<#theta_2<32)"));
   h_Ebeam_gsgs_cm60->GetXaxis()->SetTitle("E_{beam} [MeV]");
   gPad->SetLogy();
   h_Ebeam_gsgs_cm60->Draw();
   c30->cd(16);
   h_Ebeam_gsgs_cm70->SetDirectory(0);
   h_Ebeam_gsgs_cm70->SetTitle(Form("Estimated E_{beam} (12c12c, gsgs, 33<#theta_1<37 or 33<#theta_2<37)"));
   h_Ebeam_gsgs_cm70->GetXaxis()->SetTitle("E_{beam} [MeV]");
   gPad->SetLogy();
   h_Ebeam_gsgs_cm70->Draw();
   c30->cd(17);
   h_Ebeam_gsgs_cm80->SetDirectory(0);
   h_Ebeam_gsgs_cm80->SetTitle(Form("Estimated E_{beam} (12c12c, gsgs, 38<#theta_1<42 or 38<#theta_2<42)"));
   h_Ebeam_gsgs_cm80->GetXaxis()->SetTitle("E_{beam} [MeV]");
   gPad->SetLogy();
   h_Ebeam_gsgs_cm80->Draw();
   c30->cd(18);
   h_Ebeam_gsgs_cm90->SetDirectory(0);
   h_Ebeam_gsgs_cm90->SetTitle(Form("Estimated E_{beam} (12c12c, gsgs, 43<#theta_1<47 or 43<#theta_2<47)"));
   h_Ebeam_gsgs_cm90->GetXaxis()->SetTitle("E_{beam} [MeV]");
   gPad->SetLogy();
   h_Ebeam_gsgs_cm90->Draw();

   TCanvas *c31 = new TCanvas("c31", "c31", 1600, 600);
   c31->Divide(6,2);
   c31->cd(1);
   h_thetalab_thetalab_gsgs->SetDirectory(0);
   h_thetalab_thetalab_gsgs->SetTitle(Form("Theta_LAB Theta_LAB (phi1-phi2-180 < %d, track == 2, 12c12c, gsgs)", (int)del_phi));
   h_thetalab_thetalab_gsgs->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs->SetMinimum(1);
   h_thetalab_thetalab_gsgs->Draw("colz");
   angle_gsgs_0->Draw("same");
   theta_gsgs->Draw("same");
   c31->cd(2);
   h_thetalab_thetalab_gsgs_cm50->SetDirectory(0);
   h_thetalab_thetalab_gsgs_cm50->SetTitle(Form("Theta_LAB Theta_LAB (12c12c, gsgs, 23<#theta_1<27 or 23<#theta_2<27)"));
   h_thetalab_thetalab_gsgs_cm50->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs_cm50->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs_cm50->SetMinimum(1);
   h_thetalab_thetalab_gsgs_cm50->Draw("colz");
   angle_gsgs_0->Draw("same");
   theta_gsgs->Draw("same");
   c31->cd(3);
   h_thetalab_thetalab_gsgs_cm60->SetDirectory(0);
   h_thetalab_thetalab_gsgs_cm60->SetTitle(Form("Theta_LAB Theta_LAB (12c12c, gsgs, 28<#theta_1<32 or 28<#theta_2<32)"));
   h_thetalab_thetalab_gsgs_cm60->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs_cm60->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs_cm60->SetMinimum(1);
   h_thetalab_thetalab_gsgs_cm60->Draw("colz");
   angle_gsgs_0->Draw("same");
   theta_gsgs->Draw("same");
   c31->cd(4);
   h_thetalab_thetalab_gsgs_cm70->SetDirectory(0);
   h_thetalab_thetalab_gsgs_cm70->SetTitle(Form("Theta_LAB Theta_LAB (12c12c, gsgs, 33<#theta_1<37 or 33<#theta_2<37)"));
   h_thetalab_thetalab_gsgs_cm70->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs_cm70->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs_cm70->SetMinimum(1);
   h_thetalab_thetalab_gsgs_cm70->Draw("colz");
   angle_gsgs_0->Draw("same");
   theta_gsgs->Draw("same");
   c31->cd(5);
   h_thetalab_thetalab_gsgs_cm80->SetDirectory(0);
   h_thetalab_thetalab_gsgs_cm80->SetTitle(Form("Theta_LAB Theta_LAB (12c12c, gsgs, 38<#theta_1<42 or 38<#theta_2<42)"));
   h_thetalab_thetalab_gsgs_cm80->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs_cm80->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs_cm80->SetMinimum(1);
   h_thetalab_thetalab_gsgs_cm80->Draw("colz");
   angle_gsgs_0->Draw("same");
   theta_gsgs->Draw("same");
   c31->cd(6);
   h_thetalab_thetalab_gsgs_cm90->SetDirectory(0);
   h_thetalab_thetalab_gsgs_cm90->SetTitle(Form("Theta_LAB Theta_LAB (12c12c, gsgs, 43<#theta_1<47 or 43<#theta_2<47)"));
   h_thetalab_thetalab_gsgs_cm90->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs_cm90->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs_cm90->SetMinimum(1);
   h_thetalab_thetalab_gsgs_cm90->Draw("colz");
   angle_gsgs_0->Draw("same");
   theta_gsgs->Draw("same");

   c31->cd(7);
   h_Ebcm_gsgs->SetDirectory(0);
   h_Ebcm_gsgs->SetTitle(Form("Estimated E_{beam.cm} (12c12c, gsgs)"));
   h_Ebcm_gsgs->GetXaxis()->SetTitle("E_{beam.cm} [MeV]");
   gPad->SetLogy();
   h_Ebcm_gsgs->Draw();
   c31->cd(8);
   h_Ebcm_gsgs_cm50->SetDirectory(0);
   h_Ebcm_gsgs_cm50->SetTitle(Form("Estimated E_{beam.cm} (12c12c, gsgs, 23<#theta_1<27 or 23<#theta_2<27)"));
   h_Ebcm_gsgs_cm50->GetXaxis()->SetTitle("E_{beam.cm} [MeV]");
   gPad->SetLogy();
   h_Ebcm_gsgs_cm50->Draw();
   c31->cd(9);
   h_Ebcm_gsgs_cm60->SetDirectory(0);
   h_Ebcm_gsgs_cm60->SetTitle(Form("Estimated E_{beam.cm} (12c12c, gsgs, 28<#theta_1<32 or 28<#theta_2<32)"));
   h_Ebcm_gsgs_cm60->GetXaxis()->SetTitle("E_{beam.cm} [MeV]");
   gPad->SetLogy();
   h_Ebcm_gsgs_cm60->Draw();
   c31->cd(10);
   h_Ebcm_gsgs_cm70->SetDirectory(0);
   h_Ebcm_gsgs_cm70->SetTitle(Form("Estimated E_{beam.cm} (12c12c, gsgs, 33<#theta_1<37 or 33<#theta_2<37)"));
   h_Ebcm_gsgs_cm70->GetXaxis()->SetTitle("E_{beam.cm} [MeV]");
   gPad->SetLogy();
   h_Ebcm_gsgs_cm70->Draw();
   c31->cd(11);
   h_Ebcm_gsgs_cm80->SetDirectory(0);
   h_Ebcm_gsgs_cm80->SetTitle(Form("Estimated E_{beam.cm} (12c12c, gsgs, 38<#theta_1<42 or 38<#theta_2<42)"));
   h_Ebcm_gsgs_cm80->GetXaxis()->SetTitle("E_{beam.cm} [MeV]");
   gPad->SetLogy();
   h_Ebcm_gsgs_cm80->Draw();
   c31->cd(12);
   h_Ebcm_gsgs_cm90->SetDirectory(0);
   h_Ebcm_gsgs_cm90->SetTitle(Form("Estimated E_{beam.cm} (12c32c, gsgs, 43<#theta_1<47 or 43<#theta_2<47)"));
   h_Ebcm_gsgs_cm90->GetXaxis()->SetTitle("E_{beam.cm} [MeV]");
   gPad->SetLogy();
   h_Ebcm_gsgs_cm90->Draw();

   TCanvas *c32 = new TCanvas("c32", "c32");
   c32->cd();
   h_Ebcm_gsgs_cm90->SetDirectory(0);
   h_Ebcm_gsgs_cm90->SetLineColor(kBlue);
   h_Ebcm_gsgs_cm90->SetLineWidth(2);
   h_Ebcm_gsgs_cm90->SetMinimum(0.5);
   h_Ebcm_gsgs_cm90->SetMaximum(50);
   h_Ebcm_gsgs_cm90->SetTitle(Form("Estimated E_{beam.cm} (12c12c, gsgs, 43<#theta_1<47 or 43<#theta_2<47)"));
   h_Ebcm_gsgs_cm90->GetXaxis()->SetRangeUser(0, 35);
   h_Ebcm_gsgs_cm90->GetXaxis()->SetTitle("E_{beam.cm} [MeV]");
   gPad->SetLogy();
   h_Ebcm_gsgs_cm90->Draw("HIST");
   /*
   scale_gsgs_cm90->SetMinimum(5);
   scale_gsgs_cm90->SetMaximum(50);
   scale_gsgs_cm90->Draw("PL same");
   gPad->Update();
   // set second y-axis for cross section
   Double_t xr = gPad->GetUxmax();
   Double_t ymin = h_Ebcm_gsgs_cm90->GetMinimum();
   Double_t ymax = h_Ebcm_gsgs_cm90->GetMaximum();
   TGaxis *r_axis = new TGaxis(xr, ymin, xr, ymax, 5, 500, 510, "+LG");
   r_axis->SetTitle("cross section [mb/sr]");
   r_axis->SetLineColor(kBlack);
   r_axis->SetLabelColor(kBlack);
   r_axis->SetTitleColor(kBlack);
   r_axis->Draw();
   */
   c32->Update();

   TCanvas *c33 = new TCanvas("c33", "c33", 1600, 1000);
   c33->Divide(3,2);
   c33->cd(1);
   h_Ebeam_gsgs->SetDirectory(0);
   h_Ebeam_gsgs->SetTitle(Form("Estimated E_{beam} (12c12c, gsgs)"));
   h_Ebeam_gsgs->GetXaxis()->SetTitle("E_{beam} [MeV]");
   gPad->SetLogy();
   h_Ebeam_gsgs->Draw();
   c33->cd(2);
   h_sumkine_Ebeam_gsgs->SetDirectory(0);
   h_sumkine_Ebeam_gsgs->SetTitle(Form("Sum KineE vs Estimated E_{beam} , (12c12c, gsgs)"));
   h_sumkine_Ebeam_gsgs->GetXaxis()->SetTitle("E_{beam} [MeV]");
   h_sumkine_Ebeam_gsgs->GetYaxis()->SetTitle("roughKineE [MeV]");
   gPad->SetLogz();
   //   h_sumkine_Ebeam_gsgs->SetMaximum(100);
   h_sumkine_Ebeam_gsgs->SetMinimum(1);
   h_sumkine_Ebeam_gsgs->Draw("colz");
   sum_kine_beam->Draw("same");
   c33->cd(3);
   h_sumkine_kineE_gsgs->SetDirectory(0);
   h_sumkine_kineE_gsgs->SetTitle(Form("Sum E_{kine} vs E_{kine} , (12c12c, gsgs)"));
   h_sumkine_kineE_gsgs->GetXaxis()->SetTitle("E_{kine} [MeV]");
   h_sumkine_kineE_gsgs->GetYaxis()->SetTitle("sum E_{kine} [MeV]");
   gPad->SetLogz();
   //   h_sumkine_Ebeam_gsgs->SetMaximum(100);
   h_sumkine_kineE_gsgs->SetMinimum(1);
   h_sumkine_kineE_gsgs->Draw("colz");
   sum_kine_beam->Draw("same");

   c33->cd(4);
   h_Ebeam_gsgs_cm90->SetDirectory(0);
   h_Ebeam_gsgs_cm90->SetTitle(Form("Estimated E_{beam} (12c12c, gsgs, 43<#theta_1<47 or 43<#theta_2<47)"));
   h_Ebeam_gsgs_cm90->GetXaxis()->SetTitle("E_{beam} [MeV]");
   gPad->SetLogy();
   h_Ebeam_gsgs_cm90->Draw();
   c33->cd(5);
   h_sumkine_Ebeam_gsgs_cm90->SetDirectory(0);
   h_sumkine_Ebeam_gsgs_cm90->SetTitle(Form("Sum KineE vs Estimated E_{beam} , (12c12c, gsgs, 43<#theta_1<47 or 43<#theta_2<47)"));
   h_sumkine_Ebeam_gsgs_cm90->GetXaxis()->SetTitle("E_{beam} [MeV]");
   h_sumkine_Ebeam_gsgs_cm90->GetYaxis()->SetTitle("roughKineE [MeV]");
   gPad->SetLogz();
   //   h_sumkine_Ebeam_gsgs_cm90->SetMaximum(100);
   h_sumkine_Ebeam_gsgs_cm90->SetMinimum(1);
   h_sumkine_Ebeam_gsgs_cm90->Draw("colz");
   sum_kine_beam->Draw("same");
   c33->cd(6);
   h_sumkine_kineE_gsgs_cm90->SetDirectory(0);
   h_sumkine_kineE_gsgs_cm90->SetTitle(Form("Sum E_{kine} vs E_{kine} , (12c12c, gsgs, 43<#theta_1<47 or 43<#theta_2<47)"));
   h_sumkine_kineE_gsgs_cm90->GetXaxis()->SetTitle("E_{kine} [MeV]");
   h_sumkine_kineE_gsgs_cm90->GetYaxis()->SetTitle("sum E_{kine} [MeV]");
   gPad->SetLogz();
   //   h_sumkine_Ebeam_gsgs_cm90->SetMaximum(100);
   h_sumkine_kineE_gsgs_cm90->SetMinimum(1);
   h_sumkine_kineE_gsgs_cm90->Draw("colz");
   sum_kine_beam->Draw("same");

   TCanvas *c34 = new TCanvas("c34", "c34", 1000, 1000);
   c34->Divide(2,2);
   c34->cd(1);
   h_philab_philab_cutphi->SetDirectory(0);
   h_philab_philab_cutphi->SetTitle(Form("Phi_LAB Phi_LAB (phi1-phi2-180 < %d )", (int)del_phi));
   h_philab_philab_cutphi->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_cutphi->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_cutphi->SetMinimum(1);
   h_philab_philab_cutphi->Draw("colz");
   c34->cd(2);
   h_philab_philab_12c12c->SetDirectory(0);
   h_philab_philab_12c12c->SetTitle(Form("Phi_LAB Phi_LAB (12c12c)"));
   h_philab_philab_12c12c->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_12c12c->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_12c12c->SetMinimum(1);
   h_philab_philab_12c12c->Draw("colz");
   c34->cd(3);
   h_philab_philab_gsgs->SetDirectory(0);
   h_philab_philab_gsgs->SetTitle(Form("Phi_LAB Phi_LAB (gsgs)"));
   h_philab_philab_gsgs->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_gsgs->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_gsgs->SetMinimum(1);
   h_philab_philab_gsgs->Draw("colz");
   c34->cd(4);
   h_philab_philab_gsgs_cm90->SetDirectory(0);
   h_philab_philab_gsgs_cm90->SetTitle(Form("Phi_LAB Phi_LAB (gsgs,  43<#theta_1<47 or 43<#theta_2<47)"));
   h_philab_philab_gsgs_cm90->GetXaxis()->SetTitle("track1_#phi_{LAB} [deg]");
   h_philab_philab_gsgs_cm90->GetYaxis()->SetTitle("track2_#phi_{LAB} [deg]");
   gPad->SetLogz();
   h_philab_philab_gsgs_cm90->SetMinimum(1);
   h_philab_philab_gsgs_cm90->Draw("colz");

   TCanvas *c35 = new TCanvas("c35", "c35");
   c35->cd();
   h_Ebcm_DeltaE_gsgs_cm90->SetDirectory(0);
   h_Ebcm_DeltaE_gsgs_cm90->Draw("colz");

   TCanvas *c36 = new TCanvas("c36", "c36", 1000, 1000);
   c36->Divide(2,2);
   c36->cd(1);
   h_Ebcm_theta_gsgs_rebin->SetDirectory(0);
   h_Ebcm_theta_gsgs_rebin->SetTitle("Reaction energy in c.m. vs #theta_{c.m.} (small) in gsgs");
   h_Ebcm_theta_gsgs_rebin->GetXaxis()->SetTitle("E_{c.m.} [MeV]");
   h_Ebcm_theta_gsgs_rebin->GetYaxis()->SetTitle("#theta_{c.m.} [deg]");
   gPad->SetLogz();
   h_Ebcm_theta_gsgs_rebin->SetMinimum(1);
   h_Ebcm_theta_gsgs_rebin->Draw("colz");
   c36->cd(2);
   h_Ebcm_theta1_gsgs_rebin->SetDirectory(0);
   h_Ebcm_theta1_gsgs_rebin->SetTitle("Reaction energy in c.m. vs #theta_{1, c.m.} in gsgs");
   h_Ebcm_theta1_gsgs_rebin->GetXaxis()->SetTitle("E_{c.m.} [MeV]");
   h_Ebcm_theta1_gsgs_rebin->GetYaxis()->SetTitle("#theta_{1, c.m.} [deg]");
   gPad->SetLogz();
   h_Ebcm_theta1_gsgs_rebin->SetMinimum(1);
   h_Ebcm_theta1_gsgs_rebin->Draw("colz");
   c36->cd(3);
   h_Ebcm_theta2_gsgs_rebin->SetDirectory(0);
   h_Ebcm_theta2_gsgs_rebin->SetTitle("Reaction energy in c.m. vs #theta_{c.m.} in gsgs");
   h_Ebcm_theta2_gsgs_rebin->GetXaxis()->SetTitle("E_{c.m.} [MeV]");
   h_Ebcm_theta2_gsgs_rebin->GetYaxis()->SetTitle("#theta_{c.m.} [deg]");
   gPad->SetLogz();
   h_Ebcm_theta2_gsgs_rebin->SetMinimum(1);
   h_Ebcm_theta2_gsgs_rebin->Draw("colz");
   c36->cd(4);
   h_Ebcm_theta_all_gsgs_rebin->SetDirectory(0);
   h_Ebcm_theta_all_gsgs_rebin->SetTitle("Reaction energy in c.m. vs #theta_{c.m.} in gsgs");
   h_Ebcm_theta_all_gsgs_rebin->GetXaxis()->SetTitle("E_{c.m.} [MeV]");
   h_Ebcm_theta_all_gsgs_rebin->GetYaxis()->SetTitle("#theta_{c.m.} [deg]");
   gPad->SetLogz();
   h_Ebcm_theta_all_gsgs_rebin->SetMinimum(1);
   h_Ebcm_theta_all_gsgs_rebin->Draw("colz");

#endif

#ifdef vertex_depth
   draw_dep("c40", "gsgs", "full", n_group, n_div, h_kineE_thetalab_gsgs_index, kine_gsgs_i);
   //   draw_dep("c41", "gsgs", "center", n_group, n_div, h_kineE_thetalab_gsgs_index, kine_gsgs_i);
   //   draw_dep("c42", "gsgs", "edge", n_group, n_div, h_kineE_thetalab_gsgs_index, kine_gsgs_i);
   draw_dep("c43", "gsex", "full", n_group, n_div, h_kineE_thetalab_gsex_index, kine_gsex_i);
   //   draw_dep("c44", "gsex", "center", n_group, n_div, h_kineE_thetalab_gsex_index, kine_gsex_i);
   //   draw_dep("c45", "gsex", "edge", n_group, n_div, h_kineE_thetalab_gsex_index, kine_gsex_i);
   draw_dep("c46", "exex", "full", n_group, n_div, h_kineE_thetalab_exex_index, kine_exex_i);
   //   draw_dep("c47", "exex", "center", n_group, n_div, h_kineE_thetalab_exex_index, kine_exex_i);
   //   draw_dep("c48", "exex", "edge", n_group, n_div, h_kineE_thetalab_exex_index, kine_exex_i);

#endif

#ifdef rough_cross
   TCanvas *c50 = new TCanvas("c50", "c50");
   c50->cd();
   h_thetalab_thetalab_gsgs->SetDirectory(0);
   h_thetalab_thetalab_gsgs->SetTitle(Form("Theta_LAB Theta_LAB (gsgs)"));
   h_thetalab_thetalab_gsgs->GetXaxis()->SetTitle("track1_#theta_{LAB} [deg]");
   h_thetalab_thetalab_gsgs->GetYaxis()->SetTitle("track2_#theta_{LAB} [deg]");
   gPad->SetLogz();
   h_thetalab_thetalab_gsgs->SetMinimum(1);
   h_thetalab_thetalab_gsgs->Draw("colz");
   angle_gsgs_0->Draw("same");
   theta_gsgs->Draw("same");

   TCanvas *c51 = new TCanvas("c51", "c51");
   c51->cd();
   sigma_Ebcm_gsgs_cm90->SetMarkerStyle(20);
   sigma_Ebcm_gsgs_cm90->SetMarkerSize(1.2);
   sigma_Ebcm_gsgs_cm90->SetMarkerColor(kBlue);
   sigma_Ebcm_gsgs_cm90->SetLineColor(kBlue);
   sigma_Ebcm_gsgs_cm90->SetTitle("Reaction energy in c.m. vs cross section");
   sigma_Ebcm_gsgs_cm90->GetXaxis()->SetTitle("E_{c.m.} [MeV]");
   sigma_Ebcm_gsgs_cm90->GetYaxis()->SetTitle("rough cross section [mb/sr]");
   sigma_Ebcm_gsgs_cm90->GetXaxis()->SetLimits(0, 35);
   sigma_Ebcm_gsgs_cm90->GetYaxis()->SetRangeUser(1e-2, 1e+2);
   sigma_Ebcm_gsgs_cm90->Draw("APL");
   emlin_90->Draw("PL same");
   wiela_gsgs_90->Draw("PL same");
   reill_90->Draw("PL same");
   gPad->SetLogy();

   TLegend *leg1 = new TLegend(0.68, 0.70, 0.90, 0.90);
   leg1->SetTextFont(42);
   leg1->SetTextSize(0.035);
   leg1->SetFillStyle(0);
   leg1->SetBorderSize(1);
   leg1->AddEntry(sigma_Ebcm_gsgs_cm90, "This work", "PL");
   //   leg1->AddEntry(emlin_90, "H.Emling et.al", "PL");
   //   leg1->AddEntry(wiela_gsgs_90, "R.Wieland et.al", "PL");
   leg1->AddEntry(reill_90, "W.Reilly et.al", "PL");
   leg1->Draw("same");
   c51->Update();
   //   c51->SaveAs(Form("./can_output/sigma_Ebcm_gsgs_cm90_logy.pdf"));

   /*
   TCanvas *c51_scale = new TCanvas("c51_scale", "c51_scale");
   c51_scale->cd();
   h_Ebcm_gsgs_cm90->SetDirectory(0);
   h_Ebcm_gsgs_cm90->SetLineColor(kBlue);
   h_Ebcm_gsgs_cm90->SetLineWidth(2);
   h_Ebcm_gsgs_cm90->SetMinimum(0.5);
   h_Ebcm_gsgs_cm90->SetMaximum(1e+2);
   h_Ebcm_gsgs_cm90->SetTitle(Form("Estimated E_{beam.cm} (12c12c, gsgs, 43<#theta_1<47 or 43<#theta_2<47)"));
   h_Ebcm_gsgs_cm90->GetXaxis()->SetRangeUser(0, 35);
   h_Ebcm_gsgs_cm90->GetXaxis()->SetTitle("E_{beam.cm} [MeV]");
   gPad->SetLogy();
   h_Ebcm_gsgs_cm90->Draw("HIST");
   scale_gsgs_cm90->SetMinimum(5);
   scale_gsgs_cm90->SetMaximum(1e+2);
   scale_gsgs_cm90->Draw("PL same");
   gPad->Update();
   // set second y-axis for cross section
   Double_t xr2 = gPad->GetUxmax();
   Double_t ymin2 = h_Ebcm_gsgs_cm90->GetMinimum();
   Double_t ymax2 = h_Ebcm_gsgs_cm90->GetMaximum();
   TGaxis *r_axis2 = new TGaxis(xr2, ymin2, xr2, ymax2, 5, 500, 510, "+LG");
   r_axis2->SetTitle("cross section [mb/sr]");
   r_axis2->SetLineColor(kBlack);
   r_axis2->SetLabelColor(kBlack);
   r_axis2->SetTitleColor(kBlack);
   r_axis2->Draw();
   c51_scale->Update();
   */

   TCanvas *c52 = new TCanvas("c52", "c52");
   c52->cd();
   sigma_Ebcm_gsgs_cm90_e->SetMarkerStyle(20);
   sigma_Ebcm_gsgs_cm90_e->SetMarkerSize(1.2);
   sigma_Ebcm_gsgs_cm90_e->SetMarkerColor(kBlue);
   sigma_Ebcm_gsgs_cm90_e->SetLineColor(kBlue);
   sigma_Ebcm_gsgs_cm90_e->SetTitle("Reaction energy in c.m. vs cross section with error");
   sigma_Ebcm_gsgs_cm90_e->GetXaxis()->SetTitle("E_{c.m.} [MeV]");
   sigma_Ebcm_gsgs_cm90_e->GetYaxis()->SetTitle("rough cross section [mb/sr]");
   sigma_Ebcm_gsgs_cm90_e->GetXaxis()->SetLimits(0, 35);
   sigma_Ebcm_gsgs_cm90_e->GetYaxis()->SetRangeUser(1e-2, 1e+2);
   sigma_Ebcm_gsgs_cm90_e->Draw("APL");
   //   emlin_90->Draw("PL same");
   //   wiela_gsgs_90->Draw("PL same");
   reill_90->Draw("PL same");
   gPad->SetLogy();

   TLegend *leg2 = new TLegend(0.68, 0.70, 0.90, 0.90);
   leg2->SetTextFont(42);
   leg2->SetTextSize(0.035);
   leg2->SetFillStyle(0);
   leg2->SetBorderSize(1);
   leg2->AddEntry(sigma_Ebcm_gsgs_cm90, "This work", "PL");
   //   leg2->AddEntry(emlin_90, "H.Emling et.al", "PL");
   //   leg2->AddEntry(wiela_gsgs_90, "R.Wieland et.al", "PL");
   leg2->AddEntry(reill_90, "W.Reilly et.al", "PL");
   leg2->Draw("same");
   c52->Update();
   //   c52->SaveAs(Form("./can_output/sigma_Ebcm_gsgs_cm90_error.pdf"));

   TCanvas *c53 = new TCanvas("c53", "c53", 1000, 1000);
   c53->cd();
   h_Ebcm_theta_gsgs_rebin->SetDirectory(0);
   h_Ebcm_theta_gsgs_rebin->SetTitle("Reaction energy in c.m. vs #theta_{c.m.} (small) in gsgs");
   h_Ebcm_theta_gsgs_rebin->GetXaxis()->SetTitle("E_{c.m.} [MeV]");
   h_Ebcm_theta_gsgs_rebin->GetYaxis()->SetTitle("#theta_{c.m.} [deg]");
   gPad->SetLogz();
   h_Ebcm_theta_gsgs_rebin->SetMinimum(1);
   h_Ebcm_theta_gsgs_rebin->Draw("colz");
   //   c53->SaveAs(Form("./can_output/Ebcm_theta_gsgs.pdf"));

   TCanvas *c54 = new TCanvas("c54", "c54");
   c54->cd();
   /*
   sigma_gsgs_cm90->SetMarkerStyle(20);
   sigma_gsgs_cm90->SetMarkerSize(1.2);
   sigma_gsgs_cm90->SetMarkerColor(kBlue);
   sigma_gsgs_cm90->SetLineColor(kBlue);
   sigma_gsgs_cm90->SetTitle("Excitation function of cross-section at 90 deg");
   sigma_gsgs_cm90->GetXaxis()->SetTitle("Reaction energy (c.m.) [MeV]");
   sigma_gsgs_cm90->GetYaxis()->SetTitle("rough d#sigma/d#Omega [mb/sr]");
   sigma_gsgs_cm90->GetXaxis()->SetLimits(0, 35);
   sigma_gsgs_cm90->GetYaxis()->SetRangeUser(1e-2, 1e+2);
   sigma_gsgs_cm90->Draw("APL");
   */

   sigma_Ebcm_gsgs_cm90_e->SetMarkerStyle(20);
   sigma_Ebcm_gsgs_cm90_e->SetMarkerSize(1.2);
   sigma_Ebcm_gsgs_cm90_e->SetMarkerColor(kBlue);
   sigma_Ebcm_gsgs_cm90_e->SetLineColor(kBlue);
   sigma_Ebcm_gsgs_cm90_e->SetTitle("Reaction energy in c.m. vs cross section with error");
   sigma_Ebcm_gsgs_cm90_e->GetXaxis()->SetTitle("E_{c.m.} [MeV]");
   sigma_Ebcm_gsgs_cm90_e->GetYaxis()->SetTitle("rough cross section [mb/sr]");
   sigma_Ebcm_gsgs_cm90_e->GetXaxis()->SetLimits(0, 35);
   sigma_Ebcm_gsgs_cm90_e->GetYaxis()->SetRangeUser(1e-2, 1e+2);
   sigma_Ebcm_gsgs_cm90_e->Draw("APL");

   sigma_gsgs_cm90->SetMarkerStyle(20);
   sigma_gsgs_cm90->SetMarkerSize(1.2);
   sigma_gsgs_cm90->SetMarkerColor(kRed);
   sigma_gsgs_cm90->SetLineColor(kRed);
   sigma_gsgs_cm90->Draw("PL same");

   //   emlin_90->Draw("PL same");
   //   wiela_gsgs_90->Draw("PL same");
   reill_90->Draw("PL same");
   gPad->SetLogy();

   TLegend *leg3 = new TLegend(0.68, 0.70, 0.90, 0.90);
   leg3->SetTextFont(42);
   leg3->SetTextSize(0.035);
   leg3->SetFillStyle(0);
   leg3->SetBorderSize(1);
   leg3->AddEntry(sigma_Ebcm_gsgs_cm90, "This work old version", "PL");
   leg3->AddEntry(sigma_gsgs_cm90, "This work new version", "PL");
   //   leg3->AddEntry(emlin_90, "H.Emling et.al", "PL");
   //   leg3->AddEntry(wiela_gsgs_90, "R.Wieland et.al", "PL");
   leg3->AddEntry(reill_90, "W.Reilly et.al", "PL");
   leg3->Draw("same");
   c54->Update();
   //   c54->SaveAs(Form("./can_output/sigma_Ebcm_gsgs_cm90_error.pdf"));

   TCanvas *c55 = new TCanvas("c55", "c55");
   c55->cd();
   c55->SetLeftMargin(0.1);
   c55->SetRightMargin(0.14);
   //   c55->SetTopMargin(0.08);
   c55->SetBottomMargin(0.1);
   h_cross_gsgs->SetDirectory(0);
   h_cross_gsgs->SetStats(0);
   h_cross_gsgs->SetTitle("Cross-section matrix (gsgs)");
   h_cross_gsgs->GetXaxis()->SetTitle("reaction energy E_{c.m.} [MeV]");
   h_cross_gsgs->GetYaxis()->SetTitle("#theta_{c.m.} [deg]");
   h_cross_gsgs->GetZaxis()->SetTitle("rough d#sigma/d#Omega [mb/sr]");
   h_cross_gsgs->GetXaxis()->SetTitleOffset(1.2);
   h_cross_gsgs->Draw("colz");

   TCanvas *c56 = new TCanvas("c56", "c56");
   c56->cd();
   c56->SetLeftMargin(0.1);
   c56->SetRightMargin(0.14);
   //   c56->SetTopMargin(0.08);
   c56->SetBottomMargin(0.1);
   h_cross_gsgs->SetDirectory(0);
   h_cross_gsgs->SetStats(0);
   h_cross_gsgs->SetTitle("Cross-section matrix (gsgs)");
   h_cross_gsgs->GetXaxis()->SetTitle("reaction energy E_{c.m.} [MeV]");
   h_cross_gsgs->GetYaxis()->SetTitle("#theta_{c.m.} [deg]");
   h_cross_gsgs->GetZaxis()->SetTitle("rough d#sigma/d#Omega [mb/sr]");
   gPad->SetLogz();
   h_cross_gsgs->SetMinimum(1e-2);
   h_cross_gsgs->SetMaximum(1e2);
   h_cross_gsgs->GetXaxis()->SetTitleOffset(1.2);
   h_cross_gsgs->Draw("colz");

#endif

   TCanvas *c60 = new TCanvas("c60", "c60", 1000, 1000);
   c60->Divide(2,2);
   c60->cd(1);
   h_Ebcm_theta_gsgs_rebin->SetDirectory(0);
   h_Ebcm_theta_gsgs_rebin->SetTitle("Reaction energy in c.m. vs #theta_{c.m.} (small) in gsgs");
   h_Ebcm_theta_gsgs_rebin->GetXaxis()->SetTitle("E_{c.m.} [MeV]");
   h_Ebcm_theta_gsgs_rebin->GetYaxis()->SetTitle("#theta_{c.m.} [deg]");
   gPad->SetLogz();
   h_Ebcm_theta_gsgs_rebin->SetMinimum(1);
   h_Ebcm_theta_gsgs_rebin->Draw("colz");
   c60->cd(2);
   h_Ebcm_theta1_gsgs_rebin->SetDirectory(0);
   h_Ebcm_theta1_gsgs_rebin->SetTitle("Reaction energy in c.m. vs #theta_{1, c.m.} in gsgs");
   h_Ebcm_theta1_gsgs_rebin->GetXaxis()->SetTitle("E_{c.m.} [MeV]");
   h_Ebcm_theta1_gsgs_rebin->GetYaxis()->SetTitle("#theta_{1, c.m.} [deg]");
   gPad->SetLogz();
   h_Ebcm_theta1_gsgs_rebin->SetMinimum(1);
   h_Ebcm_theta1_gsgs_rebin->Draw("colz");
   c60->cd(3);
   h_Ebcm_theta2_gsgs_rebin->SetDirectory(0);
   h_Ebcm_theta2_gsgs_rebin->SetTitle("Reaction energy in c.m. vs #theta_{c.m.} in gsgs");
   h_Ebcm_theta2_gsgs_rebin->GetXaxis()->SetTitle("E_{c.m.} [MeV]");
   h_Ebcm_theta2_gsgs_rebin->GetYaxis()->SetTitle("#theta_{c.m.} [deg]");
   gPad->SetLogz();
   h_Ebcm_theta2_gsgs_rebin->SetMinimum(1);
   h_Ebcm_theta2_gsgs_rebin->Draw("colz");
   c60->cd(4);
   h_Ebcm_theta_all_gsgs_rebin->SetDirectory(0);
   h_Ebcm_theta_all_gsgs_rebin->SetTitle("Reaction energy in c.m. vs #theta_{c.m.} in gsgs");
   h_Ebcm_theta_all_gsgs_rebin->GetXaxis()->SetTitle("E_{c.m.} [MeV]");
   h_Ebcm_theta_all_gsgs_rebin->GetYaxis()->SetTitle("#theta_{c.m.} [deg]");
   gPad->SetLogz();
   h_Ebcm_theta_all_gsgs_rebin->SetMinimum(1);
   h_Ebcm_theta_all_gsgs_rebin->Draw("colz");

   TCanvas *c61 = new TCanvas("c61", "c61");
   c61->cd();
   h_dif_thetalab_gsgs->SetDirectory(0);
   h_dif_thetalab_gsgs->SetTitle("Difference of #theta in gsgs");
   h_dif_thetalab_gsgs->GetXaxis()->SetTitle("diff #theta [deg]");
   h_dif_thetalab_gsgs->Draw("");

   TCanvas *c62 = new TCanvas("c62", "c62");
   c62->cd();
   h_ave_philab_gsgs_Ere->SetDirectory(0);
   h_ave_philab_gsgs_Ere->SetLineColor(kBlue);
   //   h_ave_philab_gsgs_Ere->SetLineWidth(2);
   h_ave_philab_gsgs_Ere->Rebin(phi_rb);
   h_ave_philab_gsgs_Ere->SetTitle(Form("average of Phi_lab (gsgs, Ere > 30 MeV)"));
   h_ave_philab_gsgs_Ere->GetXaxis()->SetTitle("ave_phi [deg]");
   h_ave_philab_gsgs_Ere->Draw("");

   // Saving histograms in a .root file ...
   Results->cd();
   h_rmax->Write();
   h_rmax_12c->Write();

   // charge range

   // dEdx Vs Total Range

   // Kinematics
   h_kineE_thetalab_carbon->Write();
   h_kineE_thetalab_gsgs->Write();
   h_kineE_thetalab_gsex->Write();
   h_kineE_thetalab_exex->Write();
   h_sumkine_kineE_gsgs->Write();
   h_sumkine_kineE_ver_gsgs->Write();
   h_sumkine_kineE_gsgs_cm90->Write();
   h_sumkine_verz_cut12c_ela->Write();
   h_sumkine_verz_gsgs->Write();

   // angle correlations
   // theta
   h_sum_theta_cut12c_ela->Write();
   h_sum_theta_gsgs->Write();
   h_sum_theta_gsex->Write();
   h_sum_theta_exex->Write();
   h_dif_thetalab_gsgs->Write();

   //  theta vs theta
   h_thetalab_thetalab_cut12c_ela->Write();
   h_thetalab_thetalab_gsgs->Write();
   h_thetalab_thetalab_gsgs_cm50->Write();
   h_thetalab_thetalab_gsgs_cm60->Write();
   h_thetalab_thetalab_gsgs_cm70->Write();
   h_thetalab_thetalab_gsgs_cm80->Write();
   h_thetalab_thetalab_gsgs_cm90->Write();
   h_thetalab_thetalab_gsex->Write();
   h_thetalab_thetalab_exex->Write();

   //  range vs theta

   // phi
   h_philab1->Write();
   h_philab1_cutphi->Write();
   h_philab1_12c12c->Write();
   h_philab1_12c12c_ver->Write();
   h_philab1_gsgs->Write();
   h_philab1_gsex->Write();
   h_philab1_exex->Write();
   //   h_philab1_gsgs_cm90->Write();

   h_philab2->Write();
   h_philab2_cutphi->Write();
   h_philab2_12c12c->Write();
   h_philab2_12c12c_ver->Write();
   h_philab2_gsgs->Write();
   h_philab2_gsex->Write();
   h_philab2_exex->Write();
   //   h_philab2_gsgs_cm90->Write();

   h_philab->Write();
   h_philab_cutphi->Write();
   h_philab_12c12c->Write();
   h_philab_12c12c_ver->Write();
   h_philab_gsgs->Write();
   h_philab_gsex->Write();
   h_philab_exex->Write();
   //   h_philab_gsgs_cm90->Write();

   // phi average
   h_ave_philab->Write();
   h_ave_philab_cutphi->Write();
   h_ave_philab_12c12c->Write();
   h_ave_philab_12c12c_ver->Write();
   h_ave_philab_gsgs->Write();
   h_ave_philab_gsex->Write();
   h_ave_philab_exex->Write();

   // phi differences
   h_dif_philab->Write();
   h_dif_philab_cutphi->Write();
   h_dif_philab_12c12c->Write();
   h_dif_philab_12c12c_ver->Write();
   h_dif_philab_gsgs->Write();
   h_dif_philab_gsex->Write();
   h_dif_philab_exex->Write();

   //  phi vs phi
   h_philab_philab->Write();
   h_philab_philab_cutphi->Write();
   h_philab_philab_12c12c->Write();
   h_philab_philab_12c12c_ver->Write();
   h_philab_philab_gsgs->Write();
   h_philab_philab_gsex->Write();
   h_philab_philab_exex->Write();
   h_philab_philab_gsgs_cm90->Write();

   // vertex of tracks
   h_verz_cut12c_ela->Write();
   h_verz_gsgs->Write();
   h_verz_gsgs_cm50->Write();
   h_verz_gsgs_cm60->Write();
   h_verz_gsgs_cm70->Write();
   h_verz_gsgs_cm80->Write();
   h_verz_gsgs_cm90->Write();

   h_verz_gsex->Write();
   h_verz_exex->Write();
   h_verxy_cut12c_ela->Write();
   h_verxy_gsgs->Write();
   h_verxy_gsex->Write();
   h_verxy_exex->Write();

   // Beam energy estimation
   h_Ebeam_gsgs->Write();
   h_Ebeam_gsgs_cm50->Write();
   h_Ebeam_gsgs_cm60->Write();
   h_Ebeam_gsgs_cm70->Write();
   h_Ebeam_gsgs_cm80->Write();
   h_Ebeam_gsgs_cm90->Write();

   h_sumkine_Ebeam_gsgs->Write();
   h_sumkine_Ebeam_gsgs_cm90->Write();
   h_sumkine_ver_Ebeam_cut12c_ela->Write();
   h_sumkine_ver_Ebeam_gsgs->Write();

   h_Ebcm_gsgs->Write();
   h_Ebcm_gsgs_cm50->Write();
   h_Ebcm_gsgs_cm60->Write();
   h_Ebcm_gsgs_cm70->Write();
   h_Ebcm_gsgs_cm80->Write();
   h_Ebcm_gsgs_cm90->Write();
   h_Ebcm_gsgs_cm90_cs->Write();
   h_Ebcm_DeltaE_gsgs_cm90->Write();

   h_Ebcm_theta_gsgs->Write();
   h_Ebcm_theta_gsgs_rebin->Write();

   // Excitation energy
   h_dE_12c->Write();
   h_dE_gsgs->Write();
   h_dE_gsex->Write();
   h_dE_exex->Write();

   // Others ...

#ifdef vertex_depth
   for(Int_t i = 0; i < n_group; i++){
      h_verz_gsgs_index[i]->Write();
      h_verz_gsex_index[i]->Write();
      h_verz_exex_index[i]->Write();
      h_verxy_gsgs_index[i]->Write();
      h_verxy_gsex_index[i]->Write();
      h_verxy_exex_index[i]->Write();
      h_kineE_thetalab_gsgs_index[i]->Write();
      h_kineE_thetalab_gsex_index[i]->Write();
      h_kineE_thetalab_exex_index[i]->Write();
      h_thetalab_thetalab_gsgs_index[i]->Write();
      h_thetalab_thetalab_gsex_index[i]->Write();
      h_thetalab_thetalab_exex_index[i]->Write();
   }

#endif

   // save cuts
   cut12c->Write("charge_range_12c");
   theta_gsgs->Write("theta_cut_gsgs");
   theta_gsex->Write("theta_cut_gsex");
   theta_exex->Write("theta_cut_exex");

   // save lines
   kine_gsgs_0  ->Write("kine_12c_gsgs_z0"  );
   kine_gsgs_50 ->Write("kine_12c_gsgs_z50" );
   kine_gsgs_100->Write("kine_12c_gsgs_z100");
   kine_gsgs_150->Write("kine_12c_gsgs_z150");
   kine_gsgs_200->Write("kine_12c_gsgs_z200");
   kine_gsgs_250->Write("kine_12c_gsgs_z250");
   kine_gsgs_300->Write("kine_12c_gsgs_z300");
   kine_gsgs_350->Write("kine_12c_gsgs_z350");
   kine_gsgs_400->Write("kine_12c_gsgs_z400");
   kine_gsgs_450->Write("kine_12c_gsgs_z450");
   kine_gsgs_500->Write("kine_12c_gsgs_z500");
   kine_gsgs_550->Write("kine_12c_gsgs_z550");
   kine_gsgs_600->Write("kine_12c_gsgs_z600");
   kine_gsgs_650->Write("kine_12c_gsgs_z650");
   kine_gsgs_700->Write("kine_12c_gsgs_z700");
   kine_gsgs_750->Write("kine_12c_gsgs_z750");
   kine_gsgs_800->Write("kine_12c_gsgs_z800");

   kine_gsex_0->Write( "kine_12c_gsex_z0" );

   kine_exex_0->Write( "kine_12c_exex_z0" );

   angle_gsgs_0->Write("angle_12c_gsgs_z0");
   angle_gsex_0->Write("angle_12c_gsex_z0");
   angle_exex_0->Write("angle_12c_exex_z0");

   sum_kine_beam->Write("sum_kine_beam");
   f_Ebeam->Write("f_Ebeam_vertz");
   f_vertz->Write("f_vertz_Ebeam");

   sigma_Ebcm_gsgs_cm90->Write("cs_thiswork_gsgs_theta_90_Ecm_0-35MeV");
   sigma_Ebcm_gsgs_cm90_e->Write("cs_thiswork_gsgs_theta_90_Ecm_0-35MeV_error");
   emlin_90->Write("cs_emlin_gsgs_theta_90_Ecm_10-38MeV");
   reill_90->Write("cs_reill_gsgs_theta_90_Ecm_13-38MeV");
   wiela_gsgs_90->Write("cs_wiela_gsgs_theta_90_Ecm_20-30MeV");
   Results->Close();

   // cout of information
   std::cout << std::string(70, ' ') << std::endl;
   std::cout << "Finished analysis. Displaying analysis results..." << std::endl;
   std::cout << " Number of all events: " << nevents << std::endl;
   /*
   std::cout << " Maximum radius of hits: " << max_r_max << " mm, Trigger radius: " << r_tri << " mm" << std::endl;
   std::cout << " Maximum radius of hits in 12c12c events: " << max_r_max_12c << " mm, Trigger radius: " << r_tri_12c << " mm" << std::endl;
   */

   // stop timer
   timer.Stop();
   Double_t rtime = timer.RealTime();
   Double_t ctime = timer.CpuTime();
   std::cout << std::endl;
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

TGraph* read_crosssection(TString crossFile){

   Int_t n_cs = 0;
   Double_t E, cs;
   std::vector<std::vector<Double_t>> plot(0, std::vector<Double_t>(0,0));
   std::vector<std::pair<Double_t, Double_t>> data;

   #ifdef debug_mode
   // Debug: Check if file exists and current working directory
   std::cout << "DEBUG ReadKinematics: pwd = " << gSystem->pwd() << std::endl;
   std::cout << "DEBUG ReadKinematics: Attempting to read: " << crossFile << std::endl;
   if (gSystem->AccessPathName(crossFile.Data(), kFileExists)) {
      std::cout << "DEBUG ReadKinematics: FILE NOT FOUND!" << std::endl;
   } else {
      std::cout << "DEBUG ReadKinematics: File found" << std::endl;
   }
#endif
   std::ifstream *crossStr = new std::ifstream(crossFile.Data());

   if (!crossStr -> is_open() || !crossStr -> good()){
      std::cout << "Warning : No kinematics file found or cannot read: " << crossFile << std::endl;
      return new TGraph();
   }
   string line;
   while (getline(*crossStr, line)){
      if(line.empty() || line[0] == '#'){
         continue;
      }
      istringstream iss(line);
      if (iss >> E >> cs){
         data.emplace_back(E, cs);
      }
      else{
      std::cerr << "failed to parse line: " << line << std::endl;
      }
   }
#ifdef debug_mode
      std::cout << "DEBUG ReadKinematics: Successfully read " << data.size() << " points" << std::endl;
#endif
   if (data.size() == 0){
      std::cout << " Warning : No data read from kinematics file: " << crossFile << std::endl;
   }
   n_cs = data.size();
   sort(data.begin(), data.end(),[](const auto &a, auto &b){return a.first > b.first;});
#ifdef debug_mode
   std::cout << "DEBUG ReadKinematics: check vector size of Ecm : " << n_cs << std::endl;
#endif

   plot.resize(2, vector<Double_t> (0));
   for (Int_t i = 0; i < n_cs; i++){
      plot.at(0).push_back(data[i].first);
      plot.at(1).push_back(data[i].second);
   }
   if(n_cs != plot.at(0).size()){
      std::cout << "something wrong about filling data in making TGraph of cross section!!!"<<std::endl;
      std::cout << "  skipping drawing of cross section!!!"<<std::endl;
   }
   TGraph *gcs = new TGraph(n_cs, plot.at(0).data(), plot.at(1).data());
   return gcs;
}

TGraph* read_crosssection_lab(TString crossFile){

   Int_t n_cs = 0;
   Double_t Elab, cs;
   std::vector<std::vector<Double_t>> plot(0, std::vector<Double_t>(0,0));
   std::vector<std::pair<Double_t, Double_t>> data;

   #ifdef debug_mode
   // Debug: Check if file exists and current working directory
   std::cout << "DEBUG ReadKinematics: pwd = " << gSystem->pwd() << std::endl;
   std::cout << "DEBUG ReadKinematics: Attempting to read: " << crossFile << std::endl;
   if (gSystem->AccessPathName(crossFile.Data(), kFileExists)) {
      std::cout << "DEBUG ReadKinematics: FILE NOT FOUND!" << std::endl;
   } else {
      std::cout << "DEBUG ReadKinematics: File found" << std::endl;
   }
#endif
   std::ifstream *crossStr = new std::ifstream(crossFile.Data());

   if (!crossStr -> is_open() || !crossStr -> good()){
      std::cout << "Warning : No kinematics file found or cannot read: " << crossFile << std::endl;
      return new TGraph();
   }
   string line;
   while (getline(*crossStr, line)){
      if(line.empty() || line[0] == '#'){
         continue;
      }
      istringstream iss(line);
      if (iss >> Elab >> cs){
         data.emplace_back(Elab/2, cs);
      }
      else{
      std::cerr << "failed to parse line: " << line << std::endl;
      }
   }
#ifdef debug_mode
      std::cout << "DEBUG ReadKinematics: Successfully read " << data.size() << " points" << std::endl;
#endif
   if (data.size() == 0){
      std::cout << " Warning : No data read from kinematics file: " << crossFile << std::endl;
   }
   n_cs = data.size();
   sort(data.begin(), data.end(),[](const auto &a, auto &b){return a.first > b.first;});
#ifdef debug_mode
   std::cout << "DEBUG ReadKinematics: check vector size of Ecm : " << n_cs << std::endl;
#endif

   plot.resize(2, vector<Double_t> (0));
   for (Int_t i = 0; i < n_cs; i++){
      plot.at(0).push_back(data[i].first);
      plot.at(1).push_back(data[i].second);
   }
   if(n_cs != plot.at(0).size()){
      std::cout << "something wrong about filling data in making TGraph of cross section!!!"<<std::endl;
      std::cout << "  skipping drawing of cross section!!!"<<std::endl;
   }
   TGraph *gcs = new TGraph(n_cs, plot.at(0).data(), plot.at(1).data());
   return gcs;
}

TH2F* Rebin2DCentering(TH2F *h, Double_t dx, Double_t dy, const char *name, Double_t x_cen, Double_t y_cen){

   if (!h){
      throw std::invalid_argument("Invalid histogram");
   }

   // For boundary of bin and map of old and new bin number
   struct AxisData {
      std::vector<Double_t> edges;
      std::vector<Int_t> map;
   };

   // calculation for x and y axis
   auto calc = [](const TAxis *axis, Double_t width, Double_t center) -> AxisData {

      const Double_t eps = 1.e-6;
      Int_t n = axis->GetNbins();
      Double_t dw = axis->GetBinWidth(1);
      std::vector<Int_t> cuts;
      AxisData result;

      // check of enterd situation
      if (axis->GetXbins()->GetSize() || !std::isfinite(width) || width <= 0. || !std::isfinite(center) || !std::isfinite(dw) || dw <= 0.){
         throw std::invalid_argument("Invalid axis or width");
      }

      // calculate number of bins to merge
      Double_t ratio = width / dw;
      Double_t rounded = std::round(ratio);

      if (!std::isfinite(ratio) || rounded < 1 || rounded > n || std::abs(ratio - rounded) > eps){
            throw std::invalid_argument("Invalid rebin width");
      }
      Int_t group = static_cast<Int_t>(rounded);

      // calculate offset of starting points
      Double_t edge = center - width / 2.;
      Double_t offset = (edge - axis->GetXmin()) / dw;
      Double_t phase = std::fmod(offset, group);
      Int_t shift = std::lround(phase);
      if (!std::isfinite(phase) || std::abs(phase - std::round(phase)) > eps){
         throw std::invalid_argument("Bin edges do not match");
      }
      shift %= group;
      if (shift < 0){
         shift += group;
      }

      // Save boundary positions of new bins in terms of original bin units
      cuts.push_back(0);
      Int_t first = (shift == 0) ? group : shift;
      for (Long64_t i = first; i < n; i += group){
         cuts.push_back(i);
      }
      cuts.push_back(n);

      // Make new boundary of bins
      result.edges.push_back(axis->GetXmin());
      for (std::size_t i = 1; i + 1 < cuts.size(); i++){
         result.edges.push_back(axis->GetBinLowEdge(cuts[i] + 1));
      }
      result.edges.push_back(axis->GetXmax());

      // Create a mapping between original bin numbers and new bin numbers
      Int_t nbins = result.edges.size() - 1;
      result.map.resize(n + 2);
      result.map[0] = 0;
      result.map[n + 1] = nbins + 1;
      for (Int_t i = 1; i <= nbins; i++) {
         for (Int_t j = cuts[i - 1] + 1; j <= cuts[i]; j++){
            result.map[j] = i;
         }
      }
      return result;
   };

    // Calculate bin group for x and y axes
   auto x = calc(h->GetXaxis(), dx, x_cen);
   auto y = calc(h->GetYaxis(), dy, y_cen);
   Int_t nx = x.edges.size() - 1;
   Int_t ny = y.edges.size() - 1;

   // Make new histogram
   TH2F *hout = new TH2F(name, h->GetTitle(), nx, x.edges.data(), ny, y.edges.data());
   hout->GetXaxis()->SetTitle(h->GetXaxis()->GetTitle());
   hout->GetYaxis()->SetTitle(h->GetYaxis()->GetTitle());
   hout->GetZaxis()->SetTitle(h->GetZaxis()->GetTitle());

   // Storing statistival errors
   if (!hout->GetSumw2N()) hout->Sumw2();
   std::vector<Double_t> err2(hout->GetNcells(), 0.);

    // Combine counts and statical errors including underflow and overflow
   for (Int_t iy = 0; iy <= h->GetNbinsY() + 1; iy++) {
      for (Int_t ix = 0; ix <= h->GetNbinsX() + 1; ix++) {
         Int_t bin = hout->GetBin(x.map[ix], y.map[iy]);
         Double_t count = h->GetBinContent(ix, iy);
         Double_t error = h->GetBinError(ix, iy);
         hout->AddBinContent(bin, count);
         err2[bin] += error * error;
      }
   }

   // Set statistical errors
   for (Int_t i = 0; i < hout->GetNcells(); i++){
      hout->SetBinError(i, std::sqrt(err2[i]));
   }

   // Update statistial info
   hout->ResetStats();
   hout->SetEntries(h->GetEntries());

   return hout;
}

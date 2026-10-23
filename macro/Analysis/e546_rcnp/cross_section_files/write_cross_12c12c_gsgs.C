#include <iostream>
#include <string>
#include <sstream>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TAxis.h>
#include <TEventList.h>
#include <TH1F.h>
#include <TH2.h>
#include <TROOT.h>
#include <TTree.h>
#include <TFile.h>
#include"TString.h"
#include"TFile.h"
#include"TTree.h"
#include"TH1.h"
#include"TH2.h"
#include"TH3.h"
#include"TClonesArray.h"
#include"TCanvas.h"
#include"TMath.h"
#include<fstream>
#include<vector>
#include"TChain.h"

TGraph* read_crosssection(TString crossFile);
TGraph* read_crosssection_lab(TString crossFile);

void write_cross_12c12c_gsgs(){
   //Read cs file from W.Reilly et.al Nuovo Cimento A 13 (1973) 913-922 fig.2
   TString infi1 = "c12c12_gsgs_theta_50_Ecm_mb_sr_13-38MeV.txt";
   TString infi2 = "c12c12_gsgs_theta_60_Ecm_mb_sr_13-38MeV.txt";
   TString infi3 = "c12c12_gsgs_theta_70_Ecm_mb_sr_13-38MeV.txt";
   TString infi4 = "c12c12_gsgs_theta_80_Ecm_mb_sr_13-38MeV.txt";

   //hist difinition
   TGraph *cm50 = read_crosssection(infi1);
   TGraph *cm60 = read_crosssection(infi2);
   TGraph *cm70 = read_crosssection(infi3);
   TGraph *cm80 = read_crosssection(infi4);

   cm50->SetLineWidth(2);
   cm50->SetMarkerStyle(20);
   cm50->SetMarkerSize(0.8);
   cm50->SetLineColor(kBlack);
   cm50->SetMarkerColor(kBlack);
   cm60->SetLineWidth(2);
   cm60->SetMarkerStyle(20);
   cm60->SetMarkerSize(0.8);
   cm60->SetLineColor(kBlack);
   cm60->SetMarkerColor(kBlack);
   cm70->SetLineWidth(2);
   cm70->SetMarkerStyle(20);
   cm70->SetMarkerSize(0.8);
   cm70->SetLineColor(kBlack);
   cm70->SetMarkerColor(kBlack);
   cm80->SetLineWidth(2);
   cm80->SetMarkerStyle(20);
   cm80->SetMarkerSize(0.8);
   cm80->SetLineColor(kBlack);
   cm80->SetMarkerColor(kBlack);

   //write
   TCanvas* c1 = new TCanvas("c1","c1", 1000, 800);
   c1->Divide(2,2);
   c1->cd(1);
   TH1F *hr1 = gPad->DrawFrame(10, 1e-1, 40, 1e+2);
   hr1->SetTitle("E_{c.m.} and cross section of ^{12}C + ^{12}C at #theta_{c.m.} = 50 deg");
   hr1->SetXTitle("E_{c.m.} [MeV]");
   hr1->SetYTitle("Cross section (d#sigma/d#Omega) [mb/sr]");
   cm50->Draw("PL same");
   gPad->SetLogy();

   c1->cd(2);
   TH1F *hr2 = gPad->DrawFrame(10, 1e-1, 40, 1e+2);
   hr2->SetTitle("E_{c.m.} and cross section of ^{12}C + ^{12}C at #theta_{c.m.} = 60 deg");
   hr2->SetXTitle("E_{c.m.} [MeV]");
   hr2->SetYTitle("Cross section (d#sigma/d#Omega) [mb/sr]");
   cm60->Draw("PL same");
   gPad->SetLogy();

   c1->cd(3);
   TH1F *hr3 = gPad->DrawFrame(10, 1e-1, 40, 1e+2);
   hr3->SetTitle("E_{c.m.} and cross section of ^{12}C + ^{12}C at #theta_{c.m.} = 70 deg");
   hr3->SetXTitle("E_{c.m.} [MeV]");
   hr3->SetYTitle("Cross section (d#sigma/d#Omega) [mb/sr]");
   cm70->Draw("PL same");
   gPad->SetLogy();

   c1->cd(4);
   TH1F *hr4 = gPad->DrawFrame(10, 5e-3, 40, 1e+1);
   hr4->SetTitle("E_{c.m.} and cross section of ^{12}C + ^{12}C at #theta_{c.m.} = 80 deg");
   hr4->SetXTitle("E_{c.m.} [MeV]");
   hr4->SetYTitle("Cross section (d#sigma/d#Omega) [mb/sr]");
   cm80->Draw("PL same");
   gPad->SetLogy();
   c1->Update();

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
      std::cout << "something wrong about filling data in making TGraph of cross section (Elab term)!!!"<<std::endl;
      std::cout << "  skipping drawing of cross section!!!"<<std::endl;
   }
   TGraph *gcs = new TGraph(n_cs, plot.at(0).data(), plot.at(1).data());
   return gcs;
}

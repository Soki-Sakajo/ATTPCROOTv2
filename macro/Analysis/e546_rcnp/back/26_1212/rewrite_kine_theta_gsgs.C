#include <TCanvas.h>
#include <TH1.h>
#include <TH2.h>
#include <TROOT.h>
#include <TTree.h>
#include <TFile.h>
#include"TFile.h"
#include"TH1.h"
#include"TH2.h"
#include"TH3.h"
#include"TCanvas.h"
#include<vector>

void rewrite_kine_theta_gsgs(){

   std::cout << std::endl;

   // param
   //  Int_t w_l = 5;
   Int_t w_l = 3;
   Int_t b_d = 1;
   Int_t b_u = 10;
   //  Int_t r_d = 10;
   //  Int_t r_u = 80;
   Int_t r_d = 20;
   Int_t r_u = 70;

   //input
   TFile *f1 = new TFile(Form("data2/c12_12c12c/ana_results_all_hists_76matm_run28-run112_vd4.07.root"), "read");
   //   TFile *f2 = new TFile("data2/c12_12c12c/sum_kine_lines_E69.5.root", "read");

   //   if(!f1 || f1->IsZombie() || !f2 || f2->IsZombie()){
   if(!f1 || f1->IsZombie()){
      cerr<<"failed to open the file"<<endl;
      std::cout << std::endl;
      gSystem->Exit(1);
   }

   TH2F *h_kine = (TH2F*) f1->Get("h_kineE_thetalab_gsgs");
   TH2F *h_kine_0 = (TH2F*) f1->Get("h_kineE_thetalab_gsgs_index_0");
   TH2F *h_kine_1 = (TH2F*) f1->Get("h_kineE_thetalab_gsgs_index_1");
   TH2F *h_kine_2 = (TH2F*) f1->Get("h_kineE_thetalab_gsgs_index_2");
   TH2F *h_kine_3 = (TH2F*) f1->Get("h_kineE_thetalab_gsgs_index_3");
   TH2F *h_kine_4 = (TH2F*) f1->Get("h_kineE_thetalab_gsgs_index_4");

   /*
   TGraph *kine_gsgs_0 =   (TGraph*) f2->Get("kine_12c_gsgs_z0"  );
   TGraph *kine_gsgs_50 =  (TGraph*) f2->Get("kine_12c_gsgs_z50" );
   TGraph *kine_gsgs_100 = (TGraph*) f2->Get("kine_12c_gsgs_z100");
   TGraph *kine_gsgs_150 = (TGraph*) f2->Get("kine_12c_gsgs_z150");
   TGraph *kine_gsgs_200 = (TGraph*) f2->Get("kine_12c_gsgs_z200");
   TGraph *kine_gsgs_250 = (TGraph*) f2->Get("kine_12c_gsgs_z250");
   TGraph *kine_gsgs_300 = (TGraph*) f2->Get("kine_12c_gsgs_z300");
   TGraph *kine_gsgs_350 = (TGraph*) f2->Get("kine_12c_gsgs_z350");
   TGraph *kine_gsgs_400 = (TGraph*) f2->Get("kine_12c_gsgs_z400");
   TGraph *kine_gsgs_450 = (TGraph*) f2->Get("kine_12c_gsgs_z450");
   TGraph *kine_gsgs_500 = (TGraph*) f2->Get("kine_12c_gsgs_z500");
   */

   TGraph *kine_gsgs_0 =   (TGraph*) f1->Get("kine_12c_gsgs_z0"  );
   TGraph *kine_gsgs_50 =  (TGraph*) f1->Get("kine_12c_gsgs_z50" );
   TGraph *kine_gsgs_100 = (TGraph*) f1->Get("kine_12c_gsgs_z100");
   TGraph *kine_gsgs_150 = (TGraph*) f1->Get("kine_12c_gsgs_z150");
   TGraph *kine_gsgs_200 = (TGraph*) f1->Get("kine_12c_gsgs_z200");
   TGraph *kine_gsgs_250 = (TGraph*) f1->Get("kine_12c_gsgs_z250");
   TGraph *kine_gsgs_300 = (TGraph*) f1->Get("kine_12c_gsgs_z300");
   TGraph *kine_gsgs_350 = (TGraph*) f1->Get("kine_12c_gsgs_z350");
   TGraph *kine_gsgs_400 = (TGraph*) f1->Get("kine_12c_gsgs_z400");
   TGraph *kine_gsgs_450 = (TGraph*) f1->Get("kine_12c_gsgs_z450");
   TGraph *kine_gsgs_500 = (TGraph*) f1->Get("kine_12c_gsgs_z500");
   TGraph *kine_gsgs_700 = (TGraph*) f1->Get("kine_12c_gsgs_z700");

   //set line width
   kine_gsgs_0->SetLineWidth(w_l);
   kine_gsgs_50->SetLineWidth(w_l);
   kine_gsgs_100->SetLineWidth(w_l);
   kine_gsgs_150->SetLineWidth(w_l);
   kine_gsgs_200->SetLineWidth(w_l);
   kine_gsgs_250->SetLineWidth(w_l);
   kine_gsgs_300->SetLineWidth(w_l);
   kine_gsgs_350->SetLineWidth(w_l);
   kine_gsgs_400->SetLineWidth(w_l);
   kine_gsgs_450->SetLineWidth(w_l);
   kine_gsgs_500->SetLineWidth(w_l);
   kine_gsgs_700->SetLineWidth(w_l);

   TCanvas *c = new TCanvas("c","c");
   c->cd();
   h_kine->SetStats(0);
   //   h_kine->Rebin2D(b_d, b_u);
   h_kine->GetXaxis()->SetRangeUser(15, 80);
   h_kine->GetYaxis()->SetRangeUser(0, 70);
   //   h_kine_0->SetMinimum(1);
   h_kine->SetMaximum(100);
   gPad->SetLogz();
   h_kine->Draw("colz");
   kine_gsgs_0->Draw("PL same");
   //  kine_gsgs_50->Draw("PL same");
   kine_gsgs_700->Draw("PL same");

   TCanvas *c0 = new TCanvas("c0","c0");
   c0->cd();
   h_kine_0->SetStats(0);
   h_kine_0->Rebin2D(b_d, b_u);
   h_kine_0->GetXaxis()->SetRangeUser(r_d, r_u);
   //   h_kine_0->SetMinimum(1);
   h_kine_0->SetMaximum(10);
   gPad->SetLogz();
   h_kine_0->Draw("colz");
   kine_gsgs_0->Draw("PL same");
   //  kine_gsgs_50->Draw("PL same");
   kine_gsgs_100->Draw("PL same");

   TCanvas *c1 = new TCanvas("c1","c1");
   c1->cd();
   h_kine_1->SetStats(0);
   h_kine_1->Rebin2D(b_d, b_u);
   h_kine_1->GetXaxis()->SetRangeUser(r_d, r_u);
   gPad->SetLogz();
   h_kine_1->Draw("colz");
   kine_gsgs_100->Draw("PL same");
   //  kine_gsgs_150->Draw("PL same");
   kine_gsgs_200->Draw("PL same");

   TCanvas *c2 = new TCanvas("c2","c2");
   c2->cd();
   h_kine_2->SetStats(0);
   h_kine_2->Rebin2D(b_d, b_u);
   h_kine_2->GetXaxis()->SetRangeUser(r_d, r_u);
   gPad->SetLogz();
   h_kine_2->Draw("colz");
   kine_gsgs_200->Draw("PL same");
   //  kine_gsgs_250->Draw("PL same");
   kine_gsgs_300->Draw("PL same");

   TCanvas *c3 = new TCanvas("c3","c3");
   c3->cd();
   h_kine_3->SetStats(0);
   h_kine_3->Rebin2D(b_d, b_u);
   h_kine_3->GetXaxis()->SetRangeUser(r_d, r_u);
   gPad->SetLogz();
   h_kine_3->Draw("colz");
   kine_gsgs_300->Draw("PL same");
   //  kine_gsgs_350->Draw("PL same");
   kine_gsgs_400->Draw("PL same");

   TCanvas *c4 = new TCanvas("c4","c4");
   c4->cd();
   h_kine_4->SetStats(0);
   h_kine_4->Rebin2D(b_d, b_u);
   h_kine_4->GetXaxis()->SetRangeUser(r_d, r_u);
   gPad->SetLogz();
   h_kine_4->Draw("colz");
   kine_gsgs_400->Draw("PL same");
   //  kine_gsgs_450->Draw("PL same");
   kine_gsgs_500->Draw("PL same");

}

#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <TGraph.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TROOT.h>

// CERN ROOT macro: reads x a b from a text file,
// makes graphs of x vs a, x vs a+3b, x vs a-3b,
// fits each with y = sqrt(A^2 + (B / x^C)^2),
// overlays the graphs + fits, and writes parameters to a text file.
//
// Usage (in ROOT):
//   .x clas12ProtonTOF_resFit.C("input.txt", "fit_params.txt")
// or simply
//   .x clas12ProtonTOF_resFit.C
// (defaults to "input.txt" and "fit_params.txt")

void clas12ProtonTOF_resFit(const char* inputFile = "clas12ProtonTOF.txt",
             const char* outputFile = "clas12ProtonTOF_fit_params.txt") {

  // ---------- Read data ----------
  std::ifstream in(inputFile);
  if (!in) {
    std::cerr << "Error: cannot open input file '" << inputFile << "'" << std::endl;
    return;
  }

  std::vector<double> x, a, b;
  double xv, av, bv;
  while (in >> xv >> av >> bv) {
    x.push_back(xv);
    a.push_back(av);
    b.push_back(bv);
  }
  in.close();

  const int n = static_cast<int>(x.size());
  if (n < 3) {
    std::cerr << "Error: need at least 3 data points (found " << n << ")" << std::endl;
    return;
  }

  // ---------- Build y values ----------
  double nsig = 3.0;
  std::vector<double> y1(n), y2(n), y3(n);
  for (int i = 0; i < n; ++i) {
    y1[i] = a[i];
    y2[i] = a[i] + nsig * b[i];
    y3[i] = a[i] - nsig * b[i];
  }

  // Determine x range for the fit functions
  double xmin = *std::min_element(x.begin(), x.end());
  double xmax = *std::max_element(x.begin(), x.end());
  // Avoid exactly zero if C can be negative; add a tiny margin if needed
  if (xmin <= 0.0) xmin = std::max(xmin, 1e-6);

  // ---------- Create graphs ----------
  TGraph *g1 = new TGraph(n, &x[0], &y1[0]);
  TGraph *g2 = new TGraph(n, &x[0], &y2[0]);
  TGraph *g3 = new TGraph(n, &x[0], &y3[0]);

  g1->SetName("g1"); g1->SetTitle("y1 = a");
  g2->SetName("g2"); g2->SetTitle("y2 = a + 3b");
  g3->SetName("g3"); g3->SetTitle("y3 = a - 3b");

  // Marker / line styles
  g1->SetMarkerStyle(20); g1->SetMarkerColor(kBlue);   g1->SetLineColor(kBlue);
  g2->SetMarkerStyle(21); g2->SetMarkerColor(kRed);  g2->SetLineColor(kRed);
  g3->SetMarkerStyle(22); g3->SetMarkerColor(kGreen+2); g3->SetLineColor(kGreen+2);

  g1->SetMarkerSize(1.0);
  g2->SetMarkerSize(1.0);
  g3->SetMarkerSize(1.0);

  // ---------- Fit function definition ----------
  // y = sqrt( A^2 + (B / x^C)^2 )
  // parameters: [0]=A, [1]=B, [2]=C
  const char* formula2 = "+1.0*sqrt([0]*[0] + pow([1]/pow(x,[2]), 2))";
  const char* formula3 = "-1.0*sqrt([0]*[0] + pow([1]/pow(x,[2]), 2))";
    
//  TF1 *f1 = new TF1("f1", formula, xmin, xmax);
  TF1 *f2 = new TF1("f2", formula2, xmin, xmax);
  TF1 *f3 = new TF1("f3", formula3, xmin, xmax);

  // Reasonable starting values (user can adjust if fits fail)
  f2->SetParameters(1.0, 1.0, 1.0);
  f3->SetParameters(1.0, 1.0, 1.0);

  f2->SetParNames("A", "B", "C");
  f3->SetParNames("A", "B", "C");

  f2->SetLineWidth(2); f2->SetLineColor(kRed);
  f3->SetLineWidth(2); f3->SetLineColor(kGreen+2);

  // ---------- Perform fits ----------
  std::cout << "Fitting y2 = a+3b ..." << std::endl;
  g2->Fit(f2, "R");

  std::cout << "Fitting y3 = a-3b ..." << std::endl;
  g3->Fit(f3, "R");

  // ---------- Draw overlay ----------
  gStyle->SetOptFit(0);      // we will report parameters ourselves
  gStyle->SetOptStat(0);

  TCanvas *c = new TCanvas("c_fits", "Overlay of graphs and fits", 900, 700);
  c->SetGrid();

  // Draw first graph (sets axes)
  g1->SetTitle(Form("RG-E Proton ID;Momentum (GeV);#DeltaTOF (ns)"));
  g1->GetHistogram()->SetMaximum(1.2);
  g1->GetHistogram()->SetMinimum(-1.2);
  g1->GetXaxis()->CenterTitle();
  g1->GetYaxis()->CenterTitle();
  g1->Draw("AP");
  g2->Draw("P same");
  g3->Draw("P same");

  // Draw the fit functions on top
  f2->Draw("same");
  f3->Draw("same");

  // Legend
  TLegend *leg = new TLegend(0.65, 0.70, 0.88, 0.88);
  leg->SetBorderSize(1);
  leg->AddEntry(g1, "y1 = #mu", "p");
  leg->AddEntry(g2, "y2 = #mu+3#sigma", "p");
  leg->AddEntry(f2, "fit y2", "l");
  leg->AddEntry(g3, "y3 = #mu-3#sigma", "p");
  leg->AddEntry(f3, "fit y3", "l");
  leg->Draw();

  c->Update();
  c->SaveAs("fits_overlay.png");
  c->SaveAs("fits_overlay.pdf");

  // ---------- Write parameters ----------
  std::ofstream out(outputFile);
  if (!out) {
    std::cerr << "Error: cannot open output file '" << outputFile << "'" << std::endl;
    return;
  }

  out << "# Fit results for y = sqrt(A^2 + (B / x^C)^2)\n";
  out << "# Input file: " << inputFile << "\n";
  out << "# Number of points: " << n << "\n\n";

  auto writeFit = [&](const char* label, TF1* f) {
    out << label << "\n";
    out << "A = " << f->GetParameter(0) << " +/- " << f->GetParError(0) << "\n";
    out << "B = " << f->GetParameter(1) << " +/- " << f->GetParError(1) << "\n";
    out << "C = " << f->GetParameter(2) << " +/- " << f->GetParError(2) << "\n";
    out << "chi2/ndf = " << f->GetChisquare() << " / " << f->GetNDF() << "\n";
    out << "\n";
  };

  writeFit("=== Fit for y2 = a + 3*b ===", f2);
  writeFit("=== Fit for y3 = a - 3*b ===", f3);

  out.close();

  std::cout << "\nFit parameters written to '" << outputFile << "'" << std::endl;
  std::cout << "Overlay saved as fits_overlay.png and fits_overlay.pdf" << std::endl;

  // Note: objects are intentionally left on the heap so the user can
  // interact with them in the ROOT session. Delete them manually if desired.
}

// Convenience entry point when the macro is executed without arguments
void clas12ProtonTOF_resFit() {
  clas12ProtonTOF_resFit("clas12ProtonTOF.txt", "clas12ProtonTOF_fit_params.txt");
}

// CERN ROOT macro: Read a 3-column text file (x a b), create three graphs
//   y1 = a
//   y2 = a + 3.0*b
//   y3 = a - 3.0*b
// Apply a smoothed cubic spline (via TGraphSmooth::SmoothSuper + TSpline3)
// to each, draw them overlaid, and write the three splines to individual text files.
//
// Usage:
//   root -l 'clas12ProtonTOF_spline.C("data.txt")'
//   or inside ROOT: .x clas12ProtonTOF_spline.C("data.txt")
//
// Input file: three columns of numbers (x a b), one point per line.
// Comments (starting with #) and empty lines are ignored.
// X values should be strictly increasing (the macro sorts if needed).
//
// Output files: spline_y1.txt, spline_y2.txt, spline_y3.txt
//   each containing two columns (x, spline(x))

#include "TGraph.h"
#include "TGraphSmooth.h"
#include "TSpline.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <iomanip>
#include <algorithm>

void write_spline_to_file(TSpline3* spline, const char* outfilename,
                          const char* sourcefile, const char* ylabel,
                          int npoints)
{
   if (!spline) return;

   double xmin = spline->GetXmin();
   double xmax = spline->GetXmax();

   std::ofstream outfile(outfilename);
   if (!outfile) {
      std::cerr << "Error: Cannot open output file '" << outfilename << "'" << std::endl;
      return;
   }

   outfile << "# Smoothed cubic spline for " << ylabel << " created from " << sourcefile << "\n";
   outfile << "# Columns: x  spline(x)\n";
   outfile << "# Sampled with " << npoints << " points between "
           << xmin << " and " << xmax << "\n";
   outfile << std::scientific << std::setprecision(8);

   if (npoints < 2) npoints = 2;
   for (int i = 0; i < npoints; ++i) {
      double x = xmin + i * (xmax - xmin) / (npoints - 1);
      double y = spline->Eval(x);
      outfile << x << "  " << y << "\n";
   }
   outfile.close();
   std::cout << "Spline written to " << outfilename
             << " (" << npoints << " points)" << std::endl;
}

void clas12ProtonTOF_spline(const char* filename = "clas12ProtonTOF.txt",
                   int npoints = 500, // number of points to print the spline
                   double bass = 3.0, // smoothness parameter for SuperSmoother (higher = smoother)
                   bool draw = true,  // flag to draw the output
                   bool smooth = true) // flag to turn on/off the smoother
{
   std::ifstream infile(filename);
   if (!infile) {
      std::cerr << "Error: Cannot open input file '" << filename << "'" << std::endl;
      return;
   }

   std::vector<double> vx, va, vb;
   std::string line;
   while (std::getline(infile, line)) {
      // Skip empty lines and comments
      if (line.empty() || line[0] == '#') continue;

      std::istringstream iss(line);
      double x, a, b;
      if (iss >> x >> a >> b) {
         vx.push_back(x);
         va.push_back(a);
         vb.push_back(b);
      }
   }
   infile.close();

   int n = vx.size();
   if (n < 2) {
      std::cerr << "Error: Need at least 2 valid points in '" << filename << "'" << std::endl;
      return;
   }
   std::cout << "Read " << n << " points from " << filename << std::endl;

   // Sort by x if necessary (keep a,b associated)
   std::vector<size_t> idx(n);
   for (size_t i = 0; i < n; ++i) idx[i] = i;
   std::sort(idx.begin(), idx.end(),
             [&](size_t i, size_t j) { return vx[i] < vx[j]; });

    double nsig = 3.0; // number of sigma from the mean
    std::vector<double> x(n), y1(n), y2(n), y3(n);
    for (int i = 0; i < n; ++i) {
       size_t j = idx[i];
       x[i]  = vx[j];
       y1[i] = va[j];
       y2[i] = va[j] + nsig * vb[j];
       y3[i] = va[j] - nsig * vb[j];
    }

    // Create the three original graphs
    TGraph* gr1 = new TGraph(n, x.data(), y1.data());
    TGraph* gr2 = new TGraph(n, x.data(), y2.data());
    TGraph* gr3 = new TGraph(n, x.data(), y3.data());

    TString gr1_title = "y1 = #mu";
    TString gr2_title = "y2 = #mu + 3*#sigma";
    TString gr3_title = "y3 = #mu - 3*#sigma";
    gr1->SetName("gr_y1"); gr1->SetTitle(gr1_title);
    gr2->SetName("gr_y2"); gr2->SetTitle(gr2_title);
    gr3->SetName("gr_y3"); gr3->SetTitle(gr3_title);

    // Smooth each graph with Friedman's SuperSmoother, then fit a cubic spline
    TGraphSmooth* gs1 = new TGraphSmooth("smoother");
    TGraph* gr1_smooth = gs1->SmoothSuper(gr1, "", bass, 0);
    gr1_smooth->SetName("gr1_smooth_y1");
    
    TGraphSmooth* gs2 = new TGraphSmooth("smoother");
    TGraph* gr2_smooth = gs2->SmoothSuper(gr2, "", bass, 0);
    gr2_smooth->SetName("gr2_smooth_y2");

    TGraphSmooth* gs3 = new TGraphSmooth("smoother");
    TGraph* gr3_smooth = gs3->SmoothSuper(gr3, "", bass, 0);
    gr3_smooth->SetName("gr3_smooth_y3");
    
    if (!gr1_smooth || !gr2_smooth || !gr3_smooth) {
        std::cerr << "Error: Failed to smooth one or more graphs" << std::endl;
        return;
    }
    
    TString prefix;
    TGraph* gr1_copy;
    TGraph* gr2_copy;
    TGraph* gr3_copy;
    if(smooth){
        prefix = "smoothed";
        gr1_copy = (TGraph*)gr1_smooth->Clone("copy");
        gr2_copy = (TGraph*)gr2_smooth->Clone("copy");
        gr3_copy = (TGraph*)gr3_smooth->Clone("copy");
    }else{
        prefix = "unsmoothed";
        gr1_copy = (TGraph*)gr1->Clone("copy");
        gr2_copy = (TGraph*)gr2->Clone("copy");
        gr3_copy = (TGraph*)gr3->Clone("copy");
    }
    TSpline3* sp1 = new TSpline3("spline_y1", gr1_copy);
    TSpline3* sp2 = new TSpline3("spline_y2", gr2_copy);
    TSpline3* sp3 = new TSpline3("spline_y3", gr3_copy);

    if (!sp1 || !sp2 || !sp3) {
        std::cerr << "Error: Failed to create one or more TSpline3 objects" << std::endl;
        return;
    }

    std::cout << "Created three " << prefix << " cubic splines (SuperSmoother bass=" << bass << ")" << std::endl;
    std::cout << "  X range: [" << sp1->GetXmin() << ", " << sp1->GetXmax() << "]" << std::endl;

    // Write the three splines to individual files
    
    write_spline_to_file(sp1, prefix + "_y1.txt", filename, "y1 = a", npoints);
    write_spline_to_file(sp2, prefix + "_y2.txt", filename, "y2 = a + 3*b", npoints);
    write_spline_to_file(sp3, prefix + "_y3.txt", filename, "y3 = a - 3*b", npoints);

    if (draw) {
        gStyle->SetOptStat(0);

        TCanvas* c = new TCanvas("c_splines", "Smoothed cubic splines overlay", 900, 650);
        c->SetGrid();

        // Style the original points
        gr1->SetMarkerStyle(20); gr1->SetMarkerSize(1.0); gr1->SetMarkerColor(kBlue);
        gr2->SetMarkerStyle(21); gr2->SetMarkerSize(1.0); gr2->SetMarkerColor(kRed);
        gr3->SetMarkerStyle(22); gr3->SetMarkerSize(1.0); gr3->SetMarkerColor(kGreen+2);

        // Style the smoothed splines
        sp1->SetLineColor(kBlue);     sp1->SetLineWidth(2);
        sp2->SetLineColor(kRed);      sp2->SetLineWidth(2);
        sp3->SetLineColor(kGreen+2);  sp3->SetLineWidth(2);

        // Draw
        gr1->SetTitle(Form("RG-E Proton ID;Momentum (GeV);#DeltaTOF (ns)"));
        gr1->Draw("AP");
        gr1->GetHistogram()->SetMaximum(1.2);
        gr1->GetHistogram()->SetMinimum(-1.2);
        gr1->GetXaxis()->CenterTitle();
        gr1->GetYaxis()->CenterTitle();
        gr2->Draw("P same");
        gr3->Draw("P same");
        
        sp1->Draw("same");
        sp2->Draw("same");
        sp3->Draw("same");
        
        // Legend
        TLegend* leg = new TLegend(0.50, 0.65, 0.80, 0.88);
        leg->SetBorderSize(1);
        leg->AddEntry(gr1, "y1 = #mu", "p");
        leg->AddEntry(sp1, "y1 spline", "l");
        leg->AddEntry(gr2, "y2 = #mu+3#sigma", "p");
        leg->AddEntry(sp2, "y2 spline", "l");
        leg->AddEntry(gr3, "y3 = #mu-3#sigma", "p");
        leg->AddEntry(sp3, "y3 spline", "l");
        leg->Draw();

        c->Update();
        TString pngFile = prefix + "_splines_overlay.png";
        c->SaveAs(pngFile);
        std::cout << "Plot saved as " << pngFile << std::endl;
    }

    // Objects remain in memory for interactive use
    // Adjust bass (0–10) for more/less smoothing if desired
}


// Convenience wrappers
void clas12ProtonTOF_spline() {
   clas12ProtonTOF_spline("clas12ProtonTOF.txt");
}

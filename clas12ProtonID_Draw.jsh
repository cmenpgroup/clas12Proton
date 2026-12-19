//---- imports for GROOT library
import org.jlab.groot.data.*;
import org.jlab.groot.graphics.*;
import org.jlab.groot.ui.*;
import org.jlab.groot.base.GStyle;

GStyle.getAxisAttributesX().setTitleFontSize(32);
GStyle.getAxisAttributesY().setTitleFontSize(32);
GStyle.getAxisAttributesX().setLabelFontSize(24);
GStyle.getAxisAttributesY().setLabelFontSize(24);
GStyle.getAxisAttributesZ().setLabelFontSize(18);

// create a TDirectory object and read in the histogram file
TDirectory dir2 = new TDirectory();
dir2.readFile("clas12ProtonID.hipo");

// declare a histogram object and set it equal to the histogram in the file
H2F h2_dTOF_VS_P = (H2F)dir2.getObject("ProtonID/", "h2_dTOF_VS_P");
H2F h2_dTOF_VS_P_resCut = (H2F)dir2.getObject("ProtonID/", "h2_dTOF_VS_P_resCut");
H2F h2_dTOF_VS_P_splineCut = (H2F)dir2.getObject("ProtonID/", "h2_dTOF_VS_P_splineCut");
H1F h1_P = (H1F)dir2.getObject("ProtonID/", "h1_P");
H1F h1_P_resCut = (H1F)dir2.getObject("ProtonID/", "h1_P_resCut");
H1F h1_P_splineCut = (H1F)dir2.getObject("ProtonID/", "h1_P_splineCut");
H1F h1_P_resRat = (H1F)dir2.getObject("ProtonID/", "h1_P_resRat");
H1F h1_P_splineRat = (H1F)dir2.getObject("ProtonID/", "h1_P_splineRat");

TCanvas c1 = new TCanvas("c1",600,600);
c1.getPad().setTitleFontSize(32);
c1.getPad().getAxisZ().setLog(true);
c1.draw(h2_dTOF_VS_P);

TCanvas c2a = new TCanvas("c2a",600,600);
c2a.getPad().setTitleFontSize(32);
c2a.getPad().getAxisZ().setLog(true);
c2a.draw(h2_dTOF_VS_P_resCut);

TCanvas c2b = new TCanvas("c2b",600,600);
c2b.getPad().setTitleFontSize(32);
c2b.getPad().getAxisZ().setLog(true);
c2b.draw(h2_dTOF_VS_P_splineCut);

TCanvas c3 = new TCanvas("c3",600,600);
c3.getPad().setTitleFontSize(32);
c3.draw(h1_P);
h1_P_resCut.setLineColor(2);
c3.draw(h1_P_resCut,"same");
h1_P_splineCut.setLineColor(4);
c3.draw(h1_P_splineCut,"same");

TCanvas c4 = new TCanvas("c4",600,600);
c4.getPad().setTitleFontSize(32);
c4.draw(h1_P_resRat);
h1_P_splineRat.setLineColor(4);
c4.draw(h1_P_splineRat,"same");

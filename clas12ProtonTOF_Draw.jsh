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
dir2.readFile("clas12ProtonTOF.hipo");

// declare a histogram object and set it equal to the histogram in the file
// Note: the name of the histogram in hte file is hRandGauss.  The histogram object is called hReadGauss 
H2F h2 = (H2F)dir2.getObject("ProtonID/", "h2_dTOF_VS_P_full");
  
// Declare the canvas object with name and dimensions
TCanvas can = new TCanvas("can",600,600);

// set the sizes of the fonts of the labels
can.getPad().setTitleFontSize(32);

// set the characteristics of the histogram
h2.setTitle("RG-E Proton ID");

// Draw the histogram
can.getPad().getAxisZ().setLog(true);
can.cd(0).draw(h2);

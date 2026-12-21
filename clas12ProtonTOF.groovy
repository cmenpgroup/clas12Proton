//---- imports for HIPO4 library
import org.jlab.jnp.hipo4.data.*;
import org.jlab.jnp.hipo4.io.*;
//---- imports for GROOT library
import org.jlab.groot.base.GStyle;
import org.jlab.groot.data.*;
import org.jlab.groot.ui.*;
import org.jlab.groot.math.*;
import org.jlab.groot.fitter.*;
//---- imports for PHYSICS library
import org.jlab.clas.physics.*;
import org.jlab.clas.pdg.PhysicsConstants;
//---- imports for UTILS library
import org.jlab.jnp.utils.options.OptionParser;

def GetIndexFTOF = {
    scintBank, partIndex ->
    def ind = -1;
    def detFTOF = 12;
    def maxlayer = 0;
    for(int j = 0; j < scintBank.getRows(); j++){
        short pindex = scintBank.getShort("pindex", j);
        int det = scintBank.getInt("detector", j);
        int layer = scintBank.getInt("layer", j);
        if(pindex==partIndex && det==detFTOF && layer>maxlayer){
            ind = j;
            maxlayer = layer;
        }
    }
    return ind;
}

GStyle.getAxisAttributesX().setTitleFontSize(32);
GStyle.getAxisAttributesY().setTitleFontSize(32);
GStyle.getAxisAttributesX().setLabelFontSize(24);
GStyle.getAxisAttributesY().setLabelFontSize(24);
GStyle.getAxisAttributesZ().setLabelFontSize(18);

long st = System.currentTimeMillis(); // start time
double CUT_PROTON_P = 0.0; // cut on proton low momentum
double BEAM_ENERGY = 10.5473; // units in GeV fro RG-E run

OptionParser p = new OptionParser("clas12ProtonTOF.groovy");
p.addOption("-o", "clas12ProtonTOF.hipo", "output file name");
p.addOption("-t", "clas12ProtonTOF.txt", "output text file for mean and signma vs momentum");
p.addOption("-M", "0", "Max. Events (0 = all events)");
p.addOption("-D", "10000", "Increment for Event Counter");
p.addOption("-L", "-3.0","Lower Limit");
p.addOption("-U", "3.0", "Upper Limit");

p.parse(args);
int maxEvents = p.getOption("-M").intValue();
if(maxEvents==0){
    System.out.println("Analyze max. events: all");
}else{
    System.out.println("Analyze max. events: " + maxEvents);
}
int dEvents = p.getOption("-D").intValue();
System.out.println("Increment the event counter by " + dEvents);
String outputFile = p.getOption("-o").stringValue();
System.out.println("Output file: " + outputFile);
String outputTextFile = p.getOption("-t").stringValue();
System.out.println("Output text file: " + outputTextFile);

if(new File(outputFile).exists()){
    new File(outputFile).delete();
    println "Found hipo output file and deleted it!!!";
}

double nSigmaLower = p.getOption("-L").doubleValue();
if(nSigmaLower>0){
    println "Lower sigma cut should be negative.  The user input is " + nSigmaLower;
    System.exit(0);
}
double nSigmaUpper = p.getOption("-U").doubleValue();
if(nSigmaUpper<0){
    println "Upper sigma cut should be positive.  The user input is " + nSigmaUpper;
    System.exit(0);
}
println "Number of sigma in cut: " + nSigmaLower + " / " + nSigmaUpper;

HipoChain reader = new HipoChain();
if(p.getInputList().size()){
  reader.addFiles(p.getInputList());
}else{
    System.out.println("*** No input files on command line. ***");
    p.printUsage();
    System.exit(0);
}
reader.open();

LorentzVector partLV = new LorentzVector(0,0,0,0);

PhysicsConstants PhyConsts= new PhysicsConstants();
double LIGHTSPEED = PhyConsts.speedOfLight(); // speed of light in cm/ns
println "Speed of light = " + LIGHTSPEED + " cm/ns";

double P_full_lo = 0.45;
double P_full_hi = 6.0;
double P_bin_width = 0.05;
int P_full_bins = (P_full_hi - P_full_lo)/P_bin_width;
H2F h2_dTOF_VS_P_full = new H2F("h2_dTOF_VS_P_full",P_full_bins,P_full_lo,P_full_hi,100,-2.0,2.0);
h2_dTOF_VS_P_full.setTitle("Experiment: eg2");
h2_dTOF_VS_P_full.setTitleX("Momentum (GeV/c)");
h2_dTOF_VS_P_full.setTitleY("#DeltaTOF (ns)");

int[] Pbins = [43,7,8,12,20,20];
double[] fitRange = [1.0,0.5,0.4,0.25,0.2,0.15];
H2F[] h2_dTOF_VS_P = new H2F[Pbins.size()];

def momLo = [];
def momHi = [];
double P_lo = P_full_lo;
double P_hi = P_full_lo;
String hname;

Pbins.eachWithIndex {nbins, ibins->
    P_lo = P_hi;
    P_hi = nbins*P_bin_width + P_lo;
    hname = "h2_dTOF_VS_P_" + ibins;
    h2_dTOF_VS_P[ibins] = new H2F(hname,nbins,P_lo,P_hi,100,-2.0,2.0);
    h2_dTOF_VS_P[ibins].setTitle("Experiment: eg2");
    h2_dTOF_VS_P[ibins].setTitleX("Momentum (GeV/c)");
    h2_dTOF_VS_P[ibins].setTitleY("#DeltaTOF (ns)");
    momLo.add(P_lo);
    momHi.add(P_hi);
}

// Create 1-D histograms
H1F hW = new H1F("hW","W (GeV)","Counts",100,0.0,5.0);
H1F hQ2 = new H1F("hQ2","Q^2 (GeV^2)","Counts",100,0.0,5.0);
H1F hNu = new H1F("hNu","#nu (GeV)","Counts",100,0.0,11.0);
H1F hY = new H1F("hY","y ","Counts",100,0.0,1.0);

H1F hW_DIS = new H1F("hW_DIS","W (GeV)","Counts",100,0.0,5.0);
H1F hQ2_DIS = new H1F("hQ2_DIS","Q^2 (GeV^2)","Counts",100,0.0,5.0);
H1F hY_DIS = new H1F("hY_DIS","y ","Counts",100,0.0,1.0);

Event      event  = new Event();
Bank       part   = new Bank(reader.getSchemaFactory().getSchema("REC::Particle"));
Bank       scint   = new Bank(reader.getSchemaFactory().getSchema("REC::Scintillator"));

int counterFile = 0;
def PosChargedList = [];

double W_DIS = 2.0;
double Q2_DIS = 1.0;
double Y_DIS = 0.85;
double W, yB, nu, Q2;
// Loop over the events and calculate Q2 and W from the LorentzVectors
LorentzVector  vBeam   = new LorentzVector(0.0,0.0,BEAM_ENERGY,BEAM_ENERGY);
LorentzVector  vTarget = new LorentzVector(0.0,0.0,0.0,0.938);
LorentzVector electron = new LorentzVector();
LorentzVector       vW = new LorentzVector();
LorentzVector      vQ2 = new LorentzVector();

while(reader.hasNext()){   // Loop over all events
  if(counterFile % dEvents == 0) println counterFile;
  if(maxEvents!=0 && counterFile >= maxEvents) break;

  reader.nextEvent(event);
  event.read(part);
  event.read(scint);

  PosChargedList.clear();
  boolean firstElectron = false;
  boolean DIS_CUT = false;
  def tofStart = 0.0;
      
  int rows = part.getRows();
  for(int i = 0; i < rows; i++){
    int pid = part.getInt("pid",i);
    int charge = part.getInt("charge",i);
    int status = part.getInt("status", i);

    if(pid==11 && status<0 && !firstElectron){
      firstElectron = true;
      tofStart = part.getFloat("vt", i);
      electron.setPxPyPzM(part.getFloat("px",i),part.getFloat("py",i),part.getFloat("pz",i),0.0005);
      
      vW.copy(vBeam);
      vW.add(vTarget);
      vW.sub(electron);
             
      vQ2.copy(vBeam);
      vQ2.sub(electron);
             
      W = vW.mass();
      hW.fill(W);
      if(W>=W_DIS) hW_DIS.fill(W);
      Q2 = -vQ2.mass2();
      hQ2.fill(Q2);
      if(Q2>=Q2_DIS) hQ2_DIS.fill(Q2);
      nu = vQ2.e();
      hNu.fill(nu);
      yB = nu/BEAM_ENERGY;
      hY.fill(yB);
      if(yB<=Y_DIS) hY_DIS.fill(yB);
      
      if(W>=W_DIS && Q2>=Q2_DIS && yB<=Y_DIS) DIS_CUT = true;
    }
    if(charge>0 && status>=0) PosChargedList.add(i);
  }
  
  if(PosChargedList.size()>0 && firstElectron && scint.getRows()>0 && DIS_CUT){
    PosChargedList.each { val ->
        def scintIndex = GetIndexFTOF(scint,val);
        def px = part.getFloat("px",val);
        def py = part.getFloat("py",val);
        def pz = part.getFloat("pz",val);
        partLV.setPxPyPzM(px, py, pz, PhyConsts.massProton());
        if(scintIndex>0 && partLV.p()>CUT_PROTON_P){
            Time = scint.getFloat("time",scintIndex);
            Path = scint.getFloat("path",scintIndex);
            def Psq = partLV.p()*partLV.p();
            def Msq = partLV.mass()*partLV.mass();
            def betaPDG = partLV.p()/Math.sqrt(Psq+Msq);
            tofProton = Time - Path/LIGHTSPEED/betaPDG;
            h2_dTOF_VS_P_full.fill(partLV.p(),tofProton-tofStart);
            Pbins.eachWithIndex {nbins, ibins->
                if(partLV.p()>=momLo[ibins] && partLV.p()<momHi[ibins]) h2_dTOF_VS_P[ibins].fill(partLV.p(),tofProton-tofStart);
            }
        }
    }
  }
  counterFile++;
}
System.out.println("processed (total) = " + counterFile);

def dirname = "/ProtonID";
TDirectory dir = new TDirectory();
dir.mkdir(dirname);
dir.cd(dirname);

TCanvas c1 = new TCanvas("c1",600,600);
c1.getPad().setTitleFontSize(32);
c1.getPad().getAxisZ().setLog(true);
c1.draw(h2_dTOF_VS_P_full);
dir.addDataSet(h2_dTOF_VS_P_full);

DataVector xMean = new DataVector();
DataVector xErr = new DataVector();
DataVector yErr = new DataVector();
DataVector yMean = new DataVector();
DataVector ySigma = new DataVector();
String cname;
TCanvas[] canbins = new TCanvas[Pbins.size()];
ParallelSliceFitter[] fitter = new ParallelSliceFitter[Pbins.size()];
Pbins.eachWithIndex {nbins, ibins->
    cname = "canbins" + ibins;
    canbins[ibins] = new TCanvas(cname,600,600);
    fitter[ibins] = new ParallelSliceFitter(h2_dTOF_VS_P[ibins]);
    fitter[ibins].setRange(-1.0*fitRange[ibins],fitRange[ibins]);
    fitter[ibins].setBackgroundOrder(ParallelSliceFitter.P1_BG);
    fitter[ibins].fitSlicesX();
    //fitter[ibins].setLineColor(32);
    //fitter[ibins].setLineWidth(5);
    canbins[ibins].draw(fitter[ibins].getMeanSlices());
    fitter[ibins].getInspectFitsPane();
    fitter[ibins].inspectFits();

    fitter[ibins].getMeanSlices().getVectorX().getArray().each { val ->
        xMean.add(val);
        xErr.add(0.0);
    }
    fitter[ibins].getMeanSlices().getVectorY().getArray().eachWithIndex { val, ind ->
        yMean.add(val);
        yErr.add(fitter[ibins].getMeanSlices().getDataEY(ind));
    }
    fitter[ibins].getSigmaSlices().getVectorY().getArray().each { val ->
        ySigma.add(Math.abs(val));
    }
    dir.addDataSet(h2_dTOF_VS_P[ibins]);
}

DataVector yLower = new DataVector();
DataVector yLowerSigma = new DataVector();
yLower.copy(yMean);
yLowerSigma.copy(ySigma);
yLowerSigma.mult(nSigmaLower);
yLower.addDataVector(yLowerSigma);

DataVector yUpper = new DataVector();
DataVector yUpperSigma = new DataVector();
yUpper.copy(yMean);
yUpperSigma.copy(ySigma);
yUpperSigma.mult(nSigmaUpper);
yUpper.addDataVector(yUpperSigma);

//GraphErrors grSliceResults = new GraphErrors("grSliceResults",xValues,yValues,xErrors,yErrors);
GraphErrors grLower = new GraphErrors("grSliceResults",xMean,yLower,xErr,yErr);
grLower.setMarkerSize(3);
GraphErrors grUpper = new GraphErrors("grSliceResults",xMean,yUpper,xErr,yErr);
grUpper.setMarkerSize(3);
TCanvas c7 = new TCanvas("c7",600,600);
c7.getPad().getAxisZ().setLog(true);
c7.draw(h2_dTOF_VS_P_full);
c7.draw(grLower,"same");
c7.draw(grUpper,"same");

dirname = "/Electron";
dir.mkdir(dirname);
dir.cd(dirname);
TCanvas ec = new TCanvas("ec",800,800);
ec.divide(2,2);
ec.cd(0).draw(hW);   dir.addDataSet(hW);
hW_DIS.setFillColor(33);
ec.cd(0).draw(hW_DIS,"same");   dir.addDataSet(hW_DIS);
ec.cd(1).draw(hQ2);  dir.addDataSet(hQ2);
hQ2_DIS.setFillColor(33);
ec.cd(1).draw(hQ2_DIS,"same");   dir.addDataSet(hQ2_DIS);
ec.cd(2).draw(hNu);  dir.addDataSet(hNu);
ec.cd(3).draw(hY);   dir.addDataSet(hY);
hY_DIS.setFillColor(33);
ec.cd(3).draw(hY_DIS,"same");   dir.addDataSet(hY_DIS);

dir.writeFile(outputFile);

File txtFile = new File(outputTextFile);
if(txtFile.exists()){
    txtFile.delete();
    System.out.println("Deleting file: " + outputTextFile);
}

//new File(outputTextFile).withWriter { writer ->
txtFile.withWriter { writer ->
    for(int k=0; k<xMean.getSize(); k++){
        writer.writeLine(xMean.getValue(k) + " " + yMean.getValue(k) + " " + ySigma.getValue(k));
    }
}

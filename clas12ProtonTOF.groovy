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

double CUT_PROTON_P = 0.0; // cut on proton low momentum

OptionParser p = new OptionParser("clas12ProtonTOF.groovy");
p.addOption("-o", "clas12ProtonTOF.hipo", "output file name");
p.addOption("-t", "clas12ProtonTOF.txt", "output text file for mean and signma vs momentum");
p.addOption("-M", "0", "Max. Events (0 = all events)");
p.addOption("-D", "10000", "Increment for Event Counter");
p.addOption("-L", "-2.0","Lower Limit");
p.addOption("-U", "2.0", "Upper Limit");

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

Event      event  = new Event();
Bank       part   = new Bank(reader.getSchemaFactory().getSchema("REC::Particle"));
Bank       scint   = new Bank(reader.getSchemaFactory().getSchema("REC::Scintillator"));

int counterFile = 0;
def PosChargedList = [];

while(reader.hasNext()){   // Loop over all events
  if(counterFile % dEvents == 0) println counterFile;
  if(maxEvents!=0 && counterFile >= maxEvents) break;

  reader.nextEvent(event);
  event.read(part);
  event.read(scint);

  PosChargedList.clear();
  boolean firstElectron = false;

  def tofStart = 0.0;
      
  int rows = part.getRows();
  for(int i = 0; i < rows; i++){
    int pid = part.getInt("pid",i);
    int charge = part.getInt("charge",i);
    int status = part.getInt("status", i);

    if(pid==11 && status<0){
      firstElectron = true;
      tofStart = part.getFloat("vt", i);
    }
    if(charge>0 && status>=0) PosChargedList.add(i);
  }
  
  if(PosChargedList.size()>0 && firstElectron && scint.getRows()>0){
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

/*
TCanvas c7 = new TCanvas("c7",600,600);
c7.draw(grLower);
String fcn9 = "[a]+[b]*x+[c]*x*x+[d]*x*x*x+[e]*x*x*x*x+[f]*x*x*x*x*x+[g]*x*x*x*x*x*x+[h]*x*x*x*x*x*x*x+[i]*x*x*x*x*x*x*x*x+[j]*x*x*x*x*x*x*x*x*x";
F1D f1 = new F1D("f1",fcn9, 0.2, 0.8);
for(int ii = 0; ii < 9; ii++){
  f1.setParameter(ii,1.0);
}
DataFitter.fit(f1, grLower, "Q"); //No options uses error for sigma
f1.setLineColor(32);
f1.setLineWidth(5);
f1.setLineStyle(1);
//f1.setOptStat(1111);
println "Parameters: f1"
for(int j=0; j<f1.getNPars(); j++) System.out.println(" par = " + f1.parameter(j).value() + " error = " + f1.parameter(j).error());;
c7.draw(f1,"same");

String fcn3 = "[p0]+[p1]*x+[p2]*x*x+[p3]*x*x*x";
F1D f2 = new F1D("f2",fcn3, 0.8, 3.0);
for(int ii = 0; ii < 3; ii++){
  f2.setParameter(ii,1.0);
}
DataFitter.fit(f2, grLower, "Q"); //No options uses error for sigma
f2.setLineColor(34);
f2.setLineWidth(5);
f2.setLineStyle(1);
//f2.setOptStat(1111);
println "Parameters: f2"
for(int j=0; j<f2.getNPars(); j++) System.out.println(" par = " + f2.parameter(j).value() + " error = " + f2.parameter(j).error());;
c7.draw(f2,"same");

TCanvas c8 = new TCanvas("c8",600,600);
c8.draw(grUpper);
F1D f3 = new F1D("f3",fcn9, 0.2, 0.8);
for(int ii = 0; ii < 9; ii++){
  f3.setParameter(ii,1.0);
}
DataFitter.fit(f3, grUpper, "Q"); //No options uses error for sigma
f3.setLineColor(32);
f3.setLineWidth(5);
f3.setLineStyle(1);
//f3.setOptStat(1111);
println "Parameters: f3"
for(int j=0; j<f3.getNPars(); j++) System.out.println(" par = " + f3.parameter(j).value() + " error = " + f3.parameter(j).error());;
c8.draw(f3,"same");

F1D f4 = new F1D("f4",fcn3, 0.8, 3.0);
for(int ii = 0; ii < 3; ii++){
  f4.setParameter(ii,1.0);
}
DataFitter.fit(f4, grUpper, "Q"); //No options uses error for sigma
f4.setLineColor(34);
f4.setLineWidth(5);
f4.setLineStyle(1);
//f4.setOptStat(1111);
println "Parameters: f4"
for(int j=0; j<f4.getNPars(); j++) System.out.println(" par = " + f4.parameter(j).value() + " error = " + f4.parameter(j).error());;
c8.draw(f4,"same");

println "Number of sigma in cut: " + nSigmaLower + " / " + nSigmaUpper;
*/

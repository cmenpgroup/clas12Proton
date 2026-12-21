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

def ResolutionCut = {
    mom, dTOF ->
    boolean ret = false;

    def cuts = []; // list to hold the limit values calculated from momentum.  upper:[0], lower:[1]
    // cut parameters fro dTOF vs. P -> [a,b,alpha]
    // first 3 parametrs are for the upper limit.  second 3 paramters are for the lower limit.
    //    def par = [[0.124354,0.591941,0.846479],[0.273513,0.615813,1.18625]]; // run 020026
    def par = [[0.0965536,0.601747,0.788646],[0.257183,0.627018,1.04061]]; // run 020150

    par.eachWithIndex { val, i ->
        cuts[i] = Math.pow(-1.0,i)*Math.sqrt(val[0]*val[0] + Math.pow(val[1]/Math.pow(mom,val[2]),2));
    }
    
    if (dTOF>=cuts[1] && dTOF<cuts[0]) ret = true;
    
    return ret;
}

int findClosestIndex(double target, List<List<Double>> values) {
    if (!values) return -1

    int bestIndex = 0
    double bestDiff = Math.abs(values[0][0] - target)

    values.eachWithIndex { val, i ->
        if (i == 0) return
        double diff = Math.abs(val[0] - target)
        if (diff < bestDiff) {
            bestDiff = diff
            bestIndex = i
        }
    }
    return bestIndex
}

def findClosestInfo(double target, List<List<Double>> values) {
    int index = findClosestIndex(target, values)
    return index >= 0 ? [index: index, x: values[index][0], y: values[index][1]] : null
}

def findClosestX(double target, List<List<Double>> values) {
    int index = findClosestIndex(target, values)
    return index >= 0 ? values[index][0] : null
}

def findClosestY(double target, List<List<Double>> values) {
    int index = findClosestIndex(target, values)
    return index >= 0 ? values[index][1] : null
}

GStyle.getAxisAttributesX().setTitleFontSize(32);
GStyle.getAxisAttributesY().setTitleFontSize(32);
GStyle.getAxisAttributesX().setLabelFontSize(24);
GStyle.getAxisAttributesY().setLabelFontSize(24);
GStyle.getAxisAttributesZ().setLabelFontSize(18);

double CUT_P_LO = 0.5; // cut on proton low momentum
double CUT_P_HI = 5.0; // cut on proton high momentum

OptionParser p = new OptionParser("clas12ProtonID.groovy");
p.addOption("-o", "clas12ProtonID.hipo", "output file name");
p.addOption("-M", "0", "Max. Events (0 = all events)");
p.addOption("-D", "10000", "Increment for Event Counter");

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

if(new File(outputFile).exists()){
    new File(outputFile).delete();
    println "Found hipo output file and deleted it!!!";
}

def splineUpper = []
new File('smoothed_y2.txt').eachLine { line, num ->
    line = line.trim()
    if (!line || line.startsWith('#')) return
    try {
        def parts = line.trim().split(/\s+/)
        if (parts.size() >= 2) {
            splineUpper << [parts[0].toDouble(), parts[1].toDouble()]
        }
    } catch (NumberFormatException e) {
        println "Skipping bad line $num: $line"
    }
}

def splineLower = []
new File('smoothed_y3.txt').eachLine { line, num ->
    line = line.trim()
    if (!line || line.startsWith('#')) return
    try {
        def parts = line.trim().split(/\s+/)
        if (parts.size() >= 2) {
            splineLower << [parts[0].toDouble(), parts[1].toDouble()]
        }
    } catch (NumberFormatException e) {
        println "Skipping bad line $num: $line"
    }
}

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

double P_lo = CUT_P_LO;
double P_hi = CUT_P_HI;
double P_bin_width = 0.05;
int P_full_bins = (P_hi - P_lo)/P_bin_width;
H2F h2_dTOF_VS_P = new H2F("h2_dTOF_VS_P",P_full_bins,P_lo,P_hi,100,-2.0,2.0);
h2_dTOF_VS_P.setTitle("RG-E, Spring 2024");
h2_dTOF_VS_P.setTitleX("Momentum (GeV/c)");
h2_dTOF_VS_P.setTitleY("#DeltaTOF (ns)");

H2F h2_dTOF_VS_P_resCut = new H2F("h2_dTOF_VS_P_resCut",P_full_bins,P_lo,P_hi,100,-2.0,2.0);
h2_dTOF_VS_P_resCut.setTitle("RG-E, Resolution Cut");
h2_dTOF_VS_P_resCut.setTitleX("Momentum (GeV/c)");
h2_dTOF_VS_P_resCut.setTitleY("#DeltaTOF (ns)");

H2F h2_dTOF_VS_P_splineCut = new H2F("h2_dTOF_VS_P_splineCut",P_full_bins,P_lo,P_hi,100,-2.0,2.0);
h2_dTOF_VS_P_splineCut.setTitle("RG-E, Spline Cut");
h2_dTOF_VS_P_splineCut.setTitleX("Momentum (GeV/c)");
h2_dTOF_VS_P_splineCut.setTitleY("#DeltaTOF (ns)");

H1F h1_P = new H1F("h1_P","Momentum (GeV/c)","#DeltaTOF (ns)",P_full_bins,P_lo,P_hi);
h1_P.setTitle("RG-E, Spring 2024");

H1F h1_P_resCut = new H1F("h1_P_resCut","Momentum (GeV/c)","#DeltaTOF (ns)",P_full_bins,P_lo,P_hi);
h1_P_resCut.setTitle("RG-E, Resolution Cut");

H1F h1_P_splineCut = new H1F("h1_P_splineCut","Momentum (GeV/c)","#DeltaTOF (ns)",P_full_bins,P_lo,P_hi);
h1_P_splineCut.setTitle("RG-E, Spline Cut");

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
    if(pid==2212 && status>=0) PosChargedList.add(i);
  }
  
  if(PosChargedList.size()>0 && firstElectron && scint.getRows()>0){
    PosChargedList.each { val ->
        def scintIndex = GetIndexFTOF(scint,val);
        def px = part.getFloat("px",val);
        def py = part.getFloat("py",val);
        def pz = part.getFloat("pz",val);
        partLV.setPxPyPzM(px, py, pz, PhyConsts.massProton());
        if(scintIndex>0 && partLV.p()>CUT_P_LO && partLV.p()<CUT_P_HI){
            Time = scint.getFloat("time",scintIndex);
            Path = scint.getFloat("path",scintIndex);
            def Psq = partLV.p()*partLV.p();
            def Msq = partLV.mass()*partLV.mass();
            def betaPDG = partLV.p()/Math.sqrt(Psq+Msq);
            def tofProton = Time - Path/LIGHTSPEED/betaPDG;
            def dTOF = tofProton-tofStart;
            h2_dTOF_VS_P.fill(partLV.p(),dTOF);
            h1_P.fill(partLV.p());
            if(ResolutionCut(partLV.p(),dTOF)){
                h2_dTOF_VS_P_resCut.fill(partLV.p(),dTOF);
                h1_P_resCut.fill(partLV.p());
            }
            if(dTOF>=findClosestY(partLV.p(),splineLower) && dTOF<findClosestY(partLV.p(),splineUpper)){
                h2_dTOF_VS_P_splineCut.fill(partLV.p(),dTOF);
                h1_P_splineCut.fill(partLV.p());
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
c1.draw(h2_dTOF_VS_P);
dir.addDataSet(h2_dTOF_VS_P);

TCanvas c2a = new TCanvas("c2a",600,600);
c2a.getPad().setTitleFontSize(32);
c2a.getPad().getAxisZ().setLog(true);
c2a.draw(h2_dTOF_VS_P_resCut);
dir.addDataSet(h2_dTOF_VS_P_resCut);

TCanvas c2b = new TCanvas("c2b",600,600);
c2b.getPad().setTitleFontSize(32);
c2b.getPad().getAxisZ().setLog(true);
c2b.draw(h2_dTOF_VS_P_splineCut);
dir.addDataSet(h2_dTOF_VS_P_splineCut);

TCanvas c3 = new TCanvas("c3",600,600);
c3.getPad().setTitleFontSize(32);
c3.draw(h1_P);
h1_P_resCut.setLineColor(2);
c3.draw(h1_P_resCut,"same");
h1_P_splineCut.setLineColor(4);
c3.draw(h1_P_splineCut,"same");
dir.addDataSet(h1_P);
dir.addDataSet(h1_P_resCut);
dir.addDataSet(h1_P_splineCut);

TCanvas c4 = new TCanvas("c4",600,600);
c4.getPad().setTitleFontSize(32);
H1F h1_P_resRat = h1_P_resCut.histClone("h1_P_resRat");
h1_P_resRat.divide(h1_P);
h1_P_resRat.setTitle(" ");
h1_P_resRat.setTitleY("N_C_u_t/N_p");
h1_P_resRat.setLineColor(2);
c4.draw(h1_P_resRat);
H1F h1_P_splineRat = h1_P_splineCut.histClone("h1_P_splineRat");
h1_P_splineRat.divide(h1_P);
h1_P_splineRat.setTitleY("N_C_u_t/N_p");
h1_P_splineRat.setLineColor(4);
c4.draw(h1_P_splineRat,"same");
dir.addDataSet(h1_P_resRat);
dir.addDataSet(h1_P_splineRat);

dir.writeFile(outputFile);


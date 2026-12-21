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

OptionParser p = new OptionParser("clas12ProtonFilter.groovy");
p.addOption("-o", "clas12ProtonFilter", "output file prefix");
p.addOption("-M", "0", "Max. Events (0 = all events)");
p.addOption("-D", "10000", "Increment for Event Counter");
p.addOption("-F", "0", "Filter method (0 = just stats, 1 = function, 2 = spline, 3 = both)");

p.parse(args);

boolean cut_fcn = false;
boolean cut_spline = false;
int fcode = p.getOption("-F").intValue();
switch(fcode) {
    case 0: cut_fcn = false; cut_spline = false; break;
    case 1: cut_fcn = true; break;
    case 2: cut_spline = true; break;
    case 3: cut_fcn = true; cut_spline = true; break;
    default: System.out.println("Incorrect selection for cut method: " + fcode); System.exit(0); break;
}

int maxEvents = p.getOption("-M").intValue();
if(maxEvents==0){
    System.out.println("Analyze max. events: all");
}else{
    System.out.println("Analyze max. events: " + maxEvents);
}
int dEvents = p.getOption("-D").intValue();
System.out.println("Increment the event counter by " + dEvents);
String outputPrefix = p.getOption("-o").stringValue();
String outputFile_fcn = outputPrefix + "_fcn.hipo";
System.out.println("Output file: " + outputFile_fcn);
String outputFile_spline = outputPrefix + "_spline.hipo";
System.out.println("Output file: " + outputFile_spline);

if(new File(outputFile_fcn).exists()){
    new File(outputFile_fcn).delete();
    println "Found hipo output file with function cut and deleted it!!!";
}
if(new File(outputFile_spline).exists()){
    new File(outputFile_spline).delete();
    println "Found hipo output file with spline cut and deleted it!!!";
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

SchemaFactory factory = reader.getSchemaFactory();
factory.show();
 
Event      event  = new Event();
Bank       part   = new Bank(reader.getSchemaFactory().getSchema("REC::Particle"));
Bank       scint   = new Bank(reader.getSchemaFactory().getSchema("REC::Scintillator"));

HipoWriter writer_fcn = new HipoWriter(factory);
writer_fcn.open(outputFile_fcn);

HipoWriter writer_spline = new HipoWriter(factory);
writer_spline.open(outputFile_spline);


int counterFile = 0;
int counterProton = 0;
int counterResCut = 0;
int counterSplineCut = 0;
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
    if(pid==2212 && status>=0){
        PosChargedList.add(i);
    }
  }
  
  if(PosChargedList.size()>0 && firstElectron && scint.getRows()>0){
    PosChargedList.each { val ->
        def scintIndex = GetIndexFTOF(scint,val);
        def px = part.getFloat("px",val);
        def py = part.getFloat("py",val);
        def pz = part.getFloat("pz",val);
        partLV.setPxPyPzM(px, py, pz, PhyConsts.massProton());
        if(scintIndex>0 && partLV.p()>CUT_P_LO && partLV.p()<CUT_P_HI){
            counterProton++;
            Time = scint.getFloat("time",scintIndex);
            Path = scint.getFloat("path",scintIndex);
            def Psq = partLV.p()*partLV.p();
            def Msq = partLV.mass()*partLV.mass();
            def betaPDG = partLV.p()/Math.sqrt(Psq+Msq);
            def tofProton = Time - Path/LIGHTSPEED/betaPDG;
            def dTOF = tofProton-tofStart;
            if(ResolutionCut(partLV.p(),dTOF)){
                if(cut_fcn) writer_fcn.addEvent(event);
                counterResCut++;
            }
            if(dTOF>=findClosestY(partLV.p(),splineLower) && dTOF<findClosestY(partLV.p(),splineUpper)){
                    if(cut_spline) writer_spline.addEvent(event);
                    counterSplineCut++;
            }
        }
    }
  }
  counterFile++;
}

writer_fcn.close();
writer_spline.close();

System.out.println("processed (total) = " + counterFile);
System.out.println("proton (total) = " + counterProton);
System.out.println("proton + res cut (total) = " + counterResCut);
System.out.println("proton + spline cut (total) = " + counterSplineCut);

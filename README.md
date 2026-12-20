# clas12Proton
clas12 RG-E Proton Analysis

clas12ProtonTOF.groovy -> script to analyze clas12 RG-E data and test the proton ID.  A plot of dTOF vs P produces slices in momentum, and the slices are fit with a gaussian + 1st order polynomial background.  The mean and sigma from each slice are printed out to a text file.  The histograms are saved to a .hipo file.

     Usage : clas12ProtonID.groovy  [input1] [input2] ....
     Options :
          -D : Increment for Event Counter (default = 10000)
          -M : Max. Events (0 = all events) (default = 0)
          -o : output file name (default = clas12ProtonID.hipo)

clas12ProtonTOF_Draw.jsh -> shell script to draw the histograms from clas12ProtonTOF.groovy.

     > run-shell clas12ProtonTOF_Draw.jsh

clas12ProtonTOF_spline.C -> ROOT macro to fit the (mean + N*sigma) and (mean - N*sigma) data from clas12ProtonTOF.groovy with a smoothed cubic spline

     > root -l
     root [0] .x clas12ProtonTOF_spline.C("clas12ProtonTOF_0.5-5.0.txt",500,3,true,true);

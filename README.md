# _RV IsoMax_: A web-based single-beat analysis platform for the determination of RV function and RV-PA coupling. 
_RV IsoMax_ is a web-based platform for semi-automated estimation of maximum isovolumetric RV pressure (**Pmax**) from clinical RV pressure-time waveforms. It combines automatic beat and pressure-landmark identification with optional user review of physiologically relevant fitting regions. The interface also displays estimates from comparator single-beat methods, clinical estimates of pressure-volume loops and derived RV functional measurements.

A web-based version of _RV IsoMax_ is available at [https://vanderpoolrr.shinyapps.io/RV_IsoMax/](https://vanderpoolrr.shinyapps.io/RV_IsoMax/). Disclaimer: This link may not always be active. Alternatively, download the App.R file and run in RStudio locally. 

> ** Important:** Pmax and derived measures are estimates dependent on the selected waveform, fitting regions, processing choices and physiologic assumptions. 

## Overview
The RV IsoMax data analysis pipeline starts with the user selecting and uploading pressure-time data into the platform. The format should automatically detected including native exports from catheterization laboratory systems. The platform then takes the user though the steps of selecting a representative single-beat, Pmax fitting including comparison of different single-beat methods and finally assessment of RV function and representative pressure-volume loops. 

![RV IsoMax analysis steps](RV-IsoMax-Figures/1-RV-IsoMax-workflow.png)

<p align="center">
  <img src = "RV-IsoMax-Figures/1-RV-IsoMax-workflow.png" width = "80%" alt="RV IsoMax workflow">
  <br>
  <em> Figure 1. RV IsoMax analysis workflow.</em>
</p>  

### Step 1
The user uploads the excel file (.xlsx) with the single-beat RV pressure data where column A has the time in ms and column B has pressure in mmHg. Once the file is uploaded, the program will determine the RV IsoMax regions for the sinusoidal fit (P = a +b * sin(c*t + d)) and the results will be displayed as shown in Step 2. 
### Step 2
The user can then verify the sinusoidal fit (purple) against the orginal RV pressure waveform (black) to ensure there is overlap of the sinusoid and the RV pressure in the fit regions (blue points). The verticle lines show the landmarks identified using pressure derivatives. Physiologically relevant landmarks including RV end-diastolic pressure (RVEDP), inflection pressure (Pinf), isovolumetric pressure (Pmax) and RV end-systolic pressure (RV ESP) are identified with a label and their specific values are displayed on the right side. 
### Step 3
The user then has the ability to adjust the contraction and relaxation fit regions in cases of sub-optimal fits. The corresponding pressure derivative plots (dp/dt, d2p/dt2 and d3p/dt3) are displayed as a reference. Best practice is to make only small adjustments to the relaxation region. 
### Step 4 
In the final step, the user then has the option to download the data and analysis results as a Plot, stand-alone table or an Excel File. The 'Download Excel' file includes the analysis data and the generated figure including Pmax, RV end-systolic pressure, max dP/dt and min dP/dt. 
![Example Excel Output from RV IsoMax](RV_IsoMax_Excel_Output.png)

### Error Checking
Additional error checking has been programmed for two commonley encountered errors with using the single-beat program. 1) The sinusoidal fit does not converge and 2) Pmax estimate is less than max RV pressure. 

## Citation
1. Brimioulle S, Wauthy P, Ewalenko P, et al. Single-beat estimation of right ventricular end-systolic pressure-volume relationship. Am J Physiol Heart Circ Physiol 2003; 284: H1625–630.
2. Vanderpool RR, Puri R, Osorio A, Wickstrom K, Desai A, Black S, Garcia JGN, Yuan J, Rischard F. Surfing the Right Ventricular Pressure Waveform: Methods to assess Global, Systolic and Diastolic RV Function from a Clinical Right Heart Catheterization. Pulm Circ. 2019 Apr 29;10(1):2045894019850993. doi: 10.1177/2045894019850993. 
3. Pre-print citation to go here.

## RV IsoMax: R Shiny App

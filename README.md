# _RV IsoMax_: A web-based single-beat analysis platform for the determination of RV function and RV-PA coupling. 
_RV IsoMax_ is a web-based platform for semi-automated estimation of maximum isovolumetric RV pressure (**Pmax**) from clinical RV pressure-time waveforms. It combines automatic beat and pressure-landmark identification with optional user review of physiologically relevant fitting regions. The interface also displays estimates from comparator single-beat methods, clinical estimates of pressure-volume loops and derived RV functional measurements.

A web-based version of _RV IsoMax_ is available at [https://vanderpoolrr.shinyapps.io/RV_IsoMax/](https://vanderpoolrr.shinyapps.io/RV_IsoMax/). Disclaimer: This link may not always be active. Alternatively, download the App.R file and run in RStudio locally. 

> ** Important:** Pmax and derived measures are estimates dependent on the selected waveform, fitting regions, processing choices and physiologic assumptions. 

## Overview
The RV IsoMax data analysis pipeline starts with the user selecting and uploading pressure-time data into the platform. The format should automatically detected including native exports from catheterization laboratory systems. The platform then takes the user though the steps of selecting a representative single-beat, Pmax fitting including comparison of different single-beat methods and finally assessment of RV function and representative pressure-volume loops. 

**Workflow:** Import data → identify/select beats → estimate Pmax → review fit and quality alerts → compare methods → review RV function and estimated pressure-volume relationships → export results. 

**Brief Workflow Overview:** A brief overview of the analysis workflow is available [here](brief_RV_IsoMax_overview.md).
> _Note:_ Information on how to convert the binary PWS/PW6 XPER files is available in the [Source_code folder](Source_code/read_Xper_pw6_20261116.m)

**Manual:** A more complete description of the platform and workflow is available in the Manual [RV IsoMax Manual](RV-IsoMax-Manual.pdf)

<p align="center">
  <img src = "RV-IsoMax-Figures/1-RV-IsoMax-workflow.png" width = "60%" alt="RV IsoMax workflow">
  <br>
  <em> Figure 1. RV IsoMax analysis workflow.</em>
</p>  

## Citation
1. Brimioulle S, Wauthy P, Ewalenko P, et al. Single-beat estimation of right ventricular end-systolic pressure-volume relationship. Am J Physiol Heart Circ Physiol 2003; 284: H1625–630.
2. Vanderpool RR, Puri R, Osorio A, Wickstrom K, Desai A, Black S, Garcia JGN, Yuan J, Rischard F. Surfing the Right Ventricular Pressure Waveform: Methods to assess Global, Systolic and Diastolic RV Function from a Clinical Right Heart Catheterization. Pulm Circ. 2019 Apr 29;10(1):2045894019850993. doi: 10.1177/2045894019850993. 
3. Agarwal S, Miller A, Hsu S., Rahaghi FN, Visovatti S, Vanderpool RR. RV IsoMax: Development of a web-based single-beat analysis tool for the determination of RV-PA coupling. medRxiv 2025.07.21.25331587; doi: [https://doi.org/10.1101/2025.07.21.25331587](https://www.medrxiv.org/content/10.1101/2025.07.21.25331587v1)

## RV IsoMax: R Shiny App
The RV IsoMax RShiny app code can be downloaded from the [Source_code](Source_code) folder and run locally with the [`App.R`](Source_code/RV_IsoMax/App.R) file and RStudio.

### Archive version: Single-beat RV IsoMax
The initial version of RV IsoMax is available at [https://vanderpoolrr-rv-isomax-archive.share.connect.posit.cloud](https://vanderpoolrr-rv-isomax-archive.share.connect.posit.cloud) and in the [RV IsoMax Archive](RV_IsoMax_archive) 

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
The RV IsoMax RShiny app code can be downloaded from the [Source_code](Source_code) folder and run locally with the [`App.R`](Source_code/RV_IsoMax/App.R) file and RStudio. This App requires the following R packages: `bslib`, `cowplot`, `dplyr`, `DT`,  `ggplot2`, `ggpubr`, `jpeg`, `openxlsx`,  `patchwork`, `plotly`, `png`, `pracma`,  `signal`, `shiny`, `shinythemes`, `tidyverse`, `viridis`, `webshot2` and has been tested on:

```
R version 4.6.2 (2026-10-29 ucrt)
Platform: x86_64-w64-mingw32/x64
Running under: Windows 10 x64 (build 19045)

Matrix products: default
  LAPACK version 3.12.1

locale:
[1] LC_COLLATE=English_United States.utf8  LC_CTYPE=English_United States.utf8    LC_MONETARY=English_United States.utf8
[4] LC_NUMERIC=C                           LC_TIME=English_United States.utf8    

time zone: America/New_York
tzcode source: internal

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
 [1] jpeg_0.1-12       png_0.1-9         webshot2_0.1.2    openxlsx_4.2.9    viridis_0.6.5     viridisLite_0.4.3
 [7] ggpubr_1.0.0      plotly_4.12.1     cowplot_1.2.0     shinythemes_1.2.0 patchwork_1.3.2   signal_1.8-1     
[13] pracma_2.4.6      DT_0.34.0         bslib_0.12.0      lubridate_1.9.5   forcats_1.0.1     stringr_1.6.0    
[19] dplyr_1.2.1       purrr_1.3.0       readr_2.2.0       tidyr_1.3.2       tibble_3.3.1      ggplot2_4.0.5    
[25] tidyverse_2.0.0   shiny_1.16.1     

loaded via a namespace (and not attached):
 [1] tidyselect_1.2.1    farver_2.1.2        S7_1.0.1            fastmap_1.2.0       promises_1.5.0      digest_0.6.39      
 [7] timechange_0.4.0    mime_0.13           lifecycle_1.0.5     processx_3.10.0     magrittr_2.0.5      compiler_4.6.2     
[13] rlang_1.3.0         sass_0.5.0          tools_4.6.2         yaml_2.3.12         data.table_1.18.6.1 ggsignif_0.6.4     
[19] htmlwidgets_1.6.4   RColorBrewer_1.1-3  abind_1.4-8         rsconnect_1.12.1    websocket_1.4.4     withr_3.0.3        
[25] grid_4.6.2          xtable_1.8-8        scales_1.4.0        MASS_7.3-66         cli_3.6.6           ragg_1.6.0         
[31] generics_0.1.4      otel_0.3.0          rstudioapi_0.19.0   httr_1.4.9          tzdb_0.5.0          readxl_1.6.0       
[37] cachem_1.1.0        chromote_0.6.0      cellranger_1.1.0    vctrs_0.7.4         jsonlite_2.1.0      carData_3.0-6      
[43] car_3.1-5           hms_1.1.4           rstatix_1.1.0       Formula_1.2-6       systemfonts_1.3.6   crosstalk_1.2.2    
[49] fontawesome_0.5.3   jquerylib_0.1.4     glue_1.8.1          stringi_1.8.9       gtable_0.3.6        later_1.4.8        
[55] pillar_1.11.1       htmltools_0.5.9     R6_2.6.1            textshaping_1.1.0   backports_1.5.1     memoise_2.0.1      
[61] broom_1.0.13        httpuv_1.6.17       Rcpp_1.1.2          zip_3.0.2           gridExtra_2.3.1     fs_2.1.0           
[67] pkgconfig_2.0.3 
```


### Archive version: Single-beat RV IsoMax
The initial version of RV IsoMax is available at [https://vanderpoolrr-rv-isomax-archive.share.connect.posit.cloud](https://vanderpoolrr-rv-isomax-archive.share.connect.posit.cloud) and in the [RV IsoMax Archive](RV_IsoMax_archive) 

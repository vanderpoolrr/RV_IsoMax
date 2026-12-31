# Author: Rebecca R. Vanderpool
# Date 2025-04-08, updated 11/17/2026
# Contact: Rebecca.vanderpool@osumc.edu
# 
#
# =============================================================================
# RV IsoMax
# =============================================================================
#
# Title:
#   RV IsoMax
#
# Description:
#   This is a Shiny web application to load exported or digitized files
#   that include pressure/time data from the right ventricle. 
#     input: Text binary files from 2018 version
#     input: CSV binary files from Arizona/exports
#     input: Output from converted XPER binary (PW6) files
#     input: time/pressure files from digitization
#     input: exported pressure from MacLab systems
# 
#   The program allows the user to 1) select a single beat from an uploaded 
#   file with pressure and time data, and then run 
#   single-beat analysis using the RV IsoMax routine. The user can 
#   compare to other single-beat methods (dp/dt method and second derivative). 
#   Features of RV function are calculated including theoretical PV loops. 
#   
#
# Primary Use Cases:
#   - Right heart catheterization pressure tracings
#   - Physiologic signal analysis
#   - Retrospective waveform research studies
#   - Method development and validation
#
# Features:
#   - Waveform visualization
#   - Beat Selection/averaging
#   - Single-beat assessment of Pmax or maximum pressure the RV can generate with no flow
#   - Generation of theoretical catheterization based pressure-volume loops
#   - CSV export
#
# Workflow:
#   1. Load pressure/time data
#   2. Select beats to include in averaged single-beat
#   3. Calculate Pmax using RV IsoMax
#   4. Verify Pmax estimates and RV waveform landmark identification
#   5. Generate pressure-volume loops and adjust for stroke volume and volumes
#   6. Export workflow results
#
# =============================================================================
# Copyright
# =============================================================================
#
# Copyright (c) 2026 The Ohio State University. All rights reserved.
#
# Developed by:
#   Rebecca Vanderpool, PhD
#
# Contributors:
#   Shreya Agarwal, BS, 
#   Alexandra Miller, MD, 
#   Laura Saldivar, MD, 
#   Timothy Frommeyer, MD,  
#   Steven Hsu, MD, 
#   Farbod N. Rahaghi, MD/PhD, 
#   Scott Visovatti, MD
# 
# =============================================================================
# License
# =============================================================================
# END-USER LICENSE AGREEMENT
# 
# IMPORTANT! READ CAREFULLY: This End-User License Agreement (“EULA”) is a legal 
# agreement between you (either an individual or a single entity) (“You”) and 
# The Ohio State University (“OSU”) for the use of certain “Works” that have 
# been made in the course of research at OSU and any associated materials 
# provided therewith (collectively, the “Works”).
# 
# 1.	ACCEPTANCE OF THIS EULA.  YOU AGREE TO BE BOUND BY THE TERMS OF THIS EULA 
# UPON THE EARLIER OF: (A) RECEIVING, REPRODUCING, OR OTHERWISE USING ANY OF 
# THE WORKS OR (B) ACKNOWLEDGING THAT YOU HAVE READ THIS EULA AND CLICKING BELOW 
# TO ACCEPT THE TERMS OF THE EULA.  IF YOU DO NOT AGREE TO THE TERMS OF THIS EULA, 
# DO NOT COPY OR USE THE WORKS, AND DO NOT CLICK TO INDICATE ACCEPTANCE OF 
# THIS EULA.
# 
# 2.	License Grant.  Subject to the restrictions herein, OSU hereby grants to 
# You a non-exclusive, worldwide license to use and reproduce the Works solely for 
# Your internal, non-commercial purposes. OSU shall provide You copies of the 
# Works in electronic, printable or reproducible form.
# 
# 3.	Restrictions on Reproduction and Distribution.  You shall solely 
# reproduce the Works for the limited purpose of generating sufficient 
# copies for Your use internally and for non-commercial purposes, and shall 
# in no event distribute copies of, transmit or display the Works to third 
# parties by sale, rental, lease, lending, or any other means.  You shall not 
# modify, translate, adapt, merge, or make derivative works of the Works.
# 
# 4.	The Works are distributed "as-is." OSU expressly disclaims any warranties 
# of any kind, either express or implied, including but not limited to implied 
# warranties of merchantability, fitness for a particular purpose, or 
# noninfringement.  OSU does not assume any responsibility or liability for 
# damages of any kind that may result, directly or indirectly, from the use 
# of the Works.  
#
# =============================================================================
# Citation
# =============================================================================
#
# If this software contributes to scholarly work, please cite:
#
# Title: RV IsoMax: Development of a web-based single-beat analysis tool for 
#         the determination of RV-PA coupling. 
# Authors:  Shreya Agarwal1, Alexandra Miller, MD1, Laura Saldivar, MD, 
# Timothy Frommeyer, MD,  Steven Hsu, MD2, Farbod N. Rahaghi, MD/PhD3, 
# Scott Visovatti, MD1, and Rebecca R Vanderpool, PhD1
#
# =============================================================================
# Version History
# =============================================================================
#
# Version: 0.1.0
#
# Major Components:
#   - ROI-based waveform extraction
#   - Threshold segmentation
#   - Waveform centerline generation
#   - Calibration workflow
#   - CSV export
#
# Last Updated:
#   2026-11-17
#
# =============================================================================
# Contact
# =============================================================================
#
# Rebecca R. Vanderpool, PhD
# Division of Cardiovascular Medicine
# The Ohio State University
#
# For questions, bug reports, or feature requests:
# Rebecca.Vanderpool@osumc.edu
#
# =============================================================================
#


library(tidyverse)
library(shiny)
library(bslib)
library(ggplot2)
library(DT)
library(pracma)
library(signal)
library(patchwork)
library(dplyr)
library(shinythemes)
library(cowplot)
library(plotly)
library(ggpubr)
library(viridis)
library(openxlsx)
library(webshot2)
library(png)
library(jpeg)

# ===========Beat Detection==========================


cols = toupper(magma(22))

detect_beats <- function(time,
                         pressure,
                         fc, 
                         delta_t
                         # smooth_n = 11,
                         # peak_thresh = 100,
                         # foot_frac = 0.05
                         ) {
  
  fc_filter = fc #input$fc
  delta_t =  delta_t #input$delta_t_3 #0.002
 
  sampling_freq = 1/delta_t
  bf = butter(4,fc_filter/(sampling_freq/2), type = 'low')
  multi_beat = data.frame(RVP = pressure)
  multi_beat = multi_beat %>% 
    mutate(y_filter = filtfilt(bf, RVP))
  
  multi_beat = multi_beat %>% 
    mutate(dpdt = c(diff(y_filter)/delta_t, NA), 
           dpdt2 = c(diff(dpdt)/delta_t, NA), 
           dpdt3 = c(diff(dpdt2)/delta_t, NA))
  
  length_beat = dim(multi_beat)[1]
  multi_beat = multi_beat %>% slice(30:(length_beat-30))
  
  # if (input$xper_radio == 4) {
  #   multi_beat = multi_beat %>% slice(1:(length_beat-0))
  # }
  
  max_RVP = max(multi_beat$RVP)
  
  
  
  bf_peak = butter(4,fc_filter/(sampling_freq/2), type = 'low')
  
  maxRVP_filter = filtfilt(bf_peak, multi_beat$RVP)
  
  max_RVP_peaks = max(maxRVP_filter)
  ##### find maximum peaks from RV pressure based on a threshold of 1/2 of max
  max_RVP_peak_index = findpeaks(maxRVP_filter, minpeakheight = max_RVP_peaks/2)[,2]
  max_RVP_peak = findpeaks(multi_beat$RVP, minpeakheight = max_RVP/2)[,1]
  
  n_beats = length(max_RVP_peak_index)
  
  if (n_beats == 1) {
    beat_lengths = dim(multi_beat)[1]
  } else {
    beat_lengths = diff(max_RVP_peak_index)
  }
  
  avg_beat_length = round(mean(beat_lengths))
  
  ### per-beat distribution
  T_beats = beat_lengths*delta_t
  HR_beats = (1/T_beats)*60 ### conversion factor for HR
  median_HR = quantile(HR_beats, c(1/2, 1/4, 3/4), na.rm = TRUE) ### statistics of Heart Rate
  #median_RVP = quantile(max_RVP_peak, c(1/2, 1/4, 3/4), na.rm = TRUE) ### statistics of RVP
  
  fraction_waveform = round(avg_beat_length/5, 0)
  
  
  ### start with the first beat to find max dp/dt index
  
  #### Analyze waveforms for indices
  dpdt_index = which.max(multi_beat$dpdt[1:max_RVP_peak_index[1]])
  
  if ( dpdt_index[1] == 1) {
    dpdt_index[1] = 10 + which.max(multi_beat$dpdt[10:max_RVP_peak_index[1]])-1
  }
  
  
  ##### max and min from dP2/dt2
  max_peaks = findpeaks(multi_beat$dpdt2[1:max_RVP_peak_index[1]])[,2]
  dpdt2_index = c(rev(max_peaks[which(max_peaks < dpdt_index[1])])[1]) ## max dP2/dt2 before max dP/dt
  
  
  #### max peak in dP3/dt3 before the first dp2/dt2 index
  max_peaks_3 = findpeaks(multi_beat$dpdt3[1:max_RVP_peak_index[1]])[,2]
  dpdt3_index = c(rev(max_peaks_3[which(max_peaks_3 < dpdt2_index[1])])[1]) ## max dP3/dt3 before first dP2/dt2 index
  
  
  beat_start_index = dpdt3_index
  
  ### work on segmenting following beats 
  #### should add in error checking that the uploaded file has more than one beat. 
  
  #browser()
  #### beats 2:end or n_beats
  
  if (n_beats >= 2) {
    beat_index = 2
    
    max_RVP_peak_index[beat_index-1]
    max_RVP_peak_index[beat_index]
    
    
    ## setting up the for loop for the rest of the beats
    for (beat_index in 2:n_beats) {
      #### Analyze waveforms for indices
      beat_range = max_RVP_peak_index[beat_index-1]:max_RVP_peak_index[beat_index]
      
      dpdt_index = which.max(multi_beat$dpdt[beat_range])
      
      
      ##### max and min from dP2/dt2
      max_peaks = findpeaks(multi_beat$dpdt2[beat_range])[,2]
      dpdt2_index = c(rev(max_peaks[which(max_peaks < dpdt_index[1])])[1]) ## max dP2/dt2 before max dP/dt
      
      
      #### max peak in dP3/dt3 before the first dp2/dt2 index
      max_peaks_3 = findpeaks(multi_beat$dpdt3[beat_range])[,2]
      dpdt3_index = c(rev(max_peaks_3[which(max_peaks_3 < dpdt2_index[1])])[1]) ## max dP3/dt3 before first dP2/dt2 index
      
      
      if (!is.null(dpdt3_index)) {
        beat_start_index[beat_index] = dpdt3_index+(beat_range[1]-1)
      }
      
    }
    
    
    ### dealing with the last beat for different conditions
    
    ## assuming there is the upstroke to the next beat
    
    beat_range = max_RVP_peak_index[beat_index]:dim(multi_beat)[1]
    
    dpdt_index = which.max(multi_beat$dpdt[beat_range])
    
    
    ##### max and min from dP2/dt2
    max_peaks = findpeaks(multi_beat$dpdt2[beat_range])[,2]
    dpdt2_index = c(rev(max_peaks[which(max_peaks < dpdt_index[1])])[1]) ## max dP2/dt2 before max dP/dt
    
    
    #### max peak in dP3/dt3 before the first dp2/dt2 index
    max_peaks_3 = findpeaks(multi_beat$dpdt3[beat_range])[,2]
    dpdt3_index = c(rev(max_peaks_3[which(max_peaks_3 < dpdt2_index[1])])[1]) ## max dP3/dt3 before first dP2/dt2 index
    
    
    beat_start_index[beat_index+1] = dpdt3_index+(beat_range[1]-1)
  } else {
    beat_index = 1
    beat_start_index[beat_index+1] = dim(multi_beat)[1]
  }   
  
  # shift_index = round(input$shift_beat/delta_t,0)
  shift_index = 0
  
  if (is.na(beat_start_index[1]) ){
    beat_start_index[1] = 1
  }
  
  if (beat_start_index[1] < beat_index){
    shift_index = 0
  }
  
  if (beat_start_index[1] - shift_index == 0){
    shift_index = shift_index - 1
  }
  
  beat_start_index = na.omit(beat_start_index)
  foot_idx = beat_start_index
  foot_idx <- sort(unique(foot_idx))
  p_s = multi_beat$RVP
  dpdt = multi_beat$dpdt
  
  list(
    pressure = p_s,
    dpdt = dpdt,
    foot_idx = foot_idx
  )
}

##### Sinusoidal Single-beat fit function ####

RVIsoMax_results = function(data, T_0, start_coeff){ ### data needs x = time and y = pressure
  fit_data = data
  a = start_coeff[1]
  b = start_coeff[2]
  c = start_coeff[3]
  d = start_coeff[4]
  
  fit.nls = tryCatch( 
          nls(y~a+b*sin(c*x+d), data=fit_data, 
                                start = list(a = a,
                                             b = b,
                                             c = c,
                                             d = d)),
          error = function(e){
            NULL
          }
          
  )
  
  if (is.null(fit.nls)) {
    Pmax_converge = FALSE
    fit_values = NULL
  
  } else {
    Pmax_converge = TRUE
    fit_values = data.frame(nlsfit = summary(fit.nls)[["coefficients"]][,1])
  }



  return(list(converged_result = Pmax_converge,
              coefficients = fit_values))
  
}

calc_pmax_piecewise = function(
    dpdt_time, dpdt_press, dpdt_value 
) {
  ######### trying the "simple piecewise" fit
  
  t_dpdt_max = dpdt_time[1]
  t_dpdt_min = dpdt_time[2]
  TP =  t_dpdt_min - t_dpdt_max
  P_dpdt_max = dpdt_press[1]
  P_dpdt_min = dpdt_press[2]
  dpdt_max = dpdt_value[1]
  dpdt_min = dpdt_value[2]
  
  C_piecewise = P_dpdt_max - P_dpdt_min+ ((2*TP*dpdt_min)/pi);
  tmax = (-C_piecewise*pi)/(2*(dpdt_max-dpdt_min));
  tmax_2 = TP-tmax;
  b1 = (pi/(2*tmax));
  b2 = (pi/(2*tmax_2));
  a1 = dpdt_max/b1;
  a2 = -dpdt_min/b2;
  
  
  t_piecewise = linspace(0, tmax, 1000);
  t_piecewise_2 = linspace(0, tmax_2, 1000);
  
  p1 = a1*sin(b1*t_piecewise)+P_dpdt_max;
  p2 = a2*sin(b2*t_piecewise_2)+P_dpdt_min;
  
  data_piecewise = data.frame(x = c(t_piecewise+t_dpdt_max, (TP - t_piecewise_2)+t_dpdt_max), 
                              y = c(p1, p2))
  
  return(list(data_piecewise = data_piecewise))
}


#============ UI =================================


ui <- page_sidebar(

  #theme = shinytheme("simplex"),
  theme = bs_theme(
    navbar_bg = "#990000", 
    primary = "#660000"
  ),
   
  title = div(
    style = "display:flex; aligh-items:center; gap:12px; font-size: 2rem; font-weight:700;", 
    tags$img(src = "PVloop_header_left.png", height = "50px"), 
    "RV IsoMax: Single-Beat RV Function Assessment.", 
    tags$img(src = "PVloop_header_right.png", height = "50px")),
     
  
  tags$style(HTML("

  #' @media (max-width: 768px) {
  #'   .bslib-sidebar-layout {
  #'     flex-direction: column !important;
  #'   }
  #'   
  #'   .bslib-sidebar-layout > .main {
  #'     order: 2;
  #'   }
  #'   .bslib-sidebar-layout > .sidebar{
  #'     order: 1;
  #'   }
  #' }
  
  .sidebar {
    font-size: 0.8rem;
  }

  .bslib-page-title {
    font-size: 2rem;
    font-weight: 700;
  }
  
  hr {
    margin-top: 2px;
    margin-bottom: 2px;
  }

  .card-header {
    font-size: 1.15rem;
    font-weight: 600;
  }

  .card-body {
    font-size: 0.85rem;
  }
  
  .help-block{
    margin-top: -2px;
    margin-bottom: -2px !important;
  }
  
  .shiny-input-container{
    margin-top: 0px !important;
    margin-bottom: 0px !important;
  }
  
  .sidebar .shiny-input-container{
    margin-top: 0px !important;
    margin-bottom: 0px !important;
  }
  
  .sidebar .help-block {
    margin-bottom: 0px !important;
  }
  
  .btn-nudge {
  margin: 0px !important;
  padding: 2px 8px !important;
  min-height: 28px !important;
  }                

  table.dataTable {
    font-size: 0.8rem;
  }
  ")),

  
  
  # tags$head(
  #   tags$style(HTML("
  #     table.dataTable {
  #       font-size: 0.8rem;
  #     }
  #   "))
  # ),
  
  
  sidebar = sidebar(
    #style = "width: 40vw;",
    title = "File upload and other controls", 
    # layout_column_wrap(
    #   gap = "0.01rem",
    
      fileInput(
        "file",
        "Upload pressure waveform",
        accept = NULL
      ),

      helpText(
        "Automatically detects file format and headers. (Including: Xper 2018, Xper - AZ, MacLab and Digitized *xls/xlsx (time/pressure) formats"
      ),
    
      hr(),
      downloadButton(
        "download",
        "Export Results"
      ),
      helpText(
        "2026 | Vanderpool Lab, ** Program developed for research and modeling purposes not meant for clincial diagnostics** "
        ) 
    
   
  ),   
  
  
  h3("Multi-beat File output"),             
  # Output: Data file ----
  # helpText("1. Multi-Beat Selection: Visualize Cath lab digital file exports to select single RV beats.", 
  #          br(), 
  #          "2. RV IsoMax: Verify the results to ensure proper estimates of Pmax.", 
  #          br(), 
  #          "3. PV Visualize: Visualize RV function results."), 
    navset_card_pill(
      ##### navigation beat selection ####
      
      nav_panel(title = "Beat Selection",  
        # card(
          # fileInput(
          #   "file",
          #   "Upload pressure waveform",
          #   accept = NULL
          # ),
          # 
          # helpText(
          #   "Automatically detects file format and headers. (Including: Xper 2018, Xper - AZ, MacLab and Digitized *xls/xlsx (time/pressure) formats"
          # ),
        # ),         
        ### RV pressure and derivative plot         
        card(
          card_header("RV pressure and Derivative"), 
          layout_sidebar(
            fillable = TRUE, 
            col_widths = c(8, 2),
                ## pressure and dp/dt plot spanning the entire width
                div(
                  style = "overlow-x:auto;", 
                  plotOutput("pressurePlot", width = "1000px", height = "450") 
                ),
                sidebar = sidebar(
                  helpText("Filter to assist with beat selection. Default 5 hz. Recommend 5-10Hz for noisy signals",
                            br(),
                            "(Does not filter final pressure)"),
            
            
                  # numericInput("fc", "Corner frequency (Hz):", step = 1, value = 5, min = 5),
                  sliderInput(
                    "fc",
                    "Corner frequency (Hz):",
                    min = 2,
                    max = 25,
                    value = 5,
                    step = 1
                  ),
                  selectInput("col_select_3", "RV pressure Channel",
                              NULL),
                  #### Variable for setting delta_t
                  numericInput("delta_t_3", "Sampling Time Step:", step = 0.001, value = 0.002),
                  
                  h4("Display Options"),
                  
                  checkboxInput("showPoints", "Show onset markers", TRUE),
                  
                  sliderInput(
                    "mainPlotHeight",
                    "Main Plot Height (px)",
                    min = 200,
                    max = 500,
                    value = 250,
                    step = 50
                  ),
                  
                  sliderInput(
                    "lineWidth",
                    "Line Width",
                    min = 0.3,
                    max = 3,
                    value = 1,
                    step = 0.1
                  ),
                  
                  sliderInput("pointSize", "Onset Marker Size",
                    min = 1, max = 6, value = 2, step = 0.5),
                  
                  sliderInput(
                    "boxAlpha",
                    "Highlight Transparency",
                    min = 0.05,
                    max = 0.75,
                    value = 0.20,
                    step = 0.05
                  ),
                  
                  open = FALSE, 
                  position = c("right")
                ) 
          )
        ),
        ##### Table for identified beats for selection and overlay of marked beats
        layout_columns(
          col_widths = c(4, 8), 
          row_heights = c(2,1),
          card(
            card_header("Identified Beats"), 
            DTOutput("beatTable")
          ),
          # layout_columns(
          #   col_widths = c(12),
          #   row_heights = c(10,2),
          card(
            card_header("Overlay of Marked Beats"),
            layout_sidebar(
              fillable = TRUE, 
              col_widths = c(8, 2),
              plotOutput("overlayPlot"), 
              sidebar = sidebar(
                checkboxInput("showMeanSD", "Show Mean ± SD", TRUE), 
                
                sliderInput(
                  "overlayPlotHeight",
                  "Overlay Plot Height (px)",
                  min = 150,
                  max = 500,
                  value = 200,
                  step = 25
                ),
                
                open = FALSE, 
                position = c("right")
              ) 
            )
          ) # ,
          # card( 
          #   
          # )
        )
      ), 
      ##### navigation RV IsoMax ####
      nav_panel(title = "RV IsoMax", 
                p("Semi-automatic estimation of Pmax from an RV pressure 
                    waveform."), 
                
                layout_columns(
                  # Main plots
                  card(
                    full_screen = TRUE, 
                    card_header("Pressure Waveform"), 
                    layout_sidebar(
                      fillable = TRUE, 
                      col_widths = c(8,4), 
                      navset_pill(
                        nav_panel("RV IsoMax", 
                                  # plotOutput("contents"),  
                                  # p("RV pressure plot with Pmax"), 
                                  
                                  helpText("Results from sinusoidal fit with: P = a +b * sin(c*t + d)"), 
                                  tags$hr(), 
                                  
                                  plotOutput("pressure_static", height = "350px"),
                                  #column(4, # Horizontal line ----
                                  helpText("Adjust line for course and fine control"),
                                  
                                  layout_column_wrap(
                                    width = 1/5,
                                    gap = "2px",

                                    selectInput("active_line", label = NULL, 
                                                choices = c("C Start", 
                                                            "C End", 
                                                            "R Start", 
                                                            "R End", 
                                                            "EDP", 
                                                            "Max dPdt", 
                                                            "ESP", 
                                                            "Min dPdt", 
                                                            "Pinf"), 
                                                selectize = FALSE
                                                ), 
                                    actionButton("course_left", "<<", class = "btn-nudge"),
                                    actionButton("nudge_left", "◀", class = "btn-nudge"),  
                                    actionButton("nudge_right", "▶", class = "btn-nudge"),
                                    actionButton("course_right", ">>", class = "btn-nudge")
                                  ),
                                  
                                  tags$hr(), 
                                  
                                  helpText("Coefficients used in the sinusoidal fit with: P = a +b * sin(c*t + d): ",
                                           # br(), 
                                           # "Derived Coefficients:", 
                                           #br(),
                                           "a: " ,
                                           textOutput("a", inline = TRUE), 
                                           #br(),
                                           ", b: ", 
                                           textOutput("b", inline = TRUE), 
                                           #br(),
                                           ", c: ", 
                                           textOutput("c", inline = TRUE), 
                                           #br(),
                                           ", and d: ", 
                                           textOutput("d", inline = TRUE)
                                           ) 
                                  
                                  
                                  #),
                        ),
                        nav_panel("Method Compare", 
                                  plotOutput("compare_sb"),
                                  helpText("Adjust line for course and fine control"),
                                  
                                  layout_column_wrap(
                                    width = 1/5,
                                    gap = "2px",
                                    
                                    selectInput("active_line_2", label = NULL, 
                                                choices = c("d2Pdt2",
                                                            "Pinf",
                                                            "ESP",
                                                            "BDP"), 
                                                selectize = FALSE
                                    ), 
                                    actionButton("course_left_2", "<<", class = "btn-nudge"),
                                    actionButton("nudge_left_2", "◀", class = "btn-nudge"),  
                                    actionButton("nudge_right_2", "▶", class = "btn-nudge"),
                                    actionButton("course_right_2", ">>", class = "btn-nudge")
                                  )
                        )
                      ),
                      sidebar = sidebar(
                        width = "10rem",
                        
                        helpText("Color guide - RV waveform: black line, Sinusoidal Fit: purple line"), 
                        helpText("Contraction and Relaxation regions: blue points"), 
                        helpText("Vertical lines: derivative derived landmarks."), 
                        #numericInput("fc_sb", "Corner frequency (Hz):", step = 1, value = 25, min = 5),
                        actionButton("reset_regions", "Reset", icon = icon("rotate-left"), class = "btn-nudge"), 
                        sliderInput(
                          "fc_sb",
                          "Corner frequency (Hz):",
                          min = 5,
                          max = 35,
                          value = 25,
                          step = 1, 
                          animate = FALSE
                        ),

                        uiOutput("metric_panel"),
                        
                        open = FALSE, 
                        position = c("right")
                      )
                    )
                  ) , 
                  card (
                    full_screen = TRUE,
                    card_header("Pressure Derivative"),
                    plotlyOutput("dpdt_plot", height = "350px")#,
                    # plotlyOutput("dpdt2_plot", height = "350px"),
                    # plotlyOutput("dpdt3_plot", height = "350px")
                  ),

                  col_widths = c(6,6)
                )#, 
                # card(
                #   card_header("adjust Regions")
                #   
                # )
                # 
                ), 
      #### Navigating RV function and PV loops #####
      nav_panel(title = "RV function & PV Loops", 
                layout_columns(
                  card(
                    card_header("PV loops"), 
                    
                    helpText("Builds a theoretical pressure-volume loop based on stroke volume or imaging based volumes."), 
                    helpText("1) Select the single-beat method 2) Enter a stroke volume (ml) or a volumetric measured end-diasolic volume to calibrate (ml)"), 
                    layout_column_wrap(
                      width = 1/3,
                      gap = "6px",
                      selectInput("Pmax_PV", label = "Pmax Method", 
                                  choices = c("RV IsoMax",
                                              "2nd Deriv",
                                              "Piecewise"), 
                                  selectize = FALSE
                      ), 
                      numericInput("stroke_volume", "Stroke Volume (ml):", step = 1, value = NA, min = 1),
                      numericInput("EDV", "EDV (ml):", step = 1, value = NA, min = 1),
                    ), 
                    helpText("Leave either field blank to disable that calibration method. "), 
                    plotOutput("pv_results")
                    ), 
                  card(
                    card_header("RV Function Results"),
                    h5("Single-Beat RV Function - Pressure Only"),
                    tableOutput("rv_function_table_methods"),
                    h5("Volume corrected - RV Function"),
                    tableOutput("rv_function_table")
                    
                  )
                )
      ),
            
      #nav_panel(title = "PV Loop Comparison", p("PV Loop Comparison")),
      
      nav_panel(title = "Digitize RV waveform", layout_columns(
        card(
          card_header("RV Waveform Image"), 
          layout_sidebar(
            fillable = TRUE, 
            col_widths = c(7, 3),  
            helpText("Digitize RV waveform from an image.1) Upload image 2) Calibrate x and y and 
                     3) Select point on the curve to digitize."), 
            #h4("X Calibration"),
            layout_column_wrap(
              width = 1/5,
              gap = "2px",
              actionButton("digitize", "Digitize Points", class = "btn-nudge"),
              
              actionButton("undo", "Undo Last Point", class = "btn-nudge"),
              
              actionButton( "clear", "Clear All", class = "btn-nudge"),
              
            ),
            
            # plotOutput(
            #   "imagePlot",
            #   click = "plot_click",
            #   hover = hoverOpts(
            #     id = "plot_hover",
            #     delay = 100,
            #     delayType = "debounce"
            #   ),
            #   brush = brushOpts(
            #     id = "plot_brush",
            #     resetOnNew = TRUE
            #   ),
            #   height = "850px"
            # ),
            
            uiOutput("plot_ui"),
            
            hr(),
            layout_column_wrap(
              width = 1/5,
              gap = "2px",
              actionButton("enable_zoom", "Enable Zoom", class = "btn-nudge"),
              textOutput("zoom_mode_text"),
              actionButton("zoom_back", "Previous Zoom", class = "btn-nudge"),
              actionButton("reset_zoom", "Reset Zoom", class = "btn-nudge"),
              downloadButton("download_interpolated", "Export Digitize", class = "btn-nudge")
            ),
            sidebar = sidebar(
              h5("Upload Image and Calibrate x and y"),
              fileInput(
                "image",
                "Upload Image",
                accept = c(".png",".jpg",".jpeg")
              ),
              layout_column_wrap(
                width = 1/3,
                gap = "6px",
                actionButton("set_xcal",  "X Cal", class = "btn-nudge"),
                
                numericInput("x1", "X1 Val", 0 ),
                
                numericInput("x2", "X2 Val", 1000),
              ),
              layout_column_wrap(
                width = 1/3,
                gap = "6px",
                
                actionButton("set_ycal", "Y Cal", class = "btn-nudge"),
                
                numericInput("y1", "Y1 val", 0),
                
                numericInput("y2", "Y2 val", 100),
              ),
              
              textOutput("status"),
              
              
              tableOutput("coords"), 
              
              open = TRUE, 
              position = c("right")
            ) 
          )
        )
      )
      )
    ),
  helpText(
    "2026 | Vanderpool Lab, ** Program developed for research and modeling purposes not meant for clincial diagnostics** "
  ) 
    
)    
 #      )
 #    ),  
 #  
 #  )
 # #)




#=============== SERVER =======================

server <- function(input, output, session) {
  
  #### read in the data file and auto detect type of file ####
  data_in <- reactive({
    
    req(input$file)
    
    path = input$file$datapath
    ext = tolower(tools::file_ext(path))
    # Look at the first few lines
    lines = readLines(path, n = 20, encoding = "UTF-16", warn = FALSE)
    
    ### detection for AZ style Exports
    if (ext %in% c("xls", "xlsx")) {
          # preview = readxl::read_excel(file, col_names = FALSE, n_max = 10)
          # 
          # sheet_names = excel_sheets(xlsx_file)
          # sheet_input = input$sheet_select
          RV_press = readxl::read_xlsx(path)
          
          freezeReactiveValue(input, "delta_t_3")
          updateNumericInput(session, "delta_t_3", value = 0.004)
          delta_t = 0.004
          
          names(RV_press)[1] = "x"
          names(RV_press)[2] = "RVP"
          
          RV_press = RV_press %>%
            select(x, RVP) %>%
            mutate(time = x,
                   time_sec = (x-min(x))/1000,
                   dpdt = c(diff(RVP)/diff(x),NA))
          file_data = RV_press
          dat = data.frame(time = file_data$time_sec, 
                           pressure = file_data$RVP)
          
    } else if (length(lines) >=7 && grepl("Condition", lines[7], ignore.case = TRUE)) {
      file_data = read.csv(path, skip = 7)
      delta_t = 0.002
      file_data$X = 1:dim(file_data)[1]
      #xlsx_file = input$file1$datapath
      sheet_names = dput(names(file_data))
      RV_channel = which(grepl("rv", sheet_names))
      #print(RV_channel)
      
      freezeReactiveValue(input, "delta_t_3")
      freezeReactiveValue(input, "col_select_3")
      
      updateNumericInput(session, "delta_t_3", value = 0.002)
      updateSelectInput(session, "col_select_3", choices = sheet_names, selected = sheet_names[RV_channel])
      
      dat = data.frame(time = (1:dim(file_data)[1])*delta_t, 
                       pressure = file_data[,RV_channel])
      
    } else if (any(grepl("Begin Data", lines, ignore.case = TRUE))) { ## detection for XPER 2018 style
      begin_row = grep("Begin Data", lines, ignore.case = TRUE)[1]
      
      delta_t = 0.002
      mmHg_unit_conversion = 0.0203458
      file_data = read.csv(path, skip = begin_row, sep = '\t')
      file_data$X = 1:dim(file_data)[1]
      file_data$time = ((1:dim(file_data)[1])-1)*delta_t
      #xlsx_file = input$file1$datapath
      sheet_names = dput(names(file_data))
      RV_channel = which(grepl("RV", sheet_names))
      #print(RV_channel)
      
      freezeReactiveValue(input, "delta_t_3")
      freezeReactiveValue(input, "col_select_3")
      
      updateNumericInput(session, "delta_t_3", value = 0.002)
      updateSelectInput(session, "col_select_3", choices = sheet_names, selected = sheet_names[RV_channel[1]])
      
      RV_dpdt_channel = which(grepl("RV.", sheet_names))
      #print(RV_channel)
      file_data  = file_data %>%
        mutate(X = 1:dim(file_data)[1], 
               RV_ch = (as.numeric(RV))/mmHg_unit_conversion, 
               time = ((1:dim(file_data)[1])-1)*delta_t, 
               RV. = as.numeric(RV.), 
               RV_dt = RV.*delta_t, 
               RVP_dp = cumsum(RV_dt))
      
      mean_RVP = mean(as.numeric(file_data$RV_ch), na.rm = TRUE)
      mean_RVP_dp = mean(as.numeric(file_data$RVP_dp), na.rm = TRUE)
      
      RVP_diff = mean_RVP-mean_RVP_dp
      
      file_data = file_data %>%
        mutate(RVP = RVP_dp+RVP_diff)
      
      RV_press = file_data
      
      
      
      dat = data.frame(time = RV_press$time, 
                       pressure = RV_press$RVP)
      dat = drop_na(dat)
    } else if (any(grepl("PW6", lines, ignore.case = TRUE))) { ## detection for Converted PW6
      begin_row = grep("PW6", lines, ignore.case = TRUE)[1]
      time_res = strsplit(lines[3], ",")[[1]][2]
      delta_t = as.numeric(time_res)/1000
      #mmHg_unit_conversion = 0.0203458
      file_data = read.csv(path, skip = begin_row, sep = ',', header = TRUE)
      file_data$X = 1:dim(file_data)[1]
      file_data$time = ((1:dim(file_data)[1])-1)*delta_t
      #xlsx_file = input$file1$datapath
      sheet_names = dput(names(file_data))
      RV_channel = which(grepl("RV", sheet_names))
      #print(RV_channel)
      
      freezeReactiveValue(input, "delta_t_3")
      freezeReactiveValue(input, "col_select_3")
      
      updateNumericInput(session, "delta_t_3", value = delta_t)
      updateSelectInput(session, "col_select_3", choices = sheet_names, selected = sheet_names[RV_channel[1]])
      
      #print(RV_channel)

      
      file_data = file_data %>%
        mutate(RVP = file_data[,RV_channel])
      
      RV_press = file_data
      
      
      
      dat = data.frame(time = RV_press$time, 
                       pressure = RV_press$RVP)
      dat = drop_na(dat)
    } else {
      RV_press = read.csv(path)
      sheet_names = dput(names(RV_press))
      delta_t = RV_press[2,1] - RV_press[1,1]
      freezeReactiveValue(input, "fc")
      updateSliderInput(session, "fc", value = 15)
      
      names(RV_press)[1] = "x"
      names(RV_press)[2] = "RVP"
      
      RV_press = RV_press %>%
        select(x, RVP) %>%
        mutate(time = x,
               time_sec = (x-min(x)),
               dpdt = c(diff(RVP)/diff(x),NA))
      
      freezeReactiveValue(input, "delta_t_3")
      freezeReactiveValue(input, "col_select_3")
      
      updateNumericInput(session, "delta_t_3", value = delta_t)
      updateSelectInput(session, "col_select_3", choices = sheet_names, selected = sheet_names[2])
      
      file_data = RV_press
      dat = data.frame(time = file_data$time_sec, 
                       pressure = file_data$RVP)
      
    }
    
    
    
    
    # df <- read.csv(
    #   input$file$datapath
    # )
    df = dat
    
    names(df)[1:2] <- c(
      "time",
      "pressure"
    )
    
    df
  })
  
  ### shared reactive value for the RV average beat
  rv = reactiveValues(
    avg_beat = NULL
  )
  
  
  # ### Numeric inputs update the plot
  # observe({
  #   regions$con_start = input$contraction_start
  #   regions$con_end = input$contraction_end
  #   regions$rel_start = input$relax_start
  #   regions$rel_end = input$relax_end
  # })
  
  #### action buttons for fine and course adjustments for RV IsoMax ##### 
  observeEvent(c(input$course_left), {
    delta_t = input$delta_t_3
    
    switch(
      input$active_line, 
      "C Start" = regions$con_start <- regions$con_start - 10*delta_t,
      "C End" = regions$con_end <- regions$con_end - 10*delta_t,
      "R Start" = regions$rel_start <- regions$rel_start - 10*delta_t,
      "R End" = regions$rel_end <- regions$rel_end - 10*delta_t,
      "EDP" = regions$edp <- regions$edp - 10*delta_t,
      "Max dPdt" = regions$max_dpdt <- regions$max_dpdt - 10*delta_t,
      "ESP" = regions$esp <- regions$esp - 10*delta_t,  
      "Min dPdt" = regions$min_dpdt <- regions$min_dpdt - 10*delta_t,  
      "Pinf" = regions$bsp <- regions$bsp - 10*delta_t,  
      "BDP" = regions$bdp <- regions$bdp - 10*delta_t, 
      "d2Pdt2" = regions$dpdt2_1 <- regions$dpdt2_1 - 10*delta_t
    )
    
    tmp = sort(c(regions$con_start, regions$con_end))
    regions$con_start = tmp[1]
    regions$con_end = tmp[2]
    
    tmp = sort(c(regions$rel_start, regions$rel_end))
    regions$rel_start = tmp[1]
    regions$rel_end = tmp[2]
    
    
  })
  
  observeEvent(c(input$nudge_left), {
    delta_t = input$delta_t_3
    
    switch(
      input$active_line, 
      "C Start" = regions$con_start <- regions$con_start - delta_t,
      "C End" = regions$con_end <- regions$con_end - delta_t,
      "R Start" = regions$rel_start <- regions$rel_start - delta_t,
      "R End" = regions$rel_end <- regions$rel_end - delta_t,
      "EDP" = regions$edp <- regions$edp - delta_t,
      "Max dPdt" = regions$max_dpdt <- regions$max_dpdt - delta_t,
      "ESP" = regions$esp <- regions$esp - delta_t,  
      "Min dPdt" = regions$min_dpdt <- regions$min_dpdt - delta_t,  
      "Pinf" = regions$bsp <- regions$bsp - delta_t,  
      "BDP" = regions$bdp <- regions$bdp - delta_t, 
      "d2Pdt2" = regions$dpdt2_1 <- regions$dpdt2_1 - delta_t
    )
    
    tmp = sort(c(regions$con_start, regions$con_end))
    regions$con_start = tmp[1]
    regions$con_end = tmp[2]
    
    tmp = sort(c(regions$rel_start, regions$rel_end))
    regions$rel_start = tmp[1]
    regions$rel_end = tmp[2]
    
  })
  
  observeEvent(c(input$nudge_right), {
    delta_t = input$delta_t_3
    
    switch(
      input$active_line, 
      "C Start" = regions$con_start <- regions$con_start + delta_t,
      "C End" = regions$con_end <- regions$con_end + delta_t,
      "R Start" = regions$rel_start <- regions$rel_start + delta_t,
      "R End" = regions$rel_end <- regions$rel_end + delta_t,
      "EDP" = regions$edp <- regions$edp + delta_t,
      "Max dPdt" = regions$max_dpdt <- regions$max_dpdt + delta_t,
      "ESP" = regions$esp <- regions$esp + delta_t,  
      "Min dPdt" = regions$min_dpdt <- regions$min_dpdt + delta_t,  
      "Pinf" = regions$bsp <- regions$bsp + delta_t,  
      "BDP" = regions$bdp <- regions$bdp + delta_t, 
      "d2Pdt2" = regions$dpdt2_1 <- regions$dpdt2_1 + delta_t
    )
    
    tmp = sort(c(regions$con_start, regions$con_end))
    regions$con_start = tmp[1]
    regions$con_end = tmp[2]
    
    tmp = sort(c(regions$rel_start, regions$rel_end))
    regions$rel_start = tmp[1]
    regions$rel_end = tmp[2]
    
  })
  
  observeEvent(c(input$course_right), {
    delta_t = input$delta_t_3
    
    switch(
      input$active_line, 
      "C Start" = regions$con_start <- regions$con_start + 10*delta_t,
      "C End" = regions$con_end <- regions$con_end + 10*delta_t,
      "R Start" = regions$rel_start <- regions$rel_start + 10*delta_t,
      "R End" = regions$rel_end <- regions$rel_end + 10*delta_t,
      "EDP" = regions$edp <- regions$edp + 10*delta_t,
      "Max dPdt" = regions$max_dpdt <- regions$max_dpdt + 10*delta_t,
      "ESP" = regions$esp <- regions$esp + 10*delta_t,  
      "Min dPdt" = regions$min_dpdt <- regions$min_dpdt + 10*delta_t,  
      "Pinf" = regions$bsp <- regions$bsp + 10*delta_t,  
      "BDP" = regions$bdp <- regions$bdp + 10*delta_t, 
      "d2Pdt2" = regions$dpdt2_1 <- regions$dpdt2_1 + 10*delta_t
    )
    
    tmp = sort(c(regions$con_start, regions$con_end))
    regions$con_start = tmp[1]
    regions$con_end = tmp[2]
    
    tmp = sort(c(regions$rel_start, regions$rel_end))
    regions$rel_start = tmp[1]
    regions$rel_end = tmp[2]
    
  })
  
  #### Course and fine adjustment for 2nd Derivative methods ###
  observeEvent(c(input$course_left_2), {
    delta_t = input$delta_t_3
    
    switch(
      input$active_line_2, 
      "C Start" = regions$con_start <- regions$con_start - 10*delta_t,
      "C End" = regions$con_end <- regions$con_end - 10*delta_t,
      "R Start" = regions$rel_start <- regions$rel_start - 10*delta_t,
      "R End" = regions$rel_end <- regions$rel_end - 10*delta_t,
      "EDP" = regions$edp <- regions$edp - 10*delta_t,
      "Max dPdt" = regions$max_dpdt <- regions$max_dpdt - 10*delta_t,
      "ESP" = regions$esp <- regions$esp - 10*delta_t,  
      "Min dPdt" = regions$min_dpdt <- regions$min_dpdt - 10*delta_t,  
      "Pinf" = regions$bsp <- regions$bsp - 10*delta_t,  
      "BDP" = regions$bdp <- regions$bdp - 10*delta_t, 
      "d2Pdt2" = regions$dpdt2_1 <- regions$dpdt2_1 - 10*delta_t
    )
    
    tmp = sort(c(regions$con_start, regions$con_end))
    regions$con_start = tmp[1]
    regions$con_end = tmp[2]
    
    tmp = sort(c(regions$rel_start, regions$rel_end))
    regions$rel_start = tmp[1]
    regions$rel_end = tmp[2]
    
    
  })
  
  observeEvent(c(input$nudge_left_2), {
    delta_t = input$delta_t_3
    
    switch(
      input$active_line_2,  
      "C Start" = regions$con_start <- regions$con_start - delta_t,
      "C End" = regions$con_end <- regions$con_end - delta_t,
      "R Start" = regions$rel_start <- regions$rel_start - delta_t,
      "R End" = regions$rel_end <- regions$rel_end - delta_t,
      "EDP" = regions$edp <- regions$edp - delta_t,
      "Max dPdt" = regions$max_dpdt <- regions$max_dpdt - delta_t,
      "ESP" = regions$esp <- regions$esp - delta_t,  
      "Min dPdt" = regions$min_dpdt <- regions$min_dpdt - delta_t,  
      "Pinf" = regions$bsp <- regions$bsp - delta_t,  
      "BDP" = regions$bdp <- regions$bdp - delta_t, 
      "d2Pdt2" = regions$dpdt2_1 <- regions$dpdt2_1 - delta_t
    )
    
    tmp = sort(c(regions$con_start, regions$con_end))
    regions$con_start = tmp[1]
    regions$con_end = tmp[2]
    
    tmp = sort(c(regions$rel_start, regions$rel_end))
    regions$rel_start = tmp[1]
    regions$rel_end = tmp[2]
    
  })
  
  observeEvent(c(input$nudge_right_2), {
    delta_t = input$delta_t_3
    
    switch(
      input$active_line_2, 
      "C Start" = regions$con_start <- regions$con_start + delta_t,
      "C End" = regions$con_end <- regions$con_end + delta_t,
      "R Start" = regions$rel_start <- regions$rel_start + delta_t,
      "R End" = regions$rel_end <- regions$rel_end + delta_t,
      "EDP" = regions$edp <- regions$edp + delta_t,
      "Max dPdt" = regions$max_dpdt <- regions$max_dpdt + delta_t,
      "ESP" = regions$esp <- regions$esp + delta_t,  
      "Min dPdt" = regions$min_dpdt <- regions$min_dpdt + delta_t,  
      "Pinf" = regions$bsp <- regions$bsp + delta_t,  
      "BDP" = regions$bdp <- regions$bdp + delta_t, 
      "d2Pdt2" = regions$dpdt2_1 <- regions$dpdt2_1 + delta_t
    )
    
    tmp = sort(c(regions$con_start, regions$con_end))
    regions$con_start = tmp[1]
    regions$con_end = tmp[2]
    
    tmp = sort(c(regions$rel_start, regions$rel_end))
    regions$rel_start = tmp[1]
    regions$rel_end = tmp[2]
    
  })
  
  observeEvent(c(input$course_right_2), {
    delta_t = input$delta_t_3
    
    switch(
      input$active_line_2, 
      "C Start" = regions$con_start <- regions$con_start + 10*delta_t,
      "C End" = regions$con_end <- regions$con_end + 10*delta_t,
      "R Start" = regions$rel_start <- regions$rel_start + 10*delta_t,
      "R End" = regions$rel_end <- regions$rel_end + 10*delta_t,
      "EDP" = regions$edp <- regions$edp + 10*delta_t,
      "Max dPdt" = regions$max_dpdt <- regions$max_dpdt + 10*delta_t,
      "ESP" = regions$esp <- regions$esp + 10*delta_t,  
      "Min dPdt" = regions$min_dpdt <- regions$min_dpdt + 10*delta_t,  
      "Pinf" = regions$bsp <- regions$bsp + 10*delta_t,  
      "BDP" = regions$bdp <- regions$bdp + 10*delta_t, 
      "d2Pdt2" = regions$dpdt2_1 <- regions$dpdt2_1 + 10*delta_t
    )
    
    tmp = sort(c(regions$con_start, regions$con_end))
    regions$con_start = tmp[1]
    regions$con_end = tmp[2]
    
    tmp = sort(c(regions$rel_start, regions$rel_end))
    regions$rel_start = tmp[1]
    regions$rel_end = tmp[2]
    
  })
  
  
  
  #### beat_dpdt ####
  
  beat_dpdt = reactive({
    
    req(rv$avg_beat)
    beat = rv$avg_beat
    delta_t = input$delta_t_3
    ## corner frequency for analysis
    fc_sb = input$fc_sb
    
    #beat$dpdt = c(diff(beat$pressure) / diff(beat$time), NA)
    
    beat = beat %>% 
      drop_na() %>% 
      mutate(time_sec = time, 
             x = time,
             y = pressure,
             RVP = pressure,
             dpdt = c(diff(pressure)/diff(time),NA)) 
    
    
    

    
    #### Condition the digitized data
    single_beat = beat
    
    sb_sampling = (1/delta_t)/2
    bf = butter(4,fc_sb/sb_sampling, type = 'low')
    
    single_beat = single_beat %>% 
      mutate(y_filter = filtfilt(bf, single_beat$y))
    
    single_beat = single_beat %>% 
      mutate(dpdt = c(diff(y_filter)/delta_t, NA), 
             dpdt2 = c(diff(dpdt)/delta_t, NA), 
             dpdt3 = c(diff(dpdt2)/delta_t, NA))
    
    
    beat = single_beat
    
    beat
  })
  
  ### store boundaries for single-beat #####
  regions = reactiveValues(
    con_start = NULL, 
    con_end = NULL, 
    rel_start = NULL, 
    rel_end = NULL,
    bsp = NULL, 
    esp = NULL 
    
    
    # dpdt = list(
    #   con_end = NULL,
    #   rel_start = NULL
    # ),
    # dpdt2 = list(
    #   bsp = NULL,
    #   esp = NULL,
    #   rel_end = NULL
    # ),
    # dpdt3 = list(
    #   con_start = NULL
    # )
  )
  
  output$metric_panel = renderUI({
    
    req(
      regions$edp,
      regions$max_dpdt,
      regions$min_dpdt,
      regions$esp
    )
    metrics = list(
      "Pmax (IsoMax)" = regions$Pmax,
      "Pmax (2nd dP/dt)" = regions$Pmax_2nd,
      "Pmax (Piecewise)" = regions$Pmax_piecewise,
      "Max RVP" = regions$max_RVP, 
      "RV ESP" = regions$RV_ESP,
      "RV EDP" = regions$RV_EDP, 
      "Pinf" = regions$Pinf,
      "max dP/dt" = regions$max_dpdt_value,
      "min dP/dt" = regions$min_dpdt_value,
      "AsyI" = regions$AsyI
    )
    
    tagList(
      lapply(names(metrics), function(nm) {
        div(
          style = "
            display:flex;
            justify-content:space-between;
            padding:0px 0;
            line-height:1.0;
            ",
          span(nm),
          strong(
            ifelse(
              is.na(metrics[[nm]]),
              "--",
              sprintf("%.1f", metrics[[nm]])
            )
          )
        )
      })
    )
  })
  
  fit_regions = reactive({
    list(
      c_start = regions$con_start, 
      c_end = regions$con_end, 
      r_start = regions$rel_start, 
      r_end = regions$rel_end
    )
  }) %>% 
    debounce(750)
  
  ### Auto-detect regions from single-beat ####
  observeEvent(rv$avg_beat,{
    beat = beat_dpdt()
    
    req(nrow(beat) > 20)
    
    dpdt = beat$dpdt
    
    fraction_waveform = round(dim(beat)[1]/5, 0)
    
    #### Analyze waveforms for indices
    dpdt_index = c(which.max(beat$dpdt), which.min(beat$dpdt))
    
    if ( dpdt_index[1] == 1) {
      dpdt_index[1] = 10 + which.max(beat$dpdt[10:dim(beat)[1]])-1
    }
    
    beat_fraction = dpdt_index[1]+fraction_waveform
    if ( beat_fraction > dpdt_index[1]) {
      dpdt_index[2] = beat_fraction + which.min(beat$dpdt[beat_fraction:dim(beat)[1]])-1
    }
    
    if ( dpdt_index[2] == dim(beat)[1]-1) {
      dpdt_index[2] = dpdt_index[1] + which.min(beat$dpdt[dpdt_index[1]:(dim(beat)[1]-10)])-1
    }
    
    
    ##### max and min from dP2/dt2
    max_peaks = findpeaks(beat$dpdt2)[,2]
    min_peaks = findpeaks(-beat$dpdt2)[,2]
    dpdt2_index = c(rev(max_peaks[which(max_peaks < dpdt_index[1])])[1], ## max dP2/dt2 before max dP/dt
                    min_peaks[which(min_peaks > dpdt_index[1])][1], ## min dP2/dt2 after max dP/dt
                    rev(min_peaks[which(min_peaks < dpdt_index[2])])[1], ## min dP2/dt2 before min dP/dt
                    max_peaks[which(max_peaks > dpdt_index[2])][1]) ## min dP2/dt2 before min dP/dt
    
    
    #### max peak in dP3/dt3 before the first dp2/dt2 index
    max_peaks_3 = findpeaks(beat$dpdt3)[,2]
    dpdt3_index = c(rev(max_peaks_3[which(max_peaks_3 < dpdt2_index[1])])[1]) ## max dP3/dt3 before first dP2/dt2 index
    
    fit_index = c(dpdt3_index,dpdt_index[1], dpdt_index[2], dpdt2_index[4])
    
    
    # imax = which.max(dpdt)
    # imin = which.min(dpdt)
    
    # con_start = max(which(dpdt[1:imax] < 0.1 * dpdt[imax] & dpdt[1:imax] != 0))
    # con_end = imax
    # 
    # rel_start = imin
    # rel_end = imin + which(dpdt[imin:length(dpdt)]> 0.1 * dpdt[imin] & dpdt[imin:length(dpdt)] != 0)[1]
    
    con_start = fit_index[1]
    con_end = fit_index[2]
    rel_start = fit_index[3]
    rel_end = fit_index[4]
      
    regions$edp = beat$time[con_start]
    regions$max_dpdt = beat$time[con_end]
    regions$dpdt2_1 = beat$time[dpdt2_index[1]]
    regions$bsp = beat$time[dpdt2_index[2]]
    regions$esp = beat$time[dpdt2_index[3]]
    regions$bdp = beat$time[dpdt2_index[4]]
    regions$min_dpdt = beat$time[rel_start]
    regions$con_start = beat$time[con_start]
    regions$con_end = beat$time[con_end]
    
    regions$rel_start = beat$time[rel_start]
    regions$rel_end = beat$time[rel_end]
    
    ### set default/reset values
    regions$edp_reset = beat$time[con_start]
    regions$max_dpdt_reset = beat$time[con_end]
    
    regions$bsp_reset = beat$time[dpdt2_index[2]]
    regions$esp_reset = beat$time[dpdt2_index[3]]
    regions$bdp_reset = beat$time[dpdt2_index[4]]
    regions$min_dpdt_reset = beat$time[rel_start]
    regions$con_start_reset = beat$time[con_start]
    regions$con_end_reset = beat$time[con_end]
    
    regions$rel_start_reset = beat$time[rel_start]
    regions$rel_end_reset = beat$time[rel_end]
    
    # regions$dpdt$con_end = beat$time[con_end]
    # regions$dpdt$rel_start = beat$time[rel_start]
    # regions$dpdt2$bsp = beat$time[dpdt2_index[2]]
    # regions$dpdt2$esp = beat$time[dpdt2_index[3]]
    # regions$dpdt2$rel_end = beat$time[rel_end]
    # regions$dpdt3$con_start = beat$time[con_start]
    
  })
  
  observeEvent(input$reset_regions, {
    req(regions)

    regions$con_start = regions$con_start_reset
    regions$con_end = regions$con_end_reset
    regions$rel_start =  regions$rel_start_reset
    regions$rel_end = regions$rel_end_reset
    regions$edp = regions$edp_reset
    regions$max_dpdt = regions$max_dpdt_reset
    regions$bsp = regions$bsp_reset
    regions$esp = regions$esp_reset
    regions$bdp = regions$bdp_reset
    regions$min_dpdt = regions$min_dpdt_reset

  })
  
  
  detection <- reactive({
    req(input$file)
    req(data_in())
    
    detect_beats(
      data_in()$time,
      data_in()$pressure,
      fc = input$fc,
      # delta_t = data_in()$time[2] - data_in()$time[1]
      delta_t = input$delta_t_3
      # smooth_n = input$smooth,
      # peak_thresh = input$peak,
      # foot_frac = input$frac
    )
  })
  
  beat_table <- reactiveVal(NULL)
  
  observe({
    
    req(detection())
    
    det <- detection()
    df <- data_in()
    
    onset_times <- df$time[det$foot_idx]
    
    if (length(onset_times) < 2)
      return()
    
    tbl <- data.frame(
      Beat = seq_len(length(onset_times) - 1),
      Duration = round(diff(onset_times),3),
      # Marked = FALSE,
      StartTime = onset_times[-length(onset_times)],
      EndTime = onset_times[-1],
      StartPressure = det$pressure[
        det$foot_idx[-length(det$foot_idx)]
      ]
    )
    
    old <- beat_table()
    
    if (!is.null(old) &&
        nrow(old) == nrow(tbl)) {
      
      tbl$Marked <- old$Marked
    }
    
    beat_table(tbl)
    
  })
  
  output$rv_function_table_methods <- renderTable({
    req(regions$EesEa)
    
    data.frame(
      Metric = c(
        "Pmax",
        "Ees/Ea",
        "RVEF, % (cath)"
      ),
      
      `RV IsoMax` = c(
        regions$Pmax,
        regions$Pmax/regions$RV_ESP - 1,
        (1-regions$RV_ESP/regions$Pmax)*100
      ),
      
      `2nd Deriv` = c(
        regions$Pmax_2nd,
        regions$Pmax_2nd/regions$RV_ESP - 1,
        (1-regions$RV_ESP/regions$Pmax_2nd)*100
      ),
      
      `Piecewise` = c(
        regions$Pmax_piecewise,
        regions$Pmax_piecewise/regions$RV_ESP - 1,
        (1-regions$RV_ESP/regions$Pmax_piecewise)*100
      ),
      
      check.names = FALSE
    )
    
  },
  digits = 1,
  rownames = FALSE)
  
  
  output$rv_function_table <- renderTable({
    req(regions$EesEa)
    Pmax_isomax = regions$Pmax
    Pmax_2nd = regions$Pmax_2nd
    Pmax_piecewise = regions$Pmax_piecewise
    
    if (input$Pmax_PV == "RV IsoMax") {
      Pmax <- Pmax_isomax
      sb_method = "RV IsoMax"
    } else if (input$Pmax_PV == "2nd Deriv"){
      Pmax <- Pmax_2nd
      sb_method = "2nd Deriv"
      
    } else {
      Pmax <- Pmax_piecewise
      sb_method = "Piecewise"
    }
    
    df = data.frame(
      Metric = c(
        "Method", 
        "Ees",
        "Ea",
        "ESV (mL)",
        "EDV (mL)",
        "RVEF (%)",
        "Eed",
        "Alpha",
        "Beta"
      ),
      
      Pressure = c(
        sb_method,
        "",
        "",
        "",
        "",
        "",
        "",
        "",
        ""
      ),
      
      `Stroke Vol` = c(
        NA,
        if (is.null(regions$Ees)) NA else regions$Ees,
        if (is.null(regions$Ea)) NA else regions$Ea,
        if (is.null(regions$ESV_cath)) NA else regions$ESV_cath,
        if (is.null(regions$EDV_cath)) NA else regions$EDV_cath,
        if (is.null(regions$EDV_cath)) NA else ((regions$EDV_cath - regions$ESV_cath)/regions$EDV_cath)*100,
        if (is.null(regions$Eed_cath)) NA else regions$Eed_cath,
        if (is.null(regions$alpha_cath)) NA else regions$alpha_cath,
        if (is.null(regions$beta_cath)) NA else regions$beta_cath
      ),
      
      Imaging = c(
        NA,
        if (is.null(regions$Ees)) NA else regions$Ees,
        if (is.null(regions$Ea)) NA else regions$Ea,
        if (is.null(regions$ESV_imag)) NA else regions$ESV_imag,
        if (is.null(input$EDV)) NA else input$EDV,
        if (is.na(input$EDV)) NA else ((input$EDV - regions$ESV_imag)/input$EDV)*100,
        if (is.null(regions$Eed_vol)) NA else regions$Eed_vol,
        if (is.null(regions$alpha_imag)) NA else regions$alpha_imag,
        if (is.null(regions$beta_imag)) NA else regions$beta_imag
      ),
      
      check.names = FALSE
    )
    df
    
  },
  digits = 3,
  rownames = FALSE)
  

  

  
  #============TABLE===========================================
  
  output$beatTable <- renderDT({
    
    req(beat_table())
    
    datatable(
      beat_table(),
      rownames = FALSE,
      selection = "multiple",
      options = list(
        dom = 't',
        pageLength = 100,
        scrollX = TRUE
      )
    )
    
  })
  
  #----PRESSURE + dP/dt PLOTS for multi-beat selection ####---
  
  output$pressurePlot <- renderPlot({
    pressurePlot_obj()
  },
  
  height = function() {
    input$mainPlotHeight
  })
  
  pressurePlot_obj = reactive({
      req(beat_table())
      req(data_in())
      det <- tryCatch(
        
        detection(),
        
        error = function(e) {
          
          showNotification(
            paste(
              "Beat detection failed:",
              e$message
            ),
            type = "error",
            duration = NULL
          )
          
          NULL
          
        }
        
      )
      
      req(!is.null(det))
      df <- data_in()
      tbl <- beat_table()
      delta_t = input$delta_t_3
      
      selected_rows <- input$beatTable_rows_selected
      
      selected_boxes <- data.frame()
      
      if (length(selected_rows) > 0) {
        
        selected_boxes <- tbl[
          selected_rows,
          c("StartTime", "EndTime")
        ]
      }
      
      marked_boxes <- tbl[tbl$Marked, c("StartTime", "EndTime")]
      
      onset_pts <- data.frame(
        Time = df$time[det$foot_idx],
        Pressure = det$pressure[det$foot_idx],
        dPdt = det$dpdt[det$foot_idx]
      )
      
      p1 <- ggplot(
        data.frame(
          # time = df$time,
          time = seq(0,(length(det$pressure)-1))*delta_t,
          pressure = det$pressure
        ),
        aes(time, pressure)
      )
      
      # if (nrow(marked_boxes) > 0) {
      #   p1 <- p1 +
      #     geom_rect(
      #       data = marked_boxes,
      #       aes(
      #         xmin = StartTime,
      #         xmax = EndTime,
      #         ymin = -Inf,
      #         ymax = Inf
      #       ),
      #       inherit.aes = FALSE,
      #       fill = "forestgreen",
      #       alpha = input$boxAlpha
      #     )
      # }
      
      if (nrow(selected_boxes) > 0) {
        p1 <- p1 +
          geom_rect(
            data = selected_boxes,
            aes(
              xmin = StartTime,
              xmax = EndTime,
              ymin = -Inf,
              ymax = Inf
            ),
            inherit.aes = FALSE,
            fill = "dodgerblue",
            alpha = input$boxAlpha
          )
      }
      
      p1 <- p1 +
        geom_line(linewidth = input$lineWidth)+
        geom_label(data= onset_pts, 
                   mapping = aes(x = Time,
                                 y = Pressure), label = c(paste0("B", c(1:(dim(onset_pts)[1])) )), #":", round(beat_start_plot$time, 1) )),  
                   nudge_y = 1.2*max(det$pressure)-onset_pts$Pressure,
                   hjust = c(0), vjust = c(1))
      
      if (input$showPoints) {
        p1 <- p1  +
          geom_point(data = onset_pts, aes(Time, Pressure), colour = "red", size = input$pointSize ) +
        geom_vline(data = onset_pts, aes(xintercept = Time), color = "gray40", linetype = "dashed")
      }
      
      p1 <- p1 +
        theme_bw() +
        labs( x = NULL, y = "RVP (mmHg)" )
      
      #### dpdt figure
      p2 <- ggplot(
        data.frame(
          # time = df$time,
          time = seq(0,(length(det$pressure)-1))*delta_t,
          dpdt = det$dpdt
        ),
        aes(time, dpdt)
      )
      
      # if (nrow(marked_boxes) > 0) {
      #   p2 <- p2 +
      #     geom_rect(
      #       data = marked_boxes,
      #       aes(
      #         xmin = StartTime,
      #         xmax = EndTime,
      #         ymin = -Inf,
      #         ymax = Inf
      #       ),
      #       inherit.aes = FALSE,
      #       fill = "forestgreen",
      #       alpha = input$boxAlpha
      #     )
      # }
      
      if (nrow(selected_boxes) > 0) {
        p2 <- p2 +
          geom_rect(
            data = selected_boxes,
            aes(
              xmin = StartTime,
              xmax = EndTime,
              ymin = -Inf,
              ymax = Inf
            ),
            inherit.aes = FALSE,
            fill = "dodgerblue",
            alpha = input$boxAlpha
          )
      }
      
      p2 <- p2 +
        geom_line(linewidth = input$lineWidth )
      
      if (input$showPoints) {
        p2 <- p2 +
          geom_point(data = onset_pts, aes(Time, dPdt), colour = "red", size = input$pointSize)+
          geom_vline(data = onset_pts, aes(xintercept = Time), color = "gray40", linetype = "dashed")
      }
      
      p2 <- p2 +
        theme_bw() +
        labs(
          x = "Time",
          y = "dP/dt"
        )+
        labs(caption = paste("RV IsoMax, Analysis: Vanderpool Lab, Created: ", 
                             Sys.Date(), sep = ""))
      
      #p1 / p2
      plot_grid( p1, p2,  ncol = 1, align = 'hv', rel_heights = c(0.7, 0.3))
      
    }
    
  )
  
  #-----OVERLAY PLOT for single-beat selection ####------------
  
  output$overlayPlot <- renderPlot({
    overlayPlot_obj()
  },
  
  height = function() {
    input$overlayPlotHeight
  })
  
  overlayPlot_obj = reactive({
      
      req(beat_table())
      
      tbl <- beat_table()
      det <- tryCatch(
        detection(),
        error = function(e) NULL
      )
      
      req(!is.null(det))
      df <- data_in()
      delta_t = input$delta_t_3
      
      # rows <- if(input$overlayMarked) {
      #   which(tbl$Marked)
      # } else {
      #   input$beatTable_rows_selected
      # }
      rows = input$beatTable_rows_selected
      rows = sort(rows)
      
      validate(
        need(
          length(rows) > 0,
          "Select at least 1 beat."
        )
      )
      
      #overlay_df <- data.frame()
      
      max_beat_length = max(tbl$Duration)
      overlay_df = data.frame(
                time = seq(0, max_beat_length, delta_t)
                )
      tbl$NA_padding = (max_beat_length - tbl$Duration)/delta_t
      n_beats = length(rows)
      n_loops = 1:(n_beats)
      
      trace_subset = data.frame(
        # time = df$time,
        time = seq(0,(length(det$pressure)-1))*delta_t,
        pressure = det$pressure
      )
      
      for(ind_index in n_loops) {
        i = rows[ind_index]
        beat_range = trace_subset$time >= tbl$StartTime[i] & trace_subset$time <= tbl$EndTime[i]
        seg <- trace_subset[beat_range, ]
        
        if(nrow(seg) < 5)
          next
        
        # norm_time <- seq(
        #   0,
        #   1,
        #   length.out = 200
        # )
        # 
        # interp_pressure <- approx(
        #   x = (seg$time - min(seg$time)) /
        #     (max(seg$time) - min(seg$time)),
        #   y = seg$pressure,
        #   xout = norm_time
        # )$y

        NA_padding = length(overlay_df$time)-length(seg$pressure)
        overlay_df[,ind_index+1] = c(seg$pressure, rep(NA, NA_padding))
        # overlay_df <- rbind(
        #   overlay_df,
        #   data.frame(
        #     Beat = paste0("Beat ", tbl$Beat[i]),
        #     CyclePercent = norm_time * 100,
        #     Pressure = interp_pressure
        #   )
        # )
        
        
      }
      
      
      names(overlay_df) = c("time", paste0("b", sprintf("%02d", rows)))
      
      validate(
        need(
          nrow(overlay_df) > 0,
          "No valid beats available."
        )
      )
      
      overlay_df$RVP = rowMeans(overlay_df %>% select(-time), na.rm = TRUE)
      rv$overlay_df = overlay_df
      rv$avg_beat = overlay_df %>% 
        select(time, 
               pressure = RVP) %>% drop_na()
      
      cols = toupper(magma(n_beats+7))
      
      max_plot_time = max(overlay_df$time[!is.na(overlay_df$RVP)])
      
      
      p <- ggplot()
      
      #------------Individual beats ####------------
      
      p <- p +
        geom_line(
          data = overlay_df %>% 
            select(-RVP) %>%
            pivot_longer(-time, names_to = "beat", values_to = "Val") %>% drop_na(),
          aes(
            time,
            Val,
            colour = beat,
            group = beat
          ),
          linewidth = input$lineWidth,
          alpha = 0.6
        )
      
      # p = overlay_df %>% 
      #   select(-RVP) %>%
      #   pivot_longer(-time, names_to = "beat", values_to = "Val") %>% 
      #   ggplot(aes(x = time, y = Val, color = beat, group = beat)) +
      #   #geom_line()+
      #   geom_point()
      
      
      
      #----------Mean ± SD------------------
      
      if(input$showMeanSD) {
        
        mean_df <- overlay_df %>% 
          select(-RVP) %>%
          pivot_longer(-time, names_to = "beat", values_to = "Val") %>%
          group_by(time) %>%
          summarise(
            Mean = mean(Val, na.rm = TRUE),
            SD = sd(Val, na.rm = TRUE),
            .groups = "drop"
          )
        
        p <- p +
          
          geom_ribbon(
            data = mean_df,
            aes(
              x = time,
              ymin = Mean - SD,
              ymax = Mean + SD
            ),
            fill = "black",
            alpha = 0.15,
            inherit.aes = FALSE
          ) +
          
          geom_line(
            data = mean_df,
            aes(
              time,
              Mean
            ),
            colour = "black",
            linewidth = 2
          )
      }
      
      p +
        theme_bw() +
        labs(
          title = "Beat Overlay",
          subtitle = paste(
            length(rows),
            "beats"
          ),
          x = "Time",
          y = "Pressure"
        )+
        xlim(c(0, max_plot_time))+
        scale_color_manual(values = c(cols, "black"))+
        labs(caption = paste("RV IsoMax, Analysis: Vanderpool Lab, Created: ", 
                             Sys.Date(), sep = ""))
    })
  
  #---- Plotly dpdt plot for RV IsoMax ####-----------
  
  output$dpdt_plot <- renderPlotly({
    dpdt_plot_obj()
  })
    
  dpdt_plot_obj = reactive({    
    beat <- beat_dpdt()
    
    ymin = min(beat$dpdt, na.rm = TRUE)
    ymax = max(beat$dpdt, na.rm = TRUE)
    
    # req(regions$con_start, 
    #     regions$con_end, 
    #     regions$rel_start, 
    #     regions$rel_end)
    req(regions$con_end, 
        regions$rel_start, 
        regions$max_dpdt, 
        regions$min_dpdt, 
        regions$edp, 
        regions$esp
        # regions$rel_start, 
        # regions$rel_end
        )
    
    df_plot = data.frame(
      time = beat$time, 
      dpdt = (beat$dpdt/max(abs(beat$dpdt), na.rm = TRUE))+4,  
      dpdt2 = (beat$dpdt2/max(abs(beat$dpdt2), na.rm = TRUE))+2,  
      dpdt3 = (beat$dpdt3/max(abs(beat$dpdt3), na.rm = TRUE))+0 
    )
    
    ymin = -2
    ymax = 5
    
    # freezeReactiveValue(input, "contraction_start")
    # updateNumericInput(session, "contraction_start", value = regions$con_start)
    # freezeReactiveValue(input, "contraction_end")
    # updateNumericInput(session, "contraction_end", value = regions$con_end)
    # freezeReactiveValue(input, "relax_start")
    # updateNumericInput(session, "relax_start", value = regions$rel_start)
    # freezeReactiveValue(input, "relax_end")
    # updateNumericInput(session, "relax_end", value = regions$rel_end)
    
    # p = plot_ly(
    #   beat,
    #   x = ~time,
    #   y = ~dpdt,
    #   type = "scatter",
    #   mode = "lines", 
    #   source = "dpdt", 
    #   name = "dP/dt",
    #   line = list(color = "black", width = 3)
    # )
    
    p = plot_ly(source = "dpdt")%>% 

      add_segments(x = regions$max_dpdt, xend = regions$max_dpdt,
                     y = ymin*1.2, yend = ymax*1.1, 
                    name = "max dP/dt",
                     line = list(color = cols[3], width = 2, dash = "dash")
      ) %>% 
      add_segments(x = regions$min_dpdt, xend = regions$min_dpdt,
                    y = ymin*1.2, yend = ymax*1.1, 
                   name = "min dP/dt",
                    line = list(color = cols[3], width = 2, dash = "dash")
      ) %>%
      add_segments(x = regions$edp, xend = regions$edp,
                   y = ymin*1.2, yend = ymax*1.1, 
                   name = "EDP",
                   line = list(color = cols[12], width = 2, dash = "dash")
      ) %>%
      add_segments(x = regions$esp, xend = regions$esp,
                   y = ymin*1.2, yend = ymax*1.1, 
                   name = "ESP",
                   line = list(color = cols[8], width = 2, dash = "dash")
      ) %>%
      add_segments(x = regions$bsp, xend = regions$bsp,
                   y = ymin*1.2, yend = ymax*1.1, 
                   name = "Pinf",
                   line = list(color = cols[8], width = 2, dash = "dash")
      ) %>%
      add_segments(x = regions$dpdt2_1, xend = regions$dpdt2_1,
                   y = ymin*1.2, yend = ymax*1.1, 
                   name = "d2Pdt2",
                   line = list(color = "#D3D3D3", width = 2, dash = "dash")
      ) %>%
      add_segments(x = regions$bdp, xend = regions$bdp,
                   y = ymin*1.2, yend = ymax*1.1, 
                   name = "BDP",
                   line = list(color = "#D3D3D3", width = 2, dash = "dash")
      ) %>%
      add_lines(data = df_plot, x = ~time, y = ~dpdt,
                name = "dP/dt", line = list(color = cols[1])) %>% 
      add_lines(data = df_plot, x = ~time, y = ~dpdt2,
                name = "d2P/dt2", line = list(color = cols[6])) %>% 
      add_lines(data = df_plot, x = ~time, y = ~dpdt3,
                name = "d3P/dt3", line = list(color = cols[12])) %>%
      
      layout(
        
        #dragmode = "pan",
        
        #editable = TRUE,
        legend = list(
          x = 0.99, 
          y = 0.15, 
          xanchor = "right", 
          yanchor = "middle", 
          bgcolor = "rgba(255, 255, 255, 0.7)"
        ),
        
        xaxis = list(title = ""), 
        margin = list(
          l = 10, 
          r = 10, 
          t = 10, 
          b = 10
        ),
        
        yaxis = list(
          title = "", 
          tickvals = c(0, 2, 4), 
          ticktext = c("d3P/dt3", "d2P/dt2", "dP/dt")
        ),
        
        shapes = list(
          
          # #Contraction shading
          # list(
          #   type = "rect", 
          #   x0 = regions$con_start, 
          #   x1 = regions$con_end, 
          #   y0 = ymin, 
          #   y1 = ymax, 
          #   fillcolor = "rgba(0,0,255,0.15)",
          #   line = list(width = 0)
          # ),
          # 
          # ## relaxation shading
          # list(
          #   type = "rect", 
          #   x0 = regions$rel_start, 
          #   x1 = regions$rel_end, 
          #   y0 = ymin, 
          #   y1 = ymax, 
          #   fillcolor = "rgba(255,0,0,0.15)",
          #   line = list(width = 0)
          # ),
          
          ## Contraction start line
          list(
            type = "line",
            x0 = regions$con_start,
            x1 = regions$con_start,
            y0 = ymin,
            y1 = ymax,
            line = list(color = "#87CEFA", width = 4)
          ),
          
          ## Contraction end line
          list(
            type = "line",
            x0 = regions$con_end,
            x1 = regions$con_end,
            y0 = ymin,
            y1 = ymax,
            line = list(color = "#87CEFA", width = 4)
          ),
          
          ## relaxation start line
          list(
            type = "line",
            x0 = regions$rel_start,
            x1 = regions$rel_start,
            y0 = ymin,
            y1 = ymax,
            line = list(color = "#6ea2c2", width = 4)
          ) ,
          
          ## Relaxation end line
          list(
            type = "line",
            x0 = regions$rel_end,
            x1 = regions$rel_end,
            y0 = ymin,
            y1 = ymax,
            line = list(color = "#6ea2c2", width = 4)
          ) 

          
        )
      ) %>% 
      config(
        edits = list(
          shapePosition = TRUE
        )
      ) 
    
    event_register(
      p, 
      "plotly_relayout"
    )
    
  })
  
  #### dpdt plot for saving #####
  dpdt_plot_ggplot_obj = reactive({    
    beat <- beat_dpdt()
    
    ymin = min(beat$dpdt, na.rm = TRUE)
    ymax = max(beat$dpdt, na.rm = TRUE)
    
    req(regions$con_end, 
        regions$rel_start, 
        regions$max_dpdt, 
        regions$min_dpdt, 
        regions$edp, 
        regions$esp
    )
    
    df_plot = data.frame(
      time = beat$time, 
      dpdt = (beat$dpdt/max(abs(beat$dpdt), na.rm = TRUE))+4,  
      dpdt2 = (beat$dpdt2/max(abs(beat$dpdt2), na.rm = TRUE))+2,  
      dpdt3 = (beat$dpdt3/max(abs(beat$dpdt3), na.rm = TRUE))+0 
    )
    
    ymin = -2
    ymax = 5
    

    
    p = ggplot(df_plot, aes(x = time)) + 
      geom_line(aes(y = dpdt, color = "dP/dt"), linewidth = 0.8) +
      geom_line(aes(y = dpdt2, color = "d2P/dt2"), linewidth = 0.8) + 
      geom_line(aes(y = dpdt3, color = "d3P/dt3"), linewidth = 0.8) + 
      geom_vline(xintercept = regions$max_dpdt, color = cols[3], linetype = "dashed", linewidth = 0.8) + 
      geom_vline(xintercept = regions$min_dpdt, color = cols[3], linetype = "dashed", linewidth = 0.8) + 
      geom_vline(xintercept = regions$esp, color = cols[8], linetype = "dashed", linewidth = 0.8) + 
      geom_vline(xintercept = regions$bsp, color = cols[8], linetype = "dashed", linewidth = 0.8) + 
      geom_vline(xintercept = regions$dpdt2_1, color = "#D3D3D3", linetype = "dashed", linewidth = 0.8) + 
      geom_vline(xintercept = regions$bdp, color = "#D3D3D3", linetype = "dashed", linewidth = 0.8) + 
      geom_vline(xintercept = regions$con_start, color = "#87CEFA", linewidth = 1.5) + 
      geom_vline(xintercept = regions$con_end, color = "#87CEFA",  linewidth = 1.5) +
      geom_vline(xintercept = regions$rel_start, color = "#6ea2c2",  linewidth = 1.5) +
      geom_vline(xintercept = regions$rel_end, color = "#6ea2c2",  linewidth = 1.5) +
      scale_color_manual(values = c("dP/dt" = cols[1], 
                                    "d2P/dt2" = cols[6], 
                                    "d3P/dt3" = cols[12])) + 
      scale_y_continuous(breaks = c(0, 2, 4), 
                         labels = c("d3P/dt3", "d2P/dt2", "dP/dt")) + 
      labs(x = NULL, y = NULL, color = NULL)+ 
      theme_minimal()+ 
      theme(
        legend.position = c(0.99, 0.15), 
        legend.justification = c(1, 0.5), 
        plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
      )
      
      p
    
  })
  

  ## capture drag events 
  observeEvent(
    event_data("plotly_relayout", source = "dpdt"),
    {
      
      ev <- event_data("plotly_relayout", source = "dpdt")
      
      ## dpdt shape indices: 
      ## 0 c_start line
      ## 1 c_end line
      ## 2 r_start line
      ## 3 r_end line
      
      if ("shapes[0].x0" %in% names(ev)) {
        regions$con_start <- ev[["shapes[0].x0"]]
      }
      
      if ("shapes[1].x0" %in% names(ev)) {
        regions$con_end <- ev[["shapes[1].x0"]]
      }
      
      if ("shapes[2].x0" %in% names(ev)) {
        regions$rel_start <- ev[["shapes[2].x0"]]
      }


      if ("shapes[3].x0" %in% names(ev)) {
        regions$rel_end <- ev[["shapes[3].x0"]]
      }
      
      tmp = sort(c(regions$con_start, regions$con_end))
      regions$con_start = tmp[1]
      regions$con_end = tmp[2]

      tmp = sort(c(regions$rel_start, regions$rel_end))
      regions$rel_start = tmp[1]
      regions$rel_end = tmp[2]
      
    }
  )
  
  
  
  ### other "static" plots based on changes in plotly #####
  output$pressure_static <- renderPlot({
    pressure_static_plot()
      
  })
    
  pressure_static_plot = reactive({
    
    beat <- beat_dpdt()
    
    req(
      regions$con_start,
      regions$con_end,
      regions$rel_start,
      regions$rel_end,
      regions$edp,
      regions$max_dpdt,
      regions$min_dpdt,
      regions$esp
    )
    cols = toupper(magma(22))
    delta_t = input$delta_t_3
    
    fit_region_sb = fit_regions()
    
    label_index = c(which.min(abs(beat$time - regions$edp)), 
                    which.min(abs(beat$time - regions$bsp)), 
                    which.min(abs(beat$time - regions$esp)))
    
    fit_index = c(which.min(abs(beat$time - fit_region_sb$c_start)), 
                  which.min(abs(beat$time - fit_region_sb$c_end)), 
                  which.min(abs(beat$time - fit_region_sb$r_start)), 
                  which.min(abs(beat$time - fit_region_sb$r_end)))
    
    fit_index_2nd = c(which.min(abs(beat$time - regions$dpdt2_1)), 
                  which.min(abs(beat$time - regions$bsp)), 
                  which.min(abs(beat$time - regions$esp)), 
                  which.min(abs(beat$time - regions$bdp)))
    
    dpdt_index = c(which.min(abs(beat$time - regions$max_dpdt)), 
                   which.min(abs(beat$time - regions$min_dpdt)))
    
    
    regions$max_RVP <- round(max(beat$y_filter), 1)
    regions$RV_EDP = round(beat$y_filter[label_index[1]], 1)
    regions$Pinf = round(beat$y_filter[label_index[2]], 1)
    regions$RV_ESP = round(beat$y_filter[label_index[3]], 1)
    regions$max_dpdt_value = round(beat$dpdt[dpdt_index[1]], 1)
    regions$min_dpdt_value = round(beat$dpdt[dpdt_index[2]], 1)
    regions$AsyI = abs(regions$max_dpdt_value/regions$min_dpdt_value)
    
    dpdt_time = c(regions$max_dpdt, regions$min_dpdt)
    dpdt_press = c(beat$y_filter[dpdt_index[1]], beat$y_filter[dpdt_index[2]])
    dpdt_value = c(beat$dpdt[dpdt_index[1]], beat$dpdt[dpdt_index[2]])
    
    piecewise_fit = calc_pmax_piecewise(dpdt_time, dpdt_press, dpdt_value)
    
    regions$Pmax_piecewise = max(piecewise_fit[["data_piecewise"]][["y"]])
    
    
    
    P0 = ggplot(
      beat,
      aes(time, RVP)
    )+ 
      geom_hline(yintercept = 0) +
      geom_vline(xintercept = c(regions$max_dpdt, regions$min_dpdt), col = cols[3], linetype = "dashed")+  #dpdt points
      geom_vline(xintercept = c(regions$bsp, regions$esp, regions$bdp), col = cols[8], linetype = "dashed")+  ## dpdt2 points
      geom_vline(xintercept = regions$edp, col = cols[14], linetype = "dashed") + ## dpdt3 points
      geom_line(linewidth = 1) + 
      #geom_point(data = single_beat, 
      #           mapping = aes(x = x, y = y),  color = "red") + 
      geom_line(#data = single_beat, 
                mapping = aes(x = x, y = y_filter),  color = "black") + #cols[15]    
      
      
      # geom_line(data = data_piecewise, 
      #         mapping = aes(x = x, y = y),  color = "red") + #cols[15]
      # ggtitle(paste("Pmax estimate -", round(Pmax, 2), ", max RVP -", round(max_RVP, 2))) +
      # geom_line(data = single_beat_fit, 
      #           mapping = aes(x = x, 
      #                         y = y),  col = cols[11], linewidth = 2.5) + #shape = 8,
      geom_point(data = beat[c(fit_index[1]:fit_index[2]),],
                 mapping = aes(x = time,
                               y = y_filter), shape = 15, col = "lightskyblue", size = 2) + # , linewidth = 3
      geom_point(data = beat[c(fit_index[3]:fit_index[4]),],
                 mapping = aes(x = time,
                               y = y_filter), shape = 15, col = "#6ea2c2", size = 2) + # , linewidth = 3
      geom_point(data = beat[label_index,],
                 mapping = aes(x = x,
                               y = y), shape = 4, col = "gray10", size = 2, stroke = 3)+
      geom_label(data=beat[label_index,],
                 mapping = aes(x = time,
                               y = y_filter), label = c("RV EDP", "Pinf", "RV ESP"), 
                 hjust = c(1,0, 0), vjust = c(0, 1, 0)) +
      # geom_point(data = single_beat_fit[Pmax_index,], 
      #            mapping = aes(x = x, 
      #                          y = y), shape = 4, col = "gray10", size = 2, stroke = 3)+
      # geom_label(data= single_beat_fit[Pmax_index,], 
      #            mapping = aes(x = x, 
      #                          y = y), label = c("Pmax"), 
      #            hjust = c(1), vjust = c(1), fill = "thistle")
      theme_pubr()+ 
      theme(plot.margin = margin(2, 2, -5, 2))
    
    #P0
    
    P_left = ggplot(
        beat,
        aes(time, RVP)
      ) + 
      geom_hline(yintercept = 0) +
      geom_vline(xintercept = c(regions$max_dpdt, regions$min_dpdt), col = cols[3], linetype = "dashed")+ 
      geom_vline(xintercept = c(regions$bsp, regions$esp, regions$rel_end), col = cols[8], linetype = "dashed")+ 
      geom_vline(xintercept = regions$edp, col = cols[14], linetype = "dashed")+
      geom_line(linewidth = 1) + 
      #geom_point(data = single_beat, 
      #           mapping = aes(x = x, y = y),  color = "red") + 
      geom_line(data = beat, 
                mapping = aes(x = time, y = y_filter),  color = cols[1]) + 

      # geom_line(data = single_beat_fit, 
      #           mapping = aes(x = x, 
      #                         y = y),  col = cols[11], linewidth = 2.5) + #shape = 8,
      geom_point(data = beat[c(fit_index[1]:fit_index[2]),],
                 mapping = aes(x = time,
                               y = y_filter), shape = 15, col = "lightskyblue", size = 2) + # , linewidth = 3
      geom_point(data = beat[c(fit_index[3]:fit_index[4]),],
                 mapping = aes(x = time,
                               y = y_filter), shape = 15, col = "#6ea2c2", size = 2) + # , linewidth = 3
      xlim(regions$edp-0.05,regions$bsp+0.04)+
      ylim(regions$RV_EDP-10, regions$max_RVP+5)+
      ggtitle("Contraction") +
      labs(y = "")+
      theme_pubr()+
      theme(axis.title.x=element_blank(), 
            plot.margin = margin(-5, 2, 2, 2))#,,
    #axis.text.x=element_blank())#,
    #axis.ticks.x=element_blank())
    #P_left
    
    P_right = ggplot(
        beat,
        aes(time, RVP)
      ) + 
      geom_hline(yintercept = 0) +
      geom_vline(xintercept = c(regions$max_dpdt, regions$min_dpdt), col = cols[3], linetype = "dashed")+  #dpdt
      geom_vline(xintercept = c(regions$bsp, regions$esp, regions$bdp), col = cols[8], linetype = "dashed")+  #dpdt2
      geom_vline(xintercept = regions$edp, col = cols[14], linetype = "dashed")+ #dpdt3
      geom_line(linewidth = 1) + 
      #geom_point(data = single_beat, 
      #           mapping = aes(x = x, y = y),  color = "red") + 
      geom_line(data = beat, 
                mapping = aes(x = time, y = y_filter),  color = cols[1]) + 
      # geom_line(data = single_beat_fit, 
      #           mapping = aes(x = x, 
      #                         y = y),  col = cols[11], linewidth = 2.5) + #shape = 8,
      geom_point(data = beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),],
                 mapping = aes(x = time,
                               y = y_filter), shape = 15, col = "#6ea2c2", size = 2) + #  , linewidth = 3
      xlim(regions$esp-0.01,regions$bdp+0.1)+
      ylim(regions$RV_EDP-10, regions$max_RVP+5)+
      ggtitle("Relaxation") +
      #labs(y = "")+
      theme_pubr() +
      theme(axis.title =element_blank(), 
            plot.margin = margin(-5, 2, 2, 2))
    
    
    #### RVIsoMax non-linear fit to add to the figure ####
    fit_data = beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),]
    
    fit_data = fit_data %>% 
      mutate(x = time, 
             y = y_filter) %>% 
      select(x, y)
    
    T_0 = dim(beat)[1]*delta_t;
    a = 60
    b = 55
    c = 2*pi/(T_0)/(.8)
    d = -0.4*(2*pi)
    start_coeff = c(a, b, c, d)
    
    
    fit_results = RVIsoMax_results(data = fit_data, 
                                   T_0 = T_0, 
                                   start_coeff = start_coeff)
    
    fit_results
    if (fit_results$converged_result == TRUE) {
      a_fit = fit_results$coefficients['a',]
      b_fit = fit_results$coefficients['b',]
      c_fit = fit_results$coefficients['c',]
      d_fit = fit_results$coefficients['d',]
      
      output$a = renderText({round(a_fit, 2)})
      output$b = renderText({round(b_fit, 2)})
      output$c = renderText({round(c_fit, 2)})
      output$d = renderText({round(d_fit, 2)})
      
      regions$a = a_fit
      regions$b = b_fit
      regions$c = c_fit
      regions$d = d_fit
      
      
      x_fit = seq(beat$time[fit_index[1]-5], beat$time[fit_index[4]+5], delta_t)
      p_fit = a_fit+b_fit*sin(c_fit*x_fit+d_fit)
      
      Pmax = max(p_fit); 
      Pmax_index = which.max(p_fit)
      
      regions$Pmax = Pmax;
      
      max_RVP = max(beat$y_filter, na.rm = TRUE)
      single_beat_fit = data.frame(x = x_fit, 
                                   y = p_fit)
      
      P0 = P0 + 
        ggtitle(paste("Pmax estimate -", round(Pmax, 2), ", max RVP -", round(max_RVP, 2))) +
        geom_line(data = single_beat_fit,
                  mapping = aes(x = x,
                                y = y),  col = cols[11], linewidth = 2.5) + #shape = 8,
        geom_point(data = single_beat_fit[Pmax_index,],
                   mapping = aes(x = x,
                                 y = y), shape = 4, col = "gray10", size = 2, stroke = 3)+
        geom_point(data = beat[c(fit_index[1]:fit_index[2]),],
                   mapping = aes(x = time,
                                 y = y_filter), shape = 15, col = "lightskyblue", size = 2) + 
        geom_point(data = beat[c(fit_index[3]:fit_index[4]),],
                   mapping = aes(x = time,
                                 y = y_filter), shape = 15, col = "#6ea2c2", size = 2) + 
        geom_label(data= single_beat_fit[Pmax_index,],
                   mapping = aes(x = x,
                                 y = y), label = c("Pmax"),
                   hjust = c(1), vjust = c(1), fill = "thistle")
      
      P_left = P_left+ 
        geom_line(data = single_beat_fit,
                  mapping = aes(x = x,
                                y = y),  col = cols[11], linewidth = 2.5) + #shape = 8,
        geom_point(data = beat[c(fit_index[1]:fit_index[2]),],
                   mapping = aes(x = time,
                                 y = y_filter), shape = 15, col = "lightskyblue", size = 2) 
      
      P_right = P_right + 
       
        geom_line(data = single_beat_fit,
                  mapping = aes(x = x,
                                y = y),  col = cols[11], linewidth = 2.5) + #shape = 8,
        geom_point(data = beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),],
                   mapping = aes(x = time,
                                 y = y_filter), shape = 15, col = "#6ea2c2", size = 2)  
        
    } else {
      regions$Pmax = NA;
      P0 = P0 + 
        ggtitle(paste("max RVP -", round(regions$max_RVP, 2))) +
        annotate("label", x = 0,   
                 y = beat$y_filter[fit_index[2]], 
                 label = "Not Converged\n1. Adjust relaxation\n2. Adjust contraction", 
                 size = 4, hjust = 0, fill = "thistle",)
    }
    
    P0 = P0 +
      labs(caption = paste("RV IsoMax, Analysis: Vanderpool Lab, Created: ", 
                           Sys.Date(), sep = ""))
    
    #### 2nd derivative beat fits ####
    fit_data_2nd = beat[c(fit_index_2nd[1]:fit_index_2nd[2], fit_index_2nd[3]:fit_index_2nd[4]),]
    
    fit_data_2nd = fit_data_2nd %>% 
      mutate(x = time, 
             y = y_filter) %>% 
      select(x, y)
    
    T_0 = dim(beat)[1]*delta_t;
    a = 60
    b = 55
    c = 2*pi/(T_0)/(.8)
    d = -0.4*(2*pi)
    start_coeff = c(a, b, c, d)
    
    
    fit_results_2nd = RVIsoMax_results(data = fit_data_2nd, 
                                       T_0 = T_0, 
                                       start_coeff = start_coeff)
    
    fit_results_2nd
    if (fit_results_2nd$converged_result == TRUE) {
      a_fit_2nd = fit_results_2nd$coefficients['a',]
      b_fit_2nd = fit_results_2nd$coefficients['b',]
      c_fit_2nd = fit_results_2nd$coefficients['c',]
      d_fit_2nd = fit_results_2nd$coefficients['d',]
      
      regions$a_2nd = a_fit_2nd
      regions$b_2nd = b_fit_2nd
      regions$c_2nd = c_fit_2nd
      regions$d_2nd = d_fit_2nd
      

      x_fit_2nd = seq(beat$time[fit_index_2nd[1]-5], beat$time[fit_index_2nd[4]+5], delta_t)
      p_fit_2nd = a_fit_2nd+b_fit_2nd*sin(c_fit_2nd*x_fit_2nd+d_fit_2nd)

      Pmax_2nd = max(p_fit_2nd);
      Pmax_index_2nd = which.max(p_fit_2nd)

      regions$Pmax_2nd = Pmax_2nd;
      # 
      # 
      # single_beat_fit_2nd = data.frame(x = x_fit, 
      #                                  y = p_fit)
    } else {
      regions$a_2nd = 0
      regions$b_2nd = 0
      regions$c_2nd = 0
      regions$d_2nd = 0
    }
    
    
    
    P_zoom = plot_grid(P_left, P_right,  ncol = 2, align = 'v')
    
    P_press = plot_grid(P0, P_zoom,  ncol = 1, align = 'h', rel_heights = c(1.4, 1))
    
    P_press
    
  })
  
  
  ### Compare single-beat methods #####
  output$compare_sb <- renderPlot({
    compare_sb_obj()
  })
  
  compare_sb_obj = reactive({
    
    beat <- beat_dpdt()
    
    req(
      regions$con_start,
      regions$con_end,
      regions$rel_start,
      regions$rel_end,
      regions$edp,
      regions$max_dpdt,
      regions$min_dpdt,
      regions$esp
    )
   # cols = toupper(magma(22))
    delta_t = input$delta_t_3
    
    fit_region_sb = fit_regions()
    
    label_index = c(which.min(abs(beat$time - regions$edp)), 
                    which.min(abs(beat$time - regions$bsp)), 
                    which.min(abs(beat$time - regions$esp)))
    
    fit_index = c(which.min(abs(beat$time - fit_region_sb$c_start)), 
                  which.min(abs(beat$time - fit_region_sb$c_end)), 
                  which.min(abs(beat$time - fit_region_sb$r_start)), 
                  which.min(abs(beat$time - fit_region_sb$r_end)))
    
    fit_index_2nd = c(which.min(abs(beat$time - regions$dpdt2_1)), 
                      which.min(abs(beat$time - regions$bsp)), 
                      which.min(abs(beat$time - regions$esp)), 
                      which.min(abs(beat$time - regions$bdp)))
    
    dpdt_index = c(which.min(abs(beat$time - regions$max_dpdt)), 
                   which.min(abs(beat$time - regions$min_dpdt)))
    
    
    # regions$max_RVP <- round(max(beat$y_filter), 1)
    # regions$RV_EDP = round(beat$y_filter[label_index[1]], 1)
    # regions$Pinf = round(beat$y_filter[label_index[2]], 1)
    # regions$RV_ESP = round(beat$y_filter[label_index[3]], 1)
    # regions$max_dpdt_value = round(beat$dpdt[dpdt_index[1]], 1)
    # regions$min_dpdt_value = round(beat$dpdt[dpdt_index[2]], 1)
    # regions$AsyI = abs(regions$max_dpdt_value/regions$min_dpdt_value)
    
    dpdt_time = c(regions$max_dpdt, regions$min_dpdt)
    dpdt_press = c(beat$y_filter[dpdt_index[1]], beat$y_filter[dpdt_index[2]])
    dpdt_value = c(beat$dpdt[dpdt_index[1]], beat$dpdt[dpdt_index[2]])
    
    piecewise_fit = calc_pmax_piecewise(dpdt_time, dpdt_press, dpdt_value)
    
    data_piecewise = piecewise_fit[["data_piecewise"]]
    
    #### RV IsoMax fitting non-linear fit to add to the figure
    
    a_fit = regions$a
    b_fit = regions$b 
    c_fit = regions$c 
    d_fit = regions$d 
    
    
    x_fit = seq(beat$time[fit_index[1]-5], beat$time[fit_index[4]+5], delta_t)
    p_fit = a_fit+b_fit*sin(c_fit*x_fit+d_fit)
    
    Pmax = max(p_fit);
    Pmax_index = which.max(p_fit)
    # 
    # regions$Pmax = Pmax;
    
    max_RVP = max(beat$y_filter, na.rm = TRUE)
    single_beat_fit = data.frame(x = x_fit, 
                                 y = p_fit)
    
    
    #### 2nd derivative beat fits ####
    fit_data_2nd = beat[c(fit_index_2nd[1]:fit_index_2nd[2], fit_index_2nd[3]:fit_index_2nd[4]),]
    
    fit_data_2nd = fit_data_2nd %>% 
      mutate(x = time, 
             y = y_filter) %>% 
      select(x, y)
    
    T_0 = dim(beat)[1]*delta_t;
    a = 60
    b = 55
    c = 2*pi/(T_0)/(.8)
    d = -0.4*(2*pi)
    start_coeff = c(a, b, c, d)
    
    
    fit_results_2nd = RVIsoMax_results(data = fit_data_2nd, 
                                       T_0 = T_0, 
                                       start_coeff = start_coeff)
    
    fit_results_2nd
    if (fit_results_2nd$converged_result == TRUE) {
      a_fit_2nd = fit_results_2nd$coefficients['a',]
      b_fit_2nd = fit_results_2nd$coefficients['b',]
      c_fit_2nd = fit_results_2nd$coefficients['c',]
      d_fit_2nd = fit_results_2nd$coefficients['d',]
      
      regions$a_2nd = a_fit_2nd
      regions$b_2nd = b_fit_2nd
      regions$c_2nd = c_fit_2nd
      regions$d_2nd = d_fit_2nd
      
      
      # x_fit_2nd = seq(beat$time[fit_index_2nd[1]-5], beat$time[fit_index_2nd[4]+5], delta_t)
      # p_fit_2nd = a_fit_2nd+b_fit_2nd*sin(c_fit_2nd*x_fit_2nd+d_fit_2nd)
      # 
      # Pmax_2nd = max(p_fit_2nd);
      # Pmax_index_2nd = which.max(p_fit_2nd)
      # 
      # regions$Pmax_2nd = Pmax_2nd;
      # 
      # 
      # single_beat_fit_2nd = data.frame(x = x_fit, 
      #                                  y = p_fit)
    } else {
      regions$a_2nd = 0
      regions$b_2nd = 0
      regions$c_2nd = 0
      regions$d_2nd = 0
    }
    
    
    
    a_fit_2nd = regions$a_2nd
    b_fit_2nd = regions$b_2nd 
    c_fit_2nd = regions$c_2nd
    d_fit_2nd = regions$d_2nd
    
    
    x_fit_2nd = seq(beat$time[fit_index_2nd[1]-5], beat$time[fit_index_2nd[4]+5], delta_t)
    p_fit_2nd = a_fit_2nd+b_fit_2nd*sin(c_fit_2nd*x_fit_2nd+d_fit_2nd)
    
    Pmax_2nd = max(p_fit_2nd);
    Pmax_2nd_index = which.max(p_fit_2nd)
    # 
    regions$Pmax_2nd = Pmax_2nd
    
    single_beat_fit_2nd = data.frame(x = x_fit_2nd, 
                                 y = p_fit_2nd)
    

    
    #### Plot the data
    P0 = ggplot(
      beat,
      aes(time, RVP)
    )+ 
      geom_line(linewidth = 1) + 
      geom_line(mapping = aes(x = x, y = y_filter),  color = "black") + #cols[15]
      geom_hline(yintercept = 0) +
      geom_line(data = data_piecewise, 
                mapping = aes(x = x, y = y),  color = "gray40", linetype = "dashed", size = 1.4) + #cols[15]
      ggtitle(paste("max RVP -", round(max_RVP, 2))) +
      geom_line(data = single_beat_fit, 
                mapping = aes(x = x, 
                              y = y),  col = cols[11], linewidth = 2, linetype = "dashed") + #shape = 8,
      geom_line(data = single_beat_fit_2nd,
                mapping = aes(x = x,
                              y = y),  col = cols[14], linewidth = 1.4, linetype = "dotdash") + #shape = 8,
      geom_point(data = beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),], 
                 mapping = aes(x = x, 
                               y = y), shape = 15, col = "lightskyblue", size = 2) +  #cols[1]
      geom_point(data = beat[c(label_index[1], fit_index_2nd),],
                 mapping = aes(x = x,
                               y = y), shape = 4, col = "gray10", size = 2, stroke = 2.5)+
      # geom_label(data=single_beat[c(dpdt3_index[1], dpdt2_index[2], dpdt2_index[3]),], 
      #            mapping = aes(x = x, 
      #                          y = y), label = c("RV EDP", "Pinf", "RV ESP"), 
      #            hjust = c(1,0, 0), vjust = c(0, 1, 0)) + 
      geom_point(data = single_beat_fit[Pmax_index,], 
                 mapping = aes(x = x, 
                               y = y), shape = 4, col = "gray10", size = 2, stroke = 3)+
      geom_label(data= single_beat_fit[Pmax_index,], 
                 mapping = aes(x = x, 
                               y = y), label = c(paste0("RV IsoMax: ", round(single_beat_fit[Pmax_index,2])) ), 
                 hjust = c(1), vjust = c(1), fill = "thistle")+
      geom_label(data= data_piecewise[1000,], 
                 mapping = aes(x = x-0.15, 
                               y = y), label = c(paste0("Piecewise: ", round(data_piecewise[1000,2]))), 
                 hjust = c(1), vjust = c(1), fill = "gray70") +
      geom_label(data= single_beat_fit_2nd[Pmax_2nd_index,],
                 mapping = aes(x = x+0.15,
                               y = y), label = c(paste0("2nd Derivative: ", round(single_beat_fit_2nd[Pmax_2nd_index,2]))),
                 hjust = c(0), vjust = c(0), fill = "salmon")+
      theme_pubr()+ 
      theme(plot.margin = margin(2, 2, 0, 2))+
      labs(caption = paste("RV IsoMax, Analysis: Vanderpool Lab, Created: ", 
                           Sys.Date(), sep = ""))
    
    P0
  })
  
  
  ### Compare PV loops methods #####
  output$pv_results <- renderPlot({
    pv_results_obj()
  })
  
  pv_results_obj = reactive({
    
    beat <- beat_dpdt()
    
    req(
      regions$con_start,
      regions$con_end,
      regions$rel_start,
      regions$rel_end,
      regions$edp,
      regions$max_dpdt,
      regions$min_dpdt,
      regions$esp
    )
    # cols = toupper(magma(22))
    delta_t = input$delta_t_3
    
    fit_region_sb = fit_regions()
    
    label_index = c(which.min(abs(beat$time - regions$edp)), 
                    which.min(abs(beat$time - regions$bsp)), 
                    which.min(abs(beat$time - regions$esp)))
    
    fit_index = c(which.min(abs(beat$time - fit_region_sb$c_start)), 
                  which.min(abs(beat$time - fit_region_sb$c_end)), 
                  which.min(abs(beat$time - fit_region_sb$r_start)), 
                  which.min(abs(beat$time - fit_region_sb$r_end)))
    
    fit_index_2nd = c(which.min(abs(beat$time - regions$dpdt2_1)), 
                      which.min(abs(beat$time - regions$bsp)), 
                      which.min(abs(beat$time - regions$esp)), 
                      which.min(abs(beat$time - regions$bdp)))
    
    dpdt_index = c(which.min(abs(beat$time - regions$max_dpdt)), 
                   which.min(abs(beat$time - regions$min_dpdt)))
    
    dpdt_time = c(regions$max_dpdt, regions$min_dpdt)
    dpdt_press = c(beat$y_filter[dpdt_index[1]], beat$y_filter[dpdt_index[2]])
    dpdt_value = c(beat$dpdt[dpdt_index[1]], beat$dpdt[dpdt_index[2]])
    
    piecewise_fit = calc_pmax_piecewise(dpdt_time, dpdt_press, dpdt_value)
    
    data_piecewise = piecewise_fit[["data_piecewise"]]
    Pmax_piecewise = regions$Pmax_piecewise
    
    #### RV IsoMax fitting non-linear fit to add to the figure
    
    a_fit = regions$a
    b_fit = regions$b 
    c_fit = regions$c 
    d_fit = regions$d 
    
    
    x_fit = seq(beat$time[fit_index[1]-5], beat$time[fit_index[4]+5], delta_t)
    p_fit = a_fit+b_fit*sin(c_fit*x_fit+d_fit)
    
    Pmax = max(p_fit);
    Pmax_isomax = Pmax
    Pmax_index = which.max(p_fit)
    # 
    # regions$Pmax = Pmax;
    
    max_RVP = max(beat$y_filter, na.rm = TRUE)
    single_beat_fit = data.frame(x = x_fit, 
                                 y = p_fit)
    
    
    #### 2nd derivative beat fits ####

   
    a_fit_2nd = regions$a_2nd
    b_fit_2nd = regions$b_2nd
    c_fit_2nd = regions$c_2nd
    d_fit_2nd = regions$d_2nd


    x_fit_2nd = seq(beat$time[fit_index_2nd[1]-5], beat$time[fit_index_2nd[4]+5], delta_t)
    p_fit_2nd = a_fit_2nd+b_fit_2nd*sin(c_fit_2nd*x_fit_2nd+d_fit_2nd)

    Pmax_2nd = max(p_fit_2nd)
    Pmax_2nd_index = which.max(p_fit_2nd)
    #
# 
#     single_beat_fit_2nd = data.frame(x = x_fit_2nd,
#                                      y = p_fit_2nd)
    
    
    ### Generate the data for PV loops ##### 
    x_fit_loop = seq(beat$time[dpdt_index[1]], beat$time[dpdt_index[2]], delta_t)
    
    y_fit_loop = a_fit+b_fit*sin(c_fit*x_fit_loop+d_fit)
    y_fit_loop_piecewise = approx(x = data_piecewise$x, y = data_piecewise$y ,xout = x_fit_loop)$y
    y_fit_loop_2nd = a_fit_2nd+b_fit_2nd*sin(c_fit_2nd*x_fit_loop+d_fit_2nd)
    
    
    if (input$Pmax_PV == "RV IsoMax") {
      Pmax <- Pmax_isomax
      single_beat_fit_loop = data.frame(x = x_fit_loop, 
                                        y = y_fit_loop)
    } else if (input$Pmax_PV == "2nd Deriv"){
      Pmax <- Pmax_2nd
      single_beat_fit_loop = data.frame(x = x_fit_loop, 
                                        y = y_fit_loop_2nd)
      
    } else {
      Pmax <- Pmax_piecewise
      single_beat_fit_loop = data.frame(x = x_fit_loop, 
                                        y = y_fit_loop_piecewise)
    }
    

    
    single_beat_fit_loop = single_beat_fit_loop %>% 
      mutate(uQ_t = y - beat$y_filter[dpdt_index[1]:dpdt_index[2]], 
             uV_t = c(-cumtrapz(x, y)))
    
    RV_ESP = regions$RV_ESP
    ### shifts the stroke volume
    

    
    PBEF = 1-RV_ESP/Pmax;
    uSV = -single_beat_fit_loop$uV_t[length(single_beat_fit_loop$uV_t)]; 
    uEDV = uSV/PBEF; 
    uESV = uEDV-uSV; 
    #browser()
    ### creates the first half of the volume curve
    single_beat_fit_loop = single_beat_fit_loop %>% 
      mutate(uV_t_shift = uV_t+ uEDV)
    
    
    t_end = beat$time[length(beat$time)]-beat$time[dpdt_index[1]];
    vol_dia = c(uESV, uEDV);
    
    t_dpdt_max = beat$time[dpdt_index[1]]
    t_dpdt_min = beat$time[dpdt_index[2]]
    TP =  t_dpdt_min - t_dpdt_max
    
    t_vol_dia = seq(TP, t_end, delta_t)     #TP:0.004:t_end;
    

    dia_vol_spline = cubicspline(c(TP-delta_t, TP, t_end), c(uESV, uESV, uEDV) , t_vol_dia, endp2nd = TRUE )

    t_pv_est = beat$time[dpdt_index[1]:length(beat$time)]
    vol_t_est = c(single_beat_fit_loop$uV_t_shift[1:(length(single_beat_fit_loop$uV_t_shift)-1)], dia_vol_spline)
    press_t = beat$RVP[dpdt_index[1]:length(beat$time)]
    
    PV_est = data.frame(t_pv_est, 
                        vol_t_est, 
                        press_t)
    #browser()
    #SV_external = 80; 
    if (is.na(input$stroke_volume)) {
      stroke_volume = uSV
    } else {
      stroke_volume = input$stroke_volume
    }
    
    a = stroke_volume/uSV
    EDV = uSV*(a/PBEF)
    ESV = EDV-stroke_volume
    
    PV_est = PV_est %>% 
      mutate(vol_t = a*vol_t_est)
    
    #SV_external = 80; 
    if (is.na(input$EDV)) {
      EDV_vol = EDV
    } else {
      EDV_vol = input$EDV
    }
    
    PV_est = PV_est %>% 
      mutate(vol_t_adj = vol_t + (EDV_vol - EDV))
    
    ### update the RV function parameters. 
    EesEa = Pmax/RV_ESP - 1
    regions$EesEa = EesEa
    
    #### diastolic stiffness based on stroke volume alone
    if (!is.na(input$stroke_volume) ) {
      Ees = (Pmax-RV_ESP)/stroke_volume
      Ea = (RV_ESP)/stroke_volume
      

      #### calculate diastolic stiffness
      
      #BDP
      EDP = regions$RV_EDP
      BDP = min(beat$y, na.rm = TRUE)
      
      result_diastolic = data.frame(BDP = as.double(),
                                    EDP = as.double(),
                                    ESV = as.double(),
                                    EDV = as.double(),
                                    alpha_test = as.double(), 
                                    beta_test =  as.double(),
                                    resnorm_alpha =  as.double(),
                                    exitflag_alpha = as.character())
      
      
      subject_index=1
      
      n_beta = 1000
      beta_range = seq(0.005, 0.2, (0.2-0.005)/(n_beta-1))
      # SSE_test = data.frame(alpha_test = rep(NA, n_beta), 
      #                       beta_test = rep(NA, n_beta),
      #                       resnorm_alpha = rep(NA, n_beta),
      #                       exitflag_alpha = rep(NA, n_beta))
      
      SSE_test = data.frame(alpha_test = as.double(), 
                            beta_test =  as.double(),
                            resnorm_alpha =  as.double(),
                            exitflag_alpha = as.character())
      
      EDPVR = data.frame(x = c(0, ESV[subject_index] , EDV[subject_index] ), 
                         y = c(0, 1, 1+(EDP[subject_index]-BDP[subject_index])))
      
      for (beta_index in 1:n_beta) {
        beta_test = beta_range[beta_index]
        initial_test = 0.0002
        
        
        fit.nls = nls(y~a*(exp(x*beta_test)-1), data=EDPVR, 
                      start = list(a = initial_test),  trace = FALSE)
        
        fit_values = summary(fit.nls)
        SSE_test[beta_index,] = c(as.numeric(fit_values[["coefficients"]][,1]), beta_test,  
                                  #fit_values[["sigma"]],
                                  sum(residuals(fit.nls)^2), 
                                  fit_values[["convInfo"]][["stopMessage"]]
        )
      }
      SSE_test$alpha_test = as.numeric(SSE_test$alpha_test)
      SSE_test$beta_test = as.numeric(SSE_test$beta_test)
      SSE_test$resnorm_alpha = as.numeric(SSE_test$resnorm_alpha)
      
      SSE_test %>% 
        ggscatter(x = "beta_test", y = 'resnorm_alpha') +
        geom_vline(xintercept =SSE_test$beta_test[which.min(SSE_test$resnorm_alpha )])
      
      result_diastolic[subject_index, ] = c(data.frame(EBP = 1, 
                                                       EDP = EDP[subject_index],
                                                       ESV = ESV[subject_index] ,
                                                       EDV = EDV[subject_index] ),
                                            data.frame(SSE_test[which.min(SSE_test$resnorm_alpha), ]))
      
      
      result_diastolic = result_diastolic %>% 
        mutate(Eed_test = alpha_test*beta_test*exp(beta_test*EDV))
      V_edpvr = seq(0, EDV+10, 1)
      
      #browser()
      ### generates the EDPVR for stroke volume
      EDPVR_sv = data.frame(V_edpvr,
                            EDPVR = result_diastolic$alpha_test*(exp(result_diastolic$beta_test*V_edpvr)-1)+(BDP-1))
      
      
      regions$Ees = Ees
      regions$Ea = Ea
      regions$Eed_cath = round(result_diastolic$Eed_test,3)
      regions$alpha_cath =  result_diastolic$alpha_test
      regions$beta_cath = result_diastolic$beta_test
      regions$EDV_cath = round(EDV,2)
      regions$ESV_cath = round(ESV,2)
      # updateNumericInput(session, "Ees", value = round(Ees,2))
      # updateNumericInput(session, "Ea", value = round(Ea,2))
      # updateNumericInput(session, "Eed_cath", value = round(result_diastolic$Eed_test,3))
      # updateNumericInput(session, "alpha_cath", value = result_diastolic$alpha_test)
      # updateNumericInput(session, "beta_cath", value = result_diastolic$beta_test)
      # updateNumericInput(session, "EDV_cath", value = round(EDV,2))
      # updateNumericInput(session, "ESV_cath", value = round(ESV,2))
      
    }
    
    #### diastolic stiffness with EDV values
    if (!is.na(input$stroke_volume) & !is.na(input$EDV) ) {

      
      ### update diastolic stiffness with a given EDV
      EDP = regions$RV_EDP
      BDP = min(beat$y, na.rm = TRUE)
      
      ### careful changes EDV and ESV to work with optimization in R
      EDV = EDV_vol
      ESV = EDV_vol-stroke_volume
      
      result_diastolic = data.frame(BDP = as.double(),
                                    EDP = as.double(),
                                    ESV = as.double(),
                                    EDV = as.double(),
                                    alpha_test = as.double(), 
                                    beta_test =  as.double(),
                                    resnorm_alpha =  as.double(),
                                    exitflag_alpha = as.character())
      
      
      subject_index=1
      
      n_beta = 1000
      beta_range = seq(0.005, 0.2, (0.2-0.005)/(n_beta-1))
      # SSE_test = data.frame(alpha_test = rep(NA, n_beta), 
      #                       beta_test = rep(NA, n_beta),
      #                       resnorm_alpha = rep(NA, n_beta),
      #                       exitflag_alpha = rep(NA, n_beta))
      
      SSE_test = data.frame(alpha_test = as.double(), 
                            beta_test =  as.double(),
                            resnorm_alpha =  as.double(),
                            exitflag_alpha = as.character())
      
      EDPVR = data.frame(x = c(0, ESV[subject_index] , EDV[subject_index] ), 
                         y = c(0, 1, 1+(EDP[subject_index]-BDP[subject_index])))
      
      for (beta_index in 1:n_beta) {
        beta_test = beta_range[beta_index]
        initial_test = 0.0002
        
        
        fit.nls = nls(y~a*(exp(x*beta_test)-1), data=EDPVR, 
                      start = list(a = initial_test),  trace = FALSE)
        
        fit_values = summary(fit.nls)
        SSE_test[beta_index,] = c(as.numeric(fit_values[["coefficients"]][,1]), beta_test,  
                                  #fit_values[["sigma"]],
                                  sum(residuals(fit.nls)^2), 
                                  fit_values[["convInfo"]][["stopMessage"]]
        )
      }
      SSE_test$alpha_test = as.numeric(SSE_test$alpha_test)
      SSE_test$beta_test = as.numeric(SSE_test$beta_test)
      SSE_test$resnorm_alpha = as.numeric(SSE_test$resnorm_alpha)
      
      SSE_test %>% 
        ggscatter(x = "beta_test", y = 'resnorm_alpha') +
        geom_vline(xintercept =SSE_test$beta_test[which.min(SSE_test$resnorm_alpha )])
      
      result_diastolic[subject_index, ] = c(data.frame(EBP = 1, 
                                                       EDP = EDP[subject_index],
                                                       ESV = ESV[subject_index] ,
                                                       EDV = EDV[subject_index] ),
                                            data.frame(SSE_test[which.min(SSE_test$resnorm_alpha), ]))
      
      
      result_diastolic = result_diastolic %>% 
        mutate(Eed_test = alpha_test*beta_test*exp(beta_test*EDV))
      
      V_edpvr = seq(0, EDV+10, 1)
      EDPVR_vol = data.frame(V_edpvr,
                             EDPVR = result_diastolic$alpha_test*(exp(result_diastolic$beta_test*V_edpvr)-1)+(BDP-1))
      
      regions$Eed_vol= round(result_diastolic$Eed_test,3)
      regions$alpha_imag = result_diastolic$alpha_test
      regions$beta_imag = result_diastolic$beta_test
      regions$RVEF_imag = round((stroke_volume/EDV_vol)*100,2)
      regions$ESV_imag = round(EDV_vol-stroke_volume,2)
      # updateNumericInput(session, "Eed_vol", value = round(result_diastolic$Eed_test,3))
      # updateNumericInput(session, "alpha_imag", value = result_diastolic$alpha_test)
      # updateNumericInput(session, "beta_imag", value = result_diastolic$beta_test)
      # updateNumericInput(session, "RVEF_imag", value = round((stroke_volume/EDV_vol)*100,2))
      # updateNumericInput(session, "ESV_imag", value = round(EDV_vol-stroke_volume,2))
    }
    
    
    ### resets if the user deletes stroke volume or end-diastolic volume
    if (is.na(input$stroke_volume)  ) {
      regions$Ees = NA
      regions$Ea = NA
      regions$Eed_cath = NA
      regions$alpha_cath =  NA
      regions$beta_cath = NA
      regions$EDV_cath = NA
      regions$ESV_cath = NA
      regions$Eed_vol= NA
      regions$alpha_imag = NA
      regions$beta_imag = NA
      regions$RVEF_imag = NA
      regions$ESV_imag = NA
      
    }
    
    if (is.na(input$EDV)  ) {
      
      regions$Eed_vol= NA
      regions$ESV_imag = NA
      regions$RVEF_imag = NA
      regions$alpha_imag = NA
      regions$beta_imag = NA
    }
    
    
    
    
    #### Plot the data
    P0_loop_4 = ggplot(
      PV_est,
      aes(vol_t_est, press_t)
    )+ 
      labs(x = "Volume (ml)", 
           y = "Pressure (mmHg)") +
      geom_path(linewidth = 0.5, linetype = "dashed", color = "gray60") +
      geom_path(aes(x = vol_t, y = press_t), linetype = "dashed", color = "gray40") +
      geom_path(aes(x = vol_t_adj, y = press_t), color = "black") +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray70", size = 0.7)+
      coord_cartesian(xlim = c(0, NA))+
      theme_pubr()+ 
      theme(plot.margin = margin(2, 2, 0, 2))+
      geom_label(data = data.frame(x = 0, y = Pmax*0.9), mapping = aes(x = x,
                                     y = y), label = input$Pmax_PV,
                 hjust = c(0), vjust = c(0), fill = "gray80")
    
    if (!is.na(input$stroke_volume) & is.na(input$EDV)) {
        label_point = data.frame(x = PV_est$vol_t[1], 
                                 y = PV_est$press_t[1])
        #browser()
        ES_index = label_index[3]-dpdt_index[1]+1
        data_ees = data.frame(x = c(PV_est$vol_t[ES_index], max(PV_est$vol_t)),
                              y =c(RV_ESP, Pmax ) ,
                              x_dia = c(min(PV_est$vol_t), max(PV_est$vol_t)),
                              y_dia = c(BDP, EDP)
                              )
        P0_loop_4 = P0_loop_4 +
          geom_label(data = label_point, mapping = aes(x = x, 
                                                       y = y), label = "SV corrected", 
                     hjust = c(1), vjust = c(0), fill = "gray80") +
          geom_line(data = data_ees,
                    mapping = aes(x = x, y = y),  color = "gray40", linetype = "dashed", size = 0.8) +
          geom_point(data = data_ees,
                     mapping = aes(x = x, y = y),  color = "gray40", size = 2) +
          geom_label(data = data_ees[1,], mapping = aes(x = x,
                                                        y = y), label = "Ees",
                     hjust = c(1), vjust = c(0), fill = "gray80")  +
          geom_line(data = EDPVR_sv,
                    mapping = aes(x = V_edpvr, y = EDPVR),  color = "gray40", linetype = "dashed", size = 0.8) +
          geom_point(data = data_ees,
                     mapping = aes(x = x_dia, y = y_dia),  color = "gray40", size = 2) +
          geom_label(data = data_ees[2,], mapping = aes(x = x_dia,
                                                        y = y_dia), label = "EDPVR",
                     hjust = c(1), vjust = c(0), fill = "gray80") 
        
        # EDPVR_sv = data.frame(V_edpvr = seq(0, EDV+5, 1),
        #                       EDPVR = alpha_test*(exp(beta_test*V_edpvr)-1)+(RV_EDP-1))
        
    }  else if (!is.na(input$stroke_volume) & !is.na(input$EDV)) {
      label_point = data.frame(x = PV_est$vol_t_adj[1], 
                               y = PV_est$press_t[1])
      label_point_sv = data.frame(x = PV_est$vol_t[1], 
                                  y = PV_est$press_t[1])
      ES_index = label_index[3]-dpdt_index[1]+1
      data_ees = data.frame(x = c(PV_est$vol_t_adj[ES_index], max(PV_est$vol_t_adj)), 
                            y =c(RV_ESP, Pmax ) , 
                            x_dia = c(min(PV_est$vol_t_adj), max(PV_est$vol_t_adj)),
                            y_dia = c(BDP, EDP)
                            )
      data_ees_sv = data.frame(x = c(PV_est$vol_t[ES_index], max(PV_est$vol_t)), 
                               y =c(RV_ESP, Pmax ) , 
                               x_dia = c(min(PV_est$vol_t), max(PV_est$vol_t)),
                               y_dia = c(BDP, EDP)
                               )
      
      
      
      P0_loop_4 = P0_loop_4 +
        geom_label(data = label_point_sv, mapping = aes(x = x, 
                                                        y = y), label = "SV corrected", 
                   hjust = c(1), vjust = c(1), fill = "gray80")+
        geom_line(data = data_ees_sv, 
                  mapping = aes(x = x, y = y),  color = "gray40", linetype = "dashed", size = 0.8) + 
        geom_point(data = data_ees_sv, 
                   mapping = aes(x = x, y = y),  color = "gray40",  size = 2) +
        geom_label(data = data_ees_sv[1,], mapping = aes(x = x, 
                                                         y = y), label = "Ees", 
                   hjust = c(1), vjust = c(1), fill = "gray80")+
        geom_line(data = EDPVR_sv,
                  mapping = aes(x = V_edpvr, y = EDPVR),  color = "gray40", linetype = "dashed", size = 0.8) +
        geom_point(data = data_ees_sv,
                   mapping = aes(x = x_dia, y = y_dia),  color = "gray40", size = 2) +
        geom_label(data = data_ees_sv[2,], mapping = aes(x = x_dia,
                                                         y = y_dia), label = "EDPVR",
                   hjust = c(1), vjust = c(1), fill = "gray80")+
        geom_label(data = label_point, mapping = aes(x = x, 
                                                     y = y), label = "SV & EDV corrected", 
                   hjust = c(1), vjust = c(0), fill = "thistle")+
        geom_line(data = data_ees, 
                  mapping = aes(x = x, y = y),  color = cols[11], linetype = "dashed", size = 0.8) + 
        geom_point(data = data_ees, 
                   mapping = aes(x = x, y = y),  color = cols[11],  size = 2) +
        geom_label(data = data_ees[1,], mapping = aes(x = x, 
                                                      y = y), label = "Ees", 
                   hjust = c(1), vjust = c(0), fill = "thistle") +
        geom_line(data = EDPVR_vol,
                  mapping = aes(x = V_edpvr, y = EDPVR),  color = cols[11], linetype = "dashed", size = 0.8) +
        geom_point(data = data_ees,
                   mapping = aes(x = x_dia, y = y_dia),  color = cols[11], size = 2) +
        geom_label(data = data_ees[2,], mapping = aes(x = x_dia,
                                                      y = y_dia), label = "EDPVR",
                   hjust = c(1), vjust = c(0), fill = "thistle")
      
    } else if (is.na(input$stroke_volume) & !is.na(input$EDV)) {
      label_point = data.frame(x = PV_est$vol_t_adj[1], 
                               y = PV_est$press_t[1])
      P0_loop_4 = P0_loop_4 +
        geom_label(data = label_point, mapping = aes(x = x, 
                                                     y = y), label = "EDV corrected", 
                   hjust = c(1), vjust = c(1), fill = "gray80")
    } else {
      label_point = data.frame(x = PV_est$vol_t_est[1], 
                               y = PV_est$press_t[1])
      ES_index = label_index[3]-dpdt_index[1]+1
      data_ees = data.frame(x = c(PV_est$vol_t_est[ES_index], max(PV_est$vol_t_est)),
                            y =c(RV_ESP, Pmax ) #,
                            # x_dia = c(min(PV_est$vol_t), max(PV_est$vol_t)),
                            # y_dia = c(BDP, EDP)
      )
      P0_loop_4 = P0_loop_4 +
        geom_line(data = data_ees,
                  mapping = aes(x = x, y = y),  color = "gray40", linetype = "dashed", size = 0.8) +
        geom_point(data = data_ees,
                   mapping = aes(x = x, y = y),  color = "gray40", size = 2) +
        geom_label(data = data_ees[1,], mapping = aes(x = x,
                                                      y = y), label = "Ees",
                   hjust = c(1), vjust = c(0), fill = "gray80")  +
        geom_label(data = label_point, mapping = aes(x = x, 
                                                     y = y), label = "Est. PV loop", 
                   hjust = c(1), vjust = c(1), fill = "gray60")
    }
    
    P0_loop_4 = P0_loop_4+
      labs(caption = paste("RV IsoMax, Analysis: Vanderpool Lab, Created: ", 
                           Sys.Date(), sep = ""))
      
    P0_loop_4
  })
  
  ##### RV_pv_loop_xls - function for PV loop pressure volume data ####
  
  RV_pv_loop_xls <- reactive({
    
    beat <- beat_dpdt()
    
    req(
      regions$con_start,
      regions$con_end,
      regions$rel_start,
      regions$rel_end,
      regions$edp,
      regions$max_dpdt,
      regions$min_dpdt,
      regions$esp
    )
    # cols = toupper(magma(22))
    delta_t = input$delta_t_3
    
    fit_region_sb = fit_regions()
    
    label_index = c(which.min(abs(beat$time - regions$edp)), 
                    which.min(abs(beat$time - regions$bsp)), 
                    which.min(abs(beat$time - regions$esp)))
    
    fit_index = c(which.min(abs(beat$time - fit_region_sb$c_start)), 
                  which.min(abs(beat$time - fit_region_sb$c_end)), 
                  which.min(abs(beat$time - fit_region_sb$r_start)), 
                  which.min(abs(beat$time - fit_region_sb$r_end)))
    
    fit_index_2nd = c(which.min(abs(beat$time - regions$dpdt2_1)), 
                      which.min(abs(beat$time - regions$bsp)), 
                      which.min(abs(beat$time - regions$esp)), 
                      which.min(abs(beat$time - regions$bdp)))
    
    dpdt_index = c(which.min(abs(beat$time - regions$max_dpdt)), 
                   which.min(abs(beat$time - regions$min_dpdt)))
    
    dpdt_time = c(regions$max_dpdt, regions$min_dpdt)
    dpdt_press = c(beat$y_filter[dpdt_index[1]], beat$y_filter[dpdt_index[2]])
    dpdt_value = c(beat$dpdt[dpdt_index[1]], beat$dpdt[dpdt_index[2]])
    
    piecewise_fit = calc_pmax_piecewise(dpdt_time, dpdt_press, dpdt_value)
    
    data_piecewise = piecewise_fit[["data_piecewise"]]
    Pmax_piecewise = regions$Pmax_piecewise
    
    #### RV IsoMax fitting non-linear fit to add to the figure
    
    a_fit = regions$a
    b_fit = regions$b 
    c_fit = regions$c 
    d_fit = regions$d 
    
    
    x_fit = seq(beat$time[fit_index[1]-5], beat$time[fit_index[4]+5], delta_t)
    p_fit = a_fit+b_fit*sin(c_fit*x_fit+d_fit)
    
    Pmax = max(p_fit);
    Pmax_isomax = Pmax
    Pmax_index = which.max(p_fit)
    # 
    # regions$Pmax = Pmax;
    
    max_RVP = max(beat$y_filter, na.rm = TRUE)
    single_beat_fit = data.frame(x = x_fit, 
                                 y = p_fit)
    
    
    #### 2nd derivative beat fits ####
    
    
    a_fit_2nd = regions$a_2nd
    b_fit_2nd = regions$b_2nd
    c_fit_2nd = regions$c_2nd
    d_fit_2nd = regions$d_2nd
    
    
    x_fit_2nd = seq(beat$time[fit_index_2nd[1]-5], beat$time[fit_index_2nd[4]+5], delta_t)
    p_fit_2nd = a_fit_2nd+b_fit_2nd*sin(c_fit_2nd*x_fit_2nd+d_fit_2nd)
    
    Pmax_2nd = max(p_fit_2nd)
    Pmax_2nd_index = which.max(p_fit_2nd)
    #
    # 
    #     single_beat_fit_2nd = data.frame(x = x_fit_2nd,
    #                                      y = p_fit_2nd)
    
    
    ### Generate the data for PV loops ##### 
    x_fit_loop = seq(beat$time[dpdt_index[1]], beat$time[dpdt_index[2]], delta_t)
    
    y_fit_loop = a_fit+b_fit*sin(c_fit*x_fit_loop+d_fit)
    y_fit_loop_piecewise = approx(x = data_piecewise$x, y = data_piecewise$y ,xout = x_fit_loop)$y
    y_fit_loop_2nd = a_fit_2nd+b_fit_2nd*sin(c_fit_2nd*x_fit_loop+d_fit_2nd)
    
    
    if (input$Pmax_PV == "RV IsoMax") {
      Pmax <- Pmax_isomax
      single_beat_fit_loop = data.frame(x = x_fit_loop, 
                                        y = y_fit_loop)
    } else if (input$Pmax_PV == "2nd Deriv"){
      Pmax <- Pmax_2nd
      single_beat_fit_loop = data.frame(x = x_fit_loop, 
                                        y = y_fit_loop_2nd)
      
    } else {
      Pmax <- Pmax_piecewise
      single_beat_fit_loop = data.frame(x = x_fit_loop, 
                                        y = y_fit_loop_piecewise)
    }
    
    
    
    single_beat_fit_loop = single_beat_fit_loop %>% 
      mutate(uQ_t = y - beat$y_filter[dpdt_index[1]:dpdt_index[2]], 
             uV_t = c(-cumtrapz(x, y)))
    
    RV_ESP = regions$RV_ESP
    ### shifts the stroke volume
    
    
    
    PBEF = 1-RV_ESP/Pmax;
    uSV = -single_beat_fit_loop$uV_t[length(single_beat_fit_loop$uV_t)]; 
    uEDV = uSV/PBEF; 
    uESV = uEDV-uSV; 
    #browser()
    ### creates the first half of the volume curve
    single_beat_fit_loop = single_beat_fit_loop %>% 
      mutate(uV_t_shift = uV_t+ uEDV)
    
    
    t_end = beat$time[length(beat$time)]-beat$time[dpdt_index[1]];
    vol_dia = c(uESV, uEDV);
    
    t_dpdt_max = beat$time[dpdt_index[1]]
    t_dpdt_min = beat$time[dpdt_index[2]]
    TP =  t_dpdt_min - t_dpdt_max
    
    t_vol_dia = seq(TP, t_end, delta_t)     #TP:0.004:t_end;
    
    
    dia_vol_spline = cubicspline(c(TP-delta_t, TP, t_end), c(uESV, uESV, uEDV) , t_vol_dia, endp2nd = TRUE )
    
    t_pv_est = beat$time[dpdt_index[1]:length(beat$time)]
    vol_t_est = c(single_beat_fit_loop$uV_t_shift[1:(length(single_beat_fit_loop$uV_t_shift)-1)], dia_vol_spline)
    press_t = beat$RVP[dpdt_index[1]:length(beat$time)]
    
    PV_est = data.frame(t_pv_est, 
                        vol_t_est, 
                        press_t)
    #browser()
    #SV_external = 80; 
    if (is.na(input$stroke_volume)) {
      stroke_volume = uSV
    } else {
      stroke_volume = input$stroke_volume
    }
    
    a = stroke_volume/uSV
    EDV = uSV*(a/PBEF)
    ESV = EDV-stroke_volume
    
    PV_est = PV_est %>% 
      mutate(vol_t = a*vol_t_est)
    
    #SV_external = 80; 
    if (is.na(input$EDV)) {
      EDV_vol = EDV
    } else {
      EDV_vol = input$EDV
    }
    
    PV_est = PV_est %>% 
      mutate(vol_t_adj = vol_t + (EDV_vol - EDV))
    
    
    return(PV_est)
    
    
    
  })
  
  #---------------Digitize image ------------------
  
  rv_digitize = reactiveValues(
    img = NULL,
    width = NULL, 
    height = NULL,
    zoom_x = NULL, 
    zoom_y = NULL, 
    zoom_stack = list(), 
    mode = "idle", 
    zoom_mode = FALSE,
    xcal = data.frame(),
    ycal = data.frame(), 
    points = data.frame()
  )
  
  pixel_to_value = function(
    p, 
    p1, 
    p2, 
    v1, 
    v2
  ){
    v1+(p-p1)* (v2-v1)/(p2-p1)
  }
  
  #### ------ Load Image ---------
  observeEvent(input$image, {
    req(input$image)
    
    ext = tolower(tools::file_ext(input$image$name))
    
    if(ext == "png"){
      img = readPNG(input$image$datapath)
    } else {
      img = readJPEG(input$image$datapath)
    }
    
    rv_digitize$img = img
    
    rv_digitize$height = dim(img)[1]
    rv_digitize$width = dim(img)[2]
    
    rv_digitize$zoom_x = c(1, rv_digitize$width)
    rv_digitize$zoom_y = c(rv_digitize$height, 1)
    
    rv_digitize$zoom_stack = list()
    
  })
  
  # --------- Modes --------
  observeEvent(input$set_xcal, {
    rv_digitize$mode <- "xcal"
    rv_digitize$xcal <- data.frame()
    rv_digitize$zoom_mode = FALSE
  })
  
  observeEvent(input$set_ycal, {
    rv_digitize$mode <- "ycal"
    rv_digitize$ycal <- data.frame()
    rv_digitize$zoom_mode = FALSE
  })
  
  observeEvent(input$digitize, {
    rv_digitize$mode <- "digitize"
    rv_digitize$zoom_mode = FALSE
  })
  
  # -------- Zoom ----------
  observeEvent(input$enable_zoom, {
    rv_digitize$ previous_mode = rv_digitize$mode
    
    rv_digitize$zoom_mode = TRUE
    rv_digitize$mode = "zoom"
  })
  
  output$zoom_mode_text = renderText({
    if(rv_digitize$zoom_mode){
      "Status: DRAW a BOX TO ZOOM"
    } else {
      "Status: CLICK TO SELECT POINTS"
    }
  })
  
  observeEvent(input$plot_brush, {
    
    if(!rv_digitize$zoom_mode)
      return()
    
    req(input$plot_brush)
    
    rv_digitize$zoom_stack <- append(
      rv_digitize$zoom_stack,
      list(
        list(
          x = rv_digitize$zoom_x,
          y = rv_digitize$zoom_y
        )
      )
    )
    
    rv_digitize$zoom_x <- c(
      input$plot_brush$xmin,
      input$plot_brush$xmax
    )
    
    rv_digitize$zoom_y <- c(
      input$plot_brush$ymax,
      input$plot_brush$ymin
    )
    
    # Automatically leave zoom mode
    rv_digitize$zoom_mode = FALSE
    rv_digitize$mode = rv_digitize$previous_mode
    session$resetBrush("plot_brush")
    
  })
  
  observeEvent(input$zoom_back, {
    
    if(length(rv_digitize$zoom_stack) == 0)
      return()
    
    last_zoom <- rv_digitize$zoom_stack[[length(rv_digitize$zoom_stack)]]
    
    rv_digitize$zoom_x <- last_zoom$x
    rv_digitize$zoom_y <- last_zoom$y
    
    rv_digitize$zoom_stack <-
      rv_digitize$zoom_stack[-length(rv_digitize$zoom_stack)]
    
  })
  
  observeEvent(input$reset_zoom, {
    
    req(
      rv_digitize$width,
      rv_digitize$height
    )
    
    rv_digitize$zoom_x <- c(
      1,
      rv_digitize$width
    )
    
    rv_digitize$zoom_y <- c(
      rv_digitize$height,
      1
    )
    
    rv_digitize$zoom_stack <- list()
    
  })
  
  ## ---- Clicks ---------
  
  observeEvent(input$plot_click, {
    
    req(rv_digitize$img)
    
    pt <- data.frame(
      x = input$plot_click$x,
      y = input$plot_click$y
    )
    
    if(rv_digitize$mode == "xcal") {
      
      if(nrow(rv_digitize$xcal) < 2){
        
        rv_digitize$xcal <- rbind(
          rv_digitize$xcal,
          pt
        )
      }
      
      return()
      
    }
    
    if(rv_digitize$mode == "ycal") {
      
      if(nrow(rv_digitize$ycal) < 2){
        
        rv_digitize$ycal <- rbind(
          rv_digitize$ycal,
          pt
        )
      }
      
      return()
      
    }
    
    if(rv_digitize$mode == "digitize") {
      
      rv_digitize$points <- rbind(
        rv_digitize$points,
        pt
      )
      
    }
    
  })
  
  ## ---- Undo ---------
  
  observeEvent(input$undo, {
    
    if(nrow(rv_digitize$points) > 0){
      
      rv_digitize$points <-
        rv_digitize$points[
          -nrow(rv_digitize$points),
          ,
          drop = FALSE
        ]
      
    }
    
  })
  
  ## ---- Clear ---------
  
  observeEvent(input$clear, {
    
    rv_digitize$xcal <- data.frame()
    rv_digitize$ycal <- data.frame()
    rv_digitize$points <- data.frame()
    
  })
  
  ## ---- Calibration ---------
  
  x_transform <- function(px){
    
    req(nrow(rv_digitize$xcal) == 2)
    
    pixel_to_value(
      px,
      rv_digitize$xcal$x[1],
      rv_digitize$xcal$x[2],
      input$x1,
      input$x2
    )
    
  }
  
  y_transform <- function(py){
    
    req(nrow(rv_digitize$ycal) == 2)
    
    pixel_to_value(
      py,
      rv_digitize$ycal$y[1],
      rv_digitize$ycal$y[2],
      input$y1,
      input$y2
    )
    
  }
  
  ## ---- Plot ---------
  
  output$plot_ui = renderUI({
    if(rv_digitize$zoom_mode) {
      plotOutput(
        "imagePlot",
        click = "plot_click",
        hover = hoverOpts(
          id = "plot_hover",
          delay = 100,
          delayType = "debounce"
        ),
        brush = brushOpts(
          id = "plot_brush",
          resetOnNew = TRUE
        ),
        height = "850px"
      )
    } else {
      plotOutput(
        "imagePlot", 
        click = "plot_click", 
        hover = hoverOpts(
          id = "plot_hover", 
          delay = 100, 
          delayType = "debounce"
        ), 
        height = "850px"
      )
    }
  })
  
  
  
  output$imagePlot <- renderPlot({
    
    req(rv_digitize$img)
    
    par(
      mar = c(0,0,0,0)
    )
    
    plot(
      NA,
      xlim = rv_digitize$zoom_x,
      ylim = rv_digitize$zoom_y,
      asp = 1,
      xaxt = "n",
      yaxt = "n",
      xlab = "",
      ylab = ""
    )
    
    rasterImage(
      rv_digitize$img,
      1,
      rv_digitize$height,
      rv_digitize$width,
      1
    )
    
    if(nrow(rv_digitize$xcal) > 0){
      
      points(
        rv_digitize$xcal$x,
        rv_digitize$xcal$y,
        pch = 19,
        cex = 1.5,
        col = "red"
      )
      
    }
    
    if(nrow(rv_digitize$ycal) > 0){
      
      points(
        rv_digitize$ycal$x,
        rv_digitize$ycal$y,
        pch = 19,
        cex = 1.5,
        col = "blue"
      )
      
    }
    
    if(nrow(rv_digitize$points) > 0){
      
      points(
        rv_digitize$points$x,
        rv_digitize$points$y,
        pch = 19,
        cex = 1.2,
        col = "darkgreen"
      )
      
      text(
        rv_digitize$points$x,
        rv_digitize$points$y,
        labels = seq_len(
          nrow(rv_digitize$points)
        ),
        pos = 3,
        cex = 0.8
      )
      
    }
    
  })
  
  ## ---- Status ---------
  
  output$status <- renderText({
    
    hover_x <- ""
    hover_y <- ""
    
    if(!is.null(input$plot_hover)){
      
      hover_x <- round(
        input$plot_hover$x,
        1
      )
      
      hover_y <- round(
        input$plot_hover$y,
        1
      )
      
      paste0(
        "Mode: ", rv_digitize$mode,
        "\nHover X: ", hover_x,
        "\nHover Y: ", hover_y,
        "\nZoom Width: ",
        round(diff(rv_digitize$zoom_x),1),
        "\nZoom Height: ",
        round(abs(diff(rv_digitize$zoom_y)),1),
        "\nX Calibration Points: ",
        nrow(rv_digitize$xcal),
        "\nY Calibration Points: ",
        nrow(rv_digitize$ycal),
        "\nDigitized Points: ",
        nrow(rv_digitize$points)
      )
      
    } else {
    
      paste0(
        "Mode: ", rv_digitize$mode,
        "\nHover X: ", hover_x,
        "\nHover Y: ", hover_y,
        "\nZoom Width: ",
        #round(diff(rv_digitize$zoom_x),1),
        "\nZoom Height: ",
        #round(abs(diff(rv_digitize$zoom_y)),1),
        "\nX Calibration Points: ",
        nrow(rv_digitize$xcal),
        "\nY Calibration Points: ",
        nrow(rv_digitize$ycal),
        "\nDigitized Points: ",
        nrow(rv_digitize$points)
      )
    }
  })
  
  ## ---- Coordinates Table ---------
  
  output$coords <- renderTable({
    
    req(
      nrow(rv_digitize$xcal) == 2,
      nrow(rv_digitize$ycal) == 2,
      nrow(rv_digitize$points) > 0
    )
    
    data.frame(
      
      Point = seq_len(
        nrow(rv_digitize$points)
      ),
      
      X = round(
        x_transform(
          rv_digitize$points$x
        ),
        4
      ),
      
      Y = round(
        y_transform(
          rv_digitize$points$y
        ),
        4
      )
      
    )
    
  })
  
  
  #====== interpolation of digitized data  ==========
  # Generate waveform interpolated at 4-ms intervals, p-chip
  # a monotonicity-preserving Hermite interpolant
  
  interpolated_coords <- reactive({
    
    req(
      nrow(rv_digitize$xcal) == 2,
      nrow(rv_digitize$ycal) == 2,
      nrow(rv_digitize$points) >= 2
    )
    
    # Convert digitized points to calibrated coordinates
    df <- data.frame(
      X = x_transform(rv_digitize$points$x),
      Y = y_transform(rv_digitize$points$y)
    )
    
    # Remove invalid values
    df <- df[is.finite(df$X) & is.finite(df$Y), ]
    
    req(nrow(df) >= 2)
    
    # Sort by time
    df <- df[order(df$X), ]
    
    # Handle duplicate time coordinates
    df <- aggregate(Y ~ X, data = df, FUN = mean)
    df <- df[order(df$X), ]
    
    req(nrow(df) >= 2)
    
    # Reset time to start at zero
    time_original <- df$X - min(df$X)
    
    # Generate 4-ms intervals
    time_new <- seq(
      from = 0,
      to = floor(max(time_original) / 4) * 4,
      by = 4
    )
    
    # Shape-preserving cubic interpolation
    if (nrow(df) >= 3) {
      
      spline_fun <- splinefun(
        x = time_original,
        y = df$Y,
        method = "monoH.FC"
      )
      
      pressure_new <- spline_fun(time_new)
      
    } else {
      
      pressure_new <- approx(
        x = time_original,
        y = df$Y,
        xout = time_new,
        method = "linear"
      )$y
      
    }
    
    data.frame(
      Time_ms = round(time_new, 4),
      Pressure_mmHg = round(pressure_new, 4)
    )
    
  })
  
  
  
  
  #============= EXPORT  ===================
  
  # output$download <- downloadHandler(
  #   
  #   filename = function() {
  #     "reviewed_beats.csv"
  #   },
  #   
  #   content = function(file) {
  #     
  #     write.csv(
  #       beat_table(),
  #       file,
  #       row.names = FALSE
  #     )
  #     
  #   }
  #   
  # )
  
  #### for Xper2018 - multibeat
  fn_downloadxls_3 <- function(){
    
    req(regions$Pmax)
    req(pressure_static_plot())
    req(dpdt_plot_obj())
    req(compare_sb_obj())
    req(pv_results_obj())
    req(pressurePlot_obj()) ### input RV pressure/time plot
    req(overlayPlot_obj()) ### overlay of multiple beats selected
    req(regions)
    
    req(input$file)
    
    files_to_delete = character()
    
    P_RV_tmp = tempfile(fileext = ".png")
    files_to_delete = c(files_to_delete, P_RV_tmp)
    
    P_RV = pressure_static_plot()
    ggsave("P_RV.png", P_RV, height = 12, width = 15, units = "cm", dpi = 200)
    
    
    
    P_deriv = dpdt_plot_ggplot_obj()
    ggsave("P_deriv.png", P_deriv, height = 12, width = 15, units = "cm", dpi = 200)
    
    P_RV_compare_tmp = tempfile(fileext = ".png")
    files_to_delete = c(files_to_delete, P_RV_compare_tmp)
    
    P_RV_compare = compare_sb_obj()
    ggsave("P_RV_compare.png", P_RV_compare, height = 12, width = 15, units = "cm", dpi = 200)
    
    ### PV loop figure
    P_RV_pv_tmp = tempfile(fileext = ".png")
    files_to_delete = c(files_to_delete, P_RV_pv_tmp)
    
    P_RV_pv = pv_results_obj()
    ggsave("P_RV_pv.png", P_RV_pv, height = 12, width = 15, units = "cm", dpi = 200)
    
    ### beat selection figures
    P_rv_press_tmp = tempfile(fileext = ".png")
    files_to_delete = c(files_to_delete, P_rv_press_tmp)
    
    P_rv_press = pressurePlot_obj()
    ggsave("P_rv_press.png", P_rv_press, height = 9, width = 30, units = "cm", dpi = 200)
    
    P_rv_beat_select_tmp = tempfile(fileext = ".png")
    files_to_delete = c(files_to_delete, P_rv_beat_select_tmp)
    
    
    P_rv_beat_select = overlayPlot_obj()
    ggsave("P_rv_beat_select.png", P_rv_beat_select, height = 12, width = 12, units = "cm", dpi = 200)
    
    #RV_press = RV_press_xls()
    single_beat = beat_dpdt()
    single_beat = single_beat %>% 
      select(time, pressure, y_filter, dpdt, dpdt2, dpdt3)
    
    pv_loop_data = RV_pv_loop_xls()
    pv_loop_data = pv_loop_data %>% 
      select(t_pv_est, vol_t_est, vol_t, vol_t_adj, press_t) 
    
    if (is.na(input$stroke_volume)) {
      pv_loop_data = pv_loop_data %>% 
        mutate(vol_t = NA, 
               vol_t_adj = NA)
    }
    
    if (is.na(input$EDV)) {
      pv_loop_data = pv_loop_data %>% 
        mutate(vol_t_adj = NA)
    }
    
    names(pv_loop_data) = c("time", "vol_t_est", "vol_t_sv", "vol_t_edv", "pressure")
    
    RV_press = single_beat
    
    ### dataframe with selected individual beats
    single_beat_avg = rv$overlay_df
    
    single_beat_avg = single_beat_avg %>%
      relocate(RVP, .after = time)
    single_beat_avg = single_beat_avg[single_beat_avg$RVP != "NaN",]
    
    data_table = data.frame(Delta_t = input$delta_t_3,
                            fc_isomax = input$fc_sb,
                            Pmax = regions$Pmax, 
                            max_RVP = regions$max_RVP, 
                            RV_ESP = regions$RV_ESP,
                            RV_EDP = regions$RV_EDP, 
                            Pinf = regions$Pinf,
                            max_dpdt = regions$max_dpdt_value, 
                            min_dpdt = regions$min_dpdt_value, 
                            AsyI = regions$AsyI,
                            sys_left_index = regions$con_start/input$delta_t_3, 
                            sys_right_index = regions$con_end/input$delta_t_3, 
                            dia_left_index = regions$rel_start/input$delta_t_3, 
                            dia_right_index = regions$rel_end/input$delta_t_3
    )
    
    data_table_rv = data.frame(Pmax = regions$Pmax, 
                               Pmax_2nd_sb = regions$Pmax_2nd, 
                               piecewise_sb = regions$Pmax_piecewise
    )
    
    ### data tables for PV loop sheet
    
    Pmax_used = input$Pmax_PV
    if (Pmax_used == "RV IsoMax"){
      Pmax_value = regions$Pmax
    } else if (Pmax_used == "2nd Deriv") {
      Pmax_value = regions$Pmax_2nd
    } else {
      Pmax_value = regions$Pmax_piecewise
    }
    
    data_table_pv_input = data.frame(Delta_t = input$delta_t_3,
                                     Method = input$Pmax_PV,
                                     Pmax = Pmax_value, 
                                     RV_ESP = regions$RV_ESP,
                                     #min_RVP = input$min_RVP,
                                     RV_EDP = regions$RV_EDP, 
                                     stroke_volume = input$stroke_volume,
                                     EDV = input$EDV
    )
    
    data_table_pv_rv_press = data.frame(Ees_Ea = regions$EesEa,
                                        RVEF_cath = round((1-regions$RV_ESP/regions$Pmax)*100,2)
                                        
    )
    
    data_table_pv_rv_sv = data.frame(Ees = regions$Ees,
                                     Ea = regions$Ea,
                                     ESV_cath = regions$ESV_cath,
                                     EDV_cath = regions$EDV_cath,
                                     Eed_cath = regions$Eed_cath,
                                     alpha_cath = regions$alpha_cath,
                                     beta_cath = regions$beta_cath
    )
    
    data_table_pv_rv_imag = data.frame(ESV_imag = regions$ESV_imag,
                                       RVEF_imag = regions$RVEF_imag,
                                       Eed_imag = regions$Eed_vol,
                                       alpha_imag = regions$alpha_imag,
                                       beta_imag = regions$beta_imag
    )
    
    ### data tables for single-beat selection
    data_table_beat_select = data.frame(Delta_t = input$delta_t_3,
                                        fc = input$fc 
                                        #time_shift = input$shift_beat
                                        #min_RVP = input$min_RVP,
                                        
    )
    
    check_box_select = t(input$beatTable_rows_selected)
    check_box_select = data.frame(check_box_select)
    names(check_box_select) = grep("^b", names(single_beat_avg), value = TRUE)
    
    #browser()
    
    my_workbook <- createWorkbook()
    
    addWorksheet(
      wb = my_workbook, 
      sheetName = "PV loop"
    )
    
    addWorksheet(
      wb = my_workbook, 
      sheetName = "RV IsoMax"
    )
    
    addWorksheet(
      wb = my_workbook, 
      sheetName = "Beat Selection"
    )
    
    ### set column widths for the different sheets
    setColWidths(
      my_workbook, 
      "PV loop", 
      cols = 1:4, 
      widths = c(10,10,9, 9)
    )
    
    setColWidths(
      my_workbook, 
      "RV IsoMax", 
      cols = 1:4, 
      widths = c(10,10,9, 9)
    )
    
    setColWidths(
      my_workbook, 
      "Beat Selection", 
      cols = 1:4, 
      widths = c(10,10,9, 9)
    )
    
    ### write the file name at the top of each sheet
    
    writeData(
      my_workbook, 
      sheet = "PV loop", 
      c(paste("Subject: ", input$file$name, sep = "")), 
      startRow = 1, 
      startCol = 1
    )
    
    writeData(
      my_workbook, 
      sheet = "RV IsoMax", 
      c(paste("Subject: ", input$file$name, sep = "")), 
      startRow = 1, 
      startCol = 1
    )
    
    writeData(
      my_workbook, 
      sheet = "Beat Selection", 
      c(paste("Subject: ", input$file$name, sep = "")), 
      startRow = 1, 
      startCol = 1
    )
    
    ### writes the data and figures for PV loop
    
    writeData(
      my_workbook,
      sheet = "PV loop",
      c(paste("Inputs")),
      startRow = 3,
      startCol = 1
    )
    
    writeData(
      my_workbook,
      sheet = "PV loop",
      data_table_pv_input,
      startRow = 4,
      startCol = 1
    )
    
    writeData(
      my_workbook,
      sheet = "PV loop",
      c(paste("RV function (pressure-only)")),
      startRow = 7,
      startCol = 1
    )
    
    writeData(
      my_workbook,
      sheet = "PV loop",
      data_table_pv_rv_press,
      startRow = 8,
      startCol = 1
    )
    
    writeData(
      my_workbook,
      sheet = "PV loop",
      c(paste("RV function (stroke volume based)")),
      startRow = 11,
      startCol = 1
    )
    
    writeData(
      my_workbook,
      sheet = "PV loop",
      data_table_pv_rv_sv,
      startRow = 12,
      startCol = 1
    )
    
    writeData(
      my_workbook,
      sheet = "PV loop",
      c(paste("RV function (imaging based with EDV)")),
      startRow = 15,
      startCol = 1
    )
    
    writeData(
      my_workbook,
      sheet = "PV loop",
      data_table_pv_rv_imag,
      startRow = 16,
      startCol = 1
    )
    
    writeData(
      my_workbook,
      sheet = "PV loop",
      pv_loop_data,
      startRow = 19,
      startCol = 1
    )
    
    
    
    insertImage(
      my_workbook,
      sheet = "PV loop",
      "P_RV_pv.png",
      width = 10.19,
      height = 8.18,
      #width = 12,
      #height = 15,
      startRow = 3,
      startCol = 9,
      units = "cm",
      dpi = 200
    )
    
    
    ### writes the data for the RV IsoMax sheet
    writeData(
      my_workbook,
      sheet = "RV IsoMax",
      data_table,
      startRow = 3,
      startCol = 1
    )
    
    writeData(
      my_workbook, 
      sheet = "RV IsoMax", 
      c(paste("Single-beat method Comparison")), 
      startRow = 6, 
      startCol = 1
    )
    
    
    writeData(
      my_workbook,
      sheet = "RV IsoMax",
      data_table_rv,
      startRow = 7,
      startCol = 1
    )

    
    writeData(
      my_workbook, 
      sheet = "RV IsoMax", 
      single_beat,
      startRow = 10, 
      startCol = 1
    )
    
    insertImage(
      my_workbook,
      sheet = "RV IsoMax",
      "P_RV.png",
      width = 10.19,
      height = 8.18,
      startRow = 6,
      startCol = 12,
      units = "cm",
      dpi = 200
    )
    
    
    insertImage(
      my_workbook,
      sheet = "RV IsoMax",
      "P_deriv.png", #file = png_file, #"P_deriv.png",
      width = 10.19,
      height = 8.18,
      #width = 12,
      #height = 15,
      startRow = 21,
      startCol = 12,
      units = "cm",
      dpi = 200
    )
    
    insertImage(
      my_workbook,
      sheet = "RV IsoMax",
      "P_RV_compare.png",
      width = 10.19,
      height = 8.18,
      #width = 12,
      #height = 15,
      startRow = 37,
      startCol = 12,
      units = "cm",
      dpi = 200
    )
    
    ### writes out the Beat Selection 
    writeData(
      my_workbook,
      sheet = "Beat Selection",
      data_table_beat_select,
      startRow = 3,
      startCol = 1
    )
    
    writeData(
      my_workbook,
      sheet = "Beat Selection",
      c(paste("Beats Selected to average")),
      startRow = 6,
      startCol = 1
    )
    
    writeData(
      my_workbook,
      sheet = "Beat Selection",
      check_box_select,
      startRow = 7,
      startCol = 1
    )
    
    writeData(
      my_workbook,
      sheet = "Beat Selection",
      c(paste("Single-beat Selection")),
      startRow = 10,
      startCol = 1
    )
    
    writeData(
      my_workbook,
      sheet = "Beat Selection",
      single_beat_avg,
      startRow = 11,
      startCol = 1
    )
    
    
    insertImage(
      my_workbook,
      sheet = "Beat Selection",
      "P_rv_press.png",
      width = 21.7932,
      height = 6.5278,
      startRow = 6,
      startCol = dim(single_beat_avg)[2]+1,
      units = "cm",
      dpi = 200
    )
    
    insertImage(
      my_workbook,
      sheet = "Beat Selection",
      "P_rv_beat_select.png",
      width = 8.16,
      height = 8.16,
      #width = 12,
      #height = 15,
      startRow = 19,
      startCol = dim(single_beat_avg)[2]+1,
      units = "cm",
      dpi = 200
    )
    
    
    #unlink(files_to_delete)
    
    
    file_name_save = fn_downloadxlsname_3()
    
    saveWorkbook(my_workbook, fn_downloadxlsname_3(), overwrite = TRUE)
    #saveWorkbook(my_workbook, report_path, overwrite = TRUE)
    
    # return(my_workbook)
  } 
  
  
  
  
  ##### Downloading data as an excel file for Xper2018 - multibeat
  fn_downloadxlsname_3 <- function(){
    
    req(input$file)
    #req(input$col_select_3)
    col_name = input$col_select_3
    if (col_name == ""){
      col_name = "RV"
    }
    file_name_test = input$file$name
    #file_names_split = strsplit(file_name_test, "[.]")
    
    return(paste0(tools::file_path_sans_ext(input$file$name),'_SB_', 
                  col_name, '_', as.Date(Sys.time(), '%Y-%m-%d', tz="Europe/Stockholm"), '.xlsx'))
  }
  
  
  #### Download the xls file for Xper2018 multibeat--------------------
  
  output$download <- downloadHandler(
    
    filename = function() {
      fn_downloadxlsname_3()
    },
    
    content = function(file) {
      
      # Generate the original Excel report
      fn_downloadxls_3()
      
      # Identify the generated file
      source_file <- fn_downloadxlsname_3()
      
      # Verify that it exists
      if (!file.exists(source_file)) {
        stop(
          paste("Excel report not found:", source_file)
        )
      }
      
      # Copy to Shiny's download destination
      success <- file.copy(
        from = source_file,
        to = file,
        overwrite = TRUE
      )
      
      if (!success) {
        stop("Failed to copy Excel report.")
      }
      
    },
    
    contentType =
      "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
    
  )
  
  # 
  # output$download <- downloadHandler(
  #   filename = fn_downloadxlsname_3, 
  #   content = function (file) {
  #     # if (is.null(regions$Pmax)) {
  #     #   showNotification(
  #     #     "Single-beat calculation has not been completed.", 
  #     #     type = "error", 
  #     #     duration = 5
  #     #   )
  #     #   
  #     #   stop("Pmax not calculated")
  #     # }
  #     fn_downloadxls_3()
  #     file.copy(fn_downloadxlsname_3(), file, overwrite = T)
  #     #file.copy(report_path, file, overwrite = T)
  #   }
  # )
  
  
  #### export digitized coordinates ========
  ## ---- Export Interpolated Coordinates ----
  
  output$download_interpolated <- downloadHandler(
    
    filename = function() {
      
      req(input$image)
      
      base_name <- tools::file_path_sans_ext(
        basename(input$image$name)
      )
      
      paste0(base_name, "_digitize.xlsx")
    },
    
    content = function(file) {
      
      openxlsx::write.xlsx(
        interpolated_coords(),
        file = file,
        sheetName = "RV_Pressure",
        rowNames = FALSE,
        overwrite = TRUE
      )
      
    },
    
    contentType = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
    
  )
  
}

shinyApp(ui, server)
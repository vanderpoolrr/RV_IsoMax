# Author: Rebecca R. Vanderpool
# Date 2021-11-15
# Contact: Rebecca.vanderpool@osumc.edu
# 
# This is a Shiny web application to perform single-beat analysis on 
# RV pressure waveforms in patients with Pulmonary Hypertension. 
#
# 
#

library(shiny)
library(tidyverse)
library(readxl)
library(pracma)
library(ggpubr)
library(signal)
library(cowplot)
library(viridis)
library(openxlsx)

cols = toupper(magma(22))
report_path <- tempfile(fileext = ".xlsx")

# Define UI for uploading files and then walking through the analysis. 
ui <- fluidPage(

    # Application title
    titlePanel("RV IsoMax: A single-beat analysis program for RV pressure waveforms"),

    # Sidebar with a slider input for number of bins 
    sidebarLayout(
        sidebarPanel(
            helpText("Upload an Excel file with the single-beat RV pressure data."),
            helpText("Column A: Time in ms"),
            helpText("Column B: Pressure in mmHg"),
            # Input: Select a file ----
            fileInput("file1", "Choose *.xlsx File",
                      multiple = FALSE,
                      accept = c("xlsx",
                                 "xls",
                                 ".xlsx")),
            
            ### Displays the sheets in the uploaded excel file
            uiOutput("sheets_1"), 
            
            # Input: Select separator ----
            selectInput("sheet_select", "Select xls Sheet to analyze",
                         NULL),

            # Input: Select separator ----
            # radioButtons("sheets", "Sheet Names",
            #              choices = c("Sheet 1" = 1,
            #                          "Sheet 2" = 2),
            #              selected = 1),
            # Horizontal line ----
            tags$hr(),
            #### Variable for setting delta_t
            numericInput("delta_t", "Interpolated time step:", step = 0.001, value = 0.004),
            # Horizontal line ----
            tags$hr(),
            actionButton("single_beat_btn", "Reset Analysis"), 
            
            # Horizontal line ----
            tags$hr(),
            #### Button to download data as a new excel file with figures
            h3("Download Analysis as an excel file"),
            
            downloadButton("btn_downloadData_xls", "Download Excel") 
            
            
        ),

        # Show a plot of the generated distribution
        mainPanel(
           h3("RV IsoMax Results"),             
           # Output: Data file ----
           helpText("Semi-automatic estimation of Pmax from an RV pressure 
                    waveform."), 
           helpText("Verify the results to ensure proper estimates of Pmax."), 
           
           # Horizontal line ----
           tags$hr(),
           
           
           
           #### Displays the plots
           h4("RV pressure plot with single-beat"), 
           
           helpText("Results from sinusoidal fit with: P = a +b * sin(c*t + d)"), 
           helpText("Color guide - RV waveform: black line, Sinusoidal Fit: purple line"), 
           helpText("Contraction and Relaxation regions: blue points"), 
           helpText("Vertical lines: derivative derived landmarks."), 
           tags$hr(), 
           
           #### Figure of the RV pressure and Sinusoidal fit
           div(class = "row", 
               div(class = "col-xs-9", style = list("padding-right: 2px;"), 
                   plotOutput("contents")), 
               div(class = "col-xs-2", style = list("padding-right: 2px;"), 
                   numericInput("Pmax", "Pmax", step = 0.01, value = NA)),
               div(class = "col-xs-2", style = list("padding-right: 2px;"), 
                   numericInput("max_RVP", "max RVP", step = 0.01, value = NA)),
               div(class = "col-xs-2", style = list("padding-right: 2px;"), 
                   numericInput("RV_ESP", "RV ESP", step = 0.01, value = NA)),
               div(class = "col-xs-2", style = list("padding-right: 2px;"), 
                   numericInput("RV_EDP", "RV EDP", step = 0.01, value = NA)), 
               div(class = "col-xs-2", style = list("padding-right: 2px;"), 
                   numericInput("Pinf", "Pinf", step = 0.01, value = NA))
              
           ), 

           
           tags$hr(),           
           h4("Adjust contraction and relaxation regions (blue)"), 
           helpText("Slider numbers correspond to index"),
           # Copy the line below to make a slider range 

               uiOutput("sys_range", label = "Isocontract Range", min = 0, 
                        max = 100, value = c(40, 60), width = '100%'),
               
               uiOutput("dia_range", label = h3("Isorelaxation Range"), min = 0, 
                        max = 100, value = c(40, 60)),

           h4("Derivative Plots"), 
           div(class = "row", 
               div(class = "col-xs-9", style = list("padding-right: 2px;"), 
                    plotOutput("deriv_plots")), 
               div(class = "col-xs-2", style = list("padding-right: 2px;"), 
                   numericInput("dPdt_max", "Max dP/dt", step = 0.01, value = NA), 
                   numericInput("dpdt_min", "Min dP/dt", step = 0.01, value = NA)
                   
               )
            ),
           
           
           
           # Horizontal line ----
           tags$hr(), 
           
           h3("Results Table"), 
           
           tableOutput("out_dataTable"),
           
           tags$hr(), 
           
           helpText("Coefficients used in the sinusoidal fit with: P = a +b * sin(c*t + d)"), 
           div(class = "row",
               div(class = "col-xs-3", sytyle = list("papdding-right: 2px;"), 
                   numericInput("a", "A", step = 0.01, value = NA)), 
               div(class = "col-xs-3", sytyle = list("papdding-right: 2px;"), 
                   numericInput("b", "B", step = 0.01, value = NA)), 
               div(class = "col-xs-3", sytyle = list("papdding-right: 2px;"), 
                   numericInput("c", "C", step = 0.01, value = NA)), 
               div(class = "col-xs-3", sytyle = list("papdding-right: 2px;"), 
                   numericInput("d", "D", step = 0.01, value = NA)) 
           ),
           
           tags$hr()
           

           
        )
    )
)

# Define server logic required to draw a histogram
server <- function(input, output, session) {

    
    
    #### update dropdown for Sheet names
    observe({
        #x = input$sheets
        req(input$file1)
        xlsx_file = input$file1$datapath
        sheet_names = excel_sheets(xlsx_file)
        updateSelectInput(session, "sheet_select", choices = sheet_names)
        

    })
    
    output$out_dataTable = renderTable({
        req(input$file1)
        req(input$sheet_select)
        data_table = data.frame(Delta_t = input$delta_t, 
                                Pmax = input$Pmax, 
                                max_RVP = input$max_RVP, 
                                RV_ESP = input$RV_ESP,
                                RV_EDP = input$RV_EDP, 
                                Pinf = input$Pinf,
                                max_dpdt = input$dPdt_max, 
                                min_dpdt = input$dpdt_min, 
                                sys_left_index = input$Slider[1]/input$delta_t, 
                                sys_right_index = input$Slider[2]/input$delta_t, 
                                dia_left_index = input$Slider2[1]/input$delta_t, 
                                dia_right_index = input$Slider2[2]/input$delta_t
        )
    })

    RV_press_xls <- reactive({
        
        # input$file1 will be NULL initially. After the user selects
        # and uploads a file, the rest will execute.
        
        input$single_beat_btn #### action button for calculating 
        
        req(input$file1)
        req(input$sheet_select)
        
        
        xlsx_file = input$file1$datapath
        sheet_names = excel_sheets(xlsx_file)
        sheet_input = input$sheet_select
        RV_press = readxl::read_xlsx(xlsx_file,  sheet_input)
        
        names(RV_press)[1] = "x"
        names(RV_press)[2] = "Curve1"
        
        RV_press = RV_press %>%
            select(x, Curve1) %>%
            mutate(time_sec = (x-min(x))/1000,
                   dpdt = c(diff(Curve1)/diff(x),NA))
        
        return(RV_press)
        
        
        
    })
    
    single_beat_xls <- reactive({
        
        # input$file1 will be NULL initially. After the user selects
        # and uploads a file, head of that data file by default,
        # or all rows if selected, will be shown.
        
        input$single_beat_btn #### action button for calculating 
        
        req(input$file1)
        
        RV_press = RV_press_xls()
        
        
        RV_press = RV_press %>% 
            select(x, Curve1) %>%
            mutate(time_sec = (x-min(x))/1000, 
                   dpdt = c(diff(Curve1)/diff(x),NA)) 
        
        # delta_t = 0.004
        delta_t = input$delta_t
        
        time_in = as.numeric(unlist(RV_press$time_sec))
        press_in = as.numeric(unlist(RV_press[2]))
        x_new = seq(0, max(time_in), delta_t)
        
        
        #### Condition the digitized data
        single_beat = as.data.frame(approx(x = time_in, y = press_in, xout = x_new))
        bf = butter(3,1/10, type = 'low')
        
        single_beat = single_beat %>% 
            mutate(y_filter = filtfilt(bf, single_beat$y))
        
        single_beat = single_beat %>% 
            mutate(dpdt = c(diff(y_filter)/delta_t, NA), 
                   dpdt2 = c(diff(dpdt)/delta_t, NA), 
                   dpdt3 = c(diff(dpdt2)/delta_t, NA))
        
        #max(single_beat$dpdt, na.rm = TRUE)
        
        #single_beat$y_filter <- filtfilt(bf, single_beat$y)
        #single_beat$dpdt = c(diff(single_beat$y_filter)/delta_t, NA)
        
        fraction_waveform = round(dim(single_beat)[1]/5, 0)
        
        #### Analyze waveforms for indices
        dpdt_index = c(which.max(single_beat$dpdt), which.min(single_beat$dpdt))
        
        if ( dpdt_index[1] == 1) {
            dpdt_index[1] = 10 + which.max(single_beat$dpdt[10:dim(single_beat)[1]])-1
        }
        
        beat_fraction = dpdt_index[1]+fraction_waveform
        if ( beat_fraction > dpdt_index[1]) {
            dpdt_index[2] = beat_fraction + which.min(single_beat$dpdt[beat_fraction:dim(single_beat)[1]])-1
        }
        
        if ( dpdt_index[2] == dim(single_beat)[1]-1) {
            dpdt_index[2] = dpdt_index[1] + which.min(single_beat$dpdt[dpdt_index[1]:(dim(single_beat)[1]-10)])-1
        }
        
        
        ##### max and min from dP2/dt2
        max_peaks = findpeaks(single_beat$dpdt2)[,2]
        min_peaks = findpeaks(-single_beat$dpdt2)[,2]
        dpdt2_index = c(rev(max_peaks[which(max_peaks < dpdt_index[1])])[1], ## max dP2/dt2 before max dP/dt
                        min_peaks[which(min_peaks > dpdt_index[1])][1], ## min dP2/dt2 after max dP/dt
                        rev(min_peaks[which(min_peaks < dpdt_index[2])])[1], ## min dP2/dt2 before min dP/dt
                        max_peaks[which(max_peaks > dpdt_index[2])][1]) ## min dP2/dt2 before min dP/dt
        
        
        #### max peak in dP3/dt3 before the first dp2/dt2 index
        max_peaks_3 = findpeaks(single_beat$dpdt3)[,2]
        dpdt3_index = c(rev(max_peaks_3[which(max_peaks_3 < dpdt2_index[1])])[1]) ## max dP3/dt3 before first dP2/dt2 index
        
        fit_index = c(dpdt3_index,dpdt_index[1], dpdt_index[2], dpdt2_index[4])
        
        #if (input$Slider[1] == 0) {
            updateSliderInput(inputId = "Slider", min = 1*input$delta_t, max = dim(single_beat)[1]*input$delta_t, value = c(fit_index[1:2])*input$delta_t, step = input$delta_t)
            updateSliderInput(inputId = "Slider2", min = 1*input$delta_t, max = dim(single_beat)[1]*input$delta_t, value = c(fit_index[3:4])*input$delta_t, step = input$delta_t)
            # updateSliderInput(inputId = "Slider", min = 1*input$delta_t, max = dim(single_beat)[1]*input$delta_t, value = c(fit_index[1:2])*input$delta_t, step = input$delta_t)
            # updateSliderInput(inputId = "Slider2", min = 1, max = dim(single_beat)[1], value = c(fit_index[3:4]))
            # updateSliderInput(inputId = "x2", value = 0)
            # updateSliderInput(inputId = "x3", value = 0)
        #}

        
        return(single_beat)
        
        
        
    })
    
    output$sys_range <- renderUI({
        #req(input$data)
        sliderInput("Slider", h5("Contraction Fit Region"), min = 0, max = 120, value = c(0, 1), 
                    step = 1, width = "80%", ticks = TRUE, pre = "Time ")
    })

    output$dia_range <- renderUI({
        #req(input$data)
        sliderInput("Slider2", h5("Relaxation Fit Region"), min = 0, max = 120, value = c(0, 1), 
                    step = 1, width = "80%", ticks = TRUE, pre = "Time ")
    })
    
    #### Function for creating the main RV pressure figure with sinusoidal fit
    fn_RV_plot <- reactive({
        
        req(input$file1)
        #delta_t = 0.004
        delta_t = input$delta_t
        RV_press = RV_press_xls()
        
        single_beat = single_beat_xls()
        
        fraction_waveform = round(dim(single_beat)[1]/5, 0)
        
        #### Analyze waveforms for indices
        dpdt_index = c(which.max(single_beat$dpdt), which.min(single_beat$dpdt))
        
        if ( dpdt_index[1] == 1) {
            dpdt_index[1] = 10 + which.max(single_beat$dpdt[10:dim(single_beat)[1]])-1
        }
        
        
        beat_fraction = dpdt_index[1]+fraction_waveform
        
        max_dpdt_index = dpdt_index[1]
        if ( beat_fraction > max_dpdt_index) {
            #print("test")
            dpdt_index[2] = beat_fraction + which.min(single_beat$dpdt[beat_fraction:dim(single_beat)[1]])-1
        }
        
        dpdt_length = dim(single_beat)[1]-1
        if ( dpdt_index[2] == dpdt_length) {
            dpdt_index[2] = dpdt_index[1] + which.min(single_beat$dpdt[dpdt_index[1]:(dim(single_beat)[1]-10)])-1
        }
        
        ##### max and min from dP2/dt2
        max_peaks = findpeaks(single_beat$dpdt2)[,2]
        min_peaks = findpeaks(-single_beat$dpdt2)[,2]
        dpdt2_index = c(rev(max_peaks[which(max_peaks < dpdt_index[1])])[1], ## max dP2/dt2 before max dP/dt
                        min_peaks[which(min_peaks > dpdt_index[1])][1], ## min dP2/dt2 after max dP/dt
                        rev(min_peaks[which(min_peaks < dpdt_index[2])])[1], ## min dP2/dt2 before min dP/dt
                        max_peaks[which(max_peaks > dpdt_index[2])][1]) ## min dP2/dt2 before min dP/dt
        
        
        #### max peak in dP3/dt3 before the first dp2/dt2 index
        max_peaks_3 = findpeaks(single_beat$dpdt3)[,2]
        dpdt3_index = c(rev(max_peaks_3[which(max_peaks_3 < dpdt2_index[1])])[1]) ## max dP3/dt3 before first dP2/dt2 index
        

        # fit_index = c(input$Slider, input$Slider2)
        fit_index = c(input$Slider, input$Slider2)/input$delta_t

        ##### Sinusoidal Fit for the data
        T_0 = dim(single_beat)[1]*delta_t;
        a = 60;
        b = 55;
        c = 2*pi/(T_0)/(.8);
        d = -0.4*(2*pi);
        
        # print("start try")
        # try(nls(y~a+b*sin(c*x+d), data=single_beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),
        #                                            c("x", "y")], 
        #         start = list(a = a, 
        #                      b = b, 
        #                      c = c, 
        #                      d = d)), FALSE)
        #print(.Last.value)
        
        if(class(try(nls(y~a+b*sin(c*x+d), data=single_beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),
                                                            c("x", "y")], 
                         start = list(a = a, 
                                      b = b, 
                                      c = c, 
                                      d = d)), silent = TRUE)) == "try-error"){
          Pmax_converge = FALSE
          #print(paste("Pmax converged: ", Pmax_converge))
        }else{
          Pmax_converge = TRUE
          #print(paste("Pmax converged: ", Pmax_converge))
        }
        
        #print("testing try")
        
        if (Pmax_converge == TRUE) {
        fit.nls = nls(y~a+b*sin(c*x+d), data=single_beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),
                                                         c("x", "y")], 
                      start = list(a = a, 
                                   b = b, 
                                   c = c, 
                                   d = d))
        
        #print(paste("Pmax was fitted: ", fit.nls[["convInfo"]][["isConv"]]))
        
        
        fit_values = data.frame(nlsfit = summary(fit.nls)[["coefficients"]][,1])
        
        a_fit = fit_values['a',]
        b_fit = fit_values['b',]
        c_fit = fit_values['c',]
        d_fit = fit_values['d',]
        x_fit = seq(single_beat$x[fit_index[1]-5], single_beat$x[fit_index[4]+5], delta_t)
        
        updateNumericInput(session, "a", value = round(a_fit,2))
        updateNumericInput(session, "b", value = round(b_fit))
        updateNumericInput(session, "c", value = round(c_fit))
        updateNumericInput(session, "d", value = round(d_fit))
        
        p_fit = a_fit+b_fit*sin(c_fit*x_fit+d_fit)
        Pmax = max(p_fit); 
        Pmax_index = which.max(p_fit)
        RV_EDP = single_beat$y_filter[dpdt3_index]
        Pinf = single_beat$y_filter[dpdt2_index[2]]
        RV_ESP = single_beat$y_filter[dpdt2_index[3]]
        max_RVP = max(single_beat$y_filter, na.rm = TRUE)
        dPdt_values = single_beat$dpdt[dpdt_index]
        updateNumericInput(session, "Pmax", value = round(Pmax,2))
        updateNumericInput(session, "RV_EDP", value = round(RV_EDP,2))
        updateNumericInput(session, "max_RVP", value = round(max_RVP,2))
        updateNumericInput(session, "Pinf", value = round(Pinf,2))
        updateNumericInput(session, "RV_ESP", value = round(RV_ESP,2))
        updateNumericInput(session, "dPdt_max", value = round(dPdt_values[1],2))
        updateNumericInput(session, "dpdt_min", value = round(dPdt_values[2],2))
        
        
        single_beat_fit = data.frame(x = x_fit, 
                                     y = p_fit)
        
        
        #### Plot the data
        P0 = RV_press %>% 
            ggscatter(x = "time_sec", y = "Curve1", 
                      xlab = "Time (s)", 
                      ylab = "Pressure (mmHg)", 
                      col = "white", #cols[16]
                      
            ) + 
            geom_line(linewidth = 1) + 
            #geom_point(data = single_beat, 
            #           mapping = aes(x = x, y = y),  color = "red") + 
            geom_line(data = single_beat, 
                      mapping = aes(x = x, y = y_filter),  color = "black") + #cols[15]
            geom_hline(yintercept = 0) +
            geom_vline(xintercept = single_beat$x[dpdt_index], col = cols[3])+ 
            geom_vline(xintercept = single_beat$x[dpdt2_index], col = cols[8])+ 
            geom_vline(xintercept = single_beat$x[dpdt3_index], col = cols[14])+
            ggtitle(paste("Pmax estimate -", round(Pmax, 2), ", max RVP -", round(max_RVP, 2))) +
            geom_line(data = single_beat_fit, 
                      mapping = aes(x = x, 
                                    y = y),  col = cols[11], linewidth = 2.5) + #shape = 8,
            geom_point(data = single_beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),], 
                       mapping = aes(x = x, 
                                     y = y), shape = 15, col = "lightskyblue", size = 2) +  #cols[1]
            geom_point(data = single_beat[c(dpdt3_index[1], dpdt2_index[2], dpdt2_index[3]),], 
                     mapping = aes(x = x, 
                                   y = y), shape = 4, col = "gray10", size = 2, stroke = 3)+
            geom_label(data=single_beat[c(dpdt3_index[1], dpdt2_index[2], dpdt2_index[3]),], 
                       mapping = aes(x = x, 
                                     y = y), label = c("RV EDP", "Pinf", "RV ESP"), 
                       hjust = c(1,0, 0), vjust = c(0, 1, 0)) + 
           geom_point(data = single_beat_fit[Pmax_index,], 
                     mapping = aes(x = x, 
                                   y = y), shape = 4, col = "gray10", size = 2, stroke = 3)+
            geom_label(data= single_beat_fit[Pmax_index,], 
                       mapping = aes(x = x, 
                                     y = y), label = c("Pmax"), 
                       hjust = c(1), vjust = c(1), fill = "thistle")
        
        if (max_RVP > Pmax) {
          P0 = P0 +
            annotate("label", x = max(single_beat$x, na.rm = TRUE),  #single_beat$x[dpdt_index[1]], 
                     y = single_beat$y_filter[dpdt_index[2]], fill = "thistle",
                     label = "Check Pmax fit  \nPmax < max RVP", 
                     size = 4, hjust = 1)
            
        }
        
        
        #P0
        
        P_left = RV_press %>% 
            ggscatter(x = "time_sec", y = "Curve1", 
                      xlab = "", 
                      ylab = "", 
                      col = "white" #cols[16]
            ) + 
            geom_line(linewidth = 1) + 
            #geom_point(data = single_beat, 
            #           mapping = aes(x = x, y = y),  color = "red") + 
            geom_line(data = single_beat, 
                      mapping = aes(x = x, y = y_filter),  color = cols[1]) + 
            geom_hline(yintercept = 0) +
            geom_vline(xintercept = single_beat$x[dpdt_index], col = cols[3])+ 
            geom_vline(xintercept = single_beat$x[dpdt2_index], col = cols[8])+ 
            geom_vline(xintercept = single_beat$x[dpdt3_index], col = cols[14])+
            geom_line(data = single_beat_fit, 
                      mapping = aes(x = x, 
                                    y = y),  col = cols[11], linewidth = 2.5) + #shape = 8,
            geom_point(data = single_beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),], 
                       mapping = aes(x = x, 
                                     y = y),shape = 15, col = "lightskyblue", size = 2)+ # , linewidth = 3
            xlim(single_beat$x[fit_index[1]]-0.05,single_beat$x[fit_index[2]]+0.04)+
            ggtitle("Contraction") +
            theme(axis.title.x=element_blank())#,,
                  #axis.text.x=element_blank())#,
                  #axis.ticks.x=element_blank())
        #P_left
        
        P_right = RV_press %>% 
            ggscatter(x = "time_sec", y = "Curve1", 
                      xlab = "", 
                      ylab = "", 
                      col = "white" #cols[16]
            ) + 
            geom_line(linewidth = 1) + 
            #geom_point(data = single_beat, 
            #           mapping = aes(x = x, y = y),  color = "red") + 
            geom_line(data = single_beat, 
                      mapping = aes(x = x, y = y_filter),  color = cols[1]) + 
            geom_hline(yintercept = 0) +
            geom_vline(xintercept = single_beat$x[dpdt_index], col = cols[3])+ 
            geom_vline(xintercept = single_beat$x[dpdt2_index], col = cols[8])+ 
            geom_vline(xintercept = single_beat$x[dpdt3_index], col = cols[14])+
            geom_line(data = single_beat_fit, 
                      mapping = aes(x = x, 
                                    y = y),  col = cols[11], linewidth = 2.5) + #shape = 8,
            geom_point(data = single_beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),], 
                       mapping = aes(x = x, 
                                     y = y), shape = 15, col = "lightskyblue", size = 2)+ #  , linewidth = 3
            xlim(single_beat$x[fit_index[3]]-0.01,single_beat$x[fit_index[4]]+0.1)+
          ggtitle("Relaxation") +
            theme(axis.title.x=element_blank())#,
                  #axis.text.x=element_blank(),
                  #axis.ticks.x=element_blank())
        #P_right
        } else {
          
          #print(paste("Pmax was not fitted: ", Pmax_converge))
          
          
          #fit_values = data.frame(nlsfit = summary(fit.nls)[["coefficients"]][,1])
          
          #a_fit = fit_values['a',]
         # b_fit = fit_values['b',]
          #c_fit = fit_values['c',]
          #d_fit = fit_values['d',]
          #x_fit = seq(single_beat$x[fit_index[1]-5], single_beat$x[fit_index[4]+5], delta_t)
          
          #updateNumericInput(session, "a", value = round(a_fit,2))
          #updateNumericInput(session, "b", value = round(b_fit))
          #updateNumericInput(session, "c", value = round(c_fit))
          #updateNumericInput(session, "d", value = round(d_fit))
          
          #p_fit = a_fit+b_fit*sin(c_fit*x_fit+d_fit)
          ##Pmax = max(p_fit); 
          RV_EDP = single_beat$y_filter[dpdt3_index]
          Pinf = single_beat$y_filter[dpdt2_index[2]]
          max_RVP = max(single_beat$y_filter, na.rm = TRUE)
          RV_ESP = single_beat$y_filter[dpdt2_index[3]]
          dPdt_values = single_beat$dpdt[dpdt_index]
          updateNumericInput(session, "Pmax", value = NA)
          updateNumericInput(session, "max_RVP", value = round(max_RVP))
          updateNumericInput(session, "RV_EDP", value = round(RV_EDP,2))
          updateNumericInput(session, "Pinf", value = round(Pinf,2))
          updateNumericInput(session, "RV_ESP", value = round(RV_ESP,2))
          updateNumericInput(session, "dPdt_max", value = round(dPdt_values[1],2))
          updateNumericInput(session, "dpdt_min", value = round(dPdt_values[2],2))
          
          
          #single_beat_fit = data.frame(x = x_fit, 
          #                             y = p_fit)
          
          
          #### Plot the data
          P0 = RV_press %>% 
            ggscatter(x = "time_sec", y = "Curve1", 
                      xlab = "Time (s)", 
                      ylab = "Pressure (mmHg)", 
                      col = "white" #cols[16]
            ) + 
            geom_line(linewidth = 1) + 
            #geom_point(data = single_beat, 
            #           mapping = aes(x = x, y = y),  color = "red") + 
            geom_line(data = single_beat, 
                      mapping = aes(x = x, y = y_filter),  color = cols[1]) + 
            geom_hline(yintercept = 0) +
            geom_vline(xintercept = single_beat$x[dpdt_index], col = cols[3])+ 
            geom_vline(xintercept = single_beat$x[dpdt2_index], col = cols[8])+ 
            geom_vline(xintercept = single_beat$x[dpdt3_index], col = cols[14])+
            ggtitle(paste("max RVP -", round(max_RVP, 2)))  +
            ##geom_line(data = single_beat_fit, 
            ##          mapping = aes(x = x, 
            ##                        y = y),  col = cols[11], linewidth = 2) + #shape = 8,
            geom_point(data = single_beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),], 
                       mapping = aes(x = x, 
                                     y = y), shape = 15, col = "lightskyblue", size = 2)+ #, linewidth = 3+ 
          geom_point(data = single_beat[c(dpdt3_index[1], dpdt2_index[2], dpdt2_index[3]),], 
                     mapping = aes(x = x, 
                                   y = y), shape = 4, col = "gray10", size = 2, stroke = 3)+
            geom_label(data=single_beat[c(dpdt3_index[1], dpdt2_index[2], dpdt2_index[3]),], 
                       mapping = aes(x = x, 
                                     y = y), label = c("RV EDP", "Pinf", "RV ESP"), 
                       hjust = c(1,0, 0), vjust = c(0, 1, 0))+
            annotate("label", x = 0,  #single_beat$x[dpdt_index[1]], 
                     y = single_beat$y_filter[dpdt_index[1]], 
                     label = "Not Converged\n1. Adjust relaxation\n2. Adjust contraction", 
                     size = 4, hjust = 0, fill = "thistle",)
          #P0
          
          P_left = RV_press %>% 
            ggscatter(x = "time_sec", y = "Curve1", 
                      xlab = "", 
                      ylab = "", 
                      col = "white" #cols[16]
            ) + 
            geom_line(linewidth = 1) + 
            #geom_point(data = single_beat, 
            #           mapping = aes(x = x, y = y),  color = "red") + 
            geom_line(data = single_beat, 
                      mapping = aes(x = x, y = y_filter),  color = cols[1]) + 
            geom_hline(yintercept = 0) +
            geom_vline(xintercept = single_beat$x[dpdt_index], col = cols[3])+ 
            geom_vline(xintercept = single_beat$x[dpdt2_index], col = cols[8])+ 
            geom_vline(xintercept = single_beat$x[dpdt3_index], col = cols[14])+
            ##geom_line(data = single_beat_fit, 
            ##          mapping = aes(x = x, 
            ##                        y = y),  col = cols[11], linewidth = 2) + #shape = 8,
            geom_point(data = single_beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),], 
                       mapping = aes(x = x, 
                                     y = y),shape = 15, col = "lightskyblue", size = 2)+ # , linewidth = 3
            xlim(single_beat$x[fit_index[1]]-0.05,single_beat$x[fit_index[2]]+0.04)+
            ggtitle("Contraction") +
            theme(axis.title.x=element_blank()) #,
                  #axis.text.x=element_blank(),
                  #axis.ticks.x=element_blank())
          #P_left
          
          P_right = RV_press %>% 
            ggscatter(x = "time_sec", y = "Curve1", 
                      xlab = "", 
                      ylab = "", 
                      col = "white" #cols[16]
            ) + 
            geom_line(linewidth = 1) + 
            #geom_point(data = single_beat, 
            #           mapping = aes(x = x, y = y),  color = "red") + 
            geom_line(data = single_beat, 
                      mapping = aes(x = x, y = y_filter),  color = cols[1]) + 
            geom_hline(yintercept = 0) +
            geom_vline(xintercept = single_beat$x[dpdt_index], col = cols[3])+ 
            geom_vline(xintercept = single_beat$x[dpdt2_index], col = cols[8])+ 
            geom_vline(xintercept = single_beat$x[dpdt3_index], col = cols[14])+
            ## geom_line(data = single_beat_fit, 
            ##           mapping = aes(x = x, 
            ##                         y = y),  col = cols[11], linewidth = 2) + #shape = 8,
            geom_point(data = single_beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),], 
                       mapping = aes(x = x, 
                                     y = y), shape = 15, col = "lightskyblue", size = 2)+ #  , linewidth = 3
            xlim(single_beat$x[fit_index[3]]-0.01,single_beat$x[fit_index[4]]+0.1)+
            ggtitle("Relaxation") +
            theme(axis.title.x=element_blank())#,
                  #axis.text.x=element_blank(),
                  #axis.ticks.x=element_blank())
        }
        
        
        P_zoom = plot_grid(P_left, P_right,  ncol = 2, align = 'v')
        
        P_press = plot_grid(P0, P_zoom,  ncol = 1, align = 'h')
        
        
        return(P_press)
        
        
        
    })
    
    
    #### Function for rendering plot to display in app
    output$contents <- renderPlot({

        P_press = fn_RV_plot() 
        
        return(P_press)
        
        
        
    })
    
    
    ##### for creating the deriavtive plot
    fn_deriv_plot <- reactive({
        
        req(input$file1)
        #delta_t = 0.004
        delta_t = input$delta_t
        
        
        #RV_press = RV_press_xls()
        
        single_beat = single_beat_xls()
        
        fraction_waveform = round(dim(single_beat)[1]/5, 0)
        
        #### Analyze waveforms for indices
        dpdt_index = c(which.max(single_beat$dpdt), which.min(single_beat$dpdt))
        
        if ( dpdt_index[1] == 1) {
            dpdt_index[1] = 10 + which.max(single_beat$dpdt[10:dim(single_beat)[1]])-1
        }
        
        
        beat_fraction = dpdt_index[1]+fraction_waveform
        if ( beat_fraction > dpdt_index[1]) {
            dpdt_index[2] = beat_fraction + which.min(single_beat$dpdt[beat_fraction:dim(single_beat)[1]])-1
        }
        
        dpdt_length = dim(single_beat)[1]-1
        if ( dpdt_index[2] == dpdt_length) {
            dpdt_index[2] = dpdt_index[1] + which.min(single_beat$dpdt[dpdt_index[1]:(dim(single_beat)[1]-10)])-1
        }
        
        ##### max and min from dP2/dt2
        max_peaks = findpeaks(single_beat$dpdt2)[,2]
        min_peaks = findpeaks(-single_beat$dpdt2)[,2]
        dpdt2_index = c(rev(max_peaks[which(max_peaks < dpdt_index[1])])[1], ## max dP2/dt2 before max dP/dt
                        min_peaks[which(min_peaks > dpdt_index[1])][1], ## min dP2/dt2 after max dP/dt
                        rev(min_peaks[which(min_peaks < dpdt_index[2])])[1], ## min dP2/dt2 before min dP/dt
                        max_peaks[which(max_peaks > dpdt_index[2])][1]) ## min dP2/dt2 before min dP/dt
        
        
        #### max peak in dP3/dt3 before the first dp2/dt2 index
        max_peaks_3 = findpeaks(single_beat$dpdt3)[,2]
        dpdt3_index = c(rev(max_peaks_3[which(max_peaks_3 < dpdt2_index[1])])[1]) ## max dP3/dt3 before first dP2/dt2 index
        
        ### Gets the new indices for the points to fit from the sliders        

        #fit_index = c(input$Slider, input$Slider2)
        fit_index = c(input$Slider, input$Slider2)/input$delta_t

        
        
        P1 = single_beat %>% 
            ggscatter(x = "x", y = "dpdt", 
                      xlab = "", 
                      ylab =  "", 
                      title = "dP/dt",
                      #ylim = c(0, 100)
                      color = "white", #cols[1], 
                      size = 1
            )+
            geom_line(linewidth = 1.5) + 
            geom_vline(xintercept = single_beat$x[dpdt_index], col = cols[3])+ 
            geom_vline(xintercept = single_beat$x[dpdt2_index], col = cols[8])+ 
            geom_vline(xintercept = single_beat$x[dpdt3_index], col = cols[14])+
            geom_point(data = single_beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),], 
                       mapping = aes(x = x, 
                                     y = dpdt), shape = 8, col = "lightskyblue", size = 2.5 ) #col = cols[21] 
        
        P2 = single_beat %>% 
            ggscatter(x = "x", y = "dpdt2", 
                      xlab = "", 
                      ylab = "", 
                      title = "d2P/dt2", 
                      color = "white", #cols[1], 
                      size = 1
                      #ylim = c(0, 100)
            )+ 
          geom_line(linewidth = 1.5) + 
            geom_vline(xintercept = single_beat$x[dpdt_index], col = cols[3])+ 
            geom_vline(xintercept = single_beat$x[dpdt2_index], col = cols[8])+ 
            geom_vline(xintercept = single_beat$x[dpdt3_index], col = cols[14])+
            geom_point(data = single_beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),], 
                       mapping = aes(x = x, 
                                     y = dpdt2), shape = 8, col = "lightskyblue", size = 2.5 )
        
        
        P3 = single_beat %>% 
            ggscatter(x = "x", y = "dpdt3", 
                      xlab = "Time (s)", 
                      ylab = "", 
                      title = "d3P/dt3", 
                      color = "white", #cols[1], 
                      size = 1
                      #ylim = c(0, 100)
            )+ 
          geom_line(linewidth = 1.5) + 
            geom_vline(xintercept = single_beat$x[dpdt_index], col = cols[3])+ 
            geom_vline(xintercept = single_beat$x[dpdt2_index], col = cols[8])+ 
            geom_vline(xintercept = single_beat$x[dpdt3_index], col = cols[14])+
            geom_point(data = single_beat[c(fit_index[1]:fit_index[2], fit_index[3]:fit_index[4]),], 
                       mapping = aes(x = x, 
                                     y = dpdt3), shape = 8, col = "lightskyblue", size = 2.5 )
        
        
        P_derivative = plot_grid(P1, P2,P3,  ncol = 1, align = 'v')
        
        
        
        return(P_derivative)
        
        
        
    })
    
    ##### for rendering the derivative plot
    output$deriv_plots <- renderPlot({
        
        
        P_derivative = fn_deriv_plot()
        
        return(P_derivative)
        
        
        
    })
    
    
    ##### Downloading data as an excel file
    fn_downloadxlsname <- function(){
        req(input$file1)
        req(input$sheet_select)
        file_name_test = input$file1$name
        
        return(paste0(sub('\\.xlsx$', '', input$file1$name),'_SBResults_', 
        input$sheet_select, '_', as.Date(Sys.time(), '%Y-%m-%d', tz="Europe/Stockholm"), '.xlsx'))
    }
    
    ## FN: fn_downloadxls 
    
    fn_downloadxls <- function(){
        
        req(fn_RV_plot())
        req(fn_deriv_plot())
        req(input$file1)
        
        P_RV = fn_RV_plot()
        ggsave("P_RV.png", P_RV, height = 12, width = 15, units = "cm", dpi = 200)
        
        P_deriv = fn_deriv_plot()
        ggsave("P_deriv.png", P_deriv, height = 12, width = 15, units = "cm", dpi = 200)
        
        RV_press = RV_press_xls()
        single_beat = single_beat_xls()
        
        data_table = data.frame(Delta_t = input$delta_t, 
                                Pmax = input$Pmax, 
                                max_RVP = input$max_RVP, 
                                RV_ESP = input$RV_ESP,
                                RV_EDP = input$RV_EDP, 
                                Pinf = input$Pinf,
                                max_dpdt = input$dPdt_max, 
                                min_dpdt = input$dpdt_min, 
                                sys_left_index = input$Slider[1]/input$delta_t, 
                                sys_right_index = input$Slider[2]/input$delta_t, 
                                dia_left_index = input$Slider2[1]/input$delta_t, 
                                dia_right_index = input$Slider2[2]/input$delta_t
                            )
        
        my_workbook <- createWorkbook()
        
        addWorksheet(
            wb = my_workbook, 
            sheetName = input$sheet_select
        )
        
        
        setColWidths(
            my_workbook, 
            1, 
            cols = 1:4, 
            widths = c(6,6,10, 10)
        )
        
        writeData(
            my_workbook, 
            sheet = 1, 
            c(paste("Subject: ", input$file1$name, sep = "")), 
            startRow = 1, 
            startCol = 1
        )
        
        writeData(
            my_workbook,
            sheet = 1,
            data_table,
            startRow = 3,
            startCol = 1
        )
        
        writeData(
            my_workbook, 
            sheet = 1, 
            RV_press,
            startRow = 6, 
            startCol = 1
        )
        
        writeData(
            my_workbook, 
            sheet = 1, 
            single_beat,
            startRow = 6, 
            startCol = 5
        )
        
        insertImage(
            my_workbook,
            sheet = 1,
            "P_RV.png",
            width = 10.19,
            height = 8.18,
            startRow = 6,
            startCol = 12,
            units = "cm",
            dpi = 200
        )
        
        # print(P_RV)
        # 
        # insertPlot(
        #     my_workbook,
        #     sheet = 1,
        #     width = 12,
        #     height = 15,
        #     startRow = 6,
        #     startCol = 12,
        #     units = "cm",
        #     dpi = 200
        # )
        
        # print(P_deriv)
        # 
        # insertPlot(
        #     my_workbook,
        #     sheet = 1,
        #     width = 12,
        #     height = 15,
        #     startRow = 6,
        #     startCol = 18,
        #     units = "cm",
        #     dpi = 200
        # )

        insertImage(
            my_workbook,
            sheet = 1,
            "P_deriv.png",
            width = 10.19,
            height = 8.18,
            #width = 12,
            #height = 15,
            startRow = 21,
            startCol = 12,
            units = "cm",
            dpi = 200
        )
        
       
        file_name_save = fn_downloadxlsname()
        
         saveWorkbook(my_workbook, fn_downloadxlsname(), overwrite = TRUE)
        #saveWorkbook(my_workbook, report_path, overwrite = TRUE)

        # return(my_workbook)
    } 
    
    
    #### Download the xls file --------------------
    
    output$btn_downloadData_xls <- downloadHandler(
        filename = fn_downloadxlsname, 
        content = function (file) {
            fn_downloadxls()
             file.copy(fn_downloadxlsname(), file, overwrite = T)
            #file.copy(report_path, file, overwrite = T)
        }
    )
    
    
    
    
    
}

# Run the application 
shinyApp(ui = ui, server = server)

# ==============================================================================
# Bayesian Clinical Trial Design - Shiny App
# Based on BayesianDesigner_2arm_continuous.qmd
# ==============================================================================

library(shiny)
library(shinydashboard)
library(DT)
library(ggplot2)
library(ggiraph)
library(data.table)
library(shinyWidgets)
library(shinycssloaders)
library(shinyjs)
library(stringr)

# Additional libraries for patient-level data processing
suppressPackageStartupMessages({
  library(readr)     # For CSV reading
  library(readxl)    # For Excel files
  library(haven)     # For SAS files
  library(dplyr)     # For data manipulation
})

# Source the core functions from R directory
source("../R/bayesian_functions.R")

# ==============================================================================
# UI DEFINITION
# ==============================================================================

ui <- dashboardPage(
  dashboardHeader(title = "Bayesian Clinical Trial Design"),
  
  dashboardSidebar(
    sidebarMenu(
      menuItem("Historical Data", tabName = "historical", icon = icon("database")),
      menuItem("Study Design", tabName = "design", icon = icon("calculator")),
      menuItem("Interim Analysis", tabName = "interim", icon = icon("chart-line")),
      menuItem("Documentation", tabName = "docs", icon = icon("book"))
    )
  ),
  
  dashboardBody(
    useShinyjs(),
    tags$head(
      tags$style(HTML("
        .content-wrapper, .right-side {
          background-color: #f4f4f4;
        }
        .box {
          border-top-color: #3c8dbc;
        }
        .criterion-panel {
          transition: all 0.3s ease;
        }
        .criterion-panel:hover {
          box-shadow: 0 2px 8px rgba(0,0,0,0.1);
        }
        #criteria_container {
          min-height: 150px;
        }
        
        /* Computational impact styling */
        #computational_impact_display {
          transition: all 0.3s ease;
        }
        #computational_impact_display:hover {
          transform: translateY(-1px);
          box-shadow: 0 4px 8px rgba(0,0,0,0.1);
        }
        
        /* Disabled input styling */
        .disabled-input input {
          background-color: #f8f9fa !important;
          color: #6c757d !important;
          cursor: not-allowed !important;
          opacity: 0.65 !important;
        }
        
        .disabled-input label {
          color: #6c757d !important;
          opacity: 0.65 !important;
        }
        
        /* Additional disabled state styling */
        input:disabled {
          background-color: #e9ecef !important;
          border-color: #dee2e6 !important;
          color: #6c757d !important;
        }
        
        /* Force tooltip visibility */
        .girafe_tooltip {
          opacity: 1 !important;
          visibility: visible !important;
          display: block !important;
        }
        
        /* Ensure tooltips appear above everything */
        svg .tooltip {
          z-index: 9999 !important;
        }
        
        /* Style for tooltip text */
        .girafe_tooltip_text {
          font-size: 14px !important;
          line-height: 1.4 !important;
        }
      ")),
      
      # JavaScript for basic functionality
      tags$script(HTML("
        $(document).ready(function() {
          // Basic initialization code can go here if needed
        });
      "))
    ),
    
    tabItems(
      # ========================================================================
      # DESIGN STAGE TAB
      # ========================================================================
      tabItem(tabName = "design",
        fluidRow(
          # Input Settings in Tabbed Box
          box(width = 8, title = "Study Design Settings", status = "primary", solidHeader = TRUE,
            tabsetPanel(id = "design_input_tabs",
              
              # ============================================================
              # TAB 1: MODEL & OBJECTIVES
              # ============================================================
              tabPanel("Model & Objectives", value = "model_tab",
                fluidRow(
                  column(6,
                    h4("Analysis Control"),
                    radioButtons("model_type", "Bayesian Model:",
                      choices = list(
                        "Normal Prior (Known Variance)" = "nn",
                        "Normal-Gamma Prior" = "bng"
                      ),
                      selected = "nn"
                    )
                  ),
                  
                  column(6,
                    h4("Study Objectives"),
                    numericInput("target_power", "Target Power:", value = 0.90, min = 0.1, max = 0.99, step = 0.05),
                    numericInput("target_alpha", "Target Alpha:", value = 0.05, min = 0.01, max = 0.20, step = 0.01)
                  )
                )
              ),
              
              # ============================================================
              # TAB 2: SUCCESS CRITERIA
              # ============================================================
              tabPanel("Success Criteria", value = "criteria_tab",
                fluidRow(
                  column(12,
                    conditionalPanel(
                      condition = "input.model_type == 'nn'",
                      h4("Success Criteria Definition"),
                      p("Define the criteria that determine trial success. You can add multiple criteria that must all be met.", 
                        style = "color: #6c757d; font-style: italic; margin-bottom: 20px;"),
                      
                      # Dynamic UI container for criteria
                      uiOutput("criteria_ui"),
                      
                      # Add/Remove buttons
                      fluidRow(
                        column(6,
                          actionButton("add_criterion", 
                            HTML('<i class="fa fa-plus"></i> Add Criterion'),
                            class = "btn-success btn-sm",
                            style = "margin-top: 10px;")
                        ),
                        column(6,
                          actionButton("remove_criterion", 
                            HTML('<i class="fa fa-minus"></i> Remove Last Criterion'),
                            class = "btn-danger btn-sm",
                            style = "margin-top: 10px;")
                        )
                      ),
                      
                      hr(),
                      h5("Criteria Summary"),
                      verbatimTextOutput("criteria_summary"),
                      
                      hr(),
                      h5("Design Search Summary"),
                      p("Eta scenarios are configured individually for each criterion in their expandable sections above.", 
                        style = "color: #6c757d; font-style: italic;"),
                      
                      div(id = "computational_impact_display", 
                          style = "background-color: #e7f3ff; padding: 12px; border-radius: 5px; border-left: 4px solid #007bff;",
                          h6("Computational Impact", style = "font-weight: bold; color: #004085; margin-bottom: 8px;"),
                          verbatimTextOutput("computational_impact")
                      )
                    )
                  )
                )
              ),
              
              # ============================================================
              # TAB 3: SAMPLE SIZE & SIMULATION
              # ============================================================
              tabPanel("Sample Size & Simulation", value = "sample_tab",
                fluidRow(
                  column(6,
                    h4("Sample Size Search"),
                    numericInput("n_min", "Minimum N (placebo arm):", value = 25, min = 5, max = 500),
                    numericInput("n_max", "Maximum N (placebo arm):", value = 100, min = 5, max = 1000),
                    numericInput("n_step", "Step Size:", value = 5, min = 1, max = 50),
                    numericInput("n_ratio", "Treatment:Placebo Ratio:", value = 1, min = 0.5, max = 3, step = 0.1),
                    
                    hr(),
                    h5("Sample Size Preview"),
                    verbatimTextOutput("sample_size_preview")
                  ),
                  
                  column(6,
                    h4("Simulation Settings"),
                    
                    # Always show the input, but disable when analytic method is selected
                    numericInput("n_sim", "Number of Simulations:", value = 2000, min = 1000, max = 50000, step = 1000),
                    
                    # Dynamic help text
                    conditionalPanel(
                      condition = "input.known_var == true",
                      helpText("Disabled: Analytic method uses exact calculations without simulations.", 
                               style = "color: #6c757d; font-style: italic;")
                    ),
                    conditionalPanel(
                      condition = "input.known_var == false", 
                      helpText("Number of Monte Carlo simulations for variance uncertainty estimation.",
                               style = "color: #495057;")
                    ),
                    
                    # Method-specific information panels
                    conditionalPanel(
                      condition = "input.known_var == false",
                      div(
                        style = "background-color: #fff3cd; padding: 12px; border-radius: 5px; border-left: 4px solid #ffc107; margin-bottom: 15px;",
                        h6("Simulation Method Active:", style = "font-weight: bold; color: #856404; margin-bottom: 8px;"),
                        p("Using Monte Carlo simulations to account for variance uncertainty with t-distribution.", 
          style = "margin: 0; color: #856404; font-size: 0.9em;")
                      )
                    ),
                    
                    conditionalPanel(
                      condition = "input.known_var == true",
                      div(
                        style = "background-color: #d1ecf1; padding: 12px; border-radius: 5px; border-left: 4px solid #bee5eb; margin-bottom: 15px;",
                        h6("Analytic Method Active:", style = "font-weight: bold; color: #0c5460; margin-bottom: 8px;"),
                        p("Using exact closed-form calculations. Simulation parameter disabled.", 
          style = "margin: 0; color: #0c5460; font-size: 0.9em;")
                      )
                    ),
                    
                    hr(),
                    h5("Method Comparison"),
                     div(
                       style = "background-color: #f8f9fa; padding: 15px; border-radius: 5px; border-left: 4px solid #007bff;",
                       h6("When to Use Each Method:", style = "font-weight: bold; margin-bottom: 8px;"),
                       p("• Analytic (Recommended): Fast & exact for known variance assumptions", style = "margin: 5px 0; color: #0c5460; font-weight: bold; font-size: 0.9em;"),
                       p("• Simulation: When modeling variance uncertainty is critical", style = "margin: 5px 0; color: #856404; font-weight: bold; font-size: 0.9em;"),
                       
                       conditionalPanel(
                         condition = "input.known_var == false",
                         hr(style = "margin: 10px 0;"),
                         h6("Simulation Time Estimates:", style = "font-weight: bold; margin-bottom: 5px;"),
                         p("  - 2,000 sims: ~30 seconds", style = "margin: 2px 0; margin-left: 15px; font-size: 0.85em;"),
                         p("  - 5,000 sims: ~1-2 minutes", style = "margin: 2px 0; margin-left: 15px; font-size: 0.85em;"),
                         p("  - 10,000+ sims: 3+ minutes", style = "margin: 2px 0; margin-left: 15px; font-size: 0.85em;")
                       )
                     )
                  )
                )
              ),
              
              # ============================================================
              # TAB 4: DATA ASSUMPTIONS
              # ============================================================
              tabPanel("Data Assumptions", value = "data_tab",
                fluidRow(
                  column(6,
                    h4("True Effect for Design"),
                    p("Specify the assumed true treatment effects for power calculations.", 
                      style = "color: #6c757d; font-style: italic;"),
                    numericInput("true_active_mean", "True Active Mean:", value = -2.0, step = 0.1),
                    numericInput("true_placebo_mean", "True Placebo Mean:", value = 0.0, step = 0.1),
                    numericInput("true_active_sd", "True Active SD:", value = 9.8, min = 0.1, step = 0.1),
                    numericInput("true_placebo_sd", "True Placebo SD:", value = 9.8, min = 0.1, step = 0.1),
                    
                    checkboxInput("known_var", "Known Variance (Analytic Method)", value = TRUE),
                    
                    div(
                      style = "background-color: #d1ecf1; padding: 10px; border-radius: 5px; border-left: 4px solid #bee5eb; margin-top: 10px;",
                      h6("Method Selection:", style = "font-weight: bold; color: #0c5460;"),
                      p("Analytic: Fast, exact calculations (recommended)", style = "margin: 3px 0; color: #0c5460; font-size: 0.9em;"),
                      p("Simulation: Accounts for variance uncertainty", style = "margin: 3px 0; color: #0c5460; font-size: 0.9em;")
                    ),
                    
                    hr(),
                    h5("Effect Size Summary"),
                    verbatimTextOutput("effect_size_summary")
                  ),
                  
                  column(6,
                    h4("ATIE (Type I Error) Settings"),
                    p("Distribution of truth under H0 for robust Type I error control.", 
                      style = "color: #6c757d; font-style: italic;"),
                    numericInput("atie_active_mean", "ATIE Active Mean:", value = 0.0, step = 0.01),
                    numericInput("atie_placebo_mean", "ATIE Placebo Mean:", value = 0.0, step = 0.01),
                    numericInput("atie_active_sd", "ATIE Active SD:", value = 0.05, min = 0.001, max = 1, step = 0.01),
                    numericInput("atie_placebo_sd", "ATIE Placebo SD:", value = 0.05, min = 0.001, max = 1, step = 0.01),
                    
                    div(
                      style = "background-color: #fff3cd; padding: 10px; border-radius: 5px; border-left: 4px solid #ffc107; margin-top: 15px;",
                      h6("ATIE Explanation:", style = "font-weight: bold; color: #856404;"),
                      p("Average Type I Error when the null effect varies slightly around zero. Use small SDs (0.01-0.1) to model minor deviations from exact null.", 
                        style = "margin: 0; color: #856404; font-size: 0.9em;")
                    )
                  )
                )
              ),
              
              # ============================================================
              # TAB 5: PRIOR SPECIFICATIONS
              # ============================================================
              tabPanel("Prior Specifications", value = "prior_tab",
                fluidRow(
                  column(6,
                    conditionalPanel(
                      condition = "input.model_type == 'nn'",
                      h4("Analysis Priors"),
                      p("Priors used for Bayesian updating (typically non-informative).", 
                        style = "color: #6c757d; font-style: italic;"),
                      numericInput("prior_active_mean", "Active Prior Mean:", value = 0, step = 0.1),
                      numericInput("prior_placebo_mean", "Placebo Prior Mean:", value = 0, step = 0.1),
                      numericInput("prior_active_sd", "Active Prior SD:", value = 1000, min = 0.1, step = 1),
                      numericInput("prior_placebo_sd", "Placebo Prior SD:", value = 1000, min = 0.1, step = 1),
                      
                      hr(),
                      h5("Prior Summary"),
                      verbatimTextOutput("prior_summary")
                    )
                  ),
                  
                  column(6,
                    h4("Assurance (Design Prior)"),
                    p("Prior distribution over true effects for assurance calculations.", 
                      style = "color: #6c757d; font-style: italic;"),
                    numericInput("assurance_active_mean", "Assurance Active Mean:", value = -2.5, step = 0.1),
                    numericInput("assurance_placebo_mean", "Assurance Placebo Mean:", value = 0.0, step = 0.1),
                    numericInput("assurance_active_sd", "Assurance Active SD:", value = 1, min = 0.1, step = 0.1),
                    numericInput("assurance_placebo_sd", "Assurance Placebo SD:", value = 1, min = 0.1, step = 0.1),
                    
                    hr(),
                    h5("Assurance Summary"),
                    verbatimTextOutput("assurance_summary"),
                    
                    div(
                      style = "background-color: #d1ecf1; padding: 10px; border-radius: 5px; border-left: 4px solid #bee5eb; margin-top: 15px;",
                      h6("Assurance Concept:", style = "font-weight: bold; color: #0c5460;"),
                      p("Assurance = Average PoS when true effect varies according to design prior. Accounts for uncertainty in treatment effect assumptions.", 
                        style = "margin: 0; color: #0c5460; font-size: 0.9em;")
                    )
                  )
                )
              )
            )
          ),
          
          # Right Panel - Run Controls & Status
          box(width = 4, title = "Analysis Control", status = "success", solidHeader = TRUE,
            
            h4("Run Analysis", style = "margin-top: 0;"),
            actionButton("run_design", "Run Sample Size Analysis", 
              class = "btn-primary btn-lg", 
              style = "width: 100%; margin-bottom: 20px;"),
            
            conditionalPanel(
              condition = "$('html').hasClass('shiny-busy')",
              div(
                style = "text-align: center; padding: 20px; background-color: #f8f9fa; border-radius: 5px;",
                h5("Running simulations...", style = "color: #495057;"),
                p("This may take a few minutes depending on your parameters.", style = "color: #6c757d;"),
                div(class = "spinner-border text-primary", role = "status", style = "margin: 10px;"),
                verbatimTextOutput("progress_info")
              )
            ),
            
            hr(),
            h4("Quick Presets"),
            p("Pre-configured settings for common study types:", style = "color: #6c757d; font-size: 0.9em;"),
            
            actionButton("preset_small", 
              HTML("<strong>Small Study</strong><br/><small>N: 10-30, Analytic</small>"), 
              class = "btn-outline-primary", 
              style = "width: 100%; margin-bottom: 8px; text-align: left; height: auto; padding: 8px 12px;"),
            
            actionButton("preset_medium", 
              HTML("<strong>Medium Study</strong><br/><small>N: 25-75, Analytic</small>"), 
              class = "btn-outline-primary", 
              style = "width: 100%; margin-bottom: 8px; text-align: left; height: auto; padding: 8px 12px;"),
            
            actionButton("preset_large", 
              HTML("<strong>Large Study</strong><br/><small>N: 50-150, Analytic</small>"), 
              class = "btn-outline-primary", 
              style = "width: 100%; margin-bottom: 20px; text-align: left; height: auto; padding: 8px 12px;"),
            
            hr(),
            h4("Export & Documentation"),
            downloadButton("download_design", "Download Results", 
              class = "btn-success", 
              style = "width: 100%; margin-bottom: 10px;"),
            
            actionButton("show_methodology", "Show Methodology", 
              class = "btn-outline-info", 
              style = "width: 100%;"),
            
            # Analysis Status Summary
            hr(),
            h5("Analysis Status"),
            div(id = "analysis_status",
              style = "background-color: #f8f9fa; padding: 10px; border-radius: 5px;",
              p("Ready to run analysis", style = "margin: 0; color: #6c757d; font-style: italic;")
            )
          )
        ),
        
        # Results Section
        fluidRow(
          box(width = 12, title = "Sample Size Analysis Results", status = "primary", solidHeader = TRUE,
            
            tabsetPanel(id = "design_results",
              tabPanel("Operating Characteristics Plot",
                fluidRow(
                  column(12,
                    # Pagination controls (only shown when needed)
                    conditionalPanel(
                      condition = "output.show_pagination",
                      wellPanel(
                        style = "padding: 10px; margin-bottom: 15px; background-color: #f8f9fa;",
                        fluidRow(
                          column(4,
                            h5("Scenario Pages:", style = "margin-top: 5px;")
                          ),
                          column(4,
                            uiOutput("pagination_controls")
                          ),
                          column(4,
                            textOutput("pagination_info")
                          )
                        )
                      )
                    ),
                    withSpinner(girafeOutput("oc_plot", height = "600px"))
                  )
                )
              ),
              tabPanel("Results Table",
                withSpinner(DT::dataTableOutput("design_table"))
              ),
              tabPanel("Summary Statistics",
                withSpinner(verbatimTextOutput("design_summary"))
              )
            )
          )
        )
      ),
      
      # ========================================================================
      # HISTORICAL DATA TAB
      # ========================================================================
      tabItem(tabName = "historical",
        fluidRow(
          # Left Panel - Enable/Disable and Data Input
          box(width = 8, title = "Historical Data Integration", status = "primary", solidHeader = TRUE,
            
            fluidRow(
              column(12,
                h4("Enable Historical Data Integration"),
                div(
                  style = "background-color: #e7f3ff; padding: 15px; border-radius: 5px; border-left: 4px solid #007bff; margin-bottom: 20px;",
                  h6("What is Historical Data Integration?", style = "font-weight: bold; color: #004085; margin-bottom: 8px;"),
                  p("Use data from previous studies (Phase 2, real-world data, etc.) to inform your Phase 3 trial design through Bayesian updating of priors.", 
                    style = "margin: 0; color: #004085; font-size: 0.9em;")
                ),
                
                switchInput(
                  inputId = "enable_historical", 
                  label = "Use Historical Data",
                  value = FALSE,
                  onLabel = "YES", 
                  offLabel = "NO",
                  onStatus = "success",
                  offStatus = "danger",
                  size = "large"
                )
              )
            ),
            
            conditionalPanel(
              condition = "input.enable_historical == true",
              
              hr(),
              h4("Historical Data Configuration"),
              
              fluidRow(
                column(6,
                  selectInput("historical_data_type", "Data Type:",
                    choices = list(
                      "Summary Level (N, Mean, SD)" = "summary",
                      "Patient Level (Individual Records)" = "patient"
                    ),
                    selected = "summary"
                  ),
                  
                  div(
                    style = "background-color: #f8f9fa; padding: 10px; border-radius: 5px; margin-top: 10px;",
                    h6("Data Type Guide:", style = "font-weight: bold; margin-bottom: 5px;"),
                    p("• Summary Level: Enter calculated statistics (faster, simpler)", 
                      style = "margin: 3px 0; font-size: 0.85em;"),
                    p("• Patient Level: Upload raw data file (more comprehensive)", 
                      style = "margin: 3px 0; font-size: 0.85em;")
                  )
                ),
                column(6,
                  selectInput("historical_quality", "Data Quality/Confidence:",
                    choices = list(
                      "High (Same population, methodology)" = "high",
                      "Medium (Similar population)" = "medium", 
                      "Low (Different population/setting)" = "low"
                    ),
                    selected = "high"
                  ),
                  
                  conditionalPanel(
                    condition = "input.historical_data_type == 'patient'",
                    div(
                      style = "background-color: #e7f3ff; padding: 10px; border-radius: 5px; margin-top: 10px;",
                      h6("Required Variables:", style = "font-weight: bold; margin-bottom: 5px;"),
                      p("• Treatment assignment (0/1 or control/treatment)", 
                        style = "margin: 2px 0; font-size: 0.85em;"),
                      p("• Primary outcome (continuous variable)", 
                        style = "margin: 2px 0; font-size: 0.85em;")
                    )
                  )
                )
              ),
              
              hr(),
              
              # ============================================================
              # SUMMARY LEVEL DATA INPUT
              # ============================================================
              conditionalPanel(
                condition = "input.historical_data_type == 'summary'",
                h4("Historical Data Summary Statistics"),
                p("Enter the calculated summary statistics from your historical study:", 
                  style = "color: #6c757d; font-style: italic; margin-bottom: 15px;"),
                
                fluidRow(
                  column(6,
                    h5("Treatment/Active Arm", style = "color: #28a745; font-weight: bold;"),
                    numericInput("hist_active_n", "Sample Size:", value = 30, min = 1, step = 1),
                    numericInput("hist_active_mean", "Observed Mean:", value = -0.6, step = 0.1),
                    numericInput("hist_active_sd", "Observed SD:", value = 1.1, min = 0.1, step = 0.1)
                  ),
                  column(6,
                    h5("Control/Placebo Arm", style = "color: #dc3545; font-weight: bold;"),
                    numericInput("hist_placebo_n", "Sample Size:", value = 30, min = 1, step = 1),
                    numericInput("hist_placebo_mean", "Observed Mean:", value = 0.0, step = 0.1),
                    numericInput("hist_placebo_sd", "Observed SD:", value = 0.9, min = 0.1, step = 0.1)
                  )
                )
              ),
              
              # ============================================================
              # PATIENT LEVEL DATA UPLOAD
              # ============================================================
              conditionalPanel(
                condition = "input.historical_data_type == 'patient'",
                h4("Patient-Level Data Upload"),
                p("Upload your historical dataset with individual patient records:", 
                  style = "color: #6c757d; font-style: italic; margin-bottom: 15px;"),
                
                fluidRow(
                  column(6,
                    h5("File Upload"),
                    fileInput("patient_data_file", "Choose Data File:",
                      accept = c(".csv", ".xlsx", ".xls", ".txt", ".sas7bdat"),
                      placeholder = "Select file..."),
                    
                    selectInput("file_format", "File Format:",
                      choices = list(
                        "Auto-detect" = "auto",
                        "CSV (comma-separated)" = "csv",
                        "Excel (.xlsx/.xls)" = "excel", 
                        "Tab-delimited (.txt)" = "txt",
                        "SAS (.sas7bdat)" = "sas"
                      ),
                      selected = "auto"
                    ),
                    
                    conditionalPanel(
                      condition = "input.file_format == 'csv' || input.file_format == 'txt'",
                      checkboxInput("header_row", "File has header row", value = TRUE),
                      selectInput("separator", "Field Separator:",
                        choices = list("Comma (,)" = ",", "Semicolon (;)" = ";", "Tab" = "\t"),
                        selected = ","
                      )
                    )
                  ),
                  
                  column(6,
                    h5("Variable Mapping"),
                    p("Map your data columns to required variables:", 
                      style = "font-size: 0.9em; color: #6c757d; margin-bottom: 10px;"),
                    
                    selectInput("treatment_var", "Treatment Assignment Variable:",
                      choices = NULL,
                      selected = NULL),
                    
                    fluidRow(
                      column(6,
                        textInput("treatment_active_value", "Active/Treatment Value:", 
                          value = "1", placeholder = "e.g., 1, T, treatment")
                      ),
                      column(6,
                        textInput("treatment_control_value", "Control/Placebo Value:", 
                          value = "0", placeholder = "e.g., 0, C, control")
                      )
                    ),
                    
                    selectInput("outcome_var", "Primary Outcome Variable:",
                      choices = NULL,
                      selected = NULL),
                    
                    div(
                      style = "background-color: #fff3cd; padding: 8px; border-radius: 5px; margin-top: 10px;",
                      h6("Variable Detection:", style = "font-weight: bold; color: #856404; font-size: 0.9em;"),
                      p("Variable choices will populate after file upload", 
                        style = "margin: 0; color: #856404; font-size: 0.8em;")
                    )
                  )
                ),
                
                hr(),
                
                # Data Preview Section
                conditionalPanel(
                  condition = "output.file_uploaded",
                  h5("Data Preview & Validation"),
                  tabsetPanel(
                    tabPanel("Data Preview", 
                      withSpinner(DT::dataTableOutput("patient_data_preview"))
                    ),
                    tabPanel("Summary Statistics",
                      withSpinner(verbatimTextOutput("calculated_summaries"))
                    ),
                    tabPanel("Data Validation",
                      withSpinner(verbatimTextOutput("patient_data_validation"))
                    )
                  )
                )
              ),
              
              hr(),
              h4("Integration Method"),
              p("Choose how to incorporate the historical data into your Phase 3 design:", 
                style = "color: #6c757d; font-style: italic; margin-bottom: 15px;"),
              
              radioButtons("integration_method", "",
                choices = list(
                  "Update Analysis Prior (Informative Bayesian Analysis)" = "analysis",
                  "Update Assurance Prior (Realistic Design Assumptions)" = "assurance", 
                  "Update Both (Comprehensive Integration)" = "both"
                ),
                selected = "both"
              ),
              
              div(
                style = "background-color: #fff3cd; padding: 12px; border-radius: 5px; border-left: 4px solid #ffc107; margin-top: 15px;",
                h6("Integration Methods:", style = "font-weight: bold; color: #856404; margin-bottom: 8px;"),
                tags$ul(
                  tags$li(strong("Analysis Prior:"), "Historical data makes Phase 3 Bayesian analysis informative", style = "color: #856404; font-size: 0.9em; margin-bottom: 3px;"),
                  tags$li(strong("Assurance Prior:"), "Historical data updates realistic effect size assumptions for sample size", style = "color: #856404; font-size: 0.9em; margin-bottom: 3px;"),
                  tags$li(strong("Both:"), "Comprehensive integration affecting both analysis and design", style = "color: #856404; font-size: 0.9em;")
                )
              )
            )
          ),
          
          # Right Panel - Impact Preview and Summary
          box(width = 4, title = "Integration Impact", status = "info", solidHeader = TRUE,
            
            h4("Historical Data Summary"),
            verbatimTextOutput("historical_summary"),
            
            hr(),
            h4("Prior Comparison"),
            p("Before vs After Historical Data Integration:", style = "font-weight: bold; margin-bottom: 10px;"),
            
            conditionalPanel(
              condition = "input.enable_historical == true",
              
              h6("Treatment Effect (Active - Placebo):"),
              verbatimTextOutput("prior_comparison"),
              
              hr(),
              h6("Expected Impact:"),
              verbatimTextOutput("expected_impact"),
              
              hr(),
              div(
                style = "background-color: #d1ecf1; padding: 12px; border-radius: 5px; border-left: 4px solid #bee5eb;",
                h6("Next Steps:", style = "font-weight: bold; color: #0c5460; margin-bottom: 8px;"),
                p("1. Review the integration summary above", style = "margin: 3px 0; color: #0c5460; font-size: 0.9em;"),
                p("2. Go to 'Study Design' tab to run analysis", style = "margin: 3px 0; color: #0c5460; font-size: 0.9em;"),
                p("3. Compare results with/without historical data", style = "margin: 3px 0; color: #0c5460; font-size: 0.9em;")
              )
            ),
            
            conditionalPanel(
              condition = "input.enable_historical == false",
              div(
                style = "text-align: center; padding: 20px; color: #6c757d;",
                icon("info-circle", style = "font-size: 2em; margin-bottom: 10px;"),
                p("Enable historical data integration to see impact preview.", style = "font-style: italic;")
              )
            )
          )
        ),
        
        # Results/Validation Section
        conditionalPanel(
          condition = "input.enable_historical == true",
          fluidRow(
            box(width = 12, title = "Historical Data Validation & Visualization", status = "success", solidHeader = TRUE,
              
              tabsetPanel(
                tabPanel("Data Validation",
                  h4("Historical Data Quality Checks"),
                  withSpinner(verbatimTextOutput("data_validation"))
                ),
                tabPanel("Prior Visualization", 
                  h4("Before vs After Prior Distributions"),
                  withSpinner(girafeOutput("prior_comparison_plot", height = "400px"))
                ),
                tabPanel("Integration Summary",
                  h4("Comprehensive Integration Report"),
                  withSpinner(verbatimTextOutput("integration_report"))
                )
              )
            )
          )
        )
      ),
      
      # ========================================================================
      # INTERIM ANALYSIS TAB
      # ========================================================================
      tabItem(tabName = "interim",
        fluidRow(
          # Left Panel - Current Data
          box(width = 6, title = "Current Interim Data", status = "primary", solidHeader = TRUE,
            
            h4("Observed Data at Interim"),
            numericInput("interim_active_n", "Active Arm Sample Size:", value = 60, min = 1, step = 1),
            numericInput("interim_placebo_n", "Placebo Arm Sample Size:", value = 60, min = 1, step = 1),
            numericInput("interim_active_mean", "Active Arm Mean:", value = -2.0, step = 0.1),
            numericInput("interim_placebo_mean", "Placebo Arm Mean:", value = -0.4, step = 0.1),
            numericInput("interim_active_sd", "Active Arm SD:", value = 9.8, min = 0.1, step = 0.1),
            numericInput("interim_placebo_sd", "Placebo Arm SD:", value = 9.8, min = 0.1, step = 0.1),
            
            hr(),
            h4("Planned Final Sample Size"),
            numericInput("final_active_n", "Final Active N:", value = 120, min = 1, step = 1),
            numericInput("final_placebo_n", "Final Placebo N:", value = 120, min = 1, step = 1)
          ),
          
          # Right Panel - Analysis Settings
          box(width = 6, title = "Analysis Settings", status = "info", solidHeader = TRUE,
            
            h4("Prior Specifications (Same as Design)"),
            numericInput("interim_prior_active_mean", "Active Prior Mean:", value = 0, step = 0.1),
            numericInput("interim_prior_placebo_mean", "Placebo Prior Mean:", value = 0, step = 0.1),
            numericInput("interim_prior_active_sd", "Active Prior SD:", value = 1000, min = 0.1, step = 1),
            numericInput("interim_prior_placebo_sd", "Placebo Prior SD:", value = 1000, min = 0.1, step = 1),
            
            hr(),
            h4("Success Criteria"),
            p("The interim analysis will use the first (primary) criterion defined in the Success Criteria tab.", 
              style = "color: #6c757d; font-style: italic;"),
            verbatimTextOutput("interim_criteria_display"),
            
            hr(),
            h4("CPoS Assumption"),
            radioButtons("cpos_assumption", "Future Effect Assumption:",
              choices = list(
                "Current Posterior Mean" = "current",
                "Target Profile (dTPP)" = "TPP",
                "Custom Value" = "custom"
              ),
              selected = "current"
            ),
            
            conditionalPanel(
              condition = "input.cpos_assumption == 'custom'",
              numericInput("cpos_custom_value", "Custom Future Effect:", value = -0.5, step = 0.1)
            ),
            
            hr(),
            actionButton("run_interim", "Run Interim Analysis", 
              class = "btn-primary btn-lg", 
              style = "width: 100%;")
          )
        ),
        
        # Results Section
        fluidRow(
          box(width = 12, title = "Interim Analysis Results", status = "primary", solidHeader = TRUE,
            
            tabsetPanel(id = "interim_results",
              tabPanel("CPoS vs PPoS Comparison",
                withSpinner(girafeOutput("pos_comparison_plot", height = "500px")),
                br(),
                withSpinner(verbatimTextOutput("pos_summary"))
              ),
              tabPanel("Predictive Distributions",
                withSpinner(girafeOutput("pred_dist_plot", height = "500px"))
              ),
              tabPanel("Decision Guidance",
                withSpinner(uiOutput("decision_guidance"))
              )
            )
          )
        )
      ),
      
      # ========================================================================
      # DOCUMENTATION TAB
      # ========================================================================
      tabItem(tabName = "docs",
        box(width = 12, title = "Documentation", status = "primary", solidHeader = TRUE,
          
          h3("Bayesian Clinical Trial Design"),
          p("This application implements Bayesian clinical trial design for 2-arm continuous endpoint studies, including sample size estimation and interim analysis capabilities, based on advanced Bayesian methodology."),
          
          h4("Design Stage"),
          p("The Design Stage helps you determine appropriate sample sizes by simulating operating characteristics across different scenarios. Key features include:"),
          tags$ul(
            tags$li("Flexible Bayesian models (Normal-Normal or Normal-Gamma priors)"),
            tags$li("Multiple success criteria with individual eta thresholds"),
            tags$li("Dynamic criteria management (add/remove up to 5 criteria)"),
            tags$li("Assurance calculations incorporating prior uncertainty"),
            tags$li("Average Type I Error (ATIE) control with realistic null scenarios")
          ),
          
          h4("Interim Analysis Stage"),
          p("The Interim Analysis evaluates the probability of success given observed interim data:"),
          tags$ul(
            tags$li("Conditional Probability of Success (CPoS): Assumes fixed treatment effect"),
            tags$li("Predictive Probability of Success (PPoS): Incorporates parameter uncertainty"),
            tags$li("Decision boundaries for futility and efficacy")
          ),
          
          h4("Model Specifications"),
          
          h5("Normal-Normal Model"),
          p("For continuous endpoints with Bayesian analysis:"),
          withMathJax(),
          p("$$X_c|\\mu_c, \\sigma_c \\sim N(\\mu_c, \\sigma_c^2)$$"),
          p("$$X_t|\\mu_t, \\sigma_t \\sim N(\\mu_t, \\sigma_t^2)$$"),
          p("$$\\mu_c \\sim N(\\mu_{0c}, \\sigma_{0c}^2)$$"),
          p("$$\\mu_t \\sim N(\\mu_{0t}, \\sigma_{0t}^2)$$"),
          
          h5("Computational Methods"),
          tags$ul(
            tags$li(strong("Analytic Method (Default):"), "Fast closed-form calculations for known variance cases"),
            tags$li(strong("Simulation Method:"), "Monte Carlo approach for unknown variance with t-distribution")
          ),
          
          h4("Usage Tips"),
          tags$ul(
            tags$li("Configure success criteria first - each can have its own eta threshold"),
            tags$li("Use the '+' and '-' buttons to dynamically add/remove success criteria"),
            tags$li("Start with preset configurations and adjust as needed"),
            tags$li("Analytic method (default) provides instant, exact results for most cases"),
            tags$li("Switch to simulation method only when modeling variance uncertainty"),
            tags$li("Individual eta values are used for both design search and interim analysis"),
            tags$li("Consider assurance calculations for robust designs"),
            tags$li("Interactive plots support zooming and hovering for detailed exploration")
          )
        )
      )
    )
  )
)

# ==============================================================================
# SERVER DEFINITION
# ==============================================================================

server <- function(input, output, session) {
  
  # Check for debug mode from URL
  debug_mode <- reactive({
    query <- parseQueryString(session$clientData$url_search)
    return(!is.null(query$debug) && query$debug == "true")
  })
  
  # Debug logging function
  debug_log <- function(...) {
    if (debug_mode()) {
      cat("[DEBUG]", format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")
    }
  }
  
  # Reactive values to store results
  design_results <- reactiveVal(NULL)
  interim_results <- reactiveVal(NULL)
  
  # Reactive values for dynamic criteria management
  criteria_count <- reactiveVal(1)  # Start with 1 criterion
  criteria_list <- reactiveVal(list())
  
  # Reactive values for pagination
  current_page <- reactiveVal(1)
  total_pages <- reactiveVal(1)
  
  # Reactive values for historical data
  historical_data <- reactiveVal(NULL)
  patient_data_uploaded <- reactiveVal(NULL)
  patient_summaries <- reactiveVal(NULL)
  
  # ============================================================================
  # UI STATE MANAGEMENT
  # ============================================================================
  
  # Enable/disable simulation input based on method selection
  observe({
    if (input$known_var) {
      # Analytic method selected - disable simulation input
      shinyjs::disable("n_sim")
      shinyjs::addClass("n_sim", "disabled-input")
    } else {
      # Simulation method selected - enable simulation input
      shinyjs::enable("n_sim")
      shinyjs::removeClass("n_sim", "disabled-input")
    }
  })
  
  # ============================================================================
  # DYNAMIC CRITERIA UI FUNCTIONS
  # ============================================================================
  
  # Function to generate a single criterion UI
  generate_criterion_ui <- function(index) {
    div(id = paste0("criterion_", index), 
        class = "criterion-panel",
        style = "border: 1px solid #dee2e6; border-radius: 8px; padding: 15px; margin-bottom: 15px; background-color: #f8f9fa;",
        
        fluidRow(
          column(12,
            h5(paste("Criterion", index), style = "color: #495057; margin-bottom: 15px;")
          )
        ),
        
        fluidRow(
          column(3,
            textInput(paste0("criterion_name_", index), 
                     "Criterion Name:", 
                     value = if(index == 1) "Primary (Superiority)" else paste("Secondary", index-1),
                     placeholder = "e.g., Primary (Superiority)")
          ),
          column(3,
            numericInput(paste0("dTPP_", index), 
                        "Target Profile (dTPP):", 
                        value = 0.0, 
                        step = 0.1)
          ),
          column(3,
            selectInput(paste0("direction_", index), 
                       "Direction:", 
                       choices = list("Lower is better" = "lower", "Higher is better" = "upper"),
                       selected = "lower")
          ),
          column(3,
            textInput(paste0("eta_values_", index), 
                     "Eta Values:", 
                     value = "0.6,0.8,0.9",
                     placeholder = "Enter comma-separated values (e.g., 0.6,0.8,0.9)"),
            # Help text below the input
            helpText("Enter eta thresholds separated by commas. Values should be between 0 and 1.")
          )
        )
    )
  }
  
  # Render dynamic criteria UI
  output$criteria_ui <- renderUI({
    current_count <- criteria_count()
    ui_list <- lapply(1:current_count, generate_criterion_ui)
    div(id = "criteria_container", tagList(ui_list))
  })
  
  # Update button states based on criteria count
  observe({
    current_count <- criteria_count()
    
    # Disable/enable buttons based on count
    if (current_count >= 5) {
      shinyjs::disable("add_criterion")
    } else {
      shinyjs::enable("add_criterion")
    }
    
    if (current_count <= 1) {
      shinyjs::disable("remove_criterion") 
    } else {
      shinyjs::enable("remove_criterion")
    }
  })
  
  # Add criterion button
  observeEvent(input$add_criterion, {
    current_count <- criteria_count()
    if (current_count < 5) {  # Limit to 5 criteria
      criteria_count(current_count + 1)
      showNotification(paste("Added Criterion", current_count + 1), type = "message", duration = 2)
    } else {
      showNotification("Maximum of 5 criteria allowed", type = "warning", duration = 3)
    }
  })
  
  # Remove criterion button
  observeEvent(input$remove_criterion, {
    current_count <- criteria_count()
    if (current_count > 1) {  # Keep at least 1 criterion
      criteria_count(current_count - 1)
      showNotification(paste("Removed Criterion", current_count), type = "message", duration = 2)
    } else {
      showNotification("At least one criterion is required", type = "warning", duration = 3)
    }
  })
  
  # Reactive function to collect all criteria data
  get_criteria_data <- reactive({
    current_count <- criteria_count()
    criteria <- list()
    
    for (i in 1:current_count) {
      name_input <- paste0("criterion_name_", i)
      dTPP_input <- paste0("dTPP_", i)
      direction_input <- paste0("direction_", i)
      eta_values_input <- paste0("eta_values_", i)
      
      if (!is.null(input[[name_input]]) && 
          !is.null(input[[dTPP_input]]) && 
          !is.null(input[[direction_input]]) &&
          !is.null(input[[eta_values_input]])) {
        
        # Parse eta values from the hidden input
        eta_text <- input[[eta_values_input]]
        if (eta_text != "" && !is.null(eta_text)) {
          eta_values <- suppressWarnings(as.numeric(unlist(strsplit(eta_text, ","))))
          eta_values <- eta_values[!is.na(eta_values)]
          
          # Ensure we have at least one eta value
          if (length(eta_values) == 0) {
            eta_values <- c(0.8)  # Default fallback
          }
        } else {
          eta_values <- c(0.8)  # Default fallback
        }
        
        # Use the first eta value as the primary eta for interim analysis
        primary_eta <- eta_values[1]
        
        criteria[[i]] <- list(
          name = input[[name_input]],
          dTPP = input[[dTPP_input]],
          direction = input[[direction_input]],
          eta = primary_eta,
          etas = eta_values  # Array of scenarios for design search
        )
      }
    }
    
    return(criteria)
  })
  
  # ============================================================================
  # PATIENT-LEVEL DATA PROCESSING
  # ============================================================================
  
  # File upload indicator for conditional panels
  output$file_uploaded <- reactive({
    return(!is.null(input$patient_data_file))
  })
  outputOptions(output, "file_uploaded", suspendWhenHidden = FALSE)
  
  # Process uploaded patient data file
  observeEvent(input$patient_data_file, {
    req(input$patient_data_file)
    
    tryCatch({
      # Load the data
      file_path <- input$patient_data_file$datapath
      data <- load_patient_data(
        file_path = file_path,
        file_format = input$file_format,
        separator = if (input$file_format %in% c("csv", "txt")) input$separator else ",",
        header_row = if (input$file_format %in% c("csv", "txt")) input$header_row else TRUE
      )
      
      patient_data_uploaded(data)
      
      # Update variable choices
      var_choices <- names(data)
      updateSelectInput(session, "treatment_var", choices = var_choices)
      updateSelectInput(session, "outcome_var", choices = var_choices)
      
      showNotification("File uploaded successfully!", type = "message")
      
    }, error = function(e) {
      showNotification(paste("Error loading file:", e$message), type = "error")
      patient_data_uploaded(NULL)
    })
  })
  
  # Calculate summaries when variables are mapped
  observe({
    req(patient_data_uploaded(), input$treatment_var, input$outcome_var, 
        input$treatment_active_value, input$treatment_control_value)
    
    tryCatch({
      data <- patient_data_uploaded()
      summaries <- calculate_patient_summaries(
        data = data,
        treatment_var = input$treatment_var,
        outcome_var = input$outcome_var,
        treatment_active_value = input$treatment_active_value,
        treatment_control_value = input$treatment_control_value
      )
      
      patient_summaries(summaries)
      
    }, error = function(e) {
      showNotification(paste("Error calculating summaries:", e$message), type = "error")
      patient_summaries(NULL)
    })
  })
  
  # Data preview table
  output$patient_data_preview <- DT::renderDataTable({
    req(patient_data_uploaded())
    
    data <- patient_data_uploaded()
    
    # Show first 100 rows with key columns highlighted
    preview_data <- head(data, 100)
    
    DT::datatable(preview_data,
      options = list(
        scrollX = TRUE,
        pageLength = 10,
        dom = 'Bfrtip'
      ),
      caption = paste("Data Preview (showing first 100 of", nrow(data), "rows)")
    )
  })
  
  # Calculated summaries output
  output$calculated_summaries <- renderText({
    summaries <- patient_summaries()
    
    if (is.null(summaries)) {
      return("Map treatment and outcome variables to see calculated summaries.")
    }
    
    effect_size <- summaries$active_mean - summaries$placebo_mean
    pooled_sd <- sqrt((summaries$active_sd^2 + summaries$placebo_sd^2) / 2)
    cohen_d <- effect_size / pooled_sd
    
    paste(
      "CALCULATED SUMMARY STATISTICS",
      "="*40,
      "",
      "TREATMENT/ACTIVE ARM:",
      paste0("  Sample Size: ", summaries$active_n),
      paste0("  Mean: ", round(summaries$active_mean, 4)),
      paste0("  SD: ", round(summaries$active_sd, 4)),
      paste0("  Range: [", round(summaries$active_range[1], 2), ", ", round(summaries$active_range[2], 2), "]"),
      "",
      "CONTROL/PLACEBO ARM:",
      paste0("  Sample Size: ", summaries$placebo_n),
      paste0("  Mean: ", round(summaries$placebo_mean, 4)),
      paste0("  SD: ", round(summaries$placebo_sd, 4)),
      paste0("  Range: [", round(summaries$placebo_range[1], 2), ", ", round(summaries$placebo_range[2], 2), "]"),
      "",
      "TREATMENT EFFECT:",
      paste0("  Difference: ", round(effect_size, 4)),
      paste0("  Cohen's d: ", round(cohen_d, 3)),
      paste0("  Total Sample: ", summaries$total_n),
      if (summaries$excluded_records > 0) paste0("  Excluded Records: ", summaries$excluded_records) else "",
      "",
      "These statistics will be used for Phase 3 integration.",
      sep = "\n"
    )
  })
  
  # Patient data validation
  output$patient_data_validation <- renderText({
    req(patient_data_uploaded(), input$treatment_var, input$outcome_var)
    
    data <- patient_data_uploaded()
    validation <- validate_patient_data(data, input$treatment_var, input$outcome_var)
    
    paste(
      "PATIENT-LEVEL DATA VALIDATION REPORT",
      "="*45,
      "",
      "DATASET OVERVIEW:",
      paste0("  Rows: ", validation$validation$n_rows),
      paste0("  Columns: ", validation$validation$n_cols),
      paste0("  Overall Status: ", validation$validation$overall_status),
      "",
      "TREATMENT VARIABLE ANALYSIS:",
      if (!is.null(validation$validation$treatment_levels)) {
        c(paste0("  Levels Found: ", paste(validation$validation$treatment_levels, collapse = ", ")),
          paste0("  Group Sizes: ", paste(validation$validation$treatment_counts, collapse = ", ")),
          if (validation$validation$treatment_missing > 0) paste0("  Missing Values: ", validation$validation$treatment_missing) else "  Missing Values: 0")
      } else "  Variable not found",
      "",
      "OUTCOME VARIABLE ANALYSIS:",
      if (!is.null(validation$validation$outcome_mean)) {
        c(paste0("  Mean: ", round(validation$validation$outcome_mean, 4)),
          paste0("  SD: ", round(validation$validation$outcome_sd, 4)),
          paste0("  Range: [", round(validation$validation$outcome_range[1], 2), ", ", round(validation$validation$outcome_range[2], 2), "]"),
          paste0("  Missing Values: ", validation$validation$outcome_missing),
          paste0("  Non-numeric Values: ", validation$validation$outcome_non_numeric),
          if (validation$validation$n_outliers > 0) paste0("  Potential Outliers: ", validation$validation$n_outliers) else "  Potential Outliers: 0")
      } else "  Variable not found or no valid values",
      "",
      "VALIDATION MESSAGES:",
      paste(validation$warnings, collapse = "\n"),
      "",
      if (validation$validation$overall_status == "PASSED") 
        "Data ready for historical integration" else
        "Review issues above before proceeding",
      sep = "\n"
    )
  })
  
  # ============================================================================
  # HISTORICAL DATA FUNCTIONS
  # ============================================================================
  
  # Reactive function to collect historical data
  get_historical_data <- reactive({
    if (!input$enable_historical) {
      return(list(use_phase2 = FALSE))
    }
    
    if (input$historical_data_type == "summary") {
      # Summary-level data
      # Check if inputs exist before converting
      if (is.null(input$hist_active_n) || is.null(input$hist_active_mean) || 
          is.null(input$hist_active_sd) || is.null(input$hist_placebo_n) || 
          is.null(input$hist_placebo_mean) || is.null(input$hist_placebo_sd)) {
        return(list(use_phase2 = FALSE, error = "Historical data inputs not initialized"))
      }
      
      # Ensure all inputs are numeric
      active_n <- as.numeric(input$hist_active_n)
      active_mean <- as.numeric(input$hist_active_mean)
      active_sd <- as.numeric(input$hist_active_sd)
      placebo_n <- as.numeric(input$hist_placebo_n)
      placebo_mean <- as.numeric(input$hist_placebo_mean)
      placebo_sd <- as.numeric(input$hist_placebo_sd)
      
      # Check if any conversion failed
      if (any(is.na(c(active_n, active_mean, active_sd, placebo_n, placebo_mean, placebo_sd)))) {
        return(list(use_phase2 = FALSE, error = "Invalid numeric values in historical data"))
      }
      
      list(
        use_phase2 = TRUE,
        data_type = "summary",
        active_n = active_n,
        active_mean = active_mean,
        active_sd = active_sd,
        placebo_n = placebo_n,
        placebo_mean = placebo_mean,
        placebo_sd = placebo_sd,
        quality = input$historical_quality,
        integration_method = input$integration_method
      )
    } else {
      # Patient-level data
      summaries <- patient_summaries()
      if (is.null(summaries)) {
        return(list(use_phase2 = FALSE, error = "Patient data not properly processed"))
      }
      
      list(
        use_phase2 = TRUE,
        data_type = "patient",
        active_n = summaries$active_n,
        active_mean = summaries$active_mean,
        active_sd = summaries$active_sd,
        placebo_n = summaries$placebo_n,
        placebo_mean = summaries$placebo_mean,
        placebo_sd = summaries$placebo_sd,
        quality = input$historical_quality,
        integration_method = input$integration_method,
        # Additional patient-level info
        total_patients = summaries$total_n,
        excluded_records = summaries$excluded_records,
        treatment_var = input$treatment_var,
        outcome_var = input$outcome_var
      )
    }
  })
  
  # Historical data summary
  output$historical_summary <- renderText({
    if (!input$enable_historical) {
      return("Historical data integration disabled.")
    }
    
    hist_data <- get_historical_data()
    if (!hist_data$use_phase2) {
      if (!is.null(hist_data$error)) {
        return(paste("Error:", hist_data$error))
      } else {
        return("Historical data not available.")
      }
    }
    
    effect_size <- hist_data$active_mean - hist_data$placebo_mean
    pooled_sd <- sqrt((hist_data$active_sd^2 + hist_data$placebo_sd^2) / 2)
    cohen_d <- effect_size / pooled_sd
    
    # Base summary
    summary_text <- paste(
      "Data Type:", stringr::str_to_title(paste0(hist_data$data_type, " Level")),
      "\nData Quality:", stringr::str_to_title(hist_data$quality),
      "\nIntegration Method:", stringr::str_to_title(hist_data$integration_method),
      "\n",
      "\nSample Sizes:",
      "\n  Active:", hist_data$active_n,
      "\n  Placebo:", hist_data$placebo_n,
      sep = ""
    )
    
    # Add patient-level specific info
    if (hist_data$data_type == "patient") {
      summary_text <- paste(summary_text,
        paste0("\n  Total Patients: ", hist_data$total_patients),
        if (hist_data$excluded_records > 0) paste0("\n  Excluded Records: ", hist_data$excluded_records) else "",
        paste0("\n  Treatment Variable: ", hist_data$treatment_var),
        paste0("\n  Outcome Variable: ", hist_data$outcome_var),
        sep = ""
      )
    }
    
    # Add effect summary
    summary_text <- paste(summary_text,
      "\n",
      "\nObserved Effects:",
      paste0("\n  Active Mean: ", round(hist_data$active_mean, 3)),
      paste0("\n  Placebo Mean: ", round(hist_data$placebo_mean, 3)),
      paste0("\n  Treatment Effect: ", round(effect_size, 3)),
      paste0("\n  Cohen's d: ", round(cohen_d, 3)),
      "\n",
      "\nData Variability:",
      paste0("\n  Active SD: ", round(hist_data$active_sd, 3)),
      paste0("\n  Placebo SD: ", round(hist_data$placebo_sd, 3)),
      paste0("\n  Pooled SD: ", round(pooled_sd, 3)),
      sep = ""
    )
    
    return(summary_text)
  })
  
  # Prior comparison output
  output$prior_comparison <- renderText({
    if (!input$enable_historical) {
      return("Enable historical data to see comparison.")
    }
    
    # Original priors (from Design tab)
    orig_prior_mean_diff <- 0  # Default difference
    orig_prior_sd_diff <- sqrt(1000^2 + 1000^2)  # Default vague priors
    
    # Updated priors with historical data
    hist_data <- get_historical_data()
    
    # Calculate what the posterior would be
    if (length(hist_data) > 1) {
      post_active <- update_normal_prior(0, 1000, hist_data$active_mean, hist_data$active_sd, hist_data$active_n)
      post_placebo <- update_normal_prior(0, 1000, hist_data$placebo_mean, hist_data$placebo_sd, hist_data$placebo_n)
      
      new_mean_diff <- post_active$mean - post_placebo$mean
      new_sd_diff <- sqrt(post_active$var + post_placebo$var)
      
      paste(
        "BEFORE Historical Data:",
        paste0("  Mean: ", round(orig_prior_mean_diff, 3), " (SD: ", round(orig_prior_sd_diff, 1), ")"),
        "",
        "AFTER Historical Data:",
        paste0("  Mean: ", round(new_mean_diff, 3), " (SD: ", round(new_sd_diff, 3), ")"),
        "",
        "Change:",
        paste0("  Delta Mean: ", round(new_mean_diff - orig_prior_mean_diff, 3)),
        paste0("  Delta SD: ", round(new_sd_diff - orig_prior_sd_diff, 1)),
        sep = "\n"
      )
    }
  })
  
  # Expected impact output
  output$expected_impact <- renderText({
    if (!input$enable_historical) {
      return("Enable historical data to see expected impact.")
    }
    
    hist_data <- get_historical_data()
    effect_size <- hist_data$active_mean - hist_data$placebo_mean
    
    impact_level <- if (abs(effect_size) < 0.2) "Minimal" else
                   if (abs(effect_size) < 0.5) "Moderate" else
                   if (abs(effect_size) < 1.0) "Substantial" else "Large"
    
    direction <- if (effect_size < 0) "favorable" else "unfavorable"
    
    sample_impact <- if (abs(effect_size) > 0.3) "May reduce required sample size" else
                    "Sample size impact likely minimal"
    
    paste(
      "Historical Effect Impact:", impact_level,
      paste0("Direction: ", direction, " (effect = ", round(effect_size, 3), ")"),
      "",
      "Expected Outcomes:",
      paste0("- Sample Size: ", sample_impact),
      "- Analysis: More informative Bayesian updating", 
      "- Assurance: Realistic effect size assumptions",
      "",
      "Recommendations:",
      if (impact_level %in% c("Substantial", "Large")) "Strong historical signal - consider integration" else
      "Modest historical signal - integration adds value",
      sep = "\n"
    )
  })
  
  # Data validation output
  output$data_validation <- renderText({
    if (!input$enable_historical) {
      return("Enable historical data to see validation checks.")
    }
    
    hist_data <- get_historical_data()
    
    # Check if historical data is properly loaded
    if (!hist_data$use_phase2 || 
        is.null(hist_data$active_n) || is.null(hist_data$placebo_n) ||
        is.null(hist_data$active_mean) || is.null(hist_data$placebo_mean) ||
        is.null(hist_data$active_sd) || is.null(hist_data$placebo_sd)) {
      return("Historical data not properly configured. Please enter all required values.")
    }
    
    # Validation checks
    checks <- list()
    
    # Sample size check
    total_n <- hist_data$active_n + hist_data$placebo_n
    checks$sample_size <- if (total_n >= 20) "PASS" else "WARNING: Small sample size"
    
    # Effect size reasonableness
    effect_size <- abs(hist_data$active_mean - hist_data$placebo_mean)
    checks$effect_size <- if (effect_size <= 5) "PASS" else "WARNING: Very large effect size"
    
    # SD reasonableness  
    sd_ratio <- max(hist_data$active_sd, hist_data$placebo_sd) / min(hist_data$active_sd, hist_data$placebo_sd)
    checks$sd_ratio <- if (sd_ratio <= 3) "PASS" else "WARNING: Large SD differences"
    
    # Data balance
    n_ratio <- max(hist_data$active_n, hist_data$placebo_n) / min(hist_data$active_n, hist_data$placebo_n)
    checks$balance <- if (n_ratio <= 2) "PASS" else "WARNING: Imbalanced sample sizes"
    
    paste(
      "HISTORICAL DATA VALIDATION REPORT",
      "="*40,
      "",
      "Sample Size Adequacy:", checks$sample_size,
      paste0("  Total N: ", total_n, " (Active: ", hist_data$active_n, ", Placebo: ", hist_data$placebo_n, ")"),
      "",
      "Effect Size Reasonableness:", checks$effect_size,
      paste0("  Treatment difference: ", round(effect_size, 3)),
      "",
      "Variance Homogeneity:", checks$sd_ratio,
      paste0("  SD ratio: ", round(sd_ratio, 2)),
      "",
      "Sample Balance:", checks$balance,
      paste0("  N ratio: ", round(n_ratio, 2)),
      "",
      "OVERALL ASSESSMENT:",
      if (all(grepl("PASS", unlist(checks)))) "Historical data passes all validation checks" else
      "Some concerns identified - review data quality",
      "",
      "Data Quality Rating:", stringr::str_to_upper(hist_data$quality),
      "Integration Method:", stringr::str_to_title(hist_data$integration_method),
      sep = "\n"
    )
  })
  
  # Integration report
  output$integration_report <- renderText({
    if (!input$enable_historical) {
      return("Enable historical data to see integration report.")
    }
    
    hist_data <- get_historical_data()
    
    # Check if historical data is properly loaded
    if (!hist_data$use_phase2 || 
        is.null(hist_data$active_n) || is.null(hist_data$placebo_n)) {
      return("Historical data not properly configured. Please enter all required values.")
    }
    
    paste(
      "HISTORICAL DATA INTEGRATION REPORT",
      "="*45,
      "",
      "DATA SOURCE SUMMARY:",
      paste0("  Type: ", stringr::str_to_title(hist_data$data_type), " Level Data"),
      paste0("  Quality: ", stringr::str_to_title(hist_data$quality)),
      paste0("  Total Sample: ", hist_data$active_n + hist_data$placebo_n, " subjects"),
      "",
      "INTEGRATION APPROACH:",
      paste0("  Method: ", stringr::str_to_title(hist_data$integration_method)),
      if (hist_data$integration_method %in% c("analysis", "both")) "  - Analysis priors updated (informative Bayesian analysis)" else "",
      if (hist_data$integration_method %in% c("assurance", "both")) "  - Assurance priors updated (realistic design assumptions)" else "",
      "",
      "EXPECTED BENEFITS:",
      "  - More precise prior information for Phase 3",
      "  - Improved sample size calculations", 
      "  - Better interim analysis predictions",
      "  - Reduced Phase 3 risk through historical learning",
      "",
      "RECOMMENDATIONS:",
      "  1. Review updated priors in Prior Visualization tab",
      "  2. Run sample size analysis in Study Design tab", 
      "  3. Compare results with/without historical data",
      "  4. Consider sensitivity analysis with different integration methods",
      "",
      "STATUS: Historical data ready for Phase 3 design integration",
      sep = "\n"
    )
  })
  
  # ============================================================================
  # METHODOLOGY MODAL
  # ============================================================================
  
  observeEvent(input$show_methodology, {
    showModal(modalDialog(
      title = "Bayesian Sample Size Methodology",
      size = "l",
      
      h4("Normal-Normal Model"),
      p("For continuous endpoints with independent normal priors:"),
      withMathJax(),
      p("$$X_c \\sim N(\\mu_c, \\sigma_c^2), \\quad X_t \\sim N(\\mu_t, \\sigma_t^2)$$"),
      p("$$\\mu_c \\sim N(\\mu_{0c}, \\sigma_{0c}^2), \\quad \\mu_t \\sim N(\\mu_{0t}, \\sigma_{0t}^2)$$"),
      
      h4("Success Criteria"),
      p("Trial success is defined as:"),
      p("$$P(\\Delta < \\text{dTPP} \\mid \\text{Data}) > \\eta$$"),
      p("where $$\\Delta = \\mu_t - \\mu_c$$ is the treatment difference."),
      
      h4("Operating Characteristics"),
      tags$ul(
        tags$li(strong("PoS (Power):"), "Probability of success under assumed true effect"),
        tags$li(strong("Type I Error:"), "False positive rate under null hypothesis"), 
        tags$li(strong("Assurance:"), "Average PoS over design prior uncertainty"),
        tags$li(strong("ATIE:"), "Average Type I Error when null varies slightly")
      ),
      
      h4("Computational Methods"),
      tags$dl(
        tags$dt("Analytic Method (Default):"), tags$dd("Fast closed-form calculations using Normal distribution theory. Provides exact results instantaneously."),
        tags$dt("Simulation Method:"), tags$dd("Monte Carlo approach with t-distribution for unknown variance scenarios.")
      ),
      
      h4("Key Concepts"),
      tags$dl(
        tags$dt("Analysis Prior:"), tags$dd("Used for Bayesian updating (typically non-informative)"),
        tags$dt("Design Prior:"), tags$dd("Represents uncertainty about true effect for assurance"),
        tags$dt("dTPP:"), tags$dd("Target Product Profile - minimum clinically meaningful difference"), 
        tags$dt("eta:"), tags$dd("Posterior probability threshold for declaring success")
      ),
      
      footer = modalButton("Close")
    ))
  })
  
  # ============================================================================
  # ANALYSIS STATUS UPDATES
  # ============================================================================
  
  # Update analysis status
  observe({
    design_res <- design_results()
    
    if (is.null(design_res)) {
      status_html <- '<p style="margin: 0; color: #6c757d; font-style: italic;">Ready to run analysis</p>'
    } else {
      n_scenarios <- nrow(design_res)
      max_pos <- max(design_res$PoS, na.rm = TRUE)
      min_alpha <- min(design_res$Type1Error, na.rm = TRUE) 
      
      # Check if targets are met
      targets_met <- any(design_res$PoS >= input$target_power & design_res$Type1Error <= input$target_alpha)
      
      if (targets_met) {
        optimal_n <- design_res[PoS >= input$target_power & Type1Error <= input$target_alpha, min(Total_N)]
        status_color <- "success"
        icon_class <- "fa-check-circle"
        status_text <- paste("Optimal N found:", optimal_n)
      } else {
        status_color <- "warning" 
        icon_class <- "fa-exclamation-triangle"
        status_text <- "Targets not achieved in range"
      }
      
      status_html <- paste0(
        '<div style="color: ', if(targets_met) '#155724' else '#856404', ';">',
        '<p style="margin: 0; font-weight: bold;">', status_text, '</p>',
        '<small>Max PoS: ', scales::percent(max_pos, accuracy = 0.1), 
        ' | Min Alpha: ', scales::percent(min_alpha, accuracy = 0.1), '</small>',
        '</div>'
      )
    }
    
    shinyjs::html("analysis_status", status_html)
  })

  
  # ============================================================================
  # PRESET CONFIGURATIONS
  # ============================================================================
  
  observeEvent(input$preset_small, {
    updateNumericInput(session, "n_min", value = 10)
    updateNumericInput(session, "n_max", value = 30)
    updateNumericInput(session, "n_step", value = 2)
    updateNumericInput(session, "n_sim", value = 1000)  # Smaller for analytic method
    updateTabsetPanel(session, "design_input_tabs", selected = "sample_tab")
    showNotification("Small study preset applied (analytic method)", type = "message")
  })
  
  observeEvent(input$preset_medium, {
    updateNumericInput(session, "n_min", value = 25)
    updateNumericInput(session, "n_max", value = 75)
    updateNumericInput(session, "n_step", value = 5)
    updateNumericInput(session, "n_sim", value = 2000)  # Smaller for analytic method
    updateTabsetPanel(session, "design_input_tabs", selected = "sample_tab")
    showNotification("Medium study preset applied (analytic method)", type = "message")
  })
  
  observeEvent(input$preset_large, {
    updateNumericInput(session, "n_min", value = 50)
    updateNumericInput(session, "n_max", value = 150)
    updateNumericInput(session, "n_step", value = 10)
    updateNumericInput(session, "n_sim", value = 5000)  # Smaller for analytic method
    updateTabsetPanel(session, "design_input_tabs", selected = "sample_tab")
    showNotification("Large study preset applied (analytic method)", type = "message")
  })

  
  # ============================================================================
  # TAB-SPECIFIC OUTPUT FUNCTIONS
  # ============================================================================
  
  # Sample size preview
  output$sample_size_preview <- renderText({
    if (input$n_min >= input$n_max) {
      return("Error: Maximum N must be greater than minimum N")
    }
    
    n_c_vec <- seq(input$n_min, input$n_max, by = input$n_step)
    if (!input$n_max %in% n_c_vec) {
      n_c_vec <- c(n_c_vec, input$n_max)
    }
    
    total_scenarios <- length(n_c_vec)
    
    # Calculate etas scenarios
    etas_vec <- tryCatch({
      as.numeric(unlist(strsplit(gsub("\\s", "", input$etas_design), ",")))
    }, error = function(e) c(0.8))
    
    eta_scenarios <- length(etas_vec)
    
    total_combinations <- total_scenarios * eta_scenarios
    
    # Runtime estimation depends on method
    if (input$known_var) {
      # Analytic method - nearly instantaneous
      runtime_info <- "< 1 second (analytic)"
      method_info <- "Method: Analytic (exact calculations)"
    } else {
      # Simulation method - depends on number of simulations
      n_sim_value <- if(!is.null(input$n_sim)) input$n_sim else 2000
      estimated_time <- round(total_combinations * n_sim_value / 50000, 1)
      runtime_info <- paste(estimated_time, "minutes (simulation)")
      method_info <- paste0("Method: Simulation (", format(n_sim_value, big.mark = ","), " iterations)")
    }
    
    paste(
      "Sample Size Scenarios:", total_scenarios,
      "\nEta Thresholds:", eta_scenarios, 
      "\nTotal Combinations:", total_combinations,
      paste0("\n", method_info),
      "\nEstimated Runtime:", runtime_info,
      "\n\nPlacebo N range:", paste(range(n_c_vec), collapse = " to "),
      "\nTreatment N range:", paste(range(ceiling(n_c_vec * input$n_ratio)), collapse = " to "),
      "\nTotal N range:", paste(range(n_c_vec + ceiling(n_c_vec * input$n_ratio)), collapse = " to ")
    )
  })
  
  # Effect size summary
  output$effect_size_summary <- renderText({
    true_diff <- input$true_active_mean - input$true_placebo_mean
    pooled_sd <- sqrt((input$true_active_sd^2 + input$true_placebo_sd^2) / 2)
    cohen_d <- true_diff / pooled_sd
    
    interpretation <- if (abs(cohen_d) < 0.2) "Very Small" else
                     if (abs(cohen_d) < 0.5) "Small" else
                     if (abs(cohen_d) < 0.8) "Medium" else "Large"
    
    paste(
      "Treatment Difference:", round(true_diff, 3),
      "\nPooled SD:", round(pooled_sd, 3),
      "\nCohen's d:", round(cohen_d, 3),
      "\nEffect Size:", interpretation,
       "\nMethod:", ifelse(input$known_var, "Analytic (Fast & Exact)", "Simulation (t-distribution)")
    )
  })
  
  # Prior summary
  output$prior_summary <- renderText({
    if (input$model_type != "nn") return("Select Normal-Normal model to see prior summary")
    
    prior_diff_mean <- input$prior_active_mean - input$prior_placebo_mean
    prior_diff_sd <- sqrt(input$prior_active_sd^2 + input$prior_placebo_sd^2)
    
    informativeness <- if (prior_diff_sd > 100) "Non-informative" else
                      if (prior_diff_sd > 10) "Weakly informative" else
                      "Informative"
    
    paste(
      "Prior on Difference:",
      "\n  Mean:", round(prior_diff_mean, 3),
      "\n  SD:", round(prior_diff_sd, 3),
      "\n  Type:", informativeness,
      "\n\nIndividual Arm Priors:",
      "\n  Active: N(", input$prior_active_mean, ", ", input$prior_active_sd, "^2)",
      "\n  Placebo: N(", input$prior_placebo_mean, ", ", input$prior_placebo_sd, "^2)"
    )
  })
  
  # Assurance summary
  output$assurance_summary <- renderText({
    assure_diff_mean <- input$assurance_active_mean - input$assurance_placebo_mean
    assure_diff_sd <- sqrt(input$assurance_active_sd^2 + input$assurance_placebo_sd^2)
    
    # 95% credible interval for difference
    ci_lower <- assure_diff_mean - 1.96 * assure_diff_sd
    ci_upper <- assure_diff_mean + 1.96 * assure_diff_sd
    
    paste(
      "Design Prior on Difference:",
      "\n  Mean:", round(assure_diff_mean, 3),
      "\n  SD:", round(assure_diff_sd, 3),
      "\n  95% CI: [", round(ci_lower, 3), ", ", round(ci_upper, 3), "]",
      "\n\nThis represents your uncertainty",
      "\nabout the true treatment effect",
      "\nprior to seeing any data."
    )
  })
  
  # Criteria summary
  output$criteria_summary <- renderText({
    criteria <- get_criteria_data()
    if (length(criteria) == 0) {
      return("No criteria defined yet.")
    }
    
    summary_lines <- c("Current Success Criteria:")
    
    for (i in seq_along(criteria)) {
      crit <- criteria[[i]]
      if (!is.null(crit$name) && !is.null(crit$dTPP) && !is.null(crit$direction) && !is.null(crit$eta)) {
        operator <- if(crit$direction == "lower") "<" else ">"
        base_line <- paste0("  ", i, ". ", crit$name, ": P(Delta ", operator, " ", crit$dTPP, " | Data) > eta")
        
        # Add eta scenarios information
        if (!is.null(crit$etas) && length(crit$etas) > 0) {
          eta_info <- if (length(crit$etas) == 1) {
            paste0(" (eta = ", crit$etas, ")")
          } else {
            paste0(" (eta scenarios: ", paste(crit$etas, collapse = ", "), ")")
          }
          base_line <- paste0(base_line, eta_info)
        }
        
        summary_lines <- c(summary_lines, base_line)
      }
    }
    
    if (length(criteria) > 1) {
      summary_lines <- c(summary_lines, "", "Trial succeeds when ALL criteria are met.")
    }
    
    # Add design search information
    total_scenarios <- prod(sapply(criteria, function(c) {
      if (is.null(c$etas) || length(c$etas) == 0) return(1)
      return(length(c$etas))
    }))
    
    if (total_scenarios > 1) {
      summary_lines <- c(summary_lines, "", 
                         paste("Design Search: Testing", total_scenarios, "eta scenario combinations"))
    }
    
    paste(summary_lines, collapse = "\n")
  })
  
  # Computational impact warning
  output$computational_impact <- renderText({
    criteria <- get_criteria_data()
    if (length(criteria) == 0) return("No criteria defined.")
    
    # Calculate total scenario combinations
    scenario_counts <- sapply(criteria, function(c) {
      if (is.null(c$etas) || length(c$etas) == 0) {
        return(1)  # Single scenario fallback
      }
      return(length(c$etas))
    })
    
    total_scenarios <- prod(scenario_counts)
    sample_sizes <- ceiling((input$n_max - input$n_min) / input$n_step) + 1
    total_calculations <- total_scenarios * sample_sizes
    
    # Create detailed breakdown
    scenario_breakdown <- paste(scenario_counts, collapse = " x ")
    
    # Warning with user's preferred threshold (> 100)
    if (total_calculations > 500) {
      status_icon <- "[!]"
      warning_text <- "Large computation - consider reducing scenarios for faster results."
    } else if (total_calculations > 100) {
      status_icon <- "[*]"
      warning_text <- "Moderate computation - analysis may take 1-2 minutes, but you can proceed."
    } else {
      status_icon <- "[OK]"
      warning_text <- "Efficient computation."
    }
    
    paste(
      status_icon, "Computational Load:",
      "\nScenario combinations:", scenario_breakdown, "=", total_scenarios,
      "\nSample size points:", sample_sizes,
      "\nTotal calculations:", total_calculations,
      "\n", warning_text
    )
  })
  
  # Interim criteria display
  output$interim_criteria_display <- renderText({
    criteria <- get_criteria_data()
    if (length(criteria) == 0) {
      return("No criteria defined. Please configure criteria in the Success Criteria tab.")
    }
    
    primary <- criteria[[1]]
    if (!is.null(primary$name) && !is.null(primary$dTPP) && !is.null(primary$direction) && !is.null(primary$eta)) {
      operator <- if(primary$direction == "lower") "<" else ">"
      paste("Primary Criterion:", primary$name,
            "\nTarget Profile (dTPP):", primary$dTPP,
            "\nDirection:", ifelse(primary$direction == "lower", "Lower is better", "Higher is better"),
            "\nSuccess Threshold (eta):", primary$eta)
    } else {
      "Primary criterion not fully configured."
    }
  })
  
  # Progress info during analysis
  output$progress_info <- renderText({
    if (!is.null(input$n_min) && !is.null(input$n_max) && !is.null(input$n_step)) {
      n_scenarios <- length(seq(input$n_min, input$n_max, by = input$n_step))
      
      if (input$known_var) {
        # Analytic method
        paste(
          "Scenarios:", n_scenarios,
          "\nMethod: Analytic (exact calculations)",
          "\nNo simulations required"
        )
      } else {
        # Simulation method
        n_sim_value <- if(!is.null(input$n_sim)) input$n_sim else 2000
        total_sims <- n_scenarios * n_sim_value
        
        paste(
          "Scenarios:", n_scenarios,
          "\nSimulations per scenario:", format(n_sim_value, big.mark = ","),
          "\nTotal simulations:", format(total_sims, big.mark = ",")
        )
      }
    }
  })
  
  # ============================================================================
  # DESIGN STAGE ANALYSIS
  # ============================================================================
  
  observeEvent(input$run_design, {
    
    debug_log("Starting sample size analysis")
    
    # Validate inputs
    if (input$n_min >= input$n_max) {
      showNotification("Maximum N must be greater than minimum N", type = "error")
      return()
    }
    
    # Only validate simulations if using simulation method
    if (!input$known_var) {
      n_sim_value <- if(!is.null(input$n_sim)) input$n_sim else 2000
      if (n_sim_value < 1000) {
        showNotification("Consider using at least 1000 simulations for stable results", type = "warning")
      }
    }
    
    # Show progress
    showNotification("Starting sample size analysis...", type = "message", duration = 3)
    
    # Get dynamic criteria with eta scenarios
    criteria_with_etas <- get_criteria_data()
    if (length(criteria_with_etas) == 0) {
      showNotification("At least one success criterion must be defined.", type = "error")
      return()
    }
    
    debug_log("Number of criteria:", length(criteria_with_etas))
    for (i in seq_along(criteria_with_etas)) {
      debug_log("Criterion", i, ":", criteria_with_etas[[i]]$name, 
                "- Etas:", paste(criteria_with_etas[[i]]$etas, collapse = ", "))
    }
    
    # Validate that all criteria have eta scenarios
    for (i in seq_along(criteria_with_etas)) {
      if (is.null(criteria_with_etas[[i]]$etas) || length(criteria_with_etas[[i]]$etas) == 0) {
        showNotification(paste("Criterion", i, "has no valid eta scenarios. Using default."), type = "warning")
        criteria_with_etas[[i]]$etas <- c(0.6, 0.8, 0.9)
      }
    }
    
    # Prepare parameters
    params <- list(
      n.min = input$n_min,
      n.max = input$n_max,
      n.step = input$n_step,
      n.ratio = input$n_ratio,
      n.sim = if(input$known_var) 1000 else (if(!is.null(input$n_sim)) input$n_sim else 2000),
      target.power = input$target_power,
      target.alpha = input$target_alpha,
      data.parms = list(
        mu = c(input$true_active_mean, input$true_placebo_mean),
        sd = c(input$true_active_sd, input$true_placebo_sd),
        KnownVar = input$known_var
      ),
      nn = list(
        mu0 = c(input$prior_active_mean, input$prior_placebo_mean),
        sd0 = c(input$prior_active_sd, input$prior_placebo_sd)
      ),
      criteria = criteria_with_etas,
      assurance.mu = c(input$assurance_active_mean, input$assurance_placebo_mean),
      assurance.sd = c(input$assurance_active_sd, input$assurance_placebo_sd),
      ATIE.mu = c(input$atie_active_mean, input$atie_placebo_mean),
      ATIE.sd = c(input$atie_active_sd, input$atie_placebo_sd)
    )
    
    # Get historical data if enabled
    hist_data <- get_historical_data()
    
    # Run analysis with historical data integration
    tryCatch({
      if (hist_data$use_phase2) {
        results <- run_design_analysis(params, hist_data, hist_data$integration_method)
        design_results(results)
        
        # Show integration info
        showNotification(
          "Analysis completed with historical data integration!", 
          type = "message", 
          duration = 5
        )
      } else {
        results <- run_design_analysis(params)
        design_results(results)
        showNotification("Analysis completed successfully!", type = "message")
      }
    }, error = function(e) {
      showNotification(paste("Error in analysis:", e$message), type = "error")
    })
  })
  
  # ============================================================================
  # DESIGN STAGE OUTPUTS
  # ============================================================================
  
  # Calculate number of scenarios and handle pagination
  n_scenarios <- reactive({
    results <- design_results()
    if (is.null(results)) return(0)
    
    eta_cols <- grep("^Eta_", names(results), value = TRUE)
    if (length(eta_cols) == 0) return(1)
    
    # Count unique combinations
    unique_combos <- unique(results[, ..eta_cols])
    return(nrow(unique_combos))
  })
  
  # Update total pages when results change
  observe({
    n_sc <- n_scenarios()
    if (n_sc > 0) {
      total_pages(ceiling(n_sc / 16))  # 16 scenarios per page
      # Reset to page 1 when new results arrive
      current_page(1)
    }
  })
  
  # Show pagination control
  output$show_pagination <- reactive({
    n_scenarios() > 16
  })
  outputOptions(output, "show_pagination", suspendWhenHidden = FALSE)
  
  # Pagination controls UI
  output$pagination_controls <- renderUI({
    if (total_pages() > 1) {
      fluidRow(
        column(4,
          actionButton("prev_page", "Previous", 
            icon = icon("chevron-left"),
            class = "btn-sm",
            disabled = current_page() <= 1)
        ),
        column(4,
          numericInput("page_number", NULL, 
            value = current_page(), 
            min = 1, 
            max = total_pages(), 
            step = 1,
            width = "100%")
        ),
        column(4,
          actionButton("next_page", "Next", 
            icon = icon("chevron-right"),
            class = "btn-sm",
            disabled = current_page() >= total_pages())
        )
      )
    }
  })
  
  # Pagination info text
  output$pagination_info <- renderText({
    if (total_pages() > 1) {
      paste0("Showing scenarios ", 
             ((current_page() - 1) * 16 + 1), "-", 
             min(current_page() * 16, n_scenarios()), 
             " of ", n_scenarios())
    }
  })
  
  # Handle pagination controls
  observeEvent(input$prev_page, {
    if (current_page() > 1) {
      current_page(current_page() - 1)
    }
  })
  
  observeEvent(input$next_page, {
    if (current_page() < total_pages()) {
      current_page(current_page() + 1)
    }
  })
  
  observeEvent(input$page_number, {
    if (!is.null(input$page_number) && 
        input$page_number >= 1 && 
        input$page_number <= total_pages()) {
      current_page(input$page_number)
    }
  })
  
  output$oc_plot <- renderGirafe({
    results <- design_results()
    if (is.null(results)) {
      # Create a simple placeholder plot
      p <- ggplot() + 
        annotate("text", x = 0.5, y = 0.5, label = "Run analysis to see results", size = 6) +
        theme_void() +
        xlim(0, 1) + ylim(0, 1)
      
      return(girafe(ggobj = p, width_svg = 8, height_svg = 6))
    }
    
    debug_log("Rendering OC plot - Total rows:", nrow(results))
    debug_log("Scenarios:", n_scenarios(), "- Current page:", current_page(), "/", total_pages())
    
    # Create the operating characteristics plot with pagination
    p <- viz_operating_characteristics(
      data = results, 
      target_power = input$target_power, 
      target_alpha = input$target_alpha,
      max_scenarios = 16,
      scenario_page = current_page()
    )
    
    # Use girafe for interactive plot with proper Greek letters
    girafe(
      ggobj = p, 
      width_svg = 10, 
      height_svg = 8,
      options = list(
        opts_hover_inv(css = "opacity:0.1;"),
        opts_hover(css = "stroke-width:2;cursor:pointer;"),
        opts_tooltip(
          css = paste0(
            "background-color:white;",
            "color:black;",
            "border:2px solid #333;",
            "border-radius:5px;",
            "padding:8px 12px;",
            "font-size:14px;",
            "font-family:Arial,Helvetica,sans-serif;",
            "box-shadow:0 2px 10px rgba(0,0,0,0.5);",
            "z-index:1000;",
            "white-space:nowrap;"
          ),
          use_fill = FALSE,
          use_stroke = FALSE,
          opacity = 1,
          delay_mouseout = 100,
          delay_mouseover = 50
        ),
        opts_zoom(min = 0.5, max = 3),
        opts_sizing(rescale = TRUE, width = 1)
      )
    )
  })
  
  output$design_table <- DT::renderDataTable({
    results <- design_results()
    if (is.null(results)) return(NULL)
    
    datatable(results,
      rownames = FALSE,
      caption = "Sample Size Analysis Results",
      options = list(
        dom = 'Bfrtip',
        scrollX = TRUE,
        pageLength = 15,
        columnDefs = list(
          list(className = 'dt-center', targets = "_all")
        )
      ),
      filter = "top"
    ) %>% 
    formatPercentage(c("PoS", "Type1Error", "Assurance", "ATIE"), digits = 1)
  })
  
  output$design_summary <- renderText({
    results <- design_results()
    if (is.null(results)) return("Run analysis to see summary statistics")
    
    # Calculate summary statistics
    optimal_n <- results[PoS >= input$target_power & Type1Error <= input$target_alpha, min(Total_N, na.rm = TRUE)]
    if (is.infinite(optimal_n)) optimal_n <- "Not achieved within search range"
    
    paste(
      "SAMPLE SIZE ANALYSIS SUMMARY",
      paste(rep("=", 50), collapse = ""),
      paste("Optimal Total N:", optimal_n),
      paste("Target Power:", scales::percent(input$target_power)),
      paste("Target Alpha:", scales::percent(input$target_alpha)),
      "",
      "Operating Characteristics:",
      paste("- Max PoS achieved:", scales::percent(max(results$PoS, na.rm = TRUE))),
      paste("- Min Type I Error:", scales::percent(min(results$Type1Error, na.rm = TRUE))),
      paste("- Max Assurance:", scales::percent(max(results$Assurance, na.rm = TRUE))),
      "",
      if(input$known_var) "Method: Analytic (exact calculations)" else 
        paste("Simulations run:", formatC(if(!is.null(input$n_sim)) input$n_sim else 2000, format = "f", big.mark = ",", digits = 0)),
      paste("Analysis completed at:", Sys.time()),
      sep = "\n"
    )
  })
  
  # ============================================================================
  # INTERIM ANALYSIS
  # ============================================================================
  
  observeEvent(input$run_interim, {
    
    # Validate inputs
    if (input$interim_active_n >= input$final_active_n || 
        input$interim_placebo_n >= input$final_placebo_n) {
      showNotification("Final sample sizes must be larger than interim sizes", type = "error")
      return()
    }
    
    showNotification("Running interim analysis...", type = "message")
    
    # Prepare parameters for interim analysis
    current_data <- list(
      mean = c(input$interim_active_mean, input$interim_placebo_mean),
      sd = c(input$interim_active_sd, input$interim_placebo_sd),
      n = c(input$interim_active_n, input$interim_placebo_n)
    )
    
    future_n <- list(
      active = input$final_active_n - input$interim_active_n,
      placebo = input$final_placebo_n - input$interim_placebo_n
    )
    
    prior_params <- list(
      trt.prior.mu = input$interim_prior_active_mean,
      plb.prior.mu = input$interim_prior_placebo_mean,
      trt.prior.sd = input$interim_prior_active_sd,
      plb.prior.sd = input$interim_prior_placebo_sd
    )
    
    # Get CPoS assumption value
    cpos_assumption <- switch(input$cpos_assumption,
      "current" = "current",
      "TPP" = "TPP",
      "custom" = input$cpos_custom_value
    )
    
    # Use the first (primary) criterion for interim analysis
    criteria_list <- get_criteria_data()
    if (length(criteria_list) == 0) {
      showNotification("No success criteria defined. Please configure criteria first.", type = "error")
      return()
    }
    
    primary_criterion <- criteria_list[[1]]
    
    # Run interim analysis
    tryCatch({
      results <- run_interim_analysis(
        current_data = current_data,
        future_n = future_n,
        prior_params = prior_params,
        dTPP = primary_criterion$dTPP,
        eta = primary_criterion$eta,
        cpos_assumption = cpos_assumption
      )
      
      interim_results(results)
      showNotification("Interim analysis completed!", type = "message")
    }, error = function(e) {
      showNotification(paste("Error in interim analysis:", e$message), type = "error")
    })
  })
  
  # ============================================================================
  # INTERIM ANALYSIS OUTPUTS
  # ============================================================================
  
  output$pos_comparison_plot <- renderGirafe({
    results <- interim_results()
    if (is.null(results)) {
      p <- ggplot() + 
        annotate("text", x = 0.5, y = 0.5, label = "Run interim analysis to see results", size = 6) +
        theme_void() +
        xlim(0, 1) + ylim(0, 1)
      
      return(girafe(ggobj = p, width_svg = 8, height_svg = 6))
    }
    
    # Create comparison data
    comparison_data <- data.frame(
      Analysis = c("CPoS", "PPoS"),
      Probability = c(results$cpos$PoS, results$ppos$PoS),
      stringsAsFactors = FALSE
    )
    
    # Create comparison plot using ggplot2
    p <- ggplot(comparison_data, aes(x = Analysis, y = Probability)) +
      geom_col(aes(fill = Analysis), alpha = 0.8, width = 0.6) +
      ggiraph::geom_hline_interactive(
        yintercept = 0.2, 
        linetype = "dashed", 
        color = "red", 
        alpha = 0.7,
        tooltip = "<b>Futility Threshold</b><br/>20% - Consider stopping for futility",
        data_id = "futility_line"
      ) +
      ggiraph::geom_hline_interactive(
        yintercept = 0.85, 
        linetype = "dashed", 
        color = "green", 
        alpha = 0.7,
        tooltip = "<b>Efficacy Threshold</b><br/>85% - Consider stopping for efficacy",
        data_id = "efficacy_line"
      ) +
      scale_fill_manual(values = c("CPoS" = "#3498db", "PPoS" = "#2ecc71")) +
      scale_y_continuous(labels = scales::percent_format(), limits = c(0, 1)) +
      labs(
        title = "Conditional vs Predictive Probability of Success",
        x = "Analysis Type",
        y = "Probability",
        fill = "Analysis Type"
      ) +
      theme_bw() +
      theme(
        legend.position = "none",
        plot.title = element_text(hjust = 0.5)
      ) +
      annotate("text", x = 2.3, y = 0.22, label = "Futility", color = "red", size = 3) +
      annotate("text", x = 2.3, y = 0.87, label = "Efficacy", color = "green", size = 3)
    
    girafe(
      ggobj = p,
      width_svg = 8,
      height_svg = 6,
      options = list(
        opts_hover(css = "stroke-width:2;"),
        opts_zoom(min = 0.5, max = 2)
      )
    )
  })
  
  output$pos_summary <- renderText({
    results <- interim_results()
    if (is.null(results)) return("Run interim analysis to see summary")
    
    # Decision recommendations
    cpos_val <- results$cpos$PoS
    ppos_val <- results$ppos$PoS
    
    decision <- if (ppos_val < 0.2) {
      "RECOMMEND FUTILITY STOP"
    } else if (cpos_val > 0.85) {
      "CONSIDER EFFICACY STOP"
    } else {
      "CONTINUE TRIAL"
    }
    
    paste(
      "INTERIM ANALYSIS SUMMARY",
      "="*40,
      paste("Current difference observed:", 
            round(input$interim_active_mean - input$interim_placebo_mean, 3)),
      "",
      "PROBABILITY OF SUCCESS:",
      paste("  CPoS (Conditional):", scales::percent(cpos_val, accuracy = 0.1)),
      paste("  PPoS (Predictive):", scales::percent(ppos_val, accuracy = 0.1)),
      "",
      "INTERIM DECISION GUIDANCE:",
      paste(" ", decision),
      "",
      "Current posterior mean difference:", 
      round(results$cpos$current.post.mean, 3),
      paste("Required future difference for success:", 
            round(results$cpos$required.future.diff, 3)),
      sep = "\n"
    )
  })
  
  output$pred_dist_plot <- renderGirafe({
    results <- interim_results()
    if (is.null(results)) {
      p <- ggplot() + 
        annotate("text", x = 0.5, y = 0.5, label = "Run interim analysis to see results", size = 6) +
        theme_void() +
        xlim(0, 1) + ylim(0, 1)
      
      return(girafe(ggobj = p, width_svg = 8, height_svg = 6))
    }
    
    # Create predictive distribution plot
    x_seq <- seq(-10, 5, length.out = 200)
    
    dist_data <- data.frame(
      x = rep(x_seq, 2),
      density = c(
        dnorm(x_seq, mean = results$cpos$pred.mean, sd = results$cpos$pred.sd),
        dnorm(x_seq, mean = results$ppos$pred.mean, sd = results$ppos$pred.sd)
      ),
      Distribution = rep(c("CPoS Distribution", "PPoS Distribution"), each = length(x_seq))
    )
    
    p <- ggplot(dist_data, aes(x = x, y = density)) +
      geom_line(aes(color = Distribution), size = 1.2) +
      geom_vline(xintercept = results$cpos$required.future.diff, 
                 linetype = "dashed", color = "red", alpha = 0.7) +
      scale_color_manual(values = c("CPoS Distribution" = "#3498db", "PPoS Distribution" = "#2ecc71")) +
      labs(
        title = "Predictive Distributions for Future Data",
        x = "Future Treatment Difference (Delta)",
        y = "Density",
        color = "Distribution Type"
      ) +
      theme_bw() +
      theme(
        plot.title = element_text(hjust = 0.5),
        legend.position = "bottom"
      ) +
      annotate("text", 
               x = results$cpos$required.future.diff + 0.5, 
               y = max(dist_data$density) * 0.8, 
               label = "Required\nDifference", 
               color = "red", size = 3)
    
    girafe(
      ggobj = p,
      width_svg = 10,
      height_svg = 6,
      options = list(
        opts_hover(css = "stroke-width:3;"),
        opts_zoom(min = 0.5, max = 2)
      )
    )
  })
  
  output$decision_guidance <- renderUI({
    results <- interim_results()
    if (is.null(results)) return(p("Run interim analysis to see decision guidance"))
    
    cpos_val <- results$cpos$PoS
    ppos_val <- results$ppos$PoS
    
    # Determine recommendation styling
    if (ppos_val < 0.2) {
      status_color <- "danger"
      recommendation <- "STOP FOR FUTILITY"
      explanation <- "The predictive probability of success is very low. Consider stopping the trial."
    } else if (cpos_val > 0.85) {
      status_color <- "success"
      recommendation <- "CONSIDER STOPPING FOR EFFICACY"
      explanation <- "The conditional probability of success is high. Consider early efficacy stop."
    } else {
      status_color <- "warning"
      recommendation <- "CONTINUE TRIAL"
      explanation <- "Intermediate probability of success. Continue to planned completion."
    }
    
    tagList(
      div(class = paste0("alert alert-", status_color),
          style = "font-size: 18px; font-weight: bold;",
          h4(icon("exclamation-triangle"), recommendation)
      ),
      
      p(explanation),
      
      h5("Detailed Analysis:"),
      tags$ul(
        tags$li(paste("Current observed difference:", 
                     round(input$interim_active_mean - input$interim_placebo_mean, 3))),
        tags$li(paste("Current posterior mean:", 
                     round(results$cpos$current.post.mean, 3))),
        tags$li(paste("Required future difference:", 
                     round(results$cpos$required.future.diff, 3))),
        tags$li(paste("CPoS assumes future effect =", 
                     round(results$cpos$pred.mean, 3))),
        tags$li(paste("PPoS integrates uncertainty (SD =", 
                     round(results$ppos$pred.sd, 3), ")"))
      ),
      
      h5("Next Steps:"),
      if (ppos_val < 0.2) {
        tags$ul(
          tags$li("Review futility criteria with trial team"),
          tags$li("Consider adaptive modifications if feasible"),
          tags$li("Document rationale for stopping decision")
        )
      } else if (cpos_val > 0.85) {
        tags$ul(
          tags$li("Evaluate early efficacy stopping criteria"),
          tags$li("Assess regulatory implications"),
          tags$li("Consider additional safety data needs")
        )
      } else {
        tags$ul(
          tags$li("Continue enrollment as planned"),
          tags$li("Schedule next interim analysis"),
          tags$li("Monitor key operational metrics")
        )
      }
    )
  })
  
  # ============================================================================
  # DOWNLOAD HANDLER
  # ============================================================================
  
  output$download_design <- downloadHandler(
    filename = function() {
      paste0("bayesian_design_results_", Sys.Date(), ".csv")
    },
    content = function(file) {
      results <- design_results()
      if (!is.null(results)) {
        write.csv(results, file, row.names = FALSE)
      }
    }
  )
}

# ==============================================================================
# RUN APPLICATION
# ==============================================================================

shinyApp(ui = ui, server = server)

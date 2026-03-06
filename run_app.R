# ==============================================================================
# Bayesian Clinical Trial Design Shiny App - Launch Script
# ==============================================================================

# Install required packages if not already installed
required_packages <- c(
  "shiny", "shinydashboard", "DT", "ggplot2", "ggiraph", 
  "data.table", "shinyWidgets", "shinycssloaders", "shinyjs", 
  "stringr", "readr", "readxl", "haven", "dplyr", "scales"
)

missing_packages <- required_packages[!required_packages %in% installed.packages()[,"Package"]]

if (length(missing_packages) > 0) {
  cat("Installing missing packages:", paste(missing_packages, collapse = ", "), "\n")
  install.packages(missing_packages, repos = "https://cran.rstudio.com/")
  cat("Package installation completed.\n\n")
}

# Load the application
cat("Loading Bayesian Clinical Trial Design App...\n")
cat("Features included:\n")
cat("  ✓ Sample size estimation with Bayesian methods\n")
cat("  ✓ Historical data integration (summary & patient-level)\n")
cat("  ✓ Interim analysis capabilities\n")
cat("  ✓ Interactive visualizations\n")
cat("  ✓ Multiple file format support\n\n")

# Source the app
source("bayesian_designer_app.R")

# Launch the app
cat("Starting Shiny application...\n")
cat("The app will open in your default web browser.\n")
cat("To stop the app, press Ctrl+C or close this R session.\n\n")

# Run the app
runApp(shinyApp(ui = ui, server = server), launch.browser = TRUE)


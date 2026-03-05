# Bayesian Sample Size Designer - Shiny App

This Shiny application implements Bayesian sample size estimation for 2-arm continuous endpoint studies, based on the methodology from `BayesianDesigner_2arm_continuous.qmd`.

## Overview

The app provides two main analysis modes:

### 1. **Design Stage** - Sample Size Determination
- Determine optimal sample sizes through simulation
- Evaluate operating characteristics (PoS, Type I Error, Assurance)
- Support for multiple success criteria and decision thresholds
- Bayesian assurance calculations with design priors
- Interactive visualizations and exportable results

### 2. **Analysis Stage** - Interim Analysis
- Calculate Conditional Probability of Success (CPoS)
- Calculate Predictive Probability of Success (PPoS)
- Decision guidance for futility/efficacy stops
- Flexible assumptions for future treatment effects

## Key Features

- **Interactive Parameter Setting**: Easy-to-use interface for all study parameters
- **Real-time Calculations**: Efficient Bayesian computations with progress indicators
- **Rich Visualizations**: Interactive plots using plotly with drill-down capabilities
- **Preset Configurations**: Quick-start templates for small, medium, and large studies
- **Export Functionality**: Download results as CSV for further analysis
- **Comprehensive Documentation**: Built-in help and methodology explanations

## Files

- `bayesian_designer_app.R` - Main Shiny application
- `bayesian_functions.R` - Core Bayesian calculation functions
- `run_app.R` - Convenient script to launch the app
- `BayesianDesigner_2arm_continuous.qmd` - Original Quarto analysis document

## Quick Start

1. **Install Required Packages** (if not already installed):
   ```r
   install.packages(c("shiny", "shinydashboard", "DT", "ggplot2", 
                      "plotly", "data.table", "shinyWidgets", 
                      "shinycssloaders", "scales"))
   ```

2. **Run the App**:
   ```r
   source("run_app.R")
   ```
   
   Or directly:
   ```r
   shiny::runApp("bayesian_designer_app.R")
   ```

## Usage Guide

### Design Stage Workflow

1. **Set Study Parameters**:
   - Choose Bayesian model (Normal-Normal recommended)
   - Define success criteria (dTPP, direction, eta thresholds)
   - Set sample size search range
   - Configure simulation parameters

2. **Configure Data Assumptions**:
   - Specify true treatment effects for power calculations
   - Set prior distributions for Bayesian analysis
   - Define assurance priors for robust design

3. **Run Analysis**:
   - Click "Run Sample Size Analysis"
   - Monitor progress (may take several minutes)
   - Review results in interactive plots and tables

4. **Interpret Results**:
   - **PoS**: Probability of Success under assumed true effect
   - **Type1Error**: False positive rate under null hypothesis
   - **Assurance**: Average PoS over design prior uncertainty
   - **ATIE**: Average Type I Error under H0 uncertainty

### Interim Analysis Workflow

1. **Enter Current Data**:
   - Input observed sample sizes, means, and SDs
   - Specify planned final sample sizes

2. **Set Analysis Parameters**:
   - Configure the same priors used in design stage
   - Set success criteria (dTPP, eta)
   - Choose CPoS assumption for future effects

3. **Run Interim Analysis**:
   - Calculate both CPoS and PPoS
   - Review decision guidance
   - Examine predictive distributions

4. **Make Decision**:
   - **PPoS < 20%**: Consider futility stop
   - **CPoS > 85%**: Consider efficacy stop  
   - **Otherwise**: Continue as planned

## Model Specifications

### Normal-Normal Model
For continuous endpoints with independent normal priors on treatment group means:

- **Data**: $X_c \sim N(\mu_c, \sigma_c^2)$, $X_t \sim N(\mu_t, \sigma_t^2)$
- **Priors**: $\mu_c \sim N(\mu_{0c}, \sigma_{0c}^2)$, $\mu_t \sim N(\mu_{0t}, \sigma_{0t}^2)$
- **Success**: $P(\Delta < \text{dTPP} \mid \text{Data}) > \eta$ where $\Delta = \mu_t - \mu_c$

### Key Concepts

- **CPoS (Conditional PoS)**: Assumes future treatment effect equals current posterior mean
- **PPoS (Predictive PoS)**: Integrates uncertainty in treatment effect parameter
- **Assurance**: Probability of success averaged over design prior uncertainty
- **ATIE**: Average Type I Error when null effect varies slightly

## Advanced Features

### Multiple Success Criteria
The app supports multiple simultaneous success criteria (e.g., primary + secondary endpoints). All criteria must be met for overall success.

### Design Prior vs Analysis Prior
- **Analysis Prior**: Used for Bayesian updating (typically non-informative)
- **Design Prior**: Used for assurance calculations (incorporates external evidence)

### Preset Configurations
- **Small Study**: N=10-30, 2K simulations (quick testing)
- **Medium Study**: N=25-75, 5K simulations (typical use)
- **Large Study**: N=50-150, 10K simulations (comprehensive analysis)

## Performance Notes

- Simulation time scales with:
  - Sample size range (n.max - n.min) / n.step
  - Number of simulations (n.sim)  
  - Number of eta scenarios
- Recommended: Use smaller n.sim for exploratory analysis, larger for final decisions
- Progress indicators show current status during long calculations

## Troubleshooting

**Common Issues:**
- **"Maximum N must be greater than minimum N"**: Check sample size inputs
- **"Invalid eta values"**: Ensure etas are comma-separated numbers between 0 and 1
- **Long calculation times**: Reduce n.sim or sample size range for faster results
- **Memory issues**: Consider reducing n.sim for very large studies

**Performance Tips:**
- Start with preset configurations
- Use n.sim = 2,000-5,000 for exploration
- Use n.sim = 10,000+ for final analyses
- Close other R sessions to free memory

## References

- Original methodology: `BayesianDesigner_2arm_continuous.qmd`
- Bayesian clinical trial design: Berry et al. (2010)
- Adaptive trial methods: Chow & Chang (2011)

## Contact

For questions about the methodology or app functionality, please refer to the original Quarto document or consult with the study statistician.
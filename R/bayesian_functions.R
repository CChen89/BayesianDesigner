# ==============================================================================
# Bayesian Functions - Core Calculations
# Extracted and adapted from BayesianDesigner_2arm_continuous.qmd
# ==============================================================================

library(data.table)
library(ggplot2)
library(ggiraph)
library(scales)
library(dplyr)

# ==============================================================================
# CORE BAYESIAN CALCULATION FUNCTIONS
# ==============================================================================

#' Calculate Posterior Probabilities for Success Criteria
#' 
#' @param mean_diff_vec Vector of observed mean differences
#' @param n_t Treatment group sample size
#' @param n_c Control group sample size
#' @param sigma Vector of standard deviations [treatment, control]
#' @param prior_mean_diff Prior mean for treatment difference
#' @param prior_var_diff Prior variance for treatment difference
#' @param criteria_list List of success criteria
#' @param var_assumption "known" or "unknown" variance assumption
#' 
#' @return List of posterior probabilities for each criterion
calc_posterior_probs <- function(mean_diff_vec, 
                                 n_t, 
                                 n_c, 
                                 sigma = c(1, 1),
                                 prior_mean_diff,
                                 prior_var_diff, 
                                 criteria_list, 
                                 var_assumption) 
{
  
  n.sim <- length(mean_diff_vec)
  
  sigma_t <- sigma[1]
  sigma_c <- sigma[2]
  
  # 1. Variance Logic
  if (var_assumption == "unknown") {
    # Simulate estimated variances (Chi-Square) to mimic t-test
    df_t <- n_t - 1
    df_c <- n_c - 1
    s2_t <- (sigma_t^2 * rchisq(n.sim, df_t)) / df_t
    s2_c <- (sigma_c^2 * rchisq(n.sim, df_c)) / df_c
    
    var_data <- (s2_t / n_t) + (s2_c / n_c)
    
    # Satterthwaite Degrees of Freedom
    v_t <- s2_t / n_t
    v_c <- s2_c / n_c
    df_analysis <- (v_t + v_c)^2 / ( (v_t^2/df_t) + (v_c^2/df_c) )
    
  } else {
    # Known Variance (Normal Distribution)
    var_data <- rep((sigma_t^2 / n_t) + (sigma_c^2 / n_c), n.sim)
    df_analysis <- Inf 
  }
  
  # 2. Bayesian Update
  w_data   <- 1 / var_data
  w_post   <- 1/prior_var_diff + w_data
  mu_post  <- (1/prior_var_diff * prior_mean_diff + w_data * mean_diff_vec) / w_post
  sd_post  <- sqrt(1 / w_post)
  
  # 3. Check Criteria
  results <- list()
  for(crit in criteria_list) {
    score <- (crit$dTPP - mu_post) / sd_post
    if (crit$direction == "lower") {
      prob_vec <- pt(score, df = df_analysis)
    } else {
      prob_vec <- 1 - pt(score, df = df_analysis)
    }
    results[[crit$name]] <- prob_vec
  }
  
  return(results)
}

#' Run Simulation or Analytic Calculation for Joint Success
#' 
#' @param n_t Treatment sample size
#' @param n_c Control sample size  
#' @param truth_mean Mean of the true effect distribution
#' @param truth_sd SD of the true effect distribution (0 for Power/T1E, >0 for Assurance/ATIE)
#' @param etas_vec Vector of eta thresholds corresponding to criteria_list
#' @param nsim Number of integration points (simulations of variance)
#' @param sigma Vector of TRUE standard deviations [treatment, control]
#' @param KnownVar Logical. TRUE = Analytic Normal. FALSE = Numeric Integration over t-dist.
#' @param prior_mean_diff Prior mean difference (Analysis Prior)
#' @param prior_var_diff Prior variance difference (Analysis Prior)
#' @param criteria_list List of success criteria
#' 
#' @return Probability of joint success
run_sim_and_check <- function(n_t, 
                              n_c, 
                              truth_mean, 
                              truth_sd, 
                              etas_vec,
                              nsim, 
                              sigma, 
                              KnownVar, 
                              prior_mean_diff, 
                              prior_var_diff, 
                              criteria_list) 
{
  # 1. Setup True Parameters
  sigma_t_true <- sigma[1]
  sigma_c_true <- sigma[2]
  
  # The true sampling variability of the mean difference (SE^2)
  # This is the variance of the observed data around the specific true delta
  var_data_true <- (sigma_t_true^2 / n_t) + (sigma_c_true^2 / n_c)
  
  # Total Variance for the Marginal Distribution (Data + Truth Uncertainty)
  # If truth_sd > 0 (Assurance), this widens the distribution.
  # If truth_sd == 0 (Power), this stays as sampling variance.
  total_marginal_sd <- sqrt(var_data_true + truth_sd^2)
  
  # ============================================================================
  # PATH A: ANALYTIC (Known Variance)
  # Exact solution using Normal-Normal Conjugate math
  # ============================================================================
  if (KnownVar) {
    
    # Analysis Weights (Fixed)
    w_data  <- 1 / var_data_true
    w_prior <- 1 / prior_var_diff
    w_post  <- w_prior + w_data
    sigma_post <- sqrt(1 / w_post) 
    
    # Determine the "Binding" Critical Value (C_final) for Observed Mean
    C_vec <- numeric(length(criteria_list))
    
    for (k in seq_along(criteria_list)) {
      crit <- criteria_list[[k]]
      eta  <- etas_vec[k]
      z_eta <- qnorm(eta)
      
      # Boundary Condition:
      # If lower is better: (dTPP - mu_post)/sigma_post > z_eta
      # If higher is better: (dTPP - mu_post)/sigma_post < -z_eta
      
      # Solve for mu_post
      if (crit$direction == "lower") {
        mu_limit <- crit$dTPP - z_eta * sigma_post
        # Convert to Observed Mean Limit:
        # mu_post = (w_prior*prior + w_data*Obs) / w_post
        # Obs < (mu_limit * w_post - w_prior*prior) / w_data
        C_vec[k] <- (mu_limit * w_post - w_prior * prior_mean_diff) / w_data
      } else {
        mu_limit <- crit$dTPP + z_eta * sigma_post
        # Obs > (mu_limit * w_post - w_prior*prior) / w_data
        # Note: If direction is higher, we need to handle the min/max logic differently below.
        # Ideally, standardization to "lower is better" simplifies things.
        # For now, assuming "lower is better" logic for C_vec min().
        C_vec[k] <- (mu_limit * w_post - w_prior * prior_mean_diff) / w_data
      }
    }
    
    # Binding constraint (Assuming "Lower is Better" for all criteria)
    # The observed mean must be less than the smallest critical value.
    C_final <- min(C_vec)
    
    # ANALYTIC ASSURANCE / ATIE / POWER FORMULA
    # Probability that Observed Mean < C_final
    # Marginal Distribution of Observed Mean ~ N(truth_mean, total_marginal_sd)
    prob <- pnorm(C_final, mean = truth_mean, sd = total_marginal_sd)
    
    return(prob)
  }
  
  # ============================================================================
  # PATH B: NUMERICAL INTEGRATION (Unknown Variance)
  # Integrate over the distribution of s^2
  # ============================================================================
  
  # 1. Simulate distribution of Sample Variances (s^2)
  df_t <- n_t - 1; df_c <- n_c - 1
  if(df_t < 1) df_t <- 1; if(df_c < 1) df_c <- 1
  
  s2_t_vec <- (sigma_t_true^2 * rchisq(nsim, df_t)) / df_t
  s2_c_vec <- (sigma_c_true^2 * rchisq(nsim, df_c)) / df_c
  
  # 2. Calculate Analysis Parameters per simulation
  var_data_vec <- (s2_t_vec / n_t) + (s2_c_vec / n_c)
  w_data_vec   <- 1 / var_data_vec
  w_prior      <- 1 / prior_var_diff
  w_post_vec   <- w_prior + w_data_vec
  sd_post_vec  <- sqrt(1 / w_post_vec)
  
  # Satterthwaite DF
  num <- (s2_t_vec/n_t + s2_c_vec/n_c)^2
  den <- ( (s2_t_vec/n_t)^2 / df_t ) + ( (s2_c_vec/n_c)^2 / df_c )
  df_vec <- num / den
  
  # 3. Calculate Critical Value C_i for EACH simulation
  C_matrix <- matrix(NA, nrow = nsim, ncol = length(criteria_list))
  
  for (k in seq_along(criteria_list)) {
    crit <- criteria_list[[k]]
    eta  <- etas_vec[k]
    
    # T-critical value (depends on df_vec)
    t_crit_vec <- qt(eta, df = df_vec)
    
    # Solve for Observed Mean Critical Value
    # Using "Lower is Better" Logic
    mu_limit_vec <- crit$dTPP - t_crit_vec * sd_post_vec
    C_matrix[, k] <- (mu_limit_vec * w_post_vec - w_prior * prior_mean_diff) / w_data_vec
  }
  
  # 4. Binding Constraint
  C_final_vec <- apply(C_matrix, 1, min)
  
  # 5. INTEGRATE
  # Calculate P(Obs < C | Truth) for each realization of s^2
  # This uses the same marginal SD derived above
  probs <- pnorm(C_final_vec, mean = truth_mean, sd = total_marginal_sd)
  
  return(mean(probs))
}

#' Visualize Operating Characteristics with Interactive Math Labels
#' 
#' @param data A data.table containing operating characteristics
#' @param target_power Target power level
#' @param target_alpha Target alpha level
#' @param title_text Plot title
#' @param max_scenarios Maximum number of scenarios to display (for pagination)
#' @param scenario_page Which page of scenarios to display (1-based)
#' 
#' @return ggplot object with ggiraph interactive elements
viz_operating_characteristics <- function(data, 
                                          target_power = 0.80, 
                                          target_alpha = 0.05, 
                                          title_text = "Operating Characteristics",
                                          max_scenarios = 16,
                                          scenario_page = 1) {
  
  # 1. Create a copy to avoid modifying original
  dt_plot <- copy(data)
  
  # 1.1. Validate and clean data
  if (nrow(dt_plot) == 0) {
    warning("Empty data provided to visualization function")
    return(ggplot() + 
           annotate("text", x = 0.5, y = 0.5, label = "No data available", size = 6) +
           theme_void() + xlim(0, 1) + ylim(0, 1))
  }
  
  # 2. Rename 'Power' to 'PoS' if it exists
  if ("Power" %in% names(dt_plot)) {
    setnames(dt_plot, "Power", "PoS")
  }
  
  # 3. Dynamically identify Eta columns
  eta_cols <- grep("^Eta_", names(dt_plot), value = TRUE)
  n_eta_cols <- length(eta_cols)
  
  # 4. Create facet labels and handle pagination
  if (n_eta_cols > 0) {
    # Sort by eta values for consistent ordering
    setorderv(dt_plot, eta_cols)
    
    # Create a unique identifier for each eta combination
    dt_plot[, eta_combo_id := .GRP, by = eta_cols]
    
    # Create facet labels
    dt_plot[, facet_label := {
      parts <- character()
      for (col in eta_cols) {
        idx <- gsub("Eta_", "", col)
        val <- .SD[[col]][1]  # All rows in group have same value
        if (!is.na(val)) {
          parts <- c(parts, paste0("η", idx, "=", format(val, nsmall = 2)))
        }
      }
      paste(parts, collapse = ", ")
    }, by = eta_combo_id]
    
    # Handle pagination if too many scenarios
    unique_scenarios <- unique(dt_plot$eta_combo_id)
    n_scenarios <- length(unique_scenarios)
    
    if (n_scenarios > max_scenarios) {
      # Calculate pagination
      n_pages <- ceiling(n_scenarios / max_scenarios)
      if (scenario_page > n_pages) scenario_page <- n_pages
      if (scenario_page < 1) scenario_page <- 1
      
      # Select scenarios for this page
      start_idx <- (scenario_page - 1) * max_scenarios + 1
      end_idx <- min(scenario_page * max_scenarios, n_scenarios)
      selected_scenarios <- unique_scenarios[start_idx:end_idx]
      
      # Filter data
      dt_plot <- dt_plot[eta_combo_id %in% selected_scenarios]
      
      # Add pagination info to title
      title_text <- paste0(title_text, " (Page ", scenario_page, " of ", n_pages, ")")
    }
    
    # For custom facet labels, create ordered factor
    dt_plot[, facet_label := factor(facet_label, levels = unique(facet_label))]
  }
  
  # 5. Reshape to Long Format
  measure_vars <- intersect(c("PoS", "Type1Error", "Assurance", "ATIE"), names(dt_plot))
  
  # Preserve all relevant columns including Eta columns
  id_vars <- c("Total_N", "n_c", "n_t", "Scenario_ID", eta_cols)
  if (n_eta_cols > 0) {
    id_vars <- c(id_vars, "eta_combo_id", "facet_label") 
  }
  id_vars <- intersect(id_vars, names(dt_plot))
  
  long_dt <- melt(dt_plot, 
                  id.vars = id_vars,
                  measure.vars = measure_vars,
                  variable.name = "Metric", 
                  value.name = "Probability")
  
  # 5.1. Add interactive elements - simplified tooltips (no eta info since it's in facets)
  long_dt$tooltip <- paste0(
    "<b>", long_dt$Metric, "</b><br/>",
    "Total N: ", long_dt$Total_N, " (", long_dt$n_c, "+", long_dt$n_t, ")<br/>", 
    "Value: ", scales::percent(long_dt$Probability, accuracy = 0.01)
  )
  
  # Create unique data_id for each point
  if (n_eta_cols > 0) {
    long_dt$data_id <- paste(long_dt$Total_N, long_dt$Metric, long_dt$eta_combo_id, sep = "_")
  } else {
    long_dt$data_id <- paste(long_dt$Total_N, long_dt$Metric, sep = "_")
  }
  
  # 6. Define Styling
  custom_colors <- c("PoS" = "#377eb8",       # Blue
                     "Assurance" = "#4daf4a", # Green
                     "Type1Error" = "#e41a1c",# Red
                     "ATIE" = "#ff7f00")      # Orange
  
  # 7. Generate Interactive Plot with ggiraph
  p <- ggplot(long_dt, aes(x = Total_N, y = Probability)) +
    
    # Interactive Lines
    ggiraph::geom_line_interactive(
      aes(color = Metric, group = Metric,
          tooltip = tooltip, data_id = data_id), 
      linewidth = 1.2, 
      alpha = 0.8
    ) +
    
    # Interactive Points 
    ggiraph::geom_point_interactive(
      aes(color = Metric,
          tooltip = tooltip, data_id = data_id), 
      size = 3, 
      alpha = 0.9
    ) +
    
    # Interactive Threshold Lines
    ggiraph::geom_hline_interactive(
      yintercept = target_alpha, 
      linetype = "dashed", 
      color = "gray50", 
      alpha = 0.8,
      tooltip = paste0("<b>Target Alpha</b>: ", scales::percent(target_alpha)),
      data_id = "target_alpha_line"
    ) +
    ggiraph::geom_hline_interactive(
      yintercept = target_power, 
      linetype = "dashed", 
      color = "gray50", 
      alpha = 0.8,
      tooltip = paste0("<b>Target Power</b>: ", scales::percent(target_power)),
      data_id = "target_power_line"
    ) +
    
    # Scales
    scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
    scale_x_continuous(breaks = function(x) pretty(x)) +
    scale_color_manual(values = custom_colors, name = "Metric") +
    
    # Theme
    theme_bw(base_size = 12) +
    theme(
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "#e8f4ff", color = "#0066cc"),
      strip.text = element_text(face = "bold", size = 11),
      panel.grid.minor = element_blank(),
      panel.spacing = unit(0.5, "lines")
    ) +
    
    labs(
      title = title_text,
      x = "Total Sample Size",
      y = "Probability"
    )
  
  # 8. Add faceting based on number of eta columns
  if (n_eta_cols > 0) {
    if (n_eta_cols == 1) {
      # Single criterion - use facet_wrap
      p <- p + facet_wrap(~ facet_label, 
                         ncol = ceiling(sqrt(length(unique(long_dt$facet_label)))),
                         scales = "fixed",
                         labeller = label_value)
    } else if (n_eta_cols == 2) {
      # Two criteria - use facet_grid if reasonable number of levels
      # Extract individual eta columns for grid
      eta1_col <- eta_cols[1]
      eta2_col <- eta_cols[2]
      
      # Create individual facet variables
      long_dt[, c("facet_var1", "facet_var2") := {
        idx1 <- gsub("Eta_", "", eta1_col)
        idx2 <- gsub("Eta_", "", eta2_col)
        list(
          paste0("η", idx1, "=", format(get(eta1_col), nsmall = 2)),
          paste0("η", idx2, "=", format(get(eta2_col), nsmall = 2))
        )
      }]
      
      # Update the plot data
      p$data <- long_dt
      
      # Check if grid is reasonable size
      n_levels1 <- length(unique(long_dt$facet_var1))
      n_levels2 <- length(unique(long_dt$facet_var2))
      
      if (n_levels1 * n_levels2 <= 16) {
        p <- p + facet_grid(facet_var2 ~ facet_var1,
                           scales = "fixed",
                           labeller = label_value)
      } else {
        # Too many for grid, use wrap
        p <- p + facet_wrap(~ facet_label, 
                           ncol = 4,
                           scales = "fixed",
                           labeller = label_value)
      }
    } else {
      # More than 2 criteria - use facet_wrap
      p <- p + facet_wrap(~ facet_label, 
                         ncol = min(4, ceiling(sqrt(length(unique(long_dt$facet_label))))),
                         scales = "fixed",
                         labeller = label_value)
    }
  }
  
  return(p)
}

# ==============================================================================
# INTERIM ANALYSIS FUNCTIONS
# ==============================================================================

#' Calculate Probability of Success for Interim Analysis
#' 
#' @param n.plb.S1 Placebo sample size at interim
#' @param n.trt.S1 Treatment sample size at interim
#' @param plb.obs.mean Observed placebo mean
#' @param trt.obs.mean Observed treatment mean
#' @param plb.sd.S1 Placebo SD at interim
#' @param trt.sd.S1 Treatment SD at interim
#' @param n.plb.S2 Additional placebo sample size needed
#' @param n.trt.S2 Additional treatment sample size needed
#' @param plb.sd.S2 Future placebo SD (if NULL, uses S1 SD)
#' @param trt.sd.S2 Future treatment SD (if NULL, uses S1 SD)
#' @param prior.params List of prior parameters
#' @param dTPP Target product profile
#' @param eta Success threshold
#' @param method "PPoS" or "CPoS"
#' @param cpos.assumption Assumption for CPoS analysis
#' 
#' @return List with PoS results
PoS.NN <- function(
    # --- Current Data ---
    n.plb.S1, n.trt.S1,           
    plb.obs.mean, trt.obs.mean,   
    plb.sd.S1 = 1, trt.sd.S1 = 1, 
    
    # --- Future Design ---
    n.plb.S2, n.trt.S2,           
    plb.sd.S2 = NULL, trt.sd.S2 = NULL, 
    
    # --- Priors ---
    prior.params = list(plb.prior.mu = 0, 
                        trt.prior.mu = 0,
                        plb.prior.sd = 1000, 
                        trt.prior.sd = 1000), 
    # --- Success Criteria ---
    dTPP = 0,
    eta = 0.9,
    method = c("PPoS", "CPoS"),
    
    # --- CPoS Assumption ---
    cpos.assumption = "current") 
{
  method <- match.arg(method)
  
  if (n.plb.S1 <= 0 || n.trt.S1 <= 0 || n.plb.S2 <= 0 || n.trt.S2 <= 0) {
    stop("All n's must be positive.")
  }
  if (eta <= 0 || eta >= 1) {
    stop("Success threshold eta must be in (0,1).")
  }
  
  # 1. Handle Future SD Defaults
  if(is.null(plb.sd.S2)) plb.sd.S2 <- plb.sd.S1
  if(is.null(trt.sd.S2)) trt.sd.S2 <- trt.sd.S1
  
  # 2. Calculate Current & Future Variances
  V.S1 <- (plb.sd.S1^2 / n.plb.S1) + (trt.sd.S1^2 / n.trt.S1)
  V.S2 <- (plb.sd.S2^2 / n.plb.S2) + (trt.sd.S2^2 / n.trt.S2)
  
  # 3. Update Current Posterior
  prior.mu.diff <- prior.params$trt.prior.mu - prior.params$plb.prior.mu
  prior.tau2 <- prior.params$plb.prior.sd^2 + prior.params$trt.prior.sd^2
  
  obs.mean.diff <- trt.obs.mean - plb.obs.mean
  
  var.post.S1 <- 1 / (1/prior.tau2 + 1/V.S1)
  mean.post.S1 <- var.post.S1 * (prior.mu.diff/prior.tau2 + obs.mean.diff/V.S1)
  
  # 4. Determine Final Posterior Variance
  var.post.final <- 1 / (1/var.post.S1 + 1/V.S2)

  # 5. Calculate Influence Weights
  w <- (1/var.post.S1) / (1/var.post.final)
  
  # 6. Define Success Boundary
  limit.final.post.mean <- dTPP - qnorm(eta) * sqrt(var.post.final)
  required.S2.diff <- (limit.final.post.mean - w * mean.post.S1) / (1 - w)
  
  # 7. Setup Prediction Distribution
  if (method == "PPoS") {
    pred.mean <- mean.post.S1
    pred.var  <- var.post.S1 + V.S2
    
  } else {
    # CPoS
    if (is.numeric(cpos.assumption)) {
      pred.mean <- cpos.assumption
    } else if (cpos.assumption == "TPP") {
      pred.mean <- dTPP 
    } else {
      pred.mean <- mean.post.S1
    }
    
    pred.var <- V.S2
  }
  
  # 8. Calculate Probability
  prob <- pnorm(required.S2.diff, mean = pred.mean, sd = sqrt(pred.var))
  
  # 9. Return Results
  return(list(
    PoS = prob,                              
    required.future.diff = required.S2.diff, 
    current.post.mean = mean.post.S1,
    current.post.sd = sqrt(var.post.S1),
    pred.mean = pred.mean,
    pred.sd = sqrt(pred.var)
  ))
}

# ==============================================================================
# PATIENT-LEVEL DATA PROCESSING FUNCTIONS
# ==============================================================================

#' Load Patient-Level Data from File
#' 
#' @param file_path Path to the data file
#' @param file_format Format of the file (auto, csv, excel, txt, sas)
#' @param separator Field separator for delimited files
#' @param header_row Whether file has header row
#' 
#' @return data.frame with loaded data
load_patient_data <- function(file_path, file_format = "auto", separator = ",", header_row = TRUE) {
  
  if (!file.exists(file_path)) {
    stop("File does not exist: ", file_path)
  }
  
  # Auto-detect format if needed
  if (file_format == "auto") {
    ext <- tools::file_ext(tolower(file_path))
    file_format <- switch(ext,
      "csv" = "csv",
      "xlsx" = "excel", 
      "xls" = "excel",
      "txt" = "txt",
      "sas7bdat" = "sas",
      "csv"  # default fallback
    )
  }
  
  # Load data based on format
  data <- switch(file_format,
    "csv" = readr::read_csv(file_path, col_types = readr::cols(.default = "c")),
    "txt" = readr::read_delim(file_path, delim = separator, col_types = readr::cols(.default = "c")),
    "excel" = {
      # Try to read Excel file
      tryCatch({
        readxl::read_excel(file_path)
      }, error = function(e) {
        stop("Error reading Excel file: ", e$message)
      })
    },
    "sas" = {
      # Try to read SAS file
      tryCatch({
        haven::read_sas(file_path)
      }, error = function(e) {
        stop("Error reading SAS file: ", e$message, 
             "\nNote: SAS files require the haven package and may need additional system libraries.")
      })
    },
    stop("Unsupported file format: ", file_format)
  )
  
  # Convert to data.frame and return
  as.data.frame(data)
}

#' Calculate Summary Statistics from Patient-Level Data
#' 
#' @param data data.frame with patient-level data
#' @param treatment_var Name of treatment assignment variable
#' @param outcome_var Name of primary outcome variable
#' @param treatment_active_value Value indicating active treatment
#' @param treatment_control_value Value indicating control/placebo
#' 
#' @return List with summary statistics for both arms
calculate_patient_summaries <- function(data, treatment_var, outcome_var, 
                                      treatment_active_value, treatment_control_value) {
  
  # Validate inputs
  if (!treatment_var %in% names(data)) {
    stop("Treatment variable '", treatment_var, "' not found in data")
  }
  if (!outcome_var %in% names(data)) {
    stop("Outcome variable '", outcome_var, "' not found in data")
  }
  
  # Convert outcome to numeric
  data[[outcome_var]] <- as.numeric(as.character(data[[outcome_var]]))
  
  # Check for missing outcome values
  missing_outcome <- sum(is.na(data[[outcome_var]]))
  if (missing_outcome > 0) {
    warning("Found ", missing_outcome, " missing outcome values - these will be excluded")
    data <- data[!is.na(data[[outcome_var]]), ]
  }
  
  # Create treatment groups
  data$treatment_group <- ifelse(
    data[[treatment_var]] == treatment_active_value, "active",
    ifelse(data[[treatment_var]] == treatment_control_value, "control", NA)
  )
  
  # Check for unrecognized treatment values
  unrecognized <- sum(is.na(data$treatment_group))
  if (unrecognized > 0) {
    warning("Found ", unrecognized, " unrecognized treatment values - these will be excluded")
    data <- data[!is.na(data$treatment_group), ]
  }
  
  # Calculate summaries by group
  summaries <- data %>%
    dplyr::group_by(treatment_group) %>%
    dplyr::summarise(
      n = dplyr::n(),
      mean = mean(.data[[outcome_var]], na.rm = TRUE),
      sd = sd(.data[[outcome_var]], na.rm = TRUE),
      min = min(.data[[outcome_var]], na.rm = TRUE),
      max = max(.data[[outcome_var]], na.rm = TRUE),
      .groups = "drop"
    )
  
  # Check if both groups exist
  if (!"active" %in% summaries$treatment_group) {
    stop("No active treatment group found with value: ", treatment_active_value)
  }
  if (!"control" %in% summaries$treatment_group) {
    stop("No control group found with value: ", treatment_control_value)
  }
  
  # Extract summaries
  active_summary <- summaries[summaries$treatment_group == "active", ]
  control_summary <- summaries[summaries$treatment_group == "control", ]
  
  # Return formatted results
  list(
    active_n = active_summary$n,
    active_mean = active_summary$mean,
    active_sd = active_summary$sd,
    active_range = c(active_summary$min, active_summary$max),
    
    placebo_n = control_summary$n,
    placebo_mean = control_summary$mean,
    placebo_sd = control_summary$sd,
    placebo_range = c(control_summary$min, control_summary$max),
    
    total_n = nrow(data),
    excluded_records = missing_outcome + unrecognized,
    
    # Raw data for additional validation
    raw_data = data
  )
}

#' Validate Patient-Level Data
#' 
#' @param data data.frame with patient-level data
#' @param treatment_var Name of treatment assignment variable
#' @param outcome_var Name of primary outcome variable
#' 
#' @return List with validation results and warnings
validate_patient_data <- function(data, treatment_var, outcome_var) {
  
  validation <- list()
  warnings <- c()
  
  # Basic data checks
  validation$n_rows <- nrow(data)
  validation$n_cols <- ncol(data)
  
  if (validation$n_rows == 0) {
    warnings <- c(warnings, "❌ CRITICAL: Dataset is empty")
    return(list(validation = validation, warnings = warnings))
  }
  
  # Variable existence
  validation$treatment_var_exists <- treatment_var %in% names(data)
  validation$outcome_var_exists <- outcome_var %in% names(data)
  
  if (!validation$treatment_var_exists) {
    warnings <- c(warnings, paste("❌ CRITICAL: Treatment variable", treatment_var, "not found"))
  }
  if (!validation$outcome_var_exists) {
    warnings <- c(warnings, paste("❌ CRITICAL: Outcome variable", outcome_var, "not found"))
  }
  
  if (!validation$treatment_var_exists || !validation$outcome_var_exists) {
    return(list(validation = validation, warnings = warnings))
  }
  
  # Treatment variable analysis
  treatment_values <- table(data[[treatment_var]], useNA = "ifany")
  validation$treatment_levels <- names(treatment_values)
  validation$treatment_counts <- as.numeric(treatment_values)
  validation$treatment_missing <- sum(is.na(data[[treatment_var]]))
  
  if (length(validation$treatment_levels) < 2) {
    warnings <- c(warnings, "⚠️ WARNING: Treatment variable has fewer than 2 levels")
  }
  if (validation$treatment_missing > 0) {
    warnings <- c(warnings, paste("⚠️ WARNING:", validation$treatment_missing, "missing treatment values"))
  }
  
  # Outcome variable analysis
  outcome_numeric <- suppressWarnings(as.numeric(as.character(data[[outcome_var]])))
  validation$outcome_missing <- sum(is.na(outcome_numeric))
  validation$outcome_non_numeric <- sum(is.na(outcome_numeric) & !is.na(data[[outcome_var]]))
  
  if (validation$outcome_missing > 0) {
    warnings <- c(warnings, paste("⚠️ WARNING:", validation$outcome_missing, "missing outcome values"))
  }
  if (validation$outcome_non_numeric > 0) {
    warnings <- c(warnings, paste("⚠️ WARNING:", validation$outcome_non_numeric, "non-numeric outcome values"))
  }
  
  # Outcome distribution
  if (validation$outcome_missing < nrow(data)) {
    valid_outcomes <- outcome_numeric[!is.na(outcome_numeric)]
    validation$outcome_mean <- mean(valid_outcomes)
    validation$outcome_sd <- sd(valid_outcomes)
    validation$outcome_range <- range(valid_outcomes)
    
    # Check for outliers (simple rule: > 3 SDs from mean)
    outliers <- abs(valid_outcomes - validation$outcome_mean) > 3 * validation$outcome_sd
    validation$n_outliers <- sum(outliers)
    
    if (validation$n_outliers > 0) {
      warnings <- c(warnings, paste("⚠️ INFO:", validation$n_outliers, "potential outliers detected"))
    }
  }
  
  # Data balance
  if (length(validation$treatment_counts) >= 2) {
    balance_ratio <- max(validation$treatment_counts) / min(validation$treatment_counts)
    validation$balance_ratio <- balance_ratio
    
    if (balance_ratio > 3) {
      warnings <- c(warnings, paste("⚠️ WARNING: Imbalanced groups (ratio:", round(balance_ratio, 1), ")"))
    }
  }
  
  # Overall assessment
  critical_issues <- sum(grepl("❌ CRITICAL", warnings))
  validation$overall_status <- if (critical_issues > 0) "CRITICAL ISSUES" else
                              if (length(warnings) > 0) "WARNINGS" else "PASSED"
  
  if (length(warnings) == 0) {
    warnings <- "✅ All validation checks passed"
  }
  
  return(list(validation = validation, warnings = warnings))
}

# ==============================================================================
# PHASE 2 DATA INTEGRATION FUNCTIONS
# ==============================================================================

#' Update Normal Prior with Normal Data (Bayesian Conjugate Update)
#' 
#' @param prior_mean Prior mean
#' @param prior_sd Prior standard deviation
#' @param data_mean Observed data mean
#' @param data_sd Observed data standard deviation
#' @param data_n Observed data sample size
#' 
#' @return List with updated posterior mean, variance, and SD
update_normal_prior <- function(prior_mean, prior_sd, data_mean, data_sd, data_n) {
  prior_prec <- 1 / prior_sd^2
  data_var   <- data_sd^2 / data_n
  data_prec  <- 1 / data_var
  
  post_prec <- prior_prec + data_prec
  post_var  <- 1 / post_prec
  post_mean <- (prior_prec * prior_mean + data_prec * data_mean) / post_prec
  
  list(mean = post_mean, var = post_var, sd = sqrt(post_var))
}

#' Apply Phase 2 Data Integration to Parameters
#' 
#' @param params List of analysis parameters
#' @param ph2_data List containing Phase 2 data (means, sds, sample sizes)
#' @param ph2_role How to use Phase 2 data ("analysis", "assurance", or "both")
#' 
#' @return Updated parameters list with Phase 2 integration applied
apply_phase2_integration <- function(params, ph2_data, ph2_role = "both") {
  
  if (!ph2_data$use_phase2) {
    return(list(params = params, info = "Phase 2 data not used"))
  }
  
  # Calculate Phase 2 posteriors
  post_ph2_t <- update_normal_prior(
    params$nn$mu0[1], params$nn$sd0[1], 
    ph2_data$active_mean, ph2_data$active_sd, ph2_data$active_n
  )
  
  post_ph2_c <- update_normal_prior(
    params$nn$mu0[2], params$nn$sd0[2], 
    ph2_data$placebo_mean, ph2_data$placebo_sd, ph2_data$placebo_n
  )
  
  info_text <- "Phase 2 Data Integrated"
  
  # Update Analysis Priors?
  if (ph2_role %in% c("analysis", "both")) {
    params$nn$mu0[1] <- post_ph2_t$mean   # Active arm prior mean
    params$nn$sd0[1] <- post_ph2_t$sd     # Active arm prior SD
    params$nn$mu0[2] <- post_ph2_c$mean   # Placebo arm prior mean  
    params$nn$sd0[2] <- post_ph2_c$sd     # Placebo arm prior SD
    info_text <- paste0(info_text, " | Analysis Prior Updated")
  }
  
  # Update Assurance Parameters?
  if (ph2_role %in% c("assurance", "both")) {
    params$assurance.mu[1] <- post_ph2_t$mean  # Active arm assurance mean
    params$assurance.sd[1] <- post_ph2_t$sd    # Active arm assurance SD
    params$assurance.mu[2] <- post_ph2_c$mean  # Placebo arm assurance mean
    params$assurance.sd[2] <- post_ph2_c$sd    # Placebo arm assurance SD
    info_text <- paste0(info_text, " | Assurance Updated")
  }
  
  # Calculate Phase 2 effect estimate
  ph2_diff_mean <- post_ph2_t$mean - post_ph2_c$mean
  ph2_diff_sd <- sqrt(post_ph2_t$var + post_ph2_c$var)
  info_text <- paste0(info_text, " | Ph2 Effect: ", round(ph2_diff_mean, 3), 
                     " (SD: ", round(ph2_diff_sd, 3), ")")
  
  return(list(
    params = params,
    info = info_text,
    ph2_posteriors = list(
      active = post_ph2_t,
      placebo = post_ph2_c,
      difference_mean = ph2_diff_mean,
      difference_sd = ph2_diff_sd
    )
  ))
}

# ==============================================================================
# MAIN WRAPPER FUNCTIONS
# ==============================================================================

#' Run Complete Design Stage Analysis
#' 
#' @param params List of analysis parameters
#' @param ph2_data Optional list with Phase 2 data for integration
#' @param ph2_role How to use Phase 2 data ("analysis", "assurance", or "both")
#' 
#' @return List with data.table of operating characteristics and integration info
run_design_analysis <- function(params, ph2_data = NULL, ph2_role = "both") {
  
  # Apply Phase 2 integration if provided
  if (!is.null(ph2_data) && ph2_data$use_phase2) {
    ph2_result <- apply_phase2_integration(params, ph2_data, ph2_role)
    params <- ph2_result$params
    ph2_info <- ph2_result$info
  } else {
    ph2_info <- "No Phase 2 data used"
  }
  
  # 1. Define the Search Grid
  n_c_vec <- seq(params$n.min, params$n.max, by = params$n.step)
  if (!params$n.max %in% n_c_vec) {
    n_c_vec <- c(n_c_vec, params$n.max)
  }
  
  # 2. Derive Combined Priors
  prior_mean_diff <- params$nn$mu0[1] - params$nn$mu0[2]
  prior_var_diff  <- params$nn$sd0[1]^2 + params$nn$sd0[2]^2
  
  # Assurance and ATIE priors
  assure_mean_diff <- params$assurance.mu[1] - params$assurance.mu[2]
  assure_var_diff  <- params$assurance.sd[1]^2 + params$assurance.sd[2]^2
  assure_sd_diff   <- sqrt(assure_var_diff)
  
  atie_mean_diff <- params$ATIE.mu[1] - params$ATIE.mu[2]
  atie_var_diff  <- params$ATIE.sd[1]^2 + params$ATIE.sd[2]^2
  atie_sd_diff   <- sqrt(atie_var_diff)
  
  # 3. Extract Etas
  eta_list <- list()
  for (i in seq_along(params$criteria)) {
    crit <- params$criteria[[i]]
    val  <- if(!is.null(crit$etas)) crit$etas else c(0.975)
    eta_list[[paste0("Eta_", i)]] <- val
  }
  
  # Use expand.grid to handle different length eta vectors properly
  eta_grid_df <- expand.grid(eta_list, stringsAsFactors = FALSE)
  eta_grid_dt <- as.data.table(eta_grid_df)
  eta_grid_dt[, Scenario_ID := .I]
  
  # 4. Create Sample Size Grid
  n_dt <- data.table(n_c = n_c_vec)
  n_dt[, `:=`(
    n_t = ceiling(n_c * params$n.ratio),
    Total_N = n_c + ceiling(n_c * params$n.ratio)
  )]
  
  # 5. Cross Join
  PoSSce <- CJ(n_c = n_dt$n_c, Scenario_ID = eta_grid_dt$Scenario_ID)
  PoSSce <- merge(PoSSce, n_dt, by = "n_c")
  PoSSce <- merge(PoSSce, eta_grid_dt, by = "Scenario_ID")
  
  # 6. Execute Calculations
  eta_cols <- grep("Eta_", names(PoSSce), value = TRUE)
  
  results_dt <- PoSSce[, {
    
    current_etas <- unlist(.SD) 
    
    # Generate truth distributions
    assurance_deltas <- rnorm(params$n.sim, mean = assure_mean_diff, sd = assure_sd_diff)
    atie_deltas <- rnorm(params$n.sim, mean = atie_mean_diff, sd = atie_sd_diff)
    
     list(
       Type1Error = run_sim_and_check(n_t, 
                                      n_c, 
                                      truth_mean = 0,
                                      truth_sd = 0,   
                                      current_etas, 
                                      nsim = params$n.sim, 
                                      params$data.parms$sd, 
                                      params$data.parms$KnownVar, 
                                      prior_mean_diff, 
                                      prior_var_diff, 
                                      params$criteria),
       
       PoS        = run_sim_and_check(n_t, 
                                      n_c, 
                                      truth_mean = params$data.parms$mu[1] - params$data.parms$mu[2],
                                      truth_sd = 0,
                                      current_etas,
                                      nsim = params$n.sim, 
                                      params$data.parms$sd, 
                                      params$data.parms$KnownVar, 
                                      prior_mean_diff, 
                                      prior_var_diff, 
                                      params$criteria),
       
       Assurance  = run_sim_and_check(n_t, 
                                      n_c, 
                                      truth_mean = assure_mean_diff,
                                      truth_sd = assure_sd_diff,    
                                      current_etas,
                                      params$n.sim, 
                                      params$data.parms$sd, 
                                      params$data.parms$KnownVar,
                                      prior_mean_diff, 
                                      prior_var_diff, 
                                      params$criteria),
       
       ATIE       = run_sim_and_check(n_t, 
                                      n_c, 
                                      truth_mean = atie_mean_diff,
                                      truth_sd = atie_sd_diff,    
                                      current_etas,
                                      params$n.sim, 
                                      params$data.parms$sd, 
                                      params$data.parms$KnownVar,
                                      prior_mean_diff, 
                                      prior_var_diff, 
                                      params$criteria)
     )
    
  }, by = .I, .SDcols = patterns("Eta_")]
  
  # 7. Merge results
  final_design_dt <- cbind(PoSSce, results_dt[, .(Type1Error, PoS, Assurance, ATIE)])
  
  # Always return just the data.table for consistent Shiny integration
  # Phase 2 info can be communicated via notifications in the Shiny app
  return(final_design_dt)
}

#' Run Interim Analysis
#' 
#' @param current_data List with current data (mean, sd, n)
#' @param future_n List with future sample sizes
#' @param prior_params List with prior parameters
#' @param dTPP Target product profile
#' @param eta Success threshold
#' @param cpos_assumption CPoS assumption
#' 
#' @return List with CPoS and PPoS results
run_interim_analysis <- function(current_data, future_n, prior_params, dTPP, eta, cpos_assumption) {
  
  # Calculate CPoS
  cpos_result <- PoS.NN(
    n.plb.S1 = current_data$n[2],
    n.trt.S1 = current_data$n[1], 
    plb.obs.mean = current_data$mean[2],
    trt.obs.mean = current_data$mean[1],
    plb.sd.S1 = current_data$sd[2],
    trt.sd.S1 = current_data$sd[1],
    n.plb.S2 = future_n$placebo,
    n.trt.S2 = future_n$active,
    prior.params = prior_params,
    dTPP = dTPP,
    eta = eta,
    method = "CPoS",
    cpos.assumption = cpos_assumption
  )
  
  # Calculate PPoS
  ppos_result <- PoS.NN(
    n.plb.S1 = current_data$n[2],
    n.trt.S1 = current_data$n[1], 
    plb.obs.mean = current_data$mean[2],
    trt.obs.mean = current_data$mean[1],
    plb.sd.S1 = current_data$sd[2],
    trt.sd.S1 = current_data$sd[1],
    n.plb.S2 = future_n$placebo,
    n.trt.S2 = future_n$active,
    prior.params = prior_params,
    dTPP = dTPP,
    eta = eta,
    method = "PPoS"
  )
  
  return(list(
    cpos = cpos_result,
    ppos = ppos_result
  ))
}
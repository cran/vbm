#' Run Sensitivity Analysis for Unmeasured Confounding
#'
#' @description
#' Performs sensitivity analysis to assess the robustness of average treatment
#' effect estimates (ATT) to unmeasured confounding using various approaches
#' including Huang & Pimentel's variance-based sensitivity model (vbm),
#' variance-based sensitivity model using a relaxed correlation bound (vbm_w_cor)
#' and Zhao's marginal sensitivity model with bootstrap confidence interval (msm).
#' The function handles weighting, bootstrap confidence intervals, and optional
#' benchmarking against observed confounders.
#'
#' @details
#' The function implements three sensitivity analysis approaches:
#' \itemize{
#'   \item \strong{VBM (Huang & Pimentel's variance-based sensitivity model):}
#'         Uses the R2 parameter to quantify the proportion of residual variance
#'         in the outcome explained by unmeasured confounders.
#'   \item \strong{MSM (Zhao's marginal sensitivity model):}
#'         Uses the lambda parameter representing the ratio of largest possible
#'         error on individual weights that can arise from omitting a confounder.
#'   \item \strong{VBM with Correlation:}
#'         Extends VBM by incorporating correlation between the error terms of
#'         the treatment imbalance and outcome.
#' }
#' @param weightlist A WeightIt object from the \code{WeightIt} package or a glm call. The WeightIt object
#'                    should contain the estimated weights and the original call, while the glm call should 
#'                    contain formula and data argument.
#' @param weights A vector of weights fitted on data. Should have the same length as data. Confidence interval 
#'          and benchmarking will be automatically turned off. If neither of weightlist 
#'          or weights are provided, execution will halt and throw an error.
#' @param Y A character string specifying the name of the outcome variable in
#'          \code{data}.
#' @param treatment A character string specifying the name of the treatment
#'                  variable in \code{data}.
#' @param data A data frame containing the original data used to fit \code{weightlist}.
#'             Must include all variables used in the weighting formula plus
#'             the outcome variable.
#' @param approach A character string specifying the sensitivity analysis
#'                 approach. Must be one of: \code{"msm"} for Marginal
#'                 Sensitivity Model, \code{"vbm"} for Variance-Based Model,
#'                 or \code{"vbm_w_cor"} for Variance-Based Model with
#'                 user-specified correlation.
#' @param lambda_seq A numeric vector of lambda values for MSM approach.
#'                   Default is \code{seq(1, 8, by = 0.25)}. Lambda represents
#'                   the maximum odds ratio deviation from ignorability.
#' @param R2_seq A numeric vector of R-squared values for VBM approach.
#'               Default is \code{seq(0, 0.9, by = 0.01)}. R-squared represents
#'               the proportion of variance in weights explained by unobserved
#'               confounders.
#' @param cor_eps_seq A numeric vector of correlation values for
#'                    \code{"vbm_w_cor"} approach. Must be the same length as
#'                    \code{R2_seq}. If \code{NULL} and approach is
#'                    \code{"vbm_w_cor"}, the function will use worst-case
#'                    correlation bounds. Default is \code{NULL}.
#' @param alpha A numeric value specifying the significance level for confidence
#'              intervals. Default is \code{0.05} (95 percent confidence intervals).
#' @param benchmarking A logical value indicating whether to perform
#'                     benchmarking using leave-one-out covariate omission.
#'                     Default is \code{FALSE}.
#' @param n_bootstrap An integer specifying the number of bootstrap iterations
#'                    for confidence interval estimation. Default is \code{1000}.
#' @param n_cores An integer specifying the number of CPU cores to use for
#'                parallel bootstrap computation. Default is \code{4}.
#' @param seed An integer seed for random number generation to ensure
#'             reproducibility. Default is \code{123}.
#' @param verbose A boolean specifying whether give detailed massage at each stage.
#'                Default is \code{TRUE}.
#'
#' @return
#' A list object of class \code{sensitivity_analysis} containing:
#' \itemize{
#'   \item \code{difference_in_means}: Unadjusted difference-in-means estimate
#'   \item \code{ipw_estimate}: Inverse probability weighted treatment effect
#'         estimate
#'   \item \code{difference_in_means_se}: Standard error of unadjusted estimate
#'   \item \code{ipw_se}: Standard error of IPW estimate
#'   \item \code{approach}: Sensitivity analysis method used
#'   \item \code{point_bounds}: Data frame with parameter values and
#'         corresponding bounds for the point estimate of ATT
#'   \item \code{confidence_intervals}: Data frame with parameter values and
#'         confidence intervals
#'   \item \code{Rstar}: (if \code{approach = "vbm"} or
#'         \code{approach = "vbm_w_cor"}) Critical threshold value for R-squared
#'   \item \code{lambda_star}: (if \code{approach = "msm"}) Critical threshold
#'         value for lambda
#'   \item \code{benchmark_parameters}: (if \code{benchmarking = TRUE}) Benchmark
#'         values. For \code{approach = "msm"}: A data frame with variable names
#'         and benchmarked lambdas. For \code{approach = "vbm"} or
#'         \code{approach = "vbm_w_cor"}: A data frame with variable names,
#'         benchmarked R-squared values, correlations, and the maximum bias of
#'         point estimates
#'   \item \code{benchmark_point_bounds}: (if \code{benchmarking = TRUE}) Point
#'         bounds at benchmark values
#'   \item \code{benchmark_confidence_intervals}: (if \code{benchmarking = TRUE})
#'         Confidence intervals at benchmark values
#' }
#'
#' @references
#' \itemize{
#'   \item Huang, M., & Pimentel, S. D. (2025). Variance-based sensitivity
#'         analysis for weighting estimators results in more informative bounds.
#'         \emph{Biometrika}, 112(1).
#'   \item Zhao, Q., Small, D. S., & Bhattacharya, B. B. (2019). Sensitivity
#'         analysis for inverse probability weighting estimators via the
#'         percentile bootstrap. \emph{Journal of the Royal Statistical Society:
#'         Series B (Statistical Methodology)}, 81(4), 735-761.
#' }
#'
#' @note
#' \itemize{
#'   \item The dataset must have no missing values in treatment, outcome, or covariates.
#'   \item Either \code{weightlist} or \code{weights} should be specified. Otherwise, analysis will halt and give a warning message.
#'   \item Estimand must be ATT if \code{weightlist} is a WeightIt object. Otherwise, analysis will halt and give a warning message.
#'   \item \code{formula} and \code{data} should be specified if if \code{weightlist} is a glm call. 
#'   Otherwise, analysis will halt and give a warning message.
#'   \item Treatment variable should be binary (0/1).
#'   \item For \code{approach = "vbm_w_cor"}, \code{cor_eps_seq} must be provided
#'         and have the same length as \code{R2_seq}. Otherwise, a warning will
#'         be issued and execution will halt.
#'   \item Bootstrap procedures can be computationally intensive for large
#'         datasets or many parameter values.
#' }
#'
#' @examples
#' \donttest{
#' data("nhanes-clean")
#' weightlist <- WeightIt::weightit(treatment ~ gender + age + income + income.missing
#'                       + education + smoking.now + smoking.ever + race,
#'                       data = nhanes.clean,
#'                       method = "ps",
#'                       estimand = "ATT")
#' # Basic MSM sensitivity analysis
#' results <- run_sensitivity_analysis(weightlist=weightlist, 
#'                                      Y="Y", 
#'                                      treatment="treatment", 
#'                                      data=nhanes.clean,
#'                                      approach="msm", 
#'                                      lambda_seq = seq(1, 8, by = 0.25),
#'                                      alpha = 0.05, 
#'                                      n_cores = 1,
#'                                      seed = 123)
#' # VBM with benchmarking
#' results <- run_sensitivity_analysis(weightlist=weightlist, 
#'                                     Y="Y", 
#'                                     treatment="treatment", 
#'                                     data=nhanes.clean, 
#'                                     approach="vbm",
#'                                     R2_seq = seq(0, 0.8, by = 0.01),
#'                                     alpha = 0.05, 
#'                                     benchmarking = TRUE,
#'                                     n_bootstrap = 1000, 
#'                                     n_cores = 1,
#'                                     seed = 331)
#' # VBM with correlation
#' results <- run_sensitivity_analysis(weightlist=weightlist, 
#'                                     Y="Y", 
#'                                     treatment="treatment", 
#'                                     data=nhanes.clean,
#'                                     approach="vbm_w_cor",
#'                                     R2_seq = seq(0, 0.8, by=0.01),
#'                                     cor_eps_seq = rep(0.9, 81),
#'                                     n_cores = 1,
#'                                     alpha = 0.05)
#' # if only weights are proviced
#' only_weights <- run_sensitivity_analysis(weights=weightlist$weights,
#'                                           Y="Y", 
#'                                           treatment="treatment", 
#'                                           data=nhanes.clean,
#'                                           approach="msm",
#'                                           R2_seq = seq(1, 8, by = 0.25), 
#'                                           alpha = 0.05, 
#'                                           n_cores = 1,
#'                                           seed = 123)
#' # if weightit call is glm
#' glm_call <- quote(glm(formula = treatment ~ gender + age + income + income.missing
#'                       + education + smoking.now + smoking.ever + race,
#'                       data = nhanes.clean,family = binomial()))
#' glm_results <- run_sensitivity_analysis(weightlist=glm_call,
#'                                        Y="Y", 
#'                                        treatment="treatment", 
#'                                        data=nhanes.clean,
#'                                        approach="msm",
#'                                        R2_seq = seq(1, 8, by = 0.25), 
#'                                        alpha = 0.05, 
#'                                        seed = 123,
#'                                        n_cores = 1,
#'                                        benchmarking = TRUE)
#' }
#' @seealso
#' \code{\link{plot_sensitivity_analysis}} for visualizing results,
#' \code{\link{estimate_point_estimate_bounds}} for bound calculations,
#' \code{\link{estimate_confidence_intervals}} for bootstrap CI computation,
#' \code{\link{benchmark_lambda}} for MSM benchmark calculations
#'
#' @importFrom dplyr %>%
#' @importFrom WeightIt weightit
#' @importFrom estimatr lm_robust
#' @importFrom stats as.formula var coef predict
#' @export
run_sensitivity_analysis <- function(weightlist=NULL,
                                     weights=NULL,
                                     Y,
                                     treatment,
                                     data,
                                     approach,
                                     lambda_seq = seq(1, 8, by = 0.25),
                                     R2_seq = seq(0, 0.9, by = 0.01),
                                     cor_eps_seq = NULL,
                                     alpha = 0.05,
                                     benchmarking = FALSE,
                                     n_bootstrap = 1000,
                                     n_cores = 4,
                                     seed = 123,
                                     verbose = TRUE) {
  run = TRUE
  covariates = NULL
  if (is.null(weightlist)){
    run = FALSE
    if (is.null(weights)) {
      warning("Please specify either weighting method or weights. Execution halted.")
      return()
    } else if (length(weights) != nrow(data)){
      warning("Length of weights should be the same as data. Execution halted.")
      return()
    }
    if (verbose){message("No weighting method provided. Turned off confidence interval evaluation and benchmarking.")}
  }else if (inherits(weightlist, "call")){
    call_name <- as.character(weightlist[[1]])
    if (length(call_name) == 1 && call_name == "glm"){
      if (is.null(weightlist$formula)){
        if (verbose){message("Please specify formula argument in glm call.")}
        return()
      } else if (is.null(weightlist$data)){
        if (verbose){message("Please specify data argument in glm call")}
        return()
      } else {
        if (verbose){message("Use glm for weighting method")}
        formula_obj <- weightlist$formula
        model_full <- eval(weightlist)
        ps_full <- predict(model_full, type = "response")
        weights <- ifelse(data$treatment == 1, 1/ps_full, 1/(1-ps_full))
        covariates <- all.vars(formula_obj)[-1]
      }} else {
        if (verbose){message("Only glm call allowed")}
        return()
      }
  } else if (inherits(weightlist, "weightit")){
    if (weightlist$estimand != "ATT") {
      warning("Sensitivity analysis in VBM package is only applicable to estimand ATT.")
      return()
    }else {
      if (verbose){message("Use weightit for weighting method")}
      if (verbose){message("Using weighting method: ", weightlist$call$method)}
      formula_obj <- weightlist$call$formula
      weights <- weightlist$weights
      covariates <- all.vars(formula_obj)[-1]
    }}
  data$treatment <- data[[treatment]]
  data$Y <- data[[Y]]
  weights[data$treatment == 0] <- weights[data$treatment == 0] / mean(weights[data$treatment == 0])
  
  if (!is.null(covariates)) {message("Covariates used: ", paste(covariates, collapse = ", "))}
  if (verbose){message("Calculating weighted and unweighted estimates")}
  model_dim = estimatr::lm_robust(Y~treatment, data, se_type="HC2")
  dim = coef(model_dim)[2]
  dim_se = model_dim$std.error[["treatment"]]
  model_ipw = estimatr::lm_robust(Y~treatment, data, weights=weights,se_type="HC2")
  ipw = coef(model_ipw)[2]
  ipw_se = model_ipw$std.error[["treatment"]]
  if (approach=="vbm"){
    if (verbose){message("Running sensitivity analysis by VBM")}
    point_bounds <- estimate_point_estimate_bounds(weights, data$Y, data$treatment,
                                                   approach='vbm', lambda_range = NULL,
                                                   R2_range = R2_seq,variables=NULL,data)
    if (verbose){message("Bias bounds computed")}
    if (run){
      if (verbose){message("Starting percentile bootstrap procedure for confidence interval computation")}
      ci <- estimate_confidence_intervals(
        alpha = alpha,
        weightlist = weightlist,
        df = data,
        lambda_seq = NULL,
        R2_seq = R2_seq,
        cor_eps_seq = NULL,
        treatment_variable = "treatment",
        approach = approach,
        n_bootstrap = n_bootstrap,
        n_cores = n_cores,
        seed = seed
      )
      if (verbose){message("Percentile bootstrap procedure completed.")}
      critical <- find_critical(ci,approach)
      if (length(critical) == 0) {
        warning("Critical value not found: Confidence interval never crosses zero")
        result <- NA_real_
      } else{
        if (verbose){message("Critical R^2 value: ", critical)}
      }}
  }
  if (approach=="msm"){
    if (verbose){message("Running sensitivity analysis by MSM")}
    point_bounds <- estimate_point_estimate_bounds(weights, data$Y, data$treatment,
                                                   approach='msm', lambda_range = lambda_seq,
                                                   R2_range = NULL,variables=NULL,data)
    if (verbose){message("Bias bounds computed")}
    if (run == TRUE) {
      if (verbose){message("Starting percentile bootstrap procedure for confidence interval computation")}
      ci <- estimate_confidence_intervals(
        alpha = alpha,
        weightlist = weightlist,
        df = data,
        lambda_seq = lambda_seq,
        R2_seq = R2_seq,
        cor_eps_seq = NULL,
        treatment_variable = "treatment",
        approach = approach,
        n_bootstrap = n_bootstrap,
        n_cores = n_cores,
        seed = seed
      )
      if (verbose){message("Percentile bootstrap procedure completed.")}
      critical <- find_critical(ci,approach)
      if (length(critical) == 0) {
        warning("Critical value not found: Confidence interval never crosses zero")
        result <- NA_real_
      } else{
        if (verbose){message("Critical lambda value: ", critical)}
      }}}
  if (approach=="vbm_w_cor"){
    if (verbose){message("Running sensitivity analysis by VBM with correlation")}
    if (length(R2_seq) != length(cor_eps_seq)){
      warning("R2_seq and cor_eps_seq should have same length. Excution halted.")
      return()
    }
    point_bounds <- lapply(seq_along(R2_seq), function(i) {
      R2 <- R2_seq[i]
      rho_value <- cor_eps_seq[i]
      
      bias_bounds <- estimate_bias_bounds(
        weights = weights,
        Y = data$Y,
        R2 = R2,
        cor_eps = rho_value)
      
      data.frame(
        R2 = R2,
        rho =  rho_value,
        ATT_low = unname(ipw) - unname(bias_bounds),
        ATT_high = unname(ipw) + unname(bias_bounds)
      )
    }) %>% dplyr::bind_rows()
    if (verbose){message("Bias bounds computed")}
    if (run) {
      if (verbose){
        message("Starting percentile bootstrap procedure for confidence interval computation")}
      ci <- estimate_confidence_intervals(
        alpha = alpha,
        weightlist = weightlist,
        df = data,
        lambda_seq = NULL,
        R2_seq = R2_seq,
        cor_eps_seq = cor_eps_seq,
        treatment_variable = "treatment",
        approach = "vbm",
        n_bootstrap = n_bootstrap,
        n_cores = n_cores,
        seed = seed
      )
      if (verbose){message("Percentile bootstrap procedure completed.")}
      critical <- find_critical(ci,approach)
      if (length(critical) == 0) {
        warning("Critical value not found: Confidence interval never crosses zero")
        result <- NA_real_
      } else{
        if (verbose){message("Critical R^2 value: ", critical)}
      }
    }}
  if (run && benchmarking) {
    if (approach=="vbm"){
      if (verbose){message("run benchmarking for VBM")
        message("calculating parameters for benchmarking")}
      benchmark_param <- lapply(covariates, function(omit) {
        benchmark_R2(omit = omit,
                     weightlist = weightlist,
                     data = data,
                     treatment = "treatment",
                     estimate=ipw)
      }) %>% dplyr::bind_rows()
      if (verbose){message("calculating point bounds by VBM")}
      benchmark_point<-estimate_point_estimate_bounds(weights=weights, Y=data$Y,
                                                      treatment=data$treatment,
                                                      approach='vbm',
                                                      R2_range = benchmark_param$R2_benchmark,
                                                      data=data,
                                                      variables=covariates)
      if (verbose){message("calculating confidence intervals by VBM")}
      benchmark_ci <- estimate_confidence_intervals(alpha=alpha,
                                                    weightlist=weightlist,
                                                    df=data,
                                                    lambda_seq = NULL,
                                                    R2_seq=benchmark_param$R2_benchmark,
                                                    cor_eps_seq = NULL,
                                                    treatment_variable = "treatment",
                                                    approach = 'vbm',
                                                    covariates = covariates,
                                                    n_bootstrap = n_bootstrap,
                                                    n_cores = n_cores,
                                                    seed = seed)
    }
    if (approach=="msm"){
      if (verbose){message("run benchmarking for MSM")
        message("calculating parameters for benchmarking")}
      benchmark_param <- lapply(covariates, function(omit) {
        benchmark_lambda(omit = omit,
                         weightlist = weightlist,
                         data = data,
                         treatment_name = "treatment")
      }) %>% dplyr::bind_rows()
      if (verbose){message("calculating point bounds by MSM")}
      benchmark_point <- estimate_point_estimate_bounds(weights=weights, Y=data$Y,
                                                        treatment=data$treatment,
                                                        approach='msm',
                                                        lambda_range = benchmark_param$lambda,
                                                        data=data,
                                                        variables=covariates)
      if (verbose){message("calculating confidence intervals by MSM")}
      benchmark_ci <- estimate_confidence_intervals(alpha=alpha,
                                                    weightlist=weightlist,
                                                    df=data,
                                                    lambda_seq=benchmark_param$lambda,
                                                    cor_eps_seq = NULL,
                                                    treatment_variable="treatment",
                                                    approach = 'msm',
                                                    covariates = covariates,
                                                    n_bootstrap = n_bootstrap,
                                                    n_cores = n_cores,
                                                    seed=seed)
    }
    if (approach=="vbm_w_cor"){
      if (verbose){message("run benchmarking for VBM with correlation")
        message("calculating parameters for benchmarking")}
      benchmark_param <- lapply(covariates, function(omit){
        benchmark_R2(omit = omit,
                     weightlist = weightlist,
                     data = data,
                     treatment = "treatment",
                     estimate=ipw)
      }) %>% dplyr::bind_rows()
      if (verbose){message("calculating point bounds by VBM with correlation")}
      benchmark_point <- data.frame(variable = covariates, ATT_low = ipw - abs(benchmark_param$bias),
                                    ATT_high = ipw + abs(benchmark_param$bias))
      if (verbose){message("calculating confidence intervals by VBM with correlation")}
      benchmark_ci <- estimate_confidence_intervals(alpha=alpha,
                                                    weightlist=weightlist,
                                                    df=data,
                                                    lambda_seq = NULL,
                                                    R2_seq=benchmark_param$R2_benchmark,
                                                    cor_eps_seq = benchmark_param$cor_benchmark,
                                                    treatment_variable="treatment",
                                                    approach = 'vbm',
                                                    covariates = covariates,
                                                    n_bootstrap = n_bootstrap,
                                                    n_cores = n_cores,
                                                    seed = seed)
    }}
  result <- list(difference_in_means=dim, ipw_estimate=ipw, difference_in_means_se=dim_se, ipw_se=ipw_se,approach=approach)
  result <-append(result, list(point_bounds=point_bounds))
  if (run) {
    result <-append(result,list(confidence_intervals=ci))
    if (approach=="msm"){
      result <- append(result,list(lambda_star=critical))
    } else {
      result <- append(result, list(Rstar = critical))
    }
    if (benchmarking){
      result <- append(result,
                       list(benchmark_parameters=benchmark_param, benchmark_point_bounds=benchmark_point, benchmark_confidence_intervals=benchmark_ci))
    }
  }
  return(result)
}

#' Plot Sensitivity Analysis Results
#'
#' Creates a comprehensive visualization of sensitivity analysis results showing
#' how treatment effect estimates and confidence intervals vary across different
#' levels of unmeasured confounding. The function generates a publication-ready
#' ggplot2 object with customizable options for benchmarks, axis breaks, and titles.
#'
#' The plot includes:
#' \enumerate{
#'   \item Point estimate bounds as vertical line segments
#'   \item 95 percent confidence intervals as error bars
#'   \item A dashed vertical line at the critical threshold (R* or \eqn{\lambda}*)
#'   \item An IPW point estimate at the reference parameter value of 0
#'   \item Optional benchmark reference lines from observed confounders
#'   \item A horizontal reference line at y = 0 (no treatment effect)
#' }
#'
#' Colors indicate whether estimates fall below (steelblue) or above (slategray)
#' the critical threshold. The x-axis represents the confounding parameter
#' (R² for VBM approaches, \eqn{\lambda} for other approaches).
#'
#' @param results A list object returned by \code{\link{run_sensitivity_analysis}}
#'   containing the following components:
#'   \itemize{
#'     \item \code{point_bounds}: Data frame with columns \code{ATT_low},
#'       \code{ATT_high}, and parameter values (\code{R2} or \code{lambda})
#'     \item \code{confidence_intervals}: Data frame with columns \code{ci_low},
#'       \code{ci_high}, and parameter values
#'     \item \code{Rstar} or \code{lambda_star}: Numeric critical threshold value
#'     \item \code{ipw_estimate}: Numeric IPW estimate at parameter = 0
#'     \item \code{approach}: Character string specifying the sensitivity analysis approach.
#'        Must be either \code{"vbm"}, \code{"vbm_w_cor"} (uses R² parameter), or any
#'        other approach name (uses \eqn{\lambda} parameter). Determines x-axis labeling and
#'        critical value extraction.
#'     \item \code{benchmark_parameters}: Data frame with benchmark variables
#'       (required if \code{benchmarking = TRUE})
#'   }
#'
#' @param parameter_level Numeric vector of parameter values to display on the x-axis.
#'   Values are rounded to 5 decimal places for matching. If \code{NULL} (default),
#'   all available parameter values from the analysis are shown. Use this to
#'   focus on a specific range of interest.
#'
#' @param ci Logical flag indicating whether there is confidence interval evaluation in \code{results}
#'
#' @param benchmarking Logical flag indicating whether to add benchmark reference
#'   lines from observed confounders. When \code{TRUE}, benchmark reference lines are plotted.
#'   Default is \code{FALSE}.
#'
#' @param benchmark_variable Character vector specifying which benchmark variables
#'   to display as reference lines. If \code{NULL} (default), all benchmark
#'   variables in \code{results$benchmark_parameters} are shown.
#'
#' @param variable_name Character vector for renaming benchmark variables in the plot.
#'   Must have the same length as the selected \code{benchmark_variable} after filtering
#'   if \code{benchmark_variable} is not \code{NULL} (default). Otherwise should be as long
#'   as the benchmark variables in \code{results$benchmark_parameters}.
#'   Use this to display more descriptive labels. Default is \code{NULL}.
#'
#' @param header Character string for the plot title. If \code{NULL} (default),
#'   no title is added to the plot.
#'
#' @param x_axis_breaks Character string controlling x-axis break behavior.
#'   Options:
#'   \itemize{
#'     \item \code{"default"}: Let ggplot automatically determine breaks
#'     \item \code{"pretty"}: Use \code{scales::pretty_breaks()} for nice round numbers
#'     \item \code{"custom"}: Use user-specified interval (requires \code{x_break_value},
#'        otherwise falls back to \code{"default"})
#'     \item \code{"none"}: Display no axis breaks
#'   }
#'   Default is \code{"default"}.
#'
#' @param x_break_value Numeric value specifying the interval between custom breaks.
#'   Only used when \code{x_axis_breaks = "custom"}. The breaks will be generated
#'   as \code{seq(0, max(df_bounds$param), by = x_break_value)}. Default is \code{NULL}.
#'
#' @return A \code{ggplot2} object that can be further customized using standard
#'   ggplot2 syntax (e.g., adding \code{+ theme(...)} or \code{+ labs(...)}).
#'   The plot displays:
#'   \itemize{
#'     \item X-axis: Confounding parameter (R² or \eqn{\lambda})
#'     \item Y-axis: Estimated Average Treatment Effect (ATT)
#'     \item Point estimates and confidence intervals colored by critical threshold
#'     \item Optional benchmark reference lines with labels
#'   }
#'
#' @details
#' The function performs several data processing steps before plotting:
#' \enumerate{
#'   \item Extracts point bounds and confidence intervals from the \code{results} list.
#'   \item Determines approach-specific parameters (R² for VBM,  \eqn{\lambda} for others).
#'   \item Optionally filters data to specified \code{parameter_level} values.
#'   \item Color-codes estimates based on position relative to critical threshold.
#'   \item Optionally filters and renames benchmark variables.
#'   \item Constructs the ggplot with appropriate scales and themes.
#'   \item Parameter values are rounded to 5 decimal places when matching to \code{parameter_level} to avoid floating-point precision issues. Warnings are issued when requested parameter levels or benchmark variables are not found.
#' }
#'
#' @note
#' The IPW estimate is always plotted at \code{param = 0} regardless of whether
#' 0 is included in \code{parameter_level}. This represents the unadjusted
#' treatment effect estimate.
#'
#' @seealso
#' \enumerate{
#'  \item \code{\link{run_sensitivity_analysis}} for generating the input list \code{results}
#'  \item \code{\link{benchmark_lambda}} for generating benchmark parameters
#'  \item \code{\link[ggplot2]{ggplot}} for additional plot customization options
#' }
#'
#' @examples
#' \donttest{
#' # Basic usage with default settings
#' weightlist <- WeightIt::weightit(treatment ~ gender + age + income + income.missing
#'                       + education + smoking.now + smoking.ever + race,
#'                       data = nhanes.clean,
#'                       method = "ps",
#'                       estimand = "ATT")
#' results <- run_sensitivity_analysis(weightlist=weightlist, 
#'                                     Y="Y", 
#'                                     treatment="treatment", 
#'                                     data=nhanes.clean, 
#'                                     approach="vbm",
#'                                     R2_seq = seq(0, 0.8, by = 0.01),
#'                                     alpha = 0.05, 
#'                                     benchmarking = TRUE,
#'                                     n_bootstrap = 1000, 
#'                                     n_cores = 1,
#'                                     seed = 331)
#' # Add benchmark references with custom labels
#' plot_sensitivity_analysis(results=results, benchmarking=TRUE,
#'                            benchmark_variable = c(
#'                            "age","education","smoking.now","smoking.ever","race"),
#'                            variable_name=c("age","education","smoking","smoking history","race"))
#'
#' # Focus on specific parameter range with custom title
#' plot_sensitivity_analysis(results=results, parameter_level=seq(0, 0.6, by = 0.1),,
#'                           header = "Sensitivity Analysis: R² Range 0-0.6",
#'                           x_axis_breaks = "pretty")
#'
#' # Custom x-axis breaks
#' plot_sensitivity_analysis(results=results,
#'                           x_axis_breaks = "custom",
#'                           x_break_value = 0.02)
#'
#' # Minimal plot without benchmarks or title
#' plot_sensitivity_analysis(results, x_axis_breaks = "none")
#' }
#'
#' @importFrom dplyr mutate filter select
#' @importFrom ggplot2 ggplot geom_linerange aes geom_hline xlab ylab rel
#' @importFrom ggplot2 geom_errorbar scale_color_manual theme geom_vline
#' @importFrom ggplot2 annotate geom_point theme_minimal element_blank
#' @importFrom ggplot2 geom_text scale_x_continuous ggtitle element_text
#' @importFrom magrittr %>%
#' @importFrom scales pretty_breaks
#'
#' @export
#'
plot_sensitivity_analysis <- function(results, parameter_level=NULL, ci = TRUE, benchmarking = FALSE,
                                      benchmark_variable=NULL, variable_name=NULL, header = NULL,
                                      x_axis_breaks = "default",x_break_value = NULL){
  df_bounds <- results$point_bounds
  if (ci) {df_int <- results$confidence_intervals}
  approach <- results$approach
  df_bounds$low <- df_bounds$ATT_low
  df_bounds$high <- df_bounds$ATT_high
  
  if (approach == "vbm" | approach == "vbm_w_cor") {
    df_bounds$param <- df_bounds$R2
    if (ci){
      critical <- results$Rstar
      df_int$param <- df_int$R2
      param <- expression(R^2)
      star_label <- paste0("R* = ", critical)}
  } else {
    critical <- results$lambda_star
    df_bounds$param <- df_bounds$lambda
    if (ci){
      critical <- results$lambda_star
      df_int$param <- df_int$lambda
      param <- expression(lambda)
      star_label <- paste0("\u03BB* = ", critical)
    }
  }
  
  if (!is.null(parameter_level)) {
    rounded_level <- round(parameter_level, 5)
    
    # Process point_bounds
    df_bounds <- df_bounds %>%
      mutate(param_rounded = round(param, 5))
    
    unused_levels <- setdiff(rounded_level, df_bounds$param_rounded)
    
    if (length(unused_levels) > 0) {
      warning(length(unused_levels), " value(s) in parameter_level not found in point_bounds:\n",
              paste(unique(unused_levels), collapse = ", "))
    }
    
    df_bounds <- df_bounds %>%
      filter(param_rounded %in% rounded_level) %>%
      select(-param_rounded)
    
    rounded_level <- round(parameter_level, 5)
    if (ci){df_int <- df_int %>%
      mutate(param_rounded = round(param, 5))
    unused_levels <- setdiff(rounded_level, df_int$param_rounded)
    if (length(unused_levels) > 0) {
      warning(length(unused_levels), " value(s) in parameter_level not found in confidence_intervals:\n",
              paste(unique(unused_levels), collapse = ", "))
    }
    df_int <- df_int %>%
      filter(param_rounded %in% rounded_level) %>%
      select(-param_rounded)}}
  if (ci){
    df_int$color_group <- ifelse(df_int$param < critical, "below", "above")}
  
  # Calculate the numeric positions for benchmark lines
  # Assuming R2 values range from 0 to something, we'll use them directly
  df_benchmark <- NULL
  ipw <- results$ipw_estimate
  
  if (ci & benchmarking) {
    df_benchmark <- results$benchmark_parameters
    
    if (!is.null(benchmark_variable)) {
      df_benchmark <- df_benchmark %>%
        {
          missing_vars <- setdiff(benchmark_variable, .$variable)
          
          if (length(missing_vars) > 0) {
            warning(paste(length(missing_vars),
                          "values in benchmark_variable not found in benchmark_parameters data structure:\n",
                          paste(unique(missing_vars), collapse = ", ")
            ))
          }
          filter(., variable %in% benchmark_variable)
        }
      
      if (!is.null(variable_name)) {
        if (length(variable_name) != length(df_benchmark$variable)) {
          warning("variable_name doesn't match the length of selected benchmark_variable. Renaming failed")
        } else {
          df_benchmark$variable <- variable_name
        }
      }
    }
    if (approach == "vbm" | approach == "vbm_w_cor") {
      benchmark_positions <- df_benchmark$R2_benchmark
    } else {
      benchmark_positions <- df_benchmark$lambda
    }
  }
  y_pos <- max(df_bounds$high) + 0.05
  y_pos1 <- min(df_bounds$low) - 0.05
  
  if (ci){
    p <- ggplot() +
      # Main bounds
      geom_linerange(data = df_bounds,
                     aes(x = param, ymin = low, ymax = high, color = ifelse(param < critical, "below", "above")),
                     linewidth = 2) +
      
      
      # Horizontal line at 0
      geom_hline(yintercept = 0) +
      
      # Labels
      xlab(param) +
      ylab("Estimated ATT") +
      
      # Theme
      theme_minimal() +
      theme(legend.position = "none",
            panel.grid.minor = element_blank()) +
      # Confidence intervals
      geom_errorbar(data = df_int,
                    aes(x = param, ymin = ci_low, ymax = ci_high, color = color_group),
                    alpha = 0.5, width = diff(range(df_int$param)) / 50, linewidth = 1) +
      scale_color_manual(values = c("below" = "steelblue3", "above" = "slategray"))  +
      theme(legend.position="none")+
      
      # R_star/lambda_star line
      geom_vline(xintercept = critical, linetype = 'dashed', color = 'slategray') +
      
      # R_star label
      annotate('text',
               label = star_label,
               x = critical - 0.005, y = y_pos,
               angle = 90, vjust = 0, color = 'slategray', size = 3)
  } else{
    p <- ggplot() +
      # Main bounds
      geom_linerange(data = df_bounds,
                     aes(x = param, ymin = low, ymax = high, color = "steelblue3"),
                     linewidth = 2) +
      
      
      # Horizontal line at 0
      geom_hline(yintercept = 0) +
      
      # Labels
      xlab(param) +
      ylab("Estimated ATT") +
      
      # Theme
      theme_minimal() +
      theme(legend.position = "none",
            panel.grid.minor = element_blank())
  }
  
  if (results$approach != "msm"){
    # IPW point at param=0
    p <- p + geom_point(aes(x = 0, y = ipw), size = 2, color = 'steelblue3')
  } else{
    p <- p + geom_point(aes(x = 1, y = ipw), size = 2, color = 'steelblue3')
  }
  
  # add benchmarking
  if (ci & benchmarking){
    p <- p +
      # Vertical lines for benchmarks
      geom_vline(xintercept = benchmark_positions,
                 alpha = 0.6, color = '#5a2b1e') +
      # Text labels for benchmarks
      geom_text(data = data.frame(x = benchmark_positions,
                                  label = df_benchmark$variable),
                aes(x = x, y = y_pos1, label = label),
                angle = 90, vjust = -0.5, size = rel(3), hjust = 0,
                color = '#5a2b1e', alpha = 0.6)
  }
  
  # set x axis values
  if (x_axis_breaks == "default") {
    p <- p + scale_x_continuous()  # Let ggplot decide
  } else if (x_axis_breaks == "pretty") {
    p <- p + scale_x_continuous(breaks = scales::pretty_breaks())
  } else if (x_axis_breaks == "custom" && is.numeric(x_break_value)) {
    p <- p + scale_x_continuous(breaks = seq(0, max(df_bounds$param), by = x_break_value))
  } else if (x_axis_breaks == "custom" && !is.numeric(x_break_value)) {
    warning("Invalid x_break_value. Continue with Default.")
    p <- p + scale_x_continuous(breaks = NULL)
  } else if (x_axis_breaks == "none") {
    p <- p + scale_x_continuous(breaks = NULL)
  } else {
    warning("Unrecognized x_axis_breaks. Continue with none.")
    p <- p + scale_x_continuous(breaks = NULL)
  }
  
  if (!is.null(header)) {
    p <- p + ggtitle(header) +
      theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))
  }
  return (p)
}


#' Compute Sensitivity Bounds for Weighted Estimators under Marginal Sensitivity Model
#'
#' This function implements the linear fractional programming solution for computing
#' the minimum and maximum possible values of a weighted mean (e.g., potential outcome mean)
#' under the Marginal Sensitivity Model (MSM) with a given sensitivity parameter lambda.
#' The solution uses an efficient sorting and cumulative sum algorithm derived from
#' Zhao et al. (2019).
#'
#' @param weights A numeric vector of positive weights (typically balancing weights or
#'        inverse propensity weights). Should be normalized to have mean 1.
#' @param Y A numeric vector of outcomes for the same units (same length as weights).
#' @param lambda A numeric value >= 1 representing the sensitivity parameter.
#'        Lambda bounds the odds ratio between the true propensity score and the
#'        estimated/observed propensity score. Lambda = 1 implies no unmeasured confounding.
#'
#' @return A data frame with two columns:
#' \item{Y_min}{The minimum possible value of the weighted mean under the MSM with given lambda}
#' \item{Y_max}{The maximum possible value of the weighted mean under the MSM with given lambda}
#'
#'
#' @note
#' This function assumes that the weights are normalized to have mean 1. If the input weights
#' do not have mean 1, the results may not be interpretable.
#'
#' The function is typically used to bound the control potential outcome mean (\eqn{\mu_0})
#' or treated potential outcome mean (\eqn{\mu_1}) under unmeasured confounding.
#'
#'
#' @references
#' ZHAO, Q., SMALL, D. S. & BHATTACHARYA, B. B. (2019). Sensitivity analysis for inverse probability weighting
#'        estimators via the percentile bootstrap. Journal of the Royal Statistical Society: Series B (Statistical Methodology),
#'        81.
#'
#' @keywords internal
#' @noRd
estimate_zbs_bounds<-function(weights, Y, lambda){
  #Optimization procedure
  weights = weights[order(-Y)]
  Y = Y[order(-Y)]
  num_high = (weights*lambda)*Y
  num_low = (weights/lambda)*Y
  den_high = weights*lambda
  den_low = weights/lambda
  
  #Don't understand the optimization problem
  den = c(0, cumsum(den_high)) + c(rev(cumsum(rev(den_low))), 0)
  num = c(0, cumsum(num_high)) + c(rev(cumsum(rev(num_low))), 0)
  Y_max = max(num/den)
  Y_max_unnorm = max(num)/length(weights)
  cutoff_max = which.max(num/den)
  cutoff_max_unnorm = which.max(num)
  
  den = c(0, cumsum(den_low)) + c(rev(cumsum(rev(den_high))), 0)
  num = c(0, cumsum(num_low)) + c(rev(cumsum(rev(num_high))), 0)
  Y_min = min(num/den)
  
  return(data.frame(Y_min, Y_max))
}

#' Compute Bias Bounds under the Variance-Based Sensitivity Model
#'
#' This function computes the maximum possible bias for a weighted estimator under the
#' Variance-Based Sensitivity Model (VBM) proposed by Huang and Pimentel (2025). The bias
#' bound is derived from the residual variation in the true weights not explained by the
#' observed weights, parameterized by an R-squared value.
#'
#' @param weights A numeric vector of estimated weights (e.g., balancing weights or
#'        inverse propensity weights). Should be normalized to have mean 1.
#' @param Y A numeric vector of outcomes for the same units (same length as weights).
#' @param R2 A numeric value between 0 and 1 representing the proportion of variation
#'        in the true (ideal) weights not explained by the observed weights.
#'        R2 = 0 implies no unmeasured confounding; R2 close to 1 implies that most
#'        variation in true weights comes from unmeasured confounders.
#' @param cor_eps Optional numeric value between -1 and 1 representing the correlation
#'        between the residual imbalance in the omitted confounder and the outcome.
#'        If NULL (default), the worst-case correlation is used:
#'        \eqn{\sqrt{1 - \text{cor}(weights, Y)^2}}.
#'
#' @return A numeric value representing the maximum possible absolute bias under the
#'         Variance-Based Sensitivity Model with the given R-squared and correlation.
#'
#' @note
#' This function assumes the weights are centered at mean 1. If the input weights do not
#' have mean 1, the variance calculations may be affected.
#'
#' The bias bound is symmetric: the maximum positive and negative biases are equal in
#' magnitude, so the bound applies to both directions.
#'
#' @references
#' Huang, M., & Pimentel, S. D. (2025). Variance-based sensitivity analysis for weighting
#' estimators results in more informative bounds. Biometrika.
#'
#' Huang, M. (2024). Sensitivity analysis in the generalization of experimental results.
#' Journal of the Royal Statistical Society: Series A (Statistics in Society).
#'
#' @keywords internal
#' @noRd
estimate_bias_bounds<-function(weights, Y, R2, cor_eps = NULL){
  if(is.null(cor_eps)){
    #RETURNS WORST-CASE BOUND
    cor_eps = sqrt(1-cor(weights, Y)^2)
  } #Else: user has specified correlation
  return(cor_eps*sqrt(var(weights)*var(Y)*R2/(1-R2)))
}


#' Run a Single Bootstrap Iteration for Sensitivity Analysis
#'
#' This function performs one bootstrap iteration for sensitivity analysis under either the
#' Marginal Sensitivity Model (MSM) or the Variance-Based Sensitivity Model (VBM). It resamples
#' the data with replacement, estimates balancing weights, computes the treated mean, and
#' calculates sensitivity bounds for the control potential outcome mean.
#'
#' @param iter Integer iteration number.
#' @param df Data frame containing the original data. Will be resampled with replacement.
#' @param Y Character string specifying the name of the outcome variable in df.
#' @param weightit_call A call object (language object) containing the original weightit
#'                      specification. Typically extracted from W$call. This preserves
#'                      all method-specific parameters (e.g., tols, maxit, solver).
#' @param treatment_variable Character string naming the treatment variable in df.
#'                           Default is "treatment".
#' @param lambda_seq Numeric vector of lambda values for MSM approach. Used only when
#'                   approach = "msm". Default = seq(1, 8, by = 0.25).
#' @param R2_seq Numeric vector of R-squared values for VBM approach. Used only when
#'               approach = "vbm". Default = seq(0, 0.9, by = 0.01).
#' @param cor_eps_seq Numeric vector of correlation values for VBM with correlation
#'                    approach. Must be same length as R2_seq. If NULL, uses worst-case
#'                    bounds. Default = NULL.
#' @param approach Character string specifying the sensitivity approach. Must be one of:
#'                 "msm" (Marginal Sensitivity Model) or
#'                 "vbm" (Variance-Based Model).
#'
#'
#' @return A list containing three elements:
#' \item{mu1}{The mean outcome among treated units in the bootstrap sample.}
#' \item{approach}{The sensitivity approach used (\code{"msm"} or \code{"vbm"}).}
#' \item{bounds}{A data frame containing the sensitivity bounds:
#'   \itemize{
#'     \item For \code{approach = "msm"}: Columns \code{lambda}, \code{Y_min}, \code{Y_max}
#'     \item For \code{approach = "vbm"}: Columns \code{R2}, \code{var_low}, \code{var_high}
#'       (and optionally \code{rho} if \code{cor_eps_seq} provided)
#'   }}
#'
#' @note
#' This function assumes the outcome variable is named \code{"Y"} in the input data frame.
#'
#' The weights are normalized to have mean 1 among control units, which is standard for
#' ATT estimation with stabilized weights.
#'
#' For MSM, the bounds represent the range of possible control potential outcome means
#' under unmeasured confounding bounded by \code{lambda}. For ATT, the final treatment effect
#' bounds are computed as \code{mu1 - Y_max} (lower bound) and \code{mu1 - Y_min} (upper bound).
#'
#' @references
#' Zhao, Q., Small, D. S., & Bhattacharya, B. B. (2019). Sensitivity analysis for inverse
#' probability weighting estimators via the percentile bootstrap. Journal of the Royal
#' Statistical Society: Series B, 81.
#'
#' Soriano, D., Ben-Michael, E., Bickel, P. J., Feller, A., & Pimentel, S. D. (2023).
#' Interpretable sensitivity analysis for balancing weights. Journal of the Royal Statistical
#' Society Series A, 186(4), 707-721.
#'
#' Huang, M., & Pimentel, S. D. (2025). Variance-based sensitivity analysis for weighting
#' estimators results in more informative bounds. Biometrika.
#'
#' @importFrom dplyr %>%
#' @importFrom dplyr bind_rows
#' @importFrom stats predict
#' @keywords internal
#' @noRd
run_bootstrap_iter <- function(iter,
                               df,
                               Y,
                               weightit_call,
                               treatment_variable = "treatment",
                               lambda_seq = seq(1, 8, by = 0.25),
                               R2_seq = seq(0, 0.9, by = 0.01),
                               cor_eps_seq = NULL,
                               approach) {
  bs_indices <- sample(1:nrow(df), size = nrow(df), replace = TRUE)
  df_bs <- df[bs_indices, ]
  
  Y <- df_bs$Y
  treatment <- df_bs[[treatment_variable]]
  call_name <- as.character(weightit_call[[1]])
  if (length(call_name) == 1 && call_name == "glm") {
    glm_call_bs <- weightit_call
    glm_call_bs$data <- quote(df_bs)
    model_ps <- eval(glm_call_bs)
    ps <- predict(model_ps, type = "response")
    weights_bs <- ifelse(treatment == 1, 1/ps, 1/(1-ps))
  } else {
    weightit_call_bs <- weightit_call
    weightit_call_bs$data <- quote(df_bs)
    
    model_ps <- eval(weightit_call_bs)
    weights_bs <- model_ps$weights}
  
  weights_bs[treatment == 0] <- weights_bs[treatment == 0] / mean(weights_bs[treatment == 0])
  
  model_ipw <- estimatr::lm_robust(Y ~ treatment, data = df_bs, weights = weights_bs)
  ipw <- coef(model_ipw)[2]
  if (approach=="msm"){
    zbs_bounds_bs = lapply(lambda_seq, estimate_zbs_bounds,
                           weights=weights_bs[treatment==0],
                           Y = Y[treatment==0]) %>% bind_rows()
    bounds_bs = data.frame(lambda = lambda_seq, zbs_bounds_bs)}
  if (approach=="vbm"){
    if(is.null(cor_eps_seq)){
      optim_bias = sapply(R2_seq, estimate_bias_bounds,
                          weights = weights_bs[treatment==0],
                          Y= Y[treatment==0])
    }else{
      optim_bias = sapply(1:length(R2_seq), function(x){
        estimate_bias_bounds(weights=weights_bs[treatment==0],
                             Y = Y[treatment==0], R2 = R2_seq[x], cor_eps = cor_eps_seq[x])})
    }
    mu0 = sum(weights_bs[treatment==0]*Y[treatment==0])/sum(weights_bs[treatment==0])
    if(is.null(cor_eps_seq)){
      bounds_bs = data.frame(R2 = R2_seq,
                             var_low = mu0 - optim_bias,
                             var_high = mu0+optim_bias)
    }else{
      bounds_bs = data.frame(R2 = R2_seq, rho = cor_eps_seq,
                             var_low = mu0 - optim_bias,
                             var_high = mu0+optim_bias)
    }}
  return(list(
    mu1 = mean(Y[treatment==1]),
    approach = approach,
    bounds = bounds_bs
  ))
}

#' Compute Point Estimate Bounds for Sensitivity Analysis
#'
#' This function computes the range of possible point estimates (i.e., bounds) for the
#' Average Treatment Effect on the Treated (ATT) under either the Marginal Sensitivity
#' Model (MSM) or the Variance-Based Sensitivity Model (VBM). These bounds represent
#' the worst-case treatment effects possible given a specified level of unmeasured
#' confounding, without accounting for sampling uncertainty.
#'
#' @param weights A numeric vector of balancing weights (estimated from observed data).
#'        Typically obtained from \code{WeightIt::weightit()} or similar.
#' @param Y A numeric vector of outcomes.
#' @param treatment A numeric or logical vector indicating treatment assignment
#'        (1 = treated, 0 = control).
#' @param approach A character string specifying the sensitivity model:
#'        \code{"msm"} for Marginal Sensitivity Model or \code{"vbm"} for Variance-Based Model.
#'        Default is \code{"vbm"}.
#' @param lambda_range A numeric vector of lambda values (>= 1) for the MSM.
#'        Default is \code{seq(1, 8, by = 0.25)}.
#' @param R2_range A numeric vector of R-squared values (0 to 1) for the VBM.
#'        Default is \code{seq(0, 0.9, by = 0.01)}.
#' @param variables Optional character vector of variable names to add to the output
#'        data frame. If provided, each variable name will be repeated for all rows.
#' @param data Optional data frame containing the variables. Currently not used but may
#'        be included for compatibility with other functions.
#'
#' @return A data frame containing the point estimate bounds:
#' \itemize{
#'   \item For \code{approach = "msm"}: Columns \code{lambda}, \code{ATT_low}, \code{ATT_high}
#'   \item For \code{approach = "vbm"}: Columns \code{R2}, \code{ATT_low}, \code{ATT_high}
#'   \item If \code{variables} is provided: an additional column \code{variable}
#' }
#'
#' @note
#' These point estimate bounds do NOT account for sampling uncertainty. For confidence
#' intervals that incorporate sampling variability, use a bootstrap procedure (e.g.
#' \code{\link{estimate_confidence_intervals}}).
#'
#' The bounds represent the range of possible point estimates under the specified
#' confounding level. As lambda increases (MSM) or R2 increases (VBM), the bounds widen.
#'
#' @references
#' Soriano, D., Ben-Michael, E., Bickel, P. J., Feller, A., & Pimentel, S. D. (2023).
#' Interpretable sensitivity analysis for balancing weights. Journal of the Royal Statistical
#' Society Series A: Statistics in Society, 186(4), 707-721.
#'
#' Zhao, Q., Small, D. S., & Bhattacharya, B. B. (2019). Sensitivity analysis for inverse
#' probability weighting estimators via the percentile bootstrap. Journal of the Royal
#' Statistical Society: Series B, 81(4), 735-761.
#'
#' Huang, M., & Pimentel, S. D. (2025). Variance-based sensitivity analysis for weighting
#' estimators results in more informative bounds. Biometrika.
#'
#' @examples
#' # MSM approach
#' library(WeightIt)
#' weightlist <- weightit(treatment ~ age + education, data = nhanes.clean,
#'               method = "ps", estimand = "ATT")
#' weights <- weightlist$weights
#' bounds_msm <- estimate_point_estimate_bounds(
#'   weights = weights,
#'   Y = nhanes.clean$Y,
#'   treatment = nhanes.clean$treatment,
#'   approach = "msm",
#'   lambda_range = seq(1, 5, by = 0.5)
#' )
#' print(bounds_msm)
#'
#' # VBM approach
#' bounds_vbm <- estimate_point_estimate_bounds(
#'   weights = weights,
#'   Y = nhanes.clean$Y,
#'   treatment = nhanes.clean$treatment,
#'   approach = "vbm",
#'   R2_range = seq(0, 0.9, by = 0.1)
#' )
#' print(bounds_vbm)
#'
#' # With variable names for plotting
#' bounds_with_names <- estimate_point_estimate_bounds(
#'   weights = weights,
#'   Y = nhanes.clean$Y,
#'   treatment = nhanes.clean$treatment,
#'   approach = "msm",
#'   lambda_range = c(2,3),
#'   variables = c("age","education")
#' )
#' print(bounds_with_names)
#'
#' @export
estimate_point_estimate_bounds<-function(weights, Y, treatment,
                                         approach='vbm', lambda_range = seq(1,8, by=0.25),
                                         R2_range = seq(0, 0.9, by=0.01),variables=NULL,data){
  model_ipw = estimatr::lm_robust(Y~treatment, weights=weights)
  ipw = coef(model_ipw)[2]
  if(approach=="msm"){
    zbs_bounds = lapply(lambda_range, estimate_zbs_bounds,
                        weights=weights[treatment==0],
                        Y = Y[treatment==0]) %>% dplyr::bind_rows()
    df_bounds = data.frame(lambda = lambda_range,
                           ATT_low = mean(Y[treatment==1])-zbs_bounds[,2],
                           ATT_high = mean(Y[treatment==1])-zbs_bounds[,1])
  }
  if(approach=="vbm"){
    bias_bounds = sapply(R2_range, estimate_bias_bounds,
                         weights = weights[treatment==0],
                         Y = Y[treatment==0])
    df_bounds = data.frame(R2 = R2_range,
                           ATT_low = ipw - bias_bounds,
                           ATT_high = ipw+bias_bounds)
  }
  if (is.null(variables) == FALSE){df_bounds$variable = variables}
  return(df_bounds)
}

#' Compute Confidence Intervals for Sensitivity Analysis
#'
#' This function performs a percentile bootstrap procedure to construct confidence intervals
#' for the Average Treatment Effect on the Treated (ATT) under either the Marginal Sensitivity
#' Model (MSM) or the Variance-Based Sensitivity Model (VBM). The intervals account for both
#' sampling uncertainty and unmeasured confounding, following the methods of Zhao et al. (2019)
#' and Soriano et al. (2023).
#'
#' @param alpha Significance level for confidence intervals (default = 0.05 for 95% CI)
#' @param weightlist A pre-fitted weightit object from the WeightIt package. Must contain
#'          the estimated weights and the original call specification.
#' @param df Data frame containing the original data used to fit W. Must include
#'          all variables from the weighting formula plus the outcome.
#' @param lambda_seq Numeric vector of lambda values for MSM approach. Default = seq(1, 8, by = 0.25).
#'                   Lambda bounds the odds ratio deviation from ignorability.
#' @param R2_seq Numeric vector of R-squared values for VBM approach. Default = seq(0, 0.9, by = 0.01).
#'               R-squared represents proportion of variance in weights from unobserved confounders.
#' @param cor_eps_seq Numeric vector of correlation values for VBM with correlation approach.
#'                    Must be same length as R2_seq. If NULL, uses worst-case bounds.
#' @param treatment_variable Character string naming the treatment variable in df. Default = "treatment".
#' @param approach Character string specifying the sensitivity approach. Must be one of:
#'                 "msm" (Marginal Sensitivity Model),
#'                 "vbm" (Variance-Based Model), or
#'                 "vbm_w_cor" (VBM with user-specified correlation).
#' @param covariates Optional character vector of variable names to add to the output
#'        data frame. If provided, each variable name will be repeated for all rows.
#' @param n_bootstrap Integer number of bootstrap iterations. Default = 1000.
#' @param n_cores Integer number of CPU cores for parallel computation. Default = 4.
#' @param seed Integer seed for reproducibility. Default = 331.
#'
#' @return A data frame containing confidence intervals for the ATT across sensitivity
#'         parameter values:
#' \itemize{
#'   \item For \code{approach = "msm"}: Columns \code{lambda}, \code{ci_low}, \code{ci_high}
#'   \item For \code{approach = "vbm"}: Columns \code{R2}, \code{ci_low}, \code{ci_high}
#'         (and \code{rho} if \code{cor_eps_seq} provided)
#'   \item If \code{covariates} is provided: an additional column \code{variable}
#' }
#'
#' @note
#' This function uses parallel processing via \code{parallel::mclapply()} with 4 cores.
#' For Windows systems, you may need to adjust the parallel backend.
#'
#' The function assumes the outcome variable is named \code{"Y"} in the input data frame.
#'
#' @references
#' Zhao, Q., Small, D. S., & Bhattacharya, B. B. (2019). Sensitivity analysis for inverse
#' probability weighting estimators via the percentile bootstrap. Journal of the Royal
#' Statistical Society: Series B, 81(4), 735-761.
#'
#' Soriano, D., Ben-Michael, E., Bickel, P. J., Feller, A., & Pimentel, S. D. (2023).
#' Interpretable sensitivity analysis for balancing weights. Journal of the Royal Statistical
#' Society Series A: Statistics in Society, 186(4), 707-721.
#'
#' Huang, M., & Pimentel, S. D. (2025). Variance-based sensitivity analysis for weighting
#' estimators results in more informative bounds. Biometrika.
#'
#' @examples
#' \donttest{
#' # MSM confidence intervals
#' library(WeightIt)
#'
#' # First, fit the weighting model
#' weightlist_msm <- weightit(treatment ~ age + education + income,
#'                   data = nhanes.clean,
#'                   method = "ebal",
#'                   estimand = "ATT")
#'
#' # Run MSM confidence intervals
#' msm_results <- estimate_confidence_intervals(
#'   alpha = 0.05,
#'   weightlist = weightlist_msm,
#'   df = nhanes.clean,
#'   lambda_seq = seq(1, 5, by = 0.5),
#'   treatment_variable = "treatment",
#'   approach = "msm",
#'   n_bootstrap = 1000,
#'   n_cores = 1,
#'   seed = 123
#' )
#'
#' print(msm_results)
#'
#'
#' # VBM confidence intervals
#' weightlist_vbm <- weightit(treatment ~ age + education + income,
#'                   data = nhanes.clean,
#'                   method = "optweight",
#'                   estimand = "ATT",
#'                   tols = 0.01)
#'
#' vbm_results <- estimate_confidence_intervals(
#'   alpha = 0.05,
#'   weightlist = weightlist_vbm,
#'   df = nhanes.clean,
#'   R2_seq = seq(0, 0.9, by = 0.1),
#'   treatment_variable = "treatment",
#'   approach = "vbm",
#'   n_bootstrap = 1000,
#'   n_cores = 1,
#'   seed = 123
#' )
#'
#' print(vbm_results)
#'
#'
#' # VBM with user-specified correlation and custom numbers of bootstrap iterations and cores
#' weightlist_vbm_cor <- weightit(treatment ~ age + education + income,
#'                       data = nhanes.clean,
#'                       method = "optweight",
#'                       estimand = "ATT")
#'
#' vbm_results_cor <- estimate_confidence_intervals(
#'   alpha = 0.05,
#'   weightlist = weightlist_vbm_cor,
#'   df = nhanes.clean,
#'   R2_seq = seq(0, 0.9, by = 0.1),
#'   cor_eps_seq = rep(0.9, 10),
#'   treatment_variable = "treatment",
#'   approach = "vbm",
#'   n_bootstrap = 500,
#'   n_cores = 1,
#'   seed = 123
#' )
#'
#' print(vbm_results_cor)
#' 
#' # glm call
#' glm_call <-quote(glm(treatment ~ age + education + income,
#'                 data = nhanes.clean,
#'                 family = binomial()))
#' glm_results <- estimate_confidence_intervals(
#'   alpha = 0.05,
#'   weightlist = glm_call,
#'   df = nhanes.clean,
#'   lambda_seq = seq(1, 5, by = 0.5),
#'   treatment_variable = "treatment",
#'   approach = "msm",
#'   n_bootstrap = 1000,
#'   n_cores = 1,
#'   seed = 123
#' )
#' print(glm_results)
#' }
#' @importFrom dplyr %>%
#' @importFrom dplyr bind_rows
#' @importFrom dplyr group_by
#' @importFrom dplyr summarise
#' @importFrom dplyr left_join
#' @importFrom dplyr ungroup
#' @importFrom stats predict
#' @export
estimate_confidence_intervals <- function(alpha = 0.05,
                                          weightlist,
                                          df,
                                          lambda_seq = seq(1, 8, by = 0.25),
                                          R2_seq = seq(0, 0.9, by = 0.01),
                                          cor_eps_seq = NULL,
                                          treatment_variable = 'treatment',
                                          approach,
                                          covariates = NULL,
                                          n_bootstrap = 1000,
                                          n_cores = 4,
                                          seed = 331) {
  
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  if (inherits(weightlist, "weightit")) {
    weightit_call <- weightlist$call
    if (is.null(weightit_call$estimand)) {
      weightit_call$estimand <- "ATT"
    }} else if (inherits(weightlist, "call") & as.character(weightlist[[1]]) == "glm") {
      weightit_call <- weightlist
      
    } else {
      stop("weightlist must be either a weightit object or a glm call")
    }
  
  results_bs <- parallel::mclapply(1:n_bootstrap,
                                   run_bootstrap_iter,
                                   df = df,
                                   weightit_call = weightit_call,
                                   treatment_variable = treatment_variable,
                                   lambda_seq = lambda_seq,
                                   R2_seq = R2_seq,
                                   cor_eps_seq = cor_eps_seq,
                                   approach = approach,
                                   mc.cores = n_cores,
                                   mc.set.seed = TRUE)
  mu1_all = lapply(results_bs, function(x) return(x$mu1)) %>% unlist()
  bounds_all = lapply(results_bs, function(x) return(x$bounds)) %>% bind_rows()
  
  #Percentiles for Y1:
  mu1_int = quantile(mu1_all, c(alpha/2, 1-alpha/2))
  # return (bounds_all)
  if(approach=="msm"){
    #ZBS Percentiles for Y0:
    zbs_int = bounds_all %>% group_by(lambda) %>%
      summarise(
        low = quantile(Y_min, alpha/2),
        high = quantile(Y_max, 1-alpha/2)
      )
    
    #Confidence Intervals for ATT (MSM):
    msm_att = data.frame(lambda = zbs_int$lambda,
                         ci_low = mu1_int[1] - zbs_int$high,
                         ci_high = mu1_int[2] - zbs_int$low)
    msm_att_int <- data.frame(lambda = lambda_seq) %>%
      left_join(msm_att, by = "lambda")
    if (is.null(covariates) == FALSE & (approach == "msm")){
      msm_att_int$variable = covariates
    }
    return(msm_att_int)
  }
  if (approach == "vbm"){
    #VBM Percentiles for Y0:
    if (is.null(cor_eps_seq)) {
      b_int <- bounds_all %>%
        group_by(R2) %>%
        summarise(
          low  = quantile(var_low,  alpha/2),
          high = quantile(var_high, 1-alpha/2),
          .groups = "drop"
        )
      vbm_att = data.frame(R2 = b_int$R2,
                           ci_low = mu1_int[1] - b_int$high,
                           ci_high = mu1_int[2] - b_int$low)
      vbm_att_int <- data.frame(R2 = R2_seq) %>%
        left_join(vbm_att, by = "R2")
    } else {
      b_int = bounds_all %>%
        group_by(R2, rho) %>%
        summarise(
          low = quantile(var_low,alpha/2),
          high = quantile(var_high, 1-alpha/2),
          .groups="drop")
      
      #Confidence Intervals for ATT (VBM):
      vbm_att = data.frame(R2 = b_int$R2, rho = b_int$rho,
                           ci_low = mu1_int[1] - b_int$high,
                           ci_high = mu1_int[2] - b_int$low)
      vbm_att_int <- data.frame(R2=R2_seq, rho=cor_eps_seq) %>%
        left_join(vbm_att, by = c("R2", "rho"))
    }
    if (is.null(covariates) == FALSE){
      vbm_att_int$variable = covariates
    }
    return(vbm_att_int)
  }
}
#' Find Critical Sensitivity Parameter Value
#'
#' This function identifies the critical sensitivity parameter value (lambda* for MSM or
#' R2* for VBM) at which the confidence interval first contains zero (i.e., where the
#' lower and upper bounds have opposite signs or include zero). This critical value
#' represents the minimum amount of unmeasured confounding required to render the
#' estimated treatment effect statistically insignificant.
#'
#' @param df_int A data frame containing confidence interval results from a sensitivity
#'        analysis. Must include columns:
#'        \itemize{
#'          \item \code{ci_low}: Lower bound of the confidence interval
#'          \item \code{ci_high}: Upper bound of the confidence interval
#'          \item \code{lambda} (for MSM) or \code{R2} (for VBM): The sensitivity parameter
#'        }
#' @param approach A character string specifying the sensitivity model used:
#'        \code{"msm"} for Marginal Sensitivity Model or \code{"vbm"} for Variance-Based Model.
#'
#' @return A numeric value representing the critical sensitivity parameter:
#' \itemize{
#'   \item For \code{approach = "msm"}: Returns lambda* (the minimum lambda where CI contains zero)
#'   \item For \code{approach = "vbm"}: Returns R2* (the minimum R2 where CI contains zero)
#' }
#'
#' @note
#' The function assumes that \code{df_int} is sorted in ascending order by the sensitivity
#' parameter (lambda or R2). This is typically the case when using sequences like
#' \code{seq(1, 8, by = 0.25)} or \code{seq(0, 0.9, by = 0.01)}.
#'
#' If the confidence interval never contains zero (i.e., all lower bounds are positive or
#' all upper bounds are negative), the function will return empty object.
#'
#' @references
#' Soriano, D., Ben-Michael, E., Bickel, P. J., Feller, A., & Pimentel, S. D. (2023).
#' Interpretable sensitivity analysis for balancing weights. Journal of the Royal Statistical
#' Society Series A: Statistics in Society, 186(4), 707-721.
#'
#' Zhao, Q., Small, D. S., & Bhattacharya, B. B. (2019). Sensitivity analysis for inverse
#' probability weighting estimators via the percentile bootstrap. Journal of the Royal
#' Statistical Society: Series B, 81(4), 735-761.
#'
#' @keywords internal
#' @noRd
find_critical<-function(df_int, approach){
  if (approach == "msm") {
    return(df_int$lambda[head(which(sign(df_int$ci_low) != sign(df_int$ci_high)),1)])
  }
  return(df_int$R2[head(which(sign(df_int$ci_low) != sign(df_int$ci_high)),1)])
}

#' Benchmark Lambda Values for Marginal Sensitivity Model
#'
#' This function computes a benchmarked lambda value for the Marginal Sensitivity Model (MSM)
#' by omitting a specified covariate from the weighting model. The resulting lambda represents
#' the worst-case odds ratio bound that would be required to account for the confounding
#' due to omitting that covariate. This allows researchers to calibrate sensitivity parameters
#' against observed covariates (Hsu & Small, 2013; Soriano et al., 2023).
#'
#' @param omit A character string specifying the name of the covariate to omit from the
#'        weighting model when computing benchmark weights.
#' @param weightlist A pre-fitted weightit object from the WeightIt package. Must contain
#'          the full weighting specification including all covariates, method,
#'          and any additional parameters (e.g., tols, maxit).
#' @param data A data frame containing the covariates and treatment indicator.
#' @param treatment_name Character string naming the treatment variable in data.
#'                       Default is "treatment".
#'
#' @return A data frame with one row containing:
#' \item{variable}{The name of the omitted variable}
#' \item{lambda}{The benchmarked lambda value (rounded to 1 decimal place)}
#'
#' @note
#' This function assumes that the original weights were estimated using the full set of
#' covariates including the omitted variable.
#'
#' The benchmarked lambda represents the worst-case individual-level deviation in the
#' odds of treatment that would result from omitting the given covariate. Larger lambda
#' values indicate that the covariate is more important for addressing confounding.
#'
#' @references
#' Hsu, J. Y., & Small, D. S. (2013). Calibrating sensitivity analyses to observed covariates
#' in observational studies. Biometrics, 69(4), 803-811.
#'
#' Soriano, D., Ben-Michael, E., Bickel, P. J., Feller, A., & Pimentel, S. D. (2023).
#' Interpretable sensitivity analysis for balancing weights. Journal of the Royal Statistical
#' Society Series A: Statistics in Society, 186(4), 707-721.
#'
#' @examples
#' library(WeightIt)
#' data("nhanes-clean")
#'  weightlist <- WeightIt::weightit(treatment ~ gender + age + income + income.missing
#'                        + education + smoking.now + smoking.ever + race,
#'                        data = nhanes.clean,
#'                        method = "ebal",
#'                        estimand = "ATT")
#' # Benchmark omitting "education"
#' benchmark_result <- benchmark_lambda(
#'   omit = "education",
#'   weightlist,
#'   nhanes.clean
#' )
#'
#' print(benchmark_result)
#'
#' # Interpret the result
#' # If critical lambda* from sensitivity analysis is 5, and benchmarked lambda
#' # for "education" is 4.4, then an unmeasured confounder would need to be stronger
#' # than "education" to explain away the effect.
#' 
#' # glm call for weighting, must specify formula, data in glm
#' glm_call <- quote(glm(
#'               formula=treatment ~ age + education + income ,
#'               data = nhanes.clean,family = binomial()
#'               ))
#' glm_result <- benchmark_lambda(
#'   omit = "education",
#'   glm_call,
#'   nhanes.clean
#' )
#' print(glm_result)
#' @importFrom dplyr %>%
#' @importFrom dplyr select
#' @importFrom stats predict
#' @export
benchmark_lambda <- function(omit,
                             weightlist,
                             data,
                             treatment_name = "treatment") {
  data$treatment <- data[[treatment_name]]
  if (inherits(weightlist, "weightit")) {
    original_call <- weightlist$call
    all_covariates <- all.vars(original_call$formula)[-1]
    remaining_covariates <- all_covariates[all_covariates != omit]
    
    data$treatment <- data[[treatment_name]]
    weights_full <- weightlist$weights
    weights_full[data$treatment == 0] <- weights_full[data$treatment == 0] / mean(weights_full[data$treatment == 0])
    
    formula_str <- paste("treatment ~", paste(remaining_covariates, collapse = " + "))
    new_formula <- as.formula(formula_str)
    
    benchmark_call <- original_call
    benchmark_call$formula <- new_formula
    benchmark_call$data <- quote(data)
    
    model_ps <- eval(benchmark_call)
    
    weights_benchmark <- model_ps$weights
  } else if (inherits(weightlist, "call") & as.character(weightlist[[1]]) == "glm") {
    original_call <- weightlist
    formula_obj <- original_call$formula
    all_covariates <- all.vars(formula_obj)[-1]
    remaining_covariates <- all_covariates[all_covariates != omit]
    full_call <- original_call
    full_call$data <- quote(data)
    model_full <- eval(full_call)
    ps_full <- predict(model_full, type = "response")
    weights_full <- ifelse(data$treatment == 1, 1/ps_full, 1/(1-ps_full))
    weights_full[data$treatment == 0] <- weights_full[data$treatment == 0] / mean(weights_full[data$treatment == 0])
    
    formula_str <- paste("treatment ~", paste(remaining_covariates, collapse = " + "))
    new_formula <- as.formula(formula_str)
    benchmark_call <- original_call
    benchmark_call$formula <- new_formula
    benchmark_call$data <- quote(data)
    model_ps <- eval(benchmark_call)
    ps_benchmark <- predict(model_ps, type = "response")
    weights_benchmark <- ifelse(data$treatment == 1, 1/ps_benchmark, 1/(1-ps_benchmark))}
  weights_benchmark[data$treatment == 0] <- weights_benchmark[data$treatment == 0] / mean(weights_benchmark[data$treatment == 0])  
  lambda <- round(max(weights_benchmark / weights_full,
                      weights_full / weights_benchmark), 1)
  
  return(data.frame(variable = omit, lambda = lambda))
}
#' Benchmark R-squared for Leave-One-Out Covariate Omission
#'
#' Computes benchmark R-squared, bias, and correlation values for a given omitted
#' covariate by re-fitting the weighting model without that covariate. This function
#' is used to assess how sensitive results are to unobserved confounders similar
#' to observed covariates.
#'
#' @param omit A character string specifying the name of the covariate to omit
#'             from the weighting model.
#' @param weightlist A pre-fitted weightit object from the WeightIt package. Must contain
#'          the full weighting specification including all covariates, method,
#'          and any additional parameters (e.g., tols, maxit).
#' @param data Data frame containing the original data used to fit W. Must include
#'             all variables from the weighting formula plus the outcome and
#'             treatment variables.
#' @param Y Character string specifying the name of the outcome variable in data.
#'          Default is "Y".
#' @param treatment Character string specifying the name of the treatment variable
#'                  in data. Default is "treatment".
#' @param estimate Numeric value of the treatment effect estimate from the full
#'                 weighting model (e.g., IPW estimate). Used for calculating
#'                 additional metrics like MRCS if needed.
#'
#' @return A data frame with one row containing the following columns:
#' \item{variable}{The name of the omitted covariate}
#' \item{bias}{The estimated bias from omitting the covariate}
#' \item{R2_benchmark}{The R-squared value representing the proportion of variance
#'                     in weights explained by the omitted covariate}
#' \item{rho_benchmark}{The correlation between the weight difference (full - benchmark)
#'                      and the outcome among control units}
#'
#' @references
#' Huang, M., & Pimentel, S. D. (2025). Variance-based sensitivity
#'         analysis for weighting estimators results in more informative bounds.
#'         \emph{Biometrika}, 112(1).
#'
#' @examples
#' library(WeightIt)
#' weightlist <- weightit(treatment ~ age + education + income,
#'                   data = nhanes.clean,
#'                   method = "ebal",
#'                   estimand = "ATT",
#'                   tols = 0.01)
#' # First get the IPW estimate
#' model_ipw <- estimatr::lm_robust(Y ~ treatment, data = nhanes.clean, weights = weightlist$weights)
#' ipw_estimate <- coef(model_ipw)[2]
#'
#' # Benchmark R-squared for omitting "age"
#' result <- benchmark_R2(
#'   omit = "age",
#'   weightlist = weightlist,
#'   data = nhanes.clean,
#'   estimate = ipw_estimate
#' )
#'
#' print(result)
#' 
#' # glm call
#' glm_call <- quote(glm(formula = treatment ~ age + education + gender + income,
#'     data = nhanes.clean,family = binomial()))
#' result <- benchmark_R2(
#'   omit = "age",
#'   weightlist = glm_call,
#'   data = nhanes.clean,
#'   estimate = ipw_estimate
#' )
#' print(result)
#' @importFrom stats var cor predict
#' @importFrom WeightIt weightit
#' @export
benchmark_R2 <- function(omit,
                         weightlist,
                         data,
                         Y="Y",
                         treatment="treatment",
                         estimate) {
  data$Y <- data[[Y]]
  data$treatment <- data[[treatment]]
  if (inherits(weightlist, "weightit")) {
    weights_full <- weightlist$weights
    formula_obj <- weightlist$call$formula
    full_call <- weightlist$call} 
  else if (as.character(weightlist[[1]]) == "glm") {
    full_call <- weightlist
    full_call$data <- quote(data)
    model_full <- eval(full_call)
    ps_full <- predict(model_full, type = "response")
    weights_full <- ifelse(data$treatment == 1, 1/ps_full, 1/(1-ps_full))
    formula_obj <- weightlist$formula
  }
  weights_full[data$treatment == 0] <- weights_full[data$treatment == 0] / mean(weights_full[data$treatment == 0])
  sigma2 <- var(data$Y[data$treatment == 0])
  covariates <- all.vars(formula_obj)[-1]
  remaining_covs <- covariates[covariates != omit]
  formula_str <- paste("treatment ~", paste(remaining_covs, collapse = " + "))
  formula_loo <- as.formula(formula_str)
  
  benchmark_call <- full_call
  benchmark_call$formula <- formula_loo
  benchmark_call$data <- quote(data)
  weightlist_loo <- eval(benchmark_call)
  
  weights_bench <- weightlist_loo$weights
  weights_bench[data$treatment == 0] <- weights_bench[data$treatment == 0] / mean(weights_bench[data$treatment == 0])
  
  control_idx <- data$treatment == 0
  wf <- weights_full[control_idx]
  wb <- weights_bench[control_idx]
  Yc <- data$Y[control_idx]
  Rmin <- stats::var(wb-wf) / stats::var(wf)
  rho <- stats::cor(Yc, wb-wf)
  R2 <- Rmin/(1+Rmin)
  bias <- rho * sqrt(stats::var(wf) * R2 / (1-R2)) * sqrt(stats::var(Yc))
  return(data.frame(
    variable = omit,
    bias = bias,
    R2_benchmark = R2,
    rho_benchmark = rho
  ))
}

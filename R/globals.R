# Global variable bindings for R CMD check
# These are column names used in dplyr/ggplot2 pipelines

utils::globalVariables(c(
  ".", "R2", "Y_max", "Y_min",
  "ci_low", "ci_high", "color_group",
  "label", "lambda", "low", "high",
  "param_rounded", "rho", "var_low",
  "var_high", "variable", "x"
))

# Define global variables for tidyverse functions to prevent R CMD check warnings
utils::globalVariables(c(
  ".", "avg", "fit", "ll", "n", "name", "or", "OR95CI", "order", "p.value",
  "prob", "ranks", "smry", "std", "tidied", "ul", "values", "variables", "Variables",
  "Values", "E-value (CI)", "Metric", "Estimate (95% CI)", "P-value",
  ".__svy_ind__", ".__svy_grp__"
))

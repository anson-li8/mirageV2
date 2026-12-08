#' Calculate Log Bayes Factors for Variants
#'
#' Computes variant-level log Bayes factors in C++. The marginal likelihood is
#' integrated over the Gamma prior on the relative risk with composite
#' Simpson's rule, on a window around the peak of the integrand so that
#' variants with large counts stay accurate. Each distinct combination of
#' counts and prior is integrated once.
#'
#' @param var_case Integer vector of variant counts in cases.
#' @param var_contr Integer vector of variant counts in controls.
#' @param gamma Prior mean of the relative risk, one value per variant or a scalar.
#' @param sigma Prior rate of the relative risk, one value per variant or a scalar.
#' @param N1 Total sample size in cases.
#' @param N0 Total sample size in controls.
#' @return Numeric vector of log Bayes Factors.
#' @keywords internal
calc_log_bf <- function(var_case, var_contr, gamma, sigma, N1, N0) {
  n <- length(var_case)
  gamma_vec <- rep_len(gamma, n)
  sigma_vec <- rep_len(sigma, n)

  # Variants with the same counts and prior share a Bayes factor, so each
  # distinct combination is integrated once and the results are mapped back.
  key <- paste(var_case, var_contr, gamma_vec, sigma_vec)
  first <- !duplicated(key)

  log_bf <- calc_log_bf_var_cpp(
    var_case = as.integer(var_case[first]),
    var_contr = as.integer(var_contr[first]),
    gamma_vec = as.numeric(gamma_vec[first]),
    sigma_vec = as.numeric(sigma_vec[first]),
    N1 = as.numeric(N1),
    N0 = as.numeric(N0)
  )
  log_bf[match(key, key[first])]
}

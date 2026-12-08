#' mirage: MIxture model based Rare variant Analysis on GEnes
#'
#' Gene-level rare variant association test using a Bayesian mixture model.
#'
#' @param data Data frame with columns Gene, No.case, No.contr and category,
#'   plus an optional ID column (rows are numbered when it is missing).
#'   `group.index` is accepted in place of `category`, and counts must be whole
#'   numbers. Categories are ordered by their sorted labels (level order for a
#'   factor), and vectors given to `gamma`, `sigma` and `fixed.eta` follow that
#'   order.
#' @param n1 Sample size in cases.
#' @param n2 Sample size in controls.
#' @param gamma Prior mean of the relative-risk parameter. Scalar or length-K vector.
#' @param sigma Prior rate of the relative-risk parameter. Scalar or length-K vector.
#'   The Gamma prior has shape gamma * sigma and scale 1 / sigma.
#' @param eta.init Initial value for proportion of risk variants, strictly
#'   between 0 and 1.
#' @param delta.init Initial value for proportion of risk genes, strictly
#'   between 0 and 1. It is the fixed value when `estimate.delta = FALSE`.
#' @param estimate.delta Logical. Whether to estimate delta.
#' @param estimate.eta Logical. Whether to estimate eta.
#' @param fixed.eta Numeric vector of fixed eta values, one per category
#'   (required when `estimate.eta = FALSE`).
#' @param max.iter Maximum EM iterations.
#' @param tol Convergence tolerance. EM stops when the summed absolute change
#'   in eta (and delta, when estimated) between iterations falls below `tol`.
#' @param verbose Logical. Print progress messages.
#' @details
#' P-values come from likelihood ratio tests, as in the original 'mirage'.
#' `delta.pvalue` tests delta = 0 with 1 + K degrees of freedom (1 when eta is
#' fixed), and each `eta.pvalue` tests eta = 0 for one category with 1 degree of
#' freedom. A p-value is `NA` when its parameter was fixed instead of estimated.
#' A warning is given if EM does not converge within `max.iter` iterations.
#' @return An object of class `mirage_result`, a list with:
#'   \describe{
#'     \item{delta.est}{Data frame with the estimated proportion of risk genes
#'       (`delta.est`) and its p-value (`delta.pvalue`).}
#'     \item{eta.est}{Data frame with one row per category: the estimated
#'       proportion of risk variants (`eta.est`) and its p-value (`eta.pvalue`).}
#'     \item{BF.PP.gene}{Data frame with each gene's Bayes factor (`BF`) and
#'       posterior probability of being a risk gene (`post.prob`).}
#'     \item{BF.all}{List with one data frame per gene, holding the variant
#'       counts and Bayes factors (`var.BF`, `log_var.BF`).}
#'     \item{converged}{Whether EM converged.}
#'     \item{n.iter}{Number of EM iterations used.}
#'     \item{original_categories}{Category labels, in the order used above.}
#'     \item{call}{The matched call.}
#'   }
#' @export
#' @examples
#' toy <- data.frame(
#'   ID = c("v1", "v2", "v3", "v4"),
#'   Gene = c("A", "A", "B", "B"),
#'   No.case = c(3L, 1L, 0L, 2L),
#'   No.contr = c(1L, 0L, 2L, 0L),
#'   category = c(1L, 2L, 1L, 2L)
#' )
#' mirage(toy, n1 = 500, n2 = 500, verbose = FALSE)
mirage <- function(data, n1, n2, gamma = 3, sigma = 2,
                   eta.init = 0.1, delta.init = 0.1,
                   estimate.delta = TRUE, estimate.eta = TRUE,
                   fixed.eta = NULL, max.iter = 10000L,
                   tol = 1e-5, verbose = TRUE) {

  cl <- match.call()

  # Validate
  dat <- validate_mirage_data(data, type = "gene")
  original_categories <- attr(dat, "original_categories")
  n_categories <- length(original_categories)

  validate_mirage_params(n1, n2, gamma, sigma, eta.init, delta.init,
                         estimate.delta, estimate.eta, fixed.eta,
                         max.iter, tol, n_categories, type = "gene")

  # Variant-level log BFs (category-specific gamma/sigma)
  gamma_cat <- rep_len(gamma, n_categories)
  sigma_cat <- rep_len(sigma, n_categories)

  if (verbose) cli::cli_alert_info("Computing variant-level Bayes factors")

  log_var_bf <- calc_log_bf(
    dat$No.case, dat$No.contr,
    gamma_cat[dat$category], sigma_cat[dat$category],
    n1, n2
  )

  # Gene indexing
  unique_genes <- unique(dat$Gene)
  gene_index <- match(dat$Gene, unique_genes)
  n_genes <- length(unique_genes)

  # EM
  if (verbose) cli::cli_alert_info("Running EM algorithm over {n_genes} genes")

  em <- em_mirage(
    type = "gene", log_var_bf = log_var_bf, category = dat$category,
    gene_index = gene_index, n_genes = n_genes, n_categories = n_categories,
    delta_init = delta.init, eta_init = rep_len(eta.init, n_categories),
    estimate_delta = estimate.delta, estimate_eta = estimate.eta,
    fixed_eta = fixed.eta, max_iter = max.iter, tol = tol, verbose = verbose
  )

  if (!em$converged) {
    cli::cli_warn(c(
      "EM did not converge after {em$n.iter} iterations.",
      "i" = "Results may be unreliable. Try a larger {.arg max.iter}."
    ))
  } else if (verbose) {
    cli::cli_alert_success("EM converged in {em$n.iter} iterations")
  }

  # Gene-level BFs and posterior probabilities.
  delta <- em$delta.est
  eta <- em$eta.est
  gene_bf <- exp(pmin(em$gene.log.bf, log(.Machine$double.xmax)))
  post_prob_gene <- em$EUi

  # LRT p-values. A p-value is only reported for a parameter that was estimated.
  if (verbose) cli::cli_alert_info("Computing LRT statistics and p-values")

  # Overall delta p-value (df = 1 + K, or 1 when eta is fixed)
  total_pvalue <- NA_real_
  if (estimate.delta) {
    log_lkhd <- vapply(em$gene.log.bf, function(lb) {
      log_sum_exp(log(1 - delta), log(delta) + lb)
    }, numeric(1))
    df_total <- if (estimate.eta) 1 + n_categories else 1
    total_pvalue <- pchisq(2 * sum(log_lkhd), df = df_total,
                           lower.tail = FALSE)
  }

  # Category-level LRT (df = 1 each). A gene with no variants in category g
  # adds log(1) = 0, so only genes that have such variants are summed.
  cate_pvalue <- rep(NA_real_, n_categories)
  if (estimate.eta) {
    cate_pvalue <- vapply(seq_len(n_categories), function(g) {
      in_g <- dat$category == g
      gene_log_bf_g <- rowsum(log_mixture_bf(log_var_bf[in_g], eta[g]),
                              gene_index[in_g])
      log_lkhd_g <- vapply(gene_log_bf_g, function(lb) {
        log_sum_exp(log(1 - delta), log(delta) + lb)
      }, numeric(1))
      stat <- 2 * sum(log_lkhd_g)
      pchisq(stat, df = 1, lower.tail = FALSE)
    }, numeric(1))
  }

  # Per-gene variant tables
  variants_by_gene <- split(seq_len(nrow(dat)), gene_index)
  bf_all <- vector("list", n_genes)
  for (i in seq_len(n_genes)) {
    idx <- variants_by_gene[[i]]
    bf_all[[i]] <- data.frame(
      ID = dat$ID[idx],
      Gene = dat$Gene[idx],
      No.case = dat$No.case[idx],
      No.contr = dat$No.contr[idx],
      category = original_categories[dat$category[idx]],
      var.BF = exp(pmin(log_var_bf[idx], log(.Machine$double.xmax))),
      log_var.BF = log_var_bf[idx],
      stringsAsFactors = FALSE
    )
  }
  names(bf_all) <- unique_genes

  # Assemble output
  delta_est_df <- data.frame(delta.est = delta, delta.pvalue = total_pvalue)

  eta_est_df <- data.frame(eta.est = eta, eta.pvalue = cate_pvalue)
  rownames(eta_est_df) <- original_categories

  bf_pp_gene <- data.frame(Gene = unique_genes, BF = gene_bf,
                           post.prob = post_prob_gene)

  new_mirage_result(delta_est_df, eta_est_df, bf_pp_gene, bf_all,
                    original_categories, em$converged, em$n.iter, cl)
}


#' mirage_vs: Variant-set level analysis
#'
#' Variant-level rare variant association test using a Bayesian mixture model.
#'
#' @inheritParams mirage
#' @param data Data frame with columns No.case, No.contr and category, plus an
#'   optional ID column (rows are numbered when it is missing). `group.index`
#'   is accepted in place of `category`, and counts must be whole numbers.
#'   Categories are ordered as in [mirage()].
#' @details
#' Each `eta.pvalue` is a likelihood ratio test of eta = 0 for one category,
#' with 1 degree of freedom. The p-values are `NA` when `estimate.eta = FALSE`.
#' A warning is given if EM does not converge within `max.iter` iterations.
#' @return An object of class `mirage_vs_result`, a list with:
#'   \describe{
#'     \item{eta.est}{Data frame with one row per category: the estimated
#'       proportion of risk variants (`eta.est`) and its p-value (`eta.pvalue`).}
#'     \item{full.info}{Data frame with the variant counts, categories and
#'       Bayes factors (`var.BF`, `log_var.BF`).}
#'     \item{post.prob}{Data frame with each variant's Bayes factor (`BF`) and
#'       posterior probability of being a risk variant (`post.prob`).}
#'     \item{converged}{Whether EM converged.}
#'     \item{n.iter}{Number of EM iterations used.}
#'     \item{original_categories}{Category labels, in the order used above.}
#'     \item{call}{The matched call.}
#'   }
#' @examples
#' toy <- data.frame(
#'   ID = c("v1", "v2", "v3", "v4"),
#'   No.case = c(3L, 1L, 0L, 2L),
#'   No.contr = c(1L, 0L, 2L, 0L),
#'   category = c(1L, 2L, 1L, 2L)
#' )
#' mirage_vs(toy, n1 = 500, n2 = 500, verbose = FALSE)
#' @export
mirage_vs <- function(data, n1, n2, gamma = 3, sigma = 2,
                      eta.init = 0.1, estimate.eta = TRUE,
                      fixed.eta = NULL, max.iter = 10000L,
                      tol = 1e-5, verbose = TRUE) {

  cl <- match.call()

  # Validate
  dat <- validate_mirage_data(data, type = "vs")
  original_categories <- attr(dat, "original_categories")
  n_categories <- length(original_categories)

  validate_mirage_params(n1, n2, gamma, sigma, eta.init,
                         delta.init = 0.1,  # unused for vs
                         estimate.delta = FALSE,
                         estimate.eta, fixed.eta,
                         max.iter, tol, n_categories, type = "vs")

  # Variant-level log BFs
  gamma_cat <- rep_len(gamma, n_categories)
  sigma_cat <- rep_len(sigma, n_categories)

  if (verbose) cli::cli_alert_info("Computing variant-level Bayes factors")

  log_var_bf <- calc_log_bf(
    dat$No.case, dat$No.contr,
    gamma_cat[dat$category], sigma_cat[dat$category],
    n1, n2
  )

  # EM
  if (verbose) cli::cli_alert_info("Running EM algorithm over {nrow(dat)} variants")

  em <- em_mirage(
    type = "vs", log_var_bf = log_var_bf, category = dat$category,
    n_categories = n_categories,
    eta_init = rep_len(eta.init, n_categories),
    estimate_delta = FALSE, estimate_eta = estimate.eta,
    fixed_eta = fixed.eta, max_iter = max.iter, tol = tol, verbose = verbose
  )

  if (!em$converged) {
    cli::cli_warn(c(
      "EM did not converge after {em$n.iter} iterations.",
      "i" = "Results may be unreliable. Try a larger {.arg max.iter}."
    ))
  } else if (verbose) {
    cli::cli_alert_success("EM converged in {em$n.iter} iterations")
  }

  # LRT p-values, only reported when eta was estimated
  if (verbose) cli::cli_alert_info("Computing LRT statistics and p-values")

  eta <- em$eta.est

  # Category-level LRT
  cate_pvalue <- rep(NA_real_, n_categories)
  if (estimate.eta) {
    cate_pvalue <- vapply(seq_len(n_categories), function(g) {
      idx_g <- which(dat$category == g)
      if (length(idx_g) == 0) return(1)
      log_lkhd_g <- sum(log_mixture_bf(log_var_bf[idx_g], eta[g]))
      pchisq(2 * log_lkhd_g, df = 1, lower.tail = FALSE)
    }, numeric(1))
  }

  # Assemble output
  eta_est_df <- data.frame(eta.est = eta, eta.pvalue = cate_pvalue)
  rownames(eta_est_df) <- original_categories

  full_info <- data.frame(
    ID = dat$ID,
    No.case = dat$No.case,
    No.contr = dat$No.contr,
    category = original_categories[dat$category],
    var.BF = exp(pmin(log_var_bf, log(.Machine$double.xmax))),
    log_var.BF = log_var_bf,
    stringsAsFactors = FALSE
  )

  post_prob_df <- data.frame(
    variant = dat$ID,
    BF = exp(pmin(log_var_bf, log(.Machine$double.xmax))),
    post.prob = em$post.prob
  )

  new_mirage_vs_result(eta_est_df, full_info, post_prob_df,
                       original_categories, em$converged, em$n.iter, cl)
}

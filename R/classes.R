#' Construct a mirage_result object
#'
#' @param delta_est Data frame of delta estimates.
#' @param eta_est Data frame of eta estimates.
#' @param bf_pp_gene Data frame of gene-level Bayes Factors and Posterior Probabilities.
#' @param bf_all List of variant-level Bayes Factors per gene.
#' @param original_categories The original category labels before internal re-indexing.
#' @param converged Logical. Whether EM converged.
#' @param n_iter Number of EM iterations used.
#' @param call The matched call.
#' @return An object of class `mirage_result`.
#' @keywords internal
new_mirage_result <- function(delta_est, eta_est, bf_pp_gene, bf_all,
                              original_categories, converged, n_iter, call) {
  structure(
    list(
      delta.est = delta_est,
      eta.est = eta_est,
      BF.PP.gene = bf_pp_gene,
      BF.all = bf_all,
      original_categories = original_categories,
      converged = converged,
      n.iter = n_iter,
      call = call
    ),
    class = "mirage_result"
  )
}

#' Construct a mirage_vs_result object
#'
#' @param eta_est Data frame of eta estimates.
#' @param full_info Data frame of variant-level information and Bayes Factors.
#' @param post_prob Data frame of variant-level Posterior Probabilities.
#' @param original_categories The original category labels.
#' @param converged Logical. Whether EM converged.
#' @param n_iter Number of EM iterations used.
#' @param call The matched call.
#' @return An object of class `mirage_vs_result`.
#' @keywords internal
new_mirage_vs_result <- function(eta_est, full_info, post_prob,
                                 original_categories, converged, n_iter, call) {
  structure(
    list(
      eta.est = eta_est,
      full.info = full_info,
      post.prob = post_prob,
      original_categories = original_categories,
      converged = converged,
      n.iter = n_iter,
      call = call
    ),
    class = "mirage_vs_result"
  )
}

# Line saying whether EM converged, shown by the print and summary methods
convergence_text <- function(x) {
  if (x$converged) {
    paste("EM converged in", x$n.iter, "iterations.")
  } else {
    paste("EM did not converge after", x$n.iter, "iterations.")
  }
}

#' Print a mirage_result
#'
#' @param x A `mirage_result` object.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.mirage_result <- function(x, ...) {
  cli::cat_rule("MIRAGE Gene-Level Analysis Result")
  cli::cat_line("Number of genes analyzed: ", nrow(x$BF.PP.gene))
  cli::cat_line("Number of variant categories: ", length(x$original_categories))
  cli::cat_line("Estimated proportion of risk genes (delta): ", round(x$delta.est$delta.est, 4))
  cli::cat_line(convergence_text(x))
  cli::cat_line()
  cli::cat_rule("Category-specific risk proportions (eta)")
  eta_display <- x$eta.est
  eta_display <- cbind(category = rownames(eta_display), eta_display)
  rownames(eta_display) <- NULL
  print(eta_display, row.names = FALSE)
  cli::cat_line()
  cli::cat_rule("Top 5 Genes by Posterior Probability")
  top_genes <- head(x$BF.PP.gene[order(x$BF.PP.gene$post.prob, decreasing = TRUE), ], 5)
  print(top_genes, row.names = FALSE)
  invisible(x)
}

#' Print a mirage_vs_result
#'
#' @param x A `mirage_vs_result` object.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.mirage_vs_result <- function(x, ...) {
  cli::cat_rule("MIRAGE Variant-Set Analysis Result")
  cli::cat_line("Number of variants analyzed: ", nrow(x$full.info))
  cli::cat_line("Number of variant categories: ", length(x$original_categories))
  cli::cat_line(convergence_text(x))
  cli::cat_line()
  cli::cat_rule("Category-specific risk proportions (eta)")
  eta_display <- x$eta.est
  eta_display <- cbind(category = rownames(eta_display), eta_display)
  rownames(eta_display) <- NULL
  print(eta_display, row.names = FALSE)
  invisible(x)
}

# #' @description This is a helper function in predict.dlim()
# #' @param B_mod_i i^{th} row of modifier basis
# #' @param B_lag lag basis
# #' @param coef model coefficients
# #' @return This function returns estimated point-wise effects

dlf_betas <- function(B_mod_i, B_lag, coef) {
  K <- (matrix(B_mod_i, nrow = 1) %x% B_lag)
  betas <- t(K %*% coef) #eq. 2.4.1
  return(betas)
}

# #' @description This is a helper function in predict.dlim()
# #' @param B_mod_i i^{th} row of modifier basis
# #' @param B_lag lag basis
# #' @param fit fitted model object
# #' @param idx index of estimates to include
# #' @return This function returns estimated variance of point-wise effects
#' @importFrom stats vcov

dlf_covs <- function(B_mod_i, B_lag, fit, idx) {
  K <- (matrix(B_mod_i, nrow = 1) %x% B_lag)
  cov_mat <- K %*% vcov(fit)[idx, idx] %*% t(K) #standard covariance
  covs <- sqrt(diag(cov_mat))
  return(covs)
}

# #' @description This is a helper function in plot_DLF() and plot_cumulative()
# #' @param mod_fit DLIM model object
# #' @param link_trans user-supplied back transformation, or NULL to choose it from the link function
# #' @return a list with the back transformation, the reference line and the y-axis label

link_transform <- function(mod_fit, link_trans = NULL) {
  link <- mod_fit$fit$family$link
  if (is.null(link_trans)) {
    if (link %in% c("log", "logit")) {
      link_trans <- "exp"
    } else {
      if (link != "identity") {
        warning(
          "Estimates are shown on the ",
          link,
          " link scale. ",
          "Use the link_trans argument to transform them.",
          call. = FALSE
        )
      }
      link_trans <- "identity"
    }
  }
  fun <- match.fun(link_trans)
  label <- "Effect"
  if (identical(link_trans, "exp")) {
    label <- switch(link, log = "Rate Ratio", logit = "Odds Ratio", "Effect")
  }
  list(fun = fun, ref = fun(0), label = label)
}

# Opt-in S3 methods; never replace methods for the gamlss class.
as_SB <- function(object) {
  if (!inherits(object, "gamlss") || !identical(object$family[1L], "SB"))
    stop("Expected a fitted SB GAMLSS model.", call. = FALSE)
  class(object) <- unique(c("SBgamlss_fit", class(object)))
  object
}

.info_s3 <- function(object) {
  inferenciaSB(object)
}

vcov.SBgamlss_fit <- function(object, type = c("vcov", "cor", "se", "coef", "all"),
                             robust = FALSE, ...) {
  type <- match.arg(type)
  if (!identical(robust, FALSE))
    stop("Robust covariance is not implemented.", call. = FALSE)
  if (length(list(...))) stop("Unsupported additional arguments.", call. = FALSE)
  I <- .info_s3(object)
  switch(type, vcov = I$vcov, cor = stats::cov2cor(I$vcov), se = I$EE,
         coef = I$coefficients,
         all = list(coef = I$coefficients, se = I$EE, vcov = I$vcov,
                    cor = stats::cov2cor(I$vcov)))
}

summary.SBgamlss_fit <- function(object, level = 0.95, digits = 6, ...) {
  if (length(list(...))) stop("Unsupported additional arguments.", call. = FALSE)
  tabla <- .wald_table(.info_s3(object), level)
  cat("\n========================================\n")
  cat("Family:", object$family[1L], "\n")
  cat("Inference: Analytic observed information\n")
  cat("========================================\n\n")
  print(tabla, digits = digits)
  cat("\nLogLik:", as.numeric(stats::logLik(object)),
      "\nAIC:", stats::AIC(object), "\nBIC:", stats::BIC(object),
      "\nConverged:", object$converged, "\n")
  invisible(tabla)
}

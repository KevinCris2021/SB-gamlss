# Registered native routines (internal; no sourceCpp at runtime).
tsb_moments_v2_cpp <- function(y, m, mu, phi, tau, nodes, weights, derivatives = TRUE) {
  .Call("_SBgamlss_tsb_moments_v2_cpp", y, m, mu, phi, tau, nodes, weights, derivatives, PACKAGE = "SBgamlss")
}

tsb_information_v2_cpp <- function(m, mu, phi, tau, nodes, weights, check_hessian = TRUE) {
  .Call("_SBgamlss_tsb_information_v2_cpp", m, mu, phi, tau, nodes, weights, check_hessian, PACKAGE = "SBgamlss")
}

tsb_cdf_v4_cpp <- function(q, m, mu, phi, tau, nodes, weights, lower_tail = TRUE, log_p = FALSE) {
  .Call("_SBgamlss_tsb_cdf_v4_cpp", q, m, mu, phi, tau, nodes, weights, lower_tail, log_p, PACKAGE = "SBgamlss")
}

tsb_quantile_v4_cpp <- function(p, m, mu, phi, tau, nodes, weights, lower_tail = TRUE, log_p = FALSE) {
  .Call("_SBgamlss_tsb_quantile_v4_cpp", p, m, mu, phi, tau, nodes, weights, lower_tail, log_p, PACKAGE = "SBgamlss")
}


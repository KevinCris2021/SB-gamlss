\name{SB}
\alias{SB}
\alias{dSB}
\alias{pSB}
\alias{qSB}
\alias{rSB}
\alias{vcovSB}
\alias{summarySB}
\alias{inferenciaSB}
\title{SB distribution and GAMLSS family}
\description{Transformed simplex-binomial quadrature, random generation, a GAMLSS family, and observed-information inference.}
\details{Use the family directly with a two-column response of successes and failures. Inference helpers are for unpenalized parametric models using the default links, with no fixed parameters or nonzero offsets. Native GAMLSS covariance methods are not overridden.}
\keyword{distribution}
\examples{
dSB(5, mu = .3, sigma = 1.5, bd = 20)
pSB(5, mu = .3, sigma = 1.5, bd = 20)
qSB(.5, mu = .3, sigma = 1.5, bd = 20)
set.seed(123)
rSB(5, mu = .3, sigma = 1.5, bd = 20)
}

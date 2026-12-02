# SBgamlss 0.2.0 (proposed)

- Transformed Gauss-Legendre quadrature and compiled C++ kernel for stable mass and tail evaluation.
- Analytic scores, joint observed information, and expected information.
- Automatic initialization and extraction of binomial denominators in GAMLSS.
- Distribution functions and random generation.
- Analytic covariance and Wald summaries, with opt-in S3 methods.
- Automated distribution checks and runnable examples.
- Compatibility: logit/log links only; see README for inference restrictions and migration from historical scripts.
- Legacy integration controls no longer select the historical numerical integration algorithm.

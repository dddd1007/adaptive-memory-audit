# Conditional-mixture diagnostic

This diagnostic reuses replication IDs 0:199 of the primary scheduling design and
does not generate a new Monte Carlo claim about reduced-regression bias. For each
of two adjustment sets (belief plus previous failure; plan plus previous failure),
OLS predicts true memory from those covariates. The residual mean square estimates
a pooled linear-projection residual variance, not an exact conditional variance.
A Gaussian location-scale approximation uses that variance and the predicted mean.
Forty-node Gauss-Hermite integration computes the local derivative ratio
E[p(1-p)] / {E[p](1-E[p])} at each observed enacted action. The mean ratio is reported.
This calculation assumes a Gaussian residual distribution with constant variance;
it does not establish logistic collapsibility, a fitted reduced-model coefficient,
or an exact conditional law of the evolving latent state. R independently evaluates
both adjustment sets on the first fixed dataset. Julia is authoritative.

Run src/run.jl, then Rscript src/validate.R STUDY. The Julia simulation dependency is
../legacy_certification/src/Certified.jl with its unchanged vendor implementation.

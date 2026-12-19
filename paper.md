---
title: 'Nearest-neighbor Gaussian processes for Bayesian hierarchical models in NIMBLE: Scalable densities, samplers and prediction in `BayesNSGP`'
tags:
  - R
  - NIMBLE
  - Bayesian inference
  - spatial statistics
  - Gaussian processes
  - Markov chain Monte Carlo
  - ecology
authors:
  - name: Fabian R. Ketwaroo
    orcid: 0009-0007-8540-5208
    corresponding: true
    affiliation: 1
  - name: Daniel Turek
    orcid: 0000-0002-1453-1908
    corresponding: false
    affiliation: 2
affiliations:
  - name: Swiss Ornithological Institute, Sempach, Switzerland
    index: 1
  - name: Lafayette College, Easton, PA, United States
    index: 2
date: 5 December 2026
bibliography: paper.bib
editor_options: 
  markdown: 
    wrap: 72
---

# Summary

Ecologists, epidemiologists and environmental scientists routinely need
to account for the fact that observations taken close together in space
tend to be similar. Gaussian processes (GPs) are the standard
statistical tool for this, but they scale poorly for large datasets:
fitting a GP to $M$ locations requires operations that grow as $M^3$, so
even a few thousand sites can make a model impractical to fit. The
nearest-neighbor Gaussian process [NNGP, @datta2016hierarchical] removes
this bottleneck by letting each location depend on only a small number,
$k$, of nearby locations, which yields a valid probability model whose
density evaluation cost grows linearly in $M$.

This paper describes new NNGP functions added to the `BayesNSGP` package
[@risser2020bayesian] for the `NIMBLE` probabilistic programming system
[@devalpine2017programming]. With them, a user can place an NNGP spatial
random effect directly in a hierarchical model written in the BUGS
language. The package builds the neighbor structure
(`computeNeighbors()`), defines the NNGP as a probability distribution
(`dmnorm_NN_GP()`) and simulates from it (`rmnorm_NN_GP()`). It also
provides a Markov chain Monte Carlo (MCMC) sampler for the spatial field
(`RW_NN_GP`) and predicts at unobserved locations (`NNGP.pred()`).
Because the NNGP is an ordinary distribution in the model, it can be
combined with any likelihood that BUGS can express, such as count,
occupancy, capture–recapture, disease-prevalence and integrated models.

# Statement of need

Hierarchical spatial models in ecology and epidemiology are usually
non-Gaussian: counts, detections and survival outcomes are observed, and
a latent spatial field enters through a link function. In this setting
the spatial random effects cannot be integrated out analytically, so an
MCMC algorithm fitting the model must update the entire field at every
iteration. This raises two problems. First, evaluating a full GP density
costs $\mathcal{O}(M^3)$, and `NIMBLE` provides no GP approximation
for point-referenced data. Second, `NIMBLE`'s default sampler mixes poorly
for a spatial field: it assigns one block Metropolis-Hastings
random-walk sampler to the whole field, and in a high-dimensional field
such joint proposals are rarely accepted.

Implementations that solve both problems are generally tied to a
specific model family. The components described here target researchers
who need a scalable spatial random effect inside a larger, custom
hierarchical model, one that is statistically sound with respect to the
NNGP model and computationally efficient.

# State of the field

Several mature implementations of NNGP and related Vecchia-type
approximations exist. `spNNGP` [@finley2022spnngp] is the reference R
implementation: it is highly optimised, offers OpenMP parallelisation,
and handles Gaussian responses and binomial responses via a Pólya-Gamma
augmented Gibbs sampler. Its scope, however, is spatial regression:
users cannot embed its NNGP inside an arbitrary hierarchical model.
`GpGp` [@guinness2018permutation] and `BRISC` [@saha2018brisc] provide
fast maximum-likelihood and bootstrap inference for Vecchia
approximations, but are not Bayesian. `R-INLA` [@rue2009approximate;
@lindgren2011explicit] supports very large latent Gaussian models
through a stochastic partial differential equation representation, but
is restricted to the latent Gaussian model class and does not give the
user control over the sampling algorithm. `spOccupancy`
[@doser2022spoccupancy] and `spAbundance` [@doser2024spabundance] use
NNGPs for spatial occupancy, N-mixture, distance-sampling and abundance
models, but only within those model classes: the spatial process cannot
be placed in a user-written hierarchical model. `nimbleHMC`
[@turek2024nimblehmc] adds Hamiltonian Monte Carlo samplers to `NIMBLE`
for continuous nodes; they need derivatives of the model calculations,
which the NNGP distributions in `BayesNSGP` do not yet provide. The
`RW_NN_GP` sampler described below needs no derivatives and works in any
`NIMBLE` model.


`BayesNSGP` [@risser2020bayesian] already contains an NNGP
approximation, available through `nsgpModel()` for (non)stationary GP
regression. There the spatial process is integrated out and
`dmnorm_nngp()` serves as the likelihood of the observed response.
`nsgpPredict()` works only on models built by `nsgpModel()`, and the
package has no simulator for an NNGP field. When the observation model
is non-Gaussian, the process must remain a latent field, and a user who
writes such a model by hand with the existing density receives
`NIMBLE`'s default block sampler. Rather than create a competing
package, we contribute to `BayesNSGP` a complementary, user-facing layer
for the stationary case, to be composed by hand inside BUGS code. It
covers the whole latent-field workflow: neighbor construction, a density
for the latent node, simulation, sampling and prediction.

# Software design

The contribution consists of four groups of functions (Table 1),
described below.

| Group | Functions | Purpose |
|:------------------|:----------------------------|:-----------------------|
| Neighbor structure | `computeNeighbors()`, `displayNeighbors()`, `computeAD()` | Order the locations, find neighbors, compute NNGP weights and variances |
| Latent-field distribution | `dmnorm_NN_GP()`, `rmnorm_NN_GP()` | Evaluate and simulate the NNGP in BUGS code |
| Sampling | `RW_NN_GP` sampler | Update the field one node at a time |
| Prediction | `NNGP.pred()` | Predict at new locations from posterior draws |

: The NNGP functions added to `BayesNSGP`, by group.

**A compressed representation instead of sparse matrices.** The NNGP
implies a sparse Cholesky decomposition of the precision matrix
$\tilde{\mathbf{K}}^{-1} = (\mathbf{I}-\mathbf{A})^\top \mathbf{D}^{-1}(\mathbf{I}-\mathbf{A})$,
where $\mathbf{A}$ is strictly lower triangular with at most $k$
non-zero entries per row and $\mathbf{D}$ is diagonal. `NIMBLE`'s
domain-specific language has limited support for sparse matrix types, so
rather than storing $\mathbf{A}$ and $\mathbf{D}$ sparsely,
`computeAD()` packs their non-zero elements into a dense
$M \times (k+1)$ matrix: columns $1{:}k$ hold the neighbor weights, and
column $k+1$ holds the conditional variances. This keeps every operation
inside the subset of the language that `NIMBLE` compiles to C++ and,
because `computeAD()` is a `nimbleFunction`, lets the weights be a
deterministic node that is recomputed whenever the range or variance
parameter is updated.

**The latent field as a user-defined distribution.**
`dmnorm_NN_GP(mu, AD, neighbors.id)` is registered as a user-defined
multivariate distribution for the latent spatial field
$\boldsymbol{\omega} = (\omega_1, \ldots, \omega_M)$, evaluating the
log-density as a sum of standardised conditional residuals via
`computeQF()`, never forming a covariance matrix. The deliberate
trade-off is that the user must construct and pass the neighbor
structures themselves — `computeNeighbors()` returns coordinates sorted
along the horizontal axis [@vecchia1988estimation], a distance matrix,
neighbor indices, neighbor distances and the sorting permutation
(`$order`). Sorting is exposed rather than hidden precisely because the
user must remap their response vector to the sorted order, and automatic
(under the hood) sorting introduces potential for error. Distances are
computed through `sf` [@pebesma2018simple], so projected or geographic
coordinate reference systems are both supported. `rmnorm_NN_GP()`
simulates the field sequentially in $\mathcal{O}(Mk)$ operations
[@datta2022nearest], drawing each value from its conditional
distribution given its neighbors, instead of the $\mathcal{O}(M^3)$ of a
full GP; it also provides MCMC starting values.

**A sampler that exploits the directed acyclic graph.** A generic scalar
random-walk sampler must reevaluate the full spatial density after each
individual scalar proposal, which is $\mathcal{O}(M)$.
`sampler_RW_NN_GP` instead recognises that changing $\omega_i$ alters
only its own conditional density and those of its *reverse* neighbors —
the nodes that condition on it. This local graph is resolved once, at
MCMC configuration time, so the arithmetic of each compiled update is
$\mathcal{O}(k^2)$, independent of $M$. Proposal scales adapt following
@shaby2011exploring. The sampler must be assigned node by node, with the
neighbor matrix supplied.

**Prediction** is handled as a post-processing step by `NNGP.pred()`,
which follows Algorithm 2 of @finley2019efficient: for each new location
it finds the $k$ nearest of all training locations, and draws are
generated using the resulting univariate conditional distribution.

# Research impact statement

A [reproducible
vignette](https://danielturek.github.io/nngp/nngp_RW_sampler/demo.html)
fits a spatial Poisson generalised linear model with a latent NNGP field
($M = 1000$ locations, $N = 900$ for training, $P = 100$ for validation,
$k = 15$) and benchmarks three sampling strategies. `NIMBLE`'s default
block sampler left about 90% of the 900 spatial random effects with
$\widehat{R} > 1.2$. Scalar random-walk samplers converged at every node
but ran about 7.9 times slower, for a median 16-fold gain in effective
sample size per second. The `RW_NN_GP` sampler also converged at every
node while running only about 1.9 times slower than the block sampler,
with a median efficiency roughly 69 times that of the block sampler. It
reproduces the chain of the scalar sampler, so the effective sample size
of every node is identical and it is 4.2 times faster. Posterior means
were therefore the same (median relative bias $-0.091$ for both), and
out-of-sample predictive counts at the 100 held-out locations had a
median relative bias of $0.041$. The NNGP approximates the full Gaussian
process, and `RW_NN_GP` targets the NNGP posterior, not the full-GP
posterior. Updating the field node by node also slows the mixing of the
hyperparameters, which depend strongly on it: in the vignette, $\rho$
and $\sigma^2$ had effective sample sizes of about 80 from 2,000 saved
draws.

These components were developed for, and are already used in, the
spatially explicit integrated population model (sIPM) of
@ketwaroo2026sipm, which joins count and capture–recapture data from
many sampling locations to estimate spatio-temporal survival and
recruitment of Gray Catbirds (*Dumetella carolinensis*) along the
eastern coast of North America. There the NNGP models residual spatial
autocorrelation and generates spatial predictions. This is the case the
design targets: a latent spatial field embedded in a large, custom,
non-Gaussian hierarchical model that the packages discussed above cannot
express. The published analysis used an earlier standalone version of
these functions. In a re-run of the case study with the package, the
`RW_NN_GP` sampler gave the same posterior means of survival and
recruitment as the scalar random-walk sampler and ran 2.2 times faster
(analysis repository:
<https://github.com/Fabian-Ketwaroo/Spatial_Integrated_Population_models>).

In accordance with JOSS policy on co-publication, we note that
@ketwaroo2026sipm is a related methodological article, published in
*Methods in Ecology and Evolution*; the present paper describes the
software, not those research results.

# AI usage disclosure

Generative AI was used in preparing this manuscript. Claude (Anthropic)
was used to produce an initial draft of the manuscript text from the
existing package vignette and the Roxygen documentation of the
contributed functions, and for revisions. All statistical and
algorithmic design decisions, the implementation, the benchmarks
reported above and the final text are the work of the human authors, who
reviewed, edited and validated all AI-assisted output and are
responsible for its accuracy.

# Acknowledgements

We thank the developers of `NIMBLE`, Jaume Badia for testing the code,
and Michael Schaub for reading the manuscript. `BayesNSGP` was
originally developed by Risser and Turek [@risser2020bayesian], and
Risser remains a package author. This paper describes only the NNGP
components (the density, the `RW_NN_GP` sampler and `NNGP.pred()`),
which were contributed by the authors. This work was supported by the
Swiss National Science Foundation (grant 215689).

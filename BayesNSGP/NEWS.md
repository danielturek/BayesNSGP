# BayesNSGP (development version)

Changes made during the review of the JOSS paper on the NNGP components.

## Breaking changes

* `sampler_RW_NN_GP()`: `control$neighbors.id` is now required and must be the neighbor
  matrix itself (`computeNeighbors()$neighbor_idx`). The help page previously described it as
  the name of a model variable with a default; passing a name never worked. A missing or
  non-matrix value now stops with a clear message (#33).
* `NNGP.pred()`: the neighbors of a prediction location are now its `k` nearest among *all*
  training locations, as in step 2(a) of Algorithm 2 of Finley et al. (2019), instead of only
  the locations that precede it in the x-sorted order. Predictions are more accurate and no
  longer depend on the order of the training locations, but differ from those of earlier
  versions (#29).

## New features

* `computeNeighbors()` now also returns `order`, the permutation that sorts the input, so data
  can be reordered with `y[nb$order]` and results mapped back with `x[order(nb$order)]` (#32).
* `NNGP.pred()` gains `proj` and `dist.scale` arguments, so longitude/latitude coordinates are
  handled, searches for neighbors once per prediction location, and predicts all posterior
  draws in one call (#15).
* `sampler_RW_NN_GP()` gains a `mu` control entry, the name of the latent mean variable (#19).

## Bug fixes

* `sampler_RW_NN_GP()` now subtracts the latent mean when computing residuals, so the posterior
  is correct when the mean is non-zero (#19).
* `sampler_RW_NN_GP()` reads the location index only from the final bracketed subscript of the
  target, so field names containing digits (such as `omega2[5]`) work (#28).
* `sampler_RW_NN_GP()` no longer assumes the coefficient matrix is called `AD` (#14).
* `NNGP.pred()` handles locations west of all training locations (#15, superseded by #29).

## Documentation

* `computeNeighbors()` help page states that all outputs are in the sorted order and that data
  must be reordered the same way (#32).
* Help pages and the vignette qualify the scalability claims: the dense M x M distance matrix
  makes memory grow as M^2, and each sampler update copies the field vector (#31).
* The vignette has fixed seeds, cached results, and a Reproducibility section (#18, #27).

# BayesNSGP 0.3.1

* Fixed an indexing error in `computeNeighbors()` when `k` is close to the number of locations.
* Fixed an ordering requirement in `NNGP.pred()` that was neither enforced nor demonstrated in
  its example.

# BayesNSGP 0.3.0

* Added nearest-neighbor Gaussian process components for use in user-written NIMBLE model code:
  `computeNeighbors()`, `displayNeighbors()`, `computeAD()`, `dmnorm_NN_GP()`,
  `rmnorm_NN_GP()`, the `RW_NN_GP` sampler, and `NNGP.pred()`.

# Earlier versions

* Versions 0.1.0 to 0.2.0 provided the nonstationary GP models (`nsgpModel()`,
  `nsgpPredict()`) described in Risser and Turek (2020). See the CRAN archive for their sources.

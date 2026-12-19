## Tests that RW_NN_GP handles a NON-ZERO latent mean.
## (test-sampler.R only uses mu = 0, which cannot detect a missing mean subtraction.)

nngp_test_setup <- function(M = 20, k = 5, seed = 1) {
  set.seed(seed)
  coords <- matrix(runif(2 * M), ncol = 2)
  nb <- computeNeighbors(coords, k = k, proj = 4326)
  dmax_raw <- max(as.numeric(nb$edist_sorted))
  edist    <- matrix(as.numeric(nb$edist_sorted), M, M) / dmax_raw
  nid.dist <- matrix(as.numeric(nb$neighbors_dist), nrow(nb$neighbors_dist), ncol(nb$neighbors_dist)) / dmax_raw
  list(M = M, k = k, edist = edist, nid.dist = nid.dist, n.id = nb$neighbor_idx)
}

## exact Gaussian posterior of omega for  omega ~ NNGP(mu, AD),  y_i ~ N(omega_i, tau^2)
nngp_exact_posterior <- function(AD, n.id, mu, y, tau) {
  M <- length(mu); k <- ncol(n.id)
  A <- matrix(0, M, M)
  for (i in 2:M) {
    s <- sum(n.id[i, ] != 0)
    A[i, n.id[i, 1:s]] <- AD[i, 1:s]
  }
  Q <- t(diag(M) - A) %*% diag(1 / AD[, k + 1]) %*% (diag(M) - A)   # NNGP precision
  P <- Q + diag(M) / tau^2
  list(mean = as.vector(solve(P, Q %*% mu + y / tau^2)), var = diag(solve(P)))
}

## Run RW_NN_GP on  omega ~ NNGP(mu, AD), y_i ~ N(omega_i, tau^2)  and compare with the exact posterior.
## mean_as_node = FALSE: mu is a constant vector (read once by the sampler)
## mean_as_node = TRUE : mu is a deterministic node of the model (re-read at every update)
## field: name of the latent field node (a name containing a digit, e.g. "omega2", tests the index parsing)
check_exact_posterior <- function(mean_as_node, field = "omega") {
  fld <- as.name(field)
  s <- nngp_test_setup(); M <- s$M; k <- s$k
  rho0 <- 0.3; sigma20 <- 1; tau <- 0.5
  AD0 <- computeAD(s$edist, s$nid.dist, s$n.id, rho0, sigma20, k)
  xcov <- seq(-1, 1, length.out = M); b0 <- 3
  mu  <- b0 * xcov                                        # clearly non-zero, varying mean
  set.seed(2)
  omega0 <- rmnorm_NN_GP(n = 1, mu = mu, AD = AD0, neighbors.id = s$n.id)
  y <- rnorm(M, omega0, tau)
  ex <- nngp_exact_posterior(AD0, s$n.id, mu, y, tau)

  code <- if (mean_as_node) eval(bquote(nimble::nimbleCode({
    mu[1:N] <- b0 * xcov[1:N]
    AD[1:N, 1:(k + 1)] <- computeAD(edist[1:N, 1:N], nid.dist[1:N, 1:(k + 1)], n.id[1:N, 1:k], rho0, sigma20, k)
    .(fld)[1:N] ~ dmnorm_NN_GP(mu[1:N], AD[1:N, 1:(k + 1)], n.id[1:N, 1:k])
    for (i in 1:N) y[i] ~ dnorm(.(fld)[i], sd = tau)
  }))) else eval(bquote(nimble::nimbleCode({
    AD[1:N, 1:(k + 1)] <- computeAD(edist[1:N, 1:N], nid.dist[1:N, 1:(k + 1)], n.id[1:N, 1:k], rho0, sigma20, k)
    .(fld)[1:N] ~ dmnorm_NN_GP(mu[1:N], AD[1:N, 1:(k + 1)], n.id[1:N, 1:k])
    for (i in 1:N) y[i] ~ dnorm(.(fld)[i], sd = tau)
  })))
  consts <- list(N = M, k = k, edist = s$edist, nid.dist = s$nid.dist, n.id = s$n.id,
                 rho0 = rho0, sigma20 = sigma20, tau = tau)
  if (mean_as_node) { consts$xcov <- xcov; consts$b0 <- b0 } else consts$mu <- mu
  model <- nimble::nimbleModel(code, constants = consts, data = list(y = y), inits = setNames(list(mu), field))
  conf <- nimble::configureMCMC(model, monitors = field)
  conf$removeSamplers(field)
  for (i in 1:M) conf$addSampler(target = paste0(field, "[", i, "]"), type = "RW_NN_GP",
                                 control = list(AD = "AD", neighbors.id = s$n.id, mu = "mu"))
  mcmc  <- nimble::buildMCMC(conf)
  cmod  <- nimble::compileNimble(model)
  cmcmc <- nimble::compileNimble(mcmc, project = model)
  out <- nimble::runMCMC(cmcmc, niter = 60000, nburnin = 5000, nchains = 1, setSeed = 11, progressBar = FALSE)

  ess <- as.numeric(coda::effectiveSize(coda::as.mcmc(out)))
  post_mean <- colMeans(out); post_var <- apply(out, 2, var)
  z <- (post_mean - ex$mean) / sqrt(ex$var / ess)         # Monte Carlo z-scores against the exact mean
  expect_true(all(ess > 200))
  expect_lt(max(abs(z)), 5)                                # fails by a wide margin if mu is ignored
  expect_lt(max(abs(post_var / ex$var - 1)), 0.35)         # variances agree too
}

test_that("sampler_RW_NN_GP targets the exact Gaussian posterior when the latent mean is a non-zero constant", {
  skip_on_cran(); skip_if_not_installed("nimble"); skip_if_not_installed("coda")
  check_exact_posterior(mean_as_node = FALSE)
})

test_that("sampler_RW_NN_GP targets the exact Gaussian posterior when the latent mean is a model node", {
  skip_on_cran(); skip_if_not_installed("nimble"); skip_if_not_installed("coda")
  check_exact_posterior(mean_as_node = TRUE)
})

test_that("sampler_RW_NN_GP stops with a clear message if the mean variable is not found", {
  skip_on_cran(); skip_if_not_installed("nimble")
  s <- nngp_test_setup(M = 12, k = 3, seed = 5)
  code <- nimble::nimbleCode({
    AD[1:N, 1:(k + 1)] <- computeAD(edist[1:N, 1:N], nid.dist[1:N, 1:(k + 1)], n.id[1:N, 1:k], 0.3, 1, k)
    omega[1:N] ~ dmnorm_NN_GP(mean.vec[1:N], AD[1:N, 1:(k + 1)], n.id[1:N, 1:k])
    for (i in 1:N) y[i] ~ dnorm(omega[i], sd = 1)
  })
  model <- nimble::nimbleModel(code, constants = list(N = 12, k = 3, mean.vec = rep(0, 12), edist = s$edist,
                                                      nid.dist = s$nid.dist, n.id = s$n.id),
                               data = list(y = rnorm(12)), inits = list(omega = rep(0, 12)))
  conf <- nimble::configureMCMC(model); conf$removeSamplers("omega")
  conf$addSampler(target = "omega[1]", type = "RW_NN_GP", control = list(AD = "AD", neighbors.id = s$n.id))
  expect_error(nimble::buildMCMC(conf), "no variable named 'mu'")
})

test_that("sampler_RW_NN_GP reproduces the generic RW chain when the latent mean is non-zero", {
  skip_on_cran(); skip_if_not_installed("nimble")
  s <- nngp_test_setup(M = 30, k = 5, seed = 3); M <- s$M; k <- s$k
  AD0 <- computeAD(s$edist, s$nid.dist, s$n.id, 0.3, 1, k)
  mu  <- seq(-2, 2, length.out = M)
  omega0 <- rmnorm_NN_GP(n = 1, mu = mu, AD = AD0, neighbors.id = s$n.id)
  y <- rpois(M, exp(1 + omega0))
  consts <- list(N = M, k = k, mu = mu, mu0 = 1, edist = s$edist, nid.dist = s$nid.dist, n.id = s$n.id,
                 dmin = min(s$edist[s$edist != 0]), dmax = max(s$edist))
  code <- nimble::nimbleCode({
    sigma2 ~ dinvgamma(3, 1)
    rho    ~ dunif(dmin / 3, dmax / 3)
    AD[1:N, 1:(k + 1)] <- computeAD(edist[1:N, 1:N], nid.dist[1:N, 1:(k + 1)], n.id[1:N, 1:k], rho, sigma2, k)
    omega[1:N] ~ dmnorm_NN_GP(mu[1:N], AD[1:N, 1:(k + 1)], n.id[1:N, 1:k])
    for (i in 1:N) { log(lambda[i]) <- mu0 + omega[i]; y[i] ~ dpois(lambda[i]) }
  })
  inits <- list(omega = omega0, rho = 0.2, sigma2 = 1)
  run_chain <- function(type) {
    model <- nimble::nimbleModel(code, constants = consts, data = list(y = y), inits = inits)
    conf <- nimble::configureMCMC(model, monitors = c("rho", "sigma2", "omega")); conf$removeSamplers("omega")
    for (i in 1:M) {
      if (type == "RW_NN_GP") conf$addSampler(target = paste0("omega[", i, "]"), type = "RW_NN_GP",
                                              control = list(AD = "AD", neighbors.id = s$n.id, mu = "mu"))
      else conf$addSampler(target = paste0("omega[", i, "]"), type = "RW")
    }
    mcmc <- nimble::buildMCMC(conf); cmod <- nimble::compileNimble(model)
    cmcmc <- nimble::compileNimble(mcmc, project = model)
    nimble::runMCMC(cmcmc, niter = 400, nburnin = 0, nchains = 1, inits = inits, setSeed = 123, progressBar = FALSE)
  }
  a <- run_chain("RW"); b <- run_chain("RW_NN_GP")
  expect_equal(b, a, tolerance = 1e-8)
})

test_that("sampler_RW_NN_GP finds the right node when the field name contains a digit", {
  skip_on_cran(); skip_if_not_installed("nimble")
  ## 'omega2[5]' used to be read as node 25 (all digits of the name were kept)
  check_exact_posterior(mean_as_node = FALSE, field = "omega2")
})

test_that("sampler_RW_NN_GP stops with a clear message if the target is not a single indexed node", {
  skip_on_cran(); skip_if_not_installed("nimble")
  s <- nngp_test_setup(); M <- s$M; k <- s$k
  code <- nimble::nimbleCode({
    AD[1:N, 1:(k + 1)] <- computeAD(edist[1:N, 1:N], nid.dist[1:N, 1:(k + 1)], n.id[1:N, 1:k], rho0, sigma20, k)
    omega[1:N] ~ dmnorm_NN_GP(mu[1:N], AD[1:N, 1:(k + 1)], n.id[1:N, 1:k])
    for (i in 1:N) y[i] ~ dnorm(omega[i], sd = 0.5)
  })
  consts <- list(N = M, k = k, edist = s$edist, nid.dist = s$nid.dist, n.id = s$n.id,
                 rho0 = 0.3, sigma20 = 1, mu = rep(0, M))
  model <- nimble::nimbleModel(code, constants = consts, data = list(y = rnorm(M)), inits = list(omega = rep(0, M)))
  conf <- nimble::configureMCMC(model); conf$removeSamplers("omega")
  conf$addSampler(target = "omega", type = "RW_NN_GP", control = list(AD = "AD", neighbors.id = s$n.id, mu = "mu"))
  expect_error(nimble::buildMCMC(conf), "single indexed node")
})

## neighbors.id must be the neighbor matrix itself; clear errors otherwise
nngp_config_with_control <- function(control) {
  s <- nngp_test_setup(); M <- s$M; k <- s$k
  code <- nimble::nimbleCode({
    AD[1:N, 1:(k + 1)] <- computeAD(edist[1:N, 1:N], nid.dist[1:N, 1:(k + 1)], n.id[1:N, 1:k], rho0, sigma20, k)
    omega[1:N] ~ dmnorm_NN_GP(mu[1:N], AD[1:N, 1:(k + 1)], n.id[1:N, 1:k])
    for (i in 1:N) y[i] ~ dnorm(omega[i], sd = 0.5)
  })
  consts <- list(N = M, k = k, edist = s$edist, nid.dist = s$nid.dist, n.id = s$n.id,
                 rho0 = 0.3, sigma20 = 1, mu = rep(0, M))
  model <- nimble::nimbleModel(code, constants = consts, data = list(y = rnorm(M)), inits = list(omega = rep(0, M)))
  conf <- nimble::configureMCMC(model); conf$removeSamplers("omega")
  conf$addSampler(target = "omega[5]", type = "RW_NN_GP", control = control)
  conf
}

test_that("sampler_RW_NN_GP stops with a clear message if neighbors.id is a name", {
  skip_on_cran(); skip_if_not_installed("nimble")
  conf <- nngp_config_with_control(list(AD = "AD", neighbors.id = "n.id", mu = "mu"))
  expect_error(nimble::buildMCMC(conf), "neighbor matrix itself")
})

test_that("sampler_RW_NN_GP stops with a clear message if neighbors.id is missing", {
  skip_on_cran(); skip_if_not_installed("nimble")
  conf <- nngp_config_with_control(list(AD = "AD", mu = "mu"))
  expect_error(nimble::buildMCMC(conf), "neighbors.id is required")
})

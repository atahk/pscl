## Checks on the C backends of ideal(). Seeds are fixed, so results are
## deterministic on a given platform.
##
## Sections 1-4 are quick and always run. Sections 5-6 compare long runs of the
## backends with "classic"; they are slow, so they are skipped unless the
## environment variable NOT_CRAN is "true" (devtools sets it):
##   NOT_CRAN=true R CMD check pscl_x.y.z.tar.gz
library(pscl)

## 1. PCG/ziggurat normal generator used by v5 and v6
N <- 2e6L
z <- .C(pscl:::C_pcg_norm_draws, N, 1L, out = double(N))$out
stopifnot(abs(mean(z)) < 5/sqrt(N),
          abs(mean(z^2) - 1) < 5*sqrt(2/N))
for (cut in c(0.5, 1, 2, 3, 3.5, 4)) {
  p <- 2*pnorm(-cut)
  stopifnot(abs(mean(abs(z) > cut) - p) < 5*sqrt(p*(1 - p)/N))
}

## 1b. probit log-likelihood used by v6, including extreme predictors
set.seed(1)
for (sc in c(0.1, 1, 5, 30, 1000)) for (M in c(1L, 7L, 8L, 500L)) {
  mu <- rnorm(M, sd = sc)
  s <- sample(c(-1, 0, 1), M, replace = TRUE, prob = c(.45, .1, .45))
  ll <- .C(pscl:::C_probit_loglik_test, M, s, mu, out = 0)$out
  ref <- sum(pnorm(s*mu, log.p = TRUE)[s != 0])
  stopifnot(abs(ll - ref) <= 1e-9*(M + abs(ref)))
}

## simulated roll calls, with missing votes
set.seed(314)
n <- 40; m <- 60
x <- as.vector(scale(rnorm(n)))
votes <- 1*(outer(x, rnorm(m, sd = 1.2)) - rep(rnorm(m, sd = .5), each = n) +
              rnorm(n*m) > 0)
votes[sample(n*m, 200)] <- NA
rc <- rollcall(votes)
run <- function(backend, ..., data = rc, maxiter = 600, burnin = 100, thin = 10,
                store.item = TRUE, seed = 1L) {
  capture.output(f <- ideal(data, maxiter = maxiter, burnin = burnin,
                            thin = thin, store.item = store.item, seed = seed,
                            .backend = backend, ...))
  f
}

## 1c. v6 is the default
capture.output(a <- ideal(rc, maxiter = 600, burnin = 100, thin = 10,
                          store.item = TRUE, seed = 1L))
b <- run("v6")
stopifnot(identical(a$x, b$x), identical(a$beta, b$beta))

## 2. v6 draws do not depend on the number of threads
for (d in 1:2) {
  a <- run("v6", d = d, n.threads = 1L)
  b <- run("v6", d = d, n.threads = 2L)
  stopifnot(identical(a$x, b$x), identical(a$beta, b$beta))
  a2 <- run("v6", d = d, n.threads = 1L, .augment = FALSE)
  b2 <- run("v6", d = d, n.threads = 2L, .augment = FALSE)
  stopifnot(identical(a2$x, b2$x), identical(a2$beta, b2$beta),
            !identical(a$x, a2$x))
}
## .augment = FALSE is ignored, with a warning, by other backends
a <- run("classic")
w <- tryCatch(run("classic", .augment = FALSE), warning = conditionMessage)
b <- suppressWarnings(run("classic", .augment = FALSE))
stopifnot(is.character(w), grepl("augment", w), identical(a$x, b$x))

## 2b. on Windows, chains run in parallel (in separate R processes) match
##     chains run one after another. Not run elsewhere: there the chains are
##     forked and share this script's file position with the main process, and
##     under valgrind that makes R read parts of the script twice.
if (.Platform$OS.type == "windows") for (bk in c("v6", "classic")) {
  a <- run(bk, n.chains = 2L, mc.cores = 1L)
  b <- run(bk, n.chains = 2L, mc.cores = 2L)
  for (i in 1:2)
    stopifnot(identical(a[[i]]$x, b[[i]]$x), identical(a[[i]]$beta, b[[i]]$beta))
}

## 3. every option path returns finite draws of the right shape
uv <- rep(c(TRUE, FALSE), c(30, 10))
for (opt in list(list(impute = TRUE), list(use.voter = uv), list(burnin = 0),
                 list(impute = TRUE, use.voter = uv), list(d = 3),
                 list(normalize = TRUE), list(store.item = FALSE))) {
  a <- do.call(run, c(list("classic"), opt))
  for (aug in c(TRUE, FALSE)) {
    b <- do.call(run, c(list("v6", .augment = aug), opt))
    stopifnot(identical(dimnames(a$x), dimnames(b$x)),
              identical(dimnames(a$beta), dimnames(b$beta)),
              all(is.finite(b$x)), all(is.finite(b$beta)))
  }
}

## 4. file output holds the same draws as in-memory output
tf <- tempfile(fileext = ".csv")
a <- run("v6")
invisible(run("v6", file = tf))
g <- as.matrix(read.csv(tf))
stopifnot(nrow(g) == dim(a$x)[1],
          max(abs(g[, 1 + 1:n] - a$x[, , 1])) < 1e-5,
          max(abs(g[, 1 + n + 1:(2*a$m)] - matrix(a$beta, nrow(g)))) < 1e-5)

## 4a. start values: "svd" recovers the latent trait when all items discriminate
##     in the same direction, and replaces "eigen" for more than 1,000 subjects
local({
  sv <- pscl:::x.startvalues
  set.seed(1)
  sim <- function(x, m) matrix(rbinom(length(x)*m, 1, pnorm(outer(x, runif(m, 0.5, 1.5)))), length(x))
  for (nm in list(c(200, 60), c(60, 200))) {     # n > m and n < m
    x <- rnorm(nm[1]); y <- sim(x, nm[2])
    stopifnot(cor(sv(y, 1, method = "svd"), x) > 0.9)
    y[sample(length(y), length(y)/2)] <- NA
    s <- sv(y, 2, method = "svd")
    stopifnot(cor(s[, 1], x) > 0.8, all.equal(apply(s, 2, sd), c(1, 1)))
  }
  y <- sim(rnorm(1001), 20)
  y[1, ] <- 1; y[2, ] <- NA; y[, 1] <- 1         # rows and a column with no information
  stopifnot(identical(sv(y, 1), sv(y, 1, method = "svd")), all(is.finite(sv(y, 1))))
  f <- ideal(rollcall(sim(rnorm(1500), 20)), maxiter = 100, burnin = 50, thin = 10, store.item = TRUE)
  stopifnot(all(is.finite(f$x)), all(is.finite(f$beta)))
  bad <- try(ideal(rollcall(y), startvals = "nonsense"), silent = TRUE)
  stopifnot(inherits(bad, "try-error"))
})

if (identical(Sys.getenv("NOT_CRAN"), "true")) {

  ## 5. v5 and v6 agree with classic on normalized posterior means and SDs
  ##    (classic and v6 also with impute = TRUE: imputing missing votes from the model
  ##    must leave the posterior unchanged)
  post <- function(backend, ...) {
    f <- run(backend, maxiter = 42000, burnin = 2000, thin = 20, ...)
    xs <- f$x[-1, , 1]; b <- f$beta[-1, , ]
    mx <- rowMeans(xs); s <- apply(xs, 1, sd)
    if (cor(colMeans(xs), x) < 0) s <- -s      # align polarity to the truth
    list(x = (xs - mx)/s, disc = b[, , 1]*s, diff = b[, , 2] - mx*b[, , 1])
  }
  ref <- post("classic")
  fits <- list("classic impute" = post("classic", impute = TRUE),
               v5 = post("v5"), v6 = post("v6"),
               "v6 impute" = post("v6", impute = TRUE),
               "v6 no aug" = post("v6", .augment = FALSE))
  for (bk in names(fits)) {
    new <- fits[[bk]]
    for (k in names(ref)) {
      s0 <- apply(ref[[k]], 2, sd)
      dm <- (colMeans(new[[k]]) - colMeans(ref[[k]]))/s0
      rs <- apply(new[[k]], 2, sd)/s0
      cat(sprintf("%-14s %-4s rms mean diff %.3f SD, median SD ratio %.3f\n",
                  bk, k, sqrt(mean(dm^2)), median(rs)))
      ## tolerances are several times the Monte Carlo error
      stopifnot(sqrt(mean(dm^2)) < 0.15, abs(median(rs) - 1) < 0.04)
    }
  }

  ## 6. d = 2: compare fitted linear predictors, which do not depend on
  ##    location, scale or rotation of the ideal points
  fitted2 <- function(backend, ..., maxiter = 22000, burnin = 2000) {
    f <- run(backend, d = 2, maxiter = maxiter, burnin = burnin, thin = 20, ...)
    t(sapply(2:dim(f$x)[1], function(r)
      f$x[r, , ] %*% t(f$beta[r, , 1:2]) - rep(f$beta[r, , 3], each = n)))
  }
  ref <- fitted2("classic")
  s0 <- apply(ref, 2, sd)
  for (aug in c(TRUE, FALSE)) {
    ## without augmentation, 2,000 iterations of burn-in are too few here
    new <- if (aug) fitted2("v6") else
      fitted2("v6", .augment = FALSE, maxiter = 110000, burnin = 10000)
    dm <- (colMeans(new) - colMeans(ref))/s0
    rs <- apply(new, 2, sd)/s0
    cat(sprintf("v6 (.augment = %s) d=2 fitted: rms mean diff %.3f SD, median SD ratio %.3f\n",
                aug, sqrt(mean(dm^2)), median(rs)))
    stopifnot(sqrt(mean(dm^2)) < 0.15, abs(median(rs) - 1) < 0.04)
  }

} else cat("NOT_CRAN is not \"true\": long comparisons with classic skipped\n")

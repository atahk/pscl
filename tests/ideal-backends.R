## Checks on the C backends of ideal(). Seeds are fixed, so results are
## deterministic on a given platform.
library(pscl)

## 1. PCG/ziggurat normal generator used by v5 and v6
N <- 2e6L
z <- .C("pcg_norm_draws", N, 1L, out = double(N), PACKAGE = "pscl")$out
stopifnot(abs(mean(z)) < 5/sqrt(N),
          abs(mean(z^2) - 1) < 5*sqrt(2/N))
for (cut in c(0.5, 1, 2, 3, 3.5, 4)) {
  p <- 2*pnorm(-cut)
  stopifnot(abs(mean(abs(z) > cut) - p) < 5*sqrt(p*(1 - p)/N))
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

## 2. v6 draws do not depend on the number of threads
for (d in 1:2) {
  a <- run("v6", d = d, n.threads = 1L)
  b <- run("v6", d = d, n.threads = 2L)
  stopifnot(identical(a$x, b$x), identical(a$beta, b$beta))
}

## 3. every option path returns finite draws of the right shape
uv <- rep(c(TRUE, FALSE), c(30, 10))
for (opt in list(list(impute = TRUE), list(use.voter = uv), list(burnin = 0),
                 list(impute = TRUE, use.voter = uv), list(d = 3),
                 list(normalize = TRUE), list(store.item = FALSE))) {
  a <- do.call(run, c(list("classic"), opt))
  b <- do.call(run, c(list("v6"), opt))
  stopifnot(identical(dimnames(a$x), dimnames(b$x)),
            identical(dimnames(a$beta), dimnames(b$beta)),
            all(is.finite(b$x)), all(is.finite(b$beta)))
}

## 4. file output holds the same draws as in-memory output
tf <- tempfile(fileext = ".csv")
a <- run("v6")
invisible(run("v6", file = tf))
g <- as.matrix(read.csv(tf))
stopifnot(nrow(g) == dim(a$x)[1],
          max(abs(g[, 1 + 1:n] - a$x[, , 1])) < 1e-5,
          max(abs(g[, 1 + n + 1:(2*a$m)] - matrix(a$beta, nrow(g)))) < 1e-5)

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
             "v6 impute" = post("v6", impute = TRUE))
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

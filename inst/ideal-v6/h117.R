## Long runs of classic and v6 on the 117th House, for vignette("ideal-v6", package = "pscl"),
## which takes its 117th House results for classic from here (h117.rds).
##   Rscript h117.R chain   <outdir> <backend> <d> <chain> H117_votes.ord
##   Rscript h117.R collect <outdir>
## Results use chains 1..8 of classic and 1..4 of v6, for d = 1, 2. They are independent and can
## run at the same time; a classic chain takes over an hour. "collect" writes <outdir>/h117.rds. The votes are at
##   https://voteview.com/static/data/out/votes/H117_votes.ord
## Requires the coda package.
suppressPackageStartupMessages(library(pscl))
a <- commandArgs(TRUE); out <- a[2]
quiet <- function(e) { capture.output(v <- suppressWarnings(e)); v }

## Same columns as in results.rds. Effective draws are per 10,000 iterations.
summarize <- function(C) {
  ess <- agree <- rhat <- NULL
  for (d in 1:2) for (w in c("x", "disc", "fitted")) {
    G <- lapply(c(classic = "classic", v6 = "v6"), function(b) Filter(function(z) z$backend == b && z$d == d, C))
    M <- lapply(G, sapply, function(z) z$mean[[w]]); V <- lapply(G, sapply, function(z) z$var[[w]])
    s <- lapply(V, function(v) sqrt(rowMeans(v)))
    for (b in names(G)) {
      e <- rowMeans(sapply(G[[b]], function(z) z$ess[[w]]*1e4/(z$iters[1] - z$iters[2])))
      ess <- rbind(ess, data.frame(data = "H117", d = d, backend = b, what = w, chains = length(G[[b]]),
        median = median(e), low = quantile(e, .1, names = FALSE), min = min(e)))
      rh <- sqrt(1 + apply(M[[b]], 1, var)/s[[b]]^2)
      rhat <- rbind(rhat, data.frame(data = "H117", d = d, backend = b, what = w, median = median(rh), max = max(rh)))
    }
    dm <- (rowMeans(M$v6) - rowMeans(M$classic))/s$v6
    agree <- rbind(agree, data.frame(data = "H117", d = d, what = w, rms = sqrt(mean(dm^2)), max = max(abs(dm)),
      sd.ratio = median(s$v6/s$classic)))
  }
  runs <- do.call(rbind, lapply(C, function(z) data.frame(backend = z$backend, d = z$d, chain = z$chain, maxiter = z$iters[1],
    burnin = z$iters[2], thin = z$iters[3], hours = z$elapsed/3600)))
  list(ess = ess, agree = agree, rhat = rhat, runs = runs, R = R.version.string)
}

if (a[1] == "chain") {
  bk <- a[3]; d <- as.integer(a[4]); k <- as.integer(a[5])
  rc <- quiet(readKH(a[6], desc = "117th U.S. House"))
  ## common reference for sign or rotation: a short v6 run, the same for every chain
  g <- quiet(ideal(rc, d = d, maxiter = 3000, burnin = 1000,
                   thin = 10, store.item = FALSE, seed = 1))
  x <- scale(matrix(g$xbar, ncol = d), scale = FALSE); ref <- svd(x)$u*sqrt(nrow(x))
  ## dispersed starts: the default start values plus noise
  v <- convertCodes(dropRollCall(rc, list(codes = "notInLegis", lop = 0))); n <- nrow(v); m <- ncol(v)
  xs <- pscl:::x.startvalues(v, d); bs <- suppressWarnings(pscl:::b.startvalues(v, xs, d))
  bs <- pmax(-10, pmin(10, bs))
  set.seed(10000*d + k)
  sv <- list(x = xs + rnorm(n*d, 0, 0.5), b = matrix(bs, m, d + 1) + rnorm(m*(d + 1), 0, 3))
  L <- if (bk == "classic") c(350000, 50000, 100) else c(45000, 5000, 10)   # maxiter, burnin, thin
  tm <- system.time(f <- quiet(ideal(rc, d = d, maxiter = L[1], burnin = L[2], thin = L[3], store.item = TRUE,
                                     startvals = sv, seed = 100*k + d + 50*(bk == "v6"), .backend = bk)))[["elapsed"]]
  stopifnot(f$n == n, f$m == m)
  K <- dim(f$x)[1] - 1L; X <- f$x[-1, , , drop = FALSE]; B <- f$beta[-1, , , drop = FALSE]
  names <- list(legis = dimnames(f$x)[[2]], votes = dimnames(f$beta)[[2]]); rm(f)
  ## identified quantities, as in inst/ideal-v6/benchmark.R
  set.seed(1); ci <- sample(n, 400, TRUE); cj <- sample(m, 400, TRUE)
  D <- B[, , 1:d, drop = FALSE]; mu <- matrix(0, K, 400); corr <- numeric(K)
  for (r in 1:K) {
    x <- matrix(X[r, , ], ncol = d); b <- matrix(B[r, , ], ncol = d + 1)
    s <- svd(sweep(x, 2, colMeans(x))); u <- s$u*sqrt(n); q <- svd(crossprod(u, ref)); Q <- q$u %*% t(q$v)
    if (d == 1) corr[r] <- cor(x, ref)                    # before alignment: shows any reflection
    X[r, , ] <- u %*% Q; D[r, , ] <- b[, 1:d, drop = FALSE] %*% s$v %*% diag(s$d/sqrt(n), d) %*% Q
    mu[r, ] <- rowSums(x[ci, , drop = FALSE]*b[cj, 1:d, drop = FALSE]) - b[cj, d + 1]
  }
  p <- list(x = matrix(X, K), disc = matrix(D, K), fitted = mu)
  saveRDS(list(backend = bk, d = d, chain = k, iters = L, elapsed = tm, names = names, polarity = range(corr),
    flips = sum(diff(sign(corr)) != 0), mean = lapply(p, colMeans), var = lapply(p, function(M) apply(M, 2, var)),
    ess = lapply(p, function(M) unname(coda::effectiveSize(M)))),
    file.path(out, sprintf("h117-%s-%d-%02d.rds", bk, d, k)))
} else {
  C <- lapply(list.files(out, "^h117-.*-[0-9]+\\.rds$", full.names = TRUE), readRDS)
  saveRDS(summarize(C), file.path(out, "h117.rds"), version = 2)
}

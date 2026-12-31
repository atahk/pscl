## Effective draws per second: pscl::ideal() (classic, v6) against Stan (NUTS).
##   Rscript run.R <outdir> <data> <d> <method> <rep> [H117_votes.ord] [iterations]
## method = classic, v6, stan, stanlogit.
## With MODE=cost in the environment, a short run measures the time per iteration (per gradient for Stan)
## and saves cost-*.rds. Run these ONE AT A TIME on an idle machine. The full runs, which save res-*.rds, may then
## run at the same time as each other: collect.R replaces their times by work done x cost on the idle machine.
## MODE=check is a full run on an idle machine, saved as chk-*.rds, to compare with times calculated that way.
## Every method: same votes, same priors, 4 chains run at the same time with one
## core each, and the same four start values (pscl's: chain 1 at the eigen start,
## the rest with N(0,1) noise added). Set CMDSTAN to choose a CmdStan.
## PSCL_LIB = library holding the pscl to test (needs the v6 backend).
if (nzchar(Sys.getenv("PSCL_LIB"))) .libPaths(c(Sys.getenv("PSCL_LIB"), .libPaths()))
suppressPackageStartupMessages(library(pscl)); stopifnot("v6" %in% eval(formals(ideal)$.backend))
a <- commandArgs(TRUE); out <- a[1]; nm <- a[2]; d <- as.integer(a[3]); how <- a[4]; rep <- as.integer(a[5])
h117 <- grep("\\.ord$", a, value = TRUE); here <- dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))
quiet <- function(expr) { capture.output(v <- suppressWarnings(expr)); v }
mode <- Sys.getenv("MODE", "res"); if (mode == "check") mode <- "chk"
C <- 4L
e <- new.env(); if (nm != "H117") data(list = nm, package = "pscl", envir = e)
rc <- switch(nm, sc9497 = rollcall(e$sc9497$votes, legis.names = rownames(e$sc9497$votes)),
             s109 = e$s109, H117 = quiet(readKH(h117, desc = "117th U.S. House")))
v <- unname(quiet(pscl:::convertCodes(dropRollCall(rc, list(codes = "notInLegis", lop = 0)), rc$codes)))
n <- nrow(v); m <- ncol(v)

## start values
x0 <- quiet(pscl:::x.startvalues(v, d = d)); b0 <- quiet(pscl:::b.startvalues(v, x0, d = d))
b0 <- pmax(pmin(as.matrix(b0), 10), -10); x0 <- as.matrix(x0)
set.seed(1000*rep + d)
st <- lapply(1:C, function(k) list(x = matrix(x0 + (k > 1)*rnorm(n*d), n), b = matrix(b0 + (k > 1)*rnorm(m*(d + 1)), m)))

## Phi(s*mu) underflows to 0 below about -37, which Stan rejects as a start value, so
## where a noisy start predicts an observed vote worse than -30, shrink its items (for every method)
worst <- function(s) min(((2*v - 1)*(tcrossprod(s$x, s$b[, 1:d, drop = FALSE]) - rep(s$b[, d + 1], each = n))), na.rm = TRUE)
w0 <- sapply(st, worst); st <- lapply(st, function(s) { w <- worst(s); if (w < -30) s$b <- s$b*30/-w; s })
cat("start values: worst s*mu | ", round(w0, 1), "\n")

## burn-in / kept iterations per chain, thinning
L <- list(sc9497 = list(classic = c(10000, 200000, 10), v6 = c(5000, 50000, 2), stan = c(1000, 1000, 1)),
          s109   = list(classic = c(2000, 60000, 10),   v6 = c(2000, 20000, 2), stan = c(1000, 1000, 1)),
          H117   = list(classic = c(50000, 300000, 100),   v6 = c(2000, 10000, 2), stan = c(1000, 1000, 1)))[[nm]][[sub("logit", "", how)]]
## reference loop: a slow machine shows up as a larger value before or after
probe <- function() min(replicate(5, { s <- 0; t0 <- proc.time()[["elapsed"]]; for (i in 1:5e6) s <- s + i; proc.time()[["elapsed"]] - t0 }))
load0 <- system("uptime", intern = TRUE); p0 <- probe(); div <- grads <- NA
timed <- function(k, maxiter, burnin) {
  t0 <- proc.time()[["elapsed"]]
  f <- quiet(ideal(rc, d = d, maxiter = maxiter, burnin = burnin, thin = L[3], store.item = TRUE,
                   startvals = st[[k]], seed = 100*rep + k, .backend = how, n.threads = 1L))
  list(f = f, t = proc.time()[["elapsed"]] - t0)
}
saveCost <- function(unit, setup) {        # seconds, for the slowest of the four chains
  saveRDS(list(data = nm, d = d, method = how, rep = rep, unit = unit, setup = setup, probe = c(p0, probe()),
               load = c(load0, system("uptime", intern = TRUE))), file.path(out, sprintf("cost-%s-%d-%s-%d.rds", nm, d, how, rep)))
  cat(nm, "d", d, how, "ms per", if (grepl("stan", how)) "gradient" else "iteration", signif(1e3*unit, 4), "set-up", signif(setup, 2), "s\n"); quit("no")
}
if (mode == "cost" && how %in% c("classic", "v6")) {
  K <- c(sc9497 = 100000, s109 = 8000, H117 = 1600)[[nm]]*c(1/8, 1)
  if (nm == "sc9497") K <- c(10000, 100000)
  tt <- sapply(K, function(k) unlist(parallel::mclapply(1:C, function(j) timed(j, k, k/2)$t, mc.cores = C, mc.preschedule = FALSE)))
  u <- max((tt[, 2] - tt[, 1])/diff(K)); saveCost(u, max(0, max(tt[, 1]) - K[1]*u))
}
if (how %in% c("classic", "v6")) {
  r <- parallel::mclapply(1:C, function(k) {
    z <- timed(k, sum(L[1:2]), L[1]); f <- z$f; t <- z$t
    i <- (dim(f$x)[1] - L[2]/L[3] + 1):dim(f$x)[1]
    list(x = unname(f$x[i, , , drop = FALSE]), b = unname(f$beta[i, , , drop = FALSE]), t = t)
  }, mc.cores = C, mc.preschedule = FALSE)
  X <- lapply(r, `[[`, "x"); B <- lapply(r, `[[`, "b")
  tot <- sapply(r, `[[`, "t")          # the whole ideal() call, split by iterations
  time <- cbind(warmup = tot*L[1]/sum(L[1:2]), sampling = tot*L[2]/sum(L[1:2]))
} else {
  library(cmdstanr); if (nzchar(Sys.getenv("CMDSTAN"))) quiet(set_cmdstan_path(Sys.getenv("CMDSTAN")))
  mod <- cmdstan_model(file.path(here, if (how == "stan") "ideal_probit.stan" else "ideal_logit.stan"), dir = out, quiet = TRUE,
                       stanc_options = list("O1"))
  i <- which(!is.na(v)); depth <- 10
  ## cost per gradient: shorter runs, with short trajectories for the House
  if (mode == "cost") { L <- list(sc9497 = c(1000, 1000, 1), s109 = c(150, 150, 1), H117 = c(30, 30, 1))[[nm]]; if (nm == "H117") depth <- 6 }
  fit <- mod$sample(data = list(N = n, M = m, D = d, K = length(i), idx = i, s = 2*v[i] - 1, y = as.integer(v[i])),
                    init = lapply(st, function(s) list(x = s$x, b = t(s$b[, 1:d, drop = FALSE]), a = s$b[, d + 1])),
                    chains = C, parallel_chains = C, seed = 100*rep + d, iter_warmup = L[1], iter_sampling = L[2], refresh = 500,
                    max_treedepth = depth)
  stopifnot("a Stan chain failed" = all(fit$return_codes() == 0))
  time <- as.matrix(fit$time()$chains[, c("warmup", "sampling")])   # CmdStan's own timers: no compiling or file reading
  sdg <- fit$sampler_diagnostics(); div <- sum(sdg[, , "divergent__"]); grads <- apply(sdg[, , "n_leapfrog__"], 2, sum)
  if (mode == "cost") saveCost(max(time[, "sampling"]/grads), 0)
  cat("max treedepth hit:", mean(sdg[, , "treedepth__"] >= 10), "\n")
  dr <- unclass(fit$draws(c("x", "b", "a")))
  nx <- n*d; X <- lapply(1:C, function(k) array(dr[, k, 1:nx], c(L[2], n, d)))
  B <- lapply(1:C, function(k) { bb <- aperm(array(dr[, k, nx + 1:(m*d)], c(L[2], d, m)), c(1, 3, 2))
    array(c(bb, dr[, k, nx + m*d + 1:m]), c(L[2], m, d + 1)) })
  rm(dr)
}

p1 <- probe()

## Reduce draws to what the likelihood identifies: ideal points centred with identity
## covariance and rotated to one reference, discriminations and difficulties to match, linear predictors.
rf <- file.path(out, sprintf("ref-%s-%d.rds", nm, d))
if (!file.exists(rf)) {
  f <- quiet(ideal(rc, d = d, maxiter = 3000, burnin = 1000, thin = 10, seed = 1, .backend = "v6"))
  tmp <- tempfile(tmpdir = out); saveRDS(svd(scale(matrix(f$xbar, ncol = d), scale = FALSE))$u*sqrt(n), tmp); invisible(file.rename(tmp, rf))
}
ref <- readRDS(rf); set.seed(1); ci <- sample(n, 400, TRUE); cj <- sample(m, 400, TRUE)
id <- function(X, B) {
  D <- B[, , 1:d, drop = FALSE]; Z <- X; mu <- matrix(0, dim(X)[1], 400); A <- matrix(0, dim(X)[1], m)
  for (r in seq_len(dim(X)[1])) {
    x <- matrix(X[r, , ], ncol = d); b <- matrix(B[r, , ], ncol = d + 1)
    s <- svd(sweep(x, 2, colMeans(x))); u <- s$u*sqrt(n); q <- svd(crossprod(u, ref)); Q <- q$u %*% t(q$v)
    Z[r, , ] <- u %*% Q; D[r, , ] <- b[, 1:d, drop = FALSE] %*% s$v %*% diag(s$d/sqrt(n), d) %*% Q
    A[r, ] <- b[, d + 1] - b[, 1:d, drop = FALSE] %*% colMeans(x)
    mu[r, ] <- rowSums(x[ci, , drop = FALSE]*b[cj, 1:d, drop = FALSE]) - b[cj, d + 1]
  }
  R <- dim(X)[1]; list(x = matrix(Z, R), disc = matrix(D, R), diff = A, fitted = mu)
}
P <- parallel::mclapply(1:C, function(k) id(X[[k]], B[[k]]), mc.cores = C)
stats <- lapply(c(x = "x", disc = "disc", diff = "diff", fitted = "fitted"), function(w) {
  M <- lapply(P, `[[`, w)
  s <- parallel::mclapply(seq_len(ncol(M[[1]])), function(j) { z <- sapply(M, function(q) q[, j])
    c(mean = mean(z), sd = sd(z), bulk = posterior::ess_bulk(z), tail = posterior::ess_tail(z), rhat = posterior::rhat(z)) }, mc.cores = 8)
  as.data.frame(do.call(rbind, s))
})
res <- list(data = nm, d = d, method = how, rep = rep, n = n, m = m, L = L, time = time, grads = grads, div = div,
            stats = stats, probe = c(p0, p1), load = c(load0, system("uptime", intern = TRUE)))
saveRDS(res, file.path(out, sprintf("%s-%s-%d-%s-%d.rds", mode, nm, d, how, rep)))
ts <- max(time[, "sampling"])
cat(nm, "d", d, how, "rep", rep, "| warmup", round(max(time[, 1]), 1), "s, sampling", round(ts, 1), "s | divergent", div,
    "| ms/grad", signif(1e3*mean(time[, 2]/grads), 3), "| grads/iter", round(mean(grads)/L[2]), "| probe", p0, p1, "\n")
for (w in names(stats)) with(stats[[w]], cat(sprintf("  %-7s bulk ESS median %.0f min %.0f | per s median %.1f min %.1f | max rhat %.3f\n",
    w, median(bulk), min(bulk), median(bulk)/ts, min(bulk)/ts, max(rhat))))

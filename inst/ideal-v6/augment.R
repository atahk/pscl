## Generates augment.rds: ideal(.augment = FALSE) against the default sampler, for
## vignette("ideal-v6", package = "pscl").
##
##   Rscript augment.R timing  <work>
##   Rscript augment.R jobs    <work>
##   Rscript augment.R chain   <work> <cell> <rep> <chain> <sampler>
##   Rscript augment.R collect <work>
##
## Run "timing" alone on an otherwise idle machine. "jobs" lists the arguments of the
## 560 "chain" jobs, largest first; they are independent and may run at the same time:
##   Rscript augment.R jobs work | xargs -P 8 -L 1 Rscript augment.R chain work
## "collect" then writes <work>/augment.rds. The package does not include the votes
## of the Houses. Put H115_votes.ord, H116_votes.ord and H117_votes.ord, from
##   https://voteview.com/static/data/out/votes/
## in <work> first. With QUICK=1 in the environment, only a few small cases are
## run, briefly, as a check. Requires the coda package.
##
## The stored results were made just before .augment was added to ideal(), with a
## development version that gives the same draws and that recorded the time of each
## iteration in C. Here, time per iteration is the difference between a
## long and a short run.

a <- commandArgs(TRUE); job <- a[1]; work <- a[2]
suppressPackageStartupMessages(library(pscl))
quick <- nzchar(Sys.getenv("QUICK"))

cells <- rbind(
  expand.grid(data = "sim", n = c(10, 50, 100, 200, 450), m = c(100, 300, 1000),
              votes = c("moderate", "high"), d = 1:2, stringsAsFactors = FALSE),
  expand.grid(data = c("sc9497", "s109", "H115", "H116", "H117"), n = NA, m = NA,
              votes = "real", d = 1:2, stringsAsFactors = FALSE))
cells$id <- seq_len(nrow(cells))
if (quick) cells <- cells[(cells$data == "sim" & cells$n %in% c(10, 100) & cells$m == 100) |
                            cells$data == "sc9497", ]

## Simulated votes. "high": two parties and strong discrimination, so that most
## votes are predictable. Unanimous roll calls are redrawn.
simulate <- function(n, m, votes, d, seed) {
  set.seed(seed); hi <- votes == "high"; s <- if (hi) 4 else 1
  x <- matrix(rnorm(n*d), n)
  if (hi) x[, 1] <- rep(c(-1, 1), length.out = n)*0.95 + rnorm(n, 0, 0.3)
  Y <- matrix(0L, n, 0)
  while (ncol(Y) < m) {
    b <- matrix(rnorm(m*d, 0, s), m); if (d > 1) b[, 2] <- b[, 2]/2
    eta <- x %*% t(b) - rep(rnorm(m, 0, 0.6*s), each = n)
    y <- matrix(as.integer(eta + rnorm(n*m) > 0), n)
    Y <- cbind(Y, y[, colSums(y) > 0 & colSums(y) < n, drop = FALSE])
  }
  rollcall(Y[, 1:m], legis.names = paste0("L", 1:n), vote.names = paste0("V", 1:m))
}
getData <- function(cl, rep) {
  if (cl$data == "sim") return(simulate(cl$n, cl$m, cl$votes, cl$d, 1000*cl$id + rep))
  e <- new.env()
  if (cl$data == "sc9497") { data("sc9497", package = "pscl", envir = e)
    rollcall(e$sc9497$votes, legis.names = rownames(e$sc9497$votes))
  } else if (cl$data == "s109") { data("s109", package = "pscl", envir = e); e$s109
  } else {
    rc <- NULL
    capture.output(rc <- suppressWarnings(readKH(file.path(work, paste0(cl$data, "_votes.ord")),
                                                 desc = cl$data)))
    rc
  }
}
fit <- function(rc, d, sampler, maxiter, burnin, thin, seed, threads = 1) {
  f <- NULL
  capture.output(f <- suppressWarnings(ideal(rc, d = d, maxiter = maxiter, burnin = burnin,
    thin = thin, store.item = TRUE, seed = seed, n.threads = threads,
    .augment = sampler == "default")))
  f
}
save1 <- function(z, f) { t <- paste0(f, ".tmp"); saveRDS(z, t); invisible(file.rename(t, f)) }
sysctl <- function(k) tryCatch(suppressWarnings(system2("sysctl", c("-n", k), stdout = TRUE, stderr = FALSE))[1],
                               error = function(e) NA)
cores <- suppressWarnings(as.integer(sysctl("hw.perflevel0.physicalcpu")))
if (is.na(cores)) cores <- max(1L, parallel::detectCores(FALSE))

if (job == "jobs") {
  J <- merge(cells, expand.grid(rep = 1:2, chain = 1:2, sampler = c("default", "noaug"),
                                stringsAsFactors = FALSE))
  size <- ifelse(J$data == "sim", J$n*J$m, c(sc9497 = 2e3, s109 = 6e4, H115 = 5e5, H116 = 4.3e5, H117 = 4.4e5)[J$data])
  J <- J[order(-size), ]
  cat(paste(J$id, J$rep, J$chain, J$sampler), sep = "\n")

} else if (job == "timing") {
  ## Samplers are interleaved, in four passes
  threads <- unique(pmin(c(1, 4, 8), cores)); if (quick) threads <- threads[1:min(2, length(threads))]
  res <- NULL
  for (pass in 1:4) for (r in seq_len(nrow(cells))) {
    cl <- cells[r, ]; rc <- getData(cl, 1)
    ms0 <- 0.02 + 2.2e-5*prod(dim(rc$votes))
    for (th in threads) for (s in if (pass %% 2) c("default", "noaug") else c("noaug", "default")) {
      K <- round(min(15000, max(40, 400/ms0*sqrt(th))))
      el <- function(iter) system.time(f <<- fit(rc, cl$d, s, iter, 20, 1, 1, th))[["elapsed"]]
      f <- NULL; short <- el(40); long <- el(40 + K)
      res <- rbind(res, data.frame(id = cl$id, threads = th, sampler = s, pass = pass,
                                   ms = 1000*(long - short)/K, n = f$n, m = f$m))
    }
    if (r %% 10 == 0) cat(format(Sys.time(), "%H:%M:%S"), "timing pass", pass, "cell", r, "of", nrow(cells), "\n")
  }
  save1(res, file.path(work, "timing.rds"))

} else if (job == "chain") {
  id <- as.integer(a[3]); rep <- as.integer(a[4]); ch <- as.integer(a[5]); s <- a[6]
  out <- file.path(work, "chains", sprintf("%03d-%d-%d-%s.rds", id, rep, ch, s))
  if (file.exists(out)) quit("no")
  dir.create(dirname(out), showWarnings = FALSE)
  cl <- cells[cells$id == id, ]; d <- cl$d; thin <- 2
  rc <- getData(cl, rep)
  burn <- if (quick) 300 else 2000; K <- if (quick) 1000 else 10000
  f <- fit(rc, d, s, burn + K, burn, thin, 7919*rep + 101*ch + (s == "default"))
  X <- f$x[-1, , , drop = FALSE]; B <- f$beta[-1, , , drop = FALSE]; n <- f$n; m <- f$m; rm(f)
  T <- dim(X)[1]
  set.seed(1); ii <- sample(n, 300, TRUE); jj <- sample(m, 300, TRUE)
  eta <- -B[, jj, d + 1]; for (k in 1:d) eta <- eta + X[, ii, k]*B[, jj, k]
  ## Predictability: mean fitted probability of the votes cast, at the posterior mean
  mx <- 0; keep <- round(seq(1, T, length.out = 50))
  for (t in keep) mx <- mx + tcrossprod(matrix(X[t, , ], n), matrix(B[t, , 1:d], m)) - rep(B[t, , d + 1], each = n)
  p <- pnorm(mx/50); pred <- mean(pmax(p, 1 - p))
  if (d == 1) {
    x <- X[, , 1]; x <- x - rowMeans(x); sdx <- sqrt(rowSums(x^2)/(n - 1)); x <- x/sdx
    sg <- sign(drop(x %*% x[T, ])); Q <- list(ideal = x*sg, disc = B[, , 1]*sdx*sg)
  } else {                                 # identity covariance, then Procrustes
    Bd <- B[, , 1:d, drop = FALSE]
    for (t in 1:T) { x <- scale(X[t, , ], scale = FALSE); L <- chol(cov(x))
      X[t, , ] <- x %*% solve(L); Bd[t, , ] <- Bd[t, , ] %*% t(L) }
    ref <- X[T, , ]
    for (pass in 1:2) {
      for (t in 1:T) { u <- svd(crossprod(X[t, , ], ref)); R <- u$u %*% t(u$v)
        X[t, , ] <- X[t, , ] %*% R; Bd[t, , ] <- Bd[t, , ] %*% R }
      ref <- apply(X, 2:3, mean) }
    Q <- list(ideal = matrix(X, T), disc = matrix(Bd, T))
  }
  Q$linpred <- eta
  half <- list(1:(T %/% 2), (T %/% 2 + 1):T)
  save1(list(id = id, rep = rep, chain = ch, sampler = s, n = n, m = m, pred = pred, T = T,
    ess = lapply(Q, function(z) unname(coda::effectiveSize(z))/(T*thin)),      # per iteration
    half.mean = sapply(half, function(h) colMeans(eta[h, ])),
    half.var = sapply(half, function(h) apply(eta[h, ], 2, var))), out)

} else if (job == "collect") {
  fl <- list.files(file.path(work, "chains"), "\\.rds$", full.names = TRUE)
  R <- lapply(fl, readRDS); tm <- readRDS(file.path(work, "timing.rds"))
  ms <- aggregate(ms ~ id + threads + sampler, tm, median)
  p10 <- function(z) unname(quantile(z, 0.1))
  E <- do.call(rbind, lapply(R, function(z) data.frame(z[c("id", "rep", "chain", "sampler", "n", "m", "pred")],
    ideal = p10(z$ess$ideal), disc = p10(z$ess$disc), linpred = p10(z$ess$linpred))))
  E$slowest <- pmin(E$ideal, E$disc)
  rhat <- function(M, V, N) sqrt(((N - 1)/N*rowMeans(V) + apply(M, 1, var))/rowMeans(V))
  chk <- do.call(rbind, lapply(split(R, sapply(R, function(z) paste(z$id, z$rep))), function(z) {
    g <- function(s) { u <- z[sapply(z, `[[`, "sampler") == s]
      list(M = do.call(cbind, lapply(u, `[[`, "half.mean")), V = do.call(cbind, lapply(u, `[[`, "half.var")),
           ess = rowSums(sapply(u, function(w) w$ess$linpred*w$T*2))) }
    v <- g("default"); h <- g("noaug"); N <- z[[1]]$T %/% 2
    zz <- (rowMeans(v$M) - rowMeans(h$M))/sqrt(rowMeans(v$V)/v$ess + rowMeans(h$V)/h$ess)
    data.frame(id = z[[1]]$id, rep = z[[1]]$rep, rmsz = sqrt(mean(zz^2)),
               rhat.default = max(rhat(v$M, v$V, N)), rhat.noaug = max(rhat(h$M, h$V, N))) }))
  ## .augment = FALSE relative to the default: ratios of effective draws per second
  ## (10th percentiles); slowest = the lower of ideal points and discriminations
  what <- c("ideal", "disc", "linpred", "slowest")
  L <- E; L[what] <- log(L[what]); G <- aggregate(L[what], L[c("id", "rep", "sampler")], mean)
  v <- G[G$sampler == "default", ]; h <- G[G$sampler == "noaug", ]
  W <- merge(v, h, by = c("id", "rep"), suffixes = c(".v", ".h"))
  S <- NULL
  for (th in unique(ms$threads)) for (id in unique(W$id)) {
    w <- W[W$id == id, ]; t <- ms[ms$id == id & ms$threads == th, ]
    tv <- t$ms[t$sampler == "default"]; thh <- t$ms[t$sampler == "noaug"]; e <- E[E$id == id, ]
    S <- rbind(S, data.frame(cells[cells$id == id, c("id", "data", "votes", "d")], n = e$n[1], m = e$m[1],
      pred = mean(e$pred), threads = th, ms.default = tv, ms.noaug = thh, time.ratio = tv/thh,
      setNames(lapply(what, function(q) exp(mean(w[[paste0(q, ".h")]] - w[[paste0(q, ".v")]]))*tv/thh), what),
      slowest.rep1 = exp(w$slowest.h - w$slowest.v)[1]*tv/thh, slowest.rep2 = exp(w$slowest.h - w$slowest.v)[2]*tv/thh))
  }
  S <- S[order(S$threads, S$data != "sim", S$d, S$votes, S$n, S$m), ]
  host <- list(cpu = sysctl("machdep.cpu.brand_string"), model = sysctl("hw.model"), performance.cores = cores,
               R = R.version.string, finished = Sys.time(), quick = quick)
  rownames(S) <- NULL
  saveRDS(list(summary = S, check = chk, host = host), file.path(work, "augment.rds"))
}

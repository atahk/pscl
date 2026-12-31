## Generates the stored results used by vignette("ideal-v6", package = "pscl").
##
##   Rscript benchmark.R timing  <outdir> [H117_votes.ord]
##   Rscript benchmark.R options <outdir> <option name>
##   Rscript benchmark.R chain   <outdir> <data> <d> <backend> <chain> [H117_votes.ord]
##   Rscript benchmark.R start   <outdir> <kind> <d> <chain> H117_votes.ord
##   Rscript benchmark.R collect <outdir> [H117_votes.ord]
##
## Run "timing" alone on an otherwise idle machine. The "chain" jobs (each
## combination of data = sc9497, s109, H117; d = 1, 2; backend = classic, v6;
## chain = 1..4) and the "options" jobs are independent and may run at the same
## time. So are the "start" jobs, which test for convergence on the 117th House
## (kind = cold, chain = 1, 2: classic from its default start, no burn-in;
## warm, chain = 1..4: classic from a v6 draw; rand, chain = 1, 2: v6 from
## random ideal points; each for d = 1, 2). "collect" then writes <outdir>/results.rds. The package does not
## include the 117th House, which is available from
##   https://voteview.com/static/data/out/votes/H117_votes.ord
## and is omitted if no file is given. Requires the coda package.

if (nzchar(Sys.getenv("PSCL_LIB"))) .libPaths(c(Sys.getenv("PSCL_LIB"), .libPaths()))
suppressPackageStartupMessages(library(pscl))
args <- commandArgs(TRUE)
mode <- args[1]; out <- args[2]
h117 <- grep("\\.ord$", args, value = TRUE)
quiet <- function(expr) { capture.output(v <- suppressWarnings(expr)); v }

getData <- function(name) {
  e <- new.env()
  switch(name,
    sc9497 = { data("sc9497", package = "pscl", envir = e)
               rollcall(e$sc9497$votes, legis.names = rownames(e$sc9497$votes)) },
    s109   = { data("s109", package = "pscl", envir = e); e$s109 },
    H117   = quiet(readKH(h117, desc = "117th U.S. House")))
}

## ---------------------------------------------------------------- timing
## Time per iteration is the difference between a long and a short run, so
## set-up is excluded. Conditions are interleaved. A computer in ordinary use can
## slow down for minutes at a time, so a fixed loop is timed before and after
## each measurement, which is repeated unless the loop ran at full speed (within
## 15% of its best) both times. The median of the accepted repeats is reported.
probe <- function() {
  s <- 0; t0 <- proc.time()[["elapsed"]]
  for (i in 1:5e6) s <- s + i
  proc.time()[["elapsed"]] - t0
}
timing <- function(reps = 5) {
  best <- min(replicate(30, probe())); rejected <- 0L
  full <- function() min(probe(), probe()) <= 1.15*best
  guarded <- function(f) repeat {
    while (!full()) Sys.sleep(1)
    v <- f()
    if (full()) return(v)
    rejected <<- rejected + 1L
  }
  len <- list(sc9497 = c(200, 20200), s109 = c(100, 1600), H117 = c(50, 350))
  if (!length(h117)) len$H117 <- NULL
  load0 <- system("uptime", intern = TRUE)
  res <- NULL
  for (nm in names(len)) {
    rc <- getData(nm); N <- len[[nm]]
    grid <- expand.grid(threads = c(0, 1, 2, 4, 8), d = 1:2)   # 0 = classic
    sv <- lapply(1:2, function(d) {
      f <- quiet(ideal(rc, d = d, maxiter = 400, burnin = 200, thin = 10,
                       store.item = TRUE, seed = 1, .backend = "v6"))
      list(f = f, sv = list(x = matrix(f$xbar, ncol = d), b = matrix(f$betabar, ncol = d + 1)))
    })
    one <- function(g, n) {
      bk <- if (g$threads == 0) "classic" else "v6"
      t0 <- proc.time()[["elapsed"]]
      quiet(ideal(rc, d = g$d, maxiter = n, burnin = 0, thin = n, seed = 1,
                  startvals = sv[[g$d]]$sv, .backend = bk,
                  n.threads = max(1L, g$threads)))
      proc.time()[["elapsed"]] - t0
    }
    tm <- replicate(reps, sapply(seq_len(nrow(grid)), function(i)
      guarded(function() 1000*(one(grid[i, ], N[2]) - one(grid[i, ], N[1]))/(N[2] - N[1]))))
    res <- rbind(res, data.frame(data = nm, n = sv[[1]]$f$n, m = sv[[1]]$f$m, grid,
                                 ms = apply(tm, 1, median),
                                 min = apply(tm, 1, min), max = apply(tm, 1, max)))
  }
  sys <- function(k) tryCatch(system2("sysctl", c("-n", k), stdout = TRUE), error = function(e) NA)
  hw <- list(cpu = sys("machdep.cpu.brand_string"), pcores = sys("hw.perflevel0.physicalcpu"),
             ecores = sys("hw.perflevel1.physicalcpu"), ram = as.numeric(sys("hw.memsize"))/2^30,
             os = utils::sessionInfo()$running, R = R.version.string,
             cc = system2("cc", "--version", stdout = TRUE)[1],
             date = as.character(Sys.Date()), reps = reps,
             probe = best, rejected = rejected,
             load = c(before = load0, after = system("uptime", intern = TRUE)))
  saveRDS(list(timing = res, hardware = hw), file.path(out, "timing.rds"))
  print(res, digits = 3); str(hw)
}

## ---------------------------------------------------------------- chains
## Draws are reduced to quantities the likelihood identifies: ideal points
## with mean 0 and identity covariance, rotated to a common reference;
## discriminations transformed to match; and fitted linear predictors.
identified <- function(f, keep, ref, ci, cj) {
  d <- f$d; n <- f$n; R <- length(keep)
  X <- f$x[keep, , , drop = FALSE]; B <- f$beta[keep, , , drop = FALSE]
  D <- B[, , 1:d, drop = FALSE]; Z <- X; mu <- matrix(0, R, length(ci))
  for (r in seq_len(R)) {
    x <- matrix(X[r, , ], ncol = d); b <- matrix(B[r, , ], ncol = d + 1)
    s <- svd(sweep(x, 2, colMeans(x))); u <- s$u*sqrt(n)
    q <- svd(crossprod(u, ref)); Q <- q$u %*% t(q$v)
    Z[r, , ] <- u %*% Q
    D[r, , ] <- b[, 1:d, drop = FALSE] %*% s$v %*% diag(s$d/sqrt(n), d) %*% Q
    mu[r, ] <- rowSums(x[ci, , drop = FALSE]*b[cj, 1:d, drop = FALSE]) - b[cj, d + 1]
  }
  list(x = matrix(Z, R), disc = matrix(D, R), fitted = mu,
       raw = matrix(rowMeans(matrix(X, R)^2), R))
}
reference <- function(rc, d) {
  f <- quiet(ideal(rc, d = d, maxiter = 3000, burnin = 1000, thin = 10,
                   store.item = FALSE, seed = 1, .backend = "v6"))
  x <- scale(matrix(f$xbar, ncol = d), scale = FALSE)
  svd(x)$u*sqrt(nrow(x))
}
chain <- function(nm, d, backend, k) {
  L <- list(sc9497 = list(classic = c(210000, 10000, 5), v6 = c(110000, 10000, 2)),
            s109   = list(classic = c(62000, 2000, 10),  v6 = c(22000, 2000, 2)),
            H117   = list(classic = c(25000, 5000, 10),  v6 = c(12000, 2000, 2)))[[nm]][[backend]]
  rc <- getData(nm); ref <- reference(rc, d)
  f <- quiet(ideal(rc, d = d, maxiter = L[1], burnin = L[2], thin = L[3], store.item = TRUE,
                   seed = if (backend == "v6") 100 + k else k, .backend = backend))
  K <- dim(f$x)[1]; keep <- (K - (L[1] - L[2])/L[3] + 1):K
  set.seed(1); ci <- sample(f$n, 400, TRUE); cj <- sample(f$m, 400, TRUE)
  p <- identified(f, keep, ref, ci, cj)
  saveRDS(list(data = nm, d = d, backend = backend, n = f$n, m = f$m, iters = L[1] - L[2],
               names = dimnames(f$x)[[2]], burnin = L[2],
               ess = lapply(p, function(M) coda::effectiveSize(M)*1e4/(L[1] - L[2])),
               mean = lapply(p, colMeans), sd = lapply(p, function(M) apply(M, 2, sd))),
          file.path(out, sprintf("chain-%s-%d-%s-%d.rds", nm, d, backend, k)))
}

## Ideal points are averaged within successive fifths of each run, to show drift.
start <- function(kind, d, k) {
  rc <- getData("H117"); ref <- reference(rc, d); sv <- "eigen"
  if (kind == "warm") {
    f <- quiet(ideal(rc, d = d, maxiter = 4000, burnin = 2000, thin = 100,
                     store.item = TRUE, seed = 500 + k, .backend = "v6"))
    K <- dim(f$x)[1]
    sv <- list(x = matrix(f$x[K, , ], ncol = d), b = matrix(f$beta[K, , ], ncol = d + 1))
  }
  if (kind == "rand") {
    f <- quiet(ideal(rc, d = d, maxiter = 100, burnin = 50, thin = 10, seed = 1, .backend = "v6"))
    set.seed(k)      # after the call above, which resets the seed
    sv <- list(x = matrix(rnorm(f$n*d), ncol = d))
  }
  L <- if (kind == "rand") c(12000, 2000, 5) else c(25000, 0, 20)
  f <- quiet(ideal(rc, d = d, maxiter = L[1], burnin = L[2], thin = L[3], store.item = TRUE,
                   startvals = sv, seed = 900 + k,
                   .backend = if (kind == "rand") "v6" else "classic"))
  K <- dim(f$x)[1]; keep <- (K - (L[1] - L[2])/L[3] + 1):K
  set.seed(1); ci <- sample(f$n, 400, TRUE); cj <- sample(f$m, 400, TRUE)
  p <- identified(f, keep, ref, ci, cj)
  q <- split(seq_along(keep), cut(seq_along(keep), 5, labels = FALSE))
  saveRDS(lapply(p, function(M) list(fifths = sapply(q, function(i) colMeans(M[i, , drop = FALSE])),
                                     sd = apply(M, 2, sd),
                                     ess = coda::effectiveSize(M)*1e4/(L[1] - L[2]))),
          file.path(out, sprintf("start-%s-%d-%d.rds", kind, d, k)))
}

## --------------------------------------------------------------- options
## Simulated 40 x 50 roll calls: six long chains per backend for each option.
sim <- function() {
  set.seed(3); n <- 40; m <- 50; x <- rnorm(n)
  v <- 1*(outer(x, rnorm(m, sd = 1.2)) - rep(rnorm(m, sd = .7), each = n) + rnorm(n*m) > 0)
  v[sample(n*m, 250)] <- NA
  rollcall(v)
}
voters <- rep(c(TRUE, FALSE), c(28, 12))
optList <- function() {
  xp <- matrix(0, 40, 1); xpv <- matrix(1, 40, 1); xp[1:2] <- c(-1, 1); xpv[1:2] <- 1e12
  bp <- matrix(0, 50, 2); bp[1:20, ] <- .5
  list("defaults" = list(), "impute = TRUE" = list(impute = TRUE), "d = 2" = list(d = 2),
       "d = 3" = list(d = 3), "d = 2, impute = TRUE" = list(d = 2, impute = TRUE),
       "two legislators fixed" = list(priors = list(xp = xp, xpv = xpv)),
       "non-zero item priors" = list(priors = list(bp = bp, bpv = matrix(.25, 50, 2))),
       "use.voter" = list(use.voter = voters))
}
options1 <- function(name) {
  rc <- sim(); n <- 40; m <- 50; a <- optList()[[name]]
  one <- function(bk, seed) {
    f <- quiet(do.call(ideal, c(list(rc, maxiter = 62000, burnin = 2000, thin = 20,
                                     store.item = TRUE, seed = seed, .backend = bk), a)))
    mu <- matrix(0, dim(f$x)[1], n*m)
    for (j in 1:m) {
      i <- (j - 1)*n + 1:n
      for (k in 1:f$d) mu[, i] <- mu[, i] + f$x[, , k]*f$beta[, j, k]
      mu[, i] <- mu[, i] - f$beta[, j, f$d + 1]
    }
    mu <- mu[-1, ]
    cbind(colMeans(mu), apply(mu, 2, sd))
  }
  A <- sapply(1:6, function(s) one("classic", s)); B <- sapply(1:6, function(s) one("v6", 100 + s))
  ## split legislators who do and do not inform the item parameters
  grp <- if (name == "use.voter") list("use.voter, included legislators" = rep(voters, m),
                                       "use.voter, excluded legislators" = rep(!voters, m))
         else setNames(list(rep(TRUE, n*m)), name)
  M <- 1:(n*m); se <- sqrt((apply(A, 1, var) + apply(B, 1, var))/6)
  t <- (rowMeans(B) - rowMeans(A))/se; sdA <- rowMeans(A)[-M]
  res <- do.call(rbind, lapply(names(grp), function(g) { i <- which(grp[[g]])
    data.frame(option = g, rms.t.mean = sqrt(mean(t[i]^2)), rms.t.sd = sqrt(mean(t[n*m + i]^2)),
               rms.diff = sqrt(mean(((rowMeans(B) - rowMeans(A))[i]/sdA[i])^2)),
               sd.ratio = median(rowMeans(B)[n*m + i]/sdA[i])) }))
  saveRDS(res, file.path(out, sprintf("option-%s.rds", gsub("[^A-Za-z0-9]+", "_", name))))
}

## --------------------------------------------------------------- collect
collect <- function() {
  tim <- readRDS(file.path(out, "timing.rds"))
  ch <- lapply(list.files(out, "^chain-.*rds$", full.names = TRUE), readRDS)
  key <- sapply(ch, function(z) paste(z$data, z$d, z$backend))
  ess <- agree <- NULL; who <- list()
  for (k in unique(key)) {
    g <- ch[key == k]; z <- g[[1]]
    for (w in names(z$ess)) {
      e <- rowMeans(matrix(sapply(g, function(q) q$ess[[w]]), ncol = length(g)))
      ess <- rbind(ess, data.frame(data = z$data, d = z$d, backend = z$backend, what = w,
        chains = length(g), median = median(e), low = quantile(e, .1, names = FALSE), min = min(e)))
      if (w == "x") who[[k]] <- setNames(e, rep(z$names, z$d))
    }
  }
  for (k in unique(sub(" (classic|v6)$", "", key))) {
    A <- ch[key == paste(k, "classic")]; B <- ch[key == paste(k, "v6")]
    for (w in c("x", "disc", "fitted")) {
      f <- function(G, s) sapply(G, function(q) q[[s]][[w]])
      dm <- (rowMeans(f(B, "mean")) - rowMeans(f(A, "mean")))/rowMeans(f(B, "sd"))
      agree <- rbind(agree, data.frame(data = A[[1]]$data, d = A[[1]]$d, what = w,
        rms = sqrt(mean(dm^2)), max = max(abs(dm)),
        sd.ratio = median(rowMeans(f(B, "sd"))/rowMeans(f(A, "sd")))))
    }
  }
  ## Classic does not converge on the 117th House from its default start, and
  ## drift deflates effective sample sizes, so use the chains started from v6 draws
  for (d in 1:2) {
    st <- lapply(list.files(out, sprintf("^start-warm-%d-", d), full.names = TRUE), readRDS)
    if (length(st)) for (w in names(st[[1]])) {
      e <- rowMeans(matrix(sapply(st, function(z) z[[w]]$ess), ncol = length(st)))
      i <- ess$data == "H117" & ess$d == d & ess$backend == "classic" & ess$what == w
      ess[i, c("chains", "median", "low", "min")] <-
        list(length(st), median(e), quantile(e, .1, names = FALSE), min(e))
    }
  }
  ## convergence: R-hat across the four chains, and distance from the v6 means
  rhat <- drift <- NULL
  for (k in unique(key)) { g <- ch[key == k]
    for (w in c("x", "disc", "fitted")) {
      mn <- sapply(g, function(z) z$mean[[w]]); sd <- sapply(g, function(z) z$sd[[w]])
      rh <- sqrt(1 + apply(mn, 1, var)/rowMeans(sd^2))
      rhat <- rbind(rhat, data.frame(data = g[[1]]$data, d = g[[1]]$d, backend = g[[1]]$backend,
                                     what = w, median = median(rh), max = max(rh)))
    } }
  if (length(list.files(out, "^start-"))) for (d in 1:2) {
    V <- ch[key == paste("H117", d, "v6")]
    vm <- sapply(V, function(z) z$mean$x); s <- rowMeans(sapply(V, function(z) z$sd$x))
    for (kind in c("cold", "warm", "rand")) {
      st <- lapply(list.files(out, sprintf("^start-%s-%d-", kind, d), full.names = TRUE), readRDS)
      ff <- sapply(1:5, function(i) { m <- rowMeans(sapply(st, function(z) z$x$fifths[, i]))
        sqrt(mean(((m - rowMeans(vm))/s)^2)) })
      M <- sapply(st, function(z) rowMeans(z$x$fifths))
      z <- (rowMeans(M) - rowMeans(vm))/sqrt(apply(M, 1, var)/ncol(M) + apply(vm, 1, var)/4)
      drift <- rbind(drift, data.frame(kind = kind, d = d, chains = length(st), t(setNames(ff, paste0("f", 1:5))),
        all = sqrt(mean(((rowMeans(M) - rowMeans(vm))/s)^2)), med.abs.z = median(abs(z))))
    }
  }
  opt <- do.call(rbind, lapply(list.files(out, "^option-.*rds$", full.names = TRUE), readRDS))
  saveRDS(c(tim, list(ess = ess, agree = agree, options = opt, rhat = rhat, drift = drift, ess.legislators = who)),
          file.path(out, "results.rds"), version = 2)
  print(drift, digits = 2); print(agree, digits = 2); print(opt, digits = 3)
}

switch(mode, timing = timing(as.integer(Sys.getenv("REPS", "5"))), options = options1(args[3]),
       chain = chain(args[3], as.integer(args[4]), args[5], as.integer(args[6])),
       start = start(args[3], as.integer(args[4]), as.integer(args[5])),
       collect = collect(), stop("unknown mode"))

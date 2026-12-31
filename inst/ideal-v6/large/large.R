## classic, v6 and v6 with .augment = FALSE on large test data, d = 1, for vignette("ideal-v6").
##   Rscript large.R data    <outdir> <enem.bin> <eedi.csv>    prepare the data
##   Rscript large.R jobs    <outdir>                          list the 36 chains
##   Rscript large.R chain   <outdir> <data> <sampler> <chain>
##   Rscript large.R timing  <outdir>                          run alone, on an idle computer
##   Rscript large.R collect <outdir>                          write <outdir>/large.rds
## Chains are independent and can run at the same time; those for enem100k need about 8 GB each.
## enem.bin is made by prep_enem.py from https://download.inep.gov.br/microdados/microdados_enem_2023.zip
## eedi.csv (columns id, item, resp) is table neurips_2020_task34 of https://itemresponsewarehouse.org
## The licenses of the data do not allow modified versions to be shared, so they are not in the package.
## Requires the coda package.
a <- commandArgs(TRUE); job <- a[1]; work <- a[2]
suppressPackageStartupMessages(library(pscl))
samplers <- c("v6", "noaug", "classic")
sets <- c("enem1k", "enem10k", "eedi", "enem100k")
save1 <- function(z, f) { t <- paste0(f, ".tmp"); saveRDS(z, t); invisible(file.rename(t, f)) }

getData <- function(nm) {
  if (nm == "eedi") y <- readRDS(file.path(work, "eedi.rds"))
  else {                               # rows are in random order, so the first n are a random sample
    n <- c(enem1k = 1e3, enem10k = 1e4, enem100k = 1e5, enem1m = 1e6)[[nm]]
    y <- readRDS(file.path(work, "enem.rds"))
    y <- y[seq_len(n), , drop = FALSE]
  }
  y <- matrix(as.integer(y), nrow(y)); y[y == 9L] <- NA
  p <- colMeans(y, na.rm = TRUE); y <- y[, which(p > 0 & p < 1)]      # items all right or all wrong, or unanswered
  y <- y[rowSums(!is.na(y)) > 0, ]
  rollcall(y, legis.names = as.character(seq_len(nrow(y))), vote.names = as.character(seq_len(ncol(y))))
}
starts <- function(rc) {
  y <- rc$votes; x <- pscl:::x.startvalues(y, 1)
  b <- suppressWarnings(pscl:::b.startvalues(y, x, 1))
  list(x = x, b = b*pmin(1, 5/pmax(abs(b), 1e-8)))
}
fit <- function(rc, s, st, maxiter, burnin, thin, seed, threads = 1) {
  arg <- list(rc, d = 1, maxiter = maxiter, burnin = burnin, thin = thin, store.item = TRUE, seed = seed,
              startvals = st, dropList = list(), .backend = if (s == "classic") "classic" else "v6")
  if (s == "noaug") arg$.augment <- FALSE
  if (threads > 1) arg$n.threads <- threads
  capture.output(f <- suppressWarnings(do.call(ideal, arg))); f
}

if (job == "data") {
  h <- scan(paste0(a[3], ".txt"), quiet = TRUE)
  save1(t(matrix(readBin(a[3], "raw", h[1]*h[2]), h[2], h[1])), file.path(work, "enem.rds"))
  z <- read.csv(a[4]); u <- sort(unique(z$id)); w <- sort(unique(z$item))
  y <- matrix(as.raw(9), length(u), length(w)); y[cbind(match(z$id, u), match(z$item, w))] <- as.raw(z$resp)
  save1(y, file.path(work, "eedi.rds"))

} else if (job == "jobs") {
  J <- expand.grid(s = samplers, ch = 1:3, nm = rev(sets)); cat(paste(J$nm, J$s, J$ch), sep = "\n")

} else if (job == "chain") {
  nm <- a[3]; s <- a[4]; ch <- as.integer(a[5])
  out <- file.path(work, paste0("large-", nm, "-", s, "-", ch, ".rds"))
  rc <- getData(nm); st <- starts(rc); n <- nrow(rc$votes); m <- ncol(rc$votes)
  set.seed(100*ch + match(s, samplers)); st$x <- st$x + rnorm(n, 0, 0.5); st$b <- st$b + rnorm(2*m, 0, 0.3)
  thin <- 2; K <- if (nm == "enem100k") 5000 else 10000; burn <- 2000
  f <- fit(rc, s, st, burn + K, burn, thin, 7919*ch + match(s, samplers))
  T <- dim(f$x)[1] - 1
  x <- f$x[, , 1][-1, ]; B <- f$beta[, , 1][-1, ]; A <- f$beta[, , 2][-1, ]; rm(f); invisible(gc())
  mx <- rowMeans(x); sx <- sqrt(rowMeans(x^2) - mx^2)
  set.seed(1); i <- sort(sample(n, min(n, 1000))); xm <- colMeans(x)   # effective sample size: 1,000 people
  x <- x[, i]; sg <- if (cor(xm, rowMeans(rc$votes, na.rm = TRUE)) < 0) -1 else 1
  ii <- sample(length(i), 300, TRUE); jj <- sample(m, 300, TRUE)
  Q <- list(ideal = sg*(x - mx)/sx, disc = sg*B*sx, diff = A - B*mx, linpred = x[, ii]*B[, jj] - A[, jj])
  h <- rep(1:2, each = T %/% 2); half <- list(which(h == 1), which(h == 2))
  save1(list(data = nm, sampler = s, chain = ch, n = n, m = m, T = T, thin = thin,
    ess = lapply(Q, function(z) unname(coda::effectiveSize(z))/(T*thin)),
    mean = lapply(Q, function(z) sapply(half, function(w) colMeans(z[w, ]))),
    var = lapply(Q, function(z) sapply(half, function(w) apply(z[w, ], 2, var)))), out)

} else if (job == "timing") {
  ## Time for K2 iterations less time for K1, so that set-up is excluded
  th <- 8; res <- NULL
  for (nm in c(sets, "enem1m")) {
    rc <- getData(nm); st <- starts(rc); cell <- prod(dim(rc$votes))
    for (pass in 1:2) for (s in if (pass == 1) samplers else rev(samplers)) for (p in if (s == "classic") 1 else c(1, th)) {
      if (nm == "enem1m" && (pass == 2 || (p == 1 && s != "classic") )) next
      K1 <- 10; K2 <- K1 + round(min(4000, max(10, 8/(4e-8*cell)*sqrt(p))))
      t <- sapply(c(K1, K2), function(K) system.time(fit(rc, s, st, 2*K, K, K, 1, p))[["elapsed"]])
      res <- rbind(res, data.frame(data = nm, sampler = s, threads = p, pass = pass, n = dim(rc$votes)[1], m = dim(rc$votes)[2],
                                   ms = 1000*diff(t)/(2*(K2 - K1)), load = as.numeric(sub(",", "", strsplit(sub(".*averages?: *", "", system("uptime", intern = TRUE)), " ")[[1]][1]))))
      cat(format(Sys.time(), "%H:%M:%S"), nm, s, p, "threads:", signif(tail(res$ms, 1), 3), "ms per iteration\n")
    }
  }
  save1(res, file.path(work, "timing.rds"))

} else if (job == "collect") {
  R <- lapply(list.files(work, "^large-.*-[0-9]\\.rds$", full.names = TRUE), readRDS)
  what <- c("ideal", "disc", "diff", "linpred")
  key <- sapply(R, function(z) paste(z$data, z$sampler)); G <- split(R, key)
  sumry <- lapply(G, function(z) { N <- z[[1]]$T %/% 2
    sapply(what, function(q) { M <- do.call(cbind, lapply(z, function(u) u$mean[[q]])); V <- do.call(cbind, lapply(z, function(u) u$var[[q]]))
      list(mean = rowMeans(M), var = rowMeans(V), ess = rowSums(sapply(z, function(u) u$ess[[q]]*u$T*u$thin)),
           rhat = sqrt(((N - 1)/N*rowMeans(V) + apply(M, 1, var))/rowMeans(V))) }, simplify = FALSE) })
  E <- do.call(rbind, lapply(G, function(z) data.frame(data = z[[1]]$data, sampler = z[[1]]$sampler, n = z[[1]]$n, m = z[[1]]$m, chains = length(z),
    setNames(lapply(what, function(q) 1000*mean(sapply(z, function(u) quantile(u$ess[[q]], 0.1)))), paste0("ess.", what)))))
  C <- do.call(rbind, lapply(names(G), function(k) { z <- sumry[[k]]; r <- sumry[[sub(" .*", " v6", k)]]
    data.frame(chains = k, setNames(lapply(what, function(q) max(z[[q]]$rhat)), paste0("rhat.", what)),
      setNames(lapply(what, function(q) if (is.null(r)) NA else sqrt(mean((z[[q]]$mean - r[[q]]$mean)^2/(z[[q]]$var/z[[q]]$ess + r[[q]]$var/r[[q]]$ess)))), paste0("rmsz.", what))) }))
  tm <- readRDS(file.path(work, "timing.rds")); ms <- aggregate(ms ~ data + sampler + threads + n + m, tm, median)
    S <- merge(ms, E[setdiff(names(E), c("n", "m"))], all.x = TRUE)
    S$per.sec.ideal <- S$ess.ideal/S$ms; S$per.sec.disc <- S$ess.disc/S$ms; S$per.sec.slowest <- pmin(S$per.sec.ideal, S$per.sec.disc)
    b <- S[S$sampler == "classic", c("data", "per.sec.slowest")]; S$vs.classic <- S$per.sec.slowest/b$per.sec.slowest[match(S$data, b$data)]
    S <- S[order(S$n*S$m, S$sampler, S$threads), ]
  saveRDS(list(summary = S, ess = E, check = C, timing = tm, R = R.version.string), file.path(work, "large.rds"), version = 2)
}

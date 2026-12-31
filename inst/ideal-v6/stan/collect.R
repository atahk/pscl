## Rscript collect.R <outdir> <file.rds> [H117_votes.ord]
## Reduces the files written by run.R to what vignette("ideal-v6") uses. Where run.R has measured the cost per
## iteration or gradient on an idle machine (cost-*.rds), times are work done x that cost.
if (nzchar(Sys.getenv("PSCL_LIB"))) .libPaths(c(Sys.getenv("PSCL_LIB"), .libPaths()))
suppressPackageStartupMessages(library(pscl))
a <- commandArgs(TRUE); h117 <- grep("\\.ord$", a, value = TRUE)
R <- lapply(list.files(a[1], "^res-.*rds$", full.names = TRUE), readRDS)
cost <- do.call(rbind, lapply(list.files(a[1], "^cost-.*rds$", full.names = TRUE), function(f) as.data.frame(readRDS(f)[c("data", "d", "method", "rep", "unit", "setup")])))
idle <- function(z) {
  k <- cost[cost$data == z$data & cost$d == z$d & cost$method == z$method, ]; if (is.null(k) || !nrow(k)) return(z)
  z$raw <- z$time; u <- median(k$unit)
  if (z$method %in% c("classic", "v6")) { N <- z$L[1:2]; one <- (median(k$setup) + sum(N)*u)*N/sum(N)
    z$time[] <- rep(one, each = nrow(z$time)) }
  else z$time <- z$time*u/max(z$time[, "sampling"]/z$grads)
  z
}
R <- lapply(R, idle)
votes <- function(nm) { e <- new.env(); if (nm != "H117") data(list = nm, package = "pscl", envir = e)
  capture.output({
    rc <- switch(nm, sc9497 = rollcall(e$sc9497$votes, legis.names = rownames(e$sc9497$votes)), s109 = e$s109,
                 H117 = suppressWarnings(readKH(h117, desc = "117th U.S. House")))
    v <- dropRollCall(rc, list(codes = "notInLegis", lop = 0))$votes })
  dimnames(v) }
nms <- sapply(unique(sapply(R, `[[`, "data")), votes, simplify = FALSE)
runs <- do.call(rbind, lapply(R, function(z) {
  tw <- max(z$time[, "warmup"]); ts <- max(z$time[, "sampling"])
  st <- z$stats; if (!is.null(st$diff)) st$item <- rbind(st$disc, st$diff)
  do.call(rbind, lapply(names(st), function(w) { b <- st[[w]]$bulk; i <- which.min(b); N <- nms[[z$data]][[if (w == "x") 1 else 2]]
    data.frame(data = z$data, d = z$d, method = z$method, rep = z$rep, what = w, warmup = tw, sampling = ts,
      draws = unname(z$L[2]/z$L[3]), median = median(b), min = b[i], tail = min(st[[w]]$tail), rhat = max(st[[w]]$rhat),
      t400 = tw + 400*ts/b[i], worst = if (w == "fitted") NA else N[(i - 1) %% length(N) + 1],
      div = z$div, probe = max(z$probe)) })) }))
agree <- do.call(rbind, lapply(R, function(z) if (z$method %in% c("v6", "classic")) do.call(rbind, lapply(R, function(s)
  if (s$method == "stan" && s$data == z$data && s$d == z$d && s$rep == z$rep) do.call(rbind, lapply(intersect(names(z$stats), names(s$stats)), function(w) {
    p <- z$stats[[w]]; q <- s$stats[[w]]; dm <- (p$mean - q$mean)/q$sd
    data.frame(data = z$data, d = z$d, rep = z$rep, method = z$method, what = w, rms = sqrt(mean(dm^2)), max = max(abs(dm)),
      sd.ratio = median(p$sd/q$sd), z = sqrt(mean((p$mean - q$mean)^2/(p$sd^2/p$bulk + q$sd^2/q$bulk)))) }))))))
iters <- unique(do.call(rbind, lapply(R, function(z) data.frame(data = z$data, method = sub("logit", "", z$method), burnin = z$L[1], kept = z$L[2], thin = z$L[3]))))
cs <- Sys.getenv("CMDSTAN")
v <- if (nzchar(cs)) sub(".*:= *", "", grep("^CMDSTAN_VERSION", readLines(file.path(cs, "makefile")), value = TRUE)[1]) else cmdstanr::cmdstan_version()
## calculated and directly measured times of the same runs on an idle machine
check <- do.call(rbind, lapply(list.files(a[1], "^chk-.*rds$", full.names = TRUE), function(f) { z <- readRDS(f); w <- idle(z)
  data.frame(data = z$data, d = z$d, method = z$method, measured = max(rowSums(z$time)), calculated = max(rowSums(w$time))) }))
slowdown <- do.call(rbind, lapply(R, function(z) if (!is.null(z$raw)) data.frame(data = z$data, d = z$d, method = z$method, rep = z$rep,
  loaded = max(rowSums(z$raw)), idle = max(rowSums(z$time)))))
out <- list(cost = cost, check = check, slowdown = slowdown, runs = runs, agree = agree, iters = iters, date = as.character(Sys.Date()),
            cmdstan = v, posterior = as.character(packageVersion("posterior")))
saveRDS(out, a[2], version = 2)
options(width = 190); print(runs[runs$what %in% c("x", "item"), ], digits = 3, row.names = FALSE); print(agree, digits = 2, row.names = FALSE); print(cost, digits = 3, row.names = FALSE)
if (!is.null(check)) { check$ratio <- check$calculated/check$measured; print(check, digits = 3, row.names = FALSE) }
if (!is.null(slowdown)) print(slowdown, digits = 3, row.names = FALSE)
str(out[c("date", "cmdstan", "posterior")])

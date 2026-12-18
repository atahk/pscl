library(pscl)

d <- data.frame(y = c(0, 0, 0, 0, 0, 1, 1, 2, 3, 4))
for(fit in list(hurdle, zeroinfl)) {
    m <- fit(y ~ 1, data = d)
    p <- predict(m, type = "prob")
    for(at in list(c(1, 0, 2, 0), 1:2, 0, 1)) {
        actual <- predict(m, type = "prob", at = at)
        stopifnot(isTRUE(all.equal(actual, p[, as.character(at), drop = FALSE])))
    }
}

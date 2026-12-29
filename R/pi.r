simpi <- function(n=1000){
  z <- 0
  res <- .C(C_simpi,
            as.integer(n),
            as.integer(z))[[2]]
  estimate <- res/n*4
  estimate
}

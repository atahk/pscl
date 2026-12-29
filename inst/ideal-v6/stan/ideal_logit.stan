// Logit version of ideal_probit.stan: a different model (and prior scale),
// but the cheapest per gradient and the usual choice in Stan.
data {
  int<lower=1> N, M, D;
  int<lower=0> K;
  array[K] int<lower=1> idx;           // positions in the N x M matrix, by column
  array[K] int<lower=0, upper=1> y;
}
parameters {
  matrix[N, D] x;
  matrix[D, M] b;
  row_vector[M] a;
}
model {
  to_vector(x) ~ std_normal();
  to_vector(b) ~ normal(0, 5);
  a ~ normal(0, 5);
  y ~ bernoulli_logit(to_vector(x * b - rep_matrix(a, N))[idx]);
}

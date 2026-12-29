// Same model as pscl::ideal() with its default priors:
//   Pr(y[i,j] = 1) = Phi(x[i]'b[j] - a[j]);  x ~ N(0,1);  a, b ~ N(0, sd 5)
// Missing votes are left out. s = 2y - 1, and Phi(s*mu) = Pr(observed vote).
// log(Phi()) takes about a third of the time of std_normal_lcdf().
data {
  int<lower=1> N, M, D;
  int<lower=0> K;
  array[K] int<lower=1> idx;           // positions in the N x M matrix, by column
  vector<lower=-1, upper=1>[K] s;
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
  target += sum(log(Phi(s .* to_vector(x * b - rep_matrix(a, N))[idx])));
}

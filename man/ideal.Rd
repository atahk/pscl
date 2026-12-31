\name{ideal}
\alias{ideal}
\title{analysis of educational testing data and roll call data with IRT models, via Markov
  chain Monte Carlo methods}

\description{
  Analysis of \code{rollcall} data via the spatial voting model;
  equivalent to a 2 parameter item-response model to educational testing data.  Model fitting via Markov chain Monte Carlo (MCMC).
}

\usage{
ideal(object, codes = object$codes,
      dropList = list(codes = "notInLegis", lop = 0),
      d = 1, maxiter = 10000, thin = 100, burnin = 5000,
      impute = FALSE,
      normalize = FALSE,
      meanzero = normalize,
      priors = NULL, startvals = "eigen",
      store.item = FALSE, file = NULL,
      verbose = FALSE, use.voter = NULL,
      n.chains = 1L,
      mc.cores = getOption("mc.cores", 1L),
      seed = NULL,
      chain.sd = 1.0,
      n.threads = getOption("pscl.n.threads", 1L),
      .backend = c("v6", "classic", "v2", "v3", "v4", "v5"),
      .augment = TRUE)
}

\arguments{
  \item{object}{an object of class \code{\link{rollcall}}}
  
  \item{codes}{a \code{\link{list}} describing the types of voting
    decisions in the roll call matrix (the \code{votes} component of the
    \code{\link{rollcall}} \code{object}); defaults to 
    \code{object$codes}, the codes in the rollcall object.} 
  
  \item{dropList}{a \code{\link{list}} (or \code{\link{alist}})
    listing voting decisions, legislators and/or votes to be dropped
    from the analysis; see \code{\link{dropRollCall}} for details.}
  
  \item{d}{numeric, (small) positive integer (default = 1), dimensionality of the ability space (or "policy space" in the rollcall context).}

  \item{maxiter}{numeric, positive integer, multiple of \code{thin}, number of MCMC iterations}

  \item{thin}{numeric, positive integer, thinning interval used for
    recording MCMC iterations.}

  \item{burnin}{number of MCMC iterations to run before recording.  The
    iteration numbered \code{burnin} will be recorded.  Must be a
    multiple of \code{thin}.}

  \item{impute}{\code{\link{logical}}, whether to treat missing entries
    of the rollcall matrix as missing at random, sampling from the
    predictive density of the missing entries at each MCMC iteration.}
  	    
  \item{normalize}{\code{\link{logical}}, impose identification with
    the constraint that the ideal points have mean zero and
    standard deviation one, in each dimension.  For one dimensional models this option is sufficient to
    locally identify the model parameters.
    See Details.}

  \item{meanzero}{to be deprecated/ignored; use \code{normalize} instead.}
  
  \item{priors}{a \code{list} of parameters (means and variances)
    specifying normal priors for the legislators' ideal points. The
    default is \code{NULL}, in which case the normal priors used have mean zero and
    precision 1 for the ideal points (ability parameters) and mean zero and
    precision .04 (variance 25) for the bill parameters (item discrimination and difficulty parameters).  If not \code{NULL}, \code{priors} must be a
    \code{list} with as many as four named components \code{xp, xpv, bp,
      bpv}:
    \describe{
    \item{\code{xp}}{a \code{n} by \code{d} matrix
      of prior \emph{means} for the legislators' ideal points;
      or alternatively, a scalar, which will be replicated to fill a \code{n} by \code{d} matrix.}
    \item{\code{xpv}}{a \code{n} by \code{d} matrix of prior
      \emph{precisions} (inverse variances);
      or alternatively, a scalar, which will be replicated to fill a \code{n}
      by \code{d} matrix.} 
    \item{\code{bp}}{a \code{m} by \code{d+1} matrix of prior means for the
      item parameters (with the item difficulty parameter coming last);
      or alternatively, a scalar, which will be replicated to fill a \code{m}
      by \code{d+1} matrix.}
    \item{\code{bpv}}{a \code{m} by \code{d+1} matrix of prior
      precisions for the item parameters;
      or alternatively, a scalar, which will be replicated to fill a \code{m}
      by \code{d+1} matrix.}
    }
    None of the components should contain \code{NA}.  If any
    of the four possible components are not provided, then the
    corresponding component of \code{priors} is assigned using the default
    values described above.}

  \item{startvals}{either a string naming a method for generating start
    values, valid options are \code{"eigen"} (the default),
    \code{"svd"}, \code{"random"} or a \code{list} containing start values for
    legislators' ideal points and item parameters.  See Details.}

  \item{store.item}{\code{\link{logical}}, whether item discrimination
    parameters should be stored.  Storing item discrimination parameters
    can consume a large amount of memory.  These need to be stored for
    prediction; see \code{\link{predict.ideal}}.}

  \item{file}{string, file to write MCMC output.  Default is
    \code{NULL}, in which case MCMC output is stored in memory.  Note
    that post-estimation commands like \code{plot} will not work unless
    MCMC output is stored in memory.}

  \item{verbose}{logical, default
    is \code{FALSE}, which generates relatively little output to the R
    console during execution.}

  \item{use.voter}{A vector of logicals of length \code{n} controlling
    which legislators' vote data informs item parameter
    estimates. Legislators corresponding to \code{FALSE} entries will
    not have their voting data included in updates of the item
    parameters. The default value of \code{NULL} will run the standard
    ideal-point model, which uses all legislators in updating item
    parameters. See Jessee (2016).}

  \item{n.chains}{positive integer, number of independent MCMC chains to
    run. Default is \code{1}. When \code{n.chains > 1}, the return value
    is a list of \code{ideal} objects with class \code{"idealList"}; see
    \strong{Multiple chains} in Details and \code{\link{idealToMCMC}} for
    constructing a \code{coda} \code{mcmc.list}. Each chain is seeded
    independently and (for chains 2..\code{n.chains}) starts from a
    perturbation of the start values used for chain 1.}

  \item{mc.cores}{positive integer, number of parallel workers used to
    run chains concurrently. Defaults to \code{getOption("mc.cores", 1L)}.
    Ignored when \code{n.chains == 1}. On Unix-like systems chains run
    via \code{\link[parallel]{mclapply}} (forking); on Windows a
    \code{\link[parallel]{makeCluster}} PSOCK cluster is used. The number
    of workers actually launched is \code{min(mc.cores, n.chains)}.}

  \item{seed}{integer or integer vector controlling reproducibility.
    \code{NULL} (the default) leaves R's RNG state alone. A scalar
    integer is passed to \code{\link{set.seed}} and used to derive
    \code{n.chains} per-chain seeds. A vector of length \code{n.chains}
    supplies one seed per chain directly. The \code{"v5"} and
    \code{"v6"} backends draw from their own PCG32 streams, seeded
    deterministically from R's RNG. With a fixed \code{seed}, results
    from \code{"v6"} are the same for any \code{n.threads}; results from
    \code{"v5"} are reproducible only if \code{n.threads} is also fixed.}

  \item{chain.sd}{positive numeric, standard deviation of the
    \code{\link{rnorm}} perturbation added to the \code{startvals} for
    chains 2..\code{n.chains}. Larger values disperse start values
    further across the parameter space, which can be useful for
    convergence diagnostics. Ignored when \code{n.chains == 1}.}

  \item{n.threads}{positive integer, number of OpenMP threads used
    \emph{within} each chain. Defaults to
    \code{getOption("pscl.n.threads", 1L)}. Only honoured by
    \code{.backend = "v5"} and \code{.backend = "v6"} (the function
    emits a warning if set \code{> 1} for any other backend). With
    \code{"v6"}, results for a given \code{seed} do not depend on
    \code{n.threads}; with \code{"v5"} they do. The total worker demand is
    \code{min(mc.cores, n.chains) * n.threads}; if this exceeds the
    number of physical cores reported by
    \code{\link[parallel]{detectCores}(logical = FALSE)}, a warning is
    issued. The function does \emph{not} auto-budget across chains and
    threads -- the user is responsible for sizing the two together.}

  \item{.backend}{character, selects the C implementation of the Gibbs
    sampler. The default, \code{"v6"}, is faster than the others, on one
    thread or many, and adds steps that improve mixing; see Details.
    \code{"classic"} is the single-threaded backend (\code{IDEAL.c})
    that was the only choice before version 1.6.0. The backends
    target the same posterior but produce different random draws, so
    use \code{.backend = "classic"} to reproduce results from earlier
    versions (except with \code{impute = TRUE}, where those versions had a
    bug). The remaining choices are intermediate rewrites, kept for
    comparison; \code{"v5"} is a multi-threaded OpenMP implementation of
    the classic sampler. The leading dot signals that the option set may
    change between releases.}

  \item{.augment}{\code{\link{logical}}, used only by
    \code{.backend = "v6"}. The default, \code{TRUE}, combines
    data-augmented Gibbs steps with Metropolis steps. \code{FALSE} uses
    the Metropolis steps alone: the same posterior, sampled about 20
    percent more efficiently for one-dimensional models of recent
    U.S. Houses, but less efficiently in most other settings; see
    Details.}
}

\details{The function fits a \code{d}+1 parameter item-response model to
  the roll call data object, so in one dimension the model reduces
  to the two-parameter item-response model popular in educational testing.
  See References.
  
  \strong{Identification}: The model parameters are \strong{not
    identified} without the user supplying some restrictions on the
    model parameters; i.e., translations, rotations and re-scalings of
    the ideal points are observationally equivalent, via offsetting
    transformations of the item parameters.  It is the user's
    responsibility to impose these identifying restrictions if
    desired. The following brief discussion provides some guidance.

  For one-dimensional models (i.e., \code{d=1}), a simple route to
  identification is the \code{normalize} option, by imposing the restriction that the means of the posterior densities of the ideal points (ability parameters) have mean zero and standard deviation one, across legislators (test-takers).  This normalization supplies
  \emph{local} identification (that is, identification up to a 180 degree rotation of
  the recovered dimension). 
  
  Near-degenerate \dQuote{spike} priors
  (priors with arbitrarily large precisions) or the
  \code{constrain.legis} option on any two legislators' ideal points
  ensures \emph{global} identification in one dimension.

  Identification in higher dimensions can be obtained by supplying
  fixed values for \code{d+1} legislators' ideal points, provided the
  supplied fixed points span a \code{d}-dimensional space (e.g., three
  supplied ideal points form a triangle in \code{d=2} dimensions), via
  the \code{\link{constrain.legis}} option. In this case the function
  defaults to vague normal priors on the unconstrained ideal points, but at each iteration the sampled
  ideal points are transformed back into the space of identified
  parameters, applying the linear transformation that maps the
  \code{d+1} fixed ideal points from their sampled values to their
  fixed values.  Alternatively, one can impose
  restrictions on the item parameters via
  \code{\link{constrain.items}}. See the examples in the documentation
  for the \code{\link{constrain.legis}} and
  \code{\link{constrain.items}}.

  Another route to identification is via \emph{post-processing}.  That
  is, the user can run \code{ideal} without any identification
  constraints. This does not pose any formal/technical problem in a
  Bayesian analysis.  The fact that the posterior density may have
  multiple modes doesn't imply that the posterior is improper or that
  it can't be explored via MCMC methods. -- but then use the function
  \code{\link{postProcess}} to map the MCMC output from the space of
  unidentified parameters into the subspace of identified parameters.
  See the example in the documentation for the
  \code{\link{postProcess}} function.

  When the \code{normalize} option is set to \code{TRUE}, an
  unidentified model is run, and the \code{ideal} object is
  post-processed with the \code{normalize} option, and then returned
  to the user (but again, note that the \code{normalize} option is
  only implemented for unidimensional models).
  
  \strong{Start values}.  Start values can be supplied by the user, or
  generated by the function itself. 

  The default method, corresponding to \code{startvals="eigen"}, first
  forms a \code{n}-by-\code{n} correlation matrix from the
  double-centered roll call matrix (subtracting row means, and column
  means, adding in the grand mean), and then extracts the first
  \code{d} principal components (eigenvectors), scaling the
  eigenvectors by the square root of their corresponding eigenvector.
  If the user is imposing constraints on ideal points (via
  \code{\link{constrain.legis}}), these constraints are applied to the
  corresponding elements of the start values generated from the
  eigen-decomposition.  Then, to generate start 
  values for the rollcall/item parameters, a series of
  \code{\link[=family]{binomial}} \code{\link[=glm]{glms}} are
  estimated (with a probit \code{\link[=make.link]{link}}), one for
  each rollcall/item, \eqn{j = 1, \ldots, m}.  The votes on the
  \eqn{j}-th rollcall/item are binary responses (presumed to be
  conditionally independent given each legislator's latent
  preference), and the (constrained or unconstrained) start values for
  legislators are used as predictors. The estimated coefficients from
  these probit models are used as start values for the item
  discrimination and difficulty parameters (with the intercepts from
  the probit GLMs multiplied by -1 so as to make those coefficients
  difficulty parameters).

  The default \code{eigen} method generates extremely good start
  values for low-dimensional models fit to recent U.S. congresses,
  where high rates of party line voting result in excellent fits from
  low dimensional models.

  The \code{svd} method is for data with many subjects, such as survey
  respondents or test-takers.  The start values are subjects' scores on
  the first \code{d} principal components of the votes (items), each
  centered and scaled, with missing votes set to zero after centering.
  The scores are scaled to have unit variance.  This does not require a
  \code{n}-by-\code{n} matrix.  Nor does it subtract subjects' means, as
  \code{eigen} does; when all items discriminate in the same direction,
  as in a test of ability, those means carry most of the information
  about the latent trait, and \code{svd} gives much better start values.
  When there are more than 1,000 subjects, \code{eigen} is slow and needs
  a lot of memory, and so \code{svd} is used in its place.

  The \code{random} method generates start values via iid sampling
  from a N(0,1) density, via \code{\link{rnorm}}, imposing any
  constraints that may have been supplied via
  \code{\link{constrain.legis}}, and then uses the probit method
  described above to get start values for the rollcall/item
  parameters.
  
  If \code{startvals} is a \code{list}, it must contain the named
  components \code{x} and/or \code{b}, or named components that
  (uniquely) begin with the letters \code{x} and/or \code{b}.  The
  component \code{x} must be a vector or a matrix of dimensions equal to
  the number of individuals (legislators) by \code{d}.  If supplied,
  \code{startvals$b} must be a matrix with dimension number of items
  (votes) by \code{d}+1.  The \code{x} and \code{b} components cannot
  contain \code{NA}.  If \code{x} is not supplied when \code{startvals}
  is a list, then start values are generated using the default
  \code{eiegn} method described above, and start values for the
  rollcall/item parameters are regenerated using the probit method,
  ignoring any user-supplied values in \code{startvals$b}.  That is,
  user-supplied values in \code{startvals$b} are only used when
  accompanied by a valid set of start values for the ideal points in
  \code{startvals$x}.

  \strong{Implementation via Data Augmentation}.  The MCMC algorithm
  for this problem consists of a Gibbs sampler for the ideal points
  (latent traits)
  and item parameters, conditional on latent data \eqn{y^*}, generated
  via a data augmentation (DA) step.  That is, following Albert (1992) and
  Albert and Chib (1993), if \eqn{y_{ij} = 1} we sample from the
  truncated normal density
  \deqn{y_{ij}^* \sim N(x_i' \beta_j - \alpha_j, 1)\mathcal{I}(y_{ij}^* \geq 0)}
  and for \eqn{y_{ij}=0} we sample 
  \deqn{y_{ij}^* \sim N(x_i' \beta_j - \alpha_j, 1)\mathcal{I}(y_{ij}^* < 0)}
  where \eqn{\mathcal{I}} is an indicator function evaluating to one
  if its argument is true and zero otherwise.  Given the
  latent \eqn{y^*}, the conditional distributions for \eqn{x} and
  \eqn{(\beta,\alpha)} are extremely simple to sample from; see the
  references for details.  

  This data-augmented Gibbs sampling strategy is easily implemented,
  but can sometimes require many thousands of samples in order to
  generate tolerable explorations of the posterior densities of the
  latent traits, particularly for legislators with short and/or
  extreme voting histories (the equivalent in the educational testing
  setting is a test-taker who gets almost every item right or wrong).

  \strong{Multiple chains}.  Setting \code{n.chains > 1} runs that many
  independent MCMC chains. Each chain has its own seed (derived from
  \code{seed} if supplied, otherwise drawn from R's RNG) and chains
  2...\code{n.chains} start from a \code{rnorm(., sd = chain.sd)}
  perturbation of the start values used for chain 1. Chains are
  dispatched concurrently via \code{\link[parallel]{mclapply}} (Unix) or
  a PSOCK \code{\link[parallel]{makeCluster}} (Windows), with up to
  \code{min(mc.cores, n.chains)} workers running at once. The return
  value is a list of \code{ideal} objects with class \code{"idealList"};
  use \code{\link{idealToMCMC}} to convert it to a \code{coda}
  \code{mcmc.list} for \code{\link[coda]{gelman.diag}} and similar
  diagnostics.

  \emph{The user is responsible
  for identification across chains}. Without identifying restrictions,
  separate chains can converge to different reflections, rotations and
  rescalings of the latent space, and naively pooling them is
  meaningless. As a convenience, when \code{d == 1} and
  \code{n.chains > 1} the function applies a sign-flip alignment to
  chains 2...\code{n.chains} based on the sign of
  \code{cor(xbar)} against chain 1; this resolves the polarity
  ambiguity but nothing more. For \code{d > 1}, no automatic alignment
  is performed -- supply identifying priors or use
  \code{\link{constrain.legis}} / \code{\link{constrain.items}} /
  \code{\link{postProcess}} to align chains \emph{ex post} before
  computing convergence diagnostics or pooling.

  \strong{Within-chain parallelism}.  When \code{.backend} is
  \code{"v5"} or \code{"v6"}, each chain may itself be parallelised across \code{n.threads} OpenMP
  threads. The total concurrent worker count is
  \code{min(mc.cores, n.chains) * n.threads}; the function warns if
  this exceeds \code{\link[parallel]{detectCores}(logical = FALSE)} but
  does not auto-budget. As a rule of thumb on a workstation, prefer
  \code{n.chains} workers up to the number of chains you actually want,
  and only then add threads per chain.

  \strong{Improved mixing}.  The default, \code{.backend = "v6"}, adds three steps
  to each iteration of the data-augmented Gibbs sampler. All leave the
  posterior distribution unchanged. (Under \code{use.voter} the
  excluded legislators do not inform the item parameters, so there is no
  single joint posterior, and results for those legislators can differ
  slightly between backends.) First, the latent responses for each
  item are rescaled by a random factor before the item parameters are
  sampled (Liu and Wu 1999); this step is skipped for items with
  non-zero prior means. Second, when \code{d = 1}, the ideal points and
  item parameters are jointly shifted and rescaled along the directions
  that leave the likelihood unchanged; this step is skipped if
  \code{use.voter} is supplied. Third, the ideal point of each
  legislator and the parameters of each item are given random-walk
  Metropolis updates with the latent responses integrated out. This
  matters most where nearly all votes are as the model predicts; the
  parameters concerned otherwise mix very slowly. The proposal distributions are tuned during the
  first \code{burnin} iterations (Vihola 2012) and then held fixed, so
  \code{burnin} should be at least a few hundred.
  \code{vignette("ideal-v6")} compares this backend with \code{"classic"}.

  \strong{Sampling without data augmentation}.  With
  \code{.augment = FALSE}, the \code{"v6"} backend never draws the latent
  responses. The ideal points and item parameters are updated only by
  the Metropolis steps and, when \code{d = 1}, the joint shift and
  rescaling. Each iteration is faster, but usually yields fewer
  effective draws. Consider it when \code{d = 1}, the legislature is
  large and nearly all votes are predictable: for the 115th to 117th
  U.S. Houses it gave about 20 percent more effective draws per second.
  With two dimensions or less predictable votes it was usually no
  better, and it was often 20 to 40 percent less efficient. It relies entirely on the
  proposals tuned during \code{burnin}, and in our tests sometimes needed a
  longer burn-in than the default sampler, so use several thousand
  burn-in iterations and check convergence.

  \strong{Assessing convergence}.  Trace plots, effective sample sizes
  and other convergence diagnostics should be computed for identified
  quantities. Without identifying restrictions, the location, scale and
  orientation of the ideal points (and, when \code{d > 1}, their relative
  stretch and shear) are determined only by the priors. The sampler can
  move slowly in those directions even when it is mixing well over the
  parameters the data do identify. Impose the restrictions first, via
  priors, \code{normalize = TRUE} (when \code{d = 1}) or
  \code{\link{postProcess}}.

  % The MCMC algorithm can generate better performance
  % via a parameter expansion strategy usually referred to as \emph{marginal
  % data augmentation} (e.g., van Dyk and Meng 2001).  The idea is to
  % introduce a additional working parameter into the MCMC sampler that
  % has the effect of improving the performance of the sampler in the
  % sub-space of parameters of direct interest.  In this case we
  % introduce a variance parameter \eqn{\sigma^2} for the latent data;
  % in the DA algorithm of Albert and Chib (1993) --- and in any conventional
  % probit analysis --- this parameter is set
  % to 1.0 for identification.  In the MDA approach we carry this
  % (unidentified) parameter into the DA stage of the algorithm with an
  % improper prior, \eqn{p(\sigma^2) \propto \sigma^{-2}},
  % generating \eqn{y^*} that exhibit bigger moves from iteration to
  % iteration, such that in turn the MCMC algorithm displays better
  % mixing with respect to the identified parameters of direct interest,
  % \eqn{x} and \eqn{(\beta,\alpha)} than the mixing obtained from
  % the Gibbs-with-DA MCMC algorithm.   The MDA algorithm is the default
  % in \code{ideal}, but Gibbs-with-DA can be implemented by setting
  % \code{mda=FALSE} in the call to \code{ideal}.
}
  
\value{When \code{n.chains == 1} (the default), a \code{\link{list}} of
  class \code{ideal} with named components as listed below. When
  \code{n.chains > 1}, a list of length \code{n.chains}, each element
  itself an \code{ideal} object as below; the outer list has class
  \code{"idealList"} and carries attributes \code{seeds} (the per-chain
  seeds used) and \code{n.chains}. Pass it to \code{\link{idealToMCMC}}
  to obtain a \code{coda} \code{mcmc.list}.
  
  \item{n}{\code{\link{numeric}}, integer, number of legislators in the
    analysis, after any subsetting via processing the \code{dropList}.}

  \item{m}{\code{\link{numeric}}, integer, number of rollcalls in roll
    call matrix, after any subsetting via processing the \code{dropList}.}

  \item{d}{\code{\link{numeric}}, integer, number of dimensions
    fitted.}

  \item{x}{a three-dimensional \code{\link{array}} containing the MCMC
    output with respect to the 
    the ideal point of each legislator in each dimension.
    The three-dimensional array is in iteration-legislator-dimension
    order.  The iterations run from \code{burnin} to \code{maxiter}, at
    an interval of \code{thin}.}

   \item{beta}{a three-dimensional \code{\link{array}} containing the
    MCMC output for the item parameters.  The three-dimensional array
    is in iteration-rollcall-parameter order.  The iterations run from
    \code{burnin} to \code{maxiter}, at an interval of \code{thin}.
    Each rollcall has \code{d+1} parameters, with the
    item-discrimination parameters stored first, in the first \code{d}
    components of the 3rd dimension of the \code{beta} array; the
    item-difficulty parameter follows in the final \code{d+1}
    component of the 3rd dimension of the \code{beta} array.}

  \item{xbar}{a \code{n} by \code{d} \code{\link{matrix}} containing the means of the
    MCMC samples for the ideal point of each legislator in each dimension,
    using iterations \code{burnin} to \code{maxiter}, at an interval of
    \code{thin}.}
  
  \item{betabar}{a \code{m} by \code{d+1} \code{\link{matrix}} containing the means of
    the MCMC samples for the item-specific parameters, using iterations
    \code{burnin} to \code{maxiter}, at an interval of \code{thin}.}

	\item{args}{calling arguments, evaluated in the frame calling \code{ideal}.}

  \item{call}{an object of class \code{\link{call}}, containing
    the arguments passed to \code{ideal} as unevaluated expressions or values (for functions arguments that evaluate to scalar integer or logical such as \code{maxiter}, \code{burnin}, etc).}
}

\references{
  Albert, James. 1992. Bayesian Estimation of normal ogive item
  response curves using Gibbs sampling. \emph{Journal of Educational
  Statistics}. 17:251-269.

  Albert, James H. and Siddhartha Chib.  1993.  Bayesian Analysis of
  Binary and Polychotomous Response Data.  \emph{Journal of the
  American Statistical Association}. 88:669-679.

  Clinton, Joshua, Simon Jackman and Douglas Rivers. 2004. The
  Statistical Analysis of Roll Call Data.  \emph{American Political
  Science Review}.  98:335-370.

  Jackman, Simon. 2009.  \emph{Bayesian Analysis for the Social
  Sciences}.  Wiley: Hoboken, New Jersey.

  Jessee, Stephen. 2016. (How) Can We Estimate the Ideology
  of Citizens and Political Elites on the Same Scale?
  \emph{American Journal of Political Science}.

  Liu, Jun S. and Ying Nian Wu. 1999. Parameter Expansion for Data
  Augmentation. \emph{Journal of the American Statistical
  Association}. 94:1264-1274.

  Patz, Richard J. and Brian W. Junker. 1999.  A Straightforward
  Approach to Markov Chain Monte Carlo Methods for Item Response
  Models. \emph{Journal of Education and Behavioral
  Statistics}. 24:146-178.
  
  Rivers, Douglas. 2003.  \dQuote{Identification of Multidimensional
  Item-Response Models.} Typescript.  Department of Political Science,
  Stanford University.

  van Dyk, David A and Xiao-Li Meng.  2001.  The art of data
  augmentation (with discussion).  \emph{Journal of Computational and
  Graphical Statistics}. 10(1):1-111.

  Vihola, Matti. 2012. Robust adaptive Metropolis algorithm with coerced
  acceptance rate. \emph{Statistics and Computing}. 22:997-1008.
}

\author{Simon Jackman \email{simon.jackman@canberra.edu.au}, with help from Christina
  Maimone and Alex Tahk.}

\seealso{
  \code{\link{rollcall}}, \code{\link{summary.ideal}},
  \code{\link{plot.ideal}}, \code{\link{predict.ideal}}.
  \code{\link{tracex}} for graphical display of MCMC iterative
  history.

  \code{\link{idealToMCMC}} converts the MCMC iterates in an
  \code{ideal} object to a form that can be used by the \code{coda} library.

  \code{\link{constrain.items}} and
  \code{\link{constrain.legis}} for implementing identifying
  restrictions.

  \code{\link{postProcess}} for imposing identifying restrictions
  \emph{ex post}.
  
  \code{\link[MCMCpack:MCMCirt1d]{MCMCirt1d}} and 
  \code{\link[MCMCpack:MCMCirtKd]{MCMCirtKd}} in the \pkg{MCMCpack}
  package provide similar functionality to \code{ideal}.
  
}

\examples{
\dontrun{
## long run, many iterations
data(s109)
n <- dim(s109$legis.data)[1]
x0 <- rep(0,n)
x0[s109$legis.data$party=="D"] <- -1
x0[s109$legis.data$party=="R"] <- 1

id1 <- ideal(s109,
             d=1,
             startvals=list(x=x0),
             normalize=TRUE,
             store.item=TRUE,
             maxiter=260E3,
             burnin=10E3,
             thin=100)

## Four parallel chains, each running on 2 OpenMP threads.
## Total worker demand is 4 * 2 = 8; on a machine
## with fewer than 8 physical cores a warning will be issued.
id4 <- ideal(s109,
             d = 1,
             startvals = list(x = x0),
             maxiter = 5000, burnin = 1000, thin = 50,
             store.item = TRUE,
             n.chains = 4L,
             mc.cores = 4L,
             n.threads = 2L,
             seed = 42L)

## Convergence diagnostics via coda
mcl <- idealToMCMC(id4)
coda::gelman.diag(mcl)
}
}
\keyword{models}

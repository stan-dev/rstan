# Accessing the contents of a stanfit object

This vignette demonstrates how to access most of data stored in a
stanfit object. A stanfit object (an object of class `"stanfit"`)
contains the output derived from fitting a Stan model using Markov chain
Monte Carlo or one of Stan’s variational approximations (meanfield or
full-rank). Throughout the document we’ll use the stanfit object
obtained from fitting the Eight Schools example model:

``` r

library(rstan)
fit <- stan_demo("eight_schools", refresh = 0)
```

    Trying to compile a simple C file

    Warning: There were 3 divergent transitions after warmup. See
    https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
    to find out why this is a problem and how to eliminate them.

    Warning: Examine the pairs() plot to diagnose sampling problems

``` r

class(fit)
```

    [1] "stanfit"
    attr(,"package")
    [1] "rstan"

## Posterior draws

There are several functions that can be used to access the draws from
the posterior distribution stored in a stanfit object. These are
`extract`, `as.matrix`, `as.data.frame`, and `as.array`, each of which
returns the draws in a different format.

  

#### extract()

The `extract` function (with its default arguments) returns a list with
named components corresponding to the model parameters.

``` r

list_of_draws <- extract(fit)
print(names(list_of_draws))
```

    [1] "mu"    "tau"   "eta"   "theta" "lp__" 

In this model the parameters `mu` and `tau` are scalars and `theta` is a
vector with eight elements. This means that the draws for `mu` and `tau`
will be vectors (with length equal to the number of post-warmup
iterations times the number of chains) and the draws for `theta` will be
a matrix, with each column corresponding to one of the eight components:

``` r

head(list_of_draws$mu)
```

    [1]  7.365344  7.882742  7.992457 15.285454  9.550364 10.787986

``` r

head(list_of_draws$tau)
```

    [1]  9.2427766  1.2012764  7.4379695  0.6257492 11.2824597  5.3448477

``` r

head(list_of_draws$theta)
```

              
    iterations      [,1]      [,2]      [,3]      [,4]       [,5]      [,6]
          [1,] 13.157870 13.298257 -2.289992  1.878298 -0.6546131  4.594901
          [2,]  7.637142  9.079197  7.350742  7.556852  9.5562911  8.655750
          [3,] 20.742676  9.816312  1.655685  5.112456  1.9583181  2.484844
          [4,] 15.653684 15.894259 15.839971 15.435261 15.9245802 14.602123
          [5,] 23.887730  9.914139 11.939444 30.885692  4.1746527 -3.309733
          [6,] 13.016795 11.586470 14.481537 10.397163  9.9068062 13.933227
              
    iterations      [,7]      [,8]
          [1,] 17.550043  8.276780
          [2,]  6.212305  9.399288
          [3,] 23.200951 23.255449
          [4,] 15.267893 16.982927
          [5,] 16.715488 11.537588
          [6,] 16.790289  3.045058

  

#### as.matrix(), as.data.frame(), as.array()

The `as.matrix`, `as.data.frame`, and `as.array` functions can also be
used to retrieve the posterior draws from a stanfit object:

``` r

matrix_of_draws <- as.matrix(fit)
print(colnames(matrix_of_draws))
```

     [1] "mu"       "tau"      "eta[1]"   "eta[2]"   "eta[3]"   "eta[4]"  
     [7] "eta[5]"   "eta[6]"   "eta[7]"   "eta[8]"   "theta[1]" "theta[2]"
    [13] "theta[3]" "theta[4]" "theta[5]" "theta[6]" "theta[7]" "theta[8]"
    [19] "lp__"    

``` r

df_of_draws <- as.data.frame(fit)
print(colnames(df_of_draws))
```

     [1] "mu"       "tau"      "eta[1]"   "eta[2]"   "eta[3]"   "eta[4]"  
     [7] "eta[5]"   "eta[6]"   "eta[7]"   "eta[8]"   "theta[1]" "theta[2]"
    [13] "theta[3]" "theta[4]" "theta[5]" "theta[6]" "theta[7]" "theta[8]"
    [19] "lp__"    

``` r

array_of_draws <- as.array(fit)
print(dimnames(array_of_draws))
```

    $iterations
    NULL

    $chains
    [1] "chain:1" "chain:2" "chain:3" "chain:4"

    $parameters
     [1] "mu"       "tau"      "eta[1]"   "eta[2]"   "eta[3]"   "eta[4]"  
     [7] "eta[5]"   "eta[6]"   "eta[7]"   "eta[8]"   "theta[1]" "theta[2]"
    [13] "theta[3]" "theta[4]" "theta[5]" "theta[6]" "theta[7]" "theta[8]"
    [19] "lp__"    

The `as.matrix` and `as.data.frame` methods essentially return the same
thing except in matrix and data frame form, respectively. The `as.array`
method returns the draws from each chain separately and so has an
additional dimension:

``` r

print(dim(matrix_of_draws))
print(dim(df_of_draws))
print(dim(array_of_draws))
```

    [1] 4000   19
    [1] 4000   19
    [1] 1000    4   19

By default all of the functions for retrieving the posterior draws
return the draws for *all* parameters (and generated quantities). The
optional argument `pars` (a character vector) can be used if only a
subset of the parameters is desired, for example:

``` r

mu_and_theta1 <- as.matrix(fit, pars = c("mu", "theta[1]"))
head(mu_and_theta1)
```

              parameters
    iterations        mu  theta[1]
          [1,]  7.649355 10.941466
          [2,]  8.600527  2.572230
          [3,]  9.060483 12.034821
          [4,]  3.410810  4.282737
          [5,] 12.473093 12.145019
          [6,]  1.495241  1.727657

  

## Posterior summary statistics and convergence diagnostics

Summary statistics are obtained using the `summary` function. The object
returned is a list with two components:

``` r

fit_summary <- summary(fit)
print(names(fit_summary))
```

    [1] "summary"   "c_summary"

In `fit_summary$summary` all chains are merged whereas
`fit_summary$c_summary` contains summaries for each chain individually.
Typically we want the summary for all chains merged, which is what we’ll
focus on here.

The summary is a matrix with rows corresponding to parameters and
columns to the various summary quantities. These include the posterior
mean, the posterior standard deviation, and various quantiles computed
from the draws. The `probs` argument can be used to specify which
quantiles to compute and `pars` can be used to specify a subset of
parameters to include in the summary.

For models fit using MCMC, also included in the summary are the Monte
Carlo standard error (`se_mean`), the effective sample size (`n_eff`),
and the R-hat statistic (`Rhat`).

``` r

print(fit_summary$summary)
```

                      mean    se_mean        sd        2.5%         25%
    mu         8.040609913 0.13251170 5.1919019  -1.7856555   4.7031820
    tau        6.619215244 0.16698906 5.5787442   0.2277050   2.5228994
    eta[1]     0.372829924 0.01500373 0.9403954  -1.4877325  -0.2662567
    eta[2]     0.001750894 0.01391059 0.8663571  -1.7253843  -0.5514253
    eta[3]    -0.167176346 0.01423702 0.9395560  -1.9253787  -0.8018752
    eta[4]    -0.019424983 0.01363347 0.8788267  -1.7769052  -0.5990127
    eta[5]    -0.354929436 0.01466477 0.8634942  -1.9883189  -0.9161769
    eta[6]    -0.214738124 0.01343848 0.9035024  -1.9067809  -0.8305141
    eta[7]     0.349788650 0.01495532 0.8929296  -1.4080672  -0.2418867
    eta[8]     0.067080895 0.01449335 0.9379575  -1.7792466  -0.5532042
    theta[1]  11.321662128 0.16451310 8.3998953  -2.2593005   5.7693928
    theta[2]   8.017425533 0.09052861 6.0115846  -3.6898467   4.1845208
    theta[3]   6.364211092 0.13621191 7.9382516 -10.9475358   2.1636160
    theta[4]   7.781492759 0.09817551 6.5298204  -5.7724854   3.8212042
    theta[5]   5.168645776 0.09721284 6.2139292  -8.1413395   1.3565530
    theta[6]   6.153377162 0.10485854 6.8018783  -8.1904033   2.0818381
    theta[7]  10.809885121 0.11749921 6.8719652  -0.7775973   6.1301684
    theta[8]   8.532717406 0.15270721 8.0584031  -7.1051041   3.8476025
    lp__     -39.528876808 0.06734665 2.5571846 -45.1765160 -41.0901593
                       50%         75%      97.5%    n_eff      Rhat
    mu         7.917032829  11.2695738  19.084257 1535.128 1.0055750
    tau        5.354260021   9.0893308  21.487524 1116.084 1.0019286
    eta[1]     0.377699722   1.0083223   2.162098 3928.459 1.0008347
    eta[2]     0.012361782   0.5673589   1.656627 3878.849 1.0021397
    eta[3]    -0.175964977   0.4583155   1.747389 4355.190 1.0003377
    eta[4]    -0.009863014   0.5738570   1.729928 4155.217 0.9998684
    eta[5]    -0.380279653   0.1760327   1.454282 3467.114 1.0016293
    eta[6]    -0.240183051   0.3881236   1.595100 4520.206 0.9998299
    eta[7]     0.356149179   0.9487297   2.077104 3564.863 0.9994603
    eta[8]     0.071759201   0.6845281   1.890165 4188.215 0.9995208
    theta[1]  10.092266267  15.7082893  31.355359 2607.034 1.0011183
    theta[2]   7.919281795  11.7660533  20.461282 4409.672 1.0006016
    theta[3]   6.758097277  11.0206543  22.178737 3396.406 0.9995865
    theta[4]   7.792540835  11.8534247  20.951148 4423.807 1.0006944
    theta[5]   5.569014100   9.4468166  16.057824 4085.877 1.0002595
    theta[6]   6.418907633  10.4463035  19.362006 4207.752 0.9994996
    theta[7]  10.226649659  14.7545695  25.846192 3420.519 1.0004209
    theta[8]   8.111047260  12.6948323  25.543879 2784.703 1.0013141
    lp__     -39.307641547 -37.7236978 -35.166266 1441.757 1.0000995

If, for example, we wanted the only quantiles included to be 10% and
90%, and for only the parameters included to be `mu` and `tau`, we would
specify that like this:

``` r

mu_tau_summary <- summary(fit, pars = c("mu", "tau"), probs = c(0.1, 0.9))$summary
print(mu_tau_summary)
```

            mean   se_mean       sd       10%      90%    n_eff     Rhat
    mu  8.040610 0.1325117 5.191902 1.6422326 14.41659 1535.128 1.005575
    tau 6.619215 0.1669891 5.578744 0.9845606 13.50734 1116.084 1.001929

Since `mu_tau_summary` is a matrix we can pull out columns using their
names:

``` r

mu_tau_80pct <- mu_tau_summary[, c("10%", "90%")]
print(mu_tau_80pct)
```

              10%      90%
    mu  1.6422326 14.41659
    tau 0.9845606 13.50734

  

## Sampler diagnostics

For models fit using MCMC the stanfit object will also contain the
values of parameters used for the sampler. The `get_sampler_params`
function can be used to access this information.

The object returned by `get_sampler_params` is a list with one component
(a matrix) per chain. Each of the matrices has number of columns
corresponding to the number of sampler parameters and the column names
provide the parameter names. The optional argument inc_warmup
(defaulting to `TRUE`) indicates whether to include the warmup period.

``` r

sampler_params <- get_sampler_params(fit, inc_warmup = FALSE)
sampler_params_chain1 <- sampler_params[[1]]
colnames(sampler_params_chain1)
```

    [1] "accept_stat__" "stepsize__"    "treedepth__"   "n_leapfrog__" 
    [5] "divergent__"   "energy__"     

To do things like calculate the average value of `accept_stat__` for
each chain (or the maximum value of `treedepth__` for each chain if
using the NUTS algorithm, etc.) the `sapply` function is useful as it
will apply the same function to each component of `sampler_params`:

``` r

mean_accept_stat_by_chain <- sapply(sampler_params, function(x) mean(x[, "accept_stat__"]))
print(mean_accept_stat_by_chain)
```

    [1] 0.8331724 0.9080202 0.8364056 0.9098125

``` r

max_treedepth_by_chain <- sapply(sampler_params, function(x) max(x[, "treedepth__"]))
print(max_treedepth_by_chain)
```

    [1] 5 4 4 4

  

## Model code

The Stan program itself is also stored in the stanfit object and can be
accessed using `get_stancode`:

``` r

code <- get_stancode(fit)
```

The object `code` is a single string and is not very intelligible when
printed:

``` r

print(code)
```

    [1] "data {\n  int<lower=0> J;          // number of schools\n  array[J] real y;               // estimated treatment effects\n  array[J] real<lower=0> sigma;  // s.e. of effect estimates\n}\nparameters {\n  real mu;\n  real<lower=0> tau;\n  vector[J] eta;\n}\ntransformed parameters {\n  vector[J] theta;\n  theta = mu + tau * eta;\n}\nmodel {\n  target += normal_lpdf(eta | 0, 1);\n  target += normal_lpdf(y | theta, sigma);\n}"
    attr(,"model_name2")
    [1] "schools"

A readable version can be printed using `cat`:

``` r

cat(code)
```

    data {
      int<lower=0> J;          // number of schools
      array[J] real y;               // estimated treatment effects
      array[J] real<lower=0> sigma;  // s.e. of effect estimates
    }
    parameters {
      real mu;
      real<lower=0> tau;
      vector[J] eta;
    }
    transformed parameters {
      vector[J] theta;
      theta = mu + tau * eta;
    }
    model {
      target += normal_lpdf(eta | 0, 1);
      target += normal_lpdf(y | theta, sigma);
    }

  

## Initial values

The `get_inits` function returns initial values as a list with one
component per chain. Each component is itself a (named) list containing
the initial values for each parameter for the corresponding chain:

``` r

inits <- get_inits(fit)
inits_chain1 <- inits[[1]]
print(inits_chain1)
```

    $mu
    [1] -1.805984

    $tau
    [1] 3.709496

    $eta
    [1] -0.8315136  0.7793653  0.3112285 -1.2241347  1.9311699 -1.7715798 -1.0577400
    [8]  1.3319387

    $theta
    [1] -4.8904808  1.0850681 -0.6514836 -6.3469073  5.3576824 -8.3776523 -5.7296666
    [8]  3.1348370

  

## (P)RNG seed

The `get_seed` function returns the (P)RNG seed as an integer:

``` r

print(get_seed(fit))
```

    [1] 346871191

  

## Warmup and sampling times

The `get_elapsed_time` function returns a matrix with the warmup and
sampling times for each chain:

``` r

print(get_elapsed_time(fit))
```

            warmup sample
    chain:1  0.018  0.014
    chain:2  0.018  0.018
    chain:3  0.019  0.016
    chain:4  0.021  0.020

# Chapter 12: Model Assessment and Predictive Model Checking

``` r

pdfplots <-FALSE # default: FALSE; set this to TRUE only if you like pdf figures
mcmcspeedup <- 10L # default: 1L; set this to something higher for fewer draws
seed <- 42 # for reproducibility
```

## Section 12.1: Beyond classical Bayesian model comparison

### Section 12.1.1: Schwarz criterion and BIC

#### Example 12.1: Labor market data: Bayesian variable selection using BIC

We return to the probit analysis of Example 11.11 and run variable
selection using the Schwarz criterion instead of the marginal
likelihood. We first implement this approach.

``` r

modsel_probit_BIC <- function(y, X, burnin = 1000L, M = 5000L) {
  N <- length(y)
  p <- ncol(X)

  gamma_post <- matrix(0L, nrow = M, ncol = p,
                       dimnames = list(NULL, colnames(X)))
  acc <- integer(length = M)

  gamma <- rep(1L, length.out = p)
  mod0 <- glm(y ~ X, family = binomial(link = "probit"))
  SC_old <- logLik(mod0) - log(N) * (p + 1) / 2

  for (m in seq_len(burnin + M)) {
    gamma_proposed <- gamma

    j <- sample(1:p, size = 1)
    gamma_proposed[j] <- 1 - gamma[j]

    X_gamma <- X[, gamma_proposed == 1]
    model <- glm(y ~ X_gamma, family = binomial(link = "probit"))
    SC_proposed <- logLik(model) - log(N) * (sum(gamma_proposed) + 1) / 2
    
    # Compute acceptance probability and decide on acceptance
    log_acc <- SC_proposed - SC_old

    if (log(runif(1)) < log_acc) {
      gamma <- gamma_proposed
      SC_old <- SC_proposed
      accept <- 1L
    } else {
      accept <- 0L
    }

    if (m > burnin) {
      gamma_post[m - burnin, ] <- gamma
      acc[m - burnin] <- accept
    }
  }
  return(list(gamma_post = gamma_post, acc = acc))
}
```

Next we load the data and add 5 irrelevant, standard normal regressors
as in Example 11.11. Then we run the algorithm.

``` r

library("BayesianLearningCode")
data("labor", package = "BayesianLearningCode")
y <- labor$income_1998 == "zero"
N <- length(y)
X_unemp <- with(labor, cbind(female = female,
                             age18 = 1998 - birthyear - 18,
                             wcollar = wcollar_1997,
                             unemp97 = income_1997 == "zero")) # regressor matrix
p_irrel <- 5
set.seed(seed)
X <- cbind(X_unemp, matrix(rnorm(p_irrel * N), ncol = p_irrel))
p <- ncol(X)
colnames(X)[ncol(X_unemp) + (1:p_irrel)] <-
  paste0("irrel", seq_len(p_irrel))

M <- 20000 / mcmcspeedup
res <- modsel_probit_BIC(y, X, M = M)
```

We determine the number of models visited during MCMC, the average model
complexity, i.e., the average number of covariates included in the
model, and show the posterior inclusion probabilities.

``` r

if (pdfplots) {
  pdf("12-1_1.pdf", width = 5, height = 6)
}
par(mfrow = c(1, 1), mar = c(2.5, 2.5, 1.5, .5), mgp = c(1.5, .5, 0))

gammas <- unique(res$gamma_post)
nrow(gammas)
#> [1] 21

k_gamma <- rowSums(res$gamma_post)
mean(k_gamma)
#> [1] 3.7335

# PIPs
colMeans(res$gamma_post)
#>  female   age18 wcollar unemp97  irrel1  irrel2  irrel3  irrel4  irrel5 
#>  0.8995  1.0000  0.7020  1.0000  0.0320  0.0085  0.0065  0.0710  0.0140
barplot(colMeans(res$gamma_post), col = "blue", names.arg = 1:p,
        xlab = "Covariate", ylab = "PIP")
```

![](Chapter12_files/figure-html/unnamed-chunk-5-1.png)

To determine the models visited most often we re-use a function which we
defined in Chapter 11.

``` r

number_draws <- function(gamma_post, models) {
  sapply(1:nrow(models), function(j)
    sum(apply(gamma_post, 1, function(x) identical(x, models[j,]))))
}
n_gamma <- number_draws(res$gamma_post, gammas)
io <- order(n_gamma, decreasing = TRUE)
knitr::kable(cbind(gammas, phat_gamma = n_gamma / M)[io[1:5], ],
             digits = c(rep(0, p), 4))
```

| female | age18 | wcollar | unemp97 | irrel1 | irrel2 | irrel3 | irrel4 | irrel5 | phat_gamma |
|-------:|------:|--------:|--------:|-------:|-------:|-------:|-------:|-------:|-----------:|
|      1 |     1 |       1 |       1 |      0 |      0 |      0 |      0 |      0 |     0.5915 |
|      1 |     1 |       0 |       1 |      0 |      0 |      0 |      0 |      0 |     0.2060 |
|      0 |     1 |       0 |       1 |      0 |      0 |      0 |      0 |      0 |     0.0580 |
|      1 |     1 |       1 |       1 |      0 |      0 |      0 |      1 |      0 |     0.0380 |
|      0 |     1 |       1 |       1 |      0 |      0 |      0 |      0 |      0 |     0.0255 |

### Section 12.1.2: Perspectives on Bayesian model comparison

\[no code\]

## Section 12.2: Comparative model assessment through predictive information criteria

### Section 12.2.1: Measuring predictive loss

\[no code\]

### Section 12.2.2: Akaike information criterion (AIC)

#### Example 12.2: U.S. GDP data: Choosing the model order via AIC and BIC

We need to re-load the function which creates the design matrix.

``` r

ARdesignmatrix <- function(dat, p = 1, conditioninglength = p) {
  d <- p + 1
  N <- length(dat) - p

  Xy <- matrix(NA_real_, N, d)
  Xy[, 1] <- 1
  for (i in seq_len(p)) {
    Xy[, i + 1] <- dat[(p + 1 - i) : (length(dat) - i)]
  }
  Xy[(1 + conditioninglength - p):N, , drop = FALSE]
}
```

Let’s load the data and compute log returns.

``` r

data("gdp", package = "BayesianLearningCode")
logret <- diff(log(gdp))
```

Now we compute five OLS estimates and the corresponding AICs and BICs.

``` r

AIC <- BIC <- rep(NA_real_, 5)
names(AIC) <- 0:4
for (i in seq_along(AIC)) {
  y <- tail(logret, -4)
  p <- i - 1     # lag length
  d <- i + 1     # total number of parameters
  N <- length(y) # number of data points used for estimation
  Xy <- ARdesignmatrix(logret, p, conditioninglength = 4)
  fit <- lm(y ~ Xy - 1)
  betahat <- coef(fit)
  sigma2hat <- sum(resid(fit)^2) / length(y)
  minus2timesloglikmax <- N * (1 + log(2 * pi)) + N * log(sigma2hat)
  AIC[i] <- minus2timesloglikmax + 2 * d      # equals built-in AIC(fit)
  BIC[i] <- minus2timesloglikmax + log(N) * d # equals built-in BIC(fit)
}
knitr::kable(rbind(AIC, BIC), digits = 2)
```

|     |        0 |        1 |        2 |        3 |        4 |
|:----|---------:|---------:|---------:|---------:|---------:|
| AIC | -1808.61 | -1828.87 | -1839.65 | -1837.66 | -1836.24 |
| BIC | -1801.15 | -1817.68 | -1824.72 | -1819.01 | -1813.86 |

#### Example 12.3: CHF exchange rate data: Testing normal vs. t using AIC and BIC

First we load the data and compute log returns.

``` r

data("exrates", package = "stochvol")
y <- 100 * diff(log(exrates$USD / exrates$CHF))
X <- 1
N <- length(y)
```

The maximum likelihood estimator for normal data is known in closed
form, while for the $`t`$ distribution we have to find it numerically.
Thus, we write a function first. To ensure positivity for our
parameter(s), we work on the log scale.

``` r

mle <- function(y, df = NULL) {
  # We first define the negative log likelihood function. If df is NULL,
  # par is expected to have two elements (logsigma and lognu), otherwise
  # just one (logsigma)
  nll <- function(y, par, df = NULL) {
    sigma <- exp(par[1])
    if (is.null(df)) nu <- exp(par[2]) else nu <- df
    -sum(dstudt(y, 0, sigma, nu, log = TRUE))
  }
  
  s <- sqrt(mean(y^2)) # starting value
  
  if (!is.null(df)) { # Case 1: df known/fixed
    fit <- optim(log(s), nll, y = y, df = df,
                 method = "BFGS", hessian = TRUE)
  } else { # Case 2: df is to be estimated
    d <- 7 # starting value
    fit <- optim(c(log(s), log(d)), nll, y = y,
                 method = "BFGS", hessian = TRUE)
  }

  list(muhat = 0,
       sigma2hat = exp(fit$par[1])^2,
       nuhat = if (is.null(df)) exp(fit$par[2]) else df,
       loglik = -fit$value, convergence = fit$convergence,
       hessian = fit$hessian)
}
```

Now we can compute the MLEs.

``` r

mles <- matrix(NA_real_, nrow = 3, ncol = 2)
colnames(mles) <- c("sigma2", "nu")
mles[1, "sigma2"] <- mean(y^2) # same as mle(y, df = Inf)$sigma2hat
mles[1, "nu"] <- Inf
mles[2, "sigma2"] <- mle(y, df = 7)$sigma2hat
mles[2, "nu"] <- 7
mles[3, "sigma2"] <- mle(y)$sigma2hat
mles[3, "nu"] <- mle(y)$nuhat
rownames(mles) <- c("Gaussian", "t_7", "t_nu")
knitr::kable(mles)
```

|          |    sigma2 |       nu |
|:---------|----------:|---------:|
| Gaussian | 0.5282659 |      Inf |
| t_7      | 0.3538938 | 7.000000 |
| t_nu     | 0.3408939 | 6.071004 |

And finally, we compute AIC and BIC.

``` r

res <- matrix(NA_real_, nrow = nrow(mles), ncol = 2)
colnames(res) <- c("AIC", "BIC")
rownames(res) <- c("Gaussian", "t_7", "t_nu")

for (i in seq_len(nrow(mles))) {
  ll <- sum(dstudt(y, 0, sqrt(mles[i, "sigma2"]), mles[i, "nu"], log = TRUE))
  if (rownames(res)[i] == "t_nu") d <- 2 else d <- 1
  res[i, "AIC"] <- -2 * ll + 2 * d
  res[i, "BIC"] <- -2 * ll + log(N) * d
}

knitr::kable(t(res), digits = 2)
```

|     | Gaussian |     t_7 |    t_nu |
|:----|---------:|--------:|--------:|
| AIC |  6906.93 | 6605.54 | 6605.59 |
| BIC |  6912.98 | 6611.59 | 6617.70 |

### Section 12.2.3: Deviance information criterion (DIC)

#### Example 12.6: CHF exchange rate data: Testing normal vs. t using DIC

We will store the MCMC draws of the three models in question.

``` r

draws <- vector("list", 3)
```

Under the zero-mean Gaussian model, the posterior of $`\sigma^2`$ is
inverse gamma, and we can easily draw from it.

``` r

set.seed(seed)
c0 <- 2.5
C0 <- 1.5

SSR <- sum(y^2)
cN <- c0 + N / 2
CN <- C0 + SSR / 2

# number of draws
M <- 100000 / mcmcspeedup

# thinning to save some computer memory (1 = no thinning)
thin <- 1

draws[[1]]$sigma2s <- rinvgamma(M / thin, cN , CN)
draws[[1]]$nus <- Inf
```

Under the t distribution with 7 degrees of freedom, the posterior of
$`\sigma^2`$ is not available in closed form, but we can draw from it
using data augmentation.

``` r

sampler <- function(y, M, burnin, c0, C0, nu, startsigma2 = var(y), thin = 1L) {
  # starting value for sigma2
  sigma2 <- startsigma2

  # pre-compute cN
  N <- length(y)
  cN <- c0 + N / 2

  # allocate space for storing the draws
  draws <- list()
  draws$sigma2s <- rep(NA_real_, M)
  draws$nus <- rep(nu, M)
  draws$ws <- matrix(NA_real_, nrow = M, ncol = N)
 
  for (m in 1:(burnin + M)) {
    # sample w (W-DA)
    w <- rgamma(N, (nu + 1) /2, (nu + y^2 / sigma2) / 2)
    
    # sample sigma^2 from its full conditional (S-DA)
    CN <- C0 + crossprod(sqrt(w) * y) / 2
    sigma2 <- rinvgamma(1, cN, CN)

    # store the results
    if (m > burnin && (m - burnin) %% thin == 0L) {
      draws$sigma2s[(m - burnin) / thin] <- sigma2
      draws$ws[(m - burnin) / thin, ] <- w
    }
  }
  draws
}
```

Now we can run the sampler.

``` r

burnin <- 100
nu <- 7
draws[[2]] <- sampler(y, M, burnin, c0, C0, nu)
```

For sampling also the degrees of freedom under an exponential prior, we
re-run the sampler from Example 8.16, but this time without an
intercept.

``` r

sampler2 <- function(y, M, burnin, c0, C0, lambda, startsigma2 = var(y),
                     startnu = 7, cnu = 0.3, thin = 1L) {
  # log likelihood
  loglik <- function(y, sigma2, nu) {
    sum(dstudt(y, 0, sqrt(sigma2), df = nu, log = TRUE))
  }

  # Some pre-computations
  N <- length(y)
  cN <- c0 + N / 2
  
  # allocate space for storing the draws
  draws <- list()
  draws$nus <- draws$sigma2s <- rep(NA_real_, M / thin)
  draws$ws <- matrix(NA_real_, nrow = M / thin, ncol = N)

  # starting value for sigma2 and nu
  sigma2 <- startsigma2
  nu <- startnu

  accepts <- 0L
  for (m in 1:(burnin + M)) {
    # sample nu (N-MH)
    nuprop <- exp(rnorm(1, log(nu), cnu))
    logR <- loglik(y, sigma2, nuprop) -
            loglik(y, sigma2, nu) +
            dexp(nuprop, lambda, log = TRUE) -
            dexp(nu, lambda, log = TRUE) +
            log(nuprop) -
            log(nu)
  
    if (log(runif(1)) < logR) {
      nu <- nuprop
      if (m > burnin) accepts <- accepts + 1L
    }
    
    # sample w (W-DA)
    w <- rgamma(N, (nu + 1) /2, (nu + y^2 / sigma2) / 2)
  
    # sample sigma^2 (S-DA)
    CN <- C0 + crossprod(sqrt(w) * y) / 2
    sigma2 <- rinvgamma(1, cN, CN)

    # store the results
    if (m > burnin && (m - burnin) %% thin == 0L) {
      draws$sigma2s[(m - burnin) / thin] <- sigma2
      draws$nus[(m - burnin) / thin] <- nu
      draws$ws[(m - burnin) / thin, ] <- w
    }
  }
  list(draws = draws, acceptrate = accepts / M)
}
```

Now we can run the sampler.

``` r

lambda <- 1 / 7
res <- sampler2(y, M, burnin, c0, C0, lambda)
draws[[3]] <- res$draws
print(res$acceptrate)
#> [1] 0.2928
```

We can now estimate the DIC from the draws. First, we define the
deviance function $`D`$.

``` r

loglik <- function(y, sigma2, nu) {
  sum(dstudt(y, 0, sqrt(sigma2), df = nu, log = TRUE))
}

D_nonvec <- function(y, sigma2, nu) -2 * loglik(y, sigma2, nu)
D <- Vectorize(D_nonvec, c("sigma2", "nu"))
```

Before we move on, let us define a function that sorts a vector into
batches, and another one which computes the batch-wise means. That way,
we can numerically gauge the precision of our estimates.

``` r

batches <- function(x, amount = 10) {
  stopifnot(length(x) == 1L || length(x) %% amount == 0L)
  matrix(x, ncol = amount)
}

batchMeans <- function(x, amount = 10) {
  colMeans(batches(x, amount = amount))
}

batchMedians <- function(x, amount = 10) {
  apply(batches(x, amount = amount), 2, median)
}
```

Now, we estimate the average deviance, the deviance of the posterior
averages, the effective number of parameters, and, finally, DIC.

``` r

res <- array(NA_real_, c(3, 4, 10))
colnames(res) <- c("DIC", "avgD", "Davg", "pd")
for (i in 1:nrow(res)) {
  d <- draws[[i]]
  res[i, "avgD", ] <- batchMeans(D(y, d$sigma2s, d$nus))
  res[i, "Davg", ] <- D(y, batchMeans(d$sigma2s), batchMeans(d$nus))
  res[i, "pd", ] <-  res[i, "avgD", ] - res[i, "Davg", ]
  res[i, "DIC", ] <- res[i, "avgD", ] + res[i, "pd", ]
}
mins <- apply(res, 1:2, min)
maxs <- apply(res, 1:2, max)
out <- matrix(paste0("[", roun(mins, 2), ", ", roun(maxs, 2), "]"),
              nrow = dim(res)[1])
colnames(out) <- colnames(res)
rownames(out) <- c("Gaussian", "t_7", "t_nu")
knitr::kable(out)
```

|  | DIC | avgD | Davg | pd |
|:---|:---|:---|:---|:---|
| Gaussian | \[6906.83, 6907.09\] | \[6905.88, 6906.01\] | \[6904.93, 6904.94\] | \[0.95, 1.08\] |
| t_7 | \[6605.36, 6605.68\] | \[6604.45, 6604.62\] | \[6603.54, 6603.56\] | \[0.91, 1.06\] |
| t_nu | \[6605.25, 6606.22\] | \[6603.43, 6603.92\] | \[6601.61, 6601.76\] | \[1.80, 2.31\] |

For the Gaussian model (only), we can compute the DIC in closed form.

``` r

cN <- c0 + N / 2
CN <- C0 + SSR / 2
Davg <- N * log(2 * pi * CN / (cN - 1)) + (cN - 1) * SSR / CN
avgD <- N * (log(2 * pi * CN) - digamma(cN)) + SSR * cN / CN
pd <- avgD - Davg
# Explicitly: N * (log(cN - 1) - digamma(cN)) + SSR / CN
DIC <- avgD + pd
# N * log(2 * pi * CN * (cN - 1)) - 2 * N * digamma(cN) + (cN + 1) * SSR / CN
knitr::kable(cbind(DIC, avgD, Davg, pd))
```

|      DIC |     avgD |     Davg |       pd |
|---------:|---------:|---------:|---------:|
| 6906.922 | 6905.925 | 6904.927 | 0.997449 |

#### Example 12.9: CHF exchange rate data: Estimating the conditional DIC from posterior draws

We begin by defining the log conditional likelihood and the log
augmented (“complete-data”) likelihood, as well as the joint posterior.

``` r

logcondlik <- function(y, sigma2, nu, w) {
  sum(dnorm(y, 0, sqrt(sigma2 / w), log = TRUE))
}

logauglik <- function(y, sigma2, nu, w) {
  logcondlik(y, sigma2, nu, w) + sum(dgamma(w, nu / 2, nu / 2, log = TRUE))
}

logpost_joint <- function(y, sigma2, nu, w, c0, C0, lambda) {
  logauglik(y, sigma2, nu, w) + dinvgamma(sigma2, c0, C0, log = TRUE) +
    dexp(nu, lambda, log = TRUE)
}
```

For $`\nu = 7`$ and $`\sigma^2 = 0.354`$ fixed, draws for the $`w_i`$s
are easily available, and we can estimate the quantities of interest via
(standard) Monte Carlo.

``` r

N <- length(y)
nu <- 7
sigma2 <- 0.354
w <- matrix(rgamma(N * M, (nu + 1) /2, (nu + y^2 / sigma2) / 2), M, N,
            byrow = TRUE)

alllogcondlik <- apply(w, 1, function(wm) logcondlik(y, sigma2, nu, wm))

avgcondD <- -2 * batchMeans(alllogcondlik)
wmeans <- apply(w, 2, batchMeans)
estcondD <- sapply(seq_len(nrow(wmeans)), function(j) {
  -2 * logcondlik(y, sigma2, nu, wmeans[j, ])
})

pd_C <- avgcondD - estcondD
DIC_C <- avgcondD + pd_C
print(range(avgcondD))
#> [1] 6120.433 6123.126
```

Because the $`w_i`$ are independent gamma variables given $`y_i`$, the
conditional DIC is also available in closed form, which provides a
check.

``` r

a <- (nu + 1) / 2
b <- (nu + y^2 / sigma2) / 2
Ew <- a / b
Elogw <- digamma(a) - log(b)
avgcondD_exact <- -2 * sum(-log(2 * pi * sigma2) / 2 + Elogw / 2 -
                             Ew * y^2 / (2 * sigma2))
estcondD_exact <- -2 * logcondlik(y, sigma2, nu, Ew)
pd_C_exact <- avgcondD_exact - estcondD_exact
```

The same can be done with other point estimates of $`w`$. For instance,
the posterior median (the average deviance is the same as above).

``` r

wmedians <- apply(w, 2, batchMedians)
estcondD_med <- sapply(seq_len(nrow(wmedians)), function(j) {
  -2 * logcondlik(y, sigma2, nu, wmedians[j, ])
})

pd_C_med <- avgcondD - estcondD_med
DIC_C_med <- avgcondD + pd_C_med
```

Or the mode, approximated by the draw with the highest posterior
density. Given $`\nu`$ and $`\sigma^2`$, the posterior density of $`w`$
is proportional to the augmented likelihood. We pick the best draw
within each batch.

``` r

alllogauglik <- apply(w, 1, function(wm) logauglik(y, sigma2, nu, wm))
MAPind <- apply(batches(alllogauglik), 2, which.max)
estcondD_map <- -2 * batches(alllogcondlik)[cbind(MAPind, seq_along(MAPind))]

pd_C_map <- avgcondD - estcondD_map
DIC_C_map <- avgcondD + pd_C_map
```

The exact median and mode of the gamma distributions are available as
well.

``` r

w_median_exact <- qgamma(0.5, a, b)
w_mode_exact <- (nu - 1) / (nu + y^2 / sigma2)
estcondD_exact_pt <- c(
  median = -2 * logcondlik(y, sigma2, nu, w_median_exact),
  mode = -2 * logcondlik(y, sigma2, nu, w_mode_exact)
)
```

We summarize the results. The exact values are shown first, followed by
the range of the Monte Carlo estimates over the ten batches.

``` r

rng <- function(x) paste0("[", roun(min(x), 2), ", ", roun(max(x), 2), "]")

exactD <- c(estcondD_exact, estcondD_exact_pt)
exactpd <- avgcondD_exact - exactD
exactDIC <- avgcondD_exact + exactpd
estD <- list(estcondD, estcondD_med, estcondD_map)

out <- rbind(
  roun(exactD, 2),
  sapply(estD, rng),
  roun(exactpd, 2),
  sapply(estD, function(e) rng(avgcondD - e)),
  roun(exactDIC, 2),
  sapply(estD, function(e) rng(2 * avgcondD - e))
)
colnames(out) <- c("mean", "median", "mode")
rownames(out) <- c("D evaluated at truth", "D evaluated at estimator",
                   "penalty term", "estimated penalty term",
                   "DIC", "estimated DIC")
knitr::kable(out, align = "c")
```

|  | mean | median | mode |
|:---|:--:|:--:|:--:|
| D evaluated at truth | 5712.66 | 5723.86 | 5831.04 |
| D evaluated at estimator | \[5712.23, 5714.97\] | \[5723.38, 5727.17\] | \[6033.18, 6116.68\] |
| penalty term | 408.62 | 397.43 | 290.24 |
| estimated penalty term | \[408.02, 408.82\] | \[395.61, 398.07\] | \[4.20, 89.94\] |
| DIC | 6529.91 | 6518.71 | 6411.53 |
| estimated DIC | \[6528.55, 6531.28\] | \[6516.56, 6520.49\] | \[6125.08, 6213.07\] |

#### Example 12.10: CHF exchange rate data: Testing normal vs. Student t using hierarchical DIC

Before computing conditional and augmented DICs, we implement a simple
(block) coordinate ascent algorithm to find the joint mode of the
posterior: the conditional modes of the $`w_i`$s and of $`\sigma^2`$ are
available in closed form, and $`\nu`$ is updated through a
one-dimensional numerical maximization. Note that we currently ignore a
potential singularity when the $`w_i`$s approach 0.

``` r

# If nu is supplied, it is held fixed and only (w, sigma2) is optimized.
joint_mode <- function(y, c0, C0, lambda, nu = NULL, tol = 1e-10,
                       maxit = 10000L) {
  fixed_nu <- !is.null(nu)
  if (!fixed_nu) nu <- 7
  sigma2 <- mean(y^2)
  lp_old <- -Inf
  for (it in seq_len(maxit)) {
    # Mode of w_i | y_i, sigma2, nu ~ Gamma((nu + 1) / 2, (nu + y_i^2 / sigma2) / 2)
    w <- (nu - 1) / (nu + y^2 / sigma2)
    # Mode of sigma2 | y, w
    sigma2 <- (C0 + sum(w * y^2) / 2) / (c0 + 1 + length(y) / 2)
    # Mode of nu | w (the objective is concave in nu)
    if (!fixed_nu) {
      nu <- exp(optimize(
        function(u) logpost_joint(y, sigma2, exp(u), w, c0, C0, lambda),
        log(c(1 + 1e-6, 1e6)), maximum = TRUE, tol = 1e-10)$maximum)
    }
    lp <- logpost_joint(y, sigma2, nu, w, c0, C0, lambda)
    if (lp - lp_old < tol * (1 + abs(lp))) break
    lp_old <- lp
  }
  list(sigma2 = sigma2, nu = nu, w = w, logpost = lp, iterations = it)
}

modes <- list(joint_mode(y, c0, C0, lambda, nu = 7),
              joint_mode(y, c0, C0, lambda))
knitr::kable(data.frame(model = c("t_7", "t_nu"),
                        sigma2 = sapply(modes, `[[`, "sigma2"),
                        nu = sapply(modes, `[[`, "nu"),
                        logpost = sapply(modes, `[[`, "logpost"),
                        iterations = sapply(modes, `[[`, "iterations")),
             digits = 3)
```

| model | sigma2 |      nu |   logpost | iterations |
|:------|-------:|--------:|----------:|-----------:|
| t_7   |  0.231 |     7.0 | -3497.511 |         12 |
| t_nu  |  0.527 | 10979.8 |  5608.022 |          7 |

Now we can compute the conditional and the augmented DIC. We explore
several variants. First, we use the posterior draw with the highest
density as a MAP approximation. Second, as this MAP approximation is
possibly rather bad (remember that we are trying to find the maximum of
a high-dimensional function), we also consider the mode found through
the (block) coordinate ascent algorithm above. Third and fourth, we
consider the posterior mean and median, approximated through the
empirical mean and median of the posterior draws, respectively.

To compare the four plug-in points directly, we collect the conditional
and the augmented DIC (and the corresponding $`p_D`$) in one table. The
entries are the ranges over the ten batches.

``` r

dic_plugin <- function(i, nb = 10L) {
  d <- draws[[i + 1]]

  # Log conditional and augmented likelihood at all posterior draws
  alllogcondlik <- sapply(seq_along(d$sigma2s), function(j) {
    logcondlik(y, d$sigma2s[j], d$nus[j], d$ws[j, ])
  })
  alllogauglik <- sapply(seq_along(d$sigma2s), function(j) {
    logauglik(y, d$sigma2s[j], d$nus[j], d$ws[j, ])
  })
  avgcondD <- -2 * batchMeans(alllogcondlik)
  avgaugD <- -2 * batchMeans(alllogauglik)

  # Deviances at plug-in values (one value per batch)
  deviances <- function(sigma2, nu, w) {
    list(C = sapply(seq_len(nb), function(j)
           -2 * logcondlik(y, sigma2[j], nu[j], w[j, ])),
         A = sapply(seq_len(nb), function(j)
           -2 * logauglik(y, sigma2[j], nu[j], w[j, ])))
  }

  # Draw with highest joint posterior density within each batch
  alllogpost <- alllogauglik + dinvgamma(d$sigma2s, c0, C0, log = TRUE) +
    dexp(d$nus, lambda, log = TRUE)
  MAPind <- apply(batches(alllogpost), 2, which.max)
  idx <- MAPind + (seq_len(nb) - 1L) * (length(d$sigma2s) / nb)

  mode <- modes[[i]]
  plugins <- list(
    "MAP draw" = deviances(d$sigma2s[idx], d$nus[idx], d$ws[idx, , drop = FALSE]),
    "joint mode" = deviances(rep(mode$sigma2, nb), rep(mode$nu, nb),
                             matrix(mode$w, nb, length(y), byrow = TRUE)),
    "posterior mean" = deviances(batchMeans(d$sigma2s), batchMeans(d$nus),
                                 apply(d$ws, 2, batchMeans)),
    "posterior median" = deviances(batchMedians(d$sigma2s), batchMedians(d$nus),
                                   apply(d$ws, 2, batchMedians))
  )

  do.call(rbind, lapply(plugins, function(p) {
    vals <- cbind(DIC_C = 2 * avgcondD - p$C, pd_C = avgcondD - p$C,
                  DIC_A = 2 * avgaugD - p$A, pd_A = avgaugD - p$A)
    paste0("[", roun(apply(vals, 2, min)), ", ", roun(apply(vals, 2, max)), "]")
  }))
}

out <- rbind(dic_plugin(1), dic_plugin(2))
colnames(out) <- c("DIC_C", "pd_C", "DIC_A", "pd_A")
rownames(out) <- paste0(rep(c("MAP draw", "joint mode", "mean", "median"), 2),
                        ": ", rep(c("t_7", "t_nu"), each = 4))
n <- nrow(out) / 2
knitr::kable(out[as.vector(rbind(seq_len(n), (n + 1):(2 * n))), ])
```

|  | DIC_C | pd_C | DIC_A | pd_A |
|:---|:---|:---|:---|:---|
| MAP draw: t_7 | \[6125, 6232\] | \[4, 108\] | \[10705, 10784\] | \[228, 309\] |
| MAP draw: t_nu | \[5902, 6092\] | \[-180, 12\] | \[11280, 11593\] | \[593, 860\] |
| joint mode: t_7 | \[6779, 6785\] | \[658, 662\] | \[13956, 13971\] | \[3484, 3492\] |
| joint mode: t_nu | \[5255, 5282\] | \[-824, -810\] | \[35729, 35831\] | \[25043, 25094\] |
| mean: t_7 | \[6529, 6533\] | \[408, 409\] | \[12918, 12931\] | \[2446, 2454\] |
| mean: t_nu | \[6540, 6545\] | \[452, 463\] | \[13077, 13106\] | \[2366, 2390\] |
| median: t_7 | \[6518, 6522\] | \[396, 399\] | \[13365, 13377\] | \[2893, 2899\] |
| median: t_nu | \[6524, 6530\] | \[436, 447\] | \[13556, 13615\] | \[2831, 2885\] |

Only the posterior mean and the posterior median give stable and
plausible results for both models; the MAP draw is very noisy across
batches with $`p_D^C`$ close to zero or negative, and the joint mode
found through optimization inflates $`p_D`$ for $`t_7`$ and is
degenerate for $`t_\nu`$.

### Section 12.2.4: Widely applicable information criterion (WAIC)

#### Example 12.?: CHF exchange rate data: Testing normal vs. t using WAIC

``` r

resWAIC <- array(NA_real_, c(3, 6, 10))
colnames(resWAIC) <-
  c("WAIC", "Dbiased", "phat", "WAIC_C", "Dbiased_C", "phat_C")
logpredlik <- Ehat <- Vhat <- logcondpredlik <- condEhat <- condVhat <-
  matrix(NA_real_, length(y), dim(resWAIC)[3])
for (i in 1:nrow(resWAIC)) {
  d <- draws[[i]]
  for (j in seq_along(y)) {
    logpredlikdraws <- dstudt(y[j], 0, sqrt(d$sigma2s), d$nus, log = TRUE)
    logpredlik[j, ] <- apply(batches(logpredlikdraws), 2, logmeanexp)
    Ehat[j, ] <- batchMeans(logpredlikdraws)
    Vhat[j, ] <- batchMeans(logpredlikdraws^2) - Ehat[j ,]^2
    if (i >= 2L) { # also evaluate the log conditional predictive likelihood
      logcondpredlikdraws <- dnorm(y[j], 0, sqrt(d$sigma2s / d$ws[, j]),
                                   log = TRUE)
      logcondpredlik[j, ] <- apply(batches(logcondpredlikdraws), 2, logmeanexp)
      condEhat[j, ] <- batchMeans(logcondpredlikdraws)
      condVhat[j, ] <- batchMeans(logcondpredlikdraws^2) - condEhat[j ,]^2
    }
  }
  resWAIC[i, "Dbiased", ] <- -2 * colSums(logpredlik)
  resWAIC[i, "phat", ] <- colSums(Vhat)
  resWAIC[i, "WAIC", ] <- resWAIC[i, "Dbiased", ] + 2 * resWAIC[i, "phat", ]
  if (i >= 2L) { # also evaluate the log conditional predictive likelihood
    resWAIC[i, "Dbiased_C", ] <- -2 * colSums(logcondpredlik)
    resWAIC[i, "phat_C", ] <- colSums(condVhat)
    resWAIC[i, "WAIC_C", ] <-
      resWAIC[i, "Dbiased_C", ] + 2 * resWAIC[i, "phat_C", ]
  }
}
mins <- apply(resWAIC, 1:2, min)
maxs <- apply(resWAIC, 1:2, max)
s <- c(1, 3:4, 6)
out <- matrix(paste0("[", roun(mins[, s], 2), ", ", roun(maxs[, s], 2), "]"),
              nrow = dim(resWAIC)[1])
out[out == "[NA, NA]"] <- ""
colnames(out) <- colnames(resWAIC)[s]
rownames(out) <- c("Gaussian", "t_7", "t_nu")
knitr::kable(out)
```

|  | WAIC | phat | WAIC_C | phat_C |
|:---|:---|:---|:---|:---|
| Gaussian | \[6910.80, 6911.71\] | \[4.81, 5.49\] |  |  |
| t_7 | \[6605.37, 6605.70\] | \[0.92, 1.07\] | \[6484.32, 6489.21\] | \[302.16, 304.67\] |
| t_nu | \[6605.62, 6606.82\] | \[2.17, 2.86\] | \[6467.52, 6479.88\] | \[322.02, 326.31\] |

For the Gaussian model (only), we can compute the WAIC in closed form.

``` r

log_pred <- lgamma(cN + 0.5) -
  lgamma(cN) -
  0.5 * log(2 * pi * CN) -
  (cN + 0.5) * log(1 + y^2 / (2 * CN))

lppd <- sum(log_pred)

S2 <- sum(y^2)
S4 <- sum(y^4)

(pWAIC <- 0.25 * (N * psigamma(cN, deriv = 1) + cN * S4 / CN^2 - 2 * S2 / CN))
#> [1] 5.049913

kurtosis <- N * sum(y^4) / sum(y^2)^2
(kurtosis - 1) / 2
#> [1] 5.059983

(WAIC <- -2 * (lppd - pWAIC))
#> [1] 6911.056
```

## Section 12.3: Comparative model assessment through scoring rules

### Section 12.3.1: Log predictive density scores

#### Example 12.?: CHF exchange rate data: Testing normal vs. t using LPDS

First, we define our expanding estimation window.

``` r

trainends <- seq(2000, length(y) - 1)
```

Now we run the prediction on the expanding window and evaluate the
one-step ahead predictive likelihood. For the normal model, this can be
done analytically, for the Student t model (both with nu fixed and
otherwise), we need MCMC draws.

Note that we used a “warm start” in the sense that the last posterior
draw from previous runs are used as starting values for consecutive
runs.

``` r

nu <- 7
c10 <- c30 <- 2.5
C10 <- C30 <- 1.5

set.seed(seed)
M <- 1000 / mcmcspeedup
burnin <- 100 / mcmcspeedup

startsigma2_nufix <- var(y[seq_len(trainends[1])]) * (nu - 2) / nu
startsigma2_nuest <- startsigma2_nufix
startnu <- nu

nudraws <- matrix(NA_real_, nrow = M, ncol = length(trainends))

LPDS <- matrix(NA_real_, 3, length(trainends))
for (i in seq_along(trainends)) {
  ytrain <- y[seq_len(trainends[i])]
  Ntrain <- length(ytrain)
  ytest <- y[trainends[i] + 1]
  
  # Normal model
  c1N <- c10 + 0.5 * Ntrain
  C1N <- C10 + 0.5 * sum(ytrain^2)
  LPDS[1, i] <- dstudt(ytest, 0, sqrt(C1N / c1N), 2 * c1N, log = TRUE)
  
  # Student t model (nu fixed at 7)
  draws <- sampler(ytrain, M, burnin, c30, C30, nu,
                   startsigma2 = startsigma2_nufix)
  logpreddraws <- dstudt(ytest, 0, sqrt(draws$sigma2s), draws$nus, log = TRUE)
  LPDS[2, i] <- logmeanexp(logpreddraws)
  startsigma2_nufix <- tail(draws$sigma2s, 1)
  
  # Student t model (nu unknown)
  res <- sampler2(ytrain, M, burnin, c30, C30, lambda,
                  startsigma2 = startsigma2_nuest, startnu = startnu)
  draws <- res$draws
  logpreddraws <- dstudt(ytest, 0, sqrt(draws$sigma2s), draws$nus, log = TRUE)
  LPDS[3, i] <- logmeanexp(logpreddraws)
  startsigma2_nuest <- tail(draws$sigma2s, 1)
  startnu <- tail(draws$nus, 1)
  nudraws[, i] <- draws$nus # Store all nu draws for later comparison
}
```

Now we compare and visualize.

``` r

xs <- trainends + 1

plot(xs, y[xs], col = "darkgrey", xlab = "Time", ylab = "", yaxt = "n",
     type = "l")
axis(4, col = "darkgrey", col.axis = "darkgrey")
mtext("CHF-USD log returns (in %)", side = 4, line = 1.7, col = "darkgrey")

par(new = TRUE)
logBF <- LPDS[2, ] - LPDS[1, ]
cumlogBF <- cumsum(logBF)
cols <- rgb(logBF < 0, 0, logBF > 0, .5)
plot(xs, cumlogBF, col = cols, axes = FALSE, xlab = "", ylab = "", pch = 16)
cols[abs(logBF) < 0.03 * abs(cumlogBF[length(cumlogBF)])] <- NA
segments(xs[-length(xs)], cumlogBF[-length(cumlogBF)], xs[-1], cumlogBF[-1],
         col = cols[-1], lwd = 2)
axis(2)
mtext(expression("Cumulative " * log ~ BF[3:1]), side = 2, line = 1.7)
legend("topleft",
       legend = list(
         bquote(widehat(plain(LPDS))[t](M[3]) > widehat(plain(LPDS))[t](M[1]) ~
                "(" * .(round(100 * mean(logBF > 0))) * "%)"),
         bquote(widehat(plain(LPDS))[t](M[3]) < widehat(plain(LPDS))[t](M[1]) ~
                "(" * .(round(100 * mean(logBF < 0))) * "%)")),
       col = rgb(c(0, 1), 0, c(1, 0), .5), pch = 16, lty = 1, lwd = 2)

quants <- apply(nudraws, 2, quantile, c(0.05, 0.25, 0.5, 0.75,  0.95))
plot(NULL, xlim = range(xs), ylim = range(quants), xlab = "Time", ylab = "",
     yaxt = "n")
pxs <- c(xs[1], xs, rev(xs))
polygon(pxs, c(quants["25%", 1], quants["75%", ], rev(quants["25%", ])),
        col = rgb(0, 100/255, 0, .4), border = NA)
polygon(pxs, c(quants["5%", 1], quants["95%", ], rev(quants["5%", ])),
        col = rgb(0, 100/255, 0, .4), border = NA)
axis(4, col = "darkgreen", col.axis = "darkgreen")
mtext(expression("Credible intervals of " * p(nu * "|" * bold(y))), side = 4,
      line = 1.7, col = "darkgreen")
abline(h = 7, lty = 3, col = "darkgreen", lwd = 1.5)

par(new = TRUE)
logBF <- LPDS[3, ] - LPDS[2, ]
cumlogBF <- cumsum(logBF)
cols <- rgb(logBF < 0, 0, logBF > 0, .5)
plot(xs, cumlogBF, col = cols, axes = FALSE, xlab = "", ylab = "", pch = 16)
cols[abs(logBF) < 0.03 * abs(cumlogBF[length(cumlogBF)])] <- NA
segments(xs[-length(xs)], cumlogBF[-length(cumlogBF)], xs[-1], cumlogBF[-1],
         col = cols[-1], lwd = 2)
axis(2)
mtext(expression("Cumulative " * log ~ BF[4:3]), side = 2, line = 1.7)
legend("topright",
       legend = list(
         bquote(widehat(plain(LPDS))[t](M[4]) > widehat(plain(LPDS))[t](M[3]) ~
                "(" * .(round(100 * mean(logBF > 0))) * "%)"),
         bquote(widehat(plain(LPDS))[t](M[4]) < widehat(plain(LPDS))[t](M[3]) ~
                "(" * .(round(100 * mean(logBF < 0))) * "%)")),
       col = rgb(c(0, 1), 0, c(1, 0), .5), pch = 16, lty = 1, lwd = 2)
```

![](Chapter12_files/figure-html/unnamed-chunk-13-1.png)

#### Example 12.?: CHF exchange rate data: XXX

``` r

N0 <- 1
c0 <- 2.5
C0 <- 1.5
N <- length(y)
mu <- c(0, cumsum(y[-N]) / (N0 + 1:(N - 1)))
cTm1 <- c0 + 0:(N - 1) / 2
CTm1 <- C0 + (c(0, cumsum(y[-N]^2)) - (N0 + 0:(N - 1)) * mu^2) / 2
sigma2 <- CTm1 * (N0 + 1:N) / ((N0 + 0:(N - 1)) * cTm1)
LPDS <- dstudt(y, mu, sqrt(sigma2), 2 * cTm1, log = TRUE)
# Gaussian with the same mean and variance as the Student t predictive
pLPDS1 <- dnorm(y, mu, sqrt(sigma2 * cTm1 / (cTm1 - 1)), log = TRUE)
# Gaussian plug-in: posterior mean of sigma^2 as the variance
pLPDS2 <- dnorm(y, mu, sqrt(CTm1 / (cTm1 - 1)), log = TRUE)
# Gaussian plug-in: posterior mode of sigma^2 as the variance
pLPDS3 <- dnorm(y, mu, sqrt(CTm1 / (cTm1 + 1)), log = TRUE)

knitr::kable(data.frame(
  predictive = c("Student t", "Gaussian, same moments",
                 "Gaussian plug-in (posterior mean of sigma^2)",
                 "Gaussian plug-in (posterior mode of sigma^2)"),
  LPDS = c(sum(LPDS), sum(pLPDS1), sum(pLPDS2), sum(pLPDS3))),
  digits = 3)
```

| predictive                                   |      LPDS |
|:---------------------------------------------|----------:|
| Student t                                    | -3458.848 |
| Gaussian, same moments                       | -3461.501 |
| Gaussian plug-in (posterior mean of sigma^2) | -3461.753 |
| Gaussian plug-in (posterior mode of sigma^2) | -3463.796 |

``` r

cumdiffs <- cbind(cumsum(LPDS - pLPDS1), cumsum(LPDS - pLPDS2),
                  cumsum(LPDS - pLPDS3))
matplot(cumdiffs, type = "l", lty = 1, lwd = 1.5, col = 1:3, xlab = "Time",
        ylab = "Cumulative LPDS difference")
abline(h = 0, lty = 3)
legend("topleft", c("Student t - Gaussian, same moments",
                    "Gaussian plug-in (posterior mean of sigma^2)",
                    "Gaussian plug-in (posterior mode of sigma^2)"),
       col = 1:3, lty = 1, lwd = 1.5, cex = 0.8)
```

![](Chapter12_files/figure-html/unnamed-chunk-15-1.png)

## Section 12.4: Comparative model assessment through scoring rules

### Section 12.4.1: Posterior predictive model checking

#### Example 12.17: Road saftey data: Posterior predictive model checking

We use the senior data to show posterior predictive model checking. We
first consider the overdispersion statistic
$`T_o(\mathbf{y})=s^2_y-\bar{y}`$.

``` r

data("accidents", package = "BayesianLearningCode")
y <- accidents[, "seniors_accidents"]
N <- length(y)
My <- mean(y)
Vy <- var(y)

(To <-Vy-My)
#> [1] 1.032723

T1 <- sqrt(N) * To / (sqrt(2) * My)  # mu estimated by the sample mean
T2 <- sqrt(N) * To / (sqrt(2) * Vy)  # mu estimated by the sample variance
(rbind(mean = c(T = T1, p = pnorm(T1, lower.tail = FALSE)),
       variance = c(T = T2, p = pnorm(T2, lower.tail = FALSE))))
#>                 T          p
#> mean     1.927347 0.02696819
#> variance 1.610540 0.05364006

a0 <- 1
b0 <- 0

aN <- sum(y) +a0
bN <- length(y)+b0

Nf <- 50000
set.seed(5)

lam <- rgamma(Nf, aN, bN)
yfs <- matrix(rpois(N * Nf, rep(lam, each = N)), ncol = Nf)

To.yf <- apply(yfs,2,var)- colMeans(yfs)
(p <- sum(To.yf> To)/Nf)
#> [1] 0.03318

plot(density(To.yf), xlab= expression(T[o]), ylab="",main="" )
points(To, 0, col="red", cex=1.2,pch=19)

text(1.5,0.3,labels="observed")
arrows(1.48,0.27,To+0.02, 0.02, length=0.1)
```

![](Chapter12_files/figure-html/unnamed-chunk-16-1.png)

Next we consider the excess zero statistics.

``` r

Te.yf <- colSums(yfs==0)
Te <- sum(y==0)
(p <- sum(Te.yf >= Te)/Nf)
#> [1] 0.63696

tab.Teyf <- table(Te.yf)/Nf
bp <- barplot(tab.Teyf, space=0.7 ,ylim=c(0,0.4), 
              xlab= expression(T[e]),col="blue")
abline(h=0, col="grey")

xcoord <- bp[as.numeric(names(tab.Teyf))==Te]
points(xcoord , 0.008,  col="red", cex=1.5,pch=19)
text(5,0.3,labels="observed")
arrows(4.98,0.28,xcoord+0.02, 0.025, length=0.1 )
```

![](Chapter12_files/figure-html/unnamed-chunk-17-1.png) \### Example
12.18: Eye tracking data: Posterior predictive model checking

``` r

data("eyetracking", package = "BayesianLearningCode")
y <- eyetracking[, "anomalies"]
N <- length(y)
(My <- mean(y))
#> [1] 3.524752
(Vy <- var(y))
#> [1] 35.89188

# expected number of zeros
N*exp(-My) 
#> [1] 2.975369

# probability to observe at least the observed number of zeros
Te <- sum(y == 0)
formatC(pbinom(Te - 1L, N, exp(-My), lower.tail = FALSE),
        format = "e", digits = 3)
#> [1] "1.037e-42"

Tobs <-Vy-My

T1 <- sqrt(N) * Tobs / (sqrt(2) * My)  # mu estimated by the sample mean
T2 <- sqrt(N) * Tobs / (sqrt(2) * Vy)  # mu estimated by the sample variance
(rbind(mean = c(T = T1, p = pnorm(T1, lower.tail = FALSE)),
       variance = c(T = T2, p = pnorm(T2, lower.tail = FALSE))))
#>                  T            p
#> mean     65.256119 0.000000e+00
#> variance  6.408459 7.349867e-11

a0 <- 1
b0 <- 0

aN <- sum(y) +a0
bN <- length(y)+b0

Nf <- 50000
set.seed(5)

lam <- rgamma(Nf, aN, bN)
yfs <- matrix(rpois(N * Nf, rep(lam, each = N)), ncol = Nf)

Tyf <- apply(yfs,2,var)- colMeans(yfs)
(p <- sum(Tyf> Tobs)/Nf)
#> [1] 0

plot(density(Tyf), xlab= expression(T[o]), ylab="", main="",xlim=c(-5,35),xaxt="n")
axis(1, at=seq(from=-5, to=35, by=5))

points(Tobs, 0, col="red", cex=1.2,pch=19)
text(15,0.3,labels="observed")
arrows(15,0.265,Tobs-0.5, 0.02, length=0.1)
```

![](Chapter12_files/figure-html/unnamed-chunk-18-1.png) and for the
excess zero statistics.

``` r

Te.yf <- colSums(yfs==0)
Te <- sum(y==0)
(p <- sum(Te.yf > Te)/Nf)
#> [1] 0

tab.Teyf <- table(Te.yf)/Nf
plot(tab.Teyf,type="h", xlim=c(0,Te+4), ylim=c(0, 0.25),xaxt="n", 
     xlab= expression(T[e]),
     ylab="Relative Frequency")
axis(1,at=seq(from=0, to=Te+4, by=5))

abline(h=0,col="grey")
points(Te, 0.0,  col="red", cex=1.5,pch=19)
text(30,0.1,labels="observed")
arrows(30,0.09,Te-0.5, 0.0015, length=0.1)
```

![](Chapter12_files/figure-html/unnamed-chunk-19-1.png) \### Example
12.19: Eye tracking data: Prior predictive model checking

For a prior predictive model check we compare data simulated from the
prior to the observed data. We start with a Poisson model. The prior of
course has to be proper and to illustrate prior predictive model
checking we choose a Gamma distribution with parameters $`\alpha=3.5`$
and $`\beta= 1`$, i.e. the mean of

``` r

np=8
ysim<- matrix(NA, nrow=np, ncol=N)
mu <- rgamma(np, shape=3.5, rate=1)

par(mfrow = c(2, 4))
set.seed(seed)
for (i in 1:np){
  ysim[i,]<- rpois(N, mu[i])
  plot(jitter(y),jitter(ysim[i,]),pch=1, cex=0.5,
       xlab=" observed data", ylab="simulated data",
       main=paste("Data set ",i) )
}
```

![](Chapter12_files/figure-html/unnamed-chunk-20-1.png)

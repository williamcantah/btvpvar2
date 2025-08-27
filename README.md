
<!-- README.md is generated from README.Rmd. Please edit that file -->

# btvpvar2

> This README documents the **time‑varying parameter VAR with stochastic
> volatility and mixture innovations** used in this codebase and shows
> how to run it with **either multivariate `ts` objects** or **any
> `data.frame`** that includes a date column. All equations and
> mathematical notation are given in display math using $$…$$.

# 1. What’s new in this variant

- **Native `ts` pathway** via `prepare_from_ts()` and `run_kls()` for
  multivariate time series with frequencies (weekly, monthly, quarterly,
  annual).  
- **Any‑data.frame pathway** retained with **auto date detection** and
  **frequency inference/aggregation** via `prepare_from_df()` and
  `xbtvpvar()`.  
- **Stability fix**: the **Carter–Kohn** smoother uses
  $$F_t = Z_t P_t Z_t^\top + H_t$$ in the update step.  
- **No “/” or “” in exported function names** to avoid cross‑platform
  issues.

# 2. Model

Let $$y_t \in \mathbb{R}^p$$ be the vector of endogenous variables and
consider a VAR($$L$$) with **time‑varying coefficients**:

$$y_t \;=\; B_{0,t} + \sum_{\ell=1}^{L} B_{\ell,t}\, y_{t-\ell} + u_t,
\qquad u_t \sim \mathcal{N}(0,\Sigma_t).$$

## 2.1 Structural shocks and identification

We use a **recursive (Cholesky) identification** with
**time‑variation**:

$$u_t \;=\; A_t^{-1} S_t \,\varepsilon_t,
\qquad \varepsilon_t \sim \mathcal{N}(0,I_p).$$

Here, $$A_t$$ is unit lower‑triangular (ones on the diagonal) capturing
contemporaneous relations and
$$S_t = \mathrm{diag}\!\big(\exp(\tfrac{1}{2} h_{1t}),\ldots,\exp(\tfrac{1}{2} h_{pt})\big)$$
carries stochastic volatilities. Hence

$$\Sigma_t \;=\; A_t^{-1} S_t^2 A_t^{-\top}.$$

Define the stacked regression parameter vector

$$\beta_t \;=\; \mathrm{vec}\!\left([B_{0,t},B_{1,t},\ldots,B_{L,t}]\right) \in \mathbb{R}^m,
\qquad m \;=\; p + Lp^2.$$

With design matrix $$Z_t$$ (constructed row‑wise with lags), the
**measurement equation** becomes

$$y_t \;=\; Z_t \beta_t + \varepsilon^{(y)}_t,
\qquad \varepsilon^{(y)}_t \sim \mathcal{N}(0,H_t),
\qquad H_t \equiv \Sigma_t.$$

## 2.2 State evolution (random walks)

Following standard TVP‑SV practice, each block follows a **random
walk**:

$$\beta_t \;=\; \beta_{t-1} + \eta^{(\beta)}_t, \qquad \eta^{(\beta)}_t \sim \mathcal{N}(0,Q),$$

$$a_t \;=\; a_{t-1} + \eta^{(a)}_t, \qquad \eta^{(a)}_t \sim \mathcal{N}(0,S),$$

$$h_t \;=\; h_{t-1} + \eta^{(h)}_t, \qquad \eta^{(h)}_t \sim \mathcal{N}(0,W),$$

where $$a_t$$ stacks the sub‑diagonal elements of $$A_t$$ (dimension
$$p(p-1)/2$$) and $$h_t=(h_{1t},\ldots,h_{pt})^\top$$ are
log‑volatilities.

## 2.3 Mixture‑innovation extension (local constancy with occasional jumps)

To let the data decide **when** parameters move, introduce **Bernoulli
indicators** that switch the innovation variance between “small” (nearly
constant) and “large” (jump) regimes:

$$\eta^{(\beta)}_t \,\sim\, \mathcal{N}\!\big(0,\, Q_{d^{(\beta)}_t}\big), \qquad
Q_{d} \,=\, \begin{cases}
\underline{Q}, & d=0 \;\;\text{(shrink to const.)}\\[4pt]
\overline{Q}, & d=1 \;\;\text{(allow jump)}
\end{cases},
\qquad d^{(\beta)}_t \sim \mathrm{Bernoulli}(p_\beta).$$

Analogous indicators $d^{(a)}_t$ and $d^{(h)}_t$ can be used for $a_t$
and $h_t$. This code implements simple **per‑date** indicators for
$\beta_t$ and $h_t$, generating long quiet stretches punctuated by
discrete shifts.

## 2.4 Stochastic volatility via KSC mixture

Let structural residuals be $$\epsilon_t = A_t u_t$$ so components are
conditionally independent with variances $$\exp(h_{jt})$$. Using the
**Kim–Shephard–Chib (KSC)** mixture approximation to $$\log\chi^2$$,

$$\log(\epsilon_{jt}^2) \;=\; h_{jt} + \xi_{jt}, \qquad
\xi_{jt} \;\approx\; \text{7‑component normal mixture with known means/variances}.$$

Conditioning on mixture allocations yields a **Gaussian measurement
equation** for $$h_{jt}$$, so we can sample $$h_{1:T}$$ efficiently with
**forward‑filtering backward‑sampling (FFBS)**.

# 3. Bayesian estimation

## 3.1 Priors

Weakly‑informative Gaussian priors and inverse‑Wishart hyperpriors are
used:

$$\beta_0 \sim \mathcal{N}(b_0,B_0), \qquad
a_0 \sim \mathcal{N}(a_0,A_0), \qquad
h_0 \sim \mathcal{N}(h_0,H_0),$$

$$Q \sim \mathcal{IW}(\nu_Q,\Lambda_Q), \qquad
S \sim \mathcal{IW}(\nu_S,\Lambda_S), \qquad
W \sim \mathcal{IW}(\nu_W,\Lambda_W).$$

Mixture probabilities $$p_\beta, p_a, p_h$$ take Beta posteriors.

## 3.2 Carter–Kohn simulation smoother

For a generic random‑walk state block with observation equation
$y_t = Z_t \theta_t + \varepsilon_t$, $\theta_t=\theta_{t-1}+\eta_t$,
the **Kalman update** uses

$$F_t \;=\; Z_t P_t Z_t^\top + H_t, \qquad
K_t \;=\; P_t Z_t^\top F_t^{-1}, \qquad
\hat{\theta}_t \;=\; \hat{\theta}_{t|t-1} + K_t (y_t - Z_t \hat{\theta}_{t|t-1}).$$

Backward sampling then draws $$\theta_{1:T}$$ from its full conditional.
The code enforces symmetric positive‑definiteness in all covariance
steps.

## 3.3 KSC step for stochastic volatility

Given pseudo‑data from the mixture, for each series $$j$$ we have a
scalar Gaussian state‑space for $$h_{jt}$$:

$$y^{(h)}_{jt} \;=\; h_{jt} + \varepsilon^{(h)}_{jt}, \qquad
\varepsilon^{(h)}_{jt} \sim \mathcal{N}(m_{s_{jt}}, v_{s_{jt}}),
\qquad
h_{jt} \;=\; h_{j,t-1} + \eta^{(h)}_{jt}, \quad \eta^{(h)}_{jt} \sim \mathcal{N}(0, w_j).$$

This admits an FFBS draw for each $$j \in \{1,\ldots,p\}$$.

# 4. Impulse responses and FEVD

Let $$U_t = A_t^{-1} S_t$$ and let $$\Phi_t$$ denote the companion
matrix constructed from $$\{B_{\ell,t}\}_{\ell=1}^L$$. With selection
matrix $$J=[I_p,\,0]$$, the **orthogonalized IRF** to a unit $$j$$‑shock
at horizon $$h$$ is

$$
\mathrm{IRF}_t(h; j) \;=\; J \Phi_t^{\,h} J^\top U_t e_j, \qquad h=0,1,\ldots
$$

The **FEVD** at horizon $$H$$ for response $$i$$ and shock $$j$$
(Cholesky‑orthogonalized) is

$$\mathrm{FEVD}^{\mathrm{chol}}_{i \leftarrow j}(H)
\;=\;
\frac{\displaystyle \sum_{h=0}^{H-1}\Big(e_i^\top J \Phi_t^{\,h} J^\top U_t e_j\Big)^2}
     {\displaystyle \sum_{h=0}^{H-1} e_i^\top J \Phi_t^{\,h} J^\top \Sigma_t J \Phi_t^{\,h\top} J^\top e_i }.$$

The **generalized** FEVD (order‑invariant) replaces $$U_t e_j$$ by
$$\Sigma_t e_j / \sqrt{\Sigma_{jj,t}}$$:

$$\mathrm{GFEVD}_{i \leftarrow j}(H)
\;=\;
\frac{\displaystyle \sum_{h=0}^{H-1}\Big(e_i^\top J \Phi_t^{\,h} J^\top \Sigma_t e_j\Big)^2 \big/ \Sigma_{jj,t}}
     {\displaystyle \sum_{h=0}^{H-1} e_i^\top J \Phi_t^{\,h} J^\top \Sigma_t J \Phi_t^{\,h\top} J^\top e_i }.$$

# 5. Using the functions

## 5.1 Install dependencies

``` r
#install.packages(c(
#  "matrixStats","mvtnorm","MCMCpack","ggplot2","dplyr","tidyr",
#  "lubridate","zoo","xts","tibble","scales","Matrix"
#))
```

You may opt‑in to the **safe auto‑installer** on attach (interactive
only):

``` r
#options(Bayesiantvpvars.auto_install_deps = TRUE)
```

## 5.2 Workflow A — multivariate `ts`

``` r
# Suppose ts_m is a multivariate monthly ts (p columns)
# ts_m <- ts(cbind(inflation, unemployment, interest),
#            start = c(2000,1), frequency = 12)

#res_m <- run_kls(ts_m,
#                 lags = 2, tau = 40,
#                 nrep = 3000, nburn = 1000, nthin = 5,
#                 seed = 123)
#
# Volatility, IRFs, FEVDs
#xbtvpvar_vol(res_m$vol)
#xbtvpvarplot_irfs(res_m$irfs)

## FEVD (stacked by horizon) for selected responses
#xbtvpvarplot_fevd_each(res_m$fevd, responses = c("inflation"), H = 24)
```

## 5.3 Workflow B — any `data.frame`

``` r
# df must contain a date column and numeric series
# df <- data.frame(Date = seq(as.Date("2000-01-01"), by = "month", #length.out = 240),
#                  Inflation = rnorm(240), Unemployment = rnorm(240), #Interest = rnorm(240))

#res_df <- xbtvpvar(df,
#                   y_cols   = c("Inflation","Unemployment","Interest"),
#                   date_col = "Date",
#                   lags = 2, tau = 40,
 #                  nrep = 3000, nburn = 1000, nthin = 5,
#                   freq = "auto", agg = "last", complete = TRUE, #week_start = 1,
#                   fevd_method = "generalized", fevd_H = 24)
#
#xbtvpvar_vol(res_df$vol)
#xbtvpvarplot_irfs(res_df$irfs)
#xbtvpvarplot_fevd_each(res_df$fevd, H = 24)
```

# 6. Reproducible simulation (monthly VAR(2), time‑varying SV)

``` r
#set.seed(42)
#Tn <- 240; p <- 3; L <- 2

#A1 <- matrix(c(0.4,0.0,0.0,
#               0.1,0.3,0.0,
#               0.0,0.1,0.2), p, p, byrow=TRUE)
#A2 <- matrix(c(-0.2,0.0,0.0,
#               0.0,-0.1,0.0,
#               0.0,0.0,-0.05), p, p, byrow=TRUE)
#
#h <- matrix(0, p, Tn); h[,1] <- c(-1.2,-1.0,-1.5)
#for (t in 2:Tn) h[,t] <- h[,t-1] + rnorm(p, 0, 0.03)
#S <- apply(h, 2, function(v) diag(exp(0.5*v)))

#a12 <- cumsum(c(0, rnorm(Tn-1,0,0.003))); a13 <- rep(0,Tn)
#a23 <- cumsum(c(0, rnorm(Tn-1,0,0.003)))
#A_t <- lapply(1:Tn, function(t) {
#  A <- diag(p); A[2,1] <- a12[t]; A[3,1] <- a13[t]; A[3,2] <- a23[t]; A
#})

#Y <- matrix(0, Tn, p)
#U <- function(t) solve(A_t[[t]]) %*% S[[t]]
#Eps <- matrix(rnorm(p*Tn), p, Tn)
#for (t in 3:Tn) {
#  Y[t,] <- A1 %*% Y[t-1,] + A2 %*% Y[t-2,] + (U(t) %*% Eps[:,t])
#}
```

> **Note**: In base R, index columns by `Eps[, t]` (comma before `t`).

``` r
#ts_m <- ts(Y, start = c(2000,1), frequency = 12)
#colnames(ts_m) <- c("Inflation","Unemployment","Interest")

#fit_sim <- run_kls(ts_m, lags = 2, tau = 40,
#                   nrep = 1500, nburn = 500, nthin = 1,
#                   fevd_method = "generalized", fevd_H = 24)
#
#xbtvpvar_vol(fit_sim$vol)
#xbtvpvarplot_irfs(fit_sim$irfs)
#xbtvpvarplot_fevd_each(fit_sim$fevd, H = 24)
```

# 7. Practical guidance

- **Training window $$\tau$$**: ensure enough observations after lagging
  to initialize Kalman filtering (e.g., $$40\text{–}60$$ for $$L=2$$;
  increase with higher $$L$$).  
- **Iterations**: for empirical work, use many more than the toy
  settings (e.g., keep $$15{,}000$$, burn $$5{,}000$$, thin as needed),
  monitor chains.  
- **Identification**: recursive scheme via lower‑triangular $$A_t$$; for
  order‑invariant analysis use **generalized** IRFs/FEVDs.  
- **Numerical stability**: all covariance matrices are projected to be
  symmetric positive‑definite where needed.  
- **Frequencies**: the `ts` pathway reads
  $$\text{frequency}\in\{1,4,12,52/53\}$$ and tags
  **annual/quarterly/monthly/weekly** automatically; the `data.frame`
  pathway infers frequency from dates.

# 8. Appendix: mapping equations to functions

- **Design matrices** $$Z_t$$ and response stacking are built in
  `build_regressors()`.  
- **Carter–Kohn** steps with $$F_t = Z_t P_t Z_t^\top + H_t$$ are
  carried out in `ck_smoother()`.  
- **Contemporaneous structure** $$A_t$$ is parameterized by stacking
  $$a_t$$ via `A_from_a()` / `a_from_A()`.  
- **SV (KSC mixture)** pseudo‑observations for $$\log(\epsilon_{jt}^2)$$
  are created in `sample_ksc_states()` and fed into per‑series FFBS
  within `mixtvpvar_fit()`.  
- **IRFs/FEVDs** use the companion form $$\Phi_t$$ with selection matrix
  $$J=[I_p,0]$$ in `irf_at_time()` and `fevd_at_time()`.

# 9. Rendering

To render this README to PDF:

``` r
install.packages(c("rmarkdown","tinytex"))
tinytex::install_tinytex()    # one-time LaTeX setup if needed
rmarkdown::render("README_TVPVAR_ts_df.Rmd", output_format = "pdf_document")
```

# Mixture-Innovation TVP-VAR with Stochastic Volatility (KLS 2009) — Any data.frame and ts
# ---------------------------------------------------------------------------------------
# Fixes: (1) Restored Ft = Z %*% Pt %*% t(Z) + H in ck_smoother
#        (2) Added native 'ts' pathway (multivariate ts with frequency)
#        (3) Kept any-data.frame pathway with auto date detection & frequency handling
#        (4) No usage of the characters \/ in function names
# ---------------------------------------------------------------------------------------

# ---- Optional, safe, opt-in dependency installer on attach (never runs in checks) ----
.onAttach <- function(...) {
  if (interactive() && isTRUE(getOption("Bayesiantvpvars.auto_install_deps", FALSE))) {
    pkgs <- c("matrixStats","mvtnorm","MCMCpack","ggplot2","dplyr","tidyr",
              "lubridate","zoo","xts","tibble","scales","Matrix")
    miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(miss)) utils::install.packages(miss)
  }
}

# ---- 1) Utilities & helpers ----
lag_matrix <- function(Y, p) {
  Tn <- nrow(Y); k <- ncol(Y)
  L <- do.call(cbind, lapply(seq_len(p), function(i) {
    rbind(matrix(NA_real_, i, k), Y[seq_len(Tn - i), , drop = FALSE])
  }))
  colnames(L) <- as.vector(sapply(seq_len(p), function(i) paste0(colnames(Y), "_L", i)))
  L
}

vechL <- function(A) A[lower.tri(A)]

A_from_a <- function(a_vec, p) {
  A <- diag(p)
  idx <- 1L
  for (j in 2:p) {
    len <- j - 1L
    A[j, seq_len(j - 1L)] <- a_vec[idx:(idx + len - 1L)]
    idx <- idx + len
  }
  A
}

a_from_A <- function(A) {
  p <- nrow(A)
  unlist(lapply(2:p, function(j) A[j, seq_len(j - 1L)]))
}

# Carter–Kohn simulation smoother for linear Gaussian state: x_t = x_{t-1} + eta_t
ck_smoother <- function(y, Zt, Ht, Qt, a0, P0, keep_mask = NULL) {
  p <- nrow(y); Tn <- ncol(y); m <- length(a0)
  a_filt <- matrix(0, m, Tn)
  P_filt <- array(0, c(m, m, Tn))
  at <- a0; Pt <- P0
  for (t in 1:Tn) {
    if (is.null(keep_mask) || keep_mask[t]) Pt <- Pt + Qt
    Z <- Zt[[t]]; H <- Ht[[t]]
    vt <- y[, t, drop = FALSE] - Z %*% at
    Ft <- Z %*% Pt %*% t(Z) + H
    Kt <- Pt %*% t(Z) %*% solve(Ft)
    at <- as.vector(at + Kt %*% vt)
    Pt <- Pt - Kt %*% Z %*% Pt
    a_filt[, t] <- at
    P_filt[, , t] <- Pt
  }
  x_smooth <- matrix(0, m, Tn)
  x <- a_filt[, Tn]
  x_smooth[, Tn] <- x
  if (Tn > 1) for (t in (Tn - 1):1) {
    Ptt <- P_filt[, , t]
    Ptt1 <- Ptt + Qt
    Jt <- Ptt %*% solve(Ptt1)
    x <- a_filt[, t] + Jt %*% (x - a_filt[, t])
    x_smooth[, t] <- x
  }
  list(x = x_smooth, a_filt = a_filt, P_filt = P_filt)
}

# Kim–Shephard–Chib mixture constants for log(chi^2)
ksc_params <- list(
  q = c(0.00730, 0.10556, 0.00002, 0.04395, 0.34001, 0.24566, 0.25750),
  m = c(-11.40039, -5.24321, -9.83726, 1.50746, -0.65098, 0.52478, -2.35859),
  v = c(5.79596, 2.61369, 5.17950, 0.16735, 0.64009, 0.34023, 1.26261)
)

sample_ksc_states <- function(e2_log) {
  Tn <- nrow(e2_log); k <- ncol(e2_log)
  comp <- matrix(1L, Tn, k)
  for (j in 1:k) {
    for (t in 1:Tn) {
      w <- ksc_params$q * stats::dnorm(e2_log[t, j], mean = ksc_params$m, sd = sqrt(ksc_params$v))
      comp[t, j] <- sample.int(7, 1, prob = w / sum(w))
    }
  }
  comp
}

# ---- 2) Data-frame & ts interfaces ----
# Prepare from 'ts' directly (weekly/monthly/quarterly/annual)
prepare_from_ts <- function(x_ts) {
  if (!inherits(x_ts, "ts")) stop("x_ts must be a 'ts' object")
  Y <- as.matrix(x_ts)
  yearlab <- as.numeric(stats::time(x_ts))
  f <- stats::frequency(x_ts)
  freq <- if      (abs(f - 52) < 1e-6 || abs(f - 53) < 1e-6) "weekly"
  else if (abs(f - 12) < 1e-6) "monthly"
  else if (abs(f - 4)  < 1e-6) "quarterly"
  else if (abs(f - 1)  < 1e-6) "annual"
  else "unknown"
  list(Y = Y, yearlab = yearlab, period = NULL, freq = freq)
}

# Detect a likely date column in a data.frame
.detect_date_col <- function(df) {
  cls_hit <- which(vapply(df, function(x) inherits(x, c("Date","POSIXct","POSIXlt")), logical(1)))
  if (length(cls_hit) >= 1) return(names(df)[cls_hit[1]])
  nm <- names(df)
  cand <- which(tolower(nm) %in% c("date","time","period","timestamp","year","quarter","month"))
  if (length(cand) >= 1) return(nm[cand[1]])
  NULL
}

.as_date_safe <- function(x) {
  if (inherits(x, c("Date","POSIXct","POSIXlt"))) return(as.Date(x))
  if (is.numeric(x) && all(is.finite(x))) {
    if (stats::median(x, na.rm = TRUE) > 1500 && stats::median(x, na.rm = TRUE) < 3000) {
      yy <- floor(x)
      frac <- x - yy
      origin <- as.Date(paste0(yy, "-01-01"))
      return(as.Date(origin + round(frac * 365.25)))
    }
  }
  suppressWarnings(as.Date(x))
}

.infer_freq <- function(x) {
  if (inherits(x, c("Date","POSIXct","POSIXlt"))) {
    px <- try(xts::periodicity(xts::xts(rep(1, length(x)), order.by = as.Date(x))), silent = TRUE)
    if (!inherits(px, "try-error")) {
      sc <- px$scale
      if (grepl("weekly", sc, ignore.case = TRUE)) return("weekly")
      if (grepl("monthly", sc, ignore.case = TRUE)) return("monthly")
      if (grepl("quarter", sc, ignore.case = TRUE)) return("quarterly")
      if (grepl("year|annual", sc, ignore.case = TRUE)) return("annual")
      if (grepl("daily", sc, ignore.case = TRUE)) return("daily")
    }
    d <- stats::median(diff(as.integer(as.Date(x))), na.rm = TRUE)
    if (is.finite(d)) {
      if (d <= 10) return("weekly")
      if (d <= 45) return("monthly")
      if (d <= 120) return("quarterly")
      return("annual")
    }
  }
  "annual"
}

.normalize_df <- function(df, y_cols, date_col, freq = "auto", agg = "last", complete = TRUE, week_start = 1) {
  stopifnot(date_col %in% names(df))
  stopifnot(all(y_cols %in% names(df)))
  d <- df[, c(date_col, y_cols), drop = FALSE]
  d[[date_col]] <- .as_date_safe(d[[date_col]])
  if (anyNA(d[[date_col]])) stop("Could not coerce the date column to Date.")
  if (identical(freq, "auto")) freq <- .infer_freq(d[[date_col]])
  unit <- switch(freq,
                 weekly = "week", monthly = "month", quarterly = "quarter",
                 annual = "year", daily = "day",
                 stop("Unsupported frequency: ", freq)
  )
  d$.__period__ <- if (unit == "week") {
    lubridate::floor_date(d[[date_col]], unit = "week", week_start = week_start)
  } else if (unit == "quarter") {
    lubridate::floor_date(d[[date_col]], unit = "quarter")
  } else {
    lubridate::floor_date(d[[date_col]], unit = unit)
  }
  fun <- switch(agg,
                last   = function(z) dplyr::last(z[!is.na(z)]),
                first  = function(z) dplyr::first(z[!is.na(z)]),
                mean   = function(z) mean(z, na.rm = TRUE),
                sum    = function(z) sum(z, na.rm = TRUE),
                median = function(z) stats::median(z, na.rm = TRUE),
                stop("Unknown agg: ", agg)
  )
  g <- dplyr::group_by(d, .__period__)
  d_agg <- dplyr::summarise(g, dplyr::across(dplyr::all_of(y_cols), fun), .groups = "drop")
  if (isTRUE(complete)) {
    seq_by <- switch(freq,
                     weekly = "1 week", monthly = "1 month", quarterly = "3 months",
                     annual = "1 year", daily = "1 day"
    )
    full_idx <- tibble::tibble(.__period__ = seq(min(d_agg$.__period__), max(d_agg$.__period__), by = seq_by))
    d_agg <- dplyr::right_join(full_idx, d_agg, by = ".__period__")
  }
  yearlab <- switch(freq,
                    monthly   = as.numeric(zoo::as.yearmon(d_agg$.__period__)),
                    quarterly = as.numeric(zoo::as.yearqtr(d_agg$.__period__)),
                    weekly    = lubridate::decimal_date(d_agg$.__period__ + lubridate::days(3)),
                    annual    = lubridate::decimal_date(d_agg$.__period__ + lubridate::days(182)),
                    daily     = lubridate::decimal_date(d_agg$.__period__),
                    lubridate::decimal_date(d_agg$.__period__)
  )
  list(
    Y = as.matrix(d_agg[, y_cols, drop = FALSE]),
    yearlab = as.numeric(yearlab),
    period = d_agg$.__period__,
    freq = freq
  )
}

prepare_from_df <- function(df, y_cols = NULL, date_col = NULL, freq = "auto",
                            agg = "last", complete = TRUE, week_start = 1) {
  if (is.null(date_col)) date_col <- .detect_date_col(df)
  if (is.null(date_col)) stop("date_col must be provided or auto-detectable.")
  if (is.null(y_cols)) {
    num_cols <- names(df)[vapply(df, is.numeric, logical(1))]
    y_cols <- setdiff(num_cols, date_col)
  }
  if (length(y_cols) < 2) stop("Need at least two numeric series in y_cols.")
  .normalize_df(df, y_cols = y_cols, date_col = date_col, freq = freq,
                agg = agg, complete = complete, week_start = week_start)
}

# ---- 3) Build Z_t and y for VAR(p) ----
build_regressors <- function(Y, tau = 40, p = ncol(Y), plag = 2) {
  Tfull <- nrow(Y)
  ylags <- lag_matrix(Y, plag)
  keep <- (plag + tau + 1):Tfull
  if (length(keep) < 5) stop("Not enough observations after lagging and tau.")
  ylags <- ylags[keep, , drop = FALSE]
  y <- t(Y[keep, , drop = FALSE])
  Tn <- ncol(y)
  m <- p + plag * (p^2)
  Zt <- vector("list", Tn)
  for (i in 1:Tn) {
    z <- diag(p)
    for (L in 1:plag) {
      xL <- ylags[i, ((L - 1) * p + 1):(L * p)]
      z <- cbind(z, kronecker(diag(p), matrix(xL, nrow = 1)))
    }
    Zt[[i]] <- z
  }
  list(y = y, Zt = Zt, T = Tn, p = p, m = m, ylags = ylags, keep_idx = keep)
}

# ---- 4) Main sampler ----
mixtvpvar_fit <- function(Y, yearlab, plag = 2, tau = 40,
                          nrep = 15000, nburn = 5000, nthin = 1,
                          print_every = 100, seed = 123) {
  set.seed(seed)
  p <- ncol(Y)
  Rg <- build_regressors(Y, tau = tau, p = p, plag = plag)
  y <- Rg$y; Zt <- Rg$Zt; Tn <- Rg$T; m <- Rg$m
  keep_idx <- Rg$keep_idx
  keep_year <- yearlab[keep_idx]

  B0_mean <- rep(0, m); B0_var <- diag(m) * 4
  a0_mean <- rep(0, p*(p-1)/2); a0_var <- diag(p*(p-1)/2) * 4
  h0_mean <- rep(0, p); h0_var <- diag(p) * 4

  k_Q <- 0.01; k_S <- 0.1; k_W <- 0.01
  Q_scale <- diag(m) * (k_Q^2) * tau
  Q_df <- m + tau
  W_scale <- diag(p) * (k_W^2) * (1 + p)
  W_df <- p + 1
  num_a <- p*(p-1)/2
  S_blocks <- lapply(2:p, function(j) diag(j-1) * (k_S^2) * (1 + (j-1)))
  S_dfs <- sapply(2:p, function(j) (j-1) + 1)

  a_prior <- 1; b_prior <- 1
  pB <- 0.5; ph <- 0.5

  B_t <- matrix(0, m, Tn)
  a_t <- matrix(0, num_a, Tn)
  h_t <- matrix(0, p, Tn)
  Q <- diag(m) * 1e-4
  W <- diag(p) * 1e-3
  S_list <- lapply(2:p, function(j) diag(j-1) * 1e-4)
  K1 <- rep(1L, Tn); K2 <- rep(1L, Tn)

  ndraw <- length(seq.int(from = nburn + nthin, to = nburn + nrep, by = nthin))
  post <- list(
    B = array(NA_real_, c(m, Tn, ndraw)),
    a = array(NA_real_, c(num_a, Tn, ndraw)),
    h = array(NA_real_, c(p, Tn, ndraw)),
    Q = array(NA_real_, c(m, m, ndraw)),
    W = array(NA_real_, c(p, p, ndraw)),
    S = vector("list", ndraw),
    pB = numeric(ndraw), ph = numeric(ndraw)
  )
  store <- 0L
  Ht_list <- vector("list", Tn)
  message(sprintf("Sampling %d + %d (%s)", nburn, nrep, format(Sys.time())))

  for (itr in 1:(nburn + nrep)) {
    # STEP I: draw B_{1:T}
    for (t in 1:Tn) {
      A <- A_from_a(a_t[, t], p)
      Sdiag <- diag(exp(0.5 * h_t[, t]))
      H <- solve(A) %*% (Sdiag %*% Sdiag) %*% t(solve(A))
      Ht_list[[t]] <- H
    }
    B_out <- ck_smoother(y = y, Zt = Zt, Ht = Ht_list, Qt = Q,
                         a0 = B0_mean, P0 = B0_var, keep_mask = as.logical(K1))
    B_t <- B_out$x
    dB <- t(B_t[, -1, drop = FALSE] - B_t[, -Tn, drop = FALSE])
    SSe <- crossprod(dB) + Q_scale
    Q <- MCMCpack::riwish(v = Q_df + Tn - 1, S = SSe)

    # STEP II: draw a_{1:T} and S blocks
    y_hat <- matrix(0, p, Tn)
    for (t in 1:Tn) y_hat[, t] <- y[, t] - Zt[[t]] %*% B_t[, t]
    sig2_t <- t(exp(h_t))
    idx <- 1L
    for (j in 2:p) {
      Zc <- -t(y_hat)
      Zc <- Zc[, seq_len(j - 1L), drop = FALSE]
      yj <- y_hat[j, ]
      Hj <- matrix(sig2_t[, j], ncol = 1)
      Z_list <- lapply(seq_len(Tn), function(ti) matrix(Zc[ti, ], nrow = 1))
      H_list <- lapply(seq_len(Tn), function(ti) matrix(Hj[ti], 1, 1))
      keep <- rep(TRUE, Tn)
      a_out <- ck_smoother(
        y = matrix(yj, 1, Tn),
        Zt = Z_list, Ht = H_list, Qt = S_list[[j - 1]],
        a0 = rep(0, j - 1), P0 = diag(j - 1), keep_mask = keep
      )
      a_t[idx:(idx + j - 2L), ] <- a_out$x
      da <- t(a_t[idx:(idx + j - 2L), -1, drop = FALSE] - a_t[idx:(idx + j - 2L), -Tn, drop = FALSE])
      SSe_a <- crossprod(da) + S_blocks[[j - 1]]
      S_list[[j - 1]] <- MCMCpack::riwish(v = S_dfs[j - 1] + Tn - 1, S = SSe_a)
      idx <- idx + (j - 1L)
    }

    # STEP III: draw h_{1:T} and W
    e2 <- matrix(0, Tn, p)
    for (t in 1:Tn) {
      A <- A_from_a(a_t[, t], p)
      e_t <- A %*% y_hat[, t]
      e2[t, ] <- e_t^2
    }
    y_star <- log(e2 + 1e-3)
    comp <- sample_ksc_states(y_star)
    y_adj <- matrix(0, Tn, p)
    v_adj <- matrix(0, Tn, p)
    for (j in 1:p) for (t in 1:Tn) {
      k <- comp[t, j]
      y_adj[t, j] <- y_star[t, j] - (ksc_params$m[k] - 1.2704)
      v_adj[t, j] <- ksc_params$v[k]
    }
    for (j in 1:p) {
      Z_list <- lapply(seq_len(Tn), function(ti) matrix(1, 1, 1))
      H_list <- lapply(seq_len(Tn), function(ti) matrix(v_adj[ti, j], 1, 1))
      h_out <- ck_smoother(
        y = matrix(y_adj[, j], 1, Tn),
        Zt = Z_list, Ht = H_list, Qt = matrix(W[j, j], 1, 1),
        a0 = 0, P0 = 1, keep_mask = as.logical(K2)
      )
      h_t[j, ] <- h_out$x
    }
    dh <- t(h_t[, -1, drop = FALSE] - h_t[, -Tn, drop = FALSE])
    SSe_h <- crossprod(dh) + W_scale
    W <- MCMCpack::riwish(v = W_df + Tn - 1, S = SSe_h)

    # STEP IV: mixture breaks and probs
    K1 <- as.integer(stats::runif(Tn) < pB)
    K2 <- as.integer(stats::runif(Tn) < ph)
    pB <- stats::rbeta(1, a_prior + sum(K1), b_prior + Tn - sum(K1))
    ph <- stats::rbeta(1, a_prior + sum(K2), b_prior + Tn - sum(K2))

    if (itr > nburn && ((itr - nburn) %% nthin == 0)) {
      store <- store + 1L
      post$B[, , store] <- B_t
      post$a[, , store] <- a_t
      post$h[, , store] <- h_t
      post$Q[, , store] <- Q
      post$W[, , store] <- W
      post$S[[store]] <- S_list
      post$pB[store] <- pB
      post$ph[store] <- ph
    }
    if (itr %% print_every == 0) cat("iter", itr, " pB=", round(pB, 3), " ph=", round(ph, 3), "\n")
  }
  list(post = post, keep_year = keep_year, p = p, m = m, T = Tn, plag = plag)
}

assemble_mats_t <- function(draw, t_idx) {
  p <- nrow(draw$h)
  a_t <- draw$a[, t_idx]
  B_t <- draw$B[, t_idx]
  A <- A_from_a(a_t, p)
  S <- diag(exp(0.5 * draw$h[, t_idx]))
  U <- solve(A) %*% S
  series_names <- attr(draw, "series_names")
  if (!is.null(series_names)) {
    colnames(U) <- series_names; rownames(U) <- series_names
  }
  list(A = A, S = S, U = U, B = B_t)
}

coef_mats_from_B <- function(B_t, p, plag) {
  offset <- p
  A1 <- matrix(0, p, p * plag)
  for (L in 1:plag) {
    block <- matrix(B_t[(offset + (L - 1) * p^2 + 1):(offset + L * p^2)], nrow = p, byrow = TRUE)
    A1[, ((L - 1) * p + 1):(L * p)] <- block
  }
  cbind(diag(p), A1)
}

companion <- function(B_t, p, plag) {
  Phi <- matrix(0, p * plag, p * plag)
  C <- coef_mats_from_B(B_t, p, plag)
  Phi[1:p, 1:(p * plag)] <- C[, (p + 1):(p + p * plag)]
  if (plag > 1) Phi[(p + 1):(p * plag), 1:(p * (plag - 1))] <- diag(p * (plag - 1))
  Phi
}

`%^%` <- function(A, n) {
  if (n == 0) return(diag(nrow(A)))
  out <- A
  for (i in 2:n) out <- out %*% A
  out
}

irf_at_time <- function(draw, t_idx, impulses, responses, H = 21) {
  series_names <- attr(draw, "series_names")
  p <- nrow(draw$h); plag <- attr(draw, "plag")
  mats <- assemble_mats_t(draw, t_idx)
  U <- mats$U; B_t <- mats$B
  Phi <- companion(B_t, p, plag)
  J <- cbind(diag(p), matrix(0, p, p * (plag - 1)))
  map_idx <- function(v) {
    if (is.null(v)) return(seq_len(p))
    if (is.numeric(v)) return(v)
    if (is.character(v)) return(match(v, series_names))
    stop("impulses/responses must be numeric indices or character names")
  }
  imp_idx <- map_idx(impulses)
  res_idx <- map_idx(responses)
  out_list <- list()
  for (imp in imp_idx) {
    e <- rep(0, p); e[imp] <- 1
    d0 <- U %*% e
    irfs <- matrix(NA_real_, H + 1, p)
    for (h in 0:H) {
      Phih <- if (h == 0) diag(p * plag) else Phi %^% h
      irfs[h + 1, ] <- J %*% Phih %*% t(J) %*% d0
    }
    df <- as.data.frame(irfs)
    if (!is.null(series_names)) colnames(df) <- series_names
    df$h <- 0:H
    df <- tidyr::pivot_longer(
      df,
      cols = if (is.null(series_names)) dplyr::everything() else dplyr::all_of(series_names),
      names_to = "series", values_to = "resp"
    )
    if (!is.null(res_idx)) {
      keep_names <- if (is.null(series_names)) colnames(U)[res_idx] else series_names[res_idx]
      df <- df[df$series %in% keep_names, , drop = FALSE]
    }
    df$impulse <- if (is.null(series_names)) as.character(imp) else series_names[imp]
    out_list[[length(out_list) + 1L]] <- df
  }
  dplyr::bind_rows(out_list)
}

fevd_at_time <- function(draw, t_idx, H = 20, method = c("cholesky", "generalized"), normalize = TRUE) {
  method <- match.arg(method)
  series_names <- attr(draw, "series_names")
  p <- nrow(draw$h); plag <- attr(draw, "plag")
  mats <- assemble_mats_t(draw, t_idx)
  U <- mats$U; B_t <- mats$B
  Phi <- companion(B_t, p, plag)
  J <- cbind(diag(p), matrix(0, p, p * (plag - 1)))
  Sigma <- U %*% t(U)
  acc_num <- matrix(0, p, p)
  acc_den <- rep(0, p)
  out <- vector("list", H)
  for (h in 0:(H - 1)) {
    Phih <- if (h == 0) diag(p * plag) else Phi %^% h
    G <- J %*% Phih %*% t(J)
    if (method == "cholesky") {
      Theta <- G %*% U
      inc_num <- Theta^2
    } else {
      GS <- G %*% Sigma
      inc_num <- sweep(GS^2, 2, diag(Sigma), "/")
    }
    acc_num <- acc_num + inc_num
    S_h <- G %*% Sigma %*% t(G)
    acc_den <- acc_den + diag(S_h)
    fevd_h <- acc_num / matrix(acc_den, nrow = p, ncol = p)
    if (normalize) fevd_h <- fevd_h / rowSums(fevd_h)
    df <- as.data.frame(fevd_h)
    colnames(df) <- if (!is.null(series_names)) series_names else paste0("shock", seq_len(p))
    df$response <- if (!is.null(series_names)) series_names else paste0("y", seq_len(p))
    df$h <- h + 1
    out[[h + 1]] <- tidyr::pivot_longer(
      df,
      cols = dplyr::all_of(colnames(df)[seq_len(p)]),
      names_to = "shock", values_to = "share"
    )
  }
  dplyr::bind_rows(out)
}

xbtvpvarplot_fevd <- function(fevd_df, responses = NULL, H = NULL) {
  d <- fevd_df
  if (!is.null(responses)) d <- d[d$response %in% responses, , drop = FALSE]
  if (!is.null(H)) d <- d[d$h == H, , drop = FALSE]
  ggplot2::ggplot(d, ggplot2::aes(x = factor(h), y = share, fill = shock)) +
    ggplot2::geom_col() +
    ggplot2::facet_wrap(~response, ncol = 1) +
    ggplot2::labs(x = "Horizon", y = "Share", fill = "Shock",
                  title = "Forecast Error Variance Decomposition") +
    ggplot2::theme_minimal() +
    scales::scale_y_continuous(labels = scales::percent_format(accuracy = 1))
}

# ---- 6) High-level runners ----
run_kls <- function(x, ...) {
  if (inherits(x, "ts")) {
    D <- prepare_from_ts(x)
    return(run_kls_core(D$Y, D$yearlab, series_names = colnames(D$Y), ...))
  }
  xbtvpvar(x, ...)
}

run_kls_core <- function(Y, yearlab, series_names = NULL,
                         lags = 2, tau = 40,
                         nrep = 15000, nburn = 5000, nthin = 5,
                         seed = 123,
                         irf_dates = NULL,
                         impulses = NULL,
                         responses = NULL,
                         H = 21,
                         fevd_method = "cholesky",
                         fevd_H = H) {
  fit <- mixtvpvar_fit(Y, yearlab, plag = lags, tau = tau,
                       nrep = nrep, nburn = nburn, nthin = nthin, seed = seed)
  post <- fit$post
  med <- list(
    B = apply(post$B, c(1, 2), median, na.rm = TRUE),
    a = apply(post$a, c(1, 2), median, na.rm = TRUE),
    h = apply(post$h, c(1, 2), median, na.rm = TRUE)
  )
  attr(med, "plag") <- fit$plag
  if (is.null(series_names)) series_names <- paste0("y", seq_len(nrow(med$h)))
  attr(med, "series_names") <- series_names
  colnames(med$h) <- NULL

  vol_mat <- t(exp(0.5 * med$h))
  colnames(vol_mat) <- series_names
  vol <- cbind.data.frame(year = fit$keep_year, as.data.frame(vol_mat, check.names = FALSE))
  vol <- tidyr::pivot_longer(vol, cols = dplyr::all_of(series_names),
                             names_to = "series", values_to = "sd")

  if (is.null(irf_dates)) {
    yrs <- fit$keep_year
    qs <- stats::quantile(yrs, probs = c(0.1, 0.35, 0.65, 0.9), na.rm = TRUE)
    irf_dates <- setNames(as.numeric(qs), paste0(round(qs, 2)))
  }
  idx_for_date <- function(yvec, y) {
    y_num <- as.numeric(y)
    which.min(abs(yvec - y_num))
  }
  if (is.null(impulses)) impulses <- series_names[length(series_names)]
  if (is.null(responses)) responses <- series_names

  irf_list <- list()
  for (nm in names(irf_dates)) {
    t0 <- idx_for_date(fit$keep_year, irf_dates[[nm]])
    draw_t <- list(B = med$B, a = med$a, h = med$h)
    attr(draw_t, "plag") <- fit$plag
    attr(draw_t, "series_names") <- series_names
    irf <- irf_at_time(draw_t, t_idx = t0, impulses = impulses,
                       responses = responses, H = H)
    irf$date <- nm
    irf$panel <- paste0(nm, " • shock=", irf$impulse)
    irf_list[[nm]] <- irf
  }
  irfs <- dplyr::bind_rows(irf_list)

  fevd_list <- list()
  for (nm in names(irf_dates)) {
    t0 <- idx_for_date(fit$keep_year, irf_dates[[nm]])
    draw_t <- list(B = med$B, a = med$a, h = med$h)
    attr(draw_t, "plag") <- fit$plag
    attr(draw_t, "series_names") <- series_names
    fevd_df <- fevd_at_time(draw_t, t_idx = t0, H = fevd_H, method = fevd_method)
    fevd_df$date <- nm
    fevd_df$panel <- paste0(nm, " • FEVD")
    fevd_list[[nm]] <- fevd_df
  }
  fevd <- dplyr::bind_rows(fevd_list)

  list(medians = med, vol = vol, irfs = irfs, fevd = fevd, years = fit$keep_year)
}

# Keep the original data.frame entry point
xbtvpvar <- function(
    df,
    y_cols = NULL,
    date_col = NULL,
    lags = 2, tau = 40,
    nrep = 15000, nburn = 5000, nthin = 5,
    seed = 123,
    irf_dates = NULL,
    impulses = NULL,
    responses = NULL,
    H = 21,
    freq = "auto",
    agg = "last",
    complete = TRUE,
    week_start = 1,
    fejd_method = "cholesky",
    fevd_method = "cholesky",
    fevd_H = H
) {
  D <- prepare_from_df(df, y_cols = y_cols, date_col = date_col,
                       freq = freq, agg = agg, complete = complete, week_start = week_start)
  Y <- D$Y
  colnames(Y) <- if (!is.null(y_cols)) y_cols else colnames(Y)
  res <- run_kls_core(Y, D$yearlab, series_names = colnames(Y), lags = lags, tau = tau,
                      nrep = nrep, nburn = nburn, nthin = nthin, seed = seed,
                      irf_dates = irf_dates, impulses = impulses, responses = responses,
                      H = H, fevd_method = fevd_method, fevd_H = fevd_H)
  res$freq <- D$freq
  res
}

# ---- 7) Plot helpers ----
xbtvpvar_vol <- function(vol_df) {
  ggplot2::ggplot(vol_df, ggplot2::aes(year, sd)) +
    ggplot2::geom_line() +
    ggplot2::facet_wrap(~series, scales = "free_y", ncol = 1) +
    ggplot2::labs(x = "Year", y = "Std. dev.",
                  title = "Estimated standard deviations of structural shocks (SV)") +
    ggplot2::theme_minimal()
}

xbtvpvarplot_irfs <- function(irfs_df) {
  ggplot2::ggplot(irfs_df, ggplot2::aes(h, resp)) +
    ggplot2::geom_line() +
    ggplot2::facet_grid(series ~ panel, scales = "free_y") +
    ggplot2::labs(x = "Horizon", y = "Response",
                  title = "IRFs (series rows) across dates × impulses (columns)") +
    ggplot2::theme_minimal()
}

xbtvpvarplot_irfs_each <- function(irfs_df, responses = NULL, legend_position = "top") {
  d <- irfs_df
  if (is.null(d$panel)) d$panel <- paste0(d$date, " • shock=", d$impulse)
  if (!is.null(responses)) d <- d[d$series %in% responses, , drop = FALSE]
  splits <- split(d, d$series)
  plots <- lapply(names(splits), function(s) {
    ggplot2::ggplot(splits[[s]], ggplot2::aes(h, resp, color = panel, linetype = panel)) +
      ggplot2::geom_line(linewidth = 0.7) +
      ggplot2::labs(title = paste0("IRFs: response = ", s),
                    x = "Horizon", y = "Response", color = NULL, linetype = NULL) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(legend.position = legend_position)
  })
  names(plots) <- names(splits)
  plots
}

.sanitize_name <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)

save_irfs_each <- function(plots, dir = "irf_plots", width = 6, height = 4, dpi = 300) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  for (nm in names(plots)) {
    ggplot2::ggsave(filename = file.path(dir, paste0("IRF_", .sanitize_name(nm), ".png")),
                    plot = plots[[nm]], width = width, height = height, dpi = dpi)
  }
  invisible(dir)
}

xbtvpvarplot_fevd_each <- function(fevd_df, responses = NULL, H = NULL, legend_position = "top") {
  d <- fevd_df
  if (!is.null(responses)) d <- d[d$response %in% responses, , drop = FALSE]
  if (!is.null(H)) d <- d[d$h == H, , drop = FALSE]
  splits <- split(d, d$response)
  plots <- lapply(names(splits), function(s) {
    ggplot2::ggplot(splits[[s]], ggplot2::aes(x = factor(h), y = share, fill = shock)) +
      ggplot2::geom_col() +
      ggplot2::labs(title = paste0("FEVD: response = ", s),
                    x = "Horizon", y = "Share", fill = "Shock") +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(legend.position = legend_position) +
      scales::scale_y_continuous(labels = scales::percent_format(accuracy = 1))
  })
  names(plots) <- names(splits)
  plots
}

save_fevd_each <- function(plots, dir = "fevd_plots", width = 6, height = 4, dpi = 300) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  for (nm in names(plots)) {
    fn <- file.path(dir, paste0("FEVD_", .sanitize_name(nm), ".png"))
    ggplot2::ggsave(filename = fn, plot = plots[[nm]], width = width, height = height, dpi = dpi)
  }
  invisible(dir)
}

# ---- 8) Minimal examples (not run in checks) ----
# Example: multivariate ts (monthly)
# y <- cbind(inflation = rnorm(240), unemployment = rnorm(240), interest_rate = rnorm(240))
# ts_m <- ts(y, start = c(2000,1), frequency = 12)
# options(Bayesiantvpvars.auto_install_deps = TRUE)  # opt-in once if you want auto install on attach
# res_m <- run_kls(ts_m, lags = 2, tau = 40, nrep = 3000, nburn = 1000, nthin = 5)
# xbtvpvar_vol(res_m$vol); xbtvpvarplot_irfs(res_m$irfs)

# ==============================================================================
# 02_sim_interactions.R
# Consolidated ADEMP Interaction Simulations: Modules C, F, and F2
# - Single unified seed per scenario across ALL compared estimators
# - Strict convergence filtering (SE <= 20, polr convergence == 0)
# - Conditional & unconditional FPR + exact Clopper-Pearson 95% CIs
# - Sign-correct power vs wrong-sign rejection in Module C (beta_int = 0.5)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(MASS)
  library(parallel)
})

dir.create("outputs/sim", recursive = TRUE, showWarnings = FALSE)
RNGkind("Mersenne-Twister")

discretize_mic <- function(y_true, low_cut, high_cut) {
  well     <- ceiling(y_true)
  is_left  <- y_true <= low_cut
  is_right <- y_true > high_cut
  y_nom    <- pmin(pmax(well, low_cut), high_cut)
  y_mid    <- ifelse(is_left, low_cut - 1.0, ifelse(is_right, high_cut + 1.0, y_nom - 0.5))
  t_low    <- ifelse(is_left, -Inf, y_nom)
  t_high   <- ifelse(is_right, Inf, y_nom)
  i_low    <- ifelse(is_left, -Inf, ifelse(is_right, high_cut, y_nom - 1.0))
  i_high   <- ifelse(is_right, Inf, ifelse(is_left, low_cut, y_nom))
  ord_code <- ifelse(is_left, low_cut - 1L, ifelse(is_right, high_cut + 1L, as.integer(y_nom)))
  list(y_nom=y_nom, y_mid=y_mid, t_low=t_low, t_high=t_high, i_low=i_low, i_high=i_high,
       ord_f=ordered(ord_code), pct_cens=100*mean(is_left | is_right))
}

ols_hc3_term <- function(fit, term_name = "x:lin") {
  cf <- coef(fit)
  if (!(term_name %in% names(cf)) || is.na(cf[term_name])) return(c(NA_real_, NA_real_, NA_real_))
  keep <- !is.na(cf)
  X <- model.matrix(fit)[, keep, drop = FALSE]
  e <- residuals(fit); h <- hatvalues(fit)
  w <- ifelse(h < 0.9999, (e / (1 - h))^2, e^2)
  XtX_inv <- tryCatch(solve(crossprod(X)), error = function(err) NULL)
  if (is.null(XtX_inv)) return(c(NA_real_, NA_real_, NA_real_))
  V_hc3 <- XtX_inv %*% crossprod(X, X * w) %*% XtX_inv
  idx <- which(colnames(X) == term_name)
  est <- cf[term_name]; se <- sqrt(V_hc3[idx, idx])
  c(est, se, 2 * pt(abs(est / se), df = fit$df.residual, lower.tail = FALSE))
}

extract_sv_int <- function(fit, term = "x:lin") {
  if (is.null(fit)) return(c(NA_real_, NA_real_, NA_real_))
  sm <- tryCatch(summary(fit)$table, error = function(e) NULL)
  if (is.null(sm) || !(term %in% rownames(sm))) return(c(NA_real_, NA_real_, NA_real_))
  e <- sm[term, "Value"]; s <- sm[term, "Std. Error"]; p <- sm[term, "p"]
  if (!is.finite(e) || !is.finite(s) || s <= 0 || s > 20 || !is.finite(p)) return(c(NA_real_, NA_real_, NA_real_))
  c(e, s, p)
}

extract_polr_int <- function(df, term = "x:lin") {
  tryCatch({
    m <- suppressWarnings(MASS::polr(ord_f ~ x * lin, data = df, Hess = TRUE))
    if (!is.null(m$convergence) && m$convergence != 0L) return(c(NA_real_, NA_real_, NA_real_))
    sm <- coef(summary(m))
    if (!(term %in% rownames(sm))) return(c(NA_real_, NA_real_, NA_real_))
    s <- sm[term, "Std. Error"]; tv <- sm[term, "t value"]
    if (!is.finite(s) || s <= 0 || s > 20 || !is.finite(tv)) return(c(NA_real_, NA_real_, NA_real_))
    c(NA_real_, s, 2 * pnorm(abs(tv), lower.tail = FALSE))
  }, error = function(e) c(NA_real_, NA_real_, NA_real_))
}

summarize_inter <- function(dt, by_cols, true_col = "beta_int") {
  z975 <- qnorm(0.975)
  dt[, {
    n_tot <- .N
    ok_p  <- !is.na(p)
    n_ok  <- sum(ok_p)
    bt    <- get(true_col)[1]
    k_rej <- sum(p < 0.05, na.rm = TRUE)
    k_pos <- sum(p < 0.05 & est > 0, na.rm = TRUE)
    k_neg <- sum(p < 0.05 & est < 0, na.rm = TRUE)
    bt_ci <- if (n_ok > 0) binom.test(k_rej, n_ok)$conf.int else c(NA_real_, NA_real_)
    n_est <- sum(!is.na(est))
    b     <- if (n_est > 0) mean(est - bt, na.rm = TRUE) else NA_real_
    cov_v <- if (n_est > 0) mean((est - z975 * se <= bt) & (est + z975 * se >= bt), na.rm = TRUE) else NA_real_
    .(
      n_reps            = n_tot,
      n_conv            = n_ok,
      conv_pct          = round(100 * n_ok / n_tot, 1),
      mean_cens_pct     = round(mean(pct_cens), 1),
      bias              = round(b, 4),
      rel_bias_pct      = if (bt != 0 && !is.na(b)) round(100 * b / bt, 1) else NA_real_,
      rmse              = if (n_est > 0) round(sqrt(mean((est - bt)^2, na.rm = TRUE)), 4) else NA_real_,
      cov95_pct         = round(100 * cov_v, 1),
      fpr_cond_pct      = round(100 * k_rej / max(1L, n_ok), 1),
      fpr_uncond_pct    = round(100 * k_rej / n_tot, 1),
      ci95_cond         = sprintf("%.2f-%.2f", 100 * bt_ci[1], 100 * bt_ci[2]),
      right_sign_pow    = if (bt > 0) round(100 * k_pos / max(1L, n_ok), 1) else NA_real_,
      wrong_sign_rej    = if (bt > 0) round(100 * k_neg / max(1L, n_ok), 1) else NA_real_
    )
  }, by = by_cols]
}

run_interactions <- function() {
  t0 <- proc.time()
  n_cores <- min(4L, max(1L, detectCores(logical = FALSE) - 1L))
  cat(sprintf("Running 02_sim_interactions.R on %d cores...\n", n_cores))
  cl <- makeCluster(n_cores)
  on.exit(stopCluster(cl), add = TRUE)
  clusterEvalQ(cl, { library(data.table); library(survival); library(MASS); RNGkind("Mersenne-Twister") })
  clusterExport(cl, c("discretize_mic", "ols_hc3_term", "extract_sv_int", "extract_polr_int"), envir = environment())

  regimes <- rbindlist(list(
    data.table(regime = "1_Low",     mu_wt =  0.5, low_cut = -1, high_cut = 5),
    data.table(regime = "2_Mod",     mu_wt =  0.4, low_cut =  0, high_cut = 3),
    data.table(regime = "3_High",    mu_wt = -0.3, low_cut =  0, high_cut = 2),
    data.table(regime = "4_Extreme", mu_wt = -0.9, low_cut =  0, high_cut = 1)
  ))

  # ---- MODULE C: All 4 regimes x beta_int in {0.0, 0.5} (500 reps, 1 seed) ---
  cat("[1/3] Module C (500 reps, unified seed 20261207 + 90000)...\n")
  grid_C <- regimes[, .(beta_int = c(0.0, 0.5)), by = .(regime, mu_wt, low_cut, high_cut)]
  worker_C <- function(idx, gdt, n_reps, bseed) {
    sc <- gdt[idx]; set.seed(bseed + idx * 1009L)
    out <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      lin <- rbinom(1000L, 1L, 0.30); x <- rbinom(1000L, 1L, 0.25)
      y <- sc$mu_wt + 2.0 * x - 1.3 * lin + sc$beta_int * x * lin + rnorm(1000L, 0, 0.8)
      d <- discretize_mic(y, sc$low_cut, sc$high_cut)
      df <- data.frame(x=x, lin=lin, y_nom=d$y_nom, y_mid=d$y_mid, t_low=d$t_low, t_high=d$t_high, i_low=d$i_low, i_high=d$i_high)
      r1 <- summary(lm(y_nom ~ x * lin, data=df))$coefficients["x:lin", c("Estimate","Std. Error","Pr(>|t|)")]
      r2 <- summary(lm(y_mid ~ x * lin, data=df))$coefficients["x:lin", c("Estimate","Std. Error","Pr(>|t|)")]
      r3 <- extract_sv_int(tryCatch(suppressWarnings(survreg(Surv(t_low, t_high, type="interval2") ~ x * lin, data=df, dist="gaussian")), error=function(e) NULL))
      r4 <- extract_sv_int(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x * lin, data=df, dist="gaussian")), error=function(e) NULL))
      r5 <- extract_sv_int(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x * lin, data=df, dist="logistic")), error=function(e) NULL))
      out[[r]] <- data.table(
        method = c("OLS_nominal","OLS_midpoint","Tobit_bounds_upper","Interval_Gaussian","Interval_Logistic"),
        est = c(r1[1],r2[1],r3[1],r4[1],r5[1]), se = c(r1[2],r2[2],r3[2],r4[2],r5[2]), p = c(r1[3],r2[3],r3[3],r4[3],r5[3]),
        pct_cens = d$pct_cens
      )
    }
    dt <- rbindlist(out); dt[, `:=`(regime=sc$regime, beta_int=sc$beta_int)]; dt
  }
  raw_C <- rbindlist(parLapply(cl, seq_len(nrow(grid_C)), worker_C, gdt=grid_C, n_reps=500L, bseed=20261207L + 90000L))
  sum_C <- summarize_inter(raw_C, c("beta_int","regime","method"))
  fwrite(sum_C, "outputs/sim/02C_moduleC.csv")

  # ---- MODULE F: Unified 2,000-rep Normal grid (ALL 6 estimators, 1 seed) ----
  cat("[2/3] Module F (2,000 reps, all 6 estimators unified on seed 20261209)...\n")
  grid_F <- regimes[regime %in% c("2_Mod","3_High"),
                    .(delta = c(0.0, -0.5, -1.0, -1.3, -2.0), beta_int = 0.0), by = .(regime, mu_wt, low_cut, high_cut)]
  worker_F <- function(idx, gdt, n_reps, bseed) {
    sc <- gdt[idx]; set.seed(bseed + idx * 1009L)
    out <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      lin <- rbinom(1000L, 1L, 0.30)
      x   <- rbinom(1000L, 1L, ifelse(lin == 1L, 0.35, 0.15))
      y   <- sc$mu_wt + 2.0 * x + sc$delta * lin + rnorm(1000L, 0, 0.8)
      d   <- discretize_mic(y, sc$low_cut, sc$high_cut)
      df  <- data.frame(x=x, lin=lin, y_nom=d$y_nom, y_mid=d$y_mid, t_low=d$t_low, t_high=d$t_high, i_low=d$i_low, i_high=d$i_high)
      m_nom <- lm(y_nom ~ x * lin, data=df); m_mid <- lm(y_mid ~ x * lin, data=df)
      r1 <- summary(m_nom)$coefficients["x:lin", c("Estimate","Std. Error","Pr(>|t|)")]
      r2 <- ols_hc3_term(m_nom)
      r3 <- summary(m_mid)$coefficients["x:lin", c("Estimate","Std. Error","Pr(>|t|)")]
      r4 <- ols_hc3_term(m_mid)
      r5 <- extract_sv_int(tryCatch(suppressWarnings(survreg(Surv(t_low, t_high, type="interval2") ~ x * lin, data=df, dist="gaussian")), error=function(e) NULL))
      r6 <- extract_sv_int(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x * lin, data=df, dist="gaussian")), error=function(e) NULL))
      out[[r]] <- data.table(
        method = c("OLS_nominal-classical","OLS_nominal-HC3","OLS_midpoint-classical","OLS_midpoint-HC3","Tobit_bounds_upper","Interval_Gaussian"),
        est = c(r1[1],r2[1],r3[1],r4[1],r5[1],r6[1]), se = c(r1[2],r2[2],r3[2],r4[2],r5[2],r6[2]), p = c(r1[3],r2[3],r3[3],r4[3],r5[3],r6[3]),
        pct_cens = d$pct_cens
      )
    }
    dt <- rbindlist(out); dt[, `:=`(regime=sc$regime, delta=sc$delta, beta_int=0.0)]; dt
  }
  raw_F <- rbindlist(parLapply(cl, seq_len(nrow(grid_F)), worker_F, gdt=grid_F, n_reps=2000L, bseed=20261209L))
  sum_F <- summarize_inter(raw_F, c("regime","delta","beta_int","method"))
  fwrite(sum_F, "outputs/sim/02F_moduleF.csv")

  # ---- MODULE F2: Unified 1,000-rep Extended grid (ALL 6 estimators, 1 seed) -
  cat("[3/3] Module F2 (1,000 reps, Normal/t5/Gamma/Hetero x all 6 estimators unified on seed 20261214)...\n")
  grid_F2 <- rbindlist(lapply(c("Normal","HeavyTail_t5","Skewed_Gamma","Heterosced_Mut1.5x"), function(et) {
    regimes[regime %in% c("2_Mod","3_High"),
            .(delta = c(0.0, -1.0, -1.3), err_type = et, beta_int = 0.0), by = .(regime, mu_wt, low_cut, high_cut)]
  }))
  worker_F2 <- function(idx, gdt, n_reps, bseed) {
    sc <- gdt[idx]; set.seed(bseed + idx * 1009L)
    out <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      lin <- rbinom(1000L, 1L, 0.30)
      x   <- rbinom(1000L, 1L, ifelse(lin == 1L, 0.35, 0.15))
      err <- if (sc$err_type == "Normal") rnorm(1000L, 0, 0.8)
             else if (sc$err_type == "HeavyTail_t5") rt(1000L, df = 5) * (0.8 / sqrt(5 / 3))
             else if (sc$err_type == "Skewed_Gamma") ((rgamma(1000L, 4, 1) - 4) / 2) * 0.8
             else rnorm(1000L, 0, ifelse(x == 1L, 1.05, 0.70))
      y <- sc$mu_wt + 2.0 * x + sc$delta * lin + err
      d <- discretize_mic(y, sc$low_cut, sc$high_cut)
      df <- data.frame(x=x, lin=lin, y_nom=d$y_nom, t_low=d$t_low, t_high=d$t_high, i_low=d$i_low, i_high=d$i_high, ord_f=d$ord_f)
      r1 <- ols_hc3_term(lm(y_nom ~ x * lin, data=df))
      r2 <- extract_sv_int(tryCatch(suppressWarnings(survreg(Surv(t_low, t_high, type="interval2") ~ x * lin, data=df, dist="gaussian")), error=function(e) NULL))
      r3 <- extract_sv_int(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x * lin, data=df, dist="gaussian")), error=function(e) NULL))
      r4 <- extract_sv_int(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x * lin, data=df, dist="logistic")), error=function(e) NULL))
      r5 <- extract_sv_int(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x * lin + strata(x), data=df, dist="gaussian")), error=function(e) NULL))
      r6 <- extract_polr_int(df)
      out[[r]] <- data.table(
        method = c("OLS_nominal-HC3","Tobit_bounds_upper","Interval_Gaussian","Interval_Logistic","Interval_Heterosced","Ordinal_PO"),
        est = c(r1[1],r2[1],r3[1],r4[1],r5[1],r6[1]), se = c(r1[2],r2[2],r3[2],r4[2],r5[2],r6[2]), p = c(r1[3],r2[3],r3[3],r4[3],r5[3],r6[3]),
        pct_cens = d$pct_cens
      )
    }
    dt <- rbindlist(out); dt[, `:=`(err_type=sc$err_type, regime=sc$regime, delta=sc$delta, beta_int=0.0)]; dt
  }
  raw_F2 <- rbindlist(parLapply(cl, seq_len(nrow(grid_F2)), worker_F2, gdt=grid_F2, n_reps=1000L, bseed=20261214L))
  sum_F2 <- summarize_inter(raw_F2, c("err_type","regime","delta","beta_int","method"))
  fwrite(sum_F2, "outputs/sim/02F2_moduleF2.csv")

  cat(sprintf("02_sim_interactions.R completed in %.1f s.\n", (proc.time() - t0)[["elapsed"]]))
}

run_interactions()

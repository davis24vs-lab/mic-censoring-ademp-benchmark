# ==============================================================================
# 01_sim_main_effects.R
# Consolidated ADEMP Main-Effect Simulations: Modules A, B, D, and E
# - Relative paths (run from repository root)
# - Strict convergence criterion: is.finite(est) & is.finite(se) & se <= 20
#   and convergence == 0 for MASS::polr()
# - Conditional (NA excluded) and unconditional rates reported separately
# - Unified single-seed (20261212) 7-estimator Module E incl. Tobit_midpoint
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(MASS)
  library(parallel)
})

dir.create("outputs/sim", recursive = TRUE, showWarnings = FALSE)
RNGkind("Mersenne-Twister")

gen_errors <- function(n, sigma, err_dist) {
  if (err_dist == "Normal") return(rnorm(n, 0, sigma))
  if (err_dist == "HeavyTail_t5") return(rt(n, df = 5) * (sigma / sqrt(5 / 3)))
  if (err_dist == "Skewed_Gamma") return(((rgamma(n, shape = 4, rate = 1) - 4) / 2) * sigma)
  stop("Unknown err_dist: ", err_dist)
}

discretize_mic <- function(y_true, low_cut, high_cut) {
  well     <- ceiling(y_true)
  is_left  <- y_true <= low_cut
  is_right <- y_true > high_cut
  y_nom    <- pmin(pmax(well, low_cut), high_cut)
  y_mid    <- ifelse(is_left, low_cut - 1.0, ifelse(is_right, high_cut + 1.0, y_nom - 0.5))
  t_low    <- ifelse(is_left, -Inf, y_nom)
  t_high   <- ifelse(is_right, Inf, y_nom)
  tm_low   <- ifelse(is_left, -Inf, ifelse(is_right, high_cut, y_nom - 0.5))
  tm_high  <- ifelse(is_right, Inf, ifelse(is_left, low_cut, y_nom - 0.5))
  i_low    <- ifelse(is_left, -Inf, ifelse(is_right, high_cut, y_nom - 1.0))
  i_high   <- ifelse(is_right, Inf, ifelse(is_left, low_cut, y_nom))
  ord_code <- ifelse(is_left, low_cut - 1L, ifelse(is_right, high_cut + 1L, as.integer(y_nom)))
  list(
    y_nom = y_nom, y_mid = y_mid,
    t_low = t_low, t_high = t_high,
    tm_low = tm_low, tm_high = tm_high,
    i_low = i_low, i_high = i_high,
    ord_f = ordered(ord_code),
    is_left = is_left, is_right = is_right,
    pct_left = 100 * mean(is_left), pct_right = 100 * mean(is_right),
    pct_cens = 100 * mean(is_left | is_right)
  )
}

extract_sv <- function(fit, term = "x") {
  if (is.null(fit)) return(c(NA_real_, NA_real_, NA_real_))
  sm <- tryCatch(summary(fit)$table, error = function(e) NULL)
  if (is.null(sm) || !(term %in% rownames(sm))) return(c(NA_real_, NA_real_, NA_real_))
  e <- sm[term, "Value"]; s <- sm[term, "Std. Error"]; p <- sm[term, "p"]
  if (!is.finite(e) || !is.finite(s) || s <= 0 || s > 20 || !is.finite(p)) return(c(NA_real_, NA_real_, NA_real_))
  c(e, s, p)
}

extract_lm <- function(fit, term = "x") {
  sm <- summary(fit)$coefficients
  if (!(term %in% rownames(sm))) return(c(NA_real_, NA_real_, NA_real_))
  c(sm[term, "Estimate"], sm[term, "Std. Error"], sm[term, "Pr(>|t|)"])
}

extract_polr <- function(df, fml = ord_f ~ x, term = "x") {
  tryCatch({
    m <- suppressWarnings(MASS::polr(fml, data = df, Hess = TRUE))
    if (!is.null(m$convergence) && m$convergence != 0L) return(c(NA_real_, NA_real_, NA_real_))
    sm <- coef(summary(m))
    if (!(term %in% rownames(sm))) return(c(NA_real_, NA_real_, NA_real_))
    s <- sm[term, "Std. Error"]; tv <- sm[term, "t value"]
    if (!is.finite(s) || s <= 0 || s > 20 || !is.finite(tv)) return(c(NA_real_, NA_real_, NA_real_))
    c(NA_real_, s, 2 * pnorm(abs(tv), lower.tail = FALSE))
  }, error = function(e) c(NA_real_, NA_real_, NA_real_))
}

summarize_main <- function(dt, by_cols, true_col = "beta_true") {
  z975 <- qnorm(0.975)
  dt[, `:=`(
    err = est - get(true_col),
    covered = ifelse(!is.na(est) & !is.na(se),
                     (est - z975 * se <= get(true_col)) & (est + z975 * se >= get(true_col)),
                     NA),
    reject  = ifelse(!is.na(p), p < 0.05, NA)
  )]
  dt[, {
    n_tot <- .N
    n_est <- sum(!is.na(est))
    n_p   <- sum(!is.na(p))
    b     <- if (n_est > 0) mean(err, na.rm = TRUE) else NA_real_
    sd_e  <- if (n_est > 1) sd(err, na.rm = TRUE) else NA_real_
    cov_c <- if (n_est > 0) mean(covered, na.rm = TRUE) else NA_real_
    rej_c <- if (n_p > 0) mean(reject, na.rm = TRUE) else NA_real_
    rej_u <- sum(reject, na.rm = TRUE) / n_tot
    bt    <- get(true_col)[1]
    .(
      n_reps         = n_tot,
      n_conv         = n_p,
      conv_pct       = round(100 * n_p / n_tot, 1),
      mean_cens_pct  = round(mean(pct_cens), 1),
      mean_left_pct  = round(mean(pct_left), 1),
      mean_right_pct = round(mean(pct_right), 1),
      bias           = round(b, 4),
      bias_mcse      = if (n_est > 1) round(sd_e / sqrt(n_est), 4) else NA_real_,
      rel_bias_pct   = if (bt != 0 && !is.na(b)) round(100 * b / bt, 1) else NA_real_,
      rmse           = if (n_est > 0) round(sqrt(mean(err^2, na.rm = TRUE)), 4) else NA_real_,
      cov95_pct      = round(100 * cov_c, 1),
      cov95_mcse     = if (n_est > 1) round(100 * sqrt(cov_c * (1 - cov_c) / n_est), 1) else NA_real_,
      reject_cond_pct   = round(100 * rej_c, 1),
      reject_uncond_pct = round(100 * rej_u, 1)
    )
  }, by = by_cols]
}

run_main_effects <- function() {
  t0 <- proc.time()
  n_cores <- min(4L, max(1L, detectCores(logical = FALSE) - 1L))
  cat(sprintf("Running 01_sim_main_effects.R on %d cores...\n", n_cores))
  cl <- makeCluster(n_cores)
  on.exit(stopCluster(cl), add = TRUE)
  clusterEvalQ(cl, { library(data.table); library(survival); library(MASS); RNGkind("Mersenne-Twister") })
  clusterExport(cl, c("gen_errors", "discretize_mic", "extract_sv", "extract_lm", "extract_polr"), envir = environment())

  regimes <- rbindlist(list(
    data.table(regime = "1_Low",     mu_wt =  0.5, low_cut = -1, high_cut = 5),
    data.table(regime = "2_Mod",     mu_wt =  0.4, low_cut =  0, high_cut = 3),
    data.table(regime = "3_High",    mu_wt = -0.3, low_cut =  0, high_cut = 2),
    data.table(regime = "4_Extreme", mu_wt = -0.9, low_cut =  0, high_cut = 1)
  ))

  # ---- MODULE A: Full factorial incl. (n=200, p=0.05) ------------------------
  cat("[1/4] Module A (500 reps)...\n")
  grid_A <- rbindlist(list(
    regimes[, .(beta_true = c(0.0, 0.5, 2.0), n = 1000L, prev_mut = 0.20), by = .(regime, mu_wt, low_cut, high_cut)],
    regimes[, .(beta_true = c(0.5, 2.0),      n =  200L, prev_mut = 0.20), by = .(regime, mu_wt, low_cut, high_cut)],
    regimes[, .(beta_true = c(0.5, 2.0),      n = 1000L, prev_mut = 0.05), by = .(regime, mu_wt, low_cut, high_cut)],
    regimes[regime %in% c("3_High", "4_Extreme"),
            .(beta_true = c(0.5, 2.0),        n =  200L, prev_mut = 0.05), by = .(regime, mu_wt, low_cut, high_cut)]
  ))
  grid_A[, `:=`(sigma = 0.8, err_dist = "Normal")]

  worker_AB <- function(idx, gdt, n_reps, bseed) {
    sc <- gdt[idx]; set.seed(bseed + idx * 1009L)
    out <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      x <- rbinom(sc$n, 1L, sc$prev_mut)
      if (sum(x) < 3L) x[seq_len(3L)] <- 1L
      if (sum(x == 0L) < 3L) x[seq_len(3L)] <- 0L
      y <- sc$mu_wt + sc$beta_true * x + gen_errors(sc$n, sc$sigma, sc$err_dist)
      d <- discretize_mic(y, sc$low_cut, sc$high_cut)
      df <- data.frame(x=x, y_nom=d$y_nom, y_mid=d$y_mid, t_low=d$t_low, t_high=d$t_high,
                       i_low=d$i_low, i_high=d$i_high, ord_f=d$ord_f)
      r1 <- extract_lm(lm(y_nom ~ x, data = df))
      r2 <- extract_lm(lm(y_mid ~ x, data = df))
      r3 <- extract_sv(tryCatch(suppressWarnings(survreg(Surv(t_low, t_high, type="interval2") ~ x, data=df, dist="gaussian")), error=function(e) NULL))
      r4 <- extract_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x, data=df, dist="gaussian")), error=function(e) NULL))
      r5 <- extract_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x, data=df, dist="logistic")), error=function(e) NULL))
      r6 <- extract_polr(df)
      out[[r]] <- data.table(
        method = c("OLS_nominal","OLS_midpoint","Tobit_bounds_upper","Interval_Gaussian","Interval_Logistic","Ordinal_PO"),
        est = c(r1[1],r2[1],r3[1],r4[1],r5[1],r6[1]),
        se  = c(r1[2],r2[2],r3[2],r4[2],r5[2],r6[2]),
        p   = c(r1[3],r2[3],r3[3],r4[3],r5[3],r6[3]),
        pct_cens = d$pct_cens, pct_left = d$pct_left, pct_right = d$pct_right
      )
    }
    dt <- rbindlist(out)
    dt[, `:=`(regime=sc$regime, n=sc$n, prev_mut=sc$prev_mut, beta_true=sc$beta_true, err_dist=sc$err_dist)]
    dt
  }

  raw_A <- rbindlist(parLapply(cl, seq_len(nrow(grid_A)), worker_AB, gdt=grid_A, n_reps=500L, bseed=20261207L))
  sum_A <- summarize_main(raw_A, c("n","prev_mut","beta_true","regime","method"))
  fwrite(sum_A, "outputs/sim/01A_moduleA.csv")

  # ---- MODULE B: Distributional robustness (n=500, beta=2.0) -----------------
  cat("[2/4] Module B (Normal, t5, Gamma; 500 reps)...\n")
  grid_B <- rbindlist(lapply(c("Normal","HeavyTail_t5","Skewed_Gamma"), function(ed) {
    regimes[, .(beta_true = 2.0, n = 500L, prev_mut = 0.20, sigma = 0.8, err_dist = ed),
            by = .(regime, mu_wt, low_cut, high_cut)]
  }))
  raw_B <- rbindlist(parLapply(cl, seq_len(nrow(grid_B)), worker_AB, gdt=grid_B, n_reps=500L, bseed=20261257L))
  sum_B <- summarize_main(raw_B, c("err_dist","beta_true","regime","method"))
  fwrite(sum_B, "outputs/sim/01B_moduleB.csv")

  # ---- MODULE D: Heteroscedasticity (sigma_WT=0.70, sigma_mut=1.05) ----------
  cat("[3/4] Module D (Heteroscedastic; 500 reps)...\n")
  grid_D <- regimes[regime %in% c("3_High","4_Extreme"),
                    .(beta_true = c(0.5, 2.0)), by = .(regime, mu_wt, low_cut, high_cut)]
  worker_D <- function(idx, gdt, n_reps, bseed) {
    sc <- gdt[idx]; set.seed(bseed + idx * 1009L)
    out <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      x <- rbinom(1000L, 1L, 0.20)
      y <- sc$mu_wt + sc$beta_true * x + rnorm(1000L, 0, ifelse(x == 1L, 1.05, 0.70))
      d <- discretize_mic(y, sc$low_cut, sc$high_cut)
      df <- data.frame(x=x, y_nom=d$y_nom, t_low=d$t_low, t_high=d$t_high, i_low=d$i_low, i_high=d$i_high)
      r1 <- extract_lm(lm(y_nom ~ x, data=df))
      r2 <- extract_sv(tryCatch(suppressWarnings(survreg(Surv(t_low, t_high, type="interval2") ~ x, data=df, dist="gaussian")), error=function(e) NULL))
      r3 <- extract_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x, data=df, dist="gaussian")), error=function(e) NULL))
      r4 <- extract_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x, data=df, dist="logistic")), error=function(e) NULL))
      r5 <- extract_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x + strata(x), data=df, dist="gaussian")), error=function(e) NULL))
      out[[r]] <- data.table(
        method = c("OLS_nominal","Tobit_bounds_upper","Interval_Gaussian","Interval_Logistic","Interval_Heterosced"),
        est = c(r1[1],r2[1],r3[1],r4[1],r5[1]), se = c(r1[2],r2[2],r3[2],r4[2],r5[2]), p = c(r1[3],r2[3],r3[3],r4[3],r5[3]),
        pct_cens = d$pct_cens, pct_left = d$pct_left, pct_right = d$pct_right
      )
    }
    dt <- rbindlist(out); dt[, `:=`(regime=sc$regime, beta_true=sc$beta_true)]; dt
  }
  raw_D <- rbindlist(parLapply(cl, seq_len(nrow(grid_D)), worker_D, gdt=grid_D, n_reps=500L, bseed=20261208L))
  sum_D <- summarize_main(raw_D, c("beta_true","regime","method"))
  fwrite(sum_D, "outputs/sim/01D_moduleD.csv")

  # ---- MODULE E: Unified single-seed (20261212) 7 estimators -----------------
  cat("[4/4] Module E (Unified 7 estimators; 500 reps)...\n")
  grid_E <- rbindlist(list(
    data.table(geometry="1_Both_Interior",   mu_wt= 1.5, low_cut=-3, high_cut=6, beta_true=1.0),
    data.table(geometry="2_Left_Dominated",  mu_wt=-0.6, low_cut= 0, high_cut=4, beta_true=1.0),
    data.table(geometry="3_Right_Dominated", mu_wt= 1.6, low_cut=-2, high_cut=2, beta_true=1.0),
    data.table(geometry="4_Both_Outer",      mu_wt=-0.5, low_cut= 0, high_cut=1, beta_true=1.0)
  ))
  worker_E <- function(idx, gdt, n_reps, bseed) {
    sc <- gdt[idx]; set.seed(bseed + idx * 1009L)
    out <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      x <- rbinom(1000L, 1L, 0.25)
      y <- sc$mu_wt + sc$beta_true * x + rnorm(1000L, 0, 0.8)
      d <- discretize_mic(y, sc$low_cut, sc$high_cut)
      df <- data.frame(x=x, y_nom=d$y_nom, y_mid=d$y_mid, t_low=d$t_low, t_high=d$t_high,
                       tm_low=d$tm_low, tm_high=d$tm_high, i_low=d$i_low, i_high=d$i_high)
      r1 <- extract_lm(lm(y_nom ~ x, data=df))
      r2 <- extract_lm(lm(y_mid ~ x, data=df))
      r3 <- extract_sv(tryCatch(suppressWarnings(survreg(Surv(t_low, t_high, type="interval2") ~ x, data=df, dist="gaussian")), error=function(e) NULL))
      r4 <- extract_sv(tryCatch(suppressWarnings(survreg(Surv(tm_low, tm_high, type="interval2") ~ x, data=df, dist="gaussian")), error=function(e) NULL))
      r5 <- extract_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x, data=df, dist="gaussian")), error=function(e) NULL))
      r6 <- extract_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x, data=df, dist="logistic")), error=function(e) NULL))
      r7 <- extract_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x + strata(x), data=df, dist="gaussian")), error=function(e) NULL))
      out[[r]] <- data.table(
        method = c("OLS_nominal","OLS_midpoint","Tobit_bounds_upper","Tobit_midpoint",
                   "Interval_Gaussian","Interval_Logistic","Interval_Heterosced"),
        est = c(r1[1],r2[1],r3[1],r4[1],r5[1],r6[1],r7[1]),
        se  = c(r1[2],r2[2],r3[2],r4[2],r5[2],r6[2],r7[2]),
        p   = c(r1[3],r2[3],r3[3],r4[3],r5[3],r6[3],r7[3]),
        pct_cens = d$pct_cens, pct_left = d$pct_left, pct_right = d$pct_right,
        wt_left = 100*mean(d$is_left[x==0L]), wt_right = 100*mean(d$is_right[x==0L]),
        mut_left = 100*mean(d$is_left[x==1L]), mut_right = 100*mean(d$is_right[x==1L])
      )
    }
    dt <- rbindlist(out); dt[, `:=`(geometry=sc$geometry, beta_true=sc$beta_true)]; dt
  }
  raw_E <- rbindlist(parLapply(cl, seq_len(nrow(grid_E)), worker_E, gdt=grid_E, n_reps=500L, bseed=20261212L))
  sum_E <- summarize_main(raw_E, c("geometry","beta_true","method"))
  fwrite(sum_E, "outputs/sim/01E_moduleE.csv")

  cat(sprintf("01_sim_main_effects.R completed in %.1f s.\n", (proc.time() - t0)[["elapsed"]]))
}

run_main_effects()

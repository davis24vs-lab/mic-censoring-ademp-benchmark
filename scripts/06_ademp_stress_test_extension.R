# ==============================================================================
# Proyecto: Benchmark Metodológico de Regresión en MIC Censurados (ADEMP)
# Script 06: Extensión ADEMP — Pruebas de Estrés (Módulos D, E y F)
#   - Módulo D: Errores heterocedásticos (sigma_mut = 1.5 * sigma_WT) + comparador
#               Interval_Heteroscedastic (survreg con strata(x)).
#   - Módulo E: Geometrías de censura invertidas (demostración mecanística de
#               cuándo el sesgo de Tobit_bounds es positivo, negativo o nulo).
#   - Módulo F: Grilla de offsets basales delta in {0, -0.5, -1.0, -1.3, -2.0}
#               con prevalencia desigual por linaje y 2,000 réplicas (MCSE ~0.5%).
# ==============================================================================

required_pkgs <- c("data.table", "survival", "parallel")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Faltan paquetes: ", paste(missing_pkgs, collapse = ", "))
}

library(data.table)
library(survival)
library(parallel)

proj_dir <- "C:/Users/RHOLANDO/Desktop/Davis/MIC_Censoring_Benchmark"
setwd(proj_dir)
dir.create("outputs/sim", recursive = TRUE, showWarnings = FALSE)

discretize_mic <- function(y_true, low_cut, high_cut) {
  well     <- ceiling(y_true)
  is_left  <- y_true <= low_cut
  is_right <- y_true > high_cut

  y_nom  <- pmin(pmax(well, low_cut), high_cut)
  y_mid  <- ifelse(is_left, low_cut - 1.0, ifelse(is_right, high_cut + 1.0, y_nom - 0.5))
  t_low  <- ifelse(is_left, -Inf, y_nom)
  t_high <- ifelse(is_right, Inf, y_nom)
  i_low  <- ifelse(is_left, -Inf, ifelse(is_right, high_cut, y_nom - 1.0))
  i_high <- ifelse(is_right, Inf, ifelse(is_left, low_cut, y_nom))

  list(
    y_nom = y_nom, y_mid = y_mid,
    t_low = t_low, t_high = t_high,
    i_low = i_low, i_high = i_high,
    pct_left  = 100 * mean(is_left),
    pct_right = 100 * mean(is_right),
    pct_cens  = 100 * mean(is_left | is_right)
  )
}

fit_main_with_het <- function(x, disc) {
  df <- data.frame(
    x = x, y_nom = disc$y_nom, y_mid = disc$y_mid,
    t_low = disc$t_low, t_high = disc$t_high,
    i_low = disc$i_low, i_high = disc$i_high
  )
  ex_lm <- function(fit) {
    sm <- summary(fit)$coefficients
    if (!("x" %in% rownames(sm))) return(c(NA_real_, NA_real_, NA_real_))
    c(sm["x", "Estimate"], sm["x", "Std. Error"], sm["x", "Pr(>|t|)"])
  }
  ex_sv <- function(fit) {
    if (is.null(fit)) return(c(NA_real_, NA_real_, NA_real_))
    sm <- summary(fit)$table
    if (!("x" %in% rownames(sm))) return(c(NA_real_, NA_real_, NA_real_))
    est <- sm["x", "Value"]; se <- sm["x", "Std. Error"]; pv <- sm["x", "p"]
    if (!is.finite(est) || !is.finite(se) || se > 20) return(c(NA_real_, NA_real_, NA_real_))
    c(est, se, pv)
  }

  r1 <- ex_lm(lm(y_nom ~ x, data = df))
  r2 <- ex_lm(lm(y_mid ~ x, data = df))
  r3 <- ex_sv(tryCatch(survreg(Surv(t_low, t_high, type = "interval2") ~ x, data = df, dist = "gaussian"), error = function(e) NULL))
  r4 <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x, data = df, dist = "gaussian"), error = function(e) NULL))
  r5 <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x, data = df, dist = "logistic"), error = function(e) NULL))
  r6 <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x + strata(x), data = df, dist = "gaussian"), error = function(e) NULL))

  data.table(
    method = c("OLS_nominal", "OLS_midpoint", "Tobit_bounds", "Interval_Gaussian", "Interval_Logistic", "Interval_Heterosced"),
    est    = c(r1[1], r2[1], r3[1], r4[1], r5[1], r6[1]),
    se     = c(r1[2], r2[2], r3[2], r4[2], r5[2], r6[2]),
    p      = c(r1[3], r2[3], r3[3], r4[3], r5[3], r6[3])
  )
}

fit_inter_4 <- function(x, lin, disc) {
  df <- data.frame(
    x = x, lin = lin, y_nom = disc$y_nom, y_mid = disc$y_mid,
    t_low = disc$t_low, t_high = disc$t_high,
    i_low = disc$i_low, i_high = disc$i_high
  )
  ex_lm <- function(fit) {
    sm <- summary(fit)$coefficients
    if (!("x:lin" %in% rownames(sm))) return(c(NA_real_, NA_real_, NA_real_))
    c(sm["x:lin", "Estimate"], sm["x:lin", "Std. Error"], sm["x:lin", "Pr(>|t|)"])
  }
  ex_sv <- function(fit) {
    if (is.null(fit)) return(c(NA_real_, NA_real_, NA_real_))
    sm <- summary(fit)$table
    if (!("x:lin" %in% rownames(sm))) return(c(NA_real_, NA_real_, NA_real_))
    est <- sm["x:lin", "Value"]; se <- sm["x:lin", "Std. Error"]; pv <- sm["x:lin", "p"]
    if (!is.finite(est) || !is.finite(se) || se > 20) return(c(NA_real_, NA_real_, NA_real_))
    c(est, se, pv)
  }

  r1 <- ex_lm(lm(y_nom ~ x * lin, data = df))
  r2 <- ex_lm(lm(y_mid ~ x * lin, data = df))
  r3 <- ex_sv(tryCatch(survreg(Surv(t_low, t_high, type = "interval2") ~ x * lin, data = df, dist = "gaussian"), error = function(e) NULL))
  r4 <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x * lin, data = df, dist = "gaussian"), error = function(e) NULL))

  data.table(
    method = c("OLS_nominal", "OLS_midpoint", "Tobit_bounds", "Interval_Gaussian"),
    est    = c(r1[1], r2[1], r3[1], r4[1]),
    se     = c(r1[2], r2[2], r3[2], r4[2]),
    p      = c(r1[3], r2[3], r3[3], r4[3])
  )
}

summarize_ademp <- function(dt, by_cols, true_col = "beta_true") {
  dt[, `:=`(
    err     = est - get(true_col),
    covered = !is.na(est) & !is.na(se) & (est - 1.96 * se <= get(true_col)) & (est + 1.96 * se >= get(true_col)),
    reject  = !is.na(p) & (p < 0.05)
  )]
  dt[, {
    n_ok <- sum(!is.na(est))
    n_p  <- sum(!is.na(p))
    b    <- mean(err, na.rm = TRUE)
    sd_e <- sd(err, na.rm = TRUE)
    cov_v <- mean(covered, na.rm = TRUE)
    rej_v <- mean(reject, na.rm = TRUE)
    bt   <- get(true_col)[1]
    .(
      mean_cens_pct  = round(mean(pct_cens), 1),
      mean_left_pct  = round(mean(pct_left), 1),
      mean_right_pct = round(mean(pct_right), 1),
      conv_pct       = round(100 * mean(!is.na(est)), 1),
      bias           = round(b, 4),
      bias_mcse      = if (n_ok > 1) round(sd_e / sqrt(n_ok), 4) else NA_real_,
      rel_bias_pct   = if (bt != 0 && !is.na(b)) round(100 * b / bt, 1) else NA_real_,
      rmse           = round(sqrt(mean(err^2, na.rm = TRUE)), 4),
      cov95_pct      = round(100 * cov_v, 1),
      cov95_mcse     = if (n_ok > 1) round(100 * sqrt(cov_v * (1 - cov_v) / n_ok), 1) else NA_real_,
      reject_pct     = round(100 * rej_v, 1),
      reject_mcse    = if (n_p > 1) round(100 * sqrt(rej_v * (1 - rej_v) / n_p), 1) else NA_real_
    )
  }, by = by_cols]
}

run_stress_tests <- function(seed = 20261208L) {
  t0 <- proc.time()
  n_cores <- min(4L, max(1L, detectCores(logical = FALSE) - 1L))
  cat(sprintf("\nIniciando Extensión ADEMP (Módulos D, E y F) en %d núcleos...\n", n_cores))

  cl <- makeCluster(n_cores)
  on.exit(stopCluster(cl), add = TRUE)
  clusterEvalQ(cl, { library(data.table); library(survival) })
  clusterExport(cl, c("discretize_mic", "fit_main_with_het", "fit_inter_4"), envir = environment())

  # ---- MÓDULO D: Heterocedasticidad (sigma_wt=0.7, sigma_mut=1.05, 500 reps) -
  cat("\n[Módulo D] Heterocedasticidad (sigma_mut = 1.5 * sigma_WT, 500 réplicas)...\n")
  reg_D <- rbindlist(list(
    data.table(regime = "1_Low",     mu_wt =  0.5, low_cut = -1, high_cut = 5),
    data.table(regime = "2_Mod",     mu_wt =  0.4, low_cut =  0, high_cut = 3),
    data.table(regime = "3_High",    mu_wt = -0.3, low_cut =  0, high_cut = 2),
    data.table(regime = "4_Extreme", mu_wt = -0.9, low_cut =  0, high_cut = 1)
  ))
  grid_D <- reg_D[, .(beta_true = c(0.5, 2.0)), by = .(regime, mu_wt, low_cut, high_cut)]

  worker_D <- function(idx, gdt, n_reps, bseed) {
    sc <- gdt[idx]
    set.seed(bseed + idx * 1009L)
    res_l <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      x <- rbinom(1000L, 1L, 0.20)
      sd_vec <- ifelse(x == 1L, 1.05, 0.70)
      y_true <- sc$mu_wt + sc$beta_true * x + rnorm(1000L, 0, sd_vec)
      disc <- discretize_mic(y_true, sc$low_cut, sc$high_cut)
      out <- fit_main_with_het(x, disc)
      out[, `:=`(rep = r, pct_cens = disc$pct_cens, pct_left = disc$pct_left, pct_right = disc$pct_right)]
      res_l[[r]] <- out
    }
    dt <- rbindlist(res_l)
    dt[, `:=`(regime = sc$regime, beta_true = sc$beta_true)]
    dt
  }

  raw_D <- rbindlist(parLapply(cl, seq_len(nrow(grid_D)), worker_D, gdt = grid_D, n_reps = 500L, bseed = seed))
  sum_D <- summarize_ademp(raw_D, by_cols = c("regime", "beta_true", "method"))
  setorder(sum_D, beta_true, regime, method)
  fwrite(sum_D, "outputs/sim/06D_heteroscedastic_results.csv")

  # ---- MÓDULO E: Geometrías de censura invertidas (500 reps, beta=1.0) -------
  cat("[Módulo E] Geometrías de censura invertidas (demostración mecanística Tobit)...\n")
  grid_E <- rbindlist(list(
    data.table(geometry = "1_Both_Interior",    mu_wt =  1.5, low_cut = -3, high_cut = 6),
    data.table(geometry = "2_LeftWT_IntMut",    mu_wt = -0.6, low_cut =  0, high_cut = 4),
    data.table(geometry = "3_IntWT_RightMut",   mu_wt =  1.6, low_cut = -2, high_cut = 2),
    data.table(geometry = "4_LeftWT_RightMut",  mu_wt = -0.5, low_cut =  0, high_cut = 1)
  ))
  grid_E[, beta_true := 1.0]

  worker_E <- function(idx, gdt, n_reps, bseed) {
    sc <- gdt[idx]
    set.seed(bseed + idx * 1009L)
    res_l <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      x <- rbinom(1000L, 1L, 0.25)
      y_true <- sc$mu_wt + sc$beta_true * x + rnorm(1000L, 0, 0.8)
      disc <- discretize_mic(y_true, sc$low_cut, sc$high_cut)
      out <- fit_main_with_het(x, disc)
      out[, `:=`(rep = r, pct_cens = disc$pct_cens, pct_left = disc$pct_left, pct_right = disc$pct_right)]
      res_l[[r]] <- out
    }
    dt <- rbindlist(res_l)
    dt[, `:=`(geometry = sc$geometry, beta_true = sc$beta_true)]
    dt
  }

  raw_E <- rbindlist(parLapply(cl, seq_len(nrow(grid_E)), worker_E, gdt = grid_E, n_reps = 500L, bseed = seed + 20000L))
  sum_E <- summarize_ademp(raw_E, by_cols = c("geometry", "beta_true", "method"))
  setorder(sum_E, geometry, method)
  fwrite(sum_E, "outputs/sim/06E_inverted_geometry_results.csv")

  # ---- MÓDULO F: Grilla de offsets delta + prevalencia desigual (2,000 reps) -
  cat("[Módulo F] Grilla de offsets delta in {0, -0.5, -1.0, -1.3, -2.0} + prevalencia desigual (2,000 réplicas)...\n")
  reg_F <- rbindlist(list(
    data.table(regime = "2_Mod_40pct",  mu_wt =  0.4, low_cut = 0, high_cut = 3),
    data.table(regime = "3_High_65pct", mu_wt = -0.3, low_cut = 0, high_cut = 2)
  ))
  grid_F <- reg_F[, .(delta = c(0.0, -0.5, -1.0, -1.3, -2.0)), by = .(regime, mu_wt, low_cut, high_cut)]
  grid_F[, beta_int := 0.0]

  worker_F <- function(idx, gdt, n_reps, bseed) {
    sc <- gdt[idx]
    set.seed(bseed + idx * 1009L)
    res_l <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      lin <- rbinom(1000L, 1L, 0.30)
      # Prevalencia desigual realista por linaje (15% en L0 vs 35% en L1)
      p_x <- ifelse(lin == 1L, 0.35, 0.15)
      x   <- rbinom(1000L, 1L, p_x)
      y_true <- sc$mu_wt + 2.0 * x + sc$delta * lin + rnorm(1000L, 0, 0.8)
      disc <- discretize_mic(y_true, sc$low_cut, sc$high_cut)
      out <- fit_inter_4(x, lin, disc)
      out[, `:=`(rep = r, pct_cens = disc$pct_cens, pct_left = disc$pct_left, pct_right = disc$pct_right)]
      res_l[[r]] <- out
    }
    dt <- rbindlist(res_l)
    dt[, `:=`(regime = sc$regime, delta = sc$delta, beta_int = 0.0)]
    dt
  }

  raw_F <- rbindlist(parLapply(cl, seq_len(nrow(grid_F)), worker_F, gdt = grid_F, n_reps = 2000L, bseed = seed + 40000L))
  sum_F <- summarize_ademp(raw_F, by_cols = c("regime", "delta", "beta_int", "method"), true_col = "beta_int")
  setorder(sum_F, regime, delta, method)
  fwrite(sum_F, "outputs/sim/06F_offset_grid_2000reps.csv")

  elapsed <- round((proc.time() - t0)[["elapsed"]], 1)
  cat(sprintf("\nExtensión ADEMP completada en %.1f segundos.\n", elapsed))

  cat("\n--- Módulo D: Heterocedasticidad (High/Extreme, beta=2.0) ---\n")
  print(sum_D[beta_true == 2.0 & regime %in% c("3_High", "4_Extreme"),
              .(regime, method, mean_cens_pct, rel_bias_pct, rmse, cov95_pct)])

  cat("\n--- Módulo E: Geometrías invertidas (Tobit cambia de signo según asimetría) ---\n")
  print(sum_E[method %in% c("OLS_nominal", "Tobit_bounds", "Interval_Gaussian"),
              .(geometry, method, mean_left_pct, mean_right_pct, rel_bias_pct, cov95_pct)])

  cat("\n--- Módulo F: Error Tipo I de interacción (2,000 réplicas, MCSE ~0.5%) ---\n")
  print(sum_F[, .(regime, delta, method, mean_cens_pct, bias, reject_pct, reject_mcse)])
}

run_stress_tests()

# ==============================================================================
# Proyecto: Benchmark Metodológico de Regresión en MIC Censurados (ADEMP)
# Script 02: Simulación Monte Carlo Completa (500 réplicas, paralelo en Windows)
#
# Módulos incluidos (estándar ADEMP de Morris et al., Stat Med 2019):
#   - Módulo A: Grilla principal (4 regímenes de censura ~5%/30%/60%/80% x
#               3 betas [0, 0.5, 2.0] x n [200, 1000] + prevalencia rara 5%).
#   - Módulo B: Robustez frente a errores no normales (Normal, t5 colas pesadas,
#               Gamma asimétrica), comparando además Interval_Logistic vs Gaussian.
#   - Módulo C: Interacción mutación x linaje con desplazamiento basal asimétrico
#               (evalúa epistasis espuria / error Tipo I cuando beta_int = 0).
#
# Salidas en outputs/sim/:
#   - 02A_primary_ademp_results.csv   (con MCSE para sesgo, RMSE, cobertura y rechazo)
#   - 02B_nonnormal_robustness.csv
#   - 02C_spurious_interaction_results.csv
# ==============================================================================

required_pkgs <- c("data.table", "survival", "MASS", "parallel")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Faltan paquetes: ", paste(missing_pkgs, collapse = ", "))
}

library(data.table)
library(survival)
library(MASS)
library(parallel)

proj_dir <- "C:/Users/RHOLANDO/Desktop/Davis/MIC_Censoring_Benchmark"
if (!dir.exists(proj_dir)) dir.create(proj_dir, recursive = TRUE)
setwd(proj_dir)
dir.create("outputs/sim", recursive = TRUE, showWarnings = FALSE)

# 1. Generadores de datos y evaluadores (autocontenidos para workers paralelos)
gen_errors <- function(n, sigma, err_dist) {
  if (err_dist == "Normal") {
    return(rnorm(n, mean = 0, sd = sigma))
  } else if (err_dist == "HeavyTail_t5") {
    return(rt(n, df = 5) * (sigma / sqrt(5 / 3)))
  } else if (err_dist == "Skewed_Gamma") {
    # Gamma(shape=4, rate=1) tiene media=4, sd=2; centramos y escalamos a sd=sigma
    g <- rgamma(n, shape = 4, rate = 1)
    return(((g - 4) / 2) * sigma)
  }
  stop("err_dist no reconocida: ", err_dist)
}

discretize_mic <- function(y_true, low_cut, high_cut) {
  well     <- ceiling(y_true)
  is_left  <- y_true <= low_cut
  is_right <- y_true > high_cut

  y_nom <- pmin(pmax(well, low_cut), high_cut)
  y_mid <- ifelse(is_left, low_cut - 1.0,
           ifelse(is_right, high_cut + 1.0, y_nom - 0.5))

  t_low  <- ifelse(is_left, -Inf, y_nom)
  t_high <- ifelse(is_right, Inf, y_nom)

  i_low  <- ifelse(is_left, -Inf, ifelse(is_right, high_cut, y_nom - 1.0))
  i_high <- ifelse(is_right, Inf, ifelse(is_left, low_cut, y_nom))

  ord_code <- ifelse(is_left, low_cut - 1L, ifelse(is_right, high_cut + 1L, as.integer(y_nom)))

  list(
    y_nom = y_nom, y_mid = y_mid,
    t_low = t_low, t_high = t_high,
    i_low = i_low, i_high = i_high,
    ord_f = ordered(ord_code),
    pct_left  = 100 * mean(is_left),
    pct_right = 100 * mean(is_right),
    pct_cens  = 100 * mean(is_left | is_right)
  )
}

fit_6_methods_main <- function(x, disc) {
  df <- data.frame(
    x = x, y_nom = disc$y_nom, y_mid = disc$y_mid,
    t_low = disc$t_low, t_high = disc$t_high,
    i_low = disc$i_low, i_high = disc$i_high,
    ord_f = disc$ord_f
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
    c(sm["x", "Value"], sm["x", "Std. Error"], sm["x", "p"])
  }

  r1 <- ex_lm(lm(y_nom ~ x, data = df))
  r2 <- ex_lm(lm(y_mid ~ x, data = df))
  r3 <- ex_sv(tryCatch(survreg(Surv(t_low, t_high, type = "interval2") ~ x, data = df, dist = "gaussian"), error = function(e) NULL))
  r4 <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x, data = df, dist = "gaussian"), error = function(e) NULL))
  r5 <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x, data = df, dist = "logistic"), error = function(e) NULL))

  r6 <- tryCatch({
    m6 <- suppressWarnings(MASS::polr(ord_f ~ x, data = df, Hess = TRUE))
    tv <- coef(summary(m6))["x", "t value"]
    c(NA_real_, NA_real_, 2 * pnorm(abs(tv), lower.tail = FALSE))
  }, error = function(e) c(NA_real_, NA_real_, NA_real_))

  data.table(
    method = c("OLS_nominal", "OLS_midpoint", "Tobit_bounds", "Interval_Gaussian", "Interval_Logistic", "Ordinal_PO"),
    est    = c(r1[1], r2[1], r3[1], r4[1], r5[1], r6[1]),
    se     = c(r1[2], r2[2], r3[2], r4[2], r5[2], r6[2]),
    p      = c(r1[3], r2[3], r3[3], r4[3], r5[3], r6[3])
  )
}

fit_5_methods_interaction <- function(x, lin, disc) {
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
    c(sm["x:lin", "Value"], sm["x:lin", "Std. Error"], sm["x:lin", "p"])
  }

  r1 <- ex_lm(lm(y_nom ~ x * lin, data = df))
  r2 <- ex_lm(lm(y_mid ~ x * lin, data = df))
  r3 <- ex_sv(tryCatch(survreg(Surv(t_low, t_high, type = "interval2") ~ x * lin, data = df, dist = "gaussian"), error = function(e) NULL))
  r4 <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x * lin, data = df, dist = "gaussian"), error = function(e) NULL))
  r5 <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x * lin, data = df, dist = "logistic"), error = function(e) NULL))

  data.table(
    method = c("OLS_nominal", "OLS_midpoint", "Tobit_bounds", "Interval_Gaussian", "Interval_Logistic"),
    est    = c(r1[1], r2[1], r3[1], r4[1], r5[1]),
    se     = c(r1[2], r2[2], r3[2], r4[2], r5[2]),
    p      = c(r1[3], r2[3], r3[3], r4[3], r5[3])
  )
}

# Resumen ADEMP con MCSE (Morris et al., 2019)
summarize_ademp <- function(dt, by_cols, true_col = "beta_true") {
  dt[, `:=`(
    err     = est - get(true_col),
    covered = !is.na(est) & !is.na(se) & (est - 1.96 * se <= get(true_col)) & (est + 1.96 * se >= get(true_col)),
    reject  = !is.na(p) & (p < 0.05)
  )]

  dt[, {
    n_ok   <- sum(!is.na(est))
    n_p    <- sum(!is.na(p))
    b      <- mean(err, na.rm = TRUE)
    emp_sd <- sd(err, na.rm = TRUE)
    rmse_v <- sqrt(mean(err^2, na.rm = TRUE))
    cov_v  <- mean(covered, na.rm = TRUE)
    rej_v  <- mean(reject, na.rm = TRUE)
    bt     <- get(true_col)[1]

    .(
      mean_cens_pct = round(mean(pct_cens), 1),
      mean_left_pct = round(mean(pct_left), 1),
      mean_right_pct = round(mean(pct_right), 1),
      conv_pct      = round(100 * mean(!is.na(p)), 1),
      bias          = round(b, 4),
      bias_mcse     = if (n_ok > 1) round(emp_sd / sqrt(n_ok), 4) else NA_real_,
      rel_bias_pct  = if (bt != 0 && !is.na(b)) round(100 * b / bt, 1) else NA_real_,
      rmse          = round(rmse_v, 4),
      cov95_pct     = round(100 * cov_v, 1),
      cov95_mcse    = if (n_ok > 1) round(100 * sqrt(cov_v * (1 - cov_v) / n_ok), 1) else NA_real_,
      reject_pct    = round(100 * rej_v, 1),
      reject_mcse   = if (n_p > 1) round(100 * sqrt(rej_v * (1 - rej_v) / n_p), 1) else NA_real_
    )
  }, by = by_cols]
}

# 2. Orquestación paralela en Windows ------------------------------------------
run_full_ademp <- function(n_reps = 500L, seed = 20261207L) {
  t0 <- proc.time()
  n_cores <- min(4L, max(1L, detectCores(logical = FALSE) - 1L))
  cat(sprintf("\nIniciando simulación ADEMP completa (%d réplicas/escenario en %d núcleos)...\n", n_reps, n_cores))

  cl <- makeCluster(n_cores)
  on.exit(stopCluster(cl), add = TRUE)
  clusterEvalQ(cl, { library(data.table); library(survival); library(MASS) })
  clusterExport(cl, c("gen_errors", "discretize_mic", "fit_6_methods_main", "fit_5_methods_interaction"), envir = environment())

  # 4 regímenes calibrados de censura (~5%, ~30%, ~60%, ~80%) con sigma = 0.8
  regimes <- rbindlist(list(
    data.table(regime = "1_Low_5pct",     mu_wt =  0.5, low_cut = -1, high_cut = 5),
    data.table(regime = "2_Mod_30pct",    mu_wt =  0.4, low_cut =  0, high_cut = 3),
    data.table(regime = "3_High_60pct",   mu_wt = -0.3, low_cut =  0, high_cut = 2),
    data.table(regime = "4_Extreme_80pct",mu_wt = -0.9, low_cut =  0, high_cut = 1)
  ))

  # ---- MÓDULO A: Grilla principal (Normal, n=200 y 1000, prev=0.20 y 0.05) ---
  cat("\n[Módulo A] Corriendo grilla principal (censura x beta x n x prevalencia)...\n")
  grid_A1 <- regimes[, .(beta_true = c(0.0, 0.5, 2.0)), by = .(regime, mu_wt, low_cut, high_cut)]
  grid_A1 <- rbindlist(list(
    copy(grid_A1)[, `:=`(n = 200L,  prev_mut = 0.20)],
    copy(grid_A1)[, `:=`(n = 1000L, prev_mut = 0.20)],
    copy(grid_A1)[, `:=`(n = 1000L, prev_mut = 0.05)]
  ))
  grid_A1[, `:=`(sigma = 0.8, err_dist = "Normal", scen_id = .I)]

  worker_main <- function(idx, grid_dt, n_reps, base_seed) {
    sc <- grid_dt[idx]
    set.seed(base_seed + idx * 1009L)
    out_list <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      x <- rbinom(sc$n, 1L, sc$prev_mut)
      if (sum(x) < 5L) x[seq_len(5L)] <- 1L
      if (sum(x == 0L) < 5L) x[seq_len(5L)] <- 0L
      y_true <- sc$mu_wt + sc$beta_true * x + gen_errors(sc$n, sc$sigma, sc$err_dist)
      disc <- discretize_mic(y_true, sc$low_cut, sc$high_cut)
      res <- fit_6_methods_main(x, disc)
      res[, `:=`(rep = r, pct_cens = disc$pct_cens, pct_left = disc$pct_left, pct_right = disc$pct_right)]
      out_list[[r]] <- res
    }
    dt <- rbindlist(out_list)
    dt[, `:=`(regime = sc$regime, beta_true = sc$beta_true, n = sc$n, prev_mut = sc$prev_mut, err_dist = sc$err_dist)]
    dt
  }

  raw_A <- rbindlist(parLapply(cl, seq_len(nrow(grid_A1)), worker_main, grid_dt = grid_A1, n_reps = n_reps, base_seed = seed))
  sum_A <- summarize_ademp(raw_A, by_cols = c("regime", "n", "prev_mut", "beta_true", "method"))
  setorder(sum_A, beta_true, n, prev_mut, regime, method)
  fwrite(sum_A, "outputs/sim/02A_primary_ademp_results.csv")

  # ---- MÓDULO B: Robustez bajo errores no normales (n=500, prev=0.20) --------
  cat("[Módulo B] Corriendo robustez distribucional (Normal vs t5 vs Gamma asimétrica)...\n")
  grid_B <- regimes[, .(beta_true = c(0.0, 0.5, 2.0)), by = .(regime, mu_wt, low_cut, high_cut)]
  grid_B <- rbindlist(lapply(c("Normal", "HeavyTail_t5", "Skewed_Gamma"), function(ed) {
    copy(grid_B)[, `:=`(n = 500L, prev_mut = 0.20, sigma = 0.8, err_dist = ed)]
  }))
  grid_B[, scen_id := .I]

  raw_B <- rbindlist(parLapply(cl, seq_len(nrow(grid_B)), worker_main, grid_dt = grid_B, n_reps = n_reps, base_seed = seed + 50000L))
  sum_B <- summarize_ademp(raw_B, by_cols = c("err_dist", "regime", "beta_true", "method"))
  setorder(sum_B, err_dist, beta_true, regime, method)
  fwrite(sum_B, "outputs/sim/02B_nonnormal_robustness.csv")

  # ---- MÓDULO C: Interacción espuria bajo desplazamiento basal asimétrico ----
  # Simula un linaje con basal -1.3 log2 (como MXF L3 en CRyPTIC) y beta_int = 0 o 0.5
  cat("[Módulo C] Corriendo prueba de epistasis espuria (interacción mutación x linaje)...\n")
  grid_C <- regimes[, .(beta_int = c(0.0, 0.5)), by = .(regime, mu_wt, low_cut, high_cut)]
  grid_C[, `:=`(n = 1000L, prev_mut = 0.25, prev_lin = 0.30, beta_mut = 2.0, beta_lin = -1.3, sigma = 0.8)]

  worker_inter <- function(idx, grid_dt, n_reps, base_seed) {
    sc <- grid_dt[idx]
    set.seed(base_seed + idx * 1009L)
    out_list <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      x   <- rbinom(sc$n, 1L, sc$prev_mut)
      lin <- rbinom(sc$n, 1L, sc$prev_lin)
      y_true <- sc$mu_wt + sc$beta_mut * x + sc$beta_lin * lin + sc$beta_int * (x * lin) + rnorm(sc$n, 0, sc$sigma)
      disc <- discretize_mic(y_true, sc$low_cut, sc$high_cut)
      res <- fit_5_methods_interaction(x, lin, disc)
      res[, `:=`(rep = r, pct_cens = disc$pct_cens, pct_left = disc$pct_left, pct_right = disc$pct_right)]
      out_list[[r]] <- res
    }
    dt <- rbindlist(out_list)
    dt[, `:=`(regime = sc$regime, beta_int = sc$beta_int)]
    dt
  }

  raw_C <- rbindlist(parLapply(cl, seq_len(nrow(grid_C)), worker_inter, grid_dt = grid_C, n_reps = n_reps, base_seed = seed + 90000L))
  sum_C <- summarize_ademp(raw_C, by_cols = c("regime", "beta_int", "method"), true_col = "beta_int")
  setorder(sum_C, beta_int, regime, method)
  fwrite(sum_C, "outputs/sim/02C_spurious_interaction_results.csv")

  elapsed <- round((proc.time() - t0)[["elapsed"]], 1)
  cat(sprintf("\nSimulación ADEMP finalizada en %.1f segundos.\n", elapsed))

  cat("\n--- Vista rápida Módulo A (n=1000, prev=0.20, beta_true=0.5 y 2.0) ---\n")
  print(sum_A[n == 1000 & prev_mut == 0.20 & beta_true %in% c(0.5, 2.0) & method != "Ordinal_PO",
              .(regime, beta_true, method, mean_cens_pct, rel_bias_pct, rmse, cov95_pct)])

  cat("\n--- Vista rápida Módulo C (Epistasis espuria cuando beta_int = 0 y basal linaje = -1.3) ---\n")
  print(sum_C[beta_int == 0.0, .(regime, method, mean_cens_pct, bias, cov95_pct, reject_pct)])

  invisible(list(A = sum_A, B = sum_B, C = sum_C))
}

run_full_ademp()

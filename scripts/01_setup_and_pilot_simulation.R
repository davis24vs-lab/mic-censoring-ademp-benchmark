# ==============================================================================
# Proyecto: Benchmark Metodológico de Regresión en MIC Censurados (ADEMP)
# Script 01: Inicialización de carpetas + Piloto rápido de simulación Monte Carlo
# Compara 5 métodos en R bajo microdilución seriada (factor 2) y censura L/R:
#   1. OLS_nominal   : lm() usando valor numérico tal cual (<=L -> L, >U -> U)
#   2. OLS_midpoint  : lm() con sustitución clásica (<=L -> L/2, >U -> 2U, exact -> x - 0.5)
#   3. Tobit_bounds  : survreg() censurando solo extremos <=L y >U (exactos puntuales)
#   4. Interval_Full : survreg() con censura por intervalos exacta de microdilución
#   5. Ordinal_PO    : MASS::polr() sobre diluciones ordenadas (error Tipo I y potencia)
# ==============================================================================

required_pkgs <- c("data.table", "survival", "MASS")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Faltan paquetes: ", paste(missing_pkgs, collapse = ", "))
}

library(data.table)
library(survival)
library(MASS)

# 1. Crear estructura limpia del proyecto --------------------------------------
proj_dir <- "C:/Users/RHOLANDO/Desktop/Davis/MIC_Censoring_Benchmark"
dirs <- file.path(proj_dir, c("scripts", "outputs/sim", "outputs/empirical", "outputs/figures"))
for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
setwd(proj_dir)

cat("Proyecto inicializado en:", normalizePath(proj_dir), "\n")

# 2. Generador de datos de microdilución seriada (escala log2) -----------------
sim_mic_plate <- function(n, beta_true, prev_mut = 0.20, mu_wt = 0, sigma = 0.8,
                          low_cut = -3, high_cut = 4, err_dist = c("normal", "t5")) {
  err_dist <- match.arg(err_dist)
  x <- rbinom(n, size = 1L, prob = prev_mut)
  if (sum(x) < 5L) x[seq_len(5L)] <- 1L
  if (sum(x == 0L) < 5L) x[seq_len(5L)] <- 0L

  eps <- if (err_dist == "normal") {
    rnorm(n, mean = 0, sd = sigma)
  } else {
    rt(n, df = 5) * (sigma / sqrt(5 / 3))
  }

  y_true <- mu_wt + beta_true * x + eps
  well <- ceiling(y_true)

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
    x = x, y_nom = y_nom, y_mid = y_mid,
    t_low = t_low, t_high = t_high,
    i_low = i_low, i_high = i_high,
    ord_f = ordered(ord_code),
    pct_left  = 100 * mean(is_left),
    pct_right = 100 * mean(is_right),
    pct_cens  = 100 * mean(is_left | is_right)
  )
}

# 3. Evaluador de los 5 métodos en una réplica ---------------------------------
fit_all_methods <- function(dat) {
  df <- data.frame(
    x      = dat$x,
    y_nom  = dat$y_nom,
    y_mid  = dat$y_mid,
    t_low  = dat$t_low,
    t_high = dat$t_high,
    i_low  = dat$i_low,
    i_high = dat$i_high,
    ord_f  = dat$ord_f
  )

  extract_lm <- function(fit) {
    sm <- summary(fit)$coefficients
    if (!("x" %in% rownames(sm))) return(c(est = NA_real_, se = NA_real_, p = NA_real_))
    c(est = sm["x", "Estimate"], se = sm["x", "Std. Error"], p = sm["x", "Pr(>|t|)"])
  }

  extract_surv <- function(fit) {
    if (is.null(fit)) return(c(est = NA_real_, se = NA_real_, p = NA_real_))
    sm <- summary(fit)$table
    if (!("x" %in% rownames(sm))) return(c(est = NA_real_, se = NA_real_, p = NA_real_))
    c(est = sm["x", "Value"], se = sm["x", "Std. Error"], p = sm["x", "p"])
  }

  r1 <- extract_lm(lm(y_nom ~ x, data = df))
  r2 <- extract_lm(lm(y_mid ~ x, data = df))

  m3 <- tryCatch(survreg(Surv(t_low, t_high, type = "interval2") ~ x, data = df, dist = "gaussian"),
                 error = function(e) NULL)
  r3 <- extract_surv(m3)

  m4 <- tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x, data = df, dist = "gaussian"),
                 error = function(e) NULL)
  r4 <- extract_surv(m4)

  r5 <- tryCatch({
    m5 <- suppressWarnings(MASS::polr(ord_f ~ x, data = df, Hess = TRUE))
    sm5 <- coef(summary(m5))
    tv <- sm5["x", "t value"]
    pv <- 2 * pnorm(abs(tv), lower.tail = FALSE)
    c(est = NA_real_, se = NA_real_, p = pv)
  }, error = function(e) c(est = NA_real_, se = NA_real_, p = NA_real_))

  rbind(
    data.table(method = "OLS_nominal",   est = r1["est"], se = r1["se"], p = r1["p"]),
    data.table(method = "OLS_midpoint",  est = r2["est"], se = r2["se"], p = r2["p"]),
    data.table(method = "Tobit_bounds",  est = r3["est"], se = r3["se"], p = r3["p"]),
    data.table(method = "Interval_Full", est = r4["est"], se = r4["se"], p = r4["p"]),
    data.table(method = "Ordinal_PO",    est = r5["est"], se = r5["se"], p = r5["p"])
  )
}

# 4. Piloto rápido (50 réplicas por escenario, ~20-30 segundos) ----------------
run_pilot <- function(n_reps = 50L, seed = 20261207L) {
  set.seed(seed)

  scenarios <- rbindlist(list(
    data.table(regime = "Low_cens",  mu_wt = 0.0,  low_cut = -2, high_cut = 5),
    data.table(regime = "Mod_cens",  mu_wt = -0.5, low_cut = 0,  high_cut = 2),
    data.table(regime = "High_cens", mu_wt = -1.2, low_cut = 0,  high_cut = 1)
  ))

  grid <- scenarios[, .(beta_true = c(0.0, 0.5, 2.0)), by = .(regime, mu_wt, low_cut, high_cut)]
  grid[, `:=`(n = 500L, prev_mut = 0.20, sigma = 0.8, err_dist = "normal")]

  cat(sprintf("\nEjecutando piloto (%d escenarios x %d réplicas)...\n", nrow(grid), n_reps))
  all_res <- vector("list", nrow(grid))

  for (s in seq_len(nrow(grid))) {
    sc <- grid[s]
    rep_list <- vector("list", n_reps)
    cens_vec <- numeric(n_reps)

    for (r in seq_len(n_reps)) {
      dat <- sim_mic_plate(
        n = sc$n, beta_true = sc$beta_true, prev_mut = sc$prev_mut,
        mu_wt = sc$mu_wt, sigma = sc$sigma,
        low_cut = sc$low_cut, high_cut = sc$high_cut, err_dist = sc$err_dist
      )
      cens_vec[r] <- dat$pct_cens
      out <- fit_all_methods(dat)
      out[, rep := r]
      rep_list[[r]] <- out
    }

    dt_s <- rbindlist(rep_list)
    dt_s[, `:=`(
      regime    = sc$regime,
      beta_true = sc$beta_true,
      mean_cens = round(mean(cens_vec), 1)
    )]
    all_res[[s]] <- dt_s
  }

  raw_dt <- rbindlist(all_res)

  raw_dt[, `:=`(
    err     = est - beta_true,
    covered = !is.na(est) & !is.na(se) & (est - 1.96 * se <= beta_true) & (est + 1.96 * se >= beta_true),
    reject  = !is.na(p) & (p < 0.05)
  )]

  summary_dt <- raw_dt[, .(
    mean_cens_pct = mean_cens[1],
    conv_rate_pct = round(100 * mean(!is.na(p)), 1),
    bias          = round(mean(err, na.rm = TRUE), 3),
    rel_bias_pct  = fifelse(beta_true != 0, round(100 * mean(err, na.rm = TRUE) / beta_true, 1), NA_real_),
    rmse          = round(sqrt(mean(err^2, na.rm = TRUE)), 3),
    cov95_pct     = round(100 * mean(covered, na.rm = TRUE), 1),
    reject_pct    = round(100 * mean(reject, na.rm = TRUE), 1)
  ), by = .(regime, beta_true, method)][order(beta_true, regime, method)]

  fwrite(summary_dt, "outputs/sim/01_pilot_ademp_summary.csv")
  cat("\n--- RESUMEN PILOTO ADEMP (beta_true = 0: Error Tipo I | beta > 0: Sesgo, RMSE, Cobertura 95%) ---\n")
  print(summary_dt)
  cat("\nGuardado en:", normalizePath("outputs/sim/01_pilot_ademp_summary.csv"), "\n")
  invisible(summary_dt)
}

run_pilot()

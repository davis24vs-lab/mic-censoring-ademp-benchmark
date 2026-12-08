# ==============================================================================
# Proyecto: Benchmark Metodológico de Regresión en MIC Censurados (ADEMP)
# Script 10: Cierre integral de revisión mayor de Claude (v6 -> v7)
#   1. Módulo F2: Interacciones bajo mala especificación (t5 y heterocedástico)
#      incorporando Interval_Logistic y Ordinal_PO (1,000 réplicas, paralelo).
#   2. Módulo E con control Tobit_midpoint (pozos interiores en k - 0.5) +
#      tasas exactas de censura por brazo (WT vs Mut).
#   3. Volcado de tablas ya calculadas en CSV locales (Módulos B, C, D, Tobit F,
#      convergencia de Ordinal_PO en A) + celda faltante (n=200, p_mut=0.05).
#   4. Auditoría CRyPTIC: columnas de QC en DST_MEASUREMENTS, repetición con QC,
#      AIC entre IG / IL / IH, inclusión de ETH y conteo exacto de mutaciones LEV/25.
#   5. Prevalencia de las 13 variantes curadas DENTRO de cada linaje (% del linaje)
#      y diferencia exacta (curado vs >=50% susceptible) en Tabla 4.
# ==============================================================================

library(data.table)
library(survival)
library(MASS)
library(parallel)

proj_dir    <- "C:/Users/RHOLANDO/Desktop/Davis/MIC_Censoring_Benchmark"
cryptic_dir <- "C:/Users/RHOLANDO/Desktop/Davis/2. Proyecto bioinformático TBC/data/cryptic"
setwd(proj_dir)

t0 <- proc.time()
n_cores <- min(4L, max(1L, detectCores(logical = FALSE) - 1L))

ols_hc3_term <- function(fit, term_name) {
  cf <- coef(fit)
  if (!(term_name %in% names(cf)) || is.na(cf[term_name])) return(c(NA_real_, NA_real_, NA_real_))
  X <- model.matrix(fit); e <- residuals(fit); h <- hatvalues(fit)
  w <- ifelse(h < 0.9999, (e / (1 - h))^2, e^2)
  XtX_inv <- tryCatch(solve(crossprod(X)), error = function(err) NULL)
  if (is.null(XtX_inv)) return(c(NA_real_, NA_real_, NA_real_))
  V_hc3 <- XtX_inv %*% crossprod(X, X * w) %*% XtX_inv
  idx <- which(colnames(X) == term_name)
  est <- cf[term_name]; se <- sqrt(V_hc3[idx, idx])
  c(est, se, 2 * pt(abs(est / se), df = fit$df.residual, lower.tail = FALSE))
}

discretize_mic <- function(y_true, low_cut, high_cut) {
  well     <- ceiling(y_true)
  is_left  <- y_true <= low_cut
  is_right <- y_true > high_cut
  y_nom  <- pmin(pmax(well, low_cut), high_cut)
  y_mid  <- ifelse(is_left, low_cut - 1.0, ifelse(is_right, high_cut + 1.0, y_nom - 0.5))
  t_low  <- ifelse(is_left, -Inf, y_nom)
  t_high <- ifelse(is_right, Inf, y_nom)
  tm_low  <- ifelse(is_left, -Inf, y_nom - 0.5)
  tm_high <- ifelse(is_right, Inf, y_nom - 0.5)
  i_low  <- ifelse(is_left, -Inf, ifelse(is_right, high_cut, y_nom - 1.0))
  i_high <- ifelse(is_right, Inf, ifelse(is_left, low_cut, y_nom))
  ord_code <- ifelse(is_left, low_cut - 1L, ifelse(is_right, high_cut + 1L, as.integer(y_nom)))
  list(y_nom = y_nom, y_mid = y_mid, t_low = t_low, t_high = t_high,
       tm_low = tm_low, tm_high = tm_high, i_low = i_low, i_high = i_high,
       ord_f = ordered(ord_code), is_left = is_left, is_right = is_right,
       pct_left = 100 * mean(is_left), pct_right = 100 * mean(is_right),
       pct_cens = 100 * mean(is_left | is_right))
}

run_all_checks <- function() {
cl <- makeCluster(n_cores)
on.exit(stopCluster(cl), add = TRUE)
clusterEvalQ(cl, { library(data.table); library(survival); library(MASS) })
clusterExport(cl, c("discretize_mic", "ols_hc3_term"), envir = environment())

# ==============================================================================
# [1/5] MÓDULO F2: Interacción bajo mala especificación (t5 y heterocedástico)
#       con OLS_nom_HC3, Tobit_bounds, IntG, IntL y Ordinal_PO (1,000 reps)
# ==============================================================================
cat(sprintf("\n=== [1/5] Módulo F2: Mala especificación (t5 y Heterosced) + IntL + Ordinal_PO (1,000 reps en %d núcleos) ===\n", n_cores))
reg_F2 <- rbindlist(list(
  data.table(regime = "2_Mod",  mu_wt =  0.4, low_cut = 0, high_cut = 3),
  data.table(regime = "3_High", mu_wt = -0.3, low_cut = 0, high_cut = 2)
))
grid_F2 <- reg_F2[, .(delta = c(0.0, -1.0, -1.3)), by = .(regime, mu_wt, low_cut, high_cut)]
grid_F2 <- rbindlist(list(
  copy(grid_F2)[, err_type := "HeavyTail_t5"],
  copy(grid_F2)[, err_type := "Heterosced_Mut1.5x"]
))

worker_F2 <- function(idx, gdt, n_reps, bseed) {
  sc <- gdt[idx]
  set.seed(bseed + idx * 1009L)
  res_l <- vector("list", n_reps)
  ex_sv <- function(fit) {
    if (is.null(fit)) return(c(NA_real_, NA_real_, NA_real_))
    sm <- summary(fit)$table
    if (!("x:lin" %in% rownames(sm))) return(c(NA_real_, NA_real_, NA_real_))
    e <- sm["x:lin", "Value"]; s <- sm["x:lin", "Std. Error"]; p <- sm["x:lin", "p"]
    if (!is.finite(e) || !is.finite(s) || s > 20) return(c(NA_real_, NA_real_, NA_real_))
    c(e, s, p)
  }
  for (r in seq_len(n_reps)) {
    lin <- rbinom(1000L, 1L, 0.30)
    x   <- rbinom(1000L, 1L, ifelse(lin == 1L, 0.35, 0.15))
    err <- if (sc$err_type == "HeavyTail_t5") {
      rt(1000L, df = 5) * (0.8 / sqrt(5 / 3))
    } else {
      rnorm(1000L, 0, ifelse(x == 1L, 1.05, 0.70))
    }
    y_true <- sc$mu_wt + 2.0 * x + sc$delta * lin + err
    disc <- discretize_mic(y_true, sc$low_cut, sc$high_cut)
    df <- data.frame(x = x, lin = lin, y_nom = disc$y_nom, t_low = disc$t_low, t_high = disc$t_high,
                     i_low = disc$i_low, i_high = disc$i_high, ord_f = disc$ord_f)

    r_hc3 <- ols_hc3_term(lm(y_nom ~ x * lin, data = df), "x:lin")
    r_tob <- ex_sv(tryCatch(suppressWarnings(survreg(Surv(t_low, t_high, type = "interval2") ~ x * lin, data = df, dist = "gaussian")), error = function(e) NULL))
    r_ig  <- ex_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type = "interval2") ~ x * lin, data = df, dist = "gaussian")), error = function(e) NULL))
    r_il  <- ex_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type = "interval2") ~ x * lin, data = df, dist = "logistic")), error = function(e) NULL))
    r_po  <- tryCatch({
      m_po <- suppressWarnings(MASS::polr(ord_f ~ x * lin, data = df, Hess = TRUE))
      sm_po <- coef(summary(m_po))
      if (!("x:lin" %in% rownames(sm_po))) c(NA_real_, NA_real_, NA_real_)
      else {
        tv <- sm_po["x:lin", "t value"]
        if (!is.finite(tv)) c(NA_real_, NA_real_, NA_real_) else c(NA_real_, NA_real_, 2 * pnorm(abs(tv), lower.tail = FALSE))
      }
    }, error = function(e) c(NA_real_, NA_real_, NA_real_))

    res_l[[r]] <- data.table(
      method = c("OLS_nom_HC3", "Tobit_bounds", "Interval_Gaussian", "Interval_Logistic", "Ordinal_PO"),
      p = c(r_hc3[3], r_tob[3], r_ig[3], r_il[3], r_po[3]),
      pct_cens = disc$pct_cens
    )
  }
  dt <- rbindlist(res_l)
  dt[, `:=`(err_type = sc$err_type, regime = sc$regime, delta = sc$delta)]
  dt
}

raw_F2 <- rbindlist(parLapply(cl, seq_len(nrow(grid_F2)), worker_F2, gdt = grid_F2, n_reps = 1000L, bseed = 20261211L))
sum_F2 <- raw_F2[, {
  n_ok <- sum(!is.na(p))
  k_rej <- sum(p < 0.05, na.rm = TRUE)
  bt <- if (n_ok > 0) binom.test(k_rej, n_ok)$conf.int else c(NA_real_, NA_real_)
  .(conv_pct = round(100 * n_ok / .N, 1), mean_cens = round(mean(pct_cens), 1),
    fpr_pct = round(100 * k_rej / max(1L, n_ok), 1),
    ci95 = sprintf("%.1f-%.1f", 100 * bt[1], 100 * bt[2]))
}, by = .(err_type, regime, delta, method)][order(err_type, regime, delta, method)]
fwrite(sum_F2, "outputs/sim/10A_moduleF2_misspecified_1000reps.csv")
print(sum_F2)

# ==============================================================================
# [2/5] MÓDULO E con control Tobit_midpoint + censura exacta por brazo (WT/Mut)
# ==============================================================================
cat("\n=== [2/5] Módulo E: Control Tobit_midpoint + tasas de censura exactas por brazo (500 reps) ===\n")
grid_E <- rbindlist(list(
  data.table(geometry = "1_Both_Interior",   mu_wt =  1.5, low_cut = -3, high_cut = 6),
  data.table(geometry = "2_Left_Dominated",  mu_wt = -0.6, low_cut =  0, high_cut = 4),
  data.table(geometry = "3_Right_Dominated", mu_wt =  1.6, low_cut = -2, high_cut = 2),
  data.table(geometry = "4_Both_Outer",      mu_wt = -0.5, low_cut =  0, high_cut = 1)
))
worker_E2 <- function(idx, gdt, n_reps, bseed) {
  sc <- gdt[idx]
  set.seed(bseed + idx * 1009L)
  ex_sv <- function(fit) {
    if (is.null(fit)) return(c(NA_real_, NA_real_))
    sm <- summary(fit)$table
    if (!("x" %in% rownames(sm))) return(c(NA_real_, NA_real_))
    c(sm["x", "Value"], sm["x", "Std. Error"])
  }
  res_l <- vector("list", n_reps)
  for (r in seq_len(n_reps)) {
    x <- rbinom(1000L, 1L, 0.25)
    y_true <- sc$mu_wt + 1.0 * x + rnorm(1000L, 0, 0.8)
    disc <- discretize_mic(y_true, sc$low_cut, sc$high_cut)
    df <- data.frame(x = x, t_low = disc$t_low, t_high = disc$t_high,
                     tm_low = disc$tm_low, tm_high = disc$tm_high,
                     i_low = disc$i_low, i_high = disc$i_high)
    r_tb <- ex_sv(tryCatch(survreg(Surv(t_low, t_high, type = "interval2") ~ x, data = df, dist = "gaussian"), error = function(e) NULL))
    r_tm <- ex_sv(tryCatch(survreg(Surv(tm_low, tm_high, type = "interval2") ~ x, data = df, dist = "gaussian"), error = function(e) NULL))
    r_ig <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x, data = df, dist = "gaussian"), error = function(e) NULL))
    res_l[[r]] <- data.table(
      method = c("Tobit_bounds_upper", "Tobit_midpoint", "Interval_Gaussian"),
      est = c(r_tb[1], r_tm[1], r_ig[1]), se = c(r_tb[2], r_tm[2], r_ig[2]),
      wt_left = 100 * mean(disc$is_left[x == 0L]), wt_right = 100 * mean(disc$is_right[x == 0L]),
      mut_left = 100 * mean(disc$is_left[x == 1L]), mut_right = 100 * mean(disc$is_right[x == 1L])
    )
  }
  dt <- rbindlist(res_l); dt[, geometry := sc$geometry]; dt
}
raw_E2 <- rbindlist(parLapply(cl, seq_len(nrow(grid_E)), worker_E2, gdt = grid_E, n_reps = 500L, bseed = 20261212L))
sum_E2 <- raw_E2[, .(
  wt_L = round(mean(wt_left), 1), wt_R = round(mean(wt_right), 1),
  mut_L = round(mean(mut_left), 1), mut_R = round(mean(mut_right), 1),
  rel_bias_pct = round(100 * mean(est - 1.0, na.rm = TRUE), 1),
  rmse = round(sqrt(mean((est - 1.0)^2, na.rm = TRUE)), 4),
  cov95_pct = round(100 * mean((est - 1.96 * se <= 1.0) & (est + 1.96 * se >= 1.0), na.rm = TRUE), 1)
), by = .(geometry, method)][order(geometry, method)]
fwrite(sum_E2, "outputs/sim/10B_moduleE_tobit_midpoint.csv")
print(sum_E2)

# ==============================================================================
# [3/5] Celda faltante (n=200, p_mut=0.05) + Volcado de CSVs locales (B, C, D, F, A-PO)
# ==============================================================================
cat("\n=== [3/5] Celda faltante n=200 x p_mut=0.05 (500 reps) + Tablas B, C, D, Tobit-F, Ordinal_PO ===\n")
reg_A <- rbindlist(list(
  data.table(regime = "3_High",    mu_wt = -0.3, low_cut = 0, high_cut = 2),
  data.table(regime = "4_Extreme", mu_wt = -0.9, low_cut = 0, high_cut = 1)
))
grid_small <- reg_A[, .(beta_true = c(0.5, 2.0)), by = .(regime, mu_wt, low_cut, high_cut)]
worker_small <- function(idx, gdt, n_reps, bseed) {
  sc <- gdt[idx]; set.seed(bseed + idx * 1009L)
  res_l <- vector("list", n_reps)
  for (r in seq_len(n_reps)) {
    x <- rbinom(200L, 1L, 0.05)
    if (sum(x) < 3L) x[seq_len(3L)] <- 1L
    y_true <- sc$mu_wt + sc$beta_true * x + rnorm(200L, 0, 0.8)
    disc <- discretize_mic(y_true, sc$low_cut, sc$high_cut)
    df <- data.frame(x = x, y_nom = disc$y_nom, t_low = disc$t_low, t_high = disc$t_high, i_low = disc$i_low, i_high = disc$i_high)
    r1 <- summary(lm(y_nom ~ x, data = df))$coefficients["x", c("Estimate", "Std. Error")]
    ex_sv <- function(fit) {
      if (is.null(fit)) return(c(NA_real_, NA_real_))
      sm <- summary(fit)$table
      if (!("x" %in% rownames(sm))) return(c(NA_real_, NA_real_))
      e <- sm["x", "Value"]; s <- sm["x", "Std. Error"]
      if (!is.finite(e) || !is.finite(s) || s > 20) return(c(NA_real_, NA_real_))
      c(e, s)
    }
    r2 <- ex_sv(tryCatch(suppressWarnings(survreg(Surv(t_low, t_high, type = "interval2") ~ x, data = df, dist = "gaussian")), error = function(e) NULL))
    r3 <- ex_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type = "interval2") ~ x, data = df, dist = "gaussian")), error = function(e) NULL))
    res_l[[r]] <- data.table(method = c("OLS_nominal", "Tobit_bounds", "Interval_Gaussian"),
                             est = c(r1[1], r2[1], r3[1]), se = c(r1[2], r2[2], r3[2]), pct_cens = disc$pct_cens)
  }
  dt <- rbindlist(res_l); dt[, `:=`(regime = sc$regime, beta_true = sc$beta_true)]; dt
}
raw_sm <- rbindlist(parLapply(cl, seq_len(nrow(grid_small)), worker_small, gdt = grid_small, n_reps = 500L, bseed = 20261213L))
sum_sm <- raw_sm[, .(
  conv_pct = round(100 * mean(!is.na(est)), 1), mean_cens = round(mean(pct_cens), 1),
  rel_bias_pct = round(100 * mean(est - beta_true, na.rm = TRUE) / beta_true[1], 1),
  rmse = round(sqrt(mean((est - beta_true)^2, na.rm = TRUE)), 3),
  cov95_pct = round(100 * mean((est - 1.96 * se <= beta_true) & (est + 1.96 * se >= beta_true), na.rm = TRUE), 1)
), by = .(beta_true, regime, method)][order(beta_true, regime, method)]
print(sum_sm)

cat("\n--- Módulo A: Convergencia de Ordinal_PO en todas las celdas de 02A ---\n")
a_dt <- fread("outputs/sim/02A_primary_ademp_results.csv")
print(a_dt[method == "Ordinal_PO", .(min_conv = min(conv_pct), max_conv = max(conv_pct)), by = .(n, prev_mut)])

cat("\n--- Módulo B (Normal & Gamma, beta=2.0, High/Extreme) desde 02B ---\n")
b_dt <- fread("outputs/sim/02B_nonnormal_robustness.csv")
print(b_dt[beta_true == 2.0 & regime %in% c("3_High_60pct", "4_Extreme_80pct") &
           method %in% c("OLS_nominal", "Tobit_bounds", "Interval_Gaussian", "Interval_Logistic"),
           .(err_dist, regime, method, mean_cens_pct, rel_bias_pct, rmse, cov95_pct)])

cat("\n--- Módulo C (beta_int = 0.5, no nulo) desde 02C ---\n")
c_dt <- fread("outputs/sim/02C_spurious_interaction_results.csv")
print(c_dt[beta_int == 0.5 & regime %in% c("2_Mod_30pct", "3_High_60pct"),
           .(regime, method, mean_cens_pct, rel_bias_pct, rmse, cov95_pct, reject_pct)])

cat("\n--- Módulo D completo (beta=0.5 y 2.0, High y Extreme) desde 06D ---\n")
d_dt <- fread("outputs/sim/06D_heteroscedastic_results.csv")
print(d_dt[regime %in% c("3_High", "4_Extreme") &
           method %in% c("OLS_nominal", "Tobit_bounds", "Interval_Gaussian", "Interval_Logistic", "Interval_Heterosced"),
           .(beta_true, regime, method, mean_cens_pct, rel_bias_pct, rmse, cov95_pct)])

cat("\n--- Módulo F: Tobit_bounds (conv_pct y reject_pct exacto) desde 06F ---\n")
f6 <- fread("outputs/sim/06F_offset_grid_2000reps.csv")
print(f6[method == "Tobit_bounds", .(regime, delta, conv_pct, bias, reject_pct, reject_mcse)])

# ==============================================================================
# [4/5] AUDITORÍA CRyPTIC: QC columns, AIC (IG/IL/IH), ETH y LEV
# ==============================================================================
cat("\n=== [4/5] Auditoría CRyPTIC: Columnas de QC, AIC y ETH/LEV ===\n")
dst_hdr <- fread(file.path(cryptic_dir, "DST_MEASUREMENTS.csv.gz"), nrows = 5, showProgress = FALSE)
cat("Columnas disponibles en DST_MEASUREMENTS.csv.gz:\n")
print(names(dst_hdr))

qc_cols <- intersect(c("PHENOTYPE_QUALITY", "QUALITY", "MIC_QUALITY", "METHOD_2", "METHOD_3"), names(dst_hdr))
sel_cols <- unique(c("UNIQUEID", "DRUG", "SOURCE", "METHOD_3", "METHOD_MIC", "PHENOTYPE", qc_cols))
dst <- fread(file.path(cryptic_dir, "DST_MEASUREMENTS.csv.gz"), select = sel_cols, showProgress = FALSE)
dst <- dst[SOURCE == "CRyPTIC" & !is.na(METHOD_MIC) & trimws(as.character(METHOD_MIC)) != ""]
for (qc in intersect(c("PHENOTYPE_QUALITY", "QUALITY", "MIC_QUALITY"), names(dst))) {
  cat(sprintf("Distribución de %s:\n", qc))
  print(dst[, .N, by = qc])
}

gen <- unique(fread(file.path(cryptic_dir, "GENOMES.csv.gz"), select = c("UNIQUEID", "LINEAGE_NAME"), showProgress = FALSE)[LINEAGE_NAME %in% paste("Lineage", 1:4)], by = "UNIQUEID")
mut_raw <- fread(file.path(cryptic_dir, "MUTATIONS_CRyPTIC_CANDIDATE_GENES.csv"), showProgress = FALSE)
to_bool <- function(x) if (is.logical(x)) (!is.na(x) & x) else toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1")
mut_all <- mut_raw[to_bool(IS_FILTER_PASS) & (!to_bool(IS_SYNONYMOUS) | to_bool(IN_PROMOTER)) & !to_bool(IS_NULL)]
mut_all[, is_het := to_bool(IS_HET)]

dst[, mic_chr := trimws(as.character(METHOD_MIC))]
dst[, METHOD_3 := fifelse(is.na(METHOD_3) | trimws(METHOD_3) == "", "UNK", trimws(METHOD_3))]
op  <- ifelse(grepl("^<=", dst$mic_chr), "<=", ifelse(grepl("^<", dst$mic_chr), "<",
       ifelse(grepl("^>=", dst$mic_chr), ">=", ifelse(grepl("^>", dst$mic_chr), ">", "="))))
val <- suppressWarnings(as.numeric(gsub("^[<>]=?", "", dst$mic_chr)))
l2  <- ifelse(!is.na(val) & val > 0, log2(val), NA_real_)
dst[, `:=`(y_nom = l2,
           i_low = ifelse(op %in% c("<=", "<"), -Inf, ifelse(op %in% c(">", ">="), l2, l2 - 1)),
           i_high = ifelse(op %in% c(">", ">="), Inf, l2))]
coh <- merge(dst[!is.na(y_nom)], gen, by = "UNIQUEID")

# Si existe PHENOTYPE_QUALITY, probar sensibilidad restringiendo a HIGH
has_pq <- "PHENOTYPE_QUALITY" %in% names(coh)
lit_benign <- data.table(
  GENE = c("katG","gyrA","gyrA","gyrA","gyrA","gyrB","embA","embB","embC","embC","embC","ubiA","ahpC"),
  MUTATION = c("R463L","E21Q","G668D","S95T","A384V","M291I","P913S","E378A","N394D","R738Q","T270I","E149D","g-88a")
)
mut_cur <- mut_all[!lit_benign, on = .(GENE, MUTATION)]

dmap <- rbindlist(list(
  data.table(DRUG = "EMB", GENE = c("embA","embB","embC","ubiA")),
  data.table(DRUG = "LEV", GENE = c("gyrA","gyrB")),
  data.table(DRUG = "ETH", GENE = c("ethA","inhA","fabG1")),
  data.table(DRUG = "MXF", GENE = c("gyrA","gyrB")),
  data.table(DRUG = "INH", GENE = c("katG","inhA","fabG1","ahpC","kasA")),
  data.table(DRUG = "RIF", GENE = "rpoB")
))
md <- merge(unique(mut_cur[, .(UNIQUEID, GENE, MUTATION, is_het)]), dmap, by = "GENE", allow.cartesian = TRUE)
im <- md[, .(n_muts = .N, any_het = any(is_het), sg = GENE[1], sm = MUTATION[1]), by = .(UNIQUEID, DRUG)]
cf <- merge(coh[DRUG %in% unique(dmap$DRUG)], im, by = c("UNIQUEID", "DRUG"), all.x = TRUE)
cf[is.na(n_muts), `:=`(n_muts = 0L, any_het = FALSE)]

# Mutaciones clave incluyendo LEV D94G y ETH fabG1 c-15t / g-17t + AIC (IG, IL, IH)
targets <- data.table(
  DRUG = c("EMB","EMB","LEV","LEV","ETH","ETH","MXF","MXF","INH","INH","RIF","RIF","RIF"),
  GENE = c("embB","embB","gyrA","gyrA","fabG1","fabG1","gyrA","gyrA","fabG1","katG","rpoB","rpoB","rpoB"),
  MUT  = c("M306I","M306V","A90V","D94G","c-15t","g-17t","A90V","D94G","c-15t","S315T","L430P","D435V","S450L")
)
aic_res <- rbindlist(lapply(seq_len(nrow(targets)), function(k) {
  tc <- targets[k]
  sw <- cf[DRUG == tc$DRUG & n_muts == 0L]
  sm <- cf[DRUG == tc$DRUG & n_muts == 1L & !any_het & sg == tc$GENE & sm == tc$MUT]
  if (nrow(sm) < 10) return(NULL)
  dat <- rbindlist(list(copy(sw)[, x := 0L], copy(sm)[, x := 1L]))
  dat[, `:=`(METHOD_3 = factor(METHOD_3), LINEAGE_NAME = factor(LINEAGE_NAME))]
  m_ig <- survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME, data = dat, dist = "gaussian")
  m_il <- survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME, data = dat, dist = "logistic")
  m_ih <- survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME + strata(x), data = dat, dist = "gaussian")

  est_hq <- NA_real_
  if (has_pq) {
    dhq <- dat[PHENOTYPE_QUALITY == "HIGH"]
    if (sum(dhq$x == 1L) >= 10L) {
      m_hq <- tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME, data = dhq, dist = "gaussian"), error = function(e) NULL)
      if (!is.null(m_hq)) est_hq <- round(coef(m_hq)["x"], 2)
    }
  }
  data.table(
    DRUG = tc$DRUG, MUT = tc$MUT, n_wt = nrow(sw), n_mut = nrow(sm),
    est_IG = round(coef(m_ig)["x"], 2), est_IG_HQ = est_hq,
    est_IL = round(coef(m_il)["x"], 2), est_IH = round(coef(m_ih)["x"], 2),
    AIC_IG = round(AIC(m_ig), 1), AIC_IL = round(AIC(m_il), 1), AIC_IH = round(AIC(m_ih), 1)
  )
}))
fwrite(aic_res, "outputs/empirical/10C_cryptic_AIC_ETH_LEV_HQ.csv")
print(aic_res)

# ==============================================================================
# [5/5] Prevalencia de las 13 variantes DENTRO de cada linaje (% del linaje)
# ==============================================================================
cat("\n=== [5/5] Prevalencia de las 13 variantes DENTRO de cada linaje (L1-L4) en CRyPTIC ===\n")
gene_drug <- data.table(GENE = c("katG","ahpC","gyrA","gyrB","embA","embB","embC","ubiA"),
                        DRUG = c("INH","INH","MXF","MXF","EMB","EMB","EMB","EMB"))
lin_tot <- coh[DRUG %in% c("INH","MXF","EMB"), .(N_lin = uniqueN(UNIQUEID)), by = .(DRUG, LINEAGE_NAME)]
m13 <- merge(unique(mut_all[, .(UNIQUEID, GENE, MUTATION)]), merge(lit_benign, gene_drug, by = "GENE"), by = c("GENE", "MUTATION"))
m13_lin <- merge(m13, unique(coh[, .(UNIQUEID, DRUG, LINEAGE_NAME)]), by = c("UNIQUEID", "DRUG"))
cnt_lin <- m13_lin[, .(n_car = uniqueN(UNIQUEID)), by = .(DRUG, GENE, MUTATION, LINEAGE_NAME)]
cnt_lin <- merge(cnt_lin, lin_tot, by = c("DRUG", "LINEAGE_NAME"))
cnt_lin[, pct_in_lin := round(100 * n_car / N_lin, 1)]
wide_lin <- dcast(cnt_lin, DRUG + GENE + MUTATION ~ LINEAGE_NAME, value.var = "pct_in_lin", fill = 0)
fwrite(wide_lin, "outputs/empirical/10D_curated_13_within_lineage_pct.csv")
print(wide_lin[order(DRUG, GENE, MUTATION)])

cat(sprintf("\nScript 10 completado en %.1f segundos.\n", (proc.time() - t0)[["elapsed"]]))

}

run_all_checks()

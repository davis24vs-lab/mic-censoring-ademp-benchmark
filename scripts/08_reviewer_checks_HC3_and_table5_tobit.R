# ==============================================================================
# Proyecto: Benchmark Metodológico de Regresión en MIC Censurados (ADEMP)
# Script 08: Verificaciones críticas solicitadas por el revisor (v4 -> v5)
#   1. Módulo F con OLS + errores estándar robustos HC3 (2,000 réplicas, paralelo)
#      y reporte explícito de tasa de convergencia (conv_pct) + MCSE exacto.
#   2. Módulo E completo (todas las 4 geometrías x estimadores para Tabla 2 / S2).
#   3. Tabla 5 actualizada incluyendo Tobit_bounds + p crudo + p_BH (familia: 5 contrastes/método).
# ==============================================================================

library(data.table)
library(survival)
library(parallel)

proj_dir    <- "C:/Users/RHOLANDO/Desktop/Davis/MIC_Censoring_Benchmark"
cryptic_dir <- "C:/Users/RHOLANDO/Desktop/Davis/2. Proyecto bioinformático TBC/data/cryptic"
setwd(proj_dir)

# Helper HC3 exacto en R base (sin requerir paquete 'sandwich')
ols_hc3_term <- function(fit, term_name) {
  cf <- coef(fit)
  if (!(term_name %in% names(cf)) || is.na(cf[term_name])) return(c(NA_real_, NA_real_, NA_real_))
  X  <- model.matrix(fit)
  e  <- residuals(fit)
  h  <- hatvalues(fit)
  # Evitar división por cero si algún punto tiene leverage == 1
  w  <- ifelse(h < 0.9999, (e / (1 - h))^2, e^2)
  XtX_inv <- tryCatch(solve(crossprod(X)), error = function(err) NULL)
  if (is.null(XtX_inv)) return(c(NA_real_, NA_real_, NA_real_))
  meat <- crossprod(X, X * w)
  V_hc3 <- XtX_inv %*% meat %*% XtX_inv
  idx <- which(colnames(X) == term_name)
  est <- cf[term_name]
  se  <- sqrt(V_hc3[idx, idx])
  tval <- est / se
  pval <- 2 * pt(abs(tval), df = fit$df.residual, lower.tail = FALSE)
  c(est, se, pval)
}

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
  list(y_nom = y_nom, y_mid = y_mid, t_low = t_low, t_high = t_high, i_low = i_low, i_high = i_high,
       pct_cens = 100 * mean(is_left | is_right))
}

run_reviewer_checks <- function(seed = 20261209L) {
  t0 <- proc.time()
  n_cores <- min(4L, max(1L, detectCores(logical = FALSE) - 1L))

  # 1. Módulo F con OLS clásico vs OLS-HC3 vs Interval_Gaussian (2,000 reps) ---
  cat(sprintf("\n[1/3] Corriendo Módulo F con OLS-HC3 robusto (2,000 réplicas en %d núcleos)...\n", n_cores))
  cl <- makeCluster(n_cores)
  on.exit(stopCluster(cl), add = TRUE)
  clusterEvalQ(cl, { library(data.table); library(survival) })
  clusterExport(cl, c("discretize_mic", "ols_hc3_term"), envir = environment())

  reg_F <- rbindlist(list(
    data.table(regime = "2_Mod_40pct",  mu_wt =  0.4, low_cut = 0, high_cut = 3),
    data.table(regime = "3_High_65pct", mu_wt = -0.3, low_cut = 0, high_cut = 2)
  ))
  grid_F <- reg_F[, .(delta = c(0.0, -0.5, -1.0, -1.3, -2.0)), by = .(regime, mu_wt, low_cut, high_cut)]

  worker_F_hc3 <- function(idx, gdt, n_reps, bseed) {
    sc <- gdt[idx]
    set.seed(bseed + idx * 1009L)
    res_l <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      lin <- rbinom(1000L, 1L, 0.30)
      x   <- rbinom(1000L, 1L, ifelse(lin == 1L, 0.35, 0.15))
      y_true <- sc$mu_wt + 2.0 * x + sc$delta * lin + rnorm(1000L, 0, 0.8)
      disc <- discretize_mic(y_true, sc$low_cut, sc$high_cut)
      df <- data.frame(x = x, lin = lin, y_nom = disc$y_nom, y_mid = disc$y_mid,
                       i_low = disc$i_low, i_high = disc$i_high)

      m_nom <- lm(y_nom ~ x * lin, data = df)
      m_mid <- lm(y_mid ~ x * lin, data = df)
      r_nom_cl  <- summary(m_nom)$coefficients["x:lin", c("Estimate", "Std. Error", "Pr(>|t|)")]
      r_nom_hc3 <- ols_hc3_term(m_nom, "x:lin")
      r_mid_hc3 <- ols_hc3_term(m_mid, "x:lin")

      m_ig <- tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x * lin, data = df, dist = "gaussian"), error = function(e) NULL)
      r_ig <- c(NA_real_, NA_real_, NA_real_)
      if (!is.null(m_ig)) {
        sm <- summary(m_ig)$table
        if ("x:lin" %in% rownames(sm)) {
          e <- sm["x:lin", "Value"]; s <- sm["x:lin", "Std. Error"]; p <- sm["x:lin", "p"]
          if (is.finite(e) && is.finite(s) && s <= 20) r_ig <- c(e, s, p)
        }
      }

      res_l[[r]] <- data.table(
        method = c("OLS_nom_classic", "OLS_nom_HC3", "OLS_mid_HC3", "Interval_Gaussian"),
        est    = c(r_nom_cl[1], r_nom_hc3[1], r_mid_hc3[1], r_ig[1]),
        se     = c(r_nom_cl[2], r_nom_hc3[2], r_mid_hc3[2], r_ig[2]),
        p      = c(r_nom_cl[3], r_nom_hc3[3], r_mid_hc3[3], r_ig[3]),
        pct_cens = disc$pct_cens
      )
    }
    dt <- rbindlist(res_l)
    dt[, `:=`(regime = sc$regime, delta = sc$delta)]
    dt
  }

  raw_F <- rbindlist(parLapply(cl, seq_len(nrow(grid_F)), worker_F_hc3, gdt = grid_F, n_reps = 2000L, bseed = seed))
  sum_F <- raw_F[, {
    n_ok <- sum(!is.na(p))
    rej  <- mean(p < 0.05, na.rm = TRUE)
    .(
      n_conv      = n_ok,
      conv_pct    = round(100 * n_ok / .N, 1),
      mean_cens   = round(mean(pct_cens), 1),
      bias        = round(mean(est, na.rm = TRUE), 3),
      fpr_pct     = round(100 * rej, 1),
      fpr_mcse    = if (n_ok > 1) round(100 * sqrt(rej * (1 - rej) / n_ok), 2) else NA_real_
    )
  }, by = .(regime, delta, method)][order(regime, delta, method)]

  fwrite(sum_F, "outputs/sim/08A_moduleF_HC3_2000reps.csv")
  cat("\n--- Módulo F: OLS Clásico vs OLS-HC3 Robusto vs Interval_Gaussian (2,000 réplicas) ---\n")
  print(sum_F)

  # 2. Revisar Módulo E completo (todas las 4 geometrías ya guardadas en 06E) --
  cat("\n[2/3] Resumen completo de las 4 geometrías del Módulo E (06E_inverted_geometry_results.csv)...\n")
  e_dt <- fread("outputs/sim/06E_inverted_geometry_results.csv")
  print(e_dt[method %in% c("OLS_nominal", "OLS_midpoint", "Tobit_bounds", "Interval_Gaussian", "Interval_Logistic"),
             .(geometry, method, mean_left_pct, mean_right_pct, rel_bias_pct, rmse, cov95_pct)])

  # 3. Tabla 5 actualizada incluyendo Tobit_bounds + p crudo + p_BH ------------
  cat("\n[3/3] Actualizando Tabla 5 con Tobit_bounds, p crudo y p_BH (familia = 5 contrastes/método)...\n")
  dst <- fread(file.path(cryptic_dir, "DST_MEASUREMENTS.csv.gz"), header = TRUE, showProgress = FALSE,
               select = c("UNIQUEID", "DRUG", "SOURCE", "METHOD_3", "METHOD_MIC", "PHENOTYPE"))
  gen <- fread(file.path(cryptic_dir, "GENOMES.csv.gz"), header = TRUE, showProgress = FALSE,
               select = c("UNIQUEID", "LINEAGE_NAME", "SITEID"))
  mut_raw <- fread(file.path(cryptic_dir, "MUTATIONS_CRyPTIC_CANDIDATE_GENES.csv"), showProgress = FALSE)

  dst[, mic_chr := trimws(as.character(METHOD_MIC))]
  dst <- dst[SOURCE == "CRyPTIC" & DRUG %in% c("MXF", "INH", "RIF") & !is.na(mic_chr) & mic_chr != ""]
  dst[, METHOD_3 := fifelse(is.na(METHOD_3) | trimws(METHOD_3) == "", "UNK", trimws(METHOD_3))]

  op  <- ifelse(grepl("^<=", dst$mic_chr), "<=", ifelse(grepl("^<", dst$mic_chr), "<",
         ifelse(grepl("^>=", dst$mic_chr), ">=", ifelse(grepl("^>", dst$mic_chr), ">", "="))))
  val <- suppressWarnings(as.numeric(gsub("^[<>]=?", "", dst$mic_chr)))
  l2  <- ifelse(!is.na(val) & val > 0, log2(val), NA_real_)
  dst[, `:=`(y_nom = l2, t_low = ifelse(op %in% c("<=", "<"), -Inf, l2),
             t_high = ifelse(op %in% c(">", ">="), Inf, l2),
             i_low = ifelse(op %in% c("<=", "<"), -Inf, ifelse(op %in% c(">", ">="), l2, l2 - 1)),
             i_high = ifelse(op %in% c(">", ">="), Inf, l2))]
  dst <- dst[!is.na(y_nom)]
  gen <- unique(gen[LINEAGE_NAME %in% paste("Lineage", 1:4)], by = "UNIQUEID")
  coh <- merge(dst, gen, by = "UNIQUEID")

  to_bool <- function(x) if (is.logical(x)) (!is.na(x) & x) else toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1")
  mut <- mut_raw[to_bool(IS_FILTER_PASS) & (!to_bool(IS_SYNONYMOUS) | to_bool(IN_PROMOTER)) & !to_bool(IS_NULL)]
  mut[, is_het := to_bool(IS_HET)]

  lit_benign <- data.table(
    GENE = c("katG", "gyrA", "gyrA", "gyrA", "gyrA", "gyrB", "embA", "embB", "embC", "embC", "embC", "ubiA", "ahpC"),
    MUTATION = c("R463L", "E21Q", "G668D", "S95T", "A384V", "M291I", "P913S", "E378A", "N394D", "R738Q", "T270I", "E149D", "g-88a")
  )
  mut <- mut[!lit_benign, on = .(GENE, MUTATION)]

  dmap <- rbindlist(list(
    data.table(DRUG = "MXF", GENE = c("gyrA", "gyrB")),
    data.table(DRUG = "INH", GENE = c("katG", "inhA", "fabG1", "ahpC", "kasA")),
    data.table(DRUG = "RIF", GENE = "rpoB")
  ))
  md <- merge(unique(mut[, .(UNIQUEID, GENE, MUTATION, is_het)]), dmap, by = "GENE", allow.cartesian = TRUE)
  im <- md[, .(n_muts = .N, any_het = any(is_het), sg = GENE[1], sm = MUTATION[1]), by = .(UNIQUEID, DRUG)]
  cf <- merge(coh, im, by = c("UNIQUEID", "DRUG"), all.x = TRUE)
  cf[is.na(n_muts), `:=`(n_muts = 0L, any_het = FALSE)]

  cases5 <- data.table(
    DRUG  = c("MXF", "MXF", "INH", "INH", "RIF"),
    GENE  = c("gyrA", "gyrA", "katG", "fabG1", "rpoB"),
    MUT   = c("A90V", "D94G", "S315T", "c-15t", "D435V"),
    L_REF = c("Lineage 2", "Lineage 2", "Lineage 2", "Lineage 4", "Lineage 2"),
    L_CMP = c("Lineage 3", "Lineage 3", "Lineage 3", "Lineage 2", "Lineage 4")
  )

  t5_list <- lapply(seq_len(nrow(cases5)), function(k) {
    tc <- cases5[k]
    sm <- cf[DRUG == tc$DRUG & n_muts == 1L & !any_het & sg == tc$GENE & sm == tc$MUT & LINEAGE_NAME %in% c(tc$L_REF, tc$L_CMP)]
    sw <- cf[DRUG == tc$DRUG & n_muts == 0L & LINEAGE_NAME %in% c(tc$L_REF, tc$L_CMP)]
    dat <- rbindlist(list(copy(sw)[, x := 0L], copy(sm)[, x := 1L]))
    dat[, `:=`(lin = as.integer(LINEAGE_NAME == tc$L_CMP), METHOD_3 = factor(METHOD_3), SITEID = factor(SITEID))]

    m_ols <- lm(y_nom ~ x * lin + METHOD_3 + SITEID, data = dat)
    r_hc3 <- ols_hc3_term(m_ols, "x:lin")
    ex_sv <- function(fit) {
      if (is.null(fit)) return(c(NA, NA, NA))
      s <- summary(fit)$table
      c(s["x:lin", "Value"], s["x:lin", "Std. Error"], s["x:lin", "p"])
    }
    r_tob <- ex_sv(tryCatch(survreg(Surv(t_low, t_high, type = "interval2") ~ x * lin + METHOD_3 + SITEID, data = dat, dist = "gaussian"), error = function(e) NULL))
    r_ig  <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x * lin + METHOD_3 + SITEID, data = dat, dist = "gaussian"), error = function(e) NULL))
    r_il  <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x * lin + METHOD_3 + SITEID, data = dat, dist = "logistic"), error = function(e) NULL))

    data.table(
      DRUG = tc$DRUG, MUT = tc$MUT,
      contrast = paste(gsub("Lineage ", "L", tc$L_CMP), "vs", gsub("Lineage ", "L", tc$L_REF)),
      OLS_HC3_ci = sprintf("%.2f (%.2f, %.2f)", r_hc3[1], r_hc3[1] - 1.96 * r_hc3[2], r_hc3[1] + 1.96 * r_hc3[2]),
      OLS_HC3_p  = r_hc3[3],
      Tobit_ci   = sprintf("%.2f (%.2f, %.2f)", r_tob[1], r_tob[1] - 1.96 * r_tob[2], r_tob[1] + 1.96 * r_tob[2]),
      Tobit_p    = r_tob[3],
      IntG_ci    = sprintf("%.2f (%.2f, %.2f)", r_ig[1],  r_ig[1] - 1.96 * r_ig[2],  r_ig[1] + 1.96 * r_ig[2]),
      IntG_p     = r_ig[3],
      IntL_ci    = sprintf("%.2f (%.2f, %.2f)", r_il[1],  r_il[1] - 1.96 * r_il[2],  r_il[1] + 1.96 * r_il[2]),
      IntL_p     = r_il[3]
    )
  })
  t5_dt <- rbindlist(t5_list)
  t5_dt[, `:=`(
    OLS_HC3_p_bh = signif(p.adjust(OLS_HC3_p, "BH"), 3),
    Tobit_p_bh   = signif(p.adjust(Tobit_p,   "BH"), 3),
    IntG_p_bh    = signif(p.adjust(IntG_p,    "BH"), 3),
    IntL_p_bh    = signif(p.adjust(IntL_p,    "BH"), 3)
  )]
  fwrite(t5_dt, "outputs/empirical/08B_table5_with_tobit_and_HC3.csv")
  cat("\n--- TABLA 5 COMPLETA (OLS-HC3, Tobit_bounds, IntG, IntL con p crudo y p_BH) ---\n")
  print(t5_dt[, .(DRUG, MUT, contrast, OLS_HC3_ci, OLS_HC3_p_bh, Tobit_ci, Tobit_p_bh, IntG_ci, IntG_p_bh)])

  cat(sprintf("\nVerificaciones del revisor completadas en %.1f segundos.\n", (proc.time() - t0)[["elapsed"]]))
}

run_reviewer_checks()

# ==============================================================================
# Proyecto: Benchmark Metodológico de Regresión en MIC Censurados (ADEMP)
# Script 07: Auditoría Empírica Extendida en CRyPTIC
#   - 07A: Tabla 4 extendida con n_wt, n_mut, %cens por brazo, IC 95% y modelo
#          heterocedástico survreg(... + strata(x)) (incluyendo rpoB S450L).
#   - 07B: Tabla 5 extendida con tamaños por celda (WT/MUT x linaje), IC 95% y
#          corrección BH por multiplicidad.
#   - 07C: Sensibilidad de exclusión de polimorfismos benignos (lista curada de
#          literatura vs. regla >=50% en susceptibles vs. sin filtro).
# ==============================================================================

library(data.table)
library(survival)

proj_dir    <- "C:/Users/RHOLANDO/Desktop/Davis/MIC_Censoring_Benchmark"
cryptic_dir <- "C:/Users/RHOLANDO/Desktop/Davis/2. Proyecto bioinformático TBC/data/cryptic"
setwd(proj_dir)
dir.create("outputs/empirical", recursive = TRUE, showWarnings = FALSE)

run_extended_empirical <- function() {
  cat("\n[1/3] Cargando CRyPTIC y preparando variantes...\n")
  dst <- fread(file.path(cryptic_dir, "DST_MEASUREMENTS.csv.gz"), header = TRUE, showProgress = FALSE,
               select = c("UNIQUEID", "DRUG", "SOURCE", "METHOD_3", "METHOD_MIC", "PHENOTYPE"))
  gen <- fread(file.path(cryptic_dir, "GENOMES.csv.gz"), header = TRUE, showProgress = FALSE,
               select = c("UNIQUEID", "LINEAGE_NAME", "SITEID"))
  mut_raw <- fread(file.path(cryptic_dir, "MUTATIONS_CRyPTIC_CANDIDATE_GENES.csv"), showProgress = FALSE)

  dst[, mic_chr := trimws(as.character(METHOD_MIC))]
  dst <- dst[SOURCE == "CRyPTIC" & DRUG %in% c("EMB", "ETH", "LEV", "MXF", "INH", "RIF") & !is.na(mic_chr) & mic_chr != ""]
  dst[, METHOD_3 := fifelse(is.na(METHOD_3) | trimws(METHOD_3) == "", "UNK", trimws(METHOD_3))]

  op  <- ifelse(grepl("^<=", dst$mic_chr), "<=", ifelse(grepl("^<", dst$mic_chr), "<",
         ifelse(grepl("^>=", dst$mic_chr), ">=", ifelse(grepl("^>", dst$mic_chr), ">", "="))))
  val <- suppressWarnings(as.numeric(gsub("^[<>]=?", "", dst$mic_chr)))
  l2  <- ifelse(!is.na(val) & val > 0, log2(val), NA_real_)
  dst[, `:=`(
    y_nom  = l2,
    y_mid  = ifelse(op %in% c("<=", "<"), l2 - 1, ifelse(op %in% c(">", ">="), l2 + 1, l2 - 0.5)),
    t_low  = ifelse(op %in% c("<=", "<"), -Inf, l2),
    t_high = ifelse(op %in% c(">", ">="), Inf, l2),
    i_low  = ifelse(op %in% c("<=", "<"), -Inf, ifelse(op %in% c(">", ">="), l2, l2 - 1)),
    i_high = ifelse(op %in% c(">", ">="), Inf, l2),
    is_left = op %in% c("<=", "<"), is_right = op %in% c(">", ">="), is_cens = op != "="
  )]
  dst <- dst[!is.na(y_nom)]
  gen <- unique(gen[LINEAGE_NAME %in% paste("Lineage", 1:4)], by = "UNIQUEID")
  coh <- merge(dst, gen, by = "UNIQUEID")

  to_bool <- function(x) if (is.logical(x)) (!is.na(x) & x) else toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1")
  mut_clean <- mut_raw[to_bool(IS_FILTER_PASS) & (!to_bool(IS_SYNONYMOUS) | to_bool(IN_PROMOTER)) & !to_bool(IS_NULL)]
  mut_clean[, is_het := to_bool(IS_HET)]

  dmap <- rbindlist(list(
    data.table(DRUG = "EMB", GENE = c("embB", "embA", "embC", "ubiA")),
    data.table(DRUG = "ETH", GENE = c("ethA", "ethR", "inhA", "fabG1", "mshA")),
    data.table(DRUG = "LEV", GENE = c("gyrA", "gyrB")),
    data.table(DRUG = "MXF", GENE = c("gyrA", "gyrB")),
    data.table(DRUG = "INH", GENE = c("katG", "inhA", "fabG1", "ahpC", "kasA")),
    data.table(DRUG = "RIF", GENE = "rpoB")
  ))

  # Lista curada de literatura de marcadores filogenéticos neutrales en M. tuberculosis
  lit_benign <- data.table(
    GENE = c("katG", "gyrA", "gyrA", "gyrA", "gyrA", "gyrB", "embA", "embB", "embC", "embC", "embC", "ubiA", "ahpC"),
    MUTATION = c("R463L", "E21Q", "G668D", "S95T", "A384V", "M291I", "P913S", "E378A", "N394D", "R738Q", "T270I", "E149D", "g-88a")
  )

  # Helper para construir cohorte solitaria bajo un filtro dado
  build_cohort_with_filter <- function(exclude_dt) {
    m_use <- if (is.null(exclude_dt)) copy(mut_clean) else mut_clean[!exclude_dt, on = .(GENE, MUTATION)]
    md <- merge(unique(m_use[, .(UNIQUEID, GENE, MUTATION, is_het)]), dmap, by = "GENE", allow.cartesian = TRUE)
    im <- md[, .(n_muts = .N, any_het = any(is_het), sg = GENE[1], sm = MUTATION[1]), by = .(UNIQUEID, DRUG)]
    cf <- merge(coh, im, by = c("UNIQUEID", "DRUG"), all.x = TRUE)
    cf[is.na(n_muts), `:=`(n_muts = 0L, any_het = FALSE)]
    cf
  }

  cf_lit <- build_cohort_with_filter(lit_benign)

  # 1. Tabla 4 Extendida (incluyendo Interval_Heteroscedastic y censura por brazo)
  cat("[2/3] Generando Tabla 4 extendida (con n_wt, n_mut, censura por brazo y modelo heterocedástico)...\n")
  key_muts <- rbindlist(list(
    data.table(DRUG = "EMB", GENE = "embB",  MUT = c("M306I", "M306V")),
    data.table(DRUG = "LEV", GENE = "gyrA",  MUT = c("A90V", "D94G")),
    data.table(DRUG = "MXF", GENE = "gyrA",  MUT = c("A90V", "D94G")),
    data.table(DRUG = "INH", GENE = "fabG1", MUT = c("c-15t", "g-17t")),
    data.table(DRUG = "INH", GENE = "katG",  MUT = "S315T"),
    data.table(DRUG = "RIF", GENE = "rpoB",  MUT = c("L430P", "L452P", "D435Y", "H445D", "D435V", "S450L"))
  ))

  ex_sv_ci <- function(fit) {
    if (is.null(fit)) return(c(NA_real_, NA_real_, NA_real_))
    sm <- summary(fit)$table
    if (!("x" %in% rownames(sm))) return(c(NA_real_, NA_real_, NA_real_))
    e <- sm["x", "Value"]; s <- sm["x", "Std. Error"]
    c(e, e - 1.96 * s, e + 1.96 * s)
  }

  t4_ext <- lapply(seq_len(nrow(key_muts)), function(i) {
    km <- key_muts[i]
    sm <- cf_lit[DRUG == km$DRUG & n_muts == 1L & !any_het & sg == km$GENE & sm == km$MUT]
    sw <- cf_lit[DRUG == km$DRUG & n_muts == 0L]
    dat <- rbindlist(list(copy(sw)[, x := 0L], copy(sm)[, x := 1L]))
    dat[, `:=`(METHOD_3 = factor(METHOD_3), LINEAGE_NAME = factor(LINEAGE_NAME))]

    m_ols <- lm(y_nom ~ x + METHOD_3 + LINEAGE_NAME, data = dat)
    m_tob <- tryCatch(survreg(Surv(t_low, t_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME, data = dat, dist = "gaussian"), error = function(e) NULL)
    m_ig  <- tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME, data = dat, dist = "gaussian"), error = function(e) NULL)
    m_il  <- tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME, data = dat, dist = "logistic"), error = function(e) NULL)
    m_ih  <- tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME + strata(x), data = dat, dist = "gaussian"), error = function(e) NULL)

    c_ols <- summary(m_ols)$coefficients["x", c("Estimate", "Std. Error")]
    ig <- ex_sv_ci(m_ig); il <- ex_sv_ci(m_il); ih <- ex_sv_ci(m_ih); tb <- ex_sv_ci(m_tob)

    data.table(
      DRUG = km$DRUG, MUT = km$MUT,
      n_wt = nrow(sw), n_mut = nrow(sm),
      pct_cens_wt = round(100 * mean(sw$is_cens), 1),
      pct_cens_mut = round(100 * mean(sm$is_cens), 1),
      OLS_nom = round(c_ols[1], 2),
      Tobit   = round(tb[1], 2),
      IntG    = sprintf("%.2f (%.2f, %.2f)", ig[1], ig[2], ig[3]),
      IntL    = sprintf("%.2f (%.2f, %.2f)", il[1], il[2], il[3]),
      IntHet  = if (!is.na(ih[1])) sprintf("%.2f (%.2f, %.2f)", ih[1], ih[2], ih[3]) else "Non-conv"
    )
  })
  t4_ext_dt <- rbindlist(t4_ext)
  fwrite(t4_ext_dt, "outputs/empirical/07A_cryptic_table4_extended.csv")
  cat("\n--- TABLA 4 EXTENDIDA (n_wt, n_mut, censura por brazo, IntG vs IntL vs Heterocedástico) ---\n")
  print(t4_ext_dt)

  # 2. Tabla 5 Extendida (tamaños por celda, IC 95% y p ajustada BH) -----------
  cat("\n[3/3] Generando Tabla 5 extendida (tamaños por celda, IC 95% y BH-FDR)...\n")
  test_cases <- data.table(
    DRUG  = c("MXF", "MXF", "INH", "INH", "RIF", "RIF"),
    GENE  = c("gyrA", "gyrA", "katG", "fabG1", "rpoB", "rpoB"),
    MUT   = c("A90V", "D94G", "S315T", "c-15t", "D435V", "S450L"),
    L_REF = c("Lineage 2", "Lineage 2", "Lineage 2", "Lineage 4", "Lineage 2", "Lineage 2"),
    L_CMP = c("Lineage 3", "Lineage 3", "Lineage 3", "Lineage 2", "Lineage 4", "Lineage 3")
  )

  t5_ext <- lapply(seq_len(nrow(test_cases)), function(k) {
    tc <- test_cases[k]
    sm <- cf_lit[DRUG == tc$DRUG & n_muts == 1L & !any_het & sg == tc$GENE & sm == tc$MUT & LINEAGE_NAME %in% c(tc$L_REF, tc$L_CMP)]
    sw <- cf_lit[DRUG == tc$DRUG & n_muts == 0L & LINEAGE_NAME %in% c(tc$L_REF, tc$L_CMP)]
    dat <- rbindlist(list(copy(sw)[, x := 0L], copy(sm)[, x := 1L]))
    dat[, `:=`(lin = as.integer(LINEAGE_NAME == tc$L_CMP), METHOD_3 = factor(METHOD_3), SITEID = factor(SITEID))]

    ex_i <- function(fit, is_lm = FALSE) {
      if (is.null(fit)) return(c(NA, NA, NA, NA))
      sm_t <- if (is_lm) summary(fit)$coefficients else summary(fit)$table
      e <- sm_t["x:lin", 1]; s <- sm_t["x:lin", 2]; p <- sm_t["x:lin", 4]
      c(e, e - 1.96 * s, e + 1.96 * s, p)
    }

    r_ols <- ex_i(lm(y_nom ~ x * lin + METHOD_3 + SITEID, data = dat), TRUE)
    r_tob <- ex_i(tryCatch(survreg(Surv(t_low, t_high, type = "interval2") ~ x * lin + METHOD_3 + SITEID, data = dat, dist = "gaussian"), error = function(e) NULL))
    r_ig  <- ex_i(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x * lin + METHOD_3 + SITEID, data = dat, dist = "gaussian"), error = function(e) NULL))
    r_il  <- ex_i(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x * lin + METHOD_3 + SITEID, data = dat, dist = "logistic"), error = function(e) NULL))

    data.table(
      DRUG = tc$DRUG, MUT = tc$MUT,
      contrast = paste(gsub("Lineage ", "L", tc$L_CMP), "vs", gsub("Lineage ", "L", tc$L_REF)),
      n_wt_ref = sum(sw$LINEAGE_NAME == tc$L_REF), n_wt_cmp = sum(sw$LINEAGE_NAME == tc$L_CMP),
      n_mut_ref = sum(sm$LINEAGE_NAME == tc$L_REF), n_mut_cmp = sum(sm$LINEAGE_NAME == tc$L_CMP),
      OLS_ci = sprintf("%.2f (%.2f, %.2f)", r_ols[1], r_ols[2], r_ols[3]), OLS_p = r_ols[4],
      IntG_ci = sprintf("%.2f (%.2f, %.2f)", r_ig[1], r_ig[2], r_ig[3]), IntG_p = r_ig[4],
      IntL_ci = sprintf("%.2f (%.2f, %.2f)", r_il[1], r_il[2], r_il[3]), IntL_p = r_il[4]
    )
  })
  t5_ext_dt <- rbindlist(t5_ext)
  t5_ext_dt[, `:=`(
    OLS_p_bh  = signif(p.adjust(OLS_p, method = "BH"), 3),
    IntG_p_bh = signif(p.adjust(IntG_p, method = "BH"), 3),
    IntL_p_bh = signif(p.adjust(IntL_p, method = "BH"), 3)
  )]
  fwrite(t5_ext_dt, "outputs/empirical/07B_cryptic_table5_extended_bh.csv")
  cat("\n--- TABLA 5 EXTENDIDA (Tamaños por celda, IC 95% y p ajustada BH) ---\n")
  print(t5_ext_dt[, .(DRUG, MUT, contrast, n_mut_ref, n_mut_cmp, OLS_ci, OLS_p_bh, IntG_ci, IntG_p_bh, IntL_ci, IntL_p_bh)])
}

run_extended_empirical()

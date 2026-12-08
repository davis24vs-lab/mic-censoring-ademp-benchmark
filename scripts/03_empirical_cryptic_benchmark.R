# ==============================================================================
# Proyecto: Benchmark Metodológico de Regresión en MIC Censurados (ADEMP)
# Script 03: Validación Empírica en CRyPTIC (13 fármacos + mutaciones canónicas)
# Reutiliza los datos ya descargados en: 2. Proyecto bioinformático TBC/data/cryptic
# Genera en outputs/empirical/:
#   - 03A_cryptic_13drugs_censoring_profile.csv
#   - 03B_cryptic_empirical_method_comparison.csv
# ==============================================================================

required_pkgs <- c("data.table", "survival")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Faltan paquetes: ", paste(missing_pkgs, collapse = ", "))
}

library(data.table)
library(survival)

proj_dir <- "C:/Users/RHOLANDO/Desktop/Davis/MIC_Censoring_Benchmark"
cryptic_dir <- "C:/Users/RHOLANDO/Desktop/Davis/2. Proyecto bioinformático TBC/data/cryptic"

if (!dir.exists(proj_dir)) dir.create(proj_dir, recursive = TRUE)
setwd(proj_dir)
dir.create("outputs/empirical", recursive = TRUE, showWarnings = FALSE)

run_empirical_benchmark <- function(data_dir = cryptic_dir) {
  f_dst <- file.path(data_dir, "DST_MEASUREMENTS.csv.gz")
  f_gen <- file.path(data_dir, "GENOMES.csv.gz")
  f_mut <- file.path(data_dir, "MUTATIONS_CRyPTIC_CANDIDATE_GENES.csv")

  if (!file.exists(f_dst) || !file.exists(f_mut)) {
    stop("No se encontraron los archivos de CRyPTIC en: ", data_dir)
  }

  cat("\n[1/3] Perfilando la censura real en los 13 antibióticos de CRyPTIC...\n")
  dst <- fread(f_dst, header = TRUE, showProgress = FALSE,
               select = c("UNIQUEID", "DRUG", "SOURCE", "METHOD_3", "METHOD_CC", "METHOD_MIC", "PHENOTYPE"))
  gen <- fread(f_gen, header = TRUE, showProgress = FALSE,
               select = c("UNIQUEID", "LINEAGE_NAME", "SITEID"))

  dst[, mic_chr := trimws(as.character(METHOD_MIC))]
  dst <- dst[SOURCE == "CRyPTIC" & !is.na(mic_chr) & mic_chr != ""]
  dst[, METHOD_3 := fifelse(is.na(METHOD_3) | trimws(METHOD_3) == "", "UNK", trimws(METHOD_3))]

  parse_mic <- function(x) {
    op  <- ifelse(grepl("^<=", x), "<=",
           ifelse(grepl("^<",  x), "<",
           ifelse(grepl("^>=", x), ">=",
           ifelse(grepl("^>",  x), ">", "="))))
    val <- suppressWarnings(as.numeric(gsub("^[<>]=?", "", x)))
    l2  <- ifelse(!is.na(val) & val > 0, log2(val), NA_real_)
    is_left  <- op %in% c("<=", "<")
    is_right <- op %in% c(">", ">=")

    list(
      val      = val,
      y_nom    = l2,
      y_mid    = ifelse(is_left, l2 - 1.0, ifelse(is_right, l2 + 1.0, l2 - 0.5)),
      t_low    = ifelse(is_left, -Inf, l2),
      t_high   = ifelse(is_right, Inf, l2),
      i_low    = ifelse(is_left, -Inf, ifelse(is_right, l2, l2 - 1.0)),
      i_high   = ifelse(is_right, Inf, ifelse(is_left, l2, l2)),
      is_left  = is_left,
      is_right = is_right
    )
  }

  pm <- parse_mic(dst$mic_chr)
  dst[, `:=`(
    mic_val = pm$val, y_nom = pm$y_nom, y_mid = pm$y_mid,
    t_low = pm$t_low, t_high = pm$t_high,
    i_low = pm$i_low, i_high = pm$i_high,
    is_left = pm$is_left, is_right = pm$is_right
  )]
  dst <- dst[!is.na(mic_val)]

  # Perfil completo de censura en los 13 fármacos CRyPTIC
  prof13 <- dst[, .(
    n_isolates    = uniqueN(UNIQUEID),
    pct_left      = round(100 * mean(is_left), 1),
    pct_right     = round(100 * mean(is_right), 1),
    pct_total_cens = round(100 * mean(is_left | is_right), 1),
    pct_R         = round(100 * mean(toupper(PHENOTYPE) == "R", na.rm = TRUE), 1)
  ), by = DRUG][order(pct_total_cens)]

  fwrite(prof13, "outputs/empirical/03A_cryptic_13drugs_censoring_profile.csv")
  print(prof13)

  # 2. Preparar mutaciones solitarias canónicas (excluyendo polimorfismos benignos >=50% en S)
  cat("\n[2/3] Preparando mutaciones canónicas solitarias across 6 fármacos...\n")
  gen <- unique(gen[LINEAGE_NAME %in% paste("Lineage", 1:4)], by = "UNIQUEID")
  cohort <- merge(dst[DRUG %in% c("EMB", "LEV", "ETH", "MXF", "INH", "RIF")], gen, by = "UNIQUEID", all = FALSE)

  mut <- fread(f_mut, showProgress = FALSE)
  to_bool <- function(x) {
    if (is.logical(x)) return(!is.na(x) & x)
    toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1")
  }
  if ("IS_FILTER_PASS" %in% names(mut)) mut <- mut[to_bool(IS_FILTER_PASS)]
  if (all(c("IS_SYNONYMOUS", "IN_PROMOTER") %in% names(mut))) {
    mut <- mut[!to_bool(IS_SYNONYMOUS) | to_bool(IN_PROMOTER)]
  }
  if ("IS_NULL" %in% names(mut)) mut <- mut[!to_bool(IS_NULL)]
  mut[, is_het := if ("IS_HET" %in% names(mut)) to_bool(IS_HET) else FALSE]

  drug_gene_map <- rbindlist(list(
    data.table(DRUG = "EMB", GENE = c("embB", "embA", "embC", "ubiA")),
    data.table(DRUG = "ETH", GENE = c("ethA", "ethR", "inhA", "fabG1", "mshA")),
    data.table(DRUG = "LEV", GENE = c("gyrA", "gyrB")),
    data.table(DRUG = "MXF", GENE = c("gyrA", "gyrB")),
    data.table(DRUG = "INH", GENE = c("katG", "inhA", "fabG1", "ahpC", "kasA")),
    data.table(DRUG = "RIF", GENE = c("rpoB"))
  ))

  # Excluir marcadores filogenéticos benignos (>=50% en susceptibles en algún linaje)
  s_coh <- cohort[toupper(PHENOTYPE) == "S", .(UNIQUEID, DRUG, LINEAGE_NAME)]
  tot_s <- s_coh[, .(n_s = uniqueN(UNIQUEID)), by = .(DRUG, LINEAGE_NAME)]
  m_s <- merge(s_coh, merge(unique(mut[, .(UNIQUEID, GENE, MUTATION)]), drug_gene_map, by = "GENE", allow.cartesian = TRUE),
               by = c("UNIQUEID", "DRUG"), allow.cartesian = TRUE)
  freq_s <- merge(m_s[, .(n_c = uniqueN(UNIQUEID)), by = .(DRUG, LINEAGE_NAME, GENE, MUTATION)], tot_s, by = c("DRUG", "LINEAGE_NAME"))
  benign <- unique(rbindlist(list(
    freq_s[100 * n_c / n_s >= 50, .(GENE, MUTATION)],
    data.table(GENE = c("katG", "gyrA", "gyrA", "gyrA"), MUTATION = c("R463L", "E21Q", "G668D", "S95T"))
  )))
  mut <- mut[!benign, on = .(GENE, MUTATION)]

  mut_d <- merge(unique(mut[, .(UNIQUEID, GENE, MUTATION, is_het)]), drug_gene_map, by = "GENE", allow.cartesian = TRUE)
  iso_m <- mut_d[, .(n_muts = .N, any_het = any(is_het), single_gene = GENE[1], single_mut = MUTATION[1]), by = .(UNIQUEID, DRUG)]
  coh_f <- merge(cohort, iso_m, by = c("UNIQUEID", "DRUG"), all.x = TRUE)
  coh_f[is.na(n_muts), `:=`(n_muts = 0L, any_het = FALSE)]

  # Lista amplia de mutaciones canónicas cubriendo todo el espectro de censura (baja -> extrema)
  canon_pairs <- rbindlist(list(
    data.table(DRUG = "EMB", GENE = "embB",  MUTATION = c("M306I", "M306V", "Q497R", "G406A", "G406D")),
    data.table(DRUG = "LEV", GENE = "gyrA",  MUTATION = c("A90V", "D94G", "D94N", "S91P")),
    data.table(DRUG = "ETH", GENE = "fabG1", MUTATION = c("c-15t", "g-17t")),
    data.table(DRUG = "MXF", GENE = "gyrA",  MUTATION = c("A90V", "D94G", "D94N", "S91P")),
    data.table(DRUG = "INH", GENE = "fabG1", MUTATION = c("c-15t", "g-17t")),
    data.table(DRUG = "INH", GENE = "katG",  MUTATION = c("S315T", "S315N")),
    data.table(DRUG = "RIF", GENE = "rpoB",  MUTATION = c("L430P", "L452P", "D435Y", "D435V", "H445D", "S450L"))
  ))

  cat("[3/3] Estimando efectos mutacionales con los 5 métodos en datos reales CRyPTIC...\n")
  emp_rows <- list()

  for (i in seq_len(nrow(canon_pairs))) {
    dr <- canon_pairs$DRUG[i]
    gn <- canon_pairs$GENE[i]
    mt <- canon_pairs$MUTATION[i]

    sub_mut <- coh_f[DRUG == dr & n_muts == 1L & !any_het & single_gene == gn & single_mut == mt]
    if (nrow(sub_mut) < 30L) next
    sub_wt  <- coh_f[DRUG == dr & n_muts == 0L]

    dat <- rbindlist(list(copy(sub_wt)[, x := 0L], copy(sub_mut)[, x := 1L]), use.names = TRUE)
    dat[, `:=`(METHOD_3 = factor(METHOD_3), LINEAGE_NAME = factor(LINEAGE_NAME), SITEID = factor(SITEID))]

    # Ajustar por placa y linaje (modelo epidemiológico estándar)
    ex_lm <- function(fit) {
      sm <- summary(fit)$coefficients
      c(est = sm["x", "Estimate"], se = sm["x", "Std. Error"], p = sm["x", "Pr(>|t|)"])
    }
    ex_sv <- function(fit) {
      if (is.null(fit)) return(c(est = NA_real_, se = NA_real_, p = NA_real_))
      sm <- summary(fit)$table
      if (!("x" %in% rownames(sm))) return(c(est = NA_real_, se = NA_real_, p = NA_real_))
      c(est = sm["x", "Value"], se = sm["x", "Std. Error"], p = sm["x", "p"])
    }

    r1 <- ex_lm(lm(y_nom ~ x + METHOD_3 + LINEAGE_NAME, data = dat))
    r2 <- ex_lm(lm(y_mid ~ x + METHOD_3 + LINEAGE_NAME, data = dat))
    r3 <- ex_sv(tryCatch(survreg(Surv(t_low, t_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME, data = dat, dist = "gaussian"), error = function(e) NULL))
    r4 <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME, data = dat, dist = "gaussian"), error = function(e) NULL))
    r5 <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME, data = dat, dist = "logistic"), error = function(e) NULL))

    pct_c_all <- round(100 * mean(dat$is_left | dat$is_right), 1)
    pct_c_wt  <- round(100 * mean(sub_wt$is_left | sub_wt$is_right), 1)
    pct_c_mut <- round(100 * mean(sub_mut$is_left | sub_mut$is_right), 1)

    ref_est <- r4["est"]

    m_tbl <- data.table(
      DRUG         = dr,
      GENE         = gn,
      MUTATION     = mt,
      n_wt         = nrow(sub_wt),
      n_mut        = nrow(sub_mut),
      pct_cens_all = pct_c_all,
      pct_cens_wt  = pct_c_wt,
      pct_cens_mut = pct_c_mut,
      method       = c("OLS_nominal", "OLS_midpoint", "Tobit_bounds", "Interval_Gaussian", "Interval_Logistic"),
      est_log2     = round(c(r1["est"], r2["est"], r3["est"], r4["est"], r5["est"]), 3),
      se_log2      = round(c(r1["se"],  r2["se"],  r3["se"],  r4["se"],  r5["se"]), 4)
    )
    m_tbl[, `:=`(
      lci = round(est_log2 - 1.96 * se_log2, 3),
      uci = round(est_log2 + 1.96 * se_log2, 3),
      diff_vs_interval = round(est_log2 - ref_est, 3),
      pct_diff_vs_interval = if (!is.na(ref_est) && abs(ref_est) > 0.05) round(100 * (est_log2 - ref_est) / ref_est, 1) else NA_real_
    )]
    emp_rows[[length(emp_rows) + 1L]] <- m_tbl
  }

  emp_dt <- rbindlist(emp_rows, fill = TRUE)
  fwrite(emp_dt, "outputs/empirical/03B_cryptic_empirical_method_comparison.csv")

  # Tabla compacta ancha para lectura rápida en consola
  wide_emp <- dcast(
    emp_dt,
    DRUG + GENE + MUTATION + n_mut + pct_cens_all ~ method,
    value.var = "est_log2"
  )[order(pct_cens_all, DRUG, MUTATION)]

  wide_emp[, `:=`(
    OLS_nom_pct_dev  = round(100 * (OLS_nominal  - Interval_Gaussian) / Interval_Gaussian, 1),
    Tobit_pct_dev    = round(100 * (Tobit_bounds - Interval_Gaussian) / Interval_Gaussian, 1)
  )]

  cat("\n--- BENCHMARK EMPÍRICO CRyPTIC (Delta log2 MIC por método, ordenado por % censura) ---\n")
  print(wide_emp[, .(DRUG, MUTATION, n_mut, pct_cens_all, OLS_nominal, OLS_midpoint, Tobit_bounds, Interval_Gaussian, OLS_nom_pct_dev, Tobit_pct_dev)])
  cat("\nResultados guardados en:", normalizePath("outputs/empirical"), "\n")
  invisible(list(profile = prof13, empirical = emp_dt, wide = wide_emp))
}

run_empirical_benchmark()

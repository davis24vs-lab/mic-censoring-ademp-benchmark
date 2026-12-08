# ==============================================================================
# Proyecto: Benchmark Metodológico de Regresión en MIC Censurados (ADEMP)
# Script 09: Cierre técnico de auditoría v5 -> v6 (P2, P3, P4, P5, P6, P7 y P8)
#   1. P3: Interval_Heterosced en las 4 geometrías del Módulo E (desde 06E).
#   2. P6: Resumen completo de Módulo A para n=200 y prev=0.05 (desde 02A).
#   3. P4: Tabla 5 completa con Interval_Logistic + p crudo y p_BH (desde 08B).
#   4. P7: IC binomial exacto de Clopper-Pearson (95%) para Módulo F (08A + 06F).
#   5. P2: Diagnóstico científico de no convergencia en Módulo F (High, delta=-2.0).
#   6. P5: Estabilidad de Interval_Heterosced en RIF rpoB S450L (escalas, Hessiana, bootstrap).
#   7. P8: Frecuencia por linaje/fenotipo de las 13 variantes curadas + sensibilidad Table 4.
# ==============================================================================

library(data.table)
library(survival)
library(parallel)

proj_dir    <- "C:/Users/RHOLANDO/Desktop/Davis/MIC_Censoring_Benchmark"
cryptic_dir <- "C:/Users/RHOLANDO/Desktop/Davis/2. Proyecto bioinformático TBC/data/cryptic"
setwd(proj_dir)

t0 <- proc.time()

# ------------------------------------------------------------------------------
# [1/7] P3: Interval_Heterosced en Módulo E (06E_inverted_geometry_results.csv)
# ------------------------------------------------------------------------------
cat("\n=== [1/7] P3: Interval_Heterosced en las 4 geometrías del Módulo E ===\n")
e_dt <- fread("outputs/sim/06E_inverted_geometry_results.csv")
print(e_dt[method == "Interval_Heterosced",
           .(geometry, method, conv_pct, mean_left_pct, mean_right_pct, rel_bias_pct, rmse, cov95_pct)])

# ------------------------------------------------------------------------------
# [2/7] P6: Módulo A para n=200 (prev=0.20) y n=1000 (prev=0.05)
# ------------------------------------------------------------------------------
cat("\n=== [2/7] P6: Módulo A (n=200 prev=0.20 y n=1000 prev=0.05; beta=0.5 y 2.0) ===\n")
a_dt <- fread("outputs/sim/02A_primary_ademp_results.csv")
print(a_dt[((n == 200 & prev_mut == 0.20) | (n == 1000 & prev_mut == 0.05)) &
           beta_true %in% c(0.5, 2.0) &
           method %in% c("OLS_nominal", "Tobit_bounds", "Interval_Gaussian", "Interval_Logistic"),
           .(n, prev_mut, beta_true, regime, method, mean_cens_pct, rel_bias_pct, rmse, cov95_pct)])

# ------------------------------------------------------------------------------
# [3/7] P4: Tabla 5 completa con los 4 estimadores (incluyendo Interval_Logistic)
# ------------------------------------------------------------------------------
cat("\n=== [3/7] P4: Tabla 5 completa (Interval_Logistic + p crudo y p_BH) ===\n")
t5 <- fread("outputs/empirical/08B_table5_with_tobit_and_HC3.csv")
print(t5[, .(DRUG, MUT, contrast, IntL_ci, IntL_p = signif(IntL_p, 3), IntL_p_bh)])
cat("\n--- Valores p crudos de los 4 estimadores en Tabla 5 ---\n")
print(t5[, .(DRUG, MUT, OLS_HC3_p = signif(OLS_HC3_p, 3), Tobit_p = signif(Tobit_p, 3),
             IntG_p = signif(IntG_p, 3), IntL_p = signif(IntL_p, 3))])

# ------------------------------------------------------------------------------
# [4/7] P7: IC binomial exacto (Clopper-Pearson 95%) para Módulo F (08A + 06F)
# ------------------------------------------------------------------------------
cat("\n=== [4/7] P7: IC binomiales exactos 95% (Clopper-Pearson) para Módulo F ===\n")
f8 <- fread("outputs/sim/08A_moduleF_HC3_2000reps.csv")
f6 <- fread("outputs/sim/06F_offset_grid_2000reps.csv")
f6_mid <- f6[method == "OLS_midpoint",
             .(regime, delta, method = "OLS_mid_classic", n_conv = 2000L, conv_pct = 100.0,
               mean_cens = mean_cens_pct, bias = round(bias, 3), fpr_pct = reject_pct, fpr_mcse = reject_mcse)]
f_all <- rbindlist(list(f8, f6_mid), use.names = TRUE)
f_all[, k_rej := as.integer(round((fpr_pct / 100) * n_conv))]
f_all[, c("ci_lo", "ci_hi") := {
  bt <- binom.test(k_rej, n_conv)
  list(round(100 * bt$conf.int[1], 2), round(100 * bt$conf.int[2], 2))
}, by = seq_len(nrow(f_all))]
setorder(f_all, regime, delta, method)
fwrite(f_all, "outputs/sim/09A_moduleF_exact_CI.csv")
print(f_all[fpr_pct %in% c(0, 100) | method %in% c("OLS_mid_classic", "Interval_Gaussian"),
            .(regime, delta, method, n_conv, conv_pct, fpr_pct, ci_lo, ci_hi)])

# ------------------------------------------------------------------------------
# [5/7] P2: Diagnóstico científico de no convergencia en Módulo F (High, delta=-2.0)
# ------------------------------------------------------------------------------
cat("\n=== [5/7] P2: Diagnóstico de convergencia en Módulo F (High, delta=-2.0, 2,000 reps) ===\n")
set.seed(20261209L + 10L * 1009L)
diag_l <- vector("list", 2000L)
for (r in seq_len(2000L)) {
  lin <- rbinom(1000L, 1L, 0.30)
  x   <- rbinom(1000L, 1L, ifelse(lin == 1L, 0.35, 0.15))
  y_true <- -0.3 + 2.0 * x - 2.0 * lin + rnorm(1000L, 0, 0.8)
  well <- ceiling(y_true)
  is_left  <- y_true <= 0
  is_right <- y_true > 2
  y_nom <- pmin(pmax(well, 0), 2)
  i_low  <- ifelse(is_left, -Inf, ifelse(is_right, 2, y_nom - 1.0))
  i_high <- ifelse(is_right, Inf, ifelse(is_left, 0, y_nom))
  df <- data.frame(x = x, lin = lin, i_low = i_low, i_high = i_high)

  idx_g1x0 <- which(lin == 1L & x == 0L)
  n_g1x0 <- length(idx_g1x0)
  n_uncens_g1x0 <- sum(!is_left[idx_g1x0] & !is_right[idx_g1x0])
  pct_left_g1x0 <- 100 * mean(is_left[idx_g1x0])

  m_ig <- tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type = "interval2") ~ x * lin,
                                            data = df, dist = "gaussian")), error = function(e) NULL)
  conv <- FALSE; est <- NA_real_; se <- NA_real_; pv <- NA_real_
  if (!is.null(m_ig)) {
    sm <- summary(m_ig)$table
    if ("x:lin" %in% rownames(sm)) {
      e <- sm["x:lin", "Value"]; s <- sm["x:lin", "Std. Error"]; p <- sm["x:lin", "p"]
      if (is.finite(e) && is.finite(s) && s <= 20) { conv <- TRUE; est <- e; se <- s; pv <- p }
    }
  }
  diag_l[[r]] <- data.table(rep = r, conv = conv, est = est, se = se, p = pv,
                            n_g1x0 = n_g1x0, n_uncens_g1x0 = n_uncens_g1x0, pct_left_g1x0 = pct_left_g1x0)
}
diag_dt <- rbindlist(diag_l)
fwrite(diag_dt, "outputs/sim/09B_moduleF_convergence_diagnostic.csv")
print(diag_dt[, .(
  n_reps = .N,
  med_uncens_G1X0 = median(n_uncens_g1x0),
  iqr_uncens_G1X0 = IQR(n_uncens_g1x0),
  pct_zero_uncens_G1X0 = round(100 * mean(n_uncens_g1x0 == 0), 1),
  pct_le2_uncens_G1X0  = round(100 * mean(n_uncens_g1x0 <= 2), 1),
  mean_pct_left_G1X0   = round(mean(pct_left_g1x0), 2)
), by = conv])

# ------------------------------------------------------------------------------
# [6/7] P5: Estabilidad de Interval_Heterosced en RIF rpoB S450L
# ------------------------------------------------------------------------------
cat("\n=== [6/7] P5: Estabilidad de Interval_Heterosced en RIF rpoB S450L ===\n")
dst <- fread(file.path(cryptic_dir, "DST_MEASUREMENTS.csv.gz"), header = TRUE, showProgress = FALSE,
             select = c("UNIQUEID", "DRUG", "SOURCE", "METHOD_3", "METHOD_MIC", "PHENOTYPE"))
gen <- fread(file.path(cryptic_dir, "GENOMES.csv.gz"), header = TRUE, showProgress = FALSE,
             select = c("UNIQUEID", "LINEAGE_NAME"))
mut_raw <- fread(file.path(cryptic_dir, "MUTATIONS_CRyPTIC_CANDIDATE_GENES.csv"), showProgress = FALSE)

dst[, mic_chr := trimws(as.character(METHOD_MIC))]
dst <- dst[SOURCE == "CRyPTIC" & DRUG %in% c("EMB", "LEV", "MXF", "INH", "RIF") & !is.na(mic_chr) & mic_chr != ""]
dst[, METHOD_3 := fifelse(is.na(METHOD_3) | trimws(METHOD_3) == "", "UNK", trimws(METHOD_3))]
op  <- ifelse(grepl("^<=", dst$mic_chr), "<=", ifelse(grepl("^<", dst$mic_chr), "<",
       ifelse(grepl("^>=", dst$mic_chr), ">=", ifelse(grepl("^>", dst$mic_chr), ">", "="))))
val <- suppressWarnings(as.numeric(gsub("^[<>]=?", "", dst$mic_chr)))
l2  <- ifelse(!is.na(val) & val > 0, log2(val), NA_real_)
dst[, `:=`(y_nom = l2,
           i_low = ifelse(op %in% c("<=", "<"), -Inf, ifelse(op %in% c(">", ">="), l2, l2 - 1)),
           i_high = ifelse(op %in% c(">", ">="), Inf, l2))]
dst <- dst[!is.na(y_nom)]
gen <- unique(gen[LINEAGE_NAME %in% paste("Lineage", 1:4)], by = "UNIQUEID")
coh <- merge(dst, gen, by = "UNIQUEID")

to_bool <- function(x) if (is.logical(x)) (!is.na(x) & x) else toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1")
mut_all <- mut_raw[to_bool(IS_FILTER_PASS) & (!to_bool(IS_SYNONYMOUS) | to_bool(IN_PROMOTER)) & !to_bool(IS_NULL)]
mut_all[, is_het := to_bool(IS_HET)]

lit_benign <- data.table(
  GENE = c("katG", "gyrA", "gyrA", "gyrA", "gyrA", "gyrB", "embA", "embB", "embC", "embC", "embC", "ubiA", "ahpC"),
  MUTATION = c("R463L", "E21Q", "G668D", "S95T", "A384V", "M291I", "P913S", "E378A", "N394D", "R738Q", "T270I", "E149D", "g-88a")
)

# Armar RIF S450L bajo filtro curado
mut_cur <- mut_all[!lit_benign, on = .(GENE, MUTATION)]
rif_im <- unique(mut_cur[GENE == "rpoB", .(UNIQUEID, GENE, MUTATION, is_het)])[,
  .(n_muts = .N, any_het = any(is_het), sm = MUTATION[1]), by = UNIQUEID]
rif_c <- merge(coh[DRUG == "RIF"], rif_im, by = "UNIQUEID", all.x = TRUE)
rif_c[is.na(n_muts), `:=`(n_muts = 0L, any_het = FALSE)]
dat_s450 <- rbindlist(list(
  copy(rif_c[n_muts == 0L])[, x := 0L],
  copy(rif_c[n_muts == 1L & !any_het & sm == "S450L"])[, x := 1L]
))
dat_s450[, `:=`(METHOD_3 = factor(METHOD_3), LINEAGE_NAME = factor(LINEAGE_NAME))]

m_het <- survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME + strata(x),
                 data = dat_s450, dist = "gaussian")
sm_het <- summary(m_het)$table
cat("Escalas estimadas (WT vs Mut) en Interval_Heterosced para RIF rpoB S450L:\n")
print(round(m_het$scale, 3))
cat("Tabla de coeficientes y log(scale):\n")
print(round(sm_het[c("x", "Log(scale)1", "Log(scale)2"), ], 4))
ev <- eigen(solve(m_het$var), only.values = TRUE)$values
cat(sprintf("Hessiana (matriz de información): min_eig = %.4f, max_eig = %.2f, condition_number = %.1f\n",
            min(ev), max(ev), max(ev) / min(ev)))

# Bootstrap estratificado (100 réplicas)
set.seed(20261210L)
idx0 <- which(dat_s450$x == 0L); idx1 <- which(dat_s450$x == 1L)
boot_b <- numeric(100L); boot_smut <- numeric(100L)
for (b in seq_len(100L)) {
  db <- dat_s450[c(sample(idx0, length(idx0), TRUE), sample(idx1, length(idx1), TRUE))]
  fb <- tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME + strata(x),
                                          data = db, dist = "gaussian")), error = function(e) NULL)
  if (!is.null(fb) && "x" %in% names(coef(fb))) {
    boot_b[b] <- coef(fb)["x"]; boot_smut[b] <- fb$scale[2]
  } else {
    boot_b[b] <- NA_real_; boot_smut[b] <- NA_real_
  }
}
cat(sprintf("Bootstrap (100 reps) RIF S450L Interval_Heterosced: conv = %d/100 | beta median = %.2f (IQR %.2f-%.2f; 2.5-97.5%% %.2f-%.2f) | sigma_mut median = %.2f (2.5-97.5%% %.2f-%.2f)\n",
            sum(is.finite(boot_b)),
            median(boot_b, na.rm = TRUE), quantile(boot_b, 0.25, na.rm = TRUE), quantile(boot_b, 0.75, na.rm = TRUE),
            quantile(boot_b, 0.025, na.rm = TRUE), quantile(boot_b, 0.975, na.rm = TRUE),
            median(boot_smut, na.rm = TRUE), quantile(boot_smut, 0.025, na.rm = TRUE), quantile(boot_smut, 0.975, na.rm = TRUE)))

# ------------------------------------------------------------------------------
# [7/7] P8: Frecuencia de las 13 variantes curadas por fenotipo/linaje + sensibilidad
# ------------------------------------------------------------------------------
cat("\n=== [7/7] P8: Frecuencia de las 13 variantes curadas en CRyPTIC (S vs R) ===\n")
gene_drug <- data.table(
  GENE = c("katG", "ahpC", "gyrA", "gyrB", "embA", "embB", "embC", "ubiA"),
  DRUG = c("INH",  "INH",  "MXF",  "MXF",  "EMB",  "EMB",  "EMB",  "EMB")
)
lit_gd <- merge(lit_benign, gene_drug, by = "GENE")
m13 <- merge(unique(mut_all[, .(UNIQUEID, GENE, MUTATION)]), lit_gd, by = c("GENE", "MUTATION"))
m13_c <- merge(m13, coh[, .(UNIQUEID, DRUG, PHENOTYPE, LINEAGE_NAME)], by = c("UNIQUEID", "DRUG"))
tot_sr <- coh[, .(tot_S = sum(PHENOTYPE == "S", na.rm = TRUE), tot_R = sum(PHENOTYPE == "R", na.rm = TRUE)), by = DRUG]
s13 <- m13_c[, .(
  n_S = sum(PHENOTYPE == "S", na.rm = TRUE),
  n_R = sum(PHENOTYPE == "R", na.rm = TRUE),
  pct_L1 = round(100 * mean(LINEAGE_NAME == "Lineage 1"), 1),
  pct_L2 = round(100 * mean(LINEAGE_NAME == "Lineage 2"), 1),
  pct_L3 = round(100 * mean(LINEAGE_NAME == "Lineage 3"), 1),
  pct_L4 = round(100 * mean(LINEAGE_NAME == "Lineage 4"), 1)
), by = .(GENE, MUTATION, DRUG)]
s13 <- merge(s13, tot_sr, by = "DRUG")
s13[, `:=`(prev_S_pct = round(100 * n_S / tot_S, 1), prev_R_pct = round(100 * n_R / tot_R, 1))]
setorder(s13, DRUG, GENE, MUTATION)
fwrite(s13, "outputs/empirical/09C_curated_13_variants_profile.csv")
print(s13[, .(DRUG, GENE, MUTATION, n_S, prev_S_pct, n_R, prev_R_pct, pct_L1, pct_L2, pct_L3, pct_L4)])

cat(sprintf("\nAuditoría final v5 -> v6 completada en %.1f segundos.\n", (proc.time() - t0)[["elapsed"]]))

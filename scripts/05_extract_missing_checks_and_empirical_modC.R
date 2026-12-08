# ==============================================================================
# Script 05: Extracción de métricas faltantes (Puntos 1 y 4) + Validación
#            empírica del Módulo C en CRyPTIC (Punto 3)
# ==============================================================================

library(data.table)
library(survival)

proj_dir    <- "C:/Users/RHOLANDO/Desktop/Davis/MIC_Censoring_Benchmark"
cryptic_dir <- "C:/Users/RHOLANDO/Desktop/Davis/2. Proyecto bioinformático TBC/data/cryptic"
setwd(proj_dir)

# 1. Extraer Ordinal_PO, n=200, prev=0.05, MCSE y convergencia del Módulo A ----
cat("\n=== [1/4] MÓDULO A: Ordinal_PO, n=200, prev=0.05, MCSE y Convergencia ===\n")
a <- fread("outputs/sim/02A_primary_ademp_results.csv")

cat("\n--- Ordinal_PO (Error Tipo I beta=0 y Potencia beta=0.5/2.0, n=1000 prev=0.20) ---\n")
print(a[method == "Ordinal_PO" & n == 1000 & prev_mut == 0.20,
        .(regime, beta_true, mean_cens_pct, conv_pct, reject_pct, reject_mcse)])

cat("\n--- Resumen de convergencia mínima y MCSE máximo en Módulo A (todos los métodos) ---\n")
print(a[, .(
  min_conv_pct    = min(conv_pct, na.rm = TRUE),
  max_bias_mcse   = max(bias_mcse, na.rm = TRUE),
  max_cov95_mcse  = max(cov95_mcse, na.rm = TRUE),
  max_rej_mcse    = max(reject_mcse, na.rm = TRUE)
), by = method])

cat("\n--- Subgrupos n=200 (prev=0.20) y prevalencia rara (n=1000, prev=0.05) en beta=0.5 y 2.0 (High/Extreme) ---\n")
print(a[((n == 200 & prev_mut == 0.20) | (n == 1000 & prev_mut == 0.05)) &
          beta_true %in% c(0.5, 2.0) & regime %in% c("3_High_60pct", "4_Extreme_80pct") &
          method %in% c("OLS_nominal", "Tobit_bounds", "Interval_Gaussian", "Interval_Logistic"),
        .(n, prev_mut, regime, beta_true, method, conv_pct, rel_bias_pct, cov95_pct)])

# 2. Extraer escenario NO NULO del Módulo C (beta_int = 0.5) -------------------
cat("\n=== [2/4] MÓDULO C: Escenario no nulo (beta_int = 0.5) ===\n")
cc <- fread("outputs/sim/02C_spurious_interaction_results.csv")
print(cc[beta_int == 0.5, .(regime, method, mean_cens_pct, conv_pct, bias, rel_bias_pct, cov95_pct, reject_pct)])

# 3. Contraste Interval_Gaussian vs Interval_Logistic en CRyPTIC (Punto 4) -----
cat("\n=== [3/4] CRyPTIC: Interval_Gaussian vs Interval_Logistic en RIF e INH ===\n")
emp <- fread("outputs/empirical/03B_cryptic_empirical_method_comparison.csv")
w_il <- dcast(emp[DRUG %in% c("RIF", "INH", "MXF", "EMB") & method %in% c("OLS_nominal", "Tobit_bounds", "Interval_Gaussian", "Interval_Logistic")],
              DRUG + MUTATION + n_mut + pct_cens_all ~ method, value.var = "est_log2")[order(pct_cens_all)]
print(w_il)

# 4. Validación empírica del Módulo C en CRyPTIC (epistasis espuria real) ------
cat("\n=== [4/4] VALIDACIÓN EMPÍRICA MÓDULO C EN CRyPTIC (Interacción Mutación x Linaje) ===\n")
dst <- fread(file.path(cryptic_dir, "DST_MEASUREMENTS.csv.gz"), header = TRUE, showProgress = FALSE,
             select = c("UNIQUEID", "DRUG", "SOURCE", "METHOD_3", "METHOD_MIC", "PHENOTYPE"))
gen <- fread(file.path(cryptic_dir, "GENOMES.csv.gz"), header = TRUE, showProgress = FALSE,
             select = c("UNIQUEID", "LINEAGE_NAME", "SITEID"))
mut <- fread(file.path(cryptic_dir, "MUTATIONS_CRyPTIC_CANDIDATE_GENES.csv"), showProgress = FALSE)

dst[, mic_chr := trimws(as.character(METHOD_MIC))]
dst <- dst[SOURCE == "CRyPTIC" & DRUG %in% c("MXF", "INH", "RIF") & !is.na(mic_chr) & mic_chr != ""]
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
  is_cens = op != "="
)]
dst <- dst[!is.na(y_nom)]
gen <- unique(gen[LINEAGE_NAME %in% paste("Lineage", 1:4)], by = "UNIQUEID")
coh <- merge(dst, gen, by = "UNIQUEID")

to_bool <- function(x) if (is.logical(x)) (!is.na(x) & x) else toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1")
mut <- mut[to_bool(IS_FILTER_PASS) & (!to_bool(IS_SYNONYMOUS) | to_bool(IN_PROMOTER)) & !to_bool(IS_NULL)]
mut[, is_het := to_bool(IS_HET)]

dmap <- rbindlist(list(
  data.table(DRUG = "MXF", GENE = c("gyrA", "gyrB")),
  data.table(DRUG = "INH", GENE = c("katG", "inhA", "fabG1", "ahpC", "kasA")),
  data.table(DRUG = "RIF", GENE = "rpoB")
))

# Excluir marcadores benignos (>=50% en susceptibles)
s_c <- coh[toupper(PHENOTYPE) == "S", .(UNIQUEID, DRUG, LINEAGE_NAME)]
tot_s <- s_c[, .(n_s = uniqueN(UNIQUEID)), by = .(DRUG, LINEAGE_NAME)]
m_s <- merge(s_c, merge(unique(mut[, .(UNIQUEID, GENE, MUTATION)]), dmap, by = "GENE", allow.cartesian = TRUE),
             by = c("UNIQUEID", "DRUG"), allow.cartesian = TRUE)
fs <- merge(m_s[, .(n_c = uniqueN(UNIQUEID)), by = .(DRUG, LINEAGE_NAME, GENE, MUTATION)], tot_s, by = c("DRUG", "LINEAGE_NAME"))
ben <- unique(rbindlist(list(fs[100 * n_c / n_s >= 50, .(GENE, MUTATION)],
                             data.table(GENE = c("katG", "gyrA", "gyrA", "gyrA"), MUTATION = c("R463L", "E21Q", "G668D", "S95T")))))
mut <- mut[!ben, on = .(GENE, MUTATION)]

md <- merge(unique(mut[, .(UNIQUEID, GENE, MUTATION, is_het)]), dmap, by = "GENE", allow.cartesian = TRUE)
im <- md[, .(n_muts = .N, any_het = any(is_het), sg = GENE[1], sm = MUTATION[1]), by = .(UNIQUEID, DRUG)]
cf <- merge(coh, im, by = c("UNIQUEID", "DRUG"), all.x = TRUE)
cf[is.na(n_muts), `:=`(n_muts = 0L, any_het = FALSE)]

test_cases <- data.table(
  DRUG = c("MXF", "MXF", "INH", "INH", "RIF", "RIF"),
  GENE = c("gyrA", "gyrA", "katG", "fabG1", "rpoB", "rpoB"),
  MUT  = c("A90V", "D94G", "S315T", "c-15t", "D435V", "S450L"),
  L_REF = c("Lineage 2", "Lineage 2", "Lineage 2", "Lineage 4", "Lineage 2", "Lineage 2"),
  L_CMP = c("Lineage 3", "Lineage 3", "Lineage 3", "Lineage 2", "Lineage 4", "Lineage 3")
)

modC_emp <- list()
for (k in seq_len(nrow(test_cases))) {
  tc <- test_cases[k]
  s_m <- cf[DRUG == tc$DRUG & n_muts == 1L & !any_het & sg == tc$GENE & sm == tc$MUT & LINEAGE_NAME %in% c(tc$L_REF, tc$L_CMP)]
  s_w <- cf[DRUG == tc$DRUG & n_muts == 0L & LINEAGE_NAME %in% c(tc$L_REF, tc$L_CMP)]
  dat <- rbindlist(list(copy(s_w)[, x := 0L], copy(s_m)[, x := 1L]))
  dat[, lin := as.integer(LINEAGE_NAME == tc$L_CMP)]
  dat[, METHOD_3 := factor(METHOD_3)]
  dat[, SITEID := factor(SITEID)]

  ex_lm <- function(f) { s <- summary(f)$coefficients; c(s["x:lin", "Estimate"], s["x:lin", "Pr(>|t|)"]) }
  ex_sv <- function(f) { if (is.null(f)) return(c(NA, NA)); s <- summary(f)$table; c(s["x:lin", "Value"], s["x:lin", "p"]) }

  r1 <- ex_lm(lm(y_nom ~ x * lin + METHOD_3 + SITEID, data = dat))
  r2 <- ex_lm(lm(y_mid ~ x * lin + METHOD_3 + SITEID, data = dat))
  r3 <- ex_sv(tryCatch(survreg(Surv(t_low, t_high, type = "interval2") ~ x * lin + METHOD_3 + SITEID, data = dat, dist = "gaussian"), error = function(e) NULL))
  r4 <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x * lin + METHOD_3 + SITEID, data = dat, dist = "gaussian"), error = function(e) NULL))
  r5 <- ex_sv(tryCatch(survreg(Surv(i_low, i_high, type = "interval2") ~ x * lin + METHOD_3 + SITEID, data = dat, dist = "logistic"), error = function(e) NULL))

  modC_emp[[k]] <- data.table(
    DRUG = tc$DRUG, MUT = tc$MUT, contrast = paste(gsub("Lineage ", "L", tc$L_CMP), "vs", gsub("Lineage ", "L", tc$L_REF)),
    pct_cens = round(100 * mean(dat$is_cens), 1),
    OLS_nom_b = round(r1[1], 2), OLS_nom_p = signif(r1[2], 3),
    OLS_mid_b = round(r2[1], 2), OLS_mid_p = signif(r2[2], 3),
    Tobit_b   = round(r3[1], 2), Tobit_p   = signif(r3[2], 3),
    IntG_b    = round(r4[1], 2), IntG_p    = signif(r4[2], 3),
    IntL_b    = round(r5[1], 2), IntL_p    = signif(r5[2], 3)
  )
}

modC_emp_dt <- rbindlist(modC_emp)
fwrite(modC_emp_dt, "outputs/empirical/05_cryptic_empirical_moduleC_interactions.csv")
print(modC_emp_dt)

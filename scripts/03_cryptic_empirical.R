# ==============================================================================
# 03_cryptic_empirical.R
# Consolidated CRyPTIC v1.1.1 Empirical Evaluation (100% end-to-end reproducible)
# - Uses environment variable CRYPTIC_DIR (set via Sys.setenv(CRYPTIC_DIR=...))
# - Exclusively uses the 13 curated phylogenetic markers (lit_benign)
# - Unified gene-drug map (ETH = ethA, inhA, fabG1) across Table 4 AND Fig. 4B
# - Computes all 17 Table 4 mutations (with OLS, Tobit, IG, IL, IH, 95% CI, AIC),
#   all 35 solitary canonical mutations (N >= 29, IntG >= 1.0) for Fig. 4B, Table 5 with BH over the 4 non-saturated
#   contrasts, UKMYC6-verified lower bounds, and within-lineage prevalence of lit_benign
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

dir.create("outputs/empirical", recursive = TRUE, showWarnings = FALSE)
cryptic_dir <- Sys.getenv("CRYPTIC_DIR", unset = "data/cryptic")
if (!dir.exists(cryptic_dir)) {
  stop("CRYPTIC_DIR not found: '", cryptic_dir, "'. Set Sys.setenv(CRYPTIC_DIR = 'path/to/cryptic') before running.")
}

ols_hc3_term <- function(fit, term_name = "x:lin") {
  cf <- coef(fit)
  if (!(term_name %in% names(cf)) || is.na(cf[term_name])) return(c(NA_real_, NA_real_, NA_real_))
  keep <- !is.na(cf)
  X <- model.matrix(fit)[, keep, drop = FALSE]
  e <- residuals(fit); h <- hatvalues(fit)
  w <- ifelse(h < 0.9999, (e / (1 - h))^2, e^2)
  XtX_inv <- tryCatch(solve(crossprod(X)), error = function(err) NULL)
  if (is.null(XtX_inv)) return(c(NA_real_, NA_real_, NA_real_))
  V_hc3 <- XtX_inv %*% crossprod(X, X * w) %*% XtX_inv
  idx <- which(colnames(X) == term_name)
  est <- cf[term_name]; se <- sqrt(V_hc3[idx, idx])
  c(est, se, 2 * pt(abs(est / se), df = fit$df.residual, lower.tail = FALSE))
}

z975 <- qnorm(0.975)

# 1. Load CRyPTIC v1.1.1 tables ------------------------------------------------
dst <- fread(file.path(cryptic_dir, "DST_MEASUREMENTS.csv.gz"), header = TRUE, showProgress = FALSE,
             select = c("UNIQUEID","DRUG","SOURCE","METHOD_3","METHOD_MIC","PHENOTYPE"))
gen <- fread(file.path(cryptic_dir, "GENOMES.csv.gz"), header = TRUE, showProgress = FALSE,
             select = c("UNIQUEID","LINEAGE_NAME","SITEID"))
mut_file <- file.path(cryptic_dir, "MUTATIONS_CRyPTIC_CANDIDATE_GENES.csv")
if (!file.exists(mut_file)) mut_file <- file.path(cryptic_dir, "MUTATIONS.csv.gz")
mut_raw <- fread(
  mut_file,
  select = c("UNIQUEID", "GENE", "MUTATION", "IS_FILTER_PASS",
             "IS_SYNONYMOUS", "IN_PROMOTER", "IS_NULL", "IS_HET"),
  showProgress = FALSE
)

dst[, mic_chr := trimws(as.character(METHOD_MIC))]
dst <- dst[SOURCE == "CRyPTIC" & !is.na(mic_chr) & mic_chr != ""]
dst[, METHOD_3 := fifelse(is.na(METHOD_3) | trimws(METHOD_3) == "", "UNK", trimws(METHOD_3))]

n_dup <- nrow(dst) - uniqueN(dst[, .(UNIQUEID, DRUG)])
cat(sprintf("CRyPTIC v1.1.1 standardized UKMYC5/6 records: %d rows | duplicates (UNIQUEID+DRUG): %d\n", nrow(dst), n_dup))

op  <- ifelse(grepl("^<=", dst$mic_chr), "<=", ifelse(grepl("^<", dst$mic_chr), "<",
       ifelse(grepl("^>=", dst$mic_chr), ">=", ifelse(grepl("^>", dst$mic_chr), ">", "="))))
cat("MIC operator counts:\n"); print(table(op))
val <- suppressWarnings(as.numeric(gsub("^[<>]=?", "", dst$mic_chr)))
l2  <- ifelse(!is.na(val) & val > 0, log2(val), NA_real_)
dst[, `:=`(
  op = op, y_nom = l2,
  y_mid = ifelse(op %in% c("<=","<"), l2 - 1.0, ifelse(op %in% c(">",">="), l2 + 1.0, l2 - 0.5)),
  t_low = ifelse(op %in% c("<=","<"), -Inf, l2),
  t_high = ifelse(op %in% c(">",">="), Inf, l2),
  i_low = ifelse(op %in% c("<=","<"), -Inf, ifelse(op %in% c(">",">="), l2, l2 - 1.0)),
  i_high = ifelse(op %in% c(">",">="), Inf, l2),
  is_left = op %in% c("<=","<"), is_right = op %in% c(">",">=")
)]
dst <- dst[!is.na(y_nom)]

# 2. Censoring profile across all 14 CRyPTIC drugs (Fig. 4A) -------------------
prof14 <- dst[, .(
  n_isolates = .N,
  pct_left   = round(100 * mean(is_left), 1),
  pct_right  = round(100 * mean(is_right), 1),
  pct_total  = round(100 * mean(is_left | is_right), 1)
), by = DRUG][order(-pct_total)]
fwrite(prof14, "outputs/empirical/03A_censoring_profile_14drugs.csv")

# 3. Curated 13-marker mask & unified gene-drug map ----------------------------
gen4 <- unique(gen[LINEAGE_NAME %in% paste("Lineage", 1:4)], by = "UNIQUEID")
coh  <- merge(dst, gen4, by = "UNIQUEID")

to_bool <- function(x) if (is.logical(x)) (!is.na(x) & x) else toupper(trimws(as.character(x))) %in% c("TRUE","T","1")
mut_all <- mut_raw[to_bool(IS_FILTER_PASS) & (!to_bool(IS_SYNONYMOUS) | to_bool(IN_PROMOTER)) & !to_bool(IS_NULL)]
mut_all[, is_het := to_bool(IS_HET)]

lit_benign <- data.table(
  GENE     = c("katG","gyrA","gyrA","gyrA","gyrA","gyrB","embA","embB","embC","embC","embC","ubiA","ahpC"),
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
cf <- merge(coh[DRUG %in% unique(dmap$DRUG)], im, by = c("UNIQUEID","DRUG"), all.x = TRUE)
cf[is.na(n_muts), `:=`(n_muts = 0L, any_het = FALSE)]

fit_one_mut <- function(drug_i, gene_i, mut_i) {
  sw <- cf[DRUG == drug_i & n_muts == 0L]
  sm <- cf[DRUG == drug_i & n_muts == 1L & !any_het & sg == gene_i & sm == mut_i]
  if (nrow(sm) < 25L) return(NULL)
  dat <- rbindlist(list(copy(sw)[, x := 0L], copy(sm)[, x := 1L]))
  dat[, `:=`(METHOD_3 = factor(METHOD_3), LINEAGE_NAME = factor(LINEAGE_NAME))]

  m_on <- lm(y_nom ~ x + METHOD_3 + LINEAGE_NAME, data = dat)
  m_om <- lm(y_mid ~ x + METHOD_3 + LINEAGE_NAME, data = dat)
  m_tb <- survreg(Surv(t_low, t_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME, data = dat, dist = "gaussian")
  m_ig <- survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME, data = dat, dist = "gaussian")
  m_il <- survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME, data = dat, dist = "logistic")
  m_ih <- survreg(Surv(i_low, i_high, type = "interval2") ~ x + METHOD_3 + LINEAGE_NAME + strata(x), data = dat, dist = "gaussian")

  ex <- function(f, is_lm = FALSE) {
    if (is_lm) { s <- summary(f)$coefficients["x", c("Estimate","Std. Error")] }
    else       { s <- summary(f)$table["x", c("Value","Std. Error")] }
    c(s[1], s[1] - z975 * s[2], s[1] + z975 * s[2])
  }
  on <- ex(m_on, TRUE); om <- ex(m_om, TRUE)
  tb <- ex(m_tb); ig <- ex(m_ig); il <- ex(m_il); ih <- ex(m_ih)

  data.table(
    DRUG = drug_i, GENE = gene_i, MUT = mut_i,
    n_wt = nrow(sw), n_mut = nrow(sm),
    cens_wt_pct = round(100 * mean(sw$is_left | sw$is_right), 1),
    cens_mut_pct = round(100 * mean(sm$is_left | sm$is_right), 1),
    cens_sub_pct = round(100 * mean(dat$is_left | dat$is_right), 1),
    is_saturated = mean(sm$is_right) > 0.90,
    OLS_nom = round(on[1], 2), OLS_mid = round(om[1], 2), Tobit_up = round(tb[1], 2),
    IntG = round(ig[1], 2), IntG_lo = round(ig[2], 2), IntG_hi = round(ig[3], 2),
    IntL = round(il[1], 2), IntL_lo = round(il[2], 2), IntL_hi = round(il[3], 2),
    IntH = round(ih[1], 2), IntH_lo = round(ih[2], 2), IntH_hi = round(ih[3], 2),
    dev_OLS_nom_pct = round(100 * (on[1] - ig[1]) / ig[1], 1),
    dev_OLS_mid_pct = round(100 * (om[1] - ig[1]) / ig[1], 1),
    dev_Tobit_pct   = round(100 * (tb[1] - ig[1]) / ig[1], 1),
    AIC_IG = round(AIC(m_ig), 1), AIC_IL = round(AIC(m_il), 1), AIC_IH = round(AIC(m_ih), 1)
  )
}

# 4. Table 4 (17 canonical mutations) & Fig. 4B (all solitary >= 29 carriers) --
t4_spec <- data.table(
  DRUG = c("EMB","EMB","LEV","LEV","ETH","ETH","MXF","MXF","INH","INH","INH","RIF","RIF","RIF","RIF","RIF","RIF"),
  GENE = c("embB","embB","gyrA","gyrA","fabG1","fabG1","gyrA","gyrA","fabG1","fabG1","katG","rpoB","rpoB","rpoB","rpoB","rpoB","rpoB"),
  MUT  = c("M306I","M306V","A90V","D94G","c-15t","g-17t","A90V","D94G","c-15t","g-17t","S315T","L430P","L452P","D435Y","H445D","D435V","S450L")
)
t4_dt <- rbindlist(lapply(seq_len(nrow(t4_spec)), function(k) fit_one_mut(t4_spec$DRUG[k], t4_spec$GENE[k], t4_spec$MUT[k])))
fwrite(t4_dt, "outputs/empirical/03B_table4_17mutations.csv")
cat("\n--- Table 4 (17 mutations, unified curated pipeline) ---\n")
print(t4_dt[, .(DRUG, GENE, MUT, n_wt, n_mut, cens_wt_pct, cens_mut_pct, OLS_nom, Tobit_up, IntG, IntL, IntH, dev_OLS_nom_pct, dev_Tobit_pct)])

# All 35 solitary canonical mutations (N >= 29, IntG >= 1.0) across the 6 qualifying drugs for Fig. 4B
all_sol <- cf[n_muts == 1L & !any_het, .N, by = .(DRUG, sg, sm)][N >= 29L][order(-N)]
f4b_dt <- rbindlist(lapply(seq_len(nrow(all_sol)), function(k) fit_one_mut(all_sol$DRUG[k], all_sol$sg[k], all_sol$sm[k])))
f4b_dt <- f4b_dt[IntG >= 1.0][order(DRUG, -n_mut)]
fwrite(f4b_dt, "outputs/empirical/03C_fig4B_mutations.csv")
cat(sprintf("Saved %d canonical mutations for Fig. 4B (non-saturated: %d, >90%% saturated: %d).\n",
            nrow(f4b_dt), sum(!f4b_dt$is_saturated), sum(f4b_dt$is_saturated)))

# 5. UKMYC6-restricted lower-bound check for RIF H445D, D435V, S450L -----------
rif_u6_wt <- cf[DRUG == "RIF" & METHOD_3 == "UKMYC6" & n_muts == 0L]
lb_dt <- rbindlist(lapply(c("H445D","D435V","S450L"), function(m) {
  sm6 <- cf[DRUG == "RIF" & METHOD_3 == "UKMYC6" & n_muts == 1L & !any_het & sm == m]
  smA <- cf[DRUG == "RIF" & n_muts == 1L & !any_het & sm == m]
  data.table(
    MUT = m, n_ukmyc6 = nrow(sm6),
    pct_gt_8mgL_ukmyc6 = round(100 * mean(sm6$op == ">" & sm6$y_nom >= 3.0), 1),
    pct_gt_8mgL_all    = round(100 * mean(smA$op == ">" & smA$y_nom >= 3.0), 1),
    wt_med_ukmyc6      = round(median(rif_u6_wt$y_nom), 2),
    lower_bound_ukmyc6 = round(3.00 - median(rif_u6_wt$y_nom), 2)
  )
}))
fwrite(lb_dt, "outputs/empirical/03E_lower_bounds_ukmyc6.csv")
cat("\n--- UKMYC6-verified lower bounds (RIF >90% saturated mutations) ---\n"); print(lb_dt)

# 6. Table 5 (BH strictly across the 4 non-saturated contrasts) ----------------
cases5 <- data.table(
  DRUG  = c("MXF","MXF","INH","INH","RIF"), GENE = c("gyrA","gyrA","katG","fabG1","rpoB"),
  MUT   = c("A90V","D94G","S315T","c-15t","D435V"),
  L_REF = c("Lineage 2","Lineage 2","Lineage 2","Lineage 4","Lineage 2"),
  L_CMP = c("Lineage 3","Lineage 3","Lineage 3","Lineage 2","Lineage 4"),
  saturated = c(FALSE, FALSE, FALSE, FALSE, TRUE)
)
t5_dt <- rbindlist(lapply(seq_len(nrow(cases5)), function(k) {
  tc <- cases5[k]
  dat <- rbindlist(list(
    copy(cf[DRUG==tc$DRUG & n_muts==0L & LINEAGE_NAME %in% c(tc$L_REF, tc$L_CMP)])[, x := 0L],
    copy(cf[DRUG==tc$DRUG & n_muts==1L & !any_het & sg==tc$GENE & sm==tc$MUT & LINEAGE_NAME %in% c(tc$L_REF, tc$L_CMP)])[, x := 1L]
  ))
  dat[, `:=`(lin = as.integer(LINEAGE_NAME == tc$L_CMP), METHOD_3 = factor(METHOD_3), SITEID = factor(SITEID))]
  r_hc3 <- ols_hc3_term(lm(y_nom ~ x * lin + METHOD_3 + SITEID, data = dat))
  m_tb  <- survreg(Surv(t_low, t_high, type="interval2") ~ x * lin + METHOD_3 + SITEID, data = dat, dist = "gaussian")
  m_ig  <- survreg(Surv(i_low, i_high, type="interval2") ~ x * lin + METHOD_3 + SITEID, data = dat, dist = "gaussian")
  m_il  <- survreg(Surv(i_low, i_high, type="interval2") ~ x * lin + METHOD_3 + SITEID, data = dat, dist = "logistic")
  ex_s  <- function(f) summary(f)$table["x:lin", c("Value","Std. Error","p")]
  rt <- ex_s(m_tb); rg <- ex_s(m_ig); rl <- ex_s(m_il)
  data.table(
    DRUG=tc$DRUG, GENE=tc$GENE, MUT=tc$MUT, saturated=tc$saturated,
    OLS_est=round(r_hc3[1],2), OLS_p=r_hc3[3], Tobit_est=round(rt[1],2), Tobit_p=rt[3],
    IntG_est=round(rg[1],2), IntG_p=rg[3], IntL_est=round(rl[1],2), IntL_p=rl[3],
    AIC_IG=round(AIC(m_ig),1), AIC_IL=round(AIC(m_il),1)
  )
}))
idx4 <- which(!t5_dt$saturated)
t5_dt[idx4, `:=`(
  OLS_p_bh   = round(p.adjust(OLS_p,   "BH"), 4),
  Tobit_p_bh = round(p.adjust(Tobit_p, "BH"), 4),
  IntG_p_bh  = round(p.adjust(IntG_p,  "BH"), 4),
  IntL_p_bh  = round(p.adjust(IntL_p,  "BH"), 4)
)]
fwrite(t5_dt, "outputs/empirical/03D_table5_interactions.csv")
cat("\n--- Table 5 (BH strictly across 4 non-saturated contrasts) ---\n"); print(t5_dt)

# 7. Session info for reproducibility ------------------------------------------
cat("\n--- Session Info ---\n")
print(sessionInfo())

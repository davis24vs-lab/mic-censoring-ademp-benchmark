# ==============================================================================
# Proyecto: Benchmark Metodológico de Regresión en MIC Censurados (ADEMP)
# Script 11: Cierre final para v8 (Minor Revision / Submission-Ready)
#   1. Módulo E unificado con UNA sola semilla (20261212L) para los 7 estimadores.
#   2. Módulo F2 ampliado: añade Interval_Heterosced (strata(x)) bajo heterocedasticidad,
#      añade Gamma asimétrica, y añade Interval_Logistic + Ordinal_PO bajo Normal
#      (reportando FPR condicional e incondicional, 1,000 reps en 4 núcleos).
#   3. Módulo C (beta_int = 0.5): poder con SIGNO CORRECTO (est > 0 & p < 0.05).
#   4. CRyPTIC: verificación de duplicados UNIQUEID+DRUG, cota inferior no paramétrica
#      exacta de S450L/D435V/H445D, AIC faltante (g-17t, L452P, D435Y, H445D) y
#      AIC directo de los modelos de interacción de la Tabla 5.
# ==============================================================================

library(data.table)
library(survival)
library(MASS)
library(parallel)

proj_dir    <- "C:/Users/RHOLANDO/Desktop/Davis/MIC_Censoring_Benchmark"
cryptic_dir <- "C:/Users/RHOLANDO/Desktop/Davis/2. Proyecto bioinformático TBC/data/cryptic"
setwd(proj_dir)

discretize_mic <- function(y_true, low_cut, high_cut) {
  well     <- ceiling(y_true)
  is_left  <- y_true <= low_cut
  is_right <- y_true > high_cut
  y_nom  <- pmin(pmax(well, low_cut), high_cut)
  y_mid  <- ifelse(is_left, low_cut - 1.0, ifelse(is_right, high_cut + 1.0, y_nom - 0.5))
  t_low  <- ifelse(is_left, -Inf, y_nom)
  t_high <- ifelse(is_right, Inf, y_nom)
  tm_low  <- ifelse(is_left, -Inf, ifelse(is_right, high_cut, y_nom - 0.5))
  tm_high <- ifelse(is_right, Inf, ifelse(is_left, low_cut, y_nom - 0.5))
  i_low  <- ifelse(is_left, -Inf, ifelse(is_right, high_cut, y_nom - 1.0))
  i_high <- ifelse(is_right, Inf, ifelse(is_left, low_cut, y_nom))
  ord_code <- ifelse(is_left, low_cut - 1L, ifelse(is_right, high_cut + 1L, as.integer(y_nom)))
  list(y_nom = y_nom, y_mid = y_mid, t_low = t_low, t_high = t_high,
       tm_low = tm_low, tm_high = tm_high, i_low = i_low, i_high = i_high,
       ord_f = ordered(ord_code), is_left = is_left, is_right = is_right,
       pct_cens = 100 * mean(is_left | is_right))
}

run_v8_polish <- function() {
  t0 <- proc.time()
  n_cores <- min(4L, max(1L, detectCores(logical = FALSE) - 1L))
  cl <- makeCluster(n_cores)
  on.exit(stopCluster(cl), add = TRUE)
  clusterEvalQ(cl, { library(data.table); library(survival); library(MASS) })
  clusterExport(cl, c("discretize_mic"), envir = environment())

  # ----------------------------------------------------------------------------
  # [1/4] Módulo E unificado (UNA sola semilla 20261212L, los 7 estimadores)
  # ----------------------------------------------------------------------------
  cat("\n=== [1/4] Módulo E unificado (7 estimadores sobre los mismos 500 datasets, semilla 20261212L) ===\n")
  grid_E <- rbindlist(list(
    data.table(geometry = "1_Both_Interior",   mu_wt =  1.5, low_cut = -3, high_cut = 6),
    data.table(geometry = "2_Left_Dominated",  mu_wt = -0.6, low_cut =  0, high_cut = 4),
    data.table(geometry = "3_Right_Dominated", mu_wt =  1.6, low_cut = -2, high_cut = 2),
    data.table(geometry = "4_Both_Outer",      mu_wt = -0.5, low_cut =  0, high_cut = 1)
  ))
  worker_E_all7 <- function(idx, gdt, n_reps, bseed) {
    sc <- gdt[idx]; set.seed(bseed + idx * 1009L)
    ex_lm <- function(fit) summary(fit)$coefficients["x", c("Estimate", "Std. Error")]
    ex_sv <- function(fit) {
      if (is.null(fit)) return(c(NA_real_, NA_real_))
      sm <- summary(fit)$table
      if (!("x" %in% rownames(sm))) return(c(NA_real_, NA_real_))
      e <- sm["x", "Value"]; s <- sm["x", "Std. Error"]
      if (!is.finite(e) || !is.finite(s) || s > 20) return(c(NA_real_, NA_real_))
      c(e, s)
    }
    res_l <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      x <- rbinom(1000L, 1L, 0.25)
      y <- sc$mu_wt + 1.0 * x + rnorm(1000L, 0, 0.8)
      d <- discretize_mic(y, sc$low_cut, sc$high_cut)
      df <- data.frame(x=x, y_nom=d$y_nom, y_mid=d$y_mid, t_low=d$t_low, t_high=d$t_high,
                       tm_low=d$tm_low, tm_high=d$tm_high, i_low=d$i_low, i_high=d$i_high)
      r1 <- ex_lm(lm(y_nom ~ x, data=df))
      r2 <- ex_lm(lm(y_mid ~ x, data=df))
      r3 <- ex_sv(tryCatch(suppressWarnings(survreg(Surv(t_low, t_high, type="interval2") ~ x, data=df, dist="gaussian")), error=function(e) NULL))
      r4 <- ex_sv(tryCatch(suppressWarnings(survreg(Surv(tm_low, tm_high, type="interval2") ~ x, data=df, dist="gaussian")), error=function(e) NULL))
      r5 <- ex_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x, data=df, dist="gaussian")), error=function(e) NULL))
      r6 <- ex_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x, data=df, dist="logistic")), error=function(e) NULL))
      r7 <- ex_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x + strata(x), data=df, dist="gaussian")), error=function(e) NULL))
      res_l[[r]] <- data.table(
        method = c("OLS_nominal","OLS_midpoint","Tobit_bounds_upper","Tobit_midpoint",
                   "Interval_Gaussian","Interval_Logistic","Interval_Heterosced"),
        est = c(r1[1],r2[1],r3[1],r4[1],r5[1],r6[1],r7[1]),
        se  = c(r1[2],r2[2],r3[2],r4[2],r5[2],r6[2],r7[2])
      )
    }
    dt <- rbindlist(res_l); dt[, geometry := sc$geometry]; dt
  }
  raw_E <- rbindlist(parLapply(cl, seq_len(nrow(grid_E)), worker_E_all7, gdt=grid_E, n_reps=500L, bseed=20261212L))
  sum_E <- raw_E[, .(
    conv_pct     = round(100 * mean(!is.na(est)), 1),
    rel_bias_pct = round(100 * mean(est - 1.0, na.rm=TRUE), 1),
    rmse         = round(sqrt(mean((est - 1.0)^2, na.rm=TRUE)), 4),
    cov95_pct    = round(100 * mean((est - 1.96*se <= 1.0) & (est + 1.96*se >= 1.0), na.rm=TRUE), 1)
  ), by = .(geometry, method)][order(geometry, method)]
  fwrite(sum_E, "outputs/sim/11A_moduleE_unified_7estimators.csv")
  print(sum_E)

  # ----------------------------------------------------------------------------
  # [2/4] Módulo F2 ampliado: Interval_Heterosced en Heterosced, Gamma, e IL/PO en Normal
  # ----------------------------------------------------------------------------
  cat("\n=== [2/4] Módulo F2 ampliado (IntHet en Heterosced + Gamma + IL/PO en Normal, 1,000 reps) ===\n")
  reg_F <- rbindlist(list(
    data.table(regime = "2_Mod",  mu_wt =  0.4, low_cut = 0, high_cut = 3),
    data.table(regime = "3_High", mu_wt = -0.3, low_cut = 0, high_cut = 2)
  ))
  grid_F_ext <- rbindlist(list(
    reg_F[, .(delta = c(0.0, -1.0, -1.3), err_type = "Normal"),            by = .(regime, mu_wt, low_cut, high_cut)],
    reg_F[, .(delta = c(0.0, -1.0, -1.3), err_type = "Skewed_Gamma"),      by = .(regime, mu_wt, low_cut, high_cut)],
    reg_F[, .(delta = c(0.0, -1.0, -1.3), err_type = "Heterosced_Mut1.5x"),by = .(regime, mu_wt, low_cut, high_cut)]
  ))

  worker_F_ext <- function(idx, gdt, n_reps, bseed) {
    sc <- gdt[idx]; set.seed(bseed + idx * 1009L)
    ex_sv <- function(fit) {
      if (is.null(fit)) return(NA_real_)
      sm <- summary(fit)$table
      if (!("x:lin" %in% rownames(sm))) return(NA_real_)
      e <- sm["x:lin", "Value"]; s <- sm["x:lin", "Std. Error"]; p <- sm["x:lin", "p"]
      if (!is.finite(e) || !is.finite(s) || s > 20) return(NA_real_)
      p
    }
    res_l <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      lin <- rbinom(1000L, 1L, 0.30)
      x   <- rbinom(1000L, 1L, ifelse(lin == 1L, 0.35, 0.15))
      err <- if (sc$err_type == "Normal") {
        rnorm(1000L, 0, 0.8)
      } else if (sc$err_type == "Skewed_Gamma") {
        ((rgamma(1000L, shape = 4, rate = 1) - 4) / 2) * 0.8
      } else {
        rnorm(1000L, 0, ifelse(x == 1L, 1.05, 0.70))
      }
      y <- sc$mu_wt + 2.0 * x + sc$delta * lin + err
      d <- discretize_mic(y, sc$low_cut, sc$high_cut)
      df <- data.frame(x=x, lin=lin, i_low=d$i_low, i_high=d$i_high, ord_f=d$ord_f)

      p_ig <- ex_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x * lin, data=df, dist="gaussian")), error=function(e) NULL))
      p_il <- ex_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x * lin, data=df, dist="logistic")), error=function(e) NULL))
      p_ih <- ex_sv(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x * lin + strata(x), data=df, dist="gaussian")), error=function(e) NULL))
      p_po <- tryCatch({
        m_po <- suppressWarnings(MASS::polr(ord_f ~ x * lin, data=df, Hess=TRUE))
        tv <- coef(summary(m_po))["x:lin", "t value"]
        if (is.finite(tv)) 2 * pnorm(abs(tv), lower.tail=FALSE) else NA_real_
      }, error = function(e) NA_real_)

      res_l[[r]] <- data.table(
        method = c("Interval_Gaussian", "Interval_Logistic", "Interval_Heterosced", "Ordinal_PO"),
        p = c(p_ig, p_il, p_ih, p_po)
      )
    }
    dt <- rbindlist(res_l); dt[, `:=`(err_type = sc$err_type, regime = sc$regime, delta = sc$delta)]; dt
  }
  raw_Fe <- rbindlist(parLapply(cl, seq_len(nrow(grid_F_ext)), worker_F_ext, gdt=grid_F_ext, n_reps=1000L, bseed=20261214L))
  sum_Fe <- raw_Fe[, {
    n_ok <- sum(!is.na(p)); k_rej <- sum(p < 0.05, na.rm=TRUE)
    .(conv_pct = round(100 * n_ok / .N, 1),
      fpr_cond_pct = round(100 * k_rej / max(1L, n_ok), 1),
      fpr_uncond_pct = round(100 * k_rej / .N, 1))
  }, by = .(err_type, regime, delta, method)][order(err_type, regime, delta, method)]
  fwrite(sum_Fe, "outputs/sim/11B_moduleF2_extended_IntHet_Gamma_Normal.csv")
  print(sum_Fe)

  # ----------------------------------------------------------------------------
  # [3/4] Módulo C (beta_int = 0.5): poder con SIGNO CORRECTO (est > 0 & p < 0.05)
  # ----------------------------------------------------------------------------
  cat("\n=== [3/4] Módulo C (beta_int = 0.5): Poder con SIGNO CORRECTO (500 reps) ===\n")
  grid_C <- rbindlist(list(
    data.table(regime = "2_Mod",  mu_wt =  0.4, low_cut = 0, high_cut = 3),
    data.table(regime = "3_High", mu_wt = -0.3, low_cut = 0, high_cut = 2)
  ))
  c_pow <- rbindlist(lapply(seq_len(nrow(grid_C)), function(idx) {
    sc <- grid_C[idx]; set.seed(20261215L + idx * 1009L)
    res <- rbindlist(lapply(1:500, function(r) {
      lin <- rbinom(1000L, 1L, 0.30); x <- rbinom(1000L, 1L, 0.25)
      y <- sc$mu_wt + 2.0 * x - 1.3 * lin + 0.5 * x * lin + rnorm(1000L, 0, 0.8)
      d <- discretize_mic(y, sc$low_cut, sc$high_cut)
      df <- data.frame(x=x, lin=lin, y_nom=d$y_nom, y_mid=d$y_mid, t_low=d$t_low, t_high=d$t_high, i_low=d$i_low, i_high=d$i_high)
      ex_l <- function(f) summary(f)$coefficients["x:lin", c("Estimate", "Pr(>|t|)")]
      ex_s <- function(f) { if (is.null(f)) return(c(NA,NA)); s <- summary(f)$table; if (!("x:lin" %in% rownames(s))) return(c(NA,NA)); c(s["x:lin","Value"], s["x:lin","p"]) }
      r1 <- ex_l(lm(y_nom ~ x*lin, data=df)); r2 <- ex_l(lm(y_mid ~ x*lin, data=df))
      r3 <- ex_s(tryCatch(suppressWarnings(survreg(Surv(t_low, t_high, type="interval2") ~ x*lin, data=df, dist="gaussian")), error=function(e) NULL))
      r4 <- ex_s(tryCatch(suppressWarnings(survreg(Surv(i_low, i_high, type="interval2") ~ x*lin, data=df, dist="gaussian")), error=function(e) NULL))
      data.table(method=c("OLS_nominal","OLS_midpoint","Tobit_bounds_upper","Interval_Gaussian"),
                 est=c(r1[1],r2[1],r3[1],r4[1]), p=c(r1[2],r2[2],r3[2],r4[2]))
    }))
    res[, .(regime=sc$regime,
            any_rej_pct = round(100 * mean(p < 0.05, na.rm=TRUE), 1),
            right_sign_pow_pct = round(100 * mean(p < 0.05 & est > 0, na.rm=TRUE), 1),
            wrong_sign_rej_pct = round(100 * mean(p < 0.05 & est < 0, na.rm=TRUE), 1)), by=method]
  }))
  print(c_pow)

  # ----------------------------------------------------------------------------
  # [4/4] CRyPTIC: duplicados, cota inferior no paramétrica y AIC faltantes + Tabla 5 AIC
  # ----------------------------------------------------------------------------
  cat("\n=== [4/4] CRyPTIC: Duplicados, cota inferior no paramétrica y AIC faltantes ===\n")
  dst <- fread(file.path(cryptic_dir, "DST_MEASUREMENTS.csv.gz"), header = TRUE, showProgress = FALSE,
               select = c("UNIQUEID","DRUG","SOURCE","METHOD_3","METHOD_MIC","PHENOTYPE"))
  dst <- dst[SOURCE == "CRyPTIC" & !is.na(METHOD_MIC) & trimws(as.character(METHOD_MIC)) != ""]
  cat(sprintf("Duplicados UNIQUEID+DRUG en SOURCE=='CRyPTIC': %d de %d filas\n",
              nrow(dst) - uniqueN(dst[, .(UNIQUEID, DRUG)]), nrow(dst)))

  gen <- unique(fread(file.path(cryptic_dir, "GENOMES.csv.gz"), header = TRUE, showProgress = FALSE,
                      select = c("UNIQUEID","LINEAGE_NAME","SITEID"))[LINEAGE_NAME %in% paste("Lineage", 1:4)], by = "UNIQUEID")
  mut_raw <- fread(file.path(cryptic_dir, "MUTATIONS_CRyPTIC_CANDIDATE_GENES.csv"), showProgress = FALSE)
  to_bool <- function(x) if (is.logical(x)) (!is.na(x) & x) else toupper(trimws(as.character(x))) %in% c("TRUE","T","1")
  mut_all <- mut_raw[to_bool(IS_FILTER_PASS) & (!to_bool(IS_SYNONYMOUS) | to_bool(IN_PROMOTER)) & !to_bool(IS_NULL)]
  mut_all[, is_het := to_bool(IS_HET)]

  dst[, mic_chr := trimws(as.character(METHOD_MIC))]
  dst[, METHOD_3 := fifelse(is.na(METHOD_3) | trimws(METHOD_3)=="", "UNK", trimws(METHOD_3))]
  op  <- ifelse(grepl("^<=", dst$mic_chr), "<=", ifelse(grepl("^<", dst$mic_chr), "<",
         ifelse(grepl("^>=", dst$mic_chr), ">=", ifelse(grepl("^>", dst$mic_chr), ">", "="))))
  val <- suppressWarnings(as.numeric(gsub("^[<>]=?", "", dst$mic_chr)))
  l2  <- ifelse(!is.na(val) & val > 0, log2(val), NA_real_)
  dst[, `:=`(y_nom = l2, op = op,
             i_low = ifelse(op %in% c("<=","<"), -Inf, ifelse(op %in% c(">",">="), l2, l2 - 1)),
             i_high = ifelse(op %in% c(">",">="), Inf, l2))]
  coh <- merge(dst[!is.na(y_nom)], gen, by = "UNIQUEID")

  lit_benign <- data.table(
    GENE = c("katG","gyrA","gyrA","gyrA","gyrA","gyrB","embA","embB","embC","embC","embC","ubiA","ahpC"),
    MUTATION = c("R463L","E21Q","G668D","S95T","A384V","M291I","P913S","E378A","N394D","R738Q","T270I","E149D","g-88a")
  )
  mut_cur <- mut_all[!lit_benign, on = .(GENE, MUTATION)]
  dmap <- rbindlist(list(
    data.table(DRUG="MXF", GENE=c("gyrA","gyrB")),
    data.table(DRUG="INH", GENE=c("katG","inhA","fabG1","ahpC","kasA")),
    data.table(DRUG="RIF", GENE="rpoB")
  ))
  md <- merge(unique(mut_cur[, .(UNIQUEID, GENE, MUTATION, is_het)]), dmap, by="GENE", allow.cartesian=TRUE)
  im <- md[, .(n_muts=.N, any_het=any(is_het), sg=GENE[1], sm=MUTATION[1]), by=.(UNIQUEID, DRUG)]
  cf <- merge(coh[DRUG %in% c("MXF","INH","RIF")], im, by=c("UNIQUEID","DRUG"), all.x=TRUE)
  cf[is.na(n_muts), `:=`(n_muts=0L, any_het=FALSE)]

  # Cota inferior no paramétrica para RIF H445D, D435V, S450L
  rif_wt <- cf[DRUG == "RIF" & n_muts == 0L]
  cat(sprintf("RIF WT median log2(MIC) = %.2f (IQR %.2f to %.2f; %.1f%% left-censored at <= %.2f)\n",
              median(rif_wt$y_nom), quantile(rif_wt$y_nom, .25), quantile(rif_wt$y_nom, .75),
              100*mean(rif_wt$op %in% c("<=","<")), min(rif_wt$y_nom)))
  for (m_nm in c("H445D", "D435V", "S450L")) {
    sm <- cf[DRUG == "RIF" & n_muts == 1L & !any_het & sm == m_nm]
    cat(sprintf("RIF %s (n=%d): %.1f%% right-censored > %.2f log2 -> non-parametric lower bound shift >= +%.2f log2\n",
                m_nm, nrow(sm), 100*mean(sm$op %in% c(">",">=")), max(sm$y_nom), max(sm$y_nom) - median(rif_wt$y_nom)))
  }

  # AIC de las 4 mutaciones faltantes de Tabla 4 (INH g-17t, RIF L452P, D435Y, H445D)
  miss4 <- data.table(DRUG=c("INH","RIF","RIF","RIF"), GENE=c("fabG1","rpoB","rpoB","rpoB"),
                      MUT=c("g-17t","L452P","D435Y","H445D"))
  cat("\n--- AIC faltantes de Tabla 4 ---\n")
  print(rbindlist(lapply(seq_len(nrow(miss4)), function(k) {
    tc <- miss4[k]
    dat <- rbindlist(list(copy(cf[DRUG==tc$DRUG & n_muts==0L])[, x:=0L],
                          copy(cf[DRUG==tc$DRUG & n_muts==1L & !any_het & sg==tc$GENE & sm==tc$MUT])[, x:=1L]))
    dat[, `:=`(METHOD_3=factor(METHOD_3), LINEAGE_NAME=factor(LINEAGE_NAME))]
    m_ig <- survreg(Surv(i_low, i_high, type="interval2") ~ x + METHOD_3 + LINEAGE_NAME, data=dat, dist="gaussian")
    m_il <- survreg(Surv(i_low, i_high, type="interval2") ~ x + METHOD_3 + LINEAGE_NAME, data=dat, dist="logistic")
    m_ih <- survreg(Surv(i_low, i_high, type="interval2") ~ x + METHOD_3 + LINEAGE_NAME + strata(x), data=dat, dist="gaussian")
    data.table(DRUG=tc$DRUG, MUT=tc$MUT, AIC_IG=round(AIC(m_ig),1), AIC_IL=round(AIC(m_il),1),
               AIC_IH=round(AIC(m_ih),1), dAIC_IL_IG=round(AIC(m_il)-AIC(m_ig),1))
  })))

  # AIC directo de los modelos de interacción de la Tabla 5
  cases5 <- data.table(
    DRUG  = c("MXF","MXF","INH","INH","RIF"), GENE = c("gyrA","gyrA","katG","fabG1","rpoB"),
    MUT   = c("A90V","D94G","S315T","c-15t","D435V"),
    L_REF = c("Lineage 2","Lineage 2","Lineage 2","Lineage 4","Lineage 2"),
    L_CMP = c("Lineage 3","Lineage 3","Lineage 3","Lineage 2","Lineage 4")
  )
  cat("\n--- AIC directo de los 5 modelos de interacción de la Tabla 5 ---\n")
  print(rbindlist(lapply(seq_len(nrow(cases5)), function(k) {
    tc <- cases5[k]
    dat <- rbindlist(list(
      copy(cf[DRUG==tc$DRUG & n_muts==0L & LINEAGE_NAME %in% c(tc$L_REF, tc$L_CMP)])[, x:=0L],
      copy(cf[DRUG==tc$DRUG & n_muts==1L & !any_het & sg==tc$GENE & sm==tc$MUT & LINEAGE_NAME %in% c(tc$L_REF, tc$L_CMP)])[, x:=1L]
    ))
    dat[, `:=`(lin=as.integer(LINEAGE_NAME==tc$L_CMP), METHOD_3=factor(METHOD_3), SITEID=factor(SITEID))]
    m_ig <- survreg(Surv(i_low, i_high, type="interval2") ~ x * lin + METHOD_3 + SITEID, data=dat, dist="gaussian")
    m_il <- survreg(Surv(i_low, i_high, type="interval2") ~ x * lin + METHOD_3 + SITEID, data=dat, dist="logistic")
    data.table(DRUG=tc$DRUG, MUT=tc$MUT, AIC_IG=round(AIC(m_ig),1), AIC_IL=round(AIC(m_il),1),
               dAIC_IL_IG=round(AIC(m_il)-AIC(m_ig),1))
  })))

  cat(sprintf("\nScript 11 completado en %.1f segundos.\n", (proc.time() - t0)[["elapsed"]]))
}

run_v8_polish()

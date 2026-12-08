# ==============================================================================
# Proyecto: Benchmark Metodológico de Regresión en MIC Censurados (ADEMP)
# Script 04: Figuras Editoriales (300 DPI PNG + PDF vectorial)
# Lee salidas congeladas de los Scripts 02 y 03 y genera en outputs/figures/:
#   - Fig1_ADEMP_Bias_and_Coverage.(png|pdf)
#   - Fig2_Distributional_Robustness_ModuleB.(png|pdf)
#   - Fig3_Spurious_Epistasis_ModuleC.(png|pdf)
#   - Fig4_CRyPTIC_Empirical_Divergence.(png|pdf)
# ==============================================================================

required_pkgs <- c("data.table", "ggplot2")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Faltan paquetes: ", paste(missing_pkgs, collapse = ", "))
}

library(data.table)
library(ggplot2)

proj_dir <- "C:/Users/RHOLANDO/Desktop/Davis/MIC_Censoring_Benchmark"
setwd(proj_dir)
fig_dir <- "outputs/figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Tema editorial limpio
theme_pub <- function(base_size = 10.5) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
      strip.background = element_rect(fill = "grey95", color = "grey75"),
      strip.text = element_text(face = "bold", size = base_size),
      axis.title = element_text(face = "bold"),
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = base_size + 1.5),
      plot.subtitle = element_text(color = "grey30", size = base_size - 0.5)
    )
}

method_cols <- c(
  "OLS_nominal"       = "#D55E00",
  "OLS_midpoint"      = "#E69F00",
  "Tobit_bounds"      = "#CC79A7",
  "Interval_Gaussian" = "#0072B2",
  "Interval_Logistic" = "#009E73"
)

method_lbls <- c(
  "OLS_nominal"       = "OLS (nominal)",
  "OLS_midpoint"      = "OLS (midpoint)",
  "Tobit_bounds"      = "Tobit (bounds only)",
  "Interval_Gaussian" = "Interval (Gaussian)",
  "Interval_Logistic" = "Interval (Logistic)"
)

reg_lbls <- c(
  "1_Low_5pct"      = "Low (~3%)",
  "2_Mod_30pct"     = "Moderate (~28%)",
  "3_High_60pct"    = "High (~60%)",
  "4_Extreme_80pct" = "Extreme (~84%)"
)

# ==============================================================================
# FIGURA 1: Módulo A — Sesgo Relativo (%) y Cobertura del IC 95%
# ==============================================================================
cat("\n[1/4] Generando Figura 1 (Módulo A: Sesgo relativo y Cobertura IC 95%)...\n")
a <- fread("outputs/sim/02A_primary_ademp_results.csv")
a_sub <- a[n == 1000 & prev_mut == 0.20 & beta_true %in% c(0.5, 2.0) & method %in% names(method_cols)]
a_sub[, regime_f := factor(regime, levels = names(reg_lbls), labels = reg_lbls)]
a_sub[, beta_f := factor(beta_true, levels = c(0.5, 2.0),
                         labels = c("Borderline effect (true beta = 0.5 log2)",
                                    "Moderate-high effect (true beta = 2.0 log2)"))]
a_sub[, method := factor(method, levels = names(method_cols))]

f1_long <- rbindlist(list(
  a_sub[, .(regime_f, beta_f, method, metric = "A. Relative Bias (%)", val = rel_bias_pct)],
  a_sub[, .(regime_f, beta_f, method, metric = "B. 95% CI Coverage (%)", val = cov95_pct)]
))

ref_lines <- data.table(
  metric = c("A. Relative Bias (%)", "B. 95% CI Coverage (%)"),
  yref   = c(0, 95)
)

p1 <- ggplot(f1_long, aes(x = regime_f, y = val, color = method, group = method)) +
  geom_hline(data = ref_lines, aes(yintercept = yref), linetype = "dashed", color = "grey35", linewidth = 0.55) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.5) +
  facet_grid(metric ~ beta_f, scales = "free_y") +
  scale_color_manual(values = method_cols, labels = method_lbls, name = "Estimator") +
  labs(
    title = "Opposite-Direction Distortion Under Serial Microdilution Censoring (ADEMP Module A)",
    subtitle = "Monte Carlo simulation (n = 1,000, 500 replicates, Normal errors): OLS attenuates while partial Tobit inflates",
    x = "Censoring Regime",
    y = NULL
  ) +
  theme_pub(10) +
  theme(axis.text.x = element_text(angle = 12, hjust = 0.8))

ggsave(file.path(fig_dir, "Fig1_ADEMP_Bias_and_Coverage.png"), p1, width = 10.6, height = 6.6, dpi = 300)
ggsave(file.path(fig_dir, "Fig1_ADEMP_Bias_and_Coverage.pdf"), p1, width = 10.6, height = 6.6)

# ==============================================================================
# FIGURA 2: Módulo B — Robustez frente a errores no normales (Normal, t5, Gamma)
# ==============================================================================
cat("[2/4] Generando Figura 2 (Módulo B: Robustez bajo errores no normales)...\n")
b <- fread("outputs/sim/02B_nonnormal_robustness.csv")
b_sub <- b[beta_true == 2.0 & method %in% c("OLS_nominal", "Tobit_bounds", "Interval_Gaussian", "Interval_Logistic")]
b_sub[, regime_f := factor(regime, levels = names(reg_lbls), labels = c("Low", "Mod", "High", "Extreme"))]
b_sub[, err_f := factor(err_dist, levels = c("Normal", "HeavyTail_t5", "Skewed_Gamma"),
                        labels = c("Normal errors", "Heavy-tailed (t, df = 5)", "Right-skewed (Gamma)"))]
b_sub[, method := factor(method, levels = names(method_cols))]

p2 <- ggplot(b_sub, aes(x = regime_f, y = cov95_pct, color = method, group = method)) +
  geom_hline(yintercept = 95, linetype = "dashed", color = "grey35", linewidth = 0.55) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.6) +
  facet_wrap(~ err_f, ncol = 3) +
  scale_color_manual(values = method_cols, labels = method_lbls, name = "Estimator") +
  scale_y_continuous(limits = c(0, 102)) +
  labs(
    title = "Distributional Robustness of 95% CI Coverage Across Error Families (ADEMP Module B)",
    subtitle = "True beta = 2.0 log2 (n = 500, 500 replicates): Interval Logistic protects coverage under heavy-tailed (t5) errors",
    x = "Censoring Regime",
    y = "95% Confidence Interval Coverage (%)"
  ) +
  theme_pub(10)

ggsave(file.path(fig_dir, "Fig2_Distributional_Robustness_ModuleB.png"), p2, width = 10.8, height = 4.6, dpi = 300)
ggsave(file.path(fig_dir, "Fig2_Distributional_Robustness_ModuleB.pdf"), p2, width = 10.8, height = 4.6)

# ==============================================================================
# FIGURA 3: Módulo C — Epistasis espuria (Error Tipo I cuando beta_int = 0)
# ==============================================================================
cat("[3/4] Generando Figura 3 (Módulo C: Falsos positivos de epistasis)...\n")
cc <- fread("outputs/sim/02C_spurious_interaction_results.csv")
c_sub <- cc[beta_int == 0.0 & method %in% names(method_cols)]
c_sub[, regime_f := factor(regime, levels = names(reg_lbls),
                           labels = c("Low (~11%)", "Moderate (~41%)", "High (~65%)", "Extreme (~85%)"))]
c_sub[, method := factor(method, levels = names(method_cols))]

p3 <- ggplot(c_sub, aes(x = regime_f, y = reject_pct, fill = method)) +
  geom_hline(yintercept = 5, linetype = "dashed", color = "#B2182B", linewidth = 0.65) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70, color = "white", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.0f%%", reject_pct)),
            position = position_dodge(width = 0.78), vjust = -0.35, size = 2.7, fontface = "bold") +
  scale_fill_manual(values = method_cols, labels = method_lbls, name = "Estimator") +
  scale_y_continuous(limits = c(0, 110), expand = c(0, 0)) +
  labs(
    title = "Spurious Mutation x Lineage Epistasis Induced by Asymmetric Censoring (ADEMP Module C)",
    subtitle = "False-positive rate (%) when true interaction = 0 and baseline lineage offset = -1.3 log2 (red dashed line = 5% nominal alpha)",
    x = "Overall Plate Censoring Regime",
    y = "False-Positive Interaction Rate (%)"
  ) +
  theme_pub(10)

ggsave(file.path(fig_dir, "Fig3_Spurious_Epistasis_ModuleC.png"), p3, width = 10.4, height = 5.2, dpi = 300)
ggsave(file.path(fig_dir, "Fig3_Spurious_Epistasis_ModuleC.pdf"), p3, width = 10.4, height = 5.2)

# ==============================================================================
# FIGURA 4: Validación Empírica CRyPTIC (14 fármacos + 25 mutaciones canónicas)
# ==============================================================================
cat("[4/4] Generando Figura 4 (Validación empírica en CRyPTIC)...\n")
prof <- fread("outputs/empirical/03A_cryptic_13drugs_censoring_profile.csv")
emp  <- fread("outputs/empirical/03B_cryptic_empirical_method_comparison.csv")

# Panel A: Perfil de censura izquierda vs derecha en los 14 fármacos
prof_long <- melt(
  prof,
  id.vars = c("DRUG", "pct_total_cens"),
  measure.vars = c("pct_left", "pct_right"),
  variable.name = "side",
  value.name = "pct"
)
prof_long[, DRUG := factor(DRUG, levels = prof[order(pct_total_cens), DRUG])]
prof_long[, side := factor(side, levels = c("pct_left", "pct_right"),
                           labels = c("Left-censored (<= min well)", "Right-censored (> max well)"))]

p4a <- ggplot(prof_long, aes(x = pct, y = DRUG, fill = side)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = c("Left-censored (<= min well)" = "#4575B4",
                               "Right-censored (> max well)" = "#D73027"), name = "Censoring Type") +
  scale_x_continuous(limits = c(0, 98), expand = c(0, 0)) +
  labs(
    title = "A. Empirical Censoring Spectrum Across 13 Validated CRyPTIC Drugs Plus UKMYC5-Only PAS",
    subtitle = "Total censoring spans 2.0% (LZD) to 88.7% (RFB) across standardized UKMYC5/6 microdilution plates",
    x = "Censored Measurements (%)",
    y = "Antibiotic"
  ) +
  theme_pub(10)

ggsave(file.path(fig_dir, "Fig4A_CRyPTIC_14Drugs_Censoring.png"), p4a, width = 8.4, height = 5.2, dpi = 300)
ggsave(file.path(fig_dir, "Fig4A_CRyPTIC_14Drugs_Censoring.pdf"), p4a, width = 8.4, height = 5.2)

# Panel B: Divergencia relativa (%) de OLS y Tobit vs Interval_Gaussian en 25 mutaciones reales
emp_sub <- emp[method %in% c("OLS_nominal", "OLS_midpoint", "Tobit_bounds")]
emp_sub[, method := factor(method, levels = c("OLS_nominal", "OLS_midpoint", "Tobit_bounds"))]

p4b <- ggplot(emp_sub, aes(x = pct_cens_all, y = pct_diff_vs_interval, color = method, shape = DRUG)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.55) +
  geom_smooth(aes(group = method), method = "loess", se = FALSE, linewidth = 0.85, span = 0.9) +
  geom_point(size = 2.6, alpha = 0.9) +
  scale_color_manual(values = method_cols, labels = method_lbls, name = "Estimator vs. Interval (Gaussian)") +
  labs(
    title = "B. Empirical Divergence From Interval-Censored Estimates Across 25 Canonical Mutations",
    subtitle = "Real CRyPTIC data mirror simulation: OLS attenuates up to -45.7%, while partial Tobit inflates borderline INH/RIF effects (+4.8% to +8.2%)",
    x = "Empirical Censoring Rate in Drug-Mutation Subset (%)",
    y = "Relative Deviation vs. Interval-Censored Estimate (%)"
  ) +
  theme_pub(10)

ggsave(file.path(fig_dir, "Fig4B_CRyPTIC_Empirical_Divergence.png"), p4b, width = 9.4, height = 5.4, dpi = 300)
ggsave(file.path(fig_dir, "Fig4B_CRyPTIC_Empirical_Divergence.pdf"), p4b, width = 9.4, height = 5.4)

cat("\nTodas las figuras editoriales guardadas en:", normalizePath(fig_dir), "\n")

# ==============================================================================
# 04_generate_figures.R
# Regenerates all 5 editorial figures (300 DPI PNG + PDF) from unified outputs:
#   - Fig 1: 2-panel Bias (Panel A) + 95% CI Coverage (Panel B)
#   - Fig 2: Distributional robustness across Normal, t5, and Gamma
#   - Fig 3: Spurious Statistical Interactions (collision-free labels, renamed)
#   - Fig 4A: 13 Validated CRyPTIC Drugs Plus UKMYC5-Only PAS
#   - Fig 4B: 100% aligned with Table 4 curated pipeline (35 mutations); LOESS
#             restricted to 30 non-saturated mutations; clean legend icons
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

pal <- c(
  "OLS (nominal)"          = "#D55E00",
  "OLS (midpoint)"         = "#E69F00",
  "Tobit (upper-endpoint)" = "#CC79A7",
  "Interval (Gaussian)"    = "#0072B2",
  "Interval (Logistic)"    = "#009E73"
)

map_method <- function(x) {
  fcase(
    x == "OLS_nominal",        "OLS (nominal)",
    x == "OLS_midpoint",       "OLS (midpoint)",
    x == "Tobit_bounds_upper", "Tobit (upper-endpoint)",
    x == "Interval_Gaussian",  "Interval (Gaussian)",
    x == "Interval_Logistic",  "Interval (Logistic)",
    default = x
  )
}

reg_labels <- c("1_Low"="Low (~3%)", "2_Mod"="Moderate (~28%)", "3_High"="High (~60%)", "4_Extreme"="Extreme (~84%)")

theme_pub <- theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "#F2F2F2", color = "#CCCCCC"),
    strip.text       = element_text(face = "bold", size = 9.5),
    legend.position  = "bottom",
    legend.title     = element_text(face = "bold", size = 9),
    plot.title       = element_text(face = "bold", size = 11),
    plot.subtitle    = element_text(size = 9, color = "#333333")
  )

# ---- FIG 1: Module A 2-Panel (Bias + 95% CI Coverage) ------------------------
a_dt <- fread("outputs/sim/01A_moduleA.csv")[
  n == 1000 & prev_mut == 0.20 & beta_true %in% c(0.5, 2.0) &
  method %in% c("OLS_nominal", "OLS_midpoint", "Tobit_bounds_upper", "Interval_Gaussian")
]
a_dt[, `:=`(
  Method = factor(map_method(method), levels = names(pal)[1:4]),
  Regime = factor(reg_labels[regime], levels = unname(reg_labels)),
  Beta   = factor(paste0("True beta = ", beta_true, " log2"),
                  levels = c("True beta = 0.5 log2", "True beta = 2 log2"))
)]

f1_long <- rbindlist(list(
  a_dt[, .(Regime, Beta, Method, Metric = "A. Relative Bias (%)",   Val = rel_bias_pct)],
  a_dt[, .(Regime, Beta, Method, Metric = "B. 95% CI Coverage (%)", Val = cov95_pct)]
))
f1_long[, Metric := factor(Metric, levels = c("A. Relative Bias (%)", "B. 95% CI Coverage (%)"))]
ref1 <- data.table(
  Metric = factor(c("A. Relative Bias (%)", "B. 95% CI Coverage (%)"),
                  levels = c("A. Relative Bias (%)", "B. 95% CI Coverage (%)")),
  yref   = c(0, 95)
)

p1 <- ggplot(f1_long, aes(x = Regime, y = Val, color = Method, group = Method)) +
  geom_hline(data = ref1, aes(yintercept = yref), linetype = "dashed", color = "grey40") +
  geom_line(linewidth = 0.85) + geom_point(size = 2.1) +
  facet_grid(Metric ~ Beta, scales = "free_y") +
  scale_color_manual(values = pal) +
  labs(title = "Mutation Effect Bias and 95% CI Coverage Across Censoring Regimes (ADEMP Module A)",
       subtitle = "n = 1,000, mutation prevalence 20%, Normal errors (500 replicates)",
       x = "Censoring Regime", y = NULL, color = "Estimator") +
  theme_pub + theme(axis.text.x = element_text(angle = 12, hjust = 0.85))
ggsave("outputs/figures/Fig1_ADEMP_Bias_and_Coverage.png", p1, width = 8.6, height = 6.0, dpi = 300)
ggsave("outputs/figures/Fig1_ADEMP_Bias_and_Coverage.pdf", p1, width = 8.6, height = 6.0)

# ---- FIG 2: Module B (Normal, t5, Gamma; beta=2.0, n=500) --------------------
b_dt <- fread("outputs/sim/01B_moduleB.csv")[method %in% c("OLS_nominal","Tobit_bounds_upper","Interval_Gaussian","Interval_Logistic")]
b_dt[, `:=`(Method = factor(map_method(method), levels = c("OLS (nominal)","Tobit (upper-endpoint)","Interval (Gaussian)","Interval (Logistic)")),
            Regime = factor(reg_labels[regime], levels = unname(reg_labels)),
            ErrFam = factor(fcase(err_dist=="Normal","Normal errors", err_dist=="HeavyTail_t5","Heavy-tailed (t, df = 5)",
                                  err_dist=="Skewed_Gamma","Right-skewed (Gamma)"),
                            levels = c("Normal errors","Heavy-tailed (t, df = 5)","Right-skewed (Gamma)")))]

p2 <- ggplot(b_dt, aes(x = Regime, y = cov95_pct, color = Method, group = Method)) +
  geom_hline(yintercept = 95, linetype = "dashed", color = "grey40") +
  geom_line(linewidth = 0.85) + geom_point(size = 2.1) +
  facet_wrap(~ ErrFam) +
  scale_color_manual(values = pal) +
  scale_y_continuous(limits = c(0, 102)) +
  labs(title = "Distributional Robustness of 95% CI Coverage Across Error Families (ADEMP Module B)",
       subtitle = "True beta = 2.0 log2 (n = 500, 500 replicates)",
       x = "Censoring Regime", y = "95% Confidence Interval Coverage (%)", color = "Estimator") +
  theme_pub + theme(axis.text.x = element_text(angle = 20, hjust = 1))
ggsave("outputs/figures/Fig2_Distributional_Robustness_ModuleB.png", p2, width = 8.8, height = 4.3, dpi = 300)
ggsave("outputs/figures/Fig2_Distributional_Robustness_ModuleB.pdf", p2, width = 8.8, height = 4.3)

# ---- FIG 3: Module C (Spurious Statistical Interactions, beta_int = 0) -------
c_dt <- fread("outputs/sim/02C_moduleC.csv")[beta_int == 0.0]
c_dt[, `:=`(
  Method = factor(map_method(method), levels = names(pal)),
  Regime = factor(fcase(regime=="1_Low","Low (~11%)", regime=="2_Mod","Moderate (~41%)",
                        regime=="3_High","High (~65%)", regime=="4_Extreme","Extreme (~85%)"),
                  levels = c("Low (~11%)","Moderate (~41%)","High (~65%)","Extreme (~85%)")),
  lbl   = ifelse(conv_pct < 95, sprintf("%.0f%%*", fpr_cond_pct), sprintf("%.0f%%", fpr_cond_pct)),
  y_lbl = ifelse(fpr_cond_pct <= 6, 7.5, fpr_cond_pct + 2.5)
)]

p3 <- ggplot(c_dt, aes(x = Regime, y = fpr_cond_pct, fill = Method)) +
  geom_col(position = position_dodge(width = 0.82), width = 0.76) +
  geom_hline(yintercept = 5, linetype = "dashed", color = "#B2182B", linewidth = 0.7) +
  geom_text(aes(y = y_lbl, label = lbl), position = position_dodge(width = 0.82),
            vjust = 0, size = 2.6, fontface = "bold") +
  annotate("text", x = 4.18, y = 19.0, label = "*49.6% conv.\n(248/500 reps)",
           size = 2.7, fontface = "italic", color = "grey25", lineheight = 0.9) +
  scale_fill_manual(values = pal) +
  scale_y_continuous(limits = c(0, 112), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(title = "Spurious Statistical Interactions Induced by Asymmetric Censoring (ADEMP Module C)",
       subtitle = "False-positive rate (%) when true beta_int = 0, delta = -1.3 log2 (red line = 5% alpha)",
       x = "Overall Plate Censoring Regime", y = "False-Positive Interaction Rate (%)", fill = "Estimator") +
  theme_pub
ggsave("outputs/figures/Fig3_Spurious_Interactions_ModuleC.png", p3, width = 8.6, height = 4.6, dpi = 300)
ggsave("outputs/figures/Fig3_Spurious_Interactions_ModuleC.pdf", p3, width = 8.6, height = 4.6)

# ---- FIG 4A: CRyPTIC 14-drug censoring spectrum ------------------------------
p14 <- fread("outputs/empirical/03A_censoring_profile_14drugs.csv")
p14_long <- melt(p14, id.vars = c("DRUG","pct_total"), measure.vars = c("pct_left","pct_right"),
                 variable.name = "Type", value.name = "Pct")
p14_long[, Type := fifelse(Type == "pct_left", "Left-censored (<= min well)", "Right-censored (> max well)")]
p14_long[, DRUG := factor(DRUG, levels = p14[order(pct_total)]$DRUG)]

p4a <- ggplot(p14_long, aes(x = Pct, y = DRUG, fill = Type)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = c("Left-censored (<= min well)"="#4575B4", "Right-censored (> max well)"="#D73027")) +
  labs(title = "A. Empirical Censoring Spectrum Across 13 Validated CRyPTIC Drugs Plus UKMYC5-Only PAS",
       subtitle = "Total censoring spans 2.0% (LZD) to 88.7% (RFB) across standardized UKMYC5/6 plates (all CRyPTIC v1.1.1 isolates)",
       x = "Censored Measurements (%)", y = "Antibiotic", fill = "Censoring Type") +
  theme_pub
ggsave("outputs/figures/Fig4A_CRyPTIC_14Drugs_Censoring.png", p4a, width = 8.0, height = 5.0, dpi = 300)
ggsave("outputs/figures/Fig4A_CRyPTIC_14Drugs_Censoring.pdf", p4a, width = 8.0, height = 5.0)

# ---- FIG 4B: Unified Curated Pipeline (LOESS strictly on non-saturated <=90%) -
f4b <- fread("outputs/empirical/03C_fig4B_mutations.csv")
f4b_long <- melt(f4b, id.vars = c("DRUG","GENE","MUT","cens_sub_pct","is_saturated"),
                 measure.vars = c("dev_OLS_nom_pct","dev_OLS_mid_pct","dev_Tobit_pct"),
                 variable.name = "Est", value.name = "Dev")
f4b_long[, Estimator := factor(fcase(
  Est == "dev_OLS_nom_pct", "OLS (nominal)",
  Est == "dev_OLS_mid_pct", "OLS (midpoint)",
  Est == "dev_Tobit_pct",   "Tobit (upper-endpoint)"
), levels = c("OLS (nominal)","OLS (midpoint)","Tobit (upper-endpoint)"))]

nonsat <- f4b_long[is_saturated == FALSE]
sat    <- f4b_long[is_saturated == TRUE]
min_ols_ns <- min(nonsat[Estimator == "OLS (nominal)"]$Dev, na.rm = TRUE)
max_tob_ns <- max(nonsat[Estimator == "Tobit (upper-endpoint)"]$Dev, na.rm = TRUE)

p4b <- ggplot(nonsat, aes(x = cens_sub_pct, y = Dev, color = Estimator)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  geom_point(aes(shape = DRUG), size = 2.4, alpha = 0.85) +
  geom_smooth(se = FALSE, method = "loess", span = 0.85, linewidth = 0.9) +
  geom_point(data = sat, aes(x = cens_sub_pct, y = Dev, color = Estimator),
             shape = 1, size = 3.0, stroke = 1.0, show.legend = FALSE) +
  scale_color_manual(values = pal) +
  labs(
    title = "B. Empirical Deviation From Interval_Gaussian Across Curated CRyPTIC Mutations",
    subtitle = sprintf("Non-saturated mutations (filled, LOESS): OLS down to %.1f%%, Tobit up to +%.1f%%; >90%% saturated rpoB shown as open circles",
                       min_ols_ns, max_tob_ns),
    x = "Empirical Subset Censoring Rate (%)", y = "Relative Deviation vs. Interval_Gaussian (%)",
    color = "Estimator", shape = "Drug"
  ) +
  theme_pub
ggsave("outputs/figures/Fig4B_CRyPTIC_Empirical_Divergence.png", p4b, width = 8.4, height = 5.0, dpi = 300)
ggsave("outputs/figures/Fig4B_CRyPTIC_Empirical_Divergence.pdf", p4b, width = 8.4, height = 5.0)

cat("All 5 editorial figures regenerated cleanly in outputs/figures/.\n")

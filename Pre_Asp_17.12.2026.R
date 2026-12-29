# This code was written by Maruf Raihan (PhD, NICHE, Ulster University) for free amino acid
# standard calibration using 1/x weighted linear regression (ICH M10, 2022; Almeida et al., 2002).

# ==============================================================================
# LC-HRMS (ORBITRAP) QUANTIFICATION & FULL BACK-CALCULATION SCRIPT
# Analyte: Aspartic Acid (1/x Weighted, 0.125–16 ug/mL range)
# Preps: Neat Extract (45 ug from 1 mg/mL) & INFOGEST MCX SPE (5625 ug from 125 mg/mL)
# ==============================================================================

library(ggplot2)
library(ggrepel)

# ------------------------------------------------------------------------------
# STEP 1: ENTER CALIBRATION STANDARDS (0.125 to 16 ug/mL)
# ------------------------------------------------------------------------------
cal <- data.frame(
  Conc_ug_mL = c(0.125, 0.5, 2, 8, 16),
  Peak_Area  = c(4.89E+06, 1.08E+07, 1.31E+07, 1.52E+07, 2.10E+07)
)

# ------------------------------------------------------------------------------
# STEP 2: FIT 1/x WEIGHTED LINEAR REGRESSION (Y = mX + b)
# ------------------------------------------------------------------------------
fit <- lm(Peak_Area ~ Conc_ug_mL, data = cal, weights = 1 / Conc_ug_mL)

b  <- coef(fit)[["(Intercept)"]]  # Y-intercept
m  <- coef(fit)[["Conc_ug_mL"]]   # Slope
r2 <- summary(fit)$r.squared      # Weighted R-squared

cat("=== ASPARTIC ACID CALIBRATION SUMMARY (1/x WEIGHTED, 0.125–16 ug/mL) ===\n")
cat(sprintf("Equation: Y = %.2f * X + %.2f | Weighted R² = %.4f\n\n", m, b, r2))

# ------------------------------------------------------------------------------
# STEP 3: ENTER SAMPLES & RUN FULL BACK-CALCULATION TO mg/g
# Wet-lab dilution protocol:
#   50 uL stock -> diluted to 1.0 mL -> 900 uL dried -> reconstituted in 1.0 mL vial
# ------------------------------------------------------------------------------
reconst_vol_mL   <- 1.0    # Final autosampler vial volume (1 mL)
evap_transfer_mL <- 0.900  # Volume transferred for dry-down (900 uL)
diluted_total_mL <- 1.0    # Intermediate diluted volume (1 mL)
stock_aliquot_mL <- 0.050  # Aliquot taken from starting stock (50 uL)

samples <- data.frame(
  Sample_ID        = c("Duckweed_Neat", "Duckweed-Water", "Duckweed-Banana", "Duckweed-Bread"),
  Stock_Conc_mg_mL = c(1, 125, 125, 125),
  Peak_Area        = c(4.17E+06, 1.36E+07, 7.58E+06, 8.86E+06)
)

samples$Vial_ug_mL          <- (samples$Peak_Area - b) / m
samples$Mass_in_Vial_ug     <- samples$Vial_ug_mL * reconst_vol_mL
samples$Mass_in_Diluted_ug  <- samples$Mass_in_Vial_ug * (diluted_total_mL / evap_transfer_mL)
samples$Stock_Analyte_ug_mL <- samples$Mass_in_Diluted_ug / stock_aliquot_mL
samples$Final_mg_g          <- samples$Stock_Analyte_ug_mL / samples$Stock_Conc_mg_mL

# Flag samples below lowest standard (0.125 ug/mL) as < LOQ
lloq_ug_mL <- min(cal$Conc_ug_mL)
samples$Reportable_Result <- ifelse(
  samples$Vial_ug_mL < lloq_ug_mL,
  "< LOQ",
  sprintf("%.3f mg/g", samples$Final_mg_g)
)

# Calculate equivalent prep mass in vial (45 ug or 5625 ug) and prepare plot coordinates/labels
samples$Equiv_Prep_ug <- stock_aliquot_mL * samples$Stock_Conc_mg_mL * 1000 * (evap_transfer_mL / diluted_total_mL)
samples$Plot_X <- ifelse(samples$Vial_ug_mL < lloq_ug_mL, 0, samples$Vial_ug_mL)
samples$Plot_Label <- ifelse(
  samples$Vial_ug_mL < lloq_ug_mL,
  sprintf("%s (%g µg) [< LOQ]", samples$Sample_ID, samples$Equiv_Prep_ug),
  sprintf("%s (%g µg)", samples$Sample_ID, samples$Equiv_Prep_ug)
)

cat("=== ASPARTIC ACID FINAL BACK-CALCULATED RESULTS ===\n")
print(samples[, c("Sample_ID", "Stock_Conc_mg_mL", "Equiv_Prep_ug", "Peak_Area", "Vial_ug_mL", "Reportable_Result")],
      row.names = FALSE)

# ------------------------------------------------------------------------------
# STEP 4: CALIBRATION PLOT SHOWING BOTH QUANTIFIED SAMPLES & < LOQ EXTRACT
# ------------------------------------------------------------------------------
eq_label <- sprintf("y = %.2e x + %.2e\nR² = %.4f (1/x weighted)", m, b, r2)

quant_samples <- subset(samples, Vial_ug_mL >= lloq_ug_mL)
loq_samples   <- subset(samples, Vial_ug_mL < lloq_ug_mL)

p <- ggplot(cal, aes(x = Conc_ug_mL, y = Peak_Area)) +
  # Calibration standards (blue circles)
  geom_point(color = "#1b4f72", size = 2.5) +
  # 1/x weighted regression line
  geom_smooth(method = "lm", formula = y ~ x, aes(weight = 1 / Conc_ug_mL),
              se = FALSE, color = "#1b4f72", linetype = "dotted", linewidth = 1.1) +
  # Subtle vertical dashed line marking the LLOQ threshold (0.125 ug/mL)
  geom_vline(xintercept = lloq_ug_mL, linetype = "dashed", color = "grey70", linewidth = 0.5) +
  # Quantified sample peak areas plotted on curve (red diamonds)
  geom_point(data = quant_samples, aes(x = Plot_X, y = Peak_Area),
             color = "#d9534f", shape = 18, size = 3.5) +
  # < LOQ extract sample (grey triangle pinned at x = 0, y = measured Peak_Area)
  geom_point(data = loq_samples, aes(x = Plot_X, y = Peak_Area),
             color = "#555555", fill = "#cccccc", shape = 24, size = 3.2) +
  # Non-overlapping labels for all samples
  geom_text_repel(
    data = samples,
    aes(x = Plot_X, y = Peak_Area, label = Plot_Label,
        color = ifelse(Vial_ug_mL < lloq_ug_mL, "#444444", "#a94442")),
    size = 2.6,
    fontface = "bold",
    box.padding = 0.5,
    point.padding = 0.4,
    min.segment.length = 0,
    segment.size = 0.6,
    nudge_x = 3.2,
    nudge_y = ifelse(samples$Vial_ug_mL < lloq_ug_mL, -1.2e6, -1.5e6),
    direction = "y",
    hjust = 0,
    max.overlaps = Inf
  ) +
  scale_color_identity() +
  # Equation & R² in top-left corner
  annotate("text", x = 0.2, y = Inf, label = eq_label,
           hjust = 0, vjust = 1.2, size = 3, fontface = "bold") +
  scale_y_continuous(labels = scales::scientific, expand = expansion(mult = c(0.12, 0.15))) +
  scale_x_continuous(limits = c(-0.3, 18.5)) +
  labs(
    title = "Aspartic Acid Calibration & Sample Quantification",
    subtitle = "Blue circles = Standards (0.125–16 µg/mL) | Red diamonds = Quantified | Grey triangle = < LOQ",
    x = "Concentration (µg/mL)",
    y = "Peak Area"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 7, hjust = 0.5),
    axis.title.x = element_text(hjust = 0.5, face = "bold"),
    axis.title.y = element_text(hjust = 0.5, face = "bold")
  )

print(p)

# Export high-resolution files
ggsave("Aspartic_Acid_Calibration_600dpi.png", plot = p, width = 7, height = 5, units = "in", dpi = 600, bg = "white")
ggsave("Aspartic_Acid_Calibration.pdf", plot = p, width = 7, height = 5, units = "in", device = cairo_pdf)

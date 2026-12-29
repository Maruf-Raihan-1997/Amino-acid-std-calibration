# This code was written by Maruf Raihan (PhD, NICHE, Ulster University) for free amino acid
# standard calibration using 1/x^2 weighted linear regression (ICH M10, 2022; Almeida et al., 2002).

# ==============================================================================
# LC-HRMS (ORBITRAP) QUANTIFICATION & FULL BACK-CALCULATION SCRIPT
# Analyte: Glutamic Acid
# Preps: Neat Extract (45 ug from 1 mg/mL) & INFOGEST MCX SPE (5625 ug from 125 mg/mL)
# ==============================================================================

library(ggplot2)
library(ggrepel)

# ------------------------------------------------------------------------------
# STEP 1: ENTER CALIBRATION STANDARDS (0.125 to 16 ug/mL; 32 excluded)
# ------------------------------------------------------------------------------
cal <- data.frame(
  Conc_ug_mL = c(0.125, 0.5, 2, 8, 16),
  Peak_Area  = c(6.96E+05, 2.64E+06, 1.29E+07, 4.10E+07, 7.53E+07)
)

# ------------------------------------------------------------------------------
# STEP 2: FIT 1/x^2 WEIGHTED LINEAR REGRESSION (Y = mX + b)
# ------------------------------------------------------------------------------
fit <- lm(Peak_Area ~ Conc_ug_mL, data = cal, weights = 1 / Conc_ug_mL^2)

b  <- coef(fit)[["(Intercept)"]]  # Y-intercept
m  <- coef(fit)[["Conc_ug_mL"]]   # Slope
r2 <- summary(fit)$r.squared      # Weighted R-squared

cat("=== CALIBRATION CURVE SUMMARY ===\n")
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
  Sample_ID        = c("Duckweed_extract", "Duckweed-Water", "Duckweed-Banana", "Duckweed-Bread"),
  Stock_Conc_mg_mL = c(1, 125, 125, 125),
  Peak_Area        = c(240600, 30265000, 30860000, 27330000)
)

samples$Vial_ug_mL          <- (samples$Peak_Area - b) / m
samples$Mass_in_Vial_ug     <- samples$Vial_ug_mL * reconst_vol_mL
samples$Mass_in_Diluted_ug  <- samples$Mass_in_Vial_ug * (diluted_total_mL / evap_transfer_mL)
samples$Stock_Analyte_ug_mL <- samples$Mass_in_Diluted_ug / stock_aliquot_mL
samples$Final_mg_g          <- samples$Stock_Analyte_ug_mL / samples$Stock_Conc_mg_mL

# Calculate equivalent prep mass in vial (45 ug or 5625 ug) and format clean label
samples$Equiv_Prep_ug <- stock_aliquot_mL * samples$Stock_Conc_mg_mL * 1000 * (evap_transfer_mL / diluted_total_mL)
samples$Plot_Label    <- sprintf("%s (%g µg)", samples$Sample_ID, samples$Equiv_Prep_ug)

cat("=== FINAL BACK-CALCULATED RESULTS ===\n")
print(samples[, c("Sample_ID", "Stock_Conc_mg_mL", "Equiv_Prep_ug", "Peak_Area", "Vial_ug_mL", "Final_mg_g")],
      row.names = FALSE)

# ------------------------------------------------------------------------------
# STEP 4: CALIBRATION PLOT WITH CENTERED AXIS TITLES & SAMPLE LABELS
# ------------------------------------------------------------------------------
eq_label <- sprintf("y = %.2e x + %.2e\nR² = %.4f (1/x² weighted)", m, b, r2)

p <- ggplot(cal, aes(x = Conc_ug_mL, y = Peak_Area)) +
  # Calibration standards (blue circles)
  geom_point(color = "#1b4f72", size = 2.5) +
  # 1/x^2 weighted regression line
  geom_smooth(method = "lm", formula = y ~ x, aes(weight = 1 / Conc_ug_mL^2),
              se = FALSE, color = "#1b4f72", linetype = "dotted", linewidth = 1.1) +
  # Sample peak areas plotted on curve (red diamonds)
  geom_point(data = samples, aes(x = Vial_ug_mL, y = Peak_Area),
             color = "#d9534f", shape = 18, size = 3.5) +
  # Clean non-overlapping labels: Sample Name (Mass µg)
  geom_text_repel(
    data = samples,
    aes(x = Vial_ug_mL, y = Peak_Area, label = Plot_Label),
    color = "#a94442",
    size = 2.4,
    fontface = "bold",
    box.padding = 0.6,
    point.padding = 0.4,
    min.segment.length = 0,
    segment.color = "#a94442",
    segment.size = 0.4,
    nudge_x = 3,
    nudge_y = 3,
    direction = "both",
    max.overlaps = Inf
  ) +
  # Equation & R² in top-left corner
  annotate("text", x = 0.2, y = Inf, label = eq_label,
           hjust = 0, vjust = 1.2, size = 3, fontface = "bold") +
  scale_y_continuous(labels = scales::scientific, expand = expansion(mult = c(0.05, 0.12))) +
  scale_x_continuous(limits = c(0, 18.5)) +
  labs(
    title = "Glutamic Acid Calibration & Sample Quantification",
    subtitle = "Blue circles = Standards (0.125–16 µg/mL) | Red diamonds = Samples",
    x = "Concentration (µg/mL)",
    y = "Peak Area"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(size = 10,face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 7,hjust = 0.5),
    axis.title.x = element_text(hjust = 0.5, face = "bold"),
    axis.title.y = element_text(hjust = 0.5, face = "bold")
  )

print(p)

ggsave(
  filename = "Glutamic_Acid_Calibration_600dpi.png",
  plot = p,
  width = 7,
  height = 5,
  units = "in",
  dpi = 600,
  bg = "white"
)







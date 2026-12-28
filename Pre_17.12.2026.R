#This Code is made by Maruf Raihan (PhD,NICHE,Ulster)for free amino acid std calibration by 1/x-sq weighted

#Quantification was performed using weighted linear regression (\(1/x^2\))" according ICH M10 (2022)

#At the moment of this work, Thermo software was not avaialble (TraceFinder, Xcalibur Quan Browser, FreeStyle, or Compound Discoverer) for integrating Orbitrap peaks
#However, R studio offers an excellent option for effortless mathematical calculation of slope and intercept for 
#Weighted linear regression (\(1/x^2\)) using the lm function following Almeida et al. (2002)


# ==============================================================================
# LC-HRMS (ORBITRAP) QUANTIFICATION & FULL BACK-CALCULATION SCRIPT
# Analyte: Glutamic Acid
# Preps: Neat Extract (45 ug from 1 mg/mL) & INFOGEST MCX SPE (5625 ug from 125 mg/mL)
# ==============================================================================

library(ggplot2)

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
# STEP 3: ENTER SAMPLES & STARTING STOCK CONCENTRATIONS (mg/mL)
# Wet-lab dilution protocol applied to all stocks:
#   50 uL (0.050 mL) stock -> diluted to 1.0 mL -> 900 uL (0.900 mL) dried -> 1.0 mL vial
#   - From 1 mg/mL stock:   50 uL * 1 mg/mL * 0.90   = 45 ug in final vial
#   - From 125 mg/mL stock: 50 uL * 125 mg/mL * 0.90 = 5625 ug in final vial
# ------------------------------------------------------------------------------
reconst_vol_mL   <- 1.0    # Final autosampler vial volume (1 mL)
evap_transfer_mL <- 0.900  # Volume transferred for dry-down (900 uL)
diluted_total_mL <- 1.0    # Intermediate diluted volume (1 mL)
stock_aliquot_mL <- 0.050  # Aliquot taken from starting stock (50 uL)

samples <- data.frame(
  Sample_ID        = c("Duckweed_Neat", "Duckweed-Water", "Duckweed-Banana", "Duckweed-Bread"),
  Stock_Conc_mg_mL = c(1, 125, 125, 125),
  Peak_Area        = c(1482133.33333333, 3.21E+07, 4.20E+07, 3.08E+07)
)

# 3a. Analyte concentration in the 1 mL autosampler vial (ug/mL)
samples$Vial_ug_mL <- (samples$Peak_Area - b) / m

# 3b. Total mass of Glutamic acid in the 1 mL vial (ug)
samples$Mass_in_Vial_ug <- samples$Vial_ug_mL * reconst_vol_mL

# 3c. Correct for 900 uL / 1000 uL evaporation transfer (ug in diluted tube)
samples$Mass_in_Diluted_ug <- samples$Mass_in_Vial_ug * (diluted_total_mL / evap_transfer_mL)

# 3d. Divide by 50 uL (0.050 mL) aliquot to get analyte conc. in starting stock (ug/mL)
samples$Stock_Analyte_ug_mL <- samples$Mass_in_Diluted_ug / stock_aliquot_mL

# 3e. Divide by starting stock concentration (1 or 125 mg/mL) to get final mg/g
samples$Final_mg_g <- samples$Stock_Analyte_ug_mL / samples$Stock_Conc_mg_mL

# Record equivalent prep mass in vial (45 ug or 5625 ug) for clean plot labels
samples$Equiv_Prep_ug <- stock_aliquot_mL * samples$Stock_Conc_mg_mL * 1000 * (evap_transfer_mL / diluted_total_mL)
samples$Plot_Label    <- sprintf("%s (%g µg)\n%.2f mg/g",
                                 samples$Sample_ID, samples$Equiv_Prep_ug, samples$Final_mg_g)

cat("=== FINAL BACK-CALCULATED RESULTS ===\n")
print(samples[, c("Sample_ID", "Stock_Conc_mg_mL", "Equiv_Prep_ug", "Vial_ug_mL", "Final_mg_g")],
      row.names = FALSE)

# ------------------------------------------------------------------------------
# STEP 4: PUBLICATION-READY CALIBRATION PLOT
# ------------------------------------------------------------------------------
eq_label <- sprintf("y = %.2e x + %.2e\nR² = %.4f (1/x² weighted)", m, b, r2)

p <- ggplot(cal, aes(x = Conc_ug_mL, y = Peak_Area)) +
  geom_point(color = "#1b4f72", size = 3.5) +
  geom_smooth(method = "lm", formula = y ~ x, aes(weight = 1 / Conc_ug_mL^2),
              se = FALSE, color = "#1b4f72", linetype = "dotted", linewidth = 1.1) +
  geom_point(data = samples, aes(x = Vial_ug_mL, y = Peak_Area),
             color = "#d9534f", shape = 18, size = 4.5) +
  geom_text(data = samples, aes(x = Vial_ug_mL, y = Peak_Area, label = Plot_Label),
            hjust = -0.1, vjust = 0.4, color = "#a94442", size = 3.2, fontface = "bold") +
  annotate("text", x = Inf, y = Inf, label = eq_label,
           hjust = 1.05, vjust = 1.2, size = 4, fontface = "bold") +
  scale_y_continuous(labels = scales::scientific) +
  scale_x_continuous(limits = c(0, 18.5)) +
  labs(
    title = "Glutamic Acid Calibration & Sample Quantification",
    subtitle = "Blue circles = Standards (0.125–16 µg/mL) | Red diamonds = Samples (45 µg & 5625 µg preps)",
    x = "Concentration in Vial (µg/mL)",
    y = "Peak Area"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

print(p)

# ggsave("Glutamic_Acid_Full_BackCalc.png", plot = p, width = 8, height = 5.5, dpi = 300)


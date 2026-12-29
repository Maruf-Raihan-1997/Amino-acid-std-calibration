# ------------------------------------------------------------------------------
# STEP 4: CALIBRATION PLOT SHOWING BOTH QUANTIFIED SAMPLES & < LOQ EXTRACT
# ------------------------------------------------------------------------------
eq_label <- sprintf("y = %.2e x + %.2e\nR² = %.4f (1/x weighted)", m, b, r2)

# Prepare plotting coordinates:
# Quantified samples plot at their calculated Vial_ug_mL; < LOQ samples plot at x = 0
samples$Plot_X <- ifelse(samples$Vial_ug_mL < lloq_ug_mL, 0, samples$Vial_ug_mL)
samples$Plot_Label <- ifelse(
  samples$Vial_ug_mL < lloq_ug_mL,
  sprintf("%s (%g µg) [< LOQ]", samples$Sample_ID, samples$Equiv_Prep_ug),
  sprintf("%s (%g µg)", samples$Sample_ID, samples$Equiv_Prep_ug)
)

quant_samples <- subset(samples, Vial_ug_mL >= lloq_ug_mL)
loq_samples   <- subset(samples, Vial_ug_mL < lloq_ug_mL)

p <- ggplot(cal, aes(x = Conc_ug_mL, y = Peak_Area)) +
  # Calibration standards (blue circles)
  geom_point(color = "#1b4f72", size = 2.5) +
  # 1/x weighted regression line
  geom_smooth(method = "lm", formula = y ~ x, aes(weight = 1 / Conc_ug_mL),
              se = FALSE, color = "#1b4f72", linetype = "dotted", linewidth = 1.1) +
  # Subtle vertical reference line at LLOQ (0.125 ug/mL)
  geom_vline(xintercept = lloq_ug_mL, linetype = "dashed", color = "grey70", linewidth = 0.5) +
  # Quantified INFOGEST samples (red diamonds)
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
    nudge_x = 3.5,
    nudge_y = ifelse(samples$Vial_ug_mL < lloq_ug_mL, 4.0e6, -6.0e6),
    direction = "y",
    hjust = 0,
    max.overlaps = Inf
  ) +
  scale_color_identity() +
  # Equation & R² in top-left corner
  annotate("text", x = 0.5, y = Inf, label = eq_label,
           hjust = 0, vjust = 1.2, size = 3, fontface = "bold") +
  scale_y_continuous(labels = scales::scientific, expand = expansion(mult = c(0.05, 0.15))) +
  scale_x_continuous(limits = c(-0.5, 36)) +
  labs(
    title = "Leucine Calibration & Sample Quantification",
    subtitle = "Blue circles = Standards (0.125–32 µg/mL) | Red diamonds = Quantified | Grey triangle = < LOQ",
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
ggsave("Leucine_Calibration_32_600dpi.png", plot = p, width = 7, height = 5, units = "in", dpi = 600, bg = "white")
ggsave("Leucine_Calibration_32.pdf", plot = p, width = 7, height = 5, units = "in", device = cairo_pdf)

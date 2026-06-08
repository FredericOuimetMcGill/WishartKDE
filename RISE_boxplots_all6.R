library(ggplot2)
library(dplyr)
# install.packages("ggh4x") # run once if you don't have it
library(ggh4x)

## Hyperparameter to scale text sizes
text_scale <- 1.5

raw_file <- "raw_ISE_dep.csv"   # adjust path if needed
dat <- read.csv(raw_file, stringsAsFactors = FALSE)

## --- Transform ISE -> RISE = sqrt(ISE / 1e6) --------------------------
dat <- dat %>%
  filter(is.finite(ISE), ISE > 0) %>%
  mutate(
    RISE = sqrt(ISE / 1e6),
    kernel_short = ifelse(kernel == "smlnorm", "LG", ifelse(kernel == "smnorm", "G", "W")),
    method = factor(
      paste(kernel_short, criterion, sep = "_"),
      levels = c("W_lscv", "W_lcv", "LG_lscv", "LG_lcv", "G_lscv", "G_lcv")
    ),
    Mmod_f = factor(Mmod, levels = 1:3, labels = paste0("M", 1:3)),
    Smod_f = factor(Smod, levels = 1:3, labels = paste0("Sigma[", 1:3, "]")),
    nobs_f = factor(nobs, levels = sort(unique(nobs)))
  )

## --- Grouped colour palette for the 6 methods ------------------------
method_cols <- c(
  "W_lscv"  = "#0072B2", # blue
  "W_lcv"   = "#009E73", # bluish green
  "LG_lscv" = "#6A3D9A", # purple
  "LG_lcv"  = "#CC6677", # muted red
  "G_lscv"  = "#E69F00", # orange
  "G_lcv"   = "#B79F00"  # golden yellow
)

## (1) labels with lscv / lcv as subscripts -----------------------------
method_labels <- c(
  expression(W[lscv]),
  expression(W[lcv]),
  expression(LG[lscv]),
  expression(LG[lcv]),
  expression(G[lscv]),
  expression(G[lcv])
)

## --- Alpha for sample sizes -------------------------------------------
n_levels <- levels(dat$nobs_f)
n_sizes  <- length(n_levels)

# smallest n = opaque (alpha = 1), largest n = pretty pale
alpha_vals <- seq(1.0, 0.15, length.out = n_sizes)
names(alpha_vals) <- n_levels

# greys for sample-size legend outlines (100 = black, larger n = lighter grey)
if (n_sizes > 1) {
  grey_vals <- c(
    "#000000",
    gray.colors(n_sizes - 1, start = 0.3, end = 0.5)
  )
} else {
  grey_vals <- "#000000"
}
names(grey_vals) <- n_levels

## (3) row-wise upper bounds based on whiskers (not outliers) ----------

whisker_by_row <- dat %>%
  group_by(Mmod_f, Smod_f, method, nobs_f) %>%
  summarise(
    Q1 = quantile(RISE, 0.25, na.rm = TRUE),
    Q3 = quantile(RISE, 0.75, na.rm = TRUE),
    IQR = Q3 - Q1,
    upper_whisker = max(RISE[RISE <= Q3 + 1.5 * IQR], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(Mmod_f) %>%
  summarise(
    row_upper = max(upper_whisker, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(row_upper = row_upper * 1.02)  # tiny headroom above top whisker

ylim_M1 <- c(0, whisker_by_row$row_upper[whisker_by_row$Mmod_f == "M1"])
ylim_M2 <- c(0, whisker_by_row$row_upper[whisker_by_row$Mmod_f == "M2"])
ylim_M3 <- c(0, whisker_by_row$row_upper[whisker_by_row$Mmod_f == "M3"])

## --- Plot -------------------------------------------------------------
p_RISE <- ggplot(
  dat,
  aes(
    x     = method,
    y     = RISE,
    fill  = method,                # 6 methods -> 6 colours inside
    alpha = nobs_f,                # sample size -> transparency (fill + outline)
    group = interaction(method, nobs_f)
  )
) +
  geom_boxplot(
    position      = position_dodge(width = 0.7),
    width         = 0.6,
    colour        = "black",        # always black outline (fades via alpha)
    size          = 0.3,
    outlier.shape = NA              # (3) remove outliers: only box + whiskers
  ) +
  facet_grid(
    Mmod_f ~ Smod_f,
    labeller = label_parsed,
    scales   = "free_y"
  ) +
  # x-axis labels with subscripts
  scale_x_discrete(labels = method_labels) +
  # coloured method legend, with subscripts
  scale_fill_manual(
    name   = "Method",
    values = method_cols,
    labels = method_labels
  ) +
  scale_alpha_manual(
    name   = "Sample size",
    values = alpha_vals
  ) +
  # we don't map colour to a scale (constant black in geom), so no colour legend
  labs(
    x     = NULL,
    y     = "RISE",
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.02, 0.06))   # small margin above/below data
  ) +
  theme_bw(base_size = 11) +
  theme(
    aspect.ratio     = 5/4,   
    strip.background = element_rect(colour = "black", fill = "grey95"),
    strip.text       = element_text(
      face = "bold",
      size = 11 * text_scale
    ),
    axis.text.x      = element_text(
      angle  = 0,
      hjust  = 0.5,
      vjust  = 0.5,
      colour = "black",
      size   = 11 * text_scale
    ),
    axis.text.y      = element_text(
      colour = "black",
      size   = 11 * text_scale
    ),
    axis.title.y     = element_blank(),
    legend.position  = "bottom",
    legend.box       = "vertical",
    legend.title     = element_text(
      face = "bold",
      size = 11 * text_scale
    ),
    legend.text      = element_text(
      size = 11 * text_scale
    ),
    ## (2) bring the Sample size legend closer to the Method legend
    legend.spacing.y  = grid::unit(0.2, "lines"),
    plot.margin       = margin(t = 3, r = 0.1, b = 3, l = 0.1, unit = "mm"),
    legend.margin     = margin(t = 0, r = 0, b = 2, l = 0, unit = "mm"),
    legend.box.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "mm")
  ) +
  guides(
    # coloured method legend: solid colours with no transparency
    fill = guide_legend(
      order = 1,
      nrow = 1,
      byrow = TRUE,
      override.aes = list(alpha = 1)
    ),
    # sample-size legend: white boxes with black/grey outlines, alpha still mapped
    alpha = guide_legend(
      order = 2,
      override.aes = list(
        fill   = "white",
        colour = grey_vals
      )
    )
  ) +
  ## (3) per-row y-limits just above the max whisker on that row
  ggh4x::facetted_pos_scales(
    y = list(
      Mmod_f == "M1" ~ scale_y_continuous(
        limits = ylim_M1,
        expand = expansion(mult = c(0.02, 0.06))
      ),
      Mmod_f == "M2" ~ scale_y_continuous(
        limits = ylim_M2,
        expand = expansion(mult = c(0.02, 0.06))
      ),
      Mmod_f == "M3" ~ scale_y_continuous(
        limits = ylim_M3,
        expand = expansion(mult = c(0.02, 0.06))
      )
    )
  )

## --- Save -------------------------------------------------------------
ggsave(
  filename = "RISE_boxplots.png",
  plot     = p_RISE,
  width    = 12,            # any width you like
  height   = 12 * 4/3,      # for panel ratio 4/3
  dpi      = 300
)

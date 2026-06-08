setwd(this.path::here())
library(ggplot2)
library(patchwork)
library(ksm)
printPlot <- TRUE
if (printPlot) {
  dir.create("fig", showWarnings = FALSE)
}
ggplot2::set_theme(theme_classic())
update_theme(
  panel.background = element_rect(fill = "white", color = NA),
  panel.grid.major = element_line(color = "gray80", linewidth = 0.3),
  panel.grid.minor = element_line(
    color = "gray90",
    linetype = "dotted",
    linewidth = 0.2
  ),
  legend.position = "bottom",
  legend.text = element_text(size = 11),
  legend.key.size = unit(2, "lines"),
  # legend.background = element_rect(fill = "white", color = NA),
  axis.title = element_text(size = 13),
  axis.text = element_text(size = 12, color = "black"),
  axis.ticks = element_blank()
)

## DATA ANALYSIS
# Load data on realized variance
data(realvar, package = "ksm")
rvar <- data.frame(
  date = as.Date(dimnames(realvar)$date),
  rvarAMZN = realvar[1, 1, ],
  rvarSPY = realvar[2, 2, ],
  rcov = realvar[1, 2, ]
)


# Exploratory data analysis plots
g_vcov <- ggplot(
  rvar |>
    tidyr::pivot_longer(
      cols = c("rvarAMZN", "rcov", "rvarSPY"),
      names_to = "component",
      values_to = "value"
    ) |>
    dplyr::filter(component != "rcov") |>
    dplyr::mutate(
      component = relevel(
        factor(
          component,
          levels = c("rvarAMZN", "rvarSPY"),
          labels = c("var(AMZN)", "var(SPY)")
        ),
        ref = "var(AMZN)"
      )
    ),
  aes(x = date, y = value, color = component)
) +
  geom_line() +
  scale_color_viridis_d(option = "D") +
  scale_y_continuous(
    transform = "log10",
    labels = scales::label_log()
  ) +
  labs(
    x = "date",
    y = "",
    color = NULL
  ) #+
#theme(legend.position = "inside",
#      legend.position.inside = c(0.1,0.9),legend.box.background = NULL)

rvar$rcor <- apply(realvar, 3, function(x) {
  x[1, 2] / sqrt(x[1, 1] * x[2, 2])
})
rvar$determinant <- apply(realvar, 3, function(x) {
  x[1, 1] * x[2, 2] - x[1, 2]^2
})
eigenvalues <- t(apply(realvar, 3, function(x) {
  eigen(x)$values
}))
rvar$eigen_1 <- eigenvalues[, 1]
rvar$eigen_2 <- eigenvalues[, 2]

g_det <- ggplot(
  data = rvar,
  mapping = aes(x = date, y = log(determinant))
) +
  geom_line() +
  scale_y_continuous(
    labels = scales::label_number(
      drop0trailing = TRUE,
      style_negative = "minus"
    )
  )

g_cor <- ggplot(
  data = rvar,
  mapping = aes(x = date, y = rcor)
) +
  geom_line() +
  scale_y_continuous(
    limits = c(0, 1),
    labels = scales::label_number(
      style_negative = "minus",
      drop0trailing = TRUE
    )
  ) +
  labs(y = "realized correlation")
g_eigen <- ggplot(
  data = rvar |>
    tidyr::pivot_longer(
      cols = tidyr::starts_with("eigen"),
      names_to = "eigenvalues",
      values_to = "values",
      names_prefix = "eigen_"
    ),
  mapping = aes(x = date, y = values, col = eigenvalues)
) +
  geom_line() +
  scale_color_viridis_d() +
  scale_y_continuous(
    transform = "log10",
    labels = scales::trans_format('log10', scales::math_format(10^.x))
  ) +
  labs(y = "eigenvalues (log scale)", color = "") +
  theme(legend.position = "none")

g_eigen + g_det
if (printPlot) {
  ggsave(
    filename = "fig/rvar_eigen_det.pdf",
    width = 10,
    height = 5
  )
}
g_vcov + g_cor
if (printPlot) {
  ggsave(
    filename = "fig/rvar_vcov_cor.pdf",
    width = 10,
    height = 5
  )
}
# Find the optimal bandwidth with h-step cross validation
h <- ceiling(nrow(rvar)^0.25)

bopt_Wishart <- ksm::bandwidth_optim(
  x = realvar,
  criterion = "lscv",
  kernel = "Wishart",
  h = h
)
bopt_logGauss <- ksm::bandwidth_optim(
  x = realvar,
  criterion = "lscv",
  kernel = "smlnorm",
  h = h
)

# Plot sequence
b_seq <- seq(0.005, to = 0.05, length.out = 101)
lscv_crit <- sapply(b_seq, function(b) {
  lscv_kern_Wishart(realvar, b, h = h)
})

g_band <- ggplot(
  data = data.frame(
    x = b_seq,
    y = log(-exp(lscv_crit[1, ]) + exp(lscv_crit[2, ]))
  ),
  mapping = aes(x = x, y = y)
) +
  geom_line() +
  geom_vline(xintercept = bopt_Wishart, linetype = "dashed") +
  labs(
    y = "log of least square cross validation",
    x = "bandwidth (lag h=4)"
  )


## Application
ran1 <- range(realvar[1, 1, ])
ran2 <- range(realvar[2, 2, ])
pseq <- seq(0, 1, by = 0.01)
q1 <- seq(from = ran1[1], to = ran1[2], length.out = 100L)
q2 <- seq(from = ran2[1], to = ran2[2], length.out = 100L)
q1 <- quantile(realvar[1, 1, ], probs = pseq)
q2 <- quantile(realvar[2, 2, ], probs = pseq)
# q1 <- exp(seq(from = log(ran1[1]), log(ran1[2]), length.out = 100L))
# q2 <- exp(seq(from = log(ran2[1]), log(ran2[2]), length.out = 100L))
# Create an array with all the matrices
qc <- expand.grid(q1, q2)
# Define the set of s12 values we want to loop over
corv <- seq(0, 0.75, by = 0.25)

S <- array(dim = c(2, 2, nrow(qc) * length(corv)))
k = 0
for (j in seq_along(corv)) {
  for (i in seq_len(nrow(qc))) {
    k <- k + 1
    S[1, 1, k] <- qc[i, 1]
    S[2, 2, k] <- qc[i, 2]
    S[1, 2, k] <- S[2, 1, k] <- sqrt(qc[i, 1] * qc[i, 2]) * corv[j]
  }
}
kdens_v <- ksm::kdens_Wishart(
  x = S,
  xs = realvar,
  b = bopt_Wishart,
  log = FALSE
)
res <- array(
  kdens_v,
  dim = c(length(q1), length(q2), length(corv))
)

if (printPlot) {
  for (k in seq_along(corv)) {
    pdf(
      file = paste0("fig/rvar_dens_", k, ".pdf"),
      width = 7,
      height = 5
    )
    par(mar = c(4, 4, 2.8, 0)) # Reduce the margins
    ext <- log10(range(res[,, k]))
    filled.contour(
      x = pseq,
      y = pseq,
      z = log10(res[,, k]) - ext[2],
      levels = c(
        seq(-50, -20, length.out = 5),
        seq(-19, 0, by = 1)
      ),
      color.palette = function(n) {
        viridis::magma(n)
      },
      xlab = "quantile level of realized variance of AMZN",
      ylab = "quantile level of realized variance of SPY",
      # xlab = expression(s[11]),
      # ylab = expression(s[22]),
      cex.lab = 1.25,
      cex.axis = 1.15,
      mgp = c(2.5, 0.3, 0),
      key.title = title(cex.main = 2), # Legend title size
      key.axes = axis(4, cex.axis = 1.5) # Legend tick labels size
    )
    mtext(
      bquote("corr =" ~ .(corv[k])),
      side = 3,
      line = 0.5,
      cex = 1.25,
      adj = 0.36
    )

    dev.off()
  }
}

# Different plot idea - get 2d profile likelihood
corv <- seq(-0.2, 0.99, by = 0.01)
prof_mat <- matrix(NA, nrow = length(q1), ncol = length(q2))
S <- array(dim = c(2, 2, length(corv)))
for (i in seq_along(q1)) {
  for (j in seq_along(q2)) {
    for (k in seq_along(corv)) {
      S[1, 1, k] <- q1[i]
      S[2, 2, k] <- q2[j]
      S[1, 2, k] <- S[2, 1, k] <- sqrt(q1[i] * q2[j]) * corv[k]
    }

    kdens_v <- ksm::kdens_Wishart(
      x = S,
      xs = realvar,
      b = bopt_Wishart
    )
    prof_mat[i, j] <- corv[which.max(kdens_v)]
  }
}

prof <- data.frame(cbind(expand.grid(x = pseq, y = pseq), c(prof_mat)))
colnames(prof) <- c("x", "y", "correlation")
g_prof <- ggplot(data = prof, mapping = aes(x = x, y = y, fill = correlation)) +
  geom_raster(interpolate = TRUE) +
  scale_fill_viridis_c(
    option = "A",
    labels = scales::label_number(drop0trailing = TRUE)
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    expand = expansion(),
    labels = scales::label_number(drop0trailing = TRUE)
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    expand = expansion(),
    labels = scales::label_number(drop0trailing = TRUE)
  ) +
  labs(
    x = "quantile level of realized variance of AMZN",
    y = "quantile level of realized variance of SPY"
  )
g_band + g_prof
ggsave("fig/rvar_bandwidth.pdf", width = 10, height = 5)
# pdf(
#   file = paste0("fig/rvar_profile.pdf"),
#   width = 8,
#   height = 6
# )
# par(mar = c(4, 4, 0.5, 0))
# filled.contour(
#   x = pseq,
#   y = pseq,
#   z = prof_mat,
#   color.palette = function(n) {
#     viridis::magma(n)
#   },
#   levels = seq(0, 1, length.out = 21L),
#   xlab = "quantile level of realized variance of AMZN",
#   ylab = "quantile level of realized variance of SPY",
#   cex.lab = 1.25,
#   cex.axis = 1.15,
#   mgp = c(2.5, 0.3, 0),
#   key.title = title(cex.main = 2), # Legend title size
#   key.axes = axis(4, cex.axis = 1.5) # Legend tick labels size
# )
# dev.off()

kdens_v <- ksm::kdens_Wishart(
  x = S,
  xs = realvar,
  b = bopt_Wishart,
  log = FALSE
)

# Check timing of different kernel estimators
# Very small differences in d=2

timing <- bench::mark(
  Wishart = ksm::kdens_Wishart(
    x = S[,, 1:10000],
    xs = realvar,
    b = bopt_Wishart,
    log = FALSE
  ),
  logGauss = ksm::kdens_smlnorm(
    x = S[,, 1:10000],
    xs = realvar,
    b = bopt_logGauss,
    log = FALSE
  ),
  check = FALSE,
  iterations = 100,
  time_unit = "ms"
)
mean_timing <- unlist(lapply(timing$time, mean))
se_timing <- unlist(lapply(timing$time, sd)) / 10

########################################
## Libraries                          ##
########################################

require("ksm")        # SPD kernel density tools (rWAR, bandwidth_optim, etc.)
require("parallel")   # detectCores
require("doFuture")   # parallel backend for foreach
require("foreach")    # %dopar%
require("future")     # parallel plans

########################################
## Simulation helper: WAR(1)          ##
########################################

# Simulation study serial dependence from WAR(1)
# Returns a 2 x 2 x n array of SPD matrices
simu_rWAR <- function(
    n,
    Mmod = c("M1", "M2", "M3"),
    Smod = c("S1", "S2", "S3"),
    K = 4L
) {
  Mmod <- match.arg(Mmod)
  Smod <- match.arg(Smod)
  n    <- as.integer(n)
  K    <- as.integer(K)
  stopifnot(n >= 1, K >= 2) # otherwise matrix not invertible / degenerate
  
  # Autoregressive coefficient matrix M
  if (Mmod == "M1") {
    M <- matrix(
      c(0.9, 0, 1, 0),
      byrow = TRUE, nrow = 2, ncol = 2
    )
  } else if (Mmod == "M2") {
    M <- matrix(
      c(0.3, -0.3, -0.3, 0.3),
      byrow = TRUE, nrow = 2, ncol = 2
    )
  } else { # "M3"
    M <- diag(rep(0.5, 2))
  }
  
  # Innovation covariance matrix S
  if (Smod == "S1") {
    S <- diag(2)
  } else if (Smod == "S2") {
    S <- matrix(0.5, 2, 2) + diag(rep(0.5, 2))
  } else { # "S3"
    S <- matrix(
      c(1, 0.9, 0.9, 1),
      byrow = TRUE, nrow = 2, ncol = 2
    )
  }
  
  ksm::rWAR(
    n = n,
    M = M,
    S = S,
    K = K
  )
}

########################################
## Hyper-parameters                   ##
########################################

# Replications
RR   <- 1:100

# Sample sizes
nobs <- c(100L, 200L, 300L)

# WAR(1) models: 3 × 3 = 9 models
Mmod <- c("M1", "M2", "M3")
Smod <- c("S1", "S2", "S3")

# Kernels and criteria / methods
# Wishart  + {lscv, lcv}  -> W_lscv, W_lcv
# smlnorm + {lscv, lcv}  -> LG_lscv, LG_lcv
# smnorm  + {lscv, lcv}  -> G_lscv, G_lcv
kernels  <- c("Wishart", "smlnorm", "smnorm")
criteria <- c("lscv", "lcv")

# Degrees of freedom in the WAR(1) process
K <- 4L

# Output path
path <- getwd()

########################################
## Parallel setup on laptop           ##
########################################

# Use all available cores minus 1 (at least 1 worker)
n_cores_total <- parallel::detectCores()
n_workers     <- max(1L, n_cores_total - 1L)

doFuture::registerDoFuture()
future::plan(future::multisession, workers = n_workers)

cat("Total cores:", n_cores_total, " -> using", n_workers, "workers\n")

########################################
## Storage for raw timing results     ##
########################################

raw_results <- data.frame(
  replication = integer(),
  nobs        = integer(),
  Mmod        = character(),
  Smod        = character(),
  kernel      = character(),
  criterion   = character(),
  method      = character(),
  bandwidth   = numeric(),
  time_sec    = numeric(),
  stringsAsFactors = FALSE
)

########################################
## Main parallel loop over RR         ##
########################################

start_time <- Sys.time()

res_list <- foreach::foreach(
  r = RR,
  .combine  = "rbind",
  .packages = c("ksm")
) %dopar% {
  
  set.seed(r)
  
  out_rows_all <- vector(
    "list",
    length(nobs) * length(Mmod) * length(Smod) * length(kernels) * length(criteria)
  )
  idx_out <- 0L
  
  for (i in seq_along(nobs)) {
    n_i <- nobs[i]
    h_i <- ceiling(n_i^0.25)  # h-lag adjustment for serial dependence
    
    for (j in seq_along(Mmod)) {
      for (k in seq_along(Smod)) {
        
        # Simulate WAR(1) sample
        xs <- simu_rWAR(
          n    = n_i,
          Mmod = Mmod[j],
          Smod = Smod[k],
          K    = K
        )
        
        for (l in seq_along(kernels)) {
          ker <- kernels[l]
          
          for (c_idx in seq_along(criteria)) {
            crit <- criteria[c_idx]
            
            # Time ONLY the bandwidth selection
            t0 <- Sys.time()
            band_obj <- try(
              ksm:::bandwidth_optim(
                x         = xs,
                criterion = crit,
                h         = h_i,
                kernel    = ker
              ),
              silent = TRUE
            )
            t1 <- Sys.time()
            
            if (inherits(band_obj, "try-error")) {
              band_val <- NA_real_
              time_val <- NA_real_
            } else {
              band_val <- as.numeric(band_obj)
              time_val <- as.numeric(difftime(t1, t0, units = "secs"))
            }
            
            method_name <- paste(
              ifelse(ker == "Wishart", "W", ifelse(ker == "smnorm", "G", "LG")),
              crit,
              sep = "_"
            )
            
            idx_out <- idx_out + 1L
            out_rows_all[[idx_out]] <- data.frame(
              replication = r,
              nobs        = n_i,
              Mmod        = Mmod[j],
              Smod        = Smod[k],
              kernel      = ker,
              criterion   = crit,
              method      = method_name,
              bandwidth   = band_val,
              time_sec    = time_val,
              stringsAsFactors = FALSE
            )
          }
        }
      }
    }
  }
  
  do.call(rbind, out_rows_all)
}

raw_results <- res_list

# Reset plan to sequential
future::plan(sequential)

elapsed_time_minutes <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))
cat("Total elapsed time:", round(elapsed_time_minutes, 2), "minutes\n")

# ########################################
# ## Save raw timings                   ##
# ########################################
# 
# raw_output_file <- file.path(path, "bandwidth_timing_raw_local.csv")
# write.csv(raw_results, raw_output_file, row.names = FALSE)
# cat("Raw timing results saved to:", raw_output_file, "\n")

########################################
## Summarise computation times        ##
########################################

# Ensure character columns
raw_results$Mmod      <- as.character(raw_results$Mmod)
raw_results$Smod      <- as.character(raw_results$Smod)
raw_results$kernel    <- as.character(raw_results$kernel)
raw_results$criterion <- as.character(raw_results$criterion)
raw_results$method    <- as.character(raw_results$method)

# Mean time by (nobs, model, method)
summary_times <- aggregate(
  time_sec ~ nobs + Mmod + Smod + method,
  data = raw_results,
  FUN  = mean,
  na.rm = TRUE
)

# Also compute sd, median, IQR if needed
summary_sd <- aggregate(
  time_sec ~ nobs + Mmod + Smod + method,
  data = raw_results,
  FUN  = sd,
  na.rm = TRUE
)

summary_median <- aggregate(
  time_sec ~ nobs + Mmod + Smod + method,
  data = raw_results,
  FUN  = median,
  na.rm = TRUE
)

summary_iqr <- aggregate(
  time_sec ~ nobs + Mmod + Smod + method,
  data = raw_results,
  FUN  = IQR,
  na.rm = TRUE
)

# Merge into one table
summary_results <- merge(
  summary_times,
  summary_sd,
  by = c("nobs", "Mmod", "Smod", "method"),
  suffixes = c("_mean", "_sd")
)

summary_results <- merge(
  summary_results,
  summary_median,
  by = c("nobs", "Mmod", "Smod", "method")
)
names(summary_results)[names(summary_results) == "time_sec"] <- "time_sec_median"

summary_results <- merge(
  summary_results,
  summary_iqr,
  by = c("nobs", "Mmod", "Smod", "method")
)
names(summary_results)[names(summary_results) == "time_sec"] <- "time_sec_IQR"

# # Save summary
# summary_output_file <- file.path(path, "bandwidth_timing_summary_local.csv")
# write.csv(summary_results, summary_output_file, row.names = FALSE)
# cat("Summary timing results saved to:", summary_output_file, "\n")

########################################
## Generate LaTeX table (.tex)        ##
########################################

# We use the mean times (in seconds) from `summary_results$time_sec_mean`
sample_sizes  <- c(100L, 200L, 300L)
methods_order <- c("W_lscv", "W_lcv", "LG_lscv", "LG_lcv", "G_lscv", "G_lcv")
Mmod_vec      <- c("M1", "M2", "M3")
Smod_vec      <- c("S1", "S2", "S3")

# Format mean time in milliseconds
fmt_ms <- function(x) {
  if (is.na(x)) return("--")
  as.character(round(1000 * x))  # seconds -> ms, rounded to integer
}

latex_lines <- c(
  "\\begin{table}[H]",
  "\\caption{Mean bandwidth computation time (in milliseconds) for each method, model and sample size. Bold indicates the smallest mean among the six competitors for the corresponding model and sample size.}",
  "\\label{tab:mean.time}",
  "\\footnotesize",
  "\\renewcommand{\\arraystretch}{0.8}",
  "\\setlength{\\tabcolsep}{1.5pt}",
  "\\centering",
  "\\begin{tabular}{c|cccccc|cccccc|cccccc}",
  "\\toprule",
  " & \\multicolumn{6}{c|}{$n = 100$} & \\multicolumn{6}{c|}{$n = 200$} & \\multicolumn{6}{c}{$n = 300$} \\\\",
  "\\midrule",
  "Model & $W_{\\text{\\hspace{-0.4mm}lscv}}$ & $W_{\\text{\\hspace{-0.4mm}lcv}}$ & $\\mathrm{LG}_{\\text{lscv}}$ & $\\mathrm{LG}_{\\text{lcv}}$ & $\\mathrm{G}_{\\text{lscv}}$ & $\\mathrm{G}_{\\text{lcv}}$ & $W_{\\text{\\hspace{-0.4mm}lscv}}$ & $W_{\\text{\\hspace{-0.4mm}lcv}}$ & $\\mathrm{LG}_{\\text{lscv}}$ & $\\mathrm{LG}_{\\text{lcv}}$ & $\\mathrm{G}_{\\text{lscv}}$ & $\\mathrm{G}_{\\text{lcv}}$ & $W_{\\text{\\hspace{-0.4mm}lscv}}$ & $W_{\\text{\\hspace{-0.4mm}lcv}}$ & $\\mathrm{LG}_{\\text{lscv}}$ & $\\mathrm{LG}_{\\text{lcv}}$ & $\\mathrm{G}_{\\text{lscv}}$ & $\\mathrm{G}_{\\text{lcv}}$ \\\\",
  "\\midrule"
)

# 9 model rows: (M1,S1), (M1,S2), ..., (M3,S3)
for (Mj in Mmod_vec) {
  for (Sj in Smod_vec) {
    # Label like (M_{1}, \Sigma_{1})
    M_idx <- substring(Mj, 2)  # "M1" -> "1"
    S_idx <- substring(Sj, 2)  # "S2" -> "2"
    model_label <- sprintf("$(M_{%s}, \\Sigma_{%s})$", M_idx, S_idx)
    
    row_cells <- c(model_label)
    
    # For each sample size, get 6 means and bold the smallest
    for (n_i in sample_sizes) {
      means_sec <- rep(NA_real_, length(methods_order))
      
      # Collect means for the 6 methods at this (n_i, Mj, Sj)
      for (m_idx in seq_along(methods_order)) {
        meth <- methods_order[m_idx]
        idx <- which(
          summary_results$nobs   == n_i &
            summary_results$Mmod   == Mj  &
            summary_results$Smod   == Sj  &
            summary_results$method == meth
        )
        if (length(idx) > 0L) {
          means_sec[m_idx] <- summary_results$time_sec_mean[idx[1]]
        }
      }
      
      # Find minimum among non-NA means
      if (all(is.na(means_sec))) {
        min_val <- NA_real_
      } else {
        min_val <- min(means_sec, na.rm = TRUE)
      }
      
      # Format and bold the smallest mean for this sample size
      for (m_idx in seq_along(methods_order)) {
        t_sec <- means_sec[m_idx]
        cell  <- fmt_ms(t_sec)
        if (!is.na(min_val) && !is.na(t_sec) && t_sec == min_val) {
          cell <- paste0("\\textbf{", cell, "}")
        }
        row_cells <- c(row_cells, cell)
      }
    }
    
    latex_lines <- c(
      latex_lines,
      paste(paste(row_cells, collapse = " & "), "\\\\")
    )
  }
}

latex_lines <- c(
  latex_lines,
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

tex_file <- file.path(path, "bandwidth_timing_table.tex")
writeLines(latex_lines, con = tex_file)
cat("LaTeX table written to:", tex_file, "\n")

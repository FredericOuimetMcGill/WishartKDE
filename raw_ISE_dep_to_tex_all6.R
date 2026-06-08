## R script to build LaTeX table from raw_ISE_dep.csv

# Parameters -------------------------------------------------------------

input_file  <- "raw_ISE_dep.csv"       # CSV with RAW ISE values (x = 10^6 * ISE_true)
output_tex  <- "table_summary_dep.tex" # LaTeX table output
digits_RISE  <- 0                       # number of decimals (0 = integer)
n_levels    <- c(100, 200, 300)        # sample sizes in the table

# Read raw data ----------------------------------------------------------

df_raw <- read.csv(input_file, stringsAsFactors = FALSE)

# Compute RISE metric: 10^5 * sqrt(ISE_true) = 100 * sqrt(raw_ISE) because raw_ISE = ISE_true * 10^6
# raw ISE column is assumed to be named 'ISE'
df_raw$RISE <- 100 * sqrt(df_raw$ISE)

# Aggregate to get median and IQR of RISE per (nobs, Mmod, Smod, kernel, criterion)

summ_median <- aggregate(
  RISE ~ nobs + Mmod + Smod + kernel + criterion,
  data = df_raw,
  FUN  = median,
  na.rm = TRUE
)
names(summ_median)[names(summ_median) == "RISE"] <- "median_RISE"

summ_IQR <- aggregate(
  RISE ~ nobs + Mmod + Smod + kernel + criterion,
  data = df_raw,
  FUN  = IQR,
  na.rm = TRUE
)
names(summ_IQR)[names(summ_IQR) == "RISE"] <- "IQR_RISE"

# Merge summaries into one data.frame (this will be our 'df' below)
df <- merge(
  summ_median,
  summ_IQR,
  by = c("nobs", "Mmod", "Smod", "kernel", "criterion"),
  all = TRUE
)

# Helper: get formatted statistic or *** if missing; shade first/second smallest ----

get_stat <- function(df, n, M, S, kernel, crit, stat, digits = 1) {
  row <- df[
    df$nobs == n &
      df$Mmod == M &
      df$Smod == S &
      df$kernel == kernel &
      df$criterion == crit,
  ]
  
  # Missing entry -> ***
  if (nrow(row) == 0L || is.na(row[[stat]][1])) {
    return("***")
  }
  
  val <- row[[stat]][1]
  # Rounded to nearest integer if digits = 0
  fmt <- formatC(val, format = "f", digits = digits)
  
  vals <- vapply(
    methods,
    function(m_info) {
      rank_row <- df[
        df$nobs == n &
          df$Mmod == M &
          df$Smod == S &
          df$kernel == m_info$kernel &
          df$criterion == m_info$criterion,
      ]
      if (nrow(rank_row) == 0L || is.na(rank_row[[stat]][1])) {
        return(NA_real_)
      }
      rank_row[[stat]][1]
    },
    FUN.VALUE = numeric(1)
  )
  vals <- sort(unique(vals[is.finite(vals)]))
  
  if (length(vals) >= 1L && abs(val - vals[1]) < 1e-8) {
    return(paste0("\\cellcolor{black!30}", fmt))
  }
  if (length(vals) >= 2L && abs(val - vals[2]) < 1e-8) {
    return(paste0("\\cellcolor{black!10}", fmt))
  }
  
  fmt
}

# Methods mapping (kernel + criterion -> LaTeX label + CSV values) ------

methods <- list(
  list(tex = "\\mathrm{W}_{\\mathrm{lscv}}", kernel = "Wishart", criterion = "lscv"),
  list(tex = "\\mathrm{W}_{\\mathrm{lcv}}",  kernel = "Wishart", criterion = "lcv"),
  list(tex = "\\mathrm{LG}_{\\mathrm{lscv}}", kernel = "smlnorm", criterion = "lscv"),
  list(tex = "\\mathrm{LG}_{\\mathrm{lcv}}",  kernel = "smlnorm", criterion = "lcv"),
  list(tex = "\\mathrm{G}_{\\mathrm{lscv}}",  kernel = "smnorm", criterion = "lscv"),
  list(tex = "\\mathrm{G}_{\\mathrm{lcv}}",   kernel = "smnorm", criterion = "lcv")
)

# Open .tex file ---------------------------------------------------------

con <- file(output_tex, open = "wt")

cat("%%% TABLE 1\n", file = con)
cat("\\begin{table}[!ht]\n", file = con)
cat("\\caption{Comparison of the Wishart (W), log-Gaussian (LG), and Gaussian (G) methods in terms of the median and interquartile range (IQR) of $1024$ RISE values ($\\times 10^5$) for different configurations of autoregressive coefficient matrices ($M_i, \\, i\\in \\{1,2,3\\}$), innovation covariance matrices ($\\Sigma_j, \\, j\\in \\{1,2,3\\}$), and sample sizes $n \\in \\{100, 200, 300\\}$. Dark gray cells indicate the smallest value among the six competitors for the corresponding model, sample size, and statistic; light gray cells indicate the second smallest.}\n", file = con)
cat("\\label{tab:summary}\n\n", file = con)
cat("\\footnotesize", file = con)
cat("\\renewcommand{\\arraystretch}{0.67}\n", file = con)
cat("\\setlength{\\tabcolsep}{8pt}\n", file = con)
cat("\\centering\n", file = con)
cat("{\n", file = con)
cat("\\begin{tabular}{cc|ccc|ccc}\n", file = con)
cat("\\toprule\n", file = con)
cat("\\multicolumn{2}{c|}{} & $n = 100$ & $n = 200$ & $n = 300$ & $n = 100$ & $n = 200$ & $n = 300$ \\\\\n", file = con)
cat("\\cmidrule(r){1-2}\\cmidrule(lr){3-5}\\cmidrule(l){6-8}\n", file = con)
cat("Model & Method & \\multicolumn{3}{c|}{Median RISE} & \\multicolumn{3}{c}{IQR RISE} \\\\\n", file = con)
cat("\\midrule\n", file = con)

# Write body: loop over (M_i, Sigma_j) blocks ----------------------------

for (M in 1:3) {
  for (S in 1:3) {
    # Six methods for this (M,S) block
    for (k in seq_along(methods)) {
      m_info <- methods[[k]]
      model_str  <- if (k == 1L) sprintf("$(M_%d,\\Sigma_%d)$", M, S) else ""
      method_tex <- sprintf("$%s$", m_info$tex)
      
      # Median RISE for n = 100, 200, 300
      med_vals <- vapply(
        n_levels,
        function(n) get_stat(
          df,
          n = n,
          M = M,
          S = S,
          kernel = m_info$kernel,
          crit = m_info$criterion,
          stat = "median_RISE",
          digits = digits_RISE
        ),
        FUN.VALUE = character(1)
      )
      
      # IQR RISE for n = 100, 200, 300
      iqr_vals <- vapply(
        n_levels,
        function(n) get_stat(
          df,
          n = n,
          M = M,
          S = S,
          kernel = m_info$kernel,
          crit = m_info$criterion,
          stat = "IQR_RISE",
          digits = digits_RISE
        ),
        FUN.VALUE = character(1)
      )
      
      row_tex <- sprintf(
        "%s & %s & %s & %s & %s & %s & %s & %s \\\\",
        model_str,
        method_tex,
        med_vals[1], med_vals[2], med_vals[3],
        iqr_vals[1], iqr_vals[2], iqr_vals[3]
      )
      cat(row_tex, "\n", file = con)
    }
    
    # Add \midrule between blocks, but not after the last one
    if (!(M == 3 && S == 3)) {
      cat("\\midrule\n", file = con)
    }
  }
}

# Close table -----------------------------------------------------------

cat("\\bottomrule\n", file = con)
cat("\\end{tabular}}\n", file = con)
cat("\\end{table}\n", file = con)

close(con)

cat("LaTeX table written to: ", output_tex, "\n")

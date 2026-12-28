# LaTeX rows of the two tables of Appendix E, from the output of R/robustness.R
A <- read.csv("results/robustness_variants.csv")
ci <- function(k, d) sprintf(paste0("%.", d, "f [%.", d, "f, %.", d, "f]"), A[[paste0(k, ".mean")]], A[[paste0(k, ".lo")]], A[[paste0(k, ".hi")]])
nm <- gsub("m0", "$m_0$", gsub("delta and rho", "$\\\\delta_h$, $\\\\rho$", gsub("omega", "$\\\\omega$", gsub("%", "\\\\%", A$variant))))
nm <- sub("^M[123]: ", "", nm)
nm <- sub("Imitation rate ([0-9.]+) per day", "Imitation rate $\\\\kappa=\\1$ day$^{-1}$", nm)
nm <- sub("$m_0$, $\\delta_h$, $\\rho$ constant", "$m_0$, $\\delta_h$, $\\rho$ all constant", nm, fixed = TRUE)
nm <- sub("^only", "Only", nm)
cat(paste(nm, ci("ipp24", 2), ci("ipp_ratio13", 2), sprintf("%.0f", A$share24.mean), ci("share_ratio13", 1),
          sprintf("%.1f", A$Rc24.mean), ci("Rc_full", 1), sprintf("%.0f", A$fit_mape), sprintf("%.0f", A$forecast_mape), sep = " & "), sep = " \\\\\n"); cat(" \\\\\n\n")
U <- read.csv("results/robustness_synthetic.csv"); U <- U[!U$wide, ]
for (t in c("stable", "early", "rising")) { x <- U[U$type == t, ]; e <- function(k) mean(x[[k]])
  cv <- function(k, tr) sum(tr >= x[[paste0(k, ".lo")]] & tr <= x[[paste0(k, ".hi")]])
  cat(t, sprintf("%.2f & %.2f & %d/6 & %.2f & %.2f & %d/6 & %.2f & %.2f & %d/6 & %.1f \\\\\n", e("true_ratio"), e("ipp_ratio.mean"), cv("ipp_ratio", x$true_ratio),
    e("true_ipp_ratio13"), e("ipp_ratio13.mean"), cv("ipp_ratio13", x$true_ipp_ratio13), e("true_share_ratio13"), e("share_ratio13.mean"), cv("share_ratio13", x$true_share_ratio13),
    max(abs(colMeans(x[, grep("prev_z", names(x))])))), sep = " & ") }

# =====================================================================
# Robustness of the estimates (Appendix E of the manuscript)
# Uses the data, the model and the smoother of R/malaria_esmda.R.
#   Rscript R/robustness.R [variants|synthetic] [cores=6]
# =====================================================================
library(parallel)
arg <- commandArgs(trailingOnly = TRUE)
what <- intersect(c("variants", "synthetic"), arg); if (!length(what)) what <- c("variants", "synthetic")
nc <- sub("cores=", "", grep("^cores=", arg, value = TRUE)); nc <- if (length(nc)) as.integer(nc) else 6

# Sections 1 to 6 of the main script, without its estimation and figures
src <- readLines("R/malaria_esmda.R")
src <- src[1:(grep("^## ---- 7", src) - 1)]
src <- sub("^args <- .*", "args <- character(0)", src)
load_model <- function() suppressMessages(eval(parse(text = src), envir = globalenv()))

# Each variant changes one assumption and repeats the whole estimation.
V <- list(
  "Main analysis"                         = quote({}),
  "Untreated infection 60 days"           = quote(fx$nund <- yr/60),
  "Untreated infection 90 days"           = quote(fx$nund <- yr/90),
  "Untreated infection 120 days"          = quote(fx$nund <- yr/120),
  "Untreated infection 150 days"          = quote(fx$nund <- yr/150),
  "Protection 3 months"                   = quote({pri$xi <- 4;  pri$xisd <- .1}),
  "Protection 6 months"                   = quote({pri$xi <- 2;  pri$xisd <- .1}),
  "Protection 12 months"                  = quote({pri$xi <- 1;  pri$xisd <- .1}),
  "Mosquito incubation 10 days"           = quote({fx$tau <- 10/yr; k <- exp(fx$mum*fx$tau); pri$m0 <- 1.5*k; pri$m0max <- 8*k}),
  "M1: m0, delta and rho constant"        = quote(sdinc[] <- 0),
  "M2: only m0 varies"                    = quote(sdinc[c("d", "r")] <- 0),
  "M3: only delta and rho vary"           = quote(sdinc["m"] <- 0),
  "Increments of m0 five times larger"    = quote(sdinc["m"] <- .1),
  "All increments twice as large"         = quote(sdinc <- 2*sdinc),
  "Autoregressive coefficient 0.5"        = quote(ar <- .5),
  "Half of diagnoses notified"            = quote(fx$q <- .5),
  "Prevalence 25% in 2013-14"             = quote(prev$y <- prev$y*25/32),
  "Prevalence 40% in 2013-14"             = quote(prev$y <- prev$y*40/32),
  "ITN use ratio 0.85"                    = quote({i <- is.na(sv$itn_population_pct); itn$y[i] <- itn$y[i]*.85/.92}),
  "ITN use ratio 1"                       = quote({i <- is.na(sv$itn_population_pct); itn$y[i] <- itn$y[i]/.92}),
  "Risk sensitivity omega halved"         = quote({fx$omega <- 5;  pri$C <- pri$C/2}),
  "Risk sensitivity omega doubled"        = quote({fx$omega <- 20; pri$C <- pri$C*2}),
  # other published imitation rates; the priors of b keep the same kappa*b
  "Imitation rate 0.0006 per day"         = quote(set_kappa(0.0006)),
  "Imitation rate 0.002 per day"          = quote(set_kappa(0.002)),
  # fitted to the DRC by Laxmi et al. (2025), with a cost of 0.01: payoffs rescaled to that cost
  "Imitation rate 0.35 per day"           = quote({set_kappa(0.35); fx$omega <- fx$omega*.01/pri$C; pri$C <- .01}))
set_kappa <- function(k) { r <- fx$kappa/(k*yr); fx$kappa <<- k*yr; pri$b1 <<- pri$b1*r; pri$b2 <<- pri$b2*r }

nh <- function(S) apply(S$st[, , 1:5], c(1, 2), sum)
ipp <- function(S, k) S$fl[, k, 2]/((nh(S)[, k] + nh(S)[, k + 1])/2)     # infections per person and year
ceiling_ipp <- function(P, k) {                       # 1/H1: limit of infections per person when lambda -> infinity
  f <- fx; a1 <- P$sig + f$muh; a2 <- f$nud + f$muh + f$muhd; r <- P$rho[, k]; dl <- P$del[, k]
  a3 <- f$nund + f$muh + f$muhnd + dl
  cD <- P$sig/(a1*a2)*(r + (1 - r)*dl/a3); cN <- (1 - r)*P$sig/(a1*a3); cR <- (f$nud*cD + f$nund*cN)/(P$xi + f$muh)
  1/(1/a1 + cD + cN + cR)
}
measure <- function(X, K_end = 17) {
  P <- decode(X, 17); S <- simulate(P, 17); N <- nh(S); e <- 18
  pv <- (S$st[, , 3] + S$st[, , 4])/N; sh <- S$fl[, , 1]/S$fl[, , 2]; m <- (S$st[, , 6] + S$st[, , 7])/N
  R1 <- Rc_fun(1, P$m0[, e]*fx$mum/(fx$mum + fx$phi*fx$ek), P$sig, P$del[, e], P$rho[, e])
  H <- H_obs(S, 1:17, itn, prev); jp <- 17 + nrow(itn) + 1:nrow(prev)
  list(P = P, S = S, misfit = c(cases_rms = sqrt(mean((colMeans(H)[1:17] - log(cases))^2)),       # log scale
                                prev_z = (colMeans(H)[jp] - log(prev$y))/prev$sd), out = list(    # in observation sd
    ipp13 = ipp(S, 6), ipp_ratio13 = ipp(S, 17)/ipp(S, 6), share13 = 100*sh[, 6], share_ratio13 = sh[, 17]/sh[, 6],
    cases_ratio13 = S$fl[, 17, 1]/S$fl[, 6, 1], inf_ratio13 = S$fl[, 17, 2]/S$fl[, 6, 2],
    ipp08 = ipp(S, 1), ipp24 = ipp(S, 17), ipp_ratio = ipp(S, 17)/ipp(S, 1), ceil08 = ceiling_ipp(P, 1), ceil24 = ceiling_ipp(P, 18),
    prev08 = 100*pv[, 1], prev14 = 100*pv[, 7], prev24 = 100*pv[, 18], share08 = 100*sh[, 1], share24 = 100*sh[, 17], share_ratio = sh[, 17]/sh[, 1],
    undiag24 = 100*S$st[, e, 4]/(S$st[, e, 3] + S$st[, e, 4]),
    Rc08 = Rc_fun(S$st[, 1, 8], m[, 1], P$sig, P$del[, 1], P$rho[, 1]), Rc24 = Rc_fun(S$st[, e, 8], m[, e], P$sig, P$del[, e], P$rho[, e]),
    Rc_full = R1, xi_yr = 1/P$xi, m0_24 = P$m0[, e]))
}
flat <- function(o) unlist(lapply(o, function(x) { v <- c(mean(x), quantile(x, c(.025, .975))); names(v) <- c("mean", "lo", "hi"); v }))

one_variant <- function(nm) {
  load_model(); eval(V[[nm]], envir = globalenv()); sink(tempfile()); on.exit(sink())
  X <- esmda(2024, seed); M0 <- measure(X)
  fitm <- colMeans(M0$S$fl[, , 1]); XV <- esmda(2019, seed + 1)
  vm <- simulate(decode(extend(XV, 12, M), M), M)$fl[, 13:17, 1]; o <- cases[13:17]
  P <- decode(extend(X, M, M + K_fore), M + K_fore); KT <- M + K_fore
  inf <- function(...) simulate(P, KT, ...)$fl[, KT, 2]; b <- inf()
  kap <- fx$kappa; fx$kappa <<- 0; S0 <- simulate(M0$P, 17); fx$kappa <<- kap     # use kept at its 2008 level
  M0$out$ipp24_nonets <- ipp(S0, 17)
  M0$out$prev24_nonets <- 100*((S0$st[, 18, 3] + S0$st[, 18, 4])/nh(S0)[, 18])
  M0$out$half_cost <- 100*(inf(C_future = .5)/b - 1); M0$out$campaign <- 100*(inf(b_future = P$b2)/b - 1)
  c(flat(M0$out), M0$misfit, P_Rc_full_below1 = mean(M0$out$Rc_full < 1), fit_mape = 100*mean(abs(fitm - cases)/cases),
    forecast_mape = 100*mean(abs(colMeans(vm) - o)/o),
    forecast_cover = mean(o >= apply(vm, 2, quantile, .025) & o <= apply(vm, 2, quantile, .975)))
}

# Synthetic data: the truth is known, only noisy observations are given to the smoother.
truth <- function(type) {
  t <- 0:17; r2 <- function(x) matrix(x, 2, 18, byrow = TRUE)
  up <- function(a, b, t1, t2) exp(log(a) + (log(b) - log(a))*pmin(pmax((t - t1)/(t2 - t1), 0), 1))
  p <- list(sig = rep(yr/10, 2), p0 = rep(.057, 2), b1 = rep(2.74, 2), b2 = rep(.62, 2), C = rep(.072, 2), xi = rep(1.7, 2))
  c(p, switch(type,
    stable = list(m0 = r2(up(1.7, 2.6, 0, 17)), del = r2(up(.17, .66, 0, 17)), rho = r2(up(.035, .055, 0, 17))),
    rising = list(m0 = r2(up(TR[1], TR[2], 0, 17)), del = r2(.66), rho = r2(.055)),
    early  = list(m0 = r2(up(TR[3], TR[4], 0, 6)),  del = r2(up(.40, .66, 0, 17)), rho = r2(.05))))
}
TR <- c(.10, 3.0, .10, 2.4)                           # m0 at the start and end of the two increases
one_synth <- function(j) {
  load_model(); type <- J$type[j]; if (J$wide[j]) sdinc["m"] <<- .1
  sink(tempfile()); on.exit(sink())
  S <- simulate(truth(type), 17); y <- H_obs(S, 1:17, itn, prev)[1, ]
  tr <- c(ipp(S, 1)[1], ipp(S, 17)[1], 100*((S$st[1, 1, 3] + S$st[1, 1, 4])/nh(S)[1, 1]), 100*(S$fl[1, c(1, 17), 1]/S$fl[1, c(1, 17), 2]), S$fl[1, 17, 1]/S$fl[1, 1, 1],
          ipp(S, 6)[1], S$fl[1, 6, 1]/S$fl[1, 6, 2])
  set.seed(1000 + J$rep[j]); y <- y + rnorm(length(y))*c(rep(sd_cases, 17), itn$sd, prev$sd)
  cases <<- exp(y[1:17]); itn$y <<- plogis(y[17 + 1:nrow(itn)]); prev$y <<- exp(y[17 + nrow(itn) + 1:nrow(prev)])
  Q <- measure(esmda(2024, 5000 + J$rep[j])); o <- Q$out
  c(true_ipp08 = tr[1], true_ipp24 = tr[2], true_ratio = tr[2]/tr[1], true_prev08 = tr[3], true_share08 = tr[4], true_share24 = tr[5], true_cases_ratio = tr[6],
    true_ipp_ratio13 = tr[2]/tr[7], true_share_ratio13 = tr[5]/100/tr[8], Q$misfit,
    flat(o[c("ipp08", "ipp24", "ipp_ratio", "prev08", "prev14", "prev24", "share08", "share24", "share_ratio", "ipp_ratio13", "share_ratio13")]))
}
J <- expand.grid(rep = 1:6, type = c("stable", "rising", "early"), wide = c(FALSE, TRUE), stringsAsFactors = FALSE)

if (!exists("no_run")) {
  cl <- makeCluster(nc); clusterExport(cl, ls())
  if ("variants" %in% what) {
    T <- do.call(rbind, parLapplyLB(cl, names(V), one_variant)); T <- data.frame(variant = names(V), T)
    write.csv(T, "results/robustness_variants.csv", row.names = FALSE)
  }
  if ("synthetic" %in% what) {
    T <- cbind(J, do.call(rbind, parLapplyLB(cl, seq_len(nrow(J)), one_synth)))
    write.csv(T, "results/robustness_synthetic.csv", row.names = FALSE)
  }
  stopCluster(cl)
}

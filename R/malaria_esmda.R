# =====================================================================
# Malaria, ITN use and undiagnosed infections in the DRC
# Host-vector model + iterated ensemble smoother (ES-MDA)
# Fitted jointly to notified cases, ITN-use surveys and prevalence surveys
#
# Packages: ggplot2, patchwork.
# Open malaria-itn-undiagnosed-drc.Rproj in RStudio, then run this file with "Source".
# From a terminal, in the project folder:
#   Rscript R/malaria_esmda.R [who|pmi|raw] [seed=2026] [out=results] [nofig]
# =====================================================================
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})

## ---- 1. Settings ----------------------------------------------------
data_dir  <- "data"
out_dir   <- "results"
fig_dir   <- "figures"
if (!file.exists(file.path(data_dir, "drc_annual.csv")))
  stop("Data not found: set the working directory to the project folder (open the .Rproj file).")
seed      <- 2026
Ne        <- 600     # ensemble size
Na        <- 8       # number of data-assimilation passes
nstep     <- 100     # RK4 steps per year
K_fore    <- 12      # forecast horizon (2025-2036)

# Notified cases (columns of data/drc_annual.csv).
# "who": confirmed cases of the WHO World Malaria Report 2025 (Annex 4-J) for
#        2015-2024, our compilation for 2008-2014. Main analysis.
# "pmi": our compilation, with 2015 and 2018 replaced by the confirmed cases
#        reported by PMI.
# "raw": our compilation as it is. Its 2015 and 2018 values are equal to numbers
#        of patients tested, not of cases.
case_series <- "who"

args <- commandArgs(trailingOnly = TRUE)
for (v in c("who", "pmi", "raw")) if (v %in% args) case_series <- v
sa <- grep("^seed=", args, value = TRUE); if (length(sa)) seed <- as.integer(sub("seed=", "", sa))
oa <- grep("^out=", args, value = TRUE); if (length(oa)) out_dir <- sub("out=", "", oa)
make_figures <- !("nofig" %in% args)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE); dir.create(fig_dir, showWarnings = FALSE)

## ---- 2. Data --------------------------------------------------------
d <- read.csv(file.path(data_dir, "drc_annual.csv"))
years <- d$year; M <- length(years); pop <- d$population; births <- d$births
cases_raw <- d$cases_compiled; cases <- cases_raw
if (case_series != "raw") {
  new <- d[[paste0("cases_", case_series)]]; cases[!is.na(new)] <- new[!is.na(new)]
}
cat(sprintf("Data loaded: M = %d years (%d-%d)\n", M, min(years), max(years)))

# ITN use. Population values: DHS 2013-14 (50%) and MICS 2017-18 (48%). For the
# other surveys only children under five are available (6% in 2007, 38% in 2010,
# 57% in 2023-24); they are multiplied by 0.92, the mean population/under-five
# ratio of the two surveys that report both (50/56 and 48/51).
sv <- read.csv(file.path(data_dir, "drc_surveys.csv"))
use <- ifelse(is.na(sv$itn_population_pct), 0.92*sv$itn_under5_pct, sv$itn_population_pct)/100
itn <- data.frame(t = sv$model_time, y = use, survey = sv$survey)
itn$sd <- 0.15                                       # on the logit scale
# All-age infection prevalence. 2013-14: PCR, 30.3% in adults and 34.1% in
# children 6-59 months, taken as 32%. The later surveys give RDT in children
# only (31% in 2013-14, 38% in 2017-18, 33% in 2023-24), used as relative changes.
pv0 <- sv[!is.na(sv$rdt_children_pct), ]
prev <- data.frame(t = pv0$model_time, y = 0.32*pv0$rdt_children_pct/pv0$rdt_children_pct[1], survey = pv0$survey)
prev$sd <- 0.15                                      # on the log scale
sd_cases <- 0.10

## ---- 3. Fixed parameters --------------------------------------------
# All rates are given per day, as in Table 1 of the manuscript. The model is
# integrated with time in years, so they are multiplied by 365 below.
# kappa: imitation rate calibrated to West and Central Africa by Laxmi et al.
#   (2022), R. Soc. Open Sci. 9:220685, Fig. 9.
# omega: same study, 1/100 per infectious person in a population of 1000, i.e.
#   10 when prevalence is a proportion.
yr <- 365
per_day <- list(muh = 4.3e-5, muhd = 7e-5, muhnd = 3e-6, mum = 0.132, gam = 1e-6,
                nud = 0.071, nund = 1/195, phi = 0.307, kappa = 0.0009)
fx <- c(lapply(per_day, function(v) v*yr),
        list(ph = 0.59, pm = 0.32, al = 0.5, ek = 0.33, er = 0.56, omega = 10,
             tau = 0, q = 1))  # used in R/robustness.R only: incubation in mosquitoes (years), notified share of diagnoses
fx$u <- with(fx, ek + er - ek*er)

Rc_fun <- function(p, m, sig, del, rho, f = fx) {     # m = Nm/Nh
  u <- f$ek + f$er - f$ek*f$er
  a <- f$phi*(1 - p*u); muv <- f$mum + f$phi*p*f$ek; a4 <- muv + f$gam
  a1 <- sig + f$muh; a2 <- f$nud + f$muh + f$muhd
  a3 <- f$nund + f$muh + f$muhnd + del
  G <- f$al*(rho/a2 + (1 - rho)*del/(a2*a3)) + (1 - rho)/a3
  a*sqrt(f$ph*f$pm*m*exp(-muv*f$tau)/a4 * sig/a1 * G)
}

## ---- 4. Ensemble parameterisation -----------------------------------
# Every raw variable is N(0,1) a priori.
# log m0, log delta and logit rho follow integrated AR(1) processes.
ar <- 0.9
pri <- list(m0 = 1.5, m0max = 8, xi = yr/182.5, xisd = 0.5, del = 6.85e-4*yr,   # prior medians, bound of m0, sd of log xi
            C = 0.072, b1 = 2.1, b2 = 0.53)
sdinc <- c(m = 0.02, d = 0.03, r = 0.03)
nm_raw <- function(K) c("sig","m0","d0","r0","p0","b1","b2","C","xi",
                        paste0("zm",1:K), paste0("zd",1:K), paste0("zr",1:K))
make_path <- function(x0, z, s) {                    # Ne x (K+1) node values
  K <- ncol(z); out <- matrix(x0, length(x0), K + 1); inc <- 0
  for (k in 1:K) { inc <- ar*inc + s*z[, k]; out[, k+1] <- out[, k] + inc }
  out
}
clampexp <- function(x, lo, hi) pmin(pmax(exp(x), lo), hi)
decode <- function(X, K) {
  z <- function(tag) X[, paste0(tag, 1:K), drop = FALSE]
  list(sig = yr/14 + (yr/7 - yr/14)*pnorm(X[, "sig"]),            # 7-14 days
       m0  = clampexp(make_path(log(pri$m0) + 0.5*X[, "m0"], z("zm"), sdinc["m"]), 0.05, pri$m0max),
       del = clampexp(make_path(log(pri$del) + 0.6*X[, "d0"], z("zd"), sdinc["d"]), 0.01, 6),
       rho = plogis(make_path(qlogis(0.06) + 0.6*X[, "r0"], z("zr"), sdinc["r"])),
       p0  = plogis(qlogis(0.055) + 0.15*X[, "p0"]),
       b1  = exp(log(pri$b1) + 0.4*X[, "b1"]),           # campaigns 2008-mid 2010
       b2  = exp(log(pri$b2) + 0.6*X[, "b2"]),          # campaigns mid 2010-2013
       C   = exp(log(pri$C) + 0.3*X[, "C"]),
       xi  = exp(log(pri$xi) + pri$xisd*X[, "xi"]))             # mean protection 6 months
}

## ---- 5. Model integration (vectorised over members) -----------------
pop_g  <- mean(diff(log(tail(pop, 6))))
Npop <- function(t) {                                 # annual value = mid-year
  tt <- c(years + 0.5, max(years) + 0.5 + 1:(K_fore + 1))
  yy <- c(log(pop), log(tail(pop, 1)) + pop_g*(1:(K_fore + 1)))
  l <- approx(tt, yy, t, rule = 2)$y
  if (t < tt[1]) l <- yy[1] - (yy[2] - yy[1])*(tt[1] - t)
  exp(l)
}
rhs <- function(s, m0, del, rho, sig, xi, b, C, La, freeze) {
  f <- fx; Nh <- s[,1]+s[,2]+s[,3]+s[,4]+s[,5]; p <- s[,8]
  a <- f$phi*(1 - p*f$u); muv <- f$mum + f$phi*p*f$ek
  fh <- f$ph*a*s[,7]/Nh*s[,1]; fm <- f$pm*a*(f$al*s[,3] + s[,4])/Nh*s[,6]
  onset <- sig*s[,2]; dg <- del*s[,4]
  cbind(La + xi*s[,5] - fh - f$muh*s[,1],
        fh - onset - f$muh*s[,2],
        rho*onset + dg - (f$nud + f$muh + f$muhd)*s[,3],
        (1 - rho)*onset - dg - (f$nund + f$muh + f$muhnd)*s[,4],
        f$nud*s[,3] + f$nund*s[,4] - (xi + f$muh)*s[,5],
        f$mum*m0*Nh - fm - muv*s[,6],
        fm*exp(-muv*f$tau) - (muv + f$gam)*s[,7],
        if (freeze) 0*p else f$kappa*p*(1 - p)*(f$omega*s[,3]/Nh - C + b),
        f$q*(rho*onset + dg),                         # 9  notified
        onset,                                        # 10 new infectious
        f$muhd*s[,3] + f$muhnd*s[,4],                 # 11 malaria deaths
        a*s[,7]/Nh)                                   # 12 infectious bites/person
}
simulate <- function(P, K, C_future = NULL, fix_p = FALSE, b_future = 0, nst = nstep) {
  n <- length(P$sig); h <- 1/nst
  N0 <- Npop(2008); La0 <- births[1]
  # equilibrium of 2008 (15 years with constant inputs, use fixed at p0)
  s <- cbind(0.5*N0, 0.01*N0, 0.005*N0, 0.3*N0, 0.185*N0, P$m0[,1]*N0*0.9, P$m0[,1]*N0*0.08, P$p0, 0, 0, 0, 0)
  step <- function(s, m0, del, rho, b, C, La, Nt, fz) {
    g <- function(x) rhs(x, m0, del, rho, P$sig, P$xi, b, C, La, fz)
    k1 <- g(s); k2 <- g(s + h/2*k1); k3 <- g(s + h/2*k2); k4 <- g(s + h*k3)
    s <- s + h/6*(k1 + 2*k2 + 2*k3 + k4)
    s[, 1:5] <- s[, 1:5]*(Nt/rowSums(s[, 1:5])); s
  }
  for (i in 1:(15*nst)) s <- step(s, P$m0[,1], P$del[,1], P$rho[,1], 0, 0, La0, N0, TRUE)
  s[, 9:12] <- 0
  st <- array(NA, c(n, K + 1, 12)); st[, 1, ] <- s
  fl <- array(NA, c(n, K, 4)); mid <- array(NA, c(n, K, 8))
  for (k in 1:K) {
    s[, 9:12] <- 0; La <- births[min(k, M)]
    for (i in 1:nst) {
      w <- (i - 0.5)/nst; t <- 2008 + k - 1 + i/nst; tm <- t - 0.5/nst
      ip <- function(x) (1 - w)*x[, k] + w*x[, k+1]
      b <- if (tm < 2010.5) P$b1 else if (tm < 2014) P$b2 else if (tm < 2025) 0 else b_future
      C <- if (tm >= 2025 && !is.null(C_future)) P$C*C_future else P$C
      s <- step(s, ip(P$m0), ip(P$del), ip(P$rho), b, C, La, Npop(t), fix_p && tm >= 2025)
      if (i == nst/2) mid[, k, ] <- s[, 1:8]
    }
    st[, k + 1, ] <- s; fl[, k, ] <- s[, 9:12]
  }
  list(st = st, fl = fl, mid = mid)
}

## ---- 6. Observation operator and smoother ---------------------------
H_obs <- function(sim, idx_c, itn, prev) {
  at <- function(t, f) { k <- floor(t + 1e-9) - 2008
    if (abs(t - 2008 - k) < 1e-6) f(sim$st[, k + 1, ]) else f(sim$mid[, k + 1, ]) }
  cbind(log(sim$fl[, idx_c, 1]),
        sapply(itn$t,  at, f = function(s) qlogis(s[, 8])),
        sapply(prev$t, at, f = function(s) log((s[, 3] + s[, 4])/rowSums(s[, 1:5]))))
}
esmda <- function(last_year, seed) {
  set.seed(seed); K <- last_year - 2007
  X <- matrix(rnorm(Ne*(9 + 3*K)), Ne, dimnames = list(NULL, nm_raw(K)))
  it <- itn[itn$t <= last_year + 1, ]; pr <- prev[prev$t <= last_year + 1, ]
  y  <- c(log(cases[1:K]), qlogis(it$y), log(pr$y))
  R  <- c(rep(sd_cases, K), it$sd, pr$sd)
  for (a in 1:Na) {
    Y  <- H_obs(simulate(decode(X, K), K, nst = 60), 1:K, it, pr)
    dX <- scale(X, scale = FALSE); dY <- scale(Y, scale = FALSE)
    G  <- (t(dX) %*% dY/(Ne - 1)) %*% solve(crossprod(dY)/(Ne - 1) + diag(Na*R^2))
    E  <- matrix(rnorm(Ne*length(y)), Ne) %*% diag(R*sqrt(Na))
    X  <- X + (matrix(y, Ne, length(y), byrow = TRUE) + E - Y) %*% t(G)
    cat(sprintf("  pass %d: rms misfit (cases) = %.3f\n", a, sqrt(mean((colMeans(Y)[1:K] - y[1:K])^2))))
  }
  X
}
extend <- function(X, K, Kn) {                        # add future innovations
  Z <- matrix(rnorm(nrow(X)*(9 + 3*Kn)), nrow(X), dimnames = list(NULL, nm_raw(Kn)))
  Z[, colnames(X)] <- X; Z
}
qs <- function(A) { A <- as.matrix(A)
  data.frame(mean = colMeans(A), lo = apply(A, 2, quantile, .025), hi = apply(A, 2, quantile, .975)) }

## ---- 7. Fit 2008-2024 and scenarios ---------------------------------
cat("Fit 2008-2024\n"); X <- esmda(2024, seed)
KT <- M + K_fore; XF <- extend(X, M, KT); P <- decode(XF, KT)
scen <- list(low  = simulate(P, KT, C_future = 0.5), base = simulate(P, KT),
             high = simulate(P, KT, C_future = 1.5), fixed = simulate(P, KT, fix_p = TRUE),
             camp = simulate(P, KT, b_future = P$b2))
B <- scen$base; yrs <- 2008:(2007 + KT); nodes <- 2008:(2008 + KT)
Nh <- function(S) apply(S$st[, , 1:5], c(1, 2), sum)
Nm <- B$st[, , 6] + B$st[, , 7]
m  <- Nm/Nh(B); p <- B$st[, , 8]
Rc <- sapply(1:(KT+1), function(k) Rc_fun(p[,k], m[,k], P$sig, P$del[,k], P$rho[,k]))
R0 <- sapply(1:(KT+1), function(k) Rc_fun(0, P$m0[,k], P$sig, P$del[,k], P$rho[,k]))
a3 <- fx$nund + fx$muh + fx$muhnd + P$del
det <- P$rho + (1 - P$rho)*P$del/a3                   # share ever diagnosed
later <- P$del/a3                                     # probability of a later diagnosis
prevA <- (B$st[,,3] + B$st[,,4])/Nh(B); undiag <- B$st[,,4]/(B$st[,,3] + B$st[,,4])
bite <- fx$phi*(1 - p*fx$u)

## ---- 8. Out-of-sample test: fit to 2008-2019 ------------------------
cat("Fit 2008-2019\n"); XV <- esmda(2019, seed + 1)
SV <- simulate(decode(extend(XV, 12, M), M), M)
val <- qs(SV$fl[, , 1]); ob <- cases[13:17]
mape <- function(f) 100*mean(abs(f - ob)/ob)
tr <- data.frame(y = cases[1:12], x = 1:12)
sk <- c(model = mape(val$mean[13:17]), persistence = mape(rep(cases[12], 5)),
        linear = mape(predict(lm(y ~ x, tr), data.frame(x = 13:17))),
        loglinear = mape(exp(predict(lm(log(y) ~ x, tr), data.frame(x = 13:17)))))
cover <- mean(ob*1 >= val$lo[13:17] & ob <= val$hi[13:17])

## ---- 9. Numerical summary -------------------------------------------
sink(file.path(out_dir, "summary.txt")); options(width = 160, digits = 4)
pr <- function(lab, A, f = 1) { q <- qs(A)*f; cat(sprintf("%-26s %8.3f [%8.3f, %8.3f]\n", lab, q$mean, q$lo, q$hi)) }
ky <- function(y) y - 2007; nd <- function(y) y - 2007   # node y = 1 Jan of year y
cat("case series:", case_series, "\n\nSkill 2020-2024 (MAPE %)\n"); print(sk); cat("coverage", cover, "\n")
print(data.frame(year = years[13:17], obs = ob, val[13:17, ]))
cat("fit MAPE 2008-2024:", 100*mean(abs(colMeans(B$fl[, 1:M, 1]) - cases)/cases), "\n")
for (yy in c(2008, 2011, 2014, 2018, 2025, 2037)) { k <- nd(yy); cat("\n-- 1 January", yy, "\n")
  pr("ITN use", p[,k], 100); pr("prevalence %", prevA[,k], 100); pr("undiagnosed share %", undiag[,k], 100)
  pr("Rc", Rc[,k]); pr("R0", R0[,k]); pr("Nm/Nh", m[,k]); pr("m0", P$m0[,k]); pr("rho", P$rho[,k]); pr("delta x1e-4 (per day)", P$del[,k]/yr, 1e4)
  pr("ever diagnosed %", det[,k], 100); pr("a(p) (per day)", bite[,k]/yr); pr("Id/N %", (B$st[,,3]/Nh(B))[,k], 100)
  for (j in 1:7) pr(c("Sh","Eh","Ihd","Ihnd","Rh","Sm","Im")[j], B$st[, k, j], 1e-6) }
for (yy in c(2008, 2013, 2018, 2024, 2036)) { k <- ky(yy); cat("\n-- year", yy, "\n")
  pr("notified M", B$fl[,k,1], 1e-6); pr("new infectious M", B$fl[,k,2], 1e-6); pr("malaria deaths k", B$fl[,k,3], 1e-3); pr("EIR", B$fl[,k,4])
  pr("infections per person", B$fl[,k,2]/((Nh(B)[,k]+Nh(B)[,k+1])/2)); pr("notified/infections %", B$fl[,k,1]/B$fl[,k,2], 100) }
cat("\n-- ratios 2024/2008\n"); pr("notified", B$fl[,17,1]/B$fl[,1,1]); pr("infections", B$fl[,17,2]/B$fl[,1,2]); pr("notified share", (B$fl[,17,1]/B$fl[,17,2])/(B$fl[,1,1]/B$fl[,1,2])); pr("m0", P$m0[,18]/P$m0[,1]); pr("Rc", Rc[,18]/Rc[,1]); cat("population", pop[M]/pop[1], "\nP(prevalence 2025 < 2008):", mean(prevA[,18] < prevA[,1]), "\n")
cat("\n-- ratios 2024/2013\n"); ipp <- function(k) B$fl[,k,2]/((Nh(B)[,k]+Nh(B)[,k+1])/2)
pr("notified", B$fl[,17,1]/B$fl[,6,1]); pr("infections", B$fl[,17,2]/B$fl[,6,2]); pr("infections per person", ipp(17)/ipp(6)); pr("notified share", (B$fl[,17,1]/B$fl[,17,2])/(B$fl[,6,1]/B$fl[,6,2]))
cat("\n-- undiagnosed class, 1 January 2008 / 2014 / 2025\n"); for (k in c(1, 7, 18)) { pr("delta x1e-4 (per day)", P$del[,k]/yr, 1e4); pr("later diagnosis %", later[,k], 100); pr("mean stay (days)", 365/a3[,k]) }
cat("\n-- constants\n"); pr("protection 1/xi (days)", yr/P$xi); pr("latent days", yr/P$sig); pr("p0", P$p0, 100); pr("b1", P$b1); pr("b2", P$b2); pr("C", P$C); pr("C/omega %", P$C/fx$omega, 100)
cat("\n-- scenarios 2036: new infections (M), ITN use (%), difference with baseline (%)\n")
for (s in names(scen)) { S <- scen[[s]]; pr(paste(s, "inf"), S$fl[,KT,2], 1e-6); pr(paste(s, "use"), S$st[,KT+1,8], 100); pr(paste(s, "prev"), (S$st[,KT+1,3]+S$st[,KT+1,4])/Nh(S)[,KT+1], 100)
  pr(paste(s, "diff%"), (S$fl[,KT,2]/B$fl[,KT,2] - 1)*100); pr(paste(s, "cum diff M"), rowSums(S$fl[,18:KT,2]) - rowSums(B$fl[,18:KT,2]), 1e-6) }
# posterior-mean baseline used for Rc maps, thresholds and theory checks
k <- nd(2025); bs <- list(p = mean(p[,k]), m0 = mean(P$m0[,k]), sig = mean(P$sig), del = mean(P$del[,k]), rho = mean(P$rho[,k]), xi = mean(P$xi))
RcB <- function(p = bs$p, m0 = bs$m0, f = fx) Rc_fun(p, m0*f$mum/(f$mum + f$phi*p*f$ek), bs$sig, bs$del, bs$rho, f)
cat("\n-- baseline 2024\n"); print(unlist(bs)); cat("Rc", RcB(), " Rc(p=1)", RcB(p = 1), " Rc(0)", RcB(p = 0), "\n")
f <- fx; a1 <- bs$sig+f$muh; a2 <- f$nud+f$muh+f$muhd; a3b <- f$nund+f$muh+f$muhnd+bs$del
cD <- bs$sig/(a1*a2)*(bs$rho+(1-bs$rho)*bs$del/a3b); cN <- (1-bs$rho)*bs$sig/(a1*a3b); cR <- (f$nud*cD+f$nund*cN)/(bs$xi+f$muh)
H1 <- 1/a1+cD+cN+cR; pid <- f$muhd*cD+f$muhnd*cN; A <- f$pm*f$phi*(1-bs$p*f$u)*(f$al*cD+cN); muv <- f$mum+f$phi*bs$p*f$ek
cat("zeta", sqrt(f$muh/(f$muh+max(f$muhd,f$muhnd))), " pi_d", pid, " muh(H1+A/muv)", f$muh*(H1+A/muv), " Tc", f$al*(f$nund+f$muh+f$muhnd)/(f$nud+f$muh+f$muhd), "\n")
g1 <- function(v, w) { ff <- fx; ff[[w]] <- v; RcB(f = ff) }
for (w in c("ek","er")) cat(w, "needed for Rc=1:", tryCatch(uniroot(function(v) g1(v, w) - 1, c(0, 1))$root, error = function(e) NA), " Rc at 1:", g1(1, w), "\n")
for (pp in c(.6,.8,1)) cat("p =", pp, " ek needed for Rc=1:", tryCatch(uniroot(function(v) RcB(p = pp, f = modifyList(fx, list(ek = v))) - 1, c(0, 1))$root, error = function(e) NA), "\n")
cat("p needed:", tryCatch(uniroot(function(v) RcB(p = v) - 1, c(0, 1))$root, error = function(e) NA), "\n")

## ---- 10. PRCC of Rc -------------------------------------------------
set.seed(seed); n <- 2000
rg <- rbind(p=c(.2,.9), ek=c(.1,.7), er=c(.2,.8), al=c(.2,1), ph=c(.3,.9), pm=c(.1,.5), m0=bs$m0*c(.5,1.5),
            sig=yr/c(14,7), del=unname(quantile(P$del[,k], c(.025,.975))), rho=unname(quantile(P$rho[,k], c(.025,.975))),
            phi=fx$phi*c(.7,1.3), mum=fx$mum*c(.7,1.3), gam=fx$gam*c(.7,1.3), nud=fx$nud*c(.7,1.3), nund=fx$nund*c(.7,1.3),
            muhd=fx$muhd*c(.5,1.5), muhnd=fx$muhnd*c(.5,1.5))
L <- sapply(rownames(rg), function(v) rg[v,1] + (rg[v,2]-rg[v,1])*(sample(n) - runif(n))/n)
ff <- modifyList(fx, as.list(as.data.frame(L))[c("ek","er","al","ph","pm","phi","mum","gam","nud","nund","muhd","muhnd")])
yR <- Rc_fun(L[,"p"], L[,"m0"]*ff$mum/(ff$mum + ff$phi*L[,"p"]*ff$ek), L[,"sig"], L[,"del"], L[,"rho"], ff)
RR <- apply(cbind(L, yR), 2, rank); iC <- solve(cor(RR)); q <- ncol(L)
prcc <- -iC[1:q, q+1]/sqrt(diag(iC)[1:q]*iC[q+1, q+1]); tt <- prcc*sqrt((n-1-q)/(1-prcc^2)); pv <- 2*pt(-abs(tt), n-1-q)
prcc <- data.frame(par = colnames(L), prcc, sig = pv < .01); cat("\n-- PRCC\n"); print(prcc[order(prcc$prcc), ], row.names = FALSE)
R1 <- sapply(c(.8, 1), function(q) Rc_fun(q, P$m0[,18]*fx$mum/(fx$mum + fx$phi*q*fx$ek), P$sig, P$del[,18], P$rho[,18]))
cat("\n-- Rc in 2024 if use were 80% / 100%\n"); pr("Rc(0.8)", R1[,1]); pr("Rc(1)", R1[,2]); cat("P(Rc(1) < 1) =", mean(R1[,2] < 1), "\n")
cat("cases used / fitted (M)\n"); print(rbind(cases/1e6, colMeans(B$fl[,1:M,1])/1e6), digits = 3)
cat("\nPosterior sd of raw variables (1 = prior)\n"); print(round(apply(X[, 1:9], 2, sd), 2))
sink(); cat(readLines(file.path(out_dir, "summary.txt")), sep = "\n")

## ---- 11. Figures ----------------------------------------------------
if (!make_figures) { cat("Finished without figures.\n"); quit(save = "no") }
# Drawn at the final printed width (160 mm), vector PDF plus 600 dpi PNG.
fam <- if (.Platform$OS.type == "windows") "Arial" else "Helvetica"
ink <- "#1A1A1A"; blue <- "#0072B2"; org <- "#D55E00"; grn <- "#009E73"; pur <- "#7B5EA7"; gold <- "#E69F00"; grey <- "#6B6B6B"
th <- theme_classic(base_size = 8, base_family = fam) +
  theme(axis.line = element_line(linewidth = .35, colour = ink), axis.ticks = element_line(linewidth = .35, colour = ink),
        axis.text = element_text(size = 7, colour = ink), axis.title = element_text(size = 8, colour = ink),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = .25),
        plot.tag = element_text(size = 10, face = "bold"), plot.tag.position = c(0.02, 0.985),
        plot.margin = margin(7, 6, 4, 4), legend.text = element_text(size = 7), legend.title = element_text(size = 8),
        legend.key.height = unit(3.5, "mm"), legend.background = element_blank())
mm <- 1/25.4; wid <- 160*mm
save_fig <- function(g, name, h, w = wid) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), g, width = w, height = h*mm, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(name, ".png")), g, width = w, height = h*mm, dpi = 600, bg = "white")
}
yb <- scale_x_continuous(breaks = seq(2008, 2024, 4), limits = c(2007.6, 2025.2))
rib <- function(q, x, ylab, col, zero = TRUE) {
  g <- ggplot(cbind(q, x = x), aes(x, mean)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = col, alpha = .2) +
    geom_line(colour = col, linewidth = .6) + labs(x = "Year", y = ylab) + yb + th
  if (zero) g + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .06))) else g
}
h  <- 1:(M+1); xh <- nodes[h]
tags <- plot_annotation(tag_levels = "A")

# Figure: fit to the data
used <- data.frame(x = years, y = cases/1e6, k = "Used in the estimation")
raw  <- data.frame(x = years, y = cases_raw/1e6, k = "Initial compilation, not used")[cases_raw != cases, ]
pt <- rbind(used, raw); pt$k <- factor(pt$k, c("Used in the estimation", "Initial compilation, not used"))
leg_in <- theme(legend.position = "inside", legend.position.inside = c(.02, 1), legend.justification = c(0, 1), legend.title = element_blank())
f1 <- rib(qs(B$fl[,1:M,1])/1e6, years, "Notified cases\n(millions per year)", blue) +
  geom_point(data = pt, aes(x, y, shape = k), size = 1.4, colour = ink) + scale_shape_manual(values = c(16, 4)) + leg_in
eb <- function(o, inv, tr) { o$lo <- 100*inv(tr(o$y) - 1.96*o$sd); o$hi <- 100*inv(tr(o$y) + 1.96*o$sd); o$y <- 100*o$y; o }
pts <- function(o) list(geom_errorbar(data = o, aes(x = t, ymin = lo, ymax = hi), inherit.aes = FALSE, width = .4, linewidth = .4, colour = ink),
                        geom_point(data = o, aes(t, y), size = 1.6, colour = ink))
f2 <- rib(qs(p[,h])*100, xh, "ITN use\n(% of population)", grn) + pts(eb(itn, plogis, qlogis))
f3 <- rib(qs(prevA[,h])*100, xh, "Infection prevalence\n(% of population)", org) + pts(eb(prev, exp, log))
tst <- data.frame(x = years, y = cases/1e6, k = ifelse(years > 2019, "Held out, 2020-2024", "Used in the fit, 2008-2019"))
tst$k <- factor(tst$k, c("Used in the fit, 2008-2019", "Held out, 2020-2024"))
f4 <- rib(val/1e6, years, "Notified cases\n(millions per year)", blue) + geom_vline(xintercept = 2019.5, linetype = 3, linewidth = .4) +
  geom_point(data = tst, aes(x, y, shape = k), size = 1.4, colour = ink, fill = "white") + scale_shape_manual(values = c(16, 21)) + leg_in
save_fig((f1 + f2)/(f3 + f4) + tags, "fig3_fit", 125)

# Figure: estimated parameters
g <- list(rib(qs(P$rho[,h]), xh, expression(atop("Proportion diagnosed", "at onset,"~rho)), pur),
          rib(qs(later[,h])*100, xh, "Undiagnosed infections\ndiagnosed later (%)", grn),
          rib(qs(det[,h])*100, xh, "Infections ever\ndiagnosed (%)", blue),
          rib(qs(P$m0[,h]), xh, expression(atop("Mosquitoes per person", "without nets,"~italic(m)[0])), org),
          rib(qs(Rc[,h]), xh, expression(atop("Control reproduction", "number,"~italic(R)[c])), ink) + geom_hline(yintercept = 1, linetype = 2, linewidth = .4) +
            annotate("text", x = 2025, y = .55, label = "italic(R)[c] == 1", parse = TRUE, hjust = 1, size = 2.3, family = fam),
          rib(qs(bite[,h]/yr), xh, expression(atop("Effective biting rate,", italic(a)(italic(p))~"(per day)")), blue))
save_fig(wrap_plots(g, ncol = 3) + tags, "fig4_parameters", 115)

# Figure: state variables
nmS <- paste0(c("Susceptible\nhumans","Exposed\nhumans","Diagnosed infectious\nhumans","Undiagnosed infectious\nhumans",
                "Recovered\nhumans","Susceptible\nmosquitoes","Infectious\nmosquitoes"), " (millions)")
cl <- c(blue, gold, org, pur, grn, blue, org)
g <- lapply(1:7, function(j) rib(qs(B$st[,h,j])/1e6, xh, nmS[j], cl[j]) + labs(tag = LETTERS[j]))
key <- ggplot() + annotate("rect", xmin = 0, xmax = 1, ymin = 1.6, ymax = 2, fill = grey, alpha = .25) + annotate("segment", x = 0, xend = 1, y = 2.8, yend = 2.8, colour = grey, linewidth = .6) +
  annotate("text", x = 1.3, y = c(2.8, 1.8), label = c("Ensemble mean", "95% interval"), hjust = 0, size = 2.6, family = fam, colour = ink) +
  coord_cartesian(xlim = c(-.6, 5), ylim = c(0, 4.6)) + theme_void()
save_fig(wrap_plots(c(g, list(key)), design = "ABC\nDEH\nFG#"), "fig5_states", 155)

# Figure: scenarios
lab <- c(high = "Cost raised by half", base = "Baseline cost", low = "Cost halved", camp = "New campaigns")
cs <- setNames(c(pur, gold, grn, blue), lab); lt <- setNames(c("42", "solid", "72", "solid"), lab)
sc <- function(fun, x, yl, fut) {
  D <- do.call(rbind, lapply(names(lab), function(s) cbind(qs(fun(scen[[s]])), x = x, s = lab[[s]])))
  D$s <- factor(D$s, lab); H <- D[D$s == "Baseline cost" & D$x <= fut, ]; D <- D[D$x >= fut, ]
  ggplot(D, aes(x, mean)) + geom_ribbon(data = D[D$s == "Baseline cost", ], aes(ymin = lo, ymax = hi), fill = gold, alpha = .18) +
    geom_ribbon(data = H, aes(ymin = lo, ymax = hi), fill = "grey60", alpha = .35) + geom_line(data = H, colour = ink, linewidth = .6) +
    geom_line(aes(colour = s, linetype = s), linewidth = .65) + geom_vline(xintercept = fut, linetype = 3, linewidth = .4) +
    scale_colour_manual(values = cs) + scale_linetype_manual(values = lt) + scale_x_continuous(breaks = seq(2008, 2036, 7)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .06))) + labs(x = "Year", y = yl, colour = NULL, linetype = NULL) + th }
rm2 <- (P$rho[,1:KT] + P$rho[,1:KT+1])/2
g <- list(sc(function(S) 100*S$st[,,8], nodes, "ITN use\n(% of population)", 2025), sc(function(S) S$fl[,,2]/1e6, yrs, "New infections\n(millions per year)", 2024),
          sc(function(S) S$fl[,,2]*rm2/1e6, yrs, "New infections diagnosed\nat onset (millions per year)", 2024),
          sc(function(S) S$fl[,,2]*(1 - rm2)/1e6, yrs, "New infections undiagnosed\nat onset (millions per year)", 2024))
save_fig(wrap_plots(g, ncol = 2) + plot_layout(guides = "collect") + tags & theme(legend.position = "bottom", legend.key.width = unit(9, "mm")), "fig6_scenarios", 130)

# Figure: sensitivity of Rc (PRCC, Rc map, Tc map)
lb <- c(p="italic(p)", ek="epsilon[k]", er="epsilon[r]", al="alpha", ph="italic(p)[h]", pm="italic(p)[m]", m0="italic(m)[0]", sig="sigma[h]", del="delta[h]", rho="rho", phi="phi", mum="mu[m]", gam="gamma[m]", nud="nu[d]", nund="nu[nd]", muhd="mu[h*','*d]", muhnd="mu[h*','*nd]")
prcc <- prcc[order(prcc$prcc), ]; prcc$par <- factor(prcc$par, prcc$par)
s1 <- ggplot(prcc, aes(prcc, par, fill = prcc > 0)) + geom_col(width = .65, show.legend = FALSE) + geom_vline(xintercept = 0, linewidth = .35) +
  geom_text(aes(label = ifelse(sig, "*", ""), x = prcc + .05*sign(prcc)), vjust = .78, size = 3) + scale_fill_manual(values = c(blue, org)) +
  scale_y_discrete(labels = function(v) parse(text = lb[v])) + scale_x_continuous(limits = c(-1.05, 1.05), breaks = seq(-1, 1, .5)) +
  labs(x = expression("Partial rank correlation coefficient with"~italic(R)[c]), y = "Model parameter") + th +
  theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "grey92", linewidth = .25))
mapth <- th + theme(legend.key.width = unit(3, "mm"), legend.key.height = unit(7, "mm"), panel.grid.major.y = element_blank())
G <- expand.grid(p = seq(0, 1, .01), ek = seq(0, 1, .01)); G$Rc <- RcB(p = G$p, f = modifyList(fx, list(ek = G$ek)))
cl2 <- do.call(rbind, lapply(2:6, function(v) data.frame(v = v, ek = .8, p = 100*uniroot(function(q) RcB(p = q, f = modifyList(fx, list(ek = .8))) - v, c(0, 1))$root)))
s2 <- ggplot(G, aes(100*p, ek)) + geom_raster(aes(fill = Rc)) + scale_fill_viridis_c(name = expression(italic(R)[c])) +
  geom_contour(aes(z = Rc), breaks = 2:6, colour = "white", linewidth = .3) + geom_contour(aes(z = Rc), breaks = 1, colour = "white", linewidth = .8, linetype = 2) +
  geom_text(data = cl2, aes(p, ek, label = v), colour = "white", size = 2.5, nudge_x = 2.6, family = fam) +
  annotate("point", x = 100*bs$p, y = fx$ek, shape = 21, fill = "white", size = 2.2) + annotate("text", x = 88, y = .85, label = "italic(R)[c] < 1", parse = TRUE, colour = "white", size = 2.6, family = fam) +
  labs(x = "ITN use (% of population)", y = expression("ITN killing probability,"~epsilon[k])) + coord_cartesian(expand = FALSE) + mapth
Tm <- expand.grid(d = seq(1, 300, 2), a = seq(0, 1, .01)); Tm$T <- Tm$a*(fx$nund+fx$muh+fx$muhnd)/(yr/Tm$d+fx$muh+fx$muhd)
s3 <- ggplot(Tm, aes(d, a)) + geom_raster(aes(fill = T)) + scale_fill_viridis_c(name = expression(italic(T)[c])) + geom_contour(aes(z = T), breaks = 1, colour = "white", linewidth = .8, linetype = 2) +
  annotate("point", x = yr/fx$nud, y = fx$al, shape = 21, fill = "white", size = 2.2) + annotate("text", x = 262, y = .95, label = "italic(T)[c] > 1", parse = TRUE, colour = ink, size = 2.6, family = fam) +
  labs(x = expression("Infectious period of diagnosed cases,"~1/nu[d]~"(days)"), y = expression("Relative infectiousness,"~alpha)) + coord_cartesian(expand = FALSE) + mapth
save_fig(s1/(s2 + s3) + plot_layout(heights = c(1.15, 1)) + tags, "fig2_sensitivity", 150)

write.csv(data.frame(year = years, cases_compiled = cases_raw, cases_used = cases, qs(B$fl[,1:M,1])), file.path(out_dir, "fit_cases.csv"), row.names = FALSE)
cat("Done. Figures in", normalizePath(fig_dir), "\n")

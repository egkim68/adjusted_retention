# =====================================================================================
# A Duration-Adjusted Retention Indicator for Ranked Lists
# Complete code: simulation, hypothesis tests, tables, and figures in one file.
# R 4.3 or later, base packages only. Works on Windows, macOS, and Linux.
# HOW TO RUN: set OUT_ROOT below, then copy and paste this whole file into the R console.
# The output folder is created automatically. Run time: about 12-20 minutes.
# =====================================================================================

OUT_ROOT <- "C:/adjusted_retention/output"   # where results are written; change as needed
MODE_RUN <- "confirm"   # "confirm" reproduces the paper; "explore" reproduces the exploratory run

dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(SIM_MODE = MODE_RUN, SIM_OUTPUT_ROOT = OUT_ROOT, SIM_CORES = "2")
RNGkind("L'Ecuyer-CMRG")
t_start <- Sys.time()

# -------------------------------------------------------------------------------------
# Random-number streams. The published results were produced with parallel::mclapply on
# 2 cores, where each core receives its own L'Ecuyer-CMRG stream. mclapply cannot run in
# parallel on Windows, so this replacement runs the same two streams one after the other.
# It gives identical numbers on every system.
# -------------------------------------------------------------------------------------
mclapply <- function(X, FUN, ..., mc.cores = 2L, mc.set.seed = TRUE) {
  cores <- min(as.integer(mc.cores), length(X)); if (cores < 2L) return(lapply(X, FUN, ...))
  seed0 <- get(".Random.seed", envir = .GlobalEnv); st <- seed0; res <- vector("list", length(X))
  for (i in seq_len(cores)) {
    st <- parallel::nextRNGStream(st); assign(".Random.seed", st, envir = .GlobalEnv)
    for (j in seq(i, length(X), by = cores)) res[[j]] <- FUN(X[[j]], ...)
  }
  assign(".Random.seed", seed0, envir = .GlobalEnv); res
}

# =====================================================================================
# PART 1. SIMULATION (writes rep.csv and sens.csv)
# Terms: Pi = relative retention; PiC = adjusted retention (10 duration classes);
# PiC5 = adjusted retention (5 classes); "continuity" and "ten" = uninterrupted duration.
# =====================================================================================
# SIMULATION v5: does rank add information beyond continuity (uninterrupted duration)? Continuity-adjusted excess persistence, fixed top-k depths. (Internal variable "ten" is the uninterrupted duration.)
# Run:  SIM_MODE=pilot|explore|confirm  SIM_OUTPUT_ROOT=<folder>  SIM_CORES=<n>  Rscript persistence_continuity_sim.R
# Model. A ranked list of N members. Member i has a permanent component z_i ~ N(0,1) and a transitory AR(1) component w_it (coefficient PHI_W, stationary SD SD_W).
# Score x_it = z_i + lambda * log(duration_it) + w_it. Rank 1 = highest score. r_it = (rank-1)/(N-1) in [0,1] (0 best).
# Each transition exactly X = round(EXIT*N) members leave. They are drawn without replacement with weights exp(beta*r_it + gamma*u_i - delta*log(duration_it)),
# where u_i ~ N(0,1) is an unobserved member frailty independent of z_i. Leavers are replaced by new members (duration 1, fresh z, u, w). A leaver never returns.
#   beta   = effect of current rank on exit (0 = rank carries no information about exit)
#   delta  = duration dependence of exit (exit weight falls with log duration)
#   lambda = link between uninterrupted duration and score
#   gamma  = unobserved persistent frailty (nuisance heterogeneity)
# Measures. Pi = depth-weighted excess persistence against the random-exit benchmark S(h) = (1 - X/N)^h.
#   PiC = same with the continuity-adjusted benchmark S_C: exit probabilities estimated per period within classes of uninterrupted duration (1, 2, 3-4, 5-8, 9+ periods on the list).
SEED <- c(pilot = 1101L, explore = 7931L, confirm = 9523L); MODE <- Sys.getenv("SIM_MODE", unset = "pilot")
ROOT <- Sys.getenv("SIM_OUTPUT_ROOT", unset = "N:/paper-simulation-persistence"); CORES <- as.integer(Sys.getenv("SIM_CORES", unset = "2"))
REPS <- c(pilot = 20L, explore = 150L, confirm = 500L)[[MODE]]; OUT <- file.path(ROOT, paste0("continuity_", MODE)); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
NN <- 200L; EXIT0 <- 0.10; TN <- 46L; STARTS <- c(21L, 24L, 27L, 30L, 33L, 36L); LAGS <- c(1L, 2L, 3L, 5L, 10L)
PHI_W <- 0.7; SD_W <- 0.7; CLS <- c(0, 1, 2, 4, 8, Inf); CLF <- c(0, 1, 2, 3, 4, 6, 8, 11, 16, 24, Inf);   # coarse (5) and fine (10) classes of uninterrupted duration
 KS <- c(5L, 10L, 20L, 50L)   # fixed top-k depths; k = 0 codes the depth-weighted summary over all list positions
GRID <- expand.grid(beta = c(0, 1, 2), delta = c(0, 0.5, 1), lambda = c(0, 0.5, 1), gamma = c(0, 1))
if (MODE == "pilot") GRID <- GRID[c(1, 27, 28, 54), ]
SENS <- rbind(expand.grid(N = c(50L, 800L), EXIT = c(0.05, 0.20), beta = 0, delta = 0, lambda = 0, gamma = 0), expand.grid(N = c(50L, 800L), EXIT = c(0.05, 0.20), beta = 0, delta = 1, lambda = 1, gamma = 0),
              expand.grid(N = c(50L, 800L), EXIT = c(0.05, 0.20), beta = 1, delta = 0.5, lambda = 0.5, gamma = 1), expand.grid(N = c(50L, 800L), EXIT = c(0.05, 0.20), beta = 2, delta = 1, lambda = 1, gamma = 0))
SENS_REPS <- c(pilot = 5L, explore = 60L, confirm = 200L)[[MODE]]
library(parallel)

one_run <- function(beta, delta, lambda, gamma, N = NN, EXIT = EXIT0) {
  X <- as.integer(round(EXIT * N))
  ten <- matrix(0L, TN, N); rk <- matrix(0L, TN, N); id <- matrix(0L, TN, N)      # per period and slot: uninterrupted duration, rank, member id
  z <- rnorm(N); u <- rnorm(N); w <- rnorm(N, 0, SD_W); tn <- rep(1L, N); ids <- seq_len(N); nid <- N + 1L; a <- sqrt(1 - PHI_W^2) * SD_W
  for (s in seq_len(TN)) {
    x <- z + lambda * log(tn) + w; r <- rank(-x, ties.method = "first"); ten[s, ] <- tn; rk[s, ] <- r; id[s, ] <- ids
    if (s == TN) break
    wt <- exp(beta * (r - 1) / (N - 1) + gamma * u - delta * log(tn))
    leave <- order(runif(N)^(1 / wt), decreasing = TRUE)[seq_len(X)]                # weighted draw without replacement (Efraimidis-Spirakis)
    w <- PHI_W * w + a * rnorm(N); tn <- tn + 1L
    z[leave] <- rnorm(X); u[leave] <- rnorm(X); w[leave] <- rnorm(X, 0, SD_W); tn[leave] <- 1L; ids[leave] <- nid:(nid + X - 1L); nid <- nid + X
  }
  Emat <- function(brk) { nb <- length(brk) - 1L; cl <- matrix(pmin(nb, pmax(1L, as.integer(cut(ten, brk, labels = FALSE)))), TN, N); E <- matrix(0, TN, nb)   # E[s, b]: exit rate at transition s-1 -> s among members of class b at s-1
    for (s in 2:TN) { gone <- !(id[s - 1, ] %in% id[s, ]); for (b in seq_len(nb)) { m <- cl[s - 1, ] == b; E[s, b] <- if (any(m)) mean(gone[m]) else 0 } }; E }
  bench <- function(E, brk, t, h, tt) { Si <- rep(1, N); lo <- brk[-length(brk)] + 1; for (q in 0:(h - 1)) Si <- Si * (1 - E[t + 1L + q, pmin(length(lo), findInterval(tt + q, lo))]); cumsum(Si) / seq_len(N) }
  E1 <- Emat(CLS); E2 <- Emat(CLF)
  nd <- length(KS) + 1L; acc <- matrix(0, length(LAGS) * nd, 7L)
  for (t in STARTS) { o <- order(rk[t, ]); mem <- id[t, o]; tt <- ten[t, o]; k <- seq_len(N)
    for (j in seq_along(LAGS)) { h <- LAGS[j]; ret <- as.numeric(mem %in% id[t + h, ]); rho <- cumsum(ret) / k
      S <- (1 - X / N)^h; pik <- (rho - S) / (1 - S)
      SC <- bench(E1, CLS, t, h, tt); SF <- bench(E2, CLF, t, h, tt)
      wt <- function(Sx) { ok <- (1 - Sx) > 1e-8; if (any(ok)) sum(k[ok] * (rho[ok] - Sx[ok]) / (1 - Sx[ok])) / sum(k[ok]) else NA }
      pic <- (rho - SC) / (1 - SC); pif <- (rho - SF) / (1 - SF)
      acc[(j - 1L) * nd + seq_len(nd), ] <- acc[(j - 1L) * nd + seq_len(nd), ] + rbind(c(sum(k * pik) / sum(k), wt(SC), wt(SF), rho[N], S, SC[N], SF[N]), cbind(pik[KS], pic[KS], pif[KS], rho[KS], S, SC[KS], SF[KS]))
    } }
  out <- data.frame(lag = rep(LAGS, each = nd), depth = rep(c(0L, KS), length(LAGS)), acc / length(STARTS)); names(out)[3:9] <- c("Pi", "PiC5", "PiC", "rho", "S", "SC5", "SC")   # PiC5: 5 coarse classes; PiC: 10 fine classes (primary)
  out
}
set.seed(SEED[[MODE]], kind = "L'Ecuyer-CMRG")
t0 <- Sys.time()
rows <- mclapply(seq_len(nrow(GRID)), function(g) { p <- GRID[g, ]
  do.call(rbind, lapply(seq_len(REPS), function(rep) { m <- one_run(p$beta, p$delta, p$lambda, p$gamma)
    data.frame(p, rep = rep, m, row.names = NULL) })) }, mc.cores = CORES, mc.set.seed = TRUE)
D <- do.call(rbind, rows); write.csv(D, file.path(OUT, "rep.csv"), row.names = FALSE)
rows2 <- mclapply(seq_len(nrow(SENS)), function(g) { p <- SENS[g, ]
  do.call(rbind, lapply(seq_len(SENS_REPS), function(rep) { m <- one_run(p$beta, p$delta, p$lambda, p$gamma, p$N, p$EXIT)
    data.frame(p, rep = rep, m, row.names = NULL) })) }, mc.cores = CORES, mc.set.seed = TRUE)
write.csv(do.call(rbind, rows2), file.path(OUT, "sens.csv"), row.names = FALSE)
cat(MODE, ": ", nrow(GRID), "cells x", REPS, "reps in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")

# =====================================================================================
# PART 2. HYPOTHESIS TESTS AND TABLES (writes tables/*.csv)
# =====================================================================================
# TABLES v5 (continuity study). Reads <root>/continuity_<MODE>/rep.csv and sens.csv; writes tables/*.csv. Base R only.
# AMENDMENT 2026-10-17 (after the confirmatory run, before any table was read): replications with an undefined value (benchmark equal to 1 in a start period) are dropped with na.rm; see docs/PROTOCOL_continuity_v5.md section 6.
# Measures: Pi (random-exit benchmark), PiC (continuity-adjusted, 10 classes of uninterrupted duration; primary), PiC5 (5 coarse classes).
# depth 0 = depth-weighted summary over all list positions; depth 5, 10, 20, 50 = fixed top-k cohorts.
MODE <- Sys.getenv("SIM_MODE", unset = "confirm"); ROOT <- Sys.getenv("SIM_OUTPUT_ROOT", unset = "N:/paper-simulation-persistence")
OUT <- file.path(ROOT, paste0("continuity_", MODE)); TAB <- file.path(OUT, "tables"); dir.create(TAB, showWarnings = FALSE)
D <- read.csv(file.path(OUT, "rep.csv")); L5 <- D[D$lag == 5, ]; key <- function(d) paste(d$beta, d$delta, d$lambda, d$gamma)
FIX <- c(10, 20, 50)                                                                     # fixed depths with hypothesis tests; k = 5 is descriptive (cohort of five members, noisy)
M1 <- 0.02; M2 <- 0.04; M3 <- 0.05; M4 <- 0.03; M5 <- 0.08; M6W <- 0.03; M6F <- 0.05; M8 <- 0.03; M9 <- 0.02; M10 <- 0.05; M11 <- 0.06   # margins fixed in docs/PROTOCOL_continuity_v5.md
cells <- unique(L5[c("beta", "delta", "lambda", "gamma")]); rownames(cells) <- NULL
cellstat <- function(v, dp, d = L5) { d <- d[d$depth == dp, ]; do.call(rbind, lapply(seq_len(nrow(cells)), function(i) { x <- d[[v]][key(d) == key(cells[i, ])]
  x <- x[!is.na(x)]; data.frame(cells[i, ], depth = dp, mean = mean(x), se = sd(x) / sqrt(length(x)), n = length(x)) })) }
pone <- function(m, se, n, margin, dir) pt((if (dir == "gt") (m - margin) else (margin - m)) / se, n - 1)
iut_gt <- function(cs, margin) max(1 - pone(cs$mean, cs$se, cs$n, margin, "gt"))
iut_eq <- function(cs, margin) max(pmax(1 - pone(cs$mean, cs$se, cs$n, -margin, "gt"), 1 - pone(cs$mean, cs$se, cs$n, margin, "lt")))
allcells <- do.call(rbind, lapply(c(0, 5, 10, 20, 50), function(dp) { a <- cellstat("Pi", dp); b <- cellstat("PiC", dp); c5 <- cellstat("PiC5", dp)
  merge(merge(a, b, by = c("beta", "delta", "lambda", "gamma", "depth"), suffixes = c("_Pi", "_PiC")), setNames(c5, c(names(c5)[1:5], "mean_PiC5", "se_PiC5", "n_PiC5")), by = c("beta", "delta", "lambda", "gamma", "depth")) }))
write.csv(allcells, file.path(TAB, "cells_lag5.csv"), row.names = FALSE)
sel0 <- function(d) d$beta == 0 & d$delta == 0 & d$gamma == 0; h2f <- function(d) d$beta == 0 & (d$delta > 0 | d$gamma > 0)
cs <- function(v, dps, sel) do.call(rbind, lapply(dps, function(dp) { a <- cellstat(v, dp); a[sel(a), ] }))
H <- list(); add <- function(id, cells, est, worst, crit, p) H[[length(H) + 1]] <<- data.frame(id = id, cells = cells, est = est, worst = worst, criterion = crit, p = p)
# H1 Propositions 1 and 2 under random exit, depth-weighted
a <- cs("Pi", 0, sel0); b <- cs("PiC", 0, sel0); add("H1", nrow(a), max(abs(c(a$mean, b$mean))), max(abs(c(a$mean, b$mean)) + 1.645 * c(a$se, b$se)), "90% intervals of both measures within +/-0.02", max(iut_eq(a, M1), iut_eq(b, M1)))
# H2 the same at fixed depths
a <- cs("Pi", FIX, sel0); b <- cs("PiC", FIX, sel0); add("H2", nrow(a) + nrow(b), max(abs(c(a$mean, b$mean))), max(abs(c(a$mean, b$mean)) + 1.645 * c(a$se, b$se)), "90% intervals within +/-0.04 at k = 10, 20, 50", max(iut_eq(a, M2), iut_eq(b, M2)))
# H3 false persistence in Pi (beta = 0, delta > 0 or gamma > 0) at depth 0, 10, 20, 50
a <- cs("Pi", c(0, FIX), h2f); add("H3", nrow(a), min(a$mean), min(a$mean - 1.645 * a$se), "Pi above 0.05 in every cell and depth", iut_gt(a, M3))
# H4 adjustment, depth-weighted
a <- cs("PiC", 0, h2f); add("H4", nrow(a), max(abs(a$mean)), max(abs(a$mean) + 1.645 * a$se), "90% interval of PiC within +/-0.03", iut_eq(a, M4))
# H5 adjustment at fixed depths
a <- cs("PiC", FIX, h2f); add("H5", nrow(a), max(abs(a$mean)), max(abs(a$mean) + 1.645 * a$se), "90% interval of PiC within +/-0.08 at k = 10, 20, 50", iut_eq(a, M5))
# H6 detection (beta > 0)
a <- cs("PiC", 0, function(d) d$beta > 0); b <- cs("PiC", FIX, function(d) d$beta > 0)
add("H6", nrow(a) + nrow(b), min(c(a$mean, b$mean)), min(c(a$mean - 1.645 * a$se, b$mean - 1.645 * b$se)), "PiC above 0.03 (depth-weighted) and 0.05 (k = 10, 20, 50) in every cell", max(iut_gt(a, M6W), iut_gt(b, M6F)))
# H7 dose response: PiC rises from beta 0 to 1 and from 1 to 2 within every (delta, lambda, gamma), at depth 0, 10, 20, 50
combos <- unique(L5[c("delta", "lambda", "gamma")]); pv <- c(); es <- c()
for (dp in c(0, FIX)) for (i in seq_len(nrow(combos))) for (bb in 0:1) { f <- function(be) L5$PiC[L5$depth == dp & L5$beta == be & L5$delta == combos$delta[i] & L5$lambda == combos$lambda[i] & L5$gamma == combos$gamma[i]]
  y <- f(c(0, 1)[bb + 1]); x <- f(c(1, 2)[bb + 1]); y <- y[!is.na(y)]; x <- x[!is.na(x)]; d <- mean(x) - mean(y); se <- sqrt(var(x) / length(x) + var(y) / length(y)); es <- c(es, d); pv <- c(pv, 1 - pt(d / se, length(x) - 1)) }
add("H7", length(es), min(es), NA, "PiC rises with beta in every step and depth", max(pv))
# H8 granularity: coarse classes leave more false persistence than fine classes at k = 20 (beta = 0, delta > 0, lambda > 0)
w <- L5[L5$depth == 20 & L5$beta == 0 & L5$delta > 0 & L5$lambda > 0, ]; w$d <- w$PiC5 - w$PiC
cc <- do.call(rbind, lapply(split(w, key(w)), function(z) { d <- z$d[!is.na(z$d)]; data.frame(mean = mean(d), se = sd(d) / sqrt(length(d)), n = length(d)) }))
add("H8", nrow(cc), min(cc$mean), min(cc$mean - 1.645 * cc$se), "PiC5 - PiC above 0.03 at k = 20 in every cell", iut_gt(cc, M8))
# H9 depth profile: rank information is larger in smaller cohorts, PiC(10) - PiC(50) above 0.02, mean within beta = 1 and beta = 2
w <- merge(L5[L5$depth == 10 & L5$beta > 0, c("beta", "delta", "lambda", "gamma", "rep", "PiC")], L5[L5$depth == 50 & L5$beta > 0, c("beta", "delta", "lambda", "gamma", "rep", "PiC")], by = c("beta", "delta", "lambda", "gamma", "rep"), suffixes = c("10", "50")); w$d <- w$PiC10 - w$PiC50
cc <- do.call(rbind, lapply(split(w, w$beta), function(z) { d <- z$d[!is.na(z$d)]; data.frame(mean = mean(d), se = sd(d) / sqrt(length(d)), n = length(d)) }))
add("H9", nrow(cc), min(cc$mean), min(cc$mean - 1.645 * cc$se), "PiC(10) - PiC(50) above 0.02, mean at each beta level", iut_gt(cc, M9))
# H10 lag: Pi(5) - Pi(1) above 0.05 in the H3 cells, depth-weighted
w <- merge(D[D$lag == 5 & D$depth == 0, c("beta", "delta", "lambda", "gamma", "rep", "Pi")], D[D$lag == 1 & D$depth == 0, c("beta", "delta", "lambda", "gamma", "rep", "Pi")], by = c("beta", "delta", "lambda", "gamma", "rep"), suffixes = c("5", "1"))
w$d <- w$Pi5 - w$Pi1; w <- w[h2f(w), ]; cc <- do.call(rbind, lapply(split(w, key(w)), function(z) { d <- z$d[!is.na(z$d)]; data.frame(mean = mean(d), se = sd(d) / sqrt(length(d)), n = length(d)) }))
add("H10", nrow(cc), min(cc$mean), min(cc$mean - 1.645 * cc$se), "Pi(5) - Pi(1) above 0.05 in every cell", iut_gt(cc, M10))
# H11 cost of adjustment: beta > 0 with delta = lambda = gamma = 0, |Pi - PiC| within 0.06, depth-weighted
a <- L5[L5$depth == 0 & L5$beta > 0 & L5$delta == 0 & L5$lambda == 0 & L5$gamma == 0, ]; a$d <- a$Pi - a$PiC
cc <- do.call(rbind, lapply(split(a, a$beta), function(z) { d <- z$d[!is.na(z$d)]; data.frame(mean = mean(d), se = sd(d) / sqrt(length(d)), n = length(d)) }))
add("H11", nrow(cc), max(abs(cc$mean)), max(abs(cc$mean) + 1.645 * cc$se), "90% interval of Pi - PiC within +/-0.06", iut_eq(cc, M11))
Ht <- do.call(rbind, H); Ht$p_holm <- p.adjust(Ht$p, "holm"); Ht$decision <- ifelse(Ht$p_holm < 0.05, ifelse(grepl("within", Ht$criterion), "Equivalent", "Supported"), "Not supported")
write.csv(Ht, file.path(TAB, "hypotheses.csv"), row.names = FALSE); print(Ht, digits = 3)
# canonical scenarios, all lags and depths
CAN <- data.frame(label = c("Random exit", "Duration-dependent exit", "Frailty only", "Continuity link and duration-dependent exit", "Rank effect", "Rank effect, continuity channels", "Strong rank effect", "Strong rank effect, continuity channels"),
  beta = c(0, 0, 0, 0, 1, 1, 2, 2), delta = c(0, 1, 0, 1, 0, 1, 0, 1), lambda = c(0, 0, 0, 1, 0, 1, 0, 1), gamma = c(0, 0, 1, 0, 0, 0, 0, 0))
mse <- function(x) { x <- x[!is.na(x)]; c(mean(x), sd(x) / sqrt(length(x))) }
can <- do.call(rbind, lapply(seq_len(nrow(CAN)), function(i) { d <- D[key(D) == key(CAN[i, ]), ]
  do.call(rbind, lapply(split(d, list(d$lag, d$depth)), function(z) { p <- mse(z$Pi); q <- mse(z$PiC); r <- mse(z$PiC5)
    data.frame(CAN[i, ], lag = z$lag[1], depth = z$depth[1], Pi = p[1], Pi_se = p[2], PiC = q[1], PiC_se = q[2], PiC5 = r[1], PiC5_se = r[2], rho = mean(z$rho), S = mean(z$S), SC = mean(z$SC)) })) }))
rownames(can) <- NULL; write.csv(can, file.path(TAB, "canonical_by_lag.csv"), row.names = FALSE)
if (file.exists(file.path(OUT, "sens.csv"))) { S <- read.csv(file.path(OUT, "sens.csv")); S <- S[S$lag == 5, ]
  sn <- aggregate(cbind(Pi, PiC, PiC5) ~ N + EXIT + beta + delta + lambda + gamma + depth, S, mean, na.action = na.pass); write.csv(sn, file.path(TAB, "sensitivity_lag5.csv"), row.names = FALSE) }
cat("Tables written to", TAB, "\n")

# =====================================================================================
# PART 3. FIGURES (writes figures/*.png)
# =====================================================================================
# FIGURES v5 (PNG only; separate from the simulation). Reads tables/canonical_by_lag.csv written by make_tables_continuity.R.
MODE <- Sys.getenv("SIM_MODE", unset = "confirm"); ROOT <- Sys.getenv("SIM_OUTPUT_ROOT", unset = "N:/paper-simulation-persistence")
OUT_DIR <- file.path(ROOT, paste0("continuity_", MODE)); FIG_DIR <- file.path(OUT_DIR, "figures"); dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
can <- read.csv(file.path(OUT_DIR, "tables", "canonical_by_lag.csv")); colP <- "#b5532a"; colT <- "#1f6f78"; colG <- "#b8932f"
lab <- c("Random exit" = "Random exit", "Duration-dependent exit" = "Duration-dependent\nexit", "Frailty only" = "Hidden stability",
         "Continuity link and duration-dependent exit" = "Duration-dependent exit\nand duration-rank link", "Rank effect" = "Rank effect",
         "Rank effect, continuity channels" = "Rank effect and\nduration channels")   # internal scenario names (left) -> labels in the paper (right)
# Figure 2: Pi and PiC at lag 5 in six scenarios, depth-weighted and top 10, 20, 50
c5 <- can[can$lag == 5, ]; labs <- names(lab); lab2 <- c("Random exit","Duration-dependent\nexit","Hidden stability","Duration-dependent\nexit and duration-\nrank link","Rank effect","Rank effect and\nduration channels"); names(lab2) <- labs; n <- length(labs); y <- rev(seq_len(n)); dps <- c(0, 10, 20, 50); ttl <- c("Depth-weighted", "Top 10", "Top 20", "Top 50")
png(file.path(FIG_DIR, "Fig_scenarios.png"), width = 5200, height = 3700, res = 1000); layout(rbind(1:4, c(5, 5, 5, 5)), widths = c(2.75, 1, 1, 1), heights = c(6.4, 1.3))
for (j in seq_along(dps)) { d <- c5[c5$depth == dps[j], ]; d <- d[match(labs, d$label), ]
  par(mar = c(5.6, if (j == 1) 9.6 else 0.5, 2.4, 0.5), mgp = c(3.4, 0.7, 0))
  plot(NA, xlim = c(-0.05, 1), ylim = c(0.5, n + 0.5), yaxt = "n", xlab = "Relative\nretention", ylab = "", main = ttl[j], cex.main = 1.05, cex.lab = 1, cex.axis = 0.95)
  abline(v = 0, col = "grey50"); abline(h = y, col = "grey90"); if (j == 1) axis(2, y, lab2[labs], las = 1, cex.axis = 0.95, tick = FALSE)
  points(d$Pi, y + 0.17, pch = 17, col = colP, cex = 0.9); points(d$PiC, y - 0.17, pch = 16, col = colT, cex = 0.9) }
par(mar = c(0, 0, 0, 0)); plot.new(); legend("center", c("Relative retention (random-exit benchmark)", "Adjusted retention"), pch = c(17, 16), col = c(colP, colT), ncol = 1, bty = "n", cex = 1.05, pt.cex = 0.95); dev.off()
# Figure 3: lag profiles in four scenarios, top 20 cohort
sc <- c("Duration-dependent exit", "Frailty only", "Rank effect", "Rank effect, continuity channels")
png(file.path(FIG_DIR, "Fig_lag_profiles.png"), width = 6400, height = 4900, res = 1320); layout(matrix(c(1, 2, 3, 4, 5, 5), 3, 2, byrow = TRUE), heights = c(6, 6, 1.2)); par(mar = c(3.3, 3.9, 3.7, 1.0), mgp = c(2.1, 0.7, 0))
for (s in sc) { d <- can[can$label == s & can$depth == 20, ]; d <- d[order(d$lag), ]; plot(NA, xlim = c(1, 10), ylim = c(-0.05, 1), xlab = "Lag (periods)", ylab = "Relative retention", main = lab[[s]], cex.main = 1.0, cex.lab = 1.0, cex.axis = 1.0)
  abline(h = 0, col = "grey50", lwd = 1); lines(d$lag, d$Pi, col = colP, lwd = 0.55, lty = 2); points(d$lag, d$Pi, pch = 17, col = colP, cex = 0.8); lines(d$lag, d$PiC, col = colT, lwd = 0.55); points(d$lag, d$PiC, pch = 16, col = colT, cex = 0.8) }
par(mar = c(0, 0, 0, 0)); plot.new(); legend("center", c("Relative retention", "Adjusted retention"), pch = c(17, 16), lty = c(2, 1), lwd = 0.55, col = c(colP, colT), ncol = 2, bty = "n", cex = 0.95, pt.cex = 1.1, seg.len = 2.5); dev.off()
# Figure 4: profile over fixed depth k at lag 5, with 5 coarse and 10 fine classes (series drawn slightly apart)
sc4 <- c("Duration-dependent exit", "Continuity link and duration-dependent exit", "Rank effect", "Rank effect, continuity channels"); kk <- c(5, 10, 20, 50); off <- c(0.92, 1, 1.08)   # small horizontal offsets so equal values stay visible
png(file.path(FIG_DIR, "Fig_depth_profiles.png"), width = 4800, height = 4700, res = 880); layout(matrix(c(1, 2, 3, 4, 5, 5), 3, 2, byrow = TRUE), heights = c(6.4, 6.4, 1.2)); par(mar = c(4.2, 4.4, 2.8, 0.5), mgp = c(2.6, 0.8, 0))
for (s in sc4) { d <- can[can$label == s & can$lag == 5 & can$depth %in% kk, ]; d <- d[order(d$depth), ]; plot(NA, xlim = c(4.4, 56), ylim = c(-0.05, 1), log = "x", xaxt = "n", xlab = "Top-k cohort (k)", ylab = "Relative retention", main = lab[[s]], cex.main = 1.0, cex.lab = 1.0, cex.axis = 1.0)
  axis(1, kk, cex.axis = 1.0); abline(h = 0, col = "grey50", lwd = 1)
  lines(d$depth * off[1], d$Pi, col = colP, lwd = 0.8, lty = 2); points(d$depth * off[1], d$Pi, pch = 17, col = colP, cex = 0.85)
  lines(d$depth * off[2], d$PiC5, col = colG, lwd = 0.8, lty = 3); points(d$depth * off[2], d$PiC5, pch = 15, col = colG, cex = 0.85)
  lines(d$depth * off[3], d$PiC, col = colT, lwd = 0.8); points(d$depth * off[3], d$PiC, pch = 16, col = colT, cex = 0.85) }
par(mar = c(0, 0, 0, 0)); plot.new(); legend("center", c("Relative retention", "Adjusted, 5 classes", "Adjusted, 10 classes"), pch = c(17, 15, 16), lty = c(2, 3, 1), lwd = 0.8, col = c(colP, colG, colT), ncol = 3, bty = "n", cex = 0.95, pt.cex = 1.4, seg.len = 2.5); dev.off()
cat("Figures written to", FIG_DIR, "\n")

# =====================================================================================
# PART 4. CHECK AGAINST THE PUBLISHED RESULTS (confirm mode)
# =====================================================================================
if (MODE_RUN == "confirm") {
  got <- read.csv(file.path(OUT_ROOT, "continuity_confirm", "tables", "hypotheses.csv"))
  ref_est <- c(0.00212311336126202, 0.00964294425497948, 0.121226180882844, 0.00406385129804723, 0.0422137909471584,
               0.043977615217399, 0.0387956796195177, 0.0407116456610549, 0.0498535880112676, 0.0576523916885987, 0.0424138790783613)
  ref_dec <- c("Equivalent", "Equivalent", "Supported", "Equivalent", "Equivalent", "Supported", "Supported", "Supported", "Supported", "Supported", "Equivalent")
  ok <- isTRUE(all.equal(got$est, ref_est, tolerance = 1e-8)) && identical(got$decision, ref_dec)
  cat(if (ok) "CHECK PASSED: results match the paper.\n" else "CHECK FAILED: results differ from the paper.\n")
}
cat("Done in", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), "minutes. Results are in", OUT_ROOT, "\n")

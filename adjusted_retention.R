# A Duration-Adjusted Retention Indicator for Ranked Lists
# Eungi Kim, Keimyung University
#
# This one file runs the whole study: the simulation, the hypothesis tests,
# the tables, and the figures. It needs R 4.3 or later and base R only.
#
# To run it, set OUT_ROOT below and paste the whole file into the R console
# (or source it). The output folder is created for you. A full run takes
# about 12-20 minutes and ends by comparing the results with the paper.
#
# The scripts in frozen/ are the versions fixed before the confirmatory run.
# This file does the same computations, rewritten to be easier to read.
#
# Names used in the code:
#   Pi    relative retention (random-exit benchmark)
#   PiC   adjusted retention with 10 duration classes (the main indicator)
#   PiC5  adjusted retention with 5 coarse classes
#   depth 0 means the depth-weighted summary; 5, 10, 20, 50 are top-k cohorts


# Settings ---------------------------------------------------------------

OUT_ROOT <- "C:/adjusted_retention/output"   # change this to any folder
MODE <- "confirm"   # "confirm" = the paper, "explore" = exploratory run, "pilot" = quick test

SEEDS <- c(pilot = 1101L, explore = 7931L, confirm = 9523L)
N_REPS <- c(pilot = 20L, explore = 150L, confirm = 500L)[[MODE]]
N_REPS_SENS <- c(pilot = 5L, explore = 60L, confirm = 200L)[[MODE]]

OUT_DIR <- file.path(OUT_ROOT, paste0("continuity_", MODE))
TAB_DIR <- file.path(OUT_DIR, "tables")
FIG_DIR <- file.path(OUT_DIR, "figures")
for (folder in c(OUT_DIR, TAB_DIR, FIG_DIR)) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
}

# The list
LIST_SIZE <- 200L      # members on the list
EXIT_RATE <- 0.10      # share of members replaced each period
N_PERIODS <- 46L       # periods simulated; the first 20 are burn-in
START_PERIODS <- c(21L, 24L, 27L, 30L, 33L, 36L)   # where cohorts are formed
LAGS <- c(1L, 2L, 3L, 5L, 10L)                     # follow-up lengths
DEPTHS <- c(5L, 10L, 20L, 50L)                     # top-k cohorts

# The transitory part of each member's score is an AR(1) process
AR_COEF <- 0.7
AR_SD <- 0.7   # stationary standard deviation

# Duration classes, written as break points for cut()
# Coarse: 1, 2, 3-4, 5-8, 9+ periods
# Fine:   1, 2, 3, 4, 5-6, 7-8, 9-11, 12-16, 17-24, 25+ periods
CLASSES_COARSE <- c(0, 1, 2, 4, 8, Inf)
CLASSES_FINE <- c(0, 1, 2, 3, 4, 6, 8, 11, 16, 24, Inf)

# The 54 conditions: rank effect, duration dependence, duration-rank link,
# and hidden stability
CONDITIONS <- expand.grid(beta = c(0, 1, 2), delta = c(0, 0.5, 1),
                          lambda = c(0, 0.5, 1), gamma = c(0, 1))
if (MODE == "pilot") CONDITIONS <- CONDITIONS[c(1, 27, 28, 54), ]

# Sensitivity runs: four scenarios with other list sizes and exit rates
sens_sizes <- expand.grid(N = c(50L, 800L), EXIT = c(0.05, 0.20))
SENS_CONDITIONS <- rbind(
  cbind(sens_sizes, beta = 0, delta = 0,   lambda = 0,   gamma = 0),
  cbind(sens_sizes, beta = 0, delta = 1,   lambda = 1,   gamma = 0),
  cbind(sens_sizes, beta = 1, delta = 0.5, lambda = 0.5, gamma = 1),
  cbind(sens_sizes, beta = 2, delta = 1,   lambda = 1,   gamma = 0)
)


# Random numbers -----------------------------------------------------------
#
# The published run used parallel::mclapply on two cores, with one
# L'Ecuyer-CMRG stream per core. mclapply does not run in parallel on
# Windows, so this version runs the same two streams one after the other.
# The numbers come out identical on every system.

RNGkind("L'Ecuyer-CMRG")

run_in_two_streams <- function(items, fun, n_streams = 2L) {
  n_streams <- min(n_streams, length(items))
  if (n_streams < 2L) return(lapply(items, fun))
  start_seed <- get(".Random.seed", envir = .GlobalEnv)
  stream_seed <- start_seed
  results <- vector("list", length(items))
  for (stream in seq_len(n_streams)) {
    stream_seed <- parallel::nextRNGStream(stream_seed)
    assign(".Random.seed", stream_seed, envir = .GlobalEnv)
    # each stream handles every second item, as mclapply does
    for (i in seq(stream, length(items), by = n_streams)) {
      results[[i]] <- fun(items[[i]])
    }
  }
  assign(".Random.seed", start_seed, envir = .GlobalEnv)
  results
}


# Part 1. Simulation ---------------------------------------------------------

# Exit rate of every duration class at every transition.
# rates[s, b] is the share of class-b members at period s - 1 who were gone
# at period s.
class_exit_rates <- function(breaks, duration, member_id) {
  n_classes <- length(breaks) - 1L
  n_periods <- nrow(duration)
  class_of <- cut(duration, breaks, labels = FALSE)
  class_of <- matrix(pmin(n_classes, pmax(1L, as.integer(class_of))), n_periods, ncol(duration))
  rates <- matrix(0, n_periods, n_classes)
  for (s in 2:n_periods) {
    left <- !(member_id[s - 1, ] %in% member_id[s, ])
    for (b in seq_len(n_classes)) {
      in_class <- class_of[s - 1, ] == b
      # an empty class gets an exit rate of 0
      rates[s, b] <- if (any(in_class)) mean(left[in_class]) else 0
    }
  }
  rates
}

# Adjusted benchmark for every cohort size k = 1, ..., N.
# Each member is followed through the classes it would pass as it ages,
# and its chances of staying are multiplied. The result for depth k is the
# average over the k best-ranked members.
adjusted_benchmark <- function(rates, breaks, start, lag, start_duration) {
  stay <- rep(1, length(start_duration))
  class_lower <- breaks[-length(breaks)] + 1
  for (q in 0:(lag - 1)) {
    class_now <- pmin(length(class_lower), findInterval(start_duration + q, class_lower))
    stay <- stay * (1 - rates[start + 1L + q, class_now])
  }
  cumsum(stay) / seq_along(stay)
}

# Depth-weighted summary: average over all cohort sizes, weighted by k,
# skipping sizes at which the benchmark equals 1
depth_weighted <- function(retention, benchmark, k) {
  ok <- (1 - benchmark) > 1e-8
  if (!any(ok)) return(NA)
  sum(k[ok] * (retention[ok] - benchmark[ok]) / (1 - benchmark[ok])) / sum(k[ok])
}

# One simulated list. Returns the indicators for every lag and depth,
# averaged over the six start periods.
simulate_list <- function(beta, delta, lambda, gamma, N = LIST_SIZE, EXIT = EXIT_RATE) {
  n_exits <- as.integer(round(EXIT * N))

  # history, one row per period and one column per slot on the list
  duration <- matrix(0L, N_PERIODS, N)
  rank_hist <- matrix(0L, N_PERIODS, N)
  member_id <- matrix(0L, N_PERIODS, N)

  # the current members (the draw order matters for reproducibility)
  permanent <- rnorm(N)
  stability <- rnorm(N)                 # hidden stability trait u
  transitory <- rnorm(N, 0, AR_SD)
  tenure <- rep(1L, N)
  ids <- seq_len(N)
  next_id <- N + 1L
  innovation_sd <- sqrt(1 - AR_COEF^2) * AR_SD

  for (s in seq_len(N_PERIODS)) {
    score <- permanent + lambda * log(tenure) + transitory
    rank_now <- rank(-score, ties.method = "first")   # rank 1 = highest score
    duration[s, ] <- tenure
    rank_hist[s, ] <- rank_now
    member_id[s, ] <- ids
    if (s == N_PERIODS) break

    # draw the leavers with probability proportional to these weights
    # (weighted sampling without replacement, Efraimidis and Spirakis 2006)
    weight <- exp(beta * (rank_now - 1) / (N - 1) + gamma * stability - delta * log(tenure))
    leavers <- order(runif(N)^(1 / weight), decreasing = TRUE)[seq_len(n_exits)]

    # everyone ages one period; newcomers take the leavers' slots
    transitory <- AR_COEF * transitory + innovation_sd * rnorm(N)
    tenure <- tenure + 1L
    permanent[leavers] <- rnorm(n_exits)
    stability[leavers] <- rnorm(n_exits)
    transitory[leavers] <- rnorm(n_exits, 0, AR_SD)
    tenure[leavers] <- 1L
    ids[leavers] <- next_id:(next_id + n_exits - 1L)
    next_id <- next_id + n_exits
  }

  rates_coarse <- class_exit_rates(CLASSES_COARSE, duration, member_id)
  rates_fine <- class_exit_rates(CLASSES_FINE, duration, member_id)

  # rows: lag x (depth-weighted, then each depth); columns as named below
  n_rows <- length(DEPTHS) + 1L
  totals <- matrix(0, length(LAGS) * n_rows, 7L)

  for (start in START_PERIODS) {
    by_rank <- order(rank_hist[start, ])
    cohort <- member_id[start, by_rank]
    start_duration <- duration[start, by_rank]
    k <- seq_len(N)

    for (j in seq_along(LAGS)) {
      lag <- LAGS[j]
      # members never return, so presence at start + lag means continuous presence
      stayed <- as.numeric(cohort %in% member_id[start + lag, ])
      retention <- cumsum(stayed) / k

      random_exit <- (1 - n_exits / N)^lag
      Pi <- (retention - random_exit) / (1 - random_exit)
      bench_coarse <- adjusted_benchmark(rates_coarse, CLASSES_COARSE, start, lag, start_duration)
      bench_fine <- adjusted_benchmark(rates_fine, CLASSES_FINE, start, lag, start_duration)
      PiC5 <- (retention - bench_coarse) / (1 - bench_coarse)
      PiC <- (retention - bench_fine) / (1 - bench_fine)

      summary_row <- c(sum(k * Pi) / sum(k),
                       depth_weighted(retention, bench_coarse, k),
                       depth_weighted(retention, bench_fine, k),
                       retention[N], random_exit, bench_coarse[N], bench_fine[N])
      depth_rows <- cbind(Pi[DEPTHS], PiC5[DEPTHS], PiC[DEPTHS], retention[DEPTHS],
                          random_exit, bench_coarse[DEPTHS], bench_fine[DEPTHS])
      rows <- (j - 1L) * n_rows + seq_len(n_rows)
      totals[rows, ] <- totals[rows, ] + rbind(summary_row, depth_rows)
    }
  }

  result <- data.frame(lag = rep(LAGS, each = n_rows),
                       depth = rep(c(0L, DEPTHS), length(LAGS)),
                       totals / length(START_PERIODS))
  names(result)[3:9] <- c("Pi", "PiC5", "PiC", "rho", "S", "SC5", "SC")
  result
}

# Run every condition. Each item of the list is one condition with all its
# replications.
run_conditions <- function(conditions, n_reps, sensitivity = FALSE) {
  per_condition <- run_in_two_streams(seq_len(nrow(conditions)), function(g) {
    p <- conditions[g, ]
    reps <- lapply(seq_len(n_reps), function(rep) {
      out <- if (sensitivity) {
        simulate_list(p$beta, p$delta, p$lambda, p$gamma, p$N, p$EXIT)
      } else {
        simulate_list(p$beta, p$delta, p$lambda, p$gamma)
      }
      data.frame(p, rep = rep, out, row.names = NULL)
    })
    do.call(rbind, reps)
  })
  do.call(rbind, per_condition)
}

t_start <- Sys.time()
set.seed(SEEDS[[MODE]], kind = "L'Ecuyer-CMRG")

reps <- run_conditions(CONDITIONS, N_REPS)
write.csv(reps, file.path(OUT_DIR, "rep.csv"), row.names = FALSE)

sens <- run_conditions(SENS_CONDITIONS, N_REPS_SENS, sensitivity = TRUE)
write.csv(sens, file.path(OUT_DIR, "sens.csv"), row.names = FALSE)

cat("Simulation done:", nrow(CONDITIONS), "conditions x", N_REPS, "replications\n")


# Part 2. Hypothesis tests and tables -----------------------------------------
#
# The margins and decision rules are the ones in the frozen protocol.
# Replications with an undefined value (benchmark equal to 1) are dropped,
# as stated in the protocol amendment of 17 October 2026.

D <- read.csv(file.path(OUT_DIR, "rep.csv"))
L5 <- D[D$lag == 5, ]              # the primary lag
TESTED_DEPTHS <- c(10, 20, 50)     # top 5 is descriptive only (too noisy)

condition_key <- function(d) paste(d$beta, d$delta, d$lambda, d$gamma)
no_rank_effect <- function(d) d$beta == 0 & (d$delta > 0 | d$gamma > 0)
random_exit <- function(d) d$beta == 0 & d$delta == 0 & d$gamma == 0

cells <- unique(L5[c("beta", "delta", "lambda", "gamma")])
rownames(cells) <- NULL

# mean, standard error and n of one indicator in every condition at one depth
cell_stats <- function(indicator, depth, d = L5) {
  d <- d[d$depth == depth, ]
  rows <- lapply(seq_len(nrow(cells)), function(i) {
    x <- d[[indicator]][condition_key(d) == condition_key(cells[i, ])]
    x <- x[!is.na(x)]
    data.frame(cells[i, ], depth = depth, mean = mean(x), se = sd(x) / sqrt(length(x)), n = length(x))
  })
  do.call(rbind, rows)
}

# the same for several depths, keeping only the conditions selected
selected_stats <- function(indicator, depths, keep) {
  do.call(rbind, lapply(depths, function(depth) {
    s <- cell_stats(indicator, depth)
    s[keep(s), ]
  }))
}

# mean, standard error and n of a difference, by group
group_stats <- function(d, groups) {
  do.call(rbind, lapply(split(d, groups), function(g) {
    x <- g$d[!is.na(g$d)]
    data.frame(mean = mean(x), se = sd(x) / sqrt(length(x)), n = length(x))
  }))
}

# One-sided t tests against a margin. With several conditions, a claim holds
# only if it holds in every condition, so its p-value is the largest one
# (intersection-union test).
p_one_sided <- function(m, se, n, margin, direction) {
  t_value <- if (direction == "above") (m - margin) / se else (margin - m) / se
  pt(t_value, n - 1)
}
p_above <- function(s, margin) max(1 - p_one_sided(s$mean, s$se, s$n, margin, "above"))
p_within <- function(s, margin) {
  max(pmax(1 - p_one_sided(s$mean, s$se, s$n, -margin, "above"),
           1 - p_one_sided(s$mean, s$se, s$n, margin, "below")))
}

# Table of all conditions at lag 5
all_cells <- do.call(rbind, lapply(c(0, 5, 10, 20, 50), function(depth) {
  a <- cell_stats("Pi", depth)
  b <- cell_stats("PiC", depth)
  c5 <- cell_stats("PiC5", depth)
  names(c5)[6:8] <- c("mean_PiC5", "se_PiC5", "n_PiC5")
  by_cols <- c("beta", "delta", "lambda", "gamma", "depth")
  merge(merge(a, b, by = by_cols, suffixes = c("_Pi", "_PiC")), c5, by = by_cols)
}))
write.csv(all_cells, file.path(TAB_DIR, "cells_lag5.csv"), row.names = FALSE)

# The hypotheses carry their protocol numbers (H1-H11). The paper lists the
# same hypotheses in a different order.
results <- list()
add_result <- function(id, n_cells, estimate, worst, criterion, p) {
  results[[length(results) + 1]] <<- data.frame(id = id, cells = n_cells, est = estimate,
                                                worst = worst, criterion = criterion, p = p)
}

# H1: both indicators near zero under random exit (depth-weighted)
a <- selected_stats("Pi", 0, random_exit)
b <- selected_stats("PiC", 0, random_exit)
add_result("H1", nrow(a), max(abs(c(a$mean, b$mean))),
           max(abs(c(a$mean, b$mean)) + 1.645 * c(a$se, b$se)),
           "90% intervals of both measures within +/-0.02",
           max(p_within(a, 0.02), p_within(b, 0.02)))

# H2: the same at the top 10, 20, 50
a <- selected_stats("Pi", TESTED_DEPTHS, random_exit)
b <- selected_stats("PiC", TESTED_DEPTHS, random_exit)
add_result("H2", nrow(a) + nrow(b), max(abs(c(a$mean, b$mean))),
           max(abs(c(a$mean, b$mean)) + 1.645 * c(a$se, b$se)),
           "90% intervals within +/-0.04 at k = 10, 20, 50",
           max(p_within(a, 0.04), p_within(b, 0.04)))

# H3: false retention in Pi when rank has no effect
a <- selected_stats("Pi", c(0, TESTED_DEPTHS), no_rank_effect)
add_result("H3", nrow(a), min(a$mean), min(a$mean - 1.645 * a$se),
           "Pi above 0.05 in every cell and depth", p_above(a, 0.05))

# H4: adjusted retention near zero in the same conditions (depth-weighted)
a <- selected_stats("PiC", 0, no_rank_effect)
add_result("H4", nrow(a), max(abs(a$mean)), max(abs(a$mean) + 1.645 * a$se),
           "90% interval of PiC within +/-0.03", p_within(a, 0.03))

# H5: the same at the top 10, 20, 50
a <- selected_stats("PiC", TESTED_DEPTHS, no_rank_effect)
add_result("H5", nrow(a), max(abs(a$mean)), max(abs(a$mean) + 1.645 * a$se),
           "90% interval of PiC within +/-0.08 at k = 10, 20, 50", p_within(a, 0.08))

# H6: adjusted retention detects a true rank effect
has_rank_effect <- function(d) d$beta > 0
a <- selected_stats("PiC", 0, has_rank_effect)
b <- selected_stats("PiC", TESTED_DEPTHS, has_rank_effect)
add_result("H6", nrow(a) + nrow(b), min(c(a$mean, b$mean)),
           min(c(a$mean - 1.645 * a$se, b$mean - 1.645 * b$se)),
           "PiC above 0.03 (depth-weighted) and 0.05 (k = 10, 20, 50) in every cell",
           max(p_above(a, 0.03), p_above(b, 0.05)))

# H7: adjusted retention rises from beta 0 to 1 and from 1 to 2, within
# every combination of the other factors
others <- unique(L5[c("delta", "lambda", "gamma")])
steps <- c()
p_steps <- c()
for (depth in c(0, TESTED_DEPTHS)) {
  for (i in seq_len(nrow(others))) {
    for (step in 0:1) {
      pick <- function(b) {
        L5$PiC[L5$depth == depth & L5$beta == b & L5$delta == others$delta[i] &
                 L5$lambda == others$lambda[i] & L5$gamma == others$gamma[i]]
      }
      lower <- pick(c(0, 1)[step + 1])
      upper <- pick(c(1, 2)[step + 1])
      lower <- lower[!is.na(lower)]
      upper <- upper[!is.na(upper)]
      diff <- mean(upper) - mean(lower)
      se <- sqrt(var(upper) / length(upper) + var(lower) / length(lower))
      steps <- c(steps, diff)
      p_steps <- c(p_steps, 1 - pt(diff / se, length(upper) - 1))
    }
  }
}
add_result("H7", length(steps), min(steps), NA, "PiC rises with beta in every step and depth", max(p_steps))

# H8: coarse classes leave more false retention than fine classes (top 20)
w <- L5[L5$depth == 20 & L5$beta == 0 & L5$delta > 0 & L5$lambda > 0, ]
w$d <- w$PiC5 - w$PiC
g <- group_stats(w, condition_key(w))
add_result("H8", nrow(g), min(g$mean), min(g$mean - 1.645 * g$se),
           "PiC5 - PiC above 0.03 at k = 20 in every cell", p_above(g, 0.03))

# H9: adjusted retention is larger in the top 10 than in the top 50
id_cols <- c("beta", "delta", "lambda", "gamma", "rep")
top10 <- L5[L5$depth == 10 & L5$beta > 0, c(id_cols, "PiC")]
top50 <- L5[L5$depth == 50 & L5$beta > 0, c(id_cols, "PiC")]
w <- merge(top10, top50, by = id_cols, suffixes = c("10", "50"))
w$d <- w$PiC10 - w$PiC50
g <- group_stats(w, w$beta)
add_result("H9", nrow(g), min(g$mean), min(g$mean - 1.645 * g$se),
           "PiC(10) - PiC(50) above 0.02, mean at each beta level", p_above(g, 0.02))

# H10: false retention grows from lag 1 to lag 5 (depth-weighted)
lag5 <- D[D$lag == 5 & D$depth == 0, c(id_cols, "Pi")]
lag1 <- D[D$lag == 1 & D$depth == 0, c(id_cols, "Pi")]
w <- merge(lag5, lag1, by = id_cols, suffixes = c("5", "1"))
w$d <- w$Pi5 - w$Pi1
w <- w[no_rank_effect(w), ]
g <- group_stats(w, condition_key(w))
add_result("H10", nrow(g), min(g$mean), min(g$mean - 1.645 * g$se),
           "Pi(5) - Pi(1) above 0.05 in every cell", p_above(g, 0.05))

# H11: with a rank effect and no duration or stability effects, the two
# indicators nearly agree (depth-weighted)
a <- L5[L5$depth == 0 & L5$beta > 0 & L5$delta == 0 & L5$lambda == 0 & L5$gamma == 0, ]
a$d <- a$Pi - a$PiC
g <- group_stats(a, a$beta)
add_result("H11", nrow(g), max(abs(g$mean)), max(abs(g$mean) + 1.645 * g$se),
           "90% interval of Pi - PiC within +/-0.06", p_within(g, 0.06))

hyp <- do.call(rbind, results)
hyp$p_holm <- p.adjust(hyp$p, "holm")
hyp$decision <- ifelse(hyp$p_holm < 0.05,
                       ifelse(grepl("within", hyp$criterion), "Equivalent", "Supported"),
                       "Not supported")
write.csv(hyp, file.path(TAB_DIR, "hypotheses.csv"), row.names = FALSE)
print(hyp, digits = 3)

# Scenario table used by the figures (all lags and depths)
SCENARIOS <- data.frame(
  label = c("Random exit", "Duration-dependent exit", "Frailty only",
            "Continuity link and duration-dependent exit", "Rank effect",
            "Rank effect, continuity channels", "Strong rank effect",
            "Strong rank effect, continuity channels"),
  beta   = c(0, 0, 0, 0, 1, 1, 2, 2),
  delta  = c(0, 1, 0, 1, 0, 1, 0, 1),
  lambda = c(0, 0, 0, 1, 0, 1, 0, 1),
  gamma  = c(0, 0, 1, 0, 0, 0, 0, 0)
)
mean_se <- function(x) {
  x <- x[!is.na(x)]
  c(mean(x), sd(x) / sqrt(length(x)))
}
scenario_rows <- lapply(seq_len(nrow(SCENARIOS)), function(i) {
  d <- D[condition_key(D) == condition_key(SCENARIOS[i, ]), ]
  do.call(rbind, lapply(split(d, list(d$lag, d$depth)), function(z) {
    pi <- mean_se(z$Pi)
    pic <- mean_se(z$PiC)
    pic5 <- mean_se(z$PiC5)
    data.frame(SCENARIOS[i, ], lag = z$lag[1], depth = z$depth[1],
               Pi = pi[1], Pi_se = pi[2], PiC = pic[1], PiC_se = pic[2],
               PiC5 = pic5[1], PiC5_se = pic5[2],
               rho = mean(z$rho), S = mean(z$S), SC = mean(z$SC))
  }))
})
scen <- do.call(rbind, scenario_rows)
rownames(scen) <- NULL
write.csv(scen, file.path(TAB_DIR, "canonical_by_lag.csv"), row.names = FALSE)

# Sensitivity table (lag 5)
S <- read.csv(file.path(OUT_DIR, "sens.csv"))
S <- S[S$lag == 5, ]
sens_table <- aggregate(cbind(Pi, PiC, PiC5) ~ N + EXIT + beta + delta + lambda + gamma + depth,
                        S, mean, na.action = na.pass)
write.csv(sens_table, file.path(TAB_DIR, "sensitivity_lag5.csv"), row.names = FALSE)
cat("Tables written to", TAB_DIR, "\n")


# Part 3. Figures --------------------------------------------------------------

COL_REL <- "#b5532a"      # relative retention
COL_ADJ <- "#1f6f78"      # adjusted retention, 10 classes
COL_COARSE <- "#b8932f"   # adjusted retention, 5 classes

# Internal scenario names (left) and the names used in the paper (right)
PAPER_NAME <- c(
  "Random exit" = "Random exit",
  "Duration-dependent exit" = "Duration-dependent\nexit",
  "Frailty only" = "Hidden stability",
  "Continuity link and duration-dependent exit" = "Duration-dependent exit\nand duration-rank link",
  "Rank effect" = "Rank effect",
  "Rank effect, continuity channels" = "Rank effect and\nduration channels"
)

# Figure 2: six scenarios at lag 5, one panel per depth
fig_scen <- scen[scen$lag == 5, ]
scen_names <- names(PAPER_NAME)
axis_names <- PAPER_NAME
axis_names[["Continuity link and duration-dependent exit"]] <- "Duration-dependent\nexit and duration-\nrank link"
y <- rev(seq_along(scen_names))
panel_depths <- c(0, 10, 20, 50)
panel_titles <- c("Depth-weighted", "Top 10", "Top 20", "Top 50")

png(file.path(FIG_DIR, "Fig_scenarios.png"), width = 5200, height = 3700, res = 1000)
layout(rbind(1:5, c(6, 6, 6, 6, 6)), widths = c(1.75, 1, 1, 1, 1), heights = c(6.4, 1.3))

# Scenario names in their own column, so that the four panels have equal width
par(mar = c(5.6, 0, 2.4, 0.3))
plot(NA, xlim = c(0, 1), ylim = c(0.5, length(y) + 0.5), axes = FALSE, xlab = "", ylab = "")
text(1, y, axis_names[scen_names], adj = 1, cex = 0.95, xpd = NA)
# Group the scenarios: the first four have no rank effect, the last two have one
segments(0.10, c(2.6, 0.6), 0.10, c(6.4, 2.4), col = "grey40", lwd = 1.5)
text(0.04, c(4.5, 1.5), c("No rank effect", "Rank effect"), srt = 90, cex = 0.9, font = 2, xpd = NA)

for (j in seq_along(panel_depths)) {
  d <- fig_scen[fig_scen$depth == panel_depths[j], ]
  d <- d[match(scen_names, d$label), ]
  par(mar = c(5.6, 0.5, 2.4, 0.5), mgp = c(3.4, 0.7, 0))
  plot(NA, xlim = c(-0.05, 1), ylim = c(0.5, length(y) + 0.5), yaxt = "n",
       xlab = "Indicator\nvalue", ylab = "", main = panel_titles[j],
       cex.main = 1.05, cex.lab = 1, cex.axis = 0.95)
  grid_col <- "grey90"
  if (panel_depths[j] == 0) {   # shade the depth-weighted summary
    u <- par("usr")
    rect(u[1], u[3], u[2], u[4], col = "grey93", border = NA)
    grid_col <- "white"
    box()
  }
  abline(v = 0, col = "grey50")
  abline(h = y, col = grid_col)
  abline(h = 2.5, col = "grey40", lwd = 1.5, lty = 2)   # between the two groups
  points(d$Pi, y + 0.17, pch = 17, col = COL_REL, cex = 0.9)
  points(d$PiC, y - 0.17, pch = 16, col = COL_ADJ, cex = 0.9)
}
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", c("Relative retention (random-exit benchmark)", "Adjusted retention"),
       pch = c(17, 16), col = c(COL_REL, COL_ADJ), ncol = 1, bty = "n", cex = 1.05, pt.cex = 0.95)
dev.off()

# Figure 3: retention by lag in four scenarios, top 20
lag_scenarios <- c("Duration-dependent exit", "Frailty only", "Rank effect", "Rank effect, continuity channels")

png(file.path(FIG_DIR, "Fig_lag_profiles.png"), width = 6400, height = 4900, res = 1320)
layout(matrix(c(1, 2, 3, 4, 5, 5), 3, 2, byrow = TRUE), heights = c(6, 6, 1.2))
par(mar = c(3.3, 3.9, 3.7, 1.0), mgp = c(2.1, 0.7, 0))
for (s in lag_scenarios) {
  d <- scen[scen$label == s & scen$depth == 20, ]
  d <- d[order(d$lag), ]
  plot(NA, xlim = c(1, 10), ylim = c(-0.05, 1), xlab = "Lag (periods)", ylab = "Indicator value",
       main = PAPER_NAME[[s]], cex.main = 1.0, cex.lab = 1.0, cex.axis = 1.0)
  abline(h = 0, col = "grey50", lwd = 1)
  lines(d$lag, d$Pi, col = COL_REL, lwd = 0.55, lty = 2)
  points(d$lag, d$Pi, pch = 17, col = COL_REL, cex = 0.8)
  lines(d$lag, d$PiC, col = COL_ADJ, lwd = 0.55)
  points(d$lag, d$PiC, pch = 16, col = COL_ADJ, cex = 0.8)
}
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", c("Relative retention", "Adjusted retention"), pch = c(17, 16), lty = c(2, 1),
       lwd = 0.55, col = c(COL_REL, COL_ADJ), ncol = 2, bty = "n", cex = 0.95, pt.cex = 1.1, seg.len = 2.5)
dev.off()

# Figure 4: retention by cohort size at lag 5, with 5 and 10 classes.
# The three series are shifted slightly left and right so that equal
# values do not hide each other.
depth_scenarios <- c("Duration-dependent exit", "Continuity link and duration-dependent exit",
                     "Rank effect", "Rank effect, continuity channels")
shift <- c(0.92, 1, 1.08)

png(file.path(FIG_DIR, "Fig_depth_profiles.png"), width = 4800, height = 4700, res = 880)
layout(matrix(c(1, 2, 3, 4, 5, 5), 3, 2, byrow = TRUE), heights = c(6.4, 6.4, 1.2))
par(mar = c(4.2, 4.4, 2.8, 0.5), mgp = c(2.6, 0.8, 0))
for (s in depth_scenarios) {
  d <- scen[scen$label == s & scen$lag == 5 & scen$depth %in% DEPTHS, ]
  d <- d[order(d$depth), ]
  plot(NA, xlim = c(4.4, 56), ylim = c(-0.05, 1), log = "x", xaxt = "n",
       xlab = "Top-k cohort (k)", ylab = "Indicator value", main = PAPER_NAME[[s]],
       cex.main = 1.0, cex.lab = 1.0, cex.axis = 1.0)
  axis(1, DEPTHS, cex.axis = 1.0)
  abline(h = 0, col = "grey50", lwd = 1)
  lines(d$depth * shift[1], d$Pi, col = COL_REL, lwd = 0.8, lty = 2)
  points(d$depth * shift[1], d$Pi, pch = 17, col = COL_REL, cex = 0.85)
  lines(d$depth * shift[2], d$PiC5, col = COL_COARSE, lwd = 0.8, lty = 3)
  points(d$depth * shift[2], d$PiC5, pch = 15, col = COL_COARSE, cex = 0.85)
  lines(d$depth * shift[3], d$PiC, col = COL_ADJ, lwd = 0.8)
  points(d$depth * shift[3], d$PiC, pch = 16, col = COL_ADJ, cex = 0.85)
}
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", c("Relative retention", "Adjusted, 5 classes", "Adjusted, 10 classes"),
       pch = c(17, 15, 16), lty = c(2, 3, 1), lwd = 0.8, col = c(COL_REL, COL_COARSE, COL_ADJ),
       ncol = 3, bty = "n", cex = 0.95, pt.cex = 1.4, seg.len = 2.5)
dev.off()
cat("Figures written to", FIG_DIR, "\n")


# Part 4. Check against the paper -------------------------------------------------

if (MODE == "confirm") {
  paper_est <- c(0.00212311336126202, 0.00964294425497948, 0.121226180882844,
                 0.00406385129804723, 0.0422137909471584, 0.043977615217399,
                 0.0387956796195177, 0.0407116456610549, 0.0498535880112676,
                 0.0576523916885987, 0.0424138790783613)
  paper_dec <- c("Equivalent", "Equivalent", "Supported", "Equivalent", "Equivalent",
                 "Supported", "Supported", "Supported", "Supported", "Supported", "Equivalent")
  same <- isTRUE(all.equal(hyp$est, paper_est, tolerance = 1e-8)) && identical(hyp$decision, paper_dec)
  cat(if (same) "CHECK PASSED: results match the paper.\n" else "CHECK FAILED: results differ from the paper.\n")
}

minutes <- round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1)
cat("Done in", minutes, "minutes. Results are in", OUT_ROOT, "\n")

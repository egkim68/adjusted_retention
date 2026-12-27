# Additional run: hidden stability linked to rank (Table 3, lower part)
# Eungi Kim, Keimyung University
#
# This run was added after the confirmatory run and is not part of the
# protocol. Rank has no effect on exit, and there is no duration dependence
# and no duration-rank link (beta = delta = lambda = 0, gamma = 1). The only
# change from the main simulation is that the hidden stability trait u is
# correlated with the permanent part of the score, so that more stable
# members also tend to rank higher.
#
# Run it from the repository folder by pasting the whole file into the R
# console (or source it). It takes about a minute.

N_LISTS <- 150                       # lists per correlation level
LEVELS <- c(0.25, 0.5, 0.75)         # correlation between stability and score

# Load the settings and functions of the main script, without running it.
# Its output folder is replaced by a temporary one.
main <- readLines("adjusted_retention.R")
setup <- main[seq_len(grep("^t_start <- Sys.time", main) - 1)]
setup <- sub('"C:/adjusted_retention/output"', "tempdir()", setup, fixed = TRUE)
eval(parse(text = setup))

# Make a copy of simulate_list() in which u is drawn as
#   u = -r * permanent + sqrt(1 - r^2) * noise.
# A higher u means a higher chance of leaving, so the minus sign makes
# high-scoring members more stable.
code <- deparse(simulate_list)
code <- sub("stability <- rnorm(N)",
            "stability <- -r * permanent + sqrt(1 - r^2) * rnorm(N)",
            code, fixed = TRUE)
code <- sub("stability[leavers] <- rnorm(n_exits)",
            "stability[leavers] <- -r * permanent[leavers] + sqrt(1 - r^2) * rnorm(n_exits)",
            code, fixed = TRUE)
code[1] <- sub("function (", "function (r, ", code[1], fixed = TRUE)   # r becomes the first argument
simulate_linked <- eval(parse(text = code))

results <- do.call(rbind, lapply(LEVELS, function(r) {
  set.seed(5, kind = "L'Ecuyer-CMRG")   # same generator as the main script
  lists <- do.call(rbind, lapply(seq_len(N_LISTS), function(i) {
    out <- simulate_linked(r, 0, 0, 0, 1)
    out[out$lag == 5 & out$depth == 20, ]
  }))
  data.frame(correlation = r,
             relative_retention = round(mean(lists$Pi), 2),
             adjusted_retention = round(mean(lists$PiC), 2))
}))

print(results)
# Expected (top 20, lag 5):
#   correlation 0.25: 0.28 and 0.15
#   correlation 0.50: 0.45 and 0.31
#   correlation 0.75: 0.59 and 0.47

# Relative and adjusted retention for your own ranked list
# Eungi Kim, Keimyung University
#
# A small, self-contained function for applying the indicators of the paper
# to real data. Base R only. You need one row per member and period:
#
#   period  the period number (1, 2, 3, ... with no gaps)
#   id      a member identifier that stays the same over time
#   rank    the member's rank in that period (1 = best)
#
# A member that drops off the list and later comes back counts as lost from
# the cohort, and its uninterrupted duration starts again at 1.
#
# Example at the bottom of this file.


adjusted_retention <- function(data, start, k, lag,
                               breaks = c(0, 1, 2, 3, 4, 6, 8, 11, 16, 24, Inf)) {
  periods <- sort(unique(data$period))
  if (any(diff(periods) != 1)) stop("Periods must be consecutive whole numbers (for example 2010, 2011, 2012).")
  if (!(start %in% periods) || !((start + lag) %in% periods)) stop("The data do not cover the start period plus the lag.")
  members <- function(p) data$id[data$period == p]

  # Uninterrupted duration of every member in every period:
  # 1 on entry, plus 1 for each consecutive period on the list.
  data <- data[order(data$period, data$rank), ]
  data$duration <- NA_integer_
  for (p in periods) {
    rows <- which(data$period == p)
    before <- data[data$period == p - 1, c("id", "duration")]
    previous <- before$duration[match(data$id[rows], before$id)]
    data$duration[rows] <- ifelse(is.na(previous), 1L, previous + 1L)
  }
  class_of <- function(d) cut(d, breaks, labels = FALSE)

  # Exit rate of each duration class at each transition s - 1 -> s
  exit_rate <- function(s, b) {
    here <- data[data$period == s - 1, ]
    in_class <- class_of(here$duration) == b
    if (!any(in_class)) return(0)          # an empty class gets a rate of 0
    mean(!(here$id[in_class] %in% members(s)))
  }

  # The top-k cohort at the start period
  now <- data[data$period == start & data$rank <= k, ]
  ids <- now$id

  # Observed retention: share of the cohort present in every period up to start + lag
  present_all <- sapply(ids, function(i) all(sapply(start + seq_len(lag), function(p) i %in% members(p))))
  observed <- mean(present_all)

  # Random-exit benchmark: product of the list-wide chances of staying
  random_exit <- prod(sapply(start + seq_len(lag), function(s) {
    mean(members(s - 1) %in% members(s))
  }))

  # Adjusted benchmark: each member's chance of staying in the classes it
  # would pass through as it ages, averaged over the cohort
  stay <- sapply(now$duration, function(d0) {
    prod(sapply(seq_len(lag), function(q) {
      1 - exit_rate(start + q, class_of(d0 + q - 1))
    }))
  })
  adjusted <- mean(stay)

  scale <- function(bench) if (bench < 1) (observed - bench) / (1 - bench) else NA_real_
  data.frame(start = start, k = length(ids), lag = lag,
             observed_retention = observed,
             random_exit_benchmark = random_exit,
             relative_retention = scale(random_exit),
             adjusted_benchmark = adjusted,
             adjusted_retention = scale(adjusted))
}


# Example: the six-member list of Appendix B in the paper ---------------------
#
# Members A to F are on the list at period 3, ranked in that order. Two
# classes are used: "new" (1 period on the list) and "established" (2 or
# more). Two members leave at each transition after the start.

example <- data.frame(
  period = rep(1:5, each = 6),
  id = c("A", "B", "F", "W", "X", "Y",      # period 1
         "A", "B", "F", "D", "X", "Y",      # period 2: D joins
         "A", "B", "C", "D", "E", "F",      # period 3, the start: C and E join
         "A", "B", "E", "F", "G", "H",      # period 4: C and D left
         "A", "B", "F", "H", "I", "J"),     # period 5: E and G left
  rank = rep(1:6, 5)
)

if (sys.nframe() == 0 || interactive()) {
  print(adjusted_retention(example, start = 3, k = 3, lag = 2, breaks = c(0, 1, Inf)))
}

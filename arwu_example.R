# The ARWU illustration in Appendix B of the paper
# Eungi Kim, Keimyung University
#
# The top 10 universities of the Academic Ranking of World Universities are
# followed for five years within the top 20, from every start year between
# 2010 and 2020. The ranking data are not included here. Copy the top 20 of
# each year from https://www.shanghairanking.com into a file with three
# columns:
#
#   year, entity, rank
#
# and set the path below. Run the whole script in the R console.

data_file <- "C:/adjusted_retention/arwu_top20.csv"

source("compute_adjusted_retention.R")   # run from the repository folder

arwu <- read.csv(data_file)
arwu <- data.frame(period = arwu$year, id = arwu$entity, rank = arwu$rank)

starts <- 2010:2020

run <- function(breaks) {
  out <- do.call(rbind, lapply(starts, function(y)
    adjusted_retention(arwu, start = y, k = 10, lag = 5, breaks = breaks)))
  c(relative = mean(out$relative_retention, na.rm = TRUE),
    adjusted = mean(out$adjusted_retention, na.rm = TRUE))
}

# Three classes: 1 to 2, 3 to 5, and 6 or more years on the list
print(round(run(c(0, 2, 5, Inf)), 2))

# A fourth class for 11 years or more
print(round(run(c(0, 2, 5, 10, Inf)), 2))

# Expected: 0.80 and 0.68 with three classes, 0.80 and 0.50 with four

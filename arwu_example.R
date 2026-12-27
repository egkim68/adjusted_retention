# The ARWU illustration in Appendix B of the paper
# Eungi Kim, Keimyung University
#
# The top 20 universities of the Academic Ranking of World Universities are
# followed for five years, from every start year between 2010 and 2020. The
# ranking data are not included here. Copy the top 20 of each year from
# https://www.shanghairanking.com into a file with three columns:
#
#   year, entity, rank
#
# Use the same name for a university in every year. ARWU has changed some
# names over time (for example "Massachusetts Institute of Technology (MIT)"
# and "Massachusetts Institute of Technology"), and a changed name would be
# counted as a university leaving the list and a new one entering it.
#
# Set the path below and run the whole script in the R console.

data_file <- "C:/adjusted_retention/arwu_top20.csv"

source("compute_adjusted_retention.R")   # run from the repository folder

arwu <- read.csv(data_file)
arwu <- data.frame(period = arwu$year, id = arwu$entity, rank = arwu$rank)

classes <- c(0, 2, 5, Inf)   # 1 to 2, 3 to 5, and 6 or more years on the list

for (k in c(10, 20)) {
  out <- do.call(rbind, lapply(2010:2020, function(y)
    adjusted_retention(arwu, start = y, k = k, lag = 5, breaks = classes)))
  cat("Top", k, ": relative retention", round(mean(out$relative_retention), 2),
      ", adjusted retention", round(mean(out$adjusted_retention), 2), "\n")
}

# Expected: 1 and 1 for the top 10 (every member stayed),
#           0.43 and 0.00 for the top 20

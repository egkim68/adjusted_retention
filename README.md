# A Duration-Adjusted Retention Indicator for Ranked Lists

Simulation code for the paper. R 4.3 or later, base packages only.

## How to run

Open `adjusted_retention.R`, set `OUT_ROOT` (the output folder is created automatically), and copy and paste the whole file into the R console. The run takes about 12-20 minutes. It writes the replication data, the hypothesis tests and tables (CSV), and the figures (PNG), and it ends by checking the results against the published values. The numbers are identical on Windows, macOS, and Linux.

## Files

* `adjusted_retention.R`: complete code (simulation, tests and tables, figures, check).
* `compute_adjusted_retention.R`: a short function that computes relative and adjusted retention for your own list (one row per member and period: `period`, `id`, `rank`). It includes the worked example of Appendix B.
* `frozen/`: the simulation and tables scripts and the protocol as frozen before the confirmatory run, with their SHA-256 checksums (`FREEZE_continuity.txt`). `adjusted_retention.R` does the same computations, rewritten to be easier to read, and gives identical results.

Seeds: pilot 1101, exploration 7931, confirmation 9523.

## Terms

The code and protocol use earlier names. `Pi` is relative retention, `PiC` is adjusted retention (10 duration classes), `PiC5` is adjusted retention with 5 classes, and "continuity" or `ten` is uninterrupted duration on the list.

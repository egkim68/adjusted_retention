# A Duration-Adjusted Retention Indicator for Ranked Lists

Code for the paper. R 4.3 or later, base R only.

## Use the indicator on your own list

1. Make a CSV file with one row per member and period, and three columns:

   | period | id | rank |
   |---|---|---|
   | 2015 | Member A | 1 |
   | 2015 | Member B | 2 |
   | 2016 | Member A | 1 |

   A member can be anything that is ranked repeatedly: a university, a
   journal, a firm, a researcher. Use the same id for a member in every period.

   Periods must be consecutive (for example, every year from 2010 to 2024).

2. Paste `compute_adjusted_retention.R` into the R console.

3. Run:

   ```r
   my_list <- read.csv("my_list.csv")
   adjusted_retention(my_list, start = 2015, k = 50, lag = 5)
   ```

   This follows the top 50 members of 2015 for 5 years. The result shows
   relative retention and adjusted retention. Adjusted retention near 0 means
   the top members stayed no more often than members with the same time on
   the list.

## Reproduce the paper

Open `adjusted_retention.R`, set `OUT_ROOT` to any folder, and paste the whole
file into the R console. It takes about 12-20 minutes, writes the tables (CSV)
and figures (PNG), and ends by checking the results against the paper.

Two short scripts cover the rest of the paper. Run them from this folder.

* `linked_trait_check.R`: the additional run with hidden stability linked to rank (Table 3, lower part). About a minute.
* `arwu_example.R`: the ARWU illustration in Appendix B. The ranking data are not included; copy the top 20 of each year from the ShanghaiRanking website into a CSV file as described at the top of the script, using the same name for a university in every year.

## Files

* `compute_adjusted_retention.R`: the indicator for your own data, with the worked example of Appendix B.
* `adjusted_retention.R`: the full simulation, tests, tables, and figures.
* `linked_trait_check.R` and `arwu_example.R`: the additional run and the ARWU illustration.
* `frozen/`: the scripts and protocol as frozen before the confirmatory run, with their SHA-256 checksums. `adjusted_retention.R` does the same computations in a more readable form and gives identical results.

Seeds: pilot 1101, exploration 7931, confirmation 9523. In the code, `Pi` is relative retention, `PiC` is adjusted retention (10 duration classes), and `PiC5` uses 5 classes.

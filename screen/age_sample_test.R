# Test whether the 60 ages of Table S1 equal sample(lo:hi, 60, replace = TRUE) from the start of a
# common R seed (lo 18-30, hi 38-50). Prints the best match. Run from the repository root:
#   Rscript screen/age_sample_test.R
t <- read.csv("screen/tables_S1-S3_numeric_columns.csv", check.names = FALSE, stringsAsFactors = FALSE)
age <- as.integer(t[["Age (Years)"]])
seeds <- unique(c(0:100, 123, 1234, 12345, 2019:2026, 999, 666, 314, 2718, 31415, 54321, 4567,
                  777, 888, 1000, 10000))
best <- c(seed = NA, lo = NA, hi = NA, match = 0)
for (s in seeds) for (lo in 18:30) for (hi in 38:50) {
  set.seed(s)
  m <- sum(sample(lo:hi, 60, replace = TRUE) == age)
  if (m > best["match"]) best <- c(seed = s, lo = lo, hi = hi, match = m)
}
cat(sprintf("%d seeds tested; best: seed %d, sample(%d:%d): %d of 60 ages equal\n",
            length(seeds), best["seed"], best["lo"], best["hi"], best["match"]))

# Regenerate Source Data 2, 3 and 4 of PMC9618578 (Chen et al. 2022, Nat Commun 13: 6494) in base R.
#   set.seed(42); invisible(runif(1)); z <- rnorm(12659)
#   column <- mean + sd * z[(offset + 1):(offset + 50)]
# Run:  Rscript replay.R     (exits non-zero if any claimed cell fails)

pub <- read.csv("source_data_2_3_4.csv", stringsAsFactors = FALSE, check.names = FALSE)
pub <- pub[grepl("^[0-9]+$", pub$replicate), ]            # the 50 replicates; Mean/SD rows are in checks.py

# stream offset (0-based position in rnorm() after one runif(1)), mean, sd of each 50-draw block
blocks <- data.frame(
  offset = c(10809, 10859, 10909, 10959, 11009, 11059, 11109, 11159, 11209, 11259, 11309, 11359, 11459, 11509, 11559, 11609, 11659, 11709, 11759, 11809, 11859, 11909, 11959, 12009, 12059, 12109, 12159, 12209, 12259, 12309, 12359, 12409, 12459, 12509, 12559, 12609),
  mean   = c(0.77, 0.92, 0.767, 0.871, 0.545, 0.769, 0.66, 0.704, 0.751, 0.937, 0.686, 0.812, 0.478, 0.403, 0.734, 0.626, 0.884, 0.643, 0.328, 0.328, 0.155, 0.553, 0.541, 0.555, 0.648, 0.888, 0.73, 0.86, 0.46, 0.586, 0.584, 0.654, 0.568, 0.853, 0.732, 0.779),
  sd     = c(0.055, 0.025, 0.086, 0.028, 0.17, 0.057, 0.101, 0.043, 0.022, 0.007, 0.098, 0.019, 0.051, 0.028, 0.038, 0.044, 0.017, 0.051, 0.094, 0.091, 0.028, 0.085, 0.072, 0.038, 0.084, 0.037, 0.044, 0.029, 0.082, 0.042, 0.071, 0.048, 0.029, 0.013, 0.05, 0.053))
# (sheet, column letter) -> stream offset
cols <- data.frame(
  sheet  = c("Source Data 2", "Source Data 2", "Source Data 2", "Source Data 2", "Source Data 2", "Source Data 2", "Source Data 2", "Source Data 2", "Source Data 2", "Source Data 2", "Source Data 2", "Source Data 2", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 3", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4", "Source Data 4"),
  letter = c("B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L", "M", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L", "M", "N", "O", "P", "Q", "R", "S", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L", "M", "N", "O", "P", "Q", "R", "S"),
  offset = c(10809, 10859, 10909, 10959, 11009, 11059, 11109, 11159, 11209, 11259, 11309, 11359, 11459, 11509, 10859, 11559, 11609, 10959, 11659, 11709, 11059, 11759, 11809, 11159, 11859, 11909, 11259, 11959, 12009, 11359, 12059, 12109, 10859, 12159, 12209, 10959, 12259, 12309, 11059, 12359, 12409, 11159, 12459, 12509, 11259, 12559, 12609, 11359))

set.seed(42)
invisible(runif(1))           # one uniform draw before the normals
z <- rnorm(12659)

letter <- sub("[0-9]+$", "", pub$cell)
off <- cols$offset[match(paste(pub$sheet, letter), paste(cols$sheet, cols$letter))]
b <- blocks[match(off, blocks$offset), ]
gen <- b$mean + b$sd * z[off + as.integer(pub$replicate)]   # R indices are 1-based
d <- abs(pub$value - gen)
tol <- 1e-15
for (s in unique(pub$sheet)) {
  k <- pub$sheet == s
  cat(sprintf("%-14s %4d cells, %4d reproduced, max |diff| %.1e\n", s, sum(k), sum(d[k] <= tol), max(d[k])))
}
ok <- sum(d <= tol); n <- length(d)
cat(sprintf("\n%d of %d claimed cells reproduced in R (|published - generated| <= %g).\n", ok, n, tol))
quit(status = if (ok == n) 0 else 1)

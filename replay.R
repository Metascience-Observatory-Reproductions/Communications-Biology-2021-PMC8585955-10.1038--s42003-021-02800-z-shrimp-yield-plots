# Regenerate the plotted yields of Figures 3b and 3e with R's own generator.
# Same recipe as replay.py. Base R only; exits non-zero on any mismatch. Run: Rscript replay.R
csv <- "Communications-Biology-2021-PMC8585955-10.1038--s42003-021-02800-z-shrimp-yield-plots.csv"
TOL <- 1.5   # kg/ha; a dot position in a PDF has no printed digits (see replay.py)

set.seed(123)
z <- rnorm(2774)

fb <- "Fig. 3b (Farm 1)"; fe <- "Fig. 3e (Farm 2)"
recipe <- data.frame(
  panel = c(fb, fb, fb, fb, fe, fe, fe),
  group = c("A-2011", "B-2011", "A-2012", "B-2012", "B-2011", "B1-2012", "B2-2012"),
  first = c(2, 188, 1530, 2746, 1313, 1370, 1491),          # draws consumed before the block
  n     = c(18, 28, 18, 28, 57, 25, 32),
  mean  = c(7332, 1844, 1953, 8587, 1498, 6542, 1959),
  sd    = c(2059, 1304, 1488, 1655, 840, 1024, 1127), stringsAsFactors = FALSE)
# dots inside a matched group that differ from their draw by more than TOL (see replay.py)
exceptions <- data.frame(panel = c(fb, fb, fe, fe), group = c("A-2012", "A-2012", "B-2011", "B2-2012"),
                         dot = c(2, 10, 9, 21), stringsAsFactors = FALSE)

d <- read.csv(csv, stringsAsFactors = FALSE, check.names = FALSE)
ok <- 0; n <- 0; worst <- 0; nexc <- 0
for (i in seq_len(nrow(recipe))) {
  r <- recipe[i, ]
  s <- d[d$panel == r$panel & d$group == r$group, ]
  stopifnot(nrow(s) == r$n)
  x <- z[r$first + seq_len(r$n)]
  gen <- r$mean + r$sd * (x - mean(x)) / sd(x)          # mean + sd * scale(x)
  diff <- s$value - gen[s$dot]
  isexc <- paste(s$panel, s$group, s$dot) %in% paste(exceptions$panel, exceptions$group, exceptions$dot)
  stopifnot(all(abs(diff[isexc]) > TOL))
  fo <- sum(abs(diff[!isexc]) <= TOL); fn <- sum(!isexc)
  worst <- max(worst, abs(diff[!isexc])); nexc <- nexc + sum(isexc)
  cat(sprintf("%s, %s: %d of %d dots within %g kg/ha of %g + %g * scale(z[%d..%d])\n",
              r$panel, r$group, fo, fn, TOL, r$mean, r$sd, r$first, r$first + r$n - 1))
  ok <- ok + fo; n <- n + fn
}
cat(sprintf("listed exceptions (not claimed): %d\n", nexc))
cat(sprintf("largest |published - generated| among claimed dots = %.3f kg/ha\n", worst))
cat(sprintf("\n%d of %d claimed dots (Figures 3b and 3e) within %g kg/ha of set.seed(123) rnorm() draws\n", ok, n, TOL))
quit(status = if (ok == n && n > 0 && nexc == nrow(exceptions)) 0 else 1)

# Regenerate the 150 counts of Additional file 4 (40104_2026_1448_MOESM4_ESM.xlsx) in base R
# (same recipe as replay.py):
#   set.seed(42); u <- runif(150)           # nine columns, 20+20+20 and 10+10+10 draws, in sheet order
#   x <- T * w / sum(w); count <- round(x)  # w = the column's draws, T = the column total of the sheet
#   count[k] <- count[k] + (T - sum(count)) # in six columns, one cell k (CORRECTION below)
# Run:  Rscript replay.R     (exits non-zero on any mismatch; compare.csv is written by replay.py)

d <- read.csv("PMC13292333-rumen-functional-counts.csv", check.names = FALSE, stringsAsFactors = FALSE)
tt <- read.csv("workbook_totals.csv", check.names = FALSE, stringsAsFactors = FALSE)
sheets <- list(KEGG_functions = 20, COG_functions = 20, CAZy_functions = 10)
treat <- c("Control", "Apple", "Hempseed")
# 1-based cell within the column; read off the published values
correction <- list("KEGG_functions|Control" = 8, "KEGG_functions|Apple" = 8, "KEGG_functions|Hempseed" = 9,
                   "COG_functions|Control" = 16, "COG_functions|Apple" = 20, "CAZy_functions|Apple" = 7)

set.seed(42)
u <- runif(150)
pos <- 0; ok_plain <- 0; n_plain <- 0; ok_corr <- 0; n_corr <- 0
for (s in names(sheets)) {
  n <- sheets[[s]]
  rows <- d[d$Sheet == s, ]
  stopifnot(nrow(rows) == n)
  for (t in treat) {
    T <- tt[["Stored value (cached)"]][tt$Sheet == s & tt$Column == t]
    w <- u[(pos + 1):(pos + n)]
    x <- T * w / sum(w)
    count <- floor(x + 0.5)
    k <- correction[[paste(s, t, sep = "|")]]
    plain <- rep(TRUE, n)
    if (!is.null(k)) {
      count[k] <- count[k] + (T - sum(count))
      plain[k] <- FALSE
    }
    hit <- count == rows[[t]]
    ok_plain <- ok_plain + sum(hit[plain]); n_plain <- n_plain + sum(plain)
    if (!is.null(k)) { ok_corr <- ok_corr + hit[k]; n_corr <- n_corr + 1 }
    cat(sprintf("%-15s %-9s stream %3d-%3d  total %3.0f  %d of %d cells = round(T*u/sum(u))\n",
                s, t, pos, pos + n - 1, T, sum(hit[plain]), sum(plain)))
    pos <- pos + n
  }
}
cat(sprintf("\n%d of %d claimed cells reproduced in R; %d of %d further cells reproduced after the one-unit sum correction.\n",
            ok_plain, n_plain, ok_corr, n_corr))
quit(status = if (ok_plain == n_plain && ok_corr == n_corr) 0 else 1)

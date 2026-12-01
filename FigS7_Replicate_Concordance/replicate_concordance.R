## =================================================================================================
## Fig. S7A-B: replicate concordance
##
## Input: Binned_Signal/bins500.tsv.gz (made by Binned_Signal/make_bins500.py; columns CENPA_rep1-3, ORF1_rep1-3)
## Requires R packages data.table, ggplot2 (R v4.5.3, data.table v1.18.2.1, ggplot2 v4.0.2).
## =================================================================================================

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
BASE <- "."
OUT  <- file.path(BASE, "FigS7_Replicate_Concordance", "output"); dir.create(OUT, showWarnings = FALSE)
MIN_MAPP <- 100
CEN <- c("Contig79", "Contig119", "Y_Contig26", "3R_5", "tig00057289")
GROUPS  <- list(CENPA  = c("CENPA_rep1", "CENPA_rep2", "CENPA_rep3"),
                ORF1V5 = c("ORF1_rep1", "ORF1_rep2", "ORF1_rep3"))
GNAME   <- c(CENPA = "Induced/CENP-A", ORF1V5 = "Induced/ORF1-V5")
PANEL   <- c(CENPA = "FigS7A", ORF1V5 = "FigS7B")
REGIONS <- c(centromeres = "Centromeres (5 contigs)", noncen = "Genome - centromeres")

bins <- fread(file.path(BASE, "Binned_Signal/bins500.tsv.gz"))
bins <- bins[mappable_bp >= MIN_MAPP]
STATS <- list()

for (g in names(GROUPS)) for (r in names(REGIONS)) {
  s   <- GROUPS[[g]]
  sub <- if (r == "centromeres") bins[chr %in% CEN] else bins[!chr %in% CEN]
  lib <- colSums(as.matrix(bins[, ..s]))                      # library size (all retained bins)
  m   <- log2(sweep(as.matrix(sub[, ..s]), 2, lib / 1e6, "/") + 0.01)   # log2 CPM
  m   <- m[rowSums(as.matrix(sub[, ..s])) > 0, , drop = FALSE]          # drop bins empty in all three
  cc  <- cor(m, method = "spearman")
  rownames(cc) <- colnames(cc) <- sub("^(CENPA|ORF1)_", "", colnames(cc))
  for (i in 1:2) for (j in (i + 1):3) {
    ct <- suppressWarnings(cor.test(m[, i], m[, j], method = "spearman", exact = FALSE))
    STATS[[length(STATS) + 1]] <- data.table(sample = GNAME[[g]], region = REGIONS[[r]],
      comparison = paste(colnames(cc)[i], "vs", colnames(cc)[j]), n_bins = nrow(m),
      rho = round(ct$estimate, 3), p = signif(ct$p.value, 3))
  }
  long <- as.data.table(as.table(cc)); setnames(long, c("a", "b", "rho"))
  long[, `:=`(a = factor(a, levels = colnames(cc)), b = factor(b, levels = rev(colnames(cc))))]
  p <- ggplot(long, aes(a, b, fill = rho)) + geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", rho)), size = 4) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1), name = "Spearman") +
    coord_fixed() +
    labs(x = NULL, y = NULL, title = paste0(GNAME[[g]], ": ", REGIONS[[r]]),
         subtitle = sprintf("500-bp bins, n = %s", format(nrow(m), big.mark = ","))) +
    theme_minimal(base_size = 11) + theme(panel.grid = element_blank(), plot.title = element_text(size = 11))
  f <- sprintf("%s_%s_%s", PANEL[[g]], g, r)
  ggsave(file.path(OUT, paste0(f, ".pdf")), p, width = 4.6, height = 4)
  ggsave(file.path(OUT, paste0(f, ".png")), p, width = 4.6, height = 4, dpi = 300)
}
st <- rbindlist(STATS); fwrite(st, file.path(OUT, "FigS7_replicate_concordance_stats.tsv"), sep = "\t"); print(st)

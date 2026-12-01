## =================================================================================================
## Fig. 7D: mean ORF1-V5 density across 1,000 equal-sized groups of 500-bp bins ranked by CENP-A density
##
## Input: Binned_Signal/bins500.tsv.gz (made by Binned_Signal/make_bins500.py; columns CENPA_rep1-3, ORF1_rep1-3)
## Density of a replicate in a bin = coverage / unique-21-mer bp in the bin / (replicate's genome-wide
## total coverage). Bins with < 100 unique-21-mer bp are removed.
## Bins are ranked by pooled CENP-A density and split into 1,000 equal-sized groups (247 bins each).
## Points: mean ORF1-V5 density of each group (x1000 = per kb).
## Red: quadratic least-squares fit to the 1,000 group means. 
## Dashed: log2 CENP-A density of each group rescaled to the panel (y-axis does not apply).
## Requires R packages data.table, ggplot2 (R v4.5.3, data.table v1.18.2.1, ggplot2 v4.0.2).
## =================================================================================================

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
BASE <- "."
OUT  <- file.path(BASE, "Fig7D_CENPA_Rank_vs_ORF1", "output"); dir.create(OUT, showWarnings = FALSE)
MIN_MAPP <- 100
REPS <- list(CID = paste0("CENPA_rep", 1:3), V5 = paste0("ORF1_rep", 1:3))

## ---- normalized density per bin --------------------------------------------------------------------
bins <- fread(file.path(BASE, "Binned_Signal/bins500.tsv.gz"))
lib  <- colSums(as.matrix(bins[, unlist(REPS), with = FALSE]))   # genome-wide total per replicate
bins <- bins[mappable_bp >= MIN_MAPP]
for (s in unlist(REPS)) bins[, paste0("d_", s) := get(s) / mappable_bp / (lib[[s]] / 1e6)]
for (m in names(REPS)) {
  bins[, paste0("pool_", m) := rowMeans(.SD), .SDcols = paste0("d_", REPS[[m]])]
  bins[, paste0("raw_", m)  := rowSums(.SD),  .SDcols = REPS[[m]]]
}
d <- bins[raw_CID > 0]

## ---- bin-level Spearman correlation ------------------------------------------------------------------
rho <- suppressWarnings(cor.test(d$pool_CID, d$pool_V5, method = "spearman", exact = FALSE))

## ---- 1,000 CENP-A rank groups ------------------------------------------------------------------------
d[, g1000 := ceiling(1000 * frank(pool_CID, ties.method = "first") / .N)]
g <- d[, .(y = 1e3 * mean(pool_V5), cid = mean(pool_CID)), by = g1000][order(g1000)]
g[, ytop := 1.25 * quantile(y, .99)]                  # y-axis cap
g[, off := y > ytop]                                  # groups drawn as triangles
g[, cid_scaled := (log2(cid) - min(log2(cid))) / (max(log2(cid)) - min(log2(cid))) * ytop]
fit <- lm(y ~ poly(g1000, 2), data = g); g[, fit := fitted(fit)]
r2 <- summary(fit)$r.squared

stats <- data.table(n_bins = nrow(d), n_groups = 1000, bins_per_group = round(nrow(d) / 1000, 1),
                    quadratic_fit_r2 = round(r2, 3), spearman_rho_bins = round(rho$estimate, 3),
                    spearman_p = signif(rho$p.value, 3), groups_above_axis = sum(g$off))
fwrite(stats, file.path(OUT, "Fig7D_stats.tsv"), sep = "\t")
fwrite(g[, .(cenpa_rank_group = g1000, mean_ORF1V5_density_per_kb = signif(y, 4), mean_CENPA_density = signif(cid, 4))],
       file.path(OUT, "Fig7D_group_means.tsv"), sep = "\t")
print(stats)

## ---- plot -----------------------------------------------------------------------------------------------
p <- ggplot(g, aes(g1000, y)) +
  geom_point(data = g[off == FALSE], colour = "#C9822B", size = .8, shape = 15) +
  geom_point(data = g[off == TRUE], aes(y = ytop), colour = "#C9822B", size = 1.6, shape = 17) +
  geom_blank(aes(y = ytop)) +
  coord_cartesian(ylim = c(0, NA)) +
  geom_line(aes(y = cid_scaled), linetype = "dashed", linewidth = .8, colour = "black") +
  geom_line(aes(y = fit), colour = "#E0312B", linewidth = 1) +
  annotate("text", x = 995, y = -Inf, label = sprintf("r^2 == %.3f", r2), parse = TRUE,
           hjust = 1, vjust = -1.2, size = 4.2, fontface = "bold") +
  scale_x_continuous(breaks = c(0, 250, 500, 750, 1000), labels = c("0", "250", "500", "750", "1,000")) +
  labs(x = "Bins ranked by CENP-A (CID) levels", y = "ORF1-V5 density") +
  theme_grey(base_size = 11) +
  theme(axis.title = element_text(face = "bold"), axis.text = element_text(face = "bold", colour = "black"))
ggsave(file.path(OUT, "Fig7D_CENPA_rank_vs_ORF1-V5.pdf"), p, width = 4.6, height = 4.4)
ggsave(file.path(OUT, "Fig7D_CENPA_rank_vs_ORF1-V5.png"), p, width = 4.6, height = 4.4, dpi = 300)

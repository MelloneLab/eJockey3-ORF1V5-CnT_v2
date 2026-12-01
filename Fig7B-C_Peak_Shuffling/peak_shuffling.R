## =================================================================================================
## Fig. 7B-C: permutation tests
##
##   Fig. 7B (left)   CENP-A peaks vs centromere contigs
##   Fig. 7B (right)  ORF1-V5 peaks vs centromere contigs
##   Fig. 7C          ORF1-V5 peaks vs reproducible CENP-A peaks (bp in peaks of at least 2 replicates)
##
## For each replicate, peaks are shuffled 1,000 times within
## mappable DNA (Reference/kmer_peaks.bed). Peaks that run over the end of a contig are redrawn.
## Overlap = total bp of peak inside the target. Replicates are pooled by averaging.
## Enrichment = observed peak overlap/expected peak overlap (mean overlap of null distribution)
## p = 2 * min(n >= obs + 1, n <= obs + 1) / 1,001.
##
## Inputs (not included): Peaks/CENPA_PEAKS_rep{1,2,3}.bed, Peaks/ORF1_PEAKS_rep{1,2,3}.bed (SEACR peaks)
##                        Peaks/CENPA_REPRODUCIBLE_PEAKS.bed (from Reproducible_Peaks/reproducible_peaks.sh)
## Requires R packages data.table, ggplot2 (R v4.5.3, data.table v1.18.2.1, ggplot2 v4.0.2).
## =================================================================================================

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(grid) })
BASE   <- "."                                   # repository root
OUT    <- file.path(BASE, "Fig7B-C_Peak_Shuffling", "output"); dir.create(OUT, showWarnings = FALSE)
N_SHUF <- 1000
SEED   <- 20261116
CEN    <- c("Contig79", "Contig119", "Y_Contig26", "3R_5", "tig00057289")   # CenX, Cen4, CenY, Cen3, Cen2

## ---- inputs --------------------------------------------------------------------------------------
sizes <- fread(file.path(BASE, "Reference/dmel_Heterochromatin_assembly.chrom.sizes"),
               header = FALSE, col.names = c("chr", "len"))
mapp  <- merge(fread(file.path(BASE, "Reference/kmer_peaks.bed"), header = FALSE, select = 1:3,
                     col.names = c("chr", "start", "end")), sizes, by = "chr")
setorder(mapp, chr, start); mapp[, w := end - start]
read_bed <- function(f) fread(f, header = FALSE, select = 1:3, col.names = c("chr", "start", "end"))
peaks    <- function(mark, r) read_bed(file.path(BASE, "Peaks", sprintf("%s_PEAKS_rep%d.bed", mark, r)))
cen_target <- sizes[chr %in% CEN, .(chr, start = 0, end = len)]             # whole centromere contigs
cid_cons   <- read_bed(file.path(BASE, "Peaks/CENPA_REPRODUCIBLE_PEAKS.bed"))     # reproducible CENP-A peaks

## ---- functions -------------------------------------------------------------------------------------
## merge overlapping intervals
reduce_dt <- function(d) {
  if (!nrow(d)) return(d[, .(chr, start, end)])
  d <- copy(d)[, .(chr, start, end)]; setorder(d, chr, start)
  d[, grp := cumsum(c(1, head(cummax(end), -1) < tail(start, -1))), by = chr]
  d[, .(start = min(start), end = max(end)), by = .(chr, grp)][, grp := NULL][]
}
## total bp of the merged peaks lying inside the target regions
overlap_bp <- function(d, target) {
  d <- reduce_dt(d); if (!nrow(d) || !nrow(target)) return(0)
  setkey(target, chr, start, end)
  o <- foverlaps(d, target, type = "any", nomatch = 0L)
  if (!nrow(o)) return(0)
  sum(pmin(o$i.end, o$end) - pmax(o$i.start, o$start))
}
## random placement along mappable parts of genome
cum <- c(0, cumsum(as.numeric(mapp$w))); M <- tail(cum, 1)
shuffle <- function(width) {
  n <- length(width); oc <- character(n); os <- numeric(n); todo <- seq_len(n)
  while (length(todo)) {
    u  <- runif(length(todo), 0, M); k <- findInterval(u, cum, rightmost.closed = TRUE)
    st <- mapp$start[k] + floor(u - cum[k]); ok <- st + width[todo] <= mapp$len[k]
    oc[todo[ok]] <- mapp$chr[k[ok]]; os[todo[ok]] <- st[ok]; todo <- todo[!ok]
  }
  data.table(chr = oc, start = os, end = os + width)
}
## calculates observed overlap and shuffled overlap for one replicate
run_rep <- function(pk, target) {
  set.seed(SEED); w <- pk$end - pk$start
  list(obs = overlap_bp(pk, copy(target)),
       nul = vapply(seq_len(N_SHUF), function(i) overlap_bp(shuffle(w), copy(target)), numeric(1)),
       n_peaks = nrow(pk))
}
## does 3 replicates and averages
run_pooled <- function(mark, target, test) {
  reps <- lapply(1:3, function(r) run_rep(peaks(mark, r), target))
  obs <- mean(sapply(reps, `[[`, "obs")); nul <- rowMeans(sapply(reps, `[[`, "nul"))
  mu <- mean(nul)
  p  <- min(1, 2 * min(sum(nul >= obs) + 1, sum(nul <= obs) + 1) / (N_SHUF + 1))
  message(sprintf("%-24s obs %9.0f  exp %8.0f  O/E %6.2f  p %.3g", test, obs, mu, obs / mu, p))
  list(test = test, obs = obs, nul = nul, mu = mu, oe = obs / mu, p = p,
       n_peaks = sum(sapply(reps, `[[`, "n_peaks")),
       per_rep = data.table(test = test, replicate = 1:3, observed_bp = sapply(reps, `[[`, "obs"),
                            expected_bp = sapply(reps, function(x) mean(x$nul)), peaks = sapply(reps, `[[`, "n_peaks")))
}

## ---- run -----------------------------------------------------------------------------------------
RES <- list(run_pooled("CENPA", cen_target, "CENP-A at centromeres"),
            run_pooled("ORF1",  cen_target, "ORF1-V5 at centromeres"),
            run_pooled("ORF1",  cid_cons,   "ORF1-V5 at CENP-A"))
fwrite(rbindlist(lapply(RES, function(r) data.table(test = r$test, peaks_3_replicates = r$n_peaks,
         mean_observed_bp = round(r$obs, 1), mean_expected_bp = round(r$mu, 1), oe = round(r$oe, 2), p = signif(r$p, 3)))),
       file.path(OUT, "peak_shuffling_summary.tsv"), sep = "\t")
fwrite(rbindlist(lapply(RES, `[[`, "per_rep")), file.path(OUT, "peak_shuffling_per_replicate.tsv"), sep = "\t")
fwrite(rbindlist(lapply(RES, function(r) data.table(test = r$test, shuffle = seq_along(r$nul), mean_overlap_bp = r$nul))),
       file.path(OUT, "peak_shuffling_null_distributions.tsv"), sep = "\t")

## ---- figures --------------------------------------------------------------------------------------
COLS <- c("CENP-A at centromeres" = "#4E79A7", "ORF1-V5 at centromeres" = "#F28E2B", "ORF1-V5 at CENP-A" = "#C4660C")
panel <- function(r) {
  x <- r$nul; lo <- min(x); hi <- max(x); span <- max(hi - lo, 1); o <- r$obs
  L0 <- min(lo, o) - 0.05 * span; L1 <- max(hi + 0.05 * span, if (o <= hi + 0.5 * span) o + 0.05 * span else -Inf)
  brk <- o > hi + 0.5 * span                       # break the axis if obs is far above the null
  W <- L1 - L0; gap <- 0.07 * W; rw <- 0.13 * W
  shift <- if (brk) o - (L1 + gap + rw) else 0     # obs drawn on a short second axis segment
  xmax <- if (brk) L1 + gap + 2 * rw else L1
  bw <- span / 40
  hb <- data.table(xb = lo + (pmin(floor((x - lo) / bw), 39) + 0.5) * bw)[, .N, by = xb][, s := "s"]
  lt <- pretty(c(lo, hi), n = 4); lt <- lt[lt >= L0 & lt <= L1]
  dg <- if (length(lt) > 1) max(0, -floor(log10(diff(lt)[1] / 1e3))) else 1
  kb <- function(v, d) formatC(v / 1e3, format = "f", digits = d, big.mark = ",")
  br <- c(lt, if (brk) o - shift); lb <- c(kb(lt, dg), if (brk) kb(o, if (o >= 1e4) 0 else 1))
  ymax <- max(hb$N); ytop <- ymax * 1.85           # headroom so the stats box clears the histogram
  lab <- sprintf("3 replicates, %s peaks\nobs %s bp\nexp %s bp\nO/E = %.2f\np %s %.3g",
                 format(r$n_peaks, big.mark = ","), format(round(o), big.mark = ","),
                 format(round(r$mu), big.mark = ","), r$oe, ifelse(r$p <= 1 / (N_SHUF + 1), "<", "="), r$p)
  g <- ggplot() +
    geom_col(data = hb, aes(x = xb, y = N), width = bw, fill = "grey65", colour = NA) +
    geom_vline(xintercept = if (brk) o - shift else o, colour = COLS[[r$test]], linewidth = 0.8) +
    annotate("label", x = if (brk) L1 else Inf, y = Inf, label = lab, hjust = if (brk) 1 else 1.05,
             vjust = 1.1, size = 2.3, label.size = 0, fill = "white", alpha = 0.85) +
    scale_x_continuous(breaks = br, labels = lb, limits = c(L0, xmax), expand = c(0, 0)) +
    scale_y_continuous(breaks = function(l) { b <- pretty(c(0, ytop), n = 6); b[b <= ytop] }) +
    facet_wrap(~ s, labeller = as_labeller(c(s = r$test))) +
    labs(x = "Mean peak overlap with target per replicate (kb)", y = "Number of shuffles (out of 1,000)") +
    theme_bw(base_size = 9) +
    theme(strip.text = element_text(size = 8), panel.grid.minor = element_blank(), axis.title = element_text(size = 8.5)) +
    coord_cartesian(ylim = c(0, ytop), expand = FALSE, clip = "off")
  if (brk) {                                       # "//" marks with small white gaps in the border
    xm <- L1 + gap / 2; dx <- gap * 0.18; dy <- ymax * 0.04
    for (xx in c(xm - gap * 0.2, xm + gap * 0.2)) for (yy in c(0, ytop))
      g <- g + annotate("segment", x = xx - dx, xend = xx + dx, y = yy - dy, yend = yy + dy, linewidth = 0.4)
    g <- g + annotate("rect", xmin = L1 + gap * 0.3, xmax = L1 + gap * 0.7, ymin = c(-dy, ytop - dy), ymax = c(dy, ytop + dy), fill = "white")
    nl <- length(g$layers); g$layers <- c(g$layers[seq_len(nl - 5)], g$layers[nl], g$layers[(nl - 4):(nl - 1)])
  }
  g
}
FN <- c("CENP-A at centromeres" = "Fig7B_CENPA_at_centromeres", "ORF1-V5 at centromeres" = "Fig7B_ORF1-V5_at_centromeres",
        "ORF1-V5 at CENP-A" = "Fig7C_ORF1-V5_at_CENPA")
for (r in RES) {
  gt <- ggplotGrob(panel(r)); pp <- gt$layout[grepl("^panel", gt$layout$name), ]
  gt$widths[pp$l] <- unit(2.9, "in"); gt$heights[pp$t] <- unit(2.3, "in")    # identical panel size in all three
  pdf(NULL); W <- convertWidth(sum(gt$widths), "in", TRUE) + 0.1; H <- convertHeight(sum(gt$heights), "in", TRUE) + 0.1; invisible(dev.off())
  ggsave(file.path(OUT, paste0(FN[[r$test]], ".pdf")), gt, width = W, height = H)
  ggsave(file.path(OUT, paste0(FN[[r$test]], ".png")), gt, width = W, height = H, dpi = 300)
}

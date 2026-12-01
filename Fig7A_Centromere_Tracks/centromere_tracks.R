## =================================================================================================
## Fig. 7A: CUT&Tag signal and SEACR peaks across the centromere contigs
##
## karyoploteR plot of for each contig:
##   -repeat annotation (from the Chang et al. 2019 assembly annotation)
##   -21-mer-filtered CUT&Tag signal for ORF1-V5 and CENP-A (replicate 1 of each)
##   -SEACR peaks for each sample
##   -unique-21-mer intervals
## The published panel assembled from output in Adobe Illustrator
##
## Inputs
##   -BigWigs/ORF1_BIGWIG_rep1.bw, BigWigs/CENPA_BIGWIG_rep1.bw   (21-mer-filtered coverage; not included)
##   -Peaks/ORF1_PEAKS_rep1.bed, Peaks/CENPA_PEAKS_rep1.bed        (SEACR peaks; not included)
##   -Reference/centromere_contigs_genome.txt
##   -Reference/centromere_repeat_annotation.colors
##   -Reference/kmer_peaks.bed
## Output
##   -Fig7A_Centromere_Tracks/output/Fig7A_Centromere_Tracks.png
## Requires R/Bioconductor packages karyoploteR, regioneR, GenomicRanges, rtracklayer, data.table.
## =================================================================================================

library(karyoploteR)
library(regioneR)
library(GenomicRanges)
library(rtracklayer)
library(data.table)

# --- Paths ---
data_dir <- "."
out_dir  <- file.path(data_dir, "Fig7A_Centromere_Tracks", "output"); dir.create(out_dir, showWarnings = FALSE)
bw_dir   <- file.path(data_dir, "BigWigs")
bed_dir  <- file.path(data_dir, "Peaks")

# --- Genome annotation ---
ref_dir          <- file.path(data_dir, "Reference")
custom.genome    <- toGRanges(file.path(ref_dir, "centromere_contigs_genome.txt"))
custom.cytobands <- toGRanges(file.path(ref_dir, "centromere_repeat_annotation.colors"))
kmer_peaks       <- toGRanges(file.path(ref_dir, "kmer_peaks.bed"))

# --- Samples ---
# Order here = order top-to-bottom in the figure
samples <- list(
  list(name = "ORF1-V5", bw = "ORF1_BIGWIG_rep1.bw",  bed = "ORF1_PEAKS_rep1.bed"),
  list(name = "CENP-A",  bw = "CENPA_BIGWIG_rep1.bw", bed = "CENPA_PEAKS_rep1.bed")
)
n_samples <- length(samples)

# --- Contigs ---
target_contigs <- c("Contig79", "tig00057289", "3R_5", "Contig119", "Y_Contig26")
get_display_name <- function(contig) {
  switch(contig,
         "Contig79"        = "CenX",
         "Contig119"       = "Cen4",
         "Y_Contig26"      = "CenY",
         "3R_5"            = "Cen3",
         "tig00057289"     = "Cen2"
  )
}

# --- Color table for repeat families ---
v <- c("darkcyan","blue","springgreen3","cyan","blueviolet","goldenrod1",
       "red","yellow","maroon","dodgerblue3","forestgreen","grey","grey")
names(v) <- c("10bp","AAGAG","AAGAT","AATAG","Dodeca","Gypsy","Other_DNA",
              "IGS","Jockey","Other_LTR","Other_Non-LTR","Other_simple","Other")

# --- Pre-import data ---
target_regions <- custom.genome[as.character(seqnames(custom.genome)) %in% target_contigs]
for (i in seq_len(n_samples)) {
  bw_file  <- BigWigFile(file.path(bw_dir, samples[[i]]$bw))
  bw_which <- target_regions[as.character(seqnames(target_regions)) %in% seqlevels(bw_file)]
  samples[[i]]$signal <- import(bw_file, which = bw_which)
  # SEACR beds have 6 columns where col 6 is NOT strand -> keep only chr/start/end
  bed_df <- fread(file.path(bed_dir, samples[[i]]$bed), header = FALSE,
                  select = 1:3, col.names = c("chr", "start", "end"))
  samples[[i]]$peaks  <- toGRanges(as.data.frame(bed_df))
}

# --- Track layout ---
# Aboce contig: one signal track per sample
sig_slot  <- 1 / n_samples
sig_track <- function(i) {           # i = 1 is the top track
  k  <- n_samples - i                # karyoploteR r0 = 0 is next to the contig
  r0 <- k * sig_slot
  c(r0 = r0, r1 = r0 + sig_slot * 0.80)
}
# Below contig: kmer peaks + then one peak track per sample
peak_names <- c("Kmer peaks", paste(sapply(samples, `[[`, "name"), "peaks"))
peak_slot  <- 1 / length(peak_names)
peak_track <- function(j) {          # j = 1 is the row closest to the contig
  r0 <- (j - 1) * peak_slot + peak_slot * 0.15
  c(r0 = r0, r1 = r0 + peak_slot * 0.60)
}

pp <- getDefaultPlotParams(plot.type = 2)
pp$data1height <- 450
pp$data2height <- 250

# --- Initialize plot ---
png(file.path(out_dir, "Fig7A_Centromere_Tracks.png"),
    width = 14, height = 18, units = "in", res = 300)
kp <- plotKaryotype(genome = custom.genome,
                    cytobands = custom.cytobands,
                    plot.type = 2,
                    plot.params = pp,
                    ideogram.plotter = NULL,
                    cex = 0.7,
                    chromosomes = target_contigs)

kpAddCytobandsAsLine(kp, color.table = v, border = NA, lwd = 10)
kpAddBaseNumbers(kp, tick.dist = 10000, cex = 0.7, col = "black", font = 2)

# --- Per-contig tracks ---
for (contig in target_contigs) {

  # Signal tracks (data panel 1)
  for (i in seq_len(n_samples)) {
    r <- sig_track(i)
    contig_gr <- samples[[i]]$signal[seqnames(samples[[i]]$signal) == contig]
    local_max <- if (length(contig_gr) > 0) max(contig_gr$score, na.rm = TRUE) else 1
    if (!is.finite(local_max) || local_max <= 0) local_max <- 1

    kpAxis(kp, chr = contig,
           r0 = r["r0"], r1 = r["r1"],
           ymin = 0, ymax = local_max,
           data.panel = 1, cex = 0.55, col = "black", font = 2)

    if (length(contig_gr) > 0) {
      kpBars(kp, chr = contig,
             x0 = start(contig_gr),
             x1 = end(contig_gr),
             y1 = contig_gr$score,
             ymin = 0, ymax = local_max,
             col = "black", border = NA,
             data.panel = 1, r0 = r["r0"], r1 = r["r1"])
    }

    kpAddLabels(kp, labels = samples[[i]]$name,
                chr = contig,
                data.panel = 1,
                r0 = r["r0"], r1 = r["r1"],
                cex = 0.55, srt = 90,
                label.margin = 0.06)
  }

  # Chromosome display name
  kpAddLabels(kp, labels = get_display_name(contig),
              chr = contig,
              data.panel = "ideogram",
              cex = 0.9, font = 2,
              col = "white", label.margin = 0.04)

  kpAddLabels(kp, labels = get_display_name(contig),
              chr = contig,
              data.panel = "ideogram",
              cex = 0.9, font = 2,
              col = "black", label.margin = 0.04)
  
  contig_len <- end(custom.genome[as.character(seqnames(custom.genome)) == contig])[1]
  id_label   <- if (get_display_name(contig) != contig) {
    paste0(contig, " (", get_display_name(contig), ")")
  } else contig
  kpText(kp, chr = contig,
         x = contig_len + 1000, y = 0.5,
         labels = id_label, pos = 4,
         data.panel = "ideogram",
         cex = 0.8, font = 2, col = "black")
}

# --- Peak tracks ---
r <- peak_track(1)
kpPlotRegions(kp, data = kmer_peaks, data.panel = 2,
              r0 = r["r0"], r1 = r["r1"],
              avoid.overlapping = FALSE, col = "gray", border = NA)
kpAddLabels(kp, labels = peak_names[1], data.panel = 2,
            r0 = r["r0"], r1 = r["r1"], cex = 0.55, label.margin = 0.04)

for (i in seq_len(n_samples)) {
  r <- peak_track(i + 1)
  kpPlotRegions(kp, data = samples[[i]]$peaks, data.panel = 2,
                r0 = r["r0"], r1 = r["r1"],
                avoid.overlapping = FALSE, col = "orange", border = NA)
  kpAddLabels(kp, labels = peak_names[i + 1], data.panel = 2,
              r0 = r["r0"], r1 = r["r1"], cex = 0.55, label.margin = 0.04)
}

# --- Legend ---
legend("topright", gsub("_", " ", names(v)), col = v, pch = 15, cex = 0.7,
       title = "Repeat Families", bg = "white")

dev.off()

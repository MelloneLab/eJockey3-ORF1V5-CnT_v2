# eJockey3-ORF1V5-CnT
This repository contains a computational workflow/methods for analyzing CnT data for ORF1p of an engineered Jockey-3 (eJockey-3) retrotransposon and CENP-A (Centromere protein A) in Drosophila melanogaster using Illumina sequencing data.

Input: Illumina short read sequencing data, reference genome assembly
Detects: Protein-DNA interactions between eJockey-3 ORF1p and the genome.

Software versions: R v4.5.3 (data.table v1.18.2.1, ggplot2 v4.0.2; karyoploteR for Fig. 7A), Python v3.13 (pyBigWig v0.3.30), bedtools v2.31.1, SEACR 1.3.

Drosophila heterochromatin assembly (Chang et al. PLoS Bio, 2019 DOI:https://doi.org/10.1371/journal.pbio.3000241)
doi:10.5061/dryad.rb1bt3j/File.S8.Chang_et_al.fasta

Drosophila heterochromatin repeat annotations (Chang et al. PLoS Bio, 2019 DOI:https://doi.org/10.1371/journal.pbio.3000241)
doi:10.5061/dryad.rb1bt3j/File.S9.Chang_et_al.gff.txt

## Repository contents

```
Reference/                        assembly contig sizes, unique-21-mer intervals, centromere contig lengths and repeat annotation
Mapping_Processing/               qc, trimming, processing, mapping, and sorting raw reads
BigWigs/                          21-mer-filtered CUT&Tag coverage tracks (see BigWigs/README.md)
CUT&Tag_Peak_Calling/             SEACR peak calling and reproducible CENP-A peaks
Peaks/                            SEACR peaks per replicate and reproducible CENP-A peaks
Binned_Signal/                    signal summed in 500-bp bins (input for Fig. 7D and Fig. S7)
Fig7A_Centromere_Tracks/          Fig. 7A
Fig7B-C_Peak_Shuffling/           Fig. 7B and 7C
Fig7D_CENPA_Rank_vs_ORF1/         Fig. 7D
FigS7_Replicate_Concordance/      Fig. S7A and S7B
```

## Reference files
- `Reference/dmel_Heterochromatin_assembly.chrom.sizes`: contig lengths of the assembly.
- `Reference/kmer_peaks.bed`: unique 21-mer intervals of the assembly (118,073 intervals, 120.4 Mb)
- `Reference/centromere_contigs_genome.txt`: lengths of the five centromere contigs
- `Reference/centromere_repeat_annotation.colors`: repeat family annotation of the centromere contigs

Centromere contigs: Contig79 (CenX), tig00057289 (Cen2), 3R_5 (Cen3), Contig119 (Cen4), Y_Contig26 (CenY).

## Mapping and processing
Contains the following scripts:
- `Pipeline`: complete pipeline with all steps
- `alignment`: aligns reads to heterochromatin assembly
- `kmer filtering`: filters reads with 21-mers
- `peak calling`: calls peaks with SEACR
- `processing`: process and sort samples
- `quality control`: generates fastqc file
- `sorting`: generate coverage and bigWig
- `trimming`: trims reads with TrimGalore

## Peak calling
`CUT&Tag_Peak_Calling/call_peaks_SEACR.sh` converts each 21-mer-filtered bigwig to a bedGraph using `bigwig_to_bedgraph.py` and calls peaks with SEACR 1.3 in stringent mode with a threshold of 0.01 (top 1% of peaks). Also builds the reproducible CENP-A peaks: built from bp covered by CENP-A peaks in at least two replicates.
Outputs are in `Peaks/`:
`IND_CID_rep{1,2,3}_SEACR.bed`, `IND_V5_rep{1,2,3}_SEACR.bed` (CID = CENP-A), `CID_consensus_2of3.bed`.

## Binned signal
`Binned_Signal/make_bins500.py`
divides the assembly into 500-bp bins and records, for each bin, the number of uniquely mappable bp and the summed 21-mer-filtered coverage of each replicate. Output: `Binned_Signal/bins500.tsv.gz`.

## Fig. 7A – CUT&Tag signal and peaks at the centromeres
`Fig7A_Centromere_Tracks/centromere_tracks.R`
karyoploteR plot of the five centromere contigs: repeat annotation, 21-mer-filtered ORF1-V5 and CENP-A signal (replicate 1), SEACR peaks and unique 21-mers. The published panel was assembled from this output in Adobe Illustrator.

## Fig. 7B–C – Permutation tests
`Fig7B-C_Peak_Shuffling/peak_shuffling.R`
For each replicate, SEACR peaks are shuffled 1,000 times within mappable DNA. The overlap with the target is the total bp of peak inside it. Replicates are pooled by averaging the observed overlaps and shuffles.

## Fig. 7D – ORF1-V5 density across CENP-A rank
`Fig7D_CENPA_Rank_vs_ORF1/cenpa_rank_vs_orf1.R` Bin signal is normalized to mappable bp in each bin and to each replicate's total signal, and replicates are averaged. The 246,709 bins with CENP-A signal are ranked by CENP-A density and split into 1,000 equal groups. Mean ORF1-V5 density per group is plotted.

## Fig. S7 – Replicate concordance
`FigS7_Replicate_Concordance/replicate_concordance.R` Spearman correlation of log2 CPM signal in 500-bp bins between each pair of replicates, at the centromere and non-centromere contigs, for CENP-A (S7A) and ORF1-V5 (S7B).

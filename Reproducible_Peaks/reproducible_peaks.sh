#!/bin/bash
###############################################################################
# Creates bed file of reproducible CENP-A peaks
#
# Input:  Peaks/CENPA_PEAKS_rep{1,2,3}.bed (SEACR peaks per replicate)
# Output: Peaks/CENPA_REPRODUCIBLE_PEAKS.bed (reproducible CENP-A peaks; Fig. 7C)
# Requires: bedtools v2.31.1
###############################################################################
set -euo pipefail
mkdir -p Peaks bedgraph

### reproducible CENP-A peaks: bp covered by peaks in at least two replicates
for r in 1 2 3; do cut -f1-3 Peaks/CENPA_PEAKS_rep${r}.bed | sort -k1,1 -k2,2n > bedgraph/CENPA_rep${r}.sorted.bed; done
bedtools multiinter -i bedgraph/CENPA_rep1.sorted.bed bedgraph/CENPA_rep2.sorted.bed bedgraph/CENPA_rep3.sorted.bed |
    awk '$4>=2' | cut -f1-3 | bedtools merge > Peaks/CENPA_REPRODUCIBLE_PEAKS.bed

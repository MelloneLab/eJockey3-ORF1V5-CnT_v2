#!/bin/bash
###############################################################################
# SEACR peak calling on 21-mer-filtered CUT&Tag tracks and reproducible CENP-A peaks
#
# Input:  Peaks/IND_CID_rep{1,2,3}_SEACR.bed (Fig. 7A-C)
# Output: Peaks/CID_consensus_2of3.bed (reproducible CENP-A peaks; Fig. 7C)
# Requires: python3 + pyBigWig, R (for SEACR), bedtools v2.31.1
###############################################################################
set -euo pipefail
mkdir -p Peaks

### reproducible CENP-A peaks: bp covered by peaks in at least two replicates
for r in 1 2 3; do cut -f1-3 Peaks/IND_CID_rep${r}_SEACR.bed | sort -k1,1 -k2,2n > bedgraph/CID_rep${r}.sorted.bed; done
bedtools multiinter -i bedgraph/CID_rep1.sorted.bed bedgraph/CID_rep2.sorted.bed bedgraph/CID_rep3.sorted.bed |
    awk '$4>=2' | cut -f1-3 | bedtools merge > Peaks/CID_consensus_2of3.bed

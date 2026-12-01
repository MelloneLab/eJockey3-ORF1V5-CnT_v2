#!/bin/bash
###############################################################################
# SEACR peak calling on 21-mer-filtered CUT&Tag tracks and reproducible CENP-A peaks
#
# Input : BigWigs/IND_{CID,V5}_rep{1,2,3}.21merFiltered.bw
# Output: Peaks/IND_{CID,V5}_rep{1,2,3}_SEACR.bed (Fig. 7A-C)
#         Peaks/CID_consensus_2of3.bed (reproducible CENP-A peaks; Fig. 7C)
# CID = CENP-A. SEACR 1.3 (https://github.com/FredHutch/SEACR), stringent mode, with a
# threshold of 0.01 (top 1% of peaks).
# Requires: python3 + pyBigWig, R (for SEACR), bedtools v2.31.1
###############################################################################
set -euo pipefail
SEACR=${1:?usage: call_peaks_SEACR.sh /path/to/SEACR_1.3.sh}
export LC_COLLATE=C
mkdir -p Peaks bedgraph

### bigwig to bedGraph to SEACR
for s in CID V5; do for r in 1 2 3; do
  python3 "CUT&Tag_Peak_Calling/bigwig_to_bedgraph.py" BigWigs/IND_${s}_rep${r}.21merFiltered.bw bedgraph/IND_${s}_rep${r}.bedgraph
  bash "$SEACR" bedgraph/IND_${s}_rep${r}.bedgraph 0.01 non stringent bedgraph/IND_${s}_rep${r}
  cp bedgraph/IND_${s}_rep${r}.stringent.bed Peaks/IND_${s}_rep${r}_SEACR.bed
done; done

### reproducible CENP-A peaks: bp covered by peaks in at least two replicates
for r in 1 2 3; do cut -f1-3 Peaks/IND_CID_rep${r}_SEACR.bed | sort -k1,1 -k2,2n > bedgraph/CID_rep${r}.sorted.bed; done
bedtools multiinter -i bedgraph/CID_rep1.sorted.bed bedgraph/CID_rep2.sorted.bed bedgraph/CID_rep3.sorted.bed |
    awk '$4>=2' | cut -f1-3 | bedtools merge > Peaks/CID_consensus_2of3.bed

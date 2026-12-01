#!/usr/bin/env python3
"""Sum 21-mer-filtered CUT&Tag coverage into 500-bp bins (used as an input for Fig. 7D and Fig. S7).

Genome is divided into 500-bp bins. For each bin, number of uniquely mappable DNA bp recorded
using kmer_peaks.bed. For each sample, summed coverage of its bigwig over each bin is calculated.

usage: python3 make_bins500.py <chrom.sizes> <kmer_peaks.bed> <out.tsv.gz> NAME=file.bw [NAME=file.bw ...]

command used: 
python3 Binned_Signal/make_bins500.py Reference/dmel_Heterochromatin_assembly.chrom.sizes Reference/kmer_peaks.bed Binned_Signal/bins500.tsv.gz \
IND_CID_rep1=BigWigs/IND_CID_rep1.21merFiltered.bw IND_CID_rep2=BigWigs/IND_CID_rep2.21merFiltered.bw IND_CID_rep3=BigWigs/IND_CID_rep3.21merFiltered.bw \
IND_V5_rep1=BigWigs/IND_V5_rep1.21merFiltered.bw IND_V5_rep2=BigWigs/IND_V5_rep2.21merFiltered.bw IND_V5_rep3=BigWigs/IND_V5_rep3.21merFiltered.bw
"""
import sys, gzip
import numpy as np
import pyBigWig

BIN = 500
sizes_f, kmer_f, out_f, *samples = sys.argv[1:]
samples = [s.split("=", 1) for s in samples]

sizes = [(l.split()[0], int(l.split()[1])) for l in open(sizes_f) if l.strip()]
mapp = {c: [] for c, _ in sizes}
for l in open(kmer_f):
    c, s, e = l.split()[:3]
    if c in mapp: mapp[c].append((int(s), int(e)))
bws = [(name, pyBigWig.open(f)) for name, f in samples]
fmt = lambda v: str(int(v)) if float(v).is_integer() else repr(float(v))

with gzip.open(out_f, "wt") as out:
    out.write("\t".join(["chr", "start", "end", "mappable_bp"] + [n for n, _ in samples]) + "\n")
    for c, L in sorted(sizes):
        starts = np.arange(0, L, BIN)
        # uniquely mappable bp per bin
        m = np.zeros(L, dtype=bool)
        for s, e in mapp[c]: m[s:min(e, L)] = True
        mbp = np.add.reduceat(m.astype(np.int64), starts)
        # summed coverage per bin, per sample
        cols = []
        for _, b in bws:
            a = np.zeros(L)
            if c in b.chroms():
                for s, e, v in (b.intervals(c) or []): a[s:min(e, L)] = v
            cols.append(np.add.reduceat(a, starts))
        for i, s in enumerate(starts):
            out.write("\t".join([c, str(s), str(min(s + BIN, L)), str(mbp[i])] +
                                [fmt(col[i]) for col in cols]) + "\n")

#!/usr/bin/env python3
"""Write the non-zero intervals of a bigwig as a bedGraph (input for SEACR).
usage: python3 bigwig_to_bedgraph.py in.bw out.bedgraph"""
import sys, pyBigWig
b = pyBigWig.open(sys.argv[1]); o = open(sys.argv[2], "w")
for c in sorted(b.chroms()):
    for s, e, v in (b.intervals(c) or []):
        if v > 0: o.write(f"{c}\t{s}\t{e}\t{v:g}\n")

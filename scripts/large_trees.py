#!/usr/bin/env python3
"""Simulated trees of about 1,200 and 2,400 living species for tests 8a, 8c and 8d: the model of sim_study.py with an older root.
  large_trees.py OUTDIR      -> OUTDIR/n1200 and OUTDIR/n2400, data folders for ffbd_convert.py (root prior used: 0.9 to 1.1 x the true root age)"""
import os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sim_study as s

for name, root, lo, hi, seed in (('n1200', 177.0, 1100, 1300, 11), ('n2400', 194.0, 2300, 2500, 12)):
    s.T, s.N_MIN, s.N_MAX = root, lo, hi
    d = os.path.join(sys.argv[1], name)
    s.simulate(d, seed)
    shutil.copy(d + '/fast_terms_exact.Rev', d + '/fast_terms.Rev')

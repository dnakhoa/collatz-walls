"""Embedding check: exact min-over-pairs required S at a DEEP window (arbitrary prefix incl. large
digits) must be >= the robust LB computed for its context string by robust.py.
usage: deepcheck.py prefix context   (e.g. 51321 212112111); window = levels len(prefix)+4 .. +7"""
import sys, math
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); import indep_core as ic
pre = [int(c) for c in sys.argv[1]]; ctx = [int(c) for c in sys.argv[2]]
M = 4; K = len(pre) + M
digs = tuple(pre + ctx)
best, maxm, nt = ic.run(digs, len(digs), K, K + 3)
print('prefix', sys.argv[1], 'context', sys.argv[2], 'levels %d..%d' % (K, K + 3), 'min S over pairs %.5f' % best, 'maxM', maxm, 'tuples', nt)

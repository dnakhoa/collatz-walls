#!/usr/bin/env python3
"""Derivation length of the mixed-base Collatz rewriting system on the inputs 2^k - 1.
A string  < b_1 ... b_m >  (b in {f,t}) encodes the number with binary digits 1 b_1 ... b_m.
Rules as in rewrite_check.collatz_rules().  The system is length-preserving except '<t' rules, and
every rewrite strategy gives the same length here only if the system is confluent on these inputs;
we count with two strategies (leftmost and rightmost redex) and print both.
Ledger Section 31, item 7.  Usage: python3 rewrite_derivation_length.py
"""
import rewrite_check

RULES = rewrite_check.collatz_rules()


def run(s, leftmost=True, cap=10 ** 7):
    steps = 0
    while steps < cap:
        best = None
        for l, r in RULES:
            i = s.find(l) if leftmost else s.rfind(l)
            if i >= 0 and (best is None or (i < best[0] if leftmost else i > best[0])):
                best = (i, l, r)
        if best is None:
            return steps, s
        i, l, r = best
        s = s[:i] + r + s[i + len(l):]
        steps += 1
    return None, s


print("rules:", RULES)
print("  k  len   steps(leftmost)  steps(rightmost)  steps/len  steps/len^2   normal form")
for k in (4, 8, 16, 32, 64, 128, 256):
    s = "<" + "t" * (k - 1) + ">"            # 2^k - 1 = binary 1 followed by k-1 ones
    a, nf = run(s, True)
    b, nf2 = run(s, False)
    print("%4d %4d %12s %16s %10.2f %10.4f   %s" % (k, len(s), a, b, a / len(s), a / len(s) ** 2, nf[:30]))

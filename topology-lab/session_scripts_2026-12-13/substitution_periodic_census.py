"""Census for ledger Section 121 item 1: all binary substitutions with s1 beginning 1, s0 beginning 0, both letters in the
image of some power (primitive), blocks up to MAXLEN.  For each fixed point: is some letter right special in the first N
letters (10 and 11, or 00 and 01, both occur)?  Is the word eventually periodic (tested on N letters: a period p <= N/40 holding
on the last 3N/4, so at least 30 repetitions; a short window gives false periods because these words contain cubes)?  The claim: eventually periodic  <=>  no right special letter  <=>  the word is (10)^inf or (01)^inf.
usage: substitution_periodic_census.py MAXLEN N"""
import sys, itertools
MAXLEN, N = int(sys.argv[1]), int(sys.argv[2])
def ev_periodic(w):
    n = len(w); tail = w[n // 4:]
    for p in range(1, n // 40 + 1):
        if tail[p:] == tail[:-p]: return p
    return 0
words = ["".join(x) for k in range(1, MAXLEN + 1) for x in itertools.product("01", repeat=k)]
tot = per = alt = bad = 0; ex = []
for s1 in words:
    if s1[0] != "1" or "0" not in s1: continue
    for s0 in words:
        if s0[0] != "0" or "1" not in s0: continue
        for st in "10":
            w = st
            while len(w) < N: w = "".join(s1 if c == "1" else s0 for c in w)
            w = w[:N]; tot += 1
            special = ("10" in w and "11" in w) or ("00" in w and "01" in w)
            p = ev_periodic(w)
            isalt = w == ("10" * N)[:N] or w == ("01" * N)[:N]
            if p: per += 1
            if isalt: alt += 1
            if (p > 0) != (not special) or (p > 0) != isalt:
                bad += 1
                if len(ex) < 5: ex.append((s1, s0, st, p, special, isalt))
print("fixed points", tot, "| eventually periodic", per, "| alternating", alt, "| disagreements with the claim", bad, ex)

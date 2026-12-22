"""Corrected count for Section 85 (Section 91, item 1).  For odd u <= U and a first run of a odd steps, the next
cofactor is u' = 3^a u / 2^(b+a') up to rounding, and P(b + a' = j) = (j-1) 2^-j for j >= 2, so
   P(u' <= U) = P(b + a' >= k) = (k + 0) 2^(1-k) roughly, with k = ceil(log2(3^a u / U)), and 1 if k <= 2.
Model count(a) = sum over odd u <= U of P(b + a' >= k) exactly, = sum_{j >= k} (j-1) 2^-j = k 2^(1-k).
Prints observed and model counts for each a, a chi-square-like total, for several U.   usage: run_cofactor_model.py U1 U2 ..."""
import sys, math
for U in [int(x) for x in sys.argv[1:]]:
    obs = {}; mod = {}
    for u in range(1, U + 1, 2):
        p = u
        for a in range(1, 40):
            p *= 3; w = p - 1
            b = (w & -w).bit_length() - 1; v = w >> b
            w2 = v + 1; a2 = (w2 & -w2).bit_length() - 1; u2 = w2 >> a2
            if u2 <= U: obs[a] = obs.get(a, 0) + 1
            k = math.ceil(math.log2(p / U))
            mod[a] = mod.get(a, 0.0) + (1.0 if k <= 2 else k * 2.0 ** (1 - k))
    rows = [(a, obs.get(a, 0), mod[a]) for a in range(1, 40) if mod[a] > 0.05 or obs.get(a, 0)]
    chi = sum((o - m) ** 2 / m for a, o, m in rows if m >= 5); nb = sum(1 for a, o, m in rows if m >= 5)
    print("U=%d: a: observed/model  %s" % (U, "  ".join("%d: %d/%.1f" % r for r in rows)))
    print("    sum of (obs-model)^2/model over the %d rows with model >= 5: %.1f; longest observed run %d; model count first below 1 at a = %d"
          % (nb, chi, max(obs), min(a for a, o, m in rows if m < 1)), flush=True)

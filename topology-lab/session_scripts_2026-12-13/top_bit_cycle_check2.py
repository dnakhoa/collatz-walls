"""Wider version of top_bit_cycle_check.py: beam of BEAM mantissas, STEPB bits appended per round, horizon
M = 16 + HPB * (bits known - 16) odd steps of the true depth-3 map; score = gain in bits over the horizon.
Starts from every 16-bit prefix on the worst cycle of the graph and, as a control, from BEAM random prefixes.
usage: top_bit_cycle_check2.py BEAM STEPB ROUNDS HPB"""
import sys, math, random
BEAM, STEPB, ROUNDS, HPB = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
def addd(a, b, d):
    g, p = a & b, a ^ b
    c = 0; wave = g
    for _ in range(d):
        wave <<= 1; c |= wave; wave &= p
    return p ^ c
def gain(n, M, pad=160):
    n = (n << pad) | 1; tot = 0.0
    for _ in range(M):
        m = addd(n, 2 * n + 1, 3) >> 1
        if m == 0: return -1e9
        L1, L2 = n.bit_length(), m.bit_length()
        tot += (L2 - L1) + math.log2((m >> (L2 - 60)) / (n >> (L1 - 60)))
        n = m | 1
    return tot
cyc = ["1100111101001100", "1001101101111000", "1110100100110011", "1010111011100110", "1100011001011000",
       "1001010010000001", "1101111011000001", "1010011100010000", "1111101010011000", "1011101111110001"]
random.seed(4)
for label, beam in (("cycle prefixes", [int(c, 2) for c in cyc]), ("random prefixes", [random.getrandbits(15) | 1 << 15 for _ in range(BEAM)])):
    bits = 16
    for rnd in range(1, ROUNDS + 1):
        bits += STEPB; M = int(16 + HPB * (bits - 16))
        cand = {(b << STEPB) | e for b in beam for e in range(1 << STEPB)}
        scored = sorted(((gain(c, M), c) for c in cand), reverse=True)[:BEAM]
        beam = [c for g, c in scored]
        if rnd % 5 == 0 or rnd == ROUNDS:
            print("%s: %3d leading bits, horizon %3d odd steps: best gain %+7.3f bits (%+.4f per step); 10th best %+.3f"
                  % (label, bits, M, scored[0][0], scored[0][0] / M, scored[min(9, len(scored) - 1)][0]), flush=True)

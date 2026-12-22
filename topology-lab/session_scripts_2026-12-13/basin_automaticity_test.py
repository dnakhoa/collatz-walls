"""Section 191: is the basin of a cycle a 2-automatic set?  Sibling test for the
hypothesis 'the set of integers reaching 1 under 3x+1 is recognisable by a finite
automaton in bases 2 and 3'.  A set S is 2-automatic iff its 2-kernel
{ n -> 1_S(2^j n + r) : j >= 0, 0 <= r < 2^j } is finite.  Here: the number of
distinct kernel elements at depth j, compared on n < 2^(K-j).  If it keeps
doubling (2^j distinct at every depth) the set is not automatic at this range.
Fixed first: K = 22, depths j = 1..10; maps 3x-1 (basin of the cycle {1}) and
5x+1 (basin of {1,3,8,4,2}); control: the set of n with an even number of 1 bits
(automatic: kernel size 2).
usage: python3 basin_automaticity_test.py"""
K = 22; N = 1 << K
def basin(q, d, target_cycle, cap_bits=200):
    res = bytearray(N)                      # 1 = reaches target cycle, 2 = other fate
    tc = set(target_cycle)
    for n in range(1, N):
        x = n; path = []
        while True:
            if x < N and res[x]: f = res[x]; break
            if x in tc: f = 1; break
            if x.bit_length() > cap_bits: f = 2; break
            path.append(x)
            if len(path) > 5000: f = 2; break
            x = (q * x + d) >> 1 if x & 1 else x >> 1
            if x in path[-64:]: f = 2; break          # another (short) cycle
        for y in path:
            if y < N: res[y] = f
    return bytes(1 if v == 1 else 0 for v in res)
def kernel_counts(ind):
    out = []
    for j in range(1, 11):
        L = 1 << (K - j - 1); seen = set()
        for r in range(1 << j): seen.add(ind[r:(L << j):(1 << j)][:L])
        out.append(len(seen))
    return out
tm = bytes(bin(n).count('1') & 1 for n in range(N))
print('control (even/odd bit count):', kernel_counts(tm))
for name, q, d, cyc in [('3x-1 basin of {1}', 3, -1, (1,)), ('5x+1 basin of {1,3,8,4,2}', 5, 1, (1, 3, 8, 4, 2))]:
    b = basin(q, d, cyc); print(name, 'density %.4f' % (sum(b) / N), 'kernel sizes at depth 1..10:', kernel_counts(b))

"""Independent check of the natural matrix interpretation of depth0_certificate.py (no code shared with the prover).
A symbol s acts on N^4 by x -> M_s x + v_s.  The strings are reversed, so a word w_1...w_k acts as w_k o ... o w_1
(the leftmost symbol is applied first).  Conditions: every M_s has entry (0,0) >= 1 (so coordinate 0 is strictly
monotone); for each rule l -> r the map of l dominates the map of r entrywise in matrix and vector; strict in
coordinate 0 of the vector for the rules claimed strict.  Also evaluates coordinate 0 on a few strings.
usage: depth0_certificate_check.py d0cert.json"""
import sys, json
I = json.load(open(sys.argv[1]))
def comp(word):                      # leftmost symbol applied first
    M = [[int(i == j) for j in range(4)] for i in range(4)]; v = [0] * 4
    for s in word:
        A, a = I[s]["M"], I[s]["v"]
        M = [[sum(A[i][k] * M[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
        v = [sum(A[i][k] * v[k] for k in range(4)) + a[i] for i in range(4)]
    return M, v
rules = [("01>", "0a>"), ("0a", "b1"), ("1a", "a0"), ("<a", "<1"), ("0b", "b0"), ("1b", "a1")]
print("monotone (entry (0,0) >= 1 for every symbol):", all(I[s]["M"][0][0] >= 1 for s in I))
for l, r in rules:
    Ml, vl = comp(l); Mr, vr = comp(r)
    weak = all(Ml[i][j] >= Mr[i][j] for i in range(4) for j in range(4)) and all(vl[i] >= vr[i] for i in range(4))
    print("%-4s -> %-4s weakly decreasing: %-5s strict: %s" % (l, r, weak, weak and vl[0] > vr[0]))
print("coordinate 0 of the value of <1 0^j 1> (acting on the zero vector), j = 0..8:",
      [comp("<1" + "0" * j + "1>")[1][0] for j in range(9)])
print("coordinate 0 of <1 0^3 1 0^j 1>, j = 0..6:", [comp("<10001" + "0" * j + "1>")[1][0] for j in range(7)])

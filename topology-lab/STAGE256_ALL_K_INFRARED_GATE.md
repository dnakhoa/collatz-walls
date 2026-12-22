# Stage 256: Closed-Form Structure of the `2K + 1` Infrared Gate — Two Lemmas Proved for All `K`, `S_K` Closed Form Conjectured (Verified `K = 8..22`)

CORE_AXES: integers `x >= 1` (`x > 0` encoded by finite-support binary words on `3x + 1`) restricted to odd residues mod `2^K` without any `(001)` carry-defect event below bit `K` and with trailing-`1` run `L_0(x) < K`. All-prime integrality `c = 1` is encoded in the `+1` source yielding the exact `00`-free allowed set `A_K` and the `2K - 2` edge `v <= 2` DAG of depth `6` (both proved for all `K`), and the 5-family `2K + 1` surviving set `S_K` with minimum mean cycle valuation `v_min = 2 > log2(3)` (verified `K = 8..22`, not proved for general `K`).
KILL_GATE_1_STAGE: (a) Lemma 256-1: exact equality of `A_K` with `00`-free odd residues in `[1, 2^K - 3]` and `|A_K| = F_{K+2} - 2` for `K = 4..15`; (b) Lemma 256-2: `0` edges with `v = 2` outside `(1, 1)`, exact equality of the closed-form `2K - 2` `v = 1` edge set with brute-force transitions, `0` cycles, and pruning depth `6` for `K = 7..15`; (c) Conjecture 256-1: disjointness and `|S_K| = 2K + 1` for `K = 8..40`, exact equality `S_K == alive(K)`, exact 4-node core `C_K` with `min(v, K) = 2*floor(K/2) - 3 >= 5` after removing sink `r = 1`, and Karp `v_min = 2.000000 > log2(3)` for `K = 8..22`; (d) sibling gate on every cycle reached from odd starts below `3000`: **RESULT = NOT SEPARATED on the mandated siblings.** On `3x+5` the only zero-defect cycles are the fixed points `[1]`, `[5]`; the `19`, `23`, `187`, `347` cycles all carry negative carry defects. On `3x-1` every element has `d_0 = -1` by convention, so the test is vacuous. Zero-defect non-trivial cycles exist only on `3x+7 [5, 11]`, `3x+25 [17, 19, 41, 37]`, `3x+47 [5, 31, 35, 19, 13, 43, 11]`.

**The Collatz conjecture is not proved here.** What this stage establishes:

- **Proved for all `K`:** Lemma 256-1 (`K >= 4`) and Lemma 256-2 (`K >= 7`).
- **Conjectured, verified by exhaustive pruning for `K = 8..22`:** the closed form of the surviving set `S_K` and the 4-node core `C_K` (Conjecture 256-1). The proof that every vertex outside `S_K` drains is missing.
- **Conditional:** Proposition 256-2 (the reformulation of `x_0 -> 1`) holds wherever Conjecture 256-1 holds at the `K` it uses, so it is unconditional only for orbits with `sup_t L_0(x_t) <= 21`.
- **Sibling gate: not passed.** The reformulation is equally consistent with `3x + 5`, which has non-trivial cycles (Section 6). It therefore carries no information that distinguishes `3x + 1` from `3x + 5`.

Files: [`stage256_all_k_infrared_gate_lab.py`](stage256_all_k_infrared_gate_lab.py) (`checks = 3524`, `total_errors = 0`, `exit 0`). Of the `3524` checks, `3333` test the closed-form families against themselves (range, oddness and `00`-free membership for `K = 8..40`); `191` compare a formula with the dynamics.

*Revised 2026-12-21:* an earlier version of this note stated Conjecture 256-1 as a theorem for all `K >= 8` on the strength of `K = 8..14`, and reported the sibling gate on `3x+7`, `3x+25`, `3x+47` only.

---

## 1. Setup

For an integer `K >= 4`, let `r in {1, 3, ..., 2^K - 3}` be an odd residue modulo `2^K` (removing `r = 2^K - 1` enforces trailing-`1` run `L_0(x) < K`). Define the carry recursion of `3r + 1 = r + 2r + 1` by `k_0 = 1` and `k_j = 1` iff `b_j + b_{j-1} + k_{j-1} >= 2` for `1 <= j <= K - 1`, where `b_j` is bit `j` of `r`. Let

- `A_K` be the set of odd `r in [1, 2^K - 3]` with no index `1 <= j <= K - 1` satisfying `(b_j, k_j) = (1, 0)`.
- `G_K` be the directed weighted graph on `A_K`: for each `r in A_K`, if `2^K | (3r + 1)` add edges `r -> w` of weight `K` for all `w in A_K`; otherwise let `v = v_2(3r + 1) in [1, K - 1]` and add edges `r -> w` of weight `v` for all `w in A_K` such that `w == ((3(r + t 2^K) + 1) / 2^v) mod 2^K` for some `t in {0, ..., 2^v - 1}`.

---

## 2. Lemma 256-1 (`00`-Free Characterization & Fibonacci Cardinality)

For every `K >= 4`:

1. `A_K = {r in {1, 3, ..., 2^K - 3} : the unpadded binary expansion of r contains no "00"}`.
2. `|A_K| = F_{K+2} - 2` (with `F_1 = F_2 = 1`).

**Proof.** Since `b_0 = k_0 = 1`, we have `k_1 = 1`. By induction on `j >= 1`, assuming no `(b_i, k_i) = (1, 0)` occurred for `i < j`:
- if `(b_j, b_{j-1}) = (0, 0)`, then `b_j + b_{j-1} + k_{j-1} <= 1`, so `k_j = 0`;
- if `(b_j, b_{j-1}) = (0, 1)`, then `k_{j-1} = 1`, so `b_j + b_{j-1} + k_{j-1} = 2`, giving `k_j = 1`;
- if `(b_j, b_{j-1}) = (1, 1)`, then `b_j + b_{j-1} + k_{j-1} >= 2`, giving `k_j = 1`;
- if `(b_j, b_{j-1}) = (1, 0)`, then `k_j = k_{j-1}`, so `k_j = 0` iff `(b_j, b_{j-1}, b_{j-2}) = (1, 0, 0)`.

Thus `(b_j, k_j) = (1, 0)` occurs for some `1 <= j <= K - 1` iff `r` contains `100` in bits `0..K-1`, i.e., iff the unpadded binary expansion of `r` contains `00`.

For the count, an odd `r` of exact bit length `L` has `b_{L-1} = b_0 = 1`. There is `1` such number for `L = 1` (`r = 1`), and for `L >= 2` the `L - 2` interior bits form a `00`-free binary string (count `F_L`). Summing gives `1 + sum_{L=2}^K F_L = F_{K+2} - 1`, and excluding `r = 2^K - 1` gives `|A_K| = F_{K+2} - 2`. Verified element-for-element for `K = 4..15` (`|A_15| = 1595`).

---

## 3. Lemma 256-2 (Exact `2K - 2` Edge Set & Depth-6 `v <= 2` DAG)

For every `K >= 7`, let `G_K^{<=2}` be the subgraph of `G_K` retaining edges of weight `v <= 2` except the self-loop `(1, 1)`. Then:

1. `G_K^{<=2}` contains **zero** edges of weight `v = 2`.
2. `G_K^{<=2}` has **exact** cardinality `2K - 2`, given by three disjoint families (`M_s = 2^s - 1`):
   - **Class I (`K - 2` edges, `t = 0`):** `M_s -> 2^s + 2^{s-1} - 1` for `2 <= s <= K - 1`.
   - **Class Ib (`3` edges, `t = 1`):** `M_{K-1} -> M_{K-2}`, `M_{K-2} -> 2^{K-1} + 2^{K-2} + 2^{K-3} - 1`, and `M_{K-3} -> 2^{K-1} + 2^{K-3} + 2^{K-4} - 1`.
   - **Class II (`K - 3` edges):** `W_s -> M_{s-1}` for `2 <= s <= K - 2`, where `W_s = (2^{K+1} + 2^s)/3 - 1` (`t = 0`) if `s == K (mod 2)` and `W_s = (2^K + 2^s)/3 - 1` (`t = 1`) if `s == K - 1 (mod 2)`.
3. `G_K^{<=2}` is acyclic, and iterative removal of zero-outdegree vertices terminates in **exact depth `6`** (unique longest directed path has `5` edges / `6` vertices):
   `M_{K-1} -> (2^{K-1} + 2^{K-2} - 1) -> M_{K-3} -> (2^{K-1} + 2^{K-3} + 2^{K-4} - 1) -> M_{K-5} -> (2^{K-5} + 2^{K-6} - 1)`.

**Proof.**
1. `v_2(3r + 1) = 2 <=> r == 1 (mod 8)`. Any `r > 1` with `r == 1 (mod 8)` contains `00` in its lowest three bits and is not in `A_K`. For `r = 1`, the only transition is `(1, 1)`, which is excluded.
2. `v_2(3r + 1) = 1 <=> r == 3 (mod 4)`. Let `s >= 2` be the length of the trailing-`1` run of `r` (`2 <= s <= K - 1` since `r < 2^K - 1`).
   - *Case `r = M_s` (`2 <= s <= K - 1`):* `(3M_s + 1 + 3t 2^K)/2 = 2^s + 2^{s-1} - 1 + 3t 2^{K-1}`. For `t = 0`, `2^s + 2^{s-1} - 1` is `00`-free for all `2 <= s <= K - 1` (Class I). For `t = 1`, reducing mod `2^K` gives `M_{K-2}` (`s = K - 1`), `2^{K-1} + 2^{K-2} + 2^{K-3} - 1` (`s = K - 2`), and `2^{K-1} + 2^{K-3} + 2^{K-4} - 1` (`s = K - 3`), all `00`-free (Class Ib); for `s <= K - 4`, `2^{K-1} + 2^s + 2^{s-1} - 1` has at least two zeros between bits `K - 1` and `s`, so it leaves `A_K`.
   - *Case `r > M_s` (`2 <= s <= K - 2`):* Write `r = q 2^{s+1} + 2^s - 1` with `0 < q < 2^{K-s-1}`. Because bit `s` of `r` is `0` and `r` is `00`-free, bit `s + 1` must be `1`, so `q` is odd. Thus `3q + 1` is even, and `((3r + 1 + 3t 2^K)/2) mod 2^K = (((3q + 1 + 3t 2^{K-1-s}) mod 2^{K-s}) 2^s + 2^{s-1} - 1)`. Because bit `s - 1` is `0` and bit `s` is even (i.e., `0`), this lies in `A_K` iff `3q + 1 + 3t 2^{K-1-s} == 0 (mod 2^{K-s})`, leaving `M_{s-1}`. Using `0 < 3q + 1 < 3 * 2^{K-1-s}` and `3 nmid (3q + 1)`:
     - `t = 0` forces `3q + 1 = 2^{K-s}` (`s == K mod 2`), giving `W_s = (2^{K+1} + 2^s)/3 - 1`.
     - `t = 1` forces `3q + 1 = 2^{K-1-s}` (`s == K - 1 mod 2`), giving `W_s = (2^K + 2^s)/3 - 1`.
   Class II edges are distinct from Class Ib because `W_{K-2}` maps to `M_{K-3}`, not `M_{K-2}` (total `(K - 2) + 3 + (K - 3) = 2K - 2`).
3. Every Class II target is `M_{s-1}`, and every Class I target has trailing-`1` run `s - 1` and bit `s` equal to `0`. Tracing maximal paths from `{M_s}` yields the strict decrease `s -> s - 2` through Class Ib/II targets `W_{K-2}, W_{K-4}` (for `K >= 7`), ending at `2^{K-5} + 2^{K-6} - 1`, which has outdegree `0` in `G_K^{<=2}`. All other branches terminate in `<= 4` edges.

Verified identically against brute-force graph construction for `K = 7..15`.

---

## 4. Conjecture 256-1 (Closed Form of `S_K`, 4-Node Core `C_K`, and `v_min = 2`; Verified `K = 8..22`)

For an integer `K >= 8`, set `A_even = 2 * floor((K + 1)/2)` and `A_odd = 2 * floor(K/2) + 1`. Define the five families:

- `F_1 = { (2^v - 1)/3 : v in {2, 4, ..., A_even} }` (size `floor((K + 1)/2)`)
- `F_2 = { (5 * 2^v - 1)/3 : v in {1, 3, ..., A_odd - 2} }` (size `floor(K/2)`)
- `F_3 = { (2^{A_odd} + 2^v - 1)/3 : v in {1, 3, ..., A_odd - 4} }` (size `floor(K/2) - 1`)
- `F_4 = { (2^{A_even} + 3 * 2^v - 1)/3 : v in {1, 3, ..., A_even - 3} }` (size `floor((K + 1)/2) - 1`)
- `F_5 = { (11 * 2^{A_even - 5} - 1)/3, (23 * 2^{A_odd - 6} - 1)/3, (23 * 2^{A_odd - 4} - 1)/3 }` (size `3`).

Let `alive(K)` be the set of vertices of `G_K` left after iteratively removing zero-outdegree vertices (the vertices from which an infinite walk exists), and `alive_1(K)` the same after first deleting the vertex `r = 1`.

**Conjecture.** For every integer `K >= 8`:

1. `alive(K) = S_K := F_1 U F_2 U F_3 U F_4 U F_5`, a disjoint union of cardinality
   `floor((K+1)/2) + floor(K/2) + (floor(K/2) - 1) + (floor((K+1)/2) - 1) + 3 = 2K + 1`.
2. `alive_1(K) = C_K := { (2^{A_even - 2} - 1)/3, (2^{A_even} - 1)/3, (5 * 2^{A_odd - 4} - 1)/3, (5 * 2^{A_odd - 2} - 1)/3 }`.

**What follows from the conjecture at a given `K`.**

- The vertex `1` has the single out-edge `1 -> 1` (Lemma 256-2, part 1), so an infinite walk either reaches `1` and stays there, or never visits `1` and lies entirely inside `C_K`.
- By their definition, the vertices of `C_K` have `3u + 1` equal to `2^{A_even - 2}`, `2^{A_even}`, `5 * 2^{A_odd - 4}` and `5 * 2^{A_odd - 2}`, so every edge out of `C_K` has weight `min(v, K) >= A_odd - 4 = 2 * floor(K/2) - 3 >= 5`.
- Hence every cycle other than `1 -> 1` has mean weight `>= 5`, and `v_min(G_K) = 2 > log_2(3) = 1.5849625...`, attained only on the self-loop `1 -> 1`.

**What is proved and what is not.** Lemma 256-2 alone does not give `v_min > log_2(3)`: it allows up to five consecutive `v = 1` edges followed by one edge with `v >= 3`, a mean of `8/6 = 4/3 < log_2(3)`. The bound needs item 2, and item 2 needs a proof that every `u in A_K \ S_K` drains to zero outdegree in finitely many pruning rounds. That proof is not in this stage. Disjointness, cardinality and `00`-free membership of `F_1..F_5` are elementary but are also only checked here (`K = 8..40`), not written out.

**Structural role of `F_1..F_5`.**
- `F_1` consists of the exact `Z`-preimages of `1` (`3u + 1 = 2^v`); `F_2` consists of the exact `Z`-preimages of `5` (including `u = 3 -> 5` at `v = 1`).
- `F_3` consists of the modular preimages of `1` (`3u + 1 = 2^{A_odd} + 2^v`, including the `v = 1` boundary node `a_1 = (2^{A_odd} + 1)/3 -> 1`).
- `F_4` consists of the modular preimages of `3` (`3u + 1 = 2^{A_even} + 3 * 2^v`, including the `v = 1` boundary node `b_1 = (2^{A_even} + 5)/3 -> 3`).
- `F_5` consists of the three `00`-free preimages of `a_1` and `b_1` (at `3u + 1 = 11 * 2^{A_even - 5}`, `23 * 2^{A_odd - 6}`, `23 * 2^{A_odd - 4}`).

**Evidence.** Brute-force iterative pruning and Karp's minimum-mean-weight cycle algorithm for `K = 8..22`; disjointness, `00`-free membership and `|S_K| = 2K + 1` for `K = 8..40`. In every row below `alive(K) = S_K` and `alive_1(K) = C_K` hold exactly.

| `K` | `|A_K|` | `|S_K|` | `(|F_1|, |F_2|, |F_3|, |F_4|, |F_5|)` | `|C_K|` | `min_v(C_K)` | `v_min` |
|---:|---:|---:|---|---:|---:|---:|
| `8` | `53` | `17` | `(4, 4, 3, 3, 3)` | `4` | `5` | `2.000000` |
| `9` | `87` | `19` | `(5, 4, 3, 4, 3)` | `4` | `5` | `2.000000` |
| `10` | `142` | `21` | `(5, 5, 4, 4, 3)` | `4` | `7` | `2.000000` |
| `11` | `231` | `23` | `(6, 5, 4, 5, 3)` | `4` | `7` | `2.000000` |
| `12` | `375` | `25` | `(6, 6, 5, 5, 3)` | `4` | `9` | `2.000000` |
| `13` | `608` | `27` | `(7, 6, 5, 6, 3)` | `4` | `9` | `2.000000` |
| `14` | `985` | `29` | `(7, 7, 6, 6, 3)` | `4` | `11` | `2.000000` |
| `15` | `1595` | `31` | `(8, 7, 6, 7, 3)` | `4` | `11` | `2.000000` |
| `16` | `2582` | `33` | `(8, 8, 7, 7, 3)` | `4` | `13` | `2.000000` |
| `17` | `4179` | `35` | `(9, 8, 7, 8, 3)` | `4` | `13` | `2.000000` |
| `18` | `6763` | `37` | `(9, 9, 8, 8, 3)` | `4` | `15` | `2.000000` |
| `19` | `10944` | `39` | `(10, 9, 8, 9, 3)` | `4` | `15` | `2.000000` |
| `20` | `17709` | `41` | `(10, 10, 9, 9, 3)` | `4` | `17` | `2.000000` |
| `21` | `28655` | `43` | `(11, 10, 9, 10, 3)` | `4` | `17` | `2.000000` |
| `22` | `46366` | `45` | `(11, 11, 10, 10, 3)` | `4` | `19` | `2.000000` |

---

## 5. Proposition 256-2 (Reformulation of `x_0 -> 1`, Conditional on Conjecture 256-1)

Let `U_IR(x_0) = sum_{t >= 0} Gamma_{x_t}^-(1/sqrt(2))` along the odd `3x + 1` orbit `{x_t}` of an odd integer `x_0 >= 1`, where `Gamma_x^-(q) = sum_{d_j = -1} q^j` sums over the negative carry-defect positions of `x` (Stage 254).

**Statement.** If `x_0 -> 1`, then `U_IR(x_0) < infinity` and `sup_t L_0(x_t) < infinity`. Conversely, suppose both are finite, put `K = max(8, 1 + sup_t L_0(x_t))`, and suppose Conjecture 256-1 holds at this `K`. Then `x_0 -> 1`. The converse is therefore unconditional when `sup_t L_0(x_t) <= 21`, and conditional otherwise.

**Proof.**
- **(=>)** The orbit reaches `1` in finitely many steps and stays there; `Gamma_1^-(q) = 0` and `L_0(1) = 1`.
- **(<=)** A defect at a position `j <= K - 1` contributes at least `(1/sqrt(2))^{K-1} > 0` to `U_IR(x_0)`, so only finitely many steps have a defect below bit `K`. Carries below bit `K` depend only on `x_t mod 2^K`, and `L_0(x_t) < K` excludes the residue `2^K - 1`, so from some time `T` on the residues `r_t = x_t mod 2^K` form an infinite walk in `G_K`. By the conjecture at `K`, the walk either visits `1` or stays in `C_K`.
  - If it stays in `C_K`, every step has `v_2(3x_t + 1) >= 5`, so `x_{t+1} <= (3x_t + 1)/32 < x_t` for all `t >= T`. An infinite strictly decreasing sequence of positive integers does not exist, so this case is impossible.
  - If it visits `1`, it stays at the residue `1` forever, so `v_2(3x_t + 1) = 2` at every later step and `x_{t+1} = (3x_t + 1)/4 < x_t` while `x_t > 1`. The orbit decreases to `1`.

**What this reformulation is worth.** Both finiteness conditions are open for general `x_0`, and neither is easier than the conjecture: they are stated on the whole orbit, and the only known way to show `U_IR(x_0) < infinity` is to show that the orbit reaches `1`. The proposition has the same logical shape as the one-line fact

`x_0 -> 1`   <==>   `x_t == 1 (mod 4)` for all large `t`,

where `(<=)` holds because `v >= 2` at every step gives `x_{t+1} <= (3x_t + 1)/4 < x_t`. Proposition 256-2 replaces the residue class `1 mod 4` by the larger family `A_K`; it does not supply a way to prove the orbit enters it. Section 6 shows the same statement is consistent with `3x + 5`.

---

## 6. Sibling Gate: Not Passed on `3x + 5` and `3x - 1`

`part_d()` of [`stage256_all_k_infrared_gate_lab.py`](stage256_all_k_infrared_gate_lab.py) counts the negative carry-defect terms on every cycle of `x -> (3x + c)/2^v` reached from an odd start below `3000`. A cycle with a positive count has `U_IR = infinity`; a cycle with count `0` has `U_IR = 0`.

**Mandated siblings.**

| Map | Cycle | Negative defects | Mean `v` |
|---|---|---:|---:|
| `3x + 1` | `[1]` | `0` | `2.0000` |
| `3x + 5` | `[1]` (fixed point) | `0` | `3.0000` |
| `3x + 5` | `[5]` (fixed point) | `0` | `2.0000` |
| `3x + 5` | `[19, 31, 49]` | `2` | `1.6667` |
| `3x + 5` | `[23, 37, 29]` | `1` | `1.6667` |
| `3x + 5` | minimum `187`, length `17` | `20` | `1.5882` |
| `3x + 5` | minimum `347`, length `17` | `20` | `1.5882` |
| `3x - 1` | `[1]` (fixed point) | `1` (beyond `d_0`: `0`) | `1.0000` |
| `3x - 1` | `[5, 7]` | `3` (beyond `d_0`: `1`) | `1.5000` |
| `3x - 1` | `[17, 25, 37, 55, 41, 61, 91]` | `14` (beyond `d_0`: `7`) | `1.5714` |

- **`3x + 5`: not separated.** The zero-defect cycles are exactly the two fixed points. All four non-trivial cycles, including the `187` and `347` cycles, carry defects. So "a zero-defect cycle is a fixed point" and "an orbit converges to a fixed point iff its `U_IR` is finite" read the same on `3x + 5` as on `3x + 1`, although `3x + 5` has non-trivial cycles and `3x + 1` is conjectured to have none. (Checked on these cycles; the `3x + 5` analogue of the graph statement is not proved here.)
- **`3x - 1`: vacuous.** Under the Stage 254 convention `d_0 = -1` on every element of a `3x - 1` orbit, so the count is never `0` and `U_IR` is infinite on every orbit. Discounting `d_0`, the picture matches `3x + 5`: the fixed point has no further defects and both non-trivial cycles do.

**Other siblings.** Zero-defect non-trivial cycles do exist for some `c`: `3x + 7` cycle `[5, 11]` (mean `v = 2.0000`), `3x + 25` cycle `[17, 19, 41, 37]` (mean `v = 2.0000`), `3x + 47` cycle `[5, 31, 35, 19, 13, 43, 11]` (mean `v = 2.5714`). So the graph statement of Section 4 is not a tautology: it fails for these `c`. The other cycles of `3x + 25` and `3x + 47` found below `3000` all carry defects.

**Consequence.** A statement that reads the same on `3x + 1` and `3x + 5` cannot by itself exclude non-trivial cycles. All the difficulty of the conjecture sits in "`U_IR(x_0) < infinity` for every `x_0`", which is false for `3x + 5` and open for `3x + 1`. Under the repository's one-stage kill rule, the infrared gate does not pass as a route to a proof; the two lemmas and the conjectured closed form stand as structural facts about `G_K`.

---

## 7. Literature Benchmark (`Gate G1` on Stage 247) & Classical Tools Adapted

- **Stage 247 vs. published literature:** Stage 247 (`STAGE247_PRUNED_GM_RECORD_PUSH.md`) certifies no `L`-circuit for `L <= 121` at Barina's verification floor `X_0 = 2^{71}`. In the peer-reviewed literature, Christian Hercher's *"There are no Collatz `m`-Cycles with `m <= 91`"* (*J. Integer Sequences*, Vol. 26, 2023, Article 23.3.5; with a June 2026 corrigendum correcting an inequality step in Theorem 21) proves no non-trivial `m`-cycles with `m <= 91`. As already noted, higher unrefereed computational `m`-cycle claims (e.g., `m <= 126, 130, 133`) exist externally (not independently verified here), so Stage 247 is recorded as an advance of this repository's exact `m`-block certificate framework rather than a global world record.
- **Classical tools adapted across Stages 249–256:**
  1. **Kummer's carry-digit theorem (1852)** — counting carries in `x + 2x + 1 = 2^v x'` via digit sums and splitting carry defects `d_j in {-1, 0, +1}`.
  2. **Clifford / Study dual numbers `Z[eta]/(eta^2 = 0)` (1873 / 1903)** — linearizing bit perturbations on vertical delay rings `V_v` into integer cocycles.
  3. **Floquet monodromy (1883) and Perron–Frobenius theory (1907 / 1912)** — bounding period-`P` tangent spectral radii against `rho(b/a)`.
  4. **Complex-base perturbation (`q = 2 - dq`), Rouché's theorem (1862), and `{-1, 0, 1}` polynomials** — exposing `(2 - q) Gamma_x(q)` and the zero-free threshold `q_crit = 1/sqrt(2)`.
  5. **Möbius transformation `w = q/(2 - q)` and Karp's minimum-mean-weight cycle algorithm (1978)** — mapping the IR/UV sectors and certifying `v_min(G_K) = 2`.

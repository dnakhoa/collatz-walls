# Stage 238: Window-Matching Pruning for `G_3(B)` — `O(B^3)` Instead of `O(B^4)`, and No `L`-Circuit for `L <= 118` at `2^71`

CORE_AXES: positivity is the size cut `x_0 < 2^B` on a positive odd integer: the pruning lemma says an integer that small can carry a long five-run parity word only if a window of `3^{-s}` repeats. All-prime integrality is `c = 1` in `m_i 3^{k_i} - 1 = 2^{r_i} x_{i+1}`; every value that enters the certificate is settled in exact integers from that definition.
KILL_GATE_1_STAGE: the pruned program must (a) reproduce every stored exhaustive `G_3` value, (b) list every tuple the lemma says it lists (recall against the exhaustive loop and against exact integers), (c) give the same `G_3` for every window width `W`. One mismatch kills the stage. All three held.

**The Collatz conjecture is not proved here.** This stage is Open Ground #1 of `OPEN_GROUND_MASTER_TABLE.md`: an unconditional bound on cycles, obtained by exact computation.

## 1. Outcome

| Command | Exit | Certified | First survivor | Status of the `G_3` values used |
|---|---|---|---|---|
| `python3 beast_a_g3_cert.py prove 8 10 71` | `0` (7 min 9 s) | **no `L`-circuit for `L <= 116`** at `X_0 = 2^71` | `L = 117`, ratio `1.0733` | all 54 widths computed by the exhaustive program `g3_exact.c`; the ten new ones by both programs |
| `python3 beast_a_g3_cert.py prove 9 10 71` | `0` (17 min 43 s) | **no `L`-circuit for `L <= 118`** at `X_0 = 2^71` | `L = 119`, ratio `1.0747` | as above, plus six widths `3225 .. 3791` computed by the pruned program only |

Both runs print `[every G_3 and G_2 value exact]`. The previous certified range was `L <= 113` (Stage 215).

- The ten `G_3` widths the `L <= 116` certificate was missing are `370, 591, 942, 1500, 2029, 2149, 2195, 2224, 2294, 2386`. The plan table had listed `370, 601, 969, 1554, ..., 2482`; those came from a pessimistic model, and the exact ladder `88 -> 142 -> 231 -> 370 -> 591 -> 942 -> 1500 -> 2386` is shorter at every rung.
- They were computed by a new program, `g3_prune.c`, and then all ten were recomputed by the unmodified exhaustive `g3_exact.c`: **ten of ten agree** in `a3`, and in `u3` to `10^{-9}`.
- A ninth three-block step needs six more widths, `3225, 3414, 3487, 3532, 3644, 3791`. The pruned program computed them in 2.4 to 4.1 minutes each. The exhaustive program would need `3.9 * 10^13` tuples for the six (several hours); that check was not run.
- No `G_4` program and no new Lean file were built. Section 6 says what a `G_4` step would cost.

## 2. The pruning lemma

Setting as in `g3_exact.c`. `x_0 < 2^B` is odd, its parity word begins `1^{k_0} 0^{r_0} 1^{k_1} 0^{r_1} 1^{k_2}`, and class E4 is `k_0 + r_0 + k_1 + r_1 < B <= k_0 + r_0 + k_1 + r_1 + k_2`, one `x_0` per tuple `(k_0, r_0, k_1, r_1)`. Write

    w = B - k_0,   s = k_0 + k_1,   R = r_0 + r_1,   J_j = 3^{-j} mod 2^M  (M >= B + 64),
    X = J_{k_0} - 2^{r_0} J_{k_0} + 2^{r_0 + k_1} J_s - 2^{r_0 + k_1 + r_1} J_s,
    k_2 = (B - k_0 - r_0 - k_1 - r_1) + e,    e = v_2(floor(X / 2^w)) >= 0.

So `k_0 + k_1 + k_2 = B - R + e`: a tuple is as good as `e`, the number of extra odd steps the fifth run takes past bit `B`, is large. The generic bounds are `k-sum <= B - 3` and `u <= B + (delta - 1)(B - 3) - 3 + 10^{-8} B`.

**Lemma (i): small `e` cannot matter.** If `e <= R - 3`, the tuple beats neither generic bound.

*Proof.* `k-sum = B - R + e <= B - 3`. And `u = u_0 + (delta - 1) k-sum - R - 1 + 10^{-8} B` with `u_0 = log2(x_0 + 1) <= B`, so `u <= B + (delta - 1)(B - 3) - R - 1 + 10^{-8} B`, which is at most the generic `u` because `R >= 2`. ∎

**Lemma (ii): large `e` is a window match.** For `W >= 1` write `win_j(t)` for bits `[t, t + W)` of `J_j`, and `q = B - s - r_0`, `p = q - r_1` (so `p >= 1`). If `e >= W` then

    win_s(p) = win_{k_0}(w) - win_{k_0}(w - r_0) + win_s(q) + kappa   (mod 2^W)   for some kappa in {-2, -1, 0, 1}.

*Proof.* `e >= W` says `floor(X / 2^w) = 0 mod 2^W`. `X` is a signed sum of four non-negative integers `T_1 - T_2 + T_3 - T_4`. Writing `T_i / 2^w = a_i + f_i` with `a_i` an integer and `0 <= f_i < 1` gives `floor(X / 2^w) = a_1 - a_2 + a_3 - a_4 + floor(f_1 - f_2 + f_3 - f_4)`, and the last floor lies in `{-2, -1, 0, 1}`. Finally `a_i mod 2^W` is a window: `floor(2^t J / 2^w) mod 2^W` is bits `[w - t, w - t + W)` of `J`, and the four positions are `w`, `w - r_0`, `q`, `p`, all at least `1`. ∎

**Consequence.** Fix `W = 32`. Tuples with `R <= W + 1` are enumerated directly: `O(B^2 W^2)` of them. A tuple with `R >= W + 2` matters only if `e >= R - 2 >= W` by (i), hence only if the window of `J_s` at `p` equals one of four known 32-bit values by (ii). For each `s` the program hashes the windows `win_s(p)`, then asks `4 (s - 1)(B - s - 2)` questions: `O(B^3)` lookups in all. Every hit is printed and settled in exact integers by `g3_lab.sim3`, straight from the definition. Classes E0 to E3 are untouched (`O(B^3)` already). The result is the same maximum over the same set, not an approximation.

Hits are not rare, which is what makes the tests in Section 3 meaningful: for `s <= 5` the binary expansion of `3^{-s}` is periodic with period `2 * 3^{s-1}`, so windows repeat and there are `O(B^2)` genuine tuples with `e >= 32` (7,201 of them at `B = 330`, inside 19,057 matches; the match list reaches 2.7 million at `B = 3791`). None of them wins.

Rounding: the program's upper bound for `u_0` is padded by about `10^{-11}`, so (i) is used with a margin. In the matching pass `R >= 34`, which leaves a margin of 32.

## 3. Kill gate

Command: `python3 topology-lab/stage238_g3_prune_lab.py verify` — `checks = 203855`, `total_errors = 0`, exit `0`, 35 s.

| Test | What it compares | Result |
|---|---|---|
| V1 | Lemma (i) and (ii) on every E4 tuple at `B = 12, 17, 23, 30, 38, 44`, exact integers from the definition, `W = 3, 5, 8, 13` | 222,671 tuples; all 35,079 cases with `e >= W` match |
| V2 | Recall: every tuple with `R >= W + 2` and `e >= W` found by the unpruned loop must be among the candidates. Nine pairs `(B, W)` from `(40, 3)` to `(330, 32)`; at `B <= 60` also against an exact-integer list | 260,321 tuples, none missing |
| V4 | Pure Python over all five classes from the definition (`g3_lab.exact_G3_py`), `B = 8..36, 41, 47`, `W = 3, 4, 7` | agree |
| V5 | Class representatives from one table of `3^{-s}` against `g3_lab.x0_of_class` | 188,112 tuples agree |
| V3a | Stored exhaustive values, 31 widths `<= 250`, short windows `W = 8..28` (the maximum then arrives through the matching pass) | agree |
| V3b | Stored exhaustive values, 49 widths `<= 900`, `W = 32` | agree |

`python3 topology-lab/stage238_g3_prune_lab.py audit`: all **57** previously stored exhaustive widths (`68 .. 1443`) recomputed with `W = 32` in **57 s**, `total_errors = 0`. The exhaustive runs that produced those 57 values took 1,680 s.

## 4. The new widths

Rungs 4 to 8 (the ten widths behind `L <= 116`). Last column: `python3 stage238_g3_prune_lab.py unpruned B`, the exhaustive program on the same width.

| `B` | `a3` | `a3 - B` | `u3` | next rung | `a` witness | lookups | matches | pruned, s | exhaustive `g3_exact.c` |
|---:|---:|---:|---:|---:|---|---:|---:|---:|---|
| 370 | 384 | 14 | 590.058483389 | 591 | `E4 (205, 4, 36, 1)` | 3.2e7 | 24,163 | 0.3 | agrees, 1 s |
| 591 | 608 | 17 | 941.616090263 | 942 | `E4 (88, 7, 399, 2)` | 1.3e8 | 63,144 | 1.0 | agrees, 5 s |
| 942 | 961 | 19 | 1499.146157899 | 1500 | `E2 (488, 3)` | 5.5e8 | 162,650 | 3.3 | agrees, 15 s |
| 1500 | 1521 | 21 | 2385.711509860 | 2386 | `E4 (1300, 1, 44, 2)` | 2.2e9 | 415,771 | 13.5 | agrees, 297 s |
| 2029 | 2049 | 20 | 3224.046537716 | 3225 | `E4 (1002, 1, 876, 1)` | 5.5e9 | 763,863 | 58.5 | agrees, 310 s |
| 2149 | 2168 | 19 | 3413.052911492 | 3414 | `E4 (79, 1, 2031, 1)` | 6.6e9 | 857,461 | 70.4 | agrees, 391 s |
| 2195 | 2216 | 21 | 3486.515082654 | 3487 | `E4 (123, 1, 1711, 6)` | 7.0e9 | 894,839 | 79.4 | agrees, 462 s |
| 2224 | 2242 | 18 | 3531.612892932 | 3532 | `E4 (54, 1, 2088, 1)` | 7.3e9 | 918,755 | 91.6 | agrees, 506 s |
| 2294 | 2313 | 19 | 3643.418273864 | 3644 | `E4 (1268, 7, 449, 4)` | 8.0e9 | 977,799 | 92.7 | agrees, 572 s |
| 2386 | 2406 | 20 | 3790.408950299 | 3791 | `E4 (384, 1, 369, 1)` | 9.0e9 | 1,058,233 | 55.4 | agrees, 594 s |

Rung 9 (the six widths added for `L <= 118`), pruned program only:

| `B` | `a3` | `a3 - B` | `u3` | next rung | `a` witness | lookups | matches | pruned, s |
|---:|---:|---:|---:|---:|---|---:|---:|---:|
| 3225 | 3246 | 21 | 5119.593562849 | 5120 | `E4 (2641, 5, 350, 1)` | 2.2e10 | 1,939,716 | 144 |
| 3414 | 3438 | 24 | 5420.442801999 | 5421 | `E4 (2562, 1, 445, 2)` | 2.7e10 | 2,175,053 | 162 |
| 3487 | 3510 | 23 | 5533.892130608 | 5534 | `E4 (291, 1, 2026, 3)` | 2.8e10 | 2,269,609 | 186 |
| 3532 | 3554 | 22 | 5607.358386520 | 5608 | `E4 (1077, 1, 1837, 1)` | 2.9e10 | 2,328,892 | 192 |
| 3644 | 3666 | 22 | 5783.075081756 | 5784 | `E4 (2082, 2, 191, 5)` | 3.2e10 | 2,480,133 | 211 |
| 3791 | 3812 | 21 | 6016.711638711 | 6017 | `E4 (1896, 1, 583, 3)` | 3.6e10 | 2,685,370 | 248 |

Timings are wall-clock on a machine that was running other jobs. The ten-width ladder still had the shard bug of Section 7; the rung-9 runs shared the cores with the exhaustive check.

`a3 - B` stays near `2 log2 B - 2`, as it should if the best tuple is the luckiest of the `~B^2 / 2` tuples with `r_0 = r_1 = 1`. The model inside `beast_a_g3_cert.py plan` assumes `4 log2 B - 10` (34 at `B = 2029`, against the true 20), so its plans overstate the widths a proof needs (at nine steps the plan and the proof killed the same range, `L <= 118`).

**Where the rigour stands.**
- `L <= 116`: every `G_3` width in the certificate has been computed by the exhaustive program. The pruned program is a second computation of the ten new ones.
- `L = 117, 118`: additionally rest on the six rung-9 values, which come from the lemma plus `g3_prune.c` alone. The matching pass of that program is validated by V1, V2 and by 67 agreements with the exhaustive program (57 old widths, 10 new). An exhaustive confirmation is `python3 stage238_g3_prune_lab.py unpruned 3225 3414 3487 3532 3644 3791` (`3.9 * 10^13` tuples; several hours on this machine).
- `g3_second.c` (the third, tree-walking implementation) is `O(B^5)` and stops being usable near `B = 600`; it was not run here.

## 5. The certificates

```text
$ python3 beast_a_g3_cert.py prove 8 10 71          (exit 0, 7 min 9 s)
  [2^71] L=116 killed (67 intervals; {'quick': 59, 'g2x8': 1, 'g3x8 g2x10': 3, 'g3x8 g2x0': 3, 'g2x6': 1})
  [2^71] first survivor L=117: convergent 43 t=0 a_lo=205,632,218,873,398,596,256 a_max=2.207e+20 ratio=1.0733 best=cut 74 g3x8 g2x10
X_0 = 2^71, 8 three-block steps + 10 two-block steps: no L-circuit for L <= 116   [every G_3 and G_2 value exact]
G_3 widths not yet computed: []
largest G_2 width used: 230499  count: 104

$ python3 beast_a_g3_cert.py prove 9 10 71          (exit 0, 17 min 43 s)
  [2^71] L=117 killed (68 intervals; {'quick': 59, 'g2x8': 2, 'g3x9 g2x10': 3, 'g3x9 g2x0': 3, 'g2x6': 1})
  [2^71] L=118 killed (69 intervals; {'quick': 59, 'g2x10': 1, 'g3x9 g2x10': 3, 'g3x9 g2x0': 3, 'g2x8': 1, 'g2x6': 2})
  [2^71] first survivor L=119: convergent 43 t=0 a_lo=205,632,218,873,398,596,256 a_max=2.210e+20 ratio=1.0747 best=cut 74 g3x9 g2x10
X_0 = 2^71, 9 three-block steps + 10 two-block steps: no L-circuit for L <= 118   [every G_3 and G_2 value exact]
G_3 widths used: [74, 75, 76, 80, 81, 82, 83, 84, 88, 89, 120, 122, 128, 131, 134, 135, 142, 143, 196, 206, 212, 215, 220, 231,
                  315, 331, 340, 345, 354, 370, 503, 533, 543, 550, 566, 591, 802, 849, 867, 878, 907, 942, 1276, 1351, 1381,
                  1398, 1443, 1500, 2029, 2149, 2195, 2224, 2294, 2386, 3225, 3414, 3487, 3532, 3644, 3791]
G_3 widths not yet computed: []
largest G_2 width used: 365541  count: 100
```

The certifier itself is unchanged; only `g3_cache.json` grew (57 to 73 widths). The new entries carry `"method": "g3_prune W=32"`, and `"unpruned_agree": true` where the exhaustive program has confirmed them.

**Next rung.** The eighth three-block step bought three values of `L` and the ninth two (`113 -> 116 -> 118`). A tenth needs the six widths `5120, 5421, 5534, 5608, 5784, 6017`: about four times the rung-9 cost for `G_3`. The certifier run itself, dominated by its `G_2` tail, grew 2.5 times from eight steps to nine (7 to 18 minutes, largest `G_2` width 230,499 to 365,541). So the cost of going further is now in `G_2` and in the Python loop over class E2, not in `G_3`. It was not attempted.

## 6. What a four-block step `G_4` would cost (not built)

The lemma is not special to three blocks. For `n` blocks the top exceptional class has `2n - 2` free run lengths, `X` is a signed sum of `2(n - 1)` shifted copies of `3^{-s_i}`, part (i) reads "`e <= R - n` cannot matter", and part (ii) gives a window congruence with `2(n - 1)` values of `kappa`.

- Matching on the last run length alone gives `O(B^{2n-3})`: `O(B^5)` for `G_4`, against `O(B^6)` exhaustive.
- For `G_4` the six window terms split into four that depend on `(k_0, r_0, k_1, r_1)` and two that depend on the third inverse power and its two bit positions. Hashing the `B^3 / 6` values of the second group once and querying the `B^4 / 24` values of the first is a meet-in-the-middle in `O(B^4)` time and `O(B^3)` memory: `G_4` at the price `G_3` had before this stage. At the first ladder rungs (`B = 74 .. 370`) that is `10^6` to `10^9` queries.

Whether a four-block step tightens the arc table enough to matter is not known: it needs the `G_4` analogue of the generic bounds worked out first. Kill criterion for whoever builds it: if `G_4` at the four smallest rungs does not lower `a_max` at the first survivor (`L = 119`, a 7.5% gap in `a`) by more than a tenth `G_3` step does, stop.

## 7. Files

- `g3_prune.c` — `g3_exact.c` with the E4 loop cut at `R <= W + 1`, plus the matching pass (pass B) and a `dump` mode for the recall test. The E3 loop and the E4 inner step are verbatim.
- `stage238_g3_prune_lab.py` — driver (`verify`, `value`, `ladder`, `audit`, `unpruned`).
- `g3_cache.json` — sixteen new widths.
- **A bug found on the way, in the old driver too.** `g3_lab.exact_G3` starts its shards with pipes and reads them one after another. A shard that prints many `FALLBACK` lines fills its 64 KB pipe and blocks until its turn, so the six shards ran mostly in series (observed: one process at 97% CPU, five at 0%). Results were never affected, only the time: `B = 942` exhaustive takes 39 s through `g3_lab` and 15 s with one output file per shard. `g3_lab.py` is left untouched; the new driver runs `g3_exact.c` through its own runner for the `unpruned` mode.
- Lean: nothing new. Lemma (ii) is a statement about floors of four integers and would be a short standalone file next to `CycleChainG3.lean`; it was not written because the computation, not the lemma, is where an error could hide.

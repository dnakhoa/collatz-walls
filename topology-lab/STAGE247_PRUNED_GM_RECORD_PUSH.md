# Stage 247: Window-Pruned `m`-Block Lemma (`gm_prune.c`) & Unconditional Certification `L <= 121` at `X_0 = 2^71`

CORE_AXES: positivity is the size cut `x_0 < 2^B` on a positive odd integer (the window-pruning lemma forces a long 2-adic alignment at run `j = 2m - 2` inside a `B`-bit integer); all-prime integrality is `c = 1` in `m_i 3^{k_i} - 1 = 2^{r_i} x_{i+1}`. Every candidate hit, fallback, and winning witness is settled in exact integers by `stage244_block_lemma_lab.sim_m`.
KILL_GATE_1_STAGE: (a) recall test in `dump` mode must return 100% of `j = 2m - 2` tuples with `R >= RD + 1` and `e >= W` (`0` misses on `m = 4, B = 10..28` and `m = 5, B = 10..20`); (b) pruned results settled in exact integers must agree identically with exhaustive `gm_exact.c` on every tested `(B, m)`, including `G_4(74)`. One mismatch kills the stage.

**The Collatz conjecture is not proved here.** This stage proves and verifies the general `m`-block window-pruning lemma in `gm_prune.c`, caches 20 exact `G_4` values (`74..89`, `120..143`) in [`gm_prune_cache.json`](gm_prune_cache.json), and extends the certified unconditional ZFC bound at Barina's `X_0 = 2^71` from `L <= 120` (Fable's Stage 241 ceiling) to **`L <= 121`** (`exit 0`, `total_errors = 0`, same top `G_2` width `579,818`).

Files: [`gm_prune.c`](gm_prune.c), [`stage247_gm_prune_lab.py`](stage247_gm_prune_lab.py), [`gm_prune_cache.json`](gm_prune_cache.json).

---

## 1. General `m`-Block Window-Pruning Lemma (`3 <= m <= 6`)

A prefix `(k_0, r_0, ..., k_{m-2}, r_{m-2})` of length `j = 2m - 2` with sum `S = s + R < B` (`s = sum k_t`, `R = sum r_t >= m - 1`, `w = B - k_0`) determines a unique odd `x_0 < 2^B` with `k_{m-1} = (B - S) + e`, `a_m = B - R + e`, and
`u_m <= B + (DELTA_HI - 1)(B - R + e) - R - 1 + 1e-8 B`.

Here `m_0 = X mod 2^w` with
`X = sum_{t=0}^{m-2} 2^{T_t} J_{K_t} - sum_{t=0}^{m-2} 2^{T_t + r_t} J_{K_t}` (`J_K = 3^{-K} mod 2^{B+128}`),
and `e = v_2(floor(X / 2^w))`.

1. **Carry range (`by hand`):** Splitting `X / 2^w` into `m - 1` positive and `m - 1` negative terms yields
   `floor(X / 2^w) = sum_{t=0}^{m-2} floor(2^{T_t} J_{K_t}/2^w) - sum_{t=0}^{m-2} floor(2^{T_t+r_t} J_{K_t}/2^w) + kappa`,
   with `kappa in {-(m - 1), -(m - 2), ..., m - 2}` (`2m - 2` exact values: `6` for `m = 4`, `8` for `m = 5`).
2. **Window match:** Therefore `e >= W` implies
   `win_s(p) == acc_win + kappa (mod 2^W)`, where `p = B - s - R >= 1`.
3. **Dynamic `RD` from Pass 1:** Running `pass1` (`j <= 2m - 3`) first yields exact lower bounds `(A_0, U_0)` for `(a_m, u_m)`. A `j = 2m - 2` tuple with even-run sum `R` can beat `(A_0, U_0)` only if
   `e >= min(A_0 - B + R + 1, floor((U_0 - pad + 1 - DELTA_HI B + DELTA_HI R) / (DELTA_HI - 1) - 1e-4))`.
   Setting `RD` to the largest `R` with threshold `< W` splits `j = 2m - 2` into `passA2` (`R <= RD`, tiny) and `passB` (`R >= RD + 1`, `O(B^{2m-3})` hash lookups instead of `O(B^{2m-2})`).

---

## 2. Kill-Gate Verification (`stage247_gm_prune_lab.py verify`, `exit 0`, `10.4s`)

- **V1 (recall test in `dump` mode):** `23` cases (`m = 4, B = 10..28`; `m = 5, B = 10..20`; `W in {4, 6}`), `54,223` `TRUE` tuples, `343,553` `CAND` tuples, **`0` missed**.
- **V2a (exact agreement with exhaustive `gm_exact.c`):** `13/13` cases identical (`m = 4, B = 10, 14, 18, 22, 26, 30, 36, 40`; `m = 5, B = 10, 14, 18, 22, 24`).
- **V2b (`G_4(74)` cross-check):** `a = [74, 84, 85, 89]`, `u_4 = 119.419349`, exact match (`1.32s` pruned with `RD = 11, W = 28, cands = 8,193` vs `5.9s` exhaustive).
- Summary: **`checks = 37`, `total_errors = 0`**.

---

## 3. Cached Exact `G_4` Values (`gm_prune_cache.json`, `W = 28`, all `total_errors = 0`)

| `B` | `a_4` | `u_4` | `ceil(u_4)` | `G_3` `ceil(u_3)` | `RD` | `cands` | Time |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `74` | `89` | `119.4193` | **`120`** | `120` | `11` | `8,193` | `1.32s` |
| `75` | `89` | `120.7416` | `121` | `120` | `12` | `8,573` | `1.46s` |
| `76` | `91` | `122.5690` | `123` | `122` | `13` | `8,978` | `1.45s` |
| `80` | `95` | `129.4134` | `130` | `128` | `13` | `10,701` | `1.89s` |
| `81` | `95` | `131.1385` | `132` | `131` | `12` | `11,161` | `2.05s` |
| `82` | `102` | `135.3142` | `136` | `134` | `10` | `11,656` | `2.11s` |
| `83` | `102` | `135.3142` | `136` | `134` | `11` | `12,141` | `2.34s` |
| `84` | `102` | `135.3142` | `136` | `135` | `12` | `12,650` | `2.56s` |
| `88` | `102` | `142.4247` | `143` | `142` | `13` | `14,784` | `3.18s` |
| `89` | `102` | `144.1025` | `145` | `143` | `13` | `15,354` | `3.50s` |
| `120` | `138` | **`195.4825`** | **`196`** | `196` (`195.8975`) | `10` | `41,502` | `17.17s` |
| `122` | `144` | `201.7338` | `202` | `196` | `4` | `43,809` | `18.20s` |
| `128` | `147` | `207.9004` | `208` | `206` | `7` | `51,268` | `22.27s` |
| `130` | `147` | `209.3971` | `210` | `209` | `9` | `53,915` | `24.70s` |
| `131` | `147` | **`211.7491`** | **`212`** | `212` (`211.7491`) | `10` | `55,286` | `25.43s` |
| `133` | `151` | `214.2813` | `215` | `213` | `8` | `58,097` | `27.01s` |
| `134` | `151` | `216.4201` | `217` | `215` | `9` | `59,541` | `25.54s` |
| `135` | `152` | **`217.6556`** | **`218`** | `220` (`219.7936`) | `9` | `60,988` | `26.61s` |
| `142` | `161` | **`230.4942`** | **`231`** | `231` (`230.4942`) | `7` | `71,760` | `35.33s` |
| `143` | `161` | **`230.6963`** | **`231`** | `231` (`230.4942`) | `8` | `73,387` | `35.53s` |

**Remarkable width compression:** At `B = 120` and `B = 135`, adding a 4th block strictly *lowers* the exit upper bound relative to `G_3` (`195.4825 < 195.8975` and `217.6556 < 219.7936`), and at `B = 131, 142` it matches `G_3` exactly.

---

## 4. Certified Result (`prove 10 10 71 140`, `exit 0`, `total_errors = 0`)

```text
  [2^71] L=120 killed (69 intervals; {'quick': 55, 'g2x12': 1, 'g3x10 g2x4': 1, 'g3x10 g2x10': 1, 'g3x10 g2x2': 1, 'g3x10 g2x0': 3, 'g2x10': 1, 'g2x8': 2, 'g2x6': 4})
  [2^71] L=121 killed (70 intervals; {'quick': 53, 'g2x12': 2, 'g3x10 g2x6': 1, 'g3x10 g2x10': 1, 'g3x10 g2x2': 1, 'g3x10 g2x0': 3, 'g2x10': 1, 'g2x8': 2, 'g2x6': 6})
  [2^71] first survivor L=122: convergent 43 t=0 a_lo=205,632,218,873,398,596,256 a_max=2.212e+20 ratio=1.0755 best=cut 75 g3x10 g2x10
X_0 = 2^71, 10 lemma steps + 10 two-block steps: no L-circuit for L <= 121
m-block steps used (width: m): {74: 4, 80: 4, 88: 4, 120: 4, 131: 4, 135: 4, 143: 4}
width hops (needed -> stored: times): {'78->80': 2, '90->108': 2, '209->212': 12, '218->220': 23, '1801->2029': 1}
largest two-block width: 579818
checks = 0   total_errors = 0   (1044.3s)
```

- **Improvement:** Pushed `L <= 120 -> L <= 121` at `X_0 = 2^71` with **zero increase** in top `G_2` width (`579,818`).
- **Why `L = 122` survives:** `cut 74` already kills `L = 122` with `S[122] = 1.395e+20 < a_lo = 2.056e+20` (via `G_4(74)->120->G_4(120)->196->G_3^8`), promoting the bottleneck to **`cut 75`** (`ratio = 1.0755`).
- **Additional `g2_cache.json` warming:** `139297, 141181, 145615, 220787, 223773, 230801, 349946, 354681, 365820, 513405, 554658, 562165, 579818` are now permanently cached.

## 5. Rigour Boundary
- The window-pruning lemma is proved by hand in Section 1 and verified by recall (`0` missed in `54,223` `TRUE` tuples), exact match against `gm_exact.c` (`13/13` + `G_4(74)`), and exact Python settlement (`sim_m`) of every candidate hit, fallback, and winning witness.
- Uses the unchanged `beast_a_g3_cert.py` / `beast_a_2adic_cert.py` certifier logic with progressive `s_2` trial order and chain-safe `G_m` upgrades. Not yet formalized in Lean 4; no independent second reader yet.
- As previously noted, higher unrefereed `m`-cycle bounds exist externally; this stage advances the repository's own exact certificate framework via `m`-block pruning rather than claiming a global world record.

# Stage 215: `G_3` Record Push & Standalone Lean 4 `CycleChainG3.lean` Formalization

## 1. Summary of Outcomes

- **Lean 4 Formalization ([CycleChainG3.lean](lean/CollatzCore/CollatzCore/CycleChainG3.lean)):**
  - Standalone pure Lean 4 (`Lean 4.36.0`, zero `Mathlib`, zero `sorry`) extending [CycleChainG2.lean](lean/CollatzCore/CollatzCore/CycleChainG2.lean).
  - Compiled directly with `lean topology-lab/lean/CollatzCore/CollatzCore/CycleChainG3.lean` (`exit 0`).
  - All 8 theorems report `#print axioms` = `[propext, Quot.sound]` (zero `sorryAx`).
- **New `G_3` Widths Computed & Independently Verified (`<= 60s` compute budget):**
  - Computed 5 new exact `G_3(B)` widths in [g3_cache.json](g3_cache.json) via [g3_lab.py](g3_lab.py): `B = 88, 89, 142, 143, 231` (`0.6s` total in `g3_exact.c`).
  - Verified all 31 cached widths `<= 250` (including all 5 new widths) against [g3_second.c](g3_second.c) via [g3_second_check.py](g3_second_check.py) (`python3 g3_second_check.py 250 6`): **31 widths compared, 0 mismatches** (`56.7s` across the 5 newly computed widths, with `B = 231` alone taking `50.3s`).
- **Rigorous Certification Boundary & Plan Table:**
  - `python3 beast_a_g3_cert.py prove 3 12 71`: exits `0`, certifying **no `L`-circuit for `L <= 108`** at `X_0 = 2^71` (`[every G_3 and G_2 value exact]`, `largest G_2 width used: 56788`, `count: 79`).
  - `python3 beast_a_g3_cert.py prove 7 10 71`: rigorously kills **`L = 100..113`** (`[every G_3 and G_2 value exact]` through `L = 113`), then halts at `L = 114` with `RuntimeError: G_3(370) is not in the cache` (the 4th step along `88 -> 142 -> 231 -> 370` / `89 -> 143 -> 231 -> 370`).
  - Computing `B = 370` and the full `L >= 114` chains (`1717` for `L = 114`, `2741` for `L = 115, 116`) exceeds the `<= 60s` budget (`O(B^4)` cost in `g3_second.c`, where `B = 231` already took `50.3s`).

---

## 2. Newly Computed & Independently Verified `G_3` Widths

Computed via `python3 g3_lab.py value <B> 6` and cross-checked via `python3 g3_second_check.py 250 6`:

| `B` | `a3` | `a_wit` | `u3` (`g3_exact.c` / `g3_lab.py`) | `u3` (`g3_second.c`) | `ceil(u3)` | `g3_lab.py` sec | `g3_second.c` sec | Status |
|---:|---:|---|---:|---:|---:|---:|---:|---|
| 88 | 100 | `('E2', 61, 4)` | 141.01982876203087 | 141.019828762 | 142 | 0.5s | 0.2s | `ok` |
| 89 | 100 | `('E2', 61, 4)` | 142.16295478200706 | 142.162954782 | 143 | 0.0s | 0.2s | `ok` |
| 142 | 157 | `('E4', 35, 1, 50, 1)` | 230.4942022481136 | 230.494202248 | 231 | 0.0s | 3.2s | `ok` |
| 143 | 157 | `('E4', 36, 2, 49, 1)` | 230.4942022581136 | 230.494202258 | 231 | 0.0s | 2.8s | `ok` |
| 231 | 242 | `('E2', 102, 1)` | 369.44020363962204 | 369.440203640 | 370 | 0.1s | 50.3s | `ok` |

`g3_second_check.py 250 6` summary:
```text
test passed: B = 6..20 agree with direct enumeration
...
widths compared: 31, mismatches: 0
```

---

## 3. Observed `prove` Runs (`X_0 = 2^71`)

### `python3 beast_a_g3_cert.py prove 3 10 71` (exit `0`)
```text
  [2^71] L=100 killed (15 intervals; {'quick': 14, 'g2x10': 1})
  [2^71] L=101 killed (19 intervals; {'quick': 17, 'g2x6': 1, 'g2x12': 1})
  [2^71] L=102 killed (26 intervals; {'quick': 24, 'g2x6': 1, 'g2x12': 1})
  [2^71] L=103 killed (38 intervals; {'quick': 35, 'g2x8': 1, 'g3x3 g2x10': 1, 'g2x6': 1})
  [2^71] L=104 killed (56 intervals; {'quick': 53, 'g2x8': 1, 'g3x3 g2x10': 1, 'g2x6': 1})
  [2^71] L=105 killed (58 intervals; {'quick': 54, 'g2x10': 1, 'g3x3 g2x10': 1, 'g2x8': 1, 'g2x6': 1})
  [2^71] L=106 killed (59 intervals; {'quick': 53, 'g2x10': 1, 'g3x3 g2x10': 1, 'g2x8': 1, 'g2x6': 3})
  [2^71] first survivor L=107: convergent 43 t=0 a_lo=205,632,218,873,398,596,256 a_max=2.183e+20 ratio=1.0615 best=cut 74 g3x3 g2x10
X_0 = 2^71, 3 three-block steps + 10 two-block steps: no L-circuit for L <= 106   [every G_3 and G_2 value exact]
G_3 widths used: [74, 75, 76, 80, 81, 82, 84, 120, 122, 128, 131, 134, 135, 196, 206, 212, 215, 220]
largest G_2 width used: 22600  count: 68
```

### `python3 beast_a_g3_cert.py prove 3 12 71` (exit `0`)
```text
  [2^71] L=100 killed (15 intervals; {'quick': 14, 'g2x10': 1})
  [2^71] L=101 killed (19 intervals; {'quick': 17, 'g2x6': 1, 'g2x12': 1})
  [2^71] L=102 killed (26 intervals; {'quick': 24, 'g2x6': 1, 'g2x12': 1})
  [2^71] L=103 killed (38 intervals; {'quick': 35, 'g2x8': 1, 'g3x3 g2x12': 1, 'g2x6': 1})
  [2^71] L=104 killed (56 intervals; {'quick': 53, 'g2x8': 1, 'g3x3 g2x12': 1, 'g2x6': 1})
  [2^71] L=105 killed (58 intervals; {'quick': 54, 'g2x10': 1, 'g3x3 g2x12': 1, 'g2x8': 1, 'g2x6': 1})
  [2^71] L=106 killed (59 intervals; {'quick': 53, 'g2x10': 1, 'g3x3 g2x12': 1, 'g2x8': 1, 'g2x6': 3})
  [2^71] L=107 killed (59 intervals; {'quick': 53, 'g2x12': 1, 'g3x3 g2x12': 1, 'g2x10': 1, 'g2x8': 1, 'g2x6': 2})
  [2^71] L=108 killed (60 intervals; {'quick': 54, 'g2x12': 1, 'g3x3 g2x12': 1, 'g2x10': 1, 'g2x8': 3})
  [2^71] first survivor L=109: convergent 43 t=0 a_lo=205,632,218,873,398,596,256 a_max=2.183e+20 ratio=1.0618 best=cut 74 g3x3 g2x12
X_0 = 2^71, 3 three-block steps + 12 two-block steps: no L-circuit for L <= 108   [every G_3 and G_2 value exact]
G_3 widths used: [74, 75, 76, 80, 81, 82, 83, 84, 120, 122, 128, 131, 134, 135, 196, 206, 212, 215, 220]
largest G_2 width used: 56788  count: 79
```

### `python3 beast_a_g3_cert.py prove 7 10 71` (kills `L <= 113`, halts at `L = 114`)
```text
  [2^71] L=100..113 killed (every G_3 and G_2 value exact)
  [2^71] L=113 killed (66 intervals; {'quick': 60, 'g3x7 g2x10': 3, 'g3x7 g2x0': 1, 'g2x12': 2})
  ...
  RuntimeError: G_3(370) is not in the cache; run: python3 g3_lab.py value 370
```

---

## 4. `plan` Table for `L = 114, 115, 116` (`X_0 = 2^71`)

Observed from `beast_a_g3_cert.py plan 7 10 71`, `plan 8 9 71`, and `plan 8 10 71` (baseline prior to adding `88, 89, 142, 143, 231`, where the `88`/`89` model predicted `[88, 89, 149, 151, 248, 251, 406, 411, 658, 666, 1059, 1072, 1697, 1717]` and exact computation replaced `88->149->248` / `89->151->251` with `88->142->231->370` and `89->143->231->370`):

| Config `(G3, G2, bits)` | `plan` Killed Range | First Survivor | Missing `G_3` Widths Reported by `plan` | `FIRST_MISSING` Reported by `plan` | Largest `G_2` Width (`count`) |
|---|---|---|---|---|---|
| `7 10 71` | `L <= 114` | `L=115` (`convergent 43 t=0`, `a_lo=205,632,218,873,398,596,256`, `a_max=2.204e+20`, `ratio=1.0717`, `best=cut 74 g3x7 g2x10`) | `[88, 89, 149, 151, 248, 251, 406, 411, 658, 666, 1059, 1072, 1697, 1717]` | `88 89` (after Stage 215 fill of `88, 89, 142, 143, 231`: next missing is `370`) | `145178` (`103`) |
| `8 9 71` | `L <= 115` | `L=116` (`convergent 43 t=0`, `a_lo=205,632,218,873,398,596,256`, `a_max=2.215e+20`, `ratio=1.0773`, `best=cut 74 g3x8 g2x9`) | `[88, 89, 149, 151, 248, 251, 406, 411, 658, 666, 1059, 1072, 1697, 1717, 2029, 2149, 2195, 2224, 2294, 2709, 2741]` | `88 89 2029 2149 2195 2224 2294` | `145891` (`105`) |
| `8 10 71` | `L <= 116` | `L=117` (`convergent 43 t=0`, `a_lo=205,632,218,873,398,596,256`, `a_max=2.215e+20`, `ratio=1.0773`, `best=cut 74 g3x8 g2x10`) | `[88, 89, 149, 151, 248, 251, 406, 411, 658, 666, 1059, 1072, 1697, 1717, 2029, 2149, 2195, 2224, 2294, 2709, 2741]` | `88 89 2029 2149 2195 2224 2294` | `231240` (`110`) |

---

## 5. Lean 4 Formalization (`CycleChainG3.lean`)

Command run:
```text
lean topology-lab/lean/CollatzCore/CollatzCore/CycleChainG3.lean
```
Exit status: `0` (zero `Mathlib`, zero `sorry`).

Formalized theorems and observed `#print axioms` output:
- `Collatz.CycleChainG3.syr_block_step`: `[propext, Quot.sound]`
- `Collatz.CycleChainG3.g2_carry_collapse`: `[propext, Quot.sound]`
- `Collatz.CycleChainG3.syr_two_block_step`: `[propext, Quot.sound]`
- `Collatz.CycleChainG3.g3_carry_collapse`: `[propext, Quot.sound]` — exact 3-block carry-collapse equality `m0 * 3^(k0+k1) + (2^r0 - 1) * 3^k1 + 2^(r0+k1) * (2^r1 - 1) = m2 * 2^(r0+k1+r1+k2)` plus both `2^(r0+k1+r1+k2) ∣ (...)` and `2^(r0+r1+k2) ∣ (...)`.
- `Collatz.CycleChainG3.syr_three_block_step`: `[propext, Quot.sound]` — exact 3-block subtraction-free `(x0, x3)` telescoped equality, `m0`-parameterized equality, and strict multiplicative upper bound on `2^(k0+r0+k1+r1+k2+r2) * x3`.
- `Collatz.CycleChainG3.g3_generic_ksum_bound`: `[propext, Quot.sound]` — generic `G_3` parity-word bound (`1 ≤ r0 → 1 ≤ r1 → k0 + r0 + k1 + r1 + k2 < B → k0 + k1 + k2 + 3 ≤ B`).
- `Collatz.CycleChainG3.g3_x3_succ_bound`: `[propext, Quot.sound]` — explicit `Nat` height-pinch upper bound on `2^(k0+r0+k1+r1+k2+r2) * (x3 + 1)` when `x0 < 2^B`.
- `Collatz.CycleChainG3.three_block_cycle_pinch_nat`: `[propext, Quot.sound]` — proves `3^(k0+k1+k2) < 2^(k0+r0+k1+r1+k2+r2)`, the exact 3-block cycle pinch equality, and the explicit `Nat` upper bound on `x0` for any 3-block cycle (`x3 = x0`, `r0, r1, r2 ≥ 1`).

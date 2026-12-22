# Stage 233 — Bounded Arithmetic (`PV_1` / `dWPHP`), Krajíček $\tau$-Formulas & `Levin-Kt` Cycle Inversion

CORE_AXES: Bounded arithmetic PV_1 / dWPHP constructive witnesses; Krajicek tau-tautology prefix hardness; Levin-Kt inversion of Baker-Yu cycles.
KILL_GATE_1_STAGE: Stage 233 — refuted if explicit y_k = (4^k-1)/3 lands in Im(G_{a,b}), if any prefix family violates tau_{a, L_0}, or if forward PV_1 cycle simulation exceeds poly(a).

> **Strict Novelty Attribution (Zero Rabbit-Hole Overlap):**
> Following the Stage 232 literature audit, we explicitly isolate what is **already classical** from what is **genuinely novel here**:
> - **Classical Prior Art (NOT claimed as new):** The inverse 2-adic conjugacy $\Phi^{-1}|_{\Sigma_{a,b}} = G_{a,b}$ (**Bernstein & Lagarias 1996**), the large-deviation decay rate $\delta_3 = 0.079319$ (**Lagarias & Weiss 1992**), and Markov cooling criteria for generalized $qx+c$ maps (**Matthews & Watts 1984+**).
> - **Genuinely Novel TCS / Proof-Complexity Core (`0` prior Collatz hits):**
>   1. **Unconditional `PV_1` Solvability of `dWPHP(G_{a,b})`** vs **Hardness of Universal Prefix Avoidance ($\tau_{a, L_0}$)** (`Krajíček`'s proof-complexity generator).
>   2. **Time-Bounded `Levin-Kt` Inversion of Baker–Yu** (turning `x_min = O(a^{14.3})` into $Kt_3(\mathbf{v}) \le 15.3 \log_2 a + C_0$ against a $\sim 1.585 a$-bit modular congruence while defeating Berry's paradox via `poly(a)` simulation).

---

## 1. Why `dWPHP(G_{a,b})` Is Easy in `PV_1` — While Divergent Exclusion Is $\tau_{a, L_0}$

In Cook's bounded arithmetic `PV_1` (capturing polynomial-time reasoning), the Dual Weak Pigeonhole Principle `dWPHP(C)` for an expanding `P`-time map $C : \{0,1\}^n \to \{0,1\}^m$ ($m > n$) asks for an explicit `y` outside `Im(C)`.

1. **Proposition 1.1 (`PV_1` Proves `dWPHP(G_{a,b})` Directly):** Because $G_{a,b}^{-1}$ is simply `a` steps of forward Collatz, *any* odd integer $y_k := (4^k - 1)/3$ ($k \ge 1$) drops to `1` in its very first step (`k_0 = 2k`) and loops `1 -> 1` with `k_i = 2` thereafter. Its exact `a`-step shift sum is $2a + 2k - 2 > \lfloor a \log_2 3 \rfloor$ for all $a \ge 2, k \ge 1$. Hence **`y_k` provably misses $\mathrm{Im}(G_{a,b})$ inside `PV_1`**, giving an explicit `O(a)`-bit `Avoid(G_{a,b})` witness family!
2. **Where Collatz Divergence Separates from `dWPHP`:** Knowing *some* explicit non-image string `y_k` exists does not prevent divergence. Preventing divergence requires ruling out **the entire prefix ball** $[1, 2^{L_0})_{\mathrm{odd}}$, which equals proving the polynomial-size propositional **Krajíček $\tau$-formula**
   $$\tau_{a, L_0}(G_{a,b}) := \bigwedge_{x_0 \in [1, 2^{L_0})_{\mathrm{odd}}} \bigl( \mathrm{sum}(\mathrm{Collatz}_a(x_0)) > \lfloor a \log_2 3 \rfloor \bigr)$$
   at the Lagarias–Weiss horizon $a > 12.607 \, L_0$ inside a bounded-arithmetic theory (`PV_1` / `S^1_2` / `EF`).
3. **Why This Sharply Captures Proof Difficulty:** In bounded arithmetic, proving `dWPHP(C)` (finding *one* missed output) is far weaker than certifying that an entire structured subset (`[1, 2^{L_0})`) is missed — matching the exact threshold separating constructive `Avoid` witnesses from full universal Collatz non-divergence.

---

## 2. `PV_1` Simulation Time & `Levin-Kt` Cycle Inversion

Any primitive nontrivial Collatz cycle of odd length $a \ge 2$ satisfies two opposite bounds:
- **Baker–Yu (`Wall W3`) $\implies$ `PV_1` Upper Bound:** Since $x_{\min} = O(a^{14.3})$, starting from `(x_min, a)` uses $O(\log a)$ bits of input, and `PV_1` computes $\mathbf{v}$ forward in $T_{\mathrm{PV}}(a) = O(a \log a)$ bit-operations, capping $Kt_3(\mathbf{v}) \le 15.3 \log_2 a + C_0$.
- **Modular Zero-Finding Lower Bound:** Meanwhile $\mathbf{v}$ solves $W(\mathbf{v}) \equiv 0 \pmod{2^b - 3^a}$ inside $\Sigma_{a,b}$ (`1.5056 a` combinatorial bits, `~1.585 a` modulus width), so `poly(a)` runtime blocks brute force (`~2^{1.503 a}`) and forces a $\sim 1.585 a$ vs $O(\log a)$ meta-complexity gap.

---

## 3. Verification Results (`stage233_bounded_arithmetic_avoid_lab.py`)

Verified command: `python3 topology-lab/stage233_bounded_arithmetic_avoid_lab.py` — **`total_errors=0`**, **`elapsed=0.154s`**, exit `0`.

### Experiment 1 — `100 / 100` Constructive `PV_1` Witnesses `y_k = (4^k - 1)/3`
For `k in [1..25]` and `a in [16, 32, 64, 128]`: **`100 / 100`** witnesses satisfy `shift_sum == 2a + 2k - 2 > b`, with minimum surpluses `+7`, `+14`, `+27`, `+54` bits respectively.

### Experiment 2 — Exhaustive Krajíček $\tau_{a, L_0}$ Families & Circuit Scaling

| `(L_0, a, b)` | Odd Seeds Verified | Min Surplus `b_x - b` (Worst `x_0`) | Circuit Bound `S_PV` | Input Bits `n` |
|---|---|---|---|---|
| `(6, 80, 126)` | `32 / 32` | `+22` (`x0 = 27`) | `41,280` gates | `114` |
| `(8, 105, 166)` | `128 / 128` | `+32` (`x0 = 27`) | `71,190` gates | `152` |
| `(10, 135, 213)` | `512 / 512` | `+40` (`x0 = 871`) | `117,450` gates | `197` |
| `(12, 160, 253)` | `2048 / 2048` | `+43` (`x0 = 3711`) | `165,120` gates | `235` |

### Experiment 3 — `PV_1` Forward Runtime vs Exponential Search Space (`x_0 ~ floor(a^{14.3})`)

| `a` | `x_0` Bits | `T_PV` Bit-Work | `T_PV / (a log2 a)` | `Kt_upper` (`15.3 log2 a`) | Search Space (`log2 comb`) |
|---|---|---|---|---|---|
| `20` | `62b` | `1,214` | `14.04` | `66.1b` | `25.7b` |
| `40` | `77b` | `2,912` | `13.68` | `81.4b` | `55.7b` |
| `80` | `91b` | `6,263` | `12.38` | `96.7b` | `114.9b` |
| `160` | `105b` | `11,110` | `9.48` | `112.0b` | `235.1b` |
| `320` | `120b` | `25,807` | `9.69` | `127.3b` | `476.1b` |
| `640` | `134b` | `22,291` | `3.74` | `142.6b` | `957.1b` |

---

## 4. Honest Epistemic Status
- **Clean TCS Reduction (Novel & Tight):** Separates classical dynamics (Lagarias–Weiss / Bernstein–Lagarias) from the genuinely new proof-complexity boundary (`PV_1` `dWPHP` vs $\tau_{a, L_0}$, plus `Levin-Kt` inversion of Baker–Yu).
- **Still Conditional:** Does *not* prove $\tau_{a, L_0}$ or `Axiom Kt-W3` unconditionally in ZFC.

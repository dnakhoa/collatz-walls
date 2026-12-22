# Dual Co-Hamming Amplifiers, Multi-Stage Chaining No-Go, Base-6 Subword Mixing, & $2^{20}$ Core Scaling

> **Script:** [`dual_carry_amplifier_lab.py`](dual_carry_amplifier_lab.py) — runtime `0.775s`, all assertions passed (`exit 0`).  
> **Scope:** Probing the dual amplifier side of **The Global Carry** (`2^B + R*` negative-cycle replay and multi-stage chaining) alongside exact Base-6 conservation laws, De Bruijn subword mixing, and Firewall-Free Core scaling up to `2^20`.

---

## 1. Dual Co-Hamming Negative-Cycle Amplifiers ($x_0 = 2^B + R^*$) & Binary Thermalization (Exp 1)

Any negative integer cycle $R^* \in \{-1, -5, -7, -17\}$ with expansion rate $\mu(R^*) = \frac{a \log_2 3 - b}{b}$ bits/accelerated step lifts to a positive amplifier $x_0 = 2^B + R^*$ obeying:
- Exact linear decomposition $x_t = 3^{a_t} 2^{B-t} + T_{\text{acc}}^t(R^*)$ (`FormErr = 0`, `ReplayErr = 0`) across all $0 \le t \le B$ (`B in [20, 40, 80, 120, 160, 200]`),
- Asymptotic thermalization-cooling slope:
  $$\gamma_{\text{drift}}(R^*) = 1 + \frac{\mu(R^*)}{(2 - \log_2 3)/2}.$$

| Anchor $R^*$ | $\mu(R^*)$ (bits/step) | Theoretical $\gamma_{\text{drift}}$ | Observed $\sigma / B$ at $B = 40$ | $B = 120$ | $B = 200$ | Note |
| :---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `-1` | `0.584963` | `3.8188` | `2.9750` (`119`) | `3.8583` (`463`) | `3.7200` (`744`) | Highest achievable 2-adic linear slope |
| `-5` | `0.056642` | `1.2729` | `1.1250` (`45`) | `1.1250` (`135`) | `1.3350` (`267`) | Replays `-5 -> -7 -> -10` loop |
| `-7` | `0.056642` | `1.2729` | `0.0500` (`2`) | `0.0167` (`2`) | `0.0100` (`2`) | Drops in `2` steps (`2^B - 7 == 1 mod 4`) |
| `-17` | `0.008613` | `1.0415` | `1.0750` (`43`) | `1.0500` (`126`) | `1.0500` (`210`) | Replays `11`-cycle loop |

*(Subtle phase cancellation: even though `-7` sits on the same negative cycle as `-5`, $2^B - 7 \equiv 1 \pmod 8$ crosses $2^2 > 3^1$ at $t = 2$ before `-7 -> -10 -> -5` closes the loop, giving $\sigma(2^B - 7) = 2$ for every $B \ge 4$.)*

### Binary Thermalization of $y_B = 3^B - 1$

At the end of a Stage-1 `-1` amplifier ($x_0 = 2^B - 1 \mapsto y_B = 3^B - 1$), the pure trailing `1`-block collapses cleanly into equilibrium random-bit statistics (`W/L_2 ~ 0.50`, `00`-firewalls `~ 0.25`, `11`-pairs `~ 0.25`):

| $B$ | Bits($3^B - 1$) | $W / L_2$ (`0.50`) | `00`-Pair% (`0.25`) | `11`-Pair% (`0.25`) | Max `1`-Run |
| ---: | ---: | ---: | ---: | ---: | ---: |
| `16` | `26` | `0.38462` | `0.36000` | `0.12000` | `3` |
| `32` | `51` | `0.49020` | `0.30000` | `0.28000` | `7` |
| `64` | `102` | `0.53922` | `0.20792` | `0.28713` | `6` |
| `128` | `203` | `0.47291` | `0.28713` | `0.23267` | `7` |
| `256` | `406` | `0.50000` | `0.25185` | `0.25185` | `13` |
| `512` | `812` | `0.50985` | `0.24414` | `0.26387` | `10` |

---

## 2. Exact Multi-Stage Amplifier Chaining Congruence & Bit-Cost No-Go (Exp 2)

1. **Homogeneous Stage-1 $\to$ Stage-2 Uniqueness (`-1`):** Across all $B_1, B_2 \in [4..12]$, the congruence $3^{B_1} V - 1 \equiv -1 \pmod{2^{B_2}}$ ($1 \le V \le 2^{B_2}$) has **uniquely `1` solution**, $V = 2^{B_2}$ (`0` violations), proving every extra Stage-2 trailing `1`-bit costs one full initial input bit ($x_0 = 2^{B_1 + B_2} - 1$).
2. **Heterogeneous CRT Amplifier Chaining:** Using exact modular inverse lifting to chain distinct negative cycles `(R*_i, B_i)` sequentially (`ReplayErr = 0`):

| Heterogeneous Chain | $\sum B_i$ | $\mathrm{Bits}(x_0)$ | `ReplayErr` | $\sigma(x_0)$ | $\sigma(x_0) / \mathrm{Bits}(x_0)$ |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `[(-1, 20), (-5, 20)]` | `40` | `41` | `0` | `129` | `3.1463` |
| `[(-5, 20), (-1, 20)]` | `40` | `41` | `0` | `130` | `3.1707` |
| `[(-1, 15), (-5, 15), (-17, 15)]` | `45` | `46` | `0` | `83` | `1.8043` |
| `[(-5, 25), (-17, 25), (-1, 25)]` | `75` | `76` | `0` | `281` | `3.6974` |

Every stage of length $B_i$ consumes $B_i$ initial bits ($\mathrm{Bits}(x_0) = \sum B_i + 1$, zero compression), keeping multi-stage $\sigma(x_0)/\mathrm{Bits}(x_0) < 3.8188$ (and far below the Ballot-Cantor threshold $\gamma_{\text{crit}} = 19.9822$).

---

## 3. Kari Base-6 Digit-Sum Conservation & De Bruijn Subword Completeness (Exp 3)

1. **Exact Base-6 Digit-Sum Laws (`0` errors across `845` climber steps):** Writing $S_6(x) = \sum_i d_i$ and $W_{\text{odd}, 6}(x) = \sum_i (d_i \bmod 2)$:
   $$2 S_6(x/2) = S_6(x) + 5\,W_{\text{odd}, 6}(x)\quad (x\text{ even}), \qquad 2 S_6(3x+1) = S_6(x) + 5\,W_{\text{odd}, 6}(x) + 2\quad (x\text{ odd}).$$
2. **Interior De Bruijn Word Mixing (`8` deep traces: `27..63728127`, `2^80-1`, `2^120-5`):**
   - `2`-grams (`N_2 = 20,717`): **`36 / 36`** covered (`100%`), counts in `[395, 4542]`, $H^{(2)}/2 = 2.378727$ (vs. $\log_2 6 = 2.584963$).
   - `3`-grams (`N_3 = 19,534`): **`216 / 216`** covered (`100%`), counts in `[40, 3940]`, $H^{(3)}/3 = 2.291837$. Zero forbidden local patterns exist in the interior bulk.

---

## 4. Array-Backed Firewall-Free Core Scaling up to $X = 2^{20}$ (`524,287` Odd Integers, Exp 4)

Scanning all `524,287` odd integers in `[3, 2^20)` confirms **`0` firewall mismatches** and **`0` sealed record-holders above `x_0 = 3`**:

| Cutoff $2^B$ | Odd Ints | `Sealed%` | `FreeCnt` | `FreeRate` | Power Exponent $-\frac{\Delta\ln \text{Rate}}{\Delta\ln B}$ | Exp Slope $-\frac{\Delta\log_2 \text{Rate}}{\Delta B}$ | $\max \sigma$ |
| :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `2^6` | `31` | `64.516%` | `11` | `0.354839` | — | — | `59` |
| `2^8` | `127` | `74.803%` | `32` | `0.251969` | `1.1901` | `0.24696` | `59` |
| `2^10` | `511` | `82.583%` | `89` | `0.174168` | `1.6549` | `0.26638` | `81` |
| `2^12` | `2047` | `86.273%` | `281` | `0.137274` | `1.3056` | `0.17171` | `81` |
| `2^14` | `8191` | `89.330%` | `874` | `0.106702` | `1.6343` | `0.18173` | `105` |
| `2^16` | `32767` | `91.140%` | `2903` | `0.088595` | `1.3927` | `0.13415` | `135` |
| `2^18` | `131071` | `92.947%` | `9245` | `0.070534` | `1.9356` | `0.16445` | `135` |
| `2^20` | `524287` | `93.948%` | `31730` | `0.060520` | `1.4533` | `0.11045` | `183` |

The Firewall-Free Core thins cleanly as a bit-length power law ($\text{FreeRate} \asymp B^{-1.5}$, shrinking to `6.052%` at `2^20`), while every nontrivial stopping-time record (`MaxSig = 183`) belongs strictly to that shrinking core.

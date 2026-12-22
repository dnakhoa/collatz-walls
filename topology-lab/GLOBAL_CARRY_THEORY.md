# Attacking "The Global Carry" of Beast B: Exact Hamming-Weight Ceilings, Carry Conservation Physics, Kari's Zero-Carry Base-6 CA, & Internal Firewalls

> **Script:** [`global_carry_lab.py`](global_carry_lab.py) (runtime `1.501s`, exit `0`) + 1536-bit C extension [`core_hamming_cert.c`](core_hamming_cert.c) (`cc -O3`, exit `0`).  
> **Scope:** Direct structural attack on **The Global Carry** — the coupling mechanism separating local 2-adic/3-adic randomness from pointwise boundedness of positive integers under **Beast B**.

---

## 1. Exact Global Carry-Firewall Induction Theorem for Finite Hamming Weight $w \le 8$ (Exp 1 + C Cert)

**Carry-Firewall Lemma:** Suppose an odd integer $R \ge 1$ has accelerated stopping time $t = \sigma(R) = \sigma_{\text{coeff}}(R)$ (or $R = 1$ with effective cutoff $t = 2$, where $a_2 = 1$ and $3^1 < 2^2$). Then for **every** integer $U \ge 1$ and **every** bit shift $A \ge t$:

$$x_0 = 2^A U + R \implies \sigma(x_0) = \sigma_{\text{coeff}}(x_0) = t,$$

because $x_j \equiv R_j \pmod{2^{t-j}}$ keeps identical parity up to $t-1$, and at step $t$:

$$x_t - x_0 = 2^{A-t}(3^{a_t} - 2^t) U + (R_t - R) < 0.$$

By induction on binary Hamming weight $W(x_0) = w$, **every odd integer in $\mathbb{N}^+$ of Hamming weight $w$** either drops early via an internal firewall ($\sigma(x_0) \le \Sigma(w-1)$) or belongs to the finite tree `Core(w)` spanned by appending $A \in (\max\_bit(R),\, \sigma(R))$ to $R \in \mathrm{Core}(w-1)$. Checking `CoeffMismatches == 0` across every node of `Core(w)` in Python (`w = 1..7`) and 1536-bit C (`w = 1..8`, exact match on `1..7`) proves **unconditional universal stopping-time upper bounds across ALL infinitely many odd integers of weight $w \le 8$**:

| Hamming weight $w$ | $\|\mathrm{Core}(w)\|$ | Universal ceiling $\Sigma(w) = \sup_{W(x_0)=w}\sigma(x_0)$ | Exact extremal witness $x^*$ | Bits of $x^*$ | `CoeffMismatches` |
| :---: | ---: | ---: | :--- | ---: | ---: |
| `1` | `1` | `2` | `2^0` (`1`) | `1` | `0` |
| `2` | `1` | `4` | `2^0+2^1` (`3`) | `2` | `0` |
| `3` | `2` | `7` | `2^0+2^1+2^2` (`7`) | `3` | `0` |
| `4` | `5` | `59` | `2^0+2^1+2^3+2^4` (`27`) | `5` | `0` |
| `5` | `103` | `137` | `2^0+2^1+2^3+2^4+2^39` (`549,755,813,915`) | `40` | `0` |
| `6` | `1,786` | `214` | `2^0+2^1+2^3+2^4+2^45+2^49` (`598,134,325,510,171`) | `50` | `0` |
| `7` | `31,207` | `365` | `2^0+2^1+2^2+2^6+2^39+2^47+2^98` | `99` | `0` |
| `8` | `585,311` | `552` | `2^0+2^1+2^2+2^6+2^39+2^47+2^98+2^339` | `340` | `0` |

*Corollary:* **No integer of binary Hamming weight $W(x_0) \le 8$ can ever be the minimum element of a divergent Collatz orbit.** (`|Core(9)|` expands to `11,713,071` seeds.) Across `6,000` adversarial `200`-bit random test integers (`1,000` per weight `w = 2..7`, half low-clustered), `0` exceeded $\Sigma(w)$ (`max observed: 2, 4, 4, 8, 7, 27`).

---

## 2. Exact Binary Carry Conservation Law & 4-State Carry-Wave Physics (Exp 2)

Writing the odd step $(3x + 1)/2 = x + \lfloor x/2 \rfloor + 1$ bit-by-bit as $b_i + b_{i+1} + c_i = b'_i + 2 c_{i+1}$ with $c_0 = 1$ and summing over bit positions yields the exact **Binary Carry Conservation Law** (verified with `ConsErr = 0` across all `845` steps of reference climbers up to `63728127` and all `Top-25` climbers $\le 2^{16}$):

$$W(x_{t+1}) = \begin{cases} 2\,W(x_t) - C(x_t) & \text{if } x_t \text{ odd},\\ W(x_t) & \text{if } x_t \text{ even}, \end{cases} \qquad C(x_t) := \sum_{i \ge 1} c_i.$$

### Exact 4-State Random Carry Markov Chain vs. Climbers

For i.i.d. `Bernoulli(1/2)` digits $(b_i)$, the 4-state Markov chain $(b_i, c_i)$ converges to exact stationary vector $\pi = [\tfrac{1}{3}, \tfrac{1}{6}, \tfrac{1}{6}, \tfrac{1}{3}]$, giving:
- $P(c = 1) = 0.500000$, $\mathbb{E}[C/W] = 1.000000$, and exact expected carry-wave length $\mathbb{E}[\text{run}] = 6.000000$ bits.

On real extremal climbing trajectories (`x_0 -> stopping time`):

| Climber $x_0$ | $\sigma(x_0)$ | `ConsErr` | Mean $(W/B)$ | Mean $(C/W)$ | Max Carry Run | $\mathrm{corr}(W/B, C/W)$ | $\mathrm{corr}(C/W, \text{NextEven})$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `27` | `59` | `0` | `0.62013` | `0.94640` | `11` | `+0.61165` | `-0.11682` |
| `703` | `81` | `0` | `0.58272` | `0.98205` | `15` | `+0.61990` | `+0.07565` |
| `35655` | `135` | `0` | `0.55099` | `0.97494` | `21` | `+0.56246` | `+0.00437` |
| `77031` | `89` | `0` | `0.54550` | `0.96184` | `17` | `+0.59801` | `-0.10173` |
| `837799` | `105` | `0` | `0.57543` | `0.97585` | `19` | `+0.54228` | `+0.17357` |
| `63728127` | `376` | `0` | `0.52387` | `0.98085` | `28` | `+0.60944` | `-0.08090` |
| `Top-25 <= 2^16` | `1510 odd` | `0` | `0.56962` | `0.97800` | `21` | `+0.54806` | `+0.04095` |

- **Self-regulating carry feedback:** Climbers sit above `50%` bit density (`Mean(W/B) = 0.524 - 0.620`), yet higher `W/B` immediately triggers stronger carry annihilation ($\mathrm{corr}(W/B, C/W) \in [+0.542, +0.620]$), draining nearly `98%` of created bits (`Mean(C/W) ~ 0.98`) in waves reaching `28` bits (`63728127`).

---

## 3. Kari (2012) Zero-Carry Base-6 Cellular Automaton & Bulk Entropy (Exp 3)

In base $6 = 2 \times 3$, multiplying by $3$ and dividing by $2$ execute via strictly local radius-`1` rules with **zero carries**. Cross-checking Kari's local CA step across all `845` steps of the 6 reference climbers gives **`CA Errors = 0`**, revealing the true physical structure of the carry barrier:

- **Bottom boundary ($d[0]$):** Strictly excluded from `{0, 3}` for all $t \ge 1$; observed counts `(0..5)` = `[0, 163, 239, 0, 76, 367]`.
- **Interior bulk (`N = 6,956` interior digits):** Frequencies `[0.1715, 0.1695, 0.1636, 0.1521, 0.1737, 0.1696]` yield Shannon entropy $H_6 = 2.583593$ bits/digit (`99.947%` of uniform maximum $\log_2 6 = 2.584963$).
- **Top length boundary ($\Delta L_t$):** Odd steps average `+0.22368` (theory $+\log_6(3/2) = +0.22629$); even steps average `-0.38339` (theory $-\log_6(2) = -0.38685$).

Because carries vanish identically in base 6, **The Global Carry problem is equivalent to proving that information generated at the top base-6 boundary cannot remain phase-locked with the bottom parity digit $d[0]$ through an interior bulk running at `99.95%` Shannon entropy.**

---

## 4. Internal Carry-Firewall Anatomy of $\mathbb{N}^+$ (`[3, 200001]`, Exp 4)

Scanning all `100,000` odd integers $x_0 \in [3, 200001]$ confirms with **`0` exceptions** that whenever ANY proper low-bit prefix $R_m < x_0$ satisfies $a_m \ge \sigma(R_m)$, the full integer stops identically at $\sigma(x_0) = \sigma(R_m)$:

| Range | Odd Integers | Firewall-Sealed `%` | Firewall-Free Count | Firewall-Free Rate | Sealed Mean $\sigma$ | Free Mean $\sigma$ | Free Max $\sigma$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `<= 2^8` | `127` | `74.803%` | `32` | `0.251969` | `2.9158` | `22.4062` | `59` |
| `<= 2^10` | `511` | `82.583%` | `89` | `0.174168` | `3.2867` | `19.8652` | `81` |
| `<= 2^12` | `2047` | `86.273%` | `281` | `0.137274` | `3.5034` | `21.4235` | `81` |
| `<= 2^14` | `8191` | `89.330%` | `874` | `0.106702` | `3.7682` | `24.0812` | `105` |
| `<= 2^16` | `32767` | `91.140%` | `2903` | `0.088595` | `3.9485` | `26.5636` | `135` |
| `<= 2^17` | `65535` | `92.345%` | `5017` | `0.076555` | `4.0934` | `28.4303` | `135` |
| `<= 200001` | `100000` | `92.757%` | `7243` | `0.072430` | `4.1422` | `29.2736` | `135` |

Over **`92.75%`** of odd integers up to `200,001` are algebraically sealed by an internal low-bit firewall (`SealedMean = 4.1422` steps), while all record climbs live exclusively inside the decaying **`7.243%` Firewall-Free Core**.

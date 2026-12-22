# Stage 200: The Exact First-Dip Surplus Identity ($D x_0 + 2^{S+1} m = c W_{j^*}$) & NAF Weight-3 Horizon

**Collatz conjecture status: NOT proved here.**  
**Companion Script:** [`surplus_identity_lab.py`](surplus_identity_lab.py) (Runtime: `0.424s`, `exit 0`, zero invariant errors)

---

## 1. Exact First-Dip Surplus Identity & Cycle-Forcing Law

For any odd multiplier $q \ge 3$, shift $c$, and first-dip ballot word $\mathbf{v} = (v_1, \dots, v_{j^*})$ ($2^{S_i} < q^i$ for $1 \le i < j^*$, $D = 2^S - q^{j^*} > 0$), setting $x_{j^*} - x_0 = 2m$ ($m \ge 0$) in $2^S x_{j^*} = q^{j^*} x_0 + c W_{j^*}(\mathbf{v})$ yields:
$$D \cdot x_0 + 2^{S+1} \cdot m = c \cdot W_{j^*}(\mathbf{v}), \qquad 0 \le m \le \left\lfloor \frac{c \cdot W_{j^*}(\mathbf{v})}{2^{S+1}} \right\rfloor.$$
Because $W_{j^*}(\mathbf{v}) \le W_{\max}^{\text{ballot}}(j^*; q) = \sum_{i=1}^{j^*} q^{j^*-i} 2^{\lfloor (i-1)\log_2 q \rfloor} \le j^* \cdot q^{j^*-1}$ and $2^S > q^{j^*}$, the non-negative surplus integer $m$ is unconditionally bounded by $m \le \lfloor j^* / (2q) \rfloor$ (so **$m \le \lfloor j^*/6 \rfloor$ for $3x + 1$**). Whenever $W_{\max}^{\text{ballot}}(j^*; q) < 2^{S+1}$, **$m = 0$ is forced identically**: any first-dip survivor at $j^*$ must be an exact cycle ($x_{j^*} = x_0$).

---

## 2. Verified Experimental Results

### 2.1 Experiment 1 — Exact Ballot Maximum $W_{\max}^{\text{ballot}}(j^*; q)$ (`j* = 1..30`)
- Verified $W_{\max}^{\text{ballot}}(j^*, 3)$ matches the exhaustive tight ballot DFS maximum across `j* = 1..11` (**`Mismatches = 0`**).
- **`m_max(3) = 0` (Exact Cycle Forced, $x_{j^*} = x_0$)** holds for **`j* in {1..9, 11, 12, 14}`**, with last zero threshold **`j_cyc(3) = 14`** (at `j* = 14, S = 23`, `W_max / 2^{S+1} = 0.997763`). Even at `j* = 10` (`1.135353`) and `j* = 13` (`1.247017`), `m_max(3) = 1`, and up to `j* = 25`, `m_max(3) <= 2`.
- For `q = 5`, `m_max(5) = 0` holds continuously for `j* = 1..17` and last holds at **`j_cyc(5) = 25`** (`W_max / 2^{S+1} = 0.930197`).

### 2.2 Experiment 2 — Exact Surplus Census on Sibling First-Dip Survivors (`3x + 5` & `5x + 1`)
- Verified `D * x0 + 2^{S+1} * m == c * W_{j*}` with **`SurplusEqErr = 0`** on all `10` survivors of `3x + 5` (`odd [3, 100001]`, cap `100`) and both (`2`) survivors of `5x + 1` (`odd [3, 20001]`, cap `100`):
  - `3x + 5` exact cycles (`m = 0`): `x0=5` (`j*=1, D=1`), `x0=19` (`j*=3, D=5`), `x0=23` (`j*=3, D=5`).
  - `3x + 5` non-cyclic survivors (`m >= 1`): `x0=3 -> 19` (`j*=22, m=8`), `x0=7 -> 19` (`j*=15, m=6`), `x0=11 -> 19` (`j*=10, m=4`), `x0=71 -> 73` (`j*=5, m=1`), `x0=99 -> 109` (`j*=17, m=5`).
  - `5x + 1` exact cycles (`m = 0`): `x0=13` (`j*=3, S=7, D=3`) and `x0=17` (`j*=3, S=7, D=3`).

### 2.3 Experiment 3 — Exact Surplus Congruence Verification (`j* = 1..13`, `12,465` Ballot Words)
| $j^*$ | $S$ | $D = 2^S - 3^{j^*}$ | Words | $\max m$ | `CongHits` | `SolveDiscrep` | Min Nonzero Dist ($\bmod D$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `2` | `1` | `1` | `0` | `1` | `0` | `0 (hit x0=1)` |
| `2` | `4` | `7` | `1` | `0` | `0` | `0` | `2` |
| `3` | `5` | `5` | `2` | `0` | `0` | `0` | `1` |
| `4` | `7` | `47` | `3` | `0` | `0` | `0` | `9` |
| `5` | `8` | `13` | `7` | `0` | `0` | `0` | `1` |
| `6` | `10` | `295` | `12` | `0` | `0` | `0` | `4` |
| `7` | `12` | `1909` | `30` | `0` | `0` | `0` | `51` |
| `8` | `13` | `1631` | `85` | `0` | `0` | `0` | `1` |
| `9` | `15` | `13085` | `173` | `0` | `0` | `0` | `8` |
| `10` | `16` | `6487` | `476` | `1` | `0` | `0` | `2` |
| `11` | `18` | `84997` | `961` | `0` | `0` | `0` | `115` |
| `12` | `20` | `517135` | `2652` | `0` | `0` | `0` | `243` |
| `13` | `21` | `502829` | `8045` | `1` | `0` | `0` | `5` |

### 2.4 Experiment 4 — NAF Weight-3 Soliton First-Dip Horizon (`N = 1,500`, `6 <= a <= 30`)
Generating all $1{,}500$ canonical NAF weight-3 odd integers $x_0 = 2^a + s_1 2^b + s_0$ ($s_1, s_0 \in \{-1, +1\}$, $2 \le b \le a - 2$, $6 \le a \le 30$) up to `400` odd steps / `600` bits:
- **`3x + 1`**: **`1500 / 1500` (`100%`)** hit their first dip (`Mean j* = 13.41`, **`Max j* = 110`** at `x0 = 10485759 = 2^{23} + 2^{21} - 1`, `Max(j*/a) = 5.667`), **`Survivors = 0`**.
- **`5x + 1`**: **`1101 / 1500` (`73.4%`)** dipped within 400 steps / 600 bits (`Mean j* = 5.48`, `Max j* = 155` at `x0 = 4193791 = 2^{22} - 2^9 - 1`, `Max(j*/a) = 7.045`), **`Survivors = 0`**, while `399 / 1500` escaped past the horizon.

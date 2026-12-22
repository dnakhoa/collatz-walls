# Stage 201: NAF Weight-3 Soliton Scattering Phase Diagram & Surplus–Rhin Audit

**Collatz conjecture status: NOT proved here.**  
**Companion Script:** [`naf_soliton_scattering_lab.py`](naf_soliton_scattering_lab.py) (Runtime: `0.008s`, `exit 0`, zero assertion errors)  
**Secondary Option Check:** `Surplus-Rhin Verifier` (`research` subagent audit)

Stage 201 decomposes **all canonical NAF weight-3 odd integers** $x_0 = 2^a + s_1 2^b + s_0$ ($s_1, s_0 \in \{-1, +1\}$, $b \ge 2$, $a \ge b + 2$) into three scattering sectors under $3x + 1$, showing why unsigned binary Hamming weight (`Core(w)`) failed on $2^b - 1$ while NAF cleanly decouples Sectors A and B1 and reduces Sector B2 to crashing $+2^a$ into one of the three negative cycles of $3x - 1$.

---

## 1. Sector A & Sector B1: Exact Decoupling Theorem (`0` Errors Across `1,448` Tests)

- **Sector A ($2^a \pm 2^b + 1$, `s0 = +1`):** Since $x_0 \equiv 1 \pmod 4$ for all $b \ge 2, a \ge b + 2$, $v_1 \ge 2 \implies j^*(x_0) = 1$ identically (`1,064` ints checked across `b = 2..20, a <= 40`: **`0` errors**).
- **Sector B1 ($2^a + 2^b - 1$, `s1 = +1, s0 = -1`):** After $b - 1$ unit steps ($v = 1$), step $b$ reaches:
  $$x_b = 3^b \cdot 2^{a - S_b} + R_+(b), \qquad r_b = v_2(3^b - 1),\quad S_b = b + r_b,\quad R_+(b) = \frac{3^b - 1}{2^{r_b}}.$$
  Whenever $a \ge a_0^+(b) := S_\infty^+(b) + 1$, where $(j_\infty^+(b), S_\infty^+(b))$ is the first dip time of $+R_+(b)$ traced from $(j = b, S = b + r_b)$, the upper soliton $+2^a$ stays strictly insulated beyond every 2-adic valuation of $+R_+(b)$:
  $$j^*(2^a + 2^b - 1) = j_\infty^+(b), \qquad x_{j_\infty^+} < x_0 \qquad \forall\, a \ge S_\infty^+(b) + 1.$$
  Verified with **`0` errors across all `b = 2..25`** (`384` integers tested over $a \in [a_0^+(b), a_0^+(b) + 15]$):

| $b$ | $r_b$ | $R_+(b)$ | $j_\infty^+(b)$ | $a_0^+(b) = S_\infty^+ + 1$ | Checked $a$ | Errors |
|---:|---:|---:|---:|---:|:---|---:|
| `2` | `3` | `1` | `2` | `6` | `[6..21]` | `0` |
| `3` | `1` | `13` | `4` | `8` | `[8..23]` | `0` |
| `4` | `4` | `5` | `4` | `9` | `[9..24]` | `0` |
| `5` | `1` | `121` | `35` | `57` | `[57..72]` | `0` |
| `8` | `5` | `205` | `8` | `14` | `[14..29]` | `0` |
| `12` | `4` | `33215` | `32` | `52` | `[52..67]` | `0` |
| `16` | `6` | `672605` | `30` | `49` | `[49..64]` | `0` |
| `20` | `4` | `217924025` | `34` | `55` | `[55..70]` | `0` |
| `25` | `1` | `423644304721` | `92` | `151` | `[151..166]` | `0` |

*Structural takeaway:* Proving finite dip (`j* < \infty`) for ALL sufficiently wide Sector B1 integers (`a >= S_\infty^+(b) + 1`) reduces purely to finite dip of $R_+(b) < 3^b$!

---

## 2. Sector B2 ($2^a - 2^b - 1$): Negative-Cycle Shadowing & `+2^a` Crash

In Sector B2 (`s1 = -1, s0 = -1`), step $b$ lands on:
$$x_b = 3^b \cdot 2^{a - S_b} - R_-(b), \qquad r_b^- = v_2(3^b + 1) \in \{1, 2\},\quad R_-(b) = \frac{3^b + 1}{2^{r_b^-}}.$$
Because $-R_-(b)$ evolves under `3x + 1` identically to $+R_-(b)$ under `3x - 1`, it **cannot dip while insulated**—it sinks into one of `3x - 1`'s three contracting attractors (`{1}`, `{5, 7}`, `{17..91}` with `S/T = 1.0, 1.5, 1.571 < log_2 3`):
- Across `b = 2..25`, `r_b^- <= 2` holds with `0` errors, and $+R_-(b)$ splits across `{1: 2, 5: 4, 17: 18}`.
- Across `27` Sector B2 cases (`b in {2,3,4,5,6,7,8,10,12}`, `a in {40, 80, 120}`):
  - `b = 6, 7` (basin `1`) shadow longest (`ShadowSteps / a = 0.750–0.833`), delaying dip to `j* = 172–238` at `a = 120`.
  - `b = 2, 3` (basin `5`) track `Shad / a ~ 0.613–0.642 -> 2/3`.
  - `b = 4, 5, 8, 10, 12` (basin `17`) track `Shad / a ~ 0.438–0.600`.
  - All `27 / 27` dip after `+2^a` crashes into the negative shadow, with **`0` first-dip survivors**.

---

## 3. `5x + 1` Sibling Decoupling Failure (`a = 40, b = 2..16`)

Under `5x + 1` (`max_steps = 400`, `max_bits = 800`):
- **Sector B1 (`2^{40} + 2^b - 1`):** Only `10 / 15` dipped (`5 / 15` escaped past `400` steps / `800` bits), because $R_+^{(5)}(b)$ can diverge and therefore **breaks** B1's `O_b(1)` decoupling theorem.
- **Sector B2 (`2^{40} - 2^b - 1`):** Only `8 / 15` dipped (`7 / 15` escaped).

---

## 4. Secondary Option Verdict (Subagent Audit: Surplus Identity + Rhin + Second Dip)

Independent verification by `Surplus-Rhin Verifier` across [`beast_a_deep.py`](beast_a_deep.py), [`horizon_seal_lab.py`](horizon_seal_lab.py), [`note/exceptional_set_note.tex`](note/exceptional_set_note.tex), and [`OPEN_BARRIER.md`](OPEN_BARRIER.md) confirms the secondary Surplus–Rhin option is **closed**:
1. **CF/Semiconvergents Dominate Rhin by 9 Orders of Magnitude:** Paired with Barina's $x_0 > 2^{71}$, $B(j^*) > 2^{71}$ already forces $j^* \ge 72{,}057{,}431{,}991$ ($S \ge 114{,}208{,}327{,}604$) via exact CF semiconvergent $m = 21 \to 23$ (`OPEN_BARRIER.md` Section 5 line 97 & Section 12 line 216), whereas Rhin's explicit $\kappa = 13.3$ (`|t ln 2 - a ln 3| >= t^{-13.3}`) yields only $j^* \ge 22$. Both recover existing Theorem R / Garner–Simons–de Weger folklore boundaries.
2. **A Second Dip $j_2^* > j^*$ Does Not Eliminate $m \ge 1$:** Writing $j_2^* = j^* + \Delta j$ transforms the second dip equation into $(2^{\Delta S} - 3^{\Delta j}) x_{j^*} + 2^{\Delta S + 1}(m_2 - m) = W_{\Delta j}^{(\text{tail})}$, introducing the new free variable $m_2 \ge 0$ (`3x + 5` witness $x_0 = 3 \to 19$ realizes infinitely many later dips with $m_2 = 8$) and leaving **Wall W4** intact.

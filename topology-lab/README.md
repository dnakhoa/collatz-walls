# Topology Lab: 2-Adic Geometry & the Directional Role of $+1$

This workspace explores the Collatz conjecture not as an isolated arithmetic puzzle on $\mathbb{N}^+$, but through **2-adic topology ($\mathbb{Z}_2$)**, **shift conjugacy ($Q_{\infty, c}$)**, and the **directional symmetry-breaking caused by the $+1$ offset** relative to $-1$ and general odd $c$.

## The Acid Test

Any proposed topological or geometric invariant for the Collatz conjecture must distinguish $3n+1$ on $\mathbb{N}^+$ from its close neighbors, which fail in known ways:

1. **$3n - 1$ on $\mathbb{N}^+$** (equivalently $3n+1$ on $\mathbb{Z}^-$): has three positive cycles ($\{1\}$, $\{5, 7, 10\}$, and the 11-element cycle starting at $17$).
2. **$5n + 1$ on $\mathbb{N}^+$**: has non-trivial cycles (e.g., at $13$ and $17$) and heuristic divergent trajectories.
3. **$3n + 1$ on $\mathbb{Z}_{(2)}$** (rationals with odd denominators): has infinitely many cycles, one for every periodic parity word with $2^b \neq 3^a$.

If an argument does not explicitly break on these three cases, it cannot prove the $3n+1$ conjecture.

## Files

- [`NOTES.md`](NOTES.md): Formalization of the 2-adic shift conjugacy $Q_{\infty, c}$, the proof that pure $\mathbb{Z}_2$ topology cannot distinguish $+1$ from $-1$, the three exact mechanisms by which $+1$ breaks symmetry when coupled to $\mathbb{N}^+$, and the open Bridge Problem.
- [`conjugacy_2adic.py`](conjugacy_2adic.py): Self-contained Python 3.9+ experimental suite (standard library only) testing:
  - **Experiment A**: Exact 2-adic isomorphism $Q_k(cx; c) = Q_k(x; 1)$ and the inverse bijection $Q_k^{-1}$.
  - **Experiment B**: Directional half-space flip in Bernstein's periodic-point formula across all primitive parity words of length $b \le 12$.
  - **Experiment C**: Carry-chain / sticky-odd duality ($2^k - 1$ under $T_{+1}$ vs. $2^k + 1$ under $T_{-1}$) and empirical $+c/(2n)$ drift.
  - **Experiment D**: Basin splitting and 2-adic distance / excursion probes over odd $n \in [3, 5000]$.
- [`basin_boundary.py`](basin_boundary.py): Self-contained Python 3.9+ experimental suite (standard library only) probing:
  - **Experiment 1**: 2-adic cylinder purity and conditional entropy $H(\text{basin} \mid n \bmod 2^k)$ for $T_{-1}$ on odd $n \in [3, 2^{16})$.
  - **Experiment 2**: Bit-flip hypercube crossing rates ($n \oplus 2^j$) in $\{0,1\}^{15}$ for $T_{-1}$ vs. $T_{+1}$ stopping-time coalescence.
  - **Experiment 3**: Directional $+1$ reach-even law $L_c(n) = v_2(n + c)$ and macro-block 1-circuits.
  - **Experiment 4**: Basin wall formation and collapse across odd $c \in \{-5, -3, -1, +1, +3, +5\}$.
- [`syracuse_3adic.py`](syracuse_3adic.py): Approach 1 lab bridging Experiments 3 & 4 to Tao's 3-adic Syracuse engine and Diophantine coupling:
  - **Experiment 1**: Macro-block 3-adic compression law $M_c(n) \equiv -c \cdot 2^{-r} \pmod{3^k}$.
  - **Experiment 2**: Macro-block $L$-circuit collapse $N_{\text{macro}}$ and the `187/5`, `347/5` near-misses at $(17, 27)$.
  - **Experiment 3**: Residue & prime-factor obstruction test in $N(\vec{p}) \bmod |2^b - 3^a|$ at $\log_2 3$ approximations.
  - **Experiment 4**: Exact Tao 3-adic Syracuse distribution, reflection symmetry, and primitive Fourier decay ($m = 1 \dots 5$).
- [`resonance_2q_adic.py`](resonance_2q_adic.py): Direction 1 lab testing the simultaneous $(2, q)$-adic resonance trap across $q \in \{3, 5, 7\}$ and $c \in \{+1, -1\}$:
  - **Experiment 1**: Universal $(q - 2)$ reach-even and $(2, q)$-adic compression laws.
  - **Experiment 2**: Exact CRT solver for double-climb resonance (recovering `n = 27` for $3n+1$ vs. `n = 5` for $3n-1$).
  - **Experiment 3**: Empirical sustained expanding streaks and runaway rates ($3n\pm 1$ vs. $5n\pm 1, 7n\pm 1$).
  - **Experiment 4**: Exact exponential periodic-climb barrier $2^{bT+1} - |x_0|$ under $+1$ vs. $O(1)$ under $-1$.
- [`climb_steepness.py`](climb_steepness.py): Aperiodic climbing steepness and toy $n \mapsto 2\lfloor\sqrt{n}\rfloor$ lab:
  - **Experiment 1**: Strict descent of $2\lfloor\sqrt{n}\rfloor$ vs. $3n+1$'s $\theta = 1$ martingale balance.
  - **Experiment 2**: Excursion steepness $\gamma(n) = \log_2 \mu(n)/\log_2 n$ and $K \cdot P(\mu/n \ge K)$ tail law up to $2^{18}$.
  - **Experiment 3**: Bit-budget exhaustion on record climbers vs. single-pass $2^B - 1$.
  - **Experiment 4**: Exact aperiodic frontier vs. $b$-step ceiling across $b = 4 \dots 18$.
- [`entropy_barrier.py`](entropy_barrier.py): 2-adic entropy tangent & directional $+1$ bias lab:
  - **Experiment 1**: Exact tangent identity $\max_\alpha[(\alpha\log_2 q - 1) - (1 - H_2(\alpha))] = \log_2((q+1)/4)$ and record-climber overlay.
  - **Experiment 2**: Directional $+1$ vs. $-1$ bias test in $Q_b^{-1}(\vec{p}; c)$ across expanding parity word sets.
  - **Experiment 3**: Full macro-block ascent & crash anatomy of `n = 159487` and `n = 27`.
  - **Experiment 4**: Observed vs. $\theta = 1$ climber counts across dyadic shells ($b = 8 \dots 18$).
- [`OPEN_BARRIER.md`](OPEN_BARRIER.md): Consolidated knowledge ledger (what has been ruled out vs. proved across all lab scripts) and deterministic attack roadmap against Beast A ($L \ge 2$ cycles) and Beast B (measure-zero divergent orbits).
- [`deterministic_bounds.py`](deterministic_bounds.py): Deterministic bounds lab testing both halves of the remaining open barrier:
  - **Experiment 1**: Exact `Fraction` Macro-Block Product Law and $\log_2 3$ continued-fraction squeeze.
  - **Experiment 2**: Deterministic Steiner 1-circuit ($L=1$) elimination for $k \le 2000$ and the $L = 2$ threshold.
  - **Experiment 3**: Exact minimum-element ballot survivor Cantor set $\mathcal{S}_b$ ($b = 1 \dots 200$) and Hausdorff dimension $H_2(\log_3 2)$.
  - **Experiment 4**: Finite-horizon descent certificates and obstruction cylinders in $\mathbb{Z}/2^H\mathbb{Z}$ ($H = 1 \dots 12$).
- [`beast_a_circuits.py`](beast_a_circuits.py): Beast A ($L$-circuit) deterministic lab:
  - **Experiment 1**: Exact $L = 2$ Cramer matrix scan ($a \in [2, 60]$) and $3n + q$ rational near-misses.
  - **Experiment 2**: Self-contained deterministic proof of no positive $L = 2$ circuits ($C_2$ + Legendre + LMN + CF check).
  - **Experiment 3**: Exact $L \times L$ cyclic matrix check and $C_L + \text{LMN} + \text{Barina}$ frontier ($L = 1 \dots 12$).
  - **Experiment 4**: Diagnosis of the "one-giant-drop $r_L$" extremal obstruction behind $C_L$.
- [`beast_a_deep.py`](beast_a_deep.py): Audited Beast A lab closing semiconvergent, $\gcd(a,b) > 1$, and exact LMN loopholes:
  - **Experiment 1**: Bulletproof audit of the self-contained $L = 2$ elimination (`55,882` CF multiples).
  - **Experiment 2**: Exact universal Eliahou cycle length bounds for all $L \ge 1$ ($x_{\min} > 2^{60}, 2^{68}, 2^{71}$).
  - **Experiment 3**: True audited breaking point $L^*$ of $C_L + \text{LMN} + \text{Barina}$ across $L = 1 \dots 75$.
  - **Experiment 4**: Exhaustive $L = 3$ scan ($a \in [3, 20]$) and exact 3-adic row congruences.
- [`beast_b_obstruction.py`](beast_b_obstruction.py): Beast B obstruction-core lab:
  - **Experiment 1**: Proof that $\mathcal{S}_\infty$ has `0` dead branches (perfect Cantor set in $\mathbb{Z}_2$).
  - **Experiment 2**: 3-adic image distribution $T^{16}(\mathcal{S}_{16})$ and $T^{17}(\mathcal{S}_{17})$ mod $3^m$.
  - **Experiment 3**: Actual first-drop escape times $\tau_{\text{drop}}(r)$ for all `2,114` elements of $\mathcal{S}_{16}$.
  - **Experiment 4**: Box-capped BFS vs. unbounded verification and strictly-decreasing Syracuse tree coverage up to $2^{18}$.
- [`complex_transfer.py`](complex_transfer.py): Novel complex unitary transfer operator & calculus saddle-contour attack on Beast A:
  - **Experiment 1**: Exact Cauchy contour verification of $Z(a, b; D)$ via $\vec{G}_b(z) = \prod_{j=b-1}^0 (I + z\,\Omega_j S_3)\vec{1}$.
  - **Experiment 2**: Complex phase spectrum $\{\Phi_{a,b}(k)\}_{k=1}^{D-1}$, cancellation exponent $\eta_{\max}$, and Parseval collision energy.
  - **Experiment 3**: Non-commutative unitary spectral gap $\Delta\lambda$ on $V_\perp$ ($\frac{1}{2}\ln(1+r^2)$ vs. $\ln(1+r)$).
  - **Experiment 4**: Saddle contour profile on $|z| = r^*$ and real-axis Chernoff/Markov witnesses.
- **[`COMPLEX_OPERATOR.md`](COMPLEX_OPERATOR.md)**: Permanent technical record of the unitary transfer operator, exact Plancherel proof, Lee–Yang zeros, CRT/`<3>`-orbit decomposition, and remaining $L^2$ floor.
- **[`complex_spectral.py`](complex_spectral.py)**: Deepened spectral & harmonic follow-up to `complex_transfer.py`:
  - **Experiment 1**: Full integer generating polynomials $f_{b,D}(z)$ and complex Lee–Yang zeros via Aberth–Ehrlich.
  - **Experiment 2**: Exact Plancherel circle-average proof on $|z|=r$ and the analytic $L^2$ floor $2^{\frac{1}{2} b H_2(a/b)}$.
  - **Experiment 3**: Invariant $\langle 3 \rangle$-orbit and CRT decomposition (`mod p`, `mod q`, primitive `mod pq`) of $S_\perp/|D|$.
  - **Experiment 4**: Exact $L \times L$ operator norms $\|P_b(r^*)|_{\mathcal{O}}\|_{\text{op}}$ on invariant $\langle 3 \rangle$-orbits (`L <= 80`).
- **[`THEOREM_M_CYCLES.md`](THEOREM_M_CYCLES.md)**: Formal proofs and certified tables for the Universal $L^2$ Fourier No-Go Theorem, the 2-Adic Multi-Block Carry-Collapse Theorem $G_2(B)$, and non-existence of positive Collatz $L$-circuits up to **$L \le 102$** ($2^{68}$) and **$L \le 104$** ($2^{71}$).
- **[`g2_exact.c`](g2_exact.c)** + **[`beast_a_2adic_cert.py`](beast_a_2adic_cert.py)**: Zero-multiplication multi-limb C accelerator + Python verification & proof driver:
  - **Experiment 1**: 3-layer verification of $G_2(B)$ (brute-force `B=4..16`, C vs. Python `B=17..479`, exact big-int witnesses).
  - **Experiment 2**: 28-block iterated $G_2$ ladder from $B_0 = 74$ (`B=30,596 -> u_out = 48,498.138`, `594.14x` compression).
  - **Experiment 3**: Certified $L$-circuit exclusion (`L <= 102` at $2^{68}$, `L <= 104` at $2^{71}$) with LMN infinite-tail closure.
  - **Experiment 4**: Sign-breaking asymmetry between $T_{+1}$ and $T_{-1}$.
- **[`GLOBAL_WALL.md`](GLOBAL_WALL.md)**: Synthesis of the $L \to \infty$ and Beast B core obstructions across all 16 lab modules.
- **[`global_wall_lab.py`](global_wall_lab.py)**: Probes four genuinely $L$-independent mechanisms:
  - **Experiment 1**: Exact $(2^b, 3^a)$-adic collision equivalence (`Q_b^{-1} == R_a^{-1}`) and 1D diagonal collapse on $[0,1)^2$.
  - **Experiment 2**: Universal Mellin moment hierarchy (`<= 6.36e-15`) and $L \to \infty$ spread bound $z_{\max}/z_{\min} \ge 1.40942$.
  - **Experiment 3**: Unified Rhin ($\mu \le 5.125$) + Eliahou polynomial glide threshold vs. empirical maxima up to $2^{20}$.
  - **Experiment 4**: Mean-field ($\gamma = 1$) vs. adversarial 3-lift Krasikov–Lagarias exponents on $(\mathbb{Z}/3^k\mathbb{Z})^\times$.
- **[`FINAL_WALL_ANALYSIS.md`](FINAL_WALL_ANALYSIS.md)**: Non-Tao diagnosis of the Beast B and $L \to \infty$ walls (Real-Shadow linearization, $abc$ loophole, mod-9 lift skew, and finite-horizon complexity).
- **[`final_wall_research.py`](final_wall_research.py)**: Tests four mechanisms beyond Tao's measure-zero framework:
  - **Experiment 1**: Exact Real-Shadow linearization (`Phi_R(p^inf) >= 1`) and periodic-sign bifurcation across $\mathcal{S}_H$ ($H = 4 \dots 16$).
  - **Experiment 2**: Exact $abc$ quality audit on climbs, real cycles, convergents, and the $k_{L-1} = 1$ loophole (`q < 1`).
  - **Experiment 3**: Empirical $\bmod\, 9$ / $\bmod\, 27$ lift skew on $\mathcal{S}_{16}$ and `Top-25 <= 2^20` climbers vs. Tao's $\mathbb{Z}_3$ stationary measure.
  - **Experiment 4**: Haar & Tao logarithmic density decay vs. super-horizontal worst-case escape depth (`E_max`).
- **[`MAHLER_IFS_THEORY.md`](MAHLER_IFS_THEORY.md)** + **[`mahler_ifs_lab.py`](mahler_ifs_lab.py)** — Mahler 3/2 $Z$-number equivalence, 3-adic IFS Cantor set $\mathcal{K}_{\{1,2\}}$, exhaustive $\{1,2\}$-cycle bounds, and the Furstenberg 2D vs. 1D gap:
  - **Experiment 1**: Exact Collatz $\leftrightarrow$ generalized Mahler $Z$-number carry parity identity (`MaxFracErr = 0`) & Flatto–Lagarias–Pollington (`>= 1/3`) dispersion.
  - **Experiment 2**: 3-adic IFS $\mathcal{K}_{\{1,2\}} \subset \mathbb{Z}_3$ ($\dim_H = \log_3 2$), $+1 \leftrightarrow -1$ sign-asymmetry, and coupled $\mathbb{Z}_2 \times \mathbb{Z}_3$ CRT density $(1/2)^k$.
  - **Experiment 3**: Exhaustive $\{1,2\}$-cycle scan up to `(17, 27)` (`0` non-trivial cycles) and DP-verified $f^{\{1,2\}}_{a,D}(z)$ real-axis Markov witnesses.
  - **Experiment 4**: 2D Furstenberg $\times 2, \times 3$ semigroup vs. 1D Syracuse/Mahler orbit Weyl discrepancy and Wasserstein-1 measure-invariance gap.
- **[`ADELIC_ENTROPY_THEORY.md`](ADELIC_ENTROPY_THEORY.md)** + **[`adelic_entropy_lab.py`](adelic_entropy_lab.py)** — Beast A $\leftrightarrow$ Beast B first-crossing bridge, 3-place adelic product duality, Syracuse word-entropy phase transition, and $E_2 / L^4$ diagnostics:
  - **Experiment 1**: Exact first sub-critical crossing identity (`S_t <= a_t/3`), `100,000`-integer stopping-time sweep, and semiconvergent-exact minimum divergent flight horizon $H_{\min}^{\text{div}}$.
  - **Experiment 2**: Exact 3-place adelic product $(S_H + x_0)|S_H+x_0|_2|S_H+x_0|_3 = \mathrm{odd}_2(x_H)$ and Bernstein–Lagarias $\mathbb{Z}_2 \times \mathbb{R}$ decoupling across $\mathcal{S}_{16}$.
  - **Experiment 3**: Alphabet-cap entropy curve $h(K)$, excess-drop decomposition $h(\rho)$, and DP-verified $\{1,2,3\}$-restricted generating polynomial $f^{\{1,2,3\}}_{a,D}(z)$.
  - **Experiment 4**: Residue-histogram additive energy $E_2$, excess collision factor $\kappa_2$, exact Parseval identity, and $L^4 / L^2$ character kurtosis.
- **[`SIEGEL_NUMEN_THEORY.md`](SIEGEL_NUMEN_THEORY.md)** + **[`siegel_numen_lab.py`](siegel_numen_lab.py)** — Siegel's $(2,3)$-adic Numen $\chi_3$, joint Fourier spectrum, time-reversal duality, and self-certified Krasikov–Lagarias inverse-tree exponents:
  - **Experiment 1**: Exact Numen functional equations, Correspondence Principle on `+1, +2, -1, -5, -7, -17`, and Monna–Springer moment divergence ($I_N = N/4$, $Q_N \asymp (5/4)^N$).
  - **Experiment 2**: Exact terminating joint $(2,3)$-adic Fourier spectrum $F_\infty(\xi, a/2^N)$ across `k = 1..4` and $N \le 8$ (zero vanishing frequencies).
  - **Experiment 3**: Time-reversal duality ($\Phi_2 \leftrightarrow \chi_3$) on cycles and explicit infinite backward-tree capture of $3 \nmid x_0$ integers mod $3^{14}$.
  - **Experiment 4**: Exact Howard policy iteration & dual-weight certificates `min(T_w/w) >= 1.0` for Krasikov–Lagarias inverse-tree exponents on $(\mathbb{Z}/3^k\mathbb{Z})^\times$ (`k = 2..5`).
- **[`BEAST_B_FRONTIER.md`](BEAST_B_FRONTIER.md)** + **[`beast_b_frontier_lab.py`](beast_b_frontier_lab.py)** — Deep Beast B divergence frontier:
  - **Experiment 1**: High-$k$ Krasikov–Lagarias hierarchy (`k = 2..7`, `1,458` states), Aitken scaling, and adversarial `5 mod 9` dead-end feeder flow.
  - **Experiment 2**: Exact carry-cascade survival bias (`B = 8..16`) on $\mathcal{S}_B$ and maximal glide vs. $\gamma_{\text{crit}} = 19.9822$.
  - **Experiment 3**: Positive-integer lifting of `-1, -5, -17` and exact Karp max-plus cycle mean on $\mathcal{G}_{2^H}$ (`H = 6` positive-gain re-emergence).
  - **Experiment 4**: Exact Cramér–Legendre martingale duality $\phi(\theta^*) \equiv 2^{-(1 - H_2(\log_3 2))}$ and Doob maximal excursion tails over `[3, 100001]`.
- **[`GLOBAL_CARRY_THEORY.md`](GLOBAL_CARRY_THEORY.md)** + **[`global_carry_lab.py`](global_carry_lab.py)** + **[`core_hamming_cert.c`](core_hamming_cert.c)** — Attacking "The Global Carry" of Beast B:
  - **Experiment 1**: Exact Global Carry-Firewall Induction Theorem proving universal stopping-time ceilings $\Sigma(1)=2 \dots \Sigma(7)=365$ in Python and $\Sigma(8)=552$ (`585,311` seeds) via 1536-bit C (`core_hamming_cert.c`), plus `6,000` adversarial `200`-bit tests.
  - **Experiment 2**: Exact Binary Carry Conservation Law $W(x') = 2W(x) - C(x)$, 4-state carry Markov chain ($\mathbb{E}[\text{run}] = 6$), and climber carry-wave feedback.
  - **Experiment 3**: Kari (2012) zero-carry base-6 cellular automaton cross-check, interior Shannon entropy $H_6 = 2.583593$, and boundary drift kinematics.
  - **Experiment 4**: Internal carry-firewall anatomy of `[3, 200001]` (`92.757%` firewall-sealed vs. `7.243%` Firewall-Free Core).
- **[`DUAL_CARRY_AMPLIFIER.md`](DUAL_CARRY_AMPLIFIER.md)** + **[`dual_carry_amplifier_lab.py`](dual_carry_amplifier_lab.py)** — Dual Co-Hamming amplifiers, chaining no-go, base-6 mixing, and $2^{20}$ core scaling:
  - **Experiment 1**: Co-Hamming negative-cycle amplifiers ($2^B + R^*$), drift-cooling slopes ($\gamma_{\text{drift}}(-1) = 3.8188$), and $3^B - 1$ thermalization.
  - **Experiment 2**: Exact multi-stage CRT amplifier chaining congruence & bit-cost no-go (`Bits(x0) = sum(B_i) + 1`).
  - **Experiment 3**: Exact Kari Base-6 digit-sum conservation laws and `36/36` `2`-gram + `216/216` `3`-gram De Bruijn interior word mixing.
  - **Experiment 4**: Array-backed Firewall-Free Core scaling up to $2^{20}$ (`93.948%` sealed, `6.052%` core decaying as $\sim B^{-1.5}$).
- **[`HORIZON_SEAL_THEORY.md`](HORIZON_SEAL_THEORY.md)** + **[`horizon_seal_lab.py`](horizon_seal_lab.py)** — Unconditional Universal Horizon-Complement Theorem & Pinch-Point Anatomy:
  - **Experiment 1**: Unconditional proof of Theorem A1 ($2^t - 3^a \ge a$ via LMN Tail + 120-digit Decimal + exact integers) and Theorem A2 ($\sigma(2^K U + r) \le K \iff r \notin \mathcal{S}_K$ for $K \ge 2, U \ge 1$).
  - **Experiment 2**: Finite-integer $U=0$ extinction vs. exact $O(T^2)$ $\mathbb{Z}_2$ Ballot DP (`T <= 160`).
  - **Experiment 3**: Pinch-point near-return episode distribution across `[3, 2^20)`.
  - **Experiment 4**: Diophantine lower-convergent resonance skeleton across `Top-100` glides.
- **[`GLOBAL_CARRY_SYNTHESIS.md`](GLOBAL_CARRY_SYNTHESIS.md)** + **[`core9_dfs_cert.c`](core9_dfs_cert.c)** + **[`global_carry_synthesis_lab.py`](global_carry_synthesis_lab.py)** — Final synthesis:
  - **C DFS Proof (`core9_dfs_cert.c`)**: Extends exact Hamming-weight universal stopping-time ceiling to $w \le 9$ (`11,713,071` seeds, $\Sigma(9) = 634$, `MaxBitLen = 441`, `0` coeff mismatches).
  - **Experiment 1**: Global Carry operator $P_K$ ($x_K = 3^{a_K} U + T^K(r)$) over structured upper classes `U = 0, 1, 3, 2^K-1`.
  - **Experiment 2**: Single-bit Hamming perturbation brittleness (`52.16%` `Free -> Sealed` vs. `4.96%` reverse).
  - **Experiment 3**: Consolidated fundamental invariants audit.
- **[`SOLITON_TOPOLOGY_THEORY.md`](SOLITON_TOPOLOGY_THEORY.md)** + **[`soliton_topology_lab.py`](soliton_topology_lab.py)** — Stage 19 creative algebraic-topological synthesis:
  - **Experiment 1**: Signed-digit NAF (`{-1, 0, +1}`) gap-insulation (`13,026` checks, `0` errors) and the $\chi_{-2}(c)$ Soliton-Collision Chirality Theorem (LTE bursts for $\chi_{-2}=+1$ vs $v_2 \le 3$ spin-lock for $\chi_{-2}=-1$ generating `3x-1` cycles).
  - **Experiment 2**: 1+1D relativistic carry damage light cone (`|x_t' - x_t| = 3^t 2^{64-S_t}`), overshoot, `c=+1` delayed horizon (`MeanTau* = 40.32`), and post-horizon basin coalescence (`35/1000` vs `70/1000` vs `0/1000`).
  - **Experiment 3**: Forman Discrete Morse chains and simplicial homology on modular $\mathcal{G}_K(c)$ and exact truncated $\mathcal{C}_{4095}(c)$ (`beta_1 = 0`, max chain `61` for `c=+1`).
  - **Experiment 4**: $(T+2)$-D homogeneous odd-orbit lattice $\Lambda_c^{\text{odd}}(\mathbf{v})$ & exact BigInt Gauss-Lagrange Minkowski geometry on real orbits and Sturmian $\log_2 3$ convergents (`|z(u1)| = 28,612` at `(41, 65)`).
- **[`KRASIKOV_LAGARIAS_SCALE.md`](KRASIKOV_LAGARIAS_SCALE.md)** + **[`kl_scale.c`](kl_scale.c)** + **[`kl_scale_lab.py`](kl_scale_lab.py)** — Stage 20: the published Krasikov–Lagarias density program pushed from level 11 to level 19, plus an audit of Stage 19:
  - **Experiment 1**: Reproduces all ten published exponents ($k = 2..11$, `|diff| < 2e-6`) and extends to `gamma_14 = 0.872452` in seconds (`gamma_18 = 0.903288` with `KL_KMAX=18`, `gamma_19 = 0.909437` with `KL_KMAX=19`).
  - **Experiment 2**: Exact integer re-verification of the feasibility certificates for $k = 11..14$ with independent residue arithmetic (`0` violations).
  - **Experiment 3**: Deficit law $1 - \gamma_k$ (peak of $k(1-\gamma_k)$ at $k = 14$, near-geometric decay `~0.93` per level) and the reach of the method.
  - **Audit**: the four Stage 19 headlines are re-descriptions of known facts; the $L \le 102$ circuit claim is flagged as unaudited.
- **[`THEOREM_M_AUDIT.md`](THEOREM_M_AUDIT.md)** + **[`beast_a_audit.py`](beast_a_audit.py)** + **[`beast_a_exact95.py`](beast_a_exact95.py)** — Stage 21: independent audit of the $L \le 102$ / $L \le 104$ circuit bound. The result holds; one constant and the literature table need correcting.
  - **A1/A6**: brute force of $G_2(B)$ for $B \le 19$ and simulated block runs against the arc table (`0` violations).
  - **A2**: C vs. Python on all `109` widths up to `5,420`.
  - **A3/A3b**: lemma switched off gives $L \le 88$ / $91$; frontier vs. ladder depth.
  - **A4/A5**: corrected LMN constant (no effect); exact-rational recheck of the one marginal kill.
- **[`g2_second.c`](g2_second.c)** + **[`beast_a_second_impl.py`](beast_a_second_impl.py)** — Stage 22: second, independent implementation of the two-block lemma. Agrees with brute force ($B \le 18$) and with the certificate on all `130` widths up to `33,085`. Final statement and remaining caveats: [`THEOREM_M_AUDIT.md`](THEOREM_M_AUDIT.md) §0.
- **[`GLOBAL_CARRY_ATTEMPT.md`](GLOBAL_CARRY_ATTEMPT.md)** + **[`global_carry_attempt_lab.py`](global_carry_attempt_lab.py)** + **[`core10_dfs_cert.c`](core10_dfs_cert.c)** — Stage 23: a direct proof attempt on the Global Carry. Not proved; the weight induction is shown to be the statement itself.
  - **Experiments 1–2**: Core = Ballot ($R$ firewall-free iff $R - 2^K \in \mathcal{S}_K$), checked against the Stage 15 definition and by two independent enumerations.
  - **Experiment 3**: exact $|\mathrm{Core}(w)|$ against the fair-coin first moment (growth `21.966` vs `24.092` at $w = 10$, model limit `28.33`).
  - **Experiment 4**: residual life of Core nodes against a fair walk from the same margin (`19.686` vs `19.659`).
  - **Experiment 5 + C run**: $\Sigma(10) = 818$ over `246,588,062` nodes (`0` coefficient mismatches), histogram checksum in [`core10_hist.txt`](core10_hist.txt).
  - **Experiment 6**: periodic-shadowing lemma (`0` violations); no rational has a Sturmian parity sequence.
  - **Experiment 7** + [`survival_hist.c`](survival_hist.c): all odd $n < 2^{36}$ survive past their bit-length at the 2-adic Haar rate (ratio `1.0000` at $T = 2B$).
  - **Experiment 8**: $T^B(n)$ is the least residue of $2^{-B}N(v)$ mod $3^a$.
- **[`GLOBAL_CARRY_STAGE24.md`](GLOBAL_CARRY_STAGE24.md)** + **[`global_carry_stage24_lab.py`](global_carry_stage24_lab.py)** + **[`core_incr_cert.c`](core_incr_cert.c)** — Stage 24: second round on the Global Carry. Still not proved.
  - **Experiment 1** + [`core11_cert.txt`](core11_cert.txt): independent incremental Core certificate; reproduces Stage 23 cell for cell and gives $\Sigma(11) = 1010$ over `5,416,545,520` nodes.
  - **Experiments 2–3**: prefix lemma (common prefix of two orbit points' parity sequences $= v_2$ of their difference) and the complexity bound $p(n) \ge \tau_n \ge 1.7095\,n - C$.
  - **Experiment 4**: counting inequality behind Theorem E (the margin of a counterexample tends to infinity in density).
  - **Experiment 5**: $N(B, B+j)$ against a coin model for all $B \le 36$.
  - **Experiment 6**: threshold $n^*(t)$ above which $\sigma = \sigma_c$ is forced ($< 2^{68.2}$ for $t \le 1.04\times10^{10}$).
- **[`KL_ASYMPTOTICS.md`](KL_ASYMPTOTICS.md)** + **[`kl_asymptotics_lab.py`](kl_asymptotics_lab.py)** + **[`kl_exact_cert.c`](kl_exact_cert.c)** + **[`kl_scale32.c`](kl_scale32.c)** — Stage 25: the density-exponent line. Exact certificates to level 20; $\gamma_k \to 1$ not proved at this stage (the ledger's Section 35 later derives $\gamma_k \ge 1 - C/k$, given Tao's Proposition 1.14; reviewed once, not refereed). Needs `numpy` and a C compiler.
  - **Experiment 1**: exact integer certificates for $L_k^{NT}(\lambda)$, `0` violations at levels 11–20 ($\gamma_{19} \ge 0.909437$, $\gamma_{20} \ge 0.915100$); two negative controls. Levels 15–19 need `KL_KMAX=19`, level 20 `KL_KMAX=20` (4.7 GB).
  - **Experiment 2**: Lemma A, $\sum\min/\sum\mathrm{avg} = 3(\lambda-1)/\lambda^{\alpha}$ on every solved vector.
  - **Experiment 3**: mechanism of Theorem S ($\gamma_k < 1$): $|F_2^j\mathbf{1}|$ first drops at $j = k$.
  - **Experiment 4**: Theorem M: Tao's Syracuse distribution solves the averaged program at $\lambda = 2$ (his worked example mod 9 reproduced exactly).
  - **Experiment 5**: oscillation of the Syracuse density by depth against $M(\theta) = 3^{\theta-1}/(2^\theta-1)$ (`KL_DEPTH`, default 12, up to 17).
  - **Experiment 6**: tree criterion (Proposition T) and its exponents $\gamma_{\mathrm{tree}}(D)$.
  - **Experiment 7**: the deficit $1 - \gamma_k$ and its level-to-level ratio (`0.9374` at level 20, rising).
- **[`GLOBAL_CARRY_STAGE26.md`](GLOBAL_CARRY_STAGE26.md)** + **[`averaged_carry_lab.py`](averaged_carry_lab.py)** + **[`ballot_equidist.c`](ballot_equidist.c)** + **[`ballot_equidist_lab.py`](ballot_equidist_lab.py)** + **[`tilted_syracuse_lab.py`](tilted_syracuse_lab.py)** — Stage 26: the Global Carry on average. **Not proved: the conjecture, the Global Carry, or equidistribution for every length.**
- **[`lean/CollatzCore/CollatzCore/Basic.lean`](lean/CollatzCore/CollatzCore/Basic.lean)**: the core lemmas checked in Lean 4 with Mathlib (address identity, Terras periodicity and bijection, the forced bit, ballot implies no return, Collatz implies the Global Carry, and $-1$ as a ballot point over $\mathbb{Z}$). No `sorry`. [`Ballot.lean`](lean/CollatzCore/CollatzCore/Ballot.lean) in the same folder proves the counting recursion $K|S_K| = \sum_k N_k |S_{K-k}|$ of Stage 26 by a bijection, for words and for the integers below $2^K$. [`Labels.lean`](lean/CollatzCore/CollatzCore/Labels.lean) checks the label lemmas of the chain argument and the step from an abc-type bound to an extent bound. The probabilistic steps, the Fourier bounds and Input (P) are not formalised. Route audit and a conditional consequence of abc-type bounds: Sections 28–29 of [`OPEN_BARRIER.md`](OPEN_BARRIER.md). `Chain.lean` checks the induction behind "the exits numbered in $R$ are all bad" (bookkeeping only; the one-step inequality is a hypothesis). Section 30 retries the density-exponent and cycle routes. `Prefix.lean` checks the deterministic steps of the monotonicity lemma, `Block.lean` the block equations behind the multi-block cycle lemmas, `Basins.lean` the disjointness of basins and the counting form of the two-density reduction, `Lock.lean` the class locks between nodes of the backward tree (Section 33), and `Interp.lean` the Hölder interpolation and monotone-iteration steps of Section 32.
- **Section 31 of [`OPEN_BARRIER.md`](OPEN_BARRIER.md)** (11 December 2026): what a literature search found (an unrefereed claim of $m \le 130$ by the same multi-block idea; Tao's constant $\beta$ for the minimum of the Syracuse law; the remaining condition of Wirsching's programme) and four routes retried. Nothing in it bears on a single integer.
  - [`syracuse_density_min.py`](syracuse_density_min.py), [`syracuse_density_cycle.c`](syracuse_density_cycle.c), [`syracuse_density_cost.py`](syracuse_density_cost.py): the minimum over 3-adic unit residues of the Syracuse density to level 18 (two implementations to level 15; a third, `syracuse_point.c`, to level 20), its left tail, and the minimum restricted to paths of large cost. Numerical bound $\beta \le 1.193$ for Tao's constant.
  - [`g3_lab.py`](g3_lab.py), [`g3_exact.c`](g3_exact.c), [`beast_a_g3_cert.py`](beast_a_g3_cert.py), [`g3_fill.py`](g3_fill.py), `g3_cache.json`: the three-block lemma and the certificate "no nontrivial cycle with $L \le 108$ local minima if every $n \le 2^{68}$ converges" (`python3 beast_a_g3_cert.py prove 7 6 68`, 18 s from the stored values; the values take about 25 minutes to recompute with `g3_fill.py`). Below an unrefereed claim of 130 elsewhere; not a record.
  - [`rewrite_derivation_length.py`](rewrite_derivation_length.py): derivation lengths of the rewriting system on $2^k - 1$ (quadratic).
- **Section 32 of [`OPEN_BARRIER.md`](OPEN_BARRIER.md)** (11 December 2026): Tao's constant $\beta$ for the minimum of the Syracuse law as the limit of a sequence of finite programs, with certified upper bounds; a bound for $\beta$ from any feasible Krasikov–Lagarias exponent; the cycle certificate at $2^{71}$ ($L \le 110$); independent checks of steps of an unrefereed multi-block cycle ladder. $\beta = 1$ is not proved.
  - [`syracuse_beta_direct.py`](syracuse_beta_direct.py): the growth factor $\rho_k$ of the worst-digit row operator at $\lambda = 2$, with an exact integer certificate at each level (`python3 syracuse_beta_direct.py 13`, 14 s; level 15 about a minute more).
  - [`syracuse_rho.c`](syracuse_rho.c): the same program in C for levels 14 to 19, with the same integer certificate in a stored form (`cc -O2 -o syracuse_rho syracuse_rho.c -lpthread`, then `syracuse_rho 18 300 1`; level 18 needs about 4 GB) and a streamed form that stores no integer array (last argument 2). Level 19 in single precision (`cc -O2 -DREAL=float -o syracuse_rho32 ...`, then `syracuse_rho32 19 400 1` or `... 2`): $\rho_{19} \ge 999618/2^{20}$, $\beta \le 1.043524$.
  - [`syracuse_rho16.c`](syracuse_rho16.c): the same program with the vector stored as 16-bit codes, for level 20 (`cc -O2 -o syracuse_rho16 syracuse_rho16.c -lpthread`, then `syracuse_rho16 20 400 2`, about 3 GB, 25 minutes): $\rho_{20} \ge 1003549/2^{20}$, $\beta \le 1.039951$, streamed form only at that level.
  - [`syracuse_point.c`](syracuse_point.c): the minimum of the Syracuse density past the level that fits in memory (exact to level 20, beam upper bounds to level 35), and the density at chosen rational points (`cc -O2 -o syracuse_point syracuse_point.c -lpthread`, then `syracuse_point 18 34 3000 1e-11`; ledger Section 33).
  - [`syracuse_l2.py`](syracuse_l2.py): Section 34 of the ledger. The Syracuse density as a self-similar measure on the 3-adic integers: the exact second-moment law $\mathbb{E}Z_D^2 = \mathbb{E}Z_{D-1}^2 + X_D$ with $X_D \ge \tfrac27 m_{D-1}$ (the density is not in $L^2$), moment growth for $q > 2$, the sibling identity $G^*G = \sum_k 4^{-|k|}S^k$ with $S(x) = 4x+1$ ([`syracuse_sibling.py`](syracuse_sibling.py)), the local-to-global inequality for the minimum, and the proof that no bounded function satisfies $Gh \ge h$. Identities asserted to level 17 (`python3 syracuse_l2.py 16`). Nothing is proved about $\beta$.
  - [`syracuse_sibling.py`](syracuse_sibling.py), [`syracuse_lift.py`](syracuse_lift.py): Section 34, items 5 and 9. The sibling identity $G^*G = \sum_k 4^{-|k|}S^k$, $S(x) = 4x + 1$, with its spectral form of the second-moment growth; and the lift formula $Z_{D+1}(m + t3^{D+1}) = Z_D(m) + 2\,\mathrm{Re}(\omega^tB_D(m))$ with the relative-drop data. Identities asserted; no bound on $\beta$.
  - [`orbit_reciprocal_check.py`](orbit_reciprocal_check.py): Section 36, item 20 (Corollary 36.11, Theorem 36.12 and Corollary 36.13, given Proposition 36.3: the reciprocals of the odd elements of an orbit before a cycle sum to at most an absolute constant, so Roosendaal's residue is bounded on the integers that reach 1). Observed suprema for odd $n \le 10^6$ ($0.6899$ and $1.253142144$, both at 993) and a direct check of the antichain of siblings used in the proof. Lean: `Siblings.lean`.
  - [`lean/TwistedDecay/Twisted.lean`](lean/TwistedDecay/Twisted.lean): Section 36, item 21. Lemma 36.2 (the Fourier bound for the Syracuse offset is uniform in a twist by the total valuation) and the resulting decay $C n^{-6409}$, machine-checked on top of the Lean development of the earlier fixed-target paper (not included; see the folder's README). Proposition 36.3 as a whole is not machine-checked.
  - [`lean/TwistedDecay/JointMixing.lean`](lean/TwistedDecay/JointMixing.lean) and six files it imports: Section 36, item 23. Proposition 36.3 (fine-scale mixing of the Syracuse offset jointly with the total valuation) at exponent 6, machine-checked on top of the same earlier development; compiled from source here, three standard axioms. Theorem 36.6 and Theorem 36.7 are not machine-checked.
  - [`lean/TwistedDecay/AtomsBridge.lean`](lean/TwistedDecay/AtomsBridge.lean), [`lean/TwistedDecay/CentralBinom.lean`](lean/TwistedDecay/CentralBinom.lean), [`lean/TwistedDecay/TwoGenerates.lean`](lean/TwistedDecay/TwoGenerates.lean): Section 36, item 24. One inequality about the joint law (`SliceLower`, implied by Theorem 36.6; proved in Lean on 2026-12-12, see `SliceLower.lean` below) gives the atom count and the statement of Theorem 36.7, machine-checked in one project with the development and the `CollatzCore` files; and the binomial bounds that the remaining link needs.
  - [`lean/CollatzCore/CollatzCore/CycleReciprocals.lean`](lean/CollatzCore/CollatzCore/CycleReciprocals.lean), [`lean/TwistedDecay/SliceConsequences.lean`](lean/TwistedDecay/SliceConsequences.lean): Section 36, item 20. Given the linear count as a hypothesis, the sum of `A log 2 - L log 3` over any finite family of disjoint cycles is bounded by one constant, and so is the number of cycles with exactly `L` odd elements times `Λ_L`; the second file states the same with `SliceLower` as the only hypothesis. Machine-checked; they exclude no cycle.
  - [`lean/TwistedDecay/SliceLower.lean`](lean/TwistedDecay/SliceLower.lean) (with `SliceCore` … `SliceMain`), [`lean/TwistedDecay/Unconditional.lean`](lean/TwistedDecay/Unconditional.lean), [`lean/TwistedDecay/ThinTails.lean`](lean/TwistedDecay/ThinTails.lean): Section 36 item 24 and Section 37 item 10. The statement of Theorem 36.7 (uniform linear count of predecessors) machine-checked with no hypothesis, relative to the external development; the reciprocal and cycle bounds without hypothesis; and Hypothesis O (open) ⇒ one bound $M_0$, not explicit, below which every orbit merges, so the conjecture is the check up to $M_0$ (the merge property carries the content). **The conjecture is not proved.**
  - [`lean/CollatzCore/CollatzCore/FromAtoms.lean`](lean/CollatzCore/CollatzCore/FromAtoms.lean), [`lean/CollatzCore/CollatzCore/Assumptions.lean`](lean/CollatzCore/CollatzCore/Assumptions.lean), [`assumption_sibling_check.py`](assumption_sibling_check.py): Section 37. Named hypotheses and machine-checked implications: the statement of Theorem 36.6 gives the statement of Theorem 36.7; the linear count with a vanishing-density bound and no other cycle, or with a sparse-exceptions bound, or with a rate bound and a finite verification, gives the conjecture. No hypothesis is discharged; given the linear count, the density hypotheses are equivalent to the conjecture. The script tests the hypotheses on $3x-1$ and $5x+1$ and counts integers staying above a level.
  - [`quenched_bit_lab.py`](quenched_bit_lab.py): Section 38. Collatz with a 0/1 label fixed at every integer, $G_\omega = T + 2\omega$: the identity that the label of $y_t$ decides the parity two steps on; orbits and cycles for pseudo-random labels at five biases (every start up to 200000 settles); block labels; the depth game whose value bounds the frequency of odd steps (crossings of $\log_3 2$ to depth 16, and with `cover` interval certificates to depth 22, giving bias $p \ge 0.074$; `depth_game_deep.py cover` takes it to 0.066 at depth 26); a label supported on one orbit that makes it increase for ever; the same coin on $3x - 1$ and $5x + 1$. Double precision for the game; nothing here bears on $\omega = 0$.
  - [`depth_game_deep.py`](depth_game_deep.py): Section 38, item 6(e). The depth game of `quenched_bit_lab.py` without transition tables (three arrays of $2^j$ numbers), used for the crossings at depths 24, 26 and 28 (0.0680, 0.0642, 0.0608; depth 28 in single precision). Its `cover` mode certifies the value below $\log_3 2$ on $[0.066, 0.074]$ at depth 26.
  - [`lean/CollatzCore/CollatzCore/Floor.lean`](lean/CollatzCore/CollatzCore/Floor.lean): Section 38, item 19, machine-checked: $T^k r < 3^a$ for $r < 2^k$, and $\lfloor T^k n/3^a \rfloor = \lfloor n/2^k \rfloor$ for all $n$.
  - [`lean/CollatzCore/CollatzCore/Cycle.lean`](lean/CollatzCore/CollatzCore/Cycle.lean): machine-checked classical cycle inequalities: a cycle of length $k$ with $a$ odd steps has $3^a < 2^k$, $n(2^k - 3^a) = C$, and $n < 3^a$ when $n < 2^k$. They exclude no cycle.
  - [`lean/CollatzCore/CollatzCore/Sibling.lean`](lean/CollatzCore/CollatzCore/Sibling.lean): machine-checked: $3x - 1$ is $3x + 1$ conjugated by negation, with the cycle through 5 (equivalently through $-5$).
  - [`lean/CollatzCore/CollatzCore/Digit.lean`](lean/CollatzCore/CollatzCore/Digit.lean): machine-checked digit identity: $n \bmod 3^a$ is, up to the unit $-2^J$, the block of ternary digits of $c/2^J$ just beyond position $k$. It is the first step of the small-modulus form of Hypothesis J (Section 38, item 19, tenth look); the rest of that argument is on paper.
  - [`GENERATION_CHAIN.md`](GENERATION_CHAIN.md): full proofs, on paper, of the conditional theorem of Section 38 (tenth and eleventh looks): given the machine-checked joint fine-scale mixing, the parities of a random $n$ in any block of $2^J$ integers are near fair block by block for about $4.8J$ steps, hence Hypothesis S in the density-type range and Proposition 38.6 for every label rate. Written by an agent; the summaries were read once, the full text not yet. Asymptotic only; random starts and labels; nothing about every orbit.
  - [`axiom_x_checks.py`](axiom_x_checks.py): 23 exhaustive checks, with assertions, of the numbers quoted in Section 39 (survivor counts and one-step identities, next-parity balance and its mirror for $3x-1$, the survivor ratios with and without a step cap, the exact telescoping identity for the gap between count and model, cycle residues, the $5x+1$ sibling test). Run under `capped_run.py`; about 8 seconds.
  - [`survivor_sweep.py`](survivor_sweep.py): exhaustive test of the survival axiom X′ at a given bit length, following every survivor until it drops, in chunks so memory stays under 2 GB (30 s at 34 bits, doubling per bit). X′ holds for every size up to 38 bits.
  - [`survivor_family_split.py`](survivor_family_split.py): splits the survivor count by the first 12 steps (226 families) and compares each family with its own exact model count; shows the gap to the model is a small shift common to all families, not extra scatter (Section 39, item 41).
  - [`return_count_sweep.py`](return_count_sweep.py): counts the starts below $2^K$ that sit above themselves at time $t$ and compares with the fair-coin value (Axiom A, Section 39 item 49); the count is zero by the time the fair-coin value first drops below 1 at every size from 10 to 28 bits (spare 23 to 126 steps; 26 to 28 bits by an independent code).
  - [`fraction_axiom_check.py`](fraction_axiom_check.py): Axiom X″ on every reduced fraction $n/q$ with $|n|, q < 2^K$, $q$ odd (Sections 43 to 45): starts alive at the limit $L(2K)$, whether each is at a periodic point, and the longest survival before a periodic point; 9 s for $K = 8$ to 14, about 2 minutes at $K = 16$; `--neg` for negative numerators.
  - [`arrival_count_sweep.py`](arrival_count_sweep.py): counts the starts below $2^K$ not yet at 1 by each time, block by block (Axiom P, Section 39 items 51 and 59); 83 s at 28 bits.
  - Section 39 of the ledger: Axiom X (the generations are independent coins at exponential precision), which would give the conjecture; exhaustive counts agree for $3x+1$ and refute it for $3x-1$; the two-stretch case is short-interval equidistribution of the ballot residues of [`note/exceptional_set_note.tex`](note/exceptional_set_note.tex); nothing proved.
  - [`syracuse_dual_check.py`](syracuse_dual_check.py) (exit 0, a few seconds): Section 38, item 19. Checks the 2-adic formula, the partial-fraction identity, exactness for the three sibling maps, the floor identity, the collision counts and the closed form of Lemma R. Check 7 records the count deviations and one total-variation value for Hypothesis J up to $J = 20$; the larger sizes remain ad hoc. Summary of item 19: an exact partial-fraction identity between the 2-adic number of a parity word and Tao's 3-adic Syracuse offset; $\lfloor T^J(n)/3^k \rfloor = \lfloor n/2^J \rfloor$ for every $n$; Proposition 38.8 and a written-out derivation of Tao's theorem in natural density (Lemmas A to E and the renewal estimate Lemma R, each read once), both from the machine-checked Proposition 36.3, the latter already claimed elsewhere; Hypothesis J, open.
  - [`capped_run.py`](capped_run.py): runs a command under a memory cap (footprint of the whole process tree) and a time limit; used for the Lean checks of Section 36, item 19 (a machine-checked lower bound, more than $10^9$ odd elements, for a cycle with minimum at least $2^{71}$).
  - Section 36, item 18 (no file in this repository): the Lean development of the earlier fixed-target paper was built from source on 2026-12-11 and its three public theorems were restated and re-checked; three standard axioms. It also proves Tao's mixing estimate at exponent 6, the one outside input of Section 35.
  - [`signed_basins_check.py`](signed_basins_check.py): Section 36, item 13. The dictionary between valuation words and predecessors for the maps $3x + k$ on integers of both signs (exact, against a direct search), and exact shares of the odd $n \le 10^6$ by basin for $3x - 1$ (three cycles, about a third each) and $3x + 5$ (six cycles). The predecessor-density theorem of Section 36 applies to these maps too, which is why it cannot show that the positive integers have a single basin. Claimed earlier in an unrefereed 2026 preprint, found after this was written (ledger Section 36, item 14). In Lean: `Collatz.Atoms.chainZ_iff` (the dictionary) and `Collatz.antichain_count_le` (disjoint predecessor sets for a set none of whose elements reaches another).
  - [`fixed_total_check.py`](fixed_total_check.py), [`joint_kernel_check.py`](joint_kernel_check.py), [`fixed_total_count.c`](fixed_total_count.c): Section 36. Checks for the atoms of the Syracuse law at one total valuation and the uniform linear count of predecessors they give (claimed earlier in unrefereed 2026 sources; derived in the ledger given a joint form of Tao's mixing estimate; reviewed by two independent readers, not refereed; the proof of the one input, a joint form of Tao's mixing estimate, is written out in full in the ledger (Section 36, item 15); the bijection is in Lean as `Collatz.Atoms.chain_iff`): the bijection between words and predecessors, the twisted Fourier bound, the joint transport and increment identities and counting bounds in exact rationals, and exact counts of fixed-total words by residue class to depth 19 (`cc -O3 -o fixed_total_count fixed_total_count.c`; depth 19 needs 1.2 GB and about four minutes). Not the Collatz conjecture.
  - [`selected_kernel_check.py`](selected_kernel_check.py), [`restricted_tree_check.py`](restricted_tree_check.py): Section 35. Checks of the two elementary lemmas behind the uniform lower bound for the Syracuse atoms (a 2026 preprint of N. El Jaouhari, re-derived in the ledger): fixed-total injectivity of the word offsets and the weighted residue count, with the block-size inequalities; and the correspondence between tree paths graded by cost and Syracuse words, with the tree sums restricted to paths of cost at least $D/3$. These support Theorem 35.7, $\gamma_k \ge 1 - C/k$ (given Tao's Proposition 1.14; $C$ astronomically large; reviewed once, not refereed). The scripts check identities and small cases; the theorem is a paper proof.
  - [`g3_second.c`](g3_second.c), [`g3_second_check.py`](g3_second_check.py): a second implementation of the three-block values by a walk over parity prefixes; it agrees with the stored values at 33 widths from 68 to 400 (`python3 g3_second_check.py 400`).
  - [`syracuse_beta_from_kl.py`](syracuse_beta_from_kl.py): the bound on $\beta$ from a feasible exponent, with numerical checks of each inequality of the proof.
  - [`prefix_runs_check.c`](prefix_runs_check.c): the longest parity prefix with at most $R$ runs over all odd $x_0 < 2^B$, by a walk over parity prefixes; self-test against direct simulation (`prefix_runs_check test`).
  - **Reduction (proved):** the integers $n < 2^K$ whose coefficient stopping time exceeds $K + j$ are the ballot words of length $K + j$ whose Syracuse residue $x/3^a$ lies in $[0, 2^{-j})$. The carry beyond the bit length is an equidistribution question for Syracuse residues.
  - **Gluing (proved):** the address of a word $pv$ is, modulo 1, a prefix term plus a suffix term; the Fourier sum over ballot words is a sum over the prefix's odd-step count of a prefix sum at the 3-adic frequency $h 2^{-L}$ times a suffix sum.
  - **Theorem 26.6 (proved, on average over the length):** the mean square of the Fourier coefficient of the ballot set over $2 \cdot 3^{s-1}$ consecutive lengths is $O(s^4 2^{-0.205 s})$; the mean discrepancy of the ballot residues in $[0, 2^K)$ over $K \le X$ is $\ll X^{-0.06}$, so for each fixed $j$ and a density-one set of $K$ the count of $n < 2^{K-j}$ with $\sigma_c(n) > K$ is $(2^{-j} + o(1))|S_K|$. Numerically non-trivial only beyond $X \approx 10^{17}$. Refereed by an independent agent.
  - **At every length (elementary):** Fourier coefficients at odd frequencies are at most the death fraction (mean 0.038, zero for 37% of lengths); at odd frequencies the coefficient is exactly a parity-twisted sum over the lowest class. The arithmetic a proof would need (Statement T, on near-coincidences of $2^{-B} \bmod 3^k$) is open; scanned over its full window to $K = 2000$, it holds with $C = 2.09$.
  - **Exact count (Theorem 26.11, unconditional; refereed once):** $K|S_K| = \sum_{k=1}^K N_k |S_{K-k}|$ with $N_k$ the number of words of length $k$ ending above the line, so $|S_K| \asymp 2^{(1-\eta)K} K^{-3/2}$ and the exceptional set is $\ll X^{1-\eta}(\log X)^{-3/2}$.
  - **Every length, no rate (Theorem 26.13; refereed twice, no error found):** with Ridout's theorem in place of Statement T, $\hat\mu_K(l) \to 0$ and $W(K-j,j)/|S_K| \to 2^{-j}$ along all $K$; ineffective.
  - **Where the ineffectivity sits (Propositions 26.15, 26.17, 26.19, Corollary 26.18; 26.15–26.18 refereed once):** every constant in Theorem 26.13 is computable except through the largest depth $\Delta_K$ of a near-coincidence of $2^{-B}$ modulo $3^k$ at scale $K$ (measured: at most $20.5$ up to scale 1500). With Evertse's quantitative Roth theorem for the places $\infty, 2, 3$, the lengths at which the theorem can fail lie in at most $N$ windows $[\lambda/1.2, 2.1\lambda]$, with $N$ explicit and only the positions unknown. The obstruction is real: at the moving frequency $2^t$ the sum is an ordinary characteristic function and stays near $0.003$ instead of decaying (Proposition 26.19, numerical).
  - **An effective rate at every length (Theorem 26.20, Corollary 26.21; refereed once):** linear forms in two 3-adic logarithms bound the ratio of the last to the first column of a near-coincidence triangle, which gives decay $\exp(-c \log K/\log\log K)$ of the lowest-class sums at every large length with computable constants, and $E(X) \ll X^{1-\eta}(\log X)^{-3/2}\exp(-c' \log\log X/\log\log\log X)$. The 3-adic bound is quoted at second hand; the saving is below every power of $\log X$.
  - **Conditional on Statement T (Theorem 26.9, Corollary 26.10; refereed once, no error found):** Fourier decay $\exp(-K^{1/4})$ at every length, hence $\#\{n \le X : \sigma(n) = \infty\} \ll X^{1-\eta}(\log X)^{-A}$ for every $A$.
  - **Conditional:** Fourier decay $2^{-\gamma K}$ for every $K$ would improve the exceptional-set exponent from $1 - \eta$ to $1 - \eta/(1-\gamma)$.
  - **Numerics:** $S_K$ to $K = 44$ ($8.3 \cdot 10^{10}$ residues) shows square-root cancellation and no bias.
  - **Obstruction:** Tao's Fourier-decay proof uses $\tfrac14 \log 9 < \log 2$, an equality at the drift the ballot set has; fine-scale $L^1$ mixing fails there because the tilted Syracuse variable lives on $3^{(1-\eta)n}$ residues.
- **[`WALL_BREAKER_THEORY.md`](WALL_BREAKER_THEORY.md)** + **[`wall_breaker_lab.py`](wall_breaker_lab.py)** — Stage 196 non-parity-word wall probes (against W2, W4, W5):
  - **Experiment 1**: Inverse-semigroup basin anisotropy (`3^k` spread growth `0.0037 -> 0.0233`) and isoperimetric cuts (`0.5247` vs IID `0.6663` for `3x-1`; `0.6212` `mod 5` invariance split for `3x+5`).
  - **Experiment 2**: Exact Cayley-graph zero-sum spectrum $C(\mathbf{v}) \bmod p$ (`N0 = 0` exclusions at `(5, 8)` mod `13` and `(8, 13)` mod `233`; small-$p$ thermalization for $T \ge 12$).
  - **Experiment 3**: Ray-collapsed quotient metric $\pi_c$ (`4y + c -> y`, `75.00%` core density, `1/3` mod-3 balance, stopping-time shift).
  - **Experiment 4**: Exhaustive all-necklace $(T+2)$-D orbit-lattice $\Lambda_c^{\text{odd}}(\mathbf{v})$ orthant spectrum (`805` necklaces across `(5,8)..(10,16)`). *(Self-audit and corrections in [`PARKED_ROUTES.md`](PARKED_ROUTES.md) / [`stage196_audit.py`](stage196_audit.py)).*
- **[`PARKED_ROUTES.md`](PARKED_ROUTES.md)** + **[`stage196_audit.py`](stage196_audit.py)** — Stage 197 self-audit withdrawing Stage 196 overstatements (`chi2/df < 1` on `3^k`, Poisson sparsity `exp(-lambda) > 0.58`, lex-min necklace filter at `(8, 13)`), archiving Routes 1–3, and locking hardened **Route 4** (`(T+2)`-D non-dropping & closed affine cones) forward.
- **[`CONE_LATTICE_THEORY.md`](CONE_LATTICE_THEORY.md)** + **[`cone_lattice_lab.py`](cone_lattice_lab.py)** — Stage 198 (Hardened Route 4):
  - **Experiment 1**: Exhaustive tight first-dip ballot cone collapse (`j* = 1..11`, `0` survivors for `j* = 2..11`, unique `k = 0` canonical forcing).
  - **Experiment 2**: Exact affine $z=1$ feasibility across all `2,450` rotations of `(5,8)..(9,14)` (`c = +1` vs `c = -1`).
  - **Experiment 3**: Empirical first-dip survival census (`0 / 250,000` on `[3, 500001]` for `c = +1` vs `13 / 50,000` for `c = +5`, reaching `j* = 306` at `x0 = 171`).
  - **Experiment 4**: Upper-convergent cone ceiling $B(j^*)$ profile (`1 <= j* <= 1000`, `B(971) <= 10^{5.5193}`, relative cone width `10^{-458.0669}`).
- **[`WILD_AXIOMS_THEORY.md`](WILD_AXIOMS_THEORY.md)** + **[`wild_axioms_lab.py`](wild_axioms_lab.py)** — Stage 199 Wild-Axiom Stress Lab (`Assume -> Derive -> Sibling-Test -> Attack`):
  - **Experiment 1**: Axiom FD (`j* = 12, 13` exhaustive `3x+1` `0` survivors with `min(x0/U) = 755.50, 167.83`; falsified on `5x+1` cycles `13` and `17`).
  - **Experiment 2**: Axiom 2B-Mid (`(x, x+2)` 64-bit coalescence: `1997/2000` on `3x+1` [`45.95%` `> 2^20`] vs `1266/2000` on `3x-1` and `29/2000` on `5x+1`).
  - **Experiment 3**: Axiom PS (`|P(A)|/|A|` = `0.95–1.35` across closed cycles and open `3x+1` climbs; retired).
- **[`SURPLUS_IDENTITY_THEORY.md`](SURPLUS_IDENTITY_THEORY.md)** + **[`surplus_identity_lab.py`](surplus_identity_lab.py)** — Stage 200 Exact First-Dip Surplus Identity (`D*x0 + 2^{S+1}*m = c*W_{j*}`) & NAF Weight-3 Horizon:
  - **Experiment 1**: Exact closed-form ballot maximum $W_{\max}^{\text{ballot}}(j^*; q)$ (`j* = 1..30`) proving $m = 0$ (exact cycle forced) up to `j_cyc(3) = 14` (`j_cyc(5) = 25`).
  - **Experiment 2**: Exact surplus census on `3x + 5` (`10` survivors) and `5x + 1` (`2` survivors), separating `m = 0` cycles from `m >= 1` feeders.
  - **Experiment 3**: Congruence verification across all `12,465` tight `3x + 1` ballot words (`j* = 1..13`, `0` discrepancies, `min mod dist = 243` at `j* = 12`).
  - **Experiment 4**: NAF weight-3 first-dip horizon (`1,500` integers, `6 <= a <= 30`: `1500/1500` dip for `3x+1` [`0` survivors] vs `1101/1500` for `5x+1`).
- **[`NAF_SOLITON_SCATTERING.md`](NAF_SOLITON_SCATTERING.md)** + **[`naf_soliton_scattering_lab.py`](naf_soliton_scattering_lab.py)** — Stage 201 NAF Weight-3 Soliton Scattering & Secondary Surplus–Rhin Audit:
  - **Experiment 1**: Sector A (`2^a +/- 2^b + 1 -> j*=1`) & Sector B1 (`2^a + 2^b - 1`) exact decoupling (`j* == j_inf+(b)` for all `a >= S_inf+(b) + 1`, verified `b=2..25`, `0` errors).
  - **Experiment 2**: Sector B2 (`2^a - 2^b - 1`) `3x-1` negative-cycle shadowing (`b=6,7` in basin `1` shadowing up to `0.833*a`) and crash-dip (`27/27` dip, `0` survivors).
  - **Experiment 3**: `5x + 1` sibling test (`5/15` B1 & `7/15` B2 escape past `400` steps / `800` bits).
  - **Secondary Audit**: CF semiconvergent `j* >= 72,057,431,991` dominates Rhin `kappa = 13.3` (`j* >= 22`); second dip adds free `m_2` without bypassing W4.
- **[`STAGE202_CRASH_NAF4_LEAN.md`](STAGE202_CRASH_NAF4_LEAN.md)** + **[`stage202_crash_naf4_lab.py`](stage202_crash_naf4_lab.py)** + **[`SolitonSurplus.lean`](lean/CollatzCore/CollatzCore/SolitonSurplus.lean)** — Stage 202 Crash-State Relaxation, NAF Weight-4 Cascade, & Pure Lean 4 Verification:
  - **Experiment 1**: `2 * 3^k - c_cyc` (`1960/1960` dip, `0` survivors; 7/10 `c_cyc` locked to `j*=1 mod 4`) vs `2 * 5^k - c_cyc`.
  - **Experiment 2**: `3,608` canonical NAF `w = 4` integers (`s0=+1` `j*=1`; `1804/1804` `s0=-1` dip under `3x+1` vs escapes under `5x+1`).
  - **Experiment 3**: `2^90 - 2^45 - 2^c - 1` double-negative shadows (`j* <= 44`).
  - **Lean 4 Core**: 7 machine-checked theorems (`first_dip_surplus_identity`, `first_dip_cycle_forced`, `first_dip_cycle_forced_small_j`, `naf_sector_A_pos`/`neg`, `iterT_periodic`, `naf_sector_B1_decoupling`), `lean` `exit 0`, zero `sorryAx`.
- **[`STAGE203_NONCOMMUTATIVE_SEMIGROUP.md`](STAGE203_NONCOMMUTATIVE_SEMIGROUP.md)** + **[`noncommutative_semigroup_lab.py`](noncommutative_semigroup_lab.py)** — Stage 203 Swing A (Non-Commutative Inverse Semigroup, Twisted-Cuntz $C^*$-Algebra $\mathcal{A}_{q,c}$, & Sign-Flip Positivity Dichotomy):
  - **Experiment 1**: Twisted-Cuntz operator identities on $\ell^2(\{1,\dots,1000\})$ (`0` discrepancies across all `4` siblings), exact escape densities `(q-1)/(2q)` & `(q-2)/(2q)`, and $K_1$ interior cycle counts (`1`, `3`, `4`, `3`).
  - **Experiment 2**: Exact $\mathbb{Z}$-sign-flip unitary equivalence $J S_{+1} J = S_{-1}$ (`5,002` checks, `0` errors) and half-line decoupling (`6,680` branches, `0` crossings), proving Toeplitz positivity $P_+$ is the sole W2-breaking seam.
  - **Experiment 3**: Exact commutator translation law (`4,800` checks, `0` errors) & **Theorem NC1** across `10,195` inverse words (`3x+1`/`3x+5`/`5x+1`: `0` contracting positive axes; `3x-1`: `100%` of positive axes contracting), exposing `3x+5`/`5x+1` arithmetic cycles.
  - **Experiment 4**: Depth-2 constructible right-ideal partition (`4Z+1` vs `4Z+3`, `0` errors) and finite-box Mori scaling (`N = 100, 500, 2000`).
- **[`STAGE204_CRASH_RESONANCE.md`](STAGE204_CRASH_RESONANCE.md)** + **[`crash_resonance_lab.py`](crash_resonance_lab.py)** + **[`CrashResonance.lean`](lean/CollatzCore/CollatzCore/CrashResonance.lean)** — Stage 204 Swing B (2-Adic LTE Resonance Classification of Crash States, 6,500-Bit Spikes, & Lean 4 Certification):
  - **Experiment 1**: Exact 2-adic LTE classification across all 10 `3x-1` cycle elements (`14,206` seeds, `100%` dip, `0` errors): Class I `{41, 61, 91}` capped at `v_2 <= e+2`; Class II `{5, 7, 17, 25, 37, 55}` resonant only on `m == e` with exact post-spike formula `x_L`.
  - **Experiment 2**: Exact closed-form Mersenne-3 dip laws (`m=1..5`, `1,000` seeds, `100%` dip, `0` errors).
  - **Experiment 3**: `72/72` adversarial LTE spikes (`t=1..12`, up to `6,498` bits) dip cleanly in $O(L)$ (`avg(j*/L) = 2.29` at `t=12`).
  - **Experiment 4**: Sibling separation (`48/48` dip for `3x+1` vs `10/48` escape for `5x+1` via pole `-1/3`).
  - **Lean 4 Core**: 7 machine-checked infinite-$k$ theorems (`pow3_even_mod8`, `pow3_odd_mod8`, `crash_91/61/41_v2_cap`, `mersenne3_m1_dip`, `mersenne3_m2_even_dip`, `mersenne3_m2_odd_dip`), `lean` `exit 0`, zero `sorryAx`.
- **[`STAGE205_DUAL_BASE_POTENTIAL.md`](STAGE205_DUAL_BASE_POTENTIAL.md)** + **[`dual_base_potential_lab.py`](dual_base_potential_lab.py)** — Stage 205 Swing C (Global Dual-Base $(2,3)$ Carry Conservation & 2-Adic Capacitor Potential $\Phi_\alpha$):
  - **Experiment 1**: Theorems **C1** (constant pointwise climbing contraction `log2(3/2)-alpha`, `25,000` steps, `0` violations) and **C2** (`0/7,156` two-step non-decreases), `85.69%` 1-step contraction vs `50.00%` (`log2`) and sibling separation against `3x-1` / `5x+1`.
  - **Experiment 2**: Exact base-3 carry conservation (`20,000` ints, `0` errors), exact cycle carry-budget checks, and `0.00%` `#_2` injection for `3x+1` vs `50.01%` (`3x-1`), `66.67%` (`3x+5`), `41.69%` (`5x+1`).
  - **Experiment 3**: All-bits Lyapunov showdown killing Wild Axiom DB-1 (`46.66%–64.33%` vs `Phi_0.60` `85.69%`, `max_up_streak=1`).
- **[`STAGE206_SUM_PRODUCT_POINCARE.md`](STAGE206_SUM_PRODUCT_POINCARE.md)** + **[`sum_product_poincare_lab.py`](sum_product_poincare_lab.py)** + **[`CapacitorPotential.lean`](lean/CollatzCore/CollatzCore/CapacitorPotential.lean)** — Stage 206 Pure Lean 4 Capacitor Theorems, Poincaré Drop-Section Collapse, & Sum-Product Audit:
  - **Lean 4 Core**: Constructive machine-checked proof (`[propext, Quot.sound]`, zero `sorryAx`) of `capacitor_climb_exact` (`256 * Psi(syr x) = 243 * Psi x`), `capacitor_climb_lt` (**Theorem C1**), and `capacitor_no_two_ups` (**Theorem C2**) for all `Nat`.
  - **Experiment 1**: Poincaré drop-section $R : 4\mathbb{Z}+1 \to 4\mathbb{Z}+1$ (`P(R<x)=0.7138`, drift `-0.8309`, `0` errors) and sibling cycle collapse (`m = 1, 2`).
  - **Experiment 2**: Sum-product audit (`K+/max`, `Kx/max` Sidon-generic vs `11x–15x` $(3/2)$-dilate difference collision $\rho_{\text{diff}}$ reducing to $m$-circuit equations).
  - **Experiment 3**: Poincaré super-jump autocorrelation (`|Corr| <= 0.0032 < 0.6*SE`, iid streaks `0.2862 -> 0.0816 -> 0.0233`, identical across `3x+1`/`3x-1`/`3x+5`, killing `PJ-1`).
- **[`STAGE207_BOOLEAN_FOURIER.md`](STAGE207_BOOLEAN_FOURIER.md)** + **[`boolean_fourier_lab.py`](boolean_fourier_lab.py)** — Stage 207 Boolean Fourier / Walsh–Hadamard Analysis on $\{0, 1\}^m$:
  - **Experiment 1**: Exact **Theorem BF-1** light-cone junta cutoff (`t = 1..8` zero high-bit influence/Fourier mass, `0` violations) and MSB phase transition (`t=9` `Inf_12` jumps `0 -> 0.0200`, `t=32` reaches `d_bar/m = 0.4849`).
  - **Experiment 2–3**: Exact FWHT scaling across `m = 10..13` showing `3x-1`/`3x+5` completely invariant basins and `5x+1` escape saturate at `d_bar/m ~ 0.47–0.51`, `W<=2/Var -> 0.007–0.027` (Noise-Sensitivity Dual of Wall `W5`).
- **[`STAGE208_CARRY_CIRCUIT_CONTRAST.md`](STAGE208_CARRY_CIRCUIT_CONTRAST.md)** + **[`stage208_carry_circuit_lab.py`](stage208_carry_circuit_lab.py)** + **[`CircuitPinch.lean`](lean/CollatzCore/CollatzCore/CircuitPinch.lean)** — Stage 208 $\mathbb{F}_2[t]$ Carryless Contrast, 1-Circuit Divisibility Pinch (`L <= 5000`), & Lean 4 Certification:
  - **Experiment 1**: Exact $\mathbb{F}_2[t]$ `t+1` lexicographic descent (`4096/4096 -> 1`, `0` violations) vs `t^2+1` (`0/4096 -> 1`, `799` cycles) and `t^2+t+1` (`248/4096 -> 1`, `641` cycles); `8.4x` FWHT carry scrambling (`W<=2/Var = 0.3514` vs `0.0417`).
  - **Experiment 2**: Exact 1-circuit pinch $D m = c(2^{k-1}-1)$ (`L=1..5000`, `0` errors): `1` hit/cycle for `3x+1` `(1,2,1)`, `1` for `3x-1` `(2,2,5)`, `6` hits/`3` cycles for `3x+5`, `2` hits/`2` cycles for `5x+1`.
  - **Lean 4 Core**: Constructive machine-checked proofs (`[propext, Quot.sound]`, zero `sorryAx`) of `one_circuit_divisibility_pinch` and `one_circuit_gap_upper`.
- **[`STAGE209_COALESCENCE_AUDIT.md`](STAGE209_COALESCENCE_AUDIT.md)** + **[`coalescence_audit_lab.py`](coalescence_audit_lab.py)** — Stage 209 Log-Checked Audit of `Axiom 2B-Mid` (Two-Point Coalescence):
  - **Experiment 1 & 3**: `High(>2^20)` vs `Low(<=2^20)` merge split across `2,000` 64-bit `(x, x+2)` pairs (`43.70%` vs `42.20%`, `z = +0.96` `J`-identical, `S_high(t)` tracking Petojević–Tamura ~`t^{-1/2}`); `3x+5` `HighMerge = 0.00%` (`5 \nmid 2*3^a`).
  - **Experiment 2**: Exact `c*(Wu - Wv) == 2*3^a` identity and 1-to-1 `J`-twin bijection `x <-> 2^{14} - 2 - x` (`526 == 526` merges mod `2^{14}`, `0` errors), closing `Axiom 2B-Mid` cleanly under Wall `W2`.
- **[`STAGE210_TAG_MANE_COHOMOLOGY.md`](STAGE210_TAG_MANE_COHOMOLOGY.md)** + **[`stage210_tag_mane_lab.py`](stage210_tag_mane_lab.py)** — Stage 210 De Mol (2008) 2-Tag Systems, Non-Local Mañé–Aubry Excess Potential, & Exact Cramér–Lundberg Root $\theta^* = 1$:
  - **Experiment 1**: Exact `a^n -> a^{f_q(n)}` (`0` mismatches, `n=2..150`) across `q in {3,5,7}` and `468`-rule exhaustive small-tag scan (`n=2..26`) isolating `('bc', 'aaa')` (`300` tag steps) as unique non-trivial expanding halter (`Wall W5`).
  - **Experiment 2**: Exact Bellman check (`0` errors) for $M_{q,c}(x) = \sup_{n\ge 0}(n\log_2 q - S_n(x))$ across `10,000` odd ints (`3x+1`: `10k` finite; `3x-1`: `10k` `pos_cyc`; `3x+5`: `10k` finite; `5x+1`: `394` finite / `9,606` escaped), corrected Lyapunov bound (`0` violations), and `x+2^{14}` non-locality (`r = 0.7157`).
  - **Experiment 3**: Exact Cramér–Lundberg root $\theta^* = 1$ ($2^{\theta+1} - 3^\theta = 1$, empirical `theta_hat = 0.9440` across `10,000` 64-bit odd ints) and `Walls W3/W4` non-constructivity closure.
- **[`STAGE211_ELECTRICAL_MARTIN.md`](STAGE211_ELECTRICAL_MARTIN.md)** + **[`stage211_electrical_martin_lab.py`](stage211_electrical_martin_lab.py)** — Stage 211 Route 1 (Electrical Network, Critical $\theta^* = 1$ Harmonic Defect, & Martin Boundary):
  - **Experiment 1–3**: Exact deterministic window defect `+0.6672` (`3x+1`) vs `-0.6670` (`3x-1`) vs `+2.3330` (`3x+5`) matching pole+covariance theory (`< 1e-9`), backward-tree $\mu_q(\alpha) = q^{\alpha-1}/(2^\alpha - 1)$ ($\mu_3 < 1$ on `(1, 2)` vs $\mu_5 > 1$) Kirchhoff phase transition (`2.77x -> 43.63x`), and functional Martin multiplicity (`2` vs `4`/`7`) meeting `Walls W2/W4`.
- **[`STAGE212_YU_ABC_CYCLES.md`](STAGE212_YU_ABC_CYCLES.md)** + **[`stage212_yu_abc_cycles_lab.py`](stage212_yu_abc_cycles_lab.py)** — Stage 212 Route 2 (Simultaneous Yu 2-Adic + Archimedean Baker & Effective $abc$ Audit on Wall W3):
  - **Experiment 1–3**: Steiner 1-circuit $q_{\mathrm{abc}} \to 2.70951$; exact 120-digit CF proof that $\varepsilon = 0.05$ $abc$ (`a >= 15,601`) and sub-exponential RST $abc$ (`a >= 10,781,274`) become exponentially weaker than Baker/Rhin (`a^{-13.3}`); and `160,800`-pair Kunrui Yu audit (`max ratio = 1.4248`) closing $O(1)$-block $L \to \infty$ routes under `Wall W3`.
- **[`STAGE213_BARINA_CYCLE_BOUND.md`](STAGE213_BARINA_CYCLE_BOUND.md)** + **[`CycleChainG2.lean`](lean/CollatzCore/CollatzCore/CycleChainG2.lean)** — Stage 213 Route 3 (Barina $2^{71}$ $L$-Circuit Certification & Pure Lean 4 Block Chain Proofs):
  - **Certification & Lean 4 Core**: `beast_a_g3_cert.py prove 7 9 71` certifies **no nontrivial positive Collatz $L$-circuit for $L \le 113$** (`>= 114` minima, beating Hercher `91` and external Lean RL `94`), plus `9` pure Lean 4 (`zero Mathlib`, `[propext, Quot.sound]` only) theorems in `CycleChainG2.lean` (`exit 0`).
- **[`STAGE214_RUELLE_FREDHOLM.md`](STAGE214_RUELLE_FREDHOLM.md)** + **[`stage214_ruelle_fredholm_lab.py`](stage214_ruelle_fredholm_lab.py)** — Stage 214 Path B1 (Ruelle Zeta / Fredholm Determinant & Spectral Wall `W2`/`W4` Audit):
  - **Experiment 1–3**: Exact $J$-conjugacy `J M_{3,+1} J == M_{3,-1}` (`0.00e+00`) on $\mathbb{Z}_{\mathrm{odd}}/2^m\mathbb{Z}$ (**Theorem SW2** / `Wall W2`), exact integer Fredholm cycle factorization (`0.00e+00`) invariant under Stage 211 gauge (`<= 1.78e-15`), and subcritical `3x+5`/`5x+1` cycles closing `Wall W4`.
- **[`STAGE215_G3_RECORD_PUSH.md`](STAGE215_G3_RECORD_PUSH.md)** + **[`CycleChainG3.lean`](lean/CollatzCore/CollatzCore/CycleChainG3.lean)** + **[`SYNTHESIS_215.md`](SYNTHESIS_215.md)** — Stage 215 Path A (`G_3` Cache Fill, `plan 8 10 71 -> L <= 116`, Lean 4 `CycleChainG3.lean`, & 215-Stage Synthesis):
  - Computed `5` new `G_3` widths (`88, 89, 142, 143, 231`) verified (`31` widths `<= 250`, `0` mismatches via `g3_second_check.py`), mapped missing `10` widths `[370..2482]` needed to reach `L <= 116`, compiled `8` pure Lean 4 3-block theorems (`[propext, Quot.sound]`), and synthesized all verified records + `Walls W1–W5` in `SYNTHESIS_215.md`.
- **[`STAGE216_CARRY_DIVISIBILITY.md`](STAGE216_CARRY_DIVISIBILITY.md)** + **[`stage216_carry_divisibility_lab.py`](stage216_carry_divisibility_lab.py)** — Stage 216 Core `W3/W4` Audit (`(2^b - 3^a) | c * W(v)` & Carry Dispersion):
  - **Experiment 1–3**: Decomposed `62` primitive cycles (`|c| <= 49`, `48.4%` at `D_red = 1`, giant accidents up to `D_red = 271,922,921,473` at `c=+23`) and computed exact $W(\mathbf{v}) \bmod D$ spectra up to `(20,12)` (`N = 75,582`), confirming Poisson dispersion $\chi^2 / (D-1) \in [0.705, 1.001]$ and $L^1$ discrepancy `(0.71–0.79) * sqrt(N)` (`Wall W4`).
- **[`STAGE217_CARRY_COMPLEX_RING.md`](STAGE217_CARRY_COMPLEX_RING.md)** + **[`stage217_carry_complex_lab.py`](stage217_carry_complex_lab.py)** + **[`CarryComplex.lean`](lean/CollatzCore/CollatzCore/CarryComplex.lean)** — Stage 217 The Carry-Complex Ring $\mathfrak{C}_{a,b} = \mathbb{Z}[\iota]/(\iota^b - (\iota+1)^a)$ & Carry-Lens Rigidity (`Wild Axiom C-1`):
  - **Experiment 1–3**: Exact $\mathbb{Z}[t]$ polynomial cycle telescoping (`0` errors across `13` cycles), base-`0` sign split (`C_0(0) = 1` vs `0` vs `3`), Aberth–Ehrlich roots (`max rel|g| <= 1.92e-15`) placing `40–67%` inside Contracting Lens $\mathcal{D}$ (`14/27` at `(27,17)`), and Carry-Lens Defect separating cycles (`<= 1.08e-8`) from 64-bit `3x+1` orbits (`min = 0.0290`).
  - **Lean 4 Core**: `7` pure Lean 4 (`zero Mathlib`, `[propext, Quot.sound]`) theorems (`carry_step_eval`, `carry_at_zero`, `carry_zero_sign_split`, `carry_step_telescope`, `carry_cycle_telescope`, `carry_complex_root_law`, `carry_cycle_at_two`), `exit 0`.
- **[`STAGE218_GOLDEN_CARRY_AUTOMATON.md`](STAGE218_GOLDEN_CARRY_AUTOMATON.md)** + **[`stage218_golden_carry_lab.py`](stage218_golden_carry_lab.py)** + **[`GoldenCarry.lean`](lean/CollatzCore/CollatzCore/GoldenCarry.lean)** — Stage 218 The Golden-Ratio Carry-Drain Law in $\mathbb{Z}[\phi]$, the `101`-Forbidden Carry Automaton, & Carry-Jet Tower:
  - **Experiment 1–3**: Forced `(1 + t)` prefix & `0 / 55,000` `101` carries (vs `42.7%` in `5x+1`), exact $\mathbb{Z}[\phi]$ carry-drain identity (`0` errors at $\phi$ and $1 - \phi$; $k \ge 2$ monotonicity `0` violations; $\rho_\phi < \phi^{-2}$), Carry-Jet $t = 2$ derivative (`0 / 13` errors), and `101`-avoidance lens compression at $\tau_-$.
  - **Lean 4 Core**: `8` pure Lean 4 (`zero Mathlib`, `[propext, Quot.sound]`) theorems (`carryStep_le_one`, `carry_forced_c1`, `carry_no_101`, `golden_poly_zero`, `golden_carry_unit`, `golden_step_drain`, `golden_drain_telescope`, `golden_cycle_identity`), `exit 0`.
- **[`STAGE219_MBONACCI_SPECTRUM.md`](STAGE219_MBONACCI_SPECTRUM.md)** + **[`stage219_mbonacci_spectrum_lab.py`](stage219_mbonacci_spectrum_lab.py)** + **[`MBonacciSpectrum.lean`](lean/CollatzCore/CollatzCore/MBonacciSpectrum.lean)** — Stage 219 The Infinite $m$-Bonacci Carry-Spectrum $\mathfrak{B}_\infty$ ($\beta_m^m(2-\beta_m)=1$), Exact Cycle Sign-Flip Law, & Galois-Conjugate $\bar{\phi}$ Dynamics:
  - **Experiment 1–3**: Forced trailing-ones carries (`0 / 20,001` violations), Tribonacci $m = 3$ zero-bias climbing + strict $k \ge 2$ drops (`0 / 15,000` violations), exact $m = 2..12$ sign-flip identity + `Decimal(60)` `B - O(1)` balance crossover (`win: 1% -> 67%`), and exact integer Golden-Norm + exponential conjugate approximation $|\widehat{C}_x(\bar{\phi}) - \phi^{-2} P_x(\bar{\phi})| < \phi^{1-k}$ (`0 / 15,001` violations).
  - **Lean 4 Core**: `7` pure Lean 4 (`zero Mathlib`, `[propext, Quot.sound]`) theorems (`geomSum_mul_sub_one`, `mbonacci_unit_law`, `mbonacci_step_defect`, `mbonacci_cycle_telescope`, `mbonacci_cycle_sign_flip`, `carryAt_ones_stay_one`, `forced_trailing_ones_carries`), `exit 0`.
- **[`STAGE220_EISENSTEIN_RESULTANT.md`](STAGE220_EISENSTEIN_RESULTANT.md)** + **[`stage220_eisenstein_resultant_lab.py`](stage220_eisenstein_resultant_lab.py)** + **[`EisensteinCarry.lean`](lean/CollatzCore/CollatzCore/EisensteinCarry.lean)** — Stage 220 Universal Collatz Imaginary Unit ($\omega = e^{2\pi i/3}$ in $\mathbb{Z}[\omega]$), Carry-Complex Resultant Norm Law, $\mathbb{F}_2[t]/\mathbb{F}_3[u]$ Cohomology, & Two-Step MSB Carry Floor (`4.022s`, `exit 0`, zero errors):
  - **Eisenstein Rotation Ring $\mathbb{Z}[\omega]$**: mod-3 popcount & $\omega^k P_{T(x)}(\omega) = P_q(\omega) P_x(\omega) + c + (\omega - 2) C_x(\omega)$ across `12,000` odd ints (`10k` small + `2k` 64-bit) & all `4` siblings (`0` errors; `64b max |P_x(w)|/(B+1) = 0.1775`), exact `pi_7` divisibility & $7 \mid \mathcal{N}(c W_{\mathbf{v}}(\omega))$ across `13` real cycles + `10` folded `2b \equiv a \pmod 6` periods + `10` natural primitive `|c| <= 49` hits, and phase separation (`Wall W2` broken, `Wall W4` uniform `mod pi_7`).
  - **Bareiss Carry-Complex Resultant & Cohomology**: $c^b \mathrm{Res}_t(G_{a,b}, W_{\mathbf{v}}) = (2^b - 3^a)\mathrm{Res}_t(G_{a,b}, K_{\mathbf{v}})$ and $K_{\mathbf{v}}(t) - G_{a,b}(t)\Delta_{x_0}(t) = x_0 Q_{a,b}(t) - U_{\mathbf{v}}(t)$ across all `9` nontrivial `3x+c` cycles (`0` errors; `(10,6)` `6` spurious `D | Res(G, W)` hits), plus $\mathbb{F}_2[t]$ and $\mathbb{F}_3[u]$ inversions (`0` errors).
  - **Two-Step MSB Carry Floor & Lean 4 Core**: `0 / 55,000` violations on `3x+1` (`high_branch=31,463`, `low_branch=23,537`, contrasting `3x-1` and `3x+5` `1`-fail cases at `x=1`), $\sum \mu_i C_{x_i}(\tau_*) = c/(2-\tau_*)$ (`max_rel_err=1.79e-14`), and `11` standalone Lean 4 theorems (`exit 0`, `[]` / `[propext]` / `[propext, Quot.sound]`, zero `Classical.choice`, zero `sorryAx`).
- **[`FIVE_WALL_LOCK_MANIFESTO.md`](FIVE_WALL_LOCK_MANIFESTO.md)** + **[`STAGE221_JANUS_HOLONOMY.md`](STAGE221_JANUS_HOLONOMY.md)** + **[`stage221_janus_holonomy_lab.py`](stage221_janus_holonomy_lab.py)** + **[`JanusHolonomy.lean`](lean/CollatzCore/CollatzCore/JanusHolonomy.lean)** — Stage 221 The Five-Wall Lock Manifesto & The Illegal Janus Horizon-Splice / Cooper-Pair Carry Calculus (`3.640s`, `exit 0`, zero errors):
  - **221-Stage Five-Wall Lock Manifesto**: Proves why every classical mathematical branch stops short at `W1–W5` and formulates the post-classical **Janus Splice Fixed-Point Problem** at $a \ge 114, B_{\min} \ge 71$.
  - **Fermionic Cooper-Pair Quantization**: `0 / 55,000` violations of Pauli exclusion (`kappa_j in {0,1}`), bottom anchor (`1,1`), `No 101`, and `No 010` (`L_m >= 2`, `G_m >= 2`, `N_pkt <= (B+4)//4`), sharply separating `3x+1` from `3x-1` (`100%` anchor fail), `3x+3/5/7` (`23.62–47.80%` bosonic pile-up; `4/17` steps on `187, 347`), and `5x+1` (`97.30%` breaks).
  - **Illegal Janus Bit-Reversal Mirror & Lean 4 Core**: `(qx+c)^rev == T(x)^rev` (`0` errors on `12k` odd ints $\times$ `4` siblings), non-canceling cycle denominator `D_Janus = (q^rev)^a 2^(b - d_q a) - 1` (`0` errors across all `13` real cycles and all `62` primitive `|c|<=49` cycles), `0/200` `a=41` 64-bit splice hits, and `8` pure Lean 4 theorems (`exit 0`, `[propext]` / `[propext, Quot.sound]`, zero `Classical.choice`, zero `sorryAx`).
- **[`STAGE222_TERNARY_BABY_LOCK.md`](STAGE222_TERNARY_BABY_LOCK.md)** + **[`stage222_ternary_baby_lock_lab.py`](stage222_ternary_baby_lock_lab.py)** — Stage 222 The Ternary Baby Lock (about 10 s, `exit 0`, zero errors, needs numpy; neither conjecture is proved):
  - **Audit of Stage 221**: the carry laws hold on negative integers, including the cycles $-1, -5, -17$ (zero failures), and the Janus equation is a telescoped identity; neither can forbid a cycle.
  - **Erdős's ternary conjecture as test bed**: dictionary to Collatz via the isometry $h(k) = (4^k-1)/3$; prior work of Yu (2026, $N^{\alpha-\delta}$ by Fourier decay) and Brussel (2006, fixed point $-1/2$); the five members $1, 4, 256, -1/2, -1/8$ of $\Sigma$ among $\pm 2^n$, $|n| \le 5000$, four of them from the identities behind the Collatz cycles.
  - **Measurements and ceiling**: valuation ceiling $V(L) - L \in [-4, +9]$ for $L \le 46$; the log-Cantor set $T_K$ has a heavier Fourier tail than a random set of the same shape ($K \le 16$); a pointwise Fourier bound cannot beat $N^{0.4608}$ or see more than $1.46$ times past the horizon.
- **[`STAGE223_SECOND_ZERO.md`](STAGE223_SECOND_ZERO.md)** + **[`stage223_solenoid_soliton_lab.py`](stage223_solenoid_soliton_lab.py)** — Stage 223 The Second Zero (about 10 s, `exit 0`, zero errors, pure Python; neither conjecture is proved):
  - **Completion on the solenoid**: two-sided ternary words; doubling has kernel $\{0, \tau\}$ with $\tau = \dots 111.111\dots$; exclusion lemma (of the two halves of a point at most one has digits in $\{0,1\}$).
  - **Vacua and solitons (proved)**: the 2-power torsion in $\{0,1\}^{\mathbb{Z}}$ is $0$, $\tau$, $(01)^{\mathbb{Z}}$, $(10)^{\mathbb{Z}}$; every dyadic 0/1 point is a finite core between two of these; values $\pm 2^n 3^a$ force $n \ge -3$.
  - **Census**: 10 classes for $-40 \le n \le 6000$; cores $1, 4, 256$ over $\bar 0$ and charges $1, 2, 64$ over $\overline{01}$. The sector $\bar 0 \mid \bar 0$ is Erdős's conjecture and stays open.
- **[`STAGE224_TRANSFER_AND_NOGO.md`](STAGE224_TRANSFER_AND_NOGO.md)** + **[`stage224_local_symmetry_nogo_lab.py`](stage224_local_symmetry_nogo_lab.py)** — Stage 224 The Sector Transfer, and No Third Local Symmetry (about 8 s, `exit 0`, zero errors, pure Python; neither conjecture is proved):
  - **Transfer (proved)**: $d = u + Su - \tau$ maps the alternating sector bijectively onto balanced ternary words obeying a parity grammar $G$, with charge times 4; the alternating census $-2, 0, 1, 6$ is "$2^m$ obeys $G$ for $m = 0, 2, 3, 8$".
  - **No-go theorems**: a map acting on charge by an affine rule is a shift; local rules with a charge rule modulo $M$ are classified by one number $g(F)$ and are blind; no local law of the $(2,3)$ sheet forbids a 0/1 row.
- **[`STAGE225_SPLIT_BASE.md`](STAGE225_SPLIT_BASE.md)** + **[`stage225_split_base_lab.py`](stage225_split_base_lab.py)** — Stage 225 The Twist, Base −3, and the Split Base 3j (about 16 s, `exit 0`, zero errors, pure Python; neither conjecture is proved):
  - **Twist (proved)**: flipping the odd digits turns the alternating sector into Erdős's problem in base $-3$, whose solutions are $1$, $-2$, $64$ ($n \le 6000$); this accounts for all 10 soliton classes of Stage 223.
  - **Both charges (proved reduction)**: a word whose base-3 and base-$(-3)$ values are both powers of two is `1` or `11` unless a power of two has base-9 digits in $\{0,1\}$ (checked for $n \le 10^{18}$).
- **[`STAGE226_ROOT_CLUSTERING.md`](STAGE226_ROOT_CLUSTERING.md)** + **[`stage226_root_clustering_lab.py`](stage226_root_clustering_lab.py)** — Stage 226 2-adic Root Clustering Around ±3, and the Second-Operator Audit (about 14 s, `exit 0`, zero errors, pure Python; neither conjecture is proved):
  - **Concentration (proved)**: because a 0/1 polynomial is small at $\pm 1$, all of $v_2(P(\pm 3))$ except $\log_2(D+1)$ sits on at most $\log_2(D+1)$ roots in $\mathbb{C}_2$; this locates the valuation and does not bound it.
  - **Second operator**: none closes a family in the range searched; $64 = (9-1)^2$ with one carry.
- **[`STAGE227_CLUSTER_FACTOR.md`](STAGE227_CLUSTER_FACTOR.md)** + **[`stage227_cluster_factor_lab.py`](stage227_cluster_factor_lab.py)** — Stage 227 The Cluster Factor, Root-of-Unity Probes, and the Liouville Gap (neither conjecture proved; lab `exit 0`, 29 checks):
  - Probe theorem at every prime (proved): with the root of unity `omega(g)` in `Z_p` as probe, `sum_k min(v_k, t_p) <= phi(e) log_p(D+1)`; this corrects Stage 226, whose concentration theorem is not special to `p = 2`.
  - Probes with bounded values are roots of unity (Kronecker), so the method sees depth at most `t_p = v_p(g^(p-1) - 1)`; a gain below the Liouville exponent restates the conjecture.
  - 147 near-record words (`L <= 38`): the cluster is one root in `Q_2` plus often the exact root `-1`; no bias against controls.
  - Sibling census: `11^n` in `C` for `n = 0, 2, 6`; `13^n` and `271^n` for `n = 0, 1, 3`.
  - Powers of 0/1 words (proved): exponents `m = 2 mod 3` never stay in `C`; cubes of odd repunits always do (`13^3`, `11^6`); `256 = 4^4` is the only fourth power found.
- **[`STAGE228_COLLATZ_PORT.md`](STAGE228_COLLATZ_PORT.md)** + **[`stage228_collatz_port_lab.py`](stage228_collatz_port_lab.py)** — Stage 228 The Second Zero and the Scale Lemma, Ported to Collatz (neither conjecture proved; lab `exit 0`, 37 checks):
  - Dictionary on the 2-adic solenoid: vacuum classes, linear action, the kernel of tripling, siblings as sectors, periodic points of the lifted map.
  - Negation (bit complement) conjugates `3x+1` to `3x-1` and preserves the whole structure (proved), so no statement of this kind excludes cycles.
  - The Stage 223 mechanism ports to the lock where tripling makes no carry (no two adjacent ones): exclusion lemma with one exceptional family, vacua, depth bound; `3^n` lies in it only for `n = 0, 2, 4` (`n <= 4000`).
  - Scale lemma on the cycle polynomial: empty for `p >= 5`; `1015513 = 71 * 14303` is not prime.
- **[`STAGE229_PRIME_ORTHANT_AXIOMS.md`](STAGE229_PRIME_ORTHANT_AXIOMS.md)** + **[`stage229_prime_orthant_lab.py`](stage229_prime_orthant_lab.py)** — Stage 229 Subtraction-Free Prime-Orthant Directed Topology ($\mathfrak{T}_{\mathcal{P}}$) (`0.637s`, `exit 0`, zero errors):
  - **Axioms P1–P2**: Positive prime orthant $\mathcal{P} = \mathbb{Z}_{\ge 0}^{(\mathbb{P})}$ eliminates negative cycles (`18`) and rational denominator cycles (`43`) simultaneously (`0/20,000` orthogonal surgery fails on `3x+1`; `61/62` nontrivial `3y+1` loops breach $\mathcal{P}$, vs `3/3` inside $\mathcal{P}$ for `5x+1`).
  - **Axioms P3–P5**: Exact telescoping (`max_H_err = 4.44e-15`, `max_radH_err = 5.33e-15`) proves the Anti-Linearity Theorem (`Wall W3`); canonical cycles all have bipartite incidence rank `b_1 = 0` (`vs mean b_1 = 3.56` on 40-bit `a=41` open orbits); and the 1-stage kill gate rejects single-edge 1-forms $\Omega_1, \Omega_2, \Omega_3$ as standalone `W3` locks.
- **Stage 230 (`STAGE230_KT_COLLATZ_PROOF.md`, `stage230_kt_incompressibility_lab.py`)**: Post-classical **Levin-$Kt$ Inversion of Wall W3** (`Axiom Kt-W3`).
  - **Conditional Theorem**: Baker–Yu height bounds (`x_min = O(a^{14.3})`) yield `poly(a)`-time forward compression `Kt_3(v) <= 15.3 log2(a) + C_0`, while `Axiom Kt-W3` gives `Kt_3(v) >= (log2 3) a` (or weakly `(log2 a)^2`) for primitive solutions of `W(v) = 0 (mod 2^b - 3^a)`, crossing at `a* <= 723` (`C_0 <= 1000`) and contradicting Stage 213's `a >= 2.056e20` (`4.33x` weak-margin).
  - **Computational Stress Test**: `62` primitive `3x+c` cycles all have `a <= 26 < 57`; `60,506` near-critical low-`Kt` primitive compositions across `10` shapes up to `(b, a) = (105, 66)` produce `0` modular hits (`total_errors=0`).
- **Stage 231 (`STAGE231_ALGORITHMIC_SECOND_LAW.md`, `stage231_algorithmic_second_law_lab.py`)**: Unified **Algorithmic Second Law of Collatz** (`Axiom Kt-Collatz`) closing **both** nontrivial cycles and divergent orbits conditionally.
  - **2-adic Proof-of-Work Equivalence**: Divergent tails $x_a \ge x_0'$ ($L_0'$-bit unsigned seed) require mining $\Psi_a(\mathbf{v}) = (-3^{-a}W(\mathbf{v})) \bmod 2^{b_a} = x_0'$ against irreversible combinatorial fuel burn `delta_div(3) = 0.079319` bits/odd-step (`12.607x L_0'` ceiling; vs `delta_div(5) = 0`), collapsing any infinite tail at $a = 2^{L_0'}$ to `Kt_3(v) <= 3 log2(a) + C_1 < (log2 a)^2`.
  - **Verified Experiments (`1.317s`, `total_errors=0`)**: `50,000` odd seeds (`max ratio 7.800x`, `6.250x` for `L0>=10`), high-glide & Mersenne audits (`100%` below `12.607x L0`), `52,452` sub-critical low-`Kt` 2-adic PoW compositions across `8` shapes up to `(126, 80)` (`0` hits, `109`-bit chasm), and `3x+1` (`50/50 -> 1`) vs `5x+1` (`37/50` diverged `+48.32` bits, `0.509`-bit fuel burn).
- **Stage 232 (`STAGE232_DUAL_BASIS_DISPERSER.md`, `stage232_dual_basis_disperser_lab.py`)**: **Dual-Basis Arithmetic Dispersers (`G_{a,b}^{(r,q)}`), Range-Avoidance (`Avoid`), & Universal `(r, q)` KL-Fuel Law**.
  - **Unconditional ZFC Primitive + Reverse Bridge**: Closes Stage 231's `Kt`-image trap (`v_trap` lies at `-1 mod 2^{a-1}`, disjoint from `[1, 2^{L_0})`), proves $G_{a,b}$ is $O(a^2)$ injective, forward-Collatz invertible, positively stretching (`+0.079319 a` bits), with exact lower-cone causality (`100%`) and `-3^{-(i+2)}` upper diffusion (`50.60%`); proves any divergent orbit gives an `O(a^2)` explicit `Hit-Prefix` witness (`2^{-0.0791 a}` sparse); derives $\delta_{\mathrm{bits}}(r, q) = \log_r(q)\, D_{\mathrm{KL}}(1/\log_r q \,\|\, (r-1)/r)$.
  - **Verified Experiments (`0.871s`, `total_errors=0`)**: `3,000/3,000` round-trips exact; `1,500`-sample SAC (`100.00%` lower, `50.60%` upper); `100/100` bounded on `(2,3),(3,4),(3,5),(5,7)` vs `80%`/`73%`/`29%` escapes on `(2,5),(3,7),(5,9)`; `prng_ones -> 0.5057` at `a=100`.
- **Stage 233 (`STAGE233_BOUNDED_ARITHMETIC_AVOID.md`, `stage233_bounded_arithmetic_avoid_lab.py`)**: **Bounded Arithmetic (`PV_1`/`dWPHP`), Krajíček $\tau$-Formulas & `Levin-Kt` Cycle Inversion** (citing Bernstein–Lagarias 1996 and Lagarias–Weiss 1992 cleanly).
  - **Novel TCS Core**: `y_k = (4^k-1)/3` proves `dWPHP(G_{a,b})` inside `PV_1` (`100/100` constructive misses, `+7..+54` shift surplus), isolating all-prefix Krajíček $\tau_{a,L_0}$ (`32/32`, `128/128`, `512/512`, `2048/2048` odd seeds verified at `L_0=6..12`) and `T_PV / (a log2 a) <= 14.04` forward runtime for `a^{14.3}` cycle seeds (`0.154s`, `total_errors=0`).
- **Stage 234 (`STAGE234_DIRECTED_ORTHANT_DIHOMOTOPY.md`, `stage234_directed_orthant_dihomotopy_lab.py`)**: **Directed Algebraic Topology (`d-space`/`Dihomotopy`) on $\mathcal{P}_{\ge 5}$ — KILLED IN 1 STAGE (`SMALL_SCALE_ARTIFACT`)**.
  - **Honest Kill Gate (`1.013s`, `total_errors=0`)**: Metric & `2,501/2,501` step orthogonality verified, but `50/50` synthetic 40-bit adjacent-coprime cyclic walks (`a=41`) automatically generate `mean_b1 = 34.32` (`mean_E = 55.10`, `mean_F2 = 74.70`), matching open 40-bit orbits (`mean_b1 = 50.16`) — proving the `b_1=0` separation on `62` small `3x+c` loops was a small-scale artifact collapsing to `Wall W3`. **Closed.**
- **Stages 235A & 236 (Fable `e0ff0fe`: `STAGE235_TAU_HORIZON_DEPTH.md`, `STAGE236_KT_W3_ATTACK.md`)**: **Horizon, Constant-Depth Closure & `Axiom Kt-W3` Refutation** (`2.3s` + `1.529s`, `total_errors=0`):
  - **Retirements**: Lemma A proves $\tau_a(x_0)$ holds iff eventually periodic (passes `3x+5` by `1355`), $\mu_d(L_0) \sim 2^{-(1-\alpha_d)L_0}$ decays below `1` for all `d <= 8`, and Theorem 3 + Crandall–Eliahou `M3` (`3..194` seeds for `a=12..32`) prove `Axiom Kt-W3` is equivalent to finite cycles (`G1/G2` fail). Fixes census (`62 -> 65`, `max_a = 41` with two `3x+29` cycles at `(41, 65)`).
- **Stages 235B & 237 (Gemini 4 Carbon: `STAGE235_PHANTOM_CARRY_BICONE.md`, `STAGE237_BOUNDARY_CARRY_SEMIRING.md`)**: **Non-Ring Carry Algebras & 1-Stage Kill Gates** (`2.454s` + `2.301s`, `total_errors=0`):
  - Stage 235B built the distributive Phantom-Carry Bicone ($K_0^{\mathrm{ring}} = \{0\}$) and killed cross-fiber `gcd`/Zsigmondy chords (`SMALL_SCALE_ARTIFACT`). Stage 237 fixed multiplicativity via $\mathbb{Z}_{\ge 0}[X]$ 2-cocycle semiring $\mathcal{W}'$ (`2,000/2,000`) and Bit-Boundary Orthogonality (`12,000/12,000`), killing 1-step `(3,+1)` coboundaries against synthetic 40-bit walks (`Theorem B-4`).
- **[`OPEN_GROUND_MASTER_TABLE.md`](OPEN_GROUND_MASTER_TABLE.md)**: Consolidated master table of the **7 genuine open grounds** post-Stage 237 (`G_3/G_4 -> L <= 116+`, non-linear Krasikov–Lagarias LP, `{1,2,3}` rotations, Tao Remark 1.16, iterated $m \ge 2$ bit-boundary XOR, $m$-block simultaneous Diophantine geometry, and multinomial $u^m$ powers).

## Usage

Run all experiments in any script:

```bash
python3 topology-lab/conjugacy_2adic.py
python3 topology-lab/basin_boundary.py
python3 topology-lab/syracuse_3adic.py
python3 topology-lab/resonance_2q_adic.py
python3 topology-lab/climb_steepness.py
python3 topology-lab/entropy_barrier.py
python3 topology-lab/deterministic_bounds.py
python3 topology-lab/beast_a_circuits.py
python3 topology-lab/beast_a_deep.py
python3 topology-lab/beast_b_obstruction.py
python3 topology-lab/complex_transfer.py
python3 topology-lab/complex_spectral.py
python3 topology-lab/beast_a_2adic_cert.py
python3 topology-lab/global_wall_lab.py
python3 topology-lab/final_wall_research.py
python3 topology-lab/mahler_ifs_lab.py
python3 topology-lab/adelic_entropy_lab.py
python3 topology-lab/siegel_numen_lab.py
python3 topology-lab/beast_b_frontier_lab.py
python3 topology-lab/global_carry_lab.py
python3 topology-lab/dual_carry_amplifier_lab.py
python3 topology-lab/horizon_seal_lab.py
python3 topology-lab/global_carry_synthesis_lab.py
python3 topology-lab/soliton_topology_lab.py
python3 topology-lab/kl_scale_lab.py
python3 topology-lab/beast_a_audit.py
python3 topology-lab/beast_a_second_impl.py
python3 topology-lab/global_carry_attempt_lab.py
python3 topology-lab/global_carry_stage24_lab.py
python3 topology-lab/kl_asymptotics_lab.py
python3 topology-lab/averaged_carry_lab.py
python3 topology-lab/ballot_equidist_lab.py
python3 topology-lab/tilted_syracuse_lab.py --max-n 15
python3 topology-lab/wall_breaker_lab.py
python3 topology-lab/stage196_audit.py
python3 topology-lab/cone_lattice_lab.py
python3 topology-lab/wild_axioms_lab.py
python3 topology-lab/surplus_identity_lab.py
python3 topology-lab/naf_soliton_scattering_lab.py
python3 topology-lab/stage202_crash_naf4_lab.py
python3 topology-lab/noncommutative_semigroup_lab.py
python3 topology-lab/crash_resonance_lab.py
python3 topology-lab/dual_base_potential_lab.py
python3 topology-lab/sum_product_poincare_lab.py
python3 topology-lab/boolean_fourier_lab.py
python3 topology-lab/stage208_carry_circuit_lab.py
python3 topology-lab/coalescence_audit_lab.py
python3 topology-lab/stage210_tag_mane_lab.py
python3 topology-lab/stage211_electrical_martin_lab.py
python3 topology-lab/stage212_yu_abc_cycles_lab.py
python3 topology-lab/stage214_ruelle_fredholm_lab.py
python3 topology-lab/stage216_carry_divisibility_lab.py
python3 topology-lab/stage217_carry_complex_lab.py
python3 topology-lab/stage218_golden_carry_lab.py
python3 topology-lab/stage219_mbonacci_spectrum_lab.py
python3 topology-lab/stage220_eisenstein_resultant_lab.py
python3 topology-lab/stage221_janus_holonomy_lab.py
python3 topology-lab/stage222_ternary_baby_lock_lab.py
python3 topology-lab/stage223_solenoid_soliton_lab.py
python3 topology-lab/stage224_local_symmetry_nogo_lab.py
python3 topology-lab/stage225_split_base_lab.py
python3 topology-lab/stage226_root_clustering_lab.py
python3 topology-lab/stage227_cluster_factor_lab.py
python3 topology-lab/stage228_collatz_port_lab.py
python3 topology-lab/stage229_prime_orthant_lab.py
python3 topology-lab/stage230_kt_incompressibility_lab.py
(cd topology-lab && python3 beast_a_g3_cert.py prove 7 9 71)
lean topology-lab/lean/CollatzCore/CollatzCore/SolitonSurplus.lean
lean topology-lab/lean/CollatzCore/CollatzCore/CrashResonance.lean
lean topology-lab/lean/CollatzCore/CollatzCore/CapacitorPotential.lean
lean topology-lab/lean/CollatzCore/CollatzCore/CircuitPinch.lean
lean topology-lab/lean/CollatzCore/CollatzCore/CycleChainG2.lean
lean topology-lab/lean/CollatzCore/CollatzCore/CycleChainG3.lean
lean topology-lab/lean/CollatzCore/CollatzCore/CarryComplex.lean
lean topology-lab/lean/CollatzCore/CollatzCore/GoldenCarry.lean
lean topology-lab/lean/CollatzCore/CollatzCore/MBonacciSpectrum.lean
lean topology-lab/lean/CollatzCore/CollatzCore/EisensteinCarry.lean
lean topology-lab/lean/CollatzCore/CollatzCore/JanusHolonomy.lean
```

Run specific experiments (e.g., A and B, or 1 and 3):

```bash
python3 topology-lab/conjugacy_2adic.py A B
python3 topology-lab/basin_boundary.py 1 3
python3 topology-lab/syracuse_3adic.py 2 4
python3 topology-lab/resonance_2q_adic.py 2 4
python3 topology-lab/climb_steepness.py 2 3
python3 topology-lab/entropy_barrier.py 1 2
python3 topology-lab/deterministic_bounds.py 1 3
python3 topology-lab/beast_a_circuits.py 1 2
python3 topology-lab/beast_a_deep.py 2 3
python3 topology-lab/beast_b_obstruction.py 1 2
python3 topology-lab/complex_transfer.py 1 3
python3 topology-lab/complex_spectral.py 1 3
python3 topology-lab/beast_a_2adic_cert.py 1 3
python3 topology-lab/global_wall_lab.py 1 3
python3 topology-lab/final_wall_research.py 1 3
python3 topology-lab/mahler_ifs_lab.py 1 3
python3 topology-lab/adelic_entropy_lab.py 1 3
python3 topology-lab/siegel_numen_lab.py 1 3
python3 topology-lab/beast_b_frontier_lab.py 1 3
python3 topology-lab/global_carry_lab.py 1 3
python3 topology-lab/dual_carry_amplifier_lab.py 1 3
python3 topology-lab/horizon_seal_lab.py 1 3
python3 topology-lab/global_carry_synthesis_lab.py 1 3
python3 topology-lab/kl_scale_lab.py
python3 topology-lab/stage231_algorithmic_second_law_lab.py
python3 topology-lab/stage232_dual_basis_disperser_lab.py
python3 topology-lab/stage233_bounded_arithmetic_avoid_lab.py
python3 topology-lab/stage234_directed_orthant_dihomotopy_lab.py
python3 topology-lab/stage235_tau_horizon_depth_lab.py
python3 topology-lab/stage235_phantom_carry_bicone_lab.py
python3 topology-lab/stage236_kt_w3_attack_lab.py
python3 topology-lab/stage237_boundary_carry_semiring_lab.py
```

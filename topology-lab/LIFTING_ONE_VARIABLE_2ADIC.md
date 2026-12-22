# Linear lifting at the 2-adic place for one-variable Mahler systems

Status line (details in Section 10): the proof below is complete modulo standard textbook
theorems that are cited (Nullstellensatz, primitive element theorem, basic facts on extensions of
$|\cdot|_2$ and on norms, and four standard theorems on algebraic function fields of one
variable). No step is knowingly left open. Citation numbers marked "to be checked" were given
from memory.

---

## 0. Statement, conventions, plan

**Theorem.** Let $l\ge 2$. Let $f=(f_1,\dots,f_m)^{T}$ with $f_i\in\mathbb Z_{(2)}[[t]]$, where
$\mathbb Z_{(2)}=\mathbb Q\cap\mathbb Z_2$ (in the statement $f_1=1$; this is never used below).
Let $B\in M_m(\mathbb Q[t])$ with $\det B\neq 0$ in $\mathbb Q[t]$ and
$$f(t)=B(t)\,f(t^l)\qquad\text{in }\mathbb Q[[t]]^m. \tag{0.1}$$
Let $t_0\in\mathbb Q$ with $0<|t_0|_2<1$ and $\det B(t_0^{l^k})\ne0$ for all $k\ge 0$. If
$c\in\mathbb Q^m$ (a row vector) satisfies $c\,f(t_0)=\sum_i c_if_i(t_0)=0$ in $\mathbb Q_2$, then
there are $p_1,\dots,p_m\in\mathbb Q[t]$ with $\sum_i p_i f_i=0$ in $\mathbb Q[[t]]$ and
$p_i(t_0)=c_i$ for all $i$.

**Conventions.**

* $|\cdot|$ is the absolute value on a fixed algebraic closure $\overline{\mathbb Q}_2$ of
  $\mathbb Q_2$ extending $|\cdot|_2$, $|2|=1/2$. It is unique, and every finite extension of
  $\mathbb Q_2$ inside $\overline{\mathbb Q}_2$ is complete for it [Neukirch, *Algebraic Number
  Theory*, Ch. II, Thm. 4.8; numbering to be checked]. $\overline{\mathbb Q}$ denotes the algebraic
  closure of $\mathbb Q$ in $\overline{\mathbb Q}_2$.
* $Y=(y_{ab})_{1\le a,b\le m}$ is a matrix of $N:=m^2$ indeterminates. For a multi-index
  $\nu\in\mathbb N^{N}$, $Y^\nu=\prod y_{ab}^{\nu_{ab}}$ and $|\nu|=\sum\nu_{ab}$. "Degree in
  $Y$" always means **total** degree in the $N$ variables $y_{ab}$ (see Remark 8.3 for why).
* $f$ and $f(t)$ are column vectors, $c$ is a row vector; $c\,Y\,f(t)$ is a scalar.
* $t_k:=t_0^{l^k}$ $(k\ge0)$. Since $0<|t_0|<1$, $|t_k|=|t_0|^{l^k}$ is strictly decreasing, so the
  $t_k$ are pairwise distinct and $t_k\to0$.
* $B_0:=I_m$, $B_k(t):=B(t)B(t^l)\cdots B(t^{l^{k-1}})\in M_m(\mathbb Q[t])$. Directly from the
  definition,
  $$B_{a+b}(t)=B_a(t)\,B_b(t^{l^a}),\qquad\text{in particular } B_{k+1}(t)=B(t)B_k(t^l)=B_k(t)B(t^{l^k}).\tag{0.2}$$
  Iterating (0.1) (substitute $t\mapsto t^{l}$ in (0.1) and use (0.2)) gives the formal identity
  $$f(t)=B_k(t)\,f(t^{l^k})\qquad\text{in }\mathbb Q[[t]]^m,\ k\ge0. \tag{0.3}$$
  $\det B_k(t_0)=\prod_{j<k}\det B(t_j)\neq0$ for all $k$.
* Constants attached to the data: $D_B$ = maximal degree of the entries of $B$;
  $B(t)=\sum_{e=0}^{D_B}B^{(e)}t^e$; $\beta:=\max(1,\max_{e,a,b}|B^{(e)}_{ab}|)$ (2-adic size);
  $\beta_0\in\mathbb Z_{>0}$ with $\beta_0B\in M_m(\mathbb Z[t])$; $\beta_1$ = largest absolute
  value of an integer coefficient of $\beta_0B$; $\beta_3:=\max(\beta_0,\,m(D_B+1)\beta_1,1)$;
  $t_0=a_0/b_0$ in lowest terms ($2\mid a_0$, $b_0$ odd), $H:=\max(|a_0|,|b_0|)\ge2$;
  $\kappa:=-\log|t_0|_2=v_2(a_0)\log2>0$; $|c|:=\max(1,\max_a|c_a|_2)$.

**Plan.** This is the proof of Adamczewski–Faverjon (AF, arXiv 2012.08283, Sections 7–8),
specialised to one variable ($T=l$, $k_\ell=\ell$, "full" = cofinite, "negligible" = finite) and
to a linear relation (the monomial vector $X^{\mu}$ is $X$ itself, so the relation matrices
$R_k$ of AF are just $B_k$, size $m\times m$), transported to the 2-adic place. The steps:

1. The ideal $I$ of polynomials in $Y$ (coefficients in $\mathbb Q(t)$) vanishing at the points
   $(B_k(t_0),t_k)$ for all large $k$; a *relation matrix* $\varphi\in GL_m(\overline{\mathbb Q(t)})$
   that is a common zero of $I$ (Nullstellensatz); and the key invariance (AF Lemma 7.6):
   $P(\varphi B_j(t),t^{l^j})=0$ for $P\in I$ (Section 2).
2. A branch of $\varphi$ expanded at $\xi=t_{k_0}$ (2-adic implicit function theorem), giving
   analytic matrices $\Theta_k(s)$, $s=t-\xi$, with $\Theta_k(0)=B_k(t_0)$ along which every
   (twisted) element of $I$ vanishes identically (Section 5).
3. Key Lemma: $c\,\Theta_{k_0}(s)f(\xi+s)=0$. Proof by an auxiliary function
   $\sum_{j\le\delta_1}P_j(Y,t)F(Y,t)^j$, $F=cYf(t)$, with $P_{v_0}\notin I$; 2-adic upper bound
   along the curves; Liouville lower bound; contradiction for $\delta_2\gg\delta_1\gg1$
   (Section 6). Hilbert-function estimates are in Section 3.
4. Descent: the relation from step 3 has coefficients algebraic over $\mathbb Q(t)$; the field
   $L(t)(f)$ is a regular extension of $L(t)$ (proved in Section 4 via the Hurwitz formula), which
   makes the coefficients rational; then $L\to\mathbb Q$ by a basis argument, and transport from
   $\xi$ back to $t_0$ through (0.3) (Section 7).

---

## 1. Non-archimedean preliminaries

Throughout this section $L_v$ is a finite extension of $\mathbb Q_2$ inside $\overline{\mathbb Q}_2$
(complete).

### 1.1 Series with bounded coefficients

Let $\mathcal B:=\{\sum_n a_nt^n\in L_v[[t]]:\sup_n|a_n|<\infty\}$, a subring of $L_v[[t]]$, and
$|g|_{\mathcal B}:=\sup|a_n|$. Each $f_i$ lies in $\mathcal B$ with $|f_i|_{\mathcal B}\le1$.

Let $\mathcal B_Y$ be the set of series $e=\sum_{n\ge0}e_n(Y)t^n$ with $e_n\in L_v[Y]$, such that
$\deg_Y e_n\le D(e)$ for all $n$ and $|e_n|\le C(e)$ for all $n$, for some constants $D(e),C(e)$;
here $|e_n|$ is the maximum of the absolute values of the coefficients of $e_n$. $\mathcal B_Y$ is
a ring: the $t^n$-coefficient of $ee'$ is $\sum_{a+b=n}e_ae'_b$, of degree $\le D(e)+D(e')$ and,
by the ultrametric inequality, of size $\le C(e)C(e')$. It contains $\mathcal B$ and $L_v[Y,t]$.

### 1.2 The algebra $\mathcal A_\rho$

For real $\rho>0$ let
$$\mathcal A_\rho:=\Big\{g=\sum_{\lambda\ge0}g_\lambda s^\lambda\in L_v[[s]]:\ |g_\lambda|\rho^\lambda\to0\Big\},\qquad \|g\|_\rho:=\max_\lambda|g_\lambda|\rho^\lambda .$$

**Lemma 1.1.** (i) $\mathcal A_\rho$ is a subring of $L_v[[s]]$ and $\|gh\|_\rho\le\|g\|_\rho\|h\|_\rho$.
(ii) $\mathcal A_\rho$ is complete; a series $\sum_n g_n$ with $\|g_n\|_\rho\to0$ converges, its
coefficients are the (convergent) sums of the coefficients, and if also $\|h_n\|_\rho\to0$ then
$(\sum g_a)(\sum h_b)=\sum_N\sum_{a+b=N}g_ah_b$.
(iii) $|g_\lambda|\le\rho^{-\lambda}\|g\|_\rho$; in particular $g\mapsto g(0):=g_0$ is a ring
homomorphism $\mathcal A_\rho\to L_v$ with $|g(0)|\le\|g\|_\rho$.
(iv) $L_v[s]\subset\mathcal A_\rho$ and, for $\xi\in L_v$, $\|\xi+s\|_\rho=\max(|\xi|,\rho)$.
For matrices with entries in $\mathcal A_\rho$, put $\|X\|_\rho:=\max_{a,b}\|X_{ab}\|_\rho$; then
$\|XZ\|_\rho\le\|X\|_\rho\|Z\|_\rho$.

*Proof.* (i) The coefficient of $s^\lambda$ in $gh$ is $\sum_{i+j=\lambda}g_ih_j$, so
$|(gh)_\lambda|\rho^\lambda\le\max_{i+j=\lambda}|g_i|\rho^i|h_j|\rho^j\le\|g\|\|h\|$. Given
$\varepsilon>0$ choose $I_0,J_0$ with $|g_i|\rho^i<\varepsilon$ for $i>I_0$ and
$|h_j|\rho^j<\varepsilon$ for $j>J_0$; for $\lambda>I_0+J_0$ every pair has $i>I_0$ or $j>J_0$, so
$|(gh)_\lambda|\rho^\lambda\le\varepsilon\max(\|g\|,\|h\|)$; hence $gh\in\mathcal A_\rho$.
(ii) $\mathcal A_\rho$ is isometric to the space of sequences $(g_\lambda\rho^\lambda)$ tending to $0$
with the sup norm, which is complete. In a complete ultrametric normed group a series converges as
soon as its terms tend to $0$ (the partial sums are Cauchy); coefficient extraction is continuous by
(iii). For the product: the difference between $(\sum_{a\le A}g_a)(\sum_{b\le A}h_b)$ and
$\sum_{N\le A}\sum_{a+b=N}g_ah_b$ is a sum of terms $g_ah_b$ with $a,b\le A<a+b$, so
$\max(a,b)>A/2$, and its norm is $\le\max_{\max(a,b)>A/2}\|g_a\|\|h_b\|\to0$.
(iii) and (iv) are immediate from the definitions and the ultrametric inequality. $\square$

### 1.3 Substitution

**Lemma 1.2 (substitution).** Let $\Theta\in M_m(\mathcal A_\rho)$ and $w\in\mathcal A_\rho$ with
$\|w\|_\rho<1$. For $e=\sum e_n(Y)t^n\in\mathcal B_Y$ the series
$S_{\Theta,w}(e):=\sum_n e_n(\Theta)w^n$ converges in $\mathcal A_\rho$, and
(a) $S_{\Theta,w}:\mathcal B_Y\to\mathcal A_\rho$ is a ring homomorphism which on $L_v[Y,t]$ is
ordinary substitution $Y\mapsto\Theta,\ t\mapsto w$;
(b) if $e_n=0$ for $n<n_0$ then
$\|S_{\Theta,w}(e)\|_\rho\le\sup_{n\ge n_0}|e_n|\cdot\max(1,\|\Theta\|_\rho)^{D(e)}\|w\|_\rho^{\,n_0}$;
(c) $S_{\Theta,w}(e)(0)=S_{\Theta(0),w(0)}(e)$ (substitution of constants);
(d) for $g\in\mathcal B$ and an integer $M\ge1$, $g(t^M)\in\mathcal B$ and
$S_{\Theta,w}(g(t^M))=S_{\Theta,w^M}(g)$.

Constants: $L_v\subset\mathcal A_\rho$ with $\|x\|_\rho=|x|$. So for $\Theta\in M_m(L_v)$ and
$w\in L_v$ with $|w|<1$ this defines the *value* $e(\Theta,w)\in L_v$; for $g\in\mathcal B$ we write
$g(w)$. In particular (b) gives, for $g\in\mathcal B$ of $t$-order $\ge n_0$:
$$|g(w)|\le|g|_{\mathcal B}\,|w|^{n_0}\qquad(|w|<1). \tag{1.1}$$

*Proof.* $\|e_n(\Theta)w^n\|\le|e_n|\max(1,\|\Theta\|)^{D(e)}\|w\|^n$ because
$\|\Theta^\nu\|\le\|\Theta\|^{|\nu|}$; this tends to $0$, so the series converges (Lemma 1.1(ii)),
and (b) follows from the ultrametric inequality. (a): additivity is clear; multiplicativity is the
Cauchy-product statement of Lemma 1.1(ii) applied to $x_a=e_a(\Theta)w^a$, $y_b=e'_b(\Theta)w^b$,
since the $t^N$-coefficient of $ee'$ is $\sum_{a+b=N}e_ae'_b$. (c): $g\mapsto g(0)$ is a continuous
ring homomorphism. (d): $g(t^M)=\sum_n a_nt^{nM}$, and both sides equal $\sum_na_nw^{nM}$. $\square$

**Lemma 1.3 (the functional equation along substitutions).** For every $w\in\mathcal A_\rho$ with
$\|w\|_\rho<1$ and every $k\ge0$: $f(w)=B_k(w)\,f(w^{l^k})$ in $\mathcal A_\rho^m$. In particular
(constants) $f(t_0)=B_k(t_0)f(t_k)$ in $\mathbb Q_2^m$, hence
$$c\,B_k(t_0)\,f(t_k)=c\,f(t_0)=0\qquad\text{for all }k\ge0. \tag{1.2}$$

*Proof.* Apply the homomorphism $S_{\cdot,w}$ (no $Y$) to (0.3) and use Lemma 1.2(d) with
$M=l^k$; for constants, $w=t_0$ and $t_0^{l^k}=t_k$. $\square$

### 1.4 Identity principle

**Lemma 1.4.** Let $\xi\in L_v$ with $|\xi|<1$, $0<\rho\le|\xi|$, $u:=\xi+s\in\mathcal A_\rho$
(so $\|u\|_\rho=|\xi|<1$). If $g\in\mathcal B$ and $S_u(g):=S_{\cdot,u}(g)=0$, then $g=0$.

*Proof.* Write $g=\sum g_nt^n$, $G:=|g|_{\mathcal B}$. By Lemma 1.1(ii) the $s^\lambda$-coefficient
of $S_u(g)=\sum_n g_n(\xi+s)^n$ is $b_\lambda=\sum_{n\ge\lambda}g_n\binom n\lambda\xi^{n-\lambda}$
(convergent: terms $\le G|\xi|^{n-\lambda}$). Assume all $b_\lambda=0$. Fix $n$. Then
$$0=\sum_{\lambda\ge n}b_\lambda\binom\lambda n(-\xi)^{\lambda-n}
=\sum_{n'\ge n}g_{n'}\binom{n'}{n}\xi^{n'-n}\sum_{\lambda=n}^{n'}\binom{n'-n}{\lambda-n}(-1)^{\lambda-n}=g_n ,$$
where the rearrangement of the double series is legitimate because its terms
$g_{n'}\binom{n'}{\lambda}\binom{\lambda}{n}\xi^{n'-\lambda}(-\xi)^{\lambda-n}$ have absolute value
$\le G|\xi|^{n'-n}$ (binomial coefficients are integers, of absolute value $\le1$), which tends to
$0$, with finitely many terms for each $n'$. $\square$

### 1.5 Inverses and the implicit function theorem

**Lemma 1.5.** Let $\xi\in\mathbb Q$ and $w\in L_v[t]$ with $w(\xi)\ne0$. For all sufficiently
small $\rho>0$, $w(\xi+s)$ is a unit of $\mathcal A_\rho$, and its inverse is the inverse in the
field $\mathbb F:=L_v((s))$.

*Proof.* $w(\xi+s)=w(\xi)(1-z)$ with $z\in sL_v[s]$, and $\|z\|_\rho<1$ for small $\rho$; then
$\sum_{n\ge0}z^n$ converges in $\mathcal A_\rho$ and inverts $1-z$. Inverses in the domain
$L_v[[s]]\subset\mathbb F$ are unique. $\square$

**Lemma 1.6 (2-adic implicit function theorem).** Let $\Pi\in\mathbb Q[t,y]$, $\xi\in\mathbb Q$,
and $y_0\in L_v$ with $\Pi(\xi,y_0)=0\ne\partial_y\Pi(\xi,y_0)$. There is
$\phi=y_0+\sum_{n\ge1}\phi_ns^n$ with $\phi_n\in\mathbb Q(y_0)$ and $\Pi(\xi+s,\phi)=0$ in
$L_v[[s]]$, and there is $\rho_1>0$ with $\phi\in\mathcal A_\rho$ for all $\rho<\rho_1$.

*Proof.* Write $\Pi(\xi+s,y_0+w)=\sum_{i,j}p_{ij}s^iw^j$ (finite sum), $p_{ij}\in\mathbb Q(y_0)$,
$p_{00}=0$, $p_{01}\ne0$. Let $C:=\max(1,\max_{(i,j)}|p_{ij}/p_{01}|)$ and pick powers of two
$\eta,\varepsilon\in\mathbb Q$ with $|\eta|\le1/C$ and $|\varepsilon|\le|\eta|/C$. For
$(i,j)\notin\{(0,0),(0,1)\}$ put $q_{ij}:=-(p_{ij}/p_{01})\varepsilon^i\eta^{j-1}$. Then
$|q_{ij}|\le1$: for $i=0,j\ge2$, $|q_{ij}|\le C|\eta|\le1$; for $i\ge1,j\ge1$,
$|q_{ij}|\le C|\varepsilon|\le1$; for $i\ge1,j=0$, $|q_{ij}|\le C|\varepsilon|/|\eta|\le1$. Consider
$U=\sum_{n\ge1}U_n\sigma^n$ subject to $U=\sum q_{ij}\sigma^iU^j$ (sum over
$(i,j)\notin\{(0,0),(0,1)\}$). The $\sigma^n$-coefficient of the right side involves only
$U_1,\dots,U_{n-1}$ (terms with $j\ge2$ use indices $\le n-1$ because $U$ has no constant term;
terms with $j=1$ have $i\ge1$; terms with $j=0$ are the constants $q_{n0}$), so the $U_n$ are
determined recursively, lie in $\mathbb Q(y_0)$, and by induction $|U_n|\le1$ (ultrametric
inequality). Put $w(s):=\eta\,U(s/\varepsilon)=\sum\eta\varepsilon^{-n}U_ns^n$. Substituting
$s=\varepsilon\sigma$, $w=\eta U$ gives
$\sum p_{ij}s^iw^j=p_{01}\eta\,[U-\sum q_{ij}\sigma^iU^j]=0$, so $\phi:=y_0+w$ satisfies
$\Pi(\xi+s,\phi)=0$. Finally $|\eta\varepsilon^{-n}U_n|\rho^n\le|\eta|(\rho/|\varepsilon|)^n\to0$
for $\rho<\rho_1:=|\varepsilon|$. $\square$

### 1.6 Liouville inequalities and sizes

**Lemma 1.7 (Liouville, 2-adic).** (a) If $x=a/b\in\mathbb Q^\times$ then $|x|_2\ge1/|a|$.
(b) Let $L\subset\overline{\mathbb Q}_2$ be a number field, $d_L:=[L:\mathbb Q]$, and
$y\in\mathcal O_L\setminus\{0\}$. Then $|y|\ge\overline{|y|}^{\,-d_L}$, where $\overline{|y|}$ is the
maximum of $|\tau(y)|_\infty$ over the complex embeddings $\tau$ of $L$ (the house).

*Proof.* (a) $|x|_2=|a|_2/|b|_2\ge|a|_2\ge1/|a|$. (b) Let $\sigma_1=\mathrm{id},\sigma_2,\dots,
\sigma_{d_L}$ be the embeddings $L\to\overline{\mathbb Q}_2$. Then
$N_{L/\mathbb Q}(y)=\prod_i\sigma_i(y)=\prod_\tau\tau(y)$ (the norm is the product of the
conjugates in any algebraically closed field containing $\mathbb Q$ [Lang, *Algebra*, Ch. VI §5;
Neukirch, Ch. I (2.6); numbering to be checked]). Each $\sigma_i(y)$ is a root of a monic
polynomial with coefficients in $\mathbb Z$, hence $|\sigma_i(y)|\le1$ (if $|z|>1$ and
$z^n+a_{n-1}z^{n-1}+\dots+a_0=0$ with $|a_i|\le1$, the term $z^n$ strictly dominates). As
$N(y)\in\mathbb Z\setminus\{0\}$:
$|y|\ge\prod_i|\sigma_i(y)|=|N(y)|_2\ge1/|N(y)|_\infty\ge\overline{|y|}^{\,-d_L}$. $\square$

**Lemma 1.8 (sizes of the products of $B$).** Let $\Delta_k:=\beta_0^k\,b_0^{D_B(l^k-1)/(l-1)}\in\mathbb Z$.
Then $\Delta_kB_k(t_0)\in M_m(\mathbb Z)$, its entries have absolute value
$\le\beta_3^kH^{D_B(l^k-1)/(l-1)}$, and $|\Delta_k|\le\beta_3^kH^{D_Bl^k/(l-1)}$. Moreover
$|B_k(t_0)_{ab}|_2\le\beta^k$ and, for $w\in\mathcal A_\rho$ with $\|w\|_\rho\le1$,
$\|B(w^{l^i})\|_\rho\le\beta$, hence $\|B_k(w)\|_\rho\le\beta^k$.

*Proof.* $\beta_0b_0^{D_Bl^j}B(t_j)=\sum_e(\beta_0B^{(e)})a_0^{el^j}b_0^{(D_B-e)l^j}$ is an integer
matrix with entries $\le(D_B+1)\beta_1H^{D_Bl^j}$. Since $\Delta_{k+1}=\Delta_k\beta_0b_0^{D_Bl^k}$
and $B_{k+1}(t_0)=B_k(t_0)B(t_k)$ (0.2), induction with $|(XZ)_{ab}|\le m\max|X|\max|Z|$ gives the
integrality and the bound. The 2-adic bounds follow from the ultrametric inequality, as
$|t_j|<1$ and $\|w^{l^i}\|\le1$. $\square$

---

## 2. The ideal of the points and relation matrices

For a field $k_1\supseteq\mathbb Q$ and $P=\sum_\nu a_\nu(t)Y^\nu\in k_1(t)[Y]$: only finitely many
$t_k$ are poles of the $a_\nu$ (the $t_k$ are distinct), so
$P(B_k(t_0),t_k):=\sum_\nu a_\nu(t_k)B_k(t_0)^\nu$ is defined for all large $k$.

**Definition 2.1.** For a number field $L\subset\overline{\mathbb Q}_2$ (or $L=\mathbb Q$),
$$I_L:=\{P\in L(t)[Y]:\ P(B_k(t_0),t_k)=0\ \text{for all sufficiently large }k\},\qquad I:=I_{\mathbb Q}.$$
Define $\sigma:L(t)[Y]\to L(t)[Y]$ by $\sigma(\sum_\nu a_\nu(t)Y^\nu):=\sum_\nu a_\nu(t^l)(YB(t))^\nu$.

**Lemma 2.2.** (a) $I_L$ is a radical ideal of $L(t)[Y]$; $1\notin I_L$ and $\det Y\notin I_L$.
(b) $\sigma$ is a ring endomorphism, $\sigma(I_L)\subseteq I_L$, and
$\sigma^j(\sum a_\nu Y^\nu)=\sum a_\nu(t^{l^j})(YB_j(t))^\nu$.
(c) If $\omega_1,\dots,\omega_{d}$ is a $\mathbb Q$-basis of $L$ and $P=\sum_i\omega_iP_i$ with
$P_i\in\mathbb Q(t)[Y]$, then $P\in I_L$ iff every $P_i\in I$.

*Proof.* (a) Sums: intersect two cofinite sets of $k$. Products with arbitrary $Q\in L(t)[Y]$: $Q$
is defined at $(B_k(t_0),t_k)$ for large $k$. Radical: $P(\cdot)^r=0\Rightarrow P(\cdot)=0$ in a
field. $1\notin I_L$ trivially, and $\det B_k(t_0)\ne0$ for all $k$ gives $\det Y\notin I_L$.
(b) $\sigma$ is a homomorphism because $t\mapsto t^l$ is an endomorphism of $L(t)$ and
$Y\mapsto YB(t)$ is a substitution. The formula for $\sigma^j$ is induction with
$B_{j+1}(t)=B(t)B_j(t^l)$ (0.2). If $P\in I_L$, then for large $k$ the coefficients
$a_\nu(t^l)$ are regular at $t_k$ and, by $B_{k+1}(t_0)=B_k(t_0)B(t_k)$,
$\sigma(P)(B_k(t_0),t_k)=\sum a_\nu(t_{k+1})B_{k+1}(t_0)^\nu=P(B_{k+1}(t_0),t_{k+1})=0$.
(c) $P(B_k(t_0),t_k)=\sum_i\omega_iP_i(B_k(t_0),t_k)$ with $P_i(B_k(t_0),t_k)\in\mathbb Q$; the
$\omega_i$ are $\mathbb Q$-linearly independent. $\square$

(In AF the corresponding statement needs Facts 1–7 of Lemma 7.6 and a Noetherian argument,
because in several variables a shift of a "full" set need not be full; in one variable
"for all large $k$" is shift-invariant, and (b) is immediate.)

Let $\mathcal K$ be an algebraic closure of $\mathbb Q(t)$. For $P=\sum a_\nu Y^\nu\in\mathbb Q(t)[Y]$
and $\psi\in M_m(\mathcal K)$ write $P(\psi):=\sum a_\nu(t)\psi^\nu\in\mathcal K$.

**Lemma 2.3 (relation matrix; AF Lemma 7.4).** There is $\varphi\in GL_m(\mathcal K)$ with
$P(\varphi)=0$ for all $P\in I$.

*Proof.* $I$ is a proper ideal of the polynomial ring $\mathbb Q(t)[Y]$ over the field
$\mathbb Q(t)$, so its zero set $V\subseteq M_m(\mathcal K)$ is non-empty (weak Nullstellensatz). If
$\det$ vanished on $V$, then $\det Y\in\sqrt I=I$ (Nullstellensatz; $I$ radical), contradicting
Lemma 2.2(a). [Lang, *Algebra*, rev. 3rd ed., Ch. IX, Thm. 1.4 and Thm. 1.5 — the references used
by AF; numbering to be checked.] $\square$

**Lemma 2.4 (AF Lemma 7.6, one variable).** For every $P\in I\cap\mathbb Q[Y,t]$ and every $j\ge0$:
$P(\varphi B_j(t),t^{l^j})=0$ in $\mathcal K$.

*Proof.* By Lemma 2.2(b), $\sigma^j(P)\in I$ and $\sigma^j(P)(Y,t)=P(YB_j(t),t^{l^j})$; evaluate
at the zero $\varphi$ of $I$. $\square$

---

## 3. Hilbert-function estimates

Fix a number field $L$. For $n\ge0$ let $L(t)[Y]_{\le n}$ be the polynomials of degree $\le n$ in
$Y$ (dimension $h_n=\binom{n+N}{N}$), $I_L(n):=I_L\cap L(t)[Y]_{\le n}$ and
$$D_n:=\dim_{L(t)}L(t)[Y]_{\le n}/I_L(n)\ \ (\ge1\text{ since }1\notin I_L).$$
For $n,q\ge0$ let $L[Y,t]_{n,q}$ be the polynomials of degree $\le n$ in $Y$ and $\le q$ in $t$, and
$I_L(n,q):=I_L\cap L[Y,t]_{n,q}$.

**Lemma 3.1 (Macaulay).** Let $k_1$ be a field, $R=k_1[x_1,\dots,x_N]$, $\mathfrak a\subseteq R$ an
ideal, $>$ a graded monomial order (e.g. graded lexicographic), and $LT(\mathfrak a)$ the monomial
ideal generated by the leading monomials of the non-zero elements of $\mathfrak a$. Let $S$ be the
set of exponents $\alpha$ with $x^\alpha\notin LT(\mathfrak a)$. For each $n$, the monomials
$x^\alpha$, $\alpha\in S$, $|\alpha|\le n$, form a basis of $R_{\le n}/(\mathfrak a\cap R_{\le n})$.

*Proof.* Independence: a non-zero combination of such monomials lying in $\mathfrak a$ would have
its leading monomial both in $S$ and in $LT(\mathfrak a)$. Spanning, by induction on the leading
monomial of $P\in R_{\le n}$ (there are finitely many monomials of degree $\le n$, totally ordered
by $>$; $P=0$ is trivial). Let $x^\beta$ be the leading monomial of $P$ and $b$ its coefficient.
If $\beta\in S$, apply the induction hypothesis to $P-bx^\beta$, whose leading monomial is smaller.
If $x^\beta\in LT(\mathfrak a)$: a monomial lies in a monomial ideal iff it is divisible by one of
the generators [Cox–Little–O'Shea, *Ideals, Varieties, and Algorithms*, Ch. 2 §4, Lemma 2; to be
checked], so $x^\beta=x^\gamma LT(g)$ with $g\in\mathfrak a$; then $LT(x^\gamma g)=x^\beta$ and, the
order being graded, $\deg(x^\gamma g)=|\beta|\le n$, so $x^\gamma g\in\mathfrak a\cap R_{\le n}$ and
$P-(b/\mathrm{lc}(g))x^\gamma g$ has smaller leading monomial and the same class; apply the
induction hypothesis. $\square$

**Lemma 3.2 (doubling).** $D_{2n}\le2^ND_n$ for all $n\ge0$.

*Proof.* Apply Lemma 3.1 to $\mathfrak a=I_L\subseteq L(t)[Y]$: $D_n=\#\{\alpha\in S:|\alpha|\le n\}$.
$S$ is closed under passing to smaller exponents ($LT(\mathfrak a)$ is an ideal). The map
$\alpha\mapsto\lfloor\alpha/2\rfloor$ (coordinatewise) sends $\{\alpha\in S:|\alpha|\le2n\}$ into
$\{\alpha\in S:|\alpha|\le n\}$, and each fibre has at most $2^N$ elements. $\square$

**Lemma 3.3 (AF Lemma 7.1, one variable).** For each $n$ there is $\epsilon_n\ge0$ such that for all
$q\ge0$
$$D_n(q+1)\ \le\ \dim_L L[Y,t]_{n,q}/I_L(n,q)\ \le\ D_n(q+1+\epsilon_n).$$

*Proof.* In the monomial basis, $I_L(n)$ is the kernel of a $D_n\times h_n$ matrix $\Gamma$ of rank
$D_n$ over $L(t)$ (a basis of the annihilator of $I_L(n)$); scaling rows, take $\Gamma$ with entries
in $L[t]$ of degree $\le\epsilon_n$. An element of $L[Y,t]_{n,q}$ is a coefficient vector
$p\in L[t]_{\le q}^{h_n}$, and it lies in $I_L$ iff $\Gamma p=0$. So the quotient is isomorphic to the
image of $p\mapsto\Gamma p$, which lies in $L[t]_{\le q+\epsilon_n}^{D_n}$: upper bound. Choose $D_n$
columns forming an invertible minor $\Gamma_S$; on vectors supported in $S$ the map is
$p_S\mapsto\Gamma_Sp_S$, injective since $\det\Gamma_S\ne0$ in $L(t)$: lower bound. $\square$

---

## 4. Regularity of $L(t)(f)$ and descent lemmas

Let $L\subset\overline{\mathbb Q}$ be a number field and $\mathcal K_L:=L(t)(f_1,\dots,f_m)\subseteq L((t))$.
Let $\sigma$ also denote the field endomorphism $\sum a_nt^n\mapsto\sum a_nt^{ln}$ of
$\overline{\mathbb Q}((t))$. From (0.1), $f(t^l)=B(t)^{-1}f(t)$ with $B^{-1}\in M_m(\mathbb Q(t))$, so
$\sigma(\mathcal K_L)\subseteq\mathcal K_L$.

**Lemma 4.1.** If $K_2/k_2$ is a finitely generated field extension, the algebraic closure $k'$ of
$k_2$ in $K_2$ is finite over $k_2$.

*Proof.* Let $x=(x_1,\dots,x_r)$ be a transcendence basis of $K_2/k_2$, so $[K_2:k_2(x)]<\infty$.
$x$ stays algebraically independent over $k'$ (otherwise
$\mathrm{trdeg}_{k_2}k'(x)=\mathrm{trdeg}_{k'}k'(x)<r$, while $k'(x)\supseteq k_2(x)$; additivity of
transcendence degree [Lang, *Algebra*, Ch. VIII §1]). If $a_1,\dots,a_s\in k'$ are linearly
independent over $k_2$ and $\sum r_i(x)a_i=0$ with $r_i\in k_2[x]$, expanding in monomials of $x$
gives $\sum_ir_{i,\mu}a_i=0$ for each $\mu$, so all $r_{i,\mu}=0$. Hence $s\le[K_2:k_2(x)]$. $\square$

**Lemma 4.2.** $\overline{\mathbb Q}(t)\cap L((t))=L(t)$ inside $\overline{\mathbb Q}((t))$.

*Proof.* Let $g$ be in the intersection; multiplying by a power of $t$, $g=\sum_{n\ge0}g_nt^n$ with
$g_n\in L$. Write $g=U/W$ with $U,W\in\overline{\mathbb Q}[t]$ of degrees $\le D$, $W\ne0$. The
vector of coefficients of $W$ is a non-zero solution of the homogeneous system
$\sum_{i=0}^Dw_ig_{n-i}=0$ $(n>D)$, whose coefficients lie in $L$. The rank of a matrix with entries
in $L$ (finitely many columns) is the same over $L$ and over $\overline{\mathbb Q}$ (rank = size of
the largest non-zero minor), so there is a non-zero solution $W'\in L[t]$. Then $W'g$ is a
polynomial $U'\in L[t]$ and $g=U'/W'$. $\square$

**Lemma 4.3.** Let $F$ be a field with $\overline{\mathbb Q}(t)\subseteq F\subseteq\overline{\mathbb Q}((t))$,
$[F:\overline{\mathbb Q}(t)]<\infty$ and $\sigma(F)\subseteq F$. Then $F=\overline{\mathbb Q}(t)$.

*Proof.* We use algebraic function fields of one variable over the algebraically closed field
$\overline{\mathbb Q}$ (char. 0) and the following standard facts from [Stichtenoth, *Algebraic
Function Fields and Codes*, 2nd ed., GTM 254; numbering to be checked]: every place of a subfield
extends to a finite extension (Prop. 3.1.7); the fundamental equality
$\sum_{P'\mid P}e(P'|P)f(P'|P)=[F':F]$ (Thm. 3.1.11), with all $f=1$ here because residue fields
are $\overline{\mathbb Q}$; the Hurwitz genus formula $2g'-2=[F':F](2g-2)+\deg\mathrm{Diff}(F'/F)$
for a finite separable extension with the same constant field (Thm. 3.4.13); Dedekind's different
theorem, giving different exponent $e(P'|P)-1$ in characteristic 0 (Thm. 3.5.1). All places have
degree 1.

$F$ is a function field over $\overline{\mathbb Q}$ (finite over $\overline{\mathbb Q}(t)$; its
constants are algebraic over $\overline{\mathbb Q}$, hence in $\overline{\mathbb Q}$). $\sigma$ is a
$\overline{\mathbb Q}$-isomorphism $F\to F_1:=\sigma(F)$, so $F_1$ has the genus $g$ of $F$. Degrees:
$[F:\overline{\mathbb Q}(t^l)]=l\,[F:\overline{\mathbb Q}(t)]$ and, $\sigma$ mapping
$\overline{\mathbb Q}(t)$ onto $\overline{\mathbb Q}(t^l)$,
$[F_1:\overline{\mathbb Q}(t^l)]=[F:\overline{\mathbb Q}(t)]$. Hence $[F:F_1]=l$.

The valuation $\mathrm{ord}_t$ of $\overline{\mathbb Q}((t))$ restricted to $F$ is a discrete
valuation trivial on $\overline{\mathbb Q}$, with value group $\mathbb Z$ (it takes the value $1$ at
$t$): a place $P_0$ of $F$ with $v_{P_0}(t)=1$, i.e. lying over the zero of $t$ with ramification
index $1$.

Let $Z_0$ (resp. $Z_\infty$) be the set of places $P$ of $F$ with $v_P(t)>0$ (resp. $<0$); both are
finite and non-empty. For a place $P$ of $F$ let $P_1:=P\cap F_1$ and let $\psi(P)$ be the place of
$F$ corresponding to $P_1$ under $\sigma$, i.e. $v_{\psi(P)}(x)=v_{P_1}(\sigma x)$. Since
$v_P=e(P|P_1)v_{P_1}$ on $F_1$, $v_{\psi(P)}(t)=v_{P_1}(t^l)$ has the sign of $v_P(t)$. So
$\psi^{-1}(Z_0)=Z_0$; $\psi$ is onto (every place of $F_1$ extends to $F$), hence maps $Z_0$ onto
$Z_0$, hence bijectively. Consequently, for $P\in Z_0$, $P$ is the only place of $F$ above $P_1$
(any other one would lie in $\psi^{-1}(\psi(P))\subseteq Z_0$), and the fundamental equality gives
$e(P|P_1)=l$. The same holds on $Z_\infty$. By Dedekind and Hurwitz,
$$2g-2\ \ge\ l(2g-2)+(l-1)(|Z_0|+|Z_\infty|),\quad\text{i.e.}\quad(l-1)\,(2g-2+|Z_0|+|Z_\infty|)\le0 .$$
As $|Z_0|,|Z_\infty|\ge1$: $g=0$ and $|Z_0|=1$, so $Z_0=\{P_0\}$. The fundamental equality for
$F/\overline{\mathbb Q}(t)$ at the zero of $t$ gives $[F:\overline{\mathbb Q}(t)]=e(P_0)=1$. $\square$

**Proposition 4.4 (regularity; the "automatic for $n=1$" claim of AF).** $L(t)$ is algebraically
closed in $\mathcal K_L$.

*Proof.* Let $K'$ be the algebraic closure of $L(t)$ in $\mathcal K_L$; it is finite over $L(t)$
(Lemma 4.1). $\sigma(K')\subseteq\mathcal K_L$ consists of elements algebraic over
$\sigma(L(t))=L(t^l)\subseteq L(t)$, so $\sigma(K')\subseteq K'$. Let
$F:=\overline{\mathbb Q}(t)K'\subseteq\overline{\mathbb Q}((t))$, finite over
$\overline{\mathbb Q}(t)$, and $\sigma(F)\subseteq F$ (it is generated by
$\sigma(\overline{\mathbb Q}(t))\subseteq\overline{\mathbb Q}(t)$ and $\sigma(K')\subseteq K'$). By
Lemma 4.3, $F=\overline{\mathbb Q}(t)$, so $K'\subseteq\overline{\mathbb Q}(t)\cap L((t))=L(t)$
(Lemma 4.2). $\square$

**Lemma 4.5 (linear disjointness, the case needed).** Let $k_0\subseteq K_1$ be fields inside a field
$\Omega$, with $k_0$ algebraically closed in $K_1$. Let $\phi\in\Omega$ be algebraic over $k_0$ with
minimal polynomial $\mu$ of degree $\gamma_L$. Then $\mu$ is irreducible over $K_1$; hence
$1,\phi,\dots,\phi^{\gamma_L-1}$ are linearly independent over $K_1$.

*Proof.* If $\mu=gh$ in $K_1[y]$ with $g$ monic, $0<\deg g<\gamma_L$, then in a splitting field the
roots of $g$ are roots of $\mu$, algebraic over $k_0$; the coefficients of $g$ are symmetric
functions of them, so algebraic over $k_0$ and in $K_1$, hence in $k_0$. Then $g\in k_0[y]$ divides
$\mu$, contradicting irreducibility. $\square$

**Lemma 4.6.** Let $A$ be an integrally closed domain with fraction field $K_A$, $\Pi\in A[y]$ monic,
and $\mu\in K_A[y]$ monic dividing $\Pi$. Then $\mu\in A[y]$.

*Proof.* The roots of $\mu$ (in a splitting field) are roots of $\Pi$, hence integral over $A$; the
coefficients of $\mu$ are symmetric functions of them, hence integral over $A$ and in $K_A$, hence
in $A$. $\square$

---

## 5. Fixing an analytic relation matrix

All objects in this section are fixed once and for all; none depends on the parameters
$\delta_1,\delta_2$ of Section 6.

**5.1 Algebraic data.** Take $\varphi$ from Lemma 2.3. Its entries generate a finite extension
$k$ of $\mathbb Q(t)$; by the primitive element theorem [Lang, *Algebra*, Ch. V, Thm. 4.6; to be
checked] $k=\mathbb Q(t)(\theta)$, and multiplying $\theta$ by a non-zero polynomial we may assume
$\theta$ integral over $\mathbb Q[t]$. Its minimal polynomial $\Pi(t,y)$ is then monic in $y$ with
coefficients in $\mathbb Q[t]$ (Lemma 4.6 with $A=\mathbb Q[t]$), of degree $\gamma$. Write
$$\varphi=\sum_{j<\gamma}\varphi_j(t)\theta^j,\qquad\varphi_j\in M_m(\mathbb Q(t)),$$
and let $\mathfrak d\in\mathbb Q[t]\setminus\{0\}$ be a common denominator, so
$\mathfrak d\varphi_j\in M_m(\mathbb Q[t])$. Let $\mathrm{Disc}(t)\in\mathbb Q[t]\setminus\{0\}$ be
the discriminant of $\Pi$ in $y$ (non-zero: characteristic 0). Since $\det\varphi\ne0$ is algebraic
over $\mathbb Q(t)$, its minimal polynomial has non-zero constant term; clearing denominators,
$$q_0(t)=\sum_{i=1}^{\nu}q_i(t)(\det\varphi)^i,\qquad q_i\in\mathbb Q[t],\ q_0\ne0. \tag{5.1}$$

**5.2 The point $\xi$.** Choose $k_0\ge0$ with $\mathrm{Disc}(\xi)\,\mathfrak d(\xi)\,q_0(\xi)\ne0$,
where $\xi:=t_{k_0}$ (all but finitely many $k_0$ qualify, the $t_k$ being distinct). Note
$\xi\in\mathbb Q$, $0<|\xi|<1$.

**5.3 The branch.** As $\Pi$ is monic, $\Pi(\xi,y)\in\mathbb Q[y]$ has degree $\gamma$ and
discriminant $\mathrm{Disc}(\xi)\ne0$, so it has a simple root $y_0\in\overline{\mathbb Q}_2$. Put
$$L:=\mathbb Q(y_0)\subset\overline{\mathbb Q},\qquad d_L:=[L:\mathbb Q],\qquad L_v:=\mathbb Q_2(y_0)\ \text{(complete)},\qquad\mathbb F:=L_v((s)),\qquad u:=\xi+s .$$
Lemma 1.6 gives $\phi\in L[[s]]$, $\phi(0)=y_0$, $\Pi(u,\phi)=0$, $\phi\in\mathcal A_\rho$ for
$\rho<\rho_1$.

**5.4 The embedding $\iota$ and $\Phi$.** $t\mapsto u$ defines an injective homomorphism
$\mathbb Q(t)\to\mathbb F$ (a non-zero polynomial maps to a non-zero element of the field $\mathbb F$).
Since $\Pi$ is irreducible over $\mathbb Q(t)$ and $\Pi(u,\phi)=0$, it extends to a field embedding
$\iota:k=\mathbb Q(t)[y]/(\Pi)\to\mathbb F$, $\theta\mapsto\phi$. Put
$$\Phi:=\iota(\varphi)=\sum_{j<\gamma}\varphi_j(u)\phi^j .$$
Choose $\rho$ with $0<\rho\le|\xi|$, $\rho<\rho_1$, and so small that $\mathfrak d(u)^{-1}\in\mathcal A_\rho$
(Lemma 1.5). Then $\Phi\in M_m(\mathcal A_\rho)$, with entries in $L[[s]]$. Applying $\iota$ to (5.1)
gives $q_0(u)=\sum q_i(u)(\det\Phi)^i$ in $\mathcal A_\rho$; evaluating at $s=0$ (Lemma 1.1(iii)),
$q_0(\xi)=\sum q_i(\xi)(\det\Phi(0))^i$, so $\det\Phi(0)\ne0$. Also
$\Phi(0)=\sum_j\varphi_j(\xi)y_0^j\in M_m(L)$.

**Lemma 5.1 (invariance transported to $\xi$).** For every $Q\in I_L\cap L[Y,t]$ and every $j\ge0$:
$Q(\Phi\,B_j(u),\,u^{l^j})=0$ in $\mathcal A_\rho$.

*Proof.* Write $Q=\sum_i\omega_iQ_i$ with $Q_i\in\mathbb Q[Y,t]$ ($\omega$ a $\mathbb Q$-basis of $L$);
by Lemma 2.2(c) each $Q_i\in I$. By Lemma 2.4, $Q_i(\varphi B_j(t),t^{l^j})=0$ in $k$. Apply the
$\mathbb Q(t)$-algebra embedding $\iota$ ($t\mapsto u$, $\varphi\mapsto\Phi$; $Q_i$ has rational
coefficients): $Q_i(\Phi B_j(u),u^{l^j})=0$. Multiply by $\omega_i\in L\subset L_v$ and sum. $\square$

**5.5 The twist $M$ and the curves $\Theta_k$.** Put
$$M:=B_{k_0}(t_0)\,\Phi(0)^{-1}\in GL_m(L),\qquad\Theta_k:=M\,\Phi\,B_{k-k_0}(u)\in M_m(\mathcal A_\rho)\quad(k\ge k_0),$$
$$h:=c\,M\,\Phi\,f(u)\in\mathcal A_\rho\qquad(\text{a scalar; }f(u)=S_u(f)).$$
($B_{k_0}(t_0)$ is invertible by hypothesis.)

**Lemma 5.2.** For all $k\ge k_0$:
(a) $\Theta_k(0)=B_k(t_0)$;
(b) $\|\Theta_k\|_\rho\le C_0\beta^k$ with $C_0:=\max(1,\|M\|\,\|\Phi\|_\rho)$;
(c) with $N_k:=l^{k-k_0}$: $\|u^{N_k}\|_\rho\le|\xi|^{N_k}=|t_0|^{l^k}<1$, hence
$\|u^{N_k}\|_\rho^{\,n}\le|t_0|^{n\,l^k}$ for every $n\ge0$;
(d) $c\,\Theta_k\,f(u^{N_k})=h$;
(e) for every $P\in L[Y,t]$ with $P(MY,t)\in I_L$: $P(\Theta_k,u^{N_k})=0$.

*Proof.* (a) $\Theta_k(0)=B_{k_0}(t_0)\Phi(0)^{-1}\Phi(0)B_{k-k_0}(\xi)=B_{k_0}(t_0)B_{k-k_0}(t_{k_0})=B_k(t_0)$
by (0.2). (b) Lemma 1.1(iv) and Lemma 1.8 ($\|u\|_\rho=|\xi|<1$). (c) $\|u\|_\rho=|\xi|=|t_0|^{l^{k_0}}$ and
$\|\cdot\|_\rho$ is submultiplicative.
(d) Lemma 1.3 with $w=u$: $B_{k-k_0}(u)f(u^{N_k})=f(u)$. (e) Lemma 5.1 with $j=k-k_0$ applied to
$Q(Y,t):=P(MY,t)$. $\square$

---

## 6. The Key Lemma

**Key Lemma.** $h=c\,M\,\Phi(s)\,f(\xi+s)=0$ in $\mathcal A_\rho$.

Assume, for a contradiction, $h\ne0$.

**6.1 The function $F$.** Let $F(Y,t):=c\,Y\,f(t)=\sum_{a,b}c_ay_{ab}f_b(t)\in\mathcal B_Y$ (degree 1
in $Y$, coefficients of size $\le|c|$). For the constant substitution $Y=B_k(t_0)$, $t=t_k$,
(1.2) gives
$$F(B_k(t_0),t_k)=c\,B_k(t_0)\,f(t_k)=0\qquad(k\ge0). \tag{6.1}$$
For the substitution $S_k:=S_{\Theta_k,u^{N_k}}$ ($k\ge k_0$; $\|u^{N_k}\|_\rho<1$), Lemma 5.2(d) gives
$$S_k(F)=c\,\Theta_k\,f(u^{N_k})=h\qquad(k\ge k_0). \tag{6.2}$$

**6.2 Parameters.** Let $\delta_1\ge1$ be an integer with
$$\kappa\,(\delta_1+1)/2^{N+1}\ \ge\ d_L\log H+1, \tag{6.3}$$
and let $\delta_2$ be an integer so large that
$$2^{N}\epsilon_{2\delta_1}<\tfrac12(\delta_1+1)(\delta_2+1),\qquad p:=\Big\lfloor\frac{(\delta_1+1)(\delta_2+1)}{2^{N+1}}\Big\rfloor\ge1,\qquad \delta_2>\kappa+d_L\log H\,\frac{\delta_1D_B}{l-1}. \tag{6.4}$$
($\epsilon_{2\delta_1}$ from Lemma 3.3; $d_L$ and everything in Section 5 are fixed independently of
$\delta_1,\delta_2$.)

**6.3 Auxiliary polynomials (AF Lemma 8.4).** Let $I_L^\perp(\delta_1,\delta_2)$ be a complement of
$I_L(\delta_1,\delta_2)$ in $L[Y,t]_{\delta_1,\delta_2}$. For $n,q\ge0$ put
$J(n,q):=\{P\in L[Y,t]_{n,q}:P(MY,t)\in I_L\}$.

**Lemma 6.1.** There are $P_0,\dots,P_{\delta_1}\in I_L^\perp(\delta_1,\delta_2)$, not all zero, such
that $E':=\sum_{j=0}^{\delta_1}P_jF^j\in\mathcal B_Y$, written $E'=\sum_ne'_n(Y)t^n$, has truncation
$E'_{<p}:=\sum_{n<p}e'_nt^n\in J(2\delta_1,p-1)$.

*Proof.* $P_jF^j$ has degree $\le\delta_1+j\le2\delta_1$ in $Y$, so $E'_{<p}\in L[Y,t]_{2\delta_1,p-1}$,
and $(P_j)_j\mapsto E'_{<p}\bmod J(2\delta_1,p-1)$ is $L$-linear. Domain dimension:
$(\delta_1+1)\dim I_L^\perp(\delta_1,\delta_2)\ge(\delta_1+1)D_{\delta_1}(\delta_2+1)$ (Lemma 3.3).
Target dimension: $\tau_M:P(Y,t)\mapsto P(MY,t)$ is an $L$-linear automorphism of
$L[Y,t]_{n,q}$ (it preserves total degree in $Y$ and degree in $t$; inverse $\tau_{M^{-1}}$) carrying
$J(n,q)$ onto $I_L(n,q)$; so by Lemmas 3.3 and 3.2 the target has dimension
$\le D_{2\delta_1}(p+\epsilon_{2\delta_1})\le2^ND_{\delta_1}(p+\epsilon_{2\delta_1})$, which by (6.4)
is $\le D_{\delta_1}\big[\tfrac12(\delta_1+1)(\delta_2+1)+2^N\epsilon_{2\delta_1}\big]<D_{\delta_1}(\delta_1+1)(\delta_2+1)$.
So the kernel is non-zero. $\square$

Let $v_0:=\min\{j:P_j\ne0\}$ and $E:=\sum_{j\ge v_0}P_jF^{\,j-v_0}\in\mathcal B_Y$, so that
$$E'=E\,F^{v_0}\ \text{ in }\mathcal B_Y. \tag{6.5}$$
Since $0\ne P_{v_0}\in I_L^\perp(\delta_1,\delta_2)$ and $I_L^\perp\cap I_L(\delta_1,\delta_2)=0$,
$P_{v_0}\notin I_L$. Hence the set
$$\mathcal N:=\{k\ge k_0:\ x_k:=P_{v_0}(B_k(t_0),t_k)\ne0\}$$
is infinite. Note $x_k\in L$.

Coefficient bound: with $|P_j|$ the largest absolute value of a coefficient of $P_j$, every $e'_n$
has degree $\le2\delta_1$ and $|e'_n|\le C_1:=\max_j|P_j|\cdot|c|^{\delta_1}$ (ultrametric
inequality; $|f_b|_{\mathcal B}\le1$).

**6.4 The value of $E$ at the points.** For $k\ge k_0$, by Lemma 1.2(c), Lemma 5.2(a),(c) and (6.1),
$$S_k(E)(0)=E(B_k(t_0),t_k)=P_{v_0}(B_k(t_0),t_k)+\sum_{j>v_0}P_j(B_k(t_0),t_k)\,F(B_k(t_0),t_k)^{j-v_0}=x_k. \tag{6.6}$$

**6.5 Upper bound (AF 8.3.2, 2-adic form).** Let $G:=E'-E'_{<p}=\sum_{n\ge p}e'_nt^n\in\mathcal B_Y$.
By Lemma 6.1 and Lemma 5.2(e), $S_k(E'_{<p})=E'_{<p}(\Theta_k,u^{N_k})=0$, so $S_k(E')=S_k(G)$, and by
Lemma 1.2(b), 5.2(b),(c):
$$\|S_k(G)\|_\rho\le C_1\,(C_0\beta^k)^{2\delta_1}\,|t_0|^{p\,l^k}. \tag{6.7}$$
On the other hand, applying the homomorphism $S_k$ to (6.5) and using (6.2):
$S_k(G)=S_k(E)\,h^{v_0}$. As $h\ne0$ and $L_v[[s]]$ is a domain, $h^{v_0}=\sum_{\lambda\ge\lambda_0}a_\lambda s^\lambda$
with $a_{\lambda_0}\ne0$; $\lambda_0$ and $a_{\lambda_0}$ do not depend on $k$. Comparing
$s^{\lambda_0}$-coefficients, $[s^{\lambda_0}]S_k(G)=S_k(E)(0)\,a_{\lambda_0}=x_k a_{\lambda_0}$.
By Lemma 1.1(iii) and (6.7):
$$|x_k|\ \le\ A_1\,(C_0\beta^k)^{2\delta_1}\,|t_0|^{p\,l^k}\qquad(k\ge k_0),\qquad A_1:=C_1\rho^{-\lambda_0}/|a_{\lambda_0}| . \tag{6.8}$$
(This is where the curves are indispensable: $F$ vanishes at every point (6.1), so $E$ cannot be
bounded at the points from the smallness of $E'=EF^{v_0}$ alone; along the curve $F$ becomes the
fixed non-zero function $h$ and one divides by it through the Taylor coefficient of order
$\lambda_0$. In the 2-adic setting no Cauchy estimate is needed: Lemma 1.1(iii) suffices.)

**6.6 Lower bound (AF 8.3.3).** Let $a_P\in\mathbb Z_{>0}$ with $a_PP_{v_0}\in\mathcal O_L[Y,t]$,
$A_P$ the largest absolute value of a conjugate of a coefficient of $a_PP_{v_0}$, and
$N_P\le h_{\delta_1}(\delta_2+1)$ the number of its monomials. Write
$P_{v_0}=\sum_{|\nu|\le\delta_1,\,e\le\delta_2}\pi_{\nu,e}Y^\nu t^e$ and put, for $k\in\mathcal N$,
$$y_k:=a_P\,\Delta_k^{\delta_1}\,b_0^{\delta_2l^k}\,x_k=\sum_{\nu,e}a_P\pi_{\nu,e}\,\Delta_k^{\delta_1-|\nu|}\,(\Delta_kB_k(t_0))^\nu\,a_0^{el^k}b_0^{(\delta_2-e)l^k}\in\mathcal O_L\setminus\{0\}$$
(Lemma 1.8). The prefactor is a rational integer, so $|x_k|\ge|y_k|$, and Lemmas 1.7(b), 1.8 give
$$|x_k|\ \ge\ \Big(N_PA_P\,\beta_3^{\,k\delta_1}\,H^{\,l^k(\delta_1D_B/(l-1)+\delta_2)}\Big)^{-d_L}\qquad(k\in\mathcal N). \tag{6.9}$$

**6.7 Contradiction (AF 8.3.4).** Take logarithms in (6.8), (6.9), divide by $l^k$ and let
$k\to\infty$ in $\mathcal N$ (the terms linear in $k$ and the constants disappear):
$$p\,\kappa\ \le\ d_L\log H\,\Big(\frac{\delta_1D_B}{l-1}+\delta_2\Big).$$
But $p\ge(\delta_1+1)(\delta_2+1)/2^{N+1}-1$, so by (6.3) $p\kappa\ge(d_L\log H+1)(\delta_2+1)-\kappa>d_L\log H\,\delta_2+\delta_2-\kappa$,
and by (6.4) $\delta_2-\kappa>d_L\log H\,\delta_1D_B/(l-1)$. Contradiction. Hence $h=0$. $\square$

---

## 7. End of the proof

**7.1 An algebraic relation at $\xi$.** Put $a:=cM\in L^m$ and $\alpha_j:=a\,(\mathfrak d\varphi_j)\in L[t]^m$
(row vectors), $j<\gamma$. Multiplying $h=0$ by $\mathfrak d(u)$:
$$0=\mathfrak d(u)\,a\,\Phi\,f(u)=\sum_{j<\gamma}\phi^j\,\big(\alpha_j(u)\,f(u)\big). \tag{7.1}$$
Let $\jmath:\mathcal K_L\to\mathbb F$ be the field embedding extending $S_u$ on
$L[t][f_1,\dots,f_m]\subseteq\mathcal B$: $S_u$ is a ring homomorphism there (Lemma 1.2), injective
by Lemma 1.4, hence extends to the fraction field $\mathcal K_L$. On $L(t)$ it is $t\mapsto u$, and
$\alpha_j(u)f(u)=\jmath(\alpha_j\cdot f)$ with $\alpha_j\cdot f:=\sum_b(\alpha_j)_bf_b\in\mathcal K_L$.

**7.2 Removing the algebraic part.** Let $k_0':=\jmath(L(t))=L(u)$, $K_1:=\jmath(\mathcal K_L)$. By
Proposition 4.4, $k_0'$ is algebraically closed in $K_1$. $\phi$ is algebraic over $k_0'$ (root of
$\Pi(u,y)$); let $\mu$ be its minimal polynomial, of degree $\gamma_L\le\gamma$. By Lemma 4.6 (with
$A=L[u]\cong L[t]$, a UFD, hence integrally closed), $\mu\in L[u][y]$, so dividing $y^j$ by $\mu$:
$\phi^j=\sum_{i<\gamma_L}r_{ji}(u)\phi^i$ with $r_{ji}\in L[t]$. Put
$\psi_i:=\sum_{j<\gamma}r_{ji}\alpha_j\in L[t]^m$. Then (7.1) becomes
$\sum_{i<\gamma_L}\phi^i\,\jmath(\psi_i\cdot f)=0$, and Lemma 4.5 gives $\jmath(\psi_i\cdot f)=0$, so
$\psi_i\cdot f=0$ in $L((t))$ for every $i$. Define
$$R':=\sum_{i<\gamma_L}y_0^{\,i}\,\psi_i\in L[t]^m .$$
Then $R'\cdot f=0$, and evaluating at $s=0$ the identity
$\sum_i\phi^i\psi_i(u)=\sum_j\phi^j\alpha_j(u)=\mathfrak d(u)\,a\,\Phi$ (all terms in $\mathcal A_\rho$;
$\phi(0)=y_0$):
$$R'(\xi)=\mathfrak d(\xi)\,a\,\Phi(0)=\mathfrak d(\xi)\,c\,M\,\Phi(0)=\mathfrak d(\xi)\,c\,B_{k_0}(t_0). \tag{7.2}$$

**7.3 From $L$ to $\mathbb Q$.** Let $\omega_1=1,\omega_2,\dots,\omega_{d_L}$ be a $\mathbb Q$-basis of
$L$ and $R'=\sum_i\omega_iR'_i$ with $R'_i\in\mathbb Q[t]^m$. The $t^n$-coefficient of
$R'\cdot f=\sum_i\omega_i(R'_i\cdot f)$ is $\sum_i\omega_i\cdot(\text{rational number})$, so
$R'_i\cdot f=0$ for each $i$. By (7.2), $R'(\xi)\in\mathbb Q^m$, while
$R'(\xi)=\sum_i\omega_iR'_i(\xi)$ with $R'_i(\xi)\in\mathbb Q^m$; hence $R'_1(\xi)=R'(\xi)$. So
$q:=R'_1/\mathfrak d(\xi)\in\mathbb Q[t]^m$ satisfies
$$q\cdot f=0,\qquad q(\xi)=c\,B_{k_0}(t_0). \tag{7.3}$$

**7.4 Back to $t_0$.** Substituting $t\mapsto t^{l^{k_0}}$ in (7.3): $q(t^{l^{k_0}})f(t^{l^{k_0}})=0$.
From (0.3), $\det B_{k_0}(t)\,f(t^{l^{k_0}})=\mathrm{adj}(B_{k_0}(t))\,f(t)$. Hence
$\tilde p(t):=q(t^{l^{k_0}})\,\mathrm{adj}(B_{k_0}(t))\in\mathbb Q[t]^m$ satisfies
$\tilde p\cdot f=\det B_{k_0}(t)\,q(t^{l^{k_0}})f(t^{l^{k_0}})=0$ and
$\tilde p(t_0)=q(\xi)\,\mathrm{adj}(B_{k_0}(t_0))=c\,B_{k_0}(t_0)\mathrm{adj}(B_{k_0}(t_0))=\det B_{k_0}(t_0)\,c$.
Since $\det B_{k_0}(t_0)\ne0$, $p:=\tilde p/\det B_{k_0}(t_0)\in\mathbb Q[t]^m$ satisfies
$\sum_ip_if_i=0$ and $p(t_0)=c$. This proves the Theorem. $\blacksquare$

---

## 8. Remarks

**8.1 Where the hypotheses are used.**
* $0<|t_0|_2<1$: convergence (Lemma 1.2), distinctness of the $t_k$ (Section 2), $\|u\|_\rho<1$,
  the decay $|t_0|^{pl^k}$ in (6.8), $\kappa>0$.
* $\det B(t_k)\ne0$ for all $k$: $\det Y\notin I$ (needs it for all large $k$), invertibility of
  $B_{k_0}(t_0)$ in $M$ and in 7.4 (needs it for $k<k_0$). Section 9 shows it cannot be dropped.
* $\det B\ne0$ in $\mathbb Q[t]$: $\sigma(\mathcal K_L)\subseteq\mathcal K_L$ (Prop. 4.4) and
  $\mathrm{adj}$ in 7.4.
* 2-integrality of the coefficients of $f$: only through $|f_b|_{\mathcal B}\le1$ (bounded
  coefficients would suffice, with $C_1$ adjusted).
* $B$ polynomial: no denominators $b_k$ as in AF (8.5); a rational $B$ would need them.
* $f_1=1$: not used (it only allows inhomogeneous relations to be written as $c\,f(t_0)=0$).

**8.2 On the warning "linear $P$ does not shorten the proof".** Confirmed for this method. The
linear case removes the monomial bookkeeping ($R_k=B_k$, $t=m$), but the Liouville comparison in
6.7 is $p\kappa$ against $d_L\log H(\delta_1D_B/(l-1)+\delta_2)$, where $p$ is the order obtainable
from the linear algebra. If the auxiliary function used only $F^0,\dots,F^{J}$ with $J$ fixed, the
count of Lemma 6.1 gives $p\approx(J+1)\delta_2D_{\delta_1}/D_{\delta_1+J}$, and
$D_{\delta_1+J}/D_{\delta_1}\to1$ as $\delta_1\to\infty$ ($D_n$ is eventually a polynomial in $n$,
the affine Hilbert polynomial; standard, and used only in this remark, not in the proof),
so $p/\delta_2$ stays bounded by about $J+1$; then the comparison fails whenever
$d_L\log H>(J+1)\kappa$, e.g. for $t_0=2/3^{100}$. With $J=\delta_1\to\infty$ and the doubling bound
$D_{2\delta_1}\le2^ND_{\delta_1}$, $p/\delta_2\approx(\delta_1+1)/2^{N+1}\to\infty$, which is what (6.3)
uses. Note also that even for a rational relation the number field $L$ (field of definition of the
branch of the relation matrix at $\xi$) enters through $d_L$; this is harmless because $L$ is fixed
before $\delta_1,\delta_2$.

**8.3 Departures from the reference, and one correction.**
* AF filter $Q[Y,z]_{\delta_1,\delta_2}$ by "degree $\le\delta_1$ in every $y_{ij}$" and, in the proof
  of their Lemma 8.4, assert that $P(Y,z)\mapsto P(R_{k_{l_0}}(\alpha)\varphi(T^{k_{l_0}}\alpha)^{-1}Y,z)$ is
  an automorphism of that space. As far as I can read it (pdftotext), this is not right for a
  general invertible matrix: left multiplication mixes the entries of a column, e.g. for $m=2$ and
  $M=\begin{pmatrix}1&1\\0&1\end{pmatrix}$, $y_{11}^ny_{21}^n\mapsto(y_{11}+y_{21})^ny_{21}^n$ has
  degree $2n$ in $y_{21}$. The repair used here: filter by total degree in $Y$ (preserved by
  $Y\mapsto MY$), at the price that AF's two-line proof of their Lemma 7.2 no longer applies; it is
  replaced by Lemma 3.2 (standard monomials, halving map), which gives the same constant $2^{N}$.
* Admissibility and Theorem 5.4 of AF (vanishing of rational functions along orbits) reduce to:
  a non-zero rational function has finitely many zeros and the $t_k$ are distinct.
* Lemma 7.6 of AF reduces to Lemma 2.2(b)/2.4 (no Noetherian argument).
* Lemma 7.7 of AF (analyticity of the relation matrix): 2-adic implicit function theorem
  (Lemma 1.6) and the embedding $\iota$; "analytic continuation" in AF 8.3.2 (extending
  $F(\Theta_l(z),\cdot)=F(\Theta_{l_0}(z),z)$ from a small disc) is replaced by working throughout in
  the single ring $\mathcal A_\rho$ (Lemma 5.2(d) holds there directly).
* Cauchy estimates and the bookkeeping (8.14)–(8.27) of AF are replaced by the Gauss norm
  (Lemma 1.1(iii), Lemma 1.2(b)).
* The final descent from $\overline{\mathbb Q}(z)_\alpha$ to polynomial coefficients uses the
  regularity of $L(t)(f)$, which AF state is automatic for $n=1$; Proposition 4.4 proves it, and
  7.3 adds the descent from $L$ to $\mathbb Q$ that AF (who work over $\overline{\mathbb Q}$) do not need.

---

## 9. Sanity checks

Script: `session_scripts_2026-12-13/lifting_one_variable_sanity.py` (exact rationals,
runs in well under a second; output in `sanity.out` in the same folder).

1. **Trivial example.** $f=(1,\frac1{1-t})^T$, $l=2$: $\frac1{1-t}=\frac{1+t}{1-t^2}$, so
   $B=\mathrm{diag}(1,1+t)$, $\det B(t_0^{2^k})=1+t_0^{2^k}\ne0$ (as $|t_0^{2^k}|<1$). The relation
   $(1-t_0)f_2(t_0)-1=0$, i.e. $c=(-1,\,1-t_0)$, lifts to $p=(-1,\,1-t)$. Following the proof:
   $B_k(t_0)=\mathrm{diag}\big(1,\frac{1-t_k}{1-t_0}\big)$, so $I\ni y_{12},y_{21},y_{11}-1,
   y_{22}-\frac{1-t}{1-t_0}$, the relation matrix is the rational matrix
   $\varphi=\mathrm{diag}(1,\frac{1-t}{1-t_0})$, $M=B_{k_0}(t_0)\varphi(\xi)^{-1}=I$, and
   $h=c\,\varphi(u)f(u)=-1+(1-u)\cdot\frac1{1-u}=0$, as the Key Lemma asserts. Numerically, with
   $t_0=2/3$: $v_2\big((1-t_0)\sum_{n<240}t_0^n-1\big)=240$, and (0.1) holds on 240 coefficients.

2. **The regularity hypothesis cannot be dropped.** Let $g$ be the unique series with
   $g(t)=1+(t-2)\,g(t^2)$, i.e. $f=(1,g)^T$, $l=2$, $B=\begin{pmatrix}1&0\\1&t-2\end{pmatrix}$,
   $\det B=t-2\not\equiv0$. Coefficients: $g_0=1-2g_0$, so $g_0=1/3$; $g_{2k+1}=g_k$,
   $g_{2k}=-2g_k$ $(k\ge1)$; all lie in $\mathbb Z_{(2)}$ (checked on 240 coefficients; clear by
   induction). At $t_0=2$ ($|t_0|_2=1/2$): $g(2)=1+0\cdot g(4)=1$ (Lemma 1.3), so $c=(-1,1)$ is a
   relation (the script finds the partial sums equal to $1$ exactly, since the terms of indices
   $2k,2k+1$ cancel). It does not lift: a lift $p_1+p_2g=0$ with $p_2(2)=1$ forces $g$ rational.
   But $g$ is not rational: if $\beta\ne4$ were a pole of $g$, then both square roots of $\beta$
   would be poles of $g(t^2)=(g(t)-1)/(t-2)$, hence poles of $g$ (they are $\ne2$); iterating gives
   infinitely many poles. If $4$ is a pole then $-2$ is a pole of $g$ and the same argument
   applies to $\beta=-2$. So $g$ would be a polynomial, but $\deg g=1+2\deg g$ is impossible, and
   a constant $g$ does not satisfy the equation. Here only $\det B(t_0)=0$ fails ($k=0$).

3. **A transcendence-type consequence.** For $g=\sum_{k\ge0}t^{2^k}$: $g(t)=t+g(t^2)$,
   $B=\begin{pmatrix}1&0\\t&1\end{pmatrix}$, $\det B=1$. The Theorem gives $g(t_0)\notin\mathbb Q$
   for every $t_0\in\mathbb Q$ with $0<|t_0|_2<1$ (a lift with $p_2(t_0)\ne0$ would make $g$
   rational, but a rational series with coefficients in $\{0,1\}$ has eventually periodic
   coefficients). Consistency check at $t_0=2$: the 2-adic digits of $g(2)$ are $1$ exactly at the
   positions $2^k$ (gaps $1,2,4,8,\dots$), not eventually periodic, so $g(2)\notin\mathbb Q$
   independently of the Theorem.

---

## 10. What is proved, what is cited, what is not closed

**Proved here in full** (given the cited results below): all of Sections 1–7, in particular
the 2-adic analysis (convergence, Gauss-norm bounds, the bound (1.1)
$|g(w)|\le|g|_{\mathcal B}|w|^{\mathrm{ord}\,g}$, the substitution homomorphisms, the identity
principle via inversion of Taylor coefficients, the implicit function theorem for a simple root),
the Liouville inequalities (rational and number-field versions), the size bounds for
$B_k(t_0)=\prod_jB(t_0^{l^j})$, the ideal $I$ and its shift-invariance, the one-variable Lemma 7.6,
the Hilbert-function estimates (including Macaulay's basis theorem and the doubling bound), the
auxiliary construction, the upper and lower bounds, the contradiction, the descent from
algebraic to polynomial coefficients over $L$, the descent $L\to\mathbb Q$, and the transport
from $\xi=t_{k_0}$ to $t_0$.

**Cited (standard; precise numbering from memory, "to be checked" where marked):**
1. Weak Nullstellensatz and Hilbert's Nullstellensatz over the field $\mathbb Q(t)$ — Lang,
   *Algebra*, rev. 3rd ed. (GTM 211), Ch. IX, Thm. 1.4, Thm. 1.5 (the references used by AF;
   to be checked).
2. Primitive element theorem (characteristic 0) — Lang, *Algebra*, Ch. V, Thm. 4.6 (to be checked).
3. $|\cdot|_2$ extends uniquely to finite extensions of $\mathbb Q_2$, which are complete — Neukirch,
   *Algebraic Number Theory*, Ch. II, Thm. 4.8 (to be checked).
4. $N_{L/\mathbb Q}(y)$ is the product of the images of $y$ under all embeddings into an algebraically
   closed field — Lang, *Algebra*, Ch. VI §5 / Neukirch Ch. I, Prop. 2.6 (to be checked).
5. Discriminant of a monic polynomial over $\mathbb Q[t]$ specialises, and is non-zero iff the
   roots are simple — standard (Lang, *Algebra*, Ch. IV).
6. Additivity of transcendence degree in towers — Lang, *Algebra*, Ch. VIII §1.
7. Algebraic function fields of one variable over an algebraically closed field of characteristic
   0 — Stichtenoth, *Algebraic Function Fields and Codes*, 2nd ed. (GTM 254): extension of places
   (Prop. 3.1.7), fundamental equality (Thm. 3.1.11), Hurwitz genus formula (Thm. 3.4.13),
   Dedekind's different theorem (Thm. 3.5.1); numbering to be checked. Used only in Lemma 4.3.
8. A monomial lies in a monomial ideal iff it is divisible by a generator — Cox–Little–O'Shea,
   *Ideals, Varieties, and Algorithms*, Ch. 2 §4 (to be checked).
9. Elementary: UFDs are integrally closed; in a complete ultrametric normed space a series with
   terms tending to 0 converges.

**Not closed:** no step is knowingly open. Points a referee should check first:
(a) Lemma 4.3 (the Hurwitz argument behind regularity) — it replaces a one-line claim in AF and is
the only place where curve theory enters; (b) the correction in Remark 8.3 to the filtration used
by AF, and that total degree works everywhere it is used (Lemma 6.1 needs: $Y\mapsto MY$ preserves
the filtration, $\deg_Y(P_jF^j)\le2\delta_1$, Lemma 3.2 holds — all checked above); (c) the
bookkeeping in Section 6, in particular that every constant in (6.8)–(6.9) other than the
displayed powers of $l^k$ is independent of $k$, and that $d_L,H,\kappa,D_B$ are independent of
$\delta_1,\delta_2$ (true: they are fixed in Sections 0 and 5).

---

## 11. Addendum (2026-12-13): the variant with coefficients of geometric growth, and systems with a matrix of rational functions

*Status: written after two referee reads of Sections 0 to 10; this addendum was then read once by a third referee: no serious error; the repairs are listed in 11.5 and the two in 11.3 are made in place.*

### 11.1 Theorem with growth $CR^n$

**Theorem'.** As the Theorem of Section 0, with "2-integral coefficients" replaced by: there are $C > 0$ and $R \ge 1$ with $|f_{b,n}|_2 \le CR^n$ for all coefficients, and $R\,|t_0|_2 < 1$. Same conclusion.

*Proof.* The proof of Sections 1 to 7 uses 2-integrality only through $|f_b|_{\mathcal B} \le 1$, at four places. Each is changed as follows.

1. **Lemma 1.2 and the bound (1.1).** Substitution $w \mapsto f_b(w)$ is defined for $w \in \mathcal A_\rho$ with $R\,\|w\|_\rho < 1$, since the terms $f_{b,n}w^n$ have norm at most $C(R\|w\|)^n \to 0$. The bound (1.1) for a series $g = \sum_{n \ge n_0}g_nt^n$ with $|g_n| \le CR^n$ becomes $|g(w)| \le C(R|w|)^{n_0}$.
2. **Lemma 1.3 and the value $f(t_0)$.** Need $R|t_0| < 1$: the hypothesis. The points $t_k = t_0^{\ell^k}$ satisfy it a fortiori.
3. **Lemma 1.4** (identity principle at $\xi$), hence injectivity in 7.1: need $R|\xi| < 1$, true since $|\xi| \le |t_0|$. The radius $\rho$ in Section 5 is taken with $R(|\xi| + \rho) $ replaced by $R\max(|\xi|, \rho) < 1$, which holds for $\rho \le |\xi|$.
4. **The constant $C_1$ of 6.3 and inequality (6.7).** The coefficients $e'_n$ of the auxiliary series are sums of products of at most $2\delta_1$ coefficients of the $f_b$ and coefficients of the $P_j$; by the ultrametric inequality $|e'_n| \le C_1R^n$ with $C_1 = \max_j|P_j|\cdot(C|c|)^{2\delta_1}$. Then (6.7) reads
   $$\|S_k(G)\|_\rho \le C_1(C_0\beta^k)^{2\delta_1}\bigl(R\,|t_0|^{\ell^k}\bigr)^{p}.$$
   Taking logarithms and dividing by $\ell^k$, the new term $p\log R/\ell^k$ tends to 0 as $k \to \infty$ with $\delta_1, \delta_2$ fixed, so the limiting inequality of 6.7, $p\kappa \le d_L\log H(\delta_1D_B/(\ell - 1) + \delta_2)$, is unchanged, and so is the contradiction with (6.3), (6.4). $\square$

### 11.2 Systems $h(t) = D(t)h(t^\ell)$ with $D$ rational

**Proposition.** Let $h_1, \dots, h_r \in \mathbb{Q}[[t]]$ have 2-integral coefficients and satisfy $h(t) = D(t)h(t^\ell)$ with $D = D'/q$, $D'$ a polynomial matrix over $\mathbb{Q}$, $q \in \mathbb{Q}[t]$, $q(0) \ne 0$, $\det D \not\equiv 0$. Let $t_0 \in \mathbb{Q}^*$, $|t_0|_2 < 1$, with $q(t_0^{\ell^k}) \ne 0$ and $\det D'(t_0^{\ell^k}) \ne 0$ for all $k \ge 0$. If $c \in \mathbb{Q}^r$ and $\sum c_ih_i(t_0) = 0$ in $\mathbb{Q}_2$, then there are $p_i \in \mathbb{Q}[t]$ with $\sum p_ih_i = 0$ and $p(t_0) = c$.

*Proof.* Put $\tilde q = q/q(0)$ and $Q(t) = \prod_{j \ge 0}\tilde q(t^{\ell^j}) \in \mathbb{Q}[[t]]$; the product converges formally since the $j$-th factor is $1 + O(t^{\ell^j})$, and $Q(t) = \tilde q(t)Q(t^\ell)$, $Q(0) = 1$. The coefficient of $t^n$ in $Q$ is a sum of products of coefficients of at most $1 + \lfloor\log_\ell n\rfloor$ factors, so with $2^v = \max(1, \max_i|\tilde q_i|_2)$: $|Q_n|_2 \le 2^{v(1 + \log_\ell n)}$, of polynomial growth; hence for every $R > 1$ there is $C$ with $|Q_n|_2 \le CR^n$. Put $F = Qh$. Then $F(t) = \tilde q(t)Q(t^\ell)\,q(t)^{-1}D'(t)h(t^\ell) = q(0)^{-1}D'(t)F(t^\ell)$, a system with polynomial matrix of determinant $q(0)^{-r}\det D' $, non-zero along the orbit. The coefficients of $F$ satisfy $|F_{i,n}|_2 \le CR^n$ for every $R > 1$; choose $R$ with $R|t_0|_2 < 1$. 2-adically $Q(t_0) = \prod_j\tilde q(t_0^{\ell^j})$ (the partial products are values of the truncations and the tail is bounded by item 1 of 11.1), a product of non-zero factors tending to 1, so $Q(t_0) \ne 0$. Thus $\sum c_iF_i(t_0) = Q(t_0)\sum c_ih_i(t_0) = 0$; Theorem' gives $p_i$ with $\sum p_iF_i = 0$, $p(t_0) = c$; since $Q \ne 0$ in the domain $\mathbb{Q}[[t]]$, $\sum p_ih_i = 0$. $\square$

### 11.3 Choice of a subfamily regular at 0

Let $g = (g_0, g_1, \dots, g_d)$ with $g_0 = 1$ be power series over $\mathbb{Q}$ with $g(t) = \hat B(t)g(t^\ell)$, $\hat B$ polynomial. Let $\mathcal O = \mathbb{Q}[t]_{(t)}$ and $\mathcal R = \{r \in \mathcal O^{d+1} : r\cdot g = 0\}$. $\mathcal R$ is saturated in $\mathcal O^{d+1}$ ($tr \in \mathcal R \Rightarrow r \in \mathcal R$), hence a direct summand over the discrete valuation ring $\mathcal O$; a basis $r^{(1)}, \dots, r^{(s)}$ stays independent modulo $t$. Choose a set $T$ of $s$ indices with the corresponding minor non-zero at $t = 0$, and $S$ its complement. Then $g_T = -\mathrm{Rel}_T^{-1}\mathrm{Rel}_S\,g_S$ with coefficients in $\mathcal O$, so $g = C(t)h$ with $h = g_S$ and $C$ regular at 0, and $h$ is a basis of the $\mathbb{Q}(t)$-span of the $g_i$. Then $h(t) = D(t)h(t^\ell)$ with $D = \Pi_S\hat B(t)C(t^\ell)$ regular at 0, where $\Pi_S$ is the coordinate projection. For $r \in \mathcal R$ the constant term of $r\cdot g = 0$ gives $r(0)\cdot g(0) = 0$. If $\lambda e_0$ lies in the span $V$ of the reduced relations, then $\lambda g_0(0) = \lambda = 0$. So $V \cap \mathbb{Q}e_0 = 0$: deleting coordinate 0 is injective on $V$, the matrix of reduced relations without column 0 still has rank $s$, and $T$ can be chosen inside $\{1, \dots, d\}$, so that $1 \in h$. $D$ is invertible over $\mathbb{Q}(t)$: if $vD = 0$ then $v\cdot h = vD\,h(t^\ell) = 0$, so $v = 0$ since $h$ is independent over $\mathbb{Q}(t)$.

### 11.4 Consequence

For any polynomial system $g(t) = \hat B(t)g(t^\ell)$ of power series with 2-integral coefficients, $g_0 = 1$, and any $t_0 \in \mathbb{Q}^*$ with $|t_0|_2 < 1$: for all $K$ large enough (beyond the finitely many zeros and poles of $q$, $\det D'$ and $C$ along $t_k$), **the values $h_i(t_K)$ are linearly independent over $\mathbb{Q}$**, and every rational linear relation among the values $g_i(t_K)$ is the specialisation of a relation with coefficients in $\mathbb{Q}(t)$ regular at $t_K$ (namely through $g = Ch$). No hypothesis on $\det\hat B$.

### 11.5 Corrections after the read of this addendum (2026-12-13)

1. **11.1, the list of places.** Besides the four items, three routine changes: the rings $\mathcal B$, $\mathcal B_Y$ of Section 1.1 are redefined by $|e_n| \le C(e)R^n$ (still rings, since $R^aR^b = R^{a+b}$); Lemma 1.2(b) in its general form with $\Theta$ becomes $\le C(e)\max(1, \|\Theta\|)^D(R\|w\|)^{n_0}$; Lemma 1.3 is used also with $w = u$ and $w = u^{N_k}$, covered by $R|\xi| < 1$. Nothing else in Sections 1 to 7 uses the size of the coefficients of $f$: Lemma 1.8, Sections 2 to 5, the lower bound 6.6 and 7.2 to 7.4 do not.
2. **11.1 item 3, restated.** $S_u$ needs $R\|u\|_\rho < 1$; by Lemma 1.1(iv) $\|u\|_\rho = \max(|\xi|, \rho) = |\xi|$ since Section 5.4 takes $\rho \le |\xi|$. So the condition is $R|\xi| < 1$, implied by $R|t_0| < 1$, and the choice of $\rho$ does not change.
3. **11.1 item 4, the constant.** At most $\delta_1$ coefficients of $f$ enter each product. $C_1 = \max_j|P_j|\cdot\max(1, C|c|)^{\delta_1}$.
4. **11.2.** The hypothesis $q(t_0^{\ell^k}) \ne 0$ and the argument that $Q(t_0) \ne 0$ are not needed: $c\cdot F(t_0) = Q(t_0)\,(c\cdot h(t_0)) = 0$ in any case. The only orbit condition is $\det D'(t_k) \ne 0$.
5. **11.4, restated.** For all $K$ with $\det D'(t_k) \ne 0$ for $k \ge K$ and $C$ regular at $t_K$: the values $h_i(t_K)$ are linearly independent over $\mathbb{Q}$; and if $c\cdot g(t_K) = 0$ then $c\,C(t_K) = 0$ and $r := (c_T, -c_TC_T(t))$ (in the coordinates $T$, $S$) satisfies $r\cdot g = 0$ identically, is regular at $t_K$, and $r(t_K) = c$; clearing a denominator non-zero at $t_K$ gives polynomial coefficients.

---

## 12. Attribution (added 2026-12-13 after reading the source)

The main theorem of this file is, at the complex place, the linear case of Théorème 1.4 of B. Adamczewski and C. Faverjon, "Méthode de Mahler : relations linéaires, transcendance et applications aux nombres automatiques", Proc. London Math. Soc. 115 (2017) 55 to 90 (arXiv 1508.07158), which rests on theorems of Philippon and of Ku. Nishioka and allows a rational matrix and homogeneous polynomial relations. The regularity statement of Section 4 (Lemma 4.3, Proposition 4.4) is their Lemme 2.2, proved there from the rationality of algebraic Mahler functions (Nishioka, *Mahler Functions and Transcendence*, Theorem 5.1.7); the Hurwitz argument given here is an alternative proof of a known fact. What this file adds, if anything, is the 2-adic place; whether that already follows from the published proofs was not checked.

A direct proof of the one-variable lifting theorem at the complex place, of the same design as the proof in this file, is Theorem 1.2 of B. Adamczewski and C. Faverjon, "A new proof of Nishioka's theorem in Mahler's method" (arXiv 2210.14528). This file was written from their several-variable paper (arXiv 2012.08283) without knowledge of it.

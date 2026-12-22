# The degenerate case $\det A\in J$ of the orbit-closure theorem: reduction to a basis, and denominators by the multiplier device

Written 2026-12-13. Read-only sources: **[OC]** = `topology-lab/LIFTING_ORBIT_CLOSURE_2ADIC.md`
(Theorem G, its lemma numbers), **[1V]** = `LIFTING_ONE_VARIABLE_2ADIC.md` (Sections 1 to 7 and the
addendum 11), **[2V]** = `LIFTING_TWO_VARIABLE_2ADIC.md`, **[AF]** = Adamczewski and Faverjon, arXiv
2012.08283 (text copy `scratchpad/af/af.txt`, used only for its device (8.5) and Remark 8.2), and
**[OB]** = `OPEN_BARRIER.md` Sections 162 to 164. Scripts and outputs are in `session_scripts_2026-12-13/degenerate_case/` (Section 5). Nobody
else has read this file.

## 0. Verdict

**(H3$'$) can be removed.** All three degenerate types (i), (ii), (iii) are covered. The proof has
two parts.

1. **Reduction (Step 1, proposed route correct).** Choose a basis $h$ of the span of
   $(1,G)|_{S_j}$ over $\mathbb Q(S_j)$, taken as a subfamily. Then $h=D\,\overline M^*h$ with
   $D\in GL_s(\mathbb Q(S_j))$. Lemma 2.C of [OC] with Skolem–Mahler–Lech (SML) makes $D$ regular
   and invertible at every orbit point from some level on.
2. **Rational $D$ (Step 2, proposed route corrected).** Do not use the infinite product
   $Q=\prod_j q(\overline M^j\cdot)$ of [1V] 11.2. In several variables it has two problems:
   - its coefficients have unbounded denominators $q(0,\tau^jy)$;
   - along the analytic curves, $1/q(\overline M^ju)$ need not lie in a fixed $\mathcal A_\rho$
     (Section 3.2).

   Use instead [AF]'s scalar multiplier (their $b_k(z)$, (8.5) and Remark 8.2). Multiply the curve
   matrices by the polynomial scalar $q_k(u)=\prod_{j<k}q(\overline M^ju)$, and homogenise the
   auxiliary polynomials in $Y$ with this scalar. The upper bound, the lower bound and the counting
   then go through with one extra constant in the height. Neither regularity of $C$ or $D$ at
   $t=0$ nor any lower bound on $|q(0,y_k)|_2$ is needed.

   This is written out as a list of changes to [OC]/[1V] (Section 3.3), not line by line.

**Result (Theorem G$^*$, Section 4).** Assume (H1), (H2) (after passing to $\sigma^q$; [OC] 0.2) and
SML. For every residue class $j$ there is $K_j$ such that for every $K\ge K_j$ with $K\equiv j$:
* the 2-adic values $h(z^{(K)})$ are linearly independent over $\mathbb Q$;
* every rational relation $c$ among $(1,G)(z^{(K)})$ is the value at $z^{(K)}$ of a formal relation
  on $S_j$ that is regular there;
* hence $c\cdot(1,G^{\mathbb R}(z^{(K)}))=0$ whenever the $G_a$ converge at the real point.

The assembly of `OPEN_BARRIER.md` Section 163 then applies unchanged (Section 4.3).

**Numerics (Step 4).** Four examples: type (i) with $r=0$ and with $r=2$, type (ii) on both
classes, and type (iii).
* Rank on $S$ is $2,3,3,3,3$ out of $4,5,5,5,5$.
* $D$ is computed exactly; it has no zero or pole at the orbit points $k\le24$ (checked mod $P$).
* The relations of $(1,G)(z^{(K)})$ modulo $2^{1000}$, kept only if they still vanish modulo
  $2^{3000}$, are exactly the predicted ones: 2 in every case, spanning the specialised formal
  relations.
* The basis values $h(z^{(K)})$ show none (Section 5).

---

## 1. Setting

As in [OC] Section 0.
* $f=(1,G_1,\dots,G_d)^T$ satisfies $f(z)=A^+(z)f(Mz)$.
* After passing to $\sigma^q$, (H2) holds, and $A$, $M$ are replaced by $A_q$, $M^q$ (still written
  $A$, $M$).
* Fix a residue class $j$. $S=S_j$ is the closure of $\{z^{(k)}:k\equiv j,\ k\ge k_*\}$ (a coset),
  with coordinates $(t,y)$. $\rho$ is restriction to $S$, $\bar f=\rho f\in\mathbb Q[y^{\pm1}][[t]]^{d+1}$,
  and $\bar f=\bar A^+\,\overline M^*\bar f$ ([OC] Lemma 1.D).
* $\mathrm{pt}_k:=(t_k,y_k)=\psi^{-1}(z^{(k)})$.
* $\mathcal K:=\mathbb Q(t,y)=\mathbb Q(S)\subset\mathbb Q(y)((t))$. $\overline M^*$ is a field
  endomorphism of $\mathbb Q(y)((t))$ preserving $\mathcal K$ ([OC] 1.D(b)): it sends a series to a
  series because each $t$-coefficient maps to a single term.

---

## 2. Step 1: the reduction

**Lemma R.** Let $s:=\dim_{\mathcal K}\mathcal K\bar f_0+\dots+\mathcal K\bar f_d$.
(a) There is a set $\Sigma\ni0$ of $s$ indices such that $h:=\bar f_\Sigma$ is a basis, and a
unique $C\in M_{(d+1)\times s}(\mathcal K)$ with $\bar f=C\,h$ (with $C_\Sigma=I$).
(b) $h=D\,\overline M^*h$ with $D:=\Pi_\Sigma\,\bar A^+\,\overline M^*(C)\in M_s(\mathcal K)$.
(c) $D\in GL_s(\mathcal K)$.
(d) $h$ is linearly independent over $L(t,y)$ for every number field $L$.

*Proof.*
(a) The constant $\bar f_0=1$ is non-zero, so it extends to a basis taken from the family.
(b) $h=\Pi_\Sigma\bar f=\Pi_\Sigma\bar A^+\overline M^*(\bar f)=\Pi_\Sigma\bar A^+\,\overline M^*(C)\,\overline M^*(h)$.
(c) If $vD=0$ with $v\in\mathcal K^s$, then $v\cdot h=vD\,\overline M^*h=0$, so $v=0$ by
independence. A square matrix with zero left kernel is invertible. This is [1V] 11.3's argument
verbatim; injectivity of $\overline M^*$ is not even needed here (it is needed in Section 4 of
[OC], where $\overline M^*h=D^{-1}h$ gives $\hat\sigma(\mathcal K_L)\subseteq\mathcal K_L$).
(d) If $\sum_i\omega_iv_i\cdot h=0$ with $v_i\in\mathcal K^s$ and $\omega$ a $\mathbb Q$-basis of
$L$, then each $t^n$-coefficient is $\sum_i\omega_i\cdot(\text{element of }\mathbb Q(y))$. So
$v_i\cdot h=0$ for all $i$. $\square$

Choosing $\Sigma\ni0$ is not needed by anything below ([1V] does not use $f_1=1$); it is kept for
convenience. Unlike [1V] 11.3, no condition at $t=0$ is imposed (see 3.3, item C7).

**Write $D=D'/q$** with $D'\in M_s(\mathbb Q[t,y^{\pm1}])$ and $q\in\mathbb Q[t,y^{\pm1}]\setminus0$
($t$-denominators are moved into $q$, so $q$ may contain a power of $t$). Let $q_C$ be a common
denominator of $C$. Put
$$q_n:=\prod_{i<n}\overline M^{*i}q,\qquad D'_n:=D'\cdot\overline M^*D'\cdots\overline M^{*(n-1)}D'.$$
Then
$$q_n\,h=D'_n\,\overline M^{*n}h\quad\text{in }\mathbb Q[y^{\pm1}][[t]]^s\tag{2.1}$$
(induction on $n$; all objects are polynomials times series).

**Lemma R'.** Assume (H1), (H2) and SML. There is $K_S\ge k_*$ such that, for all $k\ge K_S$ in the
class, $q(\mathrm{pt}_k)\,\det D'(\mathrm{pt}_k)\,q_C(\mathrm{pt}_k)\ne0$.

*Proof.* $q$, $\det D'$ (non-zero since $D$ is invertible) and $q_C$ are non-zero elements of
$\mathbb Q[t^{\pm1},y^{\pm1}]$. By [OC] Lemma 2.C their orbit zero sets are small, hence finite by
SML ([OC] 2.B, Cor. 2.D). $\square$

**Which cases this covers.** All of them. Lemma R uses nothing about $\det A$.
* (i) $\det A\equiv0$: $\rho_j(\det A_q)=0$ on every component.
* (iii) $\det A\ne0$ but $\det A\in J_j$: the same on that component.
* (ii) Zero on one residue class of $\sigma$, e.g. $0\to02$, $1\to31$, $2\to30$, $3\to12$, code 0001.
  - Here $\det A=z_3(z_0-z_1)$, and the eigenvalues $2,\pm\sqrt2,0$ give $q=2$.
  - (H2) fails for $\sigma$ itself. Under (H2) the orbit zero set of $\rho(\det A)$ would be finite
    or everything (2.C with SML), not the even levels.
  - For $\sigma^2$: on $S_{\rm even}=\{z_1=z_0,\ z_2z_3=z_0^2\}$, $\rho(\det A)=0$. On
    $S_{\rm odd}=\{z_2=z_1,\ z_3=z_0\}$, $\rho(\det A)\ne0$, but $M(S_{\rm odd})\subseteq S_{\rm even}$,
    so $\rho_{\rm odd}(\det A\circ M)=0$.
  - Hence $\rho_j(\det A_2)=\rho_j(\det A)\,\rho_j(\det A\circ M)=0$ on **both** components, as
    `OPEN_BARRIER.md` 164 item 2 says.
  - The reduction applies per component: on each, $(1,G)|_{S_j}$ has rank 3 (Section 5).

**Infinitely many orbit zeros on a component without vanishing on it?** Impossible under
(H1), (H2) and SML:
* a non-zero $F\in\mathbb Q[t^{\pm1},y^{\pm1}]$ has a small orbit zero set (2.C), hence a finite one
  (SML);
* $S_j$ is the Zariski closure of the tail.

Without SML, "small" does not exclude an infinite bad set. Lemma R' (and with it Theorem G$^*$ for
**all** large $K$) uses SML exactly here, as Theorem G does under (H3).

**After the reduction** the new determinant $\det D'$ (and $q$) is non-zero at all orbit points of
the class from $K_S$ on, by R'.

---

## 3. Step 2: a rational matrix

### 3.1 Where [1V] uses that $B$ is a polynomial

Checked against Sections 1 to 7.
* **Lemma 1.3**, $f(w)=B_k(w)f(w^{l^k})$ in $\mathcal A_\rho$: needs $B_k(w)\in M_m(\mathcal A_\rho)$.
* **Lemma 1.8**: integrality and sizes of $\Delta_kB_k(t_0)$.
* **Lemma 5.2(b)**: $\|\Theta_k\|_\rho\le C_0\beta^k$. **5.2(d)**: Lemma 1.3 at $w=u$.
* **6.5**: through 5.2. **6.6**: through 1.8.
* **7.4**: $\mathrm{adj}\,B_{k_0}$ polynomial.
* Remark 8.1 of [1V] says so: "a rational $B$ would need [the denominators $b_k$ of AF (8.5)]".

Sections 2 and 3 already allow rational coefficients (values defined off finitely many points).
Section 4 needs only $\det B\ne0$ in $\mathbb Q(t)$.

**Answer to "does 'B rational, regular and invertible at all orbit points from K on' work directly,
with denominators tracked in 1.8?"** Only half.
* The height side (1.8, 6.6) works with tracked denominators.
* The analytic side (1.3, 5.2) does not work directly in several variables, by 3.2.
* In one variable with $q(0)\ne0$ it does: $q(u^{l^j})\to q(0)$ in $\mathcal A_\rho$, so $q(u^{l^j})$
  is a unit of a fixed $\mathcal A_\rho$ for all $j$, after shrinking $\rho$ for finitely many $j$.

### 3.2 Where the product route, and the direct route, fail (precise)

On $S$, $q(\overline M^j(t,y))=q_0(\tau^jy)+O(t)$ with $q_0:=q(0,y)\in\mathbb Q[y^{\pm1}]$. Along the
curve $w_j=\overline M^ju$ ([OC] 6.1) the $s=0$ value of $q_0(\tau^ju_y)$ is $q_0(y_{k_0+j})$, and
its variation is at most $|q_0|\,\rho$. Indeed $(\xi+s)^m-\xi^m$ has Gauss norm $\le\rho$ for
$|\xi|=1$, $\rho<1$, since binomial coefficients are 2-adic integers.

So $q(w_j)$ is a unit of $\mathcal A_\rho$, with inverse of norm $1/|q_0(y_{k_0+j})|$, exactly when
$|q_0(y_{k_0+j})|_2>|q_0|\rho$. **For a fixed $\rho$ this fails as soon as
$\inf_m|q_0(y_m)|_2=0$.** That can happen:
* take $q_0=y-1$ and $y_m=3^{-e_m}$;
* then $|3^{e}-1|_2=2^{-(v_2(e)+2)}$ for even $e$;
* so $|q_0(y_m)|\to0$ along any subsequence with $v_2(e_m)\to\infty$ (for instance $e_m=c\,2^m$,
  which needs an eigenvalue 2 of $M$ on $W_0/\mathbb Q\mathbb 1$ and $l\ge3$).

The same quantities are the denominators of the $t^n$-coefficients of
$Q=\prod_j\tilde q(\overline M^{*j}\cdot)$ (normalised by $q_0(\tau^jy)$). These are $\prod_{j\le\log_ln}q_0(\tau^jy)$,
unbounded in $j$. The Liouville step of [OC] 2.C bounds each one at the exact orbit point,
$|q_0(y_m)|\ge c\,3^{-2d_LE_m}$, but not on a disc around it. This is exactly the "missing lemma"
of [OC] Section 5. **It is not needed**; 3.3 avoids it.

(In all four examples of Section 5 the chosen basis happens to give $q(0,y)=\pm1$, a unit, so the
product route would also work there. Whether a basis with $q(0,y)$ a monomial always exists is not
decided here.)

### 3.3 The multiplier device: Theorem G with a rational matrix

**Proposition Q.** Assume (H1), (H2), SML.
* Let $h$ be a subfamily of $\bar f$ on $S$ with $h=D\overline M^*h$, $D=D'/q\in GL_s(\mathcal K)$,
  as in Section 2.
* Let $K\ge K_S$ (Lemma R'), and $c\in\mathbb Q^s$ with $c\cdot h(\mathrm{pt}_K)=0$ in $\mathbb Q_2$.

Then there is $p\in\mathbb Q[t,y^{\pm1}]^s$ with $p\cdot h=0$ and $p(\mathrm{pt}_K)=\lambda c$ for
some $\lambda\in\mathbb Q^\times$.

(Here $h(\mathrm{pt}_K)=\Pi_\Sigma f(z^{(K)})$: the value of the restricted series is the value of
$f$ by 2-adic regrouping, [OC] table, row 1.3.)

*Proof.* Theorem G's proof ([OC] Sections 2 to 6 with [1V]/[2V]), with base level $K$ (in place of
$K_s$), $\bar A^+$ replaced by $D$, and the following changes. Notation:
* $\xi=\mathrm{pt}_{k_0}$ with $k_0\ge K$ chosen as in [OC] 5.2;
* $u=\xi+s$ in $r+1$ variables $s$;
* $w_k=\overline M^{k-k_0}u$;
* $n_k:=k-k_0$;
* $D_{[a,b)}:=D(\mathrm{pt}_a)\cdots D(\mathrm{pt}_{b-1})$, defined and invertible for
  $K\le a\le b$ by R'.

* **C1 (functional equation at points).** Evaluate (2.1) at $\mathrm{pt}_a$ (substitution of
  constants, [OC] 1.3'') and divide by $q_n(\mathrm{pt}_a)\ne0$. This gives
  $h(\mathrm{pt}_a)=D_{[a,a+n)}h(\mathrm{pt}_{a+n})$. Hence, with
  $c_k:=c\,D_{[K,k)}$, $c_k\cdot h(\mathrm{pt}_k)=0$ for all $k\ge K$, replacing (1.2).
* **C2 (ideal, relation matrix).**
  - $I_L:=\{P\in L(t,y)[Y]:P(D_{[K,k)},\mathrm{pt}_k)=0$ for all large $k\}$, and
    $\sigma(P):=\sum a_\nu(\overline M(t,y))(YD)^\nu$.
  - Shift invariance ([1V] 2.2(b)) needs $D$ regular at $\mathrm{pt}_k$ for large $k$: R'.
  - $\det Y\notin I_L$: R'.
  - Lemma 2.3 (Nullstellensatz over $\mathbb Q(t,y)$) and Lemma 2.4 are verbatim. Lemma 2.4 gives
    $P(\varphi D_n,\overline M^n(t,y))=0$ in $\overline{\mathcal K}$ for $P\in I\cap\mathbb Q[Y,t,y^{\pm1}]$.
* **C3 (curves; the device).** Let $\iota:\mathcal K(\theta)\to\mathrm{Frac}\,L_v[[s]]$ be the
  embedding of [1V] 5.4 in $r+1$ variables. It is defined on $\mathcal K$ because a non-zero
  Laurent polynomial maps to a non-zero series, as $u_{y,i}$ are units. Put
  $$\Theta_k:=\Xi\,\Phi\,\iota(D_{n_k}),\qquad\widetilde\Theta_k:=q_{n_k}(u)\,\Theta_k=\Xi\,\Phi\,D'_{n_k}(u),\qquad Q_k:=q_{n_k}(u)\in\mathcal A_\rho ,$$
  with $\Xi:=D_{[K,k_0)}\Phi(0)^{-1}$.
  - $\widetilde\Theta_k$ and $Q_k$ are in $\mathcal A_\rho$, since $D'$ and $q$ are Laurent
    polynomials in the $y$-units and polynomials in $t$.
  - $\|D'(w_j)\|_\rho\le\beta:=\max(1,|D'|)$ and $\|q(w_j)\|_\rho\le\max(1,|q|)$ ([OC] 6.1).
    Hence $\|\widetilde\Theta_k\|,\|Q_k\|\le C_0\beta^k$.
  - At $s=0$: $\Theta_k(0)=D_{[K,k)}$ and $Q_k(0)=q_{n_k}(\xi)=\prod_{k_0\le i<k}q(\mathrm{pt}_i)\neq0$.
  - $\Theta_k$ itself need not lie in $\mathcal A_\rho$, and it is never used there.
* **C4 (homogenised substitution).** For $e=\sum_Dt^De_D(Y,y)\in\mathcal B_Y$ of $Y$-degree
  $\le n$, put
  $$\widetilde S^{(n)}_k(e):=\sum_D e_D^{[n]}(\widetilde\Theta_k,Q_k;w_{k,y})\,w_{k,t}^D\in\mathcal A_\rho,\qquad e_D^{[n]}(Y,Y_0):=Y_0^{\,n}e_D(Y/Y_0).$$
  It converges as [1V] Lemma 1.2, with the bound $\le\sup|e_D|\max(1,\|\widetilde\Theta_k\|,\|Q_k\|)^n\|w_{k,t}\|^{D_0}$.
  - $\widetilde S^{(a+b)}(ee')=\widetilde S^{(a)}(e)\,\widetilde S^{(b)}(e')$: the Cauchy-product
    argument of [1V] 1.2(a), because $(ee')_D^{[a+b]}=\sum e_{D'}^{[a]}e'^{[b]}_{D-D'}$.
  - $\widetilde S^{(n+1)}=Q_k\widetilde S^{(n)}$.
  - For a polynomial $P$ (finite sum), $\widetilde S^{(n)}(P)=Q_k^{\,n}\,P(\Theta_k,w_k)$ in the
    field $\mathrm{Frac}\,L_v[[s]]$.
  - At $s=0$: $\widetilde S^{(n)}(e)(0)=q_{n_k}(\xi)^n\,e(D_{[K,k)},\mathrm{pt}_k)$.
* **C5 (the three identities of [1V] 5.2(d),(e), 6.4).**
  - $\widetilde S^{(1)}_k(F)=c\,\Xi\Phi\,D'_{n_k}(u)\,h(w_k)=Q_k\cdot\mathfrak h$, with
    $\mathfrak h:=c\,\Xi\Phi\,h(u)$, by substituting $u$ in (2.1). [$\mathfrak h$ is the fixed
    function of the Key Lemma.]
  - If $P\in L[Y][S]$, $\deg_YP\le n$ and $P(\Xi Y)\in I_L$, then $\widetilde S^{(n)}_k(P)=Q_k^n\,\iota\big(P(\Xi\varphi D_{n_k},\overline M^{n_k}(t,y))\big)=0$ (C2, C4).
  - $F(D_{[K,k)},\mathrm{pt}_k)=c_k\cdot h(\mathrm{pt}_k)=0$ (C1).
* **C6 (upper bound and lower bound).** Let $E'=\sum_{j\le\delta_1}P_jF^j=E\,F^{v_0}$ and
  $G=E'-E'_{<p}$ as in [1V] 6.3–6.5 / [OC] 6.1''. All $Y$-degrees are $\le2\delta_1$, and
  $\deg_YE\le2\delta_1-v_0$.
  - By C5, $\widetilde S^{(2\delta_1)}(E'_{<p})=0$. So
    $\|\widetilde S^{(2\delta_1)}(G)\|\le C_1(C_0\beta^k)^{2\delta_1}2^{-p\,l^k}$ ([OC] 6.8'').
  - Also $\widetilde S^{(2\delta_1)}(G)=\widetilde S^{(2\delta_1-v_0)}(E)\,Q_k^{v_0}\,\mathfrak h^{v_0}$.
    Comparing $s^{\lambda_0}$-coefficients (with $\lambda_0$ the order of $\mathfrak h^{v_0}$; $Q_k$
    has $s=0$ value $q_{n_k}(\xi)$, and the product's lowest coefficient is that of the factors)
    gives
    $$|q_{n_k}(\xi)^{2\delta_1}x_k|\le A_1(C_0\beta^k)^{2\delta_1}2^{-p\,l^k},\qquad x_k:=P_{v_0}(D_{[K,k)},\mathrm{pt}_k).$$
  - **Lower bound for the same number** $\eta_k:=q_{n_k}(\xi)^{2\delta_1}x_k$, non-zero for
    $k\in\mathcal N$:
    - $q_{n_k}(\xi)^{|\nu|}D_{[K,k)}^\nu=(D_{[K,k_0)}D'_{[k_0,k)})^\nu$ (with
      $D'_{[a,b)}:=\prod D'(\mathrm{pt}_i)$), so $\eta_k$ involves only values of Laurent
      polynomials at the points, and the fixed matrix $D_{[K,k_0)}$ (whose denominator goes into
      $a_P$).
    - A monomial $t^Dy^a$ at $\mathrm{pt}_i$ is $2^{Dl^i}3^{-(De_d+\sum a_i\varepsilon_i)\cdot v_i}$,
      so it becomes an integer of size $\le6^{c\,l^i}$ after multiplying by $3^{c\,l^i}$, where $c$
      depends only on the supports of $D'$ and $q$.
    - Hence, as in [1V] 1.8 / [OC] 6.9'',
      $a_P\,3^{c'(\delta_1+\delta_2)l^k}\,\mathrm{den}^{k\delta_1}\,\eta_k\in\mathcal O_L\setminus0$,
      with house $\le N_PA_P\,C^{k\delta_1}\,6^{\,l^k(c_D\delta_1+\delta_2)}$, $c_D$ depending only on
      $D',q$.
  - The contradiction is [OC] Section 3 with $\delta_1$ replaced by $c_D\delta_1$ on the height
    side. Choose $\delta_1$ with $\kappa\omega\ge d_L\theta+1$, then $\delta_2$ with
    $\delta_2+1-\kappa(\epsilon+2)>d_L\theta c_D\delta_1$. Since $p\asymp\delta_2\delta_1^{1/(r+1)}$,
    the argument is unchanged.
  - Note: no lower bound on $|q_{n_k}(\xi)|_2$ is used. The upper and the lower bound concern the
    same product $\eta_k$, so a small (even $t$-divisible) $q$ does no harm.
* **C7 (regularity at $t=0$ is not used).** $q$ enters only through C3–C6 and R'. [1V] 11.3's
  choice of a subfamily with $C$ regular at $0$ served only the product of 11.2.
* **C8 (unchanged).**
  - [OC] Section 4 (regularity of $\mathcal K_L=L(t,y)(h)$, using $\overline M^*h=D^{-1}h$).
  - Lemma 1.4'' (identity principle).
  - The counting Lemmas 3.A, 3.3'', 6.1'': $h$ is a subfamily of $\bar f$, so its $t^D$-coefficients
    lie in $L[S]_D$.
  - The parameters.
  - 7.1–7.3 (descent) give $p_0\in\mathbb Q[t,y]^s$, $p_0\cdot h=0$, $p_0(\mathrm{pt}_{k_0})=c_{k_0}$.
* **C9 (transport back to $K$, replacing [OC] 6.4).** With $n=k_0-K$, put
  $\tilde p:=q_n\cdot\overline M^{*n}(p_0)\,\mathrm{adj}(D'_n)$. By (2.1),
  $\mathrm{adj}(D'_n)q_nh=\det(D'_n)\overline M^{*n}h$, so $\tilde p\cdot h=\det(D'_n)\,\overline M^{*n}(p_0\cdot h)=0$. Further,
  $$\tilde p(\mathrm{pt}_K)=q_n(\mathrm{pt}_K)\,c\,D_{[K,k_0)}\,\mathrm{adj}D'_n(\mathrm{pt}_K)=c\,\det D'_n(\mathrm{pt}_K),$$
  which is non-zero by R'. $\square$

**Corollary Q'.** If $h$ is the basis of Lemma R, then for $K\ge K_S$ the values
$h(\mathrm{pt}_K)$ are linearly independent over $\mathbb Q$. Indeed $p\cdot h=0$ forces $p=0$
(Lemma R(d)), so $\lambda c=p(\mathrm{pt}_K)=0$.

---

## 4. Step 3: transfer back, and the target statement

**Theorem G$^*$.** Assume (H1), (H2) (for $\sigma^q$) and SML. No hypothesis on $\det A$. For each
class $j$ and each $K\ge K_S$ ($K\equiv j$):
1. $h(z^{(K)})$ is $\mathbb Q$-linearly independent;
2. if $c\in\mathbb Q^{d+1}$ and $c\cdot f(z^{(K)})=0$ in $\mathbb Q_2$, there is
   $p\in\mathbb Q[z]^{d+1}$ with $\rho(p\cdot f)=0$ and $p(z^{(K)})=\lambda c$, $\lambda\ne0$;
3. hence $c\cdot f^{\mathbb R}(z^{(K)})=0$ whenever every $G_a$ converges at the positive real point
   $z^{(K)}$.

*Proof.*
* $f(z^{(K)})=\bar f(\mathrm{pt}_K)$, and $q_C(\mathrm{pt}_K)\bar f(\mathrm{pt}_K)=(q_CC)(\mathrm{pt}_K)h(\mathrm{pt}_K)$
  (substitution of constants in $q_C\bar f=(q_CC)h$).
* So $c\,C(\mathrm{pt}_K)$ is a rational relation among the $h(\mathrm{pt}_K)$, hence $0$ by Q'.
* In the coordinates $T=\{0..d\}\setminus\Sigma$ and $\Sigma$, $C=\binom{C_T}{I}$. Put
  $r:=(c_T,\,-c_TC_T)\in\mathcal K^{d+1}$. Then $r\cdot\bar f=c_T(\bar f_T-C_Th)=0$, and $r$ is
  regular at $\mathrm{pt}_K$, with $r(\mathrm{pt}_K)=(c_T,-c_TC_T(\mathrm{pt}_K))=(c_T,c_\Sigma)=c$
  since $cC(\mathrm{pt}_K)=c_TC_T(\mathrm{pt}_K)+c_\Sigma=0$.
* $r':=q_Cr\in\mathbb Q[t,y^{\pm1}]^{d+1}$ has $r'\cdot\bar f=0$ and $r'(\mathrm{pt}_K)=q_C(\mathrm{pt}_K)c$.
* Lift to $\mathbb Q[z]$ and evaluate at the real place exactly as [OC] 6.4 (multiply by
  $\rho(z^{n_1})$, using 3.3'' fact 1) and 6.5. $\square$

**4.1 Real place.** Unchanged from [OC] 6.5: the grouping by classes modulo $\Lambda$ uses only
$\rho(p\cdot f)=0$.

**4.2 Effectivity.** $K_S$ comes from SML and is not effective. In the examples, every level checked
is good (Section 5).

**4.3 The assembly ([OB] 163) applies unchanged.**
* It needs one rational relation at some large level $K$ of some class:
  $c_K=c'\,\mathrm{diag}(1,A_K(\alpha))$, which holds 2-adically without any invertibility.
* It needs its real counterpart, given by Theorem G$^*$(3).
* The real functional equation then gives $c'\cdot f^{\mathbb R}(\alpha)=c_K\cdot f^{\mathbb R}(z^{(K)})=0$.
* If $c_K=0$ (possible only in the degenerate case), the last display holds trivially.

So the statement of [OB] 164 item 3 holds **without** "$\det A(M^k\alpha)\ne0$ for all large $k$",
given (H1) and SML. This holds for primitive $\sigma$ (with $q$ from (H2)). The chain: (H1),
Theorem G$^*$ (this file plus [OC], [1V], [2V]), [OB] Sections 133, 154, 160, 163.

---

## 5. Step 4: the examples

Scripts are in this folder; every run is under 40 s.

| example | rule | code | type | $q$ | $r$ | rank $s$ of $(1,G)\vert_S$ | basis $h$ |
|---|---|---|---|---|---|---|---|
| i_r0 | 01, 20, 20 | 001 | (i) | 1 | 0 | 2 of 4 | $1,G_0$ |
| i_r2 | 01, 03, 03, 21 | 1110 | (i) | 1 | 2 | 3 of 5 | $1,G_0,G_1$ |
| ii, even | 02, 31, 30, 12 | 0001 | (ii) | 2 | 1 | 3 of 5 | $1,G_0,G_1$ |
| ii, odd | same | same | (ii) | 2 | 1 | 3 of 5 | $1,G_0,G_1$ |
| iii | 011, 013, 031, 032 | 0001 | (iii) | 1 | 0 | 3 of 5 | $1,G_1,G_2$ |

* All are primitive with (H1).
* i_r2 was found by `find_i.py` (det $A\equiv0$, $r\ge1$).
* For (iii), $\det A=-z_0^3z_1z_3(z_1-z_3)$, and $S$ is the diagonal from level 2 on.

**Relations (by hand, then checked).** Besides the universal $U=(-1,1-z_0,\dots,1-z_{d-1})$, each
case has one relation from a left kernel vector $w$ of $A$ (or of $A_2$) on $S$:
* **i_r0:** $w=(-z_0,1,z_0z_2)$. Since $wA\equiv0$, this is a polynomial identity
  $-z_0G_0+G_1+z_0z_2G_2=0$ on the whole torus.
* **i_r2:** $-z_0G_0+G_1-z_2G_2+G_3=0$, identically. Odd positions hold 1 or 3, and follow a 0 or a 2.
* **ii, even:** $-z_0G_0-z_0G_1+G_2+z_0z_3G_3=0$ on $S_{\rm even}$, since $wA\in J_{\rm even}$.
* **ii, odd:** $w(Mz)\,\mathrm{adj}A(z)\cdot G=0$ on $S_{\rm odd}$.
* **iii:** $-z_0(1+z_1)G_0+G_1+G_2+G_3=0$ on $\{z_1=z_3\}$. With $U$, on the diagonal this gives
  $G_0=1/(1-t^3)$ (letter 0 sits exactly at multiples of 3), so $\{1,G_0\}$ is dependent and $h$
  must avoid $G_0$.

`rank_on_S.py` / `run2.py` compute the rank by generic specialisation: a random point of $S$ mod $P$
(orbit point times a random point of the subtorus), and the growth of the number of relations of
$t$-degree $\le e$. They also list all independent subfamilies containing 1. For (ii) odd, the
second relation first appears at $t$-degree about 6.

**$D$ and its poles** (`dmatrix.py`, exact, on $S$ via $\psi$):
* **i_r0:** $D=\begin{pmatrix}1&0\\ t/(1-t^2)&1-t\end{pmatrix}$, $\det D=1-t$. $C$ has denominator
  $(t-1)^2(t+1)$. In one variable this is [1V] 11.2's form.
* **i_r2** ($z=(ty_1,ty_2,ty_2,t)$):
  - $C$ has denominator $1-t^2y_2$;
  - $D$ has denominator $t^4y_1y_2^2-1$;
  - $\det D=-ty_1(t^2y_1+1)(t^2y_2-1)/(t^4y_1y_2^2-1)$.
* **ii, even** ($z=(ty,ty,ty^2,t)$): $D$ has denominator
  $(t^4y^4+1)(t^8y^8-t^4y^4-t^4y^2+1)$, and $\det D$ is a ratio of products of such factors.
* **ii, odd** ($z=(t,ty,ty,t)$): $D$ has denominator
  $t^{32}y^{16}-\dots-t^4y+1$, of degree 32 in $t$.
* **iii:** $D=\begin{pmatrix}1&0&0\\-(t^2+t)/(t^9-1)&t&t^2\\-(t^8+t^5)/(t^9-1)&-t^2&-t^2\end{pmatrix}$,
  $\det D=t^3(t-1)$.

In every case the denominators have value $\pm1$ at $t=0$ (so $q(0,y)$ is a unit here), and the
orbit scan finds no zero of $\det D$'s numerator, $\det D$'s denominator or $C$'s denominator for
levels $k\le24$ in the class (mod $P=2^{61}-1$).

**2-adic test** (`lll_check.py`, output `lll_check.out`). Compute $x=(1,G)(z^{(K)})$ modulo
$2^{1000}$ and modulo $2^{3000}$ (exact integers). LLL-reduce $\{c:c\cdot x\equiv0\bmod2^{1000}\}$ and
keep the reduced vectors that still vanish modulo $2^{3000}$.

| example | levels $K$ | persistent relations of $(1,G)$ | rank of (predicted $U,W$ + found) | $h$: persistent relations |
|---|---|---|---|---|
| i_r0 | 2, 3, 4 | 2 (log2 norms 4.5 to 31.7) | 2 | 0 |
| i_r2 | 2, 3, 4 | 2 (7.0 to 24.7) | 2 | 0 |
| ii | 3, 4, 5, 6 (both classes) | 2 (11.7 to 221.2) | 2 | 0 |
| iii | 2, 3 | 2 (10.0 to 53.8) | 2 | 0 |

The predicted relations hold modulo $2^{3000}$ in every case.

A caution on the method: an "LLL short vector" alone is misleading when a value has large 2-adic
valuation. In (iii), $G_2(z^{(K)})\equiv0\bmod2^{17l^K}$, because the first 2 sits at position 17.
This gives a near-relation of norm about $2^{270}$ against a generic $2^{333}$ in the $h$-lattice. The
persistence test modulo $2^{3000}$ removes it: it is not a relation.

---

## Status

**Proved here in full**, given [OC], [1V], [2V] as refereed and SML:
* Lemma R (basis, invertible $D$) and R' (finitely many bad levels).
* Case (ii) analysis: after $\sigma^q$, $\rho_j(\det A_q)=0$ on every component.
* The impossibility of infinitely many but not all orbit zeros on a component.
* The transfer back (Theorem G$^*$ from Proposition Q).
* The precise failure of the product and the direct routes (3.2).

**Proved assuming a stated result:**
* Proposition Q, i.e. Theorem G for a rational matrix $D$. It is written as the change list C1–C9
  over Theorem G. That proof is itself a change list over [1V]/[2V], and the referees did not verify
  it line by line ([OB] 164 item 1).
* The new ingredient is the multiplier device C3–C6 ([AF] (8.5) and Remark 8.2, transposed to Gauss
  norms). It is written out in the detail above, not as a full rewrite of [1V] Sections 5 and 6.

**Hence:** (H3$'$) is removed, and Theorem G$^*$ holds for every coding $\pi$ of every $\sigma$ with
(H1), all large $K$ in each class, types (i), (ii), (iii) alike.

**Not done / open:**
* Effectivity of $K_S$ (SML).
* Whether a basis with $q(0,y)$ a monomial always exists (not needed).
* A referee read of C3–C6.

**Least-sure points:**
1. C4–C6: multiplicativity of the homogenised substitution on infinite series, and the
   $s^{\lambda_0}$ comparison with the extra factor $Q_k^{v_0}$. The product's lowest coefficient
   uses $Q_k(0)\ne0$ and $\mathfrak h^{v_0}$ of order exactly $\lambda_0$, and $\lambda_0$ does not
   depend on $k$.
2. That nothing else in Theorem G's unwritten Section 5–7 changes uses $\bar A^+$ polynomial
   (checked against [1V] only; [2V] Sections 5 and 7 not re-read).
3. The numerics: the rank comes from one random specialisation mod $P$, and the LLL tests only reach
   small $K$.

---

## Corrections after the first read (2026-12-13; one independent referee, verdict: correct after these minor repairs)

1. **Section 3.2 is wrong as stated.** "$q(w_j)$ is a unit exactly when $|q_0(y_{k_0+j})| > |q_0|\rho$" is only a sufficient condition, and the example given there does not fail: for $y_m = 3^{-c2^m}$ the derivative factor $|2^j|_2$ cancels the smallness of $|3^{c2^m} - 1|_2$, so a fixed small $\rho$ works; that configuration occurs in example ii-odd. Read 3.2 as: *the direct route (starting beyond the bad levels and inverting $q$ on a fixed polydisc) is not proved in general*; a genuine failure would need a non-contracting map on the degree-zero coordinates (odd determinant) with exponent sequences of unbounded 2-adic valuation. The use of the multiplier is unaffected.
2. $\beta$ must be $\max(1, |D'|, |q|)$, so that it also bounds $\|Q_k\|$.
3. $D_n := q_n^{-1}D'_n$ (used before being defined).
4. The denominator factor in the lower bound is $\mathrm{den}^{O(\delta_1n_k)}$, absorbed in the constants.
5. The documented precision run is `lll_check.py 1000`; the script's default is 1200 (same conclusion).
6. Case (ii) in general: if $\rho_j(\det A) \equiv 0$ on one residue class, then for every class the determinant of the system of $\sigma^q$ contains a factor $\det A(M^iz)$ with $M^iz \in S_j$, hence vanishes on that class.
7. The theorem of Skolem, Mahler and Lech is essential on this route (the base level must lie beyond every zero of $q$, $\det D'$ and the denominator of $C$), so the level $K_S$ is not effective.


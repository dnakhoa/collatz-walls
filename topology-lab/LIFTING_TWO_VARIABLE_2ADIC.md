# Linear lifting at the 2-adic place for a two-variable Mahler system with equal row sums

Written 2026-12-13 by adapting, section by section, the one-variable text
`topology-lab/LIFTING_ONE_VARIABLE_2ADIC.md` (called **[1V]** below; its lemma numbers are used
throughout). References: **[AF]** = Adamczewski–Faverjon, arXiv 2012.08283v1 (read as text);
**[CZ]** = Corvaja–Zannier, *S-unit points on analytic hypersurfaces*, Ann. Sci. ÉNS 38 (2005)
76–92 (read as text). Lemma numbers with a prime ($1.4'$ etc.) are the two-variable versions of
the [1V] lemma with the same number.

Short status (details in Section 10): the proof below is complete modulo the same standard
textbook facts as [1V] (Nullstellensatz, primitive element, extension of $|\cdot|_2$, norms,
four facts on algebraic function fields of one variable); no vanishing theorem is cited.
Two arguments are new (not in [1V], not in [AF]): the vanishing lemma of 1.7 and
the regularity proof of 4.3'–4.4'. They are the points to referee first.

---

## 0. Statement, conventions, plan

**Theorem.** Let $T=(t_{ij})\in M_2(\mathbb Z_{\ge0})$ with both row sums equal to an integer
$l\ge2$, and with second eigenvalue $\lambda'\in\mathbb Z$, $2\le|\lambda'|<l$ (so $T$ is
non-singular and has no root of unity as eigenvalue). For $z=(z_1,z_2)$ put
$Tz=(z_1^{t_{11}}z_2^{t_{12}},\,z_1^{t_{21}}z_2^{t_{22}})$. Let $f=(f_1,\dots,f_m)^T$ with
$f_i\in\mathbb Z_{(2)}[[z_1,z_2]]$, and $A\in M_m(\mathbb Q[z_1,z_2])$ with
$$f(z)=A(z)\,f(Tz)\qquad\text{in }\mathbb Q[[z]]^m. \tag{0.1}$$
Let $\alpha=(\alpha_1,\alpha_2)\in(\mathbb Q^\times)^2$ with $|\alpha_1|_2=|\alpha_2|_2<1$,
$\alpha_1,\alpha_2$ multiplicatively independent, and $\det A(T^k\alpha)\ne0$ for all $k\ge0$. If
$c\in\mathbb Q^m$ (row vector) and $\sum_ic_if_i(\alpha)=0$ in $\mathbb Q_2$, then there are
$p_1,\dots,p_m\in\mathbb Q[z_1,z_2]$ with $\sum_ip_if_i=0$ in $\mathbb Q[[z]]$ and
$p_i(\alpha)=c_i$.

(The eigenvalues: $T\mathbb 1=l\mathbb 1$ for $\mathbb 1=(1,1)^T$, so $l$ is an eigenvalue and
$\lambda'=\operatorname{tr}T-l\in\mathbb Z$. "$\lambda'$ not $0,\pm1$" is the hypothesis
"non-singular, no root-of-unity eigenvalue" for an integer eigenvalue. In the application
$T=\begin{pmatrix}l-c&c\\ l-c-\lambda'&c+\lambda'\end{pmatrix}$, $\alpha=(2,2/3)$.)

**Conventions.** As [1V] Section 0, with these changes.

* Multi-indices $n=(n_1,n_2)\in\mathbb N^2$ are **row** vectors, $z^n=z_1^{n_1}z_2^{n_2}$,
  $|n|=n_1+n_2$. Then $(Tz)^n=z^{nT}$ and $(T^kz)_i=z^{e_iT^k}$ ($e_i$ the unit row vectors).
  Since $T$ is non-singular, $n\mapsto nT^k$ is injective, so $g\mapsto g(T^kz)$ is an injective
  ring endomorphism of $R[[z]]$ for any ring $R$, and of $R[z]$, $R(z)$ ($R$ a field).
* **Two facts used everywhere.** (i) $|nT^k|=nT^k\mathbb 1=l^k|n|$. (ii) Writing
  $T=\begin{pmatrix}a&l-a\\ c_T&l-c_T\end{pmatrix}$ (row sums $l$), $(1,-1)T=(a-c_T)(1,-1)$ and
  $\operatorname{tr}T=a+l-c_T=l+\lambda'$, so $(1,-1)T=\lambda'(1,-1)$. Hence
  $$\frac{(T^kz)_1}{(T^kz)_2}=z^{(1,-1)T^k}=\Big(\frac{z_1}{z_2}\Big)^{\lambda'^k}. \tag{0.2}$$
* $r:=|\alpha_1|_2=|\alpha_2|_2<1$, $\kappa:=-\log r>0$. By (i),
  $|(T^k\alpha)_i|=r^{l^k}$ for $i=1,2$ and $|(T^k\alpha)^n|=r^{l^k|n|}$. $\beta:=\alpha_1/\alpha_2\in\mathbb Q^\times$;
  by (0.2), $x_k:=(T^k\alpha)_1/(T^k\alpha)_2=\beta^{\lambda'^k}$. $\beta$ is not a root of unity
  (else $\alpha_1^e\alpha_2^{-e}=1$). Conversely, under $|\alpha_1|_2=|\alpha_2|_2<1$ "$\beta$ not a
  root of unity" implies multiplicative independence (if $\alpha_1^p=\alpha_2^q$, comparing
  2-adic valuations gives $p=q$), so the two are equivalent here; only $\beta\ne\pm1$ is used.
* $A_0:=I_m$, $A_k(z):=A(z)A(Tz)\cdots A(T^{k-1}z)$; $A_{a+b}(z)=A_a(z)A_b(T^az)$, and
  $$f(z)=A_k(z)f(T^kz)\qquad(k\ge0). \tag{0.3}$$
  $\det A_k(\alpha)=\prod_{j<k}\det A(T^j\alpha)\ne0$.
* Constants: $D_A$ = maximal total degree of the entries of $A$; $\beta_A:=\max(1,\max|$coefficients
  of $A|_2)$ (called $\beta$ in [1V]); $\beta_0\in\mathbb Z_{>0}$ with $\beta_0A$ integral;
  $\beta_1$ the largest absolute value of an integer coefficient of $\beta_0A$;
  $\beta_3:=\max(\beta_0,\,m\binom{D_A+2}2\beta_1,\,1)$; $\alpha_i=a_i/b_i$ in lowest terms ($b_i$
  odd since $|\alpha_i|_2<1$), $b_0:=b_1b_2$, $H:=\max(|a_1|,|a_2|,|b_1|,|b_2|)\ge2$;
  $N:=m^2$ (number of $Y$-variables, as in [1V]).

**Plan.** Identical to [1V] Section 0 (AF Sections 7–8 specialised to one transformation $T$,
linear relation, transported to the 2-adic place), with four changes:
1. "for all large $k$" is replaced by "for all $k$ outside a *sparse* set" (Definition 1.9), and
   [1V]'s "a non-zero rational function has finitely many zeros on the orbit" by the vanishing
   Lemma 1.10 (new, elementary). Alternatively [CZ] Theorem 3 gives finiteness, and then [1V]'s
   cofinite framework works verbatim (Remark 1.12).
2. The local parameter at $\xi=T^{k_0}\alpha$ is two-dimensional, $u=\xi+s$, $s=(s_1,s_2)$, as in
   [AF] Lemma 7.7 / 8.2 (polydisc). A one-parameter curve would not do (Remark 8.2).
3. The auxiliary-function count changes: monomials of $z$-degree $<p$ number $p(p+1)/2$, and the
   order obtained is $p\asymp\delta_2\sqrt{\delta_1}$ instead of $\delta_1\delta_2$ (Section 6).
4. Regularity: [1V]'s Hurwitz argument is applied over the algebraically closed field
   $\overline{\overline{\mathbb Q}(x)}$ after the change of coordinates $x=z_1/z_2$, $t=z_2$, in
   which $z\mapsto Tz$ becomes $(x,t)\mapsto(x^{\lambda'},x^{t_{21}}t^l)$ (Section 4; new).

**Verdict table** (details in the sections).

| [1V] item | verdict |
|---|---|
| 1.1 rings $\mathcal B,\mathcal B_Y$ | verbatim with multi-indices $z^n$ |
| Lemma 1.1 ($\mathcal A_\rho$) | changes stated (two variables $s$) |
| Lemma 1.2 substitution | changes stated ($w\in\mathcal A_\rho^2$, (d) with $T^M$) |
| Lemma 1.3 | changes stated ($A_k$, $T^k w$) |
| Lemma 1.4 identity principle | changes stated (multi-index Taylor inversion); it is **not** an orbit statement |
| Lemmas 1.5, 1.6 | changes stated (multi-index IFT) |
| Lemma 1.7 Liouville | verbatim |
| Lemma 1.8 sizes | changes stated (exponent $2D_Al^j$) |
| (new) 1.7: sparse sets, vanishing Lemma 1.10 | new argument, given in full |
| Def. 2.1, Lemma 2.2 | changes stated ("large $k$" → "outside a sparse set") |
| Lemmas 2.3, 2.4 | verbatim / formula $\sigma^j(P)=P(YA_j(z),T^jz)$ |
| Lemmas 3.1, 3.2 | verbatim |
| Lemma 3.3 | changes stated ($q+1\to\binom{q+2}2$) |
| Lemmas 4.1, 4.5, 4.6 | verbatim ($A=\mathbb Q[z_1,z_2]$, $L[u_1,u_2]$ UFDs) |
| Lemma 4.2 | generalised (any field pair $k\subseteq K$), same proof |
| Lemma 4.3 | **new argument** (coordinates $x,t$; semilinear $\sigma$) |
| Prop. 4.4 | changes stated (uses 4.3', 4.2') |
| Section 5 | changes stated (Lemma 1.10 to choose $k_0$; 2-dim branch) |
| Section 6 | changes stated; (6.3)–(6.4) recomputed |
| Section 7 | changes stated ($z\mapsto T^{k_0}z$ in 7.4) |

---

## 1. Non-archimedean preliminaries

$L_v$ is a finite extension of $\mathbb Q_2$ in $\overline{\mathbb Q}_2$ (complete).

### 1.1 Series with bounded coefficients — verbatim with multi-indices

$\mathcal B:=\{\sum_{n\in\mathbb N^2}a_nz^n\in L_v[[z]]:\sup|a_n|<\infty\}$, $|g|_{\mathcal B}:=\sup|a_n|$;
$\mathcal B_Y$: series $\sum_ne_n(Y)z^n$ with $\deg_Ye_n\le D(e)$, $|e_n|\le C(e)$. The
$z^n$-coefficient of a product is the finite sum $\sum_{n'+n''=n}$, so both are rings, by the
same ultrametric argument. $|f_i|_{\mathcal B}\le1$.

### 1.2 The algebra $\mathcal A_\rho$ — changes stated

$\mathcal A_\rho:=\{g=\sum_{\lambda\in\mathbb N^2}g_\lambda s^\lambda\in L_v[[s_1,s_2]]:|g_\lambda|\rho^{|\lambda|}\to0\}$
(i.e. for every $\epsilon>0$ only finitely many $\lambda$ have $|g_\lambda|\rho^{|\lambda|}\ge\epsilon$),
$\|g\|_\rho:=\max_\lambda|g_\lambda|\rho^{|\lambda|}$.

**Lemma 1.1'.** (i)–(iv) of [1V] Lemma 1.1 hold, with $|g_\lambda|\le\rho^{-|\lambda|}\|g\|_\rho$
in (iii) and $\|\xi_i+s_i\|_\rho=\max(|\xi_i|,\rho)$ in (iv).

*Proof.* As [1V]: the coefficient of $s^\lambda$ in $gh$ is $\sum_{\mu+\nu=\lambda}g_\mu h_\nu$
(finite) and $\rho^{|\lambda|}=\rho^{|\mu|}\rho^{|\nu|}$; for the $c_0$ property, given $\epsilon$,
the pairs $(\mu,\nu)$ with $|g_\mu|\rho^{|\mu|}\ge\epsilon$ and $|h_\nu|\rho^{|\nu|}\ge\epsilon$ are
finitely many, so for all but finitely many $\lambda$ each term of the sum has a factor $<\epsilon$.
(ii): isometric to a $c_0$ space over the countable index set $\mathbb N^2$; for the Cauchy product
the same estimate ($\max(a,b)>A/2$) works. (iii), (iv) immediate. $\square$

### 1.3 Substitution — changes stated

**Lemma 1.2'.** Let $\Theta\in M_m(\mathcal A_\rho)$, $w=(w_1,w_2)\in\mathcal A_\rho^2$ with
$\|w\|_\rho:=\max_i\|w_i\|_\rho<1$. For $e\in\mathcal B_Y$ the family $e_n(\Theta)w^n$ is summable in
$\mathcal A_\rho$ ($\|e_n(\Theta)w^n\|\le C(e)\max(1,\|\Theta\|)^{D(e)}\|w\|^{|n|}$, and for each
$\epsilon$ only finitely many $n$ give a term of norm $\ge\epsilon$), and (a)–(c) of [1V] hold, with
"$e_n=0$ for $|n|<n_0$" in (b) giving $\|S_{\Theta,w}(e)\|\le\sup|e_n|\max(1,\|\Theta\|)^{D(e)}\|w\|^{n_0}$.
(d') for $g\in\mathcal B$ and $M\ge0$: $g(T^Mz)\in\mathcal B$ and $S_{\Theta,w}(g(T^Mz))=S_{\Theta,T^Mw}(g)$,
where $(T^Mw)_i:=w^{e_iT^M}\in\mathcal A_\rho$, $\|T^Mw\|_\rho\le\|w\|_\rho^{\,l^M}$.

*Proof.* As [1V]. (d'): $g(T^Mz)=\sum_ng_nz^{nT^M}$ (distinct exponents since $n\mapsto nT^M$ is
injective), and both sides equal $\sum_ng_nw^{nT^M}$. The norm bound: fact (i). $\square$

**Lemma 1.3'.** For $w\in\mathcal A_\rho^2$, $\|w\|<1$, $k\ge0$: $f(w)=A_k(w)f(T^kw)$. In particular
$f(\alpha)=A_k(\alpha)f(T^k\alpha)$ and $c\,A_k(\alpha)\,f(T^k\alpha)=c\,f(\alpha)=0$. *(Apply the
homomorphism to (0.3), use (d').)*

### 1.4 Identity principle — changes stated

**Lemma 1.4'.** Let $\xi\in L_v^2$ with $0<|\xi_i|<1$, $0<\rho\le\min_i|\xi_i|$, $u:=\xi+s$. If
$g\in\mathcal B$ and $S_u(g)=0$ then $g=0$.

*Proof.* [1V]'s proof with multi-indices: $b_\lambda=\sum_{n\ge\lambda}g_n\binom n\lambda\xi^{n-\lambda}$
($\binom n\lambda=\prod_i\binom{n_i}{\lambda_i}$, $\ge$ coordinatewise); if all $b_\lambda=0$ then
$0=\sum_{\lambda\ge n}b_\lambda\binom\lambda n(-\xi)^{\lambda-n}=\sum_{n'\ge n}g_{n'}\binom{n'}{n}\xi^{n'-n}\prod_i(1-1)^{n'_i-n_i}=g_n$;
terms of the double family are bounded by $G\max_i|\xi_i|^{|n'-n|}\to0$, finitely many for each
$n'$, so the rearrangement is legitimate. $\square$

Note: this is the only "identity principle" in [1V]. It concerns a neighbourhood of one point, not
the orbit, and needs no vanishing theorem. The orbit statement that replaces "a non-zero rational
function has finitely many zeros on $\{t_k\}$" is Lemma 1.10 below.

### 1.5 Inverses, implicit function theorem — changes stated

**Lemma 1.5'.** $\xi\in\mathbb Q^2$, $w\in L_v[z]$, $w(\xi)\ne0$: for small $\rho$, $w(\xi+s)$ is a
unit of $\mathcal A_\rho$ (write $w(\xi+s)=w(\xi)(1-y)$, $y\in(s_1,s_2)L_v[s]$, $\|y\|_\rho<1$ for
small $\rho$), with inverse the inverse in $\mathbb F:=\mathrm{Frac}\,L_v[[s_1,s_2]]$.

**Lemma 1.6'.** $\Pi\in\mathbb Q[z_1,z_2,y]$, $\xi\in\mathbb Q^2$, $y_0\in L_v$ with
$\Pi(\xi,y_0)=0\ne\partial_y\Pi(\xi,y_0)$: there is $\phi=y_0+\sum_{|n|\ge1}\phi_ns^n$,
$\phi_n\in\mathbb Q(y_0)$, $\Pi(\xi+s,\phi)=0$, and $\rho_1>0$ with $\phi\in\mathcal A_\rho$ for
$\rho<\rho_1$.

*Proof.* [1V]'s proof with $s^i$, $i\in\mathbb N^2$: $\Pi(\xi+s,y_0+w)=\sum p_{ij}s^iw^j$; scale
$s=\varepsilon\sigma$ (the same $\varepsilon$ in both coordinates), $w=\eta U$,
$q_{ij}=-(p_{ij}/p_{01})\varepsilon^{|i|}\eta^{j-1}$; the bounds $|q_{ij}|\le1$ are the same with
$|i|$ for $i$. The coefficient of $\sigma^n$ on the right of $U=\sum q_{ij}\sigma^iU^j$ involves only
coefficients $U_{n'}$ with $|n'|<|n|$, so recursion on $|n|$ gives $U_n\in\mathbb Q(y_0)$,
$|U_n|\le1$; $|\eta\varepsilon^{-|n|}U_n|\rho^{|n|}\to0$ for $\rho<|\varepsilon|$. $\square$

### 1.6 Liouville and sizes

**Lemma 1.7** — verbatim.

**Lemma 1.8'.** Put $\Delta_k:=\beta_0^k\,b_0^{D_A(l^k-1)/(l-1)}\in\mathbb Z$. Then
$\Delta_kA_k(\alpha)\in M_m(\mathbb Z)$ with entries of absolute value $\le\beta_3^kH^{2D_A(l^k-1)/(l-1)}$,
$|\Delta_k|\le\beta_3^kH^{2D_Al^k/(l-1)}$; $|A_k(\alpha)_{ab}|_2\le\beta_A^k$; and for
$w\in\mathcal A_\rho^2$ with $\|w\|\le1$, $\|A(T^iw)\|_\rho\le\beta_A$, so $\|A_k(w)\|_\rho\le\beta_A^k$.
Also, for $|n|\le D$: $b_0^{Dl^j}(T^j\alpha)^n\in\mathbb Z$, of absolute value $\le H^{2Dl^j}$.

*Proof.* $(T^j\alpha)^n=\alpha^\nu$ with $\nu=nT^j$, $\nu_1+\nu_2=|n|l^j\le Dl^j$ (fact (i)), and
$b_0^{Dl^j}\alpha^\nu=a_1^{\nu_1}b_1^{Dl^j-\nu_1}a_2^{\nu_2}b_2^{Dl^j-\nu_2}$. So
$\beta_0b_0^{D_Al^j}A(T^j\alpha)$ is an integer matrix with entries $\le\binom{D_A+2}2\beta_1H^{2D_Al^j}$
(number of monomials of degree $\le D_A$ times the bound). Induction as in [1V] with
$A_{k+1}(\alpha)=A_k(\alpha)A(T^k\alpha)$. 2-adic bounds: ultrametric inequality, $|(T^j\alpha)_i|<1$. $\square$

### 1.7 Sparse sets and the vanishing lemma (new)

**Definition 1.9.** $Z\subseteq\mathbb N$ is *sparse* if there is an integer $s\ge0$ such that for
every $B\ge0$ there is $K$ with $\#(Z\cap[K',K'+B])\le s$ for all $K'\ge K$.

**Lemma 1.9.** (a) Subsets of sparse sets, finite sets, and finite unions of sparse sets are sparse
(add the constants $s$, take the maximum of the $K$). (b) If $Z$ is sparse, so are $Z-1:=\{k:k+1\in Z\}$
and $Z+j$. (c) $\mathbb N$ is not sparse (the window $[K',K'+s]$ has $s+1$ elements); hence the
complement of a sparse set is infinite. (d) A sparse set is negligible in the sense of [AF]
Definition 5.1 (not used). $\square$

**Lemma 1.10 (vanishing along the orbit).** Let $g=\sum_ng_nz^n\in L_v[[z_1,z_2]]$, $g\ne0$,
$G:=\sup|g_n|<\infty$. Then $Z(g):=\{k\ge0:g(T^k\alpha)=0\}$ is sparse. In particular this holds for
every non-zero polynomial $g\in L[z]$, $L\subset\overline{\mathbb Q}_2$ a number field.

*Proof.* ($g(T^k\alpha)$ converges since $|(T^k\alpha)_i|<1$.) Let $d:=\min\{|n|:g_n\ne0\}$,
$H_d:=\sum_{|n|=d}g_nz^n$, and $h(x):=H_d(x,1)=\sum_{j=0}^dg_{(j,d-j)}x^j\in L_v[x]$, $h\ne0$. Let
$k\in Z(g)$, $w:=T^k\alpha$, $\varepsilon_k:=r^{l^k}=|w_1|=|w_2|$. Then
$H_d(w)=-\sum_{|n|>d}g_nw^n$, so $|H_d(w)|\le G\varepsilon_k^{d+1}$; and $H_d(w)=w_2^dh(x_k)$ with
$x_k=w_1/w_2=\beta^{\lambda'^k}$ by (0.2). Hence
$$|h(x_k)|\le G\,\varepsilon_k=G\,r^{l^k}\qquad(k\in Z(g)). \tag{1.3}$$
Let $e:=\deg h$ and $c_h$ its leading coefficient. If $e=0$, (1.3) fails for large $k$, so $Z(g)$ is
finite. If $e\ge1$, write $h=c_h\prod_{j=1}^e(x-\zeta_j)$ with $\zeta_j$ in a finite extension of
$L_v$ (roots with multiplicity; $|\cdot|$ extends uniquely). By (1.3), for $k\in Z(g)$ there is
$j(k)$ with $|x_k-\zeta_{j(k)}|\le(G/|c_h|)^{1/e}r^{l^k/e}$.

Claim: $Z(g)$ is sparse with $s=e$. Fix $B$, and suppose $[K',K'+B]$ contains $e+1$ elements of
$Z(g)$. Two of them, $k<k'\le k+B$, have $j(k)=j(k')$, so
$|x_k-x_{k'}|\le(G/|c_h|)^{1/e}r^{l^k/e}$. On the other hand, write $\beta=P/Q$ in lowest terms,
$H(\beta):=\max(|P|,|Q|)\ge2$ ($\beta\ne0,\pm1$). Then $x_k=P_k/Q_k$ with integers
$|P_k|,|Q_k|\le H(\beta)^{|\lambda'|^k}$ (if $\lambda'^k<0$ swap $P,Q$), and $x_k\ne x_{k'}$ because
$\beta$ is not a root of unity and $\lambda'^k\ne\lambda'^{k'}$ ($|\lambda'|\ge2$). So
$x_k-x_{k'}=(P_kQ_{k'}-P_{k'}Q_k)/(Q_kQ_{k'})$ has a non-zero integer numerator of absolute value
$\le2H(\beta)^{2|\lambda'|^{k+B}}$, and by Lemma 1.7(a)
$|x_k-x_{k'}|_2\ge\big(2H(\beta)^{2|\lambda'|^B|\lambda'|^k}\big)^{-1}$. Taking logarithms,
$$\frac{\kappa}{e}\,l^k\ \le\ \frac1e\log\frac G{|c_h|}+\log2+2|\lambda'|^B\log H(\beta)\cdot|\lambda'|^k .$$
Since $|\lambda'|<l$, this fails for $k\ge K(B)$; so every window $[K',K'+B]$ with $K'\ge K(B)$
contains at most $e$ elements of $Z(g)$. $\square$

**Where the "dominant monomial" idea breaks, and why it does not matter.** The argument above is
exactly the dominant-homogeneous-part idea: along the orbit all monomials of a given total degree
have the same 2-adic size (equal row sums), so the lowest homogeneous part $H_d$ must nearly vanish,
i.e. the units $x_k=\beta^{\lambda'^k}$ are super-exponentially close ($r^{l^k/e}$) to roots of
$h$. The approximate roots cannot be removed by this method alone: the $x_k$ do accumulate in
$\mathbb Z_2^\times$ (e.g. $x_k\to1$ when $\lambda'$ is even), and for a root $\zeta$ that is not
algebraic no Liouville bound for $|x_k-\zeta|$ is available. Pairs of zeros close together in $k$
are excluded by the height of $x_k-x_{k'}$, which grows only like $H(\beta)^{|\lambda'|^{k'}}$,
slower than $r^{-l^k}$ because $|\lambda'|<l$; pairs far apart are not excluded (a 2-adic analysis
via $\log_2$ shows zeros of a single root would have to be at least doubly exponentially spaced, but
not that there are finitely many). So the method yields **sparse**, not **finite**. Sparse is
enough for every use in the proof (Sections 2, 5.2, 6.3), because the only properties used are
Lemma 1.9(a)–(c). All three hypotheses on $T,\alpha$ enter here and only here: equal row sums
(both coordinates of $T^k\alpha$ of size $r^{l^k}$, and (0.2)), $|\lambda'|<l$, $|\lambda'|\ge2$
and $\beta\ne$ root of unity (distinctness of the $x_k$). Check 5 of Section 9: for
$\alpha=(2,2)$ the polynomial $z_1-z_2$ vanishes on the whole orbit.

**Remark 1.11 (finiteness via [CZ]).** [CZ] Theorem 3 (p. 79–80; cz.txt lines 216–231): *$K$ a
number field, $\nu$ any absolute value of $K$, $S$ a finite set of places containing the archimedean
ones, $f$ a power series with algebraic coefficients converging near $0$ in $\mathbb C_\nu^n$,
$(x_h)$ a sequence of $S$-units in $(K^\times)^n$ tending to $0$ in $K_\nu^n$ with $f(x_h)=0$ and
$\hat h(x_h)=O(-\log\max_i|x_{hi}|_\nu)$; then the $x_h$ lie in finitely many cosets $u_iH_i$ on
which $f$ vanishes.* Apply it with $K=\mathbb Q$, $\nu=2$, $S=\{\infty\}\cup\{p\mid a_1a_2b_1b_2\}$,
$x_h$ = the orbit points $T^k\alpha$ with $g(T^k\alpha)=0$, $g$ with algebraic coefficients (all
polynomials used below have coefficients in a number field $L$). The height condition holds:
$\hat h(T^k\alpha)\le2l^k\log H$ and $-\log\max_i|(T^k\alpha)_i|_2=\kappa l^k$. A coset of a
1-dimensional subtorus is $\{z^\mu=\gamma\}$, $\mu\in\mathbb Z^2\setminus0$; if
$(T^k\alpha)^\mu=(T^{k'}\alpha)^\mu$ with $k<k'$, then $\alpha^{\mu T^k}=\alpha^{\mu T^{k'}}$, so
$\mu T^k=\mu T^{k'}$ (multiplicative independence), so $\mu(T^{k'-k}-I)=0$ ($T$ invertible), i.e.
$T^{k'-k}$ has eigenvalue $1$: impossible. Points (0-dimensional cosets) contain one orbit point
(the $T^k\alpha$ are pairwise distinct, as their sizes $r^{l^k}$ are), and on the 2-dimensional
coset $f\equiv0$. Hence: **for $g\ne0$ with algebraic coefficients, $Z(g)$ is finite.** With this
cited, [1V] Section 2 applies verbatim with "all sufficiently large $k$". I have checked only the
statement of [CZ] Theorem 3 (not its proof); it is stated for an arbitrary absolute value $\nu$
(cz.txt line 85: "We fix an absolute value $\nu$ of $K$").

**Remark 1.12 (Masser; [AF] Theorem 5.4).** Masser's vanishing theorem (Invent. Math. 67 (1982),
"A vanishing theorem for power series") is not used. I have not read it and cannot say whether its
proof is valid over $\mathbb Q_2$. [AF] Theorem 5.4 is derived (Section 5) from [CZ] Theorem 3 by
Lemmas 5.6–5.7, which are pure combinatorics/linear algebra on exponents; so its proof transposes
to $\nu=2$ for series with algebraic coefficients, but [AF] uses Theorem 5.4 only for
**rational** functions (definition of $I$, Lemma 7.1, Lemma 7.3, Lemma 7.7), exactly as here.
Nishioka's book (Theorem 5.1.7 or otherwise) was not available to me; nothing from it is used.

---

## 2. The ideal of the points and relation matrices — changes stated

For $P=\sum_\nu a_\nu(z)Y^\nu\in k_1(z)[Y]$ write each $a_\nu=U_\nu/W_\nu$ in lowest terms
($k_1[z_1,z_2]$ is a UFD). $P(A_k(\alpha),T^k\alpha)$ is defined when no $W_\nu(T^k\alpha)$ vanishes,
i.e. (Lemma 1.10, 1.9(a)) for all $k$ outside a sparse set. (If $a_\nu=U'/W'$ is any other
representation with $W'(T^k\alpha)\ne0$, then $W_\nu\mid W'$, so the value is the same.)

**Definition 2.1'.** $I_L:=\{P\in L(z)[Y]:P(A_k(\alpha),T^k\alpha)=0$ for all $k$ outside some sparse
set$\}$, $I:=I_{\mathbb Q}$. $\sigma(\sum a_\nu(z)Y^\nu):=\sum a_\nu(Tz)(YA(z))^\nu$.

**Lemma 2.2'.** (a) $I_L$ is a radical ideal; $1\notin I_L$, $\det Y\notin I_L$. (b) $\sigma$ is a
ring endomorphism, $\sigma(I_L)\subseteq I_L$, $\sigma^j(\sum a_\nu Y^\nu)=\sum a_\nu(T^jz)(YA_j(z))^\nu$.
(c) verbatim.

*Proof.* (a) Sum: union of two sparse sets. Product with $Q$: $Q$ is defined outside a sparse set.
Radical: as [1V]. $1\notin I_L$ and $\det Y\notin I_L$: both are non-zero at $(A_k(\alpha),T^k\alpha)$
for **all** $k$ ($\det A_k(\alpha)\ne0$), so membership would force them to vanish outside a sparse
set $Z$, i.e. $\mathbb N\subseteq Z$, contradicting 1.9(c).
(b) $z\mapsto Tz$ is an injective endomorphism of $L(z)$; formula by induction with
$A_{j+1}(z)=A(z)A_j(Tz)$: $\sigma(\sigma^jP)=\sum a_\nu(T^j(Tz))(YA(z)A_j(Tz))^\nu$. If $P$ vanishes
outside the sparse set $Z$, then for $k$ with $k+1\notin Z$ and the coefficients $a_\nu(Tz)$
defined at $T^k\alpha$ (true when $W_\nu(T^{k+1}\alpha)\ne0$):
$\sigma(P)(A_k(\alpha),T^k\alpha)=P(A_k(\alpha)A(T^k\alpha),T^{k+1}\alpha)=P(A_{k+1}(\alpha),T^{k+1}\alpha)=0$.
The exceptional set is contained in $(Z-1)\cup\bigcup_\nu(Z(W_\nu)-1)$, sparse by 1.9. $\square$

(As in [1V], no analogue of [AF]'s Facts 1–7 is needed: there is one transformation, $k_l=l$, and
sparseness is shift-invariant.)

**Lemma 2.3** (relation matrix) — verbatim over the field $\mathbb Q(z_1,z_2)$, $\mathcal K$ an
algebraic closure of $\mathbb Q(z_1,z_2)$.

**Lemma 2.4'.** For $P\in I\cap\mathbb Q[Y,z]$, $j\ge0$: $P(\varphi A_j(z),T^jz)=0$ in $\mathcal K$.
*(Lemma 2.2'(b) and Lemma 2.3.)*

---

## 3. Hilbert-function estimates

**Lemmas 3.1, 3.2** — verbatim (they concern only $Y$; the coefficient field is $L(z_1,z_2)$).
$D_n:=\dim_{L(z)}L(z)[Y]_{\le n}/I_L(n)$, $h_n=\binom{n+N}N$.
$L[Y,z]_{n,q}$ := total degree $\le n$ in $Y$ and **total** degree $\le q$ in $(z_1,z_2)$;
$\dim_LL[z]_{\le q}=\binom{q+2}2$.

**Lemma 3.3'.** For each $n$ there is $\epsilon_n\ge0$ with, for all $q\ge0$,
$$D_n\binom{q+2}2\ \le\ \dim_LL[Y,z]_{n,q}/I_L(n,q)\ \le\ D_n\binom{q+\epsilon_n+2}2 .$$

*Proof.* [1V]'s proof: $\Gamma\in M_{D_n\times h_n}(L[z])$, rank $D_n$, entries of total degree
$\le\epsilon_n$, $I_L(n)=\ker\Gamma$; a polynomial of $L[Y,z]_{n,q}$ is $p\in(L[z]_{\le q})^{h_n}$,
in $I_L$ iff $\Gamma p=0$; image in $(L[z]_{\le q+\epsilon_n})^{D_n}$ (upper bound); an invertible
$D_n\times D_n$ minor $\Gamma_S$ is injective on $(L[z]_{\le q})^{D_n}$ (lower bound). $\square$

---

## 4. Regularity of $L(z)(f)$ and descent lemmas

**Lemma 4.1** — verbatim. **Lemmas 4.5, 4.6** — verbatim (used with $A=\mathbb Q[z_1,z_2]$ and
$A=L[u_1,u_2]$, UFDs, hence integrally closed).

**Lemma 4.2'.** For fields $k\subseteq K$: $K(t)\cap k((t))=k(t)$ inside $K((t))$. *(The proof of
[1V] Lemma 4.2 uses only that the linear system has coefficients in $k$; rank over $k$ = rank over
$K$.)*

### 4.1 Coordinates in which $T$ is one-variable Mahler over a field of constants

Let $x,t$ be indeterminates. The substitution $z_1\mapsto xt$, $z_2\mapsto t$ defines a ring
homomorphism $\kappa_0:\overline{\mathbb Q}[[z_1,z_2]]\to\overline{\mathbb Q}[x][[t]]$, $z^n\mapsto x^{n_1}t^{|n|}$:
the $t^N$-coefficient of the image of $\sum g_nz^n$ is the polynomial $\sum_{|n|=N}g_nx^{n_1}$, so
$\kappa_0$ is well defined, multiplicative (finite sums), and **injective** ($n\mapsto(n_1,|n|)$ is
injective). It extends to an injective field homomorphism
$\kappa:\Omega:=\mathrm{Frac}\,\overline{\mathbb Q}[[z]]\to\overline{\mathbb Q}(x)((t))$, and maps
$\mathrm{Frac}\,L[[z]]$ into $L(x)((t))$ and $L(z)$ onto $L(x,t)$.

Write $T=\begin{pmatrix}a&b\\c_T&d\end{pmatrix}$, $a+b=c_T+d=l$, $a-c_T=\lambda'$. Let $\sigma$ be the
endomorphism $g(z)\mapsto g(Tz)$ of $\overline{\mathbb Q}[[z]]$, extended to $\Omega$. Let
$K_0:=\overline{\mathbb Q}(x)$, $\overline K_0$ an algebraic closure.

* $x\mapsto x^{\lambda'}$ is an endomorphism of $K_0$ over $\overline{\mathbb Q}$ ($\lambda'\ne0$); extend
  it to an embedding $\tau:\overline K_0\to\overline K_0$. $\tau(\overline K_0)$ is algebraically
  closed and $\overline K_0$ is algebraic over it ($x$ is a root of $X^{|\lambda'|}-x^{|\lambda'|}$,
  whose coefficients lie in $\tau(\overline K_0)$), so **$\tau$ is an automorphism** of $\overline K_0$.
* $\hat\sigma:\overline K_0((t))\to\overline K_0((t))$,
  $\sum a_nt^n\mapsto\sum\tau(a_n)\,x^{c_Tn}t^{ln}$, is a field endomorphism (coefficientwise $\tau$,
  followed by the continuous substitution $t\mapsto x^{c_T}t^l$, $l\ge1$).
* **Compatibility:** $\hat\sigma\circ\kappa=\kappa\circ\sigma$ on $\Omega$. On $z^n$:
  $\kappa(\sigma z^n)=\kappa(z^{nT})=x^{an_1+c_Tn_2}t^{l|n|}$ and
  $\hat\sigma(\kappa z^n)=x^{\lambda'n_1}(x^{c_T}t^l)^{|n|}=x^{(\lambda'+c_T)n_1+c_Tn_2}t^{l|n|}$, equal
  since $\lambda'+c_T=a$. Both sides are $t$-adically continuous ring homomorphisms on
  $\overline{\mathbb Q}[[z]]$ (the $z$-degree-$N$ part goes to $t^N\cdot$, resp. $t^{lN}\cdot$), so
  they agree there, hence on $\Omega$. (Checked on exponents in Section 9, check 2.)

This is where equal row sums enter: $t=z_2$ and $x=z_1/z_2$ are sent to $x^{c_T}t^l$ and
$x^{\lambda'}$, a one-variable Mahler substitution in $t$ twisted by an automorphism of the
constants.

### 4.2 The function-field lemma

**Lemma 4.3'.** Let $F$ be a field with $\overline K_0(t)\subseteq F\subseteq\overline K_0((t))$,
$[F:\overline K_0(t)]<\infty$, $\hat\sigma(F)\subseteq F$. Then $F=\overline K_0(t)$.

*Proof.* [1V] Lemma 4.3 with $\overline{\mathbb Q}$ replaced by the algebraically closed field
$\overline K_0$ of characteristic 0, and the following changes. The standard facts (extension of
places, fundamental equality, Hurwitz, Dedekind) are stated in Stichtenoth for function fields over
an arbitrary constant field; over an algebraically closed one all places have degree 1.

1. $F$ is a function field of one variable over $\overline K_0$ with full constant field
   $\overline K_0$.
2. $F_1:=\hat\sigma(F)\subseteq F$; $\hat\sigma:F\to F_1$ is a field isomorphism with
   $\hat\sigma(\overline K_0)=\overline K_0$ ($\tau$ is onto), $\tau$-semilinear:
   $\hat\sigma(\lambda y)=\tau(\lambda)\hat\sigma(y)$. So $F_1$ is a function field over
   $\overline K_0$, and **$g(F_1)=g(F)$**: $\hat\sigma$ carries valuation rings to valuation rings,
   hence places to places (degree 1 on both sides), divisors $D$ to divisors $\hat\sigma D$ of the
   same degree, and Riemann–Roch spaces $\mathcal L(D)$ bijectively onto $\mathcal L(\hat\sigma D)$; a
   $\tau$-semilinear bijection maps a $\overline K_0$-basis to a $\overline K_0$-basis, so
   $\ell(\hat\sigma D)=\ell(D)$, and the genus, $\max_D(\deg D-\ell(D)+1)$, is the same.
3. Degrees: $\hat\sigma(\overline K_0(t))=\overline K_0(x^{c_T}t^l)=\overline K_0(t^l)$. So
   $[F:\overline K_0(t^l)]=l\,[F:\overline K_0(t)]$ and $[F_1:\overline K_0(t^l)]=[F:\overline K_0(t)]$,
   whence $[F:F_1]=l$.
4. The map $\psi$: $v_{\psi(P)}(y):=v_{P\cap F_1}(\hat\sigma y)$. Then
   $v_{\psi(P)}(t)=v_{P_1}(x^{c_T}t^l)=l\,v_{P_1}(t)$ ($x^{c_T}\in\overline K_0^\times$ has valuation
   0), which has the sign of $v_P(t)$. The rest — $\psi$ permutes $Z_0$ and $Z_\infty$, $e(P|P_1)=l$
   on them, Hurwitz for $F/F_1$ (separable, same constant field $\overline K_0$):
   $(l-1)(2g-2+|Z_0|+|Z_\infty|)\le0$, so $g=0$, $Z_0=\{P_0\}$, $P_0$ = restriction of $\mathrm{ord}_t$
   with $v_{P_0}(t)=1$, and $[F:\overline K_0(t)]=e(P_0)=1$ — is verbatim. $\square$

**Proposition 4.4'.** $L(z)$ is algebraically closed in $\mathcal K_L:=L(z)(f_1,\dots,f_m)\subseteq\mathrm{Frac}\,L[[z]]$.

*Proof.* $\sigma(\mathcal K_L)\subseteq\mathcal K_L$ since $f(Tz)=A(z)^{-1}f(z)$ ($\det A\ne0$ in
$\mathbb Q[z]$, as $\det A(\alpha)\ne0$) and $\sigma(L(z))\subseteq L(z)$. Let $K'$ be the algebraic
closure of $L(z)$ in $\mathcal K_L$: finite over $L(z)$ (Lemma 4.1), and $\sigma(K')\subseteq K'$ (as
[1V]). Put $\hat F:=\overline K_0(t)\cdot\kappa(K')\subseteq\overline K_0((t))$. It is finite over
$\overline K_0(t)$ (generated by finitely many elements algebraic over
$\kappa(L(z))=L(x,t)\subseteq\overline K_0(t)$), and
$\hat\sigma(\hat F)=\overline K_0(t^l)\cdot\kappa(\sigma K')\subseteq\hat F$ by compatibility. Lemma
4.3': $\hat F=\overline K_0(t)$. So $\kappa(K')\subseteq\overline K_0(t)\cap L(x)((t))=L(x)(t)=\kappa(L(z))$
(Lemma 4.2' with $k=L(x)$, $K=\overline K_0$), and $K'=L(z)$ since $\kappa$ is injective. $\square$

Remark: [AF] do **not** prove regularity in several variables; their Theorem 2.3/6.2 assumes it
("Furthermore, if $\overline{\mathbb Q}(z)(f)$ is a regular extension…", af.txt lines 240–241,
1084–1085) and otherwise lifts only to coefficients in $\overline{\mathbb Q}(z)_\alpha$. Proposition
4.4' is therefore new relative to both sources and is the step to referee most carefully.

---

## 5. Fixing an analytic relation matrix — changes stated

**5.1** Verbatim with $\mathbb Q(t)\to\mathbb Q(z_1,z_2)$: $\theta$ integral over $\mathbb Q[z]$,
$\Pi(z,y)\in\mathbb Q[z][y]$ monic of degree $\gamma$ (Lemma 4.6, $A=\mathbb Q[z_1,z_2]$),
$\varphi=\sum_{j<\gamma}\varphi_j(z)\theta^j$, $\mathfrak d\in\mathbb Q[z]\setminus0$,
$\mathrm{Disc}\in\mathbb Q[z]\setminus0$, relation (5.1) with $q_i\in\mathbb Q[z]$, $q_0\ne0$.

**5.2 The point.** By Lemma 1.10 the set of $k$ with
$(\mathrm{Disc}\cdot\mathfrak d\cdot q_0)(T^k\alpha)=0$ is sparse, so (1.9(c)) there is $k_0$ with
$\mathrm{Disc}(\xi)\mathfrak d(\xi)q_0(\xi)\ne0$, $\xi:=T^{k_0}\alpha\in\mathbb Q^2$,
$|\xi_1|=|\xi_2|=r^{l^{k_0}}$. (This is the only use of the vanishing lemma outside Section 2 and
6.3; [AF] Lemma 7.7 uses its Theorem 5.4 at exactly this point.)

**5.3 The branch** — Lemma 1.6' with $s=(s_1,s_2)$: $\phi\in L[[s_1,s_2]]$, $\phi(0)=y_0$,
$\Pi(u,\phi)=0$, $u:=\xi+s$; $L=\mathbb Q(y_0)$, $L_v=\mathbb Q_2(y_0)$,
$\mathbb F:=\mathrm{Frac}\,L_v[[s_1,s_2]]$.

**5.4** $z\mapsto u$ is injective on $\mathbb Q(z)$ (a non-zero polynomial $w(\xi+s)$ is a non-zero
power series: translation is invertible on polynomials); $\iota$ as in [1V] (the kernel of
$\mathbb Q(z)[y]\to\mathbb F$, $y\mapsto\phi$, is a prime containing the maximal ideal $(\Pi)$).
Choose $0<\rho\le r^{l^{k_0}}=\min|\xi_i|$, $\rho<\rho_1$, with $\mathfrak d(u)^{-1}\in\mathcal A_\rho$
(Lemma 1.5'). Then $\Phi\in M_m(\mathcal A_\rho)$, $\det\Phi(0)\ne0$, $\Phi(0)\in M_m(L)$, as in
[1V]. **Lemma 5.1'**: for $Q\in I_L\cap L[Y,z]$, $j\ge0$: $Q(\Phi A_j(u),T^ju)=0$ — verbatim from
Lemma 2.4'.

**5.5** $M:=A_{k_0}(\alpha)\Phi(0)^{-1}$, $\Theta_k:=M\Phi A_{k-k_0}(u)$, $h:=cM\Phi f(u)$.

**Lemma 5.2'.** For $k\ge k_0$, with $w_k:=T^{k-k_0}u\in\mathcal A_\rho^2$:
(a) $\Theta_k(0)=A_k(\alpha)$ and $w_k(0)=T^k\alpha$; (b) $\|\Theta_k\|_\rho\le C_0\beta_A^k$;
(c) $\|w_k\|_\rho\le r^{l^k}$, hence $\|w_k^n\|_\rho\le r^{l^k|n|}$; (d) $c\,\Theta_kf(w_k)=h$;
(e) $P(MY,z)\in I_L\Rightarrow P(\Theta_k,w_k)=0$.

*Proof.* (a) $A_{k_0}(\alpha)A_{k-k_0}(T^{k_0}\alpha)=A_k(\alpha)$. (c) $\|u_i\|=|\xi_i|=r^{l^{k_0}}$
($\rho\le|\xi_i|$), and $(w_k)_i=u^{e_iT^{k-k_0}}$ with $|e_iT^{k-k_0}|=l^{k-k_0}$ (fact (i)). This is
where equal row sums make the two coordinates shrink at the same rate. (b), (d), (e) as [1V] with
Lemmas 1.3', 1.8', 5.1'. $\square$

---

## 6. The Key Lemma — changes stated, (6.3)–(6.4) recomputed

**Key Lemma.** $h=c\,M\,\Phi(s)\,f(\xi+s)=0$ in $\mathcal A_\rho$. Assume $h\ne0$.

**6.1** $F(Y,z):=cYf(z)$; $F(A_k(\alpha),T^k\alpha)=0$ $(k\ge0)$ and $S_k(F)=h$ $(k\ge k_0)$ with
$S_k:=S_{\Theta_k,w_k}$. Verbatim.

**6.2 Parameters (recomputed).** Put $\omega:=\sqrt{(\delta_1+1)/2^{N+1}}$. Let $\delta_1\ge1$ with
$$\kappa\,\omega\ \ge\ 2d_L\log H+1, \tag{6.3'}$$
and $\delta_2$ so large that, with $\epsilon:=\epsilon_{2\delta_1}$ (Lemma 3.3'),
$$p:=\lfloor\omega(\delta_2+1)\rfloor-\epsilon-1\ \ge1,\qquad \delta_2+1-\kappa(\epsilon+2)\ >\ 2d_L\log H\,\frac{\delta_1D_A}{l-1}. \tag{6.4'}$$

**6.3 Lemma 6.1'** (same statement; truncation $E'_{<p}:=\sum_{|n|<p}e'_nz^n\in J(2\delta_1,p-1)$).
*Count.* Domain: $(\delta_1+1)\dim I_L^\perp(\delta_1,\delta_2)\ge(\delta_1+1)D_{\delta_1}\binom{\delta_2+2}2$
(Lemma 3.3'). Target: $\tau_M$ preserves the bidegree filtration, so the target has dimension
$\le D_{2\delta_1}\binom{p-1+\epsilon+2}2\le2^ND_{\delta_1}\frac{(p+\epsilon+1)(p+\epsilon)}2$ (Lemmas
3.3', 3.2). Since $p+\epsilon+1\le\omega(\delta_2+1)$ and $p+\epsilon<\omega(\delta_2+1)$:
$$2^N(p+\epsilon+1)(p+\epsilon)<2^N\omega^2(\delta_2+1)^2=\tfrac12(\delta_1+1)(\delta_2+1)^2<(\delta_1+1)(\delta_2+1)(\delta_2+2),$$
so target $<$ domain and the kernel is non-zero. (Checked on $\sim1.7\cdot10^5$ parameter triples,
Section 9 check 3.) Compare [AF] Lemma 8.4: $p\asymp\delta_1^{1/n}\delta_2$ with $n=2$ variables —
the same exponent.

$v_0$, $E$, (6.5): verbatim. $\mathcal N:=\{k\ge k_0:x_k:=P_{v_0}(A_k(\alpha),T^k\alpha)\ne0\}$: since
$P_{v_0}\notin I_L$ (and has polynomial coefficients, defined everywhere), $\{k:x_k\ne0\}$ is not
sparse, in particular infinite (finite sets are sparse); so $\mathcal N$ is infinite. Coefficient
bound $|e'_n|\le C_1$: verbatim.

**6.4** $S_k(E)(0)=E(A_k(\alpha),T^k\alpha)=x_k$ — verbatim (Lemma 1.2'(c), 5.2'(a)).

**6.5 Upper bound.** $G:=\sum_{|n|\ge p}e'_nz^n$; $S_k(E'_{<p})=0$ (5.2'(e)); Lemma 1.2'(b) and
5.2'(b),(c): $\|S_k(G)\|_\rho\le C_1(C_0\beta_A^k)^{2\delta_1}r^{pl^k}$. Choose $\lambda_0\in\mathbb N^2$
with $a_{\lambda_0}:=[s^{\lambda_0}]h^{v_0}\ne0$ and $|\lambda_0|$ minimal ($h^{v_0}\ne0$: $L_v[[s_1,s_2]]$
is a domain). In $[s^{\lambda_0}](S_k(E)h^{v_0})=\sum_{\gamma+\nu=\lambda_0}[s^\gamma]S_k(E)\,a_\nu$
every term with $\gamma\ne0$ has $|\nu|<|\lambda_0|$, so $a_\nu=0$; hence it equals $x_ka_{\lambda_0}$
(this is [AF]'s choice "$|\lambda_0|$ minimal", af.txt line 1947). By Lemma 1.1'(iii):
$$|x_k|\le A_1(C_0\beta_A^k)^{2\delta_1}r^{pl^k},\qquad A_1:=C_1\rho^{-|\lambda_0|}/|a_{\lambda_0}|. \tag{6.8'}$$

**6.6 Lower bound.** $y_k:=a_P\Delta_k^{\delta_1}b_0^{\delta_2l^k}x_k=\sum a_P\pi_{\nu,e}\Delta_k^{\delta_1-|\nu|}(\Delta_kA_k(\alpha))^\nu\,b_0^{\delta_2l^k}(T^k\alpha)^e\in\mathcal O_L\setminus0$
(Lemma 1.8', last clause with $D=\delta_2$, $|e|\le\delta_2$). With $N_P\le h_{\delta_1}\binom{\delta_2+2}2$:
$$|x_k|\ge\Big(N_PA_P\,\beta_3^{k\delta_1}H^{l^k(2\delta_1D_A/(l-1)+2\delta_2)}\Big)^{-d_L}\qquad(k\in\mathcal N). \tag{6.9'}$$

**6.7 Contradiction.** Logarithms, divide by $l^k$, $k\to\infty$ in $\mathcal N$:
$$p\kappa\ \le\ d_L\log H\Big(\frac{2\delta_1D_A}{l-1}+2\delta_2\Big).$$
But $p\ge\omega(\delta_2+1)-\epsilon-2$, so by (6.3')
$p\kappa\ge(2d_L\log H+1)(\delta_2+1)-\kappa(\epsilon+2)>2d_L\log H\,\delta_2+\big(\delta_2+1-\kappa(\epsilon+2)\big)$,
and by (6.4') the bracket exceeds $2d_L\log H\,\delta_1D_A/(l-1)$. Contradiction; $h=0$. $\square$
(Sample constants: Section 9 check 4.) All constants other than the displayed powers of $l^k$ are
independent of $k$, and $d_L,H,\kappa,D_A,N$ are fixed before $\delta_1,\delta_2$ — as in [1V].

---

## 7. End of the proof — changes stated

**7.1** $\jmath:\mathcal K_L\to\mathbb F$ extends $S_u$ on $L[z][f]$, injective by Lemma 1.4'.
(7.1) verbatim.

**7.2** $k_0'=L(u_1,u_2)$ is algebraically closed in $K_1=\jmath(\mathcal K_L)$ by Proposition 4.4'.
$\mu\in L[u][y]$ by Lemma 4.6 ($A=L[u_1,u_2]$; $\phi$ is integral over it as a root of the monic
$\Pi(u,y)$). Lemma 4.5, $\psi_i$, $R'\in L[z]^m$: verbatim; $R'\cdot f=0$ and
$R'(\xi)=\mathfrak d(\xi)\,c\,A_{k_0}(\alpha)$ (7.2).

**7.3** $L\to\mathbb Q$: verbatim; $q\in\mathbb Q[z]^m$, $q\cdot f=0$, $q(\xi)=c\,A_{k_0}(\alpha)$.

**7.4** Substitute $z\mapsto T^{k_0}z$ (an injective endomorphism of $\mathbb Q[[z]]$):
$q(T^{k_0}z)f(T^{k_0}z)=0$. From (0.3), $\det A_{k_0}(z)f(T^{k_0}z)=\mathrm{adj}(A_{k_0}(z))f(z)$. So
$\tilde p:=q(T^{k_0}z)\,\mathrm{adj}A_{k_0}(z)\in\mathbb Q[z]^m$ has $\tilde p\cdot f=0$ and
$\tilde p(\alpha)=q(\xi)\mathrm{adj}A_{k_0}(\alpha)=\det A_{k_0}(\alpha)\,c$; $p:=\tilde p/\det A_{k_0}(\alpha)$.
$\blacksquare$

---

## 8. Remarks

**8.1 Where the hypotheses are used.**
* Equal row sums: Lemma 1.10 (same size of both coordinates; (0.2)), Lemma 5.2'(c) (one rate
  $r^{l^k}$ for the upper bound, so the Liouville comparison involves one exponent $l^k$), and the
  coordinates of 4.1 (regularity). Without it the upper bound would still close (use
  $\min_i$ of the coordinate rates), but Lemmas 1.10 and 4.3' would need other arguments.
* $|\alpha_1|_2=|\alpha_2|_2<1$: convergence, Lemma 1.10, $\kappa>0$.
* $\beta=\alpha_1/\alpha_2$ not a root of unity (equivalent here to multiplicative independence):
  Lemma 1.10 only (and Remark 1.11).
* $2\le|\lambda'|<l$: Lemma 1.10 only ($\lambda'\ne0$ also for $\tau$ in 4.1 and injectivity of
  $z\mapsto Tz$).
* $\det A(T^k\alpha)\ne0$ for all $k$: $\det Y\notin I$, $M$, 7.4.
* 2-integrality: $|f_b|_{\mathcal B}\le1$ only (growth $CR^{|n|}$ with $R\,r<1$ would do, as in
  [1V] 11.1).

**8.2 Two-dimensional parameter versus a curve (point (b)).** [AF] Lemma 7.7 and 8.2 work on a
polydisc $D(\xi,r_2)$ around $\xi=T^{k_{l_0}}\alpha$; Section 5 here does the same with
$\mathcal A_\rho$ in $(s_1,s_2)$. A one-parameter curve $z=\xi+s\cdot v$ would break the proof at
two places: $z\mapsto\xi+sv$ is not injective on $\mathbb Q(z)$ (it kills
$v_2(z_1-\xi_1)-v_1(z_2-\xi_2)$), so $\iota$ and $\jmath$ would not be field embeddings; and Lemma
1.4' (needed for injectivity of $\jmath$ in 7.1) would fail. The implicit function step needs only
$\partial_y\Pi(\xi,y_0)\ne0$, i.e. $\mathrm{Disc}(\xi)\ne0$, exactly as in one variable.

**8.3 Departures from [AF].** Total-degree filtration in $Y$ ([1V] 8.3) kept. Theorem 5.4 replaced by
Lemma 1.10 (sparse instead of negligible; no Brown lemma, no Szemerédi, no [CZ]). Facts 1–7 of
Lemma 7.6 not needed. Cauchy estimates and analytic continuation replaced by the Gauss norm on
$\mathcal A_\rho$. Regularity proved (Prop. 4.4') instead of assumed.

---

## 9. Sanity checks

Script `session_scripts_2026-12-13/lifting_two_variable_sanity.py`, output `checks.out` in
the same folder (exact rationals; under a second).
1. For $T\in\{\begin{pmatrix}3&1\\0&4\end{pmatrix},\begin{pmatrix}4&0\\1&3\end{pmatrix},\begin{pmatrix}1&2\\3&0\end{pmatrix}\}$
   ($\lambda'=3,3,-2$) and $\alpha=(2,2/3)$, $k<6$: $v_2((T^k\alpha)_i)=l^k$ for both $i$, and
   $(T^k\alpha)_1/(T^k\alpha)_2=3^{\lambda'^k}$; $(1,-1)T=\lambda'(1,-1)$. All true. (The script also
   runs $\begin{pmatrix}2&3\\3&2\end{pmatrix}$, $\lambda'=-1$, which the Theorem excludes; it only
   tests the identity (0.2).)
2. Compatibility $\hat\sigma\kappa=\kappa\sigma$ on monomials $z^n$, $n_i<6$, for two $T$: true.
3. Dimension count of 6.3 for $N\in\{1,4,9\}$, $\delta_1<40$, $\epsilon<8$, $\delta_2<200$: no failure
   in 169765 cases.
4. Two sample constant sets: $\delta_1,\delta_2$ from (6.3'), (6.4') give $p\ge1$ and the
   contradiction inequality.
5. $\alpha=(2,2)$ (ratio a root of unity): $z_1-z_2$ vanishes at $T^k\alpha$ for all $k$ — the
   hypothesis on $\beta$ cannot be dropped from Lemma 1.10.

---

## 10. Status

**Proved in full here** (given the citations below): the two-variable non-archimedean analysis
(Lemmas 1.1'–1.6', 1.8'); the vanishing Lemma 1.10 (sparse zero sets along the orbit, elementary:
lowest homogeneous part + pigeonhole on approximate roots + height of $x_k-x_{k'}$); the ideal $I$
with sparse exceptional sets and its shift invariance (2.2'); relation matrix and invariance (2.3,
2.4'); Hilbert-function bounds (3.1, 3.2, 3.3'); the coordinate change $\kappa$ and its compatibility
with $\sigma$; regularity (4.3', 4.4'); the analytic relation matrix at $\xi=T^{k_0}\alpha$ with a
two-dimensional parameter (Section 5); the Key Lemma with recomputed parameters (Section 6); descent
and transport back to $\alpha$ (Section 7).

**Cited (standard; numbering as in [1V], from memory, "to be checked"):** items 1–9 of [1V] Section
10, with: Nullstellensatz over $\mathbb Q(z_1,z_2)$; Lemma 4.6 for the UFDs $\mathbb Q[z_1,z_2]$,
$L[u_1,u_2]$; Stichtenoth's four facts (Prop. 3.1.7, Thm. 3.1.11, Thm. 3.4.13, Thm. 3.5.1) for
function fields of one variable over the algebraically closed field $\overline{\overline{\mathbb Q}(x)}$
(Stichtenoth allows arbitrary constant fields), plus the elementary fact that the genus is preserved
by a field isomorphism that maps the constant field onto itself (proved in 4.3' step 2 from the
definition). Optional (not needed): [CZ] Theorem 3, stated for any absolute value of a number field,
which upgrades Lemma 1.10 to finiteness for algebraic coefficients (Remark 1.11).

**Not used / not checked:** Masser's 1982 theorem and its validity over $\mathbb Q_2$ (not read);
Nishioka's book Theorem 5.1.7 (not available). Neither is needed.

**Gaps:** none known. Points a referee should check first:
1. **Lemma 4.3' and Prop. 4.4'** (regularity) — new relative to both [1V] and [AF] (which assumes
   regularity in several variables). In particular: that the Hurwitz argument of [1V] is valid for a
   $\tau$-semilinear $\hat\sigma$ ($g(F_1)=g(F)$, $[F:F_1]=l$, $\psi$), and that
   $\kappa(\mathrm{Frac}\,L[[z]])\subseteq L(x)((t))$ with $\hat\sigma\kappa=\kappa\sigma$.
2. **The sparse framework** — that every use of "for all large $k$" in [1V] (Sections 2, 5.2, 6.3)
   needs only Lemma 1.9(a)–(c); I found no other use. If in doubt, Remark 1.11 restores [1V]'s
   cofinite framework verbatim at the cost of citing [CZ] Theorem 3.
3. **Section 6 recount** — Lemma 3.3' with $\binom{q+2}2$ and the new choice of $p$; numerically
   checked (Section 9, checks 3–4), and the exponent agrees with [AF] Lemma 8.4.

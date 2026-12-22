Reconstruction of [2V] Sections 2, 5, 7 in the final setting (S = S_j, coords (t,y) in G_m^{r+1},
h subfamily of fbar, h = D Mbar^* h, D = D'/q, q_n = prod_{i<n} Mbar^{*i} q, D'_n = D' Mbar^*D' ... ,
(2.1) q_n h = D'_n Mbar^{*n} h in Q[y^{+-1}][[t]]^s; base level K >= K_S; c in Q^s, c.h(pt_K)=0;
D_[a,b) = D(pt_a)...D(pt_{b-1}); SML so "small" = finite, cofinite framework).

S2. P = sum a_nu(t,y) Y^nu in L(t,y)[Y], Y an s x s matrix; a_nu = U/W lowest terms in the UFD
L[t,y^{+-1}]; value at (D_[K,k), pt_k) defined when W(pt_k) != 0 (all large k, Lemma 2.C + SML).
 Def 2.1: I_L = {P : P(D_[K,k), pt_k) = 0 for all large k}. sigma(P) = sum a_nu(Mbar(t,y)) (Y D)^nu.
 2.2(a) radical, 1 notin, det Y notin: det D_[K,k) = prod det D'(pt_i)/q(pt_i) != 0 for k >= K >= K_S (R').
 2.2(b) sigma ring endo of L(t,y)[Y] (Mbar^* field endo of L(t,y)); sigma^j P = P(Y D_j, Mbar^j(t,y)),
   D_j = D'_j/q_j; shift: sigma(P)(D_[K,k),pt_k) = P(D_[K,k) D(pt_k), pt_{k+1}) = P(D_[K,k+1),pt_{k+1})
   needs D regular at pt_k (R') and a_nu regular at pt_{k+1}.  OK.
 2.2(c) verbatim.  2.3: weak Nullstellensatz over the field Q(t,y) (generic point of S): phi in
   GL_s(alg closure of Q(t,y)).  2.4: P in I cap Q[Y,t,y^{+-1}] => P(phi D_j, Mbar^j(t,y)) = 0 in
   the algebraic closure (identity in a field; q_j is a non-zero element of Q(t,y), never evaluated). OK.

S5. 5.1 k = Q(t,y)(theta), theta integral over Q[t,y], Pi monic deg gamma in Q[t,y][X], phi = sum phi_j theta^j,
   dd in Q[t,y] common denominator, Disc in Q[t,y]\0, (5.1) q_0 = sum q_i (det phi)^i.
 5.2 k0 >= K with (Disc dd q_0)(pt_k0) != 0: bad set small (2.C) hence finite; xi = pt_k0 in Q^{r+1},
   |xi_t|_2 = 2^{-l^k0}, |xi_y,i|_2 = 1.
 5.3 Pi(xi, X) in Q[X] monic, discriminant Disc(xi) != 0 => simple root y0; IFT (1.6', r+1 vars, same
   scaling eps in all coordinates): phi_an in L[[s]], L = Q(y0) FIXED (independent of k), A_rho for rho<rho1.
 5.4 iota: Q(t,y) -> Frac L_v[[s]], t->u_t, y_i->u_y,i (units for rho<1), injective; extends to k
   (Pi irreducible). Phi = iota(phi) in M_s(A_rho) once dd(u)^{-1} in A_rho; det Phi(0) != 0 via q_0(xi).
 Lemma 5.1: Q in I_L cap L[Y,t,y^{+-1}] => Q(Phi iota(D_j), Mbar^j u) = 0 in Frac L_v[[s]]. (field identity)
 5.5 Xi = D_[K,k0) Phi(0)^{-1} in GL_s(L). Thtilde_k = Xi Phi D'_{n_k}(u) in M_s(A_rho), Q_k = q_{n_k}(u) in A_rho,
   Theta_k = Thtilde_k / Q_k in Frac (not in A_rho).  w_k = Mbar^{n_k} u, ||w_k,t|| <= 2^{-l^k}, y-parts units.
 Lemma 5.2: (a) Thtilde_k(0)/Q_k(0) = Xi Phi(0) D_[k0,k) = D_[K,k);  Q_k(0) = prod_{k0<=i<k} q(pt_i) != 0.
   (b) ||Thtilde_k||, ||Q_k|| <= C0 beta^k, beta = max(1,|D'|,|q|).
   (d) c Thtilde_k h(w_k) = c Xi Phi D'_n(u) h(Mbar^n u) = Q_k * (c Xi Phi h(u))  [(2.1) at u, Lemma 1.2(d)].
   (e) P(Xi Y) in I_L, deg_Y P <= n => Stilde^(n)(P) = Q_k^n P(Theta_k, w_k) = Q_k^n iota(P(Xi phi D_n, Mbar^n)) = 0.
 Key Lemma with homogenised substitution: s^lambda coefficient comparison at a monomial of minimal
   total degree of hfrak^{v0}: |q_{n_k}(xi)^{2 delta1} x_k| <= A1 (C0 beta^k)^{2delta1} 2^{-p l^k};
   lower bound for the same eta_k via q^{|nu|} D_[K,k)^nu = (D_[K,k0) D'_[k0,k))^nu: house (2q)^{l^k(c_D d1 + d2)} C^{k d1}.
   Integer cofactors (den, 3-powers) only increase |.|_2-lower bound. Parameter choice closes. OK.

S7. 7.1 j: K_L = L(t,y)(h) -> F extends S_u on L[t,y^{+-1}][h] (subset of B: bounded coefficients),
   injective by Lemma 1.4'' (evaluate y at points of a polydisc, one-variable identity principle).
 7.2 Prop 4.4'' needs only Mbar^* h = D^{-1} h (K_L stable), not det Abar != 0.  mu in L[u][X] (L[u] UFD,
   phi_an root of monic Pi(u,X)); R' in L[t,y]^s, R'.h = 0, R'(xi) = dd(xi) c Xi Phi(0) = dd(xi) c D_[K,k0) in Q^s.
 7.3 L -> Q: p0 in Q[t,y]^s, p0.h = 0, p0(pt_k0) = c D_[K,k0).
 7.4 (C9) ptilde = q_n Mbar^{*n}(p0) adj D'_n, n = k0-K: ptilde.h = det D'_n Mbar^{*n}(p0.h) = 0;
   ptilde(pt_K) = q_n(pt_K) c D'_n(pt_K)/q_n(pt_K) adj D'_n(pt_K) = c det D'_n(pt_K) != 0 (R').  OK.

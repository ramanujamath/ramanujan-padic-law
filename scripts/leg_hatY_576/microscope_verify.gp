\\ Exact verification of a deformation found by microscope_search.c (Leg32 at 1/576).
\\
\\ A deformation is given by m0 and a list of extra factors [A2, ntype, m, den]
\\ (a = A2/2; ntype 0:M 1:j 2:M-1-j 3:M-1 4:h-M 5:h-j 6:2M-1-j; den = 1 for a denominator factor),
\\ exactly as printed by the C program. For u in {0, 1/2, 1}:
\\   g(u;h) = sum_{0<=j<M<=h} T(M,j) * (1/2 + lam0(u)(h+1/2))_M/(1/2)_M * prod_i ((a_i + m_i(2u-1)(h+1/2))_{n_i}/(a_i)_{n_i})^{+-1},
\\   lam0(u) = -1 + m0 (2u-1),  T(M,j) = 4^M (M-1)!^2/(j!(2M-1-j)!) binomial(2j,j) (-1/2)^j.
\\ g(1/2;h) = W(h) by construction.
\\
\\ verify(m0, facs, H, PMAX):
\\   - guesses a first-order (hypergeometric) recurrence for g(0;h), g(1;h), h = 1..H, by linear algebra over Q;
\\   - checks the midpoint congruence g(1/2) == (g(0)+g(1))/2 (mod p^2) at primes 7 <= p < PMAX, h = (p-1)/2,
\\     which holds when the deformation is p-integral (the condition the C search does not test);
\\   - checks (W_p) itself at those primes, as a control.

poch(a, n) = prod(i = 0, n - 1, a + i);
T(M, j) = 4^M * (M - 1)!^2 / (j! * (2*M - 1 - j)!) * binomial(2*j, j) * (-1/2)^j;
nidx(t, M, j, h) = [M, j, M - 1 - j, M - 1, h - M, h - j, 2*M - 1 - j][t + 1];

g(u, h, m0, facs) =
{
  my(s = 0, x = h + 1/2, lam0 = -1 + m0*(2*u - 1));
  for (M = 1, h,
    my(pi = poch(1/2 + lam0*x, M) / poch(1/2, M));
    if (pi == 0, next);
    for (j = 0, M - 1,
      my(t = T(M, j) * pi);
      for (k = 1, #facs,
        my(f = facs[k], a = f[1]/2, n = nidx(f[2], M, j, h), v);
        v = poch(a + f[3]*(2*u - 1)*x, n) / poch(a, n);
        if (f[4], if (v == 0, return("bad")); v = 1/v);
        t *= v);
      s += t));
  s;
}

\\ recurrence of order r, degree d for G[1..#G]: sum_{t=0..r} P_t(h) G(h+t) = 0, fitted on the first terms and
\\ checked on all of them; returns [P_0,...,P_r] or 0
guessrec(G, r, d) =
{
  my(nc = (r + 1)*(d + 1), n = #G - r);
  if (n < nc + 6, return(0));
  my(A = matrix(nc + 4, nc, i, k, my(t = (k - 1) \ (d + 1), e = (k - 1) % (d + 1)); i^e * G[i + t]));
  my(K = matker(A)); if (#K != 1, return(0));
  my(c = K[, 1]);
  for (i = 1, n, if (sum(k = 1, nc, my(t = (k - 1) \ (d + 1), e = (k - 1) % (d + 1)); c[k] * i^e * G[i + t]) != 0, return(0)));
  vector(r + 1, t, Pol(Vecrev(c[(t - 1)*(d + 1) + 1 .. t*(d + 1)]), 'h));
}
guesshyp(G, d) = guessrec(G, 1, d);

Wp_rhs(p) =
{
  my(h = (p - 1)/2, q3 = (3^(p - 1) - 1)/p, q2 = (2^(p - 1) - 1)/p);
  my(li = sum(k = 1, p - 1, Mod(-2, p)^k / Mod(k, p)^2));
  my(chi = if (p % 4 == 1, 1, -1));
  my(B = 4^(p - 3) * (subst(bernpol(p - 2), 'x, 1/4) - subst(bernpol(p - 2), 'x, 3/4))); \\ B_{p-2,chi_-4}
  my(L = -B / (p - 2));                                \\ L(3-p, chi_-4) = -B_{p-2,chi}/(p-2)
  Mod(-3*q3, p^2) + p * lift(li - Mod(q2, p)^2 - 8*chi*Mod(L, p));
}

verify(m0, facs, H = 24, PMAX = 200) =
{
  my(G0 = vector(H, h, g(0, h, m0, facs)), G1 = vector(H, h, g(1, h, m0, facs)));
  if (#select(x -> x == "bad", G0) || #select(x -> x == "bad", G1), print("denominator vanishes"); return);
  print("g(0): hypergeometric guess ", guesshyp(G0, 6));
  print("g(1): hypergeometric guess ", guesshyp(G1, 6));
  my(okmid = 0, okW = 0, n = 0);
  forprime (p = 7, PMAX,
    my(h = (p - 1)/2, w = g(1/2, h, m0, facs), a = g(0, h, m0, facs), b = g(1, h, m0, facs));
    n++;
    if (valuation(denominator(a), p) == 0 && valuation(denominator(b), p) == 0
        && Mod(w, p^2) == Mod((a + b)/2, p^2), okmid++);
    if (Mod(w, p^2) == Wp_rhs(p), okW++));
  printf("midpoint congruence at %d of %d primes; (W_p) at %d of %d primes\n", okmid, n, okW, n);
}

\\ control: the undeformed W(h) (m0 = 0, no factors) must satisfy (W_p) at every prime
\\ verify(0, [], 12, 200)

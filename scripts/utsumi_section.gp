\\ Utsumi's construction (arXiv:2209.02463, Thm 5.1) of the section P_phi on the Inose surface of
\\ E x E, for phi = alpha = (1+sqrt(D))/2 in End(E), E the class-number-one CM curve of disc D.
\\ Variable priorities: x1, x2 > x > ww (number field K = Q(ww), ww^2 = D).
\\ Kummer cubic C_u:  x2^3 + A x2 z^2 + B z^3 = u^6 (x1^3 + A x1 z^2 + B z^3),  origin O = (1:u^2:0).
\\ Everything is evaluated at a rational value u0 of u (evaluation/interpolation strategy).

ww = varlower("ww");
x1 = varhigher("x1"); x2 = varhigher("x2");

\\ smallest short Weierstrass model y^2 = x^3 + A x + B with j(E) = j
cm_setup(D) = {
  my(K, j, E0, A, B, f, c = 1);
  K = nfinit(ww^2 - D);
  j = round(real(ellj((1 + sqrt(D))/2)));
  E0 = ellinit(ellfromj(j)); A = -27*E0.c4; B = -54*E0.c6;
  f = factor(gcd(numerator(A), numerator(B)))[,1];
  for (i = 1, #f, my(p = f[i]); while (A % p^4 == 0 && B % p^6 == 0, A /= p^4; B /= p^6));
  [K, j, A, B, ellinit([A, B], K)]
}

nfsqrt(K, a) = { my(R = nfroots(K, 'x^2 - lift(a))); if (#R == 0, error("mu not in K")); R[1] }

\\ all endomorphisms of degree d = N(alpha), as [x-num, x-den, y-num, y-den]:
\\ alpha(x, y) = (N1/D1, y*N3/D3)
endos(S, d) = {
  my(K = S[1], A = S[3], B = S[4], E = S[5], F, out = List());
  F = nffactor(K, elldivpol(ellinit([A, B]), d))[,1];
  for (i = 1, #F, if (poldegree(F[i]) == (d - 1)/2,
    my(I = ellisogeny(E, F[i]), Ei = I[1], mu2, mu, r, s, t);
    mu2 = (B*Ei[4])/(A*Ei[5]); mu = nfsqrt(K, mu2);
    r = I[2][1]; s = I[2][2]; t = I[2][3];
    listput(out, [mu2*r, t^2, mu^3*polcoef(s, 1, 'y), t^3])));
  Vec(out)
}

checkendo(S, M) = { my(A = S[3], B = S[4]); simplify(lift((M[3]/M[4])^2*(x^3 + A*x + B) - ((M[1]/M[2])^3 + A*M[1]/M[2] + B))) }

\\ projective cubic and chord-tangent group law with origin O
cubG(S, u, P) = { my(A = S[3], B = S[4]); P[2]^3 + A*P[2]*P[3]^2 + B*P[3]^3 - u^6*(P[1]^3 + A*P[1]*P[3]^2 + B*P[3]^3) }
cubgrad(S, u, P) = { my(A = S[3], B = S[4], X = P[1], Y = P[2], Z = P[3]);
  [-u^6*(3*X^2 + A*Z^2), 3*Y^2 + A*Z^2, 2*A*Y*Z + 3*B*Z^2 - u^6*(2*A*X*Z + 3*B*Z^2)] }
pnorm(P) = { my(k = if (P[3] != 0, 3, if (P[2] != 0, 2, 1))); P / P[k] }
third(S, u, P, Q) = {
  my(b, c, R);
  P = pnorm(P); Q = pnorm(Q);
  if (P == Q,
    \\ tangent at P: line L = grad(P); third point: solve on the line
    my(L = cubgrad(S, u, P), KL = matker(Mat(L)), T);
    \\ a point T on the tangent line L, not equal to P; parametrize P + t T
    T = KL[,1]~; if (matrank(Mat([P; T])) < 2, T = KL[,2]~);
    my(g = cubG(S, u, P + 't*T), c3 = polcoef(g, 3, 't), c2 = polcoef(g, 2, 't));
    \\ g = t^2 (c2 + c3 t) since P is a double root
    if (c3 == 0, return([0, 0, 0]));
    return(pnorm(P - (c2/c3)*T)));
  b = cubgrad(S, u, P) * Q~; c = cubgrad(S, u, Q) * P~;
  pnorm(c*P - b*Q)
}
cubO(u) = [1, u^2, 0];
cubObar(S, u) = { my(A = S[3], B = S[4]); pnorm([-B*(1 + u^2 + u^4), -B*u^2*(1 + u^2 + u^4), A*u^2*(1 + u^2)]) }
cubneg(S, u, P) = third(S, u, P, cubObar(S, u));
cubadd(S, u, P, Q) = third(S, u, cubO(u), third(S, u, P, Q));
cubsub(S, u, P, Q) = cubadd(S, u, P, cubneg(S, u, Q));

\\ residual point Q_sg on C_{u0} (sg = +1 or -1), l = (d+1)/2, odd d
resid_point(S, M, d, u0, sg) = {
  my(A = S[3], B = S[4], l = (d + 1)/2, mons = List(), pp, n, Mt, Ob, rO, rOb, ker, F, C, R, q, x1Q, g);
  for (i = 0, l, for (j = 0, l - i, listput(mons, [i, j])));
  pp = M[3] - sg*u0^3*M[4]; n = poldegree(pp, 'x);
  my(cols = vector(#mons, k, my(i = mons[k][1], j = mons[k][2]);
              Vecrev(lift(Mod('x^i*M[1]^j*M[2]^(l - j), pp)), n)));
  Mt = matrix(n, #mons, a, b, cols[b][a]);
  Ob = cubObar(S, u0);
  rO = vector(#mons, k, my(i = mons[k][1], j = mons[k][2]); if (i + j == l, u0^(2*j), 0));
  rOb = vector(#mons, k, my(i = mons[k][1], j = mons[k][2]); Ob[1]^i*Ob[2]^j*Ob[3]^(l - i - j));
  ker = matker(matconcat([Mt; rO; rOb]));
  F = sum(k = 1, #mons, ker[k, 1]*x1^mons[k][1]*x2^mons[k][2]);
  C = x2^3 + A*x2 + B - u0^6*(x1^3 + A*x1 + B);
  R = polresultant(F, C, x2);
  q = divrem(R, subst(pp, 'x, x1), x1); if (q[2] != 0, error("pp does not divide"));
  q = q[1];
  if (Ob[3] != 0, my(qq = divrem(q, x1 - Ob[1]/Ob[3], x1)); if (qq[2] != 0, error("Obar factor")); q = qq[1]);
  if (poldegree(q, x1) != 1, error(Str("residual degree ", poldegree(q, x1))));
  x1Q = -polcoef(q, 0, x1)/polcoef(q, 1, x1);
  g = gcd(subst(F, x1, x1Q), subst(C, x1, x1Q));
  if (poldegree(g, x2) != 1, error("x2 not unique"));
  [x1Q, -polcoef(g, 0, x2)/polcoef(g, 1, x2), 1]
}

\\ P_phi on C_{u0}: Q_+ - Q_-
sect_at(S, M, d, u0) = {
  my(Qp = resid_point(S, M, d, u0, 1), Qm = resid_point(S, M, d, u0, -1));
  [Qp, Qm, cubsub(S, u0, Qp, Qm)]
}

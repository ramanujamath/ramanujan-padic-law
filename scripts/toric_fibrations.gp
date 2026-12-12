\\ Elliptic fibrations of X_lambda : x + y + z + 1/(x y z^3) = lambda by monomials T = x^a y^b z^c.
\\ For each primitive (a,b,c), project the Newton polytope, bring the fibre polygon to a shape
\\ ellfromeqn accepts, and read off the Kodaira data at T = 0 and T = oo and the discriminant degree.
\\ lambda is fixed to a generic rational value LAM.

LAM = 7; GR = 6;
VERT = [[1,0,0],[0,1,0],[0,0,1],[-1,-1,-3],[0,0,0]];   \\ last = constant term -lambda
COEF(lam) = [1,1,1,1,-lam];

\\ pick rows r2, r3 with det [r; r2; r3] = +-1 by search
basis_with(r) = {
  for (s = 1, 3, forvec(v = vector(6, i, [-2, 2]),
    my(M = matconcat([r; [v[1], v[2], v[3]]; [v[4], v[5], v[6]]]));
    if (abs(matdet(M)) == 1, return(M))));
  error("no completion")
}

\\ Kodaira type from (ord c4, ord c6, ord Delta) of a minimal model
kod(o4, o6, oD) = {
  if (oD == 0, return("I0"));
  if (o4 == 0, return(Str("I", oD)));
  if (oD == 2, return("II")); if (oD == 3, return("III")); if (oD == 4, return("IV"));
  if (oD == 6 && o4 >= 2 && o6 >= 3, return("I0*"));
  if (o4 == 2 && o6 == 3 && oD > 6, return(Str("I", oD - 6, "*")));
  if (oD == 8, return("IV*")); if (oD == 9, return("III*")); if (oD == 10, return("II*"));
  Str("?", [o4, o6, oD])
}

\\ local data at T = 0 of a Weierstrass model with coefficients rational in T
locdata(E, T) = {
  my(c4 = E.c4, c6 = E.c6, D = E.disc, o4 = valuation(c4, T), o6 = valuation(c6, T), oD = valuation(D, T), k);
  if (c4 == 0, o4 = oo); if (c6 == 0, o6 = oo);
  k = floor(min(min(o4/4, o6/6), oD/12));
  o4 -= 4*k; o6 -= 6*k; oD -= 12*k;
  if (o4 == oo, o4 = 99); if (o6 == oo, o6 = 99);
  [kod(o4, o6, oD), oD]
}

try_monomial(r, lam) = {
  my(M = basis_with(r), C = COEF(lam), pts, tp, best = 0);
  pts = vector(#VERT, i, [M[2,]*VERT[i]~, M[3,]*VERT[i]~]);
  tp = vector(#VERT, i, M[1,]*VERT[i]~);
  forvec(g = vector(4, i, [-GR, GR]), my(G = [g[1], g[2]; g[3], g[4]]);
    if (abs(matdet(G)) == 1,
      my(q = vector(#pts, i, G*pts[i]~), mx = vecmin(vector(#q, i, q[i][1])), mny = vecmin(vector(#q, i, q[i][2])));
      q = vector(#q, i, [q[i][1] - mx, q[i][2] - mny]);
      my(dx = vecmax(vector(#q, i, q[i][1])), dy = vecmax(vector(#q, i, q[i][2])), tot = vecmax(vector(#q, i, q[i][1] + q[i][2])));
      if ((dy <= 2 && dx <= 4) || tot <= 3,
        my(P = sum(i = 1, #q, C[i]*'T^tp[i]*'x^q[i][1]*'y^q[i][2]));
        P = P * 'T^(-valuation(P, 'T));
        my(E = iferr(ellinit(ellfromeqn(P)), err, 0));
        if (E != 0 && E.disc != 0,
          my(d0 = locdata(E, 'T), Einf = ellinit(substvec(ellfromeqn(P), ['T], [1/'T])), dinf);
          dinf = locdata(Einf, 'T);
          return([r, d0, dinf, factor(numerator(E.disc))[,2]~, P])))));
  0
}

scan(B = 2, lam = LAM) = {
  my(out = List());
  forvec(r = vector(3, i, [-B, B]), if (r != [0,0,0] && content(r) == 1,
    my(res = iferr(try_monomial(r, lam), err, 0)); if (res != 0, listput(out, res))));
  Vec(out)
}

\\ D(beta) for a rational curve s -> (x(s), y(s), z(s)) on X_lambda : x + y + z + 1/(x y z^3) = lambda.
\\ beta = sum_s b_s - h(x ^ y ^ z)  (Goncharov's pushforward, notes Subsection beta8):
\\   h((s-a)^(s-b)^(s-c)) = -[(a-b)/(a-c)]_2, and h = 0 on terms with a constant factor;
\\   b_s = nullhomotopy of the residue at s, found from the dominant monomials of the equation at s.
\\ Input: x, y, z rational functions in 'x (the parameter s), coefficients polmods in ell
\\ (ell^2 = l2, ell = lambda) or rationals; sg = +-1 picks the embedding lambda = sg*sqrt(l2).
\\ Requires ell to be a variable of lower priority than x.

BW(z) = imag(polylog(2, z)) + arg(1 - z)*log(abs(z));
MON = [[1,0,0],[0,1,0],[0,0,1],[-1,-1,-3]];
wedge3(u, w) = [u[1]*w[2] - u[2]*w[1], u[1]*w[3] - u[3]*w[1], u[2]*w[3] - u[3]*w[2]];

embc(c, lv) = subst(lift(c), ell, lv);
embpol(f, lv) = { my(g = lift(f)); if (type(g) != "t_POL" || variable(g) != 'x, return(embc(g, lv)));
  Pol(vector(poldegree(g) + 1, k, embc(polcoef(g, poldegree(g) + 1 - k), lv)), 'x) }

\\ nullhomotopy of the residue at a point with valuation vector v and leading coefficients x0
dopoint(v, x0) = {
  my(vals = vector(4, m, MON[m]*v~), mn = vecmin(concat(vals, [0])), dom = List(), res, mv);
  for (m = 1, 4, if (vals[m] == mn, listput(dom, m)));
  mv = [x0[1], x0[2], x0[3], 1/(x0[1]*x0[2]*x0[3]^3)];
  res = [v[3], -v[2], v[1]];
  if (mn == 0 && #dom == 0, return([0., "interior", v]));
  if (mn < 0 && #dom == 2,
    my(d = MON[dom[1]] - MON[dom[2]], M2 = matconcat([wedge3(d, [1,0,0])~, wedge3(d, [0,1,0])~, wedge3(d, [0,0,1])~]));
    if (matrank(matconcat([M2, res~])) == matrank(M2), return([0., "2-term torsion", v]));
    return([0., "2-term NONTORSION", v, res]));
  if (mn < 0 && #dom == 3,
    my(m1 = dom[1], m2 = dom[2], m3 = dom[3], p = -mv[m1]/mv[m3], dp = wedge3(MON[m1] - MON[m3], MON[m2] - MON[m3]), c = 0, j);
    if (abs(1 - p + mv[m2]/mv[m3]) > 1e-15*(1 + abs(p)), return([0., "3-term relation fails", v]));
    for (j = 1, 3, if (dp[j] != 0, c = res[j]/dp[j]; break));
    if (dp*c != res, return([0., "3-term not proportional", v, res, dp]));
    return([c*BW(p), Str("3-term c=", c), v, p]));
  [0., Str("UNHANDLED dom=", Vec(dom), " mn=", mn), v, res]
}

curve_beta(X, Y, Z, l2, sg, tol = 1e-25) = {
  my(lv = sg*sqrt(l2*1.), F = [X, Y, Z], NF = nfinit(ell^2 - l2), facs = List(), R = List(), ords, cst, H = 0., Bs = 0., diag = List());
  for (i = 1, 3, my(f = lift(F[i]));
    foreach([numerator(f), denominator(f)], p, if (type(p) == "t_POL" && poldegree(p, 'x) > 0,
      my(A = nffactor(NF, p)); for (k = 1, #A[,1], listput(facs, A[k,1]/pollead(A[k,1]))))));
  facs = Set(Vec(facs));
  for (k = 1, #facs, my(rr = polroots(embpol(facs[k], lv))); for (m = 1, #rr, listput(R, [rr[m], k])));
  R = Vec(R);
  ords = matrix(#facs, 3, k, i, my(f = lift(F[i])); valuation(numerator(f), facs[k]) - valuation(denominator(f), facs[k]));
  cst = vector(3, i, my(f = lift(F[i])); embc(pollead(numerator(f))/pollead(denominator(f)), lv));
  \\ h: triple sum over roots of x, y, z
  my(Rx = [a | a <- [1..#R], ords[R[a][2], 1] != 0], Ry = [b | b <- [1..#R], ords[R[b][2], 2] != 0], Rz = [c | c <- [1..#R], ords[R[c][2], 3] != 0]);
  foreach(Rx, a, my(ea = ords[R[a][2], 1], ra = R[a][1]);
    foreach(Ry, b, if (b == a, next); my(eab = ea*ords[R[b][2], 2], rab = ra - R[b][1]);
      foreach(Rz, c, if (c == a, next); H -= eab*ords[R[c][2], 3]*BW(rab/(ra - R[c][1])))));
  \\ residues at the roots
  for (a = 1, #R, my(k = R[a][2], v = vector(3, i, ords[k, i]), x0 = cst, r);
    for (m = 1, #R, if (m == a, next); for (i = 1, 3, my(e = ords[R[m][2], i]); if (e, x0[i] *= (R[a][1] - R[m][1])^e)));
    r = dopoint(v, x0); Bs += r[1]; listput(diag, r));
  my(vinf = vector(3, i, my(f = lift(F[i])); poldegree(denominator(f), 'x) - poldegree(numerator(f), 'x)), rinf = dopoint(vinf, cst));
  Bs += rinf[1]; listput(diag, rinf);
  [Bs - H, Bs, H, Vec(diag)]
}

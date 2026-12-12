\\ Hesse shape of tr(Z) + TT (hesse41_prime.py). Input: Z0 (points z0 in F_p), QQ (trace values), lam.
\\ Returns [4, eps, hesse_ok, A, R1, total degree, T] with P = s A, R = -s^2 R1 (Y = -eps A~^2/(A s R1)), or [code] on failure.
try1(Z0, QQ, lam, TT) = { my(p = lam.mod, N = #Z0, QT, M, rr, half = lam/2, FX, FY, A, Am, Rf, R1, Pp, Pm, R, w0 = lam^2/4, nb, eps);
  QT = vector(N, i, norm3(add(QQ[i], TT*Mod(1,p), Z0[i]*(lam - Z0[i]))));
  M = prod(i = 1, N, 'x - Z0[i]); rr = (V -> ratrec(M, polinterpolate(Z0, V), N));
  FX = subst(rr(vector(N, i, QT[i][1])), 'x, 'x + half); FY = subst(rr(vector(N, i, QT[i][2])), 'x, 'x + half);
  if (poldegree(numerator(FX)) + poldegree(denominator(FX)) > N - 10, return([5]));
  nb = numerator(FX); if (!issquare(nb/pollead(nb), &A), return([0]));
  A = A/pollead(A); Am = subst(A, 'x, -'x); Rf = -A^2/(FX*Am); if (type(Rf) != "t_POL", return([1]));
  R1 = Rf/'x; if (type(R1) != "t_POL" || R1 != subst(R1, 'x, -'x), return([2]));
  eps = if (FY == -Am^2/(A*Rf), 1, if (FY == Am^2/(A*Rf), -1, 0)); if (!eps, return([3]));
  Pp = 'x*A; Pm = subst(Pp, 'x, -'x); R = -'x^2*R1;
  [4, eps, Pp^3 + Pm^3 + (w0 - 'x^2)*R*Pp*Pm - R^3 == 0, A, R1, poldegree(numerator(FX)) + poldegree(denominator(FX))] }
analyse(Z0, QQ, lam) = { my(r); foreach([[1,0,0], [0,1,0], [1,-1,0]], T, r = try1(Z0, QQ, lam, T); if (r[1] == 4, return(concat(r, [T])))); r }

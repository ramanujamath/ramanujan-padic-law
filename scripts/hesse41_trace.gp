\\ group law on X^2Y+XY^2+Z^3=wXYZ with origin (1:-1:0), and the trace of the Inose curve (hesse41_trace.py)
Fc(P, w) = P[1]^2*P[2] + P[1]*P[2]^2 + P[3]^3 - w*P[1]*P[2]*P[3];
gradF(P, w) = [2*P[1]*P[2] + P[2]^2 - w*P[2]*P[3], P[1]^2 + 2*P[1]*P[2] - w*P[1]*P[3], 3*P[3]^2 - w*P[1]*P[2]];
dot(a, b) = a[1]*b[1] + a[2]*b[2] + a[3]*b[3];
cross(a, b) = [a[2]*b[3] - a[3]*b[2], a[3]*b[1] - a[1]*b[3], a[1]*b[2] - a[2]*b[1]];
iszv(v) = v[1] == 0 && v[2] == 0 && v[3] == 0;
tangent3(P, w) = { my(L = gradF(P, w), V, q, f, E = [[1,0,0],[0,1,0],[0,0,1]]);
  for (i = 1, 3, V = cross(L, E[i]); if (iszv(V) || iszv(cross(V, P)), next);
    f = Fc(V, w); q = polcoef(Fc(P + 't*V, w), 2, 't);
    if (f == 0 && q == 0, next); return(f*P - q*V)); error("tangent3") }
third(P, Q, w) = { my(a, b, R); if (iszv(cross(P, Q)), return(tangent3(P, w)));
  a = dot(gradF(Q, w), P); b = dot(gradF(P, w), Q); R = a*P - b*Q; if (iszv(R), return(tangent3(P, w))); R }
OO = [1, -1, 0];
add(P, Q, w) = third(OO, third(P, Q, w), w);
norm3(P) = { for (i = 0, 2, my(c = P[3 - i]); if (c != 0, return(P/c))); error("zero point") }
toFp(P, p) = { my(Q = norm3(P)); vector(3, i, my(c = Q[i]); if (type(c) == "t_FFELT", c = c.pol; if (poldegree(c) > 0, error("not in Fp"))); Mod(lift(c), p)) }
\\ reduce the curve mod p with ell -> lam
redZ(p, lam) = { ZR = vector(3, i, my(f = lift(Zc[i])); [subst(numerator(f), ell, lam)*Mod(1,p), subst(denominator(f), ell, lam)*Mod(1,p)]); }
traceat(z0, p, lam) = { my(w = z0*(lam - z0), g = ZR[3][1] - z0*ZR[3][2], fa = factormod(lift(g), p), S = OO);
  for (r = 1, #fa~, my(h = fa[r,1], e = fa[r,2], k = poldegree(h), a = ffgen(h*Mod(1,p), 't), A, P, T, nx, dx, ny, dy);
    nx = subst(lift(ZR[1][1]), 'x, a); dx = subst(lift(ZR[1][2]), 'x, a);
    ny = subst(lift(ZR[2][1]), 'x, a); dy = subst(lift(ZR[2][2]), 'x, a);
    P = [z0*nx*dy, z0*ny*dx, dx*dy] * Mod(1, p); T = P;
    for (i = 1, k - 1, P = vector(3, m, P[m]^p); T = add(T, P, w));
    T = toFp(T, p); for (i = 1, e, S = add(S, T, Mod(w, p))));
  norm3(S) }
ratrec(M, L, n) = { my(r0 = M, r1 = L, t0 = 0, t1 = 1, q, tmp);
  while (poldegree(r1) >= n/2, q = r0 \ r1; tmp = r0 - q*r1; r0 = r1; r1 = tmp; tmp = t0 - q*t1; t0 = t1; t1 = tmp);
  r1/t1 }

\\ Multimodular evaluation of the Inose section P_alpha (Utsumi's construction) for the CM curve with
\\ CM by O_K, K = Q(sqrt(D)), h(K) = 1, alpha = (1 + sqrt(D))/2 of degree N = (1 - D)/4.
\\ Over F_p (p split in K) compute, for many s = u0^6, the X-coordinate of P_alpha on the Inose model
\\   Y^2 = X^3 - (lambda^4/48) X + (s + 1/s - 2(1 - j/1728)),   lambda^2 = j^(1/3),
\\ which is birational to X_lambda (see inose_map in the notes).  Requires utsumi_section.gp and
\\ the CUB_a* functions (line pencil through Obar on the Kummer cubic).

\\ reduced short model of E with j(E) = j; return also the scaling c with X_short = 36 x / c^2
cm_short(D) = {
  my(j, E0, A, B, f, c = 1);
  j = round(real(ellj((1 + sqrt(D))/2)));
  E0 = ellinit(ellfromj(j)); A = -27*E0.c4; B = -54*E0.c6;
  f = factor(gcd(numerator(A), numerator(B)))[,1];
  for (i = 1, #f, my(q = f[i]); while (A % q^4 == 0 && B % q^6 == 0, A /= q^4; B /= q^6; c *= q));
  [j, A, B, c]
}

\\ the x-coordinate kernel polynomial (over Q(aa), aa^2 = D) of alpha on the reduced short model,
\\ from a kernel polynomial kp(x) on the model y^2 + y = x^3 + a4 x + a6 (b2 = 0, X = 36 x)
kernel_short(kp, c) = { my(g = subst(kp, 'x, c^2*'x/36)); g / pollead(g) }

\\ setup mod p: map aa -> r (a root of aa^2 - D mod p); return [S, M] for utsumi_section.gp's functions
setup_modp(D, kp, p) = {
  my(cs = cm_short(D), j = cs[1], A = Mod(cs[2], p), B = Mod(cs[3], p), r = sqrt(Mod(D, p)), g, E, I, Ei, mu2, mu, rr, ss, tt);
  g = kernel_short(kp, cs[4]);
  g = Pol(apply(c -> Mod(subst(lift(c), aa, lift(r)), p) * 1, Vec(g)), 'x);
  E = ellinit([A, B]);
  I = ellisogeny(E, g); Ei = ellinit(I[1]);
  mu2 = (B*Ei.a4)/(A*Ei.a6); mu = sqrt(mu2);
  rr = I[2][1]; ss = I[2][2]; tt = I[2][3];
  [[0, j, A, B, E], [mu2*rr, tt^2, mu^3*polcoef(ss, 1, 'y), tt^3]]
}

Wcurve_p(S, u0) = { my(A = S[3], B = S[4], Dd, k3, k2, k1, k0);
  Dd = CUB_a1(A, B, u0, 'xx)^2 - 4*CUB_a2(A, B, u0, 'xx)*CUB_a0(A, B, u0, 'xx);
  k3 = polcoef(Dd, 3, 'xx); k2 = polcoef(Dd, 2, 'xx); k1 = polcoef(Dd, 1, 'xx); k0 = polcoef(Dd, 0, 'xx);
  [ellinit([0, k2, 0, k1*k3, k0*k3^2]), k3] }

l2of(j) = if (j < 0, -sqrtnint(-j, 3), sqrtnint(j, 3));

\\ X-coordinate of P_alpha on the Inose model at s = u0^6 (u0 an intmod)
Xsect_modp(S, M, N, u0) = {
  my(R, W, EW, k3, Pw, A4, A6, a2, a4s, a6s, l2, be, b4, b6, uu2, X1);
  R = sect_at(S, M, N, u0);
  W = Wcurve_p(S, u0); EW = W[1]; k3 = W[2];
  Pw = ellsub(EW, Wpt(S, u0, R[1], k3), Wpt(S, u0, R[2], k3));
  if (#Pw == 1, return(oo));
  a2 = EW.a2; A4 = EW.a4; A6 = EW.a6;
  a4s = A4 - a2^2/3; a6s = 2*a2^3/27 - a2*A4/3 + A6;          \\ short model after x -> x - a2/3
  l2 = l2of(S[2]); be = 1 - S[2]/1728;
  b4 = -l2^2/48; b6 = u0^6 + 1/u0^6 - 2*be;
  uu2 = (a6s*b4)/(a4s*b6);
  X1 = Pw[1] + a2/3;
  X1 / uu2
}

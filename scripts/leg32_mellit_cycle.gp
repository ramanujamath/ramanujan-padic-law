\\ Leg32: an explicit higher Chow cycle (Mellit's construction in Legendre form) and the exact CM values
\\ (thread 2026-12-19, thm:leg32cycle).  Run:  gp -q scripts/leg32_mellit_cycle.gp
\\
\\ Legendre curve E_lam : y^2 = f(x) = x(x-1)(x-lam) over X(2), lam = lambda(tau'), tau' = 2 tau (X_0(4) ~ X(2)).
\\ Cycle: C = {x_1 + x_2 = 1} in E x E, F = y_1 - i y_2.  y_1^2 + y_2^2 = (1-2 lam) x_1 (x_1 - 1), so div F is
\\ supported on 2-torsion and O; C degenerates only at lam = 1/2 (tau' = i), into the graphs of [i], [-i].
\\ At the CM fibres tau' = i sqrt3, 1+2i, i sqrt7 (z = -1/192, 1/576, -1/4032) the regulator against
\\ eta = Re(dz1 ^ d zbar2)/Im tau' is computed as an intersection number:
\\    sqrt|D'| <xi, eta> = log|alpha| - (1+|D'|) log|1-2 lam|,  alpha = <xi~, Gamma_delta + (0,A_lam)>,
\\ delta = sqrt(D') = 2 delta0, with the corrections (A_0 x E, 1/(x_2-1)), (A_1 x E, 1/x_2), (E x O, 1/(x_1(x_1-1))).
\\ The x-map of delta0 is found numerically from the Weierstrass function, recognised in Q(sqrt m, i), and then
\\ CHECKED EXACTLY by the identity f(R) delta0^2 = R'^2 f, which characterises the endomorphism with
\\ analytic representation delta0.  alpha is computed exactly by resultants.  The script prints alpha, the exact
\\ identities alpha = -(1-2lam)^{1+|D'|} W^{...} and the comparison with -2 sqrt|D'| G, G = G_2^{Gamma(2)}(tau', i)
\\ = -8 V(tau'/2) (prop:leggreen), V summed from its power series in lam.
\p 120
x; t;
setup(tau) = my(L=[1,tau], e1=ellwp(L,1/2), e2=ellwp(L,tau/2), e3=ellwp(L,(1+tau)/2)); [L, e1, e2, e3, (e3-e2)/(e1-e2)];
xz(S,z) = (ellwp(S[1],z)-S[3])/(S[2]-S[3]);
inlat(S,z) = my(tt=S[1][2], b=imag(z)/imag(tt), a=real(z)-b*real(tt)); abs(a-round(a))<1e-60 && abs(b-round(b))<1e-60;
fitR(S, d0, n) = {
  my(tau=S[1][2], ker=List(), B=1, zs, M, rhs, sol);
  for(a=0,n-1, for(b=0,n-1, my(z=(a+b*tau)/d0);
     if(inlat(S,z), next); if(#select(w->inlat(S,w-z), Vec(ker)), next); listput(ker, z)));
  foreach(ker, z, B *= ('x - xz(S,z)));
  zs = vector(n, k, 0.1234 + 0.0517*k + (0.31+0.073*k^2)*tau/7);
  M = matrix(n, n, s, k, xz(S,zs[s])^(k-1));
  rhs = vector(n, s, my(xs=xz(S,zs[s])); xz(S, d0*zs[s])*subst(B,'x,xs) - xs^n/d0^2)~;
  sol = matsolve(M, rhs);
  ['x^n/d0^2 + sum(k=1,n, sol[k]*'x^(k-1)), B];
}
recog(v, s, sq, ii) = {
  my(r = lindep([v, 1, s, I, I*s]), c);
  if(r[1]==0, error("lindep fail"));
  c = -[r[2], r[3], r[4], r[5]]/r[1];
  if(abs(c[1] + c[2]*s + c[3]*I + c[4]*I*s - v) > 1e-90, error("recognition failed"));
  c[1] + c[2]*sq + c[3]*ii + c[4]*ii*sq;
}
recpol(P, s, sq, ii) = sum(k=0, poldegree(P), recog(polcoeff(P,k), s, sq, ii)*'x^k);
\\ V(tau) for Leg32 from the power series of prop:leggreen, p0 = Catalan/2
Vleg32(lam, y, N=400) = {
  my(a=1/2, K=16, f0, E1, E2, E3, w, s='s);
  f0 = sum(n=0,N, prod(k=1,n,(k-1+a)*(k-a)/k^2)*s^n) + O(s^(N+1));
  E1 = -(2/K)*intformal(f0^2/(1-2*s)^2);
  w = 1/(s*(1-s)*f0^2);
  E2 = intformal(E1*w); E3 = intformal(E2*w);
  real(subst(truncate(E2),s,lam) + (subst(truncate(E3),s,lam) - Catalan/2)/(2*Pi*y));
}
run(tau, d0, n, m, Tpol, sqe, iie) = {
  my(S=setup(tau), AB, A, B, sq=Mod(sqe, Tpol), ii=Mod(iie, Tpol), s=sqrt(m), lam, f, R, R2, Rd, d, M, U, H, Hn, g, gn, gd, alpha, N, c3, Dp=4*n, d0e);
  AB = fitR(S, d0, n);
  A = recpol(AB[1], s, sq, ii); B = recpol(AB[2], s, sq, ii);
  lam = recog(S[5], s, sq, ii); d0e = recog(d0, s, sq, ii);
  f = 'x*('x-1)*('x-lam);
  R = A/B;
  if(numerator(subst(f,'x,R)*d0e^2 - deriv(R,'x)^2*f) != 0, error("exact d0 relation fails"));
  R2 = ('x^2-lam)^2/(4*f); Rd = subst(R2,'x,R); d = 2*d0e;
  if(numerator(subst(f,'x,Rd)*d^2 - deriv(Rd,'x)^2*f) != 0, error("exact d relation fails"));
  M = lam + lam*(lam-1)/(Rd - lam);                       \\ x(delta P + A_lam)
  U = deriv(Rd,'x)/d * (-lam*(lam-1)/(Rd-lam)^2);          \\ y(delta P + A_lam)/y(P)
  H = M + 'x - 1; Hn = numerator(H);
  if(poldegree(Hn) != Dp+1, error("intersection count"));
  g = -f*(1-ii*U)^2; gn = numerator(g); gd = denominator(g);
  alpha = polresultant(Hn, gn)/polresultant(Hn, gd) * pollead(Hn)^(poldegree(gd)-poldegree(gn));
  N = numerator(Rd - lam);
  c3 = pollead(N)^2 / polresultant(N, 'x*('x-1));
  [alpha/(lam-1)/lam*c3, lam, Dp];
}
emb(z, th) = subst(lift(z), t, th);
report(name, r, th, y) = {
  my(a=emb(r[1],th), l=emb(r[2],th), Dp=r[3], tot=log(abs(a)) - (1+Dp)*log(abs(1-2*l)), V=Vleg32(l, y));
  print(name, ": alpha = ", lift(r[1]));
  print("   log|alpha| - (1+|D'|) log|1-2 lam| = ", tot);
  print("   16 sqrt|D'| V(tau)                 = ", 16*sqrt(Dp)*V);
  print("   difference = ", tot - 16*sqrt(Dp)*V);
}
r1 = run(sqrt(-3), sqrt(-3), 3, 3, t^4-4*t^2+16, t-t^3/8, t^3/8);
report("z=-1/192  (tau'=i sqrt3, D'=-12)", r1, sqrt(3)+I, sqrt(3)/2);
r2 = run(1+2*I, 2*I, 4, 2, t^4-2*t^2+9, t-(t+t^3)/6, (t+t^3)/6);
report("z=1/576   (tau'=1+2i, D'=-16)", r2, sqrt(2)+I, 1);
r3 = run(sqrt(-7), sqrt(-7), 7, 7, t^4-12*t^2+64, t-(t^3-4*t)/16, (t^3-4*t)/16);
report("z=-1/4032 (tau'=i sqrt7, D'=-28)", r3, sqrt(7)+I, sqrt(7)/2);
\\ exact identities
{
  my(T, ii, s, lam, pred);
  T = t^4-4*t^2+16; ii = Mod(t^3/8,T); s = Mod(t,T)-ii; lam = (2-s)/4;
  print("-1/192 : alpha/((1-2lam)^13 (2-sqrt3)^4) = ", lift(r1[1]/((1-2*lam)^13*(2-s)^4)));
  T = t^4-2*t^2+9; ii = Mod((t+t^3)/6,T); s = Mod(t,T)-ii; lam = (4-3*s)/8;
  print("1/576  : alpha/((1-2lam)^17 3^-4)        = ", lift(r2[1]/((1-2*lam)^17/81)));
  T = t^4-12*t^2+64; ii = Mod((t^3-4*t)/16,T); s = Mod(t,T)-ii; lam = (8-3*s)/16;
  print("-1/4032: alpha/((1-2lam)^29 ((2-sqrt7)/(2+sqrt7))^8 (8+3sqrt7)^4) = ", lift(r3[1]/((1-2*lam)^29*((2-s)/(2+s))^8*(8+3*s)^4)));
}
quit

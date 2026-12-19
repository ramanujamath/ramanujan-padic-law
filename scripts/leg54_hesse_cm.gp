\\ leg54_hesse_cm.gp -- exact CM values of the Hesse-pencil higher Chow cycle for the nine Leg54 series
\\ (thm:leg54cycle).  For each z: the CM point tau_z (form [A,B,C]), the Hesse parameter t_z in F = Q(sqrt m),
\\ E = E_t: X^3+Y^3+tZ^3 = 3XYZ and E' = E_{1-t} in long Weierstrass form over K = F(sqrt -3), periods normalized
\\ by the hypergeometric periods (z_1 on Z+tau Z, z_2 on Z+3tau Z), the isogenies psi (analytic representation 3tau)
\\ and phi (representation 3) computed exactly over K (kernel recognized numerically, then checked exactly), a
\\ translation point T over a quadratic extension L of K, and the pairing of the cycle with the translated graphs,
\\ computed exactly by resultants (pairing2; pairing3 for odd degree).  With c_psi = 2A, c_phi = B one has sqrt|D| eta = c_psi h_psi + c_phi h_phi,
\\ beta_L = alpha_psi^c_psi alpha_phi^c_phi (corrections), beta = N_{L/K} beta_L, and the program checks EXACTLY
\\    beta * conj(beta) * W^(4e) = 1   (rational W),     beta * conj(beta) * (W/W')^(4e) = 1   (quadratic W),
\\ with e = rho_z (rational W) resp. rho_z/2 (quadratic W) of obs:legarch; numerically it also prints
\\ log|beta_L|/(-2 sqrt3 sqrt|D| G3) - 1 and X_inf - b_inf(W_tab) to 150 digits.
\p 150
x; y; xi; a;
default(parisizemax, 10000000000);
Pt(t) = 3*(1-'xi)^2 - 4*(1-'xi)^3 - 4*t*'xi^3;
longmodel(t) = my(P=Pt(t), a3=polcoeff(P,3,'xi), a2=polcoeff(P,2,'xi), a1=polcoeff(P,1,'xi), a0=polcoeff(P,0,'xi)); [[0,3*a2,0,9*a1*a3,27*a0*a3^2], a3];
uw(t, XX, YY) = my(a3=longmodel(t)[2], xi=XX/(3*a3), Yw=YY/(9*a3), S=2/(1+Yw-xi)); [1-Yw*S, xi*S];
\\ reduce tau to fundamental domain, return [taured, M] with M*tau = taured (M in SL2(Z))
redtau(tau) = {
  my(M=[1,0;0,1], n);
  for(it=1,1000,
    n = round(real(tau)); tau -= n; M = [1,-n;0,1]*M;
    if(abs(tau) < 1 - 1e-40, tau = -1/tau; M = [0,-1;1,0]*M, break));
  if(real(tau) < -0.5 + 1e-40, tau += 1; M = [1,1;0,1]*M);
  if(abs(abs(tau)-1) < 1e-40 && real(tau) < 0, tau = -1/tau; M = [0,-1;1,0]*M);
  [tau, M];
}
mob(M,z) = (M[1,1]*z+M[1,2])/(M[2,1]*z+M[2,2]);
\\ given numeric curve E (ellinit over C) and target tau, return [w1,w2] periods of dx/(2y) with w2/w1 = tau
normbasis(E, tau) = {
  my(om = E.omega, w1=om[1], w2=om[2], t0, A, B, G);
  if(imag(w2/w1)<0, w2=-w2);
  t0 = w2/w1; A = redtau(t0); B = redtau(tau);
  if(abs(A[1]-B[1]) > 1e-50, error("lattices differ: ", A[1], " vs ", B[1]));
  G = B[2]^-1 * A[2];   \\ G*t0 = tau
  [G[2,1]*w2+G[2,2]*w1, G[1,1]*w2+G[1,2]*w1];
}
\\ build exact setup for a CM point: m (F=Q(sqrt m)), Dz, tnum (numeric t), tau
\\ returns structure
mksetup(m, Dz, tex_fun, tau) = {
  my(pol, K, rts, a2r, a3r, s_m, s_3, emb, ok);
  pol = subst(polredbest(polcompositum(x^2-m, x^2+3)[1]), x, a);
  K = nfinit(pol);
  \\ choose embedding: root of pol with sqrt m -> + sqrt(m) and sqrt(-3) -> + I sqrt3
  my(Sm = nfroots(K, x^2-m), S3 = nfroots(K, x^2+3), R = polroots(pol), best=0);
  for(k=1,#R, if(imag(R[k])<=0, next);
     my(vm = subst(lift(Sm[1]),variable(pol),R[k]), v3 = subst(lift(S3[1]),variable(pol),R[k]));
     my(sm = Sm[1], s3=S3[1]);
     if(real(vm)<0, sm = -sm);
     if(imag(subst(lift(s3),variable(pol),R[k]))<0, s3 = -s3);
     best = [R[k], Mod(lift(sm),pol), Mod(lift(s3),pol)]; break);
  [K, best[1], best[2], best[3]];
}
ev(z, r) = if(type(z)=="t_POLMOD", subst(lift(z), variable(z.mod), r), if(type(z)=="t_POL" || type(z)=="t_RFRAC", z, z));
evpol(P, r) = my(v=variable(P)); sum(k=0,poldegree(P,v), subst(lift(polcoeff(P,k,v)), variable(r[2].mod), r[1])*v^k);
\\ recognize complex number v in K (basis powers of generator a, embedding root rt)
recK(v, K, rt) = {
  my(n=poldegree(K.pol), B=vector(n,k,rt^(k-1)), L, c);
  L = lindep(concat([v], B));
  if(L[1]==0, error("recK fail"));
  c = -vector(n,k,L[k+1])/L[1];
  my(val = sum(k=1,n,c[k]*B[k]));
  if(abs(val-v) > 10^(-100)*max(1,abs(v)), error("recK bad ", v, " ", abs(val-v)));
  Mod(sum(k=1,n,c[k]*variable(K.pol)^(k-1)), K.pol);
}
inlat(z, tau) = my(b=imag(z)/imag(tau), aa=real(z)-b*real(tau)); abs(aa-round(aa))<1e-60 && abs(b-round(b))<1e-60;
\\ isogeny E -> E' with analytic rep r (normalized coords: lattice Z+tau Z -> Z+tau2 Z), degree d
\\ returns [phx(x), phy(x,y)] rational functions over K giving phi(P) in E' long coordinates
mkisog(K, rt, Eex, Enum, B1, tau, Epex, Epnum, B2, tau2, r, d) = {
  my(ker=List(), kp=1, xs=List(), kerpol, I1, E1, map, u2, u, rr, c);
  for(aa=0,2*d, for(bb=0,2*d, my(z=(aa+bb*tau2)/r);
     if(inlat(z,tau), next); if(#select(w->inlat(w-z,tau), Vec(ker)), next); listput(ker,z)));
  if(#ker != d-1, error("kernel size ", #ker, " vs ", d-1));
  \\ x-coordinates, one per +- pair
  foreach(ker, z, my(P=ellztopoint(Enum, z*B1[1]), xv=P[1]);
     if(!#select(w->abs(w-xv)<1e-60, Vec(xs)), listput(xs, xv)));
  kerpol = prod(k=1,#xs, 'x - xs[k]);
  kerpol = sum(k=0,poldegree(kerpol), recK(polcoeff(kerpol,k), K, rt)*'x^k);
  I1 = ellisogeny(Eex, kerpol);
  E1 = ellinit(I1[1]); map = I1[2];
  \\ isomorphism E1 -> E': x1 = u^2 x' + rr, y1 = u^3 y'
  u2 = E1.c6*Epex.c4/(Epex.c6*E1.c4);
  my(us = nfroots(K, 'x^2 - lift(u2)));
  if(#us==0, error("u^2 not a square in K"));
  u = Mod(lift(us[1]), K.pol);
  rr = (u^2*Epex.b2 - E1.b2)/12;
  my(E1c = ellchangecurve(E1, [u, rr, 0, 0]));
  if(E1c.a1 != Epex.a1 || E1c.a2 != Epex.a2 || E1c.a4 != Epex.a4 || E1c.a6 != Epex.a6, error("iso mismatch"));
  my(phx = (map[1]/map[3]^2 - rr)/u^2, phy = map[2]/map[3]^3/u^3);
  \\ analytic rep check numerically
  my(z0 = 0.0123+0.0071*I, P=ellztopoint(Enum, z0*B1[1]), Q, zq, rep);
  Q = [subst(evpol(numerator(phx),[rt,Mod(a,K.pol)]),'x,P[1])/subst(evpol(denominator(phx),[rt,Mod(a,K.pol)]),'x,P[1]), 0];
  my(phyn = substvec(evpoly2(phy, K, rt), ['x,'y], [P[1],P[2]]));
  Q[2] = phyn;
  zq = ellpointtoz(Epnum, Q)/B2[1];
  my(bb = round(imag(zq)/imag(tau2))); zq -= bb*tau2; zq -= round(real(zq));
  rep = zq/z0;
  \\ zq may differ by lattice; z0 small so rep ~ r or -r
  if(abs(rep - r) < 1e-40, c=1, if(abs(rep + r) < 1e-40, c=-1, error("rep ", rep, " vs ", r)));
  if(c==-1, phy = -phy);
  [phx, phy];
}
\\ evaluate a rational function in x,y with polmod coeffs at embedding
evpoly2(f, K, rt) = {
  my(n=numerator(f), dd=denominator(f));
  substpol(lift(n), a, rt)/substpol(lift(dd), a, rt);
}
findpt(K, Eex, B, maxn=3) = {
  my(f = 'x^3 + Eex.a2*'x^2 + Eex.a4*'x + Eex.a6, res=List());
  forvec(v = vector(poldegree(K.pol), k, [-B,B]), my(xx = Mod(Pol(Vecrev(v), a), K.pol), yy2 = subst(f,'x,xx));
     if(yy2==0, next);
     my(r = nfroots(K, 'y^2 - lift(yy2)));
     if(#r, listput(res, [xx, Mod(lift(r[1]),K.pol)]); if(#res>=maxn, break)));
  Vec(res);
}

\\ pairs [A,B] = A + B*y over K(x), y^2 = f
padd(P,Q) = [P[1]+Q[1], P[2]+Q[2]];
psub(P,Q) = [P[1]-Q[1], P[2]-Q[2]];
pmul(P,Q,f) = [P[1]*Q[1] + P[2]*Q[2]*f, P[1]*Q[2] + P[2]*Q[1]];
pinv(P,f) = my(n = P[1]^2 - P[2]^2*f); [P[1]/n, -P[2]/n];
pdiv(P,Q,f) = pmul(P, pinv(Q,f), f);
pc(c) = [c, 0];
\\ u, w of a point given as pairs (X, Y) on the long model of E_t
uwpair(t, X, Y, f) = {
  my(a3 = longmodel(t)[2], xi = [X[1]/(3*a3), X[2]/(3*a3)], Yw = [Y[1]/(9*a3), Y[2]/(9*a3)], S);
  S = pdiv(pc(2), padd(pc(1), psub(Yw, xi)), f);
  [psub(pc(1), pmul(Yw, S, f)), pmul(xi, S, f)];
}
Vleg54(t, y, N=300) = {
  my(aa=1/3, K=27, f0, E1, E2, E3, w, s='s, p0);
  p0 = (zetahurwitz(2,1/3) - zetahurwitz(2,2/3))/18;
  f0 = sum(n=0,N, prod(k=1,n,(k-1+aa)*(k-aa)/k^2)*s^n) + O(s^(N+1));
  E1 = -(2/K)*intformal(f0^2/(1-2*s)^2);
  w = 1/(s*(1-s)*f0^2);
  E2 = intformal(E1*w); E3 = intformal(E2*w);
  real(subst(truncate(E2),s,t) + (subst(truncate(E3),s,t) - p0)/(2*Pi*y));
}
resq(Pl, F) = polresultant(Pl, numerator(F))/polresultant(Pl, denominator(F)) * pollead(Pl)^(poldegree(denominator(F))-poldegree(numerator(F)));

\\ fast exact pairing: triples [A0, A1, den] = (A0 + A1 y)/den, y^2 = f, all polynomials in x over a number field
tadd(P,Q) = if(P[3]==Q[3], [P[1]+Q[1], P[2]+Q[2], P[3]], [P[1]*Q[3]+Q[1]*P[3], P[2]*Q[3]+Q[2]*P[3], P[3]*Q[3]]);
tneg(P) = [-P[1], -P[2], P[3]];
tsub(P,Q) = tadd(P, tneg(Q));
tmul(P,Q,f) = [P[1]*Q[1] + P[2]*Q[2]*f, P[1]*Q[2] + P[2]*Q[1], P[3]*Q[3]];
tsc(c) = [c, 0, 1];
\\ strip spurious factors g from M while they divide it
stripf(M, gs) = {
  foreach(gs, c, if(poldegree(c) > 0, while(1, my(g = gcd(M, c)); if(poldegree(g) == 0, break); M = M/g)));
  M;
}
\\ norm from A = K[x]/(M) (M monic) to K of an element given as polynomial
nrm(M, g) = polresultant(M, lift(g));
pairing2(K, rt, tex, Eex, Epex, Rx, Ry, T, dexp) = {
  my(f = 'x^3 + Eex.a2*'x^2 + Eex.a4*'x + Eex.a6, xT = T[1], yT = T[2], a3E = longmodel(tex)[2], a3P = longmodel(1-tex)[2]);
  my(Nx = numerator(Rx), Dx = denominator(Rx), Ny = numerator(Ry), Dy = denominator(Ry), U = Nx - xT*Dx);
  my(X1 = [Nx, 0, Dx], Y1 = [0, Ny, Dy], lam, xQ, yQ, Y = [0, 1, 1], X = ['x, 0, 1], H, Mraw, M, kp);
  lam = tmul(tsub(Y1, tsc(yT)), [Dx, 0, U], f);
  xQ = tsub(tsub(tsub(tmul(lam, lam, f), tsc(Epex.a2)), X1), tsc(xT));
  yQ = tsub(tmul(lam, tsub(X1, xQ), f), Y1);
  H = tsub(tmul(tsc(3*a3E - 'x), yQ, f), tmul(tsub(tsc(3*a3P), xQ), Y, f));
  Mraw = H[1]^2 - H[2]^2*f;
  kp = Dx/gcd(Dx, Dx'); 
  M = stripf(Mraw, [kp, U/gcd(U,U'), f, Dy/gcd(Dy,Dy'), H[3]/gcd(H[3],H[3]')]);
  M = M/pollead(M);
  if(poldegree(M) != dexp, return([0, poldegree(M)]));
  \\ work in A = K[x]/(M)
  my(md = (p -> Mod(p, M)), H0 = md(H[1]), H1 = md(H[2]), yv, xv = md('x), xi, Yw, xQv, xiQ, G);
  yv = -H0/H1;
  if(H0^2 - H1^2*md(f) != 0, error("M check"));
  xQv = (md(xQ[1]) + md(xQ[2])*yv)/md(xQ[3]);
  xi = xv/(3*a3E); Yw = yv/(9*a3E); xiQ = xQv/(3*a3P);
  G = 2*(xi - xiQ)/((1 - xi + Yw)*(1 - xiQ));
  my(Gprod = nrm(M, G));
  \\ c1: points (F_zeta, psi F_zeta + T)
  my(om = Mod(lift(nfroots(K, 'x^2+'x+1)[1]), K.pol), c1 = 1);
  foreach([om, om^2], zt,
    my(Fz = [0, 9*a3E*(1+zt)/(1-zt)]);
    if(!ellisoncurve(Eex, Fz), error("F_zeta not on E"));
    my(P1 = if(subst(Dx,'x,Fz[1])==0, [0], [subst(Rx,'x,Fz[1]), Fz[2]*subst(Ry,'x,Fz[1])]), Q = elladd(Epex, P1, T), uq = uw(1-tex, Q[1], Q[2]));
    c1 *= (1+uq[1]+uq[2])/(1+zt^2*uq[1]+zt*uq[2]));
  \\ c2: points (P_j, psi P_j + T), P_j: x roots of cpol, y = 3x - 9 a3E
  my(cpol = subst((1-'xi)^3 + tex*'xi^3, 'xi, 'x/(3*a3E)) * (3*a3E)^3, mc, xp, yp, X1p, Y1p, lp, xq, yq, uq, wq, c2);
  cpol = cpol/pollead(cpol);
  my(gk = gcd(cpol, Dx), c2k = 1);
  if(poldegree(gk) > 0, my(uT = uw(1-tex, xT, yT)); c2k = (1 + uT[1] + uT[2])^(-poldegree(gk)); cpol = cpol/gk; cpol = cpol/pollead(cpol));
  mc = (p -> Mod(p, cpol));
  xp = mc('x); yp = 3*xp - 9*a3E;
  X1p = mc(Nx)/mc(Dx); Y1p = yp*mc(Ny)/mc(Dy);
  lp = (Y1p - yT)/(X1p - xT); xq = lp^2 - Epex.a2 - X1p - xT; yq = lp*(X1p - xq) - Y1p;
  my(xiq = xq/(3*a3P), Ywq = yq/(9*a3P), Sq = 2/(1+Ywq-xiq)); uq = 1 - Ywq*Sq; wq = xiq*Sq;
  c2 = c2k/nrm(cpol, 1 + uq + wq);
  \\ c3: points S with psi S = -T: x roots of U, y = -yT/Ry(x)
  my(Us = U/pollead(U), mu = (p -> Mod(p, Us)), xs = mu('x), ys = -yT*mu(Dy)/mu(Ny), xis = xs/(3*a3E), Yws = ys/(9*a3E), ws = 2*xis/(1-xis+Yws), c3);
  if(poldegree(Us) != poldegree(Rx) && poldegree(gcd(Us, Us')) > 0, error("U not squarefree"));
  c3 = 1/nrm(Us, tex*ws^3);
  [Gprod*c1*c2*c3, poldegree(M)];
}

\\ leaner exact pairing for odd-degree cyclic isogenies: R_x = N_x/k^2, R_y = N_y/k^3 (Velu), no generic denominators
pairing3(K, rt, tex, Eex, Epex, Rx, Ry, T, dexp) = {
  my(f = 'x^3 + Eex.a2*'x^2 + Eex.a4*'x + Eex.a6, xT = T[1], yT = T[2], a3E = longmodel(tex)[2], a3P = longmodel(1-tex)[2]);
  my(Nx = numerator(Rx), Dx = denominator(Rx), Ny = numerator(Ry), Dy = denominator(Ry), k, U, Xn, Yn, Hn, Mraw, M, c);
  k = Dy/Dx; if(denominator(k) != 1 || k^2*pollead(Dx)/pollead(k)^2 != Dx*pollead(k)^0 && 0, error("shape"));
  \\ normalize so that Dx = k^2, Dy = k^3 exactly (move constants into numerators)
  c = pollead(k); k = k/c; Nx = Nx*(k^2/Dx); Ny = Ny*(k^3/Dy);
  if(denominator(Nx) != 1 || denominator(Ny) != 1, error("denominators not k^2, k^3"));
  Nx = numerator(Nx); Ny = numerator(Ny);
  U = Nx - xT*k^2;
  \\ x(Q) = (X0 + X1 y)/(k^2 U^2)
  my(X0 = f*Ny^2 + yT^2*k^6 - (Epex.a2 + xT)*k^2*U^2 - Nx*U^2, X1 = -2*yT*k^3*Ny);
  \\ y(Q) = (Y0 + Y1 y)/(k^3 U^3), Y = (y Ny - yT k^3)(Nx U^2 - X) - y Ny U^3
  my(A0 = Nx*U^2 - X0, A1 = -X1, Y0, Y1);
  Y0 = -yT*k^3*A0 + Ny*A1*f;
  Y1 = Ny*A0 - yT*k^3*A1 - Ny*U^3;
  \\ H = (3a3 - x) y(Q) - (3a3' - x(Q)) y, times k^3 U^3
  my(B0 = 3*a3P*k^2*U^2 - X0, B1 = -X1, H0, H1);
  H0 = (3*a3E - 'x)*Y0 - k*U*B1*f;
  H1 = (3*a3E - 'x)*Y1 - k*U*B0;
  Mraw = H0^2 - H1^2*f;
  M = stripf(Mraw, [k, U/gcd(U,U'), f]);
  M = M/pollead(M);
  if(poldegree(M) != dexp, return([0, poldegree(M)]));
  my(md = (p -> Mod(p, M)), h0 = md(H0), h1 = md(H1), yv, xv = md('x), xi, Yw, xQv, xiQ, G);
  if(h0^2 - h1^2*md(f) != 0, error("M check"));
  yv = -h0/h1;
  xQv = (md(X0) + md(X1)*yv)/(md(k)^2*md(U)^2);
  xi = xv/(3*a3E); Yw = yv/(9*a3E); xiQ = xQv/(3*a3P);
  G = 2*(xi - xiQ)/((1 - xi + Yw)*(1 - xiQ));
  my(Gprod = nrm(M, G));
  \\ the correction terms exactly as in pairing2
  my(om = Mod(lift(nfroots(K, 'x^2+'x+1)[1]), K.pol), c1 = 1);
  foreach([om, om^2], zt,
    my(Fz = [0, 9*a3E*(1+zt)/(1-zt)]);
    if(!ellisoncurve(Eex, Fz), error("F_zeta not on E"));
    my(P1 = if(subst(Dx,'x,Fz[1])==0, [0], [subst(Rx,'x,Fz[1]), Fz[2]*subst(Ry,'x,Fz[1])]), Q = elladd(Epex, P1, T), uq = uw(1-tex, Q[1], Q[2]));
    c1 *= (1+uq[1]+uq[2])/(1+zt^2*uq[1]+zt*uq[2]));
  my(cpol = subst((1-'xi)^3 + tex*'xi^3, 'xi, 'x/(3*a3E)) * (3*a3E)^3, mc, xp, yp, X1p, Y1p, lp, xq, yq, uq, wq, c2);
  cpol = cpol/pollead(cpol);
  my(gk = gcd(cpol, Dx), c2k = 1);
  if(poldegree(gk) > 0, my(uT = uw(1-tex, xT, yT)); c2k = (1 + uT[1] + uT[2])^(-poldegree(gk)); cpol = cpol/gk; cpol = cpol/pollead(cpol));
  mc = (p -> Mod(p, cpol));
  xp = mc('x); yp = 3*xp - 9*a3E;
  X1p = mc(numerator(Rx))/mc(Dx); Y1p = yp*mc(numerator(Ry))/mc(Dy);
  lp = (Y1p - yT)/(X1p - xT); xq = lp^2 - Epex.a2 - X1p - xT; yq = lp*(X1p - xq) - Y1p;
  my(xiq = xq/(3*a3P), Ywq = yq/(9*a3P), Sq = 2/(1+Ywq-xiq)); uq = 1 - Ywq*Sq; wq = xiq*Sq;
  c2 = c2k/nrm(cpol, 1 + uq + wq);
  my(Us = U/pollead(U), mu = (p -> Mod(p, Us)), xs = mu('x), ys = -yT*mu(k)^3/mu(Ny), xis = xs/(3*a3E), Yws = ys/(9*a3E), ws = 2*xis/(1-xis+Yws), c3);
  if(poldegree(gcd(Us, Us')) > 0, error("U not squarefree"));
  c3 = 1/nrm(Us, tex*ws^3);
  [Gprod*c1*c2*c3, poldegree(M)];
}

XT0 = 1;
\\ use the lean version where R_x, R_y have Velu shape (odd degree), else the generic one
pairingX(K, rt, tex, Eex, Epex, Rx, Ry, T, dexp) = {
  my(Dx = denominator(Rx), Dy = denominator(Ry), k = Dy/Dx);
  if(type(k) == "t_POL" && poldegree(Dx) == 2*poldegree(k) && numerator(Dx/k^2) == Dx/k^2 && poldegree(Dx/k^2) == 0 && poldegree(Dy/k^3) == 0,
     pairing3(K, rt, tex, Eex, Epex, Rx, Ry, T, dexp), pairing2(K, rt, tex, Eex, Epex, Rx, Ry, T, dexp));
}
\\ general CM computation for Leg54
Fh(s) = hypergeom([1/3,2/3],[1],s);
cfac(t0) = {my(E=ellinit(longmodel(t0)[1]), z=0.1234+0.0567*I, h=1e-40, P=ellztopoint(E,z), P1=ellztopoint(E,z+h), P2=ellztopoint(E,z-h), du, uw0);
  uw0 = uw(t0,P[1],P[2]); du = (uw(t0,P1[1],P1[2])[1]-uw(t0,P2[1],P2[2])[1])/(2*h); (3*t0*uw0[2]^2-3*uw0[1])/du};
\\ canonical periods: B1[1] = -(2 pi i/3) c(t) F(t), B2[1] = (2 pi i/(9 tau)) c(1-t) F(1-t)
orientB(B1, B2, t0, tau) = {
  my(s1 = B1[1]/(-(2*Pi*I/3)*cfac(t0)*Fh(t0)), s2 = B2[1]/((2*Pi*I/(9*tau))*cfac(1-t0)*Fh(1-t0)));
  if(abs(abs(s1)-1)>1e-60 || abs(abs(s2)-1)>1e-60, error("orient ", s1, " ", s2));
  \\ s1, s2 are units of the CM orders (roots of unity); divide them out
  my(u1 = bestappr(s1*1.0, 10^6), n1 = 0, n2 = 0);
  for(k=1,6, if(abs(s1^k-1)<1e-60, n1=k; break)); for(k=1,6, if(abs(s2^k-1)<1e-60, n2=k; break));
  if(!n1 || !n2, error("orient not a root of unity ", s1, " ", s2));
  my(e1 = exp(2*Pi*I*round(arg(s1)*6/(2*Pi))/6), e2 = exp(2*Pi*I*round(arg(s2)*6/(2*Pi))/6));
  if(abs(e1-s1)>1e-60 || abs(e2-s2)>1e-60, error("orient units"));
  B1 = B1/e1; B2 = B2/e2;
  [B1, B2, n1, n2];
}
\\ quadratic extension L = K(sqrt(f(x0))) for a translation point T of infinite order
mkext(K, rt, Epex) = {
  my(f = 'x^3 + Epex.a2*'x^2 + Epex.a4*'x + Epex.a6, best = 0, bsz = oo);
  \\ choose x0 (T = (x0, sqrt f(x0)) of infinite order) giving the smallest reduced absolute equation of L
  foreach(concat(vector(17,n,n-9), vector(8,n,(2*n-9)/2)), x0,
    my(d = subst(f,'x,x0));
    if(d == 0 || #nfroots(K, 'x^2 - lift(d)), next);
    my(rnf = rnfinit(K, 'x^2 - lift(d)), pr = iferr(alarm(5, polredabs(rnf.polabs, 1)), E, 0));
    if(type(pr) != "t_VEC", next);
    my(sz = vecmax(apply(c -> abs(c), Vec(pr[1]))));
    if(sz < bsz, bsz = sz; best = [x0, d, rnf, pr]));
  my(x0 = best[1], d = best[2], rnf = best[3], pr = best[4][1], mo = best[4][2], back, polL, aK, L, R, rL = 0, sq);
  polL = subst(pr, 'x, a);
  my(toNew = (e -> Mod(subst(subst(lift(e), 'x, 'X), 'X, subst(lift(mo), 'x, a)), polL)));
  aK = lift(toNew(rnfeltreltoabs(rnf, Mod(a, K.pol))));
  sq = toNew(rnfeltreltoabs(rnf, 'x));
  back = modreverse(mo);
  L = nfinit(polL);
  R = polroots(polL);
  for(j=1,#R, if(abs(subst(aK, a, R[j]) - rt) < 1e-60, rL = R[j]; break));
  if(rL==0, error("no lift of embedding"));
  my(mp = (z -> mapel(z, K, aK, polL)));
  if(sq^2 != mp(d), error("sqrt"));
  [L, rL, aK, polL, rnf, [x0, sq], d, back];
}
mapel(z, K, aK, polL) = {
  my(tz = type(z));
  if(tz=="t_POLMOD", return(Mod(subst(lift(z), a, aK), polL)));
  if(tz=="t_POL", return(Pol(apply(c->mapel(c,K,aK,polL), Vec(z)), variable(z))));
  if(tz=="t_RFRAC", return(mapel(numerator(z),K,aK,polL)/mapel(denominator(z),K,aK,polL)));
  if(tz=="t_VEC", return(apply(c->mapel(c,K,aK,polL), z)));
  z;
}

\\ case = [name, z, B, m, form [A,Bq,C], Wdata]
runcase(cs) = {
  my(name=cs[1], z=cs[2], Bc=cs[3], m=cs[4], fm=cs[5], Wd=cs[6], S, K, rt, sm, s3, A, Bq, Cq, disc, tex, t0, tau, D, Eex, Epex, Enum, Epnum, B1, B2, T, res, logb, kz, G3, Ps);
  A = 4*27*z - 1; Bq = 1 - 4*27*z; Cq = 27*z;
  disc = Bq^2 - 4*A*Cq;   \\ = k^2 m
  m = core(numerator(disc)*denominator(disc));
  S = mksetup(m, 0, 0, 0); K=S[1]; rt=S[2]; sm=S[3]; s3=S[4];
  my(kk = sqrtint(disc/m*denominator(disc/m)^2)/denominator(disc/m)); if(kk^2*m != disc, error("disc"));
  tex = (-Bq + kk*sm)/(2*A); t0 = ev(tex, rt);
  if(abs(t0) > 0.2, tex = (-Bq - kk*sm)/(2*A); t0 = ev(tex, rt));
  D = fm[2]^2 - 4*fm[1]*fm[3]; tau = (-fm[2] + I*sqrt(-D))/(2*fm[1]);
  Eex = ellinit(longmodel(tex)[1]); Epex = ellinit(longmodel(1-tex)[1]);
  Enum = ellinit(longmodel(t0)[1]); Epnum = ellinit(longmodel(1-t0)[1]);
  B1 = normbasis(Enum, tau); B2 = normbasis(Epnum, 3*tau);
  my(OB = orientB(B1, B2, t0, tau)); B1 = OB[1]; B2 = OB[2]; print("   period normalization: orders of the units divided out ", OB[3], " ", OB[4]);
  my(dpsi = round(abs(3*tau)^2/3), Ps = mkisog(K, rt, Eex, Enum, B1, tau, Epex, Epnum, B2, 3*tau, 3*tau, dpsi), fp = 'x^3 + Epex.a2*'x^2 + Epex.a4*'x + Epex.a6, fE = 'x^3 + Eex.a2*'x^2 + Eex.a4*'x + Eex.a6);
  my(Rx = Ps[1], Ry = subst(Ps[2],'y,1)); if(Ps[2] != 'y*Ry, error("phy"));
  if(numerator(subst(fp,'x,Rx) - Ry^2*fE) != 0, error("psi not E->E'"));
  my(Rx2 = 0, Ry2 = 0);
  if(fm[2]!=0, my(Ph = mkisog(K, rt, Eex, Enum, B1, tau, Epex, Epnum, B2, 3*tau, 3, 3)); Rx2 = Ph[1]; Ry2 = subst(Ph[2],'y,1);
     if(numerator(subst(fp,'x,Rx2) - Ry2^2*fE) != 0, error("phi not E->E'")));
  \\ translation point: a K-point giving proper intersections, else a point over a quadratic extension
  my(Tc = select(P -> ellmul(Epex, P, 3) != [0], concat([findpt(K, Epex, 1, 40), findpt(K, Epex, 2, 40)])), rr2keep = 0, r1 = 0, Xt = 0, L = K, rL = rt, mp = (z -> z), texL = tex, EexL = Eex, EpexL = Epex, apsi, logb);
  foreach(Tc, TT, my(rr = iferr(pairingX(K, rt, tex, Eex, Epex, Rx, Ry, TT, 3+3*dpsi), E, 0));
     if(rr != 0 && rr[2] == 3+3*dpsi && rr[1] != 0, my(rr2 = 1);
        if(fm[2]!=0, rr2 = iferr(pairingX(K, rt, tex, Eex, Epex, Rx2, Ry2, TT, 12), E, 0); if(rr2 == 0 || rr2[2] != 12 || rr2[1]==0, next));
        T = TT; r1 = rr; rr2keep = rr2; break));
  if(r1 == 0,
     Xt = mkext(K, rt, Epex); L = Xt[1]; rL = Xt[2]; mp = (z -> mapel(z, K, Xt[3], Xt[4]));
     T = [mp(Xt[6][1]), Xt[6][2]]; EexL = ellinit(mp(vector(5,j,Eex[j]))); EpexL = ellinit(mp(vector(5,j,Epex[j]))); texL = mp(tex);
     r1 = pairingX(L, rL, texL, EexL, EpexL, mp(Rx), mp(Ry), T, 3+3*dpsi));
  print("   T over ", if(Xt==0, "K", "K(sqrt)"), ": ", if(Xt==0, lift(T), Xt[6][1]));
  apsi = r1[1];
  if(r1[2] != 3+3*dpsi, print("  WARNING intersection count ", r1[2], " vs ", 3+3*dpsi));
  my(ex = (1-2*texL)/texL^2, ex2 = (1-2*texL)/(texL*(1-texL)), beta);
  \\ sqrt|D| eta = c_psi [psi] + c_phi [phi] with c_psi = 2A, c_phi = B (from c_psi*3tau + c_phi*3 = 3i sqrt|D|)
  my(cps = 2*fm[1], cph = fm[2], aphi = 1);
  if(cph != 0, my(r2 = if(Xt==0 && rr2keep != 0, rr2keep, pairingX(L, rL, texL, EexL, EpexL, mp(Rx2), mp(Ry2), T, 12)));
     if(r2[2] != 12, print("  WARNING phi count ", r2[2])); aphi = r2[1]);
  beta = apsi^cps * aphi^cph * ex^(-(cps+cph)) * ex2^(-(cps*dpsi + 3*cph));
  logb = log(abs(ev(beta, rL)));
  if(Xt != 0, my(betaL = beta); beta = rnfeltnorm(Xt[5], rnfeltabstorel(Xt[5], Mod(subst(lift(betaL), a, lift(Xt[8])), Xt[5].polabs))); beta = Mod(lift(beta), K.pol);
  print("   norm check: ", precision(log(abs(ev(beta,rt)))/(2*logb)-1, 5)));
  G3 = -13.5*Vleg54(t0, imag(tau));
  kz = 2*729*Bc*z/(1-108*z);
  print(name, ": t = ", lift(tex), "  D = ", D, "  deg psi = ", dpsi);
  print("   log|beta| / (-2 sqrt3 sqrt|D| G3) - 1 = ", precision(-logb/(2*sqrt(3)*sqrt(-D)*G3) - 1, 5));
  \\ table: X_inf = -(2k/27) G3 should be b_inf(W)
  my(bW);
  if(Wd[1]=="r", bW = sum(k=1,#Wd[2], Wd[2][k][2]*log(Wd[2][k][1])),
     bW = sum(k=1,#Wd[3], my(u=Wd[3][k][1][1], v=Wd[3][k][1][2]); Wd[3][k][2]*log(abs((u+v*sqrt(Wd[2]))/(u-v*sqrt(Wd[2]))))/(2*sqrt(Wd[2]))));
  print("   X_inf - b_inf(W_tab) = ", precision(-(2*kz/27)*G3 - bW, 5));
  \\ exponent e with |beta| = |W/W'|^e (quadratic) or |W|^e (rational)
  my(e);
  if(Wd[1]=="r", e = -27*sqrt(-3*D)/kz, e = -27*sqrt(-3*D)/(2*kz*sqrt(Wd[2])));
  e = bestappr(e, 10^6); print("   e = ", e);
  if(Xt != 0, e = 2*e);  \\ beta replaced by its norm to K
  \\ exact check: beta * sigma(beta) = Wq^(2e) where sigma = complex conjugation
  my(au = conjaut(K, rt), bb = beta*Mod(subst(lift(beta), a, au), K.pol), base=List(), ex=List(), d, lhs, rhs);
  if(Wd[1]=="r", for(k=1,#Wd[2], listput(base, Wd[2][k][1]); listput(ex, 2*e*Wd[2][k][2])),
     for(k=1,#Wd[3], my(u=Wd[3][k][1][1], v=Wd[3][k][1][2]); listput(base, (u+v*sm)/(u-v*sm)); listput(ex, 2*e*Wd[3][k][2])));
  d = lcm(vector(#ex, k, denominator(ex[k])));
  lhs = bb^d; rhs = prod(k=1,#ex, base[k]^(ex[k]*d));
  print("   exact: (beta*conj(beta))^", d, " * target^", d, " = ", lift(lhs*rhs));
  [name, beta, bb, e];
}
\\ complex conjugation as automorphism of K for embedding rt
conjaut(K, rt) = {
  my(auts = nfgaloisconj(K));
  for(k=1,#auts, my(v = subst(auts[k], variable(K.pol), rt)); if(abs(v - conj(rt)) < 1e-50, return(auts[k])));
  error("no conj");
}

{cases = [
 ["-1/1350", -1/1350, 81, 0, [3,0,4], ["r", [[2,3],[5,3/2]]]],
 ["-1/108", -1/108, 3, 0, [3,0,2], ["q", 2, [[[1,1],3]]]],
 ["1/300", 1/300, 32, 0, [1,-1,1], ["r", [[2,6],[5,-12]]]],
 ["-1/3267", -1/3267, 15, 0, [3,0,5], ["q", 5, [[[4,1],-36/25],[[1/2,1/2],84/25]]]],
 ["1/8748", 1/8748, 160, 0, [3,-3,7], ["r", [[2,-2/5],[3,-4/5]]]],
 ["1/1836", 1/1836, 96, 0, [3,-3,5], ["q", 17, [[[3/2,1/2],36],[[4,1],-24]]]],
 ["1/110700", 1/110700, 6144, 0, [3,-3,11], ["q", 41, [[[7/2,1/2],36],[[6,1],-72],[[32,5],12]]]],
 ["1/326700", 1/326700, 18144, 0, [3,-3,13], ["r", [[2,30/7],[5,12/7],[11,-24/7]]]],
 ["1/27000108", 1/27000108, 1500000, 0, [3,-3,23], ["q", 89, [[[9/2,1/2],108],[[6,1],-72],[[500,53],-24]]]]];}
{
foreach(cases, cs, my(t1=getabstime()); iferr(runcase(cs), E, print(cs[1], " ERROR ", E)); print("   time ", (getabstime()-t1)/1000., " s"));
}

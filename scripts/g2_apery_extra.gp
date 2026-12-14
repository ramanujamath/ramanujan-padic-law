\\ (G2) at split primes for the 13 series that were outside Beukers' families:
\\  - the 11 series of the C-family (17,6,72), via the new pull-back from Apery,
\\      F_C(-w/(1-34w+w^2)) = sqrt(1-34w+w^2) F_Apery(w)   (scripts/prove_pullbacks.py),
\\  - the two (10,3,9) series z = -1/12, 1/54, via Apery with x = w/(1+w)^2.
\\ For each series: w0 (root of s w = z Q(w) nearest 0), A'(w0), B'(w0);
\\ the CM point alpha with t(alpha) = w0, t = (eta(tau)eta(6tau)/(eta(2tau)eta(3tau)))^12 (Newton in tau, so w0 may lie
\\ outside the disc of convergence of Apery's series); Theta = (eta(2tau)eta(3tau))^7/(eta(tau)eta(6tau))^5;
\\ Beukers' delta(alpha) compared with -A'/B'; then at every prime 7 <= p < PMAX split in Q(alpha) and in Q(w0) with
\\ A'B'(w0) a unit: T_p = sum_{n<p} (A'+B'n) a_n w0^n == eps p A' (mod p^3) in each embedding, and which of
\\ Beukers' Theorems 1.22 (eps = +1) / 1.24 (eps = -1) applies at alpha.
\\ Usage: gp -q scripts/g2_apery_extra.gp < /dev/null   (writes data/anomalous/g2/apery_extra.txt)
default(realprecision, 100);
PMAX = 400; N = 6;
et(t) = eta(t, 1);
tA(t) = (et(t)*et(6*t)/(et(2*t)*et(3*t)))^12;
ThA(t) = (et(2*t)*et(3*t))^7/(et(t)*et(6*t))^5;
dtau(f, t) = my(h = 1e-30*I); (f(t+h)-f(t-h))/(2*h);
apery(n0) = {my(g=vector(n0+1)); g[1]=1; g[2]=5; for(n=1,n0-1, g[n+2]=((2*n+1)*(17*n^2+17*n+5)*g[n+1]-n^3*g[n])/(n+1)^3); g};
g = apery(PMAX+2);
\\ sanity: the eta quotients are Apery's t and Theta
{my(t0 = 0.9*I + 0.05, ww = tA(t0)); print("check Theta = F(t): ", abs(ThA(t0) - sum(n=0,400,g[n+1]*ww^n)));}
findalpha(w0) = {my(best = log(w0+0.*I)/(2*Pi*I), bv, t, it); if(imag(best) > 3, best = real(best)+3*I); bv = abs(tA(best)-w0);
  for(i=-40,40, for(j=1,60, t = i/80 + j*I/40; my(v = abs(tA(t)-w0)); if(v < bv, bv = v; best = t)));
  t = best; for(it=1,200, my(f = tA(t)-w0); if(abs(f) < 1e-90, break); t -= f/dtau(tA, t)); t};
{FAM = [
 ["(17,6,72)<-Apery", 1-34*w+w^2, -1, [[1/81,4,35],[1/144,1,7],[1/432,8,55],[1/2736,8,65],[1/24336,107,1085],[1/1123632,25808,359605],[-1/64,3,10],[-1/288,1,5],[-1/864,11,70],[-1/10368,241,2210],[-1/39168,73,770]]],
 ["(10,3,9)<-Apery", (1+w)^2, 1, [[-1/12,3,8],[1/54,1,5]]]];}
out = "data/anomalous/g2/apery_extra.txt";
write(out, "# family | z | A+Bn | w0 | |delta+A'/B'| | alpha | split primes tested/passed | signs | primes of 1.22 / 1.24 / neither | sign matches theorem");
{
for(fi=1,#FAM, my(F=FAM[fi], name=F[1], Q=F[2], s=F[3]);
  for(si=1,#F[4], my(z=F[4][si][1], A=F[4][si][2], B=F[4][si][3], pol=s*w-z*Q, pf=factor(pol)[,1], rts, w0r, P1, w0,
       dlogx, Ap, Bp, al, dB, dl, ad, ntest=0, npass=0, np=[0,0,0], nm=[0,0], signs=[0,0,0]);
    rts = polroots(pol); w0r = if(abs(rts[1]) < abs(rts[2]), rts[1], rts[2]); w0r = real(w0r);
    P1 = pf[1]; for(i=1,#pf, if(abs(subst(pf[i],w,w0r)) < 1e-30, P1 = pf[i]));
    w0 = if(poldegree(P1)==1, -polcoef(P1,0)/polcoef(P1,1), Mod(w, P1));
    dlogx = 1 - w*deriv(Q,w)/Q;
    Ap = A + B*(w*deriv(Q,w)/(2*Q))/dlogx; Bp = B/dlogx;
    al = findalpha(w0r);
    my(Th = ThA(al), Thp = dtau(ThA, al), tp = dtau(tA, al));
    dB = (w0r/tp)*(2/(al-conj(al)) + Thp/Th);
    dl = subst(-Ap/Bp, w, w0r);
    ad = algdep(al, 2); if(polcoef(ad,2) < 0, ad = -ad);
    my(DK = coredisc(poldisc(ad)), m = if(type(w0)=="t_POLMOD", poldisc(P1), 1), Dk = if(m==1, 1, coredisc(m)));
    forprime(p=7, PMAX, if(denominator(z)%p==0 || (A*B*N)%p==0, next);
      if(kronecker(DK,p)!=1 || (Dk!=1 && kronecker(Dk,p)!=1), next);
      my(nrm = norm(subst(Bp,w,w0))*norm(subst(Ap,w,w0))); if(valuation(numerator(nrm),p)>0 || valuation(denominator(nrm),p)>0, next);
      my(a=polcoef(ad,2), b=polcoef(ad,1), c0=polcoef(ad,0), L=lcm(a,N), f1=0, f2=0);
      for(k=1, sqrtint(4*p)+2, my(c=L*k); for(d=-2*p, 2*p, if(gcd(c,d)!=1, next); if(c^2*c0/a - c*d*b/a + d^2 == p, f1=1; break(2))));
      for(c=1, 4*p, if((N*c*c0) % a || (c*b) % a, next); for(d=-2*p, 2*p, if(gcd(c,d*N)!=1, next); if(N*(c^2*c0/a - c*d*b/a + d^2) == p, f2=1; break(2))));
      np[if(f1,1,if(f2,2,3))]++;
      my(embs = if(type(w0)=="t_POLMOD", polrootspadic(P1, p, 4), [w0+O(p^4)]));
      for(j=1,#embs, my(wp=embs[j], T=0, a1, b1, wpk=1, e=0);
        if(valuation(wp,p)<0, next);
        a1 = subst(lift(Ap), w, wp); b1 = subst(lift(Bp), w, wp);
        for(n=0,p-1, T += (a1+n*b1)*g[n+1]*wpk; wpk *= wp);
        ntest++;
        if(valuation(T-p*a1,p)>=3, e=1, if(valuation(T+p*a1,p)>=3, e=-1));
        if(e!=0, npass++); signs[if(e==1,1,if(e==-1,2,3))]++;
        nm[1]++; if((e==1 && f1 && !f2) || (e==-1 && f2 && !f1) || (e!=0 && f1 && f2), nm[2]++)));
    my(line = Str(name, " | ", z, " | ", A, "+", B, "n | ", w0, " | ", abs(dB-dl)*1., " | ", ad, " | ", ntest, "/", npass,
       " | +", signs[1], " -", signs[2], " 0:", signs[3], " | ", np[1], "/", np[2], "/", np[3], " | ", nm[2], "/", nm[1]));
    write(out, line); print(line)))
}

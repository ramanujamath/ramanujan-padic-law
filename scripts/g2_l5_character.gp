\\ The L5 sign in (G2) at split primes (prop:G2split): Beukers' family (eta) has Theta on Gamma_0(5)
\\ with the character (./5), so Theorem 1.22 of arXiv:2403.03301 holds there with the extra factor (d/5).
\\  (1) Theta(q) = y0(w(q)) for (11,5,125,0) equals eta(tau)^5/eta(5 tau), with q_mod = -q (Beukers' M = -1),
\\      and t = -(eta(5tau)/eta(tau))^6;
\\  (2) Theta(g tau) = (d/5) (c tau + d)^2 Theta(tau) and t(g tau) = t(tau) for g in Gamma_0(5), at a sample tau;
\\      Theta(-1/(5 tau)) is not a multiple of tau^2 Theta(tau), and t(-1/(5tau)) t(tau) = 1/125;
\\  (3) for the four L5 series and every prime 7 <= p < PMAX split in Q(alpha) and Q(w0), with A'B'(w0) a unit,
\\      the observed sign eps in T_p == eps p A'(w0) (mod p^3) equals (d/5) for every representation
\\      p = |c alpha + d|^2 with 5 | c, gcd(c,d) = 1 of Theorem 1.22.
\\ Usage: gp -q scripts/g2_l5_character.gp < /dev/null
default(realprecision, 80); NT = 60; PMAX = 400;
azseq(ABCD, n0) = {my(A=ABCD[1],B=ABCD[2],C=ABCD[3],D=ABCD[4],g=vector(n0+1)); g[1]=1; g[2]=B;
  for(n=1,n0-1, g[n+2]=((2*n+1)*(A*n^2+A*n+B)*g[n+1]-n*(C*n^2+D)*g[n])/(n+1)^3); g};
mirror(ABCD) = {my(A=ABCD[1],B=ABCD[2],C=ABCD[3],D=ABCD[4],c=vector(NT+1),y0,y1,P,R);
  P = (m -> (2*m+1)*(A*m^2+A*m+B)); R = (m -> m*(C*m^2+D));
  c[1]=1+O(e^2); c[2]=P(e)*c[1]/(1+e)^3;
  for(k=1,NT-1, my(m=k+e); c[k+2]=(P(m)*c[k+1]-R(m)*c[k])/(m+1)^3);
  y0=sum(k=0,NT,polcoef(c[k+1],0,e)*x^k)+O(x^(NT+1)); y1=sum(k=0,NT,polcoef(c[k+1],1,e)*x^k)+O(x^(NT+1));
  [x*exp(y1/y0), y0]};
G = [11,5,125,0];
\\ (1)
[qw, y0] = mirror(G); wq = serreverse(qw); Th = subst(y0, x, wq);
E(m) = prod(n=1, NT\m + 1, 1 - x^(m*n)) + O(x^(NT+1));

ThEta = subst(E(1)^5/E(5), x, -x);  tEta = -subst(x*(E(5)/E(1))^6, x, -x);
print("(1) Theta = eta^5/eta_5 at -q: ", valuation(Th - ThEta, x) >= NT, ";  t = -(eta_5/eta_1)^6 at -q equals w: ", valuation(wq - tEta, x) >= NT);
\\ (2)
Thf(tau) = eta(tau,1)^5/eta(5*tau,1);
tf(tau) = -(eta(5*tau,1)/eta(tau,1))^6;
tau0 = 0.123 + 0.731*I; ok = 1;
{forstep(c=5, 60, 5, for(d=-40, 40, if(gcd(c,d)!=1, next); my(b, a, gg = gcdext(d, -c)); \\ a d - b c = 1
   a = gg[1]; b = gg[2]; if(a*d-b*c != 1, next); my(tg = (a*tau0+b)/(c*tau0+d));
   if(imag(tg) < 0.02, next);
   if(abs(Thf(tg) - kronecker(d,5)*(c*tau0+d)^2*Thf(tau0)) > 1e-40*abs((c*tau0+d)^2*Thf(tau0)) || abs(tf(tg)-tf(tau0)) > 1e-40, ok = 0; print("fails at ", [a,b,c,d]))));}
print("(2) Theta(g tau) = (d/5)(c tau+d)^2 Theta(tau), t invariant, for g in Gamma_0(5) with c <= 60: ", ok == 1);
print("    Theta(-1/(5tau))/(5 tau^2 Theta(tau)) = ", Thf(-1/(5*tau0))/(5*tau0^2*Thf(tau0)) * 1.);
print("    125 t(-1/(5tau)) t(tau) = ", round(125*tf(-1/(5*tau0))*tf(tau0)*1e20)/1e20);
\\ (3)
Q = 1 - 22*x + 125*x^2; s = -1; g = azseq(G, PMAX+2);
SER = [[1/147,2,11,[5,0,3]],[-1/828,29,190,[5,-5,7]],[-1/15228,71,682,[5,-5,13]],[1/72,1,5,[5,0,2]]];  \\ alpha root of a X^2+bX+c0
{tot = 0; agree = 0; reps = 0;
for(si=1, #SER, my(z=SER[si][1], A=SER[si][2], B=SER[si][3], ad=SER[si][4], pol, P1, dlogx, Ap, Bp, DK, Dk);
  pol = s*x - z*Q; P1 = factor(pol)[1,1];
  dlogx = 1 - x*deriv(Q,x)/Q; Ap = A + B*(x*deriv(Q,x)/(2*Q))/dlogx; Bp = B/dlogx;
  my(a=ad[1], b=ad[2], c0=ad[3]); DK = coredisc(b^2-4*a*c0); Dk = coredisc(poldisc(P1));
  forprime(p=7, PMAX, if(denominator(z)%p==0 || (A*B*5)%p==0, next);
    if(kronecker(DK,p)!=1 || kronecker(Dk,p)!=1, next);
    my(nm = norm(Mod(subst(Bp,x,Mod(x,P1)),P1))*norm(Mod(subst(Ap,x,Mod(x,P1)),P1)));
    if(valuation(numerator(nm),p)>0 || valuation(denominator(nm),p)>0, next);
    my(dl = []);
    for(k=1, sqrtint(4*p)+2, my(c=lcm(a,5)*k); for(d=-2*p, 2*p, if(gcd(c,d)!=1, next);
        if(c^2*c0/a - c*d*b/a + d^2 == p, dl = concat(dl, kronecker(d,5)))));
    reps += (#dl > 0);
    if(#dl == 0 || #Set(dl) != 1, print("  no single (d/5) at p=", p, " z=", z, ": ", dl); next);
    my(embs = polrootspadic(P1, p, 4));
    for(j=1,#embs, my(wp = embs[j], T = 0, a1, b1, wpk = 1, eps);
      a1 = subst(Ap, x, wp); b1 = subst(Bp, x, wp);
      for(n=0,p-1, T += (a1+n*b1)*g[n+1]*wpk; wpk *= wp);
      eps = if(valuation(T - p*a1, p) >= 3, 1, if(valuation(T + p*a1, p) >= 3, -1, 0));
      tot++; agree += (eps == dl[1]))));
print("(3) L5: ", tot, " cases (prime, embedding); sign eps = (d/5) in ", agree, "; primes with a Theorem 1.22 representation: ", reps);}

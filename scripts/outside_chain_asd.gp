\\ Two-term congruence g(m p^s) == chi(p) p g(m p^(s-1)) mod p^(3s) for Franel^4, Cooper 7, AZ, from the eta models (q^3000).
\\ Run: gp -q -s 8G < scripts/outside_chain_asd.gp > data/anomalous/outside/chain/asd.log
N = 3000;
PR = select(p->p>=5, primes([5,200]));
smax(p) = if(p<=7,4, if(p<=13,3, if(p<=53,2,1)));
M = prod(j=1,#PR, PR[j]^(3*smax(PR[j])+2));
E(d) = subst(eta(x+O(x^(N\d+2))), x, x^d) + O(x^(N+1));
md(s) = s*Mod(1,M);
th(s) = x*deriv(s);
gfrom(xx, ss) = 2*th(xx)^2/(xx*ss);
{
my(res = List());
\\ Franel^4
my(h = md(x*E(2)*E(10)^3/(E(1)^3*E(5))), t = h/(1+4*h), xx = t*(1-3*t-4*t^2)/(1+4*t^2)^2,
   Nt = numerator(deriv(t0*(1-3*t0-4*t0^2)/(1+4*t0^2)^2, t0)));
Nt = Nt/polcoeff(Nt,0); print("Fr4 N(t) = ", factor(Nt));
my(ss = subst(Nt, t0, t)/(1+4*t^2)^2, g1 = gfrom(xx, ss));
\\ Cooper 7
my(u = md(x*E(7)^4/E(1)^4), x2 = u/(1+13*u+49*u^2), s2 = (1-49*u^2)/(1+13*u+49*u^2), g2 = gfrom(x2,s2));
\\ AZ
my(t3 = md(x*E(1)*E(2)*E(6)^2*E(9)*E(18)/E(3)^6), x3 = t3*(1-7*t3+12*t3^2)/(1-12*t3^2)^2,
   s3 = (1-2*t3)*(1-6*t3)*(1-6*t3+12*t3^2)/(1-12*t3^2)^2, g3 = gfrom(x3,s3));
my(G = [g1,g2,g3], names=["franel4","cooper7","AZ"]);
for(i=1,3, print(names[i], " g: ", vector(8,n, lift(polcoeff(G[i],n)) - if(lift(polcoeff(G[i],n))>M/2, M, 0))));
for(i=1,3, my(gv = vector(N, n, lift(polcoeff(G[i],n))));
  foreach(PR, p, my(chi = if(i==3, kronecker(-3,p), 1));
    for(s=1, smax(p), my(mn = oo, cnt=0, mo=oo);
      for(m=1, N\p^s, if(m%p==0, next);
        my(d = (gv[m*p^s] - chi*p*gv[m*p^(s-1)]), v = if(d % p^(3*smax(p)+2)==0, oo, valuation(d,p)));
        my(d2 = (gv[m*p^s] + chi*p*gv[m*p^(s-1)]), v2 = if(d2 % p^(3*smax(p)+2)==0, oo, valuation(d2,p)));
        mn = min(mn, v); mo = min(mo, v2); cnt++);
      if(cnt, listput(res, [names[i], p, s, cnt, mn, mo])))));
my(bad = select(r->r[5] < 3*r[3], Vec(res)));
print("tests: ", #res, "  failures (min val < 3s): ", bad);
print("min val exactly 3s in ", #select(r->r[5]==3*r[3], Vec(res)), " cases; larger: ", select(r->r[5]>3*r[3], Vec(res)));
print("opposite sign min val: ", Set(vector(#res, j, res[j][6] - res[j][3])));
write("data/anomalous/outside/chain/asd.txt", Vec(res));
}
\q

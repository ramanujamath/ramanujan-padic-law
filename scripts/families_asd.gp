\\ Two-term congruence g(m p^s) == chi(p) p g(m p^(s-1)) mod p^(3s) for the C-families.
\\ g = 2 N(t) (theta t)^2 / ( t (1 - a t + c t^2) (1 - c t^2)^2 ), N = normalized numerator of dx/dt,
\\ x = t(1-at+ct^2)/(1-ct^2)^2, with t the Hauptmodul of the family's curve (in tau' = tau + 1/2 for (17,6,72), L9).
\\ Usage: gp -q -s 2G scripts/families_asd.gp
NT = 3000;
PR = select(p->p>=5, primes([5,200]));
smax(p) = my(s=0); while(p^(s+1)<=NT, s++); s;
M = prod(i=1,#PR, PR[i]^(3*smax(PR[i])+2));
E = eta(q+O(q^(NT+2)));   \\ prod (1-q^n), exact
etaq(d,e) = subst(E,q,q^d)^e;       \\ prod (1-q^(dn))^e
\\ Hauptmoduln (tau' coordinates), as exact integer q-series
tser(nm) = {
 if(nm=="C",  q*etaq(1,4)*etaq(6,8)/(etaq(2,8)*etaq(3,4)),
 nm=="6A",    q*etaq(1,3)*etaq(6,9)/(etaq(2,3)*etaq(3,9)),
 nm=="L8",    q*etaq(1,4)*etaq(4,2)*etaq(8,4)/etaq(2,10),
 nm=="F",    -q*etaq(2,1)*etaq(6,5)/(etaq(1,5)*etaq(3,1)),
 nm=="L9",   -q*etaq(9,3)/etaq(1,3),
 nm=="L5",    q*prod(n=1,NT,(1-q^n+O(q^(NT+2)))^(5*kronecker(n,5))))};
pars(nm) = if(nm=="C",[10,9,-3],nm=="6A",[7,-8,1],nm=="L5",[11,-1,1],nm=="L8",[12,32,-4],nm=="F",[17,72,-3],nm=="L9",[9,27,-3]);
chiq(D,p) = if(D==1,1,kronecker(D,p));
gser(nm) = {my(v=pars(nm),a=v[1],c=v[2],T=tser(nm)*Mod(1,M),x=y*(1-a*y+c*y^2)/(1-c*y^2)^2,Np=numerator(deriv(x,y)),th);
 Np=Np/polcoef(Np,0); th=q*deriv(T,q);
 2*subst(Np,y,T)*th^2/(T*(1-a*T+c*T^2)*(1-c*T^2)^2)};
{report(nm)=my(G=gser(nm),v=pars(nm),D=v[3],out=List(),bad=0,npairs=0);
 if(polcoef(G,1)!=Mod(2,M) && polcoef(G,1)!=Mod(-2,M), error("g_1 != 2 for ",nm));
 foreach(PR,p, if(nm=="L5"&&p==5,next);
  for(s=1,smax(p), my(mn=+oo,mnw=+oo,lam=chiq(D,p)*p);
   for(m=1,NT\p^s, if(m%p==0,next); npairs++;
     my(d=lift(polcoef(G,m*p^s)-lam*polcoef(G,m*p^(s-1))), dw=lift(polcoef(G,m*p^s)+lam*polcoef(G,m*p^(s-1))));
     mn=min(mn,if(d==0,+oo,valuation(d,p))); mnw=min(mnw,if(dw==0,+oo,valuation(dw,p))));
   if(mn<3*s, bad++);
   listput(out,[p,s,mn,mnw])));
 print(nm,": pairs=",npairs,"  failures=",bad);
 print("  [p,s,min v(g(mp^s)-chi p g(mp^(s-1))), same with -chi]: ",Vec(out)[1..min(#out,14)]);
 [nm,bad,Vec(out)]};
res=vector(6,i,report(["C","6A","L5","L8","F","L9"][i]));
write("data/anomalous/families/asd_sharp.txt", res);

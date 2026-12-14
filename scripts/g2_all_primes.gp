\\ (G2) at ALL good primes (split or inert in k = Q(w0), ordinary or supersingular) for the 50 pulled-back series
\\ of subsec:G2split: 33 from Apery (6A, (10,3,9) incl. -1/12 and 1/54, (17,6,72)), and L5, L8, L9.
\\ Law tested (thm:G2ord, obs:G2ss), as an identity in (Z/p^3)[w]/(P1), P1 the minimal polynomial of w0:
\\   T_p = sum_{n<p} (A'+B'n)(w0) g_n w0^n == chi_K(p) * p * B'(w0) * (A'/B')(Fr w0) * v_p   (mod p^3),
\\   Fr w0 = w0 if p splits in k, the conjugate of w0 if p is inert in k;
\\   v_p^2 = P(Fr w0)/P(w0), v_p == P(w0)^((p-1)/2) mod p, P(w) = 1 - 2*A*w + C*w^2 (good family (A,B,C,D));
\\   chi_K = Kronecker symbol of K = Q(alpha), the CM field (from data/anomalous/g2/*.txt).
\\ At p split in K (ordinary) this is proved for the 33 Apery series (thm:G2ord); at p inert in K it is numerical.
\\ Usage: gp -q -s 800M scripts/g2_all_primes.gp < /dev/null   (writes data/anomalous/g2/all_primes.txt)
PMAX = 3000;
goodseq(G, n0) = {my(g=vector(n0+1), A=G[1], B=G[2], C=G[3], D=G[4]); g[1]=1; g[2]=B;
  for(n=1,n0-1, g[n+2]=((2*n+1)*(A*n^2+A*n+B)*g[n+1]-n*(C*n^2+D)*g[n])/(n+1)^3); g};
cj(x, P1) = subst(lift(x), w, -polcoef(P1,1)/polcoef(P1,2)-w);
inv(x, P1, o) = my(c = Mod(cj(x,P1),P1*o)); c/simplify(lift(x*c));
sqrtalg(a, v0, P1, o) = {my(v=v0); for(i=1,6, v = v - (v^2-a)*inv(2*v,P1,o)); v};
\\ name, good (A,B,C,D), Q, s, series [z, A, B, disc of alpha's quadratic]
{FAM = [
 ["6A<-Apery", [17,5,1,0], (1-w)^2, 1, [[1/96,1,5,-8],[1/320,1,6,-120],[1/896,13,90,-168],[1/10400,11,102,-312],[1/39200,53,561,-408],[-1/49,4,15,-15],[-1/112,2,9,-84],[-1/400,17,99,-132],[-1/24304,58,585,-372],[1/50,2,9,-12]]],
 ["(10,3,9)<-Apery", [17,5,1,0], (1+w)^2, 1, [[1/100,3,16,-8],[1/324,13,80,-120],[1/900,1,7,-168],[1/10404,7,65,-312],[1/39204,899,9520,-408],[-1/45,2,7,-15],[-1/108,13,56,-84],[-1/396,7,40,-132],[-1/2700,253,1976,-228],[-1/24300,2239,22568,-372],[-1/12,3,8,-4],[1/54,1,5,-12]]],
 ["(17,6,72)<-Apery", [17,5,1,0], 1-34*w+w^2, -1, [[1/81,4,35,-15],[1/144,1,7,-84],[1/432,8,55,-132],[1/2736,8,65,-228],[1/24336,107,1085,-372],[1/1123632,25808,359605,-708],[-1/64,3,10,-8],[-1/288,1,5,-120],[-1/864,11,70,-168],[-1/10368,241,2210,-312],[-1/39168,73,770,-408]]],
 ["L5<-(eta)", [11,5,125,0], 1-22*w+125*w^2, -1, [[1/147,2,11,-60],[-1/828,29,190,-115],[-1/15228,71,682,-235],[1/72,1,5,-40]]],
 ["L8<-(epsilon)", [12,4,16,0], (1+4*w)^2, 1, [[1/64,1,6,-96],[1/160,1,6,-160],[1/800,1,7,-288],[1/1600,61,462,-352],[1/156832,193,2310,-928],[-1/128,7,30,-160],[-1/768,11,70,-288],[-1/1568,23,165,-352],[-1/156800,2081,24882,-928],[-1/32,1,3,-96]]],
 ["L9<-(zeta)", [9,3,-27,0], 1-18*w-27*w^2, -1, [[1/640332,58831,786638,-1467],[-1/54,2,7,-144],[-1/243,26,133,-252]]]];}
out = "data/anomalous/g2/all_primes.txt";
write(out, "# family | z | A+Bn | D(alpha) | disc k | pass/tested at p split in K: k split, k inert | at p inert in K: k split, k inert | failures (p, chi_K, chi_k, sign found)   [7 <= p < 3000]");
{
for(fi=1,#FAM, my(F=FAM[fi], name=F[1], G=F[2], Q=F[3], s=F[4], g=goodseq(G, PMAX+2), P=1-2*G[1]*w+G[3]*w^2);
 for(si=1,#F[5], my(z=F[5][si][1], A=F[5][si][2], B=F[5][si][3], DK=coredisc(F[5][si][4]), pol=s*w-z*Q, P1, dk, L, Ap, Bp,
     cnt=matrix(2,4), bad=List());
   P1 = pol/content(pol); dk = if(poldegree(P1)==2, coredisc(poldisc(P1)), 1);
   L = w*deriv(Q,w)/Q; Ap = A + B*(L/2)/(1-L); Bp = B/(1-L);
   forprime(p=7, PMAX, if(denominator(z)%p==0 || (A*B*6*G[3])%p==0 || DK%p==0 || dk%p==0 || polcoef(P1,2)%p==0, next);
     my(o = Mod(1,p^3), wm = Mod(w*o, P1*o), Pm = subst(P, w, wm), PK = Mod(w,P1),
        nP = norm(subst(P,w,PK)), nA = norm(subst(Ap*Bp,w,PK)));
     if(valuation(numerator(nP),p)>0 || valuation(numerator(nA),p)>0 || valuation(denominator(nA),p)>0, next);
     my(ks = kronecker(dk,p), Ks = kronecker(DK,p), Wq = if(ks==1, PK, Mod(-polcoef(P1,1)/polcoef(P1,2)-w, P1)),
        toalg(x) = subst(lift(x), w, wm), T = 0, wk = Mod(1*o, P1*o),
        a1 = toalg(subst(Ap,w,PK)), b1 = toalg(subst(Bp,w,PK)), aF = toalg(subst(Ap,w,Wq)), bF = toalg(subst(Bp,w,Wq)));
     for(n=0,p-1, T += (a1+n*b1)*g[n+1]*wk; wk *= wm);
     my(v = sqrtalg(toalg(subst(P,w,Wq)/subst(P,w,PK)), Pm^((p-1)/2), P1, o), pred = p*b1*aF*inv(bF,P1,o)*v,
        e = if(T == Ks*pred, 1, if(T == -Ks*pred, -1, 0)), row = if(Ks==1,1,2), col = if(ks==1,1,3));
     cnt[row,col+1]++; if(e==1, cnt[row,col]++, listput(bad, [p, Ks, ks, e])));
   my(line = Str(name, " | ", z, " | ", A, "+", B, "n | ", F[5][si][4], " | ", dk, " | ", cnt[1,1], "/", cnt[1,2], ", ", cnt[1,3], "/", cnt[1,4],
        " | ", cnt[2,1], "/", cnt[2,2], ", ", cnt[2,3], "/", cnt[2,4], " | ", if(#bad, Vec(bad)[1..min(#bad,6)], "none")));
   write(out, line); print(line)))
}

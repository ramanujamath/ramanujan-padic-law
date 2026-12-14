\\ (G2) at split primes via Beukers' Theorems 1.22 and 1.24 (arXiv:2403.03301).
\\ For each C-family series sum (A+Bn) u_n z^n whose good family satisfies Beukers' Theorem 1.13 hypotheses
\\ (Apery = (gamma), (eta), (epsilon), (zeta)), this script
\\  (1) computes w0 (root of s w = z Q(w) near 0) and A'(w0), B'(w0) exactly, delta := -A'(w0)/B'(w0);
\\  (2) computes the CM point alpha with t(alpha) = w0 from the mirror map, Beukers' delta(alpha) = (t/t')(2/(alpha-conj alpha)
\\      + Theta'/Theta) numerically, and compares it with -A'/B'  (Lemma: B'/A' = -1/delta(alpha));
\\  (3) for every prime 7 <= p < PMAX split in K = Q(alpha) and in k = Q(w0) (or w0 rational), checks
\\      T_p = sum_{n<p} (A'+B'n)(w0) g_n w0^n == eps p A'(w0) (mod p^3) in both embeddings, and records eps = +-1;
\\  (4) records which of these p satisfy the hypotheses of Theorem 1.22 (p = |c alpha + d|^2, N | c, a | c) or
\\      Theorem 1.24 (p = N |c alpha + d|^2, gcd(c, dN) = 1, N c |alpha|^2, c(alpha + conj alpha) integers).
\\ Usage: gp -q scripts/g2_beukers_split.gp   (writes data/anomalous/g2/beukers_split.txt)
default(realprecision, 120); default(parisizemax, 8000000000);
NT = 200;   \\ terms of the q-expansions
PMAX = 400;
azseq(ABCD, n0) = {my(A=ABCD[1],B=ABCD[2],C=ABCD[3],D=ABCD[4],g=vector(n0+1)); g[1]=1; g[2]=B;
  for(n=1,n0-1, g[n+2]=((2*n+1)*(A*n^2+A*n+B)*g[n+1]-n*(C*n^2+D)*g[n])/(n+1)^3); g};
\\ mirror map q(w) = w exp(y1/y0) by the Frobenius method, and its inverse w(q)
mirror(ABCD) = {my(A=ABCD[1],B=ABCD[2],C=ABCD[3],D=ABCD[4],c=vector(NT+1),y0,y1,P,R);
  P = (m -> (2*m+1)*(A*m^2+A*m+B)); R = (m -> m*(C*m^2+D));
  c[1]=1+O(e^2); c[2]=P(e)*c[1]/(1+e)^3;
  for(k=1,NT-1, my(m=k+e); c[k+2]=(P(m)*c[k+1]-R(m)*c[k])/(m+1)^3);
  y0=sum(k=0,NT,polcoef(c[k+1],0,e)*x^k)+O(x^(NT+1)); y1=sum(k=0,NT,polcoef(c[k+1],1,e)*x^k)+O(x^(NT+1));
  [x*exp(y1/y0), y0]};
\\ families: name, good (A,B,C,D), Q(w), s, N, M (t = M q + ...), list of series [z, A, B]
{FAM = [
 ["6A<-Apery", [17,5,1,0], (1-w)^2, 1, 6, 1, [[1/96,1,5],[1/320,1,6],[1/896,13,90],[1/10400,11,102],[1/39200,53,561],[-1/49,4,15],[-1/112,2,9],[-1/400,17,99],[-1/24304,58,585],[1/50,2,9]]],
 ["(10,3,9)<-Apery", [17,5,1,0], (1+w)^2, 1, 6, 1, [[1/100,3,16],[1/324,13,80],[1/900,1,7],[1/10404,7,65],[1/39204,899,9520],[-1/45,2,7],[-1/108,13,56],[-1/396,7,40],[-1/2700,253,1976],[-1/24300,2239,22568]]],
 ["L5<-(eta)", [11,5,125,0], 1-22*w+125*w^2, -1, 5, -1, [[1/147,2,11],[-1/828,29,190],[-1/15228,71,682],[1/72,1,5]]],
 ["L8<-(epsilon)", [12,4,16,0], (1+4*w)^2, 1, 8, 1, [[1/64,1,6],[1/160,1,6],[1/800,1,7],[1/1600,61,462],[1/156832,193,2310],[-1/128,7,30],[-1/768,11,70],[-1/1568,23,165],[-1/156800,2081,24882],[-1/32,1,3]]],
 ["L9<-(zeta)", [9,3,-27,0], 1-18*w-27*w^2, -1, 9, 1, [[1/640332,58831,786638],[-1/54,2,7],[-1/243,26,133]]]
];}
out = "data/anomalous/g2/beukers_split.txt";
write(out, "# family | z | A+Bn | w0 | |delta_Beukers + A'/B'| | alpha | split primes tested / passed | eps signs | covered by 1.22 | covered by 1.24");
{
for(fi=1,#FAM, my(F=FAM[fi], name=F[1], G=F[2], Q=F[3], s=F[4], N=F[5], M=F[6], qw, y0, wq, Th, g);
  [qw, y0] = mirror(G); qw = subst(qw, x, w); y0 = subst(y0, x, w);
  wq = serreverse(qw);                       \\ w as a series in q (our normalisation)
  Th = subst(y0, w, wq);                     \\ Theta(q) = F(w(q))
  g = azseq(G, PMAX+2);
  for(si=1,#F[7], my(z=F[7][si][1], A=F[7][si][2], B=F[7][si][3], pol, rts, w0r, w0, dlogx, Ap, Bp, Apv, Bpv, dl, q0, al, Tv, dB, ad, K, res, npass=0, ntest=0, signs=[], cov1=0, cov2=0);
    pol = s*w - z*Q;                         \\ s w = z Q(w)
    rts = polroots(pol); w0r = rts[1]; if(abs(rts[2])<abs(w0r), w0r=rts[2]); w0r=real(w0r);
    \\ exact w0 as a polmod
    my(pf=factor(pol)[,1], P1); P1 = pf[1];
    for(i=1,#pf, if(abs(subst(pf[i],w,w0r))<1e-30, P1=pf[i]));
    w0 = if(poldegree(P1)==1, -polcoef(P1,0)/polcoef(P1,1), Mod(w, P1));
    dlogx = 1 - w*deriv(Q,w)/Q;                \\ theta_w log x
    Ap = A + B*(w*deriv(Q,w)/(2*Q))/dlogx;  Bp = B/dlogx;
    Apv = subst(Ap, w, w0); Bpv = subst(Bp, w, w0);
    \\ Beukers' delta numerically
    q0 = subst(truncate(qw), w, w0r);         \\ q(w0) by the convergent series q(w)
    al = log(M*q0 + 0.)/(2*Pi*I);              \\ alpha with q_mod = M q_ours
    my(Tq = truncate(Th), Wq = truncate(wq), qq0 = q0, dTh, dW);
    dTh = subst(deriv(Tq,w)*w, w, qq0); dW = subst(deriv(Wq,w)*w, w, qq0);   \\ q d/dq
    my(ThV = subst(Tq,w,qq0), tt = w0r/(2*Pi*I*dW), Thp = 2*Pi*I*dTh);       \\ t/t' and Theta'
    dB = tt*(2/(al-conj(al)) + Thp/ThV);
    dl = subst(-Ap/Bp, w, w0r);
    ad = algdep(al, 2);
    \\ quadratic field data
    my(m = if(type(w0)=="t_POLMOD", poldisc(P1), 1), Dk = if(m==1,1,coredisc(m)), DK = coredisc(poldisc(ad)));
    forprime(p=7, PMAX, if(denominator(z)%p==0 || (A*B*N)%p==0, next);
      if(kronecker(DK,p)!=1 || (Dk!=1 && kronecker(Dk,p)!=1), next);
      my(nm = norm(Bpv)*norm(Apv)); if(valuation(numerator(nm),p)>0 || valuation(denominator(nm),p)>0, next);
      \\ embeddings of w0 into Z_p
      my(embs = if(type(w0)=="t_POLMOD", polrootspadic(P1, p, 4), [w0+O(p^4)]));
      for(j=1,#embs, my(wp = embs[j], T = 0, a1, b1, wpk = 1);
        if(valuation(wp,p)<0, next);
        a1 = subst(lift(Ap), w, wp); b1 = subst(lift(Bp), w, wp);
        for(n=0,p-1, T += (a1+n*b1)*g[n+1]*wpk; wpk *= wp);
        ntest++;
        my(r = (T + O(p^3))/(p*a1 + O(p^3)));
        if(valuation(T - p*a1, p) >= 3, npass++; signs=concat(signs,[1]),
           if(valuation(T + p*a1, p) >= 3, npass++; signs=concat(signs,[-1]), signs=concat(signs,[0]))));
      \\ Beukers coverage: alpha root of a X^2 + b X + c0
      my(a=polcoef(ad,2), b=polcoef(ad,1), c0=polcoef(ad,0)); if(a<0, a=-a; b=-b; c0=-c0);
      my(L = lcm(a,N), found1=0, found2=0);
      for(k=1, sqrtint(4*p)+2, my(c=L*k); for(d=-2*p, 2*p, if(gcd(c,d)!=1, next);
          if(c^2*c0/a - c*d*b/a + d^2 == p, found1=1; break(2))));
      for(c=1, 4*p, if((N*c*c0) % a || (c*b) % a, next); for(d=-2*p, 2*p, if(gcd(c,d*N)!=1, next);
          if(N*(c^2*c0/a - c*d*b/a + d^2) == p, found2=1; break(2))));
      cov1 += found1; cov2 += found2);
    write(out, name, " | ", z, " | ", A, "+", B, "n | ", w0, " | ", abs(dB-dl)*1., " | ", ad, " | ", ntest, "/", npass,
          " | +", #select(v->v==1,signs), " -", #select(v->v==-1,signs), " 0:", #select(v->v==0,signs),
          " | 1.22: ", cov1, " | 1.24: ", cov2);
    print(name, " ", z, "  |dB+A'/B'| = ", abs(dB-dl)*1., "  alpha: ", ad, "  tested/passed ", ntest, "/", npass,
          "  cov ", cov1, "+", cov2)))
}

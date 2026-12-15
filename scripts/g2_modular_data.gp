\\ scripts/g2_modular_data.gp
\\ Modular data of the four good families, used in Lemma lem:G2modular and Proposition prop:G2I2 of
\\ notes/proof_sketch/anomalous_series_draft.tex (the comparison (I2) with crystalline Frobenius).
\\ Families (a,b,c,0), P = 1-2aw+cw^2, operator L = P th^3 + (-3aw+3cw^2) th^2 + (-(a+2b)w+3cw^2) th + (-bw+cw^2).
\\ For each family, with eta_d = eta(d tau), q_tau = e^{2 pi i tau}, D = q_tau d/dq_tau, it checks EXACTLY:
\\  (A) Newman's conditions for Theta (weight 2) and w (weight 0) on Gamma_0(N); the character of Theta is
\\      (d/5) for (eta) and trivial otherwise; Ligozat orders: Theta is holomorphic at every cusp, and the poles of w
\\      (total order m_w on X_0(N)) lie only at cusps where Theta does not vanish identically.
\\  (B) for N = 6, 8, 9: r_d = r_{N/d} and prod (N/d)^{r_d} = N^2 for Theta, = 1 for w, so that
\\      Theta(-1/(N tau)) = -N tau^2 Theta(tau) and w(-1/(N tau)) = w(tau)   [eta(-1/z) = sqrt(z/i) eta(z)].
\\  (C) L is the symmetric square of L_2 = th^2 + a1 th + a0 with a1 = th(P)/(2P), and 4 a0 P is a polynomial.
\\  (D) the weight-8 form E = 2 Theta D^2 Theta - 3 (D Theta)^2 + (4 a0 P)(w) Theta^4 vanishes, and the weight-4 form
\\      (Dw/w)^2 - P(w) Theta^2 vanishes: their q-expansions vanish beyond the valence bound
\\      k*index/12 + (pole order), which proves the identities.
\\ Run: gp -q scripts/g2_modular_data.gp   (every check prints 1)
NT=60;
th(f)=w*deriv(f,w);
etaq(r,ds)={my(s=1+O(q^NT),lead=0); for(i=1,#ds, lead+=ds[i]*r[i]; s*=eta(q^ds[i]+O(q^NT))^r[i]); q^(lead/24)*s};
Dq(f)=q*deriv(f,q);
\\ Ligozat: order at a cusp of denominator c (c | N), in the local parameter of X_0(N)
lig(N,ds,r,c)=(N/24)*sum(j=1,#ds,gcd(c,ds[j])^2*r[j]/ds[j])/(gcd(c,N/c)*c);
idx(N)=N*prod(j=1,#factor(N)[,1],1+1/factor(N)[j,1]);
{FAM=[["Apery (17,5,1,0)",[17,5,1],6,[1,2,3,6],[-5,7,7,-5],[12,-12,-12,12],1],
      ["(eta) (11,5,125,0)",[11,5,125],5,[1,5],[5,-1],[-6,6],-1],
      ["(eps) (12,4,16,0)",[12,4,16],8,[1,2,4,8],[-4,6,6,-4],[8,-8,-8,8],1],
      ["(zeta) (9,3,-27,0)",[9,3,-27],9,[1,3,9],[-3,10,-3],[6,-12,6],1]];
for(i=1,#FAM, my(F=FAM[i],a=F[2][1],b=F[2][2],c=F[2][3],N=F[3],ds=F[4],rT=F[5],rw=F[6],sg=F[7],P,Pw,a0,a1,b2,b1,b0,okA,okB,okC,okD,Th,wq,E,H,s,cus,mw,bd8,bd4,v8,v4);
  P=1-2*a*w+c*w^2;
  \\ (A)
  s=prod(j=1,#ds,ds[j]^rT[j]);
  okA=(sum(j=1,#ds,ds[j]*rT[j])%24==0)&&(sum(j=1,#ds,N/ds[j]*rT[j])%24==0)&&(vecsum(rT)==4)
     &&(sum(j=1,#ds,ds[j]*rw[j])%24==0)&&(sum(j=1,#ds,N/ds[j]*rw[j])%24==0)&&(vecsum(rw)==0)
     &&(issquare(s)==(N!=5))&&(N!=5||core(numerator(s)*denominator(s))==5);
  cus=divisors(N); mw=0;
  for(j=1,#cus, my(oT=lig(N,ds,rT,cus[j]),ow=lig(N,ds,rw,cus[j]),nc=eulerphi(gcd(cus[j],N/cus[j])));
     okA=okA&&(oT>=0); if(ow<0, mw+=-ow*nc));
  \\ (B)
  if(N!=5, okB=(rT==Vecrev(rT))&&(rw==Vecrev(rw))&&(prod(j=1,#ds,(N/ds[j])^rT[j])==N^2)&&(prod(j=1,#ds,(N/ds[j])^rw[j])==1), okB=1);
  \\ (C)
  b2=(-3*a*w+3*c*w^2)/P; b1=(-(a+2*b)*w+3*c*w^2)/P; b0=(-b*w+c*w^2)/P;
  a1=b2/3; a0=(b1-2*a1^2-th(a1))/4;
  okC=(a1==th(P)/(2*P))&&(b0==4*a1*a0+2*th(a0))&&(type(4*a0*P)=="t_POL");
  Pw=4*a0*P;
  \\ (D)  eta quotients in q_tau (written q here); w = sg * (eta quotient)
  Th=etaq(rT,ds); wq=sg*etaq(rw,ds);
  E=2*Th*Dq(Dq(Th))-3*Dq(Th)^2+subst(Pw,w,wq)*Th^4;
  H=(Dq(wq)/wq)^2-subst(P,w,wq)*Th^2;
  bd8=8*idx(N)/12+2*mw; bd4=4*idx(N)/12+2*mw; v8=valuation(E,q); v4=valuation(H,q);
  okD=(v8>bd8)&&(v4>bd4);
  print(F[1],": N=",N," index=",idx(N)," poles of w=",mw," 4a0P=",Pw);
  print("   (A) Newman/Ligozat: ",okA+0,"  (B) W_N: ",okB+0,"  (C) L=Sym^2 L_2: ",okC+0,
        "  (D) E=0 (vanishes to q^",v8,", bound ",bd8,") and h^2=P (to q^",v4,", bound ",bd4,"): ",okD+0))}
quit;

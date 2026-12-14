\\ Exact part of the certified evaluation of X_inf(z) for (10,3,9) (run from the repo root; used by x_inf_certified.py).
\\ F0,F1,F2 = v-coefficients of sum_k r_k(v) x^k, the Frobenius solutions of the recurrence of g3_archimedean_green.py.
\\ For each of the 12 series with |z|<1/36 (all but -1/12) it writes floor-rounded (2^-KB) partial sums to k<=M of
\\   S_j = sum r_k^(j) x^k  and  I_{j,i} = sum r_k^(j) x^(k+1)/(k+1)^i   (j=0,1,2; i=1,2,3)
\\ and one integer T with |true series - stored/2^KB| <= T/2^KB for every one of them (rounding + proven tail).
\\ Tail: S_k = r_k - 4 r_{k-1} satisfies S_k = phi_k S_{k-1} + psi_k r_{k-2}, r_{k-1} = S_{k-1} + 4 r_{k-2}, with
\\ phi = f(k+v)-4, psi = 4f(k+v)-16-g(k+v) as truncated v-series. In the norm ||h|| = sum_{j<=2}|h_j| and
\\ N_k = max(||S_k||, 32||r_{k-1}||) one gets N_k <= max(36, ||phi_k||+||psi_k||/32) N_{k-1}; the second entry is
\\ <= 36 for all real s >= KT+1 (checked exactly by Sturm sequences below), so ||r_k|| <= 36^(k+1-KT) N_KT/32.
a=10;b=3;c=9; M=1600; KB=560; KT=200;
R=vector(M+2);R[1]=0;R[2]=1+O(v^3);
for(n=1,M,my(m=n+v-1);R[n+2]=(2*(2*(n+v)-1)*(a*m^2+a*m+b)*R[n+1]-4*c*m*(4*m^2-1)*R[n])/(n+v)^3);
r(k)=truncate(R[k+2]);           \\ coefficient of x^k as polynomial in v, deg<=2
nrm(p)=sum(j=0,2,abs(polcoef(p,j,v)));
\\ ---- majorant: N_K = max(||S_K||, 32||r_{K-1}||), S_K = r_K - 4 r_{K-1}
NK=max(nrm(r(KT)-4*r(KT-1)), 32*nrm(r(KT-1)));
\\ ---- check Lambda(s) <= 36 for s >= KT+1 (s=k real), via exact sign analysis
fs=2*(2*s-1)*(a*s^2-a*s+b)/s^3; gs=4*c*(s-1)*(2*s-3)*(2*s-1)/s^3;
ph=[fs-4, deriv(fs,s), deriv(deriv(fs,s),s)/2];
ps=[4*fs-16-gs, deriv(4*fs-gs,s), deriv(deriv(4*fs-gs,s),s)/2];
sgn(h)={my(P=numerator(h),Q=denominator(h)); if(polsturm(P,[KT+1,+oo])||polsturm(Q,[KT+1,+oo]),error("sign change")); sign(subst(h,s,KT+1));}
Lam=sum(j=1,3,sgn(ph[j])*ph[j])+sum(j=1,3,sgn(ps[j])*ps[j])/32;
D=36-Lam; Pn=numerator(D); Pd=denominator(D);
if(polsturm(Pn,[KT+1,+oo])||polsturm(Pd,[KT+1,+oo])||subst(D,s,KT+1)<=0, error("Lambda>36"));
print("Lambda(KT+1)=",subst(Lam,s,KT+1)*1.," limit=",polcoef(Lam*s^0,0)*1.);
\\ for k>=KT: N_k <= 36^(k-KT) N_KT, ||r_k|| <= 36^(k+1-KT) N_KT / 32
Z=[1/100,1/324,1/900,1/10404,1/39204,-1/45,-1/108,-1/396,-1/2700,-1/24300,-1/1123596,1/54];
f=fileopen("data/anomalous/x_inf_cert_sums.txt","w");
filewrite(f,Str("M ",M," KB ",KB));
{
foreach(Z,x,
  my(S=vector(3),I=matrix(3,3),xk=1,t,ax=abs(x),tail);
  for(k=0,M, my(p=r(k)); for(j=1,3,t=polcoef(p,j-1,v)*xk; S[j]+=floor(t*2^KB); for(i=1,3,I[j,i]+=floor(t*x*2^KB/(k+1)^i))); xk*=x);
  if(36*ax>=1,error("outside disc"));
  tail=NK/32*36^(1-KT)*(36*ax)^(M+1)/(1-36*ax);   \\ bounds sum_{k>M} ||r_k|| |x|^k  (and the integrals, since |x|/(k+1)^i<=1)
  filewrite(f,Str("Z ",numerator(x)," ",denominator(x)));
  filewrite(f,Str("S ",S[1]," ",S[2]," ",S[3]));
  for(j=1,3,filewrite(f,Str("I",j," ",I[j,1]," ",I[j,2]," ",I[j,3])));
  filewrite(f,Str("T ",ceil(tail*2^KB)+M+1));   \\ total error per sum, in units of 2^-KB (rounding of floors + tail)
  print(x," tail~",tail*1.));
}
fileclose(f);
\q

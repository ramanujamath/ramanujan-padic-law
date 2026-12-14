\\ exact x-series data at x1 for the conifold connection. Output data/anomalous/p0_conifold_xsums.txt (run from the repo root)
a=10;b=3;c=9; M=3900; KB=640; KT=200; x1=1/40;
R=vector(M+2);R[1]=0;R[2]=1+O(v^3);
for(n=1,M,my(m=n+v-1);R[n+2]=(2*(2*(n+v)-1)*(a*m^2+a*m+b)*R[n+1]-4*c*m*(4*m^2-1)*R[n])/(n+v)^3);
r(k)=truncate(R[k+2]);
nrm(p)=sum(j=0,2,abs(polcoef(p,j,v)));
NK=max(nrm(r(KT)-4*r(KT-1)), 32*nrm(r(KT-1)));
C0=NK/32*36^(1-KT);   \\ ||r_k|| <= C0*36^k for k>=KT (Lambda check done in x_inf_certified.gp)
x=x1; rho=36*x;
f=fileopen("data/anomalous/p0_conifold_xsums.txt","w"); filewrite(f,Str("KB ",KB));
DD=matrix(3,3); II=matrix(3,3); xk=1;
{for(k=0,M, my(p=r(k),t); for(j=1,3, t=polcoef(p,j-1,v);
   for(d=0,2, if(k>=d, DD[j,d+1]+=floor(t*k!/(k-d)!*xk/x^d*2^KB)));
   for(i=1,3, II[j,i]+=floor(t*xk*x*2^KB/(k+1)^i))); xk*=x);}
\\ tail: sum_{k>M} k^d C0 rho^k x^-d  <= C0 x^-d (M+1)^d rho^(M+1) / (1 - rho*(1+1/(M+1))^d)
tl=vector(3,d1,my(d=d1-1); C0*x^(-d)*(M+1)^d*rho^(M+1)/(1-rho*(1+1/(M+1))^d));
T=ceil(vecmax(tl)*2^KB)+M+1;
for(j=1,3, filewrite(f,Str("D",j," ",DD[j,1]," ",DD[j,2]," ",DD[j,3])); filewrite(f,Str("I",j," ",II[j,1]," ",II[j,2]," ",II[j,3])));
filewrite(f,Str("T ",T)); fileclose(f);
print("tail ", vecmax(tl)*1.);
\q

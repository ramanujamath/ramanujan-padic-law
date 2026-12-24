\\ Independent floating-point check of prop:xinfcertm12: V at tau=(1+i)/2 from the exact q-series of g (NT=520 terms),
\\ E2, E3 as in g3_archimedean_green.py, p0 = L(chi_{-3},2)/2. Output in data/anomalous/x_inf_m12_qseries_check.txt (about 10 min).
default(parisizemax, 12*10^9);
\p 120
a=10;b=3;c=9;NT=520;
R=vector(NT+2);R[1]=0;R[2]=1+O(v^2);
for(n=1,NT,m=n+v-1;R[n+2]=(2*(2*(n+v)-1)*(a*m^2+a*m+b)*R[n+1]-4*c*m*(4*m^2-1)*R[n])/(n+v)^3);
F0=sum(n=0,NT,polcoef(truncate(R[n+2]),0,v)*X^n)+O(X^(NT+1));F1=sum(n=0,NT,polcoef(truncate(R[n+2]),1,v)*X^n)+O(X^(NT+1));
xq=serreverse(X*exp(F1/F0)); Fq=subst(F0,X,xq); G=truncate(2*Fq*X*deriv(xq)); Gv=Vecrev(G);
tt=(1+I)/2; qq=exp(2*Pi*I*tt);
print("x(tau) + 1/12 = ", subst(truncate(xq),X,qq)+1/12);
E3=sum(n=1,#Gv-1,Gv[n+1]*qq^n/n^3); E2=sum(n=1,#Gv-1,Gv[n+1]*qq^n/n^2);
p0=lfun(-3,2)/2; V=real(E2+(E3-p0)/(2*Pi*imag(tt)));
print("V = ",V); print("X - 2log2 = ", 2*c*8*(-1/12)*V/sqrt(16/3) - 2*log(2));
print("last terms ", abs(Gv[#Gv])*abs(qq)^(#Gv-1), " ", abs(Gv[#Gv-50])*abs(qq)^(#Gv-51));
\q

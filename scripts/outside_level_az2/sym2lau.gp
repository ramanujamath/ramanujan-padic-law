allocatemem(4*10^9);
read("sym2ops.gp");
SS=[S0,S1,S2,S3];
\\ coefficient row for monomial w^M in L(sum c_n w^n)
eqrow(M,lo,hi)={my(v=vector(hi-lo+1)); for(k=0,3, my(Sk=SS[k+1]); for(j=0,poldegree(Sk), my(n=M-j+k); if(n>=lo&&n<=hi, my(ff=prod(i=0,k-1,n-i)); v[n-lo+1]+=polcoef(Sk,j)*ff))); v};
lsol(N,kf,kb)={my(lo=-N,hi=N,rows=List());
  for(M=lo+14,hi-1, listput(rows,eqrow(M,lo,hi)));
  for(i=0,kf-1, my(v=vector(hi-lo+1)); v[hi-lo+1-i]=1; listput(rows,v));
  for(i=0,kb-1, my(v=vector(hi-lo+1)); v[1+i]=1; listput(rows,v));
  matker(matconcat(Vec(rows)~))};
test(kf,kb)={my(N1=50,N2=70,K1=lsol(N1,kf,kb),K2=lsol(N2,kf,kb));
  if(#K1!=1||#K2!=1, print(kf," ",kb," dims ",#K1," ",#K2); return);
  my(c1=K1[,1],c2=K2[,1], i0=0);
  \\ normalize at index n=0 (or first nonzero near 0)
  my(n0=0); while(c2[N2+1+n0]==0||c1[N1+1+n0]==0, n0++); c1=c1/c1[N1+1+n0]; c2=c2/c2[N2+1+n0];
  my(w=10^9); for(n=-30,30, my(d=c1[N1+1+n]-c2[N2+1+n]); if(d, w=min(w,valuation(d,2)-n/2)));
  my(prof=vector(13,i,my(n=-60+10*(i-1)+0); if(abs(n)<=N2, my(c=c2[N2+1+n]); if(c,valuation(c,2)-n/2,"0"),"-")));
  print("kf=",kf," kb=",kb," n0=",n0," stab(min ord-n/2 of diff on [-30,30])=",w," profile ord(c_n)-n/2 at n=-60..60 step10: ",prof)};
for(kf=0,14, test(kf,14-kf));

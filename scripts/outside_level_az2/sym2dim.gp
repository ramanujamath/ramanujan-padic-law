allocatemem(4*10^9);
read("sym2ops.gp");
SS=[S0,S1,S2,S3];
eqrow(M,lo,hi)={my(v=vector(hi-lo+1)); for(k=0,3, my(Sk=SS[k+1]); for(j=0,poldegree(Sk), my(n=M-j+k); if(n>=lo&&n<=hi, my(ff=prod(i=0,k-1,n-i)); v[n-lo+1]+=polcoef(Sk,j)*ff))); v};
lsol(N,kf,kb)={my(lo=-N,hi=N,rows=List());
  for(M=lo+14,hi-1, listput(rows,eqrow(M,lo,hi)));
  for(i=0,kf-1, my(v=vector(hi-lo+1)); v[hi-lo+1-i]=1; listput(rows,v));
  for(i=0,kb-1, my(v=vector(hi-lo+1)); v[1+i]=1; listput(rows,v));
  matker(matconcat(Vec(rows)~))};
\\ normalize a kernel basis K (window N) by the rows n in idx: returns K*S^-1
nrm(K,N,idx)={my(S=matrix(#idx,#K,i,j,K[N+1+idx[i],j])); if(matrank(S)<#idx,return(0)); K*S^-1};
{for(t=12,13, for(kf=4,9, my(kb=t-kf, K1=lsol(50,kf,kb),K2=lsol(70,kf,kb), d=#K1);
  if(d!=#K2, print("dims differ");next);
  my(idx=vector(d,i,i-1-(d\2)), B1=nrm(K1,50,idx),B2=nrm(K2,70,idx));
  if(B1==0||B2==0, print(kf," ",kb," singular"); next);
  my(w=10^9); for(n=-30,30, for(j=1,d, my(x=B1[51+n,j]-B2[71+n,j]); if(x, w=min(w,valuation(x,2)-n/2))));
  print("kf+kb=",t," kf=",kf," dim=",d," stability (min ord(diff)-n/2 on [-30,30]): ",w)));}

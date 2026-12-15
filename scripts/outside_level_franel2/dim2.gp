allocatemem(8*10^9);
read("sym2ops.gp");
SS=[S0,S1,S2,S3];
eqrow(M,lo,hi)={my(v=vector(hi-lo+1)); for(k=0,3, my(Sk=SS[k+1]); for(j=0,poldegree(Sk), my(n=M-j+k); if(n>=lo&&n<=hi, my(ff=prod(i=0,k-1,n-i)); v[n-lo+1]+=polcoef(Sk,j)*ff))); v};
lsol(N,kf,kb)={my(lo=-N,hi=N,rows=List());
  for(M=lo+14,hi-1, listput(rows,eqrow(M,lo,hi)));
  for(i=0,kf-1, my(v=vector(hi-lo+1)); v[hi-lo+1-i]=1; listput(rows,v));
  for(i=0,kb-1, my(v=vector(hi-lo+1)); v[1+i]=1; listput(rows,v));
  matker(matconcat(Vec(rows)~))};
nrm(K,N,idx)={my(S=matrix(#idx,#K,i,j,K[N+1+idx[i],j])); if(matrank(S)<#idx,return(0)); K*S^-1};
st(kf,kb,N1,N2,wt)={my(K1=lsol(N1,kf,kb),K2=lsol(N2,kf,kb), d=#K1);
  if(d!=#K2, print(kf," ",kb," dims differ ",d," ",#K2);return);
  my(idx=vector(d,i,i-1-(d\2)), B1=nrm(K1,N1,idx),B2=nrm(K2,N2,idx));
  if(B1==0||B2==0, print(kf," ",kb," singular"); return);
  my(w=10^9); for(n=-25,25, for(j=1,d, my(x=B1[N1+1+n,j]-B2[N2+1+n,j]); if(x, w=min(w,valuation(x,2)-wt*n))));
  print("kf=",kf," kb=",kb," dim=",d," stab: ",w)};
{for(kf=3,7, st(kf,13-kf,60,90,1));}
{for(kf=3,7, st(kf,14-kf,60,90,1));}

\\ v_{k0} mod p for the three outside families; (n+1)^3 v_{n+1} = (2n+1)(a n^2+a n+b) v_n - n(c n^2+d) v_{n-1}
fams=[[6,2,-64,4,1/4],[13,4,-27,3,1/3],[14,6,192,-12,1/4]];
{for(f=1,3, my([a,b,c,d,al]=fams[f], bad=List(), cnt=0);
 forprime(p=7,4000, if((10*7*18*b*c*(c+d))%p==0, next); my(k0=min(lift(Mod(al,p)),lift(Mod(-al,p))));
  my(v0=Mod(1,p), v1=Mod(b,p), vn); if(k0==1, vn=v1, for(n=1,k0-1, vn=((2*n+1)*(a*n^2+a*n+b)*v1 - n*(c*n^2+d)*v0)/(n+1)^3; v0=v1; v1=vn));
  cnt++; if(vn==0, listput(bad,p)));
 print([a,b,c,d]," primes tested ",cnt," with v_{k0}=0 mod p: ",Vec(bad)))}
quit

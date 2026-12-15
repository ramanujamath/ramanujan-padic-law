\\ Checks for Proposition prop:lambdaout (outside families): v_{p-1} mod p^2, v_{k0} != 0, companion vanishing.
L=[[6,2,-64,4],[13,4,-27,3],[14,6,192,-12]]; E=[3,2,3]; A=[4,3,4];
{for(i=1,3, my(v=L[i],bad1=0,bad2=0,bad3=0,cnt=0);
  forprime(p=7,700, if(v[3]%p==0 || (v[3]+v[4])%p==0 || v[2]%p==0, next); cnt++;
    my(M=p^2, V=vector(p), S=vector(p+1), k0);
    V[1]=Mod(1,M); V[2]=Mod(v[2],M);
    for(n=1,p-2, V[n+2]=((2*n+1)*(v[1]*n^2+v[1]*n+v[2])*V[n+1]-n*(v[3]*n^2+v[4])*V[n])/(n+1)^3);
    my(eps = if(i==3, kronecker(-3,p), 1));
    if(V[p] != Mod(-E[i]*p*eps, M), bad1++);
    k0 = lift(Mod(-1,p)/A[i]); k0 = min(k0, p-k0);
    if(V[k0+1]%p==0, bad2++);
    S[1]=Mod(0,p);S[2]=Mod(1,p); for(n=2,p-1,S[n+1]=((2*n-1)*(v[1]*(n-1)^2+v[1]*(n-1)+v[2])*S[n]-(n-1)*(v[3]*(n-1)^2+v[4])*S[n-1])/n^3);
    if(v[2]*S[p]-(v[3]+v[4])*S[p-1]!=0, bad3++));
  print(v," primes ",cnt," v_{p-1} != -e'p eps: ",bad1,"  v_{k0}=0: ",bad2,"  gamma(s)!=0: ",bad3));}

\\ Wronskian step: C_p == 2z sum (A+Bk) s_k z^k (mod p) at the stored pairs of C_vs_X.txt
sk(v,p)={my(a=v[1],b=v[2],c=v[3],d=v[4],S=vector(p+1));S[1]=Mod(0,p);S[2]=Mod(1,p);for(n=2,p-1,S[n+1]=((2*n-1)*(a*(n-1)^2+a*(n-1)+b)*S[n]-(n-1)*(c*(n-1)^2+d)*S[n-1])/n^3);S};
L=[[6,2,-64,4],[13,4,-27,3],[14,6,192,-12]];
{foreach(L,v, for(i=4,9,p=prime(i); S=sk(v,p); z=[]; for(k=0,p-1,if(S[k+1]==0,z=concat(z,k))); print(v," p=",p," zeros ",z)))}
vk(v,p)={my(a=v[1],b=v[2],c=v[3],d=v[4],S=vector(p));S[1]=Mod(1,p);S[2]=Mod(2*b,p)*0+Mod((a*0+b),p);for(n=1,p-2,S[n+2]=((2*n+1)*(a*n^2+a*n+b)*S[n+1]-n*(c*n^2+d)*S[n])/(n+1)^3);S};
{foreach(L,v, for(i=4,8,p=prime(i); S=vk(v,p); z=[]; for(k=0,p-1,if(S[k+1]==0,z=concat(z,k))); print("v ",v," p=",p," zeros ",z)))}
L = [[6,2,-64,4],[13,4,-27,3],[14,6,192,-12]];
S = [[1,-1/20,1,3],[1,1/36,1,4],[1,1/196,11,60],[1,1/1296,9,65],[1,1/5776,47,408],[2,1/125,4,21],[3,1/36,3,20],[3,1/144,15,88],[3,1/2916,789,6380]];
rows = readvec("data/anomalous/outside/chain/C_vs_X.txt");
ok=0;bad=0;
{foreach(rows, r, my(p=r[1],k=r[2],sr=S[k],v=L[sr[1]],z=Mod(sr[2],p),A=sr[3],B=sr[4],s=sk(v,p),val);
  val = 2*z*sum(j=0,p-1,(A+B*j)*s[j+1]*z^j);
  if(lift(val)==r[4], ok++, bad++));
 print("ok ",ok," bad ",bad);}

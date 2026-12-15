\\ AZ = Cooper s18: binomial sum (Malik-Straub eq. 7) vs recurrence; v_{p-1} = -3 chi_{-3}(p) p mod p^2
s18(n)=if(n==0,1,sum(k=0,n\3,(-1)^k*binomial(n,k)*binomial(2*k,k)*binomial(2*(n-k),n-k)*(binomial(2*n-3*k-1,n)+binomial(2*n-3*k,n))));
print(vector(8,n,s18(n-1)));
bad=0;forprime(p=7,400,if(Mod(s18(p-1),p^2)!=Mod(-3*p*kronecker(-3,p),p^2),bad++));print("bad ",bad);
v=vector(301);v[1]=1;v[2]=6;for(n=1,299,v[n+2]=((2*n+1)*(14*n^2+14*n+6)*v[n+1]-n*(192*n^2-12)*v[n])/(n+1)^3);
print(#select(i->v[i]!=s18(i-1),[1..301]));

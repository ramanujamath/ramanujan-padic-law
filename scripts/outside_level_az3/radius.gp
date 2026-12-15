read("ops.gp"); q2=subst(q2,w,v);q1=subst(q1,w,v);q0=subst(q0,w,v);
\\ local solutions of the h operator at v0 = i (eps0 = i-1), exact in Q(i)
v0=Mod(y,2*y^2-2*y-1);
sh(P)=Vecrev(lift(subst(P,v,x+v0)),20);
A2=Vecrev(subst(lift(subst(q2,v,x+v0)),y,y)); 
N=400;
loc(a0,a1)={my(c2=Vecrev(subst(q2,v,x+v0)), c1=Vecrev(subst(q1,v,x+v0)), c0=Vecrev(subst(q0,v,x+v0)), a=vector(N+1));
  a[1]=a0; a[2]=a1;
  for(n=0,N-2, \\ coefficient of x^n in q2 f''+q1 f'+q0 f
    my(s=0); for(k=1,#c2, my(j=n-(k-1)+2); if(j>=2&&j<=n+1&&k>1, s+=c2[k]*j*(j-1)*a[j+1]));
    for(k=1,#c1, my(j=n-(k-1)+1); if(j>=1&&j<=n+1, s+=c1[k]*j*a[j+1]));
    for(k=1,#c0, my(j=n-(k-1)); if(j>=0&&j<=n, s+=c0[k]*a[j+1]));
    a[n+3]=-s/(c2[1]*(n+2)*(n+1)));
  a};
ordv(z)=if(z==0,10^6,valuation(norm(lift(z)),3)/2);
for(sol=1,2, my(a=if(sol==1,loc(1,0),loc(0,1))); print("sol ",sol,": ord(a_n)+n/2 at n=50..400 step 50: ",vector(8,i,my(n=50*i); ordv(a[n+1])+n/2)," min over n<=400: ",vecmin(vector(N+1,n,ordv(a[n])+(n-1)/2))));
a1=loc(1,0); a2=loc(0,1);
mul(a,b)=vector(N+1,n,sum(j=0,n-1,a[j+1]*b[n-j]));
for(k=1,3, my(p=if(k==1,mul(a1,a1),if(k==2,mul(a1,a2),mul(a2,a2)))); print("sym2 sol ",k,": ",vector(8,i,my(n=50*i); ordv(p[n+1])+n/2)));

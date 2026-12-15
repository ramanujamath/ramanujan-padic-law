read("vops.gp");
N=120; Q=q+O(q^N); E(d)=eta(subst(Q,q,q^d));
\\ franel4 eta: {2:1,10:3,1:-3,5:-1}, t = h/(1+4h)
eq(D,V)=my(s=sum(i=1,#D,D[i]*V[i])/24); q^s*prod(i=1,#D,E(D[i])^V[i]);
H=eq([1,2,5,10],[-3,1,-1,3]); T=H/(1+4*H);
f=sqrt(q*deriv(T)/T); Vs=2*T+sqrt(4*T^2+1); h=f/sqrt((1+Vs^2)/2);
print("v start ",Vs+O(q^5));
e=Vs-1; qe=serreverse(e); he=subst(h,q,qe);
\\ he is series in q (as variable for epsilon); operator in v=1+eps
vv=1+q; r=subst(q2,v,vv)*deriv(deriv(he))+subst(q1,v,vv)*deriv(he)+subst(q0,v,vv)*he;
print("residual valuation ",valuation(r,q)," of ",N);

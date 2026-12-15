read("ops.gp");
Q=q+O(q^80); E(d)=eta(subst(Q,q,q^d));
eq(v)=my(D=[1,2,3,6,9,18],s=sum(i=1,6,D[i]*v[i])/24); q^s*prod(i=1,6,E(D[i])^v[i]);
T=eq([1,1,-6,2,1,1]); W=eq([0,0,1,-1,-3,3]);
f=sqrt(q*deriv(T)/T); phi=2*W^2-2*W-1; h=f/sqrt(-phi);
qw=subst(serreverse(W),q,x); hw=subst(h,q,qw); hw=subst(hw,q,x);
r=subst(q2,w,x)*deriv(deriv(hw))+subst(q1,w,x)*deriv(hw)+subst(q0,w,x)*hw;
print(valuation(r,x)," of ",80);

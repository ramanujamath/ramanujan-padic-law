allocatemem(4*10^9);
N=160; Q=q+O(q^N); E(d)=eta(subst(Q,q,q^d));
eq(D,V)=my(s=sum(i=1,#D,D[i]*V[i])/24); q^s*prod(i=1,#D,E(D[i])^V[i]);
W=eq([3,6,9,18],[1,-1,-3,3]);
E4=1+240*sum(n=1,N,sigma(n,3)*q^n)+O(q^N); Dl=eq([1],[24]); J=E4^3/Dl;
\\ find P,Q deg<=36 with Q(W)*J - P(W) = 0
d=36; Wp=vector(d+1,i,W^(i-1));
M=matrix(N-2, 2*(d+1), r,c, if(c<=d+1, polcoef(Wp[c]*J, r-2+valuation(J,q)-0, q), -polcoef(Wp[c-d-1], r-2+valuation(J,q), q)));
K=matker(M); print("kernel dim ",#K);
k=K[,1]; Qp=sum(i=1,d+1,k[i]*w^(i-1)); Pp=sum(i=1,d+1,k[d+1+i]*w^(i-1));
g=gcd(Pp,Qp); Pp/=g; Qp/=g; print(factor(Qp)); print(factor(Pp));
print("check ",valuation(subst(Qp,w,W)*J-subst(Pp,w,W),q));
write("jw_out.gp","jP=",Pp,";\njQ=",Qp,";");

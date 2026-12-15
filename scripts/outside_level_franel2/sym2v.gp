read("vops.gp");
Q2=subst(q2,v,1+e); Q1=subst(q1,v,1+e); Q0=subst(q0,v,1+e);
P=Q1/Q2; Q=Q0/Q2;
c2=3*P; c1=2*P^2+deriv(P,e)+4*Q; c0=4*P*Q+2*deriv(Q,e);
L=lcm([denominator(c2),denominator(c1),denominator(c0)]);
S=[L, L*c2, L*c1, L*c0]; S=apply(f->simplify(f),S); g=content(S); S=S/g;
print(apply(f->poldegree(f),S)); print(apply(f->valuation(f,e),S)); print(factor(S[1]));
write("sym2e.gp","S3=",S[1],";\nS2=",S[2],";\nS1=",S[3],";\nS0=",S[4],";");

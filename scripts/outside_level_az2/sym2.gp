allocatemem(4*10^9);
read("ops.gp");
\\ Sym^2 of q2 y''+q1 y'+q0 y: y'''+3P y''+(2P^2+P'+4Q) y'+(4PQ+2Q') y, P=q1/q2,Q=q0/q2
P=q1/q2; Q=q0/q2;
c3=1; c2=3*P; c1=2*P^2+deriv(P,w)+4*Q; c0=4*P*Q+2*deriv(Q,w);
den=denominator(content([c2,c1,c0]));  \\ crude
L=lcm([denominator(c2),denominator(c1),denominator(c0)]);
S=[L*c3, L*c2, L*c1, L*c0]; S=apply(f->numerator(f)/denominator(f)*1,S);
g=content(S); S=S/g;
print(apply(f->poldegree(f),S)); print(apply(f->valuation(f,w),S));
print(factor(S[1]));
write("sym2ops.gp","S3=",S[1],";\nS2=",S[2],";\nS1=",S[3],";\nS0=",S[4],";");

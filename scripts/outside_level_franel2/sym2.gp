allocatemem(4*10^9);
q2=t*(1+t)^2*(4*t-1)^2*(4*t^2+1)^2; q1=q2/t; q0=1/2+7/4*t+20*t^2+35*t^3-80*t^4+28*t^5-32*t^6;
P=q1/q2; Q=q0/q2;
c2=3*P; c1=2*P^2+deriv(P,t)+4*Q; c0=4*P*Q+2*deriv(Q,t);
L=lcm([denominator(c2),denominator(c1),denominator(c0)]);
S=[L, L*c2, L*c1, L*c0]; S=apply(f->numerator(f)/denominator(f),S); g=content(S); S=S/g;
print(apply(f->poldegree(f),S)); print(apply(f->valuation(f,t),S)); print(factor(S[1]));
write("sym2ops.gp","q2=",q2,";\nq1=",q1,";\nq0=",q0,";\nS3=",S[1],";\nS2=",S[2],";\nS1=",S[3],";\nS0=",S[4],";");

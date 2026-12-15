P2=t*(1+t)^2*(4*t-1)^2*(4*t^2+1)^2; P1=P2/t; P0=1/2+7/4*t+20*t^2+35*t^3-80*t^4+28*t^5-32*t^6;
tv=(v^2-1)/(4*v); t1=deriv(tv,v); t2=deriv(t1,v);
gl=v/(1+v^2); gll=1/(1+v^2)^2;
\\ f=g h ; f_t = (g h_v + g_v h)/t1 ; f_tt = (f_vv - t2/t1 f_v)/t1^2
\\ coefficients of h'', h', h after dividing by g
c2=subst(P2,t,tv)/t1^2;
c1=subst(P2,t,tv)*(2*gl - t2/t1)/t1^2 + subst(P1,t,tv)/t1;
c0=subst(P2,t,tv)*(gll - t2/t1*gl)/t1^2 + subst(P1,t,tv)*gl/t1 + subst(P0,t,tv);
L=lcm([denominator(c2),denominator(c1),denominator(c0)]);
r2=c2*L; r1=c1*L; r0=c0*L; g=gcd(gcd(numerator(r2),numerator(r1)),numerator(r0));
r2=simplify(r2/g); r1=simplify(r1/g); r0=simplify(r0/g);
print("types ",type(r2)," ",type(r1)," ",type(r0));
print(factor(r2)); print(factor(r1)); print(factor(r0));
print("P=q1/q2 ",factor(r1/r2));
write("vops.gp","q2=",r2,";\nq1=",r1,";\nq0=",r0,";");

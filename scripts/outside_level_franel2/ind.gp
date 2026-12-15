read("sym2ops.gp");
\\ indicial at t=u, u^2=-1/4
U=Mod(y,4*y^2+1);
sh(P)=subst(lift(subst(P,t,x+U)),y,y);
A=[S3,S2,S1,S0]; 
\\ leading: S3 ~ a3 x^3, S2 ~ a2 x^2, S1 ~ a1 x, S0 ~ a0
a=vector(4,k,my(f=subst(A[k],t,x+U)); polcoef(f,4-k,x));
print(a);
print(factor(subst(a[1]*r*(r-1)*(r-2)+a[2]*r*(r-1)+a[3]*r+a[4],y,y)));
print("valuations: ",vector(4,k,valuation(subst(A[k],t,x+U),x)));

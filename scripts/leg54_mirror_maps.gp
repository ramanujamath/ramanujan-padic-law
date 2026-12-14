\\ Mirror maps for the relations of Proposition prop:legpull (anomalous_series_draft.tex):
\\   q_x(x(w)) = -q_Domb(w)^2 for x = -w^2/((1+2w)^2(1-16w))  (Leg54 <- Domb),
\\   q_x(-w/(1-108w)) = -q_3(w)  (Leg54 <- 3F2(1/3,1/2,2/3)),  q_x(-w/(1-64w)) = -q_2(w)  (Leg32 <- 3F2(1/2,1/2,1/2)).
\\ q = x exp(y1/y0) from the Frobenius method; each printed line should be O(w^15).
\\ Usage: gp -q scripts/leg54_mirror_maps.gp
N=14;
\\ recurrence c_{n+1} = (P(n) c_n - R(n) c_{n-1})/(n+1)^3 with n -> n+e
mir(P,R)={my(c=vector(N+1),y0,y1);c[1]=1+O(e^2);c[2]=P(e)*c[1]/(1+e)^3;
 for(k=1,N-1,my(m=k+e);c[k+2]=(subst(P(n),n,m)*c[k+1]-subst(R(n),n,m)*c[k])/(m+1)^3);
 y0=sum(k=0,N,polcoef(c[k+1],0,e)*x^k)+O(x^(N+1)); y1=sum(k=0,N,polcoef(c[k+1],1,e)*x^k)+O(x^(N+1));
 x*exp(y1/y0)};
a=54;b=21;cc=729;
qx=mir(n->2*(2*n+1)*(a*n^2+a*n+b), n->4*cc*n*(4*n^2-1));
qw=mir(n->(2*n+1)*(10*n^2+10*n+4), n->64*n^3);
qw=subst(qw,x,w);
X=-w^2/((1+2*w)^2*(1-16*w))+O(w^(N+1));
print("Leg54 <- Domb:  ", subst(qx,x,X)+qw^2);
q3=mir(n->108*(n+1/2)*(n+1/3)*(n+2/3)*(n+1)^0, n->0); 
\\ hypergeometric: (n+1)^3 c_{n+1} = 108 (n+1/2)(n+1/3)(n+2/3) c_n
q3=subst(q3,x,w); print("Leg54 <- d=3:   ", subst(qx,x,-w/(1-108*w)+O(w^(N+1)))+q3);
a=32;b=12;cc=256; qx2=mir(n->2*(2*n+1)*(a*n^2+a*n+b), n->4*cc*n*(4*n^2-1));
q2=subst(mir(n->64*(n+1/2)^3, n->0),x,w); print("Leg32 <- d=2:   ", subst(qx2,x,-w/(1-64*w)+O(w^(N+1)))+q2);
quit;

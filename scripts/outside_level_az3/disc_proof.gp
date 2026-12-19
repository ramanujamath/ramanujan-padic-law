\\ AZ at 3: exact inputs for prop:BAZ3 (V constant on the pole disc; the boundary point).
\\ Run: gp -q disc_proof.gp < /dev/null   (needs jw_out.gp = j(w), h_out.gp = h(w)).
read("jw_out.gp"); read("h_out.gp");
print("j = (h+256)^3/h^2: ", numerator((Hw+256)^3/Hw^2 - jP/jQ)==0);
print("h+64 = ", factor(numerator(Hw+64)), " / ", factor(denominator(Hw+64)));
K=nfinit(y^2-3); pr=idealprimedec(K,3)[1]; oK(e)=if(e==0,10^9,nfeltval(K,lift(e),pr)/2);
red(P)=Pol(apply(c->lift(Mod(c,y^2-3)),Vec(subst(P,w,(1+y)/2+x))),x);
{fq=factor(jQ)[,1]; for(i=1,#fq, my(S=red(fq[i])); print("NP of cusp factor ",fq[i]," at w_u: ",vector(poldegree(S)+1,k,oK(Mod(polcoef(S,k-1),y^2-3)))))}
SP=red(jP); SQ=red(jQ); qv=oK(Mod(polcoef(SQ,0),y^2-3)); ju=Mod(polcoef(SP,0),y^2-3)/Mod(polcoef(SQ,0),y^2-3);
mm=vecmin(vector(37,n,oK(Mod(polcoef(SP,n-1),y^2-3)-ju*Mod(polcoef(SQ,n-1),y^2-3))+(n-1)/2));
print("ord j_u = ",oK(ju),";  on Delta_u: ord(j - j_u) >= ",mm-qv);
X1=subst(jP,w,x-1); X2=subst(jQ,w,x-1);
gv(S)=vecmin(vector(poldegree(S)+1,k,my(c=polcoef(S,k-1)); if(c==0,10^9,valuation(c,3)+(k-1)/2)));
print("val_zeta(j) = ",gv(X1)-gv(X2),"  (reduction at zeta supersingular, j = 0)");
f=w*(w+1)*(w^2-w+1); F=subst(f,w,x-1); vf=gv(F);
print("f = w(w+1)(w^2-w+1): Gauss val ",vf,", degrees in x=w+1 attaining it: ",[k-1 | k<-[1..poldegree(F)+1], polcoef(F,k-1)!=0 && valuation(polcoef(F,k-1),3)+(k-1)/2==vf]);
quit

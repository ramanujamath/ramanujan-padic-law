sq(m,S,E,K,fn)={
 my(f=y^2-m, bnf=bnfinit(f,1), P=concat(apply(p->idealprimedec(bnf,p),S)), su=bnfsunit(bnf,P), gens=concat(apply(u->lift(nfbasistoalg(bnf,u)),bnf.fu), apply(g->lift(nfbasistoalg(bnf,g)),su[1])), n=#gens, res=List());
 forvec(v=vector(n,i,if(i<=#bnf.fu,[-K,K],[-E,E])), my(x=Mod(prod(i=1,n,Mod(gens[i],f)^v[i]),f)); foreach([x,-x],xx, my(yy=lift(1-xx)); if(yy!=0, my(fa=idealfactor(bnf,yy), ok=1); for(j=1,#fa~, if(!setsearch(Set(S),fa[j,1].p), ok=0;break)); if(ok, listput(res,lift(xx))))));
 res=Set(Vec(res));
 \\ canonical orbit reps (x,1-x,1/x,...) excluding rationals
 my(h(z)=my(d=denominator(content(z+0*y))); vecmax(apply(abs,concat(Vec((z+0*y)*d),[d]))));
 my(R=Set()); foreach(res,x, if(type(x)=="t_POL"&&poldegree(x)>0, my(L=[x,1-x,1/x,1/(1-x),x/(x-1),(x-1)/x], c=vector(6,i,my(z=lift(Mod(L[i],f)));[h(z),Str(z),z])); c=vecsort(c,[1,2]); R=setunion(R,[[c[1][1],c[1][3]]])));
 R=vecsort(R,1);
 for(i=1,#R, my(z=R[i][2]+0*y, d=denominator(content(z)), nn=z*d); write(fn, Str(polcoef(nn,0,y)," ",polcoef(nn,1,y)," ",d)));
 #R
}
rm(fn)=system(Str("rm -f ",fn));

\\ scripts/g2_frobenius_identities.gp
\\ Exact identities for the proof of (G2) at all good primes (subsec:G2ss of
\\ notes/proof_sketch/anomalous_series_draft.tex, Lemma lem:G2ssid). Run: gp -q scripts/g2_frobenius_identities.gp
\\ For the four good families (a,b,c,0): the invariant form J (theta J + M^T J + J M = 0), det J = P^3,
\\ the K-prime similitude K J(1/(cw))^{-1} K^T = c w^2 J(w)^{-1}, q(e0)=0, B(e0,e1)=0, q((A,B,0)) = -B^2/P;
\\ for the six pullbacks: b(w) K = b(1/(cw)) (rho = 1) and B(1/(cw))/B(w) = -1. Every line should print 1 / PASS.
K=[1,0,0;-1,-1,0;1,2,1];
opM(a,b,c)={my(P=1-2*a*w+c*w^2,e2=-3*a*w+3*c*w^2,e1=-(a+2*b)*w+3*c*w^2,e0=-b*w+c*w^2);[0,1,0;0,0,1;-e0/P,-e1/P,-e2/P]};
th(s)=w*deriv(s,w);
findJ(a,b,c)={my(N=14,r=vector(N),f,U,J0=[0,0,1;0,-1,0;1,0,0],Ui,J);
  r[1]=1+O(v^4);
  for(n=1,N-1, my(m=n+v); r[n+1]=((2*m-1)*(a*(m-1)*m+b)*r[n] - if(n>=2,c*(m-1)^3*r[n-1],0))/m^3);
  f=vector(3,i,sum(n=0,N-1,polcoef(r[n+1],i-1,v)*w^n)+O(w^N));
  my(Uy(j)=my(cc=vector(j+1,i,f[i]),res=vector(3)); for(k=0,2, res[k+1]=cc[j+1]; cc=vector(j+1,i, th(cc[i]) + if(i>1,cc[i-1],0))); res);
  U=matrix(3,3,k,j,Uy(j-1)[k]); Ui=U^-1; J=Ui~*J0*Ui;
  J=matrix(3,3,i,j,my(s=J[i,j]); if(s==0||valuation(s,w)>=N-1,0,truncate(s)));
  J};
{for(i=1,4, my(F=[["Apery",17,5,1],["(eta)",11,5,125],["(eps)",12,4,16],["(zeta)",9,3,-27]][i],a=F[2],b=F[3],c=F[4],J=findJ(a,b,c),Ji,M=opM(a,b,c),kap);
  print(F[1],": J=",J,"  Jrel ok: ",matrix(3,3,i,j,th(J[i,j]))+M~*J+J*M==0,"  detJ=",factor(matdet(J)));
  Ji=J^-1; kap=simplify((K*subst(Ji,w,1/(c*w))*K~)[1,3]/Ji[1,3]);
  print("   kappa=",kap,"  K-similitude: ",simplify(K*subst(Ji,w,1/(c*w))*K~-kap*Ji)==0, "   q(e0)=",Ji[1,1],"  B(e0,e1)=",Ji[1,2]," q((A,B,0))=",factor([A,B,0]*Ji*[A,B,0]~)))}
fams=[["6A",17,5,1,(1-w)^2],["(10,3,9)",17,5,1,(1+w)^2],["(17,6,72)",17,5,1,1-34*w+w^2],["L5",11,5,125,1-22*w+125*w^2],["L8",12,4,16,(1+4*w)^2],["L9",9,3,-27,1-18*w-27*w^2]];
{for(i=1,#fams, my(nm=fams[i][1],c=fams[i][4],Q=fams[i][5],L=w*deriv(Q,w)/Q,Ap=A+B*(L/2)/(1-L),Bp=B/(1-L),
   bx=[Ap,Bp,0]*K, bs=subst([Ap,Bp,0],w,1/(c*w)), rho=simplify(bx[2]/bs[2]), ok=simplify(bx-rho*bs)==0,
   J=findJ(fams[i][2],fams[i][3],c),Ji=J^-1,kap=simplify((K*subst(Ji,w,1/(c*w))*K~)[1,3]/Ji[1,3]),
   lhs=simplify(-c*w^2/(kap*rho)), rhs=simplify(subst(Bp,w,1/(c*w))/Bp));
   print(nm,": rho=",rho," (bK'=rho b(x*): ",ok,")  -c x^2/(kappa rho)=",lhs,"  B'(x*)/B'(x)=",rhs,"  equal: ",simplify(lhs-rhs)==0))}
quit;

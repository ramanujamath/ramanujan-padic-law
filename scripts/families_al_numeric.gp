\\ Task F: numerical identification (60 digits) of the action on t of the modular involutions of the C-families,
\\ with g|W/g and x(W)/x. Exact checks of the resulting maps: scripts/families_al.gp.  Usage: gp -q scripts/families_al_numeric.gp
default(realprecision,80);
eta1(tau,d)=eta(d*tau,1);
\\ families on X0(N0) in tau' coordinate: [name, N0, (a,b,c), t(tau), f(tau)]
{tq(nm,tau)=if(nm=="6A", eta1(tau,1)^3*eta1(tau,6)^9/(eta1(tau,2)^3*eta1(tau,3)^9),
  nm=="C", eta1(tau,1)^4*eta1(tau,6)^8/(eta1(tau,2)^8*eta1(tau,3)^4),
  nm=="L8", eta1(tau,1)^4*eta1(tau,4)^2*eta1(tau,8)^4/eta1(tau,2)^10,
  nm=="F", -eta1(tau,2)*eta1(tau,6)^5/(eta1(tau,1)^5*eta1(tau,3)),
  nm=="L9", -eta1(tau,9)^3/eta1(tau,1)^3,
  nm=="L5", my(qq=exp(2*Pi*I*tau)); qq*prod(n=1,400, (1-qq^n)^(5*kronecker(n,5))) );}
{abc(nm)=if(nm=="6A",[7,2,-8],nm=="C",[10,3,9],nm=="L8",[12,4,32],nm=="F",[17,6,72],nm=="L9",[9,3,27],nm=="L5",[11,3,-1]);}
xx(nm,tau)=my(t=tq(nm,tau),v=abc(nm)); t*(1-v[1]*t+v[3]*t^2)/(1-v[3]*t^2)^2;
default(realprecision,60);
\\ g(tau) from t: g = 2 N(t) (theta t)^2 / ( t (1-a t+c t^2)(1-c t^2)^2 )
Npol(nm)=my(v=abc(nm),a=v[1],c=v[3],x=t*(1-a*t+c*t^2)/(1-c*t^2)^2); my(n=numerator(deriv(x,t))); n/polcoef(n,0);
thet(nm,tau)=my(h=1e-25); (tq(nm,tau+h)-tq(nm,tau-h))/(2*h)/(2*Pi*I);
gg(nm,tau)=my(v=abc(nm),a=v[1],c=v[3],T=tq(nm,tau),th=thet(nm,tau)); 2*subst(Npol(nm),t,T)*th^2/(T*(1-a*T+c*T^2)*(1-c*T^2)^2);
act(M,tau)=(M[1,1]*tau+M[1,2])/(M[2,1]*tau+M[2,2]);
slash(nm,M,tau)=my(d=matdet(M)); d^2*(M[2,1]*tau+M[2,2])^(-4)*gg(nm,act(M,tau));
\\ fit mobius t -> (A t + B)/(C t + D) from 4 sample points
fitmob(nm,M)={my(pts=[0.11+0.71*I,-0.23+0.52*I,0.31+0.93*I,0.05+0.44*I],TT=vector(4),SS=vector(4));
 for(k=1,4,TT[k]=tq(nm,pts[k]);SS[k]=tq(nm,act(M,pts[k])));
 foreach([4,3,2,1],nz, my(idx=setminus([1,2,3,4],[nz]), Mt=matrix(3,3,r,cc, my(row=[TT[r],1,-SS[r]*TT[r],-SS[r]]); row[idx[cc]]), rhs=vector(3,r,-[TT[r],1,-SS[r]*TT[r],-SS[r]][nz])~, sol, v=vector(4));
   if(abs(matdet(Mt))<1e-30, next); sol=matsolve(Mt,rhs); v[nz]=1; for(cc=1,3,v[idx[cc]]=sol[cc]);
   my(res=(v[1]*TT[4]+v[2])-SS[4]*(v[3]*TT[4]+v[4])); if(abs(res)<1e-15, return(apply(z->if(abs(imag(z))<1e-20,bestappr(real(z),10^6),z),v))));
 "nofit"}
xx2(nm,T)=my(v=abc(nm)); T*(1-v[1]*T+v[3]*T^2)/(1-v[3]*T^2)^2;
{doit(nm,Ms,names)=my(tau0=0.13+0.61*I);
 print("== ",nm);
 for(k=1,#Ms, my(M=Ms[k],f=fitmob(nm,M),r=slash(nm,M,tau0)/gg(nm,tau0), xr=xx(nm,act(M,tau0))/xx(nm,tau0));
  print(names[k],": t-> ",f, "  g|W/g=",round(real(r)*1e8)/1e8," ",round(imag(r)*1e8)/1e8,"  x(W)/x=",round(real(xr)*1e6)/1e6," ",round(imag(xr)*1e6)/1e6))}
doit("C",[[2,1;6,4],[3,1;6,3],[0,-1;6,0]],["W2","W3","W6"]);
doit("6A",[[2,1;6,4],[3,1;6,3],[0,-1;6,0]],["W2","W3","W6"]);
doit("F",[[2,1;6,4],[3,1;6,3],[0,-1;6,0]],["W2","W3","W6"]);
doit("L8",[[0,-1;8,0],[1,1/2;0,1]*2],["W8","T1/2"]);
doit("L5",[[0,-1;5,0],[3,1;5,2]],["W5","<2>"]);
doit("L9",[[0,-1;9,0],[3,-2;9,-3],[6,-5;9,-6],[3,1;0,3]],["W9","TW9T-1","T2W9T-2","T1/3"]);
doit("L8",[[4,-3;8,-4],[0,-1;8,0]*[4,-3;8,-4]],["m=TW8T^-1","W8*m"]);
doit("L5",[[0,-1;5,0]*[3,1;5,2]],["W5<2>"]);
quit;

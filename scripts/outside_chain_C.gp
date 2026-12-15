\\ C (Eichler-integral value mod p, via Q_p/H) against the anomaly X_p and the fitted r_p, for the nine outside-family series.
\\ Run: gp -q -s 4G < scripts/outside_chain_C.gp ; then python3 scripts/outside_chain_C.py
\\ Output rows [p, k, deg_violation, C, X_p, r_p] (r_p=-1 if undefined) in data/anomalous/outside/chain/C_vs_X.txt; C = B z Q_p(z)/H(z).
read("scripts/outside_chain_common.gp");
\\ series: [famidx, z, A, B, D, coefs as list [[type, data, c]]]  type 0: rational prime l; type 1: [u,v,w] alpha=(u+v sqrt m)/w
L = [[6,2,-64,4],[13,4,-27,3],[14,6,192,-12]];
{S = [[1,-1/20,1,3,-4,[[1,[2,1,1],3/2]]], [1,1/36,1,4,-15,[[1,[1,1,2],6]]], [1,1/196,11,60,-7,[[1,[1,1,2],-12]]], [1,1/1296,9,65,-8,[[1,[1,1,1],3]]], [1,1/5776,47,408,-95,[[1,[7787,-261,1],1]]],
     [2,1/125,4,21,-4,[[1,[2,1,1],3]]], [3,1/36,3,20,-3,[[0,2,6],[0,3,-6]]], [3,1/144,15,88,-3,[[0,2,-12],[0,3,6]]], [3,1/2916,789,6380,-3,[[0,2,42],[0,3,-30]]]];}
NN = 330;
R = vector(3, i, famg(L[i], NN));
fq(l,p) = ((Mod(l,p^2)^(p-1)-1)/1);
fermat(l,p) = lift(Mod(lift(Mod(l,p^2)^(p-1))-1, p^2))/p;
{blog(u,v,w,m,p) = my(M=p^2, a=Mod(Mod(u,M)+Mod(v,M)*'y, 'y^2-m), r=a^(p^2-1), r0=polcoeff(lift(r),0), r1=polcoeff(lift(r),1), wi=Mod(w,M)^(-(p^2-1)));
  if(w%p==0 || (u^2-m*v^2)%p==0, return(oo)); r1 = lift(r1*wi); r1/p;}
{rp(cf, D, p) = my(m = if(D%4==0, D/4, D), t=0, b);
  foreach(cf, e, if(denominator(e[3])%p==0, return(oo));
    if(e[1]==0, t += e[3]*fermat(e[2],p), b = blog(e[2][1],e[2][2],e[2][3],m,p); if(b==oo, return(oo)); t += e[3]*b));
  Mod(t,p);}
{
forprime(p=11, 270,
  for(k=1,#S, my(sr=S[k], i=sr[1], v=L[i], z=sr[2], A=sr[3], B=sr[4], D=sr[5], F0=R[i][1], xq=R[i][2], g=R[i][4], N=p+60, P, Pz, qx, fq_, H, s, Q, Cz, Sp, Xp, rr, chi);
    Pz = 1 - 2*v[1]*z + v[3]*z^2;
    if(valuation(z,p)!=0 || valuation(Pz,p)!=0 || B%p==0 || v[3]%p==0, next);
    H = sum(n=0,p-1, Mod(polcoeff(F0,n),p)*x^n);
    if(subst(H,x,Mod(z,p))==0, next);
    qx = serreverse(xq + O(x^N));
    fq_ = sum(n=1,N-1, if(n%p, Mod(polcoeff(g,n),p)/n^2, 0)*x^n) + O(x^N);
    fq_ = subst(fq_, x, qx*Mod(1,p));
    s = sqrt(Mod(1,p)*(1 - 2*v[1]*x + v[3]*x^2) + O(x^N));
    Q = fq_/s*H;
    Q = truncate(Q); \\ check polynomial degree
    my(dg = -1); for(n=p-1, N-2, if(polcoeff(Q,n)!=0, dg=n)); 
    Qp = sum(n=0,p-2, polcoeff(Q,n)*x^n);
    Cz = B*z*subst(Qp,x,Mod(z,p))/subst(H,x,Mod(z,p));
    chi = kronecker(D,p);
    Sp = sum(n=0,p-1, Mod((A+B*n)*polcoeff(F0,n)*z^n, p^3));
    Xp = chi*(lift(Sp) - A*chi*p); if(Xp%p^2, print("  S_p not 0 mod p^2 at ", p, " ", z)); Xp = Mod(Xp/p^2, p);
    rr = rp(sr[6], D, p);
    write("data/anomalous/outside/chain/C_vs_X.txt", [p, k, dg, lift(Cz), lift(Xp), if(rr==oo,-1,lift(rr))]));
);
}
\q

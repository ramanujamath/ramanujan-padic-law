"""L8: the deformed Lucas values A_m = r_{mp}(pv), through rho_{mp}(pv), modulo (p^3, v^3) and (p^4, v^3), m = 1, 2, 3.
With t_lam(n,k) the summand of T^(lam)_n (Lemma lem:interpL8: rho_n == 2T^(1/2)_n - T^(0)_n mod v^3), nu_lam(m,j) the
deformed-Jacobsthal exponent of t_lam(m,j) (S(M,w) = sum_{b<M}(b+w)(b+w+1), Lemma lem:defjac4), B = B_{p-3}:
 (i)  mod (p^3,v^3): rho_{mp}(pv) == 2T^(1/2)_m - T^(0)_m + (u_p - u_1)(m+v)^2 rho_{m-1}(v);
 (ii) mod (p^4,v^3): the residual of (i) (with u_p - u_1 exact) equals
      p^3 [ -(5/6)B N_m + (40/3)B Th^(1/2)_m - (20/3)B Th^(0)_m + K_p Psi_m ],
      N_m = sum_j (2 t_{1/2}(m,j) nu_{1/2}(m,j) - t_0(m,j) nu_0(m,j)),  Th^(lam)_m = (m+v)^2 sum_j t_lam(m-1,j),
      Psi_m = (m+v)^2 [ -4 sum_j t_{1/2}(m-1,j)(j+v/2) + (m-1+v) sum_j t_0(m-1,j) ],
      with one constant K_p in F_p per prime (solved from one coefficient, checked on the other eight).
 (iii) K_p == -3 B - X_p, X_p = p^-3 sum_{r=1}^{p-1} C(p,r)C(2r,r)C(2p-2r,p-r)(p(H_p - 3H_r + 2H_{2r}) - 2)   (the m = 1, v^1 coefficient);
 (iv)  K_p == -(15/2) B - (5/2) S2H - 5 K0 q_p(2),  S2H = sum_{r<=(p-1)/2} C(2r,r)^2 16^-r H_r / r^2,  K0 = (u_p - u_1)/p^2   (fitted).
Prints per prime: (i) ok, K_p, number of the nine coefficients that agree.  Run: python3 -I scripts/l8_deformed_lucas_p4.py [PMAX]"""

import sympy as sp, sys
# truncated power series in v mod v^3 with Fraction coefficients
from fractions import Fraction as Fr
D=3
def T(*c): return tuple([Fr(x) for x in c]+[Fr(0)]*(D-len(c)))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def mul(a,b): return tuple(sum(a[i]*b[k-i] for i in range(k+1)) for k in range(D))
def inv(a):
    b=[1/a[0]]+[Fr(0)]*(D-1)
    for k in range(1,D): b[k]=-sum(a[i]*b[k-i] for i in range(1,k+1))/a[0]
    return tuple(b)
def sc(a,k): return tuple(x*k for x in a)
def lin(c0,c1): return T(c0,c1)   # c0 + c1 v
a,b,c=12,4,32
def rho_seq(N,scale):  # rho_n(scale*v), n<=N
    R=[T(1)]
    for n in range(1,N+1):
        nv=lin(n,scale); nv1=lin(n-1,scale)
        rhs=mul(add(sc(mul(nv,nv),a),add(sc(nv,-a),T(b))),R[n-1])
        if n>=2: rhs=sub(rhs,sc(mul(mul(nv1,nv1),R[n-2]),c))
        R.append(mul(rhs,inv(mul(nv,nv))))
    return R
def G(cc,n,scale=1):  # Gamma_c(n;v) = prod (i + c v)
    r=T(1)
    for i in range(1,n+1): r=mul(r,lin(i,cc*scale))
    return r
def tl(lam,n,k):   # summand of T^(lam)_n(v)
    num=mul(mul(G(1,n),G(2*lam,2*k)),G(2-2*lam,2*n-2*k))
    den=mul(mul(G(lam,k),G(1-lam,n-k)),mul(mul(G(lam,k),G(lam,k)),mul(G(1-lam,n-k),G(1-lam,n-k))))
    return mul(num,inv(den))
def S(M,w):  # w = (w0, w1) linear in v: S(M,w)= sum_{b<M}(b+w)(b+w+1)
    r=T(0)
    for bb in range(M):
        x=lin(bb+w[0],w[1]); r=add(r,mul(x,add(x,T(1))))
    return r
def red(x,M): return [ (Fr(q).numerator*pow(Fr(q).denominator,-1,M))%M for q in x]
import math
H=Fr(1,2)
def zag_u(p):
    u=[1,4]
    for n in range(1,p+1): u.append(((12*n*n+12*n+4)*u[n]-32*n*n*u[n-1])//(n+1)**2)
    return u
if __name__=="__main__":
    PMAX=int(sys.argv[1]) if len(sys.argv)>1 else 110
    tot_ok=0; tot=0; cf1=0; cf2=0
    for p in sp.primerange(11,PMAX):
        M4=p**4; Bq=sp.bernoulli(p-3); B=Bq.p*pow(Bq.q,-1,p)%p
        u=zag_u(p); K0=Fr(u[p]-u[1],p**2)
        R=rho_seq(3*p,p); Rm=rho_seq(3,1)
        e=[]; base=[]; psi=[]
        for m in (1,2,3):
            main=T(0); N=T(0); th={H:T(0),Fr(0):T(0)}; ps1=T(0); ps0=T(0)
            for j in range(m+1):
                for lam,w in ((H,2),(Fr(0),-1)):
                    t=tl(lam,m,j)
                    nu=add(add(sub(sub(S(m,(0,1)),S(j,(0,lam))),S(m-j,(0,1-lam))),sub(S(2*j,(0,2*lam)),sc(S(j,(0,lam)),2))),sub(S(2*m-2*j,(0,2-2*lam)),sc(S(m-j,(0,1-lam)),2)))
                    main=add(main,sc(t,w)); N=add(N,sc(mul(t,nu),w))
            for j in range(m):
                th[H]=add(th[H],tl(H,m-1,j)); th[Fr(0)]=add(th[Fr(0)],tl(Fr(0),m-1,j))
                ps1=add(ps1,mul(tl(H,m-1,j),lin(j,H)))
            mv2=mul(lin(m,1),lin(m,1))
            Psi=mul(mv2,add(sc(ps1,-4),mul(lin(m-1,1),th[Fr(0)])))
            E=sub(sub(R[m*p],main),sc(mul(mv2,Rm[m-1]),K0*p**2))
            Er=red(E,M4)
            ok3=all(x%p**3==0 for x in Er)
            known=add(add(sc(N,Fr(-5,6)*B),sc(mul(mv2,th[H]),Fr(40,3)*B)),sc(mul(mv2,th[Fr(0)]),Fr(-20,3)*B))
            e+= [(x//p**3)%p for x in Er]; base+=red(known,p); psi+=red(Psi,p)
        # solve K_p from the first coefficient with psi != 0
        i0=next(i for i in range(9) if psi[i]%p)
        Kp=(e[i0]-base[i0])*pow(psi[i0],-1,p)%p
        agree=sum(1 for i in range(9) if (base[i]+Kp*psi[i]-e[i])%p==0)
        tot+=1; tot_ok+=(agree==9 and ok3)
        # closed forms for K_p
        Hh=[Fr(0)]
        for i in range(1,2*p+1): Hh.append(Hh[-1]+Fr(1,i))
        X=sum(Fr(math.comb(p,r)*math.comb(2*r,r)*math.comb(2*p-2*r,p-r))*(p*(Hh[p]-3*Hh[r]+2*Hh[2*r])-2) for r in range(1,p))/p**3
        f1=(-3*Fr(Bq.p,Bq.q)-X); f1=f1.numerator*pow(f1.denominator,-1,p)%p
        h=(p-1)//2
        S2H=sum(Fr(math.comb(2*r,r)**2,16**r)/r**2*Hh[r] for r in range(1,h+1))
        q2=((pow(2,p-1,p*p)-1)//p)%p; k0=((u[p]-u[1])//p**2)%p
        f2=(Fr(-15,2)*B-Fr(5,2)*S2H-5*k0*q2); f2=f2.numerator*pow(f2.denominator,-1,p)%p
        cf1+=(f1==Kp); cf2+=(f2==Kp)
        print(p,'(i) ok' if ok3 else '(i) FAILS','K_p =',Kp,'agree',agree,'/ 9','| -3B-X_p:',f1==Kp,'| -15B/2-5S2H/2-5K0q2:',f2==Kp)
    print('all nine coefficients at',tot_ok,'of',tot,'primes; K_p = -3B - X_p at',cf1,'; K_p = -(15/2)B - (5/2)S2H - 5 K0 q2 at',cf2)

"""L8 at 1/64, split primes: the truncation defect D_p = S_p - T_p^(4)/alpha against the change of Frobenius lift at t0
(t1 with x(t1) = x(t0)^p, t1 == t0^p mod p): prints (p, t0 mod p, -, (t1-t0^p)/p, (y(t1)-y0^p)/p, D_p/p^2, q_p(2)) mod p.
D_p/p^2 == -chi_{-4}(p) q_p(2) at every root; it is not a cubic-in-t0 multiple of either lift-change quantity (scripts/l8_64_lift_change_fit.py)."""
import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from l8_64_quartic_good_side import roots_mod, QUART
import sympy as sp
from math import comb
X=sp.symbols('X')
def zagS(p,M):
    u=[1,4]
    for n in range(1,p-1): u.append(((12*n*n+12*n+4)*u[n]-32*n*n*u[n-1])*pow((n+1)**2,-1,M)%M)
    return sum((6*n+1)*comb(2*n,n)*u[n]*pow(64,-n,M) for n in range(p))%M
def pe(coeffs,v,M): return sum(c*pow(v,i,M) for i,c in enumerate(coeffs))%M
out=[]
for p in sp.primerange(23,900):
    if p%24 not in (1,23): continue
    E=5; M=p**E; M4=p**4
    S=zagS(p,M4)
    c=pow(64,p,M)
    g=sp.Poly(c*X*(1-4*X)*(1-8*X)-(1-32*X**2)**2,X); gc=[int(v)%M for v in reversed(g.all_coeffs())]
    gd=[i*gc[i]%M for i in range(1,len(gc))]
    for t0 in roots_mod(QUART,p,E):
        den=(32*t0*t0-16*t0+1)*(32*t0*t0-8*t0+1)%M
        if den%p==0: continue
        if (32*t0*t0-1)*(11264*t0**4-3840*t0**3+192*t0*t0+24*t0-1)%p==0: continue
        a=(32*t0*t0-1)*(11264*t0**4-3840*t0**3+192*t0*t0+24*t0-1)*pow(den,-1,M)%M
        b=6*(32*t0*t0-1)**2*(128*t0*t0-32*t0+1)*pow(den,-1,M)%M
        Y=lambda t: t*(1-4*t)*(1-8*t)**2%M
        y0=Y(t0)
        T=sum((a+b*k)*comb(2*k,k)**3*pow(y0,k,M) for k in range(p))%M
        D=(S-T*pow(a,-1,M4))%M4
        t1=pow(t0,p,M)
        for _ in range(10): t1=(t1-pe(gc,t1,M)*pow(pe(gd,t1,M),-1,M))%M
        eps=((t1-pow(t0,p,M))%M)
        dely=((Y(t1)-pow(y0,p,M))%M)
        q2=((pow(2,p-1,p*p)-1)//p)%p
        out.append((p,t0%p,eps%p**2==0, (eps//p)%p, (dely//p)%p, (D//p**2)%p if D%p**2==0 else 'x', q2))
for r in out[:12]: print(r)
import pickle; pickle.dump(out,open('/tmp/l8_64_lift.pkl','wb'))

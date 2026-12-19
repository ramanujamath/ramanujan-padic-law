import sys; sys.path.insert(0,'.')
from fp import solve_mod, ratrec
import sympy as sp
def polyLi(d,a,b,p,inv):
    """coeffs (deg<p... up to p-1) of sum_{k<p} (a+bx)^k/k^d mod p"""
    res=[0]*p; pw=[1]
    for k in range(1,p):
        new=[0]*(len(pw)+1)
        for t,c in enumerate(pw):
            new[t]=(new[t]+c*a)%p; new[t+1]=(new[t+1]+c*b)%p
        pw=new; c=pow(inv[k],d,p)
        for t,cc in enumerate(pw): res[t]=(res[t]+cc*c)%p
    return res
def Phi_poly(y,p,inv):
    """sum_{0<j<k<p} x^k y^j/(kj) as coeff list"""
    res=[0]*p; inner=0; yj=1
    for k in range(1,p):
        res[k]=inner*inv[k]%p
        yj=yj*y%p; inner=(inner+yj*inv[k])%p
    return res
for p in [101,109,113]:
    inv=[0]+[pow(k,-1,p) for k in range(1,p)]
    r=sp.sqrt_mod(-1,p)
    for y,name in [(r,'i'),(p-r,'-i'),(p-1,'-1')]:
        c=y*pow(y-1,-1,p)%p
        basis={'L2(1-x)':polyLi(2,1,p-1,p,inv),'L2(c(1-x))':polyLi(2,c,(-c)%p,p,inv),
               'L1(xy)':polyLi(1,0,y,p,inv),'L1(1-c(1-x))':polyLi(1,(1-c)%p,c,p,inv),'L1(x)':polyLi(1,0,1,p,inv),
               'const':[1]+[0]*(p-1)}
        names=list(basis); rows=[[basis[n][t] for n in names] for t in range(p)]
        sol,piv=solve_mod(rows,Phi_poly(y,p,inv),p)
        if sol is None: print(p,name,'no fit'); continue
        # express coefficients as a + b*r
        print(p,name,{n:sol[k] for k,n in enumerate(names) if sol[k]})

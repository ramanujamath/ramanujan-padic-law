import sys; sys.path.insert(0,'.')
from fp import solve_mod
from phi import polyLi
import sympy as sp
def T_poly(y,p,inv):
    """sum_{0<j<k<p} x^k y^j/(k j^2)"""
    res=[0]*p; inner=0; yj=1
    for k in range(1,p):
        res[k]=inner*inv[k]%p
        yj=yj*y%p; inner=(inner+yj*inv[k]*inv[k])%p
    return res
for p in [101,109]:
    inv=[0]+[pow(k,-1,p) for k in range(1,p)]
    r=sp.sqrt_mod(-1,p)
    for y,name in [(p-1,'-1'),(r,'i'),(p-r,'-i')]:
        c=y*pow(y-1,-1,p)%p; omc=(1-c)%p
        B={'L3(1-x)':polyLi(3,1,p-1,p,inv),'L3(c(1-x))':polyLi(3,c,(-c)%p,p,inv),'L3((1-c)(1-yx))':polyLi(3,omc,(-omc*y)%p,p,inv),
           'L3(x)':polyLi(3,0,1,p,inv),'L3(xy)':polyLi(3,0,y,p,inv),'L3(1-xy)':polyLi(3,1,(-y)%p,p,inv),
           'L2(x)':polyLi(2,0,1,p,inv),'L2(xy)':polyLi(2,0,y,p,inv),'L2(1-x)':polyLi(2,1,p-1,p,inv),'L2(c(1-x))':polyLi(2,c,(-c)%p,p,inv),
           'L1(x)':polyLi(1,0,1,p,inv),'L1(xy)':polyLi(1,0,y,p,inv),'const':[1]+[0]*(p-1)}
        names=list(B); rows=[[B[n][t] for n in names] for t in range(p)]
        sol,piv=solve_mod(rows,T_poly(y,p,inv),p)
        print(p,name,'fit' if sol is not None else 'no fit', {n:sol[k] for k,n in enumerate(names) if sol and sol[k]} if sol else '')

import sys; sys.path.insert(0,'.')
from fp import solve_mod
from phi import polyLi
from phi12 import T_poly
import sympy as sp
def pmul(a,b,p):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%p
    return r
def polyT12(a,b,p,inv):
    """sum_{j<k} (a+bx)^k/(k j^2)"""
    res=[0]*p; pw=[1]; H2=0
    for k in range(1,p):
        new=[0]*(len(pw)+1)
        for t,c in enumerate(pw): new[t]=(new[t]+c*a)%p; new[t+1]=(new[t+1]+c*b)%p
        pw=new; c=inv[k]*H2%p
        for t,cc in enumerate(pw): res[t]=(res[t]+cc*c)%p
        H2=(H2+inv[k]*inv[k])%p
    return res
for p in [61,73]:
    inv=[0]+[pow(k,-1,p) for k in range(1,p)]
    r=sp.sqrt_mod(-1,p)
    for y,name in [(p-1,'-1'),(r,'i')]:
        c=y*pow(y-1,-1,p)%p; omc=(1-c)%p
        args={'x':(0,1),'xy':(0,y),'1-x':(1,p-1),'c(1-x)':(c,(-c)%p),'(1-c)(1-yx)':(omc,(-omc*y)%p),'1-xy':(1,(-y)%p)}
        B={}
        for an,(a,b) in args.items():
            B['L3('+an+')']=polyLi(3,a,b,p,inv); B['T12('+an+')']=polyT12(a,b,p,inv)
        L1={an:polyLi(1,*args[an],p,inv) for an in ('x','xy')}
        L2={an:polyLi(2,*args[an],p,inv) for an in args}
        for a1 in L1:
            for a2 in L2: B[f'L1({a1})L2({a2})']=pmul(L1[a1],L2[a2],p)
        for an in args: B['L2('+an+')']=L2[an]
        for an in L1: B['L1('+an+')']=L1[an]
        B['L1(x)^2']=pmul(L1['x'],L1['x'],p); B['L1(x)L1(xy)']=pmul(L1['x'],L1['xy'],p); B['L1(xy)^2']=pmul(L1['xy'],L1['xy'],p)
        for n in [k for k in list(B) if k.startswith('L3(') or k.startswith('T12(') or k.startswith('L2(')]:
            B['x^p*'+n]=[0]*p+B[n]
        B['const']=[1]; B['x^p']=[0]*p+[1]
        D=3*p
        names=list(B); rows=[[ (B[n][t] if t<len(B[n]) else 0) for n in names] for t in range(D)]
        tgt=T_poly(y,p,inv)+[0]*(2*p)
        sol,piv=solve_mod(rows,tgt,p)
        print(p,name,len(names),'fit' if sol is not None else 'no fit', {n:sol[k] for k,n in enumerate(names) if sol and sol[k]} if sol else '',flush=True)

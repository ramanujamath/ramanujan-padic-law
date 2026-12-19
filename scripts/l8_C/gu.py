import sys; sys.path.insert(0,'.')
from orbit2 import *
from orbitcheck import outside_val as ov0, g_rr, gz
from fcmzv import gmul, zval
from math import comb
def U_val(z,p):
    inv=[0]+[pow(k,-1,p) for k in range(1,p)]; i2=inv[2]
    c=[0]*p
    for k in range(1,p):
        w=pow(i2,k,p)*inv[k]*inv[k]%p
        for n in range(0,k+1):
            c[n]=(c[n]+comb(k,n)*(-1)**n*w)%p
    x=gz(z,p); xk=(1,0); tot=(0,0)
    for n in range(1,p):
        xk=gmul(xk,x,p); tot=((tot[0]+xk[0]*c[n]*inv[n])%p,(tot[1]+xk[1]*c[n]*inv[n])%p)
    return tot
def outside_val(key,p):
    if key[0]=='U': return U_val(key[1],p)
    return ov0(key,p)
import orbitcheck; orbitcheck.outside_val=outside_val
def gu_rels(pm):
    zp,inv,om=pts(pm); ip=1 if pm==1 else -1
    R=[]
    q={k:Fraction(-1,2)*v for k,v in prodw([((1,2),)]).items()}
    for z,e in (('i',1),('-i',3)):
        d=defaultdict(Fraction)
        # G(x) = zeta(2,1;x,-1)+zeta(3;-x) ; relation G + T12(1-x) + B + 2U(x) + 2 q L2(x) - L3(-x) = 0
        d[((2,e),(1,2))]+=1; d[((3,(e+2)%4),)]+=1
        for k,v in sym('T12',om[z]).items(): d[k]+=v
        d[((2,0),(1,0))]+=1; d[('U',z)]+=2
        for k,v in prodw([((1,2),),((2,e),)]).items(): d[k]+=2*Fraction(-1,2)*v
        d[((3,(e+2)%4),)]-=1
        R.append(d)
    # (U1): (1-i^p)U(i)+(1+i^p)U(-i) + q(L2(i)+L2(-i)) + sum_{y=+-i} zeta(2,1;y,1) = 0
    d=defaultdict(Fraction)
    d[('U','i')]=(1,-ip); d[('U','-i')]=(1,ip)
    for e in (1,3):
        for k,v in prodw([((1,2),),((2,e),)]).items(): d[k]=d.get(k,0)+Fraction(-1,2)*v
        d[((2,e),(1,0))]=d.get(((2,e),(1,0)),0)+1
    R.append(d)
    return R
def toPrel(d):
    out=defaultdict(int)
    for k,c in d.items():
        cc=gq(*c) if isinstance(c,tuple) else gq(c)
        out[k]=(out[k]+cc)%P
    return {k:v for k,v in out.items() if v}
if __name__=='__main__':
    from orbitcheck import relcheck
    for pm in (1,3):
        rels=[toPrel(d) for d in gu_rels(pm)]
        for p in [q for q in [13,17,29,11,19,23] if q%4==pm]:
            print(pm,p,[relcheck(r,p) for r in rels])

import sys; sys.path.insert(0,'.')
from orbit2 import *
from fcmzv import gmul, zval
def gz(z,p):
    a,b={'i':(0,1),'-i':(0,-1),'1-i':(1,-1),'1+i':(1,1),'(1+i)/2':(Fraction(1,2),Fraction(1,2)),'(1-i)/2':(Fraction(1,2),Fraction(-1,2))}[z]
    f=lambda r: Fraction(r).numerator*pow(Fraction(r).denominator,-1,p)%p
    return (f(a),f(b))
def outside_val(key,p):
    kind,z=key; x=gz(z,p); inv=[0]+[pow(k,-1,p) for k in range(1,p)]
    xk=(1,0); tot=(0,0); H=0; H2=0
    for k in range(1,p):
        xk=gmul(xk,x,p)
        if kind=='L3': c=pow(inv[k],3,p)
        elif kind=='T12': c=inv[k]*H2%p      # sum_{j<k} 1/(k j^2)
        elif kind=='P': c=(H+inv[k])*inv[k]*inv[k]%p
        tot=((tot[0]+xk[0]*c)%p,(tot[1]+xk[1]*c)%p)
        H=(H+inv[k])%p; H2=(H2+inv[k]*inv[k])%p
    return tot
def check(pm,rels,primes):
    import sympy as sp
    bad=0
    for p in primes:
        if p%4!=pm: continue
        Ip=sp.sqrt_mod(-1,p)
        # map F_P coefficient back? coefficients are in F_P with I; need Gaussian rational form -> recompute: instead evaluate relation numerically by mapping value (a+bi) -> a+b*I in F_P? no: different fields.
    return bad
from lll import lll
_rc={}
def g_rr(c):
    if c in _rc: return _rc[c]
    rows=[[1,0,0,1*2**80],[0,1,0,I*2**80],[0,0,1,(-c%P)*2**80],[0,0,0,P*2**80]]
    for r in lll(rows):
        if r[3]==0 and r[2]!=0:
            v=(Fraction(r[0],r[2]),Fraction(r[1],r[2])); _rc[c]=v; return v
def relcheck(rel,p):
    tot=(0,0)
    for k,c in rel.items():
        a,b=g_rr(c); fa=a.numerator*pow(a.denominator,-1,p)%p; fb=b.numerator*pow(b.denominator,-1,p)%p
        if isinstance(k,tuple) and isinstance(k[0],str): v=outside_val(k,p)
        else: v=zval(k,p)
        t=gmul((fa,fb),v,p); tot=((tot[0]+t[0])%p,(tot[1]+t[1])%p)
    return tot
if __name__=='__main__':
    for pm in (1,3):
        rels=orbit_rels(pm)+landen_rels(pm)
        for p in [q for q in [13,17,29,37,41,11,19,23,31,43] if q%4==pm]:
            res=[relcheck(r,p) for r in rels]
            print(pm,p,'orbit bad',sum(1 for x in res[:len(orbit_rels(pm))] if x!=(0,0)),'landen bad',sum(1 for x in res[len(orbit_rels(pm)):] if x!=(0,0)))

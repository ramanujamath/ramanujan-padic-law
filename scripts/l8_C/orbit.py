import sys; sys.path.insert(0,'.')
from core import *
import io,contextlib
from fractions import Fraction
# Gaussian rationals as (a,b) Fractions -> F_P
def gq(a,b=0):
    a=Fraction(a); b=Fraction(b)
    return (a.numerator*pow(a.denominator,-1,P) + b.numerator*pow(b.denominator,-1,P)*I)%P
def pts(pm):
    ip=1 if pm==1 else -1   # i^p = ip * i
    # points as labels; value of z^p mod p as Gaussian rational
    zp={'i':(0,ip),'-i':(0,-ip),'1-i':(1,-ip),'1+i':(1,ip),'(1+i)/2':(Fraction(1,2),Fraction(ip,2)),'(1-i)/2':(Fraction(1,2),Fraction(-ip,2))}
    inv={'i':'-i','-i':'i','1-i':'(1+i)/2','(1+i)/2':'1-i','1+i':'(1-i)/2','(1-i)/2':'1+i'}
    one_minus={'i':'1-i','1-i':'i','-i':'1+i','1+i':'-i','(1+i)/2':'(1-i)/2','(1-i)/2':'(1+i)/2'}
    return zp,inv,one_minus
EIDX={'i':1,'-i':3}
def sym(kind,z):
    if z in EIDX:
        e=EIDX[z]
        if kind=='L3': return {((3,e),):1}
        if kind=='T12': return {((1,e),(2,0)):1}
        if kind=='P': return {((2,e),(1,0)):1, ((3,e),):1}
    return {(kind,z):1}
def lin(*terms):
    out=defaultdict(int)
    for c,d in terms:
        for k,v in d.items(): out[k]=(out[k]+c*v)%P
    return {k:v for k,v in out.items() if v}
B={((2,0),(1,0)):1}
def orbit_rels(pm):
    zp,inv,om=pts(pm); R=[]
    for z in zp:
        c=gq(*zp[z]); y=inv[z]
        R.append(lin((1,sym('P',z)),(-1,sym('L3',z)),(-1,B),(-1,sym('T12',om[z]))))       # (a)
        R.append(lin((1,sym('T12',z)),(-c,sym('T12',y)),(-c,sym('L3',y))))                # (b)
        R.append(lin((1,sym('P',z)),(-c,sym('P',y)),(c,sym('L3',y))))                     # (c)
        R.append(lin((1,sym('L3',z)),(c,sym('L3',y))))                                    # (d)
    return R
def build_all(pm, extra_rels=()):
    std_extra(pm); EXTRA.setdefault((3,pm),[]).extend(frac_rel_to_P(r) for r in halfrange_rels())
    f=io.StringIO()
    with contextlib.redirect_stdout(f): spaces,idxs=build(pm)
    words,idx=idxs[3]
    outside=[(k,z) for k in ('P','T12','L3') for z in ('1-i','1+i','(1+i)/2','(1-i)/2')]+[('U','i'),('U','-i')]
    allidx=dict(idx)
    for o in outside: allidx[o]=len(allidx)
    S=Space(len(allidx))
    for piv,row in spaces[3].rows.items(): S.add(row)
    for r in list(orbit_rels(pm))+list(extra_rels):
        S.add({allidx[k]:v for k,v in r.items()})
    return S,allidx,spaces
if __name__=='__main__':
    for pm in (1,3):
        S,allidx,spaces=build_all(pm)
        nfree=len(allidx)-len(S.rows)
        print('pclass',pm,'total symbols',len(allidx),'rank',len(S.rows),'free',nfree)
        tv={allidx[k]:v for k,v in target(allidx).items()} if False else None
        words=[k for k in allidx]
        t=target({k:allidx[k] for k in allidx if not (isinstance(k,tuple) and isinstance(k[0],str))})
        red=S.reduce(t)
        print(' (C) in span:', not red)

"""sigma/rho orbit system on 40 colour pairs; test whether it implies (C)."""
import sys; sys.path.insert(0,'.')
import io,contextlib
from fractions import Fraction as Fr
from collections import defaultdict
_f=io.StringIO()
with contextlib.redirect_stdout(_f):
    from final4 import build_full
import core
from core import P, I, target
from fcmzv import gmul, zval
from exact import prodw, G, gm, ga, gneg, addrel
from lll import lll
import sympy as sp
ONE=G(1); ZERO=G(0)
def ginv(a):
    n=a[0]**2+a[1]**2; return (a[0]/n,-a[1]/n)
def gsub(a,b): return (a[0]-b[0],a[1]-b[1])
def conj(a): return (a[0],-a[1])
MU={G(1):0,G(0,1):1,G(-1):2,G(0,-1):3}
def frob(z,pm): return z if pm==1 else conj(z)
# ---------- orbit ----------
def sigma(x,y):
    if y==ONE: return None
    return (gm(y,ginv(gsub(y,ONE))), gsub(ONE,x))
def rho(x,y):
    if x==ZERO or y==ZERO: return None
    return (ginv(x),ginv(y))
def orbit():
    start=[(x,y) for x in MU for y in MU]; seen=set(start); fr=list(start)
    while fr:
        new=[]
        for (x,y) in fr:
            for f in (sigma,rho):
                r=f(x,y)
                if r and r not in seen: seen.add(r); new.append(r)
        fr=new
    return sorted(seen)
# ---------- numerics ----------
def gnum(a,p): return (a[0].numerator*pow(a[0].denominator,-1,p)%p, a[1].numerator*pow(a[1].denominator,-1,p)%p)
_vc={}
def Zval(a,b,p):
    key=('Z',a,b,p)
    if key in _vc: return _vc[key]
    if a==ZERO or b==ZERO: return (0,0)
    inv=[0]+[pow(k,-1,p) for k in range(1,p)]
    A=gnum(a,p); Bb=gnum(b,p); ak=(1,0); bk=(1,0); S=(0,0); tot=(0,0)
    for k in range(1,p):
        ak=gmul(ak,A,p); c=inv[k]*inv[k]%p
        t=gmul(ak,S,p); tot=((tot[0]+t[0]*c)%p,(tot[1]+t[1]*c)%p)
        bk=gmul(bk,Bb,p); S=((S[0]+bk[0]*inv[k])%p,(S[1]+bk[1]*inv[k])%p)
    _vc[key]=tot; return tot
def Lval(s,z,p):
    key=('L',s,z,p)
    if key in _vc: return _vc[key]
    if z==ZERO: return (0,0)
    inv=[0]+[pow(k,-1,p) for k in range(1,p)]
    A=gnum(z,p); ak=(1,0); tot=(0,0)
    for k in range(1,p):
        ak=gmul(ak,A,p); c=pow(inv[k],s,p); tot=((tot[0]+ak[0]*c)%p,(tot[1]+ak[1]*c)%p)
    _vc[key]=tot; return tot
def qval(p): return ((pow(2,p-1,p*p)-1)//p%p,0)
# Gaussian linear fit by LLL: find (n0, u0,u1, v0,v1,...) with n0*target + sum (u+vi)*basis = 0 for all primes
def gfit(tvals, bvals, primes, S=2**120):
    # tvals[p], bvals[j][p]  in F_p[i]; unknown integers: n0, and for each basis j: re, im parts
    cols=[]  # each prime gives 2 rows (re, im) of residues for each integer unknown
    nb=len(bvals)
    unk=[('t',None)]+[(j,r) for j in range(nb) for r in (0,1)]
    def comp(v,r,p):  # value of (i^r * v)
        return v if r==0 else ((-v[1])%p, v[0])
    mods=[]
    for p in primes:
        rowre=[]; rowim=[]
        for (j,r) in unk:
            v=tvals[p] if j=='t' else comp(bvals[j][p],r,p)
            rowre.append(v[0]); rowim.append(v[1])
        mods.append((p,rowre)); mods.append((p,rowim))
    n=len(unk); m=len(mods)
    B=[]
    for a in range(n):
        B.append([1 if b==a else 0 for b in range(n)]+[mods[c][1][a]*S for c in range(m)])
    for c in range(m):
        B.append([0]*n+[mods[c][0]*S if d==c else 0 for d in range(m)])
    import flint
    for r in [list(map(int,row)) for row in flint.fmpz_mat(B).lll().tolist()]:
        if all(x==0 for x in r[n:]) and r[0]!=0:
            n0=r[0]; return [ (Fr(-r[1+2*j],n0),Fr(-r[2+2*j],n0)) for j in range(nb)]
    return None
def primes_of(pm,lo=13,count=4):
    out=[]; p=lo
    while len(out)<count:
        p=sp.nextprime(p)
        if p%4==pm: out.append(p)
    return out
# ---------- symbols ----------
def Zsym(a,b):
    if a==ZERO or b==ZERO: return {}
    if a in MU and b in MU: return {((2,MU[a]),(1,MU[b])):ONE}
    return {('Zn',a,b):ONE}
def L3sym(z):
    if z==ZERO: return {}
    if z in MU: return {((3,MU[z]),):ONE}
    return {('L3n',z):ONE}
Bsym={((2,0),(1,0)):ONE}
q3w={k:gm(G(Fr(-1,8)),v) for k,v in prodw([((1,2),)]*3).items()}
qL2i={k:gm(G(Fr(-1,2)),v) for k,v in prodw([((1,2),),((2,1),)]).items()}
def lin(*terms):
    d={}
    for c,src in terms:
        for k,v in src.items(): addrel(d,k,gm(c,v))
    return d
FIT={}
def fits(pm, colorsL1, colorsL2):
    pr=primes_of(pm,13,6)
    for y in colorsL1:
        if y in (ZERO,ONE): FIT[('L1',y,pm)]=ZERO; continue
        r=gfit({p:Lval(1,y,p) for p in pr},[{p:qval(p) for p in pr}],pr)
        FIT[('L1',y,pm)]=r[0]
    for x in colorsL2:
        if x in (ZERO,ONE) or x in MU: continue
        q2={p:gmul(qval(p),qval(p),p) for p in pr}
        r=gfit({p:Lval(2,x,p) for p in pr},[q2,{p:Lval(2,G(0,1),p) for p in pr}],pr)
        FIT[('L2',x,pm)]=r
def qL2sym(x,pm):
    if x in (ZERO,ONE): return {}
    if x in MU: return {k:gm(G(Fr(-1,2)),v) for k,v in prodw([((1,2),),((2,MU[x]),)]).items()}
    a,b=FIT[('L2',x,pm)]
    return lin((a,q3w),(b,qL2i))
def Ucexpr(c,x):
    omx=gsub(ONE,x)
    return lin((ONE,Zsym(c,omx)),(ONE,L3sym(gm(c,omx))),(G(-1),Zsym(c,ONE)),(G(-1),L3sym(c)))
def T12expr(z): return lin((G(-1),Zsym(ONE,z)),(G(-1),L3sym(z)))
def sigma_rel(x,y,pm):
    c=gm(y,ginv(gsub(y,ONE))); fy=frob(y,pm); lam=FIT[('L1',y,pm)]
    rhs=lin((fy,T12expr(gsub(ONE,x))),(fy,Bsym),(gsub(fy,ONE),Ucexpr(c,x)),(lam,qL2sym(x,pm)))
    return lin((ONE,Zsym(x,y)),(G(-1),rhs))
def rho_rel(a,b,pm):
    ia,ib=ginv(a),ginv(b); f=frob(gm(a,b),pm); lam=FIT[('L1',ib,pm)]
    inner=lin((lam,qL2sym(ia,pm)),(G(-1),Zsym(ia,ib)),(G(-1),L3sym(ginv(gm(a,b)))))
    return lin((ONE,Zsym(a,b)),(f,inner))
def L3rev(z,pm): return lin((ONE,L3sym(z)),(frob(z,pm),L3sym(ginv(z))))
NAME={'i':G(0,1),'-i':G(0,-1),'1-i':G(1,-1),'1+i':G(1,1),'(1+i)/2':G(Fr(1,2),Fr(1,2)),'(1-i)/2':G(Fr(1,2),Fr(-1,2)),'2':G(2),'-1':G(-1),'1':G(1)}
def ident(key):
    k=key[0]
    if k=='L3': return lin((ONE,{key:ONE}),(G(-1),L3sym(NAME[key[1]])))
    if k=='T12': return lin((ONE,{key:ONE}),(G(-1),T12expr(NAME[key[1]])))
    if k=='P': z=NAME[key[1]]; return lin((ONE,{key:ONE}),(G(-1),Zsym(z,ONE)),(G(-1),L3sym(z)))
    if k=='U': return lin((ONE,{key:ONE}),(G(-1),Ucexpr(G(Fr(1,2)),NAME[key[1]])))
    if k=='Uc':
        c=(Fr(key[1][0]),Fr(key[1][1])); return lin((ONE,{key:ONE}),(G(-1),Ucexpr(c,NAME[key[2]])))
    return None
# ---------- evaluation ----------
import two
def symval(k,p):
    if isinstance(k,tuple) and k and isinstance(k[0],str):
        if k[0]=='Zn': return Zval(k[1],k[2],p)
        if k[0]=='L3n': return Lval(3,k[1],p)
        return two.outside_val(k,p)
    return zval(k,p)
def relcheck(r,p):
    tot=(0,0)
    for k,c in r.items():
        t=gmul(gnum(c,p),symval(k,p),p); tot=((tot[0]+t[0])%p,(tot[1]+t[1])%p)
    return tot==(0,0)
def toP(c): return (c[0].numerator*pow(c[0].denominator,-1,P)+c[1].numerator*pow(c[1].denominator,-1,P)*I)%P

"""Formal finite-polylog calculus over F_p(x), p generic.  D = x d/dx kills X = x^p.
Atoms: ('L',s,f) = sum_{k<p} f^k/k^s ;  ('lam','A') = lambda(1-x), ('lam','B') = lambda(1+x), ('q',) = q_p(2); ('B',) = B_{p-3}.
lambda(g) = (g(x)^p - g(x^p))/(p g(x^p)) is additive; lambda(x)=lambda(-1)=0, lambda(2)=q.
L_1(f) = -f(X) lambda(f) - (1-f)(X) lambda(1-f)   (exact mod p).
"""
import sympy as sp
from collections import defaultdict
x,X=sp.symbols('x X')
def canon(f): return sp.factor(sp.cancel(sp.sympify(f)))
def fkey(f): return sp.srepr(canon(f))
ARG={}
def A_(f):
    f=canon(f); k=fkey(f); ARG[k]=f; return k
def atom_L(s,f): return ('L',s,A_(f))
def _lam_poly(P,sign):
    out=defaultdict(lambda:0)
    c,fl=sp.factor_list(P,x)
    def pow2(cc):
        cc=abs(sp.Rational(cc)); a=0
        while cc!=1:
            if cc.q==1 and cc%2==0: cc=cc/2; a+=1
            elif cc.p==1 and cc.q%2==0: cc=cc*2; a-=1
            else: raise ValueError(('const',cc))
        return a
    a=pow2(c)
    if a: out[('q',)]+=sign*a
    for fac,e in fl:
        Pp=sp.Poly(fac,x); lc=Pp.LC(); m=sp.expand(fac/lc)
        b=pow2(lc)
        if b: out[('q',)]+=sign*b*e
        if m==x: pass
        elif m==x-1: out[('lam','A')]+=sign*e
        elif m==x+1: out[('lam','B')]+=sign*e
        else: raise ValueError(('factor',fac))
    return out
def lam_of(g):
    """lambda of S-unit g as dict atom->coef."""
    n,d=sp.fraction(sp.together(sp.sympify(g)))
    out=defaultdict(lambda:0)
    for k,v in _lam_poly(sp.expand(n),1).items(): out[k]+=v
    for k,v in _lam_poly(sp.expand(d),-1).items(): out[k]+=v
    return {k:v for k,v in out.items() if v}
def mono(*atoms): return tuple(sorted(atoms,key=str))
class E:
    def __init__(s,d=None): s.d=defaultdict(lambda:sp.Integer(0)); 
    @staticmethod
    def of(d):
        e=E()
        for k,v in d.items(): e.d[k]+=v
        return e
    def add(s,o,c=1):
        for k,v in o.d.items(): s.d[k]+=c*v
        return s
    def mulc(s,c):
        r=E()
        for k,v in s.d.items(): r.d[k]=v*c
        return r
    def mul(s,o):
        r=E()
        for k1,v1 in s.d.items():
            for k2,v2 in o.d.items(): r.d[mono(*(k1+k2))]+=v1*v2
        return r
    def simp(s):
        r=E()
        for k,v in s.d.items():
            vv=sp.cancel(sp.together(v))
            if vv!=0: r.d[k]=vv
        return r
def atomE(a): return E.of({(a,):sp.Integer(1)})
ONE=E.of({():sp.Integer(1)})
CONST2={}  # values of L_s(c) for constant c, as E
def Lconst(s,c):
    c=sp.Rational(c)
    if c in (0,1): return E()
    if s==1:
        r=E()
        for a,v in lam_of(c).items(): r.add(atomE(a),-c*v)
        for a,v in lam_of(1-c).items(): r.add(atomE(a),-(1-c)*v)
        return r
    if s==2 and c==-1: return E()
    if s==2 and c==2: return E.of({(('q',),('q',)):sp.Integer(-1)})
    if s==2 and c==sp.Rational(1,2): return E.of({(('q',),('q',)):sp.Rational(-1,2)})
    return atomE(('C',s,str(c)))
def Lf(s,f):
    f=canon(f)
    if f.is_number: return Lconst(s,f)
    if s==1:
        r=E()
        for a,v in lam_of(f).items(): r.add(atomE(a),-f.subs(x,X)*v)
        for a,v in lam_of(1-f).items(): r.add(atomE(a),-(1-f).subs(x,X)*v)
        return r
    return atomE(atom_L(s,f))
def normalize(e):
    """replace any ('L',1,f) atoms (should not occur) - atoms created via Lf are already normal"""
    return e.simp()
def Datom(a):
    if a[0]=='L':
        s,k=a[1],a[2]; f=ARG[k]
        dl=sp.cancel(x*sp.diff(f,x)/f)
        return Lf(s-1,f).mulc(dl)
    if a==('lam','A'): return ONE.mulc(-x/(1-x)+X/(1-X))
    if a==('lam','B'): return ONE.mulc(x/(1+x)-X/(1+X))
    return E()
def D(e):
    r=E()
    for k,v in e.d.items():
        dv=x*sp.diff(v,x)
        if dv!=0: r.d[k]+=dv
        for i,a in enumerate(k):
            rest=k[:i]+k[i+1:]
            da=Datom(a)
            r.add(E.of({rest:v}).mul(da))
    return r.simp()
def bsplit(c):
    """c(x,X) -> dict basis_key -> coefficient in X"""
    out=defaultdict(lambda:sp.Integer(0))
    c=sp.apart(sp.together(c),x)
    for t in sp.Add.make_args(c):
        cx=sp.Integer(1); cX=sp.Integer(1)
        for f in sp.Mul.make_args(t):
            if f.has(x): cx*=f
            else: cX*=f
        n,d=sp.fraction(sp.together(cx))
        pn=sp.Poly(n,x); pd=sp.Poly(d,x)
        lc=pn.LC()/pd.LC()
        key=(str(pn.monic().as_expr()),str(pd.monic().as_expr()))
        out[key]+=cX*lc
    return out
def split(e):
    """e -> dict basis_key -> E with X-only coefficients"""
    parts=defaultdict(E)
    for k,v in e.d.items():
        for b,c in bsplit(v).items():
            c=sp.cancel(c)
            if c!=0: parts[b].d[k]+=c
    return {b:p.simp() for b,p in parts.items() if p.simp().d}
# known constants (weight 3): L3(-1)=-B/2 [H^{(3)}_{(p-1)/2}=-2B], L3(2)=-7B/24-q^3/3 [MT(9) at x=-1], L3(1/2)=-(1/2)^p L3(2) (inversion)
_C3={sp.Integer(-1):(sp.Rational(-1,2),0),sp.Integer(2):(sp.Rational(-7,24),sp.Rational(-1,3)),sp.Rational(1,2):(sp.Rational(7,48),sp.Rational(1,6))}
_oldLconst=Lconst
def Lconst(s,c):
    c=sp.Rational(c)
    if s==3 and c in _C3:
        b,qq=_C3[c]; return E.of({(('B',),):b,(('q',),('q',),('q',)):qq})
    return _oldLconst(s,c)

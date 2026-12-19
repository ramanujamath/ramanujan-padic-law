import sys; sys.path.insert(0,'.'); sys.path.insert(0,'..')
from psym import *
from fp2 import GV, Li, points, consts, ratc, evalrat
import numpy as np
def numeval(e,p,Xpts=None,argset=()):
    """evaluate E at all points of F_{p^2} (X = conj); returns count of nonzero values"""
    args=[ARG[a[2]] for k in e.d for a in k if a[0]=='L']
    from sunits import x as sx
    allargs=[sp.sympify(str(f)).subs(sp.Symbol('x'),sx) for f in args]+[sx+1,sx-1]
    P=points(p,allargs+list(argset))
    Pb=P.conj(); Bv,q=consts(p)
    one=GV(np.ones_like(P.re),np.zeros_like(P.re),p)
    cache={}
    def argv(f):
        n,d=evalrat(sp.sympify(str(f)).subs(sp.Symbol('x'),sx),P,p); return n*d.inv()
    def atomv(a):
        if a in cache: return cache[a]
        if a[0]=='L': v=Li(a[1],argv(ARG[a[2]]),p)
        elif a==('lam','A'): v=Li(1,P,p)*(one-Pb).inv()*(p-1)
        elif a==('lam','B'): v=Li(1,P*(p-1),p)*(one+Pb).inv()*(p-1)
        elif a==('q',): v=one*q
        elif a==('B',): v=one*Bv
        else: raise ValueError(a)
        cache[a]=v; return v
    tot=GV(np.zeros_like(P.re),np.zeros_like(P.re),p)
    for k,c in e.d.items():
        # coefficient rational in x,X
        num,den=sp.fraction(sp.together(c))
        def evc(expr):
            pol=sp.Poly(expr,x,X); r=GV(np.zeros_like(P.re),np.zeros_like(P.re),p)
            for (i,j),cc in pol.terms():
                t=one*ratc(cc,p)
                for _ in range(i): t=t*P
                for _ in range(j): t=t*Pb
                r=r+t
            return r
        cv=evc(num)*evc(den).inv()
        v=cv
        for a in k: v=v*atomv(a)
        tot=tot+v
    return int(np.sum(~tot.iszero())),len(P.re)

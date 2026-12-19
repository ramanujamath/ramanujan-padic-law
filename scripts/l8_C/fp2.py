"""F_{p^2} (p=3 mod 4) vectorised evaluation; search with monomials x^a xbar^b."""
import sys; sys.path.insert(0,'.')
import numpy as np, sympy as sp, flint, itertools, pickle
from fractions import Fraction as Fr
from sunits import sunit_args, x
class GV:
    def __init__(s,re,im,p): s.re=re%p; s.im=im%p; s.p=p
    def __mul__(s,o):
        p=s.p
        if isinstance(o,GV): return GV(s.re*o.re-s.im*o.im, s.re*o.im+s.im*o.re,p)
        return GV(s.re*o,s.im*o,p)
    def __add__(s,o):
        if isinstance(o,GV): return GV(s.re+o.re,s.im+o.im,s.p)
        return GV(s.re+o,s.im,s.p)
    def __sub__(s,o):
        if isinstance(o,GV): return GV(s.re-o.re,s.im-o.im,s.p)
        return GV(s.re-o,s.im,s.p)
    def conj(s): return GV(s.re,-s.im,s.p)
    def inv(s):
        p=s.p; n=(s.re*s.re+s.im*s.im)%p
        ni=np.array([pow(int(v),-1,p) if v else 0 for v in n],dtype=np.int64)
        return GV(s.re*ni,-s.im*ni,p)
    def iszero(s): return (s.re==0)&(s.im==0)
    def copy(s): return GV(s.re.copy(),s.im.copy(),s.p)
def ratc(c,p): c=sp.Rational(c); return c.p*pow(c.q,-1,p)%p
def evpoly(cs,X,p):
    r=GV(np.zeros_like(X.re),np.zeros_like(X.re),p)
    for c in cs: r=r*X+ratc(c,p)
    return r
def evalrat(f,X,p):
    num,den=sp.fraction(sp.together(sp.sympify(f)))
    n=evpoly(sp.Poly(num,x).all_coeffs(),X,p); d=evpoly(sp.Poly(den,x).all_coeffs(),X,p)
    return n, d
def Li(s,a,p):
    acc=GV(np.zeros_like(a.re),np.zeros_like(a.re),p); pw=GV(np.ones_like(a.re),np.zeros_like(a.re),p)
    for k in range(1,p):
        pw=pw*a; acc=acc+pw*pow(k,-s,p)
    return acc
def Zv(a,b,p):
    z=np.zeros_like(a.re); o=np.ones_like(a.re)
    S=GV(z,z,p); tot=GV(z,z,p); pa=GV(o,z,p); pb=GV(o,z,p)
    for k in range(1,p):
        pa=pa*a; tot=tot+pa*S*pow(k,-2,p)
        pb=pb*b; S=S+pb*pow(k,-1,p)
    return tot
def points(p,A):
    re,im=np.meshgrid(np.arange(p),np.arange(p)); re=re.ravel().astype(np.int64); im=im.ravel().astype(np.int64)
    X=GV(re,im,p); good=~X.iszero()
    for f in A+[x+1,x-1]:
        n,d=evalrat(f,X,p); good&=~d.iszero()
    X=GV(re[good],im[good],p)
    return X
def consts(p):
    inv=[0]+[pow(k,-1,p) for k in range(1,p)]; Bv=0; H=0
    for k in range(1,p): Bv=(Bv+inv[k]*inv[k]*H)%p; H=(H+inv[k])%p
    q=(pow(2,p-1,p*p)-1)//p%p
    return Bv,q

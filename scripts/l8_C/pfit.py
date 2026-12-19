import sys; sys.path.insert(0,'.')
import sympy as sp
from fractions import Fraction as Fr
from lll import lll
def modk(x,m):
    x=Fr(x); return x.numerator*pow(x.denominator,-1,m)%m
def relation(vals, k, scale=2**40):
    """vals: dict p -> list of Fractions (target first). find integer n with sum n_j v_j = 0 mod p^k for all p"""
    ps=sorted(vals); n=len(vals[ps[0]]); mods=[p**k for p in ps]; M=1
    for m in mods: M*=m
    cols=[int(sp.ntheory.modular.crt(mods,[modk(vals[p][j],p**k) for p in ps])[0]) for j in range(n)]
    rows=[]
    for j in range(n):
        r=[0]*n+[cols[j]*scale]; r[j]=1; rows.append(r)
    rows.append([0]*n+[M*scale])
    red=lll(rows)
    return [r[:n] for r in red if r[n]==0 and any(r[:n])]
_cache={}
def consts(p,prec=4):
    if p in _cache: return _cache[p]
    Q=Fr(2**(p-1)-1,p)
    B=Fr(sp.bernoulli(p-3)); B2=Fr(sp.bernoulli(2*p-4)); E=Fr(int(sp.euler(p-3))); E2=Fr(int(sp.euler(2*p-4)))
    chi=1 if p%4==1 else -1
    h=(p-1)//2; f=p//4
    H=lambda n,s: sum(Fr(1,k**s) for k in range(1,n+1))
    d=dict(Q=Q,B=B,B2=B2,E=E,E2=E2,chi=chi,Hh1=H(h,1),Hh2=H(h,2),Hh3=H(h,3),Hf1=H(f,1),Hf2=H(f,2),Hf3=H(f,3),Hp1=H(p-1,1),Hp2=H(p-1,2))
    _cache[p]=d; return d

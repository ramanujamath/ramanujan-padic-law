"""Lattices in the neighbour space W^(2) = (E_2, c N_{E/F}), c = alpha*pi (pi a uniformizer of F_2).
Z_2-basis of O_E: 1, s, w, s w  (s = sqrt d, w = (-1+sqrt-3)/2).  Returns integer matrices M1', M2' with
q1'(v) = v^T M1' v / 2 = tr Q'(v), q2'(v) = v^T M2' v /2 = tr(s Q'(v)), for the lattice 2^r * (sublattice basis)."""
from fractions import Fraction as Fr
import itertools, numpy as np
class Fq:  # elements a + b s of F = Q(s), s^2 = d
    def __init__(s_,a,b,d): s_.a=Fr(a); s_.b=Fr(b); s_.d=d
    def __add__(x,y): return Fq(x.a+y.a,x.b+y.b,x.d)
    def __sub__(x,y): return Fq(x.a-y.a,x.b-y.b,x.d)
    def __mul__(x,y):
        if not isinstance(y,Fq): y=Fq(y,0,x.d)
        return Fq(x.a*y.a+x.d*x.b*y.b, x.a*y.b+x.b*y.a, x.d)
    def tr(x): return 2*x.a
ALPHA={'-1/12':(Fr(1,2),Fr(-1,3)),'1/100':(Fr(1,2),Fr(-5,12))}
PI={3:(1,1),6:(0,1)}
def forms(z,basis=None,cmult=None):
    d={'-1/12':3,'1/100':6}[z]
    al=Fq(*ALPHA[z],d); pi=Fq(*PI[d],d)
    c=al*pi if cmult is None else al*Fq(*cmult,d)
    sq=Fq(0,1,d)
    # element of E as (x,y) in F^2 meaning x + y w ; N = x^2 - x y + y^2
    std=[(Fq(1,0,d),Fq(0,0,d)),(Fq(0,1,d),Fq(0,0,d)),(Fq(0,0,d),Fq(1,0,d)),(Fq(0,0,d),Fq(0,1,d))]
    if basis is None: basis=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]]
    vecs=[]
    for co in basis:
        x=Fq(0,0,d); y=Fq(0,0,d)
        for k,cf in enumerate(co):
            x=x+std[k][0]*Fr(cf); y=y+std[k][1]*Fr(cf)
        vecs.append((x,y))
    def Q(e): x,y=e; return c*(x*x-x*y+y*y)
    def add(e,f): return (e[0]+f[0],e[1]+f[1])
    M1=[[None]*4 for _ in range(4)]; M2=[[None]*4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            if i==j: q=Q(vecs[i]); M1[i][i]=2*q.tr(); M2[i][i]=2*(sq*q).tr()
            else:
                b=Q(add(vecs[i],vecs[j]))-Q(vecs[i])-Q(vecs[j]); M1[i][j]=b.tr(); M2[i][j]=(sq*b).tr()
    return M1,M2,d
if __name__=='__main__':
    import sys
    for z in ('-1/12','1/100'):
        M1,M2,d=forms(z); print(z); print([[str(x) for x in r] for r in M1]); print([[str(x) for x in r] for r in M2])

"""p-adic (mod p^3) relation system for level-4 values; p has weight -1.
R = K[eps]/(eps^3). A relation of weight w valid mod p^k is encoded as eps^{3-k} * sum p^n c X  (p -> eps)."""
import sys; sys.path.insert(0,'.')
from exact import *
from fcmzv import all_zeta, stuffle
import sympy as sp
P=sp.nextprime(2**127)
while P%4!=1: P=sp.nextprime(P)
I=sp.sqrt_mod(-1,P)
def toK(g):
    g=g if isinstance(g,tuple) else G(g)
    return (g[0].numerator*pow(g[0].denominator,-1,P)+g[1].numerator*pow(g[1].denominator,-1,P)*I)%P
COL={'1':0,'i':1,'-1':2,'-i':3}
def zeta_atom(z): return ('X',z)
def wt(atom):
    t=atom[0]
    if t=='X': return sum(s for s,_ in atom[1])
    return {'Q':1,'Q2':2,'Q3':3,'E':2,'e1':3,'Z':2,'QZ':3,'QX':3,'QE':3}[t]
class Rel:
    def __init__(s,terms,k,name=''):
        s.terms=terms; s.k=k; s.name=name   # terms: list of (atom, coef(Gaussian/Fraction/int), n)
    def vec(s):
        v={}
        for a,c,n in s.terms:
            e=(3-s.k)+n
            if e>=3: continue
            key=(a,e); v[key]=(v.get(key,0)+toK(c))%P
        return {k:x for k,x in v.items() if x}
class Span:
    def __init__(s): s.rows={}; s.order={}
    def idx(s,key):
        if key not in s.order: s.order[key]=len(s.order)
        return s.order[key]
    def tovec(s,v): return {s.idx(k):c for k,c in v.items()}
    def reduce(s,v):
        v=dict(v)
        while v:
            j=max(v)
            if j not in s.rows: return v
            c=v[j]
            for k,x in s.rows[j].items():
                nv=(v.get(k,0)-c*x)%P
                if nv: v[k]=nv
                else: v.pop(k,None)
        return v
    def reduce_full(s,v):
        v=s.reduce(v); out={}
        while v:
            j=max(v); out[j]=v.pop(j)
            v=s.reduce(v)
        return out
    def add(s,v):
        v=s.reduce(v)
        if not v: return False
        j=max(v); iv=pow(v[j],-1,P); s.rows[j]={k:x*iv%P for k,x in v.items()}; return True
def shift(v,m):
    out={}
    for (a,e),c in v.items():
        if e+m<3: out[(a,e+m)]=c
    return out
from math import comb
def cvals(pm):
    ip=IPOW[pm]; s=1 if pm==1 else -1
    # L1(eta) = c*Q mod p
    return {0:G(0),2:G(-2),1:gm(G(Fr(-1,2)),ga(G1,gneg(ip))),3:gm(G(Fr(-1,2)),ga(G1,ip))}
def rev_full(z,pm):
    """exact reversal with p-expansion, truncated to weight<=3. returns list of (atom,coef,n)"""
    d=len(z); S=sum(s for s,_ in z); terms=[(zeta_atom(z),G1,0)]
    ph=sum(e*pm for _,e in z)%4
    pref=gm(G((-1)**S),IPOW[ph])
    maxn=3-S
    def rec(j,cur):
        if j==d: yield cur; return
        for n in range(0,maxn-sum(cur)+1): yield from rec(j+1,cur+[n])
    for ns in rec(0,[]):
        N=sum(ns); c=1
        for (s,_),n in zip(z,ns): c*=comb(s+n-1,n)
        zr=tuple((z[j][0]+ns[j],(-z[j][1])%4) for j in reversed(range(d)))
        terms.append((zeta_atom(zr),gm(gneg(pref),G(c)),N))
    return terms
def build_rels(pm):
    rels=[]
    cv=cvals(pm); chi=G(1 if pm==1 else -1); ip=IPOW[pm]
    Bat=zeta_atom(((2,0),(1,0)))
    # (A) old mod-p relations
    R=relations(pm)
    for w in (1,2,3):
        for r in R[w]: rels.append(Rel([(zeta_atom(k),c,0) for k,c in r.items()],1,'old%d'%w))
    for r in halfrange_exact(): rels.append(Rel([(zeta_atom(k),c,0) for k,c in r.items()],1,'hr'))
    # (B) Z definitions
    for e in range(4):
        u=((1,e),)
        rels.append(Rel([(zeta_atom(u),G1,0),(('Q',),gneg(cv[e]),0),(('Z',e),G(-1),1)],3,'Zdef'))
    # (C) reversal with expansion
    for w in (1,2,3):
        for z in all_zeta(w):
            rels.append(Rel([(a,gneg(c) if False else c,n) for a,c,n in rev_full(z,pm)],4-w,'rev'))
    # (D) stuffle exact
    for e1 in range(4):
        for e2 in range(4):
            u=((1,e1),); v=((1,e2),)
            t=[(('Q2',),gm(cv[e1],cv[e2]),0),(('QZ',e2),cv[e1],1),(('QZ',e1),cv[e2],1)]
            for w_,c in stuffle(u,v).items(): t.append((zeta_atom(w_),G(-c),0))
            rels.append(Rel(t,2,'st11'))
            for z in all_zeta(2):
                t=[(('QX',z),cv[e1],0)]
                for w_,c in stuffle(u,z).items(): t.append((zeta_atom(w_),G(-c),0))
                rels.append(Rel(t,1,'st12'))
    # (F) L_p
    half=G(Fr(1,2))
    for xe,Lp in ((0,[(('Q',),G(2),0)]),(1,None),(3,None)):
        ex=(xe+2)%4  # color of -x
        if Lp is None:
            f=ga(G1,IPOW[(xe*pm)%4])
            Lp=[(('Q',),gm(f,G(Fr(1,2))),0),(('Q2',),gm(f,G(Fr(-1,8))),1),(('Q3',),gm(f,G(Fr(1,16))),2)]
        t=[(zeta_atom(((1,ex),)),G1,0),(zeta_atom(((1,ex),(1,0))),G(-1),1),(zeta_atom(((1,ex),(1,0),(1,0))),G(1),2)]+Lp
        rels.append(Rel(t,3,'Lp'))
    # (G) inputs
    rels.append(Rel([(zeta_atom(((1,0),)),G1,0),(Bat,G(Fr(1,3)),2)],3,'Wol1'))
    rels.append(Rel([(zeta_atom(((2,0),)),G1,0),(Bat,G(Fr(-2,3)),1)],2,'Wol2'))
    Hh1=[(('Q',),G(-2),0),(('Q2',),G(1),1),(('Q3',),G(Fr(-2,3)),2),(Bat,G(Fr(-7,12)),2)]
    Hf1=[(('Q',),G(-3),0),(('Q2',),G(Fr(3,2)),1),(('Q3',),G(-1),2),(Bat,G(Fr(-7,12)),2),(('E',),gneg(chi),1),(('e1',),chi,2)]
    neg=lambda L,f=G1:[(a,gm(gneg(c),f),n) for a,c,n in L]
    rels.append(Rel([(zeta_atom(((1,0),)),G1,0),(zeta_atom(((1,2),)),G1,0)]+neg(Hh1),3,'Hh1'))
    rels.append(Rel([(zeta_atom(((1,1),)),G1,0),(zeta_atom(((1,3),)),G1,0)]+neg(Hf1)+[(a,c,n) for a,c,n in Hh1],3,'Hf1'))
    # s=2
    Hh2=[(Bat,G(Fr(7,3)),1)]
    Hf2=[(('E',),gm(chi,G(4)),0),(('e1',),gm(chi,G(-4)),1),(Bat,G(Fr(14,3)),1)]
    rels.append(Rel([(zeta_atom(((2,0),)),G1,0),(zeta_atom(((2,2),)),G1,0)]+neg(Hh2,G(Fr(1,2))),2,'Hh2'))
    rels.append(Rel([(zeta_atom(((2,1),)),G1,0),(zeta_atom(((2,3),)),G1,0)]+neg(Hf2,G(Fr(1,4)))+[(a,gm(c,G(Fr(1,2))),n) for a,c,n in Hh2],2,'Hf2'))
    # s=3 (mod p): X3,0+X3,2 = 1/4 Hh3 = -B/2 ; X3,1+X3,3 = 1/4(1/4 Hf3 - Hh3) = 1/4(-9/4 B + 2B) = -B/16
    rels.append(Rel([(zeta_atom(((3,0),)),G1,0),(zeta_atom(((3,2),)),G1,0),(Bat,G(Fr(1,2)),0)],1,'Hh3'))
    rels.append(Rel([(zeta_atom(((3,1),)),G1,0),(zeta_atom(((3,3),)),G1,0),(Bat,G(Fr(1,16)),0)],1,'Hf3'))
    return rels
def target_T():
    d={}
    for e in (1,3):
        for k,c in [(((2,e),(1,0)),6),(((3,e),),6),(((2,e),(1,2)),-2),(((3,(e+2)%4),),-2)]: d[k]=ga(d.get(k,G0),G(c))
    d[((2,0),(1,0))]=ga(d.get(((2,0),(1,0)),G0),G(Fr(-17,8)))
    return Rel([(zeta_atom(k),c,0) for k,c in d.items()],1,'T')

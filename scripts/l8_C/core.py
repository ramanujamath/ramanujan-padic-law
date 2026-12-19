import sys; sys.path.insert(0,'.')
from fcmzv import *
P=(1<<61)-1  # 2^61-1 is 3 mod 4; need 1 mod 4
P=2305843009213693951
import sympy as sp
P=sp.nextprime(10**18)
while P%4!=1: P=sp.nextprime(P)
I=sp.sqrt_mod(-1,P)
IPP=[1,I,P-1,P-I]
def vec(r, idx):
    v={}
    for k,c in r.items():
        if isinstance(k,tuple) and k and k[0]=='I':
            _,zz,ph=k; key=zz; c=c*IPP[ph%4]
        else: key=k
        j=idx[key]; v[j]=(v.get(j,0)+c)%P
    return {j:c for j,c in v.items() if c}
class Space:
    def __init__(s,n): s.n=n; s.rows={}  # pivot->row(dict)
    def reduce(s,v):
        v=dict(v)
        while v:
            j=max(v)
            if j in s.rows:
                c=v[j]; r=s.rows[j]
                for k,x in r.items():
                    v[k]=(v.get(k,0)-c*x)%P
                    if v[k]==0: del v[k]
            else: return v
        return v
    def add(s,v):
        v=s.reduce(v)
        if not v: return False
        j=max(v); iv=pow(v[j],-1,P); v={k:x*iv%P for k,x in v.items()}
        s.rows[j]=v; return True
EXTRA={}
def build(pm):
    spaces={}; idxs={}
    for w in (1,2,3):
        words=list(all_zeta(w)); idx={z:i for i,z in enumerate(words)}; idxs[w]=(words,idx)
        S=Space(len(words)); rels=[]
        for z in words: rels.append(reversal_rel(z,pm))
        rels+=EXTRA.get((w,pm),[])
        rels+=lin_shuffle_rels(w)
        # linear stuffle: lower relations times words
        for w1 in range(1,w):
            if w1 not in spaces: continue
            words1,idx1=idxs[w1]; words2=list(all_zeta(w-w1))
            for piv,row in spaces[w1].rows.items():
                for v in words2:
                    r=defaultdict(int)
                    for j,c in row.items():
                        for ww,cc in stuffle(words1[j],v).items():
                            r[ww]=(r[ww]+c*cc)%P
                    rels.append(dict(r))
        for r in rels: S.add(vec(r,idx))
        spaces[w]=S
        print('pclass',pm,'weight',w,'#words',len(words),'rank of relations',len(S.rows),'dim quotient',len(words)-len(S.rows),flush=True)
    return spaces,idxs

from fractions import Fraction
def target(idx):
    T=defaultdict(Fraction)
    for e in (1,3):
        T[((2,e),(1,0))]+=6; T[((3,e),)]+=6
        T[((2,e),(1,2))]-=2; T[((3,(e+2)%4),)]-=2
    T[((2,0),(1,0))]-= Fraction(17,8)
    v={}
    for k,c in T.items(): v[idx[k]]=(v.get(idx[k],0)+c.numerator*pow(c.denominator,-1,P))%P
    return {j:c for j,c in v.items() if c}

def std_extra(pm, r2=True, d1w3=True):
    ipm=IPP[pm]; c=(1-ipm)*pow(4,-1,P)%P
    EXTRA.clear()
    EXTRA[(1,pm)]=[{((1,1),):1, ((1,2),):(-c)%P}]
    if d1w3: EXTRA[(3,pm)]=[{((3,1),):1,((3,3),):1,((2,0),(1,0)):pow(16,-1,P)}]
    if r2: EXTRA[(2,pm)]=[{((1,0),(1,1)):4*ipm%P, ((1,0),(1,2)):3, ((1,1),(1,2)):4*ipm%P}]

def halfrange_rels():
    """exact relations from k,j both even with signs (-,-) and (+,+), weight 3, depth 2. Returns list of dicts word->Fraction"""
    rels=[]
    for (a,b) in [(1,2),(2,1)]:
        for typ,(cols,full) in {'mm':((1,3),2),'pp':((0,2),0)}.items():
            r=defaultdict(Fraction)
            for x in cols:
                for y in cols: r[((a,x),(b,y))]+=1
            # minus (1/4)[ zeta(a,b;full,full) + s*Prod - H3 ],  s = ((-1)^a+1) for mm, (1-(-1)^a) for pp
            s=((-1)**a+1) if typ=='mm' else (1-(-1)**a)
            r[((a,full),(b,full))]-=Fraction(1,4)
            if s:
                c=Fraction(s*2**(a-1)*2**(b-1),4)
                for x in cols:
                    for y in cols:
                        for w,cc in stuffle(((a,x),),((b,y),)).items(): r[w]-=c*cc
            for x in (0,2): r[((3,x),)]+=Fraction(4,4)
            rels.append(dict(r))
    return rels
def frac_rel_to_P(r):
    return {k:(c.numerator*pow(c.denominator,-1,P))%P for k,c in r.items() if c}

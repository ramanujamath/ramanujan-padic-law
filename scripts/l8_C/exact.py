"""Exact (Q(i)) relation generation for level-4 FCMZVs of weight <=3 plus orbit symbols; certificate for the A4 formula."""
import sys; sys.path.insert(0,'.')
from fractions import Fraction as Fr
from collections import defaultdict
import itertools, sympy as sp
from fcmzv import all_zeta, stuffle, shuffle, sh_to_st, st_to_sh, lvl1_words, tau, all_shwords, reversal_rel, lin_shuffle_rels, comps
G0=(Fr(0),Fr(0)); G1=(Fr(1),Fr(0))
def gm(a,b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def ga(a,b): return (a[0]+b[0],a[1]+b[1])
def gneg(a): return (-a[0],-a[1])
def G(a,b=0): return (Fr(a),Fr(b))
IPOW=[G(1),G(0,1),G(-1),G(0,-1)]
def addrel(d,k,c):
    v=ga(d.get(k,G0),c)
    if v==G0: d.pop(k,None)
    else: d[k]=v
def lin(*terms):
    d={}
    for c,src in terms:
        for k,v in src.items(): addrel(d,k,gm(c,v if isinstance(v,tuple) else G(v)))
    return d
def prodw(ws):
    cur={():1}
    for w in ws:
        new=defaultdict(int)
        for a,c in cur.items():
            for b,cc in stuffle(a,w).items(): new[b]+=c*cc
        cur=new
    return {k:G(v) for k,v in cur.items() if v}
def rev_exact(z,pm):
    r=reversal_rel(z,pm); out={}
    for k,c in r.items():
        if isinstance(k,tuple) and k and k[0]=='I':
            _,zz,ph=k; addrel(out,zz,gm(G(c),IPOW[ph%4]))
        else: addrel(out,k,G(c))
    return out
def relations(pm):
    """all exact relation generators of weight 3 (dicts word->Gaussian)"""
    ip=IPOW[pm]
    R={1:[],2:[],3:[]}
    for w in (1,2,3):
        for z in all_zeta(w): R[w].append(rev_exact(z,pm))
        for r in lin_shuffle_rels(w): R[w].append({k:G(v) for k,v in r.items() if v})
    # Fermat: zeta(1;i) - (1-i^p)/4 zeta(1;-1)
    c=gm(ga(G1,gneg(ip)),G(Fr(1,4)))
    R[1].append({((1,1),):G1, ((1,2),):gneg(c)})
    # linear stuffle (exact): lower relations x words
    for w in (2,3):
        for w1 in range(1,w):
            for r in list(R[w1]):
                for v in all_zeta(w-w1):
                    d={}
                    for k,cv in r.items():
                        for ww,cc in stuffle(k,v).items(): addrel(d,ww,gm(cv,G(cc)))
                    if d: R[w].append(d)
    return R
def halfrange_exact():
    import core
    return [{k:G(v) for k,v in r.items()} for r in core.halfrange_rels()]
# ---------- orbit (exact) ----------
EIDX={'i':1,'-i':3}
def sym(kind,z):
    if z in EIDX:
        e=EIDX[z]
        if kind=='L3': return {((3,e),):G1}
        if kind=='T12': return {((1,e),(2,0)):G1}
        if kind=='P': return {((2,e),(1,0)):G1, ((3,e),):G1}
    return {(kind,z):G1}
B={((2,0),(1,0)):G1}
def pts(pm):
    s=1 if pm==1 else -1
    h=Fr(1,2)
    zp={'i':G(0,s),'-i':G(0,-s),'1-i':G(1,-s),'1+i':G(1,s),'(1+i)/2':G(h,s*h),'(1-i)/2':G(h,-s*h)}
    inv={'i':'-i','-i':'i','1-i':'(1+i)/2','(1+i)/2':'1-i','1+i':'(1-i)/2','(1-i)/2':'1+i'}
    om={'i':'1-i','1-i':'i','-i':'1+i','1+i':'-i','(1+i)/2':'(1-i)/2','(1-i)/2':'(1+i)/2'}
    return zp,inv,om
def orbit_exact(pm):
    zp,inv,om=pts(pm); R=[]
    for z in zp:
        c=zp[z]; y=inv[z]; m1=G(-1)
        R.append(lin((G1,sym('P',z)),(m1,sym('L3',z)),(m1,B),(m1,sym('T12',om[z]))))
        R.append(lin((G1,sym('T12',z)),(gneg(c),sym('T12',y)),(gneg(c),sym('L3',y))))
        R.append(lin((G1,sym('P',z)),(gneg(c),sym('P',y)),(c,sym('L3',y))))
        R.append(lin((G1,sym('L3',z)),(c,sym('L3',y))))
    return R
def landen_exact(pm):
    zp,inv,om=pts(pm); s=1 if pm==1 else -1
    L1={'i':G(Fr(-1,2),Fr(s,2)),'-i':G(Fr(-1,2),Fr(-s,2))}
    L1['1-i']=L1['i']; L1['1+i']=L1['-i']; L1['(1+i)/2']=G(Fr(1,2)); L1['(1-i)/2']=G(Fr(1,2))
    q3={k:gm(G(Fr(-1,8)),v) for k,v in prodw([((1,2),)]*3).items()}
    R=[]
    for x in zp:
        xp=zp[x]; omx=ga(G1,gneg(xp)); x2p=gm(xp,xp)
        c3=gm(gm(L1[x],L1[x]),L1[x])
        y=om[x]; w=om[inv[x]]
        R.append(lin((gm(c3,G(Fr(-1,6))),q3),(xp,sym('L3',x)),(omx,sym('L3',y)),(gm(x2p,omx),sym('L3',w)),(gm(gm(xp,omx),G(Fr(2,3))),{((3,2),):G1})))
    return R
def A4_target():
    d={}
    for e in (1,3): addrel(d,((2,e),(1,0)),G(2)); addrel(d,((3,e),),G(2))
    addrel(d,((2,0),(1,0)),G(Fr(-29,24)))
    for e in (1,3):
        for k,c in prodw([((2,e),),((1,2),)]).items(): addrel(d,k,gm(G(Fr(-1,2)),c))
    for k,c in prodw([((1,2),)]*3).items(): addrel(d,k,gm(G(Fr(1,48)),c))
    addrel(d,('L3','(1+i)/2'),G(4)); addrel(d,('L3','(1-i)/2'),G(4))
    return d
# ---------- certificate ----------
def find_certificate(rels,target,P=None):
    if P is None:
        P=sp.nextprime(2**127)
        while P%4!=1: P=sp.nextprime(P)
    I=sp.sqrt_mod(-1,P)
    tP=lambda g:(g[0].numerator*pow(g[0].denominator,-1,P)+g[1].numerator*pow(g[1].denominator,-1,P)*I)%P
    keys={}
    for r in rels+[target]:
        for k in r:
            if k not in keys: keys[k]=len(keys)
    rows={}  # pivot -> (vec, combo dict relation_index->coef)
    def reduce(v,combo):
        while v:
            j=max(v)
            if j not in rows: return v,combo,j
            rv,rc=rows[j]; c=v[j]
            for k,x in rv.items():
                nv=(v.get(k,0)-c*x)%P
                if nv: v[k]=nv
                else: v.pop(k,None)
            for k,x in rc.items():
                combo[k]=(combo.get(k,0)-c*x)%P
        return v,combo,None
    for idx,r in enumerate(rels):
        v={keys[k]:tP(c) for k,c in r.items()}; v={k:x for k,x in v.items() if x}
        v,combo,j=reduce(v,{idx:1})
        if v:
            iv=pow(v[j],-1,P); rows[j]=({k:x*iv%P for k,x in v.items()},{k:x*iv%P for k,x in combo.items()})
    v={keys[k]:tP(c) for k,c in target.items()}
    v,combo,j=reduce({k:x for k,x in v.items() if x},{})
    if v: return None
    # target - sum(-combo) ... reduce gives v_final = target - sum c_k rel_k*... combo holds -(coefs)
    lam={k:(-x)%P for k,x in combo.items() if x%P}
    return lam,P,I
def gauss_rr(c,P,I):
    from lll import lll
    S=2**200
    rows=[[1,0,0,1*S],[0,1,0,I*S],[0,0,1,(-c%P)*S],[0,0,0,P*S]]
    for r in lll(rows):
        if r[3]==0 and r[2]!=0: return (Fr(r[0],r[2]),Fr(r[1],r[2]))
    return None
def verify(rels,target,lam_exact):
    tot={}
    for k,c in lam_exact.items():
        for kk,v in rels[k].items(): addrel(tot,kk,gm(c,v))
    diff=dict(tot)
    for k,v in target.items(): addrel(diff,k,gneg(v))
    return len(diff)==0

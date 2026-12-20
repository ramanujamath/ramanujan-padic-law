"""(Mot_z) for L8 and the obstruction for (17,6,72): Scholl components of CM cycles and degeneracy relations.

Part 1 (lem:level4phantom).  The moduli of (E, ordered 2-torsion, P1, P2) up to isomorphism (= Scholl threefold of level
Gamma(4) modulo Gamma(2)/Gamma(4)) has function field k(u,v,w)(r), r^2 = N(u,v,w) = A^2 w^2 + B w + C^2 with A = u - v^2,
C = u(u-1)^2: a conic over k(u,v) with the point w = 0, so the threefold is rational (checked symbolically below).

Part 2 (thm:L8mot).  A CM point P of X_0(N) is keyed by (SL2-reduced form of tau, class in P^1(Z/N) of the bottom row of the
reducing matrix).  For a degeneracy map delta_d: X_0(N) -> X_0(M), tau -> d tau, the fibre over Q is computed as the set of
(h tau_Q)/d, h in Gamma_0(M).  If the Scholl component Delta_Q vanishes at level M, then sum_{P in fibre} Delta_P = 0 at level N
(all coefficients equal: the fibre maps are K-linear isogenies of the same degree d).  The script checks that
Delta_{u+} - Delta_{u-} is in the span of the relations from levels 2 and 4 for L8 (three relations suffice), and that it is
not in the span of the relations from levels 1, 2, 3 (and level 4 through level 12) for (17,6,72).

Usage: python3 scripts/families_motz_relations.py  (sympy, python-flint)  -> data/anomalous/families/motz/relations.txt
"""
import sys, math, cmath, itertools
from fractions import Fraction as Fr
import flint


def prim(A,B,C):
    g=math.gcd(math.gcd(A,B),C)
    if A<0: g=-g
    return (A//g,B//g,C//g)

def act(h,f):
    # form whose root (in H) is h*tau where f(tau,1)=0.  f(h^{-1}(x,y))
    a,b,c,d=h; A,B,C=f
    # h^{-1} = [[d,-b],[-c,a]]: (x,y)->(d x - b y, -c x + a y)
    A2=A*d*d - B*d*c + C*c*c
    B2=-2*A*d*b + B*(d*a + b*c) - 2*C*c*a
    C2=A*b*b - B*b*a + C*a*a
    return prim(A2,B2,C2)

def reduce_form(f):
    """return (reduced form, g) with g in SL2(Z) and act(g,f)=reduced (tau in standard fundamental domain)"""
    g=(1,0,0,1); A,B,C=f
    def mul(x,y):
        a,b,c,d=x; e,f_,gg,h=y
        return (a*e+b*gg, a*f_+b*h, c*e+d*gg, c*f_+d*h)
    while True:
        # translate tau -> tau + n : B -> B - 2nA ; want |B|<=A
        n=-((A - B)//(2*A))  # B' = B - 2nA in (-A, A]
        # tau -> tau+n : matrix T^n = (1,n,0,1)
        T=(1,n,0,1); f2=act(T,(A,B,C)); g=mul(T,g); A,B,C=f2
        if A>C or (A==C and B<0):
            S=(0,-1,1,0); f2=act(S,(A,B,C)); g=mul(S,g); A,B,C=f2
            continue
        if A==C and B<0: continue
        return (A,B,C), g

def p1norm(c,d,N):
    best=None
    for u in range(1,N+1):
        if math.gcd(u,N)!=1: continue
        k=((u*c)%N,(u*d)%N)
        if best is None or k<best: best=k
    return best

def key(f,N):
    red,g=reduce_form(f)
    # tau = g^{-1} tau_red ; g^{-1}=(d,-b,-c,a): bottom row (-c, a)
    a,b,c,d=g
    return (red, p1norm(-c,a,N))

def gamma0_reps(M,N):
    """elements h of Gamma_0(M) representing Gamma_0(N)\\Gamma_0(M)"""
    idx=None
    def psi(n):
        r=n
        for p in range(2,n+1):
            if n%p==0 and all(p%q for q in range(2,p)): r=r*(p+1)//p
        return r
    idx=psi(N)//psi(M)
    reps={}; R=0
    while len(reps)<idx:
        R+=1
        for c in range(0,R*M+1,M):
            for d in range(-R*M-1,R*M+2):
                if math.gcd(c,d)!=1: continue
                # find a,b with ad-bc=1
                for a in range(-R*N-5,R*N+6):
                    if (a*d-1)%c==0 if c else (a*d==1):
                        b=(a*d-1)//c if c else 0
                        k=p1norm(c,d,N)
                        if k not in reps: reps[k]=(a,b,c,d)
                        break
    return list(reps.values())

def scale(f,num,den):
    # form for root (num/den)*tau
    A,B,C=f
    return prim(A*den*den, B*den*num, C*num*num)

def fibre(fQ,M,N,d):
    out=[]
    for h in gamma0_reps(M,N):
        t=act(h,fQ)
        out.append(key(scale(t,1,d),N))
    return out

def disc(f): return f[1]**2-4*f[0]*f[2]

import cmath
def tau(f):
    A,B,C=f; return (-B+cmath.sqrt(B*B-4*A*C))/(2*A)
def mob(h,t):
    a,b,c,d=h; return (a*t+b)/(c*t+d)

def psi(n):
    r=n
    for p in range(2,n+1):
        if n%p==0 and all(p%q for q in range(2,p)): r=r*(p+1)//p
    return r

_G0={}
def gamma0_elems(M,R):
    keyc=(M,R)
    if keyc in _G0: return _G0[keyc]
    out=[]
    for c in range(-R*M,R*M+1,M):
        for d in range(-R,R+1):
            if math.gcd(c,d)!=1: continue
            for a in range(-R,R+1):
                if c==0:
                    if a*d==1: out.append((a,0,c,d)); out.append((a,1,c,d)); out.append((a,-1,c,d))
                    continue
                if (a*d-1)%c==0: out.append((a,(a*d-1)//c,c,d))
    _G0[keyc]=out; return out

def fibre2(fQ,M,N,d):
    idx=psi(N)//psi(M); got={}
    for R in (3,6,10,16):
        for h in gamma0_elems(M,R):
            k=key(scale(act(h,fQ),1,d),N)
            got[k]=1
            if len(got)==idx: return list(got)
    raise RuntimeError(('fibre incomplete',fQ,M,N,d,len(got),idx))

def lift(c,d,N):
    # h in SL2(Z) with bottom row == (c,d) mod N
    for k in range(0,4*N*N):
        for dd in [d+N*j for j in range(-N,N+1)]:
            cc=c+N*(k%(2*N)-N)
            if math.gcd(cc,dd)==1:
                # a,b with a*dd - b*cc = 1
                g,x,y=egcd(dd,cc)   # x*dd + y*cc = 1
                return (x,-y,cc,dd)
    raise RuntimeError
def egcd(a,b):
    if b==0: return (a,1,0) if a>0 else (-a,-1,0)
    g,x,y=egcd(b,a%b); return (g,y,x-(a//b)*y)

def rep(k,N):
    red,(c,d)=k; h=lift(c,d,N); f=act(h,red)
    assert key(f,N)==k, (k,f,key(f,N))
    return f

def run(N, lower, poles, Dmax):
    """lower: list of (M,d) degeneracy maps X_0(N)->X_0(M), tau -> d tau, along which Delta vanishes at level M."""
    pts={}; rels={}
    todo=[key(f,N) for f in poles]
    for k in todo: pts[k]=1
    while todo:
        k=todo.pop()
        f=rep(k,N)
        for (M,d) in lower:
            fQ=scale(f,d,1); kQ=(M,d,key(fQ,M))
            if kQ in rels: continue
            fib=fibre2(fQ,M,N,d)
            assert k in fib
            if any(abs(disc(r[0]))>Dmax for r in fib): rels[kQ]=None; continue
            rels[kQ]=fib
            for r in fib:
                if r not in pts: pts[r]=1; todo.append(r)
    R=[v for v in rels.values() if v]
    idx={k:i for i,k in enumerate(pts)}
    return pts, R, idx

def in_span(R, idx, target):
    n=len(idx)
    rows=[[0]*n for _ in R]
    for i,rel in enumerate(R):
        for k in rel: rows[i][idx[k]]+=1
    A=flint.fmpq_mat(rows) if rows else None
    r1=A.rank() if rows else 0
    t=[0]*n
    for k,c in target.items(): t[idx[k]]+=c
    B=flint.fmpq_mat(rows+[t]); r2=B.rank()
    return r1==r2, r1, n

def run2(N, Ls, poles, Dmax, Dmax_up=None):
    """Ls: list of (L, e_list, lower_list): relations at level L from known-zero levels (M,d), pushed to N by tau->e tau."""
    Dmax_up=Dmax_up or 4*Dmax
    pts={}; rels={}
    todo=[key(f,N) for f in poles]
    for k in todo: pts[k]=1
    while todo:
        k=todo.pop(); f=rep(k,N)
        for (L,es,lower) in Ls:
            for e in es:
                ups = [key(f,N)] if L==N else fibre2(f,N,L,e)
                for kL in ups:
                    fL=rep(kL,L)
                    if abs(disc(kL[0]))>Dmax_up: continue
                    for (M,d) in lower:
                        fQ=scale(fL,d,1); kQ=(L,e,M,d,key(fQ,M))
                        if kQ in rels: continue
                        fib=fibre2(fQ,M,L,d)
                        if any(abs(disc(r[0]))>Dmax_up for r in fib): rels[kQ]=None; continue
                        img={}
                        for r in fib:
                            kk=key(scale(rep(r,L),e,1),N) if L!=N else r
                            img[kk]=img.get(kk,0)+1
                        if any(abs(disc(r[0]))>Dmax for r in img): rels[kQ]=None; continue
                        rels[kQ]=img
                        for r in img:
                            if r not in pts: pts[r]=1; todo.append(r)
    R=[v for v in rels.values() if v]
    idx={k:i for i,k in enumerate(pts)}
    return pts,R,idx

def in_span2(R,idx,target):
    n=len(idx); rows=[]
    for rel in R:
        row=[0]*n
        for k,c in rel.items(): row[idx[k]]+=c
        rows.append(row)
    r1=flint.fmpq_mat(rows).rank()
    t=[0]*n
    for k,c in target.items(): t[idx[k]]+=c
    r2=flint.fmpq_mat(rows+[t]).rank()
    return r1==r2, r1, n


def rationality_check():
    import sympy as sp
    x1, y1, x2, y2, s, p, u, v, w = sp.symbols('x1 y1 x2 y2 s p u v w')
    sol = sp.solve([y1**2 - x1*(x1**2 - s*x1 + p), y2**2 - x2*(x2**2 - s*x2 + p)], [s, p], dict=True)[0]
    disc = sp.together(sol[s]**2 - 4*sol[p])                      # (a-b)^2 for y^2 = x(x-a)(x-b)
    Nn = sp.factor(sp.numer(sp.together(disc.subs({x1: 1, x2: u}).subs({y2: v*y1}).subs(y1**2, w))))
    A, C = u - v**2, u*(u - 1)**2
    Bc = sp.expand(Nn - A**2*w**2 - C**2)
    ok = sp.degree(Bc, w) == 1 and sp.expand(Bc - w*sp.Poly(Bc, w).coeff_monomial(w)) == 0
    return ok, Nn, sp.factor(sp.Poly(Bc, w).coeff_monomial(w))


if __name__ == '__main__':
    import os
    out = []
    ok, Nn, Bw = rationality_check()
    out.append(f'Part 1: N = A^2 w^2 + B w + C^2 with A = u - v^2, C = u(u-1)^2, B = {Bw}: {ok}')
    up, um = (24, 8, 1), (8, -8, 3)
    out.append(f'L8 poles: u+ {up} tau={tau(up)}, u- {um} tau={tau(um)}, W_8(u+) = u-: '
               f'{key(prim(up[2]*64, -up[1]*8, up[0]), 8) == key(um, 8)}')
    named = {'a': (8, 0, 1), 'b': (24, -16, 3), 'u+': up, 'u-': um}
    inv = {key(f, 8): n for n, f in named.items()}
    tot = {}
    for coef, (M, d, fQ) in [(1, (2, 2, (2, 0, 1))), (-1, (4, 1, (8, -8, 3))), (-1, (4, 2, (2, 0, 1)))]:
        fib = fibre2(fQ, M, 8, d)
        out.append(f'  relation from level {M}, tau -> {d} tau, Q = root of {fQ}: fibre {sorted(inv.get(k, str(k)) for k in fib)}, coefficient {coef}')
        for k in fib: tot[k] = tot.get(k, 0) + coef
    out.append(f'  sum = {{{", ".join(f"{inv.get(k, k)}: {c}" for k, c in tot.items() if c)}}}  (so Delta_u+ = Delta_u- given levels 2 and 4)')
    for Dmax in (128, 512):
        pts, R, idx = run2(8, [(8, [1], [(2, 1), (2, 2), (2, 4)])], [up, um], Dmax)
        out.append(f'  L8, level 2 only, |D| <= {Dmax}: u+ - u- in span: {in_span2(R, idx, {key(up, 8): 1, key(um, 8): -1})[0]}')
    up6, um6 = (6, 0, 1), (30, 24, 5)
    out.append(f'(17,6,72) poles: {up6}, {um6}')
    for Dmax in (96, 384, 864):
        Ls = [(6, [1], [(2, 1), (2, 3), (3, 1), (3, 2)]),
              (12, [1, 2], [(2, 1), (2, 2), (2, 3), (2, 6), (3, 1), (3, 2), (3, 4), (4, 1), (4, 3)])]
        pts, R, idx = run2(6, Ls, [up6, um6], Dmax)
        kp, km = key(up6, 6), key(um6, 6)
        res = {nm: in_span2(R, idx, t)[0] for nm, t in [('u+', {kp: 1}), ('u+ - u-', {kp: 1, km: -1}), ('u+ + u-', {kp: 1, km: 1})]}
        r, n = in_span2(R, idx, {kp: 1})[1:]
        out.append(f'  (17,6,72), levels 1-4 (4 via 12), |D| <= {Dmax}: {n} points, {len(R)} relations, rank {r}, in span: {res}')
    txt = '\n'.join(out); print(txt)
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'anomalous', 'families', 'motz')
    os.makedirs(d, exist_ok=True); open(os.path.join(d, 'relations.txt'), 'w').write(txt + '\n')

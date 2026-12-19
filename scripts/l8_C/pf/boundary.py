"""Kernel step: if D H = 0 then H = R(x^p).  Bound the shape of R from pole orders at 0,+-1 and the degree at infinity,
and compute the coefficients of R that can be non-zero.  Bounds are 'per p' linear forms a*p + b, checked for p >= 11."""
import sys; sys.path.insert(0,'.')
from psym import *
PTS=[0,1,-1]
def ordpole(f,a):
    """pole order of rational f at x=a (a finite) or at infinity (a='inf'); 0 if regular"""
    f=sp.together(f); n,d=sp.fraction(f)
    if a=='inf': return max(0,sp.degree(n,x)-sp.degree(d,x))
    o=0; dd=sp.Poly(d,x); nn=sp.Poly(n,x)
    while dd.eval(a)==0: dd=sp.Poly(sp.quo(dd.as_expr(),x-a),x); o+=1
    on=0
    while nn.eval(a)==0: nn=sp.Poly(sp.quo(nn.as_expr(),x-a),x); on+=1
    return max(0,o-on)
def val(f,a):
    f=sp.together(f)
    if a=='inf': return sp.limit(f,x,sp.oo)
    return sp.simplify(f.subs(x,a))
def Xzero_order(c,a):
    """order of vanishing at x=a of coefficient c(X) via (X-a^p)=(x-a)^p : returns multiplicity mu (zero of order p*mu)"""
    c=sp.together(c); n,d=sp.fraction(c)
    def mult(P):
        P=sp.Poly(P,X); m=0
        while P.degree()>=0 and P.eval(a)==0: P=sp.Poly(sp.quo(P.as_expr(),X-a),X); m+=1
        return m
    return mult(n)-mult(d)
def atom_pole(at,a):
    """(alpha,beta): pole order <= alpha*(p-1)+beta*p"""
    if at[0]=='L': m=ordpole(ARG[at[2]],a); return (m,0)
    if at==('lam','A'): return (1,0) if a==1 else ((0,0) if a!='inf' else (-1,1)) # lam_A=-L1(x)/(1-X): at inf degree <= (p-1)-p
    if at==('lam','B'): return (1,0) if a==-1 else ((0,0) if a!='inf' else (-1,1))
    return (0,0)
def term_bound(k,c,a):
    al=0; be=0
    for at in k:
        u,v=atom_pole(at,a); al+=u; be+=v
    if a=='inf':
        dX=sp.degree(sp.fraction(sp.together(c))[0],X)-sp.degree(sp.fraction(sp.together(c))[1],X)
        # lam at inf: -L1/(1-X): numerator degree p-1, denominator p  -> encode as (p-1) - p
        return al*(1)+0, be, dX   # degree <= al*(p-1) - (#lam)*... handled below
    mu=Xzero_order(c,a)
    return al,be,mu
def check_poles(H, extra_atoms_poles=None):
    """returns list of (a, max bound) ; pole order at a <= A*(p-1) - mu*p ; need < p"""
    rep={}
    for a in PTS:
        worst=-10**9
        for k,c in H.d.items():
            al=0
            for at in k: al+=atom_pole(at,a)[0]
            if extra_atoms_poles:
                for at in k: al+=extra_atoms_poles.get((at,a),0)
            mu=Xzero_order(c,a)
            # bound al*(p-1) - mu*p  < p for all p>=11  <=> al-mu<=1
            worst=max(worst,al-mu)
        rep[a]=worst
    return rep
def deg_inf(H):
    """degree at infinity <= max over terms of dX*p + sum atoms deg ; atom deg: L(s,f): m(p-1); lam: -1 ; returns (p-coefficient, const) maximal as list per term"""
    out=[]
    for k,c in H.d.items():
        n,d=sp.fraction(sp.together(c)); dX=sp.degree(n,X)-sp.degree(d,X)
        a=0; nl=0
        for at in k:
            if at[0]=='L': a+=ordpole(ARG[at[2]],'inf')
            elif at[0]=='lam': nl+=1
        out.append((k,c,dX,a,nl))   # degree <= dX*p + a*(p-1) - nl
    return out
def const_val(s,cval):
    cval=sp.Rational(cval)
    return Lconst(s,cval)
def value_at(H,a):
    """H(a) as E (constants) if every atom regular at a; a in {0} or 'inf' (limit of coefficient-free part)"""
    r=E()
    for k,c in H.d.items():
        cv=sp.simplify(sp.together(c).subs({x:0,X:0})) if a==0 else None
        term=ONE.mulc(cv)
        for at in k:
            if at[0]=='L':
                fv=val(ARG[at[2]],a)
                term=term.mul(Lconst(at[1],fv))
            elif at[0]=='lam': term=E(); break   # lam_A(0)=lam(1)=0, lam_B(0)=0
            else: term=term.mul(atomE(at))
        r.add(term)
    return r.simp()
def coeff_xp_inf(H):
    """[x^p] of the expansion at infinity, valid when: terms with dX=1 have all L-atoms regular at inf and no lam; terms with dX=0 have degree<p"""
    r=E(); ok=True
    for k,c,dX,a,nl in deg_inf(H):
        if dX>=2: ok=False; continue
        if dX==1:
            if a>0 or nl>0:
                # degree of atom part <= a(p-1)-nl; contributes to x^p only via its x^0 coefficient
                if nl>0 and a==0: continue   # atom part O(1/x)
                ok=False; continue
            n,d=sp.fraction(sp.together(c)); lead=sp.Poly(n,X).coeff_monomial(X**dX)/sp.Poly(d,X).LC() if sp.degree(d,X)==0 else None
            if lead is None: ok=False; continue
            term=ONE.mulc(lead)
            for at in k:
                if at[0]=='L': term=term.mul(Lconst(at[1],val(ARG[at[2]],'inf')))
                else: term=term.mul(atomE(at))
            r.add(term)
        else:
            if a-nl>=2 or (a>=2): ok=False   # degree a(p-1)-nl might reach p
    return r.simp(), ok
def report(name,H):
    P=check_poles(H)
    degs=deg_inf(H); maxdX=max(d[2] for d in degs)
    r1,ok1=coeff_xp_inf(H)
    r0=value_at(H,0)
    print(name,'poles(al-mu per pt, need<=1):',P,' max X-degree',maxdX,' r1 ok',ok1,'r1=',dict(r1.d),' r0=',dict(r0.d))
    return all(v<=1 for v in P.values()) and maxdX<=1 and ok1 and not r1.d and not r0.d

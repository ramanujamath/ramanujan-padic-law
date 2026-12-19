import sys; sys.path.insert(0,'.')
from d2 import *
import psym
def val_dict(rel, a):
    """value of relation (kernel dict) at x=a in {0,1}: X=a"""
    r=E()
    for key,c in rel.items():
        if key[0]=='const':
            cb,cq=c; j=key[1]; w=sp.Integer(a)**j
            r.add(atomE(('B',)).mulc(sp.Rational(cb.numerator,cb.denominator)*w))
            r.add(E.of({(('q',),('q',),('q',)):sp.Rational(cq.numerator,cq.denominator)*w})); continue
        j,k=key; w=sp.Rational(c.numerator,c.denominator)*sp.Integer(a)**j
        def L(s,f):
            v=sp.sympify(str(f)).subs(sp.Symbol('x'),a); v=sp.simplify(v)
            assert v.is_finite, (f,a)
            return psym.Lconst(s,v)
        def g1(g): return atomE(('q',)) if g=='q' else L(1,'x' if g=='x' else 'x+1')
        if k[0]=='L3': t=L(3,k[1])
        elif k[0]=='L1L2': t=g1(k[1]).mul(L(2,k[2]))
        elif k[0]=='L1^3':
            t=ONE
            for g in k[1]: t=t.mul(g1(g))
        r.add(t.mulc(w))
    return r.simp()
def r_top(F,d):
    """[x^{dp}] at infinity, F in E-form; returns (E, ok)"""
    r=E(); ok=True; why=[]
    for k,c in F.d.items():
        n,dd=sp.fraction(sp.together(c)); assert sp.degree(dd,X)==0
        P=sp.Poly(n,X); dX=P.degree()
        a=sum(ordpole(ARG[at[2]],'inf') for at in k if at[0]=='L'); nl=sum(1 for at in k if at[0]=='lam')
        polyL=[at for at in k if at[0]=='L' and ordpole(ARG[at[2]],'inf')>0]
        for jj in range(dX+1):
            cj=P.coeff_monomial(X**jj)/sp.Poly(dd,X).LC()
            if cj==0: continue
            # term cj X^jj M ; need [x^{(d-jj)p}] of M at infinity
            m=d-jj
            deg=a  # M degree <= a(p-1) - nl
            if m<0:
                if a==0 and nl==0: ok=False; why.append(('deep',k,jj)); 
                elif nl>0 and a==0: pass   # lam-products: exponents never multiple of p? only single lam safe
                else: ok=False; why.append(('deep2',k,jj))
                if nl>=2: ok=False; why.append(('lam2',k))
                continue
            if m==0:
                if a>0:
                    # polynomial atoms: [x^0] = value at 0 of polynomial part only if single linear/x^2 atom and nothing else with negative powers
                    if len(polyL)==1 and nl==0 and len(k)==1 or (len(polyL)==1 and nl==0 and all(at[0]!='L' or at in polyL for at in k)):
                        f=ARG[polyL[0][2]]
                        if sp.degree(sp.fraction(sp.together(f))[1],x)==0 and (sp.degree(f,x)==1 or sp.expand(f) in (x**2,1-x**2)):
                            t=ONE.mulc(cj)
                            for at in k:
                                if at in polyL: t=t.mul(psym.Lconst(at[1],f.subs(x,0)))
                                else: t=t.mul(atomE(at))
                            r.add(t); continue
                    ok=False; why.append(('m0',k,jj)); continue
                if nl>0: continue  # lam -> 0 at infinity
                t=ONE.mulc(cj)
                for at in k:
                    if at[0]=='L': t=t.mul(psym.Lconst(at[1],sp.limit(ARG[at[2]],x,sp.oo)))
                    else: t=t.mul(atomE(at))
                r.add(t); continue
            # m>=1: need [x^{mp}] of M; M degree <= a(p-1)-nl
            if a*1 < m or (a==m and nl>=0 and False): continue
            if a<=m: continue   # degree a(p-1)-nl < mp
            # polynomial atoms with linear args or x^2/1-x^2 alone: no x^{mp}, m>=1
            if len(k)==1 and polyL:
                f=ARG[polyL[0][2]]
                if sp.degree(sp.fraction(sp.together(f))[1],x)==0 and (sp.degree(f,x)==1 or sp.expand(f) in (x**2,1-x**2)): continue
            ok=False; why.append(('mp',k,jj,m))
    return r.simp(),ok,why
def top_check(i,fname='../kernel_reg_4.pkl'):
    A,K=pickle.load(open(fname,'rb')); rel=K[i]
    F=load_rel(i,fname)
    v0=val_dict(rel,0); v1=val_dict(rel,1)
    maxd=max(sp.Poly(sp.fraction(sp.together(c))[0],X).degree() for c in F.d.values())
    print('relation',i,'poles',check_poles(F),'max X-degree',maxd)
    print('  F(0)=',dict(v0.d),' F(1)=',dict(v1.d))
    for d in range(1,maxd+1):
        r,ok,why=r_top(F,d); print('  r_%d'%d,dict(r.d),'ok',ok,why[:4])
if __name__=='__main__':
    for i in map(int,sys.argv[1:]): top_check(i)

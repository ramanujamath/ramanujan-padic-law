"""Checks every step of the proofs of (D1), (K50), (K55) for all primes p >= 11 (see rem:p3L8 (14))."""
import sys; sys.path.insert(0,'.')
from topcheck import *
from d1 import RHS_D1, DZ_D1
def degbound_ok(H,limit):
    """max over terms of dX*p + a(p-1) - nl < limit*p for all p>=11  <=> dX + a <= limit (with a(p-1) slack) """
    for k,c in H.d.items():
        n,dd=sp.fraction(sp.together(c)); dX=sp.degree(n,X)-sp.degree(dd,X)
        a=sum(ordpole(ARG[at[2]],'inf') for at in k if at[0]=='L')
        if a>0 and dX+a>limit: return False
        if a==0 and dX>=limit: return False
    return True
def nodes_ok(S):
    ok=True
    for b,G in S.items():
        assert b in [('1','1'),('1','x - 1'),('1','x + 1')], b
        c1=not split(D(G))
        P=check_poles(G); c2=all(v<=1 for v in P.values())
        c3=not value_at(G,0).d
        if degbound_ok(G,2): c4=True; info='deg<2p'
        else:
            # degree < 3p and leading [x^{2p}] = 0 for the nodes 1/(x-+1) (Cartier gives R(+-1)=0, R(0)=0)
            r2,okr,why=r_top(G,2)
            c4=degbound_ok(G,3) and (b==('1','1') or (okr and not r2.d)); info='deg<3p, [x^2p]=%s ok=%s'%(dict(r2.d),okr)
        print('   node',b,'DG=0:',c1,'poles<p:',c2,'G(0)=0:',c3,info,c4)
        ok&=c1 and c2 and c3 and c4
    return ok
def prove_K(i,fname='../kernel_reg_4.pkl'):
    A,K=pickle.load(open(fname,'rb')); rel=K[i]; F=load_rel(i,fname)
    print('== K%d'%i)
    ok=nodes_ok(split(D(F)))
    P=check_poles(F); c2=all(v<=1 for v in P.values())
    c3=degbound_ok(F,3)
    v0=val_dict(rel,0); v1=val_dict(rel,1); r2,okr,_=r_top(F,2)
    print('   top poles<p:',c2,'deg<3p:',c3,'F(0)=0:',not v0.d,'F(1)=0:',not v1.d,'[x^2p]=0:',okr and not r2.d)
    return ok and c2 and c3 and not v0.d and not v1.d and okr and not r2.d
def prove_D1():
    print('== D1')
    R=RHS_D1(); S=split(DZ_D1().add(D(R),-1).simp())
    ok=nodes_ok(S)
    # top: F = Z - R, Z polynomial of degree p-1 with Z(0)=0; R(X) has degree <= 1 since deg F < 2p
    P=check_poles(R); c2=all(v<=1 for v in P.values()); c3=degbound_ok(R,2)
    r1,okr=coeff_xp_inf(R.mulc(-1)); v0=value_at(R,0)
    print('   top poles<p:',c2,'deg<2p:',c3,'F(0)=0:',not v0.d,'[x^p]=0:',okr and not r1.d)
    return ok and c2 and c3 and not v0.d and okr and not r1.d
if __name__=='__main__':
    res={'D1':prove_D1(),'K50':prove_K(50),'K55':prove_K(55)}
    print('RESULT',res)

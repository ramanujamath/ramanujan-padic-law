"""Round 3 (four large series): fit the first p-adic digit of the companion sum T1 against the p^2-term logarithm X and lambda_l, under all twists by chi_D, (m/p) and the sign e of v_{p-1}/p. Input /tmp/large4_comp_i.json from scripts/large4_companion.py i PMAX. Usage: python3 scripts/large4_t1_first_digit.py i"""
import json,sys,math
import os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from large4_companion import lll_mod
from fractions import Fraction as Fr
i=int(sys.argv[1]); R=json.load(open(f'/tmp/large4_comp_{i}.json'))
def tw_(r):
    e = 1 if (-r['vp1']//r['p'])%r['p']==1 else -1
    return {'1':1,'c':r['chi'],'t':r['tw'],'e':e,'ct':r['chi']*r['tw'],'ce':r['chi']*e,'te':r['tw']*e,'cte':r['chi']*r['tw']*e}
def feats(r, mod):
    base={'X':r['Xc']}; base.update({f'lam{l}':v for l,v in r['lam'].items()})
    f={}
    for k,v in base.items():
        for tn,tv in tw_(r).items(): f[tn+'*'+k]=tv*v%mod
    return f
nfit=150
F=[feats(r,r['p']) for r in R]; names=list(F[0])
sol=lll_mod([(r['p'],r['T1']%r['p']) for r in R[:nfit]],[[F[j][n] for j in range(nfit)] for n in names])
b=min(sol,key=lambda v:max(abs(x) for x in v))
co={n:Fr(x,b[-1]) for n,x in zip(names,b[:-1]) if x}
ok=sum(1 for j in range(nfit,len(R)) if sum(c.numerator*pow(c.denominator,-1,R[j]['p'])*F[j][n] for n,c in co.items())%R[j]['p']==R[j]['T1']%R[j]['p'])
print({k:str(v) for k,v in co.items()}, ok, len(R)-nfit)

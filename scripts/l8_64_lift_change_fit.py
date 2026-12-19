"""Fit D_p/p^2 against t0^i * (lift change), i <= 5, on half the split primes; check on the rest. Run after l8_64_lift_change.py."""
import sys, pickle; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import lll_fit
from fractions import Fraction as Fr
out=pickle.load(open('/tmp/l8_64_lift.pkl','rb'))
for which,idx in (('eps',3),('dely',4)):
    seen=set(); tr=[]
    for r in out:
        if r[0] in seen: continue
        seen.add(r[0]); tr.append(r)
    feats=lambda r:[pow(r[1],i,r[0])*r[idx]%r[0] for i in range(6)]
    half=len(tr)//2
    sol=lll_fit([(r[0],r[5]) for r in tr[:half]],[[feats(r)[j] for r in tr[:half]] for j in range(6)])
    if not sol: print(which,'none'); continue
    b=min(sol,key=lambda v:max(abs(x) for x in v)); co=[Fr(x,b[-1]) for x in b[:-1]]
    ok=tot=0
    for r in out:
        if r[0] in [x[0] for x in tr[:half]]: continue
        p=r[0]
        if any(c.denominator%p==0 for c in co): continue
        tot+=1; ok+=(sum(c.numerator*pow(c.denominator,-1,p)*f for c,f in zip(co,feats(r)))-r[5])%p==0
    print(which,[str(c) for c in co],'held',ok,'/',tot, 'height',max(map(abs,b)))

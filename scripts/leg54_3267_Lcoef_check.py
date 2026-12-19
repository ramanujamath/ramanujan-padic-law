"""Leg54 at -1/3267: is the L(3-p,chi_-15) coefficient of the fitted Conjecture B determined? (2026-12-19)
Rebuilds the 661 features of fit_p3q2 (LEAN, EXTRA_ALL: finite dilogs in Q(sqrt5), Q(sqrt-15), Q(sqrt-3)) at the 384 primes of data/anomalous/60.txt,
checks the published fit (fit_p3q2_lean_extra.json), finds by LLL that L-15 is a combination of 49 other features (26 of them dilogs in Q(sqrt-15)),
held out 188/188, and builds the equivalent fit with L coefficient 7/2 (obs:eisc), which holds at all 384 primes."""
import sys, os, json
sys.path.insert(0,'/home/claude/ramanujan-padic-law/scripts')
os.environ.update(EXTRA_ALL='1', LEAN='1', QW='10', QU='10', QCAP='400', RATN='60', RATB='200', PMAX=os.environ.get('PMAX','3000'))
import fit_p3q2 as M
cap={}
def fake(rows,cols):
    cap['go']=1; return None
orig=M.lll_fit
M.lll_fit=fake
# capture rows and F by wrapping fit internals: re-run fit and grab locals via sys.settrace
import inspect
frames={}
def tracer(frame,event,arg):
    if event=='return' and frame.f_code.co_name=='fit': frames['loc']=dict(frame.f_locals)
    return tracer
recs={r['i']:r for r in json.load(open('/home/claude/ramanujan-padic-law/data/anomalous/fit_quadsub.json')) if 'terms' in r}
sys.settrace(tracer); out=M.fit(recs[60]); sys.settrace(None)
loc=frames['loc']; rows=loc['rows']; F=loc['F']
print('rows',len(rows),'features',len(F))
pub=json.load(open('/home/claude/ramanujan-padic-law/data/anomalous/fit_p3q2_lean_extra.json'))
pub=[x for x in pub if x['i']==60][0]['fit']
from fractions import Fraction as Fr
missing=[k for k in pub if k not in F]; print('missing',len(missing),missing[:10])
def check(coefs):
    ok=bad=0
    for j,(p,v) in enumerate(rows):
        s=0; skip=False
        for k,c in coefs.items():
            c=Fr(c)
            if c.denominator%p==0: skip=True;break
            s+=c.numerator*pow(c.denominator,-1,p)*F[k][j]
        if skip: continue
        if s%p==v: ok+=1
        else: bad+=1
    return ok,bad
if not missing:
    print('published fit:',check(pub))
    c2=dict(pub); c2['L-15']='7/2'; print('with L=7/2 others fixed:',check(c2))
    # is L-15 in the span of the other published features?  LLL: target = L-15 column
    names=[k for k in pub if k!='L-15']
    Lcol=F['L-15']
    fitn=len(names)+60
    sol=orig([(rows[j][0],Lcol[j]) for j in range(fitn)],[F[n][:fitn] for n in names])
    print('span test sol:', None if not sol else 'found')
    if sol:
        b=min(sol,key=lambda v:max(abs(x) for x in v))
        coefs={n:Fr(c,b[-1]) for n,c in zip(names,b[:-1]) if c}
        ok=bad=0
        for j in range(fitn,len(rows)):
            p=rows[j][0]
            if b[-1]%p==0: continue
            val=sum(b[k]*F[names[k]][j] for k in range(len(names)))*pow(b[-1],-1,p)%p
            ok+= val==Lcol[j]%p; bad+= val!=Lcol[j]%p
        print('L-15 = combination of others: heldout',ok,'/',ok+bad,'height',max(map(abs,b)))
        json.dump({k:str(v) for k,v in coefs.items()},open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','anomalous','outside','leg54_3267_L15_relation.json'),'w'),indent=0)
rel={k:Fr(v) for k,v in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','anomalous','outside','leg54_3267_L15_relation.json'))).items()}
c3={k:Fr(v) for k,v in pub.items()}
d=Fr(7,2)-Fr(1,5); c3['L-15']=Fr(7,2)
for k,v in rel.items(): c3[k]=c3.get(k,0)-d*v
c3={k:v for k,v in c3.items() if v}
print('alternative fit with L=7/2:',check(c3))
print('relation uses', len(rel),'features; Q(sqrt-15) ones:', sum(1 for k in rel if k.startswith('[-15]')), 'Q(sqrt-3):', sum(1 for k in rel if k.startswith('[-3]')))
json.dump({k:str(v) for k,v in c3.items()},open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','anomalous','outside','leg54_3267_fit_L72.json'),'w'),indent=0)

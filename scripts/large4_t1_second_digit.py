"""Round 3 (four large series): fit the second p-adic digit of T1, after removing the given first-digit lift, against chi_D L, products and linear terms of first-order logs (individual generators IDX of the p^2 term and lambda_l), with the twists listed; options DIL=1 (rational S-unit dilogarithms), QDIL=m (small quadratic S-unit dilogarithms), LEX=d,... (other L-values). Usage: python3 scripts/large4_t1_second_digit.py i '{"t*X":"25"}' 1,t 0,1"""
import json,sys
import os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from large4_companion import lll_mod
from fractions import Fraction as Fr
i=int(sys.argv[1]); R=json.load(open(f'/tmp/large4_comp_{i}.json'))
first=json.loads(sys.argv[2])   # {"t*X": "-31211"} : coefficients of first digit, applied to mod p^2 lifts
def tw_(r):
    e = 1 if (-r['vp1']//r['p'])%r['p']==1 else -1
    return {'1':1,'c':r['chi'],'t':r['tw'],'e':e,'ct':r['chi']*r['tw'],'ce':r['chi']*e,'te':r['tw']*e,'cte':r['chi']*r['tw']*e}
TW=sys.argv[3].split(',')
IDX=[int(x) for x in sys.argv[4].split(',')] if len(sys.argv)>4 and sys.argv[4] else []
def base(r):
    b={'X':r['Xc']} if not IDX else {}
    for j in IDX: b[f'I{j}']=r['il'][j]
    b.update({f'lam{l}':v for l,v in r['lam'].items()}); return b
B0=None
import os
from fit_p3dilog import sunits, li2
import sympy as sp
DIL=sunits(sp.primefactors(6*__import__('anomalous_catalogue').SERIES[i][1].denominator),2000) if os.environ.get('DIL') else []
QD=[];QT={}
if os.environ.get('QDIL'):
    from fit_p3q2 import quad_sunits2
    from fit_p3quad import li2_table
    mm=int(os.environ['QDIL'])
    QD=quad_sunits2(mm, sp.primefactors(6*__import__('anomalous_catalogue').SERIES[i][1].denominator), U=30, WMAX=60, cap=int(os.environ.get('QCAP','20')))
    QT=li2_table(mm, QD, 11, 3000)
LEX=[int(x) for x in os.environ.get('LEX','').split(',') if x]; LVX={}
for dd in LEX:
    LVX[dd]={int(a.split()[0]):int(a.split()[1]) for a in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','lvals',f'odd_{dd}.txt')) if a.split()[1]!='ERR'}
rows=[];F=[]
for r in R:
    p=r['p'];M=p*p;T=tw_(r);B=base(r)
    lift=0
    for k,c in first.items():
        tn,bn=k.split('*'); c=Fr(c); lift+=T[tn]*c.numerator*pow(c.denominator,-1,M)*dict(B,X=r['Xc'])[bn]
    d=(r['T1']-lift)%M
    if d%p: print('first digit fails at',p); sys.exit()
    rows.append((p,d//p))
    f={}
    for tn in TW:
        f[tn+'*L']=T[tn]*r['chi']*r['L']%p
    for dd in LEX:
        if p in LVX[dd]:
            for tn in TW: f[f'{tn}*L{dd}']=T[tn]*LVX[dd][p]%p
        else: f.update({f'{tn}*L{dd}':0 for tn in TW})
    bk=list(B)
    for a in range(len(bk)):
        for b2 in range(a,len(bk)):
            for tn in TW: f[f'{tn}*{bk[a]}*{bk[b2]}']=T[tn]*(B[bk[a]]%p)*(B[bk[b2]]%p)%p
    for k in bk:
        for tn in TW: f[f'{tn}*lin{k}']=T[tn]*B[k]%p
    if DIL:
        for x in DIL:
            v=li2(x,p) if all(t_%p for t_ in (x.numerator,x.denominator)) else 0
            for tn in TW: f[f'{tn}*Li2({x})']=T[tn]*v%p
    for j,e_ in enumerate(QD):
        v=QT.get(p,[None]*len(QD))[j]; aa,bb=v if v else (0,0)
        for tn in TW: f[f'{tn}*Li2a{e_}']=T[tn]*aa%p; f[f'{tn}*tw*Li2b{e_}']=T[tn]*T['t']*bb%p
    F.append(f)
names=list(F[0]); nfit=min(len(rows)-60, len(names)+80)
sol=lll_mod([(p,t) for p,t in rows[:nfit]],[[F[j][n] for j in range(nfit)] for n in names])
if not sol: print('no sol',len(names)); sys.exit()
b=min(sol,key=lambda v:max(abs(x) for x in v))
co={n:Fr(x,b[-1]) for n,x in zip(names,b[:-1]) if x}
ok=sum(1 for j in range(nfit,len(rows)) if sum(c.numerator*pow(c.denominator,-1,rows[j][0])*F[j][n] for n,c in co.items())%rows[j][0]==rows[j][1])
print('nfeat',len(names),'nfit',nfit,{k:str(v) for k,v in co.items()}, ok,'/',len(rows)-nfit)

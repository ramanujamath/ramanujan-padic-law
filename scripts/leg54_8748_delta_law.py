"""Round 19 (agent-M): truncation defect for Leg54 at 1/8748 (SERIES index 61).
d_p = S_p - (5/p)(A/alpha) T_p mod p^4, T_p the main-paper truncated sum at w0=-1/8640.
Part 1: valuations. Part 2: p^2 coefficient fit (q_l, twists). Part 3: p^3 coefficient fits (negative)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import SERIES, load
from fractions import Fraction as Fr
from collections import Counter
i=61; fam,z,A,B,D=SERIES[i]
w0=Fr(-1,8640); al=18; be=162
def md(x,M): x=Fr(x); return x.numerator*pow(x.denominator,-1,M)%M
rows=[]
for p,ch,S,L in load(i):
    if p<20 or p>1500: continue
    P=p**4; T=0; g=1; wn=1; w=md(w0,P)
    for n in range(p):
        T=(T+(al+be*n)*g*wn)%P
        if n==p-1: break
        g=g*md(Fr((2*n+2)*(2*n+1)*(3*n+3)*(3*n+2)*(3*n+1),(n+1)**5),P)%P
        wn=wn*w%P
    leg=1 if pow(5,(p-1)//2,p)==1 else -1
    d=(S-leg*md(Fr(A,al),P)*T)%P
    v=0;x=d
    while x%p==0 and v<4: x//=p; v+=1
    rows.append((p,ch,leg,v,d))
print(Counter(r[3] for r in rows))
import pickle; pickle.dump(rows,open('/tmp/d61.pkl','wb'))
# ---- part 2
import pickle
from fit_p2 import lll_fit
from fit_p3log import qlog
from fractions import Fraction as Fr
rows=pickle.load(open('/tmp/d61.pkl','rb'))
Ls=[2,3,5,17]
names=[]; F={}
for l in Ls:
    for tag in ('','chi','leg','chileg'): F[tag+f'q{l}']=[]
data=[]
for p,ch,leg,v,d in rows:
    data.append((p,(d//p**2)%p))
    for l in Ls:
        q=qlog(l,0,1,2,p)[0]%p
        for tag,f in (('',1),('chi',ch),('leg',leg),('chileg',ch*leg)): F[tag+f'q{l}'].append(f*q%p)
names=list(F); n=60
sol=lll_fit(data[:n],[F[k][:n] for k in names])
b=min(sol,key=lambda v:max(abs(x) for x in v))
ok=sum((sum(b[j]*F[k][i] for j,k in enumerate(names))-b[-1]*data[i][1])%data[i][0]==0 for i in range(n,len(data)))
print('held',ok,'/',len(data)-n,{k:str(Fr(b[j],b[-1])) for j,k in enumerate(names) if b[j]})
# ---- part 3 (three feature sets tried; none fits on held-out primes)
from fit_p2 import load
from fit_p3dilog import li2
rows=pickle.load(open("/tmp/d61.pkl","rb"))
Lcol={p:L for p,ch,S,L in load(61)}
def md(x,M): x=Fr(x); return x.numerator*pow(x.denominator,-1,M)%M
args=[Fr(1,81),Fr(80,81),Fr(1,9),Fr(8,9),Fr(1,3),Fr(1,2),Fr(1,4)]
S=[2,3,5]
data=[];F={}
def add(k,v): F.setdefault(k,[]).append(v)
for p,ch,leg,v,d in rows:
    P2=p*p
    X=(ch*(md(Fr(-2,5),P2)*qlog(2,0,1,2,p)[0]+md(Fr(-4,5),P2)*qlog(3,0,1,2,p)[0]))%P2
    e=(d-p*p*X)%p**4
    data.append((p,(e//p**3)%p))
    qs={l:qlog(l,0,1,2,p)[0]%p for l in S}
    add('L',Lcol[p]%p); add('chiL',ch*Lcol[p]%p); add('legL',leg*Lcol[p]%p); add('clL',ch*leg*Lcol[p]%p)
    for a in range(3):
        for b in range(a,3):
            q=qs[S[a]]*qs[S[b]]%p; add(f'q{S[a]}q{S[b]}',q); add(f'chiq{S[a]}q{S[b]}',ch*q%p); add(f'legq{S[a]}q{S[b]}',leg*q%p); add(f'clq{S[a]}q{S[b]}',ch*leg*q%p)
    for x in args:
        l=li2(x,p); add(f'Li2({x})',l); add(f'chiLi2({x})',ch*l%p); add(f'legLi2({x})',leg*l%p); add(f'clLi2({x})',ch*leg*l%p)
names=list(F); n=170
print(len(names))
sol=lll_fit(data[:n],[F[k][:n] for k in names])
if sol:
    b=min(sol,key=lambda v:max(abs(x) for x in v))
    ok=sum((sum(b[j]*F[k][i] for j,k in enumerate(names))-b[-1]*data[i][1])%data[i][0]==0 for i in range(n,len(data)))
    print('held',ok,'/',len(data)-n,'height',max(map(abs,b)),{k:str(Fr(b[j],b[-1])) for j,k in enumerate(names) if b[j]})

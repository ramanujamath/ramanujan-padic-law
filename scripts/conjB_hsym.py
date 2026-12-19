"""Search gamma in GL2+(Q) of the form T_u W T_v (W an Atkin-Lehner matrix of level M, u,v in (1/12)Z) with h|_4 gamma = +-h."""
import cmath, math, itertools, sys
from fractions import Fraction as F
def E4(tau):
    q=cmath.exp(2j*math.pi*tau); s=1; qn=q
    for n in range(1,400):
        c=240*sig3[n]*qn; s+=c; qn*=q
        if abs(qn)<1e-18: break
    return s
sig3=[0]+[sum(k**3 for k in range(1,n+1) if n%k==0) for n in range(1,401)]
GAM={(17,6,72):{1:-1/24,2:7/12,3:3/8,4:-2/3,6:-21/4,12:6},
 (9,3,27):{1:-1/40,2:9/20,3:21/20,4:-2/5,6:-189/10,9:-81/40,12:84/5,18:729/20,36:-162/5},
 (54,21,729):{1:-1/10,2:9/5,3:-9/10,4:-8/5,6:81/5,12:-72/5}}
fam=tuple(map(int,sys.argv[1].split(','))); g=GAM[fam]
def h(tau): return sum(v*E4(d*tau) for d,v in g.items())
def AL(e,M):
    m=M//e
    def eg(x,y):
        if y==0: return (x,1,0)
        gg,s,t=eg(y,x%y); return (gg,t,s-(x//y)*t)
    for c in range(1,60):
        if math.gcd(e,m*c)==1:
            _,d,mb=eg(e,m*c); return (F(e),F(-mb),F(M*c),F(e*d))
def mul(A,B):
    a,b,c,d=A; e,f,gg,hh=B; return (a*e+b*gg,a*f+b*hh,c*e+d*gg,c*f+d*hh)
Ws=[]
for M in [1,2,3,4,6,8,9,12,16,18,24,36,48,72,144]:
    for e in range(1,M+1):
        if M%e==0 and math.gcd(e,M//e)==1: Ws.append(('W%d^%d'%(e,M),AL(e,M) if e>1 else (F(1),F(0),F(0),F(1))))
ts=[0.1371+0.5113j,-0.2213+0.3871j]; H0=[h(x) for x in ts]
found={}
for (wn,W) in Ws:
    for u in range(12):
        for v in range(12):
            G=mul(mul((F(1),F(u,12),F(0),F(1)),W),(F(1),F(v,12),F(0),F(1)))
            a,b,c,d=[float(x) for x in G]; det=a*d-b*c
            sign=None; ok=True
            for x,H in zip(ts,H0):
                y=(a*x+b)/(c*x+d)
                if y.imag<0.02: ok=False; break
                val=h(y)*det**2/(c*x+d)**4/H
                s=round(val.real)
                if abs(val-s)>1e-8 or s not in (1,-1) or (sign is not None and s!=sign): ok=False; break
                sign=s
            if ok:
                key=(wn,sign)
                found.setdefault(key,[]).append((u,v,tuple(str(x) for x in G)))
for k,v in found.items(): print(k,len(v),v[:2])

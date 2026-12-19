import sys
sys.argv=[sys.argv[0]]
from fractions import Fraction as Fr
src=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'conjB_eisenstein_c.py')).read().split("import os\nROOT=")[0]
exec(src)
import sympy as sp
N=60
def series(a,b,c):
    mul,inv,sqrt1,expo,comp,revert=ser_ops(N)
    u,w=coeffs(a,b,c,N)
    f=u[:N]; gf=mul(w[:N],inv(f)); qt=[Fr(0)]+expo(gf)[:N-1]; t=revert(qt)
    return comp(f,t), t
def logser(s):  # s[0]=1
    # log via derivative: L' = s'/s
    n=len(s); L=[Fr(0)]*n
    # q d/dq log s = (q s')/s ; compute g = q s'/s
    qs=[i*s[i] for i in range(n)]
    g=[Fr(0)]*n
    for i in range(n):
        g[i]=qs[i]-sum(s[j]*g[i-j] for j in range(1,i+1))
    return [Fr(0)]+[g[i]/i for i in range(1,n)]
def sig(m): return sum(k for k in range(1,m+1) if m%k==0)
def solve(target,lead,levels):
    s=target[lead:]; s=[v/s[0] for v in s]; L=logser(s); M=len(L)
    for lev in levels:
        ds=sp.divisors(lev)
        A=sp.Matrix([[ (-Fr(sig(n//d),n//d) if n%d==0 else 0) for d in ds] for n in range(1,M)]); v=sp.Matrix([L[n] for n in range(1,M)])
        try:
            sol,par=A.gauss_jordan_solve(v)
        except ValueError: continue
        if par.shape[0]==0: return lev,dict(zip(ds,sol)),target[lead]
    return None
for fam in []:#(12,4,32),(10,3,9),(17,6,72),(9,3,27),(32,12,256),(54,21,729)]:
    fq,t=series(*fam)
    print(fam,' f:',solve(fq,0,[2,4,6,8,9,12,16,18,24,36,48,72]),'\n    t:',solve(t,1,[2,4,6,8,9,12,16,18,24,36,48,72]),flush=True)
fq,t=series(54,21,729)
mul,inv,sqrt1,expo,comp,revert=ser_ops(N)
f2=mul(fq,fq)
print('Leg54 f^2:',solve(f2,0,[6,12,18,24,36,72]))

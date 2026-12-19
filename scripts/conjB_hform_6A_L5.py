import sys
sys.argv=[sys.argv[0]]
from fractions import Fraction as Fr
exec(open(''+__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'conjB_find_eta.py')+'').read().split("for fam in")[0])
import sympy as sp, math
N=70
def kron(D,n): return int(sp.kronecker_symbol(D,n))
def E4(d,n):
    e=[Fr(0)]*n; e[0]=Fr(1)
    for m in range(1,n):
        if m%d==0: e[m]=240*sp.divisor_sigma(m//d,3)
    return e
def Echi(D,d,n,k=4):
    # E_k^{chi,chi}(d tau) = sum_n sum_{m|n} chi(m)chi(n/m) m^{k-1} q^{dn}
    e=[Fr(0)]*n
    for m in range(1,n):
        if m%d==0:
            M=m//d; e[m]=Fr(sum(kron(D,a)*kron(D,M//a)*a**(k-1) for a in sp.divisors(M)))
    return e
for fam in [(7,2,-8),(11,3,-1)]:
    a,b,c=fam
    fq,t=series(*fam)
    print(fam,'f:',[str(x) for x in fq[:10]],'t:',[str(x) for x in t[:10]])
    print('  f eta:',solve(fq,0,[2,3,4,5,6,8,10,12,15,20,24,30,40,60]))
    print('  t eta:',solve(t,1,[2,3,4,5,6,8,10,12,15,20,24,30,40,60]))
    mul,inv,sqrt1,expo,comp,revert=ser_ops(N)
    one=[Fr(1)]+[Fr(0)]*(N-1); t2=mul(t,t); t3=mul(t2,t); t4=mul(t3,t)
    poly=[one[i]-2*a*t[i]+6*c*t2[i]-2*a*c*t3[i]+c*c*t4[i] for i in range(N)]
    f2=mul(fq,fq); h=mul(mul(f2,f2),poly)
    print('  h:',[str(x) for x in h[:12]])
    for lev in [5,6,10,12,15,20,24,30,60]:
        cols=[];names=[]
        for d in sp.divisors(lev): cols.append(E4(d,N)); names.append(('E4',d))
        for D in [-3,-4,5,-8,8,12,-15,-20,-24,13,-7,21,-23,24,-39,40,-35]:
            m0=abs(D)
            for d in sp.divisors(lev):
                if (m0*m0*d) % 1==0 and lev*0==0:
                    cols.append(Echi(D,d,N)); names.append(('Echi',D,d))
        M=sp.Matrix([[col[n] for col in cols] for n in range(N)]); v=sp.Matrix(h)
        try:
            sol,par=M.gauss_jordan_solve(v); sol=sol.subs({p:0 for p in par})
            print('  level',lev,'FIT:',{names[i]:sol[i] for i in range(len(names)) if sol[i]!=0}); break
        except ValueError: pass
    else: print('  no Eisenstein fit up to level 60')

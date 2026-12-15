import sys
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import cm_line_cfamily as C
from fractions import Fraction as Fr
a,b,c=map(int,sys.argv[1:4]); p=int(sys.argv[4]); K=int(sys.argv[5])
C.P=p; mod=p**K
M=12*p
Phi=C.frob_rows(a,b,c,p,M)
import h1_frobenius as H
rp=H.r_coeffs(a,b,c,p,3,scale=p)
G0=[rp[n][0] if n<p else Fr(0) for n in range(M)]
D=[C.md(Phi[0][0][n]-G0[n],mod) for n in range(M)]
ap=[1,-4*a,16*c]
# a(x^p) series
for j in range(0,5):
    # multiply D by a(x^p)^j
    S=D[:]
    for _ in range(j):
        S=[(S[n]+(-4*a)*(S[n-p] if n>=p else 0)+16*c*(S[n-2*p] if n>=2*p else 0))%mod for n in range(M)]
    nz=[n for n in range(M) if S[n]%mod]
    print('a(x^p)^%d:'%j,'lowest',nz[0] if nz else None,'highest',nz[-1] if nz else None, ' (M=%d)'%M)
# also a(x)^j
for j in [p,2*p,3*p]:
    S=D[:]
    for _ in range(j):
        S=[(S[n]+(-4*a)*(S[n-1] if n>=1 else 0)+16*c*(S[n-2] if n>=2 else 0))%mod for n in range(M)]
    nz=[n for n in range(M) if S[n]%mod]
    print('a(x)^%d:'%j,'highest',nz[-1] if nz else None)

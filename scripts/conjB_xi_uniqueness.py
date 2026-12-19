"""cor:Efinite: uniqueness of the free multiple of F in xi: a(x)^{3p+1}(A+B theta)F mod p has nonzero coefficients in degrees [14p+2,17p)."""
import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import cm_line_cfamily as C
from fractions import Fraction as Fr
from math import comb
for (a,b,c,A,B,z,p) in [(12,4,32,1,6,Fr(1,64),11),(12,4,32,1,6,Fr(1,64),13),(12,4,32,1,6,Fr(1,64),17),(12,4,32,1,6,Fr(1,64),19),(10,3,9,1,5,Fr(1,54),11),(10,3,9,1,5,Fr(1,54),13),(17,6,72,4,35,Fr(1,81),11),(9,3,27,2,7,Fr(-1,54),11)]:
    C.P=p; M=17*p
    u=[Fr(1),Fr(b)]
    for n in range(1,M): u.append(((a*n*n+a*n+b)*u[n]-c*n*n*u[n-1])/((n+1)**2))
    S1=[(A+B*n)*comb(2*n,n)*u[n] for n in range(M)]
    Nn,_=C.reconstruct_eval(S1,[1,-4*a,16*c],z,p,1,M,3*p+1)
    nz=[n for n in range(14*p+2,M) if Nn[n]%p]
    print((a,b,c),p,'a^{3p+1}(A+B theta)F mod p has nonzero coefficients in [14p+2,17p):',len(nz)>0)

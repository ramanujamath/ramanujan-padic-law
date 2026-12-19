# Usage: python3 scripts/a2_cusp_split.py M "[lambda]" N0 t [group]  -- splitting U(N)+K of L0 at every cusp t*s, s a cusp of the group
from sage.all import *
import sys
from collections import Counter
M=int(sys.argv[1]); lam=vector(QQ,eval(sys.argv[2])); N0=int(sys.argv[3]); t=QQ(sys.argv[4]); GG=eval(sys.argv[5]) if len(sys.argv)>5 else Gamma0(N0)
def BM(x,y): return x[0]*y[2]+x[2]*y[0]-2*M*x[1]*y[1]
K=pari.matkerint(pari.matrix(1,3,[lam[2],-2*M*lam[1],lam[0]]))
u1=vector(QQ,[K[i,0] for i in range(3)]); u2=vector(QQ,[K[i,1] for i in range(3)])
B0=matrix(QQ,[lam,u1,u2]); S=matrix(ZZ,[[BM(x,y) for y in B0.rows()] for x in B0.rows()])
cnt=Counter(); widths=Counter()
for cu in GG.cusps():
    s=t*QQ(cu) if not cu.is_infinity() else Infinity
    Av,Cv=(1,0) if s==Infinity else (QQ(s).numerator(),QQ(s).denominator())
    v=vector(QQ,[M*Av*Av, Av*Cv, Cv*Cv])
    c=B0.solve_left(v); c=c*lcm([x.denominator() for x in c]); c=c/gcd(list(c)); z=vector(ZZ,c)
    Sz=S*z; D,U,V=matrix(ZZ,[Sz]).smith_form(); N=D[0,0]; y=U[0,0]*V.column(0)
    z2=N*y-(y*S*y/2)*z if (y*S*y)%2==0 else 2*N*y-(y*S*y)*z
    z2=vector(ZZ,z2/gcd(list(z2)))
    k=matrix(ZZ,[S*z,S*z2]).right_kernel().basis()[0]
    B=matrix(ZZ,[z,k,z2]).transpose(); SB=B.transpose()*S*B
    cnt[(N, SB[1,1], abs(B.det()), SB[0,2])]+=1; widths[GG.cusp_width(cu)]+=1
print('cusps',sum(cnt.values()),'(N, K, |det B|, (z,z2)) ->',dict(cnt)); print('widths',dict(widths))

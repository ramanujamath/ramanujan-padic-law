from fractions import Fraction as Fr
from wzs import Ut
from sympy import Matrix, Rational
def R(x): return Rational(x.numerator,x.denominator)
def solve_k3(nums,dens,z,k,d=4,NE=12,al=8):
    rows=[];rhs=[]
    for n in range(0,NE+1):
        U1=z**n*Ut(nums,dens,n,k-1); U0=z**n*Ut(nums,dens,n,k)
        gn=[((n+1)**i*z**(n+1)*Ut(nums,dens,n,k) - n**i*z**n*Ut(nums,dens,n-1,k)) for i in range(d+1)]
        row=[al*n*U1,U1,-U0]+[-g for g in gn]
        rows.append([R(x) for x in row]); rhs.append(R(al*n*U0))
    try: sol,params=Matrix(rows).gauss_jordan_solve(Matrix(rhs))
    except ValueError: return None
    if params.shape[0]>0: return None
    nu,l1,l0=sol[:3]
    be=l0-l1/nu; ga=l0-be*k
    return nu,be,ga
def test(nums,dens,z=Fr(9),al=8):
    out=[]
    for kk in [Fr(29,13),Fr(31,17)]:
        try: x=solve_k3(nums,dens,z,kk,al=al)
        except ZeroDivisionError: return None
        if x is None: return None
        out.append(x)
    if out[0][1]!=out[1][1] or out[0][2]!=out[1][2]: return None
    return out

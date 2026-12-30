# numeric WZ-pair search: F(n,k)=N(k)(alpha n+beta k+gamma) z^n U(n,k),  U=prod(a_j+s_j k)_n/prod(b_j+t_j k)_n
# G(n,k)=N(k) q(n) z^n U(n-1,k) (q poly deg<=d, coefficients depending on k).  For fixed numeric k solve for nu=N(k-1)/N(k), q.
from fractions import Fraction as Fr
import itertools, sys
from sympy import Matrix, Rational
def poch(a,m):
    r=Fr(1)
    if m>=0:
        for j in range(m): r*=a+j
    else:
        for j in range(1,-m+1): r/= (a-j)
    return r
def Ut(nums,dens,n,k):
    r=Fr(1)
    for a,s in nums: r*=poch(a+s*k,n)
    for b,t in dens: r/=poch(b+t*k,n)
    return r
def solve_k(nums,dens,z,lin,k,d,NE=None):
    al,be,ga=lin
    NE = NE or d+6
    rows=[];rhs=[]
    for n in range(1,NE+1):
        Fk1=(al*n+be*(k-1)+ga)*z**n*Ut(nums,dens,n,k-1)
        Fk =(al*n+be*k+ga)*z**n*Ut(nums,dens,n,k)
        # nu*Fk1 - [q(n+1) z^{n+1} U(n,k) - q(n) z^n U(n-1,k)] = Fk
        row=[Fk1]+[ -( (n+1)**i*z**(n+1)*Ut(nums,dens,n,k) - n**i*z**n*Ut(nums,dens,n-1,k)) for i in range(d+1)]
        rows.append(row); rhs.append(Fk)
    # also n=0 equation: nu*F(0,k-1)-F(0,k) = G(1)-G(0)
    M=Matrix(rows); b=Matrix(rhs)
    try:
        sol,params=M.gauss_jordan_solve(b)
    except ValueError:
        return None
    if params.shape[0]>0: sol=sol.subs({p:0 for p in params})
    return sol
if __name__=='__main__':
    q=Fr(1,4)
    found=0
    S=[-1,0,1]
    for s in itertools.product(S,repeat=3):
     for t in itertools.product(S,repeat=3):
      nums=[(q,s[0]),(q,s[1]),(q,s[2])]; dens=[(Fr(1),t[0]),(Fr(1,2),t[1]),(Fr(3,4),t[2])]
      for be in [Fr(x,2) for x in range(-16,17)]:
        lin=(8,be,1)
        ok=True; sols=[]
        for kk in [Fr(7,3),Fr(11,5),Fr(13,7)]:
            sol=solve_k(nums,dens,Fr(9),lin,kk,3)
            if sol is None: ok=False;break
            sols.append(sol[0])
        if ok:
            found+=1; print('FOUND',s,t,be,sols); sys.stdout.flush()
    print('done',found)

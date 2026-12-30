from fractions import Fraction as Fr
import itertools, sys
from wzs import Ut
from sympy import Matrix, Rational
def solve_lin(nums,dens,z,k,d,NE,al,c0):
    rows=[];rhs=[]
    for n in range(0,NE+1):
        U1=z**n*Ut(nums,dens,n,k-1); U0=z**n*Ut(nums,dens,n,k)
        gn=[((n+1)**i*z**(n+1)*Ut(nums,dens,n,k) - n**i*z**n*Ut(nums,dens,n-1,k)) for i in range(d+1)]
        row=[(al*n+c0)*U1,(k-1)*U1,-k*U0]+[-g for g in gn]
        rows.append([Rational(x.numerator,x.denominator) for x in row]); r=(al*n+c0)*U0; rhs.append(Rational(r.numerator,r.denominator))
    try: sol,params=Matrix(rows).gauss_jordan_solve(Matrix(rhs))
    except ValueError: return None
    if params.shape[0]>0: sol=sol.subs({p:0 for p in params})
    if sol[1]!=sol[0]*sol[2]: return None
    return (sol[0],sol[2])
H=[Fr(x,2) for x in range(-4,5)]
found=0
for base,(nums0,dens0,al,c0) in {'U5':([Fr(3,8),Fr(3,8),Fr(5,8)],[Fr(1),Fr(1,2),Fr(9,8)],16,5),'U13':([Fr(7,8),Fr(7,8),Fr(9,8)],[Fr(1),Fr(3,2),Fr(13,8)],16,13)}.items():
  for s in itertools.product([0,1,-1],repeat=3):
    if s[0]>s[1]: continue
    for t in itertools.product(H,repeat=3):
      if s==(0,0,0) and t==(0,0,0): continue
      if s==(1,1,1) and t==(1,1,1): continue
      nums=list(zip(nums0,s)); dens=list(zip(dens0,t))
      ok=True;res=[]
      for kk in [Fr(29,13),Fr(31,17)]:
        try: r=solve_lin(nums,dens,Fr(9),kk,4,11,al,c0)
        except ZeroDivisionError: r=None
        if r is None: ok=False;break
        res.append(r)
      if ok: found+=1; print('FOUND',base,s,t,res); sys.stdout.flush()
print('done',found)

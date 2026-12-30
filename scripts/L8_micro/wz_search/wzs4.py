# WZ search with linear factor (8n + beta k + 1), beta solved linearly.
from fractions import Fraction as Fr
import itertools, sys
from wzs import poch, Ut
from sympy import Matrix, Rational
def solve_lin(nums,dens,z,k,d,NE):
    rows=[];rhs=[]
    for n in range(0,NE+1):
        U1=z**n*Ut(nums,dens,n,k-1); U0=z**n*Ut(nums,dens,n,k)
        # nu*(8n+1)U1 + mu*(k-1)U1 - beta*k*U0 - sum q_i[...] = (8n+1)U0
        gn=[ ((n+1)**i*z**(n+1)*Ut(nums,dens,n,k) - (n**i*z**n*Ut(nums,dens,n-1,k) if n>=1 or True else 0)) for i in range(d+1)]
        row=[(8*n+1)*U1,(k-1)*U1,-k*U0]+[-g for g in gn]
        rows.append([Rational(x.numerator,x.denominator) for x in row]); rhs.append(Rational(((8*n+1)*U0).numerator,((8*n+1)*U0).denominator))
    M=Matrix(rows); b=Matrix(rhs)
    try: sol,params=M.gauss_jordan_solve(b)
    except ValueError: return None
    if params.shape[0]>0: sol=sol.subs({p:0 for p in params})
    nu,mu,be=sol[0],sol[1],sol[2]
    if mu!=nu*be: return None
    return (nu,be)
if __name__=='__main__':
    q=Fr(1,4); H=[Fr(x,2) for x in range(-4,5)]
    cs=[Fr(1,4),Fr(1,2),Fr(3,4),Fr(1),Fr(5,4),Fr(3,2),Fr(1,3),Fr(2,3)]
    AB=[Fr(x,2) for x in range(-3,4)]
    found=0; cnt=0
    for t1,t2 in itertools.product(H,repeat=2):
      for c in cs:
        for al,bt in itertools.product(AB,repeat=2):
          if al==bt and al!=0: continue
          if al==0 and bt==0 and c!=Fr(1): continue
          nums=[(q,0),(q,1),(q,1),(c,al)]; dens=[(Fr(1),0),(Fr(1,2),t1),(Fr(3,4),t2),(c,bt)]
          ok=True;res=[]
          for kk in [Fr(29,13),Fr(31,17)]:
            try: r=solve_lin(nums,dens,Fr(9),kk,3,10)
            except ZeroDivisionError: r=None
            if r is None: ok=False;break
            res.append(r)
          cnt+=1
          if ok: found+=1; print('FOUND',t1,t2,c,al,bt,res); sys.stdout.flush()
    print('done',cnt,found)

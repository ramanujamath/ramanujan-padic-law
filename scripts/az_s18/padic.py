"""p-adic decomposition of U_{mp}(pv): p|k terms vs the rest (target p^2 alpha_p gamma(m-1+v) r_{m-1}(v))."""
import os; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'interp.py')).read().split("if __name__")[0])
def md(x,M): return x.numerator*pow(x.denominator,-1,M)%M
def vp(x,p):
    if x==0: return 99
    k=0; nu,de=x.numerator,x.denominator
    while nu%p==0: nu//=p;k+=1
    while de%p==0: de//=p;k-=1
    return k
r=deform(a,b,c,d,8,1)
for p in (13,17):
    vs=deform(a,b,c,d,p+2,1); al=md((vs[p][0]-vs[1][0])/p**2,p)
    for m in (1,2,3):
        n=m*p
        aj=[Fr(0)]*3; ar=[Fr(0)]*3
        for k in range(n//3+1):
            t=tG(n,k,Fr(1,3),p)
            if k%p==0: aj=[x+y for x,y in zip(aj,t)]
            else: ar=[x+y for x,y in zip(ar,t)]
        pj=Spm(n,p,[k for k in range(n+1) if k%p==0]); pr=Spm(n,p,[k for k in range(n+1) if k%p])
        Am=Ualpha(m,1); Sm=Spm(m,1)
        print(p,m,'alpha jp - T^a_m vals:',[vp(x-y,p) for x,y in zip(aj,Am)],' PM jp - S_m:',[vp(x-y,p) for x,y in zip(pj,Sm)],
              ' alpha rest val:',[vp(x,p) for x in ar],' PM rest val:',[vp(x,p) for x in pr])
        rest=[Fr(3,2)*x-Fr(1,2)*y for x,y in zip(ar,pr)]
        jp=[Fr(3,2)*x-Fr(1,2)*y for x,y in zip(aj,pj)]
        y=[Fr(m-1),Fr(1),Fr(0)]; gam=vmul([y[0]+1,Fr(1),Fr(0)],[4*y[0]+3,Fr(4),Fr(0)]); gam=[x/3 for x in gam]
        target=[p*p*al*x for x in vmul(gam,r[m-1])]
        Um=r[m]
        print('     jp-combo - U_m val:',[vp(x-y,p) for x,y in zip(jp,Um)],' rest - target mod p^3:',[md(x-y,p**3) for x,y in zip(rest,target)])

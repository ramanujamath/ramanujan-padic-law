"""lem:hform for all six C-families with E4-type h: eta data, Gordon-Hughes/Newman, Ligozat orders, Sturm bound,
and h = F^2 sqrt P = g^4 * poly(t)/... compared with the Eisenstein combination (rewritten over E4(d tau), d | N)."""
import sys, math
sys.argv=[sys.argv[0]]
from fractions import Fraction as Fr
src=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'conjB_eisenstein_c.py')).read().split("import os\nROOT=")[0]
exec(src)
import sympy as sp
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from eta_families import qexp_eta
NQ2=70
# family: (N, g eta (weight 1), rho with f = g/rho(t), t eta, Eisenstein dict from obs:eisc)
FAM={
 (12,4,32):  (8, {1:-4,2:10,4:-4}, None, {1:4,2:-10,4:2,8:4}),
 (10,3,9):   (6, {1:-3,2:6,3:1,6:-2}, None, {1:4,2:-8,3:-4,6:8}),
 (17,6,72):  (12,{1:-6,2:15,3:2,4:-6,6:-5,12:2}, None, {1:5,2:-14,3:1,4:5,6:2,12:1}),
 (9,3,27):   (36,{1:-3,2:9,3:1,4:-3,6:-3,12:1}, None, {1:3,2:-9,4:3,9:-3,18:9,36:-3}),
 (32,12,256):(4, {1:4,2:-2}, 16, {1:8,2:-24,4:16}),
 (54,21,729):(12,'a(-q)', 27, {1:12,2:-36,3:-12,4:12,6:36,12:-12}),
}
def eta_q(r,n):
    lead=sum(d*e for d,e in r.items()); assert lead%24==0
    s=qexp_eta(r,n); sh=lead//24
    return [Fr(0)]*sh+[Fr(v) for v in s[:n-sh]]
def a_minus_q(n):
    out=[Fr(0)]*n; R=int(math.isqrt(4*n))+2
    for x in range(-R,R+1):
        for y in range(-R,R+1):
            m=x*x+x*y+y*y
            if m<n: out[m]+=(-1)**m
    return out
def ligozat(r,N):
    res={}
    for d in sp.divisors(N):
        v=Fr(N,24)*sum(Fr(math.gcd(d,de)**2*e, math.gcd(d,N//d)*d*de) for de,e in r.items())
        res[d]=v
    return res
def GH(r,N,k):
    c1=sum(r.values())==2*k; c2=sum(d*e for d,e in r.items())%24==0; c3=sum((N//d)*e for d,e in r.items())%24==0
    s=1
    for d,e in r.items(): s*=Fr(d)**e
    return c1,c2,c3,s
def E4(d,n):
    e=[Fr(0)]*n; e[0]=Fr(1)
    for m in range(1,n):
        if m%d==0: e[m]=240*sp.divisor_sigma(m//d,3)
    return e
mulq=lambda A,B:[sum(A[i]*B[k-i] for i in range(k+1)) for k in range(len(A))]
for fam,(N,geta,rho,teta) in FAM.items():
    a,b,c=fam
    mul,inv,sqrt1,expo,comp,revert=ser_ops(NQ2)
    u,w=coeffs(a,b,c,NQ2); f=u[:NQ2]; gf=mul(w[:NQ2],inv(f)); qt=[Fr(0)]+expo(gf)[:NQ2-1]; t=revert(qt); fq=comp(f,t)
    t0=eta_q(teta,NQ2); g0=a_minus_q(NQ2) if geta=='a(-q)' else eta_q(geta,NQ2)
    gfromf=fq if rho is None else [fq[i]-rho*sum(fq[j]*t[i-j] for j in range(i)) for i in range(NQ2)]
    okt=t0==t; okg=g0==gfromf
    one=[Fr(1)]+[Fr(0)]*(NQ2-1); t2=mul(t,t); t3=mul(t2,t); t4=mul(t3,t)
    poly=[one[i]-2*a*t[i]+6*c*t2[i]-2*a*c*t3[i]+c*c*t4[i] for i in range(NQ2)]
    f2=mul(fq,fq); h=mul(mul(f2,f2),poly)
    dct,ok=fams_cache[fam] if 'fams_cache' in globals() and fam in fams_cache else h_eis(a,b,c)
    # rewrite (d,j,m) translates: E4(d tau+1/2) = -E4(d tau)+18E4(2d tau)-16E4(4d tau)
    gam={}
    for (d,j,m),v in dct.items():
        if j==0: gam[d]=gam.get(d,0)+v
        else:
            assert (j,m)==(1,2); 
            for dd,cc in ((d,-1),(2*d,18),(4*d,-16)): gam[dd]=gam.get(dd,0)+v*cc
    gam={d:v for d,v in gam.items() if v!=0}
    eis=[sum(v*E4(d,NQ2)[n] for d,v in gam.items()) for n in range(NQ2)]
    # h in terms of g, t: h = g^4 * poly / rho-factor^4
    print(fam,'N=',N,'t=eta',okt,'g=eta/theta',okg,'h==Eis to q^%d:'%(NQ2-1),h==eis,'gamma_d=',{d:str(v) for d,v in sorted(gam.items())},
          'sum gamma=',sum(gam.values()),'sum gamma/d^2=',sum(Fr(v.p,v.q)/d**2 for d,v in gam.items()),'all d|N:',all(N%d==0 for d in gam))
    if rho is not None:
        # check poly == (1-rho t)^4
        print('   poly == (1-rho t)^4:', all(x==0 for x in sp.Poly(sp.expand((1-2*a*sp.Symbol('T')+6*c*sp.Symbol('T')**2-2*a*c*sp.Symbol('T')**3+c*c*sp.Symbol('T')**4)-(1-rho*sp.Symbol('T'))**4),sp.Symbol('T')).all_coeffs()), ' so h = g^4')
    print('   GH t:',GH(teta,N,0),' Ligozat t:',{d:str(v) for d,v in ligozat(teta,N).items()})
    if geta!='a(-q)':
        print('   GH g:',GH(geta,N,1),' Ligozat g:',{d:str(v) for d,v in ligozat(geta,N).items()})
    idx=N*math.prod(1+Fr(1,pp) for pp in sp.primefactors(N))
    print('   index',idx,'Sturm bound weight 4:',Fr(4,12)*idx, flush=True)

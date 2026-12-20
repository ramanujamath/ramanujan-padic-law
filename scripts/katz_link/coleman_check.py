"""Katz link, round 2 (2026-12-20): check of Coleman's formula  sum_a chi(a) Li_2^{(p)}(zeta^a) = G(chi) L_p(2, chi omega^{-1})  mod p^2
for chi_{-3}, chi_{-4}, with Li_2^{(p)} at roots of unity by Coleman's limit formula (two values of the cutoff, to show stability).
Usage: python3 scripts/katz_link/coleman_check.py"""
import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from katz_value_modpk import Lp2, red
import flint
def run(D,p,K,mpow):
    mod=p**K
    if D==-3: f=3; red_poly=[1,1,1]  # x^2+x+1
    else: f=4; red_poly=[1,0,1]      # x^2+1
    # elements a0+a1 x mod (x^2 + c1 x + c0)
    c0,c1=red_poly[0],red_poly[1]
    def mul(u,v):
        a0,a1=u; b0,b1=v
        # (a0+a1x)(b0+b1x)=a0b0+(a0b1+a1b0)x+a1b1 x^2, x^2=-c1 x - c0
        t=a1*b1
        return ((a0*b0-t*c0)%mod, (a0*b1+a1*b0-t*c1)%mod)
    def inv(u):
        # norm-based inverse: conj for x^2+c1x+c0: x -> -c1 - x
        a0,a1=u; conj=((a0-a1*c1)%mod,(-a1)%mod)
        nrm=mul(u,conj)[0]; ni=pow(nrm,-1,mod)
        return ((conj[0]*ni)%mod,(conj[1]*ni)%mod)
    o=1
    while pow(p,o,f)!=1: o+=1
    N=p**(o*mpow)
    from sympy import kronecker_symbol
    tot=(0,0)
    for a in range(1,f):
        ch=int(kronecker_symbol(D,a))
        if not ch: continue
        # u = x^a
        u=(0,1) if a==1 else ((-c0)%mod,(-c1)%mod) if a==2 else None
        if a==3: u=mul((0,1),((-c0)%mod,(-c1)%mod))
        s=(0,0); un=(1,0)
        for n in range(1,N):
            un=mul(un,u)
            if n%p==0: continue
            w=pow(n*n,-1,mod)
            s=((s[0]+un[0]*w)%mod,(s[1]+un[1]*w)%mod)
        one_minus=((1-un[0]*0)%mod,0)
        # 1-u^N with u^N = u
        d=((1-u[0])%mod,(-u[1])%mod)
        s=mul(s,inv(d))
        tot=((tot[0]+ch*s[0])%mod,(tot[1]+ch*s[1])%mod)
    G=(1,2) if D==-3 else (0,2)   # sqrt(-3)=1+2x (x=zeta_3), G(chi_-4)=x-x^3=2x (x=i)
    L=red(Lp2(D,p,K),mod)
    rhs=((G[0]*L)%mod,(G[1]*L)%mod)
    return tot,rhs
for D,ps in ((-3,[7,11,13]),(-4,[5,7,11])):
    for p in ps:
        for mp in (2,3):
            if p**(mp*2)>3e6: continue
            print(D,p,'N=p^(o*%d)'%mp, run(D,p,2,mp))

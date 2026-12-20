"""Katz link, part A (2026-12-20): the modular function x of a C-family is finite at every cusp, so x*h = F*theta_q(x)
has zero constant term at every cusp. Here we check numerically, for the eta-quotient families of lem:hform, that the
Hauptmodul-type function t takes at each cusp a/c of Gamma_0(N) one of the values 0, oo, or a root of 1-at+ct^2, and print x there.
Usage: python3 scripts/katz_link/cusp_values.py"""
from mpmath import mp, mpf, mpc, exp, pi, sqrt, fabs
from math import gcd
mp.dps = 20
def eta(tau, M=40000):
    q = exp(2j*pi*tau); s = mpc(1); qn = mpc(1)
    for n in range(1, M):
        qn *= q; s *= (1-qn)
        if fabs(qn) < mpf(10)**(-40): break
    return exp(2j*pi*tau/24)*s
fams = {  # (a,b,c), N, exponents of t = prod eta(d tau)^r_d
 'L8':((12,4,32),8,{1:4,4:2,8:4,2:-10}),
 '(10,3,9)':((10,3,9),6,{1:4,6:8,2:-8,3:-4}),
 '(17,6,72)':((17,6,72),12,{1:5,3:1,4:5,6:2,12:1,2:-14}),
 'Leg32':((32,12,256),4,{1:8,4:16,2:-24}),
 '6A':((7,2,-8),6,{1:3,6:9,2:-3,3:-9}),
 'Leg54':((54,21,729),12,{1:12,4:12,6:36,2:-36,3:-12,12:-12}),
}
def cusps(N):
    out=[]
    for c in sorted(d for d in range(1,N+1) if N%d==0):
        for a in range(0, gcd(c, N//c)):
            if gcd(a, gcd(c, N//c))==1 or gcd(c,N//c)==1:
                aa=a
                while gcd(aa,c)!=1: aa+=gcd(c,N//c)
                out.append((aa,c))
        # one representative per class a mod gcd(c,N/c) with gcd(a,c)=1
    seen=set(); res=[]
    for a,c in out:
        key=(a%gcd(c,N//c),c)
        if key not in seen: seen.add(key); res.append((a,c))
    return res
for name,((a,b,c),N,ex) in fams.items():
    print(name, 'N=',N)
    roots=[r for r in __import__('numpy').roots([c,-a,1])]
    for (aa,cc) in cusps(N):
        if cc==N: tauf=lambda Y: mpc(0,Y); lab='oo'
        else:
            # gamma = [[aa,bb],[cc,dd]] with aa*dd-bb*cc=1
            dd=pow(aa,-1,cc) if cc>1 else 1; bb=(aa*dd-1)//cc
            tauf=lambda Y,aa=aa,bb=bb,cc=cc,dd=dd: (aa*mpc(0,Y)+bb)/(cc*mpc(0,Y)+dd); lab=f'{aa}/{cc}'
        vals=[]
        for Y in (mpf(12),mpf(20)):
            tau=tauf(Y); t=mpc(1)
            for d,r in ex.items(): t*=eta(d*tau)**r
            vals.append(t)
        t=vals[-1]
        if fabs(t)>1e6: kind='oo'; xv=0
        elif fabs(t)<1e-6: kind='0'; xv=0
        else:
            kind='finite'; xv=(t/(1+(a//2)*t)**2) if a*a==4*c else t*(1-a*t+c*t*t)/(1-c*t*t)**2
        print('  cusp',lab,' t ->',kind if kind!='finite' else complex(t),'  1-at+ct^2 =',complex(1-a*t+c*t*t) if kind=='finite' else '-','  x =',complex(xv))

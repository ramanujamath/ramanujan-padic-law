"""Leg32/Leg54 on X_0(4), X_0(3): theta_q x = x F (1 - lam x) and the two-term congruence g(mp^s) == chi(p) p g(mp^{s-1}) mod p^{3s}
for g = 2 F theta_q x (lem:leggeom (c),(e)).  Usage: python3 scripts/leg_asd_check.py > data/anomalous/outside/leg_asd_check.txt"""
import cypari2; pari=cypari2.Pari(); pari.allocatemem(4*10**9)
M=700
for fam,eta,sgn,K,lam,D in (('L32','(1-q^(4*n))^8/(1-q^n)^8',16,16,64,-4),('L54','(1-q^(3*n))^12/(1-q^n)^12',27,27,108,-3)):
    pari(f'M={M}; U={sgn}*q*prod(n=1,M,{eta}+O(q^(M+1))); T=U/(1+U); W=T*(1-T)/{K}; X=-W/(1-{lam}*W);')
    pari('f2=q*deriv(T,q)/(T*(1-T)); F=(1-2*T)*f2; g=2*F*q*deriv(X,q);')
    # check theta x = x F sqrt(P), P=(1-lam x)^2
    chk=pari(f'q*deriv(X,q)-X*F*(1-{lam}*X)')
    print(fam,'theta x = x F (1-lam x):', pari(f'valuation({chk},q)'))
    gn=[pari(f'polcoef(g,{n},q)') for n in range(M+1)]
    bad=0; tot=0
    for p in (5,7,11,13,17,19,23):
        chi=int(pari(f'kronecker({D},{p})'))
        for m in range(1,M//p+1):
            for s in (1,2,3):
                if m*p**s>M: break
                a=gn[m*p**s]-chi*p*gn[m*p**(s-1)]
                v=int(pari(f'valuation({a},{p})')) if a!=0 else 999
                tot+=1
                if v<3*s: bad+=1; print('  fail',fam,p,m,s,v)
    print(fam,'two-term congruence checks:',tot,'failures:',bad)

# Law for the second digit of the undeformed good-side double sum G0, and the 5-adic part as Li_{2,p}(-24).
#   (5/p) G0 == (324/5)(q2+2q3) + p*Gamma (mod p^2), q_l = (l^{p-1}-1)/p taken mod p^2,
#   20 Gamma == -912q2^2-1296q3^2+360q2q3+120Li(-2)-4860 chiL+72q5(q2+2q3)-150q5^2-75Li(1/25)   (mod p)
#   Phi_5 == 25q5^2-120q5(q2+2q3)+(25/2)Li(1/25)   (mod p)  [distribution: Li(1/25)=(12Li(1/5)+8Li(-1/5))/5]
#   so the 5-adic part of Gamma is -(15/4)(Li(1/25)+2q5^2)+(18/5)q5(q2+2q3)
import sys
from regions import *
pr = list(primerange(13, int(sys.argv[1]) if len(sys.argv) > 1 else 400))
okG = okP = okE = 0
for p in pr:
    P2 = p*p; G = G0(p)*kr(5, p); i = lambda a: pow(a, -1, p)
    d = (G.mod(2)-324*pow(5, -1, P2)*(qq(2, p)+2*qq(3, p))) % P2; assert d % p == 0; Gam = d//p
    q2, q3, q5 = q(2, p), q(3, p), q(5, p); cL = kr(-3, p)*Lval(p, -3); l25 = Li2(Fr(1, 25), p)
    rhs = (-912*q2*q2-1296*q3*q3+360*q2*q3+120*Li2(-2, p)-4860*cL+72*q5*(q2+2*q3)-150*q5*q5-75*l25) % p
    okG += (20*Gam-rhs) % p == 0
    phi = (25*q5*q5-120*q2*q5-240*q3*q5+30*Li2(Fr(1, 5), p)+20*Li2(Fr(-1, 5), p)) % p
    okP += (phi-(25*q5*q5-120*q5*(q2+2*q3)+25*i(2)*l25)) % p == 0
print(f'Gamma law: {okG}/{len(pr)};  Phi_5 via Li(1/25): {okP}/{len(pr)}  (primes 13<=p<{pr[-1]+1})')

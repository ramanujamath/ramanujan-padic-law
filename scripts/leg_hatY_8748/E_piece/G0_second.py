# Second digit of G0 (normalized by (5/p)) and the rewrite of Phi_5 through Li_{2,p}(1/25).
from regions import *
pr = list(primerange(13, 300))
nm = ['y', 'q2^2', 'q3^2', 'q5^2', 'q2q3', 'q2q5', 'q3q5', 'Li(-2)', 'Li(1/25)', 'chiL3', 'chiL15']
rows = {}; ok25 = 0
for p in pr:
    P2 = p*p; G = G0(p)*kr(5, p)
    first = 324*pow(5, -1, P2)*(qq(2, p)+2*qq(3, p)) % P2
    d = (G.mod(2)-first) % P2; assert d % p == 0
    q2, q3, q5 = q(2, p), q(3, p), q(5, p)
    b = basis(p, ['q2^2', 'q3^2', 'q5^2', 'q2q3', 'q2q5', 'q3q5', 'Li(-2)'])
    rows[p] = [d//p]+b+[Li2(Fr(1, 25), p), kr(-3, p)*Lval(p, -3) % p, kr(-15, p)*Lval(p, -15) % p]
    phi = (25*q5*q5-120*q2*q5-240*q3*q5+30*Li2(Fr(1, 5), p)+20*Li2(Fr(-1, 5), p)) % p
    phi2 = (25*q5*q5-120*q5*(q2+2*q3)+25*pow(2, -1, p)*Li2(Fr(1, 25), p)) % p
    ok25 += (phi == phi2)
print('Phi5 = 25q5^2-120q5(q2+2q3)+(25/2)Li(1/25):', ok25, '/', len(pr))
print('second digit of (5/p)G0:', show(fit(rows, pr, nm), nm))

"""Exact check of the reflected upper range:
D_>(s~) = (s~_{p-1}/u_{p-1}) D_>(u) - z^{1-p}/u_{p-1} * sum_{m<(p-1)/2} (B(p-m)-A) z^m w_{p-1-m} y_m(-p),
y_m(w) = (1/2) 3^m (1+w)_m sum_j eps_j(w)/(m-j)!  (Lemma L9compw), checked mod p^3."""
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0]); sys.path.insert(0, __file__.rsplit('/', 2)[0])
sys.path.insert(0, __file__.rsplit('/', 3)[0] + '/d2_four')
from common import primes, md
from fractions import Fraction as Fr
from math import factorial
from pieces import weight, SER
from dual import zag_mod

def ymw(N, w):
    eps = {}
    for j in range(-2, N):
        if j <= 0: eps[j] = Fr(0); continue
        eps[j] = (Fr((-1)**(j-1), 3*factorial(j-1)) - eps[j-3]) / (j+w)**3
    out = []
    for m in range(N):
        poch = Fr(1)
        for i in range(m): poch *= (1+w+i)
        out.append(Fr(1, 2)*3**m*poch*sum(eps[j]/factorial(m-j) for j in range(1, m+1)))
    return out

ok = True
for (z, A, B, W) in SER:
    for p in primes(11, 60):
        if p in (13, 19): continue
        Mod = p**3; n = (p-1)//2
        u, t = zag_mod((9, 3, 27), p, Mod)
        x = md(1/(27*z), Mod); zz = md(z, Mod)
        Dgt = lambda y: sum((B*M+B-A)*pow(x, M, Mod)*weight(M, p, Mod)*y[M] for M in range(n+1, p)) % Mod
        y = ymw(n, Fr(-p))
        rhs = (t[p-1]*Dgt(u) - pow(zz, 1-p+p*p*(p-1), Mod) * sum((B*(p-m)-A)*pow(zz, m, Mod)*weight(p-1-m, p, Mod)*md(y[m], Mod) for m in range(n))) * pow(u[p-1], -1, Mod) % Mod
        ok &= (rhs == Dgt(t))
print('reflected upper range exact mod p^3:', ok)

# Certificate for the identity  sum_{k=1}^n C(n,k)C(n+k,k)(-1)^k H_k/k = 2 sum_{k=1}^n (-1)^k/k^2.
# The summand f = c(n,k) g(k), c = C(n,k)C(n+k,k)(-1)^k hypergeometric, g = H_k/k holonomic:
#   (k+2)^2 g(k+2) - (k+1)(2k+3) g(k+1) + k(k+1) g(k) = 0,  (S_n - 1) g = 0.
# Creative telescoping in k gives a recurrence in n with certificate; boundary terms at k = 1 and k = n+1 are checked.
import os, sys
sys.path.insert(0, os.environ.get('ORE_ALGEBRA_SRC', os.environ.get('CS_WORKDIR', '.') + '/.cache/ore_algebra/src'))
from sage.all import *
from ore_algebra import OreAlgebra
R = PolynomialRing(ZZ, 'n,k'); n, k = R.gens(); K = R.fraction_field()
A = OreAlgebra(R, 'Sn', 'Sk'); Sn, Sk = A.gens()
H = lambda m: sum([QQ(1)/t for t in range(1, m+1)], QQ(0))
gv = lambda m: H(m)/m
assert all((m+2)**2*gv(m+2)-(m+1)*(2*m+3)*gv(m+1)+m*(m+1)*gv(m) == 0 for m in range(1, 30))
# polynomial forms: with c(n,k+1)/c(n,k) = -(n-k)(n+k+1)/(k+1)^2 and c(n+1,k)/c(n,k) = (n+1+k)/(n+1-k)
D = (n-k)*(n+k+1)*(n-k-1)*(n+k+2)
L1 = (k+1)**2*(k+2)**4*Sk**2 + (k+1)**3*(2*k+3)*(n-k-1)*(n+k+2)*Sk + k*(k+1)*D
L2 = (n+1-k)*Sn - (n+1+k)
cv = lambda N, m: binomial(N, m)*binomial(N+m, m)*(-1)**m if 0 <= m <= N else 0
fv = lambda N, m: cv(N, m)*gv(m) if m >= 1 else 0
T, Cc = A.ideal([L1, L2]).ct(Sk-1)
P, Q = T[0], Cc[0]
print('telescoper:', P); print('certificate support:', Q.dict().keys())
Pd = P.list() if hasattr(P, 'list') else None
lhs = lambda N: sum([fv(N, m) for m in range(1, N+1)], QQ(0))
rhs = lambda N: 2*sum([QQ(-1)**m/QQ(m)**2 for m in range(1, N+1)], QQ(0))
co = P.list(); r = len(co)-1
apP = lambda F, N: sum(QQ(co[i](N)) * F(N+i) for i in range(r+1))
Qd = {tuple(e): K(c) for e, c in Q.dict().items()}
def apQ(N, m):
    tot = QQ(0)
    for e, c in Qd.items():
        d = c.denominator().subs({R.gen(0): N, R.gen(1): m})
        if d == 0: return None
        tot += QQ(c.numerator().subs({R.gen(0): N, R.gen(1): m}))/QQ(d)*fv(N+e[0], m+e[1])
    return tot
viol = []
for N in range(1, 40):
    a = apQ(N, 1); b = apQ(N, N+r+2)
    if a is None or b is None: viol.append(('sing', N)); continue
    if apP(lhs, N) != b-a: viol.append(N)
    if apP(rhs, N) != b-a: viol.append(('rhs', N))
print('order', r, 'leading', co[-1].factor(), '; violations', viol)
print('identity n<=60:', all(lhs(N) == rhs(N) for N in range(1, 61)))

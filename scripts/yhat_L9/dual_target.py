"""Check: Conj B law for hat Y <=> D_s == chi (cz)^{1-p}[X^lam/(4cz) - p Q_z] + p L[(B-A)/4 - c_z/(2b)] mod p^2,
and D_u == (B-A) p mod p^2."""
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
sys.path.insert(0, __file__.rsplit('/', 2)[0] + '/d2_four')
from common import primes, md, fq, Lm3, Li2
from fractions import Fraction as Fr
from dual import duals

def qt(l, p, M):  # exact Fermat quotient mod M (M | p^2)
    return ((pow(l, p-1, p**3) - 1) // p) % M

SER = {
 'L9 -1/54': ((9, 3, 27), Fr(-1, 54), 2, 7, Fr(33, 8), {2: 1}, lambda p, q, L, chi, li: -Fr(1, 4)*q[2]**2),
 'L9 -1/243': ((9, 3, 27), Fr(-1, 243), 26, 133, Fr(39), {3: 2}, lambda p, q, L, chi, li: -Fr(9, 2)*q[3]**2),
 '1039 1/324': ((10, 3, 9), Fr(1, 324), 13, 80, Fr(-21), {2: -2, 3: 1}, lambda p, q, L, chi, li: -18*li + 9*q[3]**2 - 36*q[2]*q[3]),
 '1039 1/54': ((10, 3, 9), Fr(1, 54), 1, 5, Fr(-33, 8), {2: -1, 3: Fr(1, 2)}, lambda p, q, L, chi, li: -Fr(3, 4)*li + Fr(3, 8)*q[3]**2 - Fr(3, 2)*q[2]*q[3]),
}
for name, (abc, z, A, B, cz, W, Qz) in SER.items():
    a, b, c = abc
    okD = okU = n = 0
    for p in primes(11, 200):
        if (A*B*z.numerator*z.denominator*cz.numerator*cz.denominator*6*c*(a*a-4*c)) % p == 0: continue
        M = p*p
        Du, Ds, T1, u, t = duals(abc, z, A, B, p)
        L, chi = Lm3(p)
        q = {2: fq(2, p, p), 3: fq(3, p, p)}
        Xl = sum(md(e, M)*qt(l, p, M) for l, e in W.items()) - p*sum(md(e/2, p)*fq(l, p, p)**2 for l, e in W.items())
        Q = md(Qz(p, q, L, chi, Li2(-2, p)), p)
        czp = md(c*z, M)
        tgt = (chi*pow(czp, 1-p+ (p*(p-1)), M)*(Xl*md(1/(4*c*z), M) - p*Q) + p*L*md(Fr(B-A, 4) - cz/(2*b), p)) % M
        n += 1; okD += (Ds % M == tgt); okU += (Du % M == (B-A)*p % M)
    print(name, 'D_s', okD, '/', n, '  D_u', okU, '/', n)

"""Step 1: recompute (D_z) mod p^2 for the two L9 series (and four (10,3,9)) at 13<=p<PMAX."""
import sys
from core import *
SER = {
 'L9 -1/54': (L9, Fr(-1, 54), 2, 7, Fr(33, 8), {2: 1}, lambda q, li2, li3: -Fr(1, 4)*q[2]**2),
 'L9 -1/243': (L9, Fr(-1, 243), 26, 133, Fr(39), {3: 2}, lambda q, li2, li3: -Fr(9, 2)*q[3]**2),
 '1039 1/324': (F1039, Fr(1, 324), 13, 80, Fr(-21), {2: -2, 3: 1}, lambda q, li2, li3: -18*li2 + 9*q[3]**2 - 36*q[2]*q[3]),
 '1039 1/54': (F1039, Fr(1, 54), 1, 5, Fr(-33, 8), {2: -1, 3: Fr(1, 2)}, lambda q, li2, li3: -Fr(3, 4)*li2 + Fr(3, 8)*q[3]**2 - Fr(3, 2)*q[2]*q[3]),
 '1039 -1/108': (F1039, Fr(-1, 108), 13, 56, Fr(24), {2: -2, 3: 2}, lambda q, li2, li3: 6*li2 - 3*q[3]**2 + 6*q[2]*q[3]),
 '1039 -1/12': (F1039, Fr(-1, 12), 3, 8, Fr(6), {2: 2}, lambda q, li2, li3: -Fr(2, 3)*li2 - Fr(1, 3)*li3 + Fr(1, 2)*q[3]**2 - 2*q[2]*q[3]),
}
def run(PMAX=400, names=None):
    out = []
    for name, (abc, z, A, B, cz_, W, Qz) in SER.items():
        if names and name not in names: continue
        a, b, c = abc
        okD = okU = n = 0
        for p in primes(13, PMAX):
            if (A*B*z.numerator*z.denominator*cz_.numerator*cz_.denominator*6*c*(a*a-4*c)) % p == 0: continue
            Mod = p*p
            w = weights(p, 2); u, t = zag(abc, p, Mod)
            Du = Dsum(u, z, A, B, c, p, w, Mod); Ds = Dsum(t, z, A, B, c, p, w, Mod)
            L, chi = Lm3(p)
            q = {2: fq(2, p, p), 3: fq(3, p, p)}
            Xl = (sum(md(e, Mod)*qt(l, p, Mod) for l, e in W.items()) - p*sum(md(Fr(e)/2, p)*fq(l, p, p)**2 for l, e in W.items())) % Mod
            Q = md(Qz(q, Li2(-2, p), Li2(-3, p)), p)
            czp = md(c*z, Mod)
            tgt = (chi*pow(czp, (1-p) % (p*(p-1)), Mod)*(Xl*md(Fr(1)/(4*c*z), Mod) - p*Q) + p*L*md(Fr(B-A, 4) - cz_/(2*b), p)) % Mod
            n += 1; okD += (Ds == tgt); okU += (Du == (B-A)*p % Mod)
        out.append(f'{name}: (D_z) {okD}/{n}, D(u)==(B-A)p {okU}/{n}, primes 13<=p<{PMAX}')
        print(out[-1], flush=True)
    return out
if __name__ == '__main__':
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 400)

"""The hat Y laws of obs:legYhat and obs:legYhatfifth, with hat Y computed from the explicit F_p formula of
prop:legYhatmodp (which yhat_explicit.py checks against the definition).
Law: hat Y == Q_z + kappa_z chi L (mod p), kappa_z = (4 c_z/b + B)/4, at every prime 13 <= p < PMAX prime to the data.
Usage: python3 yhat_laws.py [PMAX]   (default 700)
"""
import sys
from fractions import Fraction as Fr
from fit_yhat import q, Li2, Lval
from yhat_explicit import explicit
from yhat_modp import SER

LAWS = [  # (kappa, Q_z) in the order of SER; keys: ('Li', t) or (l, l')
    (Fr(3, 2), {('Li', -2): Fr(-1, 4), ('Li', 4): Fr(-1, 32), (3, 3): Fr(-9, 32)}),
    (Fr(7, 3), {('Li', -2): Fr(-38, 27), ('Li', 4): Fr(-46, 243), ('Li', 5): Fr(100, 81), ('Li', -5): Fr(250, 243),
                (2, 2): Fr(124, 243), (2, 3): Fr(-250, 81), (2, 5): Fr(-200, 81), (3, 5): Fr(500, 81), (5, 5): Fr(-175, 243)}),
    (Fr(185, 8), {('Li', -2): Fr(67, 36), ('Li', 4): Fr(17, 72), ('Li', -5): Fr(25, 72), (2, 2): Fr(-2, 3),
                  (2, 3): Fr(25, 6), (2, 5): Fr(-25, 36), (3, 5): Fr(25, 12), (5, 5): Fr(-25, 16)}),
    (Fr(193, 5), {('Li', -2): Fr(6, 5), (2, 2): Fr(-12, 5), (2, 3): Fr(-6, 5), (3, 3): Fr(-6, 5)}),
    (Fr(31697, 7), {k: Fr(v, 63) for k, v in {
        (2, 2): -163680, (2, 3): 108570, (2, 5): 20900, (2, 11): 60500, (3, 3): -18810, (3, 5): -39600,
        (5, 5): -4400, (5, 11): 24200, (11, 11): -24200, ('Li', Fr(-1, 2)): -12100, ('Li', -2): 24200,
        ('Li', Fr(-2, 3)): 6702, ('Li', Fr(-3, 2)): -10052, ('Li', Fr(-1, 4)): 29040, ('Li', Fr(-5, 6)): 16230,
        ('Li', Fr(-6, 5)): -19475, ('Li', Fr(-3, 8)): -52800, ('Li', Fr(-2, 9)): -29700}.items()}),
]
CZ = [Fr(-6), Fr(-119), Fr(483, 8), Fr(-147, 5), Fr(-165)]

def md(x, p):
    x = Fr(x); return x.numerator*pow(x.denominator, -1, p) % p

def main():
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 700
    out = []
    for ser, (kap, Q), cz in zip(SER, LAWS, CZ):
        fam, a, R, abc, z, A, B = ser
        assert kap == (4*cz/abc[1] + B)/4
        Du = -4 if fam == 'Leg32' else -3
        n = ok = 0
        for p in range(13, PMAX):
            if any(p % d == 0 for d in range(2, int(p**.5)+1)): continue
            pts = [k[1] for k in Q if k[0] == 'Li']
            if any(x % p == 0 for x in [z.numerator, z.denominator, (1-4*R*z).numerator, A, B, cz.numerator, cz.denominator]
                   + [Fr(t).numerator*Fr(t).denominator*(1-Fr(t)).numerator for t in pts]): continue
            T1, Y = explicit(ser, p); L, chi = Lval(p, Du)
            val = md(kap, p)*chi*L
            for k, cf in Q.items():
                val += md(cf, p)*(Li2(k[1], p) if k[0] == 'Li' else q(k[0], p)*q(k[1], p))
            n += 1; ok += (Y - val) % p == 0
        out.append(f'{fam} at {z}: hat Y law {ok}/{n} primes, 13<=p<{PMAX} (split and inert)')
        print(out[-1], flush=True)

if __name__ == '__main__':
    main()

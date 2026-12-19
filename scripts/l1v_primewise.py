"""(L0) and (L1_v) for 1 <= m <= 6, prime by prime, for (17,6,72) and L9 (Remark rem:rhoall).
(L1_v): rho_mp(pv) == rho_m(v) + (m+v)^2 (u_p - u_1) rho_{m-1}(v)  mod (p^3, v^3), all three coefficients p-integral.
With Theorem thm:rhoall this gives (rho) in all degrees at each prime checked.
Usage: python3 scripts/l1v_primewise.py [PMAX]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from deformed_lucas_binomial import rho, sub_pv, mul
from fractions import Fraction as Fr
from sympy import primerange
def md(x, M): return x.numerator * pow(x.denominator, -1, M) % M
def check(a, b, c, p, mmax=6):
    r = rho(a, b, c, mmax * p)
    d = r[p][0] - r[1][0]
    if d.denominator % p == 0 or md(d, p * p): return ['L0']
    bad = []
    for m in range(1, mmax + 1):
        lhs = sub_pv(r[m * p], p)
        corr = mul(mul([Fr(m), Fr(1), Fr(0)], [Fr(m), Fr(1), Fr(0)]), r[m - 1])
        for i in range(3):
            x = lhs[i] - r[m][i] - d * corr[i]
            if x.denominator % p == 0 or md(x, p**3): bad.append((m, i))
    return bad
def main():
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    tot = bad = 0
    for name, t in (('(17,6,72)', (17, 6, 72)), ('L9', (9, 3, 27))):
        ps = [p for p in primerange(7, PMAX) if t[2] % p and (t[0]**2 - 4 * t[2]) % p]
        fails = [(p, check(*t, p)) for p in ps]
        fails = [f for f in fails if f[1]]
        tot += 18 * len(ps); bad += sum(len(f[1]) for f in fails)
        print(name, ': primes', ps[0], '..', ps[-1], '(%d primes), m<=6, coefficients v^0,v^1,v^2; failures:' % len(ps), fails, flush=True)
    print('checks', tot, 'failures', bad)
if __name__ == '__main__':
    main()

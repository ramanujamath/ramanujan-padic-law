r"""conj:P3 for the five (10,3,9) series with 3 | D_z and h(D_z) = 4: the big-CM coefficient sum in closed form
(sec/cycles.tex, end: Lemma lem:P3bigloc, Observation obs:P3bigE).

F = Q(sqrt d), d = d_F = 7, 10, 19, 31, 34; alpha = Q_alpha(1) = 1/2 + a1 sqrt d (printed by bigcm.py).  For n >= 1 and
y in Z with y^2 < d n^2 put lambda_y = n/2 + (y/(2d)) sqrt d and mu = y^2 - d n^2 (= -4 d N(lambda_y)).
Local factors (W_v(1), and -W_v'(1) at the place in Diff):
  2 (ramified in F):  W_2 = 1 if mu is odd, 1 - X^2 if 2 || mu   [counted in bigcm.py; Diff above 2 iff 2 || mu]
  3 (split in F):     W_3 = prod_{v | 3} (1 + eps_v X^{a_v + 1}),  a_v = ord_v lambda, eps_v = (lambda/alpha, -3)_v
  q = q_F:            W_q = (1 - chi X/q) sum_{j <= k} (chi X)^j,  k = ord_q N(lambda) + 1,  chi = (-3/q)
                      (the constant 1 - chi/q is dropped, as it is the same for every lambda)
  l >= 5 otherwise:   the standard factors (as in p3_gz_eisenstein.py)
Diff(lambda) from the Hilbert symbols (lambda/alpha, -3)_v.  S_z(n) = sum_y (y/(2d)) tW(lambda_y) log N(p), split into
the part with Diff above 2 (coefficient of log 2) and the rest.  The formula tested is
    A_z(n) = gamma_z (S^odd_z(n) + S^(2)_z(n)/2),   gamma_z fixed at n = 1 (it is 7, -5, 19, 31, -17/2).
Usage: python3 closed_big.py check     (compare with bigcm.py output eis_<z>.jsonl, exactly, and with arch_<z>.jsonl)
"""
import sys, os, json, math
from fractions import Fraction as Fr
from sympy import factorint, sqrt_mod, legendre_symbol
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD')
SER = {'-1/108': (7, Fr(-2, 7)), '1/324': (10, Fr(-7, 20)), '-1/2700': (19, Fr(-5, 19)), '-1/24300': (31, Fr(-8, 31)),
       '1/39204': (34, None)}

def ordp(x, p):
    x = Fr(x)
    if x == 0: return 10**9
    n, d, v = x.numerator, x.denominator, 0
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v

def hil(a, b, p):
    def sp_(x):
        x = Fr(x); v = ordp(x, p); u = x / Fr(p)**v
        return v, u.numerator * u.denominator
    va, ua = sp_(a); vb, ub = sp_(b)
    if p == 2:
        ua %= 8; ub %= 8
        e = lambda u: ((u - 1) // 2) % 2; w = lambda u: ((u * u - 1) // 8) % 2
        return -1 if (e(ua) * e(ub) + va * w(ub) + vb * w(ua)) % 2 else 1
    s = (-1) ** ((va * vb * ((p - 1) // 2)) % 2)
    if vb % 2: s *= legendre_symbol(ua % p, p)
    if va % 2: s *= legendre_symbol(ub % p, p)
    return s

def padic_emb(x0, x1, d, p, sg, K=40):
    """x0 + sg sqrt(d) x1 in Z_p (sqrt d in Z_p chosen by sqrt_mod), as (valuation, unit mod p)"""
    md = p**K; s = int(sqrt_mod(d, md))
    num = (x0.numerator * pow(x0.denominator // p**max(0, ordp(x0.denominator, p)), -1, md))
    # work with a common p-power denominator
    den_p = max(0, -ordp(x0, p), -ordp(x1, p))
    X0 = x0 * p**den_p; X1 = x1 * p**den_p
    f = lambda r: r.numerator * pow(r.denominator, -1, md) % md
    val = (f(X0) + sg * s * f(X1)) % md
    if val == 0: return K, 0
    v = ordp(val, p)
    return v - den_p, (val // p**v) % p

class Closed:
    def __init__(self, z):
        self.z = z; self.d, self.a1 = SER[z]
        if self.a1 is None:
            import runpy
            sys.argv = sys.argv[:1]
            bk = runpy.run_path(os.path.join(HERE, 'bigcm.py'), run_name='lib')['Book'](z)
            self.a1 = bk.a1
        self.a0 = Fr(1, 2)
        self.Na = self.a0**2 - self.d * self.a1**2
        self.q = [q for q in factorint(self.d) if q != 2][0]

    def term(self, n, y):
        d = self.d; t0 = Fr(n, 2); b = Fr(y, 2 * d)
        Nl = t0 * t0 - d * b * b
        mu = y * y - d * n * n
        diff = []
        # 2: W_2 = 1 (mu odd) or 1 - X^2 (2 || mu)
        o2 = ordp(mu, 2)
        if o2 >= 2: return None, None
        if o2 == 1: diff.append(2)        # W_2(1) = 0: only Diff above 2 can survive (derivative 2)
        f2 = {0: Fr(1), 1: Fr(2)}[o2]
        # 3: two places
        f3 = Fr(1); d3 = None
        for sg in (1, -1):
            a, u = padic_emb(t0, b, d, 3, sg)
            if a < 0: return None, None
            aa, ua = padic_emb(self.a0, self.a1, d, 3, sg)
            vv = a - aa; uu = (u * pow(ua, -1, 3)) % 3
            eps = hil(Fr(3**(vv % 2) * uu), -3, 3)
            if eps == -1:
                diff.append(3); d3 = a + 1
            else:
                f3 *= 2
        # q_F
        q = self.q; chi = legendre_symbol((-3) % q, q)
        k = ordp(Nl, q) + 1
        if k < 0: return None, None
        if hil(Nl / self.Na, -3, q) == -1:
            diff.append(q); fq = Fr(k + 1, 2) if k % 2 else Fr(0)
        else:
            fq = Fr(k + 1) if chi == 1 else (Fr(1) if k % 2 == 0 else Fr(0))
        # other l
        rho = Fr(1); dl = None
        ls = (set(factorint(abs(Nl.numerator))) | set(factorint(abs(self.Na.numerator)))) - {2, 3, q}
        for l in sorted(ls):
            if legendre_symbol(d % l, l) == 1:
                for sg in (1, -1):
                    kl, _ = padic_emb(t0, b, d, l, sg); ka, _ = padic_emb(self.a0, self.a1, d, l, sg)
                    if legendre_symbol((-3) % l, l) == 1: rho *= kl + 1
                    else:
                        if (kl - ka) % 2: diff.append(l); dl = Fr(kl + 1, 2)
                        elif kl % 2: rho = 0
            else:
                rho *= ordp(Nl, l) // 2 + 1
        if len(diff) != 1 or rho == 0 or fq == 0: return None, None
        l0 = diff[0]
        if l0 == 2: val = f2 * f3 * fq * rho
        elif l0 == 3:
            if o2 == 1: return None, None
            val = d3 * (f3) * fq * rho      # f3 holds the factor of the other place
        elif l0 == q:
            if o2 == 1: return None, None
            val = f3 * fq * rho
        else:
            if o2 == 1: return None, None
            val = f3 * fq * rho * dl
        return l0, b * val

    def S(self, n):
        out = {}
        Y = int(math.isqrt(self.d * n * n)) + 1
        for y in range(-Y, Y + 1):
            if y * y >= self.d * n * n: continue
            l, v = self.term(n, y)
            if l is None or v == 0: continue
            out[l] = out.get(l, 0) + v
        return {l: v for l, v in sorted(out.items()) if v}

if __name__ == '__main__':
    from mpmath import mp, mpf, log
    mp.dps = 50
    import runpy
    an = runpy.run_path(os.path.join(HERE, 'closed54.py'), run_name='lib')['an_644'](200)
    res = {}
    for z in SER:
        C = Closed(z); f = z.replace('/', '_')
        # gamma_z is fixed at n = 1 by the coefficient of log 3: A_z(1) = log W_z
        W3 = {'-1/108': Fr(2), '1/324': Fr(1), '-1/2700': Fr(-4), '-1/24300': Fr(6), '1/39204': Fr(-5, 2)}[z]
        gamma = W3 / C.S(1)[3]
        eis = {}
        fn = os.path.join(D, f'eis_{f}.jsonl')
        if os.path.exists(fn):
            for line in open(fn):
                if line.startswith('{') and '"n"' in line:
                    dd = json.loads(line); eis[dd['n']] = {int(l): Fr(v) for l, v in dd['S'].items()}
        arch = {}
        for line in open(os.path.join(D, f'arch_{f}.jsonl')):
            if line.startswith('{'): dd = json.loads(line); arch[dd['n']] = mpf(dd['A'])
        rows = []
        for n in sorted(arch):
            S = C.S(n)
            exact = (S == eis[n]) if n in eis else None
            pred = gamma * 0
            val = sum(mpf((gamma * (v / 2 if l == 2 else v)).numerator) / (gamma * (v / 2 if l == 2 else v)).denominator * log(l) for l, v in S.items())
            diff = abs(arch[n] - val)
            rows.append({'n': n, 'S2_over_an': str(S.get(2, Fr(0)) / an[n]) if an[n] else None, 'equals_counted_sum': exact, 'digits': 99 if diff == 0 else int(-math.log10(float(diff))),
                         'S': {str(l): str(v) for l, v in S.items()}})
        res[z] = {'gamma': str(gamma), 'rows': rows, 'min_digits': min(r['digits'] for r in rows),
                  'n_tested': len(rows), 'n_compared_with_counts': sum(1 for r in rows if r['equals_counted_sum'] is not None),
                  'all_equal_counts': all(r['equals_counted_sum'] for r in rows if r['equals_counted_sum'] is not None),
                  'S2_over_an_values': sorted(set(r['S2_over_an'] for r in rows if r['S2_over_an'] is not None)),
                  'gamma_S2_over_2an': [str(gamma * Fr(x) / 2) for x in sorted(set(r['S2_over_an'] for r in rows if r['S2_over_an'] is not None))],
                  'digits_by_n': {r['n']: r['digits'] for r in rows}}
        print(z, {k: v for k, v in res[z].items() if k != 'rows'}, flush=True)
    json.dump(res, open(os.path.join(D, 'closed_big.json'), 'w'), indent=1)

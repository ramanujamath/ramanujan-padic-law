r"""conj:P3 for z = 1/54: the small-CM Eisenstein side in closed form (sec/cycles.tex, end; Proposition prop:P3sm).

K = Q(sqrt-3), O = Z[rho], O_2 = Z[sqrt-3] = Z + 2O (conductor 2).  For n >= 1 odd and prime
to 3 put, for lambda in Q_{>0} and Q0 in {-2, -4},
    kappa_Q0(lambda) = log l * (local product)   if Diff(lambda) = {l},   0 otherwise,
    Diff(lambda) = {primes l : (lambda/Q0, -3)_l = -1},
    local product = prod_{q >= 5} rho_q(lambda) * f_3(lambda),
      rho_q = sum_{j <= ord_q lambda} chi_{-3}(q)^j (q not in Diff),  (ord_q lambda + 1)/2 (q = l in Diff),
      f_3 = 1 + eps (3 not in Diff),  a + 1 (3 = l),  eps = (lambda/Q0, -3)_3, a = ord_3 lambda,
and
    S_u(n) = sum_{alpha in O \ O_2, N alpha < 2n}  (n - N alpha)/2 * kappa_{-2}(n - N alpha / 2),
    S_w(n) = sum_{beta in O_2 \ 2O, N beta < 4n}  (2n - N beta)/4 * kappa_{-4}(n - N beta / 4).
These are the coefficient sums of smallcm.py with the local factors of Lemma lem:P3sm23 and the terms with Diff at 2
left out (W_2(1) = 0 for alpha in O_2, resp. beta in 2O, and W_2 = 1 otherwise).  The claim (E_{1/54}) is
    A(n) = n kappa V(T_n tau_z) = -S_u(n) + S_w(n) - a_n(6.4.a.a) log 2.
Usage: python3 closed54.py N        compare with smallcm.py output (if given) and with data/anomalous/p3_threeD/arch_1_54.jsonl
"""
import sys, os, json, math
from fractions import Fraction as Fr
from sympy import factorint
HERE = os.path.dirname(os.path.abspath(__file__))

def ordp(x, p):
    x = Fr(x)
    if x == 0: return 10**9
    n, d, v = x.numerator, x.denominator, 0
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v

def hil(a, b, p):
    from sympy import legendre_symbol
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

def chi3(q): return 0 if q % 3 == 0 else (1 if q % 3 == 1 else -1)

def kappa(lam, Q0):
    """{l: coefficient} (a single prime) or {}"""
    ps = set(factorint(lam.numerator)) | set(factorint(lam.denominator)) | {2, 3}
    diff = [l for l in ps if hil(lam / Q0, -3, l) == -1]
    if len(diff) != 1: return {}
    l = diff[0]
    if l == 2: return {}            # Diff at 2: replaced by the cusp-form term
    val = Fr(1)
    a = ordp(lam, 3); eps = hil(lam / Q0, -3, 3)
    val *= (a + 1) if l == 3 else (1 + eps)
    for q in set(factorint(lam.numerator)) - {2, 3}:
        k = ordp(lam, q)
        if q == l: val *= Fr(k + 1, 2)
        elif chi3(q) == 1: val *= k + 1
        else: val *= 1 if k % 2 == 0 else 0
    return {l: val} if val else {}

def norms(bound, kind):
    """multiset of norms < bound: kind 'u': alpha = x + y rho in O minus O_2 (y odd); 'w': beta = x + y sqrt-3 in O_2 minus 2O (x - y odd)"""
    out = {}
    R = int(math.isqrt(4 * bound)) + 2
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            if kind == 'u':
                if y % 2 == 0: continue            # O_2 = Z + 2 O = {x + y rho : y even}
                N = x * x - x * y + y * y
            else:
                if (x - y) % 2 == 0: continue      # 2O = {x + y sqrt-3 : x = y mod 2}
                N = x * x + 3 * y * y
            if N < bound: out[N] = out.get(N, 0) + 1
    return out

def S(n):
    Su, Sw = {}, {}
    for N, mult in norms(2 * n, 'u').items():
        lam = n - Fr(N, 2)
        for l, v in kappa(lam, Fr(-2)).items(): Su[l] = Su.get(l, 0) + mult * Fr(n - N, 2) * v
    for N, mult in norms(4 * n, 'w').items():
        lam = n - Fr(N, 4)
        for l, v in kappa(lam, Fr(-4)).items(): Sw[l] = Sw.get(l, 0) + mult * Fr(2 * n - N, 4) * v
    return Su, Sw

def an_644(N):
    c = [0] * (N + 1); c[0] = 1
    def eta(d):
        r = [0] * (N + 1); r[0] = 1
        k = 1
        while k * d <= N:
            r = [r[i] - (r[i - k * d] if i >= k * d else 0) for i in range(N + 1)]; k += 1
        return r
    def mul(a, b): return [sum(a[i] * b[j - i] for i in range(j + 1)) for j in range(N + 1)]
    e = mul(mul(eta(1), eta(2)), mul(eta(3), eta(6))); f = mul(e, e)
    return [0] + f[:N]       # a_n = coefficient of q^n of q*(prod)^2

if __name__ == '__main__':
    from mpmath import mp, mpf, log
    mp.dps = 50
    an = an_644(400)
    fn = os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD', 'arch_1_54.jsonl')
    arch = {}
    if os.path.exists(fn):
        for line in open(fn):
            if line.startswith('{'): d = json.loads(line); arch[d['n']] = mpf(d['A'])
    rows = []
    for n in sorted(arch):
        Su, Sw = S(n)
        pred = -sum(mpf(v.numerator) / v.denominator * log(l) for l, v in Su.items()) \
               + sum(mpf(v.numerator) / v.denominator * log(l) for l, v in Sw.items()) - an[n] * log(2)
        diff = abs(arch[n] - pred)
        row = {'n': n, 'Su': {str(k): str(v) for k, v in sorted(Su.items())}, 'Sw': {str(k): str(v) for k, v in sorted(Sw.items())},
               'a_n': an[n], 'abs_diff': float(diff), 'digits': 99 if diff == 0 else int(-math.log10(float(diff)))}
        rows.append(row); print(json.dumps(row), flush=True)

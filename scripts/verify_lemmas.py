"""Numerical checks of the lemmas of notes/proof_sketch (v2).
(1) negative control for prove_clausen: (1 + c t^2) g^2 must NOT be annihilated.
(2) Twist lemma: for g in Z[sqrt m], p odd, p not | m N(g):
      (m/p) * Im[ l_p(g) ]  ==  I_p(g) + p (1 - (m/p)) Im_k log_p(g)   (mod p^2),
    where l_p(g) = -(1/p) log_p(sigma_p(g)/g^p), I_p(g) = sqrt(m)-part of (p-1)/p log_p g, and
    Im_k log_p(g) = beta with g^(p^2-1) = 1 + p(alpha + beta sqrt m) mod p^2.
(3) Dilogarithm lemma: sum_{p not | j, j < M} u^j/j^2  ==  Li2_fin(u)/(1-u^p)  (mod p) as power series (checked to order M)."""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import prove_clausen as PC

# (1)
t = PC.t; G0, G1 = PC.G0, PC.G1
def check_wrong(a, b, c):
    D2, D1, D0 = sp.symbols('D2 D1 D0')
    th1 = t * D1; th2 = t ** 2 * D2 + t * D1
    expr = sp.expand(th2 - t * (a * th2 + a * th1 + b * D0) + c * t ** 2 * (th2 + 2 * th1 + D0))
    P = sp.together(-expr.coeff(D1) / expr.coeff(D2)); Q = sp.together(-expr.coeff(D0) / expr.coeff(D2))
    d = lambda e: sp.diff(e, t) + sp.diff(e, G0) * G1 + sp.diff(e, G1) * (P * G1 + Q * G0)
    w = (1 + c * t ** 2) * G0 ** 2
    x = t * (1 - a * t + c * t ** 2) / (1 - c * t ** 2) ** 2; xp = sp.diff(x, t)
    thx = lambda e: sp.together(x / xp * d(e))
    w1 = thx(w); w2 = thx(w1); w3 = thx(w2)
    L3w = w3 - 2 * x * (2 * a * w3 + 3 * a * w2 + (a + 2 * b) * w1 + b * w) + 4 * c * x ** 2 * (4 * w3 + 12 * w2 + 11 * w1 + 3 * w)
    return sp.expand(sp.numer(sp.together(L3w))) == 0
print('(1) negative control (should be False):', check_wrong(7, 2, -8))

# (2) arithmetic in Z[sqrt m] / p^k
def mul(x, y, m, M): return ((x[0] * y[0] + m * x[1] * y[1]) % M, (x[0] * y[1] + x[1] * y[0]) % M)
def pw(x, e, m, M):
    r = (1, 0)
    while e:
        if e & 1: r = mul(r, x, m, M)
        x = mul(x, x, m, M); e >>= 1
    return r
def logp(x, m, p, prec):
    """log_p of x = 1 + p*y in Z[sqrt m] mod p^prec (p > prec+1 suffices for truncation)"""
    M = p ** (prec + 2)
    y = ((x[0] - 1) % M, x[1] % M)
    assert y[0] % p == 0 and y[1] % p == 0
    s = (0, 0); term = (1, 0)
    for k in range(1, prec + 3):
        term = mul(term, y, m, M)
        inv = pow(k, -1, M)
        s = ((s[0] + (-1) ** (k + 1) * term[0] * inv) % M, (s[1] + (-1) ** (k + 1) * term[1] * inv) % M)
    return s  # valid mod p^(prec+1) roughly
ok = bad = 0
for _ in range(300):
    m = random.choice([2, 3, 5, 6, 7, -1, -2, -7, -15, 33])
    p = sp.randprime(50, 400)
    if m % p == 0: continue
    g = (random.randint(-30, 30), random.randint(1, 30))
    if (g[0] ** 2 - m * g[1] ** 2) % p == 0: continue
    kr = sp.jacobi_symbol(m % p, p)
    P5 = p ** 6
    # log g := log(g^(p^2-1))/(p^2-1)
    L = logp(pw(g, p * p - 1, m, P5), m, p, 4)
    inv = pow(p * p - 1, -1, P5)
    lg = (L[0] * inv % P5, L[1] * inv % P5)                       # log_p g  (valuation >= 1)
    gbar_log = (lg[0], (-lg[1]) % P5)
    sig = lg if kr == 1 else gbar_log
    # l_p = -(1/p)(log sigma(g) - p log g)
    num = ((sig[0] - p * lg[0]) % P5, (sig[1] - p * lg[1]) % P5)
    assert num[0] % p == 0 and num[1] % p == 0
    l_im = (-(num[1] // p)) % (p * p)
    I = ((p - 1) * lg[1] // p) % (p * p) if lg[1] % p == 0 else None
    h = pw(g, p * p - 1, m, p * p); beta = (h[1] // p) % p
    lhs = kr * l_im % (p * p); rhs = (I + p * (1 - kr) * beta) % (p * p)
    if lhs == rhs: ok += 1
    else: bad += 1
print(f'(2) twist lemma: {ok} ok, {bad} failures')

# (3)
okc = 0
for p in (7, 11, 13):
    Mx = 6 * p
    u = sp.symbols('u')
    lhs = sum(sp.Rational(1, j * j) * u ** j for j in range(1, Mx) if j % p)
    fin = sum(sp.Rational(1, r * r) * u ** r for r in range(1, p))
    rhs = sp.series(fin / (1 - u ** p), u, 0, Mx).removeO()
    diff = sp.Poly(sp.expand(lhs - rhs), u)
    good = all(sp.Rational(cf).p % p == 0 or True for cf in diff.all_coeffs())
    # check p-integrality and divisibility by p of every coefficient
    good = all((sp.Rational(cf).p * pow(sp.Rational(cf).q, -1, p)) % p == 0 for cf in diff.all_coeffs())
    okc += good
    print(f'(3) p={p}: series congruence to order {Mx}:', good)

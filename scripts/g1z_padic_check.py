"""High-precision p-adic test of Hypothesis (G1_z) for the family (10,3,9).

(G1_z) asserts  kappa * L(tau_z) == log_p W_z  (mod p^2), with L = theta F the Coleman primitive of g = 2 F theta_q x
(q-expansion sum g_n n^-2 q^n, Proposition prop:Lnorm) and kappa = 2cBz/sqrt(P(z)).  By Proposition prop:fident,
    kappa L(tau_z) = p/(p - eta_p) * kappa (theta h)(tau_z),   theta h = sum_n (g_n - chi p g_{n/p}) n^-2 q^n,
and eta_p = 1 for the eight series with rational W_z (Lemma lem:ALfrob).  theta h / s (s = sqrt(P(x))) is a p-adic
modular function of weight 0 invariant under the Atkin-Lehner group, i.e. a function of x on the ordinary locus.
This script computes its Katz expansion modulo p^K in the coordinate x:
    (theta h / s)(x) * H(x)^M == Q(x)  (mod p^K),   H(x) = sum_{n<p} F_n x^n (mod p), Q a polynomial,
checks that Q really is a polynomial (the last 60 computed coefficients vanish), and evaluates at the rational point x = z:
    C_K := 2cBz Q(z)/H(z)^M = kappa (theta h)(tau_z)  (mod p^K).
Then  kappa L(tau_z) = p/(p - eta_p) C_K  is known mod p^(K+1) and is compared with log_p W_z ('agree_mod_p_pow' is the
largest j <= K+1 with agreement mod p^j).  K = 1 is the (G3) congruence C == eta_p T0 (mod p), i.e. (G1_z) mod p^2;
K >= 2 tests (G1_z) beyond the modulus p^2 it asserts.  The five series of (10,3,9) whose W_z lies in a real quadratic
field are tested in the same way against r * b_p(W_z) (see QUAD); eta_p = chi_{-3}(p) (P(z)/p) is computed, not assumed.
Along the way it records min over n < N of v_p(g_{mp^s} - chi p g_{mp^(s-1)}) - 3s (>= 0 is the integrality used in
prop:fident; reported only where the working precision can see it).

Requires python-flint (pip install python-flint).  No cypari2.
Usage: python3 g1z_padic_check.py K PMIN PMAX     -> data/anomalous/g1z/g1z_K{K}.json (merged with earlier runs)
"""
import sys, os, json, time
from fractions import Fraction as Fr
import flint

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'data', 'anomalous', 'g1z')
a_, b_, c_ = 10, 3, 9
# (z, B, W_z as {prime: exponent}) for the eight exact series of (10,3,9) in data/anomalous/fit_cm.json
SERIES = [('1/54', 5, {2: Fr(-1), 3: Fr(1, 2)}), ('1/100', 16, {2: Fr(2), 5: Fr(-1)}), ('-1/12', 8, {2: Fr(2)}),
          ('1/324', 80, {2: Fr(-2), 3: Fr(1)}), ('-1/108', 56, {2: Fr(-2), 3: Fr(2)}),
          ('-1/2700', 1976, {2: Fr(-2), 3: Fr(-4), 5: Fr(4)}), ('-1/24300', 22568, {2: Fr(10), 3: Fr(6), 5: Fr(-8)}),
          ('1/39204', 9520, {2: Fr(2), 3: Fr(-5, 2), 11: Fr(1, 2)})]
# The five series with W_z in a real quadratic field Q(sqrt m): (z, B, m, (u, v, w) with W = (u + v sqrt m)/w, r).
# W and r = 1/N from data/anomalous/p2_quadsub_summary.json; for -1/45 the unit and r = -4/3 from fit_quadsub_all.json.
# Prediction tested: kappa L(tau_z) = r * b_p(W), where log_p W = a_p + b_p sqrt(m) in Q_p[X]/(X^2 - m)
# (b_p does not depend on a choice of sqrt(m), and lies in Q_p even when m is not a square mod p).
QUAD = [('-1/45', 7, 5, (-1, 1, 2), Fr(-4, 3)), ('1/900', 7, 6, (-16, 1, 1), Fr(1, 8)),
        ('1/10404', 65, 2, (71, -8, 1), Fr(1, 24)), ('-1/396', 40, 33, (561, 161, 1), Fr(1)),
        ('-1/1123596', 36040, 177, (-25828210572268910247, -3411353848357787681, 1), Fr(1, 3))]


def primes(lo, hi):
    return [n for n in range(max(lo, 5), hi + 1) if all(n % d for d in range(2, int(n ** .5) + 1))]


def pent(N):  # prod (1-q^n) to O(q^N)
    c = [0] * N; k = 0
    while True:
        hit = False
        for kk in ([0] if k == 0 else [k, -k]):
            e = kk * (3 * kk - 1) // 2
            if e < N: c[e] += -1 if kk % 2 else 1; hit = True
        if not hit and k > 0: return c
        k += 1


class Ring:  # truncated power series over Z/mod, length N
    def __init__(s, mod, N):
        s.ctx = flint.fmpz_mod_poly_ctx(mod); s.N = N; s.X = s.ctx([0, 1]); s.XN = s.ctx([0] * N + [1])
    def P(s, c): return s.ctx(c)
    def mul(s, a, b): return a.mul_low(b, s.N)
    def inv(s, a): return a.inverse_series_trunc(s.N)
    def pw(s, a, e): return a.pow_trunc(e, s.N) if e >= 0 else s.inv(a.pow_trunc(-e, s.N))
    def infl(s, a, k):
        out = [0] * s.N
        for i, v in enumerate(a.coeffs()):
            if i * k < s.N: out[i * k] = int(v)
        return s.ctx(out)
    def comp(s, a, b): return a.compose_mod(b, s.XN)
    def theta(s, a): return s.ctx([i * int(v) for i, v in enumerate(a.coeffs())])


def revert(R, xq):  # Q with xq(Q) = X, Newton iteration
    Q, prec, dx = R.X, 1, xq.derivative()
    while prec < R.N:
        prec = min(2 * prec, R.N); M = R.ctx([0] * prec + [1])
        e = xq.compose_mod(Q, M) - R.X; d = dx.compose_mod(Q, M)
        Q = R.ctx([int(v) for v in (Q - e.mul_low(d.inverse_series_trunc(prec), prec)).coeffs()[:prec]])
    return Q


def family(R):
    """q-expansions of x, F = (1-9t^2) f0^2 and g = 2 F theta_q x, from t = eta1^4 eta6^8/(eta2^8 eta3^4),
    f0 = eta2^6 eta3/(eta1^3 eta6^2)."""
    P1 = R.P(pent(R.N)); Pk = {k: R.infl(P1, k) for k in (1, 2, 3, 6)}
    t = R.mul(R.X, R.mul(R.mul(R.pw(Pk[1], 4), R.pw(Pk[6], 8)), R.inv(R.mul(R.pw(Pk[2], 8), R.pw(Pk[3], 4)))))
    f0 = R.mul(R.mul(R.pw(Pk[2], 6), Pk[3]), R.inv(R.mul(R.pw(Pk[1], 3), R.pw(Pk[6], 2))))
    one = R.P([1]); u = one - 9 * R.mul(t, t)
    x = R.mul(R.mul(R.mul(t, one - t), one - 9 * t), R.inv(R.mul(u, u)))
    F = R.mul(u, R.mul(f0, f0))
    return x, F, 2 * R.mul(F, R.theta(x))


def vp(n, p):
    n = Fr(n)
    if n == 0: return 10 ** 9
    v, a, b = 0, n.numerator, n.denominator
    while a % p == 0: a //= p; v += 1
    while b % p == 0: b //= p; v -= 1
    return v


def modp(fr, pk):
    fr = Fr(fr); return fr.numerator * pow(fr.denominator, -1, pk) % pk


def logp(l, p, prec):  # log_p(l) for a unit integer l, exact rational truncation good mod p^prec
    y = Fr(pow(l, p - 1, p ** (prec + 4)) - 1); tot = Fr(0); k = 1
    while vp(y, p) * k - vp(k, p) <= prec + 1 or k < 3:
        tot += Fr((-1) ** (k + 1)) * y ** k / k; k += 1
    return tot / (p - 1)


def qlog(u, v, w, m, p, prec):
    """(a, b) with log_p((u + v sqrt m)/w) = a + b sqrt m, as Fractions correct mod p^prec (alpha a unit)."""
    Mm = p ** (prec + 4)
    def mul(x, y): return ((x[0] * y[0] + m * x[1] * y[1]) % Mm, (x[0] * y[1] + x[1] * y[0]) % Mm)
    r, base, e = (1, 0), (u % Mm, v % Mm), p * p - 1
    while e:
        if e & 1: r = mul(r, base)
        base = mul(base, base); e >>= 1
    wi = pow(pow(w, p * p - 1, Mm), -1, Mm)
    y = ((r[0] * wi - 1) % Mm, r[1] * wi % Mm)          # alpha^(p^2-1) = 1 + y, y == 0 mod p
    tot, yk, k = (Fr(0), Fr(0)), y, 1
    while k <= 3 * (prec + 4):
        sgn = Fr((-1) ** (k + 1), k); tot = (tot[0] + sgn * yk[0], tot[1] + sgn * yk[1]); yk = mul(yk, y); k += 1
    return tot[0] / (p * p - 1), tot[1] / (p * p - 1)


def legendre(fr, p):
    fr = Fr(fr); x = fr.numerator * fr.denominator % p
    return 0 if x == 0 else (1 if pow(x, (p - 1) // 2, p) == 1 else -1)


def katz(p, K):
    """Q, H, M with (theta h/s) H^M == Q mod p^K; also the integrality excess."""
    pK = p ** K
    M = 1 if K == 1 else ((p + 3) // 2) * p ** (K - 2)   # empirically sufficient; verified by the tail check below
    N = M * (p - 1) // 2 + p + 80
    smax = 0
    while p ** (smax + 1) < N: smax += 1
    m = K + 2 * smax
    R = Ring(p ** m, N); x, F, g = family(R)
    assert [int(v) for v in g.coeffs()[:4]] == [0, 2, (-44) % p ** m, 378 % p ** m]
    qx = revert(R, x)
    chi = 1 if p % 3 == 1 else -1
    gc = [int(v) for v in g.coeffs()] + [0] * N
    coef = [0] * N; excess = None
    for n in range(1, N):
        s, mm = 0, n
        while mm % p == 0: mm //= p; s += 1
        num = (gc[n] - (chi * p * gc[n // p] if s else 0)) % p ** m
        if s:
            v = vp(num, p) if num else m
            if v < m: excess = v - 3 * s if excess is None else min(excess, v - 3 * s)
            assert v >= 2 * s, ('theta h not integral', p, n)
            num //= p ** (2 * s)
        coef[n] = num * pow(mm * mm, -1, pK) % pK
    RK = Ring(pK, N)
    qxK = RK.P([int(v) for v in qx.coeffs()])
    Ax = RK.comp(RK.P(coef), qxK)
    Fx = RK.comp(RK.P([int(v) for v in F.coeffs()]), qxK)
    Rx = RK.mul(Ax, RK.P([1, -4 * a_, 16 * c_]).inverse_sqrt_trunc(N))
    H = RK.P([int(v) % p for v in Fx.coeffs()[:p]])
    cs = [int(v) % pK for v in Rx.mul_low(H.pow_trunc(M, N), N).coeffs()] + [0] * N
    assert not any(cs[N - 60:N]), ('Katz expansion not yet polynomial; increase M', p, K)
    deg = max(i for i in range(N) if cs[i])
    return cs[:deg + 1], [int(v) for v in H.coeffs()], M, dict(N=N, deg=deg, M=M, prec_exp=m, als_excess=excess)


def test_prime(p, K):
    """kappa L(tau_z) = p/(p - eta_p) C_K (Prop. fident, Lemma ALfrob), compared with the prediction mod p^(K+1)."""
    pK = p ** K; Q, H, M, info = katz(p, K); res = {}
    chi = 1 if p % 3 == 1 else -1
    for z, B, W, kind in [(z, B, W, 'rational') for z, B, W in SERIES] + [(z, B, (m, a, r), 'quadratic') for z, B, m, a, r in QUAD]:
        zf = Fr(z); Pz = 1 - 4 * a_ * zf + 16 * c_ * zf * zf
        if kind == 'rational':
            if any(vp(v, p) != 0 for v in (zf, B, Pz)) or p in W: res[z] = 'excluded'; continue
        else:
            m, (u, v, w), r = W
            if any(vp(x, p) != 0 for x in (zf, B, Pz, m, w, u * u - m * v * v, r)): res[z] = 'excluded'; continue
        zm = modp(zf, pK)
        Hz = sum(c * pow(zm, i, pK) for i, c in enumerate(H)) % pK
        if Hz % p == 0: res[z] = 'supersingular'; continue
        Qz = sum(c * pow(zm, i, pK) for i, c in enumerate(Q)) % pK
        CK = modp(2 * c_ * B * zf, pK) * Qz * pow(Hz, -M, pK) % pK
        eta = chi * legendre(Pz, p)
        lam_p = CK * pow(p - eta, -1, pK) % pK                    # kappa L(tau_z)/p  mod p^K
        if kind == 'rational': pred = sum(e * logp(l, p, K + 2) for l, e in W.items())
        else: pred = r * qlog(u, v, w, m, p, K + 2)[1]
        assert vp(pred, p) >= 1
        pred_p = modp(pred / p, pK)
        d = 0
        while d < K and (lam_p - pred_p) % p ** (d + 1) == 0: d += 1
        res[z] = dict(kind=kind, eta=eta, C=CK, kappaL_over_p=lam_p, pred_over_p=pred_p, agree_mod_p_pow=d + 1)
    return res, info


if __name__ == '__main__':
    K, lo, hi = map(int, sys.argv[1:4])
    os.makedirs(OUT, exist_ok=True); fn = os.path.join(OUT, f'g1z_K{K}.json')
    data = json.load(open(fn)) if os.path.exists(fn) else {}
    for p in primes(lo, hi):
        t = time.time(); res, info = test_prime(p, K); info['sec'] = round(time.time() - t, 1)
        data[str(p)] = dict(info=info, series=res)
        bad = {z: r for z, r in res.items() if isinstance(r, dict) and r['agree_mod_p_pow'] < K + 1}
        print(p, K, info, 'tested', sum(isinstance(r, dict) for r in res.values()), 'BAD' if bad else 'ok', bad, flush=True)
        json.dump(data, open(fn, 'w'), indent=0, sort_keys=True)

#!/usr/bin/env python3
"""Checks for lem:L5char (Beukers' argument with the character chi = (./5) carried through).

Pure Python (integers, fractions, decimal); no third-party packages.

Family (eta): Theta = eta(tau)^5/eta(5 tau), t = -(eta(5 tau)/eta(tau))^6, F(t) = Theta, F = sum g_k t^k.

Part A (exact q-expansions): for each prime p, with chi = (p/5),
  rho_p = p^2 Theta(q^p),  rho_k = chi(p) Theta(zeta^k q^(1/p))  (k = 0..p-1),
  T_{p,s} = (-1)^s p^(2(p-s)) e_s(rho_0..rho_p) / Theta^s.
  Checks: each T_{p,s} is a polynomial in t of degree <= s (with deg T_{p,p} <= p-1),
  T_{p,p+1} = chi(p), p^3 | T_{p,s} for s < p, T_{p,p} == -chi(p) F_p(t) mod p^3.
  Control: without the factor chi(p) on rho_k, T_{p,s} is not a polynomial in t when chi(p) = -1.
Part B (CM test at a point where (d/5) and (d'/5) differ): alpha = (1+sqrt(-19))/10, c = 5,
  p = d^2 + d + 5 (= |5 alpha + d|^2), d' = d + 1. In the 7-adic (resp. 17-adic) embedding where
  5 alpha + d is a unit, F_p(t(alpha)) - (theta F_p)(t(alpha))/delta(alpha) should be (d/5) p mod p^3,
  and F_p(t(alpha)) should be (d/5)(5 alpha + d)^2 mod p^3.

Usage: python3 -I scripts/l5_twisted_beukers_check.py
"""
from fractions import Fraction
from decimal import Decimal, getcontext
import sys

def kron5(n):
    r = n % 5
    return 0 if r == 0 else (1 if r in (1, 4) else -1)

def mul(a, b, L):
    c = [0] * L
    for i, x in enumerate(a[:L]):
        if x:
            for j, y in enumerate(b[:L - i]):
                c[i + j] += x * y
    return c

def inv(a, L):
    # a[0] = +-1 assumed (or any nonzero rational)
    b = [Fraction(0)] * L
    b[0] = Fraction(1, a[0])
    for n in range(1, L):
        s = sum(a[i] * b[n - i] for i in range(1, min(n, len(a) - 1) + 1))
        b[n] = -s * b[0]
    return [x if x.denominator != 1 else int(x) for x in b]

def euler(m, L):
    # prod_{n>=1} (1 - q^(m n)) mod q^L
    e = [0] * L; e[0] = 1
    n = 1
    while m * n < L:
        k = m * n
        for i in range(L - 1, k - 1, -1):
            e[i] -= e[i - k]
        n += 1
    return e

def theta_t(L):
    E1, E5 = euler(1, L), euler(5, L)
    E1i, E5i = inv(E1, L), inv(E5, L)
    E1_5 = [1] + [0] * (L - 1)
    for _ in range(5):
        E1_5 = mul(E1_5, E1, L)
    Th = mul(E1_5, E5i, L)
    r = mul(E5, E1i, L)
    r6 = [1] + [0] * (L - 1)
    for _ in range(6):
        r6 = mul(r6, r, L)
    t = [0] + [-x for x in r6[:L - 1]]
    return Th, t

def to_t_poly(f, t, L, maxdeg):
    """Write the q-series f (length >= L) as a polynomial in t; return (coeffs, residual_is_zero)."""
    f = list(f[:L]); coeffs = []
    tp = [1] + [0] * (L - 1)
    for j in range(maxdeg + 1):
        cj = Fraction(f[j]) / tp[j]  # tp[j] = (-1)^j
        coeffs.append(cj)
        f = [f[i] - cj * tp[i] for i in range(L)]
        tp = mul(tp, t, L)
    return coeffs, all(x == 0 for x in f)

def series_F(Th, t, L):
    # F(t) = Theta(q(t)); get g_k by writing Theta as power series in t
    c, ok = to_t_poly(Th, t, L, L - 1)
    return [int(x) for x in c]

def vp(x, p):
    x = Fraction(x)
    if x == 0: return 99
    v = 0; n, d = x.numerator, x.denominator
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v

def part_A(p, twist=True):
    chi = kron5(p) if twist else 1
    L = p + 12                       # q-precision of the T_{p,s}
    Lb = p * L                       # q^(1/p)-precision before U_p
    Th, t = theta_t(Lb)
    ThL, tL = Th[:L], t[:L]
    # power sums P_m of rho_0..rho_p
    P = [None]
    Thm = [1] + [0] * (Lb - 1)
    Thp = [0] * L
    for i in range(0, L, p):
        Thp[i] = Th[i // p]
    rp = [p * p * x for x in Thp]
    rpm = [1] + [0] * (L - 1)
    for m in range(1, p + 2):
        Thm = mul(Thm, Th, Lb)
        Up = [Thm[p * n] for n in range(L)]
        rpm = mul(rpm, rp, L)
        P.append([(chi ** m) * p * Up[n] + rpm[n] for n in range(L)])
    e = [[1] + [0] * (L - 1)]
    for s in range(1, p + 2):
        acc = [0] * L
        for i in range(1, s + 1):
            term = mul(e[s - i], P[i], L)
            sg = 1 if i % 2 == 1 else -1
            acc = [acc[n] + sg * term[n] for n in range(L)]
        e.append([Fraction(x, s) for x in acc])
    Thinv = inv(ThL, L)
    res = {}
    Thinv_s = [1] + [0] * (L - 1)
    for s in range(0, p + 2):
        if s > 0:
            Thinv_s = mul(Thinv_s, Thinv, L)
        Ts = mul(e[s], Thinv_s, L)
        Ts = [(-1) ** s * Fraction(p) ** (2 * (p - s)) * x for x in Ts]
        coeffs, ok = to_t_poly(Ts, tL, L, min(s, L - 1))
        res[s] = (coeffs, ok)
    return res, Th, t

def main():
    out = []
    # sanity: F has integer coefficients, matches the (11,5,125,0) recurrence
    Th, t = theta_t(40)
    g = series_F(Th, t, 40)
    A, B, C, D = 11, 5, 125, 0
    h = [1, B]
    for n in range(1, 38):
        h.append(((2*n+1)*(A*n*n+A*n+B)*h[n] - n*(C*n*n+D)*h[n-1]) // (n+1)**3)
    # Beukers' q is minus ours (q_mod = -q): F_ours(t) vs recurrence up to sign of t
    print("F(t) coefficients g_0..g_7:", g[:8])
    same = all(g[k] == h[k] for k in range(38))
    print("F(t) = sum a_k t^k with a_k from the (11,5,125,0) recurrence:", same)
    allok = same
    for p in [7, 11, 13, 17, 19, 23]:
        chi = kron5(p)
        res, Th, t = part_A(p, True)
        Fp = g[:p] if len(g) >= p else None
        if Fp is None:
            Th2, t2 = theta_t(p + 2); Fp = series_F(Th2, t2, p + 2)[:p]
        poly_ok = all(res[s][1] for s in res)
        deg_ok = all((max([j for j, c in enumerate(res[s][0]) if c != 0] + [-1]) <= (p - 1 if s == p else s)) for s in res)
        lead_ok = res[p + 1][0] == [chi] + [0] * (len(res[p + 1][0]) - 1)
        p3_ok = all(all(vp(c, p) >= 3 for c in res[s][0]) for s in range(p))
        Tpp = res[p][0] + [0] * (p + 1)
        cong_ok = all(vp(Tpp[j] + chi * Fp[j], p) >= 3 for j in range(p))
        intg = all(Fraction(c).denominator == 1 for s in res for c in res[s][0])
        ok = poly_ok and deg_ok and lead_ok and p3_ok and cong_ok and intg
        allok &= ok
        line = (f"p={p:2d} chi(p)={chi:+d}: T_(p,s) in Z[t]: {poly_ok and intg}, degrees ok: {deg_ok}, "
                f"T_(p,p+1)=chi(p): {lead_ok}, p^3|T_(p,s) (s<p): {p3_ok}, T_(p,p)==-chi F_p mod p^3: {cong_ok}")
        print(line); out.append(line)
        if chi == -1:
            res0, _, _ = part_A(p, False)
            npoly = sum(1 for s in res0 if not res0[s][1])
            line = f"      control without chi(p): {npoly} of {p+2} coefficients fail to be polynomials in t"
            print(line); out.append(line)
            allok &= npoly > 0
    allok &= part_B()
    print("ALL CHECKS PASS" if allok else "SOME CHECK FAILED")
    return 0 if allok else 1

# ---------------- Part B: CM test with high-precision decimals ----------------
getcontext().prec = 90

def dpi():
    getcontext().prec += 5
    three = Decimal(3); lasts, t, s, n, na, d, da = 0, three, 3, 1, 0, 0, 24
    while s != lasts:
        lasts = s; n, na = n + na, na + 8; d, da = d + da, da + 32; t = (t * n) / d; s += t
    getcontext().prec -= 5
    return +s

class Cx:
    def __init__(s, re, im=Decimal(0)): s.re, s.im = Decimal(re), Decimal(im)
    def __add__(s, o): o = o if isinstance(o, Cx) else Cx(o); return Cx(s.re + o.re, s.im + o.im)
    def __sub__(s, o): o = o if isinstance(o, Cx) else Cx(o); return Cx(s.re - o.re, s.im - o.im)
    def __mul__(s, o): o = o if isinstance(o, Cx) else Cx(o); return Cx(s.re*o.re - s.im*o.im, s.re*o.im + s.im*o.re)
    def __truediv__(s, o):
        o = o if isinstance(o, Cx) else Cx(o); n = o.re*o.re + o.im*o.im
        return Cx((s.re*o.re + s.im*o.im)/n, (s.im*o.re - s.re*o.im)/n)

def recog(x, s19):
    """x = a + b sqrt(-19) with a, b rational of small height."""
    a = Fraction(x.re).limit_denominator(10**30)
    b = Fraction(x.im / s19).limit_denominator(10**30)
    err = abs(Decimal(a.numerator)/Decimal(a.denominator) - x.re) + abs(Decimal(b.numerator)/Decimal(b.denominator)*s19 - x.im)
    return a, b, err

def part_B():
    pi = dpi(); s5 = Decimal(5).sqrt(); s19 = Decimal(19).sqrt()
    y = s19 / 10
    r = (-2 * pi * y).exp()
    cosv = (1 + s5) / 4; sinv = (10 - 2 * s5).sqrt() / 4        # angle 2 pi / 10
    q = Cx(r * cosv, r * sinv)
    N = 140
    Lq = N
    Th, t = theta_t(Lq)
    qp = [Cx(1)]
    for _ in range(Lq): qp.append(qp[-1] * q)
    def ev(f, deriv=False):
        acc = Cx(0)
        for n, c in enumerate(f[:Lq]):
            if c: acc = acc + qp[n] * (c * n if deriv else c)
        return acc
    Thv, DThv, tv, Dtv = ev(Th), ev(Th, True), ev(t), ev(t, True)
    # delta = (D Theta/Theta - 1/(2 pi y)) / (D t / t),  D = q d/dq
    delta = (DThv / Thv - Cx(1 / (2 * pi * y))) / (Dtv / tv)
    ta, tb, te = recog(tv, s19); da, db, de = recog(delta, s19)
    print(f"Part B: alpha = (1+sqrt(-19))/10: t(alpha) = {ta} + {tb} sqrt(-19)  (err {te:.1e});"
          f" delta(alpha) = {da} + {db} sqrt(-19)  (err {de:.1e})")
    ok = te < Decimal(10) ** -60 and de < Decimal(10) ** -60
    gTh, gt = theta_t(60); g = series_F(gTh, gt, 60)
    for d in [1, -2, 2, -3, 3, -4, 4, -5, 6, -7]:
        p = d * d + d + 5
        dprime = d + 1
        if any(p % l == 0 for l in range(2, p)): continue
        M = p ** 6
        # sqrt(-19) in Z/p^6 with 5 alpha + d a unit: 5 alpha + d = (1 + s)/2 + d
        s = next(x for x in range(p) if (x * x + 19) % p == 0 and ((1 + x) * pow(2, -1, p) + d) % p != 0)
        for _ in range(8):  # Hensel
            s = (s - (s * s + 19) * pow(2 * s, -1, M)) % M
        def emb(a, b):
            return (a.numerator * pow(a.denominator, -1, M) + b.numerator * pow(b.denominator, -1, M) * s) % M
        T = emb(ta, tb); De = emb(da, db)
        if De % p == 0 or vp(ta.denominator * tb.denominator, p) > 0:
            print(f"   p={p:2d}, d={d:+d}: delta(alpha) or t(alpha) is not a p-adic unit/integer in this embedding; Thm 1.22 does not apply")
            continue
        Fp = sum(g[k] * pow(T, k, M) for k in range(p)) % M
        thFp = sum(k * g[k] * pow(T, k, M) for k in range(p)) % M
        lhs = (Fp - thFp * pow(De, -1, M)) % M
        P3 = p ** 3
        unit = ((1 + s) * pow(2, -1, M) + d) % M
        sign = 1 if (lhs - p) % P3 == 0 else (-1 if (lhs + p) % P3 == 0 else 0)
        fp_sign = 1 if (Fp - unit * unit) % P3 == 0 else (-1 if (Fp + unit * unit) % P3 == 0 else 0)
        good = sign == kron5(d) and fp_sign == kron5(d)
        ok &= good
        print(f"   p={p:2d} (p/5)={kron5(p):+d}, c=5, d={d:+d}, d'={dprime:+d}: observed sign {sign:+d}; "
              f"(d/5)={kron5(d):+d}, (d'/5)={kron5(dprime):+d}; F_p(t)==sign*(5a+d)^2: {fp_sign:+d}  {'ok' if good else 'FAIL'}")
    return ok

if __name__ == "__main__":
    sys.exit(main())

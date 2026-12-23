"""Fast exact check of (DL_p) and (Id_p) (prop:EfromDL) for one C-family at large primes.

Same test as scripts/conjB_E_deformed_lucas.py (obs:DLall), but in Z/p^E instead of exact rationals, so that primes up to
a few thousand are reachable.  r_n(pv) is computed modulo (p^E, v^4); at each multiple n = jp of p the recurrence divides
by (jp+pv)^3 = p^3 (j+v)^3, which costs exactly three p-adic digits of precision and nothing else, so after M crossings
the values are exact modulo p^(E-3M).  With E = 3M + 12 every residual below is exact modulo p^12, more than enough for
the test "valuation >= 4".  r_m(v) for m <= M+1 < p has unit denominators.

 (DL_p): h in p^3 Z_p, alpha in p^2 Z_p[w] cubic with [w^3] alpha in p^3 Z_p, and for 1 <= m <= M
      (1+h v^3) r_{mp}(pv) == (1+h(m+v)^3) r_m(v) + alpha(m-1+v) r_{m-1}(v)   mod (p^4, v^4);
   alpha is the case m = 1, h is solved from the coefficient of the m = 2 residual with the smallest valuation in h.
 (Id_p): Psi(y) = (2by - 12cy^2) a(y)^3 G_0(y) has a coefficient != 0 mod p in degrees 10..M.
Output per prime: DL, Id, v_p(h), min valuation of the residuals over m <= M, and h/(p^3 B_{p-3}) mod p (expected 5/9 for
(17,6,72)).  B_{p-3} mod p is computed from sum_{k<p} k^{p-3} == -(p-1)... via the power-sum formula, see bmod().

Usage: python3 f72_DL_fast.py [--fam a,b,c] [--M 12] pmin pmax   (default family (17,6,72))
"""
import sys
from math import comb

K = 4


def primes(lo, hi):
    s = bytearray([1]) * (hi + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(hi ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(max(lo, 2), hi + 1) if s[i]]


def mul(P, Q, mod):
    R = [0] * K
    for i in range(K):
        if P[i]:
            for j in range(K - i):
                R[i + j] += P[i] * Q[j]
    return [x % mod for x in R]


def inv_unit(P, mod):
    """inverse of a power series in v with unit constant term, mod (mod, v^4)"""
    i0 = pow(P[0], -1, mod)
    R = [i0, 0, 0, 0]
    for k in range(1, K):
        R[k] = (-sum(P[i] * R[k - i] for i in range(1, k + 1)) * i0) % mod
    return R


def vp(x, p, cap):
    if x == 0:
        return cap
    e = 0
    while x % p == 0 and e < cap:
        x //= p
        e += 1
    return e


def seq(a, b, c, N, s, p, E):
    """r_n(s v) mod (p^E, v^4) for n < N; for s = p the division by p^3 at n = jp is done exactly."""
    mod = p ** E
    r = [[1, 0, 0, 0]]
    prev2 = [0] * K
    prev = r[0]
    for n in range(1, N):
        x = [n, s, 0, 0]
        x1 = [n - 1, s, 0, 0]
        q = mul(x1, x1, mod)
        q = [(a * q[i] + a * x1[i]) % mod for i in range(K)]
        q[0] = (q[0] + b) % mod
        al = mul([2 * (2 * n - 1), 4 * s, 0, 0], q, mod)
        be = mul(mul(x1, [2 * n - 3, 2 * s, 0, 0], mod), [2 * n - 1, 2 * s, 0, 0], mod)
        be = [4 * c * t % mod for t in be]
        num = [(u - w) % mod for u, w in zip(mul(al, prev, mod), mul(be, prev2, mod))]
        if s == p and n % p == 0:
            j = n // p
            # (n + p v)^3 = p^3 (j + v)^3
            for t in num:
                assert t % p ** 3 == 0, (p, n)
            num = [t // p ** 3 for t in num]
            d = mul(mul([j, 1, 0, 0], [j, 1, 0, 0], mod), [j, 1, 0, 0], mod)
        else:
            d = mul(mul(x, x, mod), x, mod)
        val = mul(num, inv_unit(d, mod), mod)
        r.append(val)
        prev2, prev = prev, val
    return r


def shift(P, h, mod):
    R = [0] * K
    for i in range(K):
        for j in range(i + 1):
            R[j] += P[i] * comb(i, j) * h ** (i - j)
    return [x % mod for x in R]


def bmod(p):
    """B_{p-3} mod p via B_n == (1/(n+1)) * sum ... use Voronoi-free formula: for even n with p-1 not | n,
    sum_{k=1}^{p-1} k^n == p B_n mod p^2.  Compute S = sum k^{p-3} mod p^2, then B = S/p mod p."""
    n = p - 3
    S = sum(pow(k, n, p * p) for k in range(1, p)) % (p * p)
    assert S % p == 0
    return (S // p) % p


def check(a, b, c, p, M):
    E = 3 * M + 12
    mod = p ** E
    prec = E - 3 * M  # exact digits of every quantity below
    rp = seq(a, b, c, M * p + 1, p, p, E)
    r = seq(a, b, c, M + 1, 1, p, E)

    def cubic(m, h):
        C = shift([0, 0, 0, 1], m, mod)
        return [((1 if i == 0 else 0) + h * t) % mod for i, t in enumerate(C)]

    def resid(m, h):
        g = [1, 0, 0, h % mod]
        al = [(x - y) % mod for x, y in zip(mul(rp[p], g, mod), mul(cubic(1, h), r[1], mod))]
        res = [(x - y - z) % mod for x, y, z in
               zip(mul(rp[m * p], g, mod), mul(cubic(m, h), r[m], mod), mul(shift(al, m - 1, mod), r[m - 1], mod))]
        return res, al

    R0, _ = resid(2, 0)
    R1 = [(x - y) % mod for x, y in zip(resid(2, 1)[0], R0)]
    i = min(range(K), key=lambda i: vp(R1[i] % p ** prec, p, prec))
    v1 = vp(R1[i] % p ** prec, p, prec)
    if vp(R0[i] % p ** prec, p, prec) < v1:
        return dict(DL=False, reason='h not p-integral')
    hp = prec - v1  # h known modulo p^hp
    h = (-(R0[i] // p ** v1) * pow(R1[i] // p ** v1, -1, p ** hp)) % p ** hp
    worst = min(min(vp(x % p ** prec, p, prec) for x in resid(m, h)[0]) for m in range(1, M + 1))
    al = resid(1, h)[1]
    alok = min(vp(x % p ** prec, p, prec) for x in al) >= 2 and vp(al[3] % p ** prec, p, prec) >= 3
    vh = vp(h, p, hp)
    dl = vh >= 3 and worst >= 4 and alok and hp >= 5
    G0 = [r_[0] % p for r_ in seq(a, b, c, p, 0, p, 1)]

    def pm(P, Q):
        R_ = [0] * (len(P) + len(Q) - 1)
        for i_, x in enumerate(P):
            for j_, y in enumerate(Q):
                R_[i_ + j_] = (R_[i_ + j_] + x * y) % p
        return R_
    ay = [1, (-4 * a) % p, (16 * c) % p]
    Psi = pm(pm(pm(pm([0, (2 * b) % p, (-12 * c) % p], ay), ay), ay), G0)
    idok = any(Psi[j] % p for j in range(10, min(M, len(Psi) - 1) + 1))
    B = bmod(p)
    kappa = (h // p ** 3) * pow(B, -1, p) % p if B else None
    # shape of alpha (rem:f72DLshape): alpha(w) == (w+1)(2w+1)(a_p + k_p w) mod p^4 with k_p in p^3 Z_p,
    # and a_p/p^2 == 20 H^(2)_{floor(p/3)} (== 90 chi_{-3}(p) L(3-p,chi_{-3}), thm:f72alpha) mod p
    P4 = p ** 4
    a0 = al[0] % P4
    kp = (al[1] - 3 * a0) % P4
    shape = (al[2] - 2 * a0 - 3 * kp) % P4 == 0 and (al[3] - 2 * kp) % P4 == 0 and kp % p ** 3 == 0
    H2 = sum(pow(k * k, -1, p) for k in range(1, p // 3 + 1)) % p
    a_ok = a0 % p ** 2 == 0 and ((a0 // p ** 2) - 20 * H2) % p == 0
    return dict(DL=dl, Id=idok, vp_h=vh, min_vp_resid=worst, h_over_p3B=kappa, alpha_shape=shape, a_p_law=a_ok)


if __name__ == "__main__":
    args = sys.argv[1:]
    fam = (17, 6, 72)
    M = 12
    if '--fam' in args:
        k = args.index('--fam')
        fam = tuple(int(t) for t in args[k + 1].split(','))
        del args[k:k + 2]
    if '--M' in args:
        k = args.index('--M')
        M = int(args[k + 1])
        del args[k:k + 2]
    a, b, c = fam
    lo, hi = int(args[0]), int(args[1])
    for p in primes(lo, hi):
        if p < 11 or c % p == 0 or (a * a != 4 * c and (a * a - 4 * c) % p == 0):
            continue
        Mp = min(p - 1, M)
        res = check(a, b, c, p, Mp)
        k59 = res.get('h_over_p3B')
        res['h=5/9*p^3B'] = (k59 is not None and (9 * k59 - 5) % p == 0)
        print(fam, p, res, flush=True)

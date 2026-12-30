"""Leg54 at 1/8748: the deformation part of the lower half,  LO = S_lo - (80/81)^h T_lo.

Notation of scripts/leg54_8748_halves.py: h = (p-1)/2, N = h-k, g_k = C(2k,k)^2 C(3k,k), z = 1/8748,
w0 = -1/8640, chi = chi_{-3}(p).  With C(n-1/2,n-k) = (-1)^{n-k} C(N-p/2, n-k) one has S_lo = F_lo(-p/2), where
    F_lo(eps) = sum_{k<=h} (-1)^k g_k z^k sum_{m=0}^{p-1-k} (17+160(k+m)) (-1/81)^m C(N+eps, m)      (-108 z = -1/81),
and F_lo(0) = (80/81)^h (T_lo - pU),  U = sum_{k<=h} g_k w0^k  (exact).  Writing F_lo(eps) = sum_j c_j eps^j
(c_j p-integral),
    LO = -p (80/81)^h U + c_1 (-p/2) + c_2 (p/2)^2 + c_3 (-p/2)^3      (mod p^4).
This script computes U and c_1, c_2, c_3 mod p^4 by expanding C(N+eps, m) to order eps^3, and checks:
  (0) the decomposition above against a direct computation of S_lo (leg54_8748_halves.halves), mod p^4;
  (i)  LO == -chi p  (mod p^2), i.e.  (80/81)^h U + c_1/2 == chi  (mod p);
       also: U == 0 (mod p) when chi = -1 (U mod p is the truncated unit-root sum);
  (i') the split of c_1/2 = H + V into the part from m <= N (harmonic) and m > N (the 'eps-pole' part), printed;
  (ii) the mod-p^4 law
       LO == chi(-p + p^2(-36 q2 + 176/5 q3 - 28/3 q5) + p^3 R3) - (189/5) p^3 L(3-p, chi_{-3})
       R3 = -(149/9) q2^2 - (212/5) q3^2 + (295/72) q5^2 + (907/15) q2q3 - (34/3) q2q5 + 9 q3q5
            + (52/45) Li(-2) - (19/12) Li(1/5) + (16/9) Li(-1/5),
       q_l mod p^2 in the p^2 term, mod p in the p^3 term (the convention of leg54_8748_halves.py);
  (iii) the single-sum (partial-fraction) form, exact: with t = 80/81, y = 1/80, beta_k = (1/3)_k (2/3)_k / k!^2,
       B(E) = sum_k C(E,k) beta_k y^k,  R_K(E) = sum_{k<=min(E,K)} C(E,k) beta_k y^k (17+162k-2E),
       kappa = p C(2p-1,p-1)/4^(p-1):
           S_p  = kappa sum_{E<p} t^E (-1)^E C(p-1,E) R_{p-1}(E)/(2E+1),
           S_lo = kappa sum_{E<p} t^E (-1)^E C(p-1,E) R_h(E)/(2E+1)       (checked mod p^4; exactly for p = 7, 11, 13);
  (iv) the mod-p identity of lem:leg8748LO(b):  (80/81)^h U + c_1/2 == chi - K T_lo + 18 sum_{k<=h} (1+9k) g_k w0^k W_k,
       W_k = sum_{j<k} 80^j / C(h-1,j),  K = sum_{e<p, e != h} t^e/(2e+1);  and (c): sum_k (1+9k) g_k w0^k W_k == 0 (mod p).
  (0), (i), (iii), (iv) are also run at 7 <= p < 19.
Usage: python3 scripts/leg54_8748_LO.py [PMAX]     (default 400; primes 19 <= p < PMAX with tabulated L-values)
"""
import sys, os
from fractions import Fraction as Fr
from sympy import primerange, kronecker_symbol as kr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p3dilog import li2
from leg54_8748_halves import md, tab, halves

L3, L15 = tab(-3), tab(-15)
R3 = {'q2^2': Fr(-149, 9), 'q3^2': Fr(-212, 5), 'q5^2': Fr(295, 72), 'q2q3': Fr(907, 15), 'q2q5': Fr(-34, 3),
      'q3q5': Fr(9), 'Li(-2)': Fr(52, 45), 'Li(1/5)': Fr(-19, 12), 'Li(-1/5)': Fr(16, 9)}
P2 = {2: Fr(-36), 3: Fr(176, 5), 5: Fr(-28, 3)}


def pieces(p):
    """Return dict with U, c1, c2, c3, H, V (mod p^4), A = (80/81)^h mod p^4, LO via the decomposition."""
    P = p ** 4; h = (p - 1) // 2
    z = md(Fr(1, 8748), P); w0 = md(Fr(-1, 8640), P); x = md(Fr(-1, 81), P)
    inv = [0] + [pow(i, -1, P) for i in range(1, p)]
    g = [1]
    for k in range(h):
        g.append(g[-1] * (2*k+2) * (2*k+1) * (3*k+3) * (3*k+2) * (3*k+1) % P * pow((k+1) ** 5, -1, P) % P)
    U = c1 = c2 = c3 = H = V = 0
    zk = wk = 1
    for k in range(h + 1):
        N = h - k
        b = [1, 0, 0, 0]          # C(N+eps, m) mod eps^4
        xm = 1; s = [0, 0, 0, 0]; sH = sV = 0
        for m in range(0, p - k):
            if m > 0:
                a = N - m + 1      # multiply by (a + eps)/m
                b = [(a * b[0]) % P, (a * b[1] + b[0]) % P, (a * b[2] + b[1]) % P, (a * b[3] + b[2]) % P]
                b = [t * inv[m] % P for t in b]
                xm = xm * x % P
            w = (17 + 160 * (k + m)) * xm % P
            for j in range(4): s[j] = (s[j] + w * b[j]) % P
            if m <= N: sH = (sH + w * b[1]) % P
            else: sV = (sV + w * b[1]) % P
        f = (-1) ** k * g[k] * zk % P
        c1 = (c1 + f * s[1]) % P; c2 = (c2 + f * s[2]) % P; c3 = (c3 + f * s[3]) % P
        H = (H + f * sH) % P; V = (V + f * sV) % P
        U = (U + g[k] * wk) % P
        zk = zk * z % P; wk = wk * w0 % P
    A = pow(md(Fr(80, 81), P), h, P)
    i2 = md(Fr(1, 2), P)
    LO = (-p * A * U - c1 * p * i2 + c2 * p * p * i2 * i2 - c3 * p ** 3 * i2 ** 3) % P
    return dict(U=U, c1=c1, c2=c2, c3=c3, H=H, V=V, A=A, LO=LO)


def single_sum(p):
    """S_p and S_lo mod p^4 from the single-sum form (iii); the E = h term is divided by p exactly."""
    P = p ** 4; h = (p - 1) // 2
    t = md(Fr(80, 81), P); y = md(Fr(1, 80), P)
    beta = [1]
    for k in range(p - 1):
        beta.append(beta[-1] * (3*k+1) * (3*k+2) % P * pow(9 * (k+1) ** 2, -1, P) % P)
    k0 = 1                       # kappa/p = C(2p-1,p-1)/4^(p-1)
    for i in range(1, p): k0 = k0 * (p + i) * pow(i, -1, P) % P
    k0 = k0 * pow(4, -(p - 1), P) % P
    out = []
    for K in (p - 1, h):
        tot = 0; tE = 1; cE = 1
        for E in range(p):
            if E > 0: tE = tE * t % P; cE = cE * (E - p) * pow(E, -1, P) % P     # (-1)^E C(p-1,E)
            R = 0; c = 1
            for k in range(min(E, K) + 1):
                if k > 0: c = c * (E - k + 1) * pow(k, -1, P) % P
                R = (R + c * beta[k] * pow(y, k, P) * (17 + 162*k - 2*E)) % P
            if E == h: tot = (tot + tE * cE * R) % P                       # kappa/(2h+1) = kappa/p
            else: tot = (tot + p * tE * cE * R * pow(2*E + 1, -1, P)) % P
        out.append(tot * k0 % P)
    return out


def identity_b(p, d):
    """Return (lhs - rhs of lem(b), the double sum of lem(c)) mod p."""
    h = (p - 1) // 2; chi = kr(-3, p)
    t = md(Fr(80, 81), p); w0 = md(Fr(-1, 8640), p)
    g = [1]
    for k in range(h):
        g.append(g[-1] * (2*k+2) * (2*k+1) * (3*k+3) * (3*k+2) * (3*k+1) % p * pow((k+1) ** 5, -1, p) % p)
    Tlo = sum((18 + 162*k) * g[k] * pow(w0, k, p) for k in range(h + 1)) % p
    K = sum(pow(t, e, p) * pow(2*e + 1, -1, p) for e in range(p) if e != h) % p
    W = 0; D = 0; cb = 1
    for k in range(h + 1):
        D = (D + (1 + 9*k) * g[k] * pow(w0, k, p) * W) % p
        if k < h:
            W = (W + pow(80, k, p) * pow(cb, -1, p)) % p
            cb = cb * (h - 1 - k) * pow(k + 1, -1, p) % p                    # C(h-1,k+1)
    lhs = (d['A'] * d['U'] + d['c1'] * pow(2, -1, p)) % p
    return (lhs - chi + K * Tlo - 18 * D) % p, D


def law(p):
    P = p ** 4; chi = kr(-3, p)
    qq = {l: (pow(l, p - 1, p ** 3) - 1) // p % (p * p) for l in (2, 3, 5)}
    t2 = sum(md(c, p * p) * qq[l] for l, c in P2.items()) % (p * p)
    m = {f'q{a}^2': qq[a] ** 2 for a in (2, 3, 5)}
    m.update({'q2q3': qq[2] * qq[3], 'q2q5': qq[2] * qq[5], 'q3q5': qq[3] * qq[5]})
    for s in ('-2', '1/5', '-1/5'): m[f'Li({s})'] = li2(Fr(s), p)
    t3 = sum(md(c, p) * m[n] for n, c in R3.items()) % p
    return (chi * (-p + t2 * p * p + t3 * p ** 3) + md(Fr(-189, 5), p) * L3[p] * p ** 3) % P


if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    PS = [p for p in primerange(19, PMAX) if p in L3 and p in L15]
    n0 = n1 = nU = n2 = n3 = n4 = 0; nUm = 0; rows = []
    small = [p for p in primerange(7, 19)]
    for p in small:
        P = p ** 4; d = pieces(p); Hh = halves(p); chi = kr(-3, p)
        LOdir = (Hh['S_lo'] - d['A'] * Hh['T_lo']) % P
        ss = single_sum(p); eb = identity_b(p, d)
        print(f'p = {p}: (0) {LOdir == d["LO"]}, (i) {(LOdir + chi * p) % (p * p) == 0}, '
              f'(iii) {ss == [(Hh["S_lo"] + Hh["S_hi"]) % P, Hh["S_lo"]]}, (iv) {eb == (0, 0)}')
    for p in PS:
        P = p ** 4; d = pieces(p); Hh = halves(p)
        T = Hh['T_lo']; LOdir = (Hh['S_lo'] - d['A'] * T) % P
        n0 += LOdir == d['LO']
        chi = kr(-3, p); i2 = md(Fr(1, 2), p)
        a = d['A'] * d['U'] % p; c = d['c1'] * i2 % p
        n1 += (a + c - chi) % p == 0 and (LOdir + chi * p) % (p * p) == 0
        if chi == -1: nUm += 1; nU += d['U'] % p == 0
        n2 += (LOdir - law(p)) % P == 0
        n3 += single_sum(p) == [(Hh['S_lo'] + Hh['S_hi']) % P, Hh['S_lo']]
        n4 += identity_b(p, d) == (0, 0)
        rows.append((p, chi, a, c, d['H'] * i2 % p, d['V'] * i2 % p))
    np_ = len(PS)
    print(f'(0) decomposition LO = -p(80/81)^h U + sum c_j(-p/2)^j agrees with S_lo - (80/81)^h T_lo mod p^4: {n0}/{np_}')
    print(f'(i) (80/81)^h U + c_1/2 == chi (mod p), and LO == -chi p (mod p^2): {n1}/{np_}')
    print(f'    U == 0 (mod p) at the {nUm} primes with chi = -1: {nU}/{nUm}')
    print(f'(ii) mod-p^4 law of LO: {n2}/{np_}   (primes 19 <= p < {PMAX})')
    print(f'(iii) single-sum form of S_p and S_lo, mod p^4: {n3}/{np_}')
    print(f'(iv) lem:leg8748LO(b) and (c) (mod p): {n4}/{np_}')
    print('p, chi, (80/81)^h U mod p, c1/2 mod p, H (m<=N part of c1/2), V (m>N part of c1/2)  [first 12 primes]')
    for r in rows[:12]: print(*r)

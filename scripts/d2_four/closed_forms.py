"""Closed companions for (10,3,9), L5, L9 (and 6A), sec/digits.tex (d_2 for (10,3,9), 6A, L5, L9).

(1) Operator identities, symbolically (sympy):
    (10,3,9): L_C[(1-t)^{-1} G(t/(1-t))] = (L_Fr G)(t/(1-t))     (Barrucand transform; L_Fr = Franel operator)
    L9:       L_2[(1-3t)^{-1} K(t/(1-3t))] = 9 (D K)(t/(1-3t)),   D = (theta/3)^2 + 27 tau^3 (theta/3+1/3)(theta/3+2/3)
(2) The closed forms against the recurrence (exact, n < 40):
    6A: 16 s~_n = sum binom(n,k)^3 (H2_k + H2_{n-k} + 3 (H_k - H_{n-k})^2)
    L5: 10 s~_n = Apery's a_n (zeta(2))
    L9: 2 s~_n = sum_j binom(n,j) 3^{n-j} kappa_j,  j^2 kappa_j + 27 (j-1)(j-2) kappa_{j-3} = (-3)^{j-1}, kappa_0 = 0
    (10,3,9): 2 s~_n = sum_k binom(n,k) G_k, n^2 G_n - (7n^2-7n+2) G_{n-1} - 8 (n-1)^2 G_{n-2} = (-1)^{n-1}, G_0 = 0
(3) The three class sums of L9 modulo p and the identity T(n) (n <= 24).
"""
import sympy as sp
from fractions import Fraction as Fr
from math import comb, factorial as fa
from common import exact_seqs, FAM, primes, md, Lm3

t, y = sp.symbols('t y')
g = sp.Function('g')


def theta(expr, v):
    return v * sp.diff(expr, v)


def op2(expr, v, a, b, c):
    th = lambda e: theta(e, v)
    return th(th(expr)) - v * (a * th(th(expr)) + a * th(expr) + b * expr) + c * v ** 2 * (th(th(expr)) + 2 * th(expr) + expr)


def check_barrucand():
    Y = t / (1 - t)
    G = g(Y)
    lhs = op2(G / (1 - t), t, 10, 3, 9)
    gy = g(y)
    rhs = op2(gy, y, 7, 2, -8).subs(y, Y)
    return sp.simplify(sp.expand(lhs - rhs).doit()) == 0


def check_l9cube():
    tau = t / (1 - 3 * t)
    K = g(tau)
    lhs = op2(K / (1 - 3 * t), t, 9, 3, 27)
    x = sp.symbols('x')
    Kx = g(x)
    th = lambda e: theta(e, x) / 3
    D = th(th(Kx)) + 27 * x ** 3 * (th(th(Kx)) + th(Kx) + sp.Rational(2, 9) * Kx)
    rhs = 9 * D.subs(x, tau)
    return sp.simplify(sp.expand(lhs - rhs).doit()) == 0


def H(n, e=1):
    return sum(Fr(1, j ** e) for j in range(1, n + 1))


def check_forms(N=40):
    out = {}
    u, s = exact_seqs(FAM['6A'], N)
    out['6A'] = all(16 * s[n] == sum(comb(n, k) ** 3 * (H(k, 2) + H(n - k, 2) + 3 * (H(k) - H(n - k)) ** 2) for k in range(n + 1)) for n in range(N))
    u, s = exact_seqs(FAM['L5'], N)
    def ap(n):
        A = 2 * sum(Fr((-1) ** (m - 1), m * m) for m in range(1, n + 1))
        tot = Fr(0)
        for k in range(n + 1):
            c = A + sum(Fr((-1) ** (n + m - 1), m * m * comb(n, m) * comb(n + m, m)) for m in range(1, k + 1))
            tot += comb(n, k) ** 2 * comb(n + k, k) * c
        return tot
    out['L5'] = all(10 * s[n] == ap(n) for n in range(N))
    u, s = exact_seqs(FAM['L9'], N)
    kap = [Fr(0)] * N
    for j in range(1, N):
        kap[j] = (Fr((-3) ** (j - 1)) - 27 * (j - 1) * (j - 2) * (kap[j - 3] if j >= 3 else 0)) / (j * j)
    out['L9'] = all(2 * s[n] == sum(comb(n, j) * 3 ** (n - j) * kap[j] for j in range(n + 1)) for n in range(N))
    u, s = exact_seqs(FAM['1039'], N)
    G = [Fr(0)]
    for n in range(1, N):
        G.append(((7 * n * n - 7 * n + 2) * G[n - 1] + 8 * (n - 1) ** 2 * (G[n - 2] if n >= 2 else 0) + (-1) ** (n - 1)) / Fr(n * n))
    out['1039'] = all(2 * s[n] == sum(comb(n, k) * G[k] for k in range(n + 1)) for n in range(N))
    return out


def l9_classes(PMAX=400):
    """Sum_{j<p, j = r mod 3} e_j (e_j = kappa_j/(-3)^j) against (2/3, 2/3, -1/3) chi L, the -1/3 in class r = -p mod 3."""
    ok = n = 0
    for p in primes(7, PMAX):
        e = [Fr(0)] * p
        for j in range(1, p):
            e[j] = (Fr((j - 1) * (j - 2)) * (e[j - 3] if j >= 3 else 0) - Fr(1, 3)) / (j * j)
        L, chi = Lm3(p)
        good = True
        for r in range(3):
            val = md(sum(e[j] for j in range(1, p) if j % 3 == r), p)
            c = Fr(-1, 3) if r == (-p) % 3 else Fr(2, 3)
            good &= val == md(c, p) * chi * L % p
        ok += good; n += 1
    return ok, n


def T_identity(N=25):
    T = lambda n: sum(Fr((-1) ** (k - i) * comb(n, k) * comb(n + k, k), i * i * comb(n, i) * comb(n + i, i)) for i in range(1, n + 1) for k in range(i, n + 1))
    return all(T(n) == sum(Fr(2 * (-1) ** (i - 1) - 1, i * i) for i in range(1, n + 1)) for n in range(1, N))


if __name__ == '__main__':
    print('Barrucand operator identity:', check_barrucand())
    print('L9 cube operator identity:', check_l9cube())
    print('closed forms (n<40):', check_forms())
    print('L9 class sums mod p (7<=p<400):', l9_classes())
    print('T(n) identity (n<25):', T_identity())

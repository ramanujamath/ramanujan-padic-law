"""Checks for Lemma lem:leg576Eh and Corollary cor:leg576single (Leg32 at 1/576).

(1) E_h = sum_{M<=h} 16^M/(M^2 C(2M,M)^2) == -8 E_{p-3} == -16 L(3-p, chi_-4)  (mod p),  h = (p-1)/2;
    the reduction E_h == 4 sum_j C(h-1,j)^-2, Mao-Sun (2.3), and 2 L(3-p,chi_-4) == E_{p-3}.
(2) (W_p) and the single-sum form
      sum_{k<=h} tau_k Et_k == 3 q3~ - p (Li2_p(-2) - q_p(2)^2 + 8 chi_-4(p) L(3-p,chi_-4))   (mod p^2),
    tau_k = (3k+1) C(2k,k)^3 (-8)^-k,  Et_k = sum_{M<=k} C(h,M) (-64)^M / (M^2 C(2M,M)^3).
Usage: python3 leg576_Eh_single.py [PMAX1=300] [PMAX2=1000]
"""
import sys
from math import comb
import sympy as sp


def bern_mod(p):
    B = [0] * p
    B[0] = 1
    for m in range(1, p - 1):
        s = sum(comb(m + 1, j) * B[j] for j in range(m)) % p
        B[m] = (-s * pow(m + 1, -1, p)) % p
    return B


def L_m4(p, B):
    """L(3-p, chi_-4) mod p via L(1-n,chi) = -B_{n,chi}/n, n = p-2."""
    n, f = p - 2, 4
    fi = pow(f, -1, p)
    tot = 0
    for a, c in ((1, 1), (3, -1)):
        x = a * fi % p
        tot += c * sum(comb(n, j) * B[j] * pow(x, n - j, p) for j in range(n + 1))
    return (-pow(f, n - 1, p) * tot * pow(n, -1, p)) % p


def li2(x_num, x_den, p):
    x = x_num * pow(x_den, -1, p) % p
    s, t = 0, 1
    for k in range(1, p):
        t = t * x % p
        s += t * pow(k * k, -1, p)
    return s % p


def check1(pmax):
    n_ok = [0, 0, 0, 0]
    ps = list(sp.primerange(7, pmax))
    for p in ps:
        h = (p - 1) // 2
        inv = lambda a: pow(a % p, -1, p)
        E = int(sp.euler(p - 3)) % p
        B = bern_mod(p)
        L = L_m4(p, B)
        Eh = sum(pow(16, k, p) * inv(k * k * comb(2 * k, k) ** 2) for k in range(1, h + 1)) % p
        inner = sum(inv(comb(h - 1, j) ** 2) for j in range(h)) % p
        up = sum(pow(16, k, p) * inv(k * k * comb(2 * k, k) ** 2) for k in range(h // 2 + 1, h + 1)) % p
        corr = (1 - (-1) ** h) * inv(comb(h - 1, h // 2) ** 2)
        n_ok[0] += (Eh + 16 * L) % p == 0
        n_ok[1] += (Eh - 4 * inner) % p == 0
        n_ok[2] += (up - (-4 * E + corr)) % p == 0
        n_ok[3] += (2 * L - E) % p == 0
    print(f"(1) primes 7<=p<{pmax}: E_h==-16L {n_ok[0]}/{len(ps)}; reduction {n_ok[1]}/{len(ps)}; "
          f"Mao-Sun (2.3) {n_ok[2]}/{len(ps)}; 2L==E_(p-3) {n_ok[3]}/{len(ps)}")


def check2(pmax):
    ok_w = ok_s = 0
    ps = list(sp.primerange(7, pmax))
    for p in ps:
        M2 = p * p
        h = (p - 1) // 2
        inv = lambda a: pow(a % M2, -1, M2)
        tau = [(3 * k + 1) * comb(2 * k, k) ** 3 * inv((-8) ** k) % M2 for k in range(h + 1)]
        Z = [0] * (h + 1)
        Z[0] = tau[0]
        for k in range(1, h + 1):
            Z[k] = (Z[k - 1] + tau[k]) % M2
        Et = [0] * (h + 1)
        for M in range(1, h + 1):
            Et[M] = (Et[M - 1] + comb(h, M) * pow(-64, M, M2) * inv(M * M * comb(2 * M, M) ** 3)) % M2
        W = sum((Et[M] - Et[M - 1]) * Z[M - 1] for M in range(1, h + 1)) % M2
        S = sum(tau[k] * Et[k] for k in range(h + 1)) % M2
        q3t = ((pow(3, p - 1, p ** 3) - 1) // p) % M2
        q2 = ((pow(2, p - 1, M2) - 1) // p) % p
        L = L_m4(p, bern_mod(p))
        ch = 1 if p % 4 == 1 else -1
        li = li2(-2, 1, p)
        ok_w += (W - (-3 * q3t + p * ((li - q2 * q2 - 8 * ch * L) % p))) % M2 == 0
        ok_s += (S - (3 * q3t - p * ((li - q2 * q2 + 8 * ch * L) % p))) % M2 == 0
    print(f"(2) primes 7<=p<{pmax}: (W_p) {ok_w}/{len(ps)}; single-sum form {ok_s}/{len(ps)}")


if __name__ == "__main__":
    a = sys.argv[1:]
    check1(int(a[0]) if a else 300)
    check2(int(a[1]) if len(a) > 1 else 1000)

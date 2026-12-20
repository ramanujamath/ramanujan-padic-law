"""Round 9 of the four-large-series thread: alpha_p = (v_p - v_1)/p^2 for (17,6,72) and L9 (rem:alphaothers).
v_n = binom(2n,n) u_n with n^2 u_n = (a n^2 - a n + b) u_{n-1} - c (n-1)^2 u_{n-2}.
(17,6,72): u_n = sum_k binom(n,k) (-1)^k 8^{n-k} f_k (f = Franel), and alpha_p == 16[(Q_8 - S_1)/p - Q_8 S_1 + S_2],
   S_1 = sum_{k<p} f_k/(k 8^k) mod p^2, S_2 = sum_{k<p} f_k H_{k-1}/(k 8^k) mod p, 8^{p-1} = 1 + p Q_8;
   numerically S_1 == -(3/2) H_{(p-1)/2} (Z.-W. Sun's Conjecture 5.1) and S_2 == (9/2) q_2^2 + (45/8) chi_-3 L, giving alpha_p == 90 chi_-3 L.
L9: u_n = sum_k (-1)^k 3^{n-3k} binom(n,3k) (3k)!/k!^3, and alpha_p == 2[(3 Q_3 - S_1)/p - Q_3 S_1 + S_2],
   S_1 = sum_{k<=p/3} a_k/k mod p^2, S_2 = sum_{k<=p/3} a_k H_{3k-1}/k mod p, a_k = (3k)!/(k!^3 27^k).
Round 10 addition: (17,6,72) also u_n = sum_j (-1)^j binom(n,j) 9^{n-j} w_j, w = (10,3,9) sequence (Barrucand: w_n = sum binom(n,k) f_k), so
   alpha_p == 2[9 (Q_9 - T_1)/p - (9/2) chi L - 9 (Q_9 T_1 - T_2)],  T_1 = sum_{k<p} w_k/(k 9^k) mod p^2,  T_2 = sum_{k<p} w_k H_{k-1}/(k 9^k) mod p;
   numerically T_1 == 2 lambda_3 - (p/2) chi_-3 L (mod p^2), T_2 == 2 q_3^2 + 5 chi_-3 L (mod p).
Usage: python3 scripts/round9_alpha_l9_f72.py PMAX"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
from math import comb, factorial
from conjB_eis_series import Lval
def rec(a, b, c, N):
    u = [1, b]
    for n in range(2, N): u.append(Fr((a*n*n - a*n + b) * u[-1] - c * (n-1)**2 * u[-2], n*n))
    return u
fr = lambda k: sum(comb(k, j)**3 for j in range(k + 1))
uF = lambda n: sum(comb(n, k) * (-1)**k * 8**(n - k) * fr(k) for k in range(n + 1))
uL = lambda n: sum((-1)**k * 3**(n - 3*k) * comb(n, 3*k) * factorial(3*k) // factorial(k)**3 for k in range(n // 3 + 1))
if __name__ == '__main__':
    pmax = int(sys.argv[1])
    print('binomial forms, n < 30:', rec(17, 6, 72, 30) == [uF(n) for n in range(30)], rec(9, 3, 27, 30) == [uL(n) for n in range(30)])
    okF = [0]*5; okL = [0]*3; n = 0
    for p in sp.primerange(11, pmax):
        M2 = p*p; chi = int(sp.kronecker_symbol(-3, p)); L = Lval(-3, p)
        H = [0]
        for j in range(1, p): H.append((H[-1] + pow(j, -1, M2)) % M2)
        # (17,6,72)
        f = [fr(k) for k in range(p)]; i8 = pow(8, -1, M2)
        S1 = sum(f[k] * pow(i8, k, M2) * pow(k, -1, M2) for k in range(1, p)) % M2
        S2 = sum(f[k] * pow(i8, k, p) * pow(k, -1, p) * H[k-1] for k in range(1, p)) % p
        Q8 = ((pow(8, p-1, p**3) - 1) // p) % M2; Q2 = ((pow(2, p-1, p**3) - 1) // p) % M2; q2 = Q2 % p
        al = ((comb(2*p, p) * uF(p) - 12) // p**2) % p
        okF[0] += (al - 16 * (((Q8 - S1) % M2) // p - Q8 * S1 + S2)) % p == 0
        okF[1] += (S1 + 3 * pow(2, -1, M2) * H[(p-1)//2]) % M2 == 0
        okF[2] += (S2 - 9 * pow(2, -1, p) * q2 * q2 - 45 * pow(8, -1, p) * chi * L) % p == 0
        okF[3] += (al - 90 * chi * L) % p == 0
        okF[4] += (S1 - Q8) % p == 0
        # L9
        N = p // 3; a = Fr(1); T1 = 0; T2 = 0
        for k in range(1, N + 1):
            a *= Fr((3*k-1) * (3*k-2), 9*k*k)
            am = a.numerator * pow(a.denominator, -1, M2) % M2
            T1 = (T1 + am * pow(k, -1, M2)) % M2; T2 = (T2 + am * pow(k, -1, p) * H[3*k-1]) % p
        Q3 = ((pow(3, p-1, p**3) - 1) // p) % M2
        alL = ((comb(2*p, p) * uL(p) - 6) // p**2) % p
        okL[0] += (alL - 2 * (((3*Q3 - T1) % M2) // p - Q3 * T1 + T2)) % p == 0
        okL[1] += (alL - 27 * chi * L) % p == 0
        okL[2] += (T1 - 3*Q3) % p == 0
        n += 1
    print(f'(17,6,72), 11 <= p < {pmax}: reduction {okF[0]}/{n}, S1 == -(3/2)H_(p-1)/2 mod p^2 {okF[1]}/{n}, S2 law {okF[2]}/{n}, alpha == 90 chi L {okF[3]}/{n}, S1 == Q8 mod p {okF[4]}/{n}')
    print(f'L9, 11 <= p < {pmax}: reduction {okL[0]}/{n}, alpha == 27 chi L {okL[1]}/{n}, S1 == 3 Q3 mod p {okL[2]}/{n}')
    okW = [0]*3; n = 0
    for p in sp.primerange(11, pmax):
        M2 = p*p; chi = int(sp.kronecker_symbol(-3, p)); L = Lval(-3, p)
        H = [0]
        for j in range(1, p): H.append((H[-1] + pow(j, -1, M2)) % M2)
        w = [sum(comb(k, j)**2 * comb(2*j, j) for j in range(k + 1)) for k in range(p)]; i9 = pow(9, -1, M2)
        T1 = sum(w[k] * pow(i9, k, M2) * pow(k, -1, M2) for k in range(1, p)) % M2
        T2 = sum(w[k] * pow(i9, k, p) * pow(k, -1, p) * H[k-1] for k in range(1, p)) % p
        Q3 = ((pow(3, p-1, p**3) - 1) // p) % M2; q3 = Q3 % p; Q9 = ((pow(9, p-1, p**3) - 1) // p) % M2
        lam3 = (Q3 - p * pow(2, -1, M2) * q3 * q3) % M2
        al = ((comb(2*p, p) * uF(p) - 12) // p**2) % p
        okW[0] += (al - 2 * (9 * (((Q9 - T1) % M2) // p) - 9 * pow(2, -1, p) * chi * L - 9 * (Q9 * T1 - T2))) % p == 0
        okW[1] += (T1 - 2 * lam3 + p * pow(2, -1, M2) * chi * L) % M2 == 0
        okW[2] += (T2 - 2 * q3 * q3 - 5 * chi * L) % p == 0
        n += 1
    print(f'(17,6,72) via (10,3,9), 11 <= p < {pmax}: reduction {okW[0]}/{n}, T1 law {okW[1]}/{n}, T2 law {okW[2]}/{n}')

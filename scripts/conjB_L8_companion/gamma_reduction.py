"""Round 3 for the L8 companion: the U-part congruence obs:L8Gamma (lem:L8Euler, prop:L8ep2, prop:L8Ux, prop:L8Gred
in sec/digits.tex).  chi = chi_{-4}(p), E = E_{p-3}, h = (p-1)/2, s_n the L8 companion (s_0=0, s_1=1), e_p = -p^3 s_p.
 (1) lem:L8Euler: sum_{k<=p/4} k^-2 == 4 chi E, sum_{i<=h} (-1)^i i^-2 == 2 chi E, E_h == E/2 and
     E_p - chi/p^2 == E (E_k = sum_{m<k} (-1)^m/(2m+1)^2)               (mod p), all primes 5 <= p < P1.
 (2) prop:L8ep2: p^2 s_p == chi + p^2 E (mod p^3), i.e. e_p == -chi p - p^3 E (mod p^4), 5 <= p < P1.
 (3) sigma_1 = s_{p-1}/p == -chi E/4 (mod p), 5 <= p < P1 (rem:L8sigma; not proved).
 (4) prop:L8Ux and prop:L8Gred: U(h x^p) == x h (mod p^2), U(h x^{p+1}) == 3 chi p x^2 h (mod p^2), and
     X = (U(h x^p) - x h)/p^2 == 48 chi E x^2 h (mod p), first N q-coefficients, 5 <= p <= P2.
Usage: python3 gamma_reduction.py [P1 [P2 [N]]]  (defaults 1000 47 60) -> data/anomalous/outside/conjB_L8_gamma_reduction.txt
"""
import sys, os
from sympy import primerange, euler
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE)
from wronskian2 import s_mod, series
from t1_uniform import rec
P1 = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
P2 = int(sys.argv[2]) if len(sys.argv) > 2 else 47
N = int(sys.argv[3]) if len(sys.argv) > 3 else 60
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
iv = lambda a, M: pow(a % M, -1, M)
ok1 = ok2 = ok3 = 0; n1 = 0
for p in primerange(5, P1):
    n1 += 1; h = (p - 1) // 2; chi = 1 if p % 4 == 1 else -1; E = int(euler(p - 3)) % p
    c1 = sum(iv(k * k, p) for k in range(1, p // 4 + 1)) % p == 4 * chi * E % p
    c2 = sum((-1) ** i * iv(i * i, p) for i in range(1, h + 1)) % p == 2 * chi * E % p
    c3 = sum((-1) ** m * iv((2 * m + 1) ** 2, p) for m in range(h)) % p == E * iv(2, p) % p
    c4 = sum((-1) ** m * iv((2 * m + 1) ** 2, p) for m in range(p) if 2 * m + 1 != p) % p == E
    ok1 += c1 and c2 and c3 and c4
    M = p ** 4; S = s_mod(p, M)
    P_, Q_ = rec(p); ep = (-P_ * S[p - 1] + Q_ * S[p - 2]) % M
    ok2 += ep == (-chi * p - p ** 3 * E) % M
    ok3 += S[p - 1] % p == 0 and (S[p - 1] // p) % p == (-chi * E * iv(4, p)) % p
say(f'(1) lem:L8Euler, four sums, primes 5 <= p < {P1}: {ok1}/{n1}')
say(f'(2) prop:L8ep2, e_p == -chi p - p^3 E_(p-3) mod p^4: {ok2}/{n1}')
say(f'(3) s_(p-1)/p == -chi E_(p-3)/4 mod p: {ok3}/{n1}')
n4 = ok4 = 0
for p in primerange(5, P2 + 1):
    n4 += 1; m = 4; pm = p ** m; NN = p * (N + 2) + 10
    R, qx, v, xq, Fq, g, h = series(p, NN, m)
    co = lambda f: [int(c) for c in f.coeffs()] + [0] * NN
    hxp = co(R.mul(h, R.pw(xq, p))); hxp1 = co(R.mul(h, R.pw(xq, p + 1)))
    xh = co(R.mul(h, xq)); x2h = co(R.mul(h, R.mul(xq, xq)))
    chi = 1 if p % 4 == 1 else -1; E = int(euler(p - 3)) % p
    a = all((hxp[p * k] - xh[k]) % p ** 2 == 0 for k in range(N))
    b = all((hxp1[p * k] - 3 * chi * p * x2h[k]) % p ** 2 == 0 for k in range(N))
    c = a and all(((hxp[p * k] - xh[k]) % p ** 3 // p ** 2 - 48 * chi * E * x2h[k]) % p == 0 for k in range(N))
    ok4 += a and b and c; say(f'(4) p={p}: U(hx^p)==xh mod p^2 {a}; U(hx^(p+1))==3chi p x^2h mod p^2 {b}; X==48chiE x^2h mod p {c}')
say(f'(4) all three, primes 5 <= p <= {P2}, {N} coefficients: {ok4}/{n4}')
fn = os.path.join(HERE, '..', '..', 'data', 'anomalous', 'outside', 'conjB_L8_gamma_reduction.txt')
open(fn, 'w').write('\n'.join(out) + '\n')

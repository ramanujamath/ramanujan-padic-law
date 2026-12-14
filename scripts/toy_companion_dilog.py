"""Toy C-family (2,1,1): v_n = C(2n,n), companion w_k = H_k^(2).
Check: for z = t/(1+t)^2 in F_p,
  sum_{k<p} C(2k,k) H_k^(2) z^k == 2 (1+t)/(1-t) [ L2(t/(1+t)) - L2(1/(1+t)) ]  (mod p),
L2(x) = sum_{k=1}^{p-1} x^k/k^2 the finite dilogarithm.  (1+t)/(1-t) = (1-4z)^(-1/2) is the period F(z)."""
from math import comb
def check(pmax=140):
    tot = ok = 0
    for p in [q for q in range(7, pmax) if all(q % d for d in range(2, q))]:
        inv = lambda x: pow(x % p, -1, p)
        H2 = [0]*p
        for k in range(1, p): H2[k] = (H2[k-1] + inv(k*k)) % p
        L = lambda x: sum(pow(x, k, p)*pow(k, -2, p) for k in range(1, p)) % p
        for t in range(1, p-1):
            if (1+t) % p == 0 or (1-t) % p == 0: continue
            z = t*inv((1+t)**2) % p
            Y = sum(comb(2*k, k)*H2[k]*pow(z, k, p) for k in range(p)) % p
            rhs = 2*(1+t)*inv(1-t)*(L(t*inv(1+t)) - L(inv(1+t))) % p
            tot += 1; ok += (Y - rhs) % p == 0
    return ok, tot
if __name__ == '__main__': print('toy companion = finite dilogarithm:', check())

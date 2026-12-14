"""R3: the ASD-type congruence for the meromorphic weight-4 form g = 2 F theta_q x of family (10,3,9), and the
leading-digit test of the mechanism  sum_{cond p} L(zeta) = p^2 (theta U h)(z),  h = theta^{-3}(g - p V g).

(A_chi)  g_{pm} == chi_{-3}(p) p g_m  (mod p^{3 + 2 v_p(m)})   for all m >= 1, p >= 5.
Checked (2026-12-14): all 17638 pairs with 5 <= p <= 500, m <= 14000/p; no failure.  (With +p in place of chi*p it
fails at every p == 2 mod 3: the eigenvalue is the Frobenius of the Tate line at the pole, disc -3.)
Leading digit: (2cBz/sqrt P(z)) (theta U h)(z) == log_p(R_p)/p^3 (mod p) at (1/54,7): 3=3, (1/54,13): 2=2,
(-1/12,13): 0=0, (1/54,61): 44=44.  (theta U h)/sqrt(P) * H(x) is a polynomial mod p of degree (p-3)/2.
Usage: python3 r3_asd_congruence.py   (cypari2; ~15 s)
"""
import cypari2
pari = cypari2.Pari(); pari.allocatemem(6 * 10**9)
pari('a=10;b=3;c=9;')
pari('Etaq(d,L)=subst(eta(q+O(q^(ceil(L/d)+1))),q,q^d)+O(q^L)')
L = 14000
pari(f'LL={L}; E1=Etaq(1,LL);E2=Etaq(2,LL);E3=Etaq(3,LL);E6=Etaq(6,LL)')
pari('tq=q*E1^4*E6^8/(E2^8*E3^4); f0q=E2^6*E3/(E1^3*E6^2); xq=tq*(1-a*tq+c*tq^2)/(1-c*tq^2)^2; Fq=(1-c*tq^2)*f0q^2; gq=2*Fq*q*deriv(xq)')
g = [int(x) for x in pari('Vec(gq)')]
def v(n, p):
    k = 0
    while n % p == 0: n //= p; k += 1
    return k
if __name__ == '__main__':
    bad = 0; pairs = 0
    for p in [int(x) for x in pari('primes([5,500])')]:
        lam = int(pari(f'kronecker(-3,{p})')) * p
        for m in range(1, (L - 1) // p + 1):
            d = g[p*m - 1] - lam * g[m - 1]; pairs += 1
            if d and v(d, p) < 3 + 2 * v(m, p): bad += 1
    print('pairs', pairs, 'failures', bad)

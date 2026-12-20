"""(E)-thread, round 11 (2026-12-20): checks for the proofs of (M2)-(M5) of thm:DLleg54red
(lem:leg54M2, lem:euler2, prop:leg54M345).
 (a) lem:euler2(2) as an identity of rational functions of a, r <= 6;
 (b) the exact identities of lem:euler2 at a = -1/3 (sums over r < p), p = 11, 13, 17;
 (c) the reductions of gamma_k, c_k modulo p (resp. p^2) and the k = 0 values, 11 <= p < PMAX;
 (d) H2_M, H2_[p/6], H3_M, sum_{r<=M} t(M,r) H_r/r modulo p, and (M2)-(M5), 11 <= p < PMAX;
 (e) rem:leg54V: the reflection identity, the Euler convolution at eps = -p, and (V1) in reflected form, p = 11..23.
Usage: python3 scripts/conjB_leg54_M_proofs.py [PMAX]   (default 120)"""
import sys
import sympy as sp
from fractions import Fraction as F
from math import factorial, comb
def part_a():
    a = sp.Symbol('a'); ok = True
    T = lambda r: sp.prod([(i-a)*(1+a+i) for i in range(r)])/sp.factorial(r)**2
    Hn = lambda n, k=1: sum(sp.Rational(1, i**k) for i in range(1, n+1))
    for r in range(1, 7):
        S1 = sum(1/(i-a)+1/(1+a+i) for i in range(r)); S2 = sum(1/(i-a)**2+1/(1+a+i)**2 for i in range(r))
        lhs = T(r)*((S1-Hn(r))**2-(S2-Hn(r, 2))-Hn(r)**2-Hn(r, 2))
        rhs = 2*sum(T(k)*(Hn(r-k-1)-Hn(k))/(r-k) for k in range(r))
        ok &= sp.simplify(lhs-rhs) == 0
        ok &= sp.simplify(T(r)*S1-sum(T(k)/(r-k) for k in range(r))) == 0
    print('(a) lem:euler2 (1), (2) as rational identities, r <= 6:', ok)
def tables(p):
    H = [F(0)]; H2 = [F(0)]; H3 = [F(0)]
    for i in range(1, 3*p):
        H.append(H[-1]+F(1, i)); H2.append(H2[-1]+F(1, i*i)); H3.append(H3[-1]+F(1, i**3))
    return H, H2, H3
def part_b():
    for p in (11, 13, 17):
        H, H2, H3 = tables(p); G = lambda r: F(factorial(3*r), factorial(r)**3*27**r)
        S1 = lambda r: 3*H[3*r]-H[r]; S2 = lambda r: 9*H2[3*r]-H2[r]
        ok = True
        for w in (lambda r: F(1, r), lambda r: F(1, r*r), lambda r: H[r]/r):
            lhs = sum(G(r)*S1(r)*w(r) for r in range(1, p))
            rhs = sum(G(k)*sum(w(k+m)/m for m in range(1, p-k)) for k in range(p-1))
            ok &= lhs == rhs
        lhs = sum(G(r)/(2*r)*((S1(r)-H[r])**2-(S2(r)-H2[r])-H[r]**2-H2[r]) for r in range(1, p))
        rhs = sum(G(k)*sum((H[m-1]-H[k])/(m*(m+k)) for m in range(1, p-k)) for k in range(p-1))
        print(f'(b) p={p}: exact identities of lem:euler2 at a=-1/3:', ok and lhs == rhs)
def md(x, p): x = F(x); return x.numerator*pow(x.denominator, -1, p) % p
def vp(x, p):
    x = F(x)
    if x == 0: return 99
    v = 0; n, d = x.numerator, x.denominator
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v
def part_cd(PMAX):
    badc, badd = [], []
    for p in sp.primerange(11, PMAX):
        H, H2, H3 = tables(p); B = F(str(sp.bernoulli(p-3))); U = F(str(sp.bernoulli(p-2, sp.Rational(1, 3))))
        e = 1 if p % 3 == 1 else -1; q = F(pow(3, p-1)-1, p); Q = F(27**(p-1)-1, p); M = p//3
        ok = vp(H2[p-1]-F(2, 3)*p*B, p) >= 2 and md(H3[p-1], p) == 0 and md(sum(H[m]/F(m*m) for m in range(1, p))-B, p) == 0
        ok &= md(sum(H[m-1]/F(m*m) for m in range(1, p))-B, p) == 0
        for k in range(1, p-1):
            g1 = sum(F(1, m*(m+k)) for m in range(1, p-k)); g2 = sum(F(1, m*(m+k)**2) for m in range(1, p-k))
            g3 = sum(H[m+k]/(m*(m+k)) for m in range(1, p-k)); ck = sum((H[m-1]-H[k])/(m*(m+k)) for m in range(1, p-k))
            ok &= vp(g1-(2*H[k]+p*H2[k])/k, p) >= 2 and md(g2-2*H[k]/k**2-H2[k]/k, p) == 0
            ok &= md(g3-F(3, 2)*(H[k]**2+H2[k])/k, p) == 0 and md(ck-(3*H2[k]-H[k]**2)/(2*k), p) == 0
        if not ok: badc.append(p)
        t = lambda r: (-1)**r*comb(M, r)*comb(M+r, r)
        ok = md(H2[M]-e*U/2, p) == 0 and md(H2[p//6]-F(5, 2)*e*U, p) == 0 and md(H3[M]+4*B, p) == 0
        ok &= md(sum(t(r)*H[r]/r for r in range(1, M+1))-F(3, 2)*e*U, p) == 0
        G = lambda r: F(factorial(3*r), factorial(r)**3*27**r)
        D = lambda r: 3*H[3*r]-4*H[r]; E = lambda r: -F(9, 2)*H2[3*r]+2*H2[r]
        m2 = sum(G(r)*H[r-1]/r for r in range(1, p))-(F(9, 2)*q**2+F(3, 2)*e*U)
        m3 = sum(G(r)/r*(D(r)+H[r-1]) for r in range(1, p))-(F(9, 2)*q**2-F(p, 6)*(27*q**3-52*B))
        m4 = sum(G(r)/r*(H[r-1]*(D(r)-Q+H[r-1])-H2[r-1]) for r in range(1, p))-(-F(9, 2)*q**3+F(19, 3)*B)
        m5 = sum(G(r)/r*(E(r)+D(r)**2/2+H[r-1]*D(r)/2) for r in range(1, p))+(2*B+9*e*q*U)/4
        ok &= vp(m2, p) >= 1 and vp(m3, p) >= 2 and vp(m4, p) >= 1 and vp(m5, p) >= 1
        if not ok: badd.append(p)
    print(f'(c) reductions of gamma_k, c_k and the k=0 values, 11 <= p < {PMAX}: failures', badc)
    print(f'(d) lem:leg54M2 values and (M2)-(M5), 11 <= p < {PMAX}: failures', badd)
def part_e():
    def poch(x, n):
        r = F(1)
        for i in range(n): r *= x+i
        return r
    Gd = lambda r, e: poch(F(1, 3)+e, r)*poch(F(2, 3)+e, r)/poch(1+e, r)**2
    for p in (11, 13, 17, 19, 23):
        G = lambda r: F(factorial(3*r), factorial(r)**3*27**r); Gp = Gd(p, 0)
        ok = all(G(r)*r*r*Gd(p-r, -p) == p*p*Gp for r in range(1, p))
        ok &= all(Gd(r, -p)*comb(p-1, r) == sum(comb(p, r-k)*G(k)/comb(p-1, k) for k in range(r+1)) for r in range(p))
        S = sum(Gd(r, -p)/(p-r) for r in range(1, p)); q = F(pow(3, p-1)-1, p); B = F(str(sp.bernoulli(p-3)))
        ok &= vp(S-F(6)/F(27)**p*(-F(27, 2)*q-F(27, 2)*p*q*q+p*p*(F(55, 3)*B-F(9, 2)*q**3)), p) >= 3
        print(f'(e) p={p}: reflection G_r r^2 G_(p-r)(-p) = p^2 G_p, Euler convolution, (V1) in reflected form:', ok)
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 120
    part_a(); part_b(); part_cd(PMAX); part_e()

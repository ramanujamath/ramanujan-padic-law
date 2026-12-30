# (G64) round 7 (2026-12-30): proof of S_B == 0 (mod p) (prop:L8SBproved).
#   H(k,j) = (8k+5-6j) k! (3/2-3j)_{2k} / ((3/2)_k (3/2-j)_k^2 36^k),  r(j) = (6j-1)(6j+1)/(9(2j-1)^2),
#   G(k,j) = H(k,j) 36k(2k+1)(k+1/2-j)^2/((2k+c-3)(2k+c-2)(2k+c-1)(8k+5-6j)),  c = 3/2-3j.
#  (1) H(k,j+1) - r(j)H(k,j) = r(j)[G(k+1,j)-G(k,j)] (rational functions);
#  (2) sum_k H(k,0) = pi sqrt3 (numerical, 40 digits);
#  (3) Psi(M) = sum_{k<=M/2} H(k,(2M+3)/6) = 0 for 1<=M<=60, 3 ∤ M, and Psi(M) = r(j-1)r(j-2)Psi(M-6), 7<=M<=60, 3 ∤ M;
#  (4) termwise: S_B's terms T_{K-k} == -(T_K/(8K'+.)) ... i.e. T_{K-k} == u H(k,p/6) (mod p), u a unit, and S_B == 0 (mod p), 11<=p<PMAX.
import sys
from fractions import Fraction as Fr
from sympy import primerange, symbols, Rational, factor, together
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from g64_gamma_split import red, vp
def rf(a, n):
    r = Fr(1)
    for i in range(n): r *= a+i
    return r
def H(k, j): return (8*k+5-6*j)*rf(Fr(1), k)*rf(Fr(3, 2)-3*j, 2*k)/(rf(Fr(3, 2), k)*rf(Fr(3, 2)-j, k)**2*36**k)
def r(j): return Fr((6*j-1)*(6*j+1), 9*(2*j-1)**2)
def Psi(M): j = Fr(2*M+3, 6); return sum(H(k, j) for k in range(M//2+1)), j
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    k, j = symbols('k j'); c = Rational(3, 2)-3*j
    sr = (6*j-1)*(6*j+1)/(9*(2*j-1)**2)
    rho = (8*k-1-6*j)/(8*k+5-6*j)*(c-3)*(c-2)*(c-1)/((c+2*k-3)*(c+2*k-2)*(c+2*k-1))*((Rational(1, 2)-j+k)/(Rational(1, 2)-j))**2
    kr = (8*k+13-6*j)/(8*k+5-6*j)*(k+1)*(c+2*k)*(c+2*k+1)/((k+Rational(3, 2))*(Rational(3, 2)-j+k)**2*36)
    Rc = lambda kk: 36*kk*(2*kk+1)*(kk+Rational(1, 2)-j)**2/((2*kk+c-3)*(2*kk+c-2)*(2*kk+c-1)*(8*kk+5-6*j))
    print('(1) WZ identity (rational functions in k, j):', factor(together(rho - sr - sr*(Rc(k+1)*kr - Rc(k)))) == 0)
    from mpmath import mp, mpf, nsum, inf, factorial, rf as mrf, pi, sqrt
    mp.dps = 40
    v = nsum(lambda n: (8*n+5)*factorial(n)*mrf(mpf(3)/4, n)*mrf(mpf(5)/4, n)/(mrf(mpf(3)/2, n)**3*9**n), [0, inf])
    print('(2) sum_k H(k,0) - pi*sqrt(3) =', mp.nstr(v-pi*sqrt(3), 3), ';  H(k,0) is (8k+5)k!(3/4)_k(5/4)_k/((3/2)_k^3 9^k):',
          all(H(kk, 0) == Fr(8*kk+5)*rf(Fr(1), kk)*rf(Fr(3, 4), kk)*rf(Fr(5, 4), kk)/(rf(Fr(3, 2), kk)**3*9**kk) for kk in range(30)))
    z = all(Psi(M)[0] == 0 for M in range(1, 61) if M % 3)
    rec = all(Psi(M)[0] == r(Psi(M)[1]-1)*r(Psi(M)[1]-2)*Psi(M-6)[0] for M in range(7, 61) if M % 3)
    print(f'(3) Psi(M)=0 for 3∤M, M<=60: {z};  six-step recurrence: {rec}')
    n = c4 = c5 = 0
    for p in primerange(11, PMAX):
        n += 1; m = p//4; P = p
        h = (p-1)//2
        W = [Fr(1), Fr(1)]
        for s in range(2, h+1): W.append(W[s-2]*Fr(9*(2*s-3)**3, 4*(s-1)*s*(2*s-1)))
        SB = sum((4*s+1)*W[s] for s in range(h) if (s-h) % 2)
        c5 += vp(SB, p) >= 1
        if p % 4 == 1: K = m-1; T = lambda i: (8*i+5)*W[2*i+1]
        else: K = m; T = lambda i: (8*i+1)*W[2*i]
        u = red(T(K)/H(0, Fr(p, 6)), p) if red(H(0, Fr(p, 6)), p) else None
        c4 += u is not None and u != 0 and all(red(T(K-kk), p) == u*red(H(kk, Fr(p, 6)), p) % p for kk in range(K+1))
    print(f'(4) S_B terms == u H(k,p/6) mod p termwise (u a unit): {c4}/{n};  S_B == 0 mod p: {c5}/{n}   (11<=p<{PMAX})')

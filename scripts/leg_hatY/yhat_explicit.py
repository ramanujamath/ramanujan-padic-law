"""hat Y modulo p as an explicit finite sum over F_p (sec/digits.tex, lem:legpfaffw, prop:legYhatmodp).

For the five rational-W Leg32/Leg54 series (A+Bn, z) and primes 13 <= p < PMAX prime to the data:
 (1) the deformed Pfaff form of lem:legpfaffw, exactly, at w = 1/7, -2/9, 3/5, 5/11 and n <= 25 (both families);
 (2) the explicit formulas of prop:legYhatmodp for T_1 mod p and hat Y mod p (binomials and harmonic numbers
     over F_p only) against T_1 and hat Y computed from their definitions (deformed recurrence, lem:d2exact);
 (3) the operator identity L o (1-y)^(a-1) = (1-y)^a D_{a,a} symbolically in a (sympy).
Usage: python3 yhat_explicit.py [PMAX]   (default 300)
"""
import sys
from fractions import Fraction as Fr
from math import comb
from deformed_pfaff_check import FAM, rho, sighat_pfaff
from yhat_modp import SER, md, yhat_direct


def explicit(ser, p):
    fam, a, R, abc, z, A, B = ser
    am = md(a, p); m = (-am) % p; mp = p-1-m; h = (p-1)//2
    inv = lambda x: pow(x % p, -1, p)
    Hs = [0]*(p)
    for n in range(1, p): Hs[n] = (Hs[n-1] + inv(n)) % p
    t = md(4*R*z, p)
    bm = lambda n, k: comb(n, k) % p if 0 <= k <= n else 0
    c = [(-1)**k*bm(h, k) % p for k in range(h+1)]
    gam = [(Hs[h-k]-Hs[h]-Hs[k]) % p for k in range(h+1)]
    fh = 1
    for i in range(1, h+1): fh = fh*i % p
    def fac(n):
        v = 1
        for i in range(1, n+1): v = v*i % p
        return v
    Rk = {k: (-1)**h*fh*fac(k-1-h)*inv(fac(k)) % p for k in range(h+1, p)}
    nu = [(-1)**n*bm(mp, n) % p for n in range(p)]          # zero for n > m'
    G0 = [0]*(p); K = [0]*(p)
    for i in range(1, m+1):
        wgt = (-1)**(i-1)*inv(i*(m+1-i)*bm(m, i)) % p
        G0[i] = (G0[i-1] + wgt) % p
        K[i] = (K[i-1] + wgt*(Hs[i-1]-Hs[m-i])) % p
    psi = [0]*p; dpsi = [0]*p
    for j in range(1, p):
        if j <= m:
            psi[j] = bm(m, j)**2*G0[j] % p
            dpsi[j] = (2*(Hs[m-j]-Hs[j])*psi[j] + 2*bm(m, j)**2*K[j]) % p
        else:
            psi[j] = (-1)**m*(fac(m)*fac(j-1-m)*inv(fac(j)))**2 % p
            dpsi[j] = 2*(Hs[j-1-m]-Hs[j]+Hs[m])*psi[j] % p
    N = [sum(nu[k-j]*psi[j] for j in range(1, k+1)) % p for k in range(p)]
    dN = [sum(nu[k-j]*dpsi[j] for j in range(1, k+1)) % p for k in range(p)]
    f = inv(2*R)
    T1 = f*sum((A+B*k)*pow(t, k, p)*c[k]*N[k] for k in range(1, h+1)) % p
    Y = sum(pow(t, k, p)*c[k]*((B+(A+B*k)*gam[k])*N[k] + (A+B*k)*dN[k]) for k in range(1, h+1))
    Y += sum((A+B*k)*pow(t, k, p)*Rk[k]*N[k] for k in range(h+1, p))
    return T1, f*Y % p

def main():
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    out = []
    # (1)
    ok = all(all((1+2*w)/(1+w)**3*x == y for x, y in zip(rho(abc, w, 25), sighat_pfaff(a, Rr, w, 25)))
             for (a, Rr, abc) in FAM.values() for w in [Fr(1, 7), Fr(-2, 9), Fr(3, 5), Fr(5, 11)])
    out.append(f'(1) deformed Pfaff form, exact, n<=25, four values of w, Leg32 and Leg54: {ok}')
    # (3)
    try:
        import sympy as sp
        y, a = sp.symbols('y a'); F = sp.Function('F')(y)
        th = lambda g: y*sp.diff(g, y)
        L = lambda g: th(th(g)) - y*(2*th(th(g))+2*th(g)+(1-a+a**2)*g) + y**2*(th(th(g))+2*th(g)+g)
        Dop = lambda g: th(th(g)) - y*(th(th(g))+2*a*th(g)+a*a*g)
        diffr = sp.simplify(sp.powsimp(sp.expand(L((1-y)**(a-1)*F)*(1-y)**(1-a)), force=True) - (1-y)*Dop(F))
        out.append(f'(3) L o (1-y)^(a-1) = (1-y)^a D_(a,a), symbolically in a: {diffr == 0}')
    except ImportError:
        out.append('(3) skipped (no sympy)')
    # (2)
    for ser in SER:
        n = okT = okY = 0
        for p in range(5, PMAX):
            if any(p % d == 0 for d in range(2, int(p**.5)+1)): continue
            z = ser[4]
            if any(x % p == 0 for x in (z.numerator, z.denominator)): continue
            n += 1
            T1, Y = explicit(ser, p); T1d, Yd = yhat_direct(ser, p)
            okT += T1 == T1d; okY += Y == Yd
        out.append(f'(2) {ser[0]} at {ser[4]}: T_1 mod p {okT}/{n}, hat Y mod p {okY}/{n}, 5<=p<{PMAX}')
    print('\n'.join(out))

if __name__ == '__main__':
    main()

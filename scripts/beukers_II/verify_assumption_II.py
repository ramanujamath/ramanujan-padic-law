#!/usr/bin/env python3
"""Verify Beukers' Assumption (II) [Beu, Section 1] for the good families
used in prop:corrected, prop:legpull and cor:outsidecong.

For each family we take the modular parametrization of [Beu, Appendix C]
(eta quotients t(tau), Theta(tau) on Gamma = Gamma_0(N)+<W_e : e in S>) and check:

 (a) t = q + q^2 Z[[q]], Theta = 1 + q Z[[q]]  (integrality, exact);
 (b) Theta(q) = F(s t(q)) to O(q^M)  (exact; s = -1 for Beukers' "twisted" cases);
 (c) eta-quotient criteria (Newman/Ligozat): Theta has weight 2 and t weight 0 on
     Gamma_0(N) with trivial character (sum d r_d = 0 mod 24, sum (N/d) r_d = 0 mod 24,
     prod d^{r_d} a rational square);
 (d) invariance under the Atkin-Lehner involutions W_e, e in S: the exponent vector is
     invariant under d -> e d / gcd(e,d)^2 (exact), so t|W_e = c t and Theta|W_e = c' Theta
     with c, c' constants; since W_e^2 is a scalar times an element of Gamma_0(N),
     c^2 = c'^2 = 1, and the sign is read off numerically at one point (error << 1);
 (e) cusp orders (Ligozat): t has a simple zero at infinity, and its poles (and zeros) have
     total degree [Gamma : Gamma_0(N)] = 2^|S| on X_0(N); since t is Gamma-invariant, it has
     degree 1 on X(Gamma), so X(Gamma) has genus 0 and t is a Hauptmodul,
     and Theta vanishes only at the cusps where t has a pole.  Then the zero order of
     Theta at the pole of t, in the local parameter of X(Gamma), is
        r = (zero degree of Theta on X_0(N)) / (pole degree of t on X_0(N)),
     and the valence formula gives r = psi(N) / (6 * 2^|S|) as a check.
 Eta products have no zeros or poles in the upper half plane.

Output: data/anomalous/beukers_II/verify_assumption_II.txt
"""
import sys, os
from fractions import Fraction as Fr
from math import comb, gcd, isqrt, factorial
import mpmath as mp

M = 400  # number of q-coefficients compared in (b)

def eta_qexp(exps, M):
    """q-expansion of prod eta(d tau)^{r_d}, without the q^{sum d r_d/24} factor; integer list."""
    ser = [0]*M; ser[0] = 1
    for d, r in exps.items():
        # multiply by prod_n (1-q^{dn})^r
        for n in range(1, (M-1)//d + 1):
            k = d*n
            if r > 0:
                for _ in range(r):
                    for i in range(M-1, k-1, -1):
                        ser[i] -= ser[i-k]
            else:
                for _ in range(-r):
                    for i in range(k, M):
                        ser[i] += ser[i-k]
    return ser

def qorder(exps):
    s = sum(d*r for d, r in exps.items())
    assert s % 24 == 0
    return s // 24

def mul(a, b, M):
    c = [0]*M
    for i, x in enumerate(a):
        if x:
            for j in range(0, M-i):
                c[i+j] += x*b[j]
    return c

def compose(gs, t, M):
    """sum g_n t^n, t = q + ..., truncated at q^M."""
    res = [0]*M; pw = [0]*M; pw[0] = 1
    for n in range(M):
        if n >= len(gs): break
        g = gs[n]
        for i in range(M): res[i] += g*pw[i]
        pw = mul(pw, t, M)
    return res

def rec_seq(A, B, C, D, n):
    g = [Fr(1)]
    for k in range(n-1):
        prev = g[k-1] if k > 0 else 0
        g.append(((2*k+1)*(A*k*k+A*k+B)*g[k] - k*(C*k*k+D)*prev)/Fr((k+1)**3))
    for x in g: assert x.denominator == 1
    return [int(x) for x in g]

def divisors(N): return [d for d in range(1, N+1) if N % d == 0]

def psi(N):
    r = Fr(N); m = N; p = 2
    while p*p <= m:
        if m % p == 0:
            r *= Fr(p+1, p)
            while m % p == 0: m //= p
        p += 1
    if m > 1: r *= Fr(m+1, m)
    return r

def ligozat(exps, N, d):
    return Fr(N, 24)*sum(Fr(gcd(d, de)**2*r, gcd(d, N//d)*d*de) for de, r in exps.items())

def is_square_rat(x):
    x = Fr(x)
    if x <= 0: return False
    a, b = x.numerator, x.denominator
    return isqrt(a)**2 == a and isqrt(b)**2 == b

def eta_num(tau, exps):
    """numerical value of prod eta(d tau)^{r_d}"""
    val = mp.mpc(1)
    for d, r in exps.items():
        val *= mp.power(eta1(d*tau), r)
    return val

def eta1(tau):
    q = mp.exp(2j*mp.pi*tau)
    return mp.exp(2j*mp.pi*tau/24)*mp.qp(q)

def al_matrix(e, N):
    # [[e x, y],[N, e]] with det e: e*x - (N/e)*y = 1
    f = N//e
    for x in range(1, 200):
        if (e*x - 1) % f == 0:
            y = (e*x - 1)//f
            return (e*x, y, N, e)
    raise ValueError

FAMILIES = []
def fam(name, rec, N, S, t, Th, sign, theorem, g=None):
    FAMILIES.append(dict(name=name, rec=rec, N=N, S=S, t=t, Th=Th, sign=sign, theorem=theorem, g=g))

# good families of thm:pullbacks; data from [Beu, Appendix C], (16,8,256,0) from Jacobi
fam("Apery (17,5,1,0) = Almkvist (gamma)", (17,5,1,0), 6, [6], {1:12,6:12,2:-12,3:-12}, {2:7,3:7,1:-5,6:-5}, 1, "Thm 1.13")
fam("(7,3,81,0) = Almkvist-Zudilin (delta)", (7,3,81,0), 6, [2], {3:4,6:4,1:-4,2:-4}, {1:3,2:3,3:-1,6:-1}, -1, "Thm 1.13")
fam("Domb (10,4,64,0) = Almkvist (alpha)", (10,4,64,0), 6, [3], {2:6,6:6,1:-6,3:-6}, {1:4,3:4,2:-2,6:-2}, -1, "Thm 1.13")
fam("(12,4,16,0) = Almkvist (epsilon)", (12,4,16,0), 8, [8], {1:8,8:8,2:-8,4:-8}, {2:6,4:6,1:-4,8:-4}, 1, "Thm 1.13")
fam("(9,3,-27,0) = Almkvist (zeta)", (9,3,-27,0), 9, [9], {1:6,9:6,3:-12}, {3:10,1:-3,9:-3}, 1, "Thm 1.13")
fam("(16,8,256,0), g_n = sum C(2k,k)^2 C(2n-2k,n-k)^2", (16,8,256,0), 4, [], {1:8,4:16,2:-24}, {2:20,1:-8,4:-8}, 1, "Thm 1.13")
# hypergeometric families of prop:legpull(1) and cor:outsidecong
fam("(32,8,0,0) = C(2n,n)^3, F(1/2,1/2,1/2|64t)", (32,8,0,0), 4, [4], {1:24,4:24,2:-48}, {2:20,1:-8,4:-8}, 1, "Thm 1.13")
# (eta) for comparison: character (d/5) on Gamma_0(5), so (2) fails; handled by lem:L5eta
fam("(11,5,125,0) = Almkvist (eta)", (11,5,125,0), 5, [], {5:6,1:-6}, {1:5,5:-1}, -1, "lem:L5eta (not Thm 1.13)")

def run(out):
    mp.mp.dps = 60
    allok = True
    for F in FAMILIES:
        N, S = F["N"], F["S"]
        lines = [f"== {F['name']}: N={N}, Gamma = Gamma_0({N})" + (("+<" + ",".join(map(str, S)) + ">") if S else "")]
        ok = True
        # (a)
        tq = eta_qexp(F["t"], M); otq = qorder(F["t"])
        Tq = eta_qexp(F["Th"], M); oTq = qorder(F["Th"])
        a_ok = (otq == 1 and tq[0] == 1 and oTq == 0 and Tq[0] == 1)
        t = [0] + tq[:M-1]
        lines.append(f" (a) t = q + {t[2]} q^2 + ..., Theta = 1 + {Tq[1]} q + ...: {'ok' if a_ok else 'FAIL'}")
        ok &= a_ok
        # (b)
        g = rec_seq(*F["rec"], M)
        st = [F["sign"]*x for x in t]
        comp = compose(g, st, M)
        b_ok = comp == Tq
        lines.append(f" (b) Theta = F({'+' if F['sign']>0 else '-'}t) to O(q^{M}): {'ok' if b_ok else 'FAIL'}")
        ok &= b_ok
        # (c)
        def crit(ex, wt):
            w = Fr(sum(ex.values()), 2)
            s1 = sum(d*r for d, r in ex.items()) % 24
            s2 = sum((N//d)*r for d, r in ex.items()) % 24
            pr = Fr(1)
            for d, r in ex.items(): pr *= Fr(d)**r
            sq = is_square_rat(pr)
            return w == wt and s1 == 0 and s2 == 0, sq, (w, s1, s2, pr)
        ct, sqt, it = crit(F["t"], 0); cT, sqT, iT = crit(F["Th"], 2)
        lines.append(f" (c) t: weight {it[0]}, sums mod 24 = {it[1]},{it[2]}, prod d^r = {it[3]} {'square' if sqt else 'NOT square'}")
        lines.append(f"     Theta: weight {iT[0]}, sums mod 24 = {iT[1]},{iT[2]}, prod d^r = {iT[3]} {'square' if sqT else 'NOT square (nontrivial character)'}")
        c_ok = ct and cT and sqt and sqT
        ok &= c_ok
        # (d)
        tau0 = mp.mpc(0.13, 0.71)
        d_ok = True
        for e in S:
            perm = lambda ex: {e*d//gcd(e, d)**2: r for d, r in ex.items()}
            inv_t = perm(F["t"]) == F["t"]; inv_T = perm(F["Th"]) == F["Th"]
            a, b, c, dd = al_matrix(e, N)
            w = (a*tau0 + b)/(c*tau0 + dd)
            ct_ = eta_num(w, F["t"])/eta_num(tau0, F["t"])
            cT_ = eta_num(w, F["Th"])*e/((c*tau0+dd)**2*eta_num(tau0, F["Th"]))
            sgn_t = int(mp.nint(mp.re(ct_))); sgn_T = int(mp.nint(mp.re(cT_)))
            err = max(abs(ct_ - sgn_t), abs(cT_ - sgn_T))
            good = inv_t and inv_T and sgn_t == 1 and abs(sgn_T) == 1 and err < mp.mpf(10)**-40
            d_ok &= good
            lines.append(f" (d) W_{e} = [[{a},{b}],[{c},{dd}]]: exponents invariant t:{inv_t} Theta:{inv_T}; t|W = {sgn_t}*t, Theta|W = {sgn_T}*Theta (chi(W_{e}) = {sgn_T}), numerical error {mp.nstr(err,3)}")
        ok &= d_ok
        # (e)
        divs = divisors(N)
        ordt = {d: ligozat(F["t"], N, d) for d in divs}
        ordT = {d: ligozat(F["Th"], N, d) for d in divs}
        from sympy import totient
        ncusp = {d: int(totient(gcd(d, N//d))) for d in divs}
        poles = {d: -o for d, o in ordt.items() if o < 0}
        zeros_t = {d: o for d, o in ordt.items() if o > 0}
        zeros_T = {d: o for d, o in ordT.items() if o > 0}
        P = sum(poles[d]*ncusp[d] for d in poles)
        Z = sum(zeros_T[d]*ncusp[d] for d in zeros_T)
        idx = 2**len(S)
        Zt = sum(zeros_t[d]*ncusp[d] for d in zeros_t)
        e_hm = (P == idx and Zt == idx and zeros_t.get(N) == 1)
        e_zero = set(zeros_T) <= set(poles)
        r = Z/P if P else None
        e_val = (Z == psi(N)/6)
        lines.append(f" (e) cusps 1/d (number of cusps with denominator d): " + ", ".join(f"d={d}({ncusp[d]}): ord t={ordt[d]}, ord Theta={ordT[d]}" for d in divs))
        lines.append(f"     pole degree of t on X_0(N) = {P} (= [Gamma:Gamma_0(N)] = {idx}: {'Hauptmodul' if e_hm else 'FAIL'}); zeros of Theta only at poles of t: {e_zero}")
        lines.append(f"     zero degree of Theta = {Z} (valence psi(N)/6 = {psi(N)/6}: {e_val}); r = {r}; eta product: yes")
        ok &= e_hm and e_zero and e_val and r is not None and r <= 1
        verdict = "Assumption (II) holds" if ok else "Assumption (II) FAILS"
        if not ok and not sqT:
            verdict += " (character of Theta nontrivial on Gamma_0(N): part (2) fails)"
        lines.append(f" => {verdict}; congruence from {F['theorem']}")
        out.write("\n".join(lines) + "\n\n")
        if F["theorem"].startswith("Thm 1.13"): allok &= ok
    # hypergeometric families F(1/4,1/2,3/4|256t) and F(1/3,1/2,2/3|108t) [Beu, 9.2, 9.3]:
    # Theta is the Eisenstein series (N E2(N tau) - E2(tau))/(N-1), not an eta product;
    # t = h/(1+c h)^2, h = (eta_N/eta_1)^{24/(N-1)}.  Check Theta = F(t) (exact, to O(q^200)).
    def inv(a, M):
        b = [0]*M; b[0] = 1
        for n in range(1, M):
            b[n] = -sum(a[k]*b[n-k] for k in range(1, n+1))
        return b
    def sigma(n): return sum(d for d in range(1, n+1) if n % d == 0)
    Mh = 200
    for N, c, gf, name in [(2, 64, lambda n: factorial(4*n)//factorial(n)**4, "(128,24,0,0) = F(1/4,1/2,3/4|256t)"),
                           (3, 27, lambda n: factorial(3*n)*factorial(2*n)//factorial(n)**5, "(54,12,0,0) = F(1/3,1/2,2/3|108t)")]:
        h = [0] + eta_qexp({N: 24//(N-1), 1: -24//(N-1)}, Mh)[:Mh-1]
        den = [c*x for x in h]; den[0] += 1
        t = mul(h, inv(mul(den, den, Mh), Mh), Mh)
        Fq = compose([gf(n) for n in range(Mh)], t, Mh)
        E = [1] + [(24//(N-1))*(sigma(n) - N*(sigma(n//N) if n % N == 0 else 0)) for n in range(1, Mh)]
        ok = Fq == E
        allok &= ok
        out.write(f"== {name}: Theta = (N E2(N tau) - E2(tau))/(N-1), N={N}, t = h/(1+{c}h)^2: Theta = F(t) to O(q^{Mh}): {'ok' if ok else 'FAIL'}\n")
    out.write("\nALL Thm-1.13 families pass: %s\n" % allok)
    return allok

if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.abspath(os.path.join(here, "..", ".."))
    od = os.path.join(root, "data", "anomalous", "beukers_II"); os.makedirs(od, exist_ok=True)
    import io
    buf = io.StringIO(); ok = run(buf)
    open(os.path.join(od, "verify_assumption_II.txt"), "w").write(buf.getvalue())
    print(buf.getvalue())
    sys.exit(0 if ok else 1)

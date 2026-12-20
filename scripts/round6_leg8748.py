"""Round 6 of the four-large-series thread: the companion sums of obs:companion at Leg54 z = 1/8748 (k = Q).
Computes T1 = sum_{k<p}(A+Bk)s_k z^k mod p^2 and Y = B T0 + T1' mod p, and fits them by lattice reduction:
  T1 against lambda_l (l = 2,3,5; mod p^2 lifts), twisted by 1, chi = chi_-3(p), t = (5/p), chi t, and p chi^e L(3-p,chi_-3);
  Y against q_l, q_l q_m, Li2_p(x) for {2,3,5}-units x, chi L, with the same twists.
Usage: python3 scripts/round6_leg8748.py PMAX [NFIT]"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
from anomalous_catalogue import SERIES
from conjB_companion_sums import parts, fq, lam
from fit_p2 import load
from fit_p3dilog import sunits, li2
from large4_companion import lll_mod
I = 61
fam, z, A, B, D = SERIES[I]
a, b, c = 54, 21, 729
def rows(pmax, pmin=11):
    Lt = {p: L for p, ch, Sp, L in load(I)}
    out = []
    for p in sp.primerange(pmin, pmax):
        if p in (2, 3, 5, 17) or p not in Lt: continue
        T1, Y, vp1 = parts(a, b, c, z, A, B, p)
        out.append(dict(p=p, T1=T1, Y=Y, vp1=vp1, chi=int(sp.kronecker_symbol(-3, p)), t=int(sp.kronecker_symbol(5, p)), L=Lt[p]))
    return out
def fit(R, target, feats, mod, nfit):
    names = list(feats(R[0]))
    F = [feats(r) for r in R]
    fr = R[:nfit]
    sol = lll_mod([(mod(r), target(r)) for r in fr], [[F[j][n] for j in range(nfit)] for n in names])
    if not sol: return None
    bb = min(sol, key=lambda v: max(abs(x) for x in v))
    co = {n: Fr(x, bb[-1]) for n, x in zip(names, bb[:-1]) if x}
    ok = tot = 0
    for j in range(nfit, len(R)):
        M = mod(R[j])
        if any(q.denominator % R[j]['p'] == 0 for q in co.values()): continue
        tot += 1
        ok += sum(q.numerator * pow(q.denominator, -1, M) * F[j][n] for n, q in co.items()) % M == target(R[j]) % M
    return co, ok, tot
TW = lambda r: {'': 1, 'c': r['chi'], 't': r['t'], 'ct': r['chi'] * r['t']}
def fT1(r):
    p = r['p']; f = {}
    for tn, tv in TW(r).items():
        for l in (2, 3, 5): f[tn + 'lam' + str(l)] = tv * lam(l, p)
        f[tn + 'pL'] = tv * p * r['L']
    return f
XS = None
def fY(r, twists=('', 'c')):
    p = r['p']; q = {l: fq(l, p) % p for l in (2, 3, 5)}; f = {}
    base = {}
    for l in (2, 3, 5): base['q' + str(l)] = q[l]
    for l in (2, 3, 5):
        for m in (2, 3, 5):
            if l <= m: base[f'q{l}q{m}'] = q[l] * q[m]
    for x in XS: base['Li2(' + str(x) + ')'] = li2(x, p)
    base['L'] = r['L']
    for tn in twists:
        tv = TW(r)[tn]
        for k, v in base.items(): f[tn + k] = tv * v % p
    return f
if __name__ == "__main__" and "--extra" not in sys.argv:
    pmax = int(sys.argv[1]); nfit = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    cache = f'/tmp/r6/rows_{pmax}.json'
    if os.path.exists(cache): R = json.load(open(cache))
    else: R = rows(pmax); json.dump(R, open(cache, 'w'))
    print('primes', len(R), flush=True)
    R2 = [r for r in R if r['p'] > 100] + [r for r in R if r['p'] <= 100]
    print('T1 fit', fit(R2, lambda r: r['T1'], fT1, lambda r: r['p'] ** 2, nfit), flush=True)
    XS = sunits([2, 3, 5], 400)
    print('S-unit dilogs', len(XS), XS, flush=True)
    tws = tuple(os.environ.get('TW', ',c').split(','))
    print('Y fit', fit(R2, lambda r: r['Y'], lambda r: fY(r, tws), lambda r: r['p'], int(os.environ.get('NFY', '120'))), flush=True)
def check_combined(R):
    """T1 + pY == -(6/5)(1-2p)(Q2 + 2 Q3) + p[(6/5)Li2(-2) - (9/5)q2^2 - (6/5)q2 q3 + (843/20) chi L]  (mod p^2), Q_l the Fermat quotient mod p^2;
    and, with v_{p-1}/p == -chi(1 + p(2 + 6 q3)) (lem:legup1) and z^p, 4cz = 1/3:
    d2/p^2 == (2 chi/5)(lambda_2 + 2 lambda_3) - p chi[(8/5) q2 q3 + (2/5) q3^2 + (2/5) Li2(-2)] - (281/20) p L  (mod p^2)."""
    okc = okd = 0
    for r in R:
        p = r['p']; M = p * p; md = lambda x: Fr(x).numerator * pow(Fr(x).denominator, -1, M) % M
        q2, q3 = fq(2, p) % p, fq(3, p) % p; Q2, Q3 = fq(2, p), fq(3, p); chi, L = r['chi'], r['L']; li = li2(Fr(-2), p)
        lhs = (r['T1'] + p * r['Y']) % M
        rhs = (-md(Fr(6, 5)) * (1 - 2*p) * (Q2 + 2*Q3) + p * (md(Fr(6, 5)) * li - md(Fr(9, 5)) * q2*q2 - md(Fr(6, 5)) * q2*q3 + md(Fr(843, 20)) * chi * L)) % M
        okc += lhs == rhs
        zp = pow(md(z), p, M); vp1p = (-chi * (1 + p * (2 + 6*q3))) % M
        assert (r['vp1'] // p - vp1p) % M == 0 if p**3 > 0 else True
        d2 = vp1p * zp * 4 * c * lhs % M
        dl = (md(Fr(2, 5)) * chi * (lam(2, p) + 2*lam(3, p)) - p * chi * (md(Fr(8, 5)) * q2*q3 + md(Fr(2, 5)) * q3*q3 + md(Fr(2, 5)) * li) - md(Fr(281, 20)) * p * L) % M
        okd += d2 == dl
    return okc, okd, len(R)
# ---- extra checks (--extra): lem:legup1, the alpha_p law of lem:Sr for Leg32/Leg54, and S_p + d1 + d2 at 1/8748 ----
def u_leg(fam, n):
    if fam == 54:
        g = 1; s = 0
        for k in range(n + 1):
            if k: g = g * (3*k) * (3*k-1) * (3*k-2) // k**3
            s += sp.binomial(n, k) * (-1)**k * g * 27**(n - k)
        return s
    return sum(sp.binomial(n, k) * (-1)**k * sp.binomial(2*k, k)**2 * 16**(n - k) for k in range(n + 1))
def extra(out):
    from conjB_eis_series import Lval
    for fam, D, bb, cc, lfac in ((32, -4, 12, 256, (2, 8)), (54, -3, 21, 729, (3, 6))):
        ok = n = 0
        for p in sp.primerange(5, 400):
            e = int(sp.kronecker_symbol(D, p)); l, s = lfac
            ok += (u_leg(fam, p - 1) - e * pow(l, s * (p - 1), p * p)) % (p * p) == 0; n += 1
        print(f'lem:legup1 Leg{fam}: u_(p-1) == eps_p {lfac[0]}^({lfac[1]}(p-1)) mod p^2: {ok}/{n} (5 <= p < 400)', file=out, flush=True)
        ok = n = 0
        for p in list(sp.primerange(11, 200)) + list(sp.primerange(400, 700)):
            al = ((sp.binomial(2*p, p) * u_leg(fam, p) - 2*bb) // p**2) % p
            ok += (al - cc * int(sp.kronecker_symbol(D, p)) * Lval(D, p)) % p == 0; n += 1
        print(f'lem:Sr Leg{fam}: alpha_p == {cc} chi_{D}(p) L(3-p,chi_{D}): {ok}/{n} (11 <= p < 200, 400 < p < 700)', file=out, flush=True)
    # S_p + d1 + d2 at 1/8748, d2 from the fitted laws and lem:legup1, d1 from alpha_p
    Lt = {p: L for p, ch, Sp_, L in load(I)}; vals = []
    for p in sp.primerange(11, 400):
        if p == 17 or p not in Lt: continue
        M4 = p**4; M2 = p * p; md = lambda x, M: Fr(x).numerator * pow(Fr(x).denominator, -1, M) % M
        v = [1, 2*b]
        for n in range(2, p):
            al = 2*(2*n-1)*(a*(n-1)**2 + a*(n-1) + b); be = 4*c*(n-1)*(2*n-3)*(2*n-1)
            v.append((al*v[n-1] - be*v[n-2]) * pow(n**3, -1, M4) % M4)
        zz = md(z, M4); Sp_ = sum((A + B*n) * v[n] * pow(zz, n, M4) for n in range(p)) % M4
        alpha = ((sp.binomial(2*p, p) * u_leg(54, p) - 2*b) // p**2) % p
        chi = int(sp.kronecker_symbol(-3, p)); L = Lt[p]; q2, q3 = fq(2, p) % p, fq(3, p) % p
        T1 = (md(Fr(-6, 5), M2) * (lam(2, p) + 2*lam(3, p)) + p * chi * L * md(Fr(71, 20), M2)) % M2
        Yv = (md(Fr(6, 5), p) * li2(Fr(-2), p) + md(Fr(12, 5), p) * q2 + md(Fr(24, 5), p) * q3 - md(Fr(12, 5), p) * q2*q2 - md(Fr(6, 5), p) * q2*q3 - md(Fr(6, 5), p) * q3*q3 + md(Fr(193, 5), p) * chi * L) % p
        d2 = (-chi * (1 + p * (2 + 6*q3))) % M2 * pow(zz, p, M4) % M2 * 4 * c * p * p * ((T1 + p * Yv) % M2) % M4
        d1 = alpha * chi * (A + B) * md(z, p) % p * p**3
        r = (Sp_ + d1 + d2 - chi * p * A) % M4
        vals.append(r % p**3 == 0 and (r // p**3 - md(Fr(-287, 10), p) * L) % p == 0)
    print(f'S_p + d1 + d2 == chi p A - (287/10) p^3 L mod p^4 at 1/8748: {sum(vals)}/{len(vals)} (11 <= p < 400)', file=out, flush=True)
if __name__ == '__main__' and '--extra' in sys.argv:
    extra(sys.stdout)

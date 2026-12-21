"""Certified evaluation of the numerical steps of Section 13 (proof of Theorem thm:l1:cc).

Every quantity below is computed in Arb ball arithmetic (python-flint): each result is a ball
[m +/- r] that provably contains the true value. Nothing here is a floating-point estimate.

For each of the eleven level-one sections S (Table tab:l1:sections) the script
  1. checks the Hesse identity P^3 + P~^3 + (w0 - s^2) R P P~ = R^3 exactly;
  2. isolates all roots of P and R with certified enclosures (exact root s = 0 kept exact);
  3. encloses D(beta_S) by Proposition prop:l1:hessebeta / Remark rem:l1:commonroots at every embedding
     of the field of the coefficients and lambda, and D_chi(beta_S) as the chi-weighted average;
  4. encloses L(2, chi) = f^-2 sum_a chi(a) zeta(2, a/f) (exact Kronecker symbols, certified Hurwitz zeta);
  5. encloses R(h1)(tau0) from (eq:l1:R) with L3 = 62 zeta(3), exact integer coefficients h_n of E6/E4^(1/2),
     and a rigorous tail bound from the majorant of Lemma lem:l1:nonvan;
and certifies:
  (A) r_D = |D_chi|/(sqrt|D_chi| L(2,chi)) equals the tabulated rational a/b: a/b lies in the enclosure and the
      enclosure is narrower than 1/(b M), where M bounds the denominator of r_D (Lemma lem:l1:den:
      M = 2.6e20 for |D| <= 67, M = 1.8e61 for |D| = 163). Two different elements of (1/M)Z and of (1/b)Z
      differ by at least 1/(bM), so r_D = a/b exactly.
  (B) the ratio |D_chi(beta_S)|/(y0 R(h1)(tau0)) lies in (20, 60), so |n| = 1 in Proposition prop:l1:archhalf;
  (C) R(h1)(tau0) > 0 (Lemma lem:l1:nonvan);
  (D) as a consistency check (not used in the proof): the chi-weighted values agree at all embeddings.

Usage: python3 certify_level1.py [d ...] [--prec BITS]     (all eleven at 640 bits: under a minute)
Writes data/level1_certificate.json.
"""
import json, os, sys, time
from fractions import Fraction
import sympy as sp
from flint import acb, arb, fmpq, fmpz, fmpz_poly, fmpq_poly, acb_poly, ctx

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.join(here, '..')
s, ii, k, a, a2 = sp.symbols('s ii k a a2')            # generators: ii^2 = -1, k^3 = 2, a^3 = 3, a2^2 = -2
MINPOLY = {ii: [1, 0, 1], k: [-2, 0, 0, 1], a: [-3, 0, 0, 1], a2: [2, 0, 1]}   # low -> high

# ---------------------------------------------------------------------------------------------------
# The sections. Each entry: P(s), R(s), w0, generators, lam2 (= 4 w0, as an expression in the generators),
# the character discriminant, the sign rule, the table value r_D = a/b, and M (bound for den r_D).
# Data and sign conventions are those of scripts/level1_hesse_sections.py, level1_norm_sections.py and
# hesse41_reconstruct.py; P, R for |D| = 43, 67, 163 are read from data/level1_section_d*.json.
# ---------------------------------------------------------------------------------------------------
def jsonpoly(d):
    js = json.load(open(os.path.join(root, 'data', f'level1_section_d{d}.json')))
    f = lambda cs: sum(sp.Integer(int(c)) * s ** i for i, c in enumerate(cs))
    return f(js['P']), f(js['R'])

T = s ** 2
def EM(E, M): return sp.expand(E.subs(sp.Symbol('t'), T) + s * M.subs(sp.Symbol('t'), T))
t_ = sp.Symbol('t')

def sections():
    S = {}
    # sign(e): +1 or -1 according to the square root of D_chi the embedding picks
    S[7] = dict(P=-sp.Rational(3, 2) - s, R=-sp.Rational(3, 4) - s ** 2, w0=-sp.Rational(15, 4), gens=[],
                sign='lam', disc=-15, r=Fraction(5, 4))
    S[8] = dict(P=-sp.Rational(1, 2) - ii / 2 * s + s ** 2 / 2, R=sp.Integer(1), w0=sp.Integer(5), gens=[ii],
                sign=lambda e: e['ii_sign'] * e['lam_sign'], disc=-20, r=Fraction(5, 3))
    S[11] = dict(P=s * (s ** 2 - 4 * s + 7), R=s ** 2 * (s ** 2 + 3), w0=sp.Integer(-8), gens=[],
                 sign='lam', disc=-8, r=Fraction(16, 3))
    S[12] = dict(P=k / 4 - ii * k ** 2 / 4 * s - s ** 2 / 6 + ii * k / 18 * s ** 3, R=sp.Integer(1),
                 w0=sp.Rational(15, 2) * k, gens=[k, ii], sign=('im', ii * sp.Symbol('lam') / k ** 2), disc=-15,
                 r=Fraction(15, 4))
    S[16] = dict(P=-sp.Rational(147, 8) + 9 * s ** 2 - s ** 4 / 2 + a2 * s * (sp.Rational(49, 4) - sp.Rational(3, 2) * s ** 2),
                 R=sp.Rational(147, 2) - s ** 2, w0=sp.Rational(33, 2), gens=[a2],
                 sign=lambda e: e['a2_sign'] * e['lam_sign'], disc=-132, r=Fraction(11, 4))
    W19 = -24 - s ** 2
    S[19] = dict(P=s * (s ** 2 + 3 * s + 27) * (s ** 2 + 9 * s + 27), R=sp.expand(W19 ** 3 + 51 * W19 ** 2 + 801 * W19 + 3672),
                 w0=sp.Integer(-24), gens=[], sign='lam', disc=-24, r=Fraction(8))
    E27 = -79860 * a * t_ - 3608 * t_ ** 2 - 12 * a ** 2 * t_ ** 3
    M27 = 336743 + 11979 * a ** 2 * t_ + 255 * a * t_ ** 2 + t_ ** 3
    W27 = -40 * a - s ** 2
    S[27] = dict(P=EM(E27, M27), R=sp.expand(W27 ** 4 + 101 * a * W27 ** 3 + 3499 * a ** 2 * W27 ** 2 + 141381 * W27 + 572040 * a),
                 w0=-40 * a, gens=[a], sign=('im', a * sp.Symbol('lam') / 2), disc=-120, r=Fraction(20, 3))
    E28 = sp.Rational(263169, 128) - sp.Rational(14985, 32) * t_ + sp.Rational(139, 8) * t_ ** 2 - t_ ** 3 / 6
    M28 = ii * (sp.Rational(87723, 64) - sp.Rational(1755, 16) * t_ + sp.Rational(9, 4) * t_ ** 2 - t_ ** 3 / 81)
    W28 = sp.Rational(255, 4) - s ** 2
    S[28] = dict(P=EM(E28, M28), R=sp.expand(W28 ** 2 + 156 * W28 + 2439), w0=sp.Rational(255, 4), gens=[ii],
                 sign=lambda e: e['ii_sign'] * e['lam_sign'], disc=-255, r=Fraction(85, 24))
    for d, w0, disc, r in ((43, -240, -15, Fraction(30)), (67, -1320, -1320, Fraction(110, 13)),
                           (163, -160080, -40020, Fraction(3335, 578))):
        P, R = jsonpoly(d)
        S[d] = dict(P=P, R=R, w0=sp.Integer(w0), gens=[], sign='lam', disc=disc, r=r)
    # |D| = 67: the manuscript's Table tab:l1:values prints 220/13, which is D_chi/(sqrt(330) L) as in
    # notes/level1_construction.tex; normalized by sqrt|D_chi| = sqrt(1320) = 2 sqrt(330) it is 110/13, which is
    # also what the table's columns R(h1)/L = 11 sqrt(22110)/871 and c = 5/104 correspond to.
    S[67]['manuscript_table_value'] = '220/13'
    for d in S:
        S[d]['M'] = Fraction(18 * 10 ** 60) if d == 163 else Fraction(26 * 10 ** 19)
        S[d]['x0'] = Fraction(1, 2) if d % 2 else Fraction(0)          # tau0 = x0 + i sqrt(d)/2
    return S

# ---------------------------------------------------------------------------------------------------
# exact checks
# ---------------------------------------------------------------------------------------------------
def reduce_gens(expr, gens):
    expr = sp.expand(expr)
    for g in gens:
        mp_ = sum(c * g ** i for i, c in enumerate(MINPOLY[g]))
        expr = sp.expand(sp.rem(sp.Poly(expr, g), sp.Poly(mp_, g)).as_expr())
    return expr

def hesse_identity(sec):
    P, R, w0, gens = sec['P'], sec['R'], sec['w0'], sec['gens']
    if not gens:                                     # rational data: exact check in FLINT
        def q(e):
            c = sp.Poly(e, s).all_coeffs()[::-1]
            return fmpq_poly([fmpq(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in c])
        Pq, Rq = q(P), q(R)
        Pt = fmpq_poly([c * (-1) ** i for i, c in enumerate(Pq.coeffs())])
        W = fmpq_poly([fmpq(int(sp.Rational(w0).p), int(sp.Rational(w0).q)), 0, -1])
        return Pq ** 3 + Pt ** 3 + W * Rq * Pq * Pt - Rq ** 3 == 0
    Pt = P.subs(s, -s)
    H = P ** 3 + Pt ** 3 + (w0 - s ** 2) * R * P * Pt - R ** 3
    return reduce_gens(H, gens) == 0

# ---------------------------------------------------------------------------------------------------
# ball arithmetic helpers
# ---------------------------------------------------------------------------------------------------
def q2acb(x):
    x = sp.Rational(x)
    return acb(arb(fmpq(int(x.p), int(x.q))))

def to_acb(e, env):
    """Evaluate a sympy expression in the generators to an acb ball."""
    if e.is_Rational:
        return q2acb(e)
    if e.is_Symbol:
        return env[e]
    if e.is_Add:
        out = acb(0)
        for t in e.args: out += to_acb(t, env)
        return out
    if e.is_Mul:
        out = acb(1)
        for t in e.args: out *= to_acb(t, env)
        return out
    if e.is_Pow and e.exp.is_Integer:
        b = to_acb(e.base, env); n = int(e.exp)
        return b ** n if n >= 0 else 1 / b ** (-n)
    raise ValueError(f'cannot evaluate {e}')

def finite(x):
    return x.real.is_finite() and x.imag.is_finite()

def bw(x):
    """Bloch-Wigner D(x) = Im Li2(x) + arg(1-x) log|x| for a ball x avoiding 0, 1, infinity.
    Uses the six-fold symmetry to move to |y| <= 1, Re y <= 1/2, where Li2, arg(1-y) and log|y| are
    evaluated away from their branch cuts. Raises if the ball is too wide or meets 0 or 1."""
    one = acb(1)
    cands = ((x, 1), (one - 1 / x, 1), (1 / (one - x), 1), (1 / x, -1), (one - x, -1), (x / (x - one), -1))
    best = None
    for y, sg in cands:
        if not finite(y):
            continue
        m = y.mid()
        if abs(m).mid() <= arb(1.0001) and m.real.mid() <= arb(0.5001):
            best = (y, sg); break
    if best is None:
        raise ArithmeticError('Bloch-Wigner: no admissible transform (ball too wide?)')
    y, sg = best
    if (abs(y).lower() <= 0) or (one - y).real.lower() <= 0:
        raise ArithmeticError('Bloch-Wigner: ball meets a singular point')
    v = y.polylog(2).imag + (one - y).arg() * abs(y).log()
    if not v.is_finite():
        raise ArithmeticError('Bloch-Wigner: non-finite result')
    return sg * v

def coeffs(poly, gens):
    """Coefficients (low -> high) of poly in s, each reduced modulo the minimal polynomials of the generators."""
    return [reduce_gens(c, gens) for c in sp.Poly(sp.expand(poly), s).all_coeffs()[::-1]]

def strip_zero(c):
    """c: reduced coefficients. Returns (k, rest) with poly = s^k rest and rest(0) != 0 exactly."""
    kz = 0
    while kz < len(c) and c[kz] == 0:
        kz += 1
    return kz, c[kz:]

def isolated_roots(coeffs, env, gens):
    """All roots of sum coeffs[i] s^i, certified isolated. Rational data: exact FLINT isolation;
    otherwise ball-coefficient isolation (acb_poly.roots raises unless every root is isolated)."""
    if len(coeffs) <= 1:
        return []
    if not gens:
        den = sp.ilcm(*[sp.Rational(c).q for c in coeffs])
        fz = fmpz_poly([int(sp.Rational(c) * den) for c in coeffs])
        out = []
        for z, m in fz.complex_roots():
            if m != 1:
                raise ArithmeticError('repeated nonzero root')
            out.append(z)
        return out
    ap = acb_poly([to_acb(c, env) for c in coeffs])
    rr = ap.roots(tol=arb(2) ** (-(ctx.prec - 40)), maxprec=8 * ctx.prec)
    if len(rr) != len(coeffs) - 1:
        raise ArithmeticError('root isolation failed')
    return list(rr)

def embeddings(sec):
    """All embeddings of Q(generators, lambda): dicts with generator values, lambda, sign."""
    gens = sec['gens']
    choices = [[]]
    for g in gens:
        rts = [z for z, m in fmpz_poly(MINPOLY[g]).complex_roots()]
        choices = [c + [(g, z)] for c in choices for z in rts]
    out = []
    for ch in choices:
        env = dict(ch)
        lam2 = to_acb(sp.expand(4 * sec['w0']), env)
        if lam2.imag.is_exact() and lam2.imag == 0 and lam2.real < 0:
            lam = acb(0, (-lam2.real).sqrt())                # avoid the branch cut of sqrt
        else:
            lam = lam2.sqrt()
        if not finite(lam):
            raise ArithmeticError('lambda not finite')
        for ls in (1, -1):
            e = dict(env=env, lam=ls * lam, lam_sign=ls)
            for g, z in ch:                                  # sign of the generator relative to its imaginary part
                if g in (ii, a2):
                    e[f'{g}_sign'] = 1 if z.imag > 0 else -1
            rule = sec['sign']
            if rule == 'lam':
                e['sign'] = ls
            elif callable(rule):
                e['sign'] = rule(e)
            else:
                v = to_acb(rule[1], {**env, sp.Symbol('lam'): ls * lam}).imag
                if not (v > 0 or v < 0):
                    raise ArithmeticError('cannot decide the sign of the embedding')
                e['sign'] = 1 if v > 0 else -1
            out.append(e)
    return out

def D_beta(sec, e):
    """Enclosure of D(beta_S) at the embedding e (Prop. prop:l1:hessebeta, Rem. rem:l1:commonroots)."""
    env, lam, gens = e['env'], e['lam'], sec['gens']
    half = lam / 2
    allP, allR = coeffs(sec['P'], gens), coeffs(sec['R'], gens)
    kP, cP = strip_zero(allP); kR, cR = strip_zero(allR)
    sP = [(acb(0), True)] * kP + [(z, False) for z in isolated_roots(cP, env, gens)]
    sR = [(acb(0), True)] * kR + [(z, False) for z in isolated_roots(cR, env, gens)]
    Pv = lambda x: sum((to_acb(c, env) * x ** i for i, c in enumerate(allP)), acb(0))
    Rv = lambda x: sum((to_acb(c, env) * x ** i for i, c in enumerate(allR)), acb(0))
    pi0 = (Pv(-half) / Rv(-half)) ** 3
    S1 = S2 = S3 = arb(0); n0 = 0
    for si, zi in sP:
        p_den = si + half
        for sj, zj in sP:                                 # (p_i - q_j)/p_i = (s_i + s_j)/(s_i + lam/2)
            if zi and zj: n0 += 1; continue
            S1 += bw((si + sj) / p_den)
        for rk, zk in sR:                                 # (p_i - rho_k)/p_i = (s_i - r_k)/(s_i + lam/2)
            if zi and zk: n0 += 1; continue
            S2 += bw((si - rk) / p_den)
    for sj, zj in sP:
        q_den = half - sj
        for rk, zk in sR:                                 # (q_j - rho_k)/q_j = (-s_j - r_k)/(lam/2 - s_j)
            if zj and zk: n0 += 1; continue
            S3 += bw((-sj - rk) / q_den)
    return bw(pi0) / 3 + 3 * (S1 - S2 + S3), n0

def kronecker(D, n):
    return int(sp.ntheory.residue_ntheory.jacobi_symbol(D % n, n)) if n % 2 else int(sp.kronecker_symbol(D, n))

def L2(D):
    """L(2, chi_D) = f^-2 sum_{a=1}^{f} chi_D(a) zeta(2, a/f), certified."""
    f = abs(D); tot = acb(0)
    for x in range(1, f + 1):
        c = int(sp.kronecker_symbol(D, x))
        if c:
            tot += c * acb(2).zeta(acb(arb(fmpq(x, f))))
    return (tot / f ** 2).real

# ---------------------------------------------------------------------------------------------------
# R(h1)(tau0)
# ---------------------------------------------------------------------------------------------------
def h1_coeffs(N):
    """Exact coefficients h_0..h_N of h1 = E6 / E4^(1/2) (integers)."""
    sig = lambda n, m: sum(dd ** m for dd in range(1, n + 1) if n % dd == 0)
    e4 = [Fraction(1)] + [Fraction(240 * sig(n, 3)) for n in range(1, N + 1)]
    e6 = [Fraction(1)] + [Fraction(-504 * sig(n, 5)) for n in range(1, N + 1)]
    g = [Fraction(1)]                                         # g = E4^(-1/2): n g_n = -sum e_k g_{n-k}(n - k/2)
    for n in range(1, N + 1):
        g.append(-sum(e4[kk] * g[n - kk] * (n - Fraction(kk, 2)) for kk in range(1, n + 1)) / n)
    h = [sum(e6[kk] * g[n - kk] for kk in range(n + 1)) for n in range(N + 1)]
    assert all(x.denominator == 1 for x in h), 'h1 coefficients not integral'
    return [int(x) for x in h]

def majorant_bound(r=Fraction(35, 10000), K=40):
    """Upper bound for F(r) = (1 + 504 sum sigma5(k) r^k)(1 - 240 sum sigma3(k) r^k)^(-1/2), the majorant of
    Lemma lem:l1:nonvan (nonnegative coefficients, so |h_n| <= F(r)/r^n). sigma_m(k) <= k^(m+1) for k > K."""
    sig = lambda n, m: sum(dd ** m for dd in range(1, n + 1) if n % dd == 0)
    ra = arb(fmpq(r.numerator, r.denominator))
    def S(m):
        tot = sum((arb(sig(kk, m)) * ra ** kk for kk in range(1, K + 1)), arb(0))
        # tail sum_{k>K} k^(m+1) r^k <= (K+1)^(m+1) r^(K+1) / (1 - q), q = ((K+2)/(K+1))^(m+1) r
        q = arb(fmpq(K + 2, K + 1)) ** (m + 1) * ra
        tail = arb(K + 1) ** (m + 1) * ra ** (K + 1) / (1 - q)
        return tot + arb(0, tail.upper())
    S3, S5 = S(3), S(5)
    den = 1 - 240 * S3
    assert den > 0
    F = (1 + 504 * S5) / den.sqrt()
    return F, ra

def R_h1(d, x0, N=160):
    """Enclosure of R(h1)(tau0), tau0 = x0 + i sqrt(d)/2, with the tail after N terms bounded rigorously."""
    y = arb(d).sqrt() / 2
    pi = arb.pi()
    h = h1_coeffs(N)
    F, r = majorant_bound()
    tot = pi ** 2 * y ** 2 / 90 - 62 * arb.zeta(arb(3)) / (240 * pi * y)
    xs = arb(fmpq(x0.numerator, x0.denominator))
    ser = arb(0)
    for n in range(1, N + 1):
        ser += arb(h[n]) / n ** 2 * (1 + 1 / (2 * pi * n * y)) * (-2 * pi * n * y).exp() * (2 * pi * n * xs).cos()
    rho = (-2 * pi * y).exp() / r
    assert rho < 1
    tail = F / 120 * (1 + 1 / (2 * pi * (N + 1) * y)) / (N + 1) ** 2 * rho ** (N + 1) / (1 - rho)
    return tot + ser / 120 + arb(0, tail.upper()), y, F

# ---------------------------------------------------------------------------------------------------
def certify(d, sec):
    t0 = time.time()
    res = dict(d=d)
    res['hesse_identity_exact'] = bool(hesse_identity(sec))
    if 'manuscript_table_value' in sec:
        res['manuscript_table_value'] = sec['manuscript_table_value']
    embs = embeddings(sec)
    vals = []
    for e in embs:
        Dv, n0 = D_beta(sec, e)
        vals.append((e['sign'], Dv))
    Dchi = sum((sg * v for sg, v in vals), arb(0)) / len(vals)
    spread = max((abs(sg * v - Dchi).upper() for sg, v in vals), default=arb(0))
    L = L2(sec['disc'])
    rD = abs(Dchi) / (arb(abs(sec['disc'])).sqrt() * L)
    a_b = sec['r']; target = arb(fmpq(a_b.numerator, a_b.denominator))
    sep = arb(1) / (arb(a_b.denominator) * arb(fmpq(sec['M'].numerator, sec['M'].denominator)))
    contains = rD.overlaps(target) and (rD - target).abs_upper() <= 2 * rD.rad()
    rDdiam = 2 * rD.rad()
    res['rD_certified'] = bool(contains and rDdiam < sep.lower())
    Rv, y, F = R_h1(d, sec['x0'])
    ratio = abs(Dchi) / (y * Rv)
    res['ratio_in_(20,60)'] = bool(ratio > 20 and ratio < 60)
    res['R_positive'] = bool(Rv > 0)
    res.update(
        D_chi=Dchi.str(30, radius=True), L2=L.str(30, radius=True), rD=rD.str(30, radius=True),
        rD_target=f'{a_b.numerator}/{a_b.denominator}', rD_radius=rD.rad().str(3), separation_needed=sep.str(3),
        R_h1=Rv.str(30, radius=True), ratio=ratio.str(30, radius=True),
        ratio_minus_40=(ratio - 40).str(3, radius=True), majorant_F=F.str(5, radius=True),
        n_embeddings=len(vals), chi_consistency_spread=spread.str(3), prec_bits=ctx.prec,
        seconds=round(time.time() - t0, 1))
    return res

if __name__ == '__main__':
    args = sys.argv[1:]
    ctx.prec = 640
    if '--prec' in args:
        i = args.index('--prec'); ctx.prec = int(args[i + 1]); args = args[:i] + args[i + 2:]
    secs = sections()
    ds = [int(x) for x in args] or sorted(secs)
    out = {}
    for d in ds:
        r = certify(d, secs[d]); out[str(d)] = r
        ok = r['hesse_identity_exact'] and r['rD_certified'] and r['ratio_in_(20,60)'] and r['R_positive']
        print(f"|D| = {d:3d}: r_D = {r['rD_target']:>9}  radius {r['rD_radius']:>9} < needed {r['separation_needed']:>9}"
              f"   ratio-40 {r['ratio_minus_40']:>18}   {'CERTIFIED' if ok else 'FAILED'}   ({r['seconds']} s)", flush=True)
    fn = os.path.join(root, 'data', 'level1_certificate.json')
    old = json.load(open(fn)) if os.path.exists(fn) else {}
    old.update(out)
    json.dump(old, open(fn, 'w'), indent=1)
    print('wrote', os.path.relpath(fn, root))

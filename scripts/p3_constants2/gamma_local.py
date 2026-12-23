r"""conj:P3: the overall constants of (E_z) from the normalizations of [BLY, (2.53)] read LOCALLY
(sec/cycles.tex, prop:P3gammalocal and the paragraphs around it).

For each of the eight (10,3,9) series with rational W_z, put E = Q(sqrt(-3), sqrt(D_z)), F its real quadratic subfield
(F = Q for 1/54), and for a place v of F above p in {2, 3, q_F}
    N_v = |D_{E_v}/D_{F_v}|_v^{-1/2} * L(1, chi_v) * vol(O_{F,v}),
with D_{E_v}, D_{F_v} the discriminants of the local fields over Q_p, |x|_v = |x|_p^{[F_v:Q_p]}, and vol(O_{F,v}) for the
measure self-dual for psi_p o tr.  (The reading of prop:P3gamma uses the global number D_E/D_F in place of
D_{E_v}/D_{F_v}; the two agree whenever only one place of F lies above p, and differ only at the split prime 3 of the
five class-number-four series.)  The rule is
    n (G(T_n tau_z, u_+) - G(T_n W_2 tau_z, u_+)) = (prod_v N_v / Lambda(0, chi)) * vol_sd(L_hat) * S^cnt_z(n),
where S^cnt is the coefficient sum with local factors counted with vol(L_v) = 1 (the convention of bigcm.py, closed_big.py,
closed54.py; Lemma lem:P3loc23 counts with the self-dual volume vol_sd(L_v) = |6|_p, hence the factor vol_sd(L_hat) = 1/6),
the constant 1 - chi/q_F at q_F included, and with A_z(n) = -(2/3) kappa_z n (G(T_n tau_z,u_+) - G(T_n W_2 tau_z,u_+)).
So gamma_z = -(2/3) kappa_z (prod N_v / Lambda) (1/6) (1 - chi(q_F)/q_F), in the normalization of obs:P3bigE.
The script prints both readings for all eight series and the fitted constants, and then re-checks (E_z) for the five
series against the archimedean values with gamma_z DERIVED (no constant fixed at n = 1).
Usage: python3 gamma_local.py      (writes data/anomalous/p3_constants2/gamma_local.json)
"""
import os, sys, json, runpy, math
from fractions import Fraction as Fr
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..', '..')
OUT = os.path.join(ROOT, 'data', 'anomalous', 'p3_constants2'); os.makedirs(OUT, exist_ok=True)

def vp(x, p):
    x = Fr(x); n, d, v = abs(x.numerator), x.denominator, 0
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v

def absp(x, p): return sp.Rational(p) ** (-vp(x, p))

def fund(D):           # fundamental discriminant of Q(sqrt D)
    s = sp.factorint(abs(D)); m = 1
    for q, e in s.items():
        if e % 2: m *= q
    m = m if D > 0 else -m
    return m if m % 4 == 1 else 4 * m

def kron(d, p): return sp.jacobi_symbol(d % p, p) if p > 2 else (0 if d % 2 == 0 else (1 if d % 8 in (1, 7) else -1))

# (B, D_z) for the (10,3,9) series; kappa = 2 c B z / sqrt(P(z)), c = 9, P = 1 - 40 z + 144 z^2
SER = {'-1/12': (8, -4), '1/100': (16, -8), '1/54': (5, -12), '-1/108': (56, -84), '1/324': (80, -120),
       '-1/2700': (1976, -228), '-1/24300': (22568, -372), '1/39204': (9520, -408)}
FITTED = {'-1/12': Fr(6), '1/100': Fr(-6), '1/54': None, '-1/108': Fr(7), '1/324': Fr(-5), '-1/2700': Fr(19),
          '-1/24300': Fr(31), '1/39204': Fr(-17, 2)}   # -1/12, 1/100: log W_z / (S^odd(1) + S^(2)(1)/2) with bigcm.py sums

def local_data(D1, D2):
    """places of F above 2, 3 and the odd primes ramified in F; for each: (p, [F_v:Q_p], local factors)"""
    DE_over_DF_global = None
    dF = fund(D1 * D2) if D1 != D2 and fund(D1) != fund(D2) else 1
    out = []
    primes = sorted(set([2, 3] + [q for q in sp.factorint(abs(dF)) if q > 3]))
    for p in primes:
        ram_F = dF != 1 and dF % p == 0
        splitF = (not ram_F) and dF != 1 and kron(dF, p) == 1
        places = 1 if (ram_F or dF == 1) else (2 if splitF else 1)
        deg = 2 if (ram_F or (dF != 1 and not splitF)) else 1
        for _ in range(places):
            # E_v = F_v(sqrt(-3)); residue degree / ramification over F_v
            if dF == 1:                    # small CM: F = Q, E = Q(sqrt -3)
                DEv = absp(-3, p) ** -1 if p == 3 else 1; DFv = 1
                chi = 0 if p == 3 else kron(-3, p); qv = p
            elif ram_F:
                DFv = absp(dF, p) ** -1                    # p-part of disc(F_v/Q_p) = p-part of D_F
                if p == 3:                                 # E_v/F_v: unramified (inert or split) when 3 | D_F
                    other = fund(D2) if fund(D1) == -3 else fund(D1)   # E_v = F_v(sqrt(D_z))
                    chi = kron(other // math.gcd(other, 1), 3) if other % 3 else None
                    # F_v = Q_3(sqrt(dF)); E_v = F_v(sqrt(-3)) = F_v(sqrt(-3 dF)) and -3 dF/9 is a 3-adic unit u: chi = (u/3)
                    u = Fr(-3 * dF, 9) if (-3 * dF) % 9 == 0 else None
                    chi = kron(int(u), 3) if u is not None else 1
                else:
                    chi = kron(-3, p)                      # residue field F_p, sqrt(-3) unramified at p >= 2
                DEv = DFv ** 2; qv = p
            elif splitF:
                DFv = 1; DEv = absp(-3, p) ** -1 if p == 3 else 1
                chi = 0 if p == 3 else kron(-3, p); qv = p
            else:
                raise ValueError('inert prime of F among 2, 3, q_F')
            absv = lambda x: sp.Rational(1, x) ** deg  # |x|_v for x = p-power, |p^a|_v = p^{-a deg}
            Dratio = sp.Rational(DEv) / sp.Rational(DFv)
            loc = sp.Rational(1) / sp.sqrt(sp.Rational(1) / Dratio ** deg) if Dratio != 0 else 1   # |D_Ev/D_Fv|_v^{-1/2}
            L = 1 / (1 - sp.Rational(chi, qv)) if chi else sp.Rational(1)
            vol = sp.sqrt(sp.Rational(1, DFv))                # |d_{F_v}|^{1/2}
            out.append(dict(p=p, deg=deg, chi=chi, DEv=DEv, DFv=DFv, disc=sp.nsimplify(loc), L=L, vol=vol))
    return dF, out

res = {}
for z, (B, Dz) in SER.items():
    zz = sp.Rational(z); P = 1 - 40 * zz + 144 * zz ** 2
    kappa = sp.nsimplify(2 * 9 * B * zz / sp.sqrt(P))
    dF, places = local_data(-3, Dz)
    DE_DF = 3 * abs(fund(Dz)) if dF != 1 else 3
    Lam = sp.Rational(1, 3) * (sp.Rational(2 * sp.ntheory.residue_ntheory.legendre_symbol(1, 3), 1) if False else 1)
    h = {-4: 1, -8: 1, -12: 1, -84: 4, -120: 4, -228: 4, -372: 4, -408: 4}[Dz]
    w = {-4: 4, -8: 2}.get(Dz, 2)
    Lam = sp.Rational(1, 3) if dF == 1 else sp.Rational(1, 3) * sp.Rational(2 * h, w)
    prodN_local = sp.Integer(1); prodN_literal = sp.Integer(1); qfac = sp.Integer(1); rows = []
    for pl in places:
        Nloc = pl['disc'] * pl['L'] * pl['vol']
        lit = sp.sqrt(sp.Rational(1, 1) / absp(DE_DF, pl['p']) ** pl['deg']) * pl['L'] * pl['vol']
        prodN_local *= Nloc; prodN_literal *= lit
        if pl['p'] > 3: qfac = 1 - sp.Rational(pl['chi'], pl['p'])
        rows.append({k: str(v) for k, v in pl.items()} | {'N_local': str(sp.nsimplify(Nloc)), 'N_literal': str(sp.nsimplify(lit))})
    volL = sp.Rational(1, 6)
    if dF == 1:
        # small CM 1/54: the lattices N_{+-} of lem:P3smallloc have [N^#:N] = 48; constant multiplies S_+^odd - S_-^odd
        volL = 1 / sp.sqrt(48)
    const_local = sp.nsimplify(prodN_local / Lam * volL * qfac)
    const_literal = sp.nsimplify(prodN_literal / Lam * volL * qfac)
    gam_local = sp.nsimplify(-sp.Rational(2, 3) * kappa * const_local)
    gam_literal = sp.nsimplify(-sp.Rational(2, 3) * kappa * const_literal)
    res[z] = dict(kappa=str(kappa), d_F=dF, Lambda=str(Lam), places=rows, const_local=str(const_local),
                  const_literal=str(const_literal), gamma_local=str(gam_local), gamma_literal=str(gam_literal),
                  gamma_fitted=str(FITTED[z]) if FITTED[z] is not None else ('-1 (overall factor of S_+ - S_-)'),
                  closed_form=str(sp.nsimplify(-kappa * sp.sqrt(dF) / 3)) if dF not in (1, 3, 6) else None)
    print(z, 'kappa', kappa, '| gamma local', gam_local, '| literal', gam_literal, '| fitted', res[z]['gamma_fitted'])

# re-check (E_z) for the five with the derived gamma (nothing fixed at n = 1)
from mpmath import mp, mpf, log
mp.dps = 50
CB = runpy.run_path(os.path.join(ROOT, 'scripts', 'p3_threeD', 'closed_big.py'), run_name='lib')
D3 = os.path.join(ROOT, 'data', 'anomalous', 'p3_threeD')
check = {}
for z in ['-1/108', '1/324', '-1/2700', '-1/24300', '1/39204']:
    gam = Fr(str(res[z]['gamma_local']))
    C = CB['Closed'](z); f = z.replace('/', '_'); worst = 99; ns = []
    for line in open(os.path.join(D3, f'arch_{f}.jsonl')):
        if not line.startswith('{'): continue
        dd = json.loads(line); n = dd['n']; A = mpf(dd['A']); S = C.S(n)
        val = sum(mpf((gam * (v / 2 if l == 2 else v)).numerator) / (gam * (v / 2 if l == 2 else v)).denominator * log(l) for l, v in S.items())
        dif = abs(A - val); dg = 99 if dif == 0 else int(-math.log10(float(dif))); worst = min(worst, dg); ns.append(n)
        if n == 1: n1 = {str(l): str(gam * (v / 2 if l == 2 else v)) for l, v in S.items()}
    check[z] = dict(gamma=str(gam), n_tested=len(ns), min_digits=worst, n1_prediction=n1)
    print(z, check[z])
json.dump({'constants': res, 'recheck': check}, open(os.path.join(OUT, 'gamma_local.json'), 'w'), indent=1, default=str)

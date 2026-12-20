"""High-precision p-adic test of (G1_z) for the family series of L8 and (17,6,72), in particular the ten series with
W_z in a real quadratic field (Corollary cor:G1ztwistfam), with the rational series of these families as control.

Same method as scripts/g1z_padic_check.py (Observation obs:G1zhigh), with the family data of Lemma lem:famgeom:
t = sgn q prod_d (q^d; q^d)^{e_d}, x = t(1-at+ct^2)/(1-ct^2)^2, F = (1-ct^2) f0^2 with f0^2 = theta_q t/(t(1-at+ct^2)),
g = 2 F theta_q x, s^2 = P(x) = 1 - 4ax + 16cx^2, chi = chi_fam(p) (chi_{-4} for L8, chi_{-3} for (17,6,72)).
theta h / s, theta h = sum (g_n - chi p g_{n/p}) n^-2 q^n, is a function of x on the ordinary locus (Theorem thm:G3fam(a),(b));
its Katz expansion mod p^K in x is evaluated at x = z, and kappa L(tau_z) = p/(p - eta_p) C_K, eta_p = chi (P(z)/p)
(Proposition prop:fident), is compared mod p^(K+1) with
  rational W_z:  log_p W_z = sum e_l log_p l         (data/anomalous/fit_cm.json, validated series)
  quadratic W_z: b_p(W_z) = sum_j c_j b_p(alpha_j)   (data/anomalous/fit_quadsub_all.json; log_p a = a_p + b_p sqrt m).
The quadratic prediction tests y_p = 0 of Corollary cor:G1ztwistfam to order K (as v_p b_p(u_m) >= 1).

Requires python-flint.  Usage: python3 families_g1z_padic_check.py FAM K PMIN PMAX
  FAM in {L8, 17_6_72}  -> data/anomalous/families/g1z_twisted/padic_{FAM}_K{K}.json (merged with earlier runs)
"""
import sys, os, json, time, importlib.util
from fractions import Fraction as Fr
import flint

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('g1zp', os.path.join(HERE, 'g1z_padic_check.py'))
G = importlib.util.module_from_spec(spec); spec.loader.exec_module(G)
OUT = os.path.join(HERE, '..', 'data', 'anomalous', 'families', 'g1z_twisted')
FAMS = {'L8': dict(name='L8', abc=(12, 4, 32), eta={1: 4, 2: -10, 4: 2, 8: 4}, sgn=1, chi=lambda p: 1 if p % 4 == 1 else -1),
        '17_6_72': dict(name='(17,6,72)', abc=(17, 6, 72), eta={1: -5, 2: 1, 3: -1, 6: 5}, sgn=-1, chi=lambda p: 1 if p % 3 == 1 else -1)}


def series_list(fam):
    out = []
    for e in json.load(open(os.path.join(HERE, '..', 'data', 'anomalous', 'fit_cm.json'))):
        if e['fam'].split()[0] != fam['name']: continue
        st = e['status'].split('/')
        if st[0] == st[1] and all(k.startswith('q') for k in e['coef']):
            out.append((e['z'], e['B'], 'rational', {int(k[1:]): Fr(v) for k, v in e['coef'].items()}))
    for e in json.load(open(os.path.join(HERE, '..', 'data', 'anomalous', 'fit_quadsub_all.json'))):
        if e['fam'].split()[0] != fam['name']: continue
        terms = []
        for k, c in e['terms'].items():
            m = int(k.split('[')[1].split(']')[0]); poly = k.split('=')[1]
            # poly is linear in x = sqrt(m): parse a*x + b with rational a, b
            import re
            s = poly.replace(' ', '').replace('-', '+-')
            a = b = Fr(0)
            for tok in [t for t in s.split('+') if t]:
                if 'x' in tok:
                    co = tok.replace('*x', '').replace('x', '')
                    a += Fr(co if co not in ('', '-') else co + '1')
                else: b += Fr(tok)
            w = (a.denominator * b.denominator) // __import__('math').gcd(a.denominator, b.denominator)
            terms.append((int(b * w), int(a * w), w, Fr(c)))
        out.append((e['z'], e['B'], 'quadratic', (m, terms)))
    return out


def family(R, fam):
    a, b, c = fam['abc']
    P1 = R.P(G.pent(R.N)); prod = R.P([1])
    for d, e in fam['eta'].items(): prod = R.mul(prod, R.pw(R.infl(P1, d), e))
    t = fam['sgn'] * R.mul(R.X, prod)
    one = R.P([1]); u = one - c * R.mul(t, t); cub = one - a * t + c * R.mul(t, t)
    # theta_q t and t*cub both start with q: divide them after removing that factor
    f02 = R.mul(R.ctx([int(v) for v in R.theta(t).coeffs()[1:]]), R.inv(R.ctx([int(v) for v in R.mul(t, cub).coeffs()[1:]])))
    x = R.mul(R.mul(t, cub), R.inv(R.mul(u, u)))
    F = R.mul(u, f02)
    return x, F, 2 * R.mul(F, R.theta(x))


def katz(p, K, fam):
    a, b, c = fam['abc']; pK = p ** K
    M = 1 if K == 1 else ((p + 3) // 2) * p ** (K - 2)
    N = M * (p - 1) // 2 + p + 80
    smax = 0
    while p ** (smax + 1) < N: smax += 1
    m = K + 2 * smax
    R = G.Ring(p ** m, N); x, F, g = family(R, fam)
    qx = G.revert(R, x); chi = fam['chi'](p)
    gc = [int(v) for v in g.coeffs()] + [0] * N
    coef = [0] * N; excess = None
    for n in range(1, N):
        s, mm = 0, n
        while mm % p == 0: mm //= p; s += 1
        num = (gc[n] - (chi * p * gc[n // p] if s else 0)) % p ** m
        if s:
            v = G.vp(num, p) if num else m
            if v < m: excess = v - 3 * s if excess is None else min(excess, v - 3 * s)
            assert v >= 2 * s, ('theta h not integral', p, n)
            num //= p ** (2 * s)
        coef[n] = num * pow(mm * mm, -1, pK) % pK
    RK = G.Ring(pK, N)
    qxK = RK.P([int(v) for v in qx.coeffs()])
    Ax = RK.comp(RK.P(coef), qxK)
    Fx = RK.comp(RK.P([int(v) for v in F.coeffs()]), qxK)
    Rx = RK.mul(Ax, RK.P([1, -4 * a, 16 * c]).inverse_sqrt_trunc(N))
    H = RK.P([int(v) % p for v in Fx.coeffs()[:p]])
    cs = [int(v) % pK for v in Rx.mul_low(H.pow_trunc(M, N), N).coeffs()] + [0] * N
    assert not any(cs[N - 60:N]), ('Katz expansion not yet polynomial; increase M', p, K)
    deg = max(i for i in range(N) if cs[i])
    return cs[:deg + 1], [int(v) for v in H.coeffs()], M, dict(N=N, deg=deg, M=M, prec_exp=m, als_excess=excess)


def test_prime(p, K, fam, SER):
    a, b, c = fam['abc']; pK = p ** K; Q, H, M, info = katz(p, K, fam); res = {}
    chi = fam['chi'](p)
    for z, B, kind, W in SER:
        zf = Fr(z); Pz = 1 - 4 * a * zf + 16 * c * zf * zf
        if kind == 'rational':
            if any(G.vp(v, p) != 0 for v in (zf, B, Pz)) or p in W: res[z] = 'excluded'; continue
        else:
            m, terms = W
            if any(G.vp(v, p) != 0 for v in (zf, B, Pz, m)) or any(G.vp(w, p) or G.vp(u * u - m * v * v, p) for u, v, w, _ in terms): res[z] = 'excluded'; continue
        zm = G.modp(zf, pK)
        Hz = sum(co * pow(zm, i, pK) for i, co in enumerate(H)) % pK
        if Hz % p == 0: res[z] = 'supersingular'; continue
        Qz = sum(co * pow(zm, i, pK) for i, co in enumerate(Q)) % pK
        CK = G.modp(2 * c * B * zf, pK) * Qz * pow(Hz, -M, pK) % pK
        eta = chi * G.legendre(Pz, p)
        lam_p = CK * pow(p - eta, -1, pK) % pK
        if kind == 'rational': pred = sum(e * G.logp(l, p, K + 2) for l, e in W.items())
        else: pred = sum(cc * G.qlog(u, v, w, m, p, K + 2)[1] for u, v, w, cc in terms)
        if G.vp(pred, p) < 1: res[z] = dict(kind=kind, note='prediction not divisible by p'); continue
        pred_p = G.modp(pred / p, pK)
        d = 0
        while d < K and (lam_p - pred_p) % p ** (d + 1) == 0: d += 1
        res[z] = dict(kind=kind, eta=eta, kappaL_over_p=lam_p, pred_over_p=pred_p, agree_mod_p_pow=d + 1)
    return res, info


if __name__ == '__main__':
    fk, K, lo, hi = sys.argv[1], *map(int, sys.argv[2:5])
    fam = FAMS[fk]; SER = series_list(fam)
    os.makedirs(OUT, exist_ok=True); fn = os.path.join(OUT, f'padic_{fk}_K{K}.json')
    data = json.load(open(fn)) if os.path.exists(fn) else {}
    for p in G.primes(lo, hi):
        t = time.time(); res, info = test_prime(p, K, fam, SER); info['sec'] = round(time.time() - t, 1)
        data[str(p)] = dict(info=info, series=res)
        bad = {z: r for z, r in res.items() if isinstance(r, dict) and r.get('agree_mod_p_pow', K + 1) < K + 1}
        print(p, K, 'tested', sum(isinstance(r, dict) and 'agree_mod_p_pow' in r for r in res.values()), 'BAD' if bad else 'ok', bad, flush=True)
        json.dump(data, open(fn, 'w'), indent=0, sort_keys=True)

"""The Leg32/Leg54 p^2 law at primes inert in K_z (tau_z supersingular), via Dwork's Frobenius x -> x^p.

This is the Leg32/Leg54 analogue of scripts/g3_sp_dwork.py (the (10,3,9) inert-prime section, thm:SpDwork).
C-family operator (a,b,c) = (32,12,256) (Leg32) or (54,21,729) (Leg54); a^2 = 4c, so P(x) = (1 - lam x)^2 with
lam = 2a = 64, 108.  chi = chi_{D_u}(p) with D_u = -16 (Leg32), -12 (Leg54); lambda_eig = chi p^2.
Phi(x) is Dwork's Frobenius matrix on (y, theta y, theta^2 y) (h1_frobenius.frob), y_an = 2 sum s_n x^n the solution of
D y = 2x analytic at 0 with s_0 = 0, s_1 = 1, and
        w(x) := lambda_eig vec y_an(x) - Phi(x) vec y_an(x^p).
For each prime p this checks, exactly over Q:
 (W)  w == 0 (mod p^2) and w/p^2 - chi vec(2 s_p) == vec(H(x) rho(x^p)) (mod p) with rho in F_p[[y]] (the shape of
      prop:Wover(c)); also the explicit form rho = chi gamma_p (H(y) - 1) of obs:W, and that -lambda fails.
      Phi mod p^3 and w mod p^3 are polynomials (degree reported); Phi == vec H (1,0,0) (mod p).
For each of the twelve Leg series (z, A, B, D_z) and each such p, split or inert in K_z:
 (T)  ell(v) := 2cz (A v_0 + B v_1) satisfies ell Phi(z) M == nu p ell (mod p^2), M the transport z -> z^p;
      predicted nu = chi_{D_z}(p) (s = 1 - lam x is rational, so there is no chi_{P(z)} factor);
 (S)  L^D := c/(lambda_eig - nu p), c = ell(Phi(z) vec Y0(z^p) + w(z)), satisfies L^D == -eta_p p T_s (mod p^2),
      eta_p = chi_m(p), m = D_u D_z, T_s = 4cz sum_{k<p} (A+Bk) s_k z^k;
 (X)  -eps_p eta_p L^D / p == the p^2 coefficient of S_p = sum_{n<p} (A+Bn) v_n z^n (computed directly mod p^3),
      eps_p = u_{p-1} mod p, u_n = v_n / C(2n,n) (checked = chi_{D_u}(p)); this uses no finite-sum identity and no Hypothesis (T);
 (F)  the same coefficient against the fitted p^2 law of fit_p2.json / fit_quadsub_all.json (leg_goodside_classical.rp).
Usage: python3 scripts/leg_sp_dwork.py [PMAX]   -> data/anomalous/outside/leg_sp_dwork.json
"""
import sys, os, json, time
from fractions import Fraction as Fr
from math import comb, factorial
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H
import re


class G:
    """sympy-free copies of the pieces of leg_goodside_classical.py used here"""
    SER = {53: ('L32', Fr(-1, 192), 1, 4, -3), 54: ('L32', Fr(1, 576), 1, 8, -4), 55: ('L32', Fr(-1, 4032), 1, 8, -7),
           56: ('L54', Fr(-1, 108), 1, 3, -24), 57: ('L54', Fr(1, 300), 1, 32, -3), 58: ('L54', Fr(-1, 1350), 13, 81, -3),
           59: ('L54', Fr(1, 1836), 11, 96, -51), 60: ('L54', Fr(-1, 3267), 2, 15, -15), 61: ('L54', Fr(1, 8748), 17, 160, -3),
           62: ('L54', Fr(1, 110700), 527, 6144, -123), 63: ('L54', Fr(1, 326700), 1427, 18144, -3),
           64: ('L54', Fr(1, 27000108), 87659, 1500000, -267)}

    @staticmethod
    def fq(l, p): return ((pow(l, p - 1, p * p) - 1) // p) % p

    @staticmethod
    def qlog(m, gpoly, p):
        """b with g^{p^2-1} = 1 + p(a + b sqrt m) mod p^2, g = u + v sqrt m; None if g is not a unit at p"""
        u, v = gpoly; M = p * p
        if Fr(u).denominator % p == 0 or Fr(v).denominator % p == 0: return None
        U = Fr(u).numerator * pow(Fr(u).denominator, -1, M) % M; V = Fr(v).numerator * pow(Fr(v).denominator, -1, M) % M
        def mul(s, t): return ((s[0] * t[0] + m * s[1] * t[1]) % M, (s[0] * t[1] + s[1] * t[0]) % M)
        res, base, ex = (1, 0), (U, V), p * p - 1
        while ex:
            if ex & 1: res = mul(res, base)
            base = mul(base, base); ex >>= 1
        if (res[0] - 1) % p or res[1] % p: return None
        return (res[1] // p) % p

    @staticmethod
    def parse_unit(name):
        """'unit[3]=x + 2', 'sunit[17]=1/2*x - 3/2', 'unit[89]=-53*x + 500' -> (m, (u, v))"""
        m = int(name[name.index('[') + 1:name.index(']')]); e = name.split('=')[1].replace(' ', '')
        mt = re.fullmatch(r'([+-]?[0-9/]*)\*?x([+-][0-9/]+)?', e)
        cx = mt.group(1); cx = Fr(cx + '1' if cx in ('', '+', '-') else cx)
        return m, (Fr(mt.group(2)) if mt.group(2) else Fr(0), cx)

    @staticmethod
    def fits():
        out = {}
        for e_ in json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p2.json'))):
            st = e_['status'].split('/')
            if 53 <= e_['i'] <= 64 and st[0] == st[1] and all(k[0] == 'q' for k in e_['coef']):
                out[e_['i']] = {k: Fr(v) for k, v in e_['coef'].items()}
        for e_ in json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_quadsub_all.json'))):
            if 53 <= e_['i'] <= 64 and e_['i'] not in out:
                out[e_['i']] = {k: Fr(v) for k, v in e_['terms'].items()}
        return out

    @staticmethod
    def rp(coef, p):
        tot = 0
        for k, v in coef.items():
            if k[0] == 'q': val = G.fq(int(k[1:]), p)
            else:
                m, gp = G.parse_unit(k); val = G.qlog(m, gp, p)
            if val is None or Fr(v).denominator % p == 0: return None
            tot += md(v, p) * val
        return tot % p

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
FAMS = {'L32': (32, 12, 256, 64, -4), 'L54': (54, 21, 729, 108, -3)}   # a, b, c, lam, D_u (mod squares)


def kron(d, p):
    d %= p
    if d == 0: return 0
    return 1 if pow(d, (p - 1) // 2, p) == 1 else -1


def core(n):
    n = int(n); s = -1 if n < 0 else 1; n = abs(n); r = 1; q = 2
    while q * q <= n:
        while n % (q * q) == 0: n //= q * q
        if n % q == 0: r *= q; n //= q
        q += 1
    return s * r * n


def primes(lo, hi):
    return [q for q in range(lo, hi) if q > 1 and all(q % d for d in range(2, int(q ** .5) + 1))]


def md(x, mod):
    x = Fr(x); return x.numerator * pow(x.denominator, -1, mod) % mod


def svec(a, b, c, M):
    s = [Fr(0), Fr(1)]
    for n in range(2, M):
        m = n - 1
        s.append((2 * (2 * n - 1) * (a * m * m + a * m + b) * s[n - 1] - 4 * c * m * (4 * m * m - 1) * s[n - 2]) / Fr(n ** 3))
    return s


def vvec(a, b, c, M):
    v = [Fr(1), Fr(2 * b)]
    for n in range(2, M):
        m = n - 1
        v.append((2 * (2 * n - 1) * (a * m * m + a * m + b) * v[n - 1] - 4 * c * m * (4 * m * m - 1) * v[n - 2]) / Fr(n ** 3))
    return v


def th(S): return [n * S[n] for n in range(len(S))]


def sub_p(S, p, M):
    out = [Fr(0)] * M
    for n in range(0, (M - 1) // p + 1): out[n * p] = S[n]
    return out


def wser(Phi, a, b, c, p, M, lam):
    y = [2 * x for x in svec(a, b, c, M)]; yv = [y, th(y), th(th(y))]; yp = [sub_p(v, p, M) for v in yv]
    w = []
    for i in range(3):
        acc = [lam * yv[i][n] for n in range(M)]
        for j in range(3):
            pr = H.series_mul(Phi[i][j], yp[j], M); acc = [acc[n] - pr[n] for n in range(M)]
        w.append(acc)
    return w


def poly_mod(S, p, K):
    last = max([n for n in range(len(S)) if H.vp(S[n], p) < K] + [-1])
    if last >= len(S) - p: raise ValueError('series not polynomial mod p^%d within range' % K)
    if any(H.vp(S[n], p) < 0 for n in range(last + 1)): raise ValueError('non-integral coefficient')
    return S[:last + 1]


def ev(poly, z, mod):
    zz = md(z, mod); r = 0
    for co in reversed(poly): r = (r * zz + md(co, mod)) % mod
    return r


def transport(a, b, c, z, t0, e, V0, K=30):
    """Solve theta V = A(x) V + e (0,0,2x/P) along x = z + t with V(z) = V0; return V(z + t0) (exact partial sum)."""
    V = [[Fr(V0[i])] for i in range(3)]
    Pc = [1 - 4 * a * z + 16 * c * z * z, -4 * a + 32 * c * z, Fr(16 * c)]
    invx = [1 / z]; invP = [1 / Pc[0]]
    for n in range(1, K + 1):
        invx.append(-invx[n - 1] / z)
        invP.append(-(Pc[1] * invP[n - 1] + (Pc[2] * invP[n - 2] if n >= 2 else 0)) / Pc[0])
    def inx(poly):
        out = [Fr(0)] * 3
        for k, co in enumerate(poly):
            for j in range(k + 1): out[j] += co * comb(k, j) * z ** (k - j)
        return out
    L2, L1, L0 = inx([0, -6 * a, 48 * c]), inx([0, -2 * (a + 2 * b), 44 * c]), inx([0, -2 * b, 12 * c])
    twox = [2 * z, Fr(2)]
    cv = lambda X, Y, n: sum(X[i] * Y[n - i] for i in range(n + 1) if i < len(X) and n - i < len(Y))
    for n in range(K):
        num = [e * (twox[m] if m < 2 else 0) - cv(L0, V[0], m) - cv(L1, V[1], m) - cv(L2, V[2], m) for m in range(n + 1)]
        th3 = [cv(num, invP, m) for m in range(n + 1)]
        rhs = [V[1], V[2], th3]
        for i in range(3): V[i].append(cv(rhs[i], invx, n) / (n + 1))
    return [sum(V[i][n] * t0 ** n for n in range(K + 1)) for i in range(3)]


def run(fam, p, fits):
    a, b, c, lam, Du = FAMS[fam]
    t = time.time()
    chi = kron(Du, p); lame = chi * p * p
    M = p * (p + 1) // 2 + 3 * p
    Phi, _, F = H.frob(a, b, c, p, M)
    rec = {'fam': fam, 'p': p, 'chi': chi}
    w = wser(Phi, a, b, c, p, M, lame); wneg = wser(Phi, a, b, c, p, 2 * p + 2, -lame)
    s = svec(a, b, c, p)
    Hp = [F[0][k] if k < p else Fr(0) for k in range(M)]
    rec['w_div_p2'] = all(H.vp(w[i][n], p) >= 2 for i in range(3) for n in range(M))
    rec['minus_lambda_fails'] = min(H.vp(x, p) for x in wneg[0]) < 2
    # obs:W shape: w/p^2 == chi vec(2 s_p) + gamma vec(H(x)H(x^p) - H(x)) mod p
    R = [u - v for u, v in zip(H.series_mul(Hp, sub_p(Hp, p, M), M), Hp)]
    S2 = [2 * s[k] if k < p else Fr(0) for k in range(M)]
    vS, vR = [S2, th(S2), th(th(S2))], [R, th(R), th(th(R))]
    gam = None
    for n in range(p, M):
        q = md(vR[0][n], p)
        if q: gam = md(w[0][n] / p ** 2 - chi * vS[0][n], p) * pow(q, -1, p) % p; break
    rec['gamma'] = gam
    rec['W_ok'] = gam is not None and all(H.vp(w[i][n] - p * p * (chi * vS[i][n] + gam * vR[i][n]), p) >= 3
                                         for i in range(3) for n in range(M))
    vH = [Hp, th(Hp), th(th(Hp))]
    rec['Phi_mod_p_ok'] = all(H.vp(Phi[i][0][n] - vH[i][n], p) >= 1 and H.vp(Phi[i][1][n], p) >= 1
                              and H.vp(Phi[i][2][n], p) >= 1 for i in range(3) for n in range(M))
    Php = [[poly_mod(Phi[i][j], p, 3) for j in range(3)] for i in range(3)]
    rec['deg_Phi_mod_p3'] = max(len(Php[i][j]) - 1 for i in range(3) for j in range(3))
    wp = [poly_mod(w[i], p, 3) for i in range(3)]
    rec['deg_w_mod_p3'] = max(len(x) - 1 for x in wp)
    P2, P3 = p * p, p ** 3
    v = vvec(a, b, c, p)
    rows = []
    for i, (f, z, A, B, Dz) in G.SER.items():
        if f != fam: continue
        bad = [z.numerator, z.denominator, (1 - lam * z).numerator, (1 - lam * z).denominator, A, B, Dz, 6, lam]
        if any(Fr(x).numerator % p == 0 for x in bad): continue
        # the points of Z_z (roots of den(z) t(1-t) + K num(z) (1-2t)^2) distinct mod p: discriminant of that quadratic
        K = lam // 4
        qa, qb, qc = -z.denominator + 4 * K * z.numerator, z.denominator - 4 * K * z.numerator, K * z.numerator
        if (qb * qb - 4 * qa * qc) % p == 0 or qa % p == 0: continue
        zp = Fr(pow(md(z, p ** 6), p, p ** 6)); t0 = zp - z
        Phz = [[ev(Php[ii][j], z, P3) for j in range(3)] for ii in range(3)]
        wz = [ev(wp[ii], z, P3) for ii in range(3)]
        Y0 = [md(x, P3) for x in transport(a, b, c, z, t0, 1, [0, 0, 0])]
        FY = [(sum(Phz[ii][j] * Y0[j] for j in range(3)) + wz[ii]) % P3 for ii in range(3)]
        k0 = md(2 * c * z, P3)
        ell = lambda V: k0 * (A * V[0] + B * V[1]) % P3
        cc = ell(FY)
        Mt = [transport(a, b, c, z, t0, 0, [1 if ii == k else 0 for ii in range(3)]) for k in range(3)]
        Mt = [[md(Mt[k][ii], P3) for k in range(3)] for ii in range(3)]
        PM = [[sum(Phz[ii][j] * Mt[j][k] for j in range(3)) % P3 for k in range(3)] for ii in range(3)]
        lPM = [ell([PM[0][k], PM[1][k], 0]) for k in range(3)]
        lb = [ell([int(k == 0), int(k == 1), 0]) for k in range(3)]
        nus = [nu for nu in (1, -1) if all((lPM[k] - nu * p * lb[k]) % P2 == 0 for k in range(3))]
        inert = kron(Dz, p) == -1
        eta = kron(core(Du * Dz), p); nu_pred = kron(Dz, p)
        zz = md(z, p)
        Ts = 4 * c * zz * sum((A + B * k) * md(s[k], p) * pow(zz, k, p) for k in range(p)) % p
        # p^2 coefficient of S_p directly
        Sp = sum((A + B * n) * v[n] * Fr(z) ** n for n in range(p))
        Spm = md(Sp, P3); chiD = kron(Dz, p)
        assert (Spm - A * chiD * p) % P2 == 0, ('S_p mod p^2', fam, z, p)
        X2 = ((Spm - A * chiD * p) % P3) // P2 % p
        epsp = md(v[p - 1] / comb(2 * (p - 1), p - 1), p); epsp = 1 if epsp == 1 else (-1 if epsp == p - 1 else epsp)
        row = {'i': i, 'z': str(z), 'type': 'inert' if inert else 'split', 'eta': eta, 'eps': epsp,
               'eps_is_chi': epsp == chi, 'nu': nus, 'nu_pred': nu_pred, 'T_ok': nus == [nu_pred]}
        if len(nus) == 1:
            LD = Fr(cc) / (lame - nus[0] * p)
            LDm = md(LD, P2) if H.vp(LD, p) >= 0 else None
            row['LD_mod_p2'] = LDm
            row['Sp_ok'] = LDm == (-eta * p * Ts) % P2
            row['X_ok'] = LDm is not None and LDm % p == 0 and (-epsp * eta * (LDm // p)) % p == X2
            row['HypT_ok'] = (epsp * Ts) % p == X2
            r = G.rp(fits[i], p) if i in fits else None
            if r is not None: row['fit_ok'] = (chiD * r) % p == X2
        rows.append(row)
    rec['series'] = rows; rec['sec'] = round(time.time() - t, 1)
    return rec


def hasse_check(pmax):
    """lem:legss: at every inert pair (z, p), z is a zero of exact order 2 of H = sum_{k<p} v_k x^k, and S_p == 0 (mod p)."""
    tot = ok = sp_nonzero = 0
    for p in primes(7, pmax):
        for i, (f, z, A, B, Dz) in G.SER.items():
            a, b, c, lam, Du = FAMS[f]
            bad = [z.numerator, z.denominator, (1 - lam * z).numerator, (1 - lam * z).denominator, A, B, Dz, 6, lam]
            if any(Fr(x).numerator % p == 0 for x in bad) or kron(Dz, p) != -1: continue
            K = lam // 4
            qa, qb, qc = -z.denominator + 4 * K * z.numerator, z.denominator - 4 * K * z.numerator, K * z.numerator
            if (qb * qb - 4 * qa * qc) % p == 0 or qa % p == 0: continue
            v = vvec(a, b, c, p); s = svec(a, b, c, p); zz = md(z, p)
            Hd = [sum(k ** j * md(v[k], p) * pow(zz, k, p) for k in range(p)) % p for j in range(3)]
            tot += 1; ok += Hd[0] == 0 and Hd[1] == 0 and Hd[2] != 0
            sp_nonzero += sum(md(s[k], p) * pow(zz, k, p) for k in range(p)) % p != 0
    return {'pmax': pmax, 'inert_pairs': tot, 'double_zero': ok, 's_p(z)_nonzero': sp_nonzero,
            'clausen_to_t10': clausen_check(10), 'hasse_identity_p13_to_t39': hasse_identity(13)}


def _poch(al, n):
    r = Fr(1)
    for i in range(n): r *= al + i
    return r


def clausen_check(N):
    """F(x(t)) = (1-2t) f_0(t)^2 as power series to t^N, x(t) = -t(1-t)/(K(1-2t)^2), f_0 = 2F1(a,1-a;1;t)"""
    out = {}
    for fam, (a, b, c, lam, Du) in FAMS.items():
        al = Fr(1, 2) if fam == 'L32' else Fr(1, 3); K = lam // 4
        mul = lambda A, B: [sum(A[i] * B[n - i] for i in range(n + 1)) for n in range(N)]
        f0 = [_poch(al, n) * _poch(1 - al, n) / Fr(factorial(n) ** 2) for n in range(N)]
        rhs = mul([Fr(1), Fr(-2)] + [Fr(0)] * (N - 2), mul(f0, f0))
        xt = mul([Fr(0), Fr(-1, K), Fr(1, K)] + [Fr(0)] * (N - 3), [Fr((n + 1) * 2 ** n) for n in range(N)])
        v = vvec(a, b, c, N); lhs = [Fr(0)] * N; pw = [Fr(1)] + [Fr(0)] * (N - 1)
        for n in range(N):
            lhs = [lhs[i] + v[n] * pw[i] for i in range(N)]; pw = mul(pw, xt)
        out[fam] = lhs == rhs
    return out


def hasse_identity(p):
    """H(x(t)) == (1-2t)^{1-p} h(t)^2 (mod p) as power series to t^{3p}, h = sum_{n<p} (a)_n (1-a)_n / n!^2 t^n"""
    out = {}; M = 3 * p
    mulp = lambda A, B: [sum(A[i] * B[n - i] for i in range(n + 1)) % p for n in range(M)]
    for fam, (a, b, c, lam, Du) in FAMS.items():
        al = Fr(1, 2) if fam == 'L32' else Fr(1, 3); K = lam // 4
        h = [md(_poch(al, n) * _poch(1 - al, n) / Fr(factorial(n) ** 2), p) for n in range(p)] + [0] * (M - p)
        v = vvec(a, b, c, p); Hc = [md(v[k], p) for k in range(p)]; Ki = pow(K, -1, p)
        xt = mulp([0, (-Ki) % p, Ki] + [0] * (M - 3), [(n + 1) * pow(2, n, p) % p for n in range(M)])
        Hx = [0] * M; pw = [1] + [0] * (M - 1)
        for k in range(p):
            Hx = [(Hx[i] + Hc[k] * pw[i]) % p for i in range(M)]; pw = mulp(pw, xt)
        den = [pow(2, j // p, p) if j % p == 0 else 0 for j in range(M)]
        out[fam] = Hx == mulp(mulp([1, p - 2] + [0] * (M - 2), den), mulp(h, h))
    return out


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == '--hasse':
    r = hasse_check(int(sys.argv[2]) if len(sys.argv) > 2 else 400); print(r)
    json.dump(r, open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'leg_sp_hasse.json'), 'w'), indent=1)
    sys.exit()

if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    fits = G.fits()
    out = {'records': []}
    for p in primes(7, pmax):
        for fam in ('L32', 'L54'):
            r = run(fam, p, fits); out['records'].append(r)
            rs = r['series']
            print(fam, p, {k: v for k, v in r.items() if k != 'series'}, 'pairs', len(rs),
                  'inert', sum(x['type'] == 'inert' for x in rs),
                  'T', sum(x['T_ok'] for x in rs), 'S', sum(x.get('Sp_ok', False) for x in rs),
                  'X', sum(x.get('X_ok', False) for x in rs), 'HypT', sum(x.get('HypT_ok', False) for x in rs),
                  'fit', sum(x.get('fit_ok', False) for x in rs), '/', sum('fit_ok' in x for x in rs), flush=True)
    rows = [x for r in out['records'] for x in r['series']]
    def cnt(key, typ=None): return sum(x.get(key, False) for x in rows if typ is None or x['type'] == typ)
    out['summary'] = {'pmax': pmax, 'records': len(out['records']),
                      'W_ok': sum(r['W_ok'] for r in out['records']), 'w_div_p2': sum(r['w_div_p2'] for r in out['records']),
                      'Phi_mod_p_ok': sum(r['Phi_mod_p_ok'] for r in out['records']),
                      'minus_lambda_fails': sum(r['minus_lambda_fails'] for r in out['records']),
                      'pairs': len(rows), 'inert_pairs': sum(x['type'] == 'inert' for x in rows),
                      'T_ok': cnt('T_ok'), 'T_ok_inert': cnt('T_ok', 'inert'),
                      'Sp_ok': cnt('Sp_ok'), 'Sp_ok_inert': cnt('Sp_ok', 'inert'),
                      'X_ok': cnt('X_ok'), 'X_ok_inert': cnt('X_ok', 'inert'),
                      'HypT_ok': cnt('HypT_ok'), 'eps_is_chi': cnt('eps_is_chi'), 'fit_ok': cnt('fit_ok'), 'fit_ok_inert': cnt('fit_ok', 'inert'),
                      'fit_tested': sum('fit_ok' in x for x in rows),
                      'fit_tested_inert': sum('fit_ok' in x for x in rows if x['type'] == 'inert')}
    print(out['summary'])
    json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'leg_sp_dwork.json'), 'w'), indent=1)

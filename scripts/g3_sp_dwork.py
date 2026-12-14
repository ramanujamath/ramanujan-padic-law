"""Hypothesis (S_p) of the (10,3,9) inert-prime subsection, via Dwork's Frobenius x -> x^p (uniform in the reduction type).

Notation as in notes/proof_sketch/anomalous_series_draft.tex.  D is the third-order operator of (10,3,9), Phi(x) Dwork's
Frobenius matrix on the companion basis (y, theta y, theta^2 y) (computed as in h1_frobenius.py), y_an = 2 sum s_n x^n the
solution of D y = 2x analytic at 0 with y_an(0) = 0 (s_0 = 0, s_1 = 1, exact rationals), vec y = (y, theta y, theta^2 y),
lambda = chi_{-3}(p) p^2, and
        w(x) := lambda vec y_an(x) - Phi(x) vec y_an(x^p)          (top-right block of the Frobenius of the extension).
For each prime p this script checks, exactly over Q:
 (W)  w == p^2 vec( chi 2 s_p(x) + gamma_p (H(x) H(x^p) - H(x)) )  (mod p^3) as power series, all three rows, for one
      gamma_p in F_p; here s_p = sum_{k<p} s_k x^k, H = sum_{k<p} v_k x^k.  With -lambda in place of lambda, w is not
      even == 0 mod p^2.  Also: Phi mod p^3 is a polynomial (its coefficients vanish mod p^3 beyond degree p+(p-1)/2).
Then, for each of the 13 series (z, A, B) and each such p (ordinary or inert in K_z):
 (T)  ell(v) := 2cz (A v_0 + B v_1) is a left eigenvector of Phi(z) M, M the transport matrix z -> z^p in the residue
      disc of z, modulo p^2, with eigenvalue nu p, nu = chi_{D_z}(p) chi_{P(z)}(p)  [= chi eta];
 (L)  the Frobenius-eigen solution y_F (Fr y_F = lambda y_F on the residue disc of z) has
      L^D := ell(vec y_F(z)) = c/(lambda - nu p),  c = ell(Phi(z) vec Y0(z^p) + w(z)),  Y0 the solution with vec Y0(z) = 0,
      and we compare L^D mod p^2 with  -eta_p p T_s  ((S_p) with L^D for L^natural)  and with  log_p W_z  ((G1_z)).
No finite-sum identity and no (G1) input is used to compute L^D.
Usage: python3 g3_sp_dwork.py [PMAX]   -> data/anomalous/g3_sp_dwork.json
"""
import sys, os, json, time
from fractions import Fraction as Fr
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H
from g3_tate_character import SER, kron, core, primes
from g3_inert import predp, seqs

HERE = os.path.dirname(os.path.abspath(__file__))
a, b, c = 10, 3, 9


def svec(M):
    s = [Fr(0), Fr(1)]
    for n in range(2, M):
        m = n - 1
        s.append((2 * (2 * n - 1) * (a * m * m + a * m + b) * s[n - 1] - 4 * c * m * (4 * m * m - 1) * s[n - 2]) / Fr(n ** 3))
    return s


def th(S): return [n * S[n] for n in range(len(S))]


def sub_p(S, p, M):
    out = [Fr(0)] * M
    for n in range(0, (M - 1) // p + 1): out[n * p] = S[n]
    return out


def md(x, mod):
    x = Fr(x); return x.numerator * pow(x.denominator, -1, mod) % mod


def wser(Phi, p, M, lam):
    y = [2 * x for x in svec(M)]; yv = [y, th(y), th(th(y))]; yp = [sub_p(v, p, M) for v in yv]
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


def transport(z, t0, e, V0, K=30):
    """Solve theta V = A(x) V + e (0,0,2x/P) along x = z + t with V(z) = V0; return V(z + t0) (exact partial sum)."""
    V = [[Fr(V0[i])] for i in range(3)]
    Pc = [1 - 4 * a * z + 16 * c * z * z, -4 * a + 32 * c * z, Fr(16 * c)]
    invx = [1 / z]; invP = [1 / Pc[0]]
    for n in range(1, K + 1):
        invx.append(-invx[n - 1] / z)
        invP.append(-(Pc[1] * invP[n - 1] + (Pc[2] * invP[n - 2] if n >= 2 else 0)) / Pc[0])
    # D = P theta^3 + L,  L = -2x(3a th^2 + (a+2b) th + b) + 4c x^2 (12 th^2 + 11 th + 3)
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


def run_prime(p):
    t = time.time()
    chi = 1 if p % 3 == 1 else -1; lam = chi * p * p
    M = p * (p + 1) // 2 + 3 * p
    Phi, G, F = H.frob(a, b, c, p, M)
    rec = {'p': p, 'chi': chi}
    # (W)
    w = wser(Phi, p, M, lam); wneg = wser(Phi, p, 2 * p + 2, -lam)
    s = svec(p); F0 = [F[0][n] for n in range(M)]
    Hp = [F0[k] if k < p else Fr(0) for k in range(M)]
    R = [u - v for u, v in zip(H.series_mul(Hp, sub_p(Hp, p, M), M), Hp)]
    S2 = [2 * s[k] if k < p else Fr(0) for k in range(M)]
    vS, vR = [S2, th(S2), th(th(S2))], [R, th(R), th(th(R))]
    gam = None
    for n in range(p, M):
        q = md(vR[0][n], p)
        if q: gam = md(w[0][n] / p ** 2 - chi * vS[0][n], p) * pow(q, -1, p) % p; break
    rec['gamma'] = gam
    rec['W_ok'] = all(H.vp(w[i][n] - p * p * (chi * vS[i][n] + gam * vR[i][n]), p) >= 3 for i in range(3) for n in range(M))
    # lambda sign: with -lambda, w is not 0 mod p^2 (difference is 2 lambda vec y_an, already visible in degree 1)
    rec['minus_lambda_fails'] = min(H.vp(x, p) for x in wneg[0]) < 2
    # Phi mod p = (vec H) (1, 0, 0): column 0 is (H, theta H, theta^2 H), columns 1, 2 vanish
    vH = [Hp, th(Hp), th(th(Hp))]
    rec['Phi_mod_p_ok'] = all(H.vp(Phi[i][0][n] - vH[i][n], p) >= 1 and H.vp(Phi[i][1][n], p) >= 1 and H.vp(Phi[i][2][n], p) >= 1
                              for i in range(3) for n in range(M))
    Php = [[poly_mod(Phi[i][j], p, 3) for j in range(3)] for i in range(3)]
    rec['deg_Phi_mod_p3'] = max(len(Php[i][j]) - 1 for i in range(3) for j in range(3))
    wp = [poly_mod(w[i], p, 3) for i in range(3)]
    rec['deg_w_mod_p3'] = max(len(x) - 1 for x in wp)
    P2, P3 = p * p, p ** 3
    rows = []
    for zs, A, B, dz, W in SER:
        z = Fr(zs); Pz = 1 - 4 * a * z + 16 * c * z * z
        bad = [z.numerator, z.denominator, Pz.numerator, Pz.denominator, A, B, dz, 6]
        if isinstance(W, tuple):
            _, m_, (u, v_, ww), r = W; bad += [m_, ww, u * u - m_ * v_ * v_, r.numerator, r.denominator]
        else: bad += list(W)
        if any(Fr(x).numerator % p == 0 for x in bad): continue
        zp = Fr(pow(md(z, p ** 6), p, p ** 6)); t0 = zp - z
        Phz = [[ev(Php[i][j], z, P3) for j in range(3)] for i in range(3)]
        wz = [ev(wp[i], z, P3) for i in range(3)]
        Y0 = [md(x, P3) for x in transport(z, t0, 1, [0, 0, 0])]
        FY = [(sum(Phz[i][j] * Y0[j] for j in range(3)) + wz[i]) % P3 for i in range(3)]
        k0 = md(2 * c * z, P3)
        ell = lambda V: k0 * (A * V[0] + B * V[1]) % P3
        cc = ell(FY)
        Mt = [transport(z, t0, 0, [1 if i == k else 0 for i in range(3)]) for k in range(3)]
        Mt = [[md(Mt[k][i], P3) for k in range(3)] for i in range(3)]
        PM = [[sum(Phz[i][j] * Mt[j][k] for j in range(3)) % P3 for k in range(3)] for i in range(3)]
        lPM = [ell([PM[0][k], PM[1][k], 0]) for k in range(3)]
        lb = [ell([int(k == 0), int(k == 1), 0]) for k in range(3)]
        nus = [nu for nu in (1, -1) if all((lPM[k] - nu * p * lb[k]) % P2 == 0 for k in range(3))]
        inert = kron(dz, p) == -1; eta = kron(core(-3 * Pz * dz), p)
        nu_pred = kron(dz, p) * kron(Pz.numerator * Pz.denominator, p)
        _, sv = seqs(p); zz = md(z, p)
        Ts = 4 * c * zz * sum((A + B * k) * sv[k] * pow(zz, k, p) for k in range(p)) % p
        row = {'z': zs, 'type': 'inert' if inert else 'ordinary', 'eta': eta, 'nu': nus, 'nu_pred': nu_pred}
        if len(nus) == 1:
            LD = Fr(cc) / (lam - nus[0] * p)
            row['LD_mod_p2'] = md(LD, P2) if H.vp(LD, p) >= 0 else None
            row['minus_eta_p_Ts'] = (-eta * p * Ts) % P2
            row['logW_mod_p2'] = p * predp(W, p) % P2
            row['Sp_ok'] = row['LD_mod_p2'] == row['minus_eta_p_Ts']
            row['G1_ok'] = row['LD_mod_p2'] == row['logW_mod_p2']
            row['T_ok'] = nus == [nu_pred]
        rows.append(row)
    rec['series'] = rows; rec['sec'] = round(time.time() - t, 1)
    return rec


if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    out = {'primes': []}
    for p in primes(7, pmax):
        r = run_prime(p); out['primes'].append(r)
        print(p, {k: v for k, v in r.items() if k != 'series'},
              'pairs', len(r['series']), 'inert', sum(x['type'] == 'inert' for x in r['series']),
              'T_ok', sum(x.get('T_ok', False) for x in r['series']),
              'Sp_ok', sum(x.get('Sp_ok', False) for x in r['series']),
              'G1_ok', sum(x.get('G1_ok', False) for x in r['series']), flush=True)
    rows = [x for r in out['primes'] for x in r['series']]
    out['summary'] = {'pmax': pmax, 'primes': len(out['primes']), 'W_ok': sum(r['W_ok'] for r in out['primes']),
                      'Phi_mod_p_ok': sum(r['Phi_mod_p_ok'] for r in out['primes']),
                      'minus_lambda_fails': sum(r['minus_lambda_fails'] for r in out['primes']),
                      'pairs': len(rows), 'inert_pairs': sum(x['type'] == 'inert' for x in rows),
                      'T_ok': sum(x.get('T_ok', False) for x in rows), 'Sp_ok': sum(x.get('Sp_ok', False) for x in rows),
                      'Sp_ok_inert': sum(x.get('Sp_ok', False) for x in rows if x['type'] == 'inert'),
                      'G1_ok': sum(x.get('G1_ok', False) for x in rows),
                      'G1_ok_inert': sum(x.get('G1_ok', False) for x in rows if x['type'] == 'inert')}
    print(out['summary'])
    json.dump(out, open(os.path.join(HERE, '..', 'data', 'anomalous', 'g3_sp_dwork.json'), 'w'), indent=1)

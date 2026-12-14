"""Family-generic mod-p test of the (P3)/(G3) congruence C == +-T0 (mod p), in the x-coordinate.

f = theta Psi^flat = sum_{p not | n} g_n n^-2 q^n with g = 2 F theta_q x (F, q(x) from the Frobenius solutions of the
C-family (a,b,c)).  Observed (and asserted at every p): (f/sqrt P(x)) * H(x) == Q(x) (mod p) with deg Q <= p-2, where
P(x) = 1-4ax+16cx^2 and H(x) = sum_{n<p} v_n x^n is the truncated period (the Hasse invariant).  Hence
     C = 2cBz f(z)/sqrt(P(z)) == 2cBz Q(z)/H(z)  (mod p),      T0 = -log_p(W)/p,
with no root-finding (x = z is rational).  Series with rational W from data/anomalous/fit_cm.json (exact fits only).
Usage: python3 p3_modp_xsweep.py PMAX   (cypari2)."""
import cypari2, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
pk = cypari2.Pari(); pk.allocatemem(4 * 10**9)
pk('''mirror(a,b,c,NT)={my(R=vector(NT+2),m,num,F0,F1); R[1]=0; R[2]=1+O(v^2);
 for(n=1,NT, m=n+v-1; num=2*(2*(n+v)-1)*(a*m^2+a*m+b)*R[n+1] - 4*c*m*(4*m^2-1)*R[n]; R[n+2]=num/(n+v)^3);
 F0=sum(n=0,NT,polcoef(truncate(R[n+2]),0,v)*X^n)+O(X^(NT+1)); F1=sum(n=0,NT,polcoef(truncate(R[n+2]),1,v)*X^n)+O(X^(NT+1)); [F0,F1]}''')
FAMS = {'6A': (7, 2, -8), '(10,3,9)': (10, 3, 9), 'L5': (11, 3, -1), 'L8': (12, 4, 32), '(17,6,72)': (17, 6, 72), 'L9': (9, 3, 27)}

def series_list():
    out = []
    for r in json.load(open(os.path.join(HERE, '..', 'data', 'anomalous', 'fit_cm.json'))):
        fam = r['fam'].split(' ')[0]
        if fam not in FAMS:
            fam = next((k for k in FAMS if k in r['fam']), None)
        n, d = r['status'].split('/')
        if fam and n == d and all(k.startswith('q') for k in r['coef']):
            out.append((fam, r['z'], r['B'], {int(k[1:]): v for k, v in r['coef'].items()}))
    return out

def build(fam, p, N):
    a, b, c = FAMS[fam]
    pk(f'[F0,F1]=mirror({a},{b},{c},{N}); qx=X*exp(F1/F0); xq=subst(serreverse(qx),X,q); FQ=subst(F0,X,xq);')
    pk(f'gq=2*FQ*q*deriv(xq); gv=Vec(gq); ff=sum(n=1,#gv,if(n%{p},gv[n]/n^2,0)*q^n)+O(q^{N}); fx=Mod(1,{p})*subst(ff,q,qx)')
    pk(f'Hx=sum(n=0,{p}-1,Mod(polcoef(F0,n,X),{p})*X^n); Px=1-4*{a}*X+16*({c})*X^2; sP=sqrt(Mod(1,{p})*Px+O(X^{N}))')
    pk('Qx=lift(truncate(fx/sP*Hx))')
    assert int(pk('poldegree(Qx)')) <= p - 2, (fam, p, 'f/sqrtP*H not a polynomial of degree <= p-2')

def ratio(fam, p, z, B, W):
    a, b, c = FAMS[fam]
    pk(f'zz={z}; Pz={1}-4*{a}*zz+16*({c})*zz^2')
    if any(int(pk(f'valuation({x},{p})')) != 0 for x in (z, B, 'Pz', c)) or p in W: return 'excl'
    pk('T0=-(' + '+'.join(f'({e})*log({l}+O({p}^4))' for l, e in W.items()) + f')/{p}')
    if int(pk(f'valuation(T0,{p})')) != 0: return 'vT0'
    pk(f'Hz=subst(Hx,X,Mod(zz,{p}))')
    if pk('Hz==0'): return 'ss'
    pk(f'CC=2*({c})*{B}*zz*subst(Qx,X,Mod(zz,{p}))/Hz; RR=CC/Mod(truncate(T0),{p})')
    r = int(pk('lift(RR)')); return r if r <= p // 2 else r - p

if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    S = series_list(); res = {}
    for p in [int(x) for x in pk(f'primes([7,{pmax}])')]:
        for fam in FAMS:
            ss = [s for s in S if s[0] == fam]
            if not ss or FAMS[fam][2] % p == 0: continue
            build(fam, p, p + 40)
            for _, z, B, W in ss:
                res.setdefault(f'{fam} {z}', []).append((p, ratio(fam, p, z, B, W)))
    json.dump(res, open(os.path.join(HERE, '..', 'data', 'anomalous', 'p3_modp_xsweep.json'), 'w'), indent=0)
    for k, v in res.items():
        vals = [r for _, r in v if isinstance(r, int)]
        print(k, ' tested', len(vals), ' +-1:', sum(1 for r in vals if abs(r) == 1), ' other:', [(p, r) for p, r in v if isinstance(r, int) and abs(r) != 1][:8])

# ---- quadratic W (6A, L5): r_p = sum a_l q_p(l) + sum c b(pi_l) as in fit_cm.py; test C^2 == r_p^2 (mod p) ----
def quad_sweep(pmax, fams=('6A', 'L5')):
    sys.path.insert(0, HERE)
    from quad_feature import blog
    from fractions import Fraction as Fr
    fq = lambda l, p: ((pow(l, p - 1, p * p) - 1) // p) % p
    ser = []
    for r in json.load(open(os.path.join(HERE, '..', 'data', 'anomalous', 'fit_cm.json'))):
        fam = next((k for k in fams if r['fam'].startswith(k)), None); n, d = r['status'].split('/')
        if fam and n == d: ser.append((fam, r['z'], r['B'], r['D'], r['coef']))
    def rp(p, Dd, coef):
        m = Dd // 4 if Dd % 4 == 0 else Dd; tot = 0
        for k, v in coef.items():
            c = Fr(v)
            if c.denominator % p == 0: return None
            cm = c.numerator * pow(c.denominator, -1, p) % p
            if k.startswith('q'):
                l = int(k[1:])
                if l == p: return None
                tot += cm * fq(l, p)
            else:
                u, vv, w = map(int, k.split('[')[1].rstrip(']').split(',')); b = blog(u, vv, w, m, p)
                if b is None: return None
                tot += cm * b[1]
        return tot % p
    res = {}
    for p in [int(x) for x in pk(f'primes([7,{pmax}])')]:
        for fam in fams:
            a, b, c = FAMS[fam]
            if c % p == 0: continue
            build(fam, p, p + 40)
            for f, z, B, Dd, coef in ser:
                if f != fam: continue
                pk(f'zz={z}; Pz=1-4*{a}*zz+16*({c})*zz^2')
                if any(int(pk(f'valuation({x},{p})')) != 0 for x in (z, B, 'Pz')): r = 'excl'
                else:
                    pk(f'Hz=subst(Hx,X,Mod(zz,{p}))')
                    if pk('Hz==0'): r = 'ss'
                    else:
                        R = rp(p, Dd, coef)
                        if not R: r = 'r0'
                        else:
                            C = int(pk(f'lift(2*({c})*{B}*zz*subst(Qx,X,Mod(zz,{p}))/Hz)'))
                            r = 1 if (C * C - R * R) % p == 0 else f'fail C={C} r={R}'
                res.setdefault(f'{fam} {z}', []).append((p, r))
    json.dump(res, open(os.path.join(HERE, '..', 'data', 'anomalous', 'p3_modp_xsweep_quad.json'), 'w'), indent=0)
    for k, v in res.items():
        print(k, ' tested', sum(1 for _, r in v if r == 1 or str(r).startswith('fail')), ' ok', sum(1 for _, r in v if r == 1),
              ' fails', [(p, r) for p, r in v if str(r).startswith('fail')][:5])

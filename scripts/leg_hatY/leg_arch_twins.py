# Archimedean twins of the hat-Y laws (obs:legYhat) for the rational-W Legendre-type series 1/576 (Leg32),
# 1/300, -1/1350, 1/8748 (Leg54): f(w) = sum (A+B(n+w)) (shat_n(w) - kappa(w) r_n(w)) z^n as in obs:leg8748arch;
# PSLQ of f(0), f'(0); then the dictionary log l -> q_p(l), Li2(t) -> Lambda_p(t), periods -> 0, compared with Q_z mod p.
import sys
from mpmath import mp, mpf, matrix, lu_solve, pslq, pi, sqrt, log, polylog
from fractions import Fraction as Fr
from sympy import primerange

FAM = {'Leg32': ((32, 12, 256), 2, lambda: pi), 'Leg54': ((54, 21, 729), 3, lambda: pi*sqrt(3))}
SER = [('Leg32', Fr(1, 576), 1, 8, [2, 3], [Fr(-2)]),
       ('Leg54', Fr(1, 300), 1, 32, [2, 3, 5], [Fr(-2), Fr(1, 5), Fr(-1, 5)]),
       ('Leg54', Fr(-1, 1350), 13, 81, [2, 3, 5], [Fr(-2), Fr(1, 5), Fr(-1, 5)]),
       ('Leg54', Fr(1, 8748), 17, 160, [2, 3], [Fr(-2)])]

def full(fam, z, A, B, w, N, deg, Nsum):
    (a0, b, c), step, _ = FAM[fam]
    P = lambda n: 2*(2*n-1)*(a0*n*n-a0*n+b); Q = lambda n: 4*c*(n-1)*(2*n-1)*(2*n-3)
    ns = sorted({N-i*(N//(2*deg+4)) for i in range(deg+1)}); nset = set(ns)
    pref = (1+2*w)/(1+w)**3
    rp, rc = mpf(0), mpf(1); sp, sc = mpf(0), mpf(1)
    R = [mpf(1)]; S = [mpf(0), pref]; obs = {}
    for k in range(1, N+1):
        n = k+w
        rp, rc = rc, (P(n)*rc-Q(n)*rp)/n**3
        if k >= 2: sp, sc = sc, (P(n)*sc-Q(n)*sp)/n**3
        if k <= Nsum: R.append(rc)
        if 2 <= k <= Nsum: S.append(pref*sc)
        if k in nset: obs[k] = pref*sc/rc
    Am = matrix([[(mpf(N)/n)**(mpf(j)/step) for j in range(deg+1)] for n in ns])
    kap = lu_solve(Am, matrix([obs[n] for n in ns]))[0]
    zz = mpf(z.numerator)/z.denominator
    return sum((A+B*(n+w))*(S[n]-kap*R[n])*zz**n for n in range(Nsum+1)), kap

def twin(ser, N=80000, deg=36):
    fam, z, A, B, primes, pts = ser
    lam = 4*FAM[fam][0][0]//2 if False else (64 if fam == 'Leg32' else 108)
    Nsum = int(95/abs(float(mp.log10(abs(lam*z.numerator/z.denominator)))))+10
    d = mpf(10)**-10
    f0, _ = full(fam, z, A, B, mpf(0), N, deg, Nsum)
    D = lambda h: (full(fam, z, A, B, h, N, deg, Nsum)[0]-full(fam, z, A, B, -h, N, deg, Nsum)[0])/(2*h)
    fd = (4*D(d)-D(2*d))/3
    return f0, fd

def lam_p(t, p):
    inv = lambda x: pow(x % p, -1, p)
    tt = t.numerator*inv(t.denominator) % p
    L2 = sum(pow(tt, k, p)*inv(k*k) for k in range(1, p)) % p
    q = lambda a: ((pow(a, p-1, p*p)-1)//p) % p
    qt = (q(abs(t.numerator))-q(t.denominator)) % p
    return (L2+tt*inv(2)*qt*qt) * inv(1-tt) % p

if __name__ == '__main__' and len(sys.argv) == 1:
    mp.dps = 90
    for ser in SER:
        fam, z, A, B, primes, pts = ser
        f0, fd = twin(ser)
        mp.dps = 28
        per = FAM[fam][2]()
        logs = [log(l) for l in primes]
        r0 = pslq([f0]+logs+[per], maxcoeff=10**6, maxsteps=10**6)
        prods = [(i, j) for i in range(len(primes)) for j in range(i, len(primes))]
        basis = [polylog(2, mpf(t.numerator)/t.denominator) for t in pts]+[logs[i]*logs[j] for i, j in prods]+[pi**2]+[per*l for l in logs]+[per]
        r1 = pslq([fd]+basis, maxcoeff=10**6, maxsteps=10**7)
        print(fam, z, 'f(0):', r0, " f'(0):", r1)
        mp.dps = 90

# ---- residual test (2026-12-29): f'(0) minus the real image of Q_z (obs:legYhat), with Li2_p(t) = (1-t)Lambda_p(t) - (t/2)q_p(t)^2,
# Lambda_p(t) -> Li2(t) for t<1, and Lambda_p(t) = -q_p(t)^2/2 - Lambda_p(1/t) for t>1, is a combination of periods.
from fractions import Fraction as _Fr
QZ = {_Fr(1, 300): ({-2: _Fr(-38, 27), 4: _Fr(-46, 243), 5: _Fr(100, 81), -5: _Fr(250, 243)},
                    {(2, 2): _Fr(124, 243), (2, 3): _Fr(-250, 81), (2, 5): _Fr(-200, 81), (3, 5): _Fr(500, 81), (5, 5): _Fr(-175, 243)}),
      _Fr(-1, 1350): ({-2: _Fr(67, 36), 4: _Fr(17, 72), -5: _Fr(25, 72)},
                      {(2, 2): _Fr(-2, 3), (2, 3): _Fr(25, 6), (2, 5): _Fr(-25, 36), (3, 5): _Fr(25, 12), (5, 5): _Fr(-25, 16)}),
      _Fr(1, 8748): ({-2: _Fr(6, 5)}, {(2, 2): _Fr(-12, 5), (2, 3): _Fr(-6, 5), (3, 3): _Fr(-6, 5)})}
def _F(x): x = _Fr(x); return mpf(x.numerator)/x.denominator
def _qt(t):
    t = _Fr(t); d = {}
    for n, s in ((t.numerator, 1), (t.denominator, -1)):
        n = abs(n)
        for pr in (2, 3, 5):
            while n % pr == 0: n //= pr; d[pr] = d.get(pr, 0)+s
    return d
def residual_test():
    for ser in SER[1:]:
        fam, z, A, B, primes, pts = ser
        mp.dps = 90; f0, fd = twin(ser)
        L = {2: log(2), 3: log(3), 5: log(5)}; Li, Q = QZ[z]; pred = mpf(0)
        for (a, b), c in Q.items(): pred += _F(c)*L[a]*L[b]
        for t, c in Li.items():
            tt = _Fr(t); qq = sum(cc*L[p] for p, cc in _qt(tt).items())
            lam = (-qq**2/2-polylog(2, 1/_F(tt))) if tt > 1 else polylog(2, _F(tt))
            pred += _F(c)*((1-_F(tt))*lam-_F(tt)/2*qq**2)
        mp.dps = 30; s3 = sqrt(3)
        print(z, "f'(0) - image(Q_z) vs [pi^2, pi*sqrt3*log2, log3, log5, pi*sqrt3]:",
              pslq([fd-pred, pi**2, pi*s3*L[2], pi*s3*L[3], pi*s3*L[5], pi*s3], maxcoeff=10**5, maxsteps=10**6))
if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'residual':
    residual_test()

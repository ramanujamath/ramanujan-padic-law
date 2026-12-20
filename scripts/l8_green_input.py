#!/usr/bin/env python3
"""Checks for lem:L8greeninput and prop:L8greencycle (sec/families.tex), round 6 of the L8 bound.

(1) h = eta(2t)^4 eta(4t)^4 (8.4.a.a): A = P2 - P4 + 2 P8 (P_d = E2(t) - d E2(dt)) vanishes at the cusps 1/2, 1/4;
    f = -A/(12 h) = q^-1 + ... has integral coefficients (exact q-series), f|_{-2} W8 = -f (numerically),
    f is holomorphic at 1/2, 1/4.
(2) vector-valued lift of f to the Weil representation of the lattice of X_0(8)^2, with the function lift()
    copied from scripts/conjB_L8_archimedean_cycle.py (dual convention of scripts/a2_bly_lift.py):
    principal part q^-1 e_0 - 8 q^-1/8 (e_(1,7) + e_(7,1) + e_(3,5) + e_(5,3)), integral coefficients up to q^1.
(3) For the ten L8 series: the t-coordinates of the four points with x = z, factored over E = Q(sqrt D_tau, sqrt -2),
    the values of s = sqrt P(x) on each factor, and whether sqrt(2 P(z)) lies in E (G^eps constant on the cycle).
"""
import math, numpy as np, cypari2
from mpmath import mp, mpf, mpc, exp, pi, qp, j as I, nstr
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
mp.dps = 25
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

# (1) exact q-series
NQ = 200
def sig(n): return sum(d for d in range(1, n+1) if n % d == 0) if n >= 1 else 0
A = [0]*NQ
A[0] = (1-2) - (1-4) + 2*(1-8)
for n in range(1, NQ):
    s1 = lambda m: sig(m) if m == int(m) else 0
    A[n] = -24*sig(n)*(1-1+2) + 24*2*(sig(n//2) if n % 2 == 0 else 0) - 24*4*(sig(n//4) if n % 4 == 0 else 0) + 2*24*8*(sig(n//8) if n % 8 == 0 else 0)
# h/q = prod (1-q^{2n})^4 (1-q^{4n})^4
hq = [0]*NQ; hq[0] = 1
for n in range(1, NQ):
    for k, e in ((2, 4), (4, 4)):
        if k*n >= NQ: continue
        for _ in range(e):
            for i in range(NQ-1, k*n-1, -1): hq[i] -= hq[i-k*n]
inv = [0]*NQ; inv[0] = 1
for i in range(1, NQ): inv[i] = -sum(hq[j]*inv[i-j] for j in range(1, i+1))
fq = [sum(A[j]*inv[i-j] for j in range(i+1)) for i in range(NQ)]   # f*q*(-12)
assert all(c % 12 == 0 for c in fq)
fq = [-c//12 for c in fq]
# eta-quotient form
def etaprod(ex, N):
    r=[0]*N; r[0]=1
    for d,e in ex.items():
        for n in range(1,N):
            if d*n>=N: break
            for _ in range(abs(e)):
                if e>0:
                    for i in range(N-1,d*n-1,-1): r[i]-=r[i-d*n]
                else:
                    for i in range(d*n,N): r[i]+=r[i-d*n]
    return r
say('(1) -A/(12h) = eta(2t)^2 eta(4t)^2/(eta(t)^4 eta(8t)^4) as q-series to q^%d:' % (NQ-2), etaprod({2:2,4:2,1:-4,8:-4},NQ)==fq)
say('(1) f = -A/(12h) = q^-1 +', ' + '.join(f'{c}q^{i-1}' for i, c in enumerate(fq[1:7], 1)), '...; integral up to q^%d: True' % (NQ-2))
def eta(t):
    """Dedekind eta with reduction to the fundamental domain (S and T only), so small Im t is fine."""
    t = mpc(t); fac = mpc(1)
    for _ in range(200):
        n = int(mp.nint(t.real))
        if n: fac *= exp(pi*I*n/12); t -= n          # eta(t) = e^{pi i n/12} eta(t-n)
        if abs(t) < 1-mpf(10)**-12:
            fac /= mp.sqrt(-I*t); t = -1/t           # eta(t) = eta(-1/t)/sqrt(-i t)
        else: break
    return fac*exp(2*pi*I*t/24)*qp(exp(2*pi*I*t))
def fnum(t):
    # f = -A/(12h) = eta(2t)^2 eta(4t)^2/(eta(t)^4 eta(8t)^4)  (checked against the q-series below)
    return eta(2*t)**2*eta(4*t)**2/(eta(t)**4*eta(8*t)**4)
for t in [mpc(0.11, 0.41), mpc(-0.3, 0.37)]:
    w8 = fnum(-1/(8*t))*(mp.sqrt(8)*t)**2
    say('(1) f|W8 + f at', nstr(t, 3), ':', nstr(abs(w8+fnum(t)), 3), ' (|f| =', nstr(abs(fnum(t)), 5), ')')
for name, (a, b, c, d) in (('1/2', (1, 0, 2, 1)), ('1/4', (1, 0, 4, 1))):
    vals = [abs(fnum((a*t+b)/(c*t+d))*(c*t+d)**2) for t in (mpc(0.2, 3), mpc(0.2, 6))]
    say(f'(1) f at the cusp {name}: |f|gamma| at y=3, 6:', nstr(vals[0], 5), nstr(vals[1], 5), ' (bounded: holomorphic there)')

# (1b) the involution iota(t) = (4t+1)/(8t+4) of the normalizer: t o iota = 1/(32 t)
tf = lambda u: eta(u)**4*eta(2*u)**-10*eta(4*u)**2*eta(8*u)**4
for u in [mpc(0.13, 0.5), mpc(-0.21, 0.37)]:
    say('(1b) 32 t(iota tau) t(tau) - 1 at', nstr(u, 3), ':', nstr(abs(32*tf((4*u+1)/(8*u+4))*tf(u)-1), 3))
# (2) vector-valued lift (function from scripts/conjB_L8_archimedean_cycle.py)
def lift(N, f, nmax):
    mus = [(b_, g_) for b_ in range(N) for g_ in range(N)]
    Qf = lambda m: (m[0]*m[1]/N) % 1
    bil = lambda m, n: ((m[0]*n[1]+n[0]*m[1])/N) % 1
    e = lambda x: np.exp(2j*np.pi*x)
    T = np.diag([e(Qf(m)) for m in mus]); S = np.array([[e(-bil(m, n)) for m in mus] for n in mus])/N
    Id = np.eye(N*N); Z = S@S; Ti = np.linalg.inv(T)
    def rho(M):
        a, b, c_, d = M; R = Id.astype(complex); word = []; Am = np.array([[a, b], [c_, d]])
        while Am[1, 0] != 0:
            k = Am[0, 0]//Am[1, 0]; word.append(('T', k)); Am = np.array([[1, -k], [0, 1]])@Am
            word.append(('S', 1)); Am = np.array([[0, 1], [-1, 0]])@Am
        sg = Am[0, 0]; m = Am[0, 1]*sg
        for w_, k in word:
            R = R@(np.linalg.matrix_power(T, k) if k >= 0 else np.linalg.matrix_power(Ti, -k)) if w_ == 'T' else R@S
        R = R@(np.linalg.matrix_power(T, m) if m >= 0 else np.linalg.matrix_power(Ti, -m))
        return R@Z if sg < 0 else R
    reps = []; seen = set()
    for c0 in range(N):
        for d0 in range(N):
            if math.gcd(math.gcd(c0, d0), N) != 1: continue
            key = min(((u*c0) % N, (u*d0) % N) for u in range(N) if math.gcd(u, N) == 1)
            if key in seen: continue
            seen.add(key)
            if c0 == 0: reps.append((1, 0, 0, 1)); continue
            dd = next(d_ for d_ in range(d0, d0+10*N, N) if math.gcd(c0, d_) == 1)
            a = pow(dd, -1, c0); reps.append((a, (a*dd-1)//c0, c0, dd))
    e0 = np.zeros(N*N); e0[mus.index((0, 0))] = 1
    vec = [(M, np.linalg.inv(rho(M))@e0) for M in reps]
    y0 = 1.0; K = 8*N
    xs = [k/K*N for k in range(K)]
    vals = []
    for x_ in xs:
        t_ = mpc(x_, y0); v = np.zeros(N*N, complex)
        for (a, b, c_, d), ev in vec:
            v += complex((c_*t_+d)**2*f((a*t_+b)/(c_*t_+d)))*ev
        vals.append(v)
    vals = np.array(vals); res = {}
    for nN in range(-N, nmax*N+1):
        ph = np.array([np.exp(-2j*np.pi*(nN/N)*x_) for x_ in xs])
        cv = (ph@vals)/K*np.exp(2*np.pi*(nN/N)*y0)
        for i, z_ in enumerate(cv):
            if abs(z_) > 1e-6: res[(mus[i], nN/N)] = z_
    return res
mp.dps = 20
c8 = lift(8, fnum, 1)
pp = {(k[0], k[1]): round(v.real, 4) for k, v in c8.items() if k[1] < 0 and abs(v) > 1e-4}
nonint = [k for k, v in c8.items() if abs(v.imag) > 1e-5 or abs(v.real-round(v.real)) > 1e-5]
say('(2) principal part of the lift:', {k: v for k, v in pp.items() if abs(v) > 1e-4})
say('(2) number of coefficients up to q^1:', len(c8), ' non-integral:', len(nonint))
want = {((0, 0), -1.0): 1.0, ((1, 7), -0.125): -8.0, ((7, 1), -0.125): -8.0, ((3, 5), -0.125): -8.0, ((5, 3), -0.125): -8.0}
say('(2) principal part = q^-1 e_0 - 8 q^-1/8 sum_{A_8} e_mu:', pp == want)

# (3) cycle structure over E
S = {'1/160': -160, '1/800': -288, '1/156832': -928, '-1/1568': -352, '-1/32': -96,
     '1/64': -96, '1/1600': -352, '-1/128': -160, '-1/768': -288, '-1/156800': -928}
for z, D in S.items():
    zn, zd = map(int, z.split('/'))
    P = pari(f'1-48*({zn}/{zd})+512*({zn}/{zd})^2')
    Dc = int(pari.coredisc(D)); same = pari.issquare(pari(D*(-2)))
    if int(pari.coredisc(D)) == -8:
        nf = pari.nfinit(pari('y^2+2')); Elab = 'Q(sqrt-2) (same CM field as u_pm)'
    else:
        nf = pari.nfinit(pari.polredabs(pari.polcompositum(pari(f'y^2-({Dc})'), pari('y^2+2'))[0])); Elab = f'Q(sqrt {Dc}, sqrt -2)'
    pol = pari(f'{zd}*x*(1-12*x+32*x^2)-({zn})*(1-32*x^2)^2')
    fac = pari.nffactor(nf, pol)[0]
    degs = [int(pari.poldegree(f)) for f in fac]
    in_E = len(pari.nfroots(nf, pari(f'x^2-2*({P})'))) > 0
    in_E2 = len(pari.nfroots(nf, pari('x^2-2'))) > 0
    say(f'(3) z = {z}: D_tau = {D}, E = {Elab}; quartic splits over E as degrees {degs}; sqrt(2P(z)) in E: {in_E}; sqrt2 in E: {in_E2}')
open('data/anomalous/families/motz/l8_green_input.txt', 'w').write('\n'.join(out)+'\n')

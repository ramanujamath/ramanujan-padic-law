"""Checks for lem:L8archcycle (sec/digits.tex): the log 2 integral as a difference of Gamma_0(8) Green functions
along one Galois orbit of CM pairs.
h8 = eta(4t)^12/(eta(2t)^4 eta(8t)^8) (Hauptmodul of Gamma_0(8), rational q-expansion); a = tau_3/2, a' = W_2(tau_3)/2,
b = w/2, b' = E(w)/2 with tau_3 = i sqrt(3/2), w = 1 + i/sqrt2, E = [[1,-1],[2,-1]].
(1) h8(a) = 12+8sqrt2+8sqrt3+4sqrt6, h8(a') = 12-8sqrt2+8sqrt3-4sqrt6, h8(b) = -4-4sqrt2, h8(b') = -4+4sqrt2 (60 digits);
(2) with G8 = -2 sum_{Gamma_0(8)/+-1} Q_1(cosh d), the lattice sums (cosh d <= 40000) give
    -sqrt3 (G8(a,b) - G8(a,b')) = log 2 and G8(a',b') = G8(a,b), G8(a',b) = G8(a,b').
(3) lem:L8archinput, level 4: h4 = eta^8/eta(4t)^8 at P1 = (tau_3, tau_e), sigma P1 = (W_2 tau_3, tau_e/(2tau_e+1)),
    P2 = (tau_3/2, tau_e/2), sigma P2 = (W_4 tau_3, (tau_e+1)/2) lies in Q(sqrt2, sqrt3) with the stated values;
    with G4 = -2 sum_{Gamma_0(4)/+-1} Q_1, (sqrt3/2)(O(P2) - O(P1)) = log 2, O(P) = G4(P) + G4(sigma P);
(4) the vector-valued lift of eta(2t)^4/eta(4t)^8 to the Weil representation of the lattice of X_0(4)^2 (dual
    convention of scripts/a2_bly_lift.py) has principal part q^-1 e_0 and integral coefficients (up to q^2), while at
    level 8 the same form lifts with principal part q^-1 (3e_0 + e_(0,4) + e_(4,0) - e_(4,4))/2.
Run: python3 scripts/conjB_L8_archimedean_cycle.py   (several minutes)."""
import math
import numpy as np
from mpmath import mp, mpf, mpc, exp, pi, sqrt, qp, j as I, nstr
mp.dps = 60
ok = True
def chk(name, good, info=''):
    global ok
    ok &= bool(good); print(f'{name:70s} {"ok" if good else "FAIL"} {info}')
def eta(t):
    q = exp(2*pi*I*t); return exp(2*pi*I*t/24)*qp(q)
h8 = lambda t: eta(4*t)**12/(eta(2*t)**4*eta(8*t)**8)
t3 = I*sqrt(mpf(3)/2); w = 1+I/sqrt(2); Ew = (w-1)/(2*w-1)
r2, r3, r6 = sqrt(2), sqrt(3), sqrt(6)
exact = {'a': (t3/2, 12+8*r2+8*r3+4*r6), "a'": ((-1/(2*t3))/2, 12-8*r2+8*r3-4*r6), 'b': (w/2, -4-4*r2), "b'": (Ew/2, -4+4*r2)}
for k, (t, v) in exact.items():
    chk(f'(1) h8({k}) = {nstr(v, 15)}', abs(h8(t)-v) < mpf(10)**-50)
Q1 = lambda c: 0.5*c*np.log((c+1)/(c-1))-1
def GN(N, z, w, T=40000):
    y0, x0 = z.imag, z.real; tot = 0.0
    def orbit(wp):
        yw = wp.imag; xw = wp.real-x0; val = (T-1)*2*y0*yw-(y0-yw)**2
        if val < 0: return 0.0
        R = math.sqrt(val); n = np.arange(math.floor(-xw-R), math.ceil(-xw+R)+1)
        ch = 1+((xw+n)**2+(y0-yw)**2)/(2*y0*yw); m = (ch <= T) & (ch > 1+1e-12)
        return Q1(ch[m]).sum()
    tot += orbit(w); c = N
    while c <= 4000:
        dmax = int(math.sqrt(4*T*w.imag/y0)+2+abs(x0)*c+abs(w.real)*c)
        if y0*c*c*w.imag/2 > 4*T: break
        for d in range(-dmax-3*c, dmax+3*c+1):
            if math.gcd(c, d) != 1: continue
            a = pow(d, -1, c); b = (a*d-1)//c
            tot += orbit((a*w+b)/(c*w+d))
        c += N
    return tot
P = {k: complex(v[0]) for k, v in exact.items()}
G = {(x, y): -2*GN(8, P[x], P[y]) for x, y in [('a', 'b'), ("a'", "b'"), ('a', "b'"), ("a'", 'b')]}
val = -math.sqrt(3)*(G[('a', 'b')]-G[('a', "b'")])
chk('(2) -sqrt3 (G8(a,b) - G8(a,b\')) = log 2', abs(val-math.log(2)) < 1e-6, f'{val:.9f} vs {math.log(2):.9f}')
chk('(2) G8(a\',b\') = G8(a,b) and G8(a\',b) = G8(a,b\')', abs(G[("a'", "b'")]-G[('a', 'b')]) < 1e-7 and abs(G[("a'", 'b')]-G[('a', "b'")]) < 1e-7,
    f'{G[("a\'", "b\'")]:.10f} {G[("a", "b")]:.10f} {G[("a\'", "b")]:.10f} {G[("a", "b\'")]:.10f}')

# (3) level 4
h4 = lambda t: eta(t)**8/eta(4*t)**8
te = I/sqrt(2)
ex4 = {'tau_3': (t3, 544+384*r2+320*r3+224*r6), 'W_2 tau_3': (-1/(2*t3), 544-384*r2+320*r3-224*r6),
       'tau_3/2': (t3/2, -8+8*r6+16*r3), 'W_4 tau_3': (-1/(4*t3), -8-8*r6+16*r3),
       'tau_e': (te, 32+32*r2), 'tau_e/(2tau_e+1)': (te/(2*te+1), 32-32*r2), 'tau_e/2': (te/2, -8+8*r2), '(tau_e+1)/2': ((te+1)/2, -8-8*r2)}
for k, (t, v) in ex4.items():
    chk(f'(3) h4({k}) = {nstr(v, 15)}', abs(h4(t)-v) < mpf(10)**-40)
c = lambda z: complex(z)
pairs = {'P1': (ex4['tau_3'][0], ex4['tau_e'][0]), 'sP1': (ex4['W_2 tau_3'][0], ex4['tau_e/(2tau_e+1)'][0]),
         'P2': (ex4['tau_3/2'][0], ex4['tau_e/2'][0]), 'sP2': (ex4['W_4 tau_3'][0], ex4['(tau_e+1)/2'][0])}
G4 = {k: -2*GN(4, c(a_), c(b_)) for k, (a_, b_) in pairs.items()}
val4 = math.sqrt(3)/2*((G4['P2']+G4['sP2'])-(G4['P1']+G4['sP1']))
chk('(3) (sqrt3/2)(O(P2) - O(P1)) = log 2', abs(val4-math.log(2)) < 1e-6, f'{val4:.9f}; G4 = ' + ', '.join(f'{k} {v:.9f}' for k, v in G4.items()))
# (4) vector-valued lifts
def lift(N, f, nmax):
    mus = [(b_, g_) for b_ in range(N) for g_ in range(N)]
    Qf = lambda m: (m[0]*m[1]/N) % 1
    bil = lambda m, n: ((m[0]*n[1]+n[0]*m[1])/N) % 1
    e = lambda x: np.exp(2j*np.pi*x)
    T = np.diag([e(Qf(m)) for m in mus]); S = np.array([[e(-bil(m, n)) for m in mus] for n in mus])/N
    Id = np.eye(N*N); Z = S@S; Ti = np.linalg.inv(T)
    def rho(M):
        a, b, c_, d = M; R = Id.astype(complex); word = []; A = np.array([[a, b], [c_, d]])
        while A[1, 0] != 0:
            k = A[0, 0]//A[1, 0]; word.append(('T', k)); A = np.array([[1, -k], [0, 1]])@A
            word.append(('S', 1)); A = np.array([[0, 1], [-1, 0]])@A
        sg = A[0, 0]; m = A[0, 1]*sg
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
    vals = np.array(vals); out = {}
    for nN in range(-N, nmax*N+1):
        ph = np.array([np.exp(-2j*np.pi*(nN/N)*x_) for x_ in xs])
        cv = (ph@vals)/K*np.exp(2*np.pi*(nN/N)*y0)
        for i, z_ in enumerate(cv):
            if abs(z_) > 1e-6: out[(mus[i], nN/N)] = z_
    return out
mp.dps = 25
f4 = lambda t: eta(2*t)**4/eta(4*t)**8
c4 = lift(4, f4, 2)
pp4 = {k: v for k, v in c4.items() if k[1] < 0}
nonint = [k for k, v in c4.items() if abs(v.imag) > 1e-5 or abs(v.real-round(v.real)) > 1e-5]
chk('(4) level 4: principal part q^-1 e_0, all coefficients integral', set(pp4) == {((0, 0), -1.0)} and abs(pp4[((0, 0), -1.0)]-1) < 1e-6 and not nonint, f'{len(c4)} coefficients')
c8 = lift(8, f4, 1)
pp8 = {k[0]: round(2*v.real) for k, v in c8.items() if k[1] < 0}
chk('(4) level 8: principal part q^-1 (3e_0 + e_(0,4) + e_(4,0) - e_(4,4))/2', pp8 == {(0, 0): 3, (0, 4): 1, (4, 0): 1, (4, 4): -1}, str(pp8))
print('ALL OK' if ok else 'SOME CHECK FAILED')

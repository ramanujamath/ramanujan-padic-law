"""Round 1 checks for the hat-Y thread (L9, (10,3,9)); writes data/anomalous/outside/yhat_L9_dual.txt."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', 'd2_four'))
from common import primes, md, fq, Lm3, Li2
from fractions import Fraction as Fr
from dual import duals
from direct import yhat
import closed_check, reflect_all
out = []
P = lambda *a: out.append(' '.join(str(x) for x in a))

# 1. deformed L9 companion in binomial form (exact, k < 25, four values of w)
for w in [Fr(0), Fr(1, 7), Fr(-2, 5), Fr(3, 11)]:
    P('lem:L9compw exact k<25 w =', w, closed_check.sig_rec(w, 25) == closed_check.sig_closed(w, 25))
# 2. reflection at w=-N, eight parameter triples, 2<=N<=12
for nm, abc in reflect_all.FAM.items():
    a, b, c = abc; ok = True
    for N in range(2, 13):
        w = Fr(-N)
        rho = reflect_all.crec(abc, w, N, [Fr(0), Fr(1)])[:N]
        yy = [Fr(0), Fr(1)]
        for k in range(1, N):
            n = k + w
            yy.append((2*(2*n-1)*(a*n*(n-1)+b)*yy[-1] - 4*c*(n-1)*(2*n-1)*(2*n-3)*yy[-2]) / n**3)
        r = yy[1:]
        u, t = reflect_all.zag(abc, N)
        for k in range(N):
            beta = Fr(4)**k * reflect_all.poch(Fr(1, 2)+w, k) / reflect_all.poch(1+w, k)
            ok &= (1+2*w)/(1+w)**3*rho[k] == Fr(c)**(k+1-N)*beta*(u[N-1-k]*t[N-1] - t[N-1-k]*u[N-1])
            ok &= r[k] == 2*N*N*Fr(c)**(k+1-N)*beta*(u[N-1-k]*t[N] - t[N-1-k]*u[N])
    P('lem:compreflect', abc, '2<=N<=12', ok)

def qt(l, p, M): return ((pow(l, p-1, p**3) - 1) // p) % M
SER = {
 'L9 -1/54': ((9, 3, 27), Fr(-1, 54), 2, 7, Fr(33, 8), {2: 1}, lambda p, q: -Fr(1, 4)*q[2]**2),
 'L9 -1/243': ((9, 3, 27), Fr(-1, 243), 26, 133, Fr(39), {3: 2}, lambda p, q: -Fr(9, 2)*q[3]**2),
 '1039 1/324': ((10, 3, 9), Fr(1, 324), 13, 80, Fr(-21), {2: -2, 3: 1}, lambda p, q: -18*Li2(-2, p) + 9*q[3]**2 - 36*q[2]*q[3]),
 '1039 1/54': ((10, 3, 9), Fr(1, 54), 1, 5, Fr(-33, 8), {2: -1, 3: Fr(1, 2)}, lambda p, q: -Fr(3, 4)*Li2(-2, p) + Fr(3, 8)*q[3]**2 - Fr(3, 2)*q[2]*q[3]),
 '1039 -1/108': ((10, 3, 9), Fr(-1, 108), 13, 56, Fr(24), {2: -2, 3: 2}, lambda p, q: 6*Li2(-2, p) - 3*q[3]**2 + 6*q[2]*q[3]),
 '1039 -1/12': ((10, 3, 9), Fr(-1, 12), 3, 8, Fr(6), {2: 2}, lambda p, q: Fr(-2, 3)*Li2(-2, p) - Fr(1, 3)*Li2(-3, p) + Fr(1, 2)*q[3]**2 - 2*q[2]*q[3]),
}
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
for name, (abc, z, A, B, cz, W, Qz) in SER.items():
    a, b, c = abc
    okD = okU = okY = nY = n = 0
    for p in primes(11, PMAX):
        if (A*B*z.numerator*z.denominator*cz.numerator*cz.denominator*6*c*(a*a-4*c)*(1-4*a*z+16*c*z*z).numerator) % p == 0: continue
        M = p*p
        Du, Ds, T1, u, t = duals(abc, z, A, B, p)
        L, chi = Lm3(p)
        q = {2: fq(2, p, p), 3: fq(3, p, p)}
        Xl = sum(md(e, M)*qt(l, p, M) for l, e in W.items()) - p*sum(md(e/2, p)*fq(l, p, p)**2 for l, e in W.items())
        Q = md(Qz(p, q), p)
        tgt = (chi*pow(md(c*z, M), (1-p) % (p*(p-1)), M)*(Xl*md(1/(4*c*z), M) - p*Q) + p*L*md(Fr(B-A, 4) - cz/(2*b), p)) % M
        n += 1; okD += (Ds % M == tgt); okU += (Du % M == (B-A)*p % M)
        if abc == (9, 3, 27) and p < 300:
            g = -__import__('math').comb(2*p, p)*pow(2, -1, p**4)*pow(md(z, p**4), p-1, p**4)*(t[p-1]*Du - u[p-1]*Ds) % p**4
            nY += 1; okY += (((T1 - g) % M)//p) % p == yhat(z, A, B, p)[1]
    P(name, 'D_u==(B-A)p mod p^2:', okU, '/', n, ' D_s law mod p^2:', okD, '/', n, ' p <', PMAX,
      (' hatY==(T1-g(-p))/p: %d/%d (p<300)' % (okY, nY)) if nY else '')
# L9 direct hat-Y laws
for (z, A, B, law) in [(Fr(-1, 54), 2, 7, (Fr(-1, 4), {2: 1}, Fr(25, 8))), (Fr(-1, 243), 26, 133, (Fr(-9, 2), {3: 1}, Fr(185, 4)))]:
    ok = m = 0
    for p in primes(11, 300):
        if (A*B*z.numerator*z.denominator*6*7) % p == 0: continue
        T, Y = yhat(z, A, B, p); L, chi = Lm3(p)
        qq = sum(fq(l, p, p) for l in law[1]) % p
        m += 1; ok += (md(law[0], p)*qq*qq + md(law[2], p)*chi*L) % p == Y
    P('L9', z, 'hat Y law (obs:Yhatfour) from the deformed recurrence:', ok, '/', m, 'p<300')
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'outside', 'yhat_L9_dual.txt'), 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))

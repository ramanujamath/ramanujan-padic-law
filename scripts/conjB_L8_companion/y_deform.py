"""Round 9 (Y law): the deformed companion on the q-side and the block reduction.

(a) For L8 at 1/64, Y = B*T0 + [(A+B theta)(Y1 + Y2)]_{<p}(z) with
      Y1 = -3 F theta_q^{-4}(h x),  Y2 = F theta_q^{-3}(h x lam) - lam F theta_q^{-3}(h x),
    lam = log(x/q); checked against Y = q_p(2) - q_p(2)^2/4 mod p.
(b) For all five rational-W L8 series: T1 + p*Y == sum_{k<p} (A+B(k+p)) sigma_k(p) z^k mod p^2,
    with sigma_k(w) the deformed companion (sigma_0 = 0, sigma_1 = -(2w-1)(2w+1)/(w+1)^3),
    Y computed from its definition B*T0 + sum (A+Bk) sigma_k'(0) z^k.
Writes data/anomalous/outside/conjB_L8_y_deform.txt
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import flint
from sympy import primerange
from t1_uniform import qx_exact

def P(n): return 2*(2*n-1)*(12*n*n-12*n+4)
def Q(n): return 128*(n-1)*(2*n-3)*(2*n-1)
out = []

def part_a(pmax=60):
    S_ = flint.fmpq_series
    A, B, z = 1, 6, Fr(1, 64)
    for p in primerange(11, pmax):
        K = p+3; flint.ctx.cap = K+2
        qx, v = qx_exact(K+10)
        xq = S_([0]+[qx[i] for i in range(1, K)]).reversion()
        Fq = S_(v[:K])(xq); tx = S_([i*xq[i] for i in range(K)])
        h = Fq*S_([tx[i+1] for i in range(K-1)])*S_([xq[i+1] for i in range(K-1)]).inv()
        hx = h*xq; lam = S_([xq[i+1] for i in range(K-1)]).log()
        th = lambda f, k: S_([0]+[f[i]*flint.fmpq(1, i**k) for i in range(1, K)])
        Sq = Fq*th(hx, 3); c1 = -3*Fq*th(hx, 4); c2 = Fq*th(hx*lam, 3)-lam*Sq
        qofx = S_([0]+[qx[i] for i in range(1, K)])
        def ev(fq):
            fx = fq(qofx)
            return sum((A+B*k)*Fr(int(fx[k].p), int(fx[k].q))*z**k for k in range(p))
        s = [Fr(0), Fr(1)]
        for n in range(2, p): s.append((P(n)*s[-1]-Q(n)*s[-2])/Fr(n**3))
        Y = B*sum(s[k]*z**k for k in range(p))+ev(c1)+ev(c2)
        md = lambda f: f.numerator*pow(f.denominator, -1, p) % p
        q2 = (pow(2, p-1, p*p)-1)//p % p
        ok = (md(Y)-(q2-q2*q2*pow(4, -1, p))) % p == 0
        out.append(f"(a) 1/64 p={p}: q-side Y == q2-q2^2/4 mod p: {ok}")

class D:
    def __init__(s, a, b=0): s.a = Fr(a); s.b = Fr(b)
    def _c(s, o): return o if isinstance(o, D) else D(o)
    def __add__(s, o): o = s._c(o); return D(s.a+o.a, s.b+o.b)
    __radd__ = __add__
    def __sub__(s, o): o = s._c(o); return D(s.a-o.a, s.b-o.b)
    def __rsub__(s, o): return s._c(o)-s
    def __mul__(s, o): o = s._c(o); return D(s.a*o.a, s.a*o.b+s.b*o.a)
    __rmul__ = __mul__
    def inv(s): return D(1/s.a, -s.b/s.a**2)

SERIES = [(1, 6, Fr(1, 64)), (61, 462, Fr(1, 1600)), (7, 30, Fr(-1, 128)),
          (11, 70, Fr(-1, 768)), (2081, 24882, Fr(-1, 156800))]

def part_b(pmax=50):
    for (A, B, z) in SERIES:
        for p in primerange(7, pmax):
            if any(t % p == 0 for t in (A, B, z.numerator, z.denominator)): continue
            w = D(0, 1)
            sg = [D(0), (D(-1)*(2*w-1)*(2*w+1))*((w+1)*(w+1)*(w+1)).inv()]
            for k in range(2, p):
                n = w+k
                sg.append((n*n*n).inv()*((2*(2*n-1)*(12*n*n-12*n+4))*sg[-1]-(128*(n-1)*(2*n-3)*(2*n-1))*sg[-2]))
            T1 = sum((A+B*k)*sg[k].a*z**k for k in range(p))
            Y = sum((B*sg[k].a+(A+B*k)*sg[k].b)*z**k for k in range(p))
            sp = [Fr(0), Fr(-(2*p-1)*(2*p+1), (p+1)**3)]
            for k in range(2, p):
                n = p+k; sp.append((P(n)*sp[-1]-Q(n)*sp[-2])/Fr(n**3))
            blk = sum((A+B*(k+p))*sp[k]*z**k for k in range(p))
            dd = blk-T1-p*Y
            ok = (dd.numerator % (p*p) == 0) if dd.denominator % p else 'skip'
            out.append(f"(b) ({A}+{B}n, {z}) p={p}: block == T1+pY mod p^2: {ok}")

def part_c(pmax=60):
    """Round 10: 128 p v_{p-1} (T1 + pY) == V2 - v_p R_{p-1}(p) mod p^4, with
    V2 = sum_{k<p} (A+B(p+k)) v_{p+k} z^k and R_{p-1}(e) the deformed Ramanujan truncation
    (r_k(p) solves the recurrence at index p+k with r_{-1}=0, r_0=1)."""
    for (A, B, z) in SERIES:
        for p in primerange(11, pmax):
            if any(t % p == 0 for t in (A, B, z.numerator, z.denominator)): continue
            v = [Fr(1), Fr(8)]
            for n in range(2, 2*p): v.append((P(n)*v[-1]-Q(n)*v[-2])/Fr(n**3))
            r = [Fr(0), Fr(1)]
            for k in range(1, p): n = p+k; r.append((P(n)*r[-1]-Q(n)*r[-2])/Fr(n**3))
            r = r[1:]
            V2 = sum((A+B*(p+k))*v[p+k]*z**k for k in range(p))
            Rp = sum((A+B*(p+k))*r[k]*z**k for k in range(p))
            w = D(0, 1)
            sg = [D(0), (D(-1)*(2*w-1)*(2*w+1))*((w+1)*(w+1)*(w+1)).inv()]
            for k in range(2, p):
                n = w+k
                sg.append((n*n*n).inv()*((2*(2*n-1)*(12*n*n-12*n+4))*sg[-1]-(128*(n-1)*(2*n-3)*(2*n-1))*sg[-2]))
            T1 = sum((A+B*k)*sg[k].a*z**k for k in range(p))
            Y = sum((B*sg[k].a+(A+B*k)*sg[k].b)*z**k for k in range(p))
            dd = V2-v[p]*Rp-128*p*v[p-1]*(T1+p*Y)
            ok = (dd.numerator % p**4 == 0) if dd.denominator % p else 'skip'
            out.append(f"(c) ({A}+{B}n, {z}) p={p}: V2 - v_p R(p) == 128 p v_(p-1)(T1+pY) mod p^4: {ok}")

if __name__ == "__main__":
    part_a(); part_b(); part_c()
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
    fn = os.path.join(root, "data", "anomalous", "outside", "conjB_L8_y_deform.txt")
    open(fn, "w").write("\n".join(out)+"\n")
    print("\n".join(out)); print("all True:", all(l.endswith("True") for l in out))

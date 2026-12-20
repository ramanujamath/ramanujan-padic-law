"""Exact Weil representation of SL_2(O_{F_2}) on S(D), D = (L^-)'/L^- = D1 + D2 orthogonal (O/2^3 and O/2^4),
in the group ring Z[C_P], P = 32 (zeta_P), acting on row vectors; targets (omega(k) Char(L+mu))(0)."""
from decomp import *
P = 32
e1 = f1
c12 = g12*g11.inv()
e2 = [f2[i]-(c12.x*f1[i]+c12.y*sqm(f1)[i]) for i in range(4)]   # f2 - c12*f1 (O-action through sqrt m)
# careful: O-action of c12 = x + y sqrt m on vectors is Oact_vec
e2 = [f2[i]-Oact_vec(c12, f1)[i] for i in range(4)]
assert Ba(e1, e2) == K(0)
G1, G2 = Ba(e1, e1), Ba(e2, e2)
k1, k2 = vF(G1), vF(G2)
assert det4([e1, omv(e1), e2, omv(e2)]) != 0
# factor i: elements t in 2^{-k} O / O, t = (a + b w)/2^k, w = (1+sqrt m)/2; index a + b*2^k
W = K(Fr(1, 2), Fr(1, 2))
def tel(i, a, b):
    k = (k1, k2)[i]; return K(Fr(a, 2**k))+K(Fr(b, 2**k))*W
def tidx(i, t):
    k = (k1, k2)[i]; c0, c1 = coords(t*K(2**k)); return res(c0, 2**k)+(2**k)*res(c1, 2**k)
NF = [4**k1, 4**k2]; Gi = [G1, G2]
ELS = [[tel(i, a, b) for b in range(2**(k1, k2)[i]) for a in range(2**(k1, k2)[i])] for i in range(2)]
for i in range(2):
    for j, t in enumerate(ELS[i]): assert tidx(i, t) == j
def tr(a): return 2*a.x
def ph(q):   # e(q) = zeta_P^{ph(q)}, using the 2-adic fractional part (odd denominators are units)
    f = frac2(q); assert (f*P).denominator == 1, q
    return int(f*P) % P
# phase tables
def Qfac(i, t): return t*t*Gi[i]*K(Fr(1, 2))             # Q_alpha(t e_i)
def Bfac(i, s, t): return s*t*Gi[i]                     # B_alpha(s e_i, t e_i)
BW = [np.array([[ph(tr(Bfac(i, s, t))) for t in ELS[i]] for s in ELS[i]], dtype=np.int64) for i in range(2)]
def nphase(i, beta): return np.array([ph(tr(beta*Qfac(i, t))) for t in ELS[i]], dtype=np.int64)
def mperm(i, a): return np.array([tidx(i, a*t) for t in ELS[i]], dtype=np.int64)
# group-ring row vectors: array (n, P) of ints; denominators tracked as a power of 2 (sqrt|D_i| = 2^{k_i})
def r_roll(r, s):  # multiply r[x] by zeta^{s[x]}
    n = r.shape[0]; out = np.zeros_like(r)
    J = np.arange(P)
    out[np.arange(n)[:, None], (J[None, :]+s[:, None]) % P] = r
    return out
def r_w(i, r, inverse=False):  # r . omega(w)  (without the 1/sqrt|D_i|), omega(w)[x,y] = zeta^{B(x,y)}
    n = r.shape[0]; out = np.zeros_like(r); J = np.arange(P); S = BW[i] if not inverse else (-BW[i]) % P
    for x in range(n):
        if not r[x].any(): continue
        np.add.at(out, (np.arange(n)[:, None], (J[None, :]+S[x][:, None]) % P), r[x][None, :])
    return out
def r_m(i, r, a):  # (r.omega(m(a)))(a x) = r(x)
    out = np.zeros_like(r); out[mperm(i, a)] = r; return out
def reduce_cyclo(v):  # element of Z[C_P] -> coordinates mod Phi_P (zeta^{P/2} = -1)
    return v[:P//2]-v[P//2:]

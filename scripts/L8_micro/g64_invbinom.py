# (G64) brief D round 4 (2026-12-30): sum of inverse squared binomials and the Sigma_A law.
#  (1) A(N) = sum_{r<=N} C(N,r)^{-2} = 12(N+1)^2/((N+3) C(2N+4,N+1)) * sum_{K=1}^{N+1} C(2K,K)/(2K)   (exact, N<=60);
#      certificate: G(r) = (2r-3N-6)(N+1)^2/C(N+1,r)^2 telescopes 2(2N+5)(N+1)^2 C(N+1,r)^{-2} - (N+2)^3 C(N,r)^{-2}.
#  (2) A((p-3)/2) == -2 E_{p-3} (mod p), 7 <= p < PMAX  [proved from (1) and Sun, Sci. China Math. 54 (2011), (1.2)];
#      Sun's (1.2): sum_{k=1}^{(p-1)/2} C(2k,k)/k == (-1)^{(p+1)/2} (8/3) p E_{p-3} (mod p^2), checked too.
#  (3) T_p == -E_{p-3} (p==1 mod 4) and the Sigma_A law of obs:L8gammasplit (both classes) at 11 <= p < PMAX.
import sys
from fractions import Fraction as Fr
from math import comb
from sympy import primerange, euler
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from g64_gamma_split import pieces, red, gam
def A(N): return sum(Fr(1, comb(N, r)**2) for r in range(N+1))
def closed(N): return Fr(12*(N+1)**2, (N+3)*comb(2*N+4, N+1))*sum(Fr(comb(2*K, K), 2*K) for K in range(1, N+2))
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    print('(1) closed form, N<=60:', all(A(N) == closed(N) for N in range(61)))
    cert = all(sum((2*(2*N+5)*(N+1)**2*Fr(1, comb(N+1, r)**2) - (N+2)**3*Fr(1, comb(N, r)**2)) for r in range(N+1))
               == Fr((2*(N+1)-3*N-6)*(N+1)**2, comb(N+1, N+1)**2) - Fr((-3*N-6)*(N+1)**2, 1)
               and all((2*(2*N+5)*(N+1)**2*Fr(1, comb(N+1, r)**2) - (N+2)**3*Fr(1, comb(N, r)**2))
                       == Fr((2*(r+1)-3*N-6)*(N+1)**2, comb(N+1, r+1)**2) - Fr((2*r-3*N-6)*(N+1)**2, comb(N+1, r)**2) for r in range(N+1))
               for N in range(40))
    print('    telescoping certificate, N<40:', cert)
    n = c2 = cs = 0
    for p in primerange(7, PMAX):
        E = int(euler(p-3)) % p; n += 1
        c2 += (red(A((p-3)//2), p) + 2*E) % p == 0
        s = sum(Fr(comb(2*k, k), k) for k in range(1, (p-1)//2+1)); P2 = p*p
        cs += red(s, P2) == (pow(-1, (p+1)//2)*8*pow(3, -1, P2)*p*E) % P2
    print(f'(2) A((p-3)/2) == -2E_(p-3) mod p: {c2}/{n};  Sun (1.2) mod p^2: {cs}/{n}   (7<=p<{PMAX})')
    n = cT = cS = 0
    for p in primerange(11, PMAX):
        E = int(euler(p-3)) % p; chi = 1 if p % 4 == 1 else -1; G = pow(gam(1, 4, p), 4, p); Gi = pow(G, -1, p); inv = lambda x: pow(x, -1, p)
        h, SA, SigA, SigB, Y, g = pieces(p); n += 1
        law = (-chi*E*inv(4)*G) % p if p % 4 == 1 else (6*chi*E*Gi - 3*inv(4)) % p
        cS += red(SigA, p) == law
        if p % 4 == 1:
            m = (p-1)//4
            T = sum(pow(16, r, p)*pow((2*r+1)**2*comb(2*r, r)**2, -1, p) for r in range(m)) % p
            cT += (T + E) % p == 0
    print(f'(3) Sigma_A law (now proved): {cS}/{n};  T_p == -E_(p-3) (p==1 mod 4): {cT}  (11<=p<{PMAX})')

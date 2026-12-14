"""Atkin-Lehner symmetry of the polar form g = 2 x h (h = F theta_q x / x).
(1) x(W_Q tau) = x(tau) for every Hall divisor Q of N: computed as exp(2 pi i * integral of h/F) along a path
    t0 -> Re(t0)+1.2i -> Re(t1)+1.2i -> t1 = W_Q t0 (avoids the zeros of F).
(2) Signs of h under W_Q (weight 4); then g|W_Q = sign(h|W_Q) g.
Result (2026-12-14): x is W_Q-invariant for all Q in all seven modular families, and
  6A: g has (W2,W3,W6) = (+,-,-); (10,3,9): (-,+,-); L5: W5 -; L8: W8 -; (17,6,72): (W3,W4,W12) = (-,+,-);
  L9: (W4,W9,W36) = (+,+,+).  The Atkin-Lehner-invariant weight-4 cusp forms have all signs +, so g is orthogonal to
  S_4(Gamma_0(N)) with its own AL signature in every family except L9.  Needs cypari2."""
from math import gcd
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9); pari.set_real_precision(30)
pari('mirrorFH(a,b,c,NT)={my(R=vector(NT+2),F0,F1,m,num,xq,Fq); R[1]=0; R[2]=1+O(v^2); for(n=1,NT, m=n+v-1; num=2*(2*(n+v)-1)*(a*m^2+a*m+b)*R[n+1] - 4*c*m*(4*m^2-1)*R[n]; R[n+2]=num/(n+v)^3); F0=sum(n=0,NT,polcoef(truncate(R[n+2]),0,v)*X^n)+O(X^(NT+1)); F1=sum(n=0,NT,polcoef(truncate(R[n+2]),1,v)*X^n)+O(X^(NT+1)); xq=serreverse(X*exp(F1/F0)); Fq=subst(F0,X,xq); [truncate(Fq), truncate(Fq*X*deriv(xq)/xq)];}')
FAMS = {'6A': ((7, 2, -8), 6), '(10,3,9)': ((10, 3, 9), 6), 'L5': ((11, 3, -1), 5), 'L8': ((12, 4, 32), 8),
        '(17,6,72)': ((17, 6, 72), 12), 'L9': ((9, 3, 27), 36)}
def wmat(N, Q):
    R = N//Q
    for a in range(1, 60):
        if gcd(Q*a, R) != 1: continue
        d = pow(Q*a, -1, R) if R > 1 else 1; b = (Q*a*d - 1)//R
        if Q*a*d - R*b == 1: return Q*a, b, N, Q*d
if __name__ == '__main__':
    for nm, ((a, b, c), N) in FAMS.items():
        pari(f'[FQ,HQ]=mirrorFH({a},{b},{c},300);')
        out = {}
        for Q in [d for d in range(2, N+1) if N % d == 0 and gcd(d, N//d) == 1]:
            A, B, C, D = wmat(N, Q)
            pari(f't0=-({D})/{C}+0.017+I*sqrt({Q})/{C}; t1=({A}*t0+({B}))/({C}*t0+({D}));')
            k = complex(pari('my(f(s)=my(qq=exp(2*Pi*I*s)); subst(HQ,X,qq)/subst(FQ,X,qq), seg(p,q2)=intnum(u=0,1,f(p+u*(q2-p))*(q2-p)), H=I*1.2); exp(2*Pi*I*(seg(t0,real(t0)+H)+seg(real(t0)+H,real(t1)+H)+seg(real(t1)+H,t1)))'))
            e = [float(t) for t in pari(f'my(Hv(s)=subst(HQ,X,exp(2*Pi*I*s)), w=(({C}*t0+({D}))^2/{Q})^2*Hv(t0)); [abs(Hv(t1)-w)/abs(w), abs(Hv(t1)+w)/abs(w)]')]
            out[Q] = (f'x ratio {k.real:.6f}{k.imag:+.6f}i', 'g sign +' if e[0] < 1e-10 else 'g sign -' if e[1] < 1e-10 else '?')
        print(nm, N, out)

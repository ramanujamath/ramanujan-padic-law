"""Level and Atkin-Lehner signs of the weight-2 form F(q) of each C-family (mirror coordinate q).
(1) smallest N with F in M_2(Gamma_0(N)) (exact linear algebra on 180 coefficients, mfinit flag 3);
(2) sign of F under each Atkin-Lehner W_Q, Q || N, tested at a point with Im(t) = Im(W_Q t) = sqrt(Q)/N.
Results (2026-12-14): 6A 6 (W2 +, W3 -, W6 -); (10,3,9) 6 (W2 -, W3 +, W6 -); L5 5 (W5 -); L8 8 (W8 -);
(17,6,72) 12 (W3 -, W4 +, W12 -); L9 36 (W4 +, W9 +, W36 +); Leg(32,12,256) 2 (W2 -);
Leg(54,21,729): F is not in M_2(Gamma_0(N)) for N < 600 (trivial, chi_-3, chi_-4, chi_12, chi_8, chi_-8, chi_-24);
its coefficients grow like 6^n, so F is not holomorphic in this q.  Needs cypari2."""
from math import gcd
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9); pari.set_real_precision(40)
pari('mirrorF(a,b,c,NT)={my(R=vector(NT+2),F0,F1,m,num); R[1]=0; R[2]=1+O(v^2); for(n=1,NT, m=n+v-1; num=2*(2*(n+v)-1)*(a*m^2+a*m+b)*R[n+1] - 4*c*m*(4*m^2-1)*R[n]; R[n+2]=num/(n+v)^3); F0=sum(n=0,NT,polcoef(truncate(R[n+2]),0,v)*X^n)+O(X^(NT+1)); F1=sum(n=0,NT,polcoef(truncate(R[n+2]),1,v)*X^n)+O(X^(NT+1)); my(xq=serreverse(X*exp(F1/F0))); truncate(subst(F0,X,xq));}')
FAMS = {'6A': (7, 2, -8), '(10,3,9)': (10, 3, 9), 'L5': (11, 3, -1), 'L8': (12, 4, 32), '(17,6,72)': (17, 6, 72),
        'L9': (9, 3, 27), 'Leg32': (32, 12, 256), 'Leg54': (54, 21, 729)}
def level(nm, maxN=200, chis=(1, -3, -4)):
    a, b, c = FAMS[nm]
    pari(f'FQ=mirrorF({a},{b},{c},200); FV=vector(180,n,polcoef(FQ,n-1,X));')
    for N in range(1, maxN):
        for ch in chis:
            if ch != 1 and N % abs(ch): continue
            sp = f'[{N},2,Mod(1,{N})]' if ch == 1 else f'[{N},2,{ch}]'
            try:
                pari(f'mfM=mfinit({sp},3); BM=mfbasis(mfM);')
                if int(pari('#BM')) == 0: continue
                pari('MM=matconcat(vector(#BM,j,mfcoefs(BM[j],179)~));')
                if int(pari('my(s=matsolve(MM~*MM, MM~*FV~)); MM*s==FV~')): return N, ch
            except Exception: pass
    return None
def al_signs(nm, N):
    a_, b_, c_ = FAMS[nm]; pari(f'FQ=mirrorF({a_},{b_},{c_},300);')
    out = {}
    for Q in [d for d in range(2, N+1) if N % d == 0 and gcd(d, N//d) == 1]:
        R = N//Q
        for a in range(1, 60):
            if gcd(Q*a, R) != 1: continue
            d = pow(Q*a, -1, R) if R > 1 else 1; b = (Q*a*d - 1)//R
            if Q*a*d - R*b == 1: break
        A, B, C, D = Q*a, b, N, Q*d
        e = [float(t) for t in pari(f'my(t=-({D})/{C}+0.017+I*sqrt({Q})/{C}, g=({A}*t+({B}))/({C}*t+({D})), Fv(s)=subst(FQ,X,exp(2*Pi*I*s)), w=({C}*t+({D}))^2/{Q}*Fv(t)); [abs(Fv(g)-w)/abs(w), abs(Fv(g)+w)/abs(w)]')]
        out[Q] = '+' if e[0] < 1e-10 else '-' if e[1] < 1e-10 else '?'
    return out
if __name__ == '__main__':
    for nm in FAMS:
        L = level(nm); print(nm, 'level', L, 'AL signs of F', al_signs(nm, L[0]) if L else None)

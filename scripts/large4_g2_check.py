"""Theorem G2all's law for the three large series of 6A and (10,3,9) over Apery's family (check, not proof).
T_p = sum_{n<p} (alpha+beta n) g_n w0^n, g_n Apery numbers, w0 the root of w^2+(2-1/z')w+1 (6A: w/(1-w)^2=z; (10,3,9): w/(1+w)^2=z)
with alpha, beta as in obs:aperyp4. At primes p split in k=Q(w0) (both embeddings): T_p == chi_{D_K}(p) p alpha v_p mod p^3,
v_p = P(w0)^((p-1)/2) lifted to +-1, P = 1-34w+w^2. D_K = disc of tau_z (cm_line_discriminant.txt)."""
from fractions import Fraction as Fr
from math import comb
import sympy
SER=[('6A',Fr(-1,2704),109,855,-228),('6A',Fr(-1,1123600),14903,207621,-708),('1039',Fr(-1,1123596),2587,36040,-708)]
def apery(N):
    return [sum(comb(n,k)**2*comb(n+k,k)**2 for k in range(n+1)) for n in range(N)]
def sqrt_mod(a,p,e):
    r=sympy.sqrt_mod(a%p,p)
    if r is None: return None
    M=p
    for _ in range(e-1):
        M*=p; r=(r-(r*r-a)*pow(2*r,-1,M))%M
    return r
for fam,z,A,B,DK in SER:
    s=-1 if fam=='6A' else 1          # Q(w)=1+s w ; 6A: Q=1-w
    # w/(1+s w)^2 = z  ->  z w^2 + (2 s z - 1) w + z = 0
    a2,a1,a0=z,2*s*z-1,z
    disc=a1*a1-4*a2*a0
    ok=bad=0
    for p in sympy.primerange(11,400):
        if any(Fr(x).denominator%p==0 or Fr(x).numerator%p==0 for x in (z,disc,A,B,DK)) : continue
        M=p**3
        d=disc.numerator*disc.denominator
        r=sqrt_mod(d,p,3)
        if r is None: continue            # p inert in k
        g=apery(p)
        for sgn in (1,-1):
            sq=sgn*r*pow(disc.denominator,-1,M)%M   # sqrt(disc)
            num=(-a1.numerator*pow(a1.denominator,-1,M)+sq)%M
            w=num*pow(2*a2.numerator*pow(a2.denominator,-1,M)%M,-1,M)%M
            Q=lambda u:(1+s*u)%M
            # obs:aperyp4: alpha = Q(w)(A -+ B w/Q(-w)) with upper sign 6A: i.e. A + s*B*w/Q(-w)
            alpha=Q(w)*(A + s*B*w*pow(Q(-w),-1,M))%M
            beta=B*Q(w)**2*pow(Q(-w),-1,M)%M
            T=sum((alpha+beta*n)*g[n]*pow(w,n,M) for n in range(p))%M
            Pw=(1-34*w+w*w)%M
            v=1 if pow(Pw,(p-1)//2,p)==1 else -1
            chi=int(sympy.kronecker_symbol(DK,p))
            rhs=chi*p*alpha*v%M
            if (T-rhs)%M==0: ok+=1
            else: bad+=1
    print(fam,z,'ok',ok,'bad',bad,flush=True)

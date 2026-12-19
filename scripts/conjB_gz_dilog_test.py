"""Test (2026-12-19) of rem:eiscmethod(5): is the non-L, non-twist part of the p^3 term, R_p = ((S_p - T_p)/p^3 - c L(3-p,chi)) mod p with
T_p = A chi(p) p exp((p-1) log_p W / A), a fixed multiple of the conductor-p Gross-Zagier term (p log_p Y)/p^3 of notes/p3_padic_gross_zagier.md?
(10,3,9) at 1/54 (p = 7, 13, 61): ratios R_p/gz = 5, 4, 59 mod p (no common small rational; -2 fits p = 7, 61 only).
(10,3,9) at -1/12, p = 13: gz = 0 (v_p(p log_p Y) >= 4) but R_p = 10. So the simple form fails."""
from fractions import Fraction as Fr
import sympy
from math import comb
def logp(x,p,K):  # p-adic log of rational x (unit), mod p^K
    mod=p**(K+2)
    u=pow(x.numerator,p-1,mod)*pow(pow(x.denominator,p-1,mod),-1,mod)%mod  # x^{p-1} = 1+p*w
    t=(u-1)%mod; s=0; tp=1
    for k in range(1,4*K+4):
        tp=tp*t%mod; s=(s+ (-1)**(k+1)*tp*pow(k,-1,mod) if k%p else s)%mod
    # log(x) = log(x^{p-1})/(p-1)
    return s*pow(p-1,-1,mod)%(p**K)
def expp(y,p,K):  # exp of y with v_p(y)>=1, mod p^K
    mod=p**K; s=1; t=1
    for k in range(1,3*K+3):
        t=t*y%mod; f=sympy.factorial(k)
        vf=sympy.multiplicity(p,f)
        s=(s+ (t//p**vf)*pow(int(f//p**vf),-1,mod))%mod if vf==0 else (s+ (t//p**vf)*pow(int(f//p**vf),-1,mod))%mod
    return s
def Lval(D,p):
    N=abs(D); k=p-2
    Bk=sum(sympy.kronecker_symbol(D,x)*sympy.bernoulli(k,sympy.Rational(x,N)) for x in range(1,N+1))*sympy.Integer(N)**(k-1)
    Lv=-Bk/k; return int(Lv.p*pow(int(Lv.q),-1,p))%p
def Sp(a,b,c,z,A,B,p):
    mod=p**4; u=[1,b]
    for n in range(1,p): u.append(Fr((a*n*n+a*n+b)*u[n]-c*n*n*u[n-1],(n+1)**2))
    s=sum(Fr(A+B*n)*comb(2*n,n)*u[n]*z**n for n in range(p))
    return s.numerator*pow(s.denominator,-1,mod)%mod
# (10,3,9) z=1/54: A=1,B=5,D=-3, c=-33/8, W exponents q2:-1, q3:1/2 ; GZ data p*logY
a,b,c=10,3,9; z=Fr(1,54); A,B,D=1,5,-3; cc=Fr(-33,8); We={2:Fr(-1),3:Fr(1,2)}
GZ={7:{2:30,3:11,5:10,11:-16},13:{2:-12,3:-64,5:80,11:14,17:9,23:-40},61:{2:660,3:-158,5:140,11:658,17:-482,23:64,29:186,41:81,47:94,59:126,71:182,83:-176,101:-320,113:-208}}
for p,nl in GZ.items():
    mod=p**4
    chi=int(sympy.kronecker_symbol(D,p))
    S=Sp(a,b,c,z,A,B,p)
    lw=sum(e*logp(Fr(l),p,4) for l,e in We.items())  # log_p W  (W=prod l^e), e rational
    lw=sum((e.numerator*pow(e.denominator,-1,p**4))*logp(Fr(l),p,4) for l,e in We.items())%p**4
    # twist T = chi p exp(-(p-1)... )? X_p = sum e q_l ~ log_p(W)/p ; use T = chi p * exp(log_p W * (p-1)/1)?? : W^{p-1}= exp((p-1)log W)
    T=chi*p*expp((p-1)*lw%p**4*(1) ,p,4)%mod
    R=(S-T)%mod
    L=Lval(D,p); cl=cc.numerator*pow(cc.denominator,-1,p)*L%p
    v3=R%p**3==0
    Rp=((R//p**3)-cl)%p if v3 else None
    lY=sum(n*logp(Fr(l),p,4) for l,n in nl.items())%p**4  # p*log_p Y
    vY=min([k for k in range(5) if lY%p**(k+1)]+[4])
    gz=(lY//p**3)%p if lY%p**3==0 else None
    print(p,'chi',chi,'S-T divisible by p^3:',v3,'R_p=',Rp,' v_p(p log Y)=',vY,' (p logY)/p^3=',gz, ' ratio R/gz=', (Rp*pow(gz,-1,p))%p if (Rp is not None and gz) else None)
# (10,3,9) at -1/12 (A=3, B=8, c=6, W=2^2), p=13: twist with A, T = A chi p exp((p-1) log_p W / A)
a,b,c=10,3,9; z=Fr(-1,12); A,B,D=3,8,-3; cc=Fr(6); We={2:Fr(2)}
for p,nl in {13:{2:24,11:40,23:44,107:-40,251:32,311:-28,443:-16,491:8,503:-4}}.items():
    mod=p**4; chi=int(sympy.kronecker_symbol(D,p)); S=Sp(a,b,c,z,A,B,p)
    lw=sum((e.numerator*pow(e.denominator,-1,p**4))*logp(Fr(l),p,4) for l,e in We.items())%p**4
    T=A*chi*p*expp((p-1)*lw*pow(A,-1,p**4)%p**4,p,4)%mod; R=(S-T)%mod
    L=Lval(D,p); cl=cc.numerator*pow(cc.denominator,-1,p)*L%p
    Rp=((R//p**3)-cl)%p if R%p**3==0 else None
    lY=sum(n*logp(Fr(l),p,4) for l,n in nl.items())%p**4
    print('-1/12',p,'R_p=',Rp,' (p log_p Y) mod p^4 =',lY,' (so v_p >= 4)' if lY==0 else '')

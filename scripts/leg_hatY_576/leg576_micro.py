"""hat Y from the deformation parameter w=-p/2 (sec/digits.tex: prop:legmicro, thm:leg576micro, obs:leg576micro).
Checks
 (0) for all five rational Leg32/Leg54 series: hat Z_k(-p/2)=0 for h<k<p and
     g(-p/2) = (1-p)(1-lam z)^h sum_{k<=h}(alpha+beta(k-p/2)) w0^k hat Z_k(-p/2) exactly, and
     g(-p/2) == T_1 - (p/2) hat Y (mod p^2);
 (1) g(-p/2), computed from the definition (deformed companion of lem:d2exact at w=-p/2, exact rationals),
     equals (3/2)(1-p)(8/9)^h sum_{k<=h} a_k E_k  =  -(3/2)(1-p)(8/9)^h psi(h)  =  (3/16)(1-p)3^(1-p) B(h-1)  exactly;
 (2) g(-p/2) == T_1 - (p/2) hatY  (mod p^2), T_1 and hatY from their definitions;
 (3) the exact identity sum_m binom(n-1,m) 8^m u^nat(m) = 3(9^n-1)/(4n(2n+1)) (the case b=1, thm:leg576);
 (4) the congruence (B_p): delta_p == (2/3)Li2(-2)+(1/12)Li2(4)-4 chi L (mod p), equivalent to (H_z);
 (5) the dual form u(m) = -2(-8)^(m+1) Z_m/((m+1)^3 binom(2m+2,m+1)^3), Z_m = sum_{k<=m}(3k+1)binom(2k,k)^3(-8)^(-k);
 (6) the order-two inhomogeneous recurrence of psi(n);
 (7) the explicit formula for delta_p mod p (d_{m,r}).
Usage: python3 leg576_micro.py [PMAX]   (default 2000 for (4))."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'leg_hatY'))
from fractions import Fraction as Fr
from math import comb
from sympy import primerange
from yhat_modp import yhat_direct, SER

def poch(x, m):
    r = Fr(1)
    if m >= 0:
        for i in range(m): r *= x + i
    else:
        for i in range(1, -m+1): r /= (x - i)
    return r

A, B, z, lam = 1, 8, Fr(1, 576), 64
PC = lambda n: 2*(2*n-1)*(32*n*n-32*n+12)
QC = lambda n: 4*256*(n-1)*(2*n-1)*(2*n-3)

def g_def(p, w):
    rho = [Fr(0), Fr(1)]
    for k in range(2, p):
        n = k + w
        rho.append((PC(n)*rho[-1] - QC(n)*rho[-2]) / n**3)
    return sum((A+B*(k+w))*z**k*(1+2*w)/(1+w)**3*rho[k] for k in range(p))

def good_side(p):
    h = (p-1)//2; w = Fr(-p, 2); hw, ow = Fr(1, 2)+w, 1+w
    S = Fr(0); E = Fr(0)
    for k in range(h+1):
        if k >= 1:
            fh = -Fr(64)**(k-1)*poch(Fr(3, 2)+w, k-1)/poch(1, k-1)
            E += fh/((k+w)**3*Fr(64)**k*(poch(hw, k)/poch(ow, k))**3)
        S += (6*(k+w)+1)*Fr(-1, 8)**k*(poch(hw, k)/poch(ow, k))**3*E
    return Fr(3, 2)*(1-p)*Fr(8, 9)**h*S

def psi(n):
    a, b = Fr(-n), Fr(1, 2)-n
    return sum(-Fr(1, 8)*Fr(-1, 8)**j*Fr(-2)**k*poch(b, j-1)*poch(a+1, j+k-2)
               / (poch(1, j-1)*poch(a+j-k, k)**2*poch(b, j-k)) for j in range(1, n+1) for k in range(1, n+2-j))

def u(m, beta=Fr(1, 2)):  # 2/(m+1)^2 3F2(-m, m+2-beta, 1; m+2, m+2; 2)
    s = Fr(0); t = Fr(1)
    for r in range(m+1):
        s += t; t = t*2*(-m+r)*(m+2-beta+r)/((m+2+r)**2)
    return 2*s/(m+1)**2

def Bsum(N, beta=Fr(1, 2)): return sum(comb(N, m)*8**m*u(m, beta) for m in range(N+1))

def Li2(t, p):
    s = 0; tk = 1
    for k in range(1, p): tk = tk*t % p; s += tk*pow(k*k, -1, p)
    return s % p
def chiL(p): return sum(pow(i*i, -1, p) for i in range(1, p//4+1))*pow(8, -1, p) % p

def T1mod(p, K=4):
    M = p**K; zz = pow(576, -1, M); s = [0, 1]
    for n in range(2, p): s.append((PC(n)*s[-1]-QC(n)*s[-2])*pow(n**3, -1, M) % M)
    return sum((1+8*k)*s[k]*pow(zz, k, M) for k in range(p)) % (p*p)
def md(x, M): x = Fr(x); return x.numerator*pow(x.denominator, -1, M) % M
def Bmod(p):  # B((p-3)/2) mod p^2, fast
    M = p*p; N = (p-3)//2; tot = 0; bn = 1
    inv = [0]*(p+1)
    for k in range(1, p): inv[k] = pow(k, -1, M)
    i2 = pow(2, -1, M)
    for m in range(N+1):
        s = 0; t = 1
        for r in range(m+1):
            s += t; t = t*2*(r-m) % M*(2*m+3+2*r) % M*i2 % M*inv[m+2+r] % M*inv[m+2+r] % M
        tot = (tot + bn*pow(8, m, M) % M*2*s % M*inv[m+1] % M*inv[m+1]) % M
        bn = bn*(N-m) % M*inv[m+1] % M
    return tot

FAM = {'Leg32': ((32, 12, 256), 64, lambda t: 8*(2*t+1)**3), 'Leg54': ((54, 21, 729), 108, lambda t: 6*(2*t+1)*(3*t+1)*(3*t+2))}
SER5 = [('Leg32', Fr(1, 576), 1, 8), ('Leg54', Fr(1, 300), 1, 32), ('Leg54', Fr(-1, 1350), 13, 81),
        ('Leg54', Fr(1, 8748), 17, 160), ('Leg54', Fr(1, 326700), 1427, 18144)]
def check0(ser, p):
    fam, zz, AA, BB = ser; (a, b, c), lm, R = FAM[fam]; w = Fr(-p, 2); h = (p-1)//2
    P_ = lambda n: 2*(2*n-1)*(a*n*n-a*n+b); Q_ = lambda n: 4*c*(n-1)*(2*n-1)*(2*n-3)
    rho = [Fr(0), Fr(1)]
    for k in range(2, p):
        n = k+w; rho.append((P_(n)*rho[-1]-Q_(n)*rho[-2])/n**3)
    gdef = sum((AA+BB*(k+w))*zz**k*(1+2*w)/(1+w)**3*rho[k] for k in range(p))
    Z = [Fr(0)]
    for k in range(1, p):
        fh = -Fr(lm)**(k-1)*poch(Fr(3, 2)+w, k-1)/poch(1, k-1)
        Z.append((R(k-1+w)*Z[-1]+fh)/(k+w)**3)
    y = lm*zz; w0 = -zz/(1-y); al = AA+BB*y/(2*(1-y)); be = BB/(1-y)
    good = (1-p)*(1-y)**h*sum((al+be*(k+w))*w0**k*Z[k] for k in range(1, h+1))
    ok1 = gdef == good and all(Z[k] == 0 for k in range(h+1, p))
    # Taylor: g(-p/2) == T1 - (p/2) hatY mod p^2
    M = p**4; s_ = [0, 1]; zm = md(zz, M)
    for n in range(2, p): s_.append((P_(n)*s_[-1]-Q_(n)*s_[-2])*pow(n**3, -1, M) % M)
    T1 = sum((AA+BB*k)*s_[k]*pow(zm, k, M) for k in range(p)) % (p*p)
    idx = [x[4] for x in SER].index(zz); _, Yh = yhat_direct(SER[idx], p)
    ok2 = (md(gdef, p*p) - (T1 - p*Yh*pow(2, -1, p*p))) % (p*p) == 0
    return ok1, ok2
def delta_formula(p):
    N = (p-3)//2; tot = 0; inv = lambda x: pow(x % p, -1, p)
    for m in range(N+1):
        s = 0
        for r in range(m+1):
            coef = pow(2, r, p)
            for t in range(r): coef = coef*(t-m)*inv(m+2+t)**2 % p
            if m+r <= N:
                pr = 1; sm = 0
                for t in range(r): pr = pr*(2*m+3+2*t)*inv(2) % p; sm = (sm+2*inv(2*m+3+2*t)) % p
                d = inv(2)*pr*sm % p
            else:
                pr = 1
                for t in range(r):
                    if t != N-m: pr = pr*(2*m+3+2*t)*inv(2) % p
                d = inv(2)*pr % p
            s = (s+coef*d) % p
        tot = (tot+comb(N, m)*pow(8, m, p)*2*inv((m+1)**2)*s) % p
    return tot

if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    out = []
    for ser in SER5:
        ps = [p for p in primerange(5, 44) if ser[1].denominator % p and ser[1].numerator % p]
        r = [check0(ser, p) for p in ps]
        out.append(f'(0) {ser[0]} at {ser[1]}: exact good-side form of g(-p/2) at {sum(x[0] for x in r)}/{len(ps)}, g(-p/2) == T_1-(p/2)hatY mod p^2 at {sum(x[1] for x in r)}/{len(ps)} primes 5<=p<44')
    # (1)
    ok = 0; tot = 0
    for p in primerange(5, 48):
        h = (p-1)//2; gd = g_def(p, Fr(-p, 2)); gs = good_side(p)
        tot += 1; ok += (gd == gs == -Fr(3, 2)*(1-p)*Fr(8, 9)**h*psi(h) == Fr(3, 16)*(1-p)*Fr(3)**(1-p)*Bsum(h-1))
    out.append(f'(1) g(-p/2) from the definition = good-side sum = -(3/2)(1-p)(8/9)^h psi(h) = (3/16)(1-p)3^(1-p)B(h-1), exactly, at {ok}/{tot} primes 5<=p<48')
    # (2)
    ok = tot = 0
    for p in primerange(7, 300):
        M = p*p; T1 = T1mod(p); _, Yh = yhat_direct(SER[0], p)
        g = md(Fr(3, 16)*(1-p), M)*pow(pow(3, p-1, M), -1, M)*Bmod(p) % M
        tot += 1; ok += (g - (T1 - p*Yh*pow(2, -1, M))) % M == 0
    out.append(f'(2) g(-p/2) == T_1 - (p/2) hatY mod p^2 at {ok}/{tot} primes 7<=p<300')
    # (3)
    ok = all(Bsum(n-1, Fr(n+1)) == Fr(3*(9**n-1), 4*n*(2*n+1)) for n in range(1, 40))
    out.append(f'(3) sum_m binom(n-1,m)8^m u_(n+1)(m) = 3(9^n-1)/(4n(2n+1)) exactly for 1<=n<40: {ok}')
    # (4)
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    ok = tot = 0; bad = []
    for p in primerange(5, PMAX):
        M = p*p; b = Bmod(p)
        q3t = (pow(3, p-1, p**3)-1)//p % M
        lead = 3*q3t*pow(2*(p-1), -1, M) % M
        d = (b - lead) % M
        if d % p: bad.append(('notint', p)); continue
        delta = d//p
        tgt = (md(Fr(2, 3), p)*Li2(p-2, p) + md(Fr(1, 12), p)*Li2(4, p) - 4*chiL(p)) % p
        tot += 1
        if (delta - tgt) % p == 0: ok += 1
        else: bad.append(p)
    out.append(f'(4) B(N) == 3(3^(p-1)-1)/(2p(p-1)) mod p at all primes, and delta_p == (2/3)Li2(-2)+(1/12)Li2(4)-4chi L mod p at {ok}/{tot} primes 5<=p<{PMAX}; exceptions {bad}')
    # (5)
    def Z(m): return sum((3*k+1)*Fr(comb(2*k, k)**3, (-8)**k) for k in range(m+1))
    ok = all(u(m) == -2*Fr((-8)**(m+1), (m+1)**3*comb(2*m+2, m+1)**3)*Z(m) for m in range(150))
    out.append(f'(5) dual form of u(m) exact for m<150: {ok}')
    # (6)
    vals = {n: psi(n) for n in range(1, 45)}
    ok = all(16*n*(n+1)*(2*n+1)*vals[n]-64*(n+1)*(8*n*n+16*n+9)*vals[n+1]+256*(2*n+3)**3*vals[n+2] == -3*(8*n+11)*Fr(9, 8)**n for n in range(1, 43))
    out.append(f'(6) 16n(n+1)(2n+1)psi(n)-64(n+1)(8n^2+16n+9)psi(n+1)+256(2n+3)^3psi(n+2) = -3(8n+11)(9/8)^n for 1<=n<43: {ok}')

    ok = all(delta_formula(p) == ((Bmod(p) - 3*((pow(3, p-1, p**3)-1)//p)*pow(2*(p-1), -1, p*p)) % (p*p))//p for p in primerange(5, 200))
    out.append(f'(7) explicit formula for delta_p mod p (d_(m,r)) at every prime 5<=p<200: {ok}')
    txt = '\n'.join(out); print(txt)
    if len(sys.argv) > 2:
        open(sys.argv[2], 'w').write(__doc__+'\n'+txt+'\n')

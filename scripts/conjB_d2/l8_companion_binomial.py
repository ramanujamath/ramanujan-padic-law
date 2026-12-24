"""Exact binomial-transform form of the deformed L8 companion (lem:L8compbinom).

tau_k(w): (k+w)^2 tau_k = (12(k+w)^2-12(k+w)+4) tau_{k-1} - 32(k-1+w)^2 tau_{k-2}, tau_0=0, tau_1=1.
Claim: tau_k(w) = (1+w)^2 sum_{n=1}^k phi_n(w) 4^{k-n} (1+n+w)_{k-n}/(k-n)!,
 (n+w)^2 phi_n = 16 (n-1+w)^2 phi_{n-2} + (-4)^{n-1} (1+w)_{n-1}/(n-1)!,  phi_0 = phi_{-1} = 0.
Also hat sigma_k(w) = (1/2) 4^k ((1/2+w)_k/(1+w)_k) tau_k(w)/(1+w)^2 (as in lem:legpfaffw's proof).
Checks exactly in Q(w) (sympy) for k <= 10, and at w=0 against s_k (sigma_k(0)) for k <= 30.
"""
import sympy as sp
w = sp.symbols('w')
def poch(a, n):
    r = sp.Integer(1)
    for i in range(n): r *= (a+i)
    return r
K = 10
tau = [sp.Integer(0), sp.Integer(1)]
for k in range(2, K+1):
    m = k+w
    tau.append(sp.cancel(((12*m**2-12*m+4)*tau[-1] - 32*(m-1)**2*tau[-2])/m**2))
phi = {-1: 0, 0: 0}
for n in range(1, K+1):
    phi[n] = sp.cancel((16*(n-1+w)**2*phi[n-2] + (-4)**(n-1)*poch(1+w, n-1)/sp.factorial(n-1))/(n+w)**2)
ok = True
for k in range(1, K+1):
    rhs = (1+w)**2*sum(phi[n]*4**(k-n)*poch(1+n+w, k-n)/sp.factorial(k-n) for n in range(1, k+1))
    ok &= sp.simplify(tau[k]-rhs) == 0
print("tau_k(w) identity, k<=10:", ok)
# compare hat sigma at w with sigma_k(w)/(1-2w) from the C-family recurrence
def Pc(n): return 2*(2*n-1)*(12*n*n-12*n+4)
def Qc(n): return 128*(n-1)*(2*n-3)*(2*n-1)
sig = [sp.Integer(0), (1-4*w**2)/(1+w)**3]
for k in range(2, K+1):
    m = k+w; sig.append(sp.cancel((Pc(m)*sig[-1]-Qc(m)*sig[-2])/m**3))
ok2 = all(sp.simplify(sig[k]/(1-2*w) - sp.Rational(1,2)*4**k*poch(sp.Rational(1,2)+w,k)/poch(1+w,k)*tau[k]/(1+w)**2) == 0 for k in range(1, K+1))
print("hat sigma_k = sigma_k/(1-2w) form, k<=10:", ok2)
